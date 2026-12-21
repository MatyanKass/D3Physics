// 3D rigid bodies against textbook mechanics.
#include <cinttypes>
#include <cmath>

#include "check.h"
#include "d3/core/math.h"
#include "d3/physics/d3/world.h"

using namespace d3;
using namespace d3::phys::dim3;

static const float kDt = 1 / 60.0f;

int main() {
    // 1. Free fall; mass of a sphere and of a box.
    {
        World w;
        BodyDef bd; bd.position = {0, 100, 0};
        int s = w.addSphere(bd, 0.5f);
        bd.position = {5, 100, 0};
        int b = w.addBox(bd, {0.5f, 1.0f, 0.25f});
        for (int i = 0; i < 120; ++i) w.step(kDt);
        float want = 100 - 0.5f * 9.81f * 4.0f;
        CHECK(std::fabs(w.position(s).y - want) < 0.05f && std::fabs(w.position(b).y - want) < 0.05f, "free fall: y = %g, %g, expected %g", w.position(s).y, w.position(b).y, want);
        CHECK(std::fabs(w.mass(s) - 1000 * 4.18879f * 0.125f) < 0.05f && std::fabs(w.mass(b) - 1000.0f) < 0.01f, "masses %g, %g", w.mass(s), w.mass(b));
    }
    // 2. A box at rest on the ground stays at rest, on four contact points.
    {
        World w; w.params.groundPlane = true;
        BodyDef bd; bd.position = {0, 0.5f, 0};
        int b = w.addBox(bd, {0.5f, 0.5f, 0.5f});
        for (int i = 0; i < 300; ++i) w.step(kDt);
        CHECK(length(w.linearVelocity(b)) < 1e-3f && length(w.angularVelocity(b)) < 1e-3f, "resting box moves: %g m/s", length(w.linearVelocity(b)));
        CHECK(std::fabs(w.position(b).y - 0.5f) < 0.01f && w.contactPoints(b, -1) == 4, "resting box at y = %g on %d points", w.position(b).y, w.contactPoints(b, -1));
    }
    // 3. A stack of 5 boxes stands for 10 s; box on box touches with 4 points.
    {
        World w; w.params.groundPlane = true;
        int top = -1, prev = -1, second = -1;
        for (int i = 0; i < 5; ++i) {
            BodyDef bd; bd.position = {0, 0.5f + float(i), 0};
            prev = top;
            top = w.addBox(bd, {0.5f, 0.5f, 0.5f});
            if (i == 1) second = top;
        }
        (void)prev;
        for (int i = 0; i < 600; ++i) w.step(kDt);
        CHECK(std::fabs(w.position(top).x) < 0.02f && std::fabs(w.position(top).z) < 0.02f, "stack: top box moved (%g, %g) sideways", w.position(top).x, w.position(top).z);
        CHECK(w.position(top).y > 4.42f && w.position(top).y < 4.5f, "stack: top box at y = %g, expected 4.42..4.50", w.position(top).y);
        CHECK(w.contactPoints(0, second) == 4, "box on box: %d contact points, expected 4", w.contactPoints(0, second));
        CHECK(w.kineticEnergy() < 0.01f, "stack: kinetic energy %g J", w.kineticEnergy());
    }
    // 4. Friction on a tilted static box (30 degrees): holds at mu 0.7, slides with
    //    a = g (sin - mu cos) at mu 0.3.
    for (int pass = 0; pass < 2; ++pass) {
        float mu = pass == 0 ? 0.7f : 0.3f, th = 0.5235987756f;
        World w;
        Quat tilt = axisAngle({0, 0, 1}, -th);
        Vec3 along = rotate(tilt, {1, 0, 0}), up = rotate(tilt, {0, 1, 0});
        BodyDef gd; gd.type = BodyType::Static; gd.rotation = tilt; gd.position = up * -0.5f; gd.friction = mu;
        w.addBox(gd, {100, 0.5f, 10});
        BodyDef bd; bd.rotation = tilt; bd.position = up * 0.5f; bd.friction = mu;
        int b = w.addBox(bd, {0.5f, 0.5f, 0.5f});
        Vec3 p0 = w.position(b);
        for (int i = 0; i < 60; ++i) w.step(kDt);
        float v1 = dot(w.linearVelocity(b), along);
        for (int i = 0; i < 60; ++i) w.step(kDt);
        float v2 = dot(w.linearVelocity(b), along), s = dot(w.position(b) - p0, along);
        if (pass == 0) CHECK(std::fabs(s) < 0.01f, "slope mu 0.7: box slid %g m", s);
        else {
            float a = 9.81f * (std::sin(th) - mu * std::cos(th));
            CHECK(std::fabs((v2 - v1) - a) / a < 0.02f, "slope mu 0.3: acceleration %g, expected %g", v2 - v1, a);
        }
    }
    // 5. A ball rolling down a slope without slipping: a = (5/7) g sin.
    {
        float th = 0.2f;
        World w;
        Quat tilt = axisAngle({0, 0, 1}, -th);
        Vec3 along = rotate(tilt, {1, 0, 0}), up = rotate(tilt, {0, 1, 0});
        BodyDef gd; gd.type = BodyType::Static; gd.rotation = tilt; gd.position = up * -0.5f; gd.friction = 1.0f;
        w.addBox(gd, {100, 0.5f, 10});
        BodyDef bd; bd.position = up * 0.5f; bd.friction = 1.0f;
        int b = w.addSphere(bd, 0.5f);
        Vec3 p0 = w.position(b);
        for (int i = 0; i < 180; ++i) w.step(kDt);
        float s = dot(w.position(b) - p0, along), want = 0.5f * (5.0f / 7.0f) * 9.81f * std::sin(th) * 9.0f;
        CHECK(std::fabs(s - want) / want < 0.03f, "rolling ball: %g m in 3 s, expected %g", s, want);
    }
    // 6. Bounce with restitution 0.5: rebound height = e^2 * drop height.
    {
        World w; w.params.groundPlane = true; w.params.groundRestitution = 0.5f;
        BodyDef bd; bd.position = {0, 2.5f, 0}; bd.restitution = 0.5f;
        int b = w.addSphere(bd, 0.5f);
        float peak = 0;
        bool bounced = false;
        for (int i = 0; i < 480; ++i) {
            w.step(1 / 240.0f);
            if (w.linearVelocity(b).y > 0) bounced = true;
            if (bounced) peak = std::fmax(peak, w.position(b).y - 0.5f);
            if (bounced && w.linearVelocity(b).y < 0) break;
        }
        CHECK(std::fabs(peak - 0.5f) < 0.03f, "bounce: rebound %g m, expected 0.5", peak);
    }
    // 7. Elastic head-on collision of equal balls: velocities swap.
    {
        World w; w.params.gravity = {0, 0, 0};
        BodyDef a; a.position = {-2, 0, 0}; a.linearVelocity = {3, 0, 0}; a.restitution = 1; a.friction = 0;
        BodyDef b; b.position = {2, 0, 0}; b.restitution = 1; b.friction = 0;
        int ia = w.addSphere(a, 0.5f), ib = w.addSphere(b, 0.5f);
        float e0 = w.kineticEnergy();
        for (int i = 0; i < 180; ++i) w.step(kDt);
        CHECK(std::fabs(w.linearVelocity(ia).x) < 0.03f && std::fabs(w.linearVelocity(ib).x - 3.0f) < 0.03f, "elastic: v = %g, %g", w.linearVelocity(ia).x, w.linearVelocity(ib).x);
        CHECK(std::fabs(w.kineticEnergy() - e0) / e0 < 0.02f, "elastic: energy changed by %g", (w.kineticEnergy() - e0) / e0);
    }
    // 8. Weightless scramble of 40 bodies: linear and angular momentum are conserved.
    {
        World w; w.params.gravity = {0, 0, 0};
        Rng r(4);
        float scale = 0;
        for (int i = 0; i < 40; ++i) {
            BodyDef bd;
            float px = r.range(-3, 3), py = r.range(-3, 3), pz = r.range(-3, 3);
            float vx = r.range(-3, 3), vy = r.range(-3, 3), vz = r.range(-3, 3);
            float wx = r.range(-3, 3), wy = r.range(-3, 3), wz = r.range(-3, 3);
            bd.position = {px, py, pz}; bd.linearVelocity = {vx, vy, vz}; bd.angularVelocity = {wx, wy, wz};
            bd.rotation = axisAngle({wx, wy, wz}, px);
            int b = (i & 1) ? w.addSphere(bd, 0.4f) : w.addBox(bd, {0.4f, 0.3f, 0.35f});
            scale += w.mass(b) * 3.0f;
        }
        Vec3 p0 = w.linearMomentum(), l0 = w.angularMomentum();
        float e0 = w.kineticEnergy();
        for (int i = 0; i < 300; ++i) w.step(kDt);
        CHECK(length(w.linearMomentum() - p0) / scale < 1e-4f, "scramble: linear momentum drift %g", length(w.linearMomentum() - p0) / scale);
        CHECK(length(w.angularMomentum() - l0) / (scale * 3.0f) < 5e-3f, "scramble: angular momentum drift %g", length(w.angularMomentum() - l0) / (scale * 3.0f));
        CHECK(w.kineticEnergy() <= e0 * 1.01f, "scramble: energy grew from %g to %g J", e0, w.kineticEnergy());
    }
    // 9. Ray casts: sphere, rotated box, ground.
    {
        World w; w.params.groundPlane = true;
        BodyDef bd; bd.type = BodyType::Static; bd.position = {0, 2, 0};
        int s = w.addSphere(bd, 1.0f);
        bd.position = {5, 2, 0}; bd.rotation = axisAngle({0, 1, 0}, 0.78539816f);
        int b = w.addBox(bd, {1, 1, 1});
        RayHit h = w.raycast({-10, 2, 0}, {20, 0, 0});
        CHECK(h.hit && h.body == s && std::fabs(h.point.x + 1.0f) < 1e-4f && h.normal.x < -0.999f, "ray onto sphere: x = %g", h.point.x);
        h = w.raycast({5, 10, 0}, {0, -20, 0});
        CHECK(h.hit && h.body == b && std::fabs(h.point.y - 3.0f) < 1e-4f && h.normal.y > 0.999f, "ray onto box top: y = %g", h.point.y);
        h = w.raycast({10, 2, 0}, {-10, 0, 0});
        CHECK(h.hit && h.body == b && std::fabs(h.point.x - (5.0f + 1.41421356f)) < 1e-3f, "ray onto the box corner edge: x = %g, expected %g", h.point.x, 5.0f + 1.41421356f);
        h = w.raycast({20, 5, 3}, {0, -10, 0});
        CHECK(h.hit && h.body == -1 && std::fabs(h.point.y) < 1e-5f, "ray onto the ground");
    }
    // 11. Pendulum on a ball joint: period 2*pi*sqrt(L/g) for a small swing; energy holds; the rod keeps its length.
    {
        World w; w.params.enableSleep = false;
        const float L = 2.0f, a0 = 0.1f;
        BodyDef bd; bd.position = {L * std::sin(a0), 10 - L * std::cos(a0), 0};
        int bob = w.addSphere(bd, 0.05f);
        int j = w.createBallJoint(bob, -1, {0, 10, 0});
        float e0 = w.kineticEnergy() + w.potentialEnergy();
        float prevX = w.position(bob).x, firstCross = -1, thirdCross = -1, maxStretch = 0;
        int crossings = 0;
        for (int i = 1; i <= 600; ++i) {
            w.step(kDt);
            float x = w.position(bob).x;
            if ((prevX > 0) != (x > 0)) {
                float t = (float(i) - x / (x - prevX)) * kDt;
                ++crossings;
                if (crossings == 1) firstCross = t;
                if (crossings == 3) thirdCross = t;
            }
            prevX = x;
            maxStretch = std::fmax(maxStretch, std::fabs(length(w.jointAnchorA(j) - w.jointAnchorB(j))));
        }
        float period = thirdCross - firstCross, want = 6.2831853f * std::sqrt(L / 9.81f);
        float e1 = w.kineticEnergy() + w.potentialEnergy();
        CHECK(std::fabs(period - want) < 0.02f * want, "ball-joint pendulum: period %g s, expected %g", period, want);
        CHECK(std::fabs(e1 - e0) < 0.05f * std::fabs(w.mass(bob) * 9.81f * L * (1 - std::cos(a0))) + 1e-4f, "pendulum energy %g -> %g J", e0, e1);
        CHECK(maxStretch < 0.005f, "ball joint opened by %g m", maxStretch);
    }
    // 12. A door on a hinge: swings about its axis only; a weld holds a cantilever level.
    {
        World w; w.params.enableSleep = false;
        BodyDef bd; bd.position = {0.5f, 1, 0};
        int door = w.addBox(bd, {0.5f, 1.0f, 0.05f});
        w.createHingeJoint(door, -1, {0, 1, 0}, {0, 1, 0});
        w.applyImpulse(door, {0, 0, 5}, {1, 1, 0});
        float maxTilt = 0;
        for (int i = 0; i < 240; ++i) {
            w.step(kDt);
            Vec3 axis = rotate(w.rotation(door), {0, 1, 0});
            maxTilt = std::fmax(maxTilt, 1 - axis.y);
        }
        Vec3 face = rotate(w.rotation(door), {1, 0, 0});
        // 200 kg door, 5 N*s at 1 m from the axis: omega = 5 / (m * 1^2 / 3) = 0.075 rad/s, 4 s -> 0.3 rad
        CHECK(maxTilt < 1e-3f && std::fabs(std::fabs(face.z) - std::sin(0.3f)) < 0.02f && std::fabs(w.position(door).y - 1) < 0.01f, "hinge: tilt %g, sin(turn) %g expected %g, y %g", maxTilt, face.z, std::sin(0.3f), w.position(door).y);

        World v; v.params.enableSleep = false;
        BodyDef sd; sd.type = BodyType::Static; sd.position = {0, 2, 0};
        int wall = v.addBox(sd, {0.1f, 0.5f, 0.5f});
        BodyDef bd2; bd2.position = {0.6f, 2, 0}; bd2.density = 200;
        int beam = v.addBox(bd2, {0.5f, 0.05f, 0.05f});
        v.createWeldJoint(beam, wall, {0.1f, 2, 0});
        for (int i = 0; i < 300; ++i) v.step(kDt);
        Vec3 along = rotate(v.rotation(beam), {1, 0, 0});
        CHECK(std::fabs(along.y) < 0.02f && std::fabs(v.position(beam).y - 2) < 0.02f, "weld: beam droops %g, y %g", along.y, v.position(beam).y);
    }
    // 13. Rope: holds a weight at its length, goes slack when pushed up.
    {
        World w; w.params.enableSleep = false;
        BodyDef bd; bd.position = {0, 7, 0};
        int wt = w.addBox(bd, {0.2f, 0.2f, 0.2f});
        int j = w.createDistanceJoint(wt, -1, {0, 7.2f, 0}, {0, 10, 0}, 3.0f, true);
        for (int i = 0; i < 120; ++i) w.step(kDt);
        float len = length(w.jointAnchorA(j) - w.jointAnchorB(j));
        CHECK(std::fabs(len - 3.0f) < 0.01f, "rope holds at %g m, expected 3", len);
        w.setLinearVelocity(wt, {0, 3, 0});
        w.step(kDt); w.step(kDt);
        CHECK(w.linearVelocity(wt).y > 2.0f, "slack rope pulled the weight back (vy %g)", w.linearVelocity(wt).y);
    }
    // 14. Sleep: a pile falls asleep, costs nothing, and wakes when hit.
    {
        World w; w.params.groundPlane = true;
        for (int i = 0; i < 9; ++i) { BodyDef bd; bd.position = {float(i % 3) * 1.1f, 0.5f + float(i / 3), 0}; w.addBox(bd, {0.5f, 0.5f, 0.5f}); }
        int steps = 0;
        while (w.awakeCount() > 0 && steps < 1200) { w.step(kDt); ++steps; }
        CHECK(w.awakeCount() == 0, "pile still awake after %d steps (%d awake)", steps, w.awakeCount());
        uint64_t h = w.stateHash();
        for (int i = 0; i < 60; ++i) w.step(kDt);
        // the clock is in the hash; compare poses instead
        CHECK(w.kineticEnergy() == 0 && std::fabs(w.position(8).y - 2.5f) < 0.05f, "sleeping pile moved (top y %g)", w.position(8).y);
        (void)h;
        BodyDef bd; bd.position = {-3, 0.5f, 0}; bd.linearVelocity = {10, 0, 0};
        w.addSphere(bd, 0.3f);
        int woke = 0;
        for (int i = 0; i < 60; ++i) { w.step(kDt); woke = std::max(woke, w.awakeCount()); }
        CHECK(woke >= 4, "a ball hit the sleeping pile and only %d bodies woke", woke);
        CHECK(steps < 600, "the pile took %d steps to fall asleep", steps);
    }
    // 15. Look-ahead: a ball at 300 m/s does not pass a 2 cm static plate.
    {
        for (int pass = 0; pass < 2; ++pass) {
            World w; w.params.gravity = {0, 0, 0}; w.params.continuous = pass == 0;
            BodyDef pd; pd.type = BodyType::Static; pd.position = {0, 0, 0};
            w.addBox(pd, {0.01f, 1, 1});
            BodyDef bd; bd.position = {-3, 0, 0}; bd.linearVelocity = {300, 0, 0};
            int b = w.addSphere(bd, 0.05f);
            for (int i = 0; i < 30; ++i) w.step(kDt);
            if (pass == 0) CHECK(w.position(b).x < 0, "fast ball went through the plate (x %g)", w.position(b).x);
            else CHECK(w.position(b).x > 0, "without look-ahead the ball should tunnel (x %g): the test is not testing anything", w.position(b).x);
        }
    }
    // 16. Gyroscopic term: a box spun about its middle axis tumbles (the tennis-racket effect) and keeps
    //     its angular momentum and energy; spun about its longest-inertia axis it stays put.
    {
        auto spin = [](Vec3 w0, float& flipped, float& dL, float& dE) {
            World w; w.params.gravity = {0, 0, 0};
            BodyDef bd; bd.angularVelocity = w0;
            int b = w.addBox(bd, {0.5f, 0.3f, 0.1f});
            Vec3 L0 = w.angularMomentum(); float E0 = w.kineticEnergy();
            flipped = 0;
            for (int i = 0; i < 600; ++i) {
                w.step(kDt);
                flipped = std::fmax(flipped, 1 - dot(rotate(w.rotation(b), {0, 1, 0}), Vec3{0, 1, 0}));
            }
            dL = length(w.angularMomentum() - L0) / length(L0);
            dE = std::fabs(w.kineticEnergy() - E0) / E0;
        };
        float flip, dL, dE;
        spin({0.01f, 5, 0.01f}, flip, dL, dE);
        CHECK(flip > 1.5f, "middle axis spin did not tumble (max 1-cos %g)", flip);
        CHECK(dL < 0.05f && dE < 0.1f, "tumbling box: momentum drift %g, energy drift %g", dL, dE);
        spin({0.01f, 0.01f, 5}, flip, dL, dE);
        float flipZ = 0;
        { World w; w.params.gravity = {0, 0, 0}; BodyDef bd; bd.angularVelocity = {0.01f, 0.01f, 5}; int b = w.addBox(bd, {0.5f, 0.3f, 0.1f});
          for (int i = 0; i < 600; ++i) { w.step(kDt); flipZ = std::fmax(flipZ, 1 - dot(rotate(w.rotation(b), {0, 0, 1}), Vec3{0, 0, 1})); } }
        CHECK(flipZ < 0.01f, "stable axis spin wandered (1-cos %g)", flipZ);
    }
    // 10. Determinism: a pile of 60 boxes and balls, twice, plus a golden hash.
    {
        auto run = [] {
            World w; w.params.groundPlane = true;
            Rng r(12);
            for (int i = 0; i < 60; ++i) {
                float px = r.range(-2, 2), py = r.range(1, 20), pz = r.range(-2, 2), an = r.range(-3, 3);
                BodyDef bd; bd.position = {px, py, pz}; bd.rotation = axisAngle({px, 1.0f, pz}, an);
                if (i % 3 == 0) w.addSphere(bd, 0.3f); else w.addBox(bd, {0.35f, 0.25f, 0.3f});
            }
            for (int i = 0; i < 400; ++i) w.step(kDt);
            return w.stateHash();
        };
        uint64_t a = run(), b = run();
        std::printf("3D pile hash: 0x%016" PRIx64 "\n", a);
        CHECK(a == b, "two runs of the same pile differ");
        const uint64_t golden = 0x014517ebd4bae8f6ULL;
        CHECK(a == golden, "hash differs from golden");
    }
    return finish("world3d");
}
