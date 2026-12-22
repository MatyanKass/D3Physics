// 2D rigid bodies against textbook mechanics.
#include <cinttypes>
#include <cmath>

#include "check.h"
#include "d3/core/math.h"
#include "d3/physics/d2/world.h"

using namespace d3;
using namespace d3::phys::d2;

static const float kDt = 1 / 60.0f;

static int ground(World& w, float y = 0, float friction = 0.6f) {
    BodyDef bd; bd.type = BodyType::Static; bd.position = {0, y - 0.5f};
    int g = w.createBody(bd);
    ShapeDef sd; sd.friction = friction;
    w.addBox(g, 50, 0.5f, sd);
    return g;
}
static int box(World& w, Vec2 p, float h = 0.5f, float friction = 0.6f, float angle = 0) {
    BodyDef bd; bd.position = p; bd.angle = angle;
    int b = w.createBody(bd);
    ShapeDef sd; sd.friction = friction;
    w.addBox(b, h, h, sd);
    return b;
}

int main() {
    // 1. Free fall: y = -g t^2 / 2.
    {
        World w;
        BodyDef bd; bd.position = {0, 100};
        int b = w.createBody(bd);
        w.addCircle(b, {}, 0.5f);
        for (int i = 0; i < 120; ++i) w.step(kDt);
        float want = 100 - 0.5f * 9.81f * 4.0f;
        CHECK(std::fabs(w.position(b).y - want) < 0.05f, "free fall: y = %g, expected %g", w.position(b).y, want);
        CHECK(std::fabs(w.linearVelocity(b).y + 19.62f) < 1e-3f, "free fall: v = %g", w.linearVelocity(b).y);
        CHECK(std::fabs(w.mass(b) - 1000 * 3.14159265f * 0.25f) < 0.01f, "circle mass %g", w.mass(b));
    }
    // 2. A box at rest stays at rest; mass and inertia of a box.
    {
        World w; ground(w);
        int b = box(w, {0, 0.5f});
        CHECK(std::fabs(w.mass(b) - 1000.0f) < 1e-2f, "box mass %g", w.mass(b));
        CHECK(std::fabs(w.inertia(b) - 1000.0f * 2.0f / 12.0f) < 0.05f, "box inertia %g, expected m(w^2+h^2)/12 = 166.67", w.inertia(b));
        for (int i = 0; i < 300; ++i) w.step(kDt);
        CHECK(length(w.linearVelocity(b)) < 1e-3f && std::fabs(w.angularVelocity(b)) < 1e-3f, "resting box moves: v = %g", length(w.linearVelocity(b)));
        CHECK(std::fabs(w.position(b).y - 0.5f) < 0.01f, "resting box at y = %g", w.position(b).y);
        CHECK(w.contactCount() == 1, "contacts %d", w.contactCount());
    }
    // 3. Stack of 10 boxes stands for 10 s.
    {
        World w; ground(w);
        int top = -1;
        for (int i = 0; i < 10; ++i) top = box(w, {0, 0.5f + float(i)});
        for (int i = 0; i < 600; ++i) w.step(kDt);
        // settling the initial 8 cm shifts the top by about a centimetre; after that it must stand
        CHECK(std::fabs(w.position(top).x) < 0.02f, "stack: top box moved %g m sideways while settling", w.position(top).x);
        float x10 = w.position(top).x;
        for (int i = 0; i < 600; ++i) w.step(kDt);
        CHECK(std::fabs(w.position(top).x - x10) < 0.001f, "stack: top box creeps %g m in 10 s", w.position(top).x - x10);
        // 10 contacts each keep linearSlop (5 mm) of overlap, and soft contacts compress under load
        CHECK(w.position(top).y < 9.5f && w.position(top).y > 9.4f, "stack: top box at y = %g, expected 9.40..9.50", w.position(top).y);
        CHECK(w.kineticEnergy() < 1e-2f, "stack: kinetic energy %g J", w.kineticEnergy());
    }
    // 4. Pyramid with a base of 10 stays put.
    {
        World w; ground(w);
        for (int row = 0; row < 10; ++row)
            for (int k = 0; k < 10 - row; ++k) box(w, {float(k) - 0.5f * float(9 - row), 0.5f + float(row)}, 0.5f);
        for (int i = 0; i < 300; ++i) w.step(kDt);
        CHECK(w.kineticEnergy() < 0.05f, "pyramid: kinetic energy %g J after 5 s", w.kineticEnergy());
    }
    // 5. Friction on a 30 degree slope: holds when mu > tan, slides with a = g (sin - mu cos) otherwise.
    for (int pass = 0; pass < 2; ++pass) {
        float mu = pass == 0 ? 0.7f : 0.3f, th = 0.5235987756f;
        World w;
        BodyDef gd; gd.type = BodyType::Static; gd.angle = -th;
        int g = w.createBody(gd);
        ShapeDef sd; sd.friction = mu;
        w.addBox(g, 100, 0.5f, sd, {0, -0.5f});
        Vec2 along = {std::cos(th), -std::sin(th)}, up = {std::sin(th), std::cos(th)};
        BodyDef bd; bd.position = up * 0.5f; bd.angle = -th;
        int b = w.createBody(bd);
        w.addBox(b, 0.5f, 0.5f, sd);
        Vec2 p0 = w.position(b);
        for (int i = 0; i < 60; ++i) w.step(kDt);
        float v1 = dot(w.linearVelocity(b), along);
        for (int i = 0; i < 60; ++i) w.step(kDt);
        float v2 = dot(w.linearVelocity(b), along);
        float s = dot(w.position(b) - p0, along);
        if (pass == 0) CHECK(std::fabs(s) < 0.01f, "slope mu 0.7: box slid %g m, must hold", s);
        else {
            float a = 9.81f * (std::sin(th) - mu * std::cos(th));
            CHECK(std::fabs((v2 - v1) - a) / a < 0.01f, "slope mu 0.3: acceleration %g m/s^2, expected %g", v2 - v1, a);
            CHECK(std::fabs(s - 2.0f * a) / (2.0f * a) < 0.05f, "slope mu 0.3: slid %g m in 2 s, expected %g", s, 2.0f * a);
        }
    }
    // 6. Rolling without slipping: a disc on a slope accelerates at (2/3) g sin.
    {
        float th = 0.2f;
        World w;
        BodyDef gd; gd.type = BodyType::Static; gd.angle = -th;
        int g = w.createBody(gd);
        ShapeDef sd; sd.friction = 1.0f;
        w.addBox(g, 100, 0.5f, sd, {0, -0.5f});
        Vec2 along = {std::cos(th), -std::sin(th)}, up = {std::sin(th), std::cos(th)};
        BodyDef bd; bd.position = up * 0.5f;
        int b = w.createBody(bd);
        w.addCircle(b, {}, 0.5f, sd);
        Vec2 p0 = w.position(b);
        for (int i = 0; i < 180; ++i) w.step(kDt);
        float s = dot(w.position(b) - p0, along), want = 0.5f * (2.0f / 3.0f) * 9.81f * std::sin(th) * 9.0f;
        CHECK(std::fabs(s - want) / want < 0.03f, "rolling disc: %g m in 3 s, expected %g", s, want);
        float slip = dot(w.linearVelocity(b), along) + w.angularVelocity(b) * 0.5f;
        CHECK(std::fabs(slip) < 0.02f, "rolling disc slips at %g m/s", slip);
    }
    // 7. Restitution 0.5: rebound height = e^2 * drop height.
    {
        World w;
        BodyDef gd; gd.type = BodyType::Static;
        int g = w.createBody(gd);
        ShapeDef sd; sd.restitution = 0.5f;
        w.addBox(g, 50, 0.5f, sd, {0, -0.5f});
        BodyDef bd; bd.position = {0, 2.5f};
        int b = w.createBody(bd);
        w.addCircle(b, {}, 0.5f, sd);
        float peak = 0;
        bool bounced = false;
        for (int i = 0; i < 240; ++i) {
            w.step(1 / 240.0f);
            if (w.linearVelocity(b).y > 0) bounced = true;
            if (bounced) peak = std::fmax(peak, w.position(b).y - 0.5f);
            if (bounced && w.linearVelocity(b).y < 0) break;
        }
        CHECK(std::fabs(peak - 0.5f) < 0.03f, "bounce: rebound height %g m, expected 0.25 * 2 = 0.5", peak);
    }
    // 8. Head-on elastic collision of equal discs: velocities swap, momentum and energy kept.
    {
        World w; w.params.gravity = {0, 0};
        ShapeDef sd; sd.restitution = 1.0f; sd.friction = 0;
        BodyDef a; a.position = {-2, 0}; a.linearVelocity = {3, 0};
        BodyDef b; b.position = {2, 0};
        int ia = w.createBody(a), ib = w.createBody(b);
        w.addCircle(ia, {}, 0.5f, sd); w.addCircle(ib, {}, 0.5f, sd);
        float e0 = w.kineticEnergy();
        Vec2 p0 = w.linearMomentum();
        for (int i = 0; i < 180; ++i) w.step(kDt);
        CHECK(std::fabs(w.linearVelocity(ia).x) < 0.03f && std::fabs(w.linearVelocity(ib).x - 3.0f) < 0.03f, "elastic: v = %g, %g, expected 0, 3", w.linearVelocity(ia).x, w.linearVelocity(ib).x);
        CHECK(length(w.linearMomentum() - p0) / length(p0) < 1e-5f, "elastic: momentum changed by %g", length(w.linearMomentum() - p0) / length(p0));
        CHECK(std::fabs(w.kineticEnergy() - e0) / e0 < 0.02f, "elastic: energy changed by %g", (w.kineticEnergy() - e0) / e0);
    }
    // 9. Momentum in a weightless scramble of 40 bodies: only internal forces, so it is conserved.
    {
        World w; w.params.gravity = {0, 0};
        Rng r(3);
        for (int i = 0; i < 40; ++i) {
            BodyDef bd;
            float px = r.range(-4, 4), py = r.range(-4, 4), vx = r.range(-3, 3), vy = r.range(-3, 3), av = r.range(-3, 3);
            bd.position = {px, py}; bd.linearVelocity = {vx, vy}; bd.angularVelocity = av;
            int b = w.createBody(bd);
            if (i & 1) w.addCircle(b, {}, 0.3f); else w.addBox(b, 0.3f, 0.25f);
        }
        Vec2 p0 = w.linearMomentum();
        float l0 = w.angularMomentum(), scale = 0;
        for (int i = 0; i < 40; ++i) scale += w.mass(i) * 3.0f;
        float e0 = w.kineticEnergy();
        for (int i = 0; i < 300; ++i) w.step(kDt);
        CHECK(length(w.linearMomentum() - p0) / scale < 1e-4f, "scramble: linear momentum drift %g", length(w.linearMomentum() - p0) / scale);
        CHECK(std::fabs(w.angularMomentum() - l0) / (scale * 4.0f) < 2e-3f, "scramble: angular momentum drift %g", std::fabs(w.angularMomentum() - l0) / (scale * 4.0f));
        CHECK(w.kineticEnergy() <= e0 * 1.001f, "scramble: energy grew from %g to %g J", e0, w.kineticEnergy());
    }
    // 10. Pendulum on a revolute joint: T = 2 pi sqrt(I_pivot / (m g L)).
    {
        World w;
        BodyDef gd; gd.type = BodyType::Static;
        int g = w.createBody(gd);
        float L = 2.0f, r = 0.2f, a0 = 0.1f;
        BodyDef bd; bd.position = {L * std::sin(a0), -L * std::cos(a0)};
        int b = w.createBody(bd);
        w.addCircle(b, {}, r);
        w.createRevoluteJoint(g, b, {0, 0});
        float prev = w.position(b).x, tFirst = -1, tLast = -1;
        int crossings = 0;
        for (int i = 0; i < 1200; ++i) {
            w.step(kDt);
            float x = w.position(b).x;
            if (prev > 0 && x <= 0) {  // downward crossings only: one per period
                float t = (float(i) + prev / (prev - x)) * kDt;
                if (tFirst < 0) tFirst = t;
                tLast = t; ++crossings;
            }
            prev = x;
        }
        float T = (tLast - tFirst) / float(crossings - 1);
        float want = 2 * 3.14159265f * std::sqrt((0.5f * r * r + L * L) / (9.81f * L));
        CHECK(std::fabs(T - want) / want < 0.01f, "pendulum: period %g s, expected %g", T, want);
        CHECK(std::fabs(length(w.position(b)) - L) < 2e-3f, "pendulum: arm length drifted to %g", length(w.position(b)));
    }
    // 11. Chain of 10 links hangs without stretching; distance joint and rope.
    {
        World w;
        BodyDef gd; gd.type = BodyType::Static;
        int g = w.createBody(gd), prev = g;
        ShapeDef sd; sd.mask = 0;  // links do not collide
        for (int i = 0; i < 10; ++i) {
            BodyDef bd; bd.position = {0.5f + float(i), 0};
            int b = w.createBody(bd);
            w.addBox(b, 0.5f, 0.1f, sd);
            w.createRevoluteJoint(prev, b, {float(i), 0});
            prev = b;
        }
        for (int i = 0; i < 600; ++i) w.step(kDt);
        float reach = length(w.worldPoint(prev, {0.5f, 0}));
        CHECK(reach < 10.03f, "chain: tip is %g m from the anchor, links are 10 m in total", reach);
        World w2;
        int g2 = w2.createBody(gd);
        BodyDef bd; bd.position = {1, 0};
        int b = w2.createBody(bd);
        w2.addCircle(b, {}, 0.2f);
        w2.createDistanceJoint(g2, b, {0, 0}, {1, 0}, 1.5f, true);  // rope 1.5 m, starts slack
        float maxLen = 0;
        for (int i = 0; i < 300; ++i) { w2.step(kDt); maxLen = std::fmax(maxLen, length(w2.position(b))); }
        CHECK(maxLen < 1.52f && maxLen > 1.45f, "rope: longest stretch %g m, rope is 1.5 m", maxLen);
    }
    // 12. Ray casts.
    {
        World w; ground(w);
        int b = box(w, {3, 0.5f});
        BodyDef cd; cd.position = {-3, 2};
        int c = w.createBody(cd);
        w.addCircle(c, {}, 1.0f);
        RayHit h = w.raycast({3, 5}, {0, -10});
        CHECK(h.hit && h.body == b && std::fabs(h.point.y - 1.0f) < 1e-5f && h.normal.y > 0.999f, "ray onto box: y = %g", h.point.y);
        h = w.raycast({-10, 2}, {20, 0});
        CHECK(h.hit && h.body == c && std::fabs(h.point.x + 4.0f) < 1e-5f && h.normal.x < -0.999f, "ray onto disc: x = %g", h.point.x);
        h = w.raycast({0, 5}, {0, 3});
        CHECK(!h.hit, "ray into the sky hit something");
        CHECK(w.overlapPoint({3, 0.5f}) >= 0 && w.overlapPoint({0, 3}) < 0, "point overlap");
    }
    // 13. Determinism: same scene twice, and a golden hash for other platforms.
    {
        auto run = [] {
            World w; ground(w);
            Rng r(11);
            for (int i = 0; i < 60; ++i) {
                float px = r.range(-3, 3), py = r.range(1, 20), an = r.range(-3, 3);
                BodyDef bd; bd.position = {px, py}; bd.angle = an;
                int b = w.createBody(bd);
                if (i % 3 == 0) w.addCircle(b, {}, 0.3f); else w.addBox(b, 0.35f, 0.25f);
            }
            for (int i = 0; i < 400; ++i) w.step(kDt);
            return w.stateHash();
        };
        uint64_t a = run(), b = run();
        std::printf("2D pile hash: 0x%016" PRIx64 "\n", a);
        CHECK(a == b, "two runs of the same pile differ");
        const uint64_t golden = 0x8b2e8d0bb1ea5867ULL;
        CHECK(a == golden, "pile hash 0x%016" PRIx64 " differs from golden 0x%016" PRIx64, a, golden);
    }
    return finish("world2d");
}
