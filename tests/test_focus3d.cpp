// Big worlds: what is far from every player stops in time and goes on when one comes near.
#include "check.h"
#include "d3/physics/d3/simulation.h"
#include <chrono>
#include <cinttypes>
#include <cmath>
using namespace d3;
using namespace d3::phys::dim3;

static const float kDt = 1.0f / 60;

static int boxAt(World& w, const DVec3& at, Vec3 v = {}) { BodyDef d; d.position = at; d.linearVelocity = v; return w.addBox(d, {0.5f, 0.5f, 0.5f}); }

int main() {
    {   // stopped in the air, goes on along the same parabola
        World w; w.params.groundPlane = true;
        const DVec3 me{0, 0, 0};
        const int far = boxAt(w, {2000, 400, 0}, {3, 0, 0}), near = boxAt(w, {10, 400, 0}, {3, 0, 0});
        w.setFocus(&me, 1, 1000);
        for (int i = 0; i < 240; ++i) w.step(kDt);
        CHECK(w.isHeld(far) && !w.isAwake(far) && w.isAwake(near), "far one held %d", w.isHeld(far));
        const DVec3 there = w.worldPosition(far);
        CHECK(there.y > 395, "fell on to %g m", there.y);
        const DVec3 now{1500, 0, 0};
        const uint64_t before = w.stateHash();
        World twin(w);
        CHECK(twin.stateHash() == before, "a copy differs");
        for (World* q : {&w, &twin}) { q->setFocus(&now, 1, 1000); for (int i = 0; i < 480; ++i) q->step(kDt); }
        CHECK(!w.isHeld(far) && w.isAwake(far), "still held");
        CHECK(w.stateHash() == twin.stateHash(), "a copy goes another way");
        CHECK(w.isHeld(near), "the other one goes on");
        // compared with one that was never held: the same state after the same number of its own steps
        World u; u.params.groundPlane = true;
        const int free = boxAt(u, {2000, 400, 0}, {3, 0, 0});
        bool met = false;
        for (int i = 0; i < 600 && !met; ++i) { u.step(kDt); met = u.worldPosition(free).y == w.worldPosition(far).y && u.linearVelocity(free).y == w.linearVelocity(far).y && u.worldPosition(free).x == w.worldPosition(far).x; }
        CHECK(met, "it did not go on along its way, y %g v %g", w.worldPosition(far).y, double(w.linearVelocity(far).y));
    }
    {   // pushes, hits and orders reach what is held
        World w; w.params.gravity = {}; const DVec3 me;
        const int a = boxAt(w, {500, 0, 0}, {1, 0, 0}), b = boxAt(w, {600, 0, 0}, {1, 0, 0}), c = boxAt(w, {700, 0, 0}, {1, 0, 0}), d = boxAt(w, {800, 0, 0}, {1, 0, 0});
        BodyDef shot; shot.position = {790, 0, 0}; shot.linearVelocity = {20, 0, 0}; shot.allowSleep = false;
        w.setFocus(&me, 1, 100);
        for (int i = 0; i < 60; ++i) w.step(kDt);
        for (int q : {a, b, c, d}) CHECK(w.isHeld(q), "body %d goes on", q);
        w.setLinearVelocity(a, {}); CHECK(!w.isHeld(a) && lengthSq(w.linearVelocity(a)) == 0, "stopping a held one: v %g", double(w.linearVelocity(a).x));
        w.applyImpulse(b, {w.mass(b), 0, 0}, w.centerOfMass(b)); CHECK(std::fabs(w.linearVelocity(b).x - 2) < 1e-5f, "a push on a held one: v %g instead of 2", double(w.linearVelocity(b).x));
        w.addSphere(shot, 0.3f);
        for (int i = 0; i < 40; ++i) w.step(kDt);
        CHECK(w.isAwake(d) && w.linearVelocity(d).x > 1.5f, "hit by a shot: v %g", double(w.linearVelocity(d).x));
        CHECK(w.isHeld(c), "nobody touched it");
        w.destroyBody(c); const int e = boxAt(w, {700, 0, 0}, {2, 0, 0});
        CHECK(!w.isHeld(e) && w.linearVelocity(e).x == 2, "a new body in the old slot");
        w.setFocus(nullptr, 0, 0);
        for (int i = 0; i < 9; ++i) w.step(kDt);
        for (int q : {a, b, d, e}) CHECK(!w.isHeld(q), "held without a focus");
    }
    {   // an island on the border stays whole; two players; nonsense
        World w; w.params.groundPlane = true;
        std::vector<int> tower;
        for (int i = 0; i < 6; ++i) tower.push_back(boxAt(w, {95.0 + 2.4 * i, 0.5, 0}));
        for (int i = 0; i + 1 < 6; ++i) { const DVec3 mid{96.2 + 2.4 * i, 0.5, 0}; w.createBallJoint(tower[size_t(i)], tower[size_t(i + 1)], mid); }
        for (int q : tower) w.setAngularVelocity(q, {0, 3, 0});
        const DVec3 us[2] = {{0, 0, 0}, {5000, 0, 0}};
        w.params.timeToSleep = 0.3f;
        w.setFocus(us, 2, 100);
        for (int i = 0; i < 30; ++i) w.step(kDt);
        for (int q : tower) CHECK(!w.isHeld(q), "half an island held");
        const DVec3 bad{NAN, 0, 0}; w.setFocus(&bad, 1, 10); w.setFocus(us, 2, INFINITY); w.setFocus(us, -5, 10); w.step(kDt);
        CHECK(std::isfinite(w.worldPosition(tower[0]).x), "nonsense");
    }
    {   // price of 6400 falling and rolling things in a world of 20 km, with and without; threads agree
        uint64_t h[2]; double ms[2] = {}; int awake[2] = {};
        for (int k = 0; k < 2; ++k) for (int threads : {1, 3}) {
            SimulationDef sd; sd.threads = threads; Simulation s(sd);
            s.world.params.groundPlane = true; s.focusRadius = k ? 1000.0f : 0.0f;
            for (int x = 0; x < 40; ++x) for (int z = 0; z < 40; ++z) for (int y = 0; y < 4; ++y) boxAt(s.world, {500.0 * (x - 20), 1 + 1.3 * y, 500.0 * (z - 20)}, {float(x % 5) + 2, 0, float(z % 3)});
            for (int i = 0; i < 90; ++i) {
                s.viewer = {i * 40.0, 0, 0};
                const auto t = std::chrono::steady_clock::now(); s.step(kDt);
                if (threads == 1 && i >= 60) ms[k] += std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t).count() / 30;
            }
            awake[k] = s.world.awakeCount();
            if (threads == 1) h[k] = s.stateHash(); else CHECK(h[k] == s.stateHash(), "threads, focus %d", k);
        }
        CHECK(awake[1] * 20 < awake[0], "%d awake of %d", awake[1], awake[0]);
        std::printf("20 km, 6400 bodies: %.2f ms everywhere (%d awake), %.2f ms with a focus of 1 km (%d awake)\n", ms[0], awake[0], ms[1], awake[1]);
        CHECK(h[1] == 0x5770ed33dd84c4aaull, "golden hash");
        std::printf("focus3d hash: 0x%016" PRIx64 "\n", h[1]);
    }
    return finish("focus3d");
}
