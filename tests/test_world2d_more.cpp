// 2D rigid bodies, second round: sleeping, fast bodies, motors, limits, welds,
// explanations, snapshots.
#include <cinttypes>
#include <cmath>
#include <cstring>

#include "check.h"
#include "d3/core/blackbox.h"
#include "d3/core/math.h"
#include "d3/physics/d2/world.h"

using namespace d3;
using namespace d3::phys::d2;

static const float kDt = 1 / 60.0f;

static int ground(World& w) {
    BodyDef bd; bd.type = BodyType::Static; bd.position = {0, -0.5f};
    int g = w.createBody(bd);
    w.addBox(g, 50, 0.5f);
    return g;
}
static int box(World& w, Vec2 p, float h = 0.5f) {
    BodyDef bd; bd.position = p;
    int b = w.createBody(bd);
    w.addBox(b, h, h);
    return b;
}
static void pile(World& w, int n) {
    Rng r(11);
    for (int i = 0; i < n; ++i) {
        float px = r.range(-3, 3), py = r.range(1, 20), an = r.range(-3, 3);
        BodyDef bd; bd.position = {px, py}; bd.angle = an;
        int b = w.createBody(bd);
        if (i % 3 == 0) w.addCircle(b, {}, 0.3f); else w.addBox(b, 0.35f, 0.25f);
    }
}

int main() {
    // 1. A pile settles and falls asleep: nobody awake, energy exactly zero, and from then
    //    on not a single bit of any position changes.
    {
        World w; ground(w);
        // walls keep the circles from rolling away for ever
        BodyDef wd; wd.type = BodyType::Static;
        int walls = w.createBody(wd);
        w.addBox(walls, 0.5f, 20, {}, {-6, 20}); w.addBox(walls, 0.5f, 20, {}, {6, 20});
        pile(w, 60);
        int steps = 0;
        while (w.awakeCount() > 0 && steps < 3000) { w.step(kDt); ++steps; }
        CHECK(w.awakeCount() == 0, "pile still has %d bodies awake after %d steps", w.awakeCount(), steps);
        CHECK(w.kineticEnergy() == 0.0f, "sleeping pile has kinetic energy %g", w.kineticEnergy());
        std::printf("pile of 60 fell asleep after %.1f s\n", double(steps) * double(kDt));
        Vec2 p0 = w.position(5); float a0 = w.angle(5);
        int contacts = w.contactCount();
        for (int i = 0; i < 600; ++i) w.step(kDt);
        CHECK(std::memcmp(&p0, &(const Vec2&)w.position(5), sizeof p0) == 0 && a0 == w.angle(5), "a sleeping body moved");
        CHECK(w.contactCount() == contacts && contacts > 60, "sleeping contacts lost: %d -> %d", contacts, w.contactCount());
        // a ball thrown in wakes what it hits, the rest of the pile follows through contacts
        BodyDef bd; bd.position = {-4, 6}; bd.linearVelocity = {10, -6};
        ShapeDef heavy; heavy.density = 5000;
        w.addCircle(w.createBody(bd), {}, 0.4f, heavy);
        int most = 0;
        for (int i = 0; i < 120; ++i) { w.step(kDt); most = std::max(most, w.awakeCount()); }
        CHECK(most >= 10, "the impact woke only %d bodies", most);
    }
    // 2. Taking away the support wakes the stack above it.
    {
        World w; ground(w);
        int bottom = box(w, {0, 0.5f}), top = -1;
        for (int i = 1; i < 5; ++i) top = box(w, {0, 0.5f + float(i)});
        for (int i = 0; i < 300; ++i) w.step(kDt);
        CHECK(w.awakeCount() == 0, "stack did not fall asleep (%d awake)", w.awakeCount());
        float y0 = w.position(top).y;
        w.destroyBody(bottom);
        for (int i = 0; i < 120; ++i) w.step(kDt);
        CHECK(std::fabs(w.position(top).y - (y0 - 1.0f)) < 0.05f, "after removing the bottom box the top is at %g, expected %g", w.position(top).y, y0 - 1.0f);
    }
    // 3. A swinging pendulum never sleeps; a body with allowSleep = false never sleeps.
    {
        World w;
        BodyDef gd; gd.type = BodyType::Static;
        int g = w.createBody(gd);
        BodyDef bd; bd.position = {1, 0};
        int b = w.createBody(bd);
        w.addCircle(b, {}, 0.2f);
        w.createRevoluteJoint(g, b, {0, 0});
        BodyDef still; still.position = {5, 5}; still.gravityScale = 0; still.allowSleep = false;
        int s = w.createBody(still);
        w.addCircle(s, {}, 0.2f);
        bool slept = false;
        for (int i = 0; i < 600; ++i) { w.step(kDt); slept = slept || !w.isAwake(b) || !w.isAwake(s); }
        CHECK(!slept, "a swinging pendulum or a no-sleep body fell asleep");
    }
    // 4. A bullet: 300 m/s at a 10 cm wall. With look-ahead it stops, without it flies through.
    for (int pass = 0; pass < 2; ++pass) {
        World w; w.params.gravity = {0, 0};
        w.params.continuous = pass == 0;
        BodyDef wd; wd.type = BodyType::Static; wd.position = {10, 0};
        w.addBox(w.createBody(wd), 0.05f, 5);
        BodyDef bd; bd.position = {0, 0}; bd.linearVelocity = {300, 0};
        int b = w.createBody(bd);
        w.addCircle(b, {}, 0.05f);
        float farthest = 0;
        for (int i = 0; i < 30; ++i) { w.step(kDt); farthest = std::fmax(farthest, w.position(b).x); }
        if (pass == 0) CHECK(farthest < 9.96f, "bullet with look-ahead reached x = %g, the wall is at 9.95", farthest);
        else CHECK(farthest > 11.0f, "without look-ahead the bullet should tunnel (reached x = %g); if it does not, this check is out of date", farthest);
    }
    // 5. A fast spinning-free box dropped from high up lands on thin ground instead of passing through.
    {
        World w;
        BodyDef gd; gd.type = BodyType::Static;
        w.addBox(w.createBody(gd), 20, 0.02f);
        BodyDef bd; bd.position = {0, 400};
        int b = w.createBody(bd);
        w.addBox(b, 0.1f, 0.1f);
        for (int i = 0; i < 900; ++i) w.step(kDt);
        CHECK(w.position(b).y > 0.0f && w.position(b).y < 0.2f, "box dropped from 400 m ended at y = %g", w.position(b).y);
    }
    // 6. Motor: a wheel on a pivot reaches the set speed; a weak motor cannot lift an arm, a strong one can.
    {
        World w; w.params.gravity = {0, 0};
        BodyDef gd; gd.type = BodyType::Static;
        int g = w.createBody(gd);
        BodyDef bd;
        int wheel = w.createBody(bd);
        w.addCircle(wheel, {}, 0.5f);
        int j = w.createRevoluteJoint(g, wheel, {0, 0});
        w.setJointMotor(j, true, 5.0f, 1000.0f);
        for (int i = 0; i < 120; ++i) w.step(kDt);
        CHECK(std::fabs(w.angularVelocity(wheel) - 5.0f) < 0.01f, "motor: wheel turns at %g rad/s, set 5", w.angularVelocity(wheel));
        // torque-limited: I = m r^2 / 2, alpha = T / I
        World w2; w2.params.gravity = {0, 0};
        int g2 = w2.createBody(gd), wheel2 = w2.createBody(bd);
        w2.addCircle(wheel2, {}, 0.5f);
        int j2 = w2.createRevoluteJoint(g2, wheel2, {0, 0});
        w2.setJointMotor(j2, true, 100.0f, 10.0f);
        for (int i = 0; i < 60; ++i) w2.step(kDt);
        float alpha = 10.0f / w2.inertia(wheel2);
        CHECK(std::fabs(w2.angularVelocity(wheel2) - alpha) / alpha < 0.01f, "torque-limited motor: %g rad/s after 1 s, T / I = %g", w2.angularVelocity(wheel2), alpha);
        for (int pass = 0; pass < 2; ++pass) {
            World w3;
            int g3 = w3.createBody(gd);
            BodyDef ad; ad.position = {1, 0};
            int arm = w3.createBody(ad);
            w3.addBox(arm, 1.0f, 0.1f);  // 400 kg, centre 1 m from the pivot: gravity torque 3924 N*m
            int j3 = w3.createRevoluteJoint(g3, arm, {0, 0});
            w3.setJointMotor(j3, true, 1.0f, pass == 0 ? 3000.0f : 6000.0f);
            for (int i = 0; i < 60; ++i) w3.step(kDt);
            if (pass == 0) CHECK(w3.position(arm).y < -0.05f, "a 3000 N*m motor held an arm that needs 3924 N*m (y = %g)", w3.position(arm).y);
            else CHECK(w3.position(arm).y > 0.5f, "a 6000 N*m motor did not lift the arm (y = %g)", w3.position(arm).y);
        }
    }
    // 7. Limits: an arm released from horizontal stops at -0.5 rad and stays there.
    {
        World w;
        BodyDef gd; gd.type = BodyType::Static;
        int g = w.createBody(gd);
        BodyDef ad; ad.position = {1, 0};
        int arm = w.createBody(ad);
        w.addBox(arm, 1.0f, 0.1f);
        int j = w.createRevoluteJoint(g, arm, {0, 0});
        w.setJointLimits(j, true, -0.5f, 0.5f);
        float lowest = 0;
        for (int i = 0; i < 600; ++i) { w.step(kDt); lowest = std::fmin(lowest, w.jointAngle(j)); }
        CHECK(lowest > -0.53f, "limit: the arm swung to %g rad, the stop is at -0.5", lowest);
        CHECK(std::fabs(w.jointAngle(j) + 0.5f) < 0.01f, "limit: the arm rests at %g rad, expected -0.5", w.jointAngle(j));
    }
    // 8. Weld: two boxes thrown with spin stay one rigid piece.
    {
        World w; w.params.gravity = {0, 0};
        BodyDef a; a.position = {0, 0}; a.linearVelocity = {1, 2}; a.angularVelocity = 3;
        BodyDef b; b.position = {1, 0}; b.linearVelocity = {1, 2 + 3};  // same rigid motion about a
        b.angularVelocity = 3;
        int ia = w.createBody(a), ib = w.createBody(b);
        ShapeDef sd; sd.mask = 0;
        w.addBox(ia, 0.5f, 0.5f, sd); w.addBox(ib, 0.5f, 0.5f, sd);
        int j = w.createWeldJoint(ia, ib, {0.5f, 0});
        float worstAngle = 0, worstGap = 0;
        for (int i = 0; i < 600; ++i) {
            w.step(kDt);
            worstAngle = std::fmax(worstAngle, std::fabs(w.jointAngle(j)));
            worstGap = std::fmax(worstGap, length(w.worldPoint(ia, {0.5f, 0}) - w.worldPoint(ib, {-0.5f, 0})));
        }
        CHECK(worstAngle < 0.01f && worstGap < 0.005f, "weld: relative angle up to %g rad, gap up to %g m", worstAngle, worstGap);
    }
    // 9. Explanations in plain words.
    {
        World w; int g = ground(w);
        int a = box(w, {0, 0.5f}), far = box(w, {10, 0.5f});
        BodyDef gd; gd.position = {0, 3};
        int ghost = w.createBody(gd);
        ShapeDef sd; sd.category = 2; sd.mask = 2;
        w.addBox(ghost, 0.5f, 0.5f, sd);
        for (int i = 0; i < 10; ++i) w.step(kDt);
        std::string e = w.explainContact(g, a);
        CHECK(e.find("holding") != std::string::npos && e.find("2 point") != std::string::npos, "explainContact: %s", e.c_str());
        CHECK(w.whyNotColliding(a, far).find("m apart") != std::string::npos, "whyNotColliding (far): %s", w.whyNotColliding(a, far).c_str());
        CHECK(w.whyNotColliding(a, ghost).find("filter") != std::string::npos, "whyNotColliding (filter): %s", w.whyNotColliding(a, ghost).c_str());
        CHECK(w.whyNotColliding(g, g).find("same body") != std::string::npos, "whyNotColliding (same)");
        CHECK(w.whyNotColliding(g, a).find("do collide") != std::string::npos, "whyNotColliding (touching): %s", w.whyNotColliding(g, a).c_str());
        std::printf("explainContact: %s", e.c_str());
    }
    // 10. Snapshots: a copy continues bit for bit like the original; the black box rewinds.
    {
        World w; ground(w); pile(w, 40);
        BlackBox<World> box(64, 5);
        uint64_t at300 = 0;
        World mid;
        for (int i = 1; i <= 300; ++i) {
            w.step(kDt);
            box.record(w, i);
            if (i == 100) mid = w;
            if (i == 300) at300 = w.stateHash();
        }
        for (int i = 100; i < 300; ++i) mid.step(kDt);
        CHECK(mid.stateHash() == at300, "a copy taken at step 100 ended differently at step 300");
        World back;
        long got = box.restore(250, back);
        CHECK(got == 250 && box.oldest() == 5 && box.size() == 60, "black box: restored step %ld, oldest %ld, %zu snapshots", got, box.oldest(), box.size());
        BlackBox<int> small(4);  // the ring forgets the oldest
        for (int i = 1; i <= 10; ++i) small.record(i * 100, i);
        int v = 0;
        CHECK(small.oldest() == 7 && small.restore(8, v) == 8 && v == 800 && small.restore(3, v) == -1, "black box ring: oldest %ld", small.oldest());
        for (long i = got; i < 300; ++i) back.step(kDt);
        CHECK(back.stateHash() == at300, "replay from the black box ended differently");
        std::printf("2D pile (40) hash at step 300: 0x%016" PRIx64 "\n", at300);
        const uint64_t golden = 0x939acfdae3ae51b7ULL;
        CHECK(at300 == golden, "hash differs from golden");
    }
    // 11. Sensors: rays pass through them, overlaps are reported as sensor pairs; touchingPairs lists what rests.
    {
        World w; ground(w);
        BodyDef zd; zd.type = BodyType::Static; zd.position = {0, 1.0f};
        int zone = w.createBody(zd);
        ShapeDef sd; sd.sensor = true;
        int zs = w.addBox(zone, 1.0f, 1.0f, sd);
        RayHit h = w.raycast({0, 5}, {0, -10});
        CHECK(h.hit && h.shape != zs && h.point.y < 0.05f, "ray stopped at a sensor (y %.3f)", double(h.point.y));
        BodyDef bd; bd.type = BodyType::Dynamic; bd.position = {0, 0.5f};
        int box = w.createBody(bd);
        int bs = w.addBox(box, 0.25f, 0.25f);
        bool sensorBegan = false, solidBegan = false;
        for (int i = 0; i < 120; ++i) {
            w.step(kDt);
            for (const ContactEvent& e : w.contactEvents()) {
                if (!e.began) continue;
                if (e.sensor) sensorBegan = true; else solidBegan = true;
            }
        }
        CHECK(sensorBegan && solidBegan, "begin events: sensor %d, solid %d", int(sensorBegan), int(solidBegan));
        bool inZone = false, onGround = false;
        for (const TouchingPair& t : w.touchingPairs()) {
            const bool mine = t.shapeA == bs || t.shapeB == bs;
            if (mine && t.sensor && (t.shapeA == zs || t.shapeB == zs)) inZone = true;
            if (mine && !t.sensor) onGround = true;
        }
        CHECK(inZone && onGround && w.shapeIsSensor(zs) && !w.shapeIsSensor(bs), "touching pairs: zone %d, ground %d", int(inZone), int(onGround));
    }
    return finish("world2d_more");
}
