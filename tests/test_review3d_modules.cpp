// D3 Physics 3D: faults that a reader of the modules around the core found. Each block failed before its fix.
#include <cmath>
#include <memory>
#include <vector>

#include "check.h"
#include "d3/core/detmath.h"
#include "d3/physics/d3/simulation.h"

using namespace d3;
using namespace d3::phys::dim3;

static constexpr float dt = 1.0f / 60.0f;

static WaterDesc pool(int cells = 32) {
    WaterDesc d;
    d.nx = d.nz = cells; d.cell = 0.25f; d.edge = WaterDesc::Wall;
    return d;
}

static void water() {
    // The copy of a lake had no room for splashes: a stone that fell into it made none.
    {
        Simulation s;
        s.water(pool()).setGround([](double, double) { return -1.0; });
        s.water().fill(0);
        s.step(dt);
        const auto c = s.clone();
        int most[2] = {0, 0};
        Simulation* both[2] = {&s, c.get()};
        for (int k = 0; k < 2; ++k) {
            BodyDef b;
            b.position = {0, 0.6, 0}; b.linearVelocity = {0, -6, 0}; b.density = 2500;
            both[k]->world.addSphere(b, 0.15f);
            for (int i = 0; i < 60; ++i) { both[k]->step(dt); most[k] = std::max(most[k], int(both[k]->water().drops().size())); }
        }
        CHECK(most[0] > 0 && most[1] == most[0], "drops of the splash: %d in the lake, %d in its copy", most[0], most[1]);
        CHECK(s.stateHash() == c->stateHash(), "a lake and its copy part");
    }
    // A body in the slot of a destroyed one was taken for the old one: the change of speed counted as a push
    // from outside, and questions about the old id got the answer for the new body.
    {
        float up[2];
        for (int k = 0; k < 2; ++k) {
            World w;
            WaterSurface lake(pool());
            lake.setGround([](double, double) { return -2.0; });
            lake.fill(0);
            BodyDef b;
            b.density = 500;
            b.position = {0, -1, 0};
            int old = -1;
            if (k) {
                BodyDef fast = b;
                fast.linearVelocity = {8, 0, 0};
                old = w.addSphere(fast, 0.2f);
                lake.step(dt, &w);
                w.step(dt);
                CHECK(lake.bodyWater(old).found, "a ball under water is not found");
                w.destroyBody(old);
                w.step(dt);     // the slot is free only after a step of the world
                w.step(dt);
            } else { lake.step(dt, &w); w.step(dt); }
            const int ball = w.addSphere(b, 0.2f);
            CHECK(k == 0 || !lake.bodyWater(ball).found, "a new body has the forces of the last one in its slot");
            lake.step(dt, &w);
            w.step(dt);
            up[k] = w.linearVelocity(ball).x;
            CHECK(k == 0 || !lake.bodyWater(old).found, "a destroyed body still floats");
        }
        CHECK(std::fabs(up[1] - up[0]) < 0.05f, "a new ball in a used slot starts sideways with %.3f m/s instead of %.3f", up[1], up[0]);
    }
}

static void levels() {
    // Depth is counted in 32 bits: ground 1800 m down and a level 1800 m up made a negative depth.
    WaterSurface lake(pool(16));
    lake.setGround([](double, double) { return -1800.0; });
    lake.fill(1800);
    const WaterSample a = lake.sample(0, 0);
    CHECK(a.wet && a.depth > 1500 && lake.volume() > 0, "depth %g, volume %g", a.depth, double(lake.volume()));
}

// Rafts rocked for ever, and stronger with time: the water got work from them that they did not do.
static void raft() {
    struct Case { float half, high, density; bool sea; } cases[] = {{1, 0.4f, 500, true}, {1, 0.2f, 300, true}, {0.5f, 0.2f, 300, false}};
    for (const Case& k : cases) {
        World w;
        WaterDesc d;
        d.nx = d.nz = 40; d.cell = 0.2f; d.seaLevel = 0.8f;
        d.edge = k.sea ? WaterDesc::Sea : WaterDesc::Wall;
        WaterSurface lake(d);
        lake.setGround([](double, double) { return 0.0; });
        lake.fill(0.8);
        BodyDef b;
        b.density = k.density;
        b.position = {0, 0.8 + double(k.high) * (1 - 2 * double(k.density) / 1000) + 0.12, 0};     // 12 cm above its place
        const int raft = w.addBox(b, {k.half, k.high, k.half});
        const float m = w.mass(raft);
        const int64_t water = lake.volumeUnits() - lake.inflowUnits();
        w.params.enableSleep = false;
        float speed = 0, tilt = 0;
        double low = 9, top = -9;
        for (int i = 0; i < 90 * 60; ++i) {
            lake.step(dt, &w);
            w.step(dt);
            if (i < 70 * 60) continue;
            const Vec3 up = rotate(w.rotation(raft), {0, 1, 0});
            speed = std::fmax(speed, length(w.linearVelocity(raft)));
            tilt = std::fmax(tilt, std::sqrt(up.x * up.x + up.z * up.z));
            const double y = double(w.position(raft).y);
            low = std::min(low, y); top = std::max(top, y);
        }
        CHECK(top - low < 0.025 && speed < 0.06f && tilt < 0.03f, "raft of %g kg after 70 s: bobs by %g m, %g m/s, tilt %g", m, top - low, speed, tilt);
        CHECK(lake.kineticEnergy() < 10, "raft of %g kg: %g J in the water", m, double(lake.kineticEnergy()));
        CHECK(lake.volumeUnits() - lake.inflowUnits() == water, "water made or lost under a raft");
        const double draught = 0.8 + double(k.high) * (1 - 2 * double(k.density) / 1000) + (k.sea ? 0 : double(m) / 1000 / 64);
        CHECK(std::fabs(0.5 * (low + top) - draught) < 0.01, "raft of %g kg floats at %g, Archimedes says %g", m, 0.5 * (low + top), draught);
        w.params.enableSleep = true;
        for (int i = 0; i < 20 * 60 && w.isAwake(raft); ++i) { lake.step(dt, &w); w.step(dt); }
        CHECK(!w.isAwake(raft), "a raft of %g kg at rest never sleeps", m);
    }
}

// The ground taken from the world again and again, as a game does whose level changes.
static void beds() {
    World w;
    BodyDef b;
    b.type = BodyType::Static;
    b.position = {0, -0.5, 0}; w.addBox(b, {60, 0.5f, 60});
    b.position = {-2, 2, 0}; w.addBox(b, {0.8f, 0.1f, 4});      // a bridge, 1.1 m above the water
    b.position = {2, 0.2, 0}; w.addBox(b, {0.6f, 0.2f, 0.6f});  // a step under water, 0.4 m high
    WaterSurface lake(pool());
    lake.setGroundFrom(w, 10, -10, -3);
    CHECK(std::fabs(lake.sample(-2, 0).surface - 0) < 1e-3 && std::fabs(lake.sample(2, 0).surface - 0.4) < 1e-3, "bed under a bridge at %g, on a step %g", lake.sample(-2, 0).surface, lake.sample(2, 0).surface);
    lake.fill(0.8);
    const int64_t before = lake.volumeUnits();
    lake.push(0, 1, 1.5f, {1.5f, 0, 0});
    double wave[2] = {0, 0};
    float energy[2] = {0, 0};
    for (int i = 0; i < 1200; ++i) {
        if (i % 10 == 0) lake.setGroundFrom(w, 10, -10, -3);
        lake.step(dt, &w);
        double lo = 9, hi = -9;
        for (int q = 0; q < 32; ++q) { const double y = lake.sample(-3.9 + 0.25 * q, 0.9).surface; lo = std::min(lo, y); hi = std::max(hi, y); }
        if (i < 120 || i >= 1080) { wave[i > 600] = std::max(wave[i > 600], hi - lo); energy[i > 600] = std::fmax(energy[i > 600], float(lake.kineticEnergy())); }
    }
    CHECK(wave[1] < 0.5 * wave[0] && energy[1] < 0.5f * energy[0], "waves of %g m, %g J became %g m, %g J", wave[0], energy[0], wave[1], energy[1]);
    CHECK(lake.volumeUnits() == before, "volume %lld became %lld", (long long)before, (long long)lake.volumeUnits());
    const WaterSample under = lake.sample(-2, 0), on = lake.sample(2, 0);
    CHECK(std::fabs(under.depth - 0.8) < 0.1 && std::fabs(on.depth - 0.4) < 0.1, "depth %g under the bridge, %g on the step", under.depth, on.depth);
}

// A wrong number in a parameter went into bodies and drops: nan, or a crate shot off with 1000 m/s.
static void odd() {
    for (float x : {std::nanf(""), INFINITY, -INFINITY, 1e30f, -1e30f}) for (int which = 0; which < 10; ++which) {
        World w;
        WaterSurface lake(pool());
        lake.setGround([](double, double) { return -1.0; });
        lake.fill(0);
        BodyDef b;
        b.density = 500; b.position = {0, 0.5, 0}; b.linearVelocity = {2, -6, 0};
        const int box = w.addBox(b, {0.4f, 0.2f, 0.4f});
        float* p[] = {&lake.params.gravity, &lake.params.density, &lake.params.formDrag, &lake.params.skinFriction, &lake.params.addedMass,
                      &lake.params.damping, &lake.params.quality, &lake.params.jetEnergy, &lake.params.crown, &lake.params.dropDrag};
        float most = 0;
        bool sound = true;
        for (int i = 0; i < 80; ++i) {
            if (i == 20) *p[which] = x;
            lake.step(dt, &w); w.step(dt);
            const float v = length(w.linearVelocity(box));
            most = v < 1e6f ? std::fmax(most, v) : 1e6f;
            for (const SprayDrop& o : lake.drops()) sound = sound && std::isfinite(o.position.x + double(length(o.velocity)));
        }
        CHECK(most < 50 && sound && std::isfinite(lake.sample(1, 1).surface), "water parameter %d = %g: a crate of %g m/s, drops %s", which, x, most, sound ? "sound" : "nan");
    }
}

static void soft() {
    // Light things at the end of a rope, held at their centre or by a handle. They were thrown to and fro, farther
    // every step, to infinity. Nothing here falls more than its own length: 2 m, so 6.3 m/s, and what is
    // on a lever may be some times as fast.
    for (float side : {0.1f, 0.05f, 0.02f}) for (float lever : {0.0f, 0.05f, 0.3f}) {
        World w;
        SoftWorld s;
        const int r = s.addRope({}, {0, 3, 0}, {1, 3, 0}, 10);
        s.pin(r, 0);
        BodyDef b;
        b.density = 300; b.position = {1.0 + double(lever), 3, 0};
        const int lantern = w.addBox(b, {side / 2, side / 2, side / 2});
        s.pin(r, s.ropeEnd(r), lantern);
        float most = 0;
        for (int i = 0; i < 600; ++i) { s.step(w, dt); most = std::fmax(most, length(w.linearVelocity(lantern))); if (!(most < 1e3f)) break; }
        CHECK(most < 20, "a lantern of %.0f g on a rope, %g m from its centre: %g m/s", w.mass(lantern) * 1000, lever, most);
        const float off = std::fabs(length(w.position(lantern) - toVec3(s.vertex(r, s.ropeEnd(r)))) - lever);
        CHECK(off < 0.02f, "the rope let go of the lantern: %g m", off);
    }
    // A rope and a jelly fall on crates and pebbles. The pushes of a pressed edge and pulls that were counted twice sent
    // them off at 100 m/s and more, or to infinity; the jelly pressed the crate through the ground.
    for (int kind = 0; kind < 2; ++kind) for (float side : {0.2f, 0.1f, 0.05f}) for (int ball = 0; ball < 2; ++ball) {
        World w;
        w.params.groundPlane = true;
        SoftWorld s;
        const int c = kind == 0 ? s.addRope({}, {-1, 0.4, 0}, {1, 0.4, 0}, 20) : s.addSoftBox({}, {0, 0.5, 0}, {}, {0.2f, 0.2f, 0.2f}, 3, 3, 3);
        std::vector<int> things;
        for (int i = 0; i < 5; ++i) {
            BodyDef b;
            b.density = 300; b.position = {(i - 2) * std::fmax(0.15, 1.3 * double(side)), double(side) / 2 + 0.001, 0.02 * i - 0.03};
            things.push_back(ball ? w.addSphere(b, side / 2) : w.addBox(b, {side / 2, side / 2, side / 2}));
        }
        float soft = 0, hard = 0;
        for (int i = 0; i < 100; ++i) {
            s.step(w, dt);
            for (int k = 0; k < s.view(c).vertices; ++k) soft = std::fmax(soft, std::isfinite(length(s.velocity(c, k))) ? length(s.velocity(c, k)) : 1e9f);
            for (int b : things) hard = std::fmax(hard, length(w.linearVelocity(b)));
        }
        CHECK(soft < 15 && hard < 15, "%s on %s of %g m: %g and %g m/s", kind ? "a jelly" : "a rope", ball ? "balls" : "boxes", side, soft, hard);
    }
    // Weights on a rope over a post, the heavier one pulls the other up: (M2 - M1 e) g = (M2 + M1 e) a, e = exp(mu pi).
    // It sticks and slips, so one scene says little: the average of 20.
    {
        const float R = 0.2105f, e = std::exp(0.3f * 3.14159265f);
        float sum = 0;
        for (int k = 0; k < 20; ++k) {
            const float ratio = 3.2f + 0.02f * float(k);
            World w;
            SoftWorld s;
            RopeDef d;
            d.thickness = 0.01f; d.friction = 0.3f; d.density = 300;
            BodyDef post;
            post.type = BodyType::Static; post.friction = 0.3f; post.rotation = axisAngle({1, 0, 0}, 1.5707963f);
            w.addCapsule(post, 0.5f, 0.2f);
            std::vector<DVec3> p;
            for (int i = 0; i < 30; ++i) p.push_back({-R, -1.0f + float(i) / 30, 0});
            for (int i = 0; i <= 20; ++i) { const float a = 3.14159265f * float(i) / 20; p.push_back({-R * det::cos(a), R * det::sin(a), 0}); }
            for (int i = 29; i >= 0; --i) p.push_back({R, -1.0f + float(i) / 30, 0});
            const int r = s.addRope(d, p.data(), int(p.size()));
            BodyDef b;
            b.position = {-R, -1.1f, 0}; b.density = 5000;
            const int up = w.addBox(b, {0.05f, 0.1f, 0.05f});
            b.position.x = R; b.density = 5000 * ratio;
            const int down = w.addBox(b, {0.05f, 0.1f, 0.05f});
            s.pin(r, 0, up); s.pin(r, s.ropeEnd(r), down);
            for (int i = 0; i < 60; ++i) s.step(w, dt);
            sum += -w.linearVelocity(down).y / ((ratio - e) / (ratio + e) * 9.81f) / 20;
        }
        CHECK(std::fabs(sum - 1) < 0.2f, "a rope over a post slips at %.2f of the speed of the formula", sum);
    }
    // Gas pressure is for closed cloth. On a solid it used arrays that only cloth has: a crash.
    {
        World w;
        SoftWorld s;
        const int c = s.addSoftBox({}, {0, 1, 0}, {}, {0.2f, 0.2f, 0.2f}, 2, 2, 2);
        s.setPressure(c, 1000);
        for (int i = 0; i < 5; ++i) s.step(w, dt);
        CHECK(std::isfinite(s.view(c).x[0]), "a solid with gas pressure");
    }
}

static float lowest(const ParticleMatter& p) {
    float y = 1e9f;
    for (int i = 0; i < p.count(); ++i) y = std::fmin(y, float(p.position(i).y));
    return y;
}

// Thin sticks thrown at cloth and ropes: the push of a sub-step turned them about the axis along which they weigh
// nearly nothing, up to nan. Energy: nothing may come out faster than the stick came.
// A crate dropped on a cushion was shot off with 900 m/s, or trembled on it for ever.
static void cushion() {
    for (float density : {100.0f, 500.0f}) {
        World w;
        w.params.groundPlane = true;
        SoftWorld s;
        BodyDef b;
        b.density = density; b.position = {0, 0.9, 0};
        const int crate = w.addBox(b, {0.2f, 0.2f, 0.2f});
        const int c = s.addSoftBox(SoftBodyDef{}, {0, 0.35, 0}, Quat{}, {0.4f, 0.3f, 0.4f}, 4, 4, 4);
        float most = 0;
        int i = 0;
        for (; i < 1200 && (w.isAwake(crate) || s.isAwake(c)); ++i) { s.step(w, dt); most = std::fmax(most, length(w.linearVelocity(crate))); }
        CHECK(most < 2, "a crate of %g kg fell 10 cm on a cushion and got %g m/s", w.mass(crate), most);
        CHECK(i < 1200 && std::fabs(w.position(crate).y - 0.8) < 0.05, "a crate of %g kg does not come to rest on a cushion (y %g)", w.mass(crate), double(w.position(crate).y));
    }
    // A rope sleeps with its load, then it is made weaker, as when it burns, or taken away: the load hung on in the air.
    for (int k = 0; k < 4; ++k) for (float side : {0.1f, 0.5f}) {
        World w;
        SoftWorld s;
        const int r = s.addRope({}, {0, 3, 0}, {0, 2, 0}, 8);
        s.pin(r, 0);
        BodyDef b;
        b.density = 1000; b.position = {0, 2, 0};
        const int load = w.addBox(b, {side, side, side});
        s.pin(r, s.ropeEnd(r), load);
        int i = 0;
        for (; i < 3600 && (s.isAwake(r) || w.isAwake(load)); ++i) s.step(w, dt);
        CHECK(i < 3600, "%g kg on a rope never come to rest", w.mass(load));
        if (k == 0) s.setPinStrength(r, 0, 20);
        if (k == 1) s.setTearForce(r, 20);
        if (k == 2) s.unpin(r, 0);
        if (k == 3) s.destroy(r);
        for (int j = 0; j < 60; ++j) s.step(w, dt);
        CHECK(w.position(load).y < 0, "case %d: %g kg hang on nothing at y = %g", k, w.mass(load), double(w.position(load).y));
    }
    // The shelf under a sleeping cloth or cushion, or the pole that holds a flag, is destroyed, moved or let loose.
    for (int thing = 0; thing < 3; ++thing) for (int how = 0; how < 3; ++how) {
        World w;
        w.params.groundPlane = true;
        SoftWorld s;
        BodyDef b;
        b.type = BodyType::Static; b.position = {0, 1, 0};
        const int shelf = w.addBox(b, {1, 0.1f, 1});
        int c = -1;
        if (thing == 0) c = s.addCloth(ClothDef{}, {0, 1.15, 0}, axisAngle({1, 0, 0}, 1.5707963f), 8, 8, 1, 1);
        if (thing == 1) c = s.addSoftBox(SoftBodyDef{}, {0, 1.25, 0}, Quat{}, {0.2f, 0.1f, 0.2f}, 2, 1, 2);
        if (thing == 2) { c = s.addRope({}, {1.2, 1, 0}, {1.2, 0.5, 0}, 6); s.pin(c, 0, shelf); }
        int i = 0;
        for (; i < 1200 && s.isAwake(c); ++i) s.step(w, dt);
        if (how == 0) w.destroyBody(shelf);
        if (how == 1) w.setTransform(shelf, {5, 1, 0}, Quat{});
        if (how == 2) w.setBodyType(shelf, BodyType::Dynamic);
        for (int j = 0; j < 120; ++j) s.step(w, dt);
        const SoftView v = s.view(c);
        const double x = v.origin.x + double(v.x[0]), y = v.origin.y + double(v.y[0]);
        CHECK(i < 1200 && (thing == 2 && how == 1 ? x > 5.5 : y < 0.6), "thing %d, case %d: stays in the air at %g %g (slept after %d)", thing, how, x, y, i);
    }
    // A step of a microsecond between two others, as from a clock that is read twice.
    World w;
    w.params.groundPlane = true;
    SoftWorld s;
    BodyDef b;
    b.density = 500; b.position = {0, 0.21, 0};
    const int box = w.addBox(b, {0.2f, 0.2f, 0.2f});
    const int c = s.addCloth(ClothDef{}, {0, 1, 0}, Quat{}, 16, 16, 1, 1);
    float most = 0, cloth = 0;
    for (int i = 0; i < 200; ++i) {
        s.step(w, i % 7 == 3 ? 1e-6f : dt);
        most = std::fmax(most, length(w.linearVelocity(box)));
        for (int k = 0; k < 256; ++k) cloth = std::fmax(cloth, length(s.velocity(c, k)));
    }
    CHECK(most < 0.5f && cloth < 20, "steps of 1e-6 s: a box at rest gets %g m/s, a cloth %g m/s", most, cloth);
}

static void sticks() {
    int wild = 0, all = 0;
    uint64_t seed = 77;
    auto u = [&] { seed = seed * 6364136223846793005ULL + 1442695040888963407ULL; return float(seed >> 40) / float(1 << 24); };
    for (int kind = 0; kind < 3; ++kind) for (float thin : {0.0001f, 0.001f, 0.005f}) for (int k = 0; k < 15; ++k) {
        World w;
        SoftWorld s;
        const int o = kind ? s.addCloth(ClothDef{}, {0, 0, 0}, {0.70710678f, 0, 0, 0.70710678f}, 12, 12, 2, 2) : s.addRope(RopeDef{}, {-1, 0, 0}, {1, 0, 0}, 6);
        Vec3 v;
        v.x = u() - 0.5f; v.y = u() - 0.5f; v.z = u() - 0.5f;
        v = normalize(v) * 6;
        Quat q;
        q.x = u() - 0.5f; q.y = u() - 0.5f; q.z = u() - 0.5f; q.w = u() - 0.5f;
        BodyDef b;
        b.density = kind == 2 ? 8000.0f : 1000.0f; b.linearVelocity = v; b.rotation = normalize(q);
        b.position = moved(DVec3{double(u()) - 0.5, 0, 0}, v * -0.02f);
        const int stick = w.addBox(b, {thin, thin, 0.05f + 0.25f * u()});
        float fastest = 0;
        for (int i = 0; i < 60; ++i) { s.step(w, dt); fastest = std::fmax(fastest, length(w.linearVelocity(stick)) - 9.81f * dt * float(i + 1)); }
        const SoftView view = s.view(o);
        bool fine = fastest < 7;  // false for nan too
        for (int i = 0; i < view.vertices; ++i) fine = fine && std::fabs(view.x[i]) + std::fabs(view.y[i]) + std::fabs(view.z[i]) < 15;
        wild += !fine; ++all;
    }
    CHECK(wild == 0, "%d of %d sticks blow up what they hit", wild, all);
}

static void particles() {
    // Sand asleep on a floor that is destroyed, and on a lift slower than 0.1 m/s. It hung in the air; the lift went
    // through it.
    for (int lift = 0; lift < 2; ++lift) {
        World w;
        w.params.groundPlane = true;
        ParticleDesc d;
        d.spacing = 0.1f; d.maxParticles = 2000;
        ParticleMatter p(d);
        BodyDef b;
        b.type = lift ? BodyType::Kinematic : BodyType::Static; b.position = {0, 1, 0};
        const int floor = w.addBox(b, {1, 0.1f, 1});
        p.addBox({-0.3, 1.1, -0.3}, {0.3, 1.4, 0.3}, p.addMatter(Matter::sand()));
        for (int i = 0; i < 1500 && (i < 10 || p.stats().awake > 0); ++i) { p.step(dt, &w); w.step(dt); }
        CHECK(p.stats().awake == 0, "the sand does not fall asleep");
        if (lift) w.setLinearVelocity(floor, {0, 0.05f, 0}); else w.destroyBody(floor);
        for (int i = 0; i < 240; ++i) { p.step(dt, &w); w.step(dt); }
        const float want = lift ? 1.35f : 0.05f, got = lowest(p);
        CHECK(std::fabs(got - want) < 0.03f, "%s: the lowest grain is at %g m, not at %g", lift ? "lift" : "no floor", got, want);
        if (!lift) continue;
        w.setLinearVelocity(floor, {0, 0, 0});
        for (int i = 0; i < 600; ++i) { p.step(dt, &w); w.step(dt); }
        CHECK(p.stats().awake == 0, "sand on a lift that stands does not fall asleep");
    }
    // The bottom of a sleeping heap is taken away grain by grain: the rest falls.
    {
        World w;
        w.params.groundPlane = true;
        BodyDef wall;
        wall.type = BodyType::Static;
        for (int k = 0; k < 4; ++k) {
            wall.position = {k == 0 ? -0.7 : k == 1 ? 0.7 : 0.0, 1, k == 2 ? -0.7 : k == 3 ? 0.7 : 0.0};
            w.addBox(wall, k < 2 ? Vec3{0.4f, 1, 1} : Vec3{1, 1, 0.4f});
        }
        ParticleDesc d;
        d.spacing = 0.1f;
        ParticleMatter p(d);
        p.addBox({-0.3, 0, -0.3}, {0.3, 1, 0.3}, p.addMatter(Matter::water()));
        for (int i = 0; i < 1500 && (i < 10 || p.stats().awake > 0); ++i) { p.step(dt, &w); w.step(dt); }
        std::vector<int> below;
        for (int i = 0; i < p.count(); ++i) if (p.position(i).y < 0.35) below.push_back(p.idOf(i));
        CHECK(p.stats().awake == 0 && p.remove(below) == int(below.size()) && p.count() > 0, "the heap");
        for (int i = 0; i < 120; ++i) { p.step(dt, &w); w.step(dt); }
        CHECK(lowest(p) < 0.1f, "the heap hangs %g m above the ground", lowest(p));
    }
    // A property of a copy pointed into memory that the next matters gave back.
    {
        ParticleMatter first(ParticleDesc{});
        first.addMatter(Matter::water());
        ParticleMatter copy(first);
        PropertyRegistry reg;
        copy.registerProperties(reg, "");
        const Property* density = reg.find("matter0.density");
        for (int i = 0; i < 40; ++i) copy.addMatter(Matter::sand());
        CHECK(density != nullptr, "no density among the properties");
        if (density) density->set(800);
        CHECK(copy.matter(0).density == 800, "the density set by its name is %g", copy.matter(0).density);
    }
    // A source wider than the whole pool, and one as fast as a wrong number: a crash and a step without end.
    {
        ParticleDesc d;
        d.spacing = 0.1f; d.maxParticles = 1000;
        ParticleMatter fast(d);
        fast.addSource({0, 1, 0}, {0, -1, 0}, 0.1f, 1e9f, fast.addMatter(Matter::water()));
        fast.step(dt, nullptr);
        CHECK(fast.count() <= 1000, "more than allowed");
        d.maxParticles = 8;
        ParticleMatter small(d);
        small.addSource({0, 1, 0}, {0, -1, 0}, 0.5f, 1, small.addMatter(Matter::water()));
        for (int i = 0; i < 60; ++i) small.step(dt, nullptr);
        CHECK(small.count() > 0 && small.count() <= 8, "%d particles in a pool of 8", small.count());
    }
}

// The world takes no step longer than a second; the modules did, and cloth became nan.
static void longSteps() {
    World w;
    w.params.groundPlane = true;
    SoftWorld s;
    Environment e;
    ParticleMatter p(ParticleDesc{});
    const int c = s.addCloth(ClothDef{}, {0, 3, 0}, Quat{}, 8, 8, 1, 1);
    p.addBox({-0.3, 0.5, -0.3}, {0.3, 1, 0.3}, p.addMatter(Matter::water()));
    e.addHeat({0, 1, 0}, 0.5f, 1e6);
    const int all = p.count();
    for (int i = 0; i < 40; ++i) {
        const float h = i == 10 ? 1e9f : i == 20 ? 3e38f : dt;
        p.step(h, &w); e.step(h, &w); s.step(w, h);
    }
    const SoftView v = s.view(c);
    float far = 0;
    for (int i = 0; i < v.vertices; ++i) far = std::fabs(v.x[i]) + std::fabs(v.y[i]) + std::fabs(v.z[i]) < 100 ? far : 1e9f;
    CHECK(far == 0, "the cloth flew away");
    CHECK(p.count() == all, "%d of %d particles left after a long step", p.count(), all);
    CHECK(std::isfinite(e.stats().maxTemperature + e.stats().maxSpeed) && std::isfinite(e.at({0, 1, 0}).temperature), "air: nan");
    s.params.wind = {0, 0, 1e30f};
    for (int i = 0; i < 30; ++i) s.step(w, dt);
    CHECK(std::isfinite(s.view(c).x[0] + s.view(c).z[0]), "a wind of 1e30 m/s makes nan");
    // sizes and masses that no float can hold
    ClothDef heavy;
    heavy.density = 1e30f;
    CHECK(s.addCloth(ClothDef{}, {}, Quat{}, 8, 8, 1e9f, 1) == -1 && s.addCloth(heavy, {}, Quat{}, 8, 8, 1, 1) == -1, "a cloth of a million km, or of 1e30 kg");
    CHECK(s.addSoftBox(SoftBodyDef{}, {}, Quat{}, {3e-7f, 0.3f, 0.3f}, 2, 2, 2) == -1, "a jelly of 0.6 um");
    // thrown or carried off with numbers of a typing error
    for (int k = 0; k < 4; ++k) {
        World far;
        SoftWorld t;
        BodyDef b;
        b.density = 500;
        const int box = far.addBox(b, {0.2f, 0.2f, 0.2f});
        const int r = t.addRope({}, {0, 0, 0}, {2, 0, 0}, 10), other = t.addCloth(ClothDef{}, {0, -0.7, 0}, Quat{}, 6, 6, 1, 1);
        t.pin(r, 0, box);
        t.pin(other, 35, box);
        if (k == 0) t.setVelocity(r, {1e30f, 0, 0});
        if (k == 1) t.applyImpulse(r, 3, {0, 1e38f, 0});
        if (k == 2) t.teleport(r, {1e30f, 0, 0});
        if (k == 3) t.teleport(r, {1e6f, 5e5f, 0});
        for (int i = 0; i < 60; ++i) t.step(far, dt);
        CHECK(std::isfinite(t.view(r).x[5]) && std::isfinite(t.view(other).x[5]) && length(far.linearVelocity(box)) < 1001, "case %d: rope %g, cloth %g, box %g m/s", k, t.view(r).x[5], t.view(other).x[5], length(far.linearVelocity(box)));
    }
}

static void whole() {
    // Real time from a clock that jumps (or a caller that passes the time since 1970): the simulation stood still for ever.
    {
        Simulation s;
        s.update(1.8e9f);
        int steps = 0;
        for (int i = 0; i < 60; ++i) steps += s.update(dt);
        CHECK(steps >= 58 && steps <= 62, "%d steps in the second after a jump of the clock", steps);
    }
    // The lake or the cushion under a sleeping crate is removed: it hung on in the air.
    for (int k = 0; k < 2; ++k) {
        Simulation s;
        s.world.params.groundPlane = true;
        BodyDef b;
        b.density = 300; b.position = {0, k ? 0.9 : 1.2, 0};
        const int crate = s.world.addBox(b, {0.2f, 0.2f, 0.2f});
        if (k) s.soft().addSoftBox(SoftBodyDef{}, {0, 0.35, 0}, Quat{}, {0.4f, 0.3f, 0.4f}, 4, 4, 4);
        else { s.water(pool(16)).setGround([](double, double) { return 0.0; }); s.water().fill(1); }
        int i = 0;
        for (; i < 3600 && s.world.isAwake(crate); ++i) s.step(dt);
        s.remove(k ? Part::Soft : Part::Water);
        for (int j = 0; j < 90; ++j) s.step(dt);
        CHECK(i < 3600 && std::fabs(s.world.position(crate).y - 0.2) < 0.03, "%s removed: the crate stays at y = %g (slept after %d)", k ? "cushion" : "lake", double(s.world.position(crate).y), i);
    }
    // A blast 200 m above a lake pressed as deep a hole into it as one at the surface.
    {
        float deep[3];
        const double height[3] = {0.1, 200, 5};
        for (int k = 0; k < 3; ++k) {
            Simulation s;
            s.water(pool(64)).setGround([](double, double) { return -5.0; });
            s.water().fill(0);
            s.step(dt);
            s.explode({0, height[k], 0}, 4.6e6);
            deep[k] = 0;
            for (int i = 0; i < 30; ++i) { s.step(dt); deep[k] = std::fmax(deep[k], -float(s.water().sample(0, 0).surface)); }
        }
        CHECK(deep[1] < 1e-3f && deep[0] > deep[2] && deep[2] > 0.001f, "a blast of 1 kg at 0.1, 5 and 200 m lowers the lake by %g, %g and %g m", deep[0], deep[2], deep[1]);
    }
}

static void air() {
    // The fire ball of a big charge in a small grid: a few bricks got the heat of all, 60000 K.
    EnvParams q;
    q.maxBricks = 8;
    Environment e(q);
    e.explode({0, 1, 0}, 4.6e9);
    float hot = 0;
    for (int i = 0; i < 30; ++i) { e.step(dt, nullptr); hot = std::fmax(hot, e.stats().maxTemperature); }
    CHECK(hot > 500 && hot < 6000, "a fire ball of %g K", hot);
}

// Numbers no game means, but a typing error or a division makes: they had to stay where they were put.
static void hugeNumbers() {
    for (int which = 0; which < 6; ++which) {
        World w;
        w.params.gravity = {0, 0, 0};
        Environment e;
        BodyDef b;
        b.position = {0, 1.5, 0};
        const int log = w.addBox(b, {0.1f, 0.1f, 0.1f});
        EnvBody wood;
        wood.material = kEnvWood;
        e.bindBody(log, wood);
        e.addHeat({0, 1, 0}, 0.3f, 1e4);
        for (int i = 0; i < 4; ++i) e.step(dt, &w);
        if (which == 0) e.setSolid({0, 1, 0}, {0.6, 1.3, 0.6}, kEnvWood, 1e25f);
        if (which == 1) e.setSolid({0, 1, 0}, {0.6, 1.3, 0.6}, kEnvWood, 300);
        if (which == 1) for (int i = 0; i < 4; ++i) e.step(dt, &w);
        if (which == 1) e.addHeat({0.3, 1.1, 0.3}, 0.3f, -1e20);
        if (which == 2) e.heatBody(log, 1e30);
        if (which == 3) e.heatBody(log, -1e30);
        if (which == 4) e.addGas({0, 1, 0}, 0.3f, "CH4", 1e35, 300);
        if (which == 5) e.addHeat({0, 1, 0}, 0.3f, -1e30);
        for (int i = 0; i < 60; ++i) e.step(dt, &w);
        const float t = e.stats().maxTemperature, v = e.stats().maxSpeed;
        CHECK(std::isfinite(v) && t > 0 && t < 40000 && std::isfinite(e.totals().energy), "case %d: air of %g K, %g m/s, energy %g", which, t, v, e.totals().energy);
    }
    for (int which = 0; which < 3; ++which) {
        World w;
        w.params.groundPlane = true;
        Flux f;
        BodyDef b;
        b.type = BodyType::Static; b.position = {1, 0.5, 0};
        const int box = w.addBox(b, {0.5f, 0.5f, 0.5f});
        LampDef lamp;
        lamp.position = {0, 2, 0};
        lamp.intensity = which == 0 ? Radiant{3e38f, 10, 10, 1} : Radiant{10, 10, 10, 1};
        f.addLamp(lamp);
        if (which == 1) f.setBodyGlow(box, {1, 0, 0, 0}, 1e30f);
        if (which == 2) f.params.ambientTemperature = std::nanf("");
        for (int i = 0; i < 60; ++i) f.update(w, {0, 1, 0});
        const Radiant e = f.irradiance({0, 1, 0}, {1, 0, 0});
        CHECK(std::isfinite(e.r + e.g + e.b) && std::isfinite(e.heat), "light case %d: %g %g %g %g", which, e.r, e.g, e.b, e.heat);
    }
}

// Every body that ever glowed kept its place: after 60000 sparks nothing new could shine.
static void sparks() {
    World w;
    w.params.groundPlane = true;
    Flux f;
    for (int i = 0; i < 60000; ++i) f.setBodyGlow(1000000 + i, {1, 0, 0, 0}, 0);  // of bodies long gone
    f.update(w, {0, 1, 0});
    BodyDef b;
    b.type = BodyType::Static; b.position = {0, 1, 0};
    f.setBodyGlow(w.addBox(b, {1, 1, 1}), {100, 100, 100, 0}, 0);
    for (int i = 0; i < 200; ++i) f.update(w, {2, 1, 0});
    CHECK(f.irradiance({2, 1, 0}, {-1, 0, 0}).r > 1, "a glowing body gives %g W/m^2", f.irradiance({2, 1, 0}, {-1, 0, 0}).r);
}

// More heat than any fire holds, and a body whose skin is faster than the grid can follow.
static void hardAir() {
    Environment e;
    e.addHeat({0, 1, 0}, 0.3f, 1e11);
    for (int i = 0; i < 30; ++i) e.step(dt, nullptr);
    CHECK(std::isfinite(e.stats().maxTemperature) && e.stats().maxTemperature < 30000, "1e11 J: %g K", e.stats().maxTemperature);
    for (float spin : {300.0f, 1e4f}) {
        Simulation s;
        s.governor.params.fixed = 0;
        s.world.params.gravity = {0, 0, 0};
        BodyDef b;
        const int id = s.world.addBox(b, {0.5f, 0.5f, 0.5f});
        EnvBody iron;
        iron.material = kEnvIron; iron.temperature = 1500;
        s.air().bindBody(id, iron);
        float top = 0;
        for (int i = 0; i < 60; ++i) {
            s.world.setAngularVelocity(id, {spin * 0.6f, spin * 0.8f, 0});
            s.step(dt);
            const float v = s.air().stats().maxSpeed;
            top = v >= 0 && v < 1e9f ? std::fmax(top, v) : 1e9f;
        }
        // no air is faster than the skin (its corners), or than sound, by more than the draught of the heat
        CHECK(top < std::fmin(spin * 0.87f, 350.0f) * 1.5f + 20, "air at a body with %g rad/s: %g m/s", spin, top);
    }
}

// A gale in a long frame, a light wire between two pins, and materials "that never give".
void gale() {
    for (float v : {300.0f, 1000.0f, 1e4f}) {
        EnvParams p;
        p.maxBricks = 40;
        p.cellSize = 0.25f;
        Environment a(p);
        a.addWind({0.37, 0.77, -0.51}, 1, {v, 0, 0});
        float hot = 0, fast = 0;
        bool good = true;
        for (int i = 0; i < 40; ++i) {
            a.step(0.1f);
            const EnvStats& s = a.stats();
            good = good && std::isfinite(s.maxSpeed) && std::isfinite(s.maxTemperature) && std::isfinite(a.totals().energy);
            hot = std::max(hot, s.maxTemperature);
            fast = std::max(fast, s.maxSpeed);
        }
        // the gust holds m v^2 / 2 at most: v^2 / (2 cp) of warmth
        CHECK(good && fast <= v && hot < 293.15f + 60 + v * v / 2000, "wind of %g m/s in frames of 0.1 s: %g m/s, %g K, finite %d", v, fast, hot, good);
    }
    for (float bend : {1e-4f, 1e-2f, 0.1f}) for (int n : {12, 60}) {
        World w;
        SoftWorld s;
        RopeDef d;
        d.density = 0.1f;  // 0.13 g/m
        d.bend = bend;
        const int r = s.addRope(d, {0, 2, 0}, {2, 2, 0}, n);
        s.pin(r, 0, -1);
        s.pin(r, n, -1);
        float most = 0;
        for (int i = 0; i < 240; ++i) { s.step(w, dt); for (int k = 0; k <= n; ++k) most = maxf(most, length(s.velocity(r, k))); }
        CHECK(most < 1, "a light wire at rest between two pins, bend %g, %d pieces: %g m/s", bend, n, most);
    }
    for (int k = 0; k < 6; ++k) {
        World w;
        w.params.groundPlane = true;
        SoftWorld s;
        BodyDef b;
        b.position = {0, 2, 0};
        const int left = w.addBox(b, {0.2f, 0.2f, 0.2f});
        b.position = {2, 2, 0};
        const int right = w.addBox(b, {0.2f, 0.2f, 0.2f});
        int c = -1;
        if (k < 3) {
            RopeDef d;
            d.bend = k == 1 ? 1e30f : 0.1f;
            if (k == 0) d.stretch = 1e30f;
            if (k == 2) d.thickness = 1e-6f;
            c = s.addRope(d, {0, 2, 0}, {2, 2, 0}, 12);
        } else {
            ClothDef d;
            if (k == 3) d.friction = 1e30f;
            if (k == 4) d.stretchDamping = 1e30f;
            if (k == 5) d.stretch = 1e30f;
            c = s.addCloth(d, {1, 2.5, 0}, Quat{}, 7, 7, 2, 1);
        }
        const int last = s.view(c).vertices - 1;
        s.pin(c, 0, left);
        s.pin(c, last, right);
        bool good = true;
        for (int i = 0; i < 180; ++i) {
            s.step(w, dt);
            const SoftView v = s.view(c);
            for (int j = 0; j <= last; ++j) good = good && std::isfinite(v.x[j] + v.y[j] + v.z[j]);
        }
        CHECK(good && length(w.linearVelocity(left)) < 5, "limitless material %d: finite %d, box %g m/s", k, good, length(w.linearVelocity(left)));
    }
}

// Soft against soft: the gap of a snapped rope holds nothing, and a new or moved sheet is on the side where it is.
void softOnSoft() {
    for (int first = 0; first < 2; ++first) {
        World w;
        SoftWorld s;
        s.params.maxTearsPerStep = 1;
        RopeDef d;
        d.damping = 3;
        int torn = -1, falls = -1;
        const auto other = [&] {
            falls = s.addRope(RopeDef{}, {0, 1.6, -0.3}, {0, 1.6, 0.3}, 12);
            s.pin(falls, 0, -1);
            s.pin(falls, 12, -1);
        };
        if (!first) other();
        torn = s.addRope(d, {-1, 1, 0}, {1, 1, 0}, 4);
        if (first) other();
        for (int i : {0, 1, 3, 4}) s.pin(torn, i, -1);
        s.setTearForce(torn, 2000);
        s.movePin(torn, 3, {0.52, 1, 0});
        int cuts = 0;
        for (int i = 0; i < 300; ++i) {
            s.step(w, dt);
            cuts += int(s.tears().size());
            if (cuts) s.setTearForce(torn, 1e30f);
        }
        s.unpin(falls, 0);
        s.unpin(falls, 12);
        for (int i = 0; i < 60; ++i) s.step(w, dt);
        const SoftView v = s.view(falls);
        const double y = v.origin.y + double(v.y[6]);
        CHECK(cuts == 1 && y < -2, "a rope falls through the gap of a snapped one (%d cuts): y = %g after 1 s", cuts, y);
    }
    const Quat flat = axisAngle({1, 0, 0}, 1.5707963f);
    for (int how = 0; how < 2; ++how) {
        World w;
        w.params.gravity = {0, 0, 0};
        SoftWorld s;
        s.params.airDensity = 0;
        const int a = s.addCloth(ClothDef{}, {0, 1, 0}, flat, 17, 17, 1, 1);
        int b = s.addCloth(ClothDef{}, {0.013, 1.011, 0.017}, flat, 9, 9, 0.5f, 0.5f);
        s.setVelocity(b, {0, -0.2f, 0});
        const auto mean = [&](int o) {
            const SoftView v = s.view(o);
            double y = 0;
            for (int k = 0; k < v.vertices; ++k) y += v.origin.y + double(v.y[k]);
            return y / v.vertices;
        };
        int contacts = 0;
        for (int i = 0; i < 4; ++i) { s.step(w, dt); contacts += s.stats().contacts; }
        const double below = mean(a) - 0.012;
        if (how == 0) {
            s.destroy(b);
            b = s.addCloth(ClothDef{}, {0.013, below, 0.017}, flat, 9, 9, 0.5f, 0.5f);
        } else {
            s.teleport(b, {0, float(below - mean(b)), 0});
            s.setVelocity(b, {0, 0, 0});
        }
        for (int i = 0; i < 60; ++i) s.step(w, dt);
        CHECK(contacts > 0 && mean(b) < mean(a), "a sheet %s below another ends %g m above it", how ? "moved" : "made", mean(b) - mean(a));
    }
}

// Another gravity: what slept on the old floor stayed there, asleep.
static void otherGravity() {
    struct Scene {
        World w;
        SoftWorld s;
        ParticleMatter p{ParticleDesc{}};
        int box = -1, sheet = -1, jelly = -1, count = 0;
        void step() { p.step(dt, &w); s.step(w, dt); }
        bool sleeps() const { return !w.isAwake(box) && !s.isAwake(sheet) && !s.isAwake(jelly) && p.stats().awake == 0; }
        float sand() const { double y = 0; for (int i = 0; i < p.count(); ++i) y += p.position(i).y; return float(y / p.count()); }
    };
    Scene a;
    a.w.params.groundPlane = true;
    BodyDef b; b.position = {0, 0.1, 0};
    a.box = a.w.addBox(b, {0.1f, 0.1f, 0.1f});
    a.sheet = a.s.addCloth(ClothDef{}, {2, 0.02, 0}, normalize(Quat{0.70710678f, 0, 0, 0.70710678f}), 5, 5, 0.4f, 0.4f);
    a.jelly = a.s.addSoftBox(SoftBodyDef{}, {4, 0.1, 0}, Quat{}, {0.1f, 0.1f, 0.1f}, 2, 2, 2);
    a.p.addBox({-3.15, 0, -0.15}, {-2.85, 0.1, 0.15}, a.p.addMatter(Matter::sand()));
    for (int i = 0; i < 1500 && !(i > 60 && a.sleeps()); ++i) a.step();
    CHECK(a.sleeps(), "awake after 25 s: box %d, sheet %d, jelly %d, grains %d", a.w.isAwake(a.box), a.s.isAwake(a.sheet), a.s.isAwake(a.jelly), a.p.stats().awake);
    // the noise of a tilt sensor
    for (int i = 0; i < 60; ++i) {
        a.w.params.gravity.x = a.p.params.gravity.x = i % 2 ? 0.04f : -0.04f;
        a.step();
        if (!a.sleeps()) break;
    }
    CHECK(a.sleeps(), "0.4 %% of gravity wakes them");
    const double box = a.w.worldPosition(a.box).y, sheet = a.s.vertex(a.sheet, 0).y, jelly = a.s.vertex(a.jelly, 0).y;
    const float sand = a.sand();
    a.w.params.gravity = a.p.params.gravity = {0, 2, 0};
    for (int i = 0; i < 30; ++i) a.step();  // 0.25 m
    const double up[4] = {a.w.worldPosition(a.box).y - box, a.s.vertex(a.sheet, 0).y - sheet, a.s.vertex(a.jelly, 0).y - jelly, double(a.sand() - sand)};
    for (int k = 0; k < 4; ++k) CHECK(up[k] > 0.1 && up[k] < 0.4, "number %d rises %.3f m in half a second under 2 m/s^2 upwards", k, up[k]);
}

// Two states that will not go on alike had one hash.
static void hashes() {
    {   // the next particle gets another number in the copy; one of them sleeps, the other was woken
        ParticleMatter a{ParticleDesc{}};
        const int sand = a.addMatter(Matter::sand());
        World w;
        w.params.groundPlane = true;
        a.addBox({-0.15, 0, -0.15}, {0.15, 0.1, 0.15}, sand);
        ParticleMatter b = a;
        CHECK(a.stateHash() == b.stateHash(), "matter and its copy differ");
        const int before = b.count();
        b.addBall({5, 5, 5}, 0.1f, sand);
        std::vector<int> more;
        for (int i = 0; i < b.count(); ++i) if (b.position(i).y > 2) more.push_back(b.idOf(i));
        b.remove(more);
        CHECK(!more.empty() && b.count() == before && a.stateHash() != b.stateHash(), "the numbers given away are not in the hash (%d)", int(more.size()));
        for (int i = 0; i < 1500 && (i < 60 || a.stats().awake); ++i) a.step(dt, &w);
        CHECK(a.stats().awake == 0, "%d grains awake", a.stats().awake);
        b = a;
        CHECK(a.stateHash() == b.stateHash(), "sleeping matter and its copy differ");
        b.wake();
        CHECK(a.stateHash() != b.stateHash(), "sleeping and waking matter have one hash");
    }
    {   // the counter of the spray is the seed of the next points
        ParticleMatter p{ParticleDesc{}};
        World w;
        w.params.groundPlane = true;
        p.addBox({-0.3, 0, -0.3}, {0.3, 0.6, 0.3}, p.addMatter(Matter::water()));
        Spray a, b;
        a.params.calm = 0.01f; a.params.wild = 0.5f;
        for (int i = 0; i < 60; ++i) { p.step(dt, &w); w.step(dt); a.step(dt, &p); }
        CHECK(!a.points().empty(), "no spray");
        a.clear();
        CHECK(a.stateHash() != b.stateHash(), "spray that made points has the hash of a new one");
    }
    {   // the remembered sides of two sheets
        World w;
        w.params.groundPlane = true;
        SoftWorld a;
        const Quat flat = normalize(Quat{0.70710678f, 0, 0, 0.70710678f});
        a.addCloth(ClothDef{}, {0, 0.02, 0}, flat, 7, 7, 0.4f, 0.4f);
        const int top = a.addCloth(ClothDef{}, {0.013, 0.06, 0.017}, flat, 7, 7, 0.4f, 0.4f);
        for (int i = 0; i < 40; ++i) a.step(w, dt);
        SoftWorld b = a;
        CHECK(a.stateHash() == b.stateHash(), "sheets and their copy differ");
        a.wake(top);
        b.teleport(top, {0, 0, 0});  // wakes it too, and it forgets
        CHECK(a.stateHash() != b.stateHash(), "sheets that forgot their sides have the hash of those that know them");
    }
}

// Lamps draw with one brush. After a wall in a small table its depths had no room for a pane in a large one: the
// brush wrote behind them (a crash later on, or a report of the address sanitizer).
static void twoTables() {
    World w;
    BodyDef b; b.type = BodyType::Static;
    b.position = {0, 0, 0}; w.addBox(b, {0.5f, 0.5f, 0.5f});
    b.position = {40, 0, 0}; b.material = 1; w.addBox(b, {3, 3, 0.05f});
    Flux f;
    FluxMaterial g; g.clear = true;
    f.setMaterial(1, g);
    LampDef l; l.intensity = {10, 10, 10, 0}; l.range = 10;
    l.position = {0, 2, 0}; l.table = 16;
    f.addLamp(l);
    l.position = {40, 0, 1}; l.table = 512;
    f.addLamp(l);
    f.settle(w, {0, 0, 0}, 2);
    const Radiant behind = f.direct({40, 0, -2}, {0, 0, 1});
    CHECK(behind.g > 0 && behind.g < 10 / 9.0f, "%g behind the pane", double(behind.g));
}

int main() {
    air();
    water();
    levels();
    raft();
    beds();
    odd();
    hardAir();
    hugeNumbers();
    sparks();
    longSteps();
    whole();
    particles();
    sticks();
    cushion();
    soft();
    gale();
    softOnSoft();
    otherGravity();
    hashes();
    twoTables();
    return finish("review3d_modules");
}
