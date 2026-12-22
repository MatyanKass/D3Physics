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

static void whole() {
    // Real time from a clock that jumps (or a caller that passes the time since 1970): the simulation stood still for ever.
    {
        Simulation s;
        s.update(1.8e9f);
        int steps = 0;
        for (int i = 0; i < 60; ++i) steps += s.update(dt);
        CHECK(steps >= 58 && steps <= 62, "%d steps in the second after a jump of the clock", steps);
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

int main() {
    air();
    water();
    levels();
    whole();
    particles();
    soft();
    return finish("review3d_modules");
}
