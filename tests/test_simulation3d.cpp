// All parts of 3D in one object: order, mutual action, copies, quality, threads.
#include "check.h"
#include "d3/physics/d3/simulation.h"
#include <cinttypes>
#include <cmath>
using namespace d3;
using namespace d3::phys::dim3;

#define CHECK_NEAR(a, b, eps, what) CHECK(std::fabs(double(a) - double(b)) <= (eps), "%s: %g instead of %g", what, double(a), double(b))
static const float kDt = 1.0f / 60;

// A yard: a pond with a crate, a brick wall, a cloth on a pole, sand, a burning board.
static void yard(Simulation& s, bool light) {
    s.world.params.groundPlane = true;
    BodyDef wall; wall.type = BodyType::Static; wall.position = {0, 0, 6};
    s.fracture().addBrickWall(wall, 3, 1.5f, {0.12f, 0.06f, 0.06f}, s.fracture().brickWork());
    BodyDef ball; ball.position = {0, 1, 2}; ball.density = 7800; ball.linearVelocity = {0, 1, 14};
    s.world.addSphere(ball, 0.2f);
    WaterDesc wd; wd.origin = {-12, 0, 0}; wd.nx = wd.nz = 32; wd.cell = 0.25f;
    WaterSurface& w = s.water(wd);
    w.setGround([](double, double) { return 0.0; });
    w.fill(1.0);
    BodyDef crate; crate.position = {-12, 3, 0}; crate.density = 500;
    s.world.addBox(crate, {0.3f, 0.3f, 0.3f});
    ParticleDesc pd; pd.origin = {8, 0, 0}; pd.spacing = 0.1f; pd.maxParticles = 1500;
    ParticleMatter& sand = s.particles(pd);
    sand.addBox({7.6, 0.05, -0.4}, {8.4, 0.85, 0.4}, sand.addMatter(Matter::sand()));
    ClothDef cd;
    const int c = s.soft().addCloth(cd, {4, 2.5, 0}, {}, 11, 11, 1, 1);
    s.soft().pin(c, 0); s.soft().pin(c, 10);
    EnvParams ep; ep.maxBricks = 48;
    Environment& a = s.air(ep);
    a.addGas({0, 0.6, -5}, 0.5f, "CH4", 1.5);
    a.ignite({0, 0.6, -5}, 0.4f);
    if (light) { FluxSky sky; sky.zenith = sky.horizon = {0.01f, 0.01f, 0.01f, 0}; s.light().setSky(sky); s.light().params.cells = 32; s.light().params.levels = 2; }
    s.viewer = {0, 1.5, -2};
}

int main() {
    {   // an empty one is a plain World, bit by bit
        Simulation s; World w;
        for (World* q : {&s.world, &w}) { q->params.groundPlane = true; for (int i = 0; i < 6; ++i) { BodyDef b; b.position = {0.1 * i, 0.6 + 1.1 * i, 0}; q->addBox(b, {0.5f, 0.5f, 0.5f}); } }
        for (int i = 0; i < 120; ++i) { s.step(kDt); w.step(kDt); }
        CHECK(s.world.stateHash() == w.stateHash(), "the facade changes the world");
        for (Part p : {Part::Debris, Part::Spray, Part::Water, Part::Particles, Part::Light, Part::Air, Part::Soft}) CHECK(!s.has(p), "part %d made unasked", int(p));
        CHECK(s.stats().steps == 120, "%d steps", s.stats().steps);
    }
    {   // real time into fixed steps
        Simulation s;
        int n = 0;
        for (int i = 0; i < 300; ++i) n += s.update(1.0f / 30);
        CHECK(n == 600, "30 pictures/s: %d steps instead of 600", n);
        n = 0;
        for (int i = 0; i < 1440; ++i) { n += s.update(1.0f / 144); CHECK(s.alpha() >= 0 && s.alpha() <= 1, "alpha %g", double(s.alpha())); }
        CHECK(std::abs(n - 600) <= 2, "144 pictures/s: %d steps instead of 600", n);
        CHECK(s.update(100) == 4, "a long pause must not be caught up");
        CHECK(s.update(NAN) == 0 && s.update(-1) == 0 && s.update(INFINITY) == 0, "nonsense time");
        const int before = s.stats().steps; s.step(NAN); s.step(0); CHECK(s.stats().steps == before, "nonsense step");
    }
    {   // everything at once: each part does its work, threads and copies agree
        auto run = [&](int threads, bool light, bool copy) {
            SimulationDef d; d.threads = threads;
            auto s = std::make_unique<Simulation>(d);
            yard(*s, light);
            const int walls = s->world.bodyCount();
            float hot = 0, wave = 0; int cracks = 0;
            for (int i = 0; i < 150; ++i) {
                if (copy && i == 60) s = s->clone();
                if (i == 100) s->explode({0, 0.5, 6}, 4.6e5);
                s->step(kDt);
                hot = std::max(hot, s->air().stats().maxTemperature);
                wave = std::max(wave, std::fabs(float(s->water().sample(-10.5, 0).surface) - 1.0f));
                cracks += int(s->fracture().cracks().size());
            }
            if (threads == 1 && light) {
                CHECK(hot > 900, "gas did not burn: %g K", double(hot));
                CHECK(wave > 0.005f, "the crate made no wave: %g m", double(wave));
                CHECK(cracks > 0 && s->world.bodyCount() > walls, "the wall stands: %d cracks, %d bodies", cracks, s->world.bodyCount());
                CHECK(s->particles().count() > 300, "%d grains", s->particles().count());
                CHECK(s->water().volumeUnits() == s->water().inflowUnits(), "water was lost");
                CHECK(s->memoryBytes() < 64u << 20, "%zu bytes", s->memoryBytes());
                std::printf("yard: %.1f MB, last step %.2f ms\n", double(s->memoryBytes()) / 1048576, double(s->stats().msTotal));
            }
            return s->stateHash();
        };
        const uint64_t a = run(1, false, false), b = run(3, false, false), c = run(1, false, true);
        std::printf("simulation3d hash: 0x%016" PRIx64 "\n", a);
        constexpr uint64_t kGolden = 0x43df65a42e2b51eaull;   // the same with every compiler and processor
        CHECK(a == kGolden, "golden hash: got 0x%016" PRIx64, a);
        CHECK(a == b, "threads change the result");
        CHECK(a == c, "a copy goes another way");
        const uint64_t l = run(1, true, false), m = run(3, true, false);
        CHECK(l == m, "threads change the result with light");
    }
    {   // fire is light, and goes out with the fire
        Simulation s;
        yard(s, true);
        float seen = 0;
        for (int i = 0; i < 40; ++i) { s.step(kDt); seen = std::max(seen, lux(s.light().direct({0, 1, -3.5}, {0, 0, -1}))); }
        CHECK(seen > 0.5f, "the fire gives %g lux at 1.5 m", double(seen));
        s.remove(Part::Air);
        CHECK(!s.has(Part::Air), "air is still there");
        for (int i = 0; i < 5; ++i) s.step(kDt);
        s.remove(Part::Light); s.remove(Part::Water); s.remove(Part::Debris); s.remove(Part::Soft); s.remove(Part::Particles);
        for (int i = 0; i < 5; ++i) s.step(kDt);
        CHECK(s.has(Part::Rigid) && s.stats().steps == 50, "life after removing the parts");
    }
    {   // the governor lowers what belongs to the user and gives it back
        SimulationDef d; d.adaptive = true;
        Simulation s(d);
        s.fracture().params.maxDebris = 200; s.fracture().params.maxPiecesPerHit = -1;
        s.water().params.quality = 0.8f;
        s.governor.params.budgetMs = 1e6f; s.governor.params.upAfter = 1e6f;
        s.governor.set(6); s.step(kDt);
        const QualityMix q = Governor::ladder(6);
        CHECK(s.fracture().params.maxDebris == int(200 * q[Part::Debris]), "debris %d", s.fracture().params.maxDebris);
        CHECK(s.fracture().params.maxPiecesPerHit >= 1 && s.fracture().params.maxPiecesPerHit < 32, "no limit became %d", s.fracture().params.maxPiecesPerHit);
        CHECK_NEAR(s.water().params.quality, 0.8f * q[Part::Water], 1e-6, "water");
        s.step(kDt); CHECK_NEAR(s.water().params.quality, 0.8f * q[Part::Water], 1e-6, "lowered twice");
        s.water().params.quality = 0.5f;   // the user changes it meanwhile
        s.step(kDt); CHECK_NEAR(s.water().params.quality, 0.5f * q[Part::Water], 1e-6, "the user's new value");
        s.governor.set(0); s.step(kDt);
        CHECK(s.fracture().params.maxDebris == 200 && s.fracture().params.maxPiecesPerHit == -1, "not given back");
        CHECK_NEAR(s.water().params.quality, 0.5f, 1e-6, "water not given back");
    }
    {   // the water stepped by the caller: once a step, the simulation leaves it alone
        SimulationDef d; Simulation s(d), usual(d);
        s.water(); usual.water();
        int calls = 0;
        s.waterStep = [&](Simulation& sim, float dt) { ++calls; if (calls <= 5) sim.water().step(dt, &sim.world); };
        for (int i = 0; i < 5; ++i) { s.step(kDt); usual.step(kDt); }
        CHECK(calls == 5 && s.stateHash() == usual.stateHash(), "the same work gave another state, %d calls", calls);
        const double t = s.water().time();
        for (int i = 0; i < 5; ++i) s.step(kDt);
        CHECK(calls == 10 && s.water().time() == t, "stepped twice");
    }
    {   // settings by name
        Simulation s; s.water(); s.air();
        PropertyRegistry reg; s.registerProperties(reg, "sim/");
        CHECK(reg.list("sim/world/").size() > 3 && !reg.list("sim/water/").empty() && !reg.list("sim/air/").empty() && reg.list("sim/soft/").empty(), "registry");
        CHECK(reg.find("sim/governor/rung") && reg.find("sim/governor/rung")->get() == 0, "rung");
    }
    return finish("simulation3d");
}
