// Matter made of particles: pressure, floating, friction, bonds, tightness, balance, determinism.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <new>
#include <vector>

#include "check.h"
#include "d3/core/detmath.h"
#include "d3/core/jobs.h"
#include "d3/physics/d3/particles3d.h"
#include "d3/physics/d3/world.h"

// counts what a step allocates
static long g_allocations = 0;
void* operator new(size_t n) { ++g_allocations; if (void* p = std::malloc(n ? n : 1)) return p; std::abort(); }
void operator delete(void* p) noexcept { std::free(p); }
void operator delete(void* p, size_t) noexcept { std::free(p); }

using namespace d3;
using namespace d3::phys::dim3;

static const float kDt = 1 / 60.0f;

// An open box with walls 0.5 m thick; the floor is the ground plane.
static void tank(World& w, float a, float b, float high) {
    w.params.groundPlane = true;
    BodyDef s; s.type = BodyType::Static;
    for (int k = -1; k <= 1; k += 2) {
        s.position = {double(k) * double(a + 0.25f), double(high) / 2, 0}; w.addBox(s, {0.25f, high / 2, b + 0.5f});
        s.position = {0, double(high) / 2, double(k) * double(b + 0.25f)}; w.addBox(s, {a + 0.5f, high / 2, 0.25f});
    }
}
static void run(ParticleMatter& p, World& w, int steps) { for (int i = 0; i < steps; ++i) { p.step(kDt, &w); w.step(kDt); } }
static double topOf(const ParticleMatter& p) { double h = -1e9; for (int i = 0; i < p.count(); ++i) h = std::max(h, p.position(i).y); return h; }
static double rms(const ParticleMatter& p) { double s = 0; for (int i = 0; i < p.count(); ++i) s += double(lengthSq(p.velocity(i))); return std::sqrt(s / std::max(1, p.count())); }

// p = rho g h at every depth, averaged over half a second; the volume stays; the water comes to rest.
static void pressure() {
    World w; tank(w, 0.4f, 0.4f, 2);
    ParticleDesc d; d.spacing = 0.05f;
    ParticleMatter p(d);
    p.params.sleeping = false;
    const int water = p.addMatter(Matter::water());
    const int n = p.addBox({-0.4, 0, -0.4}, {0.4, 0.8, 0.4}, water);
    run(p, w, 180);
    double sum[4] = {}, need[4] = {};
    for (int k = 0; k < 30; ++k) {
        run(p, w, 1);
        for (int b = 0; b < 4; ++b) {
            const double y = 0.1 + 0.18 * b;
            double s = 0; int m = 0, above = 0;
            for (int i = 0; i < p.count(); ++i) { const double h = p.position(i).y; if (std::fabs(h - y) < 0.05) { s += double(p.pressure(i)); ++m; } above += h > y; }
            sum[b] += s / m / 30;
            need[b] += double(above) * double(p.particleVolume()) * 1000 * 9.81 / 0.64 / 30;  // the weight on that plane
        }
    }
    for (int b = 0; b < 4; ++b) CHECK(std::fabs(sum[b] / need[b] - 1) < 0.08, "pressure at %.2f m: %.0f Pa, weight above %.0f Pa", 0.1 + 0.18 * b, sum[b], need[b]);
    CHECK(p.count() == n, "lost %d particles", n - p.count());
    const double level = topOf(p) + 0.025;
    CHECK(std::fabs(level - 0.8) < 0.04, "surface at %.3f of 0.8 m", level);
    CHECK(rms(p) < 0.12, "still moving with %.3f m/s", rms(p));
}

// Two plates on water. The lower side of a floating body lies at L - V rho_b / (rho A), where the level L itself
// follows from the volumes. Then the push of the water is its weight, and it falls asleep with the water.
static void floating() {
    World w; tank(w, 0.6f, 0.6f, 2);
    ParticleDesc d; d.spacing = 0.06f;
    ParticleMatter p(d);
    p.params.sleeping = false;
    p.addBox({-0.6, 0, -0.6}, {0.6, 0.6, 0.6}, p.addMatter(Matter::water()));
    BodyDef b;
    b.density = 300; b.position = {-0.28, 0.75, 0}; const int light = w.addBox(b, {0.2f, 0.1f, 0.4f});
    b.density = 700; b.position = {0.28, 0.75, 0}; const int heavy = w.addBox(b, {0.2f, 0.1f, 0.4f});
    b.density = 3000; b.position = {0, 0.8, -0.5}; const int stone = w.addSphere(b, 0.09f);
    run(p, w, 300);
    double y[3] = {}, up = 0;
    for (int k = 0; k < 60; ++k) {
        run(p, w, 1);
        y[0] += w.position(light).y / 60; y[1] += w.position(heavy).y / 60; y[2] += w.position(stone).y / 60;
        Vec3 f, t;
        p.bodyPush(heavy, f, t);
        up += double(f.y) / 60;
    }
    const double volume = 0.4 * 0.2 * 0.8, level = 0.6 + volume * (0.3 + 0.7) / 1.44;
    CHECK(std::fabs(y[0] - 0.1 - (level - 0.06)) < 0.02 && std::fabs(y[1] - 0.1 - (level - 0.14)) < 0.02, "lower sides at %.3f and %.3f, Archimedes %.3f and %.3f", y[0] - 0.1, y[1] - 0.1, level - 0.06, level - 0.14);
    const double weight = double(w.mass(heavy)) * 9.81;
    CHECK(std::fabs(up / weight - 1) < 0.05, "carried with %.1f N of %.1f N", up, weight);
    CHECK(y[2] < 0.14, "the stone hangs at %.2f", y[2]);
}

// A thick layer of sand on a slope: holds below its angle of friction, slides with g (sin a - mu cos a) above it.
static void friction() {
    for (float mu : {0.3f, 0.6f}) for (float part : {0.7f, 1.6f}) {
        World w; w.params.groundPlane = true; w.params.groundFriction = 2;
        BodyDef b; b.type = BodyType::Static;
        ShapeDef smooth; smooth.friction = 0;
        for (int k = -1; k <= 1; k += 2) { b.position = {0, 1, k * 0.5}; w.attachBox(w.createBody(b), smooth, {5, 1, 0.25f}); }
        ParticleDesc d; d.spacing = 0.05f;
        ParticleMatter p(d);
        p.params.sleeping = false;
        Matter sand = Matter::sand(); sand.friction = mu; sand.wallFriction = 2;
        p.addBox({-1.2, 0, -0.25}, {1.2, 0.35, 0.25}, p.addMatter(sand));
        const float tn = part * mu;
        for (int i = -40; i <= 60; ++i) {  // the slope grows within a second
            const float t = tn * maxf(0, float(i)) / 60, c = 1 / std::sqrt(1 + t * t);
            p.params.gravity = Vec3{t, -1, 0} * (9.81f * c);
            p.step(kDt, &w);
        }
        auto middle = [&] { double s = 0; int n = 0; for (int i = 0; i < p.count(); ++i) if (std::fabs(p.position(i).x) < 0.4 && p.position(i).y > 0.12) { s += double(p.velocity(i).x); ++n; } return s / std::max(1, n); };
        const double v0 = middle();
        for (int i = 0; i < 18; ++i) p.step(kDt, &w);
        const double a = (middle() - v0) / 0.3, need = part < 1 ? 0 : 9.81 * double(tn - mu) / std::sqrt(1.0 + double(tn * tn));
        if (part < 1) CHECK(middle() < 0.25 && a < 0.15, "mu %.1f, slope %.2f: creeps with %.2f m/s, %.2f m/s^2", mu, tn, middle(), a);
        else CHECK(a > 0.55 * need && a < 1.2 * need, "mu %.1f, slope %.2f: slides with %.2f m/s^2, formula %.2f", mu, tn, a, need);
    }
}

// A column of sand falls into a heap that stands still, sleeps and costs nothing; water runs flat.
static void heap() {
    double high[3] = {};
    for (int kind = 0; kind < 3; ++kind) {
        World w; w.params.groundPlane = true; w.params.groundFriction = 1;
        ParticleDesc d; d.spacing = 0.06f;
        ParticleMatter p(d);
        Matter m = kind == 0 ? Matter::water() : Matter::sand();
        m.friction = kind == 0 ? 0 : (kind == 1 ? 0.3f : 0.8f); m.wallFriction = kind == 0 ? 0 : 1;
        p.addBox({-0.3, 0, -0.3}, {0.3, 0.7, 0.3}, p.addMatter(m));
        run(p, w, 240);
        high[kind] = topOf(p);
        if (kind == 2) CHECK(p.stats().awake == 0 && rms(p) == 0, "%d grains awake", p.stats().awake);
    }
    CHECK(high[0] < 0.1 && high[1] > 1.5 * high[0] && high[2] > 1.15 * high[1], "heaps: water %.2f, loose sand %.2f, rough sand %.2f m", high[0], high[1], high[2]);
}

// A viscous sheet on a slope: the surface runs with rho g sin(a) H^2 / (2 eta) (Nusselt).
static void viscous() {
    for (float eta : {200.0f, 600.0f}) {
        World w; w.params.groundPlane = true; w.params.groundFriction = 100;
        BodyDef b; b.type = BodyType::Static;
        ShapeDef smooth; smooth.friction = 0;
        for (int k = -1; k <= 1; k += 2) { b.position = {0, 1, k * 0.45}; w.attachBox(w.createBody(b), smooth, {5, 1, 0.25f}); }
        ParticleDesc d; d.spacing = 0.04f;
        ParticleMatter p(d);
        p.params.sleeping = false;
        Matter goo; goo.viscosity = eta; goo.wallFriction = 100;
        p.addBox({-1, 0, -0.2}, {1, 0.32, 0.2}, p.addMatter(goo));
        p.params.gravity = {1, -9.6f, 0};
        double v = 0;
        for (int i = 0; i < 90; ++i) {
            p.step(kDt, &w);
            if (i < 70) continue;
            double s = 0; int n = 0;
            for (int k = 0; k < p.count(); ++k) if (std::fabs(p.position(k).x) < 0.3 && p.position(k).y > 0.24) { const double y = p.position(k).y / 0.32; s += double(p.velocity(k).x) / (y * (2 - y)); ++n; }
            v += s / n / 20;
        }
        const double need = 1000 * 1.0 * 0.32 * 0.32 / 2 / double(eta);
        CHECK(v > 0.6 * need && v < 1.4 * need, "viscosity %.0f: %.3f m/s, formula %.3f", eta, v, need);
    }
}

// Snow stands as a block where sand falls apart. A jelly block bends by rho g H^2 / (2 G) under a sideways pull and
// comes back to its shape.
static void solids() {
    double wide[2] = {};
    for (int kind = 0; kind < 2; ++kind) {
        World w; w.params.groundPlane = true;
        ParticleDesc d; d.spacing = 0.05f;
        ParticleMatter p(d);
        p.addBox({-0.2, 0, -0.2}, {0.2, 0.4, 0.2}, p.addMatter(kind ? Matter::snow() : Matter::sand()));
        run(p, w, 150);
        for (int i = 0; i < p.count(); ++i) wide[kind] += std::fabs(p.position(i).x) * 4 / 0.4 / p.count();  // 1: as at the start
    }
    CHECK(wide[1] < 1.12 && wide[0] > 1.3, "width: snow %.2f, sand %.2f", wide[1], wide[0]);

    World w; w.params.groundPlane = true; w.params.groundFriction = 100;
    ParticleDesc d; d.spacing = 0.05f;
    ParticleMatter p(d);
    p.params.sleeping = false;
    Matter jelly = Matter::jelly(); jelly.stiffness = 8000; jelly.wallFriction = 100;
    p.addBox({-0.5, 0, -0.5}, {0.5, 0.4, 0.5}, p.addMatter(jelly));
    std::vector<int> ids; std::vector<double> at;
    run(p, w, 120);
    for (int i = 0; i < p.count(); ++i) if (p.position(i).y > 0.3 && std::fabs(p.position(i).x) < 0.3) { ids.push_back(p.idOf(i)); at.push_back(p.position(i).x); }
    auto shift = [&] { double s = 0; for (size_t k = 0; k < ids.size(); ++k) s += p.position(p.indexOf(ids[k])).x - at[k]; return s / double(ids.size()); };
    p.params.gravity = {3, -9.81f, 0};
    double bent = 0;
    for (int i = 0; i < 240; ++i) { run(p, w, 1); if (i >= 120) bent += shift() / 120; }
    const double need = 1000 * 3 * 0.4 * 0.4 / 2 / 8000;
    CHECK(bent > 0.6 * need && bent < 1.5 * need, "jelly bends by %.4f m, formula %.4f", bent, need);
    p.params.gravity = {0, -9.81f, 0};
    run(p, w, 120);
    double back = 0;  // it still wobbles, 4 H / sqrt(G / rho) = 0.57 s: the mean of two swings
    for (int i = 0; i < 68; ++i) { run(p, w, 1); back += shift() / 68; }
    CHECK(std::fabs(back) < 0.15 * need, "jelly stays bent by %.4f m", back);
}

// Nothing passes: fast streams against thin plates, a hull, a mesh, a height field, voxels and a flying box.
static void tight() {
    World w;
    BodyDef b; b.type = BodyType::Static;
    b.position = {0, 0, 0}; w.addBox(b, {1.5f, 0.005f, 1.5f});                 // 1 cm
    for (int k = -1; k <= 1; k += 2) { b.position = {k * 1.0, 1, 0}; w.addBox(b, {0.005f, 1, 1.5f}); b.position = {0, 1, k * 1.0}; w.addBox(b, {1.5f, 1, 0.005f}); }
    b.position = {0, 2, 0}; w.addBox(b, {1.5f, 0.005f, 1.5f});
    ParticleDesc d; d.spacing = 0.06f;
    ParticleMatter p(d);
    const int water = p.addMatter(Matter::water());
    p.addBox({-0.4, 0.5, -0.4}, {0.4, 1.2, 0.4}, water, {30, -20, 10});
    p.addBall({0, 1.6, 0}, 0.2f, water, {-40, 0, 60});
    int out = 0;
    for (int i = 0; i < 120; ++i) {
        run(p, w, 1);
        if (i == 60) { BodyDef m; m.type = BodyType::Dynamic; m.density = 500; m.position = {0, 1.7, 0}; m.linearVelocity = {5, -25, 3}; w.addBox(m, {0.2f, 0.02f, 0.2f}); }
        for (int k = 0; k < p.count(); ++k) { const DVec3 q = p.position(k); if (q.y < 0 || q.y > 2 || std::fabs(q.x) > 1 || std::fabs(q.z) > 1) ++out; }
    }
    CHECK(out == 0, "%d times outside the thin tank", out);

    // the ground as a mesh, a height field, voxels and a hull: a splash on each
    std::vector<Vec3> v; std::vector<uint32_t> ix; std::vector<float> hs;
    auto hill = [](float x, float z) { return 0.25f * det::sin(3 * x) * det::cos(2.5f * z); };
    for (int j = 0; j <= 24; ++j) for (int i = 0; i <= 24; ++i) { const float x = (float(i) - 12) * 0.125f, z = (float(j) - 12) * 0.125f; v.push_back({x, hill(x, z), z}); hs.push_back(hill(x, z)); }
    for (uint32_t j = 0; j < 24; ++j) for (uint32_t i = 0; i < 24; ++i) { const uint32_t a = j * 25 + i; for (uint32_t q : {a, a + 25, a + 1, a + 1, a + 25, a + 26}) ix.push_back(q); }
    VoxelGrid grid; grid.nx = grid.nz = 12; grid.ny = 4; grid.cell = 0.25f; grid.solid.assign(12 * 4 * 12, 0);
    for (int z = 0; z < 12; ++z) for (int y = 0; y < 4; ++y) for (int x = 0; x < 12; ++x) if (y < 1 + (x * 7 + z * 5) % 3) grid.solid[size_t(x + 12 * (y + 4 * z))] = 1;
    std::vector<Vec3> cone; for (int k = 0; k < 10; ++k) { float s, c; det::sincos(0.628f * float(k), s, c); cone.push_back({1.4f * c, 0, 1.4f * s}); } cone.push_back({0, 0.5f, 0}); cone.push_back({0, -0.3f, 0});
    for (int kind = 0; kind < 4; ++kind) {
        World g; BodyDef s; s.type = BodyType::Static;
        if (kind == 0) g.addMesh(s, buildMesh(v.data(), int(v.size()), ix.data(), int(ix.size() / 3)));
        if (kind == 1) g.addHeightField(s, makeHeightField(25, 25, 0.125f, hs));
        if (kind == 2) { s.position = {-1.5, 0, -1.5}; g.addVoxels(s, std::make_shared<VoxelGrid>(grid)); }
        if (kind == 3) g.addHull(s, buildHull(cone.data(), int(cone.size())));
        ParticleMatter q(d);
        q.addBox({-0.3, 1, -0.3}, {0.3, 1.5, 0.3}, q.addMatter(Matter::water()), {0, -35, 0});
        int under = 0;
        for (int i = 0; i < 45; ++i) {
            q.step(kDt, &g); g.step(kDt);
            for (int k = 0; k < q.count(); ++k) {
                const DVec3 at = q.position(k);
                if (std::max(std::fabs(at.x), std::fabs(at.z)) > (kind == 3 ? 0.9 : 1.4)) continue;
                double floor = double(hill(float(at.x), float(at.z))) - 0.03;
                if (kind == 2) { const int x = int((at.x + 1.5) * 4), z = int((at.z + 1.5) * 4); floor = 0.25 * (1 + (x * 7 + z * 5) % 3) - 0.01; }
                if (kind == 3) floor = 0;
                under += at.y < floor;
            }
        }
        CHECK(under == 0, "ground %d: %d times below", kind, under);
    }
}

// Without gravity a ball flies into a blob of water: nothing else can change the momentum of the two.
static void momentum() {
    World w; w.params.gravity = {};
    ParticleDesc d; d.spacing = 0.06f;
    ParticleMatter p(d);
    p.params.gravity = {}; p.params.sleeping = false;
    p.addBall({0, 0, 0}, 0.4f, p.addMatter(Matter::water()));
    BodyDef b; b.density = 2000; b.position = {-0.7, 0.05, 0.03}; b.linearVelocity = {6, 0, 0}; b.allowSleep = false;
    const int ball = w.addSphere(b, 0.12f);
    const Vec3 before = w.linearVelocity(ball) * w.mass(ball);
    run(p, w, 40);
    const Vec3 after = w.linearVelocity(ball) * w.mass(ball) + p.momentum();
    CHECK(length(p.momentum()) > 0.2f * length(before), "hardly touched");
    CHECK(length(after - before) < 0.002f * length(before), "momentum %.3f %.3f %.3f of %.3f", after.x, after.y, after.z, before.x);
}

// A dam breaks on a dry floor: the front is slower than Ritter's 2 sqrt(g h) and faster than sqrt(g h); and the
// energy never grows.
static void dam() {
    World w; tank(w, 1.6f, 0.16f, 2);
    ParticleDesc d; d.spacing = 0.04f;
    ParticleMatter p(d);
    p.addBox({-1.6, 0, -0.16}, {-1.0, 0.6, 0.16}, p.addMatter(Matter::water()));
    double front[2] = {}, last = p.energy(), worst = 0;
    for (int i = 0; i < 36; ++i) {
        p.step(kDt, &w);
        const double e = p.energy();
        worst = std::max(worst, e - last); last = e;
        if (i == 14 || i == 29) { std::vector<double> x; for (int k = 0; k < p.count(); ++k) x.push_back(p.position(k).x); std::sort(x.begin(), x.end()); front[i == 29] = x[x.size() * 99 / 100]; }
    }
    const double v = (front[1] - front[0]) / 0.25, c = std::sqrt(9.81 * 0.6);
    CHECK(v > 1.0 * c && v < 2.0 * c, "front %.2f m/s = %.2f sqrt(g h)", v, v / c);
    CHECK(worst < 0.01 * p.mass() * 9.81 * 0.6, "energy grew by %.2f J in a step", worst);
}

// Two pools joined by a hole at the floor find one level.
static void vessels() {
    World w; tank(w, 0.8f, 0.2f, 2);
    BodyDef b; b.type = BodyType::Static; b.position = {0, 1.2, 0}; w.addBox(b, {0.1f, 1.0f, 0.2f});
    ParticleDesc d; d.spacing = 0.05f;
    ParticleMatter p(d);
    const int m = p.addMatter(Matter::water());
    p.addBox({-0.8, 0, -0.2}, {-0.1, 0.8, 0.2}, m);
    p.addBox({-0.1, 0, -0.2}, {0.8, 0.2, 0.2}, m);
    run(p, w, 420);
    int side[2] = {};
    for (int i = 0; i < p.count(); ++i) if (std::fabs(p.position(i).x) > 0.1) ++side[p.position(i).x > 0];
    CHECK(std::fabs(double(side[0]) / side[1] - 1) < 0.08, "left %d, right %d particles", side[0], side[1]);
}

// Sources, budget, drains, ids.
static void balance() {
    World w; tank(w, 0.5f, 0.5f, 2);
    ParticleDesc d; d.spacing = 0.05f; d.maxParticles = 1500;
    ParticleMatter p(d);
    const int m = p.addMatter(Matter::water());
    const int tap = p.addSource({0, 1.5, 0}, {0, -1, 0}, 0.12f, 2, m);
    const int first = p.add({0.3, 0.1, 0.3}, m);
    run(p, w, 60);
    const double made = p.count() - 1, need = double(p.sourceRate(tap)) / double(p.particleVolume());
    CHECK(std::fabs(made / need - 1) < 0.05, "%.0f particles in a second, rate says %.0f", made, need);
    CHECK(p.indexOf(first) >= 0 && p.idOf(p.indexOf(first)) == first, "id lost");
    run(p, w, 120);
    CHECK(p.count() <= 1500 && p.stats().recycled > 0 && p.indexOf(first) < 0, "budget: %d particles, %d recycled", p.count(), int(p.stats().recycled));
    run(p, w, 200);  // everything has its size now
    const long before = g_allocations;
    for (int i = 0; i < 60; ++i) p.step(kDt, &w);
    CHECK(g_allocations - before <= 2, "%ld allocations in 60 steps with a running tap", g_allocations - before);
    p.setSourceSpeed(tap, 0);
    const int gone = p.removeBox({-1, 0, -1}, {0, 2, 1});
    const ParticleStats& s = p.stats();
    CHECK(gone > 0 && p.count() == int(s.added - s.removed - s.recycled - s.lost), "count %d", p.count());
    run(p, w, 400);
    CHECK(p.stats().awake == 0, "%d of %d still awake, rms %.3f", p.stats().awake, p.count(), rms(p));
    BodyDef b; b.position = {0, 1.5, 0}; w.addSphere(b, 0.15f);
    run(p, w, 50);
    CHECK(p.stats().awake > p.count() / 3, "a falling ball wakes only %d", p.stats().awake);
}

static uint64_t scene(int threads, int steps) {
    World w; tank(w, 0.5f, 0.5f, 2);
    ParticleDesc d; d.spacing = 0.06f; d.maxParticles = 4000;
    ParticleMatter p(d);
    Jobs jobs(threads);
    p.setJobs(&jobs); w.setJobs(&jobs);
    const int water = p.addMatter(Matter::water()), sand = p.addMatter(Matter::sand()), jelly = p.addMatter(Matter::jelly()), snow = p.addMatter(Matter::snow());
    p.addBox({-0.5, 0, -0.5}, {0, 0.6, 0.5}, water);
    p.addBox({0.05, 0, -0.5}, {0.5, 0.4, 0}, sand);
    p.addBox({0.05, 0.5, -0.3}, {0.35, 0.8, 0}, jelly);
    p.addBall({0.2, 0.9, 0.25}, 0.15f, snow, {0, -3, 0});
    p.addSource({0.2, 1.5, 0.3}, {-1, -1, 0}, 0.1f, 3, water);
    for (int i = 0; i < 6; ++i) { BodyDef b; b.density = 250.0f * float(1 + i); b.position = {-0.3 + 0.12 * i, 1.0 + 0.15 * i, -0.2 + 0.1 * i}; if (i % 2) w.addBox(b, {0.08f, 0.05f, 0.1f}); else w.addSphere(b, 0.08f); }
    for (int i = 0; i < steps; ++i) { p.step(kDt, &w); w.step(kDt); }
    return p.stateHash() ^ w.stateHash();
}
static void determinism() {
    const uint64_t one = scene(1, 60);
    std::printf("particles hash 0x%016llx\n", (unsigned long long)one);
    CHECK(one == 0x37ae433a9d90a296ULL, "golden hash changed: 0x%016llx", (unsigned long long)one);
    CHECK(one == scene(2, 60) && one == scene(4, 60), "threads change the result");
    // a snapshot goes on like the original
    World w; tank(w, 0.4f, 0.4f, 1);
    ParticleMatter p; p.addBox({-0.4, 0, -0.4}, {0.4, 0.5, 0.4}, p.addMatter(Matter::sand()));
    run(p, w, 20);
    ParticleMatter copy = p;
    for (int i = 0; i < 20; ++i) { p.step(kDt, &w); copy.step(kDt, &w); }
    CHECK(p.stateHash() == copy.stateHash(), "the snapshot went another way");
}

static void misuse() {
    const float nan = std::numeric_limits<float>::quiet_NaN(), inf = std::numeric_limits<float>::infinity();
    ParticleDesc d; d.spacing = nan; d.maxParticles = -5; d.origin = {double(nan), 0, 0};
    ParticleMatter z(d);
    z.step(kDt);
    ParticleMatter p;
    Matter bad; bad.density = nan;
    CHECK(p.addMatter(bad) == -1 && p.add({0, 0, 0}, 0) == -1 && p.addBox({0, 0, 0}, {1, 1, 1}, 0) == 0, "nothing exists yet");
    bad.density = 0;
    CHECK(p.addMatter(bad) == -1, "no density");
    const int m = p.addMatter(Matter::sand());
    CHECK(p.addBox({0, 0, 0}, {double(inf), 1, 1}, m) == 0 && p.addBox({1, 1, 1}, {0, 0, 0}, m) == 0 && p.addBall({0, 0, 0}, nan, m) == 0 && p.add({1e9, 0, 0}, m) == -1, "nonsense accepted");
    CHECK(p.addSource({0, 0, 0}, {}, 1, 1, m) == -1 && p.addSource({0, 0, 0}, {0, 1, 0}, nan, 1, m) == -1 && p.addSource({0, 0, 0}, {0, 1, 0}, 0.1f, 1, 9) == -1, "nonsense source");
    p.setSourceSpeed(7, 1); p.setMatter(9, bad); p.setMatter(m, bad);
    for (int i = 0; i < 50; ++i) p.add({0, 1, 0}, m);  // all at one place
    for (int i = 0; i < 30; ++i) p.step(kDt);
    p.step(0); p.step(-1); p.step(nan);
    bool fine = true;
    for (int i = 0; i < p.count(); ++i) fine &= finite(p.velocity(i)) && length(p.velocity(i)) < 100;
    CHECK(fine && p.count() == 50, "50 particles at one point");
    CHECK(p.indexOf(-1) == -1 && p.indexOf(123456) == -1 && p.idOf(-1) == -1 && p.position(999).y == 0 && !p.awake(-3), "reads outside");
    p.clear(); p.step(kDt); p.removeBox({-1, -1, -1}, {1, 1, 1});
    CHECK(p.count() == 0, "cleared");
}

int main(int argc, char** argv) {
    struct { const char* name; void (*f)(); } all[] = {{"pressure", pressure}, {"floating", floating}, {"friction", friction}, {"heap", heap}, {"viscous", viscous}, {"solids", solids}, {"tight", tight},
                                                         {"momentum", momentum}, {"dam", dam}, {"vessels", vessels}, {"balance", balance}, {"determinism", determinism}, {"misuse", misuse}};
    for (auto& t : all) if (argc < 2 || !std::strcmp(argv[1], t.name)) t.f();
    return finish("particles3d");
}
