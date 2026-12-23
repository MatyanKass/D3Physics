// Matter made of particles: pressure, floating, friction, bonds, tightness, balance, determinism.
#include <algorithm>
#include <atomic>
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
static std::atomic<long> g_allocations{0};  // worker threads allocate too
[[gnu::noinline]] void* operator new(size_t n) { ++g_allocations; if (void* p = std::malloc(n ? n : 1)) return p; std::abort(); }
[[gnu::noinline]] void* operator new(size_t n, const std::nothrow_t&) noexcept { ++g_allocations; return std::malloc(n ? n : 1); }
[[gnu::noinline]] void operator delete(void* p) noexcept { std::free(p); }
[[gnu::noinline]] void operator delete(void* p, const std::nothrow_t&) noexcept { std::free(p); }
[[gnu::noinline]] void operator delete(void* p, size_t) noexcept { std::free(p); }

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
static void floating(float quality) {
    World w; tank(w, 0.6f, 0.6f, 2);
    ParticleDesc d; d.spacing = 0.06f;
    ParticleMatter p(d);
    p.params.sleeping = false;
    p.params.quality = quality;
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

// Bodies that lie flat on the floor when the water comes: light ones rise and float at the depth of Archimedes, a heavy
// one stays, and one with water on one side only does not fly.
static void lifted(float quality) {
    World w; tank(w, 0.8f, 0.5f, 2);
    ParticleDesc d; d.spacing = 0.05f;
    ParticleMatter p(d);
    p.params.sleeping = false;
    p.params.quality = quality;
    BodyDef b;
    b.density = 400; b.position = {-0.45, 0.15, 0}; const int cube = w.addBox(b, {0.15f, 0.15f, 0.15f});
    b.density = 600; b.position = {0.1, 0.1, 0}; const int plate = w.addBox(b, {0.2f, 0.1f, 0.3f});
    b.density = 2500; b.position = {0.55, 0.1, 0}; const int stone = w.addBox(b, {0.1f, 0.1f, 0.1f});
    for (int i = 0; i < 60; ++i) w.step(kDt);
    CHECK(std::fabs(w.position(cube).y - 0.15) < 0.01, "the cube lies at %.3f", w.position(cube).y);
    // rain of 0.4 m, layer by layer, slowly
    const int water = p.addMatter(Matter::water());
    int n = 0;
    double high = 0;
    for (int layer = 0; layer < 9; ++layer) { n += p.addBox({-0.8, 0.9, -0.5}, {0.8, 0.95, 0.5}, water, {0, -1, 0}); run(p, w, 30); high = std::max(high, double(w.position(stone).y)); }
    run(p, w, 240);
    double y[3] = {};
    for (int k = 0; k < 60; ++k) { run(p, w, 1); y[0] += w.position(cube).y / 60; y[1] += w.position(plate).y / 60; y[2] += w.position(stone).y / 60; }
    const double under = 0.027 * 0.4 + 0.048 * 0.6 + 0.008, level = (n * double(p.particleVolume()) + under) / 1.6;
    CHECK(std::fabs(y[0] - 0.15 - (level - 0.12)) < 0.03, "cube: underside at %.3f, Archimedes %.3f", y[0] - 0.15, level - 0.12);
    CHECK(std::fabs(y[1] - 0.1 - (level - 0.12)) < 0.03, "plate: underside at %.3f, Archimedes %.3f", y[1] - 0.1, level - 0.12);
    CHECK(y[2] < 0.11 && high < 0.115, "the stone at %.3f, once at %.3f", y[2], high);
}

// The push on a round body under water is rho g V: held in the middle of the water, and lying on the floor, where
// particles reach only a part of its underside. On the floor that is a small difference of large forces, so the
// limit is a tenth of pressure * footprint there.
static void sunken(float quality) {
    int n = 0;
    struct Case { bool capsule, floor; float spacing; };
    for (const Case c : {Case{false, false, 0.05f}, Case{true, false, 0.07f}, Case{false, true, 0.05f}, Case{false, true, 0.07f}, Case{true, true, 0.05f}}) {
        if (quality < 1 && n++ % 2) continue;
        World w; tank(w, 0.5f, 0.5f, 2);
        ParticleDesc d; d.spacing = c.spacing;
        ParticleMatter p(d);
        p.params.sleeping = false;
        p.params.quality = quality;
        const double r = c.capsule ? 0.1 : 0.15, volume = c.capsule ? 3.14159 * r * r * (0.3 + 4 * r / 3) : 4.18879 * r * r * r, footprint = c.capsule ? 0.0914 : 0.0707;
        BodyDef b; b.density = 2500; b.position = {0, c.floor ? r : 0.3, 0};
        if (!c.floor) b.lockLinear = b.lockAngular = 7;
        if (c.capsule) b.rotation = axisAngle({1, 0, 0}, 1.5707963f);
        const int body = c.capsule ? w.addCapsule(b, 0.15f, 0.1f) : w.addSphere(b, 0.15f);
        p.addBox({-0.5, 0, -0.5}, {0.5, 0.6, 0.5}, p.addMatter(Matter::water()));
        run(p, w, 150);
        double up = 0;
        for (int k = 0; k < 90; ++k) { run(p, w, 1); Vec3 f, t; p.bodyPush(body, f, t); up += double(f.y) / 90; }
        const double buoyancy = volume * 9810, most = c.floor ? 0.1 * 0.6 * 9810 * footprint : 0.15 * buoyancy;
        CHECK(std::fabs(up - buoyancy) < most, "%s %s, spacing %.2f: pushed with %.0f N, Archimedes %.0f +- %.0f N", c.capsule ? "capsule" : "ball", c.floor ? "on the floor" : "under water", double(c.spacing), up, buoyancy, most);
        CHECK(std::fabs(w.position(body).y - b.position.y) < 0.01, "it is at %.3f", w.position(body).y);
    }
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

// A dam breaks over a bank of sand: grains and water change places in memory, yet the pool comes to rest and the
// sand stays below.
static void mixed() {
    World w; tank(w, 1, 0.3f, 2);
    ParticleDesc d; d.spacing = 0.06f;
    ParticleMatter p(d);
    p.params.sleeping = false;
    const int water = p.addMatter(Matter::water()), sand = p.addMatter(Matter::sand());
    p.addBox({-1, 0, -0.3}, {-0.3, 0.8, 0.3}, water);
    p.addBox({0.5, 0, -0.3}, {1, 0.4, 0.3}, sand);
    run(p, w, 480);
    double speed = 0, high[2] = {}; int n[2] = {};
    for (int i = 0; i < p.count(); ++i) { const int k = p.matterOf(i) == sand; high[k] += p.position(i).y; ++n[k]; speed += double(lengthSq(p.velocity(i))); }
    speed = std::sqrt(speed / p.count());
    CHECK(speed < 0.08, "still %.3f m/s after 8 s", speed);
    CHECK(high[1] / n[1] < high[0] / n[0], "sand at %.3f, water at %.3f", high[1] / n[1], high[0] / n[0]);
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
    CHECK(g_allocations.load() - before <= 2, "%ld allocations in 60 steps with a running tap", g_allocations.load() - before);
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
static uint64_t cheap(int threads) {  // a dam breaks, with light sub-steps
    World w; tank(w, 0.8f, 0.4f, 2);
    ParticleDesc d; d.spacing = 0.05f;
    ParticleMatter p(d);
    Jobs jobs(threads);
    p.setJobs(&jobs); w.setJobs(&jobs);
    p.params.quality = 0;
    p.addBox({-0.8, 0, -0.4}, {0, 1, 0.4}, p.addMatter(Matter::water()));
    int steps = 0;
    for (int i = 0; i < 90; ++i) { p.step(kDt, &w); w.step(kDt); steps += p.stats().light; }
    CHECK(steps > 20, "only %d light sub-steps", steps);
    return p.stateHash();
}

static void determinism() {
    const uint64_t low = cheap(1);
    std::printf("cheap water hash 0x%016llx\n", (unsigned long long)low);
    CHECK(low == 0x61554aa12ff1e57fULL, "golden hash of cheap water changed: 0x%016llx", (unsigned long long)low);
    CHECK(low == cheap(2) && low == cheap(4), "threads change the cheap water");
    const uint64_t one = scene(1, 60);
    std::printf("particles hash 0x%016llx\n", (unsigned long long)one);
    CHECK(one == 0x113483299bcc74dfULL, "golden hash changed: 0x%016llx", (unsigned long long)one);
    CHECK(one == scene(2, 60) && one == scene(4, 60), "threads change the result");
    // a snapshot goes on like the original
    World w; tank(w, 0.4f, 0.4f, 1);
    ParticleMatter p; p.addBox({-0.4, 0, -0.4}, {0.4, 0.5, 0.4}, p.addMatter(Matter::sand()));
    run(p, w, 20);
    ParticleMatter copy = p;
    for (int i = 0; i < 20; ++i) { p.step(kDt, &w); copy.step(kDt, &w); }
    CHECK(p.stateHash() == copy.stateHash(), "the snapshot went another way");
}

// Light sub-steps look for no walls: still no drop may pass a thin one. Asleep and afloat a body is pushed with its weight.
static void light() {
    for (float speed : {2.0f, 4.0f, 5.5f}) {
        World w; tank(w, 0.25f, 0.25f, 2);
        BodyDef b; b.type = BodyType::Static; b.position = {3, 1.5, 0}; w.addBox(b, {0.005f, 1.5f, 2});
        ParticleDesc d; d.spacing = 0.05f;
        ParticleMatter p(d);
        p.params.sleeping = false; p.params.quality = 0;
        const int water = p.addMatter(Matter::water());
        p.addBox({-0.25, 0, -0.25}, {0.25, 0.55, 0.25}, water);
        run(p, w, 60);
        for (int i = 0; i < 20; ++i) for (int j = 0; j < 20; ++j) p.add({2 + 0.0137 * i, 0.7 + 0.1 * i, -1 + 0.1 * j + 0.003 * i}, water, {speed, 2, 0});
        int behind = 0, steps = 0;
        for (int k = 0; k < 90; ++k) { run(p, w, 1); steps += p.stats().light; }
        for (int i = 0; i < p.count(); ++i) behind += p.position(i).x > 3 && p.position(i).y < 3;
        CHECK(behind == 0 && steps > 45, "%d drops of %.1f m/s passed, %d light sub-steps", behind, double(speed), steps);
    }
    World w; tank(w, 0.6f, 0.6f, 2);
    ParticleDesc d; d.spacing = 0.06f;
    ParticleMatter p(d);
    p.params.sleeping = false; p.params.quality = 0;
    p.addBox({-0.6, 0, -0.6}, {0.6, 0.6, 0.6}, p.addMatter(Matter::water()));
    BodyDef b; b.density = 700; b.position = {0.2, 0.75, 0};
    const int raft = w.addBox(b, {0.2f, 0.1f, 0.4f});
    run(p, w, 300);
    w.sleep(raft);
    double up = 0;
    for (int k = 0; k < 120; ++k) { run(p, w, 1); Vec3 f, t; p.bodyPush(raft, f, t); if (k >= 60) up += double(f.y) / 60; }
    const double weight = double(w.mass(raft)) * 9.81;
    CHECK(!w.isAwake(raft) && p.stats().light > 0 && std::fabs(up / weight - 1) < 0.05, "asleep (%d) it is carried with %.0f of %.0f N", !w.isAwake(raft), up, weight);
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
    // water turns into sand through a property, while the sub-steps change too
    ParticleMatter q; q.addBox({0, 0, 0}, {1, 1, 1}, q.addMatter(Matter::water()));
    PropertyRegistry reg; q.registerProperties(reg, "p.");
    q.step(kDt);
    reg.find("p.matter0.friction")->set(0.6f); reg.find("p.quality")->set(0);
    q.step(kDt); q.step(kDt);
    CHECK(q.matter(0).friction == 0.6f && finite(q.momentum()), "property");
    p.clear(); p.step(kDt); p.removeBox({-1, -1, -1}, {1, 1, 1});
    CHECK(p.count() == 0, "cleared");
}

// Deep water at 60 Hz: the pressure alone asks for short steps, at every quality. Shallow water gets along with one.
static void deep() {
    for (float quality : {0.0f, 0.3f, 1.0f}) for (float high : {0.2f, 0.8f, 1.4f}) {
        World w; tank(w, 0.25f, 0.25f, 3);
        ParticleDesc d; d.spacing = 0.05f;
        ParticleMatter p(d);
        p.params.sleeping = false;
        p.params.quality = quality;
        p.addBox({-0.25, 0, -0.25}, {0.25, high, 0.25}, p.addMatter(Matter::water()));
        run(p, w, 120);
        double crowd = 0, middle = 0, press = 0, need = 0;
        for (int k = 0; k < 30; ++k) {
            run(p, w, 1);
            for (int i = 0; i < p.count(); ++i) {
                const double y = p.position(i).y;
                crowd += double(p.crowd(i)) / p.count() / 30; middle += y / p.count() / 30;
                if (y < 0.1) { press += double(p.pressure(i)); need += 9810 * (double(high) - y); }
            }
        }
        CHECK(crowd > 0.88 && crowd < 1.06, "quality %.1f, %.1f m deep: density %.3f", quality, high, crowd);
        CHECK(middle > 0.45 * double(high) && middle < 0.53 * double(high), "quality %.1f, %.1f m deep: centre of mass at %.3f m", quality, high, middle);
        CHECK(press / need > 0.8 && press / need < 1.15, "quality %.1f, %.1f m deep: %.2f of the weight at the bottom", quality, high, press / need);
        CHECK(rms(p) < (high < 1 ? 0.08 : 0.15), "quality %.1f, %.1f m deep: boils with %.3f m/s", quality, high, rms(p));
        CHECK(quality < 0.5f || p.stats().light == 0, "%d light sub-steps", p.stats().light);
        if (high < 0.3f) CHECK(p.stats().substeps == 1, "%d sub-steps for shallow water", p.stats().substeps);
    }
}

int main(int argc, char** argv) {
    struct { const char* name; void (*f)(); } all[] = {{"pressure", pressure}, {"deep", deep}, {"floating", [] { floating(1); floating(0); }}, {"lifted", [] { lifted(1); lifted(0); }}, {"sunken", [] { sunken(1); sunken(0); }}, {"light", light}, {"tight", tight},
                                                         {"momentum", momentum}, {"dam", dam}, {"vessels", vessels}, {"mixed", mixed}, {"balance", balance}, {"determinism", determinism}, {"misuse", misuse}};
    for (auto& t : all) if (argc < 2 || !std::strcmp(argv[1], t.name)) t.f();
    return finish("particles3d");
}
