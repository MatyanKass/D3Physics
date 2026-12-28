// Air in the water, foam and wet ground against formulas: rise in still water, transport by a current, the loss of a
// bore, nothing from calm water, an exact balance, the same bits with any number of threads.
#include <cinttypes>
#include <cmath>
#include <limits>

#include "check.h"
#include "d3/core/detmath.h"
#include "d3/core/jobs.h"
#include "d3/physics/d3/water3d.h"
#include "d3/physics/d3/world.h"

using namespace d3;
using namespace d3::phys::dim3;

static const float kDt = 1 / 60.0f;

static WaterSurface pool(int nx, int nz, float cell, float depth) {
    WaterDesc d; d.nx = nx; d.nz = nz; d.cell = cell;
    WaterSurface s(d);
    s.setGround([depth](double, double) { return -double(depth); });
    s.fill(0);
    s.params.air = true;
    return s;
}
static bool balanced(const WaterSurface& s) { const auto b = s.airBalance(); return b.born == b.risen + b.gone + b.there; }

static void rise() {
    // stirred water: d air / dt = -air * speed / depth
    for (float depth : {0.25f, 0.6f}) {
        WaterSurface s = pool(32, 32, 0.25f, depth);
        s.params.fineBubbles = 1; s.params.bubbleSpeed = 0.27f;
        s.step(kDt);
        s.addAir(0, 0, 1.5f, 0.05f);
        const double first = double(s.airBalance().there);
        CHECK(std::fabs(first * s.airBalance().unit - 0.05) < 1e-4, "added %g m^3 instead of 0.05", first * s.airBalance().unit);
        const int steps = 60;
        for (int i = 0; i < steps; ++i) s.step(kDt);
        const double left = double(s.airBalance().there) / first, want = std::exp(-0.27 * steps / 60.0 / double(depth));
        CHECK(std::fabs(left - want) < 0.02 * want + 0.005, "after 1 s in %g m there is %g of the air, not %g", double(depth), left, want);
        for (int i = 0; i < 1200; ++i) s.step(kDt);
        CHECK(s.airBalance().there == 0 && balanced(s), "a rest of the air stays for ever");
    }
    // the fine rest is slow: less air rises later in proportion
    WaterSurface s = pool(32, 32, 0.25f, 1);
    s.step(kDt);
    s.addAir(0, 0, 1.5f, 0.2f);
    auto half = [&] { const int64_t a = s.airBalance().there; int n = 0; while (s.airBalance().there * 2 > a && n < 5000) { s.step(kDt); ++n; } return float(n) * kDt; };
    const float t1 = half();
    for (int i = 0; i < 900; ++i) s.step(kDt);
    const float t2 = half();
    CHECK(t1 > 2 && t1 < 4 && t2 > 2 * t1, "half of the cloud rises in %g s, half of its rest in %g s", double(t1), double(t2));
}

static void foamLife() {
    // dF/dt = -(F / b + F^2 / f): F = c e / (1 - c e b / f), e = exp(-t / b), c = F0 / (1 + F0 b / f). In calm water at 0.4 of the pace.
    WaterSurface s = pool(32, 32, 0.25f, 0.3f);
    s.params.bubbleSpeed = 10; s.params.fineBubbles = 1;  // everything comes up at once
    s.step(kDt);
    for (int k = 0; k < 4; ++k) { s.addAir(0.1, 0.1, 1.5f, 0.2f); s.step(kDt); s.step(kDt); }
    for (int k = 0; k < 10; ++k) s.step(kDt);
    double f0 = double(s.foam(16, 16));
    CHECK(f0 > 0.6, "air that came up made a foam of %g", f0);
    double b = 5 / 0.4, f = 0.8 / 0.4;
    for (int i = 1; i <= 600; ++i) {
        s.step(kDt);
        if (i % 120) continue;
        const double e = std::exp(-double(i) / 60 / b), c = f0 / (1 + f0 * b / f), want = c * e / (1 - c * e * b / f), is = double(s.foam(16, 16));
        CHECK(std::fabs(is - want) < 0.01, "foam %g after %d s, not %g", is, i / 60, want);
    }
}

static void current() {
    // a slab of water under way: far from the walls it keeps its speed, and the cloud goes along
    WaterSurface s = pool(256, 48, 0.25f, 1);
    s.params.damping = s.params.bedFriction = 0; s.params.bubbleSpeed = 0;
    s.push(0, 0, 1000, {1, 0, 0});
    s.step(kDt);
    s.addAir(0, 0, 1, 0.1f);
    auto place = [&] { double x = 0, m = 0; for (int j = 0; j < s.nz(); ++j) for (int i = 0; i < s.nx(); ++i) { const double a = double(s.air(i, j)); x += a * (i + 0.5) * 0.25; m += a; } return x / m; };
    const double from = place();
    double way = 0;
    for (int i = 0; i < 240; ++i) { way += double(s.velocity(128, 24).x) * double(kDt); s.step(kDt); }
    const double went = place() - from;
    CHECK(way > 1.5 && std::fabs(went - way) < 0.03 * way, "the cloud went %g m, the water %g m", went, way);
    CHECK(balanced(s) && s.airBalance().risen == 0, "air got lost on the way");
}

static void calm() {
    // still water, and a standing wave 10 cm high and 8 m long on 1 m of water
    WaterSurface s = pool(64, 16, 0.25f, 1);
    for (int i = 0; i < 60; ++i) s.step(kDt);
    CHECK(s.airBalance().born == 0, "air from still water");
    for (int j = 0; j < 16; ++j) for (int i = 0; i < 64; ++i) s.addWater((i - 31.5) * 0.25, (j - 7.5) * 0.25, float(0.05 * std::cos(6.2831853 * (i + 0.5) / 32) * 0.0625));
    for (int i = 0; i < 1200; ++i) s.step(kDt);
    CHECK(s.airBalance().born == 0, "air from a gentle wave: %g m^3", double(s.airBalance().born) * s.airBalance().unit);
}

// Dam break onto water of depth h1; returns the air born per second and metre of front, and the depth h2 behind it.
static double bore(float high, float low, float cell, double& h2) {
    WaterDesc d; d.nx = int(64 / cell); d.nz = 16; d.cell = cell;
    WaterSurface s(d);
    s.setGround([low](double, double) { return -double(low); });
    s.fill(0);
    s.params.air = true; s.params.bedFriction = s.params.damping = 0; s.params.dispersion = false;
    for (int j = 0; j < 16; ++j) for (int i = 0; i < d.nx / 2; ++i) s.addWater((i + 0.5 - d.nx / 2) * double(cell), (j - 7.5) * double(cell), (high - low) * cell * cell);
    for (int i = 0; i < 90; ++i) s.step(kDt);
    const int64_t a = s.airBalance().born;
    for (int i = 0; i < 90; ++i) s.step(kDt);
    h2 = double(s.depth(d.nx / 2 + int(2 / cell), 8));
    CHECK(balanced(s), "balance after a dam break");
    return double(s.airBalance().born - a) * s.airBalance().unit / 1.5 / (16 * double(cell));
}
static void bores() {
    // loss q g (h2 - h1)^3 / (4 h1 h2), a quarter of it lifts bubbles against the height of the step
    double h2, last = 0;
    for (float high : {1.1f, 1.8f, 2.5f, 4.0f}) {
        const double h1 = 0.5 + (high < 1.2f ? 0.5 : 0), made = bore(high, float(h1), 0.125f, h2), c = std::sqrt(9.81 * h2 * (h1 + h2) / (2 * h1)), want = 0.25 * (h2 - h1) * (h2 - h1) * c / (4 * h2);
        std::printf("bore %.2f -> %.2f m: %.4f m^2/s of air, formula %.4f\n", h1, h2, made, want);
        if (high < 1.2f) { CHECK(made == 0, "a smooth bore of 1 : %g took air along", h2 / h1); continue; }
        CHECK(made > 0.75 * want && made < 1.1 * want, "air of a bore %g, formula %g", made, want);
        CHECK(made > last, "a stronger bore makes less air");
        last = made;
    }
}

static double drop(float height, float speed = 0) {
    WaterSurface s = pool(64, 64, 0.125f, 1.5f);
    World w;
    BodyDef b; b.position = {0, double(height), 0}; b.density = 600; b.linearVelocity = {speed, 0, 0};
    w.addSphere(b, 0.35f);
    for (int i = 0; i < 180; ++i) { s.step(kDt, &w); w.step(kDt); }
    CHECK(balanced(s), "balance after an impact");
    return double(s.airBalance().born) * s.airBalance().unit;
}
static void impacts() {
    const double floats = drop(-0.05f), low = drop(1.2f), mid = drop(3), high = drop(8);
    std::printf("a ball of 0.18 m^3 brings in %.4f / %.4f / %.4f / %.4f m^3 of air from 0 / 1 / 3 / 8 m\n", floats, low, mid, high);
    CHECK(floats < 0.05 * low && low < mid && mid < high, "harder impacts must bring in more air");
    CHECK(high < 0.6, "too much air");
}

static void bowSpray() {
    // a box driven through the water at 6 m/s throws drops; no water is lost, and slow it throws none
    for (float speed : {6.0f, 1.5f}) {
        WaterSurface s = pool(128, 48, 0.125f, 1);
        s.params.bowSpray = 0.1f;
        World w;
        BodyDef b; b.type = BodyType::Kinematic; b.position = {-5, 0.1, 0}; b.linearVelocity = {speed, 0, 0};
        w.addBox(b, {0.8f, 0.3f, 0.5f});
        const int64_t all = s.volumeUnits() - s.inflowUnits();
        size_t most = 0;
        float ahead = 0;
        for (int i = 0; i < 60; ++i) { s.step(kDt, &w); w.step(kDt); most = std::max(most, s.drops().size()); for (const SprayDrop& q : s.drops()) ahead += q.velocity.x; }
        CHECK(speed > 2.5f ? most > 100 && ahead > 0 : most == 0, "%d drops at %g m/s", int(most), double(speed));
        CHECK(s.volumeUnits() - s.inflowUnits() == all && balanced(s), "water got lost in the spray");
    }
}

// A hull stands in the way of waves: it is no hole that they fall into, so no foam and no crests at it. The same hull
// moving through the water, or the water past it, does make foam.
static void hulls() {
    double foam[3], low = 9, high = -9; int crests[3];
    for (int k = 0; k < 3; ++k) {   // at rest; towed; at rest in water that streams by
        WaterSurface s = pool(160, 80, 0.125f, 0.8f);
        s.params.breaking = true; s.params.bowWave = 1; s.params.splashes = false;
        const float v = k ? 2.2f : 0.0f;
        World w;
        BodyDef b; b.type = BodyType::Kinematic; b.position = {k == 1 ? -5.0 : 0.0, -0.3, 0}; if (k == 1) b.linearVelocity = {v, 0, 0};
        const int id = w.addBox(b, {1.5f, 0.5f, 0.8f});
        foam[k] = 0; crests[k] = 0;
        const int steps = k ? 240 : 900;
        for (int i = 0; i < steps; ++i) {
            if (k == 0) for (float z = -4; z <= 4; z += 1) s.push(-8, double(z), 1, {0.03f * det::sin(float(i) * 0.05f), 0, 0});
            if (k == 2) for (float x = -9; x <= 9; x += 1.5f) for (float z = -4; z <= 4; z += 1) { const Vec3 now = s.velocity(int((x + 10) * 8), int((z + 5) * 8)); s.push(double(x), double(z), 1, {0.2f * (v - now.x), 0, 0}); }
            s.step(kDt, &w); w.step(kDt);
            if (i < steps - 120) continue;
            const DVec3 at = w.position(id);
            for (const CrestEvent& e : s.crests()) crests[k] += std::fabs(e.position.x - at.x) < 2.5 && std::fabs(e.position.z - at.z) < 1.8;
            if (k == 0) { const double y = s.sample(-4, 0).surface; low = std::min(low, y); high = std::max(high, y); }
            double sum = 0; int n = 0;
            for (double z = -1.8; z <= 1.8; z += 0.125) for (double x = -2.5; x <= 2.5; x += 0.125) { sum += double(s.foam(int((at.x + x + 10) * 8), int((at.z + z + 5) * 8))); ++n; }
            foam[k] += sum / n / 120;
        }
    }
    std::printf("hull 3 x 1.6 m, foam around it: at rest in waves of %.2f m %.4f, towed at 2.2 m/s %.3f, in a stream %.3f; crests %d, %d, %d\n", high - low, foam[0], foam[1], foam[2], crests[0], crests[1], crests[2]);
    CHECK(foam[0] < 0.02 && crests[0] == 0, "a hull at rest foams: %g, %d crests", foam[0], crests[0]);
    CHECK(foam[1] > 0.1 && foam[2] > 0.04, "no foam at a hull in motion: %g, in a stream: %g", foam[1], foam[2]);
}

static void falls() {
    // water running over an edge 1 m high into a pool: white below the edge, clear above it
    WaterDesc d; d.nx = 96; d.nz = 32; d.cell = 0.125f;
    WaterSurface s(d);
    s.setGround([](double x, double) { return x < 0 ? 1.0 : -0.4; });
    s.fillLake(3, 0, 0);
    s.params.air = true;
    s.addSource({-4, 1, 0}, 1, 1.5f);
    for (int i = 0; i < 600; ++i) s.step(kDt);
    double above = 0, below = 0;
    for (int j = 0; j < 32; ++j) { for (int i = 28; i < 46; ++i) above += double(s.air(i, j)); for (int i = 48; i < 64; ++i) below += double(s.air(i, j)); }
    CHECK(below > 0.5 && above < 0.02 * below, "air below the fall %g, above %g", below, above);
}

static void shore() {
    // a basin runs dry: the ground is wet, and dry again after a minute
    WaterSurface s = pool(32, 32, 0.25f, 0.2f);
    for (int i = 0; i < 10; ++i) s.step(kDt);
    CHECK(s.wetness(5, 5) == 1, "under water it is wet");
    for (int j = 0; j < 32; ++j) for (int i = 0; i < 32; ++i) s.addWater((i - 15.5) * 0.25, (j - 15.5) * 0.25, -1);
    for (int i = 0; i < 1800; ++i) s.step(kDt);
    const float half = s.wetness(5, 5);
    for (int i = 0; i < 1860; ++i) s.step(kDt);
    CHECK(std::fabs(half - 0.5f) < 0.01f && s.wetness(5, 5) == 0, "wet %g after half a minute, %g after one", double(half), double(s.wetness(5, 5)));
}

static uint64_t scene(int threads, float quality, bool look) {
    Jobs jobs(threads);
    WaterDesc d; d.nx = d.nz = 128; d.cell = 0.125f; d.maxDrops = 300;
    WaterSurface s(d);
    s.setJobs(&jobs);
    s.params.quality = quality; s.params.air = look;
    s.setGround([](double x, double z) { return -1.2 + 0.03 * (x * x + 0.6 * z * z) + (x > 3 && x < 3.4 ? 1.0 : 0.0); });
    s.fillLake(0, 0, -0.2);
    World w; w.params.groundPlane = true; w.params.groundHeight = -1.2;
    for (int i = 0; i < 10; ++i) {
        BodyDef b; b.position = {-3 + 0.6 * i, 1.0 + 0.4 * i, 0.5 * (i % 3) - 0.5}; b.density = 300 + 150 * float(i);
        if (i % 2) w.addSphere(b, 0.25f); else w.addBox(b, {0.3f, 0.2f, 0.25f});
    }
    s.addSource({-5, 0, 2}, 0.6f, 0.8f);
    for (int i = 0; i < 300; ++i) {
        s.step(kDt, &w); w.step(kDt);
        if (i == 200) { WaterSurface copy(s); s.step(kDt, &w); s = copy; s.setJobs(&jobs); }
        if (i == 220) s.moveTo(2.5, -2.2);
        if (i == 240) s.push(2, -2, 2, {2, 0, 1});
        if (look && i % 50 == 0) {
            CHECK(balanced(s), "born = risen + gone + there");
            float lo = 0, hi = 0;
            for (int z = 0; z < s.nz(); ++z) for (int x = 0; x < s.nx(); ++x) { lo = std::min({lo, s.foam(x, z), s.air(x, z)}); hi = std::max({hi, s.foam(x, z), s.air(x, z) - 0.31f * s.depth(x, z)}); }
            CHECK(lo >= 0 && hi <= 1, "foam and air within their bounds: %g .. %g", double(lo), double(hi));
        }
    }
    if (look) { std::vector<float> a, b; s.copyLook(a); s.copyFlow(b); CHECK(a.size() == 128 * 128 * 3 && b.size() == 128 * 128 * 4 && a[3 * (64 * 128 + 64) + 1] == s.foam(64, 64) && b[4 * (64 * 128 + 64) + 1] == s.depth(64, 64), "copies");
        std::vector<uint8_t> c(128 * 128 * 4, 9);
        s.lookRows(c.data(), 40, 200); s.lookRows(c.data(), 0, 40);   // the same numbers as bytes, cell by cell
        int wrong = 0;
        for (int z = 0; z < 128; ++z) for (int x = 0; x < 128; ++x) {
            const size_t k = size_t(z * 128 + x);
            wrong += c[4 * k] != uint8_t(std::min(255.0f, std::sqrt(s.air(x, z) * 4) * 255 + 0.5f)) || c[4 * k + 1] != uint8_t(s.foam(x, z) * 255 + 0.5f) || c[4 * k + 2] != uint8_t(s.wetness(x, z) * 255 + 0.5f) || c[4 * k + 3] != 0;
            const Vec3 v = s.depth(x, z) > 0 ? s.velocity(x, z) : Vec3{};   // dry: at rest in the picture
            wrong += b[4 * k + 2] != v.x || b[4 * k + 3] != v.z;
        }
        CHECK(wrong == 0, "%d cells of the pictures differ from the cells", wrong);
    }
    s.params.air = false;      // the flow never felt it
    s.step(kDt);
    return s.stateHash();
}
static uint64_t lookHash(int threads) {
    Jobs jobs(threads);
    WaterDesc d; d.nx = 192; d.nz = 128; d.cell = 0.125f;
    WaterSurface s(d);
    s.setJobs(&jobs);
    s.params.air = true;
    s.setGround([](double x, double z) { return -0.8 + 0.09 * x + 0.02 * z; });
    s.fill(0);
    World w; w.params.groundPlane = true; w.params.groundHeight = -3;
    for (int i = 0; i < 6; ++i) { BodyDef b; b.position = {-8 + 2.0 * i, 2.0 + i, double(i % 3) * 2 - 2}; b.density = 500; b.linearVelocity = {3, 0, 1}; w.addBox(b, {0.4f, 0.3f, 0.5f}); }
    for (int i = 0; i < 240; ++i) { if (i % 90 == 0) s.push(-8, 0, 5, {3, 0, 0}); s.step(kDt, &w); w.step(kDt); }
    CHECK(s.airBalance().born > 0 && balanced(s), "the scene has air");
    return s.stateHash();
}
// Wheels without bodies: drag as computed by hand, water thrown backwards from the tread, none lost.
static void wheels() {
    WaterSurface s = pool(96, 96, 0.125f, 0.3f);
    s.params.damping = 0;
    const Vec3 left{1, 0, 0};
    const auto roll = [&](double z, float spin, float v) { return s.addWheel({0, -0.3 + 0.35, z}, left, 0.35f, 0.2f, spin, {0, 0, v}, kDt); };
    CHECK(length(s.addWheel({0, 0.4, 0}, left, 0.35f, 0.2f, 20, {0, 0, 7}, kDt)) == 0 && s.drops().empty(), "a wheel in the air feels water");
    const Vec3 rest = roll(0, 0, 0);
    CHECK(rest.x == 0 && rest.z == 0 && rest.y > 0 && s.drops().empty() && s.airBalance().born == 0, "a wheel at rest stirs the water");
    // A tyre is air: under water it is lifted by 0.6 of its cylinder, half under by half of that
    const float whole = 1000 * 9.81f * 0.6f * 3.14159265f * 0.1f * 0.1f * 0.08f, under = s.addWheel({3, -0.15, 0}, left, 0.1f, 0.08f, 0, {}, kDt).y, halfway = s.addWheel({3, 0, 0}, left, 0.1f, 0.08f, 0, {}, kDt).y;
    CHECK(std::fabs(under - whole) < 0.01f * whole && std::fabs(halfway - 0.5f * whole) < 0.02f * whole, "a tyre is lifted by %g and %g N, not %g and half of it", double(under), double(halfway), double(whole));
    const int64_t v0 = s.volumeUnits();
    const Vec3 f = roll(-4, 5 / 0.35f, 5);   // rolls without slip: only its outline counts, 0.2 m * 0.3 m
    CHECK(std::fabs(f.z + 0.5f * 1000 * 0.8f * 0.2f * 0.3f * 25) < 1, "drag %g N", double(f.z));
    for (int i = 0; i < 60; ++i) { roll(-4 + i / 12.0, 5 / 0.35f, 5); s.step(kDt); }
    CHECK(s.drops().size() > 10 && s.airBalance().born > 0 && balanced(s), "a rolling wheel throws no water");
    CHECK(s.volumeUnits() == v0, "wheels lose water");
    WaterSurface t = pool(96, 96, 0.125f, 0.3f);
    s = t;
    for (int i = 0; i < 20; ++i) roll(0, 40, 0);   // spins on the spot
    float back = 0;
    int n = 0;
    for (const SprayDrop& d : s.drops()) { back += d.velocity.z; ++n; }
    CHECK(n > 5 && back / float(n) < -2, "a spinning wheel throws %d drops at %g m/s", n, double(back / float(std::max(n, 1))));
    CHECK(s.velocity(48, 46).z < 0, "a spinning wheel drives the water ahead");
}

static void determinism() {
    const uint64_t one = lookHash(1);
    CHECK(one == lookHash(2) && one == lookHash(4), "the number of threads changes the air");
    std::printf("air hash 0x%016" PRIx64 "\n", one);
    CHECK(scene(1, 1, true) == scene(3, 1, false), "the flow feels the air");
    CHECK(scene(2, 0.3f, true) == scene(1, 0.3f, false), "the flow feels the air at low quality");
    CHECK(one == 0xf8a21b2509f6c464ULL, "golden hash changed: 0x%016" PRIx64, one);
}

static void nonsense() {
    WaterSurface s = pool(16, 16, 0.25f, 0.5f);
    const size_t off = [] { WaterSurface t = pool(16, 16, 0.25f, 0.5f); t.params.air = false; t.step(kDt); return t.memoryBytes(); }();
    const float nan = std::numeric_limits<float>::quiet_NaN(), inf = std::numeric_limits<float>::infinity();
    s.addAir(0, 0, 1, 1);  // before the first step there is no field yet
    s.step(kDt);
    CHECK(s.memoryBytes() > off, "the fields take room only when they are on");
    s.addAir(double(nan), 0, 1, 1); s.addAir(0, 0, nan, 1); s.addAir(0, 0, 1, inf); s.addAir(1e30, 0, 1, 1); s.addAir(0, 0, -5, -5); s.addAir(0, 0, inf, 1);
    s.params.airShare = nan; s.params.bubbleSpeed = inf; s.params.bubbleLife = s.params.foamLife = s.params.dryingTime = 0; s.params.fineBubbles = -3;
    for (int i = 0; i < 30; ++i) { s.push(0, 0, 1, {5, 0, 5}); s.step(kDt); }
    CHECK(balanced(s) && std::isfinite(s.foam(8, 8)) && s.air(-1, 0) == 0 && s.foam(99, 0) == 0 && s.wetness(0, -7) == 0, "wrong numbers");
    s.clear();
    CHECK(balanced(s) && s.airBalance().there == 0, "clear");
    s.params.air = false; s.step(kDt);
    CHECK(s.airBalance().born == 0 && s.air(8, 8) == 0 && s.foam(8, 8) == 0, "off again");
    CHECK(length(s.addWheel({0, 0, 0}, {std::nanf(""), 0, 0}, 0.3f, 0.2f, 1, {}, kDt)) == 0 && length(s.addWheel({std::nanf(""), 0, 0}, {1, 0, 0}, 0.3f, 0.2f, 1, {}, kDt)) == 0 && length(s.addWheel({0, 0, 0}, {1, 0, 0}, 0.3f, 0.2f, 1, {}, std::nanf(""))) == 0, "a wheel of nonsense");
}

int main() {
    rise(); foamLife(); current(); calm(); bores(); impacts(); bowSpray(); hulls(); falls(); shore(); wheels(); determinism(); nonsense();
    return finish("water3d_air");
}
