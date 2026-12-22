// 3D water surface against formulas: Airy waves, Ritter and Stoker dam breaks, Archimedes, Chezy, exact mass.
#include <cinttypes>
#include <cmath>
#include <cstring>

#include "check.h"
#include "d3/core/jobs.h"
#include "d3/core/math.h"
#include "d3/physics/d3/water3d.h"
#include "d3/physics/d3/world.h"

using namespace d3;
using namespace d3::phys::dim3;

static const float kDt = 1 / 60.0f;
static const double kPi2 = 6.283185307179586;

static float maxFlow(const WaterSurface& s) {
    float m = 0;
    for (int j = 0; j < s.nz(); ++j) for (int i = 0; i < s.nx(); ++i) m = std::max(m, length(s.velocity(i, j)));
    return m;
}

// ---------------------------------------------------------------- the flow

static void stillWater() {
    // Hills, islands, two lakes at different levels, a grid far from the origin and high up.
    WaterDesc d; d.nx = d.nz = 96; d.cell = 0.5f; d.origin = {50000, 700, -30000};
    WaterSurface s(d);
    s.setGround([](double x, double z) { x -= 50000; z += 30000; return 700 + 3 * std::sin(x * 0.41) * std::cos(z * 0.33) - 0.1 * std::fabs(x) + (std::fabs(x) < 0.6 ? 9.0 : 0.0); });
    s.fillLake(50000 - 10, -30000, 700.7131);
    s.fillLake(50000 + 10, -30000, 698.317);
    std::vector<float> a, b;
    s.copyHeights(a);
    const int64_t v = s.volumeUnits();
    float fastest = 0;
    for (int i = 0; i < 300; ++i) { s.step(kDt); fastest = std::max(fastest, maxFlow(s)); }
    s.copyHeights(b);
    CHECK(a == b && fastest == 0, "still water moved: %g m/s", fastest);
    CHECK(v > 0 && v == s.volumeUnits(), "still water changed its volume");
    CHECK(s.stats().awakeTiles == 0, "still water keeps %d tiles awake", s.stats().awakeTiles);
}

static void waves() {
    // Standing waves in a closed channel: omega^2 = g k tanh(k h). Long ones: c = sqrt(g h).
    struct Case { float depth; int cells; float tolerance; };
    for (Case c : {Case{0.25f, 128, 0.005f}, {1, 128, 0.005f}, {0.25f, 16, 0.01f}, {1, 16, 0.03f}, {4, 64, 0.03f}, {4, 32, 0.05f}, {4, 16, 0.08f}, {16, 64, 0.07f}, {16, 16, 0.07f}, {50, 32, 0.08f}, {50, 8, 0.09f}}) {
        WaterDesc d; d.nx = 128; d.nz = 16; d.cell = 0.5f;
        WaterSurface s(d);
        s.setGround([&](double, double) { return -double(c.depth); });
        s.fill(0);
        s.params.damping = s.params.bedFriction = 0; s.params.calmFlow = 0;
        const double k = kPi2 / (c.cells * 0.5), amp = std::min(0.01 * c.cells * 0.5, 0.02 * double(c.depth));
        for (int j = 0; j < 16; ++j) for (int i = 0; i < 128; ++i) s.addWater((i - 63.5) * 0.5, (j - 7.5) * 0.5, float(amp * std::cos(k * (i + 0.5) * 0.5) * 0.25));
        auto mode = [&] { double q = 0; for (int i = 0; i < 128; ++i) q += double(s.depth(i, 5) - c.depth) * std::cos(k * (i + 0.5) * 0.5); return q / 64; };
        double prev = mode(), first = 0, last = 0;
        int zeros = 0;
        for (int i = 1; i < 12000 && zeros < 5; ++i) {
            s.step(kDt);
            const double v = mode();
            if ((v < 0) != (prev < 0)) { last = (i - std::fabs(v) / std::fabs(v - prev)) * double(kDt); if (!zeros++) first = last; }
            prev = v;
        }
        const double omega = kPi2 / 2 * (zeros - 1) / (last - first), want = std::sqrt(9.81 * k * std::tanh(k * double(c.depth)));
        CHECK(zeros == 5 && std::fabs(omega / want - 1) < double(c.tolerance), "wave of %d cells on %g m: omega %.4f, Airy %.4f (%+.1f%%)", c.cells, c.depth, omega, want, (omega / want - 1) * 100);
        CHECK(s.volumeUnits() == s.inflowUnits(), "waves: volume");
    }
}

static void damBreak() {
    // Ritter 1892, dry ground: h = (2 c0 - x/t)^2 / (9 g), front at 2 c0 t.
    WaterDesc d; d.nx = 512; d.nz = 16; d.cell = 0.1f;
    WaterSurface s(d);
    s.params.bedFriction = s.params.damping = 0;
    for (int j = 0; j < 16; ++j) for (int i = 0; i < 256; ++i) s.addWater((i - 255.5) * 0.1, (j - 7.5) * 0.1, 0.01f);
    for (int i = 0; i < 120; ++i) s.step(kDt);
    const double c0 = std::sqrt(9.81), t = 2;
    double err = 0, sum = 0, front = 0;
    for (int i = 0; i < 512; ++i) {
        const double x = (i - 255.5) * 0.1, h = double(s.depth(i, 8));
        const double w = x < -c0 * t ? 1 : (x > 2 * c0 * t ? 0 : (2 * c0 - x / t) * (2 * c0 - x / t) / (9 * 9.81));
        err += std::fabs(h - w); sum += w;
        if (h > 0.002) front = x;
    }
    CHECK(err / sum < 0.01, "Ritter: mean error %.2f%%", 100 * err / sum);
    const double tip = t * (2 * c0 - std::sqrt(9 * 9.81 * 0.002));  // where the formula has 2 mm
    CHECK(front > 0.85 * tip && front < 1.02 * tip, "Ritter: 2 mm front at %.2f m, formula %.2f m", front, tip);

    // Stoker 1957, wet ground: 1 m against 0.25 m. The plateau and the bore from the shock conditions.
    WaterSurface w(d);
    w.params.bedFriction = w.params.damping = 0; w.params.dispersion = false;
    for (int j = 0; j < 16; ++j) for (int i = 0; i < 512; ++i) w.addWater((i - 255.5) * 0.1, (j - 7.5) * 0.1, i < 256 ? 0.01f : 0.0025f);
    for (int i = 0; i < 240; ++i) w.step(kDt);
    double lo = 0.25, hi = 1;
    auto gap = [&](double h) { return 2 * (c0 - std::sqrt(9.81 * h)) - (h - 0.25) * std::sqrt(0.5 * 9.81 * (h + 0.25) / (h * 0.25)); };
    for (int i = 0; i < 60; ++i) { const double m = 0.5 * (lo + hi); (gap(m) > 0 ? lo : hi) = m; }
    const double u = 2 * (c0 - std::sqrt(9.81 * lo)), bore = lo * u / (lo - 0.25);
    int at = 511;
    while (at > 0 && w.depth(at, 8) < 0.5 * (lo + 0.25)) --at;
    CHECK(std::fabs((at - 255.0) * 0.1 / 4 / bore - 1) < 0.02, "Stoker: bore at %.2f m, formula %.2f m", (at - 255.0) * 0.1, 4 * bore);
    const int mid = 256 + int(0.6 * 4 * bore / 0.1);
    CHECK(std::fabs(double(w.depth(mid, 8)) / lo - 1) < 0.02 && std::fabs(double(w.velocity(mid, 8).x) / u - 1) < 0.02, "Stoker: plateau %.3f m, %.3f m/s, formula %.3f, %.3f", w.depth(mid, 8), w.velocity(mid, 8).x, lo, u);
}

static void riversAndVessels() {
    // A river down a slope of 2% with a rough bed: friction balances gravity, v = sqrt(g h S / cf); along the
    // grid and diagonally. The film starts too slow and is given 12 s (3 time constants).
    for (int diagonal = 0; diagonal < 2; ++diagonal) {
        WaterDesc d; d.nx = diagonal ? 128 : 256; d.nz = diagonal ? 128 : 16; d.cell = 0.5f;
        WaterSurface s(d);
        const double sx = diagonal ? 0.02 / std::sqrt(2.0) : 0.02, sz = diagonal ? sx : 0.0;
        s.setGround([&](double x, double z) { return -sx * x - sz * z; });
        for (int j = 0; j < d.nz; ++j) for (int i = 0; i < d.nx; ++i) s.addWater((i + 0.5 - d.nx / 2) * 0.5, (j + 0.5 - d.nz / 2) * 0.5, 0.2f * 0.25f);
        s.params.damping = 0; s.params.bedFriction = 0.02f;
        s.push(0, 0, 1000, {float(sx / 0.02), 0, float(sz / 0.02)});
        for (int i = 0; i < 720; ++i) s.step(kDt);
        const int i = d.nx / 2, j = d.nz / 2;
        const float h = s.depth(i, j), v = length(s.velocity(i, j)), want = std::sqrt(9.81f * h * 0.02f / 0.02f);
        CHECK(std::fabs(v / want - 1) < 0.04f, "river%s: %.3f m/s at %.3f m, Chezy %.3f", diagonal ? " diagonally" : "", v, h, want);
    }
    // Two basins joined by a channel: same level in the end, no unit of water lost.
    WaterDesc d; d.nx = 96; d.nz = 48; d.cell = 0.5f;
    WaterSurface s(d);
    s.setGround([](double x, double z) {
        const bool a = x > -20 && x < -4 && std::fabs(z) < 8, b = x > 6 && x < 14 && std::fabs(z) < 6, c = x >= -4 && x <= 6 && std::fabs(z) < 1;
        return a ? -3.0 : (b ? -2.0 : (c ? -1.5 : 2.0));
    });
    s.addSource({-12, 0, 0}, 2, 40);
    s.params.bedFriction = 0.02f; s.params.damping = 0.3f;  // the two basins swing with a period of 37 s: brake them
    for (int i = 0; i < 1200; ++i) s.step(kDt);
    s.setSourceRate(0, 0);
    const int64_t v = s.volumeUnits();
    CHECK(std::fabs(double(v) * s.unitVolume() - 40.0 * 20) < 0.02, "source gave %.3f m^3 of 800", double(v) * s.unitVolume());
    for (int i = 0; i < 7200; ++i) s.step(kDt);
    const double l = s.sample(-12, 0).surface, r = s.sample(10, 0).surface;
    CHECK(std::fabs(l - r) < 0.002 && s.volumeUnits() == v, "vessels: levels %.4f and %.4f", l, r);
    // level from the volume: 16x16x3 + 8x12x2 + 10x2x1.5 = 990 when full to y = 0; areas 256 + 96 + 20 (cells: channel 11 x 2)
    double full = 0, area = 0;
    for (int j = 0; j < 48; ++j) for (int i = 0; i < 96; ++i) if (s.ground(i, j) < 0) { full -= 0.25 * s.ground(i, j); area += 0.25; }
    CHECK(std::fabs(l - (800 - full) / area) < 0.002, "vessels: level %.4f, from the volume %.4f", l, (800 - full) / area);
    // A drain takes everything it can reach: in the end only what lies below the sill of the channel is left
    // in the other basin, 96 m^2 x 0.5 m, and films.
    s.addSource({-12, 0, 0}, 3, -200);
    s.params.damping = 0; s.params.bedFriction = 0.002f;
    for (int i = 0; i < 7200; ++i) s.step(kDt);
    double kept = 0;  // two minutes in, the channel still runs a little
    for (int j = 0; j < 48; ++j) for (int i = 60; i < 96; ++i) if (s.ground(i, j) == -2.0) kept += 0.25 * double(s.depth(i, j));
    CHECK(kept > 48 && kept < 62 && s.volume() < kept + 12 && s.volumeUnits() == s.inflowUnits(), "drain left %.1f m^3, %.1f behind the sill (48)", s.volume(), kept);
}

static void energyAndMass() {
    // Wild water over deep, uneven ground for a minute: no energy from nothing, no unit lost.
    WaterDesc d; d.nx = d.nz = 96; d.cell = 0.4f;
    WaterSurface s(d);
    s.setGround([](double x, double z) { return -9 + 7 * std::sin(x * 0.2) * std::sin(z * 0.17) + (x * x + z * z > 330 ? 12 : 0); });
    s.fill(0);
    s.params.damping = 0; s.params.bedFriction = 0;
    Rng r(3);
    for (int i = 0; i < 40; ++i) { const float x = r.range(-12, 12), z = r.range(-12, 12), v = r.range(0.5f, 4); s.addWater(double(x), double(z), v); }
    const int64_t v0 = s.volumeUnits();
    // energy against the level of the whole
    auto energy = [&] { return s.kineticEnergy() + s.potentialEnergy(0.0); };
    for (int i = 0; i < 60; ++i) s.step(kDt);
    const double e0 = energy();
    double most = 0;
    for (int i = 0; i < 3600; ++i) { s.step(kDt); if (i % 20 == 0) most = std::max(most, energy()); }
    CHECK(s.volumeUnits() == v0, "wild water: volume changed by %lld units", (long long)(s.volumeUnits() - v0));
    CHECK(most < 1.02 * e0, "wild water: energy rose from %.0f to %.0f J", e0, most);
}

// ---------------------------------------------------------------- floating

static void submergedVolumes() {
    Rng r(11);
    Vec3 cloud[24];
    for (Vec3& p : cloud) { const float x = r.range(-1, 1), y = r.range(-0.6f, 0.6f), z = r.range(-1.5f, 1.5f); p = {x, y, z}; }
    const auto hull = buildHull(cloud, 24);
    const Vec3 half{0.7f, 0.4f, 1.1f};
    double worst = 0, worstC = 0;
    for (int k = 0; k < 40; ++k) {
        const float a = r.range(-3, 3), b = r.range(-1, 1), c = r.range(-1, 1), e = r.range(-0.7f, 0.7f), tx = r.range(-0.3f, 0.3f), tz = r.range(-0.3f, 0.3f);
        const Transform at{{0.3f, -0.2f, 0.5f}, axisAngle({b, 1, c}, a)};
        const Vec3 n = normalize(Vec3{tx, 1, tz});
        const float d = dot(n, at.p) + e;
        const int kind = k % 4;
        BoxHullStorage st;
        const Submerged s = kind == 0 ? submergedHull(viewOf(*hull), at, n, d) : (kind == 1 ? submergedHull(viewOfBox(half, st), at, n, d) : (kind == 2 ? submergedCapsule(0.6f, 0.5f, at, n, d) : submergedSphere(at.p, 0.8f, n, d)));
        // brute force: midpoints of a fine lattice
        double v = 0, cx = 0, cy = 0, cz = 0;
        // (finer upwards: a level water plane would else miss or hit a whole layer at once)
        const int m = 96, my = 384;
        const float R = 2.0f, h = 2 * R / m, hy = 2 * R / my;
        for (int i = 0; i < m; ++i) for (int j = 0; j < my; ++j) for (int q = 0; q < m; ++q) {
            const Vec3 p{at.p.x - R + (i + 0.5f) * h, at.p.y - R + (j + 0.5f) * hy, at.p.z - R + (q + 0.5f) * h};
            if (dot(n, p) > d) continue;
            const Vec3 l = applyInv(at, p);
            bool in = true;
            if (kind == 0) { for (size_t f = 0; f < hull->normals.size(); ++f) in = in && dot(hull->normals[f], l) <= hull->offsets[f]; }
            else if (kind == 1) in = std::fabs(l.x) <= half.x && std::fabs(l.y) <= half.y && std::fabs(l.z) <= half.z;
            else if (kind == 2) { const float y = l.y - clampf(l.y, -0.6f, 0.6f); in = l.x * l.x + y * y + l.z * l.z <= 0.25f; }
            else in = dot(l, l) <= 0.64f;
            if (in) { v += 1; cx += p.x; cy += p.y; cz += p.z; }
        }
        const double cell = double(h) * h * hy;
        if (v < 32000) continue;
        worst = std::max(worst, std::fabs(double(s.volume) / (v * cell) - 1));
        worstC = std::max(worstC, double(length(s.center - Vec3{float(cx / v), float(cy / v), float(cz / v)})));
    }
    CHECK(worst < 0.012 && worstC < 0.006, "submerged volumes: off by %.2f%%, centre by %.4f m", worst * 100, worstC);
    BoxHullStorage st;
    const Submerged whole = submergedHull(viewOfBox(half, st), {}, {0, 1, 0}, 5), part = submergedHull(viewOfBox(half, st), {}, {0, 1, 0}, 0.1f);
    CHECK(std::fabs(whole.volume - 8 * 0.7f * 0.4f * 1.1f) < 1e-5f && std::fabs(part.volume - 4 * 0.7f * 1.1f * 0.5f) < 1e-5f && std::fabs(part.waterline - 4 * 0.7f * 1.1f) < 1e-5f, "box: %g %g, waterline %g", whole.volume, part.volume, part.waterline);
    const Submerged cap = submergedCapsule(0.6f, 0.5f, {}, {0, 1, 0}, 0);
    CHECK(std::fabs(cap.volume / (3.14159265f * 0.25f * (0.6f + 1.0f / 3)) - 1) < 1e-3f, "half a capsule: %g", cap.volume);
}

static WaterSurface pool(float depth, int cells = 64, float cell = 0.25f) {
    WaterDesc d; d.nx = d.nz = cells; d.cell = cell;
    WaterSurface s(d);
    s.setGround([=](double, double) { return -double(depth); });
    s.fill(0);
    return s;
}

static void archimedes() {
    // Everything floats as deep as its density says, and the level of the pool rises by V / A.
    // Extra damping: it does not move the rest position, only shortens the way there.
    WaterSurface s = pool(3);
    s.params.damping = 0.5f;
    World w;
    int b[5];
    float vol[5], area = 256;
    Vec3 cloud[8] = {{-1, -0.4f, -0.5f}, {1, -0.4f, -0.5f}, {-1, 0.4f, -0.8f}, {1, 0.4f, -0.8f}, {-1, -0.4f, 0.5f}, {1, -0.4f, 0.5f}, {-1, 0.4f, 0.8f}, {1, 0.4f, 0.8f}};
    const auto hull = buildHull(cloud, 8);
    BodyDef d;
    d.density = 300; d.position = {-4, 0.3, -4}; b[0] = w.addBox(d, {0.8f, 0.4f, 0.8f}); vol[0] = 8 * 0.8f * 0.4f * 0.8f;
    d.density = 700; d.position = {4, 0.3, -4}; b[1] = w.addBox(d, {0.8f, 0.3f, 0.8f}); vol[1] = 8 * 0.8f * 0.3f * 0.8f;
    d.density = 500; d.position = {-4, 0.3, 4}; b[2] = w.addSphere(d, 0.6f); vol[2] = 4.18879f * 0.216f;
    d.density = 400; d.position = {4, 0.3, 4}; b[3] = w.addHull(d, hull); vol[3] = hull->volume;
    d.density = 600; d.position = {0, 0.3, 0}; d.rotation = axisAngle({0, 0, 1}, 1.5707963f); b[4] = w.addCapsule(d, 0.8f, 0.3f); vol[4] = 3.14159265f * 0.09f * (1.6f + 0.4f);
    for (int i = 0; i < 1200; ++i) { s.step(kDt, &w); w.step(kDt); }
    float shoved = 0;
    const float want[5] = {0.3f, 0.7f, 0.5f, 0.4f, 0.6f};
    for (int k = 0; k < 5; ++k) {
        const auto f = s.bodyWater(b[k]);
        CHECK(std::fabs(f.volume / vol[k] - want[k]) < 0.01f, "body %d: %.4f of it under water, density says %.2f", k, f.volume / vol[k], want[k]);
        CHECK(length(w.linearVelocity(b[k])) < 0.05f, "body %d still moves with %.3f m/s", k, length(w.linearVelocity(b[k])));
        shoved += w.mass(b[k]) / 1000;
    }
    const double level = s.sample(-7, 0.2).surface;
    CHECK(std::fabs(level - double(shoved / area)) < 0.002, "pool rose by %.4f m, V/A = %.4f", level, shoved / area);
    CHECK(s.volumeUnits() == s.inflowUnits(), "pool with bodies: volume");
    // they sleep, and a wave wakes them
    int awake = 0;
    for (int i = 0; i < 1800; ++i) { s.step(kDt, &w); w.step(kDt); }
    for (int k = 0; k < 5; ++k) awake += w.isAwake(b[k]);
    CHECK(awake == 0, "%d of 5 floating bodies do not fall asleep", awake);
    s.addWater(-4, -2, 1.5f);
    for (int i = 0; i < 60; ++i) { s.step(kDt, &w); w.step(kDt); }
    CHECK(w.isAwake(b[0]), "a wave does not wake a floating box");
}

static void moored() {
    // A buoy held under water by a rope: tension = (rho V - m) g. A box on the bed presses with (m - rho V) g.
    WaterSurface s = pool(6);
    s.params.damping = 0.5f;
    World w; w.params.groundPlane = true; w.params.groundHeight = -6;
    BodyDef d; d.density = 200; d.position = {0, -2, 0};
    const int b = w.addSphere(d, 0.4f);
    JointDef rope; rope.type = JointType::Distance; rope.bodyA = b; rope.anchorA = {0, -2, 0}; rope.anchorB = {0, -5.9, 0};
    w.createJoint(rope);
    d.density = 1500; d.position = {4, -5.7, 0};
    const int c = w.addBox(d, {0.3f, 0.3f, 0.3f});
    for (int i = 0; i < 900; ++i) { s.step(kDt, &w); w.step(kDt); }
    const float V = 4.18879f * 0.064f, up = s.bodyWater(b).force.y, want = 1000 * 9.81f * V;
    CHECK(std::fabs(up / want - 1) < 0.01f && std::fabs(w.position(b).y + 2) < 0.02f, "moored buoy: the water lifts with %.0f N of %.0f, y %.3f", up, want, w.position(b).y);
    const float box = s.bodyWater(c).force.y, all = 1000 * 9.81f * 0.216f;
    CHECK(std::fabs(box / all - 1) < 0.02f && std::fabs(w.position(c).y + 5.7f) < 0.02f && !w.isAwake(c), "box on the bed: lifted with %.0f N of %.0f, y %.3f", box, all, w.position(c).y);
}

static void stability() {
    // An upright square block of relative density r floats upright if (width/height)^2 > 6 r (1 - r).
    // For r = 0.5 the limit is 1.225.
    for (float ratio : {1.40f, 1.05f}) {
        WaterSurface s = pool(3);
        World w;
        BodyDef d; d.density = 500; d.rotation = axisAngle({0.3f, 0, 1}, 0.06f);
        const float h = 0.5f;
        const int b = w.addBox(d, {h * ratio, h, h * 2.0f * ratio});
        for (int i = 0; i < 1500; ++i) { s.step(kDt, &w); w.step(kDt); }
        const float up = rotate(w.rotation(b), {0, 1, 0}).y;
        if (ratio > 1.2247f) CHECK(up > 0.999f, "wide block (%.2f) leans: cos %.3f", ratio, up);
        else CHECK(up < 0.97f, "narrow block (%.2f) stays upright: cos %.3f", ratio, up);
    }
}

static void dragAndMomentum() {
    // A sinking ball: v = sqrt(2 (m - rho V) g / (rho A Cd)), Cd from White's curve.
    {
        WaterSurface s = pool(60, 64, 0.5f);
        World w;
        BodyDef d; d.density = 2500; d.position = {0, -1, 0};
        const float r = 0.1f;
        const int b = w.addSphere(d, r);
        for (int i = 0; i < 400; ++i) { s.step(kDt, &w); w.step(kDt); }
        const float v = -w.linearVelocity(b).y, re = 2 * r * v * 1e6f, cd = 24 / re + 6 / (1 + std::sqrt(re)) + 0.4f;
        const float want = std::sqrt(2 * 1.5f * 4.18879f * r * r * r * 9.81f / (3.14159265f * r * r * cd));
        CHECK(std::fabs(v / want - 1) < 0.01f, "sinking ball: %.3f m/s, formula %.3f", v, want);
    }
    // A cube with its face ahead: Cd = 1.15 plus friction.
    {
        WaterSurface s = pool(60, 64, 0.5f);
        World w;
        BodyDef d; d.density = 2000; d.position = {0, -1, 0}; d.angularDamping = 5;
        const int b = w.addBox(d, {0.2f, 0.2f, 0.2f});
        for (int i = 0; i < 400; ++i) { s.step(kDt, &w); w.step(kDt); }
        const float v = -w.linearVelocity(b).y, want = std::sqrt(2 * 0.4f * 9.81f / 1.15f);
        CHECK(std::fabs(v / want - 1) < 0.03f, "sinking cube: %.3f m/s, formula %.3f", v, want);
    }
    // A log shoots through calm water: what it loses the water gets.
    {
        WaterSurface s = pool(1.5f, 96, 0.25f);
        s.params.damping = s.params.bedFriction = 0;
        World w; w.params.gravity = {0, -9.81f, 0};
        BodyDef d; d.density = 1000; d.position = {-4, -0.75, 0}; d.linearVelocity = {4, 0, 0};
        const int b = w.addBox(d, {0.4f, 0.3f, 0.3f});
        const float p0 = w.mass(b) * 4;
        for (int i = 0; i < 60; ++i) { s.step(kDt, &w); w.step(kDt); }
        const float pb = w.mass(b) * w.linearVelocity(b).x, pw = s.momentum().x;
        CHECK(pb < 0.75f * p0, "the log is not braked: %.0f of %.0f N s", pb, p0);
        CHECK(std::fabs((pb + pw) / p0 - 1) < 0.08f, "momentum: body %.0f + water %.0f of %.0f N s", pb, pw, p0);
    }
    // A stream carries a raft along.
    {
        WaterDesc d; d.nx = 256; d.nz = 32; d.cell = 0.25f;
        WaterSurface s(d);
        s.setGround([](double x, double) { return -0.01 * x; });
        for (int j = 0; j < 32; ++j) for (int i = 0; i < 256; ++i) s.addWater((i - 127.5) * 0.25, (j - 15.5) * 0.25, 0.5f * 0.0625f);
        s.push(0, 0, 1e4f, {2, 0, 0});
        World w;
        BodyDef bd; bd.density = 400; bd.position = {-8, 0.6, 0};
        const int b = w.addBox(bd, {0.4f, 0.1f, 0.4f});
        for (int i = 0; i < 360; ++i) { s.step(kDt, &w); w.step(kDt); }
        const float v = w.linearVelocity(b).x, u = s.sample(double(w.position(b).x), 1.5).velocity.x;
        CHECK(v > 1.5f && std::fabs(v - u) < 0.35f, "raft goes %.2f m/s, stream %.2f m/s", v, u);
    }
}

// ---------------------------------------------------------------- the splash

static void splash() {
    // The owner's scene: a cube falls into a lake. Cavity, ring, closing, jet.
    WaterSurface s = pool(6, 128, 0.2f);
    World w;
    BodyDef d; d.density = 2000; d.position = {0, 3.5, 0};
    const int b = w.addBox(d, {0.5f, 0.5f, 0.5f});
    const int64_t v0 = s.volumeUnits();
    float cavity = 0, rim = 0, ring = 0, jet = 0;
    int hit = -1, thrown = -1, ringAt = -1;
    bool exact = true;
    std::vector<float> z;
    for (int i = 0; i < 360; ++i) {
        s.step(kDt, &w);
        w.step(kDt);
        exact = exact && s.volumeUnits() == v0;
        s.copyHeights(z);
        if (hit < 0 && s.bodyWater(b).found) hit = i;
        const float middle = z[64 * 128 + 64];
        for (const SplashEvent& e : s.splashes()) if (e.thrown && thrown < 0) { thrown = i; }
        if (thrown < 0) {
            cavity = std::min(cavity, middle);
            for (float q : z) rim = std::max(rim, q);
            for (const SprayDrop& q : s.drops()) rim = std::max(rim, float(q.position.y));  // the crown counts too
        } else for (const SprayDrop& q : s.drops()) jet = std::max(jet, float(q.position.y));
        const float far = z[64 * 128 + 64 + 30];  // 6 m away
        if (far > ring) { ring = far; ringAt = i; }
    }
    CHECK(hit > 0 && cavity < -0.8f, "splash: the cavity is only %.2f m deep", -cavity);
    CHECK(rim > 0.3f && ring > 0.05f && ringAt > hit + 30, "splash: rim %.2f m, ring 6 m away %.2f m", rim, ring);
    CHECK(thrown > hit && jet > 1.3f * rim, "splash: jet %.2f m, first rim %.2f m", jet, rim);
    CHECK(exact, "splash: the water is not all there");
    CHECK(s.drops().empty(), "splash: %d drops never came down", int(s.drops().size()));
    // a stone smaller than a cell also makes one
    BodyDef e; e.density = 2600; e.position = {5, 6, 5};
    w.addSphere(e, 0.12f);
    bool small = false;
    for (int i = 0; i < 180; ++i) { s.step(kDt, &w); w.step(kDt); for (const SplashEvent& q : s.splashes()) small = small || (q.thrown && q.jetVolume > 0); }
    CHECK(small && s.volumeUnits() == v0, "a stone makes no jet");
    // drops taken away and brought back
    std::vector<SprayDrop> taken;
    s.takeDrops(taken);
    CHECK(s.volumeUnits() == s.inflowUnits(), "drops handed over: balance");
}

// ---------------------------------------------------------------- sea, boats

static void sea() {
    Ocean o = Ocean::wind(10, 0.5f, 24, 7);
    // Pierson-Moskowitz: Hs = 4 sqrt(alpha g^2 / (5 op^4)) = 0.0246 U^2 for op = 0.855 g / U
    CHECK(std::fabs(o.significantHeight() / 2.2f - 1) < 0.15f, "wind sea of 10 m/s: Hs = %.2f m", o.significantHeight());
    double m = 0, q = 0;
    for (int i = 0; i < 4000; ++i) { const double y = double(o.height(i * 3.7, i * -2.9, 1000 + i * 0.9)); m += y; q += y * y; }
    CHECK(std::fabs(4 * std::sqrt(q / 4000 - m * m / 1.6e7) / double(o.significantHeight()) - 1) < 0.08, "sampled Hs %.2f m", 4 * std::sqrt(q / 4000));
    // the waves of the ocean run through the simulated patch as if it were not there
    WaterDesc d; d.nx = d.nz = 128; d.cell = 0.5f; d.edge = WaterDesc::Sea; d.origin = {10000, 0, 5000};
    WaterSurface s(d);
    s.setGround([](double, double) { return -12.0; });
    s.ocean.depth = 12;
    s.ocean.add(0.15f, 16, 0.3f);
    for (int i = 0; i < 1500; ++i) s.step(kDt);
    double err = 0, ref = 0;
    for (int k = 0; k < 400; ++k) {
        const double x = 10000 - 12 + (k % 20) * 1.2, z = 5000 - 12 + (k / 20) * 1.2, a = s.sample(x, z).surface, b = double(s.ocean.height(x, z, s.time()));
        err += (a - b) * (a - b); ref += b * b;
    }
    CHECK(std::sqrt(err / ref) < 0.45, "sea: the patch differs from the ocean by %.0f%%", 100 * std::sqrt(err / ref));
    const WaterSample far = s.sample(22000, 5000);
    CHECK(far.wet && std::fabs(far.surface) < 0.2, "12 km away: %.2f", far.surface);
    // a buoy out there floats
    World w;
    BodyDef bd; bd.density = 400; bd.position = {20000, 0.5, 5000};
    const int b = w.addSphere(bd, 0.5f);
    for (int i = 0; i < 600; ++i) { s.step(kDt, &w); w.step(kDt); }
    CHECK(std::fabs(w.worldPosition(b).y - s.sample(w.worldPosition(b).x, w.worldPosition(b).z).surface) < 0.35, "buoy at sea: y = %.2f", w.worldPosition(b).y);
    // the grid follows the player; the balance holds
    s.moveTo(10040, 5020);
    CHECK(std::fabs(s.centre().x - 10040) <= 4 && s.volumeUnits() == s.inflowUnits(), "moved grid: centre %.1f, balance off by %lld", s.centre().x, (long long)(s.volumeUnits() - s.inflowUnits()));
    for (int i = 0; i < 120; ++i) s.step(kDt);
    float top = 0;
    std::vector<float> z;
    s.copyHeights(z);
    for (float y : z) top = std::max(top, std::fabs(y));
    CHECK(top < 0.4f && s.volumeUnits() == s.inflowUnits(), "moved grid: waves of %.2f m", top);
}

static void boat() {
    WaterSurface s = pool(4, 192, 0.5f);
    World w;
    Vec3 cloud[10] = {{-0.6f, -0.3f, -2}, {0.6f, -0.3f, -2}, {-0.9f, 0.4f, -2}, {0.9f, 0.4f, -2}, {-0.6f, -0.3f, 1}, {0.6f, -0.3f, 1}, {-0.9f, 0.4f, 1}, {0.9f, 0.4f, 1}, {0, 0.0f, 2.6f}, {0, 0.4f, 2.8f}};
    BodyDef d; d.density = 220; d.position = {0, 0.2, -30};
    const int b = w.addHull(d, buildHull(cloud, 10));
    BoatDef def; def.body = b; def.propeller = {0, -0.35f, -2.0f}; def.maxThrust = 4000;
    BoatState st;
    for (int i = 0; i < 120; ++i) { s.step(kDt, &w); w.step(kDt); }
    const float still = w.position(b).y;
    st.throttle = 1;
    for (int i = 0; i < 420; ++i) { driveBoat(def, st, w, s, kDt); s.step(kDt, &w); w.step(kDt); }
    const float v = length(w.linearVelocity(b));
    std::vector<float> z;
    s.copyHeights(z);
    float wake = 0;
    for (float y : z) wake = std::max(wake, y);
    CHECK(v > 3 && v < 20 && st.propellerInWater, "boat makes %.1f m/s", v);
    CHECK(rotate(w.rotation(b), {0, 1, 0}).y > 0.8f && std::fabs(w.position(b).y - still) < 0.8f, "boat: up %.2f, y %.2f", rotate(w.rotation(b), {0, 1, 0}).y, w.position(b).y);
    CHECK(wake > 0.05f, "boat leaves waves of %.3f m", wake);
    // turning: with the rudder to one side the bow follows
    const Vec3 before = rotate(w.rotation(b), {0, 0, 1});
    st.rudder = 1;
    for (int i = 0; i < 120; ++i) { driveBoat(def, st, w, s, kDt); s.step(kDt, &w); w.step(kDt); }
    const Vec3 after = rotate(w.rotation(b), {0, 0, 1});
    CHECK(std::fabs(cross(before, after).y) > 0.2f && rotate(w.rotation(b), {0, 1, 0}).y > 0.6f, "boat turns by sin %.2f", cross(before, after).y);
    CHECK(s.volumeUnits() == s.inflowUnits(), "boat: volume");
}

// ---------------------------------------------------------------- determinism, misuse

static uint64_t scene(int threads, float quality, bool snapshot = false) {
    Jobs jobs(threads);
    WaterDesc d; d.nx = 160; d.nz = 128; d.cell = 0.25f;
    WaterSurface s(d);
    s.setJobs(&jobs);
    s.params.quality = quality;
    s.setGround([](double x, double z) { return -3 + 0.02 * (x * x + z * z) * 0.35 + (x > 6 && x < 6.6 ? 2.2 : 0.0); });
    s.fillLake(0, 0, -0.5);
    World w; w.params.groundPlane = true; w.params.groundHeight = -3;
    w.setJobs(&jobs);
    Rng r(9);
    for (int i = 0; i < 14; ++i) {
        const float x = r.range(-4, 4), z = r.range(-4, 4), a = r.range(-3, 3), rho = r.range(200, 2500);
        BodyDef b; b.position = {double(x), 1.0 + 0.5 * i, double(z)}; b.rotation = axisAngle({z, 1, x}, a); b.density = rho;
        if (i % 3 == 0) w.addSphere(b, 0.3f); else if (i % 3 == 1) w.addBox(b, {0.4f, 0.2f, 0.3f}); else w.addCapsule(b, 0.3f, 0.2f);
    }
    s.addSource({-8, 0, 0}, 1, 2);
    for (int i = 0; i < 300; ++i) {
        s.step(kDt, &w);
        w.step(kDt);
        if (snapshot && i == 150) { WaterSurface copy(s); World wc(w); s.step(kDt, &w); s = copy; s.setJobs(&jobs); w = wc; w.setJobs(&jobs); }
    }
    return s.stateHash() ^ (w.stateHash() * 31);
}

static void determinism() {
    const uint64_t one = scene(1, 1);
    CHECK(one == scene(2, 1) && one == scene(4, 1), "the number of threads changes the water");
    CHECK(one == scene(1, 1, true), "a snapshot does not continue like the original");
    CHECK(scene(1, 0.3f) == scene(3, 0.3f) && scene(1, 0.1f) != one, "quality");
    std::printf("water hash 0x%016" PRIx64 "\n", one);
    CHECK(one == 0x5c5803d644b5eafbULL, "golden hash changed: 0x%016" PRIx64, one);
}

// The surface keeps the bed in metres beside the exact one. A bed that changes under running waves has to reach both:
// a copy that is told once more what one cell is, takes everything anew, and must go the same way.
static void bedUnderWaves() {
    WaterDesc d; d.nx = d.nz = 32; d.cell = 0.25f;
    WaterSurface s(d);
    s.setGround([](double x, double z) { return -1.5 + 0.02 * x + 0.03 * z; });
    s.fill(0);
    for (int i = 0; i < 240; ++i) { if (i % 30 == 0) s.push(std::sin(double(i)) * 3, std::cos(double(i)) * 3, 1.5f, {1, 0, 0.5f}); s.step(kDt); }
    s.setGround([](double x, double z) { return -1.0 + 0.05 * x - 0.03 * z; });
    WaterSurface t(s);
    t.setGround(5, 5, t.ground(5, 5));
    CHECK(s.stateHash() == t.stateHash(), "the same bed is another state");
    for (int i = 0; i < 60; ++i) { s.step(kDt); t.step(kDt); }
    CHECK(s.stateHash() == t.stateHash(), "water runs over the bed of before");
}

static void misuse() {
    const float nan = std::nanf("");
    WaterDesc d; d.nx = -5; d.nz = 0; d.cell = nan; d.maxDrops = -3;
    WaterSurface s(d);
    CHECK(s.nx() == 16 && s.nz() == 16 && s.cell() > 0, "bad sizes: %d x %d, %g", s.nx(), s.nz(), s.cell());
    s.step(nan); s.step(-1); s.step(0); s.step(1e9f);
    s.addWater(double(nan), 0, 1); s.addWater(0, 0, nan); s.addWater(1e30, 0, 1); s.addWater(0, 0, 1e30f); s.addWater(0, 0, -5);
    s.push(0, 0, nan, {1, 0, 0}); s.push(0, 0, 1, {nan, 0, 0}); s.pressure(0, 0, -1, 5); s.pressure(double(nan), 0, 1, nan);
    s.setGround(-1, 5, 0); s.setGround(3, 3, double(nan)); s.fill(double(nan)); s.fillLake(1e9, 0, 5); s.fillLake(0, 0, double(nan));
    s.moveTo(double(nan), 0); s.setSourceRate(99, 1); s.addSource({0, 0, 0}, nan, 1); s.addSource({double(nan), 0, 0}, 1, 1);
    SprayDrop q; q.units = 5; q.velocity = {nan, 0, 0}; s.addDrop(q); q.velocity = {}; q.position = {1e12, 0, 0}; s.addDrop(q);
    CHECK(!s.sample(double(nan), 0).wet && !s.bodyWater(-7).found && !s.bodyWater(12345).found, "answers about nothing");
    World w;
    BodyDef b; b.position = {0, 0.2, 0};
    const int body = w.addBox(b, {0.5f, 0.5f, 0.5f});
    s.fill(1);
    for (int i = 0; i < 30; ++i) { s.step(kDt, &w); w.step(kDt); }
    w.destroyBody(body);
    BoatDef def; def.body = body; BoatState st; st.throttle = nan;
    driveBoat(def, st, w, s, kDt);
    for (int i = 0; i < 30; ++i) { s.step(kDt, &w); w.step(kDt); }
    CHECK(s.volumeUnits() == s.inflowUnits() && std::isfinite(s.kineticEnergy()), "after nonsense the balance is off by %lld", (long long)(s.volumeUnits() - s.inflowUnits()));
    PropertyRegistry reg;
    s.registerProperties(reg, "water3d/");
    CHECK(reg.set("water3d/quality", 0.5) == PropResult::Ok && s.params.quality == 0.5f && reg.set("water3d/density", -1) == PropResult::OutOfRange && reg.list("water3d/").size() >= 18, "properties");
    s.clear();
    CHECK(s.volumeUnits() == 0 && s.inflowUnits() == 0, "clear leaves %lld", (long long)s.volumeUnits());
    // ground from a world
    World g;
    BodyDef st0; st0.type = BodyType::Static; st0.position = {0, -1, 0};
    g.addBox(st0, {1, 0.5f, 1});
    WaterDesc e; e.nx = e.nz = 16; e.cell = 0.5f;
    WaterSurface t(e);
    t.setGroundFrom(g, 10, -10, -4);
    CHECK(std::fabs(t.ground(8, 8) + 0.5) < 1e-3 && std::fabs(t.ground(0, 0) + 4) < 1e-3, "ground from the world: %g and %g", t.ground(8, 8), t.ground(0, 0));
}

int main(int argc, char** argv) {
    struct { const char* name; void (*run)(); } all[] = {{"still", stillWater}, {"waves", waves}, {"dam", damBreak}, {"rivers", riversAndVessels}, {"energy", energyAndMass}, {"volumes", submergedVolumes},
        {"archimedes", archimedes}, {"moored", moored}, {"stability", stability}, {"drag", dragAndMomentum}, {"splash", splash}, {"sea", sea}, {"boat", boat}, {"determinism", determinism}, {"bed", bedUnderWaves}, {"misuse", misuse}};
    for (auto& t : all) if (argc < 2 || std::strcmp(argv[1], t.name) == 0) t.run();
    return finish("water3d");
}
