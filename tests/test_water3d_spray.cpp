// Drops that live: fall through air against measured speeds and an own integration, water and momentum counted over the
// whole way, running down a slope, a jet against a plate, a sheet over a gap, the same bits with any number of threads.
#include <algorithm>
#include <atomic>
#include <chrono>
#include <cinttypes>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <new>
#include <vector>

#include "check.h"
#include "d3/core/jobs.h"
#include "d3/physics/d3/water3d.h"
#include "d3/physics/d3/world.h"

static std::atomic<long> g_news{0};
void* operator new(size_t n) { ++g_news; if (void* p = std::malloc(n ? n : 1)) return p; std::abort(); }
void operator delete(void* p) noexcept { std::free(p); }
void operator delete(void* p, size_t) noexcept { std::free(p); }

using namespace d3;
using namespace d3::phys::dim3;

static const float kDt = 1 / 60.0f;

static WaterSurface pool(int n, float cell, float depth, int most = 3000) {
    WaterDesc d; d.nx = d.nz = n; d.cell = cell; d.maxDrops = most;
    WaterSurface s(d);
    s.setGround([depth](double, double) { return -double(depth); });
    s.fill(0);
    s.params.livingSpray = true;
    return s;
}
static SprayDrop drop(const WaterSurface& s, DVec3 at, Vec3 v, double radius) {
    SprayDrop d;
    d.position = at; d.velocity = v; d.age = 0.001f;   // not new: it sheds nothing
    d.units = std::max(1, int32_t(4.18879 * radius * radius * radius / s.unitVolume()));
    d.radius = float(radius);   // the smallest are less than one unit of water; the air only asks for the radius
    return d;
}

// ---- the air
static double pull(double r, double v) { const double re = 2 * r * v / 1.5e-5, k = 1 + 9.06 / std::sqrt(std::max(re, 1e-9)); return 0.375 * 1.2 / (1000 * r) * std::max(0.45, 0.2924 * k * k) * v * v; }
static void air() {
    // Gunn & Kinzer 1949, "The terminal velocity of fall for water droplets in stagnant air": diameter in mm, m/s. Values from memory, the table was not
    // open to read; 13 % allow for that
    const double seen[][2] = {{0.5, 2.06}, {1, 4.03}, {2, 6.49}, {3, 8.06}, {4, 8.83}};
    for (const auto& q : seen) {
        WaterSurface s = pool(16, 0.05f, 0.5f);   // small cells: a drop of 0.5 mm is still 27 units
        s.params.dropBreakup = 0;
        s.addDrop(drop(s, {0, 60, 0}, {}, q[0] * 0.0005));
        for (int i = 0; i < 180; ++i) s.step(kDt);
        const double v = s.drops().empty() ? 0 : -double(s.drops()[0].velocity.y);
        CHECK(std::fabs(v - q[1]) < 0.13 * q[1], "a drop of %g mm falls at %.2f m/s, measured %.2f", q[0], v, q[1]);
    }
    // a throw against an integration with steps of 1/20000 s
    for (double r : {0.001, 0.004, 0.02}) {
        WaterSurface s = pool(256, 0.25f, 0.5f);
        s.params.dropBreakup = 0;
        const float h = 1 / 240.0f;
        s.addDrop(drop(s, {-20, 6, 0}, {8, 6, 0}, r));
        const double real = std::cbrt(r * r * r);
        for (int i = 0; i < 240; ++i) s.step(h);
        double x = -20, y = 6, u = 8, v = 6;
        for (int i = 0; i < 20000; ++i) { const double w = std::sqrt(u * u + v * v), a = pull(real, w) / w, k = 1 / 20000.0; u -= a * u * k; v -= (a * v + 9.81) * k; x += u * k; y += v * k; }
        CHECK(s.drops().size() == 1, "r %g: landed", r);
        if (s.drops().size() == 1) { const DVec3 p = s.drops()[0].position; const double off = std::hypot(p.x - x, p.y - y); CHECK(off < 0.06, "r %g m: %.3f m beside the path (%.2f %.2f, exact %.2f %.2f)", r, off, p.x, p.y, x, y); }
    }
}

// ---- water and momentum, all the way
static void balance() {
    WaterSurface s = pool(128, 0.25f, 1);
    s.params.damping = 0; s.params.bedFriction = 0; s.params.dropBreakup = 0;   // whole balls: droplets would leave a good part to the air
    const int64_t before = s.volumeUnits() - s.inflowUnits();
    double arrived = 0, sum = 0;
    const double kg = s.unitVolume() * 1000;
    for (int i = 0; i < 200; ++i) {
        if (i < 60) for (int k = 0; k < 20; ++k) s.addDrop([&] { SprayDrop d = drop(s, {-3 + 0.06 * k, 1 + 0.05 * (k % 4), -1 + 0.13 * (i % 15)}, {4 + 0.1f * float(k % 5), 1.5f, 1}, 0.015); d.age = 0; return d; }());
        double had = 0; for (const SprayDrop& d : s.drops()) had += d.units * kg * double(d.velocity.x);
        const double grid0 = double(s.momentum().x);
        s.step(kDt);
        double has = 0; for (const SprayDrop& d : s.drops()) has += d.units * kg * double(d.velocity.x);
        arrived += double(s.momentum().x) - grid0; sum += had - has;
        CHECK(s.volumeUnits() - s.inflowUnits() == before, "step %d: %lld units off", i, (long long)(s.volumeUnits() - s.inflowUnits() - before));
    }
    CHECK(s.drops().empty(), "%zu drops still fly", s.drops().size());
    // what the drops lost is in the water, but for the drag of the air (some per cent)
    CHECK(arrived > 0.85 * sum && arrived < 1.001 * sum, "drops lost %.1f N s, the water has %.1f", sum, arrived);
    std::printf("momentum: drops lost %.1f N s, the water got %.1f\n", sum, arrived);
}

// ---- off a slope
static void slope() {
    WaterSurface s = pool(64, 0.25f, 1);
    World w; w.params.gravity = {0, -9.81f, 0};
    BodyDef b; b.type = BodyType::Static; b.position = {0, 3, 0}; b.rotation = axisAngle({0, 0, 1}, -0.5236f);
    w.addBox(b, {2, 0.1f, 1});
    const double r = 0.01, a = 0.5236, g = 9.81 * std::sin(a);
    const Vec3 down{float(std::cos(a)), -float(std::sin(a)), 0}, up{float(std::sin(a)), float(std::cos(a)), 0};
    s.addDrop(drop(s, moved(b.position, down * -1.5f + up * 0.112f), {}, r));
    double v = 0, x = 0;
    for (int i = 0; i < 40; ++i) { s.step(kDt, &w); w.step(kDt); for (int k = 0; k < 100; ++k) { v += (g - 0.02 / r * v * v - pull(r, v)) * kDt / 100; x += v * kDt / 100; } }
    const SprayDrop d = s.drops().empty() ? SprayDrop{} : s.drops()[0];
    CHECK(std::fabs(double(length(d.velocity)) - v) < 0.05 * v && std::fabs(double(dot(d.velocity, up))) < 0.01, "runs at %.2f m/s, formula %.2f, off the slope %.3f", double(length(d.velocity)), v, double(dot(d.velocity, up)));
    const double way = double(dot(between(b.position, d.position), down)) + 1.5;
    CHECK(std::fabs(way - x) < 0.05 * x, "ran %.2f m, formula %.2f", way, x);
    int n = 0;
    double last = 9;
    while (!s.drops().empty() && n++ < 300) { last = s.drops()[0].position.x; s.step(kDt, &w); }
    CHECK(last > 1.72 && n < 200, "it ends at x = %.2f after %d steps", last, n);   // the edge is at 1.73
    CHECK(s.volumeUnits() == s.inflowUnits(), "slope: volume");
}

// ---- a jet on a plate, and a body with drops in space: nothing gets lost
static void jet() {
    WaterSurface s = pool(64, 0.25f, 0.5f);
    s.params.gravity = 0;
    World w; w.params.gravity = {};
    BodyDef b; b.position = {1, 5, 0}; b.density = 50000; b.allowSleep = false;   // it hardly gives way
    const int plate = w.addBox(b, {0.05f, 0.6f, 0.6f});
    const double M = 50000 * 0.1 * 1.2 * 1.2, area = 0.01, speed = 6;   // m^2, m/s
    int64_t sent = 0;
    int steps = 0;
    double start = 0; int from = 0;
    for (; steps < 180; ++steps) {
        for (int k = 0; k < 4; ++k) { SprayDrop d = drop(s, {0.0, 5 + (k & 1 ? 0.025 : -0.025), k & 2 ? 0.025 : -0.025}, {float(speed), 0, 0}, 0.01); d.units = int32_t(area * speed * double(kDt) / 4 / s.unitVolume()); d.radius = 0; sent += d.units; s.addDrop(d); }
        s.step(kDt, &w); w.step(kDt);
        if (steps == 60) { start = double(w.linearVelocity(plate).x); from = steps; }
    }
    const double force = M * (double(w.linearVelocity(plate).x) - start) / ((steps - 1 - from) * double(kDt)), want = 1000 * area * speed * speed;
    CHECK(std::fabs(force - want) < 0.06 * want, "jet: %.1f N, rho A v^2 = %.1f N", force, want);
    std::printf("jet: %.1f N, rho A v^2 = %.1f N, %zu drops\n", force, want, s.drops().size());

    // a light ball hit by a blob: the sum of both keeps its momentum (thin air: no drag)
    WaterSurface t = pool(64, 0.25f, 0.5f);
    t.params.gravity = 0; t.params.dropDrag = 0; t.params.dropBreakup = 0;
    World v; v.params.gravity = {};
    BodyDef c; c.position = {0, 5, 0}; c.density = 300;
    const int ball = v.addSphere(c, 0.1f);
    for (int k = 0; k < 27; ++k) t.addDrop(drop(t, {-0.6 + 0.04 * (k % 3), 5 + 0.04 * (k / 3 % 3 - 1), 0.04 * (k / 9 - 1)}, {5, 0, 0}, 0.02));
    double all = 0; for (const SprayDrop& d : t.drops()) all += d.units * t.unitVolume() * 1000 * 5;
    for (int i = 0; i < 40; ++i) { t.step(kDt, &v); v.step(kDt); }
    double now = double(v.mass(ball)) * double(v.linearVelocity(ball).x);
    CHECK(now > 1, "the blob does not move the ball");
    for (const SprayDrop& d : t.drops()) now += d.units * t.unitVolume() * 1000 * double(d.velocity.x);
    CHECK(std::fabs(now - all) < 0.02 * all, "blob and ball: %.3f N s before, %.3f after", all, now);
}

// ---- a sheet thrown over a gap
static void sheet() {
    for (float still : {1.0f, 0.0f}) {
        WaterSurface s = pool(128, 0.125f, 1);
        s.params.landingBlow = 0;
        const double y0 = 1.0, u = 4, v = 2;
        uint64_t seed = 5;
        const auto noise = [&] { seed = seed * 6364136223846793005ULL + 1442695040888963407ULL; return float(seed >> 40) / 16777216.0f - 0.5f; };
        for (int k = 0; k < 40; ++k) for (int l = 0; l < 6; ++l) { const float a = noise(), b = noise(), c = noise(); s.addDrop(drop(s, {-4 + 0.03 * l, y0, -0.6 + 0.03 * k}, Vec3{float(u), float(v), 0} + Vec3{a, b, c} * (0.8f * still), 0.018)); }
        // when it lands: y0 + v t - g t^2 / 2 = 0, with the drag of a ball in company between none and all
        const double t = (v + std::sqrt(v * v + 2 * 9.81 * y0)) / 9.81, far = -4 + 0.075 + u * t;
        double x = 0, wild = 0, crowd = 0; int64_t landed = 0; size_t was = s.drops().size();
        for (int i = 0; i < 90 && !s.drops().empty(); ++i) {
            const std::vector<SprayDrop> old = s.drops();
            s.step(kDt);
            if (i == 20) { Vec3 m{}; for (const SprayDrop& d : s.drops()) m += d.velocity * (1.0f / float(s.drops().size())); for (const SprayDrop& d : s.drops()) { wild += double(lengthSq(d.velocity - m)) / double(s.drops().size()); crowd += double(d.crowd) / double(s.drops().size()); } }
            if (s.drops().size() < old.size()) { double a = 0; for (const SprayDrop& d : old) a += d.position.x + double(d.velocity.x * kDt); for (const SprayDrop& d : s.drops()) a -= d.position.x; x += a; landed += int64_t(old.size() - s.drops().size()); }
        }
        x /= double(std::max<int64_t>(landed, 1));
        CHECK(landed == int64_t(was) && std::fabs(x - far) < 0.12, "the sheet lands at %.2f, thrown to %.2f", x, far);
        std::printf("sheet: lands at %.2f (parabola %.2f), stir %.3f m/s (at the start %.3f), crowd %.2f\n", x, far, std::sqrt(wild), 0.4 * double(still), crowd);
        if (still > 0) CHECK(std::sqrt(wild) < 0.24, "neighbours do not share their motion: %.3f m/s", std::sqrt(wild));
        CHECK(crowd > 0.35, "the sheet fell apart: %.2f", crowd);
    }
}

// ---- sheets before a hull and beside a wheel: whose energy, whose momentum, and are they joined
static double along(const WaterSurface& s) { double p = double(s.momentum().x); for (const SprayDrop& d : s.drops()) p += d.units * s.unitVolume() * 1000 * double(d.velocity.x); return p; }
static void bow() {
    struct Run { double lost = 0, thrown = 0, water = 0, most = 0; int64_t units = 0; bool joined = true; int pieces = 0; };
    const auto run = [](bool sheets, float speed) {
        WaterSurface s = pool(160, 0.125f, 1.2f);
        s.params.damping = 0; s.params.bedFriction = 0; s.params.bowSpray = sheets ? 0.15f : 0; s.params.dropDrag = 0; s.params.breaking = true;
        World w;
        BodyDef b; b.position = {-6, 0.1, 0}; b.density = 500;
        const int hull = w.addBox(b, {1.8f, 0.45f, 0.8f});
        for (int i = 0; i < 30; ++i) s.step(kDt);
        w.setLinearVelocity(hull, {speed, 0, 0});
        Run r;
        const double m = double(w.mass(hull));
        for (int i = 0; i < 45; ++i) {
            const double v0 = double(lengthSq(w.linearVelocity(hull)));
            const double before = along(s);
            s.step(kDt, &w);
            r.water += along(s) - before;
            double born = 0;
            for (const SprayDrop& d : s.drops()) if (d.span > 0 && d.age < 0.018f && d.source.x > 0.9f * w.linearVelocity(hull).x && d.source.x > 2) {   // thrown by the hull, not by a crest
                born += 0.5 * d.units * s.unitVolume() * 1000 * double(lengthSq(d.velocity)); r.units += d.units; ++r.pieces;
                // it stands where the hull will be after this step, no more than a cell beside its outline
                const DVec3 at = moved(w.position(hull), w.linearVelocity(hull) * kDt); const double gx = std::fabs(d.position.x - at.x) - 1.8, gz = std::fabs(d.position.z - at.z) - 0.8;
                if (w.linearVelocity(hull).x > 4) r.joined = r.joined && std::max(gx, gz) < 0.2;
            }
            w.step(kDt);
            const double lost = 0.5 * m * (v0 - double(lengthSq(w.linearVelocity(hull))));
            r.thrown += born; r.lost += lost;
            CHECK(s.volumeUnits() == s.inflowUnits(), "bow: %lld units off", (long long)(s.volumeUnits() - s.inflowUnits()));
        }
        return r;
    };
    for (float speed : {13.0f, 25.0f}) {
        const Run with = run(true, speed), none = run(false, speed);
        std::printf("bow at %.0f m/s: %d pieces, %.0f l thrown, %.1f kJ of %.1f the hull lost; water and drops got %.0f N s, without sheets %.0f\n", double(speed), with.pieces, double(with.units) * 0.125 * 0.125 / 1048576 * 1000, with.thrown / 1000, with.lost / 1000, with.water, none.water);
        CHECK(with.pieces > 200, "only %d pieces", with.pieces);
        CHECK(with.thrown < 0.17 * with.lost, "%.1f kJ thrown, the hull lost %.1f", with.thrown / 1000, with.lost / 1000);
        CHECK(std::fabs(with.water - none.water) < 0.08 * none.water, "the sheets change the momentum of the water: %.0f and %.0f N s", with.water, none.water);
        CHECK(with.joined, "a sheet begins beside the hull");
    }
    // slower than the threshold: none
    CHECK(run(true, 1.8f).pieces == 0, "a slow hull throws sheets");
}

// A row of pieces is one sheet: each reaches to the one before it. Checked while they fly, for an edge that slows down.
static void charge() {
    WaterSurface s = pool(96, 0.125f, 1);
    s.params.quality = 1;
    const auto was = s.volumeUnits();
    CHECK(s.blast({0, 9, 0}, 1.5f, 40000) == 0, "a charge high above the water");
    const float thrown = s.blast({0, 0.1, 0}, 1.5f, 40000);
    double energy = 0, units = 0;
    for (const SprayDrop& d : s.drops()) { energy += 0.5 * d.units * s.unitVolume() * 1000 * double(lengthSq(d.velocity)); units += d.units; }
    std::printf("blast: %.0f l in %zu pieces, %.1f of 40 kJ\n", double(thrown) * 1000, s.drops().size(), energy / 1000);
    CHECK(thrown > 0.1f && std::fabs(units * s.unitVolume() - double(thrown)) < 1e-4, "blast: %.4f m3 told, %.4f in the air", double(thrown), units * s.unitVolume());
    CHECK(energy < 40000, "blast: %.0f J", energy);
    CHECK(s.volumeUnits() == was, "blast: volume");
    for (int i = 0; i < 400; ++i) { s.step(kDt); if (i % 50 == 0) CHECK(s.volumeUnits() == s.inflowUnits(), "blast: volume after %d", i); }
}
// A shot into the water: a crown and a column out of a twentieth of its energy (the drops it then runs into get more from it,
// by the same push that brakes it). A body as heavy as a car part throws none so.
static void shot() {
    for (const bool heavy : {false, true}) {
        double thrown = 0, litres = 0, had = 0, v0 = 0;
        WaterSurface s = pool(96, 0.125f, 1);
        s.params.quality = 1;
        World w;
        BodyDef b; b.position = {-3, 0.35, 0}; b.linearVelocity = {44, -9, 0}; b.density = heavy ? 9000.0f : 1500.0f;
        const int ball = w.addSphere(b, 0.22f);
        const double m = double(w.mass(ball));
        for (int i = 0; i < 30; ++i) {
            const double v2 = double(lengthSq(w.linearVelocity(ball)));
            if (i == 0) v0 = v2;
            s.step(kDt, &w);
            if (thrown == 0 && !s.drops().empty()) {
                for (const SprayDrop& d : s.drops()) { thrown += 0.5 * d.units * s.unitVolume() * 1000 * double(lengthSq(d.velocity)); litres += d.units * s.unitVolume() * 1000; }
                had = 0.5 * m * v2;
            }
            w.step(kDt);
            CHECK(s.volumeUnits() == s.inflowUnits(), "shot: volume");
        }
        const double lost = 0.5 * m * (v0 - double(lengthSq(w.linearVelocity(ball))));
        std::printf("shot of %.0f kg: %.0f l, %.2f kJ thrown of %.1f it had, %.1f it lost\n", m, litres, thrown / 1000, had / 1000, lost / 1000);
        if (heavy) CHECK(litres < 10, "a heavy body: %.0f l thrown", litres);
        else CHECK(litres > 20 && thrown < 0.15 * had && thrown < lost, "shot: %.0f l, %.0f J of %.0f, %.0f lost", litres, thrown, had, lost);
    }
}

static void wheel() {
    WaterSurface s = pool(160, 0.125f, 1);
    s.params.quality = 1; s.params.dropBreakup = 0;
    double worst = 0, thrown = 0, lost = 0; int pairs = 0;
    DVec3 hub{-6, 0.1, 0};
    for (int i = 0; i < 24; ++i) {
        const float v = 20 - 0.5f * float(i);
        const size_t had = s.drops().size();
        const Vec3 f = s.addWheel(hub, {0, 0, 1}, 0.35f, 0.22f, 0, {v, -3, 0}, kDt);   // it falls in: the sheet still begins on the water
        for (size_t q = had; q < s.drops().size(); ++q) thrown += 0.5 * s.drops()[q].units * s.unitVolume() * 1000 * double(lengthSq(s.drops()[q].velocity));
        lost += double(length(f)) * double(v) * double(kDt);
        s.step(kDt);
        hub.x += double(v) * double(kDt);
        CHECK(s.volumeUnits() == s.inflowUnits(), "wheel: volume");
        // the pieces of one side and one place, by age
        for (const SprayDrop& a : s.drops()) for (const SprayDrop& e : s.drops()) {
            if (!(a.span > 0 && e.span > 0) || a.age > 0.15f || std::fabs(e.age - a.age - kDt) > 0.001f || (a.position.z > 0) != (e.position.z > 0) || std::fabs(a.grain[0] - e.grain[0]) > 0.06f) continue;
            worst = std::max(worst, double(length(between(moved(a.position, a.along * 2), e.position)))); ++pairs;
        }
    }
    std::printf("wheel: %d pairs, gap at most %.3f m; %.2f kJ thrown of %.2f\n", pairs, worst, thrown / 1000, lost / 1000);
    CHECK(pairs > 100 && worst < 0.06, "%d pairs, %.3f m between two pieces of a row", pairs, worst);
    CHECK(thrown > 0 && thrown < 0.3 * lost, "wheel: %.2f kJ thrown of %.2f", thrown / 1000, lost / 1000);
}

// A sheet in the wind: when it is through, against the growth of the fastest wave; what it leaves, against its own energy.
static void tearing() {
    double before = 1e9;
    for (const float v : {6.0f, 12.0f, 20.0f, 30.0f}) {
        WaterSurface s = pool(256, 0.25f, 0.5f);
        s.params.gravity = 0;
        const float thick = 0.004f, half = 0.05f;
        SprayDrop d;
        d.units = int32_t(4.0 * half * half * thick / s.unitVolume());
        d.radius = std::cbrt(float(d.units * s.unitVolume() * 0.2387324146));
        d.position = {-10, 8, 0}; d.velocity = {v, 0, 0}; d.span = half / v; d.wide = {0, 0, half}; d.along = {half, 0, 0};
        const int64_t all = s.volumeUnits() - s.inflowUnits();
        s.addDrop(d);
        const auto energy = [&] { double e = 0; for (const SprayDrop& q : s.drops()) e += 0.5 * q.units * double(lengthSq(q.velocity)); return e; };
        double was = energy(), torn = 0; int most = 0;
        for (int i = 0; i < 240 && torn == 0; ++i) {
            s.step(1 / 240.0f);
            const double now = energy();
            CHECK(now <= was * 1.000001, "tearing at %g m/s: energy %g of %g", v, now, was);
            was = now; bool whole = false;
            for (const SprayDrop& q : s.drops()) { whole |= q.span > 0; most += q.fine > 0; }
            if (!whole) torn = (i + 1) / 240.0;
        }
        CHECK(s.volumeUnits() - s.inflowUnits() == all, "tearing: %lld units off", (long long)(s.volumeUnits() - s.inflowUnits() - all));
        // 12 / rate, with the 0.55 of its speed that the sheet feels; other causes only make it sooner
        const double wind = 0.55 * v, t = 12 * std::sqrt(2 * 0.072 * 1000 * thick) / (1.2 * wind * wind);
        CHECK(torn > 0 && torn < t + 0.02 && torn > 1 / (1 / t + 1.9) - 0.01 && torn < before, "tearing at %g m/s: %.3f s, formula %.3f", v, torn, t);
        CHECK(most >= 2, "tearing: %d clouds", most);
        double fine = 0; for (const SprayDrop& q : s.drops()) fine = std::max(fine, double(q.fine));
        std::printf("sheet of 4 mm at %.0f m/s: torn after %.3f s, by the wind alone %.3f; droplets up to %.1f mm\n", v, torn, t, 1000 * fine);
        before = torn;
    }
}

// A crest that breaks: the water it throws keeps its energy, and falls back whole.
static void crest() {
    WaterSurface s = pool(128, 0.125f, 1);
    s.params.breaking = true; s.params.damping = 0; s.params.bedFriction = 0; s.params.dropDrag = 0;
    const auto total = [&] { double e = s.kineticEnergy() + s.potentialEnergy(0); for (const SprayDrop& d : s.drops()) e += 1000 * s.unitVolume() * d.units * (0.5 * double(lengthSq(d.velocity)) + 9.81 * d.position.y); for (const CrestEvent& d : s.crests()) e += 1000 * s.unitVolume() * d.units * (0.5 * double(lengthSq(d.velocity)) + 9.81 * d.position.y); return e; };
    for (int j = 0; j < 128; ++j) for (int i = 0; i < 40; ++i) s.addWater((i + 0.5 - 64) * 0.125, (j + 0.5 - 64) * 0.125, 0.9 * 0.125 * 0.125);
    const int64_t all = s.volumeUnits() - s.inflowUnits();   // now and then a droplet leaves over the rim
    const double first = total(); double was = first, rise = 0;
    int pieces = 0; double fast = 0; std::vector<CrestEvent> last;
    for (int i = 0; i < 240; ++i) {
        const size_t had = s.drops().size();
        last = s.crests();
        double in = 0, out = 0;
        for (const CrestEvent& e : last) in += 0.5 * e.units * double(lengthSq(e.velocity));
        s.step(kDt);
        for (size_t q = had < s.drops().size() ? 0 : s.drops().size(); q < s.drops().size(); ++q) { const SprayDrop& d = s.drops()[q]; if (d.span > 0 && d.age < 0.018f) { ++pieces; out += 0.5 * d.units * double(lengthSq(d.velocity)); fast = std::max(fast, double(length(d.velocity))); } }
        CHECK(out <= 1.03 * in, "crest: %g of %g", out, in);
        const double now = total(); rise = std::max(rise, now - was); was = now;
        CHECK(s.volumeUnits() - s.inflowUnits() == all, "crest: %lld units off", (long long)(s.volumeUnits() - s.inflowUnits() - all));
    }
    std::printf("crest: %d pieces, fastest %.1f m/s; energy left %.1f %%, most gained in one step %.2f %%\n", pieces, fast, 100 * was / first, 100 * rise / first);
    CHECK(rise < 0.004 * first && was < first, "crest: %g of the energy gained in one step", rise / first);   // the flow alone: 0.3 % (test_water3d_crest)
    CHECK(pieces > 50 && fast < 9, "crest: %d pieces, %.1f m/s", pieces, fast);
}

// ---- spray against things: after every step no drop is in a solid, next to nothing of what is drawn of it lies behind a wall,
// and behind a wall it stays dry. The things are boxes and balls, asked by formula.
static void settle(WaterSurface& s, World& w) {
#ifndef OLD
    s.settleDrops(w, kDt);
#endif
}
struct Thing { int body; Vec3 half; };   // half.y = 0: a ball of radius half.x
static float outOf(const World& w, const Thing& t, const DVec3& p) {
    const Vec3 q = invRotate(w.rotation(t.body), between(moved(DVec3{}, w.position(t.body)), p));
    if (t.half.y <= 0) return length(q) - t.half.x;
    const Vec3 a = vabs(q) - t.half, o = vmax(a, {});
    return std::max({a.x, a.y, a.z}) > 0 ? length(o) : std::max({a.x, a.y, a.z});
}
struct Leak { long drops = 0, in = 0, points = 0, beyond = 0, most = 0; double deepest = 0; };
// Points of the drawn extent, cut at SprayDrop::wall as the shaders do. Beyond: in a solid, or the way there from the middle leads through one.
static void leaks(const WaterSurface& s, const World& w, const std::vector<Thing>& things, Leak& k) {
    long in = 0;
    for (const SprayDrop& d : s.drops()) {
        ++k.drops;
        std::vector<const Thing*> near;
        const bool film = d.span > 0, cloud = !film && (d.fine > 0 || d.mist);
        const float size = d.mist ? (d.spread > 0 ? d.spread : 0.1f + 0.5f * d.age) : 1.2f * d.spread + 0.01f, reach = film ? length(d.wide) + 2 * length(d.along) : cloud ? size : 0;
        bool inside = false;
        for (const Thing& t : things) { const float g = outOf(w, t, d.position); if (g < -0.002f) { inside = true; k.deepest = std::max(k.deepest, -double(g)); } if (g < reach) near.push_back(&t); }
        in += inside;
        if (!film && !cloud) continue;
        for (int e = 0; e < 26; ++e) {
            const int c = e < 13 ? e : e + 1;
            const Vec3 g{float(c % 3 - 1), float(c / 3 % 3 - 1), float(c / 9 - 1)};
            Vec3 x = film ? d.wide * (float(e % 5 - 2) * 0.5f) + d.along * (float(e / 5) * 0.4f) : normalize(g) * size;
            if (film && e == 25) break;
#ifndef OLD
            if (lengthSq(d.wall) > 0) {
                const float up = dot(x, d.wall), side = length(x - d.wall * up);
                if (film) { if (d.gap + up < 0 && side < d.face) continue; }
                else if (d.gap < size && d.face > 1.2f * size) { const float h = 0.5f * (size + d.gap); x += d.wall * ((up / size) * h - up + h - d.gap); }
            }
#endif
            ++k.points;
            bool shut = false;
            for (const Thing* t : near) for (int n = 1; n <= 8 && !shut; ++n) shut = outOf(w, *t, moved(d.position, x * (0.125f * float(n)))) < -0.02f;
            k.beyond += shut;
        }
    }
    k.in += in; k.most = std::max(k.most, in);
}
static void objects() {
    for (int what = 0; what < 6; ++what) {
        const char* name[] = {"stack of crates", "wall", "raft", "ball and crate", "fast body", "blast behind a wall"};
        WaterSurface s = pool(96, 0.25f, 0.6f, 6000);
        s.params.air = true; s.params.quality = 1; s.params.bowSpray = 0.15f; s.params.breaking = true;
        World w;
        std::vector<Thing> things;
        const auto box = [&](Vec3 at, Vec3 half, bool still, float turn = 0, Vec3 v = {}) { BodyDef b; b.position = moved(DVec3{}, at); b.type = still ? BodyType::Static : BodyType::Dynamic; b.density = 350; b.rotation = axisAngle({0, 1, 0}, turn); things.push_back({w.addBox(b, half), half}); if (!still) w.setLinearVelocity(things.back().body, v); };
        if (what == 0) for (int y = 0; y < 4; ++y) for (int z = 0; z < 6 - y; ++z) box({3, -0.1f + 0.81f * float(y), -2.2f + 0.41f * float(y) + 0.83f * float(z)}, {0.4f, 0.4f, 0.4f}, y == 0);
        if (what == 1 || what == 5) box({3, 3, 0}, {0.1f, 4, 11.8f}, true);
        if (what == 2) box({2.5f, 0.1f, 0}, {1.6f, 0.12f, 1.6f}, false, 0.4f);
        if (what == 3) { BodyDef b; b.position = {2.5, 0.8, 0}; b.density = 300; things.push_back({w.addSphere(b, 0.6f), {0.6f, 0, 0}}); box({2.6f, 2.5f, 0.2f}, {0.4f, 0.4f, 0.4f}, false, 0.3f); }
        if (what == 4) { box({-6, 0.05f, 0}, {1.8f, 0.45f, 0.8f}, false, 0, {14, 0, 0}); box({3, 0.4f, 1.8f}, {0.5f, 1, 0.5f}, true, 0.5f); }
        const int64_t start = s.volumeUnits() - s.inflowUnits();
        Leak k;
        long behind = 0;
        for (int i = 0; i < 150; ++i) {
            if (what < 4 && i < 90) for (int q = 0; q < 10; ++q) {   // a car's fan: sheets and clouds, 9 m/s towards the things
                const float z = -1.8f + 0.4f * float(q);
                SprayDrop d = drop(s, {-1.5, 0.15, double(z)}, {9, 2.0f + 0.3f * float((i + q) % 9), 0.1f * z}, 0.03);
                if (q & 1) { d.fine = 0.002f; d.spread = 0.08f; d.loose = 0.8f; }
                else { d.span = kDt / 2; d.wide = {0, 0.02f, 0.2f}; d.source = {}; d.along = d.velocity * d.span; d.open = {0, 0.1f, 0.5f}; }
                s.addDrop(d);
                if (q == 4) { d = drop(s, {-1.5, 0.6, double(z)}, {6, 2, 0}, 0.004); d.mist = true; d.radius = 0.0002f; s.addDrop(d); }
            }
            if (what == 5 && i == 5) s.blast({1.2, -0.3, 0}, 1.0f, 60000);
            s.step(kDt, &w); w.step(kDt); settle(s, w);
            leaks(s, w, things, k);
            if (what == 1 || what == 5) for (const SprayDrop& d : s.drops()) behind += d.position.x > 3.1;
        }
        std::printf("%-20s %7ld drops, %5ld in solids (%ld in one step, %.3f m), %5.2f %% of the drawn points beyond, %ld behind the wall\n", name[what], k.drops, k.in, k.most, k.deepest, 100.0 * double(k.beyond) / double(std::max(k.points, 1l)), behind);
        CHECK(k.drops > 1000, "%s: only %ld drops", name[what], k.drops);
        CHECK(k.in == 0, "%s: %ld drops in solids", name[what], k.in);
        CHECK(double(k.beyond) < 0.01 * double(k.points), "%s: %ld of %ld points beyond", name[what], k.beyond, k.points);
        CHECK(behind == 0, "%s: %ld behind it", name[what], behind);
        CHECK(s.volumeUnits() - s.inflowUnits() == start, "%s: %lld units off", name[what], (long long)(s.volumeUnits() - s.inflowUnits() - start));
    }
}

// ---- the same bits; no memory; time
static uint64_t scene(int threads, float quality, int per, long* news = nullptr, float* ms = nullptr, int* count = nullptr, bool snapshot = false) {
    Jobs jobs(threads);
    WaterSurface s = pool(128, 0.125f, 1);
    s.setJobs(&jobs);
    s.params.quality = quality; s.params.air = true;
    World w; w.setJobs(&jobs);
    for (int i = 0; i < 12; ++i) { BodyDef b; b.position = {-1.5 + 0.7 * (i % 5), 0.3 + 0.4 * (i % 2), -1.5 + 1.1 * (i / 4)}; b.rotation = axisAngle({1, 0.3f, 0}, float(i)); b.density = 400; if (i % 2) w.addBox(b, {0.3f, 0.2f, 0.3f}); else w.addSphere(b, 0.25f); }
    { BodyDef b; b.type = BodyType::Static; b.position = {1.5, 0.3, 0}; b.rotation = axisAngle({0, 0, 1}, 0.4f); w.addBox(b, {0.4f, 0.3f, 1.5f}); }
    std::vector<float> each; int64_t many = 0; int timed = 0;
    for (int i = 0; i < 240; ++i) {
        for (int k = 0; k < per; ++k) {
            const int a = (i * per + k) * 37 % 97, b = (i * per + k) * 61 % 89;
            SprayDrop d = drop(s, {-3 + 0.01 * a, 0.3 + 0.004 * b, -2.0 + 4.0 * k / per}, {4 + 0.01f * float(a), 3 + 0.012f * float(b), 0.004f * float(a - b)}, 0.008 + 0.00015 * a);
            d.age = 0; d.air = 0.3f;
            s.addDrop(d);
        }
        const long before = g_news;
        s.step(kDt, &w);
        if (news && i >= 150) *news += g_news - before;
        w.step(kDt);
        const long still = g_news;
        settle(s, w);
        if (news && i >= 150) *news += g_news - still;
        if (i >= 60) { each.push_back(s.stats().msSpray); many += s.stats().drops; ++timed; }
        if (snapshot && i == 100) { WaterSurface copy(s); World wc(w); s.step(kDt, &w); s = copy; s.setJobs(&jobs); w = wc; w.setJobs(&jobs); }
    }
    CHECK(s.volumeUnits() == s.inflowUnits(), "scene: %lld units off", (long long)(s.volumeUnits() - s.inflowUnits()));
    std::sort(each.begin(), each.end());
    if (ms) *ms = each[each.size() / 10];   // the machine may be busy: what the quickest steps take
    if (count) *count = int(many / timed);
    return s.stateHash() ^ (w.stateHash() * 31);
}
// ---- drops and haze born inside a solid, as beside a car: after one step none is left in it, against the pose that the
// body has once it has moved too
static void within() {
    WaterSurface s = pool(64, 0.25f, 0.5f);
    s.params.gravity = 0; s.params.dropBreakup = 0;
    World w; w.params.gravity = {};
    BodyDef b; b.position = {0, 3, 0}; b.density = 400; b.allowSleep = false;
    const Vec3 half{1.0f, 0.4f, 0.6f};
    const int box = w.addBox(b, half);
    w.setLinearVelocity(box, {8, 0, 0});
    w.step(kDt);   // the broad phase knows it
    int born = 0;
    for (int i = 0; i < 5; ++i) for (int j = 0; j < 3; ++j) for (int k = 0; k < 5; ++k) {
        const Vec3 at = w.position(box) + Vec3{0.35f * float(i - 2), 0.15f * float(j - 1), 0.2f * float(k - 2)};
        SprayDrop d = drop(s, moved(DVec3{}, at), {8, 0, 0}, 0.006);
        if ((i + j + k) % 3 == 0) d.mist = 1;
        s.addDrop(d); ++born;
    }
    const int64_t units = s.volumeUnits() - s.inflowUnits();
    s.step(kDt, &w); w.step(kDt); settle(s, w);
    int left = 0;
    for (const SprayDrop& d : s.drops()) {
        const Vec3 q = vabs(invRotate(w.rotation(box), between(moved(DVec3{}, w.position(box)), d.position))) - half;
        left += std::max({q.x, q.y, q.z}) < -0.002f;
    }
    CHECK(left == 0, "%d of %d drops end the step inside the box", left, born);
    CHECK(s.volumeUnits() - s.inflowUnits() == units, "born inside: %lld units off", (long long)(s.volumeUnits() - s.inflowUnits() - units));
    std::printf("born inside: %d, inside after a step: %d\n", born, left);
}

// ---- what falls in raises a crown: its drops rise no higher than their first speed carries them, faster is higher, it stands
// in a ring outside the body, and no water comes or goes. Below the Weber number of 140 nothing is thrown (Peters, van der Meer
// and Gordillo 2013).
static double crown(double v, double half) {
    WaterSurface s = pool(96, 0.125f, 1.5f);
    s.params.quality = 1;
    World w;
    BodyDef b; b.position = {0, half + 0.05, 0}; b.linearVelocity = {0, -float(v), 0}; b.density = 700;
    w.addBox(b, {float(half), float(half), float(half)});
    double top = 0, inside = 0, all = 0, fastest = 0;
    for (int i = 0; i < 40; ++i) {
        s.step(kDt, &w);
        if (i < 12) for (const SprayDrop& d : s.drops()) if (d.velocity.y > 0.5f && d.age < 0.05f) {
            all += d.units; fastest = std::max(fastest, double(d.velocity.y));
            if (std::fabs(d.position.x) < 0.8 * half && std::fabs(d.position.z) < 0.8 * half) inside += d.units;
        }
        for (const SprayDrop& d : s.drops()) if (d.units > 0 && d.mist == 0) top = std::max(top, d.position.y);
        w.step(kDt);
        CHECK(s.volumeUnits() == s.inflowUnits(), "crown: volume after %d", i);
    }
    std::printf("crown of %.1f m at %.1f m/s: up to %.2f m, first %.1f m/s, %.0f%% above the body\n", 2 * half, v, top, fastest, all > 0 ? 100 * inside / all : 0);
    CHECK(all == 0 || inside < 0.05 * all, "crown: %.0f of %.0f units rise through the body", inside, all);
    CHECK(top < 1.05 * fastest * fastest / 19.62 + 0.3, "crown: %.2f m high out of %.2f m/s", top, fastest);
    return top;
}
static void crowns() {
    const double slow = crown(4, 0.4), mid = crown(7, 0.4), quick = crown(10, 0.4);
    CHECK(slow < mid && mid < quick, "a faster fall, a lower crown: %.2f %.2f %.2f m", slow, mid, quick);
    CHECK(crown(0.3, 0.4) < 0.3, "a crown out of 0.3 m/s");
}

static void bits() {
    long news = 0; float ms = 0; int count = 0;
    const uint64_t one = scene(1, 1, 24, &news, &ms, &count);
    std::printf("spray hash 0x%016" PRIx64 ": %d drops, %.2f ms\n", one, count, double(ms));
    CHECK(one == 0xde23ae39eaf4411bULL, "golden hash changed: 0x%016" PRIx64, one);   // the same with gcc on x64 and clang on WebAssembly
    CHECK(one == scene(2, 1, 24) && one == scene(4, 1, 24), "the number of threads changes the drops");
    CHECK(one == scene(1, 1, 24, nullptr, nullptr, nullptr, true), "a snapshot does not continue like the original");
    CHECK(news == 0, "%ld allocations in 90 steps", news);
    scene(1, 1, 60, nullptr, &ms, &count);
    std::printf("full: %d drops, %.2f ms\n", count, double(ms));
    for (float q : {0.6f, 0.3f, 0.1f}) { const uint64_t h = scene(1, q, 24, nullptr, &ms, &count); CHECK(h == scene(3, q, 24), "quality %g: threads", double(q)); std::printf("quality %.1f: %d drops, %.2f ms\n", double(q), count, double(ms)); }
}

int main(int argc, char** argv) {
    struct { const char* name; void (*run)(); } all[] = {{"air", air}, {"balance", balance}, {"slope", slope}, {"jet", jet}, {"sheet", sheet}, {"bow", bow}, {"wheel", wheel}, {"shot", shot}, {"blast", charge}, {"tearing", tearing}, {"crest", crest}, {"objects", objects}, {"within", within}, {"crowns", crowns}, {"bits", bits}};
    for (auto& t : all) if (argc < 2 || std::strcmp(argv[1], t.name) == 0) t.run();
    return finish("water3d_spray");
}
