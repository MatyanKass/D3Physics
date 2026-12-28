// Hollows of bodies that hold water: filling, floating, spilling, leaking, swashing, against formulas; the account to the last unit.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <new>
#include <vector>

#include "d3/core/jobs.h"
#include "d3/physics/d3/water3d.h"
#include "d3/physics/d3/world.h"
#include "check.h"

using namespace d3;
using namespace d3::phys::dim3;

static long g_news = 0;
void* operator new(size_t n) { ++g_news; if (void* p = std::malloc(n ? n : 1)) return p; std::abort(); }
void operator delete(void* p) noexcept { std::free(p); }
void operator delete(void* p, size_t) noexcept { std::free(p); }

static const float kDt = 1 / 60.0f, kG = 9.81f;

// A crate without a lid: floor and four walls of 5 cm, the hollow inside. Its middle is the middle of the hollow.
struct Crate { int body = -1, vessel = -1; };
static void walls(World& w, int body, Vec3 half) {
    const float t = 0.025f;
    ShapeDef s;
    const auto wall = [&](Vec3 at, Vec3 h) { s.position = at; w.attachBox(body, s, h); };
    wall({0, -half.y - t, 0}, {half.x + 2 * t, t, half.z + 2 * t});
    for (float q : {-1.0f, 1.0f}) { wall({q * (half.x + t), 0, 0}, {t, half.y, half.z + 2 * t}); wall({0, 0, q * (half.z + t)}, {half.x, half.y, t}); }
}
static Crate crate(World& w, WaterSurface& s, const BodyDef& at, Vec3 half, float mass, VesselDef v = {}) {
    Crate c;
    c.body = w.createBody(at);
    walls(w, c.body, half);
    if (mass > 0) w.setMass(c.body, mass);
    v.body = c.body; v.half = half;
    c.vessel = s.addVessel(v);
    return c;
}
static WaterSurface lake(float level, float size = 24, float cell = 0.25f) {
    WaterDesc d; d.cell = cell; d.nx = d.nz = int(size / cell);
    WaterSurface s(d);
    s.setGround([](double, double) { return -3.0; });
    if (level > -3) s.fillLake(0, 0, double(level));
    return s;
}
static double litres(const WaterSurface& s, int v) { return 1000 * double(s.vessels()[size_t(v)].units) * s.unitVolume(); }
static float draught(const World& w, const Crate& c, Vec3 half) { return float(-(w.position(c.body).y - double(half.y) - 0.05)); }

// Empty it floats by its own weight, with ballast water by both; the water plane inside is where its volume puts it.
static void archimedes() {
    const Vec3 half{1.0f, 0.5f, 0.75f};
    // (With 0.3 m^3 its metacentre is 5 mm below its centre of mass, by I / V of the crate and of the free water: it lists.)
    for (float fill : {0.0f, 0.5f, 1.0f}) {
        World w;
        WaterSurface s = lake(0);
        s.params.damping = 1;   // the lake would swing for minutes
        BodyDef b; b.position = {0, 0.1, 0};
        const float mass = 900;
        const Crate c = crate(w, s, b, half, mass);
        s.giveVessel(c.vessel, int64_t(double(fill) / s.unitVolume()));
        for (int i = 0; i < 900; ++i) { s.step(kDt, &w); w.step(kDt); }
        // outline 2.1 x 1.6 m, walls that reach from the lower face of the floor up to the rim
        const float want = (mass / 1000 + float(litres(s, c.vessel)) / 1000) / (2.1f * 1.6f), is = draught(w, c, half) + float(s.sample(8, 8).surface);
        CHECK(std::fabs(is - want) < 0.01f, "with %.2f m^3 inside it lies %.3f m deep, Archimedes says %.3f", double(fill), double(is), double(want));
        CHECK(std::fabs(litres(s, c.vessel) - 1000 * double(fill)) < 0.01, "%.3f litres inside", litres(s, c.vessel));
        const Vessel& v = s.vessels()[size_t(c.vessel)];
        const float deep = float(v.surface.y - v.centre.y) + half.y;
        if (fill > 0) CHECK(std::fabs(deep - fill / 3.0f) < 0.003f, "%.3f m of water inside, %.3f by its volume", double(deep), double(fill / 3));
        if (fill > 0) CHECK(std::fabs(v.force.y + fill * 1000 * kG) < 0.02f * fill * 1000 * kG, "it weighs %.0f N on the floor", double(-v.force.y));
    }
}

// Held with its rim under water it fills to the level outside, and stays dry with the rim above it.
static void overTheRim() {
    const double far = 8;           // m: there the level of the lake is read
    for (float rim : {-0.2f, 0.1f}) {
        World w;
        WaterSurface s = lake(0);
        const Vec3 half{0.8f, 0.4f, 0.8f};
        BodyDef b; b.type = BodyType::Kinematic; b.position = {0, double(rim - half.y) + 1, 0};
        const Crate c = crate(w, s, b, half, 0);
        const int64_t all = s.volumeUnits();
        double t = 0;
        for (int i = 0; i < 900; ++i) {   // it is let down slowly, no wave runs over the high rim
            w.setLinearVelocity(c.body, {0, i < 400 ? -0.15f : 0.0f, 0});
            s.step(kDt, &w); w.step(kDt);
            if (litres(s, c.vessel) > 1 && litres(s, c.vessel) < 1800) t += double(kDt);
        }
        const Vessel& v = s.vessels()[size_t(c.vessel)];
        std::printf("rim at %+.1f m: %.0f of %.0f litres, 1800 after %.2f s\n", double(rim), litres(s, c.vessel), 1000 * double(v.capacity), t);
        if (rim < 0) CHECK(litres(s, c.vessel) > 0.995e3 * double(v.capacity), "%.0f litres in a sunken crate", litres(s, c.vessel));
        else CHECK(v.units == 0, "%.3f litres came over a rim above the water", litres(s, c.vessel));
        CHECK(s.volumeUnits() == all, "%lld units lost", (long long)(all - s.volumeUnits()));
    }
    // one side lower than the others: up to there from outside, and out again to there
    World w;
    WaterSurface s = lake(0);
    s.params.damping = 1;
    const Vec3 half{0.8f, 0.4f, 0.8f};
    BodyDef b; b.type = BodyType::Kinematic; b.position = {0, -0.1, 0};
    VesselDef d; d.rim[2] = 0.3f;   // 0.2 m under the lake
    const Crate c = crate(w, s, b, half, 0, d);
    for (int i = 0; i < 900; ++i) { s.step(kDt, &w); w.step(kDt); }
    double y = s.vessels()[size_t(c.vessel)].surface.y;
    CHECK(std::fabs(y - s.sample(far, far).surface) < 0.01, "level with the lake: %.3f m, %.3f", y, s.sample(far, far).surface);
    for (int i = 0; i < 1500; ++i) { w.setTransform(c.body, {0, -0.1 + 0.5 * std::min(1.0, i / 300.0), 0}, {}); s.step(kDt, &w); w.step(kDt); }
    y = s.vessels()[size_t(c.vessel)].surface.y - (0.4 - 0.4 + 0.3);
    CHECK(y > -0.002 && y < 0.012, "%.3f m above the lowest rim after it was lifted out", y);
}

// Tilted about z it keeps what geometry lets it keep: a wedge below the lowest rim.
static void tilted() {
    const Vec3 half{0.6f, 0.4f, 0.5f};
    for (float angle : {0.2f, 0.5f, 0.9f, 1.3f}) {
        World w;
        WaterSurface s = lake(-4);
        BodyDef b; b.type = BodyType::Kinematic; b.position = {0, 2, 0};
        const Crate c = crate(w, s, b, half, 0);
        const int64_t all = s.volumeUnits() - s.inflowUnits();
        s.giveVessel(c.vessel, int64_t(1e12));
        for (int i = 0; i < 1200; ++i) {
            w.setTransform(c.body, {0, 2, 0}, axisAngle({0, 0, 1}, -angle * std::min(1.0f, float(i) / 300)));
            s.step(kDt, &w); w.step(kDt);
        }
        const double L = 1.2, H = 0.8, t = std::tan(double(angle)), area = L * t <= H ? L * H - 0.5 * L * L * t : 0.5 * H * H / t;
        const double want = 1000 * area * 1.0, is = litres(s, c.vessel);
        CHECK(std::fabs(is - want) < 0.03 * 1000 * L * H, "tilted by %.1f it keeps %.0f litres, geometry says %.0f", double(angle), is, want);
        CHECK(s.volumeUnits() - s.inflowUnits() == all, "account off by %lld", (long long)(s.volumeUnits() - s.inflowUnits() - all));
    }
}

// A trickle over the rim is a few small drops and no large cloud; a pour is pieces of a sheet, longer than their way in one step.
static void trickle() {
    for (float angle : {0.008f, 0.3f}) {
        World w;
        WaterSurface s = lake(1.2f);   // half a metre and more under the rim
        s.params.livingSpray = true;
        const Vec3 half{0.6f, 0.4f, 0.5f};
        BodyDef b; b.type = BodyType::Kinematic; b.position = {0, 2, 0};
        const Crate c = crate(w, s, b, half, 0);
        const int64_t all = s.volumeUnits() - s.inflowUnits();
        s.giveVessel(c.vessel, int64_t(1e12));
        int sheets = 0, beads = 0, clouds = 0, big = 0; double shortest = 9;
        for (int i = 0; i < 240; ++i) {
            w.setTransform(c.body, {0, 2, 0}, axisAngle({0, 0, 1}, -angle * std::min(1.0f, float(i) / 60)));
            s.step(kDt, &w); w.step(kDt);
            for (const SprayDrop& d : s.drops()) {
                clouds += d.fine > 0 && d.spread > 0.08f;
                if (d.span > 0) { ++sheets; if (d.age < 0.002f) shortest = std::min(shortest, double(d.span) / double(kDt)); }
                else { ++beads; big += d.radius > 0.012f; }
            }
        }
        if (angle < 0.1f) CHECK(beads > 0 && sheets == 0 && clouds == 0 && big == 0, "trickle: %d beads, %d pieces, %d clouds over 8 cm, %d drops over 12 mm", beads, sheets, clouds, big);
        else CHECK(sheets > 0 && shortest > 0.6, "pour: %d pieces, shortest %.2f steps to half its length", sheets, shortest);
        CHECK(s.volumeUnits() - s.inflowUnits() == all, "account off by %lld", (long long)(s.volumeUnits() - s.inflowUnits() - all));
    }
}

// Torricelli: sqrt(h) falls evenly with time.
static void leaks() {
    World w;
    WaterSurface s = lake(-4);
    const Vec3 half{0.5f, 0.5f, 0.5f};
    BodyDef b; b.type = BodyType::Kinematic; b.position = {0, 2, 0};
    VesselDef d; d.leaks[0] = {{0.5f, -0.5f, 0}, 0.004f, 0};
    const Crate c = crate(w, s, b, half, 0, d);
    s.giveVessel(c.vessel, int64_t(0.81 / s.unitVolume()));
    for (double t = double(kDt); t < 60; t += double(kDt)) {
        s.step(kDt, &w); w.step(kDt);
        const int i = int(std::lround(t * 60));
        if (i % 600) continue;
        const double root = std::max(0.0, std::sqrt(0.81) - 0.6 * 0.004 * std::sqrt(2 * 9.81) / 2 * t), want = 1000 * root * root;
        CHECK(std::fabs(litres(s, c.vessel) - want) < 8, "after %.0f s %.0f litres, Torricelli says %.0f", t, litres(s, c.vessel), want);
    }
}

// The period of the first wave, and that the swing dies out.
static void swash() {
    for (float L : {0.4f, 1.6f, 3.0f})
        for (float h : {0.15f, 0.6f}) {
            World w; w.params.gravity = {0, -kG, 0};
            WaterSurface s = lake(-4);
            s.params.damping = 0;
            const Vec3 half{0.5f * L, 0.5f, 0.4f};
            BodyDef b; b.type = BodyType::Kinematic; b.position = {0, 2, 0};
            const Crate c = crate(w, s, b, half, 0);
            s.giveVessel(c.vessel, int64_t(double(L * h * 0.8f) / s.unitVolume()));
            float last = 0; double first = -1, end = -1; int turns = 0;
            for (int i = 0; i < 1200; ++i) {
                const float v = i < 6 ? 0.1f : 0;   // a short jerk
                w.setLinearVelocity(c.body, {v, 0, 0});
                s.step(kDt, &w); w.step(kDt);
                const float x = s.vessels()[size_t(c.vessel)].normal.x;
                if (i > 10 && last < 0 && x >= 0 && turns < 6) { const double t = double(i) - double(x / (x - last)); if (first < 0) first = t; else { end = t; ++turns; } }
                last = x;
            }
            const double k = 3.14159265 / double(L), want = 6.2831853 / std::sqrt(9.81 * k * std::tanh(k * double(h))), is = turns > 0 ? (end - first) / turns / 60 : 0;
            CHECK(std::fabs(is - want) < 0.02 * want, "%.1f m long, %.2f m deep: period %.3f s, theory %.3f", double(L), double(h), is, want);
        }
}

// Water and crate alone in space above: what one gives the other gets. A light barrel full of water rests on the ground.
static void momentum() {
    {
        World w; w.params.gravity = {0, 0, 0};
        WaterSurface s = lake(-4);
        BodyDef b; b.position = {0, 5, 0}; b.allowSleep = false; b.lockAngular = 7;
        const Vec3 half{0.5f, 0.5f, 0.5f};
        const Crate c = crate(w, s, b, half, 100);
        s.giveVessel(c.vessel, int64_t(0.3 / s.unitVolume()));
        s.step(kDt, &w); w.step(kDt);
        for (int i = 0; i < 30; ++i) { w.applyForce(c.body, {400, 0, 0}); s.step(kDt, &w); w.step(kDt); }
        for (int i = 0; i < 1200; ++i) { s.step(kDt, &w); w.step(kDt); }   // until its water no longer swashes
        const float v = w.linearVelocity(c.body).x, want = 400 * 0.5f / 400;
        CHECK(std::fabs(v - want) < 0.04f * want, "pushed with its water it goes %.3f m/s, %.3f by both masses", double(v), double(want));
    }
    World w;
    WaterSurface s = lake(-4);
    BodyDef g; g.type = BodyType::Static; g.position = {0, -0.5, 0};
    w.addBox(g, {20, 0.5f, 20});
    const Vec3 half{0.3f, 0.5f, 0.3f};
    BodyDef b; b.position = {0, 0.56, 0};
    const Crate c = crate(w, s, b, half, 8);   // 8 kg around 330 kg
    s.giveVessel(c.vessel, int64_t(0.33 / s.unitVolume()));
    float worst = 0;
    for (int i = 0; i < 600; ++i) { s.step(kDt, &w); w.step(kDt); if (i > 60) worst = std::max(worst, length(w.linearVelocity(c.body))); }
    CHECK(worst < 0.02f, "a full barrel on the ground moves with %g m/s", double(worst));
    CHECK(std::fabs(w.position(c.body).x) < 0.01 && std::fabs(w.position(c.body).y - 0.55) < 0.01, "it went to %.3f %.3f", w.position(c.body).x, w.position(c.body).y);
    CHECK(litres(s, c.vessel) > 329, "%.1f litres left", litres(s, c.vessel));
}

// A closed cabin in a solid hull: it floats, fills through its leak and goes down; the walls alone are heavier than water.
static void sinks() {
    World w;
    WaterSurface s = lake(0);
    BodyDef b; b.position = {0, 0, 0};
    const int body = w.addBox(b, {1, 0.6f, 0.8f});   // 3.84 m^3
    w.setMass(body, 1500);
    VesselDef d; d.body = body; d.half = {0.9f, 0.55f, 0.75f}; d.enclosed = true;
    d.leaks[0] = {{0.95f, -0.5f, 0}, 0.02f, 0}; d.leaks[1] = {{-0.95f, -0.5f, 0}, 0.02f, 0};
    const int v = s.addVessel(d);
    double floats = -1, sunk = -1;
    for (int i = 0; i < 3600; ++i) {
        s.step(kDt, &w); w.step(kDt);
        const double y = w.position(body).y;
        if (i == 120) floats = y;
        if (sunk < 0 && y < -1) sunk = i / 60.0;
    }
    std::printf("a hull of 1.5 t with holes of 2 x 200 cm^2 goes under after %.0f s\n", sunk);
    CHECK(floats > -0.6 && floats < 0.3, "at first it floats: %.2f m", floats);
    CHECK(sunk > 5 && sunk < 60, "it goes down after %.0f s", sunk);
    CHECK(s.vessels()[size_t(v)].volume > 2.3f, "%.2f m^3 inside", double(s.vessels()[size_t(v)].volume));
}

// Shallow water in a long hollow that is knocked about: the water only goes end to end at the pace of its waves
// (period 2 L / sqrt(g h)), so it cannot throw the body around, and both come to rest.
static void shallow() {
    for (float fill : {0.6f, 1.2f}) {
        World w;
        WaterSurface s = lake(0, 32);
        s.params.damping = 1;
        const Vec3 half{0.9f, 0.5f, 1.8f};
        BodyDef b; b.position = {0, 0.1, 0};
        const Crate c = crate(w, s, b, half, 2000);
        s.giveVessel(c.vessel, int64_t(double(fill) / s.unitVolume()));
        for (int i = 0; i < 600; ++i) { s.step(kDt, &w); w.step(kDt); }
        w.applyAngularImpulse(c.body, {2500, 0, 0});
        float spin = 0, late = 0, push = 0;
        for (int i = 0; i < 1800; ++i) {
            s.step(kDt, &w); w.step(kDt);
            const float now = length(w.angularVelocity(c.body));
            if (i < 1200) spin = std::max(spin, now); else late = std::max(late, now);
            push = std::max(push, length(s.vessels()[size_t(c.vessel)].force));
        }
        std::printf("%.1f m^3 in a long crate, knocked: up to %.2f rad/s, %.2f after 20 s, the water pushes at most %.0f N (weighs %.0f)\n", double(fill), double(spin), double(late), double(push), double(fill * 1000 * kG));
        CHECK(spin < 2.0f && late < 0.25f * spin, "%.2f rad/s at most, %.2f at the end", double(spin), double(late));
        CHECK(push < 1.5f * fill * 1000 * kG, "%.0f N from %.0f N of water", double(push), double(fill * 1000 * kG));
    }
}

// A weight inside a body that can touch nothing (the mass block of a drawn car) displaces no water.
static void weightInside() {
    World w;
    WaterSurface s = lake(0);
    s.params.damping = 1;
    BodyDef b; b.position = {0, 0.1, 0};
    const int body = w.createBody(b);
    ShapeDef hull; hull.density = 100; w.attachBox(body, hull, {1.0f, 0.4f, 0.8f});
    ShapeDef block; block.filter = {0, 0, 0}; block.position = {0, -0.2f, 0}; block.density = 2000; w.attachBox(body, block, {0.8f, 0.15f, 0.6f});
    for (int i = 0; i < 900; ++i) { s.step(kDt, &w); w.step(kDt); }
    const float want = w.mass(body) / 1000 / (2.0f * 1.6f), is = float(-(w.position(body).y - 0.4)) + float(s.sample(8, 8).surface);
    CHECK(std::fabs(is - want) < 0.01f, "with a weight of %.0f kg in all it lies %.3f m deep, %.3f by its hull alone", double(w.mass(body)), double(is), double(want));
}

// Drops that fall in stay in; a tilting vessel throws drops; nothing is lost; any number of threads, the same bits; a copy goes on alike.
static uint64_t sweep(int threads, bool living) {
    Jobs jobs(threads);
    World w;
    WaterSurface s = lake(0, 16, 0.125f);
    s.setJobs(&jobs);
    s.params.livingSpray = living; s.params.breaking = true; s.params.air = true;
    BodyDef b; b.position = {0, 0.2, 0};
    const Vec3 half{0.9f, 0.3f, 0.6f};
    VesselDef d; d.floorX = 0.7f; d.floorZ = 0.8f; d.leaks[0] = {{0, -0.3f, 0}, 0.0005f, 0.2f};
    const Crate c = crate(w, s, b, half, 1200, d);
    const int64_t all = s.volumeUnits() - s.inflowUnits();
    for (int i = 0; i < 40; ++i) { SprayDrop r; r.position = {-0.4 + 0.02 * i, 2.0 + 0.1 * i, 0.1}; r.units = 2000; r.radius = 0.012f; s.addDrop(r); }
    int64_t most = 0;
    size_t drops = 0;
    for (int i = 0; i < 400; ++i) {
        if (i == 120) w.applyAngularImpulse(c.body, {0, 0, 900});
        if (i == 200) { w.setLinearVelocity(c.body, {1, 5, 0}); w.setAngularVelocity(c.body, {0, 0, 1.5f}); }
        s.step(kDt, &w); w.step(kDt);
        CHECK(s.volumeUnits() - s.inflowUnits() == all, "step %d: account off by %lld", i, (long long)(s.volumeUnits() - s.inflowUnits() - all));
        most = std::max(most, s.vessels()[size_t(c.vessel)].units); drops = std::max(drops, s.drops().size());
    }
    CHECK(double(most) * s.unitVolume() > 0.1, "no more than %.0f litres came in", 1000 * double(most) * s.unitVolume());
    WaterSurface t = s; World v = w;
    for (int i = 0; i < 40; ++i) { s.step(kDt, &w); w.step(kDt); t.step(kDt, &v); v.step(kDt); }
    CHECK(s.stateHash() == t.stateHash(), "a copy goes another way");
    s.removeVessel(c.vessel);
    CHECK(s.volumeUnits() - s.inflowUnits() == all, "removed: account off by %lld", (long long)(s.volumeUnits() - s.inflowUnits() - all));
    if (threads == 1) std::printf("%s drops: up to %.0f litres in the boat, %zu drops\n", living ? "living" : "plain", 1000 * double(most) * s.unitVolume(), drops);
    return t.stateHash();
}

// A boat with water in it that swashes over the rim: no memory once it is under way.
static void memory() {
    World w;
    WaterSurface s = lake(0, 16, 0.125f);
    s.params.livingSpray = true; s.params.breaking = true; s.params.air = true;
    BodyDef b; b.position = {0, 0.1, 0};
    VesselDef d; d.leaks[0] = {{0, -0.3f, 0}, 0.0005f, 0};
    const Crate c = crate(w, s, b, {0.9f, 0.3f, 0.6f}, 500, d);
    s.giveVessel(c.vessel, int64_t(0.3 / s.unitVolume()));
    const auto run = [&](int n) { for (int i = 0; i < n; ++i) { if (i % 40 == 0) w.applyAngularImpulse(c.body, {0, 0, i % 80 ? 500.0f : -500.0f}); s.step(kDt, &w); w.step(kDt); } };
    run(1300);   // the lists of cells under it have grown to their size, and the first water went over the rim
    const long before = g_news;
    run(160);
    CHECK(g_news == before, "%ld allocations in 160 steps", g_news - before);
}

static void wrongInput() {
    World w;
    WaterSurface s = lake(0);
    VesselDef d;
    CHECK(s.addVessel(d) == -1, "no body");
    BodyDef b; b.position = {0, 1, 0};
    d.body = w.addBox(b, {1, 1, 1});
    for (Vec3 bad : {Vec3{0, 1, 1}, Vec3{-1, 1, 1}, Vec3{NAN, 1, 1}, Vec3{INFINITY, 1, 1}}) { d.half = bad; CHECK(s.addVessel(d) == -1, "a hollow without a size"); }
    d.half = {0.5f, 0.5f, 0.5f}; d.floorX = NAN; d.floorZ = -3; d.rim[0] = NAN; d.leaks[0] = {{NAN, 0, 0}, 1, 0}; d.leaks[1].area = -1;
    const int v = s.addVessel(d);
    CHECK(v == 0 && s.takeVessel(v, 5) == 0 && s.giveVessel(7, 5) == 0 && s.giveVessel(-1, 5) == 0 && s.giveVessel(v, -5) == 0, "numbers that are none");
    s.removeVessel(9); s.removeVessel(-2);
    s.giveVessel(v, 100000);
    const int64_t all = s.volumeUnits() - s.inflowUnits();
    for (int i = 0; i < 60; ++i) { s.step(kDt, &w); w.step(kDt); }
    w.destroyBody(d.body);
    s.step(kDt, &w);
    CHECK(!s.vessels()[0].alive && s.volumeUnits() - s.inflowUnits() == all, "its body is gone, its water is not");
    d.body = w.addBox(b, {1, 1, 1});
    CHECK(s.addVessel(d) == 0, "a number is used again");
    s.giveVessel(0, 1000);
    s.clear();
    CHECK(s.volumeUnits() == 0, "clear() empties it");
}

int main() {
    archimedes(); overTheRim(); tilted(); leaks(); swash(); momentum(); sinks(); shallow(); weightInside(); trickle(); memory(); wrongInput();
    uint64_t h = 0;
    for (bool living : {false, true}) {
        const uint64_t one = sweep(1, living);
        for (int threads : {2, 4}) CHECK(sweep(threads, living) == one, "%d threads give other bits", threads);
        h = h * 31 + one;
    }
    std::printf("vessel hash 0x%016llx\n", (unsigned long long)h);
    return finish("water3d_vessel");
}
