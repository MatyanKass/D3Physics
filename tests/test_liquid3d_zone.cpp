// A LiquidZone in a WaterSurface: still water stays still, waves pass, no water is lost, bodies, moving, same bits.
#include <cinttypes>
#include <cmath>
#include <cstring>
#include <memory>

#include "check.h"
#include "d3/core/jobs.h"
#include "d3/physics/d3/liquidzone3d.h"
#include "d3/physics/d3/world.h"
#include "../d3physics/src/d3/water3d_impl.h"

using namespace d3;
using namespace d3::phys::dim3;

static const float kDt = 1 / 60.0f;

static WaterSurface pond(int nx, int nz, float cell, double depth) {
    WaterDesc d;
    d.nx = nx; d.nz = nz; d.cell = cell;
    WaterSurface w(d);
    w.setGround([=](double, double) { return -depth; });
    w.fill(0);
    w.params.splashes = false;
    return w;
}

static void still() {
    WaterSurface w = pond(64, 32, 0.5f, 1.5);
    LiquidZoneDesc d;
    d.centre = {0, -1.5, 0};
    d.height = 2.5f; d.sizeX = 6; d.sizeZ = 5;
    LiquidZone z(w, d);
    const int64_t v0 = z.volumeUnits();
    double most = 0;
    for (int s = 0; s < 400; ++s) {
        z.step(kDt);
        for (int j = 0; j < 32; j += 3) for (int i = 0; i < 64; ++i) most = std::max(most, std::fabs(double(w.depth(i, j)) - 1.5));
    }
    CHECK(most < 0.004, "still water around the zone rises and falls by %g m", most);
    CHECK(z.volumeUnits() == v0, "still water changed its volume");
}

static void wavePasses() {
    // A packet of waves of 8 m on 1.5 m of water runs through a zone of 7.5 m. What comes back is compared with the same
    // packet without the zone.
    const double D = 1.5, L = 8, A = 0.15, k = 6.283185307 / L, om = std::sqrt(9.81 * k * std::tanh(k * D)), x0 = -26, wide = 6;
    auto start = [&](WaterSurface& w) {
        w.params.damping = w.params.bedFriction = 0; w.params.calmFlow = 0;
        WaterSurface::Data& s = w.data();
        for (int j = 0; j < s.nz; ++j)
            for (int i = 0; i < s.nx; ++i) {
                const double x = s.left() + (i + 0.5) * 0.5;
                auto eta = [&](double q) { const double a = (q - x0) / wide; return A * std::exp(-0.5 * a * a) * std::cos(k * (q - x0)); };
                s.h[s.at(i, j)] += int32_t(eta(x) * 1048576);
                s.u[s.at(i, j)] = float(eta(x + 0.25) * om / (k * D));
            }
        s.stale = true;
        s.wakeAll();
    };
    WaterSurface plain = pond(256, 16, 0.5f, D), w = pond(256, 16, 0.5f, D);
    start(plain);
    start(w);
    LiquidZoneDesc d;
    d.centre = {0, -D, 0};
    d.sizeX = 7.5f; d.sizeZ = 6; d.height = 2.5f;
    LiquidZone z(w, d);
    const int64_t v0 = z.volumeUnits();
    for (int s = 0; s < 1200; ++s) { plain.step(kDt); z.step(kDt); }
    double all = 0, back = 0, through = 0, allPast = 0;
    for (int i = 0; i < 256; ++i) {
        const double x = (i + 0.5) * 0.5 - 64, a = double(plain.depth(i, 8)) - D, b = double(w.depth(i, 8)) - D;
        all += a * a;
        if (x < -4.5) back += (b - a) * (b - a);
        if (x > 4.5) { through += b * b; allPast += a * a; }
    }
    CHECK(allPast > 0.85 * all, "the packet has not passed yet");
    CHECK(std::sqrt(back / all) < 0.06, "%g of the wave comes back", std::sqrt(back / all));
    CHECK(std::fabs(std::sqrt(through / allPast) - 1) < 0.06, "%g of the wave passes", std::sqrt(through / allPast));
    CHECK(z.volumeUnits() == v0, "the wave changed the volume");
    std::printf("wave of 8 m: back %.3f, through %.3f\n", std::sqrt(back / all), std::sqrt(through / allPast));
}

static void wideRim() {
    // A rim too wide for the height field is cut down, so that a core is left.
    WaterSurface w = pond(12, 10, 0.5f, 1);
    LiquidZoneDesc d;
    d.centre = {0, -1, 0}; d.height = 2; d.rim = 50;
    LiquidZone z(w, d);
    z.liquid().params.band = 0;
    const int64_t v0 = z.volumeUnits();
    for (int s = 0; s < 10; ++s) z.step(kDt);
    const LiquidZone::Rect c = z.core();
    CHECK(c.x1 > c.x0 && c.z1 > c.z0 && z.volumeUnits() == v0, "no core, or water lost");
    CHECK(z.liquid().params.band == 3, "a zone must keep its band");
}

static void halfSteps() {
    // With every = 2 a floating box floats as before, the liquid steps half as often and no water is lost.
    WaterSurface w = pond(64, 32, 0.5f, 1.5);
    World world;
    BodyDef b;
    b.position = {0, 0.1, 0};
    b.density = 400;
    const int id = world.addBox(b, {0.6f, 0.3f, 0.6f});
    LiquidZoneDesc d;
    d.centre = {0, -1.5, 0};
    d.height = 2.5f; d.sizeX = 6; d.sizeZ = 5; d.every = 2;
    LiquidZone z(w, d);
    const int64_t v0 = z.volumeUnits();
    double y = 0;
    for (int s = 0; s < 480; ++s) {
        z.step(kDt, &world);
        world.step(kDt);
        if (s >= 240) y += world.position(id).y / 240;
    }
    CHECK(z.volumeUnits() == v0, "the box changed the volume");
    CHECK(std::fabs(y - (0.3 - 0.24)) < 0.03, "the box floats at %g m, not 0.06", y);
}

static void account() {
    // Every unit is accounted for: a hose beside the zone brings exactly what it says, also in the calls in which the
    // liquid does not step, and a car that throws up spray costs nothing as long as no drop flies over the edge of the world.
    for (int every : {1, 2}) {
        WaterSurface w = pond(240, 240, 0.5f, 1.5);
        World world;
        BodyDef b;
        b.position = {-3, 0.8, 0};
        b.linearVelocity = {9, 0, 0};
        b.density = 350;
        const int id = world.addBox(b, {2, 0.6f, 0.9f});
        LiquidZoneDesc d;
        d.centre = {-3, -1.5, 0};
        d.height = 3; d.sizeX = d.sizeZ = 6; d.every = every;
        LiquidZone z(w, d);
        const int64_t v0 = z.volumeUnits();
        int64_t hose = 0, wrong = 0;
        for (int s = 0; s < 300; ++s) {
            const DVec3 p = world.position(id);
            z.moveTo(p.x, p.z);
            if (s % 3 == 0) hose += w.addUnits(-20, 10, 40000);
            z.step(kDt, &world);
            world.step(kDt);
            for (const SprayDrop& q : w.drops()) if (std::fabs(q.position.x) > 60 || std::fabs(q.position.z) > 60) ++wrong;
            if (z.volumeUnits() != v0 + hose) { CHECK(false, "every %d, step %d: %lld units too many", every, s, (long long)(z.volumeUnits() - v0 - hose)); break; }
        }
        CHECK(wrong == 0 && hose > 0, "the scene is not what it should be: drops beyond the edge, or no hose");
    }
}

static uint64_t carDrives(int threads, double* worst = nullptr) {
    // A box is thrown into a sea with a slope, the zone runs after it, a spring adds water outside.
    Jobs jobs(threads);
    WaterDesc wd;
    wd.nx = 96; wd.nz = 48; wd.cell = 0.5f;
    WaterSurface w(wd);
    w.setGround([](double x, double) { return -1.5 + (x > 8 ? (x - 8) * 0.1 : 0.0); });
    w.fill(0);
    w.setJobs(&jobs);
    World world;
    BodyDef b;
    b.position = {-10, 0.6, 0};
    b.linearVelocity = {8, -2, 0};
    b.density = 350;
    const int car = world.addBox(b, {1.2f, 0.4f, 0.6f});
    LiquidZoneDesc d;
    d.centre = {-9, -1.5, 0};
    d.sizeX = 7; d.sizeZ = 6; d.height = 3;
    LiquidZone z(w, d);
    const int spring = w.addSource({15, 0, 5}, 1.5f, 0.2f);
    int moved = 0;
    double owed = 0;
    int64_t poured = 0;
    for (int s = 0; s < 150; ++s) {
        if (s == 100) w.setSourceRate(spring, 0);
        const DVec3 p = world.position(car);
        const int64_t before = z.volumeUnits();
        moved += z.moveTo(p.x, p.z);
        CHECK(z.volumeUnits() == before, "moving the zone changed the volume by %" PRId64, z.volumeUnits() - before);
        z.step(kDt, &world);
        world.step(kDt);
        poured += z.volumeUnits() - before;
        owed = std::max(owed, std::fabs(double(z.owedUnits())) * w.unitVolume());
    }
    if (worst) {
        *worst = owed;
        const double want = 0.2 * 100 / 60;
        CHECK(std::fabs(double(poured) * w.unitVolume() - want) < 1e-3, "the spring gave %g m^3, the books say %g", want, double(poured) * w.unitVolume());
        CHECK(moved >= 2, "the zone did not follow: %d moves", moved);
        const DVec3 p = world.position(car);
        CHECK(p.x > -8 && p.y > -1 && p.y < 0.5, "the box is at %g %g", p.x, p.y);
        CHECK(owed < 1.0, "%g m^3 are owed", owed);
    }
    return z.stateHash();
}

static void driving() {
    double owed = 0;
    const uint64_t a = carDrives(1, &owed);
    std::printf("owed at most %.3f m^3, zone hash %016" PRIx64 "\n", owed, a);
    CHECK(a == carDrives(3), "three threads give other bits");
    const uint64_t golden = 0x7b9a67b745ea7da9ull;
    CHECK(a == golden, "other bits than the golden hash");
}

// Short crossing waves crowd the particles in some columns. A hard change from the height that is seen to the number that is
// counted left lumps of 6 to 10 cm standing in the calm water after them: over 3 cm in 200 to 400 steps of this scene.
static void noLumps() {
    for (int every = 1; every <= 2; ++every) {
        WaterDesc d; d.nx = 64; d.nz = 48; d.cell = 0.25f;
        WaterSurface w(d);
        w.setGround([](double, double) { return -1.5; });
        w.fill(0);
        WaterSurface::Data& s = w.data();
        for (int k = 0; k < s.nz; ++k)
            for (int i = 0; i < s.nx; ++i) s.h[s.at(i, k)] += int(0.15f * det::sin((float(i) + 0.5f) * 0.2f) * det::cos((float(k) + 0.5f) * 0.125f) * kUnits);
        s.stale = true;
        s.wakeAll();
        LiquidZoneDesc q; q.centre = {0, -1.5, 0}; q.sizeX = q.sizeZ = 5; q.height = 2.5f; q.every = every;
        LiquidZone zone(w, q);
        const LiquidZone::Rect in = zone.core();
        int lumps = 0;
        float worst = 0;
        for (int n = 0; n < 960; ++n) {
            zone.step(1 / 60.0f);
            if (n < 120) continue;
            float most = 0;
            for (int k = 1; k < s.nz - 1; ++k)
                for (int i = 1; i < s.nx - 1; ++i) {
                    if (!in.holds(s.left() + (i + 0.5) * 0.25, s.top() + (k + 0.5) * 0.25)) continue;
                    const size_t c = s.at(i, k), r = size_t(s.stride);
                    const int64_t around = int64_t(s.h[c - 1]) + s.h[c + 1] + s.h[c - r] + s.h[c + r];
                    most = std::max(most, float(std::fabs(double(s.h[c]) - double(around) / 4) / double(kUnits)));
                }
            lumps += most > 0.03f;
            worst = std::max(worst, most);
        }
        std::printf("lumps, every %d: %d steps over 3 cm, %.3f m at most\n", every, lumps, double(worst));
        CHECK(lumps < 30, "every %d: a lump stood in the water for %d steps, %g m", every, lumps, double(worst));
    }
}

// With living spray: sheets of the height field fall into the box, splashes leave it, and every unit stays in the books.
static void spray() {
    for (int threads : {1, 3}) {
        static uint64_t first = 0;
        Jobs jobs(threads);
        WaterDesc wd;
        wd.nx = 96; wd.nz = 48; wd.cell = 0.25f;
        WaterSurface w(wd);
        w.setGround([](double, double) { return -1.5; });
        w.fill(0);
        w.setJobs(&jobs);
        w.params.livingSpray = true; w.params.air = true; w.params.breaking = true; w.params.bowSpray = 0.25f;
        World world;
        BodyDef b;
        b.position = {-9, 0.1, 0}; b.linearVelocity = {16, 0, 0}; b.density = 500;
        world.addBox(b, {1.2f, 0.4f, 0.7f});
        b.position = {0, 3, 1}; b.linearVelocity = {0, -9, 0}; b.density = 900;
        world.addSphere(b, 0.5f);
        LiquidZoneDesc d;
        d.centre = {0, -1.5, 0}; d.sizeX = 8; d.sizeZ = 7; d.height = 2.6f;
        LiquidZone z(w, d);
        const int64_t all = z.volumeUnits();
        int left = 0, clouds = 0, odd = 0; double owed = 0; size_t most = 0;
        for (int s = 0; s < 240; ++s) {
            z.step(kDt, &world);
            world.step(kDt);
            CHECK(z.volumeUnits() == all, "step %d: %" PRId64 " units off", s, z.volumeUnits() - all);
            owed = std::max(owed, std::fabs(double(z.owedUnits())) * w.unitVolume());
            most = std::max(most, w.drops().size());
            const LiquidZone::Rect c = z.core();
            for (const SprayDrop& q : w.drops()) {
                left += q.age == 0; clouds += q.fine > 0 && c.holds(q.position.x, q.position.z);
                odd += q.units <= 0 || !(q.radius > 0) || !(q.radius < 1) || !std::isfinite(q.position.y) || q.spread < 0 || (q.span > 0 && q.mist);
            }
        }
        CHECK(odd == 0, "%d drops with bad values", odd);
        CHECK(left > 20 && clouds > 100, "%d drops left the box, %d times a cloud over it", left, clouds);
        CHECK(owed < 0.6, "%g m^3 are owed", owed);   // the ball that plunges in: 0.532 without living spray, too
        const uint64_t h = z.stateHash();
        std::printf("zone with spray, %d threads: %d drops left the box, up to %zu fly, owed at most %.3f m^3, hash %016" PRIx64 "\n", threads, left, most, owed, h);
        if (threads == 1) first = h; else CHECK(h == first, "the number of threads changes the bits");
    }
}

// The threads are the caller's and may be gone before the zone: what it still does when destroyed must not use them.
static void threadsGoFirst() {
    WaterSurface w = pond(48, 32, 0.5f, 1.5);
    const int64_t all = w.volumeUnits();
    LiquidZoneDesc d;
    d.centre = {0, -1.5, 0};
    d.height = 2.5f; d.sizeX = 6; d.sizeZ = 5; d.every = 2;
    auto z = std::make_unique<LiquidZone>(w, d);
    {
        Jobs jobs(3);
        w.setJobs(&jobs);
        z->step(kDt); z->step(kDt); z->step(kDt);     // half a step of the liquid is left over
        w.setJobs(nullptr);
    }
    z.reset();
    CHECK(w.volumeUnits() == all, "%lld of %lld units back in the pond", (long long)w.volumeUnits(), (long long)all);
}

// An open box, a hollow with water of its own, is let down through a pond into the zone, filled over its rim, lifted out and tipped.
static void hollow() {
    WaterSurface w = pond(32, 32, 0.25f, 1.5);
    w.params.livingSpray = true;
    World world;
    BodyDef b;
    b.type = BodyType::Kinematic; b.position = {0, 0.7, 0};
    const int box = world.createBody(b);
    auto wall = [&](Vec3 at, Vec3 half) { ShapeDef q; q.position = at; world.attachBox(box, q, half); };
    wall({0, -0.28f, 0}, {0.8f, 0.02f, 0.6f});
    wall({-0.78f, 0, 0}, {0.02f, 0.3f, 0.6f}); wall({0.78f, 0, 0}, {0.02f, 0.3f, 0.6f});
    wall({0, 0, -0.58f}, {0.8f, 0.3f, 0.02f}); wall({0, 0, 0.58f}, {0.8f, 0.3f, 0.02f});
    VesselDef v; v.body = box; v.centre = {0, 0.02f, 0}; v.half = {0.76f, 0.28f, 0.56f};
    const int k = w.addVessel(v);
    LiquidZoneDesc d; d.centre = {0, -1.5, 0}; d.height = 3; d.sizeX = d.sizeZ = 4; d.cell = 0.125f; d.every = 2;
    LiquidZone z(w, d);
    const int64_t all = z.volumeUnits();
    const double room = 4 * 0.76 * 0.56 * 0.56;
    double fullest = 0, tipped = 1e9, off = 0, early = 0, late = 0;
    int inside = 0;
    for (int s = 0; s < 510; ++s) {   // three seconds under: over the rim it takes two
        const float down = s < 90 ? -0.75f : s >= 270 && s < 390 ? 0.75f : 0.0f;
        world.setLinearVelocity(box, {0, down, 0});
        world.setAngularVelocity(box, {0, 0, s >= 390 && s < 450 ? 1.5f : 0.0f});
        z.step(kDt, &world);
        world.step(kDt);
        z.settle(world);
        // by hand: the field outside of the core and drops and hollows (what the field has less its core), particles, and what is owed
        CHECK(z.volumeUnits() == all, "step %d: %lld units, not %lld", s, (long long)z.volumeUnits(), (long long)all);
        off = std::max(off, std::fabs(double(z.owedUnits()) * w.unitVolume()));
        const double in = double(w.vessels()[size_t(k)].units) * w.unitVolume();
        if (s == 105) early = in;
        if (s == 165) late = in;
        if (s < 380) fullest = std::max(fullest, in);
        tipped = in;
        if (s & 1) {
            const Liquid& l = z.liquid();
            const DVec3 at = world.position(box); const Quat q = world.rotation(box);
            for (int a = 0; a < l.count(); ++a) {   // in one of the walls?
                const DVec3 p = l.position(a);
                const Vec3 r = rotate(conj(q), Vec3{float(p.x - at.x), float(p.y - at.y), float(p.z - at.z)});
                const float e = 1e-3f;
                const bool out = std::fabs(r.x) > 0.8f - e || std::fabs(r.z) > 0.6f - e || std::fabs(r.y) > 0.3f - e;
                inside += !out; // in the walls or in the hollow, which the vessel keeps
            }
        }
    }
    std::printf("hollow in the zone: %.3f of %.3f m3 at most, %.4f after it was tipped by 86 degrees, owed at most %.4f m3\n", fullest, room, tipped, off);
    // a broad crest passes 1.7 h^1.5 m2/s (critical flow, 2/3 h sqrt(2/3 g h)); the rim is 5.6 m long and 0.13 m under the pond.
    // Faster than that by half would be water that came through the walls.
    const double weir = 1.705 * std::pow(-(0.7 - 0.75 * 1.5 + 0.3), 1.5) * 2 * (1.6 + 1.2);
    std::printf("over the rim %.3f m3/s, weir %.3f\n", late - early, weir);
    CHECK((late - early) / weir > 0.7 && (late - early) / weir < 1.4, "%g m3/s over the rim, the weir gives %g", late - early, weir);
    CHECK(fullest > 0.98 * room && fullest < 1.001 * room, "the hollow holds %g of %g m3", fullest, room);
    CHECK(tipped < 0.1 * room, "%g m3 stay in a tipped box", tipped);
    CHECK(inside == 0, "%d particles in the box", inside);
}

int main(int argc, char** argv) {
    struct { const char* name; void (*run)(); } all[] = {{"still", still}, {"wave", wavePasses}, {"wide", wideRim}, {"account", account}, {"half", halfSteps}, {"driving", driving}, {"lump", noLumps}, {"spray", spray}, {"threads", threadsGoFirst}, {"hollow", hollow}};
    for (auto& t : all) if (argc < 2 || std::strcmp(argv[1], t.name) == 0) t.run();
    return finish("liquid3d_zone");
}
