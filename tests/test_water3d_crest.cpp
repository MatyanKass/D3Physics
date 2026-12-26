// Waves that break: no front steeper than the limit, all water accounted for, energy only goes down; and the hulls in the grid.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>

#include "d3/core/jobs.h"
#include "d3/physics/d3/water3d.h"
#include "d3/physics/d3/world.h"
#include "check.h"
#include "../d3physics/src/d3/water3d_impl.h"

using namespace d3;
using namespace d3::phys::dim3;

static const float kDt = 1 / 60.0f;

// A round heap of water in a basin: a steep ring runs out, comes back and stands up in the middle.
static void heap(WaterSurface& s, float high) {
    s.setGround([](double, double) { return -1.0; });
    s.fillLake(0, 0, 0);
    for (int j = 0; j < s.nz(); ++j)
        for (int i = 0; i < s.nx(); ++i) {
            const double x = (i + 0.5 - 0.5 * s.nx()) * double(s.cell()), z = (j + 0.5 - 0.5 * s.nz()) * double(s.cell());
            if (x * x + z * z < 1.5 * 1.5) s.addWater(x, z, high * s.cell() * s.cell());
        }
}

static float steepest(const WaterSurface& s) {
    float most = 0;
    const auto y = [&](int i, int j) { return float(s.ground(i, j)) + s.depth(i, j); };
    for (int j = 0; j + 1 < s.nz(); ++j)
        for (int i = 0; i + 1 < s.nx(); ++i) most = std::max({most, std::fabs(y(i, j) - y(i + 1, j)), std::fabs(y(i, j) - y(i, j + 1))});
    return most / s.cell();
}

static void crest(bool on, bool take, float cell) {
    WaterDesc d; d.cell = cell; d.nx = d.nz = int(12 / cell) / 16 * 16;
    WaterSurface s(d);
    s.params.breaking = on;
    heap(s, 1.5f);
    const int64_t balance = s.volumeUnits() - s.inflowUnits();
    std::vector<CrestEvent> mine;
    bool exact = true, events = false, sane = true;
    float slope = 0;
    for (int i = 0; i < 300; ++i) {
        s.step(kDt);
        exact = exact && s.volumeUnits() - s.inflowUnits() == balance;
        if (i > 1) slope = std::max(slope, steepest(s));
        events = events || !s.crests().empty();
        for (const CrestEvent& e : s.crests()) sane = sane && e.units > 0 && finite(e.velocity) && length(e.velocity) < 12 && std::fabs(e.position.x) < 6 && std::fabs(e.position.z) < 6;
        if (take) {
            mine.clear(); s.takeCrests(mine);
            exact = exact && s.crests().empty() && s.volumeUnits() - s.inflowUnits() == balance;
            for (const CrestEvent& e : mine) s.addUnits(e.position.x, e.position.z, e.units);
            exact = exact && s.volumeUnits() - s.inflowUnits() == balance;
        }
    }
    std::printf("heap, cells of %.3f m, breaking %s%s: steepest front %.2f\n", double(cell), on ? "on" : "off", take ? ", crests taken" : "", double(slope));
    CHECK(exact, "the water is not all there");
    CHECK(events == on, "crests: %d", int(events));
    CHECK(sane, "a crest event makes no sense");
    if (on) CHECK(slope < 1.5f * s.params.breakSlope, "a front of %g", double(slope));
}

// Breaking may only take energy away: that of the water, of thrown crests and of drops together, in a closed basin without
// friction, 25 s after a heap of water fell down in it. The flow alone (breaking off) gains up to 0.3 % in single steps.
static double total(const WaterSurface& s) {
    double e = s.kineticEnergy() + s.potentialEnergy(0);
    const double kg = 1000 * s.unitVolume();
    for (const SprayDrop& q : s.drops()) e += kg * q.units * (0.5 * double(lengthSq(q.velocity)) + 9.81 * q.position.y);
    for (const CrestEvent& q : s.crests()) e += kg * q.units * (0.5 * double(lengthSq(q.velocity)) + 9.81 * q.position.y);
    return e;
}
static void energy(float cell) {
    double end[2];
    for (int on = 0; on < 2; ++on) {
        WaterDesc d; d.cell = cell; d.nx = d.nz = int(12 / cell) / 16 * 16;
        WaterSurface s(d);
        s.params.breaking = on != 0; s.params.damping = 0; s.params.bedFriction = 0; s.params.dropDrag = 0;
        heap(s, 1.5f);
        const double first = total(s);
        double before = first, rise = 0, top = first;
        for (int i = 0; i < 1500; ++i) { s.step(kDt); const double now = total(s); rise = std::max(rise, now - before); top = std::max(top, now); before = now; }
        end[on] = before / first;
        std::printf("heap, cells of %.3f m, breaking %s: %.1f %% of the energy left after 25 s, most gained in one step %.2f %%\n", double(cell), on ? "on" : "off", 100 * end[on], 100 * rise / first);
        CHECK(top <= first * 1.001 && rise < 0.004 * first, "energy: up to %g of the first, %g gained in one step", top / first, rise / first);
    }
    CHECK(end[1] <= end[0], "breaking leaves more energy (%g) than there is without it (%g)", end[1], end[0]);
}

// The same with a heavy hull: it falls in, stands on the ground of a shallow pond, half under water, and is at rest. (The
// push of the body once jumped between its two halves at every step, and pumped.)
static void rest(float cell) {
    double late[2], most[2];
    for (int on = 0; on < 2; ++on) {
        WaterDesc d; d.cell = cell; d.nx = d.nz = int(16 / cell) / 16 * 16;
        WaterSurface s(d);
        s.params.breaking = on != 0; s.params.bowWave = float(on);
        s.setGround([](double x, double) { return -1.0 - 0.05 * x; });
        s.fillLake(0, 0, 0);
        World w;
        BodyDef bed; bed.type = BodyType::Static; bed.position = {0, -1, 0};
        w.addPlane(bed, normalize(Vec3{0.05f, 1, 0}));
        BodyDef b; b.density = 1500; b.position = {0, 1.0, 0}; b.linearVelocity = {3, 0, 0};
        const int id = w.addBox(b, {2.1f, 0.4f, 0.9f});
        most[on] = late[on] = 0;
        for (int i = 0; i < 1560; ++i) { s.step(kDt, &w); w.step(kDt); double& q = i < 1500 ? most[on] : late[on]; q = std::max(q, s.kineticEnergy()); }
        std::printf("hull on the ground, cells of %.3f m, breaking %s: water moves with %.0f J at most, %.0f J after 25 s; the hull with %.3f m/s\n", double(cell), on ? "on" : "off", most[on], late[on], double(length(w.linearVelocity(id))));
        CHECK(late[on] < 0.2 * most[on], "the water does not come to rest: %g J of %g J", late[on], most[on]);
    }
    CHECK(late[1] < 1.05 * late[0], "with breaking the water is rougher after 25 s: %g J, without %g J", late[1], late[0]);
}

// Where the grid only shows a Liquid (LiquidZone::keepOut) nothing breaks and nothing is thrown; around it all does.
static void leftAlone() {
    WaterDesc d; d.cell = 0.25f; d.nx = d.nz = 48;
    WaterSurface s(d);
    s.params.breaking = true;
    heap(s, 1.5f);
    WaterSurface::Data& w = s.data();
    w.keepOut[0] = -6; w.keepOut[1] = -6; w.keepOut[2] = 0; w.keepOut[3] = 6;   // the left half
    w.stands.assign(w.h.size(), 0.0f);   // as a step does
    std::vector<int32_t> before = w.h;
    w.breakCrests(s.params);
    int left = 0, right = 0;
    for (int j = 0; j < s.nz(); ++j) for (int i = 0; i < s.nx(); ++i) if (w.h[w.at(i, j)] != before[w.at(i, j)]) ++(i < 24 ? left : right);
    bool there = false;
    for (const CrestEvent& e : s.crests()) there = there || e.position.x < 0;
    CHECK(left == 0 && !there && right > 20, "%d cells of the copy changed, %d outside", left, right);
}

static uint64_t hashWith(int threads) {
    Jobs jobs(threads);
    WaterDesc d; d.cell = 0.25f; d.nx = d.nz = 64;
    WaterSurface s(d);
    s.setJobs(&jobs);
    s.params.breaking = true;
    heap(s, 1.5f);
    for (int i = 0; i < 120; ++i) s.step(kDt);
    return s.stateHash();
}

static void hulls() {
    WaterDesc d; d.cell = 0.25f; d.nx = d.nz = 32;
    WaterSurface s(d);
    World w;
    s.setGround([](double, double) { return -2.0; });
    s.fillLake(0, 0, 0);
    BodyDef b; b.density = 500; b.position = {0.1, 0, -0.2};
    const int id = w.addBox(b, {1.0f, 0.4f, 0.6f});
    w.setLinearVelocity(id, {1.5f, 0, 0});
    s.step(kDt, &w);
    double area = 0;
    bool same = true;
    for (const HullCell& q : s.hulls()) { area += double(q.share) * 0.0625; same = same && std::fabs(q.bottom + 0.4f) < 0.02f && std::fabs(q.top - 0.4f) < 0.02f && q.body == id && std::fabs(q.velocity.x - 1.5f) < 0.2f; }
    CHECK(std::fabs(area - 2.4) < 0.024, "hull: %g m^2 of 2.4", area);
    CHECK(same, "hull: heights, velocity or body");
    s.step(kDt);
    CHECK(s.hulls().empty(), "a hull without a world");
}

int main() {
    for (float cell : {0.25f, 0.125f}) { crest(false, false, cell); crest(true, false, cell); crest(true, true, cell); }
    const uint64_t one = hashWith(1);
    CHECK(one == hashWith(2) && one == hashWith(4), "threads change the result");
    std::printf("crest hash 0x%llx\n", static_cast<unsigned long long>(one));
    CHECK(one == 0x984fe8e3e0ace64cULL, "golden hash changed");
    for (float cell : {0.25f, 0.125f}) { energy(cell); rest(cell); }
    leftAlone();
    hulls();
    return finish("water3d_crest");
}
