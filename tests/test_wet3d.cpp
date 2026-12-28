// Water on bodies (d3/physics/d3/wet3d.h): counted to the unit, runs down, leans with the acceleration, dries, same bits.
#include <cmath>
#include <cstdio>
#include <cstring>

#include "d3/physics/d3/water3d.h"
#include "d3/physics/d3/wet3d.h"
#include "d3/physics/d3/world.h"
#include "check.h"

using namespace d3::phys::dim3;

namespace {
constexpr float kDt = 1.0f / 60;
const Vec3 kHalf{0.9f, 0.6f, 2.0f};

struct Rig {
    World w;
    int body;
    Wetness wet;
    Rig(double y = 10) {
        BodyDef b;
        b.type = BodyType::Kinematic;
        b.position = {0, y, 0};
        body = w.addBox(b, kHalf);
        WetDef d;
        d.body = body; d.half = kHalf;
        wet.add(d);
    }
    int64_t face(int f) const {
        const WetBody& b = wet.body(0);
        int64_t s = 0;
        for (int c = 0; c < kWetU * kWetV; ++c) s += b.film[f * kWetU * kWetV + c] + b.drops[f * kWetU * kWetV + c];
        return s;
    }
    // mean height (v, 0 at the bottom .. 1) of the water on a side face, and mean place along it (u)
    void place(int f, double& v, double& u) const {
        const WetBody& b = wet.body(0);
        double s = 0, sv = 0, su = 0;
        for (int j = 0; j < kWetV; ++j) for (int i = 0; i < kWetU; ++i) {
            const int c = f * kWetU * kWetV + j * kWetU + i;
            const double m = double(b.film[c]) + double(b.drops[c]);
            s += m; sv += m * (j + 0.5) / kWetV; su += m * (i + 0.5) / kWetU;
        }
        v = s > 0 ? sv / s : -1; u = s > 0 ? su / s : -1;
    }
    bool sound() const { const auto& s = wet.balance(); return wet.held() == s.taken + s.rained - s.dripped - s.gone; }
};

void side(Rig& r, int f, int64_t units) {   // water on the middle of a side face
    const float x = f == 0 ? kHalf.x : -kHalf.x;
    for (int i = -2; i <= 2; ++i) r.wet.land(0, {x, 0, 0.1f * float(i)}, units);
}

void runsDown() {
    Rig r;
    side(r, 0, 4000);
    double v0, u0, v1, u1;
    r.place(0, v0, u0);
    for (int i = 0; i < 120; ++i) r.wet.step(kDt, r.w, nullptr);
    r.place(0, v1, u1);
    CHECK(v1 < v0 - 0.02, "water on a door did not run down: %g -> %g", v0, v1);
    CHECK(r.sound(), "amount lost");
}

void leans() {
    // the body speeds up forwards at 6 m/s^2: the pull on it leans back by 0.6 to 1, and water on a door runs that way
    Rig a, b;
    side(a, 0, 4000); side(b, 0, 4000);
    double v0, u0;
    a.place(0, v0, u0);
    for (int i = 0; i < 60; ++i) {
        b.w.setLinearVelocity(b.body, {0, 0, 0.1f * float(i + 1)});
        a.wet.step(kDt, a.w, nullptr);
        b.wet.step(kDt, b.w, nullptr);
    }
    double va, ua, vb, ub;
    a.place(0, va, ua); b.place(0, vb, ub);
    const double along = (ua - ub) * 2 * kHalf.z, down = (v0 - vb) * 2 * kHalf.y;   // m
    CHECK(down > 0.005, "water did not run: %g m", down);
    CHECK(along > 0.3 * down && along < 0.9 * down, "it leans %g m back on %g m down, 0.6 expected", along, down);
}

void windOnTop() {
    // at speed the film on the top goes backwards
    Rig r;
    for (int i = -2; i <= 2; ++i) r.wet.land(0, {0.1f * float(i), kHalf.y, 0.5f}, 20000);
    r.w.setLinearVelocity(r.body, {0, 0, 25});
    double z0 = 0, z1 = 0;
    auto mean = [&](const Wetness& w) {
        const WetBody& b = w.body(0);
        double s = 0, m = 0;
        for (int j = 0; j < kWetV; ++j) for (int i = 0; i < kWetU; ++i) { const int c = 2 * kWetU * kWetV + j * kWetU + i; const double k = double(b.film[c]) + b.drops[c]; s += k; m += k * i; }
        return s > 0 ? m / s : -1.0;
    };
    z0 = mean(r.wet);
    for (int i = 0; i < 90; ++i) r.wet.step(kDt, r.w, nullptr);
    z1 = mean(r.wet);
    CHECK(z1 < z0 - 0.5, "wind did not push the water back on the top: %g -> %g", z0, z1);
}

void dries() {
    Rig r;
    r.wet.params.dryTime = 20;
    r.wet.rain(0, 0.00015f);
    CHECK(r.wet.held() > 0, "no rain");
    int n = 0;
    while (r.wet.held() > 0 && n < 100 * 60) { r.wet.step(kDt, r.w, nullptr); ++n; }
    const double t = n / 60.0;
    CHECK(t > 5 && t < 45, "a film of 0.15 mm with dryTime 20 s was gone after %g s", t);
    CHECK(r.sound(), "amount lost");
    CHECK(!r.wet.body(0).wet, "still marked wet");
    Rig fast; fast.wet.params.dryTime = 20; fast.wet.rain(0, 0.00015f); fast.w.setLinearVelocity(fast.body, {20, 0, 0});
    int m = 0;
    while (fast.wet.held() > 0 && m < 100 * 60) { fast.wet.step(kDt, fast.w, nullptr); ++m; }
    CHECK(m < n * 0.7, "the wind of driving does not dry faster: %d against %d steps", m, n);
}

// dipped in a pond: water goes from the pond to the body and back by drops, the account to the unit
void dipped() {
    World w;
    WaterDesc wd;
    wd.nx = wd.nz = 64; wd.cell = 0.125f;
    WaterSurface water(wd);
    water.setGround([](double, double) { return -1.0; });
    water.fill(0.0);
    BodyDef bd;
    bd.type = BodyType::Kinematic;
    bd.position = {0, -0.2, 0};
    const int body = w.addBox(bd, kHalf);
    Wetness wet;
    WetDef d; d.body = body; d.half = kHalf;
    wet.add(d);
    const int64_t before = water.volumeUnits(), inflow = water.inflowUnits();
    for (int i = 0; i < 5; ++i) wet.step(kDt, w, &water);
    const auto& s = wet.balance();
    CHECK(s.taken > 0, "nothing taken while standing in the pond");
    CHECK(water.volumeUnits() - water.inflowUnits() == before - inflow, "the water's own account is off");
    CHECK(wet.held() == s.taken + s.rained - s.dripped - s.gone, "account");
    // water lost by the pond = what the body took
    CHECK(double(before - water.volumeUnits()) * water.unitVolume() / kWetUnit == double(s.taken - s.dripped), "the pond lost %lld units, the body took %lld", static_cast<long long>(before - water.volumeUnits()), static_cast<long long>(s.taken - s.dripped));
    w.setTransform(body, {0, 3, 0}, {});
    size_t most = 0;
    for (int i = 0; i < 300; ++i) { water.step(kDt); wet.step(kDt, w, &water); most = std::max(most, water.drops().size()); }
    CHECK(s.dripped > 0, "nothing dripped from a body out of the water");
    CHECK(most > 0, "drips are no drops");
    CHECK(wet.held() == s.taken + s.rained - s.dripped - s.gone, "account after dripping");
    CHECK(water.volumeUnits() - water.inflowUnits() == before - inflow, "the water's own account is off after dripping");
}

uint64_t run() {
    Rig r;
    r.wet.rain(0, 0.0002f);
    for (int i = 0; i < 200; ++i) {
        r.w.setLinearVelocity(r.body, {3.0f * float(i % 7), 0, 10});
        r.wet.step(kDt, r.w, nullptr);
    }
    return r.wet.stateHash();
}
}  // namespace

int main() {
    runsDown();
    leans();
    windOnTop();
    dries();
    dipped();
    const uint64_t a = run(), b = run();
    CHECK(a == b, "not the same twice");
    std::printf("wet3d hash 0x%016llx\n", static_cast<unsigned long long>(a));
    uint8_t film[kWetCells], drops[kWetCells];
    Rig r; r.wet.rain(0, 0.0001f); r.wet.copy(0, film, drops);
    CHECK(drops[2 * kWetU * kWetV] > 100, "copy");
    return finish("wet3d");
}
