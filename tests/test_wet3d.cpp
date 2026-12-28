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

// Evaporation against the balance of heat of a wet face, solved for its temperature by halving: what it takes from the sun and
// the air goes into vapour, h (T - Ts) + R = h / 66 (e_s(Ts) - e). The formula is Penman's straight line through e_s.
void evaporates() {
    const auto full = [](double c) { return 610.94 * std::exp(17.625 * c / (c + 243.04)); };
    const double air[][4] = {{20, 0.5, 2.5, 500}, {20, 0.5, 2.5, 0}, {20, 0.5, 20, 0}, {30, 0.3, 2.5, 500}, {5, 0.8, 1, 0}, {35, 0.2, 10, 700}};
    for (const auto& a : air) {
        const double h = 5.7 + 3.8 * a[2], e = a[1] * full(a[0]);
        double lo = -20, hi = 90;
        for (int i = 0; i < 60; ++i) { const double m = (lo + hi) / 2; if (a[3] + h * (a[0] - m) > h / 66 * (full(m) - e)) lo = m; else hi = m; }
        const double want = h / 66 * (full(lo) - e) / 2.45e9, got = double(wetEvaporation(float(a[0] + 273.15), float(a[1]), float(a[2]), float(a[3])));
        CHECK(std::fabs(got / want - 1) < 0.15, "%g C, %g humid, %g m/s, %g W/m2: %g m/s, the balance says %g", a[0], a[1], a[2], a[3], got, want);
    }
    CHECK(wetEvaporation(293.15f, 1, 5, 0) == 0, "it dries in fog");
    // what a wet box loses in a minute is that rate times its faces
    Rig r; r.wet.params.beading = 0; r.wet.rain(0, 0.00015f);
    const auto was = r.wet.balance().gone;
    for (int i = 0; i < 3600; ++i) r.wet.step(kDt, r.w, nullptr);
    const Vec3 h = r.wet.body(0).def.half;
    const double area[3] = {4.0 * double(h.y) * double(h.z), 4.0 * double(h.x) * double(h.z), 4.0 * double(h.x) * double(h.y)};
    const double shade = double(wetEvaporation(293.15f, 0.5f, 2.5f, 0)), lit = double(wetEvaporation(293.15f, 0.5f, 2.5f, 500));
    const double want = 60 * (shade * (2 * area[0] + 2 * area[2]) + lit * area[1]), got = double(r.wet.balance().gone - was) * kWetUnit;   // rain falls on no lower face
    CHECK(got > 0.6 * want && got < 1.25 * want, "gone in a minute: %g l, by the rate %g l", got * 1000, want * 1000);
    CHECK(r.sound(), "amount lost");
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

// A film on a wall that nothing feeds thins from the top: h = sqrt(nu z / (g t)) at z below the edge (H. Jeffreys, 1930),
// from the mean speed g h^2 / 3 nu. No drops, no drying.
void thins() {
    Rig r;
    r.wet.params.beading = 0; r.wet.params.dryTime = 1e9f;
    const double area = 4 * double(kHalf.y * kHalf.z) / (kWetU * kWetV);   // of a cell
    // two walls' worth on the film: dipping needs water, so let it fall as drops too crowded to stay drops
    for (int j = 0; j < kWetV; ++j) for (int i = 0; i < kWetU; ++i)
        r.wet.land(0, {kHalf.x, (2 * (float(j) + 0.5f) / kWetV - 1) * kHalf.y, (2 * (float(i) + 0.5f) / kWetU - 1) * kHalf.z}, int64_t(0.0004 * area / kWetUnit));
    const WetBody& b = r.wet.body(0);
    for (int i = 0; i < 20 * 60; ++i) r.wet.step(kDt, r.w, nullptr);
    const double t = 20;
    for (int j = 1; j < kWetV - 1; ++j) {
        double h = 0;
        for (int i = 0; i < kWetU; ++i) h += double(b.film[j * kWetU + i]) * kWetUnit / area / kWetU;
        // the flow out of a cell is that of its lower rim
        const double z = 2 * double(kHalf.y) * (kWetV - j) / kWetV, want = std::sqrt(1e-6 * z / (9.81 * t));
        CHECK(h > 0.75 * want && h < 1.3 * want, "film at %g m below the top after 20 s: %g mm, %g by the formula", z, h * 1e3, want * 1e3);
    }
    CHECK(r.sound(), "amount lost");
}

// The largest drop that a wall holds: its weight along the wall and the line round it, each reckoned here from the cap itself.
void holds() {
    const double R = double(wetHeldRadius(9.81f, 0.45f)), th = 70 * 3.14159265 / 180, c = std::cos(th), s = std::sin(th);
    const double volume = 3.14159265 * R * R * R * (2 - 3 * c + c * c * c) / (3 * s * s * s);
    const double weight = 998 * 9.81 * volume, line = 2 * R * 0.0728 * 0.45;
    CHECK(std::fabs(weight / line - 1) < 0.03, "weight %g N, held by %g N", weight, line);
    CHECK(R > 0.0015 && R < 0.003, "radius %g mm", R * 1e3);
}

// Drops on a wall: the large ones run down and leave trails that end where the drop is; what stays is under the size that holds.
void runs() {
    Rig r;
    r.wet.params.dryTime = 1e9f;
    for (int j = 4; j < kWetV; ++j) for (int i = 0; i < kWetU; ++i)
        r.wet.land(0, {kHalf.x, (2 * (float(j) + 0.5f) / kWetV - 1) * kHalf.y, (2 * (float(i) + 0.5f) / kWetU - 1) * kHalf.z}, 3000);
    const WetBody& b = r.wet.body(0);
    int seen = 0, heads = 0;
    double fastest = 0;
    bool upwards = false;
    float last[kWetRunners];
    for (float& l : last) l = -1;
    for (int n = 0; n < 5 * 60; ++n) {
        r.wet.step(kDt, r.w, nullptr);
        for (int i = 0; i < kWetRunners; ++i) {
            const WetRunner& d = b.runners[i];
            if (d.face != 0) { last[i] = -1; continue; }
            upwards = upwards || (last[i] >= 0 && d.l > last[i]);
            last[i] = d.still == 0 ? d.l : -1; ++seen;
            fastest = std::max(fastest, double(d.speed));
        }
    }
    const uint8_t* t = r.wet.trail(0);
    int trail = 0;
    for (int k = 0; k < kWetTrailBytes; k += 4) { trail += t[k + 2] > 0; heads += t[k + 3] > 0; }
    int run = 0;
    for (const WetRunner& d : b.runners) run += d.face >= 0;
    CHECK(seen > 100 && trail > 50, "no drops ran: %d, trail cells %d", seen, trail);
    CHECK(heads >= run / 2 && run > 0, "%d drops run, %d heads in the map", run, heads);
    CHECK(fastest > 0.02 && fastest < 0.9, "drops run at %g m/s", fastest);
    CHECK(!upwards, "a drop ran up the wall");
    CHECK(r.sound(), "amount lost");
    double v0, u0;
    r.place(0, v0, u0);
    CHECK(v0 < 0.72, "the water stays where it fell: %g", v0);
}

// The surface behind the map: a wedge on a box, its slope and its place, and the wind drives drops up it.
void slopes() {
    World w;
    BodyDef bd; bd.type = BodyType::Kinematic; bd.position = {5, 3, -7}; bd.rotation = {0, std::sin(0.4f), 0, std::cos(0.4f)};
    const Vec3 wedge[] = {{-0.8f, 0, 1}, {0.8f, 0, 1}, {-0.8f, 0, -1}, {0.8f, 0, -1}, {-0.8f, 1, -1}, {0.8f, 1, -1}};
    const int body = w.addHull(bd, buildHull(wedge, 6));
    Wetness wet;
    const WetDef box = Wetness::around(w, body);
    CHECK(std::fabs(box.half.y - 0.5f) < 1e-3f && std::fabs(box.centre.y - 0.5f - w.position(body).y + bd.position.y) < 1.0f, "box %g %g", box.half.y, box.centre.y);
    wet.add(box);
    wet.fit(0, w);
    const WetBody& b = wet.body(0);
    const int c = 2 * kWetU * kWetV + 4 * kWetU + 8;   // the top, in the middle
    CHECK(std::fabs(b.normal[c].y - std::sqrt(0.8f)) < 0.01f && std::fabs(b.normal[c].z - std::sqrt(0.2f)) < 0.01f, "slope %g %g", b.normal[c].y, b.normal[c].z);
    for (int k = 0; k < 2; ++k) {
        Wetness q = wet;
        q.params.dryTime = 1e9f;
        for (int i = -2; i <= 2; ++i) { const float z = 0.1f * float(i); q.land(0, {0, 0.5f - 0.5f * z, z}, 20000); }   // the middle of the slope
        w.setLinearVelocity(body, rotate(bd.rotation, Vec3{0, 0, k ? 30.0f : 0.0f}));
        auto mean = [&] { double s = 0, m = 0; for (int i = 0; i < kWetU * kWetV; ++i) { const int e = 2 * kWetU * kWetV + i; const double n = double(q.body(0).film[e]) + q.body(0).drops[e]; s += n; m += n * (i % kWetU); } return m / s; };
        const double z0 = mean();
        for (int i = 0; i < 90; ++i) q.step(kDt, w, nullptr);
        const double z1 = mean();
        CHECK(k ? z1 < z0 - 0.3 : z1 > z0 + 0.3, "on a slope at %d m/s: from %g to %g", k * 30, z0, z1);
    }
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
    dries(); evaporates();
    dipped();
    thins();
    holds();
    runs();
    slopes();
    const uint64_t a = run(), b = run();
    CHECK(a == b, "not the same twice");
    std::printf("wet3d hash 0x%016llx\n", static_cast<unsigned long long>(a));
    uint8_t film[kWetCells], drops[kWetCells];
    Rig r; r.wet.rain(0, 0.0001f); r.wet.copy(0, film, drops);
    CHECK(drops[2 * kWetU * kWetV] > 100, "copy");
    return finish("wet3d");
}
