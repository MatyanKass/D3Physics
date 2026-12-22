// Fire in the 3D environment. Nothing here is scripted: flames go out because oxygen runs out, a
// lean cloud does not burn, a mixed cloud goes off with a bang. Compared with heat balances done by
// hand, with tables, and in the kinetic mode with an integration in tiny steps written separately.
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

#include "check.h"
#include "d3/physics/d3/environment.h"

using namespace d3;
using namespace d3::phys::dim3;

static const float kDt = 1.0f / 60;
static const double R = 8.314462618;

static double worstAtoms(const EnvTotals& a, const EnvTotals& b) {
    double w = 0;
    for (size_t i = 0; i < a.atoms.size(); ++i) w = std::max(w, std::fabs(a.atoms[i] - b.atoms[i]));
    return w;
}
static uint8_t foam(Environment& e) { return uint8_t(e.addMaterial({"foam", 0.0f, 100, 1000, 0.0f, 0, 0, 0, 0, {}})); }
static void room(Environment& e, DVec3 lo, DVec3 hi) {
    const double h = double(e.params.cellSize);
    e.setSolid({lo.x - h, lo.y - h, lo.z - h}, {hi.x + h, hi.y + h, hi.z + h}, foam(e));
    e.setSolid(lo, hi, 0);
    e.keepActive(lo, hi);
}
template <class F> static void eachCell(double h, DVec3 lo, DVec3 hi, F&& f) {
    for (double z = lo.z + 0.5 * h; z < hi.z; z += h) for (double y = lo.y + 0.5 * h; y < hi.y; y += h) for (double x = lo.x + 0.5 * h; x < hi.x; x += h) f(DVec3{x, y, z});
}
// Fuel until it makes up the share x of the molecules.
static double premix(Environment& e, DVec3 lo, DVec3 hi, const char* fuel, double x) {
    const double h = double(e.params.cellSize), n = 101325 / (R * 293.15) * h * h * h * x / (1 - x);
    double sum = 0;
    eachCell(h, lo, hi, [&](const DVec3& p) { e.addGas(p, 0, fuel, n, 293.15f); sum += n; });
    return sum;
}

// Enthalpies from the heat capacities of the set, added up here once more.
struct Gas { double n, cp, slope; };
static double heatUp(const std::vector<Gas>& g, double T0, double T1, bool constantVolume) {
    double s = 0;
    auto up = [](const Gas& x, double T) { const double t = T - 298.15; return t * (x.cp + 0.5 * x.slope * t); };
    for (const Gas& x : g) s += x.n * (up(x, T1) - up(x, T0) - (constantVolume ? R * (T1 - T0) : 0));
    return s;
}
static double flameTemperature(const std::vector<Gas>& products, double heat, bool constantVolume) {
    double lo = 300, hi = 6000;
    for (int i = 0; i < 60; ++i) { const double T = 0.5 * (lo + hi); (heatUp(products, 293.15, T, constantVolume) < heat ? lo : hi) = T; }
    return lo;
}

static void adiabatic() {
    // CH4 + 2 (O2 + 3.773 N2), burned completely; without soot and CO, which are side roads
    std::string text = chem::Chemistry::extendedText();
    for (const char* line : {"reaction CH4 + O2 -> soot", "reaction 2 CH4 + 3 O2 -> 2 CO"}) text.insert(text.find(line), "#");
    chem::Chemistry c;
    CHECK(c.load(text), "the set without side roads does not load");
    const double N2 = 2 * 0.7905 / 0.2095;
    const std::vector<Gas> burnt{{1, 37.13, 0.01951}, {2, 33.59, 0.01079}, {N2, 29.12, 0.00454}};
    const double heat = 802.3e3, Tp = flameTemperature(burnt, heat, false), Tv = flameTemperature(burnt, heat, true);
    {
        EnvParams p;
        p.radiantShare = 0;
        Environment e(p, c);
        room(e, {0, 0, 0}, {2, 2, 2});
        const double x = 0.2095 / 2 / (1 + 0.2095 / 2);
        premix(e, {0, 0, 0}, {2, 2, 2}, "CH4", x);
        const EnvTotals t0 = e.totals();
        e.ignite({1, 1, 1}, 0.3f);
        double peak = 0;
        for (int i = 0; i < 300; ++i) { e.step(kDt); peak = std::max(peak, double(e.stats().maxOverpressure)); }
        double mean = 0;
        int n = 0;
        eachCell(0.25, {0, 0, 0}, {2, 2, 2}, [&](const DVec3& q) { mean += 1 / double(e.at(q).temperature); ++n; });
        mean = n / mean;
        // a few pockets keep their fuel for want of oxygen beside it: balance what did burn. The fuel
        // was pushed into a full room and brought its flow work along.
        const double done = e.moles("CO2") / (e.moles("CO2") + e.moles("CH4"));
        const std::vector<Gas> after{{done, 37.13, 0.01951}, {2 * done, 33.59, 0.01079}, {N2, 29.12, 0.00454}, {1 - done, 35.64, 0.0434}, {2 * (1 - done), 29.38, 0.00634}};
        const double want = flameTemperature(after, heat * done + R * 293.15, true);
        CHECK(done > 0.97, "only %g burned", done);
        const EnvTotals t1 = e.totals();
        std::printf("closed room of stoichiometric methane: %.0f K, by hand %.0f K; peak %.2f bar over\n", mean, want, peak / 1e5);
        CHECK(std::fabs(mean - want) < 0.005 * want, "%g K against %g K", mean, want);
        CHECK(worstAtoms(t0, t1) == 0, "atoms %g", worstAtoms(t0, t1));
        CHECK(std::fabs(t1.energy - t0.energy) < 5, "energy drifts by %g J of %g", t1.energy - t0.energy, t1.gasEnergy);
        CHECK(peak > 6e5 && peak < 1.1e6, "peak pressure %g Pa; closed vessels reach 7 to 8 bar over", peak);
    }
    double hot[2] = {};
    for (int fine = 0; fine < 2; ++fine) {  // free cloud: burns at constant pressure
        EnvParams p;
        p.radiantShare = 0;
        p.cellSize = 0.1f;
        Environment e(p, c);
        premix(e, {-0.8, -0.8, -0.8}, {0.8, 0.8, 0.8}, "CH4", 0.2095 / 2 / (1 + 0.2095 / 2));
        for (int i = 0; i < 6; ++i) e.step(kDt);  // the gas that was added needs room
        e.ignite({0, 0, 0}, 0.15f);
        for (int i = 0; i < (fine ? 120 : 30); ++i) { e.step(fine ? kDt / 4 : kDt); hot[fine] = std::max(hot[fine], double(e.at({0.05, 0.05, 0.05}).temperature)); }
    }
    std::printf("free cloud: %.0f K in the middle with ticks of 1/240 s, %.0f K with 1/60 s; complete combustion %.0f K, table with dissociation 2226 K; constant volume %.0f K\n", hot[1], hot[0], Tp, Tv);
    CHECK(std::fabs(hot[1] - Tp) < 0.04 * Tp, "flame %g K, by hand %g K", hot[1], Tp);
    CHECK(std::fabs(hot[1] - 2226) < 0.04 * 2226, "flame %g K, table 2226 K", hot[1]);
    // in a long tick a cell burns first and expands afterwards: colder, as stated in environment.h
    CHECK(hot[0] < Tp && hot[0] > 0.88 * Tp, "flame %g K with long ticks", hot[0]);
}

// Methane burns between 5 and 15 % in air. The model only knows the critical flame temperature. A flame
// does not run through a leaner cloud; a pilot flame once lit keeps eating what drifts through it, so
// some of a lean cloud is lost in 3 s.
static void limits() {
    double burnt[7];
    const double share[7] = {0.03, 0.045, 0.065, 0.08, 0.095, 0.13, 0.30};
    for (int k = 0; k < 7; ++k) {
        Environment e;
        room(e, {0, 0, 0}, {2, 2, 2});
        const double n = premix(e, {0, 0, 0}, {2, 2, 2}, "CH4", share[k]);
        for (int i = 0; i < 180; ++i) { if (i < 5) e.ignite({1, 0.6, 1}, 0.3f); e.step(kDt); }
        burnt[k] = 1 - e.moles("CH4") / n;
        std::printf("  %.1f %% methane: %.0f %% of it burned\n", share[k] * 100, burnt[k] * 100);
    }
    CHECK(burnt[0] < 0.25 && burnt[1] < 0.5, "a lean cloud burned: %g, %g", burnt[0], burnt[1]);
    CHECK(burnt[2] > 0.95 && burnt[3] > 0.95 && burnt[4] > 0.9, "a good cloud did not burn: %g, %g, %g", burnt[2], burnt[3], burnt[4]);
    CHECK(burnt[6] < 0.1, "a rich cloud burned: %g", burnt[6]);
}

// A burner in a closed room with cold copper walls: burns until the oxygen is too thin. Every mole
// is accounted for. A flame that has to heat its own mixture (33.5 J/(mol K) with the numbers of the
// set) to 1780 K with 401 kJ per mole of oxygen needs (1780 - T) 33.5 / 401000 of oxygen at least.
static void sealedRoomFire() {
    Environment e;
    e.setSolid({-0.25, -0.25, -0.25}, {2.25, 2.25, 2.25}, kEnvCopper);
    e.setSolid({0, 0, 0}, {2, 2, 2}, 0);
    e.keepActive({0, 0, 0}, {2, 2, 2});
    const double O0 = e.moles("O2");
    EnvSource s;
    s.position = {1, 0.4, 1};
    s.radius = 0.3f;
    s.gas = "CH4";
    s.moles = 0.2f;  // 160 kW
    const int id = e.addSource(s);
    const EnvTotals t0 = e.totals();
    double given = 0, diedAt = 0, oxygen = 0, limit = 0, power = 0;
    float most = 0;
    for (int i = 0; i < 60 * 130; ++i) {
        if (i < 60) e.ignite({1, 0.6, 1}, 0.3f);
        if (i == 60 * 120) e.removeSource(id);
        if (i < 60 * 120) given += 0.2 / 60;
        e.step(kDt);
        most = std::max(most, e.stats().heatRelease);
        power += (double(e.stats().heatRelease) - power) / 120;  // mean of about 2 s
        if (diedAt == 0 && i > 60 * 20 && power < 80e3) {
            double T = 0;
            eachCell(0.25, {0, 0, 0}, {2, 2, 2}, [&](const DVec3& p) { T += 1 / double(e.at(p).temperature); });
            T = 512 / T;
            diedAt = i / 60.0;
            oxygen = e.moles("O2") / (e.moles("O2") + e.moles("N2") + e.moles("CO2") + e.moles("CO") + e.moles("H2O") + e.moles("CH4"));
            limit = (1780 - T) * 33.5 / 401e3;
        }
    }
    const EnvTotals t1 = e.totals();
    const double CO2 = e.moles("CO2"), CO = e.moles("CO"), soot = e.moles("soot"), O2 = e.moles("O2"), H2O = e.moles("H2O"), CH4 = e.moles("CH4");
    std::printf("closed room, 160 kW burner: at most %.0f kW, falls to half after %.1f s at %.1f %% oxygen, by hand %.1f %%; CO2 %.2f CO %.3f soot %.3f H2O %.2f mol, %.2f mol of methane left\n", double(most) / 1000, diedAt, oxygen * 100, limit * 100, CO2, CO, soot, H2O, CH4);
    CHECK(most > 80e3f && most < 400e3f, "%g W", double(most));
    CHECK(diedAt > 20 && diedAt < 118, "the fire never starves: %g s", diedAt);
    CHECK(std::fabs(oxygen - limit) < 0.012, "it starves at %g oxygen, by hand %g", oxygen, limit);
    CHECK(std::fabs(CO2 + CO + soot + CH4 - given) < 1e-3, "carbon: %g of %g", CO2 + CO + soot + CH4, given);
    CHECK(std::fabs(2 * CO2 + CO + H2O + 2 * O2 - 2 * O0) < 1e-3, "oxygen: %g of %g", 2 * CO2 + CO + H2O + 2 * O2, 2 * O0);
    CHECK(std::fabs(H2O + 2 * CH4 - 2 * given) < 1e-3, "hydrogen: %g of %g", H2O + 2 * CH4, 2 * given);
    CHECK(worstAtoms(t0, t1) == 0, "atoms %g", worstAtoms(t0, t1));
    CHECK(std::fabs(t1.energy - t0.energy) < 5, "energy drifts by %g J", t1.energy - t0.energy);
    CHECK(soot > 0 && CO > 0 && soot + CO < 0.35 * CO2, "side products: soot %g CO %g", soot, CO);
    // what the smoke hides: mass times cross section over the way
    double sum = 0;
    eachCell(0.25, {0, 1, 1}, {2, 1.25, 1.25}, [&](const DVec3& p) { sum += double(e.at(p).extinction) * 0.25; });
    const double depth = double(e.opticalDepth({0, 1.1, 1.1}, {2, 1.1, 1.1}));
    CHECK(std::fabs(depth - sum) < 0.02 * sum && depth > 1, "optical depth %g, summed %g", depth, sum);
}

// The same methane as a mixed cloud and as a jet: bang against flame, from the same laws.
static void bangOrBurn() {
    double peak[2];
    bool boom[2] = {false, false};
    for (int k = 0; k < 2; ++k) {
        Environment e;
        e.setSolid({-2.25, -0.25, -2.25}, {2.25, 2.25, 2.25}, foam(e));
        e.setSolid({-2, 0, -2}, {2, 2, 2}, 0);
        e.setSolid({-0.5, 0, 2}, {0.5, 2, 2.25}, 0);  // a doorway
        e.keepActive({-2, 0, -2}, {2, 2, 2});
        double fuel = 0;
        if (k == 0) {
            fuel = premix(e, {-1, 0, -1}, {1, 2, 1}, "CH4", 0.09);
            for (int i = 0; i < 40; ++i) e.step(kDt);  // the filling was a bang of its own
        }
        EnvSource s;
        s.position = {0, 0.3, 0};
        s.gas = "CH4";
        s.moles = 1.0f;
        if (k == 1) e.addSource(s);
        peak[k] = 0;
        for (int i = 0; i < 180; ++i) {
            if (i < 20) e.ignite({0, 0.6, 0}, 0.3f);
            e.step(kDt);
            if (i > 2) peak[k] = std::max(peak[k], double(e.stats().maxOverpressure));
            for (const EnvEvent& v : e.events()) boom[k] = boom[k] || v.kind == EnvEvent::Boom;
        }
        (void)fuel;
    }
    std::printf("methane in a room with a doorway: mixed first %.0f Pa, from a jet %.0f Pa\n", peak[0], peak[1]);
    CHECK(peak[0] > 1000 && peak[0] > 10 * peak[1], "bang %g Pa, burner %g Pa", peak[0], peak[1]);
    CHECK(boom[0] && !boom[1], "boom events %d %d", boom[0], boom[1]);
}

// The front crosses a mixed cloud at the table speed S through the gas. In a duct whose near end is
// shut the burnt gas, E times larger, has nowhere to go but forward: the front moves at E S over the
// ground. With both ends open most of the burnt gas leaves behind. In both the heat says how much
// mixture is eaten per second and m^2, and that is S again (a third too little with 4 cells across).
static void frontSpeed() {
    double v[2][2], eaten[2][2], E = 0;
    for (int shut = 0; shut < 2; ++shut)
        for (int k = 0; k < 2; ++k) {
            EnvParams p;
            p.cellSize = k ? 0.125f : 0.25f;
            p.gravity = {0, 0, 0};
            Environment e(p);
            const double h = double(p.cellSize);
            e.setSolid({-h, -h, -h}, {8, 1 + h, 1 + h}, foam(e));
            e.setSolid({0, 0, 0}, {8, 1, 1}, 0);
            if (!shut) e.setSolid({-h, 0, 0}, {0, 1, 1}, 0);
            e.keepActive({0, 0, 0}, {8, 1, 1});
            premix(e, {0, 0, 0}, {8, 1, 1}, "CH4", 0.09);
            for (int i = 0; i < 180; ++i) e.step(kDt);  // the filling makes a wind: let it settle
            const float dt = k ? 1.0f / 240 : 1.0f / 120;  // the front crosses at most one cell per tick
            for (double y = 0.5 * h; y < 1; y += h) for (double z = 0.5 * h; z < 1; z += h) e.ignite({0.5 * h, y, z}, 0);
            double t1 = 0, t2 = 0, heat = 0;
            const double fuel = e.moles("CH4") / 8;  // mol/m^3
            for (int i = 0; i < 800 && t2 == 0; ++i) {
                e.step(dt);
                if (t1 > 0) heat += double(e.stats().heatRelease) * double(dt);
                if (t1 == 0 && e.at({1.05, 0.55, 0.55}).temperature > 1000) t1 = i * double(dt);
                if (e.at({5.05, 0.55, 0.55}).temperature > 1000) t2 = i * double(dt);
            }
            E = double(e.at({2, 0.55, 0.55}).temperature) / 293;
            v[shut][k] = t2 > t1 ? 4 / (t2 - t1) : 0;
            eaten[shut][k] = t2 > t1 ? heat / 802.3e3 / fuel / (t2 - t1) : 0;
        }
    std::printf("flame front, S = 4 m/s, E = %.1f: duct open %.1f and %.1f m/s with cells of 0.25 and 0.125 m, near end shut %.1f and %.1f m/s (E S = %.1f)\n", E, v[0][0], v[0][1], v[1][0], v[1][1], 4 * E);
    std::printf("  mixture eaten: %.2f %.2f %.2f %.2f m/s\n", eaten[0][0], eaten[0][1], eaten[1][0], eaten[1][1]);
    for (int k = 0; k < 2; ++k) {
        for (int shut = 0; shut < 2; ++shut) CHECK(std::fabs(eaten[shut][k] - 4) < (k ? 0.8 : 1.4), "mixture eaten at %g m/s, expected 4", eaten[shut][k]);
        CHECK(v[1][k] > 1.2 * v[0][k] && v[1][k] < 1.1 * 4 * E && v[1][k] > 0.65 * 4 * E, "shut end: %g m/s, open %g, expected %g", v[1][k], v[0][k], 4 * E);
    }
}

// Wood. One thick slab does not go on by itself, two that face each other do (as any hearth shows);
// the fire climbs faster than it creeps sideways, and dies under water.
static void woodFire() {
    enum { kAlone, kFacing, kWater };
    double late[3] = {}, up = 0, beside = 0;
    int crackles = 0, wet = 0;
    for (int k = 0; k < 3; ++k) {
        EnvParams p;
        p.maxBricks = 24;
        Environment e(p);
        e.setSolid({-0.5, -0.25, -1}, {1.5, 0, 1}, kEnvStone);
        e.setSolid({0.25, 0, -0.75}, {0.5, 1.75, 0.75}, kEnvWood);
        if (k != kAlone) e.setSolid({0.75, 0, -0.75}, {1, 1.75, 0.75}, kEnvWood);
        const EnvTotals t0 = e.totals();
        const int seconds = k == kFacing ? 45 : 30;
        for (int i = 0; i < 60 * seconds; ++i) {
            if (i < 300) e.ignite({0.62, 0.2, 0}, 0.3f);
            if (k == kWater && i > 60 * 12 && i < 60 * 16) e.spray({0.62, 1.0, 0}, 0.5f, 0.03);  // 1.8 kg/s
            e.step(kDt);
            for (const EnvEvent& v : e.events()) crackles += v.kind == EnvEvent::Crackle;
            if (i >= 60 * (seconds - 4)) late[k] += double(e.stats().heatRelease) / 240;
        }
        if (k == kFacing) { up = double(e.surfaceTemperature({0.4, 0.4, 0.1})); beside = double(e.surfaceTemperature({0.4, 0.1, 0.4})); }
        if (k == kWater) wet = e.solidMoles({0.4, 0.4, 0.1}, "water") > 0;
        const EnvTotals t1 = e.totals();
        CHECK(worstAtoms(t0, t1) < 1e-8, "case %d: atoms %g", k, worstAtoms(t0, t1));
        CHECK(std::fabs(t1.energy - t0.energy) < 1e-6 * std::fabs(t1.addedEnergy) + 20, "case %d: energy drifts by %g J", k, t1.energy - t0.energy);
    }
    std::printf("wood: one slab %.2f kW at the end, two facing %.1f kW, after water %.2f kW; surface above the fire %.0f K, beside it %.0f K; %d crackles\n", late[0] / 1000, late[1] / 1000, late[2] / 1000, up, beside, crackles);
    CHECK(late[kAlone] < 0.1 * late[kFacing], "one slab burns on: %g W", late[kAlone]);
    CHECK(late[kFacing] > 10e3, "two slabs do not: %g W", late[kFacing]);
    CHECK(late[kWater] < 0.02 * late[kFacing] && wet, "water does not put it out: %g W", late[kWater]);
    CHECK(up > beside + 50, "above %g K, beside %g K", up, beside);
    CHECK(crackles > 0, "burning wood is silent");
}

// Propellant bursts, thermic mix glows without air, petrol burns off its surface, iron rusts by its law.
static void otherMatter() {
    // the same 16 kg in the open and in a steel box with a hole: hiss against bang. By hand: 7 kg/s of gas
    // of 1700 K leave through 1/16 m^2 at 330 m/s, for which 1/2 rho v^2 = 18 kPa are needed
    double peak[2] = {}, T = 0;
    for (int k = 0; k < 2; ++k) {
        EnvParams p;
        p.maxBricks = 32;
        Environment e(p);
        if (k) {
            e.setSolid({-0.75, -0.75, -0.75}, {1, 1, 1}, kEnvSteel);
            e.setSolid({-0.5, -0.5, -0.5}, {0.75, 0.75, 0.75}, 0);
            e.setSolid({0, 0.75, 0}, {0.25, 1, 0.25}, 0);
        }
        e.setSolid({0, 0, 0}, {0.25, 0.25, 0.25}, kEnvPropellant);
        const EnvTotals t0 = e.totals();
        e.ignite({0.1, 0.1, 0.1}, 0);
        bool boom = false, gone = false;
        for (int i = 0; i < 600; ++i) {
            e.step(kDt);
            peak[k] = std::max(peak[k], double(e.stats().maxOverpressure));
            for (const EnvEvent& v : e.events()) { boom = boom || v.kind == EnvEvent::Boom; gone = gone || v.kind == EnvEvent::Consumed; }
        }
        CHECK(gone && e.solidAt({0.1, 0.1, 0.1}) == 0, "propellant is left");
        CHECK(boom == (k == 1), "case %d: boom %d", k, boom);
        CHECK(worstAtoms(t0, e.totals()) < 1e-6, "atoms %g", worstAtoms(t0, e.totals()));
        CHECK(std::fabs(e.totals().energy - t0.energy) < 100, "energy drifts by %g J of 47 MJ", e.totals().energy - t0.energy);
    }
    {
        Environment e;
        e.setSolid({0, 0, 0}, {0.25, 0.25, 0.25}, kEnvThermic);
        const EnvTotals t0 = e.totals();
        e.addHeat({0.1, 0.1, 0.1}, 0, 0.015625 * 2000 * 1270 * 800);
        for (int i = 0; i < 480; ++i) { e.step(kDt); T = std::max(T, double(e.surfaceTemperature({0.1, 0.1, 0.1}))); }
        CHECK(e.solidMoles({0.1, 0.1, 0.1}, "alumina") > 50, "alumina %g", e.solidMoles({0.1, 0.1, 0.1}, "alumina"));
        CHECK(std::fabs(e.totals().energy - t0.energy) < 50, "energy drifts by %g J", e.totals().energy - t0.energy);
    }
    double power = 0;
    {
        Environment e;
        e.setSolid({-0.25, -0.25, -0.25}, {1.25, 0.25, 1.25}, kEnvStone);
        e.setSolid({0, 0, 0}, {1, 0.25, 1}, kEnvPetrol);
        for (int i = 0; i < 60 * 15; ++i) { if (i < 90) e.ignite({0.5, 0.4, 0.5}, 0.4f); e.step(kDt); if (i >= 60 * 12) power += double(e.stats().heatRelease) / 180; }
    }
    double rust = 0, want = 0;
    {
        Environment e;
        e.keepActive({0, 0, 0}, {2, 2, 2});
        e.setSolid({1, 0.5, 0.5}, {1.25, 1.5, 1.5}, kEnvIron);
        for (int i = 0; i < 10000; ++i) e.step(0.1f);
        for (double y = 0.625; y < 1.5; y += 0.25) for (double z = 0.625; z < 1.5; z += 0.25) rust += e.solidMoles({1.1, y, z}, "rust");
        const double c = 0.2095 * 101325 / (R * 293.15);  // 4 Fe + 3 O2 -> 2 rust, first order in O2, on a plate of 3 m^2
        want = 2 * 2.1e-5 * std::exp(-20000 / (R * 293.15)) * c * 3 * 1000;
    }
    std::printf("propellant %.2f kPa in the open, %.0f kPa in a box; thermic mix %.0f K; 1 m^2 of petrol %.0f kW; 3 m^2 of iron after 1000 s: %.4g mol rust, by its law %.4g\n", peak[0] / 1000, peak[1] / 1000, T, power / 1000, rust, want);
    CHECK(peak[0] < 1000 && peak[1] > 9e3 && peak[1] < 36e3, "propellant: %g Pa in the open, %g Pa in a box", peak[0], peak[1]);
    CHECK(T > 2300 && T < 4000, "thermic mix reaches %g K; its iron boils at 3130 K, the skin of the model overshoots", T);
    CHECK(power > 300e3 && power < 4e6, "petrol pool of 1 m^2: %g W; tables say 1.5 to 2.4 MW", power);
    CHECK(std::fabs(rust - want) < 0.15 * want, "rust %g mol, by its law %g", rust, want);
}

// Hydrogen out of water by Faraday's law, and back with a flame; a leaf in a glass box.
static void gasesByHand() {
    Environment e;
    room(e, {0, 0, 0}, {2, 2, 2});
    const int pond = e.addMaterial({"pond", 0.6f, 1000, 4186, 0.9f, 0, 0, 0, 0, {{"water", 1}}});
    CHECK(pond > 0, "pond");
    e.setSolid({0.75, 0, 0.75}, {1.25, 0.25, 1.25}, uint8_t(pond));
    const EnvTotals t0 = e.totals();
    double H2 = 0;
    for (int i = 0; i < 100; ++i) H2 += e.electrolyse({0.8, 0.1, 0.8}, 19297.066424, 2);  // 0.2 F: 0.1 mol of H2
    CHECK(std::fabs(H2 - 10) < 0.01 && std::fabs(e.moles("H2") - H2) < 1e-9, "Faraday: 10 mol, got %g, in the air %g", H2, e.moles("H2"));
    CHECK(worstAtoms(t0, e.totals()) < 1e-9, "atoms %g", worstAtoms(t0, e.totals()));
    CHECK(std::fabs(e.totals().energy - t0.energy) < 5, "electric work is missing: %g J", e.totals().energy - t0.energy);
    for (int i = 0; i < 300; ++i) { if (i > 60 && i < 90) e.ignite({0.9, 0.6, 0.9}, 0.6f); e.step(kDt); }
    CHECK(e.moles("H2") < 0.5, "%g mol of hydrogen are left", e.moles("H2"));
    CHECK(worstAtoms(t0, e.totals()) < 1e-9, "atoms %g", worstAtoms(t0, e.totals()));

    Environment g;
    room(g, {0, 0, 0}, {2, 2, 2});
    g.addGas({1, 1, 1}, 0.5f, "CO2", 5);
    g.addGas({1, 1, 1}, 0.5f, "H2O", 5);
    const EnvTotals s0 = g.totals();
    const double O2 = g.moles("O2"), sugar = g.photosynthesise({1.1, 1.1, 1.1}, 1e6, 0.05);
    CHECK(sugar > 0 && std::fabs(g.moles("O2") - O2 - 6 * sugar) < 1e-9 && std::fabs(5 - g.moles("CO2") - 6 * sugar) < 1e-3, "leaf: %g mol sugar, O2 +%g", sugar, g.moles("O2") - O2);
    CHECK(worstAtoms(s0, g.totals()) < 1e-9 && std::fabs(g.totals().energy - s0.energy) < 5, "leaf: atoms %g, energy %g", worstAtoms(s0, g.totals()), g.totals().energy - s0.energy);
}

// The kinetic mode against the same laws integrated by hand in steps of a microsecond, in doubles,
// from the numbers of the table: constant volume, no walls, no flow. The hot gas reacts in 0.1
// microseconds, so the reference picks its own steps: 1 % of the fastest change.
struct Reference {
    const chem::Chemistry& c;
    std::vector<double> n;  // mol/m^3 by substance
    double T;
    std::vector<char> over = {};  // reactions that have run out of something at the start of a step
    void rates(const std::vector<double>& x, double TT, std::vector<double>& w, double gone) {
        w.assign(size_t(c.reactionCount()), 0.0);
        const bool first = gone > 0;
        if (first) over.assign(w.size(), 0);
        for (int r = 0; r < c.reactionCount(); ++r) {
            const chem::Reaction& q = c.reaction(r);
            bool gas = q.kinetic && q.A > 0 && !q.surface;
            for (const auto& p : q.reactants) gas = gas && (c.substance(p.first).phase == chem::Phase::Gas || c.substance(p.first).name == "soot");
            if (!gas) continue;
            double k = q.A * std::exp(-q.Ea / (R * TT));
            for (const auto& p : q.reactants) if (x[size_t(p.first)] <= gone) { if (first) over[size_t(r)] = 1; }
            for (const auto& o : q.orders) k *= std::pow(std::max(x[size_t(o.first)], o.second < 0 ? 0.01 : 0.0), o.second);
            w[size_t(r)] = over[size_t(r)] ? 0 : k;
        }
    }
    void slope(const std::vector<double>& x, double TT, std::vector<double>& dx, double& dT, double gone) {
        std::vector<double> w;
        rates(x, TT, w, gone);
        dx.assign(x.size(), 0.0);
        double cv = 0, q = 0;
        const double t = TT - 298.15;
        for (int r = 0; r < c.reactionCount(); ++r) {
            if (w[size_t(r)] == 0) continue;
            for (const auto& p : c.reaction(r).reactants) dx[size_t(p.first)] -= w[size_t(r)] * p.second;
            for (const auto& p : c.reaction(r).products) dx[size_t(p.first)] += w[size_t(r)] * p.second;
        }
        for (size_t s = 0; s < x.size(); ++s) {
            const chem::Substance& u = c.substance(int(s));
            const double g = u.phase == chem::Phase::Gas ? R : 0;
            cv += x[s] * (u.cp + u.cpSlope * t - g);
            q -= dx[s] * (u.hf + t * (u.cp + 0.5 * u.cpSlope * t) - g * TT);
        }
        dT = q / cv;
    }
    // midpoint rule; returns after how long T first passed `mark`, or -1
    double advance(double dt, double mark) {
        double passed = -1, t = 0;
        std::vector<double> d, m = n, w;
        while (t < dt) {
            double dT;
            slope(n, T, d, dT, 1e-6);  // a trace is as good as nothing
            double fast = std::fabs(dT) * 2e4 / (T * T);
            for (size_t s = 0; s < n.size(); ++s) if (d[s] < 0) fast = std::max(fast, -d[s] / n[s]);
            const double hh = std::min(dt - t, std::max(0.01 / (fast + 1e-9), 1e-12));
            for (size_t s = 0; s < n.size(); ++s) m[s] = n[s] + 0.5 * hh * d[s];
            slope(m, T + 0.5 * hh * dT, d, dT, 0);
            for (size_t s = 0; s < n.size(); ++s) n[s] = std::max(0.0, n[s] + hh * d[s]);
            T += hh * dT;
            t = dt - t - hh < 1e-13 ? dt : t + hh;
            if (passed < 0 && T > mark) passed = t;
        }
        return passed;
    }
};
static void kinetics() {
    struct Case { const char* fuel; double share, T; } cases[] = {{"CH4", 0.08, 960}, {"H2", 0.2, 660}, {"CO", 0.25, 780}, {"C8H18", 0.015, 690}};
    for (const Case& k : cases) {
        EnvParams p;
        p.kinetic = true;
        p.gravity = {0, 0, 0};
        p.mixing = 0;
        Environment e(p);
        room(e, {0, 0, 0}, {2, 2, 2});
        premix(e, {0, 0, 0}, {2, 2, 2}, k.fuel, k.share);
        if (std::string(k.fuel) == "CO") premix(e, {0, 0, 0}, {2, 2, 2}, "H2O", 0.02);
        const chem::Chemistry& c = e.chemistry();
        Reference ref{c, std::vector<double>(size_t(c.substanceCount()), 0.0), k.T};
        double heat = 0, now = double(e.at({1, 1, 1}).temperature);
        for (const char* name : {"N2", "O2", "H2O", "CO", "CO2", "H2", "CH4", "C8H18"}) {
            const int s = c.findSubstance(name);
            const chem::Substance& u = c.substance(s);
            ref.n[size_t(s)] = e.moles(name) / 8;
            auto h = [&](double T) { return chem::sensible(u.cp, u.cpSlope, T) - R * T; };
            heat += ref.n[size_t(s)] * (h(k.T) - h(now));
        }
        // no radiation: the comparison is about chemistry
        e.params.radiantShare = 0;
        eachCell(0.25, {0, 0, 0}, {2, 2, 2}, [&](const DVec3& q) { e.addHeat(q, 0, heat * 0.25 * 0.25 * 0.25); });
        CHECK(std::fabs(double(e.at({1, 1, 1}).temperature) - k.T) < 1.5, "start %g K", double(e.at({1, 1, 1}).temperature));
        // half of the rise of the temperature marks the ignition
        const EnvTotals t0 = e.totals();
        const float dt = 1.0f / 240;
        double tick = 0, delay = 0, half = 0, worst = 0;
        int steps = 0;
        std::vector<double> here, there;
        for (int i = 0; i < 480; ++i) {
            e.step(dt);
            steps = std::max(steps, e.stats().chemistrySteps);
            if (const double at = ref.advance(double(dt), half == 0 ? k.T + 300 : 1e9); at >= 0) half = tick + at;
            tick += double(dt);
            here.push_back(double(e.at({1.1, 1.1, 1.1}).temperature));
            there.push_back(ref.T);
            if (delay == 0 && here.back() > k.T + 300) delay = tick;
            if (half > 0 && tick > half + 0.1) break;
        }
        const double end = std::fabs(here.back() - there.back());
        // outside the one tick in which it goes off the curves must agree
        for (size_t i = 0; i < here.size(); ++i) if (std::fabs(double(i + 1) * double(dt) - half) > 0.03 * half + 1.5 * double(dt)) worst = std::max(worst, std::fabs(here[i] - there[i]));
        const EnvTotals t1 = e.totals();
        std::printf("%-6s %4.0f K: ignites after %.4f s (tick of 4 ms), reference %.4f s; end %.1f K, reference %.1f K; worst elsewhere %.1f K; %d steps for 128 groups\n", k.fuel, k.T, delay, half, here.back(), there.back(), worst, steps);
        CHECK(half > 0 && std::fabs(delay - half) < 0.03 * half + 1.5 * double(dt), "%s: delay %g s against %g s", k.fuel, delay, half);
        CHECK(end < 0.01 * there.back() && worst < 0.04 * there.back(), "%s: %g K at the end, %g K on the way", k.fuel, end, worst);
        CHECK(worstAtoms(t0, t1) == 0, "atoms %g", worstAtoms(t0, t1));
        CHECK(std::fabs(t1.energy - t0.energy) < 5, "energy %g", t1.energy - t0.energy);
    }
    // cold gas costs nothing
    EnvParams p;
    p.kinetic = true;
    Environment e(p);
    room(e, {0, 0, 0}, {2, 2, 2});
    premix(e, {0, 0, 0}, {2, 2, 2}, "CH4", 0.09);
    for (int i = 0; i < 60; ++i) e.step(kDt);
    CHECK(e.stats().reactingCells == 0 && e.stats().chemistrySteps <= 128, "cold gas takes %d steps", e.stats().chemistrySteps);
}

// A fuel of the user, given as text while the program runs.
static void userFuel() {
    chem::Chemistry c = chem::Chemistry::extended();
    std::string error;
    CHECK(c.load("substance moonshine | C2H5OH | gas | hf -234.8 | cp 65.6 0.09 | source NIST\n"
                 "reaction C2H5OH + 3 O2 -> 2 CO2 + 3 H2O | ignite 640 | speed 4 | source invented speed\n", &error), "%s", error.c_str());
    Environment e({}, c);
    room(e, {0, 0, 0}, {2, 2, 2});
    const double n = premix(e, {0, 0, 0}, {2, 2, 2}, "moonshine", 0.06);
    const double before = e.moles("CO2");
    e.ignite({1, 1, 1}, 0.3f);
    for (int i = 0; i < 120; ++i) e.step(kDt);
    CHECK(e.moles("moonshine") < 0.1 * n && std::fabs(e.moles("CO2") - before - 2 * (n - e.moles("moonshine"))) < 0.02, "moonshine: %g of %g left, CO2 %g", e.moles("moonshine"), n, e.moles("CO2"));
}

static const char* only = nullptr;  // run just this part
template <class F> static void timed(const char* name, F&& f) {
    if (only && std::string(only) != name) return;
    const auto t0 = std::chrono::steady_clock::now();
    f();
    std::printf("  [%s %.2f s]\n", name, std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
}
int main(int argc, char** argv) {
    if (argc > 1) only = argv[1];
    timed("adiabatic", adiabatic);
    timed("limits", limits);
    timed("sealedRoomFire", sealedRoomFire);
    timed("bangOrBurn", bangOrBurn);
    timed("frontSpeed", frontSpeed);
    timed("woodFire", woodFire);
    timed("otherMatter", otherMatter);
    timed("gasesByHand", gasesByHand);
    timed("kinetics", kinetics);
    timed("userFuel", userFuel);
    return finish("env_fire3d");
}
