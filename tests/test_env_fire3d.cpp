// Fire in the 3D environment. Nothing here is scripted: flames go out because oxygen runs out, a
// lean cloud does not burn, a mixed cloud goes off with a bang. Compared with heat balances done by
// hand and with tables.
#include "env_fire.h"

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
    double hot[3] = {};
    for (int k = 0; k < 3; ++k) {  // free cloud: burns at constant pressure; k = 2: with the limit of work per step in force
        const bool fine = k > 0;
        EnvParams p;
        p.radiantShare = 0;
        p.cellSize = 0.1f;
        if (k < 2) p.workPerStep = 1e9f;
        Environment e(p, c);
        premix(e, {-0.8, -0.8, -0.8}, {0.8, 0.8, 0.8}, "CH4", 0.2095 / 2 / (1 + 0.2095 / 2));
        for (int i = 0; i < 6; ++i) e.step(kDt);  // the gas that was added needs room
        e.ignite({0, 0, 0}, 0.15f);
        for (int i = 0; i < (fine ? 80 : 30); ++i) { e.step(fine ? kDt / 4 : kDt); hot[k] = std::max(hot[k], double(e.at({0.05, 0.05, 0.05}).temperature)); }
    }
    std::printf("free cloud: %.0f K in the middle with ticks of 1/240 s, %.0f K with 1/60 s; complete combustion %.0f K, table with dissociation 2226 K; constant volume %.0f K\n", hot[1], hot[0], Tp, Tv);
    CHECK(std::fabs(hot[1] - Tp) < 0.04 * Tp, "flame %g K, by hand %g K", hot[1], Tp);
    CHECK(std::fabs(hot[1] - 2226) < 0.04 * 2226, "flame %g K, table 2226 K", hot[1]);
    // short of work the air is held back and the cloud burns partly at constant volume: between the two limits
    std::printf("the same with the work per step limited: %.0f K\n", hot[2]);
    CHECK(hot[2] < Tv && hot[2] > 0.9 * Tp, "flame %g K with limited work", hot[2]);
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

// A large mixed cloud goes off: the work of a step stays within its limit, by count, and what is lost is
// speed, not matter or energy. At quality 0.4 the air once ran away to 1e18 m/s here.
static void bigCloud() {
    for (float q : {1.0f, 0.4f}) for (bool kinetic : {false, true}) {
        EnvParams p;
        p.quality = q;
        p.kinetic = kinetic;
        Environment e(p);
        const double L = 24 * 0.25;
        e.keepActive({0, 0, 0}, {L, L, L});
        premix(e, {0.25, 0.25, 0.25}, {L - 0.25, L - 0.25, L - 0.25}, "CH4", 0.06);
        if (kinetic) eachCell(0.25, {0.25, 0.25, 0.25}, {L - 0.25, L - 0.25, L - 0.25}, [&](const DVec3& c) { e.addHeat(c, 0, 12000); });
        else e.ignite({3, 3, 3}, 6);
        const EnvTotals t0 = e.totals();
        double work = 0, speed = 0, peak = 0;
        for (int i = 0; i < 60; ++i) {
            e.step(kDt);
            work = std::max(work, double(e.stats().work));
            speed = std::max(speed, double(e.stats().maxSpeed));
            peak = std::max(peak, double(e.stats().maxOverpressure));
        }
        const EnvTotals t1 = e.totals();
        std::printf("10648 cells go off, quality %.1f%s: work %.0f, fastest %.1f m/s, peak %.0f Pa, energy off by %.1f J\n", double(q), kinetic ? ", kinetic" : "", work, speed, peak, t1.energy - t0.energy);
        CHECK(work <= 9000 * double(q) * 1.05, "work %g", work);
        CHECK(speed < 0.25 * 60 * 4 * std::sqrt(3.0) + 1 && peak < 1e6, "%g m/s, %g Pa", speed, peak);
        CHECK(worstAtoms(t0, t1) == 0, "atoms %g", worstAtoms(t0, t1));
        CHECK(std::fabs(t1.energy - t0.energy) < 50, "energy %g J", t1.energy - t0.energy);
    }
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
            p.workPerStep = 1e9f;  // the law of the flame, not what a phone can pay for
            Environment e(p);
            const double h = double(p.cellSize);
            e.setSolid({-h, -h, -h}, {7, 1 + h, 1 + h}, foam(e));
            e.setSolid({0, 0, 0}, {7, 1, 1}, 0);
            if (!shut) e.setSolid({-h, 0, 0}, {0, 1, 1}, 0);
            e.keepActive({0, 0, 0}, {7, 1, 1});
            premix(e, {0, 0, 0}, {7, 1, 1}, "CH4", 0.09);
            for (int i = 0; i < 180; ++i) e.step(kDt);  // the filling makes a wind: let it settle
            const float dt = k ? 1.0f / 240 : 1.0f / 120;  // the front crosses at most one cell per tick
            for (double y = 0.5 * h; y < 1; y += h) for (double z = 0.5 * h; z < 1; z += h) e.ignite({0.5 * h, y, z}, 0);
            double t1 = 0, t2 = 0, heat = 0;
            const double fuel = e.moles("CH4") / 7;  // mol/m^3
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

int main(int argc, char** argv) {
    if (argc > 1) only = argv[1];
    timed("adiabatic", adiabatic);
    timed("limits", limits);
    timed("bigCloud", bigCloud);
    timed("sealedRoomFire", sealedRoomFire);
    timed("bangOrBurn", bangOrBurn);
    timed("frontSpeed", frontSpeed);
    return finish("env_fire3d");
}
