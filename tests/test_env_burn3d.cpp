// What burns in the 3D environment: wood, petrol, propellant, rust; gas amounts by hand; the kinetic
// mode against an integration in tiny steps written separately; a fuel added by the user.
#include "env_fire.h"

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
        const int seconds = k == kFacing ? 28 : (k == kWater ? 22 : 16);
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
    // The same 16 kg in the open and in a steel box with a hole: hiss against bang. The pressure behind a
    // hole with sharp edges is 1/2 rho v^2 / c^2 with c between 0.6 (thin wall) and 1. All air of this model
    // has the inertia of ordinary air, so rho = 1.2 kg/m^3 also for a hot jet (k = 2, ticks fine enough to
    // resolve it). In ticks of 1/60 s the jet is damped and the pressure lower.
    double peak[3] = {}, T = 0, P = 0, v2 = 0;
    for (int k = 0; k < 3; ++k) {
        EnvParams p;
        p.maxBricks = 32;
        if (k == 2) p.workPerStep = 1e9f;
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
        if (k == 2) {
            for (int i = 0; i < 480; ++i) {
                e.step(1.0f / 960);
                if (i < 288) continue;
                P += double(e.stats().maxOverpressure) / 192;
                v2 += double(lengthSq(e.at({0.125, 0.875, 0.125}).velocity)) / 192;
            }
            continue;
        }
        for (int i = 0; i < 300 && !gone; ++i) {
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
        for (int i = 0; i < 5000; ++i) e.step(0.1f);
        for (double y = 0.625; y < 1.5; y += 0.25) for (double z = 0.625; z < 1.5; z += 0.25) rust += e.solidMoles({1.1, y, z}, "rust");
        const double c = 0.2095 * 101325 / (R * 293.15);  // 4 Fe + 3 O2 -> 2 rust, first order in O2, on a plate of 3 m^2
        want = 2 * 2.1e-5 * std::exp(-20000 / (R * 293.15)) * c * 3 * 500;
    }
    std::printf("propellant %.2f kPa in the open, %.0f kPa in a box; thermic mix %.0f K; 1 m^2 of petrol %.0f kW; 3 m^2 of iron after 500 s: %.4g mol rust, by its law %.4g\n", peak[0] / 1000, peak[1] / 1000, T, power / 1000, rust, want);
    const double jet = 0.5 * 1.204 * v2;
    std::printf("  in fine ticks %.1f kPa behind a jet of %.0f m/s, 1/2 rho v^2 = %.1f kPa\n", P / 1000, std::sqrt(v2), jet / 1000);
    CHECK(P > jet && P < jet / 0.36, "%g Pa behind the hole, 1/2 rho v^2 is %g", P, jet);
    CHECK(peak[0] < 1000 && peak[1] > 10 * peak[0] && peak[1] < 1.5 * P, "propellant: %g Pa in the open, %g Pa in a box", peak[0], peak[1]);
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

int main(int argc, char** argv) {
    if (argc > 1) only = argv[1];
    timed("woodFire", woodFire);
    timed("otherMatter", otherMatter);
    timed("gasesByHand", gasesByHand);
    timed("kinetics", kinetics);
    timed("userFuel", userFuel);
    return finish("env_burn3d");
}
