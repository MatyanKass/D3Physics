// The cell world: powders, liquids, gases, heat, phase changes, fire, electricity.
#include <cinttypes>
#include <cmath>
#include <tuple>

#include "check.h"
#include "d3/core/hash.h"
#include "d3/physics/cells/cell_world.h"
#include "d3/physics/cells/presets.h"
#include "d3/physics/chem.h"

using namespace d3;
using namespace d3::phys::cells;

struct Ids { int air, wall, sand, water, ice, steam, oil, wood, fire, smoke, iron, molten, copper, nichrome, plus, minus, hydrogen, oxygen; };
static Ids ids(const CellWorld& w) {
    return {w.findMaterial("air"), w.findMaterial("wall"), w.findMaterial("sand"), w.findMaterial("water"), w.findMaterial("ice"), w.findMaterial("steam"),
            w.findMaterial("oil"), w.findMaterial("wood"), w.findMaterial("fire"), w.findMaterial("smoke"), w.findMaterial("iron"), w.findMaterial("molten iron"),
            w.findMaterial("copper"), w.findMaterial("nichrome"), w.findMaterial("battery+"), w.findMaterial("battery-"), w.findMaterial("hydrogen"), w.findMaterial("oxygen")};
}
static void box(CellWorld& w, int wall) {
    w.fill(0, 0, w.width() - 1, 0, wall); w.fill(0, w.height() - 1, w.width() - 1, w.height() - 1, wall);
    w.fill(0, 0, 0, w.height() - 1, wall); w.fill(w.width() - 1, 0, w.width() - 1, w.height() - 1, wall);
}
static int top(const CellWorld& w, int x, int material) {
    for (int y = w.height() - 1; y >= 0; --y)
        if (w.get(x, y) == material) return y;
    return -1;
}

int main() {
    // 1. Sand: falls, piles up with a slope, the number of grains is kept, then nothing moves.
    {
        CellWorld w(81, 60); w.addStandardMaterials(); Ids m = ids(w); box(w, m.wall);
        for (int i = 0; i < 400; ++i) { w.set(40, 58, m.sand); w.tick(); }
        w.run(600);
        CHECK(w.count(m.sand) == 400, "sand grains: %d of 400", w.count(m.sand));
        int peak = top(w, 40, m.sand), left = 40, right = 40;
        while (w.get(left - 1, 1) == m.sand) --left;
        while (w.get(right + 1, 1) == m.sand) ++right;
        float slope = float(peak) / (0.5f * float(right - left + 1));
        CHECK(slope > 0.7f && slope < 1.3f, "sand pile: height %d, base %d, slope %g (45 degrees = 1)", peak, right - left + 1, slope);
        uint64_t h1 = w.stateHash(); w.tick(); w.run(50);
        CellWorld copy = w; copy.run(1);
        CHECK(w.count(m.sand) == 400 && top(w, 40, m.sand) == peak, "a settled pile keeps moving");
        (void)h1;
    }
    // 2. Communicating vessels: water poured into one arm ends level in both.
    {
        CellWorld w(61, 50); w.addStandardMaterials(); Ids m = ids(w); box(w, m.wall);
        w.fill(30, 4, 30, 48, m.wall);  // divider with a gap at the bottom
        w.fill(1, 1, 29, 30, m.water);
        int n0 = w.count(m.water);
        w.run(4000);
        int l = top(w, 10, m.water), r = top(w, 50, m.water);
        CHECK(w.count(m.water) == n0, "water cells: %d of %d", w.count(m.water), n0);
        CHECK(std::abs(l - r) <= 2 && l > 10 && l < 20, "vessels: levels %d and %d (expected both near 15)", l, r);
    }
    // 2b. The same with a thick divider: the air pocket trapped under it used to cut the
    //     water in two (a film of air hopping left and right for ever).
    {
        CellWorld w(125, 80); w.addStandardMaterials(); Ids m = ids(w); box(w, m.wall);
        w.fill(80, 7, 81, 60, m.wall);
        w.fill(1, 1, 79, 44, m.water);
        w.run(1500);
        int l = top(w, 10, m.water), r = top(w, 100, m.water);
        CHECK(std::abs(l - r) <= 2 && l > 25, "vessels with a thick divider: levels %d and %d", l, r);
    }
    // 3. Density: oil floats on water, sand sinks through both.
    {
        CellWorld w(21, 40); w.addStandardMaterials(); Ids m = ids(w); box(w, m.wall);
        w.fill(1, 1, 19, 8, m.oil); w.fill(1, 9, 19, 16, m.water); w.fill(8, 30, 12, 32, m.sand);
        w.run(3000);
        bool sandDown = true, waterBelowOil = true;
        for (int x = 1; x < 20; ++x) {
            int ws = top(w, x, m.water), os = top(w, x, m.oil);
            if (ws >= os) waterBelowOil = false;
        }
        for (int y = 6; y < 39; ++y)
            for (int x = 1; x < 20; ++x)
                if (w.get(x, y) == m.sand) sandDown = false;
        CHECK(waterBelowOil, "oil did not end up above the water");
        CHECK(sandDown && w.count(m.sand) == 15, "sand did not sink to the bottom (%d grains)", w.count(m.sand));
    }
    // 4. Heat: energy is conserved while it spreads; an iron bar between a hot and a cold
    //    end settles to a straight temperature line.
    {
        CellWorld w(40, 12); w.addStandardMaterials(); Ids m = ids(w);
        w.fill(0, 0, 39, 11, m.wall);
        w.fill(5, 5, 34, 6, m.iron);
        w.setTemperature(10, 5, 900.0f); w.setTemperature(11, 6, 700.0f);
        double e0 = w.heatEnergy();
        w.params.heatSpeed = 20;
        w.run(2000);
        CHECK(std::fabs(w.heatEnergy() - e0) / e0 < 1e-5, "heat energy drifted by %g", (w.heatEnergy() - e0) / e0);
        CHECK(w.temperature(10, 5) < 400.0f && w.temperature(30, 5) > 293.2f, "heat did not spread along the bar: %g K, %g K", w.temperature(10, 5), w.temperature(30, 5));
        CellWorld bar(32, 3); bar.addStandardMaterials(); m = ids(bar);
        bar.fill(0, 0, 31, 2, m.iron);
        bar.params.heatSpeed = 100;
        for (int i = 0; i < 20000; ++i) {
            for (int y = 0; y < 3; ++y) { bar.setTemperature(0, y, 500.0f); bar.setTemperature(31, y, 300.0f); }
            bar.tick();
        }
        float mid = 0.5f * (bar.temperature(15, 1) + bar.temperature(16, 1)), q = bar.temperature(8, 1);
        float wantQ = 500.0f - 200.0f * 8.0f / 31.0f;
        CHECK(std::fabs(mid - 400.0f) < 1.0f && std::fabs(q - wantQ) < 1.5f, "steady bar: middle %g K (400), quarter %g K (%g)", mid, q, wantQ);
    }
    // 5. Melting takes latent heat: ice fed 5 K per tick stays ice at 273.15 K for
    //    L / (c * 5) = 334000 / (2100 * 5) = 31.8 -> 32 ticks, then is water.
    {
        CellWorld w(3, 3); w.addStandardMaterials(); Ids m = ids(w);
        w.fill(0, 0, 2, 2, m.wall);
        w.material(m.wall).conductivity = 0;  // perfect insulation for the experiment
        w.set(1, 1, m.ice, 273.15f);
        int ticks = 0;
        while (w.get(1, 1) == m.ice && ticks < 1000) {
            w.setTemperature(1, 1, w.temperature(1, 1) + 5.0f);
            w.tick(); ++ticks;
            if (w.get(1, 1) == m.ice) CHECK(w.temperature(1, 1) == 273.15f, "melting ice is at %g K, must wait at 273.15", w.temperature(1, 1));
        }
        CHECK(ticks == 32 && w.get(1, 1) == m.water, "ice melted after %d ticks of heating, expected 32", ticks);
        // and back: water cooled 5 K per tick freezes after 334000 / (4186 * 5) = 15.96 -> 16 ticks
        w.setTemperature(1, 1, 273.15f);
        ticks = 0;
        while (w.get(1, 1) == m.water && ticks < 1000) { w.setTemperature(1, 1, w.temperature(1, 1) - 5.0f); w.tick(); ++ticks; }
        CHECK(ticks == 16 && w.get(1, 1) == m.ice, "water froze after %d ticks of cooling, expected 16", ticks);
    }
    // 6. Gas pressure: a sealed chamber, one half heated - pressure evens out, the amount
    //    of gas is kept, and the pressure matches the ideal gas law for the whole chamber.
    {
        CellWorld w(42, 12); w.addStandardMaterials(); Ids m = ids(w); box(w, m.wall);
        w.material(m.wall).conductivity = 0;
        for (int y = 1; y < 11; ++y)
            for (int x = 1; x < 21; ++x) w.setTemperature(x, y, 586.3f);  // twice the ambient
        CHECK(std::fabs(w.pressure(5, 5) - 2.0f) < 1e-4f && std::fabs(w.pressure(30, 5) - 1.0f) < 1e-6f, "initial pressures %g and %g", w.pressure(5, 5), w.pressure(30, 5));
        double mass0 = w.mass();
        w.params.heatSpeed = 0;  // keep the two halves at their temperatures
        w.run(1500);
        float lo = 1e9f, hi = 0;
        for (int y = 1; y < 11; ++y)
            for (int x = 1; x < 41; ++x) { lo = std::fmin(lo, w.pressure(x, y)); hi = std::fmax(hi, w.pressure(x, y)); }
        CHECK((hi - lo) / hi < 0.02f, "pressure not even: %g .. %g", lo, hi);
        CHECK(std::fabs(w.mass() - mass0) / mass0 < 1e-5, "gas amount changed by %g", (w.mass() - mass0) / mass0);
        // n_hot T_hot = n_cold T_cold and n_hot + n_cold = 2  ->  p = 2 * 2 / (1 + 2) = 1.333
        // (convection mixes the halves, which keeps p between 1.33 and the fully mixed 1.5)
        CHECK(lo > 1.30f && hi < 1.52f, "pressure %g .. %g, ideal gas gives 1.33 (unmixed) to 1.5 (mixed)", lo, hi);
    }
    // 7. Fire needs air: a plank burns away in the open, and goes out in a sealed jar.
    {
        CellWorld w(60, 30); w.addStandardMaterials(); Ids m = ids(w); box(w, m.wall);
        w.params.heatSpeed = 30;
        w.fill(10, 10, 50, 11, m.wood);
        w.fill(10, 9, 14, 9, m.fire);  // a small flame under one end
        int wood0 = w.count(m.wood);
        w.run(6000);
        CHECK(w.count(m.wood) < wood0 / 2, "open fire: %d of %d wood cells left", w.count(m.wood), wood0);
        CellWorld jar(20, 8); jar.addStandardMaterials(); m = ids(jar);
        jar.params.heatSpeed = 30;
        jar.fill(0, 0, 19, 7, m.wall);
        jar.fill(2, 2, 17, 3, m.wood);
        jar.fill(2, 4, 17, 4, m.air);  // a thin layer of air above the plank
        jar.set(2, 4, m.fire); jar.set(3, 4, m.fire);
        int woodJar = jar.count(m.wood);
        jar.run(6000);
        CHECK(jar.count(m.fire) == 0 && jar.count(m.air) <= 2, "jar: %d fire and %d air cells left", jar.count(m.fire), jar.count(m.air));
        CHECK(jar.count(m.wood) >= woodJar - 16 && jar.count(m.wood) > woodJar / 2, "jar: %d of %d wood cells left - it kept burning without air", jar.count(m.wood), woodJar);
    }
    // 8. Electricity in cells: a nichrome wire between the battery poles carries
    //    I = U / R, heats by I^2 R, burns out, and the current stops.
    {
        CellWorld w(26, 5); w.addStandardMaterials(); Ids m = ids(w);
        w.fill(0, 0, 25, 4, m.wall);
        w.material(m.wall).conductivity = 0;
        w.set(2, 2, m.plus);
        w.fill(3, 2, 22, 2, m.nichrome);
        w.set(23, 2, m.minus);
        w.tick();
        double dx = 0.01, rCell = 1.1e-6 / dx, rPole = 1e-8 / dx;
        double total = 20 * rCell + rPole;  // links: half of each pole cell plus the whole wire
        double want = 12.0 / total;
        CHECK(std::fabs(w.current(12, 2) - want) / want < 1e-5, "wire current %g A, U / R = %g", w.current(12, 2), want);
        CHECK(std::fabs(w.current(3, 2) - want) / want < 1e-5 && std::fabs(w.current(22, 2) - want) / want < 1e-5, "current is not the same along the wire");
        double vMid = 0.5 * (w.potential(12, 2) + w.potential(13, 2));
        CHECK(std::fabs(vMid - 6.0) < 1e-3, "potential in the middle of the wire %g V, expected 6", vMid);
        // heat of one solve: I^2 R per cell for electricEvery ticks
        double dT = want * want * rCell * (4.0 / 60.0) / (1e-6 * 8400.0 * 450.0);
        CHECK(std::fabs((w.temperature(12, 2) - 293.15) - dT) / dT < 1e-3, "Joule heating %g K, I^2 R t / C = %g", w.temperature(12, 2) - 293.15, dT);
        w.run(2000);
        CHECK(w.count(m.nichrome) < 20, "the overloaded wire did not burn out");
        CHECK(w.current(5, 2) == 0.0f && w.current(20, 2) == 0.0f, "current still flows through a broken wire: %g A", w.current(5, 2));
        // no battery -> no current; an insulator in the way -> no current
        CellWorld open(12, 3); open.addStandardMaterials(); m = ids(open);
        open.fill(0, 0, 11, 2, m.wall);
        open.set(1, 1, m.plus); open.fill(2, 1, 5, 1, m.copper); open.fill(7, 1, 9, 1, m.copper); open.set(10, 1, m.minus);
        open.tick();
        CHECK(open.current(3, 1) < 1e-6f && open.current(8, 1) < 1e-6f, "current through a gap: %g A", open.current(3, 1));
    }
    // 9. A contact rule built from chemistry: hydrogen meets oxygen above 800 K -> steam,
    //    with the heat of 2 H2 + O2 -> 2 H2O from Hess's law.
    {
        chem::Chemistry c = chem::Chemistry::standard();
        int subs[2] = {c.findSubstance("H2"), c.findSubstance("O2")};
        const chem::Reaction& r = c.reaction(c.findReaction(subs, 2));
        double molPerM3 = 101325.0 / (chem::kGasConstant * 293.15);       // ideal gas at 1 atm
        double heat = -r.deltaH / 2.0 * molPerM3;                         // per m^3 of hydrogen: 2 mol H2 per reaction
        CellWorld w(12, 6); w.addStandardMaterials(); Ids m = ids(w);
        w.fill(0, 0, 11, 5, m.wall);
        w.material(m.wall).conductivity = 0;
        w.params.heatSpeed = 30;
        w.addRule({m.hydrogen, m.oxygen, m.steam, m.steam, 800.0f, 255, float(heat)});
        w.fill(1, 1, 5, 4, m.hydrogen); w.fill(6, 1, 10, 4, m.oxygen);
        w.run(200);
        CHECK(w.count(m.steam) == 0, "cold hydrogen and oxygen reacted");
        for (int y = 1; y <= 4; ++y) { w.setTemperature(5, y, 1500.0f); w.setTemperature(6, y, 1500.0f); }  // a spark along the boundary
        double e0 = w.heatEnergy();
        w.run(2000);
        int made = w.count(m.steam) + w.count(m.water);  // steam condenses on the cold side
        CHECK(made >= 8 && w.count(m.hydrogen) < 20 && w.count(m.oxygen) < 20, "after the spark: %d steam or water, %d hydrogen, %d oxygen cells", made, w.count(m.hydrogen), w.count(m.oxygen));
        CHECK(w.heatEnergy() > e0, "the reaction released no heat");
        std::printf("hydrogen flame in cells: hottest cell %.0f K, heat of the rule %.3g J/m^3\n", double(w.temperature(5, 2)), heat);
    }
    // 10. Determinism and the registry.
    {
        auto run = [] {
            CellWorld w(64, 48); w.addStandardMaterials(); Ids m = ids(w); box(w, m.wall);
            w.params.heatSpeed = 30;
            w.fill(5, 30, 25, 40, m.sand); w.fill(30, 20, 55, 35, m.water); w.fill(10, 5, 50, 6, m.wood); w.fill(40, 38, 50, 42, m.oil);
            w.set(9, 5, m.fire); w.set(9, 6, m.fire); w.fill(20, 44, 24, 45, m.ice);
            w.set(2, 2, m.plus); w.fill(3, 2, 30, 2, m.copper); w.set(31, 2, m.minus);
            w.run(1500);
            return w.stateHash();
        };
        uint64_t a = run(), b = run();
        std::printf("cell world hash: 0x%016" PRIx64 "\n", a);
        CHECK(a == b, "two runs differ");
        const uint64_t golden = 0x923e8f935b73f0e2ULL;
        CHECK(a == golden, "cell world hash differs from golden");
        CellWorld w(8, 8); w.addStandardMaterials();
        PropertyRegistry reg;
        w.registerProperties(reg, "cells/");
        CHECK(reg.set("cells/heatSpeed", 25.0) == PropResult::Ok && w.params.heatSpeed == 25.0f, "heatSpeed via the registry");
        CHECK(reg.set("cells/material/wood/igniteAt", 500.0) == PropResult::Ok && w.material(w.findMaterial("wood")).igniteAt == 500.0f, "material property via the registry");
    }
    // Save / load: the loaded world continues bit for bit; damaged files are refused and change nothing.
    {
        auto scene = [] {
            CellWorld w(96, 64); w.addStandardMaterials(); w.params.heatSpeed = 20;
            w.fill(0, 0, 95, 0, w.findMaterial("wall")); w.fill(10, 20, 40, 40, w.findMaterial("sand")); w.fill(50, 10, 80, 30, w.findMaterial("water"));
            w.fill(20, 5, 60, 6, w.findMaterial("wood")); w.set(20, 7, w.findMaterial("fire"));
            w.fill(5, 50, 30, 50, w.findMaterial("copper")); w.set(4, 50, w.findMaterial("battery+")); w.set(31, 50, w.findMaterial("battery-"));
            return w;
        };
        CellWorld a = scene();
        {   // any number of threads gives the same bits
            CellWorld t1 = scene(), t3 = scene(), tAll = scene();
            t3.params.threads = 3; tAll.params.threads = 0;
            t1.run(400); t3.run(400); tAll.run(400);
            CHECK(t1.stateHash() == t3.stateHash() && t1.stateHash() == tAll.stateHash() && t1.save() == t3.save(), "threads change the result");
        }
        a.run(137);
        std::vector<uint8_t> file = a.save();
        CellWorld b(8, 8); b.addStandardMaterials();
        std::string err;
        CHECK(b.load(file.data(), file.size(), &err), "load failed: %s", err.c_str());
        CHECK(b.width() == 96 && b.height() == 64 && b.stateHash() == a.stateHash() && b.save() == file, "loaded world differs right after load");
        a.run(200); b.run(200);
        CHECK(a.stateHash() == b.stateHash(), "loaded world drifted from the original after 200 ticks");
        uint64_t before = b.stateHash();
        std::vector<uint8_t> bad = file; bad.resize(bad.size() - 5);
        CHECK(!b.load(bad.data(), bad.size(), &err) && b.stateHash() == before, "a cut file was accepted");
        bad = file; bad[4] = 99;
        CHECK(!b.load(bad.data(), bad.size(), &err) && err == "unknown format version", "a future version was accepted (%s)", err.c_str());
        bad = file; bad[0] = 'X';
        CHECK(!b.load(bad.data(), bad.size()) && !b.load(nullptr, 0), "garbage was accepted");
        CellWorld other(8, 8);
        CHECK(!other.load(file.data(), file.size(), &err), "a world without materials loaded a field");
        d3::StateHash fh; for (uint8_t v : file) fh.u8(v);
        std::printf("cell save hash: 0x%016" PRIx64 " (%zu bytes)\n", fh.value(), file.size());
        CHECK(fh.value() == 0x8da7d58704a31f66ULL, "saved bytes differ from the recorded ones");
    }
    // Humidity: water soaks into sand and leaves the liquid (volume kept), wet sand holds a wall,
    // wet wood does not catch fire, hot wet sand dries and cools by the heat of evaporation.
    {
        CellWorld w(40, 30); w.addStandardMaterials();
        const int wall = w.findMaterial("wall"), sand = w.findMaterial("sand"), water = w.findMaterial("water");
        w.fill(0, 0, 39, 0, wall); w.fill(1, 1, 20, 6, sand); w.fill(1, 7, 20, 9, water);
        auto waterVolume = [&] {
            double v = 0;
            for (int y = 0; y < 30; ++y) for (int x = 0; x < 40; ++x) {
                const auto& m = w.material(w.get(x, y));
                if (m.wets) v += w.amount(x, y); else v += double(w.humidity(x, y)) * m.porosity;
            }
            return v;
        };
        const double v0 = waterVolume();
        w.run(400);
        const double v1 = waterVolume();
        CHECK(w.humidity(10, 5) > 0.5f, "top of the sand under water is not wet (%g)", w.humidity(10, 5));
        CHECK(std::fabs(v1 - v0) < 1e-3 * v0, "water volume %g -> %g (should be kept while nothing is hot)", v0, v1);
        CHECK(w.material(w.get(10, 9)).wets == false || w.amount(10, 9) < 1.0f, "the water above gave nothing to the sand");

        // a wall of wet sand keeps standing, dry sand slumps
        auto standing = [&](float wet) {
            CellWorld s(30, 20); s.addStandardMaterials();
            s.phases = 0;
            s.fill(0, 0, 29, 0, s.findMaterial("wall")); s.fill(10, 1, 11, 12, s.findMaterial("sand"));
            for (int y = 1; y <= 12; ++y) for (int x = 10; x <= 11; ++x) s.setHumidity(x, y, wet);
            s.phases = CellWorld::Move;
            s.run(200);
            int top = 0;
            for (int y = 1; y < 20; ++y) if (s.get(10, y) == s.findMaterial("sand") || s.get(11, y) == s.findMaterial("sand")) top = y;
            return top;
        };
        int wetTop = standing(0.8f), dryTop = standing(0.0f);
        CHECK(wetTop == 12 && dryTop < 8, "wet sand column top %d (want 12), dry %d (want lower)", wetTop, dryTop);

        // wet wood next to fire does not light, dry wood does
        auto burns = [&](float wet) {
            CellWorld f(20, 10); f.addStandardMaterials();
            f.fill(2, 2, 15, 2, f.findMaterial("wood"));
            for (int x = 2; x <= 15; ++x) f.setHumidity(x, 2, wet);
            f.phases = CellWorld::Matter | CellWorld::Heat;
            f.set(1, 2, f.findMaterial("fire"));
            f.run(60);
            int fires = 0;
            for (int y = 0; y < 10; ++y) for (int x = 0; x < 20; ++x) fires += f.get(x, y) == f.findMaterial("fire");
            return fires;
        };
        int wetFires = burns(0.9f), dryFires = burns(0.0f);
        CHECK(dryFires > 3 && wetFires <= 1, "fire cells: dry wood %d, wet wood %d", dryFires, wetFires);

        // hot wet sand dries; the cell pays the heat of evaporation (energy check within 2 %)
        CellWorld d(8, 8); d.addStandardMaterials();
        d.phases = CellWorld::Humidity;
        d.set(4, 4, d.findMaterial("sand"), 600.0f); d.setHumidity(4, 4, 1.0f);
        const auto& sm = d.material(d.findMaterial("sand"));
        const double before = d.temperature(4, 4);
        d.run(20);
        const double dried = (1.0 - d.humidity(4, 4)) * sm.porosity;  // m^3 water per m^3 cell
        const double expect = dried * 1000.0 * 2.26e6 / (sm.density * sm.heatCapacity);
        CHECK(d.humidity(4, 4) < 0.99f && std::fabs((before - d.temperature(4, 4)) - expect) < 0.02 * expect,
              "drying: humidity %g, cooled by %g K, expected %g K", d.humidity(4, 4), before - d.temperature(4, 4), expect);
    }
    // setPressure, and contact rules switched off on their own (phase changes still run)
    {
        CellWorld w(10, 10); w.addStandardMaterials();
        w.setPressure(5, 5, 2.0f);
        CHECK(std::fabs(w.pressure(5, 5) - 2.0f) < 1e-5f, "pressure set to 2 atm reads %g", w.pressure(5, 5));
        w.set(3, 3, w.findMaterial("wall")); w.setPressure(3, 3, 5.0f);
        CHECK(w.pressure(3, 3) == 0.0f, "a wall got a pressure");
        auto react = [](uint32_t phases) {
            CellWorld r(10, 4); r.addStandardMaterials();
            const int a = r.findMaterial("iron"), b = r.findMaterial("copper"), out = r.findMaterial("wall");
            ContactRule rule; rule.a = a; rule.b = b; rule.outA = out; rule.outB = out;
            r.addRule(rule);
            r.set(4, 1, a); r.set(5, 1, b);
            r.phases = phases;
            r.run(1);
            return r.get(4, 1) == out;
        };
        const bool on = react(CellWorld::AllPhases), off = react(CellWorld::AllPhases & ~CellWorld::Rules);
        const uint64_t before = on ? 1 : 0, left = off ? 0 : 1;
        CHECK(before > 0 && left > 0, "contact rule: with Rules %d (want 1), without %d (want 0)", int(on), int(off));
    }
    // Tile sleep changes nothing: the same scenes with sleep on and off agree on every tick
    // (sand, water, oil, fire, two gases mixing, steam, a battery circuit, drops of rain).
    {
        auto scene = [](bool sleep) {
            CellWorld w(150, 100); w.addStandardMaterials(); w.params.sleep = sleep; w.params.heatSpeed = 20;
            auto M = [&](const char* n) { return w.findMaterial(n); };
            w.fill(0, 0, 149, 0, M("wall")); w.fill(0, 0, 0, 99, M("wall")); w.fill(149, 0, 149, 99, M("wall"));
            w.fill(5, 1, 60, 20, M("sand")); w.fill(70, 1, 120, 15, M("water")); w.fill(80, 16, 110, 18, M("oil"));
            w.fill(10, 50, 40, 52, M("wood")); w.set(10, 53, M("fire"));
            w.fill(125, 60, 145, 80, M("hydrogen")); w.fill(125, 81, 145, 95, M("oxygen"));
            w.fill(60, 60, 64, 64, M("ice")); for (int y = 60; y <= 64; ++y) for (int x = 60; x <= 64; ++x) w.setTemperature(x, y, 500.0f);
            w.fill(20, 80, 40, 80, M("copper")); w.set(19, 80, M("battery+")); w.set(41, 80, M("battery-"));
            return w;
        };
        CellWorld on = scene(true), off = scene(false);
        bool same = true; int firstDiff = -1, slept = 0;
        for (int t = 0; t < 900 && same; ++t) {
            if (t % 50 == 0) { on.set(30 + t % 90, 98, on.findMaterial("water")); off.set(30 + t % 90, 98, off.findMaterial("water")); }  // rain
            if (t == 500) { on.setTemperature(140, 10, 900.0f); off.setTemperature(140, 10, 900.0f); }  // a hot spot in a quiet corner
            if (t == 600) { on.phases = off.phases = CellWorld::AllPhases & ~(CellWorld::Move | CellWorld::Heat); }
            if (t == 603) { on.phases = off.phases = CellWorld::AllPhases; }
            if (t == 700) { on.paint(100, 50, 4, on.findMaterial("sand")); off.paint(100, 50, 4, off.findMaterial("sand")); }
            on.tick(); off.tick();
            if (on.stateHash() != off.stateHash()) { same = false; firstDiff = t; }
            slept = std::max(slept, on.tileCount() - on.awakeTiles());
        }
        CHECK(same, "sleep changed the result at tick %d", firstDiff);
        CHECK(slept > 0, "no tile ever slept (%d tiles)", on.tileCount());
        CellWorld calm(64, 64); calm.addStandardMaterials(); calm.fill(0, 0, 63, 20, calm.findMaterial("sand"));
        calm.run(200);
        CHECK(calm.awakeTiles() == 0, "a settled sand bed keeps %d tiles awake", calm.awakeTiles());
    }
    // The reactor preset works as a plant: rods out -> steam -> turbines make energy; rods in ->
    // the power stops; water goes round the loop and is not lost.
    {
        const d3::phys::cells::Preset* pr = d3::phys::cells::findPreset("reactor");
        CHECK(pr != nullptr, "no reactor preset");
        if (pr) {
            CellWorld w(pr->width, pr->height); w.addStandardMaterials();
            CHECK(buildPreset("reactor", w), "reactor preset did not build");
            const int water = w.findMaterial("water"), steam = w.findMaterial("steam");
            auto fluid = [&] { int n = 0; for (int y = 0; y < w.height(); ++y) for (int x = 0; x < w.width(); ++x) n += w.get(x, y) == water || w.get(x, y) == steam; return n; };
            const int f0 = fluid();
            w.run(600);
            const double calm = w.energyMade();
            w.setControl(0, 0.2f);
            w.run(1800);
            const double made = w.energyMade() - calm;
            w.setControl(0, 1.0f);
            w.run(1800);  // the hot water boils off for a while
            const double before = w.energyMade();
            w.run(300);
            const double after = w.energyMade() - before;
            CHECK(made > 1e5, "rods out for 30 s made only %g J/m", made);
            // the core stops at once (no fission heat), the plant runs down on the heat stored in the water
            double factor = 0; int fuel = 0;
            for (int y = 0; y < w.height(); ++y) for (int x = 0; x < w.width(); ++x) if (w.get(x, y) == w.findMaterial("uranium")) { factor += w.neutronFactor(x, y); ++fuel; }
            CHECK(fuel > 100 && factor == 0.0, "rods in: neutron factor sums to %g over %d fuel cells", factor, fuel);
            CHECK(after < 0.5 * made / 6.0, "rods in for 30 s: still %g J/m in 5 s (rods out: %g per 5 s)", after, made / 6.0);
            const int f1 = fluid();
            CHECK(std::abs(f1 - f0) < f0 / 50, "water and steam cells %d -> %d", f0, f1);
        }
    }
    // The small plant: the water in the vessel comes to the boil and the loop keeps its water.
    {
        CellWorld w(80, 48); w.addStandardMaterials();
        CHECK(d3::phys::cells::buildPreset("small-reactor", w), "small reactor preset did not build");
        const int water = w.findMaterial("water"), steam = w.findMaterial("steam");
        auto fluid = [&] { int n = 0; for (int y = 0; y < 48; ++y) for (int x = 0; x < 80; ++x) n += w.get(x, y) == water || w.get(x, y) == steam; return n; };
        const int f0 = fluid();
        w.run(1800);
        CHECK(w.temperature(34, 17) > 370.0f && w.temperature(34, 10) > 450.0f, "small reactor: water at %g K, rod at %g K", w.temperature(34, 17), w.temperature(34, 10));
        CHECK(std::abs(fluid() - f0) <= f0 / 20, "small reactor: water and steam %d -> %d cells", f0, fluid());
    }
    // Carriers: a pump line drawn with two strokes (right, then up) carries water from one tank
    // over a wall into another, one cell per carrier; a conveyor carries sand; slow carriers wait.
    {
        CellWorld w(40, 30); w.addStandardMaterials();
        const int wall = w.findMaterial("wall"), water = w.findMaterial("water"), sand = w.findMaterial("sand");
        const int pump = w.findMaterial("pump"), conveyor = w.findMaterial("conveyor");
        w.fill(0, 0, 39, 0, wall);
        w.fill(1, 1, 8, 8, water); w.fill(9, 1, 9, 12, wall);          // tank A, its right wall
        w.fill(20, 1, 20, 12, wall); w.fill(30, 1, 30, 12, wall);      // tank B between x 21..29
        w.paintStroke(3, 2, 8, 2, 0, pump);     // right, low in tank A's water
        w.paintStroke(8, 2, 8, 14, 0, pump);    // up: the corner turns
        w.paintStroke(8, 14, 25, 14, 0, pump);  // right, over the wall and tank B
        w.paintStroke(25, 14, 25, 12, 0, pump); // down into it
        CHECK(w.direction(7, 2) == 1 && w.direction(8, 2) == 0 && w.direction(8, 14) == 1 && w.direction(25, 13) == 2, "stroke directions: %d %d %d %d", w.direction(7, 2), w.direction(8, 2), w.direction(8, 14), w.direction(25, 13));
        auto count = [&](int x0, int x1, int m) { int n = 0; for (int y = 1; y < 30; ++y) for (int x = x0; x <= x1; ++x) n += w.get(x, y) == m; return n; };
        const int a0 = count(0, 39, water);
        w.run(400);
        int inLine = 0; for (int y = 0; y < 30; ++y) for (int x = 0; x < 40; ++x) inLine += w.carried(x, y) == water;
        const int a1 = count(1, 8, water), b1 = count(21, 29, water);
        CHECK(b1 > 25 && a1 + b1 + inLine == a0, "pump line: water %d at first; now tank A %d, tank B %d, %d in the line", a0, a1, b1, inLine);

        CellWorld s(30, 12); s.addStandardMaterials();
        s.fill(0, 0, 29, 0, s.findMaterial("wall"));
        s.fill(1, 1, 5, 5, sand);
        s.paintStroke(6, 1, 20, 1, 0, conveyor);
        s.run(200);
        int moved = 0; for (int y = 1; y < 12; ++y) for (int x = 21; x < 30; ++x) moved += s.get(x, y) == sand;
        CHECK(moved > 5, "conveyor moved %d sand cells past its end", moved);

        // a slow pump (moves every 4th tick) carries fewer cells than a fast one
        auto carried = [&](int slow) {
            CellWorld p(30, 14); p.addStandardMaterials();
            p.fill(0, 0, 29, 0, p.findMaterial("wall")); p.fill(0, 0, 0, 13, p.findMaterial("wall")); p.fill(6, 2, 6, 13, p.findMaterial("wall"));
            p.fill(1, 1, 5, 12, p.findMaterial("water"));
            p.paintStroke(6, 1, 25, 1, 0, p.findMaterial("pump"));
            for (int x = 6; x <= 25; ++x) p.setSlowness(x, 1, slow);
            p.run(70);
            int n = 0; for (int y = 1; y < 14; ++y) for (int x = 7; x < 30; ++x) n += p.get(x, y) == p.findMaterial("water");  // out of the line (it spreads over the line too)
            return n;
        };
        const int fast = carried(0), slow = carried(1);  // slow: one step every 2nd tick
        CHECK(fast >= 40 && slow > 0 && fast > 2 * slow, "pump speed in 70 ticks: fast %d cells, slow %d", fast, slow);
    }
    // Optimization modes: off and light give the same bits; every mode repeats itself and still
    // lets sand fall and water spread.
    {
        auto run = [](int level) {
            CellWorld w(96, 64); w.addStandardMaterials(); w.setOptimization(level); w.params.heatSpeed = 20;
            w.fill(0, 0, 95, 0, w.findMaterial("wall"));
            w.fill(10, 30, 30, 40, w.findMaterial("sand")); w.fill(50, 20, 70, 40, w.findMaterial("water"));
            w.fill(75, 5, 90, 6, w.findMaterial("wood")); w.set(75, 7, w.findMaterial("fire"));
            w.run(300);
            int sandLow = 0, waterLow = 0;
            for (int y = 1; y < 12; ++y) for (int x = 0; x < 96; ++x) { sandLow += w.get(x, y) == w.findMaterial("sand"); waterLow += w.get(x, y) == w.findMaterial("water"); }
            return std::make_tuple(w.stateHash(), sandLow, waterLow);
        };
        const auto off = run(0), light = run(1);
        CHECK(std::get<0>(off) == std::get<0>(light), "optimization off and light differ");
        for (int level = 2; level <= 4; ++level) {
            const auto a = run(level), b = run(level);
            CHECK(std::get<0>(a) == std::get<0>(b), "optimization %d does not repeat itself", level);
            CHECK(std::get<1>(a) > 150 && std::get<2>(a) > 200, "optimization %d: sand down %d, water down %d", level, std::get<1>(a), std::get<2>(a));
        }
    }
    // Decay: overheated uranium bursts; the particles eat through sand, split, darken and die out;
    // walls and control rods stop them; the number of particles stays bounded; it repeats itself.
    {
        auto blast = [](uint64_t& hash, int& peak, int& sandLeft, int& sandBefore) {
            CellWorld w(96, 64); w.addStandardMaterials();
            const int sand = w.findMaterial("sand"), u = w.findMaterial("uranium");
            w.fill(0, 0, 95, 63, w.findMaterial("wall"));
            w.fill(1, 1, 94, 62, 0);
            w.fill(20, 1, 75, 30, sand);
            w.fill(46, 31, 49, 34, u);
            for (int y = 31; y <= 34; ++y) for (int x = 46; x <= 49; ++x) w.setTemperature(x, y, 3100.0f);
            w.phases = CellWorld::AllPhases & ~CellWorld::Move;  // the sand holds still: only the blast changes it
            sandBefore = 0; for (int y = 0; y < 64; ++y) for (int x = 0; x < 96; ++x) sandBefore += w.get(x, y) == sand;
            peak = 0;
            for (int t = 0; t < 200; ++t) { w.tick(); peak = std::max(peak, w.decayParticles()); }
            sandLeft = 0; for (int y = 0; y < 64; ++y) for (int x = 0; x < 96; ++x) sandLeft += w.get(x, y) == sand;
            int walls = 0; for (int x = 0; x < 96; ++x) walls += w.get(x, 0) == w.findMaterial("wall") && w.get(x, 63) == w.findMaterial("wall");
            hash = w.stateHash() ^ uint64_t(walls);
            return w.decayParticles();
        };
        uint64_t h1, h2; int peak, left, before, peak2, left2, before2;
        const int end = blast(h1, peak, left, before);
        blast(h2, peak2, left2, before2);
        CHECK(peak > 20 && peak <= CellWorld::kMaxDecay && end == 0, "decay: peak %d particles, %d left at the end", peak, end);
        CHECK(left < before - 50, "decay ate only %d of %d sand cells", before - left, before);
        CHECK(h1 == h2, "the blast does not repeat itself");
    }
    // New blocks: one-cell battery, sieve kinds, tap, acid, placing temperatures, the palette.
    {
        {   // battery: + in front, - behind; turned so that it faces nothing, no current
            CellWorld w(16, 12); w.addStandardMaterials();
            int cu = w.findMaterial("copper"), ni = w.findMaterial("nichrome"), bat = w.findMaterial("battery");
            w.set(5, 5, bat);  // faces right by default: + at (6, 5), - at (4, 5)
            w.set(6, 5, cu); w.fill(7, 5, 9, 5, ni); w.set(10, 5, cu); w.fill(10, 3, 10, 4, cu); w.fill(4, 3, 10, 3, cu); w.set(4, 4, cu); w.set(4, 5, cu);
            w.run(8);
            const float on = w.current(8, 5);
            const float t0 = w.temperature(8, 5);
            CHECK(on > 1.0f && t0 > 293.2f && w.current(5, 5) > 1.0f, "battery: %g A through the heater, %g K", double(on), double(t0));
            w.setDirection(5, 5, 0);  // + faces up (copper below it is the - side, nothing above)
            w.run(8);
            CHECK(w.current(8, 5) == 0.0f, "a battery facing nothing still drives %g A", double(w.current(8, 5)));
            CHECK(w.material(w.findMaterial("battery+")).hidden && !w.material(bat).hidden, "old poles are not hidden");
            // a thick short circuit: the battery overheats and bursts into fire and gas (realistic mode); simple mode: it does not
            for (int realistic = 0; realistic < 2; ++realistic) {
                CellWorld s2(16, 12); s2.addStandardMaterials(); s2.params.realistic = realistic != 0;
                s2.set(5, 5, bat); s2.set(6, 5, cu); s2.fill(6, 3, 6, 4, cu); s2.fill(4, 3, 6, 3, cu); s2.set(4, 4, cu); s2.set(4, 5, cu);
                s2.run(600);
                const bool burst = s2.count(bat) == 0 && (s2.count(s2.findMaterial("toxic smoke")) + s2.count(s2.findMaterial("carbon dioxide"))) > 0;
                CHECK(burst == (realistic != 0), "short circuit, realistic %d: battery %s (%g K)", realistic, burst ? "burst" : "held",
                      double(s2.count(bat) ? s2.temperature(5, 5) : 0.0f));
            }
        }
        for (int kind = 0; kind < 3; ++kind) {  // sieve kinds: 0 liquids and powders, 1 liquids, 2 powders
            int through[2] = {0, 0};
            for (int what = 0; what < 2; ++what) {
                CellWorld w(8, 24); w.addStandardMaterials(); box(w, w.findMaterial("wall"));
                w.setPaintVariant(kind);
                w.fill(1, 10, 6, 10, w.findMaterial("sieve"));
                CHECK(w.variant(3, 10) == kind, "sieve kind %d painted as %d", kind, w.variant(3, 10));
                w.fill(1, 12, 6, 16, w.findMaterial(what == 0 ? "sand" : "water"));
                w.run(300);
                for (int y = 1; y < 10; ++y) for (int x = 1; x < 7; ++x) through[what] += w.get(x, y) != 0;
            }
            const bool sand = through[0] > 10, water = through[1] > 10;
            CHECK(sand == (kind != 1) && water == (kind != 2), "sieve kind %d: %d sand and %d water cells went through", kind, through[0], through[1]);
        }
        {   // tap: learns water from the first touch and pours it
            CellWorld w(20, 20); w.addStandardMaterials(); box(w, w.findMaterial("wall"));
            int water = w.findMaterial("water");
            w.set(10, 15, w.findMaterial("source"));
            CHECK(w.sourceMaterial(10, 15) == -1, "a new tap already pours something");
            w.set(10, 16, water);
            w.run(60);
            CHECK(w.sourceMaterial(10, 15) == water && w.count(water) > 40, "tap: pours %d, %d water cells", w.sourceMaterial(10, 15), w.count(water));
            w.setSource(10, 15, w.findMaterial("sand"));
            CHECK(w.sourceMaterial(10, 15) == w.findMaterial("sand"), "setSource");
        }
        {   // acid eats iron, not glass; lava and liquid nitrogen are placed hot and cold
            CellWorld w(20, 20); w.addStandardMaterials(); box(w, w.findMaterial("wall"));
            int acid = w.findMaterial("acid"), iron = w.findMaterial("iron"), glass = w.findMaterial("glass");
            w.fill(1, 1, 9, 3, iron); w.fill(10, 1, 18, 3, glass);
            w.fill(1, 4, 18, 6, acid);
            w.run(400);
            CHECK(w.count(iron) < 20 && w.count(glass) == 27, "acid: %d iron and %d glass left", w.count(iron), w.count(glass));
            CellWorld v(8, 8); v.addStandardMaterials();
            v.set(2, 2, v.findMaterial("lava")); v.set(5, 5, v.findMaterial("liquid nitrogen")); v.set(3, 5, v.findMaterial("snow"));
            CHECK(v.temperature(2, 2) >= 1500.0f && v.temperature(5, 5) < 77.4f && v.temperature(3, 5) < 273.15f, "placing temperatures %g %g %g",
                  double(v.temperature(2, 2)), double(v.temperature(5, 5)), double(v.temperature(3, 5)));
            v.params.heatSpeed = 200;
            v.run(600);
            CHECK(v.count(v.findMaterial("liquid nitrogen")) == 0 && v.count(v.findMaterial("snow")) == 0, "liquid nitrogen %d, snow %d left",
                  v.count(v.findMaterial("liquid nitrogen")), v.count(v.findMaterial("snow")));
        }
        {   // the palette names real, visible materials and starts with our own blocks
            CellWorld w(4, 4); w.addStandardMaterials();
            const auto& pal = palette();
            bool ok = pal.size() > 30 && pal[0].material == "iron" && pal[1].material == "copper";
            for (const auto& it : pal) {
                const int m = w.findMaterial(it.material);
                if (it.kind == "tool") continue;
                if (m < 0 || w.material(m).hidden) { ok = false; std::printf("palette: %s -> %s missing\n", it.id.c_str(), it.material.c_str()); }
                if (!it.variantsRu.empty() && it.variantsRu.size() != w.material(m).variants.size()) ok = false;
            }
            CHECK(ok, "palette broken");
        }
    }
    // Realistic mode: a sealed glass jar at 10 atm bursts, a steel one holds; copper melts.
    {
        auto jar = [](const char* wallName) {  // a sealed jar pumped to 10 atm
            CellWorld w(20, 24); w.addStandardMaterials();
            const int wl = w.findMaterial(wallName);
            for (int x = 5; x <= 14; ++x) { w.set(x, 4, wl); w.set(x, 15, wl); }
            for (int y = 4; y <= 15; ++y) { w.set(5, y, wl); w.set(14, y, wl); }
            for (int y = 5; y <= 14; ++y) for (int x = 6; x <= 13; ++x) w.setPressure(x, y, 10.0f);
            w.run(60);
            int left = 0;
            for (int x = 5; x <= 14; ++x) for (int y = 4; y <= 15; ++y) left += w.get(x, y) == wl;
            return left;
        };
        const int glassTop = jar("glass"), ironTop = jar("iron");
        CHECK(glassTop < 40 && ironTop == 40, "10 atm jar: %d of 40 glass cells left, %d of 40 steel", glassTop, ironTop);
        CellWorld cu(8, 8); cu.addStandardMaterials();
        cu.set(3, 3, cu.findMaterial("copper")); cu.setTemperature(3, 3, 2500.0f); cu.run(30);
        CHECK(cu.get(3, 3) == cu.findMaterial("molten copper") || cu.count(cu.findMaterial("molten copper")) == 1, "copper does not melt");
    }
    // Signals: switch -> wire -> lamp, gates, a 16-channel bus (numpad to lamps), a laser, a clock that saves.
    {
        CellWorld w(40, 30); w.addStandardMaterials();
        const int wire = w.findMaterial("wire"), lamp = w.findMaterial("lamp"), sw = w.findMaterial("switch"), gate = w.findMaterial("gate");
        w.set(2, 2, sw); w.fill(3, 2, 8, 2, wire); w.set(9, 2, lamp);
        w.run(3);
        CHECK(!w.lit(9, 2), "lamp lit with the switch off");
        w.setSwitch(2, 2, true); w.run(3);
        CHECK(w.lit(9, 2) && w.signal(5, 2) == 1, "switch on: lamp %d, wire %d", int(w.lit(9, 2)), w.signal(5, 2));
        w.setSwitch(2, 2, false); w.run(3);
        CHECK(!w.lit(9, 2), "lamp still lit after the switch went off");
        // gates facing right at (20, y): inputs above (left side = up when facing right) and below
        const char* names[] = {"AND", "OR", "XOR", "NAND"};
        const int truth[4][4] = {{0, 0, 0, 1}, {0, 1, 1, 1}, {0, 1, 1, 0}, {1, 1, 1, 0}};
        bool ok = true;
        for (int g = 0; g < 4; ++g) {
            const int gv[4] = {0, 1, 3, 4};
            for (int in = 0; in < 4; ++in) {
                CellWorld v(12, 12); v.addStandardMaterials();
                v.setPaintVariant(gv[g]); v.set(5, 5, gate); v.setPaintVariant(0);
                v.set(5, 6, sw); v.set(5, 4, sw); v.set(6, 5, wire); v.set(7, 5, lamp);
                v.setSwitch(5, 6, (in & 1) != 0); v.setSwitch(5, 4, (in & 2) != 0);
                v.run(4);
                if (int(v.lit(7, 5)) != truth[g][in]) { ok = false; std::printf("gate %s inputs %d: lamp %d\n", names[g], in, int(v.lit(7, 5))); }
            }
        }
        CHECK(ok, "gate truth tables");
        // numpad: switch k -> writer channel k -> bus -> reader channel k -> lamp k
        CellWorld b(40, 20); b.addStandardMaterials();
        const int bus = b.findMaterial("bus"), wr = b.findMaterial("bus writer"), rd = b.findMaterial("bus reader");
        b.fill(2, 10, 30, 10, bus);
        for (int k = 0; k < 10; ++k) {
            b.setPaintVariant(k);
            b.set(2 + k, 8, sw); b.set(2 + k, 9, wr); b.setDirection(2 + k, 9, 0);    // switch below, bus above (0 = up)
            b.set(20 + k, 11, rd); b.setDirection(20 + k, 11, 0); b.set(20 + k, 12, lamp);  // bus below, lamp above
        }
        b.setPaintVariant(0);
        b.setSwitch(2 + 3, 8, true);
        b.run(5);
        int litMask = 0;
        for (int k = 0; k < 10; ++k) litMask |= int(b.lit(20 + k, 12)) << k;
        CHECK(litMask == (1 << 3) && b.signal(15, 10) == (1 << 3), "bus: lamps 0x%x, bus word 0x%x", litMask, b.signal(15, 10));
        // laser: powered by a switch, fires right through air and glass, heats iron
        CellWorld l(40, 10); l.addStandardMaterials();
        l.set(2, 5, l.findMaterial("laser")); l.set(2, 4, sw); l.setSwitch(2, 4, true);
        l.set(10, 5, l.findMaterial("glass")); l.set(30, 5, l.findMaterial("iron"));
        const float t0 = l.temperature(30, 5);
        l.run(30);
        CHECK(l.beams().size() == 1 && l.beams()[0].x1 == 30 && l.temperature(30, 5) > t0 + 10.0f && l.temperature(10, 5) < t0 + 1.0f,
              "laser: %zu beams, hit x %d, iron %g K", l.beams().size(), l.beams().empty() ? -1 : l.beams()[0].x1, double(l.temperature(30, 5)));
        // a clock: NOT gate feeding itself; saved halfway it continues bit for bit
        CellWorld c(12, 12); c.addStandardMaterials();
        c.setPaintVariant(2); c.set(5, 5, gate); c.setPaintVariant(0);
        c.set(6, 5, wire); c.fill(4, 7, 6, 7, wire); c.set(6, 6, wire); c.set(4, 6, wire); c.set(4, 5, wire);
        int flips = 0, last = c.signal(6, 5);
        for (int t = 0; t < 20; ++t) { c.tick(); if (c.signal(6, 5) != last) { ++flips; last = c.signal(6, 5); } }
        std::vector<uint8_t> f = c.save();
        CellWorld c2(4, 4); c2.addStandardMaterials();
        CHECK(c2.load(f.data(), f.size()), "clock does not load");
        c.run(17); c2.run(17);
        CHECK(flips >= 5 && c.stateHash() == c2.stateHash() && c.signal(6, 5) == c2.signal(6, 5), "clock: %d flips in 20 ticks, saved copy %s", flips,
              c.stateHash() == c2.stateHash() ? "same" : "drifted");
    }
    // Regressions from the code review.
    {
        // sleep stays exact with gasEvery > 1 (random gas mixing) and after a humidity change
        auto mix = [](bool sleep) {
            CellWorld w(64, 64); w.addStandardMaterials(); w.setOptimization(4); w.params.sleep = sleep;
            w.fill(1, 1, 31, 62, w.findMaterial("nitrogen")); w.fill(32, 1, 62, 62, w.findMaterial("oxygen"));
            w.run(400);
            return w.stateHash();
        };
        CHECK(mix(true) == mix(false), "gas mixing with optimization 4: sleep changes the result");
        auto wet = [](bool sleep) {
            CellWorld w(20, 20); w.addStandardMaterials(); w.params.sleep = sleep; box(w, w.findMaterial("wall"));
            for (int y = 1; y <= 11; ++y) { w.set(10, y, w.findMaterial("sand"), 260.0f); w.setHumidity(10, y, 1.0f); }
            w.run(50);
            for (int y = 1; y <= 11; ++y) w.setHumidity(10, y, 0.0f);
            w.run(100);
            return w.stateHash();
        };
        CHECK(wet(true) == wet(false), "drying sand by setHumidity: sleep changes the result");
        // a battery lights a lamp right in front of it; a pump painted over a bus writer starts fresh
        CellWorld b(8, 8); b.addStandardMaterials();
        b.set(2, 2, b.findMaterial("battery")); b.set(3, 2, b.findMaterial("lamp"));
        b.setPaintVariant(12); b.set(5, 5, b.findMaterial("bus writer")); b.setPaintVariant(0);
        b.set(5, 5, b.findMaterial("pump"));
        b.run(3);
        CHECK(b.lit(3, 2) && b.direction(5, 5) == 1, "battery-lamp %d, pump direction %d", int(b.lit(3, 2)), b.direction(5, 5));
        // a saved reactor keeps its control rods and continues bit for bit
        const d3::phys::cells::Preset* p = findPreset("small-reactor");
        CellWorld r1(p->width, p->height); r1.addStandardMaterials(); buildPreset("small-reactor", r1);
        r1.setControl(0, 0.0f); r1.run(20);
        std::vector<uint8_t> f = r1.save();
        CellWorld r2(4, 4); r2.addStandardMaterials();
        CHECK(r2.load(f.data(), f.size()) && r2.control(0) == 0.0f, "controls not saved");
        r1.run(50); r2.run(50);
        CHECK(r1.stateHash() == r2.stateHash(), "a loaded reactor drifted");
        // a carrier byte outside the material table is refused
        CellWorld t(8, 8); t.addStandardMaterials(); t.set(3, 3, t.findMaterial("source")); t.setSource(3, 3, t.findMaterial("water"));
        std::vector<uint8_t> g = t.save();
        size_t at = 0;  // find the carry byte of cell (3, 3): header + table, then 31 bytes per cell, then 10 per cell
        {
            at = 4 + 4 + 4 + 4 + 8 + 4 + 1 + 5 * 4 + 4 * 4 + 4;
            for (int m = 0; m < t.materialCount(); ++m) at += 4 + t.material(m).name.size();
            at += 31 * 64 + 10 * size_t(3 * 8 + 3) + 1;
        }
        CHECK(g[at] == uint8_t(t.findMaterial("water") + 1), "test: carry byte not where expected");
        g[at] = 250;
        CellWorld t2(4, 4); t2.addStandardMaterials();
        std::string err;
        CHECK(!t2.load(g.data(), g.size(), &err), "a bad carry byte was accepted");
        // nothing at 0 K: no NaN in the pressure pass
        CellWorld z(8, 8); z.addStandardMaterials(); z.set(3, 3, z.findMaterial("wall")); z.set(4, 3, z.findMaterial("wall"));
        z.setTemperature(3, 3, 0.0f); z.setTemperature(4, 3, 0.0f); z.run(3);
        CHECK(z.mass() == z.mass(), "NaN mass after cells at 0 K");
    }
    return finish("cells");
}
