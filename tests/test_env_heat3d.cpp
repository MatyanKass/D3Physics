// Heat of the 3D environment against analytic solutions: the error function, a decaying sine,
// the contact temperature of two bodies, Neumann's melting front, latent heat, drying, radiation.
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>

#include "check.h"
#include "d3/physics/d3/environment.h"

using namespace d3;
using namespace d3::phys::dim3;

static const float kDt = 1.0f / 60;

static double worstAtoms(const EnvTotals& a, const EnvTotals& b) {
    double w = 0;
    for (size_t i = 0; i < a.atoms.size(); ++i) w = std::max(w, std::fabs(a.atoms[i] - b.atoms[i]));
    return w;
}
static uint8_t foam(Environment& e) { return uint8_t(e.addMaterial({"foam", 0.0f, 100, 1000, 0.0f, 0, 0, 0, 0, {}})); }

// A rod of cells along x inside foam: heat can only run along it.
static void rod(Environment& e, double from, double to, double h) {
    e.setSolid({from - h, -h, -h}, {to + h, 2 * h, 2 * h}, foam(e));
}

// Two halves at different temperature: T = Tc +- ... erf(x / sqrt(4 a t)) on each side, with the
// contact temperature from the effusivities sqrt(k rho c).
static void erfRod() {
    for (int k = 0; k < 2; ++k) {
        EnvParams p;
        p.cellSize = 0.05f;
        Environment e(p);
        const double h = 0.05, L = 1.6;
        rod(e, -L, L, h);
        const uint8_t left = kEnvCopper, right = k ? kEnvIron : kEnvCopper;
        e.setSolid({-L, 0, 0}, {0, h, h}, left, 400);
        e.setSolid({0, 0, 0}, {L, h, h}, right, 300);
        const EnvTotals t0 = e.totals();
        const double t = 400;  // the layer in iron is then 4 cells thick
        for (int i = 0; i < 4000; ++i) e.step(0.1f);
        const EnvMaterial *a = e.material(left), *b = e.material(right);
        const double Ca = double(a->density) * double(a->heatCapacity), Cb = double(b->density) * double(b->heatCapacity), ka = double(a->conductivity), kb = double(b->conductivity);
        const double ea = std::sqrt(ka * Ca), eb = std::sqrt(kb * Cb), Tc = (ea * 400 + eb * 300) / (ea + eb);
        double worst = 0;
        for (double x = -L + 0.5 * h; x < L; x += h) {
            const double want = x < 0 ? Tc + (400 - Tc) * std::erf(-x / std::sqrt(4 * ka / Ca * t)) : Tc + (300 - Tc) * std::erf(x / std::sqrt(4 * kb / Cb * t));
            if (std::fabs(x) < 1.2) worst = std::max(worst, std::fabs(want - double(e.solidTemperature({x, 0.5 * h, 0.5 * h}))));
        }
        const EnvTotals t1 = e.totals();
        std::printf("two halves, %s | %s after %.0f s: at most %.2f K from the error function, contact %.1f K\n", a->name.c_str(), b->name.c_str(), t, worst, Tc);
        CHECK(worst < 0.7, "error %g K of 100", worst);
        CHECK(std::fabs(t1.energy - t0.energy) < 1e-9 * std::fabs(t0.solidEnergy), "energy drifts by %g J of %g", t1.energy - t0.energy, t0.solidEnergy);
    }
}

// A sine between insulated ends dies at the rate a (pi / L)^2.
static void sineRod() {
    EnvParams p;
    p.cellSize = 0.05f;
    p.ambientTemperature = 350;
    Environment e(p);
    const double h = 0.05, L = 0.8;
    rod(e, 0, L, h);
    for (int i = 0; i < 16; ++i) e.setSolid({i * h, 0, 0}, {(i + 1) * h, h, h}, kEnvSteel, float(350 + 40 * std::cos(3.14159265358979 * (i + 0.5) / 16)));
    for (int i = 0; i < 6000; ++i) e.step(0.1f);
    const EnvMaterial* m = e.material(kEnvSteel);
    const double a = double(m->conductivity) / (double(m->density) * double(m->heatCapacity)), want = 40 * std::exp(-a * std::pow(3.14159265358979 / L, 2) * 600);
    double got = 0;
    for (int i = 0; i < 16; ++i) got += (double(e.solidTemperature({(i + 0.5) * h, 0.5 * h, 0.5 * h})) - 350) * std::cos(3.14159265358979 * (i + 0.5) / 16) / 8;
    std::printf("sine in steel after 600 s: amplitude %.3f K, series solution %.3f K\n", got, want);
    CHECK(std::fabs(got - want) < 0.01 * want, "amplitude %g against %g", got, want);
}

// Neumann's solution: ice at its melting point, the wall at x = 0 held at T1. Front at 2 l sqrt(a t),
// l exp(l^2) erf(l) = St / sqrt(pi), St = c (T1 - Tm) / latent heat.
static void meltingFront() {
    EnvParams p;
    p.cellSize = 0.05f;
    p.ambientTemperature = 273.15f;
    Environment e(p);
    const double h = 0.05, L = 1.0;
    rod(e, -2 * h, L, h);
    // a fast conductor with a huge capacity keeps the wall temperature; liquid as it is, no flow
    const int hot = e.addMaterial({"anvil", 5000, 1e5f, 1e5f, 0, 0, 0, 0, 0, {}});
    const int ice = e.addMaterial({"slow ice", 60, 917, 2090, 0, 273.15f, 3.34e5f, 60, 4186, {}});  // conducts 100 times better to save steps
    CHECK(hot > 0 && ice > 0, "materials %d %d", hot, ice);
    e.setSolid({-h, 0, 0}, {0, h, h}, uint8_t(hot), 313.15f);
    e.setSolid({0, 0, 0}, {L, h, h}, uint8_t(ice), 273.15f);
    const EnvTotals t0 = e.totals();
    const double St = 4186.0 * 40 / 3.34e5, a = 60 / (917.0 * 4186), pi = 3.14159265358979;
    double lo = 0, hi = 3;
    for (int i = 0; i < 60; ++i) { const double l = 0.5 * (lo + hi); (l * std::exp(l * l) * std::erf(l) < St / std::sqrt(pi) ? lo : hi) = l; }
    double worst = 0;
    int melted = 0, whole = 0;
    for (int i = 1; i <= 10 * 1500; ++i) {
        e.step(0.1f);
        for (const EnvEvent& v : e.events()) melted += v.kind == EnvEvent::Melted;
        if (i % 3000) continue;
        double front = 0;
        whole = 0;
        for (double x = 0.5 * h; x < L; x += h) { const double m = double(e.solidMelted({x, 0.5 * h, 0.5 * h})); front += h * m; whole += m >= 1; }
        const double want = 2 * lo * std::sqrt(a * i / 10.0);
        std::printf("  melting front after %4d s: %.4f m, Neumann %.4f m\n", i / 10, front, want);
        worst = std::max(worst, std::fabs(front - want));
    }
    CHECK(worst < 0.5 * h, "the front is %g m off", worst);
    CHECK(melted == whole && whole >= 2, "%d melting events, %d cells melted", melted, whole);
    CHECK(std::fabs(e.totals().energy - t0.energy) < 1e-9 * std::fabs(t0.solidEnergy), "energy drifts by %g J", e.totals().energy - t0.energy);
}

// A block of ice in warm air: what the air loses the ice gains, nothing is lost.
static void iceInRoom() {
    EnvParams p;
    p.ambientTemperature = 313.15f;
    Environment e(p);
    e.setSolid({-0.25, -0.25, -0.25}, {2.25, 2.25, 2.25}, foam(e));
    e.setSolid({0, 0, 0}, {2, 2, 2}, 0);
    e.setSolid({0.75, 0, 0.75}, {1.25, 0.25, 1.25}, kEnvIce, 268.15f);
    e.keepActive({0, 0, 0}, {2, 2, 2});
    const EnvTotals t0 = e.totals();
    for (int i = 0; i < 60 * 120; ++i) e.step(kDt);
    const EnvTotals t1 = e.totals();
    const double warmed = t1.solidEnergy - t0.solidEnergy, cooled = t0.gasEnergy - t1.gasEnergy;
    double skin = double(e.surfaceTemperature({0.8, 0.1, 0.8})), above = double(e.at({1, 1.8, 1}).temperature), low = double(e.at({0.2, 0.1, 0.2}).temperature);
    std::printf("ice in a closed room, 2 min: ice +%.0f J, air -%.0f J, air %.1f K above and %.1f K at the floor, skin %.1f K\n", warmed, cooled, above, low, skin);
    CHECK(warmed > 5000 && std::fabs(t1.energy - t0.energy) < 0.3, "ice took %g J, energy drifts by %g J", warmed, t1.energy - t0.energy);
    CHECK(above > low, "cold air should lie below");
    CHECK(worstAtoms(t0, t1) == 0, "atoms %g", worstAtoms(t0, t1));
    // Newton's law with the film coefficients of the model for 0.5 m^2 of open ice: between 2 and 12 W/(m^2 K)
    const double flux = warmed / 120 / 0.5 / 35;
    CHECK(flux > 2 && flux < 12, "film coefficient %g W/(m^2 K)", flux);
}

// Water on a hot plate: takes hf(steam) - hf(water) per mole out of it.
static void drying() {
    Environment e;
    e.setSolid({0, 0, 0}, {1, 0.25, 1}, kEnvCopper, 450);
    const EnvTotals t0 = e.totals();
    e.spray({0.5, 0.5, 0.5}, 0.4f, 0.5);
    const double wet = e.solidMoles({0.4, 0.1, 0.4}, "water");
    CHECK(wet > 0, "the plate stayed dry");
    for (int i = 0; i < 300; ++i) e.step(kDt);
    const EnvTotals t1 = e.totals();
    double left = 0, T = 0;  // the plate as a whole: the wet places are colder
    for (double x = 0.125; x < 1; x += 0.25) for (double z = 0.125; z < 1; z += 0.25) { left += e.solidMoles({x, 0.1, z}, "water"); T += double(e.solidTemperature({x, 0.1, z})) / 16; }
    const double taken = 0.5 / 0.018015 * (285830 - 241826 + 34 * (450 - 298));  // J: water of 298 K to steam of 450 K
    const EnvMaterial* m = e.material(kEnvCopper);
    const double want = 450 - taken / (0.25 * double(m->density) * double(m->heatCapacity));
    std::printf("half a litre on a hot plate: %.3g mol left after 5 s, plate %.2f K (heat of evaporation alone: %.2f K)\n", left, T, want);
    CHECK(left < 0.01, "%g mol of water are left", left);
    CHECK(T < want + 0.05 && T > want - 0.3, "plate %g K, expected a little below %g", T, want);
    CHECK(worstAtoms(t0, t1) < 1e-9, "atoms %g", worstAtoms(t0, t1));
    CHECK(std::fabs(t1.energy - t0.energy) < 1e-6 * t0.solidEnergy, "energy drifts by %g J", t1.energy - t0.energy);
}

// Radiation: a callback heats a plate at the rate e q / (rho c h); a hot plate cools by e s T^4.
static float sun(void*, const DVec3&, Vec3 n) { return n.y > 0.5f ? 1000.0f : 0.0f; }
static void radiation() {
    Environment e;
    const int black = e.addMaterial({"black plate", 400, 1000, 1000, 1.0f, 0, 0, 0, 0, {}});
    e.setSolid({0, 0, 0}, {1, 0.25, 1}, uint8_t(black));
    e.setRadiant(sun, nullptr);
    for (int i = 0; i < 600; ++i) e.step(kDt);
    const double T = double(e.solidTemperature({0.4, 0.1, 0.4})), want = 293.15 + 1000.0 * 10 / (1000.0 * 1000 * 0.25);
    std::printf("1 kW/m^2 for 10 s: +%.4f K, by hand +%.4f K\n", T - 293.15, want - 293.15);
    CHECK(std::fabs(T - want) < 0.03 * (want - 293.15), "T %g against %g", T, want);

    Environment g;
    const int gb = g.addMaterial({"black plate", 400, 1000, 1000, 1.0f, 0, 0, 0, 0, {}});
    g.setSolid({0, 0, 0}, {0.25, 0.25, 0.25}, uint8_t(gb), 1200);
    for (int i = 0; i < 120; ++i) g.step(kDt);
    const double power = g.totals().radiatedEnergy / 2, by = 5.670374e-8 * (std::pow(1200.0, 4) - std::pow(293.15, 4)) * 6 * 0.0625;
    double shown = 0;
    for (const EnvEmitter& m : g.emitters()) shown += double(m.power);
    std::printf("a black cube of 1200 K shines with %.1f kW, Stefan and Boltzmann %.1f kW, emitters say %.1f kW\n", power / 1000, by / 1000, shown / 1000);
    CHECK(std::fabs(power - by) < 0.03 * by, "%g W against %g W", power, by);
    CHECK(std::fabs(shown - by) < 0.06 * by, "emitters %g W against %g W", shown, by);
}

// Hot plate below, air above: a warm layer rises; the heat of plate, air and ledger adds up.
static void hotPlate() {
    Environment e;
    e.setSolid({0, 0, 0}, {2, 0.25, 2}, kEnvSteel, 500);
    const EnvTotals t0 = e.totals();
    for (int i = 0; i < 900; ++i) e.step(kDt);
    const EnvTotals t1 = e.totals();
    const double lost = t0.solidEnergy - t1.solidEnergy, loss = lost - t1.radiatedEnergy;
    double w = 0;
    for (double x = 0; x < 2; x += 0.25) for (double z = 0; z < 2; z += 0.25) w = std::max(w, double(e.at({x + 0.1, 1.0, z + 0.1}).velocity.y));
    std::printf("steel plate of 500 K: lost %.0f J in 15 s, %.0f J of them as radiation; air above rises at up to %.2f m/s\n", lost, t1.radiatedEnergy, w);
    const double shine = 0.7 * 5.670374e-8 * (std::pow(500.0, 4) - std::pow(293.15, 4)) * 10 * 15, film = loss / (10 * 15 * 207);  // 10 m^2 of surface
    CHECK(std::fabs(t1.radiatedEnergy - shine) < 0.05 * shine, "radiation %g J against %g J", t1.radiatedEnergy, shine);
    CHECK(film > 5 && film < 15, "convection %g W/(m^2 K)", film);  // textbooks: 5 .. 10 for a plate of this size
    CHECK(w > 0.2 && w < 5, "air above rises at %g m/s", w);
    CHECK(std::fabs(t1.energy - t0.energy) < 1e-6 * lost + 0.5, "energy drifts by %g J", t1.energy - t0.energy);
}

template <class F> static void timed(const char* name, F&& f) {
    const auto t0 = std::chrono::steady_clock::now();
    f();
    std::printf("  [%s %.2f s]\n", name, std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
}
int main() {
    timed("erfRod", erfRod);
    timed("sineRod", sineRod);
    timed("meltingFront", meltingFront);
    timed("iceInRoom", iceInRoom);
    timed("drying", drying);
    timed("radiation", radiation);
    timed("hotPlate", hotPlate);
    return finish("env_heat3d");
}
