// Helpers of the fire tests: a room, a mixed cloud, flame temperatures by hand, timed parts.
#pragma once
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

[[maybe_unused]] static const float kDt = 1.0f / 60;
[[maybe_unused]] static const double R = 8.314462618;

[[maybe_unused]] static double worstAtoms(const EnvTotals& a, const EnvTotals& b) {
    double w = 0;
    for (size_t i = 0; i < a.atoms.size(); ++i) w = std::max(w, std::fabs(a.atoms[i] - b.atoms[i]));
    return w;
}
[[maybe_unused]] static uint8_t foam(Environment& e) { return uint8_t(e.addMaterial({"foam", 0.0f, 100, 1000, 0.0f, 0, 0, 0, 0, {}})); }
[[maybe_unused]] static void room(Environment& e, DVec3 lo, DVec3 hi) {
    const double h = double(e.params.cellSize);
    e.setSolid({lo.x - h, lo.y - h, lo.z - h}, {hi.x + h, hi.y + h, hi.z + h}, foam(e));
    e.setSolid(lo, hi, 0);
    e.keepActive(lo, hi);
}
template <class F> [[maybe_unused]] static void eachCell(double h, DVec3 lo, DVec3 hi, F&& f) {
    for (double z = lo.z + 0.5 * h; z < hi.z; z += h) for (double y = lo.y + 0.5 * h; y < hi.y; y += h) for (double x = lo.x + 0.5 * h; x < hi.x; x += h) f(DVec3{x, y, z});
}
// Fuel until it makes up the share x of the molecules.
[[maybe_unused]] static double premix(Environment& e, DVec3 lo, DVec3 hi, const char* fuel, double x) {
    const double h = double(e.params.cellSize), n = 101325 / (R * 293.15) * h * h * h * x / (1 - x);
    double sum = 0;
    eachCell(h, lo, hi, [&](const DVec3& p) { e.addGas(p, 0, fuel, n, 293.15f); sum += n; });
    return sum;
}

// Enthalpies from the heat capacities of the set, added up here once more.
struct Gas { double n, cp, slope; };
[[maybe_unused]] static double heatUp(const std::vector<Gas>& g, double T0, double T1, bool constantVolume) {
    double s = 0;
    auto up = [](const Gas& x, double T) { const double t = T - 298.15; return t * (x.cp + 0.5 * x.slope * t); };
    for (const Gas& x : g) s += x.n * (up(x, T1) - up(x, T0) - (constantVolume ? R * (T1 - T0) : 0));
    return s;
}
[[maybe_unused]] static double flameTemperature(const std::vector<Gas>& products, double heat, bool constantVolume) {
    double lo = 300, hi = 6000;
    for (int i = 0; i < 60; ++i) { const double T = 0.5 * (lo + hi); (heatUp(products, 293.15, T, constantVolume) < heat ? lo : hi) = T; }
    return lo;
}

static const char* only = nullptr;  // run just this part
template <class F> static void timed(const char* name, F&& f) {
    if (only && std::string(only) != name) return;
    const auto t0 = std::chrono::steady_clock::now();
    f();
    std::printf("  [%s %.2f s]\n", name, std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
}
