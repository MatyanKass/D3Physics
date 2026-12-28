// The equations of one parcel of hot gas (internal header of HotGas; the tests call them directly).
//
// A parcel is a ball of ideal gas at the pressure of its surroundings that carries mass, heat above the
// ambient temperature, soot and unburnt fuel. It grows by taking in air (entrainment hypothesis of
// B. R. Morton, G. Taylor, J. S. Turner, "Turbulent gravitational convection from maintained and
// instantaneous sources", Proc. R. Soc. A 234, 1956, https://doi.org/10.1098/rspa.1956.0011).
#pragma once

#include <cstdint>
#include <cstring>

#include "d3/core/detmath.h"
#include "d3/physics/d3/math3.h"

namespace d3::phys::dim3::hot {

constexpr float kPiF = 3.14159265358979f;
constexpr double kCp = 1100.0;           // J/(kg K), one value for air and products
constexpr float kMolar = 0.029f;         // kg/mol
constexpr float kGas = 8.314462618f;     // J/(mol K)
constexpr float kSigma = 5.670374e-8f;   // W/(m^2 K^4)
constexpr float kG = 9.81f;
constexpr float kEntrain = 0.30f;        // Morton, Taylor, Turner: 0.25 .. 0.34
constexpr float kDraw = 1.35f;           // puffs() shows parcels of a fireball this much larger, so that they close up
constexpr float kDecay = 0.6f;           // Cq of dq/dt = -q^2 / (Cq b): a closure of ours, not measured

inline float airDensity(float pressure, float T) { return pressure * kMolar / (kGas * T); }
inline float temperatureOf(double mass, double heat, float ambient) { return mass > 0 ? ambient + float(heat / (mass * kCp)) : ambient; }
inline float volumeOf(double mass, float T, float pressure) { return float(mass) * kGas * T / (pressure * kMolar); }
// Radius of a ball. Its own cube root, single precision: det::cbrt takes five Newton steps in double and
// every parcel needs this twice a step. A bit trick (about 3 % off), then three Newton steps with the
// four basic operations only, so the bits are the same on every machine.
inline float radiusOf(float volume) {
    const float a = volume * (3.0f / (4.0f * kPiF));
    if (!(a > 1e-30f) || !(a < 1e30f)) return a > 0 ? det::cbrt(a) : 0.0f;
    uint32_t bits;
    std::memcpy(&bits, &a, 4);
    bits = bits / 3 + 0x2A514067u;
    float y;
    std::memcpy(&y, &bits, 4);
    for (int i = 0; i < 3; ++i) y -= (y * y * y - a) / (3.0f * y * y);
    return y;
}

// Air taken in during dt through an area that moves at `relative` m/s through it and is stirred at q m/s.
// A parcel lighter than the air takes in less: the flux goes with sqrt(rho_air rho_parcel) (F. P. Ricou,
// D. B. Spalding, J. Fluid Mech. 11, 1961); warmth = T / ambient = rho_air / rho_parcel.
inline float entrained(float rhoAir, float warmth, float area, float relative, float q, float alpha, float dt) {
    return rhoAir / std::sqrt(maxf(warmth, 0.25f)) * area * alpha * std::sqrt(relative * relative + q * q) * dt;
}
// The turbulence of a parcel of radius b dies down; exact for constant b.
inline float decayed(float q, float b, float dt) { return q / (1.0f + q * dt / (kDecay * b)); }

// Momentum of the parcel and of the air it shoves aside (half its displaced mass), relative to the
// surrounding air w: d[(m + rho V / 2) w]/dt = (rho V - m) g - drag. mass and volume are old and new,
// so what was taken in (at rest in the surrounding air) slows the parcel. Drag is implicit.
inline Vec3 momentumStep(Vec3 w, float massOld, float volumeOld, float massNew, float volumeNew, float rhoAir, float g, float dragArea, float dt) {
    const float inOld = massOld + 0.5f * rhoAir * volumeOld, inNew = massNew + 0.5f * rhoAir * volumeNew;
    Vec3 p = w * inOld;
    p.y += (rhoAir * volumeNew - massNew) * g * dt;
    Vec3 v = p * (1.0f / inNew);
    const float k = 0.5f * rhoAir * dragArea * length(v) * dt / inNew;
    return v * (1.0f / (1.0f + k));
}

// Radiation of a grey surface: one Newton step of backward Euler from T, so it cannot fall below the root.
// k = emissivity * area * sigma, W/K^4; heatCapacity: m cp, J/K. Returns the new temperature.
inline float radiate(float T, float ambient, float k, double heatCapacity, float dt) {
    if (!(T > ambient) || !(heatCapacity > 0)) return T;
    const double h = double(k) * double(dt) / heatCapacity, x = double(T), a = double(ambient);
    const double f = h * (x * x * x * x - a * a * a * a), next = x - f / (1.0 + 4.0 * h * x * x * x);
    return float(next > a ? next : a);
}
// Emissivity of a parcel of radius b with soot of extinction kappa (1/m): half a black body when opaque.
inline float emissivity(float kappa, float b) { return 0.5f * (1.0f - det::exp(-kappa * 1.2f * b)); }

// Saturation pressure of water vapour, Pa (Magnus form, coefficients of Alduchov and Eskridge 1996), T in K.
inline float saturation(float T) { const float c = clampf(T, 200.0f, 372.0f) - 273.15f; return 610.94f * det::exp(17.625f * c / (c + 243.04f)); }
// kg of vapour per kg of air at that vapour pressure.
inline float mixingRatio(float vapour, float pressure) { return 0.622f * vapour / maxf(pressure - vapour, 0.05f * pressure); }
// Air that expands without heat from p to p - drop: how far its vapour is above saturation then (> 0: fog forms).
inline float supersaturation(float T, float humidity, float drop, float pressure) {
    const float share = maxf(1 - drop / pressure, 0.05f), cold = T * det::pow(share, 0.2857f);
    return humidity * saturation(T) * share / saturation(cold) - 1;
}
// The lowest pressure behind the front of a blast, below the ambient one, Pa, at Z = R / W^(1/3) (H. L. Brode's fit:
// 0.35 bar / Z beyond Z = 1.6), and how long the suction lasts, s (0.0104 W^(1/3) s, K. W. Naumenko, I. G. Petrovski).
inline float suction(float W3, float R) { return 35000.0f * minf(W3 / maxf(R, 1e-3f), 1 / 1.6f); }
inline float suctionTime(float W3) { return 0.0104f * W3; }
// Share of the dust that a gust still lifts from wet ground: the threshold speed grows with the water w in percent of
// the mass as sqrt(1 + 1.21 (w - 1)^0.68) (F. Fecan, B. Marticorena, G. Bergametti, Ann. Geophysicae 17, 1999, sandy
// soil), the lifted mass goes with the inverse square of it. Soaked ground is taken as 20 % water.
inline float dustShare(float wet) { const float w = 20.0f * clampf(wet, 0, 1) - 1; return w > 0 ? 1 / (1 + 1.21f * det::pow(w, 0.68f)) : 1.0f; }

// Wood, damp 0 (dry in the air) .. 1 (green, or long in the rain): kg of water per kg of wood; and the heat of its fire
// against that of dry wood. Each kg of water takes 4 MJ to boil and to heat its steam to 1000 K out of 18.5 MJ/kg, and
// wet wood gives its gas off more slowly, here as 1 / (1 + 2.5 u) (tuned; damp wood burns about half as fast).
inline float moisture(float damp) { return 0.1f + 0.5f * clampf(damp, 0, 1); }
inline float woodFire(float damp) { const float u = moisture(damp); return (18.5f - 4 * u) / 18.1f * 1.25f / (1 + 2.5f * u); }

// Hill's spherical vortex (M. J. M. Hill, "On a spherical vortex", Phil. Trans. R. Soc. A 185, 1894) seen
// from the vortex, in the unit ball, y upwards: rise speed U over radius R gives rate = U / R.
inline Vec3 hillVelocity(Vec3 p, float rate) {
    const float k = 1.5f * rate, across = p.x * p.x + p.z * p.z;
    return {k * p.x * p.y, k * (1.0f - 2.0f * across - p.y * p.y), k * p.z * p.y};
}
// One step of the classical Runge-Kutta rule, kept inside the ball.
inline Vec3 hillStep(Vec3 p, float rate, float dt) {
    const Vec3 a = hillVelocity(p, rate), b = hillVelocity(p + a * (0.5f * dt), rate), c = hillVelocity(p + b * (0.5f * dt), rate), d = hillVelocity(p + c * dt, rate);
    Vec3 next = p + (a + b * 2 + c * 2 + d) * (dt / 6);
    const float r = length(next);
    if (r > 1.0f) next = next * (1.0f / r);
    return next;
}

// Numbers 0 <= x < 1 from a counter: no state, so no order of calls to get wrong (splitmix64).
inline float random01(uint64_t seed, uint32_t blast, uint32_t puff, uint32_t which) {
    uint64_t z = seed + 0x9E3779B97F4A7C15ULL * (1 + (uint64_t(blast) << 40 | uint64_t(puff) << 8 | which));
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    z ^= z >> 31;
    return float(z >> 40) * (1.0f / 16777216.0f);
}

}  // namespace d3::phys::dim3::hot
