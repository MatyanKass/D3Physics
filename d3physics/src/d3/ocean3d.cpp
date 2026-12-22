// D3 Physics 3D: the analytic sea. Sum of trochoidal waves (Gerstner 1802), a pure function of place and
// time. Spectrum: Pierson & Moskowitz 1964, https://doi.org/10.1029/JZ069i024p05181.
#include <algorithm>
#include <cmath>

#include "water3d_impl.h"

namespace d3::phys::dim3 {

namespace {
constexpr double kTwoPi = 6.28318530717958647693;
double tanhd(double x) { if (x > 20) return 1; const double e = det::expd(-2 * x); return (1 - e) / (1 + e); }
// sin and cos of k . x - omega t + phase; the reduction is done in doubles, so it is exact far out and late
void turn(const OceanWave& w, double x, double z, double t, float& s, float& c) {
    const double ph = double(w.k) * (double(w.dirX) * x + double(w.dirZ) * z) - double(w.omega) * t + double(w.phase);
    det::sincos(float(ph - std::floor(ph / kTwoPi) * kTwoPi), s, c);
}
}  // namespace

void Ocean::add(float amplitude, float wavelength, float dir, float phase) {
    if (!(amplitude >= 0) || !(wavelength > 1e-3f) || !std::isfinite(amplitude) || !std::isfinite(wavelength) || !std::isfinite(dir) || !std::isfinite(phase)) return;
    OceanWave w;
    w.amplitude = amplitude;
    w.k = float(kTwoPi / double(wavelength));
    w.omega = float(std::sqrt(double(gravity) * double(w.k) * tanhd(double(w.k) * double(maxf(depth, 0.01f)))));
    det::sincos(dir, w.dirZ, w.dirX);
    w.phase = phase;
    waves.push_back(w);
}

Ocean Ocean::wind(float speed, float dir, int count, uint32_t seed, float depth, float longest) {
    Ocean o;
    o.depth = depth;
    count = std::max(1, std::min(count, 64));
    speed = clampf(speed, 0.5f, 40.0f);
    // S(omega) = alpha g^2 / omega^5 exp(-1.25 (op / omega)^4); its integral up to omega is known, so the
    // waves get equal shares of the energy
    const double g = double(o.gravity), op = 0.855 * g / double(speed), alpha = 0.0081;
    const double all = alpha * g * g / (5.0 * op * op * op * op);
    // the cut-off: long waves the place has no room for are left out with their energy
    const double kmin = kTwoPi / double(maxf(longest, 0.1f)), omin = std::sqrt(g * kmin);
    const double lost = det::expd(-1.25 * det::powd(op / omin, 4.0));
    for (int i = 0; i < count; ++i) {
        const double q = lost + (1 - lost) * (double(i) + 0.5) / double(count) * 0.97;
        const double om = op / std::sqrt(std::sqrt(-det::logd(q) / 1.25));
        // half of the waves within +-25 degrees of the wind, all within +-60
        const float r = 2 * noise01(seed, uint64_t(i) * 3 + 1) - 1;
        const float a = dir + r * (0.4f + 0.65f * std::fabs(r));
        o.add(float(std::sqrt(2 * all * (1 - lost) / double(count))), float(kTwoPi * g / (om * om)), a, float(kTwoPi) * noise01(seed, uint64_t(i) * 3 + 2));
    }
    // together the crests must not become loops
    float steep = 0;
    for (const OceanWave& w : o.waves) steep += w.amplitude * w.k;
    if (steep > 0.9f) o.choppiness = 0.9f / steep;
    return o;
}

Vec3 Ocean::displacement(double x, double z, double t) const {
    Vec3 d;
    for (const OceanWave& w : waves) {
        float s, c;
        turn(w, x, z, t, s, c);
        d.x -= choppiness * w.amplitude * w.dirX * s;
        d.z -= choppiness * w.amplitude * w.dirZ * s;
        d.y += w.amplitude * c;
    }
    return d;
}

float Ocean::height(double x, double z, double t, float from, float to) const {
    // look for the point of the calm sea that is here now
    double px = x, pz = z;
    float y = 0;
    for (int round = 0; round < 4; ++round) {
        Vec3 d;
        for (const OceanWave& w : waves) {
            const float l = float(kTwoPi) / w.k;
            if (!(l >= from && l < to)) continue;
            float s, c;
            turn(w, px, pz, t, s, c);
            d.x -= choppiness * w.amplitude * w.dirX * s;
            d.z -= choppiness * w.amplitude * w.dirZ * s;
            d.y += w.amplitude * c;
        }
        px = x - double(d.x);
        pz = z - double(d.z);
        y = d.y;
        if (choppiness == 0) break;
    }
    return y;
}

Vec3 Ocean::velocity(double x, double z, double t, float below) const {
    Vec3 v;
    below = maxf(below, 0.0f);
    for (const OceanWave& w : waves) {
        float s, c;
        turn(w, x, z, t, s, c);
        const float a = w.amplitude * w.omega * float(det::expd(-double(w.k) * double(below)));
        v.x += a * w.dirX * c;
        v.z += a * w.dirZ * c;
        v.y += a * s;
    }
    return v;
}

float Ocean::significantHeight() const {
    double m = 0;
    for (const OceanWave& w : waves) m += 0.5 * double(w.amplitude) * double(w.amplitude);
    return float(4 * std::sqrt(m));
}

}  // namespace d3::phys::dim3
