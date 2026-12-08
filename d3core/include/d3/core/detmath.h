// D3 core: deterministic math for the solver.
//
// Why: sin/cos/atan2/cbrt from the system library give slightly different last bits on
// Windows (UCRT), Linux (glibc) and Android (bionic). One different bit in a solver is a
// different simulation a minute later. The functions here use only + - * / and sqrt on
// IEEE doubles in a fixed order, which every target computes identically as long as the
// build does not fuse multiply-add or enable fast-math (see d3_determinism() in
// CMakeLists.txt; tests/test_detmath.cpp checks both the flags and a golden table).
//
// Accuracy (checked in tests): sin/cos within 1 ulp of float over |x| <= 1e4 rad,
// atan2 within 2 ulp, cbrt within 1 ulp, exp/log within 1 ulp of float. Beyond |x| ~ 1e6 rad sin/cos lose accuracy
// gradually (the reduction uses a two-part pi/2), but stay deterministic.
//
// Rule for solver code: use d3::det::, never std::sin/cos/tan/atan2/exp/pow/cbrt.
// std::sqrt, std::fabs, std::floor, std::ceil are exact by IEEE and are fine.
#pragma once

#include <cmath>
#include <cstdint>
#include <cstring>

#if defined(__FAST_MATH__)
#error "D3 solver code must not be built with fast-math: it breaks bit-exact determinism"
#endif

namespace d3::det {

namespace detail {
constexpr double kPio2Hi = 1.57079632673412561417e+00;  // first 33 bits of pi/2
constexpr double kPio2Lo = 6.07710050650619224932e-11;  // pi/2 - kPio2Hi
constexpr double kTwoOverPi = 6.36619772367581382433e-01;
constexpr double kPi = 3.14159265358979323846;

// sin and cos on |r| <= pi/4, Taylor to r^15 / r^16 (error < 1e-13).
inline double sinKernel(double r) {
    double r2 = r * r;
    return r * (1.0 + r2 * (-1.0 / 6 + r2 * (1.0 / 120 + r2 * (-1.0 / 5040 + r2 * (1.0 / 362880 +
           r2 * (-1.0 / 39916800 + r2 * (1.0 / 6227020800.0 + r2 * (-1.0 / 1307674368000.0))))))));
}
inline double cosKernel(double r) {
    double r2 = r * r;
    return 1.0 + r2 * (-0.5 + r2 * (1.0 / 24 + r2 * (-1.0 / 720 + r2 * (1.0 / 40320 +
           r2 * (-1.0 / 3628800 + r2 * (1.0 / 479001600 + r2 * (-1.0 / 87178291200.0 +
           r2 * (1.0 / 20922789888000.0))))))));
}
// x = k * pi/2 + r, |r| <= pi/4. Returns k mod 4.
inline int reduce(double x, double& r) {
    double kf = std::floor(x * kTwoOverPi + 0.5);
    r = (x - kf * kPio2Hi) - kf * kPio2Lo;
    return int(int64_t(kf) & 3);
}
// atan on [0, +inf).
inline double atanPos(double a) {
    // fold [1, inf) onto [0, 1], then (tan(pi/8), 1] onto [-tan(pi/8), 0]
    bool inv = a > 1.0;
    if (inv) a = 1.0 / a;
    bool shift = a > 0.41421356237309503;
    if (shift) a = (a - 1.0) / (a + 1.0);
    double a2 = a * a;
    // odd Taylor series to a^27: |a| <= 0.4143 gives error < 2e-12
    double s = 1.0 / 27;
    for (int n = 25; n >= 1; n -= 2) s = 1.0 / n - a2 * s;
    double r = a * s;
    if (shift) r += kPi / 4;
    if (inv) r = kPi / 2 - r;
    return r;
}
}  // namespace detail

inline void sincos(float x, float& s, float& c) {
    double r;
    int q = detail::reduce(double(x), r);
    double sr = detail::sinKernel(r), cr = detail::cosKernel(r);
    switch (q) {
        case 0: s = float(sr); c = float(cr); break;
        case 1: s = float(cr); c = float(-sr); break;
        case 2: s = float(-sr); c = float(-cr); break;
        default: s = float(-cr); c = float(sr); break;
    }
}
inline float sin(float x) { float s, c; sincos(x, s, c); return s; }
inline float cos(float x) { float s, c; sincos(x, s, c); return c; }

// Angle of the vector (x, y) in (-pi, pi]; atan2(0, 0) = 0.
inline float atan2(float y, float x) {
    double ay = std::fabs(double(y)), ax = std::fabs(double(x));
    if (ay == 0.0 && ax == 0.0) return 0.0f;
    double a = ax >= ay ? detail::atanPos(ay / ax) : detail::kPi / 2 - detail::atanPos(ax / ay);
    if (x < 0) a = detail::kPi - a;
    return float(y < 0 ? -a : a);
}

// Cube root: bit-trick first guess, then Newton steps to double precision.
inline float cbrt(float x) {
    if (x == 0.0f || x != x) return x;
    double a = std::fabs(double(x));
    uint64_t b;
    std::memcpy(&b, &a, 8);
    b = b / 3 + 0x2A9F7893782DA1CEULL;  // exponent / 3, good to ~5 %
    double y;
    std::memcpy(&y, &b, 8);
    for (int k = 0; k < 5; ++k) y = y - (y * y * y - a) / (3.0 * y * y);
    return float(x < 0 ? -y : y);
}

inline float sqrt(float x) { return std::sqrt(x); }  // exact by IEEE 754 on every target

// e^x in double precision arithmetic: x = k ln2 + r, Taylor on |r| <= 0.35, exact scaling by 2^k.
inline double expd(double x) {
    if (x != x) return x;
    if (x > 709.0) return 1.7976931348623157e308;
    if (x < -745.0) return 0.0;
    double kf = std::floor(x * 1.44269504088896340736 + 0.5);
    double r = (x - kf * 6.93147180369123816490e-01) - kf * 1.90821492927058770002e-10;
    double s = 1.0 / 6227020800.0;  // 1 / 13!
    for (int n = 12; n >= 1; --n) {
        static const double inv[13] = {1.0, 1.0, 1.0 / 2, 1.0 / 6, 1.0 / 24, 1.0 / 120, 1.0 / 720, 1.0 / 5040, 1.0 / 40320,
                                       1.0 / 362880, 1.0 / 3628800, 1.0 / 39916800, 1.0 / 479001600};
        s = inv[n] + r * s;
    }
    return std::ldexp(1.0 + r * s, int(kf));
}
// Natural logarithm, x > 0: x = m 2^e with m near 1, series in (m - 1) / (m + 1).
inline double logd(double x) {
    if (!(x > 0)) return x == 0 ? -1.7976931348623157e308 : x - x + (x != x ? x : -1.7976931348623157e308);
    int e;
    double m = std::frexp(x, &e);  // m in [0.5, 1), exact
    if (m < 0.70710678118654752440) { m *= 2.0; --e; }
    double s = (m - 1.0) / (m + 1.0), s2 = s * s;
    double sum = 1.0 / 23;
    for (int n = 21; n >= 1; n -= 2) sum = 1.0 / n + s2 * sum;
    return 2.0 * s * sum + double(e) * 0.693147180559945309417;
}
inline double powd(double x, double y) { return x == 0 ? (y == 0 ? 1.0 : 0.0) : expd(y * logd(x)); }
inline float exp(float x) { return float(expd(double(x))); }
inline float log(float x) { return float(logd(double(x))); }
inline float pow(float x, float y) { return float(powd(double(x), double(y))); }

}  // namespace d3::det
