// The functions of <cmath> whose last bits differ between C libraries, made of + - * / and sqrt only: the models and
// textures come out with the same bytes from every compiler and processor. Needs -ffp-contract=off (CMakeLists.txt).
// Error about 1e-13; angles up to 1e5 rad. The way is that of d3core/include/d3/core/detmath.h, in double.
#pragma once

#include <cmath>
#include <cstdint>
#include <cstring>

namespace models::det {

constexpr double kHalfPi = 1.57079632679489661923;

inline double wave(double x, int quarter) {       // sin(x + quarter * pi / 2)
    const double k = std::floor(x / kHalfPi + 0.5), r = (x - k * 1.57079632673412561417e+00) - k * 6.07710050650619224932e-11, s = r * r;
    const int q = int((int64_t(k) + quarter) & 3);
    const double v = q & 1 ? 1 + s * (-0.5 + s * (1.0 / 24 + s * (-1.0 / 720 + s * (1.0 / 40320 + s * (-1.0 / 3628800 + s * (1.0 / 479001600 + s * (-1.0 / 87178291200.0)))))))
                           : r * (1 + s * (-1.0 / 6 + s * (1.0 / 120 + s * (-1.0 / 5040 + s * (1.0 / 362880 + s * (-1.0 / 39916800 + s * (1.0 / 6227020800.0 + s * (-1.0 / 1307674368000.0))))))));
    return q & 2 ? -v : v;
}
inline double sin(double x) { return wave(x, 0); }
inline double cos(double x) { return wave(x, 1); }
inline double tan(double x) { return wave(x, 0) / wave(x, 1); }
inline double hypot(double x, double y) { return std::sqrt(x * x + y * y); }
inline double atan2(double y, double x) {
    const double ay = std::fabs(y), ax = std::fabs(x);
    if (ay == 0 && ax == 0) return 0;
    const bool steep = ay > ax; double a = steep ? ax / ay : ay / ax;
    const bool shift = a > 0.41421356237309503; if (shift) a = (a - 1) / (a + 1);
    const double s = a * a; double r = 1.0 / 31;
    for (int n = 29; n >= 1; n -= 2) r = 1.0 / n - s * r;
    r *= a;
    if (shift) r += kHalfPi / 2;
    if (steep) r = kHalfPi - r;
    if (x < 0) r = 2 * kHalfPi - r;
    return y < 0 ? -r : r;
}
inline double acos(double x) { return atan2(std::sqrt(std::fmax(0.0, (1 - x) * (1 + x))), x); }
inline double power2(int k) { double r; const uint64_t b = uint64_t(k + 1023) << 52; std::memcpy(&r, &b, 8); return r; }
inline double exp(double x) {
    if (x < -700) return 0;
    if (x > 700) x = 700;
    const double k = std::floor(x * 1.44269504088896340736 + 0.5), r = (x - k * 6.93147180369123816490e-01) - k * 1.90821492927058770002e-10;
    double s = 1; for (int n = 13; n >= 1; --n) s = 1 + s * r / n;
    return s * power2(int(k));
}
inline double log(double x) {                      // x > 0 and not denormal
    uint64_t b; std::memcpy(&b, &x, 8); int e = int(b >> 52) - 1023; b = (b & 0xFFFFFFFFFFFFFull) | (1023ull << 52); double m; std::memcpy(&m, &b, 8);
    if (m > 1.41421356237309505) { m /= 2; ++e; }
    const double t = (m - 1) / (m + 1), s = t * t; double r = 1.0 / 23;
    for (int n = 21; n >= 1; n -= 2) r = 1.0 / n + s * r;
    return 2 * t * r + e * 6.93147180559945309417e-01;
}
inline double pow(double x, double y) { return x <= 0 ? 0.0 : exp(y * log(x)); }

}  // namespace models::det
