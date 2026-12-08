// Deterministic math: accuracy against the system library, build flags (no fused
// multiply-add), and a golden hash of a value table that must match on every platform.
#include <cinttypes>
#include <cmath>
#include <cstring>

#include "check.h"
#include "d3/core/detmath.h"
#include "d3/core/hash.h"
#include "d3/core/math.h"

using namespace d3;

static double ulps(float got, double want) {
    float w = float(want);
    float next = std::nextafter(w, w > 0 ? 1e30f : -1e30f);
    double u = std::fabs(double(next) - double(w));
    return u > 0 ? std::fabs(double(got) - want) / u : 0;
}

int main() {
    // 1. sin / cos over +-1e4 rad.
    double worstS = 0, worstC = 0;
    Rng r(1);
    for (int i = 0; i < 400000; ++i) {
        float x = i < 200000 ? r.range(-7.0f, 7.0f) : r.range(-1e4f, 1e4f);
        float s, c;
        det::sincos(x, s, c);
        double es = std::fabs(double(s) - std::sin(double(x))), ec = std::fabs(double(c) - std::cos(double(x)));
        if (es > worstS) worstS = es;
        if (ec > worstC) worstC = ec;
    }
    CHECK(worstS < 6e-8, "sin: worst absolute error %g", worstS);
    CHECK(worstC < 6e-8, "cos: worst absolute error %g", worstC);
    CHECK(det::sin(0.0f) == 0.0f && det::cos(0.0f) == 1.0f, "sin(0), cos(0) not exact");
    {
        float s, c;
        det::sincos(1.2345f, s, c);
        CHECK(std::fabs(s * s + c * c - 1.0f) < 2e-7f, "sin^2 + cos^2 = %.9g", double(s * s + c * c));
    }

    // 2. atan2 in all quadrants and on the axes.
    double worstA = 0;
    for (int i = 0; i < 400000; ++i) {
        float y = r.range(-10.0f, 10.0f), x = r.range(-10.0f, 10.0f);
        if (i % 7 == 0) x *= 1e-4f;
        if (i % 11 == 0) y *= 1e-4f;
        double e = ulps(det::atan2(y, x), std::atan2(double(y), double(x)));
        if (e > worstA) worstA = e;
    }
    CHECK(worstA <= 1.01, "atan2: worst error %g ulp", worstA);
    CHECK(det::atan2(0.0f, 0.0f) == 0.0f, "atan2(0, 0)");
    CHECK(det::atan2(0.0f, 1.0f) == 0.0f && det::atan2(0.0f, -1.0f) == float(3.14159265358979323846), "atan2 on the X axis");
    CHECK(det::atan2(1.0f, 0.0f) == float(1.57079632679489661923) && det::atan2(-1.0f, 0.0f) == -float(1.57079632679489661923), "atan2 on the Y axis");

    // 3. cbrt across 30 orders of magnitude.
    double worstR = 0;
    for (int i = 0; i < 200000; ++i) {
        float x = std::ldexp(r.range(0.5f, 1.0f), int(r.range(-50.0f, 50.0f)));
        if (i & 1) x = -x;
        double e = ulps(det::cbrt(x), std::cbrt(double(x)));
        if (e > worstR) worstR = e;
    }
    CHECK(worstR <= 1.01, "cbrt: worst error %g ulp", worstR);
    CHECK(det::cbrt(27.0f) == 3.0f && det::cbrt(-8.0f) == -2.0f && det::cbrt(0.0f) == 0.0f, "cbrt exact cases");

    // 3b. exp, log, pow.
    {
        double worstE = 0, worstL = 0;
        for (int i = 0; i < 200000; ++i) {
            float x = r.range(-80.0f, 80.0f);
            double e = ulps(det::exp(x), std::exp(double(x)));
            if (e > worstE) worstE = e;
            float y = std::ldexp(r.range(0.5f, 1.0f), int(r.range(-60.0f, 60.0f)));
            double l = ulps(det::log(y), std::log(double(y)));
            if (l > worstL) worstL = l;
        }
        CHECK(worstE <= 1.01, "exp: worst error %g ulp", worstE);
        CHECK(worstL <= 1.01, "log: worst error %g ulp", worstL);
        CHECK(det::exp(0.0f) == 1.0f && det::log(1.0f) == 0.0f, "exp(0), log(1) not exact");
        CHECK(std::fabs(det::expd(1.0) - 2.718281828459045) < 1e-15, "e = %.17g", det::expd(1.0));
        CHECK(std::fabs(det::powd(2.0, 10.0) - 1024.0) < 1e-10, "2^10 = %.17g", det::powd(2.0, 10.0));
    }

    // 4. Build flags: a * b + c must be rounded twice, not fused. With these values the
    //    fused result is 2^-60, the correctly non-fused one is exactly 0.
    {
        volatile double a = 1.0 + std::ldexp(1.0, -30), b = 1.0 - std::ldexp(1.0, -30), c = -1.0;
        double fused = std::fma(a, b, c);
        double plain = a * b + c;
        CHECK(fused != 0.0, "test values do not separate fused from non-fused");
        CHECK(plain == 0.0, "the compiler fused a*b+c (got %g): build without FMA contraction", plain);
        volatile float fa = 1.0f + std::ldexp(1.0f, -13), fb = 1.0f - std::ldexp(1.0f, -13), fc = -1.0f;
        float fplain = fa * fb + fc;
        CHECK(fplain == 0.0f, "float a*b+c fused or evaluated in higher precision (got %g)", double(fplain));
    }

    // 5. Golden table: the exact bits of a few thousand results. Same hash on every
    //    platform = the functions are bit-identical there.
    StateHash h;
    Rng g(2026);
    for (int i = 0; i < 4096; ++i) {
        float x = g.range(-100.0f, 100.0f), y = g.range(-3.0f, 3.0f);
        float s, c;
        det::sincos(x, s, c);
        h.f32(s); h.f32(c); h.f32(det::atan2(y, x)); h.f32(det::cbrt(x * y)); h.f32(det::sqrt(std::fabs(x)));
        h.f32(det::exp(y * 10.0f)); h.f32(det::log(std::fabs(x) + 1e-3f));
    }
    const uint64_t golden = 0x0c288e479c3c7e70ULL;
    std::printf("math table hash: 0x%016" PRIx64 "\n", h.value());
    CHECK(h.value() == golden, "math table hash 0x%016" PRIx64 " differs from golden 0x%016" PRIx64, h.value(), golden);
    return finish("detmath");
}
