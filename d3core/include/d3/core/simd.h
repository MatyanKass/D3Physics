// D3 core: four floats at a time, with the same bits on every CPU.
//
// One thin wrapper over SSE2 (every x64 PC since 2003), NEON (every arm64 phone), WebAssembly
// SIMD and plain scalar code. Only operations that IEEE 754 defines exactly are here
// (+ - * / sqrt, comparisons, bit logic), so all four back ends give identical results; the
// solver may use F4 without breaking the determinism rules of detmath.h.
//
// Two traps this file closes:
//   * min/max: SSE, NEON and WebAssembly disagree about NaN and about -0 against +0. Here
//     min(a, b) is always "a < b ? a : b" and max(a, b) is "a > b ? a : b", like the scalar helpers.
//   * fused multiply-add: never used, and there is no function that would hide it.
//
// 32-bit ARM uses the scalar path: its NEON flushes denormals to zero, so it would differ.
// Define D3_SIMD_SCALAR to force the scalar path (tests compare it with the native one).
#pragma once

#include <cmath>
#include <cstdint>
#include <cstring>

#if defined(D3_SIMD_SCALAR)
// forced by the build
#elif defined(__SSE2__) || defined(_M_X64) || (defined(_M_IX86_FP) && _M_IX86_FP >= 2)
#define D3_SIMD_SSE2 1
#include <emmintrin.h>
#elif defined(__aarch64__) || defined(_M_ARM64)
#define D3_SIMD_NEON 1
#include <arm_neon.h>
#elif defined(__wasm_simd128__)
#define D3_SIMD_WASM 1
#include <wasm_simd128.h>
#else
#define D3_SIMD_SCALAR 1
#endif

#if defined(_MSC_VER)
#define D3_INLINE __forceinline
#else
#define D3_INLINE inline __attribute__((always_inline))
#endif

namespace d3::simd {

#if D3_SIMD_SSE2
using NativeF = __m128;
using NativeI = __m128i;
#elif D3_SIMD_NEON
using NativeF = float32x4_t;
using NativeI = int32x4_t;
#elif D3_SIMD_WASM
using NativeF = v128_t;
using NativeI = v128_t;
#else
struct NativeF { float f[4]; };
struct NativeI { int32_t i[4]; };
#endif

inline const char* backendName() {
#if D3_SIMD_SSE2
    return "SSE2";
#elif D3_SIMD_NEON
    return "NEON";
#elif D3_SIMD_WASM
    return "WebAssembly SIMD";
#else
    return "scalar";
#endif
}

struct F4 { NativeF v; };
struct I4 { NativeI v; };
struct M4 { NativeF v; };  // a mask: each lane all ones or all zeros

// ---------------------------------------------------------------- load, store, build

D3_INLINE F4 load(const float* p) {  // 16-byte aligned
#if D3_SIMD_SSE2
    return {_mm_load_ps(p)};
#elif D3_SIMD_NEON
    return {vld1q_f32(p)};
#elif D3_SIMD_WASM
    return {wasm_v128_load(p)};
#else
    return {{{p[0], p[1], p[2], p[3]}}};
#endif
}
D3_INLINE F4 loadu(const float* p) {
#if D3_SIMD_SSE2
    return {_mm_loadu_ps(p)};
#else
    return load(p);
#endif
}
D3_INLINE void store(float* p, F4 a) {  // 16-byte aligned
#if D3_SIMD_SSE2
    _mm_store_ps(p, a.v);
#elif D3_SIMD_NEON
    vst1q_f32(p, a.v);
#elif D3_SIMD_WASM
    wasm_v128_store(p, a.v);
#else
    for (int k = 0; k < 4; ++k) p[k] = a.v.f[k];
#endif
}
D3_INLINE void storeu(float* p, F4 a) {
#if D3_SIMD_SSE2
    _mm_storeu_ps(p, a.v);
#else
    store(p, a);
#endif
}
D3_INLINE F4 splat(float x) {
#if D3_SIMD_SSE2
    return {_mm_set1_ps(x)};
#elif D3_SIMD_NEON
    return {vdupq_n_f32(x)};
#elif D3_SIMD_WASM
    return {wasm_f32x4_splat(x)};
#else
    return {{{x, x, x, x}}};
#endif
}
D3_INLINE F4 zero() { return splat(0.0f); }
D3_INLINE F4 set(float a, float b, float c, float d) {
#if D3_SIMD_SSE2
    return {_mm_setr_ps(a, b, c, d)};
#elif D3_SIMD_WASM
    return {wasm_f32x4_make(a, b, c, d)};
#elif D3_SIMD_NEON
    float t[4] = {a, b, c, d};
    return {vld1q_f32(t)};
#else
    return {{{a, b, c, d}}};
#endif
}
D3_INLINE float lane(F4 a, int k) {
    alignas(16) float t[4];
    store(t, a);
    return t[k];
}

// ---------------------------------------------------------------- arithmetic

#if D3_SIMD_SSE2
D3_INLINE F4 operator+(F4 a, F4 b) { return {_mm_add_ps(a.v, b.v)}; }
D3_INLINE F4 operator-(F4 a, F4 b) { return {_mm_sub_ps(a.v, b.v)}; }
D3_INLINE F4 operator*(F4 a, F4 b) { return {_mm_mul_ps(a.v, b.v)}; }
D3_INLINE F4 operator/(F4 a, F4 b) { return {_mm_div_ps(a.v, b.v)}; }
D3_INLINE F4 sqrt(F4 a) { return {_mm_sqrt_ps(a.v)}; }
D3_INLINE F4 min(F4 a, F4 b) { return {_mm_min_ps(a.v, b.v)}; }
D3_INLINE F4 max(F4 a, F4 b) { return {_mm_max_ps(a.v, b.v)}; }
D3_INLINE F4 operator-(F4 a) { return {_mm_xor_ps(a.v, _mm_set1_ps(-0.0f))}; }
D3_INLINE F4 abs(F4 a) { return {_mm_andnot_ps(_mm_set1_ps(-0.0f), a.v)}; }
D3_INLINE M4 operator<(F4 a, F4 b) { return {_mm_cmplt_ps(a.v, b.v)}; }
D3_INLINE M4 operator<=(F4 a, F4 b) { return {_mm_cmple_ps(a.v, b.v)}; }
D3_INLINE M4 operator>(F4 a, F4 b) { return {_mm_cmpgt_ps(a.v, b.v)}; }
D3_INLINE M4 operator>=(F4 a, F4 b) { return {_mm_cmpge_ps(a.v, b.v)}; }
D3_INLINE M4 operator==(F4 a, F4 b) { return {_mm_cmpeq_ps(a.v, b.v)}; }
D3_INLINE M4 operator&(M4 a, M4 b) { return {_mm_and_ps(a.v, b.v)}; }
D3_INLINE M4 operator|(M4 a, M4 b) { return {_mm_or_ps(a.v, b.v)}; }
D3_INLINE F4 select(M4 m, F4 a, F4 b) { return {_mm_or_ps(_mm_and_ps(m.v, a.v), _mm_andnot_ps(m.v, b.v))}; }  // m ? a : b
D3_INLINE F4 maskz(M4 m, F4 a) { return {_mm_and_ps(m.v, a.v)}; }                                          // m ? a : 0
D3_INLINE int bits(M4 m) { return _mm_movemask_ps(m.v); }  // bit k: lane k
D3_INLINE I4 iset1(int32_t x) { return {_mm_set1_epi32(x)}; }
D3_INLINE I4 iloadu(const int32_t* p) { return {_mm_loadu_si128(reinterpret_cast<const __m128i*>(p))}; }
D3_INLINE void istoreu(int32_t* p, I4 a) { _mm_storeu_si128(reinterpret_cast<__m128i*>(p), a.v); }
D3_INLINE I4 operator+(I4 a, I4 b) { return {_mm_add_epi32(a.v, b.v)}; }
D3_INLINE I4 operator-(I4 a, I4 b) { return {_mm_sub_epi32(a.v, b.v)}; }
D3_INLINE I4 trunc(F4 a) { return {_mm_cvttps_epi32(a.v)}; }   // |a| < 2^31
D3_INLINE F4 tofloat(I4 a) { return {_mm_cvtepi32_ps(a.v)}; }
#elif D3_SIMD_NEON
D3_INLINE F4 operator+(F4 a, F4 b) { return {vaddq_f32(a.v, b.v)}; }
D3_INLINE F4 operator-(F4 a, F4 b) { return {vsubq_f32(a.v, b.v)}; }
D3_INLINE F4 operator*(F4 a, F4 b) { return {vmulq_f32(a.v, b.v)}; }
D3_INLINE F4 operator/(F4 a, F4 b) { return {vdivq_f32(a.v, b.v)}; }
D3_INLINE F4 sqrt(F4 a) { return {vsqrtq_f32(a.v)}; }
D3_INLINE F4 min(F4 a, F4 b) { return {vbslq_f32(vcltq_f32(a.v, b.v), a.v, b.v)}; }
D3_INLINE F4 max(F4 a, F4 b) { return {vbslq_f32(vcgtq_f32(a.v, b.v), a.v, b.v)}; }
D3_INLINE F4 operator-(F4 a) { return {vnegq_f32(a.v)}; }
D3_INLINE F4 abs(F4 a) { return {vabsq_f32(a.v)}; }
D3_INLINE M4 operator<(F4 a, F4 b) { return {vreinterpretq_f32_u32(vcltq_f32(a.v, b.v))}; }
D3_INLINE M4 operator<=(F4 a, F4 b) { return {vreinterpretq_f32_u32(vcleq_f32(a.v, b.v))}; }
D3_INLINE M4 operator>(F4 a, F4 b) { return {vreinterpretq_f32_u32(vcgtq_f32(a.v, b.v))}; }
D3_INLINE M4 operator>=(F4 a, F4 b) { return {vreinterpretq_f32_u32(vcgeq_f32(a.v, b.v))}; }
D3_INLINE M4 operator==(F4 a, F4 b) { return {vreinterpretq_f32_u32(vceqq_f32(a.v, b.v))}; }
D3_INLINE M4 operator&(M4 a, M4 b) { return {vreinterpretq_f32_u32(vandq_u32(vreinterpretq_u32_f32(a.v), vreinterpretq_u32_f32(b.v)))}; }
D3_INLINE M4 operator|(M4 a, M4 b) { return {vreinterpretq_f32_u32(vorrq_u32(vreinterpretq_u32_f32(a.v), vreinterpretq_u32_f32(b.v)))}; }
D3_INLINE F4 select(M4 m, F4 a, F4 b) { return {vbslq_f32(vreinterpretq_u32_f32(m.v), a.v, b.v)}; }
D3_INLINE F4 maskz(M4 m, F4 a) { return {vreinterpretq_f32_u32(vandq_u32(vreinterpretq_u32_f32(m.v), vreinterpretq_u32_f32(a.v)))}; }
D3_INLINE int bits(M4 m) {
    static const int32_t kShift[4] = {0, 1, 2, 3};
    uint32x4_t one = vshrq_n_u32(vreinterpretq_u32_f32(m.v), 31);
    return int(vaddvq_u32(vshlq_u32(one, vld1q_s32(kShift))));
}
D3_INLINE I4 iset1(int32_t x) { return {vdupq_n_s32(x)}; }
D3_INLINE I4 iloadu(const int32_t* p) { return {vld1q_s32(p)}; }
D3_INLINE void istoreu(int32_t* p, I4 a) { vst1q_s32(p, a.v); }
D3_INLINE I4 operator+(I4 a, I4 b) { return {vaddq_s32(a.v, b.v)}; }
D3_INLINE I4 operator-(I4 a, I4 b) { return {vsubq_s32(a.v, b.v)}; }
D3_INLINE I4 trunc(F4 a) { return {vcvtq_s32_f32(a.v)}; }
D3_INLINE F4 tofloat(I4 a) { return {vcvtq_f32_s32(a.v)}; }
#elif D3_SIMD_WASM
D3_INLINE F4 operator+(F4 a, F4 b) { return {wasm_f32x4_add(a.v, b.v)}; }
D3_INLINE F4 operator-(F4 a, F4 b) { return {wasm_f32x4_sub(a.v, b.v)}; }
D3_INLINE F4 operator*(F4 a, F4 b) { return {wasm_f32x4_mul(a.v, b.v)}; }
D3_INLINE F4 operator/(F4 a, F4 b) { return {wasm_f32x4_div(a.v, b.v)}; }
D3_INLINE F4 sqrt(F4 a) { return {wasm_f32x4_sqrt(a.v)}; }
D3_INLINE F4 min(F4 a, F4 b) { return {wasm_f32x4_pmin(b.v, a.v)}; }  // pmin(x, y) = y < x ? y : x
D3_INLINE F4 max(F4 a, F4 b) { return {wasm_f32x4_pmax(b.v, a.v)}; }  // pmax(x, y) = x < y ? y : x
D3_INLINE F4 operator-(F4 a) { return {wasm_f32x4_neg(a.v)}; }
D3_INLINE F4 abs(F4 a) { return {wasm_f32x4_abs(a.v)}; }
D3_INLINE M4 operator<(F4 a, F4 b) { return {wasm_f32x4_lt(a.v, b.v)}; }
D3_INLINE M4 operator<=(F4 a, F4 b) { return {wasm_f32x4_le(a.v, b.v)}; }
D3_INLINE M4 operator>(F4 a, F4 b) { return {wasm_f32x4_gt(a.v, b.v)}; }
D3_INLINE M4 operator>=(F4 a, F4 b) { return {wasm_f32x4_ge(a.v, b.v)}; }
D3_INLINE M4 operator==(F4 a, F4 b) { return {wasm_f32x4_eq(a.v, b.v)}; }
D3_INLINE M4 operator&(M4 a, M4 b) { return {wasm_v128_and(a.v, b.v)}; }
D3_INLINE M4 operator|(M4 a, M4 b) { return {wasm_v128_or(a.v, b.v)}; }
D3_INLINE F4 select(M4 m, F4 a, F4 b) { return {wasm_v128_bitselect(a.v, b.v, m.v)}; }
D3_INLINE F4 maskz(M4 m, F4 a) { return {wasm_v128_and(m.v, a.v)}; }
D3_INLINE int bits(M4 m) { return int(wasm_i32x4_bitmask(m.v)); }
D3_INLINE I4 iset1(int32_t x) { return {wasm_i32x4_splat(x)}; }
D3_INLINE I4 iloadu(const int32_t* p) { return {wasm_v128_load(p)}; }
D3_INLINE void istoreu(int32_t* p, I4 a) { wasm_v128_store(p, a.v); }
D3_INLINE I4 operator+(I4 a, I4 b) { return {wasm_i32x4_add(a.v, b.v)}; }
D3_INLINE I4 operator-(I4 a, I4 b) { return {wasm_i32x4_sub(a.v, b.v)}; }
D3_INLINE I4 trunc(F4 a) { return {wasm_i32x4_trunc_sat_f32x4(a.v)}; }
D3_INLINE F4 tofloat(I4 a) { return {wasm_f32x4_convert_i32x4(a.v)}; }
#else
namespace detail {
D3_INLINE float ones(bool b) { uint32_t u = b ? 0xFFFFFFFFu : 0u; float f; std::memcpy(&f, &u, 4); return f; }
D3_INLINE uint32_t u(float f) { uint32_t x; std::memcpy(&x, &f, 4); return x; }
D3_INLINE float f(uint32_t x) { float y; std::memcpy(&y, &x, 4); return y; }
}  // namespace detail
#define D3_LANES(expr) { F4 r; for (int k = 0; k < 4; ++k) r.v.f[k] = (expr); return r; }
#define D3_MASK(expr) { M4 r; for (int k = 0; k < 4; ++k) r.v.f[k] = (expr); return r; }
#define D3_ILANES(expr) { I4 r; for (int k = 0; k < 4; ++k) r.v.i[k] = (expr); return r; }
D3_INLINE F4 operator+(F4 a, F4 b) D3_LANES(a.v.f[k] + b.v.f[k])
D3_INLINE F4 operator-(F4 a, F4 b) D3_LANES(a.v.f[k] - b.v.f[k])
D3_INLINE F4 operator*(F4 a, F4 b) D3_LANES(a.v.f[k] * b.v.f[k])
D3_INLINE F4 operator/(F4 a, F4 b) D3_LANES(a.v.f[k] / b.v.f[k])
D3_INLINE F4 sqrt(F4 a) D3_LANES(std::sqrt(a.v.f[k]))
D3_INLINE F4 min(F4 a, F4 b) D3_LANES(a.v.f[k] < b.v.f[k] ? a.v.f[k] : b.v.f[k])
D3_INLINE F4 max(F4 a, F4 b) D3_LANES(a.v.f[k] > b.v.f[k] ? a.v.f[k] : b.v.f[k])
D3_INLINE F4 operator-(F4 a) D3_LANES(-a.v.f[k])
D3_INLINE F4 abs(F4 a) D3_LANES(std::fabs(a.v.f[k]))
D3_INLINE M4 operator<(F4 a, F4 b) D3_MASK(detail::ones(a.v.f[k] < b.v.f[k]))
D3_INLINE M4 operator<=(F4 a, F4 b) D3_MASK(detail::ones(a.v.f[k] <= b.v.f[k]))
D3_INLINE M4 operator>(F4 a, F4 b) D3_MASK(detail::ones(a.v.f[k] > b.v.f[k]))
D3_INLINE M4 operator>=(F4 a, F4 b) D3_MASK(detail::ones(a.v.f[k] >= b.v.f[k]))
D3_INLINE M4 operator==(F4 a, F4 b) D3_MASK(detail::ones(a.v.f[k] == b.v.f[k]))
D3_INLINE M4 operator&(M4 a, M4 b) D3_MASK(detail::f(detail::u(a.v.f[k]) & detail::u(b.v.f[k])))
D3_INLINE M4 operator|(M4 a, M4 b) D3_MASK(detail::f(detail::u(a.v.f[k]) | detail::u(b.v.f[k])))
D3_INLINE F4 select(M4 m, F4 a, F4 b) D3_LANES(detail::u(m.v.f[k]) ? a.v.f[k] : b.v.f[k])
D3_INLINE F4 maskz(M4 m, F4 a) D3_LANES(detail::u(m.v.f[k]) ? a.v.f[k] : 0.0f)
D3_INLINE int bits(M4 m) { int r = 0; for (int k = 0; k < 4; ++k) r |= int(detail::u(m.v.f[k]) >> 31) << k; return r; }
D3_INLINE I4 iset1(int32_t x) { return {{{x, x, x, x}}}; }
D3_INLINE I4 iloadu(const int32_t* p) { return {{{p[0], p[1], p[2], p[3]}}}; }
D3_INLINE void istoreu(int32_t* p, I4 a) { for (int k = 0; k < 4; ++k) p[k] = a.v.i[k]; }
D3_INLINE I4 operator+(I4 a, I4 b) D3_ILANES(int32_t(uint32_t(a.v.i[k]) + uint32_t(b.v.i[k])))
D3_INLINE I4 operator-(I4 a, I4 b) D3_ILANES(int32_t(uint32_t(a.v.i[k]) - uint32_t(b.v.i[k])))
D3_INLINE I4 trunc(F4 a) D3_ILANES(int32_t(a.v.f[k]))
D3_INLINE F4 tofloat(I4 a) D3_LANES(float(a.v.i[k]))
#undef D3_LANES
#undef D3_MASK
#undef D3_ILANES
#endif

D3_INLINE F4& operator+=(F4& a, F4 b) { a = a + b; return a; }
D3_INLINE F4& operator-=(F4& a, F4 b) { a = a - b; return a; }
D3_INLINE F4& operator*=(F4& a, F4 b) { a = a * b; return a; }
#if defined(D3_SIMD_NEON)  // one instruction; bits() takes four
D3_INLINE bool any(M4 m) { return vmaxvq_u32(vreinterpretq_u32_f32(m.v)) != 0; }
D3_INLINE bool all(M4 m) { return vminvq_u32(vreinterpretq_u32_f32(m.v)) != 0; }
#else
D3_INLINE bool any(M4 m) { return bits(m) != 0; }
D3_INLINE bool all(M4 m) { return bits(m) == 15; }
#endif
D3_INLINE F4 clamp(F4 x, F4 lo, F4 hi) { return min(max(x, lo), hi); }

// Largest whole number not above a, for |a| < 2^31.
D3_INLINE F4 floor(F4 a) {
    F4 t = tofloat(trunc(a));
    return t - maskz(t > a, splat(1.0f));
}

// Rows become columns: a = (a.x b.x c.x d.x) and so on.
D3_INLINE void transpose(F4& a, F4& b, F4& c, F4& d) {
#if D3_SIMD_SSE2
    __m128 t0 = _mm_unpacklo_ps(a.v, b.v), t1 = _mm_unpackhi_ps(a.v, b.v);
    __m128 t2 = _mm_unpacklo_ps(c.v, d.v), t3 = _mm_unpackhi_ps(c.v, d.v);
    a.v = _mm_movelh_ps(t0, t2); b.v = _mm_movehl_ps(t2, t0);
    c.v = _mm_movelh_ps(t1, t3); d.v = _mm_movehl_ps(t3, t1);
#elif D3_SIMD_NEON
    float32x4x2_t p = vtrnq_f32(a.v, b.v), q = vtrnq_f32(c.v, d.v);
    a.v = vcombine_f32(vget_low_f32(p.val[0]), vget_low_f32(q.val[0]));
    b.v = vcombine_f32(vget_low_f32(p.val[1]), vget_low_f32(q.val[1]));
    c.v = vcombine_f32(vget_high_f32(p.val[0]), vget_high_f32(q.val[0]));
    d.v = vcombine_f32(vget_high_f32(p.val[1]), vget_high_f32(q.val[1]));
#elif D3_SIMD_WASM
    v128_t t0 = wasm_i32x4_shuffle(a.v, b.v, 0, 4, 1, 5), t1 = wasm_i32x4_shuffle(a.v, b.v, 2, 6, 3, 7);
    v128_t t2 = wasm_i32x4_shuffle(c.v, d.v, 0, 4, 1, 5), t3 = wasm_i32x4_shuffle(c.v, d.v, 2, 6, 3, 7);
    a.v = wasm_i64x2_shuffle(t0, t2, 0, 2); b.v = wasm_i64x2_shuffle(t0, t2, 1, 3);
    c.v = wasm_i64x2_shuffle(t1, t3, 0, 2); d.v = wasm_i64x2_shuffle(t1, t3, 1, 3);
#else
    F4 m[4] = {a, b, c, d}, r[4];
    for (int i = 0; i < 4; ++i) for (int k = 0; k < 4; ++k) r[i].v.f[k] = m[k].v.f[i];
    a = r[0]; b = r[1]; c = r[2]; d = r[3];
#endif
}

// ---------------------------------------------------------------- four 3D vectors at once

struct V3x4 { F4 x, y, z; };
D3_INLINE V3x4 splat3(float x, float y, float z) { return {splat(x), splat(y), splat(z)}; }
D3_INLINE V3x4 operator+(V3x4 a, V3x4 b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
D3_INLINE V3x4 operator-(V3x4 a, V3x4 b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
D3_INLINE V3x4 operator*(V3x4 a, F4 s) { return {a.x * s, a.y * s, a.z * s}; }
D3_INLINE F4 dot(V3x4 a, V3x4 b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
D3_INLINE V3x4 cross(V3x4 a, V3x4 b) { return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x}; }
D3_INLINE V3x4 select(M4 m, V3x4 a, V3x4 b) { return {select(m, a.x, b.x), select(m, a.y, b.y), select(m, a.z, b.z)}; }

}  // namespace d3::simd
