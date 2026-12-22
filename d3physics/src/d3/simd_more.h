// Shuffles that d3/core/simd.h does not have. Internal to the 3D modules.
#pragma once

#include "d3/core/simd.h"

namespace d3::simd {

// a0 a1 a2 a3, b0 b1 b2 b3 -> a0 b0 a1 b1 | a2 b2 a3 b3
D3_INLINE F4 ziplo(F4 a, F4 b) {
#if D3_SIMD_SSE2
    return {_mm_unpacklo_ps(a.v, b.v)};
#elif D3_SIMD_NEON
    return {vzip1q_f32(a.v, b.v)};
#elif D3_SIMD_WASM
    return {wasm_i32x4_shuffle(a.v, b.v, 0, 4, 1, 5)};
#else
    return {{{a.v.f[0], b.v.f[0], a.v.f[1], b.v.f[1]}}};
#endif
}
D3_INLINE F4 ziphi(F4 a, F4 b) {
#if D3_SIMD_SSE2
    return {_mm_unpackhi_ps(a.v, b.v)};
#elif D3_SIMD_NEON
    return {vzip2q_f32(a.v, b.v)};
#elif D3_SIMD_WASM
    return {wasm_i32x4_shuffle(a.v, b.v, 2, 6, 3, 7)};
#else
    return {{{a.v.f[2], b.v.f[2], a.v.f[3], b.v.f[3]}}};
#endif
}
// a0 a2 b0 b2
D3_INLINE F4 evens(F4 a, F4 b) {
#if D3_SIMD_SSE2
    return {_mm_shuffle_ps(a.v, b.v, 0x88)};
#elif D3_SIMD_NEON
    return {vuzp1q_f32(a.v, b.v)};
#elif D3_SIMD_WASM
    return {wasm_i32x4_shuffle(a.v, b.v, 0, 2, 4, 6)};
#else
    return {{{a.v.f[0], a.v.f[2], b.v.f[0], b.v.f[2]}}};
#endif
}
D3_INLINE float hmax(F4 a) {
    alignas(16) float t[4];
    store(t, a);
    const float x = t[0] > t[1] ? t[0] : t[1], y = t[2] > t[3] ? t[2] : t[3];
    return x > y ? x : y;
}
D3_INLINE float hsum(F4 a) {  // (0 + 1) + (2 + 3)
#if D3_SIMD_SSE2
    const __m128 p = _mm_add_ps(a.v, _mm_shuffle_ps(a.v, a.v, 0xB1));  // 0+1 . 2+3 .
    return _mm_cvtss_f32(_mm_add_ss(p, _mm_movehl_ps(p, p)));
#elif D3_SIMD_NEON
    const float32x4_t p = vpaddq_f32(a.v, a.v);  // no way through memory: slow on small cores
    return vgetq_lane_f32(p, 0) + vgetq_lane_f32(p, 1);
#else
    alignas(16) float t[4];
    store(t, a);
    return (t[0] + t[1]) + (t[2] + t[3]);
#endif
}
// any(), one instruction on NEON instead of the four of bits()
D3_INLINE bool touched(M4 m) {
#if D3_SIMD_NEON
    return vmaxvq_u32(vreinterpretq_u32_f32(m.v)) != 0;
#else
    return bits(m) != 0;
#endif
}

}  // namespace d3::simd
