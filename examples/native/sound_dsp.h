// The small parts that the sounds are made of. Everything inside runs at kRate, in blocks of kBlock samples.
#pragma once
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

namespace app::snd {

constexpr float kRate = 48000, kPi = 3.14159265f, kAir = 343;   // Hz; m/s, 20 C
constexpr int kBlock = 64;

inline float clamp(float x, float a, float b) { return x < a ? a : x > b ? b : x; }
inline float mix(float a, float b, float t) { return a + (b - a) * t; }
inline float ramp(float a, float b, float x) { const float t = clamp((x - a) / (b - a), 0, 1); return t * t * (3 - 2 * t); }
inline float ease(float s) { return 1 - std::exp(-float(kBlock) / (kRate * s)); }   // share of the way in one block, s: time constant
inline float bend(float x) { return x / (1 + std::fabs(x)); }
inline float square(float x) { return x * x; }

struct Rng {
    uint32_t s = 0x9E3779B9u;
    uint32_t next() { s ^= s << 13; s ^= s >> 17; s ^= s << 5; return s; }
    float unit() { return float(next() >> 8) / 16777216.0f; }          // 0..1
    float white() { return float(int32_t(next())) * 4.656613e-10f; }    // -1..1
    float between(float a, float b) { return a + (b - a) * unit(); }
    // how many of rare things happen, when `mean` are to be expected
    int count(float mean) { int n = int(mean); return n + (unit() < mean - float(n) ? 1 : 0); }
};

// Second order, after R. Bristow-Johnson's cookbook (https://www.w3.org/TR/audio-eq-cookbook/).
struct Biquad {
    float b0 = 1, b1 = 0, b2 = 0, a1 = 0, a2 = 0, z1 = 0, z2 = 0;
    float run(float x) { const float y = b0 * x + z1; z1 = b1 * x - a1 * y + z2; z2 = b2 * x - a2 * y; return y; }
    void low(float hz, float q = 0.707f) { const float c = set(hz, q); b1 = (1 - c) * n; b0 = b2 = b1 / 2; }
    void high(float hz, float q = 0.707f) { const float c = set(hz, q); b1 = -(1 + c) * n; b0 = b2 = -b1 / 2; }
    void band(float hz, float q) { set(hz, q); b0 = a * n; b1 = 0; b2 = -b0; }   // 1 at its middle
    void clear() { z1 = z2 = 0; }
private:
    float a = 0, n = 1;
    float set(float hz, float q) { const float w = 2 * kPi * clamp(hz, 10, 0.45f * kRate) / kRate, c = std::cos(w); a = std::sin(w) / (2 * q); n = 1 / (1 + a); a1 = -2 * c * n; a2 = (1 - a) * n; return c; }
};

struct Pole {   // first order low pass
    float k = 1, y = 0;
    void hz(float f) { k = 1 - std::exp(-2 * kPi * std::min(f, 0.45f * kRate) / kRate); }
    float run(float x) { y += (x - y) * k; return y; }
};

struct Line {   // delay
    std::vector<float> v; uint32_t mask = 0, at = 0;
    void make(int bits) { v.assign(size_t(1) << bits, 0.0f); mask = (1u << bits) - 1; at = 0; }
    void clear() { std::fill(v.begin(), v.end(), 0.0f); }
    void put(float x) { v[at & mask] = x; ++at; }
    float get(uint32_t back) const { return v[(at - back) & mask]; }      // 1: the last one put
    float get(float back) const { const uint32_t i = uint32_t(back); const float t = back - float(i); return get(i) + (get(i + 1) - get(i)) * t; }
    float smooth(float back) const {                                      // cubic, back >= 2
        const uint32_t i = uint32_t(back); const float t = back - float(i), a = get(i - 1), b = get(i), c = get(i + 1), d = get(i + 2);
        return b + 0.5f * t * (c - a + t * (2 * a - 5 * b + 4 * c - d + t * (3 * (b - c) + d - a)));
    }
};

// ---------------------------------------------------------------- the way to the ear

// dB a metre at 20 C and 1 atm, ISO 9613-1:1993, equations 3 to 5.
inline float absorption(float hz, float humidity = 0.5f) {
    const float h = 100 * humidity * 0.02307f;   // molar share of vapour in %, at 20 C
    const float fo = 24 + 4.04e4f * h * (0.02f + h) / (0.391f + h), fn = 9 + 280 * h, f2 = hz * hz;
    return 8.686f * f2 * (1.84e-11f + 0.01275f * std::exp(-2239.1f / 293.15f) / (fo + f2 / fo) + 0.1068f * std::exp(-3352.0f / 293.15f) / (fn + f2 / fn));
}
// Where `r` metres of air have taken 3 dB: the corner of a first order low pass that stands for them.
inline float airCorner(float r, float humidity = 0.5f) {
    float lo = 100, hi = 22000;
    if (absorption(hi, humidity) * r < 3) return hi;
    for (int i = 0; i < 12; ++i) { const float m = std::sqrt(lo * hi); (absorption(m, humidity) * r < 3 ? lo : hi) = m; }
    return lo;
}

// The head as a ball of 8.75 cm: the shadow is one pole and one zero, the way round it after Woodworth. C. P. Brown,
// R. O. Duda, "A structural model for binaural sound synthesis", IEEE Trans. Speech Audio Proc. 6(5), 1998.
struct Ear {
    float b0 = 1, b1 = 0, a1 = 0, x1 = 0, y1 = 0;
    static float alpha(float angle) { return 1.05f + 0.95f * std::cos(angle / (150 * kPi / 180) * kPi); }   // angle to the axis of the ear, rad
    static float delay(float angle) { constexpr float t = 0.0875f / kAir; return angle < kPi / 2 ? t * (1 - std::cos(angle)) : t * (1 + angle - kPi / 2); }   // s, against the nearest point of the ball
    void set(float angle) {
        constexpr float beta = 2 * kAir / 0.0875f; const float a = alpha(angle), k = 2 * kRate, n = 1 / (k + beta);
        b0 = (a * k + beta) * n; b1 = (beta - a * k) * n; a1 = (beta - k) * n;
    }
    float run(float x) { const float y = b0 * x + b1 * x1 - a1 * y1; x1 = x; y1 = y; return y; }
};

// ---------------------------------------------------------------- things that ring

// f0 = 3.26 / r for r in m: M. Minnaert, Phil. Mag. 16, 1933: sqrt(3 * 1.4 * 101325 / 1000) / (2 pi r).
inline float bubbleHz(float r) { return std::sqrt(3 * 1.4f * 101325 / 998) / (2 * kPi * r); }
// 1/s. K. van den Doel, "Physically based models for liquid sounds", ACM TAP 2(4), 2005: 0.13 / r + 0.0072 r^(-3/2).
inline float bubbleFall(float r) { return 0.13f / r + 0.0072f / (r * std::sqrt(r)); }

// Hundreds of short damped tones: bubbles, drops, shards, pebbles, crackles. Eight at a time.
struct Pings {
    static constexpr int kMost = 160;
    alignas(32) float re[kMost] = {}, im[kMost] = {}, c[kMost] = {}, s[kMost] = {}, l[kMost] = {}, r[kMost] = {};
    float hz[kMost] = {}, fall[kMost] = {}, rise[kMost] = {}, loud[kMost] = {};
    int next = 0, living = 0;
    // `at`: its first sample in this block; rise: share of the pitch gained in a second
    void add(float* L, float* R, int at, float f, float fall_, float gl, float gr, float rise_ = 0) {
        if (f > 0.42f * kRate || f < 20) return;
        const float big = std::max(std::fabs(gl), std::fabs(gr));
        if (big < 1e-5f) return;
        int k = -1; float least = big;
        for (int i = 0; i < kMost; ++i) { const int j = (next + i) % kMost; if (loud[j] <= 0) { k = j; break; } if (loud[j] < least) { least = loud[j]; if (i > 40) { k = j; } } }
        if (k < 0 || loud[k] > 0) { if (k < 0 || loud[k] > 0.03f * big) return; }   // full: nothing is cut off that can be heard
        next = k + 1;
        hz[k] = f; fall[k] = fall_; rise[k] = rise_; l[k] = gl; r[k] = gr; loud[k] = big;
        turn(k);
        float a = 1, b = 0;
        for (int i = at; i < kBlock; ++i) { const float n = a * c[k] - b * s[k]; b = a * s[k] + b * c[k]; a = n; L[i] += b * gl; R[i] += b * gr; }
        re[k] = a; im[k] = b; fresh[k] = true;
    }
    // After all add() of the block.
    void render(float* L, float* R) {
        living = 0;
        for (int g = 0; g < kMost; g += 8) {
            bool any = false;
            for (int k = g; k < g + 8; ++k) any = any || loud[k] > 0;
            if (!any) continue;
            alignas(32) float a[8], b[8], cc[8], ss[8], gl[8], gr[8];
            for (int i = 0; i < 8; ++i) { const int k = g + i; const bool on = loud[k] > 0 && !fresh[k]; a[i] = re[k]; b[i] = im[k]; cc[i] = on ? c[k] : 0; ss[i] = on ? s[k] : 0; gl[i] = l[k]; gr[i] = r[k]; if (!on) a[i] = b[i] = 0; }
            for (int t = 0; t < kBlock; ++t) {
                float x = 0, y = 0;
                for (int i = 0; i < 8; ++i) { const float n = a[i] * cc[i] - b[i] * ss[i]; b[i] = a[i] * ss[i] + b[i] * cc[i]; a[i] = n; x += b[i] * gl[i]; y += b[i] * gr[i]; }
                L[t] += x; R[t] += y;
            }
            for (int i = 0; i < 8; ++i) {
                const int k = g + i;
                if (loud[k] <= 0) continue;
                ++living;
                if (fresh[k]) { fresh[k] = false; continue; }
                re[k] = a[i]; im[k] = b[i];
                loud[k] = std::sqrt(a[i] * a[i] + b[i] * b[i]) * std::max(std::fabs(l[k]), std::fabs(r[k]));
                if (loud[k] < 3e-6f) { loud[k] = 0; continue; }
                if (rise[k] > 0) { hz[k] = std::min(hz[k] * (1 + rise[k] * kBlock / kRate), 0.42f * kRate); turn(k); }
            }
        }
    }
private:
    bool fresh[kMost] = {};   // rendered by add() in this block already
    void turn(int k) { const float w = 2 * kPi * hz[k] / kRate, d = std::exp(-fall[k] / kRate); c[k] = d * std::cos(w); s[k] = d * std::sin(w); }
};

}  // namespace app::snd
