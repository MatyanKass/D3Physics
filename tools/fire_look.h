// The picture of a burning gas of tools/fire_solver.h: light of hot soot by Planck's law, marched with a parallel view.
#pragma once

#include <array>

#include "fire_solver.h"

namespace firebake {

// A body at t kelvin in linear sRGB, luminance 0.8 at 1500 K. The colour matching functions are the fit of C. Wyman, P.-P.
// Sloan, P. Shirley, JCGT 2(2), 2013, https://jcgt.org/published/0002/02/01/ (the same table as in the demo).
inline std::array<float, 3> planck(double t) {
    auto lobe = [](double l, double m, double a, double b) { const double x = (l - m) * (l < m ? a : b); return std::exp(-0.5 * x * x); };
    double X = 0, Y = 0, Z = 0;
    for (int l = 380; l <= 780; l += 5) {
        const double m = l * 1e-9, B = 3.7418e-16 / (std::pow(m, 5) * (std::exp(1.4388e-2 / (m * t)) - 1));
        X += B * (1.056 * lobe(l, 599.8, 0.0264, 0.0323) + 0.362 * lobe(l, 442.0, 0.0624, 0.0374) - 0.065 * lobe(l, 501.1, 0.0490, 0.0382));
        Y += B * (0.821 * lobe(l, 568.8, 0.0213, 0.0247) + 0.286 * lobe(l, 530.9, 0.0613, 0.0322));
        Z += B * (1.217 * lobe(l, 437.0, 0.0845, 0.0278) + 0.681 * lobe(l, 459.0, 0.0385, 0.0725));
    }
    return {float(std::max(0.0, 3.2406 * X - 1.5372 * Y - 0.4986 * Z)), float(std::max(0.0, -0.9689 * X + 1.8758 * Y + 0.0415 * Z)), float(std::max(0.0, 0.0557 * X - 0.2040 * Y + 1.0570 * Z))};
}
struct Bodies {
    std::array<std::array<float, 3>, 1024> t;   // 600 .. 2648 K
    Bodies() { const auto r = planck(1500); const float k = 0.8f / (0.2126f * r[0] + 0.7152f * r[1] + 0.0722f * r[2]); for (int i = 0; i < 1024; ++i) { t[size_t(i)] = planck(600 + 2 * i); for (float& v : t[size_t(i)]) v *= k; } }
    const std::array<float, 3>& operator()(float k) const { return t[size_t(std::clamp((k - 600) / 2, 0.0f, 1023.0f))]; }
};

struct Look {
    float thick = 30;     // 1/m of full soot in the flame
    float smoke = 30;     // 1/m of full soot that is cold
    float gain = 1;
    float bare = 0;       // cells over the ground that do not show: the vapour that is given there burns in a flat sheet
    bool tones = false;    // of a charge: blue holds not light but the share of the pale dust (the mark of a cell over its soot)
    float lean = 0.75f;   // share of the fuel that the air can burn, from which on there is soot that glows
};
struct Dot { float r, g, b, through, u, v, w, sun[4]; };   // light, what gets through, velocity as seen times w, w; light on smoke from left, right, above, the eye

// The field through a cubic B-spline: smooth, so that no cell is seen.
inline V8 smooth(const Grid& g, float x, float y, float z) {
    x -= 0.5f; y -= 0.5f; z -= 0.5f;
    const int i = int(std::floor(x)), j = int(std::floor(y)), k = int(std::floor(z));
    float w[3][4]; const float f[3] = {x - float(i), y - float(j), z - float(k)};
    for (int a = 0; a < 3; ++a) { const float t = f[a], s = 1 - t; w[a][0] = s * s * s / 6; w[a][1] = (3 * t * t * t - 6 * t * t + 4) / 6; w[a][3] = t * t * t / 6; w[a][2] = 1 - w[a][0] - w[a][1] - w[a][3]; }
    V8 r{};
    for (int c = 0; c < 4; ++c) { const int K = std::clamp(k - 1 + c, 0, g.nz - 1); V8 p{};
        for (int b = 0; b < 4; ++b) { const int J = std::clamp(j - 1 + b, 0, g.ny - 1); V8 q{};
            const V8* l = &g.a[g.at(0, J, K)];
            for (int a = 0; a < 4; ++a) q += l[std::clamp(i - 1 + a, 0, g.nx - 1)] * w[0][a];
            p += q * w[1][b]; }
        r += p * w[2][c]; }
    return r;
}

// A picture of w x h dots of the part x0 .. x0 + w * dot, y0 .. y0 + h * dot (m) of the grid, looking along z (side 0) or x (1).
inline std::vector<Dot> picture(const Grid& g, const Look& look, int side, float x0, float y0, float dot, int w, int h, int fine, const std::vector<std::array<float, 4>>* sun = nullptr) {
    static const Bodies body;
    std::vector<Dot> out(size_t(w) * size_t(h));
    const int deep = side ? g.nx : g.nz;
    // rows that hold nothing are skipped
    const int across = side ? g.nz : g.nx;
    std::vector<uint8_t> full(size_t(across) * size_t(g.ny) * size_t(deep / 4 + 1), 0);
    #pragma omp parallel for
    for (int j = 0; j < g.ny; ++j) for (int k = 0; k < g.nz; ++k) for (int i = 0; i < g.nx; ++i) {
        const V8& v = g.a[g.at(i, j, k)];
        if (v[SOOT] > 0.002f) full[size_t(side ? k : i) + size_t(across) * (size_t(j) + size_t(g.ny) * size_t((side ? i : k) / 4))] = 1;
    }
    #pragma omp parallel for schedule(dynamic, 2)
    for (int y = 0; y < h; ++y) for (int x = 0; x < w; ++x) {
        Dot sum{};
        for (int s = 0; s < fine * fine; ++s) {
            const float px = (x0 + (float(x) + (float(s % fine) + 0.5f) / float(fine)) * dot) / g.dx, py = (y0 + (float(y) + (float(s / fine) + 0.5f) / float(fine)) * dot) / g.dx;
            if (px < 0 || py < 0 || px >= float(across) || py >= float(g.ny)) { sum.through += 1; continue; }
            float t = 1; Dot d{};
            const float step = look.thick > 20 ? 0.2f : 0.34f;
            for (int block = 0; block * 4 < deep && t > 0.003f; ++block) {
                bool any = false;
                for (int a = -2; a <= 2 && !any; ++a) for (int b = -2; b <= 2 && !any; ++b) for (int c = -1; c <= 1; ++c) { const int X = int(px) + a, Y = int(py) + b, B = block + c; if (X >= 0 && X < across && Y >= 0 && Y < g.ny && B >= 0 && B * 4 < deep) any |= full[size_t(X) + size_t(across) * (size_t(Y) + size_t(g.ny) * size_t(B))] != 0; }
                if (!any) continue;
                for (float q = float(block * 4) + step / 2; q < float(block * 4 + 4) && t > 0.003f; q += step) {
                    const V8 v = side ? smooth(g, q, py, px) : smooth(g, px, py, q);
                    if (v[SOOT] < 0.002f) continue;
                    const float phi = v[MIX] / g.law.zst, T = g.law.air + std::max(0.0f, g.law.rise(std::clamp(v[MIX], 0.0f, 1.0f)) - v[LOSS]);
                    const float hot = std::clamp((T - 1080) / 250, 0.0f, 1.0f), edge = std::clamp((phi - look.lean) / 0.5f, 0.0f, 1.0f);
                    const float foot = std::clamp((py - look.bare) / (5 + look.bare), 0.0f, 1.0f);   // no soot yet where the fuel has just left the ground
                    const float k = foot * foot * v[SOOT] * (look.thick * hot * edge * edge * (3 - 2 * edge) + look.smoke * (1 - hot)) * step * g.dx, cut = 1 - std::exp(-k);
                    const auto& c = body(T);
                    const float e = t * cut * look.gain;
                    d.r += e * c[0]; d.g += e * c[1]; d.b += look.tones ? t * cut * std::clamp(v[TAG] / v[SOOT], 0.0f, 1.0f) : e * c[2];
                    const float m = t * cut * (0.05f + 0.2126f * c[0] + 0.7152f * c[1]);
                    d.u += m * (side ? v[VZ] : v[VX]); d.v += m * v[VY]; d.w += m;
                    if (sun) {
                        const float a = side ? q : px, c_ = side ? px : q;
                        const float f[3] = {std::clamp(a - 0.5f, 0.0f, float(g.nx) - 1.001f), std::clamp(py - 0.5f, 0.0f, float(g.ny) - 1.001f), std::clamp(c_ - 0.5f, 0.0f, float(g.nz) - 1.001f)};
                        const int i[3] = {int(f[0]), int(f[1]), int(f[2])};
                        for (int e = 0; e < 8; ++e) {
                            const int o[3] = {e & 1, (e >> 1) & 1, e >> 2}; float m2 = t * cut;
                            for (int n = 0; n < 3; ++n) m2 *= o[n] ? f[n] - float(i[n]) : 1 - f[n] + float(i[n]);
                            const auto& l = (*sun)[g.at(i[0] + o[0], i[1] + o[1], i[2] + o[2])]; for (int n = 0; n < 4; ++n) d.sun[n] += m2 * l[size_t(n)];
                        }
                    }
                    t *= 1 - cut;
                }
            }
            sum.r += d.r; sum.g += d.g; sum.b += d.b; sum.through += t; sum.u += d.u; sum.v += d.v; sum.w += d.w; for (int n = 0; n < 4; ++n) sum.sun[n] += d.sun[n];
        }
        const float n = 1 / float(fine * fine);
        for (float* v = &sum.r; v != &sum.r + sizeof(Dot) / 4; ++v) *v *= n;
        out[size_t(x) + size_t(w) * size_t(y)] = sum;
    }
    return out;
}

inline float tone(float c) { c *= 0.70f; return std::pow(std::clamp((c * (2.51f * c + 0.03f)) / (c * (2.43f * c + 0.59f) + 0.14f), 0.0f, 1.0f), 1 / 2.2f); }
inline bool ppm(const char* path, const std::vector<Dot>& p, int w, int h, const float* back, bool lit = false, bool tones = false) {
    std::vector<uint8_t> o;
    for (int y = h - 1; y >= 0; --y) for (int x = 0; x < w; ++x) { const Dot& d = p[size_t(x) + size_t(w) * size_t(y)]; const float pale = tones ? 1 + 2.2f * std::clamp(d.b / std::max(1 - d.through, 0.01f), 0.0f, 1.0f) : 2.0f; float c[3] = {d.r, 0.72f * d.g, (tones ? 0.3f * d.g : d.b) + 0.11f * std::pow(d.g, 1.9f)};   // camera() of hotlib.glsl
        if (lit) { const float s[3] = {1.55f, 1.38f, 1.12f}, a[3] = {0.36f, 0.44f, 0.56f}; for (int i = 0; i < 3; ++i) c[i] += 0.085f * pale * (s[i] * (0.48f * d.sun[1] + 0.72f * d.sun[2] + 0.3f * d.sun[3]) + a[i] * (0.6f * d.sun[2] + 0.4f * d.sun[3])); } for (int i = 0; i < 3; ++i) o.push_back(uint8_t(tone(c[i] + d.through * back[i]) * 255 + 0.5f)); }
    FILE* f = std::fopen(path, "wb"); if (!f) return false;
    std::fprintf(f, "P6\n%d %d\n255\n", w, h); std::fwrite(o.data(), 1, o.size(), f); return !std::fclose(f);
}

}  // namespace firebake
