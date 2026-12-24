// Pictures made of noise and lines. Only +, *, sqrt and floor in the noise, so they are quick on a phone as well.
#include <algorithm>
#include <cmath>

#include "models.h"

namespace models {
namespace {

uint32_t mix(uint32_t h) { h ^= h >> 15; h *= 2246822519u; h ^= h >> 13; h *= 3266489917u; return h ^ (h >> 16); }
float rnd(int x, int y, uint32_t s) { return float(mix(uint32_t(x) * 374761393u + uint32_t(y) * 668265263u + s * 1274126177u) >> 8) / 16777216.0f; }
float smooth(float a, float b, float x) { const float t = std::clamp((x - a) / (b - a), 0.0f, 1.0f); return t * t * (3 - 2 * t); }
int wrap(int a, int n) { a %= n; return a < 0 ? a + n : a; }

// value noise 0..1 that repeats after nx, ny waves; u and v go 0..1 over the picture
float wave(float u, float v, int nx, int ny, uint32_t s) {
    const float x = u * float(nx), y = v * float(ny);
    const int xi = int(std::floor(x)), yi = int(std::floor(y));
    float fx = x - float(xi), fy = y - float(yi);
    fx = fx * fx * (3 - 2 * fx); fy = fy * fy * (3 - 2 * fy);
    const int x0 = wrap(xi, nx), x1 = wrap(xi + 1, nx), y0 = wrap(yi, ny), y1 = wrap(yi + 1, ny);
    const float a = rnd(x0, y0, s), b = rnd(x1, y0, s), c = rnd(x0, y1, s), d = rnd(x1, y1, s);
    return (a + (b - a) * fx) * (1 - fy) + (c + (d - c) * fx) * fy;
}
float cloud(float u, float v, int nx, int ny, int octaves, uint32_t s) {
    float a = 0.5f, r = 0, all = 0;
    for (int i = 0; i < octaves; ++i) { r += a * wave(u, v, nx << i, ny << i, s + uint32_t(i) * 7); all += a; a *= 0.5f; }
    return r / all;
}
// distance to the nearest of scattered points and to the second one, in cells
void cells(float u, float v, int n, uint32_t s, float& d1, float& d2, float& who) {
    const float x = u * float(n), y = v * float(n); const int xi = int(std::floor(x)), yi = int(std::floor(y));
    d1 = d2 = 9; who = 0;
    for (int j = -1; j <= 1; ++j) for (int i = -1; i <= 1; ++i) {
        const int cx = wrap(xi + i, n), cy = wrap(yi + j, n);
        const float px = float(xi + i) + rnd(cx, cy, s), py = float(yi + j) + rnd(cx, cy, s + 1), d = std::sqrt((px - x) * (px - x) + (py - y) * (py - y));
        if (d < d1) { d2 = d1; d1 = d; who = rnd(cx, cy, s + 2); } else if (d < d2) d2 = d;
    }
}
struct Px { float r, g, b, a; };

Px flakes(float u, float v) { float a, b, w; cells(u, v, 128, 5, a, b, w); const float k = 0.90f + 0.24f * w * w; return {k, k, k, 0.5f}; }
Px rubberSide(float u, float v) {   // v: from the rim to the tread
    const float n = cloud(u, v, 32, 16, 3, 3);
    float h = 0.5f + 0.06f * (n - 0.5f);
    for (float c : {0.24f, 0.30f, 0.80f}) h += 0.16f * smooth(0.014f, 0.006f, std::fabs(v - c));
    if (v > 0.84f) h += 0.22f * smooth(0.30f, 0.36f, std::fabs(u * 24 - std::floor(u * 24) - 0.5f) + 0.1f) * smooth(0.84f, 0.90f, v);   // shoulder blocks
    if (v > 0.44f && v < 0.60f) { const float x = u * 48 - std::floor(u * 48); h += (wrap(int(u * 48), 24) < 8 && x > 0.2f && x < 0.85f) ? 0.16f : 0.0f; }   // raised marks, no letters
    const float k = 0.92f + 0.2f * n;
    return {k, k, k * 1.01f, h};
}
Px tread(float u, float v) {   // u: around, one repeat of the pattern; v: across
    const float n = cloud(u, v, 16, 32, 3, 9), s = std::fabs(v - 0.5f) * 2;
    float cut = 0;
    auto slot = [&](float at, float lean, float wide, float from, float to) { float x = u * 1 - at - lean * (s - from); x -= std::floor(x + 0.5f); const float d = std::fabs(x); if (s > from && s < to) cut = std::max(cut, smooth(wide, wide * 0.6f, d)); };
    for (int i = 0; i < 4; ++i) { const float a = float(i) / 4 + (v > 0.5f ? 0.06f : 0.0f); slot(a, 0.22f, 0.030f, 0.60f, 1.0f); slot(a + 0.12f, 0.35f, 0.018f, 0.12f, 0.36f); }
    for (int i = 0; i < 8; ++i) slot(float(i) / 8 + 0.05f, 0.3f, 0.006f, 0.42f, 0.86f);
    for (float c : {0.0f, 0.40f}) cut = std::max(cut, smooth(0.030f, 0.018f, std::fabs(s - c)));
    const float k = (0.95f + 0.25f * n) * (1 - 0.65f * cut);
    return {k, k, k, 0.80f - 0.7f * cut + 0.05f * n};
}
Px brushed(float u, float v) { const float n = 0.5f * wave(u, v, 4, 256, 1) + 0.3f * wave(u, v, 9, 128, 2) + 0.2f * cloud(u, v, 4, 4, 3, 3), k = 0.78f + 0.44f * n; return {k, k, k, n}; }
Px concrete(float u, float v) {
    const float n = cloud(u, v, 4, 4, 6, 11), f = cloud(u, v, 64, 64, 2, 12); float a, b, w; cells(u, v, 26, 13, a, b, w);
    const float hole = w > 0.72f ? smooth(0.16f + 0.1f * w, 0.05f, a) : 0, k = 0.70f + 0.42f * n + 0.18f * f - 0.35f * hole;
    return {k * 1.01f, k, k * 0.97f, 0.62f + 0.2f * f - 0.55f * hole + 0.1f * n};
}
Px wood(float u, float v) {   // the grain runs along u; one board is one repeat of v
    const float bend = 0.10f * (wave(u, v, 2, 2, 21) - 0.5f) + 0.03f * (wave(u, v, 5, 4, 22) - 0.5f);
    float a, b, w; cells(u, v, 3, 23, a, b, w);
    const float knot = w > 0.55f ? smooth(0.42f, 0.0f, a) : 0;
    const float y = v + bend + 0.05f * knot, ring = y * 14 + knot * 2.5f, x = ring - std::floor(ring);
    const float line = smooth(0.0f, 0.75f, x) * smooth(1.0f, 0.86f, x), fine = wave(u, v, 6, 256, 24), pore = smooth(0.70f, 0.95f, wave(u, v, 24, 256, 25)), stain = cloud(u, v, 2, 4, 3, 26);
    const float k = 0.74f + 0.30f * (1 - line) + 0.16f * fine + 0.24f * (stain - 0.5f) - 0.22f * pore - 0.45f * smooth(0.5f, 1.0f, knot);
    return {k * 1.02f, k * (0.98f - 0.05f * line), k * (0.94f - 0.12f * line), 0.55f + 0.18f * (fine - 0.5f) - 0.30f * pore + 0.12f * (1 - line)};
}
Px woodEnd(float u, float v) { const float x = u - 0.5f + 0.06f * (wave(u, v, 4, 4, 31) - 0.5f), y = v - 1.1f, r = std::sqrt(x * x + y * y) * 16, q = r - std::floor(r), n = cloud(u, v, 32, 32, 3, 32), k = 0.80f + 0.22f * smooth(0, 0.8f, q) * smooth(1.0f, 0.85f, q) + 0.25f * (n - 0.5f); return {k, k * 0.97f, k * 0.92f, 0.5f + 0.3f * (n - 0.5f)}; }
Px bark(float u, float v) {   // the trunk goes along v
    const float w1 = 0.10f * (cloud(u, v, 4, 4, 3, 41) - 0.5f); float a, b, w;
    float x = u + w1; x -= std::floor(x); cells(x, v * 0.5f + 0.0f, 10, 42, a, b, w);
    const float n = cloud(u, v, 16, 8, 4, 43), lines = cloud(u, v, 24, 5, 2, 44);
    const float ridge = smooth(0.0f, 0.35f, b - a) * 0.6f + 0.4f * smooth(0.3f, 0.7f, lines), k = 0.50f + 0.55f * ridge + 0.35f * (n - 0.5f);
    return {k, k * 0.98f, k * 0.95f, std::clamp(0.12f + 0.7f * ridge + 0.3f * (n - 0.5f), 0.0f, 1.0f)};
}
Px stone(float u, float v) {
    const float n = cloud(u, v, 3, 3, 6, 51), m = cloud(u, v, 9, 9, 5, 52), f = cloud(u, v, 96, 96, 2, 53); float a, b, w; cells(u, v, 40, 54, a, b, w);
    const float crack = smooth(0.018f, 0.0f, std::fabs(cloud(u, v, 4, 4, 4, 55) - 0.5f)), fleck = w > 0.8f ? 0.22f : w < 0.15f ? -0.2f : 0, k = 0.66f + 0.40f * n + 0.26f * (m - 0.5f) + 0.22f * (f - 0.5f) + fleck * smooth(0.5f, 0.3f, a) - 0.28f * crack;
    return {k * 1.02f, k, k * (0.93f + 0.08f * m), std::clamp(0.2f + 0.5f * m + 0.25f * f - 0.35f * crack, 0.0f, 1.0f)};
}
Px brick(float u, float v) { const float n = cloud(u, v, 5, 5, 5, 61), f = cloud(u, v, 64, 64, 2, 62); float a, b, w; cells(u, v, 22, 63, a, b, w); const float pit = w > 0.75f ? smooth(0.22f, 0.08f, a) : 0, k = 0.70f + 0.50f * n + 0.2f * (f - 0.5f) - 0.3f * pit; return {k, k * (0.90f + 0.2f * n), k * (0.88f + 0.22f * n), 0.55f + 0.3f * (f - 0.5f) + 0.2f * (n - 0.5f) - 0.4f * pit}; }
Px grille(float u, float v) {   // honeycomb, light bars over black
    float best = 9, second = 9; const float x = u * 4, y = v * 4.0f; 
    for (int j = -1; j <= 5; ++j) for (int i = -1; i <= 5; ++i) { const float cx = float(i) + (wrap(j, 2) ? 0.5f : 0.0f), cy = float(j), d = std::sqrt((x - cx) * (x - cx) + (y - cy) * (y - cy)); if (d < best) { second = best; best = d; } else if (d < second) second = d; }
    const float bar = smooth(0.24f, 0.10f, second - best), k = 0.12f + 1.5f * bar; return {k, k, k, 0.1f + 0.8f * bar};
}
Px rust(float u, float v) { const float n = cloud(u, v, 5, 5, 6, 71), m = cloud(u, v, 11, 11, 4, 72), r = smooth(0.62f, 0.72f, n * 0.7f + m * 0.3f), s = smooth(0.80f, 0.95f, wave(u, v, 120, 8, 73)) * 0.2f, k = 0.92f + 0.22f * (m - 0.5f) + s; return {k * (1 - r) + r * 0.62f, k * (1 - r) + r * 0.33f, k * (1 - r) + r * 0.20f, 0.6f - 0.35f * r + 0.1f * m}; }
Px leather(float u, float v) { float a, b, w; cells(u, v, 40, 81, a, b, w); const float e = smooth(0.0f, 0.22f, b - a), n = cloud(u, v, 6, 6, 3, 82), k = 0.72f + 0.26f * e + 0.16f * (n - 0.5f); return {k, k, k, 0.2f + 0.6f * e}; }
Px rope(float u, float v) { const float s = v * 8 + u * 8, q = s - std::floor(s), h = 4 * q * (1 - q), n = wave(u, v, 128, 32, 91), k = 0.45f + 0.5f * h + 0.25f * (n - 0.5f); return {k, k * 0.98f, k * 0.93f, h}; }
Px checker(float u, float v) { const bool b = (int(u * 8) + int(v * 8)) & 1; const float k = b ? 1.4f : 0.05f; return {k, k, k, 0.5f}; }

// Cut-outs are painted leaf by leaf: rgb under the holes keeps the colour of the leaves, so that edges do not turn dark.
struct Sheet {
    int n; std::vector<Px> p;
    Sheet(int size, Px back) : n(size), p(size_t(size * size), back) {}
    // a leaf from (x, y) along angle t, length l, half width w; all in 0..1
    void leaf(float x, float y, float t, float l, float w, float light, float hue, float tip) {
        const float c = std::cos(t), s = std::sin(t), m = l + w; const float f = float(n);
        const int x0 = int(std::floor((x - m) * f)), x1 = int(std::ceil((x + m) * f)), y0 = int(std::floor((y - m) * f)), y1 = int(std::ceil((y + m) * f));
        for (int j = y0; j <= y1; ++j) for (int i = x0; i <= x1; ++i) {
            const float dx = (float(i) + 0.5f) / f - x, dy = (float(j) + 0.5f) / f - y, a = (dx * c + dy * s) / l, b = (-dx * s + dy * c) / w;
            if (a < 0 || a > 1) continue;
            const float e = std::pow(a, 0.55f) * std::pow(1 - a, tip) * 1.9f;
            if (std::fabs(b) > e) continue;
            const float vein = smooth(0.10f, 0.0f, std::fabs(b)) * 0.16f, k = light * (0.86f + 0.22f * a - 0.10f * std::fabs(b) + vein + (b > 0 ? 0.08f : 0.0f));
            p[size_t(wrap(j, n) * n + wrap(i, n))] = {k * (1 + hue), k, k * (1 - hue), 1};
        }
    }
};
void leaves(Sheet& s) {
    for (int i = 0; i < 300; ++i) { const float a = rnd(i, 0, 101) * 6.2832f, r = std::sqrt(rnd(i, 1, 101)) * 0.36f, k = float(i) / 300; s.leaf(0.5f + r * std::cos(a), 0.5f + r * std::sin(a), a + (rnd(i, 2, 101) - 0.5f) * 2.2f, 0.085f + 0.05f * rnd(i, 3, 101), 0.028f + 0.012f * rnd(i, 4, 101), 0.55f + 0.65f * k * (0.7f + 0.6f * rnd(i, 5, 101)), 0.10f * (rnd(i, 6, 101) - 0.3f), 0.8f); }
}
void needles(Sheet& s) {   // a bough along +u with twigs to both sides
    auto twig = [&](float x, float y, float t, float l, int k, uint32_t d) { for (int i = 0; i < k; ++i) { const float a = float(i) / float(k), px = x + std::cos(t) * l * a, py = y + std::sin(t) * l * a; for (int q = -1; q <= 1; q += 2) s.leaf(px, py, t + float(q) * (0.75f + 0.25f * rnd(i, q, d)), 0.045f * (1.1f - 0.5f * a), 0.0042f, 0.55f + 0.6f * rnd(i, q + 5, d), 0.05f * rnd(i, 3, d), 0.4f); } };
    twig(0.03f, 0.5f, 0, 0.90f, 90, 111);
    for (int i = 0; i < 11; ++i) for (int q = -1; q <= 1; q += 2) { const float a = 0.05f + 0.078f * float(i); twig(a, 0.5f, float(q) * 0.85f, 0.46f * (1.05f - a), 36, uint32_t(120 + i * 2 + q)); }
}
void grass(Sheet& s) { for (int i = 0; i < 170; ++i) { const float x = 0.08f + 0.84f * rnd(i, 0, 131), l = (0.45f + 0.5f * rnd(i, 1, 131)) * (1 - 1.1f * std::fabs(x - 0.5f)); s.leaf(x, 0.004f, 1.5708f + (rnd(i, 2, 131) - 0.5f) * 0.6f + (0.5f - x) * -0.5f, l, 0.0065f + 0.004f * rnd(i, 3, 131), 0.5f + 0.7f * rnd(i, 4, 131), 0.16f * (rnd(i, 5, 131) - 0.2f), 0.6f); } }

}  // namespace


// Smaller sizes: means of four. A cut-out keeps the share of its solid pixels, or trees would get thin far away.
void addMips(Texture& t, bool cutout) {
    const auto solid = [](const uint8_t* p, size_t n, float gain) { size_t c = 0; for (size_t i = 0; i < n; ++i) c += float(p[i * 4 + 3]) * gain >= 127.5f; return float(c) / float(n); };
    const float cover = solid(t.bytes.data(), size_t(t.width * t.height), 1);
    std::vector<uint8_t> raw(t.bytes);     // alpha before it is lifted
    t.mips = 1;
    for (int s = t.width; s > 1; s /= 2) {
        const int h = s / 2; std::vector<uint8_t> q(size_t(h * h) * 4);
        for (int y = 0; y < h; ++y) for (int x = 0; x < h; ++x) {
            float c[4] = {0, 0, 0, 0}, w = 0;
            for (int k = 0; k < 4; ++k) { const uint8_t* z = &raw[size_t((y * 2 + (k >> 1)) * s + x * 2 + (k & 1)) * 4]; const float m = cutout ? float(z[3]) + 1 : 1.0f; for (int i = 0; i < 3; ++i) c[i] += float(z[i]) * m; c[3] += float(z[3]); w += m; }
            for (int i = 0; i < 4; ++i) q[size_t(y * h + x) * 4 + size_t(i)] = uint8_t(c[i] / (i < 3 ? w : 4.0f) + 0.5f);
        }
        raw = q;
        if (cutout) { float lo = 0.25f, hi = 8; for (int i = 0; i < 10; ++i) { const float g = (lo + hi) / 2; (solid(q.data(), size_t(h * h), g) < cover ? lo : hi) = g; } for (size_t i = 3; i < q.size(); i += 4) q[i] = uint8_t(std::min(255.0f, float(q[i]) * hi + 0.5f)); }
        t.bytes.insert(t.bytes.end(), q.begin(), q.end()); ++t.mips;
    }
}

Texture texture(TextureId id) {
    Texture t; t.id = id;
    int n = 256; Px (*f)(float, float) = nullptr; void (*g)(Sheet&) = nullptr; Px back{0.8f, 0.8f, 0.8f, 0};
    switch (id) {
        case TextureId::Flakes: f = flakes; n = 512; break;
        case TextureId::RubberSide: f = rubberSide; break;
        case TextureId::Tread: f = tread; break;
        case TextureId::Brushed: f = brushed; break;
        case TextureId::Concrete: f = concrete; break;
        case TextureId::Wood: f = wood; n = 512; break;
        case TextureId::WoodEnd: f = woodEnd; n = 128; break;
        case TextureId::Bark: f = bark; break;
        case TextureId::Leaves: g = leaves; break;
        case TextureId::Needles: g = needles; break;
        case TextureId::Grass: g = grass; break;
        case TextureId::Stone: f = stone; break;
        case TextureId::Brick: f = brick; break;
        case TextureId::Grille: f = grille; n = 128; break;
        case TextureId::Rust: f = rust; break;
        case TextureId::Leather: f = leather; break;
        case TextureId::Checker: f = checker; n = 64; break;
        case TextureId::Rope: f = rope; n = 64; break;
        case TextureId::TreeCards: case TextureId::None: case TextureId::Count: return t;
    }
    t.width = t.height = n;
    std::vector<Px> p(size_t(n * n));
    if (f) for (int y = 0; y < n; ++y) for (int x = 0; x < n; ++x) p[size_t(y * n + x)] = f((float(x) + 0.5f) / float(n), (float(y) + 0.5f) / float(n));
    else { Sheet s(n, back); g(s); p = std::move(s.p); }
    t.bytes.reserve(p.size() * 6);
    for (const Px& z : p) { auto b = [](float x, float k) { return uint8_t(std::clamp(x * k + 0.5f, 0.0f, 255.0f)); }; t.bytes.push_back(b(z.r, 128)); t.bytes.push_back(b(z.g, 128)); t.bytes.push_back(b(z.b, 128)); t.bytes.push_back(b(z.a, 255)); }
    addMips(t, g != nullptr);
    return t;
}

}  // namespace models
