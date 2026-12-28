// Pictures made of noise and lines. Only +, *, sqrt and floor in the noise, so they are quick on a phone as well.
#include <algorithm>
#include <array>
#include <cmath>
#include <vector>

#include "det.h"
#include "models.h"

namespace models {
namespace {

uint32_t mix(uint32_t h) { h ^= h >> 15; h *= 2246822519u; h ^= h >> 13; h *= 3266489917u; return h ^ (h >> 16); }
float rnd(int x, int y, uint32_t s) { return float(mix(uint32_t(x) * 374761393u + uint32_t(y) * 668265263u + s * 1274126177u) >> 8) / 16777216.0f; }
float smooth(float a, float b, float x) { const float t = std::clamp((x - a) / (b - a), 0.0f, 1.0f); return t * t * (3 - 2 * t); }
int wrap(int a, int n) { a %= n; return a < 0 ? a + n : a; }

// What stays the same from one pixel to the next in a row. Every call of wave() or cells() in the recipe of a pixel has
// its own place here, in the order of the calls.
struct Row {
    struct Line { int nx = 0, ny = 0; uint32_t s = 0; float v = -1; std::vector<float> at; };
    struct Cell { int n = 0, x = 0, y = 0; uint32_t s = 0; std::array<float, 9> px{}, py{}, who{}; };
    std::vector<Line> lines{40}; std::vector<Cell> grids{4}; size_t line = 0, grid = 0;
    void pixel() { line = grid = 0; }
};

// value noise 0..1 that repeats after nx, ny waves; u and v go 0..1 over the picture
float wave(Row& c, float u, float v, int nx, int ny, uint32_t s) {
    Row::Line& l = c.lines[c.line++ % c.lines.size()];
    if (l.nx != nx || l.ny != ny || l.s != s || l.v != v) {    // the noise along this row
        l.nx = nx; l.ny = ny; l.s = s; l.v = v; l.at.resize(size_t(nx) + 1);
        const float y = v * float(ny); const int yi = int(std::floor(y)); float fy = y - float(yi); fy = fy * fy * (3 - 2 * fy);
        const int y0 = wrap(yi, ny), y1 = wrap(yi + 1, ny);
        for (int i = 0; i < nx; ++i) { const float a = rnd(i, y0, s), b = rnd(i, y1, s); l.at[size_t(i)] = a + (b - a) * fy; }
        l.at[size_t(nx)] = l.at[0];
    }
    const float x = u * float(nx); const int xi = std::min(int(x), nx - 1);     // u >= 0
    float fx = x - float(xi); fx = fx * fx * (3 - 2 * fx);
    const float a = l.at[size_t(xi)], b = l.at[size_t(xi) + 1];
    return a + (b - a) * fx;
}
float cloud(Row& c, float u, float v, int nx, int ny, int octaves, uint32_t s) {
    float a = 0.5f, r = 0, all = 0;
    for (int i = 0; i < octaves; ++i) { r += a * wave(c, u, v, nx << i, ny << i, s + uint32_t(i) * 7); all += a; a *= 0.5f; }
    return r / all;
}
// distance to the nearest of scattered points and to the second one, in cells
void cells(Row& c, float u, float v, int n, uint32_t s, float& d1, float& d2, float& who) {
    const float x = u * float(n), y = v * float(n); const int xi = int(std::floor(x)), yi = int(std::floor(y));
    Row::Cell& g = c.grids[c.grid++ % c.grids.size()];
    if (g.n != n || g.x != xi || g.y != yi || g.s != s) {
        g.n = n; g.x = xi; g.y = yi; g.s = s; size_t k = 0;
        for (int j = -1; j <= 1; ++j) for (int i = -1; i <= 1; ++i, ++k) { const int cx = wrap(xi + i, n), cy = wrap(yi + j, n); g.px[k] = float(xi + i) + rnd(cx, cy, s); g.py[k] = float(yi + j) + rnd(cx, cy, s + 1); g.who[k] = rnd(cx, cy, s + 2); }
    }
    d1 = d2 = 81; size_t best = 0;
    for (size_t k = 0; k < 9; ++k) { const float dx = g.px[k] - x, dy = g.py[k] - y, d = dx * dx + dy * dy; if (d < d1) { d2 = d1; d1 = d; best = k; } else if (d < d2) d2 = d; }
    d1 = std::sqrt(d1); d2 = std::sqrt(d2); who = g.who[best];
}
struct Px { float r, g, b, a; };

Px flakes(Row& c, float u, float v) { float a, b, w; cells(c, u, v, 128, 5, a, b, w); const float k = 0.90f + 0.24f * w * w; return {k, k, k, 0.5f}; }
Px rubberSide(Row& c, float u, float v) {   // v: from the rim to the tread
    const float n = cloud(c, u, v, 32, 16, 3, 3);
    float h = 0.5f + 0.06f * (n - 0.5f);
    for (float c : {0.24f, 0.30f, 0.80f}) h += 0.16f * smooth(0.014f, 0.006f, std::fabs(v - c));
    if (v > 0.84f) h += 0.22f * smooth(0.30f, 0.36f, std::fabs(u * 24 - std::floor(u * 24) - 0.5f) + 0.1f) * smooth(0.84f, 0.90f, v);   // shoulder blocks
    if (v > 0.44f && v < 0.60f) { const float x = u * 48 - std::floor(u * 48); h += (wrap(int(u * 48), 24) < 8 && x > 0.2f && x < 0.85f) ? 0.16f : 0.0f; }   // raised marks, no letters
    const float k = 0.92f + 0.2f * n;
    return {k, k, k * 1.01f, h};
}
Px tread(Row& c, float u, float v) {   // u: around, one repeat of the pattern; v: across
    const float n = cloud(c, u, v, 16, 32, 3, 9), s = std::fabs(v - 0.5f) * 2;
    float cut = 0;
    auto slot = [&](float at, float lean, float wide, float from, float to) { float x = u * 1 - at - lean * (s - from); x -= std::floor(x + 0.5f); const float d = std::fabs(x); if (s > from && s < to) cut = std::max(cut, smooth(wide, wide * 0.6f, d)); };
    for (int i = 0; i < 4; ++i) { const float a = float(i) / 4 + (v > 0.5f ? 0.06f : 0.0f); slot(a, 0.22f, 0.030f, 0.60f, 1.0f); slot(a + 0.12f, 0.35f, 0.018f, 0.12f, 0.36f); }
    for (int i = 0; i < 8; ++i) slot(float(i) / 8 + 0.05f, 0.3f, 0.006f, 0.42f, 0.86f);
    for (float c : {0.0f, 0.40f}) cut = std::max(cut, smooth(0.030f, 0.018f, std::fabs(s - c)));
    const float k = (0.95f + 0.25f * n) * (1 - 0.65f * cut);
    return {k, k, k, 0.80f - 0.7f * cut + 0.05f * n};
}
Px brushed(Row& c, float u, float v) { const float n = 0.5f * wave(c, u, v, 4, 256, 1) + 0.3f * wave(c, u, v, 9, 128, 2) + 0.2f * cloud(c, u, v, 4, 4, 3, 3), k = 0.78f + 0.44f * n; return {k, k, k, n}; }
Px concrete(Row& c, float u, float v) {
    const float n = cloud(c, u, v, 4, 4, 6, 11), f = cloud(c, u, v, 64, 64, 2, 12); float a, b, w; cells(c, u, v, 26, 13, a, b, w);
    const float hole = w > 0.72f ? smooth(0.16f + 0.1f * w, 0.05f, a) : 0, k = 0.70f + 0.42f * n + 0.18f * f - 0.35f * hole;
    return {k * 1.01f, k, k * 0.97f, 0.62f + 0.2f * f - 0.55f * hole + 0.1f * n};
}
Px wood(Row& c, float u, float v) {   // the grain runs along u; one board is one repeat of v
    const float bend = 0.10f * (wave(c, u, v, 2, 2, 21) - 0.5f) + 0.03f * (wave(c, u, v, 5, 4, 22) - 0.5f);
    float a, b, w; cells(c, u, v, 3, 23, a, b, w);
    const float knot = w > 0.55f ? smooth(0.42f, 0.0f, a) : 0;
    const float y = v + bend + 0.05f * knot, ring = y * 14 + knot * 2.5f, x = ring - std::floor(ring);
    const float line = smooth(0.0f, 0.75f, x) * smooth(1.0f, 0.86f, x), fine = wave(c, u, v, 6, 256, 24), pore = smooth(0.70f, 0.95f, wave(c, u, v, 24, 256, 25)), stain = cloud(c, u, v, 2, 4, 3, 26);
    const float k = 0.74f + 0.30f * (1 - line) + 0.16f * fine + 0.24f * (stain - 0.5f) - 0.22f * pore - 0.45f * smooth(0.5f, 1.0f, knot);
    return {k * 1.02f, k * (0.98f - 0.05f * line), k * (0.94f - 0.12f * line), 0.55f + 0.18f * (fine - 0.5f) - 0.30f * pore + 0.12f * (1 - line)};
}
Px woodEnd(Row& c, float u, float v) { const float x = u - 0.5f + 0.06f * (wave(c, u, v, 4, 4, 31) - 0.5f), y = v - 1.1f, r = std::sqrt(x * x + y * y) * 16, q = r - std::floor(r), n = cloud(c, u, v, 32, 32, 3, 32), k = 0.80f + 0.22f * smooth(0, 0.8f, q) * smooth(1.0f, 0.85f, q) + 0.25f * (n - 0.5f); return {k, k * 0.97f, k * 0.92f, 0.5f + 0.3f * (n - 0.5f)}; }
Px bark(Row& c, float u, float v) {   // the trunk goes along v
    const float w1 = 0.10f * (cloud(c, u, v, 4, 4, 3, 41) - 0.5f); float a, b, w;
    float x = u + w1; x -= std::floor(x); cells(c, x, v * 0.5f + 0.0f, 10, 42, a, b, w);
    const float n = cloud(c, u, v, 16, 8, 4, 43), lines = cloud(c, u, v, 24, 5, 2, 44);
    const float ridge = smooth(0.0f, 0.35f, b - a) * 0.6f + 0.4f * smooth(0.3f, 0.7f, lines), k = 0.50f + 0.55f * ridge + 0.35f * (n - 0.5f);
    return {k, k * 0.98f, k * 0.95f, std::clamp(0.12f + 0.7f * ridge + 0.3f * (n - 0.5f), 0.0f, 1.0f)};
}
Px stone(Row& c, float u, float v) {   // weathered sandstone: warm and grey patches, grain, a few shallow furrows
    const float n = cloud(c, u, v, 3, 3, 5, 51), m = cloud(c, u, v, 9, 9, 4, 52), f = cloud(c, u, v, 80, 80, 2, 53), hue = cloud(c, u, v, 2, 3, 3, 56), pits = wave(c, u, v, 30, 30, 57);
    const float line = std::fabs(cloud(c, u, v, 3, 3, 3, 55) - 0.5f), some = smooth(0.48f, 0.62f, cloud(c, u, v, 4, 4, 2, 58));
    const float furrow = smooth(0.055f, 0.0f, line + 0.05f * (m - 0.5f)) * some, pit = smooth(0.80f, 0.95f, pits) * smooth(0.35f, 0.6f, m);
    const float k = 0.66f + 0.42f * n + 0.30f * (m - 0.5f) + 0.26f * (f - 0.5f) - 0.09f * furrow - 0.10f * pit, warm = smooth(0.34f, 0.66f, hue);
    return {k * (0.93f + 0.17f * warm), k * (0.97f + 0.05f * warm), k * (1.08f - 0.20f * warm), std::clamp(0.16f + 0.62f * m + 0.22f * f - 0.16f * furrow - 0.14f * pit, 0.0f, 1.0f)};
}
Px brick(Row& c, float u, float v) { const float n = cloud(c, u, v, 5, 5, 5, 61), f = cloud(c, u, v, 64, 64, 2, 62); float a, b, w; cells(c, u, v, 22, 63, a, b, w); const float pit = w > 0.75f ? smooth(0.22f, 0.08f, a) : 0, k = 0.70f + 0.50f * n + 0.2f * (f - 0.5f) - 0.3f * pit; return {k, k * (0.90f + 0.2f * n), k * (0.88f + 0.22f * n), 0.55f + 0.3f * (f - 0.5f) + 0.2f * (n - 0.5f) - 0.4f * pit}; }
Px grille(Row&, float u, float v) {   // honeycomb, light bars over black
    float best = 9, second = 9; const float x = u * 4, y = v * 4.0f; 
    for (int j = -1; j <= 5; ++j) for (int i = -1; i <= 5; ++i) { const float cx = float(i) + (wrap(j, 2) ? 0.5f : 0.0f), cy = float(j), d = std::sqrt((x - cx) * (x - cx) + (y - cy) * (y - cy)); if (d < best) { second = best; best = d; } else if (d < second) second = d; }
    const float bar = smooth(0.24f, 0.10f, second - best), k = 0.12f + 1.5f * bar; return {k, k, k, 0.1f + 0.8f * bar};
}
Px rust(Row& c, float u, float v) { const float n = cloud(c, u, v, 5, 5, 6, 71), m = cloud(c, u, v, 11, 11, 4, 72), r = smooth(0.62f, 0.72f, n * 0.7f + m * 0.3f), s = smooth(0.80f, 0.95f, wave(c, u, v, 120, 8, 73)) * 0.2f, k = 0.92f + 0.22f * (m - 0.5f) + s; return {k * (1 - r) + r * 0.62f, k * (1 - r) + r * 0.33f, k * (1 - r) + r * 0.20f, 0.6f - 0.35f * r + 0.1f * m}; }
// Paint that has stood outside: a little faded, dust in clouds, thin runs of rust below chips, scratches
Px worn(Row& c, float u, float v) {
    const float n = cloud(c, u, v, 4, 4, 5, 171), fine = cloud(c, u, v, 24, 24, 3, 172), run = smooth(0.80f, 0.95f, wave(c, u, v, 61, 2, 173)) * smooth(0.55f, 0.75f, wave(c, u, v, 5, 3, 174));
    const float chip = smooth(0.86f, 0.90f, wave(c, u, v, 47, 47, 175)) * smooth(0.52f, 0.62f, wave(c, u, v, 6, 6, 176)), scratch = smooth(0.93f, 0.99f, wave(c, u, v, 7, 190, 177));
    const float k = 0.94f + 0.20f * (n - 0.5f) + 0.10f * (fine - 0.5f) + 0.10f * scratch, r = std::min(1.0f, 0.38f * run + 0.75f * chip);
    return {k * (1 - r) + r * 0.52f, k * (1 - r) + r * 0.36f, k * (1 - r) + r * 0.26f, 0.55f - 0.25f * chip + 0.05f * n};
}
// The panels of the cars in one picture: two dials above, screen and switches in the middle, the number plate below
float line(float ax, float ay, float bx, float by, float x, float y) {   // distance to a segment
    const float ux = bx - ax, uy = by - ay, t = std::clamp(((x - ax) * ux + (y - ay) * uy) / (ux * ux + uy * uy), 0.0f, 1.0f), dx = x - ax - ux * t, dy = y - ay - uy * t;
    return std::sqrt(dx * dx + dy * dy);
}
float digit(int d, float x, float y) {   // distance to its strokes; 1 wide, 2 high, middle at 0
    static const int on[10] = {0x3f, 0x06, 0x5b, 0x4f, 0x66, 0x6d, 0x7d, 0x07, 0x7f, 0x6f};
    static const float s[7][4] = {{-0.3f, -0.9f, 0.3f, -0.9f}, {0.45f, -0.75f, 0.45f, -0.12f}, {0.45f, 0.12f, 0.45f, 0.75f}, {-0.3f, 0.9f, 0.3f, 0.9f}, {-0.45f, 0.12f, -0.45f, 0.75f}, {-0.45f, -0.75f, -0.45f, -0.12f}, {-0.3f, 0, 0.3f, 0}};
    float best = 9; if (std::fabs(x) > 1 || std::fabs(y) > 1.4f) return best;
    for (int i = 0; i < 7; ++i) if (on[d] >> i & 1) best = std::min(best, line(s[i][0], s[i][1], s[i][2], s[i][3], x, y));
    return best;
}
float number(int n, int digits, float x, float y, float size) {   // middle at 0, size: half its height
    float best = 9;
    for (int i = 0; i < digits; ++i, n /= 10) best = std::min(best, digit(n % 10, (x - (float(digits - 1) * 0.5f - float(i)) * 1.45f * size) / size, y / size));
    return best * size;
}
Px panel(Row&, float u, float v) {
    Px o{0.02f, 0.02f, 0.022f, 0.5f};
    auto over = [&o](float k, float r, float g, float b) { k = std::clamp(k, 0.0f, 1.0f); o.r += (r - o.r) * k; o.g += (g - o.g) * k; o.b += (b - o.b) * k; };
    auto ink = [](float d, float half, float px) { return (half - d) / px + 0.5f; };
    if (v < 0.5f) {
        const bool rpm = u > 0.5f; const float x = (u - (rpm ? 0.75f : 0.25f)) * 4, y = (v - 0.25f) * 4, r = std::sqrt(x * x + y * y), px = 1 / 128.0f;
        over(ink(r, 0.97f, px), 0.05f, 0.05f, 0.055f); over(ink(std::fabs(r - 0.95f), 0.025f, px), 0.95f, 0.96f, 1.0f); over(ink(r, 0.60f, px), 0.03f, 0.03f, 0.034f);
        if (r > 0.3f && r < 0.93f) {
            const float a = float(det::atan2(double(x), double(-y))) / 2.3561945f, steps = rpm ? 8.0f : 11.0f, at = (a + 1) * 0.5f * steps;   // -1 .. 1 along the scale
            if (at > -0.1f && at < steps + 0.1f) {
                if (rpm) over(at > 6.5f ? ink(std::fabs(r - 0.885f), 0.035f, px) : 0, 1.7f, 0.06f, 0.04f);
                for (int k = 0; k < 2; ++k) { const float q = k ? at : at * 5, off = std::fabs(q - std::floor(q + 0.5f)) / (k ? 1.0f : 5.0f) / steps * 4.712389f * r; if (q > -0.5f) over(std::min(ink(off, k ? 0.012f : 0.006f, px), ink(std::fabs(r - (k ? 0.83f : 0.87f)), k ? 0.085f : 0.045f, px)), 1.8f, 1.8f, 1.75f); }
            }
        }
        const int n = rpm ? 9 : 12;
        for (int i = 0; i < n; ++i) { const double a = (double(i) / (n - 1) * 2 - 1) * 2.3561945; const float cx = 0.63f * float(det::sin(a)), cy = -0.63f * float(det::cos(a)); const int say = rpm ? i : i * 20; over(ink(number(say, say > 99 ? 3 : say > 9 ? 2 : 1, x - cx, y - cy, rpm ? 0.068f : 0.052f), rpm ? 0.013f : 0.010f, px), 1.8f, 1.8f, 1.75f); }
        over(ink(number(rpm ? 1000 : 42917, rpm ? 4 : 5, x, y - 0.42f, 0.042f), 0.008f, px), 1.1f, 1.1f, 1.1f);
        for (int i = 0; i < 3; ++i) { const float qx = x - 0.16f * float(i - 1), qy = y - 0.72f; over(ink(std::sqrt(qx * qx + qy * qy), 0.032f, px), i == 0 ? 0.10f : 0.5f, i == 1 ? 0.25f : 0.35f, i == 2 ? 0.05f : 0.10f); }
        over(ink(r, 0.10f, px), 0.04f, 0.04f, 0.04f);
    } else if (v < 0.75f && u < 0.5f) {   // the map
        const float x = u * 4, y = (v - 0.5f) * 4, px = 1 / 128.0f;   // 0..2, 0..1
        o = {0.16f, 0.20f, 0.17f, 0.5f}; over(ink(line(1.55f, 1.1f, 2.1f, 0.35f, x, y), 0.30f, 0.02f), 0.10f, 0.26f, 0.46f);
        const float roads[6][4] = {{-0.1f, 0.35f, 2.1f, 0.62f}, {0.55f, -0.1f, 0.75f, 1.1f}, {1.25f, -0.1f, 1.05f, 1.1f}, {-0.1f, 0.85f, 0.7f, 0.8f}, {0.0f, 0.1f, 0.6f, 0.42f}, {1.2f, 0.2f, 2.1f, 0.1f}};
        for (const auto& w : roads) over(ink(line(w[0], w[1], w[2], w[3], x, y), 0.022f, px), 0.62f, 0.63f, 0.60f);
        over(ink(std::min(line(0.66f, 0.55f, 0.75f, 1.1f, x, y), line(0.64f, 0.44f, 1.15f, 0.505f, x, y)), 0.018f, px), 0.15f, 0.75f, 1.9f);
        over(ink(std::fabs(x - 0.71f) * 1.6f + std::fabs(y - 0.80f) - 0.03f, 0.05f, px), 1.9f, 1.5f, 0.2f);
        over(ink(y, 0.13f, px), 0.05f, 0.06f, 0.07f); over(ink(number(12, 2, x - 0.16f, y - 0.065f, 0.036f), 0.006f, px), 1.6f, 1.6f, 1.6f); over(ink(number(45, 2, x - 0.34f, y - 0.065f, 0.036f), 0.006f, px), 1.6f, 1.6f, 1.6f);
        for (float qy : {0.052f, 0.08f}) over(ink(line(0.25f, qy, 0.251f, qy, x, y), 0.007f, px), 1.6f, 1.6f, 1.6f);
        for (int i = 0; i < 4; ++i) over(std::min(ink(std::fabs(x - 1.80f - 0.035f * float(i)), 0.011f, px), ink(std::fabs(y - 0.10f + 0.011f * float(i + 1)), 0.011f * float(i + 1), px)), 1.5f, 1.5f, 1.5f);
        over(ink(std::min({x - 0.012f, 1.988f - x, y - 0.012f, 0.988f - y}), 0.0f, px), 0.02f, 0.02f, 0.02f);
    } else if (v < 0.75f) {   // two rows of switches
        const float x = (u - 0.5f) * 8, y = (v - 0.5f) * 8, px = 1 / 64.0f, qx = x - std::floor(x) - 0.5f, qy = y - std::floor(y) - 0.5f; const int i = int(x) + 4 * int(y);
        over(ink(std::max(std::fabs(qx), std::fabs(qy)), 0.46f, px), 0.075f, 0.075f, 0.08f);
        const float r = std::sqrt(qx * qx + qy * qy); float d = 9;
        if (i == 0) d = std::min(std::fabs(r - 0.17f), line(0, 0, 0, -0.17f, qx, qy)); else if (i == 1) for (float k : {-0.12f, 0.0f, 0.12f}) d = std::min(d, line(-0.17f, k, 0.17f, k + 0.05f, qx, qy));
        else if (i == 2) d = std::min({line(-0.18f, 0.14f, 0.18f, 0.14f, qx, qy), line(-0.18f, 0.14f, 0, -0.17f, qx, qy), line(0.18f, 0.14f, 0, -0.17f, qx, qy)}); else if (i == 3) d = std::min(std::fabs(r - 0.10f), std::max(std::fabs(r - 0.19f), 0.03f - std::min(std::fabs(qx), std::fabs(qy))));
        else if (i == 4) for (float k : {0.0f, 1.0472f, 2.0944f}) { const float c = float(det::cos(double(k))) * 0.19f, s = float(det::sin(double(k))) * 0.19f; d = std::min(d, line(-c, -s, c, s, qx, qy)); }
        else if (i == 5) d = std::min({line(-0.1f, -0.14f, 0.14f, 0, qx, qy), line(-0.1f, 0.14f, 0.14f, 0, qx, qy), line(-0.1f, -0.14f, -0.1f, 0.14f, qx, qy)}); else if (i == 6) d = std::min(line(-0.17f, 0, 0.17f, 0, qx, qy), line(0, -0.17f, 0, 0.17f, qx, qy)); else d = line(-0.17f, 0, 0.17f, 0, qx, qy);
        if (i == 2) over(ink(d, 0.026f, px), 1.7f, 0.12f, 0.06f); else over(ink(d, 0.020f, px), 1.3f, 1.3f, 1.3f);
        over(std::min(ink(std::fabs(qx), 0.05f, px), ink(std::fabs(qy - 0.34f), 0.012f, px)), i == 1 ? 1.6f : 0.12f, i == 1 ? 0.8f : 0.12f, 0.08f);
    } else if (v < 0.86f) {   // the plate: 512 x 56 pixels, 4.7 : 1 on the car
        const float x = u * 4.7f, y = (v - 0.75f) / 0.11f, px = 1 / 60.0f; o = {1.45f, 1.45f, 1.42f, 0.5f};
        const float edge = std::min({x, 4.7f - x, y, 1 - y}); over(ink(std::fabs(edge - 0.06f), 0.018f, px), 0.05f, 0.05f, 0.05f); over(x < 0.45f && edge > 0.08f ? 1.0f : 0.0f, 0.05f, 0.14f, 0.60f);
        const float s = 0.27f; float d = number(3, 1, x - 0.90f, y - 0.5f, s); d = std::min(d, number(4271, 4, x - 2.20f, y - 0.5f, s)); d = std::min(d, number(58, 2, x - 3.75f, y - 0.5f, s));
        over(ink(d, 0.055f, px), 0.05f, 0.05f, 0.05f);
    }
    return o;
}

Px leather(Row& c, float u, float v) { float a, b, w; cells(c, u, v, 40, 81, a, b, w); const float e = smooth(0.0f, 0.22f, b - a), n = cloud(c, u, v, 6, 6, 3, 82), k = 0.72f + 0.26f * e + 0.16f * (n - 0.5f); return {k, k, k, 0.2f + 0.6f * e}; }
Px rope(Row& c, float u, float v) { const float s = v * 8 + u * 8, q = s - std::floor(s), h = 4 * q * (1 - q), n = wave(c, u, v, 128, 32, 91), k = 0.45f + 0.5f * h + 0.25f * (n - 0.5f); return {k, k * 0.98f, k * 0.93f, h}; }
Px checker(Row&, float u, float v) { const bool b = (int(u * 8) + int(v * 8)) & 1; const float k = b ? 1.4f : 0.05f; return {k, k, k, 0.5f}; }

// Cut-outs are painted leaf by leaf: rgb under the holes keeps the colour of the leaves, so that edges do not turn dark.
struct Sheet {
    int n; std::vector<Px> p;
    Sheet(int size, Px back) : n(size), p(size_t(size * size), back) {}
    float outline[65], tipOf = -1;      // half width along the leaf
    // a leaf from (x, y) along angle t, length l, half width w; all in 0..1
    void leaf(float x, float y, float t, float l, float w, float light, float hue, float tip) {
        if (tip != tipOf) { tipOf = tip; for (int i = 0; i <= 64; ++i) outline[i] = float(det::pow(i / 64.0, 0.55) * det::pow(1 - i / 64.0, double(tip)) * 1.9); }
        const float c = float(det::cos(double(t))), s = float(det::sin(double(t))), m = w * 1.3f, f = float(n);       // the outline stays below 1.3
        const float ex = x + c * l, ey = y + s * l;
        const int y0 = int(std::floor((std::min(y, ey) - m) * f)), y1 = int(std::ceil((std::max(y, ey) + m) * f));
        for (int j = y0; j <= y1; ++j) {
            const float dy = (float(j) + 0.5f) / f - y;
            // of the row only where |b| <= 1.3 and 0 <= a <= 1
            float lo = std::min(x, ex) - m, hi = std::max(x, ex) + m;
            if (std::fabs(s) > 0.05f) { const float mid = x + dy * c / s, half = m / std::fabs(s); lo = std::max(lo, mid - half); hi = std::min(hi, mid + half); }
            for (int i = int(std::floor(lo * f)) - 1, i1 = int(std::ceil(hi * f)); i <= i1; ++i) {
                const float dx = (float(i) + 0.5f) / f - x, a = (dx * c + dy * s) / l, b = (-dx * s + dy * c) / w;
                if (a < 0 || a > 1) continue;
                const float q = a * 64; const int k0 = std::min(int(q), 63); const float e = outline[k0] + (outline[k0 + 1] - outline[k0]) * (q - float(k0));
                if (std::fabs(b) > e) continue;
                const float vein = smooth(0.10f, 0.0f, std::fabs(b)) * 0.16f, k = light * (0.86f + 0.22f * a - 0.10f * std::fabs(b) + vein + (b > 0 ? 0.08f : 0.0f));
                p[size_t(wrap(j, n) * n + wrap(i, n))] = {k * (1 + hue), k, k * (1 - hue), 1};
            }
        }
    }
};
void stem(Sheet& s, float x, float y, float t, float l) { s.leaf(x, y, t, l, 0.006f, 0.5f, 0.2f, 0.3f); }
void leaves(Sheet& s) {   // twigs that start around the middle and go outwards, with leaves at both sides and holes between them
    int id = 0;
    for (int b = 0; b < 19; ++b) {
        const double at = 6.2832 * rnd(b, 8, 101), off = 0.16 * std::sqrt(double(rnd(b, 9, 101)));
        const float t = 6.2832f * (float(b) + 0.9f * rnd(b, 0, 101)) / 19 * 3, l = 0.17f + 0.13f * rnd(b, 1, 101), x = 0.5f + float(off * det::cos(at)), y = 0.5f + float(off * det::sin(at)), c = float(det::cos(double(t))), n = float(det::sin(double(t)));
        stem(s, x, y, t, l);
        const float deep = 0.62f + 0.5f * float(b) / 19;      // later twigs lie on top and get more light
        for (int i = 0; i < 13; ++i, ++id) {
            const float a = (float(i) + 1.0f) / 13, side = i & 1 ? 1.0f : -1.0f;
            s.leaf(x + c * l * a, y + n * l * a, t + (i == 12 ? 0.0f : side * (0.50f + 0.7f * rnd(id, 4, 101))), 0.062f + 0.035f * rnd(id, 5, 101), 0.020f + 0.008f * rnd(id, 6, 101), deep * (0.72f + 0.5f * rnd(id, 3, 101)), 0.12f * (rnd(id, 7, 101) - 0.35f), 0.8f);
        }
    }
}
void needles(Sheet& s) {   // a bough along +u with twigs to both sides
    auto twig = [&](float x, float y, float t, float l, int k, uint32_t d) { for (int i = 0; i < k; ++i) { const float a = float(i) / float(k), px = x + float(det::cos(double(t))) * l * a, py = y + float(det::sin(double(t))) * l * a; for (int q = -1; q <= 1; q += 2) s.leaf(px, py, t + float(q) * (0.75f + 0.25f * rnd(i, q, d)), 0.045f * (1.1f - 0.5f * a), 0.0042f, 0.55f + 0.6f * rnd(i, q + 5, d), 0.05f * rnd(i, 3, d), 0.4f); } };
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
        if (!cutout) for (int y = 0; y < h; ++y) {
            const uint8_t *a = &raw[size_t(y * 2 * s) * 4], *b = a + s * 4; uint8_t* o = &q[size_t(y * h) * 4];
            for (int x = 0; x < h; ++x, a += 8, b += 8, o += 4) for (int i = 0; i < 4; ++i) o[i] = uint8_t((a[i] + a[i + 4] + b[i] + b[i + 4] + 2) >> 2);
        } else for (int y = 0; y < h; ++y) for (int x = 0; x < h; ++x) {
            float c[4] = {0, 0, 0, 0}, w = 0;
            for (int k = 0; k < 4; ++k) { const uint8_t* z = &raw[size_t((y * 2 + (k >> 1)) * s + x * 2 + (k & 1)) * 4]; const float m = float(z[3]) + 1; for (int i = 0; i < 3; ++i) c[i] += float(z[i]) * m; c[3] += float(z[3]); w += m; }
            for (int i = 0; i < 4; ++i) q[size_t(y * h + x) * 4 + size_t(i)] = uint8_t(c[i] / (i < 3 ? w : 4.0f) + 0.5f);
        }
        raw = q;
        if (cutout) { float lo = 0.25f, hi = 8; for (int i = 0; i < 10; ++i) { const float g = (lo + hi) / 2; (solid(q.data(), size_t(h * h), g) < cover ? lo : hi) = g; } for (size_t i = 3; i < q.size(); i += 4) q[i] = uint8_t(std::min(255.0f, float(q[i]) * hi + 0.5f)); }
        t.bytes.insert(t.bytes.end(), q.begin(), q.end()); ++t.mips;
    }
}

Texture texture(TextureId id) {
    Texture t; t.id = id;
    int n = 256; Px (*f)(Row&, float, float) = nullptr; void (*g)(Sheet&) = nullptr; Px back{0.8f, 0.8f, 0.8f, 0};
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
        case TextureId::Worn: f = worn; n = 512; break;
        case TextureId::Panel: f = panel; n = 512; break;
        case TextureId::Leather: f = leather; break;
        case TextureId::Checker: f = checker; n = 64; break;
        case TextureId::Rope: f = rope; n = 64; break;
        case TextureId::TreeCards: case TextureId::None: case TextureId::Count: return t;
    }
    t.width = t.height = n;
    std::vector<Px> p(size_t(n * n));
    if (f) { Row row; for (int y = 0; y < n; ++y) for (int x = 0; x < n; ++x) { row.pixel(); p[size_t(y * n + x)] = f(row, (float(x) + 0.5f) / float(n), (float(y) + 0.5f) / float(n)); } }
    else { Sheet s(n, back); g(s); p = std::move(s.p); }
    t.bytes.reserve(p.size() * 6); t.bytes.resize(p.size() * 4); uint8_t* o = t.bytes.data();
    const auto byte = [](float x) { return uint8_t(int(std::min(std::max(x + 0.5f, 0.0f), 255.0f))); };
    for (const Px& z : p) { o[0] = byte(z.r * 128); o[1] = byte(z.g * 128); o[2] = byte(z.b * 128); o[3] = byte(z.a * 255); o += 4; }
    addMips(t, g != nullptr);
    return t;
}

}  // namespace models
