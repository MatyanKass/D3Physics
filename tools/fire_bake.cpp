// Computes the pictures of fire that the demo plays.
//   g++ -std=c++20 -O3 -march=native -fopenmp tools/fire_bake.cpp -o build/fire_bake
//   build/fire_bake try NAME DIR SECONDS [size]     runs a scene and leaves a picture 10 times a second, and its last state
//   build/fire_bake film NAME DIR                  computes a film: DIR/NAME.raw, floats, kept so that the packing can be tried again
//   build/fire_bake pack OUT.bin DIR NAME...        packs films into one file (examples/phone/film.h)
//   build/fire_bake join OUT.bin OLD.bin DIR NAME... -GONE...   the films of an older file with these put in and those left out
//   build/fire_bake show FILE.bin DIR              unpacks and leaves a few pictures of each
//   build/fire_bake look NAME DIR/last.state DIR/picture.ppm [thick]     draws a state again
#include <chrono>
#include <cstdlib>
#include <string>

#include "../examples/phone/film.h"
#include "fire_look.h"

using namespace firebake;

namespace {

float noise1(int x, int y, int z, uint32_t seed) {
    uint32_t h = uint32_t(x) * 374761393u + uint32_t(y) * 668265263u + uint32_t(z) * 2147483629u + seed * 1274126177u;
    h = (h ^ (h >> 13)) * 1103515245u; h ^= h >> 16; h *= 2654435761u; h ^= h >> 15;
    return float(h & 0xffffff) / 16777216.0f;
}
float noise(float x, float y, float z, uint32_t seed) {
    const int i = int(std::floor(x)), j = int(std::floor(y)), k = int(std::floor(z));
    float f[3] = {x - float(i), y - float(j), z - float(k)}, s = 0;
    for (float& v : f) v = v * v * (3 - 2 * v);
    for (int c = 0; c < 8; ++c) { const int a = c & 1, b = (c >> 1) & 1, d = c >> 2; s += (a ? f[0] : 1 - f[0]) * (b ? f[1] : 1 - f[1]) * (d ? f[2] : 1 - f[2]) * noise1(i + a, j + b, k + d, seed); }
    return s;
}

struct Set {
    const char* name;
    int nx, ny, nz; float dx;     // the grid
    float wide, deep;             // m, the burning bed
    float flux;                   // kg of fuel a second and m^2, over the density of air (m/s)
    float patches;                // 0 an even pool .. 1 broken into spots
    float wind; float at;         // m/s at 10 m; where the bed lies, share of the grid
    Law law; Look look; float curl;
    int w = 128, h = 256, n = 64; float rate = 24, before = 1.6f;   // the film: dots, frames, frames a second, s until it starts
    float wideAt0 = 0, wideAtEnd = 0; // m, of the picture of a ball
    float ratio = 1;                 // a ball: how fast its fuel is thrown, over that of 2.8 kg of petrol
    float widenAt[2] = {0, 0};       // s; then the box is twice as wide
    bool charge = false;             // explosive: burnt already, full of soot, and it sweeps dust off the ground
    bool lit = false;                // smoke counts: the film holds how the sun gets through it (always so of a ball)
    float gust = 0;                  // m/s, of the wind that comes and goes and turns over a wide fire
    float ball = 0;               // kg of petrol thrown about at once; 0: a standing fire. The film then lasts `rate` s.
};
// When a frame of a film that does not go round is taken, s: close together at first.
float when(const Set& s, int i) { return s.rate * std::pow(float(i) / float(s.n - 1), 1.7f) + 0.03f; }
// The picture of the ball grows with it: how wide it is, m, when that frame is taken.
float window(const Set& s, float t) { return s.ball > 0 ? s.wideAt0 + (s.wideAtEnd - s.wideAt0) * t / s.rate : float(s.nx) * s.dx; }
Set make(const std::string& n) {
    Set s{"pool", 176, 352, 176, 0.0085f, 0.62f, 0.62f, 0.013f, 0.6f, 0, 0.5f, {}, {}, 0.0f};
    s.look.thick = 9; s.look.smoke = 3; s.look.gain = 0.7f;
    s.law.sootMake = 60; s.law.cool = 2600;
    if (n == "crate") { s.name = "crate"; s.wide = s.deep = 0.62f; s.flux = 0.012f; s.patches = 1; }
    if (n == "pool4" || n == "pool8" || n == "crate4") {   // the grid lies along the wind
        s.nx = 256; s.ny = 224; s.nz = 128; s.dx = 0.0085f; s.at = 0.24f; s.w = 192; s.h = 160; s.before = 1.3f; s.wind = 4;
        if (n == "pool4") s.name = "pool4";
        if (n == "crate4") { s.name = "crate4"; s.wide = s.deep = 0.6f; s.flux = 0.014f; s.patches = 1; }
        if (n == "pool8") { s.name = "pool8"; s.wind = 8; s.rate = 30; }
    }
    if (n == "carpet") {   // a thin film of petrol on the ground
        s.name = "carpet"; s.nx = 256; s.ny = 160; s.nz = 160; s.dx = 0.008f; s.wide = s.deep = 1.5f; s.flux = 0.005f; s.patches = 1; s.w = 192; s.h = 112; s.before = 1.2f;
    }
    if (n == "petrol" || n == "petrol4" || n == "petrol8") {   // a wide sheet of petrol with the smoke that comes off all of it
        s.name = "petrol"; s.nx = 224; s.ny = 288; s.nz = 160; s.dx = 0.04f; s.wide = 6; s.deep = 3.6f; s.flux = 0.082f; s.patches = 0.8f; s.lit = true; s.gust = 1.6f; s.curl = 0.5f;
        s.look.thick = 26; s.look.bare = 2; s.look.lean = 0.5f; s.look.smoke = 15; s.look.gain = 0.17f; s.law.sootBurn = 9; s.law.cool = 2600; s.w = 224; s.h = 288; s.rate = 14; s.before = 3.2f;
        if (n != "petrol") { s.nx = 320; s.ny = 192; s.at = 0.22f; s.w = 320; s.h = 192; s.wind = 4; s.gust = 1.4f; s.before = 2.6f; s.name = "petrol4"; }
        if (n == "petrol8") { s.wind = 8; s.gust = 2.4f; s.rate = 18; s.name = "petrol8"; }
    }
    if (n == "gas") { s.name = "gas"; s.nx = 128; s.nz = 128; s.wide = s.deep = 0.45f; s.flux = 0.028f; s.patches = 0.9f; s.law.sootMake = 22; s.law.sootBurn = 300; s.ny = 256; s.h = 256; }
    if (n == "ball") {
        s.name = "ball"; s.nx = 288; s.ny = 352; s.nz = 288; s.dx = 0.0245f; s.ball = 2.8f; s.curl = 0.9f; s.wide = s.deep = 4.6f; s.patches = 1; s.flux = 0.016f;
        s.look.thick = 26; s.look.lean = 0.5f; s.look.smoke = 15; s.look.gain = 0.24f; s.w = 256; s.h = 320; s.rate = 5.5f; s.wideAt0 = 10.5f; s.wideAtEnd = 28; s.law.sootBurn = 9; s.law.cool = 2300;
        s.widenAt[0] = 0.10f; s.widenAt[1] = 1.25f;
    }
    if (n == "charge") {   // a kilogram of explosive on soil: a dome of torn earth, dark with soot below and inside, pale with fine dust above
        s.name = "charge"; s.nx = 256; s.ny = 224; s.nz = 256; s.dx = 0.04f; s.ball = 1.6f; s.charge = true; s.ratio = 1.5f; s.curl = 1.5f; s.wide = s.deep = 3; s.flux = 0;
        s.look.thick = 26; s.look.lean = 0.5f; s.look.smoke = 15; s.look.gain = 0.24f; s.look.tones = true; s.w = 320; s.h = 224; s.n = 56; s.rate = 5; s.wideAt0 = 9; s.wideAtEnd = 26;
        s.law.sootBurn = 0; s.law.sootMake = 0; s.law.cool = 9000; s.law.hot = 1080; s.law.weight = 0.03f; s.widenAt[0] = 0.16f; s.widenAt[1] = 1.1f;
    }
    if (std::getenv("FIRE_HALF")) { s.nx /= 2; s.ny /= 2; s.nz /= 2; s.dx *= 2; s.w = s.w / 32 * 16; s.h = s.h / 32 * 16; }   // a quick look
    return s;
}

struct Run {
    Set s; Grid g; std::vector<float> bed; std::vector<V8> none;
    explicit Run(const Set& q) : s(q), g(q.nx, q.ny, q.nz, q.dx) {
        g.law = s.law; g.windTop = s.wind; g.curl = s.curl; g.start();
        if (s.ball > 0) throwFuel();
        makeBed();
    }
    void makeBed() {
        bed.resize(size_t(s.nx) * size_t(s.nz));
        for (int k = 0; k < s.nz; ++k) for (int i = 0; i < s.nx; ++i) {
            const float x = (float(i) + 0.5f - float(s.nx) * s.at) * s.dx, z = (float(k) + 0.5f - float(s.nz) * 0.5f) * s.dx;
            const float r = std::sqrt(4 * x * x / (s.wide * s.wide) + 4 * z * z / (s.deep * s.deep)) + 0.25f * (noise(x * 4.5f / s.wide, z * 4.5f / s.wide, 0, 3) - 0.5f);
            const float p = 0.6f * noise(x * 6 / s.wide + 40, z * 6 / s.wide + 40, 0, 7) + 0.4f * noise(x * 14 / s.wide + 40, z * 14 / s.wide + 40, 0, 8);
            bed[size_t(i + s.nx * k)] = std::clamp((1 - r) * 8, 0.0f, 1.0f) * (1 - s.patches + s.patches * std::clamp((p - 0.42f) * 9, 0.0f, 1.0f) * 2);
        }
    }
    // The cloud outgrows its box: it goes on in one of cells twice as large. Fluxes and shares are kept.
    int widened = 0;
    bool wantsRoom() const { return s.ball > 0 && widened < 2 && float(g.time) > s.widenAt[widened]; }
    void widen(int nx, int ny, int nz) {
        Grid n(nx, ny, nz, 2 * s.dx); n.law = g.law; n.windTop = g.windTop; n.curl = g.curl; n.start(); n.time = g.time;
        const int ox = (nx - s.nx / 2) / 2, oz = (nz - s.nz / 2) / 2;
        #pragma omp parallel for
        for (int k = 0; k < s.nz / 2; ++k) for (int j = 0; j < s.ny / 2; ++j) for (int i = 0; i < s.nx / 2; ++i) {
            V8 m{}; for (int q = 0; q < 8; ++q) m += g.a[g.at(2 * i + (q & 1), 2 * j + (q >> 1 & 1), 2 * k + (q >> 2))];
            for (int c = 0; c < 8; ++c) m[c] *= 0.125f;
            n.a[n.at(i + ox, j, k + oz)] = m;
        }
        ++widened; g = std::move(n); s.nx = nx; s.ny = ny; s.nz = nz; s.dx *= 2;
        g.faces(); for (float& d : g.div) d = 0;
        g.project(6, 0.01f); makeBed();
    }
    // Petrol as a charge under it has just thrown it: a torn half ball of mist in air, still cold, that flies outwards. The
    // charge has spent its first metres already; how thick the mist is differs from place to place on all scales.
    static constexpr float kMist = 0.17f;   // mean share of fuel
    void throwFuel() {
        const float r0 = std::cbrt(s.ball / 1.2f / kMist * 1.5f / 3.1416f);
        for (int k = 0; k < s.nz; ++k) for (int j = 0; j < s.ny; ++j) for (int i = 0; i < s.nx; ++i) {
            const float x = (float(i) + 0.5f - float(s.nx) * s.at) * s.dx, y = (float(j) + 0.5f) * s.dx, z = (float(k) + 0.5f - float(s.nz) * 0.5f) * s.dx, r = std::sqrt(x * x + y * y + z * z);
            if (r > 2 * r0) continue;
            const float u = x / r, v = y / r, w = z / r; const uint32_t own = s.charge ? 100 : 0;   // a shape of its own
            // how far each way: a few big lobes, and thin fingers that shoot ahead of them
            const float fq = s.charge ? 17.0f : 11.0f, finger = std::pow(noise(u * fq + 19, v * fq + 19, w * fq + 19, 28 + own), 4.0f);
            float ray = 0.50f * noise(u * 1.7f + 9, v * 1.7f + 9, w * 1.7f + 9, 21 + own) + 0.24f * noise(u * 4.3f + 9, v * 4.3f + 9, w * 4.3f + 9, 22 + own) + 0.12f * noise(u * 11 + 19, v * 11 + 19, w * 11 + 19, 23 + own) + 0.5f * finger;
            if (s.charge) ray = 0.5f + 0.55f * (ray - 0.5f) + 0.25f * (noise(u * 6 + 9, v * 6 + 9, w * 6 + 9, 129) - 0.5f);   // a dome, not one lobe
            const float edge = r0 * (0.45f + 1.1f * ray), in = std::clamp((edge - r) / 0.16f + 0.5f, 0.0f, 1.0f);
            if (in <= 0) continue;
            V8& c = g.a[g.at(i, j, k)];
            const float mid = noise(x * 1.3f + 60, y * 1.3f + 60, z * 1.3f + 60, 25 + own), fine = noise(x * 3.7f + 90, y * 3.7f + 90, z * 3.7f + 90, 24 + own), least = 0.55f * noise(x * 8 + 90, y * 8 + 90, z * 8 + 90, 26 + own) + 0.45f * noise(x * 17 + 30, y * 17 + 30, z * 17 + 30, 27 + own);
            const float lump = std::max(0.0f, 0.34f * mid + 0.33f * fine + 0.33f * least - 0.2f) / 0.3f, fast = in * 32 * s.ratio * (r / edge) * (0.4f + 1.2f * ray) * (0.2f + 0.6f * fine + 1.0f * least);
            c[MIX] = std::min(1.0f, in * kMist * std::pow(lump, 1.7f)); c[OLD] = g.law.air; c[LOSS] = s.charge ? 0.3f * g.law.rise(c[MIX]) : g.law.rise(c[MIX]); if (s.charge) {   // earth and soot, thrown to the sides more than up
                c[LOSS] = 0.6f * g.law.rise(c[MIX]); c[SOOT] = in * std::min(1.0f, 0.08f + 0.6f * std::pow(lump, 1.5f));
                const float high = y / r0, pale = std::clamp((high + 0.5f * (r / edge) - 0.95f + 0.9f * (fine - 0.5f)) * 2.2f, 0.0f, 1.0f); c[TAG] = pale * c[SOOT];
                c[VX] = 1.25f * u * fast; c[VY] = (0.12f + 0.95f * v) * fast; c[VZ] = 1.25f * w * fast;
                continue;
            }
            c[VX] = u * fast; c[VY] = (0.2f + 1.15f * v) * fast; c[VZ] = w * fast;
        }
        g.faces();
        for (float& d : g.div) d = 0;
        g.project(6, 0.01f);
    }
    void step(float dt, int cycles) {
        const float t = float(g.time);
        if (s.gust > 0) g.windTop = s.wind + s.gust * (0.6f * std::sin(t * 1.9f + 1) + 0.4f * std::sin(t * 4.3f));
        g.step(dt, cycles, [&](int i, int j, int k, V8& v, float d) {
            if (s.charge) {   // the gas that rushes out along the ground takes dust with it
                const float x = (float(i) + 0.5f - float(s.nx) * s.at) * s.dx, z = (float(k) + 0.5f - float(s.nz) * 0.5f) * s.dx, r = std::sqrt(x * x + z * z), front = 1.2f + 4.2f * std::sqrt(t);
                const float y = (float(j) + 0.5f) * s.dx, gust = noise(x * 1.1f + 7, z * 1.1f + 7, 3, 41) * noise(x * 3.3f + 7, z * 3.3f + 7, 5, 42) * 4;
                // the blast goes on pushing the earth outwards for some tenths of a second
                if (t < 0.6f && v[SOOT] > 0.01f) { const float push = 42 * std::exp(-t / 0.16f) * std::min(v[SOOT] * 3, 1.0f) * d / std::max(std::sqrt(r * r + y * y), 0.6f); v[VX] += x * push; v[VZ] += z * push; v[VY] += 0.8f * y * push; }
                // and the eddies it left, of four metres down to one, tear the cloud into lumps and spread it as they die down
                if (v[SOOT] > 0.004f) for (int e = 0; e < 3; ++e) {
                    const float f = 0.27f * float(1 << e), a = (e == 0 ? 7.0f : 9.0f) * std::exp(-t / 1.6f) * d; const float T = t * 0.5f * float(1 << e);
                    v[VX] += (noise(x * f + 20, y * f + 20, z * f + 20 + T, 61 + uint32_t(e)) - 0.5f) * 2 * a; v[VY] += (noise(x * f + 20, y * f + 20 - T, z * f + 20, 64 + uint32_t(e)) - 0.5f) * 1.4f * a; v[VZ] += (noise(x * f + 20 + T, y * f + 20, z * f + 20, 67 + uint32_t(e)) - 0.5f) * 2 * a;
                    if (e == 0) { v[VX] += x * 0.30f * a; v[VZ] += z * 0.30f * a; }
                }
                // dust stands up from the ground under all of it, dark in the middle
                if (y < 0.3f && t < 1.4f && r < front) { const float up = std::exp(-2.6f * t) * gust; v[SOOT] += 1.6f * up * d; v[TAG] += 0.35f * up * d * std::clamp(r / 3, 0.0f, 1.0f); v[VX] += x / r * 14 * up * d; v[VZ] += z / r * 14 * up * d; v[VY] += 9 * up * d; }
                return;
            }
            if (s.ball > 0) {   // the flame runs out from the charge through the mist
                if (j < 3 && t > 0.3f) v[MIX] += (1 - v[MIX]) * std::min(1.0f, bed[size_t(i + s.nx * k)] * s.flux * std::clamp((1.7f - t) / 0.9f, 0.0f, 1.0f) * d / (3 * s.dx));
                if (t > 0.25f || v[TAG] > 0.5f || v[MIX] < 0.004f) return;
                const float x = (float(i) + 0.5f - float(s.nx) * s.at) * s.dx, y = float(j) * s.dx, z = (float(k) + 0.5f - float(s.nz) * 0.5f) * s.dx;
                if (std::sqrt(x * x + y * y + z * z) < 0.5f + 34 * t + 1.6f * (noise(x * 2 + 50, y * 2 + 50, z * 2 + 50, 31) - 0.5f)) { v[TAG] = 1; v[LOSS] = 0; }
                else v[LOSS] = 1e9f;
                return;
            }
            if (j >= 4) return;
            const float b = bed[size_t(i + s.nx * k)] * (s.lit ? wax(i, k, t) : 1.0f);
            if (b <= 0) return;
            if (s.lit) { if (float(j) * s.dx < 0.12f) v[MIX] = std::max(v[MIX], std::min(0.6f, s.flux * b)); }   // cells this large would thin a flux to nothing: the vapour over the sheet is given instead
            else v[MIX] += (1 - v[MIX]) * std::min(1.0f, b * s.flux * d / (4 * s.dx));
            // the gas comes off unevenly
            const float x = float(i) * s.dx, z = float(k) * s.dx;
            if (s.lit) {   // eddies of the wind over the ground, a metre and a third of one wide
                const float X = x - 0.5f * s.wind * t;
                for (int e = 0; e < 2; ++e) { const float f = e ? 3.1f : 0.9f, a = (e ? 9.0f : 6.0f) * d * float(s.gust); v[VX] += (noise(X * f, z * f, t * f * 1.3f, 14 + uint32_t(e)) - 0.5f) * a; v[VZ] += (noise(X * f, z * f, t * f * 1.3f, 17 + uint32_t(e)) - 0.5f) * a; }
                return;
            }
            v[VX] += (noise(x * 14, z * 14, t * 5, 11) - 0.5f) * 9 * d; v[VZ] += (noise(x * 14, z * 14, t * 5, 12) - 0.5f) * 9 * d; v[VY] += (noise(x * 14, z * 14, t * 5, 13) - 0.4f) * 4 * d;
        });
    }
    // A wide sheet of petrol does not burn evenly: patches a metre or two wide flare up and die down.
    float wax(int i, int k, float t) const {
        const float x = float(i) * s.dx, z = float(k) * s.dx, n = 0.6f * noise(x * 0.75f + 3, z * 0.75f + 3, t * 0.9f, 51) + 0.4f * noise(x * 2.1f + 3, z * 2.1f + 3, t * 1.6f, 52);
        return std::clamp((n - 0.30f) * 4.2f, 0.12f, 2.2f);
    }
    // How much light from the left, the right, above and the eye gets to each cell.
    std::vector<std::array<float, 4>> sun() const {
        std::vector<std::array<float, 4>> l(g.a.size());
        const float k = s.look.smoke * s.dx;
        // Slice by slice; on its way the light is spread a little to the sides, as smoke scatters it: without that a small lump
        // throws a shadow like a drawn line.
        const int N[3] = {s.nx, s.ny, s.nz};
        auto march = [&](int axis, int from, int step, size_t out) {
            const int p = axis == 0 ? 2 : 0, q = axis == 1 ? 2 : 1, P = N[p], Q = N[q]; std::vector<float> t(size_t(P) * size_t(Q), 1.f), u = t;
            for (int n = 0, a = from; n < N[axis]; ++n, a += step) {
                #pragma omp parallel for
                for (int j = 0; j < Q; ++j) for (int i = 0; i < P; ++i) {
                    auto v = [&](int I, int J) { return I < 0 || J < 0 || I >= P || J >= Q ? 1.0f : t[size_t(I) + size_t(P) * size_t(J)]; };
                    int c[3]; c[axis] = a; c[p] = i; c[q] = j; const size_t o = g.at(c[0], c[1], c[2]);
                    u[size_t(i) + size_t(P) * size_t(j)] = l[o][out] = (0.52f * v(i, j) + 0.12f * (v(i - 1, j) + v(i + 1, j) + v(i, j - 1) + v(i, j + 1))) * std::exp(-k * g.a[o][SOOT]);
                }
                std::swap(t, u);
            }
        };
        march(0, 0, 1, 0); march(0, s.nx - 1, -1, 1); march(1, s.ny - 1, -1, 2); march(2, 0, 1, 3);
        return l;
    }
    float dt(float most) const { return std::min(most, 2.5f * s.dx / std::max(g.fastest(), 0.5f)); }
};


// ---- films

std::vector<Dot> frameOf(const Run& r, int fine) {
    const Set& s = r.s; const float wide = window(s, float(r.g.time)), dot = wide / float(s.w);
    if (s.ball <= 0 && !s.lit) return picture(r.g, s.look, 0, 0, 0, dot, s.w, s.h, fine);
    const auto l = r.sun();
    return picture(r.g, s.look, 0, s.ball > 0 ? 0.5f * (float(s.nx) * s.dx - wide) : 0.0f, 0, dot, s.w, s.h, fine, &l);
}
int film(const Set& s, const std::string& dir) {
    Run r(s); std::vector<std::vector<Dot>> f;
    const int spare = s.ball > 0 ? 0 : 24, all = s.n + spare; const auto t0 = std::chrono::steady_clock::now();
    for (int i = 0; i < all; ++i) {
        const double at = s.ball > 0 ? double(when(s, i)) : double(s.before) + double(i) / double(s.rate);
        while (r.g.time < at - 1e-6) r.step(std::min(r.dt(s.ball > 0 ? 1 / 60.0f : 1 / 120.0f), float(at - r.g.time) + 1e-6f), 2);
        if (r.wantsRoom()) r.widen(s.nx, s.ny, s.nz);
        f.push_back(frameOf(r, 2));
        if (i % 8 == 0) { std::printf("%s: frame %d of %d, %.0f s of work\n", s.name, i, all, std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count()); std::fflush(stdout); }
    }
    FILE* o = std::fopen((dir + "/" + s.name + ".raw").c_str(), "wb"); if (!o) return 1;
    for (const auto& p : f) std::fwrite(p.data(), sizeof(Dot), p.size(), o);
    return std::fclose(o);
}
// Fills what is empty from its surroundings, so that nothing false is mixed in at the edges.
void spread(std::vector<float>& v, std::vector<float> weight, int w, int h, float none) {
    if (w > 1 && h > 1 && w % 2 == 0 && h % 2 == 0) {
        std::vector<float> c(size_t(w / 2 * (h / 2))), cw(c.size());
        for (int y = 0; y < h / 2; ++y) for (int x = 0; x < w / 2; ++x) { float s = 0, k = 0; for (int q = 0; q < 4; ++q) { const size_t o = size_t(2 * x + (q & 1) + w * (2 * y + (q >> 1))); s += v[o] * weight[o]; k += weight[o]; } c[size_t(x + w / 2 * y)] = k > 0 ? s / k : none; cw[size_t(x + w / 2 * y)] = std::min(k, 1.0f); }
        spread(c, cw, w / 2, h / 2, none);
        for (int y = 0; y < h; ++y) for (int x = 0; x < w; ++x) { const size_t o = size_t(x + w * y); const float k = std::min(weight[o], 1.0f); v[o] = v[o] * k + c[size_t(x / 2 + w / 2 * (y / 2))] * (1 - k); }
    } else { float s = 0, k = 0; for (size_t i = 0; i < v.size(); ++i) { s += v[i] * weight[i]; k += weight[i]; } for (size_t i = 0; i < v.size(); ++i) if (weight[i] <= 0) v[i] = k > 0 ? s / k : none; }
}
bool packOne(const Set& s, const std::string& dir, std::vector<uint8_t>& out) {
    const bool ball = s.ball > 0, lit = ball || s.lit; const int spare = ball ? 0 : 24, w = s.w, h = s.h; const size_t px = size_t(w) * size_t(h);
    std::vector<std::vector<Dot>> f(size_t(s.n + spare), std::vector<Dot>(px));
    FILE* in = std::fopen((dir + "/" + s.name + ".raw").c_str(), "rb"); if (!in) return false;
    for (auto& p : f) if (std::fread(p.data(), sizeof(Dot), px, in) != px) { std::fclose(in); return false; }
    std::fclose(in);
    auto lum = [&](const Dot& d) { return 0.2126f * d.r + 0.7152f * d.g + (s.charge ? 0 : 0.0722f * d.b); };
    std::vector<std::vector<Dot>> g;
    if (ball) g = f;
    else {   // where does it go on most like the frames before its start? There the end runs over into them.
        const int over = 10; int best = over; float least = 1e30f;
        for (int a = over; a + s.n <= s.n + spare; ++a) {
            float e = 0; for (int k = 1; k <= 4; ++k) for (size_t i = 0; i < px; ++i) e += std::fabs(std::sqrt(lum(f[size_t(a - k)][i])) - std::sqrt(lum(f[size_t(a + s.n - k)][i])));
            if (e < least) { least = e; best = a; }
        }
        for (int i = 0; i < s.n; ++i) {
            g.push_back(f[size_t(best + i)]);
            const float m = float(i - (s.n - over) + 1) / float(over + 1);
            if (m > 0) for (size_t p = 0; p < px; ++p) { float* x = &g.back()[p].r; const float* y = &f[size_t(best + i - s.n)][p].r; const float e = m * m * (3 - 2 * m); for (size_t c = 0; c < sizeof(Dot) / 4; ++c) x[c] += (y[c] - x[c]) * e; }
        }
    }
    // a camera leaves its shutter open for 1/50 s: what moves is drawn out along its way
    for (auto& p : g) {
        const std::vector<Dot> sharp = p; const float dot = window(s, ball ? when(s, int(&p - &g[0])) : 0) / float(w);
        #pragma omp parallel for
        for (int y = 0; y < h; ++y) for (int x = 0; x < w; ++x) {
            const size_t o = size_t(x + w * y); float u = 0, v = 0, m = 0;
            for (int b = -2; b <= 2; ++b) for (int a = -2; a <= 2; ++a) { const int X = x + a, Y = y + b; if (X < 0 || Y < 0 || X >= w || Y >= h) continue; const Dot& d = sharp[size_t(X + w * Y)]; u += d.u; v += d.v; m += d.w; }
            if (m < 1e-5f) continue;
            const float mx = u / m * 0.02f / dot, my = v / m * 0.02f / dot; const int n = std::clamp(int(std::hypot(mx, my) * 1.5f) + 1, 1, 15) | 1;
            Dot sum{};
            for (int k = 0; k < n; ++k) {
                const float f = (float(k) + 0.5f) / float(n) - 0.5f, X = std::clamp(float(x) + mx * f, 0.0f, float(w) - 1.001f), Y = std::clamp(float(y) + my * f, 0.0f, float(h) - 1.001f); const int i = int(X), j = int(Y); const float a = X - float(i), b = Y - float(j);
                for (int q = 0; q < 4; ++q) { const float* e = &sharp[size_t(i + (q & 1) + w * (j + (q >> 1)))].r; const float c = (q & 1 ? a : 1 - a) * (q >> 1 ? b : 1 - b) / float(n); for (size_t z = 0; z < sizeof(Dot) / 4; ++z) (&sum.r)[z] += e[z] * c; }
            }
            p[o] = sum;
        }
    }
    float top = 0; for (const auto& p : g) for (const Dot& d : p) top = std::max(top, lum(d));
    float mx = 0, my = 0;
    const float dot = (ball ? s.wideAtEnd : float(s.nx) * s.dx) / float(w);
    // how fast what is at a dot of that frame runs through the picture, dots a second, while the picture itself grows
    auto drift = [&](int i, float x, float y, float u, float v) {
        if (!ball) return std::array<float, 2>{u / dot, v / dot};
        const float W = window(s, when(s, i)), grow = (s.wideAtEnd - s.wideAt0) / s.rate / W;
        return std::array<float, 2>{u * float(w) / W - (x - 0.5f * float(w)) * grow, v * float(w) / W - y * grow};
    };
    auto gap = [&](int i) { return ball ? (i + 1 < s.n ? when(s, i + 1) - when(s, i) : when(s, i) - when(s, i - 1)) : 1 / s.rate; };
    for (int i = 0; i < s.n; ++i) for (int y = 0; y < h; ++y) for (int x = 0; x < w; ++x) {
        const Dot& d = g[size_t(i)][size_t(x + w * y)]; if (d.w <= 0.02f) continue;
        const auto q = drift(i, float(x) + 0.5f, float(y) + 0.5f, d.u / d.w, d.v / d.w);
        mx = std::max(mx, std::fabs(q[0]) * gap(i) / float(w)); my = std::max(my, std::fabs(q[1]) * gap(i) / float(h));
    }
    d3film::Film head{}; std::strncpy(head.name, s.name, 7);
    head.w = w; head.h = h; head.n = s.n; head.fine = lit ? 2 : 1; head.coarse = lit ? 7 : 4;
    head.wide = float(w) * dot; head.high = float(h) * dot; head.foot = ball ? 0.5f * s.wideAtEnd : float(s.nx) * s.dx * s.at; head.wide0 = ball ? s.wideAt0 / s.wideAtEnd : 1; head.rate = s.rate; head.moveX = mx; head.moveY = my; head.light = top; head.size = s.wide; head.loop = ball ? 0.0f : 1.0f;
    {   // the height that 95 % of the light stays under, and the slope of its middle
        std::vector<double> row(size_t(h), 0); double all = 0, sy = 0, sx = 0, syy = 0, sxy = 0;
        for (const auto& p : g) for (int y = 0; y < h; ++y) for (int x = 0; x < w; ++x) { const double l = std::min(1.0, double(lum(p[size_t(x + w * y)]) / top) * 20), Y = (y + 0.5) * double(dot), X = (x + 0.5) * double(dot) - double(head.foot); row[size_t(y)] += l; all += l; sy += l * Y; sx += l * X; syy += l * Y * Y; sxy += l * X * Y; }
        double sum = 0; int y = 0; while (y < h && sum < 0.95 * all) sum += row[size_t(y++)];
        head.tall = float(y) * dot; head.lean = float((sxy / all - sx * sy / all / all) / (syy / all - sy * sy / all / all));
        std::printf("%s: %.2f m high, leans %.2f\n", s.name, double(head.tall), double(head.lean));
    }
    std::vector<std::vector<uint8_t>> planes(size_t(head.fine + head.coarse)); std::vector<float> quality;
    static std::vector<float> warm; if (warm.empty()) for (int c = 0; c < 256; ++c) { const auto b = planck(double(d3film::kCool + float(c) / 255 * d3film::kSpan)); warm.push_back(b[1] / b[0]); }
    auto byte = [](float v) { return uint8_t(std::clamp(v + 0.5f, 0.0f, 255.0f)); };
    for (int i = 0; i < s.n; ++i) {
        const auto& p = g[size_t(i)];
        for (const Dot& d : p) planes[0].push_back(byte(255 * std::log2(1 + d3film::kSpread * lum(d) / top) / std::log2(1 + d3film::kSpread)));
        if (lit) for (const Dot& d : p) planes[1].push_back(byte(255 * (1 - d.through)));
        const int W = w / 2, H = h / 2; const size_t n = size_t(W * H);
        std::vector<float> c[8], k[2]; for (auto& v : c) v.resize(n); for (auto& v : k) v.resize(n);
        for (int y = 0; y < H; ++y) for (int x = 0; x < W; ++x) {
            Dot d{}; for (int q = 0; q < 4; ++q) { const float* e = &p[size_t(2 * x + (q & 1) + w * (2 * y + (q >> 1)))].r; for (size_t m = 0; m < sizeof(Dot) / 4; ++m) (&d.r)[m] += e[m] / 4; }
            const size_t o = size_t(x + W * y); const float rel = d.r > 1e-6f ? d.g / d.r : 0;
            c[0][o] = float(std::lower_bound(warm.begin(), warm.end(), rel) - warm.begin()); k[0][o] = std::min(1.0f, lum(d) / top * 300);
            if (s.charge) { c[0][o] = 255 * std::min(1.0f, d.b / std::max(1 - d.through, 1e-4f)); k[0][o] = std::min(1.0f, (1 - d.through) * 25); }   // the tone of the dust; what glows is the flash, whose colour is known
            k[1][o] = std::min(1.0f, d.w * 50);
            if (d.w > 1e-6f) { const auto q = drift(i, float(2 * x + 1), float(2 * y + 1), d.u / d.w, d.v / d.w); c[1][o] = 128 + 127 * q[0] * gap(i) / float(w) / mx; c[2][o] = 128 + 127 * q[1] * gap(i) / float(h) / my; }
            const float op = 1 - d.through; c[3][o] = 255 * op;
            for (int m = 0; m < 4; ++m) c[4 + m][o] = op > 1e-4f ? 255 * std::min(1.0f, d.sun[m] / op) : 255;
        }
        std::vector<float> kc = k[1]; for (size_t o = 0; o < n; ++o) kc[o] = std::min(1.0f, c[3][o] / 10);
        spread(c[0], k[0], W, H, 128); spread(c[1], k[1], W, H, 128); spread(c[2], k[1], W, H, 128); for (int m = 4; m < 8; ++m) spread(c[m], kc, W, H, 255);
        const int from[] = {0, 1, 2, 4, 5, 6, 7}, fire[] = {0, 1, 2, 3};
        for (int m = 0; m < head.coarse; ++m) for (float v : c[lit ? from[m] : fire[m]]) planes[size_t(head.fine + m)].push_back(byte(v));
    }
    for (int i = 0; i < head.fine; ++i) quality.push_back(i ? 9.0f : 7.0f);
    for (int i = 0; i < head.coarse; ++i) quality.push_back(i == 0 ? 10.0f : i < 3 ? 7.0f : 9.0f);
    const std::vector<uint8_t> data = d3film::pack(head, planes, quality);
    head.bytes = int32_t(data.size());
    out.insert(out.end(), reinterpret_cast<const uint8_t*>(&head), reinterpret_cast<const uint8_t*>(&head + 1)); out.insert(out.end(), data.begin(), data.end());
    size_t at = 0; std::printf("%s: %zu kB, light up to %.2f, moves %.3f %.3f; planes kB:", s.name, data.size() / 1024, double(top), double(mx), double(my));
    while (at < data.size()) { uint32_t b; std::memcpy(&b, &data[at], 4); std::printf(" %u", b / 1024); at += 8 + b; } std::printf("\n");
    return true;
}
int show(const char* path, const std::string& dir) {
    std::vector<uint8_t> d; FILE* f = std::fopen(path, "rb"); if (!f) return 1;
    for (int c; (c = std::fgetc(f)) != EOF;) d.push_back(uint8_t(c));
    std::fclose(f);
    for (const auto& [h, p] : d3film::open(d.data(), d.size())) {
        std::vector<std::vector<uint8_t>> v(size_t(h.fine + h.coarse));
        for (size_t i = 0; i < v.size(); ++i) if (!d3film::unpack(h, p, int(i), v[i])) return 1;
        for (int i = 0; i < 16; ++i) {
            const int k = i * h.n / 16; const size_t o = size_t(h.w) * size_t(h.h) * size_t(k); char n[300]; std::snprintf(n, sizeof n, "%s/%s-%02d.pgm", dir.c_str(), h.name, i);
            FILE* q = std::fopen(n, "wb"); std::fprintf(q, "P5\n%d %d\n255\n", h.w, h.h); for (int y = h.h - 1; y >= 0; --y) std::fwrite(&v[0][o + size_t(h.w * y)], 1, size_t(h.w), q); std::fclose(q);
        }
    }
    return 0;
}

}  // namespace

int main(int n, char** a) {
    if (n > 4 && std::string(a[1]) == "pack") {
        std::vector<uint8_t> out = {'D', '3', 'F', '1', uint8_t(n - 4), 0, 0, 0};
        for (int i = 4; i < n; ++i) if (!packOne(make(a[i]), a[3], out)) return 1;
        FILE* f = std::fopen(a[2], "wb"); if (!f) return 1;
        std::fwrite(out.data(), 1, out.size(), f); std::printf("%zu kB\n", out.size() / 1024); return std::fclose(f);
    }
    if (n > 5 && std::string(a[1]) == "join") {   // the films of an older file stay, but for those that are packed anew
        std::vector<uint8_t> old, out = {'D', '3', 'F', '1', 0, 0, 0, 0}; FILE* f = std::fopen(a[3], "rb"); if (!f) return 1;
        for (int c; (c = std::fgetc(f)) != EOF;) old.push_back(uint8_t(c));
        std::fclose(f);
        for (const auto& [h, p] : d3film::open(old.data(), old.size())) {
            bool anew = false; for (int i = 5; i < n; ++i) anew |= std::string(a[i]) == h.name || a[i] == "-" + std::string(h.name);
            if (anew) continue;
            const uint8_t* head = reinterpret_cast<const uint8_t*>(&h); out.insert(out.end(), head, head + sizeof h); out.insert(out.end(), p, p + h.bytes); ++out[4];
        }
        for (int i = 5; i < n; ++i) if (a[i][0] != '-') { if (!packOne(make(a[i]), a[4], out)) return 1; ++out[4]; }
        f = std::fopen(a[2], "wb"); if (!f) return 1;
        std::fwrite(out.data(), 1, out.size(), f); std::printf("%zu kB\n", out.size() / 1024); return std::fclose(f);
    }
    if (n > 3 && std::string(a[1]) == "show") return show(a[2], a[3]);
    if (n > 3 && std::string(a[1]) == "film") return film(make(a[2]), a[3]);
    if (n < 5) return std::fprintf(stderr, "see the head of tools/fire_bake.cpp\n"), 1;
    const std::string what = a[1]; Set s = make(a[2]);
    const float dark[3] = {0.012f, 0.012f, 0.012f}, day[3] = {0.30f, 0.40f, 0.55f}; const bool lit = s.ball > 0 || s.lit; const float* back = lit ? day : dark;
    if (what == "try") {
        const std::string dir = a[3]; const float end = float(std::atof(a[4]));
        Run r(s);
        if (n > 5) r.g.load(a[5]);
        const auto t0 = std::chrono::steady_clock::now(); int shot = 0, steps = 0; float next = 0.1f;
        while (r.g.time < double(end)) {
            if (r.wantsRoom()) r.widen(s.nx, s.ny, s.nz);
            r.step(r.dt(1 / 150.0f), 2); ++steps;
            if (float(r.g.time) >= next) {
                next += 0.1f;
                const int w = s.w * 3 / 2, h = s.h * 3 / 2; const auto l = lit ? r.sun() : std::vector<std::array<float, 4>>(r.g.a.size());
                char f[300]; std::snprintf(f, sizeof f, "%s/%s%03d.ppm", dir.c_str(), s.name, ++shot);
                ppm(f, picture(r.g, s.look, 0, s.ball > 0 ? 0.5f * (float(r.s.nx) * r.s.dx - window(s, float(r.g.time))) : 0.0f, 0, window(s, float(r.g.time)) / float(w), w, h, 1, &l), w, h, back, lit, s.charge);
                std::printf("%.2f s, %d steps, fastest %.1f m/s, divergence left %.2f 1/s, %.0f s of work\n", r.g.time, steps, double(r.g.fastest()), double(r.g.left), std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count()); std::fflush(stdout);
            }
        }
        return r.g.save((dir + "/last.state").c_str()) ? 0 : 1;
    }
    if (what == "look") {
        Run r(s); if (!r.g.load(a[3])) return 1;
        if (n > 5) s.look.thick = float(std::atof(a[5]));
        if (n > 7) s.look.gain = float(std::atof(a[7]));
        const int w = s.nx * 3, h = s.ny * 3;
        return ppm(a[4], picture(r.g, s.look, n > 6 ? std::atoi(a[6]) : 0, 0, 0, s.dx / 3, w, h, 1), w, h, back) ? 0 : 1;
    }
    return 1;
}
