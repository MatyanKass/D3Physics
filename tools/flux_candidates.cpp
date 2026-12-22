// The choice behind Flux, with numbers: three ways to carry light between the same surfaces of the same
// voxels, against the reference path tracer.
//   lattice   the sweep Flux uses: rays shift by whole cells, only surfaces and wanted cells are touched
//   upwind    discrete ordinates as in the textbooks: every cell takes a weighted mean of the cells before it
//   cascades  radiance cascades in 3D: probes twice as far apart, four times as many directions and rays four
//             times as long from level to level (idea: https://arxiv.org/abs/2607.20384 and the work it cites);
//             a plain version of our own, merged without visibility tests
// All get the same direct light, the same reflections and the same averaging over cycles; one thread; the
// processor time is that of one cycle. Also: direct light by voxels alone against tables with exact edges.
//   tools/build3d.sh tools/flux_candidates.cpp
#include <cstdio>
#include <cstring>
#include <ctime>
#include <functional>

#include "../d3physics/src/d3/flux_impl.h"
#include "flux_ref.h"

using namespace fluxref;
using namespace d3::phys::dim3::flux;
using namespace d3::simd;

static double now() { return double(std::clock()) * 1000 / CLOCKS_PER_SEC; }
static constexpr float kPiF = 3.14159265f;

struct Room {  // what all candidates share: taken from a finished Flux level
    const Transport& t;
    const Field& f;
    int n;
    std::vector<F4> landed, albedo, shine;
    std::vector<int32_t> wallAt[3];  // of the face to the next cell along each axis: 1 + wall
    Room(const Flux& flux) : t(flux.data().levels[0]->light), f(t.field), n(f.n) {
        for (auto& w : wallAt) w.assign(size_t(n) * size_t(n) * size_t(n), 0);
        for (size_t i = 0; i < t.walls.size(); ++i) wallAt[t.walls[i].axis][size_t(t.walls[i].cell)] = int32_t(i) + 1;
        for (size_t i = 0; i < t.surfels.size(); ++i) { landed.push_back(flux.data().levels[0]->landed[i]); albedo.push_back(load(flux.data().rows[t.surfels[i].surf].albedo)); }
        shine.resize(landed.size());
    }
    void light(const std::vector<F4>& e) {
        for (size_t i = 0; i < shine.size(); ++i) {
            const Surfel& s = t.surfels[i];
            shine[i] = albedo[i] * (landed[i] + evaluate(&e[size_t(f.probe[size_t(s.cell)]) * 6], unpackNormal(s.normal))) * splat(1 / kPiF);
        }
    }
};

// One cycle: from `shine` to six sides per probe.
using Carrier = std::function<void(Room&, uint64_t cycle, std::vector<F4>& sum)>;

static void upwind(Room& r, uint64_t cycle, std::vector<F4>& sum) {
    const int n = r.n, step[3] = {1, n, n * n};
    static std::vector<F4> L;
    L.resize(size_t(n) * size_t(n) * size_t(n));
    double weight[6] = {};
    for (int octant = 0; octant < 8; ++octant) for (int main = 0; main < 3; ++main) for (int k = 0; k < 4; ++k) {
        const Direction d = direction(cycle, k, 4, octant, main);
        const float c = 1 / std::sqrt(1 + d.a * d.a + d.b * d.b);
        float mu[3];
        mu[main] = c; mu[(main + 1) % 3] = d.a * c; mu[(main + 2) % 3] = d.b * c;
        const F4 inv = splat(1 / (mu[0] + mu[1] + mu[2])), m[3] = {splat(mu[0]), splat(mu[1]), splat(mu[2])};
        const bool neg[3] = {(octant & 1) != 0, (octant & 2) != 0, (octant & 4) != 0};
        for (int kz = 0; kz < n; ++kz) for (int ky = 0; ky < n; ++ky) for (int kx = 0; kx < n; ++kx) {
            const int q[3] = {neg[0] ? n - 1 - kx : kx, neg[1] ? n - 1 - ky : ky, neg[2] ? n - 1 - kz : kz};
            const int cell = q[0] + n * (q[1] + n * q[2]);
            if (r.f.open[size_t(cell)] & 8) { L[size_t(cell)] = zero(); continue; }
            F4 in = zero();
            for (int a = 0; a < 3; ++a) {
                const int before = neg[a] ? cell + step[a] : cell - step[a];
                if (neg[a] ? q[a] == n - 1 : q[a] == 0) continue;
                const int32_t w = r.wallAt[a][size_t(neg[a] ? cell : before)];
                F4 v = L[size_t(before)];
                if (w) { const Wall& wall = r.t.walls[size_t(w - 1)]; const int s = neg[a] ? wall.a : wall.b; v = s >= 0 ? r.shine[size_t(s)] : zero(); }
                in += v * m[a];
            }
            L[size_t(cell)] = in * inv;
        }
        for (int a = 0; a < 3; ++a) weight[2 * a + (neg[a] ? 0 : 1)] += double(d.weight * mu[a]);
        for (size_t p = 0; p < r.f.cells.size(); ++p) for (int a = 0; a < 3; ++a) sum[p * 6 + size_t(2 * a + (neg[a] ? 0 : 1))] += L[size_t(r.f.cells[p])] * splat(d.weight * mu[a]);
    }
    for (size_t p = 0; p < r.f.cells.size(); ++p) for (size_t s = 0; s < 6; ++s) sum[p * 6 + s] *= splat(float(3.14159265358979 / weight[s]));
}

// ---- radiance cascades. Directions: squares of an octahedral map, side 4 * 2^level.
static Vec3 octahedral(int x, int y, int side) {
    float u = (float(x) + 0.5f) / float(side) * 2 - 1, v = (float(y) + 0.5f) / float(side) * 2 - 1;
    const float z = 1 - std::fabs(u) - std::fabs(v);
    if (z < 0) { const float o = u; u = (1 - std::fabs(v)) * (o < 0 ? -1.0f : 1.0f); v = (1 - std::fabs(o)) * (v < 0 ? -1.0f : 1.0f); }
    return normalize(Vec3{u, v, z});
}
// From a point (in cells) along d for `len` cells: true if a surface was met, its radiance in `out`.
static bool march(const Room& r, Vec3 o, Vec3 d, float from, float to, F4& out) {
    const Vec3 p = o + d * from;
    int c[3];
    float next[3], step[3];
    for (int a = 0; a < 3; ++a) {
        const float x = get(p, a), v = get(d, a);
        c[a] = int(std::floor(x));
        if (c[a] < 0 || c[a] >= r.n) { out = zero(); return true; }
        step[a] = std::fabs(v) > 1e-9f ? 1 / std::fabs(v) : 1e30f;
        next[a] = std::fabs(v) > 1e-9f ? (v > 0 ? float(c[a] + 1) - x : x - float(c[a])) * step[a] : 1e30f;
    }
    if (r.f.open[size_t(r.f.cellOf(c[0], c[1], c[2]))] & 8) {  // begins within a wall: what the way to there met
        if (!(from > 0) || !march(r, o, d, 0, from, out)) out = zero();
        return true;
    }
    while (true) {
        const int a = next[0] <= next[1] && next[0] <= next[2] ? 0 : (next[1] <= next[2] ? 1 : 2);
        if (next[a] > to - from) return false;
        const bool neg = get(d, a) < 0;
        if (neg ? c[a] == 0 : c[a] == r.n - 1) { out = zero(); return true; }
        int q[3] = {c[0], c[1], c[2]};
        if (neg) --q[a];
        const int32_t w = r.wallAt[a][size_t(r.f.cellOf(q[0], q[1], q[2]))];
        if (w) { const Wall& wall = r.t.walls[size_t(w - 1)]; const int s = neg ? wall.b : wall.a; out = s >= 0 ? r.shine[size_t(s)] : zero(); return true; }
        c[a] += neg ? -1 : 1;
        next[a] += step[a];
    }
}
static void cascades(Room& r, uint64_t, std::vector<F4>& sum) {
    constexpr int kLevels = 4;
    static std::vector<F4> radiance[kLevels + 1];
    const int n = r.n;
    for (int l = kLevels - 1; l >= 0; --l) {
        const int gap = 1 << l, m = n / gap, side = 4 << l, up = m / 2, upSide = side * 2;
        const float from = l ? std::pow(4.0f, float(l - 1)) * 1.5f : 0, to = l == kLevels - 1 ? 1e9f : std::pow(4.0f, float(l)) * 1.5f;
        std::vector<F4>& out = radiance[l];
        out.assign(size_t(m) * size_t(m) * size_t(m) * size_t(side * side), zero());
        for (int z = 0; z < m; ++z) for (int y = 0; y < m; ++y) for (int x = 0; x < m; ++x) {
            const Vec3 o{(float(x) + 0.5f) * float(gap), (float(y) + 0.5f) * float(gap), (float(z) + 0.5f) * float(gap)};
            if (l == 0 && r.f.probe[size_t(r.f.cellOf(x, y, z))] < 0) continue;
            F4* mine = &out[size_t(x + m * (y + m * z)) * size_t(side * side)];
            for (int v = 0; v < side; ++v) for (int u = 0; u < side; ++u) {
                F4 found;
                if (march(r, o, octahedral(u, v, side), from, to, found)) { mine[v * side + u] = found; continue; }
                if (l == kLevels - 1) continue;
                F4 far = zero();
                float all = 1e-9f;
                for (int k = 0; k < 8; ++k) {  // eight probes of the next level, four directions each
                    int q[3];
                    float w = 1;
                    const int own[3] = {x, y, z};
                    for (int a = 0; a < 3; ++a) { q[a] = (own[a] >> 1) + ((k >> a) & 1 ? (own[a] & 1 ? 1 : -1) : 0); w *= (k >> a) & 1 ? 0.25f : 0.75f; if (q[a] < 0 || q[a] >= up) w = 0; }
                    if (w == 0 || (r.f.open[size_t(r.f.cellOf(q[0] * 2 * gap + gap, q[1] * 2 * gap + gap, q[2] * 2 * gap + gap))] & 8)) continue;  // not from probes within walls
                    const F4* theirs = &radiance[l + 1][size_t(q[0] + up * (q[1] + up * q[2])) * size_t(upSide * upSide)];
                    far += (theirs[2 * v * upSide + 2 * u] + theirs[2 * v * upSide + 2 * u + 1] + theirs[(2 * v + 1) * upSide + 2 * u] + theirs[(2 * v + 1) * upSide + 2 * u + 1]) * splat(0.25f * w);
                    all += w;
                }
                mine[v * side + u] = far * splat(1 / all);
            }
        }
    }
    float weight[6] = {};
    Vec3 dirs[16];
    float solid[16];
    for (int i = 0; i < 16; ++i) {
        dirs[i] = octahedral(i & 3, i >> 2, 4);
        // solid angle of the square: by a fine subdivision
        solid[i] = 0;
        for (int k = 0; k < 256; ++k) {
            const Vec3 e = octahedral((i & 3) * 16 + (k & 15), (i >> 2) * 16 + (k >> 4), 64);
            const float l1 = std::fabs(e.x) + std::fabs(e.y) + std::fabs(e.z);
            solid[i] += l1 * l1 * l1 * (4.0f / 4096);
        }
        for (int a = 0; a < 3; ++a) { const float c = get(dirs[i], a); weight[2 * a + (c > 0 ? 0 : 1)] += std::fabs(c) * solid[i]; }
    }
    for (size_t p = 0; p < r.f.cells.size(); ++p) {
        const F4* mine = &radiance[0][size_t(r.f.cells[p]) * 16];
        for (int i = 0; i < 16; ++i) for (int a = 0; a < 3; ++a) { const float c = get(dirs[i], a); const int s = 2 * a + (c > 0 ? 0 : 1); sum[p * 6 + size_t(s)] += mine[i] * splat(std::fabs(c) * solid[i] * kPiF / weight[s]); }
    }
}

int main() {
    for (Scene s : {makeRoom(), makeCorridor()}) {
        World w; Flux f;
        f.params.levels = 1; f.params.cells = 64; f.params.cellSize = s.name == "corridor" ? 0.27f : 0.2f;
        s.fill(w, f);
        f.params.settleCycles = 1000;
        const DVec3 eye = s.name == "corridor" ? DVec3{2, 1.25, -4} : DVec3{0, 1.5, 0};
        f.settle(w, eye, 1);
        const Tracer t(s);
        const std::vector<Pixel> px = look(t, 48, 30);
        std::vector<Radiant> ref(px.size());
        const double t0 = now();
        for (size_t i = 0; i < px.size(); ++i) if (px[i].hit) ref[i] = t.indirect(px[i].p, px[i].n, 600, 24, i + 1);
        std::printf("%s: %zu points, reference %.0f ms, %zu surfels, %zu probes\n", s.name.c_str(), px.size(), now() - t0, f.data().levels[0]->light.surfels.size(), f.data().levels[0]->light.field.cells.size());

        const int count = 16;
        auto judge = [&](const char* name, double ms, const Field& field) {
            double err = 0, sum = 0, bias = 0;
            for (size_t i = 0; i < px.size(); ++i) {
                if (!px[i].hit) continue;
                const DVec3 q = moved(DVec3(px[i].p), px[i].n * (0.5f * field.h)), o = fieldCorner(field);
                F4 six[6];
                const Vec3 at = between(o, q) * (1 / field.h);
                const int32_t home = f.data().homeCell(field, q);
                const float e = home >= 0 && gather(field, at, home, 0, six) ? lane(evaluate(six, px[i].n), 1) : 0.0f;
                const double d = double(e - ref[i].g);
                err += d * d; bias += d; sum += double(ref[i].g);
            }
            const double c = double(px.size());
            std::printf("   %-34s rms error %5.1f %%, bias %+5.1f %%, %7.2f ms per cycle\n", name, 100 * std::sqrt(err / c) / (sum / c), 100 * bias / sum, ms);
        };
        // ---- the candidates run on the surfaces and with the light of the finished level
        auto run = [&](const char* name, const Carrier& carry, bool rotate, int cycles) {
            Room r(f);
            Field out = r.f;
            std::vector<F4> e(out.e.size(), zero()), sum(e.size());
            double ms = 0;
            for (int c = 0; c < cycles; ++c) {
                r.light(e);
                std::fill(sum.begin(), sum.end(), zero());
                const double t1 = now();
                carry(r, rotate ? uint64_t(c) : 0, sum);
                ms += now() - t1;
                const F4 k = splat(c < 4 ? 1.0f : 2.0f / float(c - 1));
                for (size_t i = 0; i < e.size(); ++i) e[i] += (sum[i] - e[i]) * k;
            }
            out.e = e;
            judge(name, ms / cycles, out);
        };
        const double t1 = now();
        f.settle(w, eye, count);
        judge("lattice (Flux, all of a cycle)", (now() - t1) / (count + 1), f.data().levels[0]->light.field);
        run("upwind, 96 directions, turning", upwind, true, count);
        run("upwind, 96 directions, fixed", upwind, false, count);
        run("cascades, 16..1024 directions", cascades, false, 8);

        // ---- direct light: is the lamp seen? tables with exact edges against a walk through the voxels
        const Room r(f);
        const std::vector<Pixel> fine = look(t, 160, 100);
        int wrong[2] = {}, all = 0;
        double ms[2] = {};
        for (const Pixel& p : fine) {
            if (!p.hit) continue;
            const Radiant want = t.direct(p.p, p.n);
            ++all;
            double q0 = now();
            const Radiant a = f.direct(p.p, p.n);
            ms[0] += now() - q0;
            wrong[0] += std::fabs(a.g - want.g) > 0.25f * (a.g + want.g) + 1e-4f;
            q0 = now();
            const Field& g = r.f;
            const DVec3 o = fieldCorner(g);
            const Vec3 at = between(o, moved(DVec3(p.p), p.n * (0.5f * g.h))) * (1 / g.h);
            bool same = true;
            for (const LampDef& l : s.lamps) {  // compared per lamp: seen or not
                const Vec3 d = between(o, l.position) * (1 / g.h) - at;
                F4 v;
                const bool seen = !march(r, at, normalize(d), 0, length(d), v);
                Vec3 u = toVec3(l.position) - p.p;
                const float far = length(u);
                u = u * (1 / far);
                if (dot(u, p.n) > 0) same = same && seen == (total(t.visible(p.p + p.n * 1e-3f, u, far)) > 0);
            }
            ms[1] += now() - q0;
            wrong[1] += !same;
        }
        std::printf("   direct light, %% of pixels wrong: tables with exact edges %.2f, voxels alone %.2f\n", 100.0 * wrong[0] / all, 100.0 * wrong[1] / all);
    }
    return 0;
}
