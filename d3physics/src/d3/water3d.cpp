// D3 Physics 3D: the height-field water. See water3d_impl.h for the layout and the passes.
//
// Dispersion. Airy waves obey omega^2 = g k tanh(k h); shallow water gives g h k^2. The difference is
// a factor F(kh) = tanh(kh)/(kh) on the pressure. Here F is a sum of blurs of growing width, levels of a pyramid:
// D: [1 3 3 1]/8 down to half the size, U: its transpose. Every term is symmetric and no weight is negative, so
// waves neither grow nor decay by themselves. What is really taken off, and how it is balanced where the depth
// changes and at shores, stands at balance(). The weights depend only on (depth / cell); kWeights was fitted off line by non-negative least squares to F, including the error
// of the finite differences. Tried and rejected: one implicit Helmholtz step (Boussinesq): right only
// up to k h ~ 2 and round rings turn square with a split solver; one large convolution: 13 x 13 taps.
#include "water3d_impl.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstring>

#include "d3/core/detmath.h"
#include "d3/core/hash.h"
#include "d3/physics/d3/world.h"
#include "simd_more.h"

namespace d3::phys::dim3 {

using namespace d3::simd;

namespace {

using Clock = std::chrono::steady_clock;
float msSince(Clock::time_point t) { return std::chrono::duration<float, std::milli>(Clock::now() - t).count(); }

constexpr float kW0 = 0.80f;   // weight of the unblurred surface: kW0 / (depth / cell)
// Rows: depth / cell = 2^e (1 + q/4), from 0.5 to 128. Columns: levels 1..8.
constexpr float kWeights[33][kLevels] = {
    {0, 0, 0, 0, 0, 0, 0, 0},
    {0, 0, 0, 0, 0, 0, 0, 0},
    {0, 0, 0, 0, 0, 0, 0, 0},
    {0.0337f, 0.0520f, 0, 0, 0, 0, 0, 0},
    {0.2000f, 0, 0, 0, 0, 0, 0, 0},
    {0.3600f, 0, 0, 0, 0, 0, 0, 0},
    {0.4667f, 0, 0, 0, 0, 0, 0, 0},
    {0.5429f, 0, 0, 0, 0, 0, 0, 0},
    {0.5974f, 0, 0, 0.0025f, 0, 0, 0, 0.0001f},
    {0.5855f, 0.0755f, 0.0190f, 0, 0, 0, 0, 0},
    {0.5288f, 0.1830f, 0.0215f, 0, 0, 0, 0, 0},
    {0.4650f, 0.2761f, 0.0303f, 0, 0, 0, 0, 0},
    {0.4063f, 0.3457f, 0.0479f, 0, 0, 0, 0, 0},
    {0.3167f, 0.4130f, 0.1060f, 0.0028f, 0, 0, 0, 0.0014f},
    {0.2592f, 0.4087f, 0.1871f, 0.0095f, 0, 0, 0, 0.0022f},
    {0.2223f, 0.3676f, 0.2743f, 0.0181f, 0, 0, 0, 0.0035f},
    {0.1969f, 0.3160f, 0.3508f, 0.0305f, 0, 0, 0, 0.0058f},
    {0.1634f, 0.2230f, 0.4506f, 0.0691f, 0, 0, 0, 0.0138f},
    {0.1401f, 0.1621f, 0.4778f, 0.1287f, 0.0001f, 0, 0, 0.0244f},
    {0.1216f, 0.1296f, 0.4505f, 0.2055f, 0.0015f, 0, 0, 0.0340f},
    {0.1066f, 0.1123f, 0.4015f, 0.2797f, 0.0049f, 0, 0, 0.0449f},
    {0.0841f, 0.0985f, 0.2921f, 0.3961f, 0.0198f, 0, 0, 0.0693f},
    {0.0687f, 0.0922f, 0.2077f, 0.4479f, 0.0618f, 0, 0, 0.0883f},
    {0.0581f, 0.0853f, 0.1561f, 0.4438f, 0.1262f, 0, 0, 0.1019f},
    {0.0504f, 0.0775f, 0.1268f, 0.4125f, 0.1879f, 0, 0, 0.1199f},
    {0.0402f, 0.0623f, 0.1020f, 0.3231f, 0.2872f, 0, 0.0426f, 0.1225f},
    {0.0337f, 0.0502f, 0.0934f, 0.2425f, 0.3417f, 0.0190f, 0.0800f, 0.1229f},
    {0.0291f, 0.0414f, 0.0872f, 0.1848f, 0.3562f, 0.0750f, 0.0887f, 0.1232f},
    {0.0256f, 0.0353f, 0.0807f, 0.1480f, 0.3440f, 0.1315f, 0.0990f, 0.1234f},
    {0.0205f, 0.0277f, 0.0670f, 0.1114f, 0.2846f, 0.2328f, 0.1222f, 0.1238f},
    {0.0171f, 0.0232f, 0.0552f, 0.0957f, 0.2215f, 0.3083f, 0.1467f, 0.1240f},
    {0.0146f, 0.0201f, 0.0464f, 0.0861f, 0.1714f, 0.3585f, 0.1717f, 0.1241f},
    {0.0128f, 0.0177f, 0.0398f, 0.0788f, 0.1343f, 0.3887f, 0.1975f, 0.1242f},
};

// Weight of level l (1-based) of `levels` for a depth of x cells. Levels that do not exist hand theirs to the last.
void weightsAt(float x, int levels, float* out) {
    for (int l = 0; l < levels; ++l) out[l] = 0;
    if (!(x > kW0) || levels == 0) return;
    if (x > 127.99f) x = 127.99f;
    int e;
    const float m = std::frexp(x, &e) * 2.0f;  // x = m 2^(e-1), m in [1, 2)
    const float s = (m - 1.0f) * 4.0f + float(e * 4);
    const int row = std::min(31, std::max(0, int(s)));
    const float t = s - float(row);
    float sum = 0;
    for (int l = 0; l < kLevels; ++l) {
        const float v = kWeights[row][l] + (kWeights[row + 1][l] - kWeights[row][l]) * t;
        out[std::min(l, levels - 1)] += v;
        sum += v;
    }
    const float want = 1.0f - kW0 / x;  // so that the longest waves pass unchanged
    if (sum > 0) for (int l = 0; l < levels; ++l) out[l] *= want / sum;
}

int up16(int n) { return std::max(1, (std::min(n, 8192) + 15) / 16) * 16; }

struct Rows { float *z, *h; const float* b; float* e; bool loaded = false; };  // surface, depth, ground, surface less the correction; index like a grid row

}  // namespace

// ---------------------------------------------------------------- setup

void WaterSurface::Data::init(const WaterDesc& d) {
    desc = d;
    if (!(desc.cell > 1e-4f) || !std::isfinite(desc.cell)) desc.cell = 0.5f;
    if (!std::isfinite(desc.seaLevel)) desc.seaLevel = 0;
    desc.maxDrops = std::max(0, std::min(desc.maxDrops, 1000000));
    dx = desc.cell;
    nx = up16(desc.nx); nz = up16(desc.nz);
    desc.nx = nx; desc.nz = nz;
    tx = nx / kTile; tz = nz / kTile;
    stride = nx + 8;
    middle = desc.origin;
    const size_t n = size_t(stride) * size_t(nz + 2);
    b.assign(n, kWall);
    h.assign(n, 0);
    for (int j = 0; j < nz; ++j) std::fill_n(b.begin() + std::ptrdiff_t(at(0, j)), nx, 0);
    for (auto* v : {&u, &w, &rest, &rest1, &ground, &headShare, &disp, &load, &part}) v->assign(n, 0.0f);
    ground.resize(n + 4);  // read in place: the last batch of the last row looks one cell further
    limit.assign(n, 1.0f);
    levels = 0;
    for (int lx = nx, lz = nz; levels < kLevels && (lx > 4 || lz > 4);) {
        lx = (lx + 1) / 2; lz = (lz + 1) / 2;
        Level& l = level[levels++];
        l.nx = lx; l.nz = lz; l.stride = (lx + 11) / 4 * 4;
        for (auto* v : {&l.c, &l.acc, &l.depth, &l.weight}) v->assign(size_t(l.stride) * size_t(lz + 2), 0.0f);
    }
    const size_t t = size_t(tx) * size_t(tz);
    active.assign(t, 1); process.assign(t, 0); quiet.assign(t, 0);
    speed.assign(t, 0.0f); flow.assign(t, 0.0f);
    rowLoaded.assign(size_t(tz) + 2, 0);
    edgeU.assign(size_t(stride) * size_t(tz + 2) * 2, 0.0f);
    edgeW = edgeU;
    edgeH.assign(edgeU.size(), 0);
    makeRoom();
}
// A copied vector has no spare room: copies need this, too.
void WaterSurface::Data::makeRoom() {
    runs.reserve(active.size());
    airRuns.reserve(airy.size());
    limitRuns.reserve(active.size());
    // Touched as well: a page that is used for the first time costs far more than one that was, and it would be in the very
    // step in which most falls into the water.
    const auto warm = [](auto& v, size_t n) { if (v.capacity() >= n) return; const auto kept = v; v.resize(n); v = kept; };
    const size_t most = size_t(desc.maxDrops);
    warm(drops, most);
    warm(settling, most); warm(settled, most);
    warm(work.key, most); warm(work.key2, most); warm(work.order, most); warm(work.order2, most); warm(work.out, most); warm(work.dv, most);
    for (auto* v : {&work.x, &work.y, &work.z, &work.r, &work.m, &work.vx, &work.vy, &work.vz}) warm(*v, most + 4);
    warm(work.cellKey, most + 1); warm(work.cellStart, most + 1);
    warm(hulls, 4096); warm(columns, 8192); warm(visits, 128); warm(wetted, 128); warm(asked, 128);
    if (hullAt.empty()) hullAt.assign(h.size(), -1);
    splashes.reserve(kSplashes);
    // Lists that grow with the cells under floating things. Room for a few cars or boats at the start: else they grow late, when a
    // wave or a swashing hollow first pushes a body further down, and sooner where a library enlarges by half (MSVC).
    touched.reserve(4096);
    carried.reserve(4096);
    humpCells.reserve(8192);
    heads.reserve(8192);
}

void WaterSurface::Data::wakeTile(int i, int j) {
    const size_t t = size_t(j / kTile) * size_t(tx) + size_t(i / kTile);
    active[t] = 1;
    quiet[t] = 0;
}
void WaterSurface::Data::wakeAll() {
    std::fill(active.begin(), active.end(), uint8_t(1));
    std::fill(quiet.begin(), quiet.end(), uint16_t(0));
}

int64_t WaterSurface::Data::give(int i, int j, int64_t units) {
    if (units == 0) return 0;
    const size_t c = at(i, j);
    const int64_t room = int64_t(kWall) - 1048576 - int64_t(b[c]) - int64_t(h[c]);
    const int64_t v = std::max(-int64_t(h[c]), std::min(units, std::max<int64_t>(room, 0)));
    h[c] = int32_t(h[c] + v);
    wakeTile(i, j);
    return v;
}

// The same over 3 x 3 cells: a big drop in one cell would stand there as a column.
int64_t WaterSurface::Data::giveSpread(int i, int j, int64_t units) {
    int64_t given = 0;
    for (int q = 1; q <= 9; ++q) {
        const int x = i + q % 3 - 1, z = j + q / 3 % 3 - 1;
        // the last one is not special: every cell gets what is missing to its share of the whole
        const int64_t due = units * q / 9 - given;
        if (x < 0 || z < 0 || x >= nx || z >= nz || h[at(x, z)] <= 0) continue;
        given += give(x, z, due);
    }
    return given + (given < units ? give(i, j, units - given) : 0);
}

// Whether a tile has water, or could get some in the next step.
bool WaterSurface::Data::waterNear(int x, int z) const {
    const int i0 = std::max(0, x * kTile - 2), i1 = std::min(nx, (x + 1) * kTile + 2), j0 = std::max(0, z * kTile - 2), j1 = std::min(nz, (z + 1) * kTile + 2);
    for (int j = j0; j < j1; ++j) {
        const int32_t* r = h.data() + at(0, j);
        int32_t any = 0;
        for (int i = i0; i < i1; ++i) any |= r[i];
        if (any != 0) return true;
    }
    return false;
}

// Tiles to work on: the awake ones and their neighbours, as far as there is water.
void WaterSurface::Data::findRuns() {
    runs.clear();
    stats.tiles = tx * tz;
    stats.awakeTiles = 0;
    for (int z = 0; z < tz; ++z) {
        int from = -1;
        for (int x = 0; x < tx; ++x) {
            bool on = false;
            for (int q = std::max(0, z - 1); q <= std::min(tz - 1, z + 1) && !on; ++q)
                for (int p = std::max(0, x - 1); p <= std::min(tx - 1, x + 1); ++p) on = on || active[size_t(q * tx + p)];
            const size_t t = size_t(z * tx + x);
            on = on && waterNear(x, z);
            if (process[t] && !on) {  // falls asleep: no motion left behind
                for (int j = z * kTile; j < (z + 1) * kTile; ++j) {
                    std::fill_n(u.begin() + std::ptrdiff_t(at(x * kTile, j)), kTile, 0.0f);
                    std::fill_n(w.begin() + std::ptrdiff_t(at(x * kTile, j)), kTile, 0.0f);
                }
                speed[t] = flow[t] = 0;
            }
            process[t] = on;
            stats.awakeTiles += on;
            if (on && from < 0) from = x;
            if (from >= 0 && (!on || x == tx - 1)) { runs.push_back({z, from, on ? x + 1 : x}); from = -1; }
        }
    }
}

// ---------------------------------------------------------------- the pyramid

namespace {
// Rows j of the fine grid as floats: surface (with loads), depth, ground.
D3_INLINE void derive(const int32_t* h, const int32_t* b, const float* load, const float* ground, int from, int to, Rows& r) {
    r.b = ground;
    const F4 m = splat(kMetre);
    for (int i = from; i < to; i += 4) {
        const I4 bi = iloadu(b + i), hi = iloadu(h + i);
        F4 z = tofloat(bi + hi) * m;
        if (load) z = z + loadu(load + i);
        storeu(r.z + i, z);
        storeu(r.h + i, tofloat(hi) * m);
    }
}
// The share of the pressure head the filter works on: 1 - w0, faded out in shallow water.
D3_INLINE F4 share(F4 rest, F4 ground, F4 idx) {
    const F4 x = (rest - ground) * idx, one = splat(1.0f);
    return clamp((x - splat(0.3f)) * splat(2.0f), zero(), one) * (one - splat(kW0) / max(x, splat(kW0)));
}
// One level down: [1 3 4 4 3 1]/16 both ways; up again is the transpose, so the whole filter is symmetric. The
// kernel matters: it has to be zero for waves two coarse cells long, or they alias onto the wave that runs
// back and an even sea reflects them ([1 3 3 1] does that), and small around, or long waves carry ripples of
// a few cells ([1 1 1 1] does that). Error of the eigenmodes with this one: below 0.5% foreign energy.
D3_INLINE void sumRows(const float* const* e, float* v, int from, int to) {
    const F4 three = splat(3.0f), four = splat(4.0f);
    for (int i = from; i < to; i += 4)
        storeu(v + i, ((loadu(e[0] + i) + loadu(e[5] + i)) + (loadu(e[1] + i) + loadu(e[4] + i)) * three) + (loadu(e[2] + i) + loadu(e[3] + i)) * four);
}
D3_INLINE void downRow(const float* v, float* out, int from, int to) {
    const F4 three = splat(3.0f), four = splat(4.0f), k = splat(1.0f / 256.0f);
    auto at = [&](int f) { return ((loadu(v + f - 2) + loadu(v + f + 3)) + (loadu(v + f - 1) + loadu(v + f + 2)) * three) + (loadu(v + f) + loadu(v + f + 1)) * four; };
    for (int i = from; i < to; i += 4) storeu(out + i, evens(at(2 * i), at(2 * i + 4)) * k);
}
// The coarse rows around fine row j, summed: 3 4 1 or 1 4 3 (of 64, with the 8 of the other direction).
D3_INLINE void upRows(const WaterSurface::Data::Level& g, int j, float* q0, int from, int to) {
    const float *mid = g.acc.data() + g.at(0, j / 2), *near = (j & 1) ? mid + g.stride : mid - g.stride, *far = (j & 1) ? mid - g.stride : mid + g.stride;
    const F4 a = splat(4.0f / 64.0f), b = splat(3.0f / 64.0f), c = splat(1.0f / 64.0f);
    for (int q = from; q < to; q += 4) storeu(q0 + q, loadu(mid + q) * a + (loadu(near + q) * b + loadu(far + q) * c));
}
D3_INLINE void upCells(const float* q0, int q, F4& lo, F4& hi) {
    const F4 m = loadu(q0 + q) * splat(4.0f), l = loadu(q0 + q - 1), r = loadu(q0 + q + 1), three = splat(3.0f);
    lo = m + (l * three + r);
    hi = m + (r * three + l);
}
int mirrored(int j, int n) { if (j < 0) j = -1 - j; if (j >= n) j = 2 * n - 1 - j; return std::max(0, std::min(n - 1, j)); }
void mirrorEdges(std::vector<float>& v, int nx, int nz, int stride) {
    for (int j = 0; j < nz; ++j) {
        float* r = v.data() + size_t(j + 1) * size_t(stride) + 4;
        for (int k = 1; k <= 4; ++k) r[-k] = r[mirrored(-k, nx)];
        for (int k = nx; k < stride - 4; ++k) r[k] = r[mirrored(k, nx)];
    }
    std::memcpy(v.data(), v.data() + stride, size_t(stride) * sizeof(float));
    std::memcpy(v.data() + size_t(nz + 1) * size_t(stride), v.data() + size_t(nz) * size_t(stride), size_t(stride) * sizeof(float));
}
}  // namespace

// Ground in metres and the share of every cell, after something other than the flow changed ground or mean level.
void WaterSurface::Data::refresh() {
    const F4 m = splat(kMetre), idx = splat(1.0f / dx);
    for (size_t c = 0; c < b.size(); c += 4) {
        const F4 y = tofloat(iloadu(&b[c])) * m;
        storeu(&ground[c], y);
        storeu(&headShare[c], share(loadu(&rest[c]), y, idx));
    }
    stale = false;
}

// Depths and weights of the pyramid follow the slow mean surface; a slice of the rows per call.
void WaterSurface::Data::coarseWeights(int slice, int slices) {
    const float idx = 1.0f / dx;
    for (int l = 0; l < levels; ++l) {
        Level& to = level[l];
        const int fnx = l ? level[l - 1].nx : nx, fnz = l ? level[l - 1].nz : nz;
        for (int j = slice; j < to.nz; j += slices)
            for (int i = 0; i < to.nx; ++i) {
                float s = 0;
                for (int q = 0; q < 2; ++q)
                    for (int p = 0; p < 2; ++p) {
                        const int fi = std::min(2 * i + p, fnx - 1), fj = std::min(2 * j + q, fnz - 1);
                        if (l) s += level[l - 1].depth[level[l - 1].at(fi, fj)];
                        else { const size_t c = at(fi, fj); s += std::max(0.0f, rest[c] - float(b[c]) * kMetre); }
                    }
                const size_t c = to.at(i, j);
                to.depth[c] = 0.25f * s;
                float ws[kLevels];
                weightsAt(to.depth[c] * idx, levels, ws);
                to.weight[c] = ws[l];
            }
    }
}

void WaterSurface::Data::downPass(const Run& r, float* s, bool ones) {
    const int x0 = r.x0 * kTile, x1 = r.x1 * kTile;
    const size_t w4 = size_t(stride);
    float* e[6];
    for (int k = 0; k < 6; ++k) e[k] = s + size_t(k) * w4 + 4;
    float* v0 = s + 6 * w4 + 4;
    const F4 m = splat(kMetre);
    auto make = [&](int j, float* out) {
        j = mirrored(j, nz);
        const size_t c = at(0, j);
        const int32_t *br = b.data() + c, *hr = h.data() + c;
        const float *rs = rest.data() + c, *ps = part.data() + c, *ld = rowLoaded[size_t(j / kTile)] ? load.data() + c : nullptr;
        for (int i = x0 - 4; i < x1 + 4; i += 4) {
            const I4 bi = iloadu(br + i);
            F4 z = tofloat(bi + iloadu(hr + i)) * m;
            if (ld) z = z + loadu(ld + i);
            const F4 q = loadu(rs + i);
            const F4 a = loadu(ps + i);
            storeu(out + i, ones ? a : a * (z - q));
        }
        if (x0 == 0) { out[-1] = out[0]; out[-2] = out[1]; }
        if (x1 == nx) { out[nx] = out[nx - 1]; out[nx + 1] = out[nx - 2]; }
    };
    Level& l = level[0];
    int j = r.row * kTile / 2;
    for (int k = 0; k < 6; ++k) make(2 * j - 2 + k, e[k]);
    for (const int end = j + kTile / 2; j < end; ++j) {
        sumRows(e, v0, x0 - 4, x1 + 4);
        downRow(v0, l.c.data() + l.at(0, j), x0 / 2, x1 / 2);
        if (j + 1 < end) {
            float *a = e[0], *b2 = e[1];
            for (int k = 0; k < 4; ++k) e[k] = e[k + 2];
            e[4] = a; e[5] = b2;
            make(2 * j + 4, e[4]); make(2 * j + 5, e[5]);
        }
    }
}

void WaterSurface::Data::coarsePass() {
    float* row = scratch[0].data() + 4;
    for (int l = 1; l < levels; ++l) {
        Level &f = level[l - 1], &c = level[l];
        mirrorEdges(f.c, f.nx, f.nz, f.stride);
        for (int j = 0; j < c.nz; ++j) {
            const float* e[6];
            for (int k = 0; k < 6; ++k) e[k] = f.c.data() + f.at(0, mirrored(2 * j - 2 + k, f.nz));
            sumRows(e, row, -4, f.stride - 4);
            downRow(row, c.c.data() + c.at(0, j), 0, c.nx);
        }
    }
    for (int l = levels - 1; l >= 0; --l) {
        Level& c = level[l];
        const size_t n = c.c.size();
        for (size_t q = 0; q < n; q += 4) storeu(&c.acc[q], loadu(&c.c[q]) * loadu(&c.weight[q]));
        if (l + 1 < levels) {
            const Level& g = level[l + 1];
            for (int j = 0; j < c.nz; ++j) {
                upRows(g, j, row, -4, g.stride - 4);
                float* out = c.acc.data() + c.at(0, j);
                for (int i = 0; i < c.nx; i += 8) {
                    F4 lo, hi;
                    upCells(row, i / 2, lo, hi);
                    storeu(out + i, loadu(out + i) + ziplo(lo, hi));
                    if (i + 4 < c.stride - 4) storeu(out + i + 4, loadu(out + i + 4) + ziphi(lo, hi));
                }
            }
        }
        mirrorEdges(c.acc, c.nx, c.nz, c.stride);
    }
}

// The correction is t E - r U W D (r E) with t = share(). r is scaled (Sinkhorn) until r U W D r = t:
//   - a level that rises everywhere by the same gets no correction, however small and steep the basin is;
//   - it stays symmetric and between 0 and t, so it can not feed waves;
//   - the shortest waves keep the weight w0 of their own depth, which bounds the time step.
void WaterSurface::Data::balance(int rounds) {
    const F4 nil = zero();
    if (levels == 0) return;
    if (scratch.empty()) scratch.resize(1);
    if (scratch[0].size() < size_t(stride) * 26) scratch[0].resize(size_t(stride) * 26);
    float* s = scratch[0].data();
    for (int round = 0; round < rounds; ++round) {
        for (int t = 0; t < tz; ++t) downPass(Run{t, 0, tx}, s, true);
        coarsePass();
        for (int j = 0; j < nz; ++j) {
            float* q0 = s + 4;
            upRows(level[0], j, q0, -4, level[0].stride - 4);
            auto put = [&](size_t c, F4 blur) {
                const F4 t = loadu(&headShare[c]), r = loadu(&part[c]);
                storeu(&part[c], maskz(t > nil, min(sqrt(r * t / max(blur, splat(1e-6f))), splat(4.0f))));
            };
            const size_t c = at(0, j);
            for (int i = 0; i < nx; i += 8) {
                F4 lo, hi;
                upCells(q0, i / 2, lo, hi);
                put(c + size_t(i), ziplo(lo, hi));
                put(c + size_t(i) + 4, ziphi(lo, hi));
            }
        }
    }
    std::fill(level[0].c.begin(), level[0].c.end(), 0.0f);  // sleeping tiles are not written again
}

// ---------------------------------------------------------------- velocities

namespace {
// Water that crosses a face: the depth upwind above the sill, times the speed.
D3_INLINE F4 fluxOf(F4 v, F4 ha, F4 hb, F4 za, F4 zb, F4 ba, F4 bb, F4 deepest) {
    const F4 bm = max(ba, bb);
    return v * max(zero(), min(select(v > zero(), min(ha, za - bm), min(hb, zb - bm)), deepest));
}
enum { kShallow, kDeep, kDeepLoaded };
constexpr float kWet = 0.01f;  // m: with more water than this over every sill the short formula does
struct FaceNumbers { F4 half, k, gk, cf, cf2, slow, dry, top, low, thin; };
// New velocity of a face; the same for both kinds. v: across the face, q: along it. qa .. qr: twice the flow
// (m^2/s) through the four sides of the box around the face; speedAlong: twice the speed; ea, eb: what presses
// (surface less the correction). What is advected is momentum: a fast film
// from a ledge hardly moves the deep water it falls into.
D3_INLINE F4 faceVelocity(const FaceNumbers& f, F4 v, F4 vBack, F4 vAhead, F4 vLeft, F4 vRight, F4 qa, F4 qb, F4 ql, F4 qr, F4 speedAlong,
                          F4 ha, F4 hb, F4 za, F4 zb, F4 ba, F4 bb, F4 ea, F4 eb) {
    const F4 nil = zero();
    // water that enters dry ground comes with the speed it had, not from rest
    v = select((hb <= f.dry) & (vBack > v), vBack, v);
    v = select((ha <= f.dry) & (vAhead < v), vAhead, v);
    const F4 bm = max(ba, bb);
    const F4 hh = max((ha + hb) * f.half, f.thin);
    // momentum is kept where the flow is slowed (bores), energy where it speeds up (fronts, weirs)
    qa = max(qa, nil);
    qb = max(-qb, nil);
    qa = select(v > vBack, min(qa, max((vBack + v) * hh, nil)), qa);
    qb = select(v < vAhead, min(qb, max(-(vAhead + v) * hh, nil)), qb);
    ql = max(ql, nil);
    qr = max(-qr, nil);
    const F4 all = f.k * (qa + qb + ql + qr);
    const F4 more = max(all - hh, nil);  // implicit where more flows through than fits
    const F4 brought = f.k * (qa * vBack + qb * vAhead + (ql * vLeft + qr * vRight));
    // the pressure of water that stands lower than the sill between the cells does not reach across
    const F4 pa = maskz(za > bm, max(ea - bm, nil)), pb = maskz(zb > bm, max(eb - bm, nil));
    const F4 av = abs(v), aq = abs(speedAlong) * f.half;
    const F4 rub = max(av, aq) * f.cf + min(av, aq) * f.cf2;  // friction * |velocity|, within 4%
    const F4 num = (hh + more - all) * v + brought - hh * f.gk * (pb - pa);
    const F4 now = num / (hh * f.slow + more + rub);
    return maskz(max(za, zb) - bm > f.dry, clamp(now, f.low, f.top));
}
// The same where both cells and the sill between them are well under water: nothing to ask about dry ground.
// push: what presses from ahead less what presses from behind.
D3_INLINE F4 wetVelocity(const FaceNumbers& f, F4 v, F4 vBack, F4 vAhead, F4 vLeft, F4 vRight, F4 qa, F4 qb, F4 ql, F4 qr, F4 speedAlong, F4 ha, F4 hb, F4 push) {
    const F4 nil = zero(), hh = (ha + hb) * f.half;
    qa = max(qa, nil);
    qb = max(-qb, nil);
    qa = select(v > vBack, min(qa, max((vBack + v) * hh, nil)), qa);
    qb = select(v < vAhead, min(qb, max(-(vAhead + v) * hh, nil)), qb);
    ql = max(ql, nil);
    qr = max(-qr, nil);
    const F4 all = f.k * (qa + qb + ql + qr), more = max(all - hh, nil);
    const F4 brought = f.k * (qa * vBack + qb * vAhead + (ql * vLeft + qr * vRight));
    const F4 av = abs(v), aq = abs(speedAlong) * f.half;
    const F4 rub = max(av, aq) * f.cf + min(av, aq) * f.cf2;
    return clamp(((hh + more - all) * v + brought - hh * f.gk * push) / (hh * f.slow + more + rub), f.low, f.top);
}
}  // namespace

void WaterSurface::Data::velocityPass(const Run& r, float* s, const WaterParams& p, float dt, bool dispersion, float deepest) {
    const int x0 = r.x0 * kTile, x1 = r.x1 * kTile, j0 = r.row * kTile, j1 = j0 + kTile;
    const size_t w4 = size_t(stride);
    auto buffer = [&](int k) { return s + size_t(k) * w4 + 4; };
    // rows j, j + 1 and (without the correction) j + 2
    Rows cur{buffer(0), buffer(1), buffer(2), buffer(3)}, next{buffer(4), buffer(5), buffer(6), buffer(7)}, far{buffer(8), buffer(9), buffer(10), buffer(11)};
    float *um = buffer(12), *uo = buffer(13), *wm = buffer(14), *wo = buffer(15), *q0 = buffer(16);
    float *qu = buffer(17), *quNext = buffer(18), *qwm = buffer(19), *qw = buffer(20), *qwNext = buffer(21);
    // per tile and row, 4 lanes: least height of the water over the sills between its cells, m
    float *deepU = buffer(22), *deepUNext = buffer(23), *deepW = buffer(24), *deepWNext = buffer(25);
    const Level& l1 = level[0];
    const F4 half = splat(0.5f), nil = zero(), deep = splat(deepest);

    auto make = [&](int j, Rows& o) {
        j = std::min(j, nz);
        const size_t c = at(0, j);
        o.loaded = j >= 0 && j < nz && rowLoaded[size_t(j / kTile)];
        derive(h.data() + c, b.data() + c, o.loaded ? load.data() + c : nullptr, ground.data() + c, x0 - 4, x1 + 4, o);
    };
    auto correct = [&](int j, Rows& o) {
        if (!dispersion || j < 0 || j >= nz) { std::memcpy(o.e + x0 - 4, o.z + x0 - 4, size_t(x1 - x0 + 8) * sizeof(float)); return; }
        const int q1 = x0 / 2, q2 = x1 / 2;
        upRows(l1, j, q0, q1 - 4, q2 + 4);
        const float *rs = rest.data() + at(0, j), *pr = part.data() + at(0, j), *sh = headShare.data() + at(0, j);
        auto put = [&](int i, F4 blur) {
            const F4 q = loadu(rs + i), z = loadu(o.z + i);
            storeu(o.e + i, z - (loadu(sh + i) * (z - q) - loadu(pr + i) * blur));
        };
        for (int i = x0; i < x1 + 8; i += 8) {
            const int q = i / 2;
            F4 lo, hi;
            upCells(q0, q, lo, hi);
            put(i, ziplo(lo, hi));
            if (i < x1) put(i + 4, ziphi(lo, hi));
        }
    };
    // flow through a row of faces between the cells of row o and those `step` to the right in row n
    auto flow4 = [&](const float* v, const Rows& o, const Rows& n, int step, float* out, float* low4) {
        auto one = [&](int i, F4& low) {
            const F4 bm = max(loadu(o.b + i), loadu(n.b + i + step)), q = loadu(v + i);
            const F4 a = min(loadu(o.h + i), loadu(o.z + i) - bm), c = min(loadu(n.h + i + step), loadu(n.z + i + step) - bm);
            storeu(out + i, q * max(nil, min(select(q > nil, a, c), deep)));
            low = min(low, min(a, c));
        };
        F4 none = nil;
        one(x0 - 4, none);
        for (int t = r.x0; t < r.x1; ++t) {
            F4 low = splat(1e30f);
            for (int i = t * kTile; i < (t + 1) * kTile; i += 4) one(i, low);
            storeu(low4 + 4 * t, low);
        }
        one(x1, none);
    };
    auto flowU = [&](const float* v, const Rows& o, float* out, float* low4) { flow4(v, o, o, 1, out, low4); };
    auto flowW = [&](const float* v, const Rows& o, const Rows& n, float* out, float* low4) { flow4(v, o, n, 0, out, low4); };
    const size_t bytes = size_t(x1 - x0 + 8) * sizeof(float);
    auto copy = [&](float* to, const float* from) { std::memcpy(to + x0 - 4, from + x0 - 4, bytes); };
    auto edge = [&](const std::vector<float>& e, int row, int side) { return e.data() + (size_t(row + 1) * 2 + size_t(side)) * w4 + 4; };

    const FaceNumbers fn{half, splat(0.5f * dt / dx), splat(p.gravity * dt / dx), splat(0.96f * p.bedFriction * dt), splat(0.4f * p.bedFriction * dt), splat(1.0f + dt * p.damping), splat(kDry), splat(0.5f * dx / dt), splat(-0.5f * dx / dt), splat(1e-5f)};
    copy(um, edge(edgeU, r.row - 1, 1));
    copy(wm, edge(edgeW, r.row - 1, 1));
    make(j0 - 1, next);
    make(j0, cur);
    flowW(wm, next, cur, qwm, deepW);
    correct(j0, cur);
    make(j0 + 1, next);
    flowU(u.data() + at(0, j0), cur, qu, deepU);
    flowW(w.data() + at(0, j0), cur, next, qw, deepW);
    float* tileSpeed = speed.data() + size_t(r.row) * size_t(tx);
    for (int t = r.x0; t < r.x1; ++t) tileSpeed[t] = 0;
    // sleeping tiles below: the last row of faces stays shut
    const uint8_t* below = r.row + 1 < tz ? process.data() + size_t(r.row + 1) * size_t(tx) : nullptr;
    for (int j = j0; j < j1; ++j) {
        float *ur = u.data() + at(0, j), *wr = w.data() + at(0, j);
        copy(uo, ur);
        copy(wo, wr);
        const float* up = j + 1 < j1 ? ur + stride : edge(edgeU, r.row + 1, 0);
        const float* wp = j + 1 < j1 ? wr + stride : edge(edgeW, r.row + 1, 0);
        correct(j + 1, next);
        make(j + 2, far);
        flowU(up, next, quNext, deepUNext);
        flowW(wp, next, far, qwNext, deepWNext);
        const auto tiles = [&](auto wet, int t0, int t1) {
            for (int t = t0; t < t1; ++t) {
                F4 best = nil;
                for (int i = t * kTile; i < (t + 1) * kTile; i += 4) {
                    const F4 uc = loadu(uo + i), ul = loadu(uo + i - 1), wc = loadu(wo + i), wa = loadu(wm + i), fu = loadu(qu + i), fw = loadu(qw + i);
                    const F4 hc = loadu(cur.h + i), hr = loadu(cur.h + i + 1), hd = loadu(next.h + i), ec = loadu(cur.e + i), er = loadu(cur.e + i + 1), ed = loadu(next.e + i);
                    auto faceU = [&](auto&& face, auto... more) {
                        return face(fn, uc, ul, loadu(uo + i + 1), loadu(um + i), loadu(up + i), loadu(qu + i - 1) + fu, fu + loadu(qu + i + 1),
                                    loadu(qwm + i) + loadu(qwm + i + 1), fw + loadu(qw + i + 1), wa + loadu(wo + i + 1), hc, hr, more...);
                    };
                    auto faceW = [&](auto&& face, auto... more) {
                        return face(fn, wc, wa, loadu(wp + i), loadu(wo + i - 1), loadu(wo + i + 1), loadu(qwm + i) + fw, fw + loadu(qwNext + i),
                                    loadu(qu + i - 1) + loadu(quNext + i - 1), fu + loadu(quNext + i), ul + loadu(up + i), hc, hd, more...);
                    };
                    F4 un, wn;
                    if constexpr (wet.value == kDeep) {
                        un = faceU([](auto... a) { return wetVelocity(a...); }, er - ec);
                        wn = faceW([](auto... a) { return wetVelocity(a...); }, ed - ec);
                    } else if constexpr (wet.value == kDeepLoaded) {   // rounded as faceVelocity does
                        const F4 bc = loadu(cur.b + i), bu = max(bc, loadu(cur.b + i + 1)), bw = max(bc, loadu(next.b + i));
                        un = faceU([](auto... a) { return wetVelocity(a...); }, max(er - bu, nil) - max(ec - bu, nil));
                        wn = faceW([](auto... a) { return wetVelocity(a...); }, max(ed - bw, nil) - max(ec - bw, nil));
                    } else {
                        const F4 z = loadu(cur.z + i), bc = loadu(cur.b + i);
                        un = faceU([](auto... a) { return faceVelocity(a...); }, z, loadu(cur.z + i + 1), bc, loadu(cur.b + i + 1), ec, er);
                        wn = faceW([](auto... a) { return faceVelocity(a...); }, z, loadu(next.z + i), bc, loadu(next.b + i), ec, ed);
                    }
                    storeu(ur + i, un);
                    storeu(wr + i, wn);
                    best = max(best, max(abs(un), abs(wn)));
                }
                tileSpeed[t] = maxf(tileSpeed[t], hmax(best));
            }
        };
        const bool loaded = cur.loaded || next.loaded;
        auto kindOf = [&](int t) { return any(min(loadu(deepU + 4 * t), loadu(deepW + 4 * t)) <= splat(kWet)) ? kShallow : loaded ? kDeepLoaded : kDeep; };
        for (int t = r.x0, end; t < r.x1; t = end) {
            const int kind = kindOf(t);
            for (end = t + 1; end < r.x1 && kindOf(end) == kind;) ++end;
            if (kind == kDeep) tiles(std::integral_constant<int, kDeep>{}, t, end);
            else if (kind == kDeepLoaded) tiles(std::integral_constant<int, kDeepLoaded>{}, t, end);
            else tiles(std::integral_constant<int, kShallow>{}, t, end);
        }
        if (x1 < nx) ur[x1 - 1] = 0;  // towards a sleeping tile
        if (j + 1 == j1)
            for (int t = r.x0; t < r.x1; ++t) if (!below || !below[t]) std::fill_n(wr + t * kTile, kTile, 0.0f);
        std::swap(um, uo);
        std::swap(wm, wo);
        std::swap(qu, quNext);
        std::swap(qwm, qw);
        std::swap(qw, qwNext);
        std::swap(deepU, deepUNext);
        std::swap(deepW, deepWNext);
        const Rows old = cur;
        cur = next; next = far; far = old;
    }
}

// ---------------------------------------------------------------- depths

// Where water runs so fast that a cell could give more than it has, all its outflows are cut alike.
void WaterSurface::Data::limitPass(const Run& r, float* s, float dt, float deepest) {
    const int x0 = r.x0 * kTile, x1 = r.x1 * kTile, j0 = r.row * kTile, j1 = j0 + kTile;
    const size_t w4 = size_t(stride);
    auto buffer = [&](int k) { return s + size_t(k) * w4 + 4; };
    Rows a{buffer(0), buffer(1), buffer(2), nullptr}, c{buffer(3), buffer(4), buffer(5), nullptr}, d{buffer(6), buffer(7), buffer(8), nullptr};
    auto make = [&](int j, Rows& o) { const size_t q = at(0, j); derive(h.data() + q, b.data() + q, j >= 0 && j < nz && rowLoaded[size_t(j / kTile)] ? load.data() + q : nullptr, ground.data() + q, x0 - 4, x1 + 4, o); };
    const F4 k = splat(dt / dx), deep = splat(deepest), nil = zero(), one = splat(1.0f), nearly = splat(0.9999f), tiny = splat(1e-12f);
    make(j0 - 1, a);
    make(j0, c);
    for (int j = j0; j < j1; ++j) {
        make(j + 1, d);
        const float *ur = u.data() + at(0, j), *wr = w.data() + at(0, j), *wa = wr - stride;
        float* out = limit.data() + at(0, j);
        for (int i = x0; i < x1; i += 4) {
            auto load3 = [&](const Rows& q, int o, F4& zz, F4& hh, F4& bb) { zz = loadu(q.z + i + o); hh = loadu(q.h + i + o); bb = loadu(q.b + i + o); };
            F4 zc, hc, bc, zl, hl, bl, zr, hr, br, zu, hu, bu, zd, hd, bd;
            load3(c, 0, zc, hc, bc); load3(c, -1, zl, hl, bl); load3(c, 1, zr, hr, br); load3(a, 0, zu, hu, bu); load3(d, 0, zd, hd, bd);
            const F4 fr = fluxOf(loadu(ur + i), hc, hr, zc, zr, bc, br, deep) * k, fl = fluxOf(loadu(ur + i - 1), hl, hc, zl, zc, bl, bc, deep) * k;
            const F4 fd = fluxOf(loadu(wr + i), hc, hd, zc, zd, bc, bd, deep) * k, fu = fluxOf(loadu(wa + i), hu, hc, zu, zc, bu, bc, deep) * k;
            const F4 gone = max(fr, nil) + max(-fl, nil) + (max(fd, nil) + max(-fu, nil));
            storeu(out + i, min(one, hc * nearly / max(gone, tiny)));
        }
        std::swap(a, c);
        std::swap(c, d);
    }
}

template <bool kLimits> void WaterSurface::Data::depthPass(const Run& r, float* s, float dt, float deepest) {
    const int x0 = r.x0 * kTile, x1 = r.x1 * kTile, j0 = r.row * kTile, j1 = j0 + kTile;
    const size_t w4 = size_t(stride);
    auto buffer = [&](int k) { return s + size_t(k) * w4 + 4; };
    Rows cur{buffer(0), buffer(1), buffer(2), nullptr}, next{buffer(3), buffer(4), buffer(5), nullptr};
    int32_t* fx = reinterpret_cast<int32_t*>(buffer(6));
    int32_t* fz = reinterpret_cast<int32_t*>(buffer(7));  // through the upper faces of the row
    auto edge = [&](int row, int side) { return edgeH.data() + (size_t(row + 1) * 2 + size_t(side)) * w4 + 4; };
    auto make = [&](int j, const int32_t* hr, Rows& o) {
        const size_t c = at(0, j);
        derive(hr, b.data() + c, j >= 0 && j < nz && rowLoaded[size_t(j / kTile)] ? load.data() + c : nullptr, ground.data() + c, x0 - 4, x1 + 4, o);
    };
    const F4 k = splat(dt / dx * kUnits), deep = splat(deepest), nil = zero();
    float* tileFlow = flow.data() + size_t(r.row) * size_t(tx);
    for (int t = r.x0; t < r.x1; ++t) tileFlow[t] = 0;
    make(j0 - 1, edge(r.row - 1, 1), cur);
    make(j0, h.data() + at(0, j0), next);
    {
        const float *wr = w.data() + at(0, j0 - 1), *la = limit.data() + at(0, j0 - 1), *lb = la + stride;
        for (int i = x0; i < x1; i += 4) {
            const F4 v = loadu(wr + i);
            F4 f = fluxOf(v, loadu(cur.h + i), loadu(next.h + i), loadu(cur.z + i), loadu(next.z + i), loadu(cur.b + i), loadu(next.b + i), deep) * k;
            if constexpr (kLimits) f = f * select(v > nil, loadu(la + i), loadu(lb + i));
            istoreu(fz + i, trunc(f));
        }
    }
    std::swap(cur, next);
    // the slow mean of the surface: two low-pass filters in a row, an eighth of the rows at a time
    const float a8 = std::min(0.5f, 8.0f * dt / 15.0f);
    const F4 creep = splat(a8), idx = splat(1.0f / dx);
    const int turn = int(flowSteps & 7);
    for (int j = j0; j < j1; ++j) {
        make(j + 1, j + 1 < j1 ? h.data() + at(0, j + 1) : edge(r.row + 1, 0), next);
        const size_t c = at(0, j);
        const float *ur = u.data() + c, *wr = w.data() + c, *la = limit.data() + c, *lb = la + stride;
        int32_t* hr = h.data() + c;
        fx[x0 - 1] = 0;
        for (int t = r.x0; t < r.x1; ++t) {
            F4 best = nil;
            const int i0 = t * kTile, i1 = i0 + kTile;
            for (int i = i0; i < i1; i += 4) {
                const F4 v = loadu(ur + i);
                F4 f = fluxOf(v, loadu(cur.h + i), loadu(cur.h + i + 1), loadu(cur.z + i), loadu(cur.z + i + 1), loadu(cur.b + i), loadu(cur.b + i + 1), deep) * k;
                if constexpr (kLimits) f = f * select(v > nil, loadu(la + i), loadu(la + i + 1));
                istoreu(fx + i, trunc(f));
                best = max(best, abs(f));
            }
            for (int i = i0; i < i1; i += 4) {
                const F4 v = loadu(wr + i);
                F4 f = fluxOf(v, loadu(cur.h + i), loadu(next.h + i), loadu(cur.z + i), loadu(next.z + i), loadu(cur.b + i), loadu(next.b + i), deep) * k;
                if constexpr (kLimits) f = f * select(v > nil, loadu(la + i), loadu(lb + i));
                const I4 out = trunc(f), in = iloadu(fz + i);
                istoreu(fz + i, out);
                istoreu(hr + i, iloadu(hr + i) + (iloadu(fx + i - 1) - iloadu(fx + i)) + (in - out));
                best = max(best, abs(f));
            }
            tileFlow[t] = maxf(tileFlow[t], hmax(best));
        }
        if ((j & 7) == turn) {
            float *r1 = rest1.data() + c, *r2 = rest.data() + c, *sh = headShare.data() + c;
            for (int i = x0; i < x1; i += 4) {
                const F4 q = loadu(r1 + i), q1 = q + (loadu(cur.z + i) - q) * creep, q2 = loadu(r2 + i);
                const F4 mean = q2 + (q1 - q2) * creep;
                storeu(r1 + i, q1);
                storeu(r2 + i, mean);
                storeu(sh + i, share(mean, loadu(cur.b + i), idx));
            }
        }
        std::swap(cur, next);
    }
    const float back = dx * dx / dt / (kUnits * dx);  // units per step -> m^2/s
    for (int t = r.x0; t < r.x1; ++t) tileFlow[t] *= back;
}

// ---------------------------------------------------------------- one step of the grid

void WaterSurface::Data::flowStep(const WaterParams& p, const Ocean& ocean, float dt) {
    Jobs& pool = *jobs;
    const bool dispersion = p.dispersion && p.quality >= 0.2f && levels > 0;
    if (stale) refresh();
    // Without the filter the fastest wave is sqrt(g h): deep water is made shallower for the flow so
    // that one step stays stable.
    float deepest = kDeepest * dx;
    if (!dispersion) { const float c = 0.6f * dx / dt; deepest = std::min(deepest, c * c / std::max(0.01f, p.gravity)); }
    const int count = int(runs.size());
    const size_t need = size_t(stride) * 26;
    if (scratch.size() < size_t(pool.threads())) scratch.resize(size_t(pool.threads()));
    for (auto& s : scratch) if (s.size() < need) s.resize(need);
    auto eachRun = [&](const char* what, auto&& fn) { pool.chunks(count, 1, [&](int, int from, int to, int worker) { for (int q = from; q < to; ++q) fn(runs[size_t(q)], scratch[size_t(worker)].data()); }, what); };
    auto saveEdges = [&](auto& grid, auto& edges) {
        const size_t bytes = size_t(stride) * 4;
        for (int t = 0; t < tz; ++t) {
            std::memcpy(edges.data() + size_t(t + 1) * 2 * size_t(stride), grid.data() + size_t(t * kTile + 1) * size_t(stride), bytes);
            std::memcpy(edges.data() + (size_t(t + 1) * 2 + 1) * size_t(stride), grid.data() + size_t(t * kTile + kTile) * size_t(stride), bytes);
        }
    };
    corrected = dispersion;
    if (dispersion) {
        coarseWeights(int(flowSteps & 63), 64);
        // cells that were too shallow until now start anew
        if (!balanced) {
            std::fill(part.begin(), part.end(), 1.0f);
            balance(12);
            balanced = true;
        } else if ((flowSteps & 63) == 63) {
            for (float& r : part) r = maxf(r, 1e-3f);
            balance(1);
        }
        eachRun("water: to coarse", [&](const Run& r, float* s) { downPass(r, s); });
        coarsePass();
    }
    saveEdges(u, edgeU);
    saveEdges(w, edgeW);
    eachRun("water: speed", [&](const Run& r, float* s) { velocityPass(r, s, p, dt, dispersion, deepest); });

    // cells that could be drained: only where |v| dt / dx is large
    const float risky = 0.24f * dx / dt;
    auto fast = [&](const Run& r) { for (int t = r.x0; t < r.x1; ++t) if (speed[size_t(r.row * tx + t)] > risky) return true; return false; };
    // Elsewhere no cell can give more than 0.96 of what it has, and the limit is 1. A cell has faces of its own tile and of
    // the ones before it.
    bool anyFast = false;
    limitRuns.clear();
    for (const Run& r : runs) {
        if (!fast(r) && !(r.row > 0 && fast({r.row - 1, r.x0, r.x1}))) continue;
        anyFast = true;
        const auto near = [&](int t) {
            const size_t q = size_t(r.row * tx + t);
            return speed[q] > risky || (t > 0 && speed[q - 1] > risky) || (r.row > 0 && speed[q - size_t(tx)] > risky);
        };
        for (int t = r.x0, end; t < r.x1; t = end) {
            end = t + 1;
            if (!near(t)) continue;
            while (end < r.x1 && near(end)) ++end;
            limitRuns.push_back({r.row, t, end});
        }
    }
    if (anyFast) pool.chunks(int(limitRuns.size()), 1, [&](int, int from, int to, int worker) { for (int q = from; q < to; ++q) limitPass(limitRuns[size_t(q)], scratch[size_t(worker)].data(), dt, deepest); }, "water: limits");
    saveEdges(h, edgeH);
    // limits of the run itself and of the cells around it count
    auto limited = [&](const Run& r) { for (const Run& q : limitRuns) if (q.row >= r.row - 1 && q.row <= r.row + 1 && q.x0 <= r.x1 && q.x1 >= r.x0) return true; return false; };
    eachRun("water: depth", [&](const Run& r, float* s) { limited(r) ? depthPass<true>(r, s, dt, deepest) : depthPass<false>(r, s, dt, deepest); });
    for (const Run& r : limitRuns) for (int j = r.row * kTile; j < (r.row + 1) * kTile; ++j) std::fill_n(limit.data() + at(r.x0 * kTile, j), (r.x1 - r.x0) * kTile, 1.0f);
    ++flowSteps;
    if (desc.edge == WaterDesc::Sea) seaEdges(ocean, dt);
}

void WaterSurface::Data::sleepTiles(const WaterParams& p, float dt) {
    const int patience = std::max(1, int(1.0f / std::max(dt, 1e-4f)));
    float top = 0;
    for (size_t t = 0; t < active.size(); ++t) {
        if (!process[t]) { if (active[t] && ++quiet[t] >= patience) { active[t] = 0; quiet[t] = 0; } continue; }
        top = maxf(top, speed[t]);
        if (flow[t] > p.calmFlow) { active[t] = 1; quiet[t] = 0; }
        else if (active[t] && ++quiet[t] >= patience) { active[t] = 0; quiet[t] = 0; }
    }
    stats.maxSpeed = top;
}

// ---------------------------------------------------------------- the edge of the sea

// A belt along the edge in which the water is led to what the ocean does there: waves run in and what
// comes from inside goes out without coming back.
void WaterSurface::Data::seaEdges( const Ocean& ocean, float dt) {
    const int belt = std::min(24, std::min(nx, nz) / 6);
    const float shortest = 6.0f * dx, idx = 1.0f / dx;
    const int32_t calm = int32_t(double(desc.seaLevel) * 1048576.0);
    std::vector<float>& eta = scratch[0];
    // scratch rows: height, u, w
    float *ez = eta.data(), *eu = ez + stride, *ew = eu + stride;
    const double t = time;
    auto line = [&](int j, int from, int to) {
        const size_t c = at(0, j);
        for (int i = from; i < to; ++i) ez[i] = eu[i] = ew[i] = 0;
        for (const OceanWave& o : ocean.waves) {
            if (!(o.k > 0) || 6.2831853f / o.k < shortest) continue;
            const double kx = double(o.k * o.dirX), kz = double(o.k * o.dirZ);
            const double ph = kx * (left() + (double(from) + 0.5) * double(dx)) + kz * (top() + (double(j) + 0.5) * double(dx)) - double(o.omega) * t + double(o.phase);
            const double turns = std::floor(ph * 0.15915494309189533577);
            float sn, cs, ds, dc;
            det::sincos(float(ph - turns * 6.28318530717958647693), sn, cs);
            det::sincos(float(kx) * dx, ds, dc);
            const float q = o.amplitude * o.omega / o.k;  // flow = u h of this wave
            for (int i = from; i < to; ++i) {
                ez[i] += o.amplitude * cs;
                eu[i] += q * o.dirX * cs;
                ew[i] += q * o.dirZ * cs;
                const float c2 = cs * dc - sn * ds;
                sn = sn * dc + cs * ds;
                cs = c2;
            }
        }
        for (int i = from; i < to; ++i) {
            const int edge = std::min(std::min(i, nx - 1 - i), std::min(j, nz - 1 - j));
            if (edge >= belt) continue;
            if (!process[size_t(j / kTile) * size_t(tx) + size_t(i / kTile)]) continue;
            const float d = float(calm - b[c + size_t(i)]) * kMetre;
            if (d <= 0.05f) continue;
            const float s = 1.0f - (float(edge) + 0.5f) / float(belt), pull = std::min(1.0f, dt * 8.0f * s * s * s + (edge == 0 ? 1.0f : 0.0f));
            const float shoal = std::min(1.0f, d * idx * 0.5f);
            const int32_t want = calm - b[c + size_t(i)] + int32_t(ez[i] * shoal * kUnits);
            const int32_t change = int32_t(float(std::max(0, want) - h[c + size_t(i)]) * pull);
            h[c + size_t(i)] += change;
            inflow += change;
            const float ih = shoal / std::max(d, 0.05f);
            u[c + size_t(i)] += (eu[i] * ih - u[c + size_t(i)]) * pull;
            w[c + size_t(i)] += (ew[i] * ih - w[c + size_t(i)]) * pull;
        }
    };
    for (int j = 0; j < nz; ++j) {
        if (j < belt || j >= nz - belt) line(j, 0, nx);
        else { line(j, 0, belt); line(j, nx - belt, nx); }
    }
    if (!ocean.waves.empty())
        for (int z = 0; z < tz; ++z) for (int x = 0; x < tx; ++x) if (x == 0 || z == 0 || x == tx - 1 || z == tz - 1) wakeTile(x * kTile, z * kTile);
}

// ---------------------------------------------------------------- sources, drops

void WaterSurface::Data::sourcesStep(float dt) {
    for (Source& s : sources) {
        if (s.rate == 0) continue;
        s.owed = std::clamp(s.owed + double(s.rate) * double(dt) / unitVolume(), -1e18, 1e18);
        const auto cell = [&](double from, int n) { return int(std::clamp(std::floor(from / double(dx)), -1.0, double(n))); };
        const int i0 = cell(s.centre.x - double(s.radius) - left(), nx), i1 = cell(s.centre.x + double(s.radius) - left(), nx);
        const int j0 = cell(s.centre.z - double(s.radius) - top(), nz), j1 = cell(s.centre.z + double(s.radius) - top(), nz);
        auto each = [&](auto&& fn) {
            for (int j = std::max(0, j0); j <= std::min(nz - 1, j1); ++j)
                for (int i = std::max(0, i0); i <= std::min(nx - 1, i1); ++i) {
                    const double x = left() + (double(i) + 0.5) * double(dx) - s.centre.x, z = top() + (double(j) + 0.5) * double(dx) - s.centre.z;
                    if (x * x + z * z <= double(s.radius) * double(s.radius)) fn(i, j);
                }
        };
        int64_t cells = 0;
        each([&](int, int) { ++cells; });
        int ci = 0, cj = 0;
        const bool single = cells == 0;
        if (single) { if (!cellOf(s.centre.x, s.centre.z, ci, cj)) { s.owed = 0; continue; } cells = 1; }
        const int64_t total = int64_t(s.owed);
        const int64_t part = total / cells;
        if (part == 0) continue;
        int64_t done = 0;
        if (single) done = give(ci, cj, part); else each([&](int i, int j) { done += give(i, j, part); });
        inflow += done;
        s.owed -= double(part * cells);  // what a drain did not find is not owed
    }
}

void WaterSurface::Data::moveDrops(const WaterParams& p, const Ocean& ocean, float dt) {
    size_t kept = 0;
    for (size_t q = 0; q < drops.size(); ++q) {
        SprayDrop d = drops[q];
        d.velocity.y -= p.gravity * dt;
        // 3/8 Cd rho_air / rho_water / r, implicit
        const float drag = 0.375f * p.dropDrag * 1.2f / maxf(1.0f, p.density) / maxf(d.radius, 1e-4f) * length(d.velocity);
        d.velocity = d.velocity * (1.0f / (1.0f + dt * drag));
        d.position = moved(d.position, d.velocity * dt);
        if (!vessels.empty() && dropInVessel(d, false, p.density, dt)) continue;
        int i, j;
        if (!cellOf(d.position.x, d.position.z, i, j)) {
            // beyond the grid: gone at the height of the origin or the sea
            const double floor = desc.edge == WaterDesc::Sea ? desc.origin.y + double(desc.seaLevel) + double(ocean.waves.empty() ? 0.0f : ocean.height(d.position.x, d.position.z, time)) : desc.origin.y - 100.0;
            if (d.position.y <= floor || !finite(d.velocity)) { inflow -= d.units; continue; }
        } else if (d.position.y <= desc.origin.y + double(surfaceUnits(at(i, j)))) {
            if (d.velocity.y > 0) {  // on its way up it stays on top of the water that rises with it
                d.position.y = desc.origin.y + double(surfaceUnits(at(i, j)));
                drops[kept++] = d;
                continue;
            }
            const int64_t fitted = p.breaking ? giveSpread(i, j, d.units) : give(i, j, d.units);
            // energy against buoyancy over 20 cm, at most three times its own volume
            if (!air.empty()) giveAir(i, j, int64_t(double(d.units) * 16.0 * double(minf(3.0f, p.airShare * lengthSq(d.velocity) / (0.4f * maxf(p.gravity, 0.01f))))));
            inflow -= d.units - fitted;
            continue;
        }
        drops[kept++] = d;
    }
    drops.resize(kept);
}

bool WaterSurface::Data::levelAt(double x, double z, float& y) const {
    const double fx = (x - left()) / double(dx) - 0.5, fz = (z - top()) / double(dx) - 0.5;
    if (!(fx >= -0.5 && fz >= -0.5 && fx < double(nx) - 0.5 && fz < double(nz) - 0.5)) return false;
    const int i = int(std::floor(fx)), j = int(std::floor(fz));
    const float tx1 = float(fx - double(i)), tz1 = float(fz - double(j));
    float sum = 0, weight = 0;
    for (int q = 0; q < 2; ++q)
        for (int k = 0; k < 2; ++k) {
            const int ci = i + k, cj = j + q;
            if (ci < 0 || cj < 0 || ci >= nx || cj >= nz) continue;
            const size_t c = at(ci, cj);
            if (float(h[c]) * kMetre + disp[c] <= 2 * kDry) continue;
            const float a = (k ? tx1 : 1.0f - tx1) * (q ? tz1 : 1.0f - tz1) + 1e-6f;
            sum += a * (surfaceUnits(c) + disp[c]);
            weight += a;
        }
    if (weight <= 0) return false;
    y = sum / weight;
    return true;
}

// The surface as it is seen. Under and close around a body the grid has a dip for the displaced water; that dip and the
// push that makes it (disp) meet only at rest: in motion their sum is a hill before the body and a hole behind it. So the
// surface there is filled in from the real water in a ring around it: a discrete Poisson integral, smooth and never above
// or below the ring. Only where the sum is lower does it count: there is a real hole, or a trough behind. Over a body deep
// under the surface the push is broad and low and real waves run across it: there the sum stays.
void WaterSurface::Data::drawn(float* out, size_t step) const {
    for (int j = 0; j < nz; ++j)
        for (int i = 0; i < nx; ++i) { const size_t c = at(i, j); out[(size_t(j) * size_t(nx) + size_t(i)) * step] = surfaceUnits(c) + disp[c]; }
    drawnBodies(out, step);
}
void WaterSurface::Data::drawnBodies(float* out, size_t step) const {
    const auto cell = [&](int i, int j) -> float& { return out[(size_t(j) * size_t(nx) + size_t(i)) * step]; };
    // a cell of the ring that no body pushes on
    const auto free = [&](double x, double z, float& y) {
        const double fx = (x - left()) / double(dx) - 0.5, fz = (z - top()) / double(dx) - 0.5;
        if (!(fx >= 0 && fz >= 0 && fx < double(nx - 1) && fz < double(nz - 1))) return false;
        const int i = int(fx), j = int(fz);
        const float tx1 = float(fx - double(i)), tz1 = float(fz - double(j));
        float sum = 0, weight = 0;
        for (int q = 0; q < 4; ++q) {
            const size_t c = at(i + (q & 1), j + (q >> 1));
            if (float(h[c]) * kMetre <= 2 * kDry || disp[c] > 0) continue;
            const float a = ((q & 1) ? tx1 : 1 - tx1) * ((q >> 1) ? tz1 : 1 - tz1);
            sum += a * surfaceUnits(c); weight += a;
        }
        if (weight < 0.01f) return false;
        y = sum / weight;
        return true;
    };
    constexpr int kMost = 32;
    for (const Floater& f : floaters) {
        const Hump& u = f.hump;
        if (!(u.head > 0 && u.near > 0)) continue;
        // coordinates in which the rim is the unit circle: p = (l1 a + l2 b, l3 b)
        const float l1 = std::sqrt(maxf(u.xx, 1e-12f)), l2 = u.xz / l1, l3 = std::sqrt(maxf(u.zz - l2 * l2, 1e-12f));
        const int turns = std::clamp(int(3.0f * (u.reachX + u.reachZ) / (4 * dx)) * 4, 12, kMost);
        float rx[kMost], rz[kMost], ry[kMost];
        int ring = 0;
        for (int k = 0; k < turns; ++k) {
            float sn, cs;
            det::sincos(6.2831853f * float(k) / float(turns), sn, cs);
            const float b2 = sn / l3, a = (cs - l2 * b2) / l1, out1 = 1 + 1.2f * dx / std::sqrt(a * a + b2 * b2);
            if (free(u.x + double(a * out1), u.z + double(b2 * out1), ry[ring])) { rx[ring] = cs; rz[ring] = sn; ++ring; }
        }
        for (int k = ring; k % 4; ++k) { rx[k] = rz[k] = 1e12f; ry[k] = 0; }   // whole lanes: these weigh nothing
        const Box box = boxOf(u);
        for (int j = box.j0; j <= box.j1; ++j)
            for (int i = box.i0; i <= box.i1; ++i) {
                const size_t c = at(i, j);
                const float a = float(left() + (double(i) + 0.5) * double(dx) - u.x), b2 = float(top() + (double(j) + 0.5) * double(dx) - u.z);
                const float px = l1 * a + l2 * b2, pz = l3 * b2, s = 1 - (px * px + pz * pz);
                if (!(s > 0)) continue;
                F4 sums = zero(), weights = zero();
                for (int k = 0; k < ring; k += 4) {
                    const F4 ex = splat(px) - loadu(rx + k), ez = splat(pz) - loadu(rz + k), w1 = splat(1) / (ex * ex + ez * ez + splat(1e-4f));
                    sums += w1 * loadu(ry + k); weights += w1;
                }
                const auto whole = [](F4 a) { return (lane(a, 0) + lane(a, 1)) + (lane(a, 2) + lane(a, 3)); };
                const float sum = whole(sums), weight = whole(weights);
                const float level = ring > 0 ? sum / weight : f.level + f.slopeX * a + f.slopeZ * b2;
                float& y = cell(i, j);
                const float share = h[c] > 0 ? minf(1.0f, 4 * s) * u.near : 1.0f;   // no step at the rim
                y = maxf(minf(y, y + (level - y) * share), float(b[c]) * kMetre);
            }
    }
}

// What the dispersion took off the pressure head of a cell in the last step (velocityPass does the same in rows).
float WaterSurface::Data::correctionAt(size_t c, float& blurred) {
    blurred = 0;
    if (levels == 0 || !corrected || h[c] <= 0) return 0;
    if (known.size() != h.size()) known.assign(h.size(), {});
    Known& o = known[c];
    if (o.step != knownStep) learn(c, o);
    blurred = o.blurred;
    return o.share * (surfaceUnits(c) + load[c] - rest[c]) - blurred;
}
// What of it does not change while the bodies are coupled.
void WaterSurface::Data::learn(size_t c, Known& o) const {
    const int stride1 = stride, j = int(c / size_t(stride1)) - 1, i = int(c % size_t(stride1)) - 4;
    const float ground = float(b[c]) * kMetre, x = (rest[c] - ground) / dx;
    const float t = clampf((x - 0.3f) * 2, 0, 1) * (1 - kW0 / maxf(x, kW0));
    const Level& l = level[0];
    float blur = 0;
    static const float even[3] = {3, 4, 1}, odd[3] = {1, 4, 3};
    for (int q = 0; q < 3; ++q) for (int k = 0; k < 3; ++k) blur += ((j & 1) ? odd : even)[q] * ((i & 1) ? odd : even)[k] * l.acc[l.at(i / 2 + k - 1, j / 2 + q - 1)];
    blur *= 1.0f / 64.0f;
    o = {part[c] * blur, t, knownStep};
}

// Slope of the pressure head at a cell, central differences; dry neighbours count as level.
// blurred: the part of it that comes from the blurred surface; y: the head itself.
void WaterSurface::Data::headsUnder(const Hump& u) {
    const Box b = boxOf(u);
    if (b.i1 < b.i0 || b.j1 < b.j0) return;
    headWide = size_t(b.i1 - b.i0 + 3);
    headAt = at(b.i0 - 1, b.j0 - 1);
    heads.resize(std::max(heads.size(), headWide * size_t(b.j1 - b.j0 + 3)));
    for (size_t j = 0; j < size_t(b.j1 - b.j0 + 3); ++j)
        for (size_t i = 0; i < headWide; ++i) {
            const size_t c = headAt + j * size_t(stride) + i;
            if (h[c] <= 0) continue;
            Head& o = heads[j * headWide + i];
            o.y = surfaceUnits(c) + load[c] - correctionAt(c, o.blurred);
        }
}
Vec3 WaterSurface::Data::slopeUnder(size_t c, Vec3& blurred) const {
    const float k = 0.5f / dx;
    const size_t w = size_t(stride), j = (c - headAt) / w, i = (c - headAt) % w;
    const Head* o = &heads[j * headWide + i];
    const Head e = h[c + 1] > 0 ? o[1] : *o, a = h[c - 1] > 0 ? o[-1] : *o, s = h[c + w] > 0 ? o[headWide] : *o, n = h[c - w] > 0 ? *(o - headWide) : *o;
    blurred = {k * (e.blurred - a.blurred), o->blurred, k * (s.blurred - n.blurred)};
    return {k * (e.y - a.y), o->y, k * (s.y - n.y)};
}

Vec3 WaterSurface::Data::currentAt(double x, double z) const {
    int i, j;
    if (!cellOf(x, z, i, j)) return {};
    const size_t c = at(i, j);
    if (h[c] <= 0) return {};
    return {0.5f * (u[c] + u[c - 1]), 0, 0.5f * (w[c] + w[c - size_t(stride)])};
}

// ---------------------------------------------------------------- public side

WaterSurface::WaterSurface(const WaterDesc& desc) : d_(std::make_unique<Data>()) {
    static Jobs single(1);
    d_->init(desc);
    d_->jobs = &single;
    if (d_->desc.edge == WaterDesc::Sea) params.damping = 0.005f;  // swell has to cross the patch
    if (d_->desc.edge == WaterDesc::Sea) fill(d_->desc.origin.y + double(d_->desc.seaLevel));
}
WaterSurface::~WaterSurface() = default;
WaterSurface::WaterSurface(const WaterSurface& o) : params(o.params), ocean(o.ocean), d_(std::make_unique<Data>(*o.d_)) { d_->makeRoom(); }
WaterSurface& WaterSurface::operator=(const WaterSurface& o) {
    if (this != &o) { params = o.params; ocean = o.ocean; d_ = std::make_unique<Data>(*o.d_); d_->makeRoom(); }
    return *this;
}
WaterSurface::WaterSurface(WaterSurface&&) noexcept = default;
WaterSurface& WaterSurface::operator=(WaterSurface&&) noexcept = default;

void WaterSurface::setJobs(Jobs* jobs) {
    static Jobs single(1);
    d_->jobs = jobs ? jobs : &single;
}
const WaterDesc& WaterSurface::desc() const { return d_->desc; }

const char* waterPartName(int part) {
    static const char* const names[WaterStats::kParts] = {"sources", "sheets to drops", "filling hollows", "bodies", "loads of hollows", "runs", "air", "flow", "sleep", "splashes", "hull sheets", "drops", "settling"};
    return part >= 0 && part < WaterStats::kParts ? names[part] : "";
}

void WaterSurface::step(float dt, World* world) {
    Data& d = *d_;
    if (!(dt > 0) || !std::isfinite(dt)) return;
    const auto t0 = Clock::now();
    auto mark = t0;
    d.stats.msPart.fill(0);
    const auto lap = [&](int part) { const auto t = Clock::now(); d.stats.msPart[size_t(part)] += std::chrono::duration<float, std::milli>(t - mark).count(); mark = t; };
    dt = std::min(dt, 0.1f);
    {   // a wrong number in a parameter would be in every column and body one step later
        const WaterParams usual;
        const auto clean = [](float& v, float other, float lo, float hi) { v = clampf(std::isfinite(v) ? v : other, lo, hi); };
        clean(params.gravity, usual.gravity, 0, 1000); clean(params.density, usual.density, 0, 1e5f);
        clean(params.bedFriction, usual.bedFriction, 0, 100); clean(params.damping, usual.damping, 0, 1000);
        clean(params.quality, usual.quality, 0, 1); clean(params.calmFlow, usual.calmFlow, 0, 100);
        clean(params.bowWave, usual.bowWave, 0, 1); clean(params.formDrag, usual.formDrag, 0, 100); clean(params.skinFriction, usual.skinFriction, 0, 100); clean(params.addedMass, usual.addedMass, 0, 100);
        clean(params.jetSpeed, usual.jetSpeed, 0, 100); clean(params.jetEnergy, usual.jetEnergy, 0, 1);
        clean(params.airShare, usual.airShare, 0, 1); clean(params.bubbleSpeed, usual.bubbleSpeed, 0, 10); clean(params.fineBubbles, usual.fineBubbles, 0, 1);
        clean(params.foamLife, usual.foamLife, 0, 1e6f); clean(params.bubbleLife, usual.bubbleLife, 0, 1e6f); clean(params.dryingTime, usual.dryingTime, 0, 1e6f);
        clean(params.crown, usual.crown, 0, 100); clean(params.breakSlope, usual.breakSlope, 0.05f, 100); clean(params.crestThrow, usual.crestThrow, 0, 1); clean(params.bowSpray, usual.bowSpray, 0, 1); clean(params.dropDrag, usual.dropDrag, 0, 100);
        clean(params.dropWallDrag, usual.dropWallDrag, 0, 10); clean(params.dropCohesion, usual.dropCohesion, 0, 100); clean(params.dropBreakup, usual.dropBreakup, 0, 10); clean(params.landingBlow, usual.landingBlow, 0, 1);
    }
    ++d.steps;
    d.time += double(dt);
    d.airOn(params.air);
    if (const bool wanted = params.air || params.breaking; wanted == d.stands.empty()) std::vector<float>(wanted ? d.h.size() : 0, 0.0f).swap(d.stands);
    d.sourcesStep(dt);
    lap(0);
    if (params.livingSpray) d.crestSheets(params); else d.crestsToDrops();
    lap(1);
    if (!world) { d.clearLoads(); d.clearHulls(); }
    if (world && !d.vessels.empty()) d.fillVessels(params, *world, dt);
    lap(2);
    if (world) d.coupleBodies(params, ocean, *world, dt);
    lap(3);
    if (world && !d.vessels.empty()) d.loadVessels(params, *world, dt);
    for (const auto& q : d.pressed) {
        const int i = q.first % d.nx, j = q.first / d.nx;
        const size_t c = d.at(i, j);
        d.load[c] += q.second;
        d.touched.push_back(int32_t(c));
        d.rowLoaded[size_t(j / kTile)] = 1;
        d.wakeTile(i, j);
    }
    d.pressed.clear();
    lap(4);
    d.stats.msBodies = msSince(t0);
    const auto t1 = Clock::now();
    d.owed += dt;
    const bool skip = params.quality < 0.5f && (d.steps & 1);
    if (!skip) {
        d.findRuns();
        int n = 1;
        float fastest = 0;
        for (const Data::Run& r : d.runs) for (int t = r.x0; t < r.x1; ++t) fastest = maxf(fastest, d.speed[size_t(r.row * d.tx + t)]);
        // the flow may cross half a cell per step; short waves in water of about one cell are the other bound
        const float need = d.owed * std::max(fastest * 1.2f / (0.5f * d.dx), std::sqrt(std::max(0.0f, params.gravity) / d.dx) * 0.7f);
        n = std::max(1, std::min(std::max(1, params.maxSubsteps), int(std::ceil(need))));
        d.stats.substeps = d.runs.empty() ? 0 : n;
        lap(5);
        if (!d.runs.empty()) {
            if (params.air) d.airSteps(params);
            lap(6);
            for (int k = 0; k < n; ++k) d.flowStep(params, ocean, d.owed / float(n));
            lap(7);
            d.sleepTiles(params, d.owed);
        } else if (params.air) {
            d.airSteps(params);
            lap(6);
        }
        d.owed = 0;
        lap(8);
    }
    d.stats.msFlow = msSince(t1);
    const auto t2 = Clock::now();
    if (params.splashes) d.splashStep(params, world, dt);
    lap(9);
    if (params.livingSpray && params.splashes && world) d.hullSheets(params, *world, dt);
    lap(10);
    if (params.livingSpray) d.liveDrops(params, ocean, world, dt); else d.moveDrops(params, ocean, dt);
    if (params.breaking) d.breakCrests(params);
    lap(11);
    d.stats.drops = int(d.drops.size());
    d.stats.msSpray = msSince(t2);
    d.stats.msTotal = msSince(t0);
}

namespace {
int32_t toUnits(double metres) { return int32_t(std::max(-1.9e9, std::min(1.9e9, std::floor(metres * 1048576.0 + 0.5)))); }
// Water from the ground up to a level; both within the range of toUnits, their difference is not.
int32_t depthTo(int32_t level, int32_t ground) { return int32_t(std::clamp<int64_t>(int64_t(level) - ground, 0, 2000000000)); }
// Water over ground that was raised: the sum has to stay a number of 32 bits.
void fit(WaterSurface::Data& d, size_t c) {
    const int32_t most = 2100000000 - std::max(d.b[c], 0);
    if (d.h[c] > most) { d.inflow += most - d.h[c]; d.h[c] = most; }
}
void settle(WaterSurface::Data& d, size_t c) { d.stale = true; d.rest[c] = d.rest1[c] = d.surfaceUnits(c); }  // this level is the calm one from now on
void settleAll(WaterSurface::Data& d) {
    for (int j = 0; j < d.nz; ++j) for (int i = 0; i < d.nx; ++i) settle(d, d.at(i, j));
    d.coarseWeights(0, 1);
    d.balanced = false;
}
}  // namespace

void WaterSurface::setGround(std::function<double(double, double)> height) {
    Data& d = *d_;
    d.groundFn = std::move(height);
    if (!d.groundFn) return;
    bool changed = false;
    for (int j = 0; j < d.nz; ++j)
        for (int i = 0; i < d.nx; ++i) {
            const double y = d.groundFn(d.left() + (double(i) + 0.5) * double(d.dx), d.top() + (double(j) + 0.5) * double(d.dx));
            const size_t c = d.at(i, j);
            const int32_t to = std::isfinite(y) ? toUnits(y - d.desc.origin.y) : kWall;
            if (d.desc.edge != WaterDesc::Sea && to == d.b[c]) continue;  // its waves go on, its calm level stays
            changed = true;
            const bool wavy = d.desc.edge != WaterDesc::Sea && d.h[c] > 0 && d.rest[c] != d.surfaceUnits(c);
            const float move = float(int64_t(to) - d.b[c]) * kMetre;
            d.b[c] = to;
            if (d.desc.edge == WaterDesc::Sea) {
                const int32_t was = d.h[c];
                d.h[c] = depthTo(toUnits(double(d.desc.seaLevel)), d.b[c]);
                d.inflow += d.h[c] - was;
            }
            fit(d, c);
            if (wavy) { d.rest[c] += move; d.rest1[c] += move; d.stale = true; } else settle(d, c);
        }
    if (!changed) return;
    d.coarseWeights(0, 1);
    d.balanced = false;
    d.wakeAll();
}
void WaterSurface::setGround(int i, int j, double y) {
    Data& d = *d_;
    if (i < 0 || j < 0 || i >= d.nx || j >= d.nz || !std::isfinite(y)) return;
    const size_t c = d.at(i, j);
    const int32_t to = toUnits(y - d.desc.origin.y);
    const float move = float(int64_t(to) - d.b[c]) * kMetre;
    d.b[c] = to;
    fit(d, c);
    d.stale = true;
    if (d.h[c] == 0) settle(d, c); else { d.rest[c] += move; d.rest1[c] += move; }
    d.wakeTile(i, j);
}
// Called again and again the ground mostly stays: then nothing may change, the waves of the moment are not a calm level.
// What hangs above the calm level is a roof, not the ground. Rays down find the tops, a ray up the open space under one:
// solids and one-sided meshes do not answer from the inside, so terrain never counts as a roof.
void WaterSurface::setGroundFrom(const World& world, double top, double bottom, double otherwise) {
    Data& d = *d_;
    if (!(top > bottom)) return;
    constexpr double kOpen = 0.1;   // m: lower gaps are no room for water
    constexpr double kUnknown = -1e300;
    const auto calmAt = [&](int i, int j) {
        if (i < 0 || j < 0 || i >= d.nx || j >= d.nz || d.h[d.at(i, j)] <= 0) return kUnknown;
        return d.desc.origin.y + double(d.rest[d.at(i, j)]);
    };
    std::vector<double> calm(size_t(d.nx) * size_t(d.nz), kUnknown);
    for (int j = 0; j < d.nz; ++j)
        for (int i = 0; i < d.nx; ++i) {
            double& y = calm[size_t(j) * size_t(d.nx) + size_t(i)];
            y = calmAt(i, j);
            if (y == kUnknown) for (int k = 0; k < 9; ++k) y = std::max(y, calmAt(i + k % 3 - 1, j + k / 3 - 1));
            if (d.desc.edge == WaterDesc::Sea) y = std::max(y, d.desc.origin.y + double(d.desc.seaLevel));
        }
    bool changed = false;
    // the next static surface on the way from one height to another
    const auto meet = [&](double x, double z, double from, double to, double& y) {
        QueryFilter f;
        for (int tries = 0; tries < 8; ++tries) {  // moving bodies are looked through
            const RayHit hit = world.raycast({x, from, z}, {0, float(to - from), 0}, f);
            if (!hit.hit) return false;
            y = from + double(float(to - from)) * double(hit.fraction);
            if (hit.body == -1 || world.bodyType(hit.body) == BodyType::Static) return true;
            f.ignoreBody = hit.body;
            from = y;
        }
        return false;
    };
    for (int j = 0; j < d.nz; ++j)
        for (int i = 0; i < d.nx; ++i) {
            const double x = d.left() + (double(i) + 0.5) * double(d.dx), z = d.top() + (double(j) + 0.5) * double(d.dx);
            const double level = calm[size_t(j) * size_t(d.nx) + size_t(i)];
            double y = otherwise, last, next, under;
            if (meet(x, z, top, bottom, last)) {
                y = last;
                for (int k = 0; k < 16 && last - 1e-3 > bottom && meet(x, z, last - 1e-3, bottom, next); ++k) {
                    if (meet(x, z, next + 1e-3, last, under) && under - next > kOpen) {
                        if (under < level) break;   // it hangs into the water: no way under it here
                        y = next;
                    }
                    last = next;
                }
            }
            if (!std::isfinite(y) || toUnits(y - d.desc.origin.y) == d.b[d.at(i, j)]) continue;
            setGround(i, j, y);
            changed = true;
        }
    if (!changed) return;
    d.coarseWeights(0, 1);
    d.balanced = false;
}
double WaterSurface::ground(int i, int j) const {
    const Data& d = *d_;
    if (i < 0 || j < 0 || i >= d.nx || j >= d.nz) return 0;
    return d.desc.origin.y + double(d.b[d.at(i, j)]) / 1048576.0;
}

void WaterSurface::fill(double worldLevel) {
    Data& d = *d_;
    if (!std::isfinite(worldLevel)) return;
    const int32_t y = toUnits(worldLevel - d.desc.origin.y);
    for (int j = 0; j < d.nz; ++j)
        for (int i = 0; i < d.nx; ++i) {
            const size_t c = d.at(i, j);
            if (d.b[c] + d.h[c] < y) { const int32_t had = d.h[c]; d.h[c] = depthTo(y, d.b[c]); d.inflow += d.h[c] - had; }
        }
    settleAll(d);
    d.wakeAll();
}
void WaterSurface::fillLake(double x, double z, double worldLevel) {
    Data& d = *d_;
    int i, j;
    if (!std::isfinite(worldLevel) || !d.cellOf(x, z, i, j)) return;
    const int32_t y = toUnits(worldLevel - d.desc.origin.y);
    std::vector<uint8_t> seen(size_t(d.nx) * size_t(d.nz), 0);
    std::vector<std::pair<int, int>> todo;
    auto visit = [&](int p, int q) {
        if (p < 0 || q < 0 || p >= d.nx || q >= d.nz) return;
        uint8_t& s = seen[size_t(q) * size_t(d.nx) + size_t(p)];
        if (s || d.b[d.at(p, q)] >= y) return;
        s = 1;
        todo.push_back({p, q});
    };
    visit(i, j);
    while (!todo.empty()) {
        const auto [p, q] = todo.back();
        todo.pop_back();
        const size_t c = d.at(p, q);
        if (d.b[c] + d.h[c] < y) { const int32_t had = d.h[c]; d.h[c] = depthTo(y, d.b[c]); d.inflow += d.h[c] - had; }
        settle(d, c);
        d.wakeTile(p, q);
        visit(p - 1, q); visit(p + 1, q); visit(p, q - 1); visit(p, q + 1);
    }
    d.coarseWeights(0, 1);
    d.balanced = false;
}

int64_t WaterSurface::addUnits(double x, double z, int64_t units) {
    Data& d = *d_;
    int i, j;
    if (!d.cellOf(x, z, i, j)) return 0;
    const int64_t got = d.give(i, j, units);
    d.inflow += got;
    return got;
}
float WaterSurface::addWater(double x, double z, float m3) {
    if (!std::isfinite(m3)) return 0;
    const double units = double(m3) / d_->unitVolume();
    if (std::fabs(units) > 4e18) return 0;
    return float(double(addUnits(x, z, int64_t(units))) * d_->unitVolume());
}
int WaterSurface::addSource(const DVec3& centre, float radius, float rate) {
    if (!std::isfinite(rate) || !(radius >= 0) || !std::isfinite(radius) || !std::isfinite(centre.x) || !std::isfinite(centre.z)) return -1;
    d_->sources.push_back({centre, radius, rate, 0.0});
    return int(d_->sources.size()) - 1;
}
void WaterSurface::setSourceRate(int s, float rate) { if (s >= 0 && size_t(s) < d_->sources.size() && std::isfinite(rate)) d_->sources[size_t(s)].rate = rate; }

namespace {
template <class F> void inDisc(WaterSurface::Data& d, double x, double z, float radius, F&& fn) {  // fn(i, j, 0..1 from the rim to the middle)
    if (!(radius > 0) || !std::isfinite(radius) || !std::isfinite(x) || !std::isfinite(z)) return;
    const double r = double(radius);
    const auto cell = [&](double from, int n) { return int(std::clamp(std::floor(from / double(d.dx)), -1.0, double(n))); };  // far away: one beyond the edge
    const int i0 = std::max(0, cell(x - r - d.left(), d.nx)), i1 = std::min(d.nx - 1, cell(x + r - d.left(), d.nx));
    const int j0 = std::max(0, cell(z - r - d.top(), d.nz)), j1 = std::min(d.nz - 1, cell(z + r - d.top(), d.nz));
    const double left = d.left(), top = d.top(), dx = double(d.dx), rr = r * r;
    for (int j = j0; j <= j1; ++j) {
        const double b = top + (double(j) + 0.5) * dx - z, bb = b * b;
        if (bb >= rr) continue;
        for (int i = i0; i <= i1; ++i) {
            const double a = left + (double(i) + 0.5) * dx - x, aa = a * a + bb;
            if (aa < rr) if (const double s = 1.0 - aa / rr; s > 0) fn(i, j, float(s));
        }
    }
}
}  // namespace

void WaterSurface::push(double x, double z, float radius, Vec3 dv) {
    Data& d = *d_;
    if (!finite(dv)) return;
    inDisc(d, x, z, radius, [&](int i, int j, float s) {
        const size_t c = d.at(i, j);
        d.u[c] += dv.x * s;
        d.w[c] += dv.z * s;
        d.wakeTile(i, j);
    });
}
void WaterSurface::pressure(double x, double z, float radius, float pascal) {
    Data& d = *d_;
    if (!std::isfinite(pascal)) return;
    const float head = clampf(pascal / (maxf(params.density, 1.0f) * maxf(params.gravity, 0.1f)), -100.0f, 100.0f);
    inDisc(d, x, z, radius, [&](int i, int j, float s) { d.pressed.push_back({j * d.nx + i, head * minf(1.0f, 2.0f * s)}); });
}
void WaterSurface::clear() {
    Data& d = *d_;
    for (int j = 0; j < d.nz; ++j)
        for (int i = 0; i < d.nx; ++i) { const size_t c = d.at(i, j); d.inflow -= d.h[c]; d.h[c] = 0; d.u[c] = d.w[c] = 0; }
    for (int32_t& a : d.air) { d.airGone += a; a = 0; }
    std::fill(d.foam.begin(), d.foam.end(), 0.0f);
    std::fill(d.seen.begin(), d.seen.end(), -1e9f);
    for (const SprayDrop& s : d.drops) d.inflow -= s.units;
    d.drops.clear();
    for (const CrestEvent& s : d.crests) d.inflow -= s.units;
    d.crests.clear();
    for (size_t k = 0; k < d.vessels.size(); ++k) d.inflow -= d.emptyVessel(k);
    d.splashes.clear();
    d.pressed.clear();
    settleAll(d);
}

void WaterSurface::moveTo(double x, double z) {
    Data& d = *d_;
    if (!std::isfinite(x) || !std::isfinite(z)) return;
    const double tile = double(kTile) * double(d.dx);
    const double fx = std::floor((x - d.middle.x) / tile + 0.5), fz = std::floor((z - d.middle.z) / tile + 0.5);
    if (fx == 0 && fz == 0) return;
    const int mx = int(std::max(-1e6, std::min(1e6, fx))) * kTile, mz = int(std::max(-1e6, std::min(1e6, fz))) * kTile;
    d.clearLoads();
    d.pressed.clear();
    d.middle.x += fx * tile;
    d.middle.z += fz * tile;
    const int32_t calm = toUnits(double(d.desc.seaLevel));
    d.stale = true;
    const bool airs = !d.air.empty();
    // rows and columns in the order that never reads what was already overwritten
    for (int q = 0; q < d.nz; ++q) {
        const int j = mz >= 0 ? q : d.nz - 1 - q, sj = j + mz;
        for (int k = 0; k < d.nx; ++k) {
            const int i = mx >= 0 ? k : d.nx - 1 - k, si = i + mx;
            const size_t c = d.at(i, j);
            const bool leaves = i < mx || j < mz || i >= d.nx + mx || j >= d.nz + mz;  // the old content goes nowhere
            if (leaves) d.inflow -= d.h[c];
            if (leaves && airs) d.airGone += d.air[c];
            if (si >= 0 && sj >= 0 && si < d.nx && sj < d.nz) {
                const size_t s = d.at(si, sj);
                d.b[c] = d.b[s]; d.h[c] = d.h[s]; d.u[c] = d.u[s]; d.w[c] = d.w[s]; d.rest[c] = d.rest[s]; d.rest1[c] = d.rest1[s];
                if (airs) { d.air[c] = d.air[s]; d.foam[c] = d.foam[s]; d.seen[c] = d.seen[s]; }
                continue;
            }
            if (airs) { d.air[c] = 0; d.foam[c] = 0; d.seen[c] = -1e9f; }
            const double gx = d.left() + (double(i) + 0.5) * double(d.dx), gz = d.top() + (double(j) + 0.5) * double(d.dx);
            const double y = d.groundFn ? d.groundFn(gx, gz) : d.desc.origin.y - (d.desc.edge == WaterDesc::Sea ? 50.0 : 0.0);
            d.b[c] = std::isfinite(y) ? toUnits(y - d.desc.origin.y) : kWall;
            d.h[c] = 0;
            if (d.desc.edge == WaterDesc::Sea) {
                d.h[c] = depthTo(calm, d.b[c]);
                if (d.h[c] > int32_t(1048576 / 4) && !ocean.waves.empty()) d.h[c] = std::max(0, d.h[c] + toUnits(double(ocean.height(gx, gz, d.time, 6.0f * d.dx, 1e30f))));
            }
            d.inflow += d.h[c];
            d.u[c] = d.w[c] = 0;
            d.rest[c] = d.rest1[c] = float(d.h[c] > 0 && d.desc.edge == WaterDesc::Sea ? calm : d.b[c] + d.h[c]) * kMetre;
        }
    }
    // faces on the border of the grid lead nowhere
    for (int j = 0; j < d.nz; ++j) d.u[d.at(d.nx - 1, j)] = 0;
    for (int i = 0; i < d.nx; ++i) d.w[d.at(i, d.nz - 1)] = 0;
    d.coarseWeights(0, 1);
    d.balanced = false;
    d.wakeAll();
    std::fill(d.airy.begin(), d.airy.end(), uint8_t(31));
    std::fill(d.process.begin(), d.process.end(), uint8_t(0));
}
DVec3 WaterSurface::centre() const { return d_->middle; }

WaterSample WaterSurface::sample(double x, double z) const {
    const Data& d = *d_;
    WaterSample s;
    int i, j;
    if (!std::isfinite(x) || !std::isfinite(z)) return s;
    if (!d.cellOf(x, z, i, j)) {
        const double y = d.groundFn ? d.groundFn(x, z) : -1e9;
        s.surface = y;
        if (d.desc.edge != WaterDesc::Sea) return s;
        const double level = d.desc.origin.y + double(d.desc.seaLevel);
        if (level <= y) return s;
        const float e = 0.25f;
        s.surface = level + double(ocean.height(x, z, d.time));
        s.depth = float(s.surface - (d.groundFn ? y : level - double(ocean.depth)));
        s.wet = s.depth > 0;
        s.normal = normalize(Vec3{ocean.height(x - double(e), z, d.time) - ocean.height(x + double(e), z, d.time), 2 * e, ocean.height(x, z - double(e), d.time) - ocean.height(x, z + double(e), d.time)});
        s.velocity = ocean.velocity(x, z, d.time, 0);
        return s;
    }
    const size_t c = d.at(i, j);
    s.surface = d.desc.origin.y + double(d.surfaceUnits(c));
    s.depth = float(d.h[c]) * kMetre + d.disp[c];
    float y;
    if (s.depth <= 2 * kDry || !d.levelAt(x, z, y)) return s;
    s.wet = true;
    // waves too short for the grid ride on top
    const float extra = d.desc.edge == WaterDesc::Sea && !ocean.waves.empty() ? ocean.height(x, z, d.time, 0, 6.0f * d.dx) * minf(1.0f, s.depth) : 0.0f;
    s.surface = d.desc.origin.y + double(y + extra);
    float l = y, r = y, u = y, o = y;
    const double e = double(d.dx);
    if (!d.levelAt(x - e, z, l)) l = y;
    if (!d.levelAt(x + e, z, r)) r = y;
    if (!d.levelAt(x, z - e, u)) u = y;
    if (!d.levelAt(x, z + e, o)) o = y;
    s.normal = normalize(Vec3{l - r, 2 * d.dx, u - o});
    s.velocity = d.currentAt(x, z);
    return s;
}
int WaterSurface::nx() const { return d_->nx; }
int WaterSurface::nz() const { return d_->nz; }
float WaterSurface::cell() const { return d_->dx; }
void WaterSurface::copyHeights(std::vector<float>& out) const {
    out.resize(size_t(d_->nx) * size_t(d_->nz));
    d_->drawn(out.data(), 1);
}
float WaterSurface::depth(int i, int j) const { return i < 0 || j < 0 || i >= d_->nx || j >= d_->nz ? 0.0f : float(d_->h[d_->at(i, j)]) * kMetre; }
Vec3 WaterSurface::velocity(int i, int j) const {
    const Data& d = *d_;
    if (i < 0 || j < 0 || i >= d.nx || j >= d.nz) return {};
    const size_t c = d.at(i, j);
    return {0.5f * (d.u[c] + d.u[c - 1]), 0, 0.5f * (d.w[c] + d.w[c - size_t(d.stride)])};
}
bool WaterSurface::tileAwake(int x, int z) const { return x >= 0 && z >= 0 && x < d_->tx && z < d_->tz && d_->process[size_t(z * d_->tx + x)]; }
double WaterSurface::time() const { return d_->time; }

const std::vector<SprayDrop>& WaterSurface::drops() const { return d_->drops; }
void WaterSurface::takeDrops(std::vector<SprayDrop>& out) {
    out.insert(out.end(), d_->drops.begin(), d_->drops.end());
    for (const SprayDrop& s : d_->drops) d_->inflow -= s.units;
    d_->drops.clear();
}
void WaterSurface::addDrop(const SprayDrop& s) {
    if (s.units <= 0 || !finite(s.velocity) || !std::isfinite(s.position.x) || !std::isfinite(s.position.y) || !std::isfinite(s.position.z)) return;
    if (int(d_->drops.size()) >= d_->desc.maxDrops) { addUnits(s.position.x, s.position.z, s.units); return; }
    d_->drops.push_back(s);
    if (!(s.radius > 0)) d_->drops.back().radius = det::cbrt(float(double(s.units) * d_->unitVolume() * 0.2387324146));
    d_->inflow += s.units;
}
const std::vector<SplashEvent>& WaterSurface::splashes() const { return d_->splashes; }
const std::vector<DropRing>& WaterSurface::rings() const { return d_->rings; }
const std::vector<CrestEvent>& WaterSurface::crests() const { return d_->crests; }
void WaterSurface::takeCrests(std::vector<CrestEvent>& out) {
    out.insert(out.end(), d_->crests.begin(), d_->crests.end());
    for (const CrestEvent& s : d_->crests) d_->inflow -= s.units;
    d_->crests.clear();
}
const std::vector<HullCell>& WaterSurface::hulls() const { return d_->hulls; }

double WaterSurface::unitVolume() const { return d_->unitVolume(); }
int64_t WaterSurface::volumeUnits() const {
    int64_t s = 0;
    for (int j = 0; j < d_->nz; ++j) { const int32_t* r = d_->h.data() + d_->at(0, j); for (int i = 0; i < d_->nx; ++i) s += r[i]; }
    for (const SprayDrop& q : d_->drops) s += q.units;
    for (const CrestEvent& q : d_->crests) s += q.units;
    for (size_t k = 0; k < d_->vessels.size(); ++k) { s += d_->vessels[k].units; for (int64_t q : d_->holds[k].owed) s += q; }
    return s;
}
int64_t WaterSurface::inflowUnits() const { return d_->inflow; }
double WaterSurface::kineticEnergy() const {
    const Data& d = *d_;
    double e = 0;
    for (int j = 0; j < d.nz; ++j)
        for (int i = 0; i < d.nx; ++i) {
            const size_t c = d.at(i, j);
            const double hx = 0.5 * (double(d.h[c]) + double(d.h[c + 1])), hz = 0.5 * (double(d.h[c]) + double(d.h[c + size_t(d.stride)]));
            e += hx * double(d.u[c]) * double(d.u[c]) + hz * double(d.w[c]) * double(d.w[c]);
        }
    return 0.5 * double(params.density) * e * d.unitVolume();
}
double WaterSurface::potentialEnergy(double level) const {
    const Data& d = *d_;
    const double y = level - d.desc.origin.y;
    double e = 0;
    for (int j = 0; j < d.nz; ++j)
        for (int i = 0; i < d.nx; ++i) {
            const size_t c = d.at(i, j);
            // ground that lies dry below the level lacks its water: it counts like a hole. Dry land above the level is nothing.
            const double low = std::max(0.0, double(d.b[c]) / 1048576.0 - y), z = double(d.b[c] + d.h[c]) / 1048576.0 - y;
            e += z * z - low * low;
        }
    return 0.5 * double(params.density) * double(params.gravity) * e * double(d.dx) * double(d.dx);
}
Vec3 WaterSurface::momentum() const {
    const Data& d = *d_;
    double x = 0, z = 0;
    for (int j = 0; j < d.nz; ++j)
        for (int i = 0; i < d.nx; ++i) {
            const size_t c = d.at(i, j);
            if (i + 1 < d.nx) x += 0.5 * (double(d.h[c]) + double(d.h[c + 1])) * double(d.u[c]);
            if (j + 1 < d.nz) z += 0.5 * (double(d.h[c]) + double(d.h[c + size_t(d.stride)])) * double(d.w[c]);
        }
    const double k = double(params.density) * d.unitVolume();
    return {float(x * k), 0, float(z * k)};
}
const WaterStats& WaterSurface::stats() const { return d_->stats; }
size_t WaterSurface::memoryBytes() const {
    const Data& d = *d_;
    size_t s = sizeof(Data);
    auto add = [&](const auto& v) { s += v.capacity() * sizeof(v[0]); };
    add(d.b); add(d.h); add(d.u); add(d.w); add(d.rest); add(d.rest1); add(d.ground); add(d.headShare); add(d.part); add(d.disp); add(d.load); add(d.limit); add(d.touched); add(d.active); add(d.process); add(d.quiet);
    add(d.speed); add(d.flow); add(d.runs); add(d.edgeU); add(d.edgeW); add(d.edgeH); add(d.sources); add(d.drops); add(d.crests); add(d.hulls); add(d.hullAt); add(d.crestSums); add(d.crestAt); add(d.steep); add(d.steep2); add(d.splashes); add(d.floaters); add(d.floaters2); add(d.columns); add(d.looked); add(d.asked); add(d.wetted); for (const auto& l : d.looked) { add(l.columns); add(l.visits); add(l.faceUp); } add(d.carried); add(d.visits); add(d.heads); add(d.humpCells); add(d.known); add(d.limitRuns);
    add(d.work.key); add(d.work.key2); add(d.work.cellKey); add(d.work.order); add(d.work.order2); add(d.work.cellStart); add(d.work.x); add(d.work.y); add(d.work.z); add(d.work.r); add(d.work.m); add(d.work.vx); add(d.work.vy); add(d.work.vz); add(d.work.out); add(d.work.dv); add(d.fronts); add(d.edges); add(d.rings);
    add(d.air); add(d.foam); add(d.seen); add(d.airy); add(d.airSums); add(d.airRuns); add(d.edgeAir); add(d.edgeFoam); add(d.stands); add(d.vessels); add(d.holds);
    for (const Vessel& v : d.vessels) { add(v.floor); add(v.deep); add(v.stir); add(v.damp); }
    for (const Data::Hold& o : d.holds) { add(o.swash.c); add(o.swash.u); add(o.swash.w); }
    add(d.tub.list); add(d.tub.out); for (const Liquid& l : d.tub.water) s += l.memoryBytes();
    for (int l = 0; l < d.levels; ++l) { add(d.level[l].c); add(d.level[l].acc); add(d.level[l].depth); add(d.level[l].weight); }
    for (const auto& v : d.scratch) add(v);
    return s;
}
uint64_t WaterSurface::stateHash() const {
    const Data& d = *d_;
    StateHash hs;
    hs.u64(d.steps);
    for (int j = 0; j < d.nz; ++j)
        for (int i = 0; i < d.nx; ++i) {
            const size_t c = d.at(i, j);
            hs.i32(d.b[c]); hs.i32(d.h[c]); hs.f32(d.u[c]); hs.f32(d.w[c]); hs.f32(d.rest[c]);
        }
    for (const SprayDrop& s : d.drops) { hs.i32(s.units); hs.f32(float(s.position.x)); hs.f32(float(s.position.y)); hs.f32(float(s.position.z)); hs.f32(s.velocity.x); hs.f32(s.velocity.y); hs.f32(s.velocity.z);
        if (s.age > 0) { hs.f32(s.radius); hs.f32(s.age); hs.f32(s.held); hs.f32(s.strain); hs.f32(s.air); hs.u8(s.mist); }
        if (s.span > 0) { hs.f32(s.span); hs.f32(s.open.x); hs.f32(s.open.y); hs.f32(s.open.z); hs.f32(s.torn); hs.f32(s.wide.x); hs.f32(s.wide.y); hs.f32(s.wide.z); hs.f32(s.source.x); hs.f32(s.source.y); hs.f32(s.source.z); hs.f32(s.stretch.x); hs.f32(s.stretch.y); hs.f32(s.stretch.z); }
        if (s.fine > 0) { hs.f32(s.fine); hs.f32(s.spread); hs.f32(s.loose); } }
    for (const CrestEvent& s : d.crests) { hs.i32(s.units); hs.f32(float(s.position.x)); hs.f32(float(s.position.y)); hs.f32(float(s.position.z)); hs.f32(s.velocity.x); hs.f32(s.velocity.z); }
    if (d.middle.x != d.desc.origin.x || d.middle.z != d.desc.origin.z) { hs.f32(float(d.middle.x)); hs.f32(float(d.middle.z)); }
    for (const Data::Source& s : d.sources) { hs.f32(s.rate); hs.f32(float(s.owed)); }
    if (!d.air.empty()) { hs.f32(d.airOwed); hs.i32(d.airTurn); }
    for (size_t k = 0; k < d.vessels.size(); ++k) {
        const Vessel& v = d.vessels[k];
        const Data::Hold& o = d.holds[k];
        hs.u8(v.alive); hs.u64(uint64_t(v.units)); hs.f32(v.foam);
        for (Vec3 q : {v.normal, o.swing, o.drift, o.v, o.gotP, o.gotL}) { hs.f32(q.x); hs.f32(q.y); hs.f32(q.z); }
        for (int64_t q : o.owed) hs.u64(uint64_t(q));
        for (int64_t q : o.swash.c) hs.u64(uint64_t(q));
        for (float q : o.swash.u) hs.f32(q);
        for (float q : o.swash.w) hs.f32(q);
        hs.u8(o.swash.tipped); hs.i32(std::min(o.swash.calm, 31));
    }
    if (d.tub.vessel >= 0) {
        hs.i32(d.tub.vessel); hs.u8(d.tub.on);
        if (d.tub.on) { hs.u64(uint64_t(d.tub.pocket)); hs.i32(d.tub.calm); hs.u64(d.tub.water[0].stateHash()); }
    }
    if (!d.air.empty())
        for (int j = 0; j < d.nz; ++j)
            for (int i = 0; i < d.nx; ++i) { const size_t c = d.at(i, j); hs.i32(d.air[c]); hs.f32(d.foam[c]); hs.f32(d.seen[c]); }
    return hs.value();
}
void WaterSurface::registerProperties(PropertyRegistry& reg, const std::string& prefix) {
    using O = PropOrigin;
    auto number = [&](const char* name, float* f, const char* units, double lo, double hi, const char* text, O origin) { reg.addFloat(prefix + name, f, units, lo, hi, text, origin); };
    auto flag = [&](const char* name, bool* f, const char* text) {
        Property q;
        q.path = prefix + name; q.type = PropType::Bool; q.units = "1"; q.min = 0; q.max = 1; q.def = *f ? 1 : 0;
        q.description = text;
        q.get = [f] { return *f ? 1.0 : 0.0; };
        q.set = [f](double v) { *f = v != 0; };
        reg.add(std::move(q));
    };
    number("gravity", &params.gravity, "m/s^2", 0, 100, "Gravity that levels the water", O::Measured);
    number("density", &params.density, "kg/m^3", 1, 20000, "Density: fresh water 1000, sea 1025", O::Measured);
    number("flow/bedFriction", &params.bedFriction, "1", 0, 1, "Quadratic friction on the ground", O::Tuned);
    number("flow/damping", &params.damping, "1/s", 0, 10, "Damping of all motion", O::Tuned);
    number("flow/calm", &params.calmFlow, "m^2/s", 0, 1, "Tiles with less flow fall asleep", O::Tuned);
    flag("flow/dispersion", &params.dispersion, "Short waves on deep water run at their own speed");
    number("quality", &params.quality, "1", 0, 1, "1: everything; below 0.5 the grid steps every second call; below 0.2 no dispersion", O::Tuned);
    number("bodies/formDrag", &params.formDrag, "1", 0, 10, "Share of the textbook form drag", O::Tuned);
    number("bodies/bowWave", &params.bowWave, "1", 0, 1, "Share of the displaced water that goes round a fast body as a wave", O::Tuned);
    number("bodies/skinFriction", &params.skinFriction, "1", 0, 1, "Friction coefficient of wet surfaces", O::Measured);
    number("bodies/addedMass", &params.addedMass, "1", 0, 4, "Share of the textbook added mass", O::Tuned);
    flag("bodies/pushWater", &params.pushWater, "Bodies displace and move the water");
    flag("splash/on", &params.splashes, "Cavity jets and drops");
    number("splash/jetSpeed", &params.jetSpeed, "1", 0, 10, "Tip of the jet / speed of the closing cavity; 2.5 .. 3.5 measured", O::Measured);
    number("splash/jetEnergy", &params.jetEnergy, "1", 0, 1, "Share of the energy of the cavity that the jet gets", O::Tuned);
    number("splash/crown", &params.crown, "1", 0, 10, "Amount of water in the first splash", O::Tuned);
    number("splash/bowSpray", &params.bowSpray, "1", 0, 1, "Share of the power of its drag with which a fast body throws up drops", O::Tuned);
    flag("break/on", &params.breaking, "Fronts steeper than break/slope slide down; fast crests throw water forward");
    number("break/slope", &params.breakSlope, "1", 0.1, 10, "Steepest front between two cells; 0.58: 30 degrees", O::Measured);
    number("break/throw", &params.crestThrow, "1", 0, 1, "Share of the surplus of a fast crest that is thrown", O::Tuned);
    number("splash/dropDrag", &params.dropDrag, "1", 0, 10, "Drag coefficient of drops in air", O::Measured);
    flag("drops/live", &params.livingSpray, "Drops collide with bodies, hold together, break up and bring their momentum back");
    number("drops/wallDrag", &params.dropWallDrag, "1", 0, 1, "Quadratic friction of water that runs over a body", O::Tuned);
    number("drops/cohesion", &params.dropCohesion, "m/s^2", 0, 100, "Pull between neighbouring drops", O::Tuned);
    number("drops/breakup", &params.dropBreakup, "1", 0, 10, "How fast wind tears large drops; 1: as measured", O::Measured);
    number("drops/landingBlow", &params.landingBlow, "1", 0, 1, "Share of the fall of a drop that is a blow on the surface", O::Tuned);
    flag("air/on", &params.air, "Bubbles in the water, foam on it, wet ground: for pictures, the flow does not feel them");
    number("air/share", &params.airShare, "1", 0, 1, "Share of the energy lost in a breaking front that drags bubbles down", O::Tuned);
    number("air/bubbleSpeed", &params.bubbleSpeed, "m/s", 0, 1, "Rise of bubbles; 0.25 .. 0.29 measured for 2.5 .. 4 mm", O::Measured);
    number("air/fineBubbles", &params.fineBubbles, "1", 0, 1, "The thin rest of a cloud rises with this share of the speed", O::Tuned);
    number("air/foamLife", &params.foamLife, "s", 0, 60, "Closed foam falls apart into bubbles", O::Tuned);
    number("air/bubbleLife", &params.bubbleLife, "s", 0, 120, "Life of single bubbles: fresh water 1 .. 3, sea water 5 .. 15", O::Tuned);
    number("air/dryingTime", &params.dryingTime, "s", 0, 3600, "Drying of ground that was under water", O::Tuned);
    {
        Property q;
        q.path = prefix + "flow/maxSubsteps"; q.type = PropType::Int; q.units = "1"; q.min = 1; q.max = 16; q.def = params.maxSubsteps;
        q.description = "Most steps of the grid per call";
        q.get = [this] { return double(params.maxSubsteps); };
        q.set = [this](double v) { params.maxSubsteps = int(v); };
        reg.add(std::move(q));
    }
    reg.addReadOnly(prefix + "volume", PropType::Float, "m^3", "Water in the grid and in the air", [this] { return volume(); }, false);
    reg.addReadOnly(prefix + "awakeTiles", PropType::Int, "1", "Tiles that were worked on", [this] { return double(stats().awakeTiles); }, false);
}

}  // namespace d3::phys::dim3
