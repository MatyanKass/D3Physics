// D3 Physics 3D: air in the water, foam on it, wet ground. Part of WaterSurface; see WaterParams::air.
//
// Birth. Where water runs into slower water a height field makes a step (bore, hydraulic jump, the lip of a
// run-up). Mass and momentum across it demand a loss of g (h2 - h1)^3 / (4 h1 h2) per kilogram; for a step
// that is not huge this is h dv^3 / 4 per metre of front and unit density, with dv the jump of the velocity and
// h dv ~ sqrt(g h) (h2 - h1). A quarter of it, say, drags bubbles down against buoyancy, to the height of the
// step: that gives the volume of air. dv is taken over three cells, about as wide as the scheme draws a front.
// Below dv = 0.3 sqrt(g h) (depths 1 : 1.35) a bore is a smooth train of waves and takes no air along.
// Other births: bodies that tear through the surface (power of their drag), cavities that close, drops that land.
//
// Rise. In stirred water air leaves at (void fraction) * (rise speed): the time is depth / rise speed. Bubbles
// of 2.5 .. 4 mm rise with 25 .. 29 cm/s: Anguelova & Huq 2017, https://publicutility.ceoe.udel.edu/envfluids/assets/pdf/2017jmse.pdf
// The large ones go first; what stays is fine and slow.
//
// Foam. The breaking front itself is white. What comes up and does not burst at once covers what is still open of the surface, one layer of bubbles deep. Thick foam falls apart fast, single
// bubbles stay: dF/dt = -F / bubbles - F^2 / foam. (Life of single bubbles 0.4 .. 35 s in the same paper.) That foam
// goes with the flow of the water is after Chentanez & Mueller 2010, https://matthias-research.github.io/pages/publications/hfFluid.pdf
//
// Air is counted in whole units of 2^-24 m, so born = risen + gone + there, to the last one.
#include <algorithm>
#include <cmath>

#include "d3/core/simd.h"
#include "water3d_impl.h"

namespace d3::phys::dim3 {

using namespace simd;

namespace {
constexpr float kFill = 0.3f;         // no more air than this share of the layer
constexpr float kFoamLayer = 0.002f;  // m of air under a square metre of closed foam: 2/3 of a 3 mm bubble
constexpr float kLasting = 0.2f;      // of the bubbles that come up; the others burst at once (tuned)
constexpr float kRoller = 0.12f;      // s in which the roller of a breaking front closes the surface over itself (tuned)
constexpr float kNever = -1e9f;       // s
inline F4 trunced(F4 a) { return tofloat(trunc(a)); }
inline float hmax(F4 a) { alignas(16) float t[4]; store(t, a); return maxf(maxf(t[0], t[1]), maxf(t[2], t[3])); }
enum : uint8_t { kHas = 1, kWest = 2, kEast = 4, kNorth = 8, kSouth = 16, kAll = 31 };  // of a tile: where there is air or foam
constexpr float kSlow = 0.15f;        // m/s: in tiles that are slower nothing is born
}  // namespace

float WaterSurface::Data::airLayer() const { return std::min(1.0f, 6 * dx); }

void WaterSurface::Data::airOn(bool on) {
    if (on == !air.empty()) return;
    const size_t n = on ? h.size() : 0, t = on ? active.size() : 0;
    std::vector<int32_t>(n, 0).swap(air);
    std::vector<float>(n, 0.0f).swap(foam);
    std::vector<float>(n, kNever).swap(seen);
    std::vector<uint8_t>(t, 0).swap(airy);
    std::vector<int64_t>(t * 2, 0).swap(airSums);
    std::vector<int32_t>(on ? edgeH.size() : 0, 0).swap(edgeAir);
    std::vector<float>(on ? edgeH.size() : 0, 0.0f).swap(edgeFoam);
    std::vector<Run>().swap(airRuns);
    airRuns.reserve(t);
    airBorn = airRisen = airGone = 0;
    airOwed = 0;
}

// The wake of a hull is churned in clumps, not evenly over the breadth of the hull: 0 .. 1 per cell, smooth over three to six cells,
// repeats after 48. Only for what is under and behind a body; the mean is about a half.
namespace {
struct Clumps {
    static constexpr int kN = 48;
    float a[kN][kN];
    Clumps() {
        const auto lay = [](int i, int j, int cell, uint64_t seed) {
            const int n = kN / cell, x = i / cell, y = j / cell;
            const float fx = float(i % cell) / float(cell), fy = float(j % cell) / float(cell), sx = fx * fx * (3 - 2 * fx), sy = fy * fy * (3 - 2 * fy);
            const auto at = [&](int p, int q) { return noise01(uint64_t((p % n) + n * (q % n)), seed); };
            return (at(x, y) * (1 - sx) + at(x + 1, y) * sx) * (1 - sy) + (at(x, y + 1) * (1 - sx) + at(x + 1, y + 1) * sx) * sy;
        };
        for (int j = 0; j < kN; ++j) for (int i = 0; i < kN; ++i) {
            const float t = clampf((0.65f * lay(i, j, 6, 3) + 0.35f * lay(i, j, 3, 4) - 0.36f) / 0.28f, 0, 1);
            a[j][i] = t * t * (3 - 2 * t);
        }
    }
};
const Clumps& clumps() { static const Clumps c; return c; }
}  // namespace
float WaterSurface::Data::churned(int i, int j) const { return clumps().a[(j + int(steps / 24)) % Clumps::kN][i % Clumps::kN]; }

int64_t WaterSurface::Data::giveAir(int i, int j, int64_t units, float fill) {
    const size_t c = at(i, j);
    if (air.empty() || h[c] <= 0 || units <= 0) return 0;
    const int64_t room = int64_t(fill * kFill * minf(float(h[c]) * kMetre, airLayer()) * kAirUnits) - air[c];
    const int64_t v = std::min(units, room);
    if (v <= 0) return 0;
    air[c] += int32_t(v);
    airBorn += v;
    airy[size_t(j / kTile) * size_t(tx) + size_t(i / kTile)] = kAll;
    return v;
}

void WaterSurface::Data::giveAirAround(double x, double z, float radius, float volume) {
    if (air.empty() || !(volume > 0) || !std::isfinite(volume) || !std::isfinite(x) || !std::isfinite(z) || !std::isfinite(radius)) return;
    const double r = std::max(double(radius), 0.75 * double(dx));
    const auto cell = [&](double from, int n) { return int(std::clamp(std::floor(from / double(dx)), 0.0, double(n - 1))); };
    const int i0 = cell(x - r - left(), nx), i1 = cell(x + r - left(), nx), j0 = cell(z - r - top(), nz), j1 = cell(z + r - top(), nz);
    const auto weight = [&](int i, int j) {
        const double a = left() + (double(i) + 0.5) * double(dx) - x, b2 = top() + (double(j) + 0.5) * double(dx) - z;
        return 1.0f - float((a * a + b2 * b2) / (r * r));
    };
    float kept[64], sum = 0;   // the weights of a drop fit, those of a large patch are found twice
    const bool fits = (i1 - i0 + 1) * (j1 - j0 + 1) <= 64;
    for (int j = j0, q = 0; j <= j1; ++j)
        for (int i = i0; i <= i1; ++i) {
            const float s = weight(i, j);
            if (fits) kept[q++] = s;
            if (s > 0) sum += s;
        }
    for (int j = j0, q = 0; j <= j1; ++j)
        for (int i = i0; i <= i1; ++i) {
            const float s = fits ? kept[q++] : weight(i, j);
            if (s > 0) giveAir(i, j, int64_t(std::min(1e9, double(volume) * double(s / sum) / (double(dx) * double(dx)) * double(kAirUnits))));
        }
}

// Tiles with air or foam, their neighbours on the sides where it reaches the rim, and those where some may be born.
void WaterSurface::Data::findAirRuns() {
    airRuns.clear();
    for (int z = 0; z < tz; ++z) {
        int from = -1;
        for (int x = 0; x <= tx; ++x) {
            bool on = false;
            if (x < tx) {
                const size_t t = size_t(z * tx + x);
                on = process[t] && speed[t] > kSlow;
                for (int q = std::max(0, z - 1); !on && q <= std::min(tz - 1, z + 1); ++q)
                    for (int k = std::max(0, x - 1); k <= std::min(tx - 1, x + 1); ++k) {
                        const int side = kHas | (k < x ? kEast : k > x ? kWest : 0) | (q < z ? kSouth : q > z ? kNorth : 0);
                        on = on || (airy[size_t(q * tx + k)] & side) == side;
                    }
            }
            if (on && from < 0) from = x;
            if (!on && from >= 0) { airRuns.push_back({z, from, x}); from = -1; }
        }
    }
}

// Courant number of a face: at most 1, and no cell gives more than it has when it flows out on both sides.
D3_INLINE F4 courant(F4 c, F4 before, F4 after) {
    const F4 half = splat(0.5f), one = splat(1);
    return max(min(c, max(half, one + min(before, zero()))), -max(half, one - max(after, zero())));
}


// Along x, in place.
void WaterSurface::Data::airAlong(const Run& r, float* s, float dt) {
    int32_t* fa = reinterpret_cast<int32_t*>(s + 4);
    float* ff = s + stride + 8;
    const F4 k = splat(dt / dx), nil = zero(), thin = splat(200.0f * 0.5f * kMetre), one = splat(1);
    const int x0 = r.x0 * kTile, x1 = r.x1 * kTile;
    for (int j = r.row * kTile; j < (r.row + 1) * kTile; ++j) {
        const size_t c = at(0, j);
        const float* ur = u.data() + c;
        const int32_t* hr = h.data() + c;
        int32_t* a = air.data() + c;
        float* f = foam.data() + c;
        fa[x0 - 1] = 0; ff[x0 - 1] = 0;
        for (int i = x0; i < x1; i += 4) {
            const F4 v = courant(loadu(ur + i) * k, loadu(ur + i - 1) * k, loadu(ur + i + 1) * k);
            const M4 on = v > nil;
            istoreu(fa + i, trunc(v * select(on, tofloat(iloadu(a + i)), tofloat(iloadu(a + i + 1)))));
            // foam on a film of a few millimetres sticks to the ground: the line a wave leaves behind
            const F4 deep = min(one, thin * (tofloat(iloadu(hr + i)) + tofloat(iloadu(hr + i + 1))));
            storeu(ff + i, v * deep * select(on, loadu(f + i), loadu(f + i + 1)));
        }
        // the tiles at the ends of a run are empty, only the edge of the grid could lose something
        if (x1 == nx) { fa[x1 - 1] = 0; ff[x1 - 1] = 0; }
        for (int i = x0; i < x1; i += 4) {
            istoreu(a + i, iloadu(a + i) + (iloadu(fa + i - 1) - iloadu(fa + i)));
            storeu(f + i, loadu(f + i) + (loadu(ff + i - 1) - loadu(ff + i)));
        }
    }
}

// Along z, then birth, rise and decay.
void WaterSurface::Data::airAcross(const Run& r, float* s, const WaterParams& p, float dt) {
    int32_t* fa = reinterpret_cast<int32_t*>(s + 4);
    float* ff = s + stride + 8;
    const int x0 = r.x0 * kTile, x1 = r.x1 * kTile, j0 = r.row * kTile, j1 = j0 + kTile;
    const float g = maxf(p.gravity, 0.01f);
    const F4 k = splat(dt / dx), half = splat(0.5f), nil = zero(), one = splat(1), thin = splat(200.0f * 0.5f * kMetre), metre = splat(kMetre);
    const F4 layer = splat(airLayer()), smooth = splat(0.09f * g), least = splat(0.12f), birth = splat(p.airShare * dt / (12 * dx) / std::sqrt(g) * kAirUnits), full = splat(kFill * kAirUnits);
    const F4 tiny = splat(1e-3f), fine = splat(p.fineBubbles * p.bubbleSpeed * dt), coarse = splat((1 - p.fineBubbles) * p.bubbleSpeed * dt), dense = splat(0.005f * kAirUnits), up9 = splat(0.99999f), speck = splat(1e-4f), roller = splat(dt / kRoller), steep = splat(2.0f);
    const F4 cover = splat(kLasting / (kAirUnits * kFoamLayer)), slow = splat(dt / maxf(p.bubbleLife, 1e-3f)), fast = splat(dt / maxf(p.foamLife, 1e-3f)), brisk = splat(1.0f / 0.3f), calm = splat(0.4f), stir = splat(0.6f);
    auto faces = [&](const float* wr, const float* before, const float* after, const int32_t* h0, const int32_t* h1, const int32_t* a0, const int32_t* a1, const float* f0, const float* f1, int i, I4& oa, F4& of) {
        const F4 v = courant(loadu(wr + i) * k, loadu(before + i) * k, loadu(after + i) * k);
        const M4 on = v > nil;
        oa = trunc(v * select(on, tofloat(iloadu(a0 + i)), tofloat(iloadu(a1 + i))));
        of = v * min(one, thin * (tofloat(iloadu(h0 + i)) + tofloat(iloadu(h1 + i)))) * select(on, loadu(f0 + i), loadu(f1 + i));
    };
    auto edge = [&](auto& edges, int row, int side) { return edges.data() + (size_t(row + 1) * 2 + size_t(side)) * size_t(stride) + 4; };
    {
        const size_t c = at(0, j0), b0 = at(0, j0 - 1);
        const int32_t* aBelow = edge(edgeAir, r.row - 1, 1);
        const float* fBelow = edge(edgeFoam, r.row - 1, 1);
        for (int i = x0; i < x1; i += 4) { I4 oa; F4 of; faces(w.data() + b0, w.data() + at(0, std::max(-1, j0 - 2)), w.data() + c, h.data() + b0, h.data() + c, aBelow, air.data() + c, fBelow, foam.data() + c, i, oa, of); istoreu(fa + i, oa); storeu(ff + i, of); }
    }
    int64_t* sums = airSums.data() + size_t(r.row) * size_t(tx) * 2;
    uint8_t* flags = airy.data() + size_t(r.row) * size_t(tx);
    const bool loaded = rowLoaded[size_t(r.row)] != 0;
    const Clumps& patchy = clumps();
    for (int t = r.x0; t < r.x1; ++t) { sums[2 * t] = sums[2 * t + 1] = 0; flags[t] = 0; }
    for (int j = j0; j < j1; ++j) {
        const size_t c = at(0, j), up = at(0, j + 1);
        const float *ur = u.data() + c, *wr = w.data() + c, *wBack = w.data() + at(0, std::max(-1, j - 2)), *wAhead = w.data() + up;
        const int32_t *hr = h.data() + c, *aNext = j + 1 < j1 ? air.data() + up : edge(edgeAir, r.row + 1, 0);
        const float* fNext = j + 1 < j1 ? foam.data() + up : edge(edgeFoam, r.row + 1, 0);
        int32_t* a = air.data() + c;
        float* f = foam.data() + c;
        for (int t = r.x0; t < r.x1; ++t) {
            I4 born = iset1(0), risen = iset1(0), there = iset1(0);
            F4 most = nil;
            const bool stirred = speed[size_t(r.row) * size_t(tx) + size_t(t)] > kSlow;
            for (int i = t * kTile; i < (t + 1) * kTile; i += 4) {
                I4 oa; F4 of;
                faces(wr, w.data() + at(0, j - 1), w.data() + up, hr, h.data() + up, a, aNext, f, fNext, i, oa, of);
                I4 A = iloadu(a + i) + (iloadu(fa + i) - oa);
                F4 F = loadu(f + i) + (loadu(ff + i) - of);
                istoreu(fa + i, oa); storeu(ff + i, of);
                F4 af = tofloat(A), more = nil, gain = nil, front = nil;
                const F4 depth = tofloat(iloadu(hr + i)) * metre, L = min(depth, layer);
                if (stirred) {
                    const F4 du = max(nil, loadu(ur + i - 2) - loadu(ur + i + 1)), dw = max(nil, loadu(wBack + i) - loadu(wAhead + i));
                    const F4 all = du * du + dw * dw, jump2 = loaded ? all * (one - loadu(stands.data() + c + i)) : all, over = jump2 - smooth * L - least;
                    more = min(jump2, over + over);  // nothing below the limit, all of it from twice the limit on
                    if (bits(more > nil) != 0) {
                        F4 part = one;
                        if (loaded) { const float* q = patchy.a[(j + int(steps / 24)) % Clumps::kN]; const int m = i % Clumps::kN; part = loadu(q + m); }
                        front = min(one, max(nil, over) * steep) * roller;
                        if (loaded) front = min(front, max(nil, part - F));   // it stays seconds under a long hull: the clumps are what it can fill
                        const I4 b1 = trunc(max(nil, min(max(nil, more) * birth * sqrt(L), full * part * L - af)));
                        A = A + b1; born = born + b1; af = tofloat(A);
                    }
                }
                if (bits(af > nil) != 0) {
                    // with N = speed * dt and D = depth: x = N / D, share 1 - exp(-x), nearly x / (1 + x / 2)
                    const F4 D = max(L, tiny), N = fine + coarse * af / (af + dense * D), share = min(one, N / (D + half * N));
                    // rounded up, so that the last unit leaves, too; all of it from dry ground
                    const F4 up1 = select(depth > nil, trunced(af * share + up9), af);
                    const I4 out = trunc(min(max(up1, af - full * D), af));
                    A = A - out;
                    istoreu(a + i, A);
                    risen = risen + out; there = there + A;
                    gain = tofloat(out) * cover;
                } else istoreu(a + i, A);
                gain = gain + front;
                if (bits(F + gain > nil) != 0) {
                    const F4 pace = calm + stir * min(one, (abs(loadu(ur + i)) + abs(loadu(wr + i))) * brisk);
                    F = min(one, F * max(nil, one - pace * (slow + fast * F)) + gain * max(nil, one - F));
                    F = maskz(F > speck, F);  // what upwinding smears out would end in denormals, which are slow
                    most = max(most, F);
                }
                storeu(f + i, F);
            }
            int32_t q[4], sum = 0;
            istoreu(q, born); sums[2 * t] += int64_t(q[0]) + q[1] + q[2] + q[3];
            istoreu(q, risen); sums[2 * t + 1] += int64_t(q[0]) + q[1] + q[2] + q[3];
            istoreu(q, there); sum = (q[0] | q[1]) | (q[2] | q[3]);
            if (sum != 0 || hmax(most) > 0.012f) flags[t] = kHas;
        }
    }
    for (int t = r.x0; t < r.x1; ++t) {
        if (!flags[t]) { for (int j = j0; j < j1; ++j) std::fill_n(foam.data() + at(t * kTile, j), kTile, 0.0f); continue; }
        // which neighbours could get something in the next step
        const auto any = [&](int i, int j) { const size_t c = at(i, j); return air[c] != 0 || foam[c] != 0; };
        const int i0 = t * kTile, i1 = i0 + kTile - 1;
        bool w0 = false, w1 = false, n0 = false, n1 = false;
        for (int q = 0; q < kTile; ++q) { w0 = w0 || any(i0, j0 + q); w1 = w1 || any(i1, j0 + q); n0 = n0 || any(i0 + q, j0); n1 = n1 || any(i0 + q, j1 - 1); }
        flags[t] = uint8_t(kHas | (w0 ? kWest : 0) | (w1 ? kEast : 0) | (n0 ? kNorth : 0) | (n1 ? kSouth : 0));
    }
}

// Every third step of the grid is enough where nothing crosses more than a cell in that time, else every step. A few fast
// tiles do not count: what is faster than a cell per pass (2.5 m/s with cells of 12.5 cm) leaves its foam a little behind.
void WaterSurface::Data::airSteps(const WaterParams& p) {
    airOwed += owed;
    findAirRuns();
    const float limit = dx / (airOwed + owed);
    int all = 0, fast = 0;
    for (const Run& r : airRuns) for (int t = r.x0; t < r.x1; ++t) { ++all; fast += speed[size_t(r.row * tx + t)] > limit; }
    if (airOwed < 2.5f * owed && fast * 8 <= all) return;
    airStep(p, airOwed);
    airOwed = 0;
}

void WaterSurface::Data::airStep(const WaterParams& p, float dt) {
    Jobs& pool = *jobs;
    const size_t need = size_t(stride) * 26;
    if (scratch.size() < size_t(pool.threads())) scratch.resize(size_t(pool.threads()));
    for (auto& s : scratch) if (s.size() < need) s.resize(need);
    airTurn ^= 1;
    // when the ground was last under water: every other row at a time
    const F4 now = splat(float(time)), nil = zero();
    for (const Run& r : runs)
        for (int j = r.row * kTile + airTurn; j < (r.row + 1) * kTile; j += 2) {
            const size_t c = at(0, j);
            for (int i = r.x0 * kTile; i < r.x1 * kTile; i += 4) storeu(seen.data() + c + size_t(i), select(tofloat(iloadu(h.data() + c + size_t(i))) > nil, now, loadu(seen.data() + c + size_t(i))));
        }
    if (airRuns.empty()) return;
    const int count = int(airRuns.size());
    auto each = [&](const char* what, auto&& fn) { pool.chunks(count, 1, [&](int, int from, int to, int worker) { for (int q = from; q < to; ++q) fn(airRuns[size_t(q)], scratch[size_t(worker)].data()); }, what); };
    each("foam: along", [&](const Run& r, float* s) { airAlong(r, s, dt); });
    auto save = [&](const auto& grid, auto& edges) {
        for (const Run& r : airRuns)
            for (int side = 0; side < 2; ++side)
                std::copy_n(grid.data() + at(r.x0 * kTile, r.row * kTile + side * (kTile - 1)), (r.x1 - r.x0) * kTile, edges.data() + (size_t(r.row + 1) * 2 + size_t(side)) * size_t(stride) + 4 + size_t(r.x0 * kTile));
    };
    std::fill(edgeAir.begin(), edgeAir.end(), 0);
    std::fill(edgeFoam.begin(), edgeFoam.end(), 0.0f);
    save(air, edgeAir);
    save(foam, edgeFoam);
    each("foam: across", [&](const Run& r, float* s) { airAcross(r, s, p, dt); });
    for (const Run& r : airRuns) for (int t = r.x0; t < r.x1; ++t) { airBorn += airSums[size_t(r.row * tx + t) * 2]; airRisen += airSums[size_t(r.row * tx + t) * 2 + 1]; }
}

// ---------------------------------------------------------------- public side

float WaterSurface::air(int i, int j) const { return d_->air.empty() || i < 0 || j < 0 || i >= d_->nx || j >= d_->nz ? 0.0f : float(d_->air[d_->at(i, j)]) / kAirUnits; }
float WaterSurface::foam(int i, int j) const { return d_->foam.empty() || i < 0 || j < 0 || i >= d_->nx || j >= d_->nz ? 0.0f : d_->foam[d_->at(i, j)]; }
float WaterSurface::wetness(int i, int j) const {
    const Data& d = *d_;
    if (d.seen.empty() || i < 0 || j < 0 || i >= d.nx || j >= d.nz) return 0;
    const size_t c = d.at(i, j);
    return d.h[c] > 0 ? 1.0f : maxf(0.0f, 1.0f - (float(d.time) - d.seen[c]) / maxf(params.dryingTime, 1e-3f));
}
void WaterSurface::addAir(double x, double z, float radius, float cubicMetres) { d_->giveAirAround(x, z, radius, cubicMetres); }
WaterSurface::AirBalance WaterSurface::airBalance() const {
    const Data& d = *d_;
    AirBalance b;
    b.unit = double(d.dx) * double(d.dx) / double(kAirUnits);
    b.born = d.airBorn; b.risen = d.airRisen; b.gone = d.airGone;
    for (const int32_t v : d.air) b.there += v;
    return b;
}
void WaterSurface::copyLook(std::vector<float>& out) const {
    const Data& d = *d_;
    out.resize(size_t(d.nx) * size_t(d.nz) * 3);
    if (d.air.empty()) { std::fill(out.begin(), out.end(), 0.0f); return; }
    const float dry = 1.0f / maxf(params.dryingTime, 1e-3f), now = float(d.time);
    float* o = out.data();
    for (int j = 0; j < d.nz; ++j) {
        const size_t c = d.at(0, j);
        for (size_t i = c; i < c + size_t(d.nx); ++i, o += 3) {
            o[0] = float(d.air[i]) / kAirUnits;
            o[1] = d.foam[i];
            o[2] = d.h[i] > 0 ? 1.0f : maxf(0.0f, 1.0f - (now - d.seen[i]) * dry);
        }
    }
}
void WaterSurface::flowRows(float* out, int j0, int j1) const {
    const Data& d = *d_;
    const F4 unit = splat(kMetre), half = splat(0.5f), nil = zero();
    for (int j = std::max(0, j0); j < std::min(d.nz, j1); ++j) {
        float* o = out + size_t(j) * size_t(d.nx) * 4;
        const size_t c0 = d.at(0, j);
        for (size_t i = c0; i < c0 + size_t(d.nx); i += 4, o += 16) {
            const I4 h = iloadu(d.h.data() + i);
            const F4 water = tofloat(h), top = tofloat(iloadu(d.b.data() + i) + h) * unit;
            const M4 wet = water > nil;
            F4 y = top + loadu(d.disp.data() + i), deep = max(nil, (water * unit - top) + y);
            F4 u = maskz(wet, half * (loadu(d.u.data() + i) + loadu(d.u.data() + i - 1))), w = maskz(wet, half * (loadu(d.w.data() + i) + loadu(d.w.data() + i - size_t(d.stride))));
            transpose(y, deep, u, w);
            storeu(o, y); storeu(o + 4, deep); storeu(o + 8, u); storeu(o + 12, w);
        }
    }
}
void WaterSurface::flowBodies(float* out) const {
    const Data& d = *d_;
    d.drawnBodies(out, 4);
    for (const Data::Floater& f : d.floaters) {
        if (!(f.hump.head > 0 && f.hump.near > 0)) continue;
        const Data::Box box = d.boxOf(f.hump);
        for (int j = box.j0; j <= box.j1; ++j) for (int i = box.i0; i <= box.i1; ++i) {
            const size_t c = d.at(i, j);
            float* o = out + (size_t(j) * size_t(d.nx) + size_t(i)) * 4;
            o[1] = maxf(0.0f, (float(d.h[c]) * kMetre - d.surfaceUnits(c)) + o[0]);
        }
    }
}
void WaterSurface::copyFlow(std::vector<float>& out) const {
    out.resize(size_t(d_->nx) * size_t(d_->nz) * 4);
    flowRows(out.data(), 0, d_->nz);
    flowBodies(out.data());
}
void WaterSurface::lookRows(uint8_t* out, int j0, int j1) const {
    const Data& d = *d_;
    const size_t row = size_t(d.nx) * 4;
    const F4 nil = zero(), one = splat(1), all = splat(255), half = splat(0.5f), dry = splat(1.0f / maxf(params.dryingTime, 1e-3f)), now = splat(float(d.time)), four = splat(4 / kAirUnits);
    for (int j = std::max(0, j0); j < std::min(d.nz, j1); ++j) {
        uint8_t* o = out + size_t(j) * row;
        if (d.air.empty()) { std::fill_n(o, row, uint8_t(0)); continue; }
        const size_t c0 = d.at(0, j);
        for (size_t i = c0; i < c0 + size_t(d.nx); i += 4, o += 16) {
            const F4 air = min(all, sqrt(tofloat(iloadu(d.air.data() + i)) * four) * all + half), foam = loadu(d.foam.data() + i) * all + half;
            const F4 wet = select(tofloat(iloadu(d.h.data() + i)) > nil, one, max(nil, one - (now - loadu(d.seen.data() + i)) * dry)) * all + half;
            int32_t v[4];   // whole numbers below 2^24: exact as a float
            istoreu(v, trunc(tofloat(trunc(air)) + tofloat(trunc(foam)) * splat(256) + tofloat(trunc(wet)) * splat(65536)));
            for (int k = 0; k < 4; ++k) { o[4 * k] = uint8_t(v[k]); o[4 * k + 1] = uint8_t(v[k] >> 8); o[4 * k + 2] = uint8_t(v[k] >> 16); o[4 * k + 3] = 0; }
        }
    }
}

}  // namespace d3::phys::dim3
