// D3 Physics 3D: LiquidZone, a Liquid with open sides in a WaterSurface.
//
// Two overlapping domains lead each other. In the rim the liquid relaxes to the height field, like the sponge layers of
// wave tanks; in the core the height field is overwritten with the columns of the liquid. Both see a wave at once, so
// little is left to be reflected.
#include "d3/physics/d3/liquidzone3d.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstring>

#include "d3/core/detmath.h"
#include "d3/core/hash.h"
#include "liquid3d_impl.h"
#include "water3d_impl.h"
#include "world_impl.h"

namespace d3::phys::dim3 {

using namespace liq;

// ---------------------------------------------------------------- the liquid's side of it

void Liquid::Data::openRim(int width) {
    rim.on = true;
    rim.width = std::max(width, 3);
    const size_t n = size_t(sx) * size_t(sz);
    for (auto* v : {&rim.level, &rim.bed, &rim.u, &rim.w, &rim.rise, &rim.bendU, &rim.bendW, &rim.lead}) v->assign(n, 0.0f);
    for (int k = 0; k < sz; ++k)
        for (int i = 0; i < sx; ++i) {
            const int e = std::min(std::min(i - kPad, kPad + nx - 1 - i), std::min(k - kPad, kPad + nz - 1 - k));  // cells to the side
            if (e >= rim.width) continue;
            const float s = clampf(float(rim.width - e) / float(rim.width - 1), 0.0f, 1.0f);
            rim.lead[size_t(i + sx * k)] = e < 2 ? 1.0f : rim.hold * s * s;
        }
    rim.held.assign(cells(), 0);
    for (int c = 0; c < int(cells()); ++c) {
        const int i = c % sx, k = c / (sx * sy);
        rim.held[size_t(c)] = i < kPad + 2 || i >= kPad + nx - 2 || k < kPad + 2 || k >= kPad + nz - 2;
    }
    bakeGround();
}

// The flow of the height field at height y (cells). Below a wave with wave number k, u ~ cosh(k y) and the rise ~ sinh(k y);
// the height field knows the mean of u over the depth and the rise of the surface. K = (k depth)^2, up to 12.
namespace {
inline float sinh1(float K) { return 1 + K * (1.0f / 6 + K * (1.0f / 120 + K * (1.0f / 5040 + K * (1.0f / 362880)))); }  // sinh(sqrt K) / sqrt K
}
void Liquid::Data::rimUnder() {
    const size_t n = rim.level.size();
    rim.under.resize(3 * n);
    jobs->range(int(n), 2048, [&](int b, int e, int) {
        for (size_t o = size_t(b); o < size_t(e); ++o) {
            if (rim.lead[o] <= 0) continue;
            rim.under[3 * o] = sinh1(rim.bendU[o]);
            rim.under[3 * o + 1] = sinh1(minf(rim.bendU[o] + rim.bendW[o], 12.0f));
            rim.under[3 * o + 2] = sinh1(rim.bendW[o]);
        }
    }, "liquid zone.rimUnder");
}
Vec3 Liquid::Data::rimFlow(size_t o, float y) const {
    const float depth = maxf(rim.level[o] - rim.bed[o], 0.5f), s = clampf((y - rim.bed[o]) / depth, 0.0f, 1.0f), s2 = s * s;
    const auto cosh1 = [](float K) { return 1 + K * (1.0f / 2 + K * (1.0f / 24 + K * (1.0f / 720 + K * (1.0f / 40320)))); };          // cosh(sqrt K)
    const float U = rim.bendU[o], W = rim.bendW[o], both = minf(U + W, 12.0f);
    const float* under = &rim.under[3 * o];
    return {rim.u[o] * cosh1(U * s2) / under[0], rim.rise[o] * s * sinh1(both * s2) / under[1], rim.w[o] * cosh1(W * s2) / under[2]};
}

int32_t Liquid::Data::rimWant(int c) const {
    if (!rimHolds(c)) return -1;
    const int i = c % sx, k = c / (sx * sy);
    if (units[size_t(c)] == 0) return -1;
    const int j = (c / sx) % sy;
    const float full1 = clampf(rim.level[size_t(i + sx * k)] - float(j), 0.0f, 1.0f);
    // rounded up in some cells and down in others: on average exact
    const float dither = float((uint32_t(i) * 5u + uint32_t(k) * 3u + (uint32_t(i / 2 + k / 2) & 1u)) & 7u) * 0.125f + 0.0625f;
    return int32_t(full1 * float(units[size_t(c)]) + dither);
}

void Liquid::Data::rimFaces() {
    if (!rim.on) return;
    for (int side = 0; side < 4; ++side) {
        const int a = side < 2 ? 0 : 2, n = a == 0 ? nz : nx;
        const int at0 = side & 1 ? kPad + (a == 0 ? nx : nz) : kPad;
        for (int q = kPad; q < kPad + n; ++q)
            for (int j = kPad; j < sy - 1; ++j) {
                const int c = a == 0 ? at(at0, j, q) : at(q, j, at0);
                if (!rowOn[size_t(c / sx)] || openStatic[a][size_t(c)] <= 0) continue;
                const int in = side & 1 ? at0 - 1 : at0;
                const Vec3 f = rimFlow(a == 0 ? size_t(in + sx * q) : size_t(q + sx * in), float(j) + 0.5f);
                vel[a][size_t(c)] = a == 0 ? f.x : f.z;
            }
    }
}

void Liquid::Data::rimPass() {
    if (!rim.on) return;
    jobs->range(count, 4096, [&](int b, int e, int) {
        for (int a = b; a < e; ++a) {
            Grain& g = grains[size_t(a)];
            const size_t o = size_t(int(g.x) + sx * int(g.z));
            const float l = rim.lead[o];
            if (l <= 0) continue;
            if (g.y > rim.level[o] + 1.5f) continue;  // in the air
            const Vec3 f = rimFlow(o, g.y);
            g.u += l * (f.x - g.u); g.v += l * (f.y - g.v); g.w += l * (f.z - g.w);
        }
    }, "liquid zone.rimPass 1");
    if (band >= 250) return;
    eachRow([&](int c0, int k) {
        const int j = (c0 / sx) % sy;
        for (int i = 0; i < sx; ++i) {
            const size_t o = size_t(i + sx * k);
            const float l = rim.lead[o];
            if (l <= 0 || dist[size_t(c0 + i)] < band - 1) continue;
            const Vec3 f = rimFlow(o, float(j) + 0.5f), f0 = rimFlow(o, float(j));
            drift[0][size_t(c0 + i)] += l * (f.x - drift[0][size_t(c0 + i)]);
            drift[1][size_t(c0 + i)] += l * (f0.y - drift[1][size_t(c0 + i)]);
            drift[2][size_t(c0 + i)] += l * (f.z - drift[2][size_t(c0 + i)]);
        }
    }, "liquid zone.rimPass 2");
}

void Liquid::Data::shift(int di, int dk) {
    const int dc = di + dk * sx * sy;
    // particles: those that stay, in their order
    int32_t n = 0;
    for (int32_t a = 0; a < count; ++a) {
        Grain g = grains[size_t(a)];
        g.x -= float(di); g.z -= float(dk);
        if (g.x < float(kPad) || g.z < float(kPad) || g.x >= float(kPad + nx) || g.z >= float(kPad + nz)) continue;
        grains[size_t(n++)] = g;
    }
    count = n;
    keyed = false;
    auto move = [&](auto& v, auto none) {
        const int step = dc >= 0 ? 1 : -1;
        const int total = int(cells());
        for (int q = 0; q < total; ++q) {
            const int c = step > 0 ? q : total - 1 - q, i = c % sx, k = c / (sx * sy);
            const bool in = i + di >= kPad && i + di < kPad + nx && k + dk >= kPad && k + dk < kPad + nz && i >= kPad && k >= kPad;
            v[size_t(c)] = in ? v[size_t(c + dc)] : none;
        }
    };
    for (int a = 0; a < 3; ++a) { move(vel[a], 0.0f); move(drift[a], 0.0f); }
    move(press, 0.0f);
    move(deep, uint8_t(0));
    std::fill(rowOn.begin(), rowOn.end(), uint8_t(1));  // every row may hold something now
    desc.origin.x += double(di) * double(h);
    desc.origin.z += double(dk) * double(h);
    bakeGround();
    for (size_t c = 0; c < deep.size(); ++c) if (units[c] == 0) deep[c] = 0;
    before.clear();
    if (sweeps) {   // cutCells() will not undo what is forgotten here; and until the next step the bodies are where the water is
        for (auto& v : shut) std::fill(v.begin(), v.end(), uint8_t(0));
        std::fill(cellPlates.begin(), cellPlates.end(), uint64_t(0));
        plates.clear();
        beside.clear();
        const Vec3 by{float(di), 0.0f, float(dk)};
        for (auto& s : swimmers) { s.x -= by; for (int a = 0; a < 6; ++a) { s.reach0[a] -= a % 3 == 0 ? by.x : (a % 3 == 2 ? by.z : 0.0f); s.reach1[a] -= a % 3 == 0 ? by.x : (a % 3 == 2 ? by.z : 0.0f); } }
        for (auto& u : hulls) { u.p -= by; u.lo -= by; u.hi -= by; }
    }
}

// ---------------------------------------------------------------- both

struct LiquidZone::Data {
    WaterSurface* water;
    Liquid liquid{LiquidDesc{{}, 4, 4, 4, 0.125f, 1}};  // the box makes it as large as it must be
    int built = 0;              // parts done, of kParts
    static constexpr int kParts = 3;
    void build();
    LiquidZoneDesc desc;
    int part = 4;               // cells of liquid along a cell of the height field
    int ni = 0, nk = 0;         // the box, in cells of the height field
    int rim = 2;                // of these
    int64_t per = 1024;         // units of the height field in one particle
    int64_t total = 0, inflow = 0, owed = 0;
    std::vector<int32_t> column, was;    // particles per column of the box, in cells of the height field
    std::vector<std::vector<int32_t>> counted;  // per worker
    std::vector<int32_t> place;
    float ms = 0;
    bool begun = false;         // it has met the bodies
    int turn = 0;               // calls since the liquid stepped

    WaterSurface::Data& w() { return water->data(); }
    const WaterSurface::Data& w() const { return static_cast<const WaterSurface&>(*water).data(); }
    // the first cell of the box in the height field; it moves when the height field does
    int left() const { return int(std::floor((liquid.desc().origin.x - w().left()) / double(w().dx) + 0.5)); }
    int top() const { return int(std::floor((liquid.desc().origin.z - w().top()) / double(w().dx) + 0.5)); }
    bool isCore(int i, int k) const { return i >= rim && k >= rim && i < ni - rim && k < nk - rim; }

    std::vector<float> depths, depthsBefore;  // of the same columns, in cells of the liquid: after its last step and before
    int every = 1;
    void countColumns();
    void findDepths();
    void exchangeDrops();
    struct Hollow { int32_t vessel = -1; Vec3 at; Mat3 turn; Vec3 half; Vec3 middle; Vec3 reach; Vec3 v; int64_t room = 0; };   // cells; middle: from the middle of the vessel to `at`, m; v: m/s
    float span = 0;                            // s: the last way of the particles
    std::vector<Hollow> hollows;
    struct Leaver { int32_t grain, to; };
    std::vector<int64_t> pocket;               // per column of the box: units that fell there and are no whole particle yet
    std::vector<std::vector<Leaver>> leaving;   // per chunk of particles
    void setLids(const World* world);
    void findHollows();
    void finish();              // the second half of the liquid's step, if it is still to come
    int64_t outside() const;    // units the height field holds for itself
    int64_t inside() const;     // particles in the core
    void lead(float dt);        // the rim learns from the height field
    void copyBack();
    struct Edge { float lo, hi, flow; };
    std::vector<Edge> edges;
    float through(int axis, int i, int k, float& area) const;
    template <class F> void eachEdge(F&& fn) const;
    void edgeDepths();
    void edgeFlows(float dt);
    void reflux(float dt);
    void settle();
    void keepOut();
    void giveBack();
    float shown = 1;
    void pour(const std::vector<uint8_t>& fresh);
};

namespace {
D3_INLINE float mix4(const std::vector<float>& f, size_t c, size_t up, float a, float b) {
    const float lo = f[c] + a * (f[c + 1] - f[c]), hi = f[c + up] + a * (f[c + up + 1] - f[c + up]);
    return lo + b * (hi - lo);
}
}  // namespace

void LiquidZone::Data::lead(float dt) {
    const WaterSurface::Data& s = w();
    Liquid::Data& l = liquid.data();
    const int i0 = left(), k0 = top();
    const float inv = 1.0f / float(part), cell = l.h;
    const float toCells = 1.0f / (kUnits * cell), up = float((w().desc.origin.y - l.desc.origin.y) / double(cell)) + float(kPad);
    const size_t row = size_t(s.stride);
    auto top4 = [&](size_t c, float a, float b) {
        auto y = [&](size_t q) { return float(s.b[q] + s.h[q]); };
        const float lo = y(c) + a * (y(c + 1) - y(c)), hi = y(c + row) + a * (y(c + row + 1) - y(c + row));
        return lo + b * (hi - lo);
    };
    l.jobs->range(l.nz, 4, [&](int b, int e, int) {
        for (int k = b; k < e; ++k)
            for (int i = 0; i < l.nx; ++i) {
                const size_t o = size_t(i + kPad + l.sx * (k + kPad));
                // place in cells of the height field, from the middle of its first cell
                const float x = (float(i) + 0.5f) * inv - 0.5f, z = (float(k) + 0.5f) * inv - 0.5f;
                const int ci = std::clamp(i0 + int(std::floor(x)), 1, s.nx - 3), ck = std::clamp(k0 + int(std::floor(z)), 1, s.nz - 3);
                const float a = clampf(float(i0 - ci) + x, 0.0f, 1.0f), c = clampf(float(k0 - ck) + z, 0.0f, 1.0f);
                const size_t m = s.at(ci, ck);
                const float level = top4(m, a, c) * toCells + up;
                l.rim.rise[o] = dt > 0 ? clampf((level - l.rim.level[o]) * cell / dt, -5.0f, 5.0f) : 0.0f;
                l.rim.level[o] = level;
                auto g = [&](size_t q) { return float(s.b[q]); };
                const float g0 = g(m) + a * (g(m + 1) - g(m)), g1 = g(m + row) + a * (g(m + row + 1) - g(m + row));
                l.rim.bed[o] = (g0 + c * (g1 - g0)) * toCells + up;
                // u sits on the upper faces
                const float xf = (float(i) + 0.5f) * inv - 1.0f, zf = (float(k) + 0.5f) * inv - 1.0f;
                const int ui = std::clamp(i0 + int(std::floor(xf)), 1, s.nx - 3), wk = std::clamp(k0 + int(std::floor(zf)), 1, s.nz - 3);
                const float ua = clampf(float(i0 - ui) + xf, 0.0f, 1.0f), wc = clampf(float(k0 - wk) + zf, 0.0f, 1.0f);
                const size_t mu = s.at(ui, ck), mw = s.at(ci, wk);
                l.rim.u[o] = mix4(s.u, mu, row, ua, c);
                l.rim.w[o] = mix4(s.w, mw, row, a, wc);
                const size_t nu = s.at(ui + (ua > 0.5f), ck + (c > 0.5f)), nw = s.at(ci + (a > 0.5f), wk + (wc > 0.5f));
                // mean of (du/dx)^2 / mean of u^2 around: the wave number, squared; a steady current has none
                auto number = [&](const std::vector<float>& f, size_t q, size_t step) {
                    float grow = 0, all = 1e-6f;
                    for (int n = -2; n <= 2; ++n) {
                        const size_t p = size_t(ptrdiff_t(q) + n * ptrdiff_t(step));
                        const float v = f[p], d = 0.5f * (f[p + step] - f[p]) , e2 = 0.5f * (f[p] - f[p - step]);
                        all += v * v;
                        grow += 2 * (d * d + e2 * e2);
                    }
                    const float deepness = (l.rim.level[o] - l.rim.bed[o]) * cell / s.dx;
                    return minf(grow / all * deepness * deepness, 12.0f);
                };
                l.rim.bendU[o] = number(s.u, nu, 1);
                l.rim.bendW[o] = nw >= 3 * row && nw + 3 * row < s.w.size() ? number(s.w, nw, row) : 0.0f;
            }
    }, "liquid zone.lead");
    l.rimUnder();
}

void LiquidZone::Data::countColumns() {
    Liquid::Data& l = liquid.data();
    const size_t n = size_t(ni) * size_t(nk);
    counted.resize(size_t(l.jobs->threads()));
    for (auto& v : counted) v.assign(n, 0);
    column.assign(n, 0);
    place.resize(size_t(std::max(l.sx, l.sz)));  // a division per cell instead of two per particle
    for (int i = 0; i < int(place.size()); ++i) place[size_t(i)] = (i - kPad) / part;
    l.jobs->range(l.count, 8192, [&](int b, int e, int worker) {
        int32_t* to = counted[size_t(worker)].data();
        for (int a = b; a < e; ++a) {
            const Grain& g = l.grains[size_t(a)];
            ++to[std::min(place[size_t(int(g.x))], ni - 1) + ni * std::min(place[size_t(int(g.z))], nk - 1)];   // walls may push one up to 0.9 cells out of the box
        }
    }, "liquid zone.countColumns 1");
    if (l.band < 250)
        l.jobs->range(nk, 1, [&](int b, int e, int) {
            for (int k = b * part + kPad; k < e * part + kPad; ++k)
                for (int j = kPad; j < l.sy; ++j) {
                    if (!l.rowDeep[size_t(j + l.sy * k)]) continue;
                    const int c0 = l.at(kPad, j, k);
                    for (int i = 0; i < l.nx; ++i) if (l.deep[size_t(c0 + i)]) column[size_t(i / part + ni * ((k - kPad) / part))] += l.units[size_t(c0 + i)];
                }
        }, "liquid zone.countColumns 2");
    for (const auto& v : counted) for (size_t q = 0; q < n; ++q) column[q] += v[q];
}

// Water that flies out of the box becomes drops of the height field, and those that come back into it liquid.
void LiquidZone::Data::exchangeDrops() {
    WaterSurface::Data& s = w();
    Liquid::Data& l = liquid.data();
    // in: only whole particles, and not where they would leave again at once
    const float roof = float(kPad + l.ny) - 1.0f;
    size_t kept = 0;
    int64_t moved = 0;  // into the books of the height field
    l.grains.resize(size_t(l.count));
    for (const SprayDrop& q : s.drops) {
        const Vec3 x = l.toGrid(q.position);
        const int n = int(q.units / per);
        const bool in = x.x > float(kPad + 2) && x.z > float(kPad + 2) && x.x < float(kPad + l.nx - 2) && x.z < float(kPad + l.nz - 2) && x.y > float(kPad) && x.y < roof - 2;
        const bool living = water->params.livingSpray;
        if (!in || n < 1 || n > 8 || (!living && int64_t(n) * per != q.units) || q.velocity.y > 0 || l.count + n > l.desc.maxParticles) { s.drops[kept++] = q; continue; }
        if (living) {   // spray stays spray until it falls in, and mist until it is gone; what is less than a particle goes on as a drop
            const size_t c = size_t((int(x.x) - kPad) / part + ni * ((int(x.z) - kPad) / part));
            if (q.mist || depths.size() != size_t(ni) * size_t(nk) || x.y > float(kPad) + depths[c] + 1.5f) { s.drops[kept++] = q; continue; }
        }
        // a drop that is inside of a body stays spray: with thin walls nothing would push its water out again
        if (l.sweeps && l.inHulls({x.x + 0.1f, x.y + 0.1f, x.z + 0.1f}, -0.2f)) { s.drops[kept++] = q; continue; }
        for (int a = 0; a < n; ++a) {
            Grain g{};
            g.x = x.x + (a & 1 ? 0.2f : 0.0f); g.y = x.y + (a & 2 ? 0.2f : 0.0f); g.z = x.z + (a & 4 ? 0.2f : 0.0f);
            g.u = q.velocity.x; g.v = q.velocity.y; g.w = q.velocity.z;
            l.grains.push_back(g);
        }
        l.count += n;
        l.keyed = false;
        moved -= int64_t(n) * per;
        if (const int64_t rest = q.units - int64_t(n) * per; rest > 0) {
            SprayDrop d = q;
            d.units = int32_t(rest);
            d.radius = det::cbrt(float(double(rest) * s.unitVolume() * 0.2387324146));
            s.drops[kept++] = d;
        }
    }
    s.drops.resize(kept);
    const float r = det::cbrt(float(double(per) * s.unitVolume() * 0.2387324146));
    // out: through the roof, or over the sides; or into a hollow of a body, see setLids()
    const float touch = 0.5f;   // cells
    auto over = [&](size_t v, const Grain& g) {   // the liquid that lies on this hollow
        const Hollow& b = hollows[v];
        const Vec3 r = Vec3{g.x, g.y, g.z} - b.at;
        if (std::fabs(r.x) > b.reach.x || std::fabs(r.y) > b.reach.y || std::fabs(r.z) > b.reach.z) return false;
        const Vec3 q = tmul(b.turn, r);
        if (std::fabs(q.x) >= b.half.x || std::fabs(q.z) >= b.half.z || q.y <= -b.half.y || q.y >= b.half.y + touch) return false;
        const float brim = b.half.y - touch;
        if (q.y > brim) return true;
        // deeper: it fell in from above, or it was pressed through a wall and goes back
        const Vec3 was = q - tmul(b.turn, Vec3{g.u, g.v, g.w} - b.v) * (span / l.h);
        return was.y > brim && std::fabs(was.x) < b.half.x + touch && std::fabs(was.z) < b.half.z + touch;
    };
    auto way = [&](const Grain& g) {
        for (size_t v = 0; v < hollows.size(); ++v) if (hollows[v].room >= per && over(v, g)) return int32_t(v);
        if (g.y > roof && g.v > 0) return int32_t(-1);
        return (g.x < float(kPad + 2) || g.z < float(kPad + 2) || g.x > float(kPad + l.nx - 2) || g.z > float(kPad + l.nz - 2)) &&
               g.y > l.rim.level[size_t(int(g.x) + l.sx * int(g.z))] + 1.5f ? int32_t(-1) : int32_t(-2);
    };
    const size_t parts = size_t(l.count / 8192 + 1);
    if (leaving.size() < parts) leaving.resize(parts);
    for (auto& v : leaving) v.clear();
    l.jobs->chunks(l.count, 8192, [&](int chunk, int b, int e, int) {
        for (int a = b; a < e; ++a) if (const int32_t to = way(l.grains[size_t(a)]); to != -2) leaving[size_t(chunk)].push_back({a, to});
    }, "liquid zone.exchangeDrops");
    int32_t first = l.count;
    for (const auto& v : leaving) for (Leaver q : v) {
        Grain& g = l.grains[size_t(q.grain)];
        if (q.to >= 0) {
            Hollow& b = hollows[size_t(q.to)];
            if (b.room < per) continue;
            b.room -= per;
            const Vec3 from = (Vec3{g.x, g.y, g.z} - b.at) * l.h;
            s.intoVessel(size_t(b.vessel), from + b.middle, {g.u, g.v, g.w}, per, maxf(water->params.density, 1.0f));
        } else {
            if (int(s.drops.size()) >= s.desc.maxDrops) continue;
            SprayDrop d;
            d.position = l.toWorld(g.x, g.y, g.z);
            d.velocity = {g.u, g.v, g.w};
            d.units = int32_t(per);
            d.radius = r;
            if (water->params.livingSpray) {
                // A particle is as much water as a ball of 8 cm, and no such ball flies: it is a handful of about the largest drops
                // that hold together, on their way apart (tuned: a tenth of the speed goes to the sides).
                d.fine = 0.0045f * (0.6f + 0.4f * noise01(uint64_t(l.steps) * 65537u + uint64_t(q.grain), 1));
                d.spread = 1.2f * l.h;
                d.loose = 0.5f + 0.12f * length(d.velocity);
            }
            s.drops.push_back(d);
            moved += per;
        }
        g.x = -1;
        first = std::min(first, q.grain);
    }
    // What fell on a cell of the core is not seen there, the cells are copies: it goes on as particles at the surface, whole ones.
    pocket.resize(size_t(ni) * size_t(nk));
    for (const WaterSurface::Data::Fallen& q : s.fallen) {
        const int i = q.i - left(), k = q.j - top();
        if (i >= rim && k >= rim && i < ni - rim && k < nk - rim) pocket[size_t(i + ni * k)] += q.units;
    }
    s.fallen.clear();
    const int32_t before = l.count;
    int32_t more = 0;
    if (depths.size() == pocket.size())
        for (int k = rim; k < nk - rim; ++k)
            for (int i = rim; i < ni - rim; ++i) {
                int64_t& left1 = pocket[size_t(i + ni * k)];
                for (int n = 0; n < 8 && left1 >= per && before + more < l.desc.maxParticles; ++n) {
                    left1 -= per;
                    const uint64_t id = uint64_t(l.steps) * 1000003u + uint64_t(i + ni * k) * 32 + uint64_t(n);
                    Grain g{};
                    g.x = float(kPad + i * part) + float(part) * noise01(id, 1); g.z = float(kPad + k * part) + float(part) * noise01(id, 2);
                    g.x = minf(g.x, float(kPad + (i + 1) * part) - 1e-3f); g.z = minf(g.z, float(kPad + (k + 1) * part) - 1e-3f);
                    const float bed = maxf(l.rim.bed[size_t(int(g.x) + l.sx * int(g.z))], float(kPad));
                    g.y = minf(bed + depths[size_t(i + ni * k)] + 0.1f + noise01(id, 3), roof);   // on top: in full cells it would be too much
                    if (l.inHulls({g.x, g.y, g.z}, 0)) continue;   // stays on the account
                    if (l.grains.size() <= size_t(before + more)) l.grains.push_back(g); else l.grains[size_t(before + more)] = g;
                    ++more;
                }
            }
    if (more > 0) { l.count += more; l.keyed = false; }
    if (first < before) {
        int32_t n = first;
        for (int32_t a = first; a < l.count; ++a) if (l.grains[size_t(a)].x >= 0) l.grains[size_t(n++)] = l.grains[size_t(a)];
        l.count = n;
        l.keyed = false;
    }
    s.inflow += moved;
    inflow += moved;
}

// The hollows of bodies whose water the height field keeps, open ones: solid for the liquid up to the lowest rim.
void LiquidZone::Data::setLids(const World* world) {
    WaterSurface::Data& s = w();
    Liquid::Data& l = liquid.data();
    l.lids.clear();
    hollows.clear();
    if (!world) return;
    const World::Data& wd = world->data();
    for (size_t k = 0; k < s.vessels.size(); ++k) {
        const Vessel& v = s.vessels[k];
        if (!v.alive || v.def.enclosed || !s.holds[k].known || !wd.valid(v.def.body)) continue;
        const Body& b = wd.bodies[size_t(slotOf(v.def.body))];
        const Quat axes = conj(b.axes);
        Vec3 e = v.def.half;
        const bool box = v.def.floorX >= 1 && v.def.floorZ >= 1;
        float high = 2 * e.y;
        if (box) for (float r : v.def.rim) high = minf(high, r);
        const float down = e.y - 0.5f * high;
        e.y = maxf(0.5f * high, 0.01f);
        Lid q;
        q.body = v.def.body;
        q.at = rotate(axes, v.def.centre - Vec3{0, down, 0} - b.center);
        q.turn = axes;
        q.half = e;
        q.hull = box ? nullptr : s.holds[k].hull;
        if (box) {   // a little into the walls: at a seam between two solids water could stand
            const float into = 0.01f;
            q.half += Vec3{into, 0.5f * into, into};
            q.at -= rotate(axes, Vec3{0, 0.5f * into, 0});
        }
        l.lids.push_back(q);
    }
}
// Where they are when the particles have moved.
void LiquidZone::Data::findHollows() {
    WaterSurface::Data& s = w();
    Liquid::Data& l = liquid.data();
    hollows.clear();
    size_t at = 0;
    for (size_t k = 0; k < s.vessels.size(); ++k) {
        const Vessel& v = s.vessels[k];
        if (!v.alive || v.def.enclosed || !s.holds[k].known) continue;
        while (at < l.lids.size() && l.lids[at].body != v.def.body) ++at;   // both lists are in the order of the vessels
        if (at == l.lids.size()) break;
        const Lid& q = l.lids[at++];
        for (const Swimmer& b : l.swimmers) {
            if (b.id != q.body) continue;
            Hollow o;
            o.vessel = int32_t(k);
            o.at = b.x + rotate(b.q, q.at) * (1 / l.h);
            o.turn = toMat3(b.q * q.turn);
            o.half = q.half * (1 / l.h);
            o.v = b.v + cross(b.w, rotate(b.q, q.at));
            o.middle = mul(o.turn, Vec3{0, q.half.y - v.def.half.y - (q.hull ? 0.0f : 0.01f), 0});
            const Vec3 e = o.half + Vec3{0, 0.5f, 0};
            o.reach = vabs(o.turn.cx) * e.x + vabs(o.turn.cy) * e.y + vabs(o.turn.cz) * e.z;
            o.room = int64_t(double(v.capacity) / s.unitVolume()) - v.units;
            hollows.push_back(o);
        }
    }
}

void LiquidZone::Data::finish() {
    if (!(liquid.data().pending > 0)) return;
    span = liquid.data().pending;
    liquid.data().stepMotion();
    findHollows();
    exchangeDrops();
    countColumns();
}

int64_t LiquidZone::Data::outside() const {
    int64_t n = water->volumeUnits();
    const WaterSurface::Data& s = w();
    const int i0 = left(), k0 = top();
    for (int k = rim; k < nk - rim; ++k)
        for (int i = rim; i < ni - rim; ++i) n -= s.h[s.at(i0 + i, k0 + k)];
    return n;
}
int64_t LiquidZone::Data::inside() const {
    int64_t n = 0;
    for (int k = rim; k < nk - rim; ++k)
        for (int i = rim; i < ni - rim; ++i) n += column[size_t(i + ni * k)];
    return n;
}

// Height of the surface over every column, as the pressure sees it: the number of particles below is off by a few
// millimetres in moving water. Where there is more than one surface, or a body, the number decides.
void LiquidZone::Data::findDepths() {
    Liquid::Data& l = liquid.data();
    depths.assign(column.size(), 0.0f);
    const float unit = 0.125f / float(part * part);
    l.jobs->range(nk, 1, [&](int b, int e, int) {
        for (int kk = b; kk < e; ++kk)
            for (int ii = 0; ii < ni; ++ii) {
                float sum = 0;
                for (int q = 0; q < part * part; ++q) {
                    const int i = kPad + ii * part + q % part, k = kPad + kk * part + q / part;
                    for (int j = l.sy - 2; j >= kPad; --j) {
                        const size_t c = size_t(l.at(i, j, k));
                        if (l.wet[c] <= 0) continue;
                        const float in = l.fill[c], out = l.fill[c + size_t(l.sx)];
                        const float t = l.gap[c + size_t(l.sx)] > 0 ? clampf((in - 0.5f) / maxf(in - out, 1e-6f), 0.0f, 1.0f) : 0.5f;
                        sum += maxf(float(j) + 0.5f + straight(t) - maxf(l.rim.bed[size_t(i + l.sx * k)], float(kPad)), 0.0f);
                        break;
                    }
                }
                const size_t o = size_t(ii + ni * kk);
                const float seen = sum / float(part * part), counted1 = float(column[o]) * unit;
                // Air inside or water in flight: the count is right. A little crowding: what the pressure sees is.
                // No sudden change between them: it would be a step in calm water.
                depths[o] = seen + clampf(std::fabs(seen - counted1) - 0.5f, 0.0f, 1.0f) * (counted1 - seen);
            }
    }, "liquid zone.findDepths");
}

// The height field in the core becomes what the liquid is: depth and mean flow of its columns.
void LiquidZone::Data::copyBack() {
    WaterSurface::Data& s = w();
    Liquid::Data& l = liquid.data();
    const int i0 = left(), k0 = top();
    const double toUnits = double(l.h) * double(kUnits);
    int64_t gained = 0;
    const float now = depthsBefore.size() == depths.size() ? float(turn + 1) / float(every) : 1.0f;  // the liquid may be ahead
    for (int k = rim; k < nk - rim; ++k)
        for (int i = rim; i < ni - rim; ++i) {
            const size_t c = s.at(i0 + i, k0 + k);
            const int64_t want = int64_t(double(now >= 1 ? depths[size_t(i + ni * k)] : depthsBefore[size_t(i + ni * k)] + now * (depths[size_t(i + ni * k)] - depthsBefore[size_t(i + ni * k)])) * toUnits);
            const int32_t h = int32_t(want);
            gained += int64_t(h) - int64_t(s.h[c]);
            s.h[c] = std::max(h, 0);
            if (((i0 + i) % kTile == 0 || i == rim) && ((k0 + k) % kTile == 0 || k == rim)) s.wakeTile(i0 + i, k0 + k);
        }
    s.inflow += gained;  // its own books stay right
    inflow += gained;             // what came from outside meanwhile is booked by settle()
    // the flow through its faces, those between core and rim too
    l.jobs->range(nk - 2 * rim + 1, 2, [&](int b, int e, int) {
        for (int k = rim - 1 + b; k < rim - 1 + e; ++k)
            for (int i = rim - 1; i < ni - rim; ++i) {
                const size_t c = s.at(i0 + i, k0 + k);
                float area;
                if (k >= rim) s.u[c] = through(0, i, k, area);
                if (i >= rim) s.w[c] = through(2, i, k, area);
            }
    }, "liquid zone.copyBack");
}

// Mean velocity of the liquid through the upper face of column (i, k) of the height field along axis a, and the wet area, m^2.
float LiquidZone::Data::through(int a, int i, int k, float& area) const {
    const Liquid::Data& l = liquid.data();
    double sum = 0, wide = 0;
        for (int q = 0; q < part; ++q) {
            const int ii = kPad + i * part + (a == 0 ? part : q), kk = kPad + k * part + (a == 0 ? q : part);
            for (int j = kPad; j < l.sy - 1; ++j) {
                if (!l.rowOn[size_t(j + l.sy * kk)]) continue;
                const size_t c = size_t(l.at(ii, j, kk)), lo = c - size_t(l.stride[a]);
                const float m = l.open[a][c] * 0.5f * (minf(l.fill[c], 1.0f) + minf(l.fill[lo], 1.0f));
                sum += double(m * l.vel[a][c]);
                wide += double(m);
            }
        }
        area = float(wide) * l.h * l.h;
        return wide > 0.5 * double(part) ? float(sum / wide) : 0.0f;
}

// The faces between core and rim: fn(which, axis, column below the face, that above it, true if the core is above).
template <class F> void LiquidZone::Data::eachEdge(F&& fn) const {
    int q = 0;
    for (int k = rim; k < nk - rim; ++k) { fn(q++, 0, rim - 1, k, true); fn(q++, 0, ni - rim - 1, k, false); }
    for (int i = rim; i < ni - rim; ++i) { fn(q++, 2, i, rim - 1, true); fn(q++, 2, i, nk - rim - 1, false); }
}

// What went through these faces in the height field, m^3 upwards. Before its step: remembers how deep it was.
void LiquidZone::Data::edgeDepths() {
    const WaterSurface::Data& s = w();
    const int i0 = left(), k0 = top();
    edges.resize(size_t(2 * (ni + nk - 4 * rim)));
    eachEdge([&](int q, int a, int i, int k, bool) {
        const size_t c = s.at(i0 + i, k0 + k), up = c + (a == 0 ? 1 : size_t(s.stride));
        edges[size_t(q)] = {float(s.h[c]) * kMetre, float(s.h[up]) * kMetre, 0.0f};
    });
}
void LiquidZone::Data::edgeFlows(float dt) {
    const WaterSurface::Data& s = w();
    const int i0 = left(), k0 = top();
    eachEdge([&](int q, int a, int i, int k, bool) {
        const size_t c = s.at(i0 + i, k0 + k);
        const float v = a == 0 ? s.u[c] : s.w[c];
        Edge& e = edges[size_t(q)];
        e.flow = v * (v > 0 ? e.lo : e.hi) * s.dx * dt;
    });
}
// The rim of the height field shall lose what the liquid took, at the place where it took it, not what the height field
// thought (refluxing, as between grids of different size). Without it every wave leaves a debt that comes back as a wave.
void LiquidZone::Data::reflux(float dt) {
    WaterSurface::Data& s = w();
    const int i0 = left(), k0 = top();
    int64_t given = 0;
    eachEdge([&](int q, int a, int i, int k, bool coreAbove) {
        float area;
        const float v = through(a, i, k, area);
        const double more = double(v * area * dt - edges[size_t(q)].flow) / s.unitVolume();  // of the liquid, upwards
        const int up = coreAbove ? 0 : 1;
        given += s.give(i0 + i + (a == 0 ? up : 0), k0 + k + (a == 2 ? up : 0), int64_t(coreAbove ? -more : more));
    });
    s.inflow += given;
    inflow += given;
}

// What the books say and the water does not show goes to the height field in the rim, little by little.
void LiquidZone::Data::settle() {
    WaterSurface::Data& s = w();
    total += s.inflow - inflow;  // sources, addWater, moveTo of the height field
    inflow = s.inflow;
    owed = total - outside() - inside() * per;
    const int i0 = left(), k0 = top();
    int cells = 0;
    auto each = [&](auto&& fn) {
        for (int k = 0; k < nk; ++k)
            for (int i = 0; i < ni; ++i) {
                if (isCore(i, k)) continue;
                const int a = i0 + i, b = k0 + k;
                if (s.h[s.at(a, b)] > int32_t(kUnits * 0.02f)) fn(a, b);
            }
    };
    each([&](int, int) { ++cells; });
    if (!cells) return;
    const int64_t limit = int64_t(kUnits * 0.02f) / 2;
    int64_t one = std::clamp<int64_t>(owed / (600 * int64_t(cells)), -limit, limit);
    if (one == 0) return;
    int64_t given = 0;
    each([&](int a, int b) { given += s.give(a, b, one); });
    owed -= given;
    s.inflow += given;  // given by the zone, not from outside
    inflow = s.inflow;
}

void LiquidZone::Data::keepOut() {
    const DVec3 o = liquid.desc().origin;
    const double e = double(rim) * double(w().dx), wide = double(w().dx);
    double* k = w().keepOut;
    k[0] = o.x + e; k[1] = o.z + e; k[2] = o.x + ni * wide - e; k[3] = o.z + nk * wide - e;
}

// Water like that of the height field into the columns of the box that are marked (i + ni k).
void LiquidZone::Data::pour(const std::vector<uint8_t>& fresh) {
    WaterSurface::Data& s = w();
    Liquid::Data& l = liquid.data();
    const int i0 = left(), k0 = top();
    const DVec3 o = l.desc.origin;
    const double wide = double(s.dx);
    auto place = [&](const DVec3& p, int& i, int& k) {
        i = std::clamp(int((p.x - o.x) / wide), 0, ni - 1); k = std::clamp(int((p.z - o.z) / wide), 0, nk - 1);
    };
    // smooth heights between the cells
    auto height = [&](const DVec3& p) {
        const double x = (p.x - s.left()) / wide - 0.5, z = (p.z - s.top()) / wide - 0.5;
        const int i = std::clamp(int(std::floor(x)), 0, s.nx - 2), k = std::clamp(int(std::floor(z)), 0, s.nz - 2);
        const double a = x - i, b = z - k;
        const size_t c = s.at(i, k), r = size_t(s.stride);
        auto y = [&](size_t q) { return double(s.b[q]) + double(s.h[q]); };
        return s.desc.origin.y + ((y(c) * (1 - a) + y(c + 1) * a) * (1 - b) + (y(c + r) * (1 - a) + y(c + r + 1) * a) * b) / double(kUnits);
    };
    // The surface under the seeds of a row, which come row by row and are the same at every height.
    const double seed = 0.5 * double(l.h);
    std::vector<double> top(size_t(2 * l.nx), 0.0);
    std::vector<int> known(size_t(2 * l.nx), -1);
    double peak = -1e30;
    for (int k = std::max(k0 - 1, 0); k <= std::min(k0 + nk, s.nz - 1); ++k)
        for (int i = std::max(i0 - 1, 0); i <= std::min(i0 + ni, s.nx - 1); ++i) { const size_t c = s.at(i, k); peak = std::max(peak, double(s.b[c]) + double(s.h[c])); }
    const double roof = std::min(o.y + double(l.ny) * double(l.h), s.desc.origin.y + peak / double(kUnits) + double(l.h));
    if (!(roof > o.y)) return;
    if (l.count == 0) l.grains.reserve(size_t(std::min(double(l.desc.maxParticles), 1.05 * 8 * double(l.nx) * double(l.nz) * (roof - o.y) / double(l.h))));
    for (int k = 0; k < nk; ++k)
        for (int a = 0; a < ni;) {
            if (!fresh[size_t(a + ni * k)]) { ++a; continue; }
            int e = a;
            while (e < ni && fresh[size_t(e + ni * k)]) ++e;
            l.add({o.x + a * wide, o.y, o.z + k * wide}, {o.x + e * wide, roof, o.z + (k + 1) * wide},
                        [&](const DVec3& p) {
                            // half a cell is the step between seeds: rounded up here and down there, right on average
                            const int row = int((p.z - o.z) / seed), x = int((p.x - o.x) / seed) & 3, z = row & 3;
                            const size_t q = size_t(std::clamp(int((p.x - o.x) / seed), 0, 2 * l.nx - 1));
                            if (known[q] != row) { known[q] = row; top[q] = height(p); }
                            static const float order[16] = {0, 8, 2, 10, 12, 4, 14, 6, 3, 11, 1, 9, 15, 7, 13, 5};
                            return p.y + ((double(order[x + 4 * z]) + 0.5) / 16 - 0.5) * 0.5 * double(l.h) < top[q];
                        },
                        [&](const DVec3& p) { int i, q; place(p, i, q); const size_t c = s.at(i0 + i, k0 + q); return Vec3{0.5f * (s.u[c] + s.u[c - 1]), 0, 0.5f * (s.w[c] + s.w[c - size_t(s.stride)])}; });
            a = e;
        }
    // what will be deep there finds its motion on the grid
    for (int k = 0; k < l.nz; ++k)
        for (int i = 0; i < l.nx; ++i) {
            const int a = i / part, b = k / part;
            if (!fresh[size_t(a + ni * b)]) continue;
            const size_t c = s.at(i0 + a, k0 + b);
            const float u = 0.5f * (s.u[c] + s.u[c - 1]), v = 0.5f * (s.w[c] + s.w[c - size_t(s.stride)]);
            for (int j = kPad; j < l.sy; ++j) {
                const size_t q = size_t(l.at(i + kPad, j, k + kPad));
                l.drift[0][q] = u; l.drift[1][q] = 0; l.drift[2][q] = v;
            }
        }
}

namespace {
// the ground as the height field knows it, straight between the middles of its cells
std::function<double(double, double)> groundOf(const WaterSurface* from) {
    return [from](double x, double z) {
        const WaterSurface::Data& g = from->data();
        const double fx = (x - g.left()) / double(g.dx) - 0.5, fz = (z - g.top()) / double(g.dx) - 0.5;
        const int i = std::clamp(int(std::floor(fx)), 0, g.nx - 2), k = std::clamp(int(std::floor(fz)), 0, g.nz - 2);
        const double a = std::clamp(fx - i, 0.0, 1.0), b = std::clamp(fz - k, 0.0, 1.0);
        const size_t c = g.at(i, k), r = size_t(g.stride);
        return g.desc.origin.y + ((double(g.b[c]) * (1 - a) + double(g.b[c + 1]) * a) * (1 - b) + (double(g.b[c + r]) * (1 - a) + double(g.b[c + r + 1]) * a) * b) / double(kUnits);
    };
}
}  // namespace

LiquidZone::LiquidZone(WaterSurface& water, const LiquidZoneDesc& desc, InParts) : d_(std::make_unique<Data>()) {
    Data& d = *d_;
    d.water = &water;
    d.desc = desc;
    d.every = std::clamp(desc.every, 1, 4);
}
LiquidZone::LiquidZone(WaterSurface& water, const LiquidZoneDesc& desc) : LiquidZone(water, desc, InParts{}) { while (!build()) {} }
bool LiquidZone::live() const { return d_->built == Data::kParts; }
bool LiquidZone::build() {
    if (!live()) d_->build();
    return live();
}
void LiquidZone::Data::build() {
    WaterSurface::Data& s = w();
    if (built == 0) {
        part = std::clamp(int(s.dx / maxf(desc.cell, 1e-3f) + 0.5f), 1, 16);
        const float cell = s.dx / float(part);
        rim = desc.rim > 0 ? desc.rim : std::max(1, (8 + part - 1) / part);
        rim = std::clamp(rim, 1, std::max(1, (std::min(s.nx, s.nz) - 6) / 2));  // two cells of core must fit into the height field
        ni = std::clamp(int(desc.sizeX / s.dx + 0.5f), 2 * rim + 2, s.nx - 4);
        nk = std::clamp(int(desc.sizeZ / s.dx + 0.5f), 2 * rim + 2, s.nz - 4);
        const int i0 = std::clamp(int(std::floor((desc.centre.x - s.left()) / double(s.dx) - 0.5 * ni + 0.5)), 2, s.nx - 2 - ni);
        const int k0 = std::clamp(int(std::floor((desc.centre.z - s.top()) / double(s.dx) - 0.5 * nk + 0.5)), 2, s.nz - 2 - nk);
        LiquidDesc l;
        l.origin = {s.left() + double(i0) * double(s.dx), desc.centre.y, s.top() + double(k0) * double(s.dx)};
        l.cell = cell;
        l.nx = ni * part; l.nz = nk * part;
        l.ny = std::max(4, int(desc.height / cell + 0.5f));
        l.maxParticles = l.nx * l.ny * l.nz * 8;
        liquid.data().init(l, false);
        liquid.params.gravity = water->params.gravity;
        liquid.params.density = water->params.density;
        built = 1;
        return;
    }
    liquid.setJobs(s.jobs);
    if (built == 1) {
        liquid.data().groundFn = groundOf(water);
        liquid.data().openRim(rim * part);
        built = 2;
        return;
    }
    per = std::max<int64_t>(1, int64_t(double(liquid.particleVolume()) / s.unitVolume() + 0.5));
    total = water->volumeUnits();
    inflow = s.inflow;
    lead(0);
    pour(std::vector<uint8_t>(size_t(ni * nk), 1));
    countColumns();
    findDepths();
    copyBack();
    owed = total - outside() - inside() * per;
    keepOut();
    Liquid::Data& l = liquid.data();
    const int half = rim * part / 2;
    // a cell more than rect(): under the first cells of the height field
    l.drawn[0] = kPad + half - 2; l.drawn[1] = kPad + half - 2; l.drawn[2] = kPad + l.nx - half + 1; l.drawn[3] = kPad + l.nz - half + 1;
    built = 3;
}
LiquidZone::LiquidZone(const LiquidZone& o, WaterSurface& water) : d_(std::make_unique<Data>(*o.d_)) {
    d_->water = &water;
    d_->liquid.data().groundFn = groundOf(d_->water);
}
LiquidZone::~LiquidZone() {
    if (!d_ || !d_->water || !live()) return;
    d_->liquid.setJobs(nullptr);     // the caller's threads may be gone by now; what is left is done on this one, same bits
    d_->giveBack();
}

// The end of the zone: the height field keeps the surface it has copied, what flies becomes drops, and what is left of the
// account is spread out, to the last unit.
void LiquidZone::Data::giveBack() {
    finish();
    WaterSurface::Data& s = w();
    Liquid::Data& l = liquid.data();
    const int i0 = left(), k0 = top();
    const int64_t all = total + (s.inflow - inflow);
    const float r = det::cbrt(float(double(per) * s.unitVolume() * 0.2387324146));
    for (int32_t a = 0; a < l.count && int(s.drops.size()) < s.desc.maxDrops; ++a) {
        const Grain& g = l.grains[size_t(a)];
        const int i = (int(g.x) - kPad) / part, k = (int(g.z) - kPad) / part;
        if (!isCore(i, k)) continue;
        const size_t c = s.at(i0 + i, k0 + k);
        const double y = (l.toWorld(g.x, g.y, g.z).y - s.desc.origin.y) * double(kUnits);
        if (y < double(s.b[c]) + double(s.h[c]) + 2.5 * double(l.h) * double(kUnits)) continue;
        SprayDrop q;
        q.position = l.toWorld(g.x, g.y, g.z);
        q.velocity = {g.u, g.v, g.w};
        q.units = int32_t(per);
        q.radius = r;
        s.drops.push_back(q);
        s.inflow += per;
    }
    for (int round = 0; round < 4; ++round) {
        int64_t missing = all - water->volumeUnits();
        if (missing == 0) break;
        // 5 mm over the core, so that nobody sees it; the rest over the whole field
        const bool everywhere = round >= 1;
        const int x0 = everywhere ? 0 : i0 + rim, x1 = everywhere ? s.nx : i0 + ni - rim, z0 = everywhere ? 0 : k0 + rim, z1 = everywhere ? s.nz : k0 + nk - rim;
        int64_t cells = 0, n = 0, given = 0, asked = 0;
        for (int k = z0; k < z1; ++k) for (int i = x0; i < x1; ++i) cells += s.h[s.at(i, k)] > 0;
        if (!everywhere) { const int64_t most = cells * (int64_t(kUnits) / 200); missing = std::clamp<int64_t>(missing, -most, most); }
        if (cells == 0) {
            if (everywhere) given = s.give(i0 + ni / 2, k0 + nk / 2, missing);
        } else
            for (int k = z0; k < z1; ++k)
                for (int i = x0; i < x1; ++i) {
                    if (s.h[s.at(i, k)] <= 0) continue;
                    ++n;
                    const int64_t due = missing / cells * n + missing % cells * n / cells - asked;
                    asked += due;
                    given += s.give(i, k, due);
                }
        s.inflow += given;
    }
    std::fill(s.keepOut, s.keepOut + 4, 0.0);
    s.fallen.clear();
    s.stale = true;
}
LiquidZone::LiquidZone(LiquidZone&&) noexcept = default;
LiquidZone& LiquidZone::operator=(LiquidZone&& o) noexcept {
    if (d_ && d_->water && this != &o) d_->giveBack();
    d_ = std::move(o.d_);
    return *this;
}
void LiquidZone::show(float share) { d_->shown = clampf(share, 0.0f, 1.0f); }

void LiquidZone::step(float dt, World* world) {
    Data& d = *d_;
    if (!(dt > 0)) return;
    dt = minf(dt, 0.1f);
    const auto t0 = std::chrono::steady_clock::now();
    const Jobs::Step awake(d.w().jobs);
    d.keepOut();
    d.edgeDepths();
    d.water->step(dt, world);
    d.edgeFlows(dt);
    // The liquid goes first and covers the calls to come: dt of this one, as often as `every` says.
    if (d.turn == 0) {
        const float all = dt * float(d.every);
        // The height field has water under a floating body too. Poured out at once it would lift everything: it is owed instead.
        if (!d.begun && d.liquid.data().clearBodies(world) > 0) d.countColumns();
        d.begun = true;
        d.settle();
        d.lead(all);
        d.liquid.setJobs(d.w().jobs);
        d.liquid.params.band = 3;  // particles further down slowly pump at the rim
        d.setLids(world);
        d.liquid.data().stepForces(d.liquid.params, all, world);
        if (d.every == 1) d.finish();
        d.depthsBefore.swap(d.depths);
        d.findDepths();
    } else {
        d.finish();  // the other half of the work
        d.liquid.data().hold(world);
    }
    d.reflux(dt);
    d.copyBack();
    d.turn = (d.turn + 1) % d.every;
    d.ms = std::chrono::duration<float, std::milli>(std::chrono::steady_clock::now() - t0).count();
}

void LiquidZone::settle(World& world) {
    Data& d = *d_;
    if (!d.begun) return;
    const auto t0 = std::chrono::steady_clock::now();
    const Jobs::Step awake(d.w().jobs);
    Liquid::Data& l = d.liquid.data();
    const int32_t before = l.count;
    l.settle(world);
    if (l.count != before) d.countColumns();   // what found no room is owed
    d.ms += std::chrono::duration<float, std::milli>(std::chrono::steady_clock::now() - t0).count();
}

bool LiquidZone::moveTo(double x, double z) {
    Data& d = *d_;
    if (!std::isfinite(x) || !std::isfinite(z)) return false;
    if (d.turn != 0) return false;  // now it would have to pay for both halves in one call
    WaterSurface::Data& s = d.w();
    const DVec3 o = d.liquid.desc().origin;
    const double wide = double(s.dx);
    const double fx = (x - (o.x + 0.5 * d.ni * wide)) / wide, fz = (z - (o.z + 0.5 * d.nk * wide)) / wide;
    if (std::fabs(fx) < 0.125 * d.ni && std::fabs(fz) < 0.125 * d.nk) return false;
    const int i0 = d.left(), k0 = d.top();
    const int i1 = std::clamp(i0 + int(std::floor(clampf(float(fx), -1e6f, 1e6f) + 0.5f)), 2, s.nx - 2 - d.ni), k1 = std::clamp(k0 + int(std::floor(clampf(float(fz), -1e6f, 1e6f) + 0.5f)), 2, s.nz - 2 - d.nk);
    const int mi = i1 - i0, mk = k1 - k0;
    if (mi == 0 && mk == 0) return false;
    d.finish();
    d.settle();
    d.liquid.data().shift(mi * d.part, mk * d.part);
    std::vector<uint8_t> fresh(size_t(d.ni * d.nk));
    for (int k = 0; k < d.nk; ++k)
        for (int i = 0; i < d.ni; ++i) fresh[size_t(i + d.ni * k)] = i + mi < 0 || k + mk < 0 || i + mi >= d.ni || k + mk >= d.nk;
    Liquid::Data& l = d.liquid.data();
    const int32_t stayed = l.count;
    d.pour(fresh);
    if (l.sweeps) l.dropInside(stayed);
    d.lead(0);
    d.countColumns();
    d.depths.clear();  // of other columns
    d.depthsBefore.clear();
    d.pocket.assign(d.pocket.size(), 0);   // it is owed, and comes in at the rim
    d.turn = 0;
    d.keepOut();
    return true;
}

Liquid& LiquidZone::liquid() { return d_->liquid; }
const Liquid& LiquidZone::liquid() const { return d_->liquid; }
void LiquidZone::surface(LiquidMesh& out, const World* world) {
    d_->liquid.surface(out);
    // near its edge the surface goes over into that of the height field
    const Liquid::Data& l = d_->liquid.data();
    const float x0 = float(l.drawn[0] - kPad) * l.h, z0 = float(l.drawn[1] - kPad) * l.h, x1 = float(l.drawn[2] - kPad + 1) * l.h, z1 = float(l.drawn[3] - kPad + 1) * l.h;
    const float wide = float(d_->rim * d_->part / 2) * l.h;
    for (size_t v = 0; v + LiquidMesh::kFloats <= out.vertices.size(); v += LiquidMesh::kFloats) {
        float* p = &out.vertices[v];
        const float e = minf(minf(p[0] - x0, x1 - p[0]), minf(p[2] - z0, z1 - p[2])) - 2 * l.h;
        if (e >= wide && d_->shown >= 1) continue;
        const int i = std::clamp(int(p[0] / l.h), 0, l.nx - 1) + kPad, k = std::clamp(int(p[2] / l.h), 0, l.nz - 1) + kPad;
        const float level = (l.rim.level[size_t(i + l.sx * k)] - float(kPad)) * l.h;
        if (std::fabs(p[1] - level) < 4 * l.h) p[1] += (1.0f - clampf(e / wide, 0.0f, 1.0f)) * (level - p[1]);
        p[1] = level + d_->shown * (p[1] - level);
    }
    // d_->turn calls have passed since the liquid stepped `every` of them ahead
    const int ahead = d_->turn == 0 ? 0 : d_->every - d_->turn;
    const float back = float(ahead) * l.lastDt / float(d_->every);
    struct Way { Vec3 lo, hi, x, y; Mat3 turn; };   // from where the water knows a body to where it is; m from the corner of the box
    std::vector<Way> ways;
    if (world) for (const Swimmer& b : l.swimmers) {
        if (!world->alive(b.id)) continue;
        const dim3::Body& now = world->data().bodies[size_t(b.slot)];
        const Vec3 x = (b.x0 - Vec3{kPad, kPad, kPad}) * l.h, y = (l.toGrid(now.x) - Vec3{kPad, kPad, kPad}) * l.h;
        if (lengthSq(y - x) > 4) continue;   // it was put elsewhere
        Way w{{}, {}, x, y, toMat3(now.q * conj(b.q0))};
        const Vec3 pad{kPad, kPad, kPad};
        w.lo = (Vec3{b.reach0[0], b.reach0[1], b.reach0[2]} - pad) * l.h; w.hi = (Vec3{b.reach0[3], b.reach0[4], b.reach0[5]} - pad) * l.h;
        ways.push_back(w);
    }
    if (ahead == 0 && ways.empty()) return;
    for (size_t v = 0; v + LiquidMesh::kFloats <= out.vertices.size(); v += LiquidMesh::kFloats) {
        float* p = &out.vertices[v];
        const Vec3 at{p[0], p[1], p[2]};
        float most = 0;
        Vec3 with;
        for (const Way& w : ways) {
            const Vec3 off = vmax(vmax(w.lo - at, at - w.hi), {});
            const float share = 1 - length(off) * (1 / 0.4f);
            if (share <= most) continue;
            most = share;
            with = w.y + mul(w.turn, at - w.x);
        }
        for (int a = 0; a < 3; ++a) p[a] -= back * p[6 + a];
        if (most > 0) for (int a = 0; a < 3; ++a) p[a] += most * ((&with.x)[a] - p[a]);
    }
    out.time -= double(back);
}
LiquidZone::Rect LiquidZone::rect() const {
    const DVec3 o = d_->liquid.desc().origin;
    const double wide = double(d_->w().dx), e = 0.5 * d_->rim * wide;
    return {o.x + e, o.z + e, o.x + d_->ni * wide - e, o.z + d_->nk * wide - e};
}
LiquidZone::Rect LiquidZone::core() const {
    const DVec3 o = d_->liquid.desc().origin;
    const double wide = double(d_->w().dx), e = d_->rim * wide;
    return {o.x + e, o.z + e, o.x + d_->ni * wide - e, o.z + d_->nk * wide - e};
}
int64_t LiquidZone::volumeUnits() const { return d_->outside() + d_->inside() * d_->per + owedUnits(); }
int64_t LiquidZone::owedUnits() const { return d_->total + (d_->w().inflow - d_->inflow) - d_->outside() - d_->inside() * d_->per; }
double LiquidZone::volume() const { return double(volumeUnits()) * d_->water->unitVolume(); }
uint64_t LiquidZone::stateHash() const {
    StateHash s;
    s.u64(d_->liquid.stateHash());
    s.u64(d_->water->stateHash());
    s.u64(uint64_t(d_->total));
    if (d_->every > 1) s.u64(uint64_t(d_->turn));
    return s.value();
}
size_t LiquidZone::memoryBytes() const {
    const Data& d = *d_;
    return sizeof(Data) + d.liquid.memoryBytes() + (d.column.capacity() + d.was.capacity() + d.depths.capacity() + d.depthsBefore.capacity()) * 4;
}
float LiquidZone::msTotal() const { return d_->ms; }

}  // namespace d3::phys::dim3
