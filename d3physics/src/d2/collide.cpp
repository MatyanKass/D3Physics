// D3 Physics 2D: from two shapes to the points where they touch.
#include "world_impl.h"

namespace d3::phys::d2 {

using namespace simd;

namespace {

D3_INLINE float lowest(F4 a) { alignas(16) float f[4]; store(f, a); return minf(minf(f[0], f[1]), minf(f[2], f[3])); }

// The corners and edges of a polygon that is turned and moved.
struct Placed { alignas(16) float x[8], y[8], nx[8], ny[8], d[8]; };

// The edge of P that Q is farthest outside of (or least inside), and how far.
D3_INLINE float widest(const float* nx, const float* ny, const float* d, int edges, const float* x, const float* y, int corners, int& edge) {
    alignas(16) float s[8] = {};
    for (int k = 0; k < edges; k += 4) {
        const F4 ax = load(nx + k), ay = load(ny + k);
        F4 low = ax * splat(x[0]) + ay * splat(y[0]);
        for (int i = 1; i < corners; ++i) low = min(low, ax * splat(x[i]) + ay * splat(y[i]));
        store(s + k, low - load(d + k));
    }
    float best = s[0];
    edge = 0;
    for (int i = 1; i < edges; ++i) if (s[i] > best) { best = s[i]; edge = i; }
    return best;
}
D3_INLINE float along(float nx, float ny, float d, const float* x, const float* y, int corners) {
    F4 low = splat(nx) * load(x) + splat(ny) * load(y);
    if (corners > 4) low = min(low, splat(nx) * load(x + 4) + splat(ny) * load(y + 4));
    return lowest(low) - d;
}

void one(LocalManifold& m, Vec2 n, Vec2 p, float s, uint32_t id) { m.n = n; m.count = 1; m.p[0] = p; m.s[0] = s; m.id[0] = id; }

// Disc (centre c, radius r) against a polygon, in the frame of the polygon; n points to the disc.
bool polygonDisc(const Shape& P, Vec2 c, float r, float margin, LocalManifold& m) {
    float best = -1e30f;
    int e = 0;
    for (int i = 0; i < P.count; ++i) {
        const float s = P.nx[i] * c.x + P.ny[i] * c.y - P.d[i];
        if (s > best) { best = s; e = i; }
    }
    m.gap = best - r;
    if (m.gap > margin) return false;
    const int f = e + 1 < P.count ? e + 1 : 0;
    const Vec2 v1{P.x[e], P.y[e]}, v2{P.x[f], P.y[f]}, edge = v2 - v1;
    Vec2 n{P.nx[e], P.ny[e]}, on = c - n * best;
    float s = best - r;
    if (best > 1e-6f) {  // outside: the nearest place may be a corner
        const bool first = dot(c - v1, edge) <= 0, second = dot(c - v2, edge) >= 0;
        if (first || second) {
            on = first ? v1 : v2;
            const Vec2 d = c - on;
            const float l = length(d);
            n = d * (1.0f / l);
            s = l - r;
            m.gap = s;
            if (s > margin) return false;
        }
    }
    one(m, n, on, s, uint32_t(e));
    return true;
}

}  // namespace

void collide(const Shape& a, const Shape& b, Vec2 p, Rot q, float margin, float slop, uint32_t& cache, LocalManifold& m) {
    m.count = 0;
    if (a.count == 0 && b.count == 0) {
        const Vec2 cb = p + rotate(q, b.at), d = cb - a.at;
        const float l = length(d), s = l - a.radius - b.radius;
        m.gap = s;
        if (s > margin) return;
        const Vec2 n = l > 1e-9f ? d * (1.0f / l) : Vec2{0, 1};
        one(m, n, a.at + n * a.radius, s, 0);
        return;
    }
    if (b.count == 0) { polygonDisc(a, p + rotate(q, b.at), b.radius, margin, m); return; }
    if (a.count == 0) {  // in the frame of B, then back
        if (!polygonDisc(b, invRotate(q, a.at - p), a.radius, margin, m)) return;
        const Vec2 n = rotate(q, m.n), on = p + rotate(q, m.p[0]);
        m.n = -n;
        m.p[0] = on + n * m.s[0];  // on A
        return;
    }

    Placed B;
    const F4 cc = splat(q.c), ss = splat(q.s), px = splat(p.x), py = splat(p.y);
    for (int k = 0; k < b.count; k += 4) {
        const F4 x = load(b.x + k), y = load(b.y + k), nx = load(b.nx + k), ny = load(b.ny + k);
        store(B.x + k, cc * x - ss * y + px);
        store(B.y + k, ss * x + cc * y + py);
        const F4 wx = cc * nx - ss * ny, wy = ss * nx + cc * ny;
        store(B.nx + k, wx);
        store(B.ny + k, wy);
        store(B.d + k, load(b.d + k) + wx * px + wy * py);
    }
    if (cache) {  // the edge that kept them apart last time often still does
        const int e = int((cache - 1) >> 1);
        const float s = (cache - 1) & 1 ? along(B.nx[e], B.ny[e], B.d[e], a.x, a.y, a.count) : along(a.nx[e], a.ny[e], a.d[e], B.x, B.y, b.count);
        if (s > margin) { m.gap = s; return; }
    }
    int ea = 0, eb = 0;
    const float sa = widest(a.nx, a.ny, a.d, a.count, B.x, B.y, b.count, ea);
    if (sa > margin) { cache = uint32_t(ea) * 2 + 1; m.gap = sa; return; }
    const float sb = widest(B.nx, B.ny, B.d, b.count, a.x, a.y, a.count, eb);
    if (sb > margin) { cache = uint32_t(eb) * 2 + 2; m.gap = sb; return; }
    cache = 0;
    m.gap = maxf(sa, sb);

    // Reference edge: of A unless B's is clearly better, so that the choice stays the same from
    // step to step. Incident edge: the one of the other polygon that looks at it most directly.
    const bool flip = sb > sa + 0.1f * slop;
    const float *rx = flip ? B.x : a.x, *ry = flip ? B.y : a.y, *ix = flip ? a.x : B.x, *iy = flip ? a.y : B.y;
    const float *inx = flip ? a.nx : B.nx, *iny = flip ? a.ny : B.ny;
    const int re = flip ? eb : ea, rn = flip ? b.count : a.count, in = flip ? a.count : b.count;
    const Vec2 n = flip ? Vec2{B.nx[eb], B.ny[eb]} : Vec2{a.nx[ea], a.ny[ea]};
    int ie = 0;
    float least = 1e30f;
    for (int i = 0; i < in; ++i) { const float d = n.x * inx[i] + n.y * iny[i]; if (d < least) { least = d; ie = i; } }
    const int rf = re + 1 < rn ? re + 1 : 0, jf = ie + 1 < in ? ie + 1 : 0;
    const Vec2 v1{rx[re], ry[re]}, v2{rx[rf], ry[rf]};
    Vec2 w[2] = {{ix[ie], iy[ie]}, {ix[jf], iy[jf]}};
    uint32_t ids[2] = {uint32_t(ie), uint32_t(jf)};
    const uint32_t base = uint32_t(re) << 16 | (flip ? 0x80000000u : 0u);
    const Vec2 t{-n.y, n.x};  // along the reference edge, from v1 to v2
    const float lo = dot(t, v1), hi = dot(t, v2), d0 = dot(t, w[0]), d1 = dot(t, w[1]);

    auto add = [&](Vec2 point, float s, uint32_t id) {  // point: on the incident polygon
        m.p[m.count] = flip ? point : point - n * s;
        m.s[m.count] = s;
        m.id[m.count++] = id | base;
    };
    if ((d0 < lo && d1 < lo) || (d0 > hi && d1 > hi)) {  // corner to corner
        const bool low = d0 < lo;
        const Vec2 corner = low ? v1 : v2, other = low ? (d0 > d1 ? w[0] : w[1]) : (d0 < d1 ? w[0] : w[1]);
        const uint32_t id = 0x1000u | (low ? 1u : 2u);
        const Vec2 d = other - corner;
        const float l = length(d);
        if (m.gap > 0 && l > 1e-6f) {
            if (l > margin) { m.gap = l; return; }
            const Vec2 dir = d * (1.0f / l);
            one(m, flip ? -dir : dir, flip ? other : corner, l, id | base);
        } else {
            m.n = flip ? -n : n;
            add(other, dot(n, d), id);
        }
        return;
    }
    // keep the part of the incident edge that lies between the ends of the reference edge
    for (int k = 0; k < 2; ++k) {
        const float dk = k ? d1 : d0, other = k ? d0 : d1;
        const Vec2 from = k ? Vec2{ix[jf], iy[jf]} : Vec2{ix[ie], iy[ie]}, to = k ? Vec2{ix[ie], iy[ie]} : Vec2{ix[jf], iy[jf]};
        if (dk < lo && other > dk) { w[k] = from + (to - from) * ((lo - dk) / (other - dk)); ids[k] |= 0x100u << k; }
        else if (dk > hi && other < dk) { w[k] = from + (to - from) * ((hi - dk) / (other - dk)); ids[k] |= 0x400u << k; }
    }
    m.n = flip ? -n : n;
    for (int k = 0; k < 2; ++k) {
        const float s = dot(n, w[k] - v1);
        if (s <= margin) add(w[k], s, ids[k]);
    }
}

}  // namespace d3::phys::d2
