#include "collide.h"

#include <algorithm>
#include <cmath>
#include <type_traits>

#include "d3/core/simd.h"

namespace d3::phys::dim3 {

namespace {

// A face is preferred over an edge, and last step's axis over a new one, unless the other is
// better by this much: switching back and forth would make a resting body tremble.
constexpr float kAxisTol = 0.002f;

// A face that is nearly as good as an edge is preferred, but then its polygon may miss the place
// where the bodies really touch. Then the points found are too shallow, or there are none.
bool misses(const LocalPoint* p, int count, float depth) {
    for (int i = 0; i < count; ++i) if (p[i].s <= depth + kAxisTol) return false;
    return count == 0 || depth < 0;
}
// Bodies that are still apart and show each other corners or edges: the two nearest points.
// false: they are so close that the direction between the points says nothing.
bool nearest(const ConvexPoints& a, const ConvexPoints& b, const Transform& x, float margin, LocalManifold& out) {
    const DistanceOut d = convexDistance(a, b, x);
    out.count = 0;
    out.gap = d.distance;
    if (!(d.distance > 1e-5f)) return false;
    if (d.distance > margin) return true;
    out.gap = 0;
    out.n = d.normal;
    out.count = 1;
    out.pts[0] = {d.pointA, d.distance, 0x20000000u};
    return true;
}

// Room for up to N of something, not cleared: clearing these arrays was a tenth of the time of two hulls.
template <class T, int N> struct Scratch {
    static_assert(std::is_trivially_copyable_v<T> && std::is_trivially_destructible_v<T>);
    alignas(T) unsigned char raw[size_t(N) * sizeof(T)];
    operator T*() { return reinterpret_cast<T*>(raw); }
    operator const T*() const { return reinterpret_cast<const T*>(raw); }
};

struct Mat { float m[3][3]; };  // m[i][j] = dot(axis i of A, axis j of B)

// ---------------------------------------------------------------- clipping

// A corner of the polygon being cut. `edge` names the edge that starts here: 0..63 an edge of the
// incident face, 64.. a side of the reference face. A corner is named by the two edges meeting in it.
struct ClipVert { float u, v, d; uint8_t edge; };

inline uint32_t cornerId(const ClipVert* p, int n, int i) { return (uint32_t(p[i ? i - 1 : n - 1].edge) << 8) | p[i].edge; }

// Keeps the part with sign * coordinate <= limit.
int clipSide(const ClipVert* in, int n, int axis, float sign, float limit, uint8_t label, ClipVert* out) {
    int m = 0;
    for (int i = 0; i < n; ++i) {
        const ClipVert& a = in[i];
        const ClipVert& b = in[i + 1 < n ? i + 1 : 0];
        const float da = sign * (axis ? a.v : a.u) - limit, db = sign * (axis ? b.v : b.u) - limit;
        if (da <= 0) out[m++] = a;
        if ((da < 0 && db > 0) || (da > 0 && db < 0)) {
            const float t = da / (da - db);
            out[m++] = {a.u + (b.u - a.u) * t, a.v + (b.v - a.v) * t, a.d + (b.d - a.d) * t, da < 0 ? label : a.edge};
        }
    }
    return m;
}

struct Vert3 { Vec3 p; uint8_t edge; };
int clipPlane(const Vert3* in, int n, Vec3 normal, float d, uint8_t label, Vert3* out) {
    int m = 0;
    for (int i = 0; i < n; ++i) {
        const Vert3& a = in[i];
        const Vert3& b = in[i + 1 < n ? i + 1 : 0];
        const float da = dot(normal, a.p) - d, db = dot(normal, b.p) - d;
        if (da <= 0) out[m++] = a;
        if ((da < 0 && db > 0) || (da > 0 && db < 0)) out[m++] = {lerp(a.p, b.p, da / (da - db)), da < 0 ? label : a.edge};
    }
    return m;
}

// ---------------------------------------------------------------- box against box

void boxFace(Vec3 e, Vec3 f, const Mat& r, Vec3 t, int axis, float margin, LocalManifold& out, bool bIsRef, bool corner = false) {
    // Reference face: axis of the box e; r[i][j] = dot(axis i of e, axis j of f); t: centre of f seen from e.
    const float sign = get(t, axis) < 0 ? -1.0f : 1.0f;
    const int ui = axis == 2 ? 0 : axis + 1, vi = axis == 0 ? 2 : axis - 1;  // cross(u, v) = +axis
    const float he = get(e, axis), hu = get(e, ui), hv = get(e, vi);
    // incident face of f: the one that looks most against the normal
    int j = 0;
    float best = std::fabs(r.m[axis][0]);
    for (int k = 1; k < 3; ++k) if (std::fabs(r.m[axis][k]) > best) { best = std::fabs(r.m[axis][k]); j = k; }
    const float side = sign * r.m[axis][j] > 0 ? -1.0f : 1.0f;
    const int j1 = j == 2 ? 0 : j + 1, j2 = j == 0 ? 2 : j - 1;
    const float ej = get(f, j) * side, e1 = get(f, j1), e2 = get(f, j2);
    auto row = [&](int i, float x[3]) { x[0] = get(t, i) + r.m[i][j] * ej; x[1] = r.m[i][j1] * e1; x[2] = r.m[i][j2] * e2; };
    float U[3], V[3], D[3];
    row(ui, U); row(vi, V); row(axis, D);
    ClipVert p[16], q[16];
    static const float s1[4] = {-1, 1, 1, -1}, s2[4] = {-1, -1, 1, 1};
    for (int k = 0; k < 4; ++k)
        p[k] = {U[0] + s1[k] * U[1] + s2[k] * U[2], V[0] + s1[k] * V[1] + s2[k] * V[2], sign * (D[0] + s1[k] * D[1] + s2[k] * D[2]) - he, uint8_t(k)};
    int n = clipSide(p, 4, 0, 1, hu, 64, q);
    n = clipSide(q, n, 0, -1, hu, 65, p);
    n = clipSide(p, n, 1, 1, hv, 66, q);
    n = clipSide(q, n, 1, -1, hv, 67, p);
    const uint32_t face = uint32_t(axis * 2 + (sign > 0 ? 1 : 0) + (bIsRef ? 6 : 0) + 1) << 24 | uint32_t(j * 2 + (side > 0 ? 1 : 0)) << 16;
    LocalPoint pts[16];
    int m = 0;
    setAt(out.n, axis, sign); setAt(out.n, ui, 0); setAt(out.n, vi, 0);
    if (corner) {  // the faces miss each other sideways: the deepest corner stands in for them
        const float c1 = sign * D[1] > 0 ? -1.0f : 1.0f, c2 = sign * D[2] > 0 ? -1.0f : 1.0f;
        p[0] = {U[0] + c1 * U[1] + c2 * U[2], V[0] + c1 * V[1] + c2 * V[2], sign * (D[0] + c1 * D[1] + c2 * D[2]) - he, 63};
        n = p[0].d < 0 ? 1 : 0;
    }
    for (int k = 0; k < n; ++k) {
        if (p[k].d > margin) continue;
        LocalPoint& o = pts[m++];
        setAt(o.p, ui, p[k].u); setAt(o.p, vi, p[k].v);
        // on the reference face for A = e, on the incident body for A = f
        setAt(o.p, axis, sign * (bIsRef ? he + p[k].d : he));
        o.s = p[k].d;
        o.id = face | cornerId(p, n, k);
    }
    out.count = m > 4 ? reducePoints(pts, m, out.n) : m;
    for (int k = 0; k < out.count; ++k) out.pts[k] = pts[k];
}

void boxBox(Vec3 a, Vec3 b, const Transform& x, float margin, uint32_t& cache, LocalManifold& out) {
    const Mat3 R = toMat3(x.q);
    const Vec3 t = x.p;
    Mat r{{{R.cx.x, R.cy.x, R.cz.x}, {R.cx.y, R.cy.y, R.cz.y}, {R.cx.z, R.cy.z, R.cz.z}}}, q;
    for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) q.m[i][j] = std::fabs(r.m[i][j]);
    const Vec3 tb = tmul(R, t);

    auto faceA = [&](int i) { return std::fabs(get(t, i)) - get(a, i) - (b.x * q.m[i][0] + b.y * q.m[i][1] + b.z * q.m[i][2]); };
    auto faceB = [&](int j) { return std::fabs(get(tb, j)) - get(b, j) - (a.x * q.m[0][j] + a.y * q.m[1][j] + a.z * q.m[2][j]); };
    auto edge = [&](int i, int j) {  // dot with cross(axis i of A, axis j of B)
        const float l2 = 1.0f - r.m[i][j] * r.m[i][j];
        if (l2 < 1e-4f) return -1e30f;  // parallel: the faces decide
        const int i1 = i == 2 ? 0 : i + 1, i2 = i == 0 ? 2 : i - 1, j1 = j == 2 ? 0 : j + 1, j2 = j == 0 ? 2 : j - 1;
        const float d = std::fabs(get(t, i2) * r.m[i1][j] - get(t, i1) * r.m[i2][j]);
        return (d - get(a, i1) * q.m[i2][j] - get(a, i2) * q.m[i1][j] - get(b, j1) * q.m[i][j2] - get(b, j2) * q.m[i][j1]) / std::sqrt(l2);
    };
    const uint32_t old = cache;  // 1..3 faces of A, 4..6 faces of B, 7..15 edge pairs
    if (old) {
        const float s = old < 4 ? faceA(int(old) - 1) : (old < 7 ? faceB(int(old) - 4) : edge(int(old - 7) / 3, int(old - 7) % 3));
        if (s > margin) { out.gap = s; return; }  // the axis that kept them apart last time still does
    }
    float best = -1e30f, bestPure = -1e30f, faces = -1e30f, edges = -1e30f;
    uint32_t code = 0, edgeCode = 0;
    auto consider = [&](float s, uint32_t c, float handicap) {
        const float v = s - handicap + (c == old ? kAxisTol : 0.0f);
        if (v > best) { best = v; bestPure = s; code = c; }
        if (c < 7) faces = maxf(faces, s); else if (s > edges) { edges = s; edgeCode = c; }
    };
    for (int i = 0; i < 3; ++i) { const float s = faceA(i); if (s > margin) { cache = uint32_t(i) + 1; out.gap = s; return; } consider(s, uint32_t(i) + 1, 0); }
    for (int j = 0; j < 3; ++j) { const float s = faceB(j); if (s > margin) { cache = uint32_t(j) + 4; out.gap = s; return; } consider(s, uint32_t(j) + 4, 0.25f * kAxisTol); }
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) {
            const float s = edge(i, j);
            if (s > margin) { cache = uint32_t(7 + i * 3 + j); out.gap = s; return; }
            consider(s, uint32_t(7 + i * 3 + j), kAxisTol);
        }
    auto apart = [&] {  // the lines of two edges may be closest beyond their ends
        Vec3 ca[8], cb[8];
        Convex A, B;
        A.type = B.type = ShapeType::Box;
        A.half = a; B.half = b;
        return nearest(pointsOf(A, ca), pointsOf(B, cb), x, margin, out);
    };
    if (code < 7) {
        auto face = [&](bool corner) {
            if (code < 4) { boxFace(a, b, r, t, int(code) - 1, margin, out, false, corner); return; }
            Mat rt;
            for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) rt.m[i][j] = r.m[j][i];
            boxFace(b, a, rt, -tb, int(code) - 4, margin, out, true, corner);
            out.n = -mul(R, out.n);
            for (int k = 0; k < out.count; ++k) out.pts[k].p = mul(R, out.pts[k].p) + t;
        };
        cache = code;
        face(false);
        if (!misses(out.pts, out.count, maxf(faces, edges))) return;
        if (maxf(faces, edges) > 0 && apart()) return;
        if (edges < faces - 1e-4f) { if (!out.count) face(true); return; }
        code = edgeCode;
        bestPure = edges;
    }
    cache = code;
    if (bestPure > 0 && apart()) return;
    // two edges cross
    const int i = int(code - 7) / 3, j = int(code - 7) % 3;
    const Vec3 dA{float(i == 0), float(i == 1), float(i == 2)}, dB = j == 0 ? R.cx : (j == 1 ? R.cy : R.cz);
    Vec3 n = normalize(cross(dA, dB));
    if (dot(n, t) < 0) n = -n;
    const Vec3 nb = tmul(R, n);
    Vec3 pa, pb;
    for (int k = 0; k < 3; ++k) {
        setAt(pa, k, k == i ? 0.0f : (get(n, k) > 0 ? get(a, k) : -get(a, k)));
        setAt(pb, k, k == j ? 0.0f : (get(nb, k) > 0 ? -get(b, k) : get(b, k)));
    }
    const Vec3 qb = mul(R, pb) + t, d = qb - pa;
    const float c = r.m[i][j], along = (dot(d, dA) - c * dot(d, dB)) / (1.0f - c * c);
    out.n = n;
    out.gap = 0;
    out.count = 1;
    out.pts[0].p = pa + dA * clampf(along, -get(a, i), get(a, i));
    out.pts[0].s = bestPure;
    out.pts[0].id = 0x40000000u | code << 8 | uint32_t(n.x > 0) | uint32_t(n.y > 0) << 1 | uint32_t(n.z > 0) << 2 | uint32_t(nb.x > 0) << 3 | uint32_t(nb.y > 0) << 4 | uint32_t(nb.z > 0) << 5;
}

// ---------------------------------------------------------------- hulls

// Corners as separate x, y, z rows, padded to a multiple of four with copies of the last one.
struct Cloud {
    alignas(16) float x[Hull::kMaxVerts + 4], y[Hull::kMaxVerts + 4], z[Hull::kMaxVerts + 4];
    Scratch<Vec3, Hull::kMaxVerts> v;
    int n = 0;
    void set(const Vec3* p, int count, const Mat3& R, Vec3 t) {
        n = count;
        for (int i = 0; i < count; ++i) { v[i] = mul(R, p[i]) + t; x[i] = v[i].x; y[i] = v[i].y; z[i] = v[i].z; }
        for (int i = count; i & 3; ++i) { x[i] = x[count - 1]; y[i] = y[count - 1]; z[i] = z[count - 1]; }
    }
    float lowest(Vec3 d) const {
        using namespace simd;
        const F4 dx = splat(d.x), dy = splat(d.y), dz = splat(d.z);
        F4 m = splat(1e30f);
        for (int i = 0; i < n; i += 4) m = min(load(x + i) * dx + load(y + i) * dy + load(z + i) * dz, m);
        alignas(16) float t[4];
        store(t, m);
        return minf(minf(t[0], t[1]), minf(t[2], t[3]));
    }
};

// The face of `h` that keeps the cloud farthest away.
float faceQuery(const HullView& h, const Cloud& c, float margin, int prefer, int& face) {
    float best = -1e30f, pure = -1e30f;
    for (int f = 0; f < h.faceCount; ++f) {
        const float s = c.lowest(h.normals[f]) - h.offsets[f];
        if (s > margin) { face = f; return s; }
        const float v = s + (f == prefer ? kAxisTol : 0.0f);
        if (v > best) { best = v; pure = s; face = f; }
    }
    return pure;
}

// The incident face: of the faces around the lowest corner `v` the one that looks most against n.
// (Not of all faces: a hull may have a flatter face elsewhere, and the touching corner would be lost.)
int incidentFace(const HullView& h, Vec3 n, int v) {
    int best = 0;
    float d = 1e30f;
    auto look = [&](int f) { const float x = dot(h.normals[f], n); if (x < d) { d = x; best = f; } };
    for (int i = 0; i < h.edgeCount; ++i) {
        const HullEdge& e = h.edges[i];
        if (e.v0 == v || e.v1 == v) { look(e.f0); look(e.f1); }
    }
    return best;
}
int lowestCorner(const Vec3* v, int count, Vec3 n) {
    int at = 0;
    float s = 1e30f;
    for (int i = 0; i < count; ++i) { const float x = dot(n, v[i]); if (x < s) { s = x; at = i; } }
    return at;
}

// Cuts the polygon `poly` by the sides of a face given as corners in order; keeps what is
// deeper than the margin below the plane (n, d).
int clipToFace(const Vert3* poly, int count, const Vec3* corners, int sides, Vec3 n, float d, float margin, LocalPoint* out) {
    Scratch<Vert3, Hull::kMaxVerts * 2 + 8> first, second;
    Vert3 *a = first, *b = second;
    int m = count;
    for (int i = 0; i < count; ++i) a[i] = poly[i];
    for (int i = 0; i < sides && m > 0; ++i) {
        const Vec3 p = corners[i], q = corners[i + 1 < sides ? i + 1 : 0];
        const Vec3 side = cross(q - p, n);
        m = clipPlane(a, m, side, dot(side, p), uint8_t(64 + i), b);
        std::swap(a, b);
    }
    int k = 0;
    for (int i = 0; i < m; ++i) {
        const float s = dot(n, a[i].p) - d;
        if (s > margin) continue;
        out[k].p = a[i].p;
        out[k].s = s;
        out[k].id = (uint32_t(a[i ? i - 1 : m - 1].edge) << 8) | a[i].edge;
        ++k;
    }
    return k;
}

// The faces of the best axis can miss each other sideways although the bodies overlap (a corner
// deep in a corner). Then the deepest corner of the second body stands in for the polygon.
int deepestCorner(const Vec3* v, int count, Vec3 n, float d, LocalPoint* out) {
    const int at = lowestCorner(v, count, n);
    const float s = dot(n, v[at]) - d;
    if (s >= 0) return 0;  // only beside each other: no contact
    out[0] = {v[at], s, 0x8000u | uint32_t(at)};
    return 1;
}

int faceCorners(const HullView& h, int f, Vec3* out) {
    const int b = h.faceStart[f], e = h.faceStart[f + 1];
    for (int i = b; i < e; ++i) out[i - b] = h.verts[h.faceVerts[i]];
    return e - b;
}
int facePoly(const HullView& h, int f, const Vec3* moved, Vert3* out) {
    const int b = h.faceStart[f], e = h.faceStart[f + 1];
    for (int i = b; i < e; ++i) out[i - b] = {moved[h.faceVerts[i]], uint8_t(i - b)};
    return e - b;
}

struct EdgeHit { float s = -1e30f; int a = -1, b = -1; Vec3 n; };

// Edge pairs whose Gauss arcs cross build a face of the Minkowski difference; only those can separate.
EdgeHit edgeQuery(const HullView& a, const HullView& b, const Mat3& R, const Vec3* bv, Vec3 centerA, float margin) {
    using namespace simd;
    EdgeHit out;
    constexpr int kMax = 256;
    alignas(16) float ex[kMax], ey[kMax], ez[kMax], cx[kMax], cy[kMax], cz[kMax], dx[kMax], dy[kMax], dz[kMax], px[kMax], py[kMax], pz[kMax];
    const int nb = b.edgeCount;
    Scratch<Vec3, 256> turned;  // the normals of B, inwards, seen from A
    for (int k = 0; k < b.faceCount; ++k) turned[k] = -mul(R, b.normals[k]);
    for (int j = 0; j < ((nb + 3) & ~3); ++j) {
        const HullEdge& e = b.edges[j < nb ? j : nb - 1];
        const Vec3 d = bv[e.v1] - bv[e.v0], c = turned[e.f0], f = turned[e.f1];
        ex[j] = d.x; ey[j] = d.y; ez[j] = d.z;
        cx[j] = c.x; cy[j] = c.y; cz[j] = c.z;
        dx[j] = f.x; dy[j] = f.y; dz[j] = f.z;
        px[j] = bv[e.v0].x; py[j] = bv[e.v0].y; pz[j] = bv[e.v0].z;
    }
    for (int i = 0; i < a.edgeCount; ++i) {
        const HullEdge& e = a.edges[i];
        const Vec3 p = a.verts[e.v0], ea = a.verts[e.v1] - p, na = a.normals[e.f0], nb2 = a.normals[e.f1];
        const V3x4 E = splat3(ea.x, ea.y, ea.z), A = splat3(na.x, na.y, na.z), B = splat3(nb2.x, nb2.y, nb2.z);
        for (int j = 0; j < nb; j += 4) {
            const V3x4 C{load(cx + j), load(cy + j), load(cz + j)}, D{load(dx + j), load(dy + j), load(dz + j)}, F{load(ex + j), load(ey + j), load(ez + j)};
            const F4 cba = dot(C, E), dba = dot(D, E), adc = dot(A, F), bdc = dot(B, F);
            // the arcs cross on the same side of the sphere
            int hits = bits((cba * dba < zero()) & (adc * bdc < zero()) & (cba * bdc > zero()));
            if (!hits) continue;
            if (j + 4 > nb) hits &= (1 << (nb - j)) - 1;
            for (int k = 0; k < 4; ++k) {
                if (!((hits >> k) & 1)) continue;
                const Vec3 eb{ex[j + k], ey[j + k], ez[j + k]};
                Vec3 n = cross(ea, eb);
                const float l2 = lengthSq(n);
                if (l2 < 1e-4f * lengthSq(ea) * lengthSq(eb)) continue;  // nearly parallel
                n = n * (1.0f / std::sqrt(l2));
                if (dot(n, p - centerA) < 0) n = -n;
                const float s = dot(n, Vec3{px[j + k], py[j + k], pz[j + k]} - p);
                if (s > out.s) { out = {s, i, j + k, n}; if (s > margin) return out; }
            }
        }
    }
    return out;
}

Vec3 middle(const HullView& h) {
    Vec3 c;
    for (int i = 0; i < h.vertCount; ++i) c += h.verts[i];
    return c * (1.0f / float(h.vertCount));
}

// The closest points of two lines p + s*d and q + t*e; returns the one on the first.
Vec3 lineLine(Vec3 p, Vec3 d, Vec3 q, Vec3 e) {
    const Vec3 r = q - p;
    const float a = dot(d, d), b = dot(d, e), c = dot(e, e), den = a * c - b * b;
    if (!(den > 0)) return p;
    return p + d * clampf((dot(r, d) * c - dot(r, e) * b) / den, 0, 1);
}

void hullHull(const HullView& a, const HullView& b, const Transform& x, float margin, uint32_t& cache, LocalManifold& out) {
    // cache: 0 nothing; 1 + face of A; 1001 + face of B
    const Mat3 R = toMat3(x.q);
    const Mat3 Rt{{R.cx.x, R.cy.x, R.cz.x}, {R.cx.y, R.cy.y, R.cz.y}, {R.cx.z, R.cy.z, R.cz.z}};
    const Vec3 tInv = -tmul(R, x.p);
    Cloud ca, cb;  // A seen from B, B seen from A
    const int old = int(cache);
    cb.set(b.verts, b.vertCount, R, x.p);
    if (old > 0 && old <= 1000 && old - 1 < a.faceCount) {
        out.gap = cb.lowest(a.normals[old - 1]) - a.offsets[old - 1];
        if (out.gap > margin) return;
    }
    ca.set(a.verts, a.vertCount, Rt, tInv);
    if (old > 1000 && old - 1001 < b.faceCount) {
        out.gap = ca.lowest(b.normals[old - 1001]) - b.offsets[old - 1001];
        if (out.gap > margin) return;
    }
    out.gap = 0;
    int fa = 0, fb = 0;
    const float sa = faceQuery(a, cb, margin, old > 0 && old <= 1000 ? old - 1 : -1, fa);
    if (sa > margin) { cache = uint32_t(fa) + 1; out.gap = sa; return; }
    const float sb = faceQuery(b, ca, margin, old > 1000 ? old - 1001 : -1, fb);
    if (sb > margin) { cache = uint32_t(fb) + 1001; out.gap = sb; return; }
    const EdgeHit e = edgeQuery(a, b, R, cb.v, middle(a), margin);
    if (e.s > margin) { cache = 0; out.gap = e.s; return; }
    const float prefA = old > 0 && old <= 1000 ? kAxisTol : 0, prefB = old > 1000 ? kAxisTol : 0;
    const float faces = maxf(sa, sb), depth = maxf(faces, e.s);
    auto crossing = [&] {
        const HullEdge& ea = a.edges[e.a];
        const HullEdge& eb = b.edges[e.b];
        const Vec3 p = a.verts[ea.v0], q = cb.v[eb.v0];
        cache = 0;
        out.n = e.n;
        out.gap = 0;
        out.count = 1;
        out.pts[0] = {lineLine(p, a.verts[ea.v1] - p, q, cb.v[eb.v1] - q), e.s, 0x40000000u | uint32_t(e.a) << 8 | uint32_t(e.b)};
    };
    auto apart = [&] { return nearest({a.verts, a.vertCount, 0}, {b.verts, b.vertCount, 0}, x, margin, out); };
    if (e.a >= 0 && e.s > faces + kAxisTol) {
        cache = 0;
        if (!(e.s > 0 && apart())) crossing();  // the lines of two edges may be closest beyond their ends
        return;
    }
    // true: the polygon was no good and something better is in `out`
    auto better = [&](const LocalPoint* p, int m) {
        if (!misses(p, m, depth)) return false;
        if (depth > 0 && apart()) return true;
        if (e.a >= 0 && e.s >= faces - 1e-4f) crossing();
        else return false;
        return true;
    };
    Scratch<Vert3, Hull::kMaxVerts> poly;
    Scratch<Vec3, Hull::kMaxVerts> corners;
    Scratch<LocalPoint, Hull::kMaxVerts * 2 + 8> pts;
    if (sa + prefA >= sb + prefB - 0.25f * kAxisTol) {
        const Vec3 n = a.normals[fa];
        const int inc = incidentFace(b, mul(Rt, n), lowestCorner(cb.v, cb.n, n));
        int m = clipToFace(poly, facePoly(b, inc, cb.v, poly), corners, faceCorners(a, fa, corners), n, a.offsets[fa], margin, pts);
        cache = uint32_t(fa) + 1;
        if (better(pts, m)) return;
        if (!m) m = deepestCorner(cb.v, cb.n, n, a.offsets[fa], pts);
        out.n = n;
        for (int i = 0; i < m; ++i) { pts[i].p -= n * pts[i].s; pts[i].id |= uint32_t(fa + 1) << 16; }
        out.count = m > 4 ? reducePoints(pts, m, n) : m;
    } else {
        const Vec3 n = b.normals[fb];
        const int inc = incidentFace(a, mul(R, n), lowestCorner(ca.v, ca.n, n));
        int m = clipToFace(poly, facePoly(a, inc, ca.v, poly), corners, faceCorners(b, fb, corners), n, b.offsets[fb], margin, pts);
        cache = uint32_t(fb) + 1001;
        if (better(pts, m)) return;
        if (!m) m = deepestCorner(ca.v, ca.n, n, b.offsets[fb], pts);
        out.count = m > 4 ? reducePoints(pts, m, n) : m;
        out.n = -mul(R, n);
        for (int i = 0; i < out.count; ++i) { pts[i].p = mul(R, pts[i].p) + x.p; pts[i].id |= uint32_t(fb + 1) << 16 | 0x80000000u; }
    }
    for (int i = 0; i < out.count; ++i) out.pts[i] = pts[i];
}

// ---------------------------------------------------------------- round shapes

void ballBall(Vec3 a, float ra, Vec3 b, float rb, float margin, LocalManifold& out, uint32_t id = 1) {
    const Vec3 d = b - a;
    const float l2 = lengthSq(d), reach = ra + rb + margin, l = std::sqrt(l2);
    if (l2 > reach * reach) { out.gap = l - ra - rb; return; }
    out.n = l > 1e-9f ? d * (1.0f / l) : Vec3{0, 1, 0};
    out.count = 1;
    out.pts[0] = {a + out.n * ra, l - ra - rb, id};
}

Vec3 onSegment(Vec3 p, float half) { return {0, clampf(p.y, -half, half), 0}; }

struct SegHit { Vec3 a, b; float d2 = 0, s = 0, t = 0; };
SegHit segSeg(Vec3 p1, Vec3 q1, Vec3 p2, Vec3 q2) {
    const Vec3 d1 = q1 - p1, d2 = q2 - p2, r = p1 - p2;
    const float a = lengthSq(d1), e = lengthSq(d2), f = dot(d2, r);
    float s = 0, t = 0;
    if (a <= 1e-12f && e <= 1e-12f) {}
    else if (a <= 1e-12f) t = clampf(f / e, 0, 1);
    else {
        const float c = dot(d1, r);
        if (e <= 1e-12f) s = clampf(-c / a, 0, 1);
        else {
            const float b = dot(d1, d2), den = a * e - b * b;
            s = den > 1e-9f * a * e ? clampf((b * f - c * e) / den, 0, 1) : 0.0f;
            t = (b * s + f) / e;
            if (t < 0) { t = 0; s = clampf(-c / a, 0, 1); }
            else if (t > 1) { t = 1; s = clampf((b - c) / a, 0, 1); }
        }
    }
    SegHit h;
    h.a = p1 + d1 * s; h.b = p2 + d2 * t; h.s = s; h.t = t;
    h.d2 = lengthSq(h.b - h.a);
    return h;
}

void capsuleCapsule(float ha, float ra, float hb, float rb, const Transform& x, float margin, LocalManifold& out) {
    const Vec3 p1{0, -ha, 0}, q1{0, ha, 0}, axis = rotate(x.q, Vec3{0, hb, 0}), p2 = x.p - axis, q2 = x.p + axis;
    const SegHit h = segSeg(p1, q1, p2, q2);
    const float reach = ra + rb + margin;
    if (h.d2 > reach * reach) { out.gap = std::sqrt(h.d2) - ra - rb; return; }
    // Nearly parallel: two points, at the ends of the common stretch, hold a capsule lying on another.
    const float sinSq = axis.x * axis.x + axis.z * axis.z, full = lengthSq(axis);
    if (full > 0 && ha > 0 && sinSq < 0.0025f * full && h.d2 > 1e-8f) {
        const float lo = maxf(-ha, minf(p2.y, q2.y)), hi = minf(ha, maxf(p2.y, q2.y));
        if (hi - lo > 0.1f * minf(ha, hb)) {
            const float l = std::sqrt(h.d2);
            const Vec3 n = (h.b - h.a) * (1.0f / l);
            out.n = n;
            for (int k = 0; k < 2; ++k) {
                const float y = k ? hi : lo;
                const Vec3 b = p2 + (q2 - p2) * ((y - p2.y) / (q2.y - p2.y));
                // each end like a ball on a ball: crossed a little, they are not opposite each other
                const Vec3 c{0, y, 0}, d = b - c;
                const float l2 = length(d), s = (dot(n, d) < 0 ? -l2 : l2) - ra - rb;
                if (s <= margin) out.pts[out.count++] = {c + (l2 > 1e-6f ? d * ((dot(n, d) < 0 ? -ra : ra) / l2) : n * ra), s, uint32_t(k) + 2};
            }
            if (out.count) return;
        }
    }
    ballBall(h.a, ra, h.b, rb, margin, out);
}

void ballBox(float r, Vec3 half, const Transform& x, float margin, LocalManifold& out) {
    // the centre of the ball seen from the box
    const Vec3 c = -invRotate(x.q, x.p);
    const Vec3 q{clampf(c.x, -half.x, half.x), clampf(c.y, -half.y, half.y), clampf(c.z, -half.z, half.z)};
    const Vec3 d = c - q;
    const float l2 = lengthSq(d);
    if (l2 > (r + margin) * (r + margin)) { out.gap = std::sqrt(l2) - r; return; }
    Vec3 n;  // from the box to the ball
    float s;
    if (l2 > 1e-12f) { const float l = std::sqrt(l2); n = d * (1.0f / l); s = l - r; }
    else {
        const Vec3 gap{half.x - std::fabs(c.x), half.y - std::fabs(c.y), half.z - std::fabs(c.z)};
        const int k = gap.x <= gap.y && gap.x <= gap.z ? 0 : (gap.y <= gap.z ? 1 : 2);
        setAt(n, k, get(c, k) < 0 ? -1.0f : 1.0f);
        s = -get(gap, k) - r;
    }
    out.n = -rotate(x.q, n);
    out.count = 1;
    out.pts[0] = {out.n * r, s, 1};
}

bool insideFace(const HullView& h, int f, Vec3 p, float tol) {
    const int b = h.faceStart[f], e = h.faceStart[f + 1];
    for (int i = b; i < e; ++i) {
        const Vec3 v = h.verts[h.faceVerts[i]], w = h.verts[h.faceVerts[i + 1 < e ? i + 1 : b]];
        const Vec3 side = cross(w - v, h.normals[f]);
        if (dot(side, p - v) > tol * length(side)) return false;
    }
    return true;
}

void ballHull(float r, const HullView& h, const Transform& x, float margin, LocalManifold& out) {
    const Vec3 c = -invRotate(x.q, x.p);
    float best = -1e30f;
    int face = 0;
    for (int f = 0; f < h.faceCount; ++f) {
        const float s = dot(h.normals[f], c) - h.offsets[f];
        if (s > r + margin) { out.gap = s - r; return; }
        if (s > best) { best = s; face = f; }
    }
    Vec3 n = h.normals[face];
    float s = best - r;
    if (best > 1e-6f && !insideFace(h, face, c, 0)) {
        const DistanceOut d = convexDistance({h.verts, h.vertCount, 0}, {&c, 1, 0}, Transform{});
        if (d.distance > r + margin) { out.gap = d.distance - r; return; }
        if (d.distance > 1e-6f) { n = d.normal; s = d.distance - r; }
    }
    out.n = -rotate(x.q, n);
    out.count = 1;
    out.pts[0] = {out.n * r, s, 1};
}

// A segment p-q with a radius against a hull, all in the frame of the hull. The normal of the
// result points from the hull to the segment, `core` are points on the segment.
struct SegManifold { Vec3 n; int count = 0; float gap = 0; Vec3 core[2]; float s[2]; uint32_t id[2]; };
void segmentHull(Vec3 p, Vec3 q, float r, const HullView& h, float margin, SegManifold& out) {
    const Vec3 seg[2] = {p, q};
    const DistanceOut d = convexDistance({h.verts, h.vertCount, 0}, {seg, 2, 0}, Transform{});
    if (d.distance > r + margin) { out.gap = d.distance - r; return; }
    const bool apart = d.distance > 1e-5f;
    int face = 0;
    float best = -1e30f;
    for (int f = 0; f < h.faceCount; ++f) {
        const float v = apart ? dot(h.normals[f], d.normal) : minf(dot(h.normals[f], p), dot(h.normals[f], q)) - h.offsets[f];
        if (v > best) { best = v; face = f; }
    }
    if (!apart) {  // the axis itself is inside: the way out may lead over an edge of the hull
        const Vec3 dir = q - p;
        float se = best + kAxisTol;
        int at = -1;
        Vec3 en;
        for (int i = 0; i < h.edgeCount; ++i) {
            const HullEdge& e = h.edges[i];
            const Vec3 v = h.verts[e.v0], g = h.verts[e.v1] - v;
            Vec3 a = cross(dir, g);
            const float l2 = lengthSq(a);
            if (l2 < 1e-4f * lengthSq(dir) * lengthSq(g)) continue;
            if (dot(a, h.normals[e.f0] + h.normals[e.f1]) < 0) a = -a;
            if (dot(a, cross(g, h.normals[e.f0])) < 0 || dot(a, cross(h.normals[e.f1], g)) < 0) continue;  // not a support direction here
            a = a * (1.0f / std::sqrt(l2));
            const float s = dot(a, p - v);
            if (s > se) { se = s; at = i; en = a; }
        }
        if (at >= 0) {
            const HullEdge& e = h.edges[at];
            const SegHit s = segSeg(p, q, h.verts[e.v0], h.verts[e.v1]);
            out.n = en; out.count = 1; out.core[0] = s.a; out.s[0] = se - r; out.id[0] = 0x4000u | uint32_t(at);
            return;
        }
    }
    // cut the segment by the sides of the face: a capsule lying on a face touches at two points
    const Vec3 n = h.normals[face];
    float t0 = 0, t1 = 1;
    const int b = h.faceStart[face], e = h.faceStart[face + 1];
    for (int i = b; i < e && t0 <= t1; ++i) {
        const Vec3 v = h.verts[h.faceVerts[i]], w = h.verts[h.faceVerts[i + 1 < e ? i + 1 : b]];
        const Vec3 side = cross(w - v, n);
        const float da = dot(side, p - v), db = dot(side, q - v);
        if (da > 0 && db > 0) { t0 = 1; t1 = 0; break; }
        if (da > 0) t0 = maxf(t0, da / (da - db)); else if (db > 0) t1 = minf(t1, da / (da - db));
    }
    if (t0 <= t1) {
        const Vec3 a = lerp(p, q, t0), c = lerp(p, q, t1);
        const float sa = dot(n, a) - h.offsets[face] - r, sc = dot(n, c) - h.offsets[face] - r;
        if (!apart || (best > 0.998f && minf(sa, sc) <= d.distance - r + kAxisTol)) {
            out.n = n;
            if (sa <= margin) { out.core[out.count] = a; out.s[out.count] = sa; out.id[out.count++] = uint32_t(face) << 8 | 2; }
            if (sc <= margin && t1 - t0 > 1e-3f) { out.core[out.count] = c; out.s[out.count] = sc; out.id[out.count++] = uint32_t(face) << 8 | 3; }
            if (out.count) return;
        }
    }
    out.count = 1;
    out.id[0] = 1;
    if (apart) { out.n = d.normal; out.core[0] = d.pointB; out.s[0] = d.distance - r; }
    else {
        const bool first = dot(n, p) < dot(n, q);
        out.n = n; out.core[0] = first ? p : q; out.s[0] = best - r;
    }
}

void capsuleHull(float half, float r, const HullView& h, const Transform& hInA, float margin, LocalManifold& out) {
    const Vec3 c = -invRotate(hInA.q, hInA.p), axis = invRotate(hInA.q, Vec3{0, half, 0});
    SegManifold m;
    segmentHull(c - axis, c + axis, r, h, margin, m);
    out.gap = m.gap;
    if (!m.count) return;
    out.n = -rotate(hInA.q, m.n);
    out.count = m.count;
    for (int i = 0; i < m.count; ++i) out.pts[i] = {rotate(hInA.q, m.core[i]) + hInA.p + out.n * r, m.s[i], m.id[i]};
}
void hullCapsule(const HullView& h, float half, float r, const Transform& cInH, float margin, LocalManifold& out) {
    const Vec3 axis = rotate(cInH.q, Vec3{0, half, 0});
    SegManifold m;
    segmentHull(cInH.p - axis, cInH.p + axis, r, h, margin, m);
    out.gap = m.gap;
    out.n = m.n;
    out.count = m.count;
    for (int i = 0; i < m.count; ++i) out.pts[i] = {m.core[i] - m.n * (r + m.s[i]), m.s[i], m.id[i]};
}

// ---------------------------------------------------------------- facets

struct FacetEdges { Vec3 out[4]; };  // unit, in the plane, away from the facet
FacetEdges edgesOf(const Facet& f) {
    FacetEdges e;
    for (int k = 0; k < f.count; ++k) e.out[k] = normalize(cross(f.v[k + 1 < f.count ? k + 1 : 0] - f.v[k], f.n));
    return e;
}
// Would a push along m (from the facet towards the body) lean over an edge that does not stick out?
bool leansOverFlat(const Facet& f, const FacetEdges& e, Vec3 m) {
    for (int k = 0; k < f.count; ++k)
        if (!((f.edgeFlags >> k) & 1) && dot(m, e.out[k]) > 0.005f) return true;
    return false;
}

void ballFacet(float r, const Facet& f, float margin, LocalManifold& out) {
    // the ball sits in the origin
    const float h = -dot(f.n, f.v[0]);
    if (h > r + margin || h < -r) return;
    const FacetEdges e = edgesOf(f);
    float worst = -1e30f;
    for (int k = 0; k < f.count; ++k) worst = maxf(worst, -dot(e.out[k], f.v[k]));
    const uint32_t id = uint32_t(f.index) << 4;
    if (worst <= 1e-4f) {  // over the facet; the hair of tolerance closes the seams
        out.n = -f.n; out.count = 1; out.pts[0] = {out.n * r, h - r, id};
        return;
    }
    if (h < 0) return;
    float best = 1e30f;
    Vec3 q;
    for (int k = 0; k < f.count; ++k) {
        const Vec3 a = f.v[k], d = f.v[k + 1 < f.count ? k + 1 : 0] - a;
        const Vec3 p = a + d * clampf(-dot(a, d) / lengthSq(d), 0, 1);
        const float l2 = lengthSq(p);
        if (l2 < best) { best = l2; q = p; }
    }
    if (best > (r + margin) * (r + margin)) return;
    const float l = std::sqrt(best);
    const Vec3 n = l > 1e-9f ? q * (1.0f / l) : -f.n;
    if (leansOverFlat(f, e, -n)) return;  // the neighbour across that edge is closer and reports it
    out.n = n; out.count = 1; out.pts[0] = {n * r, l - r, id | 1};
}

void capsuleFacet(float half, float r, const Facet& f, float margin, LocalManifold& out) {
    const Vec3 p{0, -half, 0}, q{0, half, 0};
    const float d = dot(f.n, f.v[0]), hp = dot(f.n, p) - d, hq = dot(f.n, q) - d;
    if (minf(hp, hq) > r + margin || hp + hq < 0) return;  // the middle must be in front
    const FacetEdges e = edgesOf(f);
    float t0 = 0, t1 = 1;
    for (int k = 0; k < f.count; ++k) {
        const float a = dot(e.out[k], p - f.v[k]) - 1e-4f, b = dot(e.out[k], q - f.v[k]) - 1e-4f;
        if (a > 0 && b > 0) { t0 = 1; t1 = 0; break; }
        if (a > 0) t0 = maxf(t0, a / (a - b)); else if (b > 0) t1 = minf(t1, a / (a - b));
    }
    const uint32_t id = uint32_t(f.index) << 4;
    const bool over = t0 <= t1;
    const float h0 = hp + (hq - hp) * t0, h1 = hp + (hq - hp) * t1;
    // an edge of the facet may be closer than its plane
    float best = 1e30f;
    SegHit hit;
    for (int k = 0; k < f.count; ++k) {
        const SegHit s = segSeg(p, q, f.v[k], f.v[k + 1 < f.count ? k + 1 : 0]);
        if (s.d2 < best) { best = s.d2; hit = s; }
    }
    const float l = std::sqrt(best);
    const Vec3 n = l > 1e-6f ? (hit.b - hit.a) * (1.0f / l) : -f.n;
    const bool edgeWins = l > 1e-6f && (!over || l < minf(h0, h1) - kAxisTol) && dot(n, f.n) < 0;
    if (edgeWins && !leansOverFlat(f, e, -n)) {
        if (l <= r + margin) { out.n = n; out.count = 1; out.pts[0] = {hit.a + n * r, l - r, id | 1}; }
        return;
    }
    if (!over) return;
    out.n = -f.n;
    if (h0 - r <= margin && h0 > -r) out.pts[out.count++] = {lerp(p, q, t0) - f.n * r, h0 - r, id | 2};
    if (t1 - t0 > 1e-3f && h1 - r <= margin && h1 > -r) out.pts[out.count++] = {lerp(p, q, t1) - f.n * r, h1 - r, id | 3};
}

void hullFacet(const HullView& h, Vec3 center, const Facet& f, float margin, LocalManifold& out) {
    using namespace simd;
    const float d = dot(f.n, f.v[0]);
    if (dot(f.n, center) < d) return;  // behind the surface
    // the plane of the facet
    float sf = 1e30f;
    int low = 0;
    for (int i = 0; i < h.vertCount; ++i) { const float s = dot(f.n, h.verts[i]) - d; if (s < sf) { sf = s; low = i; } }
    if (sf > margin) return;
    // the faces of the hull
    float sh = -1e30f;
    int face = 0;
    for (int k = 0; k < h.faceCount; ++k) {
        float s = 1e30f;
        for (int i = 0; i < f.count; ++i) s = minf(s, dot(h.normals[k], f.v[i]));
        s -= h.offsets[k];
        if (s > margin) return;
        if (s > sh) { sh = s; face = k; }
    }
    const FacetEdges e = edgesOf(f);
    // edge against edge, four facet edges at once
    float se = -1e30f;
    Vec3 en;
    int eh = -1, ef = -1;
    {
        alignas(16) float ex[4], ey[4], ez[4], ox[4], oy[4], oz[4], vx[4], vy[4], vz[4];
        for (int k = 0; k < 4; ++k) {
            const int i = k < f.count ? k : f.count - 1;
            const Vec3 g = f.v[i + 1 < f.count ? i + 1 : 0] - f.v[i];
            ex[k] = g.x; ey[k] = g.y; ez[k] = g.z;
            ox[k] = e.out[i].x; oy[k] = e.out[i].y; oz[k] = e.out[i].z;
            vx[k] = f.v[i].x; vy[k] = f.v[i].y; vz[k] = f.v[i].z;
        }
        const V3x4 F{load(ex), load(ey), load(ez)}, O{load(ox), load(oy), load(oz)}, W{load(vx), load(vy), load(vz)};
        const F4 fl2 = dot(F, F);
        for (int i = 0; i < h.edgeCount; ++i) {
            const HullEdge& he = h.edges[i];
            const Vec3 p = h.verts[he.v0], g = h.verts[he.v1] - p, n0 = h.normals[he.f0], n1 = h.normals[he.f1];
            const V3x4 G = splat3(g.x, g.y, g.z);
            V3x4 a = cross(G, F);
            // from the hull to the facet: against the outward direction of the facet edge
            const M4 flip = dot(a, O) > zero();
            a = select(flip, V3x4{-a.x, -a.y, -a.z}, a);
            const F4 l2 = dot(a, a);
            // inside the arc between the two hull normals? (both beside n0 and n1, seen along the edge)
            const Vec3 c0 = cross(g, n0), c1 = cross(n1, g);  // point from n0 towards n1 and back
            const M4 ok = (dot(a, splat3(c0.x, c0.y, c0.z)) >= zero()) & (dot(a, splat3(c1.x, c1.y, c1.z)) >= zero()) & (l2 > splat(1e-4f * lengthSq(g)) * fl2);
            const int hits = bits(ok);
            if (!hits) continue;
            const F4 s = (dot(a, W) - dot(a, splat3(p.x, p.y, p.z))) / sqrt(l2);
            alignas(16) float sv[4];
            store(sv, s);
            for (int k = 0; k < f.count; ++k)
                if (((hits >> k) & 1) && sv[k] > se) {
                    se = sv[k]; eh = i; ef = k;
                    en = normalize(Vec3{lane(a.x, k), lane(a.y, k), lane(a.z, k)});
                }
        }
        if (se > margin) return;
    }
    const uint32_t id = uint32_t(f.index) << 16;
    Scratch<LocalPoint, Hull::kMaxVerts * 2 + 8> pts;
    Scratch<Vert3, Hull::kMaxVerts> poly;
    Scratch<Vec3, Hull::kMaxVerts> corners;
    const bool edgeFree = eh >= 0 && !leansOverFlat(f, e, -en);
    auto crossing = [&] {
        const HullEdge& he = h.edges[eh];
        const Vec3 p = h.verts[he.v0], q = f.v[ef];
        out.n = en; out.gap = 0; out.count = 1;
        out.pts[0] = {lineLine(p, h.verts[he.v1] - p, q, f.v[ef + 1 < f.count ? ef + 1 : 0] - q), se, id | 0x8000u | uint32_t(eh) << 2 | uint32_t(ef)};
    };
    const float depth = maxf(maxf(sf, sh), se);
    auto apart = [&] {
        if (!nearest({h.verts, h.vertCount, 0}, {f.v, f.count, 0}, {}, margin, out)) return false;
        if (out.count && (dot(out.n, f.n) >= 0 || leansOverFlat(f, e, -out.n))) out.count = 0;
        if (out.count) out.pts[0].id = id | 0x7FFFu;
        return true;
    };
    if (edgeFree && se > maxf(sf, sh) + kAxisTol) { if (!(se > 0 && apart())) crossing(); return; }
    int m = 0;
    if (sh > sf + kAxisTol && !leansOverFlat(f, e, -h.normals[face])) {
        for (int i = 0; i < f.count; ++i) poly[i] = {f.v[i], uint8_t(i)};
        const Vec3 n = h.normals[face];
        m = clipToFace(poly, f.count, corners, faceCorners(h, face, corners), n, h.offsets[face], margin, pts);
        out.n = n;
        for (int i = 0; i < m; ++i) { pts[i].p -= n * pts[i].s; pts[i].id = id ^ pts[i].id; }
    } else {
        const int inc = incidentFace(h, f.n, low);
        m = clipToFace(poly, facePoly(h, inc, h.verts, poly), f.v, f.count, f.n, d, margin, pts);
        out.n = -f.n;
        for (int i = 0; i < m; ++i) pts[i].id = id ^ pts[i].id ^ 0x4000u;
    }
    if (misses(pts, m, depth)) {
        if (depth > 0 && apart()) return;
        if (edgeFree && se >= maxf(sf, sh) - 1e-4f) { crossing(); return; }
    }
    out.count = m > 4 ? reducePoints(pts, m, out.n) : m;
    for (int i = 0; i < out.count; ++i) out.pts[i] = pts[i];
}

}  // namespace

// ---------------------------------------------------------------- public

int reducePoints(LocalPoint* pts, int count, Vec3 n) {
    if (count <= 4) return count;
    // 1: the farthest along a fixed direction (a steady choice); 2: the farthest from it;
    // 3 and 4: the farthest on either side of the line between them.
    Vec3 t1, t2;
    basis(n, t1, t2);
    int a = 0;
    float best = -1e30f;
    for (int i = 0; i < count; ++i) { const float v = dot(t1, pts[i].p) + 0.1f * dot(t2, pts[i].p); if (v > best) { best = v; a = i; } }
    int b = a;
    best = -1;
    for (int i = 0; i < count; ++i) { const float v = lengthSq(pts[i].p - pts[a].p); if (v > best) { best = v; b = i; } }
    const Vec3 side = cross(n, pts[b].p - pts[a].p);
    int c = -1, d = -1;
    float hi = 1e-10f, lo = -1e-10f;
    for (int i = 0; i < count; ++i) {
        const float v = dot(side, pts[i].p - pts[a].p);
        if (v > hi) { hi = v; c = i; }
        if (v < lo) { lo = v; d = i; }
    }
    int deepest = 0;
    for (int i = 1; i < count; ++i) if (pts[i].s < pts[deepest].s) deepest = i;
    int keep[4], m = 0;
    keep[m++] = a;
    if (b != a) keep[m++] = b;
    if (c >= 0) keep[m++] = c;
    if (d >= 0) keep[m++] = d;
    bool have = false;
    float top = 1e30f;
    for (int i = 0; i < m; ++i) { have = have || keep[i] == deepest; top = minf(top, pts[keep[i]].s); }
    if (!have && pts[deepest].s < top - 0.25f * kAxisTol) {
        if (m < 4) keep[m++] = deepest;
        else {  // instead of its nearest neighbour
            int at = 0;
            float near = 1e30f;
            for (int i = 0; i < 4; ++i) { const float v = lengthSq(pts[keep[i]].p - pts[deepest].p); if (v < near) { near = v; at = i; } }
            keep[at] = deepest;
        }
    }
    LocalPoint out[4];
    for (int i = 0; i < m; ++i) out[i] = pts[keep[i]];
    for (int i = 0; i < m; ++i) pts[i] = out[i];
    return m;
}

Facet facetOf(const Triangle& t, const Transform& toA) {
    Facet f;
    for (int k = 0; k < 3; ++k) f.v[k] = apply(toA, t.v[k]);
    f.n = normalize(cross(f.v[1] - f.v[0], f.v[2] - f.v[0]));
    f.edgeFlags = t.edgeFlags;
    f.material = t.material;
    f.index = t.index;
    return f;
}

void collide(const Convex& a, const Convex& b, const Transform& x, float margin, uint32_t& cache, LocalManifold& out) {
    out.count = 0;
    out.gap = 0;
    BoxHullStorage sa, sb;
    if (a.type > b.type) {  // the other way round: turn the question and the answer
        LocalManifold m;
        const Transform inv{-invRotate(x.q, x.p), conj(x.q)};
        collide(b, a, inv, margin, cache, m);
        out.n = -rotate(x.q, m.n);
        out.count = m.count;
        out.gap = m.gap;
        for (int i = 0; i < m.count; ++i) out.pts[i] = {apply(x, m.pts[i].p + m.n * m.pts[i].s), m.pts[i].s, m.pts[i].id};
        return;
    }
    switch (a.type) {
        case ShapeType::Sphere:
            switch (b.type) {
                case ShapeType::Sphere: ballBall({}, a.radius, x.p, b.radius, margin, out); return;
                case ShapeType::Box: ballBox(a.radius, b.half, x, margin, out); return;
                case ShapeType::Capsule: ballBall({}, a.radius, apply(x, onSegment(-invRotate(x.q, x.p), b.half.y)), b.radius, margin, out); return;
                default: ballHull(a.radius, viewOf(*b.hull), x, margin, out); return;
            }
        case ShapeType::Box:
            switch (b.type) {
                case ShapeType::Box: boxBox(a.half, b.half, x, margin, cache, out); return;
                case ShapeType::Capsule: hullCapsule(viewOfBox(a.half, sa), b.half.y, b.radius, x, margin, out); return;
                default: hullHull(viewOfBox(a.half, sa), viewOf(*b.hull), x, margin, cache, out); return;
            }
        case ShapeType::Capsule:
            if (b.type == ShapeType::Capsule) capsuleCapsule(a.half.y, a.radius, b.half.y, b.radius, x, margin, out);
            else capsuleHull(a.half.y, a.radius, viewOf(*b.hull), x, margin, out);
            return;
        default: hullHull(viewOf(*a.hull), viewOf(*b.hull), x, margin, cache, out); return;
    }
    (void)sb;
}

void collidePlane(const Convex& a, Vec3 n, float d, float margin, LocalManifold& out) {
    out.count = 0;
    out.gap = 0;
    out.n = -n;
    auto ball = [&](Vec3 c, uint32_t id) {
        const float s = dot(n, c) - a.radius - d;
        if (s <= margin) out.pts[out.count++] = {c - n * a.radius, s, id};
    };
    if (a.type == ShapeType::Sphere) { ball({}, 1); return; }
    if (a.type == ShapeType::Capsule) { ball({0, -a.half.y, 0}, 1); ball({0, a.half.y, 0}, 2); return; }
    LocalPoint pts[Hull::kMaxVerts];
    int m = 0;
    if (a.type == ShapeType::Box) {
        const float x = n.x * a.half.x, y = n.y * a.half.y, z = n.z * a.half.z;
        if (-std::fabs(x) - std::fabs(y) - std::fabs(z) - d > margin) return;
        for (int i = 0; i < 8; ++i) {
            const float s = ((i & 1) ? x : -x) + ((i & 2) ? y : -y) + ((i & 4) ? z : -z) - d;
            if (s <= margin) pts[m++] = {{(i & 1) ? a.half.x : -a.half.x, (i & 2) ? a.half.y : -a.half.y, (i & 4) ? a.half.z : -a.half.z}, s, uint32_t(i) + 1};
        }
    } else {
        for (size_t i = 0; i < a.hull->verts.size(); ++i) {
            const float s = dot(n, a.hull->verts[i]) - d;
            if (s <= margin) pts[m++] = {a.hull->verts[i], s, uint32_t(i) + 1};
        }
    }
    out.count = m > 4 ? reducePoints(pts, m, out.n) : m;
    for (int i = 0; i < out.count; ++i) out.pts[i] = pts[i];
}

void collideFacet(const Convex& a, const Facet& f, float margin, LocalManifold& out) {
    out.count = 0;
    out.gap = 0;
    BoxHullStorage s;
    switch (a.type) {
        case ShapeType::Sphere: ballFacet(a.radius, f, margin, out); return;
        case ShapeType::Capsule: capsuleFacet(a.half.y, a.radius, f, margin, out); return;
        case ShapeType::Box: hullFacet(viewOfBox(a.half, s), {}, f, margin, out); return;
        default: hullFacet(viewOf(*a.hull), a.hull->centroid, f, margin, out); return;
    }
}

// ---------------------------------------------------------------- helpers

Aabb localBounds(const Convex& c) {
    switch (c.type) {
        case ShapeType::Sphere: return {{-c.radius, -c.radius, -c.radius}, {c.radius, c.radius, c.radius}};
        case ShapeType::Box: return {-c.half, c.half};
        case ShapeType::Capsule: return {{-c.radius, -c.half.y - c.radius, -c.radius}, {c.radius, c.half.y + c.radius, c.radius}};
        default: return c.hull->bounds;
    }
}

float apartAtLeast(const Convex& a, const Convex& b, const Transform& x) {
    const float l2 = lengthSq(x.p);
    if (!(l2 > 1e-12f)) return 0;
    auto reach = [](const Convex& c, Vec3 d) {  // how far the surface goes along d (unit)
        switch (c.type) {
            case ShapeType::Sphere: return c.radius;
            case ShapeType::Box: return std::fabs(d.x) * c.half.x + std::fabs(d.y) * c.half.y + std::fabs(d.z) * c.half.z;
            case ShapeType::Capsule: return std::fabs(d.y) * c.half.y + c.radius;
            default: { const Aabb& h = c.hull->bounds; return maxf(d.x * h.lo.x, d.x * h.hi.x) + maxf(d.y * h.lo.y, d.y * h.hi.y) + maxf(d.z * h.lo.z, d.z * h.hi.z); }
        }
    };
    const float l = std::sqrt(l2);
    const Vec3 d = x.p * (1.0f / l);
    return l - reach(a, d) - reach(b, -invRotate(x.q, d));
}

Vec3 support(const Convex& c, Vec3 d) {
    switch (c.type) {
        case ShapeType::Sphere: return normalize(d) * c.radius;
        case ShapeType::Box: return {d.x < 0 ? -c.half.x : c.half.x, d.y < 0 ? -c.half.y : c.half.y, d.z < 0 ? -c.half.z : c.half.z};
        case ShapeType::Capsule: return Vec3{0, d.y < 0 ? -c.half.y : c.half.y, 0} + normalize(d) * c.radius;
        default: {
            Vec3 best;
            float m = -1e30f;
            for (Vec3 v : c.hull->verts) { const float x = dot(v, d); if (x > m) { m = x; best = v; } }
            return best;
        }
    }
}

ConvexPoints pointsOf(const Convex& c, Vec3 (&s)[8]) {
    switch (c.type) {
        case ShapeType::Sphere: s[0] = {}; return {s, 1, c.radius};
        case ShapeType::Capsule: s[0] = {0, -c.half.y, 0}; s[1] = {0, c.half.y, 0}; return {s, 2, c.radius};
        case ShapeType::Box:
            for (int i = 0; i < 8; ++i) s[i] = {(i & 1) ? c.half.x : -c.half.x, (i & 2) ? c.half.y : -c.half.y, (i & 4) ? c.half.z : -c.half.z};
            return {s, 8, 0};
        default: return {c.hull->verts.data(), int(c.hull->verts.size()), 0};
    }
}

MassProps massOf(const Convex& c, float density) {
    constexpr float kPi = 3.14159265358979323846f;
    MassProps m;
    switch (c.type) {
        case ShapeType::Sphere: {
            m.mass = density * (4.0f / 3.0f) * kPi * c.radius * c.radius * c.radius;
            const float i = 0.4f * m.mass * c.radius * c.radius;
            m.inertia = {i, i, i, 0, 0, 0};
            return m;
        }
        case ShapeType::Box: {
            const Vec3 h = c.half;
            m.mass = density * 8.0f * h.x * h.y * h.z;
            const float k = m.mass / 3.0f;
            m.inertia = {k * (h.y * h.y + h.z * h.z), k * (h.x * h.x + h.z * h.z), k * (h.x * h.x + h.y * h.y), 0, 0, 0};
            return m;
        }
        case ShapeType::Capsule: {
            const float r = c.radius, L = 2 * c.half.y, r2 = r * r;
            const float cyl = density * kPi * r2 * L, ball = density * (4.0f / 3.0f) * kPi * r2 * r;
            m.mass = cyl + ball;
            const float side = cyl * (L * L / 12.0f + r2 / 4.0f) + ball * (0.4f * r2 + L * L / 4.0f + 3.0f * L * r / 8.0f);
            m.inertia = {side, 0.5f * cyl * r2 + 0.4f * ball * r2, side, 0, 0, 0};
            return m;
        }
        default:
            m.mass = density * c.hull->volume;
            m.center = c.hull->centroid;
            m.inertia = c.hull->unitInertia * density;
            return m;
    }
}

}  // namespace d3::phys::dim3
