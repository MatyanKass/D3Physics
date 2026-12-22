// Distance between convex bodies (GJK) and the sweep built on it (conservative advancement).
//
// The simplex is solved in doubles: on thin and nearly parallel shapes single precision makes the
// classic GJK cycle or stop early, and on arm64 and x64 a scalar double costs the same as a float.
#include <cmath>

#include "d3/core/simd.h"
#include "d3/physics/d3/geometry.h"

namespace d3::phys::dim3 {

namespace {

struct D3 { double x = 0, y = 0, z = 0; };
inline D3 operator+(D3 a, D3 b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
inline D3 operator-(D3 a, D3 b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
inline D3 operator*(D3 a, double s) { return {a.x * s, a.y * s, a.z * s}; }
inline double dot(D3 a, D3 b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
inline D3 cross(D3 a, D3 b) { return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x}; }
inline D3 toD(Vec3 a) { return {double(a.x), double(a.y), double(a.z)}; }

struct Vert { D3 w; Vec3 a, b; int ia = -1, ib = -1; double u = 0; };  // w = a - b
struct Simplex { Vert v[4]; int n = 0; };

int support(const Vec3* p, int n, Vec3 d) {
    int best = 0;
    float most = dot(p[0], d);
    for (int i = 1; i < n; ++i) { const float s = dot(p[i], d); if (s > most) { most = s; best = i; } }
    return best;
}

// Closest point of a segment, triangle or tetrahedron to the origin. Keeps only the vertices
// that carry it, with their weights in `u`. Returns false when the origin is inside a tetrahedron.
void solve2(Simplex& s) {
    const D3 a = s.v[0].w, b = s.v[1].w, ab = b - a;
    const double t = -dot(a, ab), l = dot(ab, ab);
    if (t <= 0 || !(l > 0)) { s.n = 1; s.v[0].u = 1; return; }
    if (t >= l) { s.v[0] = s.v[1]; s.n = 1; s.v[0].u = 1; return; }
    s.v[1].u = t / l; s.v[0].u = 1 - s.v[1].u;
}
void keep(Simplex& s, int i, int j, double ui, double uj) {
    const Vert a = s.v[i], b = s.v[j];
    s.v[0] = a; s.v[1] = b; s.v[0].u = ui; s.v[1].u = uj; s.n = 2;
}
void solve3(Simplex& s) {  // regions of a triangle, after Ericson, "Real-Time Collision Detection", 5.1.5
    const D3 a = s.v[0].w, b = s.v[1].w, c = s.v[2].w, ab = b - a, ac = c - a;
    const double d1 = -dot(ab, a), d2 = -dot(ac, a);
    if (d1 <= 0 && d2 <= 0) { s.n = 1; s.v[0].u = 1; return; }
    const double d3 = -dot(ab, b), d4 = -dot(ac, b);
    if (d3 >= 0 && d4 <= d3) { s.v[0] = s.v[1]; s.n = 1; s.v[0].u = 1; return; }
    const double vc = d1 * d4 - d3 * d2;
    if (vc <= 0 && d1 >= 0 && d3 <= 0) { const double t = d1 / (d1 - d3); keep(s, 0, 1, 1 - t, t); return; }
    const double d5 = -dot(ab, c), d6 = -dot(ac, c);
    if (d6 >= 0 && d5 <= d6) { s.v[0] = s.v[2]; s.n = 1; s.v[0].u = 1; return; }
    const double vb = d5 * d2 - d1 * d6;
    if (vb <= 0 && d2 >= 0 && d6 <= 0) { const double t = d2 / (d2 - d6); keep(s, 0, 2, 1 - t, t); return; }
    const double va = d3 * d6 - d5 * d4;
    if (va <= 0 && d4 - d3 >= 0 && d5 - d6 >= 0) { const double t = (d4 - d3) / ((d4 - d3) + (d5 - d6)); keep(s, 1, 2, 1 - t, t); return; }
    const double k = 1.0 / (va + vb + vc);
    s.v[1].u = vb * k; s.v[2].u = vc * k; s.v[0].u = 1 - s.v[1].u - s.v[2].u;
}
D3 closest(const Simplex& s) {
    D3 p;
    for (int i = 0; i < s.n; ++i) p = p + s.v[i].w * s.v[i].u;
    return p;
}
bool solve4(Simplex& s) {
    static const int kFace[4][4] = {{0, 1, 2, 3}, {0, 3, 1, 2}, {0, 2, 3, 1}, {1, 3, 2, 0}};  // face, opposite vertex
    Simplex best;
    double bestDist = -1;
    bool outside = false;
    for (const int* f : kFace) {
        const D3 a = s.v[f[0]].w, b = s.v[f[1]].w, c = s.v[f[2]].w, d = s.v[f[3]].w, n = cross(b - a, c - a);
        const double so = -dot(a, n), sd = dot(d - a, n);
        if (so * sd > 0 && sd != 0) continue;  // the origin is on the same side as the fourth vertex
        outside = true;
        Simplex t;
        t.n = 3;
        for (int k = 0; k < 3; ++k) t.v[k] = s.v[f[k]];
        solve3(t);
        const D3 p = closest(t);
        const double l = dot(p, p);
        if (bestDist < 0 || l < bestDist) { bestDist = l; best = t; }
    }
    if (!outside) return false;
    s = best;
    return true;
}

}  // namespace

DistanceOut convexDistance(const ConvexPoints& A, const ConvexPoints& B, const Transform& x) {
    DistanceOut out;
    const Mat3 r = toMat3(x.q);
    auto worldB = [&](int i) { return x.p + mul(r, B.pts[i]); };
    Simplex s;
    s.n = 1;
    s.v[0].ia = 0; s.v[0].ib = 0;
    s.v[0].a = A.pts[0]; s.v[0].b = worldB(0);
    s.v[0].w = toD(s.v[0].a) - toD(s.v[0].b);
    s.v[0].u = 1;
    D3 v = s.v[0].w;
    double vv = dot(v, v);
    bool inside = false;
    for (int it = 0; it < 40; ++it) {
        out.iterations = it + 1;
        if (vv < 1e-14) { inside = true; break; }
        const double k = 1.0 / std::sqrt(vv);
        const Vec3 dir{float(-v.x * k), float(-v.y * k), float(-v.z * k)};  // from A towards B
        const int ia = support(A.pts, A.count, dir), ib = support(B.pts, B.count, tmul(r, -dir));
        bool seen = false;
        for (int i = 0; i < s.n; ++i) seen = seen || (s.v[i].ia == ia && s.v[i].ib == ib);
        if (seen) break;
        Vert n;
        n.ia = ia; n.ib = ib; n.a = A.pts[ia]; n.b = worldB(ib);
        n.w = toD(n.a) - toD(n.b);
        if (vv - dot(v, n.w) <= 1e-10 * vv) break;  // no closer than we already are
        const Simplex before = s;
        s.v[s.n++] = n;
        if (s.n == 2) solve2(s);
        else if (s.n == 3) solve3(s);
        else if (!solve4(s)) { inside = true; break; }
        const D3 next = closest(s);
        const double nn = dot(next, next);
        if (nn >= vv) { s = before; break; }  // rounding: keep the better answer
        v = next; vv = nn;
    }
    Vec3 pa{0, 0, 0}, pb{0, 0, 0};
    for (int i = 0; i < s.n; ++i) { pa += s.v[i].a * float(s.v[i].u); pb += s.v[i].b * float(s.v[i].u); }
    out.featureCount = s.n;
    if (inside) { out.pointA = out.pointB = (pa + pb) * 0.5f; return out; }
    const double l = std::sqrt(vv);
    out.normal = {float(-v.x / l), float(-v.y / l), float(-v.z / l)};
    out.distance = maxf(0.0f, float(l) - A.radius - B.radius);
    out.pointA = pa + out.normal * A.radius;
    out.pointB = pb - out.normal * B.radius;
    return out;
}

CastOut convexCast(const ConvexPoints& A, const ConvexPoints& B, const Transform& start, Vec3 move, float maxFraction) {
    CastOut out;
    constexpr float kTarget = 5e-4f;  // stop half a millimetre short of touching
    Transform x = start;
    float t = 0;
    Vec3 last;  // on a long way a step may end inside by a rounding error, where there is no normal
    for (int it = 0; it < 32; ++it) {
        DistanceOut d = convexDistance(A, B, x);
        if (lengthSq(d.normal) > 0) last = d.normal; else d.normal = last;
        if (d.distance <= kTarget) {
            out.hit = true; out.fraction = t; out.normal = d.normal; out.point = (d.pointA + d.pointB) * 0.5f;
            return out;
        }
        const float speed = -dot(d.normal, move);
        if (speed <= 0) return out;
        t += (d.distance - 0.5f * kTarget) / speed;
        if (t > maxFraction) return out;
        x.p = start.p + move * t;
    }
    // grazing: many tiny steps along a surface; what is left is below the target distance
    out.hit = true; out.fraction = t;
    const DistanceOut d = convexDistance(A, B, x);
    out.normal = lengthSq(d.normal) > 0 ? d.normal : last; out.point = (d.pointA + d.pointB) * 0.5f;
    return out;
}

}  // namespace d3::phys::dim3
