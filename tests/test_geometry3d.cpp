// Cooked geometry and the low-level tools against slow references: hulls against their definition,
// masses against sampling, GJK, rays and sweeps against brute force, the box tree against a list,
// simd.h against plain floats, Jobs against counting.
#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstring>
#include <memory>
#include <set>
#include <vector>

#include "../d3physics/src/d3/tree.h"
#include "check.h"
#include "d3/core/hash.h"
#include "d3/core/jobs.h"
#include "d3/core/math.h"
#include "d3/core/parallel.h"  // D3_NO_THREADS
#if !defined(D3_NO_THREADS)
#include <thread>
#endif
#include "d3/core/simd.h"
#include "d3/physics/d3/geometry.h"

using namespace d3;
using namespace d3::phys::dim3;

static Vec3 anyPoint(Rng& r, float size) { const float x = r.range(-size, size), y = r.range(-size, size), z = r.range(-size, size); return {x, y, z}; }
static Vec3 anyDirection(Rng& r) {
    for (;;) { const Vec3 v = anyPoint(r, 1); if (lengthSq(v) > 0.01f && lengthSq(v) < 1) return normalize(v); }
}
static Quat anyTurn(Rng& r) { const Vec3 a = anyDirection(r); return axisAngle(a, r.range(0, 3.1f)); }

// ---------------------------------------------------------------- hulls

// Everything a hull promises. `eps`: how far a source point may stick out (m).
static bool sound(const Hull& h, const char* what, int seed) {
    const int V = int(h.verts.size()), F = h.faceCount(), E = int(h.edges.size());
    bool ok = V >= 4 && V <= Hull::kMaxVerts && F >= 4 && V - E + F == 2 && int(h.faceStart.size()) == F + 1 && int(h.faceVerts.size()) == 2 * E;
    CHECK(ok, "%s %d: %d vertices, %d faces, %d edges", what, seed, V, F, E);
    if (!ok) return false;
    const float size = maxf(length(h.bounds.hi - h.bounds.lo), 1e-9f);
    float out = 0, off = 0, bent = 0;
    for (int f = 0; f < F; ++f) {
        const Vec3 n = h.normals[size_t(f)];
        off = std::max(off, std::fabs(length(n) - 1));
        for (const Vec3& v : h.verts) out = std::max(out, dot(n, v) - h.offsets[size_t(f)]);
        const int a = h.faceStart[size_t(f)], e = h.faceStart[size_t(f) + 1];
        Vec3 area;  // the loop runs counter-clockwise about the normal, on the plane
        for (int i = a; i < e; ++i) {
            const Vec3 p = h.verts[h.faceVerts[size_t(i)]], q = h.verts[h.faceVerts[size_t(i + 1 < e ? i + 1 : a)]];
            bent = std::max(bent, std::fabs(dot(n, p) - h.offsets[size_t(f)]));
            area += cross(p - h.verts[h.faceVerts[size_t(a)]], q - h.verts[h.faceVerts[size_t(a)]]);
        }
        ok = ok && e - a >= 3 && dot(area, n) > 0;
    }
    for (const HullEdge& e : h.edges) {
        auto runs = [&](int f, int p, int q) {
            for (int i = h.faceStart[size_t(f)], s = i, t = h.faceStart[size_t(f) + 1]; i < t; ++i) if (h.faceVerts[size_t(i)] == p && h.faceVerts[size_t(i + 1 < t ? i + 1 : s)] == q) return true;
            return false;
        };
        ok = ok && runs(e.f0, e.v0, e.v1) && runs(e.f1, e.v1, e.v0);
    }
    for (int f = 0; f < F; ++f) ok = ok && h.offsets[size_t(f)] - dot(h.centroid, h.normals[size_t(f)]) >= h.innerRadius * 0.999f - 1e-5f * size;
    CHECK(ok, "%s %d: broken loops, edges or inner radius", what, seed);
    CHECK(out < 2e-3f * size && bent < 2e-3f * size && off < 1e-5f, "%s %d: a vertex sticks out by %g, a face is bent by %g of %g m", what, seed, out, bent, size);
    CHECK(h.volume > 0 && h.innerRadius > 0 && h.unitInertia.xx > 0 && h.unitInertia.yy > 0 && h.unitInertia.zz > 0, "%s %d: volume %g, inner radius %g", what, seed, h.volume, h.innerRadius);
    return ok;
}

static void hulls() {
    Rng r(1);
    int made = 0;
    for (int k = 0; k < 600; ++k) {
        std::vector<Vec3> p;
        const int n = 4 + int(r.next() % 60), kind = k % 8;
        const float scale = kind == 7 ? 100.0f : (kind == 6 ? 0.01f : 1.0f);
        for (int i = 0; i < n; ++i) {
            Vec3 v = anyPoint(r, 1);
            if (kind == 1) v = {std::round(v.x * 2) / 2, std::round(v.y * 2) / 2, std::round(v.z * 2) / 2};  // many on common planes and lines, and twice
            if (kind == 2) v = normalize(v);
            if (kind == 3) v.y *= 0.01f;                          // a sheet
            if (kind == 4) { v.x *= 0.01f; v.z *= 0.01f; }        // a needle
            if (kind == 5) v = v + Vec3{50, -20, 10};             // far from its origin
            p.push_back(v * scale);
        }
        if (k % 3 == 0) for (int i = 0; i < n; i += 2) p.push_back(p[size_t(i)]);  // duplicates
        const auto h = buildHull(p.data(), int(p.size()), Hull::kMaxVerts);
        if (!h) { CHECK(kind == 1 || n < 6, "a cloud of %d points (kind %d) gives no hull", n, kind); continue; }
        ++made;
        if (!sound(*h, "cloud", k)) continue;
        // it contains every point; its vertices are points of the cloud
        float out = 0;
        int foreign = 0;
        for (const Vec3& v : p) for (int f = 0; f < h->faceCount(); ++f) out = std::max(out, dot(h->normals[size_t(f)], v) - h->offsets[size_t(f)]);
        for (const Vec3& v : h->verts) { float d = 1e30f; for (const Vec3& q : p) d = std::min(d, length(v - q)); foreign += d > 1e-6f * scale * 50; }
        const float size = length(h->bounds.hi - h->bounds.lo);
        CHECK(out < 3e-3f * size && foreign == 0, "cloud %d (kind %d): a point sticks out by %g of %g m, %d invented vertices", k, kind, out, size, foreign);
    }
    CHECK(made > 550, "only %d of 600 clouds gave a hull", made);
    // a budget keeps the shape roughly: volume of a ball
    std::vector<Vec3> ball;
    for (int i = 0; i < 2000; ++i) ball.push_back(anyDirection(r));
    for (int most : {8, 16, 32, 64}) {
        const auto h = buildHull(ball.data(), int(ball.size()), most);
        CHECK(h && int(h->verts.size()) <= most && sound(*h, "ball", most) && h->volume > (most == 8 ? 1.2f : most == 16 ? 2.2f : 3.0f), "a ball of %d corners: volume %g of 4.19", most, h ? h->volume : 0);
    }
    // no hull at all
    const Vec3 flat[5] = {{0, 0, 0}, {1, 0, 0}, {0, 0, 1}, {1, 0, 1}, {0.5f, 0, 0.3f}}, line[4] = {{0, 0, 0}, {1, 1, 1}, {2, 2, 2}, {3, 3, 3}}, same[4] = {};
    const Vec3 bad[5] = {{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}, {std::nanf(""), 0, 0}}, wide[4] = {{0, 0, 0}, {INFINITY, 0, 0}, {0, 1, 0}, {0, 0, 1}};
    CHECK(!buildHull(flat, 5) && !buildHull(line, 4) && !buildHull(same, 4) && !buildHull(bad, 5) && !buildHull(wide, 4) && !buildHull(flat, 0) && !buildHull(nullptr, 0) && !buildHull(flat, 3), "flat, straight, single or broken points gave a hull");
    CHECK(!makeCylinderHull(0, 1) && !makeConeHull(std::nanf(""), 1) && !makeBoxHull({1, 0, 1}), "a cylinder, cone or box without a size");
    for (int sides : {-5, 0, 3, 12, 31, 1000}) { const auto c = makeCylinderHull(0.5f, 1, sides); CHECK(c && sound(*c, "cylinder", sides), "cylinder of %d sides", sides); }
}

static void masses() {
    Rng r(2);
    for (int k = 0; k < 6; ++k) {
        std::vector<Vec3> p;
        for (int i = 0; i < 12; ++i) p.push_back(anyPoint(r, 1) + Vec3{3, 0, -1});
        const auto h = k == 0 ? makeConeHull(0.5f, 1.5f, 24) : buildHull(p.data(), 12);
        // midpoint rule on a grid
        const int n = 90;
        const Vec3 lo = h->bounds.lo, s = (h->bounds.hi - lo) * (1.0f / n);
        double v = 0, m[3] = {}, I[6] = {};
        std::vector<Vec3> in;
        for (int x = 0; x < n; ++x) for (int y = 0; y < n; ++y) for (int z = 0; z < n; ++z) {
            const Vec3 c = lo + Vec3{(float(x) + 0.5f) * s.x, (float(y) + 0.5f) * s.y, (float(z) + 0.5f) * s.z};
            bool inside = true;
            for (int f = 0; f < h->faceCount() && inside; ++f) inside = dot(h->normals[size_t(f)], c) <= h->offsets[size_t(f)];
            if (inside) in.push_back(c);
        }
        const double cell = double(s.x) * s.y * s.z;
        for (const Vec3& c : in) { v += cell; m[0] += c.x * cell; m[1] += c.y * cell; m[2] += c.z * cell; }
        for (double& x : m) x /= v;
        for (const Vec3& c : in) {
            const double x = c.x - m[0], y = c.y - m[1], z = c.z - m[2];
            I[0] += cell * (y * y + z * z); I[1] += cell * (x * x + z * z); I[2] += cell * (x * x + y * y); I[3] -= cell * x * y; I[4] -= cell * x * z; I[5] -= cell * y * z;
        }
        const Sym3 u = h->unitInertia;
        const double top = std::max(I[0], std::max(I[1], I[2]));
        const double off = std::max({std::fabs(u.xx - I[0]), std::fabs(u.yy - I[1]), std::fabs(u.zz - I[2]), std::fabs(u.xy - I[3]), std::fabs(u.xz - I[4]), std::fabs(u.yz - I[5])}) / top;
        CHECK(std::fabs(h->volume - v) < 0.01 * v && length(h->centroid - Vec3{float(m[0]), float(m[1]), float(m[2])}) < 0.01f && off < 0.015, "hull %d: volume %g, sampled %g; inertia off by %.2f%%", k, h->volume, v, 100 * off);
        // the inner radius is the smallest distance to a face
        float inner = 1e30f;
        for (int f = 0; f < h->faceCount(); ++f) inner = std::min(inner, h->offsets[size_t(f)] - dot(h->normals[size_t(f)], h->centroid));
        CHECK(std::fabs(inner - h->innerRadius) < 1e-5f, "hull %d: inner radius %g, expected %g", k, h->innerRadius, inner);
    }
}

static void cuts() {
    // the two halves together weigh what the whole did, and each is a good hull
    Rng r(3);
    int both = 0;
    for (int k = 0; k < 300; ++k) {
        std::vector<Vec3> p;
        for (int i = 0; i < 16; ++i) p.push_back(anyPoint(r, 1));
        const auto h = k % 4 ? buildHull(p.data(), 16) : makeBoxHull({1, 0.5f, 0.3f});
        const Vec3 n = k % 8 ? anyDirection(r) : Vec3{1, 0, 0};
        const float d = r.range(-0.8f, 0.8f);
        const auto a = clipHull(*h, n, d), b = clipHull(*h, -n, -d);
        const float va = a ? a->volume : 0, vb = b ? b->volume : 0;
        CHECK(std::fabs(va + vb - h->volume) < 2e-3f * h->volume, "cut %d: %g + %g of %g", k, va, vb, h->volume);
        if (a) sound(*a, "cut", k);
        if (b) sound(*b, "cut", k);
        both += a && b;
    }
    CHECK(both > 200, "only %d of 300 cuts gave two pieces", both);
}

// ---------------------------------------------------------------- distance and casts

// Distance of two convex point sets by projecting on many directions, then climbing: a lower bound
// that converges to the distance (separating axis), independent of any simplex logic.
static float gapAlong(const std::vector<Vec3>& a, const std::vector<Vec3>& b, Vec3 n) {
    float top = -1e30f, low = 1e30f;
    for (Vec3 p : a) top = std::max(top, dot(n, p));
    for (Vec3 p : b) low = std::min(low, dot(n, p));
    return low - top;
}
static float axisDistance(const std::vector<Vec3>& a, const std::vector<Vec3>& b, Rng& r) {
    auto gap = [&](Vec3 n) { return gapAlong(a, b, n); };
    Vec3 best{1, 0, 0};
    float most = -1e30f;
    for (int i = 0; i < 300; ++i) { const Vec3 n = anyDirection(r); const float g = gap(n); if (g > most) { most = g; best = n; } }
    for (float step = 0.3f; step > 1e-5f;) {
        bool better = false;
        for (int i = 0; i < 12; ++i) { const Vec3 n = normalize(best + anyDirection(r) * step); const float g = gap(n); if (g > most) { most = g; best = n; better = true; } }
        if (!better) step *= 0.7f;
    }
    return most;
}

static void distances() {
    Rng r(4);
    int apart = 0, wrong = 0, inside = 0;
    float worst = 0, off = 0;
    for (int k = 0; k < 500; ++k) {
        std::vector<Vec3> a, b, bw;
        const int na = 1 + int(r.next() % 12), nb = 1 + int(r.next() % 12);
        const float flat = k % 5 == 0 ? 0.0f : 1.0f;
        for (int i = 0; i < na; ++i) { Vec3 p = anyPoint(r, 0.5f); p.y *= flat; a.push_back(p); }
        for (int i = 0; i < nb; ++i) b.push_back(anyPoint(r, 0.5f));
        Transform t; t.q = anyTurn(r); t.p = anyPoint(r, 0.9f);
        for (Vec3 p : b) bw.push_back(apply(t, p));
        const DistanceOut d = convexDistance({a.data(), na, 0}, {b.data(), nb, 0}, t);
        const float want = axisDistance(a, bw, r);
        if (want > 1e-3f) {
            ++apart;
            // no axis separates them by more than the distance, and the reported normal by just that
            if (want > d.distance + 1e-4f || gapAlong(a, bw, d.normal) < d.distance - 1e-4f) ++wrong;
            worst = std::max(worst, std::fabs(d.distance - want));
            off = std::max(off, std::fabs(length(d.pointB - d.pointA) - d.distance) + std::fabs(length(d.normal) - 1) + length(d.pointB - d.pointA - d.normal * d.distance));
        } else if (want < -1e-3f) { ++inside; wrong += d.distance > 1e-4f; }
        // rounding radii come off the distance
        const DistanceOut e = convexDistance({a.data(), na, 0.1f}, {b.data(), nb, 0.05f}, t);
        if (std::fabs(e.distance - maxf(d.distance - 0.15f, 0)) > 1e-4f) ++wrong;
        // and the other way round it is the same
        const DistanceOut back = convexDistance({b.data(), nb, 0}, {a.data(), na, 0}, Transform{-invRotate(t.q, t.p), conj(t.q)});
        if (std::fabs(back.distance - d.distance) > 1e-4f) ++wrong;
    }
    CHECK(wrong == 0 && apart > 200 && inside > 50, "GJK: %d wrong of %d apart and %d overlapping, off by at most %g", wrong, apart, inside, worst);
    CHECK(off < 1e-3f, "GJK: points, normal and distance disagree by %g", off);
}

static void casts() {
    // advance in small steps until they touch
    Rng r(5);
    int hits = 0, wrong = 0;
    float worst = 0;
    for (int k = 0; k < 400; ++k) {
        std::vector<Vec3> a, b;
        for (int i = 0; i < 8; ++i) { a.push_back(anyPoint(r, 0.5f)); b.push_back(anyPoint(r, 0.4f)); }
        Transform t; t.q = anyTurn(r); t.p = anyDirection(r) * 3;
        const Vec3 move = anyPoint(r, 1) - t.p * r.range(0.5f, 2);
        const float ra = k % 2 ? 0.1f : 0.0f;
        const CastOut c = convexCast({a.data(), 8, ra}, {b.data(), 8, 0}, t, move);
        const int n = 2000;
        float first = 2, least = 1e30f;
        for (int i = 0; i <= n && first > 1;) {  // conservative steps would be the algorithm itself; plain ones are not
            Transform x = t; x.p = t.p + move * (float(i) / n);
            const float d = convexDistance({a.data(), 8, ra}, {b.data(), 8, 0}, x).distance;
            least = std::min(least, d);
            if (d < 1e-3f) first = float(i) / n;
            i += std::max(1, int(0.5f * d / length(move) * n));
        }
        const bool hit = first <= 1;
        if (hit != c.hit && least > 2e-3f) ++wrong;
        if (!hit || !c.hit) continue;
        ++hits;
        const float err = std::fabs(first - c.fraction) * length(move) * maxf(std::fabs(dot(c.normal, normalize(move))), 0.05f);  // along the normal
        worst = std::max(worst, err);
        if (err > 6e-3f) ++wrong;
    }
    CHECK(wrong == 0 && hits > 150, "convex cast: %d wrong of %d hits, off by at most %g m", wrong, hits, worst);
}

// ---------------------------------------------------------------- rays and surfaces

struct Soup { std::vector<Vec3> v; std::vector<uint32_t> i; };
static Soup soup(Rng& r, int n) {
    Soup s;
    for (int k = 0; k < n; ++k) { const Vec3 c = anyPoint(r, 5); for (int i = 0; i < 3; ++i) { s.i.push_back(uint32_t(s.v.size())); s.v.push_back(c + anyPoint(r, 0.6f)); } }
    return s;
}

// In doubles, by three signed volumes: shares nothing with the engine.
static bool slowRay(Vec3 o, Vec3 d, const Triangle& t, double& fraction) {
    struct D { double x, y, z; };
    auto minus = [](Vec3 a, Vec3 b) { return D{double(a.x) - b.x, double(a.y) - b.y, double(a.z) - b.z}; };
    auto volume = [](D a, D b, D c) { return a.x * (b.y * c.z - b.z * c.y) + a.y * (b.z * c.x - b.x * c.z) + a.z * (b.x * c.y - b.y * c.x); };
    const D a = minus(t.v[0], o), b = minus(t.v[1], o), c = minus(t.v[2], o), w{d.x, d.y, d.z};
    const double x = volume(w, c, b), y = volume(w, a, c), z = volume(w, b, a), sum = x + y + z;
    if (x < 0 || y < 0 || z < 0 || !(sum > 0)) return false;  // from the front only
    const double at = -volume(a, b, c) / sum;
    if (at < 0 || at > 1) return false;
    fraction = at;
    return true;
}

template <class G>
static void surfaceAgainstList(const G& g, const std::vector<Triangle>& all, const char* what, Rng& r, float size) {
    int bad = 0, hits = 0, badBox = 0, found = 0;
    for (int k = 0; k < 800; ++k) {
        const Vec3 o = anyPoint(r, size), d = k % 10 ? anyPoint(r, size * 1.5f) : Vec3{0, k % 20 ? -size * 2 : size * 2, 0};
        RayCastOut got;
        const bool hit = rayCast(g, o, d, 1, got);
        bool want = false;
        double most = 2, x;
        for (const Triangle& t : all) if (slowRay(o, d, t, x)) { want = true; most = std::min(most, x); }
        bad += hit != want || (hit && std::fabs(got.fraction - most) > 1e-5);
        hits += hit;
        const Vec3 c = anyPoint(r, size), e = anyPoint(r, size * 0.3f);
        const Aabb box{c - Vec3{std::fabs(e.x), std::fabs(e.y), std::fabs(e.z)}, c + Vec3{std::fabs(e.x), std::fabs(e.y), std::fabs(e.z)}};
        std::multiset<int> a, b;
        forTriangles(g, box, [&](const Triangle& t) { a.insert(t.index); });
        for (const Triangle& t : all) if (detail::boxOverlap(vmin(t.v[0], vmin(t.v[1], t.v[2])), vmax(t.v[0], vmax(t.v[1], t.v[2])), box)) b.insert(t.index);
        // grids may give a few more (whole cells), never fewer and never twice
        for (int i : b) badBox += a.count(i) != 1;
        found += int(b.size());
    }
    CHECK(bad == 0 && hits > 50, "%s: %d of 800 rays differ from the list (%d hits)", what, bad, hits);
    CHECK(badBox == 0 && found > 100, "%s: %d triangles missing or twice of %d", what, badBox, found);
}

template <class G>
static std::vector<Triangle> everything(const G& g) {
    std::vector<Triangle> all;
    forTriangles(g, Aabb{{-1e6f, -1e6f, -1e6f}, {1e6f, 1e6f, 1e6f}}, [&](const Triangle& t) { all.push_back(t); });
    return all;
}

static void surfaces() {
    Rng r(6);
    const Soup s = soup(r, 1500);
    const auto m = buildMesh(s.v.data(), int(s.v.size()), s.i.data(), int(s.i.size() / 3));
    CHECK(m && m->triangleCount() == 1500, "mesh of 1500 triangles has %d", m ? m->triangleCount() : -1);
    std::vector<Triangle> all;
    for (int i = 0; i < m->triangleCount(); ++i) all.push_back(m->triangle(i));
    surfaceAgainstList(*m, all, "mesh", r, 6);
    // sizes that grow like a power make a lopsided tree: nothing may get lost, no stack may overflow
    Soup g;
    for (int k = 0; k < 4000; ++k) {
        const float x = std::ldexp(1.0f, -(k % 120)), e = x * 0.1f;
        const float at = x * (1 + 0.001f * float(k / 120));
        for (Vec3 v : {Vec3{at, 0, 0}, Vec3{at + e, 0, 0}, Vec3{at, 0, e}}) { g.i.push_back(uint32_t(g.v.size())); g.v.push_back(v * 1e3f); }
    }
    const auto deep = buildMesh(g.v.data(), int(g.v.size()), g.i.data(), int(g.i.size() / 3));
    CHECK(deep && int(everything(*deep).size()) == deep->triangleCount() && deep->triangleCount() > 1000, "lopsided mesh: %zu of %d triangles found", deep ? everything(*deep).size() : 0, deep ? deep->triangleCount() : 0);
    // all on one spot: no split is possible by place
    Soup one;
    for (int k = 0; k < 3000; ++k) for (Vec3 v : {Vec3{0, 0, 0}, Vec3{1, 0, 0}, Vec3{0, 0, 1}}) { one.i.push_back(uint32_t(one.v.size())); one.v.push_back(v); }
    const auto pile = buildMesh(one.v.data(), int(one.v.size()), one.i.data(), 3000);
    CHECK(pile && int(everything(*pile).size()) == 3000, "3000 equal triangles: %zu found", pile ? everything(*pile).size() : 0);
    // broken input
    const uint32_t outside[3] = {0, 1, 99};
    const Vec3 nan3[3] = {{std::nanf(""), 0, 0}, {1, 0, 0}, {0, 1, 0}};
    const uint32_t fine[3] = {0, 1, 2};
    const auto x = buildMesh(s.v.data(), 3, outside, 1), y = buildMesh(nan3, 3, fine, 1), z = buildMesh(nullptr, 0, nullptr, 0);
    CHECK((!x || x->triangleCount() == 0) && (!y || y->triangleCount() == 0) && (!z || z->triangleCount() == 0), "a mesh of broken triangles");

    std::vector<float> h;
    std::vector<uint8_t> mat;
    for (int i = 0; i < 40 * 30; ++i) h.push_back(r.range(-1, 1));
    for (int i = 0; i < 39 * 29; ++i) mat.push_back(r.next() % 10 ? 1 : 255);
    const auto field = makeHeightField(40, 30, 0.25f, h, mat);
    surfaceAgainstList(*field, everything(*field), "height field", r, 4);
    CHECK(!makeHeightField(1, 5, 1, std::vector<float>(5, 0.0f)) && !makeHeightField(3, 3, 1, std::vector<float>(8, 0.0f)) && !makeHeightField(3, 3, -1, std::vector<float>(9, 0.0f)) && !makeHeightField(2, 2, 1, {0, 0, std::nanf(""), 0}), "a broken height field was accepted");

    VoxelGrid v; v.nx = 14; v.ny = 9; v.nz = 11; v.cell = 0.5f;
    for (int i = 0; i < 14 * 9 * 11; ++i) v.solid.push_back(r.next() % 3 == 0 ? uint8_t(1 + r.next() % 5) : uint8_t(0));
    const std::vector<Triangle> faces = everything(v);
    // two triangles for every face between solid and air
    int count = 0;
    for (int zz = 0; zz < 11; ++zz) for (int yy = 0; yy < 9; ++yy) for (int xx = 0; xx < 14; ++xx)
        if (v.at(xx, yy, zz)) count += !v.at(xx - 1, yy, zz) + !v.at(xx + 1, yy, zz) + !v.at(xx, yy - 1, zz) + !v.at(xx, yy + 1, zz) + !v.at(xx, yy, zz - 1) + !v.at(xx, yy, zz + 1);
    CHECK(int(faces.size()) == 2 * count, "voxels: %zu triangles, expected %d", faces.size(), 2 * count);
    // rays that start in the open: the first face on their way (inside a block there is no face to see)
    int bad = 0, hits = 0;
    for (int k = 0; k < 1500; ++k) {
        const Vec3 o = anyPoint(r, 4) + Vec3{3.5f, 2.2f, 2.7f}, d = anyPoint(r, 9);
        const float inv = 1 / v.cell;
        if (v.at(int(std::floor(o.x * inv)), int(std::floor(o.y * inv)), int(std::floor(o.z * inv)))) continue;
        RayCastOut got;
        const bool hit = rayCast(v, o, d, 1, got);
        double most = 2, x;
        bool want = false;
        for (const Triangle& t : faces) if (slowRay(o, d, t, x)) { want = true; most = std::min(most, x); }
        bad += hit != want || (hit && std::fabs(got.fraction - most) > 1e-4);
        hits += hit;
    }
    CHECK(bad == 0 && hits > 200, "voxels: %d rays differ from the list of faces (%d hits)", bad, hits);

    // a ray against a hull: the slabs of all faces, written out
    bad = hits = 0;
    for (int k = 0; k < 1500; ++k) {
        std::vector<Vec3> p;
        for (int i = 0; i < 14; ++i) p.push_back(anyPoint(r, 1));
        const auto hull = buildHull(p.data(), 14);
        const Vec3 o = anyDirection(r) * 3, d = anyPoint(r, 0.8f) - o * r.range(0.3f, 2);
        double in = 0, out = 1;
        for (int f = 0; f < hull->faceCount(); ++f) {
            const double s0 = double(hull->offsets[size_t(f)]) - dot(hull->normals[size_t(f)], o), sp = dot(hull->normals[size_t(f)], d);
            if (sp < 0) in = std::max(in, s0 / sp); else if (sp > 0) out = std::min(out, s0 / sp); else if (s0 < 0) out = -1;
        }
        RayCastOut got;
        const bool hit = rayCast(viewOf(*hull), o, d, 1, got), want = in <= out;
        if (std::fabs(in - out) > 1e-4) { bad += hit != want || (hit && std::fabs(got.fraction - in) > 1e-4); hits += hit; }
    }
    CHECK(bad == 0 && hits > 300, "hull: %d rays differ from the slabs (%d hits)", bad, hits);
}

// ---------------------------------------------------------------- the tree of boxes

static void trees() {
    Rng r(7);
    BoxTree t;
    struct Item { int leaf; Aabb box; };
    std::vector<Item> live;
    std::vector<int> user;
    auto any = [&] { const Vec3 c = anyPoint(r, 20), e = anyPoint(r, 1.5f); return Aabb{c - Vec3{std::fabs(e.x), std::fabs(e.y), std::fabs(e.z)}, c + Vec3{std::fabs(e.x), std::fabs(e.y), std::fabs(e.z)}}; };
    int next = 0, bad = 0, found = 0;
    Jobs jobs(3);
    for (int step = 0; step < 6000; ++step) {
        const uint32_t op = uint32_t(r.next() % 100);
        if (live.empty() || op < 40) { const Aabb b = any(); live.push_back({t.insert(b, next), b}); user.push_back(next++); }
        else if (op < 65) { const size_t i = r.next() % live.size(); t.remove(live[i].leaf); live[i] = live.back(); user[i] = user.back(); live.pop_back(); user.pop_back(); }
        else if (op < 90) { const size_t i = r.next() % live.size(); live[i].box = any(); t.move(live[i].leaf, live[i].box); }
        else if (op < 95) { const size_t i = r.next() % live.size(); const Aabb o = live[i].box; live[i].box = {o.lo + Vec3{0.3f, 0, 0}, o.hi + Vec3{0.6f, 0.1f, 0}}; t.enlarge(live[i].leaf, live[i].box); }
        else if (op < 96) t.rebuild(op % 2 ? &jobs : nullptr);
        if (step % 10) continue;
        bad += !t.check() || t.count() != int(live.size());
        const Aabb q = any();
        std::multiset<int> a, b;
        t.query(q, [&](int32_t u) { a.insert(u); });
        for (size_t i = 0; i < live.size(); ++i) if (detail::boxOverlap(live[i].box.lo, live[i].box.hi, q)) b.insert(user[i]);
        bad += a != b;
        found += int(b.size());
    }
    CHECK(bad == 0 && found > 100, "box tree: %d wrong answers (%d boxes found)", bad, found);
    // rebuilt on several threads: the same tree
    BoxTree one, four;
    Jobs many(4);
    for (int i = 0; i < 20000; ++i) { const Aabb b = any(); one.insert(b, i); four.insert(b, i); }
    one.rebuild(nullptr); four.rebuild(&many);
    std::vector<int32_t> a, b;
    const Aabb q{{-9, -9, -9}, {9, 9, 9}};
    one.query(q, [&](int32_t u) { a.push_back(u); });
    four.query(q, [&](int32_t u) { b.push_back(u); });
    CHECK(a == b && one.cost() == four.cost() && one.check() && four.check(), "a tree rebuilt by 4 threads differs");
}

// ---------------------------------------------------------------- simd.h

static bool same(float a, float b) { uint32_t x, y; std::memcpy(&x, &a, 4); std::memcpy(&y, &b, 4); return x == y || (a != a && b != b); }

static void simds() {
    using namespace simd;
    Rng r(8);
    const float inf = INFINITY, nan = std::nanf(""), special[] = {0.0f, -0.0f, 1.0f, -1.0f, inf, -inf, nan, 1e-45f, -1e-45f, 1.17549435e-38f, 3.4e38f, -3.4e38f, 0.5f, -2.5f, 16777216.0f, 1e-30f};
    int bad[24] = {};
    for (int k = 0; k < 20000; ++k) {
        alignas(16) float a[4], b[4], c[4], o[4];
        auto pick = [&] { const uint32_t w = uint32_t(r.next()); if (w % 3 == 0) return special[(w >> 8) % 16]; if (w % 3 == 1) { const uint32_t bits = uint32_t(r.next()); float f; std::memcpy(&f, &bits, 4); return f; } return r.range(-100, 100); };
        for (int i = 0; i < 4; ++i) { a[i] = pick(); b[i] = pick(); c[i] = pick(); }
        const F4 A = load(a), B = loadu(b), C = set(c[0], c[1], c[2], c[3]);
        int n = 0;
        auto test = [&](F4 got, auto want) { store(o, got); for (int i = 0; i < 4; ++i) bad[n] += !same(o[i], want(i)); ++n; };
        test(A + B, [&](int i) { return a[i] + b[i]; });
        test(A - B, [&](int i) { return a[i] - b[i]; });
        test(A * B, [&](int i) { return a[i] * b[i]; });
        test(A / B, [&](int i) { return a[i] / b[i]; });
        test(sqrt(A), [&](int i) { return std::sqrt(a[i]); });
        test(min(A, B), [&](int i) { return a[i] < b[i] ? a[i] : b[i]; });
        test(max(A, B), [&](int i) { return a[i] > b[i] ? a[i] : b[i]; });
        test(-A, [&](int i) { return -a[i]; });
        test(abs(A), [&](int i) { return std::fabs(a[i]); });
        test(clamp(A, B, C), [&](int i) { const float x = a[i] > b[i] ? a[i] : b[i]; return x < c[i] ? x : c[i]; });
        test(select(A < B, B, C), [&](int i) { return a[i] < b[i] ? b[i] : c[i]; });
        test(select(A <= B, B, C), [&](int i) { return a[i] <= b[i] ? b[i] : c[i]; });
        test(select(A > B, B, C), [&](int i) { return a[i] > b[i] ? b[i] : c[i]; });
        test(select(A >= B, B, C), [&](int i) { return a[i] >= b[i] ? b[i] : c[i]; });
        test(select(A == B, B, C), [&](int i) { return a[i] == b[i] ? b[i] : c[i]; });
        test(maskz((A < B) | (B < C), A), [&](int i) { return (a[i] < b[i] || b[i] < c[i]) ? a[i] : 0.0f; });
        test(maskz((A < B) & (B < C), A), [&](int i) { return (a[i] < b[i] && b[i] < c[i]) ? a[i] : 0.0f; });
        int m = 0;
        for (int i = 0; i < 4; ++i) m |= int(a[i] < b[i]) << i;
        bad[n++] += bits(A < B) != m || any(A < B) != (m != 0) || all(A < B) != (m == 15);
        F4 t[4] = {A, B, C, A + B};
        alignas(16) float x[4][4], y[4][4];
        for (int i = 0; i < 4; ++i) store(x[i], t[i]);
        transpose(t[0], t[1], t[2], t[3]);
        for (int i = 0; i < 4; ++i) store(y[i], t[i]);
        for (int i = 0; i < 4; ++i) for (int j = 0; j < 4; ++j) bad[n] += !same(x[i][j], y[j][i]);
        ++n;
        // whole numbers
        float f[4];
        int32_t p[4], q[4], s[4];
        for (int i = 0; i < 4; ++i) { f[i] = r.range(-2e9f, 2e9f) * (k % 2 ? 1.0f : 1e-7f); p[i] = int32_t(uint32_t(r.next())); q[i] = int32_t(uint32_t(r.next())); }
        istoreu(s, trunc(loadu(f)));
        for (int i = 0; i < 4; ++i) bad[n] += s[i] != int32_t(f[i]);
        ++n;
        if (k % 2 == 0) { store(o, floor(loadu(f))); for (int i = 0; i < 4; ++i) bad[n] += o[i] != std::floor(f[i]); }
        ++n;
        istoreu(s, iloadu(p) + iloadu(q));
        for (int i = 0; i < 4; ++i) bad[n] += uint32_t(s[i]) != uint32_t(p[i]) + uint32_t(q[i]);
        istoreu(s, iloadu(p) - iset1(q[0]));
        for (int i = 0; i < 4; ++i) bad[n] += uint32_t(s[i]) != uint32_t(p[i]) - uint32_t(q[0]);
        ++n;
        test(tofloat(iloadu(p)), [&](int i) { return float(p[i]); });
        for (int i = 0; i < 4; ++i) bad[n] += !same(lane(A, i), a[i]) || !same(lane(splat(a[i]), 3), a[i]);
    }
    for (int i = 0; i < 24; ++i) CHECK(bad[i] == 0, "simd.h (%s): operation %d gives %d wrong lanes", simd::backendName(), i, bad[i]);
}

// ---------------------------------------------------------------- jobs

static void jobs() {
    for (int asked : {1, 2, 3, 4, 7}) {
#if defined(D3_NO_THREADS)
        const int threads = std::min(asked, 1);
#else
        const int threads = asked;
#endif
        Jobs j(asked);
        CHECK(j.threads() == threads, "Jobs(%d) has %d threads", threads, j.threads());
        int wrong = 0;
        for (int round = 0; round < 300; ++round) {
            const int n = round * 7 % 1000, grain = 1 + round % 40;
            std::vector<std::atomic<int>> seen(size_t(n) + 1);
            std::atomic<int> outside{0}, chunks{0};
            std::atomic<int> busy[8] = {};
            j.chunks(n, grain, [&](int chunk, int b, int e, int worker) {
                outside += b != chunk * grain || e != std::min(n, b + grain) || worker < 0 || worker >= threads || busy[worker].exchange(1) != 0;
                for (int i = b; i < e; ++i) ++seen[size_t(i)];
                ++chunks;
                busy[worker & 7] = 0;
            });
            for (int i = 0; i < n; ++i) wrong += seen[size_t(i)] != 1;
            wrong += outside + (chunks != (n + grain - 1) / grain);
        }
        CHECK(wrong == 0, "%d threads: %d items or chunks done wrong", threads, wrong);
        // a loop in a loop, three deep
        std::atomic<int> sum{0};
        j.chunks(20, 1, [&](int, int, int, int) { j.chunks(10, 1, [&](int, int, int, int) { j.range(5, 1, [&](int b, int e, int) { sum += e - b; }); }); });
        CHECK(sum == 1000, "%d threads: nested loops did %d of 1000", threads, sum.load());
        // two threads share the object
        std::atomic<int> both{0};
        auto work = [&] { for (int i = 0; i < 500; ++i) j.chunks(16, 1, [&](int, int, int, int) { ++both; }); };
#if defined(D3_NO_THREADS)
        work();
        work();
#else
        std::thread other(work);
        work();
        other.join();
#endif
        CHECK(both == 16000, "%d threads: two callers got %d of 16000 done", threads, both.load());
        j.chunks(0, 1, [&](int, int, int, int) { ++both; });
        j.chunks(-5, 0, [&](int, int, int, int) { ++both; });
        CHECK(both == 16000, "an empty loop ran");
        // more chunks than fit into one batch
        std::atomic<int64_t> many{0};
        j.chunks(300000, 1, [&](int c, int, int, int) { many += c; });
        CHECK(many == int64_t(300000) * 299999 / 2, "300000 chunks: the sum is %lld", (long long)many.load());
    }
    for (int i = 0; i < 200; ++i) { Jobs j(4); if (i % 2) { std::atomic<int> n{0}; j.chunks(9, 1, [&](int, int, int, int) { ++n; }); CHECK(n == 9, "a young pool did %d of 9", n.load()); } }  // made and gone at once
    // somebody else's job system, which goes backwards
    struct Host { int calls = 0; } host;
    ExternalJobs ext;
    ext.user = &host; ext.threads = 3;
    ext.run = [](void* u, int count, void (*fn)(void*, int, int), void* ctx) { ++static_cast<Host*>(u)->calls; for (int i = count - 1; i >= 0; --i) fn(ctx, i, i % 3); };
    Jobs j(ext);
    std::vector<int> seen(100);
    j.chunks(100, 7, [&](int, int b, int e, int) { for (int i = b; i < e; ++i) ++seen[size_t(i)]; });
    CHECK(host.calls == 1 && j.threads() == 3 && *std::min_element(seen.begin(), seen.end()) == 1 && *std::max_element(seen.begin(), seen.end()) == 1, "external jobs: %d calls", host.calls);
}

// ---------------------------------------------------------------- the same bits everywhere

static void golden() {
    StateHash h;
    Rng r(9);
    auto vec = [&](Vec3 v) { h.f32(v.x); h.f32(v.y); h.f32(v.z); };
    for (int k = 0; k < 200; ++k) {
        std::vector<Vec3> p;
        for (int i = 0; i < 20; ++i) p.push_back(anyPoint(r, 1));
        const auto a = buildHull(p.data(), 10), b = buildHull(p.data() + 10, 10, 6);
        if (!a || !b) continue;
        for (Vec3 v : a->verts) vec(v);
        for (Vec3 v : b->normals) vec(v);
        h.f32(a->volume); vec(b->centroid); h.f32(a->unitInertia.xy);
        Transform t; t.q = anyTurn(r); t.p = anyPoint(r, 3);
        const DistanceOut d = convexDistance({a->verts.data(), int(a->verts.size()), 0}, {b->verts.data(), int(b->verts.size()), 0.1f}, t);
        h.f32(d.distance); vec(d.pointA); vec(d.normal);
        const CastOut c = convexCast({a->verts.data(), int(a->verts.size()), 0}, {b->verts.data(), int(b->verts.size()), 0}, t, -t.p);
        h.f32(c.fraction); vec(c.normal);
    }
    const Soup s = soup(r, 500);
    const auto m = buildMesh(s.v.data(), int(s.v.size()), s.i.data(), 500);
    for (uint32_t i : m->indices) h.u32(i);
    std::printf("3D geometry hash: 0x%016llx\n", (unsigned long long)h.value());
    CHECK(h.value() == 0xa5305f1fa60c9088ULL, "geometry: hash differs from golden");
}

int main() {
    hulls();
    masses();
    cuts();
    distances();
    casts();
    surfaces();
    trees();
    simds();
    jobs();
    golden();
    return finish("geometry3d");
}
