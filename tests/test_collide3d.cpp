// 3D narrow phase against brute force: normals, depths and contact points of random pairs.
#include <algorithm>
#include <cmath>
#include <cstdlib>

#include "../d3physics/src/d3/collide.h"
#include "check.h"
#include "d3/core/math.h"

using namespace d3;
using namespace d3::phys::dim3;

static const char* kName[4] = {"sphere", "box", "capsule", "hull"};

static Vec3 randomDir(Rng& r) {
    for (;;) {
        const float x = r.range(-1, 1), y = r.range(-1, 1), z = r.range(-1, 1);
        const Vec3 v{x, y, z};
        if (lengthSq(v) > 0.01f && lengthSq(v) < 1) return normalize(v);
    }
}
static Convex randomShape(Rng& r, int type, std::shared_ptr<const Hull>& keep) {
    Convex c;
    c.type = ShapeType(type);
    const float a = r.range(0.1f, 0.8f), b = r.range(0.1f, 0.8f), d = r.range(0.1f, 0.8f);
    if (type == 0) c.radius = a;
    if (type == 1) c.half = {a, b, d};
    if (type == 2) { c.half = {0, a, 0}; c.radius = 0.5f * b; }
    if (type == 3) {
        std::vector<Vec3> p;
        const int n = 6 + int(r.range(0, 20));
        for (int i = 0; i < n; ++i) { const Vec3 q = randomDir(r); p.push_back({q.x * a * 1.5f, q.y * b * 1.5f, q.z * d * 1.5f}); }
        keep = buildHull(p.data(), n);
        if (!keep) { c.type = ShapeType::Box; c.half = {a, b, d}; } else c.hull = keep.get();
    }
    return c;
}
// Gap between the shapes along n (from a to b), everything in the frame of a.
static float gapAlong(const Convex& a, const Convex& b, const Transform& x, Vec3 n) {
    return dot(n, apply(x, support(b, invRotate(x.q, -n)))) - dot(n, support(a, n));
}
// The best gap found by looking in many directions and improving the best ones.
static float bruteGap(const Convex& a, const Convex& b, const Transform& x, Rng& r) {
    Vec3 top[4];
    float s[4] = {-1e30f, -1e30f, -1e30f, -1e30f};
    for (int i = 0; i < 1500; ++i) {
        const Vec3 n = randomDir(r);
        const float g = gapAlong(a, b, x, n);
        for (int k = 0; k < 4; ++k) if (g > s[k]) { for (int m = 3; m > k; --m) { s[m] = s[m - 1]; top[m] = top[m - 1]; } s[k] = g; top[k] = n; break; }
    }
    float best = -1e30f;
    for (int k = 0; k < 4; ++k) {
        float step = 0.1f;
        for (int i = 0; i < 500; ++i) {
            const Vec3 n = normalize(top[k] + randomDir(r) * step);
            const float g = gapAlong(a, b, x, n);
            if (g > s[k]) { s[k] = g; top[k] = n; } else step = maxf(step * 0.98f, 1e-5f);
        }
        best = maxf(best, s[k]);
    }
    return best;
}
// How far outside of the shape is p? (0 or less: inside)
static float outside(const Convex& c, Vec3 p) {
    if (c.type == ShapeType::Hull) { float s = -1e30f; for (int f = 0; f < c.hull->faceCount(); ++f) s = maxf(s, dot(c.hull->normals[size_t(f)], p) - c.hull->offsets[size_t(f)]); return s; }
    if (c.type == ShapeType::Box) return maxf(std::fabs(p.x) - c.half.x, maxf(std::fabs(p.y) - c.half.y, std::fabs(p.z) - c.half.z));
    return length(p - Vec3{0, clampf(p.y, -c.half.y, c.half.y), 0}) - c.radius;
}

static void run(uint64_t seed) {
    const float margin = 0.02f;
    Rng r(seed);
    // 1. Every pair of types, touching and overlapping by up to 10 cm.
    for (int ta = 0; ta < 4; ++ta)
        for (int tb = 0; tb < 4; ++tb) {
            int touching = 0, missed = 0, badDepth = 0, badPoint = 0, badNormal = 0, ghost = 0;
            float worstDepth = 0, worstPoint = 0;
            for (int n = 0; n < 160; ++n) {
                std::shared_ptr<const Hull> ha, hb;
                const Convex a = randomShape(r, ta, ha), b = randomShape(r, tb, hb);
                const Vec3 dir = randomDir(r), ax = randomDir(r);
                Transform x{{}, axisAngle(ax, r.range(-3, 3))};
                if (n % 4 == 0) x.q = axisAngle({0, 1, 0}, float(n % 3) * 0.0004f);  // flat faces on each other
                // slide b along dir until the gap along the separating direction is what we want
                const float want = r.range(-0.1f, 0.03f);
                float lo = 0, hi = 6;
                Vec3 st[8], su[8];
                for (int i = 0; i < 40; ++i) {
                    const float mid = 0.5f * (lo + hi);
                    x.p = dir * mid;
                    if (convexDistance(pointsOf(a, st), pointsOf(b, su), x).distance > 0) hi = mid; else lo = mid;
                }
                x.p = dir * maxf(0.02f, hi + want);
                uint32_t cache = 0;
                LocalManifold m, m2;
                collide(a, b, x, margin, cache, m);
                const DistanceOut d = convexDistance(pointsOf(a, st), pointsOf(b, su), x);
                if (d.distance > margin * 1.8f) { ghost += m.count > 0 && m.pts[0].s < 0; continue; }
                const float brute = d.distance > 1e-4f ? d.distance : bruteGap(a, b, x, r);
                if (m.count == 0) { if (brute < margin - 0.002f) { ++missed; if (getenv("V")) std::printf("missed %s-%s gap %g cache %u\n", kName[ta], kName[tb], brute, cache); } continue; }
                ++touching;
                float s = 1e30f;
                for (int i = 0; i < m.count; ++i) s = minf(s, m.pts[i].s);
                badNormal += std::fabs(length(m.n) - 1) > 1e-4f;
                // not deeper than the best way out (up to the preference for faces), and moving out
                // by that much along the normal really ends the overlap
                Transform y = x;
                y.p += m.n * (0.003f - minf(s, 0));
                const bool freed = convexDistance(pointsOf(a, st), pointsOf(b, su), y).distance > 0;
                if (s < brute - 0.004f || !freed) {
                    if (getenv("V")) std::printf("depth %s-%s brute %g points %g count %d id %x gjk %g freed %d along n %g\n", kName[ta], kName[tb], brute, s, m.count, m.pts[0].id, d.distance, freed, gapAlong(a, b, x, m.n));
                    ++badDepth;
                    worstDepth = maxf(worstDepth, brute - s);
                }
                for (int i = 0; i < m.count; ++i) {
                    const float oa = outside(a, m.pts[i].p), ob = outside(b, applyInv(x, m.pts[i].p + m.n * m.pts[i].s));
                    if (oa > 1e-3f || ob > 1e-3f) { if (getenv("V")) std::printf("point %s-%s off %g %g s %g id %x\n", kName[ta], kName[tb], oa, ob, m.pts[i].s, m.pts[i].id); ++badPoint; worstPoint = maxf(worstPoint, maxf(oa, ob)); }
                }
                // with the cache warm the answer is the same contact
                collide(a, b, x, margin, cache, m2);
                badNormal += m2.count == 0 || dot(m.n, m2.n) < 0.98f;
            }
            CHECK(touching > 60 && missed == 0 && ghost == 0, "%s-%s: %d touching, %d missed, %d ghosts", kName[ta], kName[tb], touching, missed, ghost);
            CHECK(badDepth == 0, "%s-%s: %d wrong depths, worst by %g m", kName[ta], kName[tb], badDepth, worstDepth);
            CHECK(badPoint == 0, "%s-%s: %d points off the surface, worst %g m", kName[ta], kName[tb], badPoint, worstPoint);
            CHECK(badNormal == 0, "%s-%s: %d bad normals", kName[ta], kName[tb], badNormal);
        }
    // 2. Flat contacts have enough points: box on box, capsule on box, hull on hull.
    {
        uint32_t c = 0;
        LocalManifold m;
        Convex box; box.type = ShapeType::Box; box.half = {0.5f, 0.5f, 0.5f};
        Convex cap; cap.type = ShapeType::Capsule; cap.half = {0, 0.4f, 0}; cap.radius = 0.1f;
        auto h = makeCylinderHull(0.5f, 0.5f, 16);
        Convex cyl; cyl.type = ShapeType::Hull; cyl.hull = h.get();
        collide(box, box, {{0.1f, 0.995f, 0.2f}, axisAngle({0, 1, 0}, 0.4f)}, margin, c, m);
        CHECK(m.count == 4 && m.n.y > 0.999f, "box on box: %d points", m.count);
        c = 0;
        collide(box, cap, {{0.1f, 0.599f, 0}, axisAngle({0, 0, 1}, 1.5707963f)}, margin, c, m);
        CHECK(m.count == 2 && m.n.y > 0.999f, "capsule lying on a box: %d points", m.count);
        c = 0;
        collide(cyl, cyl, {{0.05f, 0.999f, 0}, axisAngle({0, 1, 0}, 0.1f)}, margin, c, m);
        CHECK(m.count == 4 && m.n.y > 0.999f, "cylinder on cylinder: %d points", m.count);
        c = 0;
        collide(cap, cap, {{0.199f, 0.1f, 0}, Quat{}}, margin, c, m);
        CHECK(m.count == 2, "capsule along a capsule: %d points", m.count);
        collidePlane(box, {0, 1, 0}, -0.499f, margin, m);
        CHECK(m.count == 4 && m.n.y < -0.999f && std::fabs(m.pts[0].s + 0.001f) < 1e-5f, "box on a plane: %d points, depth %g", m.count, m.pts[0].s);
    }
    // 3. Facets: a big triangle acts like the plane it lies in; seams do not catch.
    {
        int bad = 0, seam = 0, lost = 0;
        for (int n = 0; n < 3000; ++n) {
            std::shared_ptr<const Hull> ha;
            const Convex a = randomShape(r, n % 4, ha);
            const Transform x{{}, axisAngle(randomDir(r), r.range(-3, 3))};
            const Vec3 nrm = rotate(x.q, {0, 1, 0});
            const float height = -dot(nrm, support(a, -nrm));  // how low the body reaches
            const float gap = r.range(-0.04f, 0.015f);
            // the plane y = 0 of a flat floor of two triangles, moved so that the body is `gap` above it
            const float ox = r.range(-0.4f, 0.4f), oz = r.range(-0.4f, 0.4f);
            auto place = [&](Vec3 v) { return rotate(x.q, v + Vec3{ox, -height - gap, oz}); };
            Facet f1, f2;
            const Vec3 c0{-3, 0, -3}, c1{-3, 0, 3}, c2{3, 0, 3}, c3{3, 0, -3};
            f1.v[0] = place(c0); f1.v[1] = place(c1); f1.v[2] = place(c2); f1.n = nrm; f1.edgeFlags = 3; f1.index = 0;
            f2.v[0] = place(c2); f2.v[1] = place(c3); f2.v[2] = place(c0); f2.n = nrm; f2.edgeFlags = 3; f2.index = 1;
            LocalManifold m1, m2, p;
            collideFacet(a, f1, margin, m1);
            collideFacet(a, f2, margin, m2);
            collidePlane(a, nrm, -height - gap, margin, p);
            if (m1.count + m2.count == 0 && gap < margin - 1e-3f) { if (getenv("V")) std::printf("lost %s gap %g\n", kName[n % 4], gap); ++lost; continue; }
            float s = 1e30f;
            for (int i = 0; i < m1.count; ++i) s = minf(s, m1.pts[i].s);
            for (int i = 0; i < m2.count; ++i) s = minf(s, m2.pts[i].s);
            float sp = 1e30f;
            for (int i = 0; i < p.count; ++i) sp = minf(sp, p.pts[i].s);
            if (std::fabs(s - sp) > 5e-4f) { ++bad; if (getenv("V")) std::printf("facet depth %s gap %g facets %g plane %g\n", kName[n % 4], gap, s, sp); }
            if ((m1.count && dot(m1.n, nrm) > -0.9999f) || (m2.count && dot(m2.n, nrm) > -0.9999f)) ++seam;
        }
        CHECK(lost == 0 && bad == 0 && seam == 0, "facets: %d lost, %d wrong depths, %d tripped over the seam of a flat floor", lost, bad, seam);
    }
}

int main(int argc, char** argv) {
    // The seeds behind 77 once found contacts that were lost or beside the bodies. A number on the
    // command line runs that seed alone.
    if (argc > 1) run(uint64_t(std::atoi(argv[1])));
    else for (uint64_t seed : {77, 2, 3, 5, 10, 17, 22, 33}) run(seed);
    return finish("collide3d");
}
