// Convex hulls: building, cutting, mass properties.
//
// The builder works in doubles and inserts the farthest point first, so stopping at a vertex
// budget keeps the most important corners. Only + - * / sqrt: the same hull on every platform.
#include <algorithm>
#include <cmath>
#include <vector>

#include "d3/physics/d3/geometry.h"

namespace d3::phys::dim3 {

namespace {

struct V { double x = 0, y = 0, z = 0; };
inline V operator+(V a, V b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
inline V operator-(V a, V b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
inline V operator*(V a, double s) { return {a.x * s, a.y * s, a.z * s}; }
inline double dot(V a, V b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
inline V cross(V a, V b) { return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x}; }
inline double len(V a) { return std::sqrt(dot(a, a)); }
inline V toV(Vec3 a) { return {double(a.x), double(a.y), double(a.z)}; }
inline Vec3 toF(V a) { return {float(a.x), float(a.y), float(a.z)}; }

struct Tri {
    int v[3];
    int adj[3];  // the triangle across v[k] -> v[k+1]
    V n;
    double d = 0, area = 0;
    bool alive = true;
};

struct Builder {
    std::vector<V> p;
    std::vector<Tri> t;

    bool plane(Tri& f) const {
        V n = cross(p[size_t(f.v[1])] - p[size_t(f.v[0])], p[size_t(f.v[2])] - p[size_t(f.v[0])]);
        double l = len(n);
        if (!(l > 0)) return false;
        f.n = n * (1.0 / l);
        f.area = l;
        f.d = dot(f.n, p[size_t(f.v[0])]);
        return true;
    }
    double dist(const Tri& f, V x) const { return dot(f.n, x) - f.d; }
};

// Faces as vertex loops, plus their planes: what the public hull is filled from.
struct Poly {
    std::vector<std::vector<int>> loops;
    std::vector<V> n;
    std::vector<double> d;
};

bool fillHull(const std::vector<V>& p, const Poly& poly, Hull& h) {
    std::vector<int> remap(p.size(), -1);
    for (const std::vector<int>& loop : poly.loops)
        for (int v : loop) if (remap[size_t(v)] < 0) remap[size_t(v)] = -2;
    for (size_t i = 0; i < p.size(); ++i)
        if (remap[i] == -2) { remap[i] = int(h.verts.size()); h.verts.push_back(toF(p[i])); }
    if (h.verts.size() < 4 || h.verts.size() > size_t(Hull::kMaxVerts) || poly.loops.size() < 4 || poly.loops.size() > 250) return false;
    h.faceStart.push_back(0);
    for (size_t f = 0; f < poly.loops.size(); ++f) {
        h.normals.push_back(toF(poly.n[f]));
        h.offsets.push_back(float(poly.d[f]));
        for (int v : poly.loops[f]) h.faceVerts.push_back(uint8_t(remap[size_t(v)]));
        h.faceStart.push_back(uint16_t(h.faceVerts.size()));
    }
    // edges: every directed edge must have its twin on another face
    const int faces = h.faceCount();
    for (int f = 0; f < faces; ++f) {
        const int b = h.faceStart[size_t(f)], e = h.faceStart[size_t(f) + 1];
        for (int i = b; i < e; ++i) {
            const uint8_t v0 = h.faceVerts[size_t(i)], v1 = h.faceVerts[size_t(i + 1 < e ? i + 1 : b)];
            int twin = -1;
            for (int g = 0; g < faces && twin < 0; ++g) {
                if (g == f) continue;
                const int gb = h.faceStart[size_t(g)], ge = h.faceStart[size_t(g) + 1];
                for (int j = gb; j < ge; ++j)
                    if (h.faceVerts[size_t(j)] == v1 && h.faceVerts[size_t(j + 1 < ge ? j + 1 : gb)] == v0) { twin = g; break; }
            }
            if (twin < 0) return false;
            if (f < twin) h.edges.push_back({v0, v1, uint8_t(f), uint8_t(twin)});
        }
    }
    if (h.edges.size() > 250 || int(h.verts.size()) - int(h.edges.size()) + faces != 2) return false;  // Euler
    // volume, centroid, inertia: sum over tetrahedra between a vertex inside and the face triangles
    V o = toV(h.verts[0]);
    double vol = 0;
    V c;
    double xx = 0, yy = 0, zz = 0, xy = 0, xz = 0, yz = 0;
    for (int f = 0; f < faces; ++f) {
        const int b = h.faceStart[size_t(f)], e = h.faceStart[size_t(f) + 1];
        const V a0 = toV(h.verts[h.faceVerts[size_t(b)]]) - o;
        for (int i = b + 1; i + 1 < e; ++i) {
            const V a1 = toV(h.verts[h.faceVerts[size_t(i)]]) - o, a2 = toV(h.verts[h.faceVerts[size_t(i) + 1]]) - o;
            const double det = dot(a0, cross(a1, a2));
            vol += det;
            const V s = a0 + a1 + a2;
            c = c + s * det;
            // integral of x*x over the tetrahedron (0, a0, a1, a2) = det/120 * (sum of squares + square of sum)
            xx += det * (a0.x * a0.x + a1.x * a1.x + a2.x * a2.x + s.x * s.x);
            yy += det * (a0.y * a0.y + a1.y * a1.y + a2.y * a2.y + s.y * s.y);
            zz += det * (a0.z * a0.z + a1.z * a1.z + a2.z * a2.z + s.z * s.z);
            xy += det * (a0.x * a0.y + a1.x * a1.y + a2.x * a2.y + s.x * s.y);
            xz += det * (a0.x * a0.z + a1.x * a1.z + a2.x * a2.z + s.x * s.z);
            yz += det * (a0.y * a0.z + a1.y * a1.z + a2.y * a2.z + s.y * s.z);
        }
    }
    if (!(vol > 0)) return false;
    c = c * (1.0 / (4.0 * vol));
    const double k = 1.0 / 120.0, m = vol / 6.0;
    xx = xx * k - m * c.x * c.x; yy = yy * k - m * c.y * c.y; zz = zz * k - m * c.z * c.z;
    xy = xy * k - m * c.x * c.y; xz = xz * k - m * c.x * c.z; yz = yz * k - m * c.y * c.z;
    h.volume = float(m);
    h.centroid = toF(c + o);
    h.unitInertia = {float(yy + zz), float(xx + zz), float(xx + yy), float(-xy), float(-xz), float(-yz)};
    for (Vec3 v : h.verts) { h.bounds.lo = vmin(h.bounds.lo, v); h.bounds.hi = vmax(h.bounds.hi, v); }
    h.innerRadius = 1e30f;
    for (int f = 0; f < faces; ++f) h.innerRadius = minf(h.innerRadius, h.offsets[size_t(f)] - dim3::dot(h.normals[size_t(f)], h.centroid));
    measureSkin(h);
    return h.innerRadius > 0;
}

// Joins neighbouring triangles that lie in one plane into polygons.
Poly mergeFaces(const Builder& b, double tol) {
    Poly out;
    std::vector<int> order, region(b.t.size(), -1);
    for (size_t i = 0; i < b.t.size(); ++i) if (b.t[i].alive) order.push_back(int(i));
    std::sort(order.begin(), order.end(), [&](int x, int y) {
        return b.t[size_t(x)].area != b.t[size_t(y)].area ? b.t[size_t(x)].area > b.t[size_t(y)].area : x < y;
    });
    std::vector<int> stack;
    int regions = 0;
    for (int seed : order) {
        if (region[size_t(seed)] >= 0) continue;
        const Tri& s = b.t[size_t(seed)];
        const int id = regions++;
        region[size_t(seed)] = id;
        stack.assign(1, seed);
        while (!stack.empty()) {
            const Tri f = b.t[size_t(stack.back())];
            stack.pop_back();
            for (int k = 0; k < 3; ++k) {
                const int g = f.adj[k];
                if (region[size_t(g)] >= 0 || dot(b.t[size_t(g)].n, s.n) < 0.9999) continue;
                bool flat = true;
                for (int v : b.t[size_t(g)].v) flat = flat && std::fabs(b.dist(s, b.p[size_t(v)])) <= tol;
                if (!flat) continue;
                region[size_t(g)] = id;
                stack.push_back(g);
            }
        }
    }
    // boundary of each region: walk the directed edges whose neighbour belongs to another region
    std::vector<int> next(b.p.size(), -1);
    for (int id = 0; id < regions; ++id) {
        int start = -1, count = 0;
        bool simple = true;
        for (size_t i = 0; i < b.t.size(); ++i) {
            if (!b.t[i].alive || region[i] != id) continue;
            for (int k = 0; k < 3; ++k) {
                if (region[size_t(b.t[i].adj[k])] == id) continue;
                const int v0 = b.t[i].v[k], v1 = b.t[i].v[(k + 1) % 3];
                if (next[size_t(v0)] >= 0) simple = false;
                next[size_t(v0)] = v1;
                start = v0;
                ++count;
            }
        }
        std::vector<int> loop;
        for (int v = start; v >= 0 && int(loop.size()) < count;) { loop.push_back(v); v = next[size_t(v)]; if (v == start) break; }
        for (size_t i = 0; i < next.size(); ++i) next[i] = -1;
        if (!simple || int(loop.size()) != count) return {};
        out.loops.push_back(loop);
    }
    // a vertex shared by only two faces lies in the middle of an edge: drop it
    std::vector<int> uses(b.p.size(), 0);
    for (const std::vector<int>& l : out.loops) for (int v : l) ++uses[size_t(v)];
    for (std::vector<int>& l : out.loops) {
        l.erase(std::remove_if(l.begin(), l.end(), [&](int v) { return uses[size_t(v)] < 3; }), l.end());
        if (l.size() < 3) return {};
        std::rotate(l.begin(), std::min_element(l.begin(), l.end()), l.end());
    }
    for (const std::vector<int>& l : out.loops) {  // Newell's normal; the plane goes through the outermost vertex
        V n;
        for (size_t i = 0; i < l.size(); ++i) {
            const V a = b.p[size_t(l[i])], c = b.p[size_t(l[(i + 1) % l.size()])];
            n = n + V{(a.y - c.y) * (a.z + c.z), (a.z - c.z) * (a.x + c.x), (a.x - c.x) * (a.y + c.y)};
        }
        const double ln = len(n);
        if (!(ln > 0)) return {};
        n = n * (1.0 / ln);
        double d = -1e300;
        for (int v : l) d = std::max(d, dot(n, b.p[size_t(v)]));
        out.n.push_back(n);
        out.d.push_back(d);
    }
    return out;
}

Poly plainFaces(const Builder& b) {
    Poly out;
    for (const Tri& f : b.t) {
        if (!f.alive) continue;
        out.loops.push_back({f.v[0], f.v[1], f.v[2]});
        out.n.push_back(f.n);
        out.d.push_back(f.d);
    }
    return out;
}

}  // namespace

std::shared_ptr<const Hull> buildHull(const Vec3* points, int count, int maxVerts) {
    if (count < 4) return nullptr;
    maxVerts = std::clamp(maxVerts, 4, Hull::kMaxVerts);
    Builder b;
    V lo{1e300, 1e300, 1e300}, hi{-1e300, -1e300, -1e300};
    for (int i = 0; i < count; ++i) {
        if (!finite(points[i])) return nullptr;
        const V v = toV(points[i]);
        lo = {std::min(lo.x, v.x), std::min(lo.y, v.y), std::min(lo.z, v.z)};
        hi = {std::max(hi.x, v.x), std::max(hi.y, v.y), std::max(hi.z, v.z)};
        b.p.push_back(v);
    }
    const double extent = std::max(hi.x - lo.x, std::max(hi.y - lo.y, hi.z - lo.z));
    if (!(extent > 0)) return nullptr;
    const double eps = 1e-5 * extent;

    // first tetrahedron: a far pair, the point farthest from their line, the point farthest from that plane
    int i0 = 0, i1 = 0;
    for (int i = 1; i < count; ++i) {
        const V a = b.p[size_t(i)], c = b.p[size_t(i0)];
        if (a.x < c.x || (a.x == c.x && (a.y < c.y || (a.y == c.y && a.z < c.z)))) i0 = i;
    }
    double best = 0;
    for (int pass = 0; pass < 2; ++pass) {  // twice: the first corner need not be an end of the longest pair
        best = 0;
        for (int i = 0; i < count; ++i) { const double l = len(b.p[size_t(i)] - b.p[size_t(i0)]); if (l > best) { best = l; i1 = i; } }
        if (pass == 0) std::swap(i0, i1);
    }
    if (best <= eps) return nullptr;
    const V axis = (b.p[size_t(i1)] - b.p[size_t(i0)]) * (1.0 / best);
    int i2 = -1, i3 = -1;
    best = eps;
    for (int i = 0; i < count; ++i) { const double l = len(cross(axis, b.p[size_t(i)] - b.p[size_t(i0)])); if (l > best) { best = l; i2 = i; } }
    if (i2 < 0) return nullptr;
    V n = cross(b.p[size_t(i1)] - b.p[size_t(i0)], b.p[size_t(i2)] - b.p[size_t(i0)]);
    n = n * (1.0 / len(n));
    best = eps;
    double side = 0;
    for (int i = 0; i < count; ++i) { const double l = dot(n, b.p[size_t(i)] - b.p[size_t(i0)]); if (std::fabs(l) > best) { best = std::fabs(l); i3 = i; side = l; } }
    if (i3 < 0) return nullptr;
    if (side > 0) std::swap(i1, i2);  // the fourth point must lie behind the first face
    const int tet[4][3] = {{i0, i1, i2}, {i0, i3, i1}, {i1, i3, i2}, {i2, i3, i0}};
    const int adj[4][3] = {{1, 2, 3}, {3, 2, 0}, {1, 3, 0}, {2, 1, 0}};
    for (int f = 0; f < 4; ++f) {
        Tri t;
        for (int k = 0; k < 3; ++k) { t.v[k] = tet[f][k]; t.adj[k] = adj[f][k]; }
        if (!b.plane(t)) return nullptr;
        b.t.push_back(t);
    }

    int verts = 4;
    std::vector<char> done(size_t(count), 0), visible;
    done[size_t(i0)] = done[size_t(i1)] = done[size_t(i2)] = done[size_t(i3)] = 1;
    std::vector<int> stack, seen, fresh, startAt(size_t(count), -1);
    while (verts < maxVerts) {
        int far = -1, face = -1;
        double most = eps;
        for (int i = 0; i < count; ++i) {
            if (done[size_t(i)]) continue;
            double d = -1e300;
            int at = -1;
            for (size_t f = 0; f < b.t.size(); ++f) {
                if (!b.t[f].alive) continue;
                const double s = b.dist(b.t[f], b.p[size_t(i)]);
                if (s > d) { d = s; at = int(f); }
            }
            if (d <= eps) { done[size_t(i)] = 1; continue; }  // inside now, inside for good
            if (d > most) { most = d; far = i; face = at; }
        }
        if (far < 0) break;
        done[size_t(far)] = 1;
        const V x = b.p[size_t(far)];
        // the faces that see the point, connected to the one that sees it best
        visible.assign(b.t.size(), 0);
        seen.assign(1, face); stack.assign(1, face); visible[size_t(face)] = 1;
        while (!stack.empty()) {
            const Tri f = b.t[size_t(stack.back())];
            stack.pop_back();
            for (int g : f.adj)
                if (!visible[size_t(g)] && b.dist(b.t[size_t(g)], x) > 1e-3 * eps) { visible[size_t(g)] = 1; seen.push_back(g); stack.push_back(g); }
        }
        // horizon -> new faces; each corner must start exactly one horizon edge
        fresh.clear();
        bool ok = true;
        const size_t base = b.t.size();
        for (int f : seen)
            for (int k = 0; k < 3; ++k) {
                const int g = b.t[size_t(f)].adj[k];
                if (visible[size_t(g)]) continue;
                Tri t;
                t.v[0] = b.t[size_t(f)].v[k]; t.v[1] = b.t[size_t(f)].v[(k + 1) % 3]; t.v[2] = far;
                t.adj[0] = g; t.adj[1] = t.adj[2] = -1;
                if (startAt[size_t(t.v[0])] >= 0 || !b.plane(t)) ok = false;
                startAt[size_t(t.v[0])] = int(b.t.size());
                fresh.push_back(int(b.t.size()));
                b.t.push_back(t);
            }
        for (int f : fresh) {
            Tri& t = b.t[size_t(f)];
            const int follow = startAt[size_t(t.v[1])];
            if (follow < 0) { ok = false; continue; }
            t.adj[1] = follow;
            b.t[size_t(follow)].adj[2] = f;
        }
        for (int f : fresh) { startAt[size_t(b.t[size_t(f)].v[0])] = -1; ok = ok && b.t[size_t(f)].adj[1] >= 0 && b.t[size_t(f)].adj[2] >= 0; }
        if (!ok) { b.t.resize(base); continue; }  // a degenerate spot: leave this point out
        for (int f : fresh) {
            const Tri& t = b.t[size_t(f)];
            Tri& g = b.t[size_t(t.adj[0])];
            for (int k = 0; k < 3; ++k) if (g.v[k] == t.v[1] && g.v[(k + 1) % 3] == t.v[0]) g.adj[k] = f;
        }
        for (int f : seen) b.t[size_t(f)].alive = false;
        ++verts;
    }

    auto h = std::make_shared<Hull>();
    const Poly merged = mergeFaces(b, 1e-4 * extent);
    if (!merged.loops.empty() && fillHull(b.p, merged, *h)) return h;
    h = std::make_shared<Hull>();
    if (fillHull(b.p, plainFaces(b), *h)) return h;
    return nullptr;
}

void measureSkin(Hull& h) {
    Vec3 all, flat, sum;
    float area = 0;
    for (int f = 0; f < h.faceCount(); ++f) {
        const size_t from = h.faceStart[size_t(f)], to = h.faceStart[size_t(f) + 1];
        const Vec3 a = h.verts[h.faceVerts[from]], n = vabs(h.normals[size_t(f)]);
        float s = 0;
        for (size_t j = from + 1; j + 1 < to; ++j) {
            const Vec3 b = h.verts[h.faceVerts[j]], c = h.verts[h.faceVerts[j + 1]];
            const float t = 0.5f * length(cross(b - a, c - a));
            s += t;
            sum += (a + b + c) * (t / 3);
        }
        area += s;
        all += n * (0.5f * s);   // every line through a convex body meets two faces
        flat += Vec3{n.x > 0.9f ? n.x : 0.0f, n.y > 0.9f ? n.y : 0.0f, n.z > 0.9f ? n.z : 0.0f} * (0.5f * s);
    }
    if (!(area > 0)) return;
    h.shadow = all;
    h.flat = {all.x > 0 ? flat.x / all.x : 0, all.y > 0 ? flat.y / all.y : 0, all.z > 0 ? flat.z / all.z : 0};
    h.skin = sum * (1 / area);
}

std::shared_ptr<const Hull> makeBoxHull(Vec3 e) {
    Vec3 v[8];
    for (int i = 0; i < 8; ++i) v[i] = {(i & 1) ? e.x : -e.x, (i & 2) ? e.y : -e.y, (i & 4) ? e.z : -e.z};
    return buildHull(v, 8);
}
std::shared_ptr<const Hull> makeCylinderHull(float radius, float half, int sides) {
    sides = std::clamp(sides, 3, Hull::kMaxVerts / 2);
    std::vector<Vec3> v;
    for (int i = 0; i < sides; ++i) {
        float s, c;
        det::sincos(6.28318530717958647692f * float(i) / float(sides), s, c);
        v.push_back({c * radius, -half, s * radius});
        v.push_back({c * radius, half, s * radius});
    }
    return buildHull(v.data(), int(v.size()), Hull::kMaxVerts);
}
std::shared_ptr<const Hull> makeConeHull(float radius, float height, int sides) {
    sides = std::clamp(sides, 3, Hull::kMaxVerts - 1);
    std::vector<Vec3> v;
    for (int i = 0; i < sides; ++i) {
        float s, c;
        det::sincos(6.28318530717958647692f * float(i) / float(sides), s, c);
        v.push_back({c * radius, -0.25f * height, s * radius});
    }
    v.push_back({0, 0.75f * height, 0});
    return buildHull(v.data(), int(v.size()), Hull::kMaxVerts);
}

std::shared_ptr<const Hull> clipHull(const Hull& h, Vec3 n, float d, float tolerance) {
    std::vector<float> s(h.verts.size());
    float in = 0, out = 0;
    for (size_t i = 0; i < h.verts.size(); ++i) { s[i] = dot(n, h.verts[i]) - d; in = minf(in, s[i]); out = maxf(out, s[i]); }
    if (in > -tolerance) return nullptr;
    if (out < tolerance) return std::make_shared<Hull>(h);
    std::vector<Vec3> pts;
    for (size_t i = 0; i < h.verts.size(); ++i) if (s[i] <= 0) pts.push_back(h.verts[i]);
    for (const HullEdge& e : h.edges) {
        const float a = s[e.v0], b = s[e.v1];
        if ((a < 0 && b > 0) || (a > 0 && b < 0)) pts.push_back(lerp(h.verts[e.v0], h.verts[e.v1], a / (a - b)));
    }
    return buildHull(pts.data(), int(pts.size()), Hull::kMaxVerts);
}

HullView viewOf(const Hull& h) {
    return {h.verts.data(), h.normals.data(), h.offsets.data(), h.faceStart.data(), h.faceVerts.data(), h.edges.data(),
            int(h.verts.size()), h.faceCount(), int(h.edges.size())};
}

HullView viewOfBox(Vec3 e, BoxHullStorage& s) {
    // corner i: bit 0 = +x, bit 1 = +y, bit 2 = +z; faces -x +x -y +y -z +z
    static const Vec3 kNormals[6] = {{-1, 0, 0}, {1, 0, 0}, {0, -1, 0}, {0, 1, 0}, {0, 0, -1}, {0, 0, 1}};
    static const uint16_t kStart[7] = {0, 4, 8, 12, 16, 20, 24};
    static const uint8_t kVerts[24] = {0, 4, 6, 2, 1, 3, 7, 5, 0, 1, 5, 4, 2, 6, 7, 3, 0, 2, 3, 1, 4, 5, 7, 6};
    static const HullEdge kEdges[12] = {{0, 4, 0, 2}, {4, 6, 0, 5}, {6, 2, 0, 3}, {2, 0, 0, 4}, {1, 3, 1, 4}, {3, 7, 1, 3},
                                        {7, 5, 1, 5}, {5, 1, 1, 2}, {0, 1, 2, 4}, {5, 4, 2, 5}, {6, 7, 3, 5}, {3, 2, 3, 4}};
    for (int i = 0; i < 8; ++i) s.v[i] = {(i & 1) ? e.x : -e.x, (i & 2) ? e.y : -e.y, (i & 4) ? e.z : -e.z};
    s.d[0] = s.d[1] = e.x; s.d[2] = s.d[3] = e.y; s.d[4] = s.d[5] = e.z;
    return {s.v, kNormals, s.d, kStart, kVerts, kEdges, 8, 6, 12};
}

}  // namespace d3::phys::dim3
