// Cutting convex solids into Voronoi cells, and finding where two solids touch.
#include <algorithm>
#include <cstring>

#include "d3/core/jobs.h"
#include "fracture_cut.h"

namespace d3::phys::dim3::cut {

void Poly::copyFrom(const Poly& o) {
    nv = o.nv; nf = o.nf;
    std::memcpy(x, o.x, size_t(nv) * sizeof(double));
    std::memcpy(y, o.y, size_t(nv) * sizeof(double));
    std::memcpy(z, o.z, size_t(nv) * sizeof(double));
    std::copy(o.n, o.n + nf, n);
    std::memcpy(d, o.d, size_t(nf) * sizeof(double));
    std::memcpy(tag, o.tag, size_t(nf) * sizeof(int32_t));
    std::memcpy(start, o.start, size_t(nf + 1) * sizeof(uint16_t));
    std::memcpy(loop, o.loop, start[nf]);
}

bool fromHull(const Hull& h, Poly& p) {
    p.nv = p.nf = 0;
    p.start[0] = 0;
    if (h.verts.size() > size_t(Poly::kVerts) || h.faceCount() > Poly::kFaces || h.faceVerts.size() > size_t(Poly::kLoops) || h.verts.size() < 4) return false;
    p.nv = int(h.verts.size());
    for (int i = 0; i < p.nv; ++i) { const V v = toV(h.verts[size_t(i)]); p.x[i] = v.x; p.y[i] = v.y; p.z[i] = v.z; }
    p.nf = h.faceCount();
    for (int f = 0; f < p.nf; ++f) {
        p.n[f] = toV(h.normals[size_t(f)]);
        p.d[f] = double(h.offsets[size_t(f)]);
        p.tag[f] = kSkin - f;
        p.start[f + 1] = h.faceStart[size_t(f) + 1];
    }
    std::copy(h.faceVerts.begin(), h.faceVerts.end(), p.loop);
    return true;
}

Clip clip(const Poly& in, V n, double d, int32_t tag, double eps, Poly& out) {
    double s[Poly::kVerts];
    const int nv = in.nv;
    for (int i = 0; i < nv; ++i) s[i] = n.x * in.x[i] + n.y * in.y[i] + n.z * in.z[i] - d;
    double most = -1e300, least = 1e300;
    for (int i = 0; i < nv; ++i) { most = most > s[i] ? most : s[i]; least = least < s[i] ? least : s[i]; }
    if (most <= eps) return Clip::Same;
    if (least >= -eps) return Clip::Empty;

    constexpr uint8_t kNone = 255;
    uint8_t now[Poly::kVerts];                    // new number of a kept corner
    bool on[Poly::kVerts];                        // by new number: lies on the cutting plane
    uint8_t side[Poly::kVerts];                   // by old number: 0 cut off, 1 on the plane, 2 kept
    out.nv = out.nf = 0;
    out.start[0] = 0;
    for (int i = 0; i < in.nv; ++i) {
        now[i] = kNone;
        side[i] = 0;
        if (s[i] > eps) continue;
        side[i] = s[i] >= -eps ? 1 : 2;
        now[i] = uint8_t(out.nv);
        on[out.nv] = s[i] >= -eps;
        out.x[out.nv] = in.x[i]; out.y[out.nv] = in.y[i]; out.z[out.nv] = in.z[i];
        ++out.nv;
    }
    // corners where an edge goes through the plane; both faces of the edge ask for the same one
    struct Cross { uint8_t a, b, v; } crossed[Poly::kVerts];
    int crossings = 0;
    bool full = false;
    auto through = [&](uint8_t a, uint8_t b) -> uint8_t {  // a inside, b outside
        for (int i = 0; i < crossings; ++i) if (crossed[i].a == a && crossed[i].b == b) return crossed[i].v;
        if (out.nv >= Poly::kVerts) { full = true; return 0; }
        const double t = s[a] / (s[a] - s[b]);
        const uint8_t v = uint8_t(out.nv++);
        out.x[v] = in.x[a] + (in.x[b] - in.x[a]) * t;
        out.y[v] = in.y[a] + (in.y[b] - in.y[a]) * t;
        out.z[v] = in.z[a] + (in.z[b] - in.z[a]) * t;
        on[v] = true;
        crossed[crossings++] = {a, b, v};
        return v;
    };
    uint8_t next[Poly::kVerts];                   // the edges of the new face
    std::memset(next, kNone, sizeof next);
    int rim = 0, first = -1, used = 0;
    for (int f = 0; f < in.nf; ++f) {
        const int b = in.start[f], e = in.start[f + 1];
        if (used + (e - b) + 2 > Poly::kLoops || out.nf + 2 > Poly::kFaces) return Clip::Failed;
        const int begin = used;
        uint8_t low = 2, high = 0;
        for (int i = b; i < e; ++i) { const uint8_t k = side[in.loop[i]]; low = low < k ? low : k; high = high > k ? high : k; }
        if (high < 2) continue;                   // nothing of it is clearly kept
        if (low == 2) {                           // the plane does not reach it
            for (int i = b; i < e; ++i) out.loop[used++] = now[in.loop[i]];
            out.n[out.nf] = in.n[f]; out.d[out.nf] = in.d[f]; out.tag[out.nf] = in.tag[f];
            out.start[++out.nf] = uint16_t(used);
            continue;
        }
        uint8_t u = in.loop[e - 1];
        for (int i = b; i < e; ++i) {
            const uint8_t v = in.loop[i];
            const bool ku = side[u] != 0, kv = side[v] != 0;
            if (ku && !kv) { if (!on[now[u]]) out.loop[used++] = through(u, v); }
            else if (!ku && kv) { if (!on[now[v]]) out.loop[used++] = through(v, u); }
            if (kv) out.loop[used++] = now[v];
            u = v;
        }
        if (full) return Clip::Failed;
        if (used - begin < 3) { used = begin; continue; }
        for (int i = begin; i < used; ++i) {
            const uint8_t p = out.loop[i], q = out.loop[i + 1 < used ? i + 1 : begin];
            if (!on[p] || !on[q]) continue;
            if (next[q] != kNone) return Clip::Failed;
            next[q] = p;
            first = q;
            ++rim;
        }
        out.n[out.nf] = in.n[f]; out.d[out.nf] = in.d[f]; out.tag[out.nf] = in.tag[f];
        out.start[++out.nf] = uint16_t(used);
    }
    if (rim < 3 || used + rim > Poly::kLoops) return Clip::Failed;
    int v = first;
    for (int i = 0; i < rim; ++i) {
        if (v == kNone || (i > 0 && v == first)) return Clip::Failed;
        out.loop[used++] = uint8_t(v);
        v = next[v];
    }
    if (v != first) return Clip::Failed;
    out.n[out.nf] = n; out.d[out.nf] = d; out.tag[out.nf] = tag;
    out.start[++out.nf] = uint16_t(used);
    return Clip::Cut;
}

Clip clipSafe(const Poly& in, V n, double d, int32_t tag, double eps, Poly& out, int* failures) {
    Clip r = clip(in, n, d, tag, eps, out);
    for (int k = 1; r == Clip::Failed && k <= 6; ++k) r = clip(in, n, d + eps * (k & 1 ? 2.5 * k : -2.5 * k), tag, eps, out);
    if (r != Clip::Failed) return r;
    if (failures) ++*failures;
    return Clip::Same;
}

double volumeOf(const Poly& p, V* centroid) {
    const V o = p.at(p.loop[0]);
    double vol = 0;
    V c;
    for (int f = 0; f < p.nf; ++f) {
        const V a = p.at(p.loop[p.start[f]]) - o;
        V b = p.at(p.loop[p.start[f] + 1]) - o;
        for (int i = p.start[f] + 2; i < p.start[f + 1]; ++i) {
            const V e = p.at(p.loop[i]) - o;
            const double det = dot(a, cross(b, e));
            vol += det;
            c += (a + b + e) * det;
            b = e;
        }
    }
    if (centroid) *centroid = vol > 0 ? c * (1 / (4 * vol)) + o : o;
    return vol / 6;
}

double faceArea(const Poly& p, int f, V* centroid) {
    const V o = p.at(p.loop[p.start[f]]);
    V b = p.at(p.loop[p.start[f] + 1]) - o, c;
    double area = 0;
    for (int i = p.start[f] + 2; i < p.start[f + 1]; ++i) {
        const V e = p.at(p.loop[i]) - o;
        const double a = 0.5 * dot(p.n[f], cross(b, e));
        area += a;
        c += (b + e) * (a / 3);
        b = e;
    }
    if (centroid) *centroid = area > 0 ? o + c * (1 / area) : o;
    return area;
}

bool finish(const Poly& p, Cell& out) {
    // volume, centroid, second moments: tetrahedra from one corner to the triangles of the faces
    const V o = p.at(p.loop[0]);
    double vol = 0, xx = 0, yy = 0, zz = 0, xy = 0, xz = 0, yz = 0;
    V c;
    for (int f = 0; f < p.nf; ++f) {
        const V a = p.at(p.loop[p.start[f]]) - o;
        V b = p.at(p.loop[p.start[f] + 1]) - o;
        for (int i = p.start[f] + 2; i < p.start[f + 1]; ++i) {
            const V e = p.at(p.loop[i]) - o, s = a + b + e;
            const double det = dot(a, cross(b, e));
            vol += det;
            c += s * det;
            xx += det * (a.x * a.x + b.x * b.x + e.x * e.x + s.x * s.x);
            yy += det * (a.y * a.y + b.y * b.y + e.y * e.y + s.y * s.y);
            zz += det * (a.z * a.z + b.z * b.z + e.z * e.z + s.z * s.z);
            xy += det * (a.x * a.y + b.x * b.y + e.x * e.y + s.x * s.y);
            xz += det * (a.x * a.z + b.x * b.z + e.x * e.z + s.x * s.z);
            yz += det * (a.y * a.z + b.y * b.z + e.y * e.z + s.y * s.z);
            b = e;
        }
    }
    out.hull.reset();
    out.volume = vol / 6;
    if (!(vol > 0) || p.nf < 4) return false;
    c = c * (1 / (4 * vol));
    const V mid = c + o;
    out.origin = toV(toF(mid));  // a float, so that nothing is lost when a body is placed there

    auto h = std::make_shared<Hull>();
    uint8_t now[Poly::kVerts];
    std::memset(now, 255, sizeof now);
    h->verts.reserve(size_t(p.nv));
    for (int i = 0; i < p.start[p.nf]; ++i) now[p.loop[i]] = 0;
    for (int i = 0; i < p.nv; ++i) {
        if (now[i] == 255) continue;
        if (h->verts.size() >= size_t(Hull::kMaxVerts)) return false;
        now[i] = uint8_t(h->verts.size());
        const Vec3 v = toF(p.at(i) - out.origin);
        h->bounds.lo = vmin(h->bounds.lo, v);
        h->bounds.hi = vmax(h->bounds.hi, v);
        h->verts.push_back(v);
    }
    const V cc = mid - out.origin;
    h->centroid = toF(cc);
    const int loops = p.start[p.nf];
    h->normals.resize(size_t(p.nf)); h->offsets.resize(size_t(p.nf));
    h->faceStart.assign(p.start, p.start + p.nf + 1);
    h->faceVerts.resize(size_t(loops));
    h->edges.reserve(size_t(loops / 2));
    out.tags.assign(p.tag, p.tag + p.nf);
    // which face runs along v0 -> v1
    uint8_t face[Hull::kMaxVerts][Hull::kMaxVerts];
    const size_t nv = h->verts.size();
    for (size_t i = 0; i < nv; ++i) std::memset(face[i], 255, nv);
    double inner = 1e300;
    out.cracked = 0;
    for (int f = 0; f < p.nf; ++f) {
        const V n = p.n[f];
        double d = -1e300;
        uint8_t u = now[p.loop[p.start[f + 1] - 1]];
        for (int i = p.start[f]; i < p.start[f + 1]; ++i) {
            const uint8_t v = now[p.loop[i]];
            d = std::max(d, dot(n, p.at(p.loop[i]) - out.origin));
            h->faceVerts[size_t(i)] = v;
            face[u][v] = uint8_t(f);
            u = v;
        }
        h->normals[size_t(f)] = toF(n);
        h->offsets[size_t(f)] = float(d);
        inner = std::min(inner, d - dot(n, cc));
        if (p.tag[f] >= 0) out.cracked += faceArea(p, f);
    }
    for (int f = 0; f < p.nf; ++f) {
        uint8_t u = h->faceVerts[size_t(p.start[f + 1] - 1)];
        for (int i = p.start[f]; i < p.start[f + 1]; ++i) {
            const uint8_t v = h->faceVerts[size_t(i)], g = face[v][u];
            if (g == 255) return false;
            if (f < int(g)) h->edges.push_back({u, v, uint8_t(f), g});
            u = v;
        }
    }
    if (h->edges.size() * 2 != size_t(loops) || inner <= 0) return false;
    const double k = 1.0 / 120.0, m = vol / 6;
    xx = xx * k - m * c.x * c.x; yy = yy * k - m * c.y * c.y; zz = zz * k - m * c.z * c.z;
    xy = xy * k - m * c.x * c.y; xz = xz * k - m * c.x * c.z; yz = yz * k - m * c.y * c.z;
    h->volume = float(m);
    h->unitInertia = {float(yy + zz), float(xx + zz), float(xx + yy), float(-xy), float(-xz), float(-yz)};
    h->innerRadius = float(inner);
    if (!(h->volume > 0) || !(h->innerRadius > 0)) return false;
    measureSkin(*h);
    out.hull = std::move(h);
    return true;
}

namespace {

// One cell, or two if it has more corners than a hull may have.
void finishAll(const Poly& p, double eps, std::vector<Cell>& out, int seed, CutStats& st, int depth = 0) {
    if (p.nv > Hull::kMaxVerts && depth < 6) {
        int used = 0;
        bool seen[Poly::kVerts] = {};
        for (int i = 0; i < p.start[p.nf]; ++i) if (!seen[p.loop[i]]) { seen[p.loop[i]] = true; ++used; }
        if (used > Hull::kMaxVerts) {
            V lo{1e300, 1e300, 1e300}, hi{-1e300, -1e300, -1e300}, c;
            for (int i = 0; i < p.nv; ++i) {
                if (!seen[i]) continue;
                lo = {std::min(lo.x, p.x[i]), std::min(lo.y, p.y[i]), std::min(lo.z, p.z[i])};
                hi = {std::max(hi.x, p.x[i]), std::max(hi.y, p.y[i]), std::max(hi.z, p.z[i])};
            }
            const V e = hi - lo;
            const V n = e.x >= e.y && e.x >= e.z ? V{1, 0, 0} : (e.y >= e.z ? V{0, 1, 0} : V{0, 0, 1});
            volumeOf(p, &c);
            Poly a, b;
            if (clip(p, n, dot(n, c), seed, eps, a) == Clip::Cut && clip(p, -n, -dot(n, c), seed, eps, b) == Clip::Cut) {
                finishAll(a, eps, out, seed, st, depth + 1);
                finishAll(b, eps, out, seed, st, depth + 1);
                return;
            }
        }
    }
    Cell c;
    c.seed = seed;
    if (finish(p, c)) out.push_back(std::move(c)); else ++st.lost;
}

struct Near { double d; int32_t i; };
inline bool operator<(const Near& a, const Near& b) { return a.d != b.d ? a.d < b.d : a.i < b.i; }

}  // namespace

void voronoi(const Poly& solid, const std::vector<V>& seeds, const Metric& m, double eps, std::vector<Cell>& out, Jobs* jobs, CutStats* stats) {
    const int n = int(seeds.size());
    constexpr int kGrain = 8;
    const int chunks = (n + kGrain - 1) / kGrain;
    struct Part { std::vector<Cell> cells; CutStats stats; };
    std::vector<Part> parts(size_t(std::max(chunks, 0)));
    auto work = [&](int chunk, int first, int last, int) {
        Part& part = parts[size_t(chunk)];
        part.cells.reserve(size_t(last - first));
        std::vector<Near> near(size_t(n > 0 ? n - 1 : 0));
        Poly buf[2];
        for (int i = first; i < last; ++i) {
            const V p = seeds[size_t(i)];
            int k = 0;
            for (int j = 0; j < n; ++j) if (j != i) near[size_t(k++)] = {m.sq(seeds[size_t(j)] - p), j};
            const Poly* now = &solid;
            int spare = 0, sorted = 0;
            bool empty = false;
            auto reach = [&](const Poly& q) {  // the farthest corner, squared
                double r = 0;
                for (int v = 0; v < q.nv; ++v) r = std::max(r, m.sq(q.at(v) - p));
                return r;
            };
            double far = reach(*now);
            for (int j = 0; j < k && !empty; ++j) {
                if (j == sorted) {  // only as many neighbours are put in order as are needed
                    sorted = std::min(k, sorted + 24);
                    if (sorted < k) std::nth_element(near.begin() + j, near.begin() + sorted - 1, near.begin() + k);
                    std::sort(near.begin() + j, near.begin() + sorted);
                }
                if (near[size_t(j)].d > 4 * far) break;
                const V q = seeds[size_t(near[size_t(j)].i)];
                V normal = m.of(q - p);
                const double l = len(normal);
                if (!(l > 0)) { empty = near[size_t(j)].i < i; continue; }  // the same place twice: the first one gets the cell
                normal = normal * (1 / l);
                ++part.stats.clips;
                const Clip r = clipSafe(*now, normal, dot(normal, (p + q) * 0.5), near[size_t(j)].i, eps, buf[spare], &part.stats.failures);
                if (r == Clip::Empty) empty = true;
                if (r != Clip::Cut) continue;
                now = &buf[spare];
                spare ^= 1;
                far = reach(*now);
            }
            if (!empty) finishAll(*now, eps, part.cells, i, part.stats);
        }
    };
    if (jobs) jobs->chunks(n, kGrain, work);
    else for (int c = 0; c < chunks; ++c) work(c, c * kGrain, std::min(n, (c + 1) * kGrain), 0);
    for (Part& p : parts) {
        for (Cell& c : p.cells) out.push_back(std::move(c));
        if (stats) { stats->clips += p.stats.clips; stats->failures += p.stats.failures; stats->lost += p.stats.lost; }
    }
}

// ---------------------------------------------------------------- where two solids touch

bool patchOf(const Hull& a, const Transform& ta, const Hull& b, const Transform& tb, double gap, Patch& out) {
    out = {};
    const Mat3 ra = toMat3(ta.q), rb = toMat3(tb.q);
    const Vec3 d = tb.p - ta.p;
    double best = 0;
    for (int f = 0; f < a.faceCount(); ++f) {
        const Vec3 n = mul(ra, a.normals[size_t(f)]);
        for (int g = 0; g < b.faceCount(); ++g) {
            const Vec3 m = mul(rb, b.normals[size_t(g)]);
            if (dot(n, m) > -0.99f) continue;
            // distance between the planes, measured at the middle of face g
            Vec3 mid;
            const int b0 = b.faceStart[size_t(g)], b1 = b.faceStart[size_t(g) + 1], a0 = a.faceStart[size_t(f)], a1 = a.faceStart[size_t(f) + 1];
            for (int i = b0; i < b1; ++i) mid += b.verts[b.faceVerts[size_t(i)]];
            mid = d + mul(rb, mid * (1.0f / float(b1 - b0)));
            if (std::fabs(double(dot(n, mid)) - double(a.offsets[size_t(f)])) > gap) continue;
            // both faces in the plane of f, then one clipped by the other (Sutherland-Hodgman)
            const V nn = toV(n);
            V t1, t2;
            frame(nn, t1, t2);
            struct P2 { double x, y; };
            P2 w[2][2 * Hull::kMaxVerts + 8];
            int count = 0, now = 0;
            for (int i = b1 - 1; i >= b0; --i) {  // reversed: seen from A
                const V p = toV(d + mul(rb, b.verts[b.faceVerts[size_t(i)]]));
                w[0][count++] = {dot(p, t1), dot(p, t2)};
            }
            for (int i = a0; i < a1 && count > 0; ++i) {
                const V p = toV(mul(ra, a.verts[a.faceVerts[size_t(i)]])), q = toV(mul(ra, a.verts[a.faceVerts[size_t(i + 1 < a1 ? i + 1 : a0)]]));
                const P2 o{dot(p, t1), dot(p, t2)}, e{dot(q, t1) - o.x, dot(q, t2) - o.y};
                const P2* from = w[now];
                P2* to = w[now ^ 1];
                int m2 = 0;
                for (int k = 0; k < count; ++k) {
                    const P2 u = from[k], v = from[k + 1 < count ? k + 1 : 0];
                    const double su = e.x * (u.y - o.y) - e.y * (u.x - o.x), sv = e.x * (v.y - o.y) - e.y * (v.x - o.x);
                    if (su >= 0) to[m2++] = u;
                    if ((su > 0 && sv < 0) || (su < 0 && sv > 0)) { const double t = su / (su - sv); to[m2++] = {u.x + (v.x - u.x) * t, u.y + (v.y - u.y) * t}; }
                }
                count = m2;
                now ^= 1;
            }
            if (count < 3) continue;
            const P2* p = w[now];
            double area = 0, cx = 0, cy = 0;
            for (int k = 1; k + 1 < count; ++k) {
                const double ax = p[k].x - p[0].x, ay = p[k].y - p[0].y, bx = p[k + 1].x - p[0].x, by = p[k + 1].y - p[0].y, s = 0.5 * (ax * by - ay * bx);
                area += s; cx += s * (ax + bx) / 3; cy += s * (ay + by) / 3;
            }
            if (area <= best || area <= 0) continue;
            best = area;
            cx = cx / area + p[0].x; cy = cy / area + p[0].y;
            // axes along the longest side
            double lx = 1, ly = 0, l2 = 0;
            for (int k = 0; k < count; ++k) {
                const P2 u = p[k], v = p[k + 1 < count ? k + 1 : 0];
                const double x = v.x - u.x, y = v.y - u.y, q = x * x + y * y;
                if (q > l2 * (1 + 1e-6)) { l2 = q; lx = x; ly = y; }
            }
            const double l = std::sqrt(lx * lx + ly * ly);
            lx /= l; ly /= l;
            double i1 = 0, i2 = 0, c1 = 0, c2 = 0;
            for (int k = 0; k < count; ++k) {
                const P2 u = p[k], v = p[k + 1 < count ? k + 1 : 0];
                const double ux = (u.x - cx) * lx + (u.y - cy) * ly, uy = (u.y - cy) * lx - (u.x - cx) * ly;
                const double vx = (v.x - cx) * lx + (v.y - cy) * ly, vy = (v.y - cy) * lx - (v.x - cx) * ly;
                const double s = ux * vy - uy * vx;
                i1 += s * (uy * uy + uy * vy + vy * vy) / 12;
                i2 += s * (ux * ux + ux * vx + vx * vx) / 12;
                c1 = std::max(c1, std::fabs(uy)); c2 = std::max(c2, std::fabs(ux));
            }
            out.area = area;
            out.n = nn;
            out.t1 = t1 * lx + t2 * ly;
            out.center = toV(ta.p) + t1 * cx + t2 * cy + nn * (0.5 * (double(a.offsets[size_t(f)]) + double(dot(n, mid))));
            out.i1 = i1; out.i2 = i2; out.c1 = c1; out.c2 = c2;
        }
    }
    return best > 0;
}

// ---------------------------------------------------------------- simple solids as hulls

std::shared_ptr<const Hull> boxHull(Vec3 e) {
    BoxHullStorage s;
    const HullView v = viewOfBox(e, s);
    auto h = std::make_shared<Hull>();
    h->verts.assign(v.verts, v.verts + 8);
    h->normals.assign(v.normals, v.normals + 6);
    h->offsets.assign(v.offsets, v.offsets + 6);
    h->faceStart.assign(v.faceStart, v.faceStart + 7);
    h->faceVerts.assign(v.faceVerts, v.faceVerts + 24);
    h->edges.assign(v.edges, v.edges + 12);
    h->bounds = {-e, e};
    h->volume = 8 * e.x * e.y * e.z;
    const float k = h->volume / 3;
    h->unitInertia = {k * (e.y * e.y + e.z * e.z), k * (e.x * e.x + e.z * e.z), k * (e.x * e.x + e.y * e.y), 0, 0, 0};
    h->innerRadius = minf(e.x, minf(e.y, e.z));
    measureSkin(*h);
    return h;
}

namespace {
std::shared_ptr<const Hull> withVolume(std::vector<Vec3>& p, float volume) {
    std::shared_ptr<const Hull> h = buildHull(p.data(), int(p.size()), Hull::kMaxVerts);
    if (!h) return h;
    const float k = det::cbrt(volume / h->volume);
    for (Vec3& v : p) v = v * k;
    return buildHull(p.data(), int(p.size()), Hull::kMaxVerts);
}
constexpr float kPi = 3.14159265358979f;
}  // namespace

std::shared_ptr<const Hull> ballHull(float r) {
    const float g = 1.6180339887f;
    static const int kSign[4][2] = {{1, 1}, {1, -1}, {-1, 1}, {-1, -1}};
    std::vector<Vec3> ico, p;
    for (const auto& s : kSign) {
        const float a = float(s[0]), b = float(s[1]) * g;
        ico.push_back(normalize(Vec3{0, a, b})); ico.push_back(normalize(Vec3{a, b, 0})); ico.push_back(normalize(Vec3{b, 0, a}));
    }
    p = ico;
    for (size_t i = 0; i < ico.size(); ++i)
        for (size_t j = i + 1; j < ico.size(); ++j)
            if (dot(ico[i], ico[j]) > 0.4f) p.push_back(normalize(ico[i] + ico[j]));
    for (Vec3& v : p) v = v * r;
    return withVolume(p, 4.0f / 3.0f * kPi * r * r * r);
}

std::shared_ptr<const Hull> capsuleHull(float half, float r) {
    const float q = 0.70710678f;
    static const float kDir[8][2] = {{1, 0}, {0.70710678f, 0.70710678f}, {0, 1}, {-0.70710678f, 0.70710678f}, {-1, 0}, {-0.70710678f, -0.70710678f}, {0, -1}, {0.70710678f, -0.70710678f}};
    std::vector<Vec3> p;
    for (int side = -1; side <= 1; side += 2) {
        const float s = float(side);
        p.push_back({0, s * (half + r), 0});
        for (const auto& d : kDir) {
            p.push_back({d[0] * r, s * half, d[1] * r});
            p.push_back({d[0] * r * q, s * (half + r * q), d[1] * r * q});
        }
    }
    return withVolume(p, kPi * r * r * (2 * half + 4.0f / 3.0f * r));
}

}  // namespace d3::phys::dim3::cut
