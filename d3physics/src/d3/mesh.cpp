// Triangle meshes, height fields, voxel grids: building, box queries, ray casts.
#include <algorithm>
#include <cmath>
#include <cstring>

#include "d3/core/simd.h"
#include "d3/physics/d3/geometry.h"

namespace d3::phys::dim3 {

// ---------------------------------------------------------------- triangle mesh

Triangle TriMesh::triangle(int i) const {
    Triangle t;
    for (int k = 0; k < 3; ++k) t.v[k] = verts[indices[size_t(i) * 3 + size_t(k)]];
    t.index = i;
    t.material = materials.empty() ? uint8_t(0) : materials[size_t(i)];
    t.edgeFlags = edgeFlags[size_t(i)];
    return t;
}

namespace {

struct Ref { Aabb box; Vec3 c; uint32_t tri; };

struct Range { int first, count; };

Aabb boundsOf(const std::vector<Ref>& r, Range g) {
    Aabb b;
    for (int i = g.first; i < g.first + g.count; ++i) b = unite(b, r[size_t(i)].box);
    return b;
}

// Splits a range in two by the surface-area rule over 12 bins; halves the list if that fails.
void split(std::vector<Ref>& r, Range g, Range& left, Range& right, bool halve) {
    constexpr int kBins = 12;
    Aabb cb;
    for (int i = g.first; i < g.first + g.count; ++i) { cb.lo = vmin(cb.lo, r[size_t(i)].c); cb.hi = vmax(cb.hi, r[size_t(i)].c); }
    float best = 1e30f;
    int axis = -1, cut = 0;
    for (int a = 0; a < 3 && !halve; ++a) {
        const float lo = get(cb.lo, a), size = get(cb.hi, a) - lo;
        if (!(size > 0)) continue;
        Aabb box[kBins];
        int n[kBins] = {};
        for (int i = g.first; i < g.first + g.count; ++i) {
            const int k = std::min(kBins - 1, int((get(r[size_t(i)].c, a) - lo) / size * float(kBins)));
            box[k] = unite(box[k], r[size_t(i)].box);
            ++n[k];
        }
        float areaR[kBins];
        int numR[kBins];
        Aabb acc;
        int cnt = 0;
        for (int k = kBins - 1; k > 0; --k) { acc = unite(acc, box[k]); cnt += n[k]; areaR[k] = cnt ? halfArea(acc) : 0; numR[k] = cnt; }
        acc = Aabb{}; cnt = 0;
        for (int k = 0; k < kBins - 1; ++k) {
            acc = unite(acc, box[k]); cnt += n[k];
            if (!cnt || !numR[k + 1]) continue;
            const float cost = halfArea(acc) * float(cnt) + areaR[k + 1] * float(numR[k + 1]);
            if (cost < best) { best = cost; axis = a; cut = k; }
        }
    }
    int mid = g.first + g.count / 2;
    if (axis >= 0) {
        const float lo = get(cb.lo, axis), size = get(cb.hi, axis) - lo;
        auto it = std::stable_partition(r.begin() + g.first, r.begin() + g.first + g.count, [&](const Ref& x) {
            return std::min(kBins - 1, int((get(x.c, axis) - lo) / size * float(kBins))) <= cut;
        });
        mid = int(it - r.begin());
    }
    left = {g.first, mid - g.first};
    right = {mid, g.first + g.count - mid};
}

int32_t buildNode(std::vector<Ref>& r, Range g, std::vector<TriMesh::Node>& nodes, int depth) {
    constexpr int kLeaf = 4;
    constexpr int kHalveFrom = 12;  // a tree of this depth is lopsided; halving bounds the rest, so the stacks of the visitors (96) always do
    Range part[4] = {g, {0, 0}, {0, 0}, {0, 0}};
    int parts = 1;
    while (parts < 4) {  // open the largest part until there are four children
        int big = -1;
        for (int i = 0; i < parts; ++i) if (part[i].count > kLeaf && (big < 0 || part[i].count > part[big].count)) big = i;
        if (big < 0) break;
        Range a, b;
        split(r, part[big], a, b, depth >= kHalveFrom);
        if (a.count == 0 || b.count == 0) { a = {part[big].first, part[big].count / 2}; b = {part[big].first + a.count, part[big].count - a.count}; }
        part[big] = a;
        part[parts++] = b;
    }
    const int32_t id = int32_t(nodes.size());
    nodes.emplace_back();
    for (int k = 0; k < 4; ++k) {
        Aabb box;
        int32_t child = ~int32_t(0);
        if (k < parts) {
            box = boundsOf(r, part[k]);
            if (part[k].count <= kLeaf) child = ~((part[k].first << 3) | (part[k].count - 1));
            else child = buildNode(r, part[k], nodes, depth + 1);
        }
        TriMesh::Node& n = nodes[size_t(id)];
        n.lox[k] = box.lo.x; n.loy[k] = box.lo.y; n.loz[k] = box.lo.z;
        n.hix[k] = box.hi.x; n.hiy[k] = box.hi.y; n.hiz[k] = box.hi.z;
        n.child[k] = child;
    }
    return id;
}

}  // namespace

std::shared_ptr<const TriMesh> buildMesh(const Vec3* verts, int vertCount, const uint32_t* idx, int triCount, const uint8_t* materials) {
    if (vertCount < 3 || triCount < 1) return nullptr;
    auto m = std::make_shared<TriMesh>();
    m->verts.assign(verts, verts + vertCount);
    for (const Vec3& v : m->verts) if (!finite(v)) return nullptr;
    std::vector<Ref> refs;
    refs.reserve(size_t(triCount));
    for (int i = 0; i < triCount; ++i) {
        const uint32_t* t = idx + 3 * i;
        if (t[0] >= uint32_t(vertCount) || t[1] >= uint32_t(vertCount) || t[2] >= uint32_t(vertCount)) return nullptr;
        const Vec3 a = verts[t[0]], b = verts[t[1]], c = verts[t[2]];
        const float longest = maxf(lengthSq(b - a), maxf(lengthSq(c - b), lengthSq(a - c)));
        if (!(length(cross(b - a, c - a)) > 1e-6f * longest)) continue;  // no usable normal
        Ref r;
        r.box = {vmin(a, vmin(b, c)), vmax(a, vmax(b, c))};
        r.c = center(r.box);
        r.tri = uint32_t(i);
        refs.push_back(r);
    }
    if (refs.empty()) return nullptr;
    buildNode(refs, {0, int(refs.size())}, m->nodes, 0);
    m->bounds = boundsOf(refs, {0, int(refs.size())});
    for (const Ref& r : refs) {
        for (int k = 0; k < 3; ++k) m->indices.push_back(idx[3 * r.tri + uint32_t(k)]);
        if (materials) m->materials.push_back(materials[r.tri]);
    }
    // Which edges can be touched from the side. Vertices are matched by position, so meshes with
    // split vertices (normals, UV seams) work too.
    const int n = m->triangleCount();
    std::vector<uint32_t> order(m->verts.size()), weld(m->verts.size());
    for (size_t i = 0; i < order.size(); ++i) order[i] = uint32_t(i);
    auto less = [&](uint32_t a, uint32_t b) {
        const Vec3 p = m->verts[a], q = m->verts[b];
        if (p.x != q.x) return p.x < q.x;
        if (p.y != q.y) return p.y < q.y;
        if (p.z != q.z) return p.z < q.z;
        return a < b;
    };
    std::sort(order.begin(), order.end(), less);
    for (size_t i = 0; i < order.size(); ++i) {
        const bool same = i > 0 && lengthSq(m->verts[order[i]] - m->verts[order[i - 1]]) == 0;
        weld[order[i]] = same ? weld[order[i - 1]] : order[i];
    }
    struct Edge { uint32_t a, b; int tri, k; };
    std::vector<Edge> edges;
    edges.reserve(size_t(n) * 3);
    for (int i = 0; i < n; ++i)
        for (int k = 0; k < 3; ++k) {
            const uint32_t a = weld[m->indices[size_t(i * 3 + k)]], b = weld[m->indices[size_t(i * 3 + (k + 1) % 3)]];
            edges.push_back({std::min(a, b), std::max(a, b), i, k});
        }
    std::sort(edges.begin(), edges.end(), [](const Edge& x, const Edge& y) {
        if (x.a != y.a) return x.a < y.a;
        if (x.b != y.b) return x.b < y.b;
        return x.tri != y.tri ? x.tri < y.tri : x.k < y.k;
    });
    m->edgeFlags.assign(size_t(n), 7);
    for (size_t i = 0; i < edges.size();) {
        size_t j = i;
        while (j < edges.size() && edges[j].a == edges[i].a && edges[j].b == edges[i].b) ++j;
        if (j - i == 2) {
            const Triangle t0 = m->triangle(edges[i].tri), t1 = m->triangle(edges[i + 1].tri);
            const Vec3 n0 = normalize(cross(t0.v[1] - t0.v[0], t0.v[2] - t0.v[0]));
            const Vec3 far = t1.v[(edges[i + 1].k + 2) % 3], on = t0.v[edges[i].k];
            const Vec3 away = far - on;
            // the neighbour bends away from the outside by more than about one degree: a real ridge
            if (!(dot(n0, away) < -0.0175f * length(away))) {
                m->edgeFlags[size_t(edges[i].tri)] &= uint8_t(~(1u << edges[i].k));
                m->edgeFlags[size_t(edges[i + 1].tri)] &= uint8_t(~(1u << edges[i + 1].k));
            }
        }
        i = j;
    }
    return m;
}

int detail::nodeOverlap(const TriMesh::Node& n, const Aabb& b) {
    using namespace simd;
    const M4 x = (load(n.lox) <= splat(b.hi.x)) & (load(n.hix) >= splat(b.lo.x));
    const M4 y = (load(n.loy) <= splat(b.hi.y)) & (load(n.hiy) >= splat(b.lo.y));
    const M4 z = (load(n.loz) <= splat(b.hi.z)) & (load(n.hiz) >= splat(b.lo.z));
    return bits(x & y & z);  // an unused child has an inside-out box and never overlaps
}

// ---------------------------------------------------------------- height field

std::shared_ptr<const HeightField> makeHeightField(int nx, int nz, float cell, std::vector<float> heights, std::vector<uint8_t> materials) {
    if (nx < 2 || nz < 2 || !(cell > 0) || heights.size() != size_t(nx) * size_t(nz)) return nullptr;
    if (!materials.empty() && materials.size() != size_t(nx - 1) * size_t(nz - 1)) return nullptr;
    auto h = std::make_shared<HeightField>();
    h->nx = nx; h->nz = nz; h->cell = cell;
    h->heights = std::move(heights);
    h->materials = std::move(materials);
    h->lo = 1e30f; h->hi = -1e30f;
    for (float v : h->heights) { if (!std::isfinite(v)) return nullptr; h->lo = minf(h->lo, v); h->hi = maxf(h->hi, v); }
    return h;
}

float HeightField::heightAt(float x, float z) const {
    const float fx = clampf(x / cell + 0.5f * float(nx - 1), 0, float(nx - 1)), fz = clampf(z / cell + 0.5f * float(nz - 1), 0, float(nz - 1));
    const int ix = std::min(int(fx), nx - 2), iz = std::min(int(fz), nz - 2);
    const float u = fx - float(ix), v = fz - float(iz);
    const size_t i = size_t(iz) * size_t(nx) + size_t(ix);
    const float a = heights[i], b = heights[i + 1], c = heights[i + size_t(nx)], d = heights[i + size_t(nx) + 1];
    return u + v <= 1 ? a + (b - a) * u + (c - a) * v : d + (c - d) * (1 - u) + (b - d) * (1 - v);  // the same two triangles
}

uint8_t detail::heightEdgeFlags(const HeightField& h, int x, int z, int half) {
    auto vert = [&](int i, int j) { return h.vertex(i, j); };
    // is the ridge between a triangle (n through p) and the far vertex q of its neighbour convex?
    auto ridge = [](Vec3 n, Vec3 p, Vec3 q) { const Vec3 d = q - p; return dot(n, d) < -0.0175f * length(d); };
    const Vec3 a = vert(x, z), b = vert(x + 1, z), c = vert(x, z + 1), d = vert(x + 1, z + 1);
    uint8_t f = 0;
    if (half == 0) {
        const Vec3 n = normalize(cross(c - a, b - c));
        if (x == 0 || ridge(n, a, vert(x - 1, z + 1))) f |= 1;  // a -> c, neighbour (x-1) upper half: far corner (x-1, z+1)
        if (ridge(n, c, d)) f |= 2;
        if (z == 0 || ridge(n, a, vert(x + 1, z - 1))) f |= 4;  // b -> a, neighbour (z-1) upper half: far corner (x+1, z-1)
    } else {
        const Vec3 n = normalize(cross(b - d, c - b));
        if (x == h.nx - 2 || ridge(n, d, vert(x + 2, z))) f |= 1;  // d -> b, neighbour (x+1) lower half: far corner (x+2, z)
        if (ridge(n, c, a)) f |= 2;
        if (z == h.nz - 2 || ridge(n, d, vert(x, z + 2))) f |= 4;
    }
    return f;
}

// ---------------------------------------------------------------- rays

bool rayTriangle(Vec3 o, Vec3 d, const Triangle& t, float maxFraction, RayCastOut& out, float slack) {
    const Vec3 e1 = t.v[1] - t.v[0], e2 = t.v[2] - t.v[0], n = cross(e1, e2);
    const float den = -dot(d, n);
    if (!(den > 0)) return false;  // one-sided: only the outside is solid
    const Vec3 s = o - t.v[0];
    const float f = dot(s, n);
    if (f < 0 || f > maxFraction * den) return false;
    const Vec3 q = cross(s, d);  // Moeller-Trumbore, scaled by den
    const float u = dot(e2, q), v = -dot(e1, q);
    const float outside = maxf(maxf(-u, -v), u + v - den);
    if (outside > 0) {
        // On an edge both neighbours may round to "beside me", and the ray falls through the seam. So what
        // misses by no more than the rounding error (some 1e-7 of the distance) or `slack` counts as met.
        const float off = slack * slack + 2.5e-13f * lengthSq(s);
        if (!(outside * outside <= off * lengthSq(d) * (lengthSq(e1) + lengthSq(e2)))) return false;
    }
    out.fraction = f / den;
    out.normal = normalize(n);
    out.triangle = t.index;
    out.material = t.material;
    return true;
}

bool rayCast(const TriMesh& m, Vec3 o, Vec3 d, float maxFraction, RayCastOut& out) {
    if (m.nodes.empty()) return false;
    using namespace simd;
    auto inv = [](float v) { return v != 0 ? 1.0f / v : (std::signbit(v) ? -1e30f : 1e30f); };
    const V3x4 org = splat3(o.x, o.y, o.z), id = splat3(inv(d.x), inv(d.y), inv(d.z));
    struct Entry { int32_t id; float t; };
    Entry stack[96];
    int top = 0;
    stack[top++] = {0, 0};
    float best = maxFraction;
    bool hit = false;
    while (top > 0) {
        const Entry e = stack[--top];
        if (e.t > best) continue;
        if (e.id < 0) {
            const uint32_t code = uint32_t(~e.id);
            const int first = int(code >> 3), count = int(code & 7u) + 1;
            for (int i = first; i < first + count; ++i)
                if (rayTriangle(o, d, m.triangle(i), best, out)) { best = out.fraction; hit = true; }
            continue;
        }
        const TriMesh::Node& n = m.nodes[size_t(e.id)];
        const F4 x0 = (load(n.lox) - org.x) * id.x, x1 = (load(n.hix) - org.x) * id.x;
        const F4 y0 = (load(n.loy) - org.y) * id.y, y1 = (load(n.hiy) - org.y) * id.y;
        const F4 z0 = (load(n.loz) - org.z) * id.z, z1 = (load(n.hiz) - org.z) * id.z;
        const F4 in = max(max(min(x0, x1), min(y0, y1)), max(min(z0, z1), zero()));
        const F4 go = min(min(max(x0, x1), max(y0, y1)), min(max(z0, z1), splat(best)));
        int hits = bits(in <= go * splat(1.000001f));  // a flat box met exactly at its side must not be lost
        // unused children: inside-out boxes can pass the slab test, so check the box itself
        hits &= bits(load(n.lox) <= load(n.hix));
        alignas(16) float t[4];
        store(t, in);
        int order[4], cnt = 0;
        for (int k = 0; k < 4; ++k)
            if ((hits >> k) & 1) { int j = cnt++; while (j > 0 && t[order[j - 1]] < t[k]) { order[j] = order[j - 1]; --j; } order[j] = k; }
        for (int k = 0; k < cnt; ++k) stack[top++] = {n.child[order[k]], t[order[k]]};  // the nearest ends on top
    }
    return hit;
}

bool rayCast(const HeightField& h, Vec3 o, Vec3 d, float maxFraction, RayCastOut& out) {
    // walk the cells under the ray (2D DDA)
    const float k = 1.0f / h.cell;
    const float ox = o.x * k + 0.5f * float(h.nx - 1), oz = o.z * k + 0.5f * float(h.nz - 1), dx = d.x * k, dz = d.z * k;
    float t0 = 0, t1 = maxFraction;
    auto slab = [&](float p, float v, float lo, float hi) {
        if (v == 0) return p >= lo && p <= hi;
        float a = (lo - p) / v, b = (hi - p) / v;
        if (a > b) std::swap(a, b);
        t0 = maxf(t0, a); t1 = minf(t1, b);
        return t0 <= t1;
    };
    if (!slab(ox, dx, 0, float(h.nx - 1)) || !slab(oz, dz, 0, float(h.nz - 1)) || !slab(o.y, d.y, h.lo - 1e-3f, h.hi + 1e-3f)) return false;
    int x = std::clamp(detail::cellFloor(ox + dx * t0), 0, h.nx - 2), z = std::clamp(detail::cellFloor(oz + dz * t0), 0, h.nz - 2);
    const int sx = dx > 0 ? 1 : -1, sz = dz > 0 ? 1 : -1;
    const float slack = 2.5e-7f * h.cell * float(h.nx + h.nz);  // m: which cell a ray on a grid line is in is a matter of rounding
    for (int guard = 0; guard < 2 * (h.nx + h.nz) + 4; ++guard) {
        const int cell = z * (h.nx - 1) + x;
        const uint8_t mat = h.materials.empty() ? uint8_t(0) : h.materials[size_t(cell)];
        if (mat != 255) {
            Triangle t;
            t.material = mat;
            bool hit = false;
            t.v[0] = h.vertex(x, z); t.v[1] = h.vertex(x, z + 1); t.v[2] = h.vertex(x + 1, z); t.index = cell * 2;
            float best = maxFraction;
            if (rayTriangle(o, d, t, best, out, slack)) { hit = true; best = out.fraction; }
            t.v[0] = h.vertex(x + 1, z + 1); t.v[1] = h.vertex(x + 1, z); t.v[2] = h.vertex(x, z + 1); t.index = cell * 2 + 1;
            if (rayTriangle(o, d, t, best, out, slack)) hit = true;
            if (hit) return true;
        }
        const float tx = dx != 0 ? (float(x + (sx > 0)) - ox) / dx : 1e30f, tz = dz != 0 ? (float(z + (sz > 0)) - oz) / dz : 1e30f;
        if (minf(tx, tz) > t1) return false;
        if (tx < tz) x += sx; else z += sz;
        if (x < 0 || z < 0 || x > h.nx - 2 || z > h.nz - 2) return false;
    }
    return false;
}

bool rayCast(const VoxelGrid& g, Vec3 o, Vec3 d, float maxFraction, RayCastOut& out) {
    const float k = 1.0f / g.cell;
    const float p[3] = {o.x * k, o.y * k, o.z * k}, v[3] = {d.x * k, d.y * k, d.z * k};
    const int n[3] = {g.nx, g.ny, g.nz};
    float t0 = 0, t1 = maxFraction;
    int entered = -1;
    for (int a = 0; a < 3; ++a) {
        if (v[a] == 0) { if (p[a] < 0 || p[a] > float(n[a])) return false; continue; }
        float x = -p[a] / v[a], y = (float(n[a]) - p[a]) / v[a];
        if (x > y) std::swap(x, y);
        if (x > t0) { t0 = x; entered = a; }
        t1 = minf(t1, y);
    }
    if (t0 > t1) return false;
    int c[3], s[3];
    for (int a = 0; a < 3; ++a) { c[a] = std::clamp(detail::cellFloor(p[a] + v[a] * t0), 0, n[a] - 1); s[a] = v[a] > 0 ? 1 : -1; }
    float t = t0;
    int axis = entered;
    for (int guard = 0; guard < n[0] + n[1] + n[2] + 3; ++guard) {
        const uint8_t mat = g.at(c[0], c[1], c[2]);
        if (mat && axis >= 0) {  // a ray that starts inside a block leaves it freely, like the one-sided triangles
            out.fraction = t;
            out.normal = {0, 0, 0};
            setAt(out.normal, axis, float(-s[axis]));
            out.triangle = (c[0] + g.nx * (c[1] + g.ny * c[2])) * 12 + 2 * (axis * 2 + (s[axis] > 0 ? 0 : 1));
            out.material = mat;
            return true;
        }
        float next = 1e30f;
        for (int a = 0; a < 3; ++a) {
            if (v[a] == 0) continue;
            const float ta = (float(c[a] + (s[a] > 0)) - p[a]) / v[a];
            if (ta < next) { next = ta; axis = a; }
        }
        if (next > t1) return false;
        t = next;
        c[axis] += s[axis];
        if (c[axis] < 0 || c[axis] >= n[axis]) return false;
        if (mat && g.at(c[0], c[1], c[2])) { axis = -1; }  // still inside the block the ray started in
    }
    return false;
}

bool rayCast(const HullView& h, Vec3 o, Vec3 d, float maxFraction, RayCastOut& out) {
    float t0 = 0, t1 = maxFraction;
    int face = -1;
    for (int f = 0; f < h.faceCount; ++f) {
        const float dist = dot(h.normals[f], o) - h.offsets[f], v = dot(h.normals[f], d);
        if (v == 0) { if (dist > 0) return false; continue; }
        const float t = -dist / v;
        if (v < 0) { if (t > t0) { t0 = t; face = f; } }
        else if (t < t1) t1 = t;
        if (t0 > t1) return false;
    }
    if (face < 0) return false;  // starts inside
    out.fraction = t0;
    out.normal = h.normals[face];
    out.triangle = face;
    return true;
}

}  // namespace d3::phys::dim3
