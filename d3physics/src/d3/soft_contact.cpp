// D3 Physics 3D: soft things against the shapes of the world, and against themselves.
//
// Once per step every particle looks for the surfaces it could reach and keeps up to two planes,
// fixed to the bodies. The sub-steps only ask on which side of the planes the particles are. A
// particle that moves far within the step is swept along a ray (relative to the shape), so it
// stops at a thin wall. Corners of boxes and hulls, small balls and capsules are tested against
// the triangles of the cloth the other way round.
#include <algorithm>
#include <cmath>

#include "soft_impl.h"

namespace d3::phys::dim3::soft {

using namespace simd;

namespace {

constexpr int kChunk = 256;    // particles
constexpr int kCluster = 32;   // triangles

struct Cand { float d; Vec3 n; float plane; int32_t near; };  // allowed: dot(n, x) >= plane

struct Finder {
    Object& o;
    const Step& s;
    float dt, thick, margin;
    Cand (*best)[kPlanes];  // of particle base ..
    int base = 0;

    void add(int i, int near, float d, Vec3 n, float plane) {
        Cand* b = best[i - base];
        const Cand c{d, n, plane, near};
        for (int l = 0; l < kPlanes && b[l].near >= 0; ++l) if (dot(b[l].n, n) > 0.9f) {  // the same surface once
            if (std::fabs(d) < std::fabs(b[l].d)) b[l] = c;
            return;
        }
        int l = 0;
        while (l < kPlanes && b[l].near >= 0 && b[l].d <= d) ++l;
        if (l == kPlanes) return;
        for (int k = kPlanes - 1; k > l; --k) b[k] = b[k - 1];
        b[l] = c;
    }

    // Returns true if the ray decided: a hit is noted, a miss means "nothing in the way".
    bool swept(int i, int near, const NearShape& g, Vec3 move, float d) {
        if (d < 0) return false;
        const Shape& shape = s.world->shapes[size_t(g.shape)];
        RayCastOut hit;
        const Vec3 x = at(o, i);
        if (!rayShape(shape, s.world->bodies[size_t(shape.body)], moved(o.origin, x), move, 1.0f, hit)) return d > 2 * thick;
        const Vec3 p = x + move * hit.fraction;
        add(i, near, 0, hit.normal, dot(hit.normal, p) + thick);
        return true;
    }
    // A fast one against something hollow: if the ray hits, look at what else is near the place where it
    // lands (x: relative to the origin; local; what is left of the way there).
    void landed(int i, int near, const NearShape& g, Vec3 move, Vec3& x, Vec3& local, Vec3& way) {
        const Shape& shape = s.world->shapes[size_t(g.shape)];
        RayCastOut hit;
        if (!rayShape(shape, s.world->bodies[size_t(shape.body)], moved(o.origin, x), move, 1.0f, hit)) return;
        x += move * hit.fraction;
        add(i, near, 0, hit.normal, dot(hit.normal, x) + thick);
        x += hit.normal * (0.5f * thick);
        local = tmul(g.R, x - g.p);
        way = {};
    }
    Vec3 motion(int i, const NearShape& g) const { return (speed(o, i) - g.move - cross(g.spin, at(o, i) - g.p)) * dt; }

    template <class Distance>  // SIMD: (local or world position) -> distance and world normal
    void convex(int near, const NearShape& g, int b, int e, Distance&& f) {
        const F4 T = splat(dt), reach = splat(thick + margin), small2 = splat(g.small * g.small), turns = splat(g.round || s.world->shapes[size_t(g.shape)].c.type == ShapeType::Plane ? 0.7f : 0.0f);
        const V3x4 P = splat3(g.p.x, g.p.y, g.p.z), M = splat3(g.move.x, g.move.y, g.move.z), W = splat3(g.spin.x, g.spin.y, g.spin.z);
        for (int i = b; i < e; i += 4) {
            const size_t k = size_t(i);
            const V3x4 x{load(&o.x[k]), load(&o.y[k]), load(&o.z[k])}, r = x - P;
            const V3x4 mv = (V3x4{load(&o.vx[k]), load(&o.vy[k]), load(&o.vz[k])} - M - cross(W, r)) * T;
            V3x4 n;
            const F4 d = f(r, n);
            // The threads can turn a motion within the step (the corner of a cloth whips round). Balls,
            // capsules and planes are looked for that far; the face of a box ends somewhere.
            const F4 far = dot(mv, mv);
            const M4 close = d < reach + max(turns * sqrt(far), zero() - dot(n, mv)), fast = far > small2;
            int bitsClose = bits(close);
            if (i + 4 > e) bitsClose &= (1 << (e - i)) - 1;
            if (!bitsClose) continue;
            const int bitsFast = bits(fast);
            alignas(16) float q[4][4];
            store(q[0], d); store(q[1], n.x); store(q[2], n.y); store(q[3], n.z);
            for (int l = 0; l < 4; ++l) {
                if (!((bitsClose >> l) & 1) || !(o.w[k + size_t(l)] > 0)) continue;
                if (!g.round && ((bitsFast >> l) & 1) && swept(i + l, near, g, motion(i + l, g), q[0][l])) continue;
                const Vec3 nn{q[1][l], q[2][l], q[3][l]};
                add(i + l, near, q[0][l], nn, dot(nn, at(o, i + l)) - q[0][l] + thick);
            }
        }
    }

    void look(int near, const NearShape& g, int b, int e, std::vector<Triangle>& tris);
    void triangles(int near, const NearShape& g, int b, int e, std::vector<Triangle>& tris);
    void field(int near, const NearShape& g, const HeightField& h, int b, int e);
    void voxels(int near, const NearShape& g, const VoxelGrid& v, int b, int e);
};

void Finder::look(int near, const NearShape& g, int b, int e, std::vector<Triangle>& tris) {
    const Shape& shape = s.world->shapes[size_t(g.shape)];
    const Convex& c = shape.c;
    const V3x4 cx = splat3(g.R.cx.x, g.R.cx.y, g.R.cx.z), cy = splat3(g.R.cy.x, g.R.cy.y, g.R.cy.z), cz = splat3(g.R.cz.x, g.R.cz.y, g.R.cz.z);
    const F4 tiny = splat(1e-12f), one = splat(1);
    switch (c.type) {
        case ShapeType::Plane: {
            const Vec3 n = mul(g.R, shape.planeNormal);
            const V3x4 N = splat3(n.x, n.y, n.z);
            convex(near, g, b, e, [&](V3x4 r, V3x4& out) { out = N; return dot(r, N); });
            break;
        }
        case ShapeType::Sphere: {
            const F4 R = splat(c.radius);
            convex(near, g, b, e, [&](V3x4 r, V3x4& out) {
                const F4 l = sqrt(dot(r, r)), k = one / max(l, tiny);
                out = {r.x * k, select(l > tiny, r.y * k, one), r.z * k};
                return l - R;
            });
            break;
        }
        case ShapeType::Capsule: {
            const F4 R = splat(c.radius), H = splat(c.half.y);
            convex(near, g, b, e, [&](V3x4 r, V3x4& out) {
                const V3x4 q = r - cy * clamp(dot(r, cy), zero() - H, H);
                const F4 l = sqrt(dot(q, q)), k = one / max(l, tiny);
                out = select(l > tiny, q * k, cx);
                return l - R;
            });
            break;
        }
        case ShapeType::Box: {
            // the face with the largest gap: exact beside a face, a little early beyond an edge
            const F4 hx = splat(c.half.x), hy = splat(c.half.y), hz = splat(c.half.z);
            convex(near, g, b, e, [&](V3x4 r, V3x4& out) {
                const F4 x = dot(r, cx), y = dot(r, cy), z = dot(r, cz);
                const F4 dx = abs(x) - hx, dy = abs(y) - hy, dz = abs(z) - hz, d = max(max(dx, dy), dz);
                const M4 isX = dx == d, isY = dy == d;
                const V3x4 nx = select(x < zero(), splat3(0, 0, 0) - cx, cx), ny = select(y < zero(), splat3(0, 0, 0) - cy, cy), nz = select(z < zero(), splat3(0, 0, 0) - cz, cz);
                out = select(isX, nx, select(isY, ny, nz));
                return d;
            });
            break;
        }
        case ShapeType::Hull: {
            const Hull& h = *shape.hull;
            convex(near, g, b, e, [&](V3x4 r, V3x4& out) {
                const V3x4 q{dot(r, cx), dot(r, cy), dot(r, cz)};
                F4 d = splat(-1e30f);
                V3x4 n = splat3(0, 1, 0);
                for (size_t f = 0; f < h.normals.size(); ++f) {
                    const V3x4 m = splat3(h.normals[f].x, h.normals[f].y, h.normals[f].z);
                    const F4 v = dot(q, m) - splat(h.offsets[f]);
                    const M4 more = v > d;
                    d = select(more, v, d);
                    n = select(more, m, n);
                }
                out = cx * n.x + cy * n.y + cz * n.z;
                return d;
            });
            break;
        }
        case ShapeType::Mesh: triangles(near, g, b, e, tris); break;
        case ShapeType::HeightField: field(near, g, *shape.field, b, e); break;
        case ShapeType::Voxels: voxels(near, g, *shape.voxels, b, e); break;
    }
}

// Triangles are solid behind, but only a little: 2 thicknesses.
void Finder::triangles(int near, const NearShape& g, int b, int e, std::vector<Triangle>& tris) {
    const TriMesh& m = *s.world->shapes[size_t(g.shape)].mesh;
    const float back = maxf(2 * thick, 0.02f), edge = thick;
    for (int i0 = b; i0 < e; i0 += 16) {
        const int i1 = std::min(i0 + 16, e);
        Vec3 x[16], y[16], mv[16];
        Aabb box;
        for (int i = i0; i < i1; ++i) {
            x[i - i0] = at(o, i);
            y[i - i0] = tmul(g.R, x[i - i0] - g.p);
            mv[i - i0] = tmul(g.R, motion(i, g));
            const Vec3 a = y[i - i0], c = a + mv[i - i0];
            box = unite(box, {vmin(a, c), vmax(a, c)});
        }
        tris.clear();
        forTriangles(m, grown(box, thick + margin), [&](const Triangle& t) { tris.push_back(t); });
        if (tris.empty()) continue;
        uint32_t done = 0;
        for (int i = i0; i < i1; ++i)
            if (!(o.w[size_t(i)] > 0)) done |= 1u << (i - i0);
            else if (lengthSq(mv[i - i0]) > g.small * g.small) landed(i, near, g, mul(g.R, mv[i - i0]), x[i - i0], y[i - i0], mv[i - i0]);
        for (const Triangle& t : tris) {
            const Vec3 n = normalize(cross(t.v[1] - t.v[0], t.v[2] - t.v[0]));
            if (lengthSq(n) == 0) continue;
            Vec3 in[3];
            for (int k = 0; k < 3; ++k) in[k] = normalize(cross(n, t.v[(k + 1) % 3] - t.v[k]));
            const Vec3 world = mul(g.R, n);
            for (int i = i0; i < i1; ++i) {
                if ((done >> (i - i0)) & 1) continue;
                const Vec3 p = y[i - i0];
                const float d = dot(n, p - t.v[0]);
                if (d < -back || d >= thick + margin + maxf(0, -dot(n, mv[i - i0]))) continue;
                if (dot(in[0], p - t.v[0]) < -edge || dot(in[1], p - t.v[1]) < -edge || dot(in[2], p - t.v[2]) < -edge) continue;
                // the far side of a thin wall must not win over the near one
                const Cand* c = best[i - base];
                if (d < 0 && c[0].near == near && c[0].d >= 0) continue;
                if (d >= 0 && c[0].near == near && c[0].d < 0) for (Cand& q : best[i - base]) q.near = -1;
                add(i, near, d, world, dot(world, x[i - i0]) - d + thick);
            }
        }
    }
}

void Finder::field(int near, const NearShape& g, const HeightField& h, int b, int e) {
    const float k = 1.0f / h.cell, ox = 0.5f * float(h.nx - 1), oz = 0.5f * float(h.nz - 1);
    for (int i = b; i < e; ++i) {
        if (!(o.w[size_t(i)] > 0)) continue;
        const Vec3 p = tmul(g.R, at(o, i) - g.p);
        const float gx = p.x * k + ox, gz = p.z * k + oz;
        const Vec3 mv = motion(i, g);
        if (lengthSq(mv) > g.small * g.small && swept(i, near, g, mv, 1e30f)) continue;
        if (!(gx >= 0 && gz >= 0 && gx <= float(h.nx - 1) && gz <= float(h.nz - 1))) continue;
        const int x = std::min(int(gx), h.nx - 2), z = std::min(int(gz), h.nz - 2);
        if (!h.materials.empty() && h.materials[size_t(z * (h.nx - 1) + x)] == 255) continue;
        const float fx = gx - float(x), fz = gz - float(z);
        const float* row = &h.heights[size_t(z) * size_t(h.nx) + size_t(x)];
        const float A = row[0], B = row[1], C = row[h.nx], D = row[h.nx + 1];
        const bool first = fx + fz < 1;
        const float sx = first ? B - A : D - C, sz = first ? C - A : D - B;
        const float height = first ? A + sx * fx + sz * fz : D - sx * (1 - fx) - sz * (1 - fz);
        const Vec3 n = normalize(Vec3{-sx * k, 1, -sz * k});
        const float d = (p.y - height) * n.y;
        const Vec3 world = mul(g.R, n);
        if (d < -(1 + h.cell) || d >= thick + margin + maxf(0, -dot(world, mv))) continue;
        add(i, near, d, world, dot(world, at(o, i)) - d + thick);
    }
}

void Finder::voxels(int near, const NearShape& g, const VoxelGrid& v, int b, int e) {
    const float k = 1.0f / v.cell;
    for (int i = b; i < e; ++i) {
        if (!(o.w[size_t(i)] > 0)) continue;
        const Vec3 mw = motion(i, g);
        Vec3 x = at(o, i), mv = tmul(g.R, mw);
        Vec3 q = tmul(g.R, x - g.p);
        if (lengthSq(mw) > g.small * g.small) landed(i, near, g, mw, x, q, mv);
        q = q * k;
        const int c[3] = {detail::cellFloor(q.x), detail::cellFloor(q.y), detail::cellFloor(q.z)};
        // distance to both sides of the cell along every axis, and which are near enough to matter
        float gap[3][2];
        bool reach[3][2];
        for (int a = 0; a < 3; ++a) for (int up = 0; up < 2; ++up) {
            gap[a][up] = (up ? float(c[a] + 1) - get(q, a) : get(q, a) - float(c[a])) * v.cell;
            reach[a][up] = gap[a][up] < thick + margin + maxf(0, up ? get(mv, a) : -get(mv, a));
        }
        const auto axis = [&](int a, int up, float s) { return mul(g.R, Vec3{a == 0 ? s * float(2 * up - 1) : 0.0f, a == 1 ? s * float(2 * up - 1) : 0.0f, a == 2 ? s * float(2 * up - 1) : 0.0f}); };
        if (v.at(c[0], c[1], c[2])) {  // inside: out through the nearest open face
            float least = 1e30f;
            Vec3 out = axis(1, 1, 1);
            for (int a = 0; a < 3; ++a) for (int up = 0; up < 2; ++up) {
                int f[3] = {c[0], c[1], c[2]};
                f[a] += 2 * up - 1;
                if (gap[a][up] < least && !v.at(f[0], f[1], f[2])) { least = gap[a][up]; out = axis(a, up, 1); }
            }
            if (least > 1e29f) least = v.cell;
            add(i, near, -least, out, dot(out, x) + least + thick);
            continue;
        }
        // Neighbours over a face, then over an edge, then over a corner. Beyond an edge the face with the
        // larger gap counts, as with a box; a neighbour behind another solid one does not matter.
        bool open[3][3][3];
        for (int count = 1; count <= 3; ++count)
            for (int dz = -1; dz <= 1; ++dz) for (int dy = -1; dy <= 1; ++dy) for (int dx = -1; dx <= 1; ++dx) {
                const int f[3] = {dx, dy, dz};
                if ((dx != 0) + (dy != 0) + (dz != 0) != count) continue;
                bool& here = open[dx + 1][dy + 1][dz + 1];
                here = false;
                bool ok = true;
                float d = -1;
                int most = 0;
                for (int a = 0; a < 3; ++a) if (f[a]) {
                    ok = ok && reach[a][f[a] > 0];
                    if (count > 1) { int p[3] = {dx, dy, dz}; p[a] = 0; ok = ok && open[p[0] + 1][p[1] + 1][p[2] + 1]; }
                    if (gap[a][f[a] > 0] > d) { d = gap[a][f[a] > 0]; most = a; }
                }
                if (!ok) continue;
                if (!v.at(c[0] + dx, c[1] + dy, c[2] + dz)) { here = true; continue; }
                const Vec3 n = axis(most, f[most] > 0, -1);
                add(i, near, d, n, dot(n, x) - d + thick);
            }
    }
}

// Corners and small round things against the triangles of the surface.
void findPoints(Object& o, const Step& s, float dt, float margin) {
    o.points3.clear();
    if (o.kind == SoftKind::Strands || o.shown.empty()) return;
    const bool rope = o.kind == SoftKind::Rope;
    const size_t per = rope ? 2 : 3;
    const int count = int(o.shown.size() / per);
    bool built = false;
    for (const NearShape& g : o.near) {
        const Shape& shape = s.world->shapes[size_t(g.shape)];
        const Convex& c = shape.c;
        if (c.type > ShapeType::Hull) continue;
        Vec3 pts[Hull::kMaxVerts];
        int n = 0;
        float radius = 0;
        if (c.type == ShapeType::Sphere) { if (c.radius > 1.5f * o.cell) continue; pts[n++] = {}; radius = c.radius; }
        else if (c.type == ShapeType::Capsule) {
            if (c.radius > 1.5f * o.cell) continue;
            radius = c.radius;
            const int m = std::clamp(int(2 * c.half.y / maxf(maxf(radius, 0.5f * o.cell), 1e-4f)) + 2, 2, 24);
            for (int k = 0; k < m; ++k) pts[n++] = {0, c.half.y * (2 * float(k) / float(m - 1) - 1), 0};
        } else if (rope) continue;
        else if (c.type == ShapeType::Box) for (int k = 0; k < 8; ++k) pts[n++] = {k & 1 ? c.half.x : -c.half.x, k & 2 ? c.half.y : -c.half.y, k & 4 ? c.half.z : -c.half.z};
        else for (const Vec3& v : shape.hull->verts) if (n < Hull::kMaxVerts) pts[n++] = v;
        if (!built) {
            built = true;
            o.clusters.clear();
            for (int b = 0; b < count; b += kCluster) {
                Aabb box;
                for (size_t i = size_t(b) * per; i < size_t(std::min(b + kCluster, count)) * per; ++i) {
                    const Vec3 p = at(o, int(o.shown[i])), q = p + speed(o, int(o.shown[i])) * dt;
                    box = unite(box, {vmin(p, q), vmax(p, q)});
                }
                o.clusters.push_back(grown(box, o.def.thickness + margin));
            }
        }
        const float reach = radius + o.def.thickness;
        const Proxy& body = (*s.proxies)[size_t(g.proxy)];
        const Vec3 center = between(o.origin, body.x);
        for (int k = 0; k < n; ++k) {
            const Vec3 p = g.p + mul(g.R, pts[k]), move = (g.move + cross(g.spin, p - g.p)) * dt;
            const Aabb swath = grown({vmin(p, p + move), vmax(p, p + move)}, radius);
            float first = 1e30f;
            PointContact hit;
            for (size_t cl = 0; cl < o.clusters.size(); ++cl) {
                if (!overlap(o.clusters[cl], swath)) continue;
                for (int t = int(cl) * kCluster; t < std::min(int(cl + 1) * kCluster, count); ++t) {
                    const int i[3] = {int(o.shown[size_t(t) * per]), int(o.shown[size_t(t) * per + 1]), int(o.shown[size_t(t) * per + per - 1])};
                    const Vec3 a = at(o, i[0]), b = at(o, i[1]), d = at(o, i[2]);
                    if (rope) {
                        // a ball against a straight piece
                        const Vec3 ab = b - a, v = (speed(o, i[0]) + speed(o, i[1])) * (0.5f * dt) - move;
                        const float u = clampf(dot(p - a, ab) / maxf(lengthSq(ab), 1e-12f), 0, 1), l = length(p - a - ab * u);
                        const Vec3 dir = l > 1e-9f ? (p - a - ab * u) * (1.0f / l) : Vec3{0, 1, 0};
                        const float gap = l - reach;
                        if (gap > margin + maxf(0, dot(dir, v)) || gap >= first) continue;
                        first = gap;
                        hit = {{i[0], i[1], i[1]}, {1 - u, u, 0}, g.proxy, tmul(body.R, p - center), reach, 0, maxf(0, -gap), g.mu};
                        continue;
                    }
                    Vec3 nn = cross(b - a, d - a);
                    const float len2 = lengthSq(nn);
                    if (!(len2 > 1e-20f)) continue;
                    const float inv = 1.0f / std::sqrt(len2);
                    nn = nn * inv;
                    const float side = dot(nn, center - a) >= 0 ? 1.0f : -1.0f;  // the body is where its middle is
                    const float gap = side * dot(nn, p - a) - reach;
                    const Vec3 v = move - (speed(o, i[0]) + speed(o, i[1]) + speed(o, i[2])) * (dt / 3);
                    const float close = -side * dot(nn, v);
                    if (gap > margin + maxf(0, close) || gap < -2 * reach - o.cell) continue;
                    // where the point goes through the surface
                    const float when = gap > 0 && close > 1e-9f ? minf(gap / close, 1) : 0.0f;
                    const Vec3 q = p + v * when;
                    const float w0 = dot(cross(d - b, q - b), nn) * inv, w1 = dot(cross(a - d, q - d), nn) * inv, w2 = 1 - w0 - w1;
                    if (w0 < -0.02f || w1 < -0.02f || w2 < -0.02f) continue;
                    if (when + maxf(0, -gap) * 1e-3f >= first) continue;
                    first = when + maxf(0, -gap) * 1e-3f;
                    hit = {{i[0], i[1], i[2]}, {w0, w1, w2}, g.proxy, tmul(body.R, p - center), reach, side, maxf(0, -gap), g.mu};
                }
            }
            if (first < 1e29f) o.points3.push_back(hit);
        }
    }
}

}  // namespace

// ---------------------------------------------------------------- finding

void findContacts(Object& o, const Step& s, const Runner& run) {
    o.runs.clear();
    o.keys.clear();
    o.points3.clear();
    o.contactCount = 0;
    if (o.near.empty()) { o.blocks.clear(); return; }
    const float dt = o.dt, margin = 0.25f * o.def.thickness + length(s.gravity) * dt * dt + 0.002f;
    const int n = o.surface, chunks = (n + kChunk - 1) / kChunk;
    for (auto& f : o.found) if (int(f.size()) < chunks) f.resize(size_t(chunks));
    if (int(o.triScratch.size()) < chunks) o.triScratch.resize(size_t(chunks));
    run.chunks(n, kChunk, [&](int c, int b, int e, int) {
        alignas(Cand) unsigned char room[sizeof(Cand) * kChunk * kPlanes];  // not cleared, it is 80 kB
        Finder f{o, s, dt, o.def.thickness, margin, reinterpret_cast<Cand(*)[kPlanes]>(room), b};
        for (int i = 0; i < e - b; ++i) for (int l = 0; l < kPlanes; ++l) f.best[i][l].near = -1;
        for (auto& f : o.found) f[size_t(c)].clear();
        F4 lx = splat(1e30f), ly = lx, lz = lx, hx = splat(-1e30f), hy = hx, hz = hx;
        const F4 T = splat(dt);
        for (int i = b; i < e; i += 4) {
            const size_t k = size_t(i);
            const F4 x = load(&o.x[k]), y = load(&o.y[k]), z = load(&o.z[k]);
            const F4 x1 = x + load(&o.vx[k]) * T, y1 = y + load(&o.vy[k]) * T, z1 = z + load(&o.vz[k]) * T;
            lx = min(lx, min(x, x1)); ly = min(ly, min(y, y1)); lz = min(lz, min(z, z1));
            hx = max(hx, max(x, x1)); hy = max(hy, max(y, y1)); hz = max(hz, max(z, z1));
        }
        auto lo = [](F4 v) { alignas(16) float t[4]; store(t, v); return minf(minf(t[0], t[1]), minf(t[2], t[3])); };
        auto hi = [](F4 v) { alignas(16) float t[4]; store(t, v); return maxf(maxf(t[0], t[1]), maxf(t[2], t[3])); };
        const Aabb box = grown({{lo(lx), lo(ly), lo(lz)}, {hi(hx), hi(hy), hi(hz)}}, o.def.thickness + margin);
        for (size_t k = 0; k < o.near.size(); ++k) if (overlap(box, o.near[k].box)) f.look(int(k), o.near[k], b, e, o.triScratch[size_t(c)]);
        for (int i = b; i < e; ++i) {
            if (o.held[size_t(i)]) continue;
            for (int l = 0; l < kPlanes; ++l) {
                const Cand& q = f.best[i - b][l];
                if (q.near < 0) break;
                const NearShape& g = o.near[size_t(q.near)];
                const Proxy& body = (*s.proxies)[size_t(g.proxy)];
                const float slack = maxf(0, q.plane - dot(q.n, at(o, i)));
                if (g.round) o.found[l][size_t(c)].push_back({i, q.near, q.n, s.world->shapes[size_t(g.shape)].c.radius + o.def.thickness, slack, g.mu});
                else o.found[l][size_t(c)].push_back({i, q.near, tmul(body.R, q.n), q.plane - dot(q.n, between(o.origin, body.x)), slack, g.mu});
            }
        }
    });
    // Blocks of one body each: moving bodies first, so that the ground has the last word.
    o.keys.clear();
    o.keyOf.resize(o.near.size());
    for (int pass = 0; pass < 2; ++pass)
        for (size_t i = 0; i < o.near.size(); ++i) {
            const NearShape& g = o.near[i];
            if ((*s.proxies)[size_t(g.proxy)].dynamic != (pass == 0)) continue;
            const int32_t round = g.round ? int32_t(i) : -1;
            const auto it = round >= 0 ? o.keys.end() : std::find_if(o.keys.begin(), o.keys.end(), [&](const ContactRun& r) { return r.proxy == g.proxy && r.round < 0; });
            o.keyOf[i] = int32_t(it - o.keys.begin());
            if (it == o.keys.end()) for (int l = 0; l < kPlanes; ++l) o.keys.push_back({g.proxy, round, 0, 0});  // first: contacts for now
        }
    auto keyOf = [&](const Touch& c, int l) -> ContactRun& { return o.keys[size_t(o.keyOf[size_t(c.near)] + (kPlanes - 1 - l))]; };
    for (int l = 0; l < kPlanes; ++l) for (int c = 0; c < chunks; ++c) for (const Touch& k : o.found[l][size_t(c)]) { ++keyOf(k, l).first; ++o.contactCount; }
    int blocks = 0;
    for (ContactRun& k : o.keys) {
        const int count = k.first;
        k.first = blocks * 4;
        if (count > 0) o.runs.push_back({k.proxy, k.round, blocks, (count + 3) / 4});
        blocks += (count + 3) / 4;
    }
    o.blocks.resize(size_t(blocks));
    const int none = int(o.x.size()) - 1;
    for (const ContactRun& r : o.runs) {
        ContactBlock& b = o.blocks[size_t(r.first + r.count - 1)];
        for (int l = 0; l < 4; ++l) { b.p[l] = none; b.nx[l] = b.ny[l] = b.nz[l] = b.slack[l] = b.mu[l] = 0; b.offset[l] = -1e30f; }
    }
    for (int l = 0; l < kPlanes; ++l) for (int c = 0; c < chunks; ++c) for (const Touch& k : o.found[l][size_t(c)]) {
        const int at = keyOf(k, l).first++;
        ContactBlock& b = o.blocks[size_t(at >> 2)];
        const int j = at & 3;
        b.p[j] = k.particle; b.nx[j] = k.n.x; b.ny[j] = k.n.y; b.nz[j] = k.n.z; b.offset[j] = k.offset; b.slack[j] = k.slack; b.mu[j] = k.mu;
    }
    findPoints(o, s, dt, margin);
    o.contactCount += int(o.points3.size());
}

// ---------------------------------------------------------------- solving

void solveContacts(Object& o, const Step& s, float h, int sub, const Runner& run) {
    const float raise = s.params->pushout * h * float(sub + 1);
    const int none = int(o.x.size()) - 1;
    const F4 zero4 = zero(), one = splat(1), tiny = splat(1e-20f), H = splat(h), ih = splat(1.0f / h), up = splat(raise);
    const F4 lift = splat(s.params->pushout * h), most = splat(s.params->pushout * o.dt);  // m, in a sub-step and a step
    for (auto& p : o.pressed) p.clear();
    const bool carries = !o.chains.empty() && o.kind != SoftKind::Strands;  // only lines need to know their load; the rest would stick
    // What lies on the ground by its own weight is no load; what is pressed hard is, and so is a taut
    // line: it would cut into the body as if that gave way, and be pushed out again.
    const float heavy = 10 * length(s.gravity) * h * h;
    bool anyTaut = false;
    for (const ChainSet& t : o.chains) anyTaut = anyTaut || t.anyTaut;
    const auto taut = [&](int i, float least) {
        float k = 0;
        if (anyTaut) for (const ChainSet& t : o.chains) if (t.anyTaut) k += t.across[size_t(i)];
        return k * o.w[size_t(i)] > least;
    };
    for (size_t r = 0; r < o.runs.size(); ++r) {
        const ContactRun& c = o.runs[r];
        Proxy& b = (*s.proxies)[size_t(c.proxy)];
        const Vec3 X = between(o.origin, b.x);
        const V3x4 X4 = splat3(X.x, X.y, X.z), V = splat3(b.v.x, b.v.y, b.v.z), W = splat3(b.w.x, b.w.y, b.w.z);
        const V3x4 cx = splat3(b.R.cx.x, b.R.cx.y, b.R.cx.z), cy = splat3(b.R.cy.x, b.R.cy.y, b.R.cy.z), cz = splat3(b.R.cz.x, b.R.cz.y, b.R.cz.z);
        const bool round = c.round >= 0;
        Vec3 C = X, A;
        if (round) { C = X + mul(b.R, o.near[size_t(c.round)].local); A = mul(b.R, o.near[size_t(c.round)].axis); }
        const V3x4 C4 = splat3(C.x, C.y, C.z), A4 = splat3(A.x, A.y, A.z);
        const F4 ia = splat(lengthSq(A) > 0 ? 1.0f / lengthSq(A) : 0.0f);
        const int chunks = (c.count + 63) / 64;
        if (int(o.pushes.size()) < chunks) o.pushes.resize(size_t(chunks));
        if (int(o.pressed.size()) < chunks) o.pressed.resize(size_t(chunks));
        auto depthOf = [&](const ContactBlock& k, bool row, V3x4& x, V3x4& n) {
            x = row ? V3x4{loadu(&o.x[size_t(k.p[0])]), loadu(&o.y[size_t(k.p[0])]), loadu(&o.z[size_t(k.p[0])])} : V3x4{pick(o.x.data(), k.p), pick(o.y.data(), k.p), pick(o.z.data(), k.p)};
            n = {load(k.nx), load(k.ny), load(k.nz)};
            const V3x4 r = x - C4;
            F4 d;
            if (round) {
                const V3x4 v = r - A4 * clamp(dot(r, A4) * ia, zero4 - one, one);
                const F4 l = sqrt(dot(v, v));
                n = select(dot(v, n) > l * splat(0.1f), v * (one / max(l, tiny)), n);  // on the wrong side: the side it came from
                d = dot(v, n);
            } else {
                n = cx * n.x + cy * n.y + cz * n.z;
                d = dot(n, r);
            }
            return load(k.offset) - d - max(zero4, load(k.slack) - up);
        };
        auto inRow = [](const int32_t* i) { return i[1] == i[0] + 1 && i[2] == i[0] + 2 && i[3] == i[0] + 3; };
        float share = 1;
        if (b.dynamic) {  // how many carry the body now: each gets its part of the mass
            run.chunks(c.count, 64, [&](int k, int from, int to, int) {
                int m = 0;
                for (int i = c.first + from; i < c.first + to; ++i) {
                    V3x4 x, n;
                    const ContactBlock& q = o.blocks[size_t(i)];
                    const int hit = bits(depthOf(q, false, x, n) > zero4);
                    m += (hit & 1) + ((hit >> 1) & 1) + ((hit >> 2) & 1) + (hit >> 3);
                }
                o.pushes[size_t(k)].count = m;
            });
            int m = 0;
            for (int k = 0; k < chunks; ++k) m += o.pushes[size_t(k)].count;
            share = float(std::max({1, m, b.loads}));
        }
        const V3x4 im = splat3(b.open.x, b.open.y, b.open.z) * splat(b.invMass * share);
        const F4 Ixx = splat(b.invIw.xx * share), Iyy = splat(b.invIw.yy * share), Izz = splat(b.invIw.zz * share);
        const F4 Ixy = splat(b.invIw.xy * share), Ixz = splat(b.invIw.xz * share), Iyz = splat(b.invIw.yz * share);
        run.chunks(c.count, 64, [&](int k, int from, int to, int) {
            V3x4 J = splat3(0, 0, 0), L = J;
            for (int i = c.first + from; i < c.first + to; ++i) {
                const ContactBlock& q = o.blocks[size_t(i)];
                const bool row = inRow(q.p);
                V3x4 x, n;
                const F4 depth = depthOf(q, row, x, n);
                const M4 hit = depth > zero4;
                F4 press = zero4;
                int bitsHit = bits(hit);
                press = pick(o.press.data(), q.p);
                bitsHit |= bits(press > zero4);
                if (!bitsHit) continue;
                const F4 w = pick(o.w.data(), q.p);
                const V3x4 lever = x - X4;
                F4 part = one;                       // of the correction that moves the particle
                if (b.dynamic) {
                    const V3x4 a = cross(lever, n);
                    const V3x4 Ia{Ixx * a.x + Ixy * a.y + Ixz * a.z, Ixy * a.x + Iyy * a.y + Iyz * a.z, Ixz * a.x + Iyz * a.y + Izz * a.z};
                    part = w / max(w + im.x * n.x * n.x + im.y * n.y * n.y + im.z * n.z * n.z + dot(a, Ia), tiny);
                }
                const F4 d = maskz(hit, depth);
                // Lifting it out of an overlap that was there before the step is no pressure: friction from that, some 25
                // times the weight, glued a rope to the ground it had been put into, point by point, until it flew apart.
                const M4 deep = load(q.slack) > most;
                const F4 real = select(deep, max(d - lift, zero4), d);
                V3x4 move = n * (d * part);
                // friction: undo the sliding of this sub-step as far as the pressure allows
                const V3x4 old = row ? V3x4{loadu(&o.px[size_t(q.p[0])]), loadu(&o.py[size_t(q.p[0])]), loadu(&o.pz[size_t(q.p[0])])} : V3x4{pick(o.px.data(), q.p), pick(o.py.data(), q.p), pick(o.pz.data(), q.p)};
                const V3x4 slip = x - old - (V + cross(W, lever)) * H;
                const V3x4 t = slip - n * dot(slip, n);
                const F4 len = sqrt(dot(t, t)), limit = load(q.mu) * (real + press);
                move = move - t * (part * min(one, limit / max(len, tiny)));
                x = x + move;
                if (row) { storeu(&o.x[size_t(q.p[0])], x.x); storeu(&o.y[size_t(q.p[0])], x.y); storeu(&o.z[size_t(q.p[0])], x.z); }
                else {
                    alignas(16) float g[3][4];
                    store(g[0], x.x); store(g[1], x.y); store(g[2], x.z);
                    for (int l = 0; l < 4; ++l) if (q.p[l] != none) { o.x[size_t(q.p[l])] = g[0][l]; o.y[size_t(q.p[l])] = g[1][l]; o.z[size_t(q.p[l])] = g[2][l]; }
                }
                if (b.dynamic || b.asleep) {
                    const V3x4 give = move * (maskz(w > zero4, ih / max(w, tiny)));  // minus the impulse on the body
                    J = J - give;
                    L = L - cross(lever, give);
                }
                int load = !carries ? 0 : (b.dynamic ? bits(hit) : bits(d > splat(heavy)));
                if (carries && !b.dynamic && anyTaut) {
                    F4 pull = zero4;
                    for (const ChainSet& t : o.chains) if (t.anyTaut) pull += pick(t.across.data(), q.p);
                    load |= bits(hit & (pull * w > splat(1)));
                }
                load &= ~bits(deep);
                if (load) for (int l = 0; l < 4; ++l) if (((load >> l) & 1) && q.p[l] != none && o.into[size_t(q.p[l])] >= 0) o.pressed[size_t(k)].push_back({q.p[l], c.proxy, {lane(n.x, l), lane(n.y, l), lane(n.z, l)}, 0, q.mu[l], -1, c.round, round ? o.near[size_t(c.round)].shape : -1, {q.nx[l], q.ny[l], q.nz[l]}, q.offset[l]});
            }
            auto sum = [](V3x4 v) { alignas(16) float t[3][4]; store(t[0], v.x); store(t[1], v.y); store(t[2], v.z); return Vec3{t[0][0] + t[0][1] + t[0][2] + t[0][3], t[1][0] + t[1][1] + t[1][2] + t[1][3], t[2][0] + t[2][1] + t[2][2] + t[2][3]}; };
            o.pushes[size_t(k)] = {sum(J), sum(L), 0};
        });
        if (b.dynamic || b.asleep) {
            Vec3 J, L;
            for (int k = 0; k < chunks; ++k) { J += o.pushes[size_t(k)].J; L += o.pushes[size_t(k)].L; }
            push(b, J, L, h);
        }
    }
    // points of bodies against triangles, one after another
    for (PointContact& c : o.points3) {
        bool own = false;  // next to where it is pinned to that very body
        for (int j : c.p) own = own || (o.held[size_t(j)] > 0 && o.pins[size_t(o.held[size_t(j)] - 1)].proxy == c.proxy);
        if (own) continue;
        Proxy& b = (*s.proxies)[size_t(c.proxy)];
        const Vec3 lever = mul(b.R, c.local), y = between(o.origin, b.x) + lever;
        Vec3 n;
        if (c.side != 0 && !lean(o, y, c.p, c.side, c.reach, raise, c.slack, c.w, n)) continue;
        const Vec3 p[3] = {at(o, c.p[0]), at(o, c.p[1]), at(o, c.p[2])};
        const Vec3 q = p[0] * c.w[0] + p[1] * c.w[1] + p[2] * c.w[2];
        if (c.side == 0) {
            const float len = length(y - q);
            if (!(len > 1e-12f)) continue;
            n = (y - q) * (1.0f / len);
        }
        const float depth = c.reach - dot(n, y - q) - maxf(0, c.slack - raise);
        if (!(depth > 0)) continue;
        float w[3], sum = 0, pushed = 0;
        for (int j = 0; j < 3; ++j) {
            const size_t i = size_t(c.p[j]);
            w[j] = o.held[i] ? 0.0f : o.w[i];
            sum += c.w[j] * c.w[j] * w[j];
            if (o.w[i] > 0) pushed += o.press[i] / o.w[i] * c.w[j];
        }
        const float wb = feel(b, lever, n) * float(std::max(1, b.loads));
        if (!(sum + wb > 0)) continue;
        const float lam = depth / (sum + wb);
        Vec3 P = n * lam;                                  // on the body; minus that on the cloth
        Vec3 slip = (b.v + cross(b.w, lever)) * h;
        for (int j = 0; j < 3; ++j) slip -= (p[j] - before(o, c.p[j])) * c.w[j];
        slip -= n * dot(slip, n);
        const float t = length(slip);
        if (t > 1e-12f) P -= slip * (minf(1.0f, c.mu * (lam + pushed) * (sum + wb) / t) / (sum + wb));
        for (int j = 0; j < 3; ++j) setAt(o, c.p[j], p[j] - P * (c.w[j] * w[j]));
        push(b, P * (1.0f / h), cross(lever, P) * (1.0f / h), h);
        if (!b.dynamic || !carries) continue;
        if (o.pressed.empty()) o.pressed.resize(1);
        for (int j = 0; j < 3; ++j) if (!o.held[size_t(c.p[j])] && c.w[j] > 0.02f && (j == 0 || c.p[j] != c.p[j - 1])) o.pressed[0].push_back({c.p[j], c.proxy, -n, 0, c.mu, -1, -1, -1, {}, -1});
    }
    // Who carries what in the next sub-step: those that touch, and those that still press.
    o.keep.clear();
    for (const Loaded& l : o.loaded) {
        const size_t i = size_t(l.particle);
        const bool stays = o.into[i] > 0 && ((*s.proxies)[size_t(l.proxy)].dynamic || o.into[i] * o.w[i] * h > 0.5f * heavy || taut(l.particle, 0.4f));
        if (stays) o.keep.push_back(l);
    }
    o.before.swap(o.loaded);
    for (const Loaded& l : o.before) o.press[size_t(l.particle)] = 0;
    o.loaded.clear();
    const auto add = [&](const Loaded& l) {
        const size_t i = size_t(l.particle);
        if (o.press[i] != 0) return;
        o.press[i] = 1;
        o.loaded.push_back(l);
        o.loaded.back().body = s.world->bodyId((*s.proxies)[size_t(l.proxy)].body);
        o.loaded.back().part = o.into[i];
        (*s.proxies)[size_t(l.proxy)].carry(o.into[i]);
    };
    for (const auto& p : o.pressed) for (const Loaded& l : p) add(l);
    for (const Loaded& l : o.keep) { add(l); }
    for (const Loaded& l : o.before) {
        const size_t i = size_t(l.particle);
        if (o.press[i] == 0) o.grip[i] = -1;
        o.into[i] = 0;
    }
    for (const Loaded& l : o.loaded) o.press[size_t(l.particle)] = 0;
}

// ---------------------------------------------------------------- itself

// Particles closer than selfDistance push each other apart; neighbours in the cloth do not count.
// They are sorted into a grid over the box of the object, cell after cell along x, so that the cells
// around one are 9 runs of memory; half of them give every pair once.
void findSelf(Object& o, const Runner& run) {
    o.selfPairs.clear();
    if (!o.selfCollision || o.kind != SoftKind::Cloth) return;
    const float d = o.selfDistance > 0 ? minf(o.selfDistance, o.cell) : o.cell, apart = 2.1f * o.cell;
    const auto lowest = [](F4 v) { return minf(minf(lane(v, 0), lane(v, 1)), minf(lane(v, 2), lane(v, 3))); };
    const auto highest = [](F4 v) { return maxf(maxf(lane(v, 0), lane(v, 1)), maxf(lane(v, 2), lane(v, 3))); };
    // how far two of them can approach during the step; the arrays are padded with zeros
    const size_t n = size_t(o.n), whole = n & ~size_t(3);
    Vec3 mean, lo = at(o, 0), hi = lo;
    for (size_t i = 0; i < n; ++i) mean += speed(o, int(i));
    mean = mean * (1.0f / float(n));
    float fast = 0;
    const V3x4 M = splat3(mean.x, mean.y, mean.z);
    F4 top = zero(), lx = splat(lo.x), ly = splat(lo.y), lz = splat(lo.z), hx = lx, hy = ly, hz = lz;
    for (size_t i = 0; i < whole; i += 4) {
        const V3x4 v = V3x4{load(&o.vx[i]), load(&o.vy[i]), load(&o.vz[i])} - M, x{load(&o.x[i]), load(&o.y[i]), load(&o.z[i])};
        top = max(top, dot(v, v));
        lx = min(lx, x.x); ly = min(ly, x.y); lz = min(lz, x.z);
        hx = max(hx, x.x); hy = max(hy, x.y); hz = max(hz, x.z);
    }
    lo = {lowest(lx), lowest(ly), lowest(lz)}; hi = {highest(hx), highest(hy), highest(hz)};
    fast = highest(top);
    for (size_t i = whole; i < n; ++i) { fast = maxf(fast, lengthSq(speed(o, int(i)) - mean)); const Vec3 x = at(o, int(i)); lo = {minf(lo.x, x.x), minf(lo.y, x.y), minf(lo.z, x.z)}; hi = {maxf(hi.x, x.x), maxf(hi.y, x.y), maxf(hi.z, x.z)}; }
    if (!finite(lo) || !finite(hi) || !finite(hi - lo) || !finite(Vec3{fast, 0, 0})) return;
    const float reach = d + minf(2 * std::sqrt(fast) * o.dt, d);
    float size = reach * 1.0001f;
    int cx, cy, cz;
    for (;; size *= 1.3f) {  // not more cells than a few per particle
        const Vec3 many = (hi - lo) * (1.0f / size);
        if (many.x < 2e6f && many.y < 2e6f && many.z < 2e6f) {
            cx = int(many.x) + 1; cy = int(many.y) + 1; cz = int(many.z) + 1;
            if (double(cx) * cy * cz <= 4.0 * double(n) + 64) break;
        }
    }
    const float k = 1.0f / size;
    const int cells = cx * cy * cz, stride = (o.n + 7) & ~3;
    o.cellStart.assign(size_t(cells) + 2, 0);
    o.cellKey.resize(n);
    o.cellItem.resize(n);
    o.sorted.resize(size_t(stride) * 6);
    for (size_t i = 0; i < n; ++i) {
        const Vec3 p = (at(o, int(i)) - lo) * k;
        const int c = cellAt(p.x, cx) + cx * (cellAt(p.y, cy) + cy * cellAt(p.z, cz));
        o.cellKey[i] = uint32_t(c);
        ++o.cellStart[size_t(c) + 2];
    }
    for (size_t c = 0; c < size_t(cells); ++c) o.cellStart[c + 2] += o.cellStart[c + 1];
    float *X = o.sorted.data(), *Y = X + stride, *Z = Y + stride, *RX = Z + stride, *RY = RX + stride, *RZ = RY + stride;
    for (size_t i = 0; i < n; ++i) {
        const size_t to = size_t(o.cellStart[size_t(o.cellKey[i]) + 1]++);
        const Vec3 r = o.restAt[i];
        o.cellItem[to] = int32_t(i);
        X[to] = o.x[i]; Y[to] = o.y[i]; Z[to] = o.z[i]; RX[to] = r.x; RY[to] = r.y; RZ[to] = r.z;
    }
    // now cellStart[c] is the first one of cell c
    const int32_t* start = o.cellStart.data();
    const int grain = (cz + 7) / 8, chunks = (cz + grain - 1) / grain;
    if (int(o.selfFound.size()) < chunks) o.selfFound.resize(size_t(chunks));
    run.chunks(cz, grain, [&](int chunk, int zb, int ze, int) {
        std::vector<Pair>& out = o.selfFound[size_t(chunk)];
        out.clear();
        const F4 near2 = splat(reach * reach), apart2 = splat(apart * apart);
        for (int z = zb; z < ze; ++z) for (int y = 0; y < cy; ++y) {
            const int row = cx * (y + cy * z);
            if (start[row] == start[row + cx]) continue;
            // the rows after this one in the order of the grid: at the left, middle and right in the next layer
            int rows[4], m = 0;
            if (y + 1 < cy) rows[m++] = row + cx;
            if (z + 1 < cz) for (int b = -1; b <= 1; ++b) if (y + b >= 0 && y + b < cy) rows[m++] = row + cx * (cy + b);
            for (int x = 0; x < cx; ++x) {
                const int first = start[row + x], last = start[row + x + 1];
                if (first == last) continue;
                const int left = std::max(x - 1, 0), right = std::min(x + 2, cx);
                int from[5], to[5];
                to[0] = start[row + right];
                for (int r = 0; r < m; ++r) { from[r + 1] = start[rows[r] + left]; to[r + 1] = start[rows[r] + right]; }
                for (int a = first; a < last; ++a) {
                    from[0] = a + 1;
                    const V3x4 p = splat3(X[a], Y[a], Z[a]), q = splat3(RX[a], RY[a], RZ[a]);
                    for (int r = 0; r <= m; ++r) for (int b = from[r]; b < to[r]; b += 4) {
                        const V3x4 e = V3x4{loadu(X + b), loadu(Y + b), loadu(Z + b)} - p, f = V3x4{loadu(RX + b), loadu(RY + b), loadu(RZ + b)} - q;
                        int hit = bits((dot(e, e) <= near2) & (dot(f, f) >= apart2));
                        if (!hit) continue;
                        if (b + 4 > to[r]) hit &= (1 << (to[r] - b)) - 1;
                        const int i = o.cellItem[size_t(a)];
                        for (int l = 0; l < 4; ++l) if ((hit >> l) & 1) { const int j = o.cellItem[size_t(b + l)]; out.push_back(i < j ? Pair{i, j} : Pair{j, i}); }
                    }
                }
            }
        }
    });
    for (int c = 0; c < chunks; ++c) o.selfPairs.insert(o.selfPairs.end(), o.selfFound[size_t(c)].begin(), o.selfFound[size_t(c)].end());
}

void solveSelf(Object& o, float) {
    const float d = o.selfDistance > 0 ? minf(o.selfDistance, o.cell) : o.cell, mu = o.def.friction;
    for (const Pair& p : o.selfPairs) {
        const Vec3 a = at(o, p.a), b = at(o, p.b), ab = b - a;
        const float l2 = lengthSq(ab);
        if (l2 >= d * d || !(l2 > 1e-16f)) continue;
        const float wa = o.held[size_t(p.a)] ? 0.0f : o.w[size_t(p.a)], wb = o.held[size_t(p.b)] ? 0.0f : o.w[size_t(p.b)];
        if (!(wa + wb > 0)) continue;
        const float l = std::sqrt(l2), depth = d - l;
        const Vec3 n = ab * (1.0f / l);
        Vec3 m = n * depth;
        Vec3 slip = (b - before(o, p.b)) - (a - before(o, p.a));
        slip -= n * dot(slip, n);
        const float t = length(slip);
        if (t > 1e-12f) m -= slip * minf(1.0f, mu * depth / t);
        m = m * (1.0f / (wa + wb));
        setAt(o, p.a, a - m * wa);
        setAt(o, p.b, b + m * wb);
    }
}

}  // namespace d3::phys::dim3::soft
