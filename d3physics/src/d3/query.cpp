// D3 Physics 3D: rays, sweeps, overlaps, nearest points.
//
// Everything is measured from the body that is asked, in floats; only the start point is a
// double. So a ray 7 km from the origin is as sharp as one at the origin.
#include <algorithm>
#include <cmath>

#include "world_impl.h"

namespace d3::phys::dim3 {

namespace {

struct Pose { DVec3 at; Quat q; };  // of a shape, in the world
Pose poseOf(const Shape& s, const Body& b) {
    if (s.centred) return {b.x, b.q};
    return {moved(b.x, mul(b.R, s.local.p)), b.q * s.local.q};
}

// A ball at the origin of the frame. The start is first moved next to the ball: squaring a
// kilometre in floats would swallow a small one.
bool rayBall(Vec3 o, Vec3 d, float r, float maxFraction, float& t, Vec3& n) {
    const float dd = lengthSq(d);
    if (dd == 0) return false;
    const float mid = -dot(o, d) / dd;
    const Vec3 c = o + d * mid;
    const float h = r * r - lengthSq(c);
    if (h < 0) return false;
    t = mid - std::sqrt(h / dd);
    if (t < 0 || t > maxFraction) return false;
    n = normalize(o + d * t);
    return true;
}
bool rayCapsule(Vec3 o, Vec3 d, float half, float r, float maxFraction, float& t, Vec3& n) {
    // the side: a circle in the xz plane
    const float dd = d.x * d.x + d.z * d.z;
    float best = maxFraction;
    bool hit = false;
    if (dd > 0) {
        const float mid = -(o.x * d.x + o.z * d.z) / dd, cx = o.x + d.x * mid, cz = o.z + d.z * mid, h = r * r - cx * cx - cz * cz;
        if (h < 0) return false;
        const float s = mid - std::sqrt(h / dd), y = o.y + d.y * s;
        if (s >= 0 && s <= best && std::fabs(y) <= half) { t = s; n = normalize(Vec3{o.x + d.x * s, 0, o.z + d.z * s}); return true; }
    } else if (o.x * o.x + o.z * o.z > r * r) return false;
    if (o.x * o.x + o.z * o.z <= r * r && std::fabs(o.y) <= half) return false;  // starts inside
    for (float e : {-half, half}) {
        float s;
        Vec3 m;
        const Vec3 rel = o - Vec3{0, e, 0};
        if (lengthSq(rel) < r * r) return false;
        if (rayBall(rel, d, r, best, s, m)) { best = s; t = s; n = m; hit = true; }
    }
    return hit;
}
bool rayBox(Vec3 o, Vec3 d, Vec3 e, float maxFraction, float& t, Vec3& n, int& face) {
    float t0 = 0, t1 = maxFraction, sign = 0;
    int axis = -1;
    for (int k = 0; k < 3; ++k) {
        const float p = get(o, k), v = get(d, k), h = get(e, k);
        if (v == 0) { if (std::fabs(p) > h) return false; continue; }
        float a = (-h - p) / v, b = (h - p) / v, s = -1;
        if (a > b) { std::swap(a, b); s = 1; }
        if (a > t0) { t0 = a; axis = k; sign = s; }
        t1 = minf(t1, b);
        if (t0 > t1) return false;
    }
    if (axis < 0) return false;  // starts inside
    t = t0;
    n = {};
    setAt(n, axis, sign);
    face = axis * 2 + (sign > 0);
    return true;
}

// The points of a convex, scaled about its middle.
struct Cloud {
    Vec3 store[Hull::kMaxVerts];
    ConvexPoints p;
    Cloud(const Convex& c, float shrink) {
        if (c.type == ShapeType::Hull) {
            if (shrink == 1) { p = {c.hull->verts.data(), int(c.hull->verts.size()), 0}; return; }
            int n = 0;
            for (Vec3 v : c.hull->verts) store[n++] = c.hull->centroid + (v - c.hull->centroid) * shrink;
            p = {store, n, 0};
            return;
        }
        Vec3 few[8];
        p = pointsOf(c, few);
        for (int i = 0; i < p.count; ++i) store[i] = few[i] * shrink;
        p.pts = store;
        p.radius *= shrink;
    }
    float reach(Vec3 n) const {  // the farthest along n
        float m = -1e30f;
        for (int i = 0; i < p.count; ++i) m = maxf(m, dot(p.pts[i], n));
        return m + p.radius;
    }
};

template <class F> void surface(const Shape& s, const Aabb& box, F&& fn) {
    if (s.c.type == ShapeType::Mesh) forTriangles(*s.mesh, box, fn);
    else if (s.c.type == ShapeType::HeightField) forTriangles(*s.field, box, fn);
    else forTriangles(*s.voxels, box, fn);
}

}  // namespace

Aabb boxOf(const Convex& c, const DVec3& at, Quat q) {
    const Aabb l = localBounds(c);
    const Mat3 R = toMat3(q);
    const Vec3 e = (l.hi - l.lo) * 0.5f, h = c.type == ShapeType::Sphere ? e : vabs(R.cx) * e.x + vabs(R.cy) * e.y + vabs(R.cz) * e.z;
    const Vec3 m = toVec3(moved(at, mul(R, center(l))));
    return {m - h, m + h};
}

bool rayShape(const Shape& s, const Body& b, const DVec3& origin, Vec3 d, float maxFraction, RayCastOut& out) {
    const Pose p = poseOf(s, b);
    const Vec3 o = invRotate(p.q, between(p.at, origin)), v = invRotate(p.q, d);
    out.triangle = -1;
    out.material = s.material;
    Vec3 n;
    float t = 0;
    int face = -1;
    switch (s.c.type) {
        case ShapeType::Sphere: if (lengthSq(o) < s.c.radius * s.c.radius || !rayBall(o, v, s.c.radius, maxFraction, t, n)) return false; break;
        case ShapeType::Capsule: if (!rayCapsule(o, v, s.c.half.y, s.c.radius, maxFraction, t, n)) return false; break;
        case ShapeType::Box: if (!rayBox(o, v, s.c.half, maxFraction, t, n, face)) return false; break;
        case ShapeType::Plane: {
            const float h = dot(s.planeNormal, o), speed = dot(s.planeNormal, v);
            if (h < 0 || speed >= 0) return false;
            t = -h / speed;
            if (t > maxFraction) return false;
            n = s.planeNormal;
            break;
        }
        default: {
            RayCastOut r;
            const bool hit = s.c.type == ShapeType::Hull ? rayCast(viewOf(*s.hull), o, v, maxFraction, r)
                             : s.c.type == ShapeType::Mesh ? rayCast(*s.mesh, o, v, maxFraction, r)
                             : s.c.type == ShapeType::HeightField ? rayCast(*s.field, o, v, maxFraction, r)
                                                                  : rayCast(*s.voxels, o, v, maxFraction, r);
            if (!hit) return false;
            t = r.fraction;
            n = r.normal;
            if (s.c.type != ShapeType::Hull) { out.triangle = r.triangle; if (r.material) out.material = r.material; }
            break;
        }
    }
    out.fraction = t;
    out.normal = rotate(p.q, n);
    return true;
}

// The normal points from the obstacle to the mover. Fraction 0: they touch at the start.
bool castShape(const Moving& m, const Shape& s, const Body& b, float maxFraction, RayCastOut& out) {
    const Pose p = poseOf(s, b);
    const Transform rel{invRotate(p.q, between(p.at, m.at)), conj(p.q) * m.q};  // the mover seen from the obstacle
    const Vec3 move = invRotate(p.q, m.move);
    const Cloud cloud(*m.c, m.shrink);
    out.triangle = -1;
    out.material = s.material;
    if (s.c.type == ShapeType::Plane) {
        const Vec3 n = s.planeNormal;
        const float h = dot(n, rel.p) - cloud.reach(invRotate(rel.q, -n)), speed = dot(n, move);
        if (h > 0 && (speed >= 0 || h > -speed * maxFraction)) return false;
        out.fraction = h > 0 ? h / -speed : 0;
        out.normal = rotate(p.q, n);
        return true;
    }
    if (s.c.type <= ShapeType::Hull) {
        const Cloud target(s.c, 1);
        const CastOut c = convexCast(target.p, cloud.p, rel, move, maxFraction);
        if (!c.hit) return false;
        out.fraction = c.fraction;
        out.normal = rotate(p.q, c.normal);
        return true;
    }
    // a surface: only the side it faces counts
    Aabb box = boxOf(*m.c, DVec3{rel.p}, rel.q);
    box = unite(box, {box.lo + move * maxFraction, box.hi + move * maxFraction});
    float best = maxFraction;
    bool hit = false;
    const Vec3 middle = apply(rel, m.c->type == ShapeType::Hull ? m.c->hull->centroid : Vec3{});
    surface(s, grown(box, 1e-3f), [&](const Triangle& t) {
        const Vec3 n = cross(t.v[1] - t.v[0], t.v[2] - t.v[0]);
        if (dot(n, move) >= 0 || dot(n, middle - t.v[0]) < 0) return;
        const CastOut c = convexCast({t.v, 3, 0}, cloud.p, rel, move, best);
        if (!c.hit || (hit && c.fraction >= best)) return;
        best = c.fraction;
        hit = true;
        out.fraction = c.fraction;
        out.normal = rotate(p.q, lengthSq(c.normal) > 0 ? c.normal : normalize(n));
        out.triangle = t.index;
        out.material = t.material ? t.material : s.material;
    });
    return hit;
}

bool touches(const Convex& c, const DVec3& at, Quat q, const Shape& s, const Body& b, float reach) {
    const Pose p = poseOf(s, b);
    const Transform rel{invRotate(p.q, between(p.at, at)), conj(p.q) * q};
    const Cloud cloud(c, 1);
    if (s.c.type == ShapeType::Plane) return dot(s.planeNormal, rel.p) - cloud.reach(invRotate(rel.q, -s.planeNormal)) <= reach;
    if (s.c.type <= ShapeType::Hull) return convexDistance(Cloud(s.c, 1).p, cloud.p, rel).distance <= reach;
    const Aabb box = grown(boxOf(c, DVec3{rel.p}, rel.q), reach);
    if (s.c.type == ShapeType::Voxels) {  // solid all the way through
        const VoxelGrid& g = *s.voxels;
        const float k = 1.0f / g.cell;
        const int x0 = std::max(0, detail::cellFloor(box.lo.x * k)), x1 = std::min(g.nx - 1, detail::cellFloor(box.hi.x * k));
        const int y0 = std::max(0, detail::cellFloor(box.lo.y * k)), y1 = std::min(g.ny - 1, detail::cellFloor(box.hi.y * k));
        const int z0 = std::max(0, detail::cellFloor(box.lo.z * k)), z1 = std::min(g.nz - 1, detail::cellFloor(box.hi.z * k));
        const float h = 0.5f * g.cell;
        const Convex cube{ShapeType::Box, {h, h, h}, 0, nullptr};
        const Cloud block(cube, 1);
        for (int z = z0; z <= z1; ++z) for (int y = y0; y <= y1; ++y) for (int x = x0; x <= x1; ++x) {
            if (!g.at(x, y, z)) continue;
            Transform r = rel;
            r.p -= Vec3{(float(x) + 0.5f) * g.cell, (float(y) + 0.5f) * g.cell, (float(z) + 0.5f) * g.cell};
            if (convexDistance(block.p, cloud.p, r).distance <= reach) return true;
        }
        return false;
    }
    bool hit = false;
    surface(s, box, [&](const Triangle& t) { hit = hit || convexDistance({t.v, 3, 0}, cloud.p, rel).distance <= reach; });
    return hit;
}

// toShape: from the point to the nearest place on the shape. Zero distance: the point is inside.
bool nearestPoint(const Shape& s, const Body& b, const DVec3& point, float maxDistance, float& distance, Vec3& toShape) {
    const Pose p = poseOf(s, b);
    const Vec3 o = invRotate(p.q, between(p.at, point));
    const Vec3 zero[1] = {o};
    if (s.c.type == ShapeType::Plane) {
        const float h = dot(s.planeNormal, o);
        if (h > maxDistance) return false;
        distance = maxf(h, 0);
        toShape = rotate(p.q, s.planeNormal * -distance);
        return true;
    }
    if (s.c.type <= ShapeType::Hull) {
        const DistanceOut d = convexDistance({zero, 1, 0}, Cloud(s.c, 1).p, Transform{});
        if (d.distance > maxDistance) return false;
        distance = d.distance;
        toShape = distance > 0 ? rotate(p.q, d.pointB - o) : Vec3{};
        return true;
    }
    if (s.c.type == ShapeType::Voxels) {
        const float k = 1.0f / s.voxels->cell;
        if (s.voxels->at(detail::cellFloor(o.x * k), detail::cellFloor(o.y * k), detail::cellFloor(o.z * k))) { distance = 0; toShape = {}; return true; }
    }
    float best = maxDistance;
    bool hit = false;
    const Vec3 e{maxDistance, maxDistance, maxDistance};
    surface(s, {o - e, o + e}, [&](const Triangle& t) {
        const DistanceOut d = convexDistance({zero, 1, 0}, {t.v, 3, 0}, Transform{});
        if (d.distance > best || (hit && d.distance == best)) return;
        best = d.distance;
        hit = true;
        toShape = rotate(p.q, d.pointB - o);
    });
    if (hit) distance = best;
    return hit;
}

// ---------------------------------------------------------------- the public questions

namespace {
bool wanted(const World::Data& d, const Shape& s, const QueryFilter& f) {
    if (s.sensor && !f.sensors) return false;
    if (!(s.filter.category & f.mask) || !(f.category & s.filter.mask)) return false;
    return f.ignoreBody == -2 || d.bodyId(s.body) != f.ignoreBody;
}
// Boxes are floats: far from the origin the start of a ray is rounded too.
Vec3 hair(Vec3 o, Vec3 d) {
    const float e = 1e-4f + 2.5e-7f * (std::fabs(o.x) + std::fabs(o.y) + std::fabs(o.z) + std::fabs(d.x) + std::fabs(d.y) + std::fabs(d.z));
    return {e, e, e};
}
// The ground plane of WorldParams, taken from the parameters: questions may come before the first step.
struct Ground {
    Shape s;
    Body b;
    explicit Ground(const WorldParams& p) {
        s.c.type = ShapeType::Plane;
        s.planeNormal = {0, 1, 0};
        s.centred = true;
        b.x = {0, std::fabs(p.groundHeight) <= kLargest ? double(p.groundHeight) : 0.0, 0};  // nonsense is put right by the next step only
    }
};
constexpr int kGround = -2;  // its number among the shapes, below all others
template <class F> void eachPlane(const World::Data& d, F&& visit) {
    if (d.params->groundPlane) visit(kGround);
    for (int32_t i : d.planes) if (i != d.groundShape) visit(i);
}
Convex convexOf(const QueryShape& q) { return {q.type, q.half, q.radius, q.hull.get()}; }
bool usable(const QueryShape& q) {
    auto size = [](float v) { return v >= 0 && v <= kLargest; };
    if (q.type == ShapeType::Hull) return q.hull && !q.hull->verts.empty() && soundOffset(q.hull->bounds.lo) && soundOffset(q.hull->bounds.hi);
    if (q.type == ShapeType::Box) return size(q.half.x) && size(q.half.y) && size(q.half.z);
    return size(q.radius) && (q.type == ShapeType::Sphere || (q.type == ShapeType::Capsule && size(q.half.y)));
}
// A ray longer than this would lose its start in the rounding.
bool usable(const DVec3& from, Vec3 way) { return sound(from) && sound(DVec3(way)); }

RayHit hitOf(const World::Data& d, int shape, const RayCastOut& r, Vec3 point) {
    RayHit h;
    h.hit = true;
    if (shape != kGround) { h.body = d.bodyId(d.shapes[size_t(shape)].body); h.shape = d.shapeId(shape); }
    h.fraction = r.fraction;
    h.normal = r.normal;
    h.triangle = r.triangle;
    h.material = r.material;
    h.point = point;
    return h;
}
}  // namespace

RayHit World::raycast(const DVec3& origin, Vec3 dir, const QueryFilter& filter) const {
    if (!usable(origin, dir)) return {};
    const Data& d = *d_;
    const Ground ground(params);
    int best = -1;
    RayCastOut out;
    float most = 1;
    auto visit = [&](int32_t i) {
        const Shape& s = i == kGround ? ground.s : d.shapes[size_t(i)];
        const Body& b = i == kGround ? ground.b : d.bodies[size_t(s.body)];
        RayCastOut r;
        // of two at the same place the one with the lower number wins, whatever the tree looks like
        if (wanted(d, s, filter) && rayShape(s, b, origin, dir, most, r) && (r.fraction < most || best == -1 || (r.fraction == most && i < best))) {
            most = r.fraction; out = r; best = i;
        }
        return maxf(most, 1e-30f);
    };
    const Vec3 o = toVec3(origin), e = hair(o, dir);
    eachPlane(d, visit);
    d.moving.ray(o, dir, most, e, visit);
    d.still.ray(o, dir, most, e, visit);
    if (best == -1) return {};
    return hitOf(d, best, out, toVec3(moved(origin, dir * out.fraction)));
}

std::vector<RayHit> World::raycastAll(const DVec3& origin, Vec3 dir, const QueryFilter& filter) const {
    if (!usable(origin, dir)) return {};
    const Data& d = *d_;
    const Ground ground(params);
    std::vector<std::pair<int, RayHit>> found;
    auto visit = [&](int32_t i) {
        const Shape& s = i == kGround ? ground.s : d.shapes[size_t(i)];
        RayCastOut r;
        if (wanted(d, s, filter) && rayShape(s, i == kGround ? ground.b : d.bodies[size_t(s.body)], origin, dir, 1, r)) found.push_back({i, hitOf(d, i, r, toVec3(moved(origin, dir * r.fraction)))});
        return 1.0f;
    };
    const Vec3 o = toVec3(origin), e = hair(o, dir);
    eachPlane(d, visit);
    d.moving.ray(o, dir, 1, e, visit);
    d.still.ray(o, dir, 1, e, visit);
    std::sort(found.begin(), found.end(), [](const auto& a, const auto& b) { return a.second.fraction != b.second.fraction ? a.second.fraction < b.second.fraction : a.first < b.first; });
    std::vector<RayHit> out;
    for (const auto& f : found) out.push_back(f.second);
    return out;
}

RayHit World::sweep(const QueryShape& shape, const DVec3& position, Quat rotation, Vec3 move, const QueryFilter& filter) const {
    if (!usable(shape) || !usable(position, move)) return {};
    const Data& d = *d_;
    const Convex c = convexOf(shape);
    const Moving m{&c, position, sane(rotation), move, 1};
    const Aabb box = boxOf(c, position, m.q);
    const Ground ground(params);
    int best = -1;
    RayCastOut out;
    float most = 1;
    auto visit = [&](int32_t i) {
        const Shape& s = i == kGround ? ground.s : d.shapes[size_t(i)];
        RayCastOut r;
        if (wanted(d, s, filter) && castShape(m, s, i == kGround ? ground.b : d.bodies[size_t(s.body)], most, r) && (r.fraction < most || best == -1 || (r.fraction == most && i < best))) {
            most = r.fraction; out = r; best = i;
        }
        return maxf(most, 1e-30f);
    };
    const Vec3 o = center(box), e = (box.hi - box.lo) * 0.5f + hair(o, move);
    eachPlane(d, visit);
    d.moving.ray(o, move, most, e, visit);
    d.still.ray(o, move, most, e, visit);
    if (best == -1) return {};
    // where they touch: the point of the mover that is farthest against the normal
    const Vec3 deepest = rotate(m.q, support(c, invRotate(m.q, -out.normal)));
    return hitOf(d, best, out, toVec3(moved(moved(position, move * out.fraction), deepest)));
}

std::vector<int> World::overlap(const QueryShape& shape, const DVec3& position, Quat rotation, const QueryFilter& filter) const {
    std::vector<int> out;
    if (!usable(shape) || !sound(position)) return out;
    const Data& d = *d_;
    const Convex c = convexOf(shape);
    const Quat q = sane(rotation);
    const Ground ground(params);
    auto visit = [&](int32_t i) {
        const Shape& s = i == kGround ? ground.s : d.shapes[size_t(i)];
        if (wanted(d, s, filter) && touches(c, position, q, s, i == kGround ? ground.b : d.bodies[size_t(s.body)], 0)) out.push_back(d.bodyId(s.body));
    };
    const Aabb box = boxOf(c, position, q);
    eachPlane(d, visit);
    d.moving.query(box, visit);
    d.still.query(box, visit);
    std::sort(out.begin(), out.end());
    out.erase(std::unique(out.begin(), out.end()), out.end());
    return out;
}

std::vector<int> World::overlapBox(const Aabb& box, const QueryFilter& filter) const {
    std::vector<int> out;
    const Data& d = *d_;
    auto visit = [&](int32_t i) {
        const Shape& s = d.shapes[size_t(i)];
        if (wanted(d, s, filter) && dim3::overlap(box, shapeBox(s, d.bodies[size_t(s.body)]))) out.push_back(d.bodyId(s.body));
    };
    d.moving.query(box, visit);
    d.still.query(box, visit);
    std::sort(out.begin(), out.end());
    out.erase(std::unique(out.begin(), out.end()), out.end());
    return out;
}

Closest World::closestPoint(const DVec3& point, float maxDistance, const QueryFilter& filter) const {
    if (!sound(point) || !(maxDistance >= 0)) return {};
    const Data& d = *d_;
    const Ground ground(params);
    Closest best;
    int bestShape = -1;
    float reach = maxDistance;
    auto visit = [&](int32_t i) {
        const Shape& s = i == kGround ? ground.s : d.shapes[size_t(i)];
        float dist;
        Vec3 to;
        if (!wanted(d, s, filter) || !nearestPoint(s, i == kGround ? ground.b : d.bodies[size_t(s.body)], point, reach, dist, to)) return;
        if (bestShape != -1 && (dist > reach || (dist == reach && i > bestShape))) return;
        reach = dist;
        bestShape = i;
        best.found = true;
        best.distance = dist;
        best.point = toVec3(moved(point, to));
        best.normal = dist > 0 ? to * (-1.0f / dist) : Vec3{};
    };
    const Vec3 o = toVec3(point), e = Vec3{maxDistance, maxDistance, maxDistance} + hair(o, {});
    eachPlane(d, visit);
    d.moving.query({o - e, o + e}, visit);
    d.still.query({o - e, o + e}, visit);
    if (bestShape >= 0) { best.body = d.bodyId(d.shapes[size_t(bestShape)].body); best.shape = d.shapeId(bestShape); }
    return best;
}

}  // namespace d3::phys::dim3
