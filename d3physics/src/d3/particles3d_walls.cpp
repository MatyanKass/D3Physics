// Particles against the shapes of a World: every wall near a particle becomes a plane, taken where the
// particle will be and swept from where it was, so that nothing passes through, however thin or fast.
#include "particles3d_impl.h"

#include <algorithm>
#include <cmath>

namespace d3::phys::dim3 {
namespace {

// on: a point of the wall; share: how much of the kernel around the particle lies in the shape; press: minus the
// slope of that. All in the frame of the shape.
struct Plane { Vec3 n; float gap = 0; Vec3 on; float share = 0; Vec3 press; };

void halfSpaceShare(Plane& p, float h, float aside = 1) {
    const float q = maxf(0, p.gap) / h;
    p.share = wallShare(q) * aside;
    p.press = p.n * (wallSlope(q) / h * aside);
}
// The kernel is nearly a product of three functions of one coordinate each. So the share inside a box is a
// product of slabs: right at faces, edges and corners, for thin plates and small boxes.
void boxShare(Plane& p, Vec3 at, Vec3 half, float h) {
    float f[3], g[3];
    for (int k = 0; k < 3; ++k) {
        const float x = std::fabs(get(at, k)), a = (x - get(half, k)) / h, b = (x + get(half, k)) / h;
        f[k] = maxf(0, halfSpace(a) - halfSpace(b));
        g[k] = (wallSlope(std::fabs(a)) - wallSlope(std::fabs(b))) / h;
        if (get(at, k) < 0) g[k] = -g[k];
    }
    p.share = f[0] * f[1] * f[2];
    p.press = {g[0] * f[1] * f[2], f[0] * g[1] * f[2], f[0] * f[1] * g[2]};
}
void convexShare(const Shape& s, const HullView* hull, Plane& p, Vec3 at, float h) {
    if (s.c.type == ShapeType::Box) { boxShare(p, at, s.c.half, h); return; }
    if (s.c.type == ShapeType::Sphere || s.c.type == ShapeType::Capsule) {
        // the round body ends sideways: a slab as thick as the body, as wide as the body is one third of h deep
        const float r = s.c.radius, wide = 0.886f * std::sqrt(minf(0.67f * h * r, r * r)) / h;
        const float side = 1 - 2 * halfSpace(wide), length = s.c.type == ShapeType::Sphere ? side : maxf(side, 1 - 2 * halfSpace(s.c.half.y / h));
        halfSpaceShare(p, h, side * length);
        return;
    }
    if (s.c.type == ShapeType::Hull) {
        // the nearest face, cut off by the faces that stand across it
        float aside = 1;
        Vec3 used[4];
        int n = 0;
        used[n++] = p.n;
        for (int f = 0; f < hull->faceCount && n < 4; ++f) {
            const float q = (dot(hull->normals[f], at) - hull->offsets[f]) / h;
            if (q < -1) continue;
            bool across = true;
            for (int k = 0; k < n; ++k) across &= dot(used[k], hull->normals[f]) < 0.7f;
            if (!across) continue;
            used[n++] = hull->normals[f];
            aside *= halfSpace(minf(q, 1));
        }
        halfSpaceShare(p, h, aside);
        return;
    }
    halfSpaceShare(p, h);
}

// Signed distance to a convex shape, exact outside; n: the way out. Farther than `reach`: any larger number.
float distanceTo(const Shape& s, const HullView* hull, Vec3 p, float reach, Vec3& n) {
    switch (s.c.type) {
        case ShapeType::Sphere: {
            const float l = length(p);
            n = l > 1e-9f ? p * (1 / l) : Vec3{0, 1, 0};
            return l - s.c.radius;
        }
        case ShapeType::Capsule: {
            const Vec3 e = p - Vec3{0, clampf(p.y, -s.c.half.y, s.c.half.y), 0};
            const float l = length(e);
            n = l > 1e-9f ? e * (1 / l) : Vec3{1, 0, 0};
            return l - s.c.radius;
        }
        case ShapeType::Box: {
            const Vec3 a = vabs(p) - s.c.half, out = vmax(a, {});
            const Vec3 sign{p.x < 0 ? -1.0f : 1.0f, p.y < 0 ? -1.0f : 1.0f, p.z < 0 ? -1.0f : 1.0f};
            const float l = length(out);
            if (l > 0) { n = mul(out, sign) * (1 / l); return l; }
            if (a.x >= a.y && a.x >= a.z) { n = {sign.x, 0, 0}; return a.x; }
            if (a.y >= a.z) { n = {0, sign.y, 0}; return a.y; }
            n = {0, 0, sign.z};
            return a.z;
        }
        case ShapeType::Plane: n = s.planeNormal; return dot(n, p);
        case ShapeType::Hull: {
            float most = -1e30f;
            for (int f = 0; f < hull->faceCount; ++f) {
                const float d = dot(hull->normals[f], p) - hull->offsets[f];
                if (d > most) { most = d; n = hull->normals[f]; }
            }
            if (most <= 0 || most > reach) return most;
            const DistanceOut d = convexDistance({hull->verts, hull->vertCount, 0}, {&p, 1, 0}, Transform{});
            if (d.distance > 1e-6f) n = (p - d.pointA) * (1 / d.distance);
            return d.distance > 1e-6f ? d.distance : most;
        }
        default: return 1e30f;
    }
}

// from: where the particle was, seen from the shape then; to: where it will be, seen from the shape then.
// inset: the wall counts as this much farther away.
bool againstConvex(const Shape& s, const HullView* hull, Vec3 from, Vec3 to, float reach, float inset, Plane& out) {
    Vec3 n;
    const Vec3 way = to - from;
    const float far = length(way);
    float d = distanceTo(s, hull, to, reach + far, n);
    if (d > reach + far) return false;
    Vec3 at = to;
    if (d < far) {  // it may have come through: walk along the way, never farther than the distance allows
        Vec3 n0;
        float free = distanceTo(s, hull, from, 1e30f, n0);
        if (free > 0) {
            float gone = 0;
            const float skin = 1e-3f * reach;
            for (int k = 0; k < 24 && free > skin; ++k) {
                gone += free;
                if (gone >= far) { free = 1e30f; break; }
                at = from + way * (gone / far);
                free = distanceTo(s, hull, at, 1e30f, n0);
            }
            if (free < 1e30f) { d = free + dot(n0, to - at); n = n0; } else at = to;
        }
    }
    if (d > reach) return false;
    out = {n, d + inset, to - n * d, 0, {}};
    convexShare(s, hull, out, to + n * (maxf(0, -d) + inset), reach);
    return true;
}

Vec3 onSegment(Vec3 a, Vec3 b, Vec3 p) {
    const Vec3 e = b - a;
    const float l2 = lengthSq(e);
    return l2 > 0 ? a + e * clampf(dot(p - a, e) / l2, 0, 1) : a;
}
bool inside(const Triangle& t, Vec3 n, Vec3 p) {
    for (int k = 0; k < 3; ++k) if (dot(cross(t.v[(k + 1) % 3] - t.v[k], p - t.v[k]), n) < 0) return false;
    return true;
}
Vec3 onTriangle(const Triangle& t, Vec3 n, Vec3 p) {
    if (inside(t, n, p)) return p - n * dot(n, p - t.v[0]);
    Vec3 best = onSegment(t.v[0], t.v[1], p);
    for (int k = 1; k < 3; ++k) { const Vec3 q = onSegment(t.v[k], t.v[(k + 1) % 3], p); if (lengthSq(p - q) < lengthSq(p - best)) best = q; }
    return best;
}

// oneSided: the back of a triangle is solid (height fields, voxels).
bool againstTriangle(const Triangle& t, bool oneSided, Vec3 from, Vec3 to, float reach, Plane& out) {
    Vec3 n = cross(t.v[1] - t.v[0], t.v[2] - t.v[0]);
    const float area = length(n);
    if (!(area > 0)) return false;
    n = n * (1 / area);
    float before = dot(n, from - t.v[0]), after = dot(n, to - t.v[0]);
    if (!oneSided && before < 0) { n = -n; before = -before; after = -after; }
    const Vec3 up = cross(t.v[1] - t.v[0], t.v[2] - t.v[0]);
    if (after < 0) {
        const bool crossed = before >= 0 && inside(t, up, from + (to - from) * (before / (before - after)));
        if (!crossed && !(oneSided && before < 0 && after > -reach && inside(t, up, to))) return false;
        out = {n, after, to - n * after, 0, {}};
        halfSpaceShare(out, reach);
        return true;
    }
    if (after > reach) return false;
    const Vec3 on = onTriangle(t, up, to);
    const Vec3 e = to - on;
    const float d = length(e);
    if (d > reach) return false;
    out = {d > 1e-6f ? e * (1 / d) : n, d, on, 0, {}};
    halfSpaceShare(out, reach);
    return true;
}

}  // namespace

// Bodies move with their own speed during the matter's sub-steps; gravity comes on top, as in the World.
// Nothing but the particles holds it: what else acts on it is just its weight.
bool ParticleMatter::Data::afloat(const World::Data& wd, int slot) const {
    const int32_t known = heldOf[size_t(slot)];
    return known >= 0 && lengthSq(held[size_t(known)].pull - wd.params->gravity * wd.bodies[size_t(slot)].gravityScale) <= 1;
}
void ParticleMatter::Data::readBodies(World::Data& wd, float dt) {
    fastBodies.clear();
    bodyReach = 0;
    if (partnerOf.size() < wd.bodies.size()) partnerOf.resize(wd.bodies.size(), -1);
    heldOf.assign(wd.bodies.size(), -1);
    for (size_t k = 0; k < held.size(); ++k) {
        Held& q = held[k];
        if (size_t(q.slot) >= wd.bodies.size() || wd.bodyId(q.slot) != q.body) continue;
        heldOf[size_t(q.slot)] = int32_t(k);
        if (sinceStep > 0) continue;
        // What the world did to it since. A body on the floor does not fall: predicted so, it would knead the water under
        // it for ever. A blow is not repeated: at most g more or less than free fall.
        const Body& body = wd.bodies[size_t(q.slot)];
        if (body.awake < 0) continue;  // asleep: still held as it was when it fell asleep
        const Vec3 fall = wd.params->gravity * body.gravityScale + body.force * body.invMass;
        const Vec3 other = (body.v - q.left) * (1 / stepDt) - fall;
        const float size = length(other), most = length(wd.params->gravity);
        q.pull = fall + (size > most ? other * (most / size) : other);
    }
    for (int b : wd.awakeBodies) {
        const Body& body = wd.bodies[size_t(b)];
        const float way = (length(body.v) + length(body.w) * body.outer) * (dt + sinceStep);
        if (way > 0.5f * h) fastBodies.push_back(b);
        else bodyReach = maxf(bodyReach, way);
    }
}

void ParticleMatter::Data::findWalls(World::Data* wd, float dt) {
    for (const Partner& q : partners) partnerOf[size_t(q.slot)] = -1;
    partners.clear();
    const int m = int(cells.size()) - 1;
    const size_t count = size_t((m + 23) / 24);
    if (chunks.size() < count) chunks.resize(count);
    if (!wd) {
        for (size_t c = 0; c < count; ++c) { chunks[c].touches.clear(); chunks[c].sums.clear(); }
        touches.clear();
        std::fill(touchCount.begin(), touchCount.begin() + n, uint8_t(0));
        std::fill(lost.begin(), lost.begin() + n, 0.0f);
        return;
    }
    readBodies(*wd, dt);
    const WorldParams& wp = *wd->params;
    runner().chunks(m, 24, [&](int ci, int b, int e, int) {
        Chunk& ch = chunks[size_t(ci)];
        ch.touches.clear(); ch.sums.clear();
        for (int c = b; c < e; ++c) {
            const int i0 = cells[size_t(c)].start, i1 = cells[size_t(c) + 1].start;
            const bool rests = asleep[size_t(i0)];
            Aabb box{{1e30f, 1e30f, 1e30f}, {-1e30f, -1e30f, -1e30f}};
            for (int i = i0; i < i1; ++i) {
                const size_t p = size_t(i);
                touchFirst[p] = 0; touchCount[p] = 0;
                if (!rests) lost[p] = 0;  // who sleeps goes on pushing the others as before
                const Vec3 a{x[p], y[p], z[p]}, o{ox[p], oy[p], oz[p]};
                box.lo = vmin(box.lo, vmin(a, o)); box.hi = vmax(box.hi, vmax(a, o));
            }
            const Vec3 corner = toVec3(desc.origin), more{h + bodyReach, h + bodyReach, h + bodyReach};
            box.lo = box.lo + corner - more; box.hi = box.hi + corner + more;
            ch.shapes.clear();
            auto take = [&](int si) {
                const Shape& s = wd->shapes[size_t(si)];
                if (!s.sensor && (s.filter.category & params->mask) && si != wd->groundShape) ch.shapes.push_back(si);
            };
            wd->moving.query(box, take);
            if (rests) {  // only a moving body can wake it
                bool stirred = false;
                for (int si : ch.shapes) { const Body& body = wd->bodies[size_t(wd->shapes[size_t(si)].body)]; const float least = body.type == BodyType::Kinematic ? 1e-10f : 0.01f; /* a slow lift does move */ stirred |= body.awake >= 0 && (lengthSq(body.v) > least || lengthSq(body.w) * body.outer * body.outer > least); }
                for (int fb : fastBodies) for (int si = wd->bodies[size_t(fb)].shape; si >= 0; si = wd->shapes[size_t(si)].next) stirred |= overlap(box, wd->shapes[size_t(si)].fat);
                if (stirred) for (int i = i0; i < i1; ++i) still[size_t(i)] = 0;
                continue;
            }
            wd->still.query(box, take);
            for (int si : wd->planes) take(si);
            for (int fb : fastBodies) {
                const Body& body = wd->bodies[size_t(fb)];
                const float way = (length(body.v) + length(body.w) * body.outer) * (dt + sinceStep);
                for (int si = body.shape; si >= 0; si = wd->shapes[size_t(si)].next) {
                    Aabb f = wd->shapes[size_t(si)].fat;
                    f.lo -= Vec3{way, way, way}; f.hi += Vec3{way, way, way};
                    if (overlap(box, f)) take(si);
                }
            }
            std::sort(ch.shapes.begin(), ch.shapes.end());
            ch.shapes.erase(std::unique(ch.shapes.begin(), ch.shapes.end()), ch.shapes.end());
            const bool floor = wp.groundPlane && double(wp.groundHeight) > double(box.lo.y) - 1;
            if (ch.shapes.empty() && !floor) continue;
            const float floorY = float(double(wp.groundHeight) - desc.origin.y);
            ch.placed.clear();
            for (int si : ch.shapes) {  // where they are, for all particles of the cell
                const Shape& s = wd->shapes[size_t(si)];
                const Body& body = wd->bodies[size_t(s.body)];
                const bool moves = body.type != BodyType::Static && body.awake >= 0;
                Placed at;
                at.shape = si; at.outer = body.outer;
                at.dynamic = body.type == BodyType::Dynamic;
                // the body at the end of this sub-step and at its start
                at.v = moves ? body.v : Vec3{}; at.w = moves ? body.w : Vec3{};
                const Vec3 centre0 = between(desc.origin, body.x) + at.v * sinceStep;
                if (at.dynamic && moves) at.v += (heldOf[size_t(s.body)] >= 0 ? held[size_t(heldOf[size_t(s.body)])].pull : wp.gravity * body.gravityScale + body.force * body.invMass) * (sinceStep + dt);
                // Asleep and afloat it would fall, too, if the push did not hold it: the solver counts that push. It has not
                // moved in the sub-steps before.
                const bool floats = at.dynamic && !moves && afloat(*wd, s.body);
                if (floats) { const Held& q = held[size_t(heldOf[size_t(s.body)])]; at.v = q.drift + q.pull * dt; }
                at.centre = between(desc.origin, body.x) + at.v * (floats ? dt : sinceStep + dt);
                at.way = length(at.centre - centre0);
                const Quat q0 = moves ? turned(body.q, at.w * sinceStep) : body.q, q1 = moves ? turned(body.q, at.w * (sinceStep + dt)) : body.q;
                at.turn0 = s.centred ? q0 : q0 * s.local.q; at.turn = s.centred ? q1 : q1 * s.local.q;
                at.origin0 = s.centred ? centre0 : centre0 + rotate(q0, s.local.p); at.origin = s.centred ? at.centre : at.centre + rotate(q1, s.local.p);
                at.belt = rotate(body.q * conj(body.axes), s.surfaceVelocity);
                ch.placed.push_back(at);
            }
            // found per particle: at most kMaxPlanes, the nearest ones
            for (int i = i0; i < i1; ++i) {
                const size_t p = size_t(i);
                const Vec3 goal{x[p], y[p], z[p]}, from{ox[p], oy[p], oz[p]};
                Vec3 to = goal;
                const float hold = matters[mat[p]].wallFriction;
                Touch found[kMaxPlanes];
                int k = 0;
                auto keep = [&](const Touch& t) {
                    for (int q = 0; q < k; ++q)
                        if (found[q].body == t.body && dot(found[q].n, t.n) > 0.95f) { if (t.gap < found[q].gap) found[q] = t; return; }
                    if (k < kMaxPlanes) { found[k++] = t; return; }
                    int worst = 0;
                    for (int q = 1; q < k; ++q) if (found[q].gap > found[worst].gap) worst = q;
                    if (t.gap < found[worst].gap) found[worst] = t;
                };
                auto look = [&] {
                k = 0;
                if (floor && to.y - floorY < h) {
                    Touch t;
                    t.n = {0, 1, 0}; t.gap = to.y - floorY; t.mu = minf(hold, wp.groundFriction); t.rough = minf(1, wp.groundFriction);
                    t.share = wallAmount * wallShare(maxf(0, t.gap) / h); t.press = t.n * (wallAmount * wallSlope(maxf(0, t.gap) / h) / h);
                    keep(t);
                }
                for (const Placed& at : ch.placed) {
                    const Shape& s = wd->shapes[size_t(at.shape)];
                    const float around = at.outer + h + length(to - from) + at.way;
                    if (s.c.type != ShapeType::Plane && lengthSq(to - at.centre) > around * around) continue;
                    const Vec3 lf = invRotate(at.turn0, from - at.origin0), lt = invRotate(at.turn, to - at.origin);
                    auto put = [&](const Plane& pl) {
                        Touch t;
                        t.n = rotate(at.turn, pl.n); t.gap = pl.gap;
                        t.share = wallAmount * pl.share; t.press = rotate(at.turn, pl.press * wallAmount);
                        t.arm = at.origin + rotate(at.turn, pl.on) - at.centre;
                        t.mu = minf(hold, s.friction); t.rough = minf(1, s.friction);
                        t.slide = (at.v + cross(at.w, t.arm) + at.belt) * dt;
                        t.body = at.dynamic && params->pushBodies ? s.body : -1;
                        keep(t);
                    };
                    Plane one;
                    if (!s.concave()) {
                        HullView view;
                        if (s.c.type == ShapeType::Hull) view = viewOf(*s.hull);
                        if (againstConvex(s, &view, lf, lt, h, at.dynamic ? standOff * desc.spacing : 0, one)) put(one);
                        continue;
                    }
                    const Vec3 r{h, h, h};
                    const Aabb near{vmin(lf, lt) - r, vmax(lf, lt) + r};
                    if (s.c.type == ShapeType::HeightField) {
                        const HeightField& f = *s.field;
                        const float ex = 0.5f * float(f.nx - 1) * f.cell, ez = 0.5f * float(f.nz - 1) * f.cell;
                        if (std::fabs(lf.x) < ex && std::fabs(lf.z) < ez && f.materials.empty()) {
                            const float deep = f.heightAt(lf.x, lf.z) - lf.y;
                            if (deep > 0.01f * h) { one = {{0, 1, 0}, lt.y - f.heightAt(lt.x, lt.z), {lt.x, f.heightAt(lt.x, lt.z), lt.z}, 0, {}}; halfSpaceShare(one, h); put(one); continue; }
                        }
                    }
                    if (s.c.type == ShapeType::Voxels) {  // by cells, which have no seams as faces do
                        const VoxelGrid& g = *s.voxels;
                        const float inv = 1 / g.cell;
                        auto solid = [&](Vec3 q) { return g.at(detail::cellFloor(q.x * inv), detail::cellFloor(q.y * inv), detail::cellFloor(q.z * inv)) != 0; };
                        if (solid(lf)) {  // buried: the nearest open side
                            const int c3[3] = {detail::cellFloor(lf.x * inv), detail::cellFloor(lf.y * inv), detail::cellFloor(lf.z * inv)};
                            float best = 1e30f;
                            for (int axis = 0; axis < 3; ++axis) for (int side = -1; side <= 1; side += 2) {
                                int at[3] = {c3[0], c3[1], c3[2]};
                                at[axis] += side;
                                if (g.at(at[0], at[1], at[2])) continue;
                                const float face = float(c3[axis] + (side > 0 ? 1 : 0)) * g.cell, deep = float(side) * (face - get(lf, axis));
                                if (deep >= best) continue;
                                best = deep;
                                Vec3 n;
                                setAt(n, axis, float(side));
                                one = {n, float(side) * (get(lt, axis) - face), lt, 0, {}};
                                setAt(one.on, axis, face);
                            }
                            if (best < 1e30f) { halfSpaceShare(one, h); put(one); continue; }
                        } else {
                            RayCastOut hit;
                            const Vec3 way = lt - lf;
                            if (lengthSq(way) > 0 && rayCast(g, lf, way, 1, hit) && dot(hit.normal, way) < 0) {
                                const Vec3 on = lf + way * hit.fraction;
                                one = {hit.normal, dot(hit.normal, lt - on), lt - hit.normal * dot(hit.normal, lt - on), 0, {}};
                                halfSpaceShare(one, h); put(one); continue;
                            }
                        }
                    }
                    Plane list[24];
                    int got = 0;
                    const bool solidBack = s.c.type != ShapeType::Mesh;
                    auto visit = [&](const Triangle& t) { if (got < 24 && againstTriangle(t, solidBack, lf, lt, h, one)) list[got++] = one; };
                    if (s.c.type == ShapeType::Mesh) forTriangles(*s.mesh, near, visit);
                    else if (s.c.type == ShapeType::HeightField) forTriangles(*s.field, near, visit);
                    else forTriangles(*s.voxels, near, visit);
                    // nearest first; a triangle that only shows an edge of a surface already taken adds nothing
                    for (int taken = 0; got > 0 && taken < kMaxPlanes; ++taken) {
                        int best = 0;
                        for (int q = 1; q < got; ++q) if (list[q].gap < list[best].gap) best = q;
                        const Plane pl = list[best];
                        put(pl);
                        int left = 0;
                        for (int q = 0; q < got; ++q) if (q != best && dot(pl.n, list[q].on - pl.on) > 0.02f * h) list[left++] = list[q];
                        got = left;
                    }
                }
                };
                look();
                // It would end behind a wall: stop it at the first one it meets and look at the others from there. Seen
                // from the wrong side of the floor, the nearest way out of a wall may point down.
                for (int round = 0; round < 3; ++round) {
                    int hit = -1;
                    float soonest = 2;
                    for (int q = 0; q < k; ++q) {
                        if (found[q].gap >= 0) continue;
                        const float start = maxf(0, found[q].gap + dot(found[q].n, from - to)), when = start / (start - found[q].gap);
                        if (when < soonest) { soonest = when; hit = q; }
                    }
                    if (hit < 0) break;
                    to += found[hit].n * (0.25f * desc.spacing - found[hit].gap);
                    look();
                }
                for (int q = 0; q < k; ++q) found[q].gap += dot(found[q].n, goal - to);
                touchFirst[p] = int32_t(ch.touches.size());
                touchCount[p] = uint8_t(k);
                float there = 1;
                for (int q = 0; q < k; ++q) { const float g = maxf(0, found[q].gap) / h, flat = wallAmount * wallShare(g); if (flat > 0) there *= 1 - wallLoss(g) * minf(1, found[q].share / flat); }
                lost[p] = lossGain * 0.5f * (1 / there - 1);
                for (int q = 0; q < k; ++q) {
                    Touch& t = found[q];
                    float open = 1;
                    for (int r = 0; r < k; ++r) if (r != q) open *= 1 - minf(1, found[r].share);
                    t.press = t.press * open;
                    if (t.body >= 0) {
                        for (size_t a = 0; a < ch.sums.size() && t.partner < 0; ++a) if (ch.sums[a].body == t.body) t.partner = int32_t(a);
                        if (t.partner < 0) { t.partner = int32_t(ch.sums.size()); ch.sums.push_back({t.body, {}, {}, 0}); }
                    }
                    ch.touches.push_back(t);
                }
            }
        }
    });
    touches.clear();
    for (size_t c = 0; c < count; ++c) {
        const int32_t before = int32_t(touches.size());
        if (before) for (int i = cells[c * 24].start; i < cells[std::min((c + 1) * 24, size_t(m))].start; ++i) touchFirst[size_t(i)] += before;
        touches.insert(touches.end(), chunks[c].touches.begin(), chunks[c].touches.end());
        for (const Push& s : chunks[c].sums) {
            if (partnerOf[size_t(s.body)] >= 0) continue;
            partnerOf[size_t(s.body)] = int32_t(partners.size());
            const Body& body = wd->bodies[size_t(s.body)];
            Partner q;
            q.slot = s.body; q.lockLinear = body.lockLinear; q.lockAngular = body.lockAngular;
            // Asleep on something: a wall. Asleep and afloat: it still answers, so the push stays at its weight.
            if (body.awake >= 0 || heldOf[size_t(s.body)] < 0 || afloat(*wd, s.body)) { q.invMass = body.invMass; q.invI = turnedDiagonal(body.R, body.invI); }
            for (const Held& old : held) if (old.body == wd->bodyId(s.body)) {  // start from the last push
                q.dv = unlocked(old.push * (q.invMass * dt), q.lockLinear); q.dw = unlocked(mul(q.invI, old.spin * dt), q.lockAngular);
            }
            partners.push_back(q);
        }
    }
    stats.contacts = int(touches.size()); stats.bodies = int(partners.size());
}

// The pushes become impulses. A sleeping body only wakes when they no longer hold it still.
void ParticleMatter::Data::giveBack(World& world, float dt, float share) {
    World::Data& wd = world.data();
    for (Partner& q : partners) {
        q.push += q.lift; q.spin += q.liftSpin;
        const int id = wd.bodyId(q.slot);
        Body* body = &wd.bodies[size_t(q.slot)];
        const Vec3 force = q.push * (1 / dt), torque = q.spin * (1 / dt);
        Held* mine = nullptr;
        for (Held& old : held) if (old.body == id) mine = &old;
        if (!mine) { held.push_back({id, q.slot, {}, {}, force, torque, {}, {}, {}, wd.params->gravity * body->gravityScale, {}, false}); mine = &held.back(); }
        if (!mine->now) { mine->force = mine->torque = {}; mine->now = true; }
        mine->push = (mine->push + force) * 0.5f; mine->spin = (mine->spin + torque) * 0.5f;  // or sub-steps take turns pushing too much and too little
        mine->lift = q.lift * (1 / dt); mine->liftSpin = q.liftSpin * (1 / dt);
        mine->force += force * share; mine->torque += torque * share;
        const Sym3 invI = turnedDiagonal(body->R, body->invI);
        if (body->awake < 0) {
            const Vec3 change = (mine->push * body->invMass + mine->pull) * dt;
            mine->left = body->v;
            mine->drift += unlocked(force * body->invMass + mine->pull, body->lockLinear) * dt;
            if (lengthSq(mine->drift) > 0.06f * 0.06f) mine->drift = mine->drift * (0.06f / length(mine->drift));
            if (lengthSq(change) < 0.03f * 0.03f && lengthSq(mul(invI, mine->spin * dt)) * body->outer * body->outer < 0.03f * 0.03f) continue;
            wd.wakeBody(q.slot);
            body = &wd.bodies[size_t(q.slot)];
        }
        mine->drift = {};
        const Vec3 dv = q.push * body->invMass, dw = mul(invI, q.spin);
        body->v += unlocked(dv, body->lockLinear); body->w += unlocked(dw, body->lockAngular);
        mine->left = body->v;
        if (lengthSq(mine->push * body->invMass + mine->pull) > 1.0f) body->sleepTime = 0;  // it is being carried off or lifted
    }
    if (!seeps.empty()) pressDown(wd);
}

}  // namespace d3::phys::dim3
