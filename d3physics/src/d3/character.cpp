// D3 Physics 3D: walking characters. The model is described in character.h.
#include "d3/physics/d3/character.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstring>

#include "d3/core/hash.h"
#include "world_impl.h"

namespace d3::phys::dim3 {

namespace {

constexpr float kLean = 0.35f;  // cosine: it does not stand on an edge that touches it further up its side
constexpr float kNear = 1e-3f;  // m: surfaces this much beyond the skin still count as touched

float positive(float v, float fallback) { return std::isfinite(v) && v > 0 ? v : fallback; }
float unit(float v) { return clampf(v, 0.0f, 1.0f); }
float clean(float v, float lo, float hi) { return std::isfinite(v) ? clampf(v, lo, hi) : 0.0f; }
Vec3 flat(Vec3 v, Vec3 up) { return v - up * dot(v, up); }
Vec3 toward(Vec3 v, Vec3 want, float step) {
    const Vec3 d = want - v;
    const float l = length(d);
    return l <= step ? want : v + d * (step / l);
}
Quat fromY(Vec3 up) {
    if (up.y > 0.99999f) return {};
    if (up.y < -0.99999f) return {1, 0, 0, 0};
    return normalize(Quat{up.z, 0, -up.x, 1 + up.y});  // the shortest turn from Y to up
}
double heightOf(const DVec3& p, Vec3 up) { return p.x * double(up.x) + p.y * double(up.y) + p.z * double(up.z); }

// The change of `want` that goes into none of the planes n and is nearest to it. The answer lies
// on no plane, on one, on the line where two meet, or it is zero: try them all.
Vec3 slideAlong(Vec3 want, const Vec3* n, int count) {
    auto fits = [&](Vec3 d) { for (int i = 0; i < count; ++i) if (dot(d, n[i]) < -1e-5f * length(d) - 1e-9f) return false; return true; };
    if (fits(want)) return want;
    Vec3 best;
    float most = lengthSq(want);
    auto offer = [&](Vec3 d) { const float e = lengthSq(d - want); if (e < most && fits(d)) { most = e; best = d; } };
    for (int i = 0; i < count; ++i) if (dot(want, n[i]) < 0) offer(want - n[i] * dot(want, n[i]));
    for (int i = 0; i < count; ++i) for (int k = i + 1; k < count; ++k) {
        const Vec3 line = cross(n[i], n[k]);
        const float l2 = lengthSq(line);
        if (l2 > 1e-6f) offer(line * (dot(want, line) / l2));
    }
    return best;
}

}  // namespace

// ---------------------------------------------------------------- what is around

// All surfaces closer than `reach` to the capsule. The straight middle line of the capsule is
// measured, so overlaps up to the radius are as exact as gaps.
void Character::gather(const World& w, float reach, Touches& out) const {
    const World::Data& d = w.data();
    out.count = 0;
    const float h = state_.height, r = def.radius, half = maxf(0.5f * h - r, 0.0f);
    const DVec3 mid = moved(feet_, middle(h));
    const Vec3 line[2] = {up_ * half, up_ * -half};
    const Vec3 e{std::fabs(up_.x) * half + r + reach, std::fabs(up_.y) * half + r + reach, std::fabs(up_.z) * half + r + reach};
    const Vec3 m = toVec3(mid);
    const Aabb box = grown(Aabb{m - e, m + e}, 1e-3f);

    auto add = [&](Vec3 n, float gap, Vec3 at, int shape, int triangle, int body, uint8_t material) {
        if (!(gap <= reach) || !finite(n)) return;
        for (int i = 0; i < out.count; ++i) {  // the same surface in several triangles
            Touch& t = out.t[i];
            if (t.shape == shape && dot(t.n, n) > 0.9999f && std::fabs(t.gap - gap) < 1e-3f) { if (gap < t.gap) { t.gap = gap; t.at = at; t.n = n; t.triangle = triangle; t.material = material; } return; }
        }
        int k = out.count;
        if (k == kMaxTouch) {  // full: the farthest one goes
            k = 0;
            for (int i = 1; i < kMaxTouch; ++i) if (out.t[i].gap > out.t[k].gap) k = i;
            if (out.t[k].gap <= gap) return;
        } else ++out.count;
        Touch& t = out.t[k];
        t = {};
        t.n = n; t.gap = gap; t.at = at + middle(h); t.shape = shape; t.triangle = triangle; t.material = material;
        const Body* b = body >= 0 ? &d.bodies[size_t(body)] : nullptr;
        t.body = d.bodyId(body);
        t.loose = b && b->type == BodyType::Dynamic;
        t.mass = t.loose ? b->mass : 0;
    };
    auto plane = [&](Vec3 n, float offset, int shape, int body, uint8_t material) {  // dot(n, x) = offset, from the middle
        const Vec3 low = dot(n, line[0]) < dot(n, line[1]) ? line[0] : line[1];
        add(n, dot(n, low) - offset - r, low - n * r, shape, -1, body, material);
    };
    auto look = [&](int32_t i) {
        const Shape& s = d.shapes[size_t(i)];
        const QueryFilter& f = def.collision;
        if (s.sensor || !(s.filter.category & f.mask) || !(f.category & s.filter.mask)) return;
        const int id = d.bodyId(s.body);
        if ((f.ignoreBody != -2 && id == f.ignoreBody) || (proxy_ >= 0 && id == proxy_)) return;
        const Body& b = d.bodies[size_t(s.body)];
        const Transform pose{between(mid, moved(b.x, mul(b.R, s.local.p))), b.q * s.local.q};  // the shape seen from the middle
        if (s.c.type == ShapeType::Plane) { const Vec3 n = rotate(pose.q, s.planeNormal); plane(n, dot(n, pose.p), i, s.body, s.material); return; }
        const Vec3 seg[2] = {invRotate(pose.q, line[0] - pose.p), invRotate(pose.q, line[1] - pose.p)};  // the line seen from the shape
        if (s.c.type <= ShapeType::Hull) {
            Vec3 few[8];
            ConvexPoints p = s.c.type == ShapeType::Hull ? ConvexPoints{s.c.hull->verts.data(), int(s.c.hull->verts.size()), 0} : pointsOf(s.c, few);
            const float own = p.radius;
            p.radius = 0;
            const DistanceOut q = convexDistance({seg, 2, 0}, p, Transform{});
            if (q.distance > 1e-5f && lengthSq(q.normal) > 0) {
                const Vec3 n = -rotate(pose.q, q.normal);
                add(n, q.distance - own - r, dim3::apply(pose, q.pointA) - n * r, i, -1, s.body, s.material);
                return;
            }
            // even the line is inside: out through the nearest face
            Vec3 n{0, 1, 0};
            float gap = -1e30f;
            BoxHullStorage store;
            if (own > 0) { n = normalize(center(Aabb{vmin(seg[0], seg[1]), vmax(seg[0], seg[1])})); if (lengthSq(n) == 0) n = {0, 1, 0}; gap = -own; }
            else {
                const HullView v = s.c.type == ShapeType::Hull ? viewOf(*s.c.hull) : viewOfBox(s.c.half, store);
                for (int k = 0; k < v.faceCount; ++k) {
                    const float g = minf(dot(v.normals[k], seg[0]), dot(v.normals[k], seg[1])) - v.offsets[k];
                    if (g > gap) { gap = g; n = v.normals[k]; }
                }
            }
            n = rotate(pose.q, n);
            const Vec3 low = dot(n, line[0]) < dot(n, line[1]) ? line[0] : line[1];
            add(n, gap - r, low - n * r, i, -1, s.body, s.material);
            return;
        }
        // a surface of triangles, solid behind
        const Vec3 pad{r + reach, r + reach, r + reach};
        const Aabb local{vmin(seg[0], seg[1]) - pad, vmax(seg[0], seg[1]) + pad};
        const Vec3 half2 = (seg[0] + seg[1]) * 0.5f;
        auto visit = [&](const Triangle& t) {
            const Vec3 face = normalize(cross(t.v[1] - t.v[0], t.v[2] - t.v[0]));
            if (dot(face, half2 - t.v[0]) < 0) return;
            const DistanceOut q = convexDistance({seg, 2, 0}, {t.v, 3, 0}, Transform{});
            Vec3 n = face, on = q.pointA;
            float gap = q.distance;
            if (q.distance > 1e-5f && lengthSq(q.normal) > 0) {
                n = -q.normal;
                if (dot(n, face) < 0.9999f) {
                    // at an edge or a corner: if the surface goes on there, it is a matter of the next triangle
                    bool out3 = true, any = false;
                    for (int k = 0; k < 3; ++k) {
                        const Vec3 a = t.v[k], ab = t.v[(k + 1) % 3] - a, ap = q.pointB - a;
                        if (lengthSq(ap - ab * (dot(ap, ab) / lengthSq(ab))) > 1e-6f) continue;
                        any = true;
                        if ((t.edgeFlags >> k) & 1) out3 = false;
                    }
                    if (any && out3) return;
                }
            } else {  // the line goes through it
                gap = minf(dot(face, seg[0] - t.v[0]), dot(face, seg[1] - t.v[0]));
                on = dot(face, seg[0]) < dot(face, seg[1]) ? seg[0] : seg[1];
            }
            const Vec3 wn = rotate(pose.q, n);
            add(wn, gap - r, dim3::apply(pose, on) - wn * r, i, t.index, s.body, t.material ? t.material : s.material);
        };
        if (s.c.type == ShapeType::Mesh) forTriangles(*s.mesh, local, visit);
        else if (s.c.type == ShapeType::HeightField) forTriangles(*s.field, local, visit);
        else forTriangles(*s.voxels, local, visit);
    };
    if (w.params.groundPlane) plane({0, 1, 0}, float(double(w.params.groundHeight) - mid.y), -1, -1, 0);
    for (int32_t i : d.planes) if (i != d.groundShape) look(i);
    d.moving.query(box, look);
    d.still.query(box, look);
    // the trees may list things in any order
    std::sort(out.t, out.t + out.count, [](const Touch& a, const Touch& b) { return a.shape != b.shape ? a.shape < b.shape : a.triangle < b.triangle; });
}

// A question can leave out one body. If that is not its own proxy, all proxies are left out.
QueryFilter Character::filter(int ignore) const {
    QueryFilter f = def.collision;
    if (f.ignoreBody == -2) f.ignoreBody = ignore;
    if (proxy_ < 0) return f;
    if (f.ignoreBody == -2) f.ignoreBody = proxy_; else f.mask &= ~def.proxyFilter.category;
    return f;
}

// A slightly thinner capsule is moved, so what is already touched does not stop it.
RayHit Character::sweep(const World& w, const DVec3& feet, float height, Vec3 move, int ignore) const {
    const float r = maxf(def.radius - 0.5f * def.skin, 0.01f), half = maxf(0.5f * height - def.radius, 0.0f);
    return w.sweep(QueryShape::capsule(half, r), moved(feet, middle(height)), turn_, move, filter(ignore));
}

// How many m of the move are free, up to where the skin touches. h.hit only if that is not all of it.
float Character::way(const World& w, const DVec3& feet, float height, Vec3 move, RayHit& h, int ignore) const {
    h = {};
    const float len = length(move);
    if (!(len > 0)) return 0;
    const float more = len + 5 * def.skin;  // what comes right behind the end must be known, too
    h = sweep(w, feet, height, move * (more / len), ignore);
    if (!h.hit) return len;
    const float into = -dot(move, h.normal) / len, go = maxf(h.fraction * more - 1.5f * def.skin / maxf(into, 0.1f), 0.0f);
    if (go < len) return go;
    h.hit = false;
    return len;
}

bool Character::walkable(Vec3 n) const { return dot(n, up_) >= det::cos(clampf(def.maxSlope, 0.0f, 1.5f)); }

// At an edge the capsule leans against a line, whose normal says nothing about the surface. Ask
// the surfaces on both sides of the line.
Vec3 Character::trueNormal(const World& w, const RayHit& h) const {
    if (dot(h.normal, up_) > 0.9999f) return h.normal;
    const Vec3 side = flat(h.normal, up_);
    if (lengthSq(side) < 1e-8f) return h.normal;
    const Vec3 out = normalize(side);
    const QueryFilter f = filter(-2);
    Vec3 best = h.normal;
    for (float s : {-0.02f, 0.02f}) {
        const RayHit q = w.raycast(moved(DVec3(h.point), up_ * 0.05f + out * s), up_ * -0.1f, f);
        if (q.hit && dot(q.normal, up_) > dot(best, up_)) best = q.normal;
    }
    return best;
}

// ---------------------------------------------------------------- moving

// Something moved into the skin: step aside.
void Character::free(const World& w) {
    state_.crushed = false;
    Touches t;
    for (int it = 0; it < 4; ++it) {
        gather(w, def.skin, t);
        float deep = 0;
        for (int i = 0; i < t.count; ++i) deep = maxf(deep, 0.5f * def.skin - t.t[i].gap);
        if (deep <= 0) return;
        Vec3 p;
        for (int pass = 0; pass < 12; ++pass)
            for (int i = 0; i < t.count; ++i) {
                const Touch& q = t.t[i];
                // a loose body is as much to blame as its mass is
                const float share = q.loose ? q.mass / (q.mass + positive(def.mass, 75.0f)) : 1.0f;
                // and one that just hit it and moves along with it is no obstacle
                const float gap = q.gap + dot(p, q.n) + (q.loose ? maxf(dot(v_, q.n), 0.0f) * dt_ : 0.0f);
                if (gap < 0.75f * def.skin) p += q.n * ((0.75f * def.skin - gap) * share);
            }
        if (!finite(p)) return;
        feet_ = moved(feet_, p);
        moved_ = true;
    }
    gather(w, 0, t);
    for (int i = 0; i < t.count; ++i) state_.crushed = state_.crushed || t.t[i].gap < -0.1f * def.radius;
}

Character::Ground Character::findGround(const World& w, float reach) const {
    Ground g;
    const Vec3 down = up_ * -(reach + 5 * def.skin);  // the skin of a slope is thicker seen from above
    const RayHit h = sweep(w, feet_, state_.height, down);
    const float lean = dot(h.normal, up_), drop = h.fraction * length(down) - 1.5f * def.skin / maxf(lean, kLean);
    if (h.hit && lean > 0.05f && drop <= reach) {
        g.found = true;
        g.n = trueNormal(w, h);
        g.walkable = lean >= kLean && walkable(g.n);
        g.point = between(feet_, DVec3(h.point));
        // on the side of the round end the skin is much thicker seen from above: do not sink into the edge
        g.drop = lean < kLean ? maxf(h.fraction * length(down) - 1.5f * def.skin / lean, 0.0f) : drop;
        g.body = h.body; g.shape = h.shape; g.material = h.material;
        if (lean < kLean) {  // going down over the edge of a stair: is the next one there?
            const RayHit next = w.raycast(moved(feet_, up_ * def.radius), up_ * -(def.radius + def.skin + maxf(def.stepDown, 0.0f)), filter(-2));
            if (reach > def.skin && next.hit && walkable(next.normal)) { g.walkable = true; g.n = next.normal; }
        }
    }
    if (g.walkable) return g;
    // something steep is in the way, but one foot may still stand
    Touches t;
    gather(w, 2 * def.skin, t);
    for (int i = 0; i < t.count; ++i)
        if (walkable(t.t[i].n)) { g.found = g.walkable = true; g.n = t.t[i].n; g.point = t.t[i].at; g.drop = 0; g.body = t.t[i].body; g.shape = w.data().shapeId(t.t[i].shape); g.material = t.t[i].material; return g; }
    return g;
}

// The way along the ground that comes nearest to the horizontal wish: rises and falls with the
// ground, and what is too steep is a wall no matter how it leans.
Vec3 Character::alongGround(Vec3 wish, const Touches& t) const {
    Vec3 floor[kMaxTouch + 1];
    int floors = 0;
    if (walkable(state_.groundNormal)) floor[floors++] = state_.groundNormal;
    for (int i = 0; i < t.count; ++i) if (walkable(t.t[i].n)) floor[floors++] = t.t[i].n;
    if (floors == 0) floor[floors++] = up_;
    auto lift = [&](Vec3 d, Vec3 g) { return -dot(d, g) / dot(g, up_); };
    Vec3 d = wish;
    for (int it = 0; it < 3; ++it) {
        int top = 0;
        for (int i = 1; i < floors; ++i) if (lift(d, floor[i]) > lift(d, floor[top]) + 1e-7f) top = i;
        const Vec3 g = floor[top];
        Vec3 wall[kMaxTouch];
        int walls = 0;
        for (int i = 0; i < t.count; ++i) {
            const Vec3 n = t.t[i].n;
            if (walkable(n)) continue;
            const Vec3 m = n - g * (dot(n, up_) / dot(g, up_));  // what it means for the horizontal part
            const float l = length(m);
            if (l > 1e-3f) wall[walls++] = m * (1 / l);
        }
        const Vec3 next = slideAlong(wish, wall, walls);
        const bool same = lengthSq(next - d) < 1e-12f;
        d = next + up_ * lift(next, g);
        if (same) break;
    }
    return d;
}

// Up, forward, down. Taken only if it leads onto ground that can be walked on.
bool Character::climbStep(const World& w, Vec3 wish, float& done) {
    const float len = length(wish);
    if (len < 1e-6f || !(def.stepUp > 0)) return false;
    const Vec3 rise = up_ * def.stepUp, dir = wish * (1 / len);
    RayHit h;
    const float up = way(w, feet_, state_.height, rise, h);
    if (up < 2 * kNear) return false;
    const DVec3 high = moved(feet_, up_ * up);
    const float forward = way(w, high, state_.height, wish, h);
    if (forward < 0.05f * len) return false;
    DVec3 over = moved(high, dir * forward);
    const Vec3 down = up_ * -(up + 2 * def.skin);
    RayHit c = sweep(w, over, state_.height, down);
    if (c.hit && dot(c.normal, up_) < kLean) {
        // The round end meets the edge of a stair with its side first. A few cm more and it stands.
        const Vec3 side = flat(c.normal, up_);
        const float out = length(side), more = def.radius * (out - std::sqrt(1 - kLean * kLean)) + def.skin;
        if (out < 0.1f || !walkable(trueNormal(w, c))) return false;
        const Vec3 in = side * (-more / out);
        if (sweep(w, over, state_.height, in).hit) return false;
        over = moved(over, in);
        c = sweep(w, over, state_.height, down);
    }
    if (!c.hit || dot(c.normal, up_) < kLean || !walkable(trueNormal(w, c)) || dot(between(feet_, DVec3(c.point)), up_) > def.stepUp) return false;
    if (c.body >= 0) { const Body* o = w.data().get(c.body); if (o && o->type == BodyType::Dynamic && o->mass < def.mass) return false; }  // it is pushed instead
    const float fell = c.fraction * length(down) - 1.5f * def.skin / dot(c.normal, up_);
    const DVec3 end = moved(over, up_ * -clampf(fell, 0.0f, up));
    if (dot(between(feet_, end), up_) < 2 * kNear) return false;  // nothing gained
    feet_ = end;
    done = forward;
    return true;
}

void Character::walk(const World& w, float dt) {
    const Vec3 g0 = walkable(state_.groundNormal) ? state_.groundNormal : up_;
    const Vec3 plan = v_ * dt;
    const float planned = length(plan);
    if (planned < 1e-7f) return;
    // the same speed along the ground, uphill and downhill
    const float rise = -dot(plan, g0) / dot(g0, up_), k = planned / std::sqrt(planned * planned + rise * rise);
    const DVec3 from = feet_;
    const Vec3 wish = plan * k;
    const float whole = length(wish);
    float left = 1, view = 0;  // the part of the wish still to go
    Touches t;
    Touch met[6];  // what stopped it on the way: round things may be a hair farther than the skin
    int meets = 0;
    for (int it = 0; it < 6 && left * whole > 1e-6f; ++it) {
        gather(w, def.skin + kNear, t);
        for (int i = 0; i < meets && t.count < kMaxTouch; ++i) t.t[t.count++] = met[i];
        const Vec3 ahead = wish * left;  // always the first wish: a turned one goes to and fro in a corner
        const Vec3 d = alongGround(ahead, t);
        const float flatLen = length(flat(d, up_));
        // stopped or turned aside: is it low enough to step over?
        if (flatLen < 0.98f * left * whole) {
            float done = 0;
            const double h0 = heightOf(feet_, up_);
            if (climbStep(w, ahead, done)) {
                view += float(heightOf(feet_, up_) - h0);
                left -= done / whole;
                meets = 0;
                continue;
            }
        }
        const float len = length(d);
        if (len < 1e-6f) break;
        RayHit h;
        const float go = way(w, feet_, state_.height, d, h);
        feet_ = moved(feet_, d * (go / len));
        left *= maxf(1 - go / len, 0.0f);
        if (!h.hit) break;
        met[meets] = {};
        met[meets].n = h.normal;
        met[meets++].at = between(feet_, DVec3(h.point));
    }
    const Vec3 went = flat(between(from, feet_), up_);
    v_ = went * (1 / (dt * k));
    const float limit = planned / dt, now = length(v_);
    if (now > limit) v_ = v_ * (limit / now);
    walked_ += length(went);
    moved_ = moved_ || lengthSq(went) > 1e-12f;
    state_.viewOffset -= view;
}

// Free flight along everything it meets; `velocity` loses what goes into the surfaces.
void Character::slide(const World& w, Vec3 move, Vec3& velocity) {
    Vec3 n[kMaxTouch];
    int count = 0;
    auto meet = [&](Vec3 a) { for (int i = 0; i < count; ++i) if (dot(n[i], a) > 0.9999f) return; if (count < kMaxTouch) n[count++] = a; };
    Touches t;
    for (int it = 0; it < 5; ++it) {
        gather(w, def.skin + kNear, t);
        for (int i = 0; i < t.count; ++i) if (dot(t.t[i].n, move) < 0 || dot(t.t[i].n, velocity) < 0) meet(t.t[i].n);
        const Vec3 d = slideAlong(move, n, count);
        const float len = length(d);
        if (len < 1e-6f) break;
        RayHit h;
        const float go = way(w, feet_, state_.height, d, h);
        feet_ = moved(feet_, d * (go / len));
        moved_ = true;
        if (!h.hit) break;
        meet(h.normal);
        move = move * (1 - go / len);
    }
    velocity = slideAlong(velocity, n, count);
}

void Character::fall(const World& w, float dt) {
    const Vec3 g = w.params.gravity * def.gravityScale;
    const bool rising = dot(v_, up_) > 0;
    const float more = rising && !held_ && sinceJump_ < 1e8f ? positive(def.shortJump, 1.0f) : 1.0f;
    const Vec3 before = v_;
    v_ += g * (more * dt);
    const float down = -dot(v_, up_), most = positive(def.maxFallSpeed, 55.0f);
    if (down > most) v_ += up_ * (down - most);
    const DVec3 from = feet_;
    slide(w, (before + v_) * (0.5f * dt), v_);
    // caught between slopes: gravity pulls, nothing moves; that is standing, too
    wedged_ = length(between(from, feet_)) < 0.02f * dt && length(v_) < 0.5f ? wedged_ + dt : 0;
}

// ---------------------------------------------------------------- others

void Character::push(int body, Vec3 impulse, Vec3 at, bool steady) {
    if (pushes_ < 8 && finite(impulse)) push_[pushes_++] = {body, impulse, at, steady};
}

// Loose bodies that touch it or are about to: the character pushes them, they knock it.
void Character::meetBodies(const World& w, float dt) {
    const World::Data& d = w.data();
    state_.pushing = false;
    Touches t;
    gather(w, 0.4f, t);  // fast enough for 24 m/s
    const bool ground = state_.mode == CharacterMode::Ground;
    const float mine = positive(def.mass, 75.0f), full = def.speed;
    Vec3 wish = clean(length(input.move), 0, 1e30f) > 0 ? flat(input.move, up_) : Vec3{};
    const float l = length(wish);
    if (l > 1) wish = wish * (1 / l);
    wish = wish * full;
    const Vec3 own = ground ? v_ + state_.groundVelocity : v_;
    for (int i = 0; i < t.count; ++i) {
        const Touch& q = t.t[i];
        if (!q.loose) continue;
        const Body* b = d.get(q.body);
        if (!b || (ground && q.body == state_.groundBody && dot(q.n, up_) > 0.3f)) continue;
        const Vec3 r = between(b->x, moved(feet_, q.at)), vb = b->v + cross(b->w, r);
        const Sym3 I = turnedDiagonal(b->R, b->invI);
        auto softness = [&](Vec3 a) { const Vec3 c = cross(r, a); return b->invMass + dot(c, mul(I, c)); };
        // about to hit it
        const float closing = dot(vb - own, q.n) - maxf(q.gap, 0.0f) / dt;
        if (closing > 0 && dot(vb, q.n) * dt > maxf(q.gap, 0.0f)) {  // it comes by itself
            const bool pinned = ground && dot(q.n, up_) < -0.5f;  // from above: the legs hold
            const float j = closing / (softness(q.n) + (pinned ? 0.0f : 1 / mine));
            push(q.body, q.n * -j, q.at, false);
            Vec3 kick = q.n * (j / mine * maxf(def.knockback, 0.0f));
            if (ground) kick = flat(kick, up_);
            if (!pinned) v_ += kick;
            continue;
        }
        if (q.gap > def.skin + 2 * kNear) continue;
        const Vec3 into = normalize(flat(-q.n, up_));
        const float want = dot(wish + (ground ? state_.groundVelocity : Vec3{}), into) - dot(vb, into);
        if (want > 0 && dot(wish, into) > 0.05f * full) {
            const float j = minf(want / softness(into), maxf(def.pushForce, 0.0f) * dt);
            push(q.body, into * j, q.at, false);
            state_.pushing = true;
        }
    }
}

void Character::tell(CharacterEventType type, float speed) {
    if (events_ >= kMaxEvents) return;
    CharacterEvent& e = event_[events_++];
    e = {};
    e.type = type;
    e.speed = speed;
    e.point = position();
    e.body = state_.groundBody; e.shape = state_.groundShape; e.material = state_.groundMaterial;
    if (type == CharacterEventType::Step) { e.foot = foot_; foot_ = 1 - foot_; }
}

// Remember what it stands on and how that moves.
void Character::stand(const Ground& g, const World& w) {
    state_.groundNormal = g.n;
    state_.groundBody = g.body; state_.groundShape = g.shape; state_.groundMaterial = g.material;
    state_.groundVelocity = {};
    state_.groundTurn = 0;
    if (const Body* b = w.data().get(g.body)) {
        state_.groundVelocity = b->v + cross(b->w, between(b->x, moved(feet_, g.point)));
        state_.groundTurn = dot(b->w, up_);
    }
}
void Character::leave() {
    if (state_.mode == CharacterMode::Ground) v_ += state_.groundVelocity;
    state_.mode = CharacterMode::Air;
    state_.groundBody = state_.groundShape = -1;
    state_.groundVelocity = {};
    state_.groundTurn = 0;
    state_.groundNormal = up_;
}

// The ground takes it along: to where that place will be after the step.
void Character::carry(const World& w, float dt) {
    const Body* b = w.data().get(state_.groundBody);
    if (!b || b->type == BodyType::Static || (b->awake < 0 && b->type == BodyType::Dynamic)) return;
    const Vec3 r = between(b->x, feet_);
    const Vec3 along = b->v * dt + (rotate(turned(Quat{}, b->w * dt), r) - r);
    const float len = length(along);
    if (len < 1e-7f) return;
    RayHit h;
    feet_ = moved(feet_, along * (way(w, feet_, state_.height, along, h, state_.groundBody) / len));
    moved_ = true;
}

// ---------------------------------------------------------------- a step

Character::Character(World& w, const CharacterDef& d, const DVec3& feet) : def(d) {
    const Vec3 g = w.params.gravity;
    if (lengthSq(g) > 0 && finite(g)) up_ = -normalize(g);
    turn_ = fromY(up_);
    if (std::isfinite(feet.x) && std::isfinite(feet.y) && std::isfinite(feet.z)) feet_ = moved(feet, up_ * def.skin);
    state_.height = def.height;
    eye_ = def.height - def.eyeBelowTop;
    walked_ = 0;
    if (!def.proxy) return;
    BodyDef b;
    b.type = BodyType::Kinematic;
    b.filter = def.proxyFilter;
    b.position = moved(feet_, middle(def.height));
    b.rotation = turn_;
    const float r = positive(def.radius, 0.3f);
    proxy_ = w.addCapsule(b, maxf(0.5f * positive(def.height, 1.8f) - r, 0.0f), r);
    if (w.alive(proxy_)) proxyShape_ = w.data().shapeId(w.data().bodies[size_t(slotOf(proxy_))].shape);
}

void Character::teleport(World& w, const DVec3& feet) {
    if (!(std::isfinite(feet.x) && std::isfinite(feet.y) && std::isfinite(feet.z))) return;
    feet_ = moved(feet, up_ * def.skin);
    leave();
    if (w.alive(proxy_)) w.setTransform(proxy_, moved(feet_, middle(state_.height)), turn_);
}
void Character::setVelocity(Vec3 v) {
    if (!finite(v)) return;
    if (dot(v, up_) > 0.1f) { leave(); sinceGround_ = 1e9f; sinceJump_ = 1e9f; v_ = v; }
    else v_ = state_.mode == CharacterMode::Ground ? flat(v - state_.groundVelocity, up_) : v;
}
void Character::destroy(World& w) {
    if (w.alive(proxy_)) w.destroyBody(proxy_);
    proxy_ = -1;
}

void Character::prepare(const World& w, float dt) {
    events_ = pushes_ = 0;
    dt_ = 0;
    if (!(dt > 0) || !std::isfinite(dt)) return;
    // numbers that make no sense would end in the world
    const CharacterDef fresh;
    def.radius = positive(def.radius, fresh.radius);
    def.height = maxf(positive(def.height, fresh.height), 2 * def.radius);
    def.crouchHeight = clampf(positive(def.crouchHeight, def.height), 2 * def.radius, def.height);
    def.skin = clampf(positive(def.skin, fresh.skin), 1e-3f, 0.2f * def.radius);
    dt_ = dt;
    const Vec3 gravity = w.params.gravity;
    const float g = length(gravity) * maxf(def.gravityScale, 0.0f);
    if (lengthSq(gravity) > 0 && finite(gravity)) up_ = -normalize(gravity);
    turn_ = fromY(up_);
    if (!finite(v_)) v_ = {};
    const DVec3 start = feet_;
    moved_ = false;

    Vec3 move = finite(input.move) ? input.move : Vec3{};
    Vec3 wish = flat(move, up_);
    if (lengthSq(move) > 1) move = normalize(move);
    if (lengthSq(wish) > 1) wish = normalize(wish);
    sinceWish_ = input.jump && !held_ ? 0.0f : sinceWish_ + dt;
    held_ = input.jump;
    sinceGround_ += dt;
    sinceJump_ += dt;

    free(w);

    // ---- tall or low; to stand up there must be room
    state_.blockedAbove = false;
    const float tall = def.height, small = def.crouchHeight;
    float height = input.crouch ? small : tall;
    if (height > state_.height) {
        const Vec3 rise = up_ * (height - state_.height);
        RayHit h;
        if (way(w, feet_, state_.height, rise, h) < length(rise) - 1e-4f) { state_.blockedAbove = true; height = state_.height; }
    }
    state_.height = height;
    state_.crouching = height < 0.5f * (tall + small) && small < tall;

    // ---- where it is
    const double under = input.water - heightOf(feet_, up_);  // m of it under water
    const float deep = clampf(float(under), 0.0f, 10.0f * height) / height;
    const bool swims = deep > clampf(def.swimDepth, 0.1f, 1.0f);
    const CharacterMode was = state_.mode;
    Vec3 rung = finite(input.ladderNormal) ? normalize(flat(input.ladderNormal, up_)) : Vec3{};
    const bool jumps = sinceWish_ <= maxf(def.jumpBuffer, 0.0f);
    const float hop = std::sqrt(2 * g * maxf(def.jumpHeight, 0.0f));

    if (swims) {
        const float fell = -dot(v_, up_);
        if (was == CharacterMode::Ground) leave();
        if (was != CharacterMode::Swim) { state_.mode = CharacterMode::Swim; if (was == CharacterMode::Air && fell > 1) tell(CharacterEventType::Splash, fell); }
        Vec3 want = move * def.swimSpeed;
        const float float_ = clampf((deep - 0.88f) * height * 2, -0.6f, 0.6f);  // it floats up until the head is out
        if (std::fabs(dot(move, up_)) < 0.05f) want += up_ * float_;
        else if (deep < 0.9f && dot(want, up_) > 0) want -= up_ * (dot(want, up_) * unit((0.9f - deep) * 8));
        if (finite(input.waterFlow)) want += input.waterFlow;
        v_ = toward(v_, want, positive(def.swimAcceleration, 8.0f) * dt * (1 + 0.5f * length(v_ - want)));
        if (jumps && deep < 0.95f) { v_ = flat(v_, up_) + up_ * (0.8f * hop); state_.mode = CharacterMode::Air; sinceWish_ = 1e9f; sinceJump_ = 0; tell(CharacterEventType::Jump, 0.8f * hop); }
        slide(w, v_ * dt, v_);
        state_.airTime = 0;
    } else if (input.ladder && lengthSq(rung) > 0 && sinceJump_ > 0.3f && !(was == CharacterMode::Ground && dot(wish, rung) >= -0.05f)) {
        if (was == CharacterMode::Ground) leave();
        state_.mode = CharacterMode::Climb;
        const float climb = -dot(wish, rung);
        const Vec3 side = wish + rung * climb;
        v_ = up_ * (climb * def.climbSpeed) + side * (0.5f * def.climbSpeed) - rung * 0.3f;
        if (jumps) { v_ = rung * 3.0f + up_ * (0.5f * hop); state_.mode = CharacterMode::Air; sinceJump_ = 0; sinceWish_ = 1e9f; tell(CharacterEventType::Jump, 0.5f * hop); }
        slide(w, v_ * dt, v_);
        state_.airTime = 0;
        if (climb < 0) {  // down to the ground
            const Ground low = findGround(w, 2 * kNear);
            if (low.walkable) { state_.mode = CharacterMode::Ground; v_ = {}; stand(low, w); }
        }
    } else {
        if (was == CharacterMode::Swim || was == CharacterMode::Climb) state_.mode = CharacterMode::Air;
        // ---- jump
        const bool stands = state_.mode == CharacterMode::Ground;
        if (jumps && hop > 0 && (stands || (sinceGround_ <= maxf(def.coyoteTime, 0.0f) && sinceJump_ > sinceGround_)) && !state_.blockedAbove) {
            if (stands) { push(state_.groundBody, up_ * (-positive(def.mass, 75.0f) * hop), {}, false); tell(CharacterEventType::Jump, hop); leave(); }
            else tell(CharacterEventType::Jump, hop);
            v_ += up_ * (hop - minf(dot(v_, up_), 0.0f));
            sinceJump_ = 0;
            sinceWish_ = 1e9f;
        }
        // ---- run
        const float share = state_.crouching ? def.crouchSpeed : (input.sprint ? def.sprintSpeed : def.speed);
        const float wade = 1 - 0.5f * deep;
        const Vec3 want = wish * (maxf(share, 0.0f) * wade);
        if (state_.mode == CharacterMode::Ground) {
            const Vec3 old = v_;
            const bool faster = dot(want, want) > 0 && dot(v_, want) >= 0 && lengthSq(want) >= lengthSq(v_) * 0.98f;
            v_ = toward(flat(v_, up_), want, positive(faster ? def.acceleration : def.braking, 40.0f) * dt);
            const Vec3 pushOff = v_ - old;
            walk(w, dt);
            const Body* b = w.data().get(state_.groundBody);
            if (b && b->type == BodyType::Dynamic && lengthSq(pushOff) > 0) push(state_.groundBody, pushOff * -minf(positive(def.mass, 75.0f), 0.7f * def.mass * g * dt / length(pushOff)), {}, false);
            // stay on the ground, also down stairs and over the top of a hill
            const Ground f = findGround(w, maxf(def.stepDown, 0.0f) + kNear);
            if (f.walkable) {
                const float drop = clampf(f.drop, -0.25f * def.skin, maxf(def.stepDown, 0.0f) + def.skin);
                if (std::fabs(drop) > 0.02f * def.skin) {
                    feet_ = moved(feet_, up_ * -drop);
                    const Vec3 went = flat(between(start, feet_), up_);
                    const float expected = -dot(went, state_.groundNormal) / maxf(dot(state_.groundNormal, up_), 0.1f);  // the slope explains this much
                    const float jumped = -drop - minf(expected, 0.0f);
                    if (drop > 0.02f && std::fabs(jumped) > 0.02f) state_.viewOffset += drop;
                    if (drop > def.skin) free(w);  // it may have brushed the edge it came from
                }
                stand(f, w);
                sinceGround_ = 0;
            } else { leave(); }
        } else {
            // steer in the air: never faster than on the ground because of it
            const Vec3 h = flat(v_, up_);
            if (lengthSq(want) > 0) {
                const Vec3 dir = normalize(want);
                const float room = maxf(length(want) - dot(h, dir), 0.0f), step = def.airAcceleration * dt;
                Vec3 next = h + dir * minf(room, step);
                const float cap = maxf(length(h), length(want));
                if (length(next) > cap) next = next * (cap / length(next));
                v_ += next - h;
            }
            const float before = -dot(v_, up_);
            fall(w, dt);
            const float speed = maxf(before, -dot(v_, up_));
            const Ground f = findGround(w, 2 * kNear);
            const Body* b = w.data().get(f.body);
            const Vec3 vg = b ? b->v + cross(b->w, between(b->x, moved(feet_, f.point))) : Vec3{};
            const bool falls = dot(v_ - vg, up_) <= 0.05f;
            if (falls && (f.walkable || wedged_ > 0.1f)) {
                const float hard = speed + dot(vg, up_);
                state_.mode = CharacterMode::Ground;
                Ground s = f;
                if (!f.walkable) { s = {}; s.n = up_; }
                v_ = flat(v_ - vg, up_);
                stand(s, w);
                if (state_.airTime > 0.05f) {
                    tell(CharacterEventType::Land, maxf(hard, 0.0f));
                    if (s.body >= 0) push(s.body, up_ * (-positive(def.mass, 75.0f) * clampf(hard, 0.0f, 10.0f)), {}, false);
                    walked_ = 0;
                }
                sinceGround_ = 0;
            } else state_.mode = f.found && falls ? CharacterMode::Slide : CharacterMode::Air;
            if (state_.mode == CharacterMode::Slide) state_.groundNormal = f.n;
        }
        state_.airTime = state_.mode == CharacterMode::Ground ? 0 : state_.airTime + dt;
        if (state_.mode == CharacterMode::Ground) {
            // ---- footsteps
            const float s = length(v_), slow = def.speed / 3, k = unit((s - slow) / maxf(def.sprintSpeed - slow, 0.1f));
            const float stride = maxf(def.walkStride + (def.runStride - def.walkStride) * k, 0.1f);
            if (s < 0.1f) walked_ = 0.5f * stride;  // the first step comes soon
            if (walked_ >= stride) { walked_ = minf(walked_ - stride, stride); tell(CharacterEventType::Step, s); }
        }
    }
    meetBodies(w, dt);
    if (state_.mode == CharacterMode::Ground) carry(w, dt);

    // ---- for the camera
    const float fade = 1.0f / (1 + 14 * dt);
    state_.viewOffset = clampf(state_.viewOffset * fade, -0.6f, 0.6f);
    const float aim = state_.height - def.eyeBelowTop;
    eye_ += clampf((aim - eye_) * minf(12 * dt, 1.0f), -6 * dt, 6 * dt);
    state_.eyeHeight = eye_ + state_.viewOffset;
    state_.velocity = between(start, feet_) * (1 / dt);
    if (!std::isfinite(feet_.x) || !std::isfinite(feet_.y) || !std::isfinite(feet_.z)) { feet_ = start; v_ = {}; }
}

void Character::apply(World& w) {
    if (dt_ <= 0) return;
    World::Data& d = w.data();
    // ---- weight
    if (state_.mode == CharacterMode::Ground && d.valid(state_.groundBody)) {
        const int slot = slotOf(state_.groundBody);
        if (d.bodies[size_t(slot)].type == BodyType::Dynamic) {
            if (moved_ || pushes_ > 0) d.wakeBody(slot);
            Body& b = d.bodies[size_t(slot)];
            if (b.awake >= 0) {  // a raft under a character that stands still may fall asleep
                const Vec3 f = w.params.gravity * (def.mass * def.gravityScale);
                if (finite(f)) { b.force += f; b.torque += cross(between(b.x, feet_), f); }
            }
        }
    }
    for (int i = 0; i < pushes_; ++i) {
        const Push& p = push_[i];
        if (d.valid(p.body) && d.bodies[size_t(slotOf(p.body))].type == BodyType::Dynamic) w.applyImpulse(p.body, p.impulse, moved(feet_, p.at));
    }
    // ---- the body that others see
    if (proxy_ >= 0 && !w.alive(proxy_)) proxy_ = -1;
    if (proxy_ >= 0) {
        // as tall as the character is now: who crouches behind a wall is not to be seen over it
        const int slot = slotOf(proxy_);
        const float r = def.radius, half = maxf(0.5f * state_.height - r, 0.0f);
        if (d.validShape(proxyShape_) && d.shapes[size_t(slotOf(proxyShape_))].body == slot) {
            const Convex& c = d.shapes[size_t(slotOf(proxyShape_))].c;
            const float grows = half + r - c.half.y - c.radius;
            if (c.half.y != half || c.radius != r) {
                d.resizeCapsule(slotOf(proxyShape_), half, r);
                w.setTransform(proxy_, moved(w.worldPosition(proxy_), up_ * grows), turn_);  // the feet stay
            }
        }
        const DVec3 at = moved(feet_, middle(state_.height));
        if (between(w.worldPosition(proxy_), at).x != 0 || between(w.worldPosition(proxy_), at).y != 0 || between(w.worldPosition(proxy_), at).z != 0 || lengthSq(w.linearVelocity(proxy_)) > 0) w.moveTo(proxy_, at, turn_, dt_);
    }
}

uint64_t Character::stateHash() const {
    StateHash h;
    for (double x : {feet_.x, feet_.y, feet_.z}) { uint64_t b; std::memcpy(&b, &x, 8); h.u64(b); }
    for (Vec3 v : {v_, state_.velocity, state_.groundNormal, state_.groundVelocity}) { h.f32(v.x); h.f32(v.y); h.f32(v.z); }
    for (float x : {state_.height, state_.airTime, eye_, state_.viewOffset, walked_, wedged_}) h.f32(x);
    h.i32(int(state_.mode)); h.i32(foot_); h.i32(state_.groundBody);
    return h.value();
}

CharacterStats updateCharacters(World& w, Character* c, int count, float dt, Jobs* jobs) {
    const auto t0 = std::chrono::steady_clock::now();
    CharacterStats s;
    if (!c || count <= 0) return s;
    if (jobs) jobs->range(count, 2, [&](int b, int e, int) { for (int i = b; i < e; ++i) c[i].prepare(w, dt); });
    else for (int i = 0; i < count; ++i) c[i].prepare(w, dt);
    for (int i = 0; i < count; ++i) c[i].apply(w);
    s.characters = count;
    s.ms = std::chrono::duration<float, std::milli>(std::chrono::steady_clock::now() - t0).count();
    return s;
}

void Character::registerProperties(PropertyRegistry& reg, const std::string& prefix) {
    using O = PropOrigin;
    auto number = [&](const char* name, float* field, const char* units, double lo, double hi, const char* text) { reg.addFloat(prefix + name, field, units, lo, hi, text, O::Tuned); };
    CharacterDef& d = def;
    number("speed", &d.speed, "m/s", 0, 20, "Walking at full input");
    number("sprintSpeed", &d.sprintSpeed, "m/s", 0, 30, "With sprint held");
    number("crouchSpeed", &d.crouchSpeed, "m/s", 0, 10, "Crouched");
    number("acceleration", &d.acceleration, "m/s^2", 1, 500, "On the ground");
    number("braking", &d.braking, "m/s^2", 1, 500, "On the ground");
    number("airAcceleration", &d.airAcceleration, "m/s^2", 0, 200, "Steering in the air");
    number("maxSlope", &d.maxSlope, "rad", 0, 1.5, "Steeper ground is a slide");
    number("stepUp", &d.stepUp, "m", 0, 1, "Highest stair");
    number("stepDown", &d.stepDown, "m", 0, 1, "It stays on the ground over drops up to this");
    number("jumpHeight", &d.jumpHeight, "m", 0, 10, "Of the feet");
    number("shortJump", &d.shortJump, "1", 1, 10, "Gravity factor while rising with the button released");
    number("coyoteTime", &d.coyoteTime, "s", 0, 1, "A jump still works this long after an edge");
    number("jumpBuffer", &d.jumpBuffer, "s", 0, 1, "A jump is remembered this long before landing");
    number("gravityScale", &d.gravityScale, "1", 0, 5, "Of the world's gravity");
    number("maxFallSpeed", &d.maxFallSpeed, "m/s", 1, 200, "Air resistance in one number");
    number("swimSpeed", &d.swimSpeed, "m/s", 0, 10, "In water");
    number("climbSpeed", &d.climbSpeed, "m/s", 0, 10, "On ladders");
    number("mass", &d.mass, "kg", 1, 1000, "Presses on what it stands on");
    number("pushForce", &d.pushForce, "N", 0, 1e5, "The most it pushes loose bodies with");
    number("knockback", &d.knockback, "1", 0, 5, "How much hits move it");
}

}  // namespace d3::phys::dim3
