// D3 Physics 2D: questions about the world. All of them walk the trees; ties go to the lowest
// shape number, so the answer does not depend on how the trees were built.
#include <algorithm>
#include <cmath>
#include <cstdio>

#include "world_impl.h"

namespace d3::phys::d2 {

namespace {

// Everything is asked in the frame of the body: turning one point is cheaper than turning a polygon.
inline Vec2 into(const Body& b, Vec2 p) { return invRotate(b.q, p - b.c); }

}  // namespace

bool rayShape(const Shape& s, Vec2 o, Vec2 d, float limit, float& t, Vec2& n) {
    if (s.count == 0) {
        const Vec2 m = o - s.at;
        const float a = dot(d, d), b = dot(m, d), c = dot(m, m) - s.radius * s.radius;
        if (a == 0 || c < 0) return false;  // a ray that starts inside does not hit from inside
        const float disc = b * b - a * c;
        if (disc < 0) return false;
        t = (-b - std::sqrt(disc)) / a;
        if (t < 0 || t > limit) return false;
        n = normalize(m + d * t);
        return true;
    }
    float lo = 0, hi = limit;
    int edge = -1;
    for (int k = 0; k < s.count; ++k) {
        const float num = s.d[k] - (s.nx[k] * o.x + s.ny[k] * o.y), den = s.nx[k] * d.x + s.ny[k] * d.y;
        if (den == 0) { if (num < 0) return false; }
        else if (den < 0) { const float x = num / den; if (x > lo) { lo = x; edge = k; } }
        else { const float x = num / den; if (x < hi) hi = x; }
        if (hi < lo) return false;
    }
    if (edge < 0) return false;
    t = lo;
    n = {s.nx[edge], s.ny[edge]};
    return true;
}

namespace {

bool inside(const Shape& s, Vec2 p) {
    if (s.count == 0) return lengthSq(p - s.at) <= s.radius * s.radius;
    for (int k = 0; k < s.count; ++k) if (s.nx[k] * p.x + s.ny[k] * p.y - s.d[k] > 0) return false;
    return true;
}

}  // namespace

RayHit World::raycast(Vec2 o, Vec2 d, uint32_t mask) const {
    RayHit best;
    const Data& w = *d_;
    if (!finite(o) || !finite(d)) return best;
    Vec2 normal;
    auto visit = [&](int32_t i) {
        const Shape& s = w.shapes[size_t(i)];
        if (s.sensor || !(s.def.category & mask)) return best.fraction;  // sensors do not stop rays
        const Body& b = w.bodies[size_t(s.body)];
        float t;
        Vec2 n;
        if (!rayShape(s, into(b, o), invRotate(b.q, d), best.fraction, t, n)) return best.fraction;
        if (best.hit && t == best.fraction && i > best.shape) return best.fraction;
        best.hit = true; best.fraction = t; best.shape = i; best.body = s.body;
        normal = rotate(b.q, n);
        return t;
    };
    w.moving.ray(o, d, 1, visit);
    w.still.ray(o, d, best.fraction, visit);
    if (best.hit) { best.point = o + d * best.fraction; best.normal = normal; }
    return best;
}

RayHit World::raycastExit(int shape, Vec2 o, Vec2 d) const {
    RayHit h;
    if (!shapeAlive(shape)) return h;
    const Shape& s = d_->shapes[size_t(shape)];
    const Body& b = d_->bodies[size_t(s.body)];
    const Vec2 lo = into(b, o), ld = invRotate(b.q, d);
    float t = 1e30f;
    if (s.count == 0) {
        const Vec2 m = lo - s.at;
        const float a = dot(ld, ld), k = dot(m, ld), c = dot(m, m) - s.radius * s.radius, disc = k * k - a * c;
        if (a == 0 || !(disc >= 0)) return h;
        t = (-k + std::sqrt(disc)) / a;
        h.normal = rotate(b.q, normalize(m + ld * t));
    } else {
        int edge = -1;
        for (int k = 0; k < s.count; ++k) {
            const float den = s.nx[k] * ld.x + s.ny[k] * ld.y;
            if (!(den > 0)) continue;
            const float x = (s.d[k] - (s.nx[k] * lo.x + s.ny[k] * lo.y)) / den;
            if (x < t) { t = x; edge = k; }
        }
        if (edge < 0) return h;
        h.normal = rotate(b.q, {s.nx[edge], s.ny[edge]});
    }
    h.point = o + d * t;
    if (t < 0) return h;
    h.hit = true; h.shape = shape; h.body = s.body; h.fraction = t;
    return h;
}

int World::overlapPoint(Vec2 p, uint32_t mask) const {
    const Data& w = *d_;
    int best = -1;
    auto visit = [&](int32_t i) {
        const Shape& s = w.shapes[size_t(i)];
        if ((best < 0 || i < best) && (s.def.category & mask) && inside(s, into(w.bodies[size_t(s.body)], p))) best = i;
    };
    w.moving.query({p, p}, visit);
    w.still.query({p, p}, visit);
    return best;
}

std::vector<int> World::overlapBox(Vec2 low, Vec2 high, uint32_t mask) const {
    const Data& w = *d_;
    std::vector<int> out;
    const Box2 box{low, high};
    auto visit = [&](int32_t i) {
        const Shape& s = w.shapes[size_t(i)];
        if ((s.def.category & mask) && overlap(w.boxOf(s, w.bodies[size_t(s.body)]), box)) out.push_back(i);
    };
    w.moving.query(box, visit);
    w.still.query(box, visit);
    std::sort(out.begin(), out.end());
    return out;
}

bool World::shapeContains(int shape, Vec2 p) const {
    if (!d_->validShape(shape)) return false;
    const Shape& s = d_->shapes[size_t(shape)];
    return inside(s, into(d_->bodies[size_t(s.body)], p));
}

bool World::pushOut(Vec2 p, float radius, Vec2& normal, float& depth, int& body, uint32_t mask) const {
    const Data& w = *d_;
    int found = -1;
    depth = 0;
    auto visit = [&](int32_t i) {
        const Shape& s = w.shapes[size_t(i)];
        if (s.sensor || !(s.def.category & mask)) return;
        const Body& b = w.bodies[size_t(s.body)];
        const Vec2 q = into(b, p);
        Vec2 n;
        float gap;
        if (s.count == 0) {
            const Vec2 d = q - s.at;
            const float l = length(d);
            if (l > 1e-9f) n = d * (1.0f / l); else n = invRotate(b.q, {0, 1});
            gap = l - s.radius - radius;
        } else {
            float best = -1e30f;
            int e = 0;
            for (int k = 0; k < s.count; ++k) {
                const float x = s.nx[k] * q.x + s.ny[k] * q.y - s.d[k];
                if (x > best) { best = x; e = k; }
            }
            if (best > radius) return;
            n = {s.nx[e], s.ny[e]};
            gap = best - radius;
            if (best > 0) {  // outside: the nearest feature may be a corner
                const int f = e + 1 < s.count ? e + 1 : 0;
                const Vec2 v1{s.x[e], s.y[e]}, v2{s.x[f], s.y[f]};
                const bool first = dot(q - v1, v2 - v1) <= 0;
                if (first || dot(q - v2, v1 - v2) <= 0) {
                    const Vec2 d = q - (first ? v1 : v2);
                    const float l = length(d);
                    if (l > 1e-9f) { n = d * (1.0f / l); gap = l - radius; }
                }
            }
        }
        if (gap >= 0 || -gap < depth || (-gap == depth && i > found)) return;
        depth = -gap; normal = rotate(b.q, n); body = s.body; found = i;
    };
    const Box2 box{{p.x - radius, p.y - radius}, {p.x + radius, p.y + radius}};
    w.moving.query(box, visit);
    w.still.query(box, visit);
    return found >= 0;
}

float World::pointInverseMass(int body, Vec2 p, Vec2 dir) const {
    if (!d_->valid(body)) return 0;
    const Body& b = d_->bodies[size_t(body)];
    const float rn = cross(p - b.c, dir);
    return b.invMass + b.invI * rn * rn;
}
Vec2 World::pointVelocity(int body, Vec2 p) const {
    if (!d_->valid(body)) return {};
    const Body& b = d_->bodies[size_t(body)];
    return b.v + cross(b.w, p - b.c);
}

// ---------------------------------------------------------------- explanations

std::string World::explainContact(int a, int b) const {
    if (!isAlive(a) || !isAlive(b)) return "one of the bodies does not exist";
    std::string out;
    char buf[320];
    const Data& d = *d_;
    std::vector<int32_t> found;
    for (int32_t e = d.bodies[size_t(a)].contacts; e >= 0;) {
        const Contact& c = d.contacts[size_t(e >> 1)];
        if (((e & 1) ? c.bodyA : c.bodyB) == b && c.count) found.push_back(e >> 1);
        e = (e & 1) ? c.nextB : c.nextA;
    }
    std::sort(found.begin(), found.end(), [&](int32_t x, int32_t y) {
        const Contact &p = d.contacts[size_t(x)], &q = d.contacts[size_t(y)];
        return pairKey(p.shapeA, p.shapeB) < pairKey(q.shapeA, q.shapeB);
    });
    for (int32_t i : found) {
        const Contact& c = d.contacts[size_t(i)];
        const Body &A = d.bodies[size_t(c.bodyA)], &B = d.bodies[size_t(c.bodyB)];
        const Vec2 normal = rotate(A.q, c.n);
        float n = 0, gap = 1e30f;
        for (int k = 0; k < c.count; ++k) {
            n += c.p[k].j;
            gap = minf(gap, dot(normal, (B.c + rotate(B.q, c.p[k].pB)) - (A.c + rotate(A.q, c.p[k].pA))));
        }
        const float t = std::fabs(c.jt), limit = c.friction * n;
        const char* grip = (c.flags & kSensor) ? "sensor, no forces" : (n <= 0 ? "not pressing" : (t >= 0.999f * limit ? "sliding (friction at its limit)" : "holding (friction below its limit)"));
        const bool asleep = A.awake < 0 && B.awake < 0;
        std::snprintf(buf, sizeof buf, "shapes %d and %d: %d point(s), normal (%.3f, %.3f) from body %d to body %d, gap %.4f m, normal impulse %.4g N*s per sub-step, friction impulse %.4g of at most %.4g (mu = %.2f): %s%s\n",
                      c.shapeA, c.shapeB, c.count, double(normal.x), double(normal.y), c.bodyA, c.bodyB, double(gap), double(n), double(t), double(limit), double(c.friction), grip,
                      asleep ? "; both asleep" : "");
        out += buf;
    }
    return out.empty() ? "no contact between these bodies; ask whyNotColliding()" : out;
}

std::string World::whyNotColliding(int a, int b) const {
    if (!isAlive(a) || !isAlive(b)) return "one of the bodies does not exist";
    if (a == b) return "it is the same body";
    const Data& d = *d_;
    const Body& A = d.bodies[size_t(a)];
    const Body& B = d.bodies[size_t(b)];
    if (A.shape < 0 || B.shape < 0) return "one of the bodies has no shapes";
    if (A.type != BodyType::Dynamic && B.type != BodyType::Dynamic) return "neither body is dynamic: static and kinematic bodies do not collide with each other";
    bool filtered = true, joined = false, sensor = false;
    float nearest = 1e30f;
    for (int32_t i = A.shape; i >= 0; i = d.shapes[size_t(i)].next)
        for (int32_t k = B.shape; k >= 0; k = d.shapes[size_t(k)].next) {
            const Shape& x = d.shapes[size_t(i)];
            const Shape& y = d.shapes[size_t(k)];
            const bool same = x.def.group != 0 && x.def.group == y.def.group;
            if (same ? x.def.group < 0 : (!(x.def.category & y.def.mask) || !(y.def.category & x.def.mask))) continue;
            filtered = false;
            if (!d.shouldCollide(i, k)) { joined = true; continue; }
            sensor = sensor || x.sensor || y.sensor;
            LocalManifold m;
            uint32_t cache = 0;
            collide(x, y, invRotate(A.q, B.c - A.c), mulT(A.q, B.q), 1e6f, params.linearSlop, cache, m);
            for (int p = 0; p < m.count; ++p) nearest = minf(nearest, m.s[p]);
        }
    if (filtered) return "collision filter: the category of one does not match the mask of the other";
    if (joined && nearest == 1e30f) return "a joint connects them and its collideConnected is off";
    char buf[200];
    if (nearest > params.speculativeDistance) {
        std::snprintf(buf, sizeof buf, "they are %.4f m apart; contacts start at %.4f m", double(nearest), double(params.speculativeDistance));
        return buf;
    }
    if (sensor) return "one of the shapes is a sensor: it reports overlap but produces no forces";
    std::snprintf(buf, sizeof buf, "they do collide (gap %.4f m); see explainContact()", double(nearest));
    return buf;
}

}  // namespace d3::phys::d2
