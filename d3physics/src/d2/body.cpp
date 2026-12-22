// D3 Physics 2D: bodies and shapes, their boxes, falling asleep and waking up.
#include <algorithm>
#include <cmath>

#include "world_impl.h"

namespace d3::phys::d2 {

using namespace simd;

// ---------------------------------------------------------------- boxes

Box2 World::Data::boxOf(const Shape& s, const Body& b) const {
    if (s.count == 0) {
        const Vec2 p = b.c + rotate(b.q, s.at);
        return {{p.x - s.radius, p.y - s.radius}, {p.x + s.radius, p.y + s.radius}};
    }
    const F4 cc = splat(b.q.c), ss = splat(b.q.s);
    F4 x = load(s.x), y = load(s.y), wx = cc * x - ss * y, wy = ss * x + cc * y;
    F4 lx = wx, hx = wx, ly = wy, hy = wy;
    if (s.count > 4) {
        x = load(s.x + 4); y = load(s.y + 4);
        wx = cc * x - ss * y; wy = ss * x + cc * y;
        lx = min(lx, wx); hx = max(hx, wx); ly = min(ly, wy); hy = max(hy, wy);
    }
    transpose(lx, ly, hx, hy);
    alignas(16) float lo[4], hi[4];
    store(lo, min(min(lx, ly), min(hx, hy)));
    store(hi, max(max(lx, ly), max(hx, hy)));
    return {{b.c.x + lo[0], b.c.y + lo[1]}, {b.c.x + hi[2], b.c.y + hi[3]}};
}

// Makes the box in the tree large enough again: around the shape as it is, with half the distance at
// which contacts begin, and for a fast body along the way of the next step. Returns how far a point
// of the body may move before this must be asked again.
float World::Data::placeBox(int shape, std::vector<int32_t>* out, float dt) {
    Shape& s = shapes[size_t(shape)];
    const Body& b = bodies[size_t(s.body)];
    const bool fast = b.lookAhead > 0;
    const Vec2 way = b.v * dt;
    auto stretch = [](Box2& to, Vec2 d) {
        to.lo += {minf(d.x, 0.0f), minf(d.y, 0.0f)};
        to.hi += {maxf(d.x, 0.0f), maxf(d.y, 0.0f)};
    };
    Box2 box = grown(boxOf(s, b), 0.5f * params->speculativeDistance + (fast ? maxf(b.lookAhead - length(way), 0.0f) : 0.0f));
    const float size = 0.5f * maxf(box.hi.x - box.lo.x, box.hi.y - box.lo.y);
    if (fast) stretch(box, way);
    const float room = b.type == BodyType::Static ? 0.0f : minf(0.1f, 0.2f * b.inner);
    Box2 want = grown(box, room);
    Vec2 ahead = way * kAhead;  // a box longer in the direction of the motion lasts for several steps
    const float l = length(ahead), most = size + 2 * room;
    if (!fast && l > most) ahead = ahead * (most / l);
    stretch(want, ahead);
    const auto around = [](const Box2& x) { return (x.hi.x - x.lo.x) + (x.hi.y - x.lo.y); };
    // a box left over from faster times would only collect pairs
    const bool loose = s.leaf >= 0 && around(s.fat) > 1.25f * around(want);
    if (s.leaf >= 0 && !loose && contains(s.fat, box))
        return minf(minf(box.lo.x - s.fat.lo.x, box.lo.y - s.fat.lo.y), minf(s.fat.hi.x - box.hi.x, s.fat.hi.y - box.hi.y));
    s.fat = want;
    const float left = l > room ? 0.0f : room;  // stretched: look again in the next step
    if (out) { out->push_back(shape); return left; }
    Tree2& tree = b.awake >= 0 ? moving : still;
    if (s.leaf < 0) s.leaf = tree.insert(s.fat, shape); else tree.move(s.leaf, s.fat);
    queueShape(shape);
    return left;
}

void World::Data::placeBoxes(int body, std::vector<int32_t>* out, float dt) {
    Body& b = bodies[size_t(body)];
    b.boxC = b.c;
    b.boxQ = b.q;
    b.slack = 1e30f;
    for (int32_t i = b.shape; i >= 0; i = shapes[size_t(i)].next) b.slack = minf(b.slack, placeBox(i, out, dt));
}

// ---------------------------------------------------------------- shapes

static void place(Shape& s, Vec2 centre) {  // corners and edges seen from the centre of mass
    s.at = s.localCenter - centre;
    for (int i = 0; i < kMaxPolygonVertices; ++i) {
        const Vec2 v = s.localVerts[i < s.count ? i : 0] - centre;
        const Vec2 n = i < s.count ? s.localNormals[i] : Vec2{};
        s.x[i] = v.x; s.y[i] = v.y; s.nx[i] = n.x; s.ny[i] = n.y;
        s.d[i] = i < s.count ? dot(n, v) : 1e30f;
    }
}

int World::Data::newShape(int body, Shape&& from) {
    int id;
    if (!freeShapes.empty()) { id = freeShapes.back(); freeShapes.pop_back(); }
    else { id = int(shapes.size()); shapes.push_back({}); }
    Shape& s = shapes[size_t(id)];
    s = std::move(from);
    s.body = body;
    s.sensor = s.def.sensor;
    Body& b = bodies[size_t(body)];
    if (b.lastShape >= 0) shapes[size_t(b.lastShape)].next = id; else b.shape = id;
    b.lastShape = id;
    if (b.type == BodyType::Dynamic) updateMass(body);
    else {
        place(s, {});
        b.inner = b.shape == id ? 1e30f : b.inner;
        for (int i = 0; i < std::max(1, s.count); ++i) {
            b.inner = minf(b.inner, s.count ? s.d[i] - s.nx[i] * s.at.x - s.ny[i] * s.at.y : s.radius);
            b.outer = maxf(b.outer, s.count ? length(Vec2{s.x[i], s.y[i]}) : length(s.at) + s.radius);
        }
    }
    wakeBody(body);
    if (b.type == BodyType::Static) placeBox(id, nullptr, 0); else placeBoxes(body, nullptr, 0);
    if (b.type != BodyType::Dynamic && !s.sensor) wakeOverlapping(id);
    return id;
}

// Mass, centre of mass and size from the shapes; keeps the body frame where it is.
void World::Data::updateMass(int body) {
    Body& b = bodies[size_t(body)];
    b.mass = b.invMass = b.inertia = b.invI = 0;
    b.localCenter = {};
    b.inner = 1e30f;
    b.outer = 0;
    float m = 0, io = 0;  // io: inertia about the body origin
    Vec2 mc;
    for (int32_t i = b.shape; i >= 0; i = shapes[size_t(i)].next) {
        const Shape& s = shapes[size_t(i)];
        if (s.count == 0) b.inner = minf(b.inner, s.radius);
        for (int k = 0; k < s.count; ++k) b.inner = minf(b.inner, dot(s.localNormals[k], s.localVerts[k] - s.localCenter));
        if (s.sensor || b.type != BodyType::Dynamic) continue;
        const float sm = s.def.density * s.area;
        float own = 0.5f * s.radius * s.radius;  // inertia about its own centroid, per unit mass
        if (s.count) {  // sum over triangles (centroid, v_i, v_i+1)
            float num = 0, den = 0;
            for (int k = 0; k < s.count; ++k) {
                const Vec2 p = s.localVerts[k] - s.localCenter, q = s.localVerts[(k + 1) % s.count] - s.localCenter;
                const float cr = cross(p, q);
                num += cr * (dot(p, p) + dot(p, q) + dot(q, q));
                den += cr;
            }
            own = den > 0 ? num / (6.0f * den) : 0.0f;
        }
        m += sm;
        mc += sm * s.localCenter;
        io += sm * (own + dot(s.localCenter, s.localCenter));
    }
    if (b.type == BodyType::Dynamic) {
        if (!(m > 0)) { m = 1.0f; io = 0; mc = {}; }  // a dynamic body without mass would be unsolvable
        b.mass = m;
        b.invMass = 1.0f / m;
        b.localCenter = mc * b.invMass;
        b.inertia = io - m * dot(b.localCenter, b.localCenter);
        b.invI = (b.inertia > 0 && !b.fixedRotation) ? 1.0f / b.inertia : 0.0f;
    }
    const Vec2 before = b.c;
    b.c = b.origin + rotate(b.q, b.localCenter);
    for (int32_t i = b.shape; i >= 0; i = shapes[size_t(i)].next) {
        Shape& s = shapes[size_t(i)];
        place(s, b.localCenter);
        if (s.count == 0) b.outer = maxf(b.outer, length(s.at) + s.radius);
        for (int k = 0; k < s.count; ++k) b.outer = maxf(b.outer, length(Vec2{s.x[k], s.y[k]}));
    }
    if (before.x == b.c.x && before.y == b.c.y) return;
    // everything that is remembered as seen from the centre of mass moved with it
    restamp(body);
    const Vec2 shift = invRotate(b.q, before - b.c);
    for (int32_t e = b.contacts; e >= 0;) {
        Contact& c = contacts[size_t(e >> 1)];
        for (ManifoldPoint& p : c.p) ((e & 1) ? p.pB : p.pA) += shift;
        c.flags &= ~uint32_t(kKnown);
        e = (e & 1) ? c.nextB : c.nextA;
    }
    for (int32_t e = b.joints; e >= 0;) {
        Joint& j = joints[size_t(e >> 1)];
        ((e & 1) ? j.localB : j.localA) += shift;
        e = (e & 1) ? j.nextB : j.nextA;
    }
}

void World::Data::freeShape(int id) {
    Shape& s = shapes[size_t(id)];
    Body& b = bodies[size_t(s.body)];
    for (int32_t e = b.contacts; e >= 0;) {
        const Contact& c = contacts[size_t(e >> 1)];
        const int ci = e >> 1;
        e = (e & 1) ? c.nextB : c.nextA;
        if (c.shapeA == id || c.shapeB == id) destroyContact(ci, true);
    }
    if (s.queued) seekers.erase(std::find(seekers.begin(), seekers.end(), id));
    if (s.leaf >= 0) (b.awake >= 0 ? moving : still).remove(s.leaf);
    int32_t before = -1;
    for (int32_t i = b.shape; i != id; i = shapes[size_t(i)].next) before = i;
    (before >= 0 ? shapes[size_t(before)].next : b.shape) = s.next;
    if (b.lastShape == id) b.lastShape = before;
    s = Shape{};
    freeShapes.push_back(id);
}

int World::createBody(const BodyDef& def) {
    Data& d = *d_;
    int id;
    if (!d.freeBodies.empty()) { id = d.freeBodies.back(); d.freeBodies.pop_back(); }
    else { id = int(d.bodies.size()); d.bodies.push_back({}); d.stamp.push_back(0); }
    Body& b = d.bodies[size_t(id)];
    const uint32_t gen = b.gen + 1;  // ids are reused: the generation tells a new body from an old one
    b = Body{};
    b.gen = gen;
    b.alive = true;
    b.type = def.type;
    auto ok = [](float v) { return finite(v) ? v : 0.0f; };
    b.origin = b.c = {ok(def.position.x), ok(def.position.y)};
    b.q = makeRot(ok(def.angle));
    if (def.type != BodyType::Static) { b.v = {ok(def.linearVelocity.x), ok(def.linearVelocity.y)}; b.w = ok(def.angularVelocity); }
    b.linearDamping = maxf(ok(def.linearDamping), 0.0f);
    b.angularDamping = maxf(ok(def.angularDamping), 0.0f);
    b.gravityScale = ok(def.gravityScale);
    b.fixedRotation = def.fixedRotation;
    b.allowSleep = def.allowSleep;
    b.bullet = def.bullet;
    ++d.bodyCount;
    d.restamp(id);
    if (b.type == BodyType::Dynamic) ++d.sleepers;  // wakeBody() takes it back
    d.wakeBody(id);
    return id;
}

void World::destroyBody(int body) {
    Data& d = *d_;
    if (!d.valid(body)) return;
    if (d.bodies[size_t(body)].type == BodyType::Dynamic) d.wakeBody(body); else d.wakeTouching(body);
    while (d.bodies[size_t(body)].joints >= 0) d.freeJoint(d.bodies[size_t(body)].joints >> 1);
    while (d.bodies[size_t(body)].shape >= 0) d.freeShape(d.bodies[size_t(body)].shape);
    Body& b = d.bodies[size_t(body)];
    if (b.awake >= 0) {  // the number may be given away at once: take it out of the list now
        const int32_t last = d.awakeBodies.back();
        d.awakeBodies[size_t(b.awake)] = last;
        d.bodies[size_t(last)].awake = b.awake;
        d.awakeBodies.pop_back();
        d.untidyBodies = true;
    }
    b.awake = -1;
    b.alive = false;
    d.freeBodies.push_back(body);
    --d.bodyCount;
}

int World::addCircle(int body, Vec2 localCenter, float radius, const ShapeDef& def) {
    if (!d_->valid(body) || !(radius > 0) || !finite(radius) || !finite(localCenter)) return -1;
    Shape s;
    s.def = def;
    s.radius = radius;
    s.localCenter = localCenter;
    s.area = 3.14159265358979323846f * radius * radius;
    return d_->newShape(body, std::move(s));
}

int World::addPolygon(int body, const Vec2* v, int count, const ShapeDef& def) {
    if (!d_->valid(body) || !v || count < 3 || count > kMaxPolygonVertices) return -1;
    float area2 = 0;
    for (int i = 0; i < count; ++i) {
        const Vec2 a = v[i], b = v[(i + 1) % count], c = v[(i + 2) % count];
        if (!(cross(b - a, c - b) > 0)) return -1;  // not convex / not counter-clockwise
        area2 += cross(a, b);
    }
    if (!(area2 > 0) || !finite(area2)) return -1;
    Shape s;
    s.def = def;
    s.count = count;
    s.area = 0.5f * area2;
    Vec2 cen;
    for (int i = 0; i < count; ++i) {
        const Vec2 a = v[i], b = v[(i + 1) % count];
        s.localVerts[i] = a;
        s.localNormals[i] = normalize(Vec2{b.y - a.y, a.x - b.x});
        cen += (a + b) * cross(a, b);
    }
    s.localCenter = cen * (1.0f / (3.0f * area2));
    return d_->newShape(body, std::move(s));
}

int World::addBox(int body, float hx, float hy, const ShapeDef& def, Vec2 center, float angle) {
    if (!finite(angle)) return -1;
    const Rot q = makeRot(angle);
    Vec2 v[4] = {{-hx, -hy}, {hx, -hy}, {hx, hy}, {-hx, hy}};
    for (Vec2& p : v) p = center + rotate(q, p);
    return addPolygon(body, v, 4, def);
}

void World::removeShape(int shape) {
    if (!d_->validShape(shape)) return;
    const int body = d_->shapes[size_t(shape)].body;
    d_->wakeBody(body);
    d_->freeShape(shape);
    if (d_->bodies[size_t(body)].shape >= 0) d_->updateMass(body);
}

// ---------------------------------------------------------------- sleeping

void World::Data::wakeBody(int body) {
    if (body < 0) return;
    Body& first = bodies[size_t(body)];
    if (first.type == BodyType::Static) return;
    if (first.awake >= 0) { first.sleepTime = 0; return; }
    if (first.type == BodyType::Kinematic && first.v.x == 0 && first.v.y == 0 && first.w == 0) return;
    int32_t at = body;
    do {
        Body& b = bodies[size_t(at)];
        const int32_t next = b.ring;
        b.ring = -1;
        b.sleepTime = 0;
        if (b.type == BodyType::Dynamic) --sleepers;
        untidyBodies = untidyBodies || (!awakeBodies.empty() && awakeBodies.back() > at);
        b.awake = int(awakeBodies.size());
        awakeBodies.push_back(at);
        for (int32_t i = b.shape; i >= 0; i = shapes[size_t(i)].next) {
            Shape& s = shapes[size_t(i)];
            if (s.leaf < 0) continue;
            still.remove(s.leaf);
            s.leaf = moving.insert(s.fat, i);
        }
        for (int32_t e = b.contacts; e >= 0;) {
            listContact(e >> 1);
            const Contact& c = contacts[size_t(e >> 1)];
            e = (e & 1) ? c.nextB : c.nextA;
        }
        at = next;
    } while (at >= 0 && at != body);
}

void World::Data::sleepBody(int body) {
    Body& b = bodies[size_t(body)];
    if (b.awake < 0) return;
    b.awake = -1;
    b.v = {};
    b.w = b.sleepTime = b.lookAhead = 0;
    if (b.type == BodyType::Dynamic) ++sleepers;
    untidyBodies = true;
    for (int32_t i = b.shape; i >= 0; i = shapes[size_t(i)].next) {
        Shape& s = shapes[size_t(i)];
        if (s.leaf < 0) continue;
        moving.remove(s.leaf);
        s.leaf = still.insert(s.fat, i);
    }
    for (int32_t e = b.contacts; e >= 0;) {
        Contact& c = contacts[size_t(e >> 1)];
        if (bodies[size_t((e & 1) ? c.bodyA : c.bodyB)].awake < 0 && (c.flags & kListed)) { c.flags &= ~uint32_t(kListed); untidyContacts = true; }
        e = (e & 1) ? c.nextB : c.nextA;
    }
}

void World::Data::wakeTouching(int body) {
    list.clear();
    for (int32_t e = bodies[size_t(body)].contacts; e >= 0;) {
        const Contact& c = contacts[size_t(e >> 1)];
        if ((c.flags & kTouching) && !(c.flags & kSensor)) list.push_back((e & 1) ? c.bodyA : c.bodyB);
        e = (e & 1) ? c.nextB : c.nextA;
    }
    for (int32_t b : list) wakeBody(b);
}

void World::Data::wakeOverlapping(int shape) {
    const Shape& s = shapes[size_t(shape)];
    list.clear();
    still.query(s.fat, [&](int32_t o) {
        const int32_t b = shapes[size_t(o)].body;
        if (bodies[size_t(b)].type == BodyType::Dynamic) list.push_back(b);
    });
    for (int32_t b : list) wakeBody(b);
}

// Drops what is no longer awake and brings both lists back into order.
void World::Data::tidy() {
    if (untidyBodies) {
        untidyBodies = false;
        size_t n = 0;
        for (int32_t s : awakeBodies) if (bodies[size_t(s)].awake >= 0) awakeBodies[n++] = s;
        awakeBodies.resize(n);
        if (!std::is_sorted(awakeBodies.begin(), awakeBodies.end())) std::sort(awakeBodies.begin(), awakeBodies.end());
        for (size_t i = 0; i < n; ++i) bodies[size_t(awakeBodies[i])].awake = int32_t(i);
    }
    if (untidyContacts || !incoming.empty()) {
        untidyContacts = false;
        auto less = [](const Listed& a, const Listed& b) { return a.key < b.key; };
        std::sort(incoming.begin(), incoming.end(), less);
        merged.clear();
        size_t i = 0;
        auto take = [&](const Listed& l) {
            const Contact& c = contacts[size_t(l.contact)];
            if ((c.flags & kListed) && (merged.empty() || merged.back().contact != l.contact)) merged.push_back(l);
        };
        for (const Listed& l : awakeContacts) {
            while (i < incoming.size() && incoming[i].key < l.key) take(incoming[i++]);
            take(l);
        }
        while (i < incoming.size()) take(incoming[i++]);
        awakeContacts.swap(merged);
        incoming.clear();
        freeContacts.insert(freeContacts.end(), deadContacts.begin(), deadContacts.end());
        deadContacts.clear();
    }
}

void World::Data::updateSleep() {
    const WorldParams& p = *params;
    const int n = int(awakeBodies.size());
    bool any = false;
    for (int i = 0; i < n; ++i) {
        const Body& b = bodies[size_t(awakeBodies[size_t(i)])];
        if (b.type == BodyType::Kinematic) { if (b.v.x == 0 && b.v.y == 0 && b.w == 0) sleepBody(awakeBodies[size_t(i)]); }
        else any = any || b.sleepTime >= p.timeToSleep;
    }
    if (!p.enableSleep || !any) { tidy(); return; }  // nobody is even close: no need to look for islands

    parent.resize(size_t(n));
    for (int i = 0; i < n; ++i) parent[size_t(i)] = i;
    auto find = [&](int i) {
        while (parent[size_t(i)] != i) { parent[size_t(i)] = parent[size_t(parent[size_t(i)])]; i = parent[size_t(i)]; }
        return i;
    };
    auto unite = [&](int a, int b) { a = find(a); b = find(b); if (a < b) parent[size_t(b)] = a; else if (b < a) parent[size_t(a)] = b; };
    marks.assign(size_t(n), 0);  // 1: something here must stay awake
    auto tie = [&](const Body& A, const Body& B) {
        const bool da = A.type == BodyType::Dynamic && A.awake >= 0, db = B.type == BodyType::Dynamic && B.awake >= 0;
        if (da && db) unite(A.awake, B.awake);
        else if (da && B.awake >= 0) marks[size_t(A.awake)] = 1;  // on something that moves by itself
        else if (db && A.awake >= 0) marks[size_t(B.awake)] = 1;
    };
    for (int32_t ci : live) {
        const Contact& c = contacts[size_t(ci)];
        if ((c.flags & kTouching) && !(c.flags & kSensor)) tie(bodies[size_t(c.bodyA)], bodies[size_t(c.bodyB)]);
    }
    if (jointCount)
        for (const Joint& j : joints) if (j.alive && j.a >= 0) tie(bodies[size_t(j.a)], bodies[size_t(j.b)]);
    lastOf.assign(size_t(n), -1);
    for (int i = 0; i < n; ++i) {
        const Body& b = bodies[size_t(awakeBodies[size_t(i)])];
        const int r = find(i);
        if (i == r) ++stats.islands;
        if (marks[size_t(i)] || b.sleepTime < p.timeToSleep) lastOf[size_t(r)] = -2;
    }
    list.clear();
    for (int i = 0; i < n; ++i) {  // the members of an island hold hands in a ring
        const int32_t slot = awakeBodies[size_t(i)];
        if (bodies[size_t(slot)].type != BodyType::Dynamic) continue;
        int32_t& last = lastOf[size_t(find(i))];
        if (last == -2) continue;
        Body& b = bodies[size_t(slot)];
        if (last == -1) b.ring = slot;
        else { b.ring = bodies[size_t(last)].ring; bodies[size_t(last)].ring = slot; }
        last = slot;
        list.push_back(slot);
    }
    for (int32_t s : list) sleepBody(s);
    tidy();
}

}  // namespace d3::phys::d2
