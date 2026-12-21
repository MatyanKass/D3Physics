// D3 Physics 2D rigid bodies: collision, soft-step solver, queries.
// Determinism: fixed iteration order everywhere (indices, sorted keys), no containers
// with address- or hash-dependent order, only det:: math.
#include "d3/physics/d2/world.h"

#include <algorithm>

#include "d3/core/hash.h"

namespace d3::phys::d2 {

namespace {
constexpr float kTwoPi = 6.28318530717958647692f;
inline float maxf(float a, float b) { return a > b ? a : b; }
inline float minf(float a, float b) { return a < b ? a : b; }
inline float clampf(float v, float lo, float hi) { return v < lo ? lo : (v > hi ? hi : v); }
}  // namespace

// ---------------------------------------------------------------- building

int World::createBody(const BodyDef& def) {
    int id;
    if (!freeBodies_.empty()) { id = freeBodies_.back(); freeBodies_.pop_back(); }
    else { id = int(bodies_.size()); bodies_.emplace_back(); }
    if (bodyGen_.size() < bodies_.size()) bodyGen_.resize(bodies_.size(), 0);
    ++bodyGen_[size_t(id)];  // ids are reused: the generation tells a new body from an old one
    Body& b = bodies_[size_t(id)];
    b = Body{};
    b.alive = true;
    b.type = def.type;
    b.origin = def.position;
    b.q = makeRot(def.angle);
    b.c = def.position;
    b.v = def.type == BodyType::Static ? Vec2{} : def.linearVelocity;
    b.w = def.type == BodyType::Static ? 0.0f : def.angularVelocity;
    b.linearDamping = def.linearDamping;
    b.angularDamping = def.angularDamping;
    b.gravityScale = def.gravityScale;
    b.fixedRotation = def.fixedRotation;
    b.allowSleep = def.allowSleep;
    b.bullet = def.bullet;
    ++liveBodies_;
    return id;
}

void World::destroyBody(int body) {
    if (!isAlive(body)) return;
    for (size_t j = 0; j < joints_.size(); ++j)
        if (joints_[j].alive && (joints_[j].bodyA == body || joints_[j].bodyB == body)) destroyJoint(int(j));
    for (const Contact& ct : contacts_) {  // whatever rested on it must notice
        if (ct.bodyA == body) wake(ct.bodyB);
        if (ct.bodyB == body) wake(ct.bodyA);
    }
    Body& b = bodies_[size_t(body)];
    for (int s : b.shapes) { shapes_[size_t(s)].alive = false; freeShapes_.push_back(s); }
    b.shapes.clear();
    b.alive = false;
    freeBodies_.push_back(body);
    --liveBodies_;
    // contacts that mention the dead shapes are dropped by the next findContacts()
    contacts_.erase(std::remove_if(contacts_.begin(), contacts_.end(), [&](const Contact& c) { return c.bodyA == body || c.bodyB == body; }), contacts_.end());
}

void World::updateShape(Shape& s) const {
    const Body& b = bodies_[size_t(s.body)];
    if (s.type == ShapeType::Circle) {
        s.center = b.origin + rotate(b.q, s.localCenter);
        s.lo = {s.center.x - s.radius, s.center.y - s.radius};
        s.hi = {s.center.x + s.radius, s.center.y + s.radius};
    } else {
        s.center = b.origin + rotate(b.q, s.localCenter);
        s.lo = {1e30f, 1e30f};
        s.hi = {-1e30f, -1e30f};
        for (int i = 0; i < s.count; ++i) {
            s.verts[i] = b.origin + rotate(b.q, s.localVerts[i]);
            s.normals[i] = rotate(b.q, s.localNormals[i]);
            s.lo = {minf(s.lo.x, s.verts[i].x), minf(s.lo.y, s.verts[i].y)};
            s.hi = {maxf(s.hi.x, s.verts[i].x), maxf(s.hi.y, s.verts[i].y)};
        }
    }
}

void World::updateBodyMass(int body) {
    wake(body);
    Body& b = bodies_[size_t(body)];
    b.mass = b.invMass = b.inertia = b.invI = 0;
    b.localCenter = {};
    b.extent = 1e30f;
    for (int si : b.shapes) {
        const Shape& s = shapes_[size_t(si)];
        float e = s.radius;
        if (s.type == ShapeType::Polygon) {  // smallest distance from the centroid to an edge
            e = 1e30f;
            for (int i = 0; i < s.count; ++i) e = minf(e, dot(s.localNormals[i], s.localVerts[i] - s.localCenter));
        }
        b.extent = minf(b.extent, e);
    }
    if (b.type != BodyType::Dynamic) { b.c = b.origin; return; }
    float m = 0, io = 0;  // io: inertia about the body origin
    Vec2 mc;
    for (int si : b.shapes) {
        const Shape& s = shapes_[size_t(si)];
        if (s.def.sensor) continue;
        float sm = s.def.density * s.area;
        float si0;  // shape inertia about its own centroid, per unit mass
        if (s.type == ShapeType::Circle) si0 = 0.5f * s.radius * s.radius;
        else {
            // polygon: sum over triangles (centroid, v_i, v_i+1)
            float num = 0, den = 0;
            for (int i = 0; i < s.count; ++i) {
                Vec2 p = s.localVerts[i] - s.localCenter, q = s.localVerts[(i + 1) % s.count] - s.localCenter;
                float cr = cross(p, q);
                num += cr * (dot(p, p) + dot(p, q) + dot(q, q));
                den += cr;
            }
            si0 = den > 0 ? num / (6.0f * den) : 0.0f;
        }
        m += sm;
        mc += sm * s.localCenter;
        io += sm * (si0 + dot(s.localCenter, s.localCenter));
    }
    if (m <= 0) { m = 1.0f; io = 0; }  // a dynamic body without mass would be unsolvable
    b.mass = m;
    b.invMass = 1.0f / m;
    b.localCenter = mc * b.invMass;
    b.inertia = io - m * dot(b.localCenter, b.localCenter);
    b.invI = (b.inertia > 0 && !b.fixedRotation) ? 1.0f / b.inertia : 0.0f;
    b.c = b.origin + rotate(b.q, b.localCenter);
}

int World::addCircle(int body, Vec2 localCenter, float radius, const ShapeDef& def) {
    if (!isAlive(body) || !(radius > 0)) return -1;
    int id;
    if (!freeShapes_.empty()) { id = freeShapes_.back(); freeShapes_.pop_back(); }
    else { id = int(shapes_.size()); shapes_.emplace_back(); }
    Shape& s = shapes_[size_t(id)];
    s = Shape{};
    s.alive = true; s.type = ShapeType::Circle; s.body = body; s.def = def;
    s.radius = radius; s.localCenter = localCenter;
    s.area = 3.14159265358979323846f * radius * radius;
    bodies_[size_t(body)].shapes.push_back(id);
    updateBodyMass(body);
    updateShape(s);
    return id;
}

int World::addPolygon(int body, const Vec2* v, int count, const ShapeDef& def) {
    if (!isAlive(body) || count < 3 || count > kMaxPolygonVertices) return -1;
    float area2 = 0;
    for (int i = 0; i < count; ++i) {
        Vec2 a = v[i], b = v[(i + 1) % count], c = v[(i + 2) % count];
        if (cross(b - a, c - b) <= 0) return -1;  // not convex / not counter-clockwise
        area2 += cross(a, b);
    }
    if (!(area2 > 0)) return -1;
    int id;
    if (!freeShapes_.empty()) { id = freeShapes_.back(); freeShapes_.pop_back(); }
    else { id = int(shapes_.size()); shapes_.emplace_back(); }
    Shape& s = shapes_[size_t(id)];
    s = Shape{};
    s.alive = true; s.type = ShapeType::Polygon; s.body = body; s.def = def;
    s.count = count;
    s.area = 0.5f * area2;
    Vec2 cen;
    for (int i = 0; i < count; ++i) {
        Vec2 a = v[i], b = v[(i + 1) % count];
        s.localVerts[i] = a;
        s.localNormals[i] = normalize(Vec2{b.y - a.y, a.x - b.x});
        cen += (a + b) * cross(a, b);
    }
    s.localCenter = cen * (1.0f / (3.0f * area2));
    bodies_[size_t(body)].shapes.push_back(id);
    updateBodyMass(body);
    updateShape(s);
    return id;
}

int World::addBox(int body, float hx, float hy, const ShapeDef& def, Vec2 center, float angle) {
    Rot q = makeRot(angle);
    Vec2 v[4] = {{-hx, -hy}, {hx, -hy}, {hx, hy}, {-hx, hy}};
    for (Vec2& p : v) p = center + rotate(q, p);
    return addPolygon(body, v, 4, def);
}

int World::createRevoluteJoint(int a, int b, Vec2 anchor) {
    if (!isAlive(a) || !isAlive(b)) return -1;
    int id;
    if (!freeJoints_.empty()) { id = freeJoints_.back(); freeJoints_.pop_back(); }
    else { id = int(joints_.size()); joints_.emplace_back(); }
    Joint& j = joints_[size_t(id)];
    j = Joint{};
    j.alive = true; j.type = 0; j.bodyA = a; j.bodyB = b;
    j.localA = invRotate(bodies_[size_t(a)].q, anchor - bodies_[size_t(a)].c);
    j.localB = invRotate(bodies_[size_t(b)].q, anchor - bodies_[size_t(b)].c);
    const Rot qa = bodies_[size_t(a)].q, qb = bodies_[size_t(b)].q;
    j.ref = {qa.c * qb.c + qa.s * qb.s, qa.c * qb.s - qa.s * qb.c};  // qb * inverse(qa)
    wake(a); wake(b);
    return id;
}

int World::createWeldJoint(int a, int b, Vec2 anchor) {
    int id = createRevoluteJoint(a, b, anchor);
    if (id >= 0) setJointLimits(id, true, 0, 0);
    return id;
}

void World::setJointLimits(int joint, bool enabled, float lower, float upper) {
    Joint& j = joints_[size_t(joint)];
    j.limited = enabled; j.lower = lower; j.upper = upper;
    j.lowerImpulse = j.upperImpulse = 0;
    wake(j.bodyA); wake(j.bodyB);
}
void World::setJointMotor(int joint, bool enabled, float speed, float maxTorque) {
    Joint& j = joints_[size_t(joint)];
    j.motor = enabled; j.motorSpeed = speed; j.maxTorque = maxTorque;
    j.motorImpulse = 0;
    wake(j.bodyA); wake(j.bodyB);
}
float World::relativeAngle(const Joint& j) const {
    const Rot qa = bodies_[size_t(j.bodyA)].q, qb = bodies_[size_t(j.bodyB)].q;
    Rot rel = {qa.c * qb.c + qa.s * qb.s, qa.c * qb.s - qa.s * qb.c};
    // rel * inverse(ref)
    return det::atan2(rel.s * j.ref.c - rel.c * j.ref.s, rel.c * j.ref.c + rel.s * j.ref.s);
}
float World::jointAngle(int joint) const { return relativeAngle(joints_[size_t(joint)]); }

void World::wake(int body) {
    if (!isAlive(body)) return;
    Body& b = bodies_[size_t(body)];
    if (!b.awake) { b.invMass = b.savedInvMass; b.invI = b.savedInvI; }  // movable again
    b.awake = true;
    b.sleepTime = 0;
}
// A sleeping body is immovable for the solver (zero inverse mass) until it is woken.
void World::putToSleep(Body& b) {
    if (!b.awake) return;
    b.savedInvMass = b.invMass; b.savedInvI = b.invI;
    b.invMass = b.invI = 0;
    b.v = {}; b.w = 0;
    b.awake = false;
}
int World::awakeCount() const {
    int n = 0;
    for (const Body& b : bodies_) n += b.alive && b.type == BodyType::Dynamic && b.awake;
    return n;
}

int World::createDistanceJoint(int a, int b, Vec2 pa, Vec2 pb, float len, bool rope) {
    int id = createRevoluteJoint(a, b, pa);
    if (id < 0) return id;
    Joint& j = joints_[size_t(id)];
    j.type = 1;
    j.localB = invRotate(bodies_[size_t(b)].q, pb - bodies_[size_t(b)].c);
    j.length = len >= 0 ? len : length(pb - pa);
    j.rope = rope;
    return id;
}

void World::destroyJoint(int joint) {
    if (joint < 0 || joint >= int(joints_.size()) || !joints_[size_t(joint)].alive) return;
    wake(joints_[size_t(joint)].bodyA); wake(joints_[size_t(joint)].bodyB);
    joints_[size_t(joint)].alive = false;
    freeJoints_.push_back(joint);
}

// ---------------------------------------------------------------- accessors

Vec2 World::position(int b) const { return bodies_[size_t(b)].origin; }
Vec2 World::centerOfMass(int b) const { return bodies_[size_t(b)].c; }
float World::angle(int b) const { return angleOf(bodies_[size_t(b)].q); }
Vec2 World::linearVelocity(int b) const { return bodies_[size_t(b)].v; }
float World::angularVelocity(int b) const { return bodies_[size_t(b)].w; }
float World::mass(int b) const { return bodies_[size_t(b)].mass; }
float World::inertia(int b) const { return bodies_[size_t(b)].inertia; }
Vec2 World::worldPoint(int b, Vec2 local) const { return bodies_[size_t(b)].origin + rotate(bodies_[size_t(b)].q, local); }

void World::setTransform(int body, Vec2 p, float angle) {
    Body& b = bodies_[size_t(body)];
    b.origin = p;
    b.q = makeRot(angle);
    b.c = b.origin + rotate(b.q, b.localCenter);
    for (int s : b.shapes) updateShape(shapes_[size_t(s)]);
    wake(body);
}
void World::setLinearVelocity(int b, Vec2 v) { if (bodies_[size_t(b)].type != BodyType::Static) { bodies_[size_t(b)].v = v; wake(b); } }
void World::setAngularVelocity(int b, float w) { if (bodies_[size_t(b)].type != BodyType::Static) { bodies_[size_t(b)].w = w; wake(b); } }
void World::applyForce(int body, Vec2 f, Vec2 p) {
    wake(body);
    Body& b = bodies_[size_t(body)];
    b.force += f;
    b.torque += cross(p - b.c, f);
}
void World::applyForceToCenter(int b, Vec2 f) { wake(b); bodies_[size_t(b)].force += f; }
void World::applyTorque(int b, float t) { wake(b); bodies_[size_t(b)].torque += t; }
void World::applyImpulse(int body, Vec2 imp, Vec2 p) {
    wake(body);
    Body& b = bodies_[size_t(body)];
    b.v += b.invMass * imp;
    b.w += b.invI * cross(p - b.c, imp);
}

float World::kineticEnergy() const {
    double e = 0;
    for (const Body& b : bodies_)
        if (b.alive && b.type == BodyType::Dynamic) e += 0.5 * double(b.mass) * double(dot(b.v, b.v)) + 0.5 * double(b.inertia) * double(b.w) * double(b.w);
    return float(e);
}
float World::potentialEnergy() const {
    double e = 0;
    for (const Body& b : bodies_)
        if (b.alive && b.type == BodyType::Dynamic) e -= double(b.mass) * double(b.gravityScale) * double(dot(params.gravity, b.c));
    return float(e);
}
Vec2 World::linearMomentum() const {
    Vec2 p;
    for (const Body& b : bodies_)
        if (b.alive && b.type == BodyType::Dynamic) p += b.mass * b.v;
    return p;
}
float World::angularMomentum(Vec2 about) const {
    double l = 0;
    for (const Body& b : bodies_)
        if (b.alive && b.type == BodyType::Dynamic) l += double(b.inertia) * double(b.w) + double(b.mass) * double(cross(b.c - about, b.v));
    return float(l);
}

// ---------------------------------------------------------------- collision

// Normal points from a to b. margin: how far apart shapes may be and still get a contact.
bool World::collide(const Shape& a, const Shape& b, Contact& c, float margin) const {
    c.count = 0;
    if (a.type == ShapeType::Circle && b.type == ShapeType::Circle) {
        Vec2 d = b.center - a.center;
        float dist = length(d), sep = dist - a.radius - b.radius;
        if (sep > margin) return false;
        Vec2 n = dist > 1e-9f ? d * (1.0f / dist) : Vec2{0, 1};
        c.normal = n;
        c.count = 1;
        c.p[0].point = a.center + n * (a.radius + 0.5f * sep);
        c.p[0].separation = sep;
        c.p[0].id = 0;
        return true;
    }
    if (a.type != b.type) {
        const Shape& poly = a.type == ShapeType::Polygon ? a : b;
        const Shape& circ = a.type == ShapeType::Polygon ? b : a;
        float best = -1e30f;
        int edge = 0;
        for (int i = 0; i < poly.count; ++i) {
            float s = dot(poly.normals[i], circ.center - poly.verts[i]);
            if (s > best) { best = s; edge = i; }
        }
        if (best - circ.radius > margin) return false;
        Vec2 v1 = poly.verts[edge], v2 = poly.verts[(edge + 1) % poly.count];
        Vec2 n, closest;
        float sep;
        float u1 = dot(circ.center - v1, v2 - v1), u2 = dot(circ.center - v2, v1 - v2);
        if (best > 1e-6f && u1 <= 0) { closest = v1; Vec2 d = circ.center - v1; float l = length(d); n = d * (1.0f / l); sep = l - circ.radius; }
        else if (best > 1e-6f && u2 <= 0) { closest = v2; Vec2 d = circ.center - v2; float l = length(d); n = d * (1.0f / l); sep = l - circ.radius; }
        else { n = poly.normals[edge]; closest = circ.center - n * best; sep = best - circ.radius; }
        if (sep > margin) return false;
        Vec2 mid = closest + n * (0.5f * sep);
        c.normal = a.type == ShapeType::Polygon ? n : -n;
        c.count = 1;
        c.p[0].point = mid;
        c.p[0].separation = sep;
        c.p[0].id = uint32_t(edge);
        return true;
    }
    // polygon - polygon: separating axis, then clip the incident edge against the reference edge
    auto maxSeparation = [](const Shape& p, const Shape& q, int& edge) {
        float best = -1e30f;
        for (int i = 0; i < p.count; ++i) {
            float lo = 1e30f;
            for (int j = 0; j < q.count; ++j) lo = minf(lo, dot(p.normals[i], q.verts[j] - p.verts[i]));
            if (lo > best) { best = lo; edge = i; }
        }
        return best;
    };
    int ea = 0, eb = 0;
    float sa = maxSeparation(a, b, ea);
    if (sa > margin) return false;
    float sb = maxSeparation(b, a, eb);
    if (sb > margin) return false;
    bool flip = sb > sa + 0.1f * params.linearSlop;  // prefer a as reference: keeps the choice stable frame to frame
    const Shape& ref = flip ? b : a;
    const Shape& inc = flip ? a : b;
    int re = flip ? eb : ea;
    Vec2 n = ref.normals[re];
    int ie = 0;
    float lowest = 1e30f;
    for (int i = 0; i < inc.count; ++i) {
        float d = dot(n, inc.normals[i]);
        if (d < lowest) { lowest = d; ie = i; }
    }
    Vec2 p[2] = {inc.verts[ie], inc.verts[(ie + 1) % inc.count]};
    uint32_t ids[2] = {uint32_t(ie), uint32_t((ie + 1) % inc.count)};
    Vec2 v1 = ref.verts[re], v2 = ref.verts[(re + 1) % ref.count];
    Vec2 t = normalize(v2 - v1);
    // keep the part of the incident edge between the two side planes of the reference edge
    float lo = dot(t, v1), hi = dot(t, v2);
    float d0 = dot(t, p[0]), d1 = dot(t, p[1]);
    for (int k = 0; k < 2; ++k) {
        float dk = k == 0 ? d0 : d1, dother = k == 0 ? d1 : d0;
        Vec2 other = p[1 - k];
        if (dk < lo && dother > dk) { p[k] = p[k] + (other - p[k]) * ((lo - dk) / (dother - dk)); ids[k] |= 0x100u << k; }
        else if (dk > hi && dother < dk) { p[k] = p[k] + (other - p[k]) * ((hi - dk) / (dother - dk)); ids[k] |= 0x400u << k; }
    }
    if ((d0 < lo && d1 < lo) || (d0 > hi && d1 > hi)) return false;
    c.normal = flip ? -n : n;
    for (int k = 0; k < 2; ++k) {
        float sep = dot(n, p[k] - v1);
        if (sep > margin) continue;
        ManifoldPoint& mp = c.p[c.count++];
        mp.point = p[k] - n * (0.5f * sep);
        mp.separation = sep;
        mp.id = ids[k] | (uint32_t(re) << 16) | (flip ? 0x80000000u : 0u);
    }
    return c.count > 0;
}

void World::findContacts() {
    const float base = params.speculativeDistance;
    order_.clear();
    for (size_t i = 0; i < shapes_.size(); ++i) {
        if (!shapes_[i].alive) continue;
        updateShape(shapes_[i]);
        order_.push_back(int(i));
    }
    // sort-and-sweep along x; ties broken by index so the order is fully defined
    std::sort(order_.begin(), order_.end(), [&](int x, int y) {
        float ax = shapes_[size_t(x)].lo.x - bodies_[size_t(shapes_[size_t(x)].body)].lookAhead;
        float bx = shapes_[size_t(y)].lo.x - bodies_[size_t(shapes_[size_t(y)].body)].lookAhead;
        return ax < bx || (ax == bx && x < y);
    });
    scratch_.clear();
    for (size_t i = 0; i < order_.size(); ++i) {
        const Shape& a = shapes_[size_t(order_[i])];
        const Body& ba = bodies_[size_t(a.body)];
        for (size_t j = i + 1; j < order_.size(); ++j) {
            const Shape& b = shapes_[size_t(order_[j])];
            const Body& bb = bodies_[size_t(b.body)];
            float margin = base + ba.lookAhead + bb.lookAhead;
            if (b.lo.x - bb.lookAhead > a.hi.x + base + ba.lookAhead) break;
            if (b.lo.x > a.hi.x + margin || a.lo.x > b.hi.x + margin) continue;
            if (b.lo.y > a.hi.y + margin || a.lo.y > b.hi.y + margin) continue;
            if (a.body == b.body) continue;
            if (ba.type != BodyType::Dynamic && bb.type != BodyType::Dynamic) continue;
            if (!(a.def.category & b.def.mask) || !(b.def.category & a.def.mask)) continue;
            int sa = order_[i], sb = order_[j];
            if (sa > sb) std::swap(sa, sb);
            Contact c;
            c.key = (uint64_t(uint32_t(sa)) << 32) | uint32_t(sb);
            c.shapeA = sa; c.shapeB = sb;
            scratch_.push_back(c);
        }
    }
    std::sort(scratch_.begin(), scratch_.end(), [](const Contact& x, const Contact& y) { return x.key < y.key; });
    // narrow phase + carry impulses over from the previous step (both lists are sorted by key)
    size_t old = 0, out = 0;
    for (size_t i = 0; i < scratch_.size(); ++i) {
        Contact c = scratch_[i];
        const Shape& a = shapes_[size_t(c.shapeA)];
        const Shape& b = shapes_[size_t(c.shapeB)];
        while (old < contacts_.size() && contacts_[old].key < c.key) ++old;
        const Contact* prev = (old < contacts_.size() && contacts_[old].key == c.key) ? &contacts_[old] : nullptr;
        const Body& ba = bodies_[size_t(a.body)];
        const Body& bb = bodies_[size_t(b.body)];
        // nothing moved: keep the contact exactly as it was when the bodies fell asleep
        if (prev && !ba.awake && !bb.awake) { scratch_[out++] = *prev; continue; }
        if (!collide(a, b, c, base + ba.lookAhead + bb.lookAhead)) continue;
        c.bodyA = a.body; c.bodyB = b.body;
        c.friction = std::sqrt(a.def.friction * b.def.friction);
        c.restitution = maxf(a.def.restitution, b.def.restitution);
        c.sensor = a.def.sensor || b.def.sensor;
        if (prev) {
            c.wasTouching = prev->touching;
            for (int k = 0; k < c.count; ++k)
                for (int m = 0; m < prev->count; ++m)
                    if (prev->p[m].id == c.p[k].id) { c.p[k].normalImpulse = prev->p[m].normalImpulse; c.p[k].tangentImpulse = prev->p[m].tangentImpulse; }
        }
        scratch_[out++] = c;
    }
    scratch_.resize(out);
    contacts_.swap(scratch_);
    // a moving body that reaches a sleeping one wakes it (and that one its neighbours:
    // repeated until nothing new wakes, so a whole resting pile reacts within this step)
    for (bool again = true; again;) {
        again = false;
        for (const Contact& c : contacts_) {
            if (c.sensor) continue;
            Body& A = bodies_[size_t(c.bodyA)];
            Body& B = bodies_[size_t(c.bodyB)];
            bool movingA = A.awake && A.type != BodyType::Static, movingB = B.awake && B.type != BodyType::Static;
            bool close = false;
            for (int k = 0; k < c.count; ++k) close = close || c.p[k].separation < 2.0f * params.linearSlop + 0.01f;
            if (!close) continue;
            if (movingA && !B.awake && B.type == BodyType::Dynamic && (A.type == BodyType::Kinematic || A.sleepTime == 0)) { wake(c.bodyB); again = true; }
            if (movingB && !A.awake && A.type == BodyType::Dynamic && (B.type == BodyType::Kinematic || B.sleepTime == 0)) { wake(c.bodyA); again = true; }
        }
    }
}

// ---------------------------------------------------------------- solver

World::Soft World::makeSoft(float hertz, float zeta, float h) {
    if (hertz <= 0) return {0, 1, 0};
    float omega = kTwoPi * hertz;
    float a1 = 2.0f * zeta + h * omega, a2 = h * omega * a1, a3 = 1.0f / (1.0f + a2);
    return {omega / a1, a2 * a3, a3};
}

void World::prepareContacts() {
    for (Contact& c : contacts_) {
        if (c.sensor) continue;
        const Body& A = bodies_[size_t(c.bodyA)];
        const Body& B = bodies_[size_t(c.bodyB)];
        if (!A.awake && !B.awake) continue;
        Vec2 n = c.normal, t = Vec2{n.y, -n.x};
        for (int k = 0; k < c.count; ++k) {
            ManifoldPoint& p = c.p[k];
            p.rA = p.point - A.c;
            p.rB = p.point - B.c;
            p.localA = invRotate(A.q, p.rA);
            p.localB = invRotate(B.q, p.rB);
            float rnA = cross(p.rA, n), rnB = cross(p.rB, n), rtA = cross(p.rA, t), rtB = cross(p.rB, t);
            float kn = A.invMass + B.invMass + A.invI * rnA * rnA + B.invI * rnB * rnB;
            float kt = A.invMass + B.invMass + A.invI * rtA * rtA + B.invI * rtB * rtB;
            p.normalMass = kn > 0 ? 1.0f / kn : 0.0f;
            p.tangentMass = kt > 0 ? 1.0f / kt : 0.0f;
            p.relativeVelocity = dot(n, (B.v + cross(B.w, p.rB)) - (A.v + cross(A.w, p.rA)));
            p.maxNormalImpulse = 0;
            p.totalNormalImpulse = 0;
        }
    }
    for (Joint& j : joints_) {
        if (!j.alive) continue;
        j.rA = rotate(bodies_[size_t(j.bodyA)].q, j.localA);
        j.rB = rotate(bodies_[size_t(j.bodyB)].q, j.localB);
    }
}

void World::warmStart() {
    for (Joint& j : joints_) {
        if (!j.alive) continue;
        Body& A = bodies_[size_t(j.bodyA)];
        Body& B = bodies_[size_t(j.bodyB)];
        // Arms are recomputed every sub-step. Reusing the arms from the start of the step
        // applies the stored impulse at a slightly rotated lever and pumps energy into
        // anything that swings (a pendulum gained ~4 % per quarter swing).
        Vec2 rA = rotate(A.q, j.localA), rB = rotate(B.q, j.localB);
        Vec2 P = j.impulse;
        if (j.type == 1) P = normalize((B.c + rB) - (A.c + rA)) * j.impulse.x;
        float axial = j.motorImpulse + j.lowerImpulse - j.upperImpulse;
        A.v -= A.invMass * P; A.w -= A.invI * (cross(rA, P) + axial);
        B.v += B.invMass * P; B.w += B.invI * (cross(rB, P) + axial);
    }
    for (Contact& c : contacts_) {
        if (c.sensor) continue;
        Body& A = bodies_[size_t(c.bodyA)];
        Body& B = bodies_[size_t(c.bodyB)];
        if (!A.awake && !B.awake) continue;
        Vec2 n = c.normal, t = Vec2{n.y, -n.x};
        for (int k = 0; k < c.count; ++k) {
            ManifoldPoint& p = c.p[k];
            Vec2 P = n * p.normalImpulse + t * p.tangentImpulse;
            p.totalNormalImpulse += p.normalImpulse;
            A.v -= A.invMass * P; A.w -= A.invI * cross(p.rA, P);
            B.v += B.invMass * P; B.w += B.invI * cross(p.rB, P);
        }
    }
}

void World::solveJoints(float h, bool useBias, Soft soft) {
    for (Joint& j : joints_) {
        if (!j.alive) continue;
        Body& A = bodies_[size_t(j.bodyA)];
        Body& B = bodies_[size_t(j.bodyB)];
        if (!A.awake && !B.awake) continue;
        Vec2 rA = rotate(A.q, j.localA), rB = rotate(B.q, j.localB);  // current arms: joints must not drift
        Vec2 sepv = (B.c + rB) - (A.c + rA);
        Vec2 cdot = (B.v + cross(B.w, rB)) - (A.v + cross(A.w, rA));
        float mA = A.invMass, mB = B.invMass, iA = A.invI, iB = B.invI;
        if (j.type == 0 && (j.motor || j.limited) && iA + iB > 0) {
            float axialMass = 1.0f / (iA + iB);
            if (j.motor) {
                float imp = -axialMass * (B.w - A.w - j.motorSpeed), lim = j.maxTorque * h;
                float acc = clampf(j.motorImpulse + imp, -lim, lim);
                imp = acc - j.motorImpulse;
                j.motorImpulse = acc;
                A.w -= iA * imp; B.w += iB * imp;
            }
            if (j.limited) {
                float angle = relativeAngle(j);
                for (int side = 0; side < 2; ++side) {  // 0: lower stop, 1: upper stop
                    float C = side == 0 ? angle - j.lower : j.upper - angle;
                    float bias = 0, ms = 1, is = 0;
                    if (C > 0) bias = C / h;  // not at the stop yet: may close exactly the gap
                    else if (useBias) { bias = soft.biasRate * C; ms = soft.massScale; is = soft.impulseScale; }
                    float& accRef = side == 0 ? j.lowerImpulse : j.upperImpulse;
                    float cdotA = side == 0 ? B.w - A.w : A.w - B.w;
                    float imp = -axialMass * ms * (cdotA + bias) - is * accRef;
                    float acc = maxf(accRef + imp, 0.0f);
                    imp = acc - accRef;
                    accRef = acc;
                    if (side == 1) imp = -imp;
                    A.w -= iA * imp; B.w += iB * imp;
                }
            }
        }
        if (j.type == 0) {
            Vec2 bias;
            float ms = 1, is = 0;
            if (useBias) { bias = sepv * soft.biasRate; ms = soft.massScale; is = soft.impulseScale; }
            float k11 = mA + mB + iA * rA.y * rA.y + iB * rB.y * rB.y;
            float k12 = -iA * rA.x * rA.y - iB * rB.x * rB.y;
            float k22 = mA + mB + iA * rA.x * rA.x + iB * rB.x * rB.x;
            float det = k11 * k22 - k12 * k12;
            if (det == 0) continue;
            Vec2 rhs = cdot + bias;
            Vec2 sol = {(k22 * rhs.x - k12 * rhs.y) / det, (k11 * rhs.y - k12 * rhs.x) / det};
            Vec2 imp = {-ms * sol.x - is * j.impulse.x, -ms * sol.y - is * j.impulse.y};
            j.impulse += imp;
            A.v -= mA * imp; A.w -= iA * cross(rA, imp);
            B.v += mB * imp; B.w += iB * cross(rB, imp);
        } else {
            float len = length(sepv);
            if (len < 1e-9f) continue;
            Vec2 d = sepv * (1.0f / len);
            float C = len - j.length;
            if (j.rope && C < 0 && j.impulse.x == 0) continue;  // slack rope
            float bias = 0, ms = 1, is = 0;
            if (useBias) { bias = C * soft.biasRate; ms = soft.massScale; is = soft.impulseScale; }
            float crA = cross(rA, d), crB = cross(rB, d);
            float k = mA + mB + iA * crA * crA + iB * crB * crB;
            if (k == 0) continue;
            float imp = -ms * (dot(cdot, d) + bias) / k - is * j.impulse.x;
            float acc = j.impulse.x + imp;
            if (j.rope && acc > 0) acc = 0;  // a rope only pulls
            imp = acc - j.impulse.x;
            j.impulse.x = acc;
            Vec2 P = d * imp;
            A.v -= mA * P; A.w -= iA * cross(rA, P);
            B.v += mB * P; B.w += iB * cross(rB, P);
        }
    }
}

void World::solveContacts(float invH, bool useBias, Soft soft, Soft staticSoft) {
    for (Contact& c : contacts_) {
        if (c.sensor) continue;
        Body& A = bodies_[size_t(c.bodyA)];
        Body& B = bodies_[size_t(c.bodyB)];
        if (!A.awake && !B.awake) continue;
        Vec2 n = c.normal, t = Vec2{n.y, -n.x};
        Soft s = (A.invMass == 0 || B.invMass == 0) ? staticSoft : soft;
        for (int k = 0; k < c.count; ++k) {
            ManifoldPoint& p = c.p[k];
            // current separation from the moved bodies
            Vec2 d = (B.c + rotate(B.q, p.localB)) - (A.c + rotate(A.q, p.localA));
            float sep = dot(d, n) + p.separation;
            float bias = 0, ms = 1, is = 0;
            if (sep > 0) bias = sep * invH;  // speculative: allow closing exactly the gap
            else if (useBias) {
                bias = maxf(s.biasRate * minf(sep + params.linearSlop, 0.0f), -params.contactPushout);
                ms = s.massScale; is = s.impulseScale;
            }
            Vec2 dv = (B.v + cross(B.w, p.rB)) - (A.v + cross(A.w, p.rA));
            float imp = -p.normalMass * ms * (dot(dv, n) + bias) - is * p.normalImpulse;
            float acc = maxf(p.normalImpulse + imp, 0.0f);
            imp = acc - p.normalImpulse;
            p.normalImpulse = acc;
            p.maxNormalImpulse = maxf(p.maxNormalImpulse, acc);
            p.totalNormalImpulse += imp;
            Vec2 P = n * imp;
            A.v -= A.invMass * P; A.w -= A.invI * cross(p.rA, P);
            B.v += B.invMass * P; B.w += B.invI * cross(p.rB, P);
        }
        for (int k = 0; k < c.count; ++k) {  // friction after the normal: its limit uses the impulse just computed, so sliding friction is exactly mu * N
            ManifoldPoint& p = c.p[k];
            Vec2 dv = (B.v + cross(B.w, p.rB)) - (A.v + cross(A.w, p.rA));
            float imp = -p.tangentMass * dot(dv, t);
            float lim = c.friction * p.normalImpulse;
            float acc = clampf(p.tangentImpulse + imp, -lim, lim);
            imp = acc - p.tangentImpulse;
            p.tangentImpulse = acc;
            Vec2 P = t * imp;
            A.v -= A.invMass * P; A.w -= A.invI * cross(p.rA, P);
            B.v += B.invMass * P; B.w += B.invI * cross(p.rB, P);
        }
    }
}

void World::applyRestitution() {
    for (Contact& c : contacts_) {
        if (c.sensor || c.restitution == 0) continue;
        Body& A = bodies_[size_t(c.bodyA)];
        Body& B = bodies_[size_t(c.bodyB)];
        if (!A.awake && !B.awake) continue;
        Vec2 n = c.normal;
        for (int k = 0; k < c.count; ++k) {
            ManifoldPoint& p = c.p[k];
            if (p.relativeVelocity > -params.restitutionThreshold || p.maxNormalImpulse == 0) continue;
            Vec2 dv = (B.v + cross(B.w, p.rB)) - (A.v + cross(A.w, p.rA));
            float imp = -p.normalMass * (dot(dv, n) + c.restitution * p.relativeVelocity);
            float acc = maxf(p.normalImpulse + imp, 0.0f);
            imp = acc - p.normalImpulse;
            p.normalImpulse = acc;
            p.totalNormalImpulse += imp;
            Vec2 P = n * imp;
            A.v -= A.invMass * P; A.w -= A.invI * cross(p.rA, P);
            B.v += B.invMass * P; B.w += B.invI * cross(p.rB, P);
        }
    }
}

void World::collectEvents() {
    events_.clear();
    touching_ = 0;
    for (Contact& c : contacts_) {
        float total = 0, approach = 0;
        bool touch = false;
        for (int k = 0; k < c.count; ++k) {
            total += c.p[k].totalNormalImpulse;
            approach = maxf(approach, -c.p[k].relativeVelocity);
            touch = touch || c.p[k].maxNormalImpulse > 0 || (c.sensor && c.p[k].separation <= 0);
        }
        const bool resting = !bodies_[size_t(c.bodyA)].awake && !bodies_[size_t(c.bodyB)].awake;
        if (resting) { if (c.touching) ++touching_; continue; }  // asleep: still touching, nothing new to report
        c.touching = touch;
        if (!touch) continue;
        ++touching_;
        const Body& A = bodies_[size_t(c.bodyA)];
        const Body& B = bodies_[size_t(c.bodyB)];
        ContactEvent e;
        e.shapeA = c.shapeA; e.shapeB = c.shapeB; e.bodyA = c.bodyA; e.bodyB = c.bodyB;
        e.normal = c.normal;
        e.point = c.count == 2 ? (c.p[0].point + c.p[1].point) * 0.5f : c.p[0].point;
        Vec2 dv = (B.v + cross(B.w, e.point - B.c)) - (A.v + cross(A.w, e.point - A.c));
        e.tangentSpeed = std::fabs(cross(c.normal, dv));
        e.approachSpeed = approach;
        e.normalImpulse = total;
        e.began = !c.wasTouching;
        e.sensor = c.sensor;
        events_.push_back(e);
    }
}

void World::updateSleep(float dt) {
    if (!params.enableSleep) {
        for (size_t i = 0; i < bodies_.size(); ++i)
            if (bodies_[i].alive && !bodies_[i].awake) wake(int(i));
        return;
    }
    // islands: bodies tied together by touching contacts or joints sleep and wake together
    island_.resize(bodies_.size());
    for (size_t i = 0; i < bodies_.size(); ++i) island_[i] = int(i);
    auto find = [&](int x) {
        while (island_[size_t(x)] != x) { island_[size_t(x)] = island_[size_t(island_[size_t(x)])]; x = island_[size_t(x)]; }
        return x;
    };
    auto unite = [&](int a, int b) {
        if (bodies_[size_t(a)].type != BodyType::Dynamic || bodies_[size_t(b)].type != BodyType::Dynamic) return;
        int ra = find(a), rb = find(b);
        if (ra != rb) island_[size_t(ra > rb ? ra : rb)] = ra < rb ? ra : rb;  // smaller index is the root: order-independent
    };
    for (const Contact& c : contacts_)
        if (c.touching && !c.sensor) unite(c.bodyA, c.bodyB);
    for (const Joint& j : joints_)
        if (j.alive) unite(j.bodyA, j.bodyB);
    const float lin2 = params.sleepLinear * params.sleepLinear, ang2 = params.sleepAngular * params.sleepAngular;
    // pass 1: every body's own stillness timer; the island's timer is the smallest of them
    for (Body& b : bodies_) {
        if (!b.alive || b.type != BodyType::Dynamic || !b.awake) continue;
        if (!b.allowSleep || dot(b.v, b.v) > lin2 || b.w * b.w > ang2) b.sleepTime = 0;
        else b.sleepTime += dt;
    }
    std::vector<float>& least = sleepScratch_;
    least.assign(bodies_.size(), 1e30f);
    for (size_t i = 0; i < bodies_.size(); ++i) {
        const Body& b = bodies_[i];
        if (!b.alive || b.type != BodyType::Dynamic) continue;
        int r = find(int(i));
        float t = b.awake ? b.sleepTime : 1e30f;
        if (t < least[size_t(r)]) least[size_t(r)] = t;
    }
    // touching a moving kinematic body keeps an island awake
    for (const Contact& c : contacts_) {
        if (!c.touching) continue;
        for (int side = 0; side < 2; ++side) {
            const Body& k = bodies_[size_t(side == 0 ? c.bodyA : c.bodyB)];
            int other = side == 0 ? c.bodyB : c.bodyA;
            if (k.type == BodyType::Kinematic && (dot(k.v, k.v) > 0 || k.w != 0) && bodies_[size_t(other)].type == BodyType::Dynamic) least[size_t(find(other))] = 0;
        }
    }
    for (size_t i = 0; i < bodies_.size(); ++i) {
        Body& b = bodies_[i];
        if (!b.alive || b.type != BodyType::Dynamic || !b.awake) continue;
        if (least[size_t(find(int(i)))] >= params.timeToSleep) putToSleep(b);
    }
}

void World::step(float dt) {
    if (!(dt > 0)) return;
    // fast bodies look ahead along their path so that contacts exist before they arrive
    for (Body& b : bodies_) {
        b.lookAhead = 0;
        if (!b.alive || b.type == BodyType::Static || !params.continuous) continue;
        float travel = length(b.v) * dt + std::fabs(b.w) * dt * b.extent;
        if (b.bullet || travel > params.fastFraction * b.extent) b.lookAhead = travel;
    }
    findContacts();
    prepareContacts();
    int n = std::max(params.substeps, 1);
    float h = dt / float(n), invH = 1.0f / h;
    float hertz = minf(params.contactHertz, 0.25f * invH);
    Soft soft = makeSoft(hertz, params.contactDampingRatio, h);
    Soft staticSoft = makeSoft(2.0f * hertz, params.contactDampingRatio, h);
    Soft jointSoft = makeSoft(minf(params.jointHertz, 0.25f * invH), params.jointDampingRatio, h);
    for (int sub = 0; sub < n; ++sub) {
        for (Body& b : bodies_) {
            if (!b.alive || b.type != BodyType::Dynamic || !b.awake) continue;
            b.v += h * (params.gravity * b.gravityScale + b.invMass * b.force);
            b.w += h * b.invI * b.torque;
            b.v = b.v * (1.0f / (1.0f + h * b.linearDamping));
            b.w *= 1.0f / (1.0f + h * b.angularDamping);
        }
        warmStart();
        solveJoints(h, true, jointSoft);
        solveContacts(invH, true, soft, staticSoft);
        for (Body& b : bodies_) {
            if (!b.alive || b.type == BodyType::Static || !b.awake) continue;
            b.c += h * b.v;
            b.q = integrate(b.q, h * b.w);
        }
        solveJoints(h, false, jointSoft);
        solveContacts(invH, false, soft, staticSoft);
    }
    applyRestitution();
    for (Body& b : bodies_) {
        if (!b.alive) continue;
        if (b.awake) b.origin = b.c - rotate(b.q, b.localCenter);
        b.force = {};
        b.torque = 0;
    }
    collectEvents();
    updateSleep(dt);
    for (int s : order_) updateShape(shapes_[size_t(s)]);
    time_ += dt;
}

// ---------------------------------------------------------------- queries

RayHit World::raycast(Vec2 o, Vec2 d, uint32_t mask) const {
    RayHit best;
    for (size_t i = 0; i < shapes_.size(); ++i) {
        const Shape& s = shapes_[i];
        if (!s.alive || s.def.sensor || !(s.def.category & mask)) continue;  // sensors do not stop rays
        if (s.type == ShapeType::Circle) {
            Vec2 m = o - s.center;
            float a = dot(d, d), b = dot(m, d), c = dot(m, m) - s.radius * s.radius;
            if (a == 0 || c < 0) continue;  // a ray that starts inside does not hit from inside
            float disc = b * b - a * c;
            if (disc < 0) continue;
            float t = (-b - std::sqrt(disc)) / a;
            if (t < 0 || t >= best.fraction) continue;
            best.hit = true; best.fraction = t; best.shape = int(i); best.body = s.body;
            best.point = o + d * t;
            best.normal = normalize(best.point - s.center);
        } else {
            float lo = 0, hi = best.fraction;
            int edge = -1;
            bool miss = false;
            for (int k = 0; k < s.count && !miss; ++k) {
                float num = dot(s.normals[k], s.verts[k] - o), den = dot(s.normals[k], d);
                if (den == 0) { if (num < 0) miss = true; }
                else if (den < 0) { float t = num / den; if (t > lo) { lo = t; edge = k; } }
                else { float t = num / den; if (t < hi) hi = t; }
                if (hi < lo) miss = true;
            }
            if (miss || edge < 0) continue;
            best.hit = true; best.fraction = lo; best.shape = int(i); best.body = s.body;
            best.point = o + d * lo;
            best.normal = s.normals[edge];
        }
    }
    return best;
}

std::vector<TouchingPair> World::touchingPairs() const {
    std::vector<TouchingPair> out;
    for (const Contact& c : contacts_)
        if (c.touching) out.push_back({c.shapeA, c.shapeB, c.sensor});
    return out;  // contacts are kept sorted by shape pair: a fixed order
}

int World::overlapPoint(Vec2 p, uint32_t mask) const {
    for (size_t i = 0; i < shapes_.size(); ++i) {
        const Shape& s = shapes_[i];
        if (!s.alive || !(s.def.category & mask)) continue;
        if (p.x < s.lo.x || p.x > s.hi.x || p.y < s.lo.y || p.y > s.hi.y) continue;
        if (s.type == ShapeType::Circle) {
            if (lengthSq(p - s.center) <= s.radius * s.radius) return int(i);
        } else {
            bool in = true;
            for (int k = 0; k < s.count && in; ++k) in = dot(s.normals[k], p - s.verts[k]) <= 0;
            if (in) return int(i);
        }
    }
    return -1;
}

bool World::shapeContains(int shape, Vec2 p) const {
    const Shape& s = shapes_[size_t(shape)];
    if (!s.alive) return false;
    if (s.type == ShapeType::Circle) return lengthSq(p - s.center) <= s.radius * s.radius;
    for (int k = 0; k < s.count; ++k)
        if (dot(s.normals[k], p - s.verts[k]) > 0) return false;
    return true;
}

RayHit World::raycastExit(int shape, Vec2 o, Vec2 d) const {
    RayHit h;
    if (!shapeAlive(shape)) return h;
    const Shape& s = shapes_[size_t(shape)];
    float t = 1e30f;
    if (s.type == ShapeType::Circle) {
        Vec2 m = o - s.center;
        float a = dot(d, d), b = dot(m, d), c = dot(m, m) - s.radius * s.radius;
        float disc = b * b - a * c;
        if (a == 0 || disc < 0) return h;
        t = (-b + std::sqrt(disc)) / a;
        h.point = o + d * t;
        h.normal = normalize(h.point - s.center);
    } else {
        int edge = -1;
        for (int k = 0; k < s.count; ++k) {
            float den = dot(s.normals[k], d);
            if (den <= 0) continue;
            float tk = dot(s.normals[k], s.verts[k] - o) / den;
            if (tk < t) { t = tk; edge = k; }
        }
        if (edge < 0) return h;
        h.point = o + d * t;
        h.normal = s.normals[edge];
    }
    if (t < 0) return h;
    h.hit = true; h.shape = shape; h.body = s.body; h.fraction = t;
    return h;
}

bool World::pushOut(Vec2 p, float radius, Vec2& normal, float& depth, int& body, uint32_t mask) const {
    bool any = false;
    depth = 0;
    for (size_t i = 0; i < shapes_.size(); ++i) {
        const Shape& s = shapes_[i];
        if (!s.alive || s.def.sensor || !(s.def.category & mask)) continue;
        if (p.x < s.lo.x - radius || p.x > s.hi.x + radius || p.y < s.lo.y - radius || p.y > s.hi.y + radius) continue;
        Vec2 n;
        float sep;
        if (s.type == ShapeType::Circle) {
            Vec2 d = p - s.center;
            float l = length(d);
            n = l > 1e-9f ? d * (1.0f / l) : Vec2{0, 1};
            sep = l - s.radius - radius;
        } else {
            float best = -1e30f;
            int edge = 0;
            for (int k = 0; k < s.count; ++k) {
                float e = dot(s.normals[k], p - s.verts[k]);
                if (e > best) { best = e; edge = k; }
            }
            Vec2 v1 = s.verts[edge], v2 = s.verts[(edge + 1) % s.count];
            n = s.normals[edge];
            sep = best - radius;
            if (best > 0) {  // outside: the nearest feature may be a corner
                float u1 = dot(p - v1, v2 - v1), u2 = dot(p - v2, v1 - v2);
                if (u1 <= 0 || u2 <= 0) {
                    Vec2 d = p - (u1 <= 0 ? v1 : v2);
                    float l = length(d);
                    if (l > 1e-9f) { n = d * (1.0f / l); sep = l - radius; }
                }
            }
        }
        if (sep < -depth) { depth = -sep; normal = n; body = s.body; any = true; }
    }
    return any;
}

float World::pointInverseMass(int body, Vec2 p, Vec2 dir) const {
    const Body& b = bodies_[size_t(body)];
    if (b.type != BodyType::Dynamic) return 0.0f;
    float m = b.awake ? b.invMass : b.savedInvMass, i = b.awake ? b.invI : b.savedInvI;
    float rn = cross(p - b.c, dir);
    return m + i * rn * rn;
}
Vec2 World::pointVelocity(int body, Vec2 p) const {
    const Body& b = bodies_[size_t(body)];
    return b.v + cross(b.w, p - b.c);
}

// ---------------------------------------------------------------- explanations

std::string World::explainContact(int a, int b) const {
    if (!isAlive(a) || !isAlive(b)) return "one of the bodies does not exist";
    std::string out;
    char buf[320];
    for (const Contact& c : contacts_) {
        if (!((c.bodyA == a && c.bodyB == b) || (c.bodyA == b && c.bodyB == a))) continue;
        float n = 0, t = 0, sep = 1e30f;
        for (int k = 0; k < c.count; ++k) { n += c.p[k].normalImpulse; t += c.p[k].tangentImpulse; sep = minf(sep, c.p[k].separation); }
        float limit = c.friction * n;
        const char* grip = c.sensor ? "sensor, no forces" : (n <= 0 ? "not pressing" : (std::fabs(t) >= 0.999f * limit ? "sliding (friction at its limit)" : "holding (friction below its limit)"));
        std::snprintf(buf, sizeof buf, "shapes %d and %d: %d point(s), normal (%.3f, %.3f) from body %d to body %d, gap %.4f m, normal impulse %.4g N*s per sub-step, friction impulse %.4g of at most %.4g (mu = %.2f): %s%s\n",
                      c.shapeA, c.shapeB, c.count, double(c.normal.x), double(c.normal.y), c.bodyA, c.bodyB, double(sep), double(n), double(std::fabs(t)), double(limit), double(c.friction), grip,
                      (!bodies_[size_t(a)].awake && !bodies_[size_t(b)].awake) ? "; both asleep" : "");
        out += buf;
    }
    return out.empty() ? "no contact between these bodies; ask whyNotColliding()" : out;
}

std::string World::whyNotColliding(int a, int b) const {
    if (!isAlive(a) || !isAlive(b)) return "one of the bodies does not exist";
    if (a == b) return "it is the same body";
    const Body& A = bodies_[size_t(a)];
    const Body& B = bodies_[size_t(b)];
    if (A.shapes.empty() || B.shapes.empty()) return "one of the bodies has no shapes";
    if (A.type != BodyType::Dynamic && B.type != BodyType::Dynamic) return "neither body is dynamic: static and kinematic bodies do not collide with each other";
    bool filtered = true, sensor = false;
    float nearest = 1e30f;
    for (int sa : A.shapes)
        for (int sb : B.shapes) {
            const Shape& x = shapes_[size_t(sa)];
            const Shape& y = shapes_[size_t(sb)];
            if (!(x.def.category & y.def.mask) || !(y.def.category & x.def.mask)) continue;
            filtered = false;
            sensor = sensor || x.def.sensor || y.def.sensor;
            Contact c;
            if (collide(x, y, c, 1e6f))
                for (int k = 0; k < c.count; ++k) nearest = minf(nearest, c.p[k].separation);
        }
    if (filtered) return "collision filter: the category of one does not match the mask of the other";
    char buf[200];
    if (nearest > params.speculativeDistance) {
        std::snprintf(buf, sizeof buf, "they are %.4f m apart; contacts start at %.4f m", double(nearest), double(params.speculativeDistance));
        return buf;
    }
    if (sensor) return "one of the shapes is a sensor: it reports overlap but produces no forces";
    std::snprintf(buf, sizeof buf, "they do collide (gap %.4f m); see explainContact()", double(nearest));
    return buf;
}

// ---------------------------------------------------------------- hash, registry

uint64_t World::stateHash() const {
    StateHash h;
    h.u64(bodies_.size());
    for (const Body& b : bodies_) {
        h.u8(b.alive ? 1 : 0);
        if (!b.alive) continue;
        h.f32(b.c.x); h.f32(b.c.y); h.f32(b.q.c); h.f32(b.q.s);
        h.f32(b.v.x); h.f32(b.v.y); h.f32(b.w);
        h.u8(b.awake ? 1 : 0); h.f32(b.sleepTime);
    }
    h.u64(contacts_.size());
    for (const Contact& c : contacts_) {
        h.u64(c.key);
        for (int k = 0; k < c.count; ++k) { h.u32(c.p[k].id); h.f32(c.p[k].normalImpulse); h.f32(c.p[k].tangentImpulse); }
    }
    for (const Joint& j : joints_)
        if (j.alive) { h.f32(j.impulse.x); h.f32(j.impulse.y); h.f32(j.motorImpulse); h.f32(j.lowerImpulse); h.f32(j.upperImpulse); }
    h.f32(time_);
    return h.value();
}

void World::registerProperties(PropertyRegistry& reg, const std::string& prefix) {
    using O = PropOrigin;
    reg.addFloat(prefix + "gravity/x", &params.gravity.x, "m/s^2", -1000, 1000, "Gravity along X", O::Exact);
    reg.addFloat(prefix + "gravity/y", &params.gravity.y, "m/s^2", -1000, 1000, "Gravity along Y (Earth: -9.81)", O::Measured);
    reg.addFloat(prefix + "contactHertz", &params.contactHertz, "Hz", 1, 240, "Stiffness of the contact spring; capped at a quarter of the sub-step rate", O::Tuned);
    reg.addFloat(prefix + "contactDampingRatio", &params.contactDampingRatio, "1", 0.1, 100, "Damping of the contact spring; 10 = heavily overdamped, no bounce from overlap", O::Tuned);
    reg.addFloat(prefix + "jointHertz", &params.jointHertz, "Hz", 1, 240, "Stiffness of joints", O::Tuned);
    reg.addFloat(prefix + "jointDampingRatio", &params.jointDampingRatio, "1", 0.1, 100, "Damping of joints", O::Tuned);
    reg.addFloat(prefix + "contactPushout", &params.contactPushout, "m/s", 0, 100, "Fastest speed at which overlapping bodies are pushed apart", O::Tuned);
    reg.addFloat(prefix + "linearSlop", &params.linearSlop, "m", 0, 0.1, "Overlap left in place so resting contacts stay alive", O::Tuned);
    reg.addFloat(prefix + "speculativeDistance", &params.speculativeDistance, "m", 0, 1, "Contacts are created this far ahead of touching", O::Tuned);
    reg.addFloat(prefix + "restitutionThreshold", &params.restitutionThreshold, "m/s", 0, 100, "Impacts slower than this do not bounce", O::Tuned);
    {
        Property p;
        p.path = prefix + "substeps"; p.type = PropType::Int; p.units = "1"; p.min = 1; p.max = 64; p.def = params.substeps;
        p.description = "Solver sub-steps per step: more = stiffer stacks and joints, proportionally slower";
        p.origin = O::Tuned;
        p.get = [this] { return double(params.substeps); };
        p.set = [this](double v) { params.substeps = int(v); };
        reg.add(std::move(p));
    }
    auto ro = [&](const char* name, PropType t, const char* units, const char* desc, std::function<double()> g) { reg.addReadOnly(prefix + name, t, units, desc, std::move(g)); };
    reg.addFloat(prefix + "sleepLinear", &params.sleepLinear, "m/s", 0, 10, "Slower than this counts as still", O::Tuned);
    reg.addFloat(prefix + "sleepAngular", &params.sleepAngular, "rad/s", 0, 10, "Turning slower than this counts as still", O::Tuned);
    reg.addFloat(prefix + "timeToSleep", &params.timeToSleep, "s", 0, 60, "Stillness needed before a group of bodies falls asleep", O::Tuned);
    reg.addFloat(prefix + "fastFraction", &params.fastFraction, "1", 0, 10, "A body looks ahead when it moves more than this share of its size per step", O::Tuned);
    ro("stats/bodies", PropType::Int, "1", "Live bodies", [this] { return double(liveBodies_); });
    ro("stats/awake", PropType::Int, "1", "Dynamic bodies that are awake", [this] { return double(awakeCount()); });
    ro("stats/contacts", PropType::Int, "1", "Touching pairs after the last step", [this] { return double(touching_); });
    ro("stats/kineticEnergy", PropType::Float, "J", "Kinetic energy of all dynamic bodies", [this] { return double(kineticEnergy()); });
    ro("stats/potentialEnergy", PropType::Float, "J", "Gravitational potential energy relative to the origin", [this] { return double(potentialEnergy()); });
    ro("stats/time", PropType::Float, "s", "Simulated time", [this] { return double(time_); });
}

}  // namespace d3::phys::d2
