// D3 Physics 3D: bodies, shapes, mass, sleeping.
#include <algorithm>
#include <cmath>

#include "world_impl.h"

namespace d3::phys::dim3 {

// ---------------------------------------------------------------- mass

namespace {

struct D3x3 { double m[3][3]; };

// Eigenvectors of a symmetric matrix by Jacobi rotations; only + - * / sqrt.
void diagonalize(D3x3& a, D3x3& v) {
    for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) v.m[i][j] = i == j;
    for (int sweep = 0; sweep < 16; ++sweep) {
        const double off = a.m[0][1] * a.m[0][1] + a.m[0][2] * a.m[0][2] + a.m[1][2] * a.m[1][2];
        const double diag = a.m[0][0] * a.m[0][0] + a.m[1][1] * a.m[1][1] + a.m[2][2] * a.m[2][2];
        if (off <= 1e-24 * diag) break;
        for (int p = 0; p < 2; ++p)
            for (int q = p + 1; q < 3; ++q) {
                if (a.m[p][q] == 0) continue;
                const double theta = (a.m[q][q] - a.m[p][p]) / (2 * a.m[p][q]);
                const double t = (theta >= 0 ? 1.0 : -1.0) / (std::fabs(theta) + std::sqrt(theta * theta + 1));
                const double c = 1 / std::sqrt(t * t + 1), s = t * c;
                for (int k = 0; k < 3; ++k) { const double x = a.m[k][p], y = a.m[k][q]; a.m[k][p] = c * x - s * y; a.m[k][q] = s * x + c * y; }
                for (int k = 0; k < 3; ++k) { const double x = a.m[p][k], y = a.m[q][k]; a.m[p][k] = c * x - s * y; a.m[q][k] = s * x + c * y; }
                for (int k = 0; k < 3; ++k) { const double x = v.m[k][p], y = v.m[k][q]; v.m[k][p] = c * x - s * y; v.m[k][q] = s * x + c * y; }
            }
    }
}

float outerRadius(const Shape& s) {
    if (s.c.type == ShapeType::Sphere) return s.c.radius;
    if (s.c.type == ShapeType::Capsule) return s.c.half.y + s.c.radius;
    if (s.c.type == ShapeType::Box) return length(s.c.half);
    float r = 0;
    if (s.c.type == ShapeType::Hull) { for (Vec3 v : s.hull->verts) r = maxf(r, lengthSq(v)); return std::sqrt(r); }
    if (s.c.type == ShapeType::Mesh) return length(vmax(vabs(s.mesh->bounds.lo), vabs(s.mesh->bounds.hi)));
    if (s.c.type == ShapeType::HeightField) return length(Vec3{0.5f * float(s.field->nx) * s.field->cell, maxf(std::fabs(s.field->lo), std::fabs(s.field->hi)), 0.5f * float(s.field->nz) * s.field->cell});
    if (s.c.type == ShapeType::Voxels) return length(Vec3{float(s.voxels->nx), float(s.voxels->ny), float(s.voxels->nz)}) * s.voxels->cell;
    return 1e6f;
}
float innerRadius(const Shape& s) {
    switch (s.c.type) {
        case ShapeType::Sphere: case ShapeType::Capsule: return s.c.radius;
        case ShapeType::Box: return minf(s.c.half.x, minf(s.c.half.y, s.c.half.z));
        case ShapeType::Hull: return s.hull->innerRadius;
        default: return 1e6f;
    }
}
Aabb shapeLocalBox(const Shape& s) {
    switch (s.c.type) {
        case ShapeType::Mesh: return s.mesh->bounds;
        case ShapeType::HeightField: {
            const float x = 0.5f * float(s.field->nx - 1) * s.field->cell, z = 0.5f * float(s.field->nz - 1) * s.field->cell;
            return {{-x, s.field->lo, -z}, {x, s.field->hi, z}};
        }
        case ShapeType::Voxels: return {{0, 0, 0}, Vec3{float(s.voxels->nx), float(s.voxels->ny), float(s.voxels->nz)} * s.voxels->cell};
        case ShapeType::Plane: return {{-1e15f, -1e15f, -1e15f}, {1e15f, 1e15f, 1e15f}};
        default: return localBounds(s.c);
    }
}

}  // namespace

Aabb shapeBox(const Shape& s, const Body& b) {
    if (s.c.type == ShapeType::Plane) return shapeLocalBox(s);
    if (s.c.type == ShapeType::Sphere) {
        const Vec3 c = toVec3(s.centred ? b.x : moved(b.x, mul(b.R, s.local.p))), r{s.c.radius, s.c.radius, s.c.radius};
        return {c - r, c + r};
    }
    const Mat3 R = s.centred ? b.R : mul(b.R, toMat3(s.local.q));
    const Vec3 at = s.centred ? Vec3{} : mul(b.R, s.local.p);
    if (s.c.type == ShapeType::Capsule) {
        const Vec3 h = vabs(R.cy) * s.c.half.y + Vec3{s.c.radius, s.c.radius, s.c.radius}, c = toVec3(moved(b.x, at));
        return {c - h, c + h};
    }
    if (s.c.type == ShapeType::Box) {
        const Vec3 h = vabs(R.cx) * s.c.half.x + vabs(R.cy) * s.c.half.y + vabs(R.cz) * s.c.half.z, c = toVec3(moved(b.x, at));
        return {c - h, c + h};
    }
    const Aabb l = shapeLocalBox(s);
    const Vec3 e = (l.hi - l.lo) * 0.5f, h = vabs(R.cx) * e.x + vabs(R.cy) * e.y + vabs(R.cz) * e.z;
    const Vec3 c = toVec3(moved(b.x, at + mul(R, center(l))));
    return {c - h, c + h};
}

void World::Data::updateMass(int slot) {
    Body& b = bodies[size_t(slot)];
    const Quat ru = userRotation(b);
    const DVec3 pu = userPosition(b);
    const Vec3 oldCenter = b.center;
    const Quat oldAxes = b.axes;
    // setMass() on a grain of dust makes a density that a larger shape cannot have in a float
    auto weigh = [](const Shape& sh) {
        const MassProps p = massOf(sh.c, sh.density);
        return p.mass <= 1.01f * kHeaviest ? p : massOf(sh.c, kHeaviest / massOf(sh.c, 1).mass);
    };
    double m = 0;
    double cx = 0, cy = 0, cz = 0;
    if (b.type == BodyType::Dynamic) {
        // Solid shapes without any weight: nothing could hold such a body up, it would fall through the
        // floor. It gets the density of air instead.
        bool solid = false, weighs = false;
        for (int32_t s = b.shape; s >= 0; s = shapes[size_t(s)].next) { const Shape& sh = shapes[size_t(s)]; solid = solid || !sh.sensor; weighs = weighs || (!sh.sensor && sh.density > 0); }
        if (solid && !weighs) for (int32_t s = b.shape; s >= 0; s = shapes[size_t(s)].next) shapes[size_t(s)].density = 1.2f;
        for (int32_t s = b.shape; s >= 0; s = shapes[size_t(s)].next) {
            const Shape& sh = shapes[size_t(s)];
            if (sh.sensor || sh.density <= 0 || sh.c.type > ShapeType::Hull) continue;
            const MassProps p = weigh(sh);
            const Vec3 c = sh.userPosition + rotate(sh.userRotation, p.center);
            m += double(p.mass);
            cx += double(p.mass) * double(c.x); cy += double(p.mass) * double(c.y); cz += double(p.mass) * double(c.z);
        }
    }
    b.center = m > 0 ? Vec3{float(cx / m), float(cy / m), float(cz / m)} : Vec3{};
    b.axes = Quat{};
    b.mass = float(m);
    b.invMass = b.uneven = 0;
    b.inertia = b.invI = {};
    if (m > 0) {
        D3x3 a = {}, v;
        for (int32_t s = b.shape; s >= 0; s = shapes[size_t(s)].next) {
            const Shape& sh = shapes[size_t(s)];
            if (sh.sensor || sh.density <= 0 || sh.c.type > ShapeType::Hull) continue;
            const MassProps p = weigh(sh);
            const bool plain = sh.userRotation.x == 0 && sh.userRotation.y == 0 && sh.userRotation.z == 0;
            const Sym3 i = (plain ? p.inertia : rotated(p.inertia, toMat3(sh.userRotation))) + pointInertia(p.mass, sh.userPosition + rotate(sh.userRotation, p.center) - b.center);
            a.m[0][0] += double(i.xx); a.m[1][1] += double(i.yy); a.m[2][2] += double(i.zz);
            a.m[0][1] += double(i.xy); a.m[0][2] += double(i.xz); a.m[1][2] += double(i.yz);
        }
        a.m[1][0] = a.m[0][1]; a.m[2][0] = a.m[0][2]; a.m[2][1] = a.m[1][2];
        const double tr = a.m[0][0] + a.m[1][1] + a.m[2][2];
        if (std::fabs(a.m[0][1]) + std::fabs(a.m[0][2]) + std::fabs(a.m[1][2]) > 1e-5 * tr) {
            diagonalize(a, v);
            Mat3 r{{float(v.m[0][0]), float(v.m[1][0]), float(v.m[2][0])}, {float(v.m[0][1]), float(v.m[1][1]), float(v.m[2][1])}, {}};
            r.cz = cross(r.cx, r.cy);
            b.axes = toQuat(r);
        }
        b.invMass = float(1.0 / m);
        b.inertia = {float(a.m[0][0]), float(a.m[1][1]), float(a.m[2][2])};
        const float floorI = float(tr) * 1e-6f + 1e-20f;  // needles stay solvable
        b.invI = {1.0f / maxf(b.inertia.x, floorI), 1.0f / maxf(b.inertia.y, floorI), 1.0f / maxf(b.inertia.z, floorI)};
        const float most = maxf(b.inertia.x, maxf(b.inertia.y, b.inertia.z)), least = minf(b.inertia.x, minf(b.inertia.y, b.inertia.z));
        b.uneven = (most - least) / most;
        if (b.uneven < 1e-5f) { b.uneven = 0; b.invI.y = b.invI.z = b.invI.x; }
    }
    const DVec3 old = b.x;
    setCore(b, pu, ru);
    b.v += cross(b.w, between(old, b.x));
    // the shapes seen from the new core frame
    b.inner = 1e6f;
    b.outer = 0;
    for (int32_t s = b.shape; s >= 0; s = shapes[size_t(s)].next) {
        Shape& sh = shapes[size_t(s)];
        sh.local = {invRotate(b.axes, sh.userPosition - b.center), normalize(conj(b.axes) * sh.userRotation)};
        sh.centred = lengthSq(sh.local.p) < 1e-14f && std::fabs(sh.local.q.x) + std::fabs(sh.local.q.y) + std::fabs(sh.local.q.z) < 1e-6f;
        if (sh.centred) sh.local = Transform{};
        if (!sh.sensor) b.inner = minf(b.inner, innerRadius(sh));
        b.outer = maxf(b.outer, length(sh.local.p) + outerRadius(sh));
    }
    // and the joints: their anchors stay where they are on the body
    if (b.joints < 0 || (lengthSq(b.center - oldCenter) == 0 && b.axes.x == oldAxes.x && b.axes.y == oldAxes.y && b.axes.z == oldAxes.z && b.axes.w == oldAxes.w)) return;
    const Quat turn = conj(b.axes) * oldAxes;
    for (int32_t e = b.joints; e >= 0;) {
        Joint& j = joints[size_t(e >> 1)];
        Vec3& p = (e & 1) ? j.localB : j.localA;
        Quat& f = (e & 1) ? j.frameB : j.frameA;
        p = invRotate(b.axes, oldCenter + rotate(oldAxes, p) - b.center);
        f = normalize(turn * f);
        e = (e & 1) ? j.nextB : j.nextA;
    }
}

// ---------------------------------------------------------------- making and removing

int World::Data::newBody(const BodyDef& def) {
    if (!sound(def.position) || def.type > BodyType::Kinematic) return -1;
    int slot;
    if (!freeBodies.empty()) { slot = freeBodies.back(); freeBodies.pop_back(); }
    else {
        if (bodies.size() > size_t(kSlotMask)) return -1;
        slot = int(bodies.size());
        bodies.push_back({});
    }
    const uint32_t gen = bodies[size_t(slot)].gen;
    bodies[size_t(slot)] = Body{};
    Body& b = bodies[size_t(slot)];
    b.gen = gen;
    b.alive = true;
    b.type = def.type;
    setCore(b, def.position, sane(def.rotation));
    if (def.type != BodyType::Static) { b.v = sound(def.linearVelocity) ? def.linearVelocity : Vec3{}; b.w = sound(def.angularVelocity) ? def.angularVelocity : Vec3{}; }
    b.gravityScale = std::isfinite(def.gravityScale) ? def.gravityScale : 1;
    b.linearDamping = notNegative(def.linearDamping);
    b.angularDamping = notNegative(def.angularDamping);
    b.allowSleep = def.allowSleep;
    b.bullet = def.bullet;
    b.lockLinear = def.lockLinear & 7;
    b.lockAngular = def.lockAngular & 7;
    b.userData = def.userData;
    anyLocks = anyLocks || b.lockLinear || b.lockAngular;
    ++bodyCount;
    if (def.type != BodyType::Static) {
        b.awake = int(awakeBodies.size());
        untidy = untidy || (!awakeBodies.empty() && awakeBodies.back() > slot);
        awakeBodies.push_back(slot);
    }
    return slot;
}

int World::Data::newShape(int body, const ShapeDef& def, Shape&& made, int32_t* tail) {
    if (!soundOffset(def.position) || (freeShapes.empty() && shapes.size() > size_t(kSlotMask))) return -1;
    int slot;
    wakeBody(body);  // its weight and balance change
    if (!freeShapes.empty()) { slot = freeShapes.back(); freeShapes.pop_back(); }
    else { slot = int(shapes.size()); shapes.push_back({}); }
    const uint32_t gen = shapes[size_t(slot)].gen;
    shapes[size_t(slot)] = std::move(made);
    Shape& s = shapes[size_t(slot)];
    s.gen = gen;
    s.body = body;
    s.c.hull = s.hull.get();
    s.density = notNegative(def.density); s.friction = notNegative(def.friction); s.restitution = notNegative(def.restitution); s.rolling = notNegative(def.rollingResistance);
    s.surfaceVelocity = sound(def.surfaceVelocity) ? def.surfaceVelocity : Vec3{};
    s.userPosition = def.position; s.userRotation = sane(def.rotation);
    s.filter = def.filter; s.userData = def.userData; s.material = def.material; s.sensor = def.sensor;
    const float in = innerRadius(s), out = outerRadius(s);
    s.speculative = 0.5f * in;
    s.margin = minf(0.1f, 0.15f * out) + 0.5f * minf(params->speculativeDistance, s.speculative);
    Body& b = bodies[size_t(body)];
    // keep the order of creation: the first shape is the one users ask about
    if (b.shape < 0) b.shape = slot;
    else { int32_t at = tail && *tail >= 0 ? *tail : b.shape; while (shapes[size_t(at)].next >= 0) at = shapes[size_t(at)].next; shapes[size_t(at)].next = slot; }
    if (tail) { *tail = slot; return slot; }
    updateMass(body);
    if (s.c.type == ShapeType::Plane) {
        s.fat = shapeLocalBox(s);
        planes.push_back(slot);
        for (int32_t k : awakeBodies)
            if (bodies[size_t(k)].alive) for (int32_t t = bodies[size_t(k)].shape; t >= 0; t = shapes[size_t(t)].next) queueShape(t);
    }
    refreshBoxes(body);
    return slot;
}

void World::Data::refreshBoxes(int slot, int32_t from) {
    Body& b = bodies[size_t(slot)];
    for (int32_t i = from >= 0 ? from : b.shape; i >= 0; i = shapes[size_t(i)].next) {
        Shape& s = shapes[size_t(i)];
        if (s.c.type == ShapeType::Plane) continue;
        s.fat = grown(shapeBox(s, b), s.margin);
        BoxTree& tree = b.awake >= 0 ? moving : still;
        if (s.leaf < 0) s.leaf = tree.insert(s.fat, i); else tree.move(s.leaf, s.fat);
        queueShape(i);
        if (b.awake < 0) {  // something new appeared among the sleepers
            std::vector<int32_t> hit;
            still.query(s.fat, [&](int32_t o) { const int32_t ob = shapes[size_t(o)].body; if (ob != slot && bodies[size_t(ob)].type == BodyType::Dynamic) hit.push_back(ob); });
            for (int32_t o : hit) wakeBody(o);
        }
    }
}

void World::Data::freeShape(int slot) {
    Shape& s = shapes[size_t(slot)];
    Body& b = bodies[size_t(s.body)];
    for (int32_t e = b.contacts; e >= 0;) {
        const Contact& c = contacts[size_t(e >> 1)];
        const int ci = e >> 1;
        e = (e & 1) ? c.nextB : c.nextA;
        if (c.shapeA == slot || c.shapeB == slot) { destroyContact(ci, true); e = bodies[size_t(shapes[size_t(slot)].body)].contacts; }  // waking may reorder: start over
    }
    if (s.queued) seekers.erase(std::find(seekers.begin(), seekers.end(), slot));
    if (s.leaf >= 0) (b.awake >= 0 ? moving : still).remove(s.leaf);
    if (s.c.type == ShapeType::Plane) planes.erase(std::find(planes.begin(), planes.end(), slot));
    if (b.shape == slot) b.shape = s.next;
    else { int32_t at = b.shape; while (shapes[size_t(at)].next != slot) at = shapes[size_t(at)].next; shapes[size_t(at)].next = s.next; }
    const uint32_t gen = s.gen + 1;
    shapes[size_t(slot)] = Shape{};
    shapes[size_t(slot)].gen = gen;
    freeShapes.push_back(slot);
}

void World::Data::freeBody(int slot) {
    if (bodies[size_t(slot)].type == BodyType::Static) wakeTouching(slot); else wakeBody(slot);
    while (bodies[size_t(slot)].joints >= 0) unlinkJoint(bodies[size_t(slot)].joints >> 1);
    while (bodies[size_t(slot)].shape >= 0) freeShape(bodies[size_t(slot)].shape);
    if (bodies[size_t(slot)].crew == slot) {  // the crew needs another head: this slot may soon belong to a stranger
        int32_t head = -1;
        for (size_t i = 0; i < bodies.size(); ++i) {
            Body& m = bodies[i];
            if (!m.alive || m.crew != slot || int(i) == slot) continue;
            if (head < 0) head = int32_t(i);
            m.crew = head;
        }
    }
    Body& b = bodies[size_t(slot)];
    b.alive = false;
    b.crew = -1;
    ++b.gen;
    b.awake = -1;
    --bodyCount;
    deadBodies.push_back(slot);
    untidy = true;
}

// Follows the WorldParams. Their infinite floor is an ordinary static body that nobody sees.
void World::Data::syncGround() {
    auto wakeAll = [&] { for (size_t i = 0; i < bodies.size(); ++i) if (bodies[i].alive && bodies[i].type == BodyType::Dynamic && bodies[i].awake < 0) wakeBody(int(i)); };
    if (pull.changed(params->gravity)) wakeAll();
    if (!params->groundPlane) {
        if (groundBody >= 0) { freeBody(groundBody); groundBody = groundShape = -1; ++bodyCount; }
        return;
    }
    if (groundBody < 0) {
        // It takes a new slot at the end, so that it never reuses the number of a destroyed body.
        BodyDef bd; bd.type = BodyType::Static; bd.position = {0, double(params->groundHeight), 0};
        std::vector<int32_t> keep;
        keep.swap(freeBodies);
        groundBody = newBody(bd);
        keep.swap(freeBodies);
        ShapeDef sd; sd.friction = params->groundFriction; sd.restitution = params->groundRestitution;
        Shape s; s.c.type = ShapeType::Plane; s.planeNormal = {0, 1, 0};
        groundShape = newShape(groundBody, sd, std::move(s));
        --bodyCount;
        wakeAll();  // some may hang in the new ground
    }
    Body& g = bodies[size_t(groundBody)];
    Shape& s = shapes[size_t(groundShape)];
    const bool movedNow = g.x.y != double(params->groundHeight), changed = s.friction != params->groundFriction || s.restitution != params->groundRestitution;
    if (!movedNow && !changed) return;
    g.x.y = double(params->groundHeight);
    s.friction = params->groundFriction;
    s.restitution = params->groundRestitution;
    if (movedNow) wakeAll(); else wakeTouching(groundBody);
    for (int32_t e = g.contacts; e >= 0;) {
        Contact& c = contacts[size_t(e >> 1)];
        c.friction = std::sqrt(shapes[size_t(c.shapeA)].friction * s.friction);
        c.restitution = maxf(shapes[size_t(c.shapeA)].restitution, s.restitution);
        c.flags &= ~uint32_t(kKnown);
        e = (e & 1) ? c.nextB : c.nextA;
    }
    for (int32_t k : awakeBodies) if (bodies[size_t(k)].alive) for (int32_t t = bodies[size_t(k)].shape; t >= 0; t = shapes[size_t(t)].next) queueShape(t);
}

// ---------------------------------------------------------------- sleeping

void World::Data::wakeBody(int slot) {
    if (slot < 0 || bodies[size_t(slot)].type == BodyType::Static) return;
    if (bodies[size_t(slot)].awake >= 0) { bodies[size_t(slot)].sleepTime = bodies[size_t(slot)].farTime = 0; return; }
    int32_t at = slot;
    do {
        Body& b = bodies[size_t(at)];
        const int32_t next = b.ring;
        b.ring = -1;
        b.sleepTime = b.farTime = 0;
        if (b.held) { b.held = false; b.v = b.heldV; b.w = b.heldW; }
        untidy = untidy || (!awakeBodies.empty() && awakeBodies.back() > at);
        b.awake = int(awakeBodies.size());
        awakeBodies.push_back(at);
        for (int32_t i = b.shape; i >= 0; i = shapes[size_t(i)].next) {
            Shape& s = shapes[size_t(i)];
            if (s.leaf < 0) continue;
            still.remove(s.leaf);
            s.leaf = moving.insert(s.fat, i);
            queueShape(i);
        }
        for (int32_t e = b.contacts; e >= 0;) {
            Contact& c = contacts[size_t(e >> 1)];
            if (!(c.flags & kListed)) {
                c.flags |= kListed;
                untidy = untidy || (!awakeContacts.empty() && awakeContacts.back() > (e >> 1));
                awakeContacts.push_back(e >> 1);
            }
            e = (e & 1) ? c.nextB : c.nextA;
        }
        // what hangs on a lift must follow it; dynamic partners are in the ring already
        if (b.type == BodyType::Kinematic)
            for (int32_t e = b.joints; e >= 0;) {
                const Joint& j = joints[size_t(e >> 1)];
                wakeBody((e & 1) ? j.a : j.b);
                e = (e & 1) ? j.nextB : j.nextA;
            }
        at = next;
    } while (at >= 0 && at != slot);
}

void World::Data::wakeTouching(int slot) {
    std::vector<int32_t> hit;
    for (int32_t e = bodies[size_t(slot)].contacts; e >= 0;) {
        const Contact& c = contacts[size_t(e >> 1)];
        if (c.flags & kTouching) hit.push_back((e & 1) ? c.bodyA : c.bodyB);
        e = (e & 1) ? c.nextB : c.nextA;
    }
    for (int32_t e = bodies[size_t(slot)].joints; e >= 0;) {
        const Joint& j = joints[size_t(e >> 1)];
        hit.push_back((e & 1) ? j.a : j.b);
        e = (e & 1) ? j.nextB : j.nextA;
    }
    for (int32_t b : hit) wakeBody(b);
}

void World::Data::sleepBody(int slot) {
    Body& b = bodies[size_t(slot)];
    if (b.awake < 0) return;
    b.awake = -1;
    b.v = b.w = {};
    b.force = b.torque = {};  // or a push from before the sleep would act when it wakes
    b.sleepTime = 0;
    untidy = true;
    for (int32_t i = b.shape; i >= 0; i = shapes[size_t(i)].next) {
        Shape& s = shapes[size_t(i)];
        if (s.leaf < 0) continue;
        moving.remove(s.leaf);
        s.leaf = still.insert(s.fat, i);
    }
    for (int32_t e = b.contacts; e >= 0;) {
        Contact& c = contacts[size_t(e >> 1)];
        const Body& o = bodies[size_t((e & 1) ? c.bodyA : c.bodyB)];
        if (o.awake < 0) c.flags &= ~uint32_t(kListed);
        e = (e & 1) ? c.nextB : c.nextA;
    }
}

void World::Data::tidy() {
    if (!untidy) return;
    untidy = false;
    size_t n = 0;
    for (int32_t s : awakeBodies) if (bodies[size_t(s)].alive && bodies[size_t(s)].awake >= 0) awakeBodies[n++] = s;
    awakeBodies.resize(n);
    if (!std::is_sorted(awakeBodies.begin(), awakeBodies.end())) std::sort(awakeBodies.begin(), awakeBodies.end());
    for (size_t i = 0; i < n; ++i) bodies[size_t(awakeBodies[i])].awake = int32_t(i);
    n = 0;
    for (int32_t c : awakeContacts) if (contacts[size_t(c)].flags & kListed) awakeContacts[n++] = c;
    awakeContacts.resize(n);
    if (!std::is_sorted(awakeContacts.begin(), awakeContacts.end())) std::sort(awakeContacts.begin(), awakeContacts.end());
    freeBodies.insert(freeBodies.end(), deadBodies.begin(), deadBodies.end());
    deadBodies.clear();
    freeContacts.insert(freeContacts.end(), deadContacts.begin(), deadContacts.end());
    deadContacts.clear();
}

bool World::Data::nearFocus(const Body& b, float radius) const {
    for (const DVec3& f : focus) if (lengthSq(between(f, b.x)) < (radius + b.outer) * (radius + b.outer)) return true;
    return focus.empty();
}

void World::Data::wakeHeld() {
    size_t n = 0;
    for (size_t i = 0; i < heldBodies.size(); ++i) {
        const int32_t s = heldBodies[i];
        if (!bodies[size_t(s)].alive || !bodies[size_t(s)].held) continue;
        if (nearFocus(bodies[size_t(s)], focusRadius * 0.9f)) wakeBody(s);  // the gap keeps the border quiet
        else heldBodies[n++] = s;
    }
    heldBodies.resize(n);
}

void World::Data::updateSleep(float dt) {
    const WorldParams& p = *params;
    const int n = int(awakeBodies.size());
    stats.islands = 0;
    if (!p.enableSleep || n == 0) return;
    bool any = false;
    auto ready = [&](const Body& b) { return b.allowSleep && (b.sleepTime >= p.timeToSleep || b.farTime >= p.timeToSleep); };
    if (!focus.empty()) for (int32_t s : awakeBodies) { Body& b = bodies[size_t(s)]; b.farTime = nearFocus(b, focusRadius) ? 0 : b.farTime + dt; }
    for (int i = 0; i < n && !any; ++i) any = ready(bodies[size_t(awakeBodies[size_t(i)])]);
    if (!any) return;  // nobody is even close: no need to look for islands

    parent.resize(size_t(n));
    for (int i = 0; i < n; ++i) parent[size_t(i)] = i;
    auto find = [&](int i) {
        while (parent[size_t(i)] != i) { parent[size_t(i)] = parent[size_t(parent[size_t(i)])]; i = parent[size_t(i)]; }
        return i;
    };
    auto unite2 = [&](int a, int b) { a = find(a); b = find(b); if (a < b) parent[size_t(b)] = a; else if (b < a) parent[size_t(a)] = b; };
    marks.assign(size_t(n), 0);  // 1: something here must stay awake
    for (int32_t ci : awakeContacts) {
        const Contact& c = contacts[size_t(ci)];
        if (!(c.flags & kTouching) || (c.flags & kSensor)) continue;
        const Body& A = bodies[size_t(c.bodyA)];
        const Body& B = bodies[size_t(c.bodyB)];
        const bool da = A.type == BodyType::Dynamic && A.awake >= 0, db = B.type == BodyType::Dynamic && B.awake >= 0;
        if (da && db) unite2(A.awake, B.awake);
        else if (da && B.awake >= 0) marks[size_t(A.awake)] = 1;  // on a moving platform
        else if (db && A.awake >= 0) marks[size_t(B.awake)] = 1;
    }
    for (const Joint& j : joints) {
        if (!j.alive || j.a < 0 || j.b < 0) continue;
        const Body& A = bodies[size_t(j.a)];
        const Body& B = bodies[size_t(j.b)];
        const bool da = A.type == BodyType::Dynamic && A.awake >= 0, db = B.type == BodyType::Dynamic && B.awake >= 0;
        if (da && db) unite2(A.awake, B.awake);
        else if (da && B.awake >= 0) marks[size_t(A.awake)] = 1;
        else if (db && A.awake >= 0) marks[size_t(B.awake)] = 1;
    }
    for (int i = 0; i < n; ++i) {
        const Body& b = bodies[size_t(awakeBodies[size_t(i)])];
        if (!ready(b)) marks[size_t(i)] = 1;
    }
    for (int i = 0; i < n; ++i) if (marks[size_t(i)]) marks[size_t(find(i))] = 1;
    // sleepers of one island form a ring, so waking one wakes all
    list.assign(size_t(n), -1);  // last member seen of the island with this root
    bool sent = false;
    for (int i = 0; i < n; ++i) {
        const int root = find(i);
        stats.islands += root == i;
        if (marks[size_t(root)]) continue;
        Body& b = bodies[size_t(awakeBodies[size_t(i)])];
        const int me = awakeBodies[size_t(i)], first = awakeBodies[size_t(root)];
        b.ring = first;  // the newest member closes the ring
        if (list[size_t(root)] >= 0) bodies[size_t(list[size_t(root)])].ring = me;
        list[size_t(root)] = me;
        sent = true;
    }
    if (!sent) return;
    list2.clear();
    for (int i = 0; i < n; ++i) if (!marks[size_t(find(i))]) list2.push_back(awakeBodies[size_t(i)]);
    for (int32_t s : list2) {
        Body& b = bodies[size_t(s)];
        const bool hold = b.sleepTime < p.timeToSleep;  // not still, only far
        const Vec3 v = b.v, w = b.w;
        sleepBody(s);
        if (hold) { b.held = true; b.heldV = v; b.heldW = w; heldBodies.push_back(s); }
    }
    tidy();
}

}  // namespace d3::phys::dim3
