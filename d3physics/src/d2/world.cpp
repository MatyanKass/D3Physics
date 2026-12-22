// D3 Physics 2D rigid bodies: the step, the state, the registry.
// Determinism: fixed iteration order everywhere (numbers, sorted keys), no containers with
// address- or hash-dependent order, only det:: math, threads never decide an order.
#include "d3/physics/d2/world.h"

#include <algorithm>
#include <chrono>
#include <cmath>

#include "d3/core/hash.h"
#include "world_impl.h"

namespace d3::phys::d2 {

Jobs& World::Data::runner() const {
    static Jobs one(1);
    return jobs ? *jobs : one;
}

// ---------------------------------------------------------------- the step

// Which bodies are fast, and are the boxes in the tree still large enough? Asked before the pairs
// are searched, because the user may have changed velocities, and again after the bodies moved.
void World::Data::growBoxes(float dt) {
    const WorldParams& p = *params;
    const int n = int(awakeBodies.size());
    constexpr int kGrain = 128;
    const int count = (n + kGrain - 1) / kGrain;
    Chunk* out = room(count);
    runner().chunks(n, kGrain, [&](int chunk, int first, int last, int) {
        out[chunk].a.clear();
        for (int k = first; k < last; ++k) {
            Body& b = bodies[size_t(awakeBodies[size_t(k)])];
            b.lookAhead = 0;
            if (p.continuous) {
                const float way = (length(b.v) + std::fabs(b.w) * b.inner) * dt;
                if (b.bullet || way > minf(p.fastFraction * b.inner, p.speculativeDistance)) b.lookAhead = way;
            }
            if (b.lookAhead == 0) {
                const Vec2 d = b.c - b.boxC;
                const float dc = b.q.c - b.boxQ.c, ds = b.q.s - b.boxQ.s, most = b.slack;
                const float turn2 = (dc * dc + ds * ds) * b.outer * b.outer;  // (a + b)^2 <= 2 a^2 + 2 b^2
                if (2 * (lengthSq(d) + turn2) < most * most && most > 0) continue;
            }
            placeBoxes(awakeBodies[size_t(k)], &out[chunk].a, dt);
        }
    });
    int changed = 0;
    for (int c = 0; c < count; ++c) changed += int(out[c].a.size());
    if (!changed) return;
    // Many boxes moved: a new tree is cheaper than moving them one by one, and it is a better one.
    // In between, a box that left its place only widens its branch.
    const bool many = changed > 64 && changed * 16 > moving.count();
    const bool renew = many ? (moving.wear() + changed) * 2 > moving.count() : moving.wear() > 3 * moving.count() + 64;
    for (int c = 0; c < count; ++c)
        for (int32_t i : out[c].a) {
            const Shape& s = shapes[size_t(i)];
            if (renew) moving.prepare(s.leaf, s.fat);
            else if (many) moving.enlarge(s.leaf, s.fat);
            else moving.move(s.leaf, s.fat);
            queueShape(i);
        }
    if (renew) moving.rebuild();
}

void World::Data::prepareBodies(float h) {
    const WorldParams& p = *params;
    const size_t n = awakeBodies.size();
    if (state.size() < n + 1) { state.resize(n + 1 + n / 4); drive.resize(state.size()); }
    state[0] = {};
    runner().range(int(n), 256, [&](int b0, int e0, int) {
        for (int k = b0; k < e0; ++k) {
            const Body& b = bodies[size_t(awakeBodies[size_t(k)])];
            BodyState& s = state[size_t(k) + 1];
            BodyDrive& d = drive[size_t(k) + 1];
            s = {b.v.x, b.v.y, b.w, 0, 0, 0, 0, 0};
            d = {{0, 0, 0, 0}, {1, 1, 1, 1}, {}};
            if (b.type != BodyType::Dynamic) continue;
            const float kv = 1.0f / (1.0f + h * b.linearDamping), kw = 1.0f / (1.0f + h * b.angularDamping);
            const Vec2 push = (p.gravity * b.gravityScale + b.force * b.invMass) * (h * kv);
            d.push[0] = push.x; d.push[1] = push.y; d.push[2] = b.torque * b.invI * (h * kw);
            d.damp[0] = d.damp[1] = kv; d.damp[2] = kw;
        }
    });
}

// What the constraints did in the last sub-step (v - v0) is done again right away: normals and
// levers stay the same during the whole step, so this is exactly the usual warm start, for free.
void World::Data::addVelocities(bool first) {
    using namespace simd;
    runner().range(int(awakeBodies.size()), 2048, [&](int b, int e, int) {
        for (int k = b + 1; k <= e; ++k) {
            BodyDrive& d = drive[size_t(k)];
            float* s = &state[size_t(k)].vx;  // the angle in the fourth lane: push 0, damping 1
            const F4 v = load(s), v0 = v * load(d.damp) + load(d.push);
            store(s, first ? v0 : v0 + (v - load(d.v0)));
            store(d.v0, v0);
        }
    });
}

void World::Data::addPositions(float h) {
    using namespace simd;
    runner().range(int(awakeBodies.size()), 2048, [&](int b, int e, int) {
        for (int k = b + 1; k <= e; ++k) {
            BodyState& s = state[size_t(k)];
            s.dx += s.vx * h;
            s.dy += s.vy * h;
            const float a = s.angle += s.w * h, a2 = a * a;
            if (a2 < 0.25f) {
                s.ds = a * (1 - a2 * (1.0f / 6 - a2 * (1.0f / 120 - a2 * (1.0f / 5040))));
                s.dc = -a2 * (0.5f - a2 * (1.0f / 24 - a2 * (1.0f / 720 - a2 * (1.0f / 40320))));
            } else {
                det::sincos(a, s.ds, s.dc);
                s.dc -= 1;
            }
            drive[size_t(k)].v0[3] = a;  // so that addVelocities() leaves it alone
        }
    });
}

// Contacts made ahead of touching know only where the body wanted to go when the step began; one that
// was thrown aside by a collision may still head through a wall. So look once more: which share of
// the way can the middles of its shapes go before they are inside something fixed?
float World::Data::freeWay(const Body& b, Vec2 move) const {
    float best = 1;
    for (int32_t i = b.shape; i >= 0; i = shapes[size_t(i)].next) {
        const Shape& s = shapes[size_t(i)];
        if (s.sensor) continue;
        const Vec2 o = b.c + rotate(b.q, s.at);
        still.ray(o, move, 1, [&](int32_t k) {
            const Shape& t = shapes[size_t(k)];
            const Body& w = bodies[size_t(t.body)];
            float f;
            Vec2 n;
            if (t.sensor || w.type == BodyType::Dynamic || !shouldCollide(i, k)) return 1.0f;
            const Vec2 d = invRotate(w.q, move);
            if (rayShape(t, invRotate(w.q, o - w.c), d, 1, f, n)) best = minf(best, maxf(f + b.inner / dot(n, d), 0.0f));  // n . d < 0
            return 1.0f;
        });
    }
    return best;
}

void World::Data::finishBodies(float dt) {
    const WorldParams& p = *params;
    const float lin2 = p.sleepLinear * p.sleepLinear, ang2 = p.sleepAngular * p.sleepAngular;
    const float hair = 0.05f * p.linearSlop;  // four of them make the slack of a contact, see updateContact()
    runner().range(int(awakeBodies.size()), 256, [&](int first, int last, int) {
        for (int k = first; k < last; ++k) {
            Body& b = bodies[size_t(awakeBodies[size_t(k)])];
            BodyState s = state[size_t(k) + 1];
            if (!finite(s.dx) || !finite(s.dy) || !finite(s.angle) || !finite(s.vx) || !finite(s.vy) || !finite(s.w)) s = {};  // a broken number must not spread
            b.v = {s.vx, s.vy};
            b.w = s.w;
            b.force = {};
            b.torque = 0;
            Vec2 move{s.dx, s.dy};
            if (b.lookAhead > 0 && b.type == BodyType::Dynamic) move = move * freeWay(b, move);
            b.c += move;
            const Rot q = mul(b.q, {1 + s.dc, s.ds});
            const float fix = 1.5f - 0.5f * (q.c * q.c + q.s * q.s);  // one Newton step back to length 1
            b.q = {q.c * fix, q.s * fix};
            b.origin = b.c - rotate(b.q, b.localCenter);
            const float dc = b.q.c - b.stampQ.c, ds = b.q.s - b.stampQ.s, most = minf(hair, 0.005f * maxf(b.inner, 0.005f));
            if (2 * (lengthSq(b.c - b.stampC) + (dc * dc + ds * ds) * b.outer * b.outer) > most * most || b.lookAhead > 0) restamp(awakeBodies[size_t(k)]);
            const float w2 = b.w * b.w;
            const bool calm = b.allowSleep && lengthSq(b.v) < lin2 && w2 < ang2;
            b.sleepTime = calm ? b.sleepTime + dt : 0;
        }
    });
}

void World::Data::step(float dt) {
    using Clock = std::chrono::steady_clock;
    auto ms = [](Clock::time_point a, Clock::time_point b) { return std::chrono::duration<float, std::milli>(b - a).count(); };
    const auto t0 = Clock::now();
    stats = {};
    breaks.clear(); ends.clear();
    ends.swap(laterEnds);
    inStep = true;
    if (!params->enableSleep && sleepers)
        for (size_t i = 0; i < bodies.size(); ++i) if (bodies[i].alive && bodies[i].type == BodyType::Dynamic) wakeBody(int(i));

    tidy();
    growBoxes(dt);
    if (still.wear() > still.count() / 4 + 32) still.rebuild();
    updatePairs();
    tidy();
    const auto t1 = Clock::now();
    collideAll();
    const auto t2 = Clock::now();

    const int n = std::max(1, params->substeps);
    const float h = dt / float(n);
    prepareBodies(h);
    prepareJoints(h);
    solver.build(*this, h);
    BodyState* s = state.data();
    Jobs& run = runner();
    for (int i = 0; i < n; ++i) {
        addVelocities(i == 0);
        if (!jointWork.empty()) warmJoints(i == 0);
        if (i == 0) solver.warm(s, run);
        if (!jointWork.empty()) solveJoints(h, true);
        solver.solve(s, run, true);
        addPositions(h);
        if (!jointWork.empty()) { moveJoints(); solveJoints(h, false); }
        solver.solve(s, run, false);
    }
    solver.bounce(s, run, params->restitutionThreshold);
    solver.store(*this);
    finishJoints(dt);
    lastH = h;
    const auto t3 = Clock::now();

    finishBodies(dt);
    contactEvents();
    growBoxes(dt);
    updateSleep();
    time += dt;
    inStep = false;

    const auto t4 = Clock::now();
    stats.bodies = bodyCount;
    for (int32_t b : awakeBodies) stats.awake += bodies[size_t(b)].type == BodyType::Dynamic;
    stats.pairs = int(contacts.size() - freeContacts.size());
    stats.touching = touching;
    stats.manifolds = solver.manifolds();
    stats.colors = solver.colors();
    stats.blocks = solver.blocks();
    stats.overflow = solver.overflow();
    stats.msPairs = ms(t0, t1);
    stats.msCollide = ms(t1, t2);
    stats.msSolve = ms(t2, t3);
    stats.msFinish = ms(t3, t4);
    stats.msTotal = ms(t0, t4);
}

// ---------------------------------------------------------------- the World object

World::World() : d_(std::make_unique<Data>()) { d_->params = &params; }
World::~World() = default;
World::World(const World& o) : params(o.params), d_(std::make_unique<Data>(*o.d_)) { d_->params = &params; }
World& World::operator=(const World& o) {
    if (this == &o) return *this;
    params = o.params;
    *d_ = *o.d_;
    d_->params = &params;
    return *this;
}
World::World(World&& o) noexcept : World() { *this = std::move(o); }
World& World::operator=(World&& o) noexcept {  // both stay complete worlds
    std::swap(params, o.params);
    d_.swap(o.d_);
    d_->params = &params;
    o.d_->params = &o.params;
    return *this;
}
void World::setJobs(Jobs* jobs) { d_->jobs = jobs; }
void World::step(float dt) { if (dt > 0 && finite(dt)) d_->step(dt); }

int World::bodyCount() const { return d_->bodyCount; }
bool World::isAlive(int b) const { return d_->valid(b); }
uint32_t World::bodyGeneration(int b) const { return b >= 0 && size_t(b) < d_->bodies.size() ? d_->bodies[size_t(b)].gen : 0; }

#define D3_BODY(b, otherwise) if (!d_->valid(b)) return otherwise; Body& B = d_->bodies[size_t(b)]; (void)B
Vec2 World::position(int b) const { D3_BODY(b, {}); return B.origin; }
Vec2 World::centerOfMass(int b) const { D3_BODY(b, {}); return B.c; }
float World::angle(int b) const { D3_BODY(b, 0); return angleOf(B.q); }
Vec2 World::linearVelocity(int b) const { D3_BODY(b, {}); return B.v; }
float World::angularVelocity(int b) const { D3_BODY(b, 0); return B.w; }
float World::mass(int b) const { D3_BODY(b, 0); return B.mass; }
float World::inertia(int b) const { D3_BODY(b, 0); return B.inertia; }
Vec2 World::worldPoint(int b, Vec2 local) const { D3_BODY(b, {}); return B.origin + rotate(B.q, local); }
BodyType World::bodyType(int b) const { D3_BODY(b, BodyType::Static); return B.type; }
bool World::isAwake(int b) const { D3_BODY(b, false); return B.type != BodyType::Dynamic || B.awake >= 0; }
void World::wake(int b) { D3_BODY(b, ); d_->wakeBody(b); }

void World::setTransform(int b, Vec2 p, float angle) {
    D3_BODY(b, );
    if (!finite(p) || !finite(angle)) return;
    d_->wakeTouching(b);
    d_->wakeBody(b);
    B.origin = p;
    B.q = makeRot(angle);
    B.c = B.origin + rotate(B.q, B.localCenter);
    d_->restamp(b);
    d_->placeBoxes(b, nullptr, 0);
    if (B.type != BodyType::Dynamic)
        for (int32_t s = B.shape; s >= 0; s = d_->shapes[size_t(s)].next) if (!d_->shapes[size_t(s)].sensor) d_->wakeOverlapping(s);
}
void World::moveTo(int b, Vec2 p, float angle, float dt) {
    D3_BODY(b, );
    if (!(dt > 0) || !finite(p) || !finite(angle)) return;
    const Rot to = mulT(B.q, makeRot(angle));
    setLinearVelocity(b, (p + rotate(makeRot(angle), B.localCenter) - B.c) * (1 / dt));
    setAngularVelocity(b, det::atan2(to.s, to.c) / dt);
}
void World::setLinearVelocity(int b, Vec2 v) { D3_BODY(b, ); if (B.type != BodyType::Static && finite(v)) { B.v = v; d_->wakeBody(b); } }
void World::setAngularVelocity(int b, float w) { D3_BODY(b, ); if (B.type != BodyType::Static && finite(w)) { B.w = w; d_->wakeBody(b); } }
void World::applyForce(int b, Vec2 f, Vec2 p) {
    D3_BODY(b, );
    if (B.type != BodyType::Dynamic || !finite(f) || !finite(p)) return;
    d_->wakeBody(b);
    B.force += f;
    B.torque += cross(p - B.c, f);
}
void World::applyForceToCenter(int b, Vec2 f) { D3_BODY(b, ); applyForce(b, f, B.c); }
void World::applyTorque(int b, float t) { D3_BODY(b, ); if (B.type == BodyType::Dynamic && finite(t)) { d_->wakeBody(b); B.torque += t; } }
void World::applyImpulse(int b, Vec2 imp, Vec2 p) {
    D3_BODY(b, );
    if (B.type != BodyType::Dynamic || !finite(imp) || !finite(p)) return;
    d_->wakeBody(b);
    B.v += B.invMass * imp;
    B.w += B.invI * cross(p - B.c, imp);
}
int World::awakeCount() const {
    int n = 0;
    for (int32_t b : d_->awakeBodies) n += d_->bodies[size_t(b)].type == BodyType::Dynamic;
    return n;
}

#define D3_SHAPE(s, otherwise) if (!d_->validShape(s)) return otherwise; const Shape& S = d_->shapes[size_t(s)]; const Body& B = d_->bodies[size_t(S.body)]; (void)B
int World::shapeCount() const { return int(d_->shapes.size()); }
bool World::shapeAlive(int s) const { return d_->validShape(s); }
int World::shapeBody(int s) const { D3_SHAPE(s, -1); return S.body; }
int World::shapeMaterial(int s) const { D3_SHAPE(s, -1); return S.def.material; }
ShapeType World::shapeType(int s) const { D3_SHAPE(s, ShapeType::Circle); return S.count ? ShapeType::Polygon : ShapeType::Circle; }
float World::shapeArea(int s) const { D3_SHAPE(s, 0); return S.area; }
Vec2 World::shapeCenter(int s) const { D3_SHAPE(s, {}); return B.origin + rotate(B.q, S.localCenter); }
float World::shapeRadius(int s) const { D3_SHAPE(s, 0); return S.radius; }
int World::shapeVertexCount(int s) const { D3_SHAPE(s, 0); return S.count; }
Vec2 World::shapeVertex(int s, int i) const { D3_SHAPE(s, {}); return i < 0 || i >= S.count ? Vec2{} : B.origin + rotate(B.q, S.localVerts[i]); }
Vec2 World::shapeLow(int s) const { D3_SHAPE(s, {}); return d_->boxOf(S, B).lo; }
Vec2 World::shapeHigh(int s) const { D3_SHAPE(s, {}); return d_->boxOf(S, B).hi; }
bool World::shapeIsSensor(int s) const { D3_SHAPE(s, false); return S.sensor; }

const std::vector<ContactEvent>& World::contactEvents() const { return d_->events; }
const std::vector<TouchingPair>& World::contactEnds() const { return d_->ends; }
const std::vector<HitEvent>& World::hits() const { return d_->hits; }
const std::vector<JointBreakEvent>& World::jointBreaks() const { return d_->breaks; }
int World::contactCount() const { return d_->touching; }
const StepStats& World::stats() const { return d_->stats; }
float World::time() const { return d_->time; }

std::vector<TouchingPair> World::touchingPairs() const {
    std::vector<TouchingPair> out;
    for (const Contact& c : d_->contacts) if (c.flags & kPressed) out.push_back({c.shapeA, c.shapeB, (c.flags & kSensor) != 0});
    std::sort(out.begin(), out.end(), [](const TouchingPair& a, const TouchingPair& b) { return pairKey(a.shapeA, a.shapeB) < pairKey(b.shapeA, b.shapeB); });
    return out;
}

size_t World::memoryBytes() const {
    const Data& d = *d_;
    auto of = [](const auto& v) { return v.capacity() * sizeof(v[0]); };
    size_t n = sizeof(World) + sizeof(Data) + of(d.bodies) + of(d.stamp) + of(d.seat) + of(d.shapes) + of(d.contacts) + of(d.joints) + of(d.freeBodies) + of(d.freeShapes) + of(d.freeContacts) +
               of(d.freeJoints) + of(d.awakeBodies) + of(d.awakeContacts) + of(d.incoming) + of(d.merged) + of(d.deadContacts) + of(d.seekers) + d.moving.bytes() +
               d.still.bytes() + d.pairs.bytes() + d.solver.bytes() + of(d.state) + of(d.drive) + of(d.events) + of(d.hits) + of(d.ends) + of(d.laterEnds) + of(d.live) +
               of(d.newPairs) + of(d.parent) + of(d.list) + of(d.lastOf) + of(d.marks) + of(d.jointWork) + of(d.jointSorted) + of(d.jointColor) + of(d.jointNext) + of(d.chunks);
    for (const Data::Chunk& c : d.chunks) n += of(c.a) + of(c.b) + of(c.live) + of(c.pairs) + of(c.events);
    return n;
}

float World::kineticEnergy() const {
    double e = 0;
    for (const Body& b : d_->bodies)
        if (b.alive && b.type == BodyType::Dynamic) e += 0.5 * double(b.mass) * double(dot(b.v, b.v)) + 0.5 * double(b.inertia) * double(b.w) * double(b.w);
    return float(e);
}
float World::potentialEnergy() const {
    double e = 0;
    for (const Body& b : d_->bodies)
        if (b.alive && b.type == BodyType::Dynamic) e -= double(b.mass) * double(b.gravityScale) * double(dot(params.gravity, b.c));
    return float(e);
}
Vec2 World::linearMomentum() const {
    Vec2 p;
    for (const Body& b : d_->bodies)
        if (b.alive && b.type == BodyType::Dynamic) p += b.mass * b.v;
    return p;
}
float World::angularMomentum(Vec2 about) const {
    double l = 0;
    for (const Body& b : d_->bodies)
        if (b.alive && b.type == BodyType::Dynamic) l += double(b.inertia) * double(b.w) + double(b.mass) * double(cross(b.c - about, b.v));
    return float(l);
}

// ---------------------------------------------------------------- hash, registry

uint64_t World::stateHash() const {
    const Data& d = *d_;
    StateHash h;
    h.u64(d.bodies.size());
    for (const Body& b : d.bodies) {
        h.u8(b.alive ? 1 : 0);
        if (!b.alive) continue;
        for (float f : {b.c.x, b.c.y, b.q.c, b.q.s, b.v.x, b.v.y, b.w, b.sleepTime}) h.f32(f);
        h.u8(b.awake >= 0 ? 1 : 0);
    }
    for (const Contact& c : d.contacts) {
        if (c.shapeA < 0 || !c.count) continue;
        h.u64(pairKey(c.shapeA, c.shapeB));
        for (int k = 0; k < c.count; ++k) { h.u32(c.p[k].id); h.f32(c.p[k].j); }
        h.f32(c.jt); h.f32(c.jr);
    }
    for (const Joint& j : d.joints) {
        if (!j.alive) continue;
        for (float f : {j.m.row[0], j.m.row[1], j.m.row[2], j.m.lower, j.m.upper, j.m.motor, j.m.spring}) h.f32(f);
    }
    h.f32(d.time);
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
    reg.addFloat(prefix + "fastFraction", &params.fastFraction, "1", 0, 10, "A body looks ahead when it moves more than this share of its size per step (or more than speculativeDistance)", O::Tuned);
    reg.addFloat(prefix + "hitSpeed", &params.hitSpeed, "m/s", 0, 1000, "Touching faster than this makes a hit event", O::Tuned);
    ro("stats/bodies", PropType::Int, "1", "Live bodies", [this] { return double(bodyCount()); });
    ro("stats/awake", PropType::Int, "1", "Dynamic bodies that are awake", [this] { return double(awakeCount()); });
    ro("stats/contacts", PropType::Int, "1", "Touching pairs after the last step", [this] { return double(contactCount()); });
    ro("stats/islands", PropType::Int, "1", "Groups of touching bodies, counted when somebody could fall asleep", [this] { return double(stats().islands); });
    ro("stats/joints", PropType::Int, "1", "Joints that worked in the last step", [this] { return double(stats().joints); });
    ro("stats/msPairs", PropType::Float, "ms", "Time of the pair search", [this] { return double(stats().msPairs); });
    ro("stats/msCollide", PropType::Float, "ms", "Time of the narrow phase", [this] { return double(stats().msCollide); });
    ro("stats/msSolve", PropType::Float, "ms", "Time of the solver", [this] { return double(stats().msSolve); });
    ro("stats/msFinish", PropType::Float, "ms", "Time of moving, events and sleep", [this] { return double(stats().msFinish); });
    ro("stats/msTotal", PropType::Float, "ms", "Time of the last step", [this] { return double(stats().msTotal); });
    ro("stats/memory", PropType::Float, "B", "Memory of the world", [this] { return double(memoryBytes()); });
    ro("stats/kineticEnergy", PropType::Float, "J", "Kinetic energy of all dynamic bodies", [this] { return double(kineticEnergy()); });
    ro("stats/potentialEnergy", PropType::Float, "J", "Gravitational potential energy relative to the origin", [this] { return double(potentialEnergy()); });
    ro("stats/time", PropType::Float, "s", "Simulated time", [this] { return double(time()); });
}

}  // namespace d3::phys::d2
