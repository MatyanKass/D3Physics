// Long random sequences of every public call of the 3D world, with good, stale and absurd arguments.
//   test_fuzz3d [first seed] [how many seeds] [steps per seed]
// Two worlds get the same calls, one of them with threads: they must stay equal to the last bit.
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <memory>
#include <vector>

#include "check.h"
#include "d3/core/jobs.h"
#include "d3/core/math.h"
#include "d3/core/registry.h"
#include "d3/physics/d3/world.h"

using namespace d3;
using namespace d3::phys::dim3;

namespace {

struct Fuzz {
    Rng r;
    uint32_t seed;
    int madness;   // share of absurd numbers, per cent
    float size;    // of the playground, m
    Jobs jobs;
    World w[2];
    World saved[2];
    bool haveSaved = false;
    std::vector<int> body, shape, joint;  // every number ever given, dead ones too
    std::vector<std::shared_ptr<const Hull>> hull;
    std::vector<std::shared_ptr<const TriMesh>> mesh;
    std::vector<std::shared_ptr<const HeightField>> field;
    std::vector<std::shared_ptr<const VoxelGrid>> grid;
    long calls = 0;
    int step = 0;
    bool stepped = false;  // step() refuses a dt of nothing; then the counts are those of the step before

    explicit Fuzz(uint32_t s) : r(s * 7919u + 1), seed(s), madness(s % 3 == 0 ? 0 : (s % 3 == 1 ? 2 : 25)), size(s % 4 == 3 ? 40.0f : 5.0f), jobs(2 + int(s % 3)) { w[1].setJobs(&jobs); }

    uint32_t die(uint32_t n) { return uint32_t(r.next() % n); }
    bool chance(uint32_t percent) { return die(100) < percent; }

    float absurd() {
        static const float k[] = {0.0f, -0.0f, -1.0f, 1e-30f, 1e-7f, -1e-3f, 1e5f, 1e7f, 1e15f, 1e30f, 3.4e38f, -3.4e38f, INFINITY, -INFINITY, NAN, 1e-45f};
        return k[die(16)];
    }
    float num(float lo, float hi) { return die(100) < uint32_t(madness) ? absurd() : r.range(lo, hi); }
    Vec3 vec(float s) { const float x = num(-s, s), y = num(-s, s), z = num(-s, s); return {x, y, z}; }
    Vec3 half() { const float x = num(0.1f, 0.8f), y = num(0.1f, 0.8f), z = num(0.1f, 0.8f); return {x, y, z}; }
    DVec3 place() {
        const Vec3 p = vec(size);
        DVec3 d{double(p.x), double(p.y) + double(size) * 0.7, double(p.z)};
        if (madness && chance(1)) d.x = double(absurd()) * 1e30;
        return d;
    }
    Quat turn() { if (chance(uint32_t(madness))) { const float x = absurd(), y = absurd(), z = absurd(), q = absurd(); return {x, y, z, q}; } const Vec3 a = vec(1); return axisAngle(a, num(-3, 3)); }
    int whole(int lo, int hi) { return lo + int(die(uint32_t(hi - lo + 1))); }

    int pick(const std::vector<int>& v) {
        if (v.empty() || chance(3)) { static const int k[] = {-1, -2, 0, 1, 2, 12345, INT32_MAX, INT32_MIN, 1 << 20, (1 << 20) - 1}; return k[die(10)]; }
        if (chance(80)) for (int i = 0; i < 6; ++i) { const int id = v[v.size() - 1 - die(uint32_t(std::min<size_t>(v.size(), 40)))]; if (&v != &body || w[0].alive(id)) return id; }
        return v[die(uint32_t(v.size()))];
    }
    int anyBody() { return pick(body); }

    Filter filter() {
        Filter f;
        if (chance(15)) { f.category = 1u << die(4); f.mask = die(16); f.group = whole(-2, 2); }
        return f;
    }
    BodyDef bodyDef() {
        BodyDef d;
        d.type = chance(75) ? BodyType::Dynamic : (chance(50) ? BodyType::Static : BodyType::Kinematic);
        if (madness > 10 && chance(1)) d.type = BodyType(7);
        d.position = place(); d.rotation = turn();
        if (chance(50)) { d.linearVelocity = vec(chance(10) ? 300.0f : 5.0f); d.angularVelocity = vec(8); }
        d.density = num(100, 5000); d.friction = num(0, 1.5f); d.restitution = num(0, 1); d.gravityScale = chance(90) ? 1.0f : num(-1, 2);
        if (chance(20)) { d.rollingResistance = num(0, 0.1f); d.linearDamping = num(0, 2); d.angularDamping = num(0, 2); }
        d.allowSleep = !chance(5); d.bullet = chance(10); d.sensor = chance(8);
        if (chance(8)) { d.lockLinear = uint8_t(die(9)); d.lockAngular = uint8_t(die(9)); }
        d.material = uint8_t(die(5)); d.filter = filter(); d.userData = r.next();
        return d;
    }
    ShapeDef shapeDef() {
        ShapeDef d;
        d.position = vec(0.6f); d.rotation = turn(); d.density = num(0, 3000); d.friction = num(0, 1); d.restitution = num(0, 1); d.rollingResistance = chance(10) ? num(0, 0.1f) : 0.0f;
        d.surfaceVelocity = chance(10) ? vec(3) : Vec3{}; d.sensor = chance(10); d.filter = filter();
        return d;
    }
    QueryFilter question() {
        QueryFilter q;
        if (chance(20)) { q.category = die(16); q.mask = die(16); q.sensors = chance(50); q.ignoreBody = anyBody(); }
        return q;
    }

    // The same call to both worlds; what they answer must agree.
    template <class F>
    auto both(const char* what, F&& f) {
        ++calls;
        auto a = f(w[0]);
        auto b = f(w[1]);
        CHECK(a == b, "seed %u, step %d: %s answers differently with threads", seed, step, what);
        return a;
    }
    template <class F> void tell(F&& f) { ++calls; f(w[0]); f(w[1]); }

    void cook() {
        for (int i = 0; i < 4; ++i) {
            std::vector<Vec3> p;
            const int n = whole(0, 30);
            for (int k = 0; k < n; ++k) { Vec3 v = vec(0.5f); if (i == 1) v.y = std::round(v.y); p.push_back(v); }
            hull.push_back(buildHull(p.data(), n, whole(-1, 70)));
            if (hull.back() && chance(50)) { const Vec3 at = vec(1); hull.push_back(clipHull(*hull.back(), at, num(-0.3f, 0.3f))); }
        }
        for (const bool cone : {false, true}) {  // one draw per statement: compilers order arguments differently
            const float a = num(0.1f, 0.5f), b = num(0.1f, cone ? 0.9f : 0.5f);
            const int sides = whole(-3, 80);
            hull.push_back(cone ? makeConeHull(a, b, sides) : makeCylinderHull(a, b, sides));
        }
        hull.push_back(nullptr);
        for (int i = 0; i < 2; ++i) {
            const int n = whole(1, 12);
            std::vector<Vec3> v;
            std::vector<uint32_t> t;
            for (int z = 0; z <= n; ++z) for (int x = 0; x <= n; ++x) { const float y = num(-0.3f, 0.3f); v.push_back({float(x) - 0.5f * float(n), y, float(z) - 0.5f * float(n)}); }
            for (int z = 0; z < n; ++z) for (int x = 0; x < n; ++x) {
                const uint32_t a = uint32_t(z * (n + 1) + x), b = a + 1, c = a + uint32_t(n) + 1;
                for (uint32_t k : {a, c, b, b, c, c + 1}) t.push_back(madness > 10 && chance(1) ? uint32_t(r.next()) : k);
            }
            mesh.push_back(buildMesh(v.data(), int(v.size()), t.data(), int(t.size() / 3)));
            const int nx = whole(0, 14), nz = whole(0, 14);
            std::vector<float> h;
            for (int k = 0; k < nx * nz; ++k) h.push_back(num(-0.4f, 0.4f));
            std::vector<uint8_t> m;
            if (chance(50)) for (int k = 0; k < (nx - 1) * (nz - 1); ++k) m.push_back(chance(10) ? 255 : uint8_t(die(4)));
            field.push_back(makeHeightField(nx, nz, num(0.3f, 1.5f), h, m));
            auto g = std::make_shared<VoxelGrid>();
            g->nx = whole(0, 8); g->ny = whole(1, 4); g->nz = whole(1, 8); g->cell = num(0.3f, 1);
            g->solid.resize(size_t(g->nx * g->ny * g->nz) + (madness > 10 && chance(10) ? 1u : 0u));
            for (uint8_t& c : g->solid) c = chance(60) ? uint8_t(1 + die(3)) : uint8_t(0);
            grid.push_back(g);
        }
        mesh.push_back(nullptr); field.push_back(nullptr); grid.push_back(nullptr);
    }
    template <class T> const T& one(const std::vector<T>& v) { return v[die(uint32_t(v.size()))]; }

    void create() {
        BodyDef d = bodyDef();
        const Vec3 h = half();
        const float a = num(0.1f, 0.6f), b = num(0, 0.6f);
        const auto& hu = one(hull); const auto& me = one(mesh); const auto& fi = one(field); const auto& gr = one(grid);
        const uint32_t kind = die(100);
        if (kind >= 88 && chance(80)) d.type = chance(80) ? BodyType::Static : BodyType::Kinematic;
        if (kind >= 88) d.position.y *= 0.2;
        Vec3 up = vec(1);
        if (kind >= 98 && chance(90)) { up = Vec3{up.x * 0.3f, 1, up.z * 0.3f}; d.rotation = {}; d.position.y = 0; }  // two planes against each other leave no room for anybody
        const int id = both("add", [&](World& u) {
            if (kind < 30) return u.addBox(d, h);
            if (kind < 50) return u.addSphere(d, a);
            if (kind < 65) return u.addCapsule(d, b, a);
            if (kind < 85) return u.addHull(d, hu);
            if (kind < 88) return u.createBody(d);
            if (kind < 91) return u.addMesh(d, me);
            if (kind < 94) return u.addHeightField(d, fi);
            if (kind < 98) return u.addVoxels(d, gr);
            return u.addPlane(d, up);
        });
        if (id >= 0) { body.push_back(id); for (int s : w[0].shapes(id)) shape.push_back(s); }
    }
    void attach() {
        const int b = anyBody();
        const ShapeDef d = shapeDef();
        const Vec3 h = half(), up = vec(1);
        const float a = num(0.1f, 0.6f), l = num(0, 0.6f);
        const auto& hu = one(hull); const auto& me = one(mesh); const auto& fi = one(field); const auto& gr = one(grid);
        const uint32_t kind = die(100);
        const int id = both("attach", [&](World& u) {
            if (kind < 30) return u.attachBox(b, d, h);
            if (kind < 50) return u.attachSphere(b, d, a);
            if (kind < 65) return u.attachCapsule(b, d, l, a);
            if (kind < 85) return u.attachHull(b, d, hu);
            if (kind < 89) return u.attachMesh(b, d, me);
            if (kind < 93) return u.attachHeightField(b, d, fi);
            if (kind < 97) return u.attachVoxels(b, d, gr);
            return u.attachPlane(b, d, up);
        });
        if (id >= 0) shape.push_back(id);
    }
    void link() {
        JointDef d;
        d.type = JointType(die(madness > 10 ? 8 : 7));
        d.bodyA = anyBody(); d.bodyB = chance(25) ? -1 : anyBody();
        // mostly near one of the bodies, or everything is torn from the start
        d.anchorA = chance(85) && w[0].alive(d.bodyA) ? moved3(w[0].worldPosition(d.bodyA), vec(0.7f)) : place();
        d.anchorB = chance(85) && w[0].alive(d.bodyB) ? moved3(w[0].worldPosition(d.bodyB), vec(0.7f)) : place();
        d.axis = vec(1); d.axis2 = vec(1); d.collideConnected = chance(20);
        d.limit = chance(40); d.lower = num(-1, 0.2f); d.upper = num(-0.2f, 1);
        d.motor = chance(30); d.motorSpeed = num(-5, 5); d.motorForce = num(0, 5000);
        if (chance(30)) { d.springHertz = num(0, 15); d.springDamping = num(0, 2); d.springTarget = num(-1, 1); }
        if (chance(40)) d.coneAngle = num(0, 3);
        d.twistLimit = chance(30); d.twistLower = num(-2, 0.1f); d.twistUpper = num(-0.1f, 2);
        if (chance(30)) d.length = num(0, 3);
        d.rope = chance(30); d.maxForce = num(0, 1e4f); d.maxTorque = num(0, 1e4f);
        if (chance(15)) d.breakForce = num(10, 1e5f);
        if (chance(15)) d.breakTorque = num(10, 1e5f);
        const int id = both("createJoint", [&](World& u) { return u.createJoint(d); });
        if (id >= 0) joint.push_back(id);
    }
    static DVec3 moved3(const DVec3& p, Vec3 d) { return {p.x + double(d.x), p.y + double(d.y), p.z + double(d.z)}; }

    void change() {
        const int b = anyBody(), s = pick(shape), j = pick(joint);
        const Vec3 v = vec(6), v2 = vec(6);
        const DVec3 p = chance(70) && w[0].alive(b) ? moved3(w[0].worldPosition(b), vec(0.5f)) : place();
        const Quat q = turn();
        const float x = num(-2, 2), y = num(0, 3), big = num(0, 5000);
        const bool on = chance(50);
        const Filter f = filter();
        const int cx = whole(-1, 8), cy = whole(-1, 4), cz = whole(-1, 8);
        const uint8_t mat = uint8_t(die(3));
        switch (die(36)) {
            case 0: if (chance(30)) tell([&](World& u) { u.destroyBody(b); }); break;
            case 1: if (chance(30)) tell([&](World& u) { u.detachShape(s); }); break;
            case 2: tell([&](World& u) { u.setFriction(s, y); }); break;
            case 3: tell([&](World& u) { u.setRestitution(s, y * 0.3f); }); break;
            case 4: tell([&](World& u) { u.setSurfaceVelocity(s, v); }); break;
            case 5: tell([&](World& u) { u.setFilter(s, f); }); break;
            case 6: case 7: tell([&](World& u) { u.setVoxel(s, cx, cy, cz, mat); }); break;
            case 8: tell([&](World& u) { u.setMass(b, big); }); break;
            case 9: case 10: tell([&](World& u) { u.setLinearVelocity(b, v); }); break;
            case 11: tell([&](World& u) { u.setAngularVelocity(b, v); }); break;
            case 12: tell([&](World& u) { u.setTransform(b, p, q); }); break;
            case 13: case 14: tell([&](World& u) { u.moveTo(b, p, q, 1 / 60.0f); }); break;
            case 15: { const BodyType t = BodyType(die(madness > 10 ? 4 : 3)); tell([&](World& u) { u.setBodyType(b, t); if (on) u.setBodyType(b, BodyType::Dynamic); }); break; }
            case 16: tell([&](World& u) { u.setGravityScale(b, x); }); break;
            case 17: tell([&](World& u) { u.setDamping(b, y, y); }); break;
            case 18: tell([&](World& u) { u.setUserData(b, uint64_t(cx)); }); break;
            case 19: tell([&](World& u) { u.wake(b); }); break;
            case 20: tell([&](World& u) { u.sleep(b); }); break;
            case 21: tell([&](World& u) { u.applyForce(b, v * big, p); u.applyForce(b, v2 * big); }); break;
            case 22: tell([&](World& u) { u.applyTorque(b, v * big); }); break;
            case 23: tell([&](World& u) { u.applyImpulse(b, v * y * 10, p); }); break;
            case 24: tell([&](World& u) { u.applyAngularImpulse(b, v * y); }); break;
            case 25: { const QueryFilter qf = question(); tell([&](World& u) { u.explode(p, y, big, qf); }); break; }
            case 26: if (chance(40)) tell([&](World& u) { u.destroyJoint(j); }); break;
            case 27: tell([&](World& u) { u.setJointMotor(j, on, v.x, big); }); break;
            case 28: tell([&](World& u) { u.setJointLimit(j, on, v.x * 0.2f, v.y * 0.2f); }); break;
            case 29: tell([&](World& u) { u.setJointSpring(j, y * 5, y, x); }); break;
            case 30: tell([&](World& u) { u.setMotorTarget(j, p, q); }); break;
            case 31: tell([&](World& u) { u.setWheelSteer(j, x); }); break;
            case 32: {  // a parameter, through the registry or by hand
                if (madness < 10) break;
                const uint32_t which = die(12);
                const float n = num(0, 50);
                const Vec3 g = vec(15);
                tell([&](World& u) {
                    WorldParams& o = u.params;
                    switch (which) {
                        case 0: o.gravity = g; break;
                        case 1: o.substeps = cx; break;
                        case 2: o.contactHertz = n; break;
                        case 3: o.contactPushout = n; break;
                        case 4: o.linearSlop = n * 0.001f; break;
                        case 5: o.speculativeDistance = n * 0.002f; break;
                        case 6: o.jointHertz = n; break;
                        case 7: o.sleepLinear = n * 0.01f; break;
                        case 8: o.timeToSleep = n * 0.1f; break;
                        case 9: o.fastFraction = n * 0.02f; break;
                        case 10: o.maxLinearSpeed = n * 20; break;
                        default: o.contactDampingRatio = n; break;
                    }
                });
                break;
            }
            case 33: { const float h = num(-1, 1); tell([&](World& u) { u.params.groundPlane = on; u.params.groundHeight = h; }); break; }
            case 34: tell([&](World& u) { if (on) u.params.enableSleep = !u.params.enableSleep; else u.params.continuous = !u.params.continuous; }); break;
            default:
                if (chance(20)) {  // back in time, or into a copy
                    if (haveSaved && chance(50)) { w[0] = saved[0]; w[1] = saved[1]; w[1].setJobs(&jobs); }
                    else { saved[0] = w[0]; saved[1] = w[1]; saved[1].setJobs(nullptr); haveSaved = true; }
                }
        }
    }

    static uint32_t bits(float f) { uint32_t u; std::memcpy(&u, &f, 4); return f != f ? 1u : u; }
    void ask() {
        const DVec3 o = place();
        const Vec3 d = vec(chance(50) ? 3.0f : 30.0f);
        const Quat q = turn();
        const QueryFilter f = question();
        QueryShape s;
        const Vec3 h = half();
        const float a = num(0.05f, 1), l = num(0, 1);
        switch (die(5)) { case 0: s = QueryShape::sphere(a); break; case 1: s = QueryShape::box(h); break; case 2: s = QueryShape::capsule(l, a); break; case 3: s.type = ShapeType::Hull; s.hull = one(hull); break; default: s.type = ShapeType(die(10)); break; }
        auto check = [&](World& u, const RayHit& x, const char* what) {
            if (!x.hit) return 0u;
            CHECK(x.fraction >= 0 && x.fraction <= 1 && finite(x.point) && std::fabs(length(x.normal) - 1) < 1e-3f + (x.fraction == 0 ? 2.0f : 0.0f), "seed %u, step %d: %s gives fraction %g, normal %g %g %g, point %g %g %g", seed, step, what, x.fraction, x.normal.x, x.normal.y, x.normal.z, x.point.x, x.point.y, x.point.z);
            CHECK(x.body == -1 || (u.alive(x.body) && u.shapeBody(x.shape) == x.body && x.body != f.ignoreBody), "seed %u, step %d: %s finds body %d, shape %d", seed, step, what, x.body, x.shape);
            return bits(x.fraction) ^ uint32_t(x.body);
        };
        both("raycast", [&](World& u) { return check(u, u.raycast(o, d, f), "ray"); });
        both("raycastAll", [&](World& u) { uint32_t n = 0; float last = 0; for (const RayHit& x : u.raycastAll(o, d, f)) { n = n * 31 + check(u, x, "ray"); CHECK(x.fraction >= last, "seed %u: rays not in order", seed); last = x.fraction; } return n; });
        both("sweep", [&](World& u) { return check(u, u.sweep(s, o, q, d, f), "sweep"); });
        auto alive = [&](World& u, const std::vector<int>& ids) { uint32_t n = 0; for (int b : ids) { CHECK(b == -1 || u.alive(b), "seed %u, step %d: an overlap with dead body %d", seed, step, b); n = n * 31 + uint32_t(b); } return n; };
        both("overlap", [&](World& u) { return alive(u, u.overlap(s, o, q, f)); });
        both("overlapBox", [&](World& u) { return alive(u, u.overlapBox({toVec3(o) - h, toVec3(o) + h}, f)); });
        both("closestPoint", [&](World& u) { const Closest c = u.closestPoint(o, a * 5, f); CHECK(!c.found || (c.distance >= 0 && finite(c.point)), "seed %u, step %d: closest point at %g", seed, step, c.distance); return c.found ? bits(c.distance) ^ uint32_t(c.body) : 0u; });
        const int b = anyBody(), b2 = anyBody(), sh = pick(shape), j = pick(joint);
        both("getters", [&](World& u) {
            const Vec3 all = u.position(b) + u.positionFrom(b, o) * 0 + u.linearVelocity(b) + u.angularVelocity(b) + u.velocityAt(b, {0, 0, 0}) + u.halfExtents(b) + u.jointAnchorA(j) + u.jointAnchorB(j);
            const BodyForces fo = u.forces(b);
            return bits(all.x) ^ bits(u.mass(b)) ^ bits(u.radius(b)) ^ bits(u.jointPosition(j)) ^ bits(u.jointForce(j)) ^ bits(u.jointTorque(j)) ^ bits(fo.contact.y) ^ uint32_t(u.shapes(b).size()) ^ uint32_t(u.shapeBody(sh)) ^
                   uint32_t(u.bodyType(b)) ^ uint32_t(u.shapeType(b)) ^ uint32_t(u.shapeKind(sh)) ^ uint32_t(u.material(sh)) ^ uint32_t(u.userData(b)) ^ uint32_t(u.voxels(sh) != nullptr) ^ uint32_t(u.isAwake(b)) ^ bits(float(u.centerOfMass(b).x)) ^
                   uint32_t(u.explainContact(b, b2).size()) ^ uint32_t(u.whyNotColliding(b, b2).size()) ^ uint32_t(u.contactPoints(b, b2)) ^ bits(u.bounds(b).lo.x) ^ uint32_t(u.contacts(b).size());
        });
    }

    void invariants() {
        World& u = w[0];
        const std::vector<int> ids = u.bodies();
        CHECK(int(ids.size()) == u.bodyCount(), "seed %u, step %d: %zu bodies, bodyCount %d", seed, step, ids.size(), u.bodyCount());
        int awake = 0;
        for (int b : ids) {
            const DVec3 x = u.worldPosition(b);
            const Quat q = u.rotation(b);
            const Aabb box = u.bounds(b);
            const bool fine = std::isfinite(x.x + x.y + x.z) && finite(u.linearVelocity(b)) && finite(u.angularVelocity(b)) && std::fabs(q.x * q.x + q.y * q.y + q.z * q.z + q.w * q.w - 1) < 1e-3f;
            CHECK(u.alive(b) && fine, "seed %u, step %d: body %d is at %g %g %g, turned %g %g %g %g, v %g, w %g", seed, step, b, x.x, x.y, x.z, q.x, q.y, q.z, q.w, length(u.linearVelocity(b)), length(u.angularVelocity(b)));
            CHECK(u.shapes(b).empty() || (box.lo.x <= box.hi.x && box.lo.y <= box.hi.y && box.lo.z <= box.hi.z), "seed %u, step %d: body %d is inside out", seed, step, b);
            CHECK(u.mass(b) >= 0 && std::isfinite(u.mass(b)), "seed %u, step %d: body %d weighs %g", seed, step, b, u.mass(b));
            for (int s : u.shapes(b)) CHECK(u.shapeBody(s) == b, "seed %u, step %d: shape %d belongs to %d, not %d", seed, step, s, u.shapeBody(s), b);
            awake += u.isAwake(b) && u.bodyType(b) == BodyType::Dynamic;
        }
        CHECK(u.awakeCount() >= awake && u.awakeCount() <= int(ids.size()), "seed %u, step %d: awakeCount %d, %d dynamic bodies awake", seed, step, u.awakeCount(), awake);
        auto living = [&](int b) { return b == -1 || u.alive(b); };
        for (const TouchEvent& e : u.touchBegins()) CHECK(living(e.bodyA) && living(e.bodyB) && e.bodyA != e.bodyB, "seed %u, step %d: %d and %d begin to touch", seed, step, e.bodyA, e.bodyB);
        for (const HitEvent& e : u.hits()) CHECK(living(e.bodyA) && living(e.bodyB) && e.speed > 0 && std::isfinite(e.speed) && std::isfinite(e.impulse) && finite(e.point) && finite(e.normal), "seed %u, step %d: hit of %d and %d with %g m/s, %g N*s", seed, step, e.bodyA, e.bodyB, e.speed, e.impulse);
        for (const SensorEvent& e : u.sensorEvents()) CHECK(!e.entered || (living(e.sensorBody) && living(e.body)), "seed %u, step %d: %d enters sensor %d", seed, step, e.body, e.sensorBody);
        for (const JointBreakEvent& e : u.jointBreaks()) CHECK(!u.jointAlive(e.joint) && (e.force > 0 || e.torque > 0), "seed %u, step %d: joint %d broke with %g N and lives %d", seed, step, e.joint, e.force, u.jointAlive(e.joint));
        const std::vector<ContactView> all = u.contacts();
        size_t pairs = 0;
        for (const ContactView& c : all) {
            CHECK(living(c.bodyA) && living(c.bodyB) && c.count >= 1 && c.count <= 4 && std::fabs(length(c.normal) - 1) < 1e-3f && c.normalImpulse >= 0 && std::isfinite(c.normalImpulse) && std::isfinite(c.frictionImpulse),
                  "seed %u, step %d: contact of %d and %d: %d points, normal %g, impulse %g, friction %g", seed, step, c.bodyA, c.bodyB, c.count, length(c.normal), c.normalImpulse, c.frictionImpulse);
        }
        for (size_t i = 0; i < all.size(); ++i) pairs += i == 0 || all[i].shapeA != all[i - 1].shapeA || all[i].shapeB != all[i - 1].shapeB;
        CHECK(!stepped || int(pairs) <= u.contactCount(), "seed %u, step %d: contactCount %d, %zu contacts listed", seed, step, u.contactCount(), all.size());
        int joints = 0;
        std::vector<int> known = joint;
        std::sort(known.begin(), known.end());
        known.erase(std::unique(known.begin(), known.end()), known.end());
        for (int j : known) joints += u.jointAlive(j);
        CHECK(joints == u.jointCount(), "seed %u, step %d: %d joints alive, jointCount %d", seed, step, joints, u.jointCount());
        CHECK(std::isfinite(u.kineticEnergy()) || madness > 0, "seed %u, step %d: kinetic energy %g", seed, step, u.kineticEnergy());
        CHECK(w[0].stateHash() == w[1].stateHash(), "seed %u, step %d: %d threads give different bits", seed, step, jobs.threads());
    }

    uint64_t run(int steps) {
        const bool ground = chance(70);
        tell([&](World& u) { u.params.groundPlane = ground; });
        cook();
        for (int i = 0; i < 25; ++i) create();
        const int crowd = seed % 5 == 0 ? 300 : 80;
        const int before = g_fails;
        for (step = 0; step < steps && g_fails - before < 5; ++step) {
            const int n = whole(0, 5);
            for (int i = 0; i < n; ++i) {
                const uint32_t what = die(100);
                if (what < 22 && w[0].bodyCount() < crowd) create();
                else if (what < 28) attach();
                else if (what < 42) link();
                else if (what < 88) change();
                else ask();
            }
            if (w[0].bodyCount() >= crowd && chance(30)) { const int b = anyBody(); tell([&](World& u) { u.destroyBody(b); }); }
            float dt = 1 / 60.0f;
            if (madness > 10 && chance(4)) dt = num(0, 0.1f);
            tell([&](World& u) { u.step(dt); });
            stepped = dt > 1e-6f;
            if (step % 4 == 0 || steps < 50) invariants();
        }
        if (g_fails == before) invariants();
        else { for (int k = 0; k < 2; ++k) w[k].setJobs(nullptr); std::printf("  repeat with: test_fuzz3d %u 1 %d\n", seed, steps); }
        w[1].setJobs(nullptr);
        return w[0].stateHash();
    }
};

}  // namespace

int main(int argc, char** argv) {
    const uint32_t first = argc > 1 ? uint32_t(std::strtoul(argv[1], nullptr, 10)) : 1;
    const int seeds = argc > 2 ? std::atoi(argv[2]) : 40, steps = argc > 3 ? std::atoi(argv[3]) : 300;
    uint64_t all = 0;
    long calls = 0;
    for (int i = 0; i < seeds; ++i) {
        auto f = std::make_unique<Fuzz>(first + uint32_t(i));
        const uint64_t h = f->run(steps);
        all = all * 1099511628211ULL ^ h;
        calls += f->calls;
        if (argc > 4) { std::printf("seed %u: %016llx\n", first + uint32_t(i), (unsigned long long)h); std::fflush(stdout); }
    }
    std::printf("%d seeds, %ld calls\n3D fuzz hash: 0x%016llx\n", seeds, calls, (unsigned long long)all);
    if (argc <= 1) CHECK(all == 0x81a5f6376faa193cULL, "fuzz: hash differs from golden");
    return finish("fuzz3d");
}
