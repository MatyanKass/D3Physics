// The 3D world against school physics, against brute force, and against itself (threads, snapshots,
// places far from the origin). Joints: test_joints3d.cpp; the basics: test_world3d.cpp.
#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdlib>
#include <new>
#include <vector>

#include "check.h"
#include "d3/core/jobs.h"
#include "d3/core/math.h"
#include "d3/physics/d3/world.h"

// counts what a step allocates
static std::atomic<long> g_allocations{0};
void* operator new(size_t n) { ++g_allocations; if (void* p = std::malloc(n ? n : 1)) return p; throw std::bad_alloc(); }
void* operator new(size_t n, const std::nothrow_t&) noexcept { ++g_allocations; return std::malloc(n ? n : 1); }
void operator delete(void* p) noexcept { std::free(p); }
void operator delete(void* p, size_t) noexcept { std::free(p); }

using namespace d3;
using namespace d3::phys::dim3;

// s, m/s^2
static const float kDt = 1 / 60.0f, kG = 9.81f;

static DVec3 operator+(const DVec3& a, const DVec3& b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
static BodyDef at(double x, double y, double z) { BodyDef d; d.position = {x, y, z}; return d; }
static BodyDef fixed(double x, double y, double z) { BodyDef d = at(x, y, z); d.type = BodyType::Static; return d; }
static BodyDef lift(double x, double y, double z) { BodyDef d = at(x, y, z); d.type = BodyType::Kinematic; return d; }
static void run(World& w, int steps) { for (int i = 0; i < steps; ++i) w.step(kDt); }
static float energy(const World& w) { return w.kineticEnergy() + w.potentialEnergy(); }
static Vec3 anyDirection(Rng& r) {
    for (;;) {
        const float x = r.range(-1, 1), y = r.range(-1, 1), z = r.range(-1, 1);
        const Vec3 v{x, y, z};
        if (lengthSq(v) > 0.01f && lengthSq(v) < 1) return normalize(v);
    }
}
static Vec3 anyPoint(Rng& r, float size) { const float x = r.range(-size, size), y = r.range(-size, size), z = r.range(-size, size); return {x, y, z}; }

// ---------------------------------------------------------------- standing, sliding, rolling

static void slabs() {
    // A thin slab on edge, leaning: the centre of mass over the edge is the watershed, atan(t / h).
    for (float share : {0.85f, 1.15f}) {
        World w; w.params.groundPlane = true;
        const float t = 0.05f, h = 0.4f, lean = share * std::atan(t / h);
        BodyDef d; d.friction = 1;
        d.rotation = axisAngle({0, 0, 1}, -lean);
        const Vec3 corner = rotate(d.rotation, {t, -h, 0});  // stands on this edge
        d.position = Vec3{0, 0, 0} - corner;
        const int b = w.addBox(d, {t, h, 0.3f});
        run(w, 240);
        const float up = rotate(w.rotation(b), {0, 1, 0}).y;
        CHECK(share < 1 ? up > 0.999f : up < 0.05f, "slab leaning %g of the critical angle: up.y %g", share, up);
    }
    // A thin plate flat on a slope holds until tan(angle) = friction.
    for (float share : {0.95f, 1.05f}) {
        World w;
        const float mu = 0.5f, a = std::atan(mu) * share;
        const Quat q = axisAngle({0, 0, 1}, -a);
        BodyDef g = fixed(0, 0, 0); g.rotation = q; g.friction = mu; g.position = rotate(q, {0, -0.5f, 0});
        w.addBox(g, {20, 0.5f, 5});
        BodyDef d; d.rotation = q; d.friction = mu; d.position = rotate(q, {0, 0.01f, 0});
        const int b = w.addBox(d, {0.4f, 0.01f, 0.4f});
        run(w, 180);
        const float s = length(w.position(b) - toVec3(d.position)), want = 0.5f * kG * (std::sin(a) - mu * std::cos(a)) * 9;
        CHECK(share < 1 ? s < 0.01f : std::fabs(s - want) < 0.1f * want, "plate at %g of the friction angle: %g m in 3 s, expected %g", share, s, share < 1 ? 0 : want);
    }
}

static void dominoes() {
    World w; w.params.groundPlane = true;
    const int n = 24;
    const float gap = 0.03f;  // a domino is 4.8 cm high, 0.8 cm thick
    std::vector<int> d;
    for (int i = 0; i < n; ++i) d.push_back(w.addBox(at(gap * i, 0.024, 0), {0.004f, 0.024f, 0.012f}));
    run(w, 60);
    int standing = 0;
    for (int b : d) standing += rotate(w.rotation(b), {0, 1, 0}).y > 0.99f;
    CHECK(standing == n, "only %d of %d dominoes stand", standing, n);
    w.applyImpulse(d[0], {0.3f * w.mass(d[0]), 0, 0}, w.worldPosition(d[0]) + DVec3(0, 0.02, 0));
    int last = -1;
    for (int i = 0; i < 300 && last < 0; ++i) { w.step(kDt); if (rotate(w.rotation(d[n - 1]), {0, 1, 0}).y < 0.9f) last = i; }
    run(w, 60);
    int fallen = 0;
    for (int b : d) fallen += rotate(w.rotation(b), {0, 1, 0}).y < 0.9f;
    // measured waves run at about sqrt(g h) = 0.7 m/s and up to twice that
    const float speed = gap * (n - 1) / (float(last) * kDt), scale = std::sqrt(kG * 0.048f);
    CHECK(last > 0 && fallen == n, "%d of %d dominoes fell", fallen, n);
    CHECK(speed > 0.5f * scale && speed < 3 * scale, "domino wave %g m/s, sqrt(g h) = %g", speed, scale);
}

static void inclines() {
    const float a = 0.4f;
    const Quat q = axisAngle({0, 0, 1}, -a);
    const Vec3 along = rotate(q, {1, 0, 0}), up = rotate(q, {0, 1, 0});
    auto travel = [&](int kind, float mu) {
        World w;
        BodyDef g = fixed(0, 0, 0); g.rotation = q; g.friction = mu; g.position = up * -1;
        w.addBox(g, {60, 1, 5});
        BodyDef d; d.friction = mu; d.rotation = q;
        int b;
        if (kind == 0) { d.position = up * 0.3f; b = w.addBox(d, {0.3f, 0.3f, 0.3f}); }
        else if (kind == 1) { d.position = up * 0.3f; b = w.addSphere(d, 0.3f); }
        else { d.position = up * 0.2f; d.rotation = axisAngle({1, 0, 0}, 0.5f * kPi); b = w.addCapsule(d, 0.5f, 0.2f); }  // lies across the slope
        run(w, 30);
        const float v0 = dot(w.linearVelocity(b), along);
        run(w, 60);
        return dot(w.linearVelocity(b), along) - v0;
    };
    const float s = kG * std::sin(a), c = kG * std::cos(a);
    float got = travel(0, 0.2f), want = s - 0.2f * c;
    CHECK(std::fabs(got - want) < 0.02f * want, "sliding box: %g m/s^2, expected %g", got, want);
    got = travel(1, 0.8f); want = s * 5 / 7;
    CHECK(std::fabs(got - want) < 0.02f * want, "rolling ball: %g m/s^2, expected %g", got, want);
    got = travel(1, 0.05f); want = s - 0.05f * c;  // tan(a) > 3.5 mu: it slips
    CHECK(std::fabs(got - want) < 0.02f * want, "slipping ball: %g m/s^2, expected %g", got, want);
    {   // capsule: cylinder of length 2h plus a ball
        const float r = 0.2f, h = 0.5f, mc = kPi * r * r * 2 * h, ms = 4.0f / 3 * kPi * r * r * r;
        const float k = (0.5f * mc + 0.4f * ms) / (mc + ms);  // I / (m r^2)
        got = travel(2, 0.8f); want = s / (1 + k);
        CHECK(std::fabs(got - want) < 0.02f * want, "rolling capsule: %g m/s^2, expected %g", got, want);
    }
}

static void surfaces() {
    {   // conveyor: mu g until the speed of the belt, then along with it
        World w; w.params.gravity = {0, -kG, 0};
        BodyDef g = fixed(0, -0.5, 0); g.friction = 0.4f;
        const int belt = w.addBox(g, {50, 0.5f, 50});
        w.setSurfaceVelocity(w.shapes(belt)[0], {2, 0, 0});
        BodyDef d = at(0, 0.25, 0); d.friction = 0.4f;
        const int b = w.addBox(d, {0.25f, 0.25f, 0.25f});
        run(w, 15);
        CHECK(std::fabs(w.linearVelocity(b).x - 0.4f * kG * 0.25f) < 0.05f, "belt: %g m/s after 0.25 s, expected %g", w.linearVelocity(b).x, 0.1f * kG);
        run(w, 105);
        CHECK(std::fabs(w.linearVelocity(b).x - 2) < 0.01f, "belt: %g m/s, expected 2", w.linearVelocity(b).x);
        // turned belt: the velocity is in the frame of its body
        w.setTransform(belt, {0, -0.5, 0}, axisAngle({0, 1, 0}, 0.5f * kPi));
        run(w, 120);
        CHECK(std::fabs(w.linearVelocity(b).z + 2) < 0.02f && std::fabs(w.linearVelocity(b).x) < 0.02f, "turned belt: %g %g", w.linearVelocity(b).x, w.linearVelocity(b).z);
    }
    {   // a ball on grass: rolls v^2 / (2 a), a = 5/7 c g for the resistance c (share of the radius)
        World w; w.params.groundPlane = true;
        BodyDef d = at(0, 0.2, 0); d.rollingResistance = 0.05f; d.linearVelocity = {3, 0, 0}; d.angularVelocity = {0, 0, -15};
        const int b = w.addSphere(d, 0.2f);
        run(w, 900);
        const float want = 9 / (2 * 5.0f / 7 * 0.05f * kG);
        CHECK(std::fabs(w.position(b).x - want) < 0.03f * want && length(w.linearVelocity(b)) < 1e-3f, "ball on grass: %g m, expected %g; still %g m/s", w.position(b).x, want, length(w.linearVelocity(b)));
        CHECK(!w.isAwake(b), "the ball on grass does not fall asleep");
        // the same when it is the grass that has the resistance, whatever it is made of
        const uint32_t two[6] = {0, 1, 2, 0, 2, 3};
        const Vec3 corner[4] = {{-20, 0, -20}, {-20, 0, 20}, {20, 0, 20}, {20, 0, -20}};
        for (int kind = 0; kind < 3; ++kind) {
            World g;
            BodyDef f; f.type = BodyType::Static; f.rollingResistance = 0.05f;
            if (kind == 0) g.addPlane(f, {0, 1, 0});
            if (kind == 1) { f.position.y = -0.05; g.addBox(f, {20, 0.05f, 20}); }
            if (kind == 2) g.addMesh(f, buildMesh(corner, 4, two, 2));
            d.rollingResistance = 0;
            const int o = g.addSphere(d, 0.2f);
            run(g, 900);
            CHECK(std::fabs(g.position(o).x - want) < 0.03f * want, "ball on grass of kind %d: %g m, expected %g", kind, g.position(o).x, want);
        }
    }
}

static void bounces() {
    for (float e : {0.3f, 0.6f, 0.9f, 1.0f}) {
        World w; w.params.groundPlane = true;
        BodyDef d = at(0, 2.2, 0); d.restitution = e;
        const int b = w.addSphere(d, 0.2f);
        float top = 0, hit = 0;
        bool down = false;
        for (int i = 0; i < 200; ++i) {
            w.step(kDt);
            if (!down && !w.hits().empty()) { down = true; hit = w.hits()[0].speed; }
            if (down && w.linearVelocity(b).y < 0) break;
            if (down) top = std::max(top, w.position(b).y - 0.2f);
        }
        const float v = std::sqrt(2 * kG * 2), want = e * e * 2;
        CHECK(std::fabs(hit - v) < 0.03f * v, "hit speed %g m/s, expected sqrt(2 g h) = %g", hit, v);
        CHECK(std::fabs(top - want) < 0.05f * want + 0.01f, "restitution %g: jumps to %g m, expected e^2 h = %g", e, top, want);
    }
}

// ---------------------------------------------------------------- sensors, filters, events

static void sensors() {
    World w; w.params.groundPlane = true;
    BodyDef s = fixed(0, 2, 0); s.sensor = true;
    const int gate = w.addBox(s, {1, 0.5f, 1});
    const int b = w.addSphere(at(0, 5, 0), 0.2f);
    World free; free.params.groundPlane = true;
    const int f = free.addSphere(at(0, 5, 0), 0.2f);
    int in = 0, out = 0;
    float yIn = 0, yOut = 0;
    for (int i = 0; i < 120; ++i) {
        w.step(kDt); free.step(kDt);
        for (const SensorEvent& e : w.sensorEvents()) {
            CHECK(e.sensorBody == gate && e.body == b && w.shapeBody(e.sensorShape) == gate && w.shapeBody(e.shape) == b, "sensor event of %d and %d", e.sensorBody, e.body);
            (e.entered ? in : out)++;
            (e.entered ? yIn : yOut) = w.position(b).y;
        }
    }
    CHECK(in == 1 && out == 1, "a ball fell through a sensor: %d in, %d out", in, out);
    CHECK(yIn < 2.72f && yIn > 2.4f && yOut < 1.32f && yOut > 0.9f, "in at y %g (2.7), out at %g (1.3)", yIn, yOut);
    CHECK(w.position(b).y == free.position(f).y, "the sensor pushed the ball: %g instead of %g", w.position(b).y, free.position(f).y);
    // made over sleepers, moved away, destroyed: always reported
    run(w, 200);
    CHECK(!w.isAwake(b), "the ball should sleep");
    auto count = [&](bool entered) { int n = 0; for (const SensorEvent& e : w.sensorEvents()) n += e.entered == entered && e.body == b; return n; };
    s.position = {0, 0.2, 0};
    const int second = w.addBox(s, {0.5f, 0.5f, 0.5f});
    int seen = 0;
    for (int i = 0; i < 3; ++i) { w.step(kDt); seen += count(true); }
    CHECK(seen == 1, "a sensor made over a sleeper reports %d entries", seen);
    w.destroyBody(second);
    seen = 0;
    for (int i = 0; i < 3; ++i) { w.step(kDt); seen += count(false); }
    CHECK(seen == 1, "a destroyed sensor reports %d exits", seen);
    // a ball that dies inside leaves
    w.setTransform(b, {0, 2, 0}, {}); w.setGravityScale(b, 0); w.setLinearVelocity(b, {});
    w.step(kDt);
    CHECK(count(true) == 1, "teleported into the sensor: %d entries", count(true));
    w.destroyBody(b);
    w.step(kDt);
    CHECK(w.sensorEvents().size() == 1 && !w.sensorEvents()[0].entered, "destroyed inside the sensor: %zu events", w.sensorEvents().size());
}

static void filters() {
    struct Case { Filter a, b; bool touch; };
    const Case cases[] = {
        {{1, ~0u, 0}, {1, ~0u, 0}, true}, {{1, 2, 0}, {2, 1, 0}, true}, {{1, 2, 0}, {2, 4, 0}, false}, {{1, 1, 0}, {2, ~0u, 0}, false},
        {{1, ~0u, -3}, {1, ~0u, -3}, false}, {{1, 0, 5}, {2, 0, 5}, true}, {{1, ~0u, -3}, {1, ~0u, -4}, true}, {{0, ~0u, 0}, {1, ~0u, 0}, false}};
    int n = 0;
    for (const Case& c : cases) {
        World w; w.params.gravity = {0, 0, 0};
        BodyDef d = at(-1, 0, 0); d.filter = c.a; d.linearVelocity = {4, 0, 0};
        const int a = w.addSphere(d, 0.3f);
        d = at(1, 0, 0); d.filter = c.b;
        const int b = w.addSphere(d, 0.3f);
        run(w, 60);
        CHECK((w.linearVelocity(b).x > 1) == c.touch, "filter case %d: pushed %d, expected %d", n, w.linearVelocity(b).x > 1, c.touch);
        CHECK(c.touch || !w.whyNotColliding(a, b).empty(), "filter case %d: no explanation", n);
        ++n;
    }
    // changed while they touch: falls through at once, and stands again
    World w; w.params.groundPlane = false;
    const int floor = w.addBox(fixed(0, -0.5, 0), {5, 0.5f, 5}), b = w.addBox(at(0, 0.5, 0), {0.5f, 0.5f, 0.5f});
    run(w, 100);
    Filter none; none.mask = 0;
    w.setFilter(w.shapes(floor)[0], none);
    run(w, 30);
    CHECK(w.position(b).y < 0 && w.isAwake(b), "the filter of the floor changed, the box is at %g", w.position(b).y);
}

static void touching() {
    World w; w.params.groundPlane = true;
    const int b = w.addBox(at(0, 1.5, 0), {0.5f, 0.5f, 0.5f});
    int begins = 0, ends = 0, hits = 0;
    float speed = 0;
    auto watch = [&](int steps) {
        for (int i = 0; i < steps; ++i) {
            w.step(kDt);
            for (const TouchEvent& e : w.touchBegins()) begins += (e.bodyA == b && e.bodyB == -1) || (e.bodyA == -1 && e.bodyB == b);
            for (const TouchEvent& e : w.touchEnds()) ends += e.bodyA == b || e.bodyB == b;
            for (const HitEvent& e : w.hits()) { ++hits; speed = e.speed; }
        }
    };
    watch(60);
    const float v = std::sqrt(2 * kG * 1);
    CHECK(begins == 1 && ends == 0 && hits == 1 && std::fabs(speed - v) < 0.05f * v, "fall: %d begins, %d ends, %d hits of %g m/s (expected %g)", begins, ends, hits, speed, v);
    watch(200);
    CHECK(begins == 1 && ends == 0 && !w.isAwake(b), "at rest: %d begins, %d ends", begins, ends);
    w.applyImpulse(b, {0, 5 * w.mass(b), 0}, w.centerOfMass(b));
    watch(30);
    CHECK(ends == 1, "jump: %d ends", ends);
    watch(120);
    CHECK(begins == 2, "landed again: %d begins", begins);
    w.destroyBody(b);
    ends = 0;
    watch(2);
    CHECK(ends == 1 && w.contactCount() == 0, "destroyed while touching: %d ends", ends);
}

// ---------------------------------------------------------------- fast bodies

static std::shared_ptr<const TriMesh> gridMesh(int n, float cell, float height = 0) {
    std::vector<Vec3> v;
    std::vector<uint32_t> t;
    for (int z = 0; z <= n; ++z) for (int x = 0; x <= n; ++x) v.push_back({(float(x) - 0.5f * float(n)) * cell, height, (float(z) - 0.5f * float(n)) * cell});
    for (int z = 0; z < n; ++z) for (int x = 0; x < n; ++x) {
        const uint32_t a = uint32_t(z * (n + 1) + x), b = a + 1, c = a + uint32_t(n) + 1, d = c + 1;
        for (uint32_t i : {a, c, b, b, c, d}) t.push_back(i);
    }
    return buildMesh(v.data(), int(v.size()), t.data(), int(t.size() / 3));
}

static void tunnels() {
    Rng r(11);
    auto voxels = std::make_shared<VoxelGrid>();
    voxels->nx = voxels->nz = 20; voxels->ny = 1; voxels->cell = 0.5f; voxels->solid.assign(400, 1);
    for (int wall = 0; wall < 5; ++wall)
        for (int shape = 0; shape < 4; ++shape) {
            int through = 0;
            for (int k = 0; k < 12; ++k) {
                World w; w.params.gravity = {0, 0, 0};
                BodyDef f = fixed(0, 0, 0);
                switch (wall) {
                    case 0: w.addBox(f, {5, 0.005f, 5}); break;
                    case 1: w.addMesh(f, gridMesh(10, 1)); break;
                    case 2: w.addHeightField(f, makeHeightField(11, 11, 1, std::vector<float>(121, 0.0f))); break;
                    case 3: f.position = {-5, -0.5, -5}; w.addVoxels(f, voxels); break;
                    default: f.type = BodyType::Kinematic; f.linearVelocity = {0, 3, 0}; w.addBox(f, {5, 0.005f, 5}); break;
                }
                const float x = r.range(-3, 3), z = r.range(-3, 3), speed = r.range(50, 900), sx = r.range(-0.3f, 0.3f), sz = r.range(-0.3f, 0.3f), start = r.range(1, 8);
                BodyDef d = at(x, start, z); d.linearVelocity = Vec3{sx, -1, sz} * speed; d.angularVelocity = anyPoint(r, 20); d.rotation = axisAngle(anyDirection(r), 1);
                int b;
                if (shape == 0) b = w.addSphere(d, 0.1f);
                else if (shape == 1) b = w.addBox(d, {0.1f, 0.2f, 0.05f});
                else if (shape == 2) b = w.addCapsule(d, 0.2f, 0.05f);
                else b = w.addHull(d, makeCylinderHull(0.1f, 0.1f));
                bool below = false;
                for (int i = 0; i < 20; ++i) { w.step(kDt); below = below || w.position(b).y < (wall == 4 ? float(i + 1) * 0.05f : 0.0f) - 0.05f; }
                through += below && std::fabs(w.position(b).x) < 4.5f && std::fabs(w.position(b).z) < 4.5f;
            }
            CHECK(through == 0, "wall %d, shape %d: %d of 12 fast bodies went through", wall, shape, through);
        }
    // a bullet hits a small body that crosses its way; an ordinary one is allowed to miss it
    World w; w.params.gravity = {0, 0, 0};
    BodyDef d = at(-20, 0, 0); d.bullet = true; d.linearVelocity = {600, 0, 0};
    const int bullet = w.addSphere(d, 0.05f);
    d = at(3.7, 0, 0); d.linearVelocity = {0, 0.5f, 0};
    const int plate = w.addBox(d, {0.02f, 0.5f, 0.5f});
    run(w, 6);
    CHECK(w.linearVelocity(plate).x > 0.1f && w.position(bullet).x < w.position(plate).x, "the bullet at %g passed the plate at %g", w.position(bullet).x, w.position(plate).x);
    // stopped by a wall in front of the target: what is behind its start and behind the wall stays untouched
    World u; u.params.gravity = {0, 0, 0};
    u.addBox(fixed(0, 0, 0), {0.05f, 2, 2});
    d = at(-2.5, 0, 0); d.bullet = true; d.linearVelocity = {300, 0, 0};
    const int shot = u.addSphere(d, 0.05f);
    BodyDef o = at(-4, 0, 0); o.allowSleep = false; o.linearVelocity = {0, 0.01f, 0};
    const int behind = u.addSphere(o, 0.2f);
    o.position = {1.5, 0, 0};
    const int beyond = u.addSphere(o, 0.2f);
    run(u, 1);
    CHECK(u.position(shot).x > -0.4f && u.position(shot).x < 0, "a bullet in front of a wall stopped at %g", u.position(shot).x);
    CHECK(u.linearVelocity(behind).x == 0 && u.linearVelocity(beyond).x == 0, "a bullet pushed what it never met");
}

static void seams() {
    // the same slide over a plane, and over 0.5 m triangles, height field cells and blocks
    auto slide = [](int floor, int shape) {
        World w;
        BodyDef f = fixed(0, 0, 0); f.friction = 0.3f;
        if (floor == 0) w.addPlane(f, {0, 1, 0});
        else if (floor == 1) w.addMesh(f, gridMesh(60, 0.5f));
        else if (floor == 2) w.addHeightField(f, makeHeightField(61, 61, 0.5f, std::vector<float>(61 * 61, 0.0f)));
        else { auto g = std::make_shared<VoxelGrid>(); g->nx = g->nz = 60; g->ny = 1; g->cell = 0.5f; g->solid.assign(3600, 1); f.position = {-15, -0.5, -15}; w.addVoxels(f, g); }
        BodyDef d = at(-6, 0.3, 0.07); d.friction = 0.3f; d.rotation = axisAngle({0, 1, 0}, 0.3f); d.linearVelocity = {7, 0, 1};
        const int b = shape == 0 ? w.addBox(d, {0.4f, 0.3f, 0.35f}) : shape == 1 ? w.addHull(d, makeCylinderHull(0.4f, 0.3f)) : w.addSphere(d, 0.3f);
        float high = 0;
        for (int i = 0; i < 150; ++i) { w.step(kDt); high = std::max(high, w.position(b).y); }
        const Vec3 p = w.position(b);
        return Vec3{p.x, high, p.z};
    };
    for (int shape = 0; shape < 3; ++shape) {
        const Vec3 want = slide(0, shape);
        for (int floor = 1; floor < 4; ++floor) {
            const Vec3 got = slide(floor, shape);
            // a cylinder rests on up to four of its corners per triangle, which is not quite even: it drifts by 2 degrees
            const float far = shape == 1 ? 0.35f : 0.05f;
            CHECK(std::fabs(got.x - want.x) < far && std::fabs(got.z - want.z) < far && got.y < 0.301f, "seams, floor %d, shape %d: ends at %g %g instead of %g %g, highest %g", floor, shape, got.x, got.z, want.x, want.z, got.y);
        }
    }
}

static void blocks() {
    World w;
    auto g = std::make_shared<VoxelGrid>();
    g->nx = g->nz = 8; g->ny = 3; g->cell = 1; g->solid.assign(8 * 8 * 3, 2);
    const int land = w.addVoxels(fixed(-4, -3, -4), g), shape = w.shapes(land)[0];
    const int b = w.addBox(at(0.5, 0.3, 0.5), {0.3f, 0.3f, 0.3f}), far = w.addBox(at(-3, 0.3, -3), {0.3f, 0.3f, 0.3f});
    run(w, 120);
    CHECK(!w.isAwake(b) && !w.isAwake(far), "boxes on blocks should sleep");
    const World before = w;
    w.setVoxel(shape, 4, 2, 4, 0);
    CHECK(w.isAwake(b) && !w.isAwake(far), "digging under a box: awake %d, the far one %d", w.isAwake(b), w.isAwake(far));
    run(w, 120);
    CHECK(std::fabs(w.position(b).y + 0.7f) < 0.02f, "the box fell to %g, expected -0.7", w.position(b).y);
    CHECK(before.voxels(shape)->at(4, 2, 4) == 2 && w.voxels(shape)->at(4, 2, 4) == 0 && g->at(4, 2, 4) == 2, "digging changed a snapshot");
    w.setVoxel(shape, -1, 0, 0, 1); w.setVoxel(shape, 8, 99, 0, 1); w.setVoxel(12345, 0, 0, 0, 1);
}

// ---------------------------------------------------------------- mass and spin

static void compounds() {
    // a dumbbell: rod and two balls; the reference is the parallel axis theorem in double
    World w; w.params.gravity = {0, 0, 0};
    BodyDef d; d.position = {1, 2, 3}; d.rotation = axisAngle({1, 2, 3}, 0.7f);
    const int b = w.createBody(d);
    ShapeDef s; s.density = 2000; s.position = {-1, 0, 0};
    w.attachSphere(b, s, 0.3f);
    s.density = 500; s.position = {1.5f, 0.2f, 0};
    w.attachSphere(b, s, 0.4f);
    s.density = 700; s.position = {0.2f, 0, 0}; s.rotation = axisAngle({0, 0, 1}, 0.3f);
    w.attachBox(b, s, {1, 0.05f, 0.1f});
    const double m1 = 2000 * 4.0 / 3 * 3.14159265358979 * 0.027, m2 = 500 * 4.0 / 3 * 3.14159265358979 * 0.064, m3 = 700 * 8 * 1 * 0.05 * 0.1, m = m1 + m2 + m3;
    const double cx = (-m1 + 1.5 * m2 + 0.2 * m3) / m, cy = 0.2 * m2 / m;
    CHECK(std::fabs(w.mass(b) - m) < 1e-3 * m, "dumbbell %g kg, expected %g", w.mass(b), m);
    const Vec3 com = invRotate(w.rotation(b), toVec3(w.centerOfMass(b)) - w.position(b));
    CHECK(std::fabs(com.x - cx) < 1e-4 && std::fabs(com.y - cy) < 1e-4 && std::fabs(com.z) < 1e-4, "centre of mass %g %g %g, expected %g %g 0", com.x, com.y, com.z, cx, cy);
    // inertia about the local z axis through the centre: an angular impulse shows it
    const double iz = 0.4 * m1 * 0.09 + m1 * ((-1 - cx) * (-1 - cx) + cy * cy) + 0.4 * m2 * 0.16 + m2 * ((1.5 - cx) * (1.5 - cx) + (0.2 - cy) * (0.2 - cy)) +
                      m3 * (1 + 0.0025) / 3 + m3 * ((0.2 - cx) * (0.2 - cx) + cy * cy);
    const Vec3 z = rotate(w.rotation(b), {0, 0, 1});
    w.applyAngularImpulse(b, z * 100);
    CHECK(std::fabs(length(w.angularVelocity(b)) - 100 / iz) < 1e-3 * 100 / iz, "inertia about z: %g, expected %g", 100 / length(w.angularVelocity(b)), iz);
    const Vec3 at0 = w.position(b);
    w.setMass(b, 10);
    CHECK(std::fabs(w.mass(b) - 10) < 1e-4f && length(w.position(b) - at0) < 1e-6f, "setMass: %g kg", w.mass(b));
    // no weight anywhere: light as air, but the floor holds it
    World u; u.params.groundPlane = true;
    BodyDef e = at(0, 1, 0); e.density = 0;
    const int air = u.addBox(e, {0.5f, 0.5f, 0.5f});
    run(u, 300);
    CHECK(std::fabs(u.mass(air) - 1.2f) < 1e-3f && std::fabs(u.position(air).y - 0.5f) < 0.01f, "a box of density 0: %g kg at y %g", u.mass(air), u.position(air).y);
}

static void spinning() {
    {   // Dzhanibekov: turns over again and again, with constant energy and angular momentum
        World w; w.params.gravity = {0, 0, 0}; w.params.enableSleep = false;
        BodyDef d; d.angularVelocity = {0.01f, 8, 0.01f};
        const int b = w.addBox(d, {0.5f, 0.3f, 0.1f});  // y is the middle axis
        const float e0 = w.kineticEnergy();
        const Vec3 l0 = w.angularMomentum();
        int flips = 0;
        float side = 1, de = 0, dl = 0;
        for (int i = 0; i < 3600; ++i) {
            w.step(kDt);
            const float y = dot(rotate(w.rotation(b), {0, 1, 0}), normalize(l0));
            if (y * side < -0.9f) { side = -side; ++flips; }
            de = std::max(de, std::fabs(w.kineticEnergy() - e0) / e0);
            dl = std::max(dl, length(w.angularMomentum() - l0) / length(l0));
        }
        std::printf("Dzhanibekov, 60 s: %d flips, energy within %.2f%%, momentum within %.3f%%\n", flips, 100 * de, 100 * dl);
        CHECK(flips >= 10 && de < 0.05f && dl < 0.01f, "Dzhanibekov: %d flips, energy off by %g, momentum by %g", flips, de, dl);
    }
    {   // a fast top on a ball joint goes round with m g r / (I w)
        World w; w.params.enableSleep = false;
        const float tilt = 0.5f, spin = 60;
        const Quat q = axisAngle({0, 0, 1}, -tilt);
        const Vec3 axis = rotate(q, {0, 1, 0});
        BodyDef d; d.rotation = q; d.position = axis * 0.5f;
        const int b = w.addHull(d, makeCylinderHull(0.4f, 0.05f, 48));
        w.createBallJoint(b, -1, {0, 0, 0});
        const float m = w.mass(b), rate = m * kG * 0.5f / (0.5f * m * 0.16f * spin);
        // start it in the steady motion, or it nods
        const Vec3 w0 = axis * spin + Vec3{0, rate, 0};
        w.setAngularVelocity(b, w0);
        w.setLinearVelocity(b, cross(w0, axis * 0.5f));
        float turned = 0, last = std::atan2(axis.z, axis.x), low = 1, high = -1;
        for (int i = 0; i < 300; ++i) {
            w.step(kDt);
            const Vec3 x = rotate(w.rotation(b), {0, 1, 0});
            float a = std::atan2(x.z, x.x), by = a - last;
            if (by > kPi) by -= 2 * kPi;
            if (by < -kPi) by += 2 * kPi;
            turned += by; last = a;
            low = std::min(low, x.y); high = std::max(high, x.y);
        }
        const float got = std::fabs(turned) / 5;
        CHECK(std::fabs(got - rate) < 0.1f * rate, "top: goes round with %g rad/s, expected %g", got, rate);
        CHECK(high - low < 0.1f, "top: the tilt wanders, cos from %g to %g", low, high);
    }
}

static void locks() {
    World w; w.params.groundPlane = true;
    BodyDef d = at(0, 3, 0); d.lockLinear = 1 | 4; d.lockAngular = 7;
    const int b = w.addBox(d, {0.3f, 0.3f, 0.3f});
    for (int i = 0; i < 40; ++i) w.addSphere(at(-2 + 0.1 * i, 4 + 0.3 * i, 0.05 * (i % 7)), 0.15f);
    for (int i = 0; i < 300; ++i) {
        w.applyForce(b, {500, 0, -300}, DVec3(w.position(b)) + DVec3(0, 0.3, 0.1));
        w.step(kDt);
    }
    const Quat q = w.rotation(b);
    CHECK(w.position(b).x == 0 && w.position(b).z == 0 && std::fabs(w.position(b).y - 0.3f) < 0.02f && q.x == 0 && q.y == 0 && q.z == 0, "locked box moved to %g %g %g", w.position(b).x, w.position(b).y, w.position(b).z);
    // locked all round: carries ten times its weight without sinking, and says that it does not move
    World u;
    d = at(0, 0, 0); d.lockLinear = 7; d.lockAngular = 7; d.density = 800;
    const int shelf = u.addBox(d, {0.5f, 0.1f, 0.5f});
    const int load = u.addBox(at(0, 0.6, 0), {0.5f, 0.5f, 0.5f});
    u.setMass(load, 1e5f);
    run(u, 120);
    CHECK(std::fabs(u.position(load).y - 0.6f) < 0.005f && length(u.linearVelocity(shelf)) == 0 && u.position(shelf).y == 0, "locked shelf: load at %g, expected 0.6", u.position(load).y);
}

// ---------------------------------------------------------------- moving platforms, pushes

static void platforms() {
    World w;
    const int p = w.addBox(lift(0, 0, 0), {2, 0.1f, 2});
    BodyDef d = at(0.5, 0.35, 0); d.friction = 0.8f;
    const int b = w.addBox(d, {0.25f, 0.25f, 0.25f});
    run(w, 60);
    // up, sideways and around, exactly on time
    for (int i = 1; i <= 120; ++i) { const double t = i / 60.0; w.moveTo(p, {t * 0.5, t, 0}, axisAngle({0, 1, 0}, 0.3f * float(t)), kDt); w.step(kDt); }
    CHECK(length(w.position(p) - Vec3{1, 2, 0}) < 1e-4f, "moveTo: at %g %g %g, expected 1 2 0", w.position(p).x, w.position(p).y, w.position(p).z);
    const Vec3 want = Vec3{1, 2, 0} + rotate(axisAngle({0, 1, 0}, 0.6f), {0.5f, 0.35f, 0});
    CHECK(length(w.position(b) - want) < 0.05f, "rider at %g %g %g, expected %g %g %g", w.position(b).x, w.position(b).y, w.position(b).z, want.x, want.y, want.z);
    w.setLinearVelocity(p, {}); w.setAngularVelocity(p, {});
    run(w, 200);
    CHECK(w.awakeCount() == 0, "platform and rider at rest: %d awake", w.awakeCount());
    // teleported away from under a sleeper, or gone: it falls
    World u = w;
    u.setTransform(p, {50, 0, 0}, {});
    const float y = u.position(b).y;
    run(u, 60);
    CHECK(std::fabs(u.position(b).y - (y - 0.5f * kG)) < 0.15f, "the rider hangs in the air at %g", u.position(b).y);
    u = w;
    u.destroyBody(p);
    run(u, 60);
    CHECK(u.position(b).y < y - 4, "the platform is gone, the rider hangs at %g", u.position(b).y);
    // made dynamic and back between two steps: nothing happens twice
    World v;
    const int one = v.addSphere(at(0, 100, 0), 0.5f), two = v.addSphere(at(5, 100, 0), 0.5f);
    v.setBodyType(one, BodyType::Static); v.setBodyType(one, BodyType::Dynamic);
    run(v, 60);
    CHECK(v.position(one).y == v.position(two).y, "after a change of type and back: %g instead of %g", v.position(one).y, v.position(two).y);
    // the ground plane is a parameter: raising it lifts sleepers
    World g; g.params.groundPlane = true;
    const int stone = g.addBox(at(0, 0.5, 0), {0.5f, 0.5f, 0.5f});
    run(g, 120);
    g.params.groundHeight = -2;
    run(g, 120);
    CHECK(std::fabs(g.position(stone).y + 1.5f) < 0.02f, "the ground sank, the box is at %g", g.position(stone).y);
    // a new part unbalances a sleeper
    World h; h.params.groundPlane = true;
    const int post = h.addBox(at(0, 0.5, 0), {0.1f, 0.5f, 0.1f});
    run(h, 120);
    CHECK(!h.isAwake(post), "the post should sleep");
    ShapeDef arm; arm.position = {1, 0.4f, 0};
    h.attachBox(post, arm, {0.9f, 0.05f, 0.05f});
    run(h, 120);
    CHECK(rotate(h.rotation(post), {0, 1, 0}).y < 0.95f, "a post with a long arm stands");
}

static void explosions() {
    World w; w.params.gravity = {0, 0, 0};
    Vec3 sum;
    std::vector<int> ring;
    for (int i = 0; i < 8; ++i) { const float a = float(i) * kPi / 4; ring.push_back(w.addSphere(at(2 * std::cos(a), 0, 2 * std::sin(a)), 0.3f)); }
    const int near = w.addSphere(at(0, 1, 0), 0.3f), far = w.addSphere(at(0, 9, 0), 0.3f), wall = w.addSphere(fixed(0, -1, 0), 0.3f);
    w.explode({0, 0, 0}, 5, 1000);
    for (int b : ring) {
        const Vec3 v = w.linearVelocity(b), out = normalize(w.position(b));
        CHECK(dot(v, out) > 0.99f * length(v) && length(v) > 0, "explosion pushes sideways");
        CHECK(std::fabs(length(v) - length(w.linearVelocity(ring[0]))) < 1e-3f * length(v), "explosion is uneven");
        sum += v;
    }
    CHECK(length(sum) < 1e-3f, "the ring as a whole got %g m/s", length(sum));
    CHECK(length(w.linearVelocity(near)) > 1.2f * length(w.linearVelocity(ring[0])) && length(w.linearVelocity(far)) == 0 && length(w.linearVelocity(wall)) == 0, "near %g, ring %g, far %g", length(w.linearVelocity(near)), length(w.linearVelocity(ring[0])), length(w.linearVelocity(far)));
}

// ---------------------------------------------------------------- questions

static void questions() {
    // a zoo of bodies, some awake, some asleep; the reference asks every body in a world of its own
    Rng r(21);
    World w; w.params.gravity = {0, 0, 0};
    const Vec3 cloud[6] = {{0.4f, 0, 0}, {-0.3f, 0.1f, 0}, {0, 0.5f, 0}, {0, -0.4f, 0.1f}, {0.1f, 0, 0.45f}, {0, 0.1f, -0.5f}};
    auto hull = buildHull(cloud, 6);
    std::vector<World> alone;
    std::vector<int> ids;
    for (int i = 0; i < 160; ++i) {
        BodyDef d; const Vec3 p = anyPoint(r, 4); d.position = p; d.rotation = axisAngle(anyDirection(r), r.range(0, 3));
        d.type = i % 3 == 0 ? BodyType::Static : BodyType::Dynamic; d.filter.category = 1u << (i % 4);
        const float a = r.range(0.1f, 0.6f), b = r.range(0.1f, 0.6f), c = r.range(0.1f, 0.6f);
        auto add = [&](World& u) { return i % 4 == 0 ? u.addSphere(d, a) : i % 4 == 1 ? u.addBox(d, {a, b, c}) : i % 4 == 2 ? u.addCapsule(d, a, b * 0.5f) : u.addHull(d, hull); };
        ids.push_back(add(w));
        World u; add(u);
        alone.push_back(u);
        if (i % 5 == 0) w.sleep(ids.back());
    }
    int rays = 0, sweeps = 0, overlaps = 0, points = 0, hitRays = 0, hitSweeps = 0;
    for (int k = 0; k < 1500; ++k) {
        QueryFilter f; if (k % 3 == 0) f.mask = 1u << (k % 4);
        const Vec3 o = anyPoint(r, 6), dir = anyDirection(r) * r.range(0.5f, 15);
        const RayHit got = w.raycast(o, dir, f);
        float best = 2; int who = -1; size_t all = 0;
        for (size_t i = 0; i < alone.size(); ++i) { const RayHit h = alone[i].raycast(o, dir, f); if (h.hit) { ++all; if (h.fraction < best) { best = h.fraction; who = ids[i]; } } }
        rays += got.hit != (who >= 0) || (got.hit && (got.body != who || std::fabs(got.fraction - best) > 1e-6f));
        rays += w.raycastAll(o, dir, f).size() != all;
        hitRays += got.hit;
        if (k % 4) continue;
        const float a = r.range(0.1f, 0.5f), b = r.range(0.1f, 0.5f);
        const QueryShape q = k % 3 == 0 ? QueryShape::sphere(a) : k % 3 == 1 ? QueryShape::box({a, b, 0.2f}) : QueryShape::capsule(a, b);
        const Quat turn = axisAngle(anyDirection(r), 1.1f);
        const RayHit s = w.sweep(q, o, turn, dir, f);
        best = 2;
        for (const World& u : alone) { const RayHit h = u.sweep(q, o, turn, dir, f); if (h.hit) best = std::min(best, h.fraction); }
        sweeps += s.hit != (best < 2) || (s.hit && std::fabs(s.fraction - best) > 1e-6f);
        hitSweeps += s.hit;
        std::vector<int> touch = w.overlap(q, o, turn, f), want;
        for (size_t i = 0; i < alone.size(); ++i) if (!alone[i].overlap(q, o, turn, f).empty()) want.push_back(ids[i]);
        std::sort(touch.begin(), touch.end()); std::sort(want.begin(), want.end());
        overlaps += touch != want;
        const Closest c = w.closestPoint(o, 3, f);
        float near = 1e30f;
        for (const World& u : alone) { const Closest e = u.closestPoint(o, 3, f); if (e.found) near = std::min(near, e.distance); }
        points += c.found != (near < 1e30f) || (c.found && std::fabs(c.distance - near) > 1e-6f);
    }
    CHECK(rays == 0 && hitRays > 100, "%d rays differ from brute force (%d hits)", rays, hitRays);
    CHECK(sweeps == 0 && hitSweeps > 50, "%d sweeps differ from brute force (%d hits)", sweeps, hitSweeps);
    CHECK(overlaps == 0, "%d overlaps differ from brute force", overlaps);
    CHECK(points == 0, "%d closest points differ from brute force", points);
    // an immense reach, and nonsense
    World h; h.addHeightField(fixed(0, 0, 0), makeHeightField(5, 5, 1, std::vector<float>(25, 1.0f)));
    const Closest c = h.closestPoint({0, 4, 0}, 1e10f);
    CHECK(c.found && std::fabs(c.distance - 3) < 1e-4f, "closest point with a reach of 1e10: found %d, %g", c.found, c.distance);
    const float bad = std::nanf("");
    CHECK(!w.raycast({bad, 0, 0}, {1, 0, 0}).hit && !w.raycast({0, 0, 0}, {bad, 0, 0}).hit && !w.sweep(QueryShape::sphere(bad), {0, 0, 0}, {}, {1, 0, 0}).hit && w.overlap(QueryShape::box({-1, 1, 1}), {0, 0, 0}, {}).empty() && !w.closestPoint({0, bad, 0}, 1).found, "nonsensical questions find something");
}

// ---------------------------------------------------------------- sleep

static void sleeping() {
    World w; w.params.groundPlane = true;
    std::vector<int> tower, other;
    for (int i = 0; i < 6; ++i) tower.push_back(w.addBox(at(0, 0.25 + 0.5 * i, 0), {0.25f, 0.25f, 0.25f}));
    for (int i = 0; i < 6; ++i) other.push_back(w.addBox(at(5, 0.25 + 0.5 * i, 0), {0.25f, 0.25f, 0.25f}));
    run(w, 200);
    CHECK(w.awakeCount() == 0, "two towers: %d awake", w.awakeCount());
    const uint64_t h = w.stateHash();
    const World still = w;
    run(w, 100);
    bool same = true;
    for (int b : tower) same = same && w.position(b).y == still.position(b).y;
    CHECK(same && h != 0, "sleepers move");
    w.wake(tower[0]);  // the whole island, not the neighbour
    CHECK(w.awakeCount() == 6 && w.isAwake(tower[5]) && !w.isAwake(other[0]), "waking the lowest: %d awake", w.awakeCount());
    w.sleep(tower[3]);
    CHECK(w.awakeCount() == 0, "sleep(): %d still awake", w.awakeCount());
    w.destroyBody(tower[0]);
    CHECK(w.isAwake(tower[1]), "the lowest is gone, the next one sleeps on");
    run(w, 30);
    CHECK(w.position(tower[5]).y < 2.4f, "the tower hangs in the air at %g", w.position(tower[5]).y);
    // a chain of wakes: a row of boxes side by side with small gaps, pushed at one end
    World u; u.params.groundPlane = true;
    std::vector<int> row;
    for (int i = 0; i < 10; ++i) row.push_back(u.addBox(at(0.6 * i, 0.25, 0), {0.25f, 0.25f, 0.25f}));
    run(u, 100);
    CHECK(u.awakeCount() == 0, "the row should sleep");
    u.setLinearVelocity(row[0], {9, 0, 0});
    run(u, 1);
    CHECK(u.isAwake(row[0]) && !u.isAwake(row[9]), "the far end of the row woke too early");
    run(u, 60);
    int woke = 0;
    for (int i = 0; i < 10; ++i) woke += u.position(row[size_t(i)]).x > 0.6f * float(i) + 0.01f;
    CHECK(woke >= 4, "the push reached %d of 10 boxes", woke);
}

static std::vector<int> pile(World& w, const DVec3& origin, int n, bool mixed);

static void fallingAsleep() {
    // a wedged heap comes to rest, although some of its boxes rattle by a tenth of a millimetre for ever
    World w;
    pile(w, {}, 150, false);
    run(w, 900);
    CHECK(w.awakeCount() == 0, "a heap of 150 boxes: %d awake after 15 s", w.awakeCount());
    // but what swings, creeps or turns stays awake
    World u; u.params.gravity = {0, 0, 0};
    const int swing = u.addSphere(at(0, 0, 0), 0.1f), creep = u.addSphere(at(5, 0, 0), 0.1f), turn = u.addSphere(at(10, 0, 0), 0.1f), slow = u.addSphere(at(15, 0, 0), 0.1f);
    JointDef d; d.type = JointType::Distance; d.bodyA = swing; d.anchorA = {0, 0, 0}; d.anchorB = {0, 1, 0}; d.springHertz = 3; d.springDamping = 0;
    u.createJoint(d);
    u.setLinearVelocity(swing, {0, 1, 0});  // 5 cm to and fro
    u.setLinearVelocity(creep, {0.06f, 0, 0});
    u.setAngularVelocity(turn, {0, 0.3f, 0});
    u.setLinearVelocity(slow, {0.04f, 0, 0});
    run(u, 60);
    CHECK(u.isAwake(swing) && u.isAwake(creep) && u.isAwake(turn) && !u.isAwake(slow), "asleep: swing %d, 0.06 m/s %d, 0.3 rad/s %d; 0.04 m/s awake %d", !u.isAwake(swing), !u.isAwake(creep), !u.isAwake(turn), u.isAwake(slow));
}

static void noAllocations() {
    World w; w.params.groundPlane = true; w.params.enableSleep = false;
    std::vector<int> id;
    for (int i = 0; i < 200; ++i) id.push_back(w.addBox(at(0.6 * (i % 10), 0.25 + 0.5 * (i / 50), 0.6 * (i / 10 % 5)), {0.25f, 0.25f, 0.25f}));
    for (int i = 0; i < 10; ++i) w.createBallJoint(id[size_t(i)], -1, w.worldPosition(id[size_t(i)]));
    run(w, 240);
    const long before = g_allocations;
    run(w, 120);
    CHECK(g_allocations == before, "%ld allocations in 120 settled steps", long(g_allocations) - before);
}

// ---------------------------------------------------------------- the same everywhere

static std::vector<int> pile(World& w, const DVec3& origin, int n, bool mixed) {
    std::vector<int> ids;
    BodyDef f = fixed(0, 0, 0); f.position = origin + DVec3(0, -0.5, 0);
    w.addBox(f, {40, 0.5f, 40});
    Rng r(4);
    auto hull = makeCylinderHull(0.25f, 0.2f, 12);
    for (int i = 0; i < n; ++i) {
        const Vec3 p = anyPoint(r, 2);
        BodyDef d; d.position = origin + DVec3(double(p.x), 3 + double(p.y) + 0.02 * i, double(p.z)); d.rotation = axisAngle(anyDirection(r), 1); d.restitution = i % 7 ? 0.0f : 0.5f;
        if (!mixed || i % 4 == 0) ids.push_back(w.addBox(d, {0.25f, 0.2f, 0.3f}));
        else if (i % 4 == 1) ids.push_back(w.addSphere(d, 0.25f));
        else if (i % 4 == 2) ids.push_back(w.addCapsule(d, 0.2f, 0.15f));
        else ids.push_back(w.addHull(d, hull));
    }
    return ids;
}

static void determinism() {
    uint64_t h[4] = {};
    int k = 0;
    for (int threads : {1, 2, 4}) {
        Jobs jobs(threads);
        World w; w.setJobs(&jobs);
        pile(w, {}, 600, true);
        w.addSphere(lift(0, 1, 0), 0.5f);
        run(w, 90);
        if (threads == 1) { World copy = w; copy.setJobs(nullptr); run(copy, 90); h[3] = copy.stateHash(); }
        run(w, 90);
        h[k++] = w.stateHash();
        w.setJobs(nullptr);
    }
    CHECK(h[0] == h[1] && h[0] == h[2], "1, 2 and 4 threads give different bits");
    CHECK(h[0] == h[3], "a snapshot goes on differently");
    std::printf("3D world hash: 0x%016llx\n", (unsigned long long)h[0]);
    CHECK(h[0] == 0x6b54077ddd2f8296ULL, "hash differs from golden");
}

static void farAway() {
    // Positions are doubles, but the boxes of the broad phase are floats: 0.5 mm steps at 5 km, 8 mm at 100 km.
    float rest0 = 0;
    for (double far : {0.0, 5000.0, 100000.0}) {
        const DVec3 o{far, 0, -far};
        World w;
        const std::vector<int> ids = pile(w, o, 150, true);
        run(w, 600);
        int lost = 0;
        float deep = 0;
        for (int b : ids) { const Vec3 p = w.positionFrom(b, o); lost += p.y < 0 && std::fabs(p.x) < 39 && std::fabs(p.z) < 39; }  // some roll off the edge
        for (const ContactView& c : w.contacts()) for (int i = 0; i < c.count; ++i) deep = std::min(deep, c.separations[i]);
        World s;
        s.addBox([&] { BodyDef f = fixed(0, 0, 0); f.position = o + DVec3(0, -0.5, 0); return f; }(), {5, 0.5f, 5});
        std::vector<int> tower;
        for (int i = 0; i < 8; ++i) { BodyDef d; d.position = o + DVec3(0, 0.25 + 0.5 * i, 0); tower.push_back(s.addBox(d, {0.25f, 0.25f, 0.25f})); }
        run(s, 600);
        const Vec3 top = s.positionFrom(tower[7], o);
        if (far == 0) rest0 = top.y;
        std::printf("%6.0f km: %d of %zu lost, %d awake after 10 s; tower of 8: top at %.4f m, %.5f m aside, %d awake\n", far / 1000, lost, ids.size(), w.awakeCount(), top.y, std::sqrt(top.x * top.x + top.z * top.z), s.awakeCount());
        CHECK(lost == 0, "%g m away: %d bodies fell through the floor", far, lost);
        CHECK(std::fabs(top.y - rest0) < 0.003f && std::fabs(top.x) + std::fabs(top.z) < 0.01f && s.awakeCount() == 0, "%g m away: the tower stands at %g %g %g, %d awake", far, top.x, top.y, top.z, s.awakeCount());
        // a ray from near by hits as exactly as at the origin
        const RayHit hit = s.raycast(o + DVec3(0.1, 10, 0.1), {0, -20, 0});
        CHECK(hit.hit && std::fabs(hit.fraction * 20 - (10 - 0.25f - top.y)) < 1e-3f, "%g m away: a ray is off by %g m", far, hit.fraction * 20 - (10 - 0.25f - top.y));
    }
}

static void conservation() {
    Rng r(8);
    World w; w.params.gravity = {0, 0, 0}; w.params.enableSleep = false;
    for (int i = 0; i < 120; ++i) {
        BodyDef d; const Vec3 p = anyPoint(r, 2.5f); d.position = p; d.linearVelocity = p * -1.5f + anyPoint(r, 1); d.angularVelocity = anyPoint(r, 4); d.density = r.range(200, 3000); d.restitution = 0.3f;
        if (i % 2) w.addBox(d, {0.2f, 0.15f, 0.25f}); else w.addSphere(d, 0.2f);
    }
    const float e0 = w.kineticEnergy();
    float scale = 0;
    for (int b : w.bodies()) scale += w.mass(b) * length(w.linearVelocity(b));
    const Vec3 p0 = w.linearMomentum(), l0 = w.angularMomentum();
    float last = e0, grow = 0;
    for (int i = 0; i < 300; ++i) { w.step(kDt); const float e = w.kineticEnergy(); grow = std::max(grow, e - last); last = e; }
    CHECK(length(w.linearMomentum() - p0) < 1e-4f * scale && length(w.angularMomentum() - l0) < 5e-3f * scale, "momentum drifts by %g, angular by %g of %g", length(w.linearMomentum() - p0), length(w.angularMomentum() - l0), scale);
    CHECK(last < e0 && grow < 0.01f * e0, "collisions made energy: at most %g of %g J in a step", grow, e0);
    // a pile settles: total energy never above the start
    World u; u.params.groundPlane = true;
    for (int i = 0; i < 200; ++i) {  // nobody overlaps at the start: pushing apart would lift them
        BodyDef d = at(0.8 * (i % 5) + 0.02 * (i % 7), 1 + 0.8 * (i / 25), 0.8 * (i / 5 % 5)); d.rotation = axisAngle(anyDirection(r), 1); d.restitution = i % 7 ? 0.0f : 0.5f;
        if (i % 2) u.addBox(d, {0.25f, 0.2f, 0.2f}); else u.addCapsule(d, 0.2f, 0.15f);
    }
    const float start = energy(u);
    float most = start;
    for (int i = 0; i < 400; ++i) { u.step(kDt); most = std::max(most, energy(u)); }
    CHECK(most < start + 1e-3f * std::fabs(start), "a falling pile gained energy: %g J, had %g", most, start);
}

static void numbers() {
    World w; w.params.groundPlane = true;
    CHECK(!w.alive(0) && !w.alive(1) && !w.alive(-1), "an empty world has bodies");
    const int a = w.addSphere(at(0, 1, 0), 0.5f);
    run(w, 2);
    int living = 0;
    for (int i = 0; i < 100; ++i) living += w.alive(i);
    CHECK(living == 1 && w.bodyCount() == 1 && w.bodies().size() == 1, "%d living bodies, expected 1 (the hidden ground is not one)", living);
    w.destroyBody(a);
    const int b = w.addSphere(at(0, 1, 0), 0.5f);
    CHECK(a != b && !w.alive(a) && w.alive(b), "a new body has the number of a dead one");
    w.setLinearVelocity(a, {9, 9, 9}); w.setTransform(a, {9, 9, 9}, {}); w.destroyBody(a); w.applyImpulse(a, {1, 1, 1}, {0, 0, 0});
    CHECK(w.position(b).x == 0 && w.linearVelocity(b).x == 0 && w.alive(b) && w.mass(a) == 0, "a stale number moved a new body");
    const int s = w.shapes(b)[0];
    w.detachShape(s);
    ShapeDef sd;
    const int t = w.attachBox(b, sd, {0.5f, 0.5f, 0.5f});
    CHECK(s != t && w.shapeBody(s) == -1 && w.shapeBody(t) == b, "a new shape has the number of a dead one");
    // teleport: no way in between, nothing pushed, contacts found at once
    const int box = w.addBox(at(10, 0.5, 0), {0.5f, 0.5f, 0.5f});
    run(w, 60);
    w.setTransform(b, {20, 0.5, 0}, {}); w.setLinearVelocity(b, {});
    run(w, 2);
    CHECK(w.position(box).x == 10 && w.contactPoints(b, -1) == 4 && std::fabs(w.position(b).x - 20) < 1e-3f, "teleport: %d contact points", w.contactPoints(b, -1));
    const float nan = std::nanf(""), inf = INFINITY;
    for (float x : {nan, inf, -inf, -1.0f, 0.0f, 1e30f}) {
        const int before = w.bodyCount();
        CHECK(w.addSphere(at(0, 50, 0), x) == -1 && w.addBox(at(0, 50, 0), {1, x, 1}) == -1 && w.addCapsule(at(0, 50, 0), 1, x) == -1, "a size of %g was accepted", x);
        CHECK(w.bodyCount() == before, "a refused body stays behind (size %g)", x);
    }
    CHECK(w.addSphere(at(nan, 0, 0), 1) == -1 && w.addSphere(at(0, inf, 0), 1) == -1 && w.addSphere(at(1e12, 0, 0), 1) == -1, "a body nowhere");
    // parameters that are not numbers come back to their defaults
    w.params.gravity.y = nan; w.params.contactHertz = inf; w.params.substeps = -3; w.params.maxLinearSpeed = nan; w.params.groundHeight = nan;
    run(w, 10);
    CHECK(w.params.gravity.y == -kG && w.params.substeps == 1 && w.params.maxLinearSpeed == 1000 && std::isfinite(w.position(b).y), "nonsense stays in the parameters");
    w.step(nan); w.step(-1); w.step(0); w.step(inf); w.step(1e30f);
    CHECK(std::isfinite(w.position(b).y) && w.position(b).y > 0 && w.position(b).y < 1, "strange step lengths: y %g", w.position(b).y);
}

// Found by test_fuzz3d: numbers that are finite and still too large.
static void extremes() {
    {   // a platform told to spin like mad, and a bullet beside it
        World w; w.params.groundPlane = true;
        BodyDef d = at(0, 2, 0); d.type = BodyType::Kinematic;
        const int k = w.addBox(d, {1, 0.1f, 1});
        w.setAngularVelocity(k, {1e30f, 0, 1e25f});
        w.setLinearVelocity(k, {1e30f, 0, 0});
        BodyDef e = at(3, 2, 0); e.bullet = true; e.linearVelocity = {-300, 0, 0};
        const int b = w.addSphere(e, 0.1f);
        run(w, 20);
        const Quat q = w.rotation(k);
        CHECK(std::fabs(q.x * q.x + q.y * q.y + q.z * q.z + q.w * q.w - 1) < 1e-3f && std::isfinite(w.worldPosition(k).x) && std::isfinite(w.worldPosition(b).x), "a mad platform: turned %g %g %g %g", q.x, q.y, q.z, q.w);
    }
    {   // looking infinitely far in a tree that has one box only
        World w;
        const int b = w.addSphere(at(1, 2, 3), 0.5f);
        const float inf = INFINITY;
        const Closest c = w.closestPoint({0, 0, 0}, inf);
        CHECK(c.found && c.body == b && std::fabs(c.distance - (std::sqrt(14.0f) - 0.5f)) < 1e-4f, "closest point without a limit: %d, %g m", c.body, c.distance);
        CHECK(w.overlapBox({{-inf, -inf, -inf}, {inf, inf, inf}}).size() == 1, "a box of infinite size misses the ball");
        w.explode({0, 0, 0}, 1e30f, 1);
        CHECK(length(w.linearVelocity(b)) > 0, "an explosion of infinite reach misses the ball");
    }
    {   // from so far away that a float knows the place to centimetres only: the normal must survive that
        World w;
        w.addHull(at(0, 0, 0), makeCylinderHull(0.5f, 0.5f, 9));
        const auto cone = makeConeHull(0.2f, 0.4f, 7);
        Rng r(4);
        QueryShape q; q.type = ShapeType::Hull; q.hull = cone;
        int hits = 0, bad = 0;
        for (int i = 0; i < 2000; ++i) {
            const float x = r.range(-0.4f, 0.4f), y = r.range(-0.4f, 0.4f), far = r.range(1e4f, 1e6f), a = r.range(-3, 3);
            const RayHit h = w.sweep(q, {double(x), double(y), -double(far)}, axisAngle({x, y, 1}, a), {0, 0, 2 * far});
            hits += h.hit;
            bad += h.hit && std::fabs(length(h.normal) - 1) > 1e-3f;
        }
        CHECK(hits > 1500 && bad == 0, "long sweeps: %d hits, %d without a normal", hits, bad);
        const Vec3 wide[4] = {{0, 0, 0}, {1e20f, 0, 0}, {0, 1e20f, 0}, {0, 0, 1e20f}};
        q.hull = buildHull(wide, 4);
        CHECK(!w.sweep(q, {0, 0, -3}, {}, {0, 0, 5}).hit && w.overlap(q, {0, 0, 0}, {}).empty(), "a hull of 1e20 m was accepted");
    }
    {   // a plane that moves is an obstacle like any other, on every number of threads
        uint64_t hash[3];
        for (int k = 0; k < 3; ++k) {
            Jobs jobs(1 << k);
            World w; w.setJobs(&jobs);
            for (int i = 0; i < 1200; ++i) {
                BodyDef d = at(i % 40, 1 + i / 1600.0 * 20, (i / 40) % 30);
                d.linearVelocity = {0, -200, 0};
                w.addSphere(d, 0.2f);
            }
            const int p = w.addPlane(at(0, 0, 0), {0, 1, 0});  // the last one: on one thread it moves after the others looked at it
            w.setBodyType(p, BodyType::Kinematic);
            for (int i = 0; i < 40; ++i) { w.setLinearVelocity(p, {0, i % 2 ? 6.0f : -6.0f, 0}); w.step(kDt); }
            hash[k] = w.stateHash();
            w.setJobs(nullptr);
        }
        CHECK(hash[0] == hash[1] && hash[0] == hash[2], "a moving plane: 1, 2 and 4 threads differ");
    }
    {   // a question between a nonsensical parameter and the step that puts it right
        World w; w.params.groundPlane = true;
        for (float h : {-INFINITY, std::nanf(""), 1e30f}) {
            w.params.groundHeight = h;
            const RayHit hit = w.raycast({0, 3, 0}, {0, -6, 0});
            CHECK(hit.hit && std::fabs(hit.fraction - 0.5f) < 1e-5f, "a ray at a ground of height %g: fraction %g", h, hit.fraction);
        }
    }
    {   // a grain of dust made heavy, then something larger next to it with the same density
        World w; w.params.gravity = {};
        const int b = w.addSphere(at(0, 0, 0), 1e-5f);
        ShapeDef s; s.density = 1000; s.sensor = false;
        w.setMass(b, 1e-12f);
        const int big = w.attachBox(b, s, {100, 100, 100});
        w.setMass(b, 1e15f);
        w.setMass(b, 1e-12f);
        w.detachShape(big);
        w.setMass(b, 1e15f);
        w.attachBox(b, s, {1e6f, 1e6f, 1e6f});
        w.setMass(b, 1e15f);
        run(w, 3);
        CHECK(std::isfinite(w.mass(b)) && std::isfinite(w.worldPosition(b).x), "dust and a mountain: %g kg at %g", w.mass(b), w.worldPosition(b).x);
    }
    {   // a joint that may not carry anything breaks when it does, not before
        World w; w.params.gravity = {};
        JointDef d; d.type = JointType::Weld; d.bodyA = w.addSphere(at(0, 0, 0), 0.5f); d.breakForce = -1; d.breakTorque = -1;
        const int j = w.createJoint(d);
        run(w, 30);
        CHECK(w.jointAlive(j), "an unloaded joint with breakForce -1 broke");
    }
    {   // a moving height field that is a sensor, across a plane; and what counts as a contact
        World w;
        w.addPlane(at(0, 0, 0), {0, 1, 0});
        BodyDef d = at(0, 0, 0); d.type = BodyType::Kinematic; d.sensor = true; d.linearVelocity = {0.1f, 0, 0};
        w.addHeightField(d, makeHeightField(3, 3, 1, std::vector<float>(9, 0.1f)));
        w.addBox(at(0, 0.15, 0), {0.2f, 0.2f, 0.2f});
        run(w, 5);
        CHECK(w.contactCount() == 1 && w.contacts().size() == 1, "a box on a plane inside a sensor: contactCount %d, %zu contacts", w.contactCount(), w.contacts().size());
    }
}

int main() {
    slabs();
    dominoes();
    inclines();
    surfaces();
    bounces();
    sensors();
    filters();
    touching();
    tunnels();
    seams();
    blocks();
    compounds();
    spinning();
    locks();
    platforms();
    explosions();
    questions();
    sleeping();
    fallingAsleep();
    noAllocations();
    determinism();
    farAway();
    conservation();
    numbers();
    extremes();
    return finish("world3d_more");
}
