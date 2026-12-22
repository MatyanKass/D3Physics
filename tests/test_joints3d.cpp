// 3D joints against textbook mechanics. The convention under test everywhere: the free motion is
// that of A seen from B, counted from the pose at creation.
#include <algorithm>
#include <cmath>
#include <vector>

#include "check.h"
#include "d3/core/jobs.h"
#include "d3/core/math.h"
#include "d3/physics/d3/world.h"

using namespace d3;
using namespace d3::phys::dim3;

// s, m/s^2
static const float kDt = 1 / 60.0f, kG = 9.81f;

static int box(World& w, DVec3 at, Vec3 half, float density = 1000, BodyType type = BodyType::Dynamic, Quat q = {}) {
    BodyDef d; d.position = at; d.density = density; d.type = type; d.rotation = q;
    return w.addBox(d, half);
}
static void run(World& w, int steps) { for (int i = 0; i < steps; ++i) w.step(kDt); }
// The rotation of a (now) seen from b, about `axis` given in the world at creation (both unturned then).
static float angleAbout(const World& w, int a, int b, Vec3 axis) {
    const Quat r = (b >= 0 ? conj(w.rotation(b)) : Quat{}) * w.rotation(a);
    return 2 * std::atan2(r.x * axis.x + r.y * axis.y + r.z * axis.z, r.w);
}
static float wrap(float a) { while (a > kPi) a -= 2 * kPi; while (a < -kPi) a += 2 * kPi; return a; }

// A turned or moved frame for joints with a body B: a heavy free body, or the world.
struct Rig { World w; int a = -1, b = -1; };
static Rig rig(bool withB, Vec3 gravity = {0, 0, 0}) {
    Rig r;
    r.w.params.gravity = gravity;
    r.w.params.enableSleep = false;
    if (withB) { r.b = box(r.w, {0, 0, 0}, {0.5f, 0.5f, 0.5f}); r.w.setMass(r.b, 1e8f); }  // moves, but hardly
    r.a = box(r.w, {1.5, 0, 0}, {0.5f, 0.2f, 0.2f}, 1000);
    return r;
}

static void hinges() {
    for (int withB = 0; withB < 2; ++withB) {
        const Vec3 axis{0, 0, 1};
        JointDef d; d.type = JointType::Hinge; d.anchorA = {0.75, 0, 0}; d.axis = axis;
        {   // motor: turns A about +axis at the asked speed, seen from B
            Rig r = rig(withB);
            d.bodyA = r.a; d.bodyB = r.b; d.motor = true; d.motorSpeed = 2; d.motorForce = 1e5f; d.limit = false;
            const int j = r.w.createJoint(d);
            run(r.w, 30);
            const float rate = dot(r.w.angularVelocity(r.a) - r.w.angularVelocity(r.b), axis);
            CHECK(std::fabs(rate - 2) < 0.02f, "hinge motor (B %d): %g rad/s, asked 2", withB, rate);
            CHECK(std::fabs(r.w.jointPosition(j) - angleAbout(r.w, r.a, r.b, axis)) < 1e-3f && std::fabs(r.w.jointPosition(j) - 1.0f) < 0.04f, "hinge angle (B %d): %g, bodies say %g, expected 1", withB, r.w.jointPosition(j), angleAbout(r.w, r.a, r.b, axis));
            // the motor is as strong as it was told: alpha = M / I about the hinge (B is nearly fixed)
            r.w.setAngularVelocity(r.a, {}); r.w.setLinearVelocity(r.a, {});
            if (withB) { r.w.setAngularVelocity(r.b, {}); r.w.setLinearVelocity(r.b, {}); }
            r.w.setJointMotor(j, true, 1000, 50);
            r.w.step(kDt); r.w.step(kDt);
            const float w0 = dot(r.w.angularVelocity(r.a), axis);
            run(r.w, 60);
            const float m = r.w.mass(r.a), I = m * (1.0f + 0.16f) / 12 + m * 0.75f * 0.75f, got = dot(r.w.angularVelocity(r.a), axis) - w0;
            CHECK(std::fabs(got - 50 / I) < 0.03f * 50 / I, "hinge motor torque (B %d): %g rad/s^2, expected %g", withB, got, 50 / I);
        }
        for (float speed : {5.0f, -5.0f}) {  // limits stop it on the right side
            Rig r = rig(withB);
            d.bodyA = r.a; d.bodyB = r.b; d.motor = true; d.motorSpeed = speed; d.motorForce = 2000; d.limit = true; d.lower = -0.5f; d.upper = 0.8f;
            const int j = r.w.createJoint(d);
            run(r.w, 120);
            const float want = speed > 0 ? 0.8f : -0.5f;
            CHECK(std::fabs(r.w.jointPosition(j) - want) < 0.02f && std::fabs(angleAbout(r.w, r.a, r.b, axis) - want) < 0.02f, "hinge limit (B %d, speed %g): %g, bodies %g, expected %g", withB, speed, r.w.jointPosition(j), angleAbout(r.w, r.a, r.b, axis), want);
        }
        {   // spring: goes to the target; its frequency is the asked one
            Rig r = rig(withB);
            JointDef s; s.type = JointType::Hinge; s.anchorA = d.anchorA; s.axis = axis; s.bodyA = r.a; s.bodyB = r.b;
            s.springHertz = 2; s.springDamping = 1; s.springTarget = 0.6f;
            const int j = r.w.createJoint(s);
            run(r.w, 180);
            CHECK(std::fabs(r.w.jointPosition(j) - 0.6f) < 0.01f && std::fabs(angleAbout(r.w, r.a, r.b, axis) - 0.6f) < 0.01f, "hinge spring (B %d): %g, expected 0.6", withB, r.w.jointPosition(j));
            r.w.setJointSpring(j, 1, 0.02f, 0);
            float last = r.w.jointPosition(j), first = -1, second = -1;
            for (int i = 1; i < 240 && second < 0; ++i) {
                r.w.step(kDt);
                const float a = r.w.jointPosition(j);
                if (last > 0 && a <= 0) { const float t = (float(i) - a / (a - last)) * kDt; (first < 0 ? first : second) = t; }
                last = a;
            }
            CHECK(std::fabs(second - first - 1) < 0.05f, "hinge spring of 1 Hz (B %d): period %g s", withB, second - first);
        }
        {   // no room at all: limit lower == upper locks it there
            Rig r = rig(withB, {0, -kG, 0});
            if (withB) { r.w.setGravityScale(r.b, 0); }
            JointDef s; s.type = JointType::Hinge; s.anchorA = d.anchorA; s.axis = axis; s.bodyA = r.a; s.bodyB = r.b; s.limit = true;
            const int j = r.w.createJoint(s);
            run(r.w, 120);
            CHECK(std::fabs(r.w.jointPosition(j)) < 0.01f, "locked hinge (B %d) under gravity: %g rad", withB, r.w.jointPosition(j));
        }
    }
    // the angle stays right around the full circle and the hinge axis does not tilt
    World w; w.params.gravity = {0, 0, 0};
    const int a = box(w, {0.5, 0, 0}, {0.5f, 0.1f, 0.1f});
    const int j = w.createHingeJoint(a, -1, {0, 0, 0}, {0, 1, 0});
    w.setJointMotor(j, true, 3, 1e6f);
    float worst = 0;
    for (int i = 1; i <= 300; ++i) { w.step(kDt); worst = std::max(worst, std::fabs(wrap(w.jointPosition(j) - angleAbout(w, a, -1, {0, 1, 0})))); }
    CHECK(worst < 2e-3f && std::fabs(w.position(a).y) < 1e-4f, "hinge angle over 2 turns off by %g", worst);
}

static void sliders() {
    for (int withB = 0; withB < 2; ++withB) {
        const Vec3 axis = normalize(Vec3{1, 1, 0});
        auto way = [&](Rig& r) { const Vec3 b = r.b >= 0 ? r.w.position(r.b) : Vec3{}; return dot(r.w.position(r.a) - b - Vec3{1.5f, 0, 0}, axis); };
        JointDef d; d.type = JointType::Slider; d.anchorA = {1, 0, 0}; d.axis = axis; d.limit = true; d.lower = -0.3f; d.upper = 0.7f; d.motor = true; d.motorForce = 1e4f;
        for (float speed : {1.5f, -1.5f}) {
            Rig r = rig(withB);
            d.bodyA = r.a; d.bodyB = r.b; d.motorSpeed = speed;
            const int j = r.w.createJoint(d);
            run(r.w, 10);
            const Vec3 vb = r.b >= 0 ? r.w.linearVelocity(r.b) : Vec3{};
            const float v = dot(r.w.linearVelocity(r.a) - vb, axis);
            CHECK(std::fabs(v - speed) < 0.02f && std::fabs(r.w.jointPosition(j) - way(r)) < 1e-3f, "slider motor (B %d): %g m/s, asked %g; way %g, bodies %g", withB, v, speed, r.w.jointPosition(j), way(r));
            run(r.w, 100);
            const float want = speed > 0 ? 0.7f : -0.3f;
            CHECK(std::fabs(r.w.jointPosition(j) - want) < 0.005f && std::fabs(way(r) - want) < 0.01f, "slider limit (B %d): %g, bodies %g, expected %g", withB, r.w.jointPosition(j), way(r), want);
            const Quat q = r.w.rotation(r.a);
            CHECK(std::fabs(q.x) + std::fabs(q.y) + std::fabs(q.z) < 0.01f, "slider (B %d) lets the body turn", withB);
        }
        {   // a spring to a target; with gravity across the axis
            Rig r = rig(withB, {0, 0, -kG});
            if (withB) r.w.setGravityScale(r.b, 0);
            JointDef s; s.type = JointType::Slider; s.anchorA = d.anchorA; s.axis = axis; s.bodyA = r.a; s.bodyB = r.b; s.springHertz = 3; s.springTarget = 0.4f;
            const int j = r.w.createJoint(s);
            run(r.w, 180);
            CHECK(std::fabs(r.w.jointPosition(j) - 0.4f) < 0.01f && std::fabs(way(r) - 0.4f) < 0.01f, "slider spring (B %d): %g, bodies %g, expected 0.4", withB, r.w.jointPosition(j), way(r));
        }
    }
    // a lift: the motor holds the load, and the force in it is the weight
    World w; w.params.enableSleep = false;
    const int a = box(w, {0, 1, 0}, {0.5f, 0.1f, 0.5f}, 500);
    JointDef d; d.type = JointType::Slider; d.bodyA = a; d.anchorA = {0, 1, 0}; d.axis = {0, 1, 0}; d.motor = true; d.motorSpeed = 0.5f; d.motorForce = 5000;
    const int j = w.createJoint(d);
    run(w, 120);
    CHECK(std::fabs(w.position(a).y - 2) < 0.02f && std::fabs(w.jointForce(j) - w.mass(a) * kG) < 0.01f * w.mass(a) * kG, "lift: y %g expected 2, force %g N expected %g", w.position(a).y, w.jointForce(j), w.mass(a) * kG);
    w.setJointMotor(j, true, 0.5f, 0.5f * w.mass(a) * kG);  // too weak: sinks with g/2
    const float v0 = w.linearVelocity(a).y;
    run(w, 30);
    CHECK(std::fabs((w.linearVelocity(a).y - v0) + 0.25f * kG) < 0.05f, "weak lift: %g m/s after 0.5 s, expected %g", w.linearVelocity(a).y - v0, -0.25f * kG);
}

static void welds() {
    for (int withB = 0; withB < 2; ++withB) {
        World w; w.params.enableSleep = false;
        const int wall = withB ? box(w, {0, 2, 0}, {0.1f, 0.5f, 0.5f}, 1000, BodyType::Static) : -1;
        const int beam = box(w, {1.1, 2, 0}, {1.0f, 0.1f, 0.1f}, 500);  // 40 kg
        const int j = w.createWeldJoint(beam, wall, {0.1, 2, 0});
        const int load = box(w, {1.9, 2.3, 0}, {0.2f, 0.2f, 0.1f}, 1250);  // 40 kg on its end
        run(w, 300);
        const float droop = rotate(w.rotation(beam), {1, 0, 0}).y, force = 80 * kG, torque = (40 * 1.0f + 40 * 1.8f) * kG;
        CHECK(std::fabs(droop) < 0.02f && w.contactPoints(beam, load) > 0, "loaded weld (B %d): droops %g rad", withB, droop);
        CHECK(std::fabs(w.jointForce(j) - force) < 0.01f * force && std::fabs(w.jointTorque(j) - torque) < 0.02f * torque, "loaded weld (B %d): %g N expected %g, %g N*m expected %g", withB, w.jointForce(j), force, w.jointTorque(j), torque);
        // the read-out of the beam: weight + load + joint = 0
        const BodyForces f = w.forces(beam);
        CHECK(length(f.gravity + f.contact + f.joint + f.applied) < 0.02f * force, "forces on the beam do not balance: %g N left", length(f.gravity + f.contact + f.joint));
    }
    // springy weld: droop = M / k with k = I (2 pi f)^2, I about the weld
    World w; w.params.enableSleep = false;
    const int beam = box(w, {0.5, 0, 0}, {0.5f, 0.05f, 0.05f});
    JointDef d; d.type = JointType::Weld; d.bodyA = beam; d.springHertz = 4; d.springDamping = 0.5f;
    w.createJoint(d);
    run(w, 600);
    const float a = -std::asin(rotate(w.rotation(beam), {1, 0, 0}).y);
    const float m = w.mass(beam), I = m * (1 + 0.01f) / 12 + m * 0.25f, k = I * (2 * kPi * 4) * (2 * kPi * 4), want = m * kG * 0.5f / k;
    CHECK(std::fabs(a - want) < 0.05f * want, "springy weld droops %g rad, expected %g", a, want);
}

static void distances() {
    for (int withB = 0; withB < 2; ++withB) {
        World w; w.params.enableSleep = false;
        const int top = withB ? box(w, {0, 10, 0}, {0.2f, 0.2f, 0.2f}, 1000, BodyType::Static) : -1;
        const int a = box(w, {1, 8, 0}, {0.1f, 0.1f, 0.1f});
        const int rod = w.createDistanceJoint(a, top, {1, 8, 0}, {0, 10, 0});
        const float L = std::sqrt(5.0f);
        float worst = 0;
        for (int i = 0; i < 600; ++i) { w.step(kDt); worst = std::max(worst, std::fabs(w.jointPosition(rod) - L)); }
        CHECK(worst < 0.01f, "rod (B %d) changes its length by %g m", withB, worst);
        // a rod also pushes
        World u; u.params.enableSleep = false;
        const int prop = withB ? box(u, {0, 0, 0}, {0.2f, 0.2f, 0.2f}, 1000, BodyType::Static) : -1;
        const int b = box(u, {0, 2, 0}, {0.1f, 0.1f, 0.1f});
        const int stick = u.createDistanceJoint(b, prop, {0, 2, 0}, {0, 0, 0});
        run(u, 5);
        CHECK(std::fabs(u.position(b).y - 2) < 0.002f && std::fabs(u.jointForce(stick) - u.mass(b) * kG) < 0.05f * u.mass(b) * kG, "stick (B %d): y %g, %g N", withB, u.position(b).y, u.jointForce(stick));
    }
    {   // spring: hangs m g / k lower, k = m (2 pi f)^2
        World w; w.params.enableSleep = false;
        const int a = box(w, {0, 8, 0}, {0.1f, 0.1f, 0.1f});
        JointDef d; d.type = JointType::Distance; d.bodyA = a; d.anchorA = {0, 8, 0}; d.anchorB = {0, 10, 0}; d.springHertz = 1.5f; d.springDamping = 0.3f;
        const int j = w.createJoint(d);
        run(w, 900);
        const float om = 2 * kPi * 1.5f, want = kG / (om * om);
        CHECK(std::fabs(w.jointPosition(j) - 2 - want) < 0.02f * want && std::fabs(w.jointForce(j) - w.mass(a) * kG) < 0.01f * w.mass(a) * kG, "spring: stretched by %g m, expected %g", w.jointPosition(j) - 2, want);
    }
    {   // spring with a stop in both directions
        World w; w.params.enableSleep = false;
        const int a = box(w, {0, 8, 0}, {0.1f, 0.1f, 0.1f});
        JointDef d; d.type = JointType::Distance; d.bodyA = a; d.anchorA = {0, 8, 0}; d.anchorB = {0, 10, 0}; d.springHertz = 0.5f; d.springDamping = 0.1f; d.limit = true; d.lower = 1.5f; d.upper = 2.2f;
        const int j = w.createJoint(d);
        run(w, 300);
        CHECK(std::fabs(w.jointPosition(j) - 2.2f) < 0.005f, "spring with a stop: %g, expected 2.2", w.jointPosition(j));
    }
    {   // rope: free until taut, then holds; the fall is stopped without a bounce back
        World w; w.params.enableSleep = false;
        const int a = box(w, {0, 9.5, 0}, {0.1f, 0.1f, 0.1f});
        const int j = w.createDistanceJoint(a, -1, {0, 9.5, 0}, {0, 10, 0}, 3, true);
        run(w, 30);
        CHECK(std::fabs(w.linearVelocity(a).y + 0.5f * kG) < 0.05f && w.jointForce(j) == 0, "slack rope: v %g, force %g", w.linearVelocity(a).y, w.jointForce(j));
        run(w, 120);
        CHECK(std::fabs(w.jointPosition(j) - 3) < 0.005f && std::fabs(w.jointForce(j) - w.mass(a) * kG) < 0.01f * w.mass(a) * kG, "taut rope: length %g, force %g N, weight %g", w.jointPosition(j), w.jointForce(j), w.mass(a) * kG);
    }
}

static void balls() {
    for (int withB = 0; withB < 2; ++withB) {
        // cone: a stick on a shoulder, pulled sideways, stops at the angle
        for (float cone : {0.4f, 1.2f, 2.5f}) {
            Rig r = rig(withB);
            JointDef d; d.type = JointType::Ball; d.bodyA = r.a; d.bodyB = r.b; d.anchorA = {0.75, 0, 0}; d.axis = {1, 0, 0}; d.coneAngle = cone;
            const int j = r.w.createJoint(d);
            const Vec3 side = normalize(Vec3{0, 0.6f, 0.8f});
            for (int i = 0; i < 240; ++i) {
                const Vec3 x = rotate(r.w.rotation(r.a), {1, 0, 0});  // always across the stick, in the plane of `side`
                const Vec3 bx = r.b >= 0 ? rotate(r.w.rotation(r.b), {1, 0, 0}) : Vec3{1, 0, 0};
                Vec3 n = normalize(cross(bx, side));
                r.w.applyForce(r.a, cross(n, x) * 200, r.w.worldPosition(r.a));
                r.w.step(kDt);
            }
            const Vec3 x = rotate(r.w.rotation(r.a), {1, 0, 0}), bx = r.b >= 0 ? rotate(r.w.rotation(r.b), {1, 0, 0}) : Vec3{1, 0, 0};
            const float a = std::acos(std::min(1.0f, dot(x, bx)));
            CHECK(std::fabs(a - cone) < 0.02f && std::fabs(r.w.jointPosition(j) - a) < 2e-3f, "cone (B %d) of %g: %g, joint says %g", withB, cone, a, r.w.jointPosition(j));
        }
        // twist: A turned about the axis stops at the limits, + about +axis; free inside
        for (float torque : {60.0f, -60.0f}) {
            Rig r = rig(withB);
            JointDef d; d.type = JointType::Ball; d.bodyA = r.a; d.bodyB = r.b; d.anchorA = {0.75, 0, 0}; d.axis = {1, 0, 0}; d.twistLimit = true; d.twistLower = -0.3f; d.twistUpper = 0.9f;
            r.w.createJoint(d);
            for (int i = 0; i < 240; ++i) { r.w.applyTorque(r.a, rotate(r.w.rotation(r.a), {1, 0, 0}) * torque); r.w.step(kDt); }
            const float a = angleAbout(r.w, r.a, r.b, {1, 0, 0}), want = torque > 0 ? 0.9f : -0.3f;
            CHECK(std::fabs(a - want) < 0.03f, "twist (B %d): %g, expected %g", withB, a, want);
        }
        {   // the spring pulls back to the start pose
            Rig r = rig(withB);
            JointDef d; d.type = JointType::Ball; d.bodyA = r.a; d.bodyB = r.b; d.anchorA = {0.75, 0, 0}; d.axis = {1, 0, 0}; d.springHertz = 3;
            const int j = r.w.createJoint(d);
            r.w.applyAngularImpulse(r.a, {30, 200, 300});
            run(r.w, 3);
            const float out = r.w.jointPosition(j);
            run(r.w, 200);
            CHECK(out > 0.02f && r.w.jointPosition(j) < 0.005f, "ball spring (B %d): %g, then %g", withB, out, r.w.jointPosition(j));
        }
    }
    // twist and cone together under a random beating: never far outside
    World w; w.params.gravity = {0, 0, 0}; w.params.enableSleep = false;
    const int a = box(w, {0.5, 0, 0}, {0.5f, 0.15f, 0.1f});
    JointDef d; d.type = JointType::Ball; d.bodyA = a; d.axis = {1, 0, 0}; d.coneAngle = 0.7f; d.twistLimit = true; d.twistLower = -0.5f; d.twistUpper = 0.5f;
    const int j = w.createJoint(d);
    Rng r(3);
    float cone = 0, open = 0;
    for (int i = 0; i < 1200; ++i) {
        if (i % 20 == 0) { const float x = r.range(-30, 30), y = r.range(-30, 30), z = r.range(-30, 30); w.applyAngularImpulse(a, {x, y, z}); }
        w.step(kDt);
        cone = std::max(cone, w.jointPosition(j));
        open = std::max(open, length(w.jointAnchorA(j) - w.jointAnchorB(j)));
    }
    CHECK(cone < 0.85f && open < 0.02f, "beaten shoulder: cone 0.7 reached %g, joint opened by %g m", cone, open);
}

static void wheels() {
    World w; w.params.enableSleep = false; w.params.groundPlane = true;
    const float R = 0.35f;
    BodyDef cd; cd.position = {0, 0.9, 0}; cd.density = 250;
    const int car = w.addBox(cd, {1.8f, 0.25f, 0.8f});  // 720 kg, forwards = +x
    int wheel[4], joint[4];
    for (int i = 0; i < 4; ++i) {
        const float x = i < 2 ? 1.3f : -1.3f, z = (i & 1) ? 0.9f : -0.9f;
        BodyDef bd; bd.position = {x, 0.6, z}; bd.rotation = axisAngle({1, 0, 0}, 0.5f * kPi); bd.friction = 1.2f; bd.density = 300;
        wheel[i] = w.addHull(bd, makeCylinderHull(R, 0.1f, 32));
        JointDef d; d.type = JointType::Wheel; d.bodyA = wheel[i]; d.bodyB = car; d.anchorA = bd.position; d.axis = {0, 1, 0}; d.axis2 = {0, 0, -1};
        d.springHertz = 2; d.springDamping = 0.7f; d.limit = true; d.lower = -0.25f; d.upper = 0.25f;
        joint[i] = w.createJoint(d);
    }
    run(w, 180);
    float force = 0;
    for (int j : joint) force += w.jointForce(j);
    CHECK(std::fabs(force - w.mass(car) * kG) < 0.02f * w.mass(car) * kG, "four springs carry %g N, the car weighs %g", force, w.mass(car) * kG);
    // the way of the wheel: up is positive, seen from the car
    const float way = w.jointPosition(joint[0]), real = w.position(wheel[0]).y - (w.position(car).y - 0.3f);
    CHECK(way > 0.005f && std::fabs(way - real) < 0.01f, "wheel way %g, bodies say %g", way, real);
    // spin about axis2 = -z: rolling forwards along +x
    for (int j : joint) w.setJointMotor(j, true, 10, 400);
    run(w, 300);
    const float v = w.linearVelocity(car).x;
    CHECK(std::fabs(v - 10 * R) < 0.05f * 10 * R && std::fabs(w.position(car).z) < 0.3f, "car drives %g m/s, wheels turn at %g; drift %g m", v, 10 * R, w.position(car).z);
    // steer both front wheels about +y: the car turns the same way
    for (int j : joint) w.setJointMotor(j, false, 0, 0);  // coasting: four wheels of one speed would plough straight on
    w.setWheelSteer(joint[0], 0.3f); w.setWheelSteer(joint[1], 0.3f);
    run(w, 120);  // the tyres need a while to settle
    const Vec3 rate = w.angularVelocity(car);
    const Vec3 z = invRotate(w.rotation(car), rotate(w.rotation(wheel[0]), {0, 1, 0}));  // axle of the wheel seen from the car
    const float turned = std::atan2(z.x, z.z);
    CHECK(std::fabs(std::fabs(turned) - 0.3f) < 0.03f && z.x * (z.z > 0 ? 1.0f : -1.0f) > 0, "steer 0.3 rad: the axle is turned by %g", turned);
    // bicycle model: v / wheelbase * tan(steer)
    const float want = length(w.linearVelocity(car)) / 2.6f * std::tan(0.3f);
    CHECK(rate.y > 0.8f * want && rate.y < 1.1f * want, "steer: yaw rate %g rad/s, bicycle model %g", rate.y, want);
    // the suspension stops at its limits when the car is lifted
    w.setTransform(car, {0, 5, 0}, {});
    for (int i = 0; i < 4; ++i) w.setTransform(wheel[i], {i < 2 ? 1.3 : -1.3, 4.7, (i & 1) ? 0.9 : -0.9}, axisAngle({1, 0, 0}, 0.5f * kPi));
    w.setGravityScale(car, 0); w.setLinearVelocity(car, {}); w.setAngularVelocity(car, {});
    for (int i = 0; i < 4; ++i) { w.setLinearVelocity(wheel[i], {}); w.setAngularVelocity(wheel[i], {}); w.setJointSpring(joint[i], 0, 0, 0); }
    run(w, 40);
    CHECK(std::fabs(w.jointPosition(joint[0]) + 0.25f) < 0.02f, "hanging wheel at %g, limit -0.25", w.jointPosition(joint[0]));
}

static void motors() {
    for (int withB = 0; withB < 2; ++withB) {
        Rig r = rig(withB);
        JointDef d; d.type = JointType::Motor; d.bodyA = r.a; d.bodyB = r.b; d.anchorA = {1.5, 0, 0}; d.maxForce = 5000; d.maxTorque = 5000; d.springHertz = 4;
        const int j = r.w.createJoint(d);
        const Quat q = axisAngle({1, 2, 0.5f}, 0.8f);
        r.w.setMotorTarget(j, {2.5, 1, 0.5}, q);
        run(r.w, 240);
        const Quat e = conj(q) * r.w.rotation(r.a);
        CHECK(length(r.w.position(r.a) - Vec3{2.5f, 1, 0.5f}) < 0.02f && std::sqrt(e.x * e.x + e.y * e.y + e.z * e.z) < 0.01f, "motor joint (B %d) at %g %g %g, turned %g off", withB, r.w.position(r.a).x, r.w.position(r.a).y, r.w.position(r.a).z, std::sqrt(e.x * e.x + e.y * e.y + e.z * e.z));
        if (withB) {  // the target moves with B
            r.w.setTransform(r.b, {0, 10, 0}, {});
            run(r.w, 400);
            const Vec3 seen = invRotate(r.w.rotation(r.b), r.w.position(r.a) - r.w.position(r.b));
            CHECK(length(seen - Vec3{2.5f, 1, 0.5f}) < 0.01f, "motor target does not follow B: %g away", length(seen - Vec3{2.5f, 1, 0.5f}));
        }
    }
    // limited force: holds what it can, drops what it cannot
    World w; w.params.enableSleep = false;
    const int a = box(w, {0, 5, 0}, {0.1f, 0.1f, 0.1f});  // 8 kg = 78 N
    JointDef d; d.type = JointType::Motor; d.bodyA = a; d.anchorA = {0, 5, 0}; d.maxForce = 100;
    const int j = w.createJoint(d);
    run(w, 60);
    CHECK(std::fabs(w.position(a).y - 5) < 0.01f && std::fabs(w.jointForce(j) - 8 * kG) < 1, "hand holds 8 kg: y %g, %g N", w.position(a).y, w.jointForce(j));
    w.setMass(a, 20);  // 196 N: falls with (196 - 100) / 20
    run(w, 60);
    CHECK(std::fabs(w.linearVelocity(a).y + (20 * kG - 100) / 20) < 0.1f, "too heavy for the hand: %g m/s, expected %g", w.linearVelocity(a).y, -(20 * kG - 100) / 20);
}

static void breaking() {
    // a rope that bears 1000 N holds 90 kg and tears at 110 kg
    for (float kg : {90.0f, 110.0f}) {
        World w; w.params.enableSleep = false;
        const int a = box(w, {0, 0, 0}, {0.2f, 0.2f, 0.2f});
        w.setMass(a, kg);
        JointDef d; d.type = JointType::Ball; d.bodyA = a; d.anchorA = {0, 1, 0}; d.breakForce = 1000;
        const int j = w.createJoint(d);
        size_t breaks = 0;
        JointBreakEvent e{};
        for (int i = 0; i < 60; ++i) { w.step(kDt); breaks += w.jointBreaks().size(); if (!w.jointBreaks().empty()) e = w.jointBreaks()[0]; }
        CHECK((breaks == 1) == (kg > 100) && w.jointAlive(j) == (kg < 100) && w.jointCount() == (kg < 100), "%g kg on a joint for 1000 N: %zu breaks", kg, breaks);
        if (breaks) CHECK(e.joint == j && e.force > 1000 && e.force < 1200 && w.position(a).y < -2, "break event: joint %d of %d, %g N, y %g", e.joint, j, e.force, w.position(a).y);
    }
    // torque: a shelf
    for (float half : {0.5f, 1.0f}) {
        World w; w.params.enableSleep = false;
        const int a = box(w, {half, 0, 0}, {half, 0.05f, 0.1f});
        JointDef d; d.type = JointType::Weld; d.bodyA = a; d.breakTorque = 150;
        const int j = w.createJoint(d);
        run(w, 30);
        const float torque = w.mass(a) * kG * half;  // 20 kg: 98 N*m, 40 kg: 392
        CHECK(w.jointAlive(j) == (torque < 150), "shelf with %g N*m on a weld for 150: alive %d", torque, w.jointAlive(j));
    }
    // a torn joint wakes and frees a sleeping kinematic partner without moving it
    World w;
    const int lift = box(w, {0, 10, 0}, {0.5f, 0.1f, 0.5f}, 1000, BodyType::Kinematic);
    BodyDef bd; bd.position = {0, 8, 0}; bd.allowSleep = false;
    const int a = w.addBox(bd, {0.2f, 0.2f, 0.2f});
    for (int i = 0; i < 20; ++i) { BodyDef o; o.position = {5.0 + 2 * i, 0, 0}; o.linearVelocity = {3, 0, 0}; o.gravityScale = 0; o.allowSleep = false; w.addSphere(o, 0.3f); }
    JointDef d; d.type = JointType::Ball; d.bodyA = a; d.bodyB = lift; d.anchorA = {0, 9, 0}; d.breakForce = 2000;
    w.createJoint(d);
    run(w, 200);
    CHECK(!w.isAwake(lift) && w.jointCount() == 1, "the lift should sleep here");
    w.applyForce(a, {0, -5000, 0});
    w.step(kDt);
    CHECK(w.jointBreaks().size() == 1 && w.position(lift).x == 0 && w.position(lift).y == 10, "tearing moved the lift to %g %g", w.position(lift).x, w.position(lift).y);
    run(w, 10);
    CHECK(w.position(lift).x == 0 && w.position(lift).y == 10, "after tearing the lift is at %g %g", w.position(lift).x, w.position(lift).y);
}

// A joint is a spring of `jointHertz` between the two masses: under the force F it opens by
// F / (m w^2), w = 2 pi jointHertz, m = effective mass at the anchor.
static float opening(const World& w, float F, float m) { const float o = 2 * kPi * w.params.jointHertz; return F / (m * o * o); }

static void structures() {
    {   // a chain of 60 links with a heavy ball: every link carries what hangs below
        World w; w.params.enableSleep = false;
        const int n = 60;
        std::vector<int> link, joint;
        for (int i = 0; i < n; ++i) {
            link.push_back(box(w, {0, -0.1 - 0.2 * i, 0}, {0.02f, 0.1f, 0.02f}));
            joint.push_back(w.createBallJoint(link[size_t(i)], i ? link[size_t(i - 1)] : -1, {0, -0.2 * i, 0}));
        }
        run(w, 600);
        float open = 0;
        for (int j : joint) open = std::max(open, length(w.jointAnchorA(j) - w.jointAnchorB(j)));
        const float weight = 60 * w.mass(link[0]) * kG;
        CHECK(std::fabs(w.jointForce(joint[0]) - weight) < 0.02f * weight, "chain: top joint %g N, chain weighs %g", w.jointForce(joint[0]), weight);
        const float want = opening(w, weight, 0.5f * w.mass(link[0]));
        CHECK(open > 0.8f * want && open < 1.1f * want, "chain: joints open by %g m, formula %g", open, want);
    }
    for (float ratio : {10.0f, 100.0f, 1000.0f}) {  // heavy load on a light chain, let go from the side
        World w; w.params.enableSleep = false;
        const int n = 10;
        std::vector<int> joint;
        int prev = -1;
        for (int i = 0; i < n; ++i) {
            const int a = box(w, {0.1 + 0.2 * i, 0, 0}, {0.1f, 0.02f, 0.02f}, 1000);
            joint.push_back(w.createBallJoint(a, prev, {0.2 * i, 0, 0}));
            prev = a;
        }
        const int load = box(w, {0.2 * n + 0.2, 0, 0}, {0.2f, 0.2f, 0.2f});
        w.setMass(load, 0.32f * ratio);
        joint.push_back(w.createBallJoint(load, prev, {0.2 * n, 0, 0}));
        const float e0 = w.kineticEnergy() + w.potentialEnergy();
        float open = 0, gain = -1e30f, pull = 0;
        for (int i = 0; i < 600; ++i) {
            w.step(kDt);
            for (int j : joint) { open = std::max(open, length(w.jointAnchorA(j) - w.jointAnchorB(j))); pull = std::max(pull, w.jointForce(j)); }
            gain = std::max(gain, w.kineticEnergy() + w.potentialEnergy() - e0);
        }
        const float scale = w.mass(load) * kG * 2;
        std::printf("chain with a load %g times a link: opens by at most %.1f mm, energy gain %.3f%%\n", ratio, open * 1000, 100 * gain / scale);
        // across a rod its end weighs a quarter of the rod: two of them give m / 8
        const float most = opening(w, pull, 0.32f / 8);
        CHECK(open < most && gain < 0.01f * scale, "mass ratio %g: opens %g m, at most %g expected; energy grows by %g of %g J", ratio, open, most, gain, scale);
        CHECK(open < (ratio < 50 ? 0.03f : (ratio < 500 ? 0.08f : 1.5f)), "mass ratio %g: opens %g m, worse than it was", ratio, open);
    }
    {   // a plank bridge with boxes on it
        World w;
        const int n = 20;
        int prev = -1;
        std::vector<int> joint, plank, cargo;
        for (int i = 0; i < n; ++i) {
            BodyDef pd; pd.position = {0.25 + 0.5 * i, 5, 0}; pd.density = 600; pd.angularDamping = pd.linearDamping = 0.5f;  // joints have no friction of their own
            const int a = w.addBox(pd, {0.24f, 0.05f, 0.8f});
            for (double z : {-0.7, 0.7}) joint.push_back(w.createBallJoint(a, prev, {0.5 * i, 5, z}));
            prev = a;
            plank.push_back(a);
        }
        for (double z : {-0.7, 0.7}) joint.push_back(w.createBallJoint(prev, -1, {0.5 * n, 5, z}));
        for (int i = 0; i < 5; ++i) cargo.push_back(box(w, {2.0 + 1.5 * i, 5.8, 0}, {0.3f, 0.3f, 0.3f}, 500));
        run(w, 1500);
        float open = 0;
        for (int j : joint) open = std::max(open, length(w.jointAnchorA(j) - w.jointAnchorB(j)));
        int on = 0;
        for (int c : cargo) on += w.position(c).y > 3;
        CHECK(open < 0.02f && on == 5 && std::fabs(w.position(plank[9]).x - (10 - w.position(plank[10]).x)) < 0.2f, "bridge: joints open %g m, %d of 5 boxes on it", open, on);
        CHECK(w.awakeCount() == 0, "bridge still awake after 25 s: %d", w.awakeCount());
    }
    {   // ragdolls thrown on a heap: joints hold, limits hold, and it comes to rest
        World w; w.params.groundPlane = true;
        std::vector<int> joint, all;
        for (int k = 0; k < 6; ++k) {
            const double y = 2 + 2.2 * k, x = 0.2 * (k % 3);
            auto part = [&](double px, double py, float half, float r, bool flat) {
                BodyDef d; d.position = {x + px, y + py, 0}; if (flat) d.rotation = axisAngle({0, 0, 1}, 0.5f * kPi);
                d.angularDamping = 3;  // the friction of joints and flesh
                all.push_back(w.addCapsule(d, half, r));
                return all.back();
            };
            auto ball = [&](int a, int b, double px, double py, Vec3 axis, float cone) {
                JointDef d; d.type = JointType::Ball; d.bodyA = a; d.bodyB = b; d.anchorA = {x + px, y + py, 0}; d.axis = axis; d.coneAngle = cone; d.twistLimit = true; d.twistLower = -0.5f; d.twistUpper = 0.5f;
                joint.push_back(w.createJoint(d));
            };
            auto hinge = [&](int a, int b, double px, double py, float lo, float hi) {
                JointDef d; d.type = JointType::Hinge; d.bodyA = a; d.bodyB = b; d.anchorA = {x + px, y + py, 0}; d.axis = {0, 0, 1}; d.limit = true; d.lower = lo; d.upper = hi;
                joint.push_back(w.createJoint(d));
            };
            const int chest = part(0, 0.3, 0.15f, 0.15f, false), hip = part(0, -0.1, 0.05f, 0.14f, true), head = part(0, 0.75, 0.05f, 0.1f, false);
            ball(hip, chest, 0, 0.08, {0, -1, 0}, 0.4f); ball(head, chest, 0, 0.6, {0, 1, 0}, 0.6f);
            for (double s : {-1.0, 1.0}) {
                const int up = part(s * 0.33, 0.5, 0.12f, 0.05f, true), low = part(s * 0.62, 0.5, 0.11f, 0.045f, true);
                ball(up, chest, s * 0.17, 0.5, {float(s), 0, 0}, 1.4f); hinge(low, up, s * 0.48, 0.5, s > 0 ? 0.0f : -2.2f, s > 0 ? 2.2f : 0.0f);
                const int thigh = part(s * 0.1, -0.42, 0.16f, 0.07f, false), shin = part(s * 0.1, -0.85, 0.16f, 0.06f, false);
                ball(thigh, hip, s * 0.1, -0.2, {0, -1, 0}, 1.0f); hinge(shin, thigh, s * 0.1, -0.64, -2.3f, 0);
            }
        }
        float open = 0;
        for (int i = 0; i < 1200; ++i) { w.step(kDt); if (i > 300) for (int j : joint) open = std::max(open, length(w.jointAnchorA(j) - w.jointAnchorB(j))); }
        int below = 0;
        for (int b : all) below += w.position(b).y < 0;
        CHECK(open < 0.01f && below == 0 && w.kineticEnergy() < 1, "ragdolls: joints open %g m, %d parts below the floor, %g J left", open, below, w.kineticEnergy());
        CHECK(w.awakeCount() == 0, "six ragdolls: %d of %zu parts awake after 20 s", w.awakeCount(), all.size());
    }
}

static void pendulums() {
    // double pendulum, released high: energy never grows and hardly shrinks
    World w; w.params.enableSleep = false;
    const int a = box(w, {0.5, 0, 0}, {0.5f, 0.05f, 0.05f}), b = box(w, {1.5, 0, 0}, {0.5f, 0.05f, 0.05f});
    const int j1 = w.createHingeJoint(a, -1, {0, 0, 0}, {0, 0, 1}), j2 = w.createHingeJoint(b, a, {1, 0, 0}, {0, 0, 1});
    w.setAngularVelocity(a, {0, 0, 2}); w.setLinearVelocity(a, {0, 1, 0}); w.setAngularVelocity(b, {0, 0, 2}); w.setLinearVelocity(b, {0, 3, 0});
    const float e0 = w.kineticEnergy() + w.potentialEnergy(), scale = 2 * w.mass(a) * kG * 1.0f;
    float top = -1e30f, open = 0;
    for (int i = 0; i < 3600; ++i) {
        w.step(kDt);
        top = std::max(top, w.kineticEnergy() + w.potentialEnergy() - e0);
        open = std::max(open, std::max(length(w.jointAnchorA(j1) - w.jointAnchorB(j1)), length(w.jointAnchorA(j2) - w.jointAnchorB(j2))));
    }
    const float left = w.kineticEnergy() + w.potentialEnergy() - e0;
    std::printf("double pendulum, 60 s: energy at most %+.2f%%, at the end %+.2f%% of its swing\n", 100 * top / scale, 100 * left / scale);
    CHECK(top < 0.002f * scale && open < 0.01f && std::fabs(w.position(b).z) < 1e-3f, "double pendulum: energy grew by %g of %g J, opened by %g m", top, scale, open);
}

// Two free bodies: whatever the joint does, it must not create momentum.
static void momentum() {
    for (int t = 0; t < 7; ++t) {
        World w; w.params.gravity = {0, 0, 0}; w.params.enableSleep = false;
        BodyDef bd; bd.linearVelocity = {1, 2, 0.5f}; bd.angularVelocity = {0.5f, 1, 2};
        const int a = w.addBox(bd, {0.5f, 0.3f, 0.2f});
        bd.position = {1.2, 0.1, 0}; bd.linearVelocity = {-1, 0, 0.3f}; bd.angularVelocity = {0, -1, 0.5f}; bd.density = 2000;
        const int b = w.addBox(bd, {0.4f, 0.4f, 0.3f});
        JointDef d; d.type = JointType(t); d.bodyA = a; d.bodyB = b; d.anchorA = {0.6, 0.05, 0.1}; d.anchorB = {1.0, 0, 0}; d.axis = {0, 1, 0};
        d.limit = t == 1 || t == 4 || t == 5; d.lower = -0.2f; d.upper = 0.2f; d.motor = t == 1 || t == 4 || t == 5; d.motorSpeed = 1; d.motorForce = 50;
        d.coneAngle = 0.5f; d.springHertz = t == 5 || t == 3 ? 3.0f : 0.0f;
        const int j = w.createJoint(d);
        CHECK(j >= 0, "joint type %d was refused", t);
        const Vec3 p0 = w.linearMomentum(), l0 = w.angularMomentum();
        run(w, 300);
        const float dp = length(w.linearMomentum() - p0) / length(p0), dl = length(w.angularMomentum() - l0) / length(l0);
        CHECK(dp < 1e-4f && dl < 3e-3f, "joint type %d: momentum changed by %g, angular by %g", t, dp, dl);
    }
}

static void changes() {
    {   // attaching a shape or changing the type leaves the anchors where they are
        World w; w.params.gravity = {0, 0, 0};
        const int a = box(w, {0, 0, 0}, {0.5f, 0.5f, 0.5f}), b = box(w, {2, 0, 0}, {0.5f, 0.5f, 0.5f});
        const int j = w.createWeldJoint(a, b, {1, 0.2, 0.3});
        ShapeDef s; s.position = {-1, 2, 0}; s.rotation = axisAngle({1, 1, 0}, 0.4f);
        const int extra = w.attachBox(a, s, {0.2f, 0.7f, 0.4f});
        auto check = [&](const char* when) {
            const Vec3 p = w.jointAnchorA(j), q = w.jointAnchorB(j);
            CHECK(length(p - Vec3{1, 0.2f, 0.3f}) < 1e-5f && length(q - Vec3{1, 0.2f, 0.3f}) < 1e-5f, "%s: anchors at %g %g %g and %g %g %g", when, p.x, p.y, p.z, q.x, q.y, q.z);
            const Vec3 pa = w.position(a);
            run(w, 30);
            const Quat q2 = w.rotation(a);
            CHECK(length(w.position(a) - pa) < 1e-4f && std::fabs(q2.x) + std::fabs(q2.y) + std::fabs(q2.z) < 1e-4f, "%s: the weld moved the body", when);
        };
        check("shape attached");
        w.setBodyType(a, BodyType::Kinematic); check("made kinematic");
        w.setBodyType(a, BodyType::Dynamic); check("made dynamic");
        w.detachShape(extra); check("shape detached");
    }
    {   // joined bodies pass through each other until the joint goes, then they push apart
        World w; w.params.gravity = {0, 0, 0};
        const int a = box(w, {0, 0, 0}, {0.5f, 0.5f, 0.5f}), b = box(w, {0.8, 0, 0}, {0.5f, 0.5f, 0.5f});
        const int j = w.createWeldJoint(a, b, {0.4, 0, 0});
        run(w, 60);
        CHECK(w.contactPoints(a, b) == 0 && w.contactCount() == 0, "joined bodies touch");
        w.destroyJoint(j);
        run(w, 60);
        CHECK(!w.jointAlive(j) && w.position(b).x - w.position(a).x > 0.98f, "freed bodies stay %g m apart, expected 1", w.position(b).x - w.position(a).x);
    }
    {   // a rope to a sleeping lift: the load follows when the lift starts
        World w;
        const int lift = box(w, {0, 10, 0}, {0.5f, 0.1f, 0.5f}, 1000, BodyType::Kinematic), load = box(w, {0, 7, 0}, {0.2f, 0.2f, 0.2f});
        w.createDistanceJoint(load, lift, {0, 7.2, 0}, {0, 9.9, 0}, -1, true);
        run(w, 300);
        CHECK(!w.isAwake(load) && !w.isAwake(lift), "lift and load should sleep");
        w.setLinearVelocity(lift, {0, 1, 0});
        run(w, 120);
        CHECK(std::fabs(w.position(load).y - 9) < 0.03f, "the load is at %g, expected 9", w.position(load).y);
        w.setLinearVelocity(lift, {});
        run(w, 300);
        CHECK(!w.isAwake(load), "the load does not fall asleep again");
        w.setTransform(lift, {0, 15, 0}, {});
        run(w, 1);
        CHECK(w.isAwake(load), "teleporting the lift did not wake the load");
    }
    {   // stale and wrong numbers
        World w;
        const int a = box(w, {0, 0, 0}, {0.5f, 0.5f, 0.5f});
        const int j = w.createBallJoint(a, -1, {0, 1, 0});
        w.destroyBody(a);
        CHECK(w.jointCount() == 0 && !w.jointAlive(j) && w.jointForce(j) == 0 && w.jointPosition(j) == 0, "a joint outlived its body");
        CHECK(w.createBallJoint(a, -1, {0, 0, 0}) == -1 && w.createBallJoint(-1, -1, {0, 0, 0}) == -1, "a joint to a dead body");
        const int b = box(w, {0, 0, 0}, {0.5f, 0.5f, 0.5f});
        CHECK(w.createBallJoint(b, b, {0, 0, 0}) == -1 && w.createBallJoint(b, a, {0, 0, 0}) == -1, "a joint to itself");
        CHECK(w.createBallJoint(b, -1, {std::nan(""), 0, 0}) == -1, "an anchor that is not a number");
        w.destroyJoint(j); w.destroyJoint(12345); w.destroyJoint(-5);
    }
}

// Bodies tied together at random over metres, with motors and limits that contradict each other:
// it cannot be satisfied, but it must not blow up, and no broken number may stay behind.
static void tangle() {
    World w; w.params.groundPlane = true;
    Rng r(5);
    std::vector<int> ids, joint;
    for (int i = 0; i < 120; ++i) {
        const float x = r.range(-4, 4), y = r.range(0.5f, 6), z = r.range(-4, 4);
        ids.push_back(box(w, {double(x), double(y), double(z)}, {0.25f, 0.15f, 0.2f}));
    }
    const float e0 = w.potentialEnergy();
    for (int i = 0; i < 240; ++i) {
        JointDef d; d.type = i % 2 ? JointType::Ball : JointType::Hinge;
        const int a = int(r.next() % 120), b = int(r.next() % 120);
        if (a == b) continue;
        d.bodyA = ids[size_t(a)]; d.bodyB = ids[size_t(b)]; d.anchorA = w.position(d.bodyA) + Vec3{0.2f, 0, 0}; d.coneAngle = 0.3f; d.limit = i % 3 == 0; d.lower = -0.1f; d.upper = 0.1f;
        joint.push_back(w.createJoint(d));
    }
    float most = 0;
    for (int i = 0; i < 600; ++i) { w.step(kDt); most = std::max(most, w.kineticEnergy()); }
    CHECK(most < 1.5f * e0 && w.kineticEnergy() < 0.2f * e0, "tangle: at most %g J, at the end %g J, had %g J of height", most, w.kineticEnergy(), e0);
}

// Springs between bodies that hang on several joints: at rest they must stay at rest. (A spring made
// for the inertia of a body on a long lever is far too strong for the body itself.)
static void springTangle() {
    for (JointType type : {JointType::Ball, JointType::Weld, JointType::Slider, JointType::Wheel}) {
        int wild = 0;
        float most = 0;
        for (uint32_t seed = 0; seed < 20; ++seed) {
            World w; w.params.gravity = {}; w.params.enableSleep = false;
            Rng r(seed * 31 + 7);
            std::vector<int> ids;
            for (int i = 0; i < 30; ++i) {
                const float x = r.range(-4, 4), y = r.range(1, 6), z = r.range(-4, 4), a = r.range(0.1f, 0.8f), b = r.range(0.1f, 0.8f), c = r.range(0.1f, 0.8f);
                BodyDef d; d.position = {double(x), double(y), double(z)}; d.density = r.range(100, 5000); d.filter.mask = 0;
                ids.push_back(i % 2 ? w.addBox(d, {a, b, c}) : w.addSphere(d, a));
            }
            for (int i = 0; i < 25; ++i) {
                JointDef d; d.type = type;
                const size_t a = r.next() % 30, b = r.next() % 30;
                if (a == b) continue;
                d.bodyA = ids[a]; d.bodyB = i % 4 || type == JointType::Wheel ? ids[b] : -1;
                const float x = r.range(-0.7f, 0.7f), y = r.range(-0.7f, 0.7f), z = r.range(-0.7f, 0.7f);
                d.anchorA = w.position(d.bodyA) + Vec3{x, y, z};
                d.axis = {x, 1, z}; d.axis2 = {1, 0, 0};
                d.springHertz = r.range(1, 15); d.springDamping = r.range(0, 1);
                w.createJoint(d);
            }
            // a touch, or it would be too easy
            w.setAngularVelocity(ids[3], {0.01f, 0, 0});
            float top = 0;
            for (int s = 0; s < 400; ++s) w.step(kDt);
            for (int id : ids) top = std::max(top, length(w.linearVelocity(id)));
            wild += top > 0.1f;
            most = std::max(most, top);
        }
        CHECK(wild == 0, "springs of type %d: %d of 20 tangles run wild, %g m/s", int(type), wild, most);
    }
    // limits the wrong way round mean the same, a distance cannot be negative
    World w; w.params.gravity = {};
    const int a = box(w, {1, 0, 0}, {0.1f, 0.1f, 0.1f});
    JointDef d; d.type = JointType::Distance; d.bodyA = a; d.anchorA = {1, 0, 0}; d.anchorB = {0, 0, 0}; d.limit = true; d.lower = 0.5f; d.upper = -3;
    const int j = w.createJoint(d);
    run(w, 120);
    CHECK(std::fabs(w.jointPosition(j) - 0.5f) < 0.01f && length(w.linearVelocity(a)) < 0.01f, "distance with limits 0.5 and -3 m: at %g m, %g m/s", w.jointPosition(j), length(w.linearVelocity(a)));
}

// Everything at once: the same bits with 1, 2 and 4 threads, after a snapshot, and with the golden hash.
static void determinism() {
    auto build = [](World& w) {
        w.params.groundPlane = true;
        Rng r(9);
        std::vector<int> ids;
        for (int i = 0; i < 300; ++i) {
            const float x = r.range(-6, 6), y = r.range(0.5f, 9), z = r.range(-6, 6), a = r.range(-3, 3);
            BodyDef d; d.position = {double(x), double(y), double(z)}; d.rotation = axisAngle({x, 1, z}, a);
            ids.push_back(i % 3 ? w.addBox(d, {0.25f, 0.15f, 0.2f}) : w.addCapsule(d, 0.2f, 0.12f));
        }
        for (int i = 0; i + 1 < 300; ++i) {
            JointDef d; d.type = JointType(i % 7); d.bodyA = ids[size_t(i)]; d.bodyB = i % 5 ? ids[size_t(i + 1)] : -1;
            if (d.type == JointType::Wheel && d.bodyB < 0) continue;
            const Vec3 p = w.position(ids[size_t(i)]);
            d.anchorA = p; d.anchorB = d.bodyB >= 0 ? w.position(d.bodyB) : p + Vec3{0, 1, 0};
            d.axis = {0.3f, 1, 0.1f}; d.limit = i % 2; d.lower = -0.4f; d.upper = 0.4f; d.motor = i % 4 == 1; d.motorSpeed = 2; d.motorForce = 20;
            d.springHertz = i % 6 == 2 ? 2.0f : 0.0f; d.coneAngle = i % 3 ? 0.6f : -1; d.twistLimit = i % 4 == 0; d.twistLower = -0.3f; d.twistUpper = 0.3f; d.breakForce = i % 11 ? 1e30f : 3000.0f;
            if (d.type == JointType::Distance) { d.limit = false; d.rope = i % 2; }
            w.createJoint(d);
        }
    };
    uint64_t h[4] = {};
    int k = 0;
    for (int threads : {1, 2, 4}) {
        Jobs jobs(threads);
        World w;
        w.setJobs(&jobs);
        build(w);
        run(w, 100);
        if (threads == 1) { World copy = w; copy.setJobs(nullptr); run(copy, 100); h[3] = copy.stateHash(); }
        run(w, 100);
        h[k++] = w.stateHash();
        w.setJobs(nullptr);
    }
    CHECK(h[0] == h[1] && h[0] == h[2], "joints: 1, 2 and 4 threads give different bits");
    CHECK(h[0] == h[3], "joints: a snapshot goes on differently");
    std::printf("3D joints hash: 0x%016llx\n", (unsigned long long)h[0]);
    CHECK(h[0] == 0xd2fdb347de60c6f4ULL, "joints: hash differs from golden");
}

int main() {
    hinges();
    sliders();
    welds();
    distances();
    balls();
    wheels();
    motors();
    breaking();
    structures();
    pendulums();
    momentum();
    changes();
    tangle();
    springTangle();
    determinism();
    return finish("joints3d");
}
