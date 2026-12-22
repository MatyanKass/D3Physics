// Joints of the 2D world against the formulas for springs, motors, stops and hanging loads.
// JointDef speaks about A seen from B (as in 3D); the older create...Joint(a, b) about b seen from a.
#include <cinttypes>
#include <cmath>
#include <limits>
#include <vector>

#include "check.h"
#include "d3/core/jobs.h"
#include "d3/core/math.h"
#include "d3/physics/d2/world.h"

using namespace d3;
using namespace d3::phys::d2;

static const float kDt = 1 / 60.0f, kG = 9.81f;

static int body(World& w, Vec2 p, BodyType type = BodyType::Dynamic, float angle = 0) {
    BodyDef bd; bd.position = p; bd.type = type; bd.angle = angle; bd.allowSleep = false;
    return w.createBody(bd);
}
static int box(World& w, Vec2 p, float hx = 0.5f, float hy = 0.5f, float density = 1000) {
    const int b = body(w, p);
    ShapeDef sd; sd.density = density;
    w.addBox(b, hx, hy, sd);
    return b;
}
static void run(World& w, float seconds) { for (int i = 0; i < int(seconds / kDt + 0.5f); ++i) w.step(kDt); }
static bool near(float a, float b, float tolerance) { return std::fabs(a - b) <= tolerance; }
// Period of the sign changes of f() over n steps.
template <class F>
static float period(World& w, int n, F&& f) {
    float prev = f(), first = -1, last = -1;
    int count = 0;
    for (int i = 0; i < n; ++i) {
        w.step(kDt);
        const float x = f();
        if (prev > 0 && x <= 0) { const float t = (float(i) + prev / (prev - x)) * kDt; if (first < 0) first = t; last = t; ++count; }
        prev = x;
    }
    return count > 1 ? (last - first) / float(count - 1) : 0;
}

int main() {
    // 1. Who moves which way: A is the part, B the mount.
    {
        World w; w.params.gravity = {};
        const int mount = box(w, {0, 0}, 0.5f, 0.5f, 1e6f), part = box(w, {2, 0});
        JointDef d; d.bodyA = part; d.bodyB = mount; d.anchorA = {2, 0}; d.motor = true; d.motorSpeed = 2; d.motorForce = 1e5f;
        const int j = w.createJoint(d);
        run(w, 0.5f);
        CHECK(near(w.angularVelocity(part) - w.angularVelocity(mount), 2, 0.01f), "motor: part turns at %g rad/s against the mount, set 2", w.angularVelocity(part) - w.angularVelocity(mount));
        CHECK(near(w.jointAngle(j), 1.0f, 0.05f) && w.jointAngle(j) == w.jointPosition(j), "angle after 0.5 s: %g, expected 1", w.jointAngle(j));
        World o; o.params.gravity = {};
        const int a = box(o, {0, 0}, 0.5f, 0.5f, 1e6f), b = box(o, {2, 0});
        const int k = o.createRevoluteJoint(a, b, {2, 0});
        o.setJointMotor(k, true, 2, 1e5f);
        run(o, 0.5f);
        CHECK(near(o.angularVelocity(b), 2, 0.01f) && near(o.jointAngle(k), 1, 0.05f), "older function: b turns at %g, expected 2", o.angularVelocity(b));
        CHECK(near(w.linearMomentum().x, 0, 1) && near(w.linearMomentum().y, 0, 1), "a motor pushed the pair away");
    }
    // 2. Revolute with a spring: free oscillation at the given frequency, damping as given.
    {
        World w; w.params.gravity = {}; w.params.substeps = 8;
        const int b = box(w, {0, 0});
        JointDef d; d.bodyA = b; d.springHertz = 1; d.springDamping = 0;
        const int j = w.createJoint(d);
        w.setAngularVelocity(b, 1);
        const float T = period(w, 600, [&] { return w.jointAngle(j); });
        CHECK(near(T, 1, 0.01f), "spring of 1 Hz swings with a period of %g s", T);
        // x'' + 2 zeta w x' + w^2 x = 0 from rest at 0.5 rad, zeta = 1: x = x0 (1 + w t) e^(-w t)
        World c; c.params.gravity = {}; c.params.substeps = 8;
        const int e = box(c, {0, 0});
        d.bodyA = e; d.springDamping = 1; d.springTarget = 0.5f;
        const int k = c.createJoint(d);
        run(c, 0.25f);
        const float wt = 6.2831853f * 0.25f, want = 0.5f - 0.5f * (1 + wt) * std::exp(-wt);
        CHECK(near(c.jointAngle(k), want, 0.02f), "critically damped: %g rad after 0.25 s, expected %g", c.jointAngle(k), want);
        run(c, 3);
        CHECK(near(c.jointAngle(k), 0.5f, 1e-3f), "spring target 0.5 rad, rests at %g", c.jointAngle(k));
    }
    // 3. Revolute: stops, and the torque of a motor that holds an arm.
    {
        World w;
        const int arm = box(w, {1, 0}, 1, 0.1f);  // 400 kg, centre 1 m from the pivot
        JointDef d; d.bodyA = arm; d.motor = true; d.motorForce = 1e5f;
        const int j = w.createJoint(d);
        run(w, 2);
        const float mg = w.mass(arm) * kG;
        CHECK(near(w.jointTorque(j), mg * 1.0f, 0.01f * mg), "motor holds with %g N*m, the arm needs %g", w.jointTorque(j), mg);
        CHECK(near(w.jointForce(j), mg, 0.01f * mg), "pivot carries %g N, weight %g N", w.jointForce(j), mg);
        CHECK(near(w.jointAngle(j), 0, 0.01f), "held arm sank to %g rad", w.jointAngle(j));
        w.setJointMotor(j, false);
        w.setJointLimits(j, true, -0.7f, 0.2f);
        float lowest = 0;
        for (int i = 0; i < 300; ++i) { w.step(kDt); lowest = std::fmin(lowest, w.jointAngle(j)); }
        CHECK(near(w.jointAngle(j), -0.7f, 0.01f) && lowest > -0.74f, "stop at -0.7 rad: rests at %g, lowest %g", w.jointAngle(j), lowest);
        w.setJointMotor(j, true, 3, 2e4f);
        run(w, 2);
        CHECK(near(w.jointAngle(j), 0.2f, 0.01f), "motor against the upper stop 0.2: %g", w.jointAngle(j));
    }
    // 4. Slider: only along its axis, no turning; motor force, stops, the sag of a spring.
    {
        World w;
        const Vec2 axis = normalize({3, 4});
        const int b = box(w, {0, 0});
        w.applyImpulse(b, {500, -200}, {0.5f, 0.5f});
        JointDef d; d.type = JointType::Slider; d.bodyA = b; d.axis = axis;
        const int j = w.createJoint(d);
        float across = 0, turned = 0;
        for (int i = 0; i < 60; ++i) {
            w.step(kDt);
            across = std::fmax(across, std::fabs(cross(axis, w.position(b))));
            turned = std::fmax(turned, std::fabs(w.angle(b)));
        }
        const float v0 = dot(Vec2{0.5f, -0.2f}, axis), want = v0 - 0.5f * kG * axis.y;
        CHECK(across < 0.002f && turned < 0.002f, "slider: %g m off the line, %g rad", across, turned);
        CHECK(near(w.jointPosition(j), want, 0.07f), "slider: way %g m after 1 s, expected %g", w.jointPosition(j), want);

        World m; m.params.gravity = {};
        const int c = box(m, {5, 5});
        d.bodyA = c; d.anchorA = {5, 5}; d.axis = {1, 0}; d.motor = true; d.motorSpeed = 100; d.motorForce = 2000;
        const int k = m.createJoint(d);
        run(m, 1);
        CHECK(near(m.linearVelocity(c).x, 2, 0.01f), "slider motor: %g m/s after 1 s, F / m = 2", m.linearVelocity(c).x);
        m.setJointLimits(k, true, -1, 3);
        run(m, 3);
        CHECK(near(m.jointPosition(k), 3, 0.005f) && near(m.jointForce(k), 0, 50), "slider stop at 3: %g", m.jointPosition(k));
        m.setJointMotor(k, true, -1, 5000);
        run(m, 0.5f);
        CHECK(near(m.linearVelocity(c).x, -1, 0.01f), "slider motor back: %g m/s", m.linearVelocity(c).x);

        World s;
        const int e = box(s, {0, 0});
        JointDef sp; sp.type = JointType::Slider; sp.bodyA = e; sp.axis = {0, 1}; sp.springHertz = 2; sp.springDamping = 0.5f;
        const int n = s.createJoint(sp);
        run(s, 5);
        const float om = 6.2831853f * 2, sag = kG / (om * om);
        CHECK(near(s.jointPosition(n), -sag, 0.02f * sag), "spring of 2 Hz sags %g m, g / w^2 = %g", -s.jointPosition(n), sag);
        CHECK(near(s.jointForce(n), 9810, 50), "spring carries %g N", s.jointForce(n));
    }
    // 5. Wheel: the car sinks into its springs, the wheels turn freely and are driven.
    {
        World w;
        const int g = body(w, {0, -0.5f}, BodyType::Static);
        ShapeDef sd; sd.friction = 1;
        w.addBox(g, 200, 0.5f, sd);
        const int car = box(w, {0, 1.0f}, 1, 0.25f, 500);  // 500 kg
        int wheel[2], joint[2];
        for (int i = 0; i < 2; ++i) {
            const Vec2 p{i ? 0.8f : -0.8f, 0.4f};
            wheel[i] = body(w, p);
            ShapeDef t; t.friction = 1; t.density = 50;
            w.addCircle(wheel[i], {}, 0.4f, t);
            JointDef d; d.type = JointType::Wheel; d.bodyA = wheel[i]; d.bodyB = car; d.anchorA = p; d.axis = {0, 1}; d.springHertz = 4; d.springDamping = 0.7f;
            joint[i] = w.createJoint(d);
        }
        run(w, 5);
        // each spring is tuned for the mass that this axis feels: 1 / (1/m_wheel + 1/m_car + r^2 / I_car)
        const float mw = w.mass(wheel[0]), k = 1 / (1 / mw + 1 / w.mass(car) + 0.64f / w.inertia(car)) * std::pow(6.2831853f * 4, 2.0f);
        const float sag = 0.5f * w.mass(car) * kG / k;
        CHECK(near(w.jointPosition(joint[0]), sag, 0.03f * sag) && near(w.jointPosition(joint[1]), sag, 0.03f * sag), "wheel springs %g and %g m, expected %g", w.jointPosition(joint[0]), w.jointPosition(joint[1]), sag);
        CHECK(near(w.position(car).x, 0, 0.01f) && near(w.angle(car), 0, 0.01f), "car at %g, %g rad", w.position(car).x, w.angle(car));
        for (int i = 0; i < 2; ++i) w.setJointMotor(joint[i], true, -10, 200);
        run(w, 8);
// rolling without slip: v = w times the height of the axle, which is the radius less the few mm a loaded wheel sinks in
        const float up = w.position(wheel[0]).y;
        CHECK(near(w.angularVelocity(wheel[0]), -10, 0.1f) && near(w.linearVelocity(car).x, 10 * up, 0.01f) && up > 0.39f && up <= 0.4f, "driven wheels %g rad/s, car %g m/s, expected -10 and %g", w.angularVelocity(wheel[0]), w.linearVelocity(car).x, 10 * up);
    }
    // 6. Distance: rod, spring, stops, rope.
    {
        World w; w.params.substeps = 8;
        const int b = box(w, {0, -2}, 0.1f, 0.1f);
        JointDef d; d.type = JointType::Distance; d.bodyA = b; d.anchorA = {0, -2}; d.anchorB = {0, 0}; d.springHertz = 1; d.springDamping = 0;
        const int j = w.createJoint(d);
        const float sag = kG / (6.2831853f * 6.2831853f);
        const float T = period(w, 600, [&] { return w.position(b).y + 2 + sag; });
        CHECK(near(T, 1, 0.01f), "load on a spring of 1 Hz: period %g s", T);
        w.setJointSpring(j, 0);
        World r;
        const int c = box(r, {0, -2}, 0.1f, 0.1f);
        d.bodyA = c; d.springHertz = 0; d.length = 1.5f;
        const int k = r.createJoint(d);
        run(r, 3);
        CHECK(near(r.jointPosition(k), 1.5f, 0.002f) && near(r.jointForce(k), r.mass(c) * kG, 1), "rod of 1.5 m: %g m, %g N", r.jointPosition(k), r.jointForce(k));
        World s;
        const int e = box(s, {0, -1}, 0.1f, 0.1f);
        d.bodyA = e; d.anchorA = {0, -1}; d.length = -1; d.springHertz = 0.2f; d.springDamping = 0.1f; d.limit = true; d.lower = 0.5f; d.upper = 2;
        const int m = s.createJoint(d);
        float longest = 0, shortest = 9;
        for (int i = 0; i < 600; ++i) { s.step(kDt); longest = std::fmax(longest, s.jointPosition(m)); shortest = std::fmin(shortest, s.jointPosition(m)); if (i == 300) s.applyImpulse(e, {0, 600}, s.position(e)); }
        CHECK(longest < 2.02f && longest > 1.99f && shortest > 0.0f, "stops 0.5 .. 2: length went from %g to %g", shortest, longest);
    }
    // 7. Weld: a beam carries a load without bending; with a spring it bends by torque / stiffness.
    {
        World w;
        const int a = box(w, {0.5f, 0}, 0.5f, 0.1f);
        JointDef d; d.type = JointType::Weld; d.bodyA = a;
        const int j = w.createJoint(d);
        run(w, 3);
        const float mg = w.mass(a) * kG;
        CHECK(near(w.angle(a), 0, 0.002f) && near(w.jointTorque(j), 0.5f * mg, 0.01f * mg) && near(w.jointForce(j), mg, 0.01f * mg), "cantilever: %g rad, %g N*m, %g N", w.angle(a), w.jointTorque(j), w.jointForce(j));
        World s;
        const int b = box(s, {0.5f, 0}, 0.5f, 0.1f);
        d.bodyA = b; d.springHertz = 5; d.springDamping = 1;
        const int k = s.createJoint(d);
        run(s, 5);
        const float stiff = s.inertia(b) * std::pow(6.2831853f * 5, 2.0f);
        float bend = 0;
        for (int i = 0; i < 20; ++i) bend = 0.5f * mg * std::cos(bend) / stiff;
        CHECK(near(s.jointAngle(k), -bend, 0.02f * bend), "bending weld: %g rad, expected %g", s.jointAngle(k), -bend);
    }
    // 8. Motor joint: a hand of limited force. It holds what it can lift, brings it to the target, and
    //    what is too heavy falls with a = g - F / m.
    {
        World w;
        const int b = box(w, {0, 0});
        JointDef d; d.type = JointType::Motor; d.bodyA = b; d.springHertz = 4; d.maxForce = 20000; d.maxTorque = 5000;
        const int j = w.createJoint(d);
        w.setMotorTarget(j, {1, 2}, 0.5f);
        run(w, 3);
        // the weight stretches the soft hand by g / w^2
        const float sag = kG / std::pow(6.2831853f * 4, 2.0f);
        CHECK(near(w.position(b).x, 1, 0.005f) && near(w.position(b).y, 2 - sag, 0.002f) && near(w.angle(b), 0.5f, 0.005f), "hand: (%g, %g) %g rad, expected (1, %g) 0.5", w.position(b).x, w.position(b).y, w.angle(b), 2 - sag);
        World h;
        const int c = box(h, {0, 0});
        d.bodyA = c; d.maxForce = 5000;
        h.createJoint(d);
        run(h, 0.5f);  // until the soft hand pulls with all it has
        const float v = h.linearVelocity(c).y;
        run(h, 1);
        const float a = v - h.linearVelocity(c).y, want = kG - 5;
        CHECK(near(a, want, 0.01f), "too heavy: falls with %g m/s^2, expected %g", a, want);
        // a target on another body moves with it
        World m; m.params.gravity = {};
        const int base = body(m, {0, 0}, BodyType::Kinematic), p = box(m, {0, 2});
        d.bodyA = p; d.bodyB = base; d.anchorA = {0, 2}; d.maxForce = 1e5f; d.maxTorque = 1e5f; d.springHertz = 0;
        m.createJoint(d);
        m.setLinearVelocity(base, {1, 0});
        run(m, 2);
        CHECK(near(m.position(p).x, 2, 0.05f) && near(m.position(p).y, 2, 0.01f), "the target rides on B: (%g, %g)", m.position(p).x, m.position(p).y);
    }
    // 9. A joint tears at its limit and says so; the bodies may meet again.
    {
        for (int pass = 0; pass < 2; ++pass) {
            World w;
            const int b = box(w, {0, -1});
            JointDef d; d.type = JointType::Distance; d.bodyA = b; d.anchorA = {0, -1}; d.anchorB = {0, 0};
            d.breakForce = pass ? 9000.0f : 11000.0f;
            const int j = w.createJoint(d);
            int broke = 0;
            for (int i = 0; i < 120; ++i) { w.step(kDt); for (const JointBreakEvent& e : w.jointBreaks()) { ++broke; CHECK(e.joint == j && e.force > 9000, "break event %d %g", e.joint, e.force); } }
            CHECK(broke == pass && w.jointAlive(j) == !pass && (pass ? w.position(b).y < -5 : w.position(b).y > -1.1f), "breaking at %g N under 9810 N: broke %d", d.breakForce, broke);
        }
        World w;
        const int g = body(w, {0, -0.5f}, BodyType::Static);
        w.addBox(g, 20, 0.5f);
        const int a = box(w, {0, 0.5f}), b = box(w, {0, 1.2f});  // they overlap
        JointDef d; d.bodyA = b; d.bodyB = a; d.anchorA = {0, 1.0f}; d.limit = true;
        const int j = w.createJoint(d);
        run(w, 1);
        CHECK(near(w.position(b).y - w.position(a).y, 0.7f, 0.01f), "joined bodies pushed each other apart: %g", w.position(b).y - w.position(a).y);
        CHECK(w.whyNotColliding(a, b).find("joint") != std::string::npos, "%s", w.whyNotColliding(a, b).c_str());
        w.destroyJoint(j);
        run(w, 3);
        CHECK(near(w.position(b).y - w.position(a).y, 1, 0.02f), "after the joint they must collide: %g", w.position(b).y - w.position(a).y);
    }
    // 10. A free double pendulum keeps its energy for 20 s; a long chain keeps its length.
    {
        World w; w.params.substeps = 8;
        const int a = box(w, {0.5f, 0}, 0.5f, 0.05f), b = box(w, {1.5f, 0}, 0.5f, 0.05f);
        JointDef d; d.bodyA = a; w.createJoint(d);
        d.bodyA = b; d.bodyB = a; d.anchorA = {1, 0}; w.createJoint(d);
        const float full = w.mass(a) * kG * 2;  // what it could lose by falling: the scale
        float low = 0, high = 0;
        for (int i = 0; i < 1200; ++i) { w.step(kDt); const float e = (w.kineticEnergy() + w.potentialEnergy()) / full; low = std::fmin(low, e); high = std::fmax(high, e); }
        std::printf("double pendulum: energy %+.4f .. %+.4f of the fall height\n", double(low), double(high));
        CHECK(high < 0.02f && low > -0.12f, "double pendulum: energy from %g to %g", low, high);

        World c;
        std::vector<int> joints;
        int prev = -1;
        const int n = 60;
        for (int i = 0; i < n; ++i) {
            const int l = box(c, {0.25f + 0.5f * float(i), 0}, 0.25f, 0.05f);
            d.bodyA = l; d.bodyB = prev; d.anchorA = {0.5f * float(i), 0};
            joints.push_back(c.createJoint(d));
            prev = l;
        }
        run(c, 20);
        const float reach = length(c.worldPoint(prev, {0.25f, 0})), total = 0.5f * float(n), weight = float(n) * 50 * kG;
        CHECK(reach < total * 1.01f, "chain of %d links: %g m, should be at most %g", n, reach, total);
        (void)weight;
    }
    // 11. Dead numbers and wrong input.
    {
        World w;
        const float nan = std::numeric_limits<float>::quiet_NaN();
        const int a = box(w, {0, 0}), b = box(w, {2, 0});
        JointDef d;
        CHECK(w.createJoint(d) < 0, "a joint without a body");
        d.bodyA = a; d.bodyB = a;
        CHECK(w.createJoint(d) < 0, "a body joined to itself");
        d.bodyB = 77;
        CHECK(w.createJoint(d) < 0 && w.createRevoluteJoint(-1, a, {}) < 0 && w.createWeldJoint(a, 77, {}) < 0, "a joint to nobody");
        d.bodyB = b; d.anchorA = {nan, 0};
        CHECK(w.createJoint(d) < 0, "an anchor that is not a number");
        d.anchorA = {1, 0};
        const int j = w.createJoint(d);
        w.setJointMotor(j, true, nan, 1); w.setJointLimits(j, true, nan, 0); w.setJointSpring(j, nan); w.setMotorTarget(j, {}, 0);
        run(w, 0.5f);
        CHECK(w.jointCount() == 1 && std::isfinite(w.position(a).x), "count %d", w.jointCount());
        w.destroyBody(b);
        CHECK(!w.jointAlive(j) && w.jointCount() == 0 && w.jointForce(j) == 0 && w.jointPosition(j) == 0 && w.jointAngle(99) == 0, "a joint outlived its body");
        w.destroyJoint(j); w.destroyJoint(-5); w.setJointMotor(j, true, 1, 1);
        // two bodies that cannot turn, a slider between them: the angle row has no mass
        BodyDef bd; bd.fixedRotation = true; bd.position = {5, 0};
        const int e = w.createBody(bd); w.addBox(e, 0.5f, 0.5f);
        JointDef s; s.type = JointType::Slider; s.bodyA = e; s.anchorA = {5, 0}; s.axis = {0, 0};
        const int k = w.createJoint(s);
        run(w, 0.5f);
        CHECK(near(w.position(e).x, 5, 1e-3f) && near(w.jointPosition(k), -0.5f * kG * 0.25f, 0.06f), "slider of a body that cannot turn: (%g, %g)", w.position(e).x, w.position(e).y);
    }
    // 12. Many joints of all kinds: the same bits on any number of threads and on every platform.
    {
        auto play = [](int threads) {
            Jobs jobs(threads);
            World w;
            w.setJobs(&jobs);
            const int g = body(w, {0, -0.5f}, BodyType::Static);
            w.addBox(g, 60, 0.5f);
            for (int k = 0; k < 12; ++k) {  // bridges with little cars, hands and springs
                const float y = 3 + 2.5f * float(k);
                int prev = -1;
                for (int i = 0; i < 30; ++i) {
                    const int l = box(w, {float(i) - 15, y}, 0.5f, 0.1f);
                    JointDef d; d.bodyA = l; d.bodyB = prev; d.anchorA = {float(i) - 15.5f, y}; d.collideConnected = (i & 1) != 0;
                    if (i % 5 == 4) { d.springHertz = 3; d.limit = true; d.lower = -0.3f; d.upper = 0.3f; }
                    if (i % 11 == 10) d.type = JointType::Weld;
                    w.createJoint(d);
                    prev = l;
                }
                JointDef e; e.bodyA = prev; e.anchorA = {14.5f, y};
                w.createJoint(e);
                const int car = box(w, {-5, y + 1}, 0.8f, 0.2f, 200);
                for (int i = 0; i < 2; ++i) {
                    const Vec2 p{i ? -4.4f : -5.6f, y + 0.7f};
                    const int t = body(w, p);
                    w.addCircle(t, {}, 0.3f);
                    JointDef d; d.type = JointType::Wheel; d.bodyA = t; d.bodyB = car; d.anchorA = p; d.springHertz = 4; d.motor = true; d.motorSpeed = -6; d.motorForce = 100;
                    w.createJoint(d);
                }
                JointDef s; s.type = JointType::Slider; s.bodyA = box(w, {20 + float(k), 1}, 0.3f, 0.3f); s.anchorA = {20 + float(k), 1}; s.motor = true; s.motorSpeed = 1; s.motorForce = 5000; s.limit = true; s.upper = 3;
                w.createJoint(s);
            }
            for (int i = 0; i < 300; ++i) w.step(kDt);
            CHECK(w.stats().joints > 400 && std::isfinite(w.kineticEnergy()), "joints %d", w.stats().joints);
            return w.stateHash();
        };
        const uint64_t one = play(1);
        for (int t : {2, 4}) CHECK(play(t) == one, "%d threads give another result than one", t);
        std::printf("2D joints: 0x%016" PRIx64 "\n", one);
        const uint64_t golden = 0xbb3c8c4bf3e880baULL;
        CHECK(one == golden, "hash 0x%016" PRIx64 " differs from golden 0x%016" PRIx64, one, golden);
    }
    return finish("joints2d");
}
