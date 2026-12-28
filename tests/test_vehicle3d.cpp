// Vehicles against formulas: weight on the wheels, suspension frequency, braking distance, cornering,
// top speed, slopes, load transfer; drifting, landing, trailers and platforms; energy; determinism.
#include <atomic>
#include <cinttypes>
#include <cmath>
#include <cstdlib>
#include <functional>
#include <limits>
#include <memory>
#include <new>
#include <vector>

#include "check.h"
#include "d3/core/jobs.h"
#include "d3/physics/d3/vehicle.h"

// counts what a step asks from the heap
static std::atomic<size_t> gNews{0};
void* operator new(size_t n) { ++gNews; if (void* p = std::malloc(n ? n : 1)) return p; std::abort(); }
void* operator new(size_t n, const std::nothrow_t&) noexcept { ++gNews; return std::malloc(n ? n : 1); }
void operator delete(void* p) noexcept { std::free(p); }
void operator delete(void* p, size_t) noexcept { std::free(p); }

using namespace d3;
using namespace d3::phys::dim3;

namespace {
constexpr float kDt = 1.0f / 60.0f, kG = 9.81f;

void go(World& w, Vehicle& c, int steps, const std::function<void(int)>& each = {}) {
    for (int i = 0; i < steps; ++i) { if (each) each(i); c.update(w, kDt); w.step(kDt); }
}
Vec3 upOf(const World& w, const Vehicle& c) { return rotate(w.rotation(c.body()), {0, 1, 0}); }
Vec3 noseOf(const World& w, const Vehicle& c) { return rotate(w.rotation(c.body()), {0, 0, 1}); }

// A car whose behaviour has a closed formula: no aids, no air, grip that does not depend on the load.
VehicleDef plain(float mu = 1.0f) {
    VehicleDef d = vehiclePreset(VehiclePreset::Realistic);
    d.aero.drag = d.aero.liftFront = d.aero.liftRear = 0;
    AssistDef& a = d.assist;
    a.abs = a.traction = a.stability = a.steerLimit = a.counterSteer = a.drift = a.airControl = a.airLevel = a.airGravity = a.selfRight = 0;
    a.rollInfluence = 1; a.autoHold = false; a.steerSpeed = 3;
    for (WheelDef& w : d.wheels) { w.tyre.grip = mu; w.tyre.loadSensitivity = 0; w.tyre.rolling = 0; w.tyre.relaxation = 0.2f; w.bump = 0.2f; }
    return d;
}
World flat() { World w; w.params.groundPlane = true; return w; }

// a floor of triangles; `height` per vertex
int floorMesh(World& w, int nx, int nz, float cell, const std::function<float(float, float)>& height, float x0, float z0) {
    std::vector<Vec3> v;
    std::vector<uint32_t> t;
    for (int z = 0; z <= nz; ++z) for (int x = 0; x <= nx; ++x) { const float px = x0 + float(x) * cell, pz = z0 + float(z) * cell; v.push_back({px, height(px, pz), pz}); }
    for (int z = 0; z < nz; ++z) for (int x = 0; x < nx; ++x) {
        const uint32_t a = uint32_t(z * (nx + 1) + x), b = a + 1, c = a + uint32_t(nx) + 1, d = c + 1;
        if ((x + z) & 1) t.insert(t.end(), {a, c, b, b, c, d}); else t.insert(t.end(), {a, c, d, a, d, b});
    }
    BodyDef bd; bd.type = BodyType::Static;
    return w.addMesh(bd, buildMesh(v.data(), int(v.size()), t.data(), int(t.size() / 3)));
}
}  // namespace

int main() {
    // 1. Weight on the wheels at rest = the lever rule; the body stands where it was designed to.
    {
        World w = flat();
        VehicleDef d = plain();
        d.chassis.centerOfMass = {0.1f, 0.5f, 0.25f};
        w.params.enableSleep = false;  // falling asleep keeps the last 0.3 mm of the swing
        Vehicle c(w, d, {0, 0.05f, 0});
        c.input.brake = 0;
        go(w, c, 300);
        const float W = d.chassis.mass * kG, zf = 1.35f, zr = -1.35f, x = 0.77f;
        // four legs of one table: statics gives the sums per axle and per side, not the single loads
        const float front = c.wheel(0).load + c.wheel(1).load, left = c.wheel(0).load + c.wheel(2).load, all = front + c.wheel(2).load + c.wheel(3).load;
        CHECK(std::fabs(all / W - 1) < 1e-3f, "the wheels carry %g N, the car weighs %g N", all, W);
        CHECK(std::fabs(front / (W * (0.25f - zr) / (zf - zr)) - 1) < 2e-3f, "front axle: %g N, lever rule %g N", front, W * (0.25f - zr) / (zf - zr));
        CHECK(std::fabs(left / (W * (x + 0.1f) / (2 * x)) - 1) < 2e-3f, "left side: %g N, lever rule %g N", left, W * (x + 0.1f) / (2 * x));
        CHECK(std::fabs(w.position(c.body()).y) < 1e-3f, "stands %g m from where it should", w.position(c.body()).y);
        CHECK(std::fabs(w.mass(c.body()) - d.chassis.mass) < 0.1f, "mass %g", w.mass(c.body()));
        const DVec3 com = w.centerOfMass(c.body());
        CHECK(std::fabs(com.y - 0.5) < 2e-3 && std::fabs(com.x - 0.1) < 2e-3 && std::fabs(com.z - 0.25) < 2e-3, "centre of mass %g %g %g", com.x, com.y, com.z);
    }
    // 2. Suspension frequency: heave of the undamped body.
    for (float hz : {1.2f, 2.0f, 3.0f}) {
        World w = flat();
        VehicleDef d = plain();
        for (WheelDef& q : d.wheels) { q.hertz = hz; q.damping = q.rebound = 0; q.droop = 0.3f; }
        Vehicle c(w, d, {0, 0, 0}, {}, {0, -0.15f, 0});
        float t0 = -1, t1 = 0, y = 0, best = 0;
        int n = 0;
        go(w, c, 600, [&](int i) {
            const float now = w.position(c.body()).y;
            if (y < 0 && now >= 0) { const float t = (float(i) - now / (now - y)) * kDt; if (t0 < 0) t0 = t; else { t1 = t; ++n; } }
            y = now;
            if (i > 480) best = maxf(best, std::fabs(now));
        });
        const float f = float(n) / (t1 - t0);
        CHECK(std::fabs(f / hz - 1) < 0.02f, "suspension swings with %g Hz, asked %g", f, hz);
        const float a0 = 0.15f / (6.2831853f * hz);
        // the step itself damps a little: 0.02 of critical at 3 Hz, less below
        const float zeta = std::log(a0 / best) / (6.2831853f * hz * 8.5f);
        CHECK(best < a0 * 1.02f && zeta < 0.008f * hz, "undamped amplitude %g m after 8 s, started with %g: damping ratio %g", best, a0, zeta);
    }
    // 3. Braking distance v^2 / (2 mu g). With ABS the tyre stays at its peak, locked wheels slide.
    for (float mu : {0.4f, 1.0f}) for (float v : {15.0f, 40.0f, 83.3f}) for (int abs = 0; abs < 2; ++abs) {
        World w = flat();
        VehicleDef d = plain(mu);
        d.assist.abs = float(abs);
        d.brakeTorque = 6000;
        for (WheelDef& q : d.wheels) q.brake = 1;
        d.gearbox.automatic = false;
        Vehicle c(w, d, {0, 0, 0}, {}, {0, 0, v});
        c.input.gear = 0;
        go(w, c, 60);
        const float v0 = w.linearVelocity(c.body()).z, z0 = w.position(c.body()).z;
        CHECK(std::fabs(v0 / v - 1) < 0.002f, "coasting without resistance: %g -> %g m/s", v, v0);
        c.input.brake = 1;
        int n = 0;
        while (n < 6000 && w.linearVelocity(c.body()).z > 0.01f) { go(w, c, 1); ++n; }
        // sliding: the slip of a locked wheel is V / (V + 1), take it at 2/3 of the speed
        const TyreDef& t = d.wheels[0].tyre;
        const float x = (0.95f / t.peakSlip - 1) / t.falloff, real = abs ? mu : mu * (t.slide + (1 - t.slide) / (1 + x * x));
        const float want = v0 * v0 / (2 * real * kG), got = w.position(c.body()).z - z0;
        CHECK(got > want * 0.985f && got < want * 1.06f + 0.5f, "mu %g, %g m/s, abs %d: stops in %g m, formula %g m", mu, v0, abs, got, want);
        go(w, c, 60);
        CHECK(length(w.linearVelocity(c.body())) < 1e-3f, "still creeping at %g m/s", length(w.linearVelocity(c.body())));
        CHECK(std::fabs(noseOf(w, c).x) < 0.01f, "braking straight turned the car: %g", noseOf(w, c).x);
    }
    // 4. Steady circle: v^2 / r = side acceleration, never above mu g, and close to it at the limit.
    for (float mu : {0.6f, 1.0f}) {
        World w = flat();
        VehicleDef d = plain(mu);
        d.assist.steerLimit = 1;
        for (int i = 0; i < 2; ++i) d.wheels[size_t(i)].tyre.peakAngle = 0.16f;  // understeers a little: stays on the circle
        for (WheelDef& q : d.wheels) q.drive = 0.25f;  // gas at the limit would push the tail of a rear driven car out
        d.centerDiff.type = d.axleDiff.type = DiffType::Open;
        Vehicle c(w, d, {0, 0, 0}, {}, {0, 0, 18});
        c.input.steer = -1;
        double sum = 0, a2 = 0, most = 0, speed = 0;
        std::vector<Vec3> path;
        go(w, c, 900, [&](int i) {
            c.input.throttle = clampf((18 - c.state().speed) * 0.5f, 0, 1);
            if (i < 400) return;
            const Vec3 v = w.linearVelocity(c.body());
            path.push_back(w.position(c.body()));
            const double a = double(length(v)) * double(w.angularVelocity(c.body()).y);
            a2 += a; speed += double(length(v)); most = std::fmax(most, a); sum += 1;
        });
        // the circle through three far points
        const Vec3 A = path[0], B = path[path.size() / 3], C = path[2 * path.size() / 3];
        const float ab = length(A - B), bc = length(B - C), ca = length(C - A), area = 0.5f * length(cross(B - A, C - A)), r = ab * bc * ca / (4 * area);
        const double v = speed / sum, a = v * v / double(r);
        CHECK(a < double(mu * kG) * 1.01 && a > double(mu * kG) * 0.85, "circle: v^2/r = %g m/s^2, mu g = %g (v %g, r %g)", a, double(mu * kG), v, double(r));
        CHECK(std::fabs(a2 / sum / a - 1) < 0.05, "turning speed says %g, the path says %g m/s^2", a2 / sum, a);
        CHECK(upOf(w, c).y > 0.98f, "the car leans too much: %g", upOf(w, c).y);
    }
    // 5. Top speed: power at the wheels = drag * v^3 (+ rolling).
    {
        World w = flat();
        VehicleDef d = plain(1.2f);
        const float P = 200000;
        d.engine.points = 8;
        for (int i = 0; i < 8; ++i) { d.engine.rpm[i] = 4000 + 570.0f * float(i); d.engine.torque[i] = P / (d.engine.rpm[i] * 0.10471976f); }
        d.engine.maxRpm = 8000;
        d.gearbox.efficiency = 0.9f;
        d.aero.drag = 0.7f;
        for (WheelDef& q : d.wheels) q.tyre.rolling = 0.012f;
        // the last gear turns the engine at 6000 rpm near the top speed
        const float want = [&] { float v = 60; for (int i = 0; i < 60; ++i) v = std::cbrt((P * 0.9f - 0.012f * d.chassis.mass * kG * v) / (0.5f * 1.2f * 0.7f)); return v; }();
        d.gearbox.final = 6000 * 0.10471976f * 0.32f / want / d.gearbox.ratio[5];
        Vehicle c(w, d, {0, 0, 0}, {}, {0, 0, 60});
        c.input.throttle = 1;
        go(w, c, 60 * 90);
        CHECK(std::fabs(c.state().speed / want - 1) < 0.02f, "top speed %g m/s, power against drag says %g (gear %d, %g rpm)", c.state().speed, want, c.state().gear, c.state().rpm);
    }
    // 6. On a slope: stands perfectly still and falls asleep; too steep: slides; free: rolls with g sin(a).
    {
        auto onSlope = [](World& w, const VehicleDef& d, float angle, float turn) {
            BodyDef bd;
            w.addPlane(bd, rotate(axisAngle({1, 0, 0}, angle), {0, 1, 0}));  // falls towards +z
            return Vehicle(w, d, {0, 0, 0}, axisAngle({1, 0, 0}, angle) * axisAngle({0, 1, 0}, turn));
        };
        for (float turn : {0.0f, 1.0f, 1.5707963f}) for (int p = 0; p < 7; ++p) {
            World w;
            Vehicle c = onSlope(w, vehiclePreset(VehiclePreset(p)), 0.35f, turn);
            go(w, c, 120);
            const Vec3 a = w.position(c.body());
            go(w, c, 480);
            const Vec3 b = w.position(c.body());
            CHECK(length(b - a) < 1e-3f && !w.isAwake(c.body()), "preset %d parked on 20 degrees (turned %g): moved %g m, awake %d, speed %g", p, turn, length(b - a), w.isAwake(c.body()), length(w.linearVelocity(c.body())));
        }
        {
            World w;
            VehicleDef d = plain(0.7f);
            d.assist.autoHold = true;
            Vehicle c = onSlope(w, d, 0.75f, 0);
            go(w, c, 60);
            const float v = length(w.linearVelocity(c.body())), least = kG * (det::sin(0.75f) - 0.7f * det::cos(0.75f)) * 1.0f;
            CHECK(v > least * 0.9f, "43 degrees with mu 0.7 must slide: %g m/s after 1 s, at least %g", v, least);
        }
        {
            World w;
            VehicleDef d = plain(1);
            d.gearbox.automatic = false;
            Vehicle c = onSlope(w, d, 0.1f, 0);
            c.input.gear = 0;
            go(w, c, 60);
            const float v0 = length(w.linearVelocity(c.body()));
            go(w, c, 120);
            float spin = 0;
            for (const WheelDef& q : d.wheels) spin += 0.7f * q.mass;
            const float a = (length(w.linearVelocity(c.body())) - v0) / 2, want = kG * det::sin(0.1f) / (1 + spin / d.chassis.mass);
            CHECK(std::fabs(a / want - 1) < 0.01f, "rolls down with %g m/s^2, formula %g", a, want);
        }
    }
    // 7. Load transfer: a h / L of the weight goes to the front, and to the outer side in a turn.
    {
        World w = flat();
        VehicleDef d = plain(1);
        d.gearbox.automatic = false;
        d.brakeTorque = 700;
        for (WheelDef& q : d.wheels) { q.brake = 1; q.hertz = 3; }
        Vehicle c(w, d, {0, 0, 0}, {}, {0, 0, 40});
        c.input.gear = 0;
        go(w, c, 30);
        c.input.brake = 1;
        go(w, c, 90);
        const float v1 = w.linearVelocity(c.body()).z;
        go(w, c, 1);
        const float a = (v1 - w.linearVelocity(c.body()).z) / kDt, h = float(w.centerOfMass(c.body()).y);
        const float front = c.wheel(0).load + c.wheel(1).load, front0 = c.staticLoad(0) + c.staticLoad(1);
        const float want = d.chassis.mass * a * h / 2.7f;
        CHECK(a > 3 && std::fabs((front - front0) / want - 1) < 0.03f, "braking with %g m/s^2 loads the front by %g N, m a h / L = %g N", a, front - front0, want);

        World w2 = flat();
        VehicleDef d2 = plain(1);
        Vehicle c2(w2, d2, {0, 0, 0}, {}, {0, 0, 15});
        c2.input.steer = -0.12f;
        go(w2, c2, 240, [&](int) { c2.input.throttle = clampf((15 - c2.state().speed) * 0.5f, 0, 1); });
        const float ay = length(w2.linearVelocity(c2.body())) * w2.angularVelocity(c2.body()).y;
        const float outer = c2.wheel(1).load + c2.wheel(3).load, inner = c2.wheel(0).load + c2.wheel(2).load, h2 = float(w2.centerOfMass(c2.body()).y);
        const float shift = 0.5f * (outer - inner), want2 = d2.chassis.mass * ay * h2 / 1.54f;
        CHECK(ay > 2 && std::fabs(shift / want2 - 1) < 0.08f, "turning with %g m/s^2 moves %g N outwards, m a h / track = %g N", ay, shift, want2);
    }
    // 8. The drift preset holds a drift with a simple driver: gas by speed, stick by the angle asked for.
    for (float side : {1.0f, -1.0f}) {
        World w = flat();
        Vehicle c(w, vehiclePreset(VehiclePreset::Drift), {0, 0, 0}, {}, {0, 0, 18});
        float low = 9, high = 0, slow = 99, sum = 0;
        int n = 0;
        go(w, c, 60 * 14, [&](int i) {
            c.input.handbrake = i < 25 ? 1.0f : 0.0f;
            c.input.steer = side * 0.8f;
            c.input.throttle = i < 25 ? 0.0f : clampf(0.75f + (15 - length(w.linearVelocity(c.body()))) * 0.15f, 0.2f, 1.0f);
            if (i < 240) return;
            const float a = c.state().driftAngle * side;
            low = minf(low, a); high = maxf(high, a); slow = minf(slow, length(w.linearVelocity(c.body())));
            sum += a; ++n;
        });
        CHECK(low > 0.25f && high < 1.0f, "drift (%g): the angle stayed within %g .. %g rad for 10 s", side, low, high);
        CHECK(slow > 8, "drift (%g): speed fell to %g m/s", side, slow);
        CHECK(sum / float(n) > 0.35f, "drift (%g): mean angle %g rad", side, sum / float(n));
        // and it comes back: stick in the middle
        c.input = {}; c.input.throttle = 0.3f;
        go(w, c, 180);
        CHECK(std::fabs(c.state().driftAngle) < 0.05f && std::fabs(w.angularVelocity(c.body()).y) < 0.1f, "after the drift: angle %g, turning %g", c.state().driftAngle, w.angularVelocity(c.body()).y);
    }
    std::printf("vehicle3d: part 1 done\n");
    // 9. No energy from nowhere: thrown, spinning, bouncing, sliding, no gas, no arcade forces.
    {
        Rng r(77);
        for (int k = 0; k < 40; ++k) {
            World w = flat();
            VehicleDef d = plain(r.range(0.3f, 2.0f));
            for (WheelDef& q : d.wheels) q.hertz = r.range(1, 3);
            const float vx = r.range(-25, 25), vy = r.range(-6, 0), vz = r.range(-40, 40), wy = r.range(-4, 4), h = r.range(0, 2);
            d.gearbox.automatic = false;  // and the box in neutral
            Vehicle c(w, d, {0, double(h), 0}, {}, {vx, vy, vz});
            c.input.gear = 0;
            w.setAngularVelocity(c.body(), {0, wy, 0});
            c.input.brake = r.range(0, 1);
            c.input.steer = r.range(-1, 1);
            float spin = 0;
            for (int i = 0; i < 4; ++i) spin += 0.5f * 0.7f * d.wheels[size_t(i)].mass * vz * vz;
            const float e0 = w.kineticEnergy() + w.potentialEnergy() + spin;
            // a compressed spring gives back what the weight put in: count from the relaxed car
            float spring = 0;
            for (int i = 0; i < 4; ++i) { const float s = kG / ((6.2831853f * d.wheels[size_t(i)].hertz) * (6.2831853f * d.wheels[size_t(i)].hertz)); spring += 0.5f * c.staticLoad(i) * s; }
            float worst = 0, last = e0;
            go(w, c, 300, [&](int i) {
                const float e = w.kineticEnergy() + w.potentialEnergy();
                worst = maxf(worst, e - e0);
                if (i % 60 == 59) { CHECK(e < last + 1.2f * spring + 0.01f * e0, "throw %d: energy grew from %g to %g J", k, last, e); last = e; }
            });
            CHECK(worst < 1.2f * spring + 0.01f * e0, "throw %d: %g J more than at the start (%g J, springs %g J)", k, worst, e0, spring);
        }
    }
    // 10. The ground carries the car: a bridge on supports feels its weight; a ferry takes it along.
    {
        World w = flat();
        BodyDef bd; bd.position = {0, 0.5, 0}; bd.density = 400;
        const int bridge = w.addBox(bd, {3, 0.2f, 5});
        bd.type = BodyType::Static; bd.position = {0, 0.15, 4.5};
        w.addBox(bd, {3, 0.15f, 0.3f});
        bd.position.z = -4.5;
        w.addBox(bd, {3, 0.15f, 0.3f});
        for (int i = 0; i < 60; ++i) w.step(kDt);
        const float top = w.position(bridge).y + 0.2f;
        Vehicle c(w, vehiclePreset(VehiclePreset::Realistic), {0, double(top), 0});
        go(w, c, 60);
        w.wake(bridge); w.wake(c.body());
        float up = 0;
        go(w, c, 20, [&](int i) { if (i >= 10) up += w.forces(bridge).contact.y / 10; });
        const float want = (w.mass(bridge) + w.mass(c.body())) * kG;
        CHECK(std::fabs(up / want - 1) < 0.02f, "the supports carry %g N, bridge and car weigh %g N", up, want);
        go(w, c, 300);
        CHECK(!w.isAwake(c.body()) && !w.isAwake(bridge), "car %d and bridge %d still awake", w.isAwake(c.body()), w.isAwake(bridge));
        const float y = w.position(c.body()).y;
        w.destroyBody(bridge);
        go(w, c, 120);
        CHECK(w.position(c.body()).y < y - 0.3f, "the bridge is gone, the car floats at %g", w.position(c.body()).y);

        World f;
        BodyDef k; k.type = BodyType::Kinematic; k.linearVelocity = {0, 0, 0};
        const int ferry = f.addBox(k, {5, 0.5f, 8});
        Vehicle p(f, vehiclePreset(VehiclePreset::Arcade), {0, 0.5, 0}, axisAngle({0, 1, 0}, 1));
        go(f, p, 90);
        for (int i = 0; i < 600; ++i) {
            const float v = minf(float(i) * kDt * 2, 10);
            f.setLinearVelocity(ferry, {v, 0, 0});
            f.setAngularVelocity(ferry, {0, 0.1f, 0});
            p.update(f, kDt); f.step(kDt);
        }
        const Vec3 rel = invRotate(f.rotation(ferry), f.positionFrom(p.body(), f.worldPosition(ferry)));
        CHECK(std::fabs(rel.x) < 0.06f && std::fabs(rel.z) < 0.06f, "the car moved on the ferry to %g %g", rel.x, rel.z);
        // light loose things under the wheels do not make the car or themselves explode
        World q = flat();
        Rng r(5);
        for (int i = 0; i < 30; ++i) {
            BodyDef b; const float x = r.range(-1.5f, 1.5f), z = r.range(4, 40), a = r.range(0, 3);
            b.position = {x, 0.05, z}; b.rotation = axisAngle({0, 1, 0}, a); b.density = 500;
            q.addBox(b, {0.5f, 0.02f, 0.1f});
        }
        Vehicle s(q, vehiclePreset(VehiclePreset::Arcade), {0, 0, 0});
        s.input.throttle = 0.6f;
        float fastest = 0, high = 0;
        go(q, s, 300, [&](int) { for (int b : q.bodies()) if (b != s.body()) fastest = maxf(fastest, length(q.linearVelocity(b))); high = maxf(high, q.position(s.body()).y); });
        CHECK(fastest < 60 && high < 0.25f && upOf(q, s).y > 0.99f, "planks fly at %g m/s, the car jumps to %g m", fastest, high);
    }
    // 11. 300 km/h over the seams of a flat mesh and of a height field: as on a plane.
    for (int kind = 0; kind < 2; ++kind) {
        World w;
        if (kind == 0) floorMesh(w, 8, 400, 2.3f, [](float, float) { return 0.0f; }, -9.2f, -10);
        else { BodyDef bd; bd.type = BodyType::Static; bd.position = {0, 0, 450}; w.addHeightField(bd, makeHeightField(12, 500, 1.9f, std::vector<float>(12 * 500, 0.0f))); }
        VehicleDef d = vehiclePreset(VehiclePreset::Arcade);
        Vehicle c(w, d, {0.37, 0, 0}, {}, {0, 0, 83.3f});
        c.input.throttle = 1;
        World w0 = flat();
        Vehicle c0(w0, d, {0.37, 0, 0}, {}, {0, 0, 83.3f});
        c0.input.throttle = 1;
        float worst = 0, y = 0;
        go(w, c, 360, [&](int) {
            for (int k = 0; k < 4; ++k) worst = maxf(worst, std::fabs(c.wheel(k).load - c0.wheel(k).load) / c.staticLoad(k));
            y = maxf(y, std::fabs(w.position(c.body()).y - w0.position(c0.body()).y));
            c0.update(w0, kDt); w0.step(kDt);
        });
        CHECK(worst < 0.03f && y < 1e-3f, "surface %d: loads differ from those on a plane by %g of the weight, height by %g m", kind, worst, y);
        CHECK(std::fabs(w.position(c.body()).x - 0.37f) < 0.05f && w.position(c.body()).z > 400, "surface %d: ended at x %g z %g", kind, w.position(c.body()).x, w.position(c.body()).z);
    }
    // 12. Rough hills at high speed, all presets: nothing explodes, nobody falls through.
    for (int p = 0; p < 7; ++p) {
        World w;
        auto hill = [](float x, float z) { return 1.5f * det::sin(0.05f * z) + 0.5f * det::sin(0.21f * x + 0.13f * z) + 0.05f * det::sin(1.9f * z + 0.7f * x); };
        std::vector<float> hs;
        const int nx = 200, nz = 500;
        const float cell = 1.5f;
        for (int z = 0; z < nz; ++z) for (int x = 0; x < nx; ++x) hs.push_back(hill((float(x) - 0.5f * (nx - 1)) * cell, (float(z) - 0.5f * (nz - 1)) * cell));
        auto field = makeHeightField(nx, nz, cell, hs);
        BodyDef bd; bd.type = BodyType::Static;
        w.addHeightField(bd, field);
        Vehicle c(w, vehiclePreset(VehiclePreset(p)), {0, double(field->heightAt(0, -340)) + 0.3, -340}, {}, {0, 0, p == 5 ? 15.0f : 40.0f});
        Rng r(uint32_t(p + 3));
        float deep = 0, fast = 0, spin = 0;
        go(w, c, 600, [&](int i) {
            if (i % 40 == 0) { c.input.steer = r.range(-0.6f, 0.6f); c.input.throttle = r.range(0, 1); c.input.brake = r.range(-1, 0.5f); }
            const Vec3 q = toVec3(w.centerOfMass(c.body()));
            if (std::fabs(q.x) < 140 && std::fabs(q.z) < 370) deep = maxf(deep, field->heightAt(q.x, q.z) - q.y);
            fast = maxf(fast, length(w.linearVelocity(c.body())));
            spin = maxf(spin, length(w.angularVelocity(c.body())));
        });
        CHECK(deep < 0.3f, "preset %d sank %g m into the hills", p, deep);
        // a motorcycle that falls rolls along like a wheel: not faster than v / r
        const float most = p == 6 ? fast / 0.62f : 12;
        CHECK(fast < 90 && spin < most && finite(w.position(c.body())), "preset %d on hills: up to %g m/s, %g rad/s", p, fast, spin);
    }
    // 13. A jump over a ramp ends on the wheels; a landing sideways and a car on its roof recover.
    {
        World w = flat();
        const Vec3 pts[6] = {{-3, 0, 20}, {3, 0, 20}, {-3, 0, 32}, {3, 0, 32}, {-3, 2, 32}, {3, 2, 32}};
        BodyDef bd; bd.type = BodyType::Static;
        w.addHull(bd, buildHull(pts, 6));
        Vehicle c(w, vehiclePreset(VehiclePreset::Arcade), {0, 0, 0}, {}, {0, 0, 30});
        c.input.throttle = 1;
        float air = 0, landed = 0;
        go(w, c, 240, [&](int) { air = maxf(air, c.state().airTime); landed = maxf(landed, c.state().landing); });
        CHECK(air > 0.6f && landed > 2, "jump: %g s in the air, touched down with %g m/s", air, landed);
        CHECK(upOf(w, c).y > 0.995f && c.state().wheelsOnGround == 4 && std::fabs(w.position(c.body()).x) < 1, "after the jump: up %g, x %g", upOf(w, c).y, w.position(c.body()).x);

        for (int p : {0, 1, 2, 3}) for (float yaw : {1.5708f, -1.2f, 2.4f}) {
            World s = flat();
            Vehicle v(s, vehiclePreset(VehiclePreset(p)), {0, 1.5, 0}, axisAngle({0, 1, 0}, yaw) * axisAngle({0, 0, 1}, 0.25f), {0, 0, 14});
            go(s, v, 180);
            CHECK(upOf(s, v).y > 0.97f && v.state().wheelsOnGround == v.wheelCount(), "preset %d landed sideways (%g): up %g", p, yaw, upOf(s, v).y);
            // it stops rolling backwards, then it is as good as from a standing start
            v.input.throttle = 1;
            int back = 0;
            while (v.state().speed <= 0 && back < 400) { go(s, v, 1); ++back; }
            go(s, v, 180);
            World s0 = flat();
            Vehicle v0(s0, vehiclePreset(VehiclePreset(p)), {0, 0, 0});
            v0.input.throttle = 1;
            go(s0, v0, 180);
            CHECK(v.state().speed > 0.8f * v0.state().speed, "preset %d after a sideways landing: %g m/s, from rest %g", p, v.state().speed, v0.state().speed);
        }
        for (int p : {0, 1, 2, 3, 5}) for (float roll : {3.14159f, 1.6f, -1.8f}) {
            World s = flat();
            Vehicle v(s, vehiclePreset(VehiclePreset(p)), {0, 2.5, 0}, axisAngle({0, 0, 1}, roll));
            go(s, v, 600);
            CHECK(upOf(s, v).y > 0.99f && v.state().wheelsOnGround == v.wheelCount(), "preset %d turned over (%g): up %g", p, roll, upOf(s, v).y);
        }
    }
    // 14. Surfaces: on ice with a tenth of the grip the car needs ten times the way.
    {
        float way[2];
        for (int k = 0; k < 2; ++k) {
            World w;
            BodyDef bd; bd.type = BodyType::Static; bd.position = {0, -1, 0}; bd.material = uint8_t(k);
            w.addBox(bd, {500, 1, 900});
            VehicleDef d = plain(1);
            d.assist.abs = 1;
            auto t = std::make_shared<SurfaceTable>();
            t->of[1].grip = 0.1f;
            d.surfaces = t;
            Vehicle c(w, d, {0, 0, -300}, {}, {0, 0, 20});
            c.input.brake = 1;
            int n = 0;
            while (n < 6000 && w.linearVelocity(c.body()).z > 0.01f) { go(w, c, 1); ++n; }
            way[k] = w.position(c.body()).z + 300;
            CHECK(c.wheel(0).material == uint8_t(k), "material %d", c.wheel(0).material);
        }
        CHECK(std::fabs(way[1] / way[0] - 10) < 0.7f, "ice: %g m, dry: %g m", way[1], way[0]);
    }
    // 15. Differentials: one wheel on ice. Open: the car crawls; locked: the other wheel pulls.
    {
        float v[2];
        for (int k = 0; k < 2; ++k) {
            World w;
            BodyDef bd; bd.type = BodyType::Static; bd.position = {5, -1, 0}; bd.material = 1;
            w.addBox(bd, {5, 1, 300});
            bd.position.x = -5; bd.material = 0;
            w.addBox(bd, {5, 1, 300});
            VehicleDef d = plain(1);
            d.axleDiff.type = k ? DiffType::Locked : DiffType::Open;
            auto t = std::make_shared<SurfaceTable>();
            t->of[1].grip = 0.05f;
            d.surfaces = t;
            Vehicle c(w, d, {0, 0, 0});
            c.input.throttle = 0.5f;
            go(w, c, 120, [&](int) { c.input.steer = clampf(3 * noseOf(w, c).x * -1.0f, -1, 1) * -1.0f; });
            v[k] = c.state().speed;
        }
        CHECK(v[1] > 4 * v[0] && v[0] < 1.5f, "one wheel on ice: open %g m/s, locked %g m/s after 2 s", v[0], v[1]);
    }
    // 16. Kerbs and stairs of 10 cm are climbed; gears work both ways.
    {
        World w = flat();
        BodyDef bd; bd.type = BodyType::Static;
        for (int i = 0; i < 6; ++i) { bd.position = {0, 0.05 + 0.1 * i, 13.0 + 1.0 * i}; w.addBox(bd, {5, 0.05f, 3}); }
        Vehicle c(w, vehiclePreset(VehiclePreset::Rally), {0, 0, 0});
        c.input.throttle = 0.35f;
        float high = 0;
        int most = 0;
        go(w, c, 600, [&](int) { high = maxf(high, w.position(c.body()).y); most = std::max(most, c.state().gear); });
        CHECK(high > 0.5f && w.position(c.body()).z > 30 && upOf(w, c).y > 0.99f, "stairs: got to z %g, height %g", w.position(c.body()).z, high);
        CHECK(most >= 2, "never left the gear %d", most);
        c.input = {}; c.input.brake = 1;
        go(w, c, 500);
        CHECK(c.state().gear == -1 && c.state().speed < -5, "brake at standstill: gear %d, %g m/s", c.state().gear, c.state().speed);
        c.input = {}; c.input.throttle = 1;
        go(w, c, 400);
        CHECK(c.state().gear >= 2 && c.state().speed > 15, "forward again: gear %d, %g m/s", c.state().gear, c.state().speed);
    }
    // 17. A tank turns on the spot; a motorcycle leans by atan(v^2 / (r g)) and does not fall.
    {
        World w = flat();
        Vehicle t(w, vehiclePreset(VehiclePreset::Tank), {0, 0, 0});
        t.input.steer = 1;
        go(w, t, 240);
        const Vec3 p = w.position(t.body());
        CHECK(w.angularVelocity(t.body()).y < -0.4f && std::fabs(p.x) + std::fabs(p.z) < 0.3f, "tank on the spot: turns with %g rad/s, moved to %g %g", w.angularVelocity(t.body()).y, p.x, p.z);
        t.input = {}; t.input.throttle = 1;
        go(w, t, 300);
        CHECK(t.state().speed > 8 && std::fabs(w.angularVelocity(t.body()).y) < 0.02f, "tank straight on: %g m/s, turning %g", t.state().speed, w.angularVelocity(t.body()).y);

        World m = flat();
        Vehicle b(m, vehiclePreset(VehiclePreset::Motorcycle), {0, 0, 0}, {}, {0, 0, 20});
        b.input.steer = 0.7f;
        go(m, b, 600, [&](int) { b.input.throttle = clampf((20 - b.state().speed) * 0.4f, 0, 1); });
        const float a = length(m.linearVelocity(b.body())) * std::fabs(m.angularVelocity(b.body()).y), lean = std::acos(upOf(m, b).y);
        // the contact point of a round tyre moves to the side: sin(lean - A) = rho sin A / (h - rho), A = atan(a / g)
        const float A = std::atan(a / kG), rho = 0.5f * b.def.wheels[0].width, high = b.def.chassis.centerOfMass.y, want = A + std::asin(rho * std::sin(A) / (high - rho));
        CHECK(a > 4 && std::fabs(lean - want) < 0.04f, "motorcycle: %g m/s^2, leans %g rad, formula %g", a, lean, want);
        b.input = {}; b.input.brake = 1;
        go(m, b, 100);
        b.input = {};
        go(m, b, 300);
        CHECK(upOf(m, b).y > 0.999f && length(m.linearVelocity(b.body())) < 0.01f, "motorcycle stopped: up %g", upOf(m, b).y);
    }
    // 18. A truck with a trailer on a ball joint: the trailer is a vehicle without an engine.
    {
        World w = flat();
        Vehicle t(w, vehiclePreset(VehiclePreset::Truck), {0, 0, 0});
        VehicleDef d = vehiclePreset(VehiclePreset::Truck);
        d.chassis.mass = 8000; d.chassis.cabinHalf = {0, 0, 0}; d.chassis.centerOfMass = {0, 1, -0.5f}; d.chassis.half.z = 3;
        for (WheelDef& q : d.wheels) q.drive = q.steer = 0;
        d.wheels.erase(d.wheels.begin(), d.wheels.begin() + 2);
        d.assist.autoHold = false; d.assist.autoReverse = false;
        Vehicle u(w, d, {0, 0, -7.2});
        w.createBallJoint(u.body(), t.body(), {0, 0.9, -3.8});
        u.refresh(w);
        t.input.throttle = 1;
        for (int i = 0; i < 1200; ++i) {
            t.input.steer = i > 600 && i < 900 ? 0.15f : 0.0f;
            u.input.brake = t.input.brake;
            t.update(w, kDt); u.update(w, kDt); w.step(kDt);
        }
        const float gap = length(w.positionFrom(u.body(), w.worldPosition(t.body())));
        CHECK(t.state().speed > 12 && std::fabs(gap - 7.2f) < 0.1f && std::fabs(dot(noseOf(w, t), noseOf(w, u))) > 0.99f, "trailer: %g m/s, %g m behind, straight %g", t.state().speed, gap, dot(noseOf(w, t), noseOf(w, u)));
    }
    // 19. Nonsense does not crash.
    {
        World w = flat();
        const float nan = std::numeric_limits<float>::quiet_NaN(), inf = std::numeric_limits<float>::infinity();
        Vehicle none;
        none.update(w, kDt);
        Vehicle lost(w, vehiclePreset(VehiclePreset::Arcade), 12345);
        lost.update(w, kDt);
        VehicleDef empty;
        Vehicle bare(w, empty, {0, 1, 0});
        go(w, bare, 30);
        Vehicle c(w, vehiclePreset(VehiclePreset::Arcade), {10, 0, 0});
        c.input.throttle = nan; c.input.steer = inf; c.input.brake = -inf; c.input.gear = 1000; c.input.pitch = nan;
        go(w, c, 60);
        c.update(w, nan); c.update(w, 0); c.update(w, -1);
        CHECK(finite(w.position(c.body())) && std::fabs(w.position(c.body()).y) < 0.2f, "nonsense input moved the car to %g", w.position(c.body()).y);
        VehicleDef bad = vehiclePreset(VehiclePreset::Arcade);
        for (WheelDef& q : bad.wheels) { q.radius = 0; q.hertz = 0; q.mass = 0; q.bump = 0; q.tyre.peakSlip = 0; q.tyre.relaxation = 0; }
        bad.engine.points = 0; bad.gearbox.gears = 0; bad.substeps = 0;
        Vehicle z(w, bad, {-10, 0.5, 0});
        z.input.throttle = 1;
        go(w, z, 120);
        CHECK(finite(w.position(z.body())), "zero sizes gave a NaN");
        bad.chassis.mass = nan;
        Vehicle y(w, bad, {-20, 0.5, 0});
        go(w, y, 5);
        CHECK(y.body() == -1, "a NaN mass made a body");
        w.destroyBody(c.body());
        c.update(w, kDt);
        CHECK(c.body() == -1, "the chassis is gone, the vehicle does not know");
        while (z.def.wheels.size() < 20) z.def.wheels.push_back(z.def.wheels[0]);
        go(w, z, 10);
        CHECK(z.wheelCount() == kMaxWheels, "%d wheels", z.wheelCount());
        PropertyRegistry reg;
        z.registerProperties(reg, "car/");
        CHECK(reg.set("car/front/grip", 0.5) == PropResult::Ok && z.def.wheels[0].tyre.grip == 0.5f, "the registry does not reach the tyre");
    }
    // 20. Determinism: a crowd of cars on hills, the same on any number of threads; a snapshot goes on alike.
    {
        auto run = [](int threads, uint64_t& mid) {
            Jobs jobs(threads);
            World w;
            std::vector<float> hs;
            for (int z = 0; z < 150; ++z) for (int x = 0; x < 150; ++x) hs.push_back(0.8f * det::sin(0.2f * float(x)) * det::cos(0.17f * float(z)));
            BodyDef bd; bd.type = BodyType::Static;
            w.addHeightField(bd, makeHeightField(150, 150, 2, hs));
            w.setJobs(&jobs);
            std::vector<Vehicle> cars;
            for (int i = 0; i < 21; ++i) cars.push_back(Vehicle(w, vehiclePreset(VehiclePreset(i % 7)), {float(i % 5) * 7.0f - 14, 1.5f, float(i / 5) * 12.0f - 24}, axisAngle({0, 1, 0}, float(i))));
            auto play = [&](World& q, std::vector<Vehicle>& cs, int from, int to) {
                for (int i = from; i < to; ++i) {
                    for (size_t k = 0; k < cs.size(); ++k) {
                        cs[k].input.throttle = ((i / 60 + int(k)) % 3) ? 1.0f : 0.0f;
                        cs[k].input.steer = det::sin(float(i) * 0.03f + float(k));
                        cs[k].input.handbrake = (i / 30 + int(k)) % 7 == 0;
                    }
                    updateVehicles(q, cs.data(), int(cs.size()), kDt, &jobs);
                    q.step(kDt);
                }
            };
            auto hash = [](const World& q, const std::vector<Vehicle>& cs) { uint64_t h = q.stateHash(); for (const Vehicle& c : cs) h = h * 31 + c.stateHash(); return h; };
            play(w, cars, 0, 150);
            World w2 = w;
            std::vector<Vehicle> cars2 = cars;
            play(w2, cars2, 150, 300);
            mid = hash(w2, cars2);
            play(w, cars, 150, 300);
            return hash(w, cars);
        };
        uint64_t m1, m2, m4;
        const uint64_t a = run(1, m1), b = run(2, m2), c = run(4, m4);
        std::printf("vehicle3d hash: 0x%016" PRIx64 "\n", a);
        CHECK(a == b && a == c, "threads change the result");
        CHECK(m1 == a, "the snapshot went another way");
        CHECK(a == 0xf92dff582c617cb3ULL, "hash differs from golden");
    }
    // 21. A settled step asks for no memory: ten cars in a circle.
    {
        World w = flat();
        std::vector<Vehicle> cars;
        for (int i = 0; i < 10; ++i) cars.push_back(Vehicle(w, vehiclePreset(VehiclePreset(i % 7)), {float(i) * 60.0f, 0, 0}));
        size_t more = 0;
        for (int i = 0; i < 420; ++i) {
            for (Vehicle& c : cars) { c.input.throttle = 0.4f; c.input.steer = 0.3f; }
            const size_t before = gNews;
            updateVehicles(w, cars.data(), 10, kDt);
            if (i > 60) more += gNews - before;
            w.step(kDt);
        }
        CHECK(more == 0, "%zu allocations in 360 updates of ten vehicles", more);
    }
    // 22. Afloat is not a jump: the gas turns an arcade car over its nose in the air, not in the water, and with the nose far
    // up it is eased. Nothing touches it, so what turns it is the help alone.
    {
        const auto fly = [](float afloat, float nose, float& wheel) {
            World w; w.params.gravity = {};
            Vehicle c(w, vehiclePreset(VehiclePreset::Arcade), {0, 50, 0});
            w.params.gravity = {0, -kG, 0};
            w.setTransform(c.body(), {0, 50, 0}, axisAngle({1, 0, 0}, -nose));
            go(w, c, 30, [&](int) { c.input.throttle = 1; c.input.pitch = 1; c.input.afloat = afloat; });
            wheel = 0; for (int i = 0; i < c.wheelCount(); ++i) wheel = std::max(wheel, std::fabs(c.wheel(i).spin));
            return noseOf(w, c).y;
        };
        float dry, wet, up, upDry;
        const float inAir = fly(0, 0, dry), inWater = fly(0.3f, 0, wet);
        CHECK(inAir < -0.3f && std::fabs(inWater) < 0.05f, "the gas lowers the nose to %g in the air, %g in the water", double(inAir), double(inWater));
        fly(1, 1.2f, up); fly(0, 1.2f, upDry);
        CHECK(upDry > 20 && up < 0.5f * upDry, "nose up: the wheels turn at %g rad/s in the air, %g in the water", double(upDry), double(up));
    }
    return finish("vehicle3d");
}
