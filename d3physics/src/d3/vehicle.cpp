// D3 Physics 3D: vehicles. The model is described in vehicle.h.
#include <algorithm>
#include <chrono>
#include <cmath>

#include "d3/core/hash.h"
#include "d3/physics/d3/vehicle.h"
#include "world_impl.h"

namespace d3::phys::dim3 {

namespace {

constexpr float kRpm = 0.10471976f;  // rad/s per rpm
constexpr float kTurn = 6.2831853f;

inline float clean(float v, float lo, float hi) { return v >= lo ? (v <= hi ? v : hi) : (v < lo ? lo : 0.0f); }  // a NaN becomes 0
inline float unit(float v) { return clampf(v, 0.0f, 1.0f); }
inline float mix(float a, float b, float t) { return a + (b - a) * t; }
inline float sign(float v) { return v < 0 ? -1.0f : 1.0f; }
inline float positive(float v, float other) { return v > 0 && std::isfinite(v) ? v : other; }
inline float toward(float v, float target, float most) { return v < target ? minf(v + most, target) : maxf(v - most, target); }

float torqueAt(const EngineDef& e, float w) {
    const float rpm = w / kRpm;
    const int n = std::min(std::max(e.points, 1), kTorquePoints);
    if (rpm <= e.rpm[0]) return e.torque[0];
    for (int i = 1; i < n; ++i)
        if (rpm <= e.rpm[i]) return mix(e.torque[i - 1], e.torque[i], (rpm - e.rpm[i - 1]) / maxf(e.rpm[i] - e.rpm[i - 1], 1e-3f));
    return e.torque[n - 1];
}
float mostTorque(const EngineDef& e) {
    float t = 0;
    for (int i = 0; i < std::min(std::max(e.points, 1), kTorquePoints); ++i) t = maxf(t, e.torque[i]);
    return t;
}
float droopOf(const WheelDef& w, float g) {  // the way until the spring is slack
    const float slack = g / ((kTurn * positive(w.hertz, 1.5f)) * (kTurn * positive(w.hertz, 1.5f)));
    return w.droop > 0 ? w.droop : slack;
}
float ratioOf(const GearboxDef& g, int gear) {
    const int n = std::min(std::max(g.gears, 1), kMaxGears);
    if (gear == 0) return 0;
    return (gear < 0 ? -g.reverse : g.ratio[std::min(gear, n) - 1]) * g.final;
}

struct TyreOut { float fx = 0, fy = 0, bx = 0, by = 0, stiff = 0, slip = 0; };

// How the force of the air turns with the yaw angle: DrivAer saloon, J. Wind Eng. Ind. Aerodyn. 277 (2026)
// 106578, table A.6, normalised. c: along the car, times Cd*A at 0 deg; s: sideways, times Cy*A at 90 deg;
// p: where it acts (CMz / CFy), times its value at small angles. 180 deg of p is filled in.
struct YawShape { float c, s, p; };
YawShape yawShape(float deg) {
    static const float at[9] = {0, 10, 20, 30, 45, 60, 90, 135, 180};
    static const YawShape k[9] = {{1.00f, 0, 1.00f}, {1.05f, 0.32f, 1.00f}, {1.18f, 0.625f, 0.93f}, {1.30f, 0.89f, 0.75f}, {1.54f, 1.11f, 0.60f},
                                  {1.13f, 1.04f, 0.50f}, {-0.60f, 1.00f, -0.15f}, {-2.39f, 0.75f, -1.56f}, {-1.58f, 0, -1.50f}};
    int i = 1;
    while (i < 8 && deg > at[i]) ++i;
    const float t = clampf((deg - at[i - 1]) / (at[i] - at[i - 1]), 0.0f, 1.0f);
    return {mix(k[i - 1].c, k[i].c, t), mix(k[i - 1].s, k[i].s, t), mix(k[i - 1].p, k[i].p, t)};
}

}  // namespace

// ---------------------------------------------------------------- making

int makeChassis(World& w, const ChassisDef& c, const BodyDef& where) {
    BodyDef bd = where;
    bd.type = BodyType::Dynamic;
    if (!(c.mass > 0) || !std::isfinite(c.mass)) return -1;
    const int body = w.createBody(bd);
    if (body < 0) return -1;
    const bool cabin = c.cabinHalf.x > 0 && c.cabinHalf.y > 0 && c.cabinHalf.z > 0;
    const float v1 = 8 * c.half.x * c.half.y * c.half.z, v2 = cabin ? 8 * c.cabinHalf.x * c.cabinHalf.y * c.cabinHalf.z : 0;
    constexpr float kShell = 0.4f;  // of the mass sits in the boxes, the rest in the ballast
    ShapeDef s;
    s.friction = c.friction; s.restitution = c.restitution; s.material = c.material; s.filter = c.filter;
    s.density = kShell * c.mass / (v1 + v2);
    s.position = c.offset;
    bool ok = w.attachBox(body, s, c.half) >= 0;
    if (ok && cabin) { s.position = c.cabinOffset; ok = w.attachBox(body, s, c.cabinHalf) >= 0; }
    const Vec3 shell = (c.offset * v1 + c.cabinOffset * v2) * (1.0f / (v1 + v2));
    const Vec3 half{c.half.x * 0.9f, c.half.y * 0.5f, c.half.z * 0.85f};
    ShapeDef b;
    b.position = (c.centerOfMass - shell * kShell) * (1.0f / (1 - kShell));
    b.density = (1 - kShell) * c.mass / (8 * half.x * half.y * half.z);
    b.filter = {0, 0, 0};  // touches nothing and no ray sees it
    ok = ok && w.attachBox(body, b, half) >= 0;
    if (!ok) { w.destroyBody(body); return -1; }
    return body;
}

namespace {
// The chassis drags by itself: the Environment only tells it the air (world_impl.h).
void claimDrag(World& w, int body, const AeroDef& a) {
    World::Data& d = w.data();
    if (d.valid(body)) d.bodies[size_t(slotOf(body))].ownDrag = maxf(a.drag, 0.0f);
}
}  // namespace

Vehicle::Vehicle(World& w, const VehicleDef& d, const DVec3& where, Quat rotation, Vec3 velocity) : def(d) {
    BodyDef bd;
    bd.position = where; bd.rotation = rotation; bd.linearVelocity = velocity;
    body_ = makeChassis(w, d.chassis, bd);
    claimDrag(w, body_, def.aero);
    refresh(w);
    reset();
    if (body_ < 0 || !finite(velocity)) return;
    // rolling along in the right gear instead of screeching
    const float v = dot(velocity, rotate(normalize(rotation), Vec3{0, 0, 1}));
    const float before = def.gearbox.upRpm * 0.85f * kRpm;
    for (int i = 0; i < count_; ++i) {
        spin_[i] = v / positive(def.wheels[size_t(i)].radius, 0.3f);
        if (!(def.wheels[size_t(i)].drive > 0) || v <= 0) continue;
        while (def.gearbox.automatic && gear_ < std::min(def.gearbox.gears, kMaxGears) && spin_[i] * ratioOf(def.gearbox, gear_) > before) ++gear_;
        engine_ = clampf(spin_[i] * ratioOf(def.gearbox, gear_), engine_, maxf(def.engine.maxRpm * kRpm, engine_));
    }
    state_.gear = gear_;
    state_.rpm = engine_ / kRpm;
}
Vehicle::Vehicle(World& w, const VehicleDef& d, int chassisBody) : def(d), body_(chassisBody) { claimDrag(w, body_, def.aero); refresh(w); reset(); }

void Vehicle::reset() {
    for (int i = 0; i < kMaxWheels; ++i) { bendX_[i] = bendY_[i] = spin_[i] = angle_[i] = 0; push_[i] = {}; footing_[i] = {}; wheels_[i] = {}; contact_[i] = {}; }
    engine_ = def.engine.idleRpm * kRpm;
    steer_ = shift_ = limiter_ = lying_ = 0;
    sinceShift_ = 1;
    nitro_ = cut_ = 1;
    gear_ = 1;
    state_ = {};
    state_.rpm = def.engine.idleRpm;
}

// The springs carry the car: which load rests on each wheel? With more than three wheels statics
// alone does not say, so take the smallest loads that hold the car: load = a + b x + c z.
void Vehicle::refresh(const World& w) {
    count_ = std::min(int(def.wheels.size()), kMaxWheels);
    const Body* b = w.data().get(body_);
    if (!b || count_ == 0) return;
    float g = length(w.params.gravity) * std::fabs(b->gravityScale);
    if (!(g > 0)) g = 9.81f;
    double m[3][4] = {};
    for (int i = 0; i < count_; ++i) {
        const Vec3 p = def.wheels[size_t(i)].position - b->center;
        const double q[3] = {1, double(p.x), double(p.z)};
        for (int r = 0; r < 3; ++r) for (int c = 0; c < 3; ++c) m[r][c] += q[r] * q[c];
    }
    m[0][3] = double(b->mass) * double(g);
    double x[3] = {};
    bool used[3] = {};
    for (int c = 0; c < 3; ++c) {
        used[c] = m[c][c] > 1e-6 * double(count_);  // wheels in one line say nothing about the other direction
        if (!used[c]) continue;
        for (int r = 0; r < 3; ++r) {
            if (r == c) continue;
            const double k = m[r][c] / m[c][c];
            for (int o = c; o < 4; ++o) m[r][o] -= k * m[c][o];
        }
    }
    for (int c = 0; c < 3; ++c) if (used[c]) x[c] = m[c][3] / m[c][c];
    const float least = 0.05f * b->mass * g / float(count_);
    for (int i = 0; i < count_; ++i) {
        const Vec3 p = def.wheels[size_t(i)].position - b->center;
        load0_[i] = maxf(float(x[0] + x[1] * double(p.x) + x[2] * double(p.z)), least);
    }
}

// ---------------------------------------------------------------- the ground

void Vehicle::readGround(const World& w, float dt) {
    const World::Data& d = w.data();
    const Vec3 up = c_.R.cy;
    const int asked = std::min(std::max(def.rays, 1), 5), rays = asked <= 2 ? 1 : (asked <= 4 ? 3 : 5);
    static const float kPlace[3][5] = {{0}, {0, -0.65f, 0.65f}, {0, -0.4f, 0.4f, -0.8f, 0.8f}};
    const float* place = kPlace[rays / 2];
    const float half = rays == 1 ? 9.0f : (rays == 3 ? 0.325f : 0.2f);  // a ray answers for this much around it
    QueryFilter filter = def.probe;
    filter.ignoreBody = body_;
    const float fall = maxf(0.0f, -dot(c_.v, up));
    for (int i = 0; i < count_; ++i) {
        const WheelDef& wd = def.wheels[size_t(i)];
        Contact& c = contact_[i];
        WheelState& s = wheels_[i];
        const float r = positive(wd.radius, 0.3f), bump = maxf(wd.bump, 0.01f), droop = droopOf(wd, 9.81f);
        const Vec3 a = mul(c_.R, wd.position) + c_.toFrame;  // the hub at rest
        Vec3 f = c_.R.cz;
        if (s.steer != 0) { float sn, cs; det::sincos(s.steer, sn, cs); f = c_.R.cz * cs + c_.R.cx * sn; }
        const Vec3 axle = cross(up, f);
        const float top = bump + 0.5f * r, reach = top + droop + r * (def.kind == VehicleKind::Motorcycle ? 1.9f : 1.3f) + 0.02f + fall * dt;  // longer than the wheel: the ground may be tilted
        c.near = c.moves = false;
        RayHit best;
        float z = -1e30f;
        for (int k = 0; k < rays; ++k) {
            const float x = place[k] * r;
            const RayHit h = w.raycast(moved(c_.x, a + f * x + up * top), up * -reach, filter);
            if (!h.hit) continue;
            const float down = top - h.fraction * reach;     // of the ground point, seen from the hub at rest
            const Vec3 q = a + f * x + up * down;
            const float upn = dot(up, h.normal), xc = -dot(h.normal, f) * r;
            const bool plane = upn > 0.3f && (std::fabs(xc - x) <= half * r || (x != 0 && xc * x > 0 && std::fabs(xc) > std::fabs(x)));
            // the lowest point of a tilted wheel with a rounded edge
            const float round = minf(0.5f * maxf(wd.width, 0.0f), 0.5f * r), lean = dot(axle, h.normal), flatness = std::sqrt(maxf(1 - lean * lean, 0.01f));
            const Vec3 low = (h.normal - axle * lean) * ((r - round) / flatness) + h.normal * round;
            const float zk = plane ? (dot(low, h.normal) - dot(a - q, h.normal)) / upn : down + std::sqrt(maxf(r * r - x * x, 0.0f));
            if (c.near && zk <= z) continue;
            c.near = true;
            z = zk;
            best = h;
            const Vec3 hub = a + up * zk;
            c.n = h.normal;
            if (plane) { c.push = h.normal; c.r = hub - low; }
            else { c.push = normalize(hub - q); c.r = q; }  // an edge: it pushes towards the hub, also backwards
        }
        if (!c.near) { s.grounded = false; s.body = s.shape = s.triangle = -1; continue; }
        c.upn = dot(up, c.n);
        c.lift = dot(up, c.push);
        if (c.lift < 0.35f || c.upn < 0.35f) { c.near = s.grounded = false; s.body = s.shape = s.triangle = -1; continue; }  // it lies on its side: no spring points that way
        c.z = minf(z, bump + 0.5f * r);
        c.f = normalize(f - c.n * dot(f, c.n));
        c.s = cross(c.n, c.f);
        s.body = best.body; s.shape = best.shape; s.triangle = best.triangle; s.material = best.material;
        s.point = moved(c_.x, c.r);
        s.normal = c.n;
        c.grip = c.slide = 1;
        c.rolling = 0;
        float drag = 0;
        if (def.surfaces) { const Surface& t = def.surfaces->of[best.material]; c.grip = maxf(t.grip, 0); c.slide = t.slide; c.rolling = t.rolling; drag = t.drag; }
        c.ground = {};
        c.soft = 1;
        c.give = c.away = 0;
        c.most = 1e30f;
        const Body* g = d.get(best.body);
        if (g) {
            c.moves = g->type != BodyType::Static;
            c.ground = g->v + cross(g->w, between(g->x, s.point));
            c.ground += beltOf(*g, d.shapes[size_t(slotOf(best.shape))]);
            if (g->type == BodyType::Dynamic && g->mass > 0) {
                // A loose brick under a wheel is no road: it goes away, and must not get the load of a car for
                // a whole step. What it held in the last step without going away it holds again, twice as much
                // if need be; beyond that only what brings it to the speed of the wheel and a little more.
                const Vec3 lever = between(g->x, s.point), bend = tmul(g->R, cross(lever, c.push)), hub = c_.v + cross(c_.w, c.r);
                c.give = 1.0f / (g->invMass + dot(mul(bend, bend), g->invI));
                c.away = -dot(c.ground, c.push);
                const Footing& was = footing_[i];
                const float held = was.body == best.body ? clampf(was.load - was.give * (c.away - was.away), 0.0f, was.load) : 0.0f;
                c.most = (2 * held + c.give * maxf(2.0f - dot(hub, c.push) - c.away, 0.0f)) / dt;
                // The answer of a movable ground comes one step later. A light one must not be shaken by that.
                const float stiff = 3 * wd.tyre.grip * load0_[i] / maxf(wd.tyre.relaxation * wd.tyre.peakSlip, 1e-3f);
                c.soft = clampf(0.1f * g->mass / (dt * dt * stiff), 0.02f, 1.0f);
                const float m = load0_[i] / 9.81f, damper = 2 * maxf(wd.damping, wd.rebound) * m * kTurn * wd.hertz;
                c.ground -= c.n * (dot(c.ground, c.n) * (1 - minf(1, 0.5f * g->mass / (dt * maxf(damper, 1e-3f)))));
            }
        }
        // deep ground brakes with speed
        if (drag > 0) c.rolling += drag * std::fabs(dot(c_.v - c.ground, c.f));
    }
    // How much of the mass each wheel can stop without the wheels together stopping too much: the
    // row sums of the coupling matrix bound its largest eigenvalue.
    Vec3 turn[kMaxWheels], back[kMaxWheels];
    for (int i = 0; i < count_; ++i) if (contact_[i].near) { turn[i] = cross(contact_[i].r, contact_[i].push); back[i] = mul(c_.invI, turn[i]); }
    for (int i = 0; i < count_; ++i) {
        if (!contact_[i].near) continue;
        float sum = 0;
        for (int k = 0; k < count_; ++k) if (contact_[k].near) sum += std::fabs(c_.invMass * dot(contact_[i].push, contact_[k].push) + dot(turn[i], back[k])) / (contact_[i].upn * contact_[k].lift);
        contact_[i].share = sum > 0 ? 1.0f / sum : 0.0f;
    }
}

// ---------------------------------------------------------------- the driver

void Vehicle::steer(float dt) {
    const AssistDef& as = def.assist;
    // base: from the wheels that steer to those that do not
    float zs = 0, zf = 0, grip = 0, peak = 0;
    int ns = 0, nf = 0;
    for (int i = 0; i < count_; ++i) {
        const WheelDef& w = def.wheels[size_t(i)];
        if (w.steer > 0) { zs += w.position.z; ++ns; grip += w.tyre.grip; peak += w.tyre.peakAngle; } else { zf += w.position.z; ++nf; }
    }
    const float turn = -used_.steer, v = std::fabs(state_.speed), g = 9.81f;  // left is positive here
    if (ns == 0 || def.kind == VehicleKind::Skid) { steer_ = 0; for (int i = 0; i < count_; ++i) wheels_[i].steer = 0; return; }
    const float base = maxf(std::fabs(zs / float(ns) - (nf ? zf / float(nf) : 0.0f)), 0.3f), most = clean(def.maxSteer, 0.0f, 1.3f);
    grip /= float(ns);
    peak /= float(ns);
    float want = turn * most;
    if (def.kind == VehicleKind::Motorcycle) {
        // the stick asks for a side acceleration; the lean follows from it (see prepare)
        const float side = minf(g * grip * 0.85f, g * std::sqrt(maxf(1 / maxf(det::cos(as.maxLean) * det::cos(as.maxLean), 1e-3f) - 1, 0.0f)));
        want = turn * minf(most, det::atan2(base * side, maxf(v * v, 0.1f)));
    } else {
        const float limit = minf(most, det::atan2(base * g * grip, maxf(v * v, 0.1f)) + peak);
        want = turn * mix(most, limit, unit(as.steerLimit));
        const float back = unit(as.counterSteer);
        if (back > 0 && state_.speed > 3 && state_.wheelsOnGround > 0) {
            const float a = state_.driftAngle;  // the way it goes lies this much to the left of the nose
            const float over = maxf(std::fabs(a) - 0.05f, 0.0f) * sign(a);
            want += back * clampf(over, -1.2f, 1.2f);
        }
        if (as.drift > 0 && state_.speed > 3 && state_.wheelsOnGround > 0) {
            // In a held slide the stick asks for the angle of the car; the front wheels roll along the
            // path and pull towards the inside with most of their grip.
            const float path = det::atan2(state_.speed * det::sin(state_.driftAngle) + dot(c_.w, c_.R.cy) * maxf(zs / float(ns), 0.0f) * det::cos(state_.driftAngle), state_.speed * det::cos(state_.driftAngle));
            const float held = unit((std::fabs(state_.driftAngle) - 0.12f) * 6) * unit(as.drift * 1.4f);
            want = mix(want, path + turn * 0.8f * peak, held);
        }
        want = clampf(want, -most, most);
    }
    const bool away = std::fabs(want) > std::fabs(steer_) && want * steer_ >= 0;
    steer_ = toward(steer_, want, positive(as.steerSpeed, 3.0f) * most * dt * (away ? 1.0f : 2.0f));
    for (int i = 0; i < count_; ++i) {
        const WheelDef& w = def.wheels[size_t(i)];
        float a = steer_ * w.steer;
        if (a != 0 && def.ackermann > 0) {
            float sn, cs;
            det::sincos(a, sn, cs);
            const float t = sn / cs;
            a = det::atan2(base * t, maxf(base - w.position.x * t * unit(def.ackermann), 0.2f * base));
        }
        wheels_[i].steer = a;
    }
}

void Vehicle::prepare(const World& w, float dt) {
    live_ = wake_ = false;
    const World::Data& d = w.data();
    const Body* b = d.get(body_);
    if (!b || b->type != BodyType::Dynamic || b->mass <= 0 || !(dt > 0) || !std::isfinite(dt)) {
        state_ = {};
        body_ = b ? body_ : -1;
        for (Vec3& p : push_) p = {};  // a car that is no longer moved by forces must not go on pressing on the ground
        return;
    }
    if (count_ != std::min(int(def.wheels.size()), kMaxWheels)) { refresh(w); reset(); }

    const VehicleInput before = used_;
    used_.throttle = clean(input.throttle, 0, 1); used_.brake = clean(input.brake, 0, 1); used_.steer = clean(input.steer, -1, 1);
    used_.handbrake = clean(input.handbrake, 0, 1); used_.nitro = clean(input.nitro, 0, 1); used_.clutch = clean(input.clutch, 0, 1);
    used_.pitch = clean(input.pitch, -1, 1); used_.roll = clean(input.roll, -1, 1); used_.yaw = clean(input.yaw, -1, 1);
    used_.gear = input.gear; used_.afloat = clean(input.afloat, 0, 1);
    for (int i = 0; i < kMaxWheels; ++i) used_.wading[i] = clean(input.wading[i], 0, 1e5f);

    const Quat q = userRotation(*b);
    c_.x = b->x;
    c_.R = toMat3(q);
    c_.v = b->v; c_.w = b->w;
    c_.g = w.params.gravity * b->gravityScale;
    c_.mass = b->mass; c_.invMass = b->invMass;
    c_.air = b->air; c_.share = b->airShare;
    c_.invI = turnedDiagonal(b->R, b->invI);
    c_.toFrame = -rotate(q, b->center);
    c_.ahead = 0.5f * dt / float(std::max(1, w.params.substeps));

    if (b->awake < 0) {
        // Asleep: only look whether something changed. The ground is asked by one wheel per step.
        wake_ = used_.throttle != before.throttle || used_.brake != before.brake || used_.steer != before.steer || used_.handbrake != before.handbrake || used_.nitro > 0 || used_.gear != before.gear;
        for (int i = 0; i < count_ && !wake_; ++i) {
            const WheelState& s = wheels_[i];
            if (!s.grounded || s.body < 0) continue;
            const Body* g = d.get(s.body);
            wake_ = !g || (g->awake >= 0 && g->sleepTime == 0);
        }
        if (!wake_ && count_ > 0) {
            probe_ = (probe_ + 1) % count_;
            const WheelDef& wd = def.wheels[size_t(probe_)];
            if (wheels_[probe_].grounded) {
                QueryFilter filter = def.probe;
                filter.ignoreBody = body_;
                const Vec3 a = mul(c_.R, wd.position) + c_.toFrame, n = contact_[probe_].push;
                const Vec3 from = a + c_.R.cy * wheels_[probe_].travel;
                const float len = positive(wd.radius, 0.3f) * 1.5f;
                const RayHit h = w.raycast(moved(c_.x, from), n * -len, filter);
                wake_ = !h.hit || std::fabs(h.fraction * len - dot(from - contact_[probe_].r, n)) > 0.01f;
            }
        }
        state_.asleep = !wake_;
        if (!wake_) { state_.speed = 0; state_.landing = 0; return; }
    }
    state_.asleep = false;
    live_ = true;

    const Vec3 fwd = c_.R.cz, left = c_.R.cx;
    Vec3 ground;  // what it drives on may move: a ship, a train
    int standing = 0;
    for (int i = 0; i < count_; ++i) if (contact_[i].near && wheels_[i].grounded) { ground += contact_[i].ground; ++standing; }
    if (standing) ground = ground * (1.0f / float(standing));
    const Vec3 rel = c_.v - ground;
    const float speed = dot(rel, fwd), side = dot(rel, left);
    state_.speed = speed;
    state_.driftAngle = lengthSq(rel) > 1 ? det::atan2(side, std::fabs(speed)) * (speed < 0 ? 0.0f : 1.0f) : 0.0f;

    steer(dt);
    readGround(w, dt);
    drive(dt);
}

// ---------------------------------------------------------------- one step

void Vehicle::drive(float dt) {
    const AssistDef& as = def.assist;
    const EngineDef& en = def.engine;
    const GearboxDef& gb = def.gearbox;
    const Vec3 up = c_.R.cy, fwd = c_.R.cz, left = c_.R.cx;
    const float speed = state_.speed, gAbs = length(c_.g);
    const Vec3 sky = gAbs > 0 ? c_.g * (-1.0f / gAbs) : Vec3{0, 1, 0};
    const bool skid = def.kind == VehicleKind::Skid, bike = def.kind == VehicleKind::Motorcycle;
    const int n = count_, steps = std::min(std::max(def.substeps, 1), 64);
    const float h = dt / float(steps), invH = 1.0f / h;

    // ---- pedals and gears
    float gas = used_.throttle, pedal = used_.brake, hand = used_.handbrake;
    const int gears = std::min(std::max(gb.gears, 1), kMaxGears);
    bool shifted = false;
    auto shift = [&](int to) { if (to == gear_) return; gear_ = to; shift_ = maxf(gb.shiftTime, 0.0f); sinceShift_ = 0; limiter_ = 0; shifted = true; };
    float radius = 0, shares = 0;  // of the driven wheels
    for (int i = 0; i < n; ++i) if (def.wheels[size_t(i)].drive > 0) { radius += def.wheels[size_t(i)].drive * positive(def.wheels[size_t(i)].radius, 0.3f); shares += def.wheels[size_t(i)].drive; }
    radius = shares > 0 ? radius / shares : 0.3f;
    if (!gb.automatic) shift(std::min(std::max(used_.gear, -1), gears));
    else if (as.autoReverse) {
        if (gear_ >= 0 && pedal > 0.05f && gas <= 0.05f && speed < 0.5f) shift(-1);
        else if (gear_ <= 0 && gas > 0.05f && speed > -0.5f) shift(1);
        if (gear_ < 0) std::swap(gas, pedal);
    } else {
        if (used_.gear < 0 && gear_ >= 0 && speed < 1) shift(-1);
        else if (used_.gear == 0) shift(0);
        else if (used_.gear > 0 && gear_ <= 0 && speed > -1) shift(1);
    }
    sinceShift_ += dt;
    const float idle = maxf(en.idleRpm, 1.0f) * kRpm, top = maxf(en.maxRpm * kRpm, idle * 1.5f);
    if (gb.automatic && gear_ > 0 && shift_ <= 0 && sinceShift_ > 0.3f + gb.shiftTime && state_.wheelsOnGround > 0) {
        auto rpmIn = [&](int gear) { return maxf(speed, 0.0f) / radius * ratioOf(gb, gear) / kRpm; };
        const float effort = maxf(gas, pedal), upAt = mix(0.5f * (gb.downRpm + gb.upRpm), gb.upRpm, effort);
        limiter_ = engine_ > 0.97f * top ? limiter_ + dt : 0;
        if (gear_ < gears && rpmIn(gear_) > upAt && rpmIn(gear_ + 1) > 1.1f * mix(0.6f * gb.downRpm, gb.downRpm, effort)) shift(gear_ + 1);
        else if (gear_ < gears && limiter_ > 0.6f && rpmIn(gear_ + 1) > 1.5f * en.idleRpm) shift(gear_ + 1);  // spins at the limiter
        else {
            int to = gear_;
            const float downAt = mix(0.6f * gb.downRpm, gb.downRpm, effort);
            while (to > 1 && engine_ < downAt * kRpm * 1.1f && rpmIn(to) < downAt && rpmIn(to - 1) < 0.85f * gb.upRpm) --to;
            shift(to);
        }
    }
    const bool still = std::fabs(speed) < 0.4f && gas <= 0.02f && !(skid && std::fabs(used_.steer) > 0.01f);
    const bool hold = as.autoHold && still;
    if (hold) gas = 0;

    // traction control: less gas while the driven wheels slip
    float worst = 0;
    bool anyNear = false;
    for (int i = 0; i < n; ++i) {
        anyNear = anyNear || contact_[i].near;
        // only the part along the rolling direction: a wheel that slides sideways is no reason to lift the foot
        if (def.wheels[size_t(i)].drive > 0 && wheels_[i].grounded) worst = maxf(worst, wheels_[i].slipRatio * float(gear_ < 0 ? -1 : 1) / maxf(def.wheels[size_t(i)].tyre.peakSlip, 0.01f));
    }
    cut_ = clampf(worst > 1.1f ? cut_ - dt * 10 * (worst - 1.1f) : cut_ + dt * 2.5f, 0.05f, 1.0f);
    state_.traction = as.traction > 0 && cut_ < 0.95f && gas > 0.05f;
    gas *= mix(1.0f, cut_, unit(as.traction));
    // and climbing out of deep water, its nose still afloat: as a driver would, before it stands on its tail (from 27 to 44 degrees)
    if (used_.afloat > 0 && as.airLevel > 0) gas *= 1 - unit(5 * used_.afloat) * unit(4 * (dot(fwd, sky) * (gear_ < 0 ? -1.0f : 1.0f) - 0.45f));

    // ---- forces that stay the same during the step
    Vec3 F, T;
    const Vec3 rel = c_.v;
    const float v = length(rel);
    const Vec3 yawAxis = up;
    float yawI = 0, rollI = 0;
    {
        auto inertiaAbout = [&](Vec3 a) { const float k = dot(a, mul(c_.invI, a)); return k > 0 ? 1.0f / k : 0.0f; };
        yawI = inertiaAbout(up);
        rollI = inertiaAbout(fwd);
        const float half = 0.5f * maxf(def.aero.airDensity, 0.0f);
        // the air as the car meets it: wind and slipstream count here, and nowhere in the assists
        const AeroDef& air = def.aero;
        const Vec3 u0 = c_.air - c_.v;
        const float drag = maxf(air.drag, 0.0f), tow = 1 - clampf(air.towDrag * c_.share, 0.0f, 0.9f);
        float zMax = 0, zMin = 0, along = dot(u0, fwd);
        for (int i = 0; i < n; ++i) { const float z = def.wheels[size_t(i)].position.z; zMax = i ? maxf(zMax, z) : z; zMin = i ? minf(zMin, z) : z; }
        if (!(air.side > 0)) F += u0 * (half * drag * length(u0) * tow);
        else {
            auto yawOf = [&](Vec3 u) { return det::atan2(std::fabs(dot(u, left)), -dot(u, fwd)) * 57.29578f; };
            // Where it acts, from the angle at the centre; then the air as that point meets it. A force that
            // follows the air at its own point damps turning and cannot feed energy into the car.
            const float p = yawShape(yawOf(u0)).p;
            const Vec3 point = c_.toFrame + fwd * (0.5f * (zMax + zMin) + air.sidePoint * p * (zMax - zMin)) + up * air.sideHeight;
            const Vec3 u = c_.air - (c_.v + cross(c_.w, point));
            const YawShape k = yawShape(yawOf(u));
            const float uf = dot(u, fwd), ul = dot(u, left), uu = dot(u, up), q = half * (uf * uf + ul * ul);
            const Vec3 f = fwd * (-q * drag * k.c * tow) + left * (sign(ul) * q * air.side * k.s) + up * (half * drag * length(u) * uu);
            F += f;
            T += cross(point, f);
        }
        const float front = maxf(0.0f, 1 - maxf(air.dirtyFront, 0.0f) * c_.share);
        const Vec3 ff = up * (-half * air.liftFront * along * along * front), fr = up * (-half * air.liftRear * along * along);
        F += ff + fr;
        T += cross(c_.toFrame + fwd * zMax, ff) + cross(c_.toFrame + fwd * zMin, fr);
    }
    const bool grounded = state_.wheelsOnGround > 0;
    // nitro
    state_.nitroOn = as.nitroForce > 0 && used_.nitro > 0 && nitro_ > 0;
    if (state_.nitroOn) { F += fwd * (as.nitroForce * used_.nitro); nitro_ = maxf(nitro_ - dt * used_.nitro / positive(as.nitroSeconds, 1.0f), 0.0f); }
    else nitro_ = minf(nitro_ + dt * maxf(as.nitroRefill, 0.0f) / positive(as.nitroSeconds, 1.0f), 1.0f);
    // the wish of the driver as a turning speed, limited by the grip
    float base = 1, grip = 0;
    {
        float z0 = 1e9f, z1 = -1e9f;
        for (int i = 0; i < n; ++i) { z0 = minf(z0, def.wheels[size_t(i)].position.z); z1 = maxf(z1, def.wheels[size_t(i)].position.z); grip += def.wheels[size_t(i)].tyre.grip * contact_[i].grip / float(n); }
        if (n) base = maxf(z1 - z0, 0.3f);
    }
    const float yaw = dot(c_.w, up);
    float extraBrake[kMaxWheels] = {};
    state_.stability = false;
    if (as.stability > 0 && grounded && speed > 5 && !skid && !bike) {
        const float most = grip * gAbs / speed, ask = clampf(speed * steer_ / base, -most, most), err = yaw - ask;
        if (std::fabs(err) > 0.08f) {
            // one wheel brakes and turns the car back: outside front against spinning out, inside rear against ploughing on
            const bool spinsOut = yaw * err > 0;
            const float middle = -dot(c_.toFrame, fwd);
            for (int i = 0; i < n; ++i) {
                const WheelDef& wd = def.wheels[size_t(i)];
                const bool front = wd.position.z > middle;
                if (wd.position.x * err < 0 && front == spinsOut) extraBrake[i] = minf(std::fabs(err) - 0.08f, 1.0f) * 1.5f * unit(as.stability) * def.brakeTorque;
            }
            state_.stability = true;
        }
    }
    if (as.drift > 0 && grounded && speed > 4 && !skid && !bike) {
        const float ask = used_.steer * as.driftAngle, a = state_.driftAngle;
        const bool wants = std::fabs(a) > 0.12f || hand > 0.1f;
        if (wants) {
            // turn with the velocity, plus what brings the nose to the angle asked for
            Vec3 side;
            for (int i = 0; i < n; ++i) if (wheels_[i].grounded) side += contact_[i].f * wheels_[i].forceLong + contact_[i].s * wheels_[i].forceSide;
            const float bend = dot(cross(rel, side), up) / maxf(v * v, 4.0f) * c_.invMass;
            const float target = clampf(bend + 3.0f * (a - ask), -3.0f, 3.0f), most = 0.5f * grip * c_.mass * gAbs * base;
            T += yawAxis * clampf(unit(as.drift) * 6 * yawI * (target - yaw), -most * unit(as.drift), most * unit(as.drift));
        }
    }
    // No wheel on the ground is no jump when it floats: there the gas must not turn the car over its nose. It is kept level, as in
    // the air, and against the wheels: turning in the water at full gas, they turn the car the other way round.
    const float dry = 1 - unit(5 * used_.afloat);
    // Also with a wheel or two on the bottom and the others off it: on a bank the driven ones would stand it on its tail.
    const float loose = anyNear ? (1 - dry) * (1 - float(state_.wheelsOnGround) / float(std::max(n, 1))) : 1.0f;
    if (loose > 0) {
        const float ctl = anyNear ? 0.0f : maxf(as.airControl, 0.0f) * dry, level = maxf(as.airLevel, 0.0f);
        const Vec3 ask = (left * used_.pitch + fwd * used_.roll - up * used_.yaw) * (3.0f * ctl) + cross(up, sky) * (2.0f * level * (1 - maxf(std::fabs(used_.pitch), std::fabs(used_.roll)) * minf(ctl, 1.0f)));
        const float k = 4 * minf(ctl * maxf(maxf(std::fabs(used_.pitch), std::fabs(used_.roll)), std::fabs(used_.yaw)) + level, 2.0f);
        if (k > 0) {
            Vec3 a = (ask - c_.w) * k;
            const Sym3 I = inverse(c_.invI);
            T += mul(I, a) * (loose * (1 + 3 * unit(used_.afloat)));   // the water in it and around it turns with it
        }
        F += c_.g * (c_.mass * (anyNear ? 0.0f : maxf(as.airGravity, 0.0f) * dry));
    }
    // on its side or roof, slow, for a while: roll back
    const float tilt = dot(up, sky);
    lying_ = tilt < (lying_ > 0.6f ? 0.9f : 0.45f) && v < (lying_ > 0.6f ? 6.0f : 3.0f) && state_.wheelsOnGround * 2 <= n && as.selfRight > 0 ? lying_ + dt : 0;
    const bool rolling = lying_ > 0.6f;
    if (rolling) {
        Vec3 way = cross(up, sky);
        float about = dot(way, fwd);
        if (tilt < 0 && std::fabs(about) < 0.35f) about = about < 0 ? -0.35f : 0.35f;  // flat on the roof: any side will do
        const float ask = clampf(3.0f * about, -2.5f, 2.5f) + sign(about) * 0.05f;
        const float most = 2.5f * c_.mass * maxf(gAbs, 1.0f) * maxf(def.chassis.half.x, 0.3f) * as.selfRight;
        const float now = dot(c_.w, fwd), lift = unit(std::fabs(about) * 2) * unit(1.2f - now / ask);
        const float want = rollI * 30 * (ask - now) + sign(ask) * lift * c_.mass * gAbs * 1.4f * maxf(def.chassis.half.x, 0.3f);
        T += fwd * clampf(want, -most, most);
    }
    if (bike && as.balance > 0 && tilt > 0.25f) {
        // the lean that carries the turn, held by an invisible rider
        float want = anyNear ? det::atan2(-dot(c_.w, sky) * speed, maxf(gAbs, 1.0f)) : 0.0f;
        const float lean = det::atan2(dot(cross(sky, up), fwd), tilt);  // to the right positive
        const Vec3 rock = c_.w - sky * dot(c_.w, sky);  // without the turning of the road
        const float rate = dot(rock, fwd);
        const float low = -dot(c_.toFrame, up);
        // a round tyre stands on its shoulder in a turn, so it has to lean a little more
        float round = 0;
        for (int i = 0; i < n; ++i) round += 0.5f * maxf(def.wheels[size_t(i)].width, 0.0f) / float(n);
        want = clampf(want + round / maxf(low - round, 0.1f) * det::sin(want), -as.maxLean, as.maxLean);
        // It turns about the line on the road, not about the centre of mass: a push that goes along
        // keeps the tyres out of it. Over a whole turn these pushes add up to nothing.
        const float a = minf(as.balance, 1.0f) * clampf(40 * (want - lean) - 11 * rate, -18.0f, 18.0f);
        T += fwd * (rollI * a);
        if (anyNear) F -= normalize(left - sky * dot(left, sky)) * (c_.mass * low * a);
        // no somersaults: gas and brake give way when a wheel comes up
        const float pitch = det::atan2(-dot(fwd, sky), length(fwd - sky * dot(fwd, sky)));  // nose down positive
        if (pitch < -0.12f) gas *= clampf(1 - (-pitch - 0.12f) * 8, 0.0f, 1.0f);
        if (pitch > 0.10f) pedal *= clampf(1 - (pitch - 0.10f) * 8, 0.0f, 1.0f);
        T -= left * (minf(as.balance, 1.0f) * 2 * c_.mass * low * low * dot(rock, left));
    }

    // ---- what turns together
    int unitOf[kMaxWheels], units = 0;
    float share[kMaxWheels] = {};
    {
        int name[kMaxWheels];
        const bool lockAll = def.axleDiff.type == DiffType::Locked && def.centerDiff.type == DiffType::Locked;
        for (int i = 0; i < n; ++i) {
            const WheelDef& wd = def.wheels[size_t(i)];
            const bool locked = wd.drive > 0 && def.axleDiff.type == DiffType::Locked;
            const int id = skid ? (wd.position.x > 0 ? 0 : 1) : (locked ? (lockAll ? 1000 : 1001 + wd.axle) : -1 - i);
            int u = 0;
            while (u < units && name[u] != id) ++u;
            if (u == units) name[units++] = id;
            unitOf[i] = u;
            share[u] += shares > 0 ? maxf(wd.drive, 0.0f) / shares : 0.0f;
        }
    }
    // pairs held together by differentials
    struct Pair { int a[kMaxWheels], b[kMaxWheels], na = 0, nb = 0; float preload, lock, part, target = 0; } pair[2 * kMaxWheels];
    int pairs = 0;
    if (skid) {
        if (units == 2) {
            float lo = 1e9f, hi = -1e9f, r = 0;
            for (int i = 0; i < n; ++i) { lo = minf(lo, def.wheels[size_t(i)].position.x); hi = maxf(hi, def.wheels[size_t(i)].position.x); r += def.wheels[size_t(i)].radius / float(n); }
            Pair& p = pair[pairs++];
            const int l = def.wheels[0].position.x > 0 ? unitOf[0] : 1 - unitOf[0];
            p.a[p.na++] = l; p.b[p.nb++] = 1 - l;
            p.preload = def.turnTorque; p.lock = 0; p.part = 0;
            const float turn = minf(def.turnRate, 0.8f * grip * gAbs / maxf(std::fabs(speed), 0.1f));
            p.target = used_.steer * turn * (hi - lo) / maxf(r, 0.05f) * 1.0f;  // the left track faster: to the right
        }
    } else {
        int axles[kMaxWheels], na = 0;
        for (int i = 0; i < n; ++i) if (def.wheels[size_t(i)].drive > 0) { int k = 0; while (k < na && axles[k] != def.wheels[size_t(i)].axle) ++k; if (k == na) axles[na++] = def.wheels[size_t(i)].axle; }
        float part[kMaxWheels] = {};
        for (int k = 0; k < na; ++k) for (int i = 0; i < n; ++i) if (def.wheels[size_t(i)].axle == axles[k]) part[k] += maxf(def.wheels[size_t(i)].drive, 0.0f) / shares;
        if (def.axleDiff.type == DiffType::Limited)
            for (int k = 0; k < na; ++k) {
                Pair& p = pair[pairs];
                for (int i = 0; i < n; ++i) {
                    const WheelDef& wd = def.wheels[size_t(i)];
                    if (wd.axle != axles[k] || !(wd.drive > 0)) continue;
                    if (wd.position.x > 0) p.a[p.na++] = unitOf[i]; else p.b[p.nb++] = unitOf[i];
                }
                p.preload = def.axleDiff.preload; p.lock = def.axleDiff.lock; p.part = part[k];
                if (p.na && p.nb) ++pairs; else p = Pair{};
            }
        if (def.centerDiff.type != DiffType::Open && !(def.axleDiff.type == DiffType::Locked && def.centerDiff.type == DiffType::Locked))
            for (int k = 0; k + 1 < na; ++k) {
                Pair& p = pair[pairs++];
                for (int i = 0; i < n; ++i) {
                    const WheelDef& wd = def.wheels[size_t(i)];
                    if (!(wd.drive > 0)) continue;
                    if (def.axleDiff.type == DiffType::Locked) {  // the axle is one unit: name it once
                        if (wd.axle == axles[k] && !p.na) p.a[p.na++] = unitOf[i];
                        if (wd.axle == axles[k + 1] && !p.nb) p.b[p.nb++] = unitOf[i];
                    } else {
                        if (wd.axle == axles[k]) p.a[p.na++] = unitOf[i];
                        if (wd.axle == axles[k + 1]) p.b[p.nb++] = unitOf[i];
                    }
                }
                const bool locked = def.centerDiff.type == DiffType::Locked;
                p.preload = locked ? 1e9f : def.centerDiff.preload; p.lock = def.centerDiff.lock; p.part = part[k] + part[k + 1];
            }
    }

    const float gearRatio = shares > 0 ? ratioOf(gb, gear_) : 0.0f, most = mostTorque(en);
    const float clutchMost = (gb.clutch > 0 ? gb.clutch : 2 * most) * (1 - used_.clutch);
    const float engineI = maxf(en.inertia, 1e-3f), eff = clampf(gb.efficiency, 0.05f, 1.0f);

    // ---- constants of the wheels
    struct WheelWork { float I, k, cUp, cDown, bs0, bs1, bump, droop, damp, ux, uy, sigma, brake; Vec3 low; } ww[kMaxWheels];
    for (int i = 0; i < n; ++i) {
        const WheelDef& wd = def.wheels[size_t(i)];
        const Contact& c = contact_[i];
        WheelWork& k = ww[i];
        const float r = positive(wd.radius, 0.3f), m = load0_[i] / 9.81f, om = kTurn * positive(wd.hertz, 1.5f);
        k.I = 0.7f * positive(wd.mass, 15.0f) * r * r;
        k.k = m * om * om;
        k.cUp = 2 * maxf(wd.damping, 0.0f) * m * om;
        k.cDown = 2 * maxf(wd.rebound, 0.0f) * m * om;
        k.bump = maxf(wd.bump, 0.01f);
        k.droop = droopOf(wd, 9.81f);
        k.bs0 = 0.6f * k.bump;
        k.bs1 = 8 * k.k / (0.4f * k.bump);
        k.sigma = maxf(wd.tyre.relaxation, 0.02f);
        k.ux = k.sigma * clampf(wd.tyre.peakSlip, 0.01f, 1.0f) / c.soft;
        k.uy = k.sigma * clampf(wd.tyre.peakAngle, 0.01f, 1.0f) / c.soft;
        k.damp = 0.6f * std::sqrt(3 * wd.tyre.grip * load0_[i] * m / k.ux) * c.soft / maxf(load0_[i], 1.0f);  // N*s/m per N of load
        k.brake = pedal * def.brakeTorque * wd.brake + hand * def.handbrakeTorque * wd.handbrake + (hold ? 3 * maxf(def.brakeTorque, def.handbrakeTorque) : 0.0f) + extraBrake[i];
        // side forces act higher up when rollInfluence < 1
        k.low = c.near ? c.r - up * (dot(c.r, up) * (1 - unit(as.rollInfluence))) : Vec3{};
    }

    // ---- small steps
    Vec3 vel = c_.v, w = c_.w, turnedBy, P, L;
    float z[kMaxWheels], N[kMaxWheels] = {}, sumN[kMaxWheels] = {}, sumX[kMaxWheels] = {}, sumY[kMaxWheels] = {}, lastSlip[kMaxWheels] = {}, slipX[kMaxWheels] = {}, slipY[kMaxWheels] = {};
    float hit = 0;
    bool absOn = false;
    for (int i = 0; i < n; ++i) { z[i] = contact_[i].near ? contact_[i].z : -1e3f; push_[i] = {}; }
    float usedTorque = 0;

    // The world moves a body with the speed after each push, so its places are ahead of its speeds by
    // half of one of its sub-steps. Springs that do not know this would damp by themselves.
    const float first = 0.5f * h - c_.ahead;
    for (int sub = 0; sub < steps; ++sub) {
        Vec3 f = F, t = T;
        Vec3 fw[kMaxWheels], sw[kMaxWheels];
        float vx[kMaxWheels], vy[kMaxWheels], grips[kMaxWheels], start[kMaxWheels];
        TyreOut tyre[kMaxWheels];

        // springs
        float mean[kMaxWheels];
        for (int i = 0; i < n; ++i) {
            float sum = 0;
            int num = 0;
            for (int k = 0; k < n; ++k) if (def.wheels[size_t(k)].axle == def.wheels[size_t(i)].axle) { sum += maxf(z[k], -ww[k].droop); ++num; }
            mean[i] = sum / float(num);
        }
        for (int i = 0; i < n; ++i) {
            const Contact& c = contact_[i];
            const WheelWork& k = ww[i];
            N[i] = 0;
            start[i] = spin_[i];
            if (!c.near) continue;
            const Vec3 at = vel + cross(w, c.r) - c.ground;
            const float rate = -dot(at, c.n) / c.upn;  // m/s, the hub goes up against the body
            z[i] += (sub ? h : first) * rate;  // springs are asked half way between two pushes: no artificial damping
            const float turn = dot(turnedBy, c.n);
            fw[i] = c.f + c.s * turn;
            sw[i] = c.s - c.f * turn;
            vx[i] = dot(at, fw[i]);
            vy[i] = dot(at, sw[i]);
            if (z[i] <= -k.droop) continue;
            const float bar = 2 * def.wheels[size_t(i)].antiRoll * k.k;
            float force = load0_[i] + k.k * z[i] + bar * (z[i] - mean[i]), stiff = 0;
            if (z[i] > k.bs0) { const float x = z[i] - k.bs0; force += k.bs1 * x * x; stiff = 2 * k.bs1 * x; }
            const float damper = (rate > 0 ? k.cUp : k.cDown) + h * stiff;
            force += damper * rate / (1 + h * damper / maxf(c.share, 1e-3f));
            if (z[i] > k.bump) force = maxf(force, c.share * (minf(0.2f * (z[i] - k.bump) * invH, 1.0f) + rate) * invH);  // the metal stop
            N[i] = minf(maxf(force, 0.0f) / c.lift, c.most);
            if (N[i] > 0 && !wheels_[i].grounded) hit = maxf(hit, rate);
        }

        // Tyre of wheel i at the spin o: forces on the car and the bent tread after this small step.
        auto feel = [&](int i, float o) {
            TyreOut q;
            if (N[i] <= 0) return q;
            const WheelDef& wd = def.wheels[size_t(i)];
            const Contact& c = contact_[i];
            const WheelWork& k = ww[i];
            const float sx = vx[i] - o * wd.radius, V = maxf(std::fabs(vx[i]), std::fabs(o * wd.radius));
            float sy = vy[i];
            if (wd.tyre.camberThrust > 0) sy += wd.tyre.camberThrust * dot(left, c.n) * V * wd.tyre.peakAngle / (3 * maxf(wd.tyre.grip, 0.1f));
            const float inv = 1.0f / (1 + h * V / k.sigma);
            float bx = (bendX_[i] - h * sx) * inv, by = (bendY_[i] - h * sy) * inv, px = bx / k.ux, py = by / k.uy;
            const float r2 = px * px + py * py;
            float g = 1;
            if (r2 > 1) { const float s = 1.0f / std::sqrt(r2); bx *= s; by *= s; px *= s; py *= s; }
            else { const float r = std::sqrt(r2); g = 3 - 3 * r + r2; }
            // sliding: from the speed of the rubber now, not from the tread, which has forgotten it
            const float iv = 1.0f / (V + 1.0f), nx = sx * iv / clampf(wd.tyre.peakSlip, 0.01f, 1.0f), ny = vy[i] * iv / clampf(wd.tyre.peakAngle, 0.01f, 1.0f);
            q.slip = std::sqrt(nx * nx + ny * ny);
            float most = grips[i];
            if (q.slip > 1) { const float x = (q.slip - 1) / maxf(wd.tyre.falloff, 0.01f), low = clampf(wd.tyre.slide * c.slide, 0.0f, 1.0f); most *= low + (1 - low) / (1 + x * x); }
            const float damp = k.damp * N[i] / (1 + V * V);
            q.fx = most * px * g - damp * sx;
            q.fy = (most * py * g) * wd.tyre.gripSide - damp * vy[i];
            const float l2 = q.fx * q.fx + q.fy * q.fy, cap = most * maxf(1.0f, wd.tyre.gripSide);
            if (l2 > cap * cap) { const float s = cap / std::sqrt(l2); q.fx *= s; q.fy *= s; }
            q.stiff = most * g / k.ux * h * inv + damp;
            q.bx = bx; q.by = by;
            return q;
        };

        // wheels alone, then the drive train ties them together
        float I[kMaxWheels] = {}, om[kMaxWheels] = {}, brake[kMaxWheels] = {}, held[kMaxWheels] = {};
        for (int i = 0; i < n; ++i) {
            const WheelDef& wd = def.wheels[size_t(i)];
            const float r = wd.radius;
            const int u = unitOf[i];
            float iw = ww[i].I, torque = 0, stop = ww[i].brake;
            if (N[i] > 0) {
                const float more = N[i] / load0_[i] - 1;
                grips[i] = N[i] * maxf(wd.tyre.grip, 0.0f) * contact_[i].grip * clampf(1 - wd.tyre.loadSensitivity * more, 0.5f, 1.3f);
                tyre[i] = feel(i, spin_[i]);
                iw += h * r * r * tyre[i].stiff;
                torque = -r * tyre[i].fx;
                if (as.abs > 0 && stop > 0 && !hold && std::fabs(vx[i]) > 2) {
                    // as much as the road can take next to the side force, less when the wheel already slips
                    const float s = tyre[i].fy / maxf(grips[i], 1.0f), room = std::sqrt(maxf(1 - s * s, 0.04f));
                    const float slips = maxf((vx[i] - spin_[i] * r) * sign(vx[i]) / maxf(std::fabs(vx[i]), 1.0f) / wd.tyre.peakSlip, 0.0f);
                    const float cap = grips[i] * r * room * clampf(1 - 2.0f * (slips - 0.8f), 0.2f, 1.0f);
                    const float rest = maxf(stop - hand * def.handbrakeTorque * wd.handbrake, 0.0f);  // the handbrake has no ABS
                    if (rest > cap) { absOn = absOn || rest > 1.05f * cap; stop += (cap - rest) * unit(as.abs); }
                }
                stop += (wd.tyre.rolling + contact_[i].rolling) * N[i] * r;
            }
            stop += used_.wading[i];
            const float next = spin_[i] + h * torque / iw;
            om[u] += next * iw;
            I[u] += iw;
            brake[u] += h * stop;
        }
        for (int u = 0; u < units; ++u) om[u] /= I[u];

        // engine
        const bool open = shift_ > 0 || gear_ == 0 || shares <= 0;
        const float throttle = open && shift_ > 0 ? 0.0f : gas;
        const float full = engine_ < top ? torqueAt(en, engine_) : 0.0f;
        float torque = full * throttle - maxf(en.braking, 0.0f) * (1 - throttle) * engine_ / top;
        if (engine_ > top) torque -= en.braking * 2;
        engine_ += h * torque / engineI;
        if (engine_ < idle) engine_ = minf(idle, engine_ + h * 0.6f * most / engineI);  // the idle control
        usedTorque += full * throttle;
        const float bite = clampf((engine_ - 1.05f * idle) / maxf(0.35f * (top - idle), 1.0f), 0.0f, 1.0f);
        const float carry = open ? 0.0f : h * clutchMost * bite;
        float kc = 1.0f / engineI, jc = 0, jp[2 * kMaxWheels] = {}, kp[2 * kMaxWheels];
        for (int u = 0; u < units; ++u) kc += gearRatio * gearRatio * share[u] * share[u] * eff / I[u];
        for (int k = 0; k < pairs; ++k) {
            const Pair& p = pair[k];
            kp[k] = 0;
            for (int x = 0; x < p.na; ++x) kp[k] += 1.0f / (I[p.a[x]] * float(p.na * p.na));
            for (int x = 0; x < p.nb; ++x) kp[k] += 1.0f / (I[p.b[x]] * float(p.nb * p.nb));
        }
        for (int it = 0; it < 4; ++it) {
            if (carry > 0) {
                float shaft = 0;
                for (int u = 0; u < units; ++u) shaft += share[u] * om[u];
                const float next = clampf(jc + (engine_ - gearRatio * shaft) / kc, -carry, carry), dj = next - jc;
                jc = next;
                engine_ -= dj / engineI;
                for (int u = 0; u < units; ++u) om[u] += dj * gearRatio * share[u] * eff / I[u];
            }
            for (int k = 0; k < pairs; ++k) {
                const Pair& p = pair[k];
                float ra = 0, rb = 0;
                for (int x = 0; x < p.na; ++x) ra += om[p.a[x]] / float(p.na);
                for (int x = 0; x < p.nb; ++x) rb += om[p.b[x]] / float(p.nb);
                const float cap = h * p.preload + p.lock * std::fabs(jc * gearRatio) * p.part;
                const float next = clampf(jp[k] - (ra - rb - p.target) / kp[k], -cap, cap), dj = next - jp[k];
                jp[k] = next;
                for (int x = 0; x < p.na; ++x) om[p.a[x]] += dj / float(p.na) / I[p.a[x]];
                for (int x = 0; x < p.nb; ++x) om[p.b[x]] -= dj / float(p.nb) / I[p.b[x]];
            }
            for (int u = 0; u < units; ++u) {
                const float next = clampf(held[u] - om[u] * I[u], -brake[u], brake[u]);
                om[u] += (next - held[u]) / I[u];
                held[u] = next;
            }
        }
        for (int u = 0; u < units; ++u) if (std::fabs(held[u]) < brake[u]) om[u] = 0;  // the brake holds it
        shift_ = maxf(shift_ - h, 0.0f);

        // the road answers
        for (int i = 0; i < n; ++i) {
            const Contact& c = contact_[i];
            spin_[i] = om[unitOf[i]];
            angle_[i] += h * spin_[i];
            t -= left * (ww[i].I * (spin_[i] - start[i]) * invH);
            if (N[i] <= 0) { bendX_[i] = bendY_[i] = 0; lastSlip[i] = 0; continue; }
            const TyreOut q = feel(i, spin_[i]);
            bendX_[i] = q.bx; bendY_[i] = q.by;
            const Vec3 along = fw[i] * q.fx, side = sw[i] * q.fy, load = c.push * N[i];
            f += along + side + load;
            t += cross(c.r, along + load) + cross(ww[i].low, side);
            push_[i] -= (along + side + load) * (h / dt);
            sumN[i] += N[i]; sumX[i] += q.fx; sumY[i] += q.fy;
            lastSlip[i] = q.slip; slipX[i] = vx[i] - spin_[i] * def.wheels[size_t(i)].radius; slipY[i] = vy[i];
        }
        P += f * h;
        L += t * h;
        vel += (f * c_.invMass + c_.g) * h;
        w += mul(c_.invI, t) * h;
        turnedBy += w * h;
    }

    // ---- what to tell
    const float part = 1.0f / float(steps);
    int down = 0;
    for (int i = 0; i < n; ++i) {
        const WheelDef& wd = def.wheels[size_t(i)];
        WheelState& s = wheels_[i];
        while (angle_[i] > kTurn) angle_[i] -= kTurn * std::floor(angle_[i] / kTurn);
        if (angle_[i] < 0) angle_[i] -= kTurn * std::floor(angle_[i] / kTurn);
        s.grounded = sumN[i] > 0;
        down += s.grounded;
        s.load = sumN[i] * part;
        footing_[i] = {contact_[i].near && contact_[i].give > 0 ? s.body : -1, contact_[i].away, contact_[i].give, s.load * dt};
        s.forceLong = sumX[i] * part; s.forceSide = sumY[i] * part;
        s.spin = spin_[i]; s.angle = angle_[i];
        s.travel = clampf(contact_[i].near ? contact_[i].z : -ww[i].droop, -ww[i].droop, ww[i].bump);
        s.compression = (s.travel + ww[i].droop) / (ww[i].droop + ww[i].bump);
        s.slip = s.slipRatio = s.slipAngle = s.slipSpeed = s.skid = 0;
        if (!s.grounded) continue;
        const float V = maxf(std::fabs(slipX[i] + spin_[i] * wd.radius), std::fabs(spin_[i] * wd.radius)) + 0.1f;
        s.slip = lastSlip[i];
        s.slipRatio = -slipX[i] / V;
        s.slipAngle = det::atan2(slipY[i], V);
        s.slipSpeed = std::sqrt(slipX[i] * slipX[i] + slipY[i] * slipY[i]);
        s.skid = unit((s.slip - 0.9f) * 0.6f) * unit(s.slipSpeed * 0.5f) * unit(s.load / load0_[i] * 2);
    }
    state_.landing = down > 0 && state_.airTime > 0.1f ? hit : 0;
    state_.wheelsOnGround = down;
    state_.airTime = down ? 0 : state_.airTime + dt;
    state_.rpm = engine_ / kRpm;
    state_.gear = gear_;
    state_.shifting = shift_ > 0 || shifted;
    state_.throttle = gas;
    state_.engineLoad = clampf(usedTorque * part / maxf(torqueAt(en, engine_), 1.0f), 0.0f, 1.0f);
    state_.nitro = nitro_;
    state_.airShare = c_.share;
    state_.abs = absOn;
    state_.force = P * (1 / dt);
    state_.torque = L * (1 / dt);
    if (!finite(state_.force) || !finite(state_.torque)) { state_.force = state_.torque = {}; reset(); }
    // calm: nobody asks for anything, so the world may put the car to sleep
    idle_ = gas <= 0 && lengthSq(c_.v) + lengthSq(c_.w) < 1e-4f && !state_.nitroOn && !rolling && down > 0 && !(skid && std::fabs(used_.steer) > 0.01f);
}

void Vehicle::apply(World& w) {
    World::Data& d = w.data();
    if (!d.valid(body_)) return;
    if (wake_) w.wake(body_);
    Body& b = d.bodies[size_t(slotOf(body_))];
    b.air = {}; b.airShare = 0;  // used up: no old wind if the air goes away
    b.ownDrag = maxf(def.aero.drag, 0.0f);
    const bool calm = !live_ || (idle_ && b.sleepTime > 0);
    if (live_) {
        if (!idle_) d.wakeBody(slotOf(body_));  // starts the clock of sleeping anew
        Body& c = d.bodies[size_t(slotOf(body_))];
        c.force += state_.force;
        c.torque += state_.torque;
    }
    // the ground gets the opposite, also from a car that sleeps on something that does not
    for (int i = 0; i < count_; ++i) {
        const WheelState& s = wheels_[i];
        if (!s.grounded || !contact_[i].moves || !d.valid(s.body)) continue;
        Body& g = d.bodies[size_t(slotOf(s.body))];
        if (g.type != BodyType::Dynamic || (g.awake < 0 && calm)) continue;
        if (!calm) d.wakeBody(slotOf(s.body));
        Body& a = d.bodies[size_t(slotOf(s.body))];
        a.force += push_[i];
        a.torque += cross(between(a.x, s.point), push_[i]);
    }
}

// ---------------------------------------------------------------- read-outs

Transform Vehicle::wheelLocal(int i) const {
    if (i < 0 || i >= count_) return {};
    const WheelState& s = wheels_[i];
    const Vec3 p = def.wheels[size_t(i)].position + Vec3{0, s.travel, 0};
    return {p, axisAngle({0, 1, 0}, s.steer) * axisAngle({1, 0, 0}, s.angle)};
}
void Vehicle::wheelPose(const World& w, int i, DVec3& position, Quat& rotation) const {
    const Transform t = wheelLocal(i);
    const Quat q = w.rotation(body_);
    position = moved(w.worldPosition(body_), rotate(q, t.p));
    rotation = normalize(q * t.q);
}

uint64_t Vehicle::stateHash() const {
    StateHash h;
    h.i32(count_); h.i32(gear_);
    for (float x : {engine_, steer_, shift_, sinceShift_, limiter_, lying_, nitro_, cut_, state_.airTime, state_.speed, state_.driftAngle}) h.f32(x);
    for (Vec3 x : {state_.force, state_.torque}) { h.f32(x.x); h.f32(x.y); h.f32(x.z); }
    for (int i = 0; i < count_; ++i) {
        for (float x : {bendX_[i], bendY_[i], spin_[i], angle_[i], wheels_[i].load, wheels_[i].forceLong, wheels_[i].forceSide, wheels_[i].slip, wheels_[i].travel, wheels_[i].steer}) h.f32(x);
        h.u8(wheels_[i].grounded); h.i32(wheels_[i].body);
        if (footing_[i].body >= 0) for (float x : {footing_[i].away, footing_[i].give, footing_[i].load}) h.f32(x);
    }
    return h.value();
}

VehicleStats updateVehicles(World& w, Vehicle* vehicles, int count, float dt, Jobs* jobs) {
    const auto t0 = std::chrono::steady_clock::now();
    VehicleStats s;
    if (!vehicles || count <= 0) return s;
    if (jobs) jobs->range(count, 2, [&](int b, int e, int) { for (int i = b; i < e; ++i) vehicles[i].prepare(w, dt); });
    else for (int i = 0; i < count; ++i) vehicles[i].prepare(w, dt);
    for (int i = 0; i < count; ++i) { vehicles[i].apply(w); s.asleep += vehicles[i].state().asleep; }
    s.vehicles = count;
    s.ms = std::chrono::duration<float, std::milli>(std::chrono::steady_clock::now() - t0).count();
    return s;
}

// ---------------------------------------------------------------- presets

namespace {
void fourWheels(VehicleDef& d, float halfTrack, float front, float rear, float radius) {
    d.wheels.assign(4, WheelDef{});
    for (int i = 0; i < 4; ++i) {
        WheelDef& w = d.wheels[size_t(i)];
        w.position = {i & 1 ? -halfTrack : halfTrack, radius, i < 2 ? front : rear};
        w.radius = radius;
        w.axle = i / 2;
        w.steer = i < 2 ? 1.0f : 0.0f;
        w.brake = i < 2 ? 1.0f : 0.7f;
        w.handbrake = i < 2 ? 0.0f : 1.0f;
        w.drive = i < 2 ? 0.0f : 1.0f;
    }
}
template <int N> void curve(EngineDef& e, const float (&rpm)[N], const float (&nm)[N]) {
    e.points = N;
    for (int i = 0; i < N; ++i) { e.rpm[i] = rpm[i]; e.torque[i] = nm[i]; }
}
template <int N> void gears(GearboxDef& g, const float (&r)[N]) {
    g.gears = N;
    for (int i = 0; i < N; ++i) g.ratio[i] = r[i];
}
}  // namespace

VehicleDef vehiclePreset(VehiclePreset p) {
    VehicleDef d;
    AssistDef& a = d.assist;
    switch (p) {
        case VehiclePreset::Arcade:
            d.chassis.mass = 1250;
            d.chassis.centerOfMass = {0, 0.36f, 0.05f};
            fourWheels(d, 0.82f, 1.35f, -1.35f, 0.34f);
            for (WheelDef& w : d.wheels) {
                w.hertz = 2.2f; w.damping = 0.5f; w.rebound = 0.7f; w.bump = 0.13f;
                w.tyre.grip = 1.6f; w.tyre.slide = 0.88f; w.tyre.peakAngle = 0.15f; w.tyre.loadSensitivity = 0.05f;
            }
            d.wheels[0].drive = d.wheels[1].drive = 0.5f;
            curve(d.engine, {1000, 2500, 4500, 6000, 7200, 8000}, {380, 470, 520, 510, 450, 380});
            d.engine.maxRpm = 8000; d.engine.inertia = 0.1f;
            d.gearbox.upRpm = 7400; d.gearbox.downRpm = 3600; d.gearbox.shiftTime = 0.08f; d.gearbox.final = 3.9f;
            d.centerDiff.lock = 0.4f;
            d.brakeTorque = 3000;
            d.aero.liftFront = 0.9f; d.aero.liftRear = 1.1f;
            a.traction = 0.8f; a.stability = 0.6f; a.counterSteer = 0.4f; a.rollInfluence = 0.3f; a.steerSpeed = 4;
            a.airControl = 1; a.airLevel = 0.6f; a.airGravity = 0.3f; a.nitroForce = 7000;
            break;
        case VehiclePreset::Drift:
            d.chassis.mass = 1250;
            d.chassis.centerOfMass = {0, 0.42f, 0.05f};
            fourWheels(d, 0.8f, 1.3f, -1.3f, 0.33f);
            for (WheelDef& w : d.wheels) { w.hertz = 2.0f; w.damping = 0.5f; w.rebound = 0.65f; w.tyre.grip = 1.15f; w.tyre.slide = 0.85f; }
            for (int i = 2; i < 4; ++i) { d.wheels[size_t(i)].tyre.grip = 1.05f; d.wheels[size_t(i)].tyre.slide = 0.88f; }
            // soft at first, strong at the peak: runs straight at any speed and still turns in hard
            d.wheels[0].tyre.peakAngle = d.wheels[1].tyre.peakAngle = 0.2f;
            curve(d.engine, {1000, 2500, 4500, 6000, 7000, 7600}, {350, 460, 520, 500, 450, 380});
            d.engine.maxRpm = 7600;
            d.gearbox.upRpm = 7000; d.gearbox.downRpm = 3000; d.gearbox.shiftTime = 0.1f;
            d.axleDiff.type = DiffType::Locked;
            d.maxSteer = 0.95f; d.ackermann = 0.3f;
            a.traction = 0; a.stability = 0; a.steerLimit = 0.4f; a.counterSteer = 0.9f; a.steerSpeed = 5;
            a.drift = 0.7f; a.driftAngle = 0.75f; a.rollInfluence = 0.5f;
            break;
        case VehiclePreset::Rally:
            d.chassis.mass = 1300;
            d.chassis.offset.y = 0.62f; d.chassis.cabinOffset.y = 1.17f;
            d.chassis.centerOfMass = {0, 0.48f, 0.05f};
            fourWheels(d, 0.8f, 1.28f, -1.28f, 0.33f);
            for (WheelDef& w : d.wheels) { w.hertz = 1.7f; w.damping = 0.5f; w.rebound = 0.7f; w.bump = 0.22f; w.drive = 1; w.tyre.grip = 1.15f; w.tyre.slide = 0.92f; w.tyre.peakAngle = 0.18f; w.tyre.peakSlip = 0.13f; }
            curve(d.engine, {1500, 2500, 3500, 5000, 6200, 7200}, {260, 420, 480, 440, 380, 300});
            d.engine.maxRpm = 7200;
            d.gearbox.final = 4.3f; d.gearbox.upRpm = 6600; d.gearbox.shiftTime = 0.08f;
            d.axleDiff.lock = 0.5f; d.centerDiff.lock = 0.5f;
            a.traction = 0.2f; a.stability = 0.2f; a.counterSteer = 0.6f; a.drift = 0.25f; a.driftAngle = 0.5f; a.airLevel = 0.5f;
            break;
        case VehiclePreset::Truck: {
            d.chassis.mass = 12000;
            d.chassis.half = {1.2f, 0.3f, 3.5f}; d.chassis.offset = {0, 0.95f, 0};
            d.chassis.cabinHalf = {1.15f, 0.9f, 0.95f}; d.chassis.cabinOffset = {0, 2.1f, 2.5f};
            d.chassis.centerOfMass = {0, 1.0f, 0.3f};
            const float place[3] = {2.5f, -1.4f, -2.7f};
            for (int i = 0; i < 6; ++i) {
                WheelDef w;
                w.radius = 0.5f; w.width = i < 2 ? 0.32f : 0.6f; w.mass = i < 2 ? 80.0f : 160.0f; w.axle = i / 2;
                w.position = {i & 1 ? -1.0f : 1.0f, 0.5f, place[i / 2]};
                w.steer = i < 2 ? 1.0f : 0.0f; w.drive = i < 2 ? 0.0f : 1.0f; w.handbrake = w.drive;
                w.hertz = 1.6f; w.damping = 0.45f; w.rebound = 0.6f; w.bump = 0.16f; w.antiRoll = 1;
                w.tyre.grip = 0.85f; w.tyre.slide = 0.8f; w.tyre.peakAngle = 0.17f; w.tyre.relaxation = 0.4f; w.tyre.rolling = 0.007f;
                d.wheels.push_back(w);
            }
            curve(d.engine, {600, 1000, 1400, 1800, 2100, 2400}, {1500, 2200, 2200, 1900, 1500, 900});
            d.engine.idleRpm = 600; d.engine.maxRpm = 2400; d.engine.inertia = 2.5f; d.engine.braking = 700;
            gears(d.gearbox, {11.0f, 7.6f, 5.3f, 3.7f, 2.6f, 1.8f, 1.27f, 1.0f});
            d.gearbox.reverse = 10; d.gearbox.final = 3.4f; d.gearbox.upRpm = 1950; d.gearbox.downRpm = 1050; d.gearbox.shiftTime = 0.3f;
            d.axleDiff.preload = 500; d.centerDiff.preload = 500; d.centerDiff.type = DiffType::Locked;
            d.maxSteer = 0.7f; d.brakeTorque = 14000; d.handbrakeTorque = 18000;
            d.aero.drag = 5; d.aero.liftFront = d.aero.liftRear = 0;
            a.rollInfluence = 0.6f; a.steerSpeed = 1.5f; a.counterSteer = 0.2f; a.airControl = 0.2f;
            break;
        }
        case VehiclePreset::Realistic:
            d.chassis.mass = 1400;
            d.chassis.centerOfMass = {0, 0.5f, 0.1f};
            fourWheels(d, 0.77f, 1.35f, -1.35f, 0.32f);
            for (WheelDef& w : d.wheels) { w.hertz = 1.5f; w.damping = 0.3f; w.rebound = 0.45f; w.bump = 0.1f; w.tyre.grip = 1.05f; w.tyre.slide = 0.75f; w.tyre.peakAngle = 0.13f; w.tyre.loadSensitivity = 0.12f; w.tyre.relaxation = 0.35f; }
            a.stability = 0.4f; a.traction = 0.5f; a.steerLimit = 0.7f; a.counterSteer = 0; a.steerSpeed = 2;
            a.rollInfluence = 1; a.airControl = a.airLevel = a.selfRight = 0;
            break;
        case VehiclePreset::Tank: {
            d.kind = VehicleKind::Skid;
            d.chassis.mass = 20000;
            d.chassis.half = {1.1f, 0.4f, 2.7f}; d.chassis.offset = {0, 0.95f, 0};
            d.chassis.cabinHalf = {0.9f, 0.35f, 1.1f}; d.chassis.cabinOffset = {0, 1.7f, 0};
            d.chassis.centerOfMass = {0, 0.9f, 0};
            for (int i = 0; i < 10; ++i) {
                WheelDef w;
                w.radius = 0.36f; w.width = 0.45f; w.mass = 200; w.axle = i / 2;
                w.position = {i & 1 ? -1.3f : 1.3f, 0.36f, 2.0f - float(i / 2)};
                w.drive = 1; w.handbrake = 1; w.antiRoll = 0;
                w.hertz = 1.6f; w.damping = 0.4f; w.rebound = 0.6f; w.bump = 0.25f;
                w.tyre.grip = 0.9f; w.tyre.gripSide = 0.7f; w.tyre.slide = 0.9f; w.tyre.peakAngle = 0.25f; w.tyre.rolling = 0.03f; w.tyre.loadSensitivity = 0;
                d.wheels.push_back(w);
            }
            curve(d.engine, {600, 1000, 1500, 2000, 2400, 2600}, {2200, 3000, 3200, 2900, 2500, 2000});
            d.engine.idleRpm = 600; d.engine.maxRpm = 2600; d.engine.inertia = 4; d.engine.braking = 900;
            gears(d.gearbox, {5.0f, 3.2f, 2.1f, 1.4f, 1.0f});
            d.gearbox.reverse = 5; d.gearbox.final = 4.5f; d.gearbox.upRpm = 2300; d.gearbox.downRpm = 1200; d.gearbox.shiftTime = 0.25f;
            d.brakeTorque = 8000; d.handbrakeTorque = 8000; d.turnTorque = 120000; d.turnRate = 0.9f;
            d.aero.drag = 5; d.aero.liftFront = d.aero.liftRear = 0;
            a.rollInfluence = 0.7f; a.airControl = a.airLevel = 0;
            break;
        }
        case VehiclePreset::Motorcycle:
            d.kind = VehicleKind::Motorcycle;
            d.chassis.mass = 280;  // with the rider
            d.chassis.half = {0.16f, 0.28f, 0.7f}; d.chassis.offset = {0, 0.65f, 0};
            d.chassis.cabinHalf = {0.2f, 0.3f, 0.25f}; d.chassis.cabinOffset = {0, 1.2f, -0.1f};
            d.chassis.centerOfMass = {0, 0.62f, 0};
            for (int i = 0; i < 2; ++i) {
                WheelDef w;
                w.radius = 0.31f; w.width = 0.15f; w.mass = 12; w.axle = i;
                w.position = {0, 0.31f, i ? -0.72f : 0.72f};
                w.steer = i ? 0.0f : 1.0f; w.drive = i ? 1.0f : 0.0f; w.brake = i ? 0.4f : 1.0f; w.handbrake = w.drive;
                w.hertz = 2.2f; w.damping = 0.4f; w.rebound = 0.6f; w.bump = 0.12f; w.antiRoll = 0;
                w.tyre.grip = 1.3f; w.tyre.slide = 0.85f; w.tyre.camberThrust = 1; w.tyre.loadSensitivity = 0.04f; w.tyre.relaxation = 0.18f;
                d.wheels.push_back(w);
            }
            curve(d.engine, {1500, 4000, 7000, 9500, 11500, 12500}, {60, 85, 100, 105, 95, 75});
            d.engine.idleRpm = 1300; d.engine.maxRpm = 12500; d.engine.inertia = 0.02f; d.engine.braking = 18;
            gears(d.gearbox, {2.6f, 2.0f, 1.65f, 1.42f, 1.27f, 1.15f});
            d.gearbox.final = 4.6f; d.gearbox.upRpm = 11500; d.gearbox.downRpm = 5500; d.gearbox.shiftTime = 0.06f;
            d.maxSteer = 0.55f; d.ackermann = 0; d.brakeTorque = 750; d.handbrakeTorque = 400;
            d.aero.drag = 0.4f; d.aero.liftFront = d.aero.liftRear = 0;
            a.balance = 1; a.stability = 0; a.traction = 0.9f; a.counterSteer = 0; a.rollInfluence = 1; a.steerSpeed = 3;
            break;
    }
    return d;
}

AeroDef yawAero(VehiclePreset p) {
    AeroDef a = vehiclePreset(p).aero;
    if (p == VehiclePreset::Tank || p == VehiclePreset::Motorcycle) return a;
    // Side: DrivAer (2.2 m^2). Point: tuned, between DrivAer 0.40 and the NASA cars 0.15..0.21 wheelbases.
    a.side = 2.2f; a.sidePoint = 0.25f; a.sideHeight = 0.5f;
    a.towDrag = 1.0f; a.dirtyFront = 1.4f;  // fitted: 1:10 vans in file, F1 2019 as reported
    if (p == VehiclePreset::Truck) { a.side = 8; a.sidePoint = 0.1f; a.sideHeight = 1.4f; }  // tuned; a high flat side
    return a;
}

void Vehicle::registerProperties(PropertyRegistry& reg, const std::string& prefix) {
    using O = PropOrigin;
    auto number = [&](const char* name, float* field, const char* units, double lo, double hi, const char* text) { reg.addFloat(prefix + name, field, units, lo, hi, text, O::Tuned); };
    // one number for the same field of all wheels of the front or the rear half
    auto both = [&](const char* name, float WheelDef::*field, const char* units, double lo, double hi, const char* text) {
        for (int rear = 0; rear < 2; ++rear) {
            Property p;
            p.path = prefix + (rear ? "rear/" : "front/") + name; p.units = units; p.min = lo; p.max = hi; p.description = text; p.origin = O::Tuned;
            p.get = [this, field, rear] { for (const WheelDef& w : def.wheels) if ((w.position.z < 0) == (rear == 1)) return double(w.*field); return 0.0; };
            p.set = [this, field, rear](double v) { for (WheelDef& w : def.wheels) if ((w.position.z < 0) == (rear == 1)) w.*field = float(v); };
            p.def = p.get();
            reg.add(std::move(p));
        }
    };
    auto tyres = [&](const char* name, float TyreDef::*field, const char* units, double lo, double hi, const char* text) {
        for (int rear = 0; rear < 2; ++rear) {
            Property p;
            p.path = prefix + (rear ? "rear/" : "front/") + name; p.units = units; p.min = lo; p.max = hi; p.description = text; p.origin = O::Tuned;
            p.get = [this, field, rear] { for (const WheelDef& w : def.wheels) if ((w.position.z < 0) == (rear == 1)) return double(w.tyre.*field); return 0.0; };
            p.set = [this, field, rear](double v) { for (WheelDef& w : def.wheels) if ((w.position.z < 0) == (rear == 1)) w.tyre.*field = float(v); };
            p.def = p.get();
            reg.add(std::move(p));
        }
    };
    both("hertz", &WheelDef::hertz, "Hz", 0.3, 10, "Suspension: natural frequency of the body");
    both("damping", &WheelDef::damping, "1", 0, 3, "Damping ratio when the wheel goes up");
    both("rebound", &WheelDef::rebound, "1", 0, 3, "Damping ratio when the wheel goes down");
    both("bump", &WheelDef::bump, "m", 0.01, 1, "Way up from the place at rest");
    both("antiRoll", &WheelDef::antiRoll, "1", 0, 10, "Anti-roll bar against the spring");
    both("drive", &WheelDef::drive, "1", 0, 10, "Share of the drive torque");
    tyres("grip", &TyreDef::grip, "1", 0, 5, "Peak friction coefficient");
    tyres("slide", &TyreDef::slide, "1", 0, 1, "Share of the grip left when sliding");
    tyres("peakSlip", &TyreDef::peakSlip, "1", 0.01, 1, "Slip ratio with the most grip");
    tyres("peakAngle", &TyreDef::peakAngle, "1", 0.01, 1, "Tangent of the slip angle with the most grip");
    number("maxSteer", &def.maxSteer, "rad", 0, 1.3, "Full lock");
    number("brakeTorque", &def.brakeTorque, "N*m", 0, 1e6, "Per wheel at full pedal");
    number("handbrakeTorque", &def.handbrakeTorque, "N*m", 0, 1e6, "Per wheel at full handbrake");
    number("engineBraking", &def.engine.braking, "N*m", 0, 1e5, "With the throttle closed, at the highest speed of the engine");
    number("finalDrive", &def.gearbox.final, "1", 0.1, 50, "More: faster start, lower top speed");
    number("drag", &def.aero.drag, "m^2", 0, 50, "Cd * A");
    number("liftFront", &def.aero.liftFront, "m^2", -10, 20, "Downforce at the front");
    number("liftRear", &def.aero.liftRear, "m^2", -10, 20, "Downforce at the rear");
    number("side", &def.aero.side, "m^2", 0, 100, "Cy * A at 90 deg yaw; 0: no side force");
    number("sidePoint", &def.aero.sidePoint, "1", -1, 1, "Where the side force acts, wheelbases ahead of the middle");
    number("sideHeight", &def.aero.sideHeight, "m", -2, 5, "Height of the point of the side force");
    number("towDrag", &def.aero.towDrag, "1", 0, 5, "Drag lost in a slipstream, per share of wake");
    number("dirtyFront", &def.aero.dirtyFront, "1", 0, 5, "Front downforce lost in a slipstream, per share of wake");
    AssistDef& a = def.assist;
    number("abs", &a.abs, "1", 0, 1, "Keeps braked wheels turning");
    number("traction", &a.traction, "1", 0, 1, "Less gas when the driven wheels spin");
    number("stability", &a.stability, "1", 0, 1, "Brakes single wheels against spinning out");
    number("steerLimit", &a.steerLimit, "1", 0, 1, "No more angle than the tyres can use");
    number("counterSteer", &a.counterSteer, "1", 0, 1, "The front wheels follow a slide");
    number("steerSpeed", &a.steerSpeed, "1/s", 0.1, 50, "Full locks per second");
    number("rollInfluence", &a.rollInfluence, "1", 0, 1, "0: side forces cannot tip the car over");
    number("drift", &a.drift, "1", 0, 1, "Arcade: holds the angle of a slide");
    number("driftAngle", &a.driftAngle, "rad", 0, 1.5, "Arcade: at full stick");
    number("airControl", &a.airControl, "1", 0, 5, "Arcade: turning in the air");
    number("airLevel", &a.airLevel, "1", 0, 5, "Arcade: lands on its wheels");
    number("airGravity", &a.airGravity, "1", 0, 5, "Arcade: more gravity in the air");
    number("selfRight", &a.selfRight, "1", 0, 2, "Arcade: rolls back from the roof");
    number("nitroForce", &a.nitroForce, "N", 0, 1e6, "Arcade: push of the nitro");
    number("balance", &a.balance, "1", 0, 1, "Motorcycle: holds the lean");
    auto seen = [&](const char* name, const char* units, const char* text, std::function<double()> g) { reg.addReadOnly(prefix + name, PropType::Float, units, text, std::move(g)); };
    seen("state/speed", "m/s", "Forward speed", [this] { return double(state_.speed); });
    seen("state/rpm", "rpm", "Engine", [this] { return double(state_.rpm); });
    seen("state/gear", "1", "-1 reverse, 0 neutral", [this] { return double(state_.gear); });
}

}  // namespace d3::phys::dim3
