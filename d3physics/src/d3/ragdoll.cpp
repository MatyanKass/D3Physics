// The human body: building it, muscles, pins, hits.
//
// Muscles are motor joints next to the real ones; their target turns with the parent. The solver
// makes a spring of f Hz for the two bodies alone, but on a thigh hangs a whole leg. So the spring
// is made stiffer by the ratio of the inertias, and `hertz` is what one really sees.
// Pins push every part in proportion to its mass, so all of them return at the same rate whatever
// hangs together; the formula uses the state after the step (implicit Euler) and is stable for any
// frequency.
#include "d3/physics/d3/ragdoll.h"

#include <cmath>
#include <cstring>

#include "d3/core/detmath.h"
#include "d3/core/hash.h"
#include "world_impl.h"

namespace d3::phys::dim3 {

namespace {

enum class Form : uint8_t { Box, Capsule };
enum class Link : uint8_t { None, Ball, Hinge };

// Lengths in shares of the height, standing at the origin; the right side is mirrored.
struct Part {
    const char* name;
    int parent;
    float mass;                 // share
    Form form;
    Vec3 at, half;              // middle; half sizes, a capsule stands and has half.x as its radius
    Link link;
    Vec3 joint;                 // where it is joined to the parent
    Vec3 axis;                  // hinge: turns about it; ball: along the bone
    float a, b, c;              // hinge: from a to b rad; ball: cone a, twist from b to c
    Vec3 toward;                // ball: where the bone points in the middle of the cone; zero: as at rest
    float torque;               // N*m of a strong man
};
const Vec3 kUp{0, 1, 0}, kDown{0, -1, 0};
const Part kPart[kBones] = {
    {"pelvis", -1, 0.1117f, Form::Box, {0, 0.545f, 0}, {0.085f, 0.048f, 0.055f}, Link::None, {}, {}, 0, 0, 0, {}, 0},
    {"spine", 0, 0.1633f, Form::Box, {0, 0.645f, 0}, {0.075f, 0.045f, 0.050f}, Link::Ball, {0, 0.595f, 0}, kUp, 0.45f, -0.35f, 0.35f, {0, 1, 0.20f}, 250},
    {"chest", 1, 0.1596f, Form::Box, {0, 0.755f, 0}, {0.090f, 0.062f, 0.060f}, Link::Ball, {0, 0.690f, 0}, kUp, 0.45f, -0.40f, 0.40f, {0, 1, 0.20f}, 220},
    {"head", 2, 0.0694f, Form::Capsule, {0, 0.925f, 0.005f}, {0.052f, 0.023f, 0}, Link::Ball, {0, 0.830f, 0}, kUp, 0.75f, -1.2f, 1.2f, {}, 40},
    {"upper arm L", 2, 0.0271f, Form::Capsule, {0.122f, 0.707f, 0}, {0.027f, 0.066f, 0}, Link::Ball, {0.122f, 0.800f, 0}, kDown, 1.65f, -1.2f, 1.2f, {0.6f, -0.35f, 0.7f}, 90},
    {"lower arm L", 4, 0.0162f, Form::Capsule, {0.122f, 0.541f, 0}, {0.022f, 0.051f, 0}, Link::Hinge, {0.122f, 0.614f, 0}, {-1, 0, 0}, 0, 2.5f, 0, {}, 70},
    {"hand L", 5, 0.0061f, Form::Box, {0.122f, 0.418f, 0}, {0.016f, 0.050f, 0.024f}, Link::Ball, {0.122f, 0.468f, 0}, kDown, 0.9f, -1.0f, 1.0f, {}, 12},
    {"upper arm R", 2, 0.0271f, Form::Capsule, {-0.122f, 0.707f, 0}, {0.027f, 0.066f, 0}, Link::Ball, {-0.122f, 0.800f, 0}, kDown, 1.65f, -1.2f, 1.2f, {-0.6f, -0.35f, 0.7f}, 90},
    {"lower arm R", 7, 0.0162f, Form::Capsule, {-0.122f, 0.541f, 0}, {0.022f, 0.051f, 0}, Link::Hinge, {-0.122f, 0.614f, 0}, {-1, 0, 0}, 0, 2.5f, 0, {}, 70},
    {"hand R", 8, 0.0061f, Form::Box, {-0.122f, 0.418f, 0}, {0.016f, 0.050f, 0.024f}, Link::Ball, {-0.122f, 0.468f, 0}, kDown, 0.9f, -1.0f, 1.0f, {}, 12},
    {"thigh L", 0, 0.1416f, Form::Capsule, {0.052f, 0.3925f, 0}, {0.042f, 0.0805f, 0}, Link::Ball, {0.052f, 0.515f, 0}, kDown, 1.15f, -0.6f, 0.6f, {0.15f, -0.7f, 0.65f}, 220},
    {"shin L", 10, 0.0433f, Form::Capsule, {0.052f, 0.1525f, 0}, {0.030f, 0.0875f, 0}, Link::Hinge, {0.052f, 0.270f, 0}, {1, 0, 0}, 0, 2.4f, 0, {}, 200},
    {"foot L", 11, 0.0137f, Form::Box, {0.052f, 0.0195f, 0.035f}, {0.027f, 0.0195f, 0.076f}, Link::Ball, {0.052f, 0.039f, 0}, kDown, 0.65f, -0.3f, 0.3f, {}, 120},
    {"thigh R", 0, 0.1416f, Form::Capsule, {-0.052f, 0.3925f, 0}, {0.042f, 0.0805f, 0}, Link::Ball, {-0.052f, 0.515f, 0}, kDown, 1.15f, -0.6f, 0.6f, {-0.15f, -0.7f, 0.65f}, 220},
    {"shin R", 13, 0.0433f, Form::Capsule, {-0.052f, 0.1525f, 0}, {0.030f, 0.0875f, 0}, Link::Hinge, {-0.052f, 0.270f, 0}, {1, 0, 0}, 0, 2.4f, 0, {}, 200},
    {"foot R", 14, 0.0137f, Form::Box, {-0.052f, 0.0195f, 0.035f}, {0.027f, 0.0195f, 0.076f}, Link::Ball, {-0.052f, 0.039f, 0}, kDown, 0.65f, -0.3f, 0.3f, {}, 120},
};

bool finite(const DVec3& p) { return std::isfinite(p.x) && std::isfinite(p.y) && std::isfinite(p.z); }
bool finite(Quat q) { return std::isfinite(q.x) && std::isfinite(q.y) && std::isfinite(q.z) && std::isfinite(q.w); }
float good(float v, float lo, float hi, float otherwise) { return std::isfinite(v) ? clampf(v, lo, hi) : otherwise; }
float share(float v) { return good(v, 0, 1, 0); }
Quat unit(Quat q) { const float l = q.x * q.x + q.y * q.y + q.z * q.z + q.w * q.w; return finite(q) && l > 1e-12f && l < 1e12f ? normalize(q) : Quat{}; }

// The shortest turn from a to b, both of length 1.
Quat arc(Vec3 a, Vec3 b) {
    const Vec3 c = cross(a, b);
    const float d = 1 + dot(a, b);
    if (d < 1e-6f) { Vec3 t, u; basis(a, t, u); return {t.x, t.y, t.z, 0}; }
    return normalize(Quat{c.x, c.y, c.z, d});
}
// The turn as axis * angle, at most half a turn.
Vec3 vectorOf(Quat q) {
    const float s = q.w < 0 ? -1.0f : 1.0f;
    const Vec3 v{q.x * s, q.y * s, q.z * s};
    const float l = length(v);
    return l < 1e-6f ? v * 2 : v * (2 * det::atan2(l, q.w * s) / l);
}
Quat fromVector(Vec3 v) { const float l = length(v); return l < 1e-9f ? Quat{} : axisAngle(v * (1 / l), l); }
Quat facingOf(Vec3 f) {
    f.y = 0;
    if (!dim3::finite(f) || lengthSq(f) < 1e-12f) return {};
    f = normalize(f);
    return arc({0, 0, 1}, f).y == 0 && f.z < 0 ? Quat{0, 1, 0, 0} : arc({0, 0, 1}, f);
}
// The middle of its cone, seen from the parent.
Quat middleOf(const Part& p) { return p.link == Link::Ball && lengthSq(p.toward) > 0 ? arc(p.axis, normalize(p.toward)) : Quat{}; }

}  // namespace

RagdollPose mix(const RagdollPose& a, const RagdollPose& b, float t) {
    t = share(t);
    RagdollPose o;
    o.root = {a.root.x + (b.root.x - a.root.x) * double(t), a.root.y + (b.root.y - a.root.y) * double(t), a.root.z + (b.root.z - a.root.z) * double(t)};
    for (int i = 0; i < kBones; ++i) {
        const Quat q = unit(a.bone[i]);
        o.bone[i] = normalize(fromVector(vectorOf(unit(b.bone[i]) * conj(q)) * t) * q);
    }
    return o;
}

int Ragdoll::parent(int bone) { return bone >= 0 && bone < kBones ? kPart[bone].parent : -1; }
const char* Ragdoll::name(int bone) { return bone >= 0 && bone < kBones ? kPart[bone].name : ""; }

// ---------------------------------------------------------------- building

Ragdoll::Ragdoll() {
    for (int i = 0; i < kBones; ++i) {
        muscle[i] = pin[i] = 1;
        body_[i] = joint_[i] = motor_[i] = -1;
        inertia_[i] = slack_[i] = askedTorque_[i] = askedHertz_[i] = 0;
        stiffer_[i] = 1;
    }
}

Ragdoll::Ragdoll(World& w, const RagdollDef& d, const DVec3& feet, Vec3 facing) : Ragdoll() {
    def = d;
    const RagdollDef fresh;
    def.height = size_ = good(d.height, 0.2f, 20, fresh.height);
    def.mass = good(d.mass, 0.1f, 1e5f, fresh.mass);
    const float H = size_;

    // The limits are measured from the pose in which a joint is made, so that is the middle of all
    // cones; then it is put where it belongs.
    RagdollPose middle;
    middle.root = {0, double(kPart[0].at.y * H), 0};
    for (int i = 1; i < kBones; ++i) middle.bone[i] = middle.bone[kPart[i].parent] * middleOf(kPart[i]);

    for (int i = 0; i < kBones; ++i) {
        const Part& p = kPart[i];
        BodyDef b;
        b.position = place(middle, Bone(i));
        b.rotation = middle.bone[i];
        b.friction = good(d.friction, 0, 10, fresh.friction);
        b.linearDamping = good(d.linearDamping, 0, 100, 0);
        b.angularDamping = good(d.angularDamping, 0, 100, 0);
        b.filter = d.filter;
        b.material = d.material;
        body_[i] = p.form == Form::Box ? w.addBox(b, p.half * H) : w.addCapsule(b, p.half.y * H, p.half.x * H);
        w.setMass(body_[i], p.mass * def.mass);
        if (Body* q = w.data().get(body_[i])) q->crew = slotOf(body_[0]);  // a limb that hits something at high speed stops them all, not just itself
    }
    for (int i = 1; i < kBones; ++i) {
        const Part& p = kPart[i];
        JointDef j;
        j.type = p.link == Link::Ball ? JointType::Ball : JointType::Hinge;
        j.bodyA = body_[i];
        j.bodyB = body_[p.parent];
        j.anchorA = moved(place(middle, Bone(i)), rotate(middle.bone[i], (p.joint - p.at) * H));
        j.axis = rotate(middle.bone[i], p.axis);
        if (p.link == Link::Ball) { j.coneAngle = p.a; j.twistLimit = true; j.twistLower = p.b; j.twistUpper = p.c; }
        else { j.limit = true; j.lower = p.a; j.upper = p.b; }
        joint_[i] = w.createJoint(j);
    }

    // A hand of 0.5 kg between a man of 75 kg and the floor is bent far beyond its limit before the solver
    // has seen the load. Small parts are therefore harder to turn than real ones (their mass is right).
    for (int i = 1; i < kBones; ++i) {
        Body* b = w.data().get(body_[i]);
        const Body* p = w.data().get(body_[kPart[i].parent]);
        if (!b || !p) continue;
        const float least = 0.4f * maxf(p->inertia.x, maxf(p->inertia.y, p->inertia.z));
        b->inertia = vmax(b->inertia, {least, least, least});
        b->invI = {1 / b->inertia.x, 1 / b->inertia.y, 1 / b->inertia.z};
    }

    // What hangs on each joint, at rest: about an axis across the bone.
    auto about = [&](int i, Vec3 at) {
        const Body* b = w.data().get(body_[i]);
        const Vec3 r = (kPart[i].at - at) * H;
        return b ? (b->inertia.x + b->inertia.y + b->inertia.z) / 3 + b->mass * lengthSq(r) * (2.0f / 3.0f) : 0.0f;
    };
    for (int i = 1; i < kBones; ++i) {
        float hangs = 0, rest = 0;
        for (int k = 0; k < kBones; ++k) {
            int up = k;
            while (up > i) up = kPart[up].parent;
            (up == i ? hangs : rest) += about(k, kPart[i].joint);
        }
        const Body *a = w.data().get(body_[i]), *b = w.data().get(body_[kPart[i].parent]);
        if (!a || !b || hangs <= 0 || rest <= 0) continue;
        inertia_[i] = 1 / (1 / hangs + 1 / rest);
        const float ia = (a->inertia.x + a->inertia.y + a->inertia.z) / 3, ib = (b->inertia.x + b->inertia.y + b->inertia.z) / 3;
        stiffer_[i] = inertia_[i] * (1 / ia + 1 / ib);
    }
    set(w, rest(finite(feet) ? feet : DVec3{}, facing));
    look(w, 0);
}

void Ragdoll::destroy(World& w) {
    for (int i = 0; i < kBones; ++i) {
        if (w.alive(body_[i])) w.destroyBody(body_[i]);
        body_[i] = joint_[i] = motor_[i] = -1;
    }
}

// ---------------------------------------------------------------- poses

RagdollPose Ragdoll::rest(const DVec3& feet, Vec3 facing) const {
    RagdollPose p;
    p.root = moved(feet, kUp * (kPart[0].at.y * size_));
    const Quat q = facingOf(facing);
    for (Quat& b : p.bone) b = q;
    return p;
}

DVec3 Ragdoll::place(const RagdollPose& p, Bone bone) const {
    Vec3 d;
    for (int i = int(bone); i > 0 && i < kBones; i = kPart[i].parent) {
        const Part& a = kPart[i];
        d += rotate(p.bone[i], (a.at - a.joint) * size_) + rotate(p.bone[a.parent], (a.joint - kPart[a.parent].at) * size_);
    }
    return moved(p.root, d);
}

RagdollPose Ragdoll::pose(const World& w) const {
    RagdollPose p;
    if (w.alive(body_[0])) p.root = w.worldPosition(body_[0]);
    for (int i = 0; i < kBones; ++i) if (w.alive(body_[i])) p.bone[i] = w.rotation(body_[i]);
    return p;
}

void Ragdoll::set(World& w, const RagdollPose& pose, const RagdollPose* before, float dt) {
    if (!finite(pose.root)) return;
    RagdollPose p = pose;
    for (Quat& q : p.bone) q = unit(q);
    const bool moves = before && dt > 0 && std::isfinite(dt) && finite(before->root);
    for (int i = 0; i < kBones; ++i) {
        if (!w.alive(body_[i])) continue;
        const DVec3 at = place(p, Bone(i));
        w.setTransform(body_[i], at, p.bone[i]);
        Vec3 v, turn;
        if (moves) {
            RagdollPose old = *before;
            for (Quat& q : old.bone) q = unit(q);
            v = between(place(old, Bone(i)), at) * (1 / dt);
            turn = vectorOf(p.bone[i] * conj(old.bone[i])) * (1 / dt);
        }
        w.setLinearVelocity(body_[i], v);
        w.setAngularVelocity(body_[i], turn);
    }
    hasLast_ = false;
}

// ---------------------------------------------------------------- following

void Ragdoll::fade(float m, float p, float seconds) {
    muscleGoal_ = share(m);
    pinGoal_ = share(p);
    const float t = good(seconds, 0, 1e6f, 0);
    muscleRate_ = t > 0 ? std::fabs(muscleGoal_ - muscleNow_) / t : 1e9f;
    pinRate_ = t > 0 ? std::fabs(pinGoal_ - pinNow_) / t : 1e9f;
}

void Ragdoll::hit(World& w, Bone bone, Vec3 impulse, const DVec3& point, float slack) {
    const int b = int(bone);
    if (b >= kBones) return;
    slack = share(slack);
    for (int i = 0; i < kBones; ++i) {  // how many joints away
        int x = i, y = b, far = 0;
        while (x != y) { if (x > y) x = kPart[x].parent; else y = kPart[y].parent; ++far; }
        float s = slack;
        for (int k = 0; k < far; ++k) s *= 0.5f;
        slack_[i] = maxf(slack_[i], s);
    }
    if (dim3::finite(impulse) && finite(point) && w.alive(body_[b])) w.applyImpulse(body_[b], impulse, point);
}

void Ragdoll::muscles(World& w, float dt, float all) {
    if (!(all > 0)) {
        for (int i = 1; i < kBones; ++i) {
            if (motor_[i] >= 0) w.destroyJoint(motor_[i]);
            motor_[i] = -1;
        }
        return;
    }
    World::Data& d = w.data();
    const float strong = good(def.strength, 0, 1e6f, 1) * def.mass * size_ / (75.0f * 1.8f);
    const float hertz = good(def.hertz, 0.1f, 60, 5), damping = good(def.damping, 0, 10, 1), omega = 2 * kPi * hertz;
    for (int i = 1; i < kBones; ++i) {
        const Part& p = kPart[i];
        const int a = body_[i], b = body_[p.parent];
        if (!w.alive(a) || !w.alive(b) || !w.jointAlive(joint_[i])) {  // torn off: this limb is gone
            if (motor_[i] >= 0) w.destroyJoint(motor_[i]);
            motor_[i] = joint_[i] = -1;
            continue;
        }
        const Quat parentNow = w.rotation(b);
        if (!w.jointAlive(motor_[i])) {
            JointDef j;
            j.type = JointType::Motor;
            j.bodyA = a; j.bodyB = b;
            j.anchorA = moved(w.worldPosition(a), rotate(w.rotation(a), (p.joint - p.at) * size_));
            j.maxForce = j.maxTorque = 0;
            motor_[i] = w.createJoint(j);
            asked_[i] = {0, 0, 0, 0};
            askedTorque_[i] = -1;
        }
        auto relative = [&](const RagdollPose& q) {
            const Quat r = conj(q.bone[p.parent]) * q.bone[i];
            if (p.link != Link::Hinge) return r;
            const float s = r.w < 0 ? -1.0f : 1.0f;  // only what a hinge can do
            return axisAngle(p.axis, clampf(2 * det::atan2(s * dot({r.x, r.y, r.z}, p.axis), s * r.w), p.a, p.b));
        };
        Quat r = relative(target_);
        if (hasLast_) {
            // A damped spring stays behind a moving target by 2 * damping / omega seconds: ask for more.
            Vec3 lead = vectorOf(r * conj(relative(last_))) * (2 * damping / (omega * dt));
            const float l = length(lead);
            if (l > 0.6f) lead = lead * (0.6f / l);
            r = normalize(fromVector(lead) * r);
        }
        const float torque = p.torque * strong * all * share(muscle[i]) * (1 - slack_[i]);
        Joint& joint = d.joints[size_t(slotOf(motor_[i]))];
        if (torque != askedTorque_[i]) { joint.def.maxTorque = askedTorque_[i] = torque; w.wake(a); }
        const float root = std::sqrt(maxf(stiffer_[i], 1.0f));
        if (joint.def.springHertz != hertz * root || joint.def.springDamping != damping * root) w.setJointSpring(motor_[i], hertz * root, damping * root, 0);
        const Quat& q = asked_[i];
        if (r.x != q.x || r.y != q.y || r.z != q.z || r.w != q.w) {
            asked_[i] = r;
            const Vec3 hangs = (p.joint - kPart[p.parent].at) * size_;
            w.setMotorTarget(motor_[i], moved(w.worldPosition(b), rotate(parentNow, hangs)), parentNow * r);
        }
    }
}

// Tissue: the bones of a joint stop turning against each other. Inner torques, so nothing is slowed as a
// whole. When it lies almost still, the last trembling is taken out, so that it can fall asleep.
void Ragdoll::calm(World& w, float dt) {
    if (!w.isAwake(body_[0])) return;
    World::Data& d = w.data();
    const float rate = good(def.jointFriction, 0, 1e4f, 0) * dt, part = rate / (1 + rate);
    const bool still = calmTime_ > 0.5f && !(muscleNow_ > 0 || pinNow_ > 0);
    for (int i = 1; i < kBones; ++i) {
        if (!w.alive(body_[i]) || !w.alive(body_[kPart[i].parent]) || !w.jointAlive(joint_[i])) continue;
        Body &a = d.bodies[size_t(slotOf(body_[i]))], &b = d.bodies[size_t(slotOf(body_[kPart[i].parent]))];
        if (a.type != BodyType::Dynamic || b.type != BodyType::Dynamic) continue;
        const float ia = minf(a.inertia.x, minf(a.inertia.y, a.inertia.z)), ib = minf(b.inertia.x, minf(b.inertia.y, b.inertia.z));
        const Vec3 T = (b.w - a.w) * (part * ia * ib / ((ia + ib) * dt));
        if (!dim3::finite(T)) continue;
        a.torque += T;
        b.torque -= T;
    }
    // What lies on edges may tremble on for ever in a tiny circle of contacts and joint limits.
    const float wait = good(def.sleepAfter, 0, 1e9f, 0);
    if (still && wait > 0 && calmTime_ > wait) {
        bool alone = true;  // nobody may be frozen with it who is still on his way
        for (int id : body_) {
            const Body* b = d.get(id);
            if (!b) continue;
            for (int32_t e = b->contacts; e >= 0;) {
                const Contact& c = d.contacts[size_t(e >> 1)];
                const Body& o = d.bodies[size_t((e & 1) ? c.bodyA : c.bodyB)];
                e = (e & 1) ? c.nextB : c.nextA;
                alone = alone && (o.crew == b->crew || o.type != BodyType::Dynamic || o.awake < 0 || o.sleepTime > 0);
            }
        }
        if (alone) { w.sleep(body_[0]); calmTime_ = 0; return; }
    }
    if (still == quiet_) return;
    quiet_ = still;
    const float more = still ? 6.0f : 0.0f;
    for (int id : body_) if (Body* b = d.get(id)) { b->linearDamping = good(def.linearDamping, 0, 100, 0) + more; b->angularDamping = good(def.angularDamping, 0, 100, 0) + 2 * more; }
}

void Ragdoll::pins(World& w, float dt, float all) {
    if (!(all > 0)) return;
    World::Data& d = w.data();
    const float omega = 2 * kPi * good(def.pinHertz, 0, 1000, 8), k = omega * omega, c = 2 * omega, most = good(def.pinAcceleration, 0, 1e6f, 150);
    const float soft = 1 / (1 + c * dt + k * dt * dt);
    for (int i = 0; i < kBones; ++i) {
        const float s = all * share(pin[i]) * (1 - slack_[i]);
        if (!(s > 0) || !w.alive(body_[i])) continue;
        const DVec3 to = place(target_, Bone(i));
        const Vec3 speed = hasLast_ ? between(place(last_, Bone(i)), to) * (1 / dt) : Vec3{};
        const Vec3 turn = hasLast_ ? vectorOf(target_.bone[i] * conj(last_.bone[i])) * (1 / dt) : Vec3{};
        w.wake(body_[i]);
        Body& b = d.bodies[size_t(slotOf(body_[i]))];
        if (b.type != BodyType::Dynamic) continue;
        // spring and damper as they will be after the step
        Vec3 acc = ((between(w.worldPosition(body_[i]), to) - b.v * dt) * k + (speed - b.v) * c) * soft;
        const float l = length(acc);
        if (l > most) acc = acc * (most / l);
        acc = acc - w.params.gravity * b.gravityScale;
        Vec3 spin = ((vectorOf(target_.bone[i] * conj(w.rotation(body_[i]))) - b.w * dt) * k + (turn - b.w) * c) * soft;
        const float m = length(spin), mostTurn = most / (0.1f * size_);
        if (m > mostTurn) spin = spin * (mostTurn / m);
        if (!dim3::finite(acc) || !dim3::finite(spin)) continue;
        b.force += acc * (b.mass * s);
        b.torque += mul(b.R, dim3::mul(b.inertia, tmul(b.R, spin))) * s;
    }
}

void Ragdoll::look(const World& w, float dt) {
    RagdollState& s = state_;
    s.muscle = muscleNow_; s.pin = pinNow_;
    if (!w.alive(body_[0])) return;
    s.root = w.worldPosition(body_[0]);
    s.asleep = !w.isAwake(body_[0]);
    Vec3 p;
    float m = 0, fastest = 0, energy = 0, error = 0;
    int joints = 0;
    for (int i = 0; i < kBones; ++i) {
        if (!w.alive(body_[i])) continue;
        const Vec3 v = w.linearVelocity(body_[i]);
        p += v * w.mass(body_[i]);
        m += w.mass(body_[i]);
        if (i < 4) fastest = maxf(fastest, length(v));
        energy += w.mass(body_[i]) * lengthSq(v);
        if (motor_[i] >= 0) {
            const int up = kPart[i].parent;
            error += length(vectorOf(conj(w.rotation(body_[up])) * w.rotation(body_[i]) * conj(conj(target_.bone[up]) * target_.bone[i])));
            ++joints;
        }
    }
    s.velocity = m > 0 ? p * (1 / m) : Vec3{};
    calmTime_ = energy < 0.01f * m ? calmTime_ + dt : 0;
    s.error = joints ? error / float(joints) : 0;
    const Vec3 g = w.params.gravity, up = lengthSq(g) > 0 && dim3::finite(g) ? -normalize(g) : kUp;
    const Quat q = w.rotation(body_[0]);
    const Vec3 front = rotate(q, {0, 0, 1}), head = rotate(q, kUp);
    s.faceUp = dot(front, up) > 0;
    // From the back it rises towards its feet, from the belly towards its head; upright it looks ahead.
    Vec3 f = dot(head, up) > 0.6f ? front : (s.faceUp ? -head : head);
    f = f - up * dot(f, up);
    if (lengthSq(f) > 1e-6f) s.facing = normalize(f);
    s.feet = moved(s.root, up * -size_);  // far below: it falls
    QueryFilter of;  // what the pelvis can stand on
    of.category = def.filter.category;
    of.mask = def.filter.mask;
    // its own parts lie there, too: look for the first thing that is not part of it
    DVec3 from = s.root;
    float left = size_;
    for (int tries = 0; tries < 6 && left > 0; ++tries) {
        const RayHit h = w.raycast(from, up * -left, of);
        if (!h.hit) break;
        bool own = false;
        for (int b : body_) own = own || (b >= 0 && b == h.body);
        if (!own) { s.feet = DVec3(h.point); break; }
        of.ignoreBody = h.body;
        const float step = h.fraction * left;
        from = moved(from, up * -step);
        left -= step;
    }
    const bool down = dot(between(s.feet, s.root), up) < 0.3f * size_;  // lies or sits
    s.stillTime = s.asleep || (down && fastest < 0.25f) ? s.stillTime + dt : 0;
}

void Ragdoll::update(World& w, float dt) {
    if (!(dt > 0) || !std::isfinite(dt)) return;
    auto go = [&](float& x, float goal, float rate) { x = x < goal ? minf(x + rate * dt, goal) : maxf(x - rate * dt, goal); };
    go(muscleNow_, muscleGoal_, muscleRate_);
    go(pinNow_, pinGoal_, pinRate_);
    for (float& s : slack_) s = maxf(s - dt / good(def.recovery, 1e-3f, 1e6f, 1), 0.0f);
    if (hasTarget_) {
        if (!finite(target_.root)) { if (hasLast_) target_.root = last_.root; else target_.root = w.alive(body_[0]) ? w.worldPosition(body_[0]) : DVec3{}; }
        for (Quat& q : target_.bone) q = unit(q);
    }
    muscles(w, dt, hasTarget_ ? muscleNow_ : 0);
    pins(w, dt, hasTarget_ ? pinNow_ : 0);
    calm(w, dt);
    last_ = target_;
    hasLast_ = hasTarget_;
    look(w, dt);
}

uint64_t Ragdoll::stateHash() const {
    StateHash h;
    for (int i = 0; i < kBones; ++i) { h.i32(body_[i]); h.i32(joint_[i]); h.i32(motor_[i]); h.f32(slack_[i]); h.f32(asked_[i].x); h.f32(asked_[i].y); h.f32(asked_[i].z); h.f32(asked_[i].w); }
    for (float x : {muscleNow_, pinNow_, state_.error, state_.stillTime, calmTime_, state_.facing.x, state_.facing.y, state_.facing.z}) h.f32(x);
    return h.value();
}

void Ragdoll::registerProperties(PropertyRegistry& reg, const std::string& prefix) {
    using O = PropOrigin;
    auto number = [&](const char* name, float* field, const char* units, double lo, double hi, const char* text) { reg.addFloat(prefix + name, field, units, lo, hi, text, O::Tuned); };
    RagdollDef& d = def;
    number("strength", &d.strength, "1", 0, 20, "Of the muscles; 1 is a trained man");
    number("hertz", &d.hertz, "Hz", 0.1, 60, "How fast joints return to the pose");
    number("damping", &d.damping, "1", 0, 10, "1: without swinging over");
    number("jointFriction", &d.jointFriction, "1/s", 0, 1e4, "How fast joints stop turning by themselves");
    number("sleepAfter", &d.sleepAfter, "s", 0, 1e9, "Lying still for so long makes it sleep; 0: only when the world finds it still");
    number("pinHertz", &d.pinHertz, "Hz", 0, 1000, "How fast pinned parts return to their place");
    number("pinAcceleration", &d.pinAcceleration, "m/s^2", 0, 1e6, "The most a pin may do");
    number("recovery", &d.recovery, "s", 0.001, 1e6, "Until a limb that was hit is strong again");
}

}  // namespace d3::phys::dim3
