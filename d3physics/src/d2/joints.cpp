// D3 Physics 2D: joints.
//
// Every joint is a mount a (a body or the world) and a part b. The locked directions (a point, a
// line, an angle) are solved together as one block of up to 3 x 3, so a weld has no soft corner; the
// free direction may have a spring, a motor and two stops. Levers and axes follow the bodies in
// every sub-step: with the levers of the start of the step anything that swings gains energy.
#include <algorithm>
#include <cmath>

#include "world_impl.h"

namespace d3::phys::d2 {

namespace {

struct Velo { Vec2 va; float wa; Vec2 vb; float wb; };
inline Velo read(const JointWork& j, const BodyState* s) { const BodyState &a = s[j.a], &b = s[j.b]; return {{a.vx, a.vy}, a.w, {b.vx, b.vy}, b.w}; }
inline void write(const JointWork& j, BodyState* s, const Velo& v) {
    if (j.mA > 0 || j.iA > 0) { BodyState& a = s[j.a]; a.vx = v.va.x; a.vy = v.va.y; a.w = v.wa; }
    if (j.mB > 0 || j.iB > 0) { BodyState& b = s[j.b]; b.vx = v.vb.x; b.vy = v.vb.y; b.w = v.wb; }
}
inline float speed(const Velo& v, const JointRow& r) { return dot(r.n, v.vb - v.va) + r.b * v.wb - r.a * v.wa; }
inline void push(const JointWork& j, Velo& v, Vec2 P, float a, float b) {
    v.va -= j.mA * P; v.wa -= j.iA * a;
    v.vb += j.mB * P; v.wb += j.iB * b;
}
inline void push(const JointWork& j, Velo& v, const JointRow& r, float x) { push(j, v, r.n * x, r.a * x, r.b * x); }
inline float coupling(const JointWork& j, const JointRow& r, const JointRow& s) { return (j.mA + j.mB) * dot(r.n, s.n) + j.iA * r.a * s.a + j.iB * r.b * s.b; }
inline float inverse(float k) { return k > 0 ? 1.0f / k : 0.0f; }

JointPush total(const JointWork& j) {
    JointPush p;
    auto add = [&](const JointRow& r, float x) { p.P += r.n * x; p.a += r.a * x; p.b += r.b * x; };
    for (int i = 0; i < j.rows; ++i) add(j.row[i], j.m.row[i]);
    const bool wheel = j.def->type == JointType::Wheel;
    add(j.axis, j.m.lower - j.m.upper + j.m.spring + (wheel ? 0.0f : j.m.motor));
    if (wheel) add(j.spin, j.m.motor);
    return p;
}

// Inverse of the symmetric effective mass of the locked rows. A direction in which nothing can
// move (two bodies that cannot turn) is left out instead of dividing by zero.
void invert(JointWork& j) {
    float k[3][3] = {}, out[3][3] = {};
    int at[3], n = 0;
    for (int i = 0; i < j.rows; ++i) if (coupling(j, j.row[i], j.row[i]) > 0) at[n++] = i;
    for (int r = 0; r < n; ++r) for (int c = 0; c < n; ++c) k[r][c] = coupling(j, j.row[at[r]], j.row[at[c]]);
    if (n == 1) out[0][0] = 1 / k[0][0];
    else if (n == 2) {
        const float d = inverse(k[0][0] * k[1][1] - k[0][1] * k[0][1]);
        out[0][0] = k[1][1] * d; out[1][1] = k[0][0] * d; out[0][1] = out[1][0] = -k[0][1] * d;
    } else if (n == 3) {
        const float a = k[1][1] * k[2][2] - k[1][2] * k[1][2], b = k[0][2] * k[1][2] - k[0][1] * k[2][2], c = k[0][1] * k[1][2] - k[0][2] * k[1][1];
        const float d = inverse(k[0][0] * a + k[0][1] * b + k[0][2] * c);
        out[0][0] = a * d; out[0][1] = out[1][0] = b * d; out[0][2] = out[2][0] = c * d;
        out[1][1] = (k[0][0] * k[2][2] - k[0][2] * k[0][2]) * d;
        out[1][2] = out[2][1] = (k[0][1] * k[0][2] - k[0][0] * k[1][2]) * d;
        out[2][2] = (k[0][0] * k[1][1] - k[0][1] * k[0][1]) * d;
    }
    float full[3][3] = {};
    for (int r = 0; r < n; ++r) for (int c = 0; c < n; ++c) full[at[r]][at[c]] = out[r][c];
    const float v[6] = {full[0][0], full[0][1], full[0][2], full[1][1], full[1][2], full[2][2]};
    for (int i = 0; i < 6; ++i) j.inv[i] = v[i];
}
inline void solveRows(const JointWork& j, const float* x, float* y) {
    const float* m = j.inv;
    y[0] = m[0] * x[0] + m[1] * x[1] + m[2] * x[2];
    y[1] = m[1] * x[0] + m[3] * x[1] + m[4] * x[2];
    y[2] = m[2] * x[0] + m[4] * x[1] + m[5] * x[2];
}

// Rows, axes and errors for the pose of now.
void place(JointWork& j, const BodyState* s) {
    const BodyState &a = s[j.a], &b = s[j.b];
    auto turn = [](const BodyState& t, Vec2 v) { return Vec2{v.x + t.dc * v.x - t.ds * v.y, v.y + t.ds * v.x + t.dc * v.y}; };
    const Vec2 rB = turn(b, j.rB0), rA = turn(a, j.rA0);
    const Vec2 d = j.d0 + (Vec2{b.dx, b.dy} - Vec2{a.dx, a.dy}) + (rB - j.rB0) - (rA - j.rA0);
    const Vec2 arm = rA + d;  // reaches the anchor of b, so that pushes cancel exactly
    const float angle = j.angle0 + b.angle - a.angle;
    auto along = [&](Vec2 n) { return JointRow{n, cross(arm, n), cross(rB, n)}; };
    const JointRow turning{{}, 1, 1};
    const JointType type = j.def->type;
    j.rows = 0;
    auto lock = [&](const JointRow& r, float error) { j.row[j.rows] = r; j.error[j.rows++] = error; };
    j.axis = turning;
    j.value = angle;
    switch (type) {
        case JointType::Revolute:
        case JointType::Weld:
        case JointType::Motor:
            lock(along({1, 0}), d.x);
            lock(along({0, 1}), d.y);
            if (type == JointType::Motor || (type == JointType::Weld && !(j.def->springHertz > 0))) lock(turning, angle);
            break;
        case JointType::Slider:
        case JointType::Wheel: {
            const Vec2 x = turn(a, j.axis0), y = perp(x);
            j.axis = along(x);
            j.value = dot(d, x);
            lock(along(y), dot(d, y));
            if (type == JointType::Slider) lock(turning, angle);
            else { j.spin = turning; j.spinMass = inverse(j.iA + j.iB); }
            break;
        }
        case JointType::Distance: {
            const float l = length(d);
            j.axis = along(l > 1e-9f ? d * (1.0f / l) : Vec2{0, 1});
            j.value = l;
            if (!j.def->rope && !(j.def->springHertz > 0)) lock(j.axis, l - j.def->length);
            break;
        }
    }
    j.axisMass = inverse(coupling(j, j.axis, j.axis));
    if (j.rows) invert(j);
}

struct Numbers { float h, invH; Soft joint, spring; };

// A stop: pushes only one way (sign), only when `room` is used up.
void oneSided(const JointWork& j, Velo& v, float sign, float room, float& impulse, bool bias, const Numbers& q) {
    float speedWanted = 0, ms = 1, is = 0;
    if (room > 0) speedWanted = room * q.invH;  // not there yet: may close exactly the gap
    else if (bias) { speedWanted = room * q.joint.biasRate; ms = q.joint.massScale; is = q.joint.impulseScale; }
    const float next = maxf(impulse - j.axisMass * ms * (sign * speed(v, j.axis) + speedWanted) - is * impulse, 0.0f);
    push(j, v, j.axis, sign * (next - impulse));
    impulse = next;
}

void solveOne(JointWork& j, BodyState* s, bool bias, const Numbers& q) {
    Velo v = read(j, s);
    const JointDef& def = *j.def;
    JointMemory& m = j.m;
    const Soft k = bias ? q.joint : Soft{};
    if (def.type == JointType::Motor) {  // a soft pull towards the target with a limited hand
        const Soft& t = def.springHertz > 0 ? q.spring : q.joint;
        float x[3], y[3];
        for (int i = 0; i < 3; ++i) x[i] = -(speed(v, j.row[i]) + t.biasRate * j.error[i]) * t.massScale;
        solveRows(j, x, y);
        Vec2 P{m.row[0] * (1 - t.impulseScale) + y[0], m.row[1] * (1 - t.impulseScale) + y[1]};
        const float l = length(P), most = def.maxForce * q.h, twist = def.maxTorque * q.h;
        if (l > most) P = P * (most / l);
        const float T = clampf(m.row[2] * (1 - t.impulseScale) + y[2], -twist, twist);
        push(j, v, j.row[0], P.x - m.row[0]);
        push(j, v, j.row[1], P.y - m.row[1]);
        push(j, v, j.row[2], T - m.row[2]);
        m.row[0] = P.x; m.row[1] = P.y; m.row[2] = T;
        write(j, s, v);
        return;
    }
    // soft and one-sided things first, the locked directions last: they are what must not drift
    if (def.springHertz > 0) {
        const float target = def.type == JointType::Distance ? def.length : def.springTarget;
        const float x = -j.axisMass * q.spring.massScale * (speed(v, j.axis) + q.spring.biasRate * (j.value - target)) - q.spring.impulseScale * m.spring;
        m.spring += x;
        push(j, v, j.axis, x);
    }
    if (def.motor && def.type != JointType::Weld) {
        const bool wheel = def.type == JointType::Wheel;
        const JointRow& r = wheel ? j.spin : j.axis;
        const float most = def.motorForce * q.h;
        const float next = clampf(m.motor - (wheel ? j.spinMass : j.axisMass) * (speed(v, r) - def.motorSpeed), -most, most);
        push(j, v, r, next - m.motor);
        m.motor = next;
    }
    if (def.limit && def.type != JointType::Weld) {
        oneSided(j, v, 1, j.value - def.lower, m.lower, bias, q);
        oneSided(j, v, -1, (def.rope ? minf(def.upper, def.length) : def.upper) - j.value, m.upper, bias, q);
    } else if (def.type == JointType::Distance && def.rope) oneSided(j, v, -1, def.length - j.value, m.upper, bias, q);
    if (j.rows) {
        float x[3] = {}, y[3];
        for (int i = 0; i < j.rows; ++i) x[i] = -(speed(v, j.row[i]) + k.biasRate * j.error[i]) * k.massScale;
        solveRows(j, x, y);
        for (int i = 0; i < j.rows; ++i) {
            const float dx = y[i] - k.impulseScale * m.row[i];
            m.row[i] += dx;
            push(j, v, j.row[i], dx);
        }
    }
    write(j, s, v);
}

}  // namespace

// ---------------------------------------------------------------- the step

template <class F>
void World::Data::eachJoint(F&& f) {
    for (size_t c = 0; c + 1 < jointColor.size(); ++c) {
        const int first = jointColor[c], n = jointColor[c + 1] - first;
        auto part = [&](int b, int e, int) { for (int i = b; i < e; ++i) f(jointWork[size_t(first + i)]); };
        if (c == 63 || n <= 32) part(0, n, 0);  // the last colour: what did not fit into the others
        else runner().range(n, 16, part);
    }
}

void World::Data::prepareJoints(float h) {
    jointWork.clear();
    if (jointCount == 0) return;
    jointColor.assign(65, 0);
    const float scale = lastH > 0 ? h / lastH : 0.0f;
    std::vector<uint64_t>& used = solver.scratch(awakeBodies.size() + 1);
    list.clear();  // colour of each
    for (size_t i = 0; i < joints.size(); ++i) {
        Joint& jt = joints[i];
        if (!jt.alive) continue;
        jt.force = jt.torque = 0;
        const Body* A = jt.a >= 0 ? &bodies[size_t(jt.a)] : nullptr;
        const Body& B = bodies[size_t(jt.b)];
        const int ia = A ? A->awake + 1 : 0, ib = B.awake + 1;
        const bool da = ia && A->type == BodyType::Dynamic, db = ib && B.type == BodyType::Dynamic;
        if (!da && !db) continue;
        JointWork j;
        j.joint = int32_t(i); j.a = ia; j.b = ib; j.def = &jt.def;
        if (da) { j.mA = A->invMass; j.iA = A->invI; }
        if (db) { j.mB = B.invMass; j.iB = B.invI; }
        const Rot qa = A ? A->q : Rot{};
        const Vec2 ca = A ? A->c : Vec2{};
        j.rA0 = rotate(qa, jt.localA);
        j.rB0 = rotate(B.q, jt.localB);
        j.d0 = (B.c - ca) + (j.rB0 - j.rA0);
        j.axis0 = rotate(qa, jt.axis);
        const Rot rel = mulT(jt.ref, mulT(qa, B.q));
        j.angle0 = det::atan2(rel.s, rel.c);
        j.m = jt.m;
        if (scale != 1.0f) for (float* x : {&j.m.row[0], &j.m.row[1], &j.m.row[2], &j.m.lower, &j.m.upper, &j.m.motor, &j.m.spring}) *x *= scale;
        const uint64_t taken = (da ? used[size_t(ia)] : 0) | (db ? used[size_t(ib)] : 0);
        int c = 0;
        while (c < 63 && ((taken >> c) & 1)) ++c;
        if (c < 63) { if (da) used[size_t(ia)] |= 1ULL << c; if (db) used[size_t(ib)] |= 1ULL << c; }
        list.push_back(c);
        ++jointColor[size_t(c) + 1];
        jointWork.push_back(j);
    }
    for (size_t c = 1; c < jointColor.size(); ++c) jointColor[c] += jointColor[c - 1];
    jointNext.assign(jointColor.begin(), jointColor.end() - 1);  // by colour, keeping the order inside one
    jointSorted.resize(jointWork.size());
    for (size_t i = 0; i < jointWork.size(); ++i) jointSorted[size_t(jointNext[size_t(list[i])]++)] = jointWork[i];
    jointWork.swap(jointSorted);
    stats.joints = int(jointWork.size());
    eachJoint([&](JointWork& j) { place(j, state.data()); });
}

void World::Data::warmJoints(bool first) {
    BodyState* s = state.data();
    eachJoint([&](JointWork& j) {
        const JointPush p = first ? total(j) : j.late;
        Velo v = read(j, s);
        push(j, v, p.P, p.a, p.b);
        write(j, s, v);
    });
}

// New levers and axes. The next sub-step starts from what the constraints pushed in this one
// (addVelocities), and that was done with the old levers: remember the difference for then.
void World::Data::moveJoints() {
    BodyState* s = state.data();
    eachJoint([&](JointWork& j) {
        const JointPush old = total(j);
        place(j, s);
        const JointPush now = total(j);
        j.late = {now.P - old.P, now.a - old.a, now.b - old.b};
    });
}

void World::Data::solveJoints(float h, bool bias) {
    Numbers base;
    base.h = h;
    base.invH = 1.0f / h;
    base.joint = makeSoft(minf(params->jointHertz, 0.25f * base.invH), params->jointDampingRatio, h);
    BodyState* s = state.data();
    eachJoint([&](JointWork& j) {
        Numbers q = base;
        if (j.def->springHertz > 0) q.spring = makeSoft(minf(j.def->springHertz, 0.5f * base.invH), j.def->springDamping, h);
        solveOne(j, s, bias, q);
        if (!bias) {
            const JointPush p = total(j);
            const float twist = j.def->type == JointType::Wheel ? j.m.motor : j.axis.a == 1 && j.axis.n.x == 0 && j.axis.n.y == 0 ? j.m.motor + j.m.spring + j.m.lower - j.m.upper : 0.0f;
            j.sum.P += p.P;
            j.sum.a += twist;  // the pure torque of the joint
            for (int i = 0; i < j.rows; ++i) if (j.row[i].n.x == 0 && j.row[i].n.y == 0) j.sum.a += j.m.row[i];
        }
    });
}

void World::Data::finishJoints(float dt) {
    const float k = 1.0f / dt;
    list.clear();
    for (const JointWork& j : jointWork) {
        Joint& jt = joints[size_t(j.joint)];
        jt.m = j.m;
        jt.force = length(j.sum.P) * k;
        jt.torque = std::fabs(j.sum.a) * k;
        if (jt.force > jt.def.breakForce || jt.torque > jt.def.breakTorque) list.push_back(j.joint);
    }
    if (list.empty()) return;
    std::sort(list.begin(), list.end());
    for (int32_t i : std::vector<int32_t>(list)) {
        breaks.push_back({i, joints[size_t(i)].force, joints[size_t(i)].torque});
        freeJoint(i);
    }
}

// ---------------------------------------------------------------- making and removing

int World::Data::newJoint(const JointDef& def, int a, int b) {
    if (!valid(b) || (a != -1 && !valid(a)) || a == b || !finite(def.anchorA) || !finite(def.anchorB) || !finite(def.axis)) return -1;
    int id;
    if (!freeJoints.empty()) { id = freeJoints.back(); freeJoints.pop_back(); }
    else { id = int(joints.size()); joints.push_back({}); }
    Joint& j = joints[size_t(id)];
    j = Joint{};
    j.alive = true;
    j.def = def;
    if (j.def.lower > j.def.upper) std::swap(j.def.lower, j.def.upper);
    j.a = a; j.b = b;
    // anchorA belongs to body A of the definition, which is the part
    const Vec2 onPart = def.anchorA, onMount = def.type == JointType::Distance ? def.anchorB : def.anchorA;
    const Body& B = bodies[size_t(b)];
    const Rot qa = a >= 0 ? bodies[size_t(a)].q : Rot{};
    const Vec2 ca = a >= 0 ? bodies[size_t(a)].c : Vec2{};
    j.localA = invRotate(qa, onMount - ca);
    j.localB = invRotate(B.q, onPart - B.c);
    const Vec2 x = normalize(def.axis);
    j.axis = invRotate(qa, x.x == 0 && x.y == 0 ? Vec2{0, 1} : x);
    j.ref = mulT(qa, B.q);
    if (!(j.def.length >= 0)) j.def.length = length(onPart - onMount);
    auto link = [&](int body, int side) {
        Body& o = bodies[size_t(body)];
        const int32_t me = id * 2 + side, head = o.joints;
        (side ? j.nextB : j.nextA) = head;
        if (head >= 0) { Joint& n = joints[size_t(head >> 1)]; ((head & 1) ? n.prevB : n.prevA) = me; }
        o.joints = me;
    };
    if (a >= 0) link(a, 0);
    link(b, 1);
    ++jointCount;
    wakeBody(a);
    wakeBody(b);
    if (a >= 0 && !def.collideConnected)  // drop what they already have in common
        for (int32_t e = bodies[size_t(b)].contacts; e >= 0;) {
            const Contact& c = contacts[size_t(e >> 1)];
            const int ci = e >> 1, other = (e & 1) ? c.bodyA : c.bodyB;
            e = (e & 1) ? c.nextB : c.nextA;
            if (other == a) destroyContact(ci, false);
        }
    return id;
}

void World::Data::freeJoint(int id) {
    Joint& j = joints[size_t(id)];
    const int a = j.a, b = j.b;
    const bool apart = !j.def.collideConnected;
    auto cut = [&](int body, int side) {
        const int32_t next = side ? j.nextB : j.nextA, prev = side ? j.prevB : j.prevA;
        if (next >= 0) { Joint& n = joints[size_t(next >> 1)]; ((next & 1) ? n.prevB : n.prevA) = prev; }
        if (prev >= 0) { Joint& p = joints[size_t(prev >> 1)]; ((prev & 1) ? p.nextB : p.nextA) = next; }
        else bodies[size_t(body)].joints = next;
    };
    if (a >= 0) cut(a, 0);
    cut(b, 1);
    j = Joint{};
    freeJoints.push_back(id);
    --jointCount;
    wakeBody(a);
    wakeBody(b);
    if (a >= 0 && apart)  // from now on they may meet
        for (int32_t s = bodies[size_t(b)].shape; s >= 0; s = shapes[size_t(s)].next) queueShape(s);
}

// ---------------------------------------------------------------- the public side

int World::createJoint(const JointDef& def) { return d_->newJoint(def, def.bodyB, def.bodyA); }

// The older three: b seen from a, and the bodies go on colliding.
int World::createRevoluteJoint(int a, int b, Vec2 anchor) {
    if (!isAlive(a)) return -1;
    JointDef d; d.bodyA = b; d.bodyB = a; d.anchorA = anchor; d.collideConnected = true;
    return createJoint(d);
}
int World::createWeldJoint(int a, int b, Vec2 anchor) {
    if (!isAlive(a)) return -1;
    JointDef d; d.type = JointType::Weld; d.bodyA = b; d.bodyB = a; d.anchorA = anchor; d.collideConnected = true;
    return createJoint(d);
}
int World::createDistanceJoint(int a, int b, Vec2 pa, Vec2 pb, float len, bool rope) {
    if (!isAlive(a)) return -1;
    JointDef d; d.type = JointType::Distance; d.bodyA = b; d.bodyB = a; d.anchorA = pb; d.anchorB = pa; d.length = len; d.rope = rope; d.collideConnected = true;
    return createJoint(d);
}
void World::destroyJoint(int joint) { if (d_->validJoint(joint)) d_->freeJoint(joint); }
bool World::jointAlive(int joint) const { return d_->validJoint(joint); }
int World::jointCount() const { return d_->jointCount; }

float World::jointAngle(int joint) const {
    if (!d_->validJoint(joint)) return 0;
    const Joint& j = d_->joints[size_t(joint)];
    const Rot r = mulT(j.ref, mulT(j.a >= 0 ? d_->bodies[size_t(j.a)].q : Rot{}, d_->bodies[size_t(j.b)].q));
    return det::atan2(r.s, r.c);
}
float World::jointPosition(int joint) const {
    if (!d_->validJoint(joint)) return 0;
    const Joint& j = d_->joints[size_t(joint)];
    if (j.def.type == JointType::Revolute || j.def.type == JointType::Weld) return jointAngle(joint);
    const Rot qa = j.a >= 0 ? d_->bodies[size_t(j.a)].q : Rot{};
    const Vec2 ca = j.a >= 0 ? d_->bodies[size_t(j.a)].c : Vec2{};
    const Body& B = d_->bodies[size_t(j.b)];
    const Vec2 d = (B.c - ca) + (rotate(B.q, j.localB) - rotate(qa, j.localA));
    return j.def.type == JointType::Slider || j.def.type == JointType::Wheel ? dot(d, rotate(qa, j.axis)) : length(d);
}
void World::setJointLimits(int joint, bool enabled, float lower, float upper) {
    if (!d_->validJoint(joint) || !(finite(lower) && finite(upper))) return;
    Joint& j = d_->joints[size_t(joint)];
    if (j.def.limit == enabled && j.def.lower == minf(lower, upper) && j.def.upper == maxf(lower, upper)) return;
    j.def.limit = enabled; j.def.lower = minf(lower, upper); j.def.upper = maxf(lower, upper);
    j.m.lower = j.m.upper = 0;
    d_->wakeBody(j.a); d_->wakeBody(j.b);
}
void World::setJointMotor(int joint, bool enabled, float speed, float maxTorque) {
    if (!d_->validJoint(joint) || !(finite(speed) && maxTorque >= 0)) return;
    Joint& j = d_->joints[size_t(joint)];
    if (j.def.motor == enabled && j.def.motorSpeed == speed && j.def.motorForce == maxTorque) return;
    j.def.motor = enabled; j.def.motorSpeed = speed; j.def.motorForce = maxTorque;
    if (!enabled) j.m.motor = 0;
    d_->wakeBody(j.a); d_->wakeBody(j.b);
}
void World::setJointSpring(int joint, float hertz, float damping, float target) {
    if (!d_->validJoint(joint) || !(finite(hertz) && finite(damping) && finite(target))) return;
    Joint& j = d_->joints[size_t(joint)];
    if (j.def.springHertz == hertz && j.def.springDamping == damping && j.def.springTarget == target) return;
    j.def.springHertz = hertz; j.def.springDamping = damping; j.def.springTarget = target;
    if (j.def.type == JointType::Distance && target > 0) j.def.length = target;
    j.m = {};  // which rows there are may have changed
    d_->wakeBody(j.a); d_->wakeBody(j.b);
}
void World::setMotorTarget(int joint, Vec2 position, float angle) {
    if (!d_->validJoint(joint) || !finite(position) || !finite(angle)) return;
    Joint& j = d_->joints[size_t(joint)];
    if (j.def.type != JointType::Motor) return;
    const Rot qa = j.a >= 0 ? d_->bodies[size_t(j.a)].q : Rot{};
    j.localA = invRotate(qa, position - (j.a >= 0 ? d_->bodies[size_t(j.a)].c : Vec2{}));
    j.ref = mulT(qa, makeRot(angle));
    d_->wakeBody(j.a); d_->wakeBody(j.b);
}
float World::jointForce(int joint) const { return d_->validJoint(joint) ? d_->joints[size_t(joint)].force : 0; }
float World::jointTorque(int joint) const { return d_->validJoint(joint) ? d_->joints[size_t(joint)].torque : 0; }

}  // namespace d3::phys::d2
