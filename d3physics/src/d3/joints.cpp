// D3 Physics 3D: joints.
#include <algorithm>
#include <cmath>

#include "world_impl.h"

namespace d3::phys::dim3 {

namespace {

struct Velo { Vec3 va, wa, vb, wb; };

inline Vec3 v3(const float* p) { return {p[0], p[1], p[2]}; }
inline void put(float* p, Vec3 v) { p[0] = v.x; p[1] = v.y; p[2] = v.z; }
inline Velo read(const JointWork& j, const BodyState* s) { return {v3(s[j.a].v), v3(s[j.a].w), v3(s[j.b].v), v3(s[j.b].w)}; }
// Immovable bodies are never written: many joints of one colour may hang on the same one.
inline bool movable(float m, const Sym3& i) { return m + i.xx + i.yy + i.zz > 0; }
inline void write(const JointWork& j, BodyState* s, const Velo& v) {
    if (movable(j.mA, j.IA)) { put(s[j.a].v, v.va); put(s[j.a].w, v.wa); }
    if (movable(j.mB, j.IB)) { put(s[j.b].v, v.vb); put(s[j.b].w, v.wb); }
}
inline Vec3 each(Vec3 a, Vec3 b) { return {a.x * b.x, a.y * b.y, a.z * b.z}; }
// How fast the anchors part along a when pushed with 1 N*s along b.
inline float yield(const JointWork& j, Vec3 a, Vec3 b) { return j.locks ? dot(a, each(b, j.alongA + j.alongB)) : (j.mA + j.mB) * dot(a, b); }
inline float speed(const Velo& v, const JointRow& r) { return dot(r.n, v.vb - v.va) + dot(r.b, v.wb) - dot(r.a, v.wa); }
inline void push(const JointWork& j, Velo& v, Vec3 P, Vec3 TA, Vec3 TB) {
    v.va -= each(P, j.alongA); v.wa -= mul(j.IA, TA);
    v.vb += each(P, j.alongB); v.wb += mul(j.IB, TB);
}
inline void push(const JointWork& j, Velo& v, const JointRow& r, float x) { push(j, v, r.n * x, r.a * x, r.b * x); }
inline float massOfRow(const JointWork& j, const JointRow& r) {
    const float k = yield(j, r.n, r.n) + dot(r.a, mul(j.IA, r.a)) + dot(r.b, mul(j.IB, r.b));
    return k > 0 ? 1.0f / k : 0.0f;
}
inline JointRow slideRow(const JointWork& j, Vec3 n) { return {n, cross(j.rA, n), cross(j.rB, n)}; }
inline JointRow turnRow(Vec3 n) { return {{}, n, n}; }

inline int at(int i, int k) { return i * (i + 1) / 2 + k; }

void factorize(JointWork& j) {
    const int n = j.rows;
    Vec3 ia[6], ib[6];
    for (int i = 0; i < n; ++i) { ia[i] = mul(j.IA, j.row[i].a); ib[i] = mul(j.IB, j.row[i].b); }
    float* L = j.factor;
    float diag[6];
    for (int i = 0; i < n; ++i)
        for (int k = 0; k <= i; ++k) L[at(i, k)] = yield(j, j.row[i].n, j.row[k].n) + dot(j.row[i].a, ia[k]) + dot(j.row[i].b, ib[k]);
    for (int i = 0; i < n; ++i) {
        const float whole = L[at(i, i)];
        float w[6];
        float dd = whole;
        for (int k = 0; k < i; ++k) {
            float x = L[at(i, k)];
            for (int o = 0; o < k; ++o) x -= w[o] * L[at(k, o)];
            w[k] = x;                       // L_ik * D_k
            L[at(i, k)] = x * diag[k];
            dd -= x * L[at(i, k)];
        }
        // a direction in which nothing can move (locked axes, two walls) drops out
        diag[i] = dd > 1e-6f * whole ? 1.0f / dd : 0.0f;
        L[at(i, i)] = diag[i];
    }
}
void solveBlock(const JointWork& j, float* x) {
    const int n = j.rows;
    const float* L = j.factor;
    for (int i = 1; i < n; ++i) for (int k = 0; k < i; ++k) x[i] -= L[at(i, k)] * x[k];
    for (int i = 0; i < n; ++i) x[i] *= L[at(i, i)];
    for (int i = n - 1; i > 0; --i) for (int k = 0; k < i; ++k) x[k] -= L[at(i, k)] * x[i];
}

// What a spring along r swings: K without the locked rows, less what they take away again. Without this
// a spring of 2 Hz would swing an arm that is hinged at its end at 1 Hz.
// But the spring pushes the bare bodies first, and the rows follow; in a tangle of joints they do not
// follow at once. A spring that is right for a heavy arm on a long lever and too quick for the bare body
// within a sub-step then explodes. So it gets no stronger than kCarried times what the sub-step can
// carry; `stiff` = w h (2 z + w h) of the spring. A quick spring on a long lever is softer than asked.
constexpr float kCarried = 2;
float massOfSpring(const JointWork& j, const JointRow& r, float bare) {
    const Vec3 ia = mul(j.IA, r.a), ib = mul(j.IB, r.b);
    float c[6], x[6], k = yield(j, r.n, r.n) + dot(r.a, ia) + dot(r.b, ib);
    for (int i = 0; i < j.rows; ++i) x[i] = c[i] = yield(j, j.row[i].n, r.n) + dot(j.row[i].a, ia) + dot(j.row[i].b, ib);
    solveBlock(j, x);
    const float whole = k;
    for (int i = 0; i < j.rows; ++i) k -= c[i] * x[i];
    return k > 1e-5f * whole ? maxf(bare, minf(1.0f / k, bare * kCarried / j.stiff)) : 0.0f;
}
Sym3 turnMassOfSpring(const JointWork& j) {
    static const Vec3 kAxis[3] = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
    const Sym3 bare = j.IA + j.IB;
    Sym3 k = bare;
    if (j.rows == 0) return inverse(k);
    float c[3][6], x[3][6];
    for (int a = 0; a < 3; ++a) {
        const Vec3 ia = mul(j.IA, kAxis[a]), ib = mul(j.IB, kAxis[a]);
        for (int i = 0; i < j.rows; ++i) x[a][i] = c[a][i] = dot(j.row[i].a, ia) + dot(j.row[i].b, ib);
        solveBlock(j, x[a]);
    }
    auto less = [&](int a, int b) { float s = 0; for (int i = 0; i < j.rows; ++i) s += c[a][i] * x[b][i]; return s; };
    const float some = 1e-5f * (k.xx + k.yy + k.zz);  // a turn the rows forbid entirely must not divide by zero
    k.xx += some - less(0, 0); k.yy += some - less(1, 1); k.zz += some - less(2, 2);
    k.xy -= less(0, 1); k.xz -= less(0, 2); k.yz -= less(1, 2);
    // the same bound in all directions: the largest ratio of the masses is at most this trace
    const Sym3 mass = inverse(k);
    const float ratio = mass.xx * bare.xx + mass.yy * bare.yy + mass.zz * bare.zz + 2 * (mass.xy * bare.xy + mass.xz * bare.xz + mass.yz * bare.yz);
    const float add = j.stiff / kCarried - 1.0f / maxf(ratio, 1.0f);
    return add > 0 ? inverse(k + bare * add) : mass;
}

JointPush total(const JointWork& j) {
    JointPush o;
    const JointMemory& m = j.m;
    auto add = [&](const JointRow& r, float x) { o.P += r.n * x; o.A += r.a * x; o.B += r.b * x; };
    for (int i = 0; i < j.rows; ++i) add(j.row[i], m.row[i]);
    add(j.axis, (j.def->type == JointType::Wheel ? 0.0f : m.motor) + m.spring + m.lower - m.upper);
    if (j.def->type == JointType::Wheel) add(j.spin, m.motor);
    if (j.def->type == JointType::Ball) { add(j.cone, -m.cone); add(j.twist, m.twistLower - m.twistUpper); }
    o.A += m.turn; o.B += m.turn;
    o.T = o.B - cross(j.rB, o.P);
    return o;
}

inline Vec3 vectorOf(Quat q) { return Vec3{q.x, q.y, q.z} * (q.w < 0 ? -2.0f : 2.0f); }  // small rotations
inline float twistOf(Quat q) { const float s = q.w < 0 ? -1.0f : 1.0f; return 2.0f * det::atan2(s * q.x, s * q.w); }

// The free motion is that of A seen from B: A is mounted on B. (A wheel joint is stored the other
// way round, see newJoint: there `a` is the car, whose frame carries the suspension axis.)
// Where the bodies are now: levers, axes, errors, masses.
void place(JointWork& j, const BodyState* s) {
    const JointDef& def = *j.def;
    j.seenA = v3(s[j.a].dr);
    j.seenB = v3(s[j.b].dr);
    const Quat ta = turned({}, j.seenA), tb = turned({}, j.seenB);
    const Vec3 ra = rotate(ta, j.rA0);
    j.rB = rotate(tb, j.rB0);
    const Vec3 d = j.d0 + (v3(s[j.b].dp) - v3(s[j.a].dp)) + (j.rB - j.rB0) - (ra - j.rA0);
    // A point is held in world axes: the speed of the error d is that of the two anchors. Where the
    // axis turns with A, and where the anchors may be far apart, both are pushed at the anchor of B.
    const bool point3 = def.type == JointType::Ball || def.type == JointType::Hinge || def.type == JointType::Weld;
    j.rA = point3 ? ra : ra + d;
    const Quat qa = ta * j.qA0, qb = tb * j.qB0, rel = conj(qa) * qb;
    const Mat3 fa = toMat3(qa);
    static const Vec3 kAxis[3] = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
    int n = 0;
    auto lock = [&](const JointRow& r, float error) { j.row[n] = r; j.error[n++] = error; };
    auto point = [&] { for (int k = 0; k < 3; ++k) lock(slideRow(j, kAxis[k]), get(d, k)); };
    auto rotation = [&] { const Vec3 e = mul(fa, vectorOf(rel)); for (int k = 0; k < 3; ++k) lock(turnRow(kAxis[k]), get(e, k)); };
    auto turnFree = [&] { j.turnError = mul(fa, vectorOf(rel)); };
    switch (def.type) {
        case JointType::Ball:
            point();
            if (def.springHertz > 0) turnFree();
            if (def.coneAngle >= 0 || def.twistLimit) {
                const Vec3 xb = rotate(qb, {1, 0, 0}), c = cross(fa.cx, xb);
                const float sn = length(c), cs = dot(fa.cx, xb);
                j.coneAngle = det::atan2(sn, cs);
                j.cone = turnRow(sn > 1e-6f ? c * (1.0f / sn) : fa.cy);
                j.coneMass = massOfRow(j, j.cone);
                // how fast the twist changes when the bodies turn; exact for any swing below 180 degrees
                j.twist = turnRow((fa.cx + xb) * (-1.0f / maxf(1.0f + cs, 0.05f)));
                j.twistMass = massOfRow(j, j.twist);
                j.twistAngle = -twistOf(rel);
            }
            break;
        case JointType::Hinge: {
            point();
            const Vec3 e = cross(fa.cx, rotate(qb, {1, 0, 0}));
            lock(turnRow(fa.cy), dot(e, fa.cy));
            lock(turnRow(fa.cz), dot(e, fa.cz));
            j.axis = turnRow(-fa.cx);
            j.value = -twistOf(rel);
            break;
        }
        case JointType::Weld:
            point();
            if (def.springHertz > 0) turnFree(); else rotation();
            break;
        case JointType::Distance: {
            const float l = length(d);
            j.axis = slideRow(j, l > 1e-9f ? d * (1.0f / l) : Vec3{0, 1, 0});
            j.value = l;
            if (def.springHertz <= 0 && !def.rope && !def.limit) lock(j.axis, l - j.def->length);
            break;
        }
        case JointType::Slider:
            lock(slideRow(j, fa.cy), dot(d, fa.cy));
            lock(slideRow(j, fa.cz), dot(d, fa.cz));
            rotation();
            j.axis = slideRow(j, -fa.cx);
            j.value = -dot(d, fa.cx);
            break;
        case JointType::Wheel: {
            lock(slideRow(j, fa.cy), dot(d, fa.cy));
            lock(slideRow(j, fa.cz), dot(d, fa.cz));
            const Vec3 e = cross(fa.cz, rotate(qb, {0, 0, 1}));
            lock(turnRow(fa.cx), dot(e, fa.cx));
            lock(turnRow(fa.cy), dot(e, fa.cy));
            j.axis = slideRow(j, fa.cx);
            j.value = dot(d, fa.cx);
            j.spin = turnRow(fa.cz);
            break;
        }
        case JointType::Motor:
            point();
            turnFree();
            break;
    }
    j.rows = n;
    factorize(j);
    if (def.motor || def.limit || def.rope || def.springHertz > 0) {
        j.axisMass = massOfRow(j, j.axis);
        if (def.springHertz > 0) j.springMass = massOfSpring(j, j.axis, j.axisMass);
        if (def.type == JointType::Wheel) j.spinMass = massOfRow(j, j.spin);
    }
    if (def.type == JointType::Motor) j.turnMass = inverse(j.IA + j.IB);
    else if (def.springHertz > 0 && (def.type == JointType::Ball || def.type == JointType::Weld)) j.turnMass = turnMassOfSpring(j);
}

// Errors larger than `most` count as if they were no larger. False: there are none.
bool curb(JointWork& j, const JointReach& most) {
    const JointDef& def = *j.def;
    if (def.type == JointType::Motor) return false;  // that one has a limited force instead
    float way = 0, turn = 0;
    for (int i = 0; i < j.rows; ++i) (lengthSq(j.row[i].n) > 0 ? way : turn) += j.error[i] * j.error[i];
    way = std::sqrt(way); turn = std::sqrt(turn);
    bool beyond = way > most.way || turn > most.turn;
    if (beyond) for (int i = 0; i < j.rows; ++i) j.error[i] *= lengthSq(j.row[i].n) > 0 ? minf(1.0f, most.way / maxf(way, 1e-30f)) : minf(1.0f, most.turn / maxf(turn, 1e-30f));
    if (def.type == JointType::Ball) {
        beyond = beyond || (def.coneAngle >= 0 && j.coneAngle - def.coneAngle > most.turn);
        beyond = beyond || (def.twistLimit && (def.twistLower - j.twistAngle > most.turn || j.twistAngle - def.twistUpper > most.turn));
    } else if (def.type != JointType::Weld) {
        const float room = lengthSq(j.axis.n) > 0 ? most.way : most.turn;
        beyond = beyond || (def.limit && (def.lower - j.value > room || j.value - def.upper > room)) || (def.type == JointType::Distance && def.rope && j.value - def.length > room);
    }
    return beyond;
}

struct Numbers { Soft joint, spring; float h, invH; JointReach most; };

// C >= 0 must hold; C grows with sign * speed.
inline void oneSided(const JointWork& j, Velo& v, const JointRow& r, float mass, float sign, float C, float& sum, bool bias, const Numbers& q) {
    if (j.closing) C = maxf(C, lengthSq(r.n) > 0 ? -q.most.way : -q.most.turn);
    float b = 0, ms = 1, is = 0;
    if (C > 0) b = C * q.invH;  // still free: may use up the gap within this sub-step, no more
    else if (bias) { b = q.joint.biasRate * C; ms = q.joint.massScale; is = q.joint.impulseScale; }
    const float next = maxf(sum - mass * ms * (sign * speed(v, r) + b) - is * sum, 0.0f);
    push(j, v, r, sign * (next - sum));
    sum = next;
}

void solveOne(JointWork& j, BodyState* s, bool bias, const Numbers& q) {
    const JointDef& def = *j.def;
    JointMemory& m = j.m;
    Velo v = read(j, s);
    const float ms = bias ? q.joint.massScale : 1.0f, is = bias ? q.joint.impulseScale : 0.0f, rate = bias ? q.joint.biasRate : 0.0f;

    if (def.type == JointType::Motor) {
        const Soft& k = def.springHertz > 0 ? q.spring : q.joint;
        {
            const Vec3 want = (v.wb - v.wa) + j.turnError * k.biasRate, dT = -mul(j.turnMass, want) * k.massScale - m.turn * k.impulseScale;
            Vec3 T = m.turn + dT;
            const float most = def.maxTorque * q.h, l = length(T);
            if (l > most) T = T * (most / l);
            push(j, v, {}, T - m.turn, T - m.turn);
            m.turn = T;
        }
        float x[6];
        for (int i = 0; i < 3; ++i) x[i] = -(speed(v, j.row[i]) + k.biasRate * j.error[i]) * k.massScale;
        solveBlock(j, x);
        Vec3 P{m.row[0] * (1 - k.impulseScale) + x[0], m.row[1] * (1 - k.impulseScale) + x[1], m.row[2] * (1 - k.impulseScale) + x[2]};
        const float most = def.maxForce * q.h, l = length(P);
        if (l > most) P = P * (most / l);
        const Vec3 dP = P - Vec3{m.row[0], m.row[1], m.row[2]};
        push(j, v, dP, cross(j.rA, dP), cross(j.rB, dP));
        m.row[0] = P.x; m.row[1] = P.y; m.row[2] = P.z;
        write(j, s, v);
        return;
    }

    // soft and one-sided things first, the locked directions last: they are what must not drift
    if (def.springHertz > 0) {
        if (def.type == JointType::Ball || def.type == JointType::Weld) {
            const Vec3 dT = -mul(j.turnMass, (v.wb - v.wa) + j.turnError * q.spring.biasRate) * q.spring.massScale - m.turn * q.spring.impulseScale;
            m.turn += dT;
            push(j, v, {}, dT, dT);
        } else {
            const float target = def.type == JointType::Distance ? def.length : def.springTarget;
            const float x = -j.springMass * q.spring.massScale * (speed(v, j.axis) + q.spring.biasRate * (j.value - target)) - q.spring.impulseScale * m.spring;
            m.spring += x;
            push(j, v, j.axis, x);
        }
    }
    if (def.motor && def.type != JointType::Ball && def.type != JointType::Weld) {
        const bool wheel = def.type == JointType::Wheel;
        const JointRow& r = wheel ? j.spin : j.axis;
        const float most = def.motorForce * q.h;
        const float next = clampf(m.motor - (wheel ? j.spinMass : j.axisMass) * (speed(v, r) - def.motorSpeed), -most, most);
        push(j, v, r, next - m.motor);
        m.motor = next;
    }
    if (def.type == JointType::Ball) {
        if (def.coneAngle >= 0) oneSided(j, v, j.cone, j.coneMass, -1, def.coneAngle - j.coneAngle, m.cone, bias, q);
        if (def.twistLimit) {
            oneSided(j, v, j.twist, j.twistMass, 1, j.twistAngle - def.twistLower, m.twistLower, bias, q);
            oneSided(j, v, j.twist, j.twistMass, -1, def.twistUpper - j.twistAngle, m.twistUpper, bias, q);
        }
    } else if (def.type != JointType::Weld) {
        const bool rope = def.type == JointType::Distance && def.rope;
        if (def.limit && def.lower < def.upper) {
            oneSided(j, v, j.axis, j.axisMass, 1, j.value - def.lower, m.lower, bias, q);
            if (!rope) oneSided(j, v, j.axis, j.axisMass, -1, def.upper - j.value, m.upper, bias, q);
        } else if (def.limit) {  // no room at all: locked
            const float most = !j.closing ? 1e30f : (lengthSq(j.axis.n) > 0 ? q.most.way : q.most.turn);
            const float x = -j.axisMass * ms * (speed(v, j.axis) + rate * clampf(j.value - def.lower, -most, most)) - is * m.lower;
            m.lower += x;
            push(j, v, j.axis, x);
        }
        if (rope) oneSided(j, v, j.axis, j.axisMass, -1, def.length - j.value, m.upper, bias, q);
    }
    if (j.rows) {
        float x[6];
        for (int i = 0; i < j.rows; ++i) x[i] = -(speed(v, j.row[i]) + rate * j.error[i]) * ms;
        solveBlock(j, x);
        Vec3 P, A, B;
        for (int i = 0; i < j.rows; ++i) {
            const float dx = x[i] - is * m.row[i];
            m.row[i] += dx;
            P += j.row[i].n * dx; A += j.row[i].a * dx; B += j.row[i].b * dx;
        }
        push(j, v, P, A, B);
    }
    write(j, s, v);
}

}  // namespace

// ---------------------------------------------------------------- the step

template <class F>
void World::Data::eachJoint(F&& f) {
    for (size_t c = 0; c + 1 < jointColor.size(); ++c) {
        const int first = jointColor[c], n = jointColor[c + 1] - first;
        if (c == 63) { for (int i = 0; i < n; ++i) f(jointWork[size_t(first + i)]); continue; }  // did not fit into the colours
        runner().range(n, 8, [&](int b, int e, int) { for (int i = b; i < e; ++i) f(jointWork[size_t(first + i)]); });
    }
}

// The fastest a joint closes that was made, moved or limited anew far from where it should be, or that was
// torn open because a wall stopped one of its bodies and not the other. It used to jump there within two
// steps, at 50 to 160 m/s; and as the levers turn meanwhile, not all of that speed was taken back again: light
// parts got more than their whole energy as a present. Joints that a load pulls open keep their full
// strength: they need it.
constexpr float kCloseIn = 3, kTurnIn = 10;  // m/s, rad/s

Soft World::Data::jointSoft(float h) const { return makeSoft(minf(params->jointHertz, 0.25f / h), params->jointDampingRatio, h); }

void World::Data::prepareJoints(float h) {
    jointWork.clear();
    jointColor.assign(65, 0);
    if (jointCount == 0) return;
    const float scale = lastH > 0 ? h / lastH : 0.0f;
    std::vector<uint64_t>& used = solver.scratch(awakeBodies.size() + 1);
    list.clear();  // colour of each
    for (size_t i = 0; i < joints.size(); ++i) {
        Joint& jt = joints[i];
        if (!jt.alive) continue;
        jt.force = jt.torque = 0;
        const Body& A = bodies[size_t(jt.a)];
        const Body* B = jt.b >= 0 ? &bodies[size_t(jt.b)] : nullptr;
        const int ia = A.awake + 1, ib = B ? B->awake + 1 : 0;
        const bool da = ia && A.type == BodyType::Dynamic, db = ib && B->type == BodyType::Dynamic;
        if (!da && !db) continue;
        if (A.share != (B ? B->share : 1.0f)) jt.closing = true;  // one was stopped on its way, the other not
        JointWork j;
        j.joint = int32_t(i); j.a = ia; j.b = ib; j.def = &jt.def;
        const BodyFixed& fa = fixed[size_t(ia)];
        const BodyFixed& fb = fixed[size_t(ib)];
        j.mA = fa.invMass; j.mB = fb.invMass; j.IA = fa.I; j.IB = fb.I;
        j.alongA = massAlong(j.mA, A.lockLinear); j.alongB = massAlong(j.mB, B ? B->lockLinear : uint8_t(0));
        j.locks = A.lockLinear || (B && B->lockLinear);
        j.rA0 = mul(A.R, jt.localA);
        j.qA0 = A.q * jt.frameA;
        if (jt.def.type == JointType::Wheel && jt.steer != 0) j.qA0 = j.qA0 * axisAngle({1, 0, 0}, jt.steer);
        const DVec3 pa = moved(A.x, j.rA0);
        if (B) { j.rB0 = mul(B->R, jt.localB); j.qB0 = B->q * jt.frameB; j.d0 = between(pa, moved(B->x, j.rB0)); }
        else { j.qB0 = jt.frameB; j.d0 = between(pa, jt.worldPoint); }
        j.m = jt.mem;
        if (jt.def.springHertz > 0) { const float wh = 6.2831853f * minf(jt.def.springHertz * h, 0.5f); j.stiff = wh * (2 * maxf(jt.def.springDamping, 0) + wh); }
        if (scale != 1.0f) {
            for (float& x : j.m.row) x *= scale;
            for (float* x : {&j.m.lower, &j.m.upper, &j.m.motor, &j.m.spring, &j.m.cone, &j.m.twistLower, &j.m.twistUpper}) *x *= scale;
            j.m.turn = j.m.turn * scale;
        }
        const uint64_t taken = (da ? used[size_t(ia)] : 0) | (db ? used[size_t(ib)] : 0);
        int c = 0;
        while (c < 63 && ((taken >> c) & 1)) ++c;
        if (c < 63) { if (da) used[size_t(ia)] |= 1ULL << c; if (db) used[size_t(ib)] |= 1ULL << c; }
        list.push_back(c);
        ++jointColor[size_t(c) + 1];
        jointWork.push_back(j);
    }
    for (size_t c = 1; c < jointColor.size(); ++c) jointColor[c] += jointColor[c - 1];
    // by colour, keeping the order inside one
    list2.assign(jointColor.begin(), jointColor.end() - 1);  // where the next one of each colour goes
    jointSorted.resize(jointWork.size());
    for (size_t i = 0; i < jointWork.size(); ++i) jointSorted[size_t(list2[size_t(list[i])]++)] = jointWork[i];
    jointWork.swap(jointSorted);
    stats.joints = int(jointWork.size());
    const float rate = jointSoft(h).biasRate;
    jointReach = {kCloseIn / maxf(rate, 1e-3f), kTurnIn / maxf(rate, 1e-3f)};
    eachJoint([&](JointWork& j) {
        place(j, state.data());
        Joint& jt = joints[size_t(j.joint)];
        if (jt.closing) jt.closing = j.closing = curb(j, jointReach);
    });
}

void World::Data::warmJoints(bool first) {
    BodyState* s = state.data();
    eachJoint([&](JointWork& j) {
        const JointPush p = first ? total(j) : j.late;
        Velo v = read(j, s);
        push(j, v, p.P, p.A, p.B);
        write(j, s, v);
    });
}

// New levers and axes. The next sub-step starts from what the constraints pushed in this one
// (addVelocities), and that was done with the old levers: remember the difference for then.
// Pushing it right now would be wrong: it works like a brake on every swinging body.
void World::Data::moveJoints() {
    BodyState* s = state.data();
    eachJoint([&](JointWork& j) {
        const JointPush old = total(j);
        place(j, s);
        if (j.closing) curb(j, jointReach);
        const JointPush now = total(j);
        j.late = {now.P - old.P, now.T - old.T, now.A - old.A, now.B - old.B};
    });
}

void World::Data::solveJoints(float h, bool bias) {
    if (jointWork.empty()) return;
    Numbers base;
    base.h = h;
    base.invH = 1.0f / h;
    base.joint = jointSoft(h);
    base.most = jointReach;
    base.spring = {};
    BodyState* s = state.data();
    eachJoint([&](JointWork& j) {
        Numbers q = base;
        if (j.def->springHertz > 0) q.spring = makeSoft(minf(j.def->springHertz, 0.5f * base.invH), j.def->springDamping, h);
        solveOne(j, s, bias, q);
        if (!bias) { const JointPush p = total(j); j.sum.P += p.P; j.sum.T += p.T; j.sum.A += p.A; j.sum.B += p.B; }
    });
}

void World::Data::finishJoints(float dt) {
    const float k = 1.0f / dt;
    list.clear();
    for (const JointWork& j : jointWork) {
        Joint& jt = joints[size_t(j.joint)];
        const JointPush& p = j.sum;
        if (!finite(p.P) || !finite(p.T) || !finite(p.A) || !finite(p.B)) {  // a broken number must not come back in the next step
            jt.mem = {};
            jt.onB = jt.turnA = jt.turnB = {};
            continue;
        }
        jt.mem = j.m;
        jt.onB = j.sum.P * k;
        jt.turnA = j.sum.A * -k;
        jt.turnB = j.sum.B * k;
        jt.force = length(j.sum.P) * k;
        jt.torque = length(j.sum.T) * k;
        bodies[size_t(jt.a)].strain += jt.force * length(j.rA) + jt.torque;
        if (jt.b >= 0) bodies[size_t(jt.b)].strain += jt.force * length(j.rB) + jt.torque;
        if (jt.force > jt.def.breakForce || jt.torque > jt.def.breakTorque) list.push_back(j.joint);
    }
    std::sort(list.begin(), list.end());
    for (int32_t i : list) {
        const Joint& jt = joints[size_t(i)];
        breaks.push_back({makeId(i, jt.gen), jt.force, jt.torque});
    }
}

// ---------------------------------------------------------------- making and removing

namespace {
// Limits the wrong way round are meant the other way; a length is never negative (a joint that has to
// get shorter than nothing would pull for ever); and nothing is farther away than kLargest.
void tame(JointDef& d) {
    auto fit = [](float& v) { v = clampf(v, -kLargest, kLargest); };
    fit(d.motorSpeed); fit(d.springTarget); fit(d.length); fit(d.lower); fit(d.upper);
    if (d.lower > d.upper) std::swap(d.lower, d.upper);
    if (d.type == JointType::Distance) { d.lower = maxf(d.lower, 0); d.upper = maxf(d.upper, 0); }
    d.springDamping = clampf(d.springDamping, 0, kLargest);
    d.motorForce = maxf(d.motorForce, 0);
    d.maxForce = maxf(d.maxForce, 0);
    d.maxTorque = maxf(d.maxTorque, 0);
    d.breakForce = maxf(d.breakForce, 0);
    d.breakTorque = maxf(d.breakTorque, 0);
}
}  // namespace

int World::Data::newJoint(const JointDef& def) {
    if (!valid(def.bodyA) || (def.bodyB != -1 && !valid(def.bodyB)) || def.bodyA == def.bodyB) return -1;
    const bool wheel = def.type == JointType::Wheel;
    if (wheel && def.bodyB < 0) return -1;  // a wheel needs a car
    if (def.type > JointType::Motor || (freeJoints.empty() && joints.size() > size_t(kSlotMask))) return -1;
    for (float x : {def.lower, def.upper, def.motorForce, def.coneAngle, def.twistLower, def.twistUpper, def.maxForce, def.maxTorque, def.breakForce, def.breakTorque}) if (x != x) return -1;
    for (float x : {def.motorSpeed, def.springHertz, def.springDamping, def.springTarget, def.length}) if (!std::isfinite(x)) return -1;
    auto near = [&](int body, const DVec3& p) { return sound(p) && (body < 0 || soundOffset(between(bodies[size_t(slotOf(body))].x, p))); };
    if (!near(def.bodyA, def.anchorA) || !near(def.bodyB, def.type == JointType::Distance ? def.anchorB : def.anchorA)) return -1;
    int slot;
    if (!freeJoints.empty()) { slot = freeJoints.back(); freeJoints.pop_back(); }
    else { slot = int(joints.size()); joints.push_back({}); }
    const uint32_t gen = joints[size_t(slot)].gen;
    joints[size_t(slot)] = Joint{};
    Joint& j = joints[size_t(slot)];
    j.gen = gen;
    j.alive = true;
    j.def = def;
    tame(j.def);
    j.a = slotOf(wheel ? def.bodyB : def.bodyA);
    j.b = def.bodyB < 0 ? -1 : slotOf(wheel ? def.bodyA : def.bodyB);
    Body& A = bodies[size_t(j.a)];
    const DVec3 pb = def.type == JointType::Distance ? def.anchorB : def.anchorA;
    // the joint frame: x is the axis, for a wheel z is what it spins about
    Mat3 f;
    f.cx = normalize(def.axis);
    if (lengthSq(f.cx) == 0) f.cx = {0, 1, 0};
    if (def.type == JointType::Wheel) {
        f.cz = normalize(def.axis2 - f.cx * dot(def.axis2, f.cx));
        if (lengthSq(f.cz) == 0) basis(f.cx, f.cy, f.cz);
        f.cy = cross(f.cz, f.cx);
    } else basis(f.cx, f.cy, f.cz);
    const Quat w = toQuat(f);
    j.localA = tmul(A.R, between(A.x, def.anchorA));
    j.frameA = normalize(conj(A.q) * w);
    if (j.b >= 0) {
        Body& B = bodies[size_t(j.b)];
        j.localB = tmul(B.R, between(B.x, pb));
        j.frameB = normalize(conj(B.q) * w);
    } else { j.worldPoint = pb; j.frameB = w; }
    if (def.length < 0) j.def.length = length(between(def.anchorA, pb));
    auto link = [&](int body, int side) {
        Body& b = bodies[size_t(body)];
        const int32_t me = slot * 2 + side, head = b.joints;
        (side ? j.nextB : j.nextA) = head;
        if (head >= 0) { Joint& h = joints[size_t(head >> 1)]; ((head & 1) ? h.prevB : h.prevA) = me; }
        b.joints = me;
    };
    link(j.a, 0);
    if (j.b >= 0) link(j.b, 1);
    ++jointCount;
    wakeBody(j.a);
    if (j.b >= 0) {
        wakeBody(j.b);
        if (!def.collideConnected) {  // drop what they already have in common
            for (int32_t e = A.contacts; e >= 0;) {
                const Contact& c = contacts[size_t(e >> 1)];
                const int ci = e >> 1, other = (e & 1) ? c.bodyA : c.bodyB;
                e = (e & 1) ? c.nextB : c.nextA;
                if (other == j.b) destroyContact(ci, false);
            }
        }
    }
    return makeId(slot, gen);
}

void World::Data::unlinkJoint(int slot) {
    Joint& j = joints[size_t(slot)];
    if (!j.alive) return;
    const int a = j.a, b = j.b;
    const bool ignored = !j.def.collideConnected;
    auto cut = [&](int body, int side) {
        const int32_t next = side ? j.nextB : j.nextA, prev = side ? j.prevB : j.prevA;
        if (next >= 0) { Joint& n = joints[size_t(next >> 1)]; ((next & 1) ? n.prevB : n.prevA) = prev; }
        if (prev >= 0) { Joint& p = joints[size_t(prev >> 1)]; ((prev & 1) ? p.nextB : p.nextA) = next; }
        else bodies[size_t(body)].joints = next;
    };
    cut(a, 0);
    if (b >= 0) cut(b, 1);
    const uint32_t gen = j.gen + 1;
    j = Joint{};
    j.gen = gen;
    freeJoints.push_back(slot);
    --jointCount;
    wakeBody(a);
    if (b >= 0) {
        wakeBody(b);
        if (ignored)  // from now on they may meet
            for (int32_t s = bodies[size_t(a)].shape; s >= 0; s = shapes[size_t(s)].next) queueShape(s);
    }
}

// ---------------------------------------------------------------- the public side

namespace {
int jointSlot(const World::Data& d, int id) {
    const int s = slotOf(id);
    return id >= 0 && size_t(s) < d.joints.size() && d.joints[size_t(s)].alive && makeId(s, d.joints[size_t(s)].gen) == id ? s : -1;
}
}  // namespace

int World::createJoint(const JointDef& def) { return d_->newJoint(def); }
int World::createBallJoint(int a, int b, const DVec3& anchor) {
    JointDef d; d.type = JointType::Ball; d.bodyA = a; d.bodyB = b; d.anchorA = anchor;
    return d_->newJoint(d);
}
int World::createHingeJoint(int a, int b, const DVec3& anchor, Vec3 axis) {
    JointDef d; d.type = JointType::Hinge; d.bodyA = a; d.bodyB = b; d.anchorA = anchor; d.axis = axis;
    return d_->newJoint(d);
}
int World::createWeldJoint(int a, int b, const DVec3& anchor) {
    JointDef d; d.type = JointType::Weld; d.bodyA = a; d.bodyB = b; d.anchorA = anchor;
    return d_->newJoint(d);
}
int World::createDistanceJoint(int a, int b, const DVec3& pa, const DVec3& pb, float len, bool rope) {
    JointDef d; d.type = JointType::Distance; d.bodyA = a; d.bodyB = b; d.anchorA = pa; d.anchorB = pb; d.length = len; d.rope = rope;
    return d_->newJoint(d);
}
void World::destroyJoint(int joint) { const int s = jointSlot(*d_, joint); if (s >= 0) d_->unlinkJoint(s); }
bool World::jointAlive(int joint) const { return jointSlot(*d_, joint) >= 0; }
int World::jointCount() const { return d_->jointCount; }

namespace {
Vec3 anchorOf(const World::Data& d, const Joint& j, bool second) {
    const int32_t body = second ? j.b : j.a;
    if (body < 0) return toVec3(j.worldPoint);
    const Body& b = d.bodies[size_t(body)];
    return toVec3(moved(b.x, mul(b.R, second ? j.localB : j.localA)));
}
}  // namespace
Vec3 World::jointAnchorA(int joint) const {
    const int s = jointSlot(*d_, joint);
    return s < 0 ? Vec3{} : anchorOf(*d_, d_->joints[size_t(s)], d_->joints[size_t(s)].def.type == JointType::Wheel);
}
Vec3 World::jointAnchorB(int joint) const {
    const int s = jointSlot(*d_, joint);
    return s < 0 ? Vec3{} : anchorOf(*d_, d_->joints[size_t(s)], d_->joints[size_t(s)].def.type != JointType::Wheel);
}
float World::jointPosition(int joint) const {
    const int s = jointSlot(*d_, joint);
    if (s < 0) return 0;
    const Joint& j = d_->joints[size_t(s)];
    const Body& A = d_->bodies[size_t(j.a)];
    const Quat qa = A.q * j.frameA, qb = j.b < 0 ? j.frameB : d_->bodies[size_t(j.b)].q * j.frameB;
    const DVec3 pa = moved(A.x, mul(A.R, j.localA));
    const Vec3 d = between(pa, j.b < 0 ? j.worldPoint : moved(d_->bodies[size_t(j.b)].x, mul(d_->bodies[size_t(j.b)].R, j.localB)));
    switch (j.def.type) {
        case JointType::Hinge: return -twistOf(conj(qa) * qb);
        case JointType::Slider: return -dot(d, rotate(qa, {1, 0, 0}));
        case JointType::Wheel: return dot(d, rotate(qa, {1, 0, 0}));
        case JointType::Ball: { const Vec3 x = rotate(qa, {1, 0, 0}), y = rotate(qb, {1, 0, 0}); return det::atan2(length(cross(x, y)), dot(x, y)); }
        default: return length(d);
    }
}
void World::setJointMotor(int joint, bool on, float speedNow, float maxForce) {
    const int s = jointSlot(*d_, joint);
    if (s < 0 || !std::isfinite(speedNow) || maxForce != maxForce) return;
    maxForce = maxf(maxForce, 0);
    Joint& j = d_->joints[size_t(s)];
    if (j.def.motor == on && j.def.motorSpeed == speedNow && j.def.motorForce == maxForce) return;
    j.def.motor = on; j.def.motorSpeed = speedNow; j.def.motorForce = maxForce;
    tame(j.def);
    if (!on) j.mem.motor = 0;
    d_->wakeBody(j.a);
    d_->wakeBody(j.b);
}
void World::setJointLimit(int joint, bool on, float lower, float upper) {
    const int s = jointSlot(*d_, joint);
    if (s < 0 || lower != lower || upper != upper) return;
    Joint& j = d_->joints[size_t(s)];
    if (j.def.limit == on && j.def.lower == lower && j.def.upper == upper) return;
    j.def.limit = on; j.def.lower = lower; j.def.upper = upper;
    tame(j.def);
    j.mem.lower = j.mem.upper = 0;
    j.closing = true;
    d_->wakeBody(j.a);
    d_->wakeBody(j.b);
}
void World::setJointSpring(int joint, float hertz, float damping, float target) {
    const int s = jointSlot(*d_, joint);
    if (s < 0 || !std::isfinite(hertz) || !std::isfinite(damping) || !std::isfinite(target)) return;
    damping = maxf(damping, 0);
    Joint& j = d_->joints[size_t(s)];
    if (j.def.springHertz == hertz && j.def.springDamping == damping && j.def.springTarget == target) return;
    j.def.springHertz = hertz; j.def.springDamping = damping; j.def.springTarget = target;
    if (j.def.type == JointType::Distance && target > 0) j.def.length = target;
    tame(j.def);
    if (hertz <= 0) { j.mem.spring = 0; j.mem.turn = {}; }
    d_->wakeBody(j.a);
    d_->wakeBody(j.b);
}
void World::setMotorTarget(int joint, const DVec3& position, Quat rotation) {
    const int s = jointSlot(*d_, joint);
    if (s < 0 || !sound(position)) return;
    Joint& j = d_->joints[size_t(s)];
    if (j.def.type != JointType::Motor) return;
    const Body& A = d_->bodies[size_t(j.a)];
    // frameA is given in core axes; the user speaks about the body frame
    const Quat f = normalize(sane(rotation) * A.axes * j.frameA);
    if (j.b < 0) { j.worldPoint = position; j.frameB = f; }
    else {
        const Body& B = d_->bodies[size_t(j.b)];
        j.localB = tmul(B.R, between(B.x, position));
        j.frameB = normalize(conj(B.q) * f);
    }
    d_->wakeBody(j.a);
    d_->wakeBody(j.b);
}
void World::setWheelSteer(int joint, float angle) {
    const int s = jointSlot(*d_, joint);
    if (s < 0 || !std::isfinite(angle) || d_->joints[size_t(s)].def.type != JointType::Wheel || d_->joints[size_t(s)].steer == angle) return;
    d_->joints[size_t(s)].steer = angle;
    d_->wakeBody(d_->joints[size_t(s)].a);
    d_->wakeBody(d_->joints[size_t(s)].b);
}
float World::jointForce(int joint) const { const int s = jointSlot(*d_, joint); return s < 0 ? 0 : d_->joints[size_t(s)].force; }
float World::jointTorque(int joint) const { const int s = jointSlot(*d_, joint); return s < 0 ? 0 : d_->joints[size_t(s)].torque; }

}  // namespace d3::phys::dim3
