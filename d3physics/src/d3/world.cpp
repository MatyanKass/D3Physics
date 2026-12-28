// D3 Physics 3D: the step, and the public face of World.
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>

#include "d3/core/hash.h"
#include "world_impl.h"

namespace d3::phys::dim3 {

namespace {
Jobs& alone() { static Jobs one(1); return one; }
inline Vec3 v3(const float* p) { return {p[0], p[1], p[2]}; }
inline void put(float* p, Vec3 v) { p[0] = v.x; p[1] = v.y; p[2] = v.z; }
inline Vec3 without(Vec3 v, uint8_t locked) { return {(locked & 1) ? 0 : v.x, (locked & 2) ? 0 : v.y, (locked & 4) ? 0 : v.z}; }
inline Vec3 capped(Vec3 v, float most) {
    float l2 = lengthSq(v);
    if (!(l2 < 1e30f)) {  // the square may not fit into a float
        v = finite(v) ? v * 1e-20f : Vec3{};
        l2 = lengthSq(v);
        return l2 > 0 ? v * (most / std::sqrt(l2)) : v;
    }
    return l2 > most * most ? v * (most / std::sqrt(l2)) : v;
}
constexpr float kAhead = 4;          // steps
constexpr int kRenew = 2;           // a new tree when 1/kRenew of the boxes left their place
constexpr float kMostTurn = 2.0e4f;  // rad/s, only to keep numbers finite

// Anybody may write anything into the parameters.
void tame(WorldParams& p) {
    static const WorldParams usual;
    if (!finite(p.gravity)) p.gravity = usual.gravity;
    p.substeps = std::clamp(p.substeps, 1, 64);
    if (!(std::fabs(p.groundHeight) <= kLargest)) p.groundHeight = usual.groundHeight;
    auto fix = [](float& v, float lo, float hi, float otherwise) { v = within(v, lo, hi, otherwise); };
    fix(p.contactHertz, 0, 1e6f, usual.contactHertz);
    fix(p.contactDampingRatio, 0, 1e6f, usual.contactDampingRatio);
    fix(p.contactPushout, 0, 1e6f, usual.contactPushout);
    fix(p.linearSlop, 0, 1, usual.linearSlop);
    fix(p.speculativeDistance, 0, 10, usual.speculativeDistance);
    fix(p.restitutionThreshold, 0, 1e30f, usual.restitutionThreshold);
    fix(p.groundFriction, 0, kLargest, usual.groundFriction);
    fix(p.groundRestitution, 0, kLargest, usual.groundRestitution);
    fix(p.jointHertz, 0, 1e6f, usual.jointHertz);
    fix(p.jointDampingRatio, 0, 1e6f, usual.jointDampingRatio);
    fix(p.sleepLinear, 0, 1e6f, usual.sleepLinear);
    fix(p.sleepAngular, 0, 1e6f, usual.sleepAngular);
    fix(p.timeToSleep, 0, 1e30f, usual.timeToSleep);
    fix(p.fastFraction, 0, 1e6f, usual.fastFraction);
    fix(p.hitSpeed, 0, 1e30f, usual.hitSpeed);
    fix(p.maxLinearSpeed, 1e-3f, 1e6f, usual.maxLinearSpeed);
}
}  // namespace

Jobs& World::Data::runner() const { return jobs ? *jobs : alone(); }

// ---------------------------------------------------------------- the step

// The spin of an uneven body is taken from its angular momentum L in a guessed orientation. Beyond half a radian
// per step the guess may be any orientation, and a wrong one means up to 17 times the energy. So a fast body
// changes its spin from `was` to `w` only if that leaves the energy as it was, which a top on its axis passes at
// any speed, and what the change adds within the tolerance is taken off again. A tumbling plank keeps its spin.
// (R, invI: the orientation in which w is left if nothing changes it again; its energy counts there too.)
inline bool soundSpin(Vec3 was, Vec3& w, Vec3 L, float dt, const Mat3& R, Vec3 invI) {
    if (maxf(lengthSq(was), lengthSq(w)) * dt * dt < 0.25f) return true;
    const float had = dot(was, L), by = dot(w, L);  // twice the energy, J
    const Vec3 b = tmul(R, w);
    const float left = b.x * b.x / invI.x + b.y * b.y / invI.y + b.z * b.z / invI.z, has = maxf(by, left);
    if (!(has <= 1.02f * had && minf(by, left) >= 0.98f * had)) return false;
    if (has > had) w = w * std::sqrt(had / has);
    return true;
}

void World::Data::prepareBodies(float dt, float h) {
    const size_t n = awakeBodies.size();
    if (state.size() < n + 1) { state.resize(n + 1 + n / 4); fixed.resize(state.size()); drive.resize(state.size()); }
    state[0] = {}; drive[0] = {};
    fixed[0] = {}; fixed[0].I = {}; fixed[0].invMass = 0;
    const WorldParams& p = *params;
    runner().range(int(n), 128, [&](int first, int last, int) {
        for (int k = first; k < last; ++k) {
            Body& b = bodies[size_t(awakeBodies[size_t(k)])];
            BodyState& s = state[size_t(k) + 1];
            BodyFixed& f = fixed[size_t(k) + 1];
            BodyDrive& d = drive[size_t(k) + 1];
            s = {};
            d = {};
            d.dv[3] = d.dw[3] = 1;
            f.R = b.R;
            f.I = {};
            f.invMass = 0;
            b.spins = false;
            const float strain = b.strain;
            b.strain = 0;
            b.lastForce = b.force;
            if (b.type != BodyType::Dynamic) {  // goes wherever it is told, however fast, as long as the numbers last
                b.v = capped(b.v, float(kFarthest) / dt);
                b.w = capped(b.w, maxf(kMostTurn, 4 / dt));
                put(s.v, b.v);
                put(s.w, b.w);
                continue;
            }
            if (b.lockLinear | b.lockAngular) { b.v = without(b.v, b.lockLinear); b.w = without(b.w, b.lockAngular); }
            b.v = capped(b.v, p.maxLinearSpeed);
            Vec3 w = capped(b.w, kMostTurn);
            // A light body between strong pulls: when it turns, their levers change, which acts like a
            // spring of `strain` N*m/rad. A spring faster than the sub-step explodes, so the body
            // resists as if it were just heavy enough to turn (a diagonal bound of the geometric stiffness).
            const float least = strain * h * h;
            auto held = [&](float inv) { return inv * least > 1 ? 1 / least : inv; };
            const Vec3 invI{held(b.invI.x), held(b.invI.y), held(b.invI.z)};
            const bool strained = invI.x < b.invI.x || invI.y < b.invI.y || invI.z < b.invI.z;
            if (b.uneven == 0) f.I = {invI.x, invI.x, invI.x, 0, 0, 0};
            else {
                // The spin of an uneven body changes by itself while its angular momentum L stays:
                // take the orientation half way through the step and the spin that L gives there.
                if (p.gyroscopic && !strained && lengthSq(w) * b.uneven * dt > 1e-5f && !b.lockAngular) {
                    const Vec3 l = tmul(b.R, w), L = mul(b.R, Vec3{l.x / b.invI.x, l.y / b.invI.y, l.z / b.invI.z});
                    const Vec3 now = w;
                    for (int it = 0; it < 2; ++it) {
                        f.R = toMat3(turned(b.q, w * (0.5f * dt)));
                        w = mul(f.R, dim3::mul(tmul(f.R, L), b.invI));
                    }
                    b.spins = soundSpin(now, w, L, dt, b.R, b.invI);
                    if (!b.spins) { w = now; f.R = b.R; }
                }
                f.I = turnedDiagonal(f.R, invI);
            }
            if (b.lockAngular) {
                if (b.lockAngular & 1) f.I.xx = f.I.xy = f.I.xz = 0;
                if (b.lockAngular & 2) f.I.yy = f.I.xy = f.I.yz = 0;
                if (b.lockAngular & 4) f.I.zz = f.I.xz = f.I.yz = 0;
            }
            f.invMass = b.lockLinear == 7 ? 0 : b.invMass;  // locked all round: as heavy as the world
            put(s.v, b.v);
            put(s.w, w);
            const float kv = 1.0f / (1.0f + h * b.linearDamping), kw = 1.0f / (1.0f + h * b.angularDamping);
            put(d.dv, without(capped((p.gravity * b.gravityScale + b.force * b.invMass) * (h * kv), p.maxLinearSpeed), b.lockLinear));
            put(d.dw, capped(mul(f.I, b.torque) * (h * kw), kMostTurn));
            d.dv[3] = kv;
            d.dw[3] = kw;
        }
    });
}

// What the constraints did in the last sub-step (v - v0) is done again right away: the Jacobians
// are the same during the whole step, so this is exactly the usual warm start, for free.
void World::Data::addVelocities(bool first) {
    using namespace simd;
    const M4 keep = set(1, 1, 1, 0) > zero();
    runner().range(int(awakeBodies.size()), 2048, [&](int b, int e, int) {
        for (int k = b + 1; k <= e; ++k) {
            BodyState& s = state[size_t(k)];
            BodyDrive& d = drive[size_t(k)];
            const F4 v = load(s.v), w = load(s.w);
            const F4 v0 = maskz(keep, v * splat(d.dv[3]) + load(d.dv)), w0 = maskz(keep, w * splat(d.dw[3]) + load(d.dw));
            if (first) { store(s.v, v0); store(s.w, w0); }
            else { store(s.v, v0 + (v - load(d.v0))); store(s.w, w0 + (w - load(d.w0))); }
            store(d.v0, v0);
            store(d.w0, w0);
        }
    });
}

void World::Data::addPositions(float h) {
    using namespace simd;
    if (anyLocks)
        for (size_t k = 0; k < awakeBodies.size(); ++k) {
            const Body& b = bodies[size_t(awakeBodies[k])];
            if (b.lockLinear) put(state[k + 1].v, without(v3(state[k + 1].v), b.lockLinear));
        }
    const F4 hh = splat(h);
    runner().range(int(awakeBodies.size()), 2048, [&](int b, int e, int) {
        for (int k = b + 1; k <= e; ++k) {
            BodyState& s = state[size_t(k)];
            store(s.dp, load(s.dp) + load(s.v) * hh);
            store(s.dr, load(s.dr) + load(s.w) * hh);
        }
    });
}

// Which share of `move` can the body go before it hits something? 1: all of it. `along`: how the
// obstacle moves in this step.
float World::Data::sweepBody(int slot, const DVec3& from, Quat q, Vec3 move, bool amongMoving, Vec3* along, Vec3* normal) const {
    const Body& b = bodies[size_t(slot)];
    float best = 1;
    for (int32_t i = b.shape; i >= 0; i = shapes[size_t(i)].next) {
        const Shape& s = shapes[size_t(i)];
        if (s.sensor || s.c.type > ShapeType::Hull) continue;
        const DVec3 at = moved(from, rotate(q, s.local.p));
        const Quat turn = q * s.local.q;
        auto visit = [&](int32_t o) -> float {
            const Shape& t = shapes[size_t(o)];
            const Body& tb = bodies[size_t(t.body)];
            if (t.sensor || !shouldCollide(i, o)) return best;
            Moving m{&s.c, at, turn, move, 1};
            Vec3 d;
            if (amongMoving) {
                // doors and lifts stop every fast body, other bodies only a bullet; seen from the obstacle
                if (tb.type == BodyType::Dynamic && (!b.bullet || tb.bullet)) return best;
                d = v3(state[size_t(tb.awake) + 1].dp);
                m.at = moved(at, d);
                m.move = move - d;
            }
            // What was close at the start of the step is a contact, and the solver takes care of it:
            // stopping the body there again would freeze whatever rolls or topples over an edge (the
            // sweep knows nothing of its rotation). So only a smaller copy must stay outside, and if
            // that touches too, the middle.
            for (float size : {1.0f, 0.7f, 0.001f}) {
                RayCastOut r;
                m.shrink = size;
                if (!castShape(m, t, tb, best, r)) return best;
                const float into = -dot(r.normal, m.move);  // 0 when they overlap for good: then it must get out by itself
                const bool last = size < 0.1f;
                if ((r.fraction > 0 || last) && into <= params->linearSlop) return best;  // it slides along
                if (!last && (r.fraction <= 0 || (size == 1 && r.fraction * into <= params->speculativeDistance))) continue;
                best = minf(best, r.fraction);
                if (along) *along = d;
                if (normal) *normal = r.normal;
                break;
            }
            return maxf(best, 1e-30f);
        };
        const Aabb box = boxOf(s.c, at, turn);
        const Vec3 o = center(box), e = (box.hi - box.lo) * 0.5f;
        // a plane may be moving, too: then another thread is just placing it, and it waits for the second pass
        for (int32_t p : planes) if ((bodies[size_t(shapes[size_t(p)].body)].awake >= 0) == amongMoving) visit(p);
        if (amongMoving) moving.ray(o, move, best, e + (b.bullet ? shiftAll : shiftKinematic), visit);
        else {
            still.ray(o, move, best, e, visit);
        }
    }
    return best;
}

void World::Data::finishBodies(float dt) {
    const WorldParams& p = *params;
    const int n = int(awakeBodies.size());
    constexpr int kGrain = 64;
    const int chunks = (n + kGrain - 1) / kGrain;
    if (int(listChunks.size()) < chunks) { listChunks.resize(size_t(chunks)); fastChunks.resize(size_t(chunks)); }
    const float lin2 = p.sleepLinear * p.sleepLinear * dt * dt, ang2 = p.sleepAngular * p.sleepAngular * dt * dt;
    const float steps = maxf(p.timeToSleep, dt) / dt, window = steps * steps;
    constexpr float kRattle = 25;  // 5 times the threshold speed, squared
    auto place = [&](Body& b, const DVec3& from, Quat q, Vec3 dp, Vec3 dr, float share) {
        b.share = share;
        b.x = moved(from, share < 1 ? dp * share : dp);
        if (!sound(b.x)) b.x = from;  // the end of the world
        b.q = turned(q, share < 1 ? dr * share : dr);
        b.R = toMat3(b.q);
    };
    auto boxes = [&](Body& b, std::vector<int32_t>& out) {
        for (int32_t i = b.shape; i >= 0; i = shapes[size_t(i)].next) {
            Shape& s = shapes[size_t(i)];
            if (s.leaf < 0) continue;
            const Aabb box = shapeBox(s, b);
            if (contains(s.fat, box)) continue;
            // a box longer in the direction of the motion lasts for several steps
            const float size = 0.5f * maxf(box.hi.x - box.lo.x, maxf(box.hi.y - box.lo.y, box.hi.z - box.lo.z));
            const Vec3 ahead = capped(b.v * (kAhead * dt), size + 2 * s.margin);
            s.fat = grown(box, s.margin);
            s.fat.lo += vmin(ahead, {});
            s.fat.hi += vmax(ahead, {});
            out.push_back(i);
        }
    };
    sweptIn.assign(size_t(chunks), 0);
    runner().chunks(n, kGrain, [&](int chunk, int first, int last, int) {
        std::vector<int32_t>& out = listChunks[size_t(chunk)];
        std::vector<int32_t>& later = fastChunks[size_t(chunk)];
        out.clear();
        later.clear();
        for (int k = first; k < last; ++k) {
            const int slot = awakeBodies[size_t(k)];
            Body& b = bodies[size_t(slot)];
            BodyState& s = state[size_t(k) + 1];
            Vec3 dp = v3(s.dp), dr = v3(s.dr), v = v3(s.v), w = v3(s.w);
            if (!(lengthSq(dp) + lengthSq(dr) + lengthSq(v) + lengthSq(w) < 1e30f)) {  // a broken number must not spread
                dp = dr = v = w = {};
                put(s.dp, dp);  // others look here in the second pass
                put(s.dr, dr);
            }
            b.force = b.torque = {};
            if (b.type != BodyType::Dynamic) {
                place(b, b.x, b.q, dp, dr, 1);
                if (lengthSq(b.v) + lengthSq(b.w) == 0) b.sleepTime += dt; else b.sleepTime = 0;
                boxes(b, out);
                continue;
            }
            const DVec3 from = b.x;
            const Quat q = b.q;
            const Vec3 L = b.spins ? tmul(fixed[size_t(k) + 1].R, w) : Vec3{};
            float share = 1;
            if (p.continuous) {
                const float limit = p.fastFraction * b.inner;
                if (lengthSq(dp) > limit * limit) {
                    Vec3 normal;
                    share = sweepBody(slot, from, q, dp, false, nullptr, &normal);
                    ++sweptIn[size_t(chunk)];
                    // A thin body can turn into an edge until its middle is about to enter. Stopped there, it
                    // would neither turn out again nor be pushed out by the solver, for many steps. So the
                    // second time in a row it slides along the surface and turns as it wants to.
                    const bool again = b.blocked;
                    b.blocked = share < 0.1f;
                    if (b.blocked && again) {
                        dp = dp - normal * minf(dot(dp, normal), 0.0f);
                        dp = dp * sweepBody(slot, from, q, dp, false);
                        put(s.dp, dp);
                        share = 1;
                    }
                    if (b.bullet || kinematics > 0) { s.dp[3] = share; later.push_back(k); }
                } else b.blocked = false;
            }
            place(b, from, q, dp, dr, share);
            b.v = without(capped(v, p.maxLinearSpeed), b.lockLinear);
            if (b.spins) {  // back to the spin that this angular momentum means in the new orientation
                const Vec3 inBody{L.x / b.invI.x, L.y / b.invI.y, L.z / b.invI.z}, l = mul(fixed[size_t(k) + 1].R, inBody);
                Vec3 next = mul(b.R, dim3::mul(tmul(b.R, l), b.invI));
                if (soundSpin(w, next, l, dt, b.R, b.invI)) w = next;
            }
            b.w = w;
            // Still is what gets nowhere: since it was last disturbed it went less than a body at the
            // threshold speed goes in timeToSleep. The speed itself says little in a wedged pile, where a
            // body may rattle within a tenth of a millimetre, or have a speed left over from the last pass
            // of the solver that the next sub-step takes away again, for ever. It only must not be large.
            const Vec3 gone = between(b.restX, b.x);
            const Quat turn = conj(b.restQ) * b.q;
            const float w2 = lengthSq(dr), t2 = 4 * (turn.x * turn.x + turn.y * turn.y + turn.z * turn.z), o2 = b.outer * b.outer * 0.25f;
            // What only hangs from joints does not rattle. It turns back, and near that point it gets nowhere, too.
            const float rattle = b.joints >= 0 && b.contacts < 0 ? 1.0f : kRattle;
            const bool calm = lengthSq(dp) < rattle * lin2 && w2 < rattle * ang2 && w2 * o2 < rattle * lin2 &&
                              lengthSq(gone) < lin2 * window && t2 < ang2 * window && t2 * o2 < lin2 * window;
            if (calm) b.sleepTime += dt;
            else { b.sleepTime = 0; b.restX = b.x; b.restQ = b.q; }
            boxes(b, out);
        }
    });
    int count = 0;
    for (int c = 0; c < chunks; ++c) { count += int(listChunks[size_t(c)].size()); stats.swept += sweptIn[size_t(c)]; }
    // Many boxes moved: a new tree is cheaper than moving them one by one, and it is a better one.
    // In between, a box that left its place only widens its branch.
    const bool many = count > 64 && count * 16 > moving.count();
    const bool renew = many ? (moving.wear() + count) * kRenew > moving.count() : moving.wear() > 3 * moving.count() + 64;
    for (int c = 0; c < chunks; ++c)
        for (int32_t i : listChunks[size_t(c)]) {
            const Shape& s = shapes[size_t(i)];
            if (renew) moving.prepare(s.leaf, s.fat);
            else if (many) moving.enlarge(s.leaf, s.fat);
            else moving.move(s.leaf, s.fat);
            queueShape(i);
        }
    if (renew) moving.rebuild(&runner());

    // second pass for what may hit something that moves; one after another, in order
    shiftKinematic = shiftAll = {};
    bool some = false;
    for (int c = 0; c < chunks; ++c) some = some || !fastChunks[size_t(c)].empty();
    if (some)  // the boxes in the tree are those after the step: look as far around as they may have come from
        for (int k = 0; k < n; ++k) {
            const Vec3 d = v3(state[size_t(k) + 1].dp), a{std::fabs(d.x), std::fabs(d.y), std::fabs(d.z)};
            if (!finite(a)) continue;
            shiftAll = vmax(shiftAll, a);
            if (bodies[size_t(awakeBodies[size_t(k)])].type == BodyType::Kinematic) shiftKinematic = vmax(shiftKinematic, a);
        }
    for (int c = 0; c < chunks; ++c)
        for (int32_t k : fastChunks[size_t(c)]) {
            const int slot = awakeBodies[size_t(k)];
            Body& b = bodies[size_t(slot)];
            // the way that is left after the first pass; from where it started
            const float gone = state[size_t(k) + 1].dp[3];
            const Vec3 dp = v3(state[size_t(k) + 1].dp) * gone, dr = v3(state[size_t(k) + 1].dr) * gone;
            const Quat q = turned(b.q, -dr);
            const DVec3 from = moved(b.x, -dp);
            Vec3 along;
            const float share = sweepBody(slot, from, q, dp, true, &along);
            if (share >= 1) continue;
            place(b, from, q, dp, dr, share);
            b.share = gone * share;  // of the whole step, for its crew
            // the obstacle has already gone on to its place at the end of the step and takes the body along
            along = along * (1 - share);
            b.x = moved(b.x, along * sweepBody(slot, b.x, b.q, along, false));
            list.clear();
            boxes(b, list);
            for (int32_t i : list) { moving.move(shapes[size_t(i)].leaf, shapes[size_t(i)].fat); queueShape(i); }
        }
}

// One part of a crew was stopped on the way: the others stop at the same moment. Limbs that land one
// after the other may cost it some time, but next to an edge one limb can be stopped again and again;
// the whole thing would hang in the air, where gravity goes on making it faster. So only so much time
// may be lost: one step, and 0.4 of every further one.
void World::Data::stopCrews() {
    bool any = false;
    for (int32_t k : awakeBodies) { const Body& b = bodies[size_t(k)]; if (b.crew >= 0) { bodies[size_t(b.crew)].least = 1; any = true; } }
    if (!any) return;
    auto in = [](const Body& b) { return b.crew >= 0 && b.type == BodyType::Dynamic; };
    for (int32_t k : awakeBodies) { const Body& b = bodies[size_t(k)]; if (in(b)) { float& least = bodies[size_t(b.crew)].least; least = minf(least, b.share); } }
    for (size_t k = 0; k < awakeBodies.size(); ++k) {
        Body& b = bodies[size_t(awakeBodies[k])];
        if (!in(b)) continue;
        const float least = bodies[size_t(b.crew)].least;
        b.lost = maxf(b.lost - 0.4f, 0.0f);
        const float stop = maxf(least, minf(b.lost, 1.0f));
        b.lost += 1 - stop;
        const float back = stop - b.share;
        if (back >= 0) continue;
        b.x = moved(b.x, v3(state[k + 1].dp) * back);
        b.q = turned(b.q, v3(state[k + 1].dr) * back);
        b.R = toMat3(b.q);
        b.share += back;
        for (int32_t i = b.shape; i >= 0; i = shapes[size_t(i)].next) {
            Shape& s = shapes[size_t(i)];
            if (s.leaf < 0) continue;
            const Aabb box = shapeBox(s, b);
            if (contains(s.fat, box)) continue;
            s.fat = grown(box, s.margin);
            moving.move(s.leaf, s.fat);
            queueShape(i);
        }
    }
}

void World::Data::step(float dt) {
    using Clock = std::chrono::steady_clock;
    if (!(dt > 1e-6f)) return;
    dt = minf(dt, 1);
    tame(*params);
    const Jobs::Step awake(jobs);
    auto ms = [](Clock::time_point a, Clock::time_point b) { return std::chrono::duration<float, std::milli>(b - a).count(); };
    const auto t0 = Clock::now();
    stats = {};
    begins.clear(); hits.clear(); breaks.clear(); ends.clear(); sensorEvents.clear();
    ends.swap(laterEnds);
    sensorEvents.swap(laterSensors);
    inStep = true;

    syncGround();
    if (!heldBodies.empty() && (steps & 7) == 0) wakeHeld();
    tidy();
    // waking bodies between the steps must not allocate: these lists can never outgrow the scene
    still.makeRoom(); moving.makeRoom();
    awakeBodies.reserve(bodies.capacity()); awakeContacts.reserve(contacts.capacity()); seekers.reserve(shapes.capacity());
    if (still.wear() > still.count() / 4 + 32) still.rebuild(&runner());
    updatePairs();
    const auto t1 = Clock::now();
    collideAll();
    tidy();
    const auto t2 = Clock::now();

    const int n = std::max(1, params->substeps);
    const float h = dt / float(n);
    kinematics = 0;
    for (int32_t b : awakeBodies) kinematics += bodies[size_t(b)].type == BodyType::Kinematic;
    prepareBodies(dt, h);
    prepareJoints(h);
    solver.build(*this, h);
    BodyState* s = state.data();
    Jobs& run = runner();
    for (int i = 0; i < n; ++i) {
        addVelocities(i == 0);
        if (!jointWork.empty()) warmJoints(i == 0);
        if (i == 0) solver.warm(s, run);
        solveJoints(h, true);
        solver.solve(s, run, true);
        addPositions(h);
        if (!jointWork.empty()) moveJoints();
        solveJoints(h, false);
        solver.solve(s, run, false);
    }
    solver.bounce(s, run, params->restitutionThreshold);
    solver.store(*this);
    finishJoints(dt);
    lastH = h;
    const auto t3 = Clock::now();

    finishBodies(dt);
    stopCrews();
    for (const JointBreakEvent& e : breaks) unlinkJoint(slotOf(e.joint));  // only now: it may wake a body that has no state in this step
    contactEvents();
    updateSleep(dt);
    tidy();
    time += dt;
    ++steps;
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
    if (!d_) d_ = std::make_unique<Data>();
    *d_ = *o.d_;
    d_->params = &params;
    return *this;
}
World::World(World&& o) noexcept : params(o.params), d_(std::move(o.d_)) { if (d_) d_->params = &params; }
World& World::operator=(World&& o) noexcept {
    params = o.params;
    d_ = std::move(o.d_);
    if (d_) d_->params = &params;
    return *this;
}
Jobs* World::jobs() const { return d_->jobs; }
void World::setJobs(Jobs* jobs) { d_->jobs = jobs; }
void World::step(float dt) { d_->step(dt); }

// ---------------------------------------------------------------- bodies and shapes

int World::createBody(const BodyDef& def) { const int s = d_->newBody(def); return s < 0 ? -1 : d_->bodyId(s); }
void World::destroyBody(int b) { if (d_->valid(b)) d_->freeBody(slotOf(b)); }
bool World::alive(int b) const { return d_->valid(b); }
int World::bodyCount() const { return d_->bodyCount; }
std::vector<int> World::bodies() const {
    std::vector<int> out;
    out.reserve(size_t(d_->bodyCount));
    for (size_t i = 0; i < d_->bodies.size(); ++i) if (d_->bodies[i].alive && int(i) != d_->groundBody) out.push_back(d_->bodyId(int(i)));
    return out;
}

namespace {
ShapeDef shapeOf(const BodyDef& b) {
    ShapeDef s;
    s.density = b.density; s.friction = b.friction; s.restitution = b.restitution; s.rollingResistance = b.rollingResistance;
    s.sensor = b.sensor; s.material = b.material; s.filter = b.filter; s.userData = b.userData;
    return s;
}
bool good(float v) { return v > 0 && std::isfinite(v); }
int attach(World::Data& d, int body, const ShapeDef& def, Shape&& s) {
    if (!d.valid(body)) return -1;
    const int slot = slotOf(body);
    // a surface has no volume: nothing that is moved by forces can be made of it
    if (s.c.type > ShapeType::Hull && d.bodies[size_t(slot)].type == BodyType::Dynamic) return -1;
    const int made = d.newShape(slot, def, std::move(s));
    return made < 0 ? -1 : d.shapeId(made);
}
}  // namespace

int World::attachSphere(int body, const ShapeDef& def, float r) {
    if (!soundSize(r)) return -1;
    Shape s; s.c.type = ShapeType::Sphere; s.c.radius = r;
    return attach(*d_, body, def, std::move(s));
}
int World::attachBox(int body, const ShapeDef& def, Vec3 h) {
    if (!soundSize(h.x) || !soundSize(h.y) || !soundSize(h.z)) return -1;
    Shape s; s.c.type = ShapeType::Box; s.c.half = h;
    return attach(*d_, body, def, std::move(s));
}
int World::attachCapsule(int body, const ShapeDef& def, float half, float r) {
    if (!soundSize(r) || !(half >= 0 && half <= kLargest)) return -1;
    Shape s; s.c.type = half > 0 ? ShapeType::Capsule : ShapeType::Sphere; s.c.half = {0, half, 0}; s.c.radius = r;
    return attach(*d_, body, def, std::move(s));
}
int World::attachHull(int body, const ShapeDef& def, std::shared_ptr<const Hull> hull) {
    if (!hull || hull->verts.size() < 4 || !soundOffset(hull->bounds.lo) || !soundOffset(hull->bounds.hi) || !(hull->innerRadius >= 0.1f * kSmallest)) return -1;
    Shape s; s.c.type = ShapeType::Hull; s.hull = std::move(hull); s.c.hull = s.hull.get();
    return attach(*d_, body, def, std::move(s));
}
int World::attachMesh(int body, const ShapeDef& def, std::shared_ptr<const TriMesh> mesh) {
    if (!mesh || mesh->triangleCount() == 0 || !soundOffset(mesh->bounds.lo) || !soundOffset(mesh->bounds.hi)) return -1;
    Shape s; s.c.type = ShapeType::Mesh; s.mesh = std::move(mesh);
    return attach(*d_, body, def, std::move(s));
}
int World::attachHeightField(int body, const ShapeDef& def, std::shared_ptr<const HeightField> field) {
    if (!field || field->nx < 2 || field->nz < 2 || !soundSize(field->cell) || !soundOffset({float(field->nx) * field->cell, field->lo, float(field->nz) * field->cell}) || !(field->hi <= kLargest)) return -1;
    Shape s; s.c.type = ShapeType::HeightField; s.field = std::move(field);
    return attach(*d_, body, def, std::move(s));
}
int World::attachVoxels(int body, const ShapeDef& def, std::shared_ptr<const VoxelGrid> grid) {
    if (!grid || grid->nx < 1 || grid->ny < 1 || grid->nz < 1 || !soundSize(grid->cell) || !soundOffset(Vec3{float(grid->nx), float(grid->ny), float(grid->nz)} * grid->cell)) return -1;
    if (grid->solid.size() < size_t(grid->nx) * size_t(grid->ny) * size_t(grid->nz)) return -1;
    Shape s; s.c.type = ShapeType::Voxels; s.voxels = std::move(grid);
    return attach(*d_, body, def, std::move(s));
}
int World::attachPlane(int body, const ShapeDef& def, Vec3 normal) {
    if (!(lengthSq(normal) > 0) || !std::isfinite(lengthSq(normal)) || !d_->valid(body) || d_->bodies[size_t(slotOf(body))].type != BodyType::Static) return -1;
    Shape s; s.c.type = ShapeType::Plane; s.planeNormal = normalize(normal);
    return attach(*d_, body, def, std::move(s));
}

// The body is made first; if the shape turns out to be nonsense it goes away again.
#define D3_ADD(call)                                              \
    const int b = createBody(def);                                \
    if (b >= 0 && (call) < 0) { destroyBody(b); return -1; }      \
    return b;
int World::addSphere(const BodyDef& def, float r) { D3_ADD(attachSphere(b, shapeOf(def), r)) }
int World::addBox(const BodyDef& def, Vec3 h) { D3_ADD(attachBox(b, shapeOf(def), h)) }
int World::addCapsule(const BodyDef& def, float half, float r) { D3_ADD(attachCapsule(b, shapeOf(def), half, r)) }
int World::addHull(const BodyDef& def, std::shared_ptr<const Hull> hull) { D3_ADD(attachHull(b, shapeOf(def), std::move(hull))) }
int World::addMesh(const BodyDef& def, std::shared_ptr<const TriMesh> mesh) { D3_ADD(attachMesh(b, shapeOf(def), std::move(mesh))) }
int World::addHeightField(const BodyDef& def, std::shared_ptr<const HeightField> field) { D3_ADD(attachHeightField(b, shapeOf(def), std::move(field))) }
int World::addVoxels(const BodyDef& def, std::shared_ptr<const VoxelGrid> grid) { D3_ADD(attachVoxels(b, shapeOf(def), std::move(grid))) }
int World::addPlane(const BodyDef& given, Vec3 normal) { BodyDef def = given; def.type = BodyType::Static; D3_ADD(attachPlane(b, shapeOf(def), normal)) }
#undef D3_ADD

void World::detachShape(int shape) {
    if (!d_->validShape(shape)) return;
    const int body = d_->shapes[size_t(slotOf(shape))].body;
    d_->wakeBody(body);
    d_->freeShape(slotOf(shape));
    d_->updateMass(body);
}
std::vector<int> World::shapes(int body) const {
    std::vector<int> out;
    shapes(body, out);
    return out;
}
void World::shapes(int body, std::vector<int>& out) const {
    out.clear();
    if (const Body* b = d_->get(body)) for (int32_t s = b->shape; s >= 0; s = d_->shapes[size_t(s)].next) out.push_back(d_->shapeId(s));
}
int World::shapeBody(int shape) const { return d_->validShape(shape) ? d_->bodyId(d_->shapes[size_t(slotOf(shape))].body) : -1; }
ShapeType World::shapeKind(int shape) const { return d_->validShape(shape) ? d_->shapes[size_t(slotOf(shape))].c.type : ShapeType::Sphere; }
bool World::shape(int shape, ShapeView& out) const {
    out = {};
    if (!d_->validShape(shape)) return false;
    const Shape& s = d_->shapes[size_t(slotOf(shape))];
    out.type = s.c.type; out.body = d_->bodyId(s.body);
    out.position = s.userPosition; out.rotation = s.userRotation;
    if (s.c.type == ShapeType::Box || s.c.type == ShapeType::Capsule) out.half = s.c.half;
    if (s.c.type == ShapeType::Sphere || s.c.type == ShapeType::Capsule) out.radius = s.c.radius;
    if (s.c.type == ShapeType::Plane) out.normal = s.planeNormal;
    out.hull = s.hull.get(); out.mesh = s.mesh.get(); out.field = s.field.get(); out.voxels = s.voxels.get();
    out.material = s.material; out.sensor = s.sensor; out.userData = s.userData;
    return true;
}
uint8_t World::material(int shape) const { return d_->validShape(shape) ? d_->shapes[size_t(slotOf(shape))].material : uint8_t(0); }
const VoxelGrid* World::voxels(int shape) const { return d_->validShape(shape) ? d_->shapes[size_t(slotOf(shape))].voxels.get() : nullptr; }

namespace {
template <class F> void eachContactOf(World::Data& d, int shape, F&& f) {
    for (int32_t e = d.bodies[size_t(d.shapes[size_t(shape)].body)].contacts; e >= 0;) {
        Contact& c = d.contacts[size_t(e >> 1)];
        const int ci = e >> 1;
        e = (e & 1) ? c.nextB : c.nextA;
        if (c.shapeA == shape || c.shapeB == shape) f(c, ci);
    }
}
void remix(World::Data& d, int shape) {
    eachContactOf(d, shape, [&](Contact& c, int) {
        const Shape& a = d.shapes[size_t(c.shapeA)];
        const Shape& b = d.shapes[size_t(c.shapeB)];
        c.friction = std::sqrt(a.friction * b.friction);
        c.restitution = maxf(a.restitution, b.restitution);
        if (lengthSq(a.surfaceVelocity) + lengthSq(b.surfaceVelocity) > 0) c.flags |= kBelt; else c.flags &= ~uint32_t(kBelt);
    });
    d.wakeBody(d.shapes[size_t(shape)].body);
    d.wakeTouching(d.shapes[size_t(shape)].body);
}
}  // namespace

void World::Data::resizeCapsule(int shape, float half, float radius) {
    Shape& s = shapes[size_t(shape)];
    const ShapeType was = s.c.type;
    s.c.type = half > 0 ? ShapeType::Capsule : ShapeType::Sphere;
    s.c.half = {0, half, 0};
    s.c.radius = radius;
    updateMass(s.body);
    std::vector<int32_t> drop;  // the shapes of a contact are sorted by type
    eachContactOf(*this, shape, [&](Contact& c, int ci) { c.flags &= ~uint32_t(kKnown); if (was != s.c.type) drop.push_back(ci); });
    for (int32_t c : drop) destroyContact(c, true);
}

void World::setFriction(int shape, float mu) { if (d_->validShape(shape)) { d_->shapes[size_t(slotOf(shape))].friction = notNegative(mu); remix(*d_, slotOf(shape)); } }
void World::setRestitution(int shape, float e) { if (d_->validShape(shape)) { d_->shapes[size_t(slotOf(shape))].restitution = notNegative(e); remix(*d_, slotOf(shape)); } }
void World::setSurfaceVelocity(int shape, Vec3 v) { if (d_->validShape(shape) && sound(v)) { d_->shapes[size_t(slotOf(shape))].surfaceVelocity = v; remix(*d_, slotOf(shape)); } }
void World::setFilter(int shape, const Filter& f) {
    if (!d_->validShape(shape)) return;
    const int slot = slotOf(shape);
    Data& d = *d_;
    d.shapes[size_t(slot)].filter = f;
    std::vector<int32_t> drop;
    eachContactOf(d, slot, [&](Contact& c, int ci) { if (!d.shouldCollide(c.shapeA, c.shapeB)) drop.push_back(ci); });
    for (int32_t c : drop) d.destroyContact(c, true);
    if (d.bodies[size_t(d.shapes[size_t(slot)].body)].type != BodyType::Static) d.wakeBody(d.shapes[size_t(slot)].body);
    d.queueShape(slot);
}
void World::setVoxel(int shape, int x, int y, int z, uint8_t material) {
    if (!d_->validShape(shape)) return;
    Data& d = *d_;
    Shape& s = d.shapes[size_t(slotOf(shape))];
    if (!s.voxels || x < 0 || y < 0 || z < 0 || x >= s.voxels->nx || y >= s.voxels->ny || z >= s.voxels->nz || s.voxels->at(x, y, z) == material) return;
    // somebody else (the caller, a snapshot) holds this grid: take a copy of our own, once
    if (s.voxels.use_count() > 1) s.voxels = std::make_shared<VoxelGrid>(*s.voxels);
    const VoxelGrid& g = *s.voxels;
    const_cast<VoxelGrid&>(g).solid[size_t(x) + size_t(g.nx) * (size_t(y) + size_t(g.ny) * size_t(z))] = material;
    // who is near must look again
    const Body& b = d.bodies[size_t(s.body)];
    const Convex cube{ShapeType::Box, {0.5f * g.cell, 0.5f * g.cell, 0.5f * g.cell}, 0, nullptr};
    const Vec3 middle{(float(x) + 0.5f) * g.cell, (float(y) + 0.5f) * g.cell, (float(z) + 0.5f) * g.cell};
    const Aabb box = grown(boxOf(cube, moved(b.x, mul(b.R, apply(s.local, middle))), b.q * s.local.q), 0.1f * g.cell + 0.05f);
    std::vector<int32_t> near;
    eachContactOf(d, slotOf(shape), [&](Contact& c, int) {
        const Shape& o = d.shapes[size_t(c.shapeA == slotOf(shape) ? c.shapeB : c.shapeA)];
        if (!dim3::overlap(o.fat, box)) return;
        c.flags &= ~uint32_t(kKnown);
        near.push_back(o.body);
    });
    for (int32_t i : near) d.wakeBody(i);
}

// ---------------------------------------------------------------- state

Vec3 World::position(int b) const { const Body* p = d_->get(b); return p ? toVec3(userPosition(*p)) : Vec3{}; }
DVec3 World::worldPosition(int b) const { const Body* p = d_->get(b); return p ? userPosition(*p) : DVec3{}; }
Vec3 World::positionFrom(int b, const DVec3& origin) const { const Body* p = d_->get(b); return p ? between(origin, userPosition(*p)) : Vec3{}; }
Quat World::rotation(int b) const { const Body* p = d_->get(b); return p ? userRotation(*p) : Quat{}; }
DVec3 World::centerOfMass(int b) const { const Body* p = d_->get(b); return p ? p->x : DVec3{}; }
Vec3 World::linearVelocity(int b) const { const Body* p = d_->get(b); return p ? p->v : Vec3{}; }
Vec3 World::angularVelocity(int b) const { const Body* p = d_->get(b); return p ? p->w : Vec3{}; }
Vec3 World::velocityAt(int b, const DVec3& at) const { const Body* p = d_->get(b); return p ? p->v + cross(p->w, between(p->x, at)) : Vec3{}; }
float World::mass(int b) const { const Body* p = d_->get(b); return p ? p->mass : 0; }
void World::setMass(int b, float kg) {
    Body* p = d_->get(b);
    if (!p || p->mass <= 0 || !(kg >= 1e-12f && kg <= kHeaviest)) return;
    const float k = kg / p->mass;
    for (int32_t s = p->shape; s >= 0; s = d_->shapes[size_t(s)].next) d_->shapes[size_t(s)].density = minf(d_->shapes[size_t(s)].density * k, 1e36f);
    d_->updateMass(slotOf(b));
    d_->wakeBody(slotOf(b));
}
void World::setLinearVelocity(int b, Vec3 v) {
    Body* p = d_->get(b);
    if (!p || p->type == BodyType::Static || !finite(v)) return;
    if (lengthSq(v) > 0 || p->awake >= 0 || p->held) { d_->wakeBody(slotOf(b)); d_->get(b)->v = v; }
}
void World::setAngularVelocity(int b, Vec3 w) {
    Body* p = d_->get(b);
    if (!p || p->type == BodyType::Static || !finite(w)) return;
    if (lengthSq(w) > 0 || p->awake >= 0 || p->held) { d_->wakeBody(slotOf(b)); d_->get(b)->w = w; }
}
void World::setTransform(int b, const DVec3& position, Quat rotation) {
    if (!d_->valid(b) || !sound(position)) return;
    const int slot = slotOf(b);
    d_->wakeBody(slot);
    d_->wakeTouching(slot);  // they may have lost their support
    setCore(d_->bodies[size_t(slot)], position, sane(rotation));
    d_->refreshBoxes(slot);
    for (int32_t e = d_->bodies[size_t(slot)].joints; e >= 0;) {
        Joint& j = d_->joints[size_t(e >> 1)];
        j.closing = true;
        e = (e & 1) ? j.nextB : j.nextA;
    }
}
void World::moveTo(int b, const DVec3& position, Quat rotation, float dt) {
    Body* p = d_->get(b);
    if (!p || p->type != BodyType::Kinematic || !(dt > 0) || !sound(position)) return;
    const Quat target = normalize(sane(rotation) * p->axes);
    const Vec3 way = between(p->x, moved(position, rotate(sane(rotation), p->center)));
    Quat t = target * conj(p->q);
    if (t.w < 0) t = {-t.x, -t.y, -t.z, -t.w};
    const Vec3 a{t.x, t.y, t.z};
    const float s = length(a);
    const Vec3 w = s > 1e-9f ? a * (2.0f * det::atan2(s, t.w) / (s * dt)) : a * (2.0f / dt);
    const Vec3 v = way * (1.0f / dt);
    if ((lengthSq(v) + lengthSq(w) == 0 && p->awake < 0 && !p->held) || !finite(v) || !finite(w)) return;
    d_->wakeBody(slotOf(b));
    p = d_->get(b);
    p->v = v;
    p->w = w;
}
BodyType World::bodyType(int b) const { const Body* p = d_->get(b); return p ? p->type : BodyType::Static; }
void World::setBodyType(int b, BodyType type) {
    Body* p = d_->get(b);
    if (!p || p->type == type || type > BodyType::Kinematic) return;
    Data& d = *d_;
    const int slot = slotOf(b);
    if (type == BodyType::Dynamic)
        for (int32_t s = p->shape; s >= 0; s = d.shapes[size_t(s)].next) if (d.shapes[size_t(s)].c.type > ShapeType::Hull) return;
    if (p->type == BodyType::Static) d.wakeTouching(slot); else d.wakeBody(slot);
    while (d.bodies[size_t(slot)].contacts >= 0) d.destroyContact(d.bodies[size_t(slot)].contacts >> 1, true);
    Body& q = d.bodies[size_t(slot)];
    const bool was = q.type != BodyType::Static, is = type != BodyType::Static;
    if (was && !is) { d.sleepBody(slot); d.tidy(); }  // off the list of the awake now, or it may get there twice
    q.type = type;
    if (!was && is) { q.v = q.w = {}; d.wakeBody(slot); }
    d.updateMass(slot);
    d.refreshBoxes(slot);
}
ShapeType World::shapeType(int b) const { const Body* p = d_->get(b); return p && p->shape >= 0 ? d_->shapes[size_t(p->shape)].c.type : ShapeType::Sphere; }
Vec3 World::halfExtents(int b) const { const Body* p = d_->get(b); return p && p->shape >= 0 ? d_->shapes[size_t(p->shape)].c.half : Vec3{}; }
float World::radius(int b) const { const Body* p = d_->get(b); return p && p->shape >= 0 ? d_->shapes[size_t(p->shape)].c.radius : 0; }
void World::setGravityScale(int b, float s) { if (d_->valid(b) && std::isfinite(s)) { d_->bodies[size_t(slotOf(b))].gravityScale = s; d_->wakeBody(slotOf(b)); } }
void World::setDamping(int b, float linear, float angular) { if (Body* p = d_->get(b)) { p->linearDamping = notNegative(linear); p->angularDamping = notNegative(angular); } }
uint64_t World::userData(int b) const { const Body* p = d_->get(b); return p ? p->userData : 0; }
void World::setUserData(int b, uint64_t v) { if (Body* p = d_->get(b)) p->userData = v; }
Aabb World::bounds(int b) const {
    Aabb out;
    if (const Body* p = d_->get(b)) for (int32_t s = p->shape; s >= 0; s = d_->shapes[size_t(s)].next) out = unite(out, shapeBox(d_->shapes[size_t(s)], *p));
    return out;
}
void World::setFocus(const DVec3* points, int count, float radius) {
    Data& d = *d_;
    d.focus.clear();
    if (points && radius > 0 && std::isfinite(radius)) for (int i = 0; i < count; ++i) if (std::isfinite(points[i].x) && std::isfinite(points[i].y) && std::isfinite(points[i].z)) d.focus.push_back(points[i]);
    d.focusRadius = radius;
    if (d.focus.empty()) { d.wakeHeld(); for (Body& b : d.bodies) b.farTime = 0; }
}
bool World::isHeld(int b) const { const Body* p = d_->get(b); return p && p->held; }
bool World::isAwake(int b) const { const Body* p = d_->get(b); return p && p->awake >= 0; }
void World::wake(int b) { if (d_->valid(b)) d_->wakeBody(slotOf(b)); }
void World::sleep(int b) {
    // everything it hangs together with, or the rest would wake it at once
    Data& d = *d_;
    if (!d.valid(b) || d.bodies[size_t(slotOf(b))].type != BodyType::Dynamic || d.bodies[size_t(slotOf(b))].awake < 0) return;
    std::vector<int32_t> group{slotOf(b)};
    d.marks.assign(d.bodies.size(), 0);
    d.marks[size_t(slotOf(b))] = 1;
    auto add = [&](int32_t o) {
        if (o < 0 || d.marks[size_t(o)] || d.bodies[size_t(o)].type != BodyType::Dynamic || d.bodies[size_t(o)].awake < 0) return;
        d.marks[size_t(o)] = 1;
        group.push_back(o);
    };
    for (size_t i = 0; i < group.size(); ++i) {
        for (int32_t e = d.bodies[size_t(group[i])].contacts; e >= 0;) {
            const Contact& c = d.contacts[size_t(e >> 1)];
            if ((c.flags & kTouching) && !(c.flags & kSensor)) add((e & 1) ? c.bodyA : c.bodyB);
            e = (e & 1) ? c.nextB : c.nextA;
        }
        for (int32_t e = d.bodies[size_t(group[i])].joints; e >= 0;) {
            const Joint& j = d.joints[size_t(e >> 1)];
            add((e & 1) ? j.a : j.b);
            e = (e & 1) ? j.nextB : j.nextA;
        }
    }
    std::sort(group.begin(), group.end());
    for (size_t i = 0; i < group.size(); ++i) d.bodies[size_t(group[i])].ring = group[(i + 1) % group.size()];
    for (int32_t s : group) d.sleepBody(s);
    d.tidy();
}
int World::awakeCount() const {
    int n = 0;
    for (int32_t b : d_->awakeBodies) n += d_->bodies[size_t(b)].alive && d_->bodies[size_t(b)].awake >= 0 && d_->bodies[size_t(b)].type == BodyType::Dynamic;
    return n;
}

void World::applyForce(int b, Vec3 f, const DVec3& at) {
    Body* p = d_->get(b);
    if (!p || p->type != BodyType::Dynamic) return;
    const Vec3 force = p->force + f, torque = p->torque + cross(between(p->x, at), f);
    if (!finite(force) || !finite(torque)) return;
    d_->wakeBody(slotOf(b));
    p = d_->get(b);
    p->force = force;
    p->torque = torque;
}
void World::applyForce(int b, Vec3 f) { if (const Body* p = d_->get(b)) applyForce(b, f, DVec3(p->x)); }
void World::applyTorque(int b, Vec3 t) {
    Body* p = d_->get(b);
    if (!p || p->type != BodyType::Dynamic || !finite(p->torque + t)) return;
    d_->wakeBody(slotOf(b));
    d_->get(b)->torque += t;
}
void World::applyImpulse(int b, Vec3 j, const DVec3& at) {
    Body* p = d_->get(b);
    if (!p || p->type != BodyType::Dynamic) return;
    if (p->held) d_->wakeBody(slotOf(b));  // its velocity counts
    const Vec3 v = p->v + j * p->invMass, w = p->w + mul(turnedDiagonal(p->R, p->invI), cross(between(p->x, at), j));
    if (!finite(v) || !finite(w)) return;
    d_->wakeBody(slotOf(b));
    p = d_->get(b);
    p->v = v;
    p->w = w;
}
void World::applyAngularImpulse(int b, Vec3 j) {
    Body* p = d_->get(b);
    if (!p || p->type != BodyType::Dynamic) return;
    if (p->held) d_->wakeBody(slotOf(b));
    const Vec3 w = p->w + mul(turnedDiagonal(p->R, p->invI), j);
    if (!finite(w)) return;
    d_->wakeBody(slotOf(b));
    d_->get(b)->w = w;
}
void World::explode(const DVec3& center, float radius, float impulse, const QueryFilter& filter) {
    Data& d = *d_;
    if (!good(radius) || !sound(center) || !std::isfinite(impulse)) return;
    const Vec3 c = toVec3(center), e{radius, radius, radius};
    std::vector<int32_t> found;
    auto see = [&](int32_t i) {
        const Shape& s = d.shapes[size_t(i)];
        if (s.sensor || s.c.type > ShapeType::Hull || d.bodies[size_t(s.body)].type != BodyType::Dynamic) return;
        if (!(s.filter.category & filter.mask) || !(filter.category & s.filter.mask) || d.bodyId(s.body) == filter.ignoreBody) return;
        found.push_back(i);
    };
    d.moving.query({c - e, c + e}, see);
    d.still.query({c - e, c + e}, see);
    std::sort(found.begin(), found.end());
    for (int32_t i : found) {
        const Shape& s = d.shapes[size_t(i)];
        const Body& b = d.bodies[size_t(s.body)];
        float dist;
        Vec3 to;
        if (!nearestPoint(s, b, center, radius, dist, to)) continue;
        const DVec3 at = moved(center, to), mid = moved(b.x, mul(b.R, s.local.p));
        Vec3 dir = dist > 1e-4f ? to * (1.0f / dist) : normalize(between(center, mid));
        if (lengthSq(dir) == 0) dir = {0, 1, 0};
        // the area it shows to the blast
        const Vec3 l = invRotate(b.q * s.local.q, dir);
        float area = 0;
        constexpr float kPi = 3.14159265f;
        if (s.c.type == ShapeType::Sphere) area = kPi * s.c.radius * s.c.radius;
        else if (s.c.type == ShapeType::Box) area = 4 * (std::fabs(l.x) * s.c.half.y * s.c.half.z + std::fabs(l.y) * s.c.half.x * s.c.half.z + std::fabs(l.z) * s.c.half.x * s.c.half.y);
        else if (s.c.type == ShapeType::Capsule) area = kPi * s.c.radius * s.c.radius + 4 * s.c.half.y * s.c.radius * std::sqrt(maxf(0, 1 - l.y * l.y));
        else {
            const Aabb& h = s.hull->bounds;  // of its box, less the usual share that a rounded body misses
            const Vec3 x = (h.hi - h.lo);
            area = 0.785f * (std::fabs(l.x) * x.y * x.z + std::fabs(l.y) * x.x * x.z + std::fabs(l.z) * x.x * x.y);
        }
        applyImpulse(d.bodyId(s.body), dir * (impulse * area * (1 - dist / radius)), at);
    }
}

// ---------------------------------------------------------------- read-outs

const std::vector<TouchEvent>& World::touchBegins() const { return d_->begins; }
const std::vector<TouchEvent>& World::touchEnds() const { return d_->ends; }
const std::vector<HitEvent>& World::hits() const { return d_->hits; }
const std::vector<SensorEvent>& World::sensorEvents() const { return d_->sensorEvents; }
const std::vector<JointBreakEvent>& World::jointBreaks() const { return d_->breaks; }
const StepStats& World::stats() const { return d_->stats; }

namespace {
int slotOrGround(const World::Data& d, int id) { return id == -1 ? d.groundBody : (d.valid(id) ? slotOf(id) : -1); }

void viewContact(const World::Data& d, const Contact& c, std::vector<ContactView>& out) {
    if (!(c.flags & kTouching) || (c.flags & kSensor)) return;
    const Body& A = d.bodies[size_t(c.bodyA)];
    const Body& B = d.bodies[size_t(c.bodyB)];
    const Vec3 ab = between(A.x, B.x);
    const int extra = c.more >= 0 ? d.more[size_t(c.more)].count : 0;
    for (int k = 0; k <= extra; ++k) {
        const Manifold& m = k == 0 ? c.m : d.more[size_t(c.more)].m[k - 1];
        if (m.count == 0) continue;
        ContactView v{};
        v.bodyA = d.bodyId(c.bodyA); v.bodyB = d.bodyId(c.bodyB); v.shapeA = d.shapeId(c.shapeA); v.shapeB = d.shapeId(c.shapeB);
        v.normal = mul(A.R, m.n);
        v.count = m.count;
        Vec3 mid;
        for (int i = 0; i < m.count; ++i) {
            const Vec3 a = mul(A.R, m.p[i].pA), b = ab + mul(B.R, m.p[i].pB), p = (a + b) * 0.5f;
            v.points[i] = toVec3(moved(A.x, p));
            v.separations[i] = dot(b - a, v.normal);
            v.impulses[i] = m.p[i].jn;
            mid += p * (1.0f / float(m.count));
        }
        const Vec3 u = (B.v + cross(B.w, mid - ab)) - (A.v + cross(A.w, mid));
        v.slipSpeed = length(u - v.normal * dot(u, v.normal));
        v.normalImpulse = m.total;
        v.frictionImpulse = length(m.friction) * float(std::max(1, d.params->substeps));
        v.friction = c.friction;
        v.materialA = d.shapes[size_t(c.shapeA)].material;
        v.materialB = (c.flags & kFacets) && m.material ? uint8_t(m.material) : d.shapes[size_t(c.shapeB)].material;
        out.push_back(v);
    }
}
template <class F> void eachContactOfBody(const World::Data& d, int slot, F&& f) {
    for (int32_t e = d.bodies[size_t(slot)].contacts; e >= 0;) {
        const Contact& c = d.contacts[size_t(e >> 1)];
        const int side = e & 1;
        e = side ? c.nextB : c.nextA;
        f(c, side);
    }
}
}  // namespace

std::vector<ContactView> World::contacts(int body) const {
    std::vector<ContactView> out;
    const Data& d = *d_;
    if (body == -2) { for (int32_t c : d.awakeContacts) viewContact(d, d.contacts[size_t(c)], out); return out; }
    const int slot = slotOrGround(d, body);
    if (slot < 0) return out;
    std::vector<int32_t> ids;
    for (int32_t e = d.bodies[size_t(slot)].contacts; e >= 0;) { ids.push_back(e >> 1); const Contact& c = d.contacts[size_t(e >> 1)]; e = (e & 1) ? c.nextB : c.nextA; }
    std::sort(ids.begin(), ids.end());
    for (int32_t c : ids) viewContact(d, d.contacts[size_t(c)], out);
    return out;
}
int World::contactCount() const { return d_->touching; }
int World::contactPoints(int a, int b) const {
    const Data& d = *d_;
    const int sa = slotOrGround(d, a), sb = slotOrGround(d, b);
    if (sa < 0 || sb < 0) return 0;
    int n = 0;
    const int few = d.bodies[size_t(sa)].contactCount < d.bodies[size_t(sb)].contactCount ? sa : sb, other = few == sa ? sb : sa;
    eachContactOfBody(d, few, [&](const Contact& c, int side) {
        if ((side ? c.bodyA : c.bodyB) != other || (c.flags & kSensor)) return;
        n += c.m.count;
        if (c.more >= 0) for (int i = 0; i < d.more[size_t(c.more)].count; ++i) n += d.more[size_t(c.more)].m[i].count;
    });
    return n;
}

BodyForces World::forces(int b) const {
    BodyForces f{};
    const Body* p = d_->get(b);
    if (!p || p->type != BodyType::Dynamic || d_->lastH <= 0) return f;
    const Data& d = *d_;
    const int n = std::max(1, params.substeps);
    const float k = 1.0f / (d.lastH * float(n));
    f.gravity = params.gravity * (p->gravityScale * p->mass);
    f.applied = p->lastForce;
    eachContactOfBody(d, slotOf(b), [&](const Contact& c, int side) {
        if (!(c.flags & kTouching) || (c.flags & kSensor)) return;
        const Body& A = d.bodies[size_t(c.bodyA)];
        const float sign = side ? 1.0f : -1.0f;
        const int extra = c.more >= 0 ? d.more[size_t(c.more)].count : 0;
        for (int i = 0; i <= extra; ++i) {
            const Manifold& m = i == 0 ? c.m : d.more[size_t(c.more)].m[i - 1];
            float sum = 0;
            for (int q = 0; q < m.count; ++q) sum += m.p[q].jn;
            Vec3 mid;
            for (int q = 0; q < m.count; ++q) mid += m.p[q].pA * (sum > 0 ? m.p[q].jn / sum : 1.0f / float(m.count));
            const Vec3 J = mul(A.R, m.n * m.total + m.friction * float(n)) * (sign * k);
            const Vec3 r = side ? mul(A.R, mid) - between(A.x, p->x) : mul(A.R, mid);
            f.contact += J;
            f.contactTorque += cross(r, J) + mul(A.R, m.n) * (m.twist * float(n) * sign * k);
        }
    });
    for (int32_t e = p->joints; e >= 0;) {
        const Joint& j = d.joints[size_t(e >> 1)];
        const bool isB = e & 1;
        f.joint += isB ? j.onB : -j.onB;
        f.jointTorque += isB ? j.turnB : j.turnA;
        e = isB ? j.nextB : j.nextA;
    }
    return f;
}

std::string World::explainContact(int a, int b) const {
    const Data& d = *d_;
    const int sa = slotOrGround(d, a), sb = slotOrGround(d, b);
    if (sa < 0 || sb < 0) return "one of the bodies does not exist";
    std::string out;
    char buf[400];
    for (const ContactView& v : contacts(b == -1 ? a : b)) {
        if (!((v.bodyA == a && v.bodyB == b) || (v.bodyA == b && v.bodyB == a))) continue;
        float gap = 1e30f;
        for (int i = 0; i < v.count; ++i) gap = minf(gap, v.separations[i]);
        const float limit = v.friction * v.normalImpulse;
        const char* grip = v.normalImpulse <= 0 ? "not pressing" : (v.frictionImpulse >= 0.999f * limit ? "sliding (friction at its limit)" : "holding (friction below its limit)");
        std::snprintf(buf, sizeof buf, "shapes %d and %d: %d point(s), normal (%.3f, %.3f, %.3f) from body %d to body %d, gap %.4f m, normal impulse %.4g N*s in the last step, friction impulse %.4g of at most %.4g (mu = %.2f), slip %.3f m/s: %s%s\n",
                      v.shapeA, v.shapeB, v.count, double(v.normal.x), double(v.normal.y), double(v.normal.z), v.bodyA, v.bodyB, double(gap), double(v.normalImpulse), double(v.frictionImpulse), double(limit),
                      double(v.friction), double(v.slipSpeed), grip, d.bodies[size_t(sa)].awake < 0 && d.bodies[size_t(sb)].awake < 0 ? "; both at rest" : "");
        out += buf;
    }
    return out.empty() ? "no contact between these bodies; ask whyNotColliding()" : out;
}

std::string World::whyNotColliding(int a, int b) const {
    const Data& d = *d_;
    const int sa = slotOrGround(d, a), sb = slotOrGround(d, b);
    if (sa < 0 || sb < 0) return "one of the bodies does not exist";
    if (sa == sb) return "it is the same body";
    const Body& A = d.bodies[size_t(sa)];
    const Body& B = d.bodies[size_t(sb)];
    if (A.shape < 0 || B.shape < 0) return "one of the bodies has no shapes";
    if (A.type != BodyType::Dynamic && B.type != BodyType::Dynamic) return "neither body is dynamic: static and kinematic bodies do not collide with each other";
    for (int32_t e = A.joints; e >= 0;) {
        const Joint& j = d.joints[size_t(e >> 1)];
        if (((e & 1) ? j.a : j.b) == sb && !j.def.collideConnected) return "a joint connects them and collideConnected is off";
        e = (e & 1) ? j.nextB : j.nextA;
    }
    bool filtered = true, sensor = false;
    float nearest = 1e30f;
    for (int32_t i = A.shape; i >= 0; i = d.shapes[size_t(i)].next)
        for (int32_t k = B.shape; k >= 0; k = d.shapes[size_t(k)].next) {
            const Shape& x = d.shapes[size_t(i)];
            const Shape& y = d.shapes[size_t(k)];
            const Filter &f = x.filter, &g = y.filter;
            if (f.group != 0 && f.group == g.group ? f.group < 0 : !((f.category & g.mask) && (g.category & f.mask))) continue;
            filtered = false;
            sensor = sensor || x.sensor || y.sensor;
            // the distance: halve an interval with the overlap test, which knows every kind of shape
            const bool xc = x.c.type <= ShapeType::Hull;
            if (!xc && y.c.type > ShapeType::Hull) continue;
            const Shape& c = xc ? x : y;
            const Shape& o = xc ? y : x;
            const Body& cb = xc ? A : B;
            const Body& ob = xc ? B : A;
            const DVec3 at = moved(cb.x, mul(cb.R, c.local.p));
            const Quat q = cb.q * c.local.q;
            float lo = 0, hi = 1;
            if (touches(c.c, at, q, o, ob, 0)) { nearest = 0; continue; }
            while (hi < 1e5f && !touches(c.c, at, q, o, ob, hi)) hi *= 4;
            for (int it = 0; it < 24; ++it) { const float m = 0.5f * (lo + hi); (touches(c.c, at, q, o, ob, m) ? hi : lo) = m; }
            nearest = minf(nearest, hi);
        }
    if (filtered) return "collision filter: the category of one does not match the mask of the other, or they share a negative group";
    char buf[200];
    if (nearest > params.speculativeDistance) {
        std::snprintf(buf, sizeof buf, "they are %.4f m apart; contacts start at %.4f m", double(nearest), double(params.speculativeDistance));
        return buf;
    }
    if (sensor) return "one of the shapes is a sensor: it reports overlap but produces no forces";
    std::snprintf(buf, sizeof buf, "they do collide (gap %.4f m); see explainContact()", double(nearest));
    return buf;
}

float World::kineticEnergy() const {
    double e = 0;
    for (const Body& b : d_->bodies) {
        if (!b.alive || b.type != BodyType::Dynamic || b.awake < 0) continue;
        const Vec3 w = tmul(b.R, b.w);
        e += 0.5 * double(b.mass) * double(lengthSq(b.v)) + 0.5 * (double(b.inertia.x) * double(w.x * w.x) + double(b.inertia.y) * double(w.y * w.y) + double(b.inertia.z) * double(w.z * w.z));
    }
    return float(e);
}
float World::potentialEnergy() const {
    double e = 0;
    for (const Body& b : d_->bodies)
        if (b.alive && b.type == BodyType::Dynamic)
            e -= double(b.mass) * double(b.gravityScale) * (double(params.gravity.x) * b.x.x + double(params.gravity.y) * b.x.y + double(params.gravity.z) * b.x.z);
    return float(e);
}
Vec3 World::linearMomentum() const {
    double p[3] = {};
    for (const Body& b : d_->bodies)
        if (b.alive && b.type == BodyType::Dynamic) { p[0] += double(b.v.x) * double(b.mass); p[1] += double(b.v.y) * double(b.mass); p[2] += double(b.v.z) * double(b.mass); }
    return {float(p[0]), float(p[1]), float(p[2])};
}
Vec3 World::angularMomentum() const {
    double l[3] = {};
    for (const Body& b : d_->bodies) {
        if (!b.alive || b.type != BodyType::Dynamic) continue;
        const Vec3 w = tmul(b.R, b.w), s = mul(b.R, dim3::mul(w, b.inertia));
        const double m = double(b.mass), vx = double(b.v.x), vy = double(b.v.y), vz = double(b.v.z);
        l[0] += double(s.x) + m * (b.x.y * vz - b.x.z * vy);
        l[1] += double(s.y) + m * (b.x.z * vx - b.x.x * vz);
        l[2] += double(s.z) + m * (b.x.x * vy - b.x.y * vx);
    }
    return {float(l[0]), float(l[1]), float(l[2])};
}

uint64_t World::stateHash() const {
    StateHash h;
    auto f64 = [&](double v) { uint64_t u; std::memcpy(&u, &v, 8); h.u64(u); };
    auto vec = [&](Vec3 v) { h.f32(v.x); h.f32(v.y); h.f32(v.z); };
    const Data& d = *d_;
    for (size_t i = 0; i < d.bodies.size(); ++i) {
        const Body& b = d.bodies[i];
        h.u8(b.alive ? 1 : 0);
        if (!b.alive) continue;
        f64(b.x.x); f64(b.x.y); f64(b.x.z);
        h.f32(b.q.x); h.f32(b.q.y); h.f32(b.q.z); h.f32(b.q.w);
        vec(b.v); vec(b.w);
        h.u8(b.awake >= 0 ? 1 : 0);
        h.f32(b.sleepTime);
        if (b.held) { h.u8(3); vec(b.heldV); vec(b.heldW); }
        if (b.farTime > 0) h.f32(b.farTime);
    }
    for (const Joint& j : d.joints) {
        h.u8(j.alive ? 1 : 0);
        if (!j.alive) continue;
        for (float x : j.mem.row) h.f32(x);
        h.f32(j.mem.lower); h.f32(j.mem.upper); h.f32(j.mem.motor); h.f32(j.mem.spring); h.f32(j.mem.cone); h.f32(j.mem.twistLower); h.f32(j.mem.twistUpper);
        vec(j.mem.turn);
        if (j.closing) h.u8(2);
    }
    for (int32_t ci : d.awakeContacts) {
        const Contact& c = d.contacts[size_t(ci)];
        h.i32(c.shapeA); h.i32(c.shapeB); h.u32(c.flags & (kTouching | kPressed));
        for (int k = 0; k < c.m.count; ++k) h.f32(c.m.p[k].jn);
    }
    h.f32(d.time);
    return h.value();
}

size_t World::memoryBytes() const {
    const Data& d = *d_;
    auto of = [](const auto& v) { return v.capacity() * sizeof(v[0]); };
    size_t n = sizeof(Data) + of(d.bodies) + of(d.shapes) + of(d.contacts) + of(d.more) + of(d.joints) + of(d.awakeBodies) + of(d.awakeContacts) + of(d.state) + of(d.fixed) + of(d.drive) +
               of(d.jointWork) + of(d.jointSorted) + of(d.freeBodies) + of(d.freeShapes) + of(d.freeContacts) + of(d.freeMore) + of(d.freeJoints) + of(d.seekers) + of(d.newPairs) + of(d.list) + of(d.list2) +
               of(d.parent) + of(d.marks) + d.moving.bytes() + d.still.bytes() + d.pairs.bytes() + d.solver.bytes();
    for (const auto& v : d.pairChunks) n += of(v);
    for (const auto& v : d.listChunks) n += of(v);
    return n;
}

void World::registerProperties(PropertyRegistry& reg, const std::string& prefix) {
    using O = PropOrigin;
    auto number = [&](const char* name, float* field, const char* units, double lo, double hi, const char* text, O origin) { reg.addFloat(prefix + name, field, units, lo, hi, text, origin); };
    auto flag = [&](const char* name, bool* field, const char* text) {
        Property p;
        p.path = prefix + name; p.type = PropType::Bool; p.units = "1"; p.min = 0; p.max = 1; p.def = *field ? 1 : 0;
        p.description = text;
        p.get = [field] { return *field ? 1.0 : 0.0; };
        p.set = [field](double v) { *field = v != 0; };
        reg.add(std::move(p));
    };
    number("gravity/x", &params.gravity.x, "m/s^2", -1000, 1000, "Gravity along X", O::Exact);
    number("gravity/y", &params.gravity.y, "m/s^2", -1000, 1000, "Gravity along Y (Earth: -9.81)", O::Measured);
    number("gravity/z", &params.gravity.z, "m/s^2", -1000, 1000, "Gravity along Z", O::Exact);
    {
        Property p;
        p.path = prefix + "substeps"; p.type = PropType::Int; p.units = "1"; p.min = 1; p.max = 64; p.def = params.substeps;
        p.description = "Solver sub-steps per step: more = stiffer stacks and joints, proportionally slower";
        p.origin = O::Tuned;
        p.get = [this] { return double(params.substeps); };
        p.set = [this](double v) { params.substeps = int(v); };
        reg.add(std::move(p));
    }
    number("contactHertz", &params.contactHertz, "Hz", 1, 240, "Stiffness of the contact spring; capped at a quarter of the sub-step rate", O::Tuned);
    number("contactDampingRatio", &params.contactDampingRatio, "1", 0.1, 100, "Damping of the contact spring; 10 = heavily overdamped, no bounce from overlap", O::Tuned);
    number("contactPushout", &params.contactPushout, "m/s", 0, 100, "Fastest speed at which overlapping bodies are pushed apart", O::Tuned);
    number("linearSlop", &params.linearSlop, "m", 0, 0.1, "Overlap left in place so resting contacts stay alive", O::Tuned);
    number("speculativeDistance", &params.speculativeDistance, "m", 0, 1, "Contacts are created this far ahead of touching", O::Tuned);
    number("restitutionThreshold", &params.restitutionThreshold, "m/s", 0, 100, "Impacts slower than this do not bounce", O::Tuned);
    flag("groundPlane", &params.groundPlane, "An endless floor at groundHeight, solid below");
    number("groundHeight", &params.groundHeight, "m", -1e6, 1e6, "Height of the ground plane", O::Exact);
    number("groundFriction", &params.groundFriction, "1", 0, 10, "Friction coefficient of the ground plane", O::Tuned);
    number("groundRestitution", &params.groundRestitution, "1", 0, 1, "Bounciness of the ground plane", O::Tuned);
    number("jointHertz", &params.jointHertz, "Hz", 1, 240, "Stiffness of joints; capped at a quarter of the sub-step rate", O::Tuned);
    number("jointDampingRatio", &params.jointDampingRatio, "1", 0.1, 100, "Damping of joints", O::Tuned);
    flag("enableSleep", &params.enableSleep, "Groups of bodies that lie still stop costing time");
    number("sleepLinear", &params.sleepLinear, "m/s", 0, 10, "Slower than this counts as still", O::Tuned);
    number("sleepAngular", &params.sleepAngular, "rad/s", 0, 10, "Turning slower than this counts as still", O::Tuned);
    number("timeToSleep", &params.timeToSleep, "s", 0, 60, "Stillness before an island falls asleep", O::Tuned);
    flag("continuous", &params.continuous, "Fast bodies are swept so that they cannot pass through walls");
    number("fastFraction", &params.fastFraction, "1", 0, 10, "A body is swept when it moves more than this share of its smallest size per step", O::Tuned);
    flag("gyroscopic", &params.gyroscopic, "Spinning uneven bodies wobble the way real ones do");
    number("hitSpeed", &params.hitSpeed, "m/s", 0, 1000, "Touching faster than this makes a hit event", O::Tuned);
    number("maxLinearSpeed", &params.maxLinearSpeed, "m/s", 1, 1e5, "Nothing moves faster than this", O::Tuned);
    auto seen = [&](const char* name, PropType t, const char* units, const char* text, std::function<double()> g) { reg.addReadOnly(prefix + name, t, units, text, std::move(g)); };
    seen("stats/awake", PropType::Int, "1", "Awake dynamic bodies", [this] { return double(awakeCount()); });
    seen("stats/bodies", PropType::Int, "1", "Bodies", [this] { return double(bodyCount()); });
    seen("stats/contacts", PropType::Int, "1", "Touching pairs after the last step", [this] { return double(contactCount()); });
    seen("stats/kineticEnergy", PropType::Float, "J", "Kinetic energy", [this] { return double(kineticEnergy()); });
    seen("stats/memory", PropType::Int, "bytes", "Memory of the world without the shared geometry", [this] { return double(memoryBytes()); });
}

}  // namespace d3::phys::dim3
