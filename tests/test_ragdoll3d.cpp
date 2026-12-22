// The human body against tables and formulas: masses, limits, conservation laws, 100 throws, sag and
// speed of the muscles, following a walk, hits, fading, getting up, determinism.
#include <atomic>
#include <cinttypes>
#include <cmath>
#include <cstdlib>
#include <limits>
#include <new>
#include <vector>

#include "check.h"
#include "d3/core/jobs.h"
#include "d3/physics/d3/ragdoll.h"

static std::atomic<size_t> gNews{0};
void* operator new(size_t n) { ++gNews; if (void* p = std::malloc(n ? n : 1)) return p; std::abort(); }
void* operator new(size_t n, const std::nothrow_t&) noexcept { ++gNews; return std::malloc(n ? n : 1); }
void operator delete(void* p) noexcept { std::free(p); }
void operator delete(void* p, size_t) noexcept { std::free(p); }

using namespace d3;
using namespace d3::phys::dim3;

namespace {
constexpr float kDt = 1.0f / 60.0f, kG = 9.81f, kPi2 = 6.2831853f;

World flat() { World w; w.params.groundPlane = true; return w; }
World space() { World w; w.params.gravity = {}; return w; }
int block(World& w, Vec3 at, Vec3 half) { BodyDef b; b.type = BodyType::Static; b.position = at; return w.addBox(b, half); }
float angle(Quat a, Quat b) { const Quat d = conj(a) * b; return 2 * det::atan2(length(Vec3{d.x, d.y, d.z}), std::fabs(d.w)); }
float gap(const World& w, const Ragdoll& r) {  // the widest open joint
    float m = 0;
    for (int i = 1; i < kBones; ++i) { const int j = r.joint(Bone(i)); m = maxf(m, length(w.jointAnchorA(j) - w.jointAnchorB(j))); }
    return m;
}
float misplaced(const World& w, const Ragdoll& r, const RagdollPose& p) {
    float m = 0;
    for (int i = 0; i < kBones; ++i) m = maxf(m, length(between(r.place(p, Bone(i)), w.worldPosition(r.body(Bone(i))))));
    return m;
}
void throwIt(World& w, const Ragdoll& r, Vec3 v, Vec3 spin) {  // as one rigid thing
    DVec3 c;
    float m = 0;
    for (int i = 0; i < kBones; ++i) { const int b = r.body(Bone(i)); const DVec3 x = w.centerOfMass(b); const float k = w.mass(b); m += k; c = moved(c, toVec3(x) * k); }
    c = {c.x / double(m), c.y / double(m), c.z / double(m)};
    for (int i = 0; i < kBones; ++i) { const int b = r.body(Bone(i)); w.setLinearVelocity(b, v + cross(spin, between(c, w.centerOfMass(b)))); w.setAngularVelocity(b, spin); }
}
// How far (rad) the joints are beyond what a man can do; from the rotations of the bones alone.
// Knees and elbows: 0 .. 2.4 and 0 .. 2.5 about the side axis and nothing else. Head, hands, feet:
// cones of 0.75, 0.9, 0.65 about the straight pose.
float beyond(const World& w, const Ragdoll& r, bool hands = false) {  // of the hands alone, or of all others
    float m = 0;
    auto rel = [&](Bone b) { return conj(w.rotation(r.body(Bone(Ragdoll::parent(int(b)))))) * w.rotation(r.body(b)); };
    struct H { Bone b; float side, most; };
    for (const H& h : {H{Bone::LowerArmL, -1, 2.5f}, H{Bone::LowerArmR, -1, 2.5f}, H{Bone::ShinL, 1, 2.4f}, H{Bone::ShinR, 1, 2.4f}}) {
        if (hands) break;
        const Quat q = rel(h.b);
        const Vec3 along = rotate(q, {0, -1, 0});  // where the lower half points, seen from the upper one
        const float a = det::atan2(-along.z * h.side, -along.y);
        m = maxf(m, maxf(std::fabs(along.x), a < -1.5f ? h.most - (a + kPi2) < 0 ? a + kPi2 - h.most : 0 : maxf(-a, a - h.most)));
    }
    struct C { Bone b; float cone; };
    for (const C& c : {C{Bone::Head, 0.75f}, C{Bone::HandL, 0.9f}, C{Bone::HandR, 0.9f}, C{Bone::FootL, 0.65f}, C{Bone::FootR, 0.65f}}) {
        if (hands != (c.b == Bone::HandL || c.b == Bone::HandR)) continue;
        const Vec3 y = rotate(rel(c.b), {0, 1, 0});
        m = maxf(m, det::atan2(std::sqrt(y.x * y.x + y.z * y.z), y.y) - c.cone);
    }
    return m;
}
// A walk on the spot or along: thighs, knees and arms swing.
RagdollPose walk(const Ragdoll& r, float t, float speed) {
    RagdollPose p = r.rest({0, 0, double(speed * t)});
    auto x = [](float a) { return axisAngle({1, 0, 0}, a); };
    const float s = det::sin(kPi2 * t);
    p.bone[int(Bone::ThighL)] = x(-0.5f * s);
    p.bone[int(Bone::ThighR)] = x(0.5f * s);
    p.bone[int(Bone::ShinL)] = p.bone[int(Bone::FootL)] = x(-0.5f * s + 0.35f - 0.3f * det::cos(kPi2 * t));
    p.bone[int(Bone::ShinR)] = p.bone[int(Bone::FootR)] = x(0.5f * s + 0.35f + 0.3f * det::cos(kPi2 * t));
    p.bone[int(Bone::UpperArmL)] = x(0.4f * s);
    p.bone[int(Bone::LowerArmL)] = p.bone[int(Bone::HandL)] = x(0.4f * s - 0.5f);
    p.bone[int(Bone::UpperArmR)] = x(-0.4f * s);
    p.bone[int(Bone::LowerArmR)] = p.bone[int(Bone::HandR)] = x(-0.4f * s - 0.5f);
    return p;
}
}  // namespace

int main() {
    // 1. Mass and size; shares of de Leva's table (men): head, trunk, upper arm, forearm, hand, thigh, shank, foot.
    for (float h : {0.5f, 1.2f, 1.8f, 3.0f}) {
        World w = flat();
        RagdollDef d;
        d.height = h; d.mass = 60;
        Ragdoll r(w, d, {5, 0, -3}, {1, 0, 0});
        auto m = [&](std::initializer_list<Bone> l) { float s = 0; for (Bone b : l) s += w.mass(r.body(b)); return s / 60 * 100; };
        float sum = 0, lo = 1e9f, hi = -1e9f;
        for (int i = 0; i < kBones; ++i) { const int b = r.body(Bone(i)); sum += w.mass(b); const float half = 0.5f * (w.bounds(b).hi.y - w.bounds(b).lo.y); lo = minf(lo, w.position(b).y - half); hi = maxf(hi, w.position(b).y + half); }
        CHECK(std::fabs(sum - 60) < 1e-3f, "weighs %g kg", sum);
        CHECK(std::fabs(m({Bone::Head}) - 6.94f) < 0.01f && std::fabs(m({Bone::Pelvis, Bone::Spine, Bone::Chest}) - 43.46f) < 0.01f && std::fabs(m({Bone::UpperArmL}) - 2.71f) < 0.01f
              && std::fabs(m({Bone::LowerArmR}) - 1.62f) < 0.01f && std::fabs(m({Bone::HandL}) - 0.61f) < 0.01f && std::fabs(m({Bone::ThighL}) - 14.16f) < 0.01f
              && std::fabs(m({Bone::ShinR}) - 4.33f) < 0.01f && std::fabs(m({Bone::FootR}) - 1.37f) < 0.01f, "shares of mass differ from the table");
        CHECK(std::fabs(lo) < 0.12f * h && std::fabs(hi - h) < 0.12f * h, "%g m tall: from %g to %g", h, lo, hi);  // the boxes have margins
        CHECK(misplaced(w, r, r.rest({5, 0, -3}, {1, 0, 0})) < 1e-5f && gap(w, r) < 1e-5f * maxf(h, 1) && beyond(w, r) < 1e-3f, "not built as the rest pose says");
        CHECK(w.position(r.body(Bone::FootL)).x > 5 && w.position(r.body(Bone::HandL)).z < -3, "does not look along x");
        // at rest it touches nothing but the ground
        w.step(kDt);
        int own = 0;
        for (const ContactView& c : w.contacts()) own += c.bodyA >= 0 && c.bodyB >= 0 && c.separations[0] < 0;  // others are only near
        CHECK(own == 0, "%g m: %d parts touch each other at rest", h, own);
        r.destroy(w);
        CHECK(w.bodyCount() == 0 && w.jointCount() == 0, "%d bodies and %d joints are left", w.bodyCount(), w.jointCount());
    }
    // 2. Alone in space: momentum and angular momentum stay, also with friction in the joints and with muscles at work.
    for (int k = 0; k < 2; ++k) {
        World w = space();
        RagdollDef d;
        d.linearDamping = d.angularDamping = 0;
        Ragdoll r(w, d, {0, 0, 0});
        throwIt(w, r, {1, 2, 3}, {2, 1, -1});
        if (k) { r.follow(walk(r, 0.2f, 0)); r.fade(1, 0, 0.2f); }
        const Vec3 p0 = w.linearMomentum(), c0 = toVec3(r.state().root);
        auto spin = [&] {  // about the centre of mass
            Vec3 c, L = w.angularMomentum();
            float m = 0;
            for (int i = 0; i < kBones; ++i) { const int b = r.body(Bone(i)); c += toVec3(w.centerOfMass(b)) * w.mass(b); m += w.mass(b); }
            return L - cross(c * (1 / m), w.linearMomentum());
        };
        const Vec3 l0 = spin();
        for (int i = 0; i < 120; ++i) { r.update(w, kDt); w.step(kDt); }
        const Vec3 p1 = w.linearMomentum(), l1 = spin();
        CHECK(length(p1 - p0) < 1e-3f * length(p0), "%s: momentum changes by %g of %g", k ? "muscles" : "limp", length(p1 - p0), length(p0));
        CHECK(length(l1 - l0) < 0.03f * length(l0), "%s: angular momentum changes by %g of %g", k ? "muscles" : "limp", length(l1 - l0), length(l0));
        CHECK(finite(c0) && gap(w, r) < 0.01f, "%s: a joint is open by %g m", k ? "muscles" : "limp", gap(w, r));
    }
    // 3. 100 throws at a wall and at stairs.
    {
        Rng r(5);
        float worst = 0, rest = 0, gain = 0, past = 0, pastRest = 0, wrist = 0;
        int awake = 0, lost = 0, open = 0, latest = 0;
        for (int k = 0; k < 100; ++k) {
            World w = flat();
            for (int i = 0; i < 8; ++i) block(w, {0, 0.09f + 0.18f * float(i), 3 + 0.3f * float(i)}, {4, 0.09f, 0.15f});
            block(w, {0, 2, -5}, {8, 2, 0.3f});
            Vec3 v, t;
            v.x = r.range(-8, 8); v.y = r.range(-4, 8); v.z = r.range(-10, 10);
            t.x = r.range(-8, 8); t.y = r.range(-8, 8); t.z = r.range(-8, 8);
            Ragdoll d(w, {}, {0, 1.5, 0});
            throwIt(w, d, v, t);
            float energy = w.kineticEnergy() + w.potentialEnergy();
            const float all = w.kineticEnergy() + 75 * kG * 2.5f;
            int slept = -1;
            for (int i = 0; i < 1200 && slept < 0; ++i) {
                d.update(w, kDt);
                w.step(kDt);
                const float g = gap(w, d), e = w.kineticEnergy() + w.potentialEnergy();
                worst = maxf(worst, g);
                open += g > 0.03f;
                past = maxf(past, beyond(w, d));
                wrist = maxf(wrist, beyond(w, d, true));
                gain = maxf(gain, (e - energy) / all);
                energy = minf(energy, e);
                if (w.awakeCount() == 0) slept = i;
            }
            awake += slept < 0;
            latest = slept > latest ? slept : latest;
            rest = maxf(rest, gap(w, d));
            pastRest = maxf(pastRest, maxf(beyond(w, d), beyond(w, d, true)));
            for (int i = 0; i < kBones; ++i) { const Vec3 p = w.position(d.body(Bone(i))); lost += !finite(p) || p.y < 0 || length(p) > 60; }
        }
        std::printf("100 throws: joints open by %.3f m at worst, %.4f m at rest, over 3 cm in %.1f steps per throw; limits passed by %.2f rad (wrists %.2f), %.3f at rest; the last sleeps after %.1f s; energy gain %.4f\n",
                    double(worst), double(rest), open / 100.0, double(past), double(wrist), double(pastRest), latest / 60.0, double(gain));
        // The blows are hard (up to 16 m/s and 14 rad/s) and the joints a little soft: they open for some steps.
        CHECK(worst < 0.25f && rest < 0.01f && open < 600, "joints open by %g m, %g m at rest, %d steps over 3 cm", worst, rest, open);
        CHECK(past < 0.4f && wrist < 0.6f, "a joint is bent %g rad beyond its limit, a wrist %g", past, wrist);
        // soft joints and contacts give back some of what they took, but nothing grows
        CHECK(gain < 0.15f, "it gains %g of its energy", gain);
        CHECK(lost == 0, "%d parts are below the ground or far away", lost);
        CHECK(awake == 0, "%d of 100 do not fall asleep in 20 s", awake);
        CHECK(pastRest < 0.05f, "joints rest %g rad beyond their limits", pastRest);
    }
    // 4. Muscles with a held pelvis: an arm stretched to the side sags by torque / (I * omega^2).
    for (float hertz : {3.0f, 5.0f, 8.0f}) {
        World w;
        RagdollDef d;
        d.hertz = hertz;
        Ragdoll r(w, d, {0, 0, 0});
        w.setBodyType(r.body(Bone::Pelvis), BodyType::Kinematic);
        RagdollPose p = r.rest({0, 0, 0});
        for (Bone b : {Bone::UpperArmL, Bone::LowerArmL, Bone::HandL}) p.bone[int(b)] = axisAngle({0, 0, 1}, 1.5708f);
        r.follow(p);
        r.fade(1, 0, 0);
        float torque = 0, inertia = 0;
        const DVec3 joint = moved(r.place(p, Bone::Chest), Vec3{0.122f, 0.045f, 0} * 1.8f);
        for (Bone b : {Bone::UpperArmL, Bone::LowerArmL, Bone::HandL}) {
            const float x = between(joint, r.place(p, b)).x, m = w.mass(r.body(b));
            torque += m * kG * x;
            inertia += m * x * x;
        }
        int there = -1;
        for (int i = 0; i < 240; ++i) {
            r.update(w, kDt);
            w.step(kDt);
            const float e = angle(w.rotation(r.body(Bone::UpperArmL)), p.bone[int(Bone::UpperArmL)]);
            if (there < 0 && e < 0.1f * 1.5708f) there = i + 1;
        }
        const float sag = angle(w.rotation(r.body(Bone::UpperArmL)), p.bone[int(Bone::UpperArmL)]), omega = kPi2 * hertz;
        const float formula = torque / (2.0f / 3.0f * inertia * omega * omega);  // the module takes the mean over all axes: 2/3
        CHECK(sag > 0.6f * formula && sag < 1.4f * formula, "%g Hz: the arm sags by %g rad, the formula says %g", hertz, sag, formula);
        // critically damped, 90%: omega * t = 3.9 (torque limits and the elbow may make it slower)
        const float t90 = 3.9f / omega;
        CHECK(float(there) * kDt > 0.5f * t90 && float(there) * kDt < 2.5f * t90, "%g Hz: 90%% of the way takes %g s, the formula says %g", hertz, float(there) * kDt, t90);
        CHECK(w.kineticEnergy() < 1e-3f, "%g Hz: it trembles", hertz);
    }
    // 5. The torque is limited: an arm that needs 12 N m stays up with 90 and hangs with 5; one limb alone can be limp.
    {
        for (int k = 0; k < 3; ++k) {
            World w;
            RagdollDef d;
            if (k == 1) d.strength = 5.0f / 90;
            Ragdoll r(w, d, {0, 0, 0});
            w.setBodyType(r.body(Bone::Pelvis), BodyType::Static);
            for (Bone b : {Bone::Spine, Bone::Chest, Bone::Head}) w.setBodyType(r.body(b), BodyType::Static);
            if (k == 2) r.muscle[int(Bone::UpperArmL)] = r.muscle[int(Bone::LowerArmL)] = r.muscle[int(Bone::HandL)] = 0;
            RagdollPose p = r.rest({0, 0, 0});
            for (Bone b : {Bone::UpperArmL, Bone::LowerArmL, Bone::HandL}) p.bone[int(b)] = axisAngle({0, 0, 1}, 1.5708f);
            for (Bone b : {Bone::UpperArmR, Bone::LowerArmR, Bone::HandR}) p.bone[int(b)] = axisAngle({0, 0, 1}, -0.8f);
            r.follow(p);
            r.fade(1, 0, 0);
            float need = 0, left = 0;  // N m to hold it straight out; the mean of 10 s, as it swings for long
            const float shoulder = r.place(p, Bone::UpperArmL).x - 0.093f * 1.8f;
            for (Bone b : {Bone::UpperArmL, Bone::LowerArmL, Bone::HandL}) need += w.mass(r.body(b)) * kG * (float(r.place(p, b).x) - shoulder);
            for (int i = 0; i < 1200; ++i) {
                r.update(w, kDt);
                w.step(kDt);
                if (i >= 600) left += angle(w.rotation(r.body(Bone::UpperArmL)), p.bone[int(Bone::UpperArmL)]) / 600;
            }
            const float right = angle(w.rotation(r.body(Bone::UpperArmR)), p.bone[int(Bone::UpperArmR)]);
            // it hangs where need * cos(angle) is what the muscle has
            const float expected = k == 0 ? 0 : k == 1 ? std::acos(5 / need) : 1.5708f;
            CHECK(std::fabs(left - expected) < 0.1f, "case %d: the left arm is %g rad off, the balance of torques says %g", k, left, expected);
            if (k == 2) CHECK(right < 0.1f, "the right arm is %g rad off", right);
        }
    }
    // 6. A walk at 1.4 m/s: with pins the parts are where the animation says, with muscles alone the joints are.
    // Swinging limbs pull at their joints: the error of a spring is acceleration / omega^2, so twice the
    // frequency must leave a quarter of it.
    float soft = 0;
    for (int k = 0; k < 3; ++k) {
        World w = k ? space() : World();
        RagdollDef d;
        if (k == 2) d.hertz = 10;
        Ragdoll r(w, d, {0, 0, 0});
        const float speed = k ? 0 : 1.4f;
        const RagdollPose a = walk(r, 0, speed), b = walk(r, -kDt, speed);
        r.set(w, a, &b, kDt);
        const Vec3 v = w.linearVelocity(r.body(Bone::ThighL));
        const Vec3 vf = between(r.place(b, Bone::ThighL), r.place(a, Bone::ThighL)) * (1 / kDt);
        CHECK(length(v - vf) < 1e-3f, "starts with %g m/s, the animation has %g", length(v), length(vf));
        r.fade(1, k ? 0.0f : 1.0f, 0);
        float worst = 0, error = 0, open = 0;
        for (int i = 1; i <= 240; ++i) {
            const RagdollPose p = walk(r, float(i) * kDt, speed);
            r.follow(p);
            r.update(w, kDt);
            w.step(kDt);
            if (i < 60) continue;
            worst = maxf(worst, misplaced(w, r, p));
            open = maxf(open, gap(w, r));
            float e = 0;
            for (int j = 1; j < kBones; ++j) e += angle(conj(w.rotation(r.body(Bone(Ragdoll::parent(j))))) * w.rotation(r.body(Bone(j))), conj(p.bone[Ragdoll::parent(j)]) * p.bone[j]);
            error = maxf(error, e / float(kBones - 1));
        }
        std::printf("walk, %s: parts off by %.4f m at worst, joints by %.4f rad on average\n", k ? (k == 2 ? "muscles of 10 Hz in space" : "muscles of 5 Hz in space") : "pinned", double(worst), double(error));
        if (!k) CHECK(worst < 0.02f, "pinned parts are %g m off", worst);
        if (k == 1) soft = error;
        CHECK((k == 2 ? error < 0.4f * soft : error < 0.08f) && open < 0.01f, "case %d: joints %g rad off, open by %g m", k, error, open);
    }
    // 7. A hit of 60 N s on the chest of a pinned man: it shows, and he comes back.
    {
        World w = flat();
        Ragdoll r(w, {}, {0, 0, 0});
        const RagdollPose p = r.rest({0, 0, 0});
        r.fade(1, 1, 0);
        auto go = [&](int n) { float m = 0; for (int i = 0; i < n; ++i) { r.follow(p); r.update(w, kDt); w.step(kDt); m = maxf(m, misplaced(w, r, p)); } return m; };
        const float before = go(60);
        r.hit(w, Bone::Chest, {0, 0, -60}, w.worldPosition(r.body(Bone::Chest)));
        const float most = go(60), after = go(60);
        CHECK(before < 5e-3f && most > 0.03f && most < 0.6f && after < 5e-3f, "before %g m, by the hit %g m, after 1 s %g m", before, most, after);
    }
    // 8. Fading: linear, limp at the end and without a trace of the muscles; back again.
    {
        World w = flat();
        Ragdoll r(w, {}, {0, 0, 0});
        const RagdollPose p = r.rest({0, 0, 0});
        r.follow(p);
        r.fade(1, 1, 0);
        for (int i = 0; i < 30; ++i) { r.update(w, kDt); w.step(kDt); }
        CHECK(w.jointCount() == 2 * (kBones - 1), "%d joints", w.jointCount());
        r.fade(0, 0, 0.5f);
        for (int i = 0; i < 15; ++i) { r.update(w, kDt); w.step(kDt); }
        CHECK(std::fabs(r.state().muscle - 0.5f) < 1e-3f && std::fabs(r.state().pin - 0.5f) < 1e-3f, "half way it is %g, %g", r.state().muscle, r.state().pin);
        for (int i = 0; i < 600; ++i) { r.update(w, kDt); w.step(kDt); }
        CHECK(w.jointCount() == kBones - 1 && w.position(r.body(Bone::Chest)).y < 0.7f, "limp: %d joints, chest at %g m", w.jointCount(), w.position(r.body(Bone::Chest)).y);
        CHECK(r.state().stillTime > 1, "lies still for %g s", r.state().stillTime);
        // the animation takes over from where it lies
        const RagdollPose lies = r.pose(w);
        CHECK(misplaced(w, r, lies) < 0.01f, "the pose misses the parts by %g m", misplaced(w, r, lies));
        r.fade(1, 1, 0.3f);
        float jump = 0;
        DVec3 last = w.worldPosition(r.body(Bone::Head));
        for (int i = 0; i < 180; ++i) {
            RagdollPose up = mix(lies, p, float(i) / 90);  // as an animation would: with the feet above the floor
            up.root.y += 0.35 * double(det::sin(3.14159f * minf(float(i) / 90, 1)));
            r.follow(up);
            r.update(w, kDt);
            w.step(kDt);
            jump = maxf(jump, length(between(last, w.worldPosition(r.body(Bone::Head)))));
            last = w.worldPosition(r.body(Bone::Head));
        }
        CHECK(misplaced(w, r, p) < 0.01f && jump < 0.15f, "got up: %g m off, the head jumped by %g m in a step", misplaced(w, r, p), jump);
        const RagdollPose m = mix(p, lies, 0.0f), n = mix(p, lies, 1.0f);
        float e = 0;
        for (int i = 0; i < kBones; ++i) e = maxf(e, maxf(angle(m.bone[i], p.bone[i]), angle(n.bone[i], lies.bone[i])));
        CHECK(e < 2e-3f, "the ends of a mix are %g rad off", e);
    }
    // 9. Which way to get up: on the back towards the feet, on the belly towards the head; on a table, too.
    for (int k = 0; k < 4; ++k) {
        World w = flat();
        const float ground = k < 2 ? 0.0f : 0.8f;
        if (k >= 2) block(w, {0, 0.4f, 0}, {3, 0.4f, 3});
        Ragdoll r(w, {}, {0, 5, 0});
        RagdollPose p = r.rest({0, 0, 0});
        const bool back = k & 1;
        for (Quat& q : p.bone) q = axisAngle({1, 0, 0}, back ? -1.5708f : 1.5708f);  // the head towards -z or +z
        p.root = {0, double(ground) + 0.15, 0};
        r.set(w, p);
        for (int i = 0; i < 240; ++i) { r.update(w, kDt); w.step(kDt); }
        const RagdollState& s = r.state();
        CHECK(s.faceUp == back && s.stillTime > 0.5f, "case %d: face up %d, still for %g s", k, s.faceUp, s.stillTime);
        CHECK(std::fabs(s.feet.y - double(ground)) < 0.01 && s.facing.z > 0.9f, "case %d: get up at height %g, looking along %g %g", k, s.feet.y, s.facing.x, s.facing.z);
    }
    // 10. Torn off, destroyed behind its back, nonsense.
    {
        World w = flat();
        const float nan = std::numeric_limits<float>::quiet_NaN(), inf = std::numeric_limits<float>::infinity();
        Ragdoll r(w, {}, {0, 0, 0}), none;
        none.update(w, kDt); none.destroy(w); none.hit(w, Bone::Head, {1, 0, 0}, {});
        r.follow(r.rest({0, 0, 0}));
        r.fade(1, 1, 0);
        for (int i = 0; i < 10; ++i) { r.update(w, kDt); w.step(kDt); }
        w.destroyJoint(r.joint(Bone::LowerArmL));
        w.destroyBody(r.body(Bone::FootR));
        for (int i = 0; i < 10; ++i) { r.update(w, kDt); w.step(kDt); }
        CHECK(r.joint(Bone::LowerArmL) == -1 && r.joint(Bone::FootR) == -1, "a lost limb is still thought to be there");
        RagdollPose bad;
        bad.root = {double(nan), 0, 0};
        for (Quat& q : bad.bone) q = {nan, 0, inf, 0};
        r.follow(bad);
        r.hit(w, Bone::Chest, {nan, 0, 0}, {});
        r.fade(nan, inf, -1);
        r.set(w, bad);
        r.def.hertz = nan; r.def.strength = inf; r.def.pinHertz = -1; r.muscle[3] = nan;
        for (int i = 0; i < 10; ++i) { r.update(w, kDt); w.step(kDt); }
        r.update(w, nan); r.update(w, 0);
        r.fade(1, 1, 0);
        for (int i = 0; i < 10; ++i) { r.update(w, kDt); w.step(kDt); }
        RagdollDef d;
        d.height = nan; d.mass = -1; d.friction = inf; d.linearDamping = nan;
        Ragdoll s(w, d, {double(inf), 0, 0}, {nan, 0, 0});
        for (int i = 0; i < 10; ++i) { s.update(w, kDt); w.step(kDt); }
        int broken = 0;
        for (int b : w.bodies()) broken += !finite(w.position(b)) || !finite(w.linearVelocity(b));
        CHECK(broken == 0, "%d bodies are not finite any more", broken);
        r.destroy(w); r.destroy(w);
        PropertyRegistry reg;
        s.registerProperties(reg, "man/");
        CHECK(reg.set("man/hertz", 7) == PropResult::Ok && s.def.hertz == 7, "the registry does not reach the muscles");
    }
    // 11. Determinism: 6 men, limp, weak and pinned; threads, snapshot, no memory asked.
    {
        size_t asked = 0;
        auto run = [&](int threads, uint64_t& other) {
            Jobs jobs(threads);
            World w = flat();
            w.setJobs(&jobs);
            for (int i = 0; i < 5; ++i) block(w, {0, 0.1f, float(i) * 1.5f}, {6, 0.1f, 0.2f});
            std::vector<Ragdoll> men;
            for (int i = 0; i < 6; ++i) {
                men.push_back(Ragdoll(w, {}, {float(i) * 0.7f - 2, 1.0 + 0.3 * i, 1}, {float(i) - 3, 0, 1}));
                throwIt(w, men.back(), {float(i) - 3, 1, 2}, {float(i), 2, -1});
                men.back().fade(i % 3 ? 1.0f : 0.0f, i % 3 == 2 ? 0.5f : 0.0f, 0.5f);
            }
            auto play = [&](World& q, std::vector<Ragdoll>& m, int from, int to) {
                for (int i = from; i < to; ++i) {
                    const size_t before = gNews;
                    for (Ragdoll& r : m) { r.follow(walk(r, float(i) * kDt, 1)); if (i == 120) r.hit(q, Bone::Head, {5, 0, 5}, q.worldPosition(r.body(Bone::Head))); r.update(q, kDt); }
                    if (threads == 1 && i > 60) asked += gNews - before;
                    q.step(kDt);
                }
            };
            auto hash = [](const World& q, const std::vector<Ragdoll>& m) { uint64_t h = q.stateHash(); for (const Ragdoll& r : m) h = h * 31 + r.stateHash(); return h; };
            play(w, men, 0, 150);
            World w2 = w;
            std::vector<Ragdoll> m2 = men;
            play(w2, m2, 150, 300);
            other = hash(w2, m2);
            play(w, men, 150, 300);
            return hash(w, men);
        };
        uint64_t o1, o2, o4;
        const uint64_t a = run(1, o1), b = run(2, o2), c = run(4, o4);
        std::printf("ragdoll3d hash: 0x%016" PRIx64 "\n", a);
        CHECK(a == b && a == c, "threads change the result");
        CHECK(o1 == a, "the snapshot went another way");
        CHECK(a == 0x8c3abb9e76f267f7ULL, "hash differs from golden");
        CHECK(asked == 0, "%zu allocations in the updates", asked);
    }
    return finish("ragdoll3d");
}
