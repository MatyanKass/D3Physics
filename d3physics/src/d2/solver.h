// D3 Physics 2D: the contact solver.
//
// Four contacts at a time, one per SIMD lane, sorted by colour (no two contacts of a colour share
// a moving body). A block solves the normal impulses of its one or two points against each other
// on the small matrix K_ij, then writes both bodies once.
//
// In the plane both points of a flat contact have the same lever for friction (the distance of the
// contact line from the centre), so friction is exactly one row with the limit mu * (j0 + j1).
//
// Friction works only in the relaxing pass, where the velocities are the real ones: rubbing against
// the push that removes overlap keeps tall piles trembling. For the same reason levers and normals
// come from the "rest pose" of the contact and change only when the bodies really move.
#pragma once

#include <cstdint>
#include <vector>

#include "d3/core/simd.h"
#include "d3/physics/d2/world.h"

namespace d3 { class Jobs; }

namespace d3::phys::d2 {

// What the solver knows about an awake body: velocity and the way since the start of the step.
struct alignas(32) BodyState {
    float vx, vy, w, angle;    // angle: turned since the start of the step
    float dx, dy, dc, ds;      // moved; cos(angle) - 1, sin(angle)
};
// Steady pushes of a sub-step, damping factors, and the velocity before the constraints of this
// sub-step pushed: what they add is what the next sub-step starts from (warm starting for free).
struct alignas(16) BodyDrive { float push[4], damp[4], v0[4]; };

struct Soft { float biasRate = 0, massScale = 1, impulseScale = 0; };
inline Soft makeSoft(float hertz, float zeta, float h) {
    if (!(hertz > 0)) return {0, 1, 0};
    const float omega = 6.28318530717958647692f * hertz, a1 = 2 * zeta + h * omega, a2 = h * omega * a1, a3 = 1 / (1 + a2);
    return {omega / a1, a2 * a3, a3};
}

// Contacts of a moving body A with something that does not feel it and does not move.
template <int N>
struct BlockOne {
    static constexpr int kPoints = N;
    static constexpr bool kTwo = false;
    int32_t a[4];
    simd::F4 nx, ny;      // normal, from A outwards; the tangent is (ny, -nx)
    simd::F4 u;           // n . (lever of A): minus the lever of friction
    simd::F4 l[N];        // lever of A x n
    simd::F4 k;           // K_01
    simd::F4 kk[N], m[N]; // K_ii and 1 / K_ii; m = 0: this lane is empty
    simd::F4 s[N];        // gap at the start of the step
    simd::F4 j[N];        // normal impulses
    simd::F4 ft, jt, mu;  // friction: inverse mass, impulse, coefficient
    simd::F4 belt;        // m/s, speed of the surface
    simd::F4 mA, iA;
    simd::F4 total;       // normal impulse of the whole step
    simd::F4 roll, rollMass, rollJ;  // rolling resistance: lever, inverse mass, impulse
    simd::F4 rel[N], bounce;         // approach speed before the step, restitution
    int32_t rolls, bounces, pad[2];
};
template <int N>
struct BlockTwo : BlockOne<N> {
    static constexpr bool kTwo = true;
    int32_t b[4], write[4];  // write: 0 for a kinematic body, which is read by many and changed by none
    simd::F4 l0, u0;         // lever of B = lever of A + (cA - cB): what this adds to l and to u
    simd::F4 mB, iB;
};

class ContactSolver {
public:
    ContactSolver() = default;
    // Everything here is rebuilt in every step, so a snapshot does not need it.
    ContactSolver(const ContactSolver&) {}
    ContactSolver& operator=(const ContactSolver&) { return *this; }

    void build(World::Data& d, float h);
    void warm(BodyState* s, Jobs& jobs);
    void solve(BodyState* s, Jobs& jobs, bool bias);
    void bounce(BodyState* s, Jobs& jobs, float threshold);
    void store(World::Data& d);

    int colors() const { return colors_; }
    int blocks() const { return blocks_; }
    int overflow() const { return overflow_; }
    int manifolds() const { return int(items_.size()); }
    size_t bytes() const;
    std::vector<uint64_t>& scratch(size_t n) { used_.assign(n, 0); return used_; }  // free until build()

private:
    static constexpr int kColors = 128;    // 0..63 between moving bodies, 64..127 against the rest
    static constexpr int kSerial0 = 63, kSerial1 = 127;  // what did not fit: solved one by one
    struct Item {
        int32_t contact, bodyA, bodyB;
        int32_t a, b, write;           // a, b, write: indices into the state
        uint8_t kind;                  // 0 1: with something still, 1 or 2 points; 2 3: two bodies
        uint8_t color;
        bool flip;                     // body B of the contact is A here
    };
    struct Span { int32_t first = 0, count = 0; };

    template <class Op> void run(Jobs& jobs, Op&& op);
    template <class Op> void runPart(int color, int begin, int end, Op&& op);
    template <class Block> void fill(World::Data& d, Block& c, const int32_t* lanes);
    template <class Block> void put(World::Data& d, const Block& c, const int32_t* lanes);
    template <class Op> void eachBlock(World::Data& d, Op&& op);

    std::vector<Item> items_;
    std::vector<uint64_t> used_;
    std::vector<int32_t> lanes_;           // 4 item numbers per block, all kinds one after another
    std::vector<int32_t> cursor_;
    int32_t blockStart_[5] = {};
    Span table_[kColors][4];
    std::vector<BlockOne<1>> one1_;
    std::vector<BlockOne<2>> one2_;
    std::vector<BlockTwo<1>> two1_;
    std::vector<BlockTwo<2>> two2_;
    float invH_ = 0, pushout_ = 0, scale_ = 1, slop_ = 0;
    Soft soft_, softStatic_;
    int colors_ = 0, blocks_ = 0, overflow_ = 0;
    bool bouncy_ = false;
};

}  // namespace d3::phys::d2
