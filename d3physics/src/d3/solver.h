// D3 Physics 3D: the contact solver.
//
// Four contacts at a time, one per SIMD lane. The contacts are coloured: no two contacts of one
// colour share a moving body, so a colour can be solved in any order and on any number of
// threads with the same result.
//
// What is special here is the shape of the constraint. All points of a flat contact have the same
// normal n, so with l_i = lever_i x n the approach speed of point i is
//     n . (vB - vA)  +  k . wB  +  l_i . (wB - wA),      k = (cA - cB) x n
// and the influence of point j on point i is one precomputed number K_ij. The points are solved
// against each other on those few numbers, and the bodies are touched once per pass, not once per
// point. That is less than half of the usual arithmetic and two thirds of the usual memory.
//
// The rest pose. A soft contact gives way a little under a load. If the levers followed that, a
// tower would lean, lean more because it leans, and fall at about 15 storeys: soft columns buckle.
// Stones do not. So the normal and the levers are those of the pose in which the contact was found,
// until the bodies have really moved (a millimetre) or turned (a degree); only the gaps are always
// measured in the pose of now. (Box3D keeps its anchors for the same reason.)
#pragma once

#include <cstdint>
#include <vector>

#include "d3/core/jobs.h"
#include "d3/core/simd.h"
#include "d3/physics/d3/world.h"

namespace d3::phys::dim3 {

// What the solver changes. Entry 0 is the world: always at rest, never written.
struct alignas(64) BodyState {
    float v[4], w[4];    // m/s, rad/s
    float dp[4], dr[4];  // movement and rotation since the start of the step
};
struct alignas(64) BodyFixed {
    Mat3 R;              // the orientation in which the inertia was taken
    Sym3 I;              // inverse inertia, world axes
    float invMass;
};
// Gravity and other steady pushes per sub-step; dv[3], dw[3] are the damping factors. v0, w0: the
// velocity before the constraints of this sub-step pushed, which is what makes warm starting free.
struct alignas(64) BodyDrive { float dv[4], dw[4], v0[4], w0[4]; };

struct Soft { float biasRate = 0, massScale = 1, impulseScale = 0; };
inline Soft makeSoft(float hertz, float zeta, float h) {
    if (hertz == 0) return {0, 1, 0};
    const float omega = 6.28318530717958647692f * hertz, a1 = 2 * zeta + h * omega, a2 = h * omega * a1, a3 = 1 / (1 + a2);
    return {omega / a1, a2 * a3, a3};
}

struct S3x4 { simd::F4 xx, yy, zz, xy, xz, yz; };

// Contacts of a moving body A with something that does not feel it.
template <int N>
struct alignas(16) BlockOne {
    static constexpr int kPoints = N;
    static constexpr bool kTwo = false;
    int32_t a[4];
    simd::V3x4 n, t1;     // normal from A to B, first tangent; the second is n x t1
    simd::V3x4 r;         // where friction acts, seen from the centre of A
    simd::V3x4 l[N];      // lever x normal
    simd::F4 k[N == 4 ? 6 : 1];  // K_01 or K_01 K_02 K_03 K_12 K_13 K_23
    simd::F4 kk[N], m[N]; // K_ii and 1 / K_ii; m = 0: this lane has no such point
    simd::F4 s[N];        // gap at the start of the step
    simd::F4 j[N];        // normal impulses
    simd::F4 f11, f12, f22, ft;  // inverse masses of the friction rows and of the twist
    simd::F4 j1, j2, jt;
    simd::F4 mu, arm;     // friction coefficient; lever of the twist friction
    simd::F4 g1, g2;      // surface speed of a conveyor
    simd::F4 total;       // normal impulse of the whole step
    simd::V3x4 mA;        // inverse mass, 0 along a locked world axis
    S3x4 IA;
    int32_t extra;        // bounce and rolling, -1: none
    int32_t pad[3];
};
template <int N>
struct alignas(16) BlockTwo : BlockOne<N> {
    static constexpr bool kTwo = true;
    int32_t b[4], write[4];  // write: 0 for a kinematic body, which is read by many and changed by none
    simd::V3x4 k0, d;     // k and cA - cB of the formula above
    simd::V3x4 mB;
    S3x4 IB;
};
struct alignas(16) BlockExtra {
    simd::F4 rel[4];      // approach speed before the step
    simd::F4 bounce;      // restitution
    simd::F4 roll;        // lever of the rolling resistance
    S3x4 rollMass;
    simd::V3x4 rollJ;
    int32_t hasBounce, hasRoll;
};

class ContactSolver {
public:
    ContactSolver() = default;
    // Everything here is rebuilt in every step, so a snapshot does not need it.
    ContactSolver(const ContactSolver&) {}
    ContactSolver& operator=(const ContactSolver&) { return *this; }
    ContactSolver(ContactSolver&&) noexcept = default;
    ContactSolver& operator=(ContactSolver&&) noexcept = default;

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

    struct Item {
        int32_t contact;
        int32_t a, b, write;   // indices into the state
        int16_t sub;           // which manifold of the contact
        uint8_t kind;          // 0 1 2: one body with 1, 2, 4 points; 3 4 5: two bodies
        uint8_t color;
        bool flip;             // body B of the contact is A here
    };

private:
    static constexpr int kColors = 128;    // 0..63 between moving bodies, 64..127 against the rest
    static constexpr int kSerial0 = 63, kSerial1 = 127;  // what did not fit: solved one by one
    struct Span { int32_t first = 0, count = 0; };

    template <class Op> void run(Jobs& jobs, Op&& op);
    template <class Op> void runPart(int color, int begin, int end, Op&& op);
    template <class Block> void fill(World::Data& d, Block& c, const int32_t* lanes, int32_t extra);
    template <class Block> void put(World::Data& d, const Block& c, const int32_t* lanes);

    std::vector<Item> items_;
    std::vector<uint64_t> used_;
    std::vector<int32_t> lanes_;   // 4 item numbers per block, all kinds one after another
    std::vector<int32_t> cursor_, extraOf_;
    int32_t laneStart_[6] = {};
    Span table_[kColors][6];
    std::vector<BlockOne<1>> one1_;
    std::vector<BlockOne<2>> one2_;
    std::vector<BlockOne<4>> one4_;
    std::vector<BlockTwo<1>> two1_;
    std::vector<BlockTwo<2>> two2_;
    std::vector<BlockTwo<4>> two4_;
    std::vector<BlockExtra> extras_;
    float invH_ = 0, pushout_ = 0, scale_ = 1;
    Soft soft_, softStatic_;
    int colors_ = 0, blocks_ = 0, overflow_ = 0;
    bool bouncy_ = false;
};

}  // namespace d3::phys::dim3
