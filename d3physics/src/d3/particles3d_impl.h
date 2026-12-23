// Inside of ParticleMatter. Internal.
//
// Units of the solver: displacements per sub-step (m). A pressure p is kept as lam = p * dt^2 / kRef, so that
// the push between two particles is  dx_i = w_i * sum (lam_i + lam_j) * c_ij * (x_i - x_j)  with w = kRef / density.
#pragma once

#include <vector>

#include "d3/core/jobs.h"
#include "d3/physics/d3/particles3d.h"
#include "d3/physics/d3/world.h"
#include "world_impl.h"

namespace d3::phys::dim3 {

constexpr float kRef = 1000;       // kg/m^3
constexpr float kReach = 2.0f;     // radius of the kernel in spacings
constexpr int kBonds = 18;         // of a jelly particle: the lattice neighbours along edges and face diagonals
constexpr int kStill = 40;         // steps of rest before sleep
constexpr int kHalfX = 1024, kHalfY = 512;  // cells from the origin to the edge
constexpr int kMaxPlanes = 4;      // walls seen by one particle

using Floats = std::vector<float>;

namespace matter {               // apart: fracture has a Bond, too, and the linker would mix them up without a word
struct Touch {                     // a particle near a wall: a plane
    Vec3 n;                        // out of the wall
    Vec3 arm;                      // from the centre of the body
    float gap = 0;                 // from the surface to the centre of the particle, at the predicted place
    Vec3 press;                    // how fast the wall's share of the density falls when the particle moves, 1/m
    float share = 0;               // of a full neighbourhood that lies in the wall
    float mu = 0, rough = 0;       // friction of the pair; of the shape
    Vec3 slide;                    // displacement of the wall in this sub-step
    int32_t body = -1;             // slot; -1: can not be moved
    int32_t partner = -1;          // index in the sums of the chunk, later of the slab
};
struct Bond { int32_t to = -1; float rest = 0; float pull = 0; };  // to: slot id; pull: accumulated, solver units
constexpr int kSeepGrid = 12;      // samples along one side of the footprint of a body; finds the area of a circle to 1%
struct Partner {                   // a dynamic body
    int32_t slot = -1;
    uint8_t lockLinear = 0, lockAngular = 0;  // bits x, y, z: does not move that way
    float invMass = 0;
    Sym3 invI;
    Vec3 dv, dw;                   // what the matter changed so far
    Vec3 push, spin;               // impulses of the current iteration, N*s
    float weight = 0;              // mass of the particles that press on it
    // of seep(): impulse of the water in gaps too thin for particles, N*s, N*m*s
    Vec3 lift, liftSpin;
    struct Rim { float pressure = 0, count = 0, weight = 0; } rim[8];
    float low = 0, half[2] = {}, middle[2] = {};
    float closed[kSeepGrid * kSeepGrid] = {};  // 0..1: share of this column under the body that particles can not reach
    float covered = 0;             // m^2 of these that particles do push on, from the side
    float footprint = 0, carried = 0;  // m^2: the whole underside; what particles push up on anywhere
    int32_t samples = 0, sampleEnd = 0;
};
inline Vec3 unlocked(Vec3 v, uint8_t lock) { return {lock & 1 ? 0 : v.x, lock & 2 ? 0 : v.y, lock & 4 ? 0 : v.z}; }
struct Seep { Vec3 at; float area = 0, push = 0; int32_t under = -1; };  // at: from the centre of the body; m^2; N*s; body below
struct Push { int32_t body = -1; Vec3 p, l; float weight = 0; };
struct Cell { uint32_t key; int32_t start; };
struct Slab {                      // a fixed run of particles, the unit of work of the solver
    int32_t a = 0, b = 0;          // whole blocks of 4
    int32_t reach = 0;             // it writes to [a, reach); a: no pairs
    std::vector<int32_t> near;     // blocks of 4 neighbours that come later
    size_t used = 0;               // of near
    Floats c;                      // 4 per block
    Floats out;                    // what the pairs give, [block][number][4]
    std::vector<Push> sums;        // to bodies
    std::vector<int32_t> scan, candidates;
    double error = 0;
    int64_t pairs = 0;
    int pressed = 0;
};
struct Placed {                    // a shape near a cell: where it is at the start and at the end of the sub-step
    int32_t shape = -1;
    bool dynamic = false;
    float outer = 0, way = 0;      // of the body: radius, how far its centre moves
    Vec3 v, w, belt;               // speeds; of the surface itself
    Vec3 centre, origin0, origin;  // of the body; of the shape
    Quat turn0, turn;
};
struct Chunk {                     // some cells, the unit of work of the walls
    std::vector<Touch> touches;
    std::vector<Push> sums;
    std::vector<int32_t> shapes;
    std::vector<Placed> placed;
};
struct Source { DVec3 centre; Vec3 dir, a, b; float radius = 0, speed = 0, way = 0; int matter = 0, perLayer = 0; };
}  // namespace matter
using namespace matter;

struct ParticleMatter::Data {
    ParticleDesc desc;
    ParticleParams* params = nullptr;
    std::vector<uint8_t> doomed;   // scratch of flow() and sort()
    Jobs* jobs = nullptr;
    ParticleStats stats;
    std::vector<Matter> matters;
    std::vector<Source> sources;
    GravityWatch pull;

    // ---- sorted by cell; padded with 4 far away
    int n = 0;
    Floats x, y, z;                // relative to the origin
    Floats vx, vy, vz;
    Floats lam;
    Floats stirred, dense;         // for spray: rms velocity difference, m/s; density in shares
    Floats bears;                  // true pressure / lam, from the neighbours it has
    Floats calm;                   // lam, averaged over a few sub-steps; as s
    Floats shear[6];               // shear stress xx yy zz xy xz yz, solver units; only if a solid is there
    std::vector<uint8_t> mat;
    std::vector<uint16_t> still;   // steps at rest
    std::vector<int32_t> id;       // slot
    std::vector<uint32_t> born;    // order of birth
    // ---- by slot
    std::vector<int32_t> where, freeSlots;
    std::vector<uint32_t> gen;
    std::vector<Bond> bonds;       // kBonds per slot, once a jelly exists
    uint32_t births = 0;
    float lastDt = 0;
    int64_t steps = 0;

    // ---- scratch of a sub-step
    Floats ox, oy, oz;             // where the particle came from
    Floats px, py, pz;             // correction of the predicted place
    Floats w, diag, err, lost, last;  // err: density error at the predicted place
    Floats record;                 // read by the pairs of buildLists()
    Floats qx, qy, qz;             // change of velocity by the calming of neighbours
    Floats evenX, evenY, evenZ;    // where equal pressure everywhere would push it
    Floats up;                     // 1 awake, 0 asleep; only if somebody sleeps
    Floats L[6], T[9], shearGain;  // from here on only if a solid is there
    Floats dx, dy, dz, made;       // v dt + p; density error made by v
    Floats rawX, rawY, rawZ, gone; // solids: the last pushes before the walls; what the pressure changed by since
    Floats firm;                   // 1 holds, 0 flows; lives on to the next sub-step
    std::vector<uint8_t> heavy;    // it or a later neighbour carries shear stress
    // Tuned on still water in a tank, dam breaks and heaps (tests/test_particles3d.cpp):
    float pressureOmega = 0.6f, shearOmega = 0.22f;   // relaxation
    int shearEvery = 2;            // iterations per update of the shear stress
    float momentum = 1;            // of Nesterov
    float calmRate = 0.2f;         // per sub-step
    float firmness = 10;
    float rowShare = 0.5f;         // of the row sum in the diagonal
    float bleed = 0.05f;           // share of an old density error undone per sub-step, at most
    float bleedRate = 0.6f;        // the same per second and iteration: faster than the pressure of a deep column can follow,
                                   // and still water is stirred for ever
    float bled = 0;                // the share in use
    float slack = 0.12f;           // matter with more than this missing falls together freely
    float hardAt = 0.5f;           // spacings between a wall and the nearest centre
    float lossGain = 1.4f;         // 1: exact on a lattice
    float standOff = 0.25f;        // spacings: matter keeps this much too far from floating bodies; measured, taken off again
    float wallDrag = 1.5f;         // smoothing against walls, times their friction
    std::vector<int32_t> first, blocks, touchFirst;
    std::vector<uint8_t> touchCount, asleep;
    std::vector<uint32_t> keys, keys2;
    std::vector<int32_t> order, order2;
    std::vector<Cell> cells;
    std::vector<Cell> rows;        // cells with one y and z (key >> 11); along x the particles of a row are in order
    std::vector<uint8_t> cellFlags;
    std::vector<Chunk> chunks;
    std::vector<Slab> slabs;
    std::vector<Touch> touches;    // of all, by particle
    std::vector<Partner> partners;
    std::vector<int32_t> partnerOf;
    Floats tmpF;
    std::vector<int32_t> tmpI;
    std::vector<int32_t> fastBodies;
    struct Held {                  // a body: what the matter did to it
        int32_t body, slot;
        Vec3 force, torque;        // mean over the step, N, N*m
        Vec3 push, spin;           // smoothed over the last sub-steps
        Vec3 left;                 // velocity it was left with
        Vec3 lift, liftSpin;       // of seep(), N, N*m, smoothed
        Vec3 pull;                 // m/s^2, what everything else does to it: gravity, but also the floor it lies on
        Vec3 drift;                // m/s, asleep and afloat: how it would sink or rise by now; the water answers to it
        bool now;
    };
    std::vector<Seep> seeps;
    std::vector<int32_t> below;    // scratch of seep()
    std::vector<int32_t> heldOf;   // by slot of the body, -1
    std::vector<Held> held;        // bodies touched in the last step
    struct Support { int32_t body; DVec3 x; Quat q; };
    std::vector<Support> supports;  // bodies near the matter, where they were when it came to rest
    std::vector<uint32_t> wakeKeys;
    float h = 0, bodyReach = 0;
    float stepDt = 0;              // s, of the whole step
    float sinceStep = 0;           // s, from the start of the step to this sub-step
    // lost: what the pairs of a particle must carry for the missing ones behind walls
    // Calibrated once on the lattice, where a particle has no error and pressure passes evenly:
    float rest = 1;                // sum of the kernel
    float carry = 1;               // true pressure / lam of the solver
    float wallAmount = 1;          // density of a full half space, in shares of `rest`
    float mirror = 2;              // what a wall gives back, in shares of lam
    void calibrate();
    bool solids = false, jelly = false;

    Jobs& runner();
    void resize(int count);
    int put(Vec3 at, Vec3 v, int matter);
    void erase(std::vector<uint8_t>& dead);
    void wakeAround(const std::vector<uint8_t>& dead);
    void checkSupports(const World::Data& world);
    void noteSupports(const World::Data& world);
    void makeBonds(int from, int to);
    void flow(float dt);           // sources

    void sort();
    void sleepCells();
    // steps: sub-steps this one answers for, 2 when a light one follows
    void buildLists(Vec3 fall, float dt, int steps, bool forReaders, bool search);
    void coast(float dt, bool walls);
    float reaches(Vec3 fall, float dt) const;  // fall: what gravity just added to the speeds; forReaders: fills stirred and bears
    void solve(float dt, int iterations);
    void finish(float dt, const World* world);
    void findWalls(World::Data* world, float dt);
    void readBodies(World::Data& world, float dt);
    bool afloat(const World::Data& wd, int slot) const;
    void giveBack(World& world, float dt, float share);
    void seep(World::Data& world, float dt);
    void pressDown(World::Data& world);
    template <bool kMoved> void spread(float dt, bool shearToo);     // displacements from the stresses
    void correct(bool firstTime, bool shearToo, float omega, float beta, float dt);  // stresses from the displacements
};

// Share of a full neighbourhood behind a plane at distance q*h, for the kernel (1-q)^3; and -d/dq of it.
inline float wallShare(float q) { const float t = q < 1 ? 1 - q : 0; const float u = t < 1 ? t : 1; const float u2 = u * u; return 30 * u2 * u2 * u * (0.05f - u * (1.0f / 30)); }
inline float wallSlope(float q) { const float t = q < 1 ? 1 - q : 0; const float u = t < 1 ? t : 1; const float u2 = u * u; return 30 * u2 * u2 * (0.25f - 0.2f * u); }

// The same for a point at the signed distance x*h outside a plane, inside too.
inline float halfSpace(float q) { return q >= 0 ? wallShare(q) : 1 - wallShare(-q); }

// Next to a wall the neighbours behind it are missing, and with them a share of every force along the wall: the
// layer would weigh more than its surroundings and creep down for ever. The share, for a wall at distance q*h
// (the integral of c * t^2 over the half space behind it, t: along the wall).
inline float wallLoss(float q) { return q < 1 ? 0.5f - q * (1.5f - q * q * (5 - q * (7.5f - q * (4.5f - q)))) : 0; }

}  // namespace d3::phys::dim3
