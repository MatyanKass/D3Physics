// D3 Physics 3D: what a SoftWorld is made of. Internal; the public side is d3/physics/d3/soft.h.
//
// An object owns arrays of particles, relative to its own origin (a double), and lists of
// constraints. Every list is a sequence of "colours": within one, no two constraints share a
// particle, so they can be solved four at a time and on any number of threads with the same bits.
//
// One sub-step: particles move freely; chains (whole lines), pairs, bends, tetrahedra are solved
// once; then contacts. Velocities are what the positions did.
//
// Rigid bodies take part through proxies: copies that move through the sub-steps, take the impulses
// at once, and hand their sum to the world as a force. How a light sheet carries a heavy body: a
// particle that is pinned to a body or pressed by it is "bound" to it while the constraints are
// solved. Lines of threads are solved together with the body, see soft_couple.cpp. For all other
// constraints a bound particle weighs as much as its share of the body: along the normal the whole
// share, along the surface as much as friction allows. Written W = ws * 1 - s * s^T, with ws and
// s (lx, ly, lz) per particle.
#pragma once

#include <cstddef>
#include <cstdint>
#include <memory>
#include <new>
#include <vector>

#include "d3/core/jobs.h"
#include "d3/core/simd.h"
#include "d3/physics/d3/soft.h"
#include "world_impl.h"

namespace d3::phys::dim3::soft {

using simd::F4;
using simd::M4;
using simd::V3x4;

template <class T> struct Aligned {
    using value_type = T;
    Aligned() = default;
    template <class U> Aligned(const Aligned<U>&) {}
    T* allocate(size_t n) { return static_cast<T*>(::operator new(n * sizeof(T), std::align_val_t(64))); }
    void deallocate(T* p, size_t) { ::operator delete(p, std::align_val_t(64)); }
    template <class U> bool operator==(const Aligned<U>&) const { return true; }
};
template <class T> using AVec = std::vector<T, Aligned<T>>;

// Runs chunks either on the threads or, inside a job that is already parallel, in place. The
// pieces are the same in both cases.
struct Runner {
    Jobs* jobs = nullptr;  // null: in place
    int worker = 0;
    template <class F> void chunks(int count, int grain, F&& fn) const {
        if (jobs) { jobs->chunks(count, grain, fn, "soft"); return; }
        for (int c = 0, b = 0; b < count; ++c, b += grain) fn(c, b, b + grain < count ? b + grain : count, worker);
    }
};

// ---------------------------------------------------------------- constraints

struct EdgeLanes { float rest[4]; float k[4]; };  // m; compliance m/N under tension. rest < 0: no edge here

// Four lines of equal length (short ones are padded). Where the particles of step k are:
struct ChainGroup {
    enum Mode : uint8_t { Column, Row, Index };
    int32_t first = 0;    // Column: particle (k = 0, lane 0); Row: the same; Index: into ChainSet::index
    int32_t stride = 0;   // Column: from k to k + 1; Row: from lane to lane
    int32_t points = 0;
    int32_t edges = 0;    // first one in ChainSet::edges, points - 1 of them
    Mode mode = Index;
    bool holds = false;   // one of its particles is pinned
};
struct ChainSet {
    std::vector<ChainGroup> groups;
    std::vector<int32_t> index;   // 4 per point; -1: padding
    AVec<EdgeLanes> edges, asMade; // asMade: put aside while the coarse copy is solved
    AVec<float> pull;             // 4 per edge group: sum of the tension over the step, if anyone asks
    AVec<float> longer;           // m, 4 per edge group: how much longer than at rest after the last sub-step
    AVec<float> slack;            // 4 per edge group, 1: hardly pushed at the end of the last sub-step
    // Lines with bodies: the pull each edge had when the motion of the bodies was found. One that was slack
    // then and is taut after they moved meets bodies that no longer give way in the calculation; it gets
    // their give on top, or it would tear at them with its whole stiffness.
    AVec<float> seen;
    AVec<float> allowed;          // m, coarse copy: elastic stretch of the threads below, smoothed over time
    // Taut lines resist being moved sideways: tension / length, N*h^2/m per particle. A line that
    // crosses them counts it as a drag; what the drag swallows is noted and given back.
    AVec<float> across;
    std::vector<uint8_t> taut;    // by group: `across` is not zero there
    std::vector<Vec3> lost;       // by group, N*s*h
    bool anyTaut = false;
    float slackening = 1;         // compliance under pressure / under tension
    float relax = 0;              // s: viscosity / stiffness
    float bend = 0;               // compliance of |a - 2b + c|, m/N; 0: no bending
    bool shaped = false;          // bends towards the rest shape (strands)
    int grain = 4;                // groups per chunk
    std::vector<int32_t> groupOf; // by particle; -1: in none
    std::vector<uint8_t> heavy;   // by group, in this sub-step: 1 it has loaded particles, 2 on bodies that can move
};
struct alignas(16) PairBlock { int32_t a[4], b[4]; float rest[4], k[4]; };  // a[lane] < 0: nothing
struct alignas(16) BendBlock { int32_t p[4][4]; float c[4][4]; float k[4]; float rest[4]; };  // |sum c_i x_i| = rest
struct alignas(16) TetBlock { int32_t p[4][4]; float d[9][4]; float volume[4]; float q[4][4]; };   // d: inverse of the rest edges, columns; volume 0: nothing; q: how it is turned (x y z w)
template <class B> struct Colored {
    AVec<B> blocks;
    std::vector<int32_t> start;   // of every colour, and the end
    int colors() const { return start.empty() ? 0 : int(start.size()) - 1; }
};

struct Pin {
    int32_t particle = 0;
    int32_t body = -1;            // World id; -1: the world
    DVec3 place;                  // body < 0: where it should be
    Vec3 local;                   // body >= 0: in the core frame
    float strength = 1e30f;
    Vec3 force;                   // N on the holder, mean over the last step
    bool fresh = true;            // `local` is not known yet
    // during a step
    int32_t proxy = -1;
    Vec3 from, to;                // world pins: walks there, relative to the origin
    Vec3 now, sum, total;         // the anchor in this sub-step; N*s of the last one, of the step
    Vec3 push;                    // what the chains pull, N*s*h (pins of the world)
};
struct Tether { int32_t particle, anchor; float length; };

// ---------------------------------------------------------------- contacts, found once per step

// The plane dot(n, y) >= offset, in the core frame of the body. Balls and capsules do not turn their
// surface when they roll, so for them the distance is taken anew in every sub-step: offset is the
// distance from the centre (the axis), n only tells the side (world axes).
struct Touch { int32_t particle, near; Vec3 n; float offset, slack, mu; };
struct alignas(16) ContactBlock { int32_t p[4]; float nx[4], ny[4], nz[4], offset[4], slack[4], mu[4]; };
struct ContactRun { int32_t proxy, round, first, count; };  // round: index in `near`, -1: flat shapes of the body.         // blocks of one body, particles all different
// A point of a body (corner, centre of a ball) against a triangle of the surface.
struct PointContact { int32_t p[3]; float w[3]; int32_t proxy; Vec3 local; float reach, side, slack, mu; };

struct Proxy {
    int32_t body = -1;            // slot
    int32_t root = -1;            // union-find over dynamic bodies
    bool dynamic = false, asleep = false;
    DVec3 x;
    Quat q;
    Mat3 R;
    Vec3 ahead, whirl;            // m/s, rad/s: how much faster it is here than in the World, see afterwards()
    Vec3 v, w, a;                 // a: what the world will do to it, as in the last step
    float invMass = 0;
    Vec3 open{1, 1, 1};           // 0: this world axis is locked
    uint8_t lockTurn = 0;
    Vec3 invI;
    // A body much lighter than the particle pinned to it can not lead it: the two calculations would throw
    // it to and fro, farther every time. It counts as heavier here, and the World gets this share of the
    // impulses, so that it moves alike.
    float real = 1;
    Vec3 realTurn{1, 1, 1};
    Sym3 invIw;
    Vec3 J, L;                    // N*s, N*m*s about the centre, of the whole step
    Vec3 dJ, dL;                  // not applied yet
    // Its mass is shared out in proportion to what every particle or pin carried last time: then all
    // of them move as far as the body itself. Sum of that, N*s, and how many there are.
    float load = 0, loadNext = 0;
    int32_t loads = 0, loadsNext = 0;
    // Everything that touches such a body is solved by one thread. The others are shared by many: read only.
    bool moves() const { return dynamic || asleep; }
    void carry(float part) { if (moves()) { loadNext += part; ++loadsNext; } }
};
// What a rope and its bodies were before a line was solved, to try again with another friction.
struct Trial {
    AVec<float> x, y, z, ws, longer, slack, pull, across, seen;
    std::vector<uint8_t> taut;
    std::vector<Vec3> lost;
    std::vector<Pin> pins;
    std::vector<Proxy> bodies;
    std::vector<int32_t> which;   // proxies
    bool anyTaut = false;
};
struct NearShape {
    int32_t shape = -1, proxy = -1;
    Vec3 p, move, spin;           // pose relative to the object's origin; velocity at p
    Mat3 R;
    Aabb box;                     // relative to the origin, over the whole step
    Vec3 local, axis;             // the centre and, times half the length, the axis of a capsule in the core frame
    bool round = false;           // ball or capsule
    float mu = 0, small = 0;      // small: motion per step beyond this needs a ray
};
struct Still { int32_t body = -1; DVec3 x; Quat q; };  // id and pose of a static body
struct BodyMemory { int32_t body = -1; Vec3 v, dv, ahead, whirl; };  // id; velocity seen last time, what we added; see Proxy

// n: out of the body, world axes. part: N*s it carried in the last sub-step. The surface: like a
// Touch (flat: the plane; round: offset is the distance from the axis); offset < 0: not known.
struct Loaded { int32_t particle, proxy; Vec3 n; float part = 0, mu = 0; int32_t body = -1, round = -1, shape = -1; Vec3 local; float offset = -1; };
struct Bound {                // a loaded particle or one pinned to a body, within a sub-step
    int32_t particle = 0, proxy = 0, pin = -1, round = -1;
    Vec3 n;                   // out of the body; 0: held in all directions
    Vec3 r, local;            // from the centre of the body, world axes; core frame
    float mu = 0;
    float wt = 0;             // inverse mass along the surface, with the drag; 0: sticks
    float ws = 0, wn = 0;     // with a share of the body: along the surface, along n
    Vec3 start;               // where it would go by itself
    Vec3 away;                // see weld
    float stick = 0;
    float yields = 0;         // inverse mass of the body here, in its softest direction
    Vec3 u;                   // motion with the body in the lines that are being solved
    Vec3 P, J;                // for the body: N*s*h, not handed over yet; N*s, sum
    bool fixed = false;       // the body does not give way: the lines need not know it, see takeLoads
};
struct Between { int32_t on, by; double K[36]; };  // force on one body from unit motions of another
struct BodySum { double K[36], F[6]; std::vector<Between> others; };
struct Mover { int32_t proxy; double A[36], M[36], f[6], q[6], r[6], z[6], p[6], Ap[6]; };  // one body in the common system
struct Pair { int32_t a, b; };
struct Push { Vec3 J, L; int32_t count = 0; };
// Two soft things: a vertex (or a place on a piece of a rope, u from i[0] to i[1]) of one against a
// place w on a triangle (or a piece, w[2] = 0) of the other.
struct Meeting {
    int32_t points, solid;        // where the two are in SoftWorld::Data::objects
    int32_t i[2], j[3];
    float u, w[3];
    float close;                  // m: how much nearer they would come during the step
    Vec3 n;                       // from the surface to the point when it was found
    float reach, slack, mu;       // m: distance to keep; how much of it was missing already
    int8_t side = 0;              // +-1: along the normal of the triangle; 0: along the line between the two
    int8_t face = 0;              // the side of the surface it was on when it was found, by its normals; 0: beside the rim
    bool near = false;            // in the last sub-step
    bool line = false;            // two pieces, not a point and a triangle
    int32_t next = -1;            // another one of the same point, in the search
};

// ---------------------------------------------------------------- an object

constexpr int kPlanes = 3;        // a particle can touch at once: a corner has three

struct Object {
    bool alive = false;
    uint32_t gen = 0;
    SoftKind kind = SoftKind::Cloth;
    SoftDef def;
    DVec3 origin;
    int32_t n = 0;                // particles; the arrays have a little more, all zero
    AVec<float> x, y, z, px, py, pz, vx, vy, vz;
    AVec<float> w, ws;            // inverse mass; the one the constraints see
    AVec<float> nx, ny, nz, area; // unit normals; m^2 of the surface that belongs to the particle
    int32_t surface = 0;          // particles 0..surface-1 can touch things (all, unless a solid body)

    std::vector<ChainSet> chains;
    Colored<PairBlock> pairs;
    float pairScale = 1;          // compliance under pressure / under tension
    Colored<BendBlock> bends;
    Colored<TetBlock> tets;
    float mu = 0, lambda = 0;     // Pa
    float young = 0, density = 1; // Pa, kg/m^3: for the number of sub-steps
    float innerDamping = 0;       // 1/s
    float yield = 1e30f, creep = 0, maxPlastic = 0;
    std::vector<float> plastic;   // strain remembered, per tet lane

    std::vector<uint32_t> tris, shown;    // all; without the torn ones (or line pieces)
    std::vector<uint8_t> triDead;
    std::vector<int32_t> triStart, triList;  // triangles around a particle
    bool torn = false;
    uint32_t version = 1;
    float lightest = 0, mass = 0;         // 1/kg: the largest inverse mass; kg: all together
    int32_t gridX = 0, gridY = 0;         // of a sheet, 0: a general mesh
    float cell = 0;                       // typical distance of neighbours
    bool closed = false;
    float gauge = 0, restVolume = 0;      // Pa; m^3
    double freeVolume = 0;                // m^3 the gas would have reached in the last sub-step without the threads
    float edgeStrength = 1e30f;           // N per metre (cloth) or N (rope)
    float perStretch = 0;                 // cloth: 1 / ClothDef::stretch

    // Strands
    int32_t strands = 0, points = 0;
    AVec<float> tx, ty, tz;       // rest shape, core frame of `follow` or relative to `origin`
    AVec<float> gx, gy, gz;       // where the rest shape is now; closed surfaces: growth of the volume
    AVec<float> hold;             // (2 pi f)^2 per particle
    int32_t follow = -1;          // World id
    int32_t followProxy = -1;
    bool followFresh = false;     // tx .. are still as made: relative to `origin`, turned like the world
    Quat followTurn;              // frame of addStrands seen from the core frame
    Quat rootTurn;                // that frame in the world, now

    float twist = 0, twistStiffness = 0;  // Rope: rad, N*m/rad
    Vec3 twistA, twistB;          // marks on the two holders, their frames
    int32_t twistHolders[2] = {-2, -2};

    // A sheet also has a coarse copy: every 8th thread or so, as long pieces that only pull. It is
    // solved first and carries a load across the whole sheet at once; its motion is spread over the
    // particles between (a hat function each way), and weighed the same way, so momentum stays.
    std::vector<Object> coarse;                   // none or one
    std::vector<int32_t> lineX, lineY;            // which columns and rows it consists of
    std::vector<int32_t> cellX, cellY;            // coarse cell of every column and row, and how far into it
    AVec<float> partX, partY, lanes;              // lanes: the motion along the coarse rows, for every column

    std::vector<Pin> pins;
    std::vector<Tether> tethers;
    bool wantTethers = false, pinsStale = true;   // pins came or went: tethers and `holds` are out of date
    bool selfCollision = false;
    float selfDistance = 0;

    // The air around a sheet that flutters, see soft_air.cpp
    float flutter = 0, wide = 0, perArea = 0;     // ClothDef::flutter; m, its shorter side; kg/m^2, with the water in it
    std::vector<int32_t> toL, toR, toU, toD;      // by particle: the ones differences are taken from
    AVec<float> bx, by, bz, steep;                // m/s in a sub-step; gx .. gz is the wind here

    // for the user
    std::vector<Vec3> restAt;     // as made, frame of the object (bindSkin, tests)

    // sleeping and rate
    bool awake = true;
    float still = 0, debt = 0;    // s: age of the watch; time not simulated yet
    bool restless = false;        // a particle went farther than sleepDistance since the watch started
    float settle = -0.45f;        // if positive: the part of every move that is taken back, see settleDown
    AVec<float> sx, sy, sz;       // positions when the watch started
    std::vector<int32_t> touching;  // World ids of the bodies it fell asleep with
    std::vector<int32_t> leaning;   // ids of the soft objects it fell asleep with
    float way = 0;                  // m: how far `box` reaches beyond the particles
    bool together = false;          // near another soft object: at full rate
    bool tangled = false;           // it, or what it lies together with, is stuck through another sheet, see tangledWith
    float ease = 0;                 // like settle; the same for all that lie together
    std::vector<Still> lying;       // static ones near it then

    // of this step
    bool active = false, simple = false;  // simple: low quality
    int32_t steps = 0;            // sub-steps
    float strain = 1;             // so many times more sub-steps are needed under the load of the last step
    float dt = 0;
    Aabb box;
    std::vector<NearShape> near;
    std::vector<std::vector<Touch>> found[kPlanes];   // per chunk
    AVec<ContactBlock> blocks;
    std::vector<ContactRun> runs, keys;
    std::vector<int32_t> keyOf;                   // by near shape
    std::vector<std::vector<Triangle>> triScratch;  // per chunk
    std::vector<int32_t> held;                    // number of its pin + 1; 0: free. Contacts leave pinned ones alone
    std::vector<Loaded> keep, before;
    std::vector<Bound> bound;
    std::vector<uint8_t> carries;                 // by particle: it is bound
    std::vector<int32_t> boundOf, lineGroups;     // by particle, -1: free; groups with bound particles
    std::vector<Pair> lines;                      // (proxy, group)
    std::vector<BodySum> sums;
    std::vector<Mover> movers;
    std::vector<Between> betweens;
    std::vector<Loaded> loaded;                   // particles that weigh as much as their share of a body
    std::vector<std::vector<Loaded>> pressed;     // per chunk, for the next sub-step
    AVec<float> press;                            // m: friction not used up yet, as motion of the particle under the load
    AVec<float> into;                             // N*s: pressed by it, in this sub-step
    AVec<float> grip;                             // kg borrowed along the surface; < 0: not known yet
    AVec<float> ux, uy, uz;                       // normal of the fixed surface it slides on while the lines are solved, else 0
    AVec<float> fx, fy, fz;                       // N*s*h: what the lines put on it, if its line has such particles
    AVec<float> lx, ly, lz;                       // s of W = ws - s s^T, zero without a load
    std::vector<Push> pushes;                     // per chunk
    std::vector<PointContact> points3;
    std::vector<Aabb> clusters;
    std::vector<Pair> selfPairs;
    std::vector<std::vector<Pair>> selfFound;     // per chunk
    // Other soft objects. The one that takes part and comes first in the list keeps the pair.
    std::vector<int32_t> company;                 // the others: numbers in SoftWorld::Data::objects
    std::vector<int32_t> felt;                    // those it pressed in this step
    std::vector<Meeting> meetings, best;
    float hit = 0;                                // how far the fastest of them come, / thickness
    float jolt = 0;                               // the farthest a particle was pushed in a sub-step, / thickness
    float crowd = 1;                              // so many times finer steps because of that
    std::vector<float> nearest;
    std::vector<uint8_t> inside;
    std::vector<int32_t> order, known, latest;
    std::vector<int8_t> sides;
    size_t heldOver = 0;                          // so many of the meetings are from the last step
    bool solved = false;                          // already, see slides
    bool ready = false;                           // could fall asleep
    bool broken = false;                          // something in it is no number, see stopThere
    std::vector<uint8_t> wrong;                   // per chunk, the same
    std::vector<Trial> trial;                     // none or one
    AVec<float> sorted;                           // x y z and the place in the rest shape, cell after cell
    std::vector<int32_t> cellStart, cellItem;
    std::vector<uint32_t> cellKey;
    int32_t contactCount = 0;
    std::vector<SoftTear> tears;
    float moved = 0, spread = 0;  // m^2 from the watch position: the farthest particle and the mean
};

// Four points of a line while it is solved, and the edge after them. Kept small: 64 of them have to
// fit into the first level cache together with what the edges are made of.
struct Node {
    V3x4 x;                       // position
    V3x4 e;                       // direction of the edge; while bending is solved: where the rest shape has the point
    V3x4 d;                       // first the row of the system, then the motion across the line
    V3x4 n, push;                 // only if one of the four rides on a surface: its normal (0: free); N*s*h, what the line puts on it
    F4 w, drag, stiff;            // 1/kg; N*h^2/m: of the lines that cross; tension / length of the edge
    F4 low, q, lam;
    M4 on, cut;
    uint32_t rides;               // 0: all four are free
};


// The cell of a grid, at the edge for what is outside; 0 for nan, which must never be made an int.
inline int cellAt(float v, int cells) { return v > 0 ? int(minf(v, float(cells - 1))) : 0; }

struct Step {                     // what the solvers of one group need
    std::vector<Proxy>* proxies = nullptr;
    std::vector<Object>* objects = nullptr;
    const World::Data* world = nullptr;
    const SoftParams* params = nullptr;
    Vec3 gravity;
    DVec3 drift;                  // m: how far the wind has come since the SoftWorld was made
    double blown = 0;             // the same along its way
};

// ---------------------------------------------------------------- soft_build.cpp

void allocate(Object& o, int n);
void buildSheet(Object& o, const ClothDef& d, int nx, int ny, float width, float height);
void buildSurface(Object& o, const ClothDef& d, const Vec3* v, int n, const uint32_t* t, int count);
void buildRope(Object& o, const RopeDef& d, const std::vector<Vec3>& pts);
void buildStrands(Object& o, const StrandsDef& d, const Vec3* roots, const Vec3* along, int count);
void buildTets(Object& o, const SoftBodyDef& d, const std::vector<Vec3>& v, const std::vector<int32_t>& tets);
void buildTethers(Object& o);
void notePins(Object& o);
void mapGroups(Object& o);                             // ChainSet::groupOf
void buildCoarse(Object& o, const ClothDef& d);
void cutCoarse(Object& o);                              // drops the long pieces that cross a tear
void trianglesAround(Object& o);
float surfaceVolume(const Object& o);
void breakEdges(Object& o, float dt, int most);         // where the tension was too high; fills o.tears
void dropTorn(Object& o);                               // rebuilds what is shown

// soft_air.cpp
void buildAir(Object& o);
void feelGusts(Object& o, const Step& s);
void airOn(Object& o, const Step& s, float h);

// soft_mesh.cpp: a lattice of cells cut into tetrahedra. inside(p), nearest(p) describe the solid.
struct TetMesh { std::vector<Vec3> verts; std::vector<int32_t> tets; };
TetMesh boxTets(Vec3 half, int nx, int ny, int nz);
TetMesh hullTets(const Hull& h, float cell);
TetMesh meshTets(const Vec3* v, int n, const uint32_t* t, int count, float cell);

// ---------------------------------------------------------------- soft_solve.cpp

void moveFree(Object& o, const Step& s, float h, const Runner& run);
struct LineScratch { AVec<Node> node; AVec<float> bay; };   // per worker
void solveInside(Object& o, const Step& s, float h, const Runner& run, std::vector<LineScratch>& scratch, bool odd);
// Lets the soft forces on pinned particles show as displacement, then hands over to the chains.
void settlePins(Object& o);
void settleDown(Object& o, const Runner& run);
void slowDown(Object& o, const Runner& run);    // the same for things that press others: they keep their weight
void dampInside(Object& o, float dt);
void finishVelocities(Object& o, const Step& s, float h, const Runner& run);
void updateNormals(Object& o, const Runner& run);
void flow(Object& o, float dt);                        // plastic

// ---------------------------------------------------------------- soft_couple.cpp

void takeLoads(Object& o, const Step& s, float h);      // binds; before the constraints
void keepTrial(Object& o, const Step& s);
void undoTrial(Object& o, const Step& s);
bool slides(const Object& o, const Step& s);            // a rope that hangs over something fixed
bool matchFriction(Object& o, const Step& s, float h);  // after a solve: was the friction right? If not, a better guess
void settleLoads(Object& o, const Step& s, float h);    // before the lines
void solveBound(Object& o, ChainSet& c, bool crossed, const Step& s, float h, const Runner& run, std::vector<LineScratch>& scratch);
void giveBack(Object& o, const ChainSet& c, const Step& s, float h);  // the lost momentum
void handOver(Object& o, const Step& s, float h, bool turn = true);
void passLoads(Object& o, const Step& s, float h);      // after them
size_t baySize(int points);                             // of LineScratch::bay

// ---------------------------------------------------------------- soft_contact.cpp

void findContacts(Object& o, const Step& s, const Runner& run);
void solveContacts(Object& o, const Step& s, float h, int sub, const Runner& run);
void findSelf(Object& o, const Runner& run);
void solveSelf(Object& o, float h);

// ---------------------------------------------------------------- soft_meet.cpp

bool canMeet(const Object& a, const Object& b);
bool reaches(const Object& a, const Object& b);  // a has particles where b may get to
void findMeetings(Object& o, int self, const Step& s, float dt);  // self: its number in Step::objects; dt: how far ahead
bool tangledWith(Object& o, int self, const Step& s);  // after findMeetings
void solveMeetings(Object& o, const Step& s, float h, int sub, int since);  // since: sub-steps after the search

// ---------------------------------------------------------------- small helpers

inline bool passes(const Filter& a, const Filter& b) {
    if (a.group == b.group && a.group != 0) return a.group > 0;
    return (a.category & b.mask) && (b.category & a.mask);
}
inline Vec3 at(const Object& o, int i) { return {o.x[size_t(i)], o.y[size_t(i)], o.z[size_t(i)]}; }
inline Vec3 before(const Object& o, int i) { return {o.px[size_t(i)], o.py[size_t(i)], o.pz[size_t(i)]}; }
inline Vec3 speed(const Object& o, int i) { return {o.vx[size_t(i)], o.vy[size_t(i)], o.vz[size_t(i)]}; }
inline void setAt(Object& o, int i, Vec3 p) { o.x[size_t(i)] = p.x; o.y[size_t(i)] = p.y; o.z[size_t(i)] = p.z; }
inline void setSpeed(Object& o, int i, Vec3 v) { o.vx[size_t(i)] = v.x; o.vy[size_t(i)] = v.y; o.vz[size_t(i)] = v.z; }

// The place on the triangle that is closest to p, as weights of its corners. True: straight above it.
inline bool closest(Vec3 p, Vec3 a, Vec3 b, Vec3 c, Vec3 nn, float inv, float (&w)[3]) {
    w[0] = dot(cross(c - b, p - b), nn) * inv;
    w[1] = dot(cross(a - c, p - c), nn) * inv;
    w[2] = 1 - w[0] - w[1];
    if (w[0] >= 0 && w[1] >= 0 && w[2] >= 0) return true;
    const Vec3 v[3] = {a, b, c};
    float best = 1e30f;
    float out[3] = {1, 0, 0};
    for (int k = 0; k < 3; ++k) {
        const int m = (k + 1) % 3;
        const Vec3 e = v[m] - v[k];
        const float t = clampf(dot(p - v[k], e) / maxf(lengthSq(e), 1e-20f), 0, 1), d = lengthSq(p - v[k] - e * t);
        if (d >= best) continue;
        best = d;
        out[k] = 1 - t; out[m] = t; out[3 - k - m] = 0;
    }
    for (int k = 0; k < 3; ++k) w[k] = out[k];
    return false;
}

// The triangle on the other side of the edge that does not touch corner k. False: there is none.
inline bool beyond(const Object& o, const int32_t (&j)[3], int k, int32_t (&to)[3]) {
    const int32_t a = j[(k + 1) % 3], b = j[(k + 2) % 3], c = j[k];
    for (int32_t q = o.triStart[size_t(a)]; q < o.triStart[size_t(a) + 1]; ++q) {
        const size_t t = size_t(o.triList[size_t(q)]);
        if (o.triDead[t]) continue;
        const int32_t v[3] = {int32_t(o.tris[t * 3]), int32_t(o.tris[t * 3 + 1]), int32_t(o.tris[t * 3 + 2])};
        if ((v[0] != b && v[1] != b && v[2] != b) || v[0] == c || v[1] == c || v[2] == c) continue;
        for (int e = 0; e < 3; ++e) to[e] = v[e];
        return true;
    }
    return false;
}

// A point at p, relative to the origin of o, that belongs on one side of triangle j: where it touches it now, or the
// next one if it left it over an edge, and the way out. False: it does not come within `reach`.
// The place must not stay the old one: a triangle may weigh next to nothing and tip away under the push, the distance
// to its plane there would shrink, and push it ever harder. Where the next triangle is tilted the point may be deep in
// it at once: that is an overlap to be lifted out slowly, `slack`, of which `raise` is allowed by now.
inline bool lean(const Object& o, Vec3 p, int32_t (&j)[3], float side, float reach, float raise, float& slack, float (&w)[3], Vec3& n) {
    int32_t next[3];
    float height = 0;
    for (int turn = 0; turn < 2; ++turn) {
        const int32_t (&t)[3] = turn ? next : j;
        const Vec3 a = at(o, t[0]), b = at(o, t[1]), c = at(o, t[2]), m = cross(b - a, c - a);
        const float l2 = lengthSq(m);
        if (!(l2 > 1e-24f)) break;
        const float inv = 1.0f / std::sqrt(l2);
        const Vec3 nn = m * inv;
        if (turn && !(dot(nn, n) * side > 0)) break;  // a sharp fold: the edge holds it
        n = nn * side;
        const float u = dot(cross(c - b, p - b), nn) * inv, v = dot(cross(a - c, p - c), nn) * inv, r = 1 - u - v;
        if (u >= 0 && v >= 0 && r >= 0) {
            w[0] = u; w[1] = v; w[2] = r;
            if (turn) {
                for (int e = 0; e < 3; ++e) j[e] = next[e];
                if (const float jump = height - dot(n, p - a); jump > 0) slack = maxf(slack, raise) + jump;
            }
            return true;
        }
        height = dot(n, p - a);
        if (turn == 0 && !beyond(o, j, u < v ? (u < r ? 0 : 2) : (v < r ? 1 : 2), next)) break;
    }
    const Vec3 a = at(o, j[0]), b = at(o, j[1]), c = at(o, j[2]), m = cross(b - a, c - a);
    const float l2 = lengthSq(m);
    if (!(l2 > 1e-24f)) return false;
    const float inv = 1.0f / std::sqrt(l2);
    n = m * (side * inv);
    closest(p, a, b, c, m * inv, inv, w);
    const Vec3 away = p - a * w[0] - b * w[1] - c * w[2];
    const float d = length(away);
    if (d >= reach) return false;
    if (dot(away, n) > 0.1f * d) n = away * (1.0f / d);  // beside it; else it was pressed through there
    return true;
}

// From the axis of a ball or a capsule to x, both relative to the origin of the object.
inline Vec3 fromAxis(const NearShape& g, const Proxy& b, Vec3 X, Vec3 x) {
    const Vec3 d = x - X - mul(b.R, g.local), a = mul(b.R, g.axis);
    const float l2 = lengthSq(a);
    return l2 > 0 ? d - a * clampf(dot(d, a) / l2, -1, 1) : d;
}
// Moves a proxy by an impulse that acts at the lever r, within a sub-step of h.
inline Vec3 times(Vec3 a, Vec3 b) { return {a.x * b.x, a.y * b.y, a.z * b.z}; }
inline Sym3 spinResponse(const Proxy& b) {
    Sym3 I = turnedDiagonal(b.R, b.invI);
    if (b.lockTurn & 1) I.xx = I.xy = I.xz = 0;
    if (b.lockTurn & 2) I.yy = I.xy = I.yz = 0;
    if (b.lockTurn & 4) I.zz = I.xz = I.yz = 0;
    return I;
}
inline void push(Proxy& b, Vec3 J, Vec3 L, float h) {
    if (!b.moves()) return;
    b.J += J;
    b.L += L;
    if (!b.dynamic) return;
    const Vec3 dv = times(J, b.open) * b.invMass, dw = mul(b.invIw, L);
    b.v += dv;
    b.w += dw;
    b.x = moved(b.x, dv * h);
    b.q = integrate(b.q, dw * h);
    b.R = toMat3(b.q);
}
// Share of the body for one that carried `part`; the shares add up to 1. Newcomers begin with a little.
inline float shareOf(const Proxy& b, float part) {
    const float many = float(b.loads > 1 ? b.loads : 1), some = 0.25f * b.load / many + 1e-12f;
    return minf(1.0f, (part + some) / (b.load + some * many));
}
// Inverse mass of the body for a push along the unit vector n at the lever r.
inline float feel(const Proxy& b, Vec3 r, Vec3 n) {
    if (!b.dynamic) return 0;
    const Vec3 c = cross(r, n);
    return b.invMass * dot(n, times(n, b.open)) + dot(c, mul(b.invIw, c));
}

inline int particleOf(const ChainSet& c, const ChainGroup& g, int k, int lane) {  // -1: padding
    if (g.mode == ChainGroup::Column) return g.first + k * g.stride + lane;
    if (g.mode == ChainGroup::Row) return g.first + lane * g.stride + k;
    return c.index[size_t(g.first + 4 * k + lane)];
}
// W v of a particle.
inline Vec3 weigh(const Object& o, int i, Vec3 v) {
    const Vec3 s{o.lx[size_t(i)], o.ly[size_t(i)], o.lz[size_t(i)]};
    return v * o.ws[size_t(i)] - s * dot(s, v);
}
// Sideways stiffness of the lines of other sets at particle i.
inline float crossing(const Object& o, const ChainSet& s, int i) {
    float k = 0;
    for (const ChainSet& c : o.chains) if (&c != &s && c.anyTaut) k += c.across[size_t(i)];
    return k;
}
inline F4 pick(const float* p, const int32_t* i) { return simd::set(p[i[0]], p[i[1]], p[i[2]], p[i[3]]); }

}  // namespace d3::phys::dim3::soft

namespace d3::phys::dim3 {

struct SoftWorld::Data {
    Jobs* jobs = nullptr;
    std::vector<soft::Object> objects;
    std::vector<int32_t> freeObjects;
    std::vector<SoftTear> tears;
    std::vector<soft::BodyMemory> memory;  // sorted by body
    SoftStats stats;
    uint64_t steps = 0;
    int stopped = 0;              // see SoftStats
    float owed = 0;               // s, of steps too short to be done alone
    std::vector<int32_t> orphans;  // World ids of bodies that slept on something destroyed since
    Vec3 wind;                             // a change wakes things
    DVec3 drift; double blown = 0;         // m, see Step
    GravityWatch pull;

    // scratch
    std::vector<soft::Proxy> proxies;
    std::vector<int32_t> proxyOf, drivenOf, hits, active, parent, groupStart, groupOf, groupProxies, proxyStart;
    std::vector<soft::LineScratch> nodes;  // per worker
    std::vector<soft::BodyMemory> memoryNext;
    struct Stretch { double from, to; int32_t object; };
    std::vector<Stretch> stretches;        // of the objects along x
    std::vector<soft::Pair> bonds;         // awake objects that press each other
    std::vector<int32_t> activeOf;         // by object: its place in `active`, or -1

    bool valid(int id) const { const int s = slotOf(id); return id >= 0 && size_t(s) < objects.size() && objects[size_t(s)].alive && makeId(s, objects[size_t(s)].gen) == id; }
    soft::Object* get(int id) { return valid(id) ? &objects[size_t(slotOf(id))] : nullptr; }
    const soft::Object* get(int id) const { return valid(id) ? &objects[size_t(slotOf(id))] : nullptr; }
    int idOf(const soft::Object& o) const { return makeId(int(&o - objects.data()), o.gen); }
    int place(soft::Object&& o, const DVec3& position, Quat rotation);
    void advance(World& world, const SoftParams& p, float dt);
    void prepare(World& world, const SoftParams& p, float dt);
    void findCompany(float dt);
    void broadphase(World& world, const SoftParams& p, float dt);
    int proxyFor(World& world, int slot, float dt, bool pushes);
    void solveGroup(const soft::Step& s, int group, const soft::Runner& run);
    void afterwards(World& world, const SoftParams& p, float dt);
};

}  // namespace d3::phys::dim3
