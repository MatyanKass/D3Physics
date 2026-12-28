// D3 Physics 3D: things that bend. Cloth, ropes, strands of hair or grass, balloons, soft bodies.
//
// A SoftWorld lives next to a World and is stepped together with it: soft.step(world, dt) moves
// both. Everything pushes everything back: a box lies on a stretched cloth, a rope pulls a car.
//
//     SoftWorld soft;
//     ClothDef cd;
//     int flag = soft.addCloth(cd, {0, 3, 0}, {}, 33, 21, 1.6f, 1.0f);
//     for (int r = 0; r < 21; ++r) soft.pin(flag, r * 33);
//     soft.step(world, 1 / 60.0f);
//     SoftView v = soft.view(flag);          // positions, normals, indices: the solver's own arrays
//
// How it works. Particles joined by constraints with a compliance in physical units, solved once in
// each of several small sub-steps (XPBD: Macklin, Mueller, Chentanez 2016, and "Small Steps in
// Physics Simulation" 2019, https://matthias-research.github.io/pages/publications/). What is new
// here is the order: the threads of a cloth, a rope or a hair are solved as whole lines, exactly and
// at once, four lines per SIMD register. A rope of 1000 pieces that lifts a car is as stiff as one of
// ten, and a cloth needs few sub-steps. A body that lies on threads, hangs from them or ties them
// together is solved as one system with every line it touches, and all the bodies of these lines
// together. Soft bodies are tetrahedra of a fixed corotational material.
//
// Honest limits
//   * Particles have a thickness; edges against edges are not tested, so a sharp rim smaller than a
//     cell of the cloth can poke through. Corners, small balls and capsules against cloth are tested.
//   * Soft objects against each other: points against triangles both ways, ropes also against edges and
//     other ropes. Two sheets do not test edges against edges: where both have cells much wider than
//     they are thick, a corner may poke through. A cloth may collide with itself; a rope and a solid
//     do not. Strands touch no other soft thing, and objects tied to the same body ignore each other.
//     Two of them keep the greater thickness of the two, two ropes the sum of their radii.
//     Crumpled sheets do come to stick through each other. Such a heap trembles (single points at 1 to 3 m/s) and is
//     calmed down as a whole, with what lies on it, once its mean motion stays below 6 cm in half a second: it
//     rests after some 5 to 10 s, still stuck. Something that slides slowly over such a heap is slowed down as well.
//   * A rope does not touch a dynamic or kinematic body it is pinned to and passes through it: wound around its own
//     crate it does not hold. Static bodies, and bodies it is not pinned to, are touched as usual.
//   * Soft against soft holds at 10 m/s, for a rope 45 times as heavy as the sheet per point and 1 cm
//     thick; faster than that, or thinner, it may go through. Where they press hard or come fast the
//     sub-steps get finer for all that touch, up to 2 * loadSubsteps times: such a pile is dear.
//   * The rigid bodies feel the soft ones as a force spread over the next step.
//   * A tear opens a gap one cell wide.
//   * Energy is slowly lost (implicit integration).
//   * A particle touches at most three surfaces at a time.
//   * A cloth carries bodies some hundred times its own mass; it may dip a few mm for a step when
//     something hits it at 40 m/s.
//   * A thing that hardly moves any more is calmed down and falls asleep within some seconds, a few
//     mm from where it would have come to rest after minutes (switch off: allowSleep = false).
//   * Rope over a post, against the capstan formula: holds up to 0.9 of the greatest load, creeps by cm/s from
//     there to 1.1 of it, and slides right beyond: the speed after 1 s is within 15 %. Later in the slide the
//     acceleration is 5 to 15 % low, up to a third just above 1.1.
//   * What hangs on or bounces on threads loses energy slowly: a ball on a cloth held at its corners jumps
//     for some 20 s. Damping of the body (BodyDef::linearDamping) or of the cloth ends it sooner.
//   * A body lighter than twice a particle that touches it or is pinned to it is moved as if it had
//     that weight, and the soft thing feels that weight: a lantern of 50 g on a rope of 250 g per
//     piece hangs and swings, but pulls too hard. Thinner or more pieces, if it matters.
//   * Soft bodies: stiffness is limited by the sub-steps. Beyond loadSubsteps the material is softer
//     than asked.
//   * Wires: bending is right to about 2 % with 50 pieces; very stiff ones need fewer pieces.
//   * Balloons: a light skin at high pressure grows by up to a fifth more than its stiffness allows,
//     and the gas that is left inside reads too low; what lies on it is carried to about a tenth.
//
// Same input, same bits, any number of threads. A SoftWorld is a value: a copy is a snapshot (copy
// the World at the same moment).
#pragma once

#include <cstdint>
#include <memory>
#include <string>
#include <vector>

#include "d3/physics/d3/world.h"

namespace d3::phys::dim3 {

enum class SoftKind : uint8_t { Cloth, Rope, Strands, Body };

struct SoftParams {
    int substeps = 4;              // per step at quality 1
    int loadSubsteps = 4;          // up to so many times more for cloth that carries bodies much heavier than itself, lines between two moving bodies (twice), soft things that press each other (twice), stiff solids; 1: never
    float quality = 1.0f;          // 0..1 for everything; each object has its own on top (they multiply)
    Vec3 wind;                     // m/s
    float airDensity = 1.2f;       // kg/m^3; 0: no air at all
    float gusts = 0;               // turbulence of the wind, rms / mean (open country 0.15, a town 0.3). Only cloth with `flutter` feels it
    float pushout = 1.0f;          // m/s: how fast an overlap that is already there is undone
    float maxSpeed = 200.0f;       // m/s
    bool enableSleep = true;
    float sleepDistance = 0.002f;  // m: a thing that moves less than this in timeToSleep falls asleep
    float timeToSleep = 0.5f;      // s
    int maxTearsPerStep = 16;      // per object; the rest waits for the next step
};

// What all soft things have.
struct SoftDef {
    float thickness = 0.01f;       // m: the distance kept from surfaces; radius of a rope
    float friction = 0.5f;         // multiplied with that of the other surface: sqrt(a * b), like World
    float damping = 0.1f;          // 1/s
    float stretchDamping = 0.003f; // s: viscosity of the threads / their stiffness; loses about 6 * this * frequency per swing
    float gravityScale = 1.0f;
    float drag = 1.2f;             // of the air, across the surface (a flat plate has 1.1 .. 1.3)
    float lift = 0.6f;             // share of the drag that acts along the normal instead of the wind
    float quality = 1.0f;          // share of the sub-steps; below 0.5 no self collision, half the rate, below 0.25 a quarter ...; 0 freezes
    bool collide = true;
    bool pushes = true;            // false: bodies feel nothing of it, neither weight nor pull, and are to it as if driven. Several times cheaper for a
                                   // cover or clothes on something much heavier; nothing can hang on it
    bool allowSleep = true;
    Filter filter;
    uint64_t userData = 0;
};

struct ClothDef : SoftDef {
    float density = 0.2f;          // kg/m^2 (silk 0.05, cotton 0.2, denim 0.4, leather 1)
    float stretch = 20000.0f;      // N/m: force per metre of width that would double the length
    float compression = 0.01f;     // share of `stretch` that resists shortening: cloth folds instead
    float shear = 500.0f;          // N/m
    float bend = 1e-5f;            // N*m: flexural rigidity (silk 1e-6, cotton 1e-5, leather 1e-3)
    float tearForce = 1e30f;       // N per metre of width
    bool selfCollision = false;    // folds keep `selfDistance` apart
    float selfDistance = 0;        // m; 0 = the size of a cell. Larger is cut down to the size of a cell
    bool tethers = false;          // long range attachments: no point gets farther from its nearest pin than the unstretched cloth allows
    float flutter = 0;             // 0..1, sheets only: the inertia of the air that follows its bends, 1 = thin wing theory. Makes a flag wave
    float pressure = 0;            // Pa above the air outside, for closed surfaces (balloons, tyres)
};

// Typical numbers of what a sheet is made of (weights and strengths as the trade gives them for such goods, stiffness across
// the threads and bending of the usual size; not measured on one piece). thickness, tearForce and size stay yours.
enum class Fabric : uint8_t { Nylon, Canvas, Tarpaulin, Rubber };
ClothDef clothOf(Fabric what);

struct RopeDef : SoftDef {         // thickness = radius
    float density = 1000.0f;       // kg/m^3
    float stretch = 1e6f;          // N: Young's modulus times the cross-section; the force that would double the length
    float bend = 0;                // N*m^2: E*I. 0 = a limp rope
    float twist = 0;               // N*m^2: G*J. Both ends on bodies: turning one drives the other
    float breakForce = 1e30f;      // N
    RopeDef() { thickness = 0.02f; }
};

struct StrandsDef : SoftDef {
    int points = 8;                // per strand, 2..64
    float density = 1300.0f;       // kg/m^3
    float radius = 0.0005f;        // m, for the mass and the drag. Hair 4e-5, grass 1e-3
    float bend = 1e-9f;            // N*m^2, towards the shape it was made in
    float rootHertz = 6.0f;        // how firmly the strand is held in its shape, at the root ...
    float tipHertz = 0.5f;         // ... and at the tip: the frequency at which it swings back
    StrandsDef() { thickness = 0.005f; drag = 1.0f; lift = 0; }
};

struct SoftBodyDef : SoftDef {
    float density = 1000.0f;       // kg/m^3
    float young = 5e4f;            // Pa (jelly 1e4, rubber 1e6; stiffer needs more sub-steps)
    float poisson = 0.4f;          // 0 .. 0.49
    float innerDamping = 2.0f;     // 1/s: how fast shaking inside dies out; does not touch fall, spin and momentum
    float yield = 1e30f;           // strain at which it starts to stay bent: clay 0.02, sheet metal 0.05
    float creep = 20.0f;           // 1/s: how fast it gives way beyond that
    float maxPlastic = 0.5f;       // most strain it can remember
    SoftBodyDef() { drag = 0; lift = 0; }
};

// The arrays the solver works on: valid until the next step or change of the SoftWorld.
struct SoftView {
    const float *x = nullptr, *y = nullptr, *z = nullptr;     // m, relative to `origin`: three streams, 4 bytes apart
    const float *nx = nullptr, *ny = nullptr, *nz = nullptr;  // unit normals (surfaces only)
    int vertices = 0;
    const uint32_t* indices = nullptr;  // surfaces: 3 per triangle; ropes and strands: 2 per piece
    int indexCount = 0;
    DVec3 origin;
    uint32_t version = 0;               // changes with the indices (tears)
    Vec3 at(int i) const { return {x[i], y[i], z[i]}; }
};

struct SoftTear { int object; int a, b; float force; };            // vertices; N. b = -1: a pin was torn off a
struct SoftStats {
    int objects = 0, awake = 0, stepped = 0, particles = 0;        // particles: of the stepped ones
    int groups = 0, contacts = 0, selfPairs = 0, substeps = 0;
    int stopped = 0;           // since the SoftWorld was made: how often an object had a place or speed that is no number or
                               // beyond all measure (1000 km). It was stopped where it was before.
    float msFind = 0, msSolve = 0, msFinish = 0, msTotal = 0;      // msSolve includes finding the contacts
};

// Binds a finer mesh to a soft body: every vertex follows one tetrahedron.
struct SoftSkin {
    std::vector<int32_t> tet;      // 4 vertices of the soft body per vertex
    std::vector<float> weight;     // 4 per vertex
    int count() const { return int(tet.size() / 4); }
};

// Follower strands between simulated ones.
struct StrandFollowers {
    std::vector<int32_t> guide;    // 3 per follower
    std::vector<float> weight;     // 3 per follower
    std::vector<Vec3> offset;      // 3 per follower: from the root of each guide, frame of the body
    int count() const { return int(guide.size() / 3); }
};

class SoftWorld {
public:
    SoftParams params;

    SoftWorld();
    ~SoftWorld();
    SoftWorld(const SoftWorld&);
    SoftWorld& operator=(const SoftWorld&);
    SoftWorld(SoftWorld&&) noexcept;
    SoftWorld& operator=(SoftWorld&&) noexcept;

    void setJobs(Jobs* jobs);                 // may be the same as the World's
    void step(World& world, float dt);        // advance() and then world.step(dt)
    void advance(World& world, float dt);     // only the soft things; leaves its forces in the world

    // ---- making things. Rotation and position place the object; numbers stay valid until destroy.
    // A sheet of nx * ny vertices in its XY plane around `position`; vertex (i, j) is j * nx + i,
    // row 0 is the top (+Y). All of these return -1 for sizes no solver can hold: edges below 0.1 mm (cloth) or
    // 0.5 mm (rope), more than 100 km, a mass over 1e12 kg.
    int addCloth(const ClothDef& def, const DVec3& position, Quat rotation, int nx, int ny, float width, float height);
    int addClothMesh(const ClothDef& def, const DVec3& position, Quat rotation, const Vec3* verts, int vertCount, const uint32_t* tris, int triCount);
    int addRope(const RopeDef& def, const DVec3* points, int count);
    // length < 0: the distance. A longer one hangs down (starts as a parabola along gravity -Y).
    int addRope(const RopeDef& def, const DVec3& a, const DVec3& b, int segments, float length = -1.0f);
    // Straight strands: from roots[i] along `along[i]` (its length is the length of the strand), in the
    // frame of position and rotation. body >= 0: the roots move with it. Strands are numbered like the roots.
    int addStrands(const StrandsDef& def, const DVec3& position, Quat rotation, const Vec3* roots, const Vec3* along, int count, int body = -1);
    int addSoftBox(const SoftBodyDef& def, const DVec3& position, Quat rotation, Vec3 half, int nx, int ny, int nz);  // cells
    int addSoftHull(const SoftBodyDef& def, const DVec3& position, Quat rotation, const Hull& hull, float cell);
    int addSoftMesh(const SoftBodyDef& def, const DVec3& position, Quat rotation, const Vec3* verts, int vertCount, const uint32_t* tris, int triCount, float cell);  // closed
    void destroy(int object);
    bool alive(int object) const;
    std::vector<int> objects() const;
    int objectCount() const;
    SoftKind kind(int object) const;
    uint64_t userData(int object) const;

    // ---- holding on. body = -1: a point of the world. The vertex is held where it is at the next step.
    void pin(int object, int vertex, int body = -1);
    void movePin(int object, int vertex, const DVec3& target);  // world pins: walks there during the next step
    void unpin(int object, int vertex);
    bool pinned(int object, int vertex) const;
    void setPinStrength(int object, int vertex, float force);   // N: torn off above
    Vec3 pinForce(int object, int vertex) const;                // N on whatever holds it, mean over the last step
    int ropeEnd(int object) const { return view(object).vertices - 1; }

    // ---- state
    SoftView view(int object) const;
    void copyPositions(int object, float* xyz, int strideFloats = 3) const;  // interleaved, for those who need it
    DVec3 vertex(int object, int i) const;
    Vec3 velocity(int object, int i) const;
    void setVelocity(int object, Vec3 v);
    void applyImpulse(int object, int vertex, Vec3 impulse);    // N*s
    void explode(const DVec3& center, float radius, float impulse);  // N*s per m^2, like World::explode
    void teleport(int object, Vec3 offset);  // no farther than 1e12 m from 0
    void setQuality(int object, float quality);
    void setPressure(int object, float pascal);
    void setTearForce(int object, float force);                 // as in the def; ropes: breakForce
    void setLoad(int object, float kgPerM2);                    // cloth: water (or sand, snow) in it, on top of its own density. A flag drinks 0.1, canvas 0.5
    bool isAwake(int object) const;
    void wake(int object);
    float mass(int object) const;
    DVec3 centerOfMass(int object) const;           // of mass
    Vec3 momentum(int object) const;
    float volume(int object) const;             // closed surfaces and soft bodies
    float tension(int object, int segment) const;  // ropes: N, mean over the last step
    float ropeLength(int object) const;           // ropes: along the curve
    const std::vector<SoftTear>& tears() const; // of the last step

    // ---- for graphics
    SoftSkin bindSkin(int object, const Vec3* verts, int count) const;      // soft bodies; verts in the frame the object was made in
    void skinPositions(int object, const SoftSkin& skin, float* xyz, int strideFloats = 3) const;  // relative to view().origin
    int strandVertex(int object, int strand, int point) const;  // point 0 is the root
    StrandFollowers makeFollowers(int object, const Vec3* roots, int count) const;  // roots in the frame of addStrands
    void followerPositions(int object, const StrandFollowers& f, float* xyz, int strideFloats = 3) const;  // `points` per follower

    const SoftStats& stats() const;
    size_t memoryBytes() const;
    uint64_t stateHash() const;
    void registerProperties(PropertyRegistry& reg, const std::string& prefix);

    struct Data;

private:
    std::unique_ptr<Data> d_;
};

// Dents in a render mesh from hits: a cheap car body. No simulation: each hit pushes the vertices
// around it inwards by as much volume as the energy of the hit can press out of the material.
struct DentParams {
    float yieldPressure = 3e6f;    // Pa: energy / volume of the dent. A car door ~ 1e6, its frame ~ 1e7
    float radius = 0.35f;          // m of a typical dent; a small one is narrower
    float maxDepth = 0.25f;        // m a vertex may end up away from its place
    float minEnergy = 20.0f;       // J: weaker hits leave no mark
    float crumple = 0.25f;         // 0..1 unevenness, so that it does not look like the print of a ball
};
class DentMesh {
public:
    DentParams params;
    DentMesh() = default;
    DentMesh(const Vec3* verts, int vertCount, const uint32_t* tris, int triCount);
    // All in the frame of the mesh. direction: the way the other thing moved, inwards. Returns the depth, m.
    float hit(Vec3 point, Vec3 direction, float energy);
    // Reads the hit events of the last world step that involve `body`; the mesh must be in the body frame. Returns their number.
    int apply(const World& world, int body);
    void repair(float share = 1.0f);           // 1: like new
    float damage() const;                      // mean displacement / maxDepth, 0..1
    const std::vector<Vec3>& positions() const { return pos_; }
    const std::vector<Vec3>& normals() const { return normal_; }
    uint32_t version() const { return version_; }  // changes when the vertices do
    uint64_t stateHash() const;

private:
    void updateNormals();
    std::vector<Vec3> rest_, pos_, normal_;
    std::vector<uint32_t> tris_;
    uint32_t version_ = 0;
};

}  // namespace d3::phys::dim3
