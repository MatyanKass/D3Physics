// D3 Physics 3D: what a World is made of. Internal; the public side is d3/physics/d3/world.h.
//
// Frames. Users see the body frame. Inside, a body is its "core": the centre of mass (double)
// and the principal axes of inertia, so the inverse inertia is three numbers. Shapes are stored
// relative to the core.
//
// Two populations. Awake bodies live in the moving tree and are worked on every step. Static and
// sleeping ones live in the still tree and cost nothing.
#pragma once

#include <cstdint>
#include <memory>
#include <unordered_map>
#include <vector>

#include "collide.h"
#include "d3/core/jobs.h"
#include "d3/physics/d3/world.h"
#include "solver.h"
#include "tree.h"

namespace d3::phys::dim3 {

// ---------------------------------------------------------------- ids

// 20 bits of slot, 11 bits of generation: in a fresh world id == slot.
constexpr int kSlotBits = 20;
constexpr int kSlotMask = (1 << kSlotBits) - 1;
inline int slotOf(int id) { return id & kSlotMask; }

// What sleeps lies still under one gravity only. Less than 1 % since the last call that said yes is the noise of a
// tilt sensor; a slow turn adds up.
struct GravityWatch {
    Vec3 at;
    bool known = false;
    bool changed(Vec3 g) {
        const bool yes = known && lengthSq(g - at) > 1e-4f * maxf(lengthSq(g), lengthSq(at));
        if (yes || !known) at = g;
        known = true;
        return yes;
    }
};
inline int makeId(int slot, uint32_t gen) { return int((gen & 0x7FFu) << kSlotBits) | slot; }

// ---------------------------------------------------------------- what numbers make sense
//
// Checked at the door, so that the solver need not: a NaN that gets in would reach every neighbour.
constexpr double kFarthest = 1e9;   // m from the origin; bodies stop there
constexpr float kLargest = 1e6f;    // m, sizes and offsets of shapes; kg/m^3 for densities
constexpr float kSmallest = 1e-6f;  // m
constexpr float kHeaviest = 1e15f;  // kg, one shape
inline bool sound(Vec3 v) { return finite(v); }
inline bool sound(const DVec3& p) { return std::fabs(p.x) <= kFarthest && std::fabs(p.y) <= kFarthest && std::fabs(p.z) <= kFarthest; }  // false for NaN
inline bool soundSize(float v) { return v >= kSmallest && v <= kLargest; }
inline bool soundOffset(Vec3 v) { return std::fabs(v.x) <= kLargest && std::fabs(v.y) <= kLargest && std::fabs(v.z) <= kLargest; }
inline Quat sane(Quat q) {  // unit length; nonsense becomes "not turned"
    const float l2 = q.x * q.x + q.y * q.y + q.z * q.z + q.w * q.w;
    return l2 > 1e-30f && l2 < 1e30f ? normalize(q) : Quat{};
}
inline float within(float v, float lo, float hi, float otherwise) { return v != v ? otherwise : clampf(v, lo, hi); }
inline float notNegative(float v) { return within(v, 0, kLargest, 0); }  // friction and the like: 0 and up

struct Shape {
    Convex c;                       // sphere, box, capsule, hull
    Transform local;                // in the core frame of the body
    std::shared_ptr<const Hull> hull;
    std::shared_ptr<const TriMesh> mesh;
    std::shared_ptr<const HeightField> field;
    std::shared_ptr<const VoxelGrid> voxels;
    Vec3 planeNormal;               // Plane, in the shape frame
    Aabb fat;                       // world box with a margin; the tree holds the same
    int32_t body = -1;              // slot; -1: this shape slot is free
    int32_t next = -1;              // next shape of the body
    int32_t leaf = -1;              // in the tree of its population
    uint32_t gen = 0;
    float friction = 0.6f, restitution = 0, rolling = 0, density = 1000;
    float speculative = 0.02f;      // how early contacts appear: less for small shapes
    float margin = 0.05f;           // how much the fat box is larger
    Vec3 surfaceVelocity;           // frame of the body
    Vec3 userPosition;              // as given: relative to the body frame
    Quat userRotation;
    Filter filter;
    uint64_t userData = 0;
    uint8_t material = 0;
    bool sensor = false;
    bool centred = false;           // local is the identity
    bool queued = false;            // waits in `seekers` for a pair search
    bool concave() const { return c.type >= ShapeType::Mesh && c.type != ShapeType::Plane; }
};

struct Body {
    // the narrow phase and the solver read this part
    DVec3 x;                        // centre of mass
    Quat q;                         // principal axes
    Mat3 R;                         // the same as a matrix
    Vec3 v, w;
    float invMass = 0;
    Vec3 invI;                      // principal
    int32_t awake = -1;             // slot in awake_, -1: static or asleep
    BodyType type = BodyType::Static;
    bool alive = false;
    bool allowSleep = true, bullet = false;
    bool fast = false;              // moved far in this step: must be swept
    bool blocked = false;           // the sweep stopped it almost at once in the last step
    bool spins = false;             // the gyroscopic term matters in this step
    uint8_t lockLinear = 0, lockAngular = 0;
    float inner = 0, outer = 0;     // radii around the centre: fits inside, contains everything
    // the rest
    float mass = 0;
    Vec3 inertia;
    float gravityScale = 1, linearDamping = 0, angularDamping = 0;
    float sleepTime = 0;
    DVec3 restX;                    // where it was when sleepTime began
    Quat restQ;
    Vec3 force, torque;             // for the next step
    Vec3 center;                    // core frame seen from the body frame
    Quat axes;
    float strain = 0;               // N*m, force of the joints times their levers in the last step
    float uneven = 0;               // how different the principal inertias are, 0 = a ball
    Vec3 lastForce;                 // what the user applied in the last step (for the read-outs)
    int32_t shape = -1;             // first one
    int32_t contacts = -1;          // list: contact * 2 + side
    int32_t contactCount = 0;
    int32_t joints = -1;            // list: joint * 2 + side
    int32_t ring = -1;              // next body of the same sleeping island
    bool held = false;              // stopped in time because nobody is near; goes on with these velocities
    Vec3 heldV, heldW;
    float farTime = 0;              // s since it left the focus or was last touched
    // Parts of one jointed thing name the same body here (its slot). If the sweep stops one of them, all
    // stop at that moment of the step (see stopCrews), so the joints open less. For ragdolls; a long rope would crawl.
    int32_t crew = -1;
    float share = 1, least = 1;     // of the last step that was moved; the same for the whole crew
    float lost = 0;                 // steps it did not get because of the others, lately
    uint32_t gen = 0;
    uint64_t userData = 0;
    // what the Environment tells a body that does its own drag (a Vehicle reads it on its next step)
    Vec3 air;                       // m/s, the air at its centre
    float airShare = 0;             // of it that is the wake of others, 0..1
    float ownDrag = -1;             // Cd * A, m^2, of such a body; < 0: the Environment drags it
};

struct ManifoldPoint {
    Vec3 pA, pB;      // on the two surfaces, in the core frames
    float jn = 0;     // N*s of the last sub-step
    uint32_t id = 0;
};
struct Manifold {
    Vec3 n;           // from A to B, core frame of A
    Vec3 friction;    // impulse on B, core frame of A
    float twist = 0;
    float total = 0;  // normal impulse of the whole last step
    int32_t count = 0;
    int32_t material = 0;  // of the mesh facet
    ManifoldPoint p[4];
};
constexpr int kMoreManifolds = 4;
struct MoreManifolds { int32_t count = 0; Manifold m[kMoreManifolds]; };  // against meshes: several normals at once

enum ContactFlag : uint32_t {
    kTouching = 1,     // has points (some may still be a hair apart)
    kPressed = 2,      // really pushes, or overlaps: what events report
    kKnown = 4,        // collided at least once: relP/relQ are valid
    kGone = 8,         // boxes parted: remove
    kSensor = 16,
    kFull = 32,        // was collided from scratch in this step
    kPlane = 64,
    kFacets = 128,
    kBelt = 256,       // one of the surfaces moves by itself
    kListed = 512,     // is in awakeContacts
};

struct Contact {
    int32_t shapeA = -1, shapeB = -1, bodyA = -1, bodyB = -1;
    uint32_t flags = 0;
    uint32_t cache = 0;
    int32_t nextA = -1, prevA = -1, nextB = -1, prevB = -1;
    float friction = 0, restitution = 0, rolling = 0;
    float slack = 0;    // may move this far before it must be collided again
    float approach = 0; // m/s before the solver, positive when closing
    int32_t more = -1;  // into more_, -1: none
    Vec3 relP;          // the smaller body seen from the larger one at the last full collision
    Quat relQ;
    // The rest pose: orientation of A and place of B's centre seen from A's, world axes. See solver.h.
    Quat restQ;
    Vec3 restD;
    Manifold m;
};

// Impulses of one sub-step: what the next one starts from.
struct JointMemory {
    float row[6] = {};              // the locked directions
    float lower = 0, upper = 0, motor = 0, spring = 0;  // the free direction
    float cone = 0, twistLower = 0, twistUpper = 0;     // Ball
    Vec3 turn;                      // Ball and Weld: a spring towards the start pose; Motor: the rotation
};

struct Joint {
    JointDef def;                   // as given; numbers may change later
    int32_t a = -1, b = -1;         // slots; -1: the world
    bool alive = false;
    uint32_t gen = 0;
    int32_t nextA = -1, prevA = -1, nextB = -1, prevB = -1;
    Vec3 localA, localB;            // anchors, core frames (world: absolute as offset from `worldAnchor`)
    Quat frameA, frameB;            // joint frames in the core frames: x = axis
    DVec3 worldPoint;               // b = -1: where the anchor is
    float length = 0;
    float steer = 0;                // Wheel: turned about the suspension axis
    bool closing = true;            // made, moved or limited anew and not in place yet: it closes at a bounded speed
    JointMemory mem;
    float force = 0, torque = 0;    // of the last step
    Vec3 onB, turnA, turnB;         // mean force on B, mean torques about the centres of mass
};

// Inverse mass by world axis; bits 0, 1, 2 of locked: no motion along x, y, z.
inline Vec3 massAlong(float inv, uint8_t locked) { return {(locked & 1) ? 0 : inv, (locked & 2) ? 0 : inv, (locked & 4) ? 0 : inv}; }

// A joint while it is being solved. World axes; levers and axes follow the bodies.
//
// Row i of the locked block is a velocity  n . (vB - vA) + b . wB - a . wA  that must be zero.
// All rows of a joint are solved together as one block of up to 6 x 6, so a weld is as stiff as
// one body and a hinge has no soft corner.
struct JointRow { Vec3 n, a, b; };
struct JointPush { Vec3 P, T, A, B; };  // force on B, pure torque on B, torques about both centres
struct JointReach { float way = 0, turn = 0; };  // m, rad
struct JointWork {
    int32_t joint = -1, a = 0, b = 0;  // a, b: indices into the state
    int32_t rows = 0;
    const JointDef* def = nullptr;
    bool closing = false;
    float mA = 0, mB = 0;           // inverse masses
    bool locks = false;             // some of these are 0:
    Vec3 alongA, alongB;            // the same by world axis
    Sym3 IA, IB;
    Vec3 rA0, rB0, d0;              // levers and the gap between the anchors at the start of the step
    Quat qA0, qB0;                  // joint frames at the start of the step
    Vec3 rA, rB;                    // now; the lever on A reaches the anchor of B, so pushes cancel exactly
    JointRow row[6];
    float error[6];                 // of the position
    float factor[21];               // L D L^T of the effective mass, packed by rows, 1/D on the diagonal
    JointRow axis, spin;            // the free direction; Wheel: also the spin
    float axisMass = 0, spinMass = 0;  // what a push along them moves
    float springMass = 0;           // the same if the locked rows hold: what a spring swings
    float value = 0;                // angle, way or length
    JointRow cone, twist;           // Ball
    float coneMass = 0, twistMass = 0, coneAngle = 0, twistAngle = 0;
    Sym3 turnMass;                  // of the free rotation; springs of Ball and Weld: springMass of it
    float stiff = 0;                // of the spring, see below
    Vec3 turnError;
    Vec3 seenA, seenB;              // rotation of the bodies when the rows were made
    JointMemory m;
    JointPush late;                 // what the next warm start must add because the levers turned
    JointPush sum;                  // over the whole step
};

// Existing pairs. Open addressing, linear probing; never iterated, so its layout cannot leak into results.
class PairSet {
public:
    int32_t* find(uint64_t key);
    void insert(uint64_t key, int32_t value);
    void erase(uint64_t key);
    void clear() { slots_.clear(); count_ = 0; }
    size_t bytes() const { return slots_.capacity() * sizeof(Slot); }
private:
    struct Slot { uint64_t key; int32_t value; int32_t used; };
    size_t home(uint64_t key) const { key ^= key >> 31; key *= 0x9E3779B97F4A7C15ULL; key ^= key >> 29; return size_t(key) & (slots_.size() - 1); }
    std::vector<Slot> slots_;
    int count_ = 0;
};

struct World::Data {
    WorldParams* params = nullptr;  // of the World that owns this
    Jobs* jobs = nullptr;

    std::vector<Body> bodies;
    std::vector<int32_t> freeBodies;
    std::vector<Shape> shapes;
    std::vector<int32_t> freeShapes;
    std::vector<Contact> contacts;
    std::vector<int32_t> freeContacts;
    std::vector<MoreManifolds> more;
    std::vector<int32_t> freeMore;
    std::vector<Joint> joints;
    std::vector<int32_t> freeJoints;
    std::vector<int32_t> awakeBodies, awakeContacts;
    std::vector<DVec3> focus;       // where somebody looks; empty: everywhere
    float focusRadius = 0;
    std::vector<int32_t> heldBodies;  // in no order, may name bodies that woke or died
    std::vector<int32_t> liveContacts;                // of this step: touching now or until now
    std::vector<int32_t> deadBodies, deadContacts;    // freed, but maybe still listed above: reusable after tidy()
    bool untidy = false;                              // the two lists contain dead entries or are out of order
    std::vector<int32_t> planes;                      // shapes without bounds
    std::vector<int32_t> seekers;                     // shapes that need a pair search
    BoxTree moving, still;
    PairSet pairs;
    int groundBody = -1, groundShape = -1;            // the plane of WorldParams
    GravityWatch pull;
    int bodyCount = 0, jointCount = 0, touching = 0;
    uint64_t steps = 0;
    float time = 0;
    float lastH = 0;                                  // the last sub-step: impulses scale with it
    bool anyLocks = false;
    int kinematics = 0;                               // awake ones

    ContactSolver solver;
    std::vector<BodyState> state;     // [0] is "the world", awake body k is k + 1
    std::vector<BodyFixed> fixed;
    std::vector<BodyDrive> drive;

    std::vector<TouchEvent> begins, ends, laterEnds;  // later: happened between steps, reported by the next one
    std::vector<HitEvent> hits;
    std::vector<SensorEvent> sensorEvents, laterSensors;
    std::vector<JointBreakEvent> breaks;
    bool inStep = false;
    StepStats stats;

    // scratch, kept to avoid allocations
    std::vector<uint64_t> newPairs;
    std::vector<std::vector<uint64_t>> pairChunks;
    std::vector<int32_t> parent, list, list2, fastBodies;
    std::vector<uint8_t> marks;
    std::vector<std::vector<int32_t>> listChunks, fastChunks;
    Vec3 shiftKinematic, shiftAll;                    // the farthest any (kinematic) body went in this step, per axis
    std::vector<int32_t> sweptIn;                     // per chunk
    struct ContactChunk { std::vector<int32_t> gone, wake, live; int full = 0; };
    std::vector<ContactChunk> contactChunks;
    std::vector<JointWork> jointWork, jointSorted;    // by colour
    JointReach jointReach;                            // the largest errors that count in this step
    std::vector<int32_t> jointColor;                  // where each colour starts

    Jobs& runner() const;

    // ---- bodies and shapes (body.cpp)
    int newBody(const BodyDef& def);
    // `tail`: for many shapes at once. The mass and the boxes are left to the caller, who ends with
    // updateMass(body) and refreshBoxes(body, first new shape). Holds the last shape of the body, -1 at first.
    int newShape(int body, const ShapeDef& def, Shape&& s, int32_t* tail = nullptr);
    void freeShape(int shape);
    void freeBody(int body);
    void updateMass(int body);
    void resizeCapsule(int shape, float half, float radius);  // slot; the caller moves the body or refreshes its boxes
    void refreshBoxes(int body, int32_t from = -1);  // recomputes the fat boxes now (teleport, new shape); from: this shape and the later ones
    void syncGround();
    bool valid(int id) const { const int s = slotOf(id); return id >= 0 && s != groundBody && size_t(s) < bodies.size() && bodies[size_t(s)].alive && makeId(s, bodies[size_t(s)].gen) == id; }
    bool validShape(int id) const { const int s = slotOf(id); return id >= 0 && s != groundShape && size_t(s) < shapes.size() && shapes[size_t(s)].body >= 0 && makeId(s, shapes[size_t(s)].gen) == id; }
    int bodyId(int slot) const { return slot == groundBody || slot < 0 ? -1 : makeId(slot, bodies[size_t(slot)].gen); }
    int shapeId(int slot) const { return slot == groundShape || slot < 0 ? -1 : makeId(slot, shapes[size_t(slot)].gen); }
    Body* get(int id) { return valid(id) ? &bodies[size_t(slotOf(id))] : nullptr; }
    const Body* get(int id) const { return valid(id) ? &bodies[size_t(slotOf(id))] : nullptr; }

    // ---- sleeping
    void wakeBody(int slot);              // with its island
    void wakeTouching(int slot);          // the neighbours: what touches it or is joined to it
    void sleepBody(int slot);             // only this one; tidy() afterwards
    void tidy();                          // drops dead entries, restores the order
    bool nearFocus(const Body& b, float radius) const;
    void wakeHeld();
    void updateSleep(float dt);

    // ---- contacts (contacts.cpp)
    void queueShape(int shape);
    void updatePairs();
    void destroyContact(int c, bool wake);
    void collideAll();
    void updateContact(Contact& c);
    void collideFacets(Contact& c, const Shape& a, const Shape& b, const Transform& bInA, float margin, Manifold* old, int oldCount);
    bool shouldCollide(int shapeA, int shapeB) const;
    void contactEvents();

    // ---- the step (world.cpp)
    void step(float dt);
    void prepareBodies(float dt, float h);
    void addVelocities(bool first);
    void addPositions(float h);
    void finishBodies(float dt);
    void stopCrews();
    float sweepBody(int slot, const DVec3& from, Quat q, Vec3 move, bool amongMoving, Vec3* along = nullptr, Vec3* normal = nullptr) const;

    // ---- joints (joints.cpp)
    int newJoint(const JointDef& def);
    Soft jointSoft(float h) const;
    void prepareJoints(float h);
    void warmJoints(bool first);
    void moveJoints();                    // the bodies moved: new levers
    void solveJoints(float h, bool bias);
    void finishJoints(float dt);
    void unlinkJoint(int j);
    template <class F> void eachJoint(F&& f);  // colour by colour, in parallel
};

Aabb shapeBox(const Shape& s, const Body& b);  // tight world box

// Queries (query.cpp). A convex that starts at `at` and goes along `move`; `shrink` scales it about its middle.
struct Moving { const Convex* c = nullptr; DVec3 at; Quat q; Vec3 move; float shrink = 1; };
bool rayShape(const Shape& s, const Body& b, const DVec3& origin, Vec3 d, float maxFraction, RayCastOut& out);  // normal in world axes
bool castShape(const Moving& m, const Shape& s, const Body& b, float maxFraction, RayCastOut& out);
bool touches(const Convex& c, const DVec3& at, Quat q, const Shape& s, const Body& b, float reach);
Aabb boxOf(const Convex& c, const DVec3& at, Quat q);
bool nearestPoint(const Shape& s, const Body& b, const DVec3& p, float maxDistance, float& distance, Vec3& toShape);

// q turned by the rotation vector d (rad), exact for any angle.
inline Quat turned(Quat q, Vec3 d) {
    const float a2 = lengthSq(d);
    float s, c;  // sin(a/2)/a, cos(a/2)
    if (a2 < 0.09f) {
        s = 0.5f - a2 * (1.0f / 48.0f - a2 * (1.0f / 3840.0f));
        c = 1.0f - a2 * (0.125f - a2 * (1.0f / 384.0f));
    } else {
        const float a = std::sqrt(a2);
        det::sincos(0.5f * a, s, c);
        s /= a;
    }
    return normalize(Quat{d.x * s, d.y * s, d.z * s, c} * q);
}
// R * diag(d) * transpose(R)
inline Sym3 turnedDiagonal(const Mat3& R, Vec3 d) {
    const Vec3 a = R.cx * d.x, b = R.cy * d.y, c = R.cz * d.z;
    return {a.x * R.cx.x + b.x * R.cy.x + c.x * R.cz.x, a.y * R.cx.y + b.y * R.cy.y + c.y * R.cz.y, a.z * R.cx.z + b.z * R.cy.z + c.z * R.cz.z,
            a.x * R.cx.y + b.x * R.cy.y + c.x * R.cz.y, a.x * R.cx.z + b.x * R.cy.z + c.x * R.cz.z, a.y * R.cx.z + b.y * R.cy.z + c.y * R.cz.z};
}

inline Quat userRotation(const Body& b) { return b.q * conj(b.axes); }
inline DVec3 userPosition(const Body& b) { return moved(b.x, -rotate(userRotation(b), b.center)); }
// how the belt of a shape runs, world axes; b.R belongs to the axes of inertia, not to the frame of the body
inline Vec3 beltOf(const Body& b, const Shape& s) { return mul(b.R, invRotate(b.axes, s.surfaceVelocity)); }
inline void setCore(Body& b, const DVec3& position, Quat rotation) {  // from the body frame
    b.x = moved(position, rotate(rotation, b.center));
    b.q = normalize(rotation * b.axes);
    b.R = toMat3(b.q);
}

}  // namespace d3::phys::dim3
