// Inside of the 2D world, shared by the files of src/d2. Not for users.
#pragma once

#include <cstdint>
#include <vector>

#include "d3/core/jobs.h"
#include "d3/physics/d2/world.h"
#include "solver.h"
#include "tree2.h"

namespace d3::phys::d2 {

constexpr float kAhead = 4;        // steps: how far a growing box looks ahead along the motion
constexpr float kRestTurn = 0.02f; // rad: a contact whose bodies turned more gets a new rest pose

inline Rot mul(Rot a, Rot b) { return {a.c * b.c - a.s * b.s, a.s * b.c + a.c * b.s}; }
inline Rot mulT(Rot a, Rot b) { return {a.c * b.c + a.s * b.s, a.c * b.s - a.s * b.c}; }  // b seen from a
inline bool finite(float v) { return std::isfinite(v); }
inline bool finite(Vec2 v) { return std::isfinite(v.x) && std::isfinite(v.y); }

// Contacts and bodies lie anywhere in memory: ask for those of a later round in time.
inline void prefetch(const void* p) {
#if defined(__GNUC__) || defined(__clang__)
    __builtin_prefetch(p);
    __builtin_prefetch(static_cast<const char*>(p) + 64);
#else
    (void)p;
#endif
}

struct alignas(64) Body {
    Vec2 c;                     // centre of mass, world
    Rot q;
    Vec2 v;
    float w = 0;
    float invMass = 0, invI = 0;
    float outer = 0, inner = 0; // farthest point and smallest half-size of its shapes, seen from c
    int32_t awake = -1;         // place in awakeBodies; -1: static, asleep or a kinematic that stands
    float sleepTime = 0;
    float lookAhead = 0;        // m: a fast body gets contacts this far ahead
    BodyType type = BodyType::Dynamic;
    int32_t ring = -1;          // while asleep: the next one of the same island, in a circle
    // ---- 64 bytes
    Vec2 stampC; Rot stampQ;    // pose when it got its last stamp
    Vec2 boxC; Rot boxQ;        // pose when the fat boxes were made
    float slack = 0;            // m: how far a point may move until they must be looked at
    Vec2 origin, localCenter;
    float mass = 0, inertia = 0;
    Vec2 force;
    float torque = 0;
    float linearDamping = 0, angularDamping = 0, gravityScale = 1;
    int32_t shape = -1, lastShape = -1;  // list through Shape::next, in the order they were added
    int32_t contacts = -1;      // list of contacts: number * 2 + side
    int32_t joints = -1;
    uint32_t gen = 0;
    bool alive = false, fixedRotation = false, allowSleep = true, bullet = false;
};

struct Shape {
    int32_t body = -1, next = -1, leaf = -1;
    int32_t count = 0;                 // 0: a circle
    float radius = 0;
    Vec2 at;                           // centre seen from the centre of mass
    bool sensor = false, queued = false;
    Box2 fat;                          // in the tree
    // Edges and corners seen from the centre of mass, padded: an unused corner repeats the first
    // one, an unused edge is so far away that it never wins.
    alignas(16) float x[kMaxPolygonVertices], y[kMaxPolygonVertices], nx[kMaxPolygonVertices], ny[kMaxPolygonVertices], d[kMaxPolygonVertices];
    ShapeDef def;
    float area = 0;
    Vec2 localCenter;                  // circle centre or centroid, body coordinates
    Vec2 localVerts[kMaxPolygonVertices], localNormals[kMaxPolygonVertices];  // body coordinates
};

struct ManifoldPoint {
    Vec2 pA, pB;                       // on A and on B, seen from their centres of mass, their axes
    float j = 0;                       // normal impulse of a sub-step
    uint32_t id = 0;                   // which features made it
};

enum ContactFlag : uint32_t {
    kSensor = 1,
    kTouching = 2,     // has points (maybe a little ahead of touching)
    kPressed = 4,      // pushed in the last step; a sensor: overlaps
    kKnown = 8,        // the relative pose below is valid
    kFull = 16,        // was collided completely in this step
    kGone = 32,        // the fat boxes parted
    kListed = 64,      // is in awakeContacts
    kBegan = 128,
};

struct alignas(64) Contact {           // what the solver reads comes first: two cache lines
    int32_t bodyA = -1, bodyB = -1, shapeA = -1, shapeB = -1;  // shapeA < shapeB
    // The rest pose: orientation of A and place of B's centre seen from A's. Levers and normal are
    // those of this pose until the bodies really move: resting piles see constant numbers.
    Rot restQ; Vec2 restD;
    Vec2 n;                            // from A to B, axes of A
    ManifoldPoint p[2];
    float friction = 0, restitution = 0, rolling = 0, belt = 0;
    float jt = 0, jr = 0;              // friction and rolling impulse of a sub-step
    float total = 0;                   // N*s along the normal during the whole step
    float approach = 0;                // m/s before the solver, positive when closing
    uint32_t flags = 0;
    int32_t count = 0;
    uint32_t cache = 0;                // the edge that kept them apart last time: number * 2 + side + 1
    float slack = 0;                   // m: may move this far before it must be collided again
    Vec2 relP; Rot relQ;               // the smaller body seen from the larger one at the last full collision
    int32_t nextA = -1, prevA = -1, nextB = -1, prevB = -1;
};

// Impulses of one sub-step: what the next one starts from.
struct JointMemory { float row[3] = {}, lower = 0, upper = 0, motor = 0, spring = 0; };

struct Joint {
    JointDef def;
    int32_t a = -1, b = -1;            // the mount (-1: the world) and the part; motion is that of b seen from a
    bool alive = false;
    int32_t nextA = -1, prevA = -1, nextB = -1, prevB = -1;
    Vec2 localA, localB;               // anchors, seen from the centres of mass; world: absolute
    Vec2 axis{1, 0};                   // Slider, Wheel: in the axes of a
    Rot ref;                           // b seen from a at creation; Motor: where it should be
    JointMemory m;
    float force = 0, torque = 0;       // mean of the last step
};

struct JointRow { Vec2 n; float a = 0, b = 0; };   // the speed n . (vB - vA) + b wB - a wA
struct JointPush { Vec2 P; float a = 0, b = 0; };  // impulse on b, angular impulses on a (minus) and b
struct JointWork {
    int32_t joint = -1, a = 0, b = 0;  // a, b: indices into the state
    const JointDef* def = nullptr;
    float mA = 0, mB = 0, iA = 0, iB = 0;
    Vec2 rA0, rB0, d0, axis0;          // at the start of the step: levers, from anchor to anchor, axis
    float angle0 = 0;
    int32_t rows = 0;
    JointRow row[3], axis, spin;       // locked directions, the free one, Wheel: also the turning
    float error[3] = {}, inv[6] = {};  // inverse of the effective mass of the rows: 00 01 02 11 12 22
    float axisMass = 0, spinMass = 0, value = 0;
    JointMemory m;
    JointPush late, sum;               // see moveJoints(); over the whole step
};

// Existing pairs. Open addressing; never iterated, so its layout cannot leak into results.
class PairSet {
public:
    int32_t* find(uint64_t key);
    void insert(uint64_t key, int32_t value);
    void erase(uint64_t key);
    size_t bytes() const { return slots_.capacity() * sizeof(Slot); }
private:
    struct Slot { uint64_t key; int32_t value, used; };
    size_t home(uint64_t key) const { key ^= key >> 31; key *= 0x9E3779B97F4A7C15ULL; key ^= key >> 29; return size_t(key) & (slots_.size() - 1); }
    std::vector<Slot> slots_;
    int count_ = 0;
};
inline uint64_t pairKey(int a, int b) { return a < b ? uint64_t(uint32_t(a)) << 32 | uint32_t(b) : uint64_t(uint32_t(b)) << 32 | uint32_t(a); }

struct LocalManifold {
    Vec2 n;                            // from A to B, axes of A
    int count = 0;
    Vec2 p[2];                         // on A, seen from A's centre of mass
    float s[2];
    uint32_t id[2];
    float gap = 0;                     // when count = 0: they are at least this far apart
};
// B at (p, q) seen from A. margin: how far apart they may be and still get points.
void collide(const Shape& a, const Shape& b, Vec2 p, Rot q, float margin, float slop, uint32_t& cache, LocalManifold& out);

// Ray o + t*d (0 <= t <= limit) in the frame of the centre of mass; a ray that starts inside does not hit.
bool rayShape(const Shape& s, Vec2 o, Vec2 d, float limit, float& t, Vec2& n);

struct World::Data {
    WorldParams* params = nullptr;     // of the World that owns this
    Jobs* jobs = nullptr;

    std::vector<Body> bodies;
    std::vector<uint32_t> stamp;                // per body: changes when it moved by more than a hair
    std::vector<int32_t> seat;                  // per body: (awake + 1) * 2 + (1 if dynamic); 0: static or asleep
    std::vector<Shape> shapes;
    std::vector<Contact> contacts;
    std::vector<Joint> joints;
    std::vector<int32_t> freeBodies, freeShapes, freeContacts, freeJoints;
    // stampA, stampB: the stamps of the bodies when the contact was last looked at. If both are still
    // the same, nothing moved and the contact itself is not even read.
    struct Listed { uint64_t key; int32_t contact, bodyA, bodyB; uint32_t stampA, stampB, live; };  // live: see liveCode()
    std::vector<int32_t> awakeBodies;           // by number after tidy()
    std::vector<Listed> awakeContacts;          // those with an awake body, by shape pair
    std::vector<Listed> incoming, merged;       // listed since the last tidy()
    std::vector<int32_t> deadContacts;          // freed, but maybe still listed: reusable after tidy()
    bool untidyBodies = false, untidyContacts = false;
    std::vector<int32_t> seekers;               // shapes that need a pair search
    Tree2 moving, still;                        // shapes of awake bodies; all others
    PairSet pairs;
    int bodyCount = 0, jointCount = 0, touching = 0, sleepers = 0;
    float time = 0, lastH = 0;                  // lastH: the last sub-step, impulses scale with it

    ContactSolver solver;
    std::vector<BodyState> state;               // [0] is "the world", awake body k is k + 1
    std::vector<BodyDrive> drive;

    std::vector<ContactEvent> events;
    std::vector<HitEvent> hits;
    std::vector<TouchingPair> ends, laterEnds;  // later: happened between steps, reported by the next one
    std::vector<JointBreakEvent> breaks;
    bool inStep = false;
    StepStats stats;

    // scratch, kept to avoid allocations
    struct Live { int32_t contact, bodyA, bodyB; uint32_t code; };
    std::vector<Live> live;                     // awake contacts with points or that pushed until now
    std::vector<uint64_t> newPairs;
    std::vector<int32_t> parent, list, lastOf;
    std::vector<uint8_t> marks;
    struct Chunk { std::vector<int32_t> a, b; std::vector<Live> live; std::vector<uint64_t> pairs; std::vector<ContactEvent> events; int full = 0, gone = 0; };
    std::vector<Chunk> chunks;
    std::vector<JointWork> jointWork, jointSorted;
    std::vector<int32_t> jointColor, jointNext;

    Jobs& runner() const;
    Chunk* room(int n) { if (int(chunks.size()) < n) chunks.resize(size_t(n)); return chunks.data(); }

    bool valid(int b) const { return b >= 0 && size_t(b) < bodies.size() && bodies[size_t(b)].alive; }
    bool validShape(int s) const { return s >= 0 && size_t(s) < shapes.size() && shapes[size_t(s)].body >= 0; }
    bool validJoint(int j) const { return j >= 0 && size_t(j) < joints.size() && joints[size_t(j)].alive; }

    // Is there the fat box of a shape? No: nothing can touch anything inside `box`.
    bool anyShape(const Box2& box) const {
        bool any = false;
        auto visit = [&](int32_t) { any = true; return false; };
        moving.query(box, visit);
        if (!any) still.query(box, visit);
        return any;
    }

    // ---- bodies and shapes (body.cpp)
    int newShape(int body, Shape&& s);
    void freeShape(int shape);
    void updateMass(int body);
    Box2 boxOf(const Shape& s, const Body& b) const;      // tight, world
    float placeBox(int shape, std::vector<int32_t>* out, float dt);
    void placeBoxes(int body, std::vector<int32_t>* out, float dt);  // out: only list what changed, for later
    void wakeTouching(int body);
    void wakeOverlapping(int shape);
    // 0: nothing to do; else 1 + 2 * (number of points to solve)
    static uint32_t liveCode(const Contact& c) { return c.flags & (kTouching | kPressed) ? 1 + ((c.flags & (kTouching | kSensor)) == kTouching ? 2 * uint32_t(c.count) : 0) : 0; }
    void setAwake(int body, int index) {
        Body& b = bodies[size_t(body)];
        b.awake = index;
        seat[size_t(body)] = index < 0 ? 0 : (index + 1) * 2 + (b.type == BodyType::Dynamic);
    }
    void restamp(int body) { ++stamp[size_t(body)]; Body& b = bodies[size_t(body)]; b.stampC = b.c; b.stampQ = b.q; }
    void wakeBody(int body);                              // with its island
    void sleepBody(int body);                             // only this one; tidy() afterwards
    void tidy();
    void updateSleep();

    // ---- contacts (contacts.cpp)
    void queueShape(int shape);
    bool shouldCollide(int shapeA, int shapeB) const;
    void updatePairs();
    void listContact(int c);
    void destroyContact(int c, bool wake);
    void updateContact(Contact& c);
    void collideAll();
    void contactEvents();

    // ---- joints (joints.cpp)
    int newJoint(const JointDef& def, int mount, int part);
    void freeJoint(int j);
    void prepareJoints(float h);
    void warmJoints(bool first);
    void moveJoints();
    void solveJoints(float h, bool bias);
    void finishJoints(float dt);
    template <class F> void eachJoint(F&& f);

    // ---- the step (world.cpp)
    void growBoxes(float dt);                             // of all awake bodies, where necessary
    void prepareBodies(float h);
    void addVelocities(bool first);
    void addPositions(float h);
    float freeWay(const Body& b, Vec2 move) const;
    void finishBodies(float dt);
    void step(float dt);
};

}  // namespace d3::phys::d2
