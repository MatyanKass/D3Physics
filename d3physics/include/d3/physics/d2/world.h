// D3 Physics 2D: rigid bodies.
//
// How it works, in short: two dynamic trees (what moves, what is still) find the pairs, the narrow
// phase finds up to two touching points per pair and keeps them while nothing moves, and a solver
// takes several small sub-steps with soft contacts, four contacts at a time in SIMD registers. The
// contacts are split into colours so that no two of one colour share a body; that is why the result
// does not depend on the number of threads. Same input, same bits: on x64, arm64 and WebAssembly.
//
// The solver idea ("soft step") is by Erin Catto, https://box2d.org/posts/2024/02/solver2d/ ;
// written from the description, no code copied. Units are SI: metres, kilograms, seconds, radians.
// In 2D a density is kg/m^2 (mass of a 1 m deep slab divided by 1 m).
//
// Bodies that have been still for a while fall asleep in groups (islands) and cost nothing until
// something touches them; then the whole island wakes. Fast bodies get contacts created ahead
// along their path, so a bullet does not pass through a thin wall.
//
// A World is a value: copying it takes a snapshot, and the copy continues exactly like the original.
//
// Honest limits: polygons have at most 8 vertices and no rounding; a very fast body may be stopped
// by the corner of something it would have passed by a hair (contacts ahead of touching know only
// the direction at the start of the step).
#pragma once

#include <cstdint>
#include <memory>
#include <string>
#include <vector>

#include "d3/core/registry.h"
#include "d3/physics/d2/math2.h"

namespace d3 { class Jobs; }

namespace d3::phys::d2 {

constexpr int kMaxPolygonVertices = 8;

enum class BodyType { Static, Kinematic, Dynamic };
enum class ShapeType { Polygon, Circle };

struct BodyDef {
    BodyType type = BodyType::Dynamic;
    Vec2 position;
    float angle = 0;
    Vec2 linearVelocity;
    float angularVelocity = 0;
    float linearDamping = 0;   // 1/s
    float angularDamping = 0;  // 1/s
    float gravityScale = 1;
    bool fixedRotation = false;
    bool allowSleep = true;
    bool bullet = false;       // always look ahead along the path (fast bodies do it automatically)
};

struct ShapeDef {
    float density = 1000.0f;   // kg/m^2
    float friction = 0.6f;     // Coulomb coefficient; a pair uses sqrt(a * b)
    float restitution = 0.0f;  // a pair uses max(a, b)
    int material = -1;         // index into the user's material table (sound, light), -1 = none
    uint32_t category = 1, mask = 0xFFFFFFFFu;  // collide when (a.category & b.mask) && (b.category & a.mask)
    bool sensor = false;       // reports overlaps, produces no forces
    int32_t group = 0;         // two shapes of the same non-zero group: positive - always collide, negative - never
    float surfaceSpeed = 0;    // m/s, a conveyor belt: the surface runs clockwise around the shape (over the top: to the right)
    float rollingResistance = 0;  // share of the size: 0.02 stops a ball on grass
};

struct WorldParams {
    Vec2 gravity{0, -9.81f};
    int substeps = 4;
    float contactHertz = 30.0f;        // stiffness of the contact spring; limited to substep rate / 4
    float contactDampingRatio = 10.0f;
    float jointHertz = 60.0f;
    float jointDampingRatio = 2.0f;
    float contactPushout = 3.0f;       // m/s: fastest speed at which overlap is pushed apart
    float linearSlop = 0.005f;         // m: overlap left in place to keep contacts alive
    float speculativeDistance = 0.02f; // m: contacts are created this far ahead of touching
    float restitutionThreshold = 1.0f; // m/s: slower impacts do not bounce
    bool enableSleep = true;
    float sleepLinear = 0.05f;         // m/s: slower than this counts as still
    float sleepAngular = 0.05f;        // rad/s
    float timeToSleep = 0.5f;          // s of stillness before an island falls asleep
    bool continuous = true;            // look ahead for fast bodies (no tunnelling)
    float fastFraction = 0.5f;         // a body is "fast" when it moves more than this share of its size per step, or more than speculativeDistance
    float hitSpeed = 1.0f;             // m/s: touching faster than this makes a hit event
};

struct RayHit {
    bool hit = false;
    int shape = -1, body = -1;
    Vec2 point, normal;
    float fraction = 1.0f;  // along origin -> origin + translation
};

// One touching pair during the last step, for sound, gameplay and "explain" tools.
struct ContactEvent {
    int shapeA = -1, shapeB = -1, bodyA = -1, bodyB = -1;
    Vec2 point, normal;       // normal points from A to B
    float approachSpeed = 0;  // m/s along the normal before the step (>= 0)
    float tangentSpeed = 0;   // m/s of sliding at the contact after the step
    float normalImpulse = 0;  // N*s applied along the normal during the whole step
    bool began = false;       // first step of touching
    bool sensor = false;      // one of the shapes is a sensor: an overlap, no forces
};
// A pair of shapes that touch right now (sleeping pairs included).
struct TouchingPair {
    int shapeA = -1, shapeB = -1;
    bool sensor = false;
};

// Touched for the first time and hard enough (WorldParams::hitSpeed): for sound, sparks, damage.
struct HitEvent {
    int shapeA = -1, shapeB = -1, bodyA = -1, bodyB = -1;
    Vec2 point, normal;       // from A to B
    float speed = 0;          // m/s along the normal before the hit
    float impulse = 0;        // N*s during this step
};
struct JointBreakEvent { int joint = -1; float force = 0, torque = 0; };

// ---------------------------------------------------------------- joints

// In a JointDef, A is mounted on B (or on the world): angle, way, motor speed, limits and spring
// target are those of A seen from B, counted from the pose at creation. A door is A, its frame is B;
// a wheel is A, the car is B. The same convention as in 3D.
// (createRevoluteJoint(a, b) is older and the other way round: it speaks about b seen from a.)
enum class JointType : uint8_t {
    Revolute,  // a shared point: doors, wheels, arms; limit, motor, spring on the angle
    Weld,      // nothing moves; a spring makes the angle bend
    Distance,  // a rod, a rope or a spring between two points
    Slider,    // only along the axis: lifts, pistons; limit, motor, spring on the way
    Wheel,     // turns freely and moves on a spring along the axis: a car wheel; the motor spins it
    Motor,     // pulls A to a place in the world or on B with limited force: a hand, a magnet
};

struct JointDef {
    JointType type = JointType::Revolute;
    int bodyA = -1, bodyB = -1;       // bodyB = -1: the world
    Vec2 anchorA, anchorB;            // world space; types other than Distance use anchorA for both
    Vec2 axis{0, 1};                  // world space: Slider and Wheel; turns with B
    bool collideConnected = false;
    // The free motion: angle of a Revolute (rad), way of a Slider or Wheel (m), length of a Distance (m).
    bool limit = false;
    float lower = 0, upper = 0;
    bool motor = false;
    float motorSpeed = 0;             // rad/s or m/s; Wheel: of the spin
    float motorForce = 0;             // the most it may use, N*m or N
    float springHertz = 0;            // 0: no spring (Distance: rigid; Motor: as stiff as joints are)
    float springDamping = 1;          // 1 = critical
    float springTarget = 0;           // rad or m; Distance: uses `length`
    float length = -1;                // Distance; < 0: the distance now
    bool rope = false;                // Distance: only pulls
    float maxForce = 1000, maxTorque = 1000;  // Motor
    float breakForce = 1e30f, breakTorque = 1e30f;  // tears when the load gets larger than this
};

struct StepStats {
    int bodies = 0, awake = 0, islands = 0;
    int pairs = 0, touching = 0, manifolds = 0;
    int fullCollisions = 0;   // the others were still where they were
    int colors = 0, blocks = 0, overflow = 0;
    int joints = 0;
    float msPairs = 0, msCollide = 0, msSolve = 0, msFinish = 0, msTotal = 0;
};

class World {
public:
    WorldParams params;

    World();
    ~World();
    World(const World&);             // a snapshot
    World& operator=(const World&);
    World(World&&) noexcept;
    World& operator=(World&&) noexcept;

    // Threads to use, owned by the caller and shared between worlds if you like; null = one thread.
    // The result is the same with any number.
    void setJobs(Jobs* jobs);

    // ---- building
    int createBody(const BodyDef& def);
    void destroyBody(int body);  // also removes its shapes and joints
    int addCircle(int body, Vec2 localCenter, float radius, const ShapeDef& def = {});
    int addBox(int body, float halfWidth, float halfHeight, const ShapeDef& def = {}, Vec2 localCenter = {}, float localAngle = 0);
    // Convex, counter-clockwise, 3..8 vertices in body coordinates. Returns -1 if not.
    int addPolygon(int body, const Vec2* vertices, int count, const ShapeDef& def = {});
    // Pin two bodies together at a world point.
    int createRevoluteJoint(int bodyA, int bodyB, Vec2 worldAnchor);
    // Keep two world points at a distance (length < 0: the current one). rope = only a maximum.
    int createDistanceJoint(int bodyA, int bodyB, Vec2 worldAnchorA, Vec2 worldAnchorB, float length = -1.0f, bool rope = false);
    // Rigid connection: the two bodies keep their relative position and angle.
    int createWeldJoint(int bodyA, int bodyB, Vec2 worldAnchor);
    // The three functions above speak about B seen from A and let the two bodies collide; everything
    // else about joints goes through a JointDef. Returns -1 if a body does not exist.
    int createJoint(const JointDef& def);
    void destroyJoint(int joint);
    bool jointAlive(int joint) const;
    int jointCount() const;
    // Of the free motion of the joint: rad, rad/s and N*m for a revolute, m, m/s and N along an axis.
    void setJointLimits(int joint, bool enabled, float lower = 0, float upper = 0);
    void setJointMotor(int joint, bool enabled, float speed = 0, float maxTorque = 0);
    void setJointSpring(int joint, float hertz, float damping = 1, float target = 0);
    // Motor joint: where the anchor of A should be and how A should be turned, in the world now. If
    // the joint has a body B, the target moves with it from then on.
    void setMotorTarget(int joint, Vec2 position, float angle);
    float jointAngle(int joint) const;     // rad, 0 = as created
    float jointPosition(int joint) const;  // of the free motion: angle, way or length
    float jointForce(int joint) const;     // N, mean over the last step
    float jointTorque(int joint) const;    // N*m
    // Takes a shape off its body; what lay on it wakes up.
    void removeShape(int shape);

    // ---- stepping
    void step(float dt);

    // ---- bodies
    int bodyCount() const;
    bool isAlive(int body) const;
    // Body ids are reused after destroyBody; this number changes each time an id gets a new body.
    uint32_t bodyGeneration(int body) const;
    Vec2 position(int body) const;        // body origin
    Vec2 centerOfMass(int body) const;
    float angle(int body) const;
    Vec2 linearVelocity(int body) const;
    float angularVelocity(int body) const;
    float mass(int body) const;
    float inertia(int body) const;        // about the centre of mass
    void setTransform(int body, Vec2 position, float angle);
    void setLinearVelocity(int body, Vec2 v);
    void setAngularVelocity(int body, float w);
    void moveTo(int body, Vec2 position, float angle, float dt);  // kinematic: be there after a step of dt
    void applyForce(int body, Vec2 force, Vec2 worldPoint);   // lasts one step
    void applyForceToCenter(int body, Vec2 force);
    void applyTorque(int body, float torque);
    void applyImpulse(int body, Vec2 impulse, Vec2 worldPoint);
    Vec2 worldPoint(int body, Vec2 localPoint) const;
    bool isAwake(int body) const;   // always true for bodies that are not dynamic
    void wake(int body);            // with the whole island
    int awakeCount() const;

    // ---- "on-board computer": plain-language answers about one pair of bodies
    std::string explainContact(int bodyA, int bodyB) const;
    std::string whyNotColliding(int bodyA, int bodyB) const;

    // ---- shapes
    int shapeCount() const;                 // numbers in use now or before: check shapeAlive()
    bool shapeAlive(int shape) const;
    int shapeBody(int shape) const;
    int shapeMaterial(int shape) const;
    ShapeType shapeType(int shape) const;
    float shapeArea(int shape) const;
    // world-space geometry, for drawing and for other engines
    Vec2 shapeCenter(int shape) const;
    float shapeRadius(int shape) const;
    int shapeVertexCount(int shape) const;
    Vec2 shapeVertex(int shape, int i) const;
    BodyType bodyType(int body) const;
    bool shapeContains(int shape, Vec2 p) const;
    Vec2 shapeLow(int shape) const;         // bounding box
    Vec2 shapeHigh(int shape) const;
    Vec2 gravity() const { return params.gravity; }

    // ---- queries (used by gameplay, by the light tracer and by sound occlusion)
    RayHit raycast(Vec2 origin, Vec2 translation, uint32_t mask = 0xFFFFFFFFu) const;
    int overlapPoint(Vec2 p, uint32_t mask = 0xFFFFFFFFu) const;  // first shape containing p, or -1
    // Shapes whose bounding boxes touch the box, in ascending order.
    std::vector<int> overlapBox(Vec2 low, Vec2 high, uint32_t mask = 0xFFFFFFFFu) const;
    // Deepest overlap of a disc (centre p, radius r) with any shape: the direction to push
    // it out and how far. False if the disc touches nothing.
    bool pushOut(Vec2 p, float radius, Vec2& normal, float& depth, int& body, uint32_t mask = 0xFFFFFFFFu) const;
    // How easily a point of the body moves along a direction: 1/m + (r x n)^2 / I. 0 for static bodies.
    float pointInverseMass(int body, Vec2 worldPoint, Vec2 direction) const;
    Vec2 pointVelocity(int body, Vec2 worldPoint) const;
    // Where a ray that starts inside the shape leaves it; normal points outwards.
    RayHit raycastExit(int shape, Vec2 origin, Vec2 direction) const;

    // ---- read-outs
    const std::vector<ContactEvent>& contactEvents() const;  // awake pairs that touch, by shape numbers
    const std::vector<TouchingPair>& contactEnds() const;    // touched before the last step and no more (a sensor: left)
    const std::vector<HitEvent>& hits() const;
    const std::vector<JointBreakEvent>& jointBreaks() const;
    int contactCount() const;
    std::vector<TouchingPair> touchingPairs() const;
    bool shapeIsSensor(int shape) const;
    const StepStats& stats() const;
    size_t memoryBytes() const;
    float kineticEnergy() const;                 // J
    float potentialEnergy() const;               // J, relative to y = 0
    Vec2 linearMomentum() const;                 // kg*m/s
    float angularMomentum(Vec2 about = {}) const;
    float time() const;
    uint64_t stateHash() const;
    void registerProperties(PropertyRegistry& reg, const std::string& prefix);

    struct Data;
    Data& data() { return *d_; }  // for the other modules of the engine
    const Data& data() const { return *d_; }

private:
    std::unique_ptr<Data> d_;
};

}  // namespace d3::phys::d2
