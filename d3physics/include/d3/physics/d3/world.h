// D3 Physics 3D: the rigid body world.
//
// Balls, capsules, boxes, convex hulls, compounds of them, triangle meshes, height fields and
// block worlds; joints with limits, motors and springs; sensors, filters, events; rays, sweeps
// and overlaps; and an "on-board computer" that explains what happens (explainContact,
// whyNotColliding, forces).
//
// How it works, in short: a dynamic tree finds the pairs, the narrow phase finds up to four
// touching points per flat contact, and a solver takes several small sub-steps with soft
// contacts, four contacts at a time in SIMD registers. The contacts are split into colours so
// that no two of one colour share a body; that is why the result does not depend on the number
// of threads. Same input, same bits: on x64, arm64 and WebAssembly.
//
// Nonsense is refused, not simulated: functions that make something return -1 for NaN, for sizes
// outside 1e-6 .. 1e6 m and for places farther than 1e9 m; setters ignore such calls, questions find
// nothing, and step() puts parameters that are not numbers back to their defaults. Old and wrong
// body, shape and joint numbers are harmless everywhere.
//
// Units: SI. Y is up by default. A World is a value: copying it takes a snapshot, and the copy
// continues exactly like the original. Cooked geometry is shared, not copied.
#pragma once

#include <cstdint>
#include <memory>
#include <string>
#include <vector>

#include "d3/core/registry.h"
#include "d3/physics/d3/geometry.h"
#include "d3/physics/d3/math3.h"

namespace d3 { class Jobs; }

namespace d3::phys::dim3 {

enum class BodyType : uint8_t {
    Static,     // never moves
    Dynamic,    // moved by forces
    Kinematic,  // moved by its velocity only: lifts, doors, platforms
};
enum class ShapeType : uint8_t { Sphere, Box, Capsule, Hull, Mesh, HeightField, Voxels, Plane };

// Two shapes collide if each one's category is in the other's mask. A shared non-zero group
// decides alone: positive - always, negative - never.
struct Filter {
    uint32_t category = 1;
    uint32_t mask = 0xFFFFFFFFu;
    int32_t group = 0;
};

struct BodyDef {
    BodyType type = BodyType::Dynamic;
    DVec3 position;
    Quat rotation;
    Vec3 linearVelocity, angularVelocity;
    // Surface and mass of the shape made together with the body (addBox and its friends).
    float density = 1000.0f;   // kg/m^3; a body all of whose shapes have 0 weighs like air (1.2)
    float friction = 0.6f;
    float restitution = 0.0f;
    float gravityScale = 1.0f;
    float rollingResistance = 0.0f;  // share of the radius of what rolls, the larger one of the two counts: 0.02 stops a ball on grass
    float linearDamping = 0.0f;      // 1/s
    float angularDamping = 0.0f;     // 1/s
    bool allowSleep = true;
    bool bullet = false;             // continuous collision against moving bodies too
    // bit 0, 1, 2: no motion along world x, y, z, whatever presses on it
    uint8_t lockLinear = 0;
    uint8_t lockAngular = 0;         // bit 0, 1, 2: no rotation about world x, y, z
    uint8_t material = 0;            // your own table; travels with contacts, rays and events
    bool sensor = false;
    Filter filter;
    uint64_t userData = 0;
};

struct ShapeDef {
    Vec3 position;             // relative to the body
    Quat rotation;
    float density = 1000.0f;
    float friction = 0.6f;
    float restitution = 0.0f;
    float rollingResistance = 0.0f;
    Vec3 surfaceVelocity;      // a conveyor belt, in the frame of the body, m/s
    bool sensor = false;       // reports overlaps, pushes nobody
    uint8_t material = 0;
    Filter filter;
    uint64_t userData = 0;
};

struct WorldParams {
    Vec3 gravity{0, -9.81f, 0};        // m/s^2; a change of more than 1 % wakes everything
    int substeps = 4;
    float contactHertz = 30.0f;
    float contactDampingRatio = 10.0f;
    float contactPushout = 3.0f;       // m/s: the fastest an overlap is pushed apart
    float linearSlop = 0.005f;
    float speculativeDistance = 0.02f;
    float restitutionThreshold = 1.0f; // m/s: slower hits do not bounce
    bool groundPlane = false;          // the plane y = groundHeight, solid below
    float groundHeight = 0.0f;
    float groundFriction = 0.6f, groundRestitution = 0.0f;
    float jointHertz = 60.0f;
    float jointDampingRatio = 2.0f;
    bool enableSleep = true;
    float sleepLinear = 0.05f;         // m/s: what gets on slower than this over timeToSleep counts as still
    float sleepAngular = 0.05f;        // rad/s
    float timeToSleep = 0.5f;          // s of stillness before an island falls asleep
    bool continuous = true;            // fast bodies are swept so that they cannot pass through walls
    float fastFraction = 0.5f;         // "fast": moves more than this share of its smallest size per step
    bool gyroscopic = true;            // a spinning box wobbles the way a real one does. A body that tumbles by more than
                                       // half a radian per step keeps its spin instead: no energy from nowhere, but its
                                       // angular momentum turns; one that spins about its own axis is right at any speed
    float hitSpeed = 1.0f;             // m/s: touching faster than this makes a hit event
    float maxLinearSpeed = 1000.0f;    // m/s
};

struct RayHit {
    bool hit = false;
    int body = -1;  // -1 with hit = true: the ground plane
    Vec3 point, normal;
    float fraction = 1.0f;
    int shape = -1;
    int triangle = -1;        // of a mesh, height field or voxel shape
    uint8_t material = 0;
};
struct QueryFilter {
    uint32_t category = 0xFFFFFFFFu;  // what the ray "is": must meet the mask of the shape
    uint32_t mask = 0xFFFFFFFFu;      // what it looks for: must meet the category of the shape
    int ignoreBody = -2;              // -2: nobody (-1 is the ground)
    bool sensors = false;             // also report sensors
};
struct Closest {
    bool found = false;
    int body = -1, shape = -1;
    float distance = 0;
    Vec3 point, normal;               // on the shape; from the shape to the question point
};

// A primitive for sweeps and overlap questions.
struct QueryShape {
    ShapeType type = ShapeType::Sphere;  // Sphere, Box, Capsule or Hull
    Vec3 half;                           // box half extents; capsule: half.y = half length of the straight part
    float radius = 0;
    std::shared_ptr<const Hull> hull;
    static QueryShape sphere(float r) { QueryShape q; q.radius = r; return q; }
    static QueryShape box(Vec3 h) { QueryShape q; q.type = ShapeType::Box; q.half = h; return q; }
    static QueryShape capsule(float halfHeight, float r) { QueryShape q; q.type = ShapeType::Capsule; q.half = {0, halfHeight, 0}; q.radius = r; return q; }
};

// What a shape looks like, for drawing. The pointers live as long as the shape does.
struct ShapeView {
    ShapeType type = ShapeType::Sphere;
    int body = -1;
    Vec3 position;            // in the frame of the body
    Quat rotation;
    Vec3 half;                // Box; Capsule: half.y = half length of the straight part, along Y
    float radius = 0;         // Sphere, Capsule
    Vec3 normal;              // Plane, in the frame of the shape
    const Hull* hull = nullptr;
    const TriMesh* mesh = nullptr;
    const HeightField* field = nullptr;
    const VoxelGrid* voxels = nullptr;
    uint8_t material = 0;
    bool sensor = false;
    uint64_t userData = 0;
};

// ---------------------------------------------------------------- joints

// A is mounted on B (or on the world): angle, way, motor speed, limits, spring target and twist are
// those of A seen from B, counted from the pose at creation. A door is A, its frame is B; a wheel is
// A, the car is B.
enum class JointType : uint8_t {
    Ball,      // a shared point; optional cone and twist limits, a spring towards the start pose
    Hinge,     // + a shared axis: doors, wheels; limit, motor, spring on the angle
    Weld,      // nothing moves; a spring makes it bend
    Distance,  // a rod, a rope or a spring between two points
    Slider,    // only along the axis: lifts, pistons; limit, motor, spring on the distance
    Wheel,     // spins about axis2, moves on a spring along the axis: a car wheel
    Motor,     // pulls A to a place in the world or on B with limited force: a hand, a magnet
};

struct JointDef {
    JointType type = JointType::Ball;
    int bodyA = -1, bodyB = -1;       // -1: the world
    DVec3 anchorA, anchorB;           // world space; types other than Distance use anchorA for both
    Vec3 axis{0, 1, 0};               // world space: hinge axis, slider direction, ball twist axis
    Vec3 axis2{1, 0, 0};              // Wheel: what it spins about
    bool collideConnected = false;
    // The free motion: angle of a Hinge (rad), way of a Slider or Wheel (m), length of a Distance (m).
    bool limit = false;
    float lower = 0, upper = 0;
    bool motor = false;
    float motorSpeed = 0;             // rad/s or m/s; Wheel: of the spin
    float motorForce = 0;             // the most it may use, N*m or N
    float springHertz = 0;            // 0: no spring (Distance: rigid; Motor: as stiff as joints are); the two bodies swing freely at this rate
    float springDamping = 1;          // 1 = critical
    float springTarget = 0;           // rad or m; Distance: uses `length`. A quick spring that swings a long lever is softer than asked
    // Ball
    float coneAngle = -1;             // rad, half angle of the swing cone; < 0: free
    bool twistLimit = false;
    float twistLower = 0, twistUpper = 0;
    // Distance
    float length = -1;                // < 0: the distance now
    bool rope = false;                // only pulls
    // Motor
    float maxForce = 1000, maxTorque = 1000;
    // Any joint tears when the load gets larger than this.
    float breakForce = 1e30f, breakTorque = 1e30f;
    uint64_t userData = 0;
};

// ---------------------------------------------------------------- events, filled by step()

struct TouchEvent { int bodyA, bodyB, shapeA, shapeB; };  // -1: the ground plane
struct HitEvent {
    int bodyA, bodyB, shapeA, shapeB;
    Vec3 point, normal;       // from A to B
    float speed;              // m/s along the normal before the hit
    float impulse;            // N*s during this step
    uint8_t materialA, materialB;
};
struct SensorEvent { int sensorBody, sensorShape, body, shape; bool entered; };
struct JointBreakEvent { int joint; float force, torque; };

// One touching point set, for sound, sparks, debugging and explanations.
struct ContactView {
    int bodyA, bodyB, shapeA, shapeB;
    Vec3 normal;              // from A to B
    int count = 0;
    Vec3 points[4];
    float separations[4];     // negative: overlap
    float impulses[4];        // N*s of one sub-step
    float normalImpulse = 0;  // N*s over the last step
    float frictionImpulse = 0;
    float slipSpeed = 0;      // m/s along the surface
    float friction = 0;
    uint8_t materialA = 0, materialB = 0;
};

struct BodyForces { Vec3 gravity, contact, joint, applied; Vec3 contactTorque, jointTorque; };  // N and N*m, mean over the last step

struct StepStats {
    int bodies = 0, awake = 0, islands = 0;
    int pairs = 0, touching = 0, manifolds = 0;
    int fullCollisions = 0;   // the others were still where they were
    int colors = 0, blocks = 0, overflow = 0;
    int joints = 0, swept = 0;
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
    Jobs* jobs() const;
    void step(float dt);                         // s; less than 1e-6 does nothing, more than 1 counts as 1

    // ---- bodies. Numbers stay valid until the body is destroyed; an old number is never mistaken
    // for a new body (it carries a generation).
    int createBody(const BodyDef& def);          // without a shape
    void destroyBody(int b);
    bool alive(int b) const;
    int bodyCount() const;
    std::vector<int> bodies() const;             // all living ones, in creation order of their slots

    int addSphere(const BodyDef& def, float radius);
    int addBox(const BodyDef& def, Vec3 halfExtents);
    int addCapsule(const BodyDef& def, float halfHeight, float radius);  // along Y
    int addHull(const BodyDef& def, std::shared_ptr<const Hull> hull);
    int addMesh(const BodyDef& def, std::shared_ptr<const TriMesh> mesh);           // static or kinematic
    int addHeightField(const BodyDef& def, std::shared_ptr<const HeightField> field);
    int addVoxels(const BodyDef& def, std::shared_ptr<const VoxelGrid> grid);
    int addPlane(const BodyDef& def, Vec3 normal);                                  // static, solid behind

    // ---- shapes of a compound. Adding a shape updates the mass.
    int attachSphere(int body, const ShapeDef& def, float radius);
    int attachBox(int body, const ShapeDef& def, Vec3 halfExtents);
    int attachCapsule(int body, const ShapeDef& def, float halfHeight, float radius);
    int attachHull(int body, const ShapeDef& def, std::shared_ptr<const Hull> hull);
    int attachMesh(int body, const ShapeDef& def, std::shared_ptr<const TriMesh> mesh);
    int attachHeightField(int body, const ShapeDef& def, std::shared_ptr<const HeightField> field);
    int attachVoxels(int body, const ShapeDef& def, std::shared_ptr<const VoxelGrid> grid);
    int attachPlane(int body, const ShapeDef& def, Vec3 normal);
    void detachShape(int shape);
    std::vector<int> shapes(int body) const;
    void shapes(int body, std::vector<int>& out) const;   // the same into a list of yours
    int shapeBody(int shape) const;
    ShapeType shapeKind(int shape) const;
    bool shape(int shape, ShapeView& out) const;  // false: no such shape
    void setFriction(int shape, float mu);
    void setRestitution(int shape, float e);
    void setSurfaceVelocity(int shape, Vec3 v);
    void setFilter(int shape, const Filter& f);
    uint8_t material(int shape) const;
    // Changes blocks of a voxel shape; bodies resting there wake up. Copies the grid only if a
    // snapshot still shares it.
    void setVoxel(int shape, int x, int y, int z, uint8_t material);
    const VoxelGrid* voxels(int shape) const;

    // ---- state
    Vec3 position(int b) const;                  // of the body frame
    DVec3 worldPosition(int b) const;            // the same, exact far away from the origin
    Vec3 positionFrom(int b, const DVec3& origin) const;  // relative to a camera, exact everywhere
    Quat rotation(int b) const;
    DVec3 centerOfMass(int b) const;
    Vec3 linearVelocity(int b) const;            // of the centre of mass
    Vec3 angularVelocity(int b) const;
    Vec3 velocityAt(int b, const DVec3& worldPoint) const;
    float mass(int b) const;
    void setMass(int b, float kg);               // keeps the shape of the inertia; no effect before the body has a solid shape
    void setLinearVelocity(int b, Vec3 v);
    void setAngularVelocity(int b, Vec3 w);
    void setTransform(int b, const DVec3& position, Quat rotation);             // teleport
    void moveTo(int b, const DVec3& position, Quat rotation, float dt);         // kinematic: be there after dt
    BodyType bodyType(int b) const;
    void setBodyType(int b, BodyType type);
    ShapeType shapeType(int b) const;            // of the first shape
    Vec3 halfExtents(int b) const;
    float radius(int b) const;
    void setGravityScale(int b, float s);
    void setDamping(int b, float linear, float angular);
    uint64_t userData(int b) const;
    void setUserData(int b, uint64_t v);
    Aabb bounds(int b) const;

    bool isAwake(int b) const;
    void wake(int b);
    void sleep(int b);                           // together with everything it touches
    int awakeCount() const;
    /// For big worlds: only what is within `radius` m of one of these points is computed. Islands wholly
    /// outside stop in time after timeToSleep and go on with the same velocities when a point comes near, when
    /// something hits them, or when they are pushed. Call it every frame with the places of the players; no
    /// points: everything is computed (the default). Part of the input: the same points give the same bits.
    /// Bodies with allowSleep = false, and what touches them, never stop.
    void setFocus(const DVec3* points, int count, float radius);
    bool isHeld(int b) const;                    // stopped that way

    void applyForce(int b, Vec3 force, const DVec3& worldPoint);  // for the next step
    void applyForce(int b, Vec3 force);                            // at the centre of mass
    void applyTorque(int b, Vec3 torque);
    void applyImpulse(int b, Vec3 impulse, const DVec3& worldPoint);
    void applyAngularImpulse(int b, Vec3 impulse);
    // Pushes everything within the radius away from the centre, less with the distance and in
    // proportion to the surface that faces the blast. impulse: N*s per m^2 at the centre.
    void explode(const DVec3& center, float radius, float impulse, const QueryFilter& filter = {});

    // ---- joints. bodyB = -1 fixes the joint to the world. Anchors and axes are in world space.
    int createJoint(const JointDef& def);
    int createBallJoint(int a, int b, const DVec3& anchor);
    int createHingeJoint(int a, int b, const DVec3& anchor, Vec3 axis);
    int createWeldJoint(int a, int b, const DVec3& anchor);
    // length < 0: the current distance. rope = true: only pulls (a slack rope does nothing).
    int createDistanceJoint(int a, int b, const DVec3& anchorA, const DVec3& anchorB, float length = -1.0f, bool rope = false);
    void destroyJoint(int joint);
    bool jointAlive(int joint) const;
    int jointCount() const;
    Vec3 jointAnchorA(int joint) const;
    Vec3 jointAnchorB(int joint) const;
    float jointPosition(int joint) const;        // angle of a hinge, way of a slider or wheel, length of a distance
    void setJointMotor(int joint, bool on, float speed, float maxForce);
    void setJointLimit(int joint, bool on, float lower, float upper);
    void setJointSpring(int joint, float hertz, float damping, float target);
    // Motor joint: where the anchor of A should be and how A should be turned, in the world now. If
    // the joint has a body B, the target moves with it from then on.
    void setMotorTarget(int joint, const DVec3& position, Quat rotation);
    void setWheelSteer(int joint, float angle);  // Wheel: rad about the suspension axis
    float jointForce(int joint) const;           // N, last step
    float jointTorque(int joint) const;          // N*m

    // ---- questions
    RayHit raycast(const DVec3& origin, Vec3 translation) const { return raycast(origin, translation, QueryFilter{}); }
    RayHit raycast(const DVec3& origin, Vec3 translation, const QueryFilter& filter) const;
    std::vector<RayHit> raycastAll(const DVec3& origin, Vec3 translation, const QueryFilter& filter = {}) const;  // near to far
    RayHit sweep(const QueryShape& shape, const DVec3& position, Quat rotation, Vec3 translation, const QueryFilter& filter = {}) const;
    std::vector<int> overlap(const QueryShape& shape, const DVec3& position, Quat rotation, const QueryFilter& filter = {}) const;  // bodies
    std::vector<int> overlapBox(const Aabb& box, const QueryFilter& filter = {}) const;  // bodies, by bounds only
    Closest closestPoint(const DVec3& point, float maxDistance, const QueryFilter& filter = {}) const;

    // ---- what happened in the last step
    const std::vector<TouchEvent>& touchBegins() const;
    const std::vector<TouchEvent>& touchEnds() const;
    const std::vector<HitEvent>& hits() const;
    const std::vector<SensorEvent>& sensorEvents() const;
    const std::vector<JointBreakEvent>& jointBreaks() const;
    std::vector<ContactView> contacts(int body = -2) const;  // -2: of all awake bodies
    const StepStats& stats() const;
    size_t memoryBytes() const;

    // ---- the on-board computer
    std::string explainContact(int a, int b) const;
    std::string whyNotColliding(int a, int b) const;
    BodyForces forces(int b) const;

    int contactCount() const;                       // touching pairs of awake bodies in the last step, without sensors
    int contactPoints(int bodyA, int bodyB) const;  // of a pair, 0 if none; -1 = the ground plane
    float kineticEnergy() const;
    float potentialEnergy() const;
    Vec3 linearMomentum() const;
    Vec3 angularMomentum() const;  // about the origin
    uint64_t stateHash() const;
    void registerProperties(PropertyRegistry& reg, const std::string& prefix);

    struct Data;
    Data& data() { return *d_; }              // for the other modules of the engine
    const Data& data() const { return *d_; }

private:
    std::unique_ptr<Data> d_;
};

}  // namespace d3::phys::dim3
