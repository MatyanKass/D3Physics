// D3 Physics 2D: rigid bodies.
//
// Solver: "soft step" (sub-stepped sequential impulses with soft contact constraints and
// a relaxation pass), the approach of Box2D v3 by Erin Catto - written from the
// published description, no code copied. Units are SI: metres, kilograms, seconds,
// radians. In 2D a density is kg/m^2 (mass of a 1 m deep slab divided by 1 m).
//
// Bodies that have been still for a while fall asleep in groups (islands) and cost almost
// nothing until something touches them. Fast bodies get contacts created ahead along
// their path, so a bullet does not pass through a thin wall.
//
// Honest limits of this version: broad phase is sort-and-sweep (fine for a few thousand
// shapes), polygons have at most 8 vertices and no rounding, joints are revolute (with
// limits and a motor), weld and distance/rope only. See README, section "2D rigid bodies".
#pragma once

#include <cstdint>
#include <string>
#include <vector>

#include "d3/core/registry.h"
#include "d3/physics/d2/math2.h"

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
    float fastFraction = 0.5f;         // a body is "fast" when it moves more than this share of its size per step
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

class World {
public:
    WorldParams params;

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
    void destroyJoint(int joint);
    // Revolute joints only. Angles are of B relative to A, 0 = as created.
    void setJointLimits(int joint, bool enabled, float lower = 0, float upper = 0);
    void setJointMotor(int joint, bool enabled, float speed = 0, float maxTorque = 0);  // rad/s, N*m
    float jointAngle(int joint) const;

    // ---- stepping
    void step(float dt);

    // ---- bodies
    int bodyCount() const { return liveBodies_; }
    bool isAlive(int body) const { return body >= 0 && body < int(bodies_.size()) && bodies_[size_t(body)].alive; }
    // Body ids are reused after destroyBody; this number changes each time an id gets a new body.
    uint32_t bodyGeneration(int body) const { return body >= 0 && body < int(bodyGen_.size()) ? bodyGen_[size_t(body)] : 0; }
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
    void applyForce(int body, Vec2 force, Vec2 worldPoint);   // lasts one step
    void applyForceToCenter(int body, Vec2 force);
    void applyTorque(int body, float torque);
    void applyImpulse(int body, Vec2 impulse, Vec2 worldPoint);
    Vec2 worldPoint(int body, Vec2 localPoint) const;
    bool isAwake(int body) const { return bodies_[size_t(body)].awake; }
    void wake(int body);
    int awakeCount() const;

    // ---- "on-board computer": plain-language answers about one pair of bodies
    std::string explainContact(int bodyA, int bodyB) const;
    std::string whyNotColliding(int bodyA, int bodyB) const;

    // ---- shapes
    int shapeCount() const { return int(shapes_.size()); }
    bool shapeAlive(int shape) const { return shape >= 0 && shape < int(shapes_.size()) && shapes_[size_t(shape)].alive; }
    int shapeBody(int shape) const { return shapes_[size_t(shape)].body; }
    int shapeMaterial(int shape) const { return shapes_[size_t(shape)].def.material; }
    ShapeType shapeType(int shape) const { return shapes_[size_t(shape)].type; }
    float shapeArea(int shape) const { return shapes_[size_t(shape)].area; }
    // world-space geometry, for drawing and for other engines
    Vec2 shapeCenter(int shape) const { return shapes_[size_t(shape)].center; }
    float shapeRadius(int shape) const { return shapes_[size_t(shape)].radius; }
    int shapeVertexCount(int shape) const { return shapes_[size_t(shape)].count; }
    Vec2 shapeVertex(int shape, int i) const { return shapes_[size_t(shape)].verts[i]; }
    BodyType bodyType(int body) const { return bodies_[size_t(body)].type; }
    bool shapeContains(int shape, Vec2 p) const;
    Vec2 shapeLow(int shape) const { return shapes_[size_t(shape)].lo; }   // bounding box
    Vec2 shapeHigh(int shape) const { return shapes_[size_t(shape)].hi; }
    Vec2 gravity() const { return params.gravity; }

    // ---- queries (used by gameplay, by the light tracer and by sound occlusion)
    RayHit raycast(Vec2 origin, Vec2 translation, uint32_t mask = 0xFFFFFFFFu) const;
    int overlapPoint(Vec2 p, uint32_t mask = 0xFFFFFFFFu) const;  // first shape containing p, or -1
    // Deepest overlap of a disc (centre p, radius r) with any shape: the direction to push
    // it out and how far. False if the disc touches nothing.
    bool pushOut(Vec2 p, float radius, Vec2& normal, float& depth, int& body, uint32_t mask = 0xFFFFFFFFu) const;
    // How easily a point of the body moves along a direction: 1/m + (r x n)^2 / I. 0 for static bodies.
    float pointInverseMass(int body, Vec2 worldPoint, Vec2 direction) const;
    Vec2 pointVelocity(int body, Vec2 worldPoint) const;
    // Where a ray that starts inside the shape leaves it; normal points outwards.
    RayHit raycastExit(int shape, Vec2 origin, Vec2 direction) const;

    // ---- read-outs
    const std::vector<ContactEvent>& contactEvents() const { return events_; }
    int contactCount() const { return touching_; }
    std::vector<TouchingPair> touchingPairs() const;
    bool shapeIsSensor(int shape) const { return shapes_[size_t(shape)].def.sensor; }
    float kineticEnergy() const;                 // J
    float potentialEnergy() const;               // J, relative to y = 0
    Vec2 linearMomentum() const;                 // kg*m/s
    float angularMomentum(Vec2 about = {}) const;
    float time() const { return time_; }
    uint64_t stateHash() const;
    void registerProperties(PropertyRegistry& reg, const std::string& prefix);

private:
    std::vector<uint32_t> bodyGen_;
    struct Body {
        bool alive = false;
        BodyType type = BodyType::Dynamic;
        Vec2 origin, c, localCenter;  // c: centre of mass in world
        Rot q;
        Vec2 v;
        float w = 0;
        float mass = 0, invMass = 0, inertia = 0, invI = 0;
        Vec2 force;
        float torque = 0;
        float linearDamping = 0, angularDamping = 0, gravityScale = 1;
        bool fixedRotation = false, allowSleep = true, bullet = false, awake = true;
        float sleepTime = 0, extent = 0, lookAhead = 0, savedInvMass = 0, savedInvI = 0;  // extent: smallest half-size of its shapes
        std::vector<int> shapes;
    };
    struct Shape {
        bool alive = false;
        ShapeType type = ShapeType::Circle;
        int body = -1;
        ShapeDef def;
        float radius = 0, area = 0;
        Vec2 localCenter;  // circle centre / polygon centroid, body coordinates
        int count = 0;
        Vec2 localVerts[kMaxPolygonVertices], localNormals[kMaxPolygonVertices];
        // world-space cache, refreshed at the start of every step and after setTransform
        Vec2 center, verts[kMaxPolygonVertices], normals[kMaxPolygonVertices];
        Vec2 lo, hi;
    };
    struct ManifoldPoint {
        Vec2 point, localA, localB, rA, rB;
        float separation = 0, normalImpulse = 0, tangentImpulse = 0, normalMass = 0, tangentMass = 0;
        float relativeVelocity = 0, maxNormalImpulse = 0, totalNormalImpulse = 0;
        uint32_t id = 0;
    };
    struct Contact {
        uint64_t key = 0;
        int shapeA = -1, shapeB = -1, bodyA = -1, bodyB = -1;
        Vec2 normal;
        int count = 0;
        ManifoldPoint p[2];
        float friction = 0, restitution = 0;
        bool sensor = false, touching = false, wasTouching = false;
    };
    struct Joint {
        bool alive = false;
        int type = 0;  // 0 revolute, 1 distance
        int bodyA = -1, bodyB = -1;
        Vec2 localA, localB, rA, rB;
        Vec2 impulse;  // revolute: (x, y); distance: (axial, unused)
        float length = 0;
        bool rope = false;
        // revolute extras
        Rot ref;                 // rotation of B relative to A at creation
        bool limited = false, motor = false;
        float lower = 0, upper = 0, motorSpeed = 0, maxTorque = 0;
        float lowerImpulse = 0, upperImpulse = 0, motorImpulse = 0;
    };
    struct Soft { float biasRate, massScale, impulseScale; };

    void updateBodyMass(int body);
    void updateShape(Shape& s) const;
    void findContacts();
    bool collide(const Shape& a, const Shape& b, Contact& c, float margin) const;
    void updateSleep(float dt);
    void putToSleep(Body& b);
    float relativeAngle(const Joint& j) const;
    void prepareContacts();
    void warmStart();
    void solveJoints(float h, bool useBias, Soft soft);
    void solveContacts(float invH, bool useBias, Soft soft, Soft staticSoft);
    void applyRestitution();
    void collectEvents();
    static Soft makeSoft(float hertz, float zeta, float h);

    std::vector<Body> bodies_;
    std::vector<Shape> shapes_;
    std::vector<Joint> joints_;
    std::vector<Contact> contacts_, scratch_;
    std::vector<int> order_, freeBodies_, freeShapes_, freeJoints_, island_;
    std::vector<ContactEvent> events_;
    std::vector<float> sleepScratch_;
    int liveBodies_ = 0, touching_ = 0;
    float time_ = 0;
};

}  // namespace d3::phys::d2
