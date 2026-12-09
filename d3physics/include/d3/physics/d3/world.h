// D3 Physics 3D: rigid bodies, first version.
//
// The same solver as in 2D (sub-stepped soft contacts with relaxation), with spheres,
// boxes and one infinite ground plane per world.
//
// Joints (ball, hinge, weld, distance/rope), sleeping by islands, a look-ahead margin so
// fast bodies do not fly through thin ones, and the gyroscopic term (a spinning box
// wobbles the way a real one does).
//
// Honest limits: one shape per body, no joint limits or motors, bodies cannot be removed,
// sort-and-sweep broad phase.
#pragma once

#include <cstdint>
#include <string>
#include <vector>

#include "d3/core/registry.h"
#include "d3/physics/d3/math3.h"

namespace d3::phys::dim3 {

enum class BodyType { Static, Dynamic };
enum class ShapeType { Sphere, Box };

struct BodyDef {
    BodyType type = BodyType::Dynamic;
    Vec3 position;
    Quat rotation;
    Vec3 linearVelocity, angularVelocity;
    float density = 1000.0f;   // kg/m^3
    float friction = 0.6f;
    float restitution = 0.0f;
    float gravityScale = 1.0f;
};

struct WorldParams {
    Vec3 gravity{0, -9.81f, 0};
    int substeps = 4;
    float contactHertz = 30.0f;
    float contactDampingRatio = 10.0f;
    float contactPushout = 3.0f;
    float linearSlop = 0.005f;
    float speculativeDistance = 0.02f;
    float restitutionThreshold = 1.0f;
    bool groundPlane = false;   // the plane y = groundHeight, solid below
    float groundHeight = 0.0f;
    float groundFriction = 0.6f, groundRestitution = 0.0f;
    float jointHertz = 60.0f;
    float jointDampingRatio = 2.0f;
    bool enableSleep = true;
    float sleepLinear = 0.05f;    // m/s: slower than this counts as still
    float sleepAngular = 0.05f;   // rad/s
    float timeToSleep = 0.5f;     // s of stillness before an island falls asleep
    bool continuous = true;       // look-ahead for fast bodies
    float fastFraction = 0.5f;    // "fast": moves more than this share of its smallest size per step
    bool gyroscopic = true;
};

struct RayHit {
    bool hit = false;
    int body = -1;  // -1 with hit = true: the ground plane
    Vec3 point, normal;
    float fraction = 1.0f;
};

class World {
public:
    WorldParams params;

    int addSphere(const BodyDef& def, float radius);
    int addBox(const BodyDef& def, Vec3 halfExtents);

    void step(float dt);

    int bodyCount() const { return int(bodies_.size()); }
    Vec3 position(int b) const { return bodies_[size_t(b)].p; }
    Quat rotation(int b) const { return bodies_[size_t(b)].q; }
    Vec3 linearVelocity(int b) const { return bodies_[size_t(b)].v; }
    Vec3 angularVelocity(int b) const { return bodies_[size_t(b)].w; }
    float mass(int b) const { return bodies_[size_t(b)].mass; }
    void setLinearVelocity(int b, Vec3 v) { wake(b); bodies_[size_t(b)].v = v; }
    void setAngularVelocity(int b, Vec3 w) { wake(b); bodies_[size_t(b)].w = w; }
    BodyType bodyType(int b) const { return bodies_[size_t(b)].type; }
    ShapeType shapeType(int b) const { return bodies_[size_t(b)].shape; }
    Vec3 halfExtents(int b) const { return bodies_[size_t(b)].half; }
    float radius(int b) const { return bodies_[size_t(b)].radius; }
    bool isAwake(int b) const { return bodies_[size_t(b)].awake; }
    void wake(int b);
    int awakeCount() const;

    // Joints. bodyB = -1 fixes the joint to the world. Anchors and axes are given in world space.
    int createBallJoint(int a, int b, Vec3 anchor);
    int createHingeJoint(int a, int b, Vec3 anchor, Vec3 axis);
    int createWeldJoint(int a, int b, Vec3 anchor);
    // length < 0: the current distance. rope = true: only pulls (a slack rope does nothing).
    int createDistanceJoint(int a, int b, Vec3 anchorA, Vec3 anchorB, float length = -1.0f, bool rope = false);
    void destroyJoint(int joint);
    int jointCount() const { return int(joints_.size()); }
    Vec3 jointAnchorA(int joint) const;
    Vec3 jointAnchorB(int joint) const;
    void applyImpulse(int b, Vec3 impulse, Vec3 worldPoint);

    RayHit raycast(Vec3 origin, Vec3 translation) const;

    int contactCount() const { return touching_; }
    int contactPoints(int bodyA, int bodyB) const;  // manifold size of a pair, 0 if none
    float kineticEnergy() const;
    float potentialEnergy() const;
    Vec3 linearMomentum() const;
    Vec3 angularMomentum() const;  // about the origin
    uint64_t stateHash() const;
    void registerProperties(PropertyRegistry& reg, const std::string& prefix);

private:
    struct Body {
        BodyType type = BodyType::Dynamic;
        ShapeType shape = ShapeType::Sphere;
        Vec3 p, v, w, half;      // half: box half extents
        Quat q;
        float radius = 0, mass = 0, invMass = 0, friction = 0.6f, restitution = 0, gravityScale = 1;
        Vec3 invI;               // inverse inertia about the principal (local) axes
        Vec3 lo, hi;             // world bounds
        bool awake = true;
        float sleepTime = 0, lookAhead = 0;
        float savedInvMass = 0;  // a sleeping body has zero inverse mass; the real values wait here
        Vec3 savedInvI;
    };
    struct Point {
        Vec3 point, localA, localB, rA, rB;
        float separation = 0, jn = 0, jt1 = 0, jt2 = 0, mn = 0, mt1 = 0, mt2 = 0, relVel = 0, maxN = 0;
    };
    struct Contact {
        uint64_t key = 0;
        int a = -1, b = -1;  // b = -1: the ground plane
        Vec3 normal, t1, t2;
        int count = 0;
        Point p[4];
        float friction = 0, restitution = 0;
        bool touching = false, active = true;
    };
    struct Joint {
        int type = 0;            // 0 ball, 1 hinge, 2 weld, 3 distance
        int a = -1, b = -1;
        bool alive = false, rope = false;
        Vec3 localA, localB, axisA, axisB;
        Quat rel0;               // conj(qA) * qB when the joint was made
        float length = 0;
        float lin[3] = {0, 0, 0}, ang[3] = {0, 0, 0};  // accumulated impulses
    };
    struct Soft { float biasRate, massScale, impulseScale; };

    Vec3 applyInvI(const Body& b, Vec3 v) const;
    void bounds(Body& b) const;
    bool collide(const Body& a, const Body& b, Contact& c, float margin) const;
    bool collideGround(const Body& a, Contact& c, float margin) const;
    void findContacts(float dt);
    void solve(float invH, bool useBias, Soft soft, Soft staticSoft);
    void solveJoints(float invH, bool useBias, Soft soft, bool warm);
    void updateSleep(float dt);
    void sleepBody(Body& b);
    int addJoint(const Joint& j);

    std::vector<Body> bodies_;
    std::vector<Contact> contacts_, scratch_;
    std::vector<Joint> joints_;
    std::vector<int> order_, parent_;
    std::vector<float> sleepScratch_;
    int touching_ = 0;
    float time_ = 0;
};

}  // namespace d3::phys::dim3
