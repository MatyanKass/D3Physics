// D3 Physics 3D: rigid bodies, first version.
//
// The same solver as in 2D (sub-stepped soft contacts with relaxation), with spheres,
// boxes and one infinite ground plane per world.
//
// Honest limits of this first version: one shape per body, no joints, no sleeping, no
// look-ahead for fast bodies, no gyroscopic term (a spinning long body does not wobble
// the way a real one does), sort-and-sweep broad phase.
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
    void setLinearVelocity(int b, Vec3 v) { bodies_[size_t(b)].v = v; }
    void setAngularVelocity(int b, Vec3 w) { bodies_[size_t(b)].w = w; }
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
    };
    struct Soft { float biasRate, massScale, impulseScale; };

    Vec3 applyInvI(const Body& b, Vec3 v) const;
    void bounds(Body& b) const;
    bool collide(const Body& a, const Body& b, Contact& c) const;
    bool collideGround(const Body& a, Contact& c) const;
    void findContacts();
    void solve(float invH, bool useBias, Soft soft, Soft staticSoft);

    std::vector<Body> bodies_;
    std::vector<Contact> contacts_, scratch_;
    std::vector<int> order_;
    int touching_ = 0;
    float time_ = 0;
};

}  // namespace d3::phys::dim3
