// D3 Physics 2D: ropes, cloth and soft bodies - particles held together by constraints,
// solved with XPBD in small sub-steps (Macklin et al.: "Small Steps in Physics
// Simulation"; written from the papers).
//
//   distance  - keeps two particles at a length; compliance 0 = inextensible, larger =
//               a spring with stiffness 1 / compliance (N/m);
//   area      - keeps the area of a closed loop of particles (a ball under pressure);
//   attachment- glues a particle to a point of a rigid body: the particle follows the
//               body, and whatever pulls on the particle pulls on the body;
//   tether    - a rope between two bodies that can carry a heavy load: the load is held
//               by a rope joint of the rigid World, the particles are the visible rope;
//   collision - particles are pushed out of the shapes of a rigid World, with friction,
//               and push dynamic bodies back with their weight.
//
// In a flat 2D world a cloth seen edge-on is a rope: use makeRope for curtains, flags
// and cables. makeSheet is a slab of soft material (jelly, rubber), not a cloth.
//
// Honest limits: particles do not collide with each other, the "2D with a 3D look" depth
// channel of the plan is not made yet, and coupling to rigid bodies lags by one sub-step.
// A light rope alone cannot hold a body thousands of times heavier than its particles
// (one solver pass per sub-step spreads tension too slowly): use tether() for that.
// A swinging rope loses energy slowly (about 15 % of the swing in 20 s at 10 sub-steps).
#pragma once

#include <cstdint>
#include <string>
#include <vector>

#include "d3/core/registry.h"
#include "d3/physics/d2/world.h"

namespace d3::phys::d2 {

struct ParticleParams {
    Vec2 gravity{0, -9.81f};
    int substeps = 10;
    float damping = 0.0f;   // 1/s, velocity decay (air)
    float friction = 0.5f;  // against rigid shapes
};

class Particles {
public:
    ParticleParams params;

    // mass 0 = pinned in place
    int addParticle(Vec2 p, float mass, float radius = 0.02f);
    // -1 if a particle does not exist, also for addArea
    int addDistance(int a, int b, float restLength = -1.0f, float compliance = 0.0f);  // m/N
    // Closed loop of particles in counter-clockwise order; pressure scales the rest area.
    int addArea(const std::vector<int>& loop, float pressure = 1.0f, float compliance = 0.0f);
    void attach(int particle, int body, Vec2 localPoint);  // call step() with the same World
    void pin(int particle) { w_[size_t(particle)] = 0; }   // hold it where it is
    // A rope of `segments` links from a point of bodyA to a point of bodyB (world points).
    // Adds a rope joint to the World that carries the load. Returns the first particle.
    int tether(World& world, int bodyA, Vec2 worldA, int bodyB, Vec2 worldB, int segments, float ropeMass);
    // Unglue a particle from its body. If it is an end of a tether, the rope joint that carried
    // the load is removed from `world` too (pass the same World), so the rope hangs free.
    void detach(int particle, World* world = nullptr);
    bool attached(int particle) const { return attachOf_[size_t(particle)] >= 0; }

    // helpers; each returns the index of its first particle
    int makeRope(Vec2 from, Vec2 to, int segments, float totalMass, float compliance = 0.0f, bool pinFirst = true);
    // A slab of nx x ny particles with structural, shear and bending links.
    int makeSheet(Vec2 topLeft, float width, float height, int nx, int ny, float totalMass, float compliance = 0.0f);
    // A ring of n particles with an area constraint: a ball that keeps its volume.
    int makeBall(Vec2 center, float radius, int n, float totalMass, float pressure = 1.0f, float skinCompliance = 0.0f);

    // World may be null: then there is nothing to collide with or attach to.
    void step(float dt, World* world = nullptr);

    int count() const { return int(p_.size()); }
    Vec2 position(int i) const { return p_[size_t(i)]; }
    Vec2 velocity(int i) const { return v_[size_t(i)]; }
    void setPosition(int i, Vec2 p) { p_[size_t(i)] = p; }
    void setVelocity(int i, Vec2 v) { v_[size_t(i)] = v; }
    float mass(int i) const { return w_[size_t(i)] > 0 ? 1.0f / w_[size_t(i)] : 0.0f; }
    float radius(int i) const { return r_[size_t(i)]; }
    int distanceCount() const { return int(dist_.size()); }
    void distanceEnds(int k, int& a, int& b) const { a = dist_[size_t(k)].a; b = dist_[size_t(k)].b; }
    float distanceRest(int k) const { return dist_[size_t(k)].rest; }
    float loopArea(int areaConstraint) const;
    float kineticEnergy() const;
    float potentialEnergy() const;
    uint64_t stateHash() const;
    void registerProperties(PropertyRegistry& reg, const std::string& prefix);

private:
    struct Distance { int a, b; float rest, compliance; };
    struct Area { std::vector<int> loop; float rest, compliance; };
    struct Attach { int particle, body; Vec2 local; };
    std::vector<Vec2> p_, v_, prev_;
    std::vector<float> w_, r_;  // inverse mass, radius
    std::vector<int> attachOf_; // particle -> index into attach_, -1 if free
    std::vector<Distance> dist_;
    std::vector<Area> area_;
    std::vector<Attach> attach_;
    struct Tether { int first, last, joint; };
    std::vector<Tether> tethers_;
    // Links in groups of four that share no particle. A link goes into a later group than every
    // earlier link of its two particles, so the result has the same bits as one link after another.
    struct alignas(16) Links { int32_t a[4], b[4], id[4]; float rest[4], compliance[4]; int32_t count = 0; };
    struct alignas(16) Point { float x, y, w, pad; };  // w: inverse mass as the solver sees it
    struct Free { Vec2 lo, hi; int state; };           // 1: no shape in this box, 2: something is near
    void groupLinks();
    std::vector<Links> links_;
    std::vector<int32_t> lastGroup_, nextGroup_;       // per particle; per group: where to look when it is full
    size_t grouped_ = 0;
    // valid during step()
    std::vector<Point> at_;
    std::vector<int32_t> bodyOf_;                      // the body it is glued to, or -1
    std::vector<int32_t> pulled_;                      // links with a glued end
    std::vector<Free> free_;
    std::vector<Vec2> scratch_, pull_;
};

}  // namespace d3::phys::d2
