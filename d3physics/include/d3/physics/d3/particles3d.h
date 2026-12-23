// D3 Physics 3D: matter made of particles. Water that pours, honey, mud, sand, snow, jelly.
//
// One solver for all of them. Every particle is a ball of matter of the volume spacing^3 and carries two
// unknowns that live on from step to step: its pressure (keeps the density from rising) and its shear
// stress (keeps the shape from changing). A material is a rule for how large the two may get:
//
//   water   shear stress 0                              mud    shear stress up to a constant
//   honey   shear stress = viscosity * shear rate       snow   up to a constant + friction * pressure, holds some tension
//   sand    shear stress up to friction * pressure      jelly  bonds to the neighbours it was made with
//
// Method: position based fluids (Macklin & Mueller 2013, https://doi.org/10.1145/2461912.2461984) solved for
// accumulated pressures with a warm start, as implicit incompressible SPH does (Ihmsen et al. 2014,
// https://doi.org/10.1109/TVCG.2013.105); walls enter as exact half-space integrals of the kernel. Particles
// touch the real shapes of a World, not a grid of cells, and push back: bodies float, sink into sand, are
// carried by a stream.
//
// Accuracy as measured (tests/test_particles3d.cpp): pressure within 2%, floating depth within 0.2 spacings,
// thick liquids flow at 0.6 to 0.9 of the exact speed when the sheet is 8 particles deep, sand begins to slide
// at about 0.85 of its friction angle.
//
// Limits, honestly: just below its friction angle sand creeps (up to 0.2 m/s) instead of standing, and a column
// that collapses ends flatter than real sand. With few iterations the pressure swings by some per cent about its
// mean. A dynamic body is taken 0.25 spacings smaller on every side, a calibration that puts it at the depth of
// Archimedes; plates only about 3 spacings thick were seen to ride up to 0.5 spacings high. Particles are large (a
// cup needs spacing 1 cm, not 10), so surface tension, thin films and foam are not simulated; Spray draws them.
// Water loses energy faster than the real one. Walls thinner than 2 spacings let the two sides feel each other
// (nothing leaks). A body smaller than 3 spacings feels too much lift. Under a body that lies on something no particle
// fits, so there the pressure of the water around its edge acts (light bodies float up; the push on round ones was
// within 10% of pressure * footprint). A heavy body that comes down onto particles stays on a layer of them, about
// 0.8 spacings thick. Sleeping matter carries load like ground. The space is +-1000 cells
// of 2 spacings around the origin (+-500 upwards); what leaves it is removed and counted.
//
// Units: SI. Same input, same bits, on every CPU and with any number of threads.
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

class World;

struct Matter {
    float density = 1000;      // kg/m^3
    float viscosity = 0;       // Pa*s
    float friction = 0;        // tan of the angle of internal friction: the slope a heap can keep
    float cohesion = 0;        // Pa: shear stress it bears without any pressure (yield stress)
    float tension = 0;         // Pa: pull it bears before it comes apart
    float stiffness = 0;       // Pa: shear modulus of a solid that returns to its shape; > 0 makes bonds
    float tear = 1.0f;         // bonds break when stretched by this share of their length
    float wallFriction = 0;    // Coulomb, against bodies; the smaller of this and the friction of the shape counts
    static Matter water();
    static Matter honey();
    static Matter mud();
    static Matter sand();
    static Matter snow();
    static Matter jelly();
    bool solid() const { return friction > 0 || cohesion > 0 || viscosity > 50; }  // carries shear stress
};

struct ParticleDesc {
    DVec3 origin;              // positions are kept relative to it
    float spacing = 0.1f;      // m: the size of a particle
    int maxParticles = 20000;  // the budget
};

struct ParticleParams {
    Vec3 gravity{0, -9.81f, 0};  // m/s^2, its own, not that of the World; a change of more than 1 % wakes all
    // 0..1: up to 4 sub-steps when something moves fast; solids 2..4 iterations. Below 0.5 every second sub-step of
    // water only moves the forces along, at two thirds of the cost: in water that is not deep (5 cm: up to 0.6 m) and
    // while no free body that is awake touches it.
    float quality = 1.0f;
    int iterations = 0;        // 0: from quality
    int maxSubsteps = 0;       // 0: as many as the pressure needs, at any quality (5 cm water: 1 up to 0.3 m deep, 2 at 0.5 m), at most 8
    float travel = 1.0f;       // spacings a particle may move per sub-step
    float smoothing = 0.05f;   // share of the velocity differences taken away per sub-step: calms the noise
    bool recycle = true;       // over budget: the oldest particles make room; off: nothing more is added
    bool sleeping = true;
    float sleepSpeed = 0.04f;  // m/s; at least half of what gravity adds per sub-step
    uint32_t mask = 0xFFFFFFFFu;  // categories of shapes to collide with
    bool pushBodies = true;    // dynamic bodies feel the matter
};

struct ParticleStats {
    int particles = 0, awake = 0, substeps = 0, iterations = 0, contacts = 0, bodies = 0;
    int light = 0;             // of the sub-steps, those with old pressures and neighbours, see quality
    int64_t added = 0, removed = 0, recycled = 0, lost = 0;  // particles, since the beginning: particles = added - the others
    float neighbours = 0;      // mean number
    float maxSpeed = 0;        // m/s
    float compression = 0;     // mean density error of what is under pressure (0.01: 1% too dense)
    float msSort = 0, msLists = 0, msWalls = 0, msSolve = 0, msTotal = 0;
};

class ParticleMatter {
public:
    ParticleParams params;

    explicit ParticleMatter(const ParticleDesc& desc = {});
    ~ParticleMatter();
    ParticleMatter(const ParticleMatter&);             // a snapshot
    ParticleMatter& operator=(const ParticleMatter&);
    ParticleMatter(ParticleMatter&&) noexcept;
    ParticleMatter& operator=(ParticleMatter&&) noexcept;

    void setJobs(Jobs* jobs);
    const ParticleDesc& desc() const;

    int addMatter(const Matter& matter);               // returns its number (0..255); -1: full or not finite
    const Matter& matter(int number) const;
    void setMatter(int number, const Matter& matter);  // from now on; `stiffness` only for what is added later

    // Fill a shape with a lattice of particles; they return how many were added.
    int addBox(const DVec3& lo, const DVec3& hi, int matter, Vec3 velocity = {});
    int addBall(const DVec3& centre, float radius, int matter, Vec3 velocity = {});
    int add(const DVec3& position, int matter, Vec3 velocity = {});      // one; returns its id or -1
    // A round nozzle: flows at `speed` along `direction` until told otherwise. Returns its number.
    int addSource(const DVec3& centre, Vec3 direction, float radius, float speed, int matter);
    void setSourceSpeed(int source, float speed);      // 0: shut
    float sourceRate(int source) const;                // m^3/s that it really delivers
    int removeBox(const DVec3& lo, const DVec3& hi);   // a drain; returns how many
    bool remove(int id);
    int remove(const std::vector<int>& ids);           // all at once, quicker; returns how many were there
    void clear();
    void wake();                                       // after changing the ground under sleeping matter

    // Call before world.step(dt): it leaves the push of the matter in the bodies.
    void step(float dt, World* world = nullptr);

    // ---- reading; `index` 0..count()-1 changes from step to step, an id stays with its particle
    int count() const;
    DVec3 position(int index) const;
    Vec3 velocity(int index) const;
    float pressure(int index) const;                   // Pa
    int matterOf(int index) const;
    float stir(int index) const;                       // m/s: how much the neighbours move against it (foam)
    float crowd(int index) const;                      // density / density at rest, about: 1 inside, < 0.7 at a surface, 0.5 alone
    bool awake(int index) const;
    int idOf(int index) const;
    int indexOf(int id) const;                         // -1: gone
    // Straight for graphics: x y z relative to desc().origin.
    const float* xs() const;
    const float* ys() const;
    const float* zs() const;
    float particleVolume() const;                      // m^3
    double mass() const;                               // kg
    Vec3 momentum() const;                             // N*s
    double energy() const;                             // J, motion + height above the origin
    // What the matter did to a body in the last step: N, and N*m about its centre of mass.
    bool bodyPush(int body, Vec3& force, Vec3& torque) const;
    const ParticleStats& stats() const;
    size_t memoryBytes() const;
    uint64_t stateHash() const;
    void registerProperties(PropertyRegistry& reg, const std::string& prefix);

    struct Data;
    Data& data() { return *d_; }
    const Data& data() const { return *d_; }

private:
    std::unique_ptr<Data> d_;
};

}  // namespace d3::phys::dim3
