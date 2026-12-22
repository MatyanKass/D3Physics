// D3 Physics 3D: what surrounds the big water: spray, foam and bubbles; and the exact trade between a lake
// (WaterSurface) and poured water (ParticleMatter).
//
// Spray points are decoration: they weigh nothing and push nothing. Where they arise and what they are follows
// Ihmsen, Akinci, Akinci & Teschner 2012, "Unified spray, foam and air bubbles for particle-based fluids",
// https://doi.org/10.1007/s00371-012-0697-9: air is trapped where neighbours move against each other, and a point
// is spray in the air, foam at the surface and a bubble below it. Simplified: a point asks only its own grid cell.
//
// Units: SI. Same input, same bits, on every CPU and with any number of threads.
#pragma once

#include <cstdint>
#include <vector>

#include "d3/core/registry.h"
#include "d3/physics/d3/particles3d.h"
#include "d3/physics/d3/water3d.h"

namespace d3::phys::dim3 {

enum class SprayKind : uint8_t { Spray, Foam, Bubble };
struct SprayPoint {
    Vec3 position;             // relative to Spray::origin
    Vec3 velocity;
    float life = 0;            // s left
    float size = 0;            // m, radius
    SprayKind kind = SprayKind::Spray;
};
struct SprayParams {
    Vec3 gravity{0, -9.81f, 0};
    float amount = 200;        // points per second and particle where the water is wild
    float calm = 0.5f;         // m/s: velocity differences between neighbours below this make nothing
    float wild = 2.5f;         // m/s: from here on `amount`
    float life = 3;            // s, of foam at most; spray lives twice as long
    float airDrag = 0.4f;      // 1/s, of spray
    float rise = 0.25f;        // m/s, of bubbles in water at rest (a few millimetres large)
    Vec3 wind;                 // m/s
};

class Spray {
public:
    SprayParams params;
    DVec3 origin;
    explicit Spray(int maxPoints = 4000, uint32_t seed = 1);
    // After matter.step() and water.step(); each may be missing. With a world, spray ends where it hits something.
    void step(float dt, const ParticleMatter* matter, const WaterSurface* water = nullptr, const World* world = nullptr);
    void add(const DVec3& position, Vec3 velocity, float size, float life);
    void clear() { points_.clear(); }
    const std::vector<SprayPoint>& points() const { return points_; }
    size_t memoryBytes() const { return sizeof *this + points_.capacity() * sizeof(SprayPoint); }
    uint64_t stateHash() const;
    void registerProperties(PropertyRegistry& reg, const std::string& prefix);

private:
    std::vector<SprayPoint> points_;
    int most_;
    uint64_t seed_, made_ = 0;
};

// Water changes hands between a lake and particles, counted in whole units of the lake, so nothing gets lost:
//   water.volumeUnits() + particleUnits() * particles of that matter + bank()
// changes only by sources and drains, and by what flies out of both worlds (ParticleStats::lost, inflowUnits()).
class WaterExchange {
public:
    WaterExchange(WaterSurface& water, ParticleMatter& particles, int matter);
    // Call before the two step. Particles that dived under the surface join the lake with their momentum (a jet
    // makes waves); big drops of the lake become particles, small ones stay drops.
    void step(float dt);
    // Lake water around (x, z) becomes particles at `at`: a bucket, a pump, a waterfall over an edge. Returns how many.
    int lift(double x, double z, int count, const DVec3& at, Vec3 velocity);
    int64_t particleUnits() const { return each_; }  // of the lake, in one particle
    int64_t bank() const { return bank_; }           // on its way
    int joined() const { return joined_; }           // in the last step
    int thrown() const { return thrown_; }

private:
    WaterSurface& water_;
    ParticleMatter& particles_;
    int matter_;
    int64_t each_ = 1, bank_ = 0;
    int joined_ = 0, thrown_ = 0;
    std::vector<SprayDrop> drops_;
    std::vector<int> gone_;
};

}  // namespace d3::phys::dim3
