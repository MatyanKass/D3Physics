// D3 Physics 3D: everything in one object. A Simulation owns a World and whatever else a game asks
// for, steps it in the right order, lets the parts act on each other, and can trade quality for speed.
//
//     Simulation sim;
//     sim.world.params.groundPlane = true;
//     sim.fracture().makeBreakable(wall, kFractureBrick);   // a part is made when it is first asked for
//     sim.beforeStep = [&](Simulation& s, float dt) { ... vehicles, characters ... };
//     each frame:  sim.update(secondsSinceLastFrame);   draw with sim.alpha()
//
// What the parts do to each other beyond what they do by themselves:
//   * fire shines: the strongest flames are lamps of the light, and light heats what the air module holds
//   * a wall that breaks opens the way for air and smoke
//   * explode() reaches bodies, cloth, walls, water and air
//
// A part that was never asked for costs nothing. Without `adaptive` the same input gives the same bits
// on every device; with it, see governor.h.
//
// Units: SI.
#pragma once
#include "d3/core/jobs.h"
#include "d3/core/registry.h"
#include "d3/physics/d3/environment.h"
#include "d3/physics/d3/flux.h"
#include "d3/physics/d3/fracture.h"
#include "d3/physics/d3/governor.h"
#include "d3/physics/d3/liquidzone3d.h"
#include "d3/physics/d3/particles3d.h"
#include "d3/physics/d3/soft.h"
#include "d3/physics/d3/spray3d.h"
#include "d3/physics/d3/water3d.h"
#include "d3/physics/d3/world.h"
#include <functional>
#include <memory>
#include <string>

namespace d3::phys::dim3 {

struct SimulationDef {
    int threads = 1;           ///< counts the calling one; 0: all cores. Does not change results
    float dt = 1.0f / 60;      ///< s, the fixed step of update()
    int maxStepsPerUpdate = 4; ///< a frame that took longer than this many steps slows the game down instead
    bool adaptive = false;     ///< the governor may lower the quality on slow devices
};

/// A box of real liquid in the water around a body, see liquidzone3d.h. It is there only where it can be: with water in the
/// box, with its mean level no more than 3/4 of `height` above the lowest ground there, and while the quality of the water is at least `quality`.
/// And not around a body more than a tenth longer than the box.
struct WaterZoneDef {
    int body = -1;             ///< the box follows it; -1, or a body that is gone: the box stays at x, z
    double x = 0, z = 0;       ///< m
    float sizeX = 5, height = 2.5f, sizeZ = 5;   ///< m
    float cell = 0.125f;       ///< m
    int every = 2;             ///< the liquid steps in every second step of the simulation, twice as far
    float travel = 6;          ///< cells a particle may fly before the liquid's step is split, see LiquidParams
    int maxSubsteps = 2;       ///< at most so many parts: more are finer in fast splashes, but each costs as much as a step
    float quality = 0.6f;      ///< share of full quality of the water below which the zone goes
    float fade = 0.4f;         ///< s in which its shape comes and goes
};

struct SimulationStats {
    int steps = 0;                                  ///< since the start
    std::array<float, std::size_t(kParts)> ms{};    ///< of the last step, per Part
    float msTotal = 0;
};

class Simulation {
public:
    World world;
    Governor governor;
    DVec3 viewer;                                   ///< where the player looks from: the light is best around it
    /// m, 0: off. For big worlds: bodies farther than this from the viewer stop in time until it comes back
    /// (World::setFocus; with several players leave this 0 and call that yourself).
    float focusRadius = 0;
    std::function<void(Simulation&, float dt)> beforeStep;   ///< drive vehicles, characters, ragdolls here

    explicit Simulation(const SimulationDef& def = {});
    ~Simulation();
    Simulation(const Simulation&) = delete;
    Simulation& operator=(const Simulation&) = delete;

    // ---- the parts. The first call makes one (with `desc` where there is one), later calls return it.
    Fracture& fracture();
    SoftWorld& soft();
    WaterSurface& water(const WaterDesc& desc = {});
    ParticleMatter& particles(const ParticleDesc& desc = {});
    Spray& spray(int maxPoints = 4000);
    Environment& air(const EnvParams& params = {});
    Flux& light();                                  ///< 32 cells, 2 levels: about 6 MB. More: change params before the first step
    bool has(Part part) const;
    void remove(Part part);                         ///< frees its memory

    /// The water gets a zone of real liquid; replaces the one there is. Needs water(). Off by default.
    void waterZone(const WaterZoneDef& def);
    /// The water stays where it is. `fade`: its shape goes first, in WaterZoneDef::fade s; until then it is still wanted.
    void removeWaterZone(bool fade = false);
    const WaterZoneDef* waterZoneWanted() const;    ///< null: none was asked for
    LiquidZone* liquid();                           ///< null while there is none, which may change in every step
    const LiquidZone* liquid() const;
    /// 0..1, for VehicleInput::afloat: the share of the body under the water's surface. Liquid particles know only their push:
    /// in a zone it is a fifth of the share of its weight they carry (a car floats with about a fifth of it under water).
    float afloat(int body) const;

    // ---- time
    void step(float dt);
    /// Runs as many fixed steps as `seconds` of real time ask for; returns how many.
    int update(float seconds);
    float alpha() const { return alpha_; }          ///< 0..1: how far the picture is between the last two steps

    /// A charge of so many joules (4.6e6: 1 kg of TNT) goes off in open air. Pushes, cracks, blows, burns.
    /// With air() the push follows the Sadovsky formulas; without it, a simpler one of about that size.
    void explode(const DVec3& center, double joules);

    /// A copy that goes its own way: for rollback, saves, or asking "what if". Without light (it keeps no
    /// history that matters) and without beforeStep.
    std::unique_ptr<Simulation> clone() const;

    const SimulationStats& stats() const { return stats_; }
    std::size_t memoryBytes() const;
    uint64_t stateHash() const;                     ///< world and parts, not the light
    void registerProperties(PropertyRegistry& reg, const std::string& prefix);

private:
    struct Parts;
    void makeRadiant();
    void applyQuality();
    void shineFires();
    void stepWater(float dt);
    SimulationDef def_;
    std::unique_ptr<Jobs> jobs_;
    std::unique_ptr<Parts> p_;
    SimulationStats stats_;
    float debt_ = 0, alpha_ = 0;
    bool focused_ = false;
};

}  // namespace d3::phys::dim3
