// D3 Physics 3D: air, heat, gases, smoke, fire and chemistry.
//
// The world is empty of air until something happens. A burning crate, a gas leak, a fan or an
// explosion wakes bricks of 8 x 8 x 8 cells around it; they multiply where the disturbance goes and
// vanish when the air is ordinary again. Everywhere else the wind is a formula (windAt) that costs
// nothing: gusts, shelter behind obstacles, the slipstream of a car.
//
// What a cell knows: the air velocity on its faces, moles of every gas, internal energy. Pressure
// is not a trick here: p = n R T / V, and the solver finds the flow that brings it back to that of
// the surroundings within the step. So hot gas expands, a sealed room builds up pressure, slow
// burning makes a draught and fast burning a blast, all from one law.
//   Method: implicit pressure as in N. Kwatra et al., "A method for avoiding the acoustic time step
//   restriction in compressible flow", 2009, https://doi.org/10.1016/j.jcp.2009.02.027 (solved by
//   multigrid inside the bricks); transport in flux form with a limiter, so what leaves one cell
//   enters the next one.
//
// Exactness. Gas is counted in whole quanta of 2^-15 mol/m^3; transport and reactions move whole
// quanta, so atoms are conserved to the last one. Energy moves in equal and opposite pairs and drifts only by float rounding.
// What crosses the open border of the grid is written into totals().
//
// Honest limits
//   * Inertia is that of ordinary air everywhere; a hot bubble gets the lift that gives it the right
//     acceleration of a sphere instead. Sound waves are damped, not propagated.
//   * So the pressure in a vessel that a hot jet leaves through a small hole is an order of magnitude and
//     not a value: fine ticks give 1/2 rho v^2 with the density of ordinary air, five times too much for
//     gas of 1700 K, and ticks of 1/60 s damp the jet and give a tenth to a half of that.
//   * Kinetic energy is not part of the energy balance. Air moves at most a few cells per tick
//     (maxSubsteps); a faster flow is throttled, not wrong in mass or energy.
//   * One step() does a bounded amount of work, counted and not timed (workPerStep), so a blast costs
//     accuracy and not frames. In this order: a tick is spread over 2 or 4 steps; gases below 2 % are
//     carried at first order; fewer sub-steps; the grid runs in slow motion (down to a quarter,
//     stats().pace); all speeds are cut by one factor (stats().throttled); the grid stops growing.
//     Mass, atoms and energy stay exact. 160 m^3 of 6 % methane lit all at once: with quality 1 the
//     fireball has half the volume after 0.25 s that it has without the limit, 0.9 of it after 1 s, and
//     then rises too slowly. A flame front in cells of 1/8 m may be a third too slow. For a study
//     rather than a game set workPerStep = 1e9.
//   * Air slower than 1 cm/s that is within 2 % of the wake limits, with neighbours like it, stands still.
//   * The flame is thinner than a cell. The simplified model decides from oxygen, fuel and
//     temperature whether a cell burns; how fast a flame crosses a mixed cloud is a table value, and
//     at most one cell per tick. A pilot flame once lit in a cloud too lean to burn keeps eating
//     what drifts through it.
//   * The kinetic mode works with the mean temperature of a cell: it is right for mixed gas (a cloud,
//     self-ignition, an engine). A burner or a pool needs ignite(), and only the cells with a pilot
//     flame and the hot ones above them burn.
//   * A fire less than about four cells wide mixes too well: its flame is shorter than a real one.
//   * In a tick of 1/60 s a mixed cell burns first and expands afterwards: a free cloud ends 7 %
//     below its flame temperature, 2 % with 1/240 s.
//   * The blast of explode() is a formula for open air with shelter behind walls, no reflections.
//   * Solids that conduct badly (wood) have a skin a few millimetres thick with its own temperature
//     and one mean temperature behind it; a char layer has no resistance of its own. Only the skin
//     reacts. Rust and drying need bricks with air: a sleeping world does not rust.
//   * Liquids do not flow here: a wet cell dries, a puddle of petrol burns off where it is.
//
// Same input, same bits, on x64, arm64 and WebAssembly and with any number of threads.
// Units: SI; temperatures in kelvin; amounts in moles.
#pragma once

#include <cstdint>
#include <memory>
#include <string>
#include <vector>

#include "d3/core/registry.h"
#include "d3/physics/chem.h"
#include "d3/physics/d3/math3.h"

namespace d3 { class Jobs; }

namespace d3::phys::dim3 {

class World;

struct EnvParams {
    // Fixed when the environment is made (0.05 .. 4 m): 0.25 suits rooms, 0.5 a street.
    float cellSize = 0.25f;

    // One number for the whole module: 1 = everything, 0 = a weak phone. It chooses the values that
    // are 0 below and the share of maxBricks in use (all at 1, a quarter at 0).
    float quality = 1.0f;
    int stepsPerTick = 0;       // the work of one tick is spread over this many step() calls: 1, 2 or 4
    float workPerStep = 0;      // most work of one step(), about microseconds on a 2 GHz core; 0 = 9000 * quality
    int pressureCycles = 0;     // multigrid cycles per tick
    int maxSubsteps = 0;        // of the transport, for fast air
    int maxBricks = 512;        // about 30 KB each with ordinary air, 45 KB in a fire

    Vec3 gravity{0, -9.81f, 0};
    float ambientTemperature = 293.15f;
    float ambientPressure = 101325.0f;
    float ambientOxygen = 0.2095f;  // share of the molecules; the rest is nitrogen
    float mixing = 0.01f;           // m^2/s, eddies smaller than a cell

    // The wind of the open world. Gusts travel with the wind.
    Vec3 wind;                      // m/s, 10 m above the ground
    float gust = 0.0f;              // share of the wind speed
    float gustLength = 30.0f;       // m
    float windProfile = 0.14f;      // power law of height; 0 = the same at any height
    float groundHeight = 0.0f;
    float shelterLength = 12.0f;    // m, how far upwind obstacles are looked for; 0 = no shelter

    // Fire
    bool kinetic = false;           // EXPERIMENTAL: Arrhenius rates instead of the simplified flame
    float criticalFlame = 1780.0f;  // K: a flame that cannot reach this goes out
    float radiantShare = 0.25f;     // of the heat of a flame leaves as light and radiant heat
    float smokeExtinction = 8700.0f;  // m^2 per kg of soot, NIST SP 1018 (FDS), +-1100

    // Coupling with a World
    bool pushBodies = true;         // wind and pressure act on bodies
    bool bodiesDragAir = true;      // and bodies on the air of the grid
    // Bodies feel the air by their shape: boxes and hulls by their faces (a thin one is a plate that lifts, stalls,
    // flutters and tumbles), balls with the drag crisis and the push of their spin, capsules. Times this; 0 = nothing.
    // Heavy slow things are left out, below 0.02 m/s^2. A Vehicle has its own numbers (AeroDef).
    float bodyDrag = 1.0f;
    bool solidsFromWorld = true;    // static bodies become walls of the grid

    // A brick wakes its neighbour when the air at their border differs by more than this
    float wakeTemperature = 2.0f;   // K
    float wakeSpeed = 1.5f;         // m/s
    float wakeShare = 0.002f;       // of foreign gas; soot counts 1000 times more
    float calmTime = 1.0f;          // s below those limits before a brick vanishes
};

// A wing, tail or rudder on a body: lift by the angle to the air up to the stall, then the forces of a flat plate; drag
// of the profile and induced drag. No influence of one wing on another, no ground effect, no compressible air.
struct WingDef {
    int body = -1;
    Vec3 position;                  // m, the quarter-chord point in the middle of the span, body frame
    Vec3 forward{0, 0, 1};          // where the nose of the profile points
    Vec3 up{0, 1, 0};               // lift at a positive angle, roughly square to `forward`
    float span = 2, chord = 0.5f;   // m
    float zeroLift = 0;             // rad, angle without lift: about -0.05 for a cambered profile, 0 for a flat tail
    float maxLift = 1.2f;           // lift coefficient at the stall
    float dragZero = 0.012f;        // drag coefficient without lift
    float efficiency = 0.85f;       // Oswald's; induced drag = CL^2 / (pi e span / chord)
};
// A parachute: only a drag at the end of its lines, no cloth. It fills over a set distance through the air.
struct ChuteDef {
    int body = -1;
    Vec3 position;                  // m, where the lines are fixed, body frame
    float diameter = 5;             // m, of the cloth laid flat
    float drag = 0.75f;             // coefficient on the flat area: 0.75..0.80 for a round flat canopy
    float fill = 8;                 // diameters flown until it is open
};

// What solids are made of. `parts`: substances of the chemistry and their share of the mass; the
// module finds by itself which reactions they take part in (wood chars, iron rusts) and adds room
// for the solid products. A material without parts only conducts heat and melts.
struct EnvMaterial {
    std::string name;
    float conductivity = 1.0f;      // W/(m*K)
    float density = 1000.0f;        // kg/m^3
    float heatCapacity = 1000.0f;   // J/(kg*K)
    float emissivity = 0.9f;
    float meltTemperature = 0;      // K, 0 = does not melt
    float latentHeat = 0;           // J/kg
    float liquidConductivity = 0, liquidHeatCapacity = 0;  // 0: as the solid
    struct Part { std::string substance; float share; };
    std::vector<Part> parts;
};
enum EnvBuiltin : uint8_t { kEnvStone = 1, kEnvSteel, kEnvGlass, kEnvWood, kEnvIce, kEnvPetrol, kEnvPropellant, kEnvThermic, kEnvCopper, kEnvIron };

// The air at a point: from the grid where there is one, else ordinary air and the wind.
struct AirSample {
    Vec3 velocity;
    float temperature = 0;     // K
    float overpressure = 0;    // Pa above the surroundings
    float density = 0;         // kg/m^3
    float oxygen = 0;          // share of the molecules
    float extinction = 0;      // 1/m, optical density of the smoke
    float flame = 0;           // W/m^3 released here
    bool inGrid = false, solid = false;
};

struct EnvEvent {
    enum Kind : uint8_t {
        Ignition,      // a brick starts to burn; strength: W
        Extinguished,  // and stops
        Crackle,       // a burst of gas in burning wood; strength 0..1
        Boom,          // sudden pressure; strength: Pa, energy: J
        Melted,        // a cell of solid has melted; material
        Consumed,      // a cell of solid burned away and is air now; material
        BodyIgnited, BodyMelted, BodyBurnedOut,  // body
    };
    Kind kind;
    DVec3 position;
    float strength = 0, energy = 0;
    int body = -1;
    uint8_t material = 0;
};

// Places that shine, for light, radiant heat and particles: one per burning or glowing brick.
struct EnvEmitter {
    DVec3 position;
    float power = 0;         // W, radiant
    float temperature = 0;   // K, mean over the emitting cells
    float radius = 0;        // m
};

struct EnvSource {
    DVec3 position;
    float radius = 0.3f;
    std::string gas;         // substance name or formula; empty = none
    float moles = 0;         // mol/s
    float temperature = 293.15f;  // of the gas
    float heat = 0;          // W
    Vec3 wind;               // m/s: the air inside the radius is driven to this velocity
    float windRate = 0;      // 1/s, how firmly; 0 = not at all
};

struct EnvBody {             // the heat of a body of the World
    uint8_t material = kEnvStone;
    float temperature = 293.15f;
    float thickness = 0;     // m, of the layer that takes part; 0 = all of it
};
struct EnvBodyState {
    bool bound = false, burning = false;
    float temperature = 0;
    float melted = 0;        // share
    float fuel = 0;          // share of the combustible mass that is left
};

struct EnvTotals {
    // Everything the environment holds plus what left it minus what came in: constant to the
    // accuracy promised above. By element, in moles of atoms, index as in chem::element().
    std::vector<double> atoms;
    double energy = 0;       // J, thermal and chemical, minus what was put in
    // The parts
    double gasEnergy = 0, solidEnergy = 0;  // J now inside
    double ventedEnergy = 0; // through the border and with vanished bricks
    double addedEnergy = 0;  // by sources, new bricks, absorbed radiation
    double radiatedEnergy = 0;
};

struct EnvStats {
    float work = 0;            // counted price of the dearest step() of this tick, see EnvParams::workPerStep
    int bricks = 0, solidBricks = 0, refused = 0;  // refused: the budget was full
    int reactingCells = 0, chemistrySteps = 0;
    int substeps = 0;
    float pace = 1;          // below 1: the air was too fast for the work allowed; the grid runs in slow motion
    float throttled = 1;     // below 1: all speeds were cut by this factor
    float maxSpeed = 0, maxTemperature = 0, maxOverpressure = 0;
    float heatRelease = 0;   // W
    float residual = 0;      // of the pressure equation, relative
    float msFlow = 0, msPressure = 0, msTransport = 0, msChemistry = 0, msSolids = 0, msWorld = 0, msTotal = 0;  // of the last tick
};

struct EnvBrickView {        // for graphics; pointers live until the next call that changes anything
    DVec3 origin;            // corner of the cell (0, 0, 0)
    const float* temperature = nullptr;  // 512 cells, x fastest, then y; K
    const float* soot = nullptr;         // mol/m^3; null = none. Extinction = soot * 0.012011 * smokeExtinction
    const float* heat = nullptr;         // W/m^3 of burning; null = none
    const float* velocity[3] = {};       // on the lower faces, m/s
};

class Environment {
public:
    EnvParams params;

    explicit Environment(const EnvParams& p = {}, const chem::Chemistry& chemistry = chem::Chemistry::extended());
    ~Environment();
    Environment(const Environment&);             // a snapshot
    Environment& operator=(const Environment&);
    Environment(Environment&&) noexcept;
    Environment& operator=(Environment&&) noexcept;

    void setJobs(Jobs* jobs);                    // owned by the caller; null = one thread
    // Call it before world.step(dt) with the same fixed dt: forces it puts on bodies act in that step.
    void step(float dt, World* world = nullptr);

    // ---- questions
    AirSample at(const DVec3& p) const;
    Vec3 windAt(const DVec3& p) const;           // the formula only: wind, gusts, slipstreams
    // The same behind obstacles: one ray upwind. Bodies get this by themselves.
    Vec3 windAt(const DVec3& p, const World& world, int ignoreBody = -2) const;
    float opticalDepth(const DVec3& from, const DVec3& to) const;  // through the smoke; light left = exp(-depth)
    double moles(const std::string& substance) const;              // in the air of the grid
    float solidTemperature(const DVec3& p) const;                  // 0 where there is no solid
    float surfaceTemperature(const DVec3& p) const;                // of the skin that touches the air
    float solidMelted(const DVec3& p) const;                       // share of the cell that is liquid
    double solidMoles(const DVec3& p, const std::string& substance) const;  // in this cell
    uint8_t solidAt(const DVec3& p) const;                         // material, 0 = air
    const chem::Chemistry& chemistry() const;

    // ---- things that happen
    // Air takes up to about 23000 K, the rest of the joules is dropped.
    void addHeat(const DVec3& p, float radius, double joules);
    // Returns false if the substance is unknown or not a gas.
    bool addGas(const DVec3& p, float radius, const std::string& substance, double moles, float temperature = 293.15f);
    void ignite(const DVec3& p, float radius);                     // a pilot flame: burns if it can
    void addWind(const DVec3& p, float radius, Vec3 velocity);     // a puff
    // Water from a hose or bucket: cools hot gas by turning into steam, the rest wets the solids.
    void spray(const DVec3& p, float radius, double kilograms);
    // A blast in open air: fire ball in the grid, and a wave that reaches bodies after the time sound
    // needs and pushes them with the impulse of the Sadovsky formulas. 4.6 MJ equal one kg of TNT.
    void explode(const DVec3& p, double joules);
    // Hydrogen and oxygen out of a wet cell or a water cell. Returns moles of hydrogen.
    double electrolyse(const DVec3& p, double coulombs, double volts);
    // A leaf: takes CO2 and steam from the air, gives oxygen, returns moles of sugar (C6H12O6) made.
    double photosynthesise(const DVec3& p, double lightJoules, double efficiency = 0.03);

    int addSource(const EnvSource& s);           // burner, leak, fan, heater
    void setSource(int id, const EnvSource& s);
    void removeSource(int id);

    // ---- solids. Boxes cover the cells whose centre is inside.
    int addMaterial(const EnvMaterial& m);       // returns the number, 0 on an error (unknown substance, bad value)
    const EnvMaterial* material(int number) const;
    void setSolid(const DVec3& lo, const DVec3& hi, uint8_t material, float temperature = 0);  // 0 = ambient; material 0 = air
    // Closes or opens the cell faces crossed by a thin box: walls, doors, vents. 0 = shut, 1 = open.
    int addDoor(const DVec3& lo, const DVec3& hi, float open);
    void setDoor(int id, float open);
    // Which material of ours a shape of the World with this material number is (default: stone).
    void mapMaterial(uint8_t worldMaterial, uint8_t envMaterial);
    void refreshSolids(const DVec3& lo, const DVec3& hi);  // static bodies there have changed
    // This region stays in the grid even when nothing happens (a room for a test, a level).
    void keepActive(const DVec3& lo, const DVec3& hi);

    // ---- heat of bodies
    void bindBody(int body, const EnvBody& b);
    void unbindBody(int body);
    EnvBodyState bodyState(int body) const;
    void heatBody(int body, double joules);

    // A moving thing that leaves a slipstream in windAt() for this step; bodies in motion are added
    // by step() themselves. dragArea: drag coefficient times frontal area, m^2.
    void addWake(const DVec3& p, Vec3 velocity, float dragArea);

    int addWing(const WingDef& w);                    // -1: bad numbers. Goes with its body.
    void setWing(int id, float zeroLift);             // a flap, an elevator: rad
    int addChute(const ChuteDef& c);                  // begins to open at once
    void removeAero(int id);                          // a wing or a chute
    Vec3 aeroForce(int id) const;                     // N, of the last step

    // Radiant heat falling on a surface point from outside (sun, the light module), W/m^2.
    // Without it, the emitters() of the grid heat what is near, without shadows.
    using RadiantFn = float (*)(void* user, const DVec3& p, Vec3 normal);
    void setRadiant(RadiantFn fn, void* user);

    // ---- what happened and what is there
    const std::vector<EnvEvent>& events() const;      // of the last step() call
    const std::vector<EnvEmitter>& emitters() const;  // of the last tick
    EnvTotals totals() const;
    const EnvStats& stats() const;
    int brickCount() const;                           // with moving air
    EnvBrickView brick(int index) const;
    size_t memoryBytes() const;
    uint64_t stateHash() const;
    void registerProperties(PropertyRegistry& reg, const std::string& prefix);

    struct Data;

private:
    std::unique_ptr<Data> d_;
};

// The drag of moving air on a body: F = 1/2 rho Cd A |v| v, v relative to the body, N.
inline Vec3 airDrag(Vec3 relativeWind, float airDensity, float dragArea) { return relativeWind * (0.5f * airDensity * dragArea * length(relativeWind)); }

}  // namespace d3::phys::dim3
