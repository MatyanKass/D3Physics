// D3 Physics 3D: lakes, rivers and seas.
//
// WaterSurface is water as a height field: one depth and one depth-averaged horizontal velocity per
// cell. Two ideas make it more than the usual shallow-water toy:
//
//   * Waves of the right speed at any depth. The pressure is passed through a small image pyramid whose
//     weights are fitted to omega^2 = g k tanh(k h) (Airy), so short waves on deep water disperse: a
//     stone makes rings, a boat a wake. Phase speeds are within 3% from 8 cells wavelength on; waves of
//     4 cells run up to 12% too fast. It costs about a quarter of the flow step, and it removes the time
//     step limit of deep water: one step per frame is enough.
//     In shallow water the filter is the identity: flows, dam breaks, bores and run-up are those of the
//     shallow-water equations (staggered momentum-conserving upwind scheme after Stelling & Duinmeijer
//     2003, https://doi.org/10.1002/fld.537).
//   * Exact mass. Depths are whole numbers of 2^-20 m and what leaves one cell enters its neighbour, so
//     volumeUnits() is constant to the last unit, and still water over any ground stays exactly still.
//
// Bodies of a World float (exact submerged volume of balls, boxes, capsules and hulls against the local
// water plane), are braked, carried and slammed; the water gets the displaced volume and the momentum
// back. A shape that can touch nothing (filter category 0 and mask 0) is a weight inside the body, the mass block
// of a car for example: it displaces no water. A body that falls in digs a cavity, sends out a ring, the cavity falls shut and throws up a jet
// (Worthington jet) of drops, which carry real water and give it back where they land.
//
// Far away there is no grid: with edge = Sea an endless sea of analytic waves (Ocean) continues the
// simulated patch, and moveTo() carries the patch along with the player.
//
// Limits, honestly: one surface height per cell, so no overturning breakers, no tunnels, no waterfalls
// with air behind them (use particles there); currents are depth averages; a wave shorter than 2 cells
// does not exist; heights within +-1900 m of `origin`; depth beyond 120 cells counts as 120. The filter does
// not know about land: two basins closer than their own size feel a little of each other's swell. Without any
// damping waves of centimetres grow by about 0.3% per second; the default damping is several times that.
// Floating things rock and lift with every wave but surge too little in short waves on deep water. Forces on
// a body belong before water.step(): thrust given later is shared with the carried water one step late.
//
// Units: SI. Y is up. Same input, same bits, on every CPU and with any number of threads.
#pragma once

#include <array>
#include <cstdint>
#include <functional>
#include <memory>
#include <vector>

#include "d3/core/registry.h"
#include "d3/physics/d3/geometry.h"
#include "d3/physics/d3/math3.h"

namespace d3 { class Jobs; }

namespace d3::phys::dim3 {

class World;
struct LiquidMesh;

// ---------------------------------------------------------------- the sea far away

// Trochoidal (Gerstner) waves: every point of the calm surface runs in a circle. Pure function of
// place and time, so graphics can evaluate the same list on the GPU.
struct OceanWave {
    float amplitude = 0;     // m
    float k = 1;             // rad/m
    float omega = 0;         // rad/s, from the dispersion relation
    float dirX = 1, dirZ = 0;
    float phase = 0;         // rad
};
struct Ocean {
    std::vector<OceanWave> waves;
    float depth = 100;       // m
    float gravity = 9.81f;
    float choppiness = 1;    // 1: full trochoids, 0: plain sines
    // Adds a wave; omega follows from omega^2 = g k tanh(k depth).
    void add(float amplitude, float wavelength, float directionRad, float phase = 0);
    // A wind sea after Pierson & Moskowitz (1964): significant height about 0.021 U^2 m for a wind of
    // U m/s, cut into `count` waves around `directionRad`. longest: no wave longer than this, m.
    static Ocean wind(float speed, float directionRad, int count = 12, uint32_t seed = 1, float depth = 100, float longest = 1e9f);
    // Where the point (x, z) of the calm sea is now, relative to its place on it.
    Vec3 displacement(double x, double z, double t) const;
    // Height at a fixed place (the horizontal motion is inverted, three rounds).
    float height(double x, double z, double t) const { return height(x, z, t, 0, 1e30f); }
    // Only waves with length in [from, to).
    float height(double x, double z, double t, float from, float to) const;
    Vec3 velocity(double x, double z, double t, float below) const;  // of the water, `below` m under the surface
    float significantHeight() const;                                 // 4 * standard deviation
};

// ---------------------------------------------------------------- the simulated water

struct WaterDesc {
    DVec3 origin;                 // the middle of the grid; heights count from origin.y
    int nx = 256, nz = 256;       // cells, rounded up to multiples of 16
    float cell = 0.5f;            // m
    enum Edge : uint8_t { Wall, Sea } edge = Wall;  // Sea: the calm level and the ocean waves go on outside
    float seaLevel = 0;           // m above origin.y; edge = Sea only
    int maxDrops = 2000;          // spray in the air
};

struct WaterParams {
    float gravity = 9.81f;        // m/s^2
    float density = 1000.0f;      // kg/m^3
    float bedFriction = 0.004f;   // quadratic: tau = this * rho * v^2
    float damping = 0.04f;        // 1/s, of all motion (waves in a pool die within a minute or two); a Sea starts with 0.005
    float quality = 1.0f;         // 0..1; < 0.5: the grid steps every second call; < 0.2: also no dispersion
    int maxSubsteps = 4;          // only fast shallow flow needs more than one
    bool dispersion = true;
    float calmFlow = 2e-4f;       // m^2/s: tiles with less flow than this fall asleep
    // bodies
    bool pushWater = true;        // bodies make waves
    // The water a moving body displaces has to get from its bow to its stern. 0: most of it goes there at once, quiet and cheap
    // for rafts and floating things. 1: near the surface and in fast motion it goes round as a bow wave and leaves a trough,
    // as round a body held in a stream; more drag, too.
    float bowWave = 0;
    float formDrag = 1.0f;        // share of the textbook drag
    float skinFriction = 0.004f;
    float addedMass = 1.0f;       // share of the textbook added mass
    // splashes
    bool splashes = true;
    float jetSpeed = 3.0f;        // tip speed / speed of the closing cavity wall; 2.5 .. 3.5 measured, Gekle & Gordillo 2010
    float jetEnergy = 0.3f;       // share of the energy of the cavity that ends in the jet (tuned)
    float crown = 1.0f;           // amount of water in the first splash (tuned)
    float dropDrag = 0.45f;       // drag coefficient of drops in air
    // Drops that live: they collide with the shapes of bodies (no bounce, they slide, run off and push), hold together, part
    // and merge, break up in the wind, bring their momentum to the water they fall into, and end as mist. Off: drops fly
    // through everything and only their volume arrives. The ground is that of the grid: height fields count outside of it only.
    bool livingSpray = false;
    float dropWallDrag = 0.02f;   // quadratic friction of water that runs over a body: tau = this * rho * v^2 (tuned)
    float dropCohesion = 2.0f;    // m/s^2 at most, between neighbours just out of touch (tuned; stronger than surface tension)
    float dropBreakup = 1.0f;     // 0: never; 1: as fast as measured, Pilch & Erdman 1987 (Weber number above 12)
    float landingBlow = 0.5f;     // share of the fall of a drop that is a blow on the surface, the rest is lost in eddies (tuned)
    // Breaking waves. A height field cannot turn over: where the surface is steeper than this between two cells the surplus
    // slides down the front, and where the crest is fast a part of it is thrown forward (crests()). Off: costs nothing.
    bool breaking = false;
    float breakSlope = 0.58f;     // 30 degrees, the steepest a wave stands: Stokes' limit for steady waves
    float crestThrow = 0.3f;      // share of the surplus of a fast crest that is thrown (tuned); none at a hull at rest
    float bowSpray = 0;           // share of the power of its drag with which a fast body throws water up before it, at most; 0.05 .. 0.3, off
    // Air in the water, foam on it and wet ground, for pictures: the flow does not feel them. Off: costs nothing.
    bool air = false;
    float airShare = 0.25f;       // of the energy lost in a breaking front that drags bubbles down (tuned). Bores in cells of 0.125 m make
                                  // 12 .. 20 % less air than that; a hull at rest in the water makes none
    float bubbleSpeed = 0.27f;    // m/s, rise of bubbles of 2.5 .. 4 mm: 0.25 .. 0.29 measured, Anguelova & Huq 2017
    float fineBubbles = 0.15f;    // the thin rest of a cloud rises with this share of bubbleSpeed
    float foamLife = 0.8f;        // s, closed foam falls apart into bubbles
    float bubbleLife = 5.0f;      // s, of these: fresh water 1 .. 3, sea water 5 .. 15
    float dryingTime = 60.0f;     // s, of ground that was under water
};

struct WaterSample {
    bool wet = false;
    double surface = 0;           // world height of the water; of the ground if dry
    float depth = 0;              // m
    Vec3 normal{0, 1, 0};
    Vec3 velocity;                // m/s, current (depth average)
};

struct SprayDrop {
    DVec3 position;
    Vec3 velocity;
    int32_t units = 0;            // volume, in WaterSurface::unitVolume()
    float radius = 0;             // m, of a ball with that volume; of mist: of its droplets
    // The rest is kept by livingSpray and needs no value when a drop is added.
    float air = 0;                // 0..1, white by bubbles; may be given at birth
    float age = 0;                // s
    float crowd = 0;              // 0 alone .. 1 inside a sheet or blob
    float held = 0;               // s it has been resting on a body
    float strain = 0;             // 1: the wind has torn it
    bool mist = false;            // a puff of fine droplets: gives its water back when it is gone
    // A piece of a sheet, if span > 0: a flat parallelogram: `wide` to both sides of the position, and from there on by twice
    // `along`, to the piece thrown before it. It thins as it opens and ends as a handful of drops.
    float span = 0;               // s, half the time between it and the next piece of its row
    Vec3 wide;                    // m
    Vec3 along;                   // m, half the way to the piece thrown before it
    Vec3 source;                  // m/s, of the edge that threw it
    Vec3 stretch;                 // m/s, growth of `along`: an edge that slows down throws every piece slower than the last
    Vec3 open;                    // m/s, growth of `wide`: its neighbours in the row fly another way
    float torn = 0;               // 0 whole .. 1 drops
    bool pours = false;           // a curtain out of a gap (VesselGap): smooth water that its tension draws into strands before it is torn
    float grain[3] = {0, 0, 0};   // m, where it is in its sheet: along the edge, along the flight, and half its length there: for pictures
    // What a torn sheet leaves, if fine > 0: a cloud of droplets that fly together and drift apart.
    float fine = 0;               // m, radius of its droplets: these feel the air, not the ball of `radius`
    float spread = 0;             // m, radius of the cloud, and of mist
    float loose = 0;              // m/s, growth of `spread`
    // The nearest solid that it reaches with its drawn size, set by settleDrops: it must not be drawn beyond that wall.
    Vec3 wall;                    // points away from the solid; zero: none is near
    float gap = 0;                // m, from `position` to the wall
    float face = 0;               // m, the wall reaches no further than this to the sides
    bool near = true;             // a solid may be near
};

// Where a drop fell into the water, for pictures: rings on it. The newest are kept for half a second, no more than 192.
struct DropRing {
    DVec3 position;               // on the water
    float size = 0;               // m, radius of what fell
    float age = 0;                // s
};
// Water that left a breaking crest in this step, one per 4 x 4 cells. It is counted in volumeUnits() until somebody takes it.
struct CrestEvent {
    DVec3 position;               // middle of what was thrown, on the surface
    Vec3 velocity;                // m/s, horizontal; energy: no more than the water had and lost by falling down the front
    int32_t units = 0;            // volume, in WaterSurface::unitVolume()
    float width = 0;              // m along the crest
};
// What of the moving bodies stands in one column of the grid, last step. A cell under two bodies appears once, with both.
struct HullCell {
    int32_t i = 0, j = 0;
    float bottom = 0, top = 0;    // m above origin.y
    float share = 0;              // 0..1 of the area of the cell
    Vec3 velocity;                // m/s of the body there
    int32_t body = -1;            // the one that covers most
};
// A body that fell in: made by the first touch, over when its jet has left or nothing came of it.
struct SplashEvent {
    DVec3 position;
    float speed = 0;              // m/s, of the impact
    float size = 0;               // m, sqrt of the area that hit
    float cavityDepth = 0, cavityVolume = 0;  // m, m^3: the largest so far
    float jetSpeed = 0, jetVolume = 0;        // m/s of the tip, m^3; 0 until it is thrown
    int body = -1;
    int32_t age = 0;              // steps
    bool thrown = false;
    Vec3 slide;                   // m/s, horizontal, of the body when it hit; only with livingSpray
    float level = 0;              // of the calm water, above origin.y
    float crown = 0;              // m^3 that its crown throws in all; only with livingSpray, whose crown grows over some steps
    int32_t rows = 0, around = 0; // steps it grows, pieces around the body
};

// ---------------------------------------------------------------- vessels

// A hollow of a body that keeps water of its own: the bed of a pickup, a boat, a bucket, a cabin. Empty it displaces the water
// around like a solid part, and the water in it is weight: so it floats, takes in water over a rim that the lake or a wave
// stands above, through leaks and from drops, sinks deeper, spills when it tilts, and swashes to and fro.
//
// The water of an open vessel is a field of kCells x kCells columns that goes with the body: shallow water equations over its
// floor, driven by gravity and by the acceleration and the turning of the body. It swashes, piles up at a wall, runs over the
// rim where it stands high, leaves a film and dry places on the floor, and comes to rest. The push of each axis is brought down
// by tanh(k h) / (k h) of the first wave of the box, so that this one has the right period 2 pi / sqrt(g k tanh(k h)) in deep water, too.
//
// Limits, honestly: a wave cannot curl over, and water does not fly: thrown up by a bump it stays a column. A body that lies on
// its side or its roof (more than about 72 degrees to the pull that its water feels) has one plane for a surface, as an enclosed
// vessel always has. No air is caught under a vessel turned over. Solid parts inside of the hollow that `blocks` does not tell of
// count twice until it is full. Rain on the grid does not fall into it.
struct VesselLeak {
    Vec3 at;                      // m, in the body frame
    float area = 0;               // m^2; the flow is 0.6 area sqrt(2 g head), Torricelli with a sharp edge
    float width = 0;              // m, of a level slit, for the picture of what runs out; 0: a hole
};
// A gap between two parts, as it runs: under a tailgate, up its sides, round a door, a seam of the floor. Each piece of the line
// lets through by the water over that piece alone, 0.6 wide sqrt(2 g head) per metre, out and in: in a car that leans only
// the wet part of the line runs, and up a side it runs to the level of the water.
struct VesselGap {
    Vec3 a, b;                    // m, the ends of the line in the body frame, on the outside of the wall: the water starts there
    float wide = 0;               // m; 0: none
    Vec3 out;                     // which way the water leaves, body frame; 0: through the nearest wall
};
struct VesselBlock {              // a solid part of the body that stands on the floor of the hollow: a wheel box, a bench
    float x = 0, z = 0;           // m, its middle, from the middle of the hollow
    float halfX = 0, halfZ = 0;   // m
    float high = 0;               // m above the floor; 0: none
};
struct VesselDef {
    int body = -1;
    Vec3 centre, half{0.5f, 0.5f, 0.5f};  // m, of the hollow in the body frame; its y is up
    float floorX = 1, floorZ = 1; // how wide it is at the floor against the top, 0.05 .. 1: a boat, a bucket
    // Height of the wall above the floor on the sides -x, +x, -z, +z, m. Negative: as high as the hollow. Higher than the
    // hollow: closed, the wall goes on up.
    float rim[4] = {-1, -1, -1, -1};
    // The solid shapes of the body fill this place already, as a cabin inside a hull: then it displaces nothing more and has no rim.
    bool enclosed = false;
    float baffled = 0;            // enclosed: 0 .. 1 of critical damping that seats or boards in it give the slosh
    static constexpr int kLeaks = 4, kBlocks = 4, kGaps = 10;
    VesselLeak leaks[kLeaks];
    VesselGap gaps[kGaps];
    VesselBlock blocks[kBlocks];  // only of open vessels
};
struct Vessel {
    VesselDef def;
    bool alive = false;           // false: removed, or its body is gone; the number is given to the next one
    // An open vessel whose body is in the box of a LiquidZone. Its water goes on as everywhere: weight, swash, over the rim
    // and out of leaks. But what comes in over the rim is the liquid that gets there: to the liquid the vessel is solid up to
    // its lowest rim, and takes what touches that until it is full. Enclosed vessels are never held.
    bool held = false;
    int64_t units = 0;            // water in it, in WaterSurface::unitVolume()
    float volume = 0, capacity = 0;  // m^3
    DVec3 centre;                 // of the hollow, in the world, as of the last step
    Quat rotation;
    DVec3 surface;                // a point of its water plane; of an open vessel: of the plane that fits its water best ...
    Vec3 normal{0, 1, 0};         // ... and the normal of it
    float foam = 0;               // 0..1, for pictures: water that has just fallen in
    Vec3 force, torque;           // of its water on the body in the last step, N and N*m about the centre of mass
    // The columns of an open vessel, i + kCells * j, i along x and j along z of the body, from its low corner. Empty if enclosed.
    static constexpr int kCells = 16;
    std::vector<float> floor;     // m above the floor of the hollow: its blocks, and the slope of its walls
    std::vector<float> deep;      // m of water
    std::vector<float> stir;      // 0..1, white by air: where it breaks or something fell in
    std::vector<float> damp;      // 0..1, wet floor: 1 under water, then it dries
};

struct WaterStats {
    int tiles = 0, awakeTiles = 0, substeps = 0;
    int bodies = 0, drops = 0;
    float maxSpeed = 0;           // m/s
    float msBodies = 0, msFlow = 0, msSpray = 0, msTotal = 0;
    // The same time in finer parts, see waterPartName: which of them made a step a long one.
    static constexpr int kParts = 13;
    std::array<float, kParts> msPart{};
};
const char* waterPartName(int part);   // "" outside 0..WaterStats::kParts - 1

class WaterSurface {
public:
    WaterParams params;
    Ocean ocean;                  // edge = Sea: the waves outside; the long ones run into the grid

    explicit WaterSurface(const WaterDesc& desc = {});
    ~WaterSurface();
    WaterSurface(const WaterSurface&);             // a snapshot
    WaterSurface& operator=(const WaterSurface&);
    WaterSurface(WaterSurface&&) noexcept;
    WaterSurface& operator=(WaterSurface&&) noexcept;

    void setJobs(Jobs* jobs);
    const WaterDesc& desc() const;

    // Call before world.step(dt): it leaves the forces of the water in the bodies.
    void step(float dt, World* world = nullptr);
    // Call after world.step(dt), when the bodies are where they will be drawn (Simulation does): with livingSpray it puts drops out
    // of solids that moved onto them and finds the wall next to each. Without it drops lag one step behind moving bodies.
    void settleDrops(World& world, float dt);

    // ---- the ground. World heights in m. Water keeps its depth when the ground under it moves.
    // The function is kept and asked again when the grid moves (moveTo).
    void setGround(std::function<double(double x, double z)> height);
    void setGround(int i, int j, double worldHeight);                       // one cell
    // From the static bodies of a world (rays from above; nothing hit: `otherwise`). Bridges and ceilings above the calm
    // level are looked under (without water yet: all with 0.1 m of open space below). May be called again at any time:
    // where the ground stayed, nothing changes, and no water is lost.
    void setGroundFrom(const World& world, double top, double bottom, double otherwise);
    double ground(int i, int j) const;

    // ---- adding and taking water
    void fill(double worldLevel);                                           // every cell below it, up to it
    void fillLake(double x, double z, double worldLevel);                   // only what is connected to (x, z)
    float addWater(double x, double z, float cubicMetres);                  // to one cell; returns what was added or (negative) taken
    int64_t addUnits(double x, double z, int64_t units);                    // the same in whole units
    // A charge that goes off at the surface, or less than `radius` above or below: takes water out of the disc and throws it up as
    // a crown and a column, with no more than `energy` (J) in it. Waves are left to pressure(). Returns cubic metres thrown.
    float blast(const DVec3& at, float radius, float energy);
    // Springs, pumps, rain and drains: cubic metres per second over a disc. Drains (negative) take what is there.
    int addSource(const DVec3& centre, float radius, float rate);
    void setSourceRate(int source, float rate);
    void push(double x, double z, float radius, Vec3 velocityChange);       // stir: adds a horizontal velocity
    void pressure(double x, double z, float radius, float pascal);          // on the surface, during the next step: wind gusts, blasts, hovercraft
    // A wheel for the next dt seconds, for vehicles whose wheels are no bodies: it stirs the water, throws drops from its
    // tread and to both sides, and tears in air (params.air). hub, velocity: of its middle; axle: unit, to the left when it
    // rolls ahead; spin: rad/s, ahead positive. Returns the force of the water on it, N, at the hub, with
    // the lift of the air in its tyre (0.6 of its cylinder); the level does not rise by it. Coefficients of drag and spray are tuned by eye. torque: N*m about the axle, ahead
    // positive, by which the water turns the wheel. The car gets it too, and the engine has to work against it
    // (VehicleInput::wading): without that a spinning wheel would push for nothing.
    Vec3 addWheel(const DVec3& hub, Vec3 axle, float radius, float width, float spin, Vec3 velocity, float dt, float* torque = nullptr);
    void clear();                                                           // no water, no motion

    // Moves the grid so that its middle is near the point (whole tiles only, origin.y stays). What leaves
    // is forgotten (it counts as outflow), what enters is calm water at sea level (edge = Sea) or dry ground.
    void moveTo(double x, double z);
    DVec3 centre() const;                                                   // where the middle is now

    // ---- reading
    WaterSample sample(double x, double z) const;                           // anywhere, also far outside
    int nx() const;
    int nz() const;
    float cell() const;
    // Heights above origin.y of what is seen: water, or the ground where dry; nx * nz, row z first. The surface runs
    // through floating bodies at their waterline and closes over sunken ones; the hole a fast body tears stays open.
    void copyHeights(std::vector<float>& out) const;
    float depth(int i, int j) const;
    Vec3 velocity(int i, int j) const;                                      // cell average
    bool tileAwake(int tx, int tz) const;
    double time() const;
    void copyFlow(std::vector<float>& out) const;                           // 4 per cell: height as above, from there to the ground, velocity x and z

    // ---- air, foam, wet ground; all 0 unless params.air. Bubbles are born where a front breaks (its velocity jumps by more
    // than 0.3 sqrt(g h)), where bodies tear the surface and drops land; they go with the flow and rise. What comes
    // up covers the surface. One value per cell: a cloud has no layers, and there is no foam finer than a cell.
    float air(int i, int j) const;                                          // m^3 of bubbles under a square metre
    float foam(int i, int j) const;                                         // 0..1, cover
    float wetness(int i, int j) const;                                      // 1 under water, 0 dry again
    void copyLook(std::vector<float>& out) const;                           // 3 per cell: air, foam, wetness
    void addAir(double x, double z, float radius, float cubicMetres);       // a screw, a hose; as much as the water can hold
    struct AirBalance { int64_t born = 0, risen = 0, gone = 0, there = 0; double unit = 0; };  // unit: m^3
    AirBalance airBalance() const;                                          // born = risen + gone (left with moveTo or clear) + there

    // For a picture every step, without a copy between: nx * nz cells of 4 floats as copyFlow() makes them, and of 4 bytes
    // (air: 255 sqrt(4 m^3/m^2), foam and wetness: * 255, 0). Threads may share the rows j0..j1; when all rows are
    // done, flowBodies() once.
    void flowRows(float* out, int j0, int j1) const;
    void flowBodies(float* out) const;
    void lookRows(uint8_t* out, int j0, int j1) const;

    // ---- drops
    const std::vector<SprayDrop>& drops() const;
    // Hands the drops over (to ParticleMatter, say). Whoever takes them must bring the units back with
    // addUnits, or the balance will miss them.
    void takeDrops(std::vector<SprayDrop>& out);
    void addDrop(const SprayDrop& drop);                                    // takes no water from the grid
    // Crests that broke in the last step (params.breaking). Not taken, they become drops at the start of the next one; whoever
    // takes them must bring the units back with addUnits or addDrop, as with takeDrops.
    const std::vector<DropRing>& rings() const;       // of livingSpray; not part of stateHash()
    const std::vector<CrestEvent>& crests() const;
    void takeCrests(std::vector<CrestEvent>& out);
    const std::vector<HullCell>& hulls() const;                             // only bodies in or just above the water
    const std::vector<SplashEvent>& splashes() const;                       // going on now
    // What a body feels: N and N*m about its centre of mass, last step. Zero if it was not in the water.
    struct BodyWater { float submerged = 0; float volume = 0; Vec3 force, torque; Vec3 buoyancy; float level = 0; bool found = false; };
    BodyWater bodyWater(int body) const;

    // ---- vessels. Their water counts in volumeUnits().
    int addVessel(const VesselDef& def);                                    // its number; -1: no such body, or no hollow
    void removeVessel(int vessel);                                          // its water goes where it stands
    const std::vector<Vessel>& vessels() const;
    // Whole units into or out of it from outside, booked as addUnits() does. Returns what fitted or was there.
    int64_t giveVessel(int vessel, int64_t units);
    int64_t takeVessel(int vessel, int64_t units);
    // The water of this one open vessel as a real liquid (see Liquid): a wave in it overturns, it climbs the walls and pours
    // over the rim, in any position of the body. Particles of 2.5 to 5 cm, about 1 ms a step for a pickup's bed half full on a
    // PC core. Water shallower than 3 cm and tapered hollows stay columns, and so does all of it below quality 0.5. -1: none.
    void setLiquidVessel(int vessel);
    int liquidVessel() const;
    bool liquidVesselOn() const;                                            // it is particles now
    // Its surface, from the middle of the hollow in the axes of the body, m; false: it is columns now, draw those.
    bool liquidVesselSurface(LiquidMesh& out);

    // ---- the balance
    double unitVolume() const;                                              // m^3 of one unit: cell^2 / 2^20
    int64_t volumeUnits() const;                                            // grid + drops + crests + vessels
    int64_t inflowUnits() const;                                            // everything ever added minus taken: volumeUnits() - inflowUnits() is constant
    double volume() const { return double(volumeUnits()) * unitVolume(); }
    double kineticEnergy() const;                                           // J, of the depth-averaged flow
    double potentialEnergy(double worldLevel) const;                        // J, against water calm at that level
    Vec3 momentum() const;                                                  // N*s, horizontal, grid only
    const WaterStats& stats() const;
    size_t memoryBytes() const;
    uint64_t stateHash() const;
    void registerProperties(PropertyRegistry& reg, const std::string& prefix);

    struct Data;
    Data& data() { return *d_; }
    const Data& data() const { return *d_; }

private:
    std::unique_ptr<Data> d_;
};

// ---------------------------------------------------------------- geometry of floating

// The part of a convex solid below the plane dot(n, x) = d (n: unit vector out of the water).
struct Submerged {
    float volume = 0;        // m^3
    Vec3 center;             // of that volume
    float waterline = 0;     // m^2, the area cut by the plane
};
// Exact for hulls, boxes and balls; capsules by quadrature, within 0.1%. `at` places the solid.
Submerged submergedHull(const HullView& hull, const Transform& at, Vec3 n, float d);
Submerged submergedSphere(Vec3 centre, float radius, Vec3 n, float d);
Submerged submergedCapsule(float halfHeight, float radius, const Transform& at, Vec3 n, float d);  // along its Y

// ---------------------------------------------------------------- boats

// Engine and rudder of a boat. The hull itself is any body in the world: WaterSurface makes it float.
struct BoatDef {
    int body = -1;
    Vec3 propeller{0, -0.3f, -2};  // in the body frame, m; the boat looks along +Z
    float maxThrust = 5000;        // N at rest
    float pitchSpeed = 20;         // m/s: speed at which the propeller stops pulling
    float rudderArea = 0.1f;       // m^2, just behind the propeller
    float maxRudder = 0.6f;        // rad
};
struct BoatState { float throttle = 0; float rudder = 0; bool propellerInWater = false; Vec3 thrust, rudderForce; };  // throttle, rudder: -1..1, yours to set
// Call before water.step(). The thrust also pushes the water back: a wake behind the screw.
void driveBoat(const BoatDef& def, BoatState& state, World& world, WaterSurface& water, float dt);

}  // namespace d3::phys::dim3
