// D3 Physics 3D: what a WaterSurface is made of. Internal; the public side is d3/physics/d3/water3d.h.
//
// Staggered grid: depth h in the middle of a cell, u on its +x face, w on its +z face. Ground b and
// depth h are whole numbers of 2^-20 m relative to origin.y; velocities are floats.
//
// Work is done on tiles of 16 x 16 cells. A tile is awake while water flows in it; awake tiles and
// their neighbours are processed, everything else costs nothing. Neighbouring processed tiles of one
// row form a run, and a run is the unit of work for the threads.
//
// One step of the flow, three passes over the runs:
//   down      the rapid part of the surface height goes down an image pyramid
//   (coarse)  the pyramid is weighted and summed up again: this is the dispersion
//   velocity  advection, slope, friction; in place, old rows are kept in small buffers
//   depth     upwind fluxes in whole units, so nothing is lost
#pragma once

#include "water3d_six.h"
#include <vector>

#include "d3/core/jobs.h"
#include "d3/physics/d3/liquid3d.h"
#include "d3/physics/d3/water3d.h"

namespace d3::phys::dim3 {

constexpr int kTile = 16;
constexpr float kUnits = 1048576.0f;         // per metre
constexpr float kMetre = 1.0f / 1048576.0f;  // of one unit
constexpr int32_t kWall = 1900 * 1048576;
constexpr int kLevels = 8;
constexpr size_t kSplashes = 16;              // cavities at a time
// Limits of lists in one step. Constants, not capacity(): a library may round that up, and the bits would depend on it.
constexpr size_t kEdges = 64, kFronts = 512, kBlows = 2048, kSleepers = 64;
constexpr float kDry = 1e-4f;                // m: faces with less water above them are closed
constexpr float kDeepest = 120.0f;           // cells
constexpr float kAirUnits = 16777216.0f;     // per metre of air


struct Body;
struct WaterSurface::Data {
    WaterDesc desc;
    DVec3 middle;                 // of the grid
    int nx = 0, nz = 0, tx = 0, tz = 0, stride = 0, levels = 0;
    float dx = 0.5f;
    Jobs* jobs = nullptr;
    uint64_t steps = 0;           // calls of step()
    uint64_t flowSteps = 0;       // of the grid
    double time = 0;
    float owed = 0;               // s the grid is behind (it may step every second call)

    std::vector<int32_t> b, h;    // with a border of 4 cells left and right, 1 above and below
    std::vector<float> u, w;
    std::vector<float> rest, rest1;  // slow mean of the surface: what is subtracted before the pyramid
    std::vector<float> ground, headShare;  // m; share of the pressure head the filter works on. Follow from b and rest:
    // Whoever writes b, rest or rest1 must set stale (only depthPass keeps up by itself); refresh() runs before the next use.
    bool stale = true;
    std::vector<float> disp;      // m of water displaced by bodies
    std::vector<float> load;      // disp + pressure head
    std::vector<float> limit;     // 1, less where a cell would give more than it has
    std::vector<float> stands;    // with air or breaking: 1 under a hull at rest in the water, 0 under one that moves through it and in the open
    std::vector<int32_t> touched; // cells with disp or load
    std::vector<uint8_t> rowLoaded;
    std::vector<std::pair<int32_t, float>> pressed;  // from pressure(): cell, head

    struct Level {
        int nx = 0, nz = 0, stride = 0;
        std::vector<float> c, acc, depth, weight;
        size_t at(int i, int j) const { return size_t(j + 1) * size_t(stride) + size_t(i + 4); }
    };
    Level level[kLevels];

    std::vector<uint8_t> active, process;
    std::vector<uint16_t> quiet;
    std::vector<float> speed, flow;   // of a tile: fastest face, largest flow in m^2/s
    struct Run { int32_t row, x0, x1; };  // tiles
    std::vector<Run> runs;
    std::vector<std::vector<float>> scratch;  // per thread
    std::vector<float> edgeU, edgeW;  // old first and last row of every tile row
    std::vector<int32_t> edgeH;

    struct Source { DVec3 centre; float radius, rate; double owed; };
    std::vector<Source> sources;
    std::vector<SprayDrop> drops;
    std::vector<SplashEvent> splashes;  // at most kSplashes
    std::vector<CrestEvent> crests;
    struct CrestSum { int64_t units = 0; double x = 0, z = 0, y = 0, vx = 0, vz = 0; };
    std::vector<CrestSum> crestSums;    // 4 x 4 cells each
    std::vector<int32_t> crestAt;       // of a tile, -1 none
    std::vector<uint8_t> steep, steep2; // tiles to look at, now and in the next round
    std::vector<HullCell> hulls;
    std::vector<int32_t> hullAt;        // of a cell: index into hulls, -1 none
    // Where the displaced water goes: an ellipse around the body, weight norm (1 - d' M d)^2.
    struct Hump { double x = 0, z = 0; float xx = 0, xz = 0, zz = 0, reachX = 0, reachZ = 0, norm = 0, head = 0, near = 0; };  // head * weight: metres of water; near: 1 at the surface, 0 deep under it
    struct Floater {
        Hump hump;
        int32_t body = -1;        // slot
        int32_t id = -1;          // of the World: the slot may hold another body by now
        bool found = false;       // in this step
        bool solved = false;
        Vec3 v1, w1;              // velocities after the step if nothing but water, gravity and applied forces acts
        Vec3 kick, kickTurn;      // what contacts and joints did in the step before, N and N*m
        float level = 0, slopeX = 0, slopeZ = 0;
        float share = 0;          // submerged share of the volume
        Vec3 blurred;             // slope, height, slope of the blurred part of the pressure under it
        bool asleep = false;
        WaterSurface::BodyWater out;
    };
    std::vector<Floater> floaters;    // sorted by body slot
    std::vector<Floater> floaters2;
    struct Column { float x, z, lo, hi, level; };
    std::vector<Column> columns;
    struct Carry { int32_t cell, units; float weight, kinetic; };
    std::vector<Carry> carried;  // cell and units, of the dip that goes along with a body
    struct Box { int i0, i1, j0, j1; };
    Box boxOf(const Hump& u) const {
        return {std::max(0, int(std::floor((u.x - double(u.reachX) - left()) / double(dx)))), std::min(nx - 1, int(std::floor((u.x + double(u.reachX) - left()) / double(dx)))),
                std::max(0, int(std::floor((u.z - double(u.reachZ) - top()) / double(dx)))), std::min(nz - 1, int(std::floor((u.z + double(u.reachZ) - top()) / double(dx))))};
    }
    // Depth of the calm water, m. What a body displaces is spread by this and not by the water of the moment: cells that it
    // pushed dry would drop out, the push would jump to the wet half, dry that, and so on to and fro for ever.
    float calmDepth(size_t c) const { return rest[c] - float(b[c]) * kMetre; }
    template <class F> void eachUnder(const Hump& u, F&& fn) const {
        const auto [i0, i1, j0, j1] = boxOf(u);
        for (int j = j0; j <= j1; ++j)
            for (int i = i0; i <= i1; ++i) {
                const float a = float(left() + (double(i) + 0.5) * double(dx) - u.x), b2 = float(top() + (double(j) + 0.5) * double(dx) - u.z);
                const float s = 1.0f - (u.xx * a * a + 2 * u.xz * a * b2 + u.zz * b2 * b2);
                const size_t c = at(i, j);
                if (s > 0 && calmDepth(c) > 0) fn(c, j, s * s);
            }
    }
    struct Under { int32_t cell; float weight; };
    std::vector<Under> humpCells;    // cells below all humps, one after the other
    struct Visit { int32_t slot, old, first, last; bool moves; Aabb box; float volume, cell, y0, ax, az; Hump hump; int32_t firstUnder = 0, lastUnder = 0; };
    std::vector<Visit> visits;
    struct Looked { std::vector<Column> columns; std::vector<Visit> visits; std::vector<float> faceUp; };   // of a few bodies, by one thread
    std::vector<Looked> looked;
    std::vector<std::pair<int32_t, int32_t>> asked;   // slot, place among the floaters of the last step or -1
    struct Wetted { Vec3 water; Six drag; float volume = 0; Vec3 moment; Sym3 ma{}, mi{}; };   // see coupleBodies
    std::vector<Wetted> wetted;
    bool corrected = false;  // the last step had dispersion
    int64_t inflow = 0;
    WaterStats stats;
    struct Fallen { int32_t i, j, units; };
    std::vector<Fallen> fallen;   // drops that came down in keepOut since a LiquidZone looked: the cells there are copies
    // Bodies with their middle in here are carried by somebody else (LiquidZone): x0, z0, x1, z1 in the world; empty: none.
    double keepOut[4] = {0, 0, 0, 0};
    std::function<double(double, double)> groundFn;

    size_t at(int i, int j) const { return size_t(j + 1) * size_t(stride) + size_t(i + 4); }
    double left() const { return middle.x - 0.5 * double(nx) * double(dx); }
    double top() const { return middle.z - 0.5 * double(nz) * double(dx); }
    bool cellOf(double x, double z, int& i, int& j) const {
        const double fx = (x - left()) / double(dx), fz = (z - top()) / double(dx);
        if (!(fx >= 0 && fz >= 0 && fx < double(nx) && fz < double(nz))) return false;
        i = int(fx); j = int(fz);
        return true;
    }
    double unitVolume() const { return double(dx) * double(dx) / 1048576.0; }
    float surfaceUnits(size_t c) const { return float(b[c] + h[c]) * kMetre; }  // m above origin.y
    // air, foam, wet ground (water3d_air.cpp); empty while WaterParams::air is off
    std::vector<int32_t> air, edgeAir;        // 2^-24 m of air under a square metre
    std::vector<float> foam, edgeFoam, seen;  // cover 0..1; when it was last under water, s
    std::vector<uint8_t> airy;                // tiles with air or foam
    std::vector<int64_t> airSums;             // born and risen, per tile
    std::vector<Run> airRuns, limitRuns;
    int64_t airBorn = 0, airRisen = 0, airGone = 0;
    float airOwed = 0;                        // s the air is behind the flow
    int airTurn = 0;                          // which rows look whether they are wet
    float airLayer() const;                   // m: how deep a breaker reaches
    void airOn(bool on);
    void findAirRuns();
    void airSteps(const WaterParams& p);
    void airStep(const WaterParams& p, float dt);
    void airAlong(const Run& r, float* s, float dt);
    void airAcross(const Run& r, float* s, const WaterParams& p, float dt);
    int64_t giveAir(int i, int j, int64_t units, float fill = 1);
    float churned(int i, int j) const;   // 0 .. 1: how much of the wake of a hull is torn up in a cell
    void giveAirAround(double x, double z, float radius, float volume);

    void init(const WaterDesc& d);
    void makeRoom();
    void wakeTile(int i, int j);      // of this cell
    void wakeAll();

    // the flow (water3d.cpp)
    void findRuns();
    bool waterNear(int tileX, int tileZ) const;
    void refresh();
    void coarseWeights(int slice, int slices);
    void balance(int rounds);
    std::vector<float> part;          // r of the dispersion filter, see balance()
    bool balanced = false;
    void flowStep(const WaterParams& p, const Ocean& ocean, float dt);
    void downPass(const Run& r, float* s, bool ones = false);
    void coarsePass();
    void velocityPass(const Run& r, float* s, const WaterParams& p, float dt, bool dispersion, float deepest);
    void limitPass(const Run& r, float* s, float dt, float deepest);
    template <bool kLimits> void depthPass(const Run& r, float* s, float dt, float deepest);
    void seaEdges(const Ocean& ocean, float dt);
    void sleepTiles(const WaterParams& p, float dt);
    void sourcesStep(float dt);
    void moveDrops(const WaterParams& p, const Ocean& ocean, float dt);
    // drops that live (water3d_spray.cpp)
    struct DropWork {
        std::vector<uint32_t> key, key2, cellKey;
        std::vector<int32_t> order, order2, cellStart;
        std::vector<float> x, y, z, r, m, vx, vy, vz;   // in sorted order, 4 more at the end
        struct Out { Vec3 push, arm; int32_t body = -1; int32_t twin = -1; float hard = 0; Vec3 n; uint8_t end = 0; };  // by drop
        std::vector<Out> out;
        std::vector<Vec3> dv;                           // by drop
    } work;
    std::vector<std::pair<int32_t, Vec3>> sleepers;     // bodies asleep that drops hit in this step
    void liveDrops(const WaterParams& p, const Ocean& ocean, World* world, float dt);
    void dropNeighbours(const WaterParams& p, float dt);
    static constexpr int kNear = 64;                    // shapes near one chunk of drops; more: the chunk is halved
    struct NearShape { int32_t shape; bool moves, bounded, still; Vec3 lo, hi; DVec3 at; Quat q; };   // its box, larger by its motion and a drop, and its place
    void moveDrop(SprayDrop& d, DropWork::Out& o, const WaterParams& p, const Ocean& ocean, const World* world, const NearShape* shapes, int count, int around, float dt) const;   // around: with those only in reach of its drawn size
    int shapesNear(const World& world, const Aabb& box, bool outside, float dt, NearShape* out) const;   // -1: more than kNear
    struct NearGap { int32_t q; float gap; Vec3 n; };   // work space for one drop, kNear of them
    bool settleDrop(SprayDrop& d, const World& world, const NearShape* shapes, int count, NearGap* gaps, float dt) const;   // false: there is no way out
    std::vector<int32_t> settling;                      // drops near solids
    size_t settlingOf = 0;                              // of so many
    std::vector<uint8_t> settled;                       // by drop, 0: there is no way out
    // where sheets begin (water3d_sheet.cpp)
    struct Front { SprayDrop piece; Vec3 wide, through; int i = 0, j = 0; float volume = 0, rise = 0; };
    struct Edge { int32_t body = -1; DVec3 at; Vec3 v, dv; uint64_t step = 0; int many = 0; float level = -1e9f, run = 0, ran = 0; Vec3 threw[8]; float gave[8] = {}; };   // a body or a wheel (-1) that threw a sheet, how fast it was and how far it has come (m)
    std::vector<Edge> edges;
    std::vector<DropRing> rings;                        // for pictures
    Vec3 draught(const DVec3& at) const;                // m/s, of the air that fast bodies drag along
    Edge* edgeOf(int32_t body, const DVec3& at, Vec3 v, float dt);   // with the change dv of its velocity since the last step
    std::vector<Front> fronts;                          // of one body
    void shove(size_t c, double units, float x, float z);
    int dropRoom(float quality) const;                  // how many drops this quality allows
    int sheetStride(float quality) const;
    bool throwPiece(int i, int j, const SprayDrop& piece, double wanted, bool clear = false);   // clear: takes no bubbles along
    void hullSheets(const WaterParams& p, const World& world, float dt);
    void wheelSheets(const WaterParams& p, const DVec3& hub, Vec3 ahead, Vec3 side, float radius, float width, float sink, float level, float along, Vec3 v, float power, float dt);
    void crestSheets(const WaterParams& p);
    void crownBurst(const WaterParams& p, const SplashEvent& e, int64_t units, uint64_t seed);
    void crownRow(const SplashEvent& e, const World* world, float dt);
    int64_t burst(const WaterParams& p, const DVec3& at, float level, float radius, float energy, Vec3 lean);
    int64_t landDrop(const SprayDrop& d, const WaterParams& p, float dt);   // units that found no place
    int64_t give(int i, int j, int64_t units);  // to one cell, whole units; returns what fitted
    int64_t giveSpread(int i, int j, int64_t units);
    // surface with the hump of displaced water, bilinear over wet cells; false: dry or outside
    bool levelAt(double x, double z, float& y) const;
    float correctionAt(size_t c, float& blurred);
    struct Known { float blurred = 0, share = 0; uint32_t step = 0; };
    std::vector<Known> known;            // of cells under bodies, for the present step
    uint32_t knownStep = 1;
    void learn(size_t c, Known& o) const;
    void drawnBodies(float* out, size_t step) const;
    void drawn(float* out, size_t step) const;   // one value every `step` floats
    // heads and slopes of the cells under a hump
    struct Head { float y, blurred; };
    std::vector<Head> heads;
    size_t headAt = 0, headWide = 0;   // cell of the first one, cells per row
    void headsUnder(const Hump& u);
    Vec3 slopeUnder(size_t c, Vec3& blurred) const;
    Vec3 currentAt(double x, double z) const;

    // bodies (water3d_bodies.cpp)
    void clearLoads();
    void carryDip(const Hump& from, const Visit& v, float share, float g);
    void addLoad(double x, double z, float volumeDisplaced, float headVolume);
    void coupleBodies(const WaterParams& p, const Ocean& ocean, World& world, float dt);
    void splashStep(const WaterParams& p, World* world, float dt);
    void throwDrops(const DVec3& at, float spread, Vec3 mean, float jitter, int64_t units, int count, uint64_t seed, float tip);
    void addHull(const Visit& v, const World& world);
    void clearHulls();
    // vessels (water3d_vessel.cpp)
    static constexpr int kSpouts = Vessel::kCells;   // places along a rim where water passes
    static constexpr int kPieces = 16;               // of a gap
    // The columns of an open vessel (water3d_swash.cpp), in its own axes: x and z along the floor, y up from it.
    struct Swash {
        static constexpr int kN = Vessel::kCells, kFine = 256;   // of the parts a unit has here
        std::vector<int64_t> c;           // parts in a column; their sum is always kFine * Vessel::units
        std::vector<float> u, w;          // m/s, at the low side of a column in x, z; kN + 1 and kN + 2 a row, see at()
        float dx = 0, dz = 0;             // m
        double part = 0;                  // m^3
        Vec3 spin, felt{0, 1, 0};         // 1/s: of the body in the last step; the pull, smoothed: up is where the water goes away from
        float lively = 0;                 // m/s, mean speed
        int calm = 0;                     // steps without motion
        Vec3 rest;                        // the pull it came to rest under
        bool tipped = false;              // too steep for columns
        static size_t cell(int i, int j) { return size_t(i + kN * j); }
        static size_t at(int i, int j) { return size_t(i + (kN + 1) * j); }   // of u and w
        void make(Vessel& v, double unit);
        void flood(Vessel& v, int64_t parts, float slopeX, float slopeZ, bool lid = false);   // more water, under a plane that rises by this
        void drain(Vessel& v, int64_t parts);
        void spread(Vessel& v, int64_t rest);
        void put(Vessel& v, int i, int j, int64_t parts, Vec3 speed);         // speed: in its axes, of what comes in
        int64_t take(Vessel& v, int i, int j, int64_t parts);
        void step(Vessel& v, Vec3 pull, Vec3 turn, Vec3 turning, float dt, float damping);   // pull: at the middle of the hollow
        void look(Vessel& v, float dt);                                       // stir and damp
        Vec3 centre(const Vessel& v) const;                                   // of the water, from the middle of the hollow
        void plane(const Vessel& v, Vec3& normal, float& level) const;        // level: above the middle of the hollow, on its axis
        int column(const Vessel& v, float x, float z) const;                  // -1: beside it
    };
    struct Hold {
        Swash swash;                      // of an open vessel
        std::shared_ptr<const Hull> hull; // the hollow, its centre at 0
        Transform at;                     // from the centre of mass of the body, axes of the world
        Vec3 swing;                       // 1/s, change of the normal
        Vec3 leant{0, 1, 0};              // the normal seen from the hollow, last step
        Vec3 v;                           // m/s, of the hollow in the last step
        Vec3 drift;                       // m/s, of the centre of the water against the body
        bool known = false;               // v and leant are of the last step
        int64_t owed[4 * kSpouts + VesselDef::kLeaks + VesselDef::kGaps * kPieces] = {};   // units on their way over the rim, out of the leaks and out of the gaps
        // what it does to the body in this step, about the centre of mass
        float mass = 0;                   // kg
        Vec3 centre;                      // m, of the water
        Sym3 inertia;                     // of a part of it, about that
        Vec3 p, l;                        // N*s, N*m*s: momentum at the end of the step if the body gave none
        Vec3 gotP, gotL;                  // from drops that fell in since
        int64_t got = 0;
        bool pulls = false, done = false;
        Vec3 v1, w1;                      // as of Floater
        bool solved = false;
    };
    std::vector<Vessel> vessels;
    std::vector<Hold> holds;              // of the same number
    // The water of one open vessel as a real liquid: particles and a grid that go with the body (water3d_tub.cpp). The columns
    // of its Swash are filled from them after each step, so everything else goes on as with columns.
    struct Tub {
        static constexpr float kShelf = 1.2f;   // cells: so wide is the rim the water runs over
        int vessel = -1;                  // the chosen one
        bool on = false;                  // its water is in the particles now
        std::vector<Liquid> water;        // one or none; lengths from the middle of the hollow, in its axes
        int64_t per = 1, pocket = 0;      // units of a particle; units that make no whole one, 0 .. per - 1
        std::vector<int32_t> first, list; // particles by the column they are in
        struct Leaver { int8_t side; uint8_t place; Vec3 at, v; };   // side -1: over the top; at, v in the axes of the hollow
        std::vector<Leaver> out;
        struct Way { float speed = 0, slide = 0, flow = 0; int since = 1000; };   // of what runs over a place of a rim: m/s, m/s, units a step, steps ago
        Way way[4 * kSpouts];
        Vec3 mean;                        // m/s, of all its particles in the hollow
        int calm = 0; Vec3 rest;
        void make(const Vessel& v, double unit);
        void begin(Vessel& v, const Swash& sw);
        void step(Vessel& v, Swash& sw, Vec3 pull, Vec3 turn, Vec3 turning, const float lake[4], float dt);
        void bin(Vessel& v, Swash& sw);
        void put(const Vessel& v, Vec3 at, Vec3 spread, Vec3 speed, int64_t units, uint64_t id);
        void take(int column, int64_t units);
    };
    Tub tub;
    bool inTub(size_t k) const { return tub.on && tub.vessel == int(k); }
    bool tubFor(const WaterParams& p, size_t k);   // turns it on and off
    void tubSwept();
    float besideBody(const World& world, const Body& b, Vec3 at, Vec3 out) const;   // m along `out` from at (from the middle of the body) to where the grid has the lake again
    // Out of and into the gaps. in(l): m of water over a place, from the middle of the hollow in its axes; take, give: units there.
    template <class A1, class A2, class A3, class A4>
    bool gapFlow(const WaterParams& p, World& world, float dt, size_t k, const Body& b, const Mat3& R, Vec3 here, float press, float room, A1&& in, A2&& take, A3&& give1, A4&& carry);
    int64_t intoVessel(size_t vessel, Vec3 r, Vec3 velocity, int64_t units, float density);
    void fillVessels(const WaterParams& p, World& world, float dt);
    void fillOpen(const WaterParams& p, World& world, float dt, size_t k, int slot, const Mat3& R, Vec3 here, Vec3 pull, Vec3 down, Vec3 turn, Vec3 turning);
    void pushOf(size_t k, int slot, World& world, const Mat3& R, Vec3 here, Vec3 centre, Vec3 drift, Vec3 inP, Vec3 inL, int64_t fresh, bool flows, bool lively, Vec3 pull, float rho, float dt);
    void loadVessels(const WaterParams& p, World& world, float dt);   // of bodies that coupleBodies() did not meet
    bool dropInVessel(const SprayDrop& d, bool lands, float density, float dt);
    void spill(const WaterParams& p, const DVec3& at, Vec3 along, Vec3 out, Vec3 v, float speed, float thick, float fall, int64_t units, float dt, uint64_t place, float run = 0, bool lumpy = false, Vec3 hollow = {});
    void seep(const WaterParams& p, const DVec3& at, Vec3 along, Vec3 out, Vec3 v, float speed, float wide, bool below, int64_t units, float dt, uint64_t place, float run);
    int64_t emptyVessel(size_t k);        // takes everything out, also what is owed
    // in the system of a body, by its id
    bool vesselsOf(int body, Six& k) const;
    void vesselsDone(int body, Vec3 v1, Vec3 w1, float dt, Vec3& force, Vec3& torque);
    void foretell(int body, Vec3 v1, Vec3 w1);
    const Hold* lastOf(int body) const;   // with v1 and w1 of the last step
    // breaking crests (water3d_crest.cpp)
    bool tooSteep(int tileX, int tileZ, float drop, float most, uint32_t* cells) const;
    void breakCrests(const WaterParams& p);
    void crestsToDrops();
    int64_t takeAround(double x, double z, float radius, int64_t units);
};

// A small hash instead of a random generator: the result depends only on what it is asked for.
inline float noise01(uint64_t a, uint64_t b) {
    uint64_t x = a * 0x9E3779B97F4A7C15ULL + b * 0xC2B2AE3D27D4EB4FULL + 0x165667B19E3779F9ULL;
    x ^= x >> 29; x *= 0xBF58476D1CE4E5B9ULL; x ^= x >> 32; x *= 0x94D049BB133111EBULL; x ^= x >> 31;
    return float(uint32_t(x >> 40)) * (1.0f / 16777216.0f);
}

}  // namespace d3::phys::dim3
