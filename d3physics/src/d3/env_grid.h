// D3 Physics 3D: what an Environment is made of. Internal; the public side is environment.h.
//
// Space is cut into bricks of 8^3 cells. A brick has pages (512 floats) for every field it needs.
// Fields that are carried by the air exist twice: `cur` and `nxt`; a pass reads cur of the brick
// and its neighbours, writes its own nxt and all bricks swap afterwards. So bricks can be worked on
// in any order and on any thread. A missing neighbour is replaced by pages of ordinary air.
//
// Faces: u of cell (x, y, z) lies between it and (x - 1, y, z). The upper faces of a brick belong
// to its upper neighbour; where that is missing they are kept in the page kEdge.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <map>
#include <memory>
#include <vector>

#include "d3/core/hash.h"
#include "d3/core/jobs.h"
#include "d3/core/simd.h"
#include "d3/physics/d3/environment.h"

namespace d3::phys::dim3 {

constexpr int kSide = 8, kCells = 512, kRows = 64;
constexpr double kGasR = chem::kGasConstant, kT0 = chem::kStandardT;
constexpr float kQuantum = 1.0f / 32768.0f;  // mol/m^3
constexpr int kMaxChannels = 24;

inline int bitCount(uint32_t m) { int n = 0; for (; m; m &= m - 1) ++n; return n; }
inline int cellOf(int x, int y, int z) { return x + 8 * (y + 8 * z); }

// Fields. New values of the first kDouble of them and of the channels are written to a second page
// (nxt), which lives only as long as a neighbour still needs the old one, see rolling().
enum Field : int { kU, kV, kW, kEdge, kE, kG, kFlame, kDouble, kT = kDouble, kPE, kLift, kHeat, kOpenX, kOpenY, kOpenZ, kOpenHi, kFixed };
// kE     internal energy above 298.15 K, J/m^3            kG  E + p + T0 * sum(cv n): the same on both
// kPE    n R T - ambient pressure, Pa                         sides of a border between hot and cold air
// kLift  (rho_a - rho) * 1.5 / (rho + rho_a / 2)
// A brick has one page for kG and kLift: kG during the transport, kLift else. The page of kPE holds the
// right side of the equations while the pressure is solved and is made anew by the transport.
// kFlame 1: burns now, below 1: how far the flame has come, above 1: just lit, and how far beyond
// kHeat  W/m^3 of burning                                 kOpen*  open share of the faces; absent = 1
constexpr int kFields = kFixed + kMaxChannels;
inline int channelField(int c) { return kFixed + c; }

struct alignas(64) Page { float f[kCells]; };

// These lists hold big things: growing by a quarter instead of doubling saves a phone half a megabyte.
template<class T> void addOne(std::vector<T>& v) {
    if (v.size() == v.capacity()) v.reserve(v.size() + std::max<size_t>(8, v.size() / 4));
    v.emplace_back();
}

class PagePool {
public:
    PagePool() = default;
    PagePool(const PagePool& o) : used_(o.used_) {
        free_.reserve(o.free_.capacity());
        free_ = o.free_;
        for (const auto& c : o.chunks_) { chunks_.push_back(std::make_unique<Page[]>(kChunk)); std::memcpy(chunks_.back().get(), c.get(), sizeof(Page) * kChunk); }
    }
    PagePool& operator=(const PagePool& o) { if (this != &o) { PagePool t(o); chunks_.swap(t.chunks_); free_.swap(t.free_); used_ = t.used_; } return *this; }
    float* at(int i) { return chunks_[size_t(i / kChunk)][size_t(i % kChunk)].f; }
    const float* at(int i) const { return chunks_[size_t(i / kChunk)][size_t(i % kChunk)].f; }
    int take(float value = 0) {  // serial code only
        int i;
        if (!free_.empty()) { i = free_.back(); free_.pop_back(); }
        else {
            if (used_ == int(chunks_.size()) * kChunk) {
                chunks_.push_back(std::make_unique<Page[]>(kChunk));
                const size_t all = chunks_.size() * size_t(kChunk);  // room for all of them: give() takes no memory
                if (free_.capacity() < all) free_.reserve(2 * all);
            }
            i = used_++;
        }
        float* f = at(i);
        for (int k = 0; k < kCells; ++k) f[k] = value;
        return i;
    }
    int takeRaw() {  // with whatever was in it
        if (free_.empty()) return take();
        const int i = free_.back();
        free_.pop_back();
        return i;
    }
    void give(int& i) { if (i >= 0) free_.push_back(i); i = -1; }
    size_t bytes() const { return chunks_.size() * kChunk * sizeof(Page) + free_.capacity() * sizeof(int); }
private:
    static constexpr int kChunk = 32;
    std::vector<std::unique_ptr<Page[]>> chunks_;
    std::vector<int> free_;
    int used_ = 0;
};

// The pressure of a brick, prepared for the solver. Cells are split like a chess board: colour c
// holds the cells with (x + y + z) even or odd, four per row, so that a row of one colour is one
// SIMD register. p has a ghost cell at both ends of a row.
struct alignas(16) Pressure {
    float p[2][kRows][6];
    float p1[16][8], r1[16][4], inv1[16][4];  // 4^3 cells
    float p2[8], r2[8], inv2[8];              // 2^3
    float p3, r3, inv3;                       // the whole brick
};
struct alignas(16) CoarseLinks { float c1[6][16][4], c2[6][8], c3[6]; };
struct alignas(16) FineLinks { float a[6][2][kRows][4]; CoarseLinks coarse; };  // -x +x -y +y -z +z, open share

// A brick as the solver sees it. side: null where there is no air.
struct Around { Pressure* side[6]; float *rhs, *inv; const CoarseLinks* links; const FineLinks* walls; };
// The coarsest level: one number per brick. nb: places in the same list; the last one stays zero.
struct TopCell { float p, r, inv, c[6]; int32_t nb[6]; };

struct Material {
    EnvMaterial def;
    double C = 1e6;                 // J/(m^3 K), solid
    double liquidC = 1e6, latent = 0;  // J/(m^3 K), J/m^3
    double h0 = 0, h1 = 0;          // enthalpy where melting starts and ends, J/m^3 above T0
    float k = 1, liquidK = 1;
    float skinDepth = 0;            // m
    double skin = 1;                // share of an exposed cell that has a temperature of its own; 1 = all of it
    std::vector<int> parts;         // substances
    std::vector<double> amount;     // mol/m^3 of a fresh cell
    std::vector<int> reactions;     // of the chemistry
    int water = -1;                 // index in parts, or -1
    bool restless = false;          // rusts or evaporates at ordinary temperature
    bool vapour = false;            // gives off gas at ordinary temperature: a match lights that, not the liquid
    bool damp = false;              // the water sits in the pores of something else
    double fuel = 0;                // kg/m^3 of fresh combustible parts
    std::vector<uint8_t> isFuel;    // by part
};

struct Solid {                      // of one brick
    uint8_t mat[kCells];
    uint8_t face[3][kCells];        // lower faces: 255 = open, 0 = a wall thinner than a cell
    uint8_t faceHi[3][64];
    uint64_t own[8] = {};           // cells that come from the World
    uint64_t wall[3][8] = {}, wallHi[3] = {};  // faces crossed by thin static bodies
    double H[kCells];               // J/m^3 above T0 in the state that is stable there
    double skin[kCells];            // J/m^3 of the skin, see react() in env_solid.cpp
    float T[kCells];                // behind the skin
    double wet[kCells];             // mol of water per m^3 of cell on the surface (whole quanta; too many for a float)
    std::vector<double> amount;     // parts x cells, mol/m^3, whole quanta
    int parts = 0;
    int count = 0;                  // solid cells
    int restless = 0;               // cells that react or dry even at ordinary temperature
    bool authored = false, world = false;  // world: was read from the World
    bool warm = false;
    bool lively = false;            // something reacted, dried or glowed at the last look
    double done = 0;                // s of `clock` up to which its heat has been worked out
};

struct Brick {
    int32_t cx = 0, cy = 0, cz = 0;
    bool used = false, air = false, indoor = false, keep = false, burning = false;
    int32_t nb[27];                 // brick or -1; [13] is itself. Only with air = true elsewhere: see airAt
    int32_t cur[kFields], nxt[kDouble + kMaxChannels];
    int32_t solid = -1, links = -1;
    int32_t last = 0;               // the last place in `active` that reads this brick
    // Air at rest among air at rest costs nothing: a frozen brick is left alone, its sides are shut
    // for the transport, for both neighbours alike.
    bool quiet = false, frozen = false, stirred = false;
    int32_t order = 0;              // place in `active`
    int32_t inv = -1;               // page of the solver, only while it runs
    uint8_t border = 63;            // bit d: no air behind side d
    bool waiting = false;           // its new pages are not in use yet
    uint32_t channels = 0;          // that have pages
    uint32_t present = 0, strong = 0;  // that are not zero everywhere; that are more than a trace
    float calm = 0;                 // s
    float outflow = 0;              // largest sum of outgoing Courant numbers per second
    uint8_t sideOpen = 63;          // bit d: at least one face of that side is not shut
    float speed = 0, sideSpeed[6] = {}, side[6] = {}, dev = 0;  // disturbance in units of the wake limits
    float smooth = 1;               // of the transport
    float heat = 0, peak = 0;       // W; largest overpressure of the last tick
    float hottest = 0;              // K
    uint64_t rows = 0;              // rows whose derived fields must be made again
    int32_t reacting = 0, steps = 0;
    float glow = 0; Vec3 glowAt;    // W of hot solids; sum of power times cell
    int32_t fade = 0;
    float lastPeak = 0;
    uint64_t fresh = 0;             // tick + 1 in which it was made
    uint64_t fed = 0;               // tick + 1 in which a source last gave it gas or heat
    float radiant = 0;              // W, left the brick as radiation
    bool read = false;              // the World was asked about walls here
    float top[kMaxChannels] = {};   // the largest amount by channel
    double out[kMaxChannels] = {}, outE = 0;  // left through missing neighbours in this pass, per m^3 of a cell
};
inline int& nxtOf(Brick& b, int field) { return b.nxt[field < kDouble ? field : field - kFixed + kDouble]; }

struct Channel {
    int substance = -1;
    float a = 0, b = 0;             // cv = a + b (T - T0), J/(mol K)
    float mass = 0;                 // kg/mol
    float gas = 1;                  // 0: dust
    float ambient = 0;              // mol/m^3
    float foreign = 0;              // weight in the wake test
    double cp = 0, slope = 0, hf = 0;
    double u0 = 0;                  // energy of formation at constant volume, J/mol
    double sensible(double T) const { return chem::sensible(cp, slope, T); }
    // What a mole brings along when it enters the grid at temperature T: enthalpy, on the scale of kE.
    double carried(double T) const { return sensible(T) + (gas > 0 ? kGasR * kT0 : 0.0); }
};

struct GasReaction {                // all parties are channels
    int id = -1;
    std::vector<std::pair<int, int>> in, out;  // channel, count
    std::vector<std::pair<int, float>> orders;
    float du = 0;                   // J/mol at constant volume, negative = heat
    float ignition = 0, time = 0, speed = 0;
    int fuel = -1, oxygen = -1;     // position in `in`
    std::vector<float> table;       // rate constant by temperature, see env_react.cpp
    float activation = 0;           // K
};

struct SolidReaction {
    int id = -1;
    std::vector<std::pair<int, int>> gasIn, gasOut;  // channels
    std::vector<std::pair<int, int>> solidIn, solidOut;  // substances
    bool surface = false;
    float speed = 0;                // m/s, the fastest it eats into the solid; 0 = no limit
    std::vector<float> table;       // rate constant, 200 .. 4200 K by 1 K
};

struct Door { DVec3 lo, hi; float open = 1; };
struct Wake { DVec3 p; Vec3 v; float area = 0; int owner = -1; };  // owner: the body that left it
struct Blast { DVec3 p; double joules = 0; float radius = 0, time = 0; float mass = 0; };
struct BodyHeat {
    int body = -1;
    uint8_t mat = 0;
    float area = 0, volume = 0, extent = 0;
    double H = 0, skin = 0;         // J/m^3 of the layer and of its skin
    float T = 293.15f, thickness = 0;
    double done = 0;                // s of `clock`
    double wet = 0;
    bool burning = false, melted = false, burnedOut = false;
    std::vector<double> amount;     // mol/m^3 of the layer
};
// A piece of solid while it is worked on: a cell or a body.
struct Lump {
    const Material* m = nullptr;
    double* amount = nullptr;       // of part k: amount[k * stride], mol per m^3 of the lump
    int stride = 1;
    double H = 0;                   // J per m^3 of the skin
    float T = 0;
    double wet = 0;                 // mol per m^3 of an air cell
    uint64_t seed = 0;              // for rounding amounts to quanta
    float depth = 0;                // of the skin, m
    double scale = 1, whole = 1;    // volumes of the skin and of the lump / volume of an air cell
    double gasMade = 0, burned = 0; // mol, J per m^3 of an air cell
    double eaten = 0;               // kg per m^3 of an air cell that went into reactions
    float glow = 0;                 // W
};
struct Exit { int brick = -1, cell = 0; Vec3 normal; DVec3 at; double share = 1; };  // an air cell that touches it; share of the area
constexpr int kMostExits = 54;      // a body: 3 x 3 places on each of 6 sides
struct BodyWind { int body = -1; float shelter = 1; };
// Wings and chutes (env_aero.cpp).
struct AeroPart { WingDef wing; ChuteDef chute; float open = 0; Vec3 force; uint8_t kind = 0; };  // kind 1 wing, 2 chute, 0 none

struct Body;   // world_impl.h

struct Environment::Data {
    EnvParams* params = nullptr;        // of the user
    EnvParams use;                      // the same with nonsense replaced by the defaults
    void readParams();
    Jobs* jobs = nullptr;
    chem::Chemistry chem;
    float h = 0.25f;

    // chemistry seen from the grid
    std::vector<Channel> channels;
    std::vector<GasReaction> reactions;
    std::vector<SolidReaction> solidReactions;
    int cN2 = -1, cO2 = -1, cH2O = -1, cSoot = -1, cCO2 = -1, cH2 = -1, waterId = -1;
    uint32_t fuelMask = 0;

    // bricks
    PagePool pool;
    std::vector<Brick> bricks;
    std::vector<int> freeBricks;
    std::vector<Pressure> pressure;     // by brick slot
    std::vector<FineLinks> fineLinks;
    std::vector<int> freeLinks;
    std::vector<Solid> solids;
    std::vector<int> freeSolids;
    std::vector<int> active;            // with air, sorted by place
    std::vector<int> solidList;         // with solids, sorted by place
    std::vector<int> even, odd;         // colours of `active`
    std::vector<int> movers;            // those of `active` that are not frozen
    struct Slot { uint64_t key; int32_t brick; int32_t used; };
    std::vector<Slot> table;            // place -> brick
    int tableCount = 0;
    bool listsDirty = true, ambientDirty = true, linksDirty = true;
    int ambientPage[kFields];
    int zeroPage = -1;
    EnvParams ambientFor;               // what the ambient pages were made for
    float ambientT = 293.15f, ambientRho = 1.2f, ambientP = 101325;  // as the kernels compute them
    double ambientE = 0;                // J/m^3
    Vec3 ambientWind;

    // the tick
    int stage = 0, stages = 1;
    float swept = 0;                // m/s, the fastest wall that dragged air along in this tick
    float tickDt = 0;
    float pace = 1;                     // below 1: the grid runs in slow motion, see plan()
    double clock = 0;                   // s that have passed in the grid
    double time = 0;
    uint64_t ticks = 0, calls = 0;
    float quality = 1;
    int cycles = 1, substepLimit = 3, heatSplit = 1, brickBudget = 512;
    bool secondOrder = true;
    float workLimit = 10000;            // of one step(), see plan()
    int movedBudget = 250, wakeLimit = 50, crowd = 512, woken = 0;  // bricks
    uint32_t minorMask = 0;             // channels with little in them, carried at first order when work is short
    int heatTurn = 0;

    // things
    std::vector<Material> materials;    // [0] unused
    uint8_t worldMaterial[256] = {};
    std::vector<EnvSource> sources;
    std::vector<int> sourceChannel;     // -2: removed, -1: no gas
    std::vector<double> sourceCarry;    // gas not yet released, mol
    std::vector<Door> doors;
    std::vector<std::pair<DVec3, DVec3>> keeps;
    std::vector<Wake> wakes, wakesNext;
    std::vector<Blast> blasts;
    std::vector<BodyHeat> bodyHeat;
    std::vector<BodyWind> bodyWind;     // by slot of the World
    std::vector<AeroPart> aero;         // by the number the caller got
    size_t shelterTurn = 0;
    RadiantFn radiant = nullptr;
    void* radiantUser = nullptr;

    std::vector<EnvEvent> events;
    std::vector<EnvEmitter> emitters, bright;
    EnvStats stats;
    // the ledger, kept in doubles; amounts are whole quanta
    std::vector<double> ventedMoles, addedMoles;  // by substance
    double ventedEnergy = 0, addedEnergy = 0, radiatedEnergy = 0;  // J, thermal
    std::vector<int> scratch, scratch2;
    std::vector<double> norms;
    std::vector<Around> arounds;        // by brick slot, valid while the pressure is solved
    std::vector<TopCell> tops;          // by place in `active`
    struct Wish { float value; int x, y, z; };
    std::vector<Wish> wishList;

    // ---- small helpers
    template <class F> void each(const std::vector<int>& list, F&& fn, int grain = 2) {
        const int n = int(list.size());
        auto body = [&](int, int b, int e, int) { for (int i = b; i < e; ++i) fn(list[size_t(i)]); };
        if (jobs && jobs->threads() > 1) jobs->chunks(n, grain, body, "air"); else body(0, 0, n, 0);
    }
    // fn(brick) writes new pages, take(brick) gets them, commit(brick) puts them in place of the old
    // ones, which happens as soon as all neighbours have read those: so few second pages are in use.
    template <class T, class F, class C> void rolling(T&& take, F&& fn, C&& commit) {
        constexpr int kBatch = 32;
        const int n = int(movers.size());
        int open = 0;
        for (int s = 0; s < n; s += kBatch) {
            const int e = std::min(n, s + kBatch);
            for (int i = s; i < e; ++i) { Brick& b = at(movers[size_t(i)]); take(b); b.waiting = true; }
            auto body = [&](int, int from, int to, int) { for (int i = from; i < to; ++i) fn(movers[size_t(s + i)]); };
            if (jobs && jobs->threads() > 1) jobs->chunks(e - s, 1, body, "air: moving"); else body(0, 0, e - s, 0);
            const int done = e < n ? at(movers[size_t(e)]).order : int(active.size());  // all movers before this place
            for (int i = open; i < e; ++i) { Brick& b = at(movers[size_t(i)]); if (b.waiting && b.last < done) { commit(b); b.waiting = false; } }
            while (open < e && !at(movers[size_t(open)]).waiting) ++open;
        }
    }
    void renew(Brick& b, int f) { int& n = nxtOf(b, f); pool.give(b.cur[f]); b.cur[f] = n; n = -1; }
    double cellVolume() const { return double(h) * double(h) * double(h); }
    Brick& at(int i) { return bricks[size_t(i)]; }
    const Brick& at(int i) const { return bricks[size_t(i)]; }
    float* cur(Brick& b, int f) { return pool.at(b.cur[f]); }
    float* nxt(Brick& b, int f) { return pool.at(nxtOf(b, f)); }
    // The field as brick `n` has it, or ordinary air as seen by `viewer`.
    const float* see(const Brick& viewer, int n, int f) const {
        if (n >= 0 && bricks[size_t(n)].air) {
            const int p = bricks[size_t(n)].cur[f == kLift ? int(kG) : f];
            return pool.at(p >= 0 ? p : zeroPage);
        }
        return pool.at(viewer.indoor && f <= kW ? zeroPage : ambientPage[f]);
    }
    bool airAt(int n) const { return n >= 0 && bricks[size_t(n)].air; }
    DVec3 origin(const Brick& b) const { return {double(b.cx) * 8 * double(h), double(b.cy) * 8 * double(h), double(b.cz) * 8 * double(h)}; }
    DVec3 centre(const Brick& b, int cell) const {
        const double hh = double(h);
        return {(b.cx * 8.0 + (cell & 7) + 0.5) * hh, (b.cy * 8.0 + ((cell >> 3) & 7) + 0.5) * hh, (b.cz * 8.0 + (cell >> 6) + 0.5) * hh};
    }
    // Cell coordinates of a point; false if it is absurdly far away or not a number.
    bool locate(const DVec3& p, int64_t c[3]) const;
    int find(int cx, int cy, int cz) const;     // brick or -1
    int findAir(const DVec3& p, int& cell) const;
    int findAny(const DVec3& p, int& cell) const;

    // ---- env_core.cpp: bricks and their life
    void setup(const EnvParams& p);
    void makeAmbient();
    void freeze();                              // who is at rest
    int makeBrick(int cx, int cy, int cz);      // finds or makes
    void dropBrick(int i);
    // false: no room. With a full budget the quietest brick makes way for something four times as lively.
    bool wakeAir(int cx, int cy, int cz, World* world, float value = 1e9f);
    void calmAir(int i);                        // removes the air
    void rebuildLists();
    void addChannel(Brick& b, int c);
    void ensureChannels();                      // so that everything can flow where it wants
    void life(float dt, World* world);
    // m/s: a speed that is nothing special
    float still() const { return maxf(maxf(std::fabs(ambientWind.x), std::fabs(ambientWind.y)), std::fabs(ambientWind.z)) + maxf(0.01f, params->wakeSpeed); }
    void tune();                                // quality -> numbers
    void plan(float dt);
    void runStage(int s, float dt, World* world);
    template <class F> void cellsIn(const DVec3& p, float radius, bool wake, F&& fn);  // fn(brick, cell) for open cells
    void ledgerIn(int channel, double molesPerCell);
    void applySources(float dt);
    double release(const DVec3& p, float radius, int channel, double moles, float temperature);
    bool openCell(const Brick& b, int cell) const { return b.solid < 0 || solids[size_t(b.solid)].mat[cell] == 0; }

    // ---- env_flow.cpp
    void derive(Brick& b, uint64_t rows, bool fromNext);  // T, PE, G, lift from E and the channels
    void energyFlow(const Brick& b, float* G) const;  // kG from E, T and the channels
    void refreshRows();                         // for all rows marked in Brick::rows
    void moveAir(float dt);                     // advection of velocity and lift
    void solvePressure(float dt);
    void carry(float dt);                       // transport of gases and energy
    void makeLinks();                           // open shares and coarse operators
    void measureSpeed(float dt);
    void calmDown(float dt);                    // slows all the air down to what the transport can carry
    // The overpressure found by the solver, Pa.
    float pressureAt(int brick, int c) const { const int y = (c >> 3) & 7, z = c >> 6; return pressure[size_t(brick)].p[(c + y + z) & 1][c >> 3][1 + ((c & 7) >> 1)]; }
    void pressures(int brick, float* P) const;  // all of them, as a page

    // ---- env_react.cpp
    void prepareReactions();
    void burn(float dt);

    // ---- env_solid.cpp
    int newSolid(Brick& b);
    void setCell(Brick& b, int cell, uint8_t material, float temperature);
    double gasIn(const Brick& b, int cell) const;  // mol/m^3 of everything the air carries there
    double heatAir(Brick& b, int cell, double joulesPerM3);
    void exchange(Lump& l, const SolidReaction& r, const Exit& x, double extent);
    void react(Lump& l, const Exit* exits, int n, double face, float dt);
    double regress(const Lump& l, double H) const;
    void soak(Lump& l, double H, double depth, float dt) const;
    float rateAt(const SolidReaction& r, float T) const;
    void enterBody(const BodyHeat& b, int sign);
    double solidTemperature(const Material& m, double H) const;
    double solidEnthalpy(const Material& m, double T) const;
    double meltedShare(const Material& m, double H) const;
    float coreTemperature(const Material& m, double H, double skin, double share) const { return float(solidTemperature(m, share < 1 ? (H - share * skin) / (1 - share) : H)); }
    void heatSolids(float dt);
    void warmBodies(float dt, World* world);
    float radiantAt(const DVec3& p, Vec3 n) const;
    int makeMaterial(const EnvMaterial& m);
    void gatherEmitters();
    void push(EnvEvent::Kind k, const DVec3& p, float strength, float energy, uint8_t material, int body = -1);

    // ---- env_world.cpp
    void readWorld(Brick& b, const World& world);
    void refreshFaces(Brick& b);                // face shares from thin walls and doors
    void touchDoor(const Door& d);
    void measureBody(BodyHeat& b, const World& world) const;
    size_t sleeperTurn = 0;
    void airToBodies(World& world, float dt);
    // ---- env_aero.cpp: the force of the air on a body by its shape, mean over the step, N and N*m about its centre
    void airOnShapes(const World& world, const Body& b, Vec3 air, float rho, float dt, Vec3& F, Vec3& T) const;
    void aeroParts(World& world, float dt);
    void bodiesToAir(World& world, float dt);
    void moveBlasts(World* world, float dt);
    void addHeat(const DVec3& p, float radius, double joules, double most);  // most: J/m^3 in air
    // Without the wake of the body skipOwner; `share` gets the part of the result that is wakes.
    // `calm`: shelter, takes from the wind but not from the wakes.
    Vec3 freeWind(const DVec3& p, int skipOwner = -1, float* share = nullptr, float calm = 1) const;
    float shelter(const DVec3& p, const World& world, int ignore) const;
    AirSample sample(const DVec3& p) const;
};

// Splits two registers of a row into even and odd places and back.
namespace simd_ext {
using namespace d3::simd;
D3_INLINE void unzip(F4 a, F4 b, F4& even, F4& odd) {
#if D3_SIMD_SSE2
    even.v = _mm_shuffle_ps(a.v, b.v, 0x88); odd.v = _mm_shuffle_ps(a.v, b.v, 0xDD);
#elif D3_SIMD_NEON
    even.v = vuzp1q_f32(a.v, b.v); odd.v = vuzp2q_f32(a.v, b.v);
#elif D3_SIMD_WASM
    even.v = wasm_i32x4_shuffle(a.v, b.v, 0, 2, 4, 6); odd.v = wasm_i32x4_shuffle(a.v, b.v, 1, 3, 5, 7);
#else
    const F4 x = a, y = b;
    for (int k = 0; k < 2; ++k) { even.v.f[k] = x.v.f[2 * k]; even.v.f[k + 2] = y.v.f[2 * k]; odd.v.f[k] = x.v.f[2 * k + 1]; odd.v.f[k + 2] = y.v.f[2 * k + 1]; }
#endif
}
D3_INLINE void zip(F4 even, F4 odd, F4& a, F4& b) {
#if D3_SIMD_SSE2
    a.v = _mm_unpacklo_ps(even.v, odd.v); b.v = _mm_unpackhi_ps(even.v, odd.v);
#elif D3_SIMD_NEON
    a.v = vzip1q_f32(even.v, odd.v); b.v = vzip2q_f32(even.v, odd.v);
#elif D3_SIMD_WASM
    a.v = wasm_i32x4_shuffle(even.v, odd.v, 0, 4, 1, 5); b.v = wasm_i32x4_shuffle(even.v, odd.v, 2, 6, 3, 7);
#else
    const F4 x = even, y = odd;
    for (int k = 0; k < 2; ++k) { a.v.f[2 * k] = x.v.f[k]; a.v.f[2 * k + 1] = y.v.f[k]; b.v.f[2 * k] = x.v.f[k + 2]; b.v.f[2 * k + 1] = y.v.f[k + 2]; }
#endif
}
D3_INLINE F4 shifted(F4 a, F4 b) {  // a1 a2 a3 b0
#if D3_SIMD_SSE2
    F4 r; r.v = _mm_shuffle_ps(a.v, _mm_shuffle_ps(a.v, b.v, 0x0F), 0x89); return r;
#elif D3_SIMD_NEON
    F4 r; r.v = vextq_f32(a.v, b.v, 1); return r;
#elif D3_SIMD_WASM
    F4 r; r.v = wasm_i32x4_shuffle(a.v, b.v, 1, 2, 3, 4); return r;
#else
    F4 r; for (int k = 0; k < 3; ++k) r.v.f[k] = a.v.f[k + 1]; r.v.f[3] = b.v.f[0]; return r;
#endif
}
}  // namespace simd_ext

// Rounds to whole quanta: exact in IEEE arithmetic for |x| < 128.
D3_INLINE float quantized(float x) { return (x + 384.0f) - 384.0f; }
inline double maxd(double a, double b) { return a > b ? a : b; }
// Share of a cell or layer that is its skin, see env_solid.cpp.
constexpr float kSkin = 0.015f, kThinnest = 0.002f;  // m^2 K/W, m
inline double skinShare(float skinDepth, float depth) { return skinDepth < 0.5f * depth ? double(skinDepth) / double(depth) : 1.0; }
constexpr double kFullCell = 448;  // mol/m^3 of gas; above 512 a float no longer holds every quantum
// x in whole quanta, up or down by a throw of dice, so that the mean is right however small x is;
// never more than `most`. The dice are a hash: the same on every machine.
inline double diceQuanta(double x, double most, uint64_t& seed) {
    seed += 0x9E3779B97F4A7C15ULL;
    uint64_t r = seed;
    r = (r ^ (r >> 30)) * 0xBF58476D1CE4E5B9ULL;
    r = (r ^ (r >> 27)) * 0x94D049BB133111EBULL;
    r ^= r >> 31;
    const double q = std::floor(x * 32768.0 + double(r >> 12) / 4503599627370496.0), top = std::floor(most * 32768.0);
    return (q < top ? q : top) / 32768.0;
}
inline double wholeQuanta(double x) { return std::floor(x * 32768.0 + 0.5) / 32768.0; }

// The cell of the point itself and all whose centre is within the radius; wakes the air there if asked to.
template <class F> void Environment::Data::cellsIn(const DVec3& p, float radius, bool wake, F&& fn) {
    int64_t c[3];
    if (!locate(p, c)) return;
    radius = std::isfinite(radius) && radius > 0 ? minf(radius, 40 * h) : 0;
    const int reach = int(std::ceil(radius / h));
    const double hh = double(h), r2 = double(radius) * double(radius);
    for (int64_t z = c[2] - reach; z <= c[2] + reach; ++z)
        for (int64_t y = c[1] - reach; y <= c[1] + reach; ++y)
            for (int64_t x = c[0] - reach; x <= c[0] + reach; ++x) {
                const double dx = (double(x) + 0.5) * hh - p.x, dy = (double(y) + 0.5) * hh - p.y, dz = (double(z) + 0.5) * hh - p.z;
                const bool middle = x == c[0] && y == c[1] && z == c[2];
                if (!middle && dx * dx + dy * dy + dz * dz > r2) continue;
                const int bx = int(x >> 3), by = int(y >> 3), bz = int(z >> 3);
                int b = find(bx, by, bz);
                if (wake && !airAt(b)) { wakeAir(bx, by, bz, nullptr); b = find(bx, by, bz); }
                if (b >= 0) fn(b, cellOf(int(x & 7), int(y & 7), int(z & 7)));
            }
}

}  // namespace d3::phys::dim3
