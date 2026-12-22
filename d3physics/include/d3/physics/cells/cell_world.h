// D3 Physics: the cell world - the "falling sand" layer for rea-box.
//
// A 2D grid; every cell holds exactly one material, a temperature and (for gases) an
// amount of gas. One tick does, in this fixed order:
//   1. movement  - powders fall and pile up, liquids fall and spread, heavier sinks
//                  through lighter, gases rise when lighter and wander;
//   2. levels    - liquid bodies even out their surfaces (communicating vessels);
//      pressure  - gas flows from high pressure (amount x temperature) to low;
//   3. heat      - conduction between neighbours, energy conserved exactly;
//   4. electricity - potentials in conductors between battery terminals, Joule heat;
//   5. matter    - melting, boiling, freezing, burning (a burning cell turns a neighbouring
//                  air cell into flame; without air next to it nothing burns),
//                  contact reactions from a rule table, decay of short-lived cells.
// Everything is deterministic: random choices come from a hash of (x, y, tick, seed),
// never from the order of threads or addresses.
//
// Honest limits: one material per cell (no mixtures inside a cell); burning sets the
// flame temperature by rule instead of from an energy balance (contact rules built from
// d3::chem reactions do conserve energy); conduction uses real conductivities, which at
// centimetre scale is slow - `heatSpeed` speeds it up for play; electricity is direct
// current through resistive cells.
#pragma once

#include <cstdint>
#include <array>
#include <limits>
#include <algorithm>
#include <string>
#include <utility>
#include <vector>

#include "d3/core/registry.h"

namespace d3::phys::cells {

enum class State : uint8_t { Gas, Liquid, Powder, Solid };

struct CellMaterial {
    std::string name;
    State state = State::Gas;
    float density = 1.2f;          // kg/m^3
    float heatCapacity = 1000.0f;  // J/(kg*K)
    float conductivity = 0.026f;   // W/(m*K)
    uint32_t color = 0xFF000000u;  // 0xAARRGGBB
    int flow = 4;                  // liquids: how many cells sideways per tick
    // phase changes
    float hotAt = std::numeric_limits<float>::infinity();   // above: becomes hotTo
    int hotTo = -1;
    float coldAt = -std::numeric_limits<float>::infinity(); // below: becomes coldTo
    int coldTo = -1;
    float latent = 0;              // J/kg that must be absorbed before the hot change happens
    float coldLatent = 0;          // J/kg that must be given up before the cold change happens
    float bornAmount = 1.0f;       // gas amount of a cell that has just become this gas (steam: > 1)
    // burning
    float igniteAt = std::numeric_limits<float>::infinity();
    int burnTo = -1;               // flame material: appears in the air next to a burning cell
    int burnTicks = 1;             // how many flames a cell feeds before it is used up
    int flammability = 0;          // chance per tick (of 255) to catch fire from a touching flame
    // humidity: share of the cell's volume that pores can fill with water (0 = does not get wet)
    float porosity = 0;
    bool wets = false;             // a liquid that soaks into porous neighbours (water)
    bool igniter = false;          // a flame: sets fire to flammable neighbours
    bool oxidizer = false;         // air, oxygen: burning turns such a neighbour into flame
    float bornTemperature = 0;     // a cell that becomes this material is at least this hot (fire)
    // short-lived cells (fire, sparks)
    int life = 0;                  // ticks, 0 = forever
    int decayTo = -1;
    // electricity
    float resistivity = 0;         // ohm*m, 0 = insulator
    float terminal = std::numeric_limits<float>::quiet_NaN();  // battery pole: fixed potential, V
    // machines (rea-box reactor and plant; a game model, not reactor physics)
    float fission = 0;             // W/m^3 of heat at neutron factor 1 (uranium)
    float moderates = 0;           // + neutron factor per such cell within 2 cells (graphite)
    float absorbs = 0;             // - neutron factor per such cell within 2 cells (control rod, times its channel)
    int channel = -1;              // control channel 0..15 that scales absorbs (rods pulled out = 0)
    bool sieve = false;            // solid that lets gas rise through it and holds liquid back
    // carriers: 1 pump (liquids and gases), 2 conveyor (powders). Each cell faces a direction of its
    // own (setDirection, or painted along a stroke) and carries one cell of what it moves.
    int carrier = 0;
    float turbine = 0;             // efficiency 0..1: steam touching it turns to water, the heat becomes energy
    float holdAt = 0;              // K: the cell keeps this temperature (cooler); 0 = off
    // decay (the uranium blast of sand:box): a "decay" cell flies straight on; hitting a cell it
    // destroys it and splits into two that fly 45 degrees apart, one generation older: darker and
    // shorter-lived. Fuel hit by it, or hotter than explodeAt, bursts into decay itself.
    bool decay = false;
    float explodeAt = 0;           // K, 0 = never
    bool stopsDecay = false;       // absorbs decay without being destroyed (control rod, wall)
    // radiation (for the radiation view, probes and sensors; it does not harm anything yet)
    float radiates = 0;            // source strength (uranium 1, corium 2, decay 4)
    float shields = 0.15f;         // share of radiation a cell of it takes away (air 0.02, water 0.35, wall 0.5, lead-like 0.9)
    // placing: a cell painted without a temperature starts at this one (lava hot, liquid nitrogen cold); 0 = ambient
    float placeAt = 0;
    // a tap (sand:box "кран"): learns the first material that touches it (or setSource) and pours it
    // into the gas cells around it every tick, at that material's placing temperature
    bool source = false;
    bool indestructible = false;   // decay, acid and burning leave it as it is
    // variants: one palette item, several kinds picked from a menu (sieve: what it lets through).
    // The kind is kept per cell (variant(), set with setPaintVariant before painting, or setVariant).
    std::vector<std::string> variants;
    // a one-cell battery: + on the side it faces (direction, rotate it like a pump), - on the opposite
    // side; the cells there are joined by a voltage source of this many volts. The sides are not connected.
    float battery = 0;
    float magnet = 0;              // electromagnet: pull per ampere of the current through the cell (CellBodies)
    bool magnetic = false;         // iron and steel: bodies made of it are pulled by electromagnets
    bool hidden = false;           // kept for old saves, not shown in the palette
    // Signals (the light electrics of rea-box: one value per wire, no resistance, one tick per step).
    // logic: 1 wire (one value for all connected wire cells), 2 bus (16 channels in one line), 3 lamp
    // (lit by a live neighbour), 4 switch (on/off, setSwitch), 5 gate (variant: AND OR NOT XOR NAND NOR;
    // inputs on its two sides, NOT from behind, output in front), 6 bus writer (wire behind -> bus channel
    // `variant` in front), 7 bus reader (bus channel behind -> wire in front). A battery whose + side
    // touches a wire makes that wire live.
    int logic = 0;
    float laser = 0;               // W: a laser fires along its direction (8 ways) while a neighbour is live
    bool directional = false;      // keeps a direction (bits 0-2); its variant then lives in bits 4-7 (0..15)
    // Realistic mode (CellParams::realistic): what breaks.
    float strength = 0;            // atm: gas pressure difference across the cell it holds; more and it bursts (0 = never)
    int breaksTo = -1;             // what a burst or cracked cell becomes (-1: air)
    float shockAt = 0;             // K: a temperature difference to a neighbour this large cracks it (glass)
    float burstAt = 0;             // K: thermal runaway (battery): above it the cell bursts into fire and gas
    int burstGas = -1, burstGas2 = -1;  // gases it throws out around itself
    float burstAmount = 6.0f;      // atm of those gases
    float internalR = 0;           // ohm: a battery's own resistance; the current heats the battery
};

struct ContactRule {
    int a = -1, b = -1;        // materials that touch
    int outA = -1, outB = -1;  // what they become (-1: unchanged)
    float minTemperature = 0;  // K, of the hotter of the two
    int chance = 255;          // per tick per touching pair, out of 255
    float heat = 0;            // J per m^3 of cell released into the two cells
};

struct CellParams {
    float cellSize = 0.01f;      // m
    float dt = 1 / 60.0f;        // s per tick
    float ambient = 293.15f;     // K
    float heatSpeed = 1.0f;      // multiplies conduction (1 = physical)
    float pressureFlow = 0.2f;   // share of a pressure difference evened out per pass (<= 0.25)
    int pressurePasses = 8;      // passes per tick: pressure travels this many cells per tick
    int levelMoves = 64;         // liquid cells per connected body moved per tick to even out levels
    bool sleep = true;           // phases skip 16x16 tiles where nothing can change (the result is the same bit for bit)
    // Every n-th tick only (1 = every tick); set by setOptimization, changes behaviour a little:
    int heatEvery = 1, humidityEvery = 1, levelEvery = 1, gasEvery = 1;
    int threads = 1;             // for gas pressure and heat; 0 = all cores. The result is the same bit for bit for any value
    int electricEvery = 4;       // ticks between circuit solves
    // Realistic mode: containers burst under pressure, glass cracks from heat shock, batteries overheat and
    // burst. Off (simple mode): none of that. Melting, boiling and burning are on in both.
    bool realistic = true;
    uint32_t seed = 1;
};

class CellWorld {
public:
    CellWorld(int width, int height);

    CellParams params;

    // ---- materials and rules
    int addMaterial(const CellMaterial& m);
    int findMaterial(const std::string& name) const;
    // After changing a material during play call wakeAll(): sleeping tiles do not notice it otherwise.
    CellMaterial& material(int id) { return mats_[size_t(id)]; }
    void wakeAll() { wakeAll_ = true; }
    const CellMaterial& material(int id) const { return mats_[size_t(id)]; }
    int materialCount() const { return int(mats_.size()); }
    void addRule(const ContactRule& r);
    // The starter set: air, wall, sand, water, ice, steam, oil, wood, fire, smoke, iron,
    // molten iron, copper wire, battery poles, hydrogen, oxygen. Material 0 is always air.
    void addStandardMaterials();

    // ---- cells
    int width() const { return w_; }
    int height() const { return h_; }
    bool inside(int x, int y) const { return x >= 0 && y >= 0 && x < w_ && y < h_; }
    int get(int x, int y) const { return mat_[idx(x, y)]; }
    void set(int x, int y, int material);               // at the material's placing temperature (placeAt), else ambient
    void set(int x, int y, int material, float temperature);
    void fill(int x0, int y0, int x1, int y1, int material);  // inclusive rectangle
    float temperature(int x, int y) const { return temp_[idx(x, y)]; }
    void setTemperature(int x, int y, float t) { if (inside(x, y) && t == t) { temp_[idx(x, y)] = std::max(t, 0.1f); touch(idx(x, y)); } }  // above 0 K
    float pressure(int x, int y) const;
    void setPressure(int x, int y, float atm);
    // Pressure for the view and probes, atm: gas as above; in liquids and powders the weight of
    // what lies above (1 atm on the surface + density * g * depth); solids 0.
    float pressureAt(int x, int y) const;
    // Radiation level 0..: sources (uranium, corium, decay) spread outwards and fade, more in
    // shielding materials; recomputed every 4th tick while there are sources.
    float radiation(int x, int y) const { return inside(x, y) && rad_.size() == mat_.size() ? rad_[idx(x, y)] : 0.0f; }
    // Cells taken by rigid bodies (set by CellBodies): nothing moves into them, and what is in
    // them does not move by itself. Empty mask (the default) changes nothing.
    void clearBlocked() { blocked_.clear(); }
    void setBlocked(int x, int y) { if (blocked_.empty()) blocked_.assign(mat_.size(), 0); if (inside(x, y)) blocked_[idx(x, y)] = 1; }
    bool blocked(int x, int y) const { return !blocked_.empty() && inside(x, y) && blocked_[idx(x, y)]; }
    // Push the content of (x, y) out of the way: it changes place with the first gas cell above
    // that is not blocked (a body sinking into water raises the water). Returns false if none.
    bool displaceUp(int x, int y);
    // A liquid leaves a body sideways: along the row to the nearest side outside the blocked cells,
    // then up that column to the surface (the level beside a sinking body rises). False if no room.
    bool displaceAside(int x, int y);  // gas cells: sets the amount of gas for this pressure at the cell's temperature
    // 0..1: how full the pores of the cell are with water (0 for materials that do not get wet)
    float humidity(int x, int y) const { return moist_[idx(x, y)]; }
    // gas: amount of gas; a wetting liquid: how much of one cell of it is left (it soaks away)
    float amount(int x, int y) const { return amount_[idx(x, y)]; }
    void setHumidity(int x, int y, float h);
    const float* humidities() const { return moist_.data(); }
    // Optimization modes for the game's settings:
    //   0 off    - no sleep: every cell every tick (for exact experiments; slowest);
    //   1 light  - sleep of quiet tiles: the same result bit for bit as "off" (the default);
    //   2 medium - + pressure 4 passes, heat and humidity every 2nd tick, circuits every 8th;
    //   3 strong - + pressure 2 passes, heat and humidity every 4th tick, liquid levels every 2nd;
    //   4 ultra  - + pressure 1 pass, heat and humidity every 8th, levels every 4th, gases move every 2nd tick.
    // 2-4 change behaviour a little (heat spreads in bigger steps, pressure evens out slower).
    void setOptimization(int level);
    int optimization() const { return optimization_; }
    // Direction of a directional cell (pumps, conveyors): 0 up, 1 right, 2 down, 3 left.
    void setDirection(int x, int y, int dir) { if (inside(x, y)) { const CellMaterial& dm = mats_[mat_[idx(x, y)]]; if (dm.laser <= 0) dir &= 3; aux_[idx(x, y)] = uint8_t((aux_[idx(x, y)] & 0xF8) | (dir & 7)); touch(idx(x, y)); signalDirty_ = true; if (mats_[mat_[idx(x, y)]].battery != 0) circuitDirty_ = true; } }
    int direction(int x, int y) const { return inside(x, y) ? (aux_[idx(x, y)] & 7) : 0; }
    // taps: what a source cell pours (-1: nothing learnt yet)
    void setSource(int x, int y, int material);
    // variants (see CellMaterial::variants): new cells of a material with variants get paintVariant
    void setPaintVariant(int v) { paintVariant_ = v & 15; }
    int paintVariant() const { return paintVariant_; }
    void setVariant(int x, int y, int v) {
        if (!inside(x, y)) return;
        const size_t i = idx(x, y);
        const CellMaterial& vm = mats_[mat_[i]];
        if (vm.variants.empty()) return;  // nothing to choose (would overwrite its direction)
        v = std::clamp(v, 0, int(vm.variants.size()) - 1);
        if (vm.directional) aux_[i] = uint8_t((aux_[i] & 0x0F) | ((v & 15) << 4));
        else aux_[i] = uint8_t((aux_[i] & 0xF8) | (v & 7));
        touch(i); signalDirty_ = true;
    }
    int variant(int x, int y) const {
        if (!inside(x, y)) return 0;
        const size_t i = idx(x, y);
        if (mats_[mat_[i]].variants.empty()) return 0;
        return mats_[mat_[i]].directional ? (aux_[i] >> 4) : (aux_[i] & 7);
    }
    // signals: value of a wire (0/1) or the 16 channels of a bus; lamps and lasers: lit; switches
    int signal(int x, int y) const { return inside(x, y) ? int(sig_[idx(x, y)]) : 0; }
    bool lit(int x, int y) const;
    void setSwitch(int x, int y, bool on);
    bool switchOn(int x, int y) const { return inside(x, y) && mats_[mat_[idx(x, y)]].logic == 4 && (aux_[idx(x, y)] & 8) != 0; }
    struct Beam { int x0, y0, x1, y1; };
    const std::vector<Beam>& beams() const { return beams_; }  // lasers fired in the last tick
    int sourceMaterial(int x, int y) const;
    // Speed of a carrier: moves every (slow + 1) ticks, slow 0..15 (0 = one cell per tick).
    void setSlowness(int x, int y, int slow) { if (inside(x, y) && mats_[mat_[idx(x, y)]].carrier > 0) { aux_[idx(x, y)] = uint8_t((aux_[idx(x, y)] & 0x0F) | ((slow & 15) << 4)); touch(idx(x, y)); } }
    int decayGeneration(int x, int y) const { return inside(x, y) ? (aux_[idx(x, y)] >> 4) & 7 : 0; }
    int carried(int x, int y) const { return inside(x, y) ? int(carry_[idx(x, y)]) - 1 : -1; }  // material inside a carrier, -1 none
    // Paint a straight stroke of `radius`; directional materials face along the stroke (the
    // dominant axis), so a drag right lays pumps facing right, then a drag up turns the corner.
    int paintStroke(int x0, int y0, int x1, int y1, int radius, int material);
    // Machines: control channels (0..1; a control rod absorbs `absorbs * value`), energy made by
    // turbines (J per metre of depth) and the power of the last tick (W per metre).
    void setControl(int channel, float value) { if (channel >= 0 && channel < 16) control_[size_t(channel)] = value; }
    float control(int channel) const { return channel >= 0 && channel < 16 ? control_[size_t(channel)] : 0.0f; }
    double energyMade() const { return energy_; }
    double power() const { return power_; }
    // neutron factor at a uranium cell (for a probe tool); 0 elsewhere
    float neutronFactor(int x, int y) const;
    // For smooth drawing: per cell (dx, dy) of where its content was before the last tick
    // (0, 0: did not move; jumps over 8 cells, e.g. liquid levelling, are reported as 0).
    const int8_t* motion() const { return motion_.data(); }
    // For decorative detail at high zoom: a rectangle of interest; cells inside it that changed
    // state (melted, boiled, froze, burnt...) in the last tick are listed. Has no effect on the world.
    struct StateEvent { int x, y, from, to; };
    void setFocus(int x0, int y0, int x1, int y1) { fx0_ = x0; fy0_ = y0; fx1_ = x1; fy1_ = y1; }
    const std::vector<StateEvent>& stateEvents() const { return events_; }   // gas cells: amount * T / ambient, in "atmospheres"; others 0
    float potential(int x, int y) const { return float(volt_[idx(x, y)]); }  // V
    float current(int x, int y) const { return cur_[idx(x, y)]; }            // A through the cell

    // Disc brush: every cell within `radius` cells of (x, y). Returns how many cells were set.
    int paint(int x, int y, int radius, int material);
    // Raw fields for drawing on a GPU: width * height values, row y = 0 (the bottom) first.
    const uint8_t* materials() const { return mat_.data(); }
    const float* temperatures() const { return temp_.data(); }
    // The rectangle of cells whose material changed since the last call (inclusive); false: none.
    bool takeDirty(int& x0, int& y0, int& x1, int& y1);
    // Save and load the whole field: binary, little-endian, with a format version. A loaded world
    // continues bit for bit like the saved one. Materials are not stored, only their names: load()
    // fails if this world's material table differs (size of the field may differ: it is resized).
    static constexpr uint32_t kSaveVersion = 5;  // 2: humidity per cell; 3: directions and loads of carriers; 4: signals; 5: controls, energy, optimization (older versions still load)
    std::vector<uint8_t> save() const;
    bool load(const uint8_t* data, size_t size, std::string* error = nullptr);

    // Which parts of a tick run (all by default).
    enum Phase : uint32_t { Move = 1, Level = 2, Pressure = 4, Heat = 8, Electric = 16, Matter = 32, Humidity = 64, Rules = 128, Machines = 256, AllPhases = 511 };  // Rules: contact rules (reactions) apart from phase changes and burning
    uint32_t phases = AllPhases;

    void tick();
    void run(int ticks) { for (int i = 0; i < ticks; ++i) tick(); }
    long ticks() const { return tick_; }

    // ---- read-outs
    int count(int material) const;
    double mass() const;          // kg per metre of depth
    double heatEnergy() const;    // J per metre of depth: sum of C * T
    uint64_t stateHash() const;
    void registerProperties(PropertyRegistry& reg, const std::string& prefix);

private:
    size_t idx(int x, int y) const { return size_t(y) * size_t(w_) + size_t(x); }
    uint32_t rnd(int x, int y, uint32_t salt) const;
    float cellHeat(int m) const { return mats_[size_t(m)].density * mats_[size_t(m)].heatCapacity; }  // J/(m^3*K)
    void become(size_t i, int material);
    void swapCells(size_t a, size_t b);
    void swapCells(size_t a, int xa, int ya, size_t b, int xb, int yb);
    void move();
    void levelLiquids();
    void flowPressure();
    void conduct();
    void soak();
    void electric();
    void signals();
    void burstCell(size_t i);
    void matter();

    int w_, h_;
    std::vector<CellMaterial> mats_;
    struct Hot { float density, cap, conductivity, porosity, hotAt, coldAt; int flow; State state; uint8_t flags; uint8_t unused[2]; };  // cap: J/(m^3*K)
    enum : uint8_t { kElectric = 1, kMachine = 2, kSignal = 4, kConducts = 8, kWets = 16, kPorous = 32, kBurns = 64 };
    std::vector<Hot> hot_, hotNew_;
    std::vector<uint8_t> reacts_, ruled_;    // per pair of materials: a rule in either order; per material: any rule
    std::vector<float> pairs_;               // conduct(): J/(m^3*K) per tick over a link, per pair of materials
    float pairsFor_ = -1;                    // the base value pairs_ was made for
    bool inTick_ = false, rulesKnown_ = false, electricListed_ = false, loadsSeen_ = false, signalsSeen_ = false, blockedSeen_ = false;
    void refreshHot();
    void refreshRules();
    std::vector<ContactRule> rules_;
    std::vector<int> ruleOf_;  // materialCount x materialCount -> rule index, -1 = none
    std::vector<uint8_t> mat_;
    std::vector<float> temp_, amount_, cur_, scratch_, acc_, vflow_, zeroRow_, moist_;
    std::vector<int8_t> motion_;
    std::vector<uint8_t> movedRows_;         // rows of motion_ that are not all zero
    std::vector<uint8_t> blocked_;
    std::vector<float> rad_;
    void radiate();
    std::array<float, 16> control_{1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1};
    double energy_ = 0, power_ = 0;
    std::vector<int> machineCells_, pumpQueue_;
    std::vector<uint8_t> pumpSeen_;
    bool machinesDirty_ = true;
    void machines();
    static bool isMachine(const CellMaterial& m) { return m.radiates > 0 || m.fission > 0 || m.carrier > 0 || m.turbine > 0 || m.holdAt > 0 || m.sieve || m.decay || m.explodeAt > 0 || m.source || m.strength > 0 || m.shockAt > 0 || m.burstAt > 0; }
    static bool isElectric(const CellMaterial& m) { return m.resistivity > 0 || m.terminal == m.terminal || m.battery != 0; }
    void decays();
    void burst(size_t i);
    int decayCount_ = 0;
    bool wakeAll_ = false;
    long lastSolve_ = -1;
public:
    int decayParticles() const { return decayCount_; }   // decay cells after the last tick
    static constexpr int kMaxDecay = 20000;               // no more splitting above this many
    static constexpr int kDecayGenerations = 5;
private:
    void carriers();
    bool carrierMove(size_t i, int depth);
    std::vector<uint8_t> aux_;        // per cell: bits 0-2 direction (0 up, 1 right, 2 down, 3 left; 8 ways for lasers), bits 4-7 speed
    std::vector<uint8_t> carry_;      // carriers: material carried + 1, 0 = empty; taps: what they pour + 1
    int paintVariant_ = 0;
    std::vector<float> carryTemp_, carryAmt_;
    std::vector<uint32_t> carryDone_; // tick of the last move in or out (one step per tick)
    std::vector<uint8_t> carryVisit_;
    // tile sleep for move(): 16x16 tiles; a tile is processed if it or a neighbour changed since
    // the last tick (material, temperature, gas amount, blocked), or if it holds gas that may mix
    // at random; tiles are woken at once when an awake cell writes into them
    static constexpr int kTile = 16;
    int tilesX_ = 0, tilesY_ = 0;
    bool inMove_ = false, moveSkipped_ = false;
    int optimization_ = 1;
    float heatStep_ = 1.0f;
    std::vector<uint8_t> awake_, restless_, changedTile_, snapMat_, snapBlk_;
    std::vector<float> snapTemp_, snapAmt_, porosityOf_;
    std::vector<uint8_t> zeroRowBytes_, wetsOf_;
    std::vector<uint8_t> lookAt_;            // tiles written without touch()
    void wakeAround(int x, int y) {
        const int tx = x / kTile, ty = y / kTile;
        for (int b = std::max(ty - 1, 0); b <= std::min(ty + 1, tilesY_ - 1); ++b)
            for (int a = std::max(tx - 1, 0); a <= std::min(tx + 1, tilesX_ - 1); ++a) awake_[size_t(b * tilesX_ + a)] = 1;
    }
    void prepareSleep();
    // every write to a cell marks its tile: phases that sleep need to know what changed this
    // tick and the last one (see conduct)
    std::vector<uint8_t> touchedNow_, touchedPrev_, heatHit_, heatHitPrev_, soakHit_, soakHitPrev_, presHit_, presHitPrev_, matterHit_, matterHitPrev_, matterAwake_, rowUsed_, rowWas_, maskA_, maskB_;
    bool inMatter_ = false;
    void phaseMasks(const std::vector<uint8_t>& hitPrev);  // maskA_: compute, maskB_: apply
    void touch(size_t i) {
        if (touchedNow_.empty()) return;
        const int y = int(i / size_t(w_));
        touch(int(i - size_t(y) * size_t(w_)), y);
    }
    void touch(int x, int y) {
        if (touchedNow_.empty()) return;
        const int tx = x / kTile, ty = y / kTile;
        touchedNow_[size_t(ty * tilesX_ + tx)] = 1;
        if (inMatter_)  // a write during matter(): cells after it in the scan may react to it this tick
            for (int b = std::max(ty - 1, 0); b <= std::min(ty + 1, tilesY_ - 1); ++b)
                for (int a = std::max(tx - 1, 0); a <= std::min(tx + 1, tilesX_ - 1); ++a) matterAwake_[size_t(b * tilesX_ + a)] = 1;
    }
    // out = tiles in `in` and their 8 neighbours
    void dilate(const std::vector<uint8_t>& in, std::vector<uint8_t>& out) const;
public:
    int awakeTiles() const;  // tiles processed by movement in the last tick (all, when sleep is off)
    int tileCount() const { return tilesX_ * tilesY_; }
private:
    std::vector<StateEvent> events_;
    int fx0_ = 0, fy0_ = 0, fx1_ = -1, fy1_ = -1;
    std::vector<uint8_t> gas_, rowLive_, rowHit_, quiet_;  // flowPressure: gas mask, rows to visit, rows with flow
    std::vector<double> volt_;
    std::vector<uint16_t> sig_;       // signals: wire 0/1, bus channels, gate and switch outputs
    bool signalDirty_ = true;
    std::vector<int> wireNet_, sigDevices_, sigWires_;
    std::vector<uint16_t> netNext_;
    std::vector<Beam> beams_;
    std::vector<uint16_t> life_;
    std::vector<uint32_t> stamp_;
    std::vector<int> nodes_;
    std::vector<uint32_t> label_;
    std::vector<std::pair<int, int>> tops_;
    struct Body { int seed, firstRef; bool valid; };             // connected cells of one liquid; seed: the first in scan order
    struct Ref { int body, tile, nextInTile, nextOfBody; };      // a body lies in or touches a tile
    struct Run { int y, a, b; };                                 // cells a <= x < b of a row
    std::vector<Body> bodies_;
    std::vector<Ref> refs_;
    std::vector<Run> runs_;
    std::vector<int> tileRefs_, conductors_, batteries_;
    std::vector<uint32_t> tileSeen_;
    std::vector<uint8_t> levelScan_;
    uint32_t labelBase_ = 1;                                     // label of a cell = this + number of its body
    int levelMovesUsed_ = 0;
    bool voltsSeen_ = true;
    void dropBodies(int tile, int after);
    bool levelKnown_ = false;
    std::vector<uint8_t> levelDirty_;        // tiles changed since the last levelLiquids()
    struct Span { int a, b; };               // cells a <= x < b of a row
    std::vector<Span> need_, was_, hitSpan_; // flowPressure(): links that may be out of balance, that hold values, that carried gas
    bool gasKnown_ = false;
    std::vector<double> cgX_, cgR_, cgP_, cgAp_, cgB_, cgDiag_;
    bool circuitDirty_ = true;
    int dx0_ = 1 << 30, dy0_ = 1 << 30, dx1_ = -1, dy1_ = -1;  // changed-material rectangle
    void dirty(size_t i) {
        const int y = int(i / size_t(w_));
        dirty(int(i - size_t(y) * size_t(w_)), y);
    }
    void dirty(int x, int y) {
        if (x < dx0_) dx0_ = x;
        if (x > dx1_) dx1_ = x;
        if (y < dy0_) dy0_ = y;
        if (y > dy1_) dy1_ = y;
    }
    long tick_ = 0;
};

}  // namespace d3::phys::cells
