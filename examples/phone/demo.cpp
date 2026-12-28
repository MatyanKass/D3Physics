// D3 Physics in a web page: the simulation side. index.html draws what this file tells it.
// Built by tools/build_demo.sh into one HTML file that works offline.
#include <algorithm>
#include <bit>
#include <cmath>
#include <functional>
#include <memory>
#include <vector>

#include "d3/core/detmath.h"
#include "d3/physics/d3/fracture.h"
#include "d3/physics/d3/simulation.h"
#include "d3/physics/d3/ragdoll.h"
#include "d3/physics/d3/vehicle.h"
#include "d3/physics/d3/wet3d.h"
#include "d3/physics/d3/world.h"

#define EX(name) extern "C" __attribute__((export_name(#name)))

using namespace d3;
using namespace d3::phys::dim3;

namespace {

constexpr float kDt = 1 / 60.0f;
constexpr int kSide = 257;
constexpr float kCell = 2;
enum Look : uint8_t { kRoad = 1, kGrass, kBox, kBrick, kGlass, kMetal, kConcrete, kCone, kDummy, kBall, kCloth, kStone };

float smooth(float a, float b, float x) { const float t = std::clamp((x - a) / (b - a), 0.0f, 1.0f); return t * t * (3 - 2 * t); }

// The track: distance of the centre line from the middle of the map, by direction.
float lineAt(float a) { return 135 + 32 * det::sin(2 * a) + 16 * det::sin(3 * a + 1); }
float roadHeight(float a) { return 2.5f + 2.5f * det::sin(2 * a + 0.6f); }
// A pond in the yard, 32 m square: deep in the east, a flat beach in the west where the waves run up.
constexpr float kPondX = 34, kPondZ = -38, kPondLevel = -0.3f, kPondHalf = 16;
float pondAt(float x, float z) {
    x -= kPondX; z -= kPondZ;
    const float a = (x + 0.5f) / 16.5f, b = z / 15.0f, bowl = -2.6f * (1 - smooth(0.45f, 1, std::sqrt(a * a + b * b))), beach = std::min(0.0f, -0.07f * (x + 16.5f));
    const float t = std::clamp(0.5f + (bowl - beach) / 0.6f, 0.0f, 1.0f);   // the higher one, with a round edge
    return std::min(0.0f, beach + (bowl - beach) * t + 0.15f * t * (1 - t) * (t < 1 && t > 0 ? 1.0f : 0.0f));
}
struct Rock { float x, z, r, sink; };   // from the middle of the pond; m
constexpr Rock kRocks[] = {{-9.2f, 1.6f, 0.85f, 0.25f}, {-8.0f, 3.1f, 0.6f, 0.2f}, {-10.4f, -4.4f, 0.55f, 0.15f}, {-6.6f, -6.2f, 1.1f, 0.3f}, {-11.6f, 5.8f, 0.45f, 0.12f}, {-5.6f, 6.4f, 0.95f, 0.1f}};
constexpr float kFireX = -16, kFireZ = -38;
struct Ground { float height, side, along; };  // m; m from the centre line (outwards positive); m along it, roughly
Ground groundAt(float x, float z) {
    const float r = std::sqrt(x * x + z * z), a = det::atan2(z, x), line = lineAt(a), d = r - line;
    const float road = roadHeight(a) * smooth(70, 95, r);
    const float hills = 9 * smooth(12, 90, d) * (1 + 0.6f * det::sin(x * 0.031f) * det::cos(z * 0.027f) + 0.4f * det::sin(x * 0.07f + z * 0.05f));
    return {road + hills + pondAt(x, z), d, a * line};
}

// The terrain between its corners, 2 m apart, as the height field has it.
float bedAt(double x, double z) {
    const float gx = float(x) / kCell, gz = float(z) / kCell, x0 = std::floor(gx), z0 = std::floor(gz), u = gx - x0, v = gz - z0;
    auto h = [](float i, float j) { return groundAt(i * kCell, j * kCell).height; };
    return (h(x0, z0) * (1 - u) + h(x0 + 1, z0) * u) * (1 - v) + (h(x0, z0 + 1) * (1 - u) + h(x0 + 1, z0 + 1) * u) * v;
}

// A place inside a car where the pond is not drawn: a box in the frame of the body, its floor floorX, floorZ times as wide
// as its top (more than 1: wider, as under a greenhouse). vessel: whose water stands there instead, an index into the car's
// list of hollows, -1: none. For the picture only, the physics does not know of them.
struct DryBox { Vec3 centre, half; float floorX = 1, floorZ = 1; int vessel = -1; };

struct Demo {
    Simulation sim;
    World& w = sim.world;
    Fracture* f = nullptr;
    std::vector<int> cloths;
    double tide = 0;         // s, of the wave maker
    Vehicle car;
    Wetness wet;             // water on the car, for the picture
    bool wetFits = false;    // its map lies on this car
    std::vector<int> hollows;   // vessels of the car
    std::vector<Ragdoll> dolls;
    std::vector<uint8_t> down;
    int preset = 0;
    std::vector<int> boxes;  // what the buttons threw in, the oldest go first
};
std::unique_ptr<Demo> demo;
uint64_t demoSteps = 0;
std::vector<float> items, hullOut, info(32), terrain, sparks;

// The program around this file may have shapes that fit its drawings better (examples/native/fit.h). Empty in the browser.
struct Fit {
    std::function<int(World&, VehicleDef&, int preset, const BodyDef&)> car;            // the body, -1: the usual boxes
    std::function<std::shared_ptr<const Hull>(const char* what, float size)> hull;      // null: the usual one
    std::function<std::vector<VesselDef>(int preset)> hollows;                          // of its cars; none: the usual ones
    std::function<std::vector<DryBox>(int preset)> dry;                                 // inside the drawn shell; none: the usual boxes
    std::function<std::vector<std::pair<int, int>>()> others;                           // body and preset of the other cars
} fit;
std::shared_ptr<const Hull> fitted(const char* what, float size, std::shared_ptr<const Hull> usual) {
    auto h = fit.hull ? fit.hull(what, size) : nullptr;
    return h ? h : usual;
}
int presets() { return fit.car ? 10 : 7; }   // the last three are only known to the program around

int add(Demo& d, BodyType type, Vec3 p, Vec3 half, Look look, float density, float turn = 0) {
    BodyDef b;
    b.type = type; b.position = p; b.density = density; b.material = look;
    b.rotation = axisAngle({0, 1, 0}, turn);
    b.friction = look == kGlass ? 0.4f : 0.6f;
    return d.w.addBox(b, half);
}

// Cabin, engine and boot take in water through the gaps around the doors; a car floats at first and then goes down.
void fillCar(Demo& d) {
    if (!d.sim.has(Part::Water)) return;
    WaterSurface& water = d.sim.water();
    for (int v : d.hollows) water.removeVessel(v);
    d.hollows.clear();
    std::vector<VesselDef> list;
    if (fit.hollows) list = fit.hollows(d.preset);
    if (list.empty()) {
        const ChassisDef& c = d.car.def.chassis;
        const auto room = [&](Vec3 at, Vec3 half) {
            VesselDef v; v.centre = at; v.half = half * 0.95f; v.enclosed = true;
            for (int i = 0; i < 4; ++i) v.leaks[i] = {at + Vec3{(i & 1 ? 1 : -1) * half.x, -half.y, (i & 2 ? 0.5f : -0.5f) * half.z}, 0.05f, 0};
            list.push_back(v);
        };
        room(c.offset, c.half);
        if (c.cabinHalf.x > 0) room(c.cabinOffset, c.cabinHalf);
    }
    for (VesselDef& v : list) { v.body = d.car.body(); d.hollows.push_back(water.addVessel(v)); }
}

void placeCar(Demo& d, int preset, Vec3 at, Quat turn) {
    if (d.car.body() >= 0) d.w.destroyBody(d.car.body());
    VehicleDef def = vehiclePreset(VehiclePreset(std::min(preset, 6)));
    BodyDef where; where.position = at; where.rotation = turn;
    const int body = fit.car ? fit.car(d.w, def, preset, where) : -1;
    auto surfaces = std::make_shared<SurfaceTable>();
    surfaces->of[kGrass] = {0.72f, 1.1f, 0.03f, 0};
    def.surfaces = surfaces;
    d.car = body >= 0 ? Vehicle(d.w, def, body) : Vehicle(d.w, def, at, turn);
    d.preset = preset;
    d.wetFits = false;
    fillCar(d);
}

// The water over the terrain and the fixed stones. A device that cannot keep up gets larger cells.
// The water that is there goes over into the new grid: level and current.
void makePond(Demo& d, float cell) {
    std::vector<float> old;
    std::vector<Vessel> vessels;
    int was = 0;
    if (d.sim.has(Part::Water)) {
        const WaterSurface& w = d.sim.water();
        vessels = w.vessels();
        was = w.nx(); w.copyFlow(old);
        for (int j = 0; j < was; ++j) for (int i = 0; i < was; ++i) {   // the water itself, without what bodies displace
            float* o = &old[size_t(j * was + i) * 4];
            o[1] = w.depth(i, j); o[0] = float(w.ground(i, j)) + o[1];
        }
    }
    d.sim.remove(Part::Water);
    WaterDesc wd; wd.origin = {kPondX, 0, kPondZ}; wd.cell = cell; wd.nx = wd.nz = int(2 * kPondHalf / cell); wd.maxDrops = 3000;
    WaterSurface& water = d.sim.water(wd);
    // The same places every time and slow to work out, so kept for each cell size. Only exact cell centres use the table.
    static std::vector<std::pair<int, std::vector<float>>> grounds;
    const int side = wd.nx;
    const double left = kPondX - double(side) * cell / 2, top = kPondZ - double(side) * cell / 2, step = cell;
    auto known = std::find_if(grounds.begin(), grounds.end(), [&](const auto& g) { return g.first == side; });
    if (known == grounds.end()) {
        std::vector<float> h;
        for (int j = 0; j < side; ++j) for (int i = 0; i < side; ++i) h.push_back(bedAt(left + (i + 0.5) * step, top + (j + 0.5) * step));
        grounds.emplace_back(side, std::move(h)); known = grounds.end() - 1;
    }
    water.setGround([=, heights = known->second](double x, double z) {
        const int i = int(std::floor((x - left) / step)), j = int(std::floor((z - top) / step));
        if (i >= 0 && j >= 0 && i < side && j < side && x == left + (i + 0.5) * step && z == top + (j + 0.5) * step) return double(heights[size_t(j * side + i)]);
        return double(bedAt(x, z));
    });
    QueryFilter stones;
    for (int j = 0; j < wd.nz; ++j) for (int i = 0; i < wd.nx; ++i) {
        const float x = (float(i) + 0.5f) * cell - kPondHalf, z = (float(j) + 0.5f) * cell - kPondHalf;
        for (const Rock& r : kRocks) {
            if ((x - r.x) * (x - r.x) + (z - r.z) * (z - r.z) > 2 * r.r * r.r) continue;
            const RayHit hit = d.w.raycast({double(kPondX + x), 3, double(kPondZ + z)}, {0, -6, 0}, stones);
            if (hit.hit && hit.material == kStone && d.w.bodyType(hit.body) == BodyType::Static) water.setGround(i, j, hit.point.y);
        }
    }
    water.fillLake(kPondX, kPondZ, kPondLevel);
    for (int j = 0; was > 0 && j < wd.nz; ++j) for (int i = 0; i < wd.nx; ++i) {
        const float fx = (float(i) + 0.5f) * float(was) / float(wd.nx) - 0.5f, fz = (float(j) + 0.5f) * float(was) / float(wd.nz) - 0.5f;
        float y = 0, u = 0, v = 0, all = 0;
        for (int q = 0; q < 4; ++q) {
            const int a = std::clamp(int(std::floor(fx)) + (q & 1), 0, was - 1), b = std::clamp(int(std::floor(fz)) + (q >> 1), 0, was - 1);
            const float* o = &old[size_t(b * was + a) * 4], g = (1 - std::fabs(fx - float(a))) * (1 - std::fabs(fz - float(b)));
            if (o[1] > 0.003f && g > 0) { y += g * o[0]; u += g * o[2]; v += g * o[3]; all += g; }
        }
        const double x = kPondX - kPondHalf + (double(i) + 0.5) * double(cell), z = kPondZ - kPondHalf + (double(j) + 0.5) * double(cell);
        const float want = all > 0.2f ? std::max(0.0f, y / all - float(water.ground(i, j))) : 0.0f;
        water.addWater(x, z, (want - water.depth(i, j)) * cell * cell);
        if (want > 0.01f) water.push(x, z, 0.4f * cell, {u / all, 0, v / all});
    }
    water.params.air = true; water.params.breaking = true; water.params.bowWave = 1; water.params.maxSubsteps = 2;
    water.params.livingSpray = true;
    water.params.bowSpray = 0.25f;
    water.params.damping = 0.08f;
    std::vector<int> cars;
    for (size_t i = 0; i < vessels.size(); ++i) {   // with the water in them
        const int v = vessels[i].alive ? water.addVessel(vessels[i].def) : -1;
        if (v < 0) continue;
        water.giveVessel(v, int64_t(double(vessels[i].volume) / water.unitVolume()));
        if (std::find(d.hollows.begin(), d.hollows.end(), int(i)) != d.hollows.end()) cars.push_back(v);
    }
    d.hollows = cars;
}

// An open boat of boards.
void addBoat(Demo& d, Vec3 at, float turn) {
    const Vec3 half{0.5f, 0.2f, 1.2f};   // of the hollow
    const float t = 0.025f;
    BodyDef b; b.position = at; b.rotation = axisAngle({0, 1, 0}, turn); b.material = kBox;
    const int body = d.w.createBody(b);
    ShapeDef s; s.density = 550; s.material = kBox;
    const auto board = [&](Vec3 p, Vec3 h) { s.position = p; d.w.attachBox(body, s, h); };
    board({0, -half.y - t, 0}, {half.x + 2 * t, t, half.z + 2 * t});
    for (float q : {-1.0f, 1.0f}) { board({q * (half.x + t), 0, 0}, {t, half.y, half.z + 2 * t}); board({0, 0, q * (half.z + t)}, {half.x, half.y, t}); }
    VesselDef v; v.body = body; v.half = half;
    d.sim.water().addVessel(v);
}

void build(int preset) {
    demo = std::make_unique<Demo>();
    Demo& d = *demo;
    {
        std::vector<float> h;
        std::vector<uint8_t> m;
        for (int z = 0; z < kSide; ++z) for (int x = 0; x < kSide; ++x) h.push_back(groundAt((float(x) - 128) * kCell, (float(z) - 128) * kCell).height);
        for (int z = 0; z + 1 < kSide; ++z) for (int x = 0; x + 1 < kSide; ++x) {
            const float px = (float(x) - 127.5f) * kCell, pz = (float(z) - 127.5f) * kCell;
            const float r = std::sqrt(px * px + pz * pz);
            m.push_back(std::fabs(groundAt(px, pz).side) < 8 || r < 66 ? kRoad : kGrass);
        }
        BodyDef b; b.type = BodyType::Static;
        d.w.addHeightField(b, makeHeightField(kSide, kSide, kCell, h, m));
    }
    d.f = &d.sim.fracture();
    d.sim.governor.params.fixed = -1;   // this is a demo of one device: let it adapt
    d.sim.governor.params.budgetMs = 9;
    Fracture& f = *d.f;
    f.params.maxDebris = 250;
    f.params.maxPiecesPerHit = 20;
    // brick walls
    for (int i = 0; i < 3; ++i) {
        BodyDef b; b.type = BodyType::Static; b.position = {-24.0 + 12 * i, 0, 8}; b.material = kBrick;
        BreakableDef how = f.brickWork();
        const int wall = f.addBrickWall(b, 5, 2.2f, {0.25f, 0.11f, 0.12f}, how);
        (void)wall;
    }
    // panes of glass, one behind the other, and a thick block that bends the picture
    for (int i = 0; i < 5; ++i) {
        const int g = add(d, BodyType::Static, {24, 1.25f, 4.0f + 5 * float(i)}, {1.8f, 1.25f, 0.03f}, kGlass, 2500);
        f.makeBreakable(g, kFractureGlass);
    }
    { BodyDef b; b.position = {14, 1.2, 26}; b.density = 2500; b.material = kGlass; d.w.addSphere(b, 1.2f); }
    f.makeBreakable(add(d, BodyType::Dynamic, {17.5f, 1, 26}, {0.35f, 1, 0.35f}, kGlass, 2500, 0.5f), kFractureGlass);
    // concrete columns that carry a slab
    {
        std::vector<PieceDef> p;
        for (int sx : {-1, 1}) for (int sz : {-1, 1}) for (int y = 0; y < 3; ++y) { PieceDef q; q.position = {2.6f * float(sx), 0.5f + float(y), 1.6f * float(sz)}; q.half = {0.25f, 0.5f, 0.25f}; p.push_back(q); }
        for (int x = -1; x <= 1; ++x) for (int z = 0; z < 2; ++z) { PieceDef q; q.position = {2.0f * float(x), 3.15f, float(z) * 2 - 1}; q.half = {1, 0.15f, 1}; p.push_back(q); }
        for (PieceDef& q : p) q.surface = kConcrete;
        BodyDef b; b.type = BodyType::Static; b.position = {0, 0, 34}; b.material = kConcrete;
        BreakableDef how; how.material = kFractureConcrete;
        f.addStructure(b, p, how);
    }
    // a pyramid, a tower of crates, dominoes, barrels
    for (int row = 0; row < 9; ++row) for (int i = 0; i < 9 - row; ++i) add(d, BodyType::Dynamic, {-30 + 0.82f * (float(i) + 0.5f * float(row)), 0.4f + 0.8f * float(row), 26}, {0.4f, 0.4f, 0.4f}, kBox, 200);
    for (int i = 0; i < 24; ++i) add(d, BodyType::Dynamic, {-44 + 0.8f * float(i), 0.8f, -14 - 0.02f * float(i * i)}, {0.1f, 0.8f, 0.4f}, kBox, 300);
    const auto barrel = fitted("barrel", 1, makeCylinderHull(0.3f, 0.45f, 14));
    for (int i = 0; i < 12; ++i) { BodyDef b; b.position = {30 + 0.7 * (i % 4), 0.45 + 0.9 * (i / 4), -12}; b.density = 250; b.material = kMetal; d.w.addHull(b, barrel); }
    const auto cone = fitted("cone", 1, makeConeHull(0.2f, 0.6f, 10));
    for (int i = 0; i < 9; ++i) { BodyDef b; b.position = {4.0 * (i % 2) - 2, 0.15, -30.0 + 5 * i}; b.density = 60; b.material = kCone; d.w.addHull(b, cone); }
    // ramps
    const Vec3 wedge[] = {{-2.5f, 0, -4}, {2.5f, 0, -4}, {-2.5f, 0, 4}, {2.5f, 0, 4}, {-2.5f, 1.7f, 4}, {2.5f, 1.7f, 4}};
    const auto ramp = fitted("ramp", 1, buildHull(wedge, 6));
    for (int i = 0; i < 2; ++i) { BodyDef b; b.type = BodyType::Static; b.position = i ? DVec3{-30, 0, 10} : DVec3{42, 0, 10}; b.material = kMetal; d.w.addHull(b, ramp); }
    // the pond, a ramp into it, stones on the beach, things that float
    {
        uint32_t seed = 7;
        auto rnd = [&seed](float lo, float hi) { seed = seed * 1664525u + 1013904223u; return lo + (hi - lo) * float(seed >> 8) / 16777216.0f; };
        auto stone = [&](float r, float flat) {   // points on a dented egg
            std::vector<Vec3> p;
            for (int i = 0; i < 26; ++i) {
                const float y = 1 - 2 * (float(i) + 0.5f) / 26, a = 2.3999632f * float(i), s = std::sqrt(1 - y * y), k = rnd(0.86f, 1.06f) * r;
                p.push_back({k * s * det::cos(a) * 1.25f, k * y * flat, k * s * det::sin(a)});
            }
            return fitted("stone", r, buildHull(p.data(), int(p.size())));
        };
        for (const Rock& r : kRocks) {
            BodyDef b; b.type = BodyType::Static; b.material = kStone; b.rotation = axisAngle({0, 1, 0}, r.x * 3 + r.z);
            b.position = {double(kPondX + r.x), double(bedAt(double(kPondX + r.x), double(kPondZ + r.z)) + r.r * 0.45f - r.sink), double(kPondZ + r.z)};
            d.w.addHull(b, stone(r.r, 0.75f));
        }
        for (int i = 0; i < 12; ++i) {
            BodyDef b; b.density = 2500; b.friction = 0.8f; b.material = kStone; b.rotation = axisAngle({0, 1, 0}, rnd(0, 6));
            const float x = kPondX + rnd(-12.6f, -9.5f), z = kPondZ + rnd(-8, 8), r = rnd(0.1f, 0.24f);
            b.position = {double(x), double(bedAt(double(x), double(z)) + r * 0.7f), double(z)};
            d.w.addHull(b, stone(r, 0.7f));
        }
        makePond(d, 0.125f);
        BodyDef b; b.type = BodyType::Static; b.position = {kPondX + 3, 0, kPondZ - 20}; b.material = kMetal;
        d.w.addHull(b, ramp);
        for (int i = 0; i < 5; ++i) add(d, BodyType::Dynamic, {kPondX + 1.6f * float(i) - 1, 0.4f, kPondZ + 6 - float(i % 2)}, {0.4f, 0.4f, 0.4f}, kBox, 300, 0.4f * float(i));
        add(d, BodyType::Dynamic, {kPondX + 5, 0.2f, kPondZ - 4}, {1.5f, 0.15f, 1}, kBox, 450, 0.3f);
        addBoat(d, {kPondX + 1, 0.05f, kPondZ - 8.5f}, 1.1f);
    }
    // a camp fire: a gas burner with crates around it that catch fire
    {
        EnvParams ep; ep.cellSize = 0.25f; ep.maxBricks = 16;
        ep.wind = {1.0f, 0, 0.4f};
        // One tick over four steps: a third of the cost, the same flame. Two cycles always: with the one that lower quality
        // takes by itself the air gets faster and needs more sub-steps, and the whole costs more, not less.
        ep.stepsPerTick = 4; ep.pressureCycles = 2;
        Environment& air = d.sim.air(ep);
        EnvSource gas; gas.position = {kFireX, 0.35, kFireZ}; gas.radius = 0.35f; gas.gas = "CH4"; gas.moles = 0.09f;   // about 70 kW
        air.addSource(gas);
        air.ignite(gas.position, 0.5f);
        for (int i = 0; i < 5; ++i) {
            const float a = 1.2566f * float(i);
            const int b = add(d, BodyType::Dynamic, {kFireX + 0.95f * det::cos(a), 0.4f, kFireZ + 0.95f * det::sin(a)}, {0.35f, 0.35f, 0.35f}, kBox, 200, -a);
            EnvBody wood; wood.material = kEnvWood; wood.thickness = 0.01f;
            air.bindBody(b, wood);
        }
    }
    // a flag, and a banner to drive through
    {
        SoftWorld& soft = d.sim.soft();
        soft.params.wind = {3.5f, 0, 1.5f};
        add(d, BodyType::Static, {-6, 2.2f, -40}, {0.05f, 2.2f, 0.05f}, kMetal, 1000);
        ClothDef c; c.density = 0.15f; c.stretch = 6000; c.collide = false;
        const int flag = soft.addCloth(c, {-4.8, 3.6, -40}, {}, 17, 11, 2.3f, 1.4f);
        const SoftView v = soft.view(flag);
        float left = 1e9f;
        for (int i = 0; i < v.vertices; ++i) left = std::min(left, v.x[i]);
        for (int i = 0; i < v.vertices; ++i) if (v.x[i] < left + 0.01f) soft.pin(flag, i);
        for (int sx : {-1, 1}) add(d, BodyType::Static, {3.2f * float(sx), 1.7f, 18}, {0.1f, 1.7f, 0.1f}, kMetal, 1000);
        ClothDef b; b.density = 0.3f; b.stretch = 15000; b.tearForce = 2500; b.thickness = 0.03f;
        const int banner = soft.addCloth(b, {0, 2.1, 18}, {}, 25, 11, 6, 2.4f);
        const SoftView u = soft.view(banner);
        float top = -1e9f;
        for (int i = 0; i < u.vertices; ++i) top = std::max(top, u.y[i]);
        for (int i = 0; i < u.vertices; i += 3) if (u.y[i] > top - 0.01f) soft.pin(banner, i);
        d.cloths = {flag, banner};
    }
    // dummies
    for (int i = 0; i < 4; ++i) {
        RagdollDef r; r.material = kDummy; r.mass = 70; r.height = 1.7f + 0.05f * float(i);
        d.dolls.emplace_back(d.w, r, DVec3{8 + 1.6 * i, 0, 12}, Vec3{0, 0, -1});
        Ragdoll& g = d.dolls.back();
        g.follow(g.rest({8 + 1.6 * i, 0, 12}, {0, 0, -1}));
        g.fade(1, 1, 0);
        d.down.push_back(0);
    }
    placeCar(d, preset, {0, 0.05f, -52}, {});
}

// `mesh` is a shape for demo_hull() (kinds 0..3) or a car (4..6). It travels as the bits of a whole number, not as its value:
// a shape number runs into millions and past 2^24 a float would round it. Readers take the bits (Uint32Array in the page).
void item(float kind, int mesh, Vec3 p, Quat q, Vec3 s, float look, float seed) {
    const float v[] = {kind, std::bit_cast<float>(mesh), p.x, p.y, p.z, q.x, q.y, q.z, q.w, s.x, s.y, s.z, look, seed};
    items.insert(items.end(), v, v + 14);
}

}  // namespace

EX(demo_init) void demo_init(int preset) { build(std::clamp(preset, 0, presets() - 1)); }

EX(demo_input) void demo_input(float throttle, float brake, float steer, float handbrake, float nitro) {
    VehicleInput& in = demo->car.input;
    in.throttle = throttle; in.brake = brake; in.steer = steer; in.handbrake = handbrake; in.nitro = nitro;
    in.pitch = throttle - brake; in.yaw = steer;
}

EX(demo_step) void demo_step() {
    ++demoSteps;
    Demo& d = *demo;
    d.car.update(d.w, kDt);
    for (size_t i = 0; i < d.dolls.size(); ++i) {
        Ragdoll& g = d.dolls[i];
        if (!d.down[i] && (length(g.state().velocity) > 0.7f || g.state().error > 0.35f)) { d.down[i] = 1; g.fade(0.08f, 0, 0.15f); }
        g.update(d.w, kDt);
    }
    if (d.sim.stats().steps % 120 == 0) d.sim.air().ignite({kFireX, 0.35, kFireZ}, 0.5f);   // should somebody drive over it
    // the wave maker: air pressure over the deep end, two periods that are never quite in step
    d.tide += double(kDt);
    {
        const float t = float(d.tide), p = 1500 * det::sin(1.9f * t) * (0.75f + 0.25f * det::sin(0.37f * t));
        for (int i = -2; i <= 2; ++i) d.sim.water().pressure(double(kPondX + 10.5f - 0.25f * float(i * i)), double(kPondZ + 3.6f * float(i)), 2.6f, p);
    }
    if (d.sim.has(Part::Water)) for (int i = 0; i < d.car.wheelCount(); ++i) {
        const WheelDef& def = d.car.def.wheels[size_t(i)];
        DVec3 hub; Quat turn;
        d.car.wheelPose(d.w, i, hub, turn);
        const Vec3 arm = toVec3(hub) - toVec3(d.w.position(d.car.body())), v = d.w.linearVelocity(d.car.body()) + cross(d.w.angularVelocity(d.car.body()), arm);
        const Vec3 f = d.sim.water().addWheel(hub, rotate(turn, {1, 0, 0}), def.radius, def.width, d.car.wheel(i).spin, v, kDt);
        if (lengthSq(f) > 0) d.w.applyForce(d.car.body(), f, hub);
    }
    d.sim.step(kDt);
    if (d.sim.has(Part::Water)) {
        if (!d.wetFits) {
            const WetDef box = Wetness::around(d.w, d.car.body());
            if (!d.wet.size()) d.wet.add(box); else d.wet.rebind(0, box);
            d.wet.fit(0, d.w);
            d.wetFits = true;
        }
        d.wet.step(kDt, d.w, &d.sim.water());
    }
    for (const EnvEvent& e : d.sim.air().events()) if (e.kind == EnvEvent::BodyBurnedOut && d.w.alive(e.body)) {
        const float v[] = {float(e.position.x), float(e.position.y), float(e.position.z), 0, 0, 0, 6};
        sparks.insert(sparks.end(), v, v + 7);
        d.w.destroyBody(e.body);
    }
    for (const DustEvent& e : d.f->dust()) if (sparks.size() < 7 * 400) { const float v[] = {e.point.x, e.point.y, e.point.z, e.velocity.x, e.velocity.y, e.velocity.z, 1}; sparks.insert(sparks.end(), v, v + 7); }
    for (const CrackEvent& e : d.f->cracks()) if (sparks.size() < 7 * 400) { const float v[] = {e.point.x, e.point.y, e.point.z, 0, 0.5f, 0, 2 + std::min(20.0f, std::sqrt(e.energy) * 0.1f)}; sparks.insert(sparks.end(), v, v + 7); }
    for (const HitEvent& e : d.w.hits()) if (e.impulse > 60 && sparks.size() < 7 * 400) { const float v[] = {e.point.x, e.point.y, e.point.z, 0, 0, 0, -std::min(30.0f, std::sqrt(e.impulse) * 0.2f)}; sparks.insert(sparks.end(), v, v + 7); }
}

// 7 floats each: place, speed, kind (1 dust, >= 2 a crack, < 0 a blow, how strong). Emptied by the call.
EX(demo_sparks) const float* demo_sparks() { static std::vector<float> out; out.swap(sparks); sparks.clear(); info[31] = float(out.size() / 7); return out.data(); }

// 14 floats each: kind (0 box, 1 ball, 2 capsule, 3 hull, 4 wheel, 5 car body, 6 cabin), shape, place, turn, size, look, seed.
EX(demo_items) const float* demo_items() {
    Demo& d = *demo;
    items.clear();
    const int own = d.car.body();
    ShapeView v;
    for (int b : d.w.bodies()) {
        if (b == own) continue;
        const Vec3 at = d.w.position(b);
        const Quat q = d.w.rotation(b);
        for (int s : d.w.shapes(b)) {
            if (!d.w.shape(s, v) || v.field) continue;
            const Vec3 p = at + rotate(q, v.position);
            const Quat r = q * v.rotation;
            const float seed = float(uint32_t(s) * 2654435761u >> 24) / 255.0f, look = float(v.material);
            switch (v.type) {
                case ShapeType::Box: item(0, s, p, r, v.half, look, seed); break;
                case ShapeType::Sphere: item(1, s, p, r, {v.radius, v.radius, v.radius}, look, seed); break;
                case ShapeType::Capsule: item(2, s, p, r, {v.radius, v.half.y, v.radius}, look, seed); break;
                case ShapeType::Hull: item(3, s, p, r, {1, 1, 1}, look, seed); break;
                default: break;
            }
        }
    }
    const ChassisDef& c = d.car.def.chassis;
    const Vec3 at = d.w.position(own);
    const Quat q = d.w.rotation(own);
    item(5, 0, at + rotate(q, c.offset), q, c.half, 20, float(d.preset));
    if (c.cabinHalf.x > 0) item(6, 0, at + rotate(q, c.cabinOffset), q, c.cabinHalf, 21, float(d.preset));
    for (int i = 0; i < d.car.wheelCount(); ++i) {
        DVec3 p; Quat r;
        d.car.wheelPose(d.w, i, p, r);
        item(4, 0, toVec3(p), r, {d.car.def.wheels[size_t(i)].width * 0.5f, d.car.def.wheels[size_t(i)].radius, d.car.def.wheels[size_t(i)].radius}, 22, 0);
    }
    info[30] = float(items.size() / 14);
    return items.data();
}

// Triangles of a hull with flat normals: 7 floats per corner (place, normal, 1 = a crack). info[29] = corners.
EX(demo_hull) const float* demo_hull(int shape) {
    hullOut.clear();
    ShapeView v;
    PieceInfo piece;
    if (demo->w.shape(shape, v) && v.hull) {
        const bool known = demo->f->piece(shape, piece) && piece.faces.size() == size_t(v.hull->faceCount());
        for (int k = 0; k < v.hull->faceCount(); ++k) {
            const int a = v.hull->faceStart[size_t(k)], e = v.hull->faceStart[size_t(k) + 1];
            for (int i = a + 1; i + 1 < e; ++i) for (int c : {a, i, i + 1}) {
                const Vec3 p = v.hull->verts[v.hull->faceVerts[size_t(c)]], n = v.hull->normals[size_t(k)];
                const float o[] = {p.x, p.y, p.z, n.x, n.y, n.z, known && piece.faces[size_t(k)] == kFaceInner ? 1.0f : 0.0f};
                hullOut.insert(hullOut.end(), o, o + 7);
            }
        }
    }
    info[29] = float(hullOut.size() / 7);
    return hullOut.data();
}

// kSide * kSide corners of 8 floats: place, normal, side and way along the road.
EX(demo_terrain) const float* demo_terrain() {
    terrain.clear();
    for (int z = 0; z < kSide; ++z) for (int x = 0; x < kSide; ++x) {
        const float px = (float(x) - 128) * kCell, pz = (float(z) - 128) * kCell;
        const Ground g = groundAt(px, pz);
        const Vec3 n = normalize(Vec3{groundAt(px - 1, pz).height - groundAt(px + 1, pz).height, 2, groundAt(px, pz - 1).height - groundAt(px, pz + 1).height});
        const float v[] = {px, g.height, pz, n.x, n.y, n.z, g.side, g.along};
        terrain.insert(terrain.end(), v, v + 8);
    }
    return terrain.data();
}

EX(demo_info) const float* demo_info() {
    Demo& d = *demo;
    const VehicleState& s = d.car.state();
    const Vec3 p = d.w.position(d.car.body()), v = d.w.linearVelocity(d.car.body());
    const Quat q = d.w.rotation(d.car.body());
    float skid = 0;
    for (int i = 0; i < d.car.wheelCount(); ++i) skid = std::max(skid, d.car.wheel(i).skid);
    const float o[] = {p.x, p.y, p.z, q.x, q.y, q.z, q.w, v.x, v.y, v.z, s.speed, s.rpm, float(s.gear), s.engineLoad, skid, s.nitro,
                       float(d.w.bodyCount()), float(d.w.awakeCount()), float(d.f->stats().pieces), float(d.w.contactCount()), float(d.sim.memoryBytes()) / 1048576.0f, float(s.wheelsOnGround), d.car.def.engine.maxRpm, s.driftAngle};
    std::copy(std::begin(o), std::end(o), info.begin());
    return info.data();
}

// Wheels that slide: 4 floats each (place, how much), returns how many.
EX(demo_skids) int demo_skids(float* out) {
    int n = 0;
    for (int i = 0; i < demo->car.wheelCount(); ++i) {
        const WheelState& s = demo->car.wheel(i);
        if (s.skid < 0.15f || !s.grounded) continue;
        out[4 * n] = float(s.point.x); out[4 * n + 1] = float(s.point.y); out[4 * n + 2] = float(s.point.z); out[4 * n + 3] = s.skid; ++n;
    }
    return n;
}
// The pond: nx * nz cells of 4 floats: height of the water (or the ground), depth, velocity x and z. info[28] = quality rung, [24] = nx.
// The hollows the pond is not drawn in, 20 floats each: middle, turn, half size, width of the floor against the top (x, z),
// the plane of its water (normal, distance from the middle), m^3 in it, foam (-1 - foam: closed, no water of LiquidZone is
// drawn in it either), the number of its columns in demo_vessel_cells() + 8 for each closed side (-x, +x, -z, +z: 1, 2, 4, 8), -1:
// none, and its lowest rim over its middle. With columns the foam is 1 as long as any floor is wet. First the insides of the cars, then the other
// open vessels. Places and turns are of the bodies as they are now, after
// the step (the water was moved before them), so that a hole goes with the drawn car at any speed.
std::vector<float> vesselOut, cellsOut;
std::vector<DryBox> dryOf(int preset) {
    if (fit.dry) { auto list = fit.dry(preset); if (!list.empty()) return list; }
    const ChassisDef c = vehiclePreset(VehiclePreset(std::min(preset, 6))).chassis;
    std::vector<DryBox> out{{c.offset, c.half * 0.98f, 1, 1, 0}};
    if (c.cabinHalf.x > 0) out.push_back({c.cabinOffset, c.cabinHalf * 0.98f, 1, 1, 1});
    return out;
}
void hollowOut(Vec3 c, Quat q, Vec3 h, float floorX, float floorZ, Vec3 n, float level, float volume, float foam, float cells = -1, float rim = 0) {
    const float o[20] = {c.x, c.y, c.z, q.x, q.y, q.z, q.w, h.x, h.y, h.z, floorX, floorZ, n.x, n.y, n.z, level, volume, foam, cells, rim};
    vesselOut.insert(vesselOut.end(), o, o + 20);
}
// The water of an open vessel, for pictures: 4 floats a column, the height of its surface over the middle of the hollow, its
// depth, white by air (-3: in a block), wet floor. Under a block of the floor the water around it goes on, so that it ends at the drawn block.
void waterOut(const Vessel& v, Vec3 at, Quat turn) {
    constexpr int kN = Vessel::kCells;
    float damp = 0, rim = 2 * v.def.half.y; int shut = 0;
    for (float d : v.damp) damp = std::max(damp, d);
    for (int s = 0; s < 4; ++s) if (v.def.rim[s] > 2 * v.def.half.y * 1.001f) shut |= 1 << s; else rim = std::min(rim, v.def.rim[s]);
    const size_t slot = cellsOut.size() / (kN * kN * 4);
    const Vec3 n = rotate(turn * conj(v.rotation), v.normal);
    const bool shown = damp > 0 && slot < 8;
    hollowOut(at + rotate(turn, v.def.centre), turn, v.def.half, v.def.floorX, v.def.floorZ, n, -10, v.volume, shown ? 1.0f : 0.0f, shown ? float(slot) + 8 * float(shut) : -1.0f, rim - v.def.half.y);
    if (!shown) return;
    cellsOut.resize((slot + 1) * kN * kN * 4);
    float* o = &cellsOut[slot * kN * kN * 4];
    bool known[kN * kN];
    for (int k = 0; k < kN * kN; ++k) {
        const float x = (float(k % kN) + 0.5f) * (2 * v.def.half.x / kN) - v.def.half.x, z = (float(k / kN) + 0.5f) * (2 * v.def.half.z / kN) - v.def.half.z;
        known[k] = true;
        for (const VesselBlock& b : v.def.blocks) if (b.high > 0 && std::fabs(x - b.x) < b.halfX && std::fabs(z - b.z) < b.halfZ) known[k] = false;
        const size_t q = size_t(k);
        const float c[4] = {v.floor[q] + v.deep[q] - v.def.half.y, v.deep[q], v.stir[q], v.damp[q]};
        for (int a = 0; a < 4; ++a) o[4 * k + a] = known[k] ? c[a] : a ? 0 : -v.def.half.y;
    }
    for (int turnOf = 0; turnOf < 4; ++turnOf) {
        bool next[kN * kN];
        std::copy(known, known + kN * kN, next);
        for (int j = 0; j < kN; ++j) for (int i = 0; i < kN; ++i) {
            const int k = i + kN * j;
            if (known[k]) continue;
            float sum[4] = {}; int m = 0;
            for (int b = -1; b < 2; ++b) for (int a = -1; a < 2; ++a) {
                if (i + a < 0 || i + a >= kN || j + b < 0 || j + b >= kN || !known[k + a + kN * b]) continue;
                ++m; for (int q = 0; q < 4; ++q) sum[q] += o[4 * (k + a + kN * b) + q];
            }
            if (m) { next[k] = true; for (int q = 0; q < 4; ++q) o[4 * k + q] = sum[q] / float(m); }
        }
        std::copy(next, next + kN * kN, known);
    }
    for (int k = 0; k < kN * kN; ++k) {   // but not far: a wheel box is open from below
        const float x = (float(k % kN) + 0.5f) * (2 * v.def.half.x / kN) - v.def.half.x, z = (float(k / kN) + 0.5f) * (2 * v.def.half.z / kN) - v.def.half.z;
        for (const VesselBlock& b : v.def.blocks) if (b.high > 0 && std::fabs(x - b.x) < b.halfX && std::fabs(z - b.z) < b.halfZ) o[4 * k + 2] = -3;
    }
}
EX(demo_vessels) const float* demo_vessels() {
    vesselOut.clear(); cellsOut.clear();
    if (!demo->sim.has(Part::Water)) return vesselOut.data();
    const std::vector<Vessel>& all = demo->sim.water().vessels();
    // the insides of one car; mine: its vessels, or none
    const auto car = [&](int body, int preset, const std::vector<int>* mine) {
        const Vec3 at = demo->w.position(body);
        const Quat turn = demo->w.rotation(body);
        for (const DryBox& box : dryOf(preset)) {
            const Vec3 c = at + rotate(turn, box.centre);
            Vec3 n{0, 1, 0};
            float level = -10, volume = 0, foam = 0;
            if (mine && box.vessel >= 0 && box.vessel < int(mine->size())) {
                const Vessel& v = all[size_t((*mine)[size_t(box.vessel)])];
                if (!v.def.enclosed) {   // an open bed: its water within its own walls and above its floor. The box of the shell is larger, water would show under and behind the tailgate
                    hollowOut(c, turn, box.half, box.floorX, box.floorZ, n, level, 0, 0);
                    if (v.alive) waterOut(v, at, turn);
                    continue;
                }
                if (v.alive && v.volume > 0) {
                    const Quat since = turn * conj(v.rotation);   // the water goes with the body
                    n = rotate(since, v.normal);
                    const Vec3 surface = at + rotate(turn, v.def.centre) + rotate(since, between(v.centre, v.surface));
                    level = dot(n, surface - c); volume = v.volume; foam = v.foam;
                }
            }
            hollowOut(c, turn, box.half, box.floorX, box.floorZ, n, level, volume, box.vessel >= 0 && mine && all[size_t((*mine)[size_t(std::min(box.vessel, int(mine->size()) - 1))])].def.enclosed ? -1 - foam : foam);
        }
    };
    car(demo->car.body(), demo->preset, &demo->hollows);
    if (fit.others) for (const auto& o : fit.others()) car(o.first, o.second, nullptr);
    for (size_t i = 0; i < all.size(); ++i) {
        const Vessel& v = all[i];
        if (!v.alive || v.def.enclosed || std::find(demo->hollows.begin(), demo->hollows.end(), int(i)) != demo->hollows.end()) continue;
        const Vec3 at = demo->w.position(v.def.body);
        waterOut(v, at, demo->w.rotation(v.def.body));
    }
    return vesselOut.data();
}
EX(demo_vessel_count) int demo_vessel_count() { return int(vesselOut.size() / 20); }   // of the last call
EX(demo_vessel_cells) const float* demo_vessel_cells() { return cellsOut.data(); }   // of the last call, 1024 floats for each that has them

EX(demo_water) const float* demo_water() {
    static std::vector<float> out;
    const WaterSurface& w = demo->sim.water();
    w.copyFlow(out);
    info[28] = float(demo->sim.governor.rung()); info[24] = float(w.nx());
    return out.data();
}
// 4 bytes per cell: air (square root, 1 = 0.25 m), foam, wetness, 0.
EX(demo_look) const uint8_t* demo_look() {
    static std::vector<uint8_t> out;
    const WaterSurface& w = demo->sim.water();
    out.resize(size_t(w.nx()) * size_t(w.nz()) * 4);
    w.lookRows(out.data(), 0, w.nz());
    return out.data();
}
// Height of the ground without the stones, at n * n places from edge to edge of the pond.
EX(demo_bed) const float* demo_bed(int n) {
    static std::vector<float> out;
    out.clear();
    for (int j = 0; j < n; ++j) for (int i = 0; i < n; ++i) out.push_back(bedAt(double(kPondX - kPondHalf + 2 * kPondHalf * (float(i) + 0.5f) / float(n)), double(kPondZ - kPondHalf + 2 * kPondHalf * (float(j) + 0.5f) / float(n))));
    return out.data();
}
// For cards that cannot draw into textures of fractions: what the passes uFill, uGo and uWave of the page do there, done
// here. Three pictures of nx * nz * 4 floats, one after the other. level: height that counts as 0.
EX(demo_fields) const float* demo_fields(float dt, float keepA, float keepB, float level) {
    static std::vector<float> flow, look, bed, out, go;
    const WaterSurface& w = demo->sim.water();
    const int n = w.nx();
    const size_t cells = size_t(n) * size_t(n);
    w.copyFlow(flow); w.copyLook(look);
    if (bed.size() != cells) { const float* b = demo_bed(n); bed.assign(b, b + cells); go.assign(cells * 4, 0.0f); }
    out.resize(cells * 12);
    float *fill = out.data(), *now = fill + cells * 4, *wave = now + cells * 4;
    const float toCells = float(n) / (2 * kPondHalf);
    for (int j = 0; j < n; ++j) for (int i = 0; i < n; ++i) {
        const size_t c = size_t(j * n + i);
        const float* m = &flow[4 * c];
        float y = m[0], under = bed[c], air = look[3 * c], foam = look[3 * c + 1], u = m[2], v = m[3];
        if (m[1] <= 0.002f) {
            float sum = 0, k = 0, a = 0, f = 0; u = v = 0;
            for (int b = std::max(0, j - 1); b <= std::min(n - 1, j + 1); ++b) for (int e = std::max(0, i - 1); e <= std::min(n - 1, i + 1); ++e) {
                const size_t q = size_t(b * n + e);
                if (flow[4 * q + 1] <= 0.002f) continue;
                const float g = b == j || e == i ? 2.0f : 1.0f;
                sum += g * flow[4 * q]; k += g; a += g * look[3 * q]; f += g * look[3 * q + 1]; u += g * flow[4 * q + 2]; v += g * flow[4 * q + 3];
            }
            const bool stone = m[0] > bed[c] + 0.04f;
            y = k > 0 ? std::min(sum / k, stone ? m[0] - 0.02f : bed[c] + 0.004f) : bed[c] - 0.05f;
            if (k > 0) { u /= k; v /= k; }
            if (stone) { air = k > 0 ? a / k : 0; foam = k > 0 ? f / k : 0; }
        } else if (m[0] - m[1] > under + 0.04f) under = m[0] - m[1];   // a film that runs over a stone
        fill[4 * c] = y - level; fill[4 * c + 1] = under - level; fill[4 * c + 2] = air; fill[4 * c + 3] = foam;
        const float x = std::clamp(float(i) - u * dt * toCells, 0.0f, float(n) - 1.001f), z = std::clamp(float(j) - v * dt * toCells, 0.0f, float(n) - 1.001f), tx = x - std::floor(x), tz = z - std::floor(z);
        const float* o = &go[(size_t(int(z)) * size_t(n) + size_t(int(x))) * 4];
        for (int q = 0; q < 4; ++q) now[4 * c + size_t(q)] = ((o[q] * (1 - tx) + o[q + 4] * tx) * (1 - tz) + (o[q + 4 * n] * (1 - tx) + o[q + 4 * n + 4] * tx) * tz + (q & 1 ? v : u) * dt) * (q < 2 ? keepA : keepB);
    }
    std::copy_n(now, cells * 4, go.data());
    const float k = toCells / 8;
    for (int j = 0; j < n; ++j) for (int i = 0; i < n; ++i) {
        const int l = std::max(0, i - 1), r = std::min(n - 1, i + 1);
        const float *a = fill + size_t(std::max(0, j - 1) * n) * 4, *b = fill + size_t(j * n) * 4, *d = fill + size_t(std::min(n - 1, j + 1) * n) * 4;
        const size_t c = size_t(j * n + i);
        wave[4 * c] = (a[4 * r] - a[4 * l] + 2 * (b[4 * r] - b[4 * l]) + d[4 * r] - d[4 * l]) * k;
        wave[4 * c + 1] = (d[4 * l] - a[4 * l] + 2 * (d[4 * i] - a[4 * i]) + d[4 * r] - a[4 * r]) * k;
        wave[4 * c + 2] = 0.5f * b[4 * i] + 0.125f * (a[4 * i] + b[4 * l] + b[4 * r] + d[4 * i]);
        wave[4 * c + 3] = std::sqrt(flow[4 * c + 2] * flow[4 * c + 2] + flow[4 * c + 3] * flow[4 * c + 3]);
    }
    return out.data();
}
EX(demo_pond) void demo_pond(float cell) { makePond(*demo, std::clamp(cell, 0.125f, 0.5f)); }
EX(demo_place) void demo_place(float x, float y, float z, float turn, float speed) {   // for pictures: the car there, under way
    placeCar(*demo, demo->preset, {x, y, z}, axisAngle({0, 1, 0}, turn));
    demo->w.setLinearVelocity(demo->car.body(), rotate(axisAngle({0, 1, 0}, turn), {0, 0, speed}));
}
EX(demo_fill) void demo_fill(float cubic) {   // for pictures: so many m^3 into every open vessel
    WaterSurface& w = demo->sim.water();
    for (size_t k = 0; k < w.vessels().size(); ++k) if (w.vessels()[k].alive && !w.vessels()[k].def.enclosed) w.giveVessel(int(k), int64_t(double(cubic) / w.unitVolume()));
}
// For pictures: a sheet of water `wide` m along z, thrown along +x as from a crest that breaks, for one step.
EX(demo_sheet) void demo_sheet(float x, float y, float z, float wide, float ahead, float up, float white) {
    WaterSurface& w = demo->sim.water();
    const int n = int(wide / 0.045f);
    for (int k = 0; k < n; ++k) {
        SprayDrop d;
        const float s = (float(k) + 0.5f) / float(n) - 0.5f, wave = det::sin(9 * s) * det::sin(23 * s + x);
        d.radius = 0.026f; d.units = int32_t(4.18879 * 0.026 * 0.026 * 0.026 / w.unitVolume()); d.air = white;
        d.position = {double(x) + 0.05 * double(wave), double(y), double(z + s * wide)}; d.velocity = {ahead * (1 + 0.12f * wave), up * (1 + 0.15f * wave), 0};
        w.addUnits(d.position.x - 0.3, d.position.z, -d.units);
        w.addDrop(d);
    }
}
// Drops in the air: 20 floats each: place, radius of a ball of its water; velocity, crowd (0 alone, 1 in a blob; of a piece half its length in its sheet); white by air,
// a number of its own 0..1, age in s, kind (0 drop, 1 mist, 2 .. 3 piece of a sheet, whole .. torn, 4 a ring on the water, 5 a splash on the ground); of a piece the half edges and
// where it is in its sheet: wide, s; long, t (m). Of a cloud of droplets: its radius, theirs (else 0). info[27] = how many.
// The ground that drops have wetted, for pictures: cells of 0.2 m around the car, x and z modulo kWetN. In 1/256 of a full
// wetting of 0.2 mm; more than that runs on to the cells beside it. All of it dries within about a minute.
constexpr int kWetN = 256; constexpr float kWetCell = 0.2f;
struct WetGround { std::vector<uint16_t> deep; std::vector<uint8_t> out; int x0 = 0, z0 = 0, row = 0; float at[3] = {}; uint64_t step = 0; bool any = false; } wetGround;
void wetten(const WaterSurface& w) {
    WetGround& g = wetGround;
    if (g.step == demoSteps) return;
    g.step = demoSteps;
    static const Demo* of = nullptr;
    if (of != demo.get()) { of = demo.get(); g.deep.clear(); g.any = false; }
    if (g.deep.empty()) { g.deep.assign(size_t(kWetN * kWetN), 0); g.out.assign(g.deep.size(), 0); }
    const DVec3 car = demo->w.position(demo->car.body());
    const int x0 = int(std::floor(car.x / double(kWetCell))) - kWetN / 2, z0 = int(std::floor(car.z / double(kWetCell))) - kWetN / 2;
    const auto cellAt = [](int x, int z) { return size_t((x & (kWetN - 1)) + kWetN * (z & (kWetN - 1))); };
    const auto clear = [&](int x, int z) { g.deep[cellAt(x, z)] = 0; g.out[cellAt(x, z)] = 0; };
    if (x0 != g.x0 || z0 != g.z0) {   // what comes in on the far side is dry
        if (std::abs(x0 - g.x0) >= kWetN || std::abs(z0 - g.z0) >= kWetN) { std::fill(g.deep.begin(), g.deep.end(), uint16_t(0)); std::fill(g.out.begin(), g.out.end(), uint8_t(0)); }
        else {
            for (int x = x0 > g.x0 ? g.x0 + kWetN : x0; x < (x0 > g.x0 ? x0 + kWetN : g.x0); ++x) for (int z = 0; z < kWetN; ++z) clear(x, z);
            for (int z = z0 > g.z0 ? g.z0 + kWetN : z0; z < (z0 > g.z0 ? z0 + kWetN : g.z0); ++z) for (int x = 0; x < kWetN; ++x) clear(x, z);
        }
        g.x0 = x0; g.z0 = z0; g.at[2] += 1;
    }
    g.at[0] = float((double(x0) + kWetN / 2) * double(kWetCell)); g.at[1] = float((double(z0) + kWetN / 2) * double(kWetCell));
    const float full = float(256 / (double(kWetCell * kWetCell) * 0.0002));   // a m^3
    for (const SprayDrop& q : w.drops()) {
        if (q.velocity.y > 0.2f || q.held > 0.02f || q.mist) continue;
        const float x = float(q.position.x), z = float(q.position.z), high = float(q.position.y) - groundAt(x, z).height;
        if (high > 0.05f + 0.01f * std::fabs(q.velocity.y) || high < -0.3f) continue;
        float more = std::min(float(double(q.units) * w.unitVolume()) * full, 3000.0f);
        const float fx = x / kWetCell - 0.5f, fz = z / kWetCell - 0.5f; const int i = int(std::floor(fx)), j = int(std::floor(fz));
        if (i < x0 + 1 || j < z0 + 1 || i > x0 + kWetN - 3 || j > z0 + kWetN - 3) continue;
        for (int k = 0; k < 4; ++k) {
            const float a = fx - float(i), b = fz - float(j), m = (k & 1 ? a : 1 - a) * (k & 2 ? b : 1 - b) * more;
            const size_t c = cellAt(i + (k & 1), j + (k >> 1));
            g.deep[c] = uint16_t(std::min(4000.0f, float(g.deep[c]) + m + 0.5f)); g.out[c] = uint8_t(std::min<int>(g.deep[c], 255));
        }
        g.any = true; g.at[2] += 1;
    }
    if (!g.any) return;
    static bool left = false;
    if (g.row == 0) left = false;
    for (int z = g.row; z < g.row + 16; ++z) for (int x = 0; x < kWetN; ++x) {
        uint16_t& v = g.deep[size_t(x + kWetN * z)];
        if (!v) continue;
        left = true;
        if (v > 288) { const int each = (v - 256) / 8; v = uint16_t(v - 4 * each); for (const auto& s : {std::pair{1, 0}, {-1, 0}, {0, 1}, {0, -1}}) { const size_t c = cellAt(x + s.first, z + s.second); g.deep[c] = uint16_t(std::min(4000, g.deep[c] + each)); g.out[c] = uint8_t(std::min<int>(g.deep[c], 255)); } }
        --v; g.out[size_t(x + kWetN * z)] = uint8_t(std::min<int>(v, 255));
    }
    g.row = (g.row + 16) % kWetN; g.at[2] += 1;
    if (g.row == 0 && !left) g.any = false;
}
EX(demo_wet) const uint8_t* demo_wet() { return wetGround.any ? wetGround.out.data() : nullptr; }   // as of the last demo_drops(); null: all dry
EX(demo_wet_at) const float* demo_wet_at() { return wetGround.at; }                                   // x and z of its middle; changes with it

// Where drops have just hit the ground, for pictures: a crown of droplets for a sixth of a second.
struct Crown { float x, y, z, size; uint64_t step; };
std::vector<Crown> crowns;
uint64_t crownStep = 0;
// How much of a drop is still to be seen beside the ground: what has come down is a wet mark, and nothing lies or slides there.
float landing(const SprayDrop& q, const WaterSurface& w, bool fresh) {
    if (q.span > 0 || q.mist) return 1;
    const float x = float(q.position.x), z = float(q.position.z), ground = groundAt(x, z).height, high = float(q.position.y) - ground - std::min(q.radius, 0.02f);
    if (high > 0.10f || high < -0.3f) return 1;
    if (fresh && q.velocity.y < -0.6f && high + q.velocity.y * kDt < 0.01f && high > -0.03f && crowns.size() < 256)
        crowns.push_back({x, ground, z, std::min(0.03f, det::cbrt(float(double(q.units) * w.unitVolume())) * std::sqrt(-q.velocity.y)), demoSteps});
    if (high > 0.02f || q.velocity.y < -0.4f) return 1;
    return 0;
}

EX(demo_drops) const float* demo_drops() {
    static std::vector<float> out;
    out.clear();
    const WaterSurface& w = demo->sim.water();
    wetten(w);
    const bool fresh = crownStep != demoSteps;
    crownStep = demoSteps;
    crowns.erase(std::remove_if(crowns.begin(), crowns.end(), [](const Crown& c) { return demoSteps - c.step > 10 || demoSteps < c.step; }), crowns.end());
    for (const SprayDrop& q : w.drops()) {
        const float seen = landing(q, w, fresh);
        if (seen <= 0) continue;
        const float still = q.span > 0 ? 1.0f : std::max(0.0f, 1 - q.held / 0.35f) * (q.fine > 0 && q.face > 0 && q.wall.y > 0.5f ? clampf(q.gap / 0.10f, 0.15f, 1.0f) : 1.0f);   // what lies on a floor or a roof is a wet film, no foam
        // what splashes about on ground that is wet already is lost to the eye in the film
        float low = 1;
        if (wetGround.any && q.span <= 0) {
            const float x = float(q.position.x), z = float(q.position.z);
            if (wetGround.out[size_t((int(std::floor(x / kWetCell)) & (kWetN - 1)) + kWetN * (int(std::floor(z / kWetCell)) & (kWetN - 1)))] > 150) low = clampf((float(q.position.y) - groundAt(x, z).height) / 0.12f, 0.35f, 1);
        }
        const float r = low * still * seen * det::cbrt(float(double(q.units) * w.unitVolume() * 0.2387324146));
        const float v[] = {float(q.position.x), float(q.position.y), float(q.position.z), r, q.velocity.x, q.velocity.y, q.velocity.z, q.span > 0 ? q.grain[2] : q.crowd, q.air, float(uint32_t(q.units) * 2654435761u >> 16) / 65535.0f, q.age, q.mist ? 1.0f : q.span > 0 ? 2.0f + std::min(1.0f, q.torn) : 0.0f,
            q.span > 0 ? q.wide.x : q.fine > 0 || q.mist ? q.spread * still * seen : 0.0f, q.span > 0 ? q.wide.y : q.fine, q.wide.z, q.grain[0], q.along.x, q.along.y, q.along.z, q.grain[1], q.wall.x, q.wall.z, q.wall.y < 0 ? -1 - q.gap : 1 + q.gap, q.face};   // the wall next to it: face 0, none
        out.insert(out.end(), v, v + 24);
    }
    for (const DropRing& q : w.rings()) {
        const float v[24] = {float(q.position.x), float(q.position.y), float(q.position.z), q.size, 0, 0, 0, 0, 0, 0, q.age, 4};
        out.insert(out.end(), v, v + 24);
    }
    for (const Crown& c : crowns) {
        const float v[24] = {c.x, c.y, c.z, c.size, 0, 0, 0, 0, 0, det::sin(c.x * 91.0f + c.z * 57.0f) * 0.5f + 0.5f, float(demoSteps - c.step) * kDt, 5};
        out.insert(out.end(), v, v + 24);
    }
    info[27] = float(out.size() / 24);
    return out.data();
}
// The water on the car, for the picture (shaders/wet.glsl). demo_car_wet(): 96 x 296 cells of 4 bytes: film, drops and how far
// the car lies below the face of its box (255: all through it), for six faces of 16 x 8 side by side; then the trails, 48 rows a face; null while it is dry. demo_car_wet_info(): 16 floats:
// place and turn of the body, middle and half size of the box in its frame, and where water on it is pulled to there, wind
// included, in g.
constexpr int kCarWet = 96 * 296 * 4;
EX(demo_car_wet) const uint8_t* demo_car_wet() {
    static uint8_t out[kCarWet], film[kWetCells], beads[kWetCells];
    const Wetness& w = demo->wet;
    if (!w.size() || !w.body(0).wet) return nullptr;
    w.copy(0, film, beads);
    for (int c = 0; c < kWetCells; ++c) {
        const int f = c / (kWetU * kWetV), k = c % (kWetU * kWetV), o = 4 * (k / kWetU * 96 + f * kWetU + k % kWetU);
        const WetBody& b = w.body(0);
        const Vec3 deep = b.spot[c] - b.def.centre;
        const int a = f / 2;
        const float in = a == 0 ? std::fabs(deep.x) / b.def.half.x : a == 1 ? std::fabs(deep.y - (f & 1 ? -1 : 1) * b.def.half.y) / b.def.half.y : std::fabs(deep.z) / b.def.half.z;
        out[o] = film[c]; out[o + 1] = beads[c]; out[o + 2] = uint8_t(std::min(255.0f, 127.5f * (a == 1 ? in : 1 - in)));
    }
    std::copy(w.trail(0), w.trail(0) + kWetTrailBytes, out + 4 * 96 * 8);
    return out;
}
EX(demo_car_wet_info) const float* demo_car_wet_info() {
    static float at[16];
    const WetBody& b = demo->wet.body(0);
    const Vec3 p = demo->w.position(b.def.body), down = b.pull * (1.0f / 9.81f) + b.air * (length(b.air) / 324.0f);
    const Quat q = demo->w.rotation(b.def.body);
    const float v[] = {p.x, p.y, p.z, q.x, q.y, q.z, q.w, b.def.centre.x, b.def.centre.y, b.def.centre.z, b.def.half.x, b.def.half.y, b.def.half.z, down.x, down.y, down.z};
    std::copy(v, v + 16, at);
    return at;
}
// Flames and smoke: 6 floats each: place, flame 0..1, darkness 0..1, size. The first one is the light of the
// strongest fire: place, W, 0, 0. info[25] = how many, with it.
EX(demo_fire) const float* demo_fire() {
    static std::vector<float> out;
    const Environment& air = demo->sim.air();
    out.assign(6, 0.0f);
    for (const EnvEmitter& e : air.emitters()) if (e.power > out[3]) { out[0] = float(e.position.x); out[1] = float(e.position.y); out[2] = float(e.position.z); out[3] = e.power; }
    const float h = air.params.cellSize;
    for (int b = 0; b < air.brickCount(); ++b) {
        const EnvBrickView v = air.brick(b);
        for (int c = 0; c < 512 && out.size() < 6 * 320; ++c) {
            // most cells are plain air: known before the power is worked out (1 - exp(-0.04) < 0.04)
            if (v.temperature[c] <= 900 && !(v.heat && v.heat[c] > 0.05f * 6e5f) && !(v.soot && v.soot[c] * 0.012011f * 8700 * h * 2 > 0.04f)) continue;
            const float flame = v.heat ? std::min(1.0f, v.heat[c] / 6e5f) : 0, dark = v.soot ? 1 - det::exp(-v.soot[c] * 0.012011f * 8700 * h * 2) : 0;
            const float glow = v.temperature[c] > 900 ? std::min(1.0f, (v.temperature[c] - 900) / 900) : 0;
            if (std::max(flame, glow) < 0.06f && dark < 0.04f) continue;
            const float q[] = {float(v.origin.x) + (float(c % 8) + 0.5f) * h, float(v.origin.y) + (float(c / 8 % 8) + 0.5f) * h, float(v.origin.z) + (float(c / 64) + 0.5f) * h, std::max(flame, glow), dark, h};
            out.insert(out.end(), q, q + 6);
        }
    }
    info[25] = float(out.size() / 6);
    return out.data();
}
// Triangles of the cloths: 7 floats per corner (place, normal, 0 or 1: a pattern of squares). info[26] = corners.
EX(demo_cloth) const float* demo_cloth() {
    static std::vector<float> out;
    out.clear();
    for (size_t k = 0; k < demo->cloths.size(); ++k) {
        const SoftView v = demo->sim.soft().view(demo->cloths[k]);
        const float ox = float(v.origin.x), oy = float(v.origin.y), oz = float(v.origin.z);
        for (int t = 0; t + 2 < v.indexCount; t += 3) for (int c = 0; c < 3; ++c) {
            const int i = int(v.indices[t + c]), square = t / 6, across = k == 0 ? 16 : 24;
            const float o[] = {ox + v.x[i], oy + v.y[i], oz + v.z[i], v.nx[i], v.ny[i], v.nz[i], float((square % across / 2 + square / across / 2) % 2)};
            out.insert(out.end(), o, o + 7);
        }
    }
    info[26] = float(out.size() / 7);
    return out.data();
}
// ms of the last step: one per Part (governor.h), then of the water: bodies, flow, spray.
EX(demo_ms) const float* demo_ms() {
    static float out[kParts + 3];
    std::copy(demo->sim.stats().ms.begin(), demo->sim.stats().ms.end(), out);
    const WaterStats& w = demo->sim.water().stats();
    out[kParts] = w.msBodies; out[kParts + 1] = w.msFlow; out[kParts + 2] = w.msSpray;
    return out;
}
EX(demo_hash) uint32_t demo_hash() { const uint64_t h = demo->sim.stateHash(); return uint32_t(h ^ (h >> 32)); }   // fingerprint of the whole scene
EX(demo_rung) void demo_rung(int rung) { demo->sim.governor.params.fixed = rung; }   // -1: by itself
EX(demo_buffer) float* demo_buffer() { static float b[64]; return b; }

EX(demo_car) void demo_car(int preset) {
    Demo& d = *demo;
    const Vec3 at = d.w.position(d.car.body());
    const Vec3 ahead = rotate(d.w.rotation(d.car.body()), {0, 0, 1});
    placeCar(d, std::clamp(preset, 0, presets() - 1), at + Vec3{0, 0.6f, 0}, axisAngle({0, 1, 0}, det::atan2(ahead.x, ahead.z)));
}
// Back on the wheels where it is.
EX(demo_upright) void demo_upright() { demo_car(demo->preset); }

static void keepFew(Demo& d) {
    while (d.boxes.size() > 300) { d.w.destroyBody(d.boxes.front()); d.boxes.erase(d.boxes.begin()); }
}
EX(demo_ball) void demo_ball(float x, float y, float z, float dx, float dy, float dz) {
    Demo& d = *demo;
    BodyDef b; b.position = {x, y, z}; b.linearVelocity = Vec3{dx, dy, dz} * 45.0f; b.density = 1500; b.material = kBall; b.bullet = true;
    d.boxes.push_back(d.w.addSphere(b, 0.22f));
    keepFew(d);
}
EX(demo_blast) void demo_blast() {
    Demo& d = *demo;
    const Vec3 at = d.w.position(d.car.body()) + rotate(d.w.rotation(d.car.body()), {0, 0, 11}) + Vec3{0, 0.4f, 0};
    d.f->blast(at, 8, 30000, 900);
    d.sim.soft().explode(at, 8, 300);
    d.sim.water().pressure(at.x, at.z, 4, 20000);
    d.sim.water().blast(at, 1.6f, 40000);
    const float v[] = {at.x, at.y, at.z, 0, 2, 0, 40};
    sparks.insert(sparks.end(), v, v + 7);
}
EX(demo_crates) void demo_crates(int count) {
    Demo& d = *demo;
    const Vec3 at = d.w.position(d.car.body()) + rotate(d.w.rotation(d.car.body()), {0, 0, 16});
    for (int i = 0; i < count; ++i) d.boxes.push_back(add(d, BodyType::Dynamic, at + Vec3{0.9f * float(i % 5 - 2), 5 + 0.9f * float(i / 25), 0.9f * float(i / 5 % 5 - 2)}, {0.4f, 0.4f, 0.4f}, kBox, 200, 0.1f * float(i % 7)));
    keepFew(d);
}

// ---------------------------------------------------------------- speed test: the page measures the time

namespace {
struct Bench { World w; std::unique_ptr<Fracture> f; std::vector<Vehicle> cars; std::vector<Ragdoll> dolls; };
std::unique_ptr<Bench> bench;
}
EX(bench_make) void bench_make(int which) {
    bench = std::make_unique<Bench>();
    World& w = bench->w;
    w.params.groundPlane = true;
    BodyDef b; b.density = 500;
    if (which == 0 || which == 1) {  // a heap of boxes, balls and capsules that never sleeps
        const int n = which ? 1000 : 200, side = which ? 10 : 5;
        w.params.enableSleep = false;
        for (int i = 0; i < n; ++i) {
            b.position = {0.9 * (i % side) + 0.03 * (i % 7), 0.6 + 0.9 * (i / (side * side)), 0.9 * (i / side % side) + 0.03 * (i % 5)};
            if (i % 3 == 0) w.addBox(b, {0.4f, 0.4f, 0.4f}); else if (i % 3 == 1) w.addSphere(b, 0.4f); else w.addCapsule(b, 0.2f, 0.25f);
        }
        for (int s = 0; s < 4; ++s) {  // walls
            BodyDef c; c.type = BodyType::Static; const float m = 0.45f * float(side - 1), e = m + 1;
            c.position = {m + (s == 0 ? e : s == 1 ? -e : 0.0f), 5, m + (s == 2 ? e : s == 3 ? -e : 0.0f)};
            w.addBox(c, s < 2 ? Vec3{0.2f, 6, e} : Vec3{e, 6, 0.2f});
        }
    } else if (which == 2) {  // a pyramid of 210 boxes, awake
        w.params.enableSleep = false;
        for (int r = 0; r < 20; ++r) for (int i = 0; i < 20 - r; ++i) { b.position = {0.82 * (i + 0.5 * r), 0.4 + 0.8 * r, 0}; w.addBox(b, {0.4f, 0.4f, 0.4f}); }
    } else if (which == 3) {  // 20 cars
        for (int i = 0; i < 20; ++i) { bench->cars.emplace_back(w, vehiclePreset(VehiclePreset(i % 4)), DVec3{4.0 * i, 0.05, 0}); bench->cars.back().input.throttle = 0.6f; bench->cars.back().input.steer = 0.15f; }
    } else if (which == 4) {  // 12 ragdolls fall on stairs
        for (int i = 0; i < 8; ++i) { BodyDef c; c.type = BodyType::Static; c.position = {0, 0.15 * i, 0.4 * i}; w.addBox(c, {8, 0.15f, 0.4f}); }
        for (int i = 0; i < 12; ++i) bench->dolls.emplace_back(w, RagdollDef{}, DVec3{1.1 * i - 6, 2.5, 2.0});
    } else {  // a wall of about 200 bricks is hit by two heavy balls
        bench->f = std::make_unique<Fracture>(w);
        BodyDef c; c.type = BodyType::Static;
        bench->f->addBrickWall(c, 7, 3, {0.25f, 0.11f, 0.12f}, bench->f->brickWork());
        for (int i = 0; i < 2; ++i) { BodyDef k; k.position = {3.0 * i - 1.5, 1.3, -6.0 - 4 * i}; k.linearVelocity = {0, 1, 25}; k.density = 4000; w.addSphere(k, 0.4f); }
    }
}
EX(bench_step) void bench_step(int steps) {
    for (int i = 0; i < steps; ++i) {
        if (!bench->cars.empty()) updateVehicles(bench->w, bench->cars.data(), int(bench->cars.size()), kDt);
        for (Ragdoll& r : bench->dolls) r.update(bench->w, kDt);
        bench->w.step(kDt);
        if (bench->f) bench->f->step(kDt);
    }
}
EX(bench_hash) uint32_t bench_hash() { const uint64_t h = bench->w.stateHash(); return uint32_t(h ^ (h >> 32)); }
EX(bench_free) void bench_free() { bench.reset(); }
