// D3 Physics in a web page: the simulation side. index.html draws what this file tells it.
// Built by tools/build_demo.sh into one HTML file that works offline.
#include <algorithm>
#include <array>
#include <atomic>
#include <bit>
#include <cmath>
#include <cstring>
#include <functional>
#include <memory>
#include <vector>

#include "d3/core/detmath.h"
#include "d3/physics/d3/fracture.h"
#include "d3/physics/d3/hotvolume.h"
#include "d3/physics/d3/simulation.h"
#include "d3/physics/d3/ragdoll.h"
#include "d3/physics/d3/vehicle.h"
#include "d3/physics/d3/wet3d.h"
#include "d3/physics/d3/world.h"
#include "cloths.h"
#include "fire_cards.h"
#include "fire_haze.h"
#include "live_fire.h"
#include "fire_spread.h"
#include "sound_event.h"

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
constexpr float kFordX = -12, kFordZ = -2, kFordWide = 3.5f;
// The bottom of the ford, m, every 2 m eastwards from kFordX (from the middle of the pond). A loaded pickup floats until its cab has
// filled, so the hollow is long; the way out is gentle, or the bed would pour itself out over the tailgate and a loaded lorry,
// driven by its rear wheels alone, would not climb it (13 degrees; it gave up at 31, and at 18 now and then).
constexpr float kFord[15] = {0, -2, -3.4f, -3.6f, -3.6f, -3.15f, -2.7f, -2.25f, -1.8f, -1.35f, -1, -0.75f, -0.55f, -0.3f, 0};
float pondAt(float x, float z) {
    x -= kPondX; z -= kPondZ;
    const float a = (x + 0.5f) / 16.5f, b = z / 15.0f, bowl = -2.6f * (1 - smooth(0.45f, 1, std::sqrt(a * a + b * b))), beach = std::min(0.0f, -0.07f * (x + 16.5f));
    const float t = std::clamp(0.5f + (bowl - beach) / 0.6f, 0.0f, 1.0f);   // the higher one, with a round edge
    const float bed = beach + (bowl - beach) * t + 0.15f * t * (1 - t) * (t < 1 && t > 0 ? 1.0f : 0.0f);
    // A ford through its middle, west to east, by its heights every 2 m
    const float at = clampf(0.5f * (x - kFordX), 0, 14), in = (x > kFordX && x < 16 ? 1.0f : 0.0f) * smooth(kFordWide + 1.5f, kFordWide - 0.5f, std::fabs(z - kFordZ));
    const int k = std::min(int(at), 13);
    const float ford = kFord[k] + (kFord[k + 1] - kFord[k]) * (at - float(k));
    return std::min(0.0f, bed + (ford - bed) * in);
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

// Fires and explosions as they are seen: the hot gas of the library and what d3fire adds. Nothing of it acts on the scene.
// What the panel of the scene sets; outlives the scene.
struct Weather { float speed = 2.5f, from = 0.405f, humidity = 0.5f, kelvin = 293.15f, wet = 0, night = 0; } weather;   // m/s at 10 m; rad: to where it blows, from +x to +z
int firePuffs = 600;                       // parcels in a picture, chosen by its quality
int blastKind = 0;                         // 0 a charge on the ground, 1 petrol, 2 a charge in the soil
// The ground as a blast finds it: asphalt in the yard and on the road, sand around the pond, else earth under grass.
HotSoil soilHere(void*, double x, double z) {
    const Ground g = groundAt(float(x), float(z));
    const float px = std::max(std::fabs(float(x) - kPondX), std::fabs(float(z) - kPondZ));
    if (px < kPondHalf + 0.6f) return {1.0f, std::max(weather.wet, g.height < kPondLevel + 0.08f ? 1.0f : 0.0f), 0.9f};
    const bool hard = float(x * x + z * z) < 66 * 66 || std::fabs(g.side) < 8;
    return {hard ? 0.10f : 0.55f, weather.wet, hard ? 0.05f : 0.5f};
}
struct Blaze {
    HotGas gas;
    d3fire::After after;
    d3fire::FeelState feel;
    HotVolumes volumes{d3fire::kBoxes, 56};
    std::vector<float> seen;   // the parcels that are drawn as clouds: the balls of petrol and young smoke are in the films
    d3fire::FilmClock clock;
    double now = 0;            // s
    std::vector<float> lit;
    static HotParams params(World& w) {
        HotParams p; p.maxPuffs = d3fire::kPuffs; p.humidity = weather.humidity; p.ambient = weather.kelvin;
        p.ground = [](void*, double x, double z) { return bedAt(x, z); };
        p.soil = soilHere; p.findFires = false;   // feedFires() tells of all
        p.user = &w;
        p.open = [](void* user, const DVec3& from, Vec3 way) { const RayHit h = static_cast<World*>(user)->raycast({from.x, from.y + 0.15, from.z}, way); return h.hit ? h.fraction : 1.0f; };
        return p;
    }
    explicit Blaze(World& w) : gas(params(w)) { budget(); }
    void budget() { after.budget(firePuffs); gas.setBudget(firePuffs - d3fire::After::share(firePuffs)); }
    void step(const Environment& air) {
        gas.step(kDt, &air); now += double(kDt);
        after.step(kDt, air.params.wind.x, air.params.wind.z);
    }
};

struct Demo;
void takeWeather(Demo& d);
void feedFires(Demo& d);
constexpr float kFilmBurns = 0.006f;   // kg/(m^2 s), of a film of petrol

struct Wood { int body; float lit = 0, charred = 0, dose = 0, power = 0; DVec3 at{}; };   // s since it caught fire, 0: it does not burn; 0..1; (W/m^2)^2 s; W; m
struct Spill { uint32_t key; DVec3 at; float wide, left, wait = 0.8f; };   // m; kg; s until the fireball has gone up
// A place inside a car where the pond is not drawn: a box in the frame of the body, its floor floorX, floorZ times as wide
// as its top (more than 1: wider, as under a greenhouse). vessel: whose water stands there instead, an index into the car's
// list of hollows, -1: none. For the picture only, the physics does not know of them.
struct DryBox { Vec3 centre, half; float floorX = 1, floorZ = 1; int vessel = -1; };

struct Demo {
    Simulation sim;
    World& w = sim.world;
    Fracture* f = nullptr;
    d3cloth::Sheets cloths;
    Blaze blaze{sim.world};
    double tide = 0;         // s, of the wave maker
    Vehicle car;
    Wetness wet;             // water on the car, for the picture
    bool wetFits = false;    // its map lies on this car
    std::vector<int> hollows;   // vessels of the car
    std::vector<int> cargo; int cargoSheet = -1;   // on the car's deck, and the tarpaulin over it
    std::vector<Ragdoll> dolls;
    std::vector<uint8_t> down;
    int preset = 0;
    std::vector<std::pair<int, DVec3>> light;   // what a strong wind takes along, and where it stood
    std::vector<int> boxes;  // what the buttons threw in, the oldest go first
    std::vector<Wood> wood;  // crates that can burn
    uint32_t spilt = 0;
    std::vector<Spill> spills;   // petrol on the ground, of the last blast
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

// The bed of the driven car holds real liquid.
void liquidBed(Demo& d) {
    WaterSurface& water = d.sim.water();
    int bed = -1;
    for (int v : d.hollows) if (bed < 0 && v >= 0 && !water.vessels()[size_t(v)].def.enclosed) bed = v;
    water.setLiquidVessel(bed);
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
            if (half.x < 0.35f) return;   // a motorcycle has none
            VesselDef v; v.centre = at; v.half = half * 0.95f; v.enclosed = true;
            // the lines under the doors and up their edges, and the open underside of the engine
            for (int i = 0; i < 2; ++i) {
                const float s1 = i ? 1.0f : -1.0f, x = at.x + s1 * half.x, z = 0.45f * half.z;
                v.gaps[3 * i] = {{x, at.y - half.y, at.z - z}, {x, at.y - half.y, at.z + z}, 0.006f, {s1, 0, 0}};
                for (int k = 0; k < 2; ++k) v.gaps[3 * i + 1 + k] = {{x, at.y - half.y, at.z + (k ? z : -z)}, {x, at.y + half.y, at.z + (k ? z : -z)}, 0.002f, {s1, 0, 0}};
                v.leaks[i] = {at + Vec3{0.5f * s1 * half.x, -half.y, 0.85f * half.z}, 0.012f, 0};
            }
            list.push_back(v);
        };
        room(c.offset, c.half);
        if (c.cabinHalf.x > 0) room(c.cabinOffset, c.cabinHalf);
    }
    for (VesselDef& v : list) { v.body = d.car.body(); d.hollows.push_back(water.addVessel(v)); }
    liquidBed(d);
}

// Crates on the deck of the pickup and the lorry (their numbers in fit.h), under a tarpaulin.
void loadCar(Demo& d, Quat turn) {
    // The bed of the pickup stays empty: it carries water out of the pond. Crates under a sheet ride on the lorry.
    const bool lorry = d.preset == 8;
    if (!lorry) return;
    const float half = lorry ? 0.40f : 0.30f, floor = lorry ? 1.105f : 0.665f;
    const Vec3 deck{0, floor + half + 0.01f, lorry ? -1.025f : -1.71f};
    const int along = lorry ? 4 : 2;
    const int car = d.car.body(); const DVec3 at = d.w.position(car);
    for (int i = 0; i < 2 * along; ++i) {
        const Vec3 p = deck + Vec3{(float(i & 1) - 0.5f) * (2 * half + 0.02f), 0, (float(i / 2) - 0.5f * float(along - 1)) * (2 * half + 0.02f)};
        BodyDef b; b.position = d3cloth::plus(at, rotate(turn, p)); b.rotation = turn; b.density = 100; b.material = kBox; b.friction = 0.6f;
        d.cargo.push_back(d.w.addBox(b, {half, half, half}));
    }
    const Vec3 over = lorry ? Vec3{1.09f, half, 1.89f} : Vec3{0.86f, half, 0.84f};
    d.cargoSheet = d.cloths.cover(d.sim.soft(), car, at, turn, deck, over, lorry ? 0.55f : 0.35f, lorry ? 0.16f : 0.26f, lorry ? 0.17f : 0.13f, lorry ? 1.0f : 0.0f, 700).id;
}
void placeCar(Demo& d, int preset, Vec3 at, Quat turn) {
    if (d.cargoSheet >= 0) { d.cloths.remove(d.sim.soft(), d.cargoSheet); d.cargoSheet = -1; }
    for (int b : d.cargo) if (d.w.alive(b)) d.w.destroyBody(b);
    d.cargo.clear();
    if (d.car.body() >= 0) d.w.destroyBody(d.car.body());
    VehicleDef def = vehiclePreset(VehiclePreset(std::min(preset, 6)));
    BodyDef where; where.position = at; where.rotation = turn;
    const int body = fit.car ? fit.car(d.w, def, preset, where) : -1;
    auto surfaces = std::make_shared<SurfaceTable>();
    surfaces->of[kGrass] = {0.72f, 1.1f, 0.03f, 0};
    if (preset <= 6) { def.aero = yawAero(VehiclePreset(preset)); }   // the models bring their own
    def.surfaces = surfaces;
    d.car = body >= 0 ? Vehicle(d.w, def, body) : Vehicle(d.w, def, at, turn);
    d.preset = preset;
    d.wetFits = false;
    fillCar(d);
    if (body >= 0) loadCar(d, turn);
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
    liquidBed(d);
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

// Things for the wind: empty barrels, sheets of thin plywood, paper, cardboard boxes. A breeze leaves them, a gale does not.
void lightThings(Demo& d, const std::shared_ptr<const Hull>& barrel) {
    const auto keep = [&](int b) { d.light.push_back({b, d.w.position(b)}); };
    for (int i = 0; i < 4; ++i) {   // 8 kg, of plastic; two of them lie
        BodyDef b; b.position = {-11.5 - 1.1 * (i / 2), i > 1 ? 0.31 : 0.45, -28.0 + 1.3 * i}; b.density = 32; b.material = kMetal;
        if (i > 1) b.rotation = axisAngle({1, 0, 0}, 1.5707963f);
        keep(d.w.addHull(b, barrel));
    }
    for (int i = 0; i < 4; ++i) keep(add(d, BodyType::Dynamic, {-8.0f - 1.6f * float(i % 2), 0.007f, -27.0f + 1.1f * float(i / 2)}, {0.6f, 0.006f, 0.4f}, kBox, 200, 0.2f * float(i)));   // 2.4 kg/m^2, as plywood of 4 mm; thicker than that for the contacts
    for (int i = 0; i < 2; ++i) keep(add(d, BodyType::Dynamic, {-6.0f - 0.8f * float(i), 0.006f, -24.5f + 0.4f * float(i)}, {0.21f, 0.005f, 0.15f}, kConcrete, 8, 0.7f * float(i)));   // 5 g, thicker than paper is: thinner ones slip into rising ground
    for (int i = 0; i < 3; ++i) keep(add(d, BodyType::Dynamic, {-9.5f + 0.1f * float(i), 0.16f + 0.31f * float(i / 2), -23.5f + 0.7f * float(i % 2)}, {0.2f, 0.15f, 0.15f}, kBox, 14, 0.3f * float(i)));   // empty cardboard boxes, 0.5 kg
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
        for (int i = 0; i < 4; ++i) {   // posts at both ends of the ford
            const float x = kPondX + (i < 2 ? kFordX - 2 : 16.5f), z = kPondZ + kFordZ + (i % 2 ? 1.0f : -1.0f) * (i < 2 ? 3.6f : 5.0f);   // wider where a car comes out, askew
            add(d, BodyType::Static, {x, bedAt(x, z) + 0.7f, z}, {0.09f, 0.9f, 0.09f}, kCone, 300);
        }
        add(d, BodyType::Dynamic, {kPondX + 5, 0.2f, kPondZ + 9}, {1.5f, 0.15f, 1}, kBox, 450, 0.3f);
        addBoat(d, {kPondX + 1, 0.05f, kPondZ - 8.5f}, 1.1f);
    }
    lightThings(d, barrel);
    // a camp fire: a gas burner with crates around it that catch fire
    {
        EnvParams ep; ep.cellSize = 0.25f; ep.maxBricks = 16;
        // One tick over four steps: a third of the cost, the same flame. Two cycles always: with the one that lower quality
        // takes by itself the air gets faster and needs more sub-steps, and the whole costs more, not less.
        ep.stepsPerTick = 4; ep.pressureCycles = 2;
        Environment& air = d.sim.air(ep);
        EnvSource gas; gas.position = {kFireX, 0.35, kFireZ}; gas.radius = 0.35f; gas.gas = "CH4"; gas.moles = 0.13f;   // about 90 kW
        air.addSource(gas);
        air.ignite(gas.position, 0.5f);
        for (int i = 0; i < 5; ++i) {
            const float a = 1.2566f * float(i);
            const int b = add(d, BodyType::Dynamic, {kFireX + (i < 3 ? 0.80f : 1.0f) * det::cos(a), 0.4f, kFireZ + (i < 3 ? 0.80f : 1.0f) * det::sin(a)}, {0.35f, 0.35f, 0.35f}, kBox, 200, -a);
            EnvBody wood; wood.material = kEnvWood; wood.thickness = 0.01f;
            air.bindBody(b, wood);
            d.wood.push_back({b, i < 3 ? 45.0f + 10 * float(i) : 0.0f});   // three are alight already
        }
    }
    // a flag, and a banner to drive through
    {
        SoftWorld& soft = d.sim.soft();
        soft.params.wind = {3.5f, 0, 1.5f};
        add(d, BodyType::Static, {-6, 2.2f, -40}, {0.05f, 2.2f, 0.05f}, kMetal, 1000);
        soft.params.gusts = 0.18f;
        ClothDef c = clothOf(Fabric::Nylon); c.collide = false; c.allowSleep = false;
        const int flag = d.cloths.add(soft, d3cloth::kFlag, c, {-4.80, 3.6, -40}, {}, 25, 16, 2.3f, 1.4f).id;
        for (int r = 0; r < 16; ++r) soft.pin(flag, r * 25);
        for (int sx : {-1, 1}) add(d, BodyType::Static, {3.2f * float(sx), 1.7f, 18}, {0.1f, 1.7f, 0.1f}, kMetal, 1000);
        // held by ties that give way before the cloth does: whoever drives through takes it along
        ClothDef b = clothOf(Fabric::Tarpaulin); b.tearForce = 4500; b.thickness = 0.03f; b.allowSleep = false;
        d3cloth::Sheet& banner = d.cloths.add(soft, d3cloth::kBanner, b, {0, 1.55, 18}, {}, 33, 13, 6, 2.2f);
        banner.holds = 0.06f;
        for (int r = 0; r < 13; r += 4) for (int x : {0, 32}) { soft.pin(banner.id, r * 33 + x); soft.setPinStrength(banner.id, r * 33 + x, 900); }
    }
    // stores in the yard, covered against the rain
    {
        const Vec3 c{5.5f, 0, -33};
        for (int i = 0; i < 4; ++i) add(d, BodyType::Dynamic, c + Vec3{(float(i & 1) - 0.5f) * 0.82f, 0.4f, (float(i / 2) - 0.5f) * 0.82f}, {0.4f, 0.4f, 0.4f}, kBox, 200);
        d.cloths.cover(d.sim.soft(), -1, {c.x, 0, c.z}, {}, {0, 0.4f, 0}, {0.83f, 0.4f, 0.83f}, 0.68f, 0.10f, 0.18f, 1, 700);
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
    takeWeather(d);
}

// `mesh` is a shape for demo_hull() (kinds 0..3) or a car (4..6). It travels as the bits of a whole number, not as its value:
// a shape number runs into millions and past 2^24 a float would round it. Readers take the bits (Uint32Array in the page).
void item(float kind, int mesh, Vec3 p, Quat q, Vec3 s, float look, float seed) {
    const float v[] = {kind, std::bit_cast<float>(mesh), p.x, p.y, p.z, q.x, q.y, q.z, q.w, s.x, s.y, s.z, look, seed};
    items.insert(items.end(), v, v + 14);
}

}  // namespace

namespace {
// The fires that HotGas is told of: the gas of the camp fire, every crate that burns, and petrol that a blast has spilt.
// Whether a crate catches fire is found by the grid of the air (Environment). How it burns on is a rule here, as the
// grid takes a body for one lump: the fire creeps over a crate's sides at about 1.5 cm/s, wood chars by 0.65 mm a
// minute (EN 1995-1-2) and gives 87 kW a square metre with that: 0.65 mm/min * 500 kg/m^3 * 16 MJ/kg.
void feedFires(Demo& d) {
    HotGas& gas = d.blaze.gas;
    gas.burner({1, {kFireX, 0.05, kFireZ}, 0.7f, std::min(d.sim.air().stats().heatRelease, 90000.0f), 0});
    const float need = d3fire::doseToLight(std::max(weather.wet, 0.0f));   // fire_spread.h
    const Vec3 blow = Vec3{det::cos(weather.from), 0, det::sin(weather.from)} * weather.speed;
    for (Wood& c : d.wood) {
        if (c.lit > 0 || !d.w.alive(c.body)) continue;
        const Vec3 p = d.w.position(c.body);
        const auto from = [&](const DVec3& at, float power) {
            return d3fire::heatOn(p.x - float(at.x), p.y - float(at.y), p.z - float(at.z), power, blow.x, blow.z);
        };
        float q = from({kFireX, 0.4, kFireZ}, std::min(d.sim.air().stats().heatRelease, 90000.0f));
        for (const Wood& o : d.wood) if (o.lit > 0 && o.power > 1000) q += from(o.at, o.power);
        c.dose = d3fire::doseAfter(c.dose, q, kDt);
        if (q > 4000 && c.charred < 0.32f) c.charred += kDt * q * q / (1e8f * 40);   // it browns long before it lights; for the eye only
        if (c.dose > need) c.lit = kDt;
    }
    for (size_t i = 0; i < d.wood.size(); ++i) {
        Wood& c = d.wood[i];
        c.power = 0;
        const uint32_t key = 100 + uint32_t(i);
        if (!d.w.alive(c.body)) { if (c.lit > 0) gas.burner({key, {}, 1, 0, 0}); c.lit = 0; continue; }
        const Vec3 p = d.w.position(c.body);
        const WaterSample w = d.sim.water().sample(p.x, p.z);
        if (w.wet && double(p.y) < w.surface) { if (c.lit > 0) gas.burner({key, {}, 1, 0, 0}); c.lit = 0; continue; }   // it fell into the pond
        if (c.lit > 0 || d.sim.air().bodyState(c.body).burning) c.lit += kDt;
        if (c.lit <= 0) continue;
        c.charred = std::max(c.charred, 1 - det::exp(-c.lit / 25));
        const float area = std::min(1.0f, 0.2f + 0.02f * c.lit), left = std::max(0.0f, 1 - c.lit / 1850);   // 20 mm boards
        c.power = 87000 * area * left; c.at = {p.x, double(p.y), p.z};
        gas.burner({key, {p.x, double(p.y) + 0.05, p.z}, 0.75f, c.power, 0});
    }
    for (Spill& s : d.spills) {
        if (s.left <= 0 || (s.wait -= kDt) > 0) continue;
        // a deep pool of petrol burns 0.055 kg/(m^2 s) (V. Babrauskas, Fire Technology 19, 1983); a film that soaks into
        // the ground much less, here kFilmBurns (tuned to flames of about 1 m, as in real pictures). 44 MJ/kg, 70 % of it burnt.
        const float area = 0.785f * s.wide * s.wide, rate = kFilmBurns * area, wide = s.wide * std::sqrt(std::min(1.0f, s.left / (rate * 2.0f)));   // it burns out from its edge
        gas.burner({s.key, s.at, wide, kFilmBurns * 0.785f * wide * wide * 44e6f * 0.7f, 2});
        s.left -= kFilmBurns * 0.785f * wide * wide * kDt;
        if (s.left <= 0.03f * rate) { s.left = 0; gas.burner({s.key, s.at, 1, 0, 2}); }
    }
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
    d.car.input.afloat = d.sim.afloat(d.car.body());
    d.car.update(d.w, kDt);
    for (size_t i = 0; i < d.dolls.size(); ++i) {
        Ragdoll& g = d.dolls[i];
        if (!d.down[i] && (length(g.state().velocity) > 0.7f || g.state().error > 0.35f)) { d.down[i] = 1; g.fade(0.08f, 0, 0.15f); }
        g.update(d.w, kDt);
    }
    if (d.sim.stats().steps % 120 == 0) for (const auto& [b, home] : d.light) {   // what left the map or slipped under it comes back
        if (!d.w.alive(b)) continue;
        const DVec3 at = d.w.position(b);
        if (std::max(std::fabs(at.x), std::fabs(at.z)) < 250 && at.y > double(bedAt(at.x, at.z)) - 0.5) continue;
        d.w.setTransform(b, {home.x, home.y + 0.5, home.z}, {}); d.w.setLinearVelocity(b, {}); d.w.setAngularVelocity(b, {});
    }
    if (d.sim.stats().steps % 120 == 0) d.sim.air().ignite({kFireX, 0.35, kFireZ}, 0.5f);   // should somebody drive over it
    // the wave maker: air pressure over the deep end, two periods that are never quite in step
    d.tide += double(kDt);
    {
        const float t = float(d.tide), p = 1500 * det::sin(1.9f * t) * (0.75f + 0.25f * det::sin(0.37f * t));
        for (int i = -2; i <= 2; ++i) d.sim.water().pressure(double(kPondX + 10.5f - 0.25f * float(i * i)), double(kPondZ + 3.6f * float(i)), 2.6f, p);
    }
    std::fill(std::begin(d.car.input.wading), std::end(d.car.input.wading), 0.0f);
    if (d.sim.has(Part::Water)) for (int i = 0; i < d.car.wheelCount(); ++i) {
        const WheelDef& def = d.car.def.wheels[size_t(i)];
        DVec3 hub; Quat turn;
        d.car.wheelPose(d.w, i, hub, turn);
        const Vec3 arm = toVec3(hub) - toVec3(d.w.position(d.car.body())), v = d.w.linearVelocity(d.car.body()) + cross(d.w.angularVelocity(d.car.body()), arm);
        float twist = 0;
        const Vec3 f = d.sim.water().addWheel(hub, rotate(turn, {1, 0, 0}), def.radius, def.width, d.car.wheel(i).spin, v, kDt, &twist);
        if (lengthSq(f) > 0) d.w.applyForce(d.car.body(), f, hub);
        if (twist != 0) d.w.applyTorque(d.car.body(), rotate(turn, {twist, 0, 0}));
        d.car.input.wading[i] = twist * d.car.wheel(i).spin < 0 ? std::fabs(twist) : 0.0f;
    }
    d.sim.step(kDt);
    d.cloths.step(d.sim.soft(), d.w, kDt, weather.wet);
    feedFires(d);
    for (const Wood& i : d.wood) if (i.power > 1000 && d.w.alive(i.body)) d.cloths.heat(d.sim.soft(), d.w.position(i.body), i.power, Vec3{det::cos(weather.from), 0, det::sin(weather.from)} * weather.speed, kDt);
    d.blaze.step(d.sim.air());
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
    static std::vector<int> mine;
    for (int b : d.w.bodies()) {
        if (b == own) continue;
        const Vec3 at = d.w.position(b);
        const Quat q = d.w.rotation(b);
        d.w.shapes(b, mine);
        for (int s : mine) {
            if (!d.w.shape(s, v) || v.field) continue;
            const Vec3 p = at + rotate(q, v.position);
            const Quat r = q * v.rotation;
            float seed = float(uint32_t(s) * 2654435761u >> 24) / 255.0f, look = float(v.material);
            for (const Wood& c : d.wood) if (c.body == b && c.charred > 0) {   // charred, and glowing where the wind gets at it
                look += 0.49f * c.charred;
                seed = std::min(seed, 0.99f) + (c.lit > 0 ? std::floor(15 * std::min(1.0f, c.lit / 30) * std::min(1.0f, 0.6f + 0.07f * weather.speed)) : 0.0f);
            }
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
int liquidAt = -1;   // the one of vesselOut whose water is a mesh (WaterSurface::liquidVesselSurface), its columns show the wet floor alone; -1: none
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
void waterOut(const Vessel& v, Vec3 at, Quat turn, bool mesh = false) {
    constexpr int kN = Vessel::kCells;
    float damp = 0, rim = 2 * v.def.half.y; int shut = 0;
    for (float d : v.damp) damp = std::max(damp, d);
    for (int s = 0; s < 4; ++s) if (v.def.rim[s] > 2 * v.def.half.y * 1.001f) shut |= 1 << s; else rim = std::min(rim, v.def.rim[s]);
    const size_t slot = cellsOut.size() / (kN * kN * 4);
    const Vec3 n = rotate(turn * conj(v.rotation), v.normal);
    const bool shown = damp > 0 && slot < 8;
    if (mesh && shown) liquidAt = int(vesselOut.size() / 20);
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
        const float c[4] = {v.floor[q] + (mesh ? 0 : v.deep[q]) - v.def.half.y, mesh ? 0 : v.deep[q], v.stir[q], v.damp[q]};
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
    vesselOut.clear(); cellsOut.clear(); liquidAt = -1;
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
            bool closed = false;
            if (mine && box.vessel >= 0 && box.vessel < int(mine->size())) {
                const Vessel& v = all[size_t((*mine)[size_t(box.vessel)])];
                if (!v.def.enclosed) {   // an open bed: its water within its own walls and above its floor. The box of the shell is larger, water would show under and behind the tailgate
                    hollowOut(c, turn, box.half, box.floorX, box.floorZ, n, level, 0, 0);
                    if (v.alive) waterOut(v, at, turn, demo->sim.water().liquidVesselOn() && (*mine)[size_t(box.vessel)] == demo->sim.water().liquidVessel());
                    continue;
                }
                if (v.alive && v.volume > 0) {
                    const Quat since = turn * conj(v.rotation);   // the water goes with the body
                    n = rotate(since, v.normal);
                    const Vec3 surface = at + rotate(turn, v.def.centre) + rotate(since, between(v.centre, v.surface));
                    level = dot(n, surface - c); volume = v.volume; foam = v.foam;
                }
                closed = true;
            } else if (mine && box.vessel >= 0 && !mine->empty()) closed = all[size_t(mine->back())].def.enclosed;   // a motorcycle has no vessels at all
            hollowOut(c, turn, box.half, box.floorX, box.floorZ, n, level, volume, closed ? -1 - foam : foam);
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
            float sum = 0, k = 0, a = 0, f = 0, most = 0; u = v = 0;
            for (int b = std::max(0, j - 1); b <= std::min(n - 1, j + 1); ++b) for (int e = std::max(0, i - 1); e <= std::min(n - 1, i + 1); ++e) {
                const size_t q = size_t(b * n + e);
                if (flow[4 * q + 1] <= 0.002f) continue;
                const float g = (b == j || e == i ? 2.0f : 1.0f) * (flow[4 * q + 1] > 0.03f ? 1.0f : 0.01f);   // as fill.frag.glsl does it
                most = std::max(most, flow[4 * q + 1]);
                sum += g * flow[4 * q]; k += g; a += g * look[3 * q]; f += g * look[3 * q + 1]; u += g * flow[4 * q + 2]; v += g * flow[4 * q + 3];
            }
            const bool stone = m[0] > bed[c] + 0.04f;
            y = k > 0 ? std::min(sum / k, stone ? m[0] + (most > 0.03f ? 0.5f : -0.02f) : bed[c] + 0.004f) : stone ? std::max(bed[c] - 0.05f, level) : bed[c] - 0.05f;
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
    const Vec3 v = rotate(axisAngle({0, 1, 0}, turn), {0, 0, speed});
    demo->w.setLinearVelocity(demo->car.body(), v);
    for (int b : demo->cargo) demo->w.setLinearVelocity(b, v);
    if (demo->cargoSheet >= 0) demo->sim.soft().setVelocity(demo->cargoSheet, v);
}
static void keepFew(Demo& d) {
    while (d.boxes.size() > 300) { d.w.destroyBody(d.boxes.front()); d.boxes.erase(d.boxes.begin()); }
}
EX(demo_prop) void demo_prop(float kind, float x, float y, float z, float vx, float vz) {   // for pictures: 0 a crate on fire; 1 a block that moves on its way whatever comes; 2 the last of the burning crates gets a push, m/s; 3 a block that stands; 4, 5, 6 a crate, a barrel, a ball fall
    Demo& d = *demo; const int k = int(kind);
    if (k == 0) {
        const int b = add(d, BodyType::Dynamic, {x, y, z}, {0.35f, 0.35f, 0.35f}, kBox, 200, 0.3f);
        EnvBody wood; wood.material = kEnvWood; wood.thickness = 0.01f; d.sim.air().bindBody(b, wood); d.wood.push_back({b, 60});
    } else if (k >= 4) {   // 4 a crate, 5 a barrel, 6 a ball: falls from there
        BodyDef q; q.position = {x, y, z}; q.linearVelocity = {vx, 0, vz}; q.density = 600;
        if (k == 4) d.boxes.push_back(add(d, BodyType::Dynamic, {x, y, z}, {0.4f, 0.4f, 0.4f}, kBox, 200, 0.3f));
        else if (k == 5) { q.material = kMetal; d.boxes.push_back(d.w.addHull(q, makeCylinderHull(0.3f, 0.45f, 14))); }
        else { q.material = kBall; d.boxes.push_back(d.w.addSphere(q, 0.3f)); }
        if (k == 4) d.w.setLinearVelocity(d.boxes.back(), q.linearVelocity);
        keepFew(d);
    } else if (k == 2) { if (!d.wood.empty()) { d.w.setLinearVelocity(d.wood.back().body, {vx, 0, vz}); d.w.wake(d.wood.back().body); } }
    else { const int b = add(d, k == 1 ? BodyType::Kinematic : BodyType::Static, {x, y, z}, {0.45f, 0.12f, 0.45f}, kMetal, 1000); if (k == 1) d.w.setLinearVelocity(b, {vx, 0, vz}); }
}
EX(demo_roll) void demo_roll(float angle) {   // for pictures: the car turned about its length by so many rad, where it is
    const int b = demo->car.body();
    placeCar(*demo, demo->preset, demo->w.position(b), demo->w.rotation(b) * axisAngle({0, 0, 1}, angle));
}
EX(demo_fill) void demo_fill(float cubic) {   // for pictures: so many m^3 into every open vessel; below 0: into every room of the car
    WaterSurface& w = demo->sim.water();
    for (size_t k = 0; k < w.vessels().size(); ++k) if (const Vessel& v = w.vessels()[k]; v.alive && v.def.enclosed == (cubic < 0) && (cubic > 0 || v.def.body == demo->car.body())) w.giveVessel(int(k), int64_t(double(std::fabs(cubic)) / w.unitVolume()));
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
        const float v[] = {float(q.position.x), float(q.position.y), float(q.position.z), r, q.velocity.x, q.velocity.y, q.velocity.z, q.span > 0 ? (q.pours ? -q.grain[2] : q.grain[2]) : q.crowd, q.air, float(uint32_t(q.units) * 2654435761u >> 16) / 65535.0f, q.age, q.mist ? 1.0f : q.span > 0 ? 2.0f + std::min(1.0f, q.torn) : 0.0f,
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
// the car lies below the face of its box (255: all through it), and how high the pond stands there (0: no water, else 128 + 200 for a metre above
// its rest), for six faces of 16 x 8 side by side; then the trails, 48 rows a face; null while it is dry. demo_car_wet_info(): 16 floats:
// place and turn of the body, middle and half size of the box in its frame, and where water on it is pulled to there, wind
// included, in g.
constexpr int kCarWet = 96 * 296 * 4;
EX(demo_car_wet) const uint8_t* demo_car_wet() {
    static uint8_t out[kCarWet], film[kWetCells], beads[kWetCells];
    const Wetness& w = demo->wet;
    if (!w.size() || !w.body(0).wet) return nullptr;
    w.copy(0, film, beads);
    const DVec3 at = demo->w.position(w.body(0).def.body); const Quat turn = demo->w.rotation(w.body(0).def.body);
    const bool near = demo->sim.has(Part::Water) && std::fabs(at.x - kPondX) < kPondHalf + 4 && std::fabs(at.z - kPondZ) < kPondHalf + 4;
    for (int c = 0; c < kWetCells; ++c) {
        const int f = c / (kWetU * kWetV), k = c % (kWetU * kWetV), o = 4 * (k / kWetU * 96 + f * kWetU + k % kWetU);
        const WetBody& b = w.body(0);
        const Vec3 deep = b.spot[c] - b.def.centre;
        const int a = f / 2;
        const float in = a == 0 ? std::fabs(deep.x) / b.def.half.x : a == 1 ? std::fabs(deep.y - (f & 1 ? -1 : 1) * b.def.half.y) / b.def.half.y : std::fabs(deep.z) / b.def.half.z;
        out[o] = film[c]; out[o + 1] = beads[c]; out[o + 2] = uint8_t(std::min(255.0f, 127.5f * (a == 1 ? in : 1 - in)));
        out[o + 3] = 0;
        if (!near) continue;
        const DVec3 p = d3cloth::plus(at, rotate(turn, b.spot[c]));
        const WaterSample s = demo->sim.water().sample(p.x, p.z);
        if (s.wet && s.depth > 0.02f) out[o + 3] = uint8_t(std::clamp(128.0f + 200.0f * (float(s.surface) - kPondLevel), 1.0f, 255.0f));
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
// Fires and explosions, in the records of fire_event.h, hotgas.h and hotvolume.h. demo_puffs() gathers them all, so it is
// called first, once a step. demo_fire_counts() says how many of each: puffs, flames, glows, shocks, embers, scorches,
// booms, boxes. demo_matter(i), demo_light(i): the cells of box i.
static d3fire::FrameData blazeOut;
// What live fire has to know (live_fire.h): the fires, and every solid shape near one, as boxes, balls and capsules.
static void gatherLive(d3fire::FrameData& f) {
    f.fires.clear(); f.solids.clear();
    std::array<int, 64> found{}; int count = 0; std::array<float, 64> burns{};
    const World& w = demo->w;
    auto fire = [&](const Vec3& p, float wide, float what, float power, float key, const Vec3& v) {
        if (f.fires.size() >= size_t(d3fire::kFires * d3fire::kFireFloats)) return;
        const float r[d3fire::kFireFloats] = {p.x, p.y, p.z, wide, what, clampf(power, 0.05f, 1.0f), key, bedAt(p.x, p.z), v.x, v.y, v.z}; f.fires.insert(f.fires.end(), r, r + d3fire::kFireFloats);
        const float a = std::max(2.0f, 0.9f * wide); Aabb box; box.lo = {p.x - a, p.y - a, p.z - a}; box.hi = {p.x + a, p.y + 1.6f * a, p.z + a};
        for (int b : w.overlapBox(box)) if (count < 64 && std::find(found.begin(), found.begin() + count, b) == found.begin() + count) found[size_t(count++)] = b;
    };
    for (size_t i = 0; i < demo->wood.size(); ++i) if (const Wood& c = demo->wood[i]; c.lit > 0 && c.power > 0 && w.alive(c.body)) fire(w.position(c.body), 0.8f, 0, c.power / 87000, float(100 + i), w.linearVelocity(c.body));
    for (size_t i = 0; i + 12 <= f.flames.size(); i += 12) if (const float* p = &f.flames[i]; p[11] > 0.5f) fire({p[0], p[1], p[2]}, p[3], p[11], p[11] > 1.5f ? 1.0f : p[4] / 60000, 1000 + 4096 * p[10], {});
    for (size_t i = 0; i + 8 <= f.booms.size(); i += 8) if (const float* p = &f.booms[i]; p[7] <= 0 && p[5] > 0 && p[3] < 8) {   // balls of petrol, as wide as Roberts (1982) found them: 5.8 M^(1/3) m
        const size_t at = f.fires.size();
        fire({p[0], p[1] + 0.3f, p[2]}, 5.8f * det::cbrt(p[5]), 3, 1 - p[3] / 10, 5000 + 977 * p[6], {});
        if (f.fires.size() > at) { f.fires[at + 12] = p[3]; f.fires[at + 13] = p[6]; }
    }
    for (size_t i = 0; i + 8 <= f.booms.size(); i += 8) if (const float* p = &f.booms[i]; p[7] == 0 && !(p[5] > 0) && p[3] < 9) {   // a charge: its smoke and the dust that it throws up
        const size_t at = f.fires.size();
        fire({p[0], p[1] + 0.3f, p[2]}, 4.6f * det::cbrt(p[4]), 4, 1, 5000 + 977 * p[6], {});
        if (f.fires.size() > at) { f.fires[at + 11] = soilHere(nullptr, p[0], p[2]).shade; f.fires[at + 12] = p[3]; f.fires[at + 13] = p[6]; }
    }
    for (const Wood& c : demo->wood) if (c.lit > 0) for (int k = 0; k < count; ++k) if (found[size_t(k)] == c.body) burns[size_t(k)] = clampf(c.power / 87000, 0.0f, 1.0f);
    for (int k = 0; k < count; ++k) {
        const int b = found[size_t(k)]; const Quat turn = w.rotation(b); const Vec3 at = w.position(b), spin = w.angularVelocity(b);
        for (int s : w.shapes(b)) {
            ShapeView v; if (f.solids.size() >= size_t(d3fire::kSolids * d3fire::kSolidFloats) || !w.shape(s, v) || v.sensor) continue;
            float kind = 0; Vec3 half = v.half, mid = v.position;
            if (v.type == ShapeType::Sphere) { kind = 1; half = {v.radius, 0, 0}; }
            else if (v.type == ShapeType::Capsule) { kind = 2; half = {v.radius, v.half.y, 0}; }
            else if (v.type == ShapeType::Hull && v.hull) { half = (v.hull->bounds.hi - v.hull->bounds.lo) * 0.5f; mid = mid + rotate(v.rotation, (v.hull->bounds.hi + v.hull->bounds.lo) * 0.5f); }
            else if (v.type != ShapeType::Box) continue;
            const Vec3 p = at + rotate(turn, mid), u = w.velocityAt(b, {p.x, double(p.y), p.z}); const Quat q = turn * v.rotation;
            const float r[d3fire::kSolidFloats] = {p.x, p.y, p.z, kind, half.x, half.y, half.z, burns[size_t(k)], q.x, q.y, q.z, q.w, u.x, u.y, u.z, 0.16f, spin.x, spin.y, spin.z, float(std::fmod(float(b % 1000) * 0.618f, 1.0f))};
            f.solids.insert(f.solids.end(), r, r + d3fire::kSolidFloats);
        }
    }
}
// The smoke of a sheet of petrol is in its film up to the edge of that; from there on it is parcels, that come in over the
// whole width of the plume. False: the parcel is drawn.
// Where the renderer shows live fire (LiveFire::space()): its own smoke is seen there, the parcels take over near the top.
// Written by the thread that draws; for the picture only.
static std::atomic<float> liveSpace[16];
EX(demo_live_space) void demo_live_space(const float* p) { for (int i = 0; i < 16; ++i) liveSpace[i].store(p[i], std::memory_order_relaxed); }
static float beyondLive(const HotPuff& q) {
    float left = 1;
    for (int b = 0; b < 2; ++b) {
        float s[8]; for (int k = 0; k < 8; ++k) s[k] = liveSpace[b * 8 + k].load(std::memory_order_relaxed);
        if (s[6] <= 0 || q.x < s[0] || q.x > s[0] + s[3] || q.z < s[2] || q.z > s[2] + s[5] || q.y < s[1]) continue;
        left = std::min(left, 1 - s[6] * (1 - clampf((q.y - s[1] - 0.72f * s[4]) / (0.25f * s[4]), 0.0f, 1.0f)));
    }
    return left;
}
static bool smokeInFilm(const d3fire::FrameData& f, HotPuff& q) {
    for (size_t i = 0; i + 12 <= f.flames.size(); i += 12) {
        const float* p = &f.flames[i]; if (p[11] < 1.5f) continue;
        const float wind = std::sqrt(p[8] * p[8] + p[9] * p[9]), x = q.x - p[0], y = q.y - p[1], z = q.z - p[2], along = (x * p[8] + z * p[9]) / std::max(wind, 0.1f), D = p[3];
        if (std::fabs(x) + std::fabs(z) > 1.2f * D + std::max(along, 0.0f) * 1.8f + 0.6f * y) continue;
        const d3fire::Reach r = d3fire::petrolReach(D, p[5], wind);
        const float out = std::max(y / r.high, along / r.along), in = clampf((out - 0.62f) / 0.3f, 0.0f, 1.0f);
        if (in <= 0) return true;
        const float a = 6.2831853f * std::fmod(q.seed * 91, 1.0f), far = 0.34f * D * std::sqrt(std::fmod(q.seed * 57, 1.0f));
        q.extinction *= in; q.x += far * det::cos(a); q.z += far * det::sin(a); q.radius = std::max(q.radius, 0.2f * D);
        return false;
    }
    return false;
}
EX(demo_puffs) const float* demo_puffs() {
    d3fire::FrameData& f = blazeOut;
    Blaze& b = demo->blaze;
    const HotGas& g = b.gas;
    auto take = [](std::vector<float>& v, int most, int width, auto&& fill) { v.resize(size_t(most * width)); v.resize(size_t(fill(v.data(), most) * width)); };
    f.puffs.reserve(size_t(d3fire::kPuffs * d3fire::kPuffFloats));
    take(f.puffs, d3fire::kPuffs, d3fire::kPuffFloats, [&](float* p, int n) { return g.puffs(reinterpret_cast<HotPuff*>(p), n); });
    take(f.flames, d3fire::kFlames, 12, [&](float* p, int n) { return g.flames(reinterpret_cast<HotFlame*>(p), n); });
    take(f.glows, d3fire::kGlows, 8, [&](float* p, int n) { return g.lights(reinterpret_cast<HotLight*>(p), n); });
    take(f.shocks, d3fire::kShocks, d3fire::kShockFloats, [&](float* p, int n) { return g.shocks(reinterpret_cast<HotShock*>(p), n); });
    // the light sways with the flames; and up to six crates near by that throw a shadow go along as lights of power -1
    std::vector<float>& lit = b.lit; lit = f.glows;
    for (size_t i = 0; i < f.glows.size(); i += 8) {
        float* q = &f.glows[i]; const float t = float(std::fmod(b.now, 1000.0)) + 3.7f * float(i / 8), r = std::min(q[3], 0.6f);
        q[0] += r * (0.30f * det::sin(t * 6.1f) + 0.15f * det::sin(t * 13.7f)); q[2] += r * (0.30f * det::sin(t * 7.3f + 1) + 0.15f * det::sin(t * 11.9f));
        q[4] *= std::clamp((q[5] - 950) / 400, 0.0f, 1.0f);   // colder than that nearly all of it is heat, not light
        // explosive without petrol flashes for some hundredths of a second, then its cloud is black
        for (size_t k = 0; k + 8 <= f.booms.size(); k += 8) if (const float* m = &f.booms[k]; !(m[5] > 0)) {
            const float x = m[0] - q[0], y = m[1] - q[1], z = m[2] - q[2];
            if (x * x + y * y + z * z < 16 && m[3] < 2) q[4] *= det::exp(-std::max(0.0f, m[3] - 0.03f) / 0.025f);
        }
        q[4] *= 1 + 0.12f * det::sin(t * 9.7f) + 0.08f * det::sin(t * 17.3f);
    }
    if (const size_t lights = f.glows.size()) {
        float best[6] = {16, 16, 16, 16, 16, 16}; Vec3 at[6]; int count = 0;
        auto look = [&](int body) {
            if (!demo->w.alive(body)) return;
            const Vec3 p = demo->w.position(body); float least = 1e9f;
            for (size_t i = 0; i < lights; i += 8) { const float x = lit[i] - p.x, y = lit[i + 1] - p.y, z = lit[i + 2] - p.z, r = x * x + y * y + z * z; if (r > 0.5f) least = std::min(least, r); }
            for (int k = 0; k < 6; ++k) if (least < best[k]) { for (int m = 5; m > k; --m) { best[m] = best[m - 1]; at[m] = at[m - 1]; } best[k] = least; at[k] = p; count = std::min(count + 1, 6); break; }
        };
        for (const Wood& c : demo->wood) look(c.body);
        for (int c : demo->boxes) look(c);
        for (int k = 0; k < count; ++k) { const float v[8] = {at[k].x, at[k].y, at[k].z, 0.42f, -1}; f.glows.insert(f.glows.end(), v, v + 8); }
    }
    f.embers.clear(); f.scorch.clear(); f.booms.clear();
    b.after.write(f);
    // The front of a blast is seen for a moment only, and its cloud not at all in dry air. HotShock tells how much of the light one crossing
    // of the cloud takes; the picture needs that by the metre. Drops large enough to be seen need some thousandths of a second to
    // grow and a lot of vapour, so a small charge leaves none (how much, by eye).
    for (size_t i = 0; i + d3fire::kShockFloats <= f.shocks.size(); i += d3fire::kShockFloats) {
        float* q = &f.shocks[i]; float kg = 0;
        for (size_t k = 0; k + 8 <= f.booms.size(); k += 8) if (const float* m = &f.booms[k]; std::fabs(m[0] - q[0]) + std::fabs(m[2] - q[2]) < 0.5f && std::fabs(m[3] - q[5]) < 0.1f) kg = m[4];
        const float damp = clampf((f.weather[3] - 0.70f) / 0.20f, 0.0f, 1.0f), big = clampf((det::cbrt(kg) - 0.9f) / 1.3f, 0.0f, 1.0f), age = q[5] / 0.09f;
        q[10] = -det::log(1 - 0.98f * clampf(q[10], 0.0f, 1.0f)) / std::max(q[9] - q[8], 0.2f) * damp * big * det::exp(-age * age);
        q[7] *= det::exp(-age * age * 0.5f);
        if (q[7] < 0.003f) q[7] = 0;
    }
    gatherLive(f);
    b.clock.step(f, kDt, f.clock);
    b.seen.reserve(size_t((d3fire::kPuffs + 200) * d3fire::kPuffFloats)); b.seen.clear();
    for (size_t i = 0; i < f.puffs.size(); i += size_t(d3fire::kPuffFloats)) {
        HotPuff q; std::memcpy(&q, &f.puffs[i], sizeof q);
        if (q.petrol > 0) continue;   // a film shows it (fire_cards.h)
        if (q.kind == 1 && smokeInFilm(f, q)) continue;
        else if (q.kind == 1) {
            // Smoke of a fire. It grows out of the tips of the film; it left them in gusts, a little to this side and to that,
            // so the column swells and winds; and what has lost its heat and hangs still comes apart.
            const float t = std::min(1.0f, q.age / 0.7f), born = float(std::fmod(b.now - double(q.age), 1000.0)), up = std::min(q.age, 7.0f);
            const float gust = 0.6f * det::sin(born * 7.3f) + 0.4f * det::sin(born * 3.1f + 1), speed = std::sqrt(q.vx * q.vx + q.vy * q.vy + q.vz * q.vz);
            const float still = std::clamp((speed - 0.35f) / 1.3f, 0.0f, 1.0f), thin = q.age < 0.6f ? 1.0f : 1 + (still - 1) * std::min(1.0f, q.age - 0.6f);
            q.extinction *= t * t * (3 - 2 * t) * (1 + 0.75f * gust) * thin;
            q.radius *= 1 + 0.25f * gust;
            q.x += up * (0.16f * det::sin(born * 2.3f) + 0.09f * det::sin(born * 5.1f + 2)); q.z += up * (0.16f * det::sin(born * 1.9f + 4) + 0.09f * det::sin(born * 4.3f));
        }
        q.extinction *= beyondLive(q); if (q.extinction < 1e-4f) continue;
        const float* v = &q.x;
        if (q.kind == 1 && q.radius > 0.5f && b.seen.size() + 5 * size_t(d3fire::kPuffFloats) + (f.puffs.size() - i) <= f.puffs.size() + size_t(200 * d3fire::kPuffFloats)) {
            // A wide fire sends up few and big parcels. Each is drawn as five smaller ones with the same soot, that lag behind
            // and turn about each other, so the column is lumps and rags, not one egg.
            const HotPuff whole = q; const float run = std::sqrt(q.vx * q.vx + q.vy * q.vy + q.vz * q.vz) * 0.9f;
            for (int k = 0; k < 5; ++k) {
                const float a = 6.2831853f * (q.seed * 7 + 0.382f * float(k)) + 0.5f * std::min(q.age, 12.0f) * (k & 1 ? 1.0f : -0.7f), h = float(k) * 0.5f - 1, far = (0.45f + 0.5f * std::fmod(q.seed * 31 + 0.618f * float(k), 1.0f)) * whole.radius;
                const float size = 0.42f + 0.22f * std::fmod(q.seed * 57 + 0.755f * float(k), 1.0f);
                q.radius = whole.radius * size; q.extinction = whole.extinction * 0.2f / (size * size * size);
                q.x = whole.x + far * det::cos(a) + h * 0.35f * run * whole.vx / std::max(run, 0.1f); q.z = whole.z + far * det::sin(a) + h * 0.35f * run * whole.vz / std::max(run, 0.1f);
                q.y = whole.y + h * std::max(0.5f * whole.radius, 0.35f * run); q.seed = std::fmod(whole.seed + 0.21f * float(k), 1.0f);
                b.seen.insert(b.seen.end(), v, v + d3fire::kPuffFloats);
            }
            continue;
        }
        b.seen.insert(b.seen.end(), v, v + d3fire::kPuffFloats);
    }
    const int n = b.volumes.build(reinterpret_cast<const HotPuff*>(b.seen.data()), int(b.seen.size()) / d3fire::kPuffFloats, HotParams{}.sun, firePuffs <= 160 ? 24 : firePuffs <= 600 ? 40 : 56, kDt);
    f.boxes.clear();
    for (int i = 0; i < n; ++i) { const float* q = &b.volumes.box(i).x; f.boxes.insert(f.boxes.end(), q, q + d3fire::kBoxFloats); }
    const Vec3 wind = demo->sim.air().params.wind;
    const float w[] = {wind.x, wind.y, wind.z, weather.humidity, weather.kelvin, weather.wet, weather.night, d3fire::visibility(weather.humidity)};
    std::copy(w, w + 8, f.weather);
    return f.puffs.data();
}
// Hot air that bends light (fire_haze.h), from the last demo_puffs(): 8 floats each.
int hazeCount = 0;
EX(demo_haze) const float* demo_haze(float ex, float ey, float ez) {
    static d3fire::Haze out[d3fire::kHazes];
    hazeCount = d3fire::hazes(blazeOut, std::fmod(demo->blaze.now, 1000.0), ex, ey, ez, out, d3fire::kHazes);
    return &out[0].x;
}
EX(demo_haze_count) int demo_haze_count() { return hazeCount; }
EX(demo_haze_looks) float demo_haze_looks() { return d3fire::kHazeLooks; }
EX(demo_mirage) float demo_mirage() { return d3fire::mirage(blazeOut.weather); }

// The films of fire (film.h). The page puts the packed file into demo_film_space(bytes), then asks for each film:
// demo_film(i, small) unpacks one: width, height, frames, planes of the fine sheet, where the three sheets are; null: no such film.
// demo_cards(): where they stand as seen from an eye, 32 floats each (fire_cards.h); how many: demo_card_count().
static std::vector<uint8_t> filmFile;
static d3film::Film filmHeads[d3fire::kFilms];
static const d3film::Film* filmOf[d3fire::kFilms];
static int cardCount = 0;
EX(demo_film_space) uint8_t* demo_film_space(int bytes) { filmFile.resize(size_t(std::max(bytes, 0))); return filmFile.data(); }
EX(demo_film_kinds) int demo_film_kinds() { return d3fire::kFilms; }
EX(demo_film) const uint32_t* demo_film(int kind, int small) {
    static uint32_t out[8]; static d3film::Sheets sheets;
    if (kind < 0) { filmFile = {}; sheets = {}; return nullptr; }   // done
    for (const auto& [head, data] : d3film::open(filmFile.data(), filmFile.size())) {
        if (d3fire::filmKind(head.name) != kind || !d3film::sheets(head, data, small != 0, sheets)) continue;
        filmHeads[kind] = head; filmOf[kind] = &filmHeads[kind];
        const uint32_t v[8] = {uint32_t(sheets.w), uint32_t(sheets.h), uint32_t(head.n), uint32_t(head.fine), uint32_t(uintptr_t(sheets.fine.data())), uint32_t(uintptr_t(sheets.mid.data())), uint32_t(uintptr_t(sheets.side.data())), uint32_t(sheets.side.size())};
        std::copy(v, v + 8, out);
        return out;
    }
    return nullptr;
}
static d3fire::LiveFire pageLive;   // of the page; the native renderer has its own
EX(demo_cards) const float* demo_cards(float ex, float ey, float ez) {
    static d3fire::Card out[d3fire::kCards];
    cardCount = d3fire::cards(blazeOut, filmOf, ex, ey, ez, 0, out, d3fire::kCards, &pageLive);
    return out[0].foot;
}
EX(demo_live_program) const char* demo_live_program(int i) { return i < d3fire::kLivePasses ? d3fire::liveProgram(i) : ""; }
EX(demo_live_level) const float* demo_live_level(int look) {   // boxes, textures of each, then width and height of every texture
    static float out[2 + 2 * d3fire::kLiveTex]; const d3fire::LiveLevel l = d3fire::liveLevel(look); out[0] = float(l.boxes); out[1] = float(d3fire::kLiveTex);
    for (int i = 0; i < d3fire::kLiveTex; ++i) { int s[2]; d3fire::LiveFire::size(l, i, s); out[2 + 2 * i] = float(s[0]); out[3 + 2 * i] = float(s[1]); }
    pageLive.reset();
    return out;
}
EX(demo_live) const float* demo_live(int look, float ex, float ey, float ez, double time) {   // one picture on: the passes to run, 48 floats each (LivePass); look 0: off
    pageLive.step(blazeOut, d3fire::liveLevel(look), time, ex, ey, ez); if (look > 0) pageLive.look(blazeOut, time, ex, ey, ez); else pageLive.views.clear();
    float space[16]; pageLive.space(space); demo_live_space(space);
    return pageLive.passes.empty() ? nullptr : &pageLive.passes[0].prog;
}
EX(demo_live_fade) int demo_live_fade(int on) { return on ? pageLive.fade() : pageLive.fading = false; }   // before the cells change in size; 1: the films have taken over
EX(demo_live_count) int demo_live_count(int views) { return int(views ? pageLive.views.size() : pageLive.passes.size()); }
EX(demo_live_list) const float* demo_live_list(int box) { return pageLive.list[box]; }
EX(demo_live_views) const float* demo_live_views() { return pageLive.views.empty() ? nullptr : pageLive.views[0].at; }   // 32 floats each (LiveView)
EX(demo_card_count) int demo_card_count() { return cardCount; }
EX(demo_flames) const float* demo_flames() { return blazeOut.flames.data(); }
EX(demo_glows) const float* demo_glows() { return blazeOut.glows.data(); }
EX(demo_shocks) const float* demo_shocks() { return blazeOut.shocks.data(); }
EX(demo_embers) const float* demo_embers() { return blazeOut.embers.data(); }
EX(demo_scorch) const float* demo_scorch() { return blazeOut.scorch.data(); }
EX(demo_booms) const float* demo_booms() { return blazeOut.booms.data(); }
EX(demo_boxes) const float* demo_boxes() { return blazeOut.boxes.data(); }
EX(demo_matter) const uint8_t* demo_matter(int box) { return demo->blaze.volumes.matter(box); }
EX(demo_light) const uint8_t* demo_light(int box) { return demo->blaze.volumes.light(box); }
EX(demo_sky) const float* demo_sky() { return blazeOut.weather; }   // 8 floats, see FrameData::weather
EX(demo_fire_counts) const float* demo_fire_counts() {
    static float out[8];
    const d3fire::FrameData& f = blazeOut;
    const size_t n[] = {f.puffs.size() / d3fire::kPuffFloats, f.flames.size() / 12, f.glows.size() / 8, f.shocks.size() / d3fire::kShockFloats, f.embers.size() / 8, f.scorch.size() / 4, f.booms.size() / 8, f.boxes.size() / d3fire::kBoxFloats};
    for (int i = 0; i < 8; ++i) out[i] = float(n[i]);
    return out;
}
// Shake of a camera at that place, m, and the bang that arrives there now (0: none); from the last demo_puffs().
EX(demo_feel) const float* demo_feel(float ex, float ey, float ez) {
    static d3fire::Feel f;
    f = d3fire::feel(blazeOut.booms.data(), int(blazeOut.booms.size() / 8), ex, ey, ez, demo->blaze.feel);
    return &f.dx;
}
EX(demo_fire_quality) void demo_fire_quality(int puffs) { firePuffs = std::clamp(puffs, 0, d3fire::kPuffs); if (demo) demo->blaze.budget(); }
EX(demo_blast_kind) void demo_blast_kind(int kind) { blastKind = std::clamp(kind, 0, 2); }
// Wind in m/s at 10 m and where it blows to (rad, from +x to +z), relative humidity 0..1, air in degrees C, wetness of the
// ground 0..1, 1 at night. It reaches the air, the cloths and the hot gas; the water and the tyres do not know of it.
namespace {
void takeWeather(Demo& d) {
    const Vec3 wind = Vec3{det::cos(weather.from), 0, det::sin(weather.from)} * weather.speed;
    d.sim.air().params.wind = wind;
    d.sim.air().params.gust = 0.3f;
    d.sim.air().params.ambientTemperature = weather.kelvin;
    d.sim.soft().params.wind = wind;
    d.blaze.gas.weather(weather.kelvin, weather.humidity);
    WetParams& w = d.wet.params;
    w.kelvin = weather.kelvin; w.humidity = weather.humidity; w.breeze = weather.speed; w.sun = 500 * (1 - weather.night); w.sunFrom = {0.48029f, 0.72043f, -0.50030f};   // SUN of common.glsl
}
}  // namespace
EX(demo_weather) void demo_weather(float speed, float to, float humidity, float celsius, float wet, float night) {
    weather = {std::clamp(speed, 0.0f, 30.0f), to, std::clamp(humidity, 0.05f, 1.0f), std::clamp(celsius, -40.0f, 50.0f) + 273.15f, std::clamp(wet, 0.0f, 1.0f), std::clamp(night, 0.0f, 1.0f)};
    if (demo) takeWeather(*demo);
}
EX(demo_hot_hash) uint32_t demo_hot_hash() {   // of the gas and of all that was shown last
    uint64_t h = demo->blaze.gas.stateHash();
    for (const std::vector<float>* v : {&blazeOut.puffs, &blazeOut.flames, &blazeOut.embers, &blazeOut.scorch, &blazeOut.booms, &blazeOut.boxes})
        for (float x : *v) h = (h ^ std::bit_cast<uint32_t>(x)) * 1099511628211ull;
    for (size_t i = 0; i < blazeOut.boxes.size() / size_t(d3fire::kBoxFloats); ++i) {
        const HotBox& b = demo->blaze.volumes.box(int(i));
        const size_t n = size_t(b.nx) * size_t(b.ny) * size_t(b.nz) * 4;
        for (size_t k = 0; k < n; ++k) h = (h ^ (uint64_t(demo_matter(int(i))[k]) << 8 | demo_light(int(i))[k])) * 1099511628211ull;
    }
    return uint32_t(h ^ (h >> 32));
}
// The cloths, see cloths.h and shaders/cloth.vert.glsl. info[26]: how many floats.
EX(demo_cloth) const float* demo_cloth() {
    static std::vector<float> out;
    demo->cloths.show(demo->sim.soft(), out);
    info[26] = float(out.size());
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
    // ---- what is seen of it. The pushes above are the same for every kind: they are a rule of the game.
    {
        const float bed = bedAt(at.x, at.z);
        const WaterSample w = d.sim.water().sample(at.x, at.z);
        d3fire::Charge q{at.x, at.y, at.z, blastKind == 1 ? 3.0f : 0.0f, blastKind == 1 ? 0.1f : 1.0f, blastKind == 2 ? 0.35f : 0.0f, 0, 0, at.y - bed, false};
        q.water = w.wet && w.depth > 0.25f && at.y < float(w.surface) + 1.6f;   // over water of any depth the charge drops in
        const HotSoil soil = soilHere(nullptr, at.x, at.z);
        q.loose = blastKind == 2 ? 1.0f : soil.loose; q.wet = soil.wet;
        if (q.water) { q.y = float(w.surface); d.sim.water().blast({at.x, w.surface, at.z}, 1.9f, 90000); }
        else {
            d.sim.water().blast({at.x, at.y, at.z}, 1.6f, 40000);
            q.y = blastKind == 1 ? bed + 0.4f : bed + 0.1f; q.high = q.y - bed;   // the pushes start at the height of the car, the charge lies on the ground
            d.blaze.gas.blast({{at.x, double(q.y), at.z}, q.fuelKg, q.chargeKg, q.depth});
            if (blastKind == 1) {   // a tenth of the petrol never flies: it burns where it fell, for some seconds
                for (const Spill& old : d.spills) d.blaze.gas.burner({old.key, old.at, 1, 0, 2});
                d.spills.clear();
                // one low carpet; as it goes out from its edge, two puddles are left
                for (int k = 0; k < 3; ++k) {
                    const float turn = 2.6f * float(k) + 0.7f * float(d.spilt), wide = k == 0 ? 6.0f : 1.7f - 0.3f * float(k), off = k == 0 ? 0.0f : 1.6f, sx = float(at.x) + off * det::cos(turn), sz = float(at.z) + off * det::sin(turn);
                    d.spills.push_back({200 + d.spilt++ % 24, {sx, double(bed) + 0.02, sz}, wide, kFilmBurns * 0.785f * wide * wide * (k == 0 ? 7.0f : 2.5f + 1.2f * float(k)), k == 0 ? 0.5f : 7.0f});
                }
            }
        }
        d.blaze.after.blast(q);
    }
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

#include "sound_gather.h"   // what the sound is told
