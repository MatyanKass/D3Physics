// D3 Physics in a web page: the simulation side. index.html draws what this file tells it.
// Built by tools/build_demo.sh into one HTML file that works offline.
#include <algorithm>
#include <cmath>
#include <memory>
#include <vector>

#include "d3/core/detmath.h"
#include "d3/physics/d3/fracture.h"
#include "d3/physics/d3/ragdoll.h"
#include "d3/physics/d3/vehicle.h"
#include "d3/physics/d3/world.h"

#define EX(name) extern "C" __attribute__((export_name(#name)))

using namespace d3;
using namespace d3::phys::dim3;

namespace {

constexpr float kDt = 1 / 60.0f;
constexpr int kSide = 257;
constexpr float kCell = 2;
enum Look : uint8_t { kRoad = 1, kGrass, kBox, kBrick, kGlass, kMetal, kConcrete, kCone, kDummy, kBall };

float smooth(float a, float b, float x) { const float t = std::clamp((x - a) / (b - a), 0.0f, 1.0f); return t * t * (3 - 2 * t); }

// The track: distance of the centre line from the middle of the map, by direction.
float lineAt(float a) { return 135 + 32 * det::sin(2 * a) + 16 * det::sin(3 * a + 1); }
float roadHeight(float a) { return 2.5f + 2.5f * det::sin(2 * a + 0.6f); }
struct Ground { float height, side, along; };  // m; m from the centre line (outwards positive); m along it, roughly
Ground groundAt(float x, float z) {
    const float r = std::sqrt(x * x + z * z), a = det::atan2(z, x), line = lineAt(a), d = r - line;
    const float road = roadHeight(a) * smooth(70, 95, r);
    const float hills = 9 * smooth(12, 90, d) * (1 + 0.6f * det::sin(x * 0.031f) * det::cos(z * 0.027f) + 0.4f * det::sin(x * 0.07f + z * 0.05f));
    return {road + hills, d, a * line};
}

struct Demo {
    World w;
    std::unique_ptr<Fracture> f;
    Vehicle car;
    std::vector<Ragdoll> dolls;
    std::vector<uint8_t> down;
    int preset = 0;
    std::vector<int> boxes;  // what the buttons threw in, the oldest go first
};
std::unique_ptr<Demo> demo;
std::vector<float> items, hullOut, info(32), terrain, sparks;

int add(Demo& d, BodyType type, Vec3 p, Vec3 half, Look look, float density, float turn = 0) {
    BodyDef b;
    b.type = type; b.position = p; b.density = density; b.material = look;
    b.rotation = axisAngle({0, 1, 0}, turn);
    b.friction = look == kGlass ? 0.4f : 0.6f;
    return d.w.addBox(b, half);
}

void placeCar(Demo& d, int preset, Vec3 at, Quat turn) {
    if (d.car.body() >= 0) d.w.destroyBody(d.car.body());
    VehicleDef def = vehiclePreset(VehiclePreset(preset));
    auto surfaces = std::make_shared<SurfaceTable>();
    surfaces->of[kGrass] = {0.72f, 1.1f, 0.03f, 0};
    def.surfaces = surfaces;
    d.car = Vehicle(d.w, def, at, turn);
    d.preset = preset;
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
    d.f = std::make_unique<Fracture>(d.w);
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
    const auto barrel = makeCylinderHull(0.3f, 0.45f, 14);
    for (int i = 0; i < 12; ++i) { BodyDef b; b.position = {30 + 0.7 * (i % 4), 0.45 + 0.9 * (i / 4), -12}; b.density = 250; b.material = kMetal; d.w.addHull(b, barrel); }
    const auto cone = makeConeHull(0.2f, 0.6f, 10);
    for (int i = 0; i < 9; ++i) { BodyDef b; b.position = {4.0 * (i % 2) - 2, 0.15, -30.0 + 5 * i}; b.density = 60; b.material = kCone; d.w.addHull(b, cone); }
    // ramps
    const Vec3 wedge[] = {{-2.5f, 0, -4}, {2.5f, 0, -4}, {-2.5f, 0, 4}, {2.5f, 0, 4}, {-2.5f, 1.7f, 4}, {2.5f, 1.7f, 4}};
    const auto ramp = buildHull(wedge, 6);
    for (int i = 0; i < 2; ++i) { BodyDef b; b.type = BodyType::Static; b.position = i ? DVec3{-30, 0, 10} : DVec3{42, 0, 10}; b.material = kMetal; d.w.addHull(b, ramp); }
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

void item(float kind, float mesh, Vec3 p, Quat q, Vec3 s, float look, float seed) {
    const float v[] = {kind, mesh, p.x, p.y, p.z, q.x, q.y, q.z, q.w, s.x, s.y, s.z, look, seed};
    items.insert(items.end(), v, v + 14);
}

}  // namespace

EX(demo_init) void demo_init(int preset) { build(std::clamp(preset, 0, 6)); }

EX(demo_input) void demo_input(float throttle, float brake, float steer, float handbrake, float nitro) {
    VehicleInput& in = demo->car.input;
    in.throttle = throttle; in.brake = brake; in.steer = steer; in.handbrake = handbrake; in.nitro = nitro;
    in.pitch = throttle - brake; in.yaw = steer;
}

EX(demo_step) void demo_step() {
    Demo& d = *demo;
    d.car.update(d.w, kDt);
    for (size_t i = 0; i < d.dolls.size(); ++i) {
        Ragdoll& g = d.dolls[i];
        if (!d.down[i] && (length(g.state().velocity) > 0.7f || g.state().error > 0.35f)) { d.down[i] = 1; g.fade(0.08f, 0, 0.15f); }
        g.update(d.w, kDt);
    }
    d.w.step(kDt);
    d.f->step(kDt);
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
                case ShapeType::Box: item(0, float(s), p, r, v.half, look, seed); break;
                case ShapeType::Sphere: item(1, float(s), p, r, {v.radius, v.radius, v.radius}, look, seed); break;
                case ShapeType::Capsule: item(2, float(s), p, r, {v.radius, v.half.y, v.radius}, look, seed); break;
                case ShapeType::Hull: item(3, float(s), p, r, {1, 1, 1}, look, seed); break;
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
                       float(d.w.bodyCount()), float(d.w.awakeCount()), float(d.f->stats().pieces), float(d.w.contactCount()), float(d.w.memoryBytes() + d.f->memoryBytes()) / 1048576.0f, float(s.wheelsOnGround), d.car.def.engine.maxRpm, s.driftAngle};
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
EX(demo_buffer) float* demo_buffer() { static float b[64]; return b; }

EX(demo_car) void demo_car(int preset) {
    Demo& d = *demo;
    const Vec3 at = d.w.position(d.car.body());
    const Vec3 ahead = rotate(d.w.rotation(d.car.body()), {0, 0, 1});
    placeCar(d, std::clamp(preset, 0, 6), at + Vec3{0, 0.6f, 0}, axisAngle({0, 1, 0}, det::atan2(ahead.x, ahead.z)));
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
