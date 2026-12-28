#include "d3/physics/c_api3d_sim.h"
#include "c_api3d_impl.h"
#include "d3/physics/d3/character.h"
#include "d3/physics/d3/simulation.h"
#include "d3/physics/d3/vehicle.h"
#include "d3/physics/d3/wet3d.h"
#include <algorithm>
#include <cmath>
#include <cstring>
#include <memory>
#include <optional>
#include <vector>

using namespace d3;
using namespace d3::phys::dim3;
using namespace d3::phys::dim3::capi;

struct d3p3_sim {
    std::unique_ptr<Simulation> s;
    std::unique_ptr<d3p3_world> world;
    std::vector<std::optional<Vehicle>> cars;
    std::vector<std::optional<Character>> people;
    int matter[6] = {-1, -1, -1, -1, -1, -1};
    PropertyRegistry reg;
    LiquidMesh zoneMesh;
    Wetness wet;
    int parts = -1;                       // the parts and the number of matters reg knows

    explicit d3p3_sim(std::unique_ptr<Simulation> from) : s(std::move(from)), world(std::make_unique<d3p3_world>(s->world, d3p3_world::Borrow{})) {
        s->beforeStep = [this](Simulation& sim, float dt) {
            for (auto& c : cars) if (c && sim.world.alive(c->body())) { c->input.afloat = sim.afloat(c->body()); c->update(sim.world, dt); }
            for (auto& p : people) if (p) p->update(sim.world, dt);
            // water on bodies follows the state of the step before this one
            if (wet.size()) wet.step(dt, sim.world, sim.has(Part::Water) ? &sim.water() : nullptr);
        };
    }
    const Property* find(const char* name) {
        if (!name) return nullptr;
        int now = 0;
        for (int i = 0; i < kParts; ++i) now |= s->has(Part(i)) ? 1 << i : 0;
        for (int m : matter) now += m >= 0 ? 1 << kParts : 0;   // each kind of matter brings names of its own
        if (now != parts) { reg = PropertyRegistry(); s->registerProperties(reg, ""); parts = now; }
        return reg.find(name);
    }
    int kindOf(int m) {
        if (m < 0 || m > 5) return -1;
        if (matter[m] < 0) {
            const Matter all[] = {Matter::water(), Matter::honey(), Matter::mud(), Matter::sand(), Matter::snow(), Matter::jelly()};
            matter[m] = s->particles().addMatter(all[m]);
        }
        return matter[m];
    }
};

namespace {
// Reading a part must not make it: const access answers null when it is missing.
template <class F> auto* part(const d3p3_sim* s, Part p, F get) { using T = std::remove_reference_t<decltype(get(*s->s))>; return s && s->s->has(p) ? &get(*s->s) : static_cast<T*>(nullptr); }
WaterSurface* waterOf(const d3p3_sim* s) { return part(s, Part::Water, [](Simulation& q) -> WaterSurface& { return q.water(); }); }
ParticleMatter* matterOf(const d3p3_sim* s) { return part(s, Part::Particles, [](Simulation& q) -> ParticleMatter& { return q.particles(); }); }
SoftWorld* softOf(const d3p3_sim* s) { return part(s, Part::Soft, [](Simulation& q) -> SoftWorld& { return q.soft(); }); }
Environment* airOf(const d3p3_sim* s) { return part(s, Part::Air, [](Simulation& q) -> Environment& { return q.air(); }); }
Flux* lightOf(const d3p3_sim* s) { return part(s, Part::Light, [](Simulation& q) -> Flux& { return q.light(); }); }
Fracture* fractureOf(const d3p3_sim* s) { return part(s, Part::Debris, [](Simulation& q) -> Fracture& { return q.fracture(); }); }

template <class T> T* at(std::vector<std::optional<T>>& v, int i) { return i >= 0 && i < int(v.size()) && v[size_t(i)] ? &*v[size_t(i)] : nullptr; }
template <class T> const T* at(const std::vector<std::optional<T>>& v, int i) { return i >= 0 && i < int(v.size()) && v[size_t(i)] ? &*v[size_t(i)] : nullptr; }
template <class T> int keep(std::vector<std::optional<T>>& v, T&& x) {
    for (size_t i = 0; i < v.size(); ++i) if (!v[i]) { v[i] = std::move(x); return int(i); }
    v.push_back(std::move(x));
    return int(v.size()) - 1;
}
float unit(float v, float lo) { return std::isfinite(v) ? std::clamp(v, lo, 1.0f) : 0.0f; }
bool ok(d3p3_pos p) { return std::isfinite(p.x) && std::isfinite(p.y) && std::isfinite(p.z); }
bool ok(d3p3_vec p) { return std::isfinite(p.x) && std::isfinite(p.y) && std::isfinite(p.z); }
bool good(double v) { return v > 0 && std::isfinite(v); }
Quat turn(d3p3_quat q) { const Quat r = in(q); const float n = r.x * r.x + r.y * r.y + r.z * r.z + r.w * r.w; return n > 1e-12f && std::isfinite(n) ? normalize(r) : Quat{}; }
}  // namespace

extern "C" {

// ---------------------------------------------------------------- the whole
d3p3_sim* d3p3_sim_create(int threads, int adaptive) {
    SimulationDef d; d.threads = std::max(threads, 0); d.adaptive = adaptive != 0;
    return new d3p3_sim(std::make_unique<Simulation>(d));
}
void d3p3_sim_destroy(d3p3_sim* s) { delete s; }
d3p3_sim* d3p3_sim_copy(const d3p3_sim* s) {
    if (!s) return nullptr;
    auto* c = new d3p3_sim(s->s->clone());
    c->cars = s->cars; c->people = s->people; c->wet = s->wet;
    std::copy(std::begin(s->matter), std::end(s->matter), c->matter);
    return c;
}
d3p3_world* d3p3_sim_world(d3p3_sim* s) { return s ? s->world.get() : nullptr; }
void d3p3_sim_step(d3p3_sim* s, float dt) { if (s) s->s->step(dt); }
int d3p3_sim_update(d3p3_sim* s, float seconds) { return s ? s->s->update(seconds) : 0; }
float d3p3_sim_alpha(const d3p3_sim* s) { return s ? s->s->alpha() : 0; }
uint64_t d3p3_sim_hash(const d3p3_sim* s) {
    if (!s) return 0;
    uint64_t h = s->s->stateHash();
    for (const auto& c : s->cars) if (c) h = h * 0x100000001B3ULL ^ c->stateHash();
    if (s->wet.size()) h = h * 0x100000001B3ULL ^ s->wet.stateHash();
    for (const auto& p : s->people) if (p) h = h * 0x100000001B3ULL ^ p->stateHash();
    return h;
}
size_t d3p3_sim_memory(const d3p3_sim* s) { return s ? sizeof *s + s->s->memoryBytes() + s->cars.capacity() * sizeof(Vehicle) + s->people.capacity() * sizeof(Character) : 0; }
void d3p3_sim_set_viewer(d3p3_sim* s, d3p3_pos p) { if (s && ok(p)) s->s->viewer = in(p); }
void d3p3_sim_explode(d3p3_sim* s, d3p3_pos center, double joules) { if (s && ok(center)) s->s->explode(in(center), joules); }
int d3p3_sim_rung(const d3p3_sim* s) { return s ? s->s->governor.rung() : 0; }
void d3p3_sim_set_rung(d3p3_sim* s, int rung) {
    if (!s) return;
    Governor& g = s->s->governor;
    if (g.params.fixed >= 0) g.params.fixed = std::clamp(rung, 0, Governor::kRungs - 1); else g.set(rung);
}
float d3p3_sim_ms(const d3p3_sim* s, int p) { return !s || p >= kParts ? 0 : (p < 0 ? s->s->stats().msTotal : s->s->stats().ms[size_t(p)]); }
int d3p3_sim_set(d3p3_sim* s, const char* name, double value) {
    const Property* p = s ? s->find(name) : nullptr;
    if (!p) return 1;
    if (!p->set) return 2;
    if (!(value >= p->min && value <= p->max)) return 3;
    p->set(value);
    return 0;
}
double d3p3_sim_get(d3p3_sim* s, const char* name) { const Property* p = s ? s->find(name) : nullptr; return p ? p->get() : 0; }

// ---------------------------------------------------------------- vehicles
int d3p3_vehicle_create(d3p3_sim* s, int preset, d3p3_pos position, d3p3_quat rotation) {
    if (!s || !ok(position) || preset < 0 || preset > D3P3_MOTORCYCLE) return -1;
    Vehicle v(s->s->world, vehiclePreset(VehiclePreset(preset)), in(position), turn(rotation));
    return v.body() < 0 ? -1 : keep(s->cars, std::move(v));
}
void d3p3_vehicle_destroy(d3p3_sim* s, int v) { if (Vehicle* c = s ? at(s->cars, v) : nullptr) { s->s->world.destroyBody(c->body()); s->cars[size_t(v)].reset(); } }
void d3p3_vehicle_drive(d3p3_sim* s, int v, const d3p3_vehicle_input* i) {
    Vehicle* c = s && i ? at(s->cars, v) : nullptr;
    if (!c) return;
    c->input.throttle = unit(i->throttle, 0); c->input.brake = unit(i->brake, 0); c->input.steer = unit(i->steer, -1);
    c->input.handbrake = unit(i->handbrake, 0); c->input.nitro = unit(i->nitro, 0);
    c->input.pitch = unit(i->pitch, -1); c->input.roll = unit(i->roll, -1); c->input.yaw = unit(i->yaw, -1);
}
int d3p3_vehicle_read(const d3p3_sim* s, int v, d3p3_vehicle_state* o) {
    const Vehicle* c = s ? at(s->cars, v) : nullptr;
    if (o) *o = {};
    if (!c) return 0;
    const VehicleState& q = c->state();
    if (o) *o = {c->body(), q.gear, q.wheelsOnGround, q.speed, q.rpm, q.engineLoad, q.driftAngle, q.airTime, q.landing, q.nitro, q.airShare};
    return 1;
}
int d3p3_vehicle_wheels(const d3p3_sim* s, int v, d3p3_wheel* o, int capacity) {
    const Vehicle* c = s ? at(s->cars, v) : nullptr;
    if (!c) return 0;
    if (o) for (int i = 0; i < c->wheelCount() && i < capacity; ++i) {
        DVec3 p; Quat r;
        c->wheelPose(s->s->world, i, p, r);
        o[i] = {out(p), out(r), c->def.wheels[size_t(i)].radius, c->def.wheels[size_t(i)].width, c->wheel(i).skid, c->wheel(i).grounded};
    }
    return c->wheelCount();
}

static d3p3_vehicle_aero out(const AeroDef& a) { return {a.drag, a.liftFront, a.liftRear, a.airDensity, a.side, a.sidePoint, a.sideHeight, a.towDrag, a.dirtyFront}; }
int d3p3_vehicle_aero_get(const d3p3_sim* s, int v, d3p3_vehicle_aero* o) {
    const Vehicle* c = s ? at(s->cars, v) : nullptr;
    if (o) *o = {};
    if (!c) return 0;
    if (o) *o = out(c->def.aero);
    return 1;
}
void d3p3_vehicle_aero_set(d3p3_sim* s, int v, const d3p3_vehicle_aero* a) {
    Vehicle* c = s && a ? at(s->cars, v) : nullptr;
    if (!c) return;
    auto keepIn = [](float x, float lo, float hi, float was) { return x >= lo && x <= hi ? x : was; };  // a bad number changes nothing
    AeroDef& d = c->def.aero;
    d.drag = keepIn(a->drag, 0, 50, d.drag);
    d.liftFront = keepIn(a->lift_front, -10, 20, d.liftFront);
    d.liftRear = keepIn(a->lift_rear, -10, 20, d.liftRear);
    d.airDensity = keepIn(a->air_density, 0, 100, d.airDensity);
    d.side = keepIn(a->side, 0, 100, d.side);
    d.sidePoint = keepIn(a->side_point, -1, 1, d.sidePoint);
    d.sideHeight = keepIn(a->side_height, -2, 5, d.sideHeight);
    d.towDrag = keepIn(a->tow_drag, 0, 5, d.towDrag);
    d.dirtyFront = keepIn(a->dirty_front, 0, 5, d.dirtyFront);
}
void d3p3_vehicle_aero_yaw(int preset, d3p3_vehicle_aero* o) {
    if (!o) return;
    *o = preset >= 0 && preset <= D3P3_MOTORCYCLE ? out(yawAero(VehiclePreset(preset))) : d3p3_vehicle_aero{};
}

// ---------------------------------------------------------------- characters
int d3p3_character_create(d3p3_sim* s, d3p3_pos feet, float radius, float height) {
    if (!s || !ok(feet)) return -1;
    CharacterDef d;
    if (good(double(radius))) d.radius = radius;
    if (good(double(height))) d.height = std::max(height, 2 * d.radius);
    return keep(s->people, Character(s->s->world, d, in(feet)));
}
void d3p3_character_destroy(d3p3_sim* s, int i) { if (Character* c = s ? at(s->people, i) : nullptr) { c->destroy(s->s->world); s->people[size_t(i)].reset(); } }
void d3p3_character_move(d3p3_sim* s, int i, d3p3_vec d, int jump, int sprint, int crouch) {
    Character* c = s ? at(s->people, i) : nullptr;
    if (!c) return;
    c->input.move = ok(d) ? in(d) : Vec3{};
    c->input.jump = jump != 0; c->input.sprint = sprint != 0; c->input.crouch = crouch != 0;
}
void d3p3_character_teleport(d3p3_sim* s, int i, d3p3_pos feet) { if (Character* c = s && ok(feet) ? at(s->people, i) : nullptr) c->teleport(s->s->world, in(feet)); }
int d3p3_character_read(const d3p3_sim* s, int i, d3p3_character_state* o) {
    const Character* c = s ? at(s->people, i) : nullptr;
    if (o) *o = {};
    if (!c) return 0;
    const CharacterState& q = c->state();
    if (o) *o = {out(c->position()), out(q.velocity), out(q.groundNormal), c->grounded(), q.groundBody, q.crouching, q.eyeHeight, q.airTime};
    return 1;
}

// ---------------------------------------------------------------- things that break
int d3p3_breakable(d3p3_sim* s, int body, int material) {
    return s && material >= 0 && material < kFractureBuiltinCount && s->s->world.alive(body) && s->s->fracture().makeBreakable(body, material);
}
int d3p3_brick_wall(d3p3_sim* s, d3p3_pos bottom, d3p3_quat rotation, float width, float height, d3p3_vec half) {
    if (!s || !ok(bottom) || !good(double(width)) || !good(double(height)) || !ok(half) || !(std::min({half.x, half.y, half.z}) > 0)) return -1;
    if (width / half.x * (height / half.y) > 80000) return -1;   // more than 20000 bricks: surely a mistake in the units
    BodyDef b; b.type = BodyType::Static; b.position = in(bottom); b.rotation = turn(rotation);
    return s->s->fracture().addBrickWall(b, width, height, in(half), s->s->fracture().brickWork());
}
int d3p3_shatter(d3p3_sim* s, int body, d3p3_pos point, d3p3_vec direction, int pieces, int* o, int capacity) {
    if (!s || !ok(point) || !ok(direction) || pieces < 2 || !s->s->world.alive(body)) return 0;
    const std::vector<int> made = s->s->fracture().shatter(body, in(point), in(direction), std::min(pieces, 1024));
    if (o) for (int i = 0; i < int(made.size()) && i < capacity; ++i) o[i] = made[size_t(i)];
    return int(made.size());
}
int d3p3_cracks(const d3p3_sim* s, d3p3_crack* o, int capacity) {
    const Fracture* f = fractureOf(s);
    if (!f) return 0;
    const std::vector<CrackEvent>& c = f->cracks();
    if (o) for (int i = 0; i < int(c.size()) && i < capacity; ++i) { const CrackEvent& e = c[size_t(i)]; o[i] = {e.body, e.material, e.pieces, e.bonds, out(e.point), out(e.normal), e.energy, e.area}; }
    return int(c.size());
}

// ---------------------------------------------------------------- water
int d3p3_water_make(d3p3_sim* s, d3p3_pos middle, int nx, int nz, float cell, int sea) {
    if (!s || s->s->has(Part::Water) || !ok(middle) || nx < 1 || nz < 1 || nx > 4096 || nz > 4096 || !good(double(cell))) return 0;
    WaterDesc d; d.origin = in(middle); d.nx = nx; d.nz = nz; d.cell = cell; d.edge = sea ? WaterDesc::Sea : WaterDesc::Wall;
    s->s->water(d);
    return 1;
}
void d3p3_water_size(const d3p3_sim* s, int* nx, int* nz, float* cell) {
    const WaterSurface* w = waterOf(s);
    if (nx) *nx = w ? w->nx() : 0;
    if (nz) *nz = w ? w->nz() : 0;
    if (cell) *cell = w ? w->cell() : 0;
}
void d3p3_water_ground(d3p3_sim* s, const float* h) {
    WaterSurface* w = waterOf(s);
    if (w && h) for (int j = 0; j < w->nz(); ++j) for (int i = 0; i < w->nx(); ++i, ++h) if (std::isfinite(*h)) w->setGround(i, j, double(*h));
}
void d3p3_water_ground_from_world(d3p3_sim* s, double top, double bottom, double otherwise) { if (WaterSurface* w = waterOf(s)) w->setGroundFrom(s->s->world, top, bottom, otherwise); }
void d3p3_water_fill(d3p3_sim* s, double level) { WaterSurface* w = waterOf(s); if (w && std::isfinite(level)) w->fill(level); }
void d3p3_water_fill_lake(d3p3_sim* s, double x, double z, double level) { WaterSurface* w = waterOf(s); if (w && ok(d3p3_pos{x, level, z})) w->fillLake(x, z, level); }
void d3p3_water_wind(d3p3_sim* s, float speed, float direction, int waves) {
    WaterSurface* w = waterOf(s);
    if (w && speed >= 0 && std::isfinite(speed) && std::isfinite(direction)) w->ocean = Ocean::wind(speed, direction, std::clamp(waves, 0, 64));
}
int d3p3_water_source(d3p3_sim* s, d3p3_pos c, float radius, float rate) { WaterSurface* w = waterOf(s); return w && ok(c) && good(double(radius)) && std::isfinite(rate) ? w->addSource(in(c), radius, rate) : -1; }
d3p3_water_sample d3p3_water_at(const d3p3_sim* s, double x, double z) {
    const WaterSurface* w = waterOf(s);
    if (!w || !ok(d3p3_pos{x, 0, z})) return {};
    const WaterSample q = w->sample(x, z);
    return {q.wet, q.surface, q.depth, out(q.normal), out(q.velocity)};
}
int d3p3_water_heights(const d3p3_sim* s, float* o, int capacity) {
    const WaterSurface* w = waterOf(s);
    if (!w) return 0;
    if (o && capacity > 0) { std::vector<float> h; w->copyHeights(h); std::copy_n(h.begin(), std::min(size_t(capacity), h.size()), o); }
    return w->nx() * w->nz();
}
void d3p3_water_air(d3p3_sim* s, int on) { if (WaterSurface* w = waterOf(s)) w->params.air = on != 0; }
int d3p3_water_look(const d3p3_sim* s, float* o, int capacity) {
    const WaterSurface* w = waterOf(s);
    if (!w || !w->params.air) return 0;
    if (o && capacity > 0) { std::vector<float> h; w->copyLook(h); std::copy_n(h.begin(), std::min(size_t(capacity), h.size()), o); }
    return w->nx() * w->nz() * 3;
}
void d3p3_water_add_air(d3p3_sim* s, double x, double z, float radius, float m3) { if (WaterSurface* w = waterOf(s)) w->addAir(x, z, radius, m3); }
void d3p3_water_add_wheel(d3p3_sim* s, const double* hub, const float* axle, float radius, float width, float spin, const float* v, float dt, float* o) {
    Vec3 f;
    WaterSurface* w = waterOf(s);
    if (w && hub && axle && v) f = w->addWheel({hub[0], hub[1], hub[2]}, {axle[0], axle[1], axle[2]}, radius, width, spin, {v[0], v[1], v[2]}, dt);
    if (o) { o[0] = f.x; o[1] = f.y; o[2] = f.z; }
}
int d3p3_water_drops(const d3p3_sim* s, float* o, int capacity) {
    const WaterSurface* w = waterOf(s);
    if (!w) return 0;
    const std::vector<SprayDrop>& d = w->drops();
    if (o) for (int i = 0; i < int(d.size()) && i < capacity; ++i) { const SprayDrop& q = d[size_t(i)]; o[4 * i] = float(q.position.x); o[4 * i + 1] = float(q.position.y); o[4 * i + 2] = float(q.position.z); o[4 * i + 3] = q.radius; }
    return int(d.size());
}
int d3p3_water_spray(const d3p3_sim* s, d3p3_water_drop* o, int capacity) {
    const WaterSurface* w = waterOf(s);
    if (!w) return 0;
    const std::vector<SprayDrop>& d = w->drops();
    if (o) for (int i = 0; i < int(d.size()) && i < capacity; ++i) {
        const SprayDrop& q = d[size_t(i)];
        o[i] = {out(q.position), out(q.velocity), q.radius, q.units, q.air, q.mist, q.span, out(q.wide), out(q.along), q.torn, q.fine, q.spread};
    }
    return int(d.size());
}
double d3p3_water_unit(const d3p3_sim* s) { const WaterSurface* w = waterOf(s); return w ? w->unitVolume() : 0; }
int d3p3_water_add_drop(d3p3_sim* s, d3p3_pos p, d3p3_vec v, int units) {
    WaterSurface* w = waterOf(s);
    if (!w || !ok(p) || !finite(in(v)) || units <= 0) return 0;
    const size_t n = w->drops().size();
    SprayDrop q;
    q.position = in(p); q.velocity = in(v); q.units = units;
    q.radius = det::cbrt(float(double(units) * w->unitVolume() * 0.2387324146));   // 3 / (4 pi)
    w->addDrop(q);
    return w->drops().size() > n;
}
int d3p3_water_crests(d3p3_sim* s, d3p3_water_crest* o, int capacity, int take) {
    WaterSurface* w = waterOf(s);
    if (!w) return 0;
    const std::vector<CrestEvent>& c = w->crests();
    const int n = int(c.size());
    if (!o) return n;
    for (int i = 0; i < n && i < capacity; ++i) { const CrestEvent& q = c[size_t(i)]; o[i] = {out(q.position), out(q.velocity), q.units, q.width}; }
    if (take && n > 0 && n <= capacity) { std::vector<CrestEvent> mine; w->takeCrests(mine); }
    return n;
}
int d3p3_water_hulls(const d3p3_sim* s, d3p3_water_hull* o, int capacity) {
    const WaterSurface* w = waterOf(s);
    if (!w) return 0;
    const std::vector<HullCell>& h = w->hulls();
    if (o) for (int i = 0; i < int(h.size()) && i < capacity; ++i) { const HullCell& q = h[size_t(i)]; o[i] = {q.i, q.j, q.bottom, q.top, q.share, out(q.velocity), q.body}; }
    return int(h.size());
}
float d3p3_water_submerged(const d3p3_sim* s, int body) { const WaterSurface* w = waterOf(s); return w ? w->bodyWater(body).submerged : 0; }

static_assert(VesselDef::kLeaks == 4);
d3p3_water_vessel_def d3p3_water_vessel_def_default(void) {
    const VesselDef d;
    d3p3_water_vessel_def q{};
    q.body = d.body; q.half = out(d.half); q.floor_x = d.floorX; q.floor_z = d.floorZ;
    for (int i = 0; i < 4; ++i) q.rim[i] = d.rim[i];
    return q;
}
int d3p3_water_vessel_add(d3p3_sim* s, const d3p3_water_vessel_def* q) {
    WaterSurface* w = waterOf(s);
    if (!w || !q || !s->s->world.alive(q->body) || !ok(q->centre)) return -1;
    VesselDef d;
    d.body = q->body; d.centre = in(q->centre); d.half = in(q->half); d.floorX = q->floor_x; d.floorZ = q->floor_z; d.enclosed = q->enclosed != 0;
    for (int i = 0; i < 4; ++i) { d.rim[i] = q->rim[i]; d.leaks[i] = {in(q->leaks[i].at), q->leaks[i].area, q->leaks[i].width}; }
    return w->addVessel(d);
}
void d3p3_water_vessel_remove(d3p3_sim* s, int v) { if (WaterSurface* w = waterOf(s)) w->removeVessel(v); }
int d3p3_water_vessel_slots(const d3p3_sim* s) { const WaterSurface* w = waterOf(s); return w ? int(w->vessels().size()) : 0; }
int d3p3_water_vessel_read(const d3p3_sim* s, int v, d3p3_water_vessel* o) {
    const WaterSurface* w = waterOf(s);
    if (!w || v < 0 || size_t(v) >= w->vessels().size() || !w->vessels()[size_t(v)].alive) return 0;
    const Vessel& q = w->vessels()[size_t(v)];
    if (o) *o = {q.held, static_cast<long long>(q.units), q.volume, q.capacity, out(q.centre), out(q.rotation), out(q.surface), out(q.normal), q.foam, out(q.force), out(q.torque)};
    return 1;
}
long long d3p3_water_vessel_give(d3p3_sim* s, int v, long long units) { WaterSurface* w = waterOf(s); return w ? static_cast<long long>(w->giveVessel(v, units)) : 0; }
long long d3p3_water_vessel_take(d3p3_sim* s, int v, long long units) { WaterSurface* w = waterOf(s); return w ? static_cast<long long>(w->takeVessel(v, units)) : 0; }

// ---------------------------------------------------------------- the zone of liquid
d3p3_water_zone_def d3p3_water_zone_def_default(void) {
    const WaterZoneDef d;
    return {d.body, d.x, d.z, d.sizeX, d.height, d.sizeZ, d.cell, d.every, d.quality, d.fade};
}
int d3p3_water_zone(d3p3_sim* s, const d3p3_water_zone_def* q) {
    if (!s || !waterOf(s)) return 0;
    if (!q) { s->s->removeWaterZone(); return 1; }
    if (!std::isfinite(q->x) || !std::isfinite(q->z) || !good(double(q->size_x)) || !good(double(q->height)) || !good(double(q->size_z)) || !good(double(q->cell)) || !std::isfinite(q->quality) || !std::isfinite(q->fade)) return 0;
    WaterZoneDef d;
    d.body = q->body; d.x = q->x; d.z = q->z; d.sizeX = q->size_x; d.height = q->height; d.sizeZ = q->size_z; d.cell = q->cell;
    d.every = q->every; d.quality = q->quality; d.fade = q->fade;
    s->s->waterZone(d);
    return 1;
}
int d3p3_water_zone_read(const d3p3_sim* s, d3p3_water_zone_state* o) {
    const LiquidZone* z = s ? static_cast<const Simulation&>(*s->s).liquid() : nullptr;
    if (o) *o = {};
    if (!z || !o) return z != nullptr;
    const LiquidZone::Rect r = z->rect();
    const LiquidDesc& d = z->liquid().desc();
    const LiquidStats& t = z->liquid().stats();
    *o = {1, z->liquid().count(), d.nx, d.ny, d.nz, r.x0, r.z0, r.x1, r.z1, t.msSort, t.msToGrid, t.msSolid, t.msPressure, t.msToParticles, z->msTotal()};
    return 1;
}
int d3p3_water_zone_mesh(d3p3_sim* s, const float** v, int* n, const unsigned** t, d3p3_pos* origin) {
    if (v) *v = nullptr;
    if (n) *n = 0;
    if (t) *t = nullptr;
    LiquidZone* z = s ? s->s->liquid() : nullptr;
    if (!z) return 0;
    static_assert(sizeof(unsigned) == sizeof(uint32_t));
    z->surface(s->zoneMesh);
    if (v) *v = s->zoneMesh.vertices.data();
    if (n) *n = int(s->zoneMesh.vertices.size() / LiquidMesh::kFloats);
    if (t) *t = s->zoneMesh.indices.data();
    if (origin) *origin = out(s->zoneMesh.origin);
    return int(s->zoneMesh.indices.size());
}

// ---------------------------------------------------------------- particles
int d3p3_particles_make(d3p3_sim* s, d3p3_pos origin, float spacing, int most) {
    if (!s || s->s->has(Part::Particles) || !ok(origin) || !good(double(spacing)) || most < 1) return 0;
    ParticleDesc d; d.origin = in(origin); d.spacing = spacing; d.maxParticles = std::min(most, 4000000);
    s->s->particles(d);
    return 1;
}
int d3p3_particles_box(d3p3_sim* s, d3p3_pos lo, d3p3_pos hi, int matter) { const int m = s && ok(lo) && ok(hi) ? s->kindOf(matter) : -1; return m < 0 ? 0 : s->s->particles().addBox(in(lo), in(hi), m); }
int d3p3_particles_ball(d3p3_sim* s, d3p3_pos c, float radius, int matter, d3p3_vec v) { const int m = s && ok(c) && ok(v) && good(double(radius)) ? s->kindOf(matter) : -1; return m < 0 ? 0 : s->s->particles().addBall(in(c), radius, m, in(v)); }
int d3p3_particles_source(d3p3_sim* s, d3p3_pos c, d3p3_vec d, float radius, float speed, int matter) { const int m = s && ok(c) && ok(d) && good(double(radius)) && std::isfinite(speed) ? s->kindOf(matter) : -1; return m < 0 ? -1 : s->s->particles().addSource(in(c), in(d), radius, speed, m); }
int d3p3_particles_read(const d3p3_sim* s, float* xyz, uint8_t* matter, int capacity) {
    const ParticleMatter* p = matterOf(s);
    if (!p) return 0;
    const int n = std::min(p->count(), std::max(capacity, 0));
    if (xyz) for (int i = 0; i < n; ++i) { xyz[3 * i] = p->xs()[i]; xyz[3 * i + 1] = p->ys()[i]; xyz[3 * i + 2] = p->zs()[i]; }
    if (matter) for (int i = 0; i < n; ++i) { matter[i] = 255; for (int k = 0; k < 6; ++k) if (s->matter[k] == p->matterOf(i)) matter[i] = uint8_t(k); }
    return p->count();
}

// ---------------------------------------------------------------- cloth and ropes
int d3p3_cloth(d3p3_sim* s, d3p3_pos middle, d3p3_quat rotation, int nx, int ny, float width, float height, float density, float tear) {
    if (!s || !ok(middle) || nx < 2 || ny < 2 || nx > 512 || ny > 512 || !good(double(width)) || !good(double(height))) return -1;
    ClothDef d;
    if (good(double(density))) d.density = density;
    if (good(double(tear))) d.tearForce = tear;
    return s->s->soft().addCloth(d, in(middle), turn(rotation), nx, ny, width, height);
}
int d3p3_rope(d3p3_sim* s, d3p3_pos a, d3p3_pos b, int segments, float radius, float strength) {
    if (!s || !ok(a) || !ok(b) || segments < 1 || segments > 4096) return -1;
    RopeDef d;
    if (good(double(radius))) d.thickness = radius;
    if (good(double(strength))) d.breakForce = strength;
    return s->s->soft().addRope(d, in(a), in(b), segments);
}
int d3p3_soft_box(d3p3_sim* s, d3p3_pos middle, d3p3_quat rotation, d3p3_vec half, int cells, float density, float young) {
    if (!s || !ok(middle) || !ok(half) || !(std::min({half.x, half.y, half.z}) > 0) || cells < 1 || cells > 32) return -1;
    SoftBodyDef d;
    if (good(double(density))) d.density = density;
    if (good(double(young))) d.young = young;
    const float edge = std::max({half.x, half.y, half.z}) / float(cells);
    auto n = [&](float h) { return std::max(1, int(h / edge + 0.5f)); };
    return s->s->soft().addSoftBox(d, in(middle), turn(rotation), in(half), n(half.x), n(half.y), n(half.z));
}
void d3p3_soft_destroy(d3p3_sim* s, int o) { SoftWorld* w = softOf(s); if (w && w->alive(o)) w->destroy(o); }
void d3p3_soft_pin(d3p3_sim* s, int o, int v, int body) { SoftWorld* w = softOf(s); if (w && w->alive(o) && v >= 0 && v < w->view(o).vertices && (body == -1 || s->s->world.alive(body))) w->pin(o, v, body); }
void d3p3_soft_unpin(d3p3_sim* s, int o, int v) { SoftWorld* w = softOf(s); if (w && w->alive(o) && v >= 0 && v < w->view(o).vertices) w->unpin(o, v); }
void d3p3_soft_wind(d3p3_sim* s, d3p3_vec wind) { if (s && ok(wind)) s->s->soft().params.wind = in(wind); }
int d3p3_soft_read(const d3p3_sim* s, int o, float* xyz, float* normals, int capacity, d3p3_pos* origin) {
    const SoftWorld* w = softOf(s);
    if (origin) *origin = {};
    if (!w || !w->alive(o)) return 0;
    const SoftView v = w->view(o);
    if (origin) *origin = out(v.origin);
    const int n = std::min(v.vertices, std::max(capacity, 0));
    if (xyz) for (int i = 0; i < n; ++i) { xyz[3 * i] = v.x[i]; xyz[3 * i + 1] = v.y[i]; xyz[3 * i + 2] = v.z[i]; }
    if (normals) for (int i = 0; i < n; ++i) { normals[3 * i] = v.nx ? v.nx[i] : 0; normals[3 * i + 1] = v.ny ? v.ny[i] : 0; normals[3 * i + 2] = v.nz ? v.nz[i] : 0; }
    return v.vertices;
}
int d3p3_soft_indices(const d3p3_sim* s, int o, uint32_t* to, int capacity) {
    const SoftWorld* w = softOf(s);
    if (!w || !w->alive(o)) return 0;
    const SoftView v = w->view(o);
    if (to && v.indices) std::copy_n(v.indices, std::min(v.indexCount, std::max(capacity, 0)), to);
    return v.indexCount;
}

// ---------------------------------------------------------------- air
int d3p3_air_make(d3p3_sim* s, float cell, int bricks) {
    if (!s || s->s->has(Part::Air) || !good(double(cell)) || bricks < 1) return 0;
    EnvParams p; p.cellSize = std::clamp(cell, 0.05f, 4.0f); p.maxBricks = std::min(bricks, 65536);
    s->s->air(p);
    return 1;
}
int d3p3_air_gas(d3p3_sim* s, d3p3_pos p, float radius, const char* substance, double moles) { return s && ok(p) && substance && good(double(radius)) && good(moles) && s->s->air().addGas(in(p), radius, substance, moles); }
void d3p3_air_heat(d3p3_sim* s, d3p3_pos p, float radius, double joules) { if (s && ok(p) && good(double(radius)) && std::isfinite(joules)) s->s->air().addHeat(in(p), radius, joules); }
void d3p3_air_ignite(d3p3_sim* s, d3p3_pos p, float radius) { if (s && ok(p) && good(double(radius))) s->s->air().ignite(in(p), radius); }
void d3p3_air_spray(d3p3_sim* s, d3p3_pos p, float radius, double kilograms) { if (s && ok(p) && good(double(radius)) && good(kilograms)) s->s->air().spray(in(p), radius, kilograms); }
void d3p3_air_wind(d3p3_sim* s, d3p3_vec wind) { if (s && ok(wind)) s->s->air().params.wind = in(wind); }
d3p3_air_sample d3p3_air_at(const d3p3_sim* s, d3p3_pos p) {
    const Environment* a = airOf(s);
    if (!a || !ok(p)) return {};
    const AirSample q = a->at(in(p));
    return {out(q.velocity), q.temperature, q.overpressure, q.oxygen, q.extinction, q.flame};
}
int d3p3_fires(const d3p3_sim* s, float* o, int capacity) {
    const Environment* a = airOf(s);
    if (!a) return 0;
    const std::vector<EnvEmitter>& e = a->emitters();
    if (o) for (int i = 0; i < int(e.size()) && i < capacity; ++i) { const EnvEmitter& f = e[size_t(i)]; const float v[] = {float(f.position.x), float(f.position.y), float(f.position.z), f.power, f.temperature, f.radius}; std::copy_n(v, 6, o + 6 * i); }
    return int(e.size());
}

// ---------------------------------------------------------------- light
void d3p3_light_sun(d3p3_sim* s, d3p3_vec direction, float r, float g, float b, float heat) {
    if (!s || !ok(direction) || !ok(d3p3_vec{r, g, b}) || !std::isfinite(heat) || lengthSq(in(direction)) < 1e-12f) return;
    FluxSun q; q.direction = normalize(in(direction)); q.irradiance = {r, g, b, heat};
    s->s->light().setSun(q);
}
void d3p3_light_sky(d3p3_sim* s, float r, float g, float b) { if (s && ok(d3p3_vec{r, g, b})) { FluxSky q; q.zenith = q.horizon = {r, g, b, 0}; s->s->light().setSky(q); } }
int d3p3_light_lamp(d3p3_sim* s, d3p3_pos p, float r, float g, float b, float range) {
    if (!s || !ok(p) || !ok(d3p3_vec{r, g, b}) || !good(double(range))) return -1;
    LampDef d; d.position = in(p); d.intensity = {r, g, b, 0}; d.range = range;
    return s->s->light().addLamp(d);
}
void d3p3_light_remove_lamp(d3p3_sim* s, int lamp) { Flux* f = lightOf(s); if (f && f->lampAlive(lamp)) f->removeLamp(lamp); }
void d3p3_light_at(const d3p3_sim* s, d3p3_pos p, d3p3_vec normal, float o[4]) {
    if (!o) return;
    const Flux* f = lightOf(s);
    Radiant e;
    if (f && ok(p) && ok(normal) && lengthSq(in(normal)) > 1e-12f) e = f->irradiance(in(p), normalize(in(normal)));
    o[0] = e.r; o[1] = e.g; o[2] = e.b; o[3] = e.heat;
}
float d3p3_light_lux(const d3p3_sim* s, d3p3_pos p) { const Flux* f = lightOf(s); return f && ok(p) ? f->brightness(in(p)) : 0; }
void d3p3_sound_listener(d3p3_sim* s, d3p3_pos p, int body) { if (s && ok(p)) s->s->light().setListener(in(p), body < 0 ? -2 : body); }
float d3p3_sound_path(const d3p3_sim* s, d3p3_pos source, float direct[7], float around[7], float reverb[7]) {
    static_assert(kBands == 7);
    const Flux* f = lightOf(s);
    const SoundPath q = f && ok(source) ? f->soundPath(in(source)) : SoundPath{};
    if (direct) std::copy_n(q.direct, 7, direct);
    if (around) std::copy_n(q.around, 7, around);
    if (reverb) std::copy_n(q.reverb, 7, reverb);
    return q.delay;
}

// ---------------------------------------------------------------- water on bodies
int d3p3_wet_add(d3p3_sim* s, int body, d3p3_vec centre, d3p3_vec half) {
    if (!s || !s->s->world.alive(body) || !ok(centre) || !ok(half) || !(half.x > 0 && half.y > 0 && half.z > 0)) return -1;
    return s->wet.add({body, in(centre), in(half)});
}
void d3p3_wet_remove(d3p3_sim* s, int wet) { if (s) s->wet.remove(wet); }
void d3p3_wet_rain(d3p3_sim* s, int wet, float metres) { if (s && std::isfinite(metres)) s->wet.rain(wet, std::min(metres, 0.01f)); }
int d3p3_wet_copy(const d3p3_sim* s, int wet, unsigned char* film, unsigned char* drops) {
    if (!s || !film || !drops || wet < 0 || wet >= s->wet.size() || !s->wet.body(wet).used) return 0;
    s->wet.copy(wet, film, drops);
    return kWetCells;
}
double d3p3_wet_held(const d3p3_sim* s) { return s ? double(s->wet.held()) * kWetUnit : 0; }

}  // extern "C"
