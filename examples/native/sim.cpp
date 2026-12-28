// The simulation of the web demo, called directly: the file itself is part of this one, so nothing is written twice.
#if !defined(__GNUC__)
#define __attribute__(x)   // the marks for the browser mean nothing here
#endif
#include "../phone/demo.cpp"

#include "sim.h"

#include <algorithm>
#include <chrono>
#include <cstring>
#include <deque>

#if defined(__linux__)
#include <sched.h>
#endif

#if D3_DEMO_MODELS
#include "fit.h"
#endif

namespace app {
namespace {

// ---------------------------------------------------------------- more in the yard

CarPose poseOf(const Vehicle& car, int preset, int colour) {
    const World& w = ::demo->w;
    CarPose c;
    c.preset = preset; c.colour = colour; c.wheels = std::min(car.wheelCount(), 8);
    const Vec3 p = w.position(car.body()); const Quat q = w.rotation(car.body());
    const float b[] = {p.x, p.y, p.z, q.x, q.y, q.z, q.w}; std::copy(b, b + 7, c.body);
    for (int i = 0; i < c.wheels; ++i) {
        DVec3 h; Quat t; car.wheelPose(w, i, h, t);
        const float v[] = {float(h.x), float(h.y), float(h.z), t.x, t.y, t.z, t.w}; std::copy(v, v + 7, c.wheel[i]);
        c.steer[i] = car.wheel(i).steer; c.right[i] = car.def.wheels[size_t(i)].position.x < 0;
    }
    c.lift = preset > 6 ? 0 : car.def.chassis.offset.y - ChassisDef{}.offset.y;
    const float speed = car.state().speed;
    c.kmh = std::fabs(speed) * 3.6f; c.rpm = car.state().rpm;
    c.brake = car.input.brake > 0.05f && speed > 0.3f ? 1.0f : 0.0f; c.back = car.state().gear < 0 ? 1.0f : 0.0f;
    return c;
}
struct Rival { Vehicle car; int preset; float stuck = 0; };
struct More {
    int world = 0;
    std::vector<Rival> rivals;
} more;
std::vector<std::pair<int, int>> otherCars() {   // for the holes in the pond
    std::vector<std::pair<int, int>> out;
    for (const Rival& r : more.rivals) out.push_back({r.car.body(), r.preset});
    return out;
}

// On the centre line of the track, metres further on than the direction a.
Vec3 onTrack(float a, float further, float side) {
    a += further / lineAt(a);
    const float r = lineAt(a) + side;
    return {r * det::cos(a), roadHeight(a), r * det::sin(a)};
}
float headingTo(Vec3 from, Vec3 to) { return det::atan2(to.x - from.x, to.z - from.z); }

void makeMore(int world) {
    ::Demo& d = *::demo;
    more.rivals.clear(); more.world = world;
    ::fit.others = otherCars;
    if (world >= 1 && world <= 3) {   // a block of boxes, balls and capsules falls down beside the slab
        const int n = world == 1 ? 300 : world == 2 ? 1000 : 3000, nx = world == 3 ? 20 : 10, nz = world == 1 ? 5 : 10;
        for (int i = 0; i < n; ++i) {
            BodyDef b; b.density = 300;
            b.position = {4 + 0.9 * (i % nx - nx / 2) + 0.03 * (i % 7), 1.0 + 0.95 * (i / (nx * nz)), 50 + 0.9 * (i / nx % nz - nz / 2) + 0.03 * (i % 5)};
            b.material = uint8_t(i % 3 == 0 ? kBox : i % 3 == 1 ? kBall : kDummy);
            if (i % 3 == 0) d.w.addBox(b, {0.4f, 0.4f, 0.4f}); else if (i % 3 == 1) d.w.addSphere(b, 0.4f); else d.w.addCapsule(b, 0.2f, 0.25f);
        }
        placeCar(d, d.preset, {-24, 0.05f, 50}, axisAngle({0, 1, 0}, 1.5707963f));
    } else if (world == 4) {          // about 1100 bricks
        BodyDef b; b.type = BodyType::Static; b.position = {4, 0, 50}; b.rotation = axisAngle({0, 1, 0}, 1.5707963f); b.material = kBrick;
        d.f->params.maxDebris = 1200;
        d.f->addBrickWall(b, 20, 6, {0.25f, 0.11f, 0.12f}, d.f->brickWork());
        placeCar(d, d.preset, {-24, 0.05f, 50}, axisAngle({0, 1, 0}, 1.5707963f));
    } else if (world == 5) {          // a race: 19 that find their way, and the player behind them
        const int kinds[] = {0, 1, 2, 4};
        for (int i = 0; i < 20; ++i) {
            const float ahead = 9.0f * float(i / 2) + 12, side = i % 2 ? 2.5f : -2.5f, a = i == 19 ? 0.0f : ahead / lineAt(0);
            const Vec3 at = i == 19 ? onTrack(0, 0, 0) : onTrack(0, ahead, side), next = onTrack(a, 6, i == 19 ? 0.0f : side);
            const Quat q = axisAngle({0, 1, 0}, headingTo(at, next));
            if (i == 19) { placeCar(d, d.preset, at + Vec3{0, 0.2f, 0}, q); break; }
            const int kind = i == 1 ? (fit.car ? 8 : 3) : kinds[i % 4];   // a lorry right ahead: its slipstream pulls
            VehicleDef def = vehiclePreset(VehiclePreset(std::min(kind, 6)));
            if (kind <= 6) def.aero = yawAero(VehiclePreset(kind));
            BodyDef where; where.position = at + Vec3{0, 0.2f, 0}; where.rotation = q;
            const int body = fit.car ? fit.car(d.w, def, kind, where) : -1;
            def.surfaces = d.car.def.surfaces;
            more.rivals.push_back({body >= 0 ? Vehicle(d.w, def, body) : Vehicle(d.w, def, at + Vec3{0, 0.2f, 0}, q), kind});
        }
    }
}

void stepMore() {
    ::Demo& d = *::demo;
    for (size_t i = 0; i < more.rivals.size(); ++i) {
        Rival& r = more.rivals[i];
        const Vec3 at = d.w.position(r.car.body()), ahead = rotate(d.w.rotation(r.car.body()), {0, 0, 1}), up = rotate(d.w.rotation(r.car.body()), {0, 1, 0});
        const float a = det::atan2(at.z, at.x), speed = r.car.state().speed, side = float(int(i % 3) - 1) * 2.6f;
        const Vec3 aim = onTrack(a, 9 + 0.6f * std::fabs(speed), side);
        float off = headingTo(at, aim) - det::atan2(ahead.x, ahead.z);
        if (off > 3.1415927f) off -= 6.2831853f; else if (off < -3.1415927f) off += 6.2831853f;
        const float want = 17 + 0.5f * float(i % 8) - 9 * std::min(1.0f, std::fabs(off) * 1.5f);
        VehicleInput& in = r.car.input;
        in.steer = std::clamp(off * -1.8f, -1.0f, 1.0f);   // off grows to the left, the steering to the right
        in.throttle = speed < want ? std::min(1.0f, (want - speed) * 0.3f + 0.2f) : 0.0f; in.brake = speed > want + 4 ? 0.6f : 0.0f;
        r.stuck = std::fabs(speed) < 1 || up.y < 0.3f ? r.stuck + kDt : 0;
        if (r.stuck > 4) {   // set back on the track, facing along it
            const Vec3 p = onTrack(a, 0, side);
            d.w.setTransform(r.car.body(), p + Vec3{0, 0.5f, 0}, axisAngle({0, 1, 0}, headingTo(p, onTrack(a, 6, side))));
            d.w.setLinearVelocity(r.car.body(), {}); d.w.setAngularVelocity(r.car.body(), {});
            r.car.reset(); r.stuck = 0;
        }
        r.car.update(d.w, kDt);
    }
}

// demo_items() knows one car; the others are there as the plain shapes of their bodies: drawn as cars instead.
void moreItems() {
    if (more.rivals.empty()) return;
    ::Demo& d = *::demo;
    static std::vector<float> all;
    static std::vector<int> theirs;
    theirs.clear(); all.clear();
    for (const Rival& r : more.rivals) for (int s : d.w.shapes(r.car.body())) theirs.push_back(s);
    std::sort(theirs.begin(), theirs.end());
    size_t own = 0;
    while (own < ::items.size() && ::items[own] < 4) own += 14;
    for (size_t i = 0; i < own; i += 14) if (!std::binary_search(theirs.begin(), theirs.end(), std::bit_cast<int>(::items[i + 1]))) all.insert(all.end(), &::items[i], &::items[i] + 14);
    const std::vector<float> car(::items.begin() + std::ptrdiff_t(own), ::items.end());
    ::items.clear();
    for (const Rival& r : more.rivals) {
        const VehicleDef& def = r.car.def;
        const Vec3 at = d.w.position(r.car.body());
        const Quat q = d.w.rotation(r.car.body());
        const float kind = float((&r - more.rivals.data()) % 7);
        ::item(5, int(&r - more.rivals.data()) + 1, at + rotate(q, def.chassis.offset), q, def.chassis.half, 20, kind);
        if (def.chassis.cabinHalf.x > 0) ::item(6, int(&r - more.rivals.data()) + 1, at + rotate(q, def.chassis.cabinOffset), q, def.chassis.cabinHalf, 21, kind);
        for (int i = 0; i < r.car.wheelCount(); ++i) {
            DVec3 p; Quat t; r.car.wheelPose(d.w, i, p, t);
            const WheelDef& w = def.wheels[size_t(i)];
            ::item(4, int(&r - more.rivals.data()) + 1, toVec3(p), t, {w.width * 0.5f, w.radius, w.radius}, 22, 0);
        }
    }
    all.insert(all.end(), ::items.begin(), ::items.end()); all.insert(all.end(), car.begin(), car.end());
    ::items.swap(all);
}

}  // namespace

const uint32_t kExpected[kScenes] = {0xec256084, 0x0dc61eb0, 0x025cee5b, 0x890af18b, 0xfb2dd913, 0xf3210d55};

double seconds() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }

struct Sim::Impl {
    static constexpr int kPool = Playhead::kSteps + 3;   // published, two shown, one being written
    Frame pool[kPool];
    std::mutex m;
    std::condition_variable wake;
    std::thread thread;
    // under the mutex
    std::deque<Command> commands;
    Input input;
    Events events;
    int line[Playhead::kSteps] = {-1, -1, -1, -1}, held[2] = {-1, -1};   // the newest frames, newest first; those the picture uses
    Beat beat;
    bool quit = false, paused = false, water = true, forget = false, benchWanted = false;
    BenchState bench;
    // of the thread that steps
    std::unique_ptr<Jobs> jobs;
    std::vector<int> ids;     // of the threads, this one first
    WorkHint hint;
    std::vector<Jobs::Loop> kinds;     // see Sim::loops()
    int quality = -1;         // -1: by itself
    std::vector<float> beds[2];   // ground under the pond with 128 and 256 cells a side
    uint64_t mask = 0, steps = 0;
    int era = 0, pondEra = 0, preset = 0, world = 0;
    double time = 0;
    float steer = 0, each = 1;
    double zoneFloor = 1e9; int zones = 0;
    struct Known { const void* hull = nullptr; uint32_t birth = 0; uint64_t seen = 0; int shape = -1; };   // by Item::place()
    std::vector<Known> known;
    uint32_t births = 0;
    std::vector<HullMesh> fresh;
    float slow = 0, easy = 0, wait = 12, back = 1e9f;   // s, see grain()
    bool fields = false;
    int volume = 0, volumeIs = 0;   // see Command::Volume: asked for, and there
    bool live = false;        // the thread steps, at its own pace
    VolumeGuard guard;
    LiquidMesh mesh;
    double clock = 0;      // of the carried patterns, for `fields`
    std::vector<float> bed;
    int bedN = 0;
};

// The yard, then what stands around it.
void makeYard(int preset, const models::Library* l, const std::vector<Decor>& decor) {
#if D3_DEMO_MODELS
    fitShapes(l);
    demo_init(preset);
    if (l) standScenery(::demo->w, decor);
#else
    (void)l; (void)decor;
    demo_init(preset);
#endif
}
void Sim::useModels(const models::Library* l) {
    library_ = l;
#if D3_DEMO_MODELS
    if (l) decor_ = plant(*l); else decor_.clear();
#endif
}

Sim::Sim(int threads) : p_(std::make_unique<Impl>()) {
    const Cores c = findCores();
    threads_ = threads > 0 ? threads : c.threads;
    p_->mask = c.mask;
}
Sim::~Sim() {
    if (p_->thread.joinable()) {
        { std::lock_guard<std::mutex> l(p_->m); p_->quit = true; }
        p_->wake.notify_all();
        p_->thread.join();
    }
    more.rivals.clear(); ::demo.reset(); ::bench.reset();
}
void Sim::start() { p_->thread = std::thread([this] { loop(); }); }
void Sim::pause(bool on) { { std::lock_guard<std::mutex> l(p_->m); p_->paused = on; } p_->wake.notify_all(); }
void Sim::send(const Command& c) { { std::lock_guard<std::mutex> l(p_->m); p_->commands.push_back(c); } p_->wake.notify_all(); }
void Sim::input(const Input& in) { std::lock_guard<std::mutex> l(p_->m); p_->input = in; }
void Sim::wantWater(bool on) { std::lock_guard<std::mutex> l(p_->m); p_->water = on; }
void Sim::wantFields(bool on) { std::lock_guard<std::mutex> l(p_->m); p_->fields = on; }
void Sim::bed(std::vector<float>& out, int& n, int& pondEra) { std::lock_guard<std::mutex> l(p_->m); out = p_->bed; n = p_->bedN; pondEra = p_->pondEra; }
std::vector<float> Sim::land() const { const float* t = demo_terrain(); return {t, t + size_t(kSide) * size_t(kSide) * 8}; }
void Sim::forgetHulls() { std::lock_guard<std::mutex> l(p_->m); p_->forget = true; p_->events.hulls.clear(); }
void Sim::bench() { { std::lock_guard<std::mutex> l(p_->m); p_->benchWanted = true; p_->bench = {}; p_->bench.running = true; } p_->wake.notify_all(); }
Sim::BenchState Sim::benchState() { std::lock_guard<std::mutex> l(p_->m); return p_->bench; }
uint64_t Sim::hash() { return ::demo->sim.stateHash(); }

std::string Sim::hinted() { return p_->hint.state(); }
std::vector<d3::Jobs::Loop> Sim::loops() { std::lock_guard<std::mutex> l(p_->m); return p_->kinds; }
Beat Sim::beat() { std::lock_guard<std::mutex> l(p_->m); return p_->beat; }
Sim::View Sim::look(Events& out, double at) {
    out.clear();
    std::lock_guard<std::mutex> l(p_->m);
    std::swap(out, p_->events);
    int k = 0;   // the oldest that is not before the moment
    while (k + 1 < Playhead::kSteps && p_->line[k + 1] >= 0 && double(p_->pool[p_->line[k + 1]].step) >= at) ++k;
    p_->held[0] = p_->line[k]; p_->held[1] = k + 1 < Playhead::kSteps ? p_->line[k + 1] : -1;
    View v;
    if (p_->held[0] >= 0) v.now = &p_->pool[p_->held[0]];
    if (p_->held[1] >= 0) v.before = &p_->pool[p_->held[1]];
    return v;
}
int Sim::take() {
    std::lock_guard<std::mutex> l(p_->m);
    for (int i = 0; i < Impl::kPool; ++i) if (std::count(p_->line, std::end(p_->line), i) + std::count(p_->held, std::end(p_->held), i) == 0) return i;
    return 0;   // cannot happen: one more than can be in use
}

// The box of real liquid follows the car; a new car is a new body. The pond is 2.3 m deep in the middle, which takes 3.25 m of height.
void Sim::volume(bool anew) {
    Simulation& s = ::demo->sim;
    Impl& p = *p_;
    const int size = p.live && p.quality < 0 ? std::min(p.volume, p.guard.size()) : p.volume;   // by hand and with a fixed quality time plays no part
    if (anew) s.removeWaterZone();
    const WaterZoneDef* there = s.waterZoneWanted();
    const int body = ::demo->car.body();
    if (there && size == p.volumeIs && there->body == body) return;
    if (there) { s.removeWaterZone(p.live && there->body == body); if (s.waterZoneWanted()) return; }   // another size: this one fades out first
    p.volumeIs = size;
    if (size == 0) return;
    WaterZoneDef z;
    z.body = body; z.height = 3.5f; z.quality = 0.4f; z.sizeX = z.sizeZ = size > 1 ? 7.5f : 5.0f;   // high enough for the middle of the pond (2.3 m) and a metre of splash
    s.waterZone(z);
}

// After the scene or its pond was made: every module works on the same threads (the results do not depend on how
// many there are), and the picture needs the new ground.
void Sim::attach() {
    Simulation& s = ::demo->sim;
    s.world.setJobs(p_->jobs.get());
    s.soft().setJobs(p_->jobs.get());
    s.water().setJobs(p_->jobs.get());
    s.air().setJobs(p_->jobs.get());
    volume(true);
    if (threads_ > 2) s.governor.params.budgetMs = 12;   // ms: the picture is drawn by another thread
    const int n = s.water().nx();
    std::vector<float>& known = p_->beds[n > 128];   // 30 ms to work out, and always the same
    if (known.size() != size_t(n) * size_t(n)) { const float* b = demo_bed(n); known.assign(b, b + size_t(n) * size_t(n)); }
    std::lock_guard<std::mutex> l(p_->m);
    p_->bed = known; p_->bedN = n; ++p_->pondEra;
}

// The governor turns quality down first. Where it stays low the pond gets cells twice as large, a quarter of the
// work, and the fine ones back when there is time again; tried half as often after it had to be taken back soon.
void Sim::grain(bool fields) {
    Impl& p = *p_;
    const int rung = ::demo->sim.governor.rung(), n = ::demo->sim.water().nx();
    auto make = [&](float cell) { demo_pond(cell); attach(); p.slow = p.easy = 0; };
    p.back += kDt;
    if (p.back > 120) p.wait = std::max(12.0f, p.wait - 0.1f * kDt);
    p.slow = rung >= 4 ? p.slow + kDt : 0;
    p.easy = rung <= 1 ? p.easy + kDt : 0;
    if (n > 128 && (p.slow > 3 || fields)) { make(0.25f); if (p.back < 15) p.wait = std::min(240.0f, 2 * p.wait); }
    else if (n < 256 && !fields && p.easy > p.wait) { make(0.125f); p.back = 0; }
}

void Sim::quality() { ::demo->sim.governor.params.fixed = p_->quality; }

void Sim::begin() {
    if (p_->jobs) return;
#if defined(__linux__)
    if (p_->mask) {   // the workers inherit it
        cpu_set_t set; CPU_ZERO(&set);
        for (int i = 0; i < 64; ++i) if (p_->mask >> i & 1) CPU_SET(i, &set);
        sched_setaffinity(0, sizeof set, &set);
    }
#endif
    raisePriority(-4);
    std::vector<std::atomic<int>> ids(static_cast<size_t>(threads_));
    p_->jobs = std::make_unique<Jobs>(threads_, [&ids](int worker) { raisePriority(-4); ids[size_t(worker)] = threadId(); });
    ids[0] = threadId();
    for (auto& i : ids) while (i == 0 && threadId() != 0) std::this_thread::yield();
    for (auto& i : ids) p_->ids.push_back(i);
    for (Frame& f : p_->pool) { f.drops.resize(24 * 4096); f.drops.clear(); }   // touched now, not in the step that throws the most water
    makeYard(p_->preset, library_, decor_);
    p_->beds[0].assign(demo_bed(128), demo_bed(128) + 128 * 128);
    attach(); quality();
}

void Sim::obey() {
    std::deque<Command> todo;
    { std::lock_guard<std::mutex> l(p_->m); todo.swap(p_->commands); }
    for (const Command& c : todo) switch (c.kind) {
        case Command::Car: p_->preset = int(c.a[0]); demo_car(p_->preset); break;
        case Command::Upright: demo_upright(); break;
        case Command::World: p_->world = std::clamp(int(c.a[0]), 0, kWorlds - 1); [[fallthrough]];
        case Command::Reset: more.rivals.clear(); makeYard(p_->preset, library_, decor_); makeMore(p_->world); attach(); quality(); ++p_->era; p_->known.clear(); p_->slow = p_->easy = 0; break;
        case Command::Ball: demo_ball(c.a[0], c.a[1], c.a[2], c.a[3], c.a[4], c.a[5]); break;
        case Command::Blast: p_->hint.more("blast"); demo_blast(); break;
        case Command::Crates: p_->hint.more("crates"); demo_crates(int(c.a[0])); break;
        case Command::Slow: p_->each = c.a[0] > 0 ? 4.0f : 1.0f; break;
        case Command::Pond: demo_pond(c.a[0]); attach(); break;
        case Command::Place: demo_place(c.a[0], c.a[1], c.a[2], c.a[3], c.a[4]); if (c.a[5] != 0) demo_roll(c.a[5]); break;
        case Command::Volume: p_->volume = std::clamp(int(c.a[0]), 0, 2); if (!p_->live) volume(true); break;
        case Command::Fire: demo_fire_quality(int(c.a[0])); break;
        case Command::Kind_: demo_blast_kind(int(c.a[0])); break;
        case Command::Weather: demo_weather(c.a[0], c.a[1], c.a[2], c.a[3], c.a[4], c.a[5]); break;
        case Command::Prop: demo_prop(c.a[0], c.a[1], c.a[2], c.a[3], c.a[4], c.a[5]); attach(); break;
        case Command::Fill: demo_fill(c.a[0]); break;
        case Command::Quality: p_->quality = int(c.a[0]); quality(); break;
    }
}

// Fires and explosions of this step, copied: the renderer may keep a frame for a few steps.
static void snapFire(d3fire::FrameData& f) {
    demo_puffs();
    const d3fire::FrameData& b = blazeOut;
    f.puffs = b.puffs; f.flames = b.flames; f.glows = b.glows; f.shocks = b.shocks; f.embers = b.embers; f.scorch = b.scorch; f.booms = b.booms; f.boxes = b.boxes; f.clock = b.clock; f.fires = b.fires; f.solids = b.solids;
    std::copy(b.weather, b.weather + 8, f.weather);
    for (size_t i = 0; i < b.boxes.size() / size_t(d3fire::kBoxFloats); ++i) {
        const float* q = &b.boxes[i * size_t(d3fire::kBoxFloats)];
        const size_t n = size_t(q[4]) * size_t(q[5]) * size_t(q[6]) * 4;
        f.matter[i].assign(demo_matter(int(i)), demo_matter(int(i)) + n);
        f.light[i].assign(demo_light(int(i)), demo_light(int(i)) + n);
    }
}

// What the step sounds like: the player's car and the three others next to it, everything else from demo_sound().
static void snapSound(d3sound::Scene& s, float pace) {
    s = *demo_sound();
    s.pace = pace;
    const Vec3 at = ::demo->w.position(::demo->car.body());
    int near[d3sound::kCars - 1]; float far[d3sound::kCars - 1]; int n = 0;
    for (size_t i = 0; i < more.rivals.size(); ++i) {
        const float r = length(Vec3(::demo->w.position(more.rivals[i].car.body())) - at);
        if (n == d3sound::kCars - 1 && r >= far[n - 1]) continue;
        int k = n < d3sound::kCars - 1 ? n++ : n - 1;
        for (; k > 0 && far[k - 1] > r; --k) { far[k] = far[k - 1]; near[k] = near[k - 1]; }
        far[k] = r; near[k] = int(i);
    }
    // each keeps its place as long as it is among the near ones, so that a voice stays with its car
    static int kept[d3sound::kCars - 1] = {-1, -1, -1};
    bool used[d3sound::kCars - 1] = {};
    for (int& k : kept) { bool there = false; for (int i = 0; i < n; ++i) if (near[i] == k && !used[i]) there = used[i] = true; if (!there) k = -1; }
    for (int& k : kept) if (k < 0) for (int i = 0; i < n; ++i) if (!used[i]) { used[i] = true; k = near[i]; break; }
    for (int i = 0; i < d3sound::kCars - 1; ++i) if (kept[i] >= 0) { const Rival& r = more.rivals[size_t(kept[i])]; soundCar(*::demo, r.car, r.preset, i + 1, s.car[i + 1]); }
}

static_assert(kWaterParts == WaterStats::kParts);
const char* waterPart(int part) { return waterPartName(part); }

void Sim::doStep(double due) {
    Impl& p = *p_;
    double kernel0 = 0, kernel1 = 0;
    const double t0 = seconds(), cpu0 = threadCpu(&kernel0);
    const uint64_t faults0 = pageFaults();
    const Jobs::Step awake(p.jobs.get());
    const Jobs::Stats j0 = p.jobs->stats();
    Input in; bool water, forget, fields;
    { std::lock_guard<std::mutex> l(p.m); in = p.input; water = p.water; fields = p.fields; forget = p.forget; p.forget = false; }
    const float most = 0.1f * p.each;   // full lock in a sixth of a second
    p.steer += std::clamp(in.steer - p.steer, -most, most);
    demo_input(in.gas, in.brake, p.steer, in.hand, in.nitro);
    stepMore();
    volume(false);
    demo_step();
    p.time += double(kDt);
    ++p.steps;
    const double tg = seconds();
    grain(fields);
    const double t1 = seconds();

    Frame& f = p.pool[take()];
    f.step = p.steps; f.era = p.era; f.pondEra = p.pondEra; f.due = due; f.time = p.time; f.each = kDt * p.each;
    const double ts = seconds();
    LiquidZone* zone = ::demo->sim.liquid();   // comes and goes by itself
    f.skins.resize(zone ? 1 : 0);
    f.zoneMs = zone ? zone->msTotal() : 0;
    if (zone) {
        const LiquidDesc& d = zone->liquid().desc();
        if (d.origin.y != p.zoneFloor) ++p.zones;   // a new one always has another floor, or there was none
        p.zoneFloor = d.origin.y;
        f.zoneCells[0] = d.nx; f.zoneCells[1] = d.ny; f.zoneCells[2] = d.nz; f.zoneGrains = zone->liquid().stats().particles;
    } else { p.zoneFloor = 1e9; f.zoneGrains = 0; }
    f.zoneNew = p.zones;
    if (zone) {
        Skin& k = f.skins[0];
        zone->surface(p.mesh, &::demo->w);
        k.v = p.mesh.vertices; k.index = p.mesh.indices;
        const float x = float(p.mesh.origin.x), y = float(p.mesh.origin.y), z = float(p.mesh.origin.z);
        for (size_t i = 0; i + 9 < k.v.size(); i += 10) { k.v[i] += x; k.v[i + 1] += y; k.v[i + 2] += z; }
        const LiquidZone::Rect r = zone->rect();
        const float hole[] = {float(r.x0), float(r.z0), float(r.x1), float(r.z1)}; std::copy(hole, hole + 4, k.hole);
    }
    f.tub.index.clear();
    if (water && ::demo->sim.water().liquidVesselSurface(p.mesh)) {
        f.tub.v = p.mesh.vertices; f.tub.index = p.mesh.indices;
        const float x = float(p.mesh.origin.x), y = float(p.mesh.origin.y), z = float(p.mesh.origin.z);
        for (size_t i = 0; i + 9 < f.tub.v.size(); i += 10) { f.tub.v[i] += x; f.tub.v[i + 1] += y; f.tub.v[i + 2] += z; }
    }
    f.surfaceMs = float((seconds() - ts) * 1000);
    // The parts of the picture's data have nothing to do with each other: side by side.
    f.waterN = ::demo->sim.water().nx();
    f.water = water;
    {
        const WaterSurface& w = ::demo->sim.water();
        const size_t cells = size_t(f.waterN) * size_t(f.waterN);
        const bool flow = water && !fields;
        if (flow) f.flow.resize(cells * 4);
        if (water) f.look.resize(cells * 4);
        const int rows = 32, slices = water ? (f.waterN + rows - 1) / rows : 0;
        p.jobs->chunks(slices + 3, 1, [&](int part, int, int, int) {
            if (part < slices) { if (flow) w.flowRows(f.flow.data(), part * rows, (part + 1) * rows); w.lookRows(f.look.data(), part * rows, (part + 1) * rows); }
            else if (part == slices) snapFire(f.fx);
            else if (part == slices + 1) { const float* cloth = demo_cloth(); f.cloth.assign(cloth, cloth + size_t(info[26])); }
            else { demo_items(); moreItems(); }
        }, "snapshot");
        if (flow) w.flowBodies(f.flow.data());
    }
    f.items.clear();
    if (forget) p.known.clear();
    p.fresh.clear();
    ShapeView view;
    for (size_t i = 0; i + 13 < ::items.size(); i += 14) {
        const float* a = &::items[i];
        Item it; it.kind = int(a[0]); it.shape = std::bit_cast<int>(a[1]); it.birth = 0;
        std::memcpy(it.v, a + 2, sizeof it.v);
#if D3_DEMO_MODELS
        if (library_ && (it.kind == 0 || it.kind == 3)) {
            Fitted m;
            if (it.kind == 0) m = shapes.box(it.v);
            else if (::demo->w.shape(it.shape, view)) { const auto k = shapes.of.find(view.hull); if (k != shapes.of.end()) m = k->second; }
            if (m.model == -2) continue;
            it.model = m.model; it.scale = m.scale;
            if (it.model >= 0) { f.items.push_back(it); continue; }   // no need for the triangles of its hull
        }
#endif
        if (it.kind == 3) {
            if (size_t(it.place()) >= p.known.size()) p.known.resize(size_t(it.place()) * 2 + 64);
            Impl::Known& k = p.known[size_t(it.place())];
            ::demo->w.shape(it.shape, view);
            if (k.shape != it.shape || k.hull != view.hull || k.seen + 1 < p.steps || k.birth == 0) {
                k.shape = it.shape; k.hull = view.hull; k.birth = ++p.births;
                demo_hull(it.shape);
                p.fresh.push_back({it.shape, hullOut});
            }
            k.seen = p.steps; it.birth = k.birth;
        }
        f.items.push_back(it);
    }
    f.cars.clear();
    f.cars.push_back(poseOf(::demo->car, ::demo->preset, ::demo->preset));
    for (size_t i = 0; i < more.rivals.size(); ++i) f.cars.push_back(poseOf(more.rivals[i].car, more.rivals[i].preset, int(i) % 7));
    { const float* a = demo_drops(); f.drops.assign(a, a + size_t(info[27]) * 24); }
    if (const uint8_t* a = demo_wet()) { f.wet.assign(a, a + kWetN * kWetN); std::copy(demo_wet_at(), demo_wet_at() + 3, f.wetAt.begin()); } else f.wet.clear();
    { const float* a = demo_vessels(); f.vessels.assign(a, a + size_t(demo_vessel_count()) * 20);
      const float* c = demo_vessel_cells(); f.cells.assign(c, c + cellsOut.size()); f.tubAt = liquidAt; }
    if (const uint8_t* m = demo_car_wet()) { f.carWet.assign(m, m + kCarWet); std::copy(demo_car_wet_info(), demo_car_wet_info() + 16, f.carWetAt.begin()); } else f.carWet.clear();
    if (water) {
        if (fields) {
            constexpr double kLife = 2.4;   // s a pattern is carried before it starts anew
            const double was = p.clock / kLife - std::floor(p.clock / kLife); p.clock += double(kDt);
            const double now = p.clock / kLife - std::floor(p.clock / kLife), a = now + 0.5 - std::floor(now + 0.5), b = was + 0.5 - std::floor(was + 0.5);
            const float* v = demo_fields(kDt, now < was ? 0.0f : 1.0f, a < b ? 0.0f : 1.0f, kPondLevel);
            f.fields.assign(v, v + size_t(f.waterN) * size_t(f.waterN) * 12);
            f.weight = float(1 - std::fabs(2 * now - 1));
        } else f.fields.clear();
    }
    demo_info();
    std::copy(info.begin(), info.end(), f.info.begin());
    snapSound(f.sound, 1 / p.each);
    f.info[28] = float(::demo->sim.governor.rung());
    const float* s = demo_sparks(); const size_t sparkN = size_t(info[31]);
    const SimulationStats& st = ::demo->sim.stats();
    f.ms = st.ms; f.stepMs = float((t1 - t0) * 1000); f.gridMs = float((t1 - tg) * 1000);

    { const auto& w = ::demo->sim.water().stats(); f.waterMs = {w.msBodies, w.msFlow, w.msSpray}; f.waterPart = w.msPart; }

    const Jobs::Stats j1 = p.jobs->stats();
    f.waitMs = float((j1.waited - j0.waited) * 1000);
    if (p.steps % 60 == 0) { auto kinds = p.jobs->loops(); std::lock_guard<std::mutex> l(p.m); p.kinds.swap(kinds); }
    f.loops = int(j1.shared - j0.shared); f.alone = int(j1.alone - j0.alone); f.wakes = int(j1.wakes - j0.wakes);
    const double t2 = seconds();
    f.copyMs = float((t2 - t1) * 1000); f.cpuMs = float((threadCpu(&kernel1) - cpu0) * 1000);
    f.kernelMs = float((kernel1 - kernel0) * 1000); f.faults = int(pageFaults() - faults0); f.end = t2;
    p.hint.report(t2 - t0);
    p.guard.next(p.volume, (t2 - t0) * 1000, double(kDt) * 1000);
    f.volume = p.volumeIs;
    std::lock_guard<std::mutex> l(p.m);
    if (p.forget) p.fresh.clear();   // asked in between: the next step sends everything
    for (HullMesh& h : p.fresh) p.events.hulls.push_back(std::move(h));
    if (p.events.sparks.size() < 2000) for (size_t i = 0; i < sparkN; ++i, s += 7) p.events.sparks.push_back({{s[0], s[1], s[2]}, {s[3], s[4], s[5]}, s[6]});
    { const int n = demo_sound_count(); const d3sound::Event* e = demo_sound_events(); if (p.events.sounds.size() < 400) p.events.sounds.insert(p.events.sounds.end(), e, e + n); }
    if (p.events.skids.size() < 200) { float b[64]; const int n = demo_skids(b); for (int i = 0; i < n; ++i) p.events.skids.push_back({{b[4 * i], b[4 * i + 1], b[4 * i + 2]}, b[4 * i + 3]}); }
    for (int k = Playhead::kSteps - 1; k > 0; --k) p.line[k] = p.line[k - 1];
    p.line[0] = int(&f - p.pool);
    p.beat.next(due, seconds(), double(f.each), f.era);
    p.beat.step = f.step;
}

void Sim::step(int n) {
    begin();
    for (int i = 0; i < n; ++i) { obey(); doStep(double(p_->steps + 1) / 60); }
}

void Sim::loop() {
    begin();
    Impl& p = *p_;
    p.live = true;
    p.hint.make(p.ids, 0.005);   // the caller and its workers. A step should be done long before the next one is due
    double next = seconds();
    while (true) {
        bool test;
        {
            std::unique_lock<std::mutex> l(p.m);
            if (p.paused && !p.quit && !p.benchWanted) { p.wake.wait(l, [&] { return !p.paused || p.quit || p.benchWanted; }); next = seconds(); }
            if (p.quit) break;
            test = p.benchWanted; p.benchWanted = false;
        }
        if (test) { runBench(); next = seconds(); continue; }
        const double now = seconds();
        if (now < next) { std::this_thread::sleep_for(std::chrono::duration<double>(next - now)); continue; }
        obey();
        const double period = double(kDt * p.each);
        next = beginOf(next, seconds(), period);
        doStep(next);
        next += period;
    }
    p.jobs.reset();
}

// A volume of liquid around a box that is driven in a circle through water of 1.5 m: what its steps cost. The liquid works in
// every second call twice as far, so heavy and light calls take turns; the heavy ones decide whether a frame is late.
VolumeRow volumeRun(bool large, Jobs* jobs, int steps) {
    VolumeRow r;
    Simulation s;
    s.governor.params.fixed = 0;
    WaterDesc d; d.nx = d.nz = 96; d.cell = 0.25f;
    WaterSurface& w = s.water(d);
    w.setGround([](double, double) { return -1.5; });
    w.fill(0);
    s.world.setJobs(jobs); w.setJobs(jobs);
    BodyDef b; b.position = {4, 0.1, 0}; b.density = 400;
    const int box = s.world.addBox(b, {0.9f, 0.4f, 1.6f});
    WaterZoneDef z; z.body = box;
    if (large) { z.sizeX = z.sizeZ = 7.5f; z.height = 3; }
    s.waterZone(z);
    LiquidMesh mesh;
    double calls[2] = {}, surface = 0;
    const int first = 60;
    steps = steps / 2 * 2;
    for (int i = 0; i < first + steps; ++i) {
        const float a = 0.02f * float(i);
        s.world.setLinearVelocity(box, {-4.5f * det::sin(a), s.world.linearVelocity(box).y, 4.5f * det::cos(a)});
        const Jobs::Step awake(jobs);
        s.step(kDt);
        LiquidZone* q = s.liquid();
        if (i < first) continue;
        if (!q) { ++r.missing; continue; }
        const double t = seconds();
        q->surface(mesh);
        surface += (seconds() - t) * 1000;
        calls[i & 1] += double(q->msTotal());
        const LiquidStats& l = q->liquid().stats();
        const float ms[] = {l.msSort, l.msToGrid, l.msSolid, l.msPressure, l.msToParticles};
        for (int k = 0; k < 5; ++k) r.phase[k] += ms[k] / float(steps);
        r.particles = l.particles; r.cells[0] = q->liquid().desc().nx; r.cells[1] = q->liquid().desc().ny; r.cells[2] = q->liquid().desc().nz;
    }
    r.mean = float((calls[0] + calls[1]) / steps); r.heavy = float(std::max(calls[0], calls[1]) * 2 / steps); r.surface = float(surface / steps);
    const uint64_t h = s.stateHash();
    r.print = uint32_t(h ^ (h >> 32));
    return r;
}

// The same scenes, steps and order as the speed test of the web page, so the fingerprints can be compared.
void Sim::runBench() {
    Impl& p = *p_;
    Jobs two(2, [](int) { raisePriority(-4); });
    const Cores cores = findCores();
    // Threads that only burn time, with the lowest priority: the clocks stay up and no core falls asleep.
    std::atomic<bool> burning{false}, over{false};
    std::vector<std::thread> burners;
    for (int i = threads_; i < cores.all; ++i) burners.emplace_back([&] {
        raisePriority(19);
        volatile uint32_t x = 1;
        while (!over) { if (burning) for (int k = 0; k < 2000; ++k) x = x * 1664525u + 1; else std::this_thread::sleep_for(std::chrono::milliseconds(2)); }
    });
    bool quit = false;
    { const float g = fastestNow(); std::lock_guard<std::mutex> l(p.m); p.bench.ghzBefore = g; }
    for (int i = 0; i < kScenes && !quit; ++i) {
        BenchRow row;
        { std::lock_guard<std::mutex> l(p.m); p.bench.scene = i; }
        for (int way = 0; way < kWays && !quit; ++way) {
            Jobs* jobs = way == kOne ? nullptr : way == kTwo ? &two : p.jobs.get();
            if (way == kNear && cores.near) keepOn(p.ids, cores.near);
            burning = way == kWarm;
            auto make = [&] { bench_make(i); ::bench->w.setJobs(jobs); };
            make(); bench_step(60);
            if (i == 5) make();
            double t[40];
            const Jobs::Stats a0 = jobs ? jobs->stats() : Jobs::Stats{};
            {
                const Jobs::Step awake(way == kWarm ? jobs : nullptr);
                for (double& x : t) { const double a = seconds(); bench_step(6); x = (seconds() - a) / 6 * 1000; }
            }
            row.ghz[way] = fastestNow();
            const Jobs::Stats a1 = jobs ? jobs->stats() : Jobs::Stats{};
            if (way == kMany) { row.loops = int((a1.shared - a0.shared) / 240); row.alone = int((a1.alone - a0.alone) / 240); row.wakes = float(a1.wakes - a0.wakes) / 240; }
            std::sort(t, t + 40);
            row.ms[way] = t[20]; row.worst[way] = t[39]; row.print[way] = bench_hash();
            bench_free();
            burning = false;
            if (way == kNear && cores.near) keepOn(p.ids, cores.mask);
            std::lock_guard<std::mutex> l(p.m);
            quit = p.quit;
        }
        std::lock_guard<std::mutex> l(p.m);
        p.bench.rows[i] = row; p.bench.done = i + 1;
    }
    for (int size = 0; size < kVolumes && !quit; ++size) for (int way = 0; way < 3 && !quit; ++way) {
        const VolumeRow r = volumeRun(size > 0, way == kOne ? nullptr : way == kTwo ? &two : p.jobs.get(), 120);
        std::lock_guard<std::mutex> l(p.m);
        p.bench.volume[size][way] = r;
        quit = p.quit;
    }
    over = true;
    for (std::thread& b : burners) b.join();
    std::lock_guard<std::mutex> l(p.m);
    p.bench.running = false;
}

}  // namespace app
