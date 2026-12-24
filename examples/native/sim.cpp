// The simulation of the web demo, called directly: the file itself is part of this one, so nothing is written twice.
#if !defined(__GNUC__)
#define __attribute__(x)   // the marks for the browser mean nothing here
#endif
#include "../phone/demo.cpp"

#include "sim.h"

#include <chrono>
#include <cstring>
#include <deque>

#if defined(__linux__)
#include <sched.h>
#endif

namespace app {

const uint32_t kExpected[kScenes] = {0xec256084, 0x0dc61eb0, 0x025cee5b, 0x890af18b, 0xfb2dd913, 0xf3210d55};

double seconds() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }

struct Sim::Impl {
    static constexpr int kPool = 5;   // two shown, two published, one being written
    Frame pool[kPool];
    std::mutex m;
    std::condition_variable wake;
    std::thread thread;
    // under the mutex
    std::deque<Command> commands;
    Input input;
    Events events;
    int before = -1, now = -1, heldBefore = -1, heldNow = -1;
    bool quit = false, paused = false, water = true, forget = false, benchWanted = false;
    BenchState bench;
    // of the thread that steps
    std::unique_ptr<Jobs> jobs;
    uint64_t mask = 0, steps = 0;
    int era = 0, pondEra = 0, preset = 0;
    double time = 0;
    float steer = 0, each = 1;
    struct Known { const void* hull = nullptr; uint32_t birth = 0; uint64_t seen = 0; };
    std::vector<Known> known;
    uint32_t births = 0;
    std::vector<HullMesh> fresh;
    float slow = 0, easy = 0, wait = 12, back = 1e9f;   // s, see grain()
    bool fields = false;
    double clock = 0;      // of the carried patterns, for `fields`
    std::vector<float> bed;
    int bedN = 0;
};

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
    ::demo.reset(); ::bench.reset();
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

Sim::View Sim::look(Events& out) {
    out.clear();
    std::lock_guard<std::mutex> l(p_->m);
    p_->heldBefore = p_->before; p_->heldNow = p_->now;
    std::swap(out, p_->events);
    View v;
    if (p_->now >= 0) v.now = &p_->pool[p_->now];
    if (p_->before >= 0) v.before = &p_->pool[p_->before];
    return v;
}
int Sim::take() {
    std::lock_guard<std::mutex> l(p_->m);
    for (int i = 0; i < Impl::kPool; ++i) if (i != p_->before && i != p_->now && i != p_->heldBefore && i != p_->heldNow) return i;
    return 0;   // cannot happen: four at most are in use
}

// After the scene or its pond was made: every module works on the same threads (the results do not depend on how
// many there are), and the picture needs the new ground.
void Sim::attach() {
    Simulation& s = ::demo->sim;
    s.world.setJobs(p_->jobs.get());
    s.soft().setJobs(p_->jobs.get());
    s.water().setJobs(p_->jobs.get());
    s.air().setJobs(p_->jobs.get());
    const int n = s.water().nx();
    const float* b = demo_bed(n);
    std::lock_guard<std::mutex> l(p_->m);
    p_->bed.assign(b, b + size_t(n) * size_t(n)); p_->bedN = n; ++p_->pondEra;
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
    p_->jobs = std::make_unique<Jobs>(threads_);
    demo_init(p_->preset);
    attach();
}

void Sim::obey() {
    std::deque<Command> todo;
    { std::lock_guard<std::mutex> l(p_->m); todo.swap(p_->commands); }
    for (const Command& c : todo) switch (c.kind) {
        case Command::Car: p_->preset = int(c.a[0]); demo_car(p_->preset); break;
        case Command::Upright: demo_upright(); break;
        case Command::Reset: demo_init(p_->preset); attach(); ++p_->era; p_->known.clear(); p_->slow = p_->easy = 0; break;
        case Command::Ball: demo_ball(c.a[0], c.a[1], c.a[2], c.a[3], c.a[4], c.a[5]); break;
        case Command::Blast: demo_blast(); break;
        case Command::Crates: demo_crates(int(c.a[0])); break;
        case Command::Slow: p_->each = c.a[0] > 0 ? 4.0f : 1.0f; break;
        case Command::Pond: demo_pond(c.a[0]); attach(); break;
        case Command::Place: demo_place(c.a[0], c.a[1], c.a[2], c.a[3], c.a[4]); break;
        case Command::Quality: ::demo->sim.governor.params.fixed = int(c.a[0]); break;
    }
}

void Sim::doStep(double due) {
    Impl& p = *p_;
    const double t0 = seconds();
    Input in; bool water, forget, fields;
    { std::lock_guard<std::mutex> l(p.m); in = p.input; water = p.water; fields = p.fields; forget = p.forget; p.forget = false; }
    const float most = 0.1f * p.each;   // full lock in a sixth of a second
    p.steer += std::clamp(in.steer - p.steer, -most, most);
    demo_input(in.gas, in.brake, p.steer, in.hand, in.nitro);
    demo_step();
    p.time += double(kDt);
    ++p.steps;
    grain(fields);
    const double t1 = seconds();

    Frame& f = p.pool[take()];
    f.step = p.steps; f.era = p.era; f.pondEra = p.pondEra; f.due = due; f.time = p.time; f.each = kDt * p.each;
    demo_items();
    f.items.clear();
    if (forget) p.known.clear();
    p.fresh.clear();
    ShapeView view;
    for (size_t i = 0; i + 13 < ::items.size(); i += 14) {
        const float* a = &::items[i];
        Item it; it.kind = int(a[0]); it.shape = int(a[1]); it.birth = 0;
        std::memcpy(it.v, a + 2, sizeof it.v);
        if (it.kind == 3) {
            if (size_t(it.shape) >= p.known.size()) p.known.resize(size_t(it.shape) * 2 + 64);
            Impl::Known& k = p.known[size_t(it.shape)];
            ::demo->w.shape(it.shape, view);
            if (k.hull != view.hull || k.seen + 1 < p.steps || k.birth == 0) {
                k.hull = view.hull; k.birth = ++p.births;
                demo_hull(it.shape);
                p.fresh.push_back({it.shape, hullOut});
            }
            k.seen = p.steps; it.birth = k.birth;
        }
        f.items.push_back(it);
    }
    const float* cloth = demo_cloth(); f.cloth.assign(cloth, cloth + size_t(info[26]) * 7);
    const float* fire = demo_fire(); f.fire.assign(fire, fire + size_t(info[25]) * 6);
    f.drops.clear();
    for (const SprayDrop& q : ::demo->sim.water().drops()) f.drops.push_back({{float(q.position.x), float(q.position.y), float(q.position.z)}, {q.velocity.x, q.velocity.y, q.velocity.z}, q.radius});
    f.waterN = ::demo->sim.water().nx();
    f.water = water;
    if (water) {
        if (fields) {
            constexpr double kLife = 2.4;   // s a pattern is carried before it starts anew
            const double was = p.clock / kLife - std::floor(p.clock / kLife); p.clock += double(kDt);
            const double now = p.clock / kLife - std::floor(p.clock / kLife), a = now + 0.5 - std::floor(now + 0.5), b = was + 0.5 - std::floor(was + 0.5);
            const float* v = demo_fields(kDt, now < was ? 0.0f : 1.0f, a < b ? 0.0f : 1.0f, kPondLevel);
            f.fields.assign(v, v + size_t(f.waterN) * size_t(f.waterN) * 12);
            f.weight = float(1 - std::fabs(2 * now - 1));
        } else { f.fields.clear(); ::demo->sim.water().copyFlow(f.flow); }
        const uint8_t* l = demo_look(); f.look.assign(l, l + size_t(f.waterN) * size_t(f.waterN) * 4);
    }
    demo_info();
    std::copy(info.begin(), info.end(), f.info.begin());
    f.info[28] = float(::demo->sim.governor.rung());
    const float* s = demo_sparks(); const size_t sparkN = size_t(info[31]);
    const SimulationStats& st = ::demo->sim.stats();
    f.ms = st.ms; f.stepMs = float((t1 - t0) * 1000); f.copyMs = float((seconds() - t1) * 1000);

    std::lock_guard<std::mutex> l(p.m);
    if (p.forget) p.fresh.clear();   // asked in between: the next step sends everything
    for (HullMesh& h : p.fresh) p.events.hulls.push_back(std::move(h));
    if (p.events.sparks.size() < 2000) for (size_t i = 0; i < sparkN; ++i, s += 7) p.events.sparks.push_back({{s[0], s[1], s[2]}, {s[3], s[4], s[5]}, s[6]});
    if (p.events.skids.size() < 200) { float b[64]; const int n = demo_skids(b); for (int i = 0; i < n; ++i) p.events.skids.push_back({{b[4 * i], b[4 * i + 1], b[4 * i + 2]}, b[4 * i + 3]}); }
    p.before = p.now; p.now = int(&f - p.pool);
}

void Sim::step(int n) {
    begin();
    for (int i = 0; i < n; ++i) { obey(); doStep(double(p_->steps + 1) / 60); }
}

void Sim::loop() {
    begin();
    Impl& p = *p_;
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
        doStep(next);
        next += period;
        // too slow for real time: the game slows down, it does not try to catch up for ever
        if (seconds() - next > 3 * double(kDt)) next = seconds();
    }
    p.jobs.reset();
}

// The same scenes, steps and order as the speed test of the web page, so the fingerprints can be compared.
void Sim::runBench() {
    Impl& p = *p_;
    for (int i = 0; i < kScenes; ++i) {
        BenchRow row;
        { std::lock_guard<std::mutex> l(p.m); p.bench.scene = i; }
        for (int many = 0; many < 2; ++many) {
            auto make = [&] { bench_make(i); if (many) ::bench->w.setJobs(p.jobs.get()); };
            make(); bench_step(60);
            if (i == 5) make();
            double t[40];
            for (double& x : t) { const double a = seconds(); bench_step(6); x = (seconds() - a) / 6 * 1000; }
            std::sort(t, t + 40);
            (many ? row.manyMs : row.oneMs) = t[20]; (many ? row.manyWorst : row.oneWorst) = t[39];
            (many ? row.many : row.one) = bench_hash();
            bench_free();
            std::lock_guard<std::mutex> l(p.m);
            if (p.quit) return;
        }
        std::lock_guard<std::mutex> l(p.m);
        p.bench.rows[i] = row; p.bench.done = i + 1;
    }
    std::lock_guard<std::mutex> l(p.m);
    p.bench.running = false;
}

}  // namespace app
