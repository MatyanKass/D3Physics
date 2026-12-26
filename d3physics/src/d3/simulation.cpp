#include "d3/physics/d3/simulation.h"
#include <algorithm>
#include <chrono>
#include <cmath>

namespace d3::phys::dim3 {

namespace {
constexpr int kFireLamps = 4;

// A setting that belongs to the user and is lowered by the governor. If the user writes to it in
// between, that is the new full value.
template <class T> struct Knob {
    T full{}, written{};
    bool known = false;
    void apply(T& field, float share, T unlimited) {
        if (!known || field != written) { full = field; known = true; }
        if (share >= 1) field = full;
        else if (full < 0) field = T(float(unlimited) * share);   // -1 means "no limit"
        else field = T(float(full) * share);
        if (full > 0 && T(1) == T(1.5f)) field = std::max(field, T(1));   // whole numbers: something stays
        written = field;
    }
};
}  // namespace

struct Simulation::Parts {
    std::unique_ptr<Fracture> fracture;
    std::unique_ptr<SoftWorld> soft;
    std::unique_ptr<WaterSurface> water;
    std::unique_ptr<ParticleMatter> particles;
    std::unique_ptr<Spray> spray;
    std::unique_ptr<Environment> air;
    std::unique_ptr<Flux> light;
    int lamps[kFireLamps] = {-1, -1, -1, -1};
    Knob<int> perHit, perStep, debris, budget, tables, drawing;
    Knob<float> spraying, waterQ, particleQ, softQ, airQ;
};

Simulation::Simulation(const SimulationDef& def) : def_(def), jobs_(std::make_unique<Jobs>(def.threads)), p_(std::make_unique<Parts>()) {
    if (!(def_.dt > 0) || !std::isfinite(def_.dt)) def_.dt = 1.0f / 60;
    def_.maxStepsPerUpdate = std::clamp(def_.maxStepsPerUpdate, 1, 100000);
    world.setJobs(jobs_.get());
    governor.params.budgetMs = def_.dt * 480;   // about half of the frame
    if (!def_.adaptive) governor.params.fixed = 0;
}
Simulation::~Simulation() = default;

// ---------------------------------------------------------------- parts

Fracture& Simulation::fracture() {
    if (!p_->fracture) p_->fracture = std::make_unique<Fracture>(world);
    return *p_->fracture;
}
SoftWorld& Simulation::soft() {
    if (!p_->soft) { p_->soft = std::make_unique<SoftWorld>(); p_->soft->setJobs(jobs_.get()); }
    return *p_->soft;
}
WaterSurface& Simulation::water(const WaterDesc& desc) {
    if (!p_->water) { p_->water = std::make_unique<WaterSurface>(desc); p_->water->setJobs(jobs_.get()); }
    return *p_->water;
}
ParticleMatter& Simulation::particles(const ParticleDesc& desc) {
    if (!p_->particles) { p_->particles = std::make_unique<ParticleMatter>(desc); p_->particles->setJobs(jobs_.get()); }
    return *p_->particles;
}
Spray& Simulation::spray(int maxPoints) {
    if (!p_->spray) p_->spray = std::make_unique<Spray>(maxPoints);
    return *p_->spray;
}
Environment& Simulation::air(const EnvParams& params) {
    if (!p_->air) { p_->air = std::make_unique<Environment>(params); p_->air->setJobs(jobs_.get()); makeRadiant(); }
    return *p_->air;
}
Flux& Simulation::light() {
    if (!p_->light) {
        p_->light = std::make_unique<Flux>();
        p_->light->params.cells = 32;   // about 6 MB; 64 cells and 3 levels take 87
        p_->light->params.levels = 2;
        p_->light->setJobs(jobs_.get());
        makeRadiant();
    }
    return *p_->light;
}

bool Simulation::has(Part part) const {
    switch (part) {
        case Part::Rigid: return true;
        case Part::Debris: return p_->fracture != nullptr;
        case Part::Spray: return p_->spray != nullptr;
        case Part::Water: return p_->water != nullptr;
        case Part::Particles: return p_->particles != nullptr;
        case Part::Light: return p_->light != nullptr;
        case Part::Air: return p_->air != nullptr;
        case Part::Soft: return p_->soft != nullptr;
        case Part::Count: break;
    }
    return false;
}

void Simulation::remove(Part part) {
    // what slept floating, buried or hung up has lost its hold
    if ((part == Part::Water && p_->water) || (part == Part::Particles && p_->particles) || (part == Part::Soft && p_->soft))
        for (int b : world.bodies()) world.wake(b);
    switch (part) {
        case Part::Debris: p_->fracture.reset(); p_->perHit = p_->perStep = p_->debris = {}; break;
        case Part::Spray: p_->spray.reset(); p_->spraying = {}; break;
        case Part::Water: p_->water.reset(); p_->waterQ = {}; break;
        case Part::Particles: p_->particles.reset(); p_->particleQ = {}; break;
        case Part::Air: p_->air.reset(); p_->airQ = {}; break;
        case Part::Soft: p_->soft.reset(); p_->softQ = {}; break;
        case Part::Light:
            if (p_->air) p_->air->setRadiant(nullptr, nullptr);
            p_->light.reset();
            p_->budget = p_->tables = p_->drawing = {};
            std::fill(std::begin(p_->lamps), std::end(p_->lamps), -1);
            break;
        case Part::Rigid: case Part::Count: break;
    }
}

// ---------------------------------------------------------------- how they act on each other

void Simulation::makeRadiant() {
    if (!p_->air || !p_->light) return;
    p_->air->setRadiant([](void* user, const DVec3& at, Vec3 normal) { return total(static_cast<const Flux*>(user)->irradiance(at, normal)); }, p_->light.get());
}

void Simulation::shineFires() {
    if (!p_->air || !p_->light) return;
    const std::vector<EnvEmitter>& fires = p_->air->emitters();
    int best[kFireLamps], n = 0;
    for (int i = 0; i < int(fires.size()); ++i) {
        if (!(fires[size_t(i)].power > 1)) continue;
        int at = n;
        while (at > 0 && fires[size_t(best[at - 1])].power < fires[size_t(i)].power) --at;
        if (at >= kFireLamps) continue;
        n = std::min(n + 1, kFireLamps);
        for (int k = n - 1; k > at; --k) best[k] = best[k - 1];
        best[at] = i;
    }
    for (int k = 0; k < kFireLamps; ++k) {
        int& lamp = p_->lamps[k];
        if (k >= n) { if (lamp >= 0) { p_->light->removeLamp(lamp); lamp = -1; } continue; }
        const EnvEmitter& f = fires[size_t(best[k])];
        LampDef d;
        d.position = f.position;
        // a sooty flame gives a little more than 1 lm per watt of its radiation, yellow-red
        d.intensity = Radiant{0.004f, 0.0012f, 0.0002f, 0.9946f} * (f.power / (4 * 3.14159265f));
        d.radius = std::max(0.05f, f.radius);
        d.range = std::clamp(std::sqrt(f.power) * 0.5f, 3.0f, 40.0f);
        d.table = 48;       // soft light, soft shadows; drawn again only when the fire has moved a little
        d.drift = 0.15f;
        if (lamp < 0) lamp = p_->light->addLamp(d); else p_->light->setLamp(lamp, d);
    }
}

void Simulation::explode(const DVec3& center, double joules) {
    if (!(joules > 0) || !std::isfinite(joules) || !std::isfinite(center.x) || !std::isfinite(center.y) || !std::isfinite(center.z)) return;
    joules = std::min(joules, 1e15);   // 200 kt of TNT; more is not a number anyone means
    const float size = float(std::cbrt(joules / 4.6e6));   // everything about a blast scales with the cube root
    const float radius = 8 * size, impulse = 250 * size;   // m; N s/m^2 close by
    if (p_->air) p_->air->explode(center, joules);
    else world.explode(center, radius, impulse);
    if (p_->fracture) p_->fracture->blast(center, radius * 0.6f, 7e4f * size, 0);   // a fifth of the energy that passes at 1 m
    if (p_->soft) p_->soft->explode(center, radius, impulse);
    if (p_->water) {   // less from above or from the depth, and nothing where the blast does not reach
        const WaterSample w = p_->water->sample(center.x, center.z);
        const float near = 1 - float(std::fabs(center.y - (w.wet ? w.surface : p_->water->desc().origin.y))) / radius;
        if (near > 0) p_->water->pressure(center.x, center.z, radius * 0.5f, std::min(3e4f * size, 1e5f) * near);
    }
}

void Simulation::applyQuality() {
    const QualityMix q = governor.quality();
    Parts& p = *p_;
    if (p.fracture) {
        FractureParams& f = p.fracture->params;
        p.perHit.apply(f.maxPiecesPerHit, q[Part::Debris], 32);
        p.perStep.apply(f.maxPiecesPerStep, q[Part::Debris], 64);
        p.debris.apply(f.maxDebris, q[Part::Debris], 400);
    }
    if (p.spray) p.spraying.apply(p.spray->params.amount, q[Part::Spray], 0);
    if (p.water) p.waterQ.apply(p.water->params.quality, q[Part::Water], 1);
    if (p.particles) p.particleQ.apply(p.particles->params.quality, q[Part::Particles], 1);
    if (p.soft) p.softQ.apply(p.soft->params.quality, q[Part::Soft], 1);
    if (p.air) p.airQ.apply(p.air->params.quality, q[Part::Air], 1);
    if (p.light) {
        p.budget.apply(p.light->params.budget, q[Part::Light], 700);
        p.tables.apply(p.light->params.lampsPerUpdate, q[Part::Light], 2);
        p.drawing.apply(p.light->params.tableBudget, q[Part::Light], 300);
    }
}

// ---------------------------------------------------------------- time

void Simulation::step(float dt) {
    if (!(dt > 1e-6f) || !std::isfinite(dt)) return;
    dt = minf(dt, 1);  // as the world does
    using Clock = std::chrono::steady_clock;
    const Jobs::Step awake(world.jobs());   // the parts share the workers in general; those of others wake up by themselves
    Parts& p = *p_;
    stats_.ms.fill(0);
    auto timed = [&](Part part, auto&& work) {
        const auto t = Clock::now();
        work();
        stats_.ms[size_t(part)] += std::chrono::duration<float, std::milli>(Clock::now() - t).count();
    };
    applyQuality();
    if (beforeStep) timed(Part::Rigid, [&] { beforeStep(*this, dt); });
    if (focusRadius > 0) { world.setFocus(&viewer, 1, focusRadius); focused_ = true; }
    else if (focused_) { world.setFocus(nullptr, 0, 0); focused_ = false; }
    if (p.air) timed(Part::Air, [&] { p.air->step(dt, &world); });
    if (p.water) timed(Part::Water, [&] { if (waterStep) waterStep(*this, dt); else p.water->step(dt, &world); });
    if (p.particles) timed(Part::Particles, [&] { p.particles->step(dt, &world); });
    if (p.soft) timed(Part::Soft, [&] { p.soft->advance(world, dt); });
    timed(Part::Rigid, [&] { world.step(dt); });
    if (p.fracture) timed(Part::Debris, [&] {
        p.fracture->step(dt);
        if (p.air) for (const CrackEvent& c : p.fracture->cracks()) {
            const float r = c.radius + 2 * p.air->params.cellSize;
            const DVec3 at = moved(DVec3{}, c.point);
            p.air->refreshSolids(moved(at, {-r, -r, -r}), moved(at, {r, r, r}));
        }
    });
    if (p.spray) timed(Part::Spray, [&] { p.spray->step(dt, p.particles.get(), p.water.get(), &world); });
    if (p.light) timed(Part::Light, [&] { shineFires(); p.light->update(world, viewer); });
    ++stats_.steps;
    stats_.msTotal = 0;
    for (float v : stats_.ms) stats_.msTotal += v;
    governor.report(stats_.ms, dt);
}

int Simulation::update(float seconds) {
    if (!(seconds > 0) || !std::isfinite(seconds)) return 0;
    debt_ = std::min(debt_ + seconds / def_.dt, float(def_.maxStepsPerUpdate) + 1);   // before it leaves the range of int
    // a display that is a hair off the step rate would otherwise double or drop a step now and then
    const float whole = std::round(debt_);
    if (whole >= 1 && std::fabs(debt_ - whole) < 0.02f) debt_ = whole;
    int n = int(debt_);
    if (n > def_.maxStepsPerUpdate) { n = def_.maxStepsPerUpdate; debt_ = float(n); }
    for (int i = 0; i < n; ++i) step(def_.dt);
    debt_ -= float(n);
    alpha_ = std::clamp(debt_, 0.0f, 1.0f);
    return n;
}

// ---------------------------------------------------------------- the rest

std::unique_ptr<Simulation> Simulation::clone() const {
    auto out = std::make_unique<Simulation>(def_);
    Simulation& s = *out;
    const Parts& p = *p_;
    s.world = world;
    s.world.setJobs(s.jobs_.get());
    s.governor = governor;
    s.viewer = viewer; s.focusRadius = focusRadius; s.focused_ = focused_;
    if (p.fracture) s.p_->fracture = std::make_unique<Fracture>(*p.fracture, s.world);
    if (p.soft) { s.p_->soft = std::make_unique<SoftWorld>(*p.soft); s.p_->soft->setJobs(s.jobs_.get()); }
    if (p.water) { s.p_->water = std::make_unique<WaterSurface>(*p.water); s.p_->water->setJobs(s.jobs_.get()); }
    if (p.particles) { s.p_->particles = std::make_unique<ParticleMatter>(*p.particles); s.p_->particles->setJobs(s.jobs_.get()); }
    if (p.spray) s.p_->spray = std::make_unique<Spray>(*p.spray);
    if (p.air) { s.p_->air = std::make_unique<Environment>(*p.air); s.p_->air->setJobs(s.jobs_.get()); s.p_->air->setRadiant(nullptr, nullptr); }
    s.p_->perHit = p.perHit; s.p_->perStep = p.perStep; s.p_->debris = p.debris;
    s.p_->spraying = p.spraying; s.p_->waterQ = p.waterQ; s.p_->particleQ = p.particleQ; s.p_->softQ = p.softQ; s.p_->airQ = p.airQ;
    s.stats_ = stats_; s.debt_ = debt_; s.alpha_ = alpha_;
    return out;
}

std::size_t Simulation::memoryBytes() const {
    const Parts& p = *p_;
    std::size_t n = sizeof *this + sizeof(Parts) + world.memoryBytes();
    if (p.fracture) n += p.fracture->memoryBytes();
    if (p.soft) n += p.soft->memoryBytes();
    if (p.water) n += p.water->memoryBytes();
    if (p.particles) n += p.particles->memoryBytes();
    if (p.spray) n += p.spray->memoryBytes();
    if (p.air) n += p.air->memoryBytes();
    if (p.light) n += p.light->memoryBytes();
    return n;
}

uint64_t Simulation::stateHash() const {
    const Parts& p = *p_;
    uint64_t h = world.stateHash();
    auto mix = [&](uint64_t v) { h = (h ^ v) * 0x100000001B3ULL; h ^= h >> 32; };
    if (p.fracture) mix(p.fracture->stateHash());
    if (p.soft) mix(p.soft->stateHash());
    if (p.water) mix(p.water->stateHash());
    if (p.particles) mix(p.particles->stateHash());
    if (p.spray) mix(p.spray->stateHash());
    if (p.air) mix(p.air->stateHash());
    return h;
}

void Simulation::registerProperties(PropertyRegistry& reg, const std::string& prefix) {
    Parts& p = *p_;
    world.registerProperties(reg, prefix + "world/");
    if (p.fracture) p.fracture->registerProperties(reg, prefix + "fracture/");
    if (p.soft) p.soft->registerProperties(reg, prefix + "soft/");
    if (p.water) p.water->registerProperties(reg, prefix + "water/");
    if (p.particles) p.particles->registerProperties(reg, prefix + "particles/");
    if (p.spray) p.spray->registerProperties(reg, prefix + "spray/");
    if (p.air) p.air->registerProperties(reg, prefix + "air/");
    if (p.light) p.light->registerProperties(reg, prefix + "light/");
    reg.addFloat(prefix + "governor/budget", &governor.params.budgetMs, "ms", 1, 100, "time one step may take before quality falls", PropOrigin::Exact, PropAccess::Live, false);
    reg.addReadOnly(prefix + "governor/rung", PropType::Int, "", "0: full quality, 9: a very weak phone", [this] { return double(governor.rung()); }, false);
    reg.addReadOnly(prefix + "step_ms", PropType::Float, "ms", "time of the last step", [this] { return double(stats_.msTotal); }, false);
}

}  // namespace d3::phys::dim3
