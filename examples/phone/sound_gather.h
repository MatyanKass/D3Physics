// Part of demo.cpp: reads the scene after a step and tells the sound what goes on in it. It changes nothing in the scene.
// demo_sound(): a d3sound::Scene; demo_sound_events(): what happened since the last call, demo_sound_count() of them.
#pragma once
#include "sound_event.h"

namespace {

struct Teller {
    std::vector<d3sound::Event> events;
    float booms[d3fire::kBooms] = {};      // seeds of the blasts that are told already
    float squeeze[d3sound::kCars][8] = {}; // m, of the dampers a step ago
    float gush = 0;                        // J of new drops in a step, smoothed
    int64_t steps = -1;
    int32_t era = 0;
} teller;

d3sound::Matter matterOf(int look) { return look >= kRoad && look <= kStone ? d3sound::Matter(look) : d3sound::kNone; }
d3sound::Matter broken(int material) {
    switch (material) {
        case kFractureGlass: case kFractureCeramic: case kFractureIce: return d3sound::kPane;
        case kFractureConcrete: case kFractureReinforced: return d3sound::kCement;
        case kFractureStone: return d3sound::kRock;
        case kFractureBrick: case kFractureMortar: return d3sound::kClay;
        case kFractureWood: return d3sound::kWood;
        default: return d3sound::kSteel;
    }
}
void put(float* to, const Vec3& v) { to[0] = v.x; to[1] = v.y; to[2] = v.z; }

// Half the box around a shape in its own frame: the same however it lies.
Vec3 halfOf(const World& w, int shape) {
    ShapeView v;
    if (shape < 0 || !w.shape(shape, v)) return {0.2f, 0.2f, 0.2f};
    switch (v.type) {
        case ShapeType::Box: return v.half;
        case ShapeType::Sphere: return {v.radius, v.radius, v.radius};
        case ShapeType::Capsule: return {v.radius, v.radius + v.half.y, v.radius};
        case ShapeType::Hull: if (v.hull) return (v.hull->bounds.hi - v.hull->bounds.lo) * 0.5f; break;
        default: break;
    }
    return {5, 5, 5};
}

// At most `most` events a step: a weak one gives way to a stronger one.
void tell(const d3sound::Event& e, size_t from, size_t most) {
    if (teller.events.size() < from + most) { teller.events.push_back(e); return; }
    size_t least = from;
    for (size_t i = from; i < teller.events.size(); ++i) if (teller.events[i].energy < teller.events[least].energy) least = i;
    if (teller.events[least].energy < e.energy) teller.events[least] = e;
}

// One car. `slot`: its place in the scene, for what must be remembered from step to step.
void soundCar(Demo& d, const Vehicle& car, int preset, int slot, d3sound::Car& c) {
    const World& w = d.w;
    c = {};
    c.preset = preset;
    const int body = car.body();
    const Vec3 at = w.position(body), v = w.linearVelocity(body), nose = rotate(w.rotation(body), {0, 0, 1});
    const VehicleState& s = car.state();
    put(c.at, at); put(c.ahead, nose);
    c.length = car.def.chassis.half.z;
    c.rpm = s.rpm; c.load = s.engineLoad; c.gas = s.throttle; c.idle = car.def.engine.idleRpm; c.most = car.def.engine.maxRpm;
    c.gear = s.gear; c.speed = s.speed; c.brake = car.input.brake; c.nitro = s.nitroOn ? 1.0f : 0.0f;
    float rest = 0;
    for (int i = 0; i < car.wheelCount(); ++i) rest += car.def.wheels[size_t(i)].mass;
    rest = (rest + car.def.chassis.mass) * 9.81f;
    const bool water = d.sim.has(Part::Water);
    for (int i = 0; i < car.wheelCount(); ++i) {
        const WheelState& q = car.wheel(i);
        if (i < 8) { c.jolt = std::max(c.jolt, std::fabs(q.travel - teller.squeeze[slot][i]) / kDt); teller.squeeze[slot][i] = q.travel; }
        if (!q.grounded) continue;
        const float share = q.load / rest;
        const HotSoil soil = soilHere(nullptr, q.point.x, q.point.z);
        const bool sand = q.material == kGrass && soil.loose > 0.9f, soft = q.material == kGrass;
        (sand ? c.sand : soft ? c.turf : c.hard) += share;
        // what grips does not cry: from about half of the peak on
        const float slides = q.slipSpeed * share * smooth(0.5f, 1.3f, q.slip);
        (soft ? c.plough : c.squeal) += slides;
        c.wet = std::max(c.wet, soil.wet);
        if (!water) continue;
        const WaterSample p = d.sim.water().sample(q.point.x, q.point.z);
        if (!p.wet || p.depth < 0.01f) continue;
        const float flow = std::hypot(v.x - p.velocity.x, v.z - p.velocity.z);
        c.wade += flow * car.def.wheels[size_t(i)].width * std::min(p.depth, 2 * car.def.wheels[size_t(i)].radius);
        c.wet = 1;
    }
    if (water) {
        const Vec3 tail = at - nose * c.length + Vec3{0, 0.30f, 0};
        const WaterSample p = d.sim.water().sample(tail.x, tail.z);
        if (p.wet) c.sunk = clampf((float(p.surface) - tail.y) / 0.15f, 0, 1);
        const WaterSample m = d.sim.water().sample(at.x, at.z);
        if (m.wet && float(m.surface) > at.y + 0.35f) c.wade += std::hypot(v.x, v.z) * 1.6f * std::min(1.2f, float(m.surface) - at.y - 0.35f);
    }
}

void soundWater(Demo& d, d3sound::Scene& s) {
    if (!d.sim.has(Part::Water)) return;
    const WaterSurface& w = d.sim.water();
    s.level = kPondLevel;
    // how lively the pond is: its cells, thinned out
    double all = 0, x = 0, z = 0; int n = 0;
    for (int j = -7; j <= 7; ++j) for (int i = -7; i <= 7; ++i) {
        const double px = double(kPondX) + 2.1 * i, pz = double(kPondZ) + 2.1 * j;
        const WaterSample q = w.sample(px, pz);
        if (!q.wet || q.depth < 0.02f) continue;
        const double e = 0.5 * double(lengthSq(q.velocity)); ++n;
        all += e; x += e * px; z += e * pz;
    }
    if (all > 1e-9) { s.pond[0] = float(x / all); s.pond[1] = s.level; s.pond[2] = float(z / all); s.waves = float(all / std::max(1, n)); }
    else { s.pond[0] = kPondX; s.pond[1] = s.level; s.pond[2] = kPondZ; }
    // drops: new ones carry the energy of a splash, falling ones that of a shower
    const double unit = w.unitVolume() * 1000;   // kg
    double born = 0, m[3] = {}, power = 0, q[3] = {};
    float fast = 0;
    const Vec3 car = d.w.position(d.car.body()), half = d.car.def.chassis.half + Vec3{0.3f, 1.0f, 0.3f};
    const Quat back = conj(d.w.rotation(d.car.body()));
    float onCar = 0;
    for (const SprayDrop& p : w.drops()) {
        const double kg = double(p.units) * unit; const float v2 = lengthSq(p.velocity);
        if (p.age <= 1.5f * kDt) { const double e = 0.5 * kg * double(v2); born += e; m[0] += e * p.position.x; m[1] += e * p.position.y; m[2] += e * p.position.z; fast = std::max(fast, v2); }
        else if (p.velocity.y < -0.5f && p.held <= 0) { const double e = kg * 9.81 * double(-p.velocity.y); power += e; q[0] += e * p.position.x; q[1] += e * p.position.y; q[2] += e * p.position.z; }
        const Vec3 in = rotate(back, toVec3(p.position) - car);
        if (p.age > 0.1f && v2 > 2 && std::fabs(in.x) < half.x && std::fabs(in.z) < half.z && in.y > 0 && in.y < 2.2f) onCar += std::sqrt(v2) * kDt / 1.0f;
    }
    s.car[0].drops = std::min(400.0f, onCar / kDt);
    s.falling = float(power);
    for (int i = 0; i < 3; ++i) s.spray[i] = power > 1e-6 ? float(q[i] / power) : s.pond[i];
    if (born > 15 && born > 2.5 * double(teller.gush)) {
        d3sound::Event e{}; e.kind = d3sound::Event::Splash; e.a = d3sound::kWater; e.energy = float(born); e.speed = std::sqrt(fast);
        for (int i = 0; i < 3; ++i) e.at[i] = float(m[i] / born);
        teller.events.push_back(e);
    }
    teller.gush += (float(born) - teller.gush) * (float(born) > teller.gush ? 0.5f : 0.06f);
}

// What slides or rolls: the few with the most power in it.
void soundRubs(Demo& d, d3sound::Scene& s) {
    struct Pick { int body; float much; } best[d3sound::kRubs]; int n = 0;
    const World& w = d.w;
    for (int b : w.bodies()) {
        if (w.bodyType(b) != BodyType::Dynamic || !w.isAwake(b)) continue;
        const float much = w.mass(b) * (length(w.linearVelocity(b)) - 0.25f);
        if (!(much > 1.5f)) continue;
        if (n == d3sound::kRubs && best[n - 1].much >= much) continue;
        int k = n < d3sound::kRubs ? n++ : n - 1;
        while (k > 0 && best[k - 1].much < much) { best[k] = best[k - 1]; --k; }
        best[k] = {b, much};
    }
    int out = 0;
    for (int i = 0; i < n; ++i) {
        const int b = best[i].body;
        d3sound::Rub r{}; float most = 0;
        for (const ContactView& c : w.contacts(b)) {
            if (c.count == 0 || c.normalImpulse <= 0) continue;
            const bool first = c.bodyA == b;
            const int other = first ? c.bodyB : c.bodyA, shape = first ? c.shapeA : c.shapeB, under = first ? c.shapeB : c.shapeA;
            const Vec3 p = c.points[0], arm = p - w.position(b), spin = cross(w.angularVelocity(b), arm);
            Vec3 rel = w.linearVelocity(b) + spin;
            if (other >= 0 && w.bodyType(other) == BodyType::Dynamic) rel = rel - w.linearVelocity(other) - cross(w.angularVelocity(other), p - Vec3(w.position(other)));
            rel = rel - c.normal * dot(rel, c.normal);
            const float slide = length(rel), roll = length(spin - c.normal * dot(spin, c.normal)), force = c.normalImpulse / kDt, power = force * (slide + 0.05f * roll);
            if (power <= most) continue;
            most = power;
            ShapeView v; const int own = w.shape(shape, v) ? int(v.material) : 0, met = w.shape(under, v) ? int(v.material) : 0;
            r.body = b; r.matter = b == d.car.body() ? d3sound::kCarBody : matterOf(own); r.on = matterOf(met);
            put(r.at, p); put(r.size, halfOf(w, shape)); r.slide = slide; r.roll = roll; r.force = std::min(force, 3e4f);
        }
        if (most > 5) s.rub[out++] = r;
    }
}

d3sound::Scene soundScene;

}  // namespace

EX(demo_sound) const d3sound::Scene* demo_sound() {
    Demo& d = *demo;
    d3sound::Scene& s = soundScene;
    const int64_t steps = int64_t(d.sim.stats().steps);
    if (steps < teller.steps) { const int32_t era = teller.era + 1; teller = {}; teller.era = era; }
    teller.steps = steps;
    s = {};
    s.era = teller.era; s.pace = 1;
    s.wind[0] = det::cos(weather.from) * weather.speed; s.wind[2] = det::sin(weather.from) * weather.speed; s.wet = weather.wet;
    for (d3sound::Car& c : s.car) c.preset = -1;
    if (teller.events.size() > 400) teller.events.clear();   // nobody listens
    const size_t from = teller.events.size();
    const int own = d.car.body();
    const World& w = d.w;
    for (const HitEvent& h : w.hits()) {
        const float energy = 0.5f * h.impulse * h.speed;
        if (!(energy > 0.02f)) continue;
        for (int side = 0; side < 2; ++side) {
            const int body = side ? h.bodyB : h.bodyA, look = side ? h.materialB : h.materialA, other = side ? h.materialA : h.materialB;
            const bool mine = body == own, still = body < 0 || w.bodyType(body) != BodyType::Dynamic;
            // what stands fast rings only if it is a thing of its own; the ground answers through the one that hit it
            if (still && look != Look::kGlass && look != Look::kMetal && look != Look::kBrick) continue;
            d3sound::Event e{}; e.kind = d3sound::Event::Hit;
            e.a = mine ? d3sound::kCarBody : matterOf(look); e.b = (side ? h.bodyA : h.bodyB) == own ? d3sound::kCarBody : matterOf(other);
            put(e.at, h.point); put(e.size, mine ? Vec3{0.9f, 0.5f, 1.9f} : halfOf(w, side ? h.shapeB : h.shapeA));
            e.energy = energy; e.speed = h.speed; e.mass = still ? 0 : w.mass(body); e.mine = h.bodyA == own || h.bodyB == own ? 1.0f : 0.0f;
            tell(e, from, 20);
        }
    }
    if (d.f) for (const CrackEvent& c : d.f->cracks()) {
        d3sound::Event e{}; e.kind = d3sound::Event::Break; e.a = broken(c.material); e.b = c.pieces;
        put(e.at, c.point); e.energy = c.energy; e.speed = float(c.pieces + c.bonds);
        const float wide = std::sqrt(std::max(c.area, 1e-4f)); put(e.size, {wide, wide, 0.01f});
        tell(e, from, 28);
    }
    for (const EnvEvent& q : d.sim.air().events()) if (q.kind == EnvEvent::BodyBurnedOut) {
        d3sound::Event e{}; e.kind = d3sound::Event::Break; e.a = d3sound::kWood; e.energy = 30; e.speed = 4; put(e.at, toVec3(q.position)); put(e.size, {0.3f, 0.3f, 0.3f});
        tell(e, from, 28);
    }
    for (size_t i = 0; i + 8 <= blazeOut.booms.size(); i += 8) {
        const float* b = &blazeOut.booms[i];
        bool old = b[3] > 1;
        for (float q : teller.booms) old = old || q == b[6];
        if (old) continue;
        for (int k = d3fire::kBooms - 1; k > 0; --k) teller.booms[k] = teller.booms[k - 1];
        teller.booms[0] = b[6];
        d3sound::Event e{}; e.kind = d3sound::Event::Blast; e.a = b[5] > 0; e.b = int(b[7]); put(e.at, {b[0], b[1], b[2]}); e.energy = b[4]; e.speed = b[5]; e.age = b[3];
        teller.events.push_back(e);
    }
    soundCar(d, d.car, d.preset, 0, s.car[0]);
    if (const float hard = d.car.state().landing; hard > 0.4f) {
        d3sound::Event e{}; e.kind = d3sound::Event::Landing; e.a = d3sound::kCarBody; e.speed = hard; e.mass = d.car.def.chassis.mass; e.energy = 0.5f * e.mass * hard * hard; e.mine = 1;
        put(e.at, w.position(own)); teller.events.push_back(e);
    }
    soundWater(d, s);
    if (d.wetFits && d.wet.size()) { int n = 0; for (int32_t e : d.wet.body(0).edge) n += e > 0; s.car[0].drips = float(n) / 64; }   // edges with water hanging on them
    // the fires that give the most, by what the picture of this step has (demo_puffs() comes first)
    int n = 0;
    for (size_t i = 0; i + 12 <= blazeOut.flames.size(); i += 12) {
        const float* f = &blazeOut.flames[i];
        if (n == d3sound::kFires || !(f[4] > 500)) continue;
        s.fire[n++] = {{f[0], f[1] + 0.3f * f[5], f[2]}, f[4], f[3], f[11]};
    }
    soundRubs(d, s);
    return &s;
}
EX(demo_sound_size) int demo_sound_size(int what) { return what ? int(sizeof(d3sound::Event)) : int(sizeof(d3sound::Scene)); }
EX(demo_sound_count) int demo_sound_count() { return int(teller.events.size()); }
EX(demo_sound_events) const d3sound::Event* demo_sound_events() { static std::vector<d3sound::Event> out; out.swap(teller.events); teller.events.clear(); return out.data(); }
