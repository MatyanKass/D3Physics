// D3 Physics 3D: SoftWorld - making and holding objects, the order of a step, sleeping, read-outs.
#include "d3/physics/d3/soft.h"

#include <algorithm>
#include <chrono>
#include <cmath>

#include "d3/core/hash.h"
#include "soft_impl.h"

namespace d3::phys::dim3 {

using namespace soft;

namespace {

// How far inside a convex shape the point is (shape frame), negative outside.
float depthIn(const Shape& s, Vec3 p) {
    const Convex& c = s.c;
    switch (c.type) {
        case ShapeType::Sphere: return c.radius - length(p);
        case ShapeType::Capsule: return c.radius - length(p - Vec3{0, clampf(p.y, -c.half.y, c.half.y), 0});
        case ShapeType::Box: return minf(c.half.x - std::fabs(p.x), minf(c.half.y - std::fabs(p.y), c.half.z - std::fabs(p.z)));
        case ShapeType::Hull: {
            float d = 1e30f;
            for (size_t f = 0; f < s.hull->normals.size(); ++f) d = minf(d, s.hull->offsets[f] - dot(s.hull->normals[f], p));
            return d;
        }
        default: return -1e30f;
    }
}
float smallMotion(const Shape& s, float thick) {
    switch (s.c.type) {
        case ShapeType::Plane: return 1e30f;
        case ShapeType::Sphere: case ShapeType::Capsule: return maxf(0.5f * s.c.radius, thick);
        case ShapeType::Box: return maxf(0.5f * minf(s.c.half.x, minf(s.c.half.y, s.c.half.z)), thick);
        case ShapeType::Hull: return maxf(0.5f * s.hull->innerRadius, thick);
        case ShapeType::HeightField: return maxf(0.5f * s.field->cell, thick);
        case ShapeType::Voxels: return maxf(0.5f * s.voxels->cell, thick);
        default: return maxf(2 * thick, 0.02f);
    }
}
Aabb boxAt(const Object& o) {  // where the particles are, relative to the origin
    F4 lx = simd::splat(1e30f), ly = lx, lz = lx, hx = simd::splat(-1e30f), hy = hx, hz = hx;
    const int n = o.n & ~3;
    for (size_t i = 0; i < size_t(n); i += 4) {
        const F4 x = simd::load(&o.x[i]), y = simd::load(&o.y[i]), z = simd::load(&o.z[i]);
        lx = min(lx, x); ly = min(ly, y); lz = min(lz, z);
        hx = max(hx, x); hy = max(hy, y); hz = max(hz, z);
    }
    Aabb b;
    for (int l = 0; l < 4; ++l) b = unite(b, {{simd::lane(lx, l), simd::lane(ly, l), simd::lane(lz, l)}, {simd::lane(hx, l), simd::lane(hy, l), simd::lane(hz, l)}});
    for (int i = n; i < o.n; ++i) b = unite(b, {soft::at(o, i), soft::at(o, i)});
    return b;
}
float topSpeed(const Object& o) {
    F4 m = simd::zero();
    for (size_t i = 0; i < size_t(o.n); i += 4) {
        const F4 x = simd::load(&o.vx[i]), y = simd::load(&o.vy[i]), z = simd::load(&o.vz[i]);
        m = max(m, x * x + y * y + z * z);
    }
    return std::sqrt(maxf(maxf(simd::lane(m, 0), simd::lane(m, 1)), maxf(simd::lane(m, 2), simd::lane(m, 3))));
}
bool sound(float v) { return std::fabs(v) < 1e6f; }  // m from its origin
bool sound(const Object& o) {
    const F4 far = simd::splat(1e6f), wild = simd::splat(1e15f);  // m; m/s, moveFree takes care of the finite ones
    int good = 15;
    for (size_t i = 0; i < size_t(o.n); i += 4) {
        good &= simd::bits((abs(simd::load(&o.x[i])) < far) & (abs(simd::load(&o.y[i])) < far) & (abs(simd::load(&o.z[i])) < far));
        good &= simd::bits((abs(simd::load(&o.vx[i])) < wild) & (abs(simd::load(&o.vy[i])) < wild) & (abs(simd::load(&o.vz[i])) < wild));
    }
    return good == 15;
}
// Something in it is no number, or 1000 km away: back to where it was a sub-step ago, or when the watch over it started, without a
// speed and without what the solvers remember, so that it can go on.
void stopThere(Object& o) {
    const size_t n = size_t(o.n);
    const auto ok = [&](size_t i) { return sound(o.x[i]) && sound(o.y[i]) && sound(o.z[i]); };
    Vec3 mean;
    float many = 0;
    for (size_t i = 0; i < n; ++i) if (ok(i)) { mean += soft::at(o, int(i)); ++many; }
    if (many > 0) mean = mean * (1 / many);
    for (size_t i = 0; i < n; ++i) {
        if (!ok(i)) {
            const auto good = [](Vec3 p) { return sound(p.x) && sound(p.y) && sound(p.z); };
            const Vec3 last = before(o, int(i)), was{o.sx[i], o.sy[i], o.sz[i]}, to = good(last) ? last : (good(was) ? was : mean);
            o.x[i] = to.x; o.y[i] = to.y; o.z[i] = to.z;
        }
        o.px[i] = o.x[i]; o.py[i] = o.y[i]; o.pz[i] = o.z[i];
        o.vx[i] = o.vy[i] = o.vz[i] = 0;
    }
    for (AVec<float>* a : {&o.press, &o.into, &o.lx, &o.ly, &o.lz, &o.ux, &o.uy, &o.uz, &o.fx, &o.fy, &o.fz}) std::fill(a->begin(), a->end(), 0.0f);
    std::fill(o.grip.begin(), o.grip.end(), -1.0f);
    const auto forget = [](Object& c) {
        for (ChainSet& s : c.chains) {
            for (AVec<float>* a : {&s.pull, &s.longer, &s.slack, &s.seen, &s.allowed, &s.across}) std::fill(a->begin(), a->end(), 0.0f);
            std::fill(s.taut.begin(), s.taut.end(), uint8_t(0));
            std::fill(s.lost.begin(), s.lost.end(), Vec3{});
            s.anyTaut = false;
        }
    };
    forget(o);
    for (Object& c : o.coarse) forget(c);
    for (float& e : o.plastic) if (!std::isfinite(e)) e = 0;
    for (Pin& p : o.pins) p.sum = p.total = p.force = {};
    if (!std::isfinite(o.twist)) o.twist = 0;
    o.loaded.clear();
    o.meetings.clear();
    o.selfPairs.clear();
    o.freeVolume = 0;
    o.jolt = o.hit = 0;
    o.strain = o.crowd = 1;
    o.broken = false;
}
Pin* pinOf(Object& o, int vertex) {
    for (Pin& p : o.pins) if (p.particle == vertex) return &p;
    return nullptr;
}
void release(Object& o, size_t k) {
    const size_t i = size_t(o.pins[k].particle);
    o.held[i] = 0;
    o.ws[i] = o.w[i];
    o.pins.erase(o.pins.begin() + std::ptrdiff_t(k));
    o.pinsStale = true;
}
// Everything by d, relative to the origin.
void shift(Object& o, Vec3 d) {
    for (int i = 0; i < o.n; ++i) {
        const size_t k = size_t(i);
        o.x[k] += d.x; o.y[k] += d.y; o.z[k] += d.z;
        o.sx[k] += d.x; o.sy[k] += d.y; o.sz[k] += d.z;
        if (o.kind != SoftKind::Strands) continue;
        o.gx[k] += d.x; o.gy[k] += d.y; o.gz[k] += d.z;
        if (o.follow < 0) { o.tx[k] += d.x; o.ty[k] += d.y; o.tz[k] += d.z; }
    }
}
constexpr float kCalm = 3;  // an object is calmed down when its particles move less than this many sleepDistances (rms)
constexpr float kStuck = 30;  // the same for sheets that stick through each other
constexpr float kPatience = -0.45f;  // settle starts here: three watches for things that come to rest by themselves
void wakeUp(Object& o) {
    o.awake = true;
    o.still = 0;
    o.restless = false;
    o.settle = kPatience;  // `touching` and `leaning` stay: prepare() wakes what slept with it
}

}  // namespace

// ---------------------------------------------------------------- before the sub-steps

int SoftWorld::Data::proxyFor(World& world, int slot, float dt, bool pushes) {
    World::Data& w = world.data();
    std::vector<int32_t>& of = pushes ? proxyOf : drivenOf;
    if (of.size() < w.bodies.size()) of.resize(w.bodies.size(), -1);
    int32_t& at = of[size_t(slot)];
    if (at >= 0) return at;
    at = int32_t(proxies.size());
    const Body& b = w.bodies[size_t(slot)];
    Proxy p;
    p.body = slot;
    p.x = b.x; p.q = b.q; p.R = b.R;
    if (b.awake >= 0) { p.v = b.v; p.w = b.w; }
    if (b.type == BodyType::Dynamic && pushes) {
        p.dynamic = b.awake >= 0 && (b.lockLinear != 7 || b.lockAngular != 7);
        p.open = {b.lockLinear & 1 ? 0.0f : 1.0f, b.lockLinear & 2 ? 0.0f : 1.0f, b.lockLinear & 4 ? 0.0f : 1.0f};
        p.lockTurn = b.lockAngular;
        p.asleep = b.awake < 0;
        p.invMass = b.invMass;
        p.invI = b.invI;
        p.invIw = spinResponse(p);
    }
    if (p.dynamic) {
        // What the world will do to it: what it did last time (free fall: gravity; on the floor: nothing).
        const Vec3 g = world.params.gravity * b.gravityScale;
        const int id = w.bodyId(slot);
        const auto it = std::lower_bound(memory.begin(), memory.end(), id, [](const BodyMemory& m, int v) { return m.body < v; });
        if (it != memory.end() && it->body == id) {
            p.a = (b.v - it->v - it->dv) * (1.0f / dt);
            const float l = length(p.a), most = length(g);
            if (l > most) p.a = l > 0 ? p.a * (most / l) : Vec3{};
            p.v += it->ahead; p.w += it->whirl;
            p.ahead = it->ahead; p.whirl = it->whirl;
        } else {
            bool rests = false;
            for (int32_t e = b.contacts; e >= 0 && !rests;) {
                const dim3::Contact& c = w.contacts[size_t(e >> 1)];
                rests = (c.flags & kPressed) != 0;
                e = (e & 1) ? c.nextB : c.nextA;
            }
            if (!rests) p.a = g;
        }
        p.a = times(p.a, p.open);
    }
    proxies.push_back(p);
    return at;
}

void SoftWorld::Data::prepare(World& world, const SoftParams& p, float dt) {
    World::Data& w = world.data();
    const bool gust = wind.x != p.wind.x || wind.y != p.wind.y || wind.z != p.wind.z;
    wind = p.wind;
    const bool turned = pull.changed(world.params.gravity);
    active.clear();
    const auto blown = [&](const Object& o) { return gust && p.airDensity > 0 && o.def.drag > 0; };
    const auto visited = [&](const Object& o, float v2) {  // by a body faster than that
        bool yes = false;
        if (!o.def.collide) return yes;
        const Vec3 at = toVec3(o.origin);
        const float hair = 1e-6f * length(at) + 2 * o.def.thickness;
        w.moving.query(grown({o.box.lo + at, o.box.hi + at}, hair), [&](int32_t i) {
            const Shape& s = w.shapes[size_t(i)];
            const Body& b = w.bodies[size_t(s.body)];
            if (!s.sensor && passes(o.def.filter, s.filter) && lengthSq(b.v) + lengthSq(b.w) * b.outer * b.outer > v2) yes = true;
            return !yes;
        });
        return yes;
    };
    const auto rouse = [&](std::vector<int32_t>& ids) { for (int32_t b : ids) if (w.valid(b)) world.wake(b); ids.clear(); };
    rouse(orphans);
    for (size_t k = 0; k < objects.size(); ++k) {
        Object& o = objects[k];
        o.active = o.ready = false;
        if (!o.alive) continue;
        for (size_t i = o.pins.size(); i-- > 0;) if (o.pins[i].body >= 0 && !w.valid(o.pins[i].body)) { release(o, i); wakeUp(o); }
        for (size_t i = o.pins.size(); i-- > 0;) {  // to a place 100 km away nothing holds: the pull would be nan
            const Pin& pin = o.pins[i];
            if (pin.body < 0 && pin.fresh) continue;                       // its place is not known yet
            const DVec3 to = pin.body >= 0 ? w.bodies[size_t(slotOf(pin.body))].x : pin.place;
            if (std::fabs(to.x - o.origin.x) < 1e5 && std::fabs(to.y - o.origin.y) < 1e5 && std::fabs(to.z - o.origin.z) < 1e5) continue;
            release(o, i);
            wakeUp(o);
        }
        if (o.follow >= 0 && !w.valid(o.follow)) {  // the head is gone, the hair stays where it is
            o.follow = -1;
            o.tx = o.gx; o.ty = o.gy; o.tz = o.gz;
            wakeUp(o);
        }
        if (!o.awake) {
            bool up = turned || !p.enableSleep || blown(o) || visited(o, 0.01f);
            for (int32_t b : o.touching) up = up || !w.valid(b) || w.bodies[size_t(slotOf(b))].awake >= 0;
            for (int32_t b : o.leaning) up = up || !valid(b) || get(b)->awake;
            for (const Still& t : o.lying) {
                up = up || !w.valid(t.body);
                if (up) break;
                const Body& b = w.bodies[size_t(slotOf(t.body))];
                up = b.type != BodyType::Static || b.x.x != t.x.x || b.x.y != t.x.y || b.x.z != t.x.z || b.q.x != t.q.x || b.q.y != t.q.y || b.q.z != t.q.z || b.q.w != t.q.w;
            }
            if (!up) continue;
            wakeUp(o);
        } else if (o.settle > 0 && (blown(o) || visited(o, o.tangled ? 1.0f : 1e-6f))) wakeUp(o);
        rouse(o.touching);  // a sleeping load would go on hanging in the air when its rope gives way
        o.leaning.clear();  // they look themselves whether this one is awake
        const float q = clampf(p.quality, 0, 1) * clampf(o.def.quality, 0, 1);
        if (!(q > 0)) continue;
        o.simple = q < 0.5f;
        const uint64_t rate = q >= 0.5f ? 1 : (q >= 0.25f ? 2 : (q >= 0.1f ? 4 : 8));
        bool carried = o.follow >= 0 || o.together;
        for (const Pin& i : o.pins) carried = carried || i.body >= 0;
        if (rate > 1 && !carried) {
            o.debt += dt;
            if ((steps + k) % rate != 0) continue;
            o.dt = o.debt;
        } else o.dt = dt;
        o.debt = 0;
        // Sound must not run much farther than half a cell per sub-step, or stiff material gives way.
        if (o.kind == SoftKind::Body) o.strain = o.dt / (float(std::max(1, p.substeps)) * q * 0.4f * o.cell) * std::sqrt(o.young / o.density);
        // A line between two bodies that both move makes them one machine (a pulley, a tow rope), and
        // the errors of its bends come back amplified by the masses: twice as fine.
        int first = -1;
        bool links = false;
        if (o.def.pushes && (o.kind == SoftKind::Cloth || o.kind == SoftKind::Rope)) for (const Pin& i : o.pins) {
            if (i.body < 0 || !w.valid(i.body) || w.bodies[size_t(slotOf(i.body))].type != BodyType::Dynamic) continue;
            links = links || (first >= 0 && first != i.body);
            first = i.body;
        }
        float finer = std::max(o.strain, links ? 2.0f : o.crowd);
        // Gas throws a light skin outwards and the threads pull it back: the pressure that is left for
        // others is right only if a throw is a small part of a cell.
        if (o.closed && o.gauge > 0) finer = std::max(finer, o.dt / (float(std::max(1, p.substeps)) * q) * std::sqrt(o.gauge * 8 / (o.density * o.cell)));
        o.steps = std::clamp(int(std::ceil(float(std::max(1, p.substeps)) * q)) * std::clamp(int(std::ceil(minf(finer, 64))), 1, std::max(1, p.loadSubsteps)), 1, 64);
        o.active = true;
        if (!sound(o)) { stopThere(o); ++stopped; }
        o.moved = o.spread = 0;
        o.tears.clear();
        active.push_back(int32_t(k));

        // close to its own origin a float is exact enough
        o.box = boxAt(o);
        const Vec3 mid = center(o.box);
        if (finite(mid) && lengthSq(mid) > 32.0f * 32.0f) {
            const Vec3 d{8.0f * std::floor(mid.x / 8.0f), 8.0f * std::floor(mid.y / 8.0f), 8.0f * std::floor(mid.z / 8.0f)};
            shift(o, -d);
            o.origin = moved(o.origin, d);
        }
        for (Pin& i : o.pins) {
            i.proxy = -1;
            const Vec3 x = soft::at(o, i.particle);
            if (i.body < 0) {
                if (i.fresh) i.place = moved(o.origin, x);
                i.from = x;
                i.to = between(o.origin, i.place);
            } else {
                const Body& b = w.bodies[size_t(slotOf(i.body))];
                if (i.fresh) i.local = tmul(b.R, between(b.x, moved(o.origin, x)));
                // the body was put somewhere else: everything comes along
                const Vec3 gap = between(moved(o.origin, x), moved(b.x, mul(b.R, i.local)));
                if (length(gap) > 1.0f) shift(o, gap);
                i.proxy = proxyFor(world, slotOf(i.body), dt, o.def.pushes);
            }
            i.fresh = false;
        }
        o.followProxy = -1;
        if (o.follow >= 0) {
            const Body& b = w.bodies[size_t(slotOf(o.follow))];
            if (o.followFresh) {
                o.followFresh = false;
                o.followTurn = conj(b.q) * o.rootTurn;
                for (size_t i = 0; i < size_t(o.n); ++i) {
                    const Vec3 t = tmul(b.R, between(b.x, moved(o.origin, {o.gx[i], o.gy[i], o.gz[i]})));
                    o.tx[i] = t.x; o.ty[i] = t.y; o.tz[i] = t.z;
                }
            }
            const Vec3 root = between(o.origin, moved(b.x, mul(b.R, Vec3{o.tx[0], o.ty[0], o.tz[0]})));
            const Vec3 gap = root - soft::at(o, 0);
            if (length(gap) > 1.0f) shift(o, gap);
            o.followProxy = proxyFor(world, slotOf(o.follow), dt, o.def.pushes);
        }
        if (o.pinsStale) notePins(o);
        o.way = (topSpeed(o) + length(world.params.gravity) * o.dt) * o.dt + 1.25f * o.def.thickness + 0.004f;
        o.box = grown(boxAt(o), o.way);
    }
}

// Which soft objects are near each other: their boxes, sorted along x.
void SoftWorld::Data::findCompany(float dt) {
    stretches.clear();
    for (int32_t k : active) { objects[size_t(k)].company.clear(); objects[size_t(k)].felt.clear(); }
    for (size_t k = 0; k < objects.size(); ++k) {
        Object& o = objects[k];
        o.together = false;
        if (o.alive && o.def.collide && o.kind != SoftKind::Strands && finite(o.box.lo) && finite(o.box.hi)) stretches.push_back({o.origin.x + double(o.box.lo.x), o.origin.x + double(o.box.hi.x), int32_t(k)});
    }
    if (active.empty() || stretches.size() < 2) return;
    std::sort(stretches.begin(), stretches.end(), [](const Stretch& a, const Stretch& b) { return a.from != b.from ? a.from < b.from : a.object < b.object; });
    for (size_t i = 0; i < stretches.size(); ++i) for (size_t j = i + 1; j < stretches.size() && stretches[j].from <= stretches[i].to; ++j) {
        const int32_t first = std::min(stretches[i].object, stretches[j].object), second = std::max(stretches[i].object, stretches[j].object);
        Object &a = objects[size_t(first)], &b = objects[size_t(second)];
        if (!a.active && !b.active) continue;
        const Vec3 way = between(a.origin, b.origin);
        if (!overlap(a.box, {b.box.lo + way, b.box.hi + way}) || !canMeet(a, b) || !reaches(a, b) || !reaches(b, a)) continue;
        a.together = b.together = true;
        if (a.active) a.dt = dt;
        if (b.active) b.dt = dt;
        if (a.active) a.company.push_back(second); else b.company.push_back(first);
    }
    for (int32_t k : active) std::sort(objects[size_t(k)].company.begin(), objects[size_t(k)].company.end());
}

void SoftWorld::Data::broadphase(World& world, const SoftParams&, float dt) {
    World::Data& w = world.data();
    for (int32_t k : active) {
        Object& o = objects[size_t(k)];
        o.near.clear();
        bool drives = false;
        if (o.def.collide && finite(o.box.lo) && finite(o.box.hi)) {
            hits.clear();
            const Vec3 at = toVec3(o.origin);
            const float hair = 1e-6f * length(at) + 1e-4f;
            const Aabb box = grown({o.box.lo + at, o.box.hi + at}, hair);
            auto take = [&](int32_t s) { hits.push_back(s); };
            w.still.query(box, take);
            w.moving.query(box, take);
            for (int32_t s : w.planes) hits.push_back(s);
            std::sort(hits.begin(), hits.end());
            for (int32_t i : hits) {
                const Shape& s = w.shapes[size_t(i)];
                if (s.sensor || s.body < 0 || !passes(o.def.filter, s.filter)) continue;
                // faster than any bullet: it is past before the sub-step ends, and its push would be nonsense
                if (lengthSq(w.bodies[size_t(s.body)].v) > 3000.0f * 3000.0f) continue;
                const Body& b = w.bodies[size_t(s.body)];
                const Vec3 X = between(o.origin, b.x);
                NearShape g;
                g.shape = i;
                g.R = s.centred ? b.R : mul(b.R, toMat3(s.local.q));
                g.p = X + mul(b.R, s.local.p);
                g.local = s.local.p;
                g.round = s.c.type == ShapeType::Sphere || s.c.type == ShapeType::Capsule;
                if (s.c.type == ShapeType::Capsule) g.axis = tmul(b.R, g.R.cy) * s.c.half.y;
                if (b.awake >= 0) { g.spin = b.w; g.move = b.v + cross(b.w, g.p - X); }
                // a pin deep inside a shape: the thing grows out of it and must not be pushed out. A rope that presses the
                // moving body it is pinned to locks against its own pin and throws the body about.
                bool inside = false;
                const bool leads = o.kind == SoftKind::Rope && b.type != BodyType::Static;
                for (const Pin& pin : o.pins)
                    if (pin.body >= 0 && slotOf(pin.body) == s.body) inside = inside || leads || depthIn(s, tmul(g.R, soft::at(o, pin.particle) - g.p)) > o.def.thickness;
                if (inside) continue;
                if (s.c.type == ShapeType::Plane) {
                    const Vec3 n = mul(g.R, s.planeNormal);
                    const Vec3 low{n.x > 0 ? o.box.lo.x : o.box.hi.x, n.y > 0 ? o.box.lo.y : o.box.hi.y, n.z > 0 ? o.box.lo.z : o.box.hi.z};
                    if (dot(n, low - g.p) > 0) continue;
                    g.box = {Vec3{-1e30f, -1e30f, -1e30f}, Vec3{1e30f, 1e30f, 1e30f}};
                } else {
                    Body here = b;       // the box relative to the origin of the object, exact far away too
                    here.x = DVec3{X};
                    g.box = grown(shapeBox(s, here), length(g.spin) * b.outer * o.dt);
                    const Vec3 d = b.awake >= 0 ? b.v * o.dt : Vec3{};
                    g.box.lo += vmin(d, {});
                    g.box.hi += vmax(d, {});
                    if (!overlap(g.box, o.box)) continue;
                }
                g.mu = std::sqrt(maxf(o.def.friction, 0) * s.friction);
                g.small = smallMotion(s, o.def.thickness);
                g.proxy = proxyFor(world, s.body, dt, o.def.pushes);
                drives = drives || b.type != BodyType::Static;
                o.near.push_back(g);
            }
        }
        if (drives) o.dt = dt;  // together with bodies that move: at their pace
    }
    // Groups: objects that share a body which can move, or are near each other.
    const size_t n = active.size(), m = proxies.size();
    parent.resize(n + m);
    for (size_t i = 0; i < n + m; ++i) parent[i] = int32_t(i);
    auto find = [&](int32_t i) { while (parent[size_t(i)] != i) { parent[size_t(i)] = parent[size_t(parent[size_t(i)])]; i = parent[size_t(i)]; } return i; };
    auto join = [&](int32_t a, int32_t b) { a = find(a); b = find(b); if (a < b) parent[size_t(b)] = a; else parent[size_t(a)] = b; };
    activeOf.assign(objects.size(), -1);
    for (size_t i = 0; i < n; ++i) activeOf[size_t(active[i])] = int32_t(i);
    for (size_t i = 0; i < n; ++i) for (int32_t k : objects[size_t(active[i])].company) if (activeOf[size_t(k)] >= 0) join(int32_t(i), activeOf[size_t(k)]);
    auto moves = [&](int32_t p) { return w.bodies[size_t(proxies[size_t(p)].body)].type != BodyType::Static; };
    for (size_t i = 0; i < n; ++i) {
        const Object& o = objects[size_t(active[i])];
        for (const NearShape& g : o.near) if (moves(g.proxy)) join(int32_t(i), int32_t(n) + g.proxy);
        for (const Pin& p : o.pins) if (p.proxy >= 0 && moves(p.proxy)) join(int32_t(i), int32_t(n) + p.proxy);
        if (o.followProxy >= 0 && moves(o.followProxy)) join(int32_t(i), int32_t(n) + o.followProxy);
    }
    // roots are the smallest members, so an object always leads its group
    groupStart.assign(1, 0);
    groupOf.clear();
    proxyStart.assign(1, 0);
    groupProxies.clear();
    std::vector<int32_t>& number = hits;  // of the group with this root
    number.assign(n + m, -1);
    int groups = 0;
    for (size_t i = 0; i < n; ++i) if (find(int32_t(i)) == int32_t(i)) number[i] = groups++;
    groupStart.assign(size_t(groups) + 1, 0);
    proxyStart.assign(size_t(groups) + 1, 0);
    for (size_t i = 0; i < n + m; ++i) {
        const int32_t g = number[size_t(find(int32_t(i)))];
        if (g >= 0) ++(i < n ? groupStart : proxyStart)[size_t(g) + 1];
    }
    for (size_t g = 0; g < size_t(groups); ++g) { groupStart[g + 1] += groupStart[g]; proxyStart[g + 1] += proxyStart[g]; }
    groupOf.resize(n);
    groupProxies.resize(m);
    for (size_t i = n + m; i-- > 0;) {
        const int32_t g = number[size_t(find(int32_t(i)))];
        if (g < 0) continue;
        auto& start = i < n ? groupStart : proxyStart;
        auto& items = i < n ? groupOf : groupProxies;
        items[size_t(--start[size_t(g) + 1])] = i < n ? active[i] : int32_t(i - n);
    }
    // start[g + 1] is now where group g begins
    for (size_t g = 0; g < size_t(groups); ++g) { groupStart[g] = groupStart[g + 1]; proxyStart[g] = proxyStart[g + 1]; }
    int total = 0, held = 0;
    for (size_t i = 0; i < n + m; ++i) if (number[size_t(find(int32_t(i)))] >= 0) ++(i < n ? total : held);
    groupStart[size_t(groups)] = total;
    proxyStart[size_t(groups)] = held;
}

// ---------------------------------------------------------------- pins

namespace {

void beginPins(Object& o, const Step& s, float h, float share) {
    for (Pin& p : o.pins) {
        const size_t i = size_t(p.particle);
        if (p.proxy >= 0) {  // a pin on a body is a bound particle, see takeLoads
            const Proxy& b = (*s.proxies)[size_t(p.proxy)];
            p.now = between(o.origin, b.x) + mul(b.R, p.local);
            continue;
        }
        p.now = lerp(p.from, p.to, share);
        // Lines report their pull themselves. The other forces show in how far the point gives way:
        // a little, about 0.02 mm.
        const float pull = maxf(length(p.force), 10.0f / maxf(o.w[i], 1e-20f));
        o.ws[i] = maxf(minf(0.1f * o.w[i], 2e-5f / (h * h * pull)), o.chains.empty() ? 0.0f : 1e-4f * o.w[i]);
        p.push = {};
        setAt(o, p.particle, p.now);
    }
}

void endPins(Object& o, float h) {
    for (Pin& p : o.pins) {
        if (p.proxy >= 0) continue;
        const size_t i = size_t(p.particle);
        const float m = o.w[i] > 0 ? 1.0f / o.w[i] : 0.0f;
        // what pulls, and what the particle itself would have done if it were free
        p.sum = (p.push + (before(o, p.particle) + speed(o, p.particle) * h - p.now) * m) * (1.0f / h);
        p.total += p.sum;
    }
}

// Where the strands want to be, and their roots.
void moveRoots(Object& o, const Step& s, const Runner& run) {
    if (o.kind != SoftKind::Strands) return;
    if (o.followProxy >= 0) {
        using namespace simd;
        const Proxy& b = (*s.proxies)[size_t(o.followProxy)];
        const Vec3 X = between(o.origin, b.x);
        const V3x4 P = splat3(X.x, X.y, X.z), cx = splat3(b.R.cx.x, b.R.cx.y, b.R.cx.z), cy = splat3(b.R.cy.x, b.R.cy.y, b.R.cy.z), cz = splat3(b.R.cz.x, b.R.cz.y, b.R.cz.z);
        run.chunks((o.n + 3) & ~3, 1024, [&](int, int from, int to, int) {
            for (size_t i = size_t(from); i < size_t(to); i += 4) {
                const V3x4 g = P + cx * load(&o.tx[i]) + cy * load(&o.ty[i]) + cz * load(&o.tz[i]);
                store(&o.gx[i], g.x); store(&o.gy[i], g.y); store(&o.gz[i], g.z);
            }
        });
        o.rootTurn = b.q * o.followTurn;
    }
    for (size_t i = 0; i < size_t(o.n); i += size_t(4 * o.points)) for (size_t l = i; l < i + 4; ++l) { o.x[l] = o.gx[l]; o.y[l] = o.gy[l]; o.z[l] = o.gz[l]; }
}

// Twist runs along a rope much faster than anything else, so it is the same everywhere: one spring
// between the two ends, measured against a frame carried along the curve without turning.
void solveTwist(Object& o, const Step& s) {
    if (!(o.twistStiffness > 0) || o.torn) return;
    Pin *a = pinOf(o, 0), *b = pinOf(o, o.n - 1);
    if (!a || !b) { o.twistHolders[0] = -2; o.twist = 0; return; }
    Proxy* A = a->proxy >= 0 ? &(*s.proxies)[size_t(a->proxy)] : nullptr;
    Proxy* B = b->proxy >= 0 ? &(*s.proxies)[size_t(b->proxy)] : nullptr;
    const Mat3 RA = A ? A->R : Mat3{}, RB = B ? B->R : Mat3{};
    Vec3 t = normalize(soft::at(o, 1) - soft::at(o, 0));
    const Vec3 first = t;
    const bool known = o.twistHolders[0] == a->body && o.twistHolders[1] == b->body;
    Vec3 u, side;
    if (known) { u = mul(RA, o.twistA); u = normalize(u - t * dot(u, t)); }
    if (!known || lengthSq(u) == 0) basis(t, u, side);
    const Vec3 mark = u;
    for (int i = 1; i + 1 < o.n; ++i) {
        const Vec3 e = normalize(soft::at(o, i + 1) - soft::at(o, i)), c = cross(t, e);
        const float k = 1 + dot(t, e);
        if (k > 1e-4f) u += cross(c, u) + cross(c, cross(c, u)) * (1 / k);
        t = e;
    }
    u = normalize(u - t * dot(u, t));
    if (!known) {
        o.twistA = tmul(RA, mark);
        o.twistB = tmul(RB, u);
        o.twistHolders[0] = a->body;
        o.twistHolders[1] = b->body;
        o.twist = 0;
        return;
    }
    Vec3 v = mul(RB, o.twistB);
    v = normalize(v - t * dot(v, t));
    const float angle = det::atan2(dot(cross(u, v), t), dot(u, v)), turn = 6.2831853f;
    o.twist = angle + turn * std::floor((o.twist - angle) / turn + 0.5f);
    float give = 0, rate = 0;
    if (A && A->dynamic) give += dot(first, mul(A->invIw, first));
    if (B && B->dynamic) give += dot(t, mul(B->invIw, t));
    if (A) rate -= dot(A->w, first);
    if (B) rate += dot(B->w, t);
    const float torque = -o.twistStiffness * (o.twist + o.dt * rate) / (1 + o.dt * o.dt * o.twistStiffness * give);
    if (A) push(*A, {}, first * (-torque * o.dt), 0);
    if (B) push(*B, {}, t * (torque * o.dt), 0);
}

}  // namespace

// ---------------------------------------------------------------- the sub-steps of one group

// Rows and columns of a sheet are solved one after the other; how well they agree depends on how much
// heavier the load is than the sheet. Measured: right at 4 sub-steps up to 6 times, then with the root of
// it. Only bodies the sheet really carries count, not the crate it lies on.
static float strainOf(const Object& o, const std::vector<Proxy>& proxies, float h, float before) {
    float own = 0, force = 0, load = 0;
    int32_t last = -1;
    const auto add = [&](int32_t proxy, float N) {
        const Proxy& b = proxies[size_t(proxy)];
        if (!b.dynamic || !(b.invMass > 0)) return;
        force += N;
        if (proxy != last) load = maxf(load, 1.0f / b.invMass);
        last = proxy;
    };
    for (const Loaded& l : o.loaded) add(l.proxy, l.part / h);
    for (const Pin& p : o.pins) if (p.proxy >= 0) add(p.proxy, length(p.force));
    float want = 1;
    if (load > 0) {
        for (int i = 0; i < o.n; ++i) if (o.w[size_t(i)] > 0) own += 1.0f / o.w[size_t(i)];
        if (force > 30.0f * own) want = std::sqrt(load / maxf(6.0f * own, 1e-6f));
    }
    return maxf(minf(want, 64.0f), maxf(1.0f, before - 0.02f));
}

// See Proxy::real. most, turn: the greatest inverse mass and inertia it may have.
static void heavier(Proxy& b, float most, float turn) {
    const auto limit = [](float& inv, float& real, float to) { if (inv > to) { real *= to / inv; inv = to; } };
    limit(b.invMass, b.real, most);
    limit(b.invI.x, b.realTurn.x, turn); limit(b.invI.y, b.realTurn.y, turn); limit(b.invI.z, b.realTurn.z, turn);
}

constexpr int kLook = 4;  // sub-steps
constexpr int kTries = 6;  // friction of a rope that slides under tension; three are enough most of the time

// The same for turning: a stick is pushed at its radius of gyration and at the thickness of the cloth beyond it.
static float turnLimit(const Proxy& b, float most, float thickness) {
    const float inv = maxf(b.invI.x, maxf(b.invI.y, b.invI.z)), arm = thickness + (inv > 0 && b.invMass > 0 ? std::sqrt(b.invMass / inv) : 0.0f);
    return arm > 1e-6f ? most / (arm * arm) : 1e30f;
}

void SoftWorld::Data::solveGroup(const Step& s, int g, const Runner& run) {
    const int first = groupStart[size_t(g)], last = groupStart[size_t(g) + 1];
    int n = 1;
    for (int k = first; k < last; ++k) n = std::max(n, objects[size_t(groupOf[size_t(k)])].steps);
    bool meet = false, tangled = false;
    for (int k = first; k < last; ++k) {
        Object& o = objects[size_t(groupOf[size_t(k)])];
        if (o.company.empty()) { o.meetings.clear(); continue; }
        findMeetings(o, groupOf[size_t(k)], s, o.dt);
        meet = meet || !o.meetings.empty();
        tangled = tangled || tangledWith(o, groupOf[size_t(k)], s);
        // a hit must not carry one far into the other before the threads answer
        const int most = o.steps * std::max(1, 2 * s.params->loadSubsteps);
        n = std::max(n, int(minf(std::ceil(2 * o.hit), float(std::min(most, 64)))));
    }
    const float dt = objects[size_t(groupOf[size_t(first)])].dt, h = dt / float(n);
    for (int k = first; k < last; ++k) {
        Object& o = objects[size_t(groupOf[size_t(k)])];
        o.steps = n;
        o.dt = dt;
        findContacts(o, s, run);
        const World::Data& w = *s.world;
        if (o.simple) o.selfPairs.clear(); else findSelf(o, run);
        // the loads go on from the last step, if the bodies are still near
        size_t left = 0;
        for (Loaded l : o.loaded) {
            const size_t i = size_t(l.particle);
            l.proxy = -1;
            for (const ContactRun& r : o.keys) {
                const int32_t shape = r.round >= 0 ? o.near[size_t(r.round)].shape : -1;
                if (w.bodyId(proxies[size_t(r.proxy)].body) == l.body && shape == l.shape) { l.proxy = r.proxy; l.round = r.round; }
            }
            if (l.proxy < 0 || o.held[i] || !(o.w[i] > 0)) continue;
            o.loaded[left++] = l;
            proxies[size_t(l.proxy)].carry(l.part);
        }
        o.loaded.resize(left);
        for (const Loaded& l : o.loaded) {
            Proxy& b = proxies[size_t(l.proxy)];
            const float w = o.w[size_t(l.particle)];
            if (b.dynamic) heavier(b, w / 2, turnLimit(b, w / 2, o.def.thickness));
        }
        for (const ContactRun& r : o.runs) {
            Proxy& b = proxies[size_t(r.proxy)];
            if (!b.dynamic) continue;
            float w = 1e30f;
            for (int i = r.first; i < r.first + r.count; ++i) for (int32_t p : o.blocks[size_t(i)].p) if (o.w[size_t(p)] > 0) w = minf(w, o.w[size_t(p)]);
            heavier(b, w / 2, turnLimit(b, w / 2, o.def.thickness));
        }
        for (const PointContact& c : o.points3) {
            Proxy& b = proxies[size_t(c.proxy)];
            const float w = minf(o.w[size_t(c.p[0])], minf(o.w[size_t(c.p[1])], o.w[size_t(c.p[2])]));
            if (b.dynamic && w > 0) heavier(b, w / 2, turnLimit(b, w / 2, o.def.thickness));
        }
        for (Pin& p : o.pins) {
            p.sum = p.force * (dt / float(n));
            p.total = {};
            if (p.proxy < 0) continue;
            Proxy& b = proxies[size_t(p.proxy)];
            b.carry(length(p.sum));
            const float w = o.w[size_t(p.particle)];
            if (!b.dynamic || !(w > 0)) continue;
            const Vec3 r = p.fresh ? tmul(b.R, soft::at(o, p.particle) - between(o.origin, b.x)) : p.local;
            heavier(b, w / 2, w / maxf(lengthSq(r), 1e-12f));
        }
        for (ChainSet& c : o.chains) std::fill(c.pull.begin(), c.pull.end(), 0.0f);
        for (Object& c : o.coarse) for (ChainSet& q : c.chains) std::fill(q.pull.begin(), q.pull.end(), 0.0f);
        solveTwist(o, s);
        if (o.flutter > 0) feelGusts(o, s);
    }
    // What presses each other is calmed down together and alike, or one goes on pushing while the other holds still.
    float calm = 1;
    for (int k = first; k < last; ++k) {
        Object& o = objects[size_t(groupOf[size_t(k)])];
        o.tangled = tangled && o.together;
        if (o.together) calm = minf(calm, !o.restless && o.still >= s.params->timeToSleep ? 0.9f : o.settle);
    }
    for (int k = first; k < last; ++k) { Object& o = objects[size_t(groupOf[size_t(k)])]; o.ease = o.together ? calm : o.settle; }
    int looked = 0;  // when they looked around for each other
    bool wild = false;
    for (int k = first; k < last; ++k) { const Object& o = objects[size_t(groupOf[size_t(k)])]; wild = wild || (!o.company.empty() && o.hit > 0.5f); }
    for (int sub = 0; sub < n; ++sub) {
        if (wild && n > kLook && sub > 0 && sub % kLook == 0) {  // something is fast: threads that snap back change their way within the step
            looked = sub;
            meet = false;
            for (int k = first; k < last; ++k) {
                Object& o = objects[size_t(groupOf[size_t(k)])];
                if (!o.company.empty()) findMeetings(o, groupOf[size_t(k)], s, h * float(std::min(kLook, n - sub)));
                meet = meet || !o.meetings.empty();
            }
        }
        for (int k = proxyStart[size_t(g)]; k < proxyStart[size_t(g) + 1]; ++k) {
            Proxy& b = proxies[size_t(groupProxies[size_t(k)])];
            if (b.asleep) continue;
            if (!finite(b.v) || !finite(b.w)) {  // from something that broke: this step does nothing to it
                const Body& body = s.world->bodies[size_t(b.body)];
                b.x = body.x; b.q = body.q; b.v = body.v; b.w = body.w; b.J = b.L = b.dJ = b.dL = {}; b.ahead = b.whirl = {};
            }
            b.v += b.a * h;
            b.x = moved(b.x, b.v * h);
            b.q = integrate(b.q, b.w * h);
            b.R = toMat3(b.q);
            if (b.dynamic) b.invIw = spinResponse(b);
            if (tangled && calm > 0 && b.dynamic && lengthSq(b.v) < 0.01f) {
                // the trembling threads under a ball that lies on a tangle keep it spinning on the spot
                const Vec3 spin = tmul(b.R, b.w);
                push(b, {}, mul(b.R, Vec3{b.invI.x > 0 ? spin.x / b.invI.x : 0, b.invI.y > 0 ? spin.y / b.invI.y : 0, b.invI.z > 0 ? spin.z / b.invI.z : 0}) * -calm, h);
            }
            b.load = b.loadNext;
            b.loads = b.loadsNext;
            b.loadNext = 0;
            b.loadsNext = 0;
        }
        const auto open = [&](Object& o) {
            if (o.ease > 0 && o.together) slowDown(o, run);
            if (o.flutter > 0 && s.params->airDensity > 0) { if (sub > 0) updateNormals(o, run); airOn(o, s, h); }
            moveFree(o, s, h, run);
            moveRoots(o, s, run);
            beginPins(o, s, h, float(sub + 1) / float(n));
            o.solved = slides(o, s);
            for (int k = 0; o.solved && k < kTries; ++k) {
                if (k == 0) keepTrial(o, s); else undoTrial(o, s);
                takeLoads(o, s, h);
                solveInside(o, s, h, run, nodes, (sub & 1) != 0);
                if (matchFriction(o, s, h)) break;
            }
            if (!o.solved) takeLoads(o, s, h);
        };
        const auto solve = [&](Object& o) {
            if (!o.solved) solveInside(o, s, h, run, nodes, (sub & 1) != 0);
            passLoads(o, s, h);
            endPins(o, h);
            if (!o.selfPairs.empty()) solveSelf(o, h);
            if (o.ease > 0 && !o.together) settleDown(o, run);  // before the contacts: they always get their way
        };
        const auto each = [&](auto&& f) { for (int k = first; k < last; ++k) f(objects[size_t(groupOf[size_t(k)])]); };
        if (!meet) each([&](Object& o) { open(o); solve(o); solveContacts(o, s, h, sub, run); });
        else {
            each([&](Object& o) { open(o); solve(o); });
            each([&](Object& o) { solveMeetings(o, s, h, sub, sub - looked); });
            each([&](Object& o) { solveContacts(o, s, h, sub, run); });
            if (calm > 0) each([&](Object& o) { if (o.together) settleDown(o, run); });
        }
        for (int k = first; k < last; ++k) finishVelocities(objects[size_t(groupOf[size_t(k)])], s, h, run);
    }
    for (int k = first; k < last; ++k) {
        Object& o = objects[size_t(groupOf[size_t(k)])];
        for (Pin& p : o.pins) p.force = p.total * (1.0f / dt);
        for (const Pin& p : o.pins) o.ws[size_t(p.particle)] = 0;
        updateNormals(o, run);
        flow(o, dt);
        if (o.innerDamping > 0) dampInside(o, dt);
        if (o.edgeStrength < 1e29f) breakEdges(o, dt, s.params->maxTearsPerStep);
        // The threads give way to another soft thing only in the next sub-step: a push must stay a small part
        // of the thickness. It grows with the square of the sub-step.
        o.crowd = maxf(minf(std::sqrt(o.jolt * 20) * float(n) / float(std::max(1, s.params->substeps)), 64.0f), maxf(1.0f, o.crowd - 0.02f));
        o.jolt = 0;
        if (o.kind == SoftKind::Cloth) o.strain = strainOf(o, proxies, h, o.strain);
        // how far from where it was when the watch started
        F4 far = simd::zero(), all = far;
        for (size_t i = 0; i < size_t(o.n); i += 4) {
            const F4 x = simd::load(&o.x[i]) - simd::load(&o.sx[i]), y = simd::load(&o.y[i]) - simd::load(&o.sy[i]), z = simd::load(&o.z[i]) - simd::load(&o.sz[i]);
            const F4 d2 = x * x + y * y + z * z;
            far = max(far, d2);
            all += d2;
        }
        o.spread = (simd::lane(all, 0) + simd::lane(all, 1) + simd::lane(all, 2) + simd::lane(all, 3)) / float(o.n);
        o.moved = maxf(maxf(simd::lane(far, 0), simd::lane(far, 1)), maxf(simd::lane(far, 2), simd::lane(far, 3)));
    }
}

// ---------------------------------------------------------------- after them

static Vec3 turnOf(Quat q) {  // rad
    if (q.w < 0) q = {-q.x, -q.y, -q.z, -q.w};
    const Vec3 a{q.x, q.y, q.z};
    const float s = length(a);
    return a * (s > 1e-3f ? 2 * det::atan2(s, q.w) / s : 2.0f);
}

void SoftWorld::Data::afterwards(World& world, const SoftParams& p, float dt) {
    World::Data& w = world.data();
    const float g = length(world.params.gravity);
    const float n = float(std::max(1, world.params.substeps)), late = 2 * n / (n + 1);
    memoryNext.clear();
    for (const Proxy& b : proxies) {
        if (size_t(b.body) < proxyOf.size()) proxyOf[size_t(b.body)] = -1;
        if (size_t(b.body) < drivenOf.size()) drivenOf[size_t(b.body)] = -1;
        if (!b.dynamic && !b.asleep) continue;
        Body& body = w.bodies[size_t(b.body)];
        // The World raises the speed in equal parts and moves the body meanwhile, here a rope may have caught it early
        // or late in the step. The force is the one that brings it to the same place, or the rope would be slack or
        // jerk at the start of the next step; the speed it has here beyond that waits for the next step.
        const Vec3 i = body.invI;
        const bool stick = maxf(i.x, maxf(i.y, i.z)) > 50 * minf(i.x, minf(i.y, i.z));
        Vec3 ahead, whirl;
        if (b.dynamic) {
            const Vec3 v = between(body.x, b.x) * (1.0f / dt), t = turnOf(b.q * conj(body.q)) * (1.0f / dt);
            ahead = times(b.v - (body.v + (v - body.v) * late), b.open);
            whirl = b.w - (stick ? t : body.w + (t - body.w) * late);
        }
        const Vec3 dv = b.ahead - ahead, dw = b.whirl - whirl, turned = tmul(b.R, dw);
        const Vec3 F = (b.J * b.real + dv * (body.invMass > 0 ? 1.0f / body.invMass : 0.0f)) * (1.0f / dt);
        const Vec3 L = soft::times(tmul(b.R, b.L), b.realTurn) + Vec3{body.invI.x > 0 ? turned.x / body.invI.x : 0, body.invI.y > 0 ? turned.y / body.invI.y : 0, body.invI.z > 0 ? turned.z / body.invI.z : 0};
        const Vec3 T = mul(b.R, L) * (1.0f / dt);
        const Vec3 pull = b.J * (b.invMass / dt) + dv * (1.0f / dt), spin = (mul(b.invIw, b.L) + dw) * (1.0f / dt);  // m/s^2, 1/s^2
        const bool strong = length(pull) > 0.05f * g + 0.05f || length(spin) > 1.0f;
        if (!finite(F) || !finite(T)) continue;
        const int id = w.bodyId(b.body);
        if (strong) {
            world.applyForce(id, F);
            // A torque that stays while a stick turns ends up along its thin axis, about which nearly nothing holds it:
            // sticks and light bodies get their new spin at once.
            if (stick) world.setAngularVelocity(id, b.w - whirl);
            else world.applyTorque(id, T);
        } else if (b.dynamic) {  // the touch of a light cloth does not keep a body from falling asleep
            body.force += F;
            body.torque += T;
        }
        if (b.dynamic) memoryNext.push_back({id, body.v, times(pull, b.open) * dt, ahead, whirl});
    }
    std::sort(memoryNext.begin(), memoryNext.end(), [](const BodyMemory& a, const BodyMemory& b) { return a.body < b.body; });
    // what left everything soft gets the rest of its speed
    for (size_t i = 0, k = 0; i < memory.size(); ++i) {
        const BodyMemory& m = memory[i];
        while (k < memoryNext.size() && memoryNext[k].body < m.body) ++k;
        if ((k < memoryNext.size() && memoryNext[k].body == m.body) || !(lengthSq(m.ahead) > 0) || !w.valid(m.body)) continue;
        const Body& body = w.bodies[size_t(slotOf(m.body))];
        if (body.awake >= 0 && body.invMass > 0) world.applyForce(m.body, m.ahead * (1.0f / (body.invMass * dt)));
    }
    memory.swap(memoryNext);

    tears.clear();
    for (int32_t k : active) if (Object& o = objects[size_t(k)]; o.broken) { stopThere(o); stats.stopped = ++stopped; }
    for (int32_t k : active) {
        Object& o = objects[size_t(k)];
        for (SoftTear t : o.tears) { t.object = idOf(o); tears.push_back(t); }
        for (size_t i = o.pins.size(); i-- > 0;) {
            const float f = length(o.pins[i].force);
            if (!(f > o.pins[i].strength)) continue;
            tears.push_back({idOf(o), o.pins[i].particle, -1, f});
            release(o, i);
        }
        o.ready = false;
        // Three cases at the end of a watch: nothing moved, it sleeps; little moved, it is calmed
        // down; it is under way, nothing happens.
        const float reach = p.sleepDistance * p.sleepDistance;
        const bool may = p.enableSleep && world.params.enableSleep && o.def.allowSleep, under = !(o.spread <= (o.tangled ? kStuck * kStuck : kCalm * kCalm) * reach);
        o.still += o.dt;
        // a tangle has points that never rest: when it has been calmed as far as it goes, its mean motion decides
        o.restless = o.restless || !(o.tangled && o.settle >= 0.9f ? o.spread <= kCalm * kCalm * reach : o.moved <= reach);
        if (under || !may || (o.restless && o.still >= p.timeToSleep)) {
            bool light = may && !under;
            if (!o.tangled) for (const Loaded& l : o.loaded) light = light && w.bodies[size_t(proxies[size_t(l.proxy)].body)].type == BodyType::Static;
            for (const Pin& i : o.pins) light = light && i.body < 0;
            o.settle = light && o.follow < 0 ? minf(o.settle + 0.15f, 0.9f) : kPatience;
            o.sx = o.x; o.sy = o.y; o.sz = o.z;
            o.still = 0;
            o.restless = false;
            continue;
        }
        o.ready = !o.restless && o.still >= p.timeToSleep;
    }
    // Soft things that press each other wake up and fall asleep together.
    bonds.clear();
    for (int32_t k : active) for (const int32_t other : objects[size_t(k)].felt) {
        if (!(objects[size_t(other)].def.quality * p.quality > 0)) continue;  // frozen: part of the scenery
        if (!objects[size_t(other)].awake) { wakeUp(objects[size_t(other)]); objects[size_t(k)].ready = false; }
        bonds.push_back({k, other});
    }
    for (bool again = !bonds.empty(); again;) {
        again = false;
        for (const Pair& b : bonds) {
            Object &x = objects[size_t(b.a)], &y = objects[size_t(b.b)];
            const bool both = x.ready && y.ready;
            again = again || (!both && (x.ready || y.ready));
            if (!both) x.ready = y.ready = false;
        }
    }
    for (int32_t k : active) {
        Object& o = objects[size_t(k)];
        if (!o.ready) continue;
        // it sleeps together with what lies on it or hangs from it
        o.touching.clear();
        for (const Loaded& l : o.loaded) o.touching.push_back(w.bodyId(proxies[size_t(l.proxy)].body));
        // a light one may just not press in the last sub-step: left awake it would wake the thing again at once
        for (const NearShape& t : o.near) if (const Proxy& b = proxies[size_t(t.proxy)]; b.dynamic && lengthSq(b.J) > 0) o.touching.push_back(w.bodyId(b.body));
        for (const Pin& i : o.pins) if (i.body >= 0) o.touching.push_back(i.body);
        if (o.follow >= 0) o.touching.push_back(o.follow);
        // and it wakes when the shelf it lies on, or the pole it hangs on, is taken away
        o.lying.clear();
        const auto lies = [&](int32_t b) {
            if (b < 0 || !w.valid(b) || w.bodies[size_t(slotOf(b))].type != BodyType::Static) return;
            for (const Still& t : o.lying) if (t.body == b) return;
            o.lying.push_back({b, w.bodies[size_t(slotOf(b))].x, w.bodies[size_t(slotOf(b))].q});
        };
        for (const NearShape& t : o.near) lies(w.bodyId(proxies[size_t(t.proxy)].body));
        for (const Pin& i : o.pins) lies(i.body);
        lies(o.follow);
        std::sort(o.touching.begin(), o.touching.end());
        o.touching.erase(std::unique(o.touching.begin(), o.touching.end()), o.touching.end());
        o.touching.erase(std::remove_if(o.touching.begin(), o.touching.end(), [&](int32_t b) { return b < 0 || w.bodies[size_t(slotOf(b))].type == BodyType::Static; }), o.touching.end());  // the ground plane has no id
        bool calm = true;
        for (int32_t b : o.touching) {
            const Body& x = w.bodies[size_t(slotOf(b))];
            calm = calm && x.allowSleep && length(x.v) < 2 * world.params.sleepLinear + g * dt && length(x.w) < 2 * world.params.sleepAngular + 0.05f;
            if (x.type == BodyType::Kinematic) calm = calm && lengthSq(x.v) + lengthSq(x.w) == 0;
        }
        if (calm) for (int32_t b : o.touching) { world.sleep(b); calm = calm && w.bodies[size_t(slotOf(b))].awake < 0; }
        if (!calm) { o.touching.clear(); continue; }
        for (const Pair& b : bonds) if (b.a == k || b.b == k) o.leaning.push_back(idOf(objects[size_t(b.a == k ? b.b : b.a)]));
        o.awake = false;
        o.way = 0;
        for (AVec<float>* a : {&o.vx, &o.vy, &o.vz}) std::fill(a->begin(), a->end(), 0.0f);
        o.box = boxAt(o);
    }
}

void SoftWorld::Data::advance(World& world, const SoftParams& p, float dt) {
    using Clock = std::chrono::steady_clock;
    if (!(dt > 0) || !std::isfinite(dt)) return;
    dt = minf(dt, 1);  // as the world does
    auto ms = [](Clock::time_point a, Clock::time_point b) { return std::chrono::duration<float, std::milli>(b - a).count(); };
    const auto t0 = Clock::now();
    stats = {};
    stats.stopped = stopped;
    tears.clear();
    // In a step of microseconds a correction of a hair is a speed of 1000 m/s: they are put together.
    owed += dt;
    if (owed < 5e-4f) return;
    dt = owed;
    owed = 0;
    world.data().syncGround();
    proxies.clear();
    prepare(world, p, dt);
    findCompany(dt);
    broadphase(world, p, dt);
    const auto t1 = Clock::now();

    const int workers = jobs ? jobs->threads() : 1;
    size_t longest = 0;
    for (int32_t k : active) for (const ChainSet& c : objects[size_t(k)].chains) for (const ChainGroup& g : c.groups) longest = std::max(longest, size_t(g.points));
    if (int(nodes.size()) < workers) nodes.resize(size_t(workers));
    for (LineScratch& v : nodes) if (v.node.size() < longest) { v.node.resize(longest); v.bay.resize(baySize(int(longest))); }
    if (p.gusts > 0) {
        drift = {drift.x + double(p.wind.x) * double(dt), drift.y + double(p.wind.y) * double(dt), drift.z + double(p.wind.z) * double(dt)};
        blown += double(length(p.wind)) * double(dt);
    }
    const Step s{&proxies, &objects, &world.data(), &p, world.params.gravity, drift, blown};
    const int groups = int(groupStart.size()) - 1;
    // Small groups run side by side, a big one gets all threads for itself.
    constexpr int kBig = 1500;
    auto weight = [&](int g) { int n = 0; for (int k = groupStart[size_t(g)]; k < groupStart[size_t(g) + 1]; ++k) n += objects[size_t(groupOf[size_t(k)])].n; return n; };
    if (workers > 1) {
        jobs->chunks(groups, 1, [&](int, int b, int, int worker) { if (weight(b) < kBig) solveGroup(s, b, Runner{nullptr, worker}); });
        for (int g = 0; g < groups; ++g) if (weight(g) >= kBig) solveGroup(s, g, Runner{jobs, 0});
    } else for (int g = 0; g < groups; ++g) solveGroup(s, g, Runner{});
    const auto t2 = Clock::now();

    for (int32_t k : active) {
        const Object& o = objects[size_t(k)];
        ++stats.stepped;
        stats.particles += o.n;
        stats.contacts += o.contactCount + int(o.meetings.size());
        stats.selfPairs += int(o.selfPairs.size());
        stats.substeps = std::max(stats.substeps, o.steps);
    }
    afterwards(world, p, dt);
    ++steps;
    stats.groups = groups;
    for (const Object& o : objects) { stats.objects += o.alive; stats.awake += o.alive && o.awake; }
    const auto t3 = Clock::now();
    stats.msFind = ms(t0, t1);
    stats.msSolve = ms(t1, t2);
    stats.msFinish = ms(t2, t3);
    stats.msTotal = ms(t0, t3);
}

// ---------------------------------------------------------------- SoftWorld

SoftWorld::SoftWorld() : d_(std::make_unique<Data>()) {}
SoftWorld::~SoftWorld() = default;
SoftWorld::SoftWorld(const SoftWorld& o) : params(o.params), d_(std::make_unique<Data>(*o.d_)) {}
SoftWorld& SoftWorld::operator=(const SoftWorld& o) { if (this != &o) { params = o.params; d_ = std::make_unique<Data>(*o.d_); } return *this; }
SoftWorld::SoftWorld(SoftWorld&& o) noexcept = default;
SoftWorld& SoftWorld::operator=(SoftWorld&& o) noexcept = default;

void SoftWorld::setJobs(Jobs* jobs) { d_->jobs = jobs; }
void SoftWorld::advance(World& world, float dt) {
    // a wind of nan would keep everything awake for ever, one of 1e30 m/s ends in nan
    const SoftParams usual;
    const auto clean = [](float& v, float other, float lo, float hi) { v = clampf(std::isfinite(v) ? v : other, lo, hi); };
    clean(params.quality, usual.quality, 0, 1); clean(params.airDensity, usual.airDensity, 0, 1e4f); clean(params.pushout, usual.pushout, 0, 1000);
    clean(params.maxSpeed, usual.maxSpeed, 0.01f, 1e4f); clean(params.sleepDistance, usual.sleepDistance, 0, 10); clean(params.timeToSleep, usual.timeToSleep, 0, 1e6f);
    for (float* v : {&params.wind.x, &params.wind.y, &params.wind.z}) *v = std::isfinite(*v) ? clampf(*v, -1000, 1000) : 0.0f;
    d_->advance(world, params, dt);
}
void SoftWorld::step(World& world, float dt) { advance(world, dt); world.step(dt); }

// ---------------------------------------------------------------- making

namespace {
bool good(float v) { return v > 0 && std::isfinite(v); }
Vec3 slow(Vec3 v) { return {clampf(v.x, -1e6f, 1e6f), clampf(v.y, -1e6f, 1e6f), clampf(v.z, -1e6f, 1e6f)}; }  // m/s: its square fits a float
bool good(const DVec3& p) { return std::fabs(p.x) < 1e12 && std::fabs(p.y) < 1e12 && std::fabs(p.z) < 1e12; }  // squares of distances fit a float
bool good(Quat q) { return std::isfinite(q.x) && std::isfinite(q.y) && std::isfinite(q.z) && std::isfinite(q.w) && q.x * q.x + q.y * q.y + q.z * q.z + q.w * q.w > 1e-12f && q.x * q.x + q.y * q.y + q.z * q.z + q.w * q.w < 1e30f; }
bool good(const SoftDef& d) {
    return d.thickness >= 0 && std::isfinite(d.thickness) && d.friction >= 0 && d.damping >= 0 && d.stretchDamping >= 0 && std::isfinite(d.stretchDamping) && std::isfinite(d.damping) && std::isfinite(d.gravityScale) && std::isfinite(d.drag) && std::isfinite(d.lift);
}
bool good(const Vec3* v, int n, const uint32_t* t, int count) {
    if (!v || !t || n < 3 || count < 1 || n > 4000000 || count > 8000000) return false;
    for (int i = 0; i < n; ++i) if (!finite(v[i])) return false;
    for (int i = 0; i < count; ++i) {
        const uint32_t a = t[3 * i], b = t[3 * i + 1], c = t[3 * i + 2];
        if (a >= uint32_t(n) || b >= uint32_t(n) || c >= uint32_t(n) || a == b || b == c || a == c) return false;
    }
    return true;
}
}  // namespace

int SoftWorld::Data::place(Object&& o, const DVec3& position, Quat rotation) {
    const Quat q = normalize(rotation);
    // float positions: 100 km from its middle a vertex already moves in steps of a centimetre
    for (int i = 0; i < o.n; ++i) if (!(lengthSq(soft::at(o, i)) < 1e10f)) return -1;
    o.origin = position;
    o.restAt.resize(size_t(o.n));
    for (int i = 0; i < o.n; ++i) { o.restAt[size_t(i)] = soft::at(o, i); setAt(o, i, rotate(q, soft::at(o, i))); }
    if (o.kind == SoftKind::Strands) { o.gx = o.tx = o.x; o.gy = o.ty = o.y; o.gz = o.tz = o.z; }
    o.rootTurn = q;
    for (int i = 0; i < o.n; ++i) if (o.w[size_t(i)] > 0) {
        o.lightest = maxf(o.lightest, o.w[size_t(i)]);
        o.mass += 1.0f / o.w[size_t(i)];
    }
    if (!(o.mass < 1e12f)) return -1;
    o.px = o.sx = o.x; o.py = o.sy = o.y; o.pz = o.sz = o.z;
    o.alive = true;
    o.box = boxAt(o);
    updateNormals(o, Runner{});
    int slot;
    if (!freeObjects.empty()) { slot = freeObjects.back(); freeObjects.pop_back(); o.gen = objects[size_t(slot)].gen; }
    else { slot = int(objects.size()); if (slot > kSlotMask) return -1; objects.emplace_back(); }
    objects[size_t(slot)] = std::move(o);
    return idOf(objects[size_t(slot)]);
}

ClothDef clothOf(Fabric what) {
    ClothDef d;
    switch (what) {
        case Fabric::Nylon: d.density = 0.12f; d.stretch = 40000; d.compression = 0.4f; d.shear = 400; d.bend = 8e-6f; d.friction = 0.35f; d.flutter = 1; break;
        case Fabric::Canvas: d.density = 0.45f; d.stretch = 80000; d.compression = 0.3f; d.shear = 1500; d.bend = 1.5e-4f; d.friction = 0.6f; d.flutter = 1; break;
        case Fabric::Tarpaulin: d.density = 0.25f; d.stretch = 100000; d.compression = 0.4f; d.shear = 6000; d.bend = 3e-4f; d.friction = 0.35f; d.flutter = 1; break;
        case Fabric::Rubber: d.density = 1.2f; d.stretch = 2500; d.compression = 0.05f; d.shear = 800; d.bend = 2e-4f; d.friction = 0.9f; d.stretchDamping = 0.01f; break;
    }
    return d;
}

int SoftWorld::addCloth(const ClothDef& d, const DVec3& position, Quat rotation, int nx, int ny, float width, float height) {
    if (nx < 2 || ny < 2 || nx > 4096 || ny > 4096 || !good(width) || !good(height) || !good(d.density) || !good(d.stretch) || !good(position) || !good(rotation) || !good(d)) return -1;
    if (width < 1e-4f * float(nx - 1) || height < 1e-4f * float(ny - 1)) return -1;  // finer than floats hold beside something of 1 m
    Object o;
    buildSheet(o, d, nx, ny, width, height);
    return d_->place(std::move(o), position, rotation);
}

int SoftWorld::addClothMesh(const ClothDef& d, const DVec3& position, Quat rotation, const Vec3* v, int n, const uint32_t* t, int count) {
    if (!good(v, n, t, count) || !good(d.density) || !good(d.stretch) || !good(position) || !good(rotation) || !good(d)) return -1;
    Object o;
    buildSurface(o, d, v, n, t, count);
    return d_->place(std::move(o), position, rotation);
}

int SoftWorld::addRope(const RopeDef& d, const DVec3* p, int n) {
    if (!p || n < 2 || n > 1000000 || !good(d.thickness) || !good(d.density) || !good(d.stretch) || !good(d)) return -1;
    std::vector<Vec3> pts;
    for (int i = 0; i < n; ++i) {
        if (!good(p[i])) return -1;
        pts.push_back(between(p[0], p[i]));
        if (i > 0 && !(lengthSq(pts[size_t(i)] - pts[size_t(i) - 1]) > 2.5e-7f)) return -1;
    }
    Object o;
    buildRope(o, d, pts);
    return d_->place(std::move(o), p[0], {});
}

int SoftWorld::addRope(const RopeDef& d, const DVec3& a, const DVec3& b, int segments, float length) {
    if (segments < 1 || segments > 1000000 || !good(a) || !good(b)) return -1;
    const Vec3 ab = between(a, b);
    const float straight = dim3::length(ab), want = length < 0 ? straight : length;
    if (!(want > 0) || !std::isfinite(want)) return -1;
    std::vector<DVec3> p;
    // A parabola of the right length, cut into pieces of equal length. Vertical ropes get a zigzag
    // instead, folded in the plane across the line.
    float sag = 0;
    Vec3 down{0, -1, 0};
    if (straight > 1e-6f && std::fabs(ab.y) > 0.95f * straight) down = {1, 0, 0};
    if (want > straight * 1.0001f) {
        auto run = [&](float s) {
            float l = 0;
            Vec3 last;
            for (int i = 1; i <= 256; ++i) { const float t = float(i) / 256; const Vec3 q = ab * t + down * (4 * s * t * (1 - t)); l += dim3::length(q - last); last = q; }
            return l;
        };
        float lo = 0, hi = want;
        for (int i = 0; i < 40; ++i) { sag = 0.5f * (lo + hi); if (run(sag) < want) lo = sag; else hi = sag; }
    }
    p.push_back(a);
    const float piece = want / float(segments);
    float t = 0;
    Vec3 at;
    auto curve = [&](float u) { return ab * u + down * (4 * sag * u * (1 - u)); };
    for (int i = 1; i <= segments; ++i) {
        if (sag == 0) at = ab * (float(i) / float(segments));
        else {
            float lo = t, hi = 1;
            for (int k = 0; k < 30; ++k) { const float m = 0.5f * (lo + hi); if (dim3::length(curve(m) - at) < piece) lo = m; else hi = m; }
            t = hi;
            Vec3 dir = curve(t) - at;
            if (dim3::length(dir) < 1e-6f * piece) dir = down;
            at += normalize(dir) * piece;
        }
        p.push_back(moved(a, at));
    }
    if (length < 0 || sag == 0) p.back() = b;
    return addRope(d, p.data(), int(p.size()));
}

int SoftWorld::addStrands(const StrandsDef& d, const DVec3& position, Quat rotation, const Vec3* roots, const Vec3* along, int count, int body) {
    if (!roots || !along || count < 1 || count > 200000 || d.points < 2 || d.points > 64 || !good(d.radius) || !good(d.density) || !(d.rootHertz >= 0) || !(d.tipHertz >= 0) || !good(position) || !good(rotation) || !good(d)) return -1;
    for (int i = 0; i < count; ++i) if (!finite(roots[i]) || !finite(along[i]) || !(lengthSq(along[i]) > 1e-12f)) return -1;
    Object o;
    buildStrands(o, d, roots, along, count);
    if (body >= 0) { o.follow = body; o.followFresh = true; }
    return d_->place(std::move(o), position, rotation);
}

namespace {
bool good(const SoftBodyDef& d) { return good(static_cast<const SoftDef&>(d)) && good(d.density) && good(d.young) && d.innerDamping >= 0 && d.innerDamping < 1e30f && d.poisson >= 0 && d.poisson < 0.5f && d.yield > 0; }
}  // namespace

int SoftWorld::addSoftBox(const SoftBodyDef& d, const DVec3& position, Quat rotation, Vec3 half, int nx, int ny, int nz) {
    if (!good(d) || !good(half.x) || !good(half.y) || !good(half.z) || nx < 1 || ny < 1 || nz < 1 || nx > 256 || ny > 256 || nz > 256 || !good(position) || !good(rotation)) return -1;
    if (2 * minf(half.x / float(nx), minf(half.y / float(ny), half.z / float(nz))) < 1e-4f) return -1;  // cells this flat turn inside out
    const TetMesh m = boxTets(half, nx, ny, nz);
    Object o;
    buildTets(o, d, m.verts, m.tets);
    return d_->place(std::move(o), position, rotation);
}
int SoftWorld::addSoftHull(const SoftBodyDef& d, const DVec3& position, Quat rotation, const Hull& hull, float cell) {
    if (!good(d) || !good(cell) || hull.verts.size() < 4 || !good(position) || !good(rotation)) return -1;
    const TetMesh m = hullTets(hull, cell);
    if (m.tets.empty()) return -1;
    Object o;
    buildTets(o, d, m.verts, m.tets);
    return d_->place(std::move(o), position, rotation);
}
int SoftWorld::addSoftMesh(const SoftBodyDef& d, const DVec3& position, Quat rotation, const Vec3* v, int n, const uint32_t* t, int count, float cell) {
    if (!good(d) || !good(cell) || !good(v, n, t, count) || !good(position) || !good(rotation)) return -1;
    const TetMesh m = meshTets(v, n, t, count, cell);
    if (m.tets.empty()) return -1;
    Object o;
    buildTets(o, d, m.verts, m.tets);
    return d_->place(std::move(o), position, rotation);
}

// On which side the others were of a thing that is gone, or somewhere else now, says nothing any more.
static void forgetSides(std::vector<Object>& all, int32_t slot) {
    for (Object& o : all) o.meetings.erase(std::remove_if(o.meetings.begin(), o.meetings.end(), [&](const Meeting& m) { return m.points == slot || m.solid == slot; }), o.meetings.end());
}
void SoftWorld::destroy(int id) {
    Object* o = d_->get(id);
    if (!o) return;
    d_->orphans.insert(d_->orphans.end(), o->touching.begin(), o->touching.end());
    forgetSides(d_->objects, slotOf(id));
    const uint32_t gen = o->gen + 1;
    *o = Object{};
    o->gen = gen;
    d_->freeObjects.push_back(slotOf(id));
}
bool SoftWorld::alive(int id) const { return d_->valid(id); }
std::vector<int> SoftWorld::objects() const {
    std::vector<int> out;
    for (const Object& o : d_->objects) if (o.alive) out.push_back(d_->idOf(o));
    return out;
}
int SoftWorld::objectCount() const { return int(d_->objects.size() - d_->freeObjects.size()); }
SoftKind SoftWorld::kind(int id) const { const Object* o = d_->get(id); return o ? o->kind : SoftKind::Cloth; }
uint64_t SoftWorld::userData(int id) const { const Object* o = d_->get(id); return o ? o->def.userData : 0; }

// ---------------------------------------------------------------- pins

void SoftWorld::pin(int id, int vertex, int body) {
    Object* o = d_->get(id);
    if (!o || vertex < 0 || vertex >= o->n || !(o->w[size_t(vertex)] > 0) || (o->kind == SoftKind::Strands && o->ws[size_t(vertex)] == 0)) return;
    Pin* p = pinOf(*o, vertex);
    if (!p) { o->pins.push_back({}); p = &o->pins.back(); p->particle = vertex; }
    p->body = body < 0 ? -1 : body;
    p->fresh = true;
    p->force = {};
    o->held[size_t(vertex)] = int32_t(p - o->pins.data()) + 1;
    o->pinsStale = true;
    wakeUp(*o);
}
void SoftWorld::movePin(int id, int vertex, const DVec3& target) {
    Object* o = d_->get(id);
    Pin* p = o ? pinOf(*o, vertex) : nullptr;
    if (!p || p->body >= 0 || !good(target)) return;
    p->place = target;
    p->fresh = false;
    wakeUp(*o);
}
void SoftWorld::unpin(int id, int vertex) {
    Object* o = d_->get(id);
    if (!o) return;
    for (size_t k = 0; k < o->pins.size(); ++k) if (o->pins[k].particle == vertex) { release(*o, k); wakeUp(*o); return; }
}
bool SoftWorld::pinned(int id, int vertex) const { const Object* o = d_->get(id); return o && vertex >= 0 && vertex < o->n && o->held[size_t(vertex)]; }
void SoftWorld::setPinStrength(int id, int vertex, float force) {
    Object* o = d_->get(id);
    if (Pin* p = o ? pinOf(*o, vertex) : nullptr) if (force > 0) { p->strength = force; wakeUp(*o); }
}
Vec3 SoftWorld::pinForce(int id, int vertex) const {
    Object* o = d_->get(id);
    const Pin* p = o ? pinOf(*o, vertex) : nullptr;
    return p ? p->force : Vec3{};
}

// ---------------------------------------------------------------- state

SoftView SoftWorld::view(int id) const {
    SoftView v;
    const Object* o = d_->get(id);
    if (!o) return v;
    v.x = o->x.data(); v.y = o->y.data(); v.z = o->z.data();
    v.nx = o->nx.data(); v.ny = o->ny.data(); v.nz = o->nz.data();
    v.vertices = o->n;
    v.indices = o->shown.data();
    v.indexCount = int(o->shown.size());
    v.origin = o->origin;
    v.version = o->version;
    return v;
}
void SoftWorld::copyPositions(int id, float* out, int stride) const {
    const Object* o = d_->get(id);
    if (!o || !out) return;
    for (size_t i = 0; i < size_t(o->n); ++i, out += stride) { out[0] = o->x[i]; out[1] = o->y[i]; out[2] = o->z[i]; }
}
DVec3 SoftWorld::vertex(int id, int i) const {
    const Object* o = d_->get(id);
    return o && i >= 0 && i < o->n ? moved(o->origin, soft::at(*o, i)) : DVec3{};
}
Vec3 SoftWorld::velocity(int id, int i) const {
    const Object* o = d_->get(id);
    return o && i >= 0 && i < o->n ? speed(*o, i) : Vec3{};
}
void SoftWorld::setVelocity(int id, Vec3 v) {
    Object* o = d_->get(id);
    if (!o || !finite(v)) return;
    v = slow(v);
    for (int i = 0; i < o->n; ++i) if (o->w[size_t(i)] > 0) setSpeed(*o, i, v);
    wakeUp(*o);
}
void SoftWorld::applyImpulse(int id, int i, Vec3 J) {
    Object* o = d_->get(id);
    if (!o || i < 0 || i >= o->n || !finite(J)) return;
    setSpeed(*o, i, slow(speed(*o, i) + J * o->w[size_t(i)]));
    wakeUp(*o);
}
void SoftWorld::explode(const DVec3& center, float radius, float impulse) {
    if (!good(center) || !good(radius) || !std::isfinite(impulse)) return;
    for (Object& o : d_->objects) {
        if (!o.alive) continue;
        const Vec3 c = between(o.origin, center);
        if (!overlap(grown(boxAt(o), radius), {c, c})) continue;
        const bool line = o.kind == SoftKind::Rope || o.kind == SoftKind::Strands;
        for (int i = 0; i < o.surface; ++i) {
            const size_t k = size_t(i);
            const Vec3 d = soft::at(o, i) - c, n{o.nx[k], o.ny[k], o.nz[k]};
            const float l = length(d);
            if (l >= radius || l < 1e-6f) continue;
            const Vec3 dir = d * (1 / l);
            const float f = dot(dir, n), face = line ? std::sqrt(maxf(0, 1 - f * f)) : std::fabs(f);
            setSpeed(o, i, slow(speed(o, i) + dir * (impulse * (1 - l / radius) * o.area[k] * face * o.w[k])));
        }
        wakeUp(o);
    }
}
void SoftWorld::teleport(int id, Vec3 offset) {
    Object* o = d_->get(id);
    if (!o || !finite(offset) || !good(moved(o->origin, offset))) return;
    o->origin = moved(o->origin, offset);
    forgetSides(d_->objects, slotOf(id));
    for (Pin& p : o->pins) if (p.body < 0) p.place = moved(p.place, offset);
    wakeUp(*o);
}
void SoftWorld::setQuality(int id, float q) { if (Object* o = d_->get(id)) if (std::isfinite(q)) o->def.quality = clampf(q, 0, 1); }
void SoftWorld::setPressure(int id, float pa) { Object* o = d_->get(id); if (o && o->kind == SoftKind::Cloth && std::isfinite(pa) && pa > -100000.0f) { o->gauge = pa; wakeUp(*o); } }
void SoftWorld::setTearForce(int id, float f) {
    Object* o = d_->get(id);
    if (!o || !(f > 0) || (o->kind != SoftKind::Cloth && o->kind != SoftKind::Rope)) return;
    o->edgeStrength = f;
    wakeUp(*o);  // it may be too weak now for what hangs on it
    if (f < 1e29f) for (Object* x : {o, o->coarse.empty() ? o : &o->coarse[0]}) for (ChainSet& c : x->chains) if (c.pull.empty()) c.pull.assign(c.edges.size() * 4, 0.0f);
}
void SoftWorld::setLoad(int id, float load) {
    Object* o = d_->get(id);
    if (!o || o->kind != SoftKind::Cloth || !(load >= 0) || !std::isfinite(load)) return;
    const float now = o->density + minf(load, 1e4f), k = o->perArea / now;
    if (k == 1) return;
    for (Object* x : {o, o->coarse.empty() ? nullptr : &o->coarse[0]}) if (x) for (size_t i = 0; i < size_t(x->n); ++i) { x->w[i] *= k; x->ws[i] *= k; }
    o->lightest *= k; o->mass /= k; o->perArea = now;
    wakeUp(*o);
}
bool SoftWorld::isAwake(int id) const { const Object* o = d_->get(id); return o && o->awake; }
void SoftWorld::wake(int id) { if (Object* o = d_->get(id)) wakeUp(*o); }
float SoftWorld::mass(int id) const {
    const Object* o = d_->get(id);
    double m = 0;
    if (o) for (int i = 0; i < o->n; ++i) if (o->w[size_t(i)] > 0) m += 1.0 / double(o->w[size_t(i)]);
    return float(m);
}
DVec3 SoftWorld::centerOfMass(int id) const {
    const Object* o = d_->get(id);
    if (!o) return {};
    double m = 0, x = 0, y = 0, z = 0;
    for (size_t i = 0; i < size_t(o->n); ++i) {
        if (!(o->w[i] > 0)) continue;
        const double k = 1.0 / double(o->w[i]);
        m += k; x += k * double(o->x[i]); y += k * double(o->y[i]); z += k * double(o->z[i]);
    }
    if (!(m > 0)) return o->origin;
    return {o->origin.x + x / m, o->origin.y + y / m, o->origin.z + z / m};
}
Vec3 SoftWorld::momentum(int id) const {
    const Object* o = d_->get(id);
    double x = 0, y = 0, z = 0;
    if (o) for (size_t i = 0; i < size_t(o->n); ++i) {
        if (!(o->w[i] > 0)) continue;
        const double k = 1.0 / double(o->w[i]);
        x += k * double(o->vx[i]); y += k * double(o->vy[i]); z += k * double(o->vz[i]);
    }
    return {float(x), float(y), float(z)};
}
float SoftWorld::volume(int id) const { const Object* o = d_->get(id); return o && o->closed ? surfaceVolume(*o) : 0.0f; }
float SoftWorld::tension(int id, int segment) const {
    const Object* o = d_->get(id);
    if (!o || o->kind != SoftKind::Rope || segment < 0 || segment + 1 >= o->n || !(o->dt > 0)) return 0;
    const float n = float(std::max(1, o->steps)), h = o->dt / n;
    return o->chains[0].pull[size_t(segment) * 4] / (h * h * n);
}
float SoftWorld::ropeLength(int id) const {
    const Object* o = d_->get(id);
    double l = 0;
    if (o && o->kind == SoftKind::Rope) for (int i = 0; i + 1 < o->n; ++i) l += double(dim3::length(soft::at(*o, i + 1) - soft::at(*o, i)));
    return float(l);
}
const std::vector<SoftTear>& SoftWorld::tears() const { return d_->tears; }
int SoftWorld::strandVertex(int id, int strand, int point) const {
    const Object* o = d_->get(id);
    if (!o || o->kind != SoftKind::Strands || strand < 0 || strand >= o->strands || point < 0 || point >= o->points) return 0;
    return strand / 4 * 4 * o->points + 4 * point + strand % 4;
}
const SoftStats& SoftWorld::stats() const { return d_->stats; }

size_t SoftWorld::memoryBytes() const {
    size_t n = sizeof(Data) + d_->objects.capacity() * sizeof(Object);
    auto add = [&](const auto& v) { n += v.capacity() * sizeof(v[0]); };
    for (const Object& o : d_->objects) {
        for (const AVec<float>* a : {&o.x, &o.y, &o.z, &o.px, &o.py, &o.pz, &o.vx, &o.vy, &o.vz, &o.w, &o.ws, &o.nx, &o.ny, &o.nz, &o.area, &o.sx, &o.sy, &o.sz, &o.tx, &o.ty, &o.tz, &o.gx, &o.gy, &o.gz, &o.hold, &o.press, &o.into, &o.grip, &o.lx, &o.ly, &o.lz, &o.ux, &o.uy, &o.uz, &o.fx, &o.fy, &o.fz}) add(*a);
        for (const ChainSet& c : o.chains) { add(c.groups); add(c.index); add(c.edges); add(c.pull); add(c.longer); add(c.slack); }
        add(o.pairs.blocks); add(o.bends.blocks); add(o.tets.blocks); add(o.plastic);
        add(o.tris); add(o.shown); add(o.triDead); add(o.triStart); add(o.triList); add(o.restAt); add(o.pins); add(o.tethers); add(o.held);
        add(o.near); add(o.blocks); add(o.runs); add(o.loaded); add(o.keep); add(o.before); add(o.bound); add(o.boundOf); add(o.carries); add(o.lines); add(o.lineGroups); add(o.sums); add(o.movers); add(o.betweens); add(o.points3); add(o.clusters); add(o.selfPairs); add(o.company); add(o.felt); add(o.meetings); add(o.best); add(o.nearest); add(o.inside); add(o.order); add(o.known); add(o.latest); add(o.sides); add(o.trial); for (const Trial& t : o.trial) { add(t.x); add(t.y); add(t.z); add(t.ws); add(t.longer); add(t.slack); add(t.pull); add(t.across); add(t.seen); add(t.taut); add(t.lost); add(t.pins); add(t.bodies); add(t.which); } add(o.sorted); for (const auto& f : o.selfFound) add(f); add(o.cellStart); add(o.cellItem); add(o.cellKey);
        for (const auto& f : o.found) for (const auto& v : f) add(v);
        for (const auto& v : o.pressed) add(v);
        for (const auto& v : o.triScratch) add(v);
    }
    for (const LineScratch& v : d_->nodes) { add(v.node); add(v.bay); }
    add(d_->proxies); add(d_->proxyOf); add(d_->drivenOf); add(d_->memory);
    return n;
}

uint64_t SoftWorld::stateHash() const {
    StateHash h;
    if (d_->owed > 0) h.f32(d_->owed);
    if (d_->blown > 0) h.f32(float(d_->blown));
    for (const Object& o : d_->objects) {
        if (!o.alive) { h.u8(0); continue; }
        h.u8(o.awake ? 2 : 1);
        h.i32(o.n);
        for (double v : {o.origin.x, o.origin.y, o.origin.z}) { uint64_t b; std::memcpy(&b, &v, 8); h.u64(b); }
        for (size_t i = 0; i < size_t(o.n); ++i) for (float v : {o.x[i], o.y[i], o.z[i], o.vx[i], o.vy[i], o.vz[i]}) h.f32(v);
        const auto threads = [&](const Object& t) {
            for (const ChainSet& c : t.chains) {
                for (float v : c.longer) h.f32(v);
                for (float v : c.slack) h.f32(v);
                for (float v : c.allowed) h.f32(v);
                h.u8(c.anyTaut);
                if (c.anyTaut) for (float v : c.across) h.f32(v);
            }
        };
        threads(o);
        for (const Object& c : o.coarse) threads(c);
        for (const Loaded& l : o.loaded) { h.i32(l.particle); h.i32(l.body); h.i32(l.shape); h.f32(l.part); }
        for (float v : o.grip) h.f32(v);
        h.f32(o.strain);
        h.u64(o.shown.size());
        for (float v : o.plastic) h.f32(v);
        for (const TetBlock& t : o.tets.blocks) for (const auto& q : t.q) for (float v : q) h.f32(v);
        h.f32(o.still); h.f32(o.settle); h.f32(float(o.freeVolume)); h.f32(o.debt); h.f32(o.twist);
        if (o.crowd != 1) h.f32(o.crowd);  // only what met another soft object
        if (o.tangled) h.u8(1);
        for (const Meeting& m : o.meetings) if (m.near) {  // the side it is on, remembered for the next step
            for (int32_t v : {m.points, m.solid, m.i[0], m.i[1], m.j[0], m.j[1], m.j[2]}) h.i32(v);
            for (float v : {m.n.x, m.n.y, m.n.z}) h.f32(v);
            h.u8(m.line); h.i32(m.face);
        }
        for (const Pin& p : o.pins) { h.i32(p.particle); h.i32(p.body); h.f32(p.force.x); h.f32(p.force.y); h.f32(p.force.z); }
    }
    for (const BodyMemory& m : d_->memory) { h.i32(m.body); for (Vec3 v : {m.v, m.dv, m.ahead, m.whirl}) { h.f32(v.x); h.f32(v.y); h.f32(v.z); } }
    return h.value();
}

void SoftWorld::registerProperties(PropertyRegistry& reg, const std::string& prefix) {
    using O = PropOrigin;
    auto number = [&](const char* name, float* f, const char* units, double lo, double hi, const char* text, O origin) { reg.addFloat(prefix + name, f, units, lo, hi, text, origin); };
    auto whole = [&](const char* name, int* f, double lo, double hi, const char* text) {
        Property p;
        p.path = prefix + name; p.type = PropType::Int; p.units = "1"; p.min = lo; p.max = hi; p.def = *f; p.description = text; p.origin = O::Tuned;
        p.get = [f] { return double(*f); };
        p.set = [f](double v) { *f = int(v); };
        reg.add(std::move(p));
    };
    whole("substeps", &params.substeps, 1, 64, "Sub-steps per step at quality 1: more = stiffer soft bodies and livelier motion, proportionally slower");
    whole("load_substeps", &params.loadSubsteps, 1, 16, "Up to so many times more sub-steps while a cloth carries bodies much heavier than itself; 1 = never, then it stretches");
    number("quality", &params.quality, "1", 0, 1, "Quality of everything soft: 1 all sub-steps, below 0.5 also fewer steps, 0 frozen", O::Tuned);
    number("wind/x", &params.wind.x, "m/s", -200, 200, "Wind along X", O::Exact);
    number("wind/y", &params.wind.y, "m/s", -200, 200, "Wind along Y", O::Exact);
    number("wind/z", &params.wind.z, "m/s", -200, 200, "Wind along Z", O::Exact);
    number("airDensity", &params.airDensity, "kg/m^3", 0, 2000, "Density of the air (sea level, 20 C: 1.2); 0 = vacuum", O::Measured);
    number("gusts", &params.gusts, "1", 0, 1, "Turbulence of the wind, rms over mean: open country 0.15, a town 0.3", O::Measured);
    number("pushout", &params.pushout, "m/s", 0, 100, "How fast an overlap that is already there is undone", O::Tuned);
    number("maxSpeed", &params.maxSpeed, "m/s", 1, 1000, "Nothing soft moves faster than this", O::Tuned);
    number("sleepDistance", &params.sleepDistance, "m", 0, 1, "Moving less than this in timeToSleep counts as lying still", O::Tuned);
    number("timeToSleep", &params.timeToSleep, "s", 0, 60, "Stillness before a soft thing falls asleep", O::Tuned);
    whole("maxTearsPerStep", &params.maxTearsPerStep, 1, 64, "Threads of one object that may break in one step");
    Property p;
    p.path = prefix + "enableSleep"; p.type = PropType::Bool; p.units = "1"; p.min = 0; p.max = 1; p.def = params.enableSleep ? 1 : 0;
    p.description = "Soft things that lie still stop costing time";
    p.get = [this] { return params.enableSleep ? 1.0 : 0.0; };
    p.set = [this](double v) { params.enableSleep = v != 0; };
    reg.add(std::move(p));
    auto seen = [&](const char* name, PropType t, const char* units, const char* text, std::function<double()> g) { reg.addReadOnly(prefix + name, t, units, text, std::move(g)); };
    seen("stats/objects", PropType::Int, "1", "Soft objects", [this] { return double(stats().objects); });
    seen("stats/awake", PropType::Int, "1", "Awake soft objects", [this] { return double(stats().awake); });
    seen("stats/particles", PropType::Int, "1", "Particles moved in the last step", [this] { return double(stats().particles); });
    seen("stats/contacts", PropType::Int, "1", "Contacts within reach in the last step", [this] { return double(stats().contacts); });
    seen("stats/memory", PropType::Int, "bytes", "Memory of all soft objects", [this] { return double(memoryBytes()); });
}

}  // namespace d3::phys::dim3
