#include "d3/physics/d2/particles.h"

#include <limits>

#include "d3/core/hash.h"
#include "d3/core/simd.h"
#include "world_impl.h"

namespace d3::phys::d2 {

int Particles::addParticle(Vec2 p, float mass, float radius) {
    p_.push_back(p); v_.push_back({}); prev_.push_back(p);
    w_.push_back(mass > 0 ? 1.0f / mass : 0.0f);
    r_.push_back(radius);
    attachOf_.push_back(-1);
    return int(p_.size()) - 1;
}

int Particles::addDistance(int a, int b, float rest, float compliance) {
    if (a < 0 || b < 0 || a >= count() || b >= count()) return -1;
    dist_.push_back({a, b, rest >= 0 ? rest : length(p_[size_t(b)] - p_[size_t(a)]), compliance});
    return int(dist_.size()) - 1;
}

float Particles::loopArea(int k) const {
    const std::vector<int>& l = area_[size_t(k)].loop;
    float a = 0;
    for (size_t i = 0; i < l.size(); ++i) a += cross(p_[size_t(l[i])], p_[size_t(l[(i + 1) % l.size()])]);
    return 0.5f * a;
}

int Particles::addArea(const std::vector<int>& loop, float pressure, float compliance) {
    for (int i : loop) if (i < 0 || i >= count()) return -1;
    area_.push_back({loop, 0, compliance});
    area_.back().rest = loopArea(int(area_.size()) - 1) * pressure;
    return int(area_.size()) - 1;
}

void Particles::attach(int particle, int body, Vec2 local) {
    attachOf_[size_t(particle)] = int(attach_.size());
    attach_.push_back({particle, body, local});
}

int Particles::tether(World& world, int bodyA, Vec2 worldA, int bodyB, Vec2 worldB, int segments, float ropeMass) {
    int first = makeRope(worldA, worldB, segments, ropeMass, 0.0f, false);
    const Rot qa = makeRot(world.angle(bodyA)), qb = makeRot(world.angle(bodyB));
    attach(first, bodyA, invRotate(qa, worldA - world.position(bodyA)));
    attach(first + segments, bodyB, invRotate(qb, worldB - world.position(bodyB)));
    int joint = world.createDistanceJoint(bodyA, bodyB, worldA, worldB, length(worldB - worldA), true);
    tethers_.push_back({first, first + segments, joint});
    return first;
}

void Particles::detach(int particle, World* world) {
    if (particle < 0 || particle >= count()) return;
    attachOf_[size_t(particle)] = -1;  // the entry in attach_ stays, unused
    for (Tether& t : tethers_) {
        if (t.joint < 0 || (t.first != particle && t.last != particle)) continue;
        if (world) world->destroyJoint(t.joint);
        t.joint = -1;
    }
}

int Particles::makeRope(Vec2 from, Vec2 to, int segments, float totalMass, float compliance, bool pinFirst) {
    int first = count();
    float m = totalMass / float(segments + 1);
    for (int i = 0; i <= segments; ++i) addParticle(from + (to - from) * (float(i) / float(segments)), (i == 0 && pinFirst) ? 0.0f : m);
    for (int i = 0; i < segments; ++i) addDistance(first + i, first + i + 1, -1, compliance);
    return first;
}

int Particles::makeSheet(Vec2 topLeft, float width, float height, int nx, int ny, float totalMass, float compliance) {
    int first = count();
    float m = totalMass / float(nx * ny);
    for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i) addParticle(topLeft + Vec2{width * float(i) / float(nx - 1), -height * float(j) / float(ny - 1)}, m);
    auto id = [&](int i, int j) { return first + j * nx + i; };
    for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i) {
            if (i + 1 < nx) addDistance(id(i, j), id(i + 1, j), -1, compliance);                 // structural
            if (j + 1 < ny) addDistance(id(i, j), id(i, j + 1), -1, compliance);
            if (i + 1 < nx && j + 1 < ny) {                                                     // shear
                addDistance(id(i, j), id(i + 1, j + 1), -1, compliance * 4 + 1e-6f);
                addDistance(id(i + 1, j), id(i, j + 1), -1, compliance * 4 + 1e-6f);
            }
            if (i + 2 < nx) addDistance(id(i, j), id(i + 2, j), -1, compliance * 20 + 1e-5f);    // bending: soft
            if (j + 2 < ny) addDistance(id(i, j), id(i, j + 2), -1, compliance * 20 + 1e-5f);
        }
    return first;
}

int Particles::makeBall(Vec2 center, float radius, int n, float totalMass, float pressure, float skinCompliance) {
    int first = count();
    std::vector<int> loop;
    for (int i = 0; i < n; ++i) {
        float s, c;
        det::sincos(6.28318530717958647692f * float(i) / float(n), s, c);
        loop.push_back(addParticle(center + Vec2{c, s} * radius, totalMass / float(n)));
    }
    for (int i = 0; i < n; ++i) addDistance(loop[size_t(i)], loop[size_t((i + 1) % n)], -1, skinCompliance);
    addArea(loop, pressure, 0.0f);
    return first;
}

void Particles::groupLinks() {
    lastGroup_.resize(p_.size(), -1);
    for (; grouped_ < dist_.size(); ++grouped_) {
        const Distance& c = dist_[grouped_];
        int32_t g = std::max(lastGroup_[size_t(c.a)], lastGroup_[size_t(c.b)]) + 1;
        while (size_t(g) < links_.size() && links_[size_t(g)].count == 4) {
            int32_t& next = nextGroup_[size_t(g)];
            if (size_t(next) < links_.size() && links_[size_t(next)].count == 4) next = nextGroup_[size_t(next)];
            g = next;
        }
        if (size_t(g) == links_.size()) {
            Links empty;
            for (int k = 0; k < 4; ++k) { empty.a[k] = empty.b[k] = empty.id[k] = -1; empty.rest[k] = empty.compliance[k] = 0; }
            links_.push_back(empty);
            nextGroup_.push_back(g + 1);
        }
        Links& l = links_[size_t(g)];
        const int k = l.count++;
        l.a[k] = c.a; l.b[k] = c.b; l.id[k] = int32_t(grouped_); l.rest[k] = c.rest; l.compliance[k] = c.compliance;
        lastGroup_[size_t(c.a)] = lastGroup_[size_t(c.b)] = g;
    }
}

void Particles::step(float dt, World* world) {
    if (!(dt > 0) || p_.empty()) return;
    const int n = params.substeps > 0 ? params.substeps : 1;
    const float h = dt / float(n), invH = 1.0f / h, invH2 = invH * invH, damp = 1.0f / (1.0f + h * params.damping);
    const size_t N = p_.size();
    groupLinks();
    at_.resize(N + 1);
    at_[0] = {0, 0, 0, 0};           // number -1: fills the unused lanes, never moves
    Point* const at = at_.data() + 1;
    bodyOf_.resize(N);
    bool anyGlued = false;
    for (size_t i = 0; i < N; ++i) {
        const int body = world && attachOf_[i] >= 0 ? attach_[size_t(attachOf_[i])].body : -1;
        bodyOf_[i] = body >= 0 && world->isAlive(body) ? body : -1;
        anyGlued |= bodyOf_[i] >= 0;
        at[i] = {p_[i].x, p_[i].y, bodyOf_[i] >= 0 ? 0.0f : w_[i], 0};  // a glued particle moves only with its body
    }
    pulled_.clear();
    if (anyGlued) {
        pull_.resize(dist_.size());
        for (size_t k = 0; k < dist_.size(); ++k)
            if (bodyOf_[size_t(dist_[k].a)] >= 0 || bodyOf_[size_t(dist_[k].b)] >= 0) pulled_.push_back(int32_t(k));
    }
    if (world) free_.assign(N, Free{{}, {}, 0});
    auto pos = [&](size_t i) { return Vec2{at[i].x, at[i].y}; };
    auto put = [&](size_t i, Vec2 p) { at[i].x = p.x; at[i].y = p.y; };

    for (int sub = 0; sub < n; ++sub) {
        const Vec2 gh = params.gravity * h;
        for (size_t i = 0; i < N; ++i) {
            if (bodyOf_[i] >= 0) {
                const Vec2 p = world->worldPoint(bodyOf_[i], attach_[size_t(attachOf_[i])].local);
                put(i, p);
                v_[i] = world->pointVelocity(bodyOf_[i], p);
                prev_[i] = p - v_[i] * h;
                continue;
            }
            prev_[i] = pos(i);
            if (w_[i] == 0) continue;
            v_[i] = (v_[i] + gh) * damp;
            put(i, prev_[i] + v_[i] * h);
        }
        // one XPBD iteration per sub-step: delta lambda = -C / (sum of inverse masses + compliance / h^2)
        {
            using namespace simd;
            const F4 tiny = splat(1e-9f), hh = splat(invH2), none = splat(std::numeric_limits<float>::quiet_NaN());
            for (const Links& l : links_) {
                F4 ax = load(&at[l.a[0]].x), ay = load(&at[l.a[1]].x), aw = load(&at[l.a[2]].x), az = load(&at[l.a[3]].x);
                F4 bx = load(&at[l.b[0]].x), by = load(&at[l.b[1]].x), bw = load(&at[l.b[2]].x), bz = load(&at[l.b[3]].x);
                transpose(ax, ay, aw, az);
                transpose(bx, by, bw, bz);
                const F4 dx = bx - ax, dy = by - ay, sum = aw + bw, len = sqrt(dx * dx + dy * dy);
                const M4 skip = (sum == zero()) | (len < tiny);
                const F4 lambda = -(len - load(l.rest)) / (sum + load(l.compliance) * hh), f = lambda / len;
                const F4 cx = dx * f, cy = dy * f;
                ax = select(skip, ax, ax - cx * aw); ay = select(skip, ay, ay - cy * aw);
                bx = select(skip, bx, bx + cx * bw); by = select(skip, by, by + cy * bw);
                if (anyGlued) {
                    alignas(16) float x[4], y[4];
                    store(x, select(skip, none, cx)); store(y, select(skip, none, cy));
                    for (int k = 0; k < l.count; ++k) pull_[size_t(l.id[k])] = {x[k], y[k]};
                }
                transpose(ax, ay, aw, az);
                transpose(bx, by, bw, bz);
                store(&at[l.a[0]].x, ax); store(&at[l.a[1]].x, ay); store(&at[l.a[2]].x, aw); store(&at[l.a[3]].x, az);
                store(&at[l.b[0]].x, bx); store(&at[l.b[1]].x, by); store(&at[l.b[2]].x, bw); store(&at[l.b[3]].x, bz);
            }
        }
        // whatever pulls on a glued particle pulls on its body: impulse = correction / h
        // (a skipped link has left NaN here, which applyImpulse ignores)
        for (int32_t k : pulled_) {
            const size_t a = size_t(dist_[size_t(k)].a), b = size_t(dist_[size_t(k)].b);
            const Vec2 c = pull_[size_t(k)];
            if (bodyOf_[a] >= 0) world->applyImpulse(bodyOf_[a], c * -1.0f * invH, pos(a));
            if (bodyOf_[b] >= 0) world->applyImpulse(bodyOf_[b], c * invH, pos(b));
        }
        for (const Area& c : area_) {
            const size_t m = c.loop.size();
            if (m == 0) continue;
            const int* const loop = c.loop.data();
            scratch_.resize(m);
            // gradient of the area with respect to particle i: half the perpendicular of (next - previous)
            float twice = 0, denom = c.compliance * invH2;
            Vec2 before = pos(size_t(loop[m - 1])), here = pos(size_t(loop[0]));
            for (size_t i = 0; i < m; ++i) {
                const Vec2 after = pos(size_t(loop[i + 1 < m ? i + 1 : 0])), e = after - before;
                twice += cross(here, after);
                denom += at[loop[i]].w * 0.25f * dot(e, e);
                scratch_[i] = e;
                before = here; here = after;
            }
            if (denom <= 0) continue;
            const float lambda = -(0.5f * twice - c.rest) / denom;
            for (size_t i = 0; i < m; ++i) {
                const size_t k = size_t(loop[i]);
                put(k, pos(k) + Vec2{scratch_[i].y, -scratch_[i].x} * (0.5f * lambda * at[k].w));
            }
        }
        if (world) {
            for (size_t i = 0; i < N; ++i) {
                if (at[i].w == 0) continue;
                const Vec2 q = pos(i);
                const Box2 box{{q.x - r_[i], q.y - r_[i]}, {q.x + r_[i], q.y + r_[i]}};
                Free& room = free_[i];
                if (room.state == 1 && contains({room.lo, room.hi}, box)) continue;
                if (room.state != 2) {  // the shapes stand still during step(): one look at a larger box may do for all sub-steps
                    const Vec2 way = q - prev_[i];
                    const Box2 wide = grown(box, 0.05f + float(n) * (std::fabs(way.x) + std::fabs(way.y)));
                    room = {wide.lo, wide.hi, world->data().anyShape(wide) ? 2 : 1};
                    if (room.state == 1) continue;
                }
                Vec2 nrm;
                float depth;
                int body = -1;
                if (!world->pushOut(q, r_[i], nrm, depth, body)) continue;
                Vec2 p = q + nrm * depth;
                // friction: undo part of this sub-step's sideways motion, at most mu * depth
                Vec2 move = (p - prev_[i]) - world->pointVelocity(body, p) * h;
                Vec2 tangential = move - nrm * dot(move, nrm);
                float tl = length(tangential), lim = params.friction * depth;
                if (tl > 1e-9f) p -= tangential * (tl <= lim ? 1.0f : lim / tl);
                put(i, p);
                // weight and impact go into a dynamic body
                if (world->bodyType(body) == BodyType::Dynamic) world->applyImpulse(body, nrm * (-depth * invH / w_[i]), p);
            }
        }
        for (size_t i = 0; i < N; ++i)
            if (at[i].w != 0) v_[i] = (pos(i) - prev_[i]) * invH;
    }
    for (size_t i = 0; i < N; ++i) p_[i] = pos(i);
}

float Particles::kineticEnergy() const {
    double e = 0;
    for (size_t i = 0; i < p_.size(); ++i)
        if (w_[i] > 0) e += 0.5 * double(dot(v_[i], v_[i])) / double(w_[i]);
    return float(e);
}
float Particles::potentialEnergy() const {
    double e = 0;
    for (size_t i = 0; i < p_.size(); ++i)
        if (w_[i] > 0) e -= double(dot(params.gravity, p_[i])) / double(w_[i]);
    return float(e);
}
uint64_t Particles::stateHash() const {
    StateHash h;
    for (size_t i = 0; i < p_.size(); ++i) { h.f32(p_[i].x); h.f32(p_[i].y); h.f32(v_[i].x); h.f32(v_[i].y); }
    return h.value();
}
void Particles::registerProperties(PropertyRegistry& reg, const std::string& prefix) {
    reg.addFloat(prefix + "gravity/x", &params.gravity.x, "m/s^2", -1000, 1000, "Gravity along X");
    reg.addFloat(prefix + "gravity/y", &params.gravity.y, "m/s^2", -1000, 1000, "Gravity along Y", PropOrigin::Measured);
    reg.addFloat(prefix + "damping", &params.damping, "1/s", 0, 100, "Velocity decay, stands in for air drag", PropOrigin::Tuned);
    reg.addFloat(prefix + "friction", &params.friction, "1", 0, 10, "Friction of particles against rigid shapes", PropOrigin::Tuned);
    reg.addReadOnly(prefix + "stats/particles", PropType::Int, "1", "Particles", [this] { return double(p_.size()); });
    reg.addReadOnly(prefix + "stats/constraints", PropType::Int, "1", "Distance constraints", [this] { return double(dist_.size()); });
}

}  // namespace d3::phys::d2
