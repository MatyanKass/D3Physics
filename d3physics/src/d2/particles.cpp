#include "d3/physics/d2/particles.h"

#include "d3/core/hash.h"

namespace d3::phys::d2 {

int Particles::addParticle(Vec2 p, float mass, float radius) {
    p_.push_back(p); v_.push_back({}); prev_.push_back(p);
    w_.push_back(mass > 0 ? 1.0f / mass : 0.0f);
    r_.push_back(radius);
    attachOf_.push_back(-1);
    return int(p_.size()) - 1;
}

int Particles::addDistance(int a, int b, float rest, float compliance) {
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

void Particles::step(float dt, World* world) {
    if (!(dt > 0)) return;
    int n = params.substeps > 0 ? params.substeps : 1;
    float h = dt / float(n), invH = 1.0f / h, invH2 = invH * invH, damp = 1.0f / (1.0f + h * params.damping);
    auto glued = [&](size_t i) { return world && attachOf_[i] >= 0 && world->isAlive(attach_[size_t(attachOf_[i])].body); };
    // inverse mass as the solver sees it: a glued particle moves only with its body
    auto wOf = [&](size_t i) { return glued(i) ? 0.0f : w_[i]; };
    // whatever pulls on a glued particle pulls on its body: impulse = correction / h
    auto react = [&](size_t i, Vec2 pull) {
        if (!glued(i)) return;
        int body = attach_[size_t(attachOf_[i])].body;
        if (world->bodyType(body) == BodyType::Dynamic) world->applyImpulse(body, pull * invH, p_[i]);
    };
    for (int sub = 0; sub < n; ++sub) {
        for (size_t i = 0; i < p_.size(); ++i) {
            if (glued(i)) {
                const Attach& a = attach_[size_t(attachOf_[i])];
                p_[i] = world->worldPoint(a.body, a.local);
                v_[i] = world->pointVelocity(a.body, p_[i]);
                prev_[i] = p_[i] - v_[i] * h;
                continue;
            }
            prev_[i] = p_[i];
            if (w_[i] == 0) continue;
            v_[i] = (v_[i] + params.gravity * h) * damp;
            p_[i] += v_[i] * h;
        }
        // one XPBD iteration per sub-step: delta lambda = -C / (sum of inverse masses + compliance / h^2)
        for (const Distance& c : dist_) {
            size_t a = size_t(c.a), b = size_t(c.b);
            float wa = wOf(a), wb = wOf(b), wsum = wa + wb;
            if (wsum == 0) continue;
            Vec2 d = p_[b] - p_[a];
            float len = length(d);
            if (len < 1e-9f) continue;
            float lambda = -(len - c.rest) / (wsum + c.compliance * invH2);
            Vec2 corr = d * (lambda / len);  // b moves by +corr * wb, a by -corr * wa
            p_[a] -= corr * wa;
            p_[b] += corr * wb;
            react(a, corr * -1.0f);
            react(b, corr);
        }
        for (size_t k = 0; k < area_.size(); ++k) {
            const Area& c = area_[k];
            size_t m = c.loop.size();
            float C = loopArea(int(k)) - c.rest, denom = c.compliance * invH2;
            // gradient of the area with respect to particle i: half the perpendicular of (next - previous)
            for (size_t i = 0; i < m; ++i) {
                Vec2 e = p_[size_t(c.loop[(i + 1) % m])] - p_[size_t(c.loop[(i + m - 1) % m])];
                denom += wOf(size_t(c.loop[i])) * 0.25f * dot(e, e);
            }
            if (denom <= 0) continue;
            float lambda = -C / denom;
            scratch_.resize(m);
            for (size_t i = 0; i < m; ++i) {
                Vec2 e = p_[size_t(c.loop[(i + 1) % m])] - p_[size_t(c.loop[(i + m - 1) % m])];
                scratch_[i] = Vec2{e.y, -e.x} * (0.5f * lambda * wOf(size_t(c.loop[i])));
            }
            for (size_t i = 0; i < m; ++i) p_[size_t(c.loop[i])] += scratch_[i];
        }
        if (world) {
            for (size_t i = 0; i < p_.size(); ++i) {
                if (w_[i] == 0 || glued(i)) continue;
                Vec2 nrm;
                float depth;
                int body = -1;
                if (!world->pushOut(p_[i], r_[i], nrm, depth, body)) continue;
                p_[i] += nrm * depth;
                // friction: undo part of this sub-step's sideways motion, at most mu * depth
                Vec2 move = (p_[i] - prev_[i]) - world->pointVelocity(body, p_[i]) * h;
                Vec2 tangential = move - nrm * dot(move, nrm);
                float tl = length(tangential), lim = params.friction * depth;
                if (tl > 1e-9f) p_[i] -= tangential * (tl <= lim ? 1.0f : lim / tl);
                // weight and impact go into a dynamic body
                if (world->bodyType(body) == BodyType::Dynamic) world->applyImpulse(body, nrm * (-depth * invH / w_[i]), p_[i]);
            }
        }
        for (size_t i = 0; i < p_.size(); ++i)
            if (w_[i] != 0 && !glued(i)) v_[i] = (p_[i] - prev_[i]) * invH;
    }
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
