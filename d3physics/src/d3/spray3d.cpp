#include "d3/physics/d3/spray3d.h"

#include <algorithm>
#include <cmath>

#include "d3/core/detmath.h"
#include "d3/core/hash.h"
#include "d3/physics/d3/world.h"
#include "particles3d_impl.h"

namespace d3::phys::dim3 {
namespace {
float dice(uint64_t a, uint64_t b) {
    uint64_t v = a * 0x9E3779B97F4A7C15ULL + b * 0xC2B2AE3D27D4EB4FULL + 0x165667B19E3779F9ULL;
    v ^= v >> 29; v *= 0xBF58476D1CE4E5B9ULL; v ^= v >> 32; v *= 0x94D049BB133111EBULL; v ^= v >> 31;
    return float(uint32_t(v >> 40)) * (1.0f / 16777216.0f);
}
// The particle nearest to a point among those of its cell; -1: none there.
int nearestIn(const ParticleMatter::Data& d, Vec3 p) {
    const float k = 1 / d.h, fx = p.x * k + 1024, fy = p.y * k + 512, fz = p.z * k + 1024;
    if (!(fx >= 1 && fx < 2047 && fy >= 1 && fy < 1023 && fz >= 1 && fz < 2047)) return -1;
    const uint32_t key = uint32_t(fz) << 21 | uint32_t(fy) << 11 | uint32_t(fx);
    const auto at = std::lower_bound(d.cells.begin(), d.cells.end() - 1, key, [](const Cell& c, uint32_t v) { return c.key < v; });
    if (at == d.cells.end() - 1 || at->key != key) return -1;
    int best = -1;
    float near = 1e30f;
    for (int i = at->start; i < std::min((at + 1)->start, int32_t(d.n)); ++i) {
        const size_t q = size_t(i);
        const float r = lengthSq(Vec3{d.x[q], d.y[q], d.z[q]} - p);
        if (r < near) { near = r; best = i; }
    }
    return near < d.h * d.h ? best : -1;
}
}  // namespace

Spray::Spray(int maxPoints, uint32_t seed) : most_(std::clamp(maxPoints, 0, 10000000)), seed_(seed) { points_.reserve(size_t(most_)); }

void Spray::add(const DVec3& p, Vec3 v, float size, float life) {
    const Vec3 at = between(origin, p);
    if (int(points_.size()) >= most_ || !finite(at) || !finite(v) || !(size >= 0) || !(life > 0)) return;
    points_.push_back({at, v, life, size, SprayKind::Spray});
}

void Spray::step(float dt, const ParticleMatter* matter, const WaterSurface* water, const World* world) {
    if (!(dt > 0) || !std::isfinite(dt)) return;
    const ParticleMatter::Data* m = matter ? &matter->data() : nullptr;
    const Vec3 shift = m ? between(m->desc.origin, origin) : Vec3{};  // from here to the frame of the matter
    // ---- new ones, where the water is wild
    if (m) for (int i = 0; i < m->n && int(points_.size()) < most_; ++i) {
        const size_t p = size_t(i);
        const float s = m->stirred[p];
        if (!(s > params.calm) || m->asleep[p] || m->matters[m->mat[p]].solid()) continue;
        const float want = params.amount * minf(1, (s - params.calm) / maxf(1e-3f, params.wild - params.calm)) * dt;
        if (!(want > 0)) continue;
        const uint64_t who = seed_ * 1000003 + made_;
        int count = int(minf(want, float(most_)));
        count += dice(who, uint64_t(i)) < want - float(count);
        for (int k = 0; k < count && int(points_.size()) < most_; ++k) {
            const uint64_t id = seed_ * 7919 + made_++;
            const float a = dice(id, 1) - 0.5f, b = dice(id, 2) - 0.5f, c = dice(id, 3) - 0.5f, size = dice(id, 4), life = dice(id, 5);
            SprayPoint n;
            n.position = Vec3{m->x[p], m->y[p], m->z[p]} + Vec3{a, b, c} * (2 * m->desc.spacing) - shift;
            n.velocity = Vec3{m->vx[p], m->vy[p], m->vz[p]} + Vec3{b, c, a} * s;
            n.size = m->desc.spacing * (0.05f + 0.15f * size * size);
            n.life = params.life * (0.3f + 0.7f * life);
            points_.push_back(n);
        }
    }
    // ---- what surrounds each, and how it moves with that
    size_t kept = 0;
    for (size_t q = 0; q < points_.size(); ++q) {
        SprayPoint s = points_[q];
        SprayKind kind = SprayKind::Spray;
        Vec3 flow;
        const int host = m ? nearestIn(*m, s.position + shift) : -1;
        if (host >= 0) {
            const size_t p = size_t(host);
            const float above = s.position.y + shift.y - m->y[p];
            flow = {m->vx[p], m->vy[p], m->vz[p]};
            if (m->dense[p] > 0.85f && above < 0.5f * m->desc.spacing) kind = SprayKind::Bubble;
            else if (m->dense[p] > 0.6f) kind = SprayKind::Foam;
        } else if (water) {
            const DVec3 at = moved(origin, s.position);
            const WaterSample w = water->sample(at.x, at.z);
            if (w.wet && at.y < w.surface + double(s.size)) {
                const float deep = float(w.surface - at.y);
                kind = deep > 0.05f ? SprayKind::Bubble : SprayKind::Foam;
                flow = w.velocity;
                if (kind == SprayKind::Foam) s.position.y += deep;
            }
        }
        s.kind = kind;
        if (kind == SprayKind::Spray) {
            s.velocity += params.gravity * dt;
            s.velocity += (params.wind - s.velocity) * minf(1, params.airDrag * dt);
            s.life -= 0.5f * dt;
            if (world && world->raycast(moved(origin, s.position), s.velocity * dt).hit) continue;
        } else if (kind == SprayKind::Foam) {
            s.velocity = flow;
            s.life -= dt;
        } else {
            const Vec3 up = lengthSq(params.gravity) > 0 ? normalize(params.gravity) * -params.rise : Vec3{};
            s.velocity += (flow + up - s.velocity) * minf(1, 20 * dt);
        }
        s.position += s.velocity * dt;
        if (!(s.life > 0) || !finite(s.position) || lengthSq(s.position) > 1e10f) continue;
        points_[kept++] = s;
    }
    points_.resize(kept);
}

uint64_t Spray::stateHash() const {
    StateHash h;
    for (const SprayPoint& s : points_) { for (float f : {s.position.x, s.position.y, s.position.z, s.velocity.x, s.velocity.y, s.velocity.z, s.life, s.size}) h.f32(f); h.u8(uint8_t(s.kind)); }
    h.u64(made_);  // where the next ones come up
    return h.value();
}
void Spray::registerProperties(PropertyRegistry& reg, const std::string& prefix) {
    using O = PropOrigin;
    reg.addFloat(prefix + "amount", &params.amount, "1/s", 0, 10000, "Points per second and wild particle", O::Tuned);
    reg.addFloat(prefix + "calm", &params.calm, "m/s", 0, 100, "Calmer water makes no foam", O::Tuned);
    reg.addFloat(prefix + "wild", &params.wild, "m/s", 0, 100, "From here on the full amount", O::Tuned);
    reg.addFloat(prefix + "life", &params.life, "s", 0, 100, "Life of foam", O::Tuned);
    reg.addFloat(prefix + "rise", &params.rise, "m/s", 0, 5, "Speed of bubbles", O::Measured);
}

// ---------------------------------------------------------------- the trade

WaterExchange::WaterExchange(WaterSurface& water, ParticleMatter& particles, int matter) : water_(water), particles_(particles), matter_(matter) {
    each_ = std::max<int64_t>(1, int64_t(double(particles.particleVolume()) / water.unitVolume() + 0.5));
}

void WaterExchange::step(float dt) {
    joined_ = thrown_ = 0;
    if (!(dt > 0) || !std::isfinite(dt)) return;
    // ---- diving particles
    const float d = particles_.desc().spacing, cell = water_.cell(), reach = maxf(cell, d);
    gone_.clear();
    for (int i = 0; i < particles_.count(); ++i) {
        if (particles_.matterOf(i) != matter_) continue;
        const DVec3 at = particles_.position(i);
        const WaterSample w = water_.sample(at.x, at.z);
        if (!w.wet || at.y > w.surface - 0.25 * double(d)) continue;
        const int64_t got = water_.addUnits(at.x, at.z, each_);
        if (got <= 0) continue;
        bank_ += each_ - got;
        Vec3 v = particles_.velocity(i) - w.velocity;
        // A pressure also pushes a tilted surface sideways. Water that falls straight down brings no such momentum:
        // take it out again.
        if (v.y < 0) v += Vec3{w.normal.x, 0, w.normal.z} * (-v.y / maxf(w.normal.y, 0.3f));
        const float area = 3.1415927f * reach * reach;
        // Sideways the motion is shared with the water under it, downwards it is a blow on the surface. Both act on
        // a disc with less towards the rim: its means are 1/3 for the push and 7/12 for the pressure.
        const float share = minf(1, 3 * particles_.particleVolume() / (area * maxf(w.depth, 0.05f)));
        water_.push(at.x, at.z, reach, Vec3{v.x, 0, v.z} * share);
        if (v.y < 0) water_.pressure(at.x, at.z, reach, minf(-v.y * water_.params.density * particles_.particleVolume() / (0.5833f * area * dt), 50000));
        gone_.push_back(particles_.idOf(i));
    }
    joined_ = particles_.remove(gone_);
    // ---- drops as large as a particle
    bool big = false;
    for (const SprayDrop& s : water_.drops()) big |= s.units >= each_;
    if (big) {
        drops_.clear();
        water_.takeDrops(drops_);
        for (SprayDrop& s : drops_) {
            int n = 0;
            while (s.units >= each_ && n < 64) {
                const uint64_t id = uint64_t(particles_.stats().added);
                const float a = dice(id, 1) - 0.5f, b = dice(id, 2) - 0.5f, c = dice(id, 3) - 0.5f;
                if (particles_.count() >= particles_.desc().maxParticles) break;
                if (particles_.add(moved(s.position, Vec3{a, b + 0.5f, c} * (n ? 2 * s.radius : 0.0f)), matter_, s.velocity) < 0) break;
                s.units -= int32_t(each_);
                ++n;
            }
            thrown_ += n;
            if (s.units > 0) {
                s.radius = det::cbrt(float(double(s.units) * water_.unitVolume() * 0.2387324146));
                water_.addDrop(s);
            }
        }
    }
    // ---- what a full cell did not take goes in with the next one
    if (bank_ > 0 && !gone_.empty()) { const DVec3 c = water_.centre(); bank_ -= water_.addUnits(c.x, c.z, bank_); }
}

int WaterExchange::lift(double x, double z, int count, const DVec3& at, Vec3 velocity) {
    int made = 0;
    for (; made < count; ++made) {
        if (particles_.count() >= particles_.desc().maxParticles) break;
        const int64_t got = -water_.addUnits(x, z, -each_);
        if (got < each_) { water_.addUnits(x, z, got); break; }
        const uint64_t id = uint64_t(particles_.stats().added);
        const float r = particles_.desc().spacing * (0.6f * det::cbrt(float(made)) + 0.01f), u = 2 * dice(id, 7) - 1, a = 6.2831853f * dice(id, 8);
        float s, c;
        det::sincos(a, s, c);
        const float ring = std::sqrt(maxf(0, 1 - u * u));
        if (particles_.add(moved(at, Vec3{ring * c, u, ring * s} * r), matter_, velocity) < 0) { water_.addUnits(x, z, each_); break; }
    }
    return made;
}

}  // namespace d3::phys::dim3
