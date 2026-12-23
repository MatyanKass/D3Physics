// ParticleMatter: storage, sorting, sleeping, sources, read-outs. The solver is in particles3d_solve.cpp,
// the walls in particles3d_walls.cpp.
#include "particles3d_impl.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstring>

#include "d3/core/hash.h"

namespace d3::phys::dim3 {
namespace {

using Clock = std::chrono::steady_clock;
float msSince(Clock::time_point t) { return std::chrono::duration<float, std::milli>(Clock::now() - t).count(); }

float noise(uint32_t a, uint32_t b) {
    uint64_t v = a * 0x9E3779B97F4A7C15ULL + b * 0xC2B2AE3D27D4EB4FULL + 0x165667B19E3779F9ULL;
    v ^= v >> 29; v *= 0xBF58476D1CE4E5B9ULL; v ^= v >> 32; v *= 0x94D049BB133111EBULL; v ^= v >> 31;
    return float(uint32_t(v >> 40)) * (1.0f / 16777216.0f);
}
bool finite(const DVec3& p) { return std::isfinite(p.x) && std::isfinite(p.y) && std::isfinite(p.z); }
float unit(float q) { return q > 0 ? (q < 1 ? q : 1) : 0; }  // NaN: 0

// 11 bits x, 10 bits y, 11 bits z; a border of one cell stays free so that neighbours never wrap around
bool cellOf(float x, float y, float z, float k, uint32_t& key) {
    const float fx = x * k + float(kHalfX), fy = y * k + float(kHalfY), fz = z * k + float(kHalfX);
    if (!(fx >= 1 && fx < 2 * kHalfX - 1 && fy >= 1 && fy < 2 * kHalfY - 1 && fz >= 1 && fz < 2 * kHalfX - 1)) return false;
    key = uint32_t(fz) << 21 | uint32_t(fy) << 11 | uint32_t(fx);
    return true;
}

template <class T> void permute(std::vector<T>& v, std::vector<T>& tmp, const std::vector<int32_t>& order, int n) {
    tmp.resize(v.size());
    for (int i = 0; i < n; ++i) tmp[size_t(i)] = v[size_t(order[size_t(i)])];
    std::copy(tmp.begin(), tmp.begin() + n, v.begin());
}

}  // namespace

Matter Matter::water() { return {}; }
Matter Matter::honey() { Matter m; m.density = 1400; m.viscosity = 10; m.wallFriction = 0.5f; return m; }
Matter Matter::mud() { Matter m; m.density = 1700; m.viscosity = 20; m.cohesion = 300; m.wallFriction = 0.6f; return m; }
Matter Matter::sand() { Matter m; m.density = 1600; m.friction = 0.65f; m.wallFriction = 0.6f; return m; }
Matter Matter::snow() { Matter m; m.density = 300; m.friction = 0.5f; m.cohesion = 600; m.tension = 200; m.wallFriction = 0.3f; return m; }
Matter Matter::jelly() { Matter m; m.stiffness = 5000; m.wallFriction = 0.5f; return m; }

// ---------------------------------------------------------------- storage

Jobs& ParticleMatter::Data::runner() {
    static Jobs alone(1);
    return jobs ? *jobs : alone;
}

void ParticleMatter::Data::calibrate() {
    h = kReach * desc.spacing;
    const int R = int(kReach) + 1;
    double sum = 0, m = 0, below = 0;
    for (int k = -R; k <= R; ++k)
        for (int j = -R; j <= R; ++j)
            for (int i = -R; i <= R; ++i) {
                const double r = std::sqrt(double(i * i + j * j + k * k)), w = std::max(0.0, 1 - r / double(kReach));
                sum += w * w * w;
                m += w * w * r;  // 1/3 of the sum of c r^2 with c = 3 w^2 / (h r rest)
                if (j < 0) below += w * w * w;
            }
    rest = float(sum);
    carry = float(m / double(kReach) / sum);
    const float q = 0.5f / kReach, q3 = 1.5f / kReach;  // the first two layers above a wall
    wallAmount = float(below / sum) / (wallShare(q) + 0.0f);
    mirror = carry / (wallAmount * (wallSlope(q) + wallSlope(q3)) / kReach);
}

void ParticleMatter::Data::resize(int count) {
    const size_t c = size_t(count) + 8;
    auto grow = [&](Floats& v, float far) { if (v.size() < c) v.resize(c + c / 4, far); for (int k = 0; k < 4; ++k) v[size_t(count + k)] = far; };
    for (Floats* v : {&x, &y, &z}) grow(*v, 1e8f);
    for (Floats* v : {&vx, &vy, &vz, &lam, &bears, &stirred, &dense, &lost, &w}) grow(*v, 0);
    if (solids) { grow(calm, 0); for (Floats& v : shear) grow(v, 0); }
    for (Floats* v : {&ox, &oy, &oz, &px, &py, &pz, &diag, &err, &last, &qx, &qy, &qz, &evenX, &evenY, &evenZ, &up}) grow(*v, 0);
    if (solids) { for (Floats* v : {&firm, &shearGain, &dx, &dy, &dz, &made, &rawX, &rawY, &rawZ, &gone}) grow(*v, 0); for (Floats& v : L) grow(v, 0); for (Floats& v : T) grow(v, 0); if (heavy.size() < c) heavy.resize(c + c / 4); }
    if (mat.size() < c) {
        const size_t to = c + c / 4;
        mat.resize(to); still.resize(to); id.resize(to, -1); born.resize(to); first.resize(to); blocks.resize(to);
        touchFirst.resize(to); touchCount.resize(to); asleep.resize(to); keys.resize(to); keys2.resize(to); order.resize(to); order2.resize(to);
    }
    n = count;
}

int ParticleMatter::Data::put(Vec3 at, Vec3 v, int matter) {
    uint32_t key;
    if (matter < 0 || size_t(matter) >= matters.size() || !finite(at) || !finite(v) || !cellOf(at.x, at.y, at.z, 1 / h, key)) return -1;
    if (n >= desc.maxParticles) return -1;
    int slot;
    if (freeSlots.empty()) { slot = int(where.size()); where.push_back(-1); gen.push_back(0); if (jelly) bonds.resize(where.size() * kBonds); }
    else { slot = freeSlots.back(); freeSlots.pop_back(); }
    resize(n + 1);
    const size_t i = size_t(n - 1);
    x[i] = at.x; y[i] = at.y; z[i] = at.z; vx[i] = v.x; vy[i] = v.y; vz[i] = v.z;
    lam[i] = 0; bears[i] = carry; stirred[i] = 0; dense[i] = 1; lost[i] = 0;
    if (solids) { calm[i] = 0; firm[i] = 0; for (Floats& f : shear) f[i] = 0; }
    mat[i] = uint8_t(matter); still[i] = 0; id[i] = slot; born[i] = births++; asleep[i] = 0;
    where[size_t(slot)] = int32_t(i);
    ++stats.added;
    return slot;
}

// dead: one flag per particle
// What lay on particles that go away has to fall.
void ParticleMatter::Data::wakeAround(const std::vector<uint8_t>& dead) {
    const float k = 1 / h;
    uint32_t key = 0;
    wakeKeys.clear();
    for (int i = 0; i < n; ++i) if (dead[size_t(i)] && cellOf(x[size_t(i)], y[size_t(i)], z[size_t(i)], k, key)) wakeKeys.push_back(key);
    std::sort(wakeKeys.begin(), wakeKeys.end());
    wakeKeys.erase(std::unique(wakeKeys.begin(), wakeKeys.end()), wakeKeys.end());
    for (int i = 0; i < n; ++i) {
        const size_t p = size_t(i);
        if (still[p] < kStill || !cellOf(x[p], y[p], z[p], k, key)) continue;
        for (int r = 0; r < 9; ++r) {
            const uint32_t from = key + uint32_t((r / 3 - 1) * (1 << 21) + (r % 3 - 1) * (1 << 11) - 1);
            const auto at = std::lower_bound(wakeKeys.begin(), wakeKeys.end(), from);
            if (at != wakeKeys.end() && *at <= from + 2) { still[p] = 0; break; }
        }
    }
}

// Sleeping matter is only woken by what moves. A floor that is taken away does not move: it is looked up.
void ParticleMatter::Data::checkSupports(const World::Data& wd) {
    for (const Support& q : supports) {
        const bool there = wd.valid(q.body);
        const Body* b = there ? &wd.bodies[size_t(slotOf(q.body))] : nullptr;
        if (there && (b->type != BodyType::Static || (b->x.x == q.x.x && b->x.y == q.x.y && b->x.z == q.x.z && b->q.x == q.q.x && b->q.y == q.q.y && b->q.z == q.q.z && b->q.w == q.q.w))) continue;
        std::fill(still.begin(), still.end(), uint16_t(0));
        supports.clear();
        return;
    }
}
// Every so many steps, more often than matter takes to fall asleep.
void ParticleMatter::Data::noteSupports(const World::Data& wd) {
    supports.clear();
    if (n == 0) return;
    Aabb box{{1e30f, 1e30f, 1e30f}, {-1e30f, -1e30f, -1e30f}};
    for (int i = 0; i < n; ++i) { const Vec3 p{x[size_t(i)], y[size_t(i)], z[size_t(i)]}; box.lo = vmin(box.lo, p); box.hi = vmax(box.hi, p); }
    const Vec3 corner = toVec3(desc.origin), more{h, h, h};
    box.lo = box.lo + corner - more; box.hi = box.hi + corner + more;
    wakeKeys.clear();
    auto take = [&](int si) { wakeKeys.push_back(uint32_t(wd.shapes[size_t(si)].body)); };
    wd.still.query(box, take);
    wd.moving.query(box, take);
    for (int si : wd.planes) take(si);
    std::sort(wakeKeys.begin(), wakeKeys.end());
    wakeKeys.erase(std::unique(wakeKeys.begin(), wakeKeys.end()), wakeKeys.end());
    for (uint32_t slot : wakeKeys) if (const int id = wd.bodyId(int(slot)); wd.valid(id)) supports.push_back({id, wd.bodies[slot].x, wd.bodies[slot].q});  // not the ground plane
}

void ParticleMatter::Data::erase(std::vector<uint8_t>& dead) {
    int to = 0;
    for (int k = 0; k < n; ++k) {
        const size_t i = size_t(k), t = size_t(to);
        if (dead[i]) {
            const size_t slot = size_t(id[i]);
            where[slot] = -1; ++gen[slot]; freeSlots.push_back(int32_t(slot));
            if (jelly) for (int b = 0; b < kBonds; ++b) {
                Bond& one = bonds[slot * kBonds + size_t(b)];
                if (one.to >= 0) for (int e = 0; e < kBonds; ++e) { Bond& back = bonds[size_t(one.to) * kBonds + size_t(e)]; if (back.to == int32_t(slot)) back.to = -1; }
                one.to = -1;
            }
            continue;
        }
        if (t != i) {
            x[t] = x[i]; y[t] = y[i]; z[t] = z[i]; vx[t] = vx[i]; vy[t] = vy[i]; vz[t] = vz[i]; lam[t] = lam[i]; bears[t] = bears[i]; stirred[t] = stirred[i]; dense[t] = dense[i]; lost[t] = lost[i];
            if (solids) { calm[t] = calm[i]; firm[t] = firm[i]; for (Floats& f : shear) f[t] = f[i]; }
            mat[t] = mat[i]; still[t] = still[i]; id[t] = id[i]; born[t] = born[i]; asleep[t] = asleep[i];
            where[size_t(id[t])] = to;
        }
        ++to;
    }
    resize(to);
}

// Bonds between the particles from..to-1 (just added, a lattice of one spacing).
void ParticleMatter::Data::makeBonds(int from, int to) {
    if (!jelly) { jelly = true; bonds.assign(where.size() * kBonds, Bond{}); }
    // neighbours by a sorted list of lattice places
    struct Place { int64_t key; int32_t i; };
    std::vector<Place> places;
    const float k = 1 / desc.spacing;
    auto keyOf = [&](float a, float b, float c) { return (int64_t(std::floor(double(c) * k + 0.25)) + 65536) << 40 | (int64_t(std::floor(double(b) * k + 0.25)) + 65536) << 20 | (int64_t(std::floor(double(a) * k + 0.25)) + 65536); };
    const float bx = x[size_t(from)], by = y[size_t(from)], bz = z[size_t(from)];
    for (int i = from; i < to; ++i) places.push_back({keyOf(x[size_t(i)] - bx, y[size_t(i)] - by, z[size_t(i)] - bz), i});
    std::sort(places.begin(), places.end(), [](const Place& a, const Place& b) { return a.key < b.key; });
    for (const Place& p : places) {
        int used = 0;
        for (int dz = -1; dz <= 1; ++dz)
            for (int dy = -1; dy <= 1; ++dy)
                for (int dx = -1; dx <= 1; ++dx) {
                    const int d2 = dx * dx + dy * dy + dz * dz;
                    if (d2 < 1 || d2 > 2) continue;
                    const int64_t key = p.key + (int64_t(dz) * (int64_t(1) << 40)) + (int64_t(dy) * (int64_t(1) << 20)) + dx;
                    const auto at = std::lower_bound(places.begin(), places.end(), key, [](const Place& a, int64_t v) { return a.key < v; });
                    if (at == places.end() || at->key != key) continue;
                    bonds[size_t(id[size_t(p.i)]) * kBonds + size_t(used++)] = {id[size_t(at->i)], std::sqrt(float(d2)) * desc.spacing, 0};
                }
    }
}

// ---------------------------------------------------------------- order

void ParticleMatter::Data::sort() {
    const float k = 1 / h;
    bool lost = false;
    std::vector<uint8_t>& dead = asleep;  // set again by sleepCells
    for (int i = 0; i < n; ++i) {
        const size_t p = size_t(i);
        uint32_t key = 0;
        const bool in = cellOf(x[p], y[p], z[p], k, key);
        dead[p] = !in;
        lost |= !in;
        keys[p] = key;
    }
    if (lost) {
        const int before = n;
        doomed.assign(dead.begin(), dead.begin() + n);
        erase(doomed);
        stats.lost += before - n;
        for (int i = 0; i < n; ++i) cellOf(x[size_t(i)], y[size_t(i)], z[size_t(i)], k, keys[size_t(i)]);
    }
    // by cell, and inside a cell along x: blocks of four become compact, and a row of cells is one sorted run
    bool sorted = true;
    for (int i = 1; i < n && sorted; ++i) { const size_t b = size_t(i), a = b - 1; sorted = keys[a] < keys[b] || (keys[a] == keys[b] && x[a] <= x[b]); }
    if (!sorted) {
        // three counting sorts, 11 bits each; equal keys keep their order
        for (int i = 0; i < n; ++i) order[size_t(i)] = i;
        for (int shift = 0; shift < 33; shift += 11) {
            uint32_t count[2049] = {};
            for (int i = 0; i < n; ++i) ++count[((keys[size_t(i)] >> shift) & 2047) + 1];
            for (int b = 0; b < 2048; ++b) count[b + 1] += count[b];
            for (int i = 0; i < n; ++i) { const uint32_t to = count[(keys[size_t(i)] >> shift) & 2047]++; keys2[to] = keys[size_t(i)]; order2[to] = order[size_t(i)]; }
            keys.swap(keys2); order.swap(order2);
        }
        for (int i = 1; i < n; ++i) {
            const int32_t o = order[size_t(i)];
            const float at = x[size_t(o)];
            int j = i;
            for (; j > 0 && keys[size_t(j - 1)] == keys[size_t(i)] && x[size_t(order[size_t(j - 1)])] > at; --j) order[size_t(j)] = order[size_t(j - 1)];
            order[size_t(j)] = o;
        }
        for (Floats* v : {&x, &y, &z, &vx, &vy, &vz, &lam, &bears, &stirred, &dense, &this->lost}) permute(*v, tmpF, order, n);
        if (solids) { permute(calm, tmpF, order, n); permute(firm, tmpF, order, n); for (Floats& v : shear) permute(v, tmpF, order, n); }
        permute(id, tmpI, order, n);
        // the small ones share a scratch
        tmpI.resize(size_t(n));
        for (int i = 0; i < n; ++i) tmpI[size_t(i)] = int32_t(born[size_t(order[size_t(i)])]);
        for (int i = 0; i < n; ++i) born[size_t(i)] = uint32_t(tmpI[size_t(i)]);
        for (int i = 0; i < n; ++i) { const size_t o = size_t(order[size_t(i)]); tmpI[size_t(i)] = int32_t(mat[o]) << 16 | still[o]; }
        for (int i = 0; i < n; ++i) { mat[size_t(i)] = uint8_t(tmpI[size_t(i)] >> 16); still[size_t(i)] = uint16_t(tmpI[size_t(i)]); }
        for (int i = 0; i < n; ++i) where[size_t(id[size_t(i)])] = i;
    }
    cells.clear();
    for (int i = 0; i < n; ++i) if (i == 0 || keys[size_t(i)] != keys[size_t(i - 1)]) cells.push_back({keys[size_t(i)], i});
    cells.push_back({0xFFFFFFFFu, n});
    rows.clear();
    for (const Cell& c : cells) if (rows.empty() || rows.back().key != c.key >> 11) rows.push_back({c.key >> 11, c.start});
}

// A cell sleeps when it and all its neighbours have been slow for a while.
void ParticleMatter::Data::sleepCells() {
    const int m = int(cells.size()) - 1;
    cellFlags.assign(size_t(m) + 1, 0);
    auto rested = [&](int c) {
        for (int i = cells[size_t(c)].start; i < cells[size_t(c) + 1].start; ++i) if (still[size_t(i)] < kStill) return false;
        return true;
    };
    if (params->sleeping) for (int c = 0; c < m; ++c) cellFlags[size_t(c)] = rested(c) ? 1 : 0;
    runner().chunks(m, 256, [&](int, int b, int e, int) {
        int32_t at[9];
        for (int r = 0; r < 9; ++r) {
            const uint32_t from = cells[size_t(b)].key + uint32_t((r / 3 - 1) * (1 << 21) + (r % 3 - 1) * (1 << 11) - 1);
            at[r] = int32_t(std::lower_bound(cells.begin(), cells.end() - 1, from, [](const Cell& c, uint32_t v) { return c.key < v; }) - cells.begin());
        }
        for (int c = b; c < e; ++c) {
            bool rest = cellFlags[size_t(c)] & 1;
            for (int r = 0; r < 9; ++r) {
                const uint32_t from = cells[size_t(c)].key + uint32_t((r / 3 - 1) * (1 << 21) + (r % 3 - 1) * (1 << 11) - 1);
                while (cells[size_t(at[r])].key < from) ++at[r];
                for (int q = at[r]; rest && cells[size_t(q)].key <= from + 2; ++q) rest = cellFlags[size_t(q)] & 1;
            }
            for (int i = cells[size_t(c)].start; i < cells[size_t(c) + 1].start; ++i) asleep[size_t(i)] = rest;
        }
    });
}

// ---------------------------------------------------------------- the step

void ParticleMatter::Data::flow(float dt) {
    for (Source& s : sources) {
        if (!(s.speed > 0)) continue;
        const float d = desc.spacing;
        s.way = minf(s.way + s.speed * dt, d * float(desc.maxParticles / std::max(1, s.perLayer) + 1));  // more would only push itself out
        while (s.way >= d) {
            s.way -= d;
            const int R = int(s.radius / d) + 1;
            const bool room = n + s.perLayer <= desc.maxParticles;
            if (!room && params->recycle && n > 0) {  // the oldest go: find the birthday that frees enough
                const int need = std::min(n, std::max(n + s.perLayer - desc.maxParticles, desc.maxParticles / 64));
                tmpI.resize(size_t(n));
                uint32_t oldest = births;
                for (int i = 0; i < n; ++i) oldest = std::min(oldest, born[size_t(i)]);
                for (int i = 0; i < n; ++i) tmpI[size_t(i)] = int32_t(born[size_t(i)] - oldest);
                std::nth_element(tmpI.begin(), tmpI.begin() + need - 1, tmpI.end());
                const uint32_t last = uint32_t(tmpI[size_t(need - 1)]);
                doomed.resize(size_t(n));
                for (int i = 0; i < n; ++i) doomed[size_t(i)] = born[size_t(i)] - oldest <= last;
                const int before = n;
                wakeAround(doomed);
                erase(doomed);
                stats.recycled += before - n;
            } else if (!room && n > 0) { s.way = 0; break; }
            const Vec3 c = between(desc.origin, s.centre);
            for (int b = -R; b <= R; ++b)
                for (int a = -R; a <= R; ++a) {
                    if (float(a * a + b * b) * d * d > s.radius * s.radius) continue;
                    const uint32_t seed = births;
                    const float j1 = (noise(seed, 1) - 0.5f) * 0.02f * d, j2 = (noise(seed, 2) - 0.5f) * 0.02f * d;
                    put(c + s.a * (float(a) * d + j1) + s.b * (float(b) * d + j2) + s.dir * s.way, s.dir * s.speed, s.matter);
                }
        }
    }
}

ParticleMatter::ParticleMatter(const ParticleDesc& desc) : d_(std::make_unique<Data>()) {
    d_->desc = desc;
    if (!finite(desc.origin)) d_->desc.origin = {};
    d_->desc.spacing = desc.spacing > 1e-3f ? minf(desc.spacing, 100) : (std::isfinite(desc.spacing) ? 1e-3f : 0.1f);
    d_->desc.maxParticles = std::clamp(desc.maxParticles, 1, 4000000);
    d_->params = &params;
    d_->matters.reserve(256);  // registered properties point into it
    d_->calibrate();
    d_->resize(0);
    d_->cells.push_back({0xFFFFFFFFu, 0});
}
ParticleMatter::~ParticleMatter() = default;
ParticleMatter::ParticleMatter(const ParticleMatter& o) : params(o.params), d_(std::make_unique<Data>(*o.d_)) { d_->params = &params; d_->matters.reserve(256); }
ParticleMatter& ParticleMatter::operator=(const ParticleMatter& o) {
    if (this != &o) { params = o.params; d_ = std::make_unique<Data>(*o.d_); d_->params = &params; d_->matters.reserve(256); }
    return *this;
}
ParticleMatter::ParticleMatter(ParticleMatter&& o) noexcept : params(o.params), d_(std::move(o.d_)) { if (d_) d_->params = &params; }
ParticleMatter& ParticleMatter::operator=(ParticleMatter&& o) noexcept {
    if (this != &o) { params = o.params; d_ = std::move(o.d_); if (d_) d_->params = &params; }
    return *this;
}
void ParticleMatter::setJobs(Jobs* jobs) { d_->jobs = jobs; }
const ParticleDesc& ParticleMatter::desc() const { return d_->desc; }

static bool sane(const Matter& m) {
    for (float v : {m.density, m.viscosity, m.friction, m.cohesion, m.tension, m.stiffness, m.tear, m.wallFriction}) if (!std::isfinite(v) || v < 0) return false;
    return m.density >= 1 && m.density <= 1e5f;
}
int ParticleMatter::addMatter(const Matter& m) {
    if (!sane(m) || d_->matters.size() >= 256) return -1;
    d_->matters.push_back(m);
    if (m.solid() && !d_->solids) { d_->solids = true; d_->resize(d_->n); }
    return int(d_->matters.size()) - 1;
}
const Matter& ParticleMatter::matter(int k) const {
    static const Matter none;
    return k >= 0 && size_t(k) < d_->matters.size() ? d_->matters[size_t(k)] : none;
}
void ParticleMatter::setMatter(int k, const Matter& m) {
    if (k < 0 || size_t(k) >= d_->matters.size() || !sane(m)) return;
    d_->matters[size_t(k)] = m;
    if (m.solid() && !d_->solids) { d_->solids = true; d_->resize(d_->n); }
    wake();
}

static int addLattice(ParticleMatter::Data& d, Vec3 lo, Vec3 hi, float radius, int matter, Vec3 v) {
    if (!finite(lo) || !finite(hi) || !finite(v) || matter < 0 || size_t(matter) >= d.matters.size()) return 0;
    const float s = d.desc.spacing;
    const Vec3 size = hi - lo, mid = (lo + hi) * 0.5f;
    if (!(size.x > 0 && size.y > 0 && size.z > 0) || size.x / s > 4000 || size.y / s > 4000 || size.z / s > 4000) return 0;
    const int nx = std::max(1, int(size.x / s + 0.5f)), ny = std::max(1, int(size.y / s + 0.5f)), nz = std::max(1, int(size.z / s + 0.5f));
    const bool bonded = d.matters[size_t(matter)].stiffness > 0;
    const int from = d.n;
    int added = 0;
    for (int j = 0; j < ny; ++j)
        for (int k = 0; k < nz; ++k)
            for (int i = 0; i < nx; ++i) {
                Vec3 p = mid + Vec3{float(i) + 0.5f - 0.5f * float(nx), float(j) + 0.5f - 0.5f * float(ny), float(k) + 0.5f - 0.5f * float(nz)} * s;
                if (radius > 0 && lengthSq(p - mid) > radius * radius) continue;
                if (!bonded) {  // a perfect lattice would stand like a crystal
                    const uint32_t seed = d.births;
                    const float a = noise(seed, 1), b = noise(seed, 2), c = noise(seed, 3);
                    p = p + Vec3{a - 0.5f, b - 0.5f, c - 0.5f} * (0.1f * s);
                }
                if (d.put(p, v, matter) >= 0) ++added; else if (d.n >= d.desc.maxParticles) goto full;
            }
full:
    if (bonded && added > 0) d.makeBonds(from, d.n);
    return added;
}
int ParticleMatter::addBox(const DVec3& lo, const DVec3& hi, int matter, Vec3 v) { return addLattice(*d_, between(d_->desc.origin, lo), between(d_->desc.origin, hi), 0, matter, v); }
int ParticleMatter::addBall(const DVec3& centre, float radius, int matter, Vec3 v) {
    if (!(radius > 0)) return 0;
    const Vec3 c = between(d_->desc.origin, centre), r{radius, radius, radius};
    return addLattice(*d_, c - r, c + r, radius, matter, v);
}
int ParticleMatter::add(const DVec3& p, int matter, Vec3 v) {
    const uint32_t seed = d_->births;
    const float a = noise(seed, 1), b = noise(seed, 2);
    const int slot = d_->put(between(d_->desc.origin, p) + Vec3{a - 0.5f, 0, b - 0.5f} * (0.002f * d_->desc.spacing), v, matter);
    return slot < 0 ? -1 : makeId(slot, d_->gen[size_t(slot)]);
}
int ParticleMatter::addSource(const DVec3& centre, Vec3 dir, float radius, float speed, int matter) {
    if (!finite(centre) || !finite(dir) || !(lengthSq(dir) > 0) || !(radius >= 0) || !std::isfinite(radius) || radius > 200 * d_->desc.spacing || !std::isfinite(speed) || matter < 0 || size_t(matter) >= d_->matters.size()) return -1;
    Source s;
    s.centre = centre; s.dir = normalize(dir); s.radius = radius; s.speed = speed; s.matter = matter;
    basis(s.dir, s.a, s.b);
    const float d = d_->desc.spacing;
    const int R = int(radius / d) + 1;
    for (int b = -R; b <= R; ++b) for (int a = -R; a <= R; ++a) if (float(a * a + b * b) * d * d <= radius * radius) ++s.perLayer;
    d_->sources.push_back(s);
    return int(d_->sources.size()) - 1;
}
void ParticleMatter::setSourceSpeed(int k, float speed) { if (k >= 0 && size_t(k) < d_->sources.size() && std::isfinite(speed)) d_->sources[size_t(k)].speed = speed; }
float ParticleMatter::sourceRate(int k) const {
    if (k < 0 || size_t(k) >= d_->sources.size()) return 0;
    const Source& s = d_->sources[size_t(k)];
    return float(s.perLayer) * d_->desc.spacing * d_->desc.spacing * maxf(s.speed, 0);
}
int ParticleMatter::removeBox(const DVec3& lo, const DVec3& hi) {
    const Vec3 a = between(d_->desc.origin, lo), b = between(d_->desc.origin, hi);
    std::vector<uint8_t> dead(size_t(d_->n), 0);
    int count = 0;
    for (int k = 0; k < d_->n; ++k) {
        const size_t i = size_t(k);
        if (d_->x[i] >= a.x && d_->x[i] <= b.x && d_->y[i] >= a.y && d_->y[i] <= b.y && d_->z[i] >= a.z && d_->z[i] <= b.z) { dead[i] = 1; ++count; }
    }
    if (!count) return 0;
    d_->erase(dead);
    d_->stats.removed += count;
    wake();
    return count;
}
int ParticleMatter::remove(const std::vector<int>& ids) {
    std::vector<uint8_t> dead(size_t(d_->n), 0);
    int count = 0;
    for (int one : ids) { const int i = indexOf(one); if (i >= 0 && !dead[size_t(i)]) { dead[size_t(i)] = 1; ++count; } }
    if (!count) return 0;
    d_->wakeAround(dead);
    d_->erase(dead);
    d_->stats.removed += count;
    return count;
}
bool ParticleMatter::remove(int id) { return remove(std::vector<int>{id}) == 1; }
void ParticleMatter::clear() {
    std::vector<uint8_t> dead(size_t(d_->n), 1);
    d_->stats.removed += d_->n;
    d_->erase(dead);
}
void ParticleMatter::wake() { std::fill(d_->still.begin(), d_->still.end(), uint16_t(0)); }

void ParticleMatter::step(float dt, World* world) {
    if (!(dt > 0) || !std::isfinite(dt)) return;
    dt = minf(dt, 1);  // as the world does
    Data& d = *d_;
    const auto t0 = Clock::now();
    const float quality = unit(params.quality);
    ParticleStats& st = d.stats;
    if (!d.solids) for (const Matter& m : d.matters) if (m.solid() && !d.solids) { d.solids = true; d.resize(d.n); }  // changed through a property
    d.stepDt = dt;
    if (d.pull.changed(params.gravity)) wake();
    d.flow(dt);
    st.msSort = st.msLists = st.msWalls = st.msSolve = 0;
    st.contacts = 0;
    World::Data* wd = world ? &world->data() : nullptr;
    if (wd && params.sleeping) d.checkSupports(*wd);  // before the early way out: all may sleep on a floor that is gone
    if (params.sleeping && d.n > 0 && st.awake == 0 && d.steps > 0 && d.cells.size() > 1 && d.cells.back().start == d.n &&
        std::all_of(d.still.begin(), d.still.begin() + d.n, [](uint16_t s) { return s >= kStill; })) {
        // Everything sleeps: just look for bodies that disturb it. What they touch moves from the next step on.
        d.sinceStep = 0;
        d.findWalls(wd, dt);

        ++d.steps;
        st.particles = d.n; st.substeps = st.light = 0; st.iterations = 0; st.maxSpeed = 0;
        st.msWalls = st.msTotal = msSince(t0);
        return;
    }
    float top = 0, low = 1e30f, high = -1e30f;  // low, high: work against gravity, m^2/s^2
    for (int i = 0; i < d.n; ++i) {
        const size_t p = size_t(i);
        top = maxf(top, d.vx[p] * d.vx[p] + d.vy[p] * d.vy[p] + d.vz[p] * d.vz[p]);
        const float at = -(params.gravity.x * d.x[p] + params.gravity.y * d.y[p] + params.gravity.z * d.z[p]);
        low = minf(low, at); high = maxf(high, at);
    }
    top = std::sqrt(top);
    // Pressure makes springs of the pairs, with a frequency of about sqrt(p / density) / spacing. Longer steps than
    // these springs can bear do not get better with more iterations: the matter shakes and is crushed. Measured limit 0.6
    // for depths of 0.8 and 1.6 m, spacings of 5 and 10 cm. Means of 16 that lie together, a single peak is noise.
    // Friction damps the springs of grains: sand of 0.5, 1 and 1.4 m bears steps half as long again. Few iterations
    // make its pressure noisy, and noise must not call for more sub-steps, which make more of it: more than the weight
    // of the whole column it can not be, unless a body presses on it.
    const float column = d.held.empty() ? 0.44f * 16 * (high - low + top * top) : 1e30f;
    float squeeze = 0;
    if (d.lastDt > 0) for (int b = 0; b + 15 < d.n; b += 16) {
        const size_t p = size_t(b);
        float sum = 0, grains = 0;
        for (size_t l = p; l < p + 16; ++l) {
            const Matter& m = d.matters[d.mat[l]];
            if (m.solid()) grains += maxf(0, d.lam[l]) * d.bears[l] / m.density;
            else sum += maxf(0, d.lam[l]) * d.bears[l] / m.density;
        }
        squeeze = maxf(squeeze, sum + minf(grains, column * d.lastDt * d.lastDt / kRef));
    }
    if (d.lastDt > 0) squeeze *= 0.0625f * kRef / (d.lastDt * d.lastDt);  // m^2/s^2
    const int bySqueeze = int(minf(16, dt * std::sqrt(squeeze) / (0.53f * d.desc.spacing))) + 1;
    const int cap = params.maxSubsteps > 0 ? std::min(params.maxSubsteps, 16) : 8, most = std::min(cap, 1 + int(3 * quality + 0.5f));
    const float travel = (params.travel > 0.1f ? params.travel : 0.1f) * d.desc.spacing;
    const float want = (top + 0.5f * length(params.gravity) * dt) * dt / travel;
    const int least = d.solids && quality > 0.4f ? std::min(2, most) : 1;  // friction holds better in small steps
    const int sub = std::min(cap, std::max(bySqueeze, want < float(most) ? std::max(least, int(want) + 1) : most));
    const int iterations = params.iterations > 0 ? std::min(params.iterations, 64) : d.solids ? 2 + (quality >= 0.2f) + (quality >= 0.75f) : 2;
    const float h = dt / float(sub);
    // Cheap water: every second sub-step is a light one. Not with a body that gives way: it would answer to old pressures.
    // And only well below the limit above: at 0.5 water of 1 m boils with 0.2 m/s, at 0.4 it is as calm as without.
    bool light = !d.solids && !d.jelly && quality < 0.5f && h * std::sqrt(squeeze) < 0.4f * d.desc.spacing;
    if (wd && params.pushBodies) for (const Data::Held& q : d.held) light = light && !(size_t(q.slot) < wd->bodies.size() && wd->bodyId(q.slot) == q.body && wd->bodies[size_t(q.slot)].awake >= 0);
    bool full = false;  // the last one looked for neighbours
    st.light = 0;
    for (auto& held : d.held) { held.now = false; }
    if (d.lastDt > 0 && d.lastDt != h) {  // stresses are kept in units of h^2
        const float f = (h / d.lastDt) * (h / d.lastDt);
        for (int i = 0; i < d.n; ++i) d.lam[size_t(i)] *= f;
        if (d.solids) { for (int i = 0; i < d.n; ++i) d.calm[size_t(i)] *= f; for (Floats& v : d.shear) for (int i = 0; i < d.n; ++i) v[size_t(i)] *= f; }
        if (d.jelly) for (Bond& b : d.bonds) b.pull *= f;
    }
    d.lastDt = h;
    for (int k = 0; k < sub && d.n > 0; ++k) {
        const Vec3 g = params.gravity * h;
        // walls are known up to h away: nothing may have come so far since they were looked for
        const float way = full ? d.reaches(g, h) : 1e30f;
        // The weight of a pair goes to zero with its slope where the neighbourhood ends: after a short way nobody is
        // missed, and the lists serve a second sub-step.
        const bool coasts = light && way < d.desc.spacing, search = !coasts && way > 0.5f * d.desc.spacing;
        full = search;
        st.light += coasts;
        const bool walls = !coasts || !d.partners.empty() || !d.fastBodies.empty();
        const int steps = light && !coasts && k + 1 < sub ? 2 : 1;  // that a full one answers for
        d.bled = minf(d.bleed, (d.solids ? 4.0f : maxf(1, d.bleedRate * float(iterations))) * h) * float(steps);
        auto t = Clock::now();
        // the cells of the last sub-step tell who sleeps; then everything moves to its predicted place
        d.sinceStep = h * float(k);
        for (int i = 0; i < d.n; ++i) {
            const size_t p = size_t(i);
            if (!search ? d.asleep[p] != 0 : d.still[p] >= kStill && params.sleeping) continue;
            d.vx[p] += g.x; d.vy[p] += g.y; d.vz[p] += g.z;
            d.x[p] += d.vx[p] * h; d.y[p] += d.vy[p] * h; d.z[p] += d.vz[p] * h;
        }
        d.resize(d.n);
        if (search) { d.sort(); d.sleepCells(); }
        for (int i = 0; i < d.n; ++i) {
            const size_t p = size_t(i);
            if (search && d.still[p] >= kStill && params.sleeping && !d.asleep[p]) {  // woken by a neighbour: catch up
                d.vx[p] = g.x; d.vy[p] = g.y; d.vz[p] = g.z;
                d.x[p] += g.x * h; d.y[p] += g.y * h; d.z[p] += g.z * h;
            }
            d.ox[p] = d.x[p] - d.vx[p] * h; d.oy[p] = d.y[p] - d.vy[p] * h; d.oz[p] = d.z[p] - d.vz[p] * h;
            if (d.asleep[p]) { d.vx[p] = d.vy[p] = d.vz[p] = 0; d.ox[p] = d.x[p]; d.oy[p] = d.y[p]; d.oz[p] = d.z[p]; }
        }
        st.msSort += msSince(t); t = Clock::now();
        if (walls) d.findWalls(wd, h);
        if (wd && params.pushBodies) d.seep(*wd, h);
        st.msWalls += msSince(t); t = Clock::now();
        if (!coasts) d.buildLists(g, h, steps, k + steps == sub, search);
        st.msLists += msSince(t); t = Clock::now();
        if (coasts) d.coast(h, walls); else d.solve(h, iterations);
        d.finish(h, world);
        if (world) d.giveBack(*world, h, 1 / float(sub));
        st.msSolve += msSince(t);
    }
    if (world && params.pushBodies)  // the mean force over the sub-steps; bodies no longer touched drop out
        d.held.erase(std::remove_if(d.held.begin(), d.held.end(), [](const Data::Held& q) { return !q.now; }), d.held.end());
    ++d.steps;
    st.particles = d.n; st.substeps = sub; st.iterations = iterations; st.maxSpeed = top;
    st.awake = 0;
    for (int i = 0; i < d.n; ++i) st.awake += !d.asleep[size_t(i)];
    if (wd && params.sleeping && st.awake > 0 && d.steps % (kStill - 8) == 0) d.noteSupports(*wd);
    st.msTotal = msSince(t0);
}

// ---------------------------------------------------------------- reading

static bool in(const ParticleMatter::Data& d, int i) { return i >= 0 && i < d.n; }
int ParticleMatter::count() const { return d_->n; }
DVec3 ParticleMatter::position(int i) const { return in(*d_, i) ? moved(d_->desc.origin, {d_->x[size_t(i)], d_->y[size_t(i)], d_->z[size_t(i)]}) : DVec3{}; }
Vec3 ParticleMatter::velocity(int i) const { return in(*d_, i) ? Vec3{d_->vx[size_t(i)], d_->vy[size_t(i)], d_->vz[size_t(i)]} : Vec3{}; }
float ParticleMatter::pressure(int i) const { return in(*d_, i) && d_->lastDt > 0 ? d_->lam[size_t(i)] * d_->bears[size_t(i)] * kRef / (d_->lastDt * d_->lastDt) : 0; }
int ParticleMatter::matterOf(int i) const { return in(*d_, i) ? int(d_->mat[size_t(i)]) : -1; }
float ParticleMatter::stir(int i) const { return in(*d_, i) ? d_->stirred[size_t(i)] : 0; }
float ParticleMatter::crowd(int i) const { return in(*d_, i) ? d_->dense[size_t(i)] : 0; }
bool ParticleMatter::awake(int i) const { return in(*d_, i) && !d_->asleep[size_t(i)]; }
int ParticleMatter::idOf(int i) const { return in(*d_, i) ? makeId(d_->id[size_t(i)], d_->gen[size_t(d_->id[size_t(i)])]) : -1; }
int ParticleMatter::indexOf(int id) const {
    const int s = slotOf(id);
    return id >= 0 && size_t(s) < d_->where.size() && makeId(s, d_->gen[size_t(s)]) == id ? d_->where[size_t(s)] : -1;
}
const float* ParticleMatter::xs() const { return d_->x.data(); }
const float* ParticleMatter::ys() const { return d_->y.data(); }
const float* ParticleMatter::zs() const { return d_->z.data(); }
float ParticleMatter::particleVolume() const { return d_->desc.spacing * d_->desc.spacing * d_->desc.spacing; }
double ParticleMatter::mass() const {
    std::vector<int64_t> each(d_->matters.size(), 0);
    for (int i = 0; i < d_->n; ++i) ++each[d_->mat[size_t(i)]];
    double m = 0;
    for (size_t k = 0; k < each.size(); ++k) m += double(each[k]) * double(d_->matters[k].density);
    return m * double(particleVolume());
}
Vec3 ParticleMatter::momentum() const {
    double a = 0, b = 0, c = 0;
    for (int k = 0; k < d_->n; ++k) {
        const size_t i = size_t(k);
        const double m = double(d_->matters[d_->mat[i]].density) * double(particleVolume());
        a += m * double(d_->vx[i]); b += m * double(d_->vy[i]); c += m * double(d_->vz[i]);
    }
    return {float(a), float(b), float(c)};
}
double ParticleMatter::energy() const {
    double e = 0;
    const Vec3 g = params.gravity;
    for (int k = 0; k < d_->n; ++k) {
        const size_t i = size_t(k);
        const Vec3 v{d_->vx[i], d_->vy[i], d_->vz[i]}, p{d_->x[i], d_->y[i], d_->z[i]};
        e += double(d_->matters[d_->mat[i]].density) * double(particleVolume()) * double(0.5f * lengthSq(v) - dot(g, p));
    }
    return e;
}
bool ParticleMatter::bodyPush(int body, Vec3& force, Vec3& torque) const {
    force = torque = {};
    for (const Data::Held& h : d_->held) if (h.body == body) { force = h.force; torque = h.torque; return true; }
    return false;
}
const ParticleStats& ParticleMatter::stats() const { return d_->stats; }
size_t ParticleMatter::memoryBytes() const {
    const Data& d = *d_;
    size_t b = sizeof(Data);
    auto add = [&](const auto& v) { b += v.capacity() * sizeof(v[0]); };
    for (const Floats* v : {&d.x, &d.y, &d.z, &d.vx, &d.vy, &d.vz, &d.lam, &d.bears, &d.stirred, &d.dense, &d.ox, &d.oy, &d.oz, &d.px, &d.py, &d.pz, &d.w, &d.diag, &d.err, &d.lost, &d.last, &d.calm, &d.firm, &d.shearGain, &d.qx, &d.qy, &d.qz, &d.evenX, &d.evenY, &d.evenZ, &d.up, &d.record, &d.dx, &d.dy, &d.dz, &d.made, &d.rawX, &d.rawY, &d.rawZ, &d.gone, &d.tmpF}) add(*v);
    for (const Floats& v : d.shear) add(v);
    for (const Floats& v : d.L) add(v);
    for (const Floats& v : d.T) add(v);
    add(d.mat); add(d.still); add(d.id); add(d.born); add(d.where); add(d.freeSlots); add(d.gen); add(d.bonds); add(d.first); add(d.blocks); add(d.touchFirst);
    add(d.touchCount); add(d.asleep); add(d.keys); add(d.keys2); add(d.order); add(d.order2); add(d.cells); add(d.rows); add(d.cellFlags); add(d.partnerOf); add(d.tmpI);
    for (const Chunk& c : d.chunks) { b += sizeof c; add(c.touches); add(c.sums); add(c.shapes); add(c.placed); }
    for (const Slab& q : d.slabs) { b += sizeof q; add(q.near); add(q.c); add(q.out); add(q.sums); add(q.scan); add(q.candidates); }
    add(d.touches); add(d.heavy); add(d.held); add(d.heldOf); add(d.seeps); add(d.below);
    return b;
}
uint64_t ParticleMatter::stateHash() const {
    StateHash h;
    const Data& d = *d_;
    h.i32(d.n);
    for (int k = 0; k < d.n; ++k) {
        const size_t i = size_t(k);
        h.i32(d.id[i]); h.i32(d.mat[i]);
        for (float f : {d.x[i], d.y[i], d.z[i], d.vx[i], d.vy[i], d.vz[i], d.lam[i]}) h.f32(f);
        if (d.solids) for (const Floats& v : d.shear) h.f32(v[i]);
        for (float f : {d.bears[i], d.stirred[i], d.dense[i]}) h.f32(f);
        if (d.solids) { h.f32(d.calm[i]); h.f32(d.firm[i]); }
        h.i32(d.still[i]);
        h.u32(d.born[i]);
        if (d.jelly) for (int b = 0; b < kBonds; ++b) { const Bond& q = d.bonds[size_t(d.id[i]) * kBonds + size_t(b)]; h.i32(q.to); h.f32(q.rest); h.f32(q.pull); }
    }
    const auto vec = [&](Vec3 v) { h.f32(v.x); h.f32(v.y); h.f32(v.z); };
    for (const Data::Held& q : d.held) { h.i32(q.body); for (Vec3 v : {q.force, q.torque, q.push, q.spin, q.left, q.lift, q.liftSpin, q.pull, q.drift}) vec(v); }
    for (const Data::Support& s : d.supports) { h.i32(s.body); for (double v : {s.x.x, s.x.y, s.x.z}) { uint64_t b; std::memcpy(&b, &v, 8); h.u64(b); } for (float f : {s.q.x, s.q.y, s.q.z, s.q.w}) h.f32(f); }
    for (const Source& s : d.sources) { h.f32(s.speed); h.f32(s.way); }
    for (int32_t s : d.freeSlots) h.i32(s);  // the next ones get these
    h.u32(d.births);
    // not `steps`: what sleeps keeps its hash
    h.f32(d.lastDt);
    return h.value();
}

void ParticleMatter::registerProperties(PropertyRegistry& reg, const std::string& prefix) {
    using O = PropOrigin;
    reg.addFloat(prefix + "quality", &params.quality, "1", 0, 1, "Iterations and sub-steps", O::Tuned);
    reg.addFloat(prefix + "smoothing", &params.smoothing, "1", 0, 0.5, "Velocity differences between neighbours taken away per sub-step", O::Tuned);
    reg.addFloat(prefix + "travel", &params.travel, "spacings", 0.1, 4, "How far a particle may move per sub-step", O::Tuned);
    reg.addFloat(prefix + "sleepSpeed", &params.sleepSpeed, "m/s", 0, 1, "Slower matter falls asleep", O::Tuned);
    for (size_t k = 0; k < d_->matters.size(); ++k) {
        const std::string at = prefix + "matter" + std::to_string(k) + ".";
        Matter& m = d_->matters[k];
        reg.addFloat(at + "density", &m.density, "kg/m^3", 1, 100000, "Density", O::Measured);
        reg.addFloat(at + "viscosity", &m.viscosity, "Pa*s", 0, 100000, "Viscosity", O::Measured);
        reg.addFloat(at + "friction", &m.friction, "1", 0, 2, "tan of the angle of internal friction", O::Measured);
        reg.addFloat(at + "cohesion", &m.cohesion, "Pa", 0, 1e6, "Yield stress without pressure", O::Measured);
    }
}

}  // namespace d3::phys::dim3
