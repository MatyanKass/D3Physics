// D3 Physics 3D, Liquid: the step, the ways in and out.
#include "d3/physics/d3/liquid3d.h"

#include <algorithm>
#include <chrono>
#include <cmath>

#include "d3/core/hash.h"
#include "liquid3d_impl.h"

namespace d3::phys::dim3 {

using namespace liq;

namespace {
constexpr float kJitter = 0.1f;    // cells
// -1 .. 1 from a number
float spread01(uint32_t x) {
    x ^= x >> 16; x *= 0x7feb352du; x ^= x >> 15; x *= 0x846ca68bu; x ^= x >> 16;
    return float(x >> 8) * (1.0f / 8388608.0f) - 1.0f;
}
struct Clock {
    std::chrono::steady_clock::time_point t = std::chrono::steady_clock::now();
    float lap() {
        const auto n = std::chrono::steady_clock::now();
        const float ms = std::chrono::duration<float, std::milli>(n - t).count();
        t = n;
        return ms;
    }
};
}  // namespace

Liquid::Liquid(const LiquidDesc& desc) : d_(std::make_unique<Data>()) { d_->init(desc); }
Liquid::~Liquid() = default;
Liquid::Liquid(const Liquid& o) : params(o.params), d_(std::make_unique<Data>(*o.d_)) { setJobs(nullptr); }
Liquid::Liquid(Liquid&&) noexcept = default;
Liquid& Liquid::operator=(Liquid&&) noexcept = default;

void Liquid::Data::init(const LiquidDesc& d, bool bake) {
    desc = d;
    desc.nx = nx = std::clamp(d.nx, 4, 2048);
    desc.ny = ny = std::clamp(d.ny, 4, 1024);
    desc.nz = nz = std::clamp(d.nz, 4, 2048);
    desc.cell = h = clampf(d.cell, 1e-4f, 100.0f);
    desc.maxParticles = std::max(d.maxParticles, 1);
    sx = (nx + 2 * kPad + 3) & ~3;
    sy = ny + 2 * kPad;
    sz = nz + 2 * kPad;
    stride[0] = 1; stride[1] = sx; stride[2] = sx * sy;
    own.p = std::make_unique<Jobs>(1);
    jobs = own.p.get();
    const size_t n = cells();
    cellStart.assign(n + 1, 0);
    for (int a = 0; a < 3; ++a) {
        pair[a].assign(2 * n + 8, 0.0f);
        vel[a].assign(n + 8, 0.0f);
        openStatic[a].assign(n, 0.0f);
    }
    for (auto* v : {&roomStatic, &room, &full, &fullStatic, &wall, &fill, &wet, &gap, &press, &dir, &adir}) v->assign(n + 8, 0.0f);
    rowOn.assign(size_t(sy) * size_t(sz), 0);
    rowWas = rowDeep = rowOn;
    marks.assign(n, 0);
    marks2.assign(n, 0);
    deep.assign(n, 0);
    dist.assign(n, 0);
    units.assign(n, 0);
    wanted.assign(n, 0);
    for (int a = 0; a < 3; ++a) { drift[a].assign(n + 8, 0.0f); }
    nearby.assign(n, 0);
    touchOf.assign(n, -1);
    rowWater.assign(size_t(sy) * size_t(sz) * 2, 0);
    histo.resize(1);
    level.clear();
    int x = sx, y = sy, z = sz;
    for (;;) {
        Level l;
        l.sx = x; l.sy = y; l.sz = z;
        const size_t m = l.cells() + 8 + size_t(x) * size_t(y);  // one layer more: the upper faces of the last cells
        for (auto* v : {&l.ax, &l.ay, &l.az, &l.diag, &l.inv, &l.q, &l.r, &l.t}) v->assign(m, 0.0f);
        l.plain.assign(l.cells() / 4 + 2, 0);
        level.push_back(std::move(l));
        if (std::max(x, std::max(y, z)) <= 8 || level.size() > 10) break;
        x = ((x - 1) / 2 + 3 + 3) & ~3; y = (y - 1) / 2 + 3; z = (z - 1) / 2 + 3;
    }
    if (bake) bakeGround();
}

void Liquid::setJobs(Jobs* jobs) {
    d_->jobs = jobs ? jobs : d_->own.p.get();
    d_->histo.resize(size_t(d_->jobs->threads()));
}
const LiquidDesc& Liquid::desc() const { return d_->desc; }

void Liquid::setGround(std::function<double(double, double)> height) {
    d_->groundFn = std::move(height);
    d_->bakeGround();
    d_->before.clear();
}

int Liquid::fill(const DVec3& lo, const DVec3& hi, const std::function<bool(const DVec3&)>& inside, const std::function<Vec3(const DVec3&)>& velocity) {
    d_->setBand(255);  // new water is particles first; the next step finds what is deep
    return d_->add(lo, hi, inside, velocity);
}
int Liquid::Data::add(const DVec3& lo, const DVec3& hi, const std::function<bool(const DVec3&)>& inside, const std::function<Vec3(const DVec3&)>& velocity) {
    Data& d = *this;
    const Vec3 a = d.toGrid(lo), b = d.toGrid(hi);
    const int i0 = std::max(0, int(std::floor(2 * a.x))), i1 = std::min(2 * d.sx, int(std::ceil(2 * b.x)));
    const int j0 = std::max(0, int(std::floor(2 * a.y))), j1 = std::min(2 * d.sy, int(std::ceil(2 * b.y)));
    const int k0 = std::max(0, int(std::floor(2 * a.z))), k1 = std::min(2 * d.sz, int(std::ceil(2 * b.z)));
    d.grains.resize(size_t(d.count));
    const size_t had = d.grains.size();
    std::vector<double> floor(size_t(std::max(0, i1 - i0)));  // the ground under a row; the same for all heights
    for (int k = k0; k < k1; ++k) {
        for (int i = i0; i < i1 && d.groundFn; ++i) {
            const DVec3 w = d.toWorld(0.5f * float(i) + 0.25f, 0, 0.5f * float(k) + 0.25f);
            floor[size_t(i - i0)] = d.groundFn(w.x, w.z);
        }
        for (int j = j0; j < j1; ++j)
            for (int i = i0; i < i1; ++i) {
                const Vec3 g{0.5f * float(i) + 0.25f, 0.5f * float(j) + 0.25f, 0.5f * float(k) + 0.25f};
                if (g.x < a.x || g.y < a.y || g.z < a.z || g.x >= b.x || g.y >= b.y || g.z >= b.z) continue;
                if (g.x < kPad || g.y < kPad || g.z < kPad || g.x > float(kPad + d.nx) || g.y > float(kPad + d.ny) || g.z > float(kPad + d.nz)) continue;
                const DVec3 w = d.toWorld(g.x, g.y, g.z);
                if (d.groundFn && w.y < floor[size_t(i - i0)]) continue;
                if (inside && !inside(w)) continue;
                if (int(d.grains.size()) >= d.desc.maxParticles) { d.count = int(d.grains.size()); d.keyed = false; return int(d.grains.size() - had); }
                Grain p{};
                // a little out of line: rows of particles would tear sheets into bands
                const uint32_t seed = d.seeds++;
                p.x = g.x + kJitter * spread01(seed * 3); p.y = g.y + kJitter * spread01(seed * 3 + 1); p.z = g.z + kJitter * spread01(seed * 3 + 2);
                p.tag = float(seed & 0xFFFFFF);
                if (velocity) { const Vec3 v = velocity(w); p.u = v.x; p.v = v.y; p.w = v.z; }
                d.grains.push_back(p);
            }
    }
    d.count = int32_t(d.grains.size());
    d.keyed = false;
    d.stats.particles = d.count;
    return int(d.grains.size() - had);
}
void Liquid::clear() {
    d_->count = 0;
    d_->ledger = 0;
    std::fill(d_->deep.begin(), d_->deep.end(), uint8_t(0));
    d_->stats.particles = 0;
}

// Another width of the band. To everywhere: the deep cells get their particles back.
void Liquid::Data::setBand(int b) {
    b = b <= 0 || b >= 250 ? 255 : std::clamp(b, 3, 60);
    if (b == band) return;
    if (b < 250) {
        if (band >= 250) {  // the grid takes over the motion of what will be deep
            sort();
            findRows();
            toGridPass(false);
            for (int a = 0; a < 3; ++a) drift[a] = vel[a];
        }
        band = b;
        return;
    }
    band = b;
    grains.resize(size_t(count));
    for (int c = 0; c < int(cells()); ++c) {
        if (!deep[size_t(c)]) continue;
        const int32_t had = int32_t(grains.size());
        grains.resize(size_t(had + units[size_t(c)]));
        sorted.swap(grains);
        refill(c, had, had, had + units[size_t(c)]);
        sorted.swap(grains);
        deep[size_t(c)] = 0;
    }
    std::fill(dist.begin(), dist.end(), uint8_t(0));
    count = int32_t(grains.size());
    keyed = false;
}

int64_t Liquid::Data::deepUnits() const {
    int64_t n = 0;
    for (size_t c = 0; c < deep.size(); ++c) if (deep[c]) n += units[c];
    return n;
}
int64_t Liquid::volumeUnits() const { return int64_t(d_->count) + d_->deepUnits() + d_->ledger; }
int64_t Liquid::owedUnits() const { return d_->ledger; }

void Liquid::step(float dt, World* world) {
    if (!(dt > 0)) return;
    const Jobs::Step awake(d_->jobs);
    d_->stepMotion();
    d_->stepForces(params, dt, world);
    d_->stepMotion();
}
// a = pull - turning x r - spin x (spin x r) on the faces. The Coriolis force turns the velocities of the particles, by the
// implicit midpoint: it neither adds nor takes energy.
void Liquid::Data::setFall(const LiquidParams& p, float dt) {
    fallOf = {};
    const LiquidFrame& f = p.frame;
    if (!f.on) { fallOf.base[1] = -p.gravity * dt; return; }
    fallOf.on = true;
    const Vec3 at0 = toGrid(f.pivot);
    const auto part = [&](Vec3 r) { return cross(f.turning, r) * -1.0f - cross(f.spin, cross(f.spin, r)); };
    const Vec3 by[3] = {part({1, 0, 0}) * (h * dt), part({0, 1, 0}) * (h * dt), part({0, 0, 1}) * (h * dt)};
    const Vec3 base = f.pull * dt - by[0] * at0.x - by[1] * at0.y - by[2] * at0.z;
    fallOf.base[0] = base.x; fallOf.base[1] = base.y; fallOf.base[2] = base.z;
    for (int q = 0; q < 3; ++q) { fallOf.by[0][q] = by[q].x; fallOf.by[1][q] = by[q].y; fallOf.by[2][q] = by[q].z; }
    const Vec3 t = f.spin * dt;   // v' = v + (v + v') x t, solved
    if (!(lengthSq(t) > 1e-14f)) return;
    const float scale = 2 / (1 + lengthSq(t));
    jobs->chunks(count, 4096, [&](int, int b, int e, int) {
        for (int a = b; a < e; ++a) {
            Grain& g = grains[size_t(a)];
            const Vec3 v{g.u, g.v, g.w}, w = v + cross(cross(v, t) + v, t) * scale;
            g.u = w.x; g.v = w.y; g.w = w.z;
        }
    }, "liquid.coriolis");
}
void Liquid::setBoxes(const std::vector<LiquidBox>& boxes) {
    d_->boxes = boxes;
    d_->bakeGround();
    d_->before.clear();
}

void Liquid::Data::stepForces(const LiquidParams& params, float dt, World* world) {
    Data& d = *this;
    dt = minf(dt, 0.1f);
    Clock all, part;
    LiquidStats& st = d.stats;
    st.msSort = st.msToGrid = st.msSolid = st.msPressure = st.msToParticles = 0;
    st.iterations = 0;
    st.waterCells = 0;
    const float fastest = d.fastest();
    st.maxSpeed = fastest;
    const float cells = (fastest + params.gravity * dt) * dt / d.h;
    const int n = std::clamp(int(std::ceil(cells / maxf(params.travel, 0.5f))), 1, std::max(1, params.maxSubsteps));
    const float ds = dt / float(n);
    st.substeps = n;
    d.flip = clampf(params.flip, 0.0f, 1.0f);
    d.setBand(params.frame.on ? 255 : params.band);
    d.gather(world);
    d.pose(world);
    d.carry(world);
    st.msSolid += part.lap();
    for (int s = 0; s < n; ++s) {
        d.cutCells();
        d.predict(ds);
        st.msSolid += part.lap();
        d.sort();
        d.findRows();
        st.msSort += part.lap();
        d.fallNow = -params.gravity * ds;
        d.setFall(params, ds);
        d.toGridPass(true);
        d.rimFaces();
        st.msToGrid += part.lap();
        d.classify();
        d.touchCells();
        d.impulseUnit = params.density * d.h * d.h * d.h;
        d.capture();
        d.buildLevels();
        d.solve(params, ds);
        d.pushAbove();
        d.toPairs();
        st.msPressure += part.lap();
        d.advance(world, ds);
        st.msSolid += part.lap();
        d.pending = ds;
        if (s + 1 < n) { d.stepMotion(); part.lap(); }
    }
    d.release(world, dt);
    d.lastDt = dt;
    d.lastSub = ds;
    ++d.steps;
    st.particles = d.count;
    st.msTotal = st.msSort + st.msToGrid + st.msSolid + st.msPressure + st.msToParticles;
}
void Liquid::Data::stepMotion() {
    if (!(pending > 0)) return;
    unsettle();
    Clock part;
    driftPass(pending);
    toGrainsPass(pending);
    rimPass();
    time += double(pending);
    pending = 0;
    const float ms = part.lap();
    stats.msToParticles += ms;
    stats.msTotal += ms;
}

int Liquid::count() const { return d_->count; }
DVec3 Liquid::position(int i) const { const Grain& g = d_->grains[size_t(i)]; return d_->toWorld(g.x, g.y, g.z); }
Vec3 Liquid::velocity(int i) const { const Grain& g = d_->grains[size_t(i)]; return {g.u, g.v, g.w}; }
float Liquid::particleVolume() const { return d_->h * d_->h * d_->h * 0.125f; }
float Liquid::fillAt(int i, int j, int k) const { return d_->fill[size_t(d_->at(i + kPad, j + kPad, k + kPad))]; }
float Liquid::pressureAt(int i, int j, int k) const {
    return d_->lastSub > 0 ? d_->press[size_t(d_->at(i + kPad, j + kPad, k + kPad))] * params.density * d_->h / d_->lastSub : 0.0f;
}
// fn(position in cells, velocity, units) for everything that stands for water
template <class F> void Liquid::Data::eachPart(F&& fn) const {
    for (int i = 0; i < count; ++i) { const Grain& g = grains[size_t(i)]; fn(Vec3{g.x, g.y, g.z}, Vec3{g.u, g.v, g.w}, 1.0); }
    for (int c = 0; c < int(cells()); ++c) {
        if (!deep[size_t(c)]) continue;
        const Vec3 v{0.5f * (vel[0][size_t(c)] + vel[0][size_t(c + 1)]), 0.5f * (vel[1][size_t(c)] + vel[1][size_t(c + sx)]), 0.5f * (vel[2][size_t(c)] + vel[2][size_t(c + sx * sy)])};
        fn(Vec3{float(c % sx) + 0.5f, float((c / sx) % sy) + 0.5f, float(c / (sx * sy)) + 0.5f}, v, double(units[size_t(c)]));
    }
}
Vec3 Liquid::momentum() const {
    double m[3] = {};
    d_->eachPart([&](Vec3, Vec3 v, double n) { m[0] += n * double(v.x); m[1] += n * double(v.y); m[2] += n * double(v.z); });
    const double k = double(params.density) * double(particleVolume());
    return {float(m[0] * k), float(m[1] * k), float(m[2] * k)};
}
double Liquid::kineticEnergy() const {
    double e = 0;
    d_->eachPart([&](Vec3, Vec3 v, double n) { e += n * double(dot(v, v)); });
    return 0.5 * e * double(params.density) * double(particleVolume());
}
double Liquid::potentialEnergy(double level) const {
    double e = 0;
    d_->eachPart([&](Vec3 x, Vec3, double n) { e += n * (d_->toWorld(x.x, x.y, x.z).y - level); });
    return e * double(params.gravity) * double(params.density) * double(particleVolume());
}
bool Liquid::bodyPush(int body, Vec3& force, Vec3& torque) const {
    for (const Swimmer& s : d_->swimmers)
        if (s.id == body && d_->lastDt > 0) { force = s.push * (1 / d_->lastDt); torque = s.twist * (1 / d_->lastDt); return true; }
    return false;
}
const LiquidStats& Liquid::stats() const { return d_->stats; }

size_t Liquid::memoryBytes() const {
    const Data& d = *d_;
    size_t n = (d.grains.capacity() + d.sorted.capacity()) * sizeof(Grain) + (d.keys.capacity() + d.order.capacity() + d.cellStart.capacity() + d.touchOf.capacity()) * 4;
    for (int a = 0; a < 3; ++a) n += (d.pair[a].capacity() + d.vel[a].capacity() + d.open[a].capacity() + d.openStatic[a].capacity()) * 4;
    n += d.press.capacity() * 9 * 4 + d.deep.capacity() * 8;
    for (const Level& l : d.level) n += l.ax.capacity() * 8 * 4;
    return n;
}

uint64_t Liquid::stateHash() const {
    StateHash s;
    s.u64(uint64_t(d_->count));
    s.u64(uint64_t(d_->ledger));
    for (int i = 0; i < d_->count; ++i) { const Grain& g = d_->grains[size_t(i)];
        for (float v : {g.x, g.y, g.z, g.u, g.v, g.w}) s.f32(v);
    }
    for (float q : d_->press) s.f32(q);
    for (size_t c = 0; c < d_->deep.size(); ++c) if (d_->deep[c]) {
        s.u64(uint64_t(c));
        for (const auto& w : d_->drift) if (c < w.size()) s.f32(w[c]);
    }
    return s.value();
}

}  // namespace d3::phys::dim3
