// D3 Physics 3D: the water of one open vessel as a real liquid in the axes of the body.
//
// A small Liquid (particles and a grid) whose frame moves and turns with the hollow, see LiquidFrame. The walls stand up to the
// rim and end in a shelf a little wider than a cell: what runs over it is a weir with a broad crest, and what gets to the
// outer edge of the shelf leaves the hollow as part of a sheet with the speed it has there. The account stays in units of the
// WaterSurface: each particle is the same whole number of them, the rest waits in `pocket`.
#include <algorithm>
#include <cmath>

#include "liquid3d_impl.h"
#include "water3d_impl.h"

namespace d3::phys::dim3 {

namespace {
constexpr int kN = Vessel::kCells;
constexpr float kHead = 0.34f;        // m of room over the rim
constexpr int kFull = 26000;          // particles of a full hollow, and no cell under 6 cm
constexpr float kBegins = 0.045f, kEnds = 0.03f;   // m, mean depth: less is thinner than the grid can move
using Tub = WaterSurface::Data::Tub;
using liq::kPad;

bool inBlock(const VesselDef& d, float x, float up, float z, float more) {
    for (const VesselBlock& b : d.blocks) if (b.high > 0 && up < b.high + more && std::fabs(x - b.x) < b.halfX + more && std::fabs(z - b.z) < b.halfZ + more) return true;
    return false;
}
}  // namespace

void Tub::make(const Vessel& v, double unit) {
    const Vec3 e = v.def.half;
    const float cell = maxf(0.06f, det::cbrt(8 * v.capacity / float(kFull)));
    LiquidDesc d;
    d.cell = cell;
    d.nx = int(std::ceil(2 * e.x / cell)) + 4; d.nz = int(std::ceil(2 * e.z / cell)) + 4; d.ny = int(std::ceil((2 * e.y + kHead) / cell));
    d.origin = {-0.5 * d.nx * double(cell), -double(e.y), -0.5 * d.nz * double(cell)};
    d.maxParticles = kFull + kFull / 4;
    water.clear();
    water.emplace_back(d);
    const double x = double(e.x), z = double(e.z), y = double(e.y), far = 50;
    std::vector<LiquidBox> b;
    for (int s = 0; s < 4; ++s) {
        const double top = v.def.rim[s] > 2 * e.y * 1.0001f ? far : double(v.def.rim[s]) - y;
        b.push_back(s < 2 ? LiquidBox{{s ? x : -far, -far, -far}, {s ? far : -x, top, far}} : LiquidBox{{-far, -far, s & 1 ? z : -far}, {far, top, s & 1 ? far : -z}});
    }
    for (const VesselBlock& q : v.def.blocks)
        if (q.high > 0) b.push_back({{double(q.x - q.halfX), -far, double(q.z - q.halfZ)}, {double(q.x + q.halfX), double(q.high) - y, double(q.z + q.halfZ)}});
    Liquid& l = water[0];
    l.setBoxes(b);
    l.params.frame.on = true;
    l.params.maxSubsteps = 3; l.params.iterations = 8; l.params.tolerance = 1e-2f;
    per = std::max<int64_t>(1, int64_t(double(l.particleVolume()) / unit + 0.5));
    l.data().grains.reserve(size_t(d.maxParticles)); list.reserve(size_t(d.maxParticles)); out.reserve(4096);
    first.assign(size_t(kN * kN + 1), 0);
}

// From the columns: the lowest places under their surface, exactly as many as there is water.
void Tub::begin(Vessel& v, const Swash& sw) {
    Liquid::Data& l = water[0].data();
    water[0].clear();
    const Vec3 e = v.def.half;
    struct Place { float over; int32_t id; float x, y, z; int32_t column; };
    std::vector<Place> places;
    const float half = 0.5f * l.h;
    const int ni = 2 * l.nx, nj = 2 * l.ny, nk = 2 * l.nz;
    for (int k = 0; k < nk; ++k) for (int j = 0; j < nj; ++j) for (int i = 0; i < ni; ++i) {
        const float x = float(l.desc.origin.x) + (float(i) + 0.5f) * half, up = (float(j) + 0.5f) * half, z = float(l.desc.origin.z) + (float(k) + 0.5f) * half;
        const int c = sw.column(v, x, z);
        if (c < 0 || inBlock(v.def, x, up, z, 0.004f) || std::fabs(x) > e.x - 0.004f || std::fabs(z) > e.z - 0.004f) continue;
        const size_t q = size_t(c);
        places.push_back({v.deep[q] > 0 ? up - v.floor[q] - v.deep[q] : up + 10, i + ni * (j + nj * k), x, up - e.y, z, c});
    }
    const size_t want = std::min({size_t(v.units / per), places.size(), size_t(l.desc.maxParticles)});
    pocket = v.units - int64_t(want) * per;
    const auto less = [](const Place& a, const Place& b) { return a.over < b.over || (a.over == b.over && a.id < b.id); };
    if (want < places.size()) std::nth_element(places.begin(), places.begin() + ptrdiff_t(want), places.end(), less);
    std::sort(places.begin(), places.begin() + ptrdiff_t(want), [](const Place& a, const Place& b) { return a.id < b.id; });   // which ones is clear, their order is not
    l.grains.resize(want);
    for (size_t n = 0; n < want; ++n) {
        const Place& q = places[n];
        const int i = q.column % kN, j = q.column / kN;
        liq::Grain g{};
        const Vec3 at = l.toGrid({double(q.x), double(q.y), double(q.z)});
        g.x = at.x + 0.1f * (noise01(uint64_t(q.id), 1) - 0.5f); g.y = at.y + 0.1f * (noise01(uint64_t(q.id), 2) - 0.5f); g.z = at.z + 0.1f * (noise01(uint64_t(q.id), 3) - 0.5f);
        g.tag = float(n & 0xFFFFFF);
        g.u = 0.5f * (sw.u[Swash::at(i, j)] + sw.u[Swash::at(i + 1, j)]); g.w = 0.5f * (sw.w[Swash::at(i, j)] + sw.w[Swash::at(i, j + 1)]);
        l.grains[n] = g;
    }
    l.count = int32_t(want); l.keyed = false;
    on = true; calm = 0;
    for (Way& w : way) w = {};
}

// lake: over the middle of the hollow, m, the water outside each side. Where that stands higher than what comes over the rim
// nothing leaves: the two are one water there, and the exchange goes by the weir formula of the vessel.
void Tub::step(Vessel& v, Swash& sw, Vec3 pull, Vec3 turn, Vec3 turning, const float lake[4], float dt) {
    out.clear();
    Liquid& liquid = water[0];
    Liquid::Data& l = liquid.data();
    if (calm > 60) {   // it lies still, and so it stays as long as the pull is the same
        if (lengthSq(pull - rest) < 2.5e-3f && lengthSq(turning) < 1e-2f) { sw.calm = 100; sw.lively = 0; mean = {}; return; }
        calm = 0;
    }
    LiquidFrame& f = liquid.params.frame;
    f.pivot = {}; f.pull = pull; f.spin = turn; f.turning = turning;
    liquid.params.gravity = clampf(length(pull), 2, 30);
    liquid.step(dt);
    const Vec3 e = v.def.half;
    const float shelf = kShelf * l.h, roof = float(kPad + l.ny) - 0.6f;
    const bool closed[4] = {v.def.rim[0] > 2 * e.y * 1.0001f, v.def.rim[1] > 2 * e.y * 1.0001f, v.def.rim[2] > 2 * e.y * 1.0001f, v.def.rim[3] > 2 * e.y * 1.0001f};
    int32_t n = 0;
    double sum[3] = {}, speed = 0;
    for (int32_t a = 0; a < l.count; ++a) {
        liq::Grain g = l.grains[size_t(a)];
        const Vec3 x{(g.x - float(kPad)) * l.h + float(l.desc.origin.x), (g.y - float(kPad)) * l.h - e.y, (g.z - float(kPad)) * l.h + float(l.desc.origin.z)};
        int side = -2;
        if (x.x < -e.x - shelf) side = 0; else if (x.x > e.x + shelf) side = 1; else if (x.z < -e.z - shelf) side = 2; else if (x.z > e.z + shelf) side = 3;
        if (side >= 0 && closed[side]) side = -2;
        if (side >= 0 && x.y < lake[side]) {
            const float in = 0.4f * l.h;
            if (side < 2) { g.x = (side ? e.x - in : -e.x + in); g.x = (g.x - float(l.desc.origin.x)) / l.h + float(kPad); g.u = 0; }
            else { g.z = (side & 1 ? e.z - in : -e.z + in); g.z = (g.z - float(l.desc.origin.z)) / l.h + float(kPad); g.w = 0; }
            side = -2;
        } else if (side == -2 && g.y > roof && g.v > 0) side = -1;
        if (side != -2) {
            const float t = side >= 0 && side < 2 ? (x.z + e.z) / sw.dz : (x.x + e.x) / sw.dx;
            out.push_back({int8_t(side), uint8_t(std::clamp(int(t), 0, kN - 1)), x, {g.u, g.v, g.w}});
            continue;
        }
        sum[0] += double(g.u); sum[1] += double(g.v); sum[2] += double(g.w); speed += double(g.u * g.u + g.v * g.v + g.w * g.w);
        l.grains[size_t(n++)] = g;
    }
    if (n != l.count) { l.count = n; l.keyed = false; }
    const double m = n > 0 ? 1.0 / n : 0;
    mean = {float(sum[0] * m), float(sum[1] * m), float(sum[2] * m)};
    sw.lively = std::sqrt(float(speed * m)); sw.calm = 0;
    if (sw.lively < 0.02f && lengthSq(pull - rest) < 2.5e-3f && out.empty()) {
        if (++calm > 60) for (int32_t a = 0; a < l.count; ++a) l.grains[size_t(a)].u = l.grains[size_t(a)].v = l.grains[size_t(a)].w = 0;
    } else { calm = 0; rest = pull; }
    v.units -= int64_t(out.size()) * per;
    bin(v, sw);
}

void Tub::bin(Vessel& v, Swash& sw) {
    const Liquid::Data& l = water[0].data();
    const Vec3 e = v.def.half;
    const float fx = l.h / sw.dx, fz = l.h / sw.dz, ox = (float(l.desc.origin.x) + e.x) / sw.dx - float(kPad) * fx, oz = (float(l.desc.origin.z) + e.z) / sw.dz - float(kPad) * fz;
    const auto columnOf = [&](const liq::Grain& g) { return size_t(std::clamp(int(g.x * fx + ox), 0, kN - 1) + kN * std::clamp(int(g.z * fz + oz), 0, kN - 1)); };
    std::fill(first.begin(), first.end(), 0);
    float u[kN * kN] = {}, w[kN * kN] = {};
    list.resize(size_t(l.count));
    for (int32_t a = 0; a < l.count; ++a) { const liq::Grain& g = l.grains[size_t(a)]; const size_t c = columnOf(g); ++first[c + 1]; u[c] += g.u; w[c] += g.w; }
    size_t most = 0;
    for (size_t c = 0; c < size_t(kN * kN); ++c) {
        const int32_t n = first[c + 1];
        if (n > first[most + 1]) most = c;
        if (n > 0) { u[c] /= float(n); w[c] /= float(n); }
        sw.c[c] = int64_t(n) * per * Swash::kFine;
    }
    sw.c[most] += pocket * Swash::kFine;
    for (size_t c = 0; c < size_t(kN * kN); ++c) first[c + 1] += first[c];
    for (int32_t a = l.count - 1; a >= 0; --a) list[size_t(--first[columnOf(l.grains[size_t(a)]) + 1])] = a;   // leaves first[c + 1] = where c begins
    for (size_t c = 0; c < size_t(kN * kN); ++c) first[c] = first[c + 1];
    first[size_t(kN * kN)] = l.count;
    const double k = sw.part / double(sw.dx * sw.dz);
    for (size_t c = 0; c < size_t(kN * kN); ++c) v.deep[c] = float(double(sw.c[c]) * k);
    for (int j = 0; j < kN; ++j) for (int i = 1; i < kN; ++i) sw.u[Swash::at(i, j)] = 0.5f * (u[i - 1 + kN * j] + u[i + kN * j]);
    for (int j = 1; j < kN; ++j) for (int i = 0; i < kN; ++i) sw.w[Swash::at(i, j)] = 0.5f * (w[i + kN * (j - 1)] + w[i + kN * j]);
}

void Tub::put(const Vessel& v, Vec3 at, Vec3 spread, Vec3 speed, int64_t units, uint64_t id) {
    Liquid::Data& l = water[0].data();
    const Vec3 e = v.def.half;
    pocket += units;
    for (int n = 0; pocket >= per && l.count < l.desc.maxParticles; ++n) {
        Vec3 x = at;
        x.x += spread.x * (2 * noise01(id, uint64_t(3 * n)) - 1); x.y += spread.y * (2 * noise01(id, uint64_t(3 * n + 1)) - 1); x.z += spread.z * (2 * noise01(id, uint64_t(3 * n + 2)) - 1);
        x.x = clampf(x.x, -e.x + 0.01f, e.x - 0.01f); x.z = clampf(x.z, -e.z + 0.01f, e.z - 0.01f);
        x.y = clampf(x.y, 0.01f - e.y, e.y + 0.8f * kHead);
        for (const VesselBlock& b : v.def.blocks) if (b.high > 0 && std::fabs(x.x - b.x) < b.halfX && std::fabs(x.z - b.z) < b.halfZ) x.y = maxf(x.y, b.high - e.y + 0.01f);
        const Vec3 g = l.toGrid({double(x.x), double(x.y), double(x.z)});
        liq::Grain q{};
        q.x = g.x; q.y = g.y; q.z = g.z; q.u = speed.x; q.v = speed.y; q.w = speed.z;
        if (l.grains.size() <= size_t(l.count)) l.grains.push_back(q); else l.grains[size_t(l.count)] = q;
        ++l.count; l.keyed = false;
        pocket -= per;
    }
    calm = 0;
}

// The lowest ones of a column first; when it has none left, of the next ones.
void Tub::take(int column, int64_t units) {
    Liquid::Data& l = water[0].data();
    pocket -= units;
    calm = 0;
    while (pocket < 0) {
        int32_t best = -1;
        for (int r = 0; r < kN && best < 0; ++r) {
            float low = 1e9f;
            const int ci = column % kN, cj = column / kN;
            for (int j = std::max(cj - r, 0); j <= std::min(cj + r, kN - 1); ++j) for (int i = std::max(ci - r, 0); i <= std::min(ci + r, kN - 1); ++i) {
                if (std::max(std::abs(i - ci), std::abs(j - cj)) != r) continue;
                const size_t c = size_t(i + kN * j);
                for (int32_t q = first[c]; q < first[c + 1]; ++q) { const int32_t a = list[size_t(q)]; if (a >= 0 && l.grains[size_t(a)].x >= 0 && l.grains[size_t(a)].y < low) { low = l.grains[size_t(a)].y; best = q; } }
            }
        }
        if (best < 0) {   // all of it came in in this very step
            for (int32_t a = l.count - 1; a >= 0 && best < 0; --a) if (l.grains[size_t(a)].x >= 0) { l.grains[size_t(a)].x = -1; best = 0; }
            if (best < 0) return;
        } else { l.grains[size_t(list[size_t(best)])].x = -1; list[size_t(best)] = -1; }
        pocket += per;
    }
}

// What take() marked goes; before the next step and before anybody looks.
static void sweep(Liquid::Data& l) {
    int32_t n = 0;
    for (int32_t a = 0; a < l.count; ++a) if (l.grains[size_t(a)].x >= 0) { if (n != a) l.grains[size_t(n)] = l.grains[size_t(a)]; ++n; }
    if (n != l.count) { l.count = n; l.keyed = false; }
}

// Is its water to be a liquid in this step? The vessel is upright enough for columns if it is not one yet.
bool WaterSurface::Data::tubFor(const WaterParams& p, size_t k) {
    if (tub.vessel != int(k)) return false;
    Vessel& v = vessels[k];
    const float mean = v.volume / (4 * v.def.half.x * v.def.half.z);
    const bool wants = p.quality >= 0.5f && v.def.floorX > 0.999f && v.def.floorZ > 0.999f && mean > (tub.on ? kEnds : kBegins);
    if (!wants) { tub.on = false; return false; }
    if (!tub.on) {
        if (holds[k].swash.tipped) return false;
        if (tub.water.empty()) tub.make(v, unitVolume());
        tub.begin(v, holds[k].swash);
    }
    return true;
}
void WaterSurface::Data::tubSwept() { if (tub.on) sweep(tub.water[0].data()); }

void WaterSurface::setLiquidVessel(int vessel) {
    if (vessel == d_->tub.vessel) return;
    d_->tub = {};   // the columns have the same water
    if (vessel >= 0 && size_t(vessel) < d_->vessels.size() && d_->vessels[size_t(vessel)].alive && !d_->vessels[size_t(vessel)].def.enclosed) { d_->tub.vessel = vessel; d_->tub.make(d_->vessels[size_t(vessel)], d_->unitVolume()); }
}
int WaterSurface::liquidVessel() const { return d_->tub.vessel; }
bool WaterSurface::liquidVesselOn() const { return d_->tub.on; }
bool WaterSurface::liquidVesselSurface(LiquidMesh& out) {
    if (!d_->tub.on) return false;
    d_->tub.water[0].surface(out);
    return true;
}

}  // namespace d3::phys::dim3
