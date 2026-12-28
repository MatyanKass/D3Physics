// D3 Physics 3D: hollows of bodies that hold water of their own.
//
// One step of a vessel:
//   1. its water moves, driven by gravity minus the acceleration of the hollow: the columns of an open one (water3d_swash.cpp),
//      else the normal of its water plane swings about that pull;
//   2. water passes the rims (weir: 0.6 * 2/3 sqrt(2 g) H^1.5 per metre, less where both sides stand above the rim, after
//      Villemonte 1947 with the exponent 1/2 for 0.385) and the leaks (Torricelli);
//   3. its mass goes into the 6 x 6 system of the body, so a light barrel full of water stays calm.
// Why a plane is enough for a cabin: the centre of water of depth h in a box of length L goes sideways by slope L^2 / (12 h). With the
// frequency of the first wave, w^2 = g k tanh(k h) with k = pi / L, the swinging part of the mass is pi^2 / 12 = 0.82 in shallow
// water, where the first mode of the linear theory has 8 / pi^2 = 0.81 (Faltinsen & Timokha, Sloshing, 2009).
#include <algorithm>
#include <cmath>

#include "d3/core/detmath.h"
#include "liquid3d_impl.h"
#include "water3d_impl.h"
#include "water3d_six.h"
#include "world_impl.h"

namespace d3::phys::dim3 {

namespace {

constexpr float kSpill = 8e-6f;   // m^3: less than 8 ml waits at the rim for more
constexpr float kFilmSheet = 0.012f; // m: a thinner film over a rim throws no sheet
constexpr float kBead = 2.4e-7f;  // m^3: a drop of it, under 4 mm: it neither splits at birth nor falls apart

// The plane dot(n, x) = d below which the hollow holds this volume.
float levelOf(const Hull& hull, const Transform& at, Vec3 n, double volume, Submerged& sub) {
    float lo = 1e30f, hi = -1e30f;
    for (Vec3 q : hull.verts) { const float s = dot(n, at.p + rotate(at.q, q)); lo = minf(lo, s); hi = maxf(hi, s); }
    sub = {};
    if (!(volume > 0)) return lo;
    const HullView view = viewOf(hull);
    if (volume >= double(hull.volume)) { sub.volume = hull.volume; sub.center = at.p + rotate(at.q, hull.centroid); return hi; }
    float d = lo + (hi - lo) * float(volume / double(hull.volume));
    for (int k = 0; k < 24; ++k) {
        sub = submergedHull(view, at, n, d);
        const float off = float(double(sub.volume) - volume);
        if (std::fabs(off) <= 2e-6f * float(volume)) break;
        (off > 0 ? hi : lo) = d;
        float next = d - off / maxf(sub.waterline, 1e-9f);
        if (!(next > lo && next < hi)) next = 0.5f * (lo + hi);
        if (next == d) break;
        d = next;
    }
    return d;
}

float tanh1(float x) { const float e = det::exp(-2 * minf(x, 20.0f)); return (1 - e) / (1 + e); }

// Where the hollow is wide at this height above its floor, 0 .. 1 of the way up.
float wideAt(float floor, float up) { return floor + (1 - floor) * up; }

}  // namespace

// ---------------------------------------------------------------- adding and taking

int WaterSurface::addVessel(const VesselDef& def) {
    Data& d = *d_;
    const Vec3 e = def.half;
    if (def.body < 0 || !finite(def.centre) || !finite(e) || !(minf(e.x, minf(e.y, e.z)) > 1e-3f)) return -1;
    VesselDef v = def;
    v.floorX = clampf(std::isfinite(v.floorX) ? v.floorX : 1, 0.05f, 1); v.floorZ = clampf(std::isfinite(v.floorZ) ? v.floorZ : 1, 0.05f, 1);
    for (float& r : v.rim) if (!(r >= 0)) r = 2 * e.y;
    for (VesselBlock& q : v.blocks) if (v.enclosed || !(q.high > 0) || !std::isfinite(q.high) || !std::isfinite(q.x + q.z + q.halfX + q.halfZ)) q = {};
    for (VesselLeak& q : v.leaks) if (!(q.area > 0) || !std::isfinite(q.area) || !finite(q.at)) q = {}; else if (!(q.width > 0) || !std::isfinite(q.width)) q.width = 0;
    for (VesselGap& q : v.gaps) if (!(q.wide > 0) || !std::isfinite(q.wide) || !finite(q.a) || !finite(q.b) || !finite(q.out)) q = {};
    Vec3 corner[8];
    for (int i = 0; i < 8; ++i) corner[i] = {(i & 1 ? 1 : -1) * e.x * (i & 2 ? 1 : v.floorX), i & 2 ? e.y : -e.y, (i & 4 ? 1 : -1) * e.z * (i & 2 ? 1 : v.floorZ)};
    auto hull = buildHull(corner, 8);
    if (!hull) return -1;
    size_t k = 0;
    while (k < d.vessels.size() && d.vessels[k].alive) ++k;
    if (k == d.vessels.size()) { d.vessels.emplace_back(); d.holds.emplace_back(); }
    d.vessels[k] = {}; d.holds[k] = {};
    d.vessels[k].def = v; d.vessels[k].alive = true; d.vessels[k].capacity = hull->volume;
    d.vessels[k].centre = d.vessels[k].surface = d.desc.origin;
    d.holds[k].hull = std::move(hull);
    if (!v.enclosed) d.holds[k].swash.make(d.vessels[k], d.unitVolume());
    return int(k);
}

int64_t WaterSurface::Data::emptyVessel(size_t k) {
    int64_t all = vessels[k].units;
    if (tub.vessel == int(k)) tub.on = false;
    vessels[k].units = 0; vessels[k].volume = 0;
    std::fill(holds[k].swash.c.begin(), holds[k].swash.c.end(), 0); std::fill(vessels[k].deep.begin(), vessels[k].deep.end(), 0.0f);
    for (int64_t& q : holds[k].owed) { all += q; q = 0; }
    holds[k].got = 0; holds[k].gotP = holds[k].gotL = {};
    return all;
}

void WaterSurface::removeVessel(int vessel) {
    Data& d = *d_;
    if (vessel < 0 || size_t(vessel) >= d.vessels.size() || !d.vessels[size_t(vessel)].alive) return;
    Vessel& v = d.vessels[size_t(vessel)];
    const int64_t all = d.emptyVessel(size_t(vessel));
    int i, j;
    d.inflow -= all - (d.cellOf(v.centre.x, v.centre.z, i, j) && d.b[d.at(i, j)] < kWall ? d.giveSpread(i, j, all) : 0);
    v = {}; d.holds[size_t(vessel)] = {};
    if (d.tub.vessel == vessel) d.tub = {};
}

const std::vector<Vessel>& WaterSurface::vessels() const { return d_->vessels; }

int64_t WaterSurface::giveVessel(int vessel, int64_t units) {
    Data& d = *d_;
    if (vessel < 0 || size_t(vessel) >= d.vessels.size() || !d.vessels[size_t(vessel)].alive || units <= 0) return 0;
    Vessel& v = d.vessels[size_t(vessel)];
    const int64_t fits = std::clamp<int64_t>(int64_t(double(v.capacity) / d.unitVolume()) - v.units, 0, units);
    v.units += fits; d.inflow += fits;
    if (d.tub.vessel == vessel) d.tub.on = false;   // the next step takes it over from the columns
    if (Data::Swash& w = d.holds[size_t(vessel)].swash; !w.c.empty()) w.flood(v, fits * Data::Swash::kFine, 0, 0);
    v.volume = float(double(v.units) * d.unitVolume());
    return fits;
}
int64_t WaterSurface::takeVessel(int vessel, int64_t units) {
    Data& d = *d_;
    if (vessel < 0 || size_t(vessel) >= d.vessels.size() || !d.vessels[size_t(vessel)].alive || units <= 0) return 0;
    Vessel& v = d.vessels[size_t(vessel)];
    const int64_t took = std::min(units, v.units);
    v.units -= took; d.inflow -= took;
    if (d.tub.vessel == vessel) d.tub.on = false;
    if (Data::Swash& w = d.holds[size_t(vessel)].swash; !w.c.empty()) w.drain(v, took * Data::Swash::kFine);
    v.volume = float(double(v.units) * d.unitVolume());
    return took;
}

// ---------------------------------------------------------------- over the rim

// Water that leaves at a place of the rim (or a leak: along = 0). A piece of a sheet where it falls, else straight into the cell.
// lumpy: the liquid of a tub, hollow: m/s, of the rim itself. thick: m, of the water as it goes over. A film thinner than kFilmSheet would be torn into clouds by the wall it runs down: a few drops of it show, the rest is below.
void WaterSurface::Data::spill(const WaterParams& p, const DVec3& at1, Vec3 along, Vec3 out, Vec3 v, float speed, float thick, float fall, int64_t units, float dt, uint64_t place, float run, bool lumpy, Vec3 hollow) {
    if (units <= 0) return;
    const Vec3 way = v + out * speed;
    const float flight = dt * float(sheetStride(p.quality));   // s between two pieces of one place
    const bool sheet = lengthSq(along) > 0;
    if (at1.x > keepOut[0] && at1.x < keepOut[2] && at1.z > keepOut[1] && at1.z < keepOut[3] && !(fall > 0.12f && p.livingSpray)) {
        // The height field is a copy here. As drops it gets into the liquid, a few particles at a time.
        while (units > 0 && int(drops.size()) < desc.maxDrops) {
            SprayDrop d;
            d.units = int32_t(std::min<int64_t>(units, int64_t(0.0015 / unitVolume())));
            d.radius = det::cbrt(float(double(d.units) * unitVolume() * 0.2387324146));
            d.position = moved(at1, out * (0.06f + 0.5f * dx));
            d.velocity = way;
            drops.push_back(d);
            units -= d.units;
        }
        if (units <= 0) return;
    }
    if (p.livingSpray && fall > 0.12f && (!sheet || thick < kFilmSheet)) {   // and what a hole lets out: a thin jet
        const int64_t one = std::max<int64_t>(1, int64_t(double(kBead) / unitVolume()));
        for (int k = 0; k < 1 && units >= one && int(drops.size()) < dropRoom(p.quality); ++k) {
            SprayDrop d;
            d.units = int32_t(one); d.radius = det::cbrt(float(double(one) * unitVolume() * 0.2387324146));
            d.position = moved(at1, out * 0.07f + along * (2 * noise01(steps * 131 + 13, place * 3 + uint64_t(k)) - 1));
            d.velocity = way;
            drops.push_back(d);
            units -= one;
        }
    } else if (p.livingSpray && fall > 0.12f && int(drops.size()) < dropRoom(p.quality) && units < 2000000000) {
        SprayDrop d;
        d.units = int32_t(units);
        d.radius = det::cbrt(float(double(units) * unitVolume() * 0.2387324146));
        d.position = moved(at1, out * 0.01f + Vec3{0, minf(d.radius, 0.02f), 0});
        d.velocity = way;
        // What runs along the rim faster than over it, or in a lump no wider than two hands, makes no sheet: its piece would be a
        // flat strip. It falls as drops of all sizes.
        const float across = length(cross(along, way - v)), slides = std::fabs(dot(way - hollow, along)) / maxf(length(along), 1e-3f);
        const bool strip = sheet && lumpy && (length(along) < 0.11f || slides > 1.5f * speed || across < 0.5f * length(along) * length(way - v));
        if (strip) {
            const float r1 = noise01(steps * 131 + 17, place), r2 = noise01(steps * 131 + 19, place);
            d.fine = 0.0015f + 0.007f * r1 * r1; d.spread = clampf(0.6f * length(along), 0.02f, 0.09f); d.loose = 0.15f + 0.3f * r2;
        } else if (sheet) {
            // Longer than its way in one step, so that the pieces of one place lie over each other; and each place is ahead of
            // its neighbours by a part of a step of its own, or the pieces of a row would stand like stairs.
            d.span = 0.5f * flight * 1.35f;
            const float lead = flight * 0.5f * noise01(97, place);
            d.position = moved(d.position, out * (speed * lead) + Vec3{0, -0.5f * p.gravity * lead * lead, 0});
            d.velocity.y -= p.gravity * lead;
            d.wide = along; d.source = v;
            d.along = (d.velocity - d.source) * d.span;
            d.grain[0] = float(at1.x * double(along.x) + at1.z * double(along.z)) / maxf(length(along), 1e-3f); d.grain[1] = -speed * float(steps & 0xFFFFF) * dt; d.grain[2] = length(d.along);
            if (run > 0 && speed < 3) { d.pours = true; d.grain[0] = run; d.grain[1] = -float(steps % 4096) / 40; d.torn = 0; }   // calmly over an edge
            else d.torn = 0.3f * noise01(steps * 131 + 11, uint64_t(drops.size()));
        }
        drops.push_back(d);
        return;
    }
    int i, j;
    if (!cellOf(at1.x + double(out.x * (0.06f + 0.75f * dx)), at1.z + double(out.z * (0.06f + 0.75f * dx)), i, j) || b[at(i, j)] >= kWall) { inflow -= units; return; }
    const size_t c = at(i, j);
    const float ux = 0.5f * (u[c] + u[c - 1]), wz = 0.5f * (w[c] + w[c - size_t(stride)]);
    const int64_t fitted = give(i, j, units);
    if (at1.x > keepOut[0] && at1.x < keepOut[2] && at1.z > keepOut[1] && at1.z < keepOut[3]) fallen.push_back({i, j, int32_t(std::min<int64_t>(fitted, 2000000000))});
    shove(c, double(fitted), way.x - ux, way.z - wz);
    inflow -= units - fitted;
}

// What a gap lets out: a thin curtain as long as the piece that runs, and drips when there is too little for one.
void WaterSurface::Data::seep(const WaterParams& p, const DVec3& at1, Vec3 along, Vec3 out, Vec3 v, float speed, float wide, bool below, int64_t units, float dt, uint64_t place, float run) {
    const Vec3 flat{out.x, 0, out.z}, level = lengthSq(flat) > 1e-4f ? normalize(flat) : Vec3{1, 0, 0};
    const bool copy = at1.x > keepOut[0] && at1.x < keepOut[2] && at1.z > keepOut[1] && at1.z < keepOut[3];
    if (!p.livingSpray || below || copy || int(drops.size()) >= dropRoom(p.quality)) { spill(p, at1, {}, level, v, speed, 0, below ? 0.0f : 1.0f, units, dt, place); return; }
    const float flight = dt * float(sheetStride(p.quality)), volume = float(double(units) * unitVolume());
    SprayDrop d;
    d.units = int32_t(std::min<int64_t>(units, 2000000000));
    d.radius = det::cbrt(volume * 0.2387324146f);
    d.position = moved(at1, out * 0.012f);
    d.velocity = v + out * speed;
    const float area = 2 * length(along) * maxf(speed * flight, 1e-4f);
    if (volume / area > 0.3f * wide * 0.6f && speed > 0.25f) {   // it is a sheet; else single drops fall off the edge
        d.span = 0.5f * flight * 1.9f;
        const float lead = flight * 0.5f * noise01(97, place);
        d.position = moved(d.position, out * (speed * lead) + Vec3{0, -0.5f * p.gravity * lead * lead, 0});
        d.velocity.y -= p.gravity * lead;
        d.wide = along; d.source = v; d.along = (d.velocity - d.source) * d.span;
        d.grain[0] = run; d.grain[1] = -float(steps % 4096) / 40; d.grain[2] = length(d.along);   // the threads stand where the gap makes them
        d.pours = true;
    } else {
        d.position = moved(d.position, along * (2 * noise01(steps * 131 + 13, place) - 1));
        if (d.radius > 0.0025f) { d.fine = 0.0022f; d.spread = minf(0.5f * length(along), 0.05f); d.loose = 0.15f; }
    }
    drops.push_back(d);
}

// What comes into vessel k at r from its middle with this velocity; returns how much of it there was room for. The caller books the rest.
int64_t WaterSurface::Data::intoVessel(size_t k, Vec3 r, Vec3 velocity, int64_t units, float density) {
    Vessel& v = vessels[k];
    const int64_t fits = std::clamp<int64_t>(int64_t(double(v.capacity) / unitVolume()) - v.units, 0, units);
    if (fits <= 0) return 0;
    v.units += fits;
    if (Swash& w = holds[k].swash; !w.c.empty()) {
        const Vec3 q = invRotate(v.rotation, r), e = v.def.half;
        const int c = w.column(v, clampf(q.x, -e.x, e.x), clampf(q.z, -e.z, e.z));
        const Vec3 speed = invRotate(v.rotation, velocity - holds[k].v);
        w.put(v, c % Swash::kN, c / Swash::kN, fits * Swash::kFine, speed);
        if (inTub(k)) tub.put(v, {q.x, maxf(q.y, v.floor[size_t(c)] + v.deep[size_t(c)] - e.y), q.z}, Vec3{0.04f, 0.03f, 0.04f}, speed, fits, steps * 1000003u + uint64_t(v.units));
    }
    const float m = float(double(fits) * unitVolume()) * density;
    holds[k].got += fits; holds[k].gotP += velocity * m; holds[k].gotL += cross(holds[k].at.p + r, velocity * m);
    v.foam = minf(1, v.foam + float(double(fits) * unitVolume()) * 6 / (4 * v.def.half.x * v.def.half.z * 0.1f));
    return fits;
}

// A drop that came down in a hollow stays there. The drop is where it is at the end of the step and the hollow where it was at
// the beginning: without its way a fast car would drive over the water that has just run out behind it.
bool WaterSurface::Data::dropInVessel(const SprayDrop& d, bool lands, float density, float dt) {
    for (size_t k = 0; k < vessels.size(); ++k) {
        Vessel& v = vessels[k];
        if (!v.alive || v.def.enclosed || !holds[k].known) continue;
        const Vec3 r = between(v.centre, d.position) - holds[k].v * dt, e = v.def.half;
        if (lengthSq(r) > lengthSq(e)) continue;
        const Vec3 q = invRotate(v.rotation, r);
        const float up = (q.y + e.y) / (2 * e.y);
        if (up < -0.1f || up > 1 || std::fabs(q.x) > e.x * wideAt(v.def.floorX, maxf(up, 0)) || std::fabs(q.z) > e.z * wideAt(v.def.floorZ, maxf(up, 0))) continue;
        const int c = holds[k].swash.column(v, q.x, q.z);
        const float high = c < 0 ? 0 : v.floor[size_t(c)] + v.deep[size_t(c)];
        if (!lands && q.y + e.y > high + 0.03f + minf(d.radius, 0.02f) && d.held < 0.03f) return false;
        const int64_t fits = intoVessel(k, r, d.velocity, d.units, density);
        if (fits < d.units) { int i, j; const int64_t rest1 = d.units - fits; inflow -= rest1 - (cellOf(d.position.x, d.position.z, i, j) && this->b[at(i, j)] < kWall ? give(i, j, rest1) : 0); }
        return true;
    }
    return false;
}

float WaterSurface::Data::besideBody(const World& world, const Body& b, Vec3 at1, Vec3 out) const {
    const World::Data& wd = world.data();
    const double px = b.x.x + double(at1.x), pz = b.x.z + double(at1.z);
    Aabb box = b.shape >= 0 ? wd.shapes[size_t(b.shape)].fat : Aabb{};
    for (int32_t s = b.shape; s >= 0; s = wd.shapes[size_t(s)].next) box = unite(box, wd.shapes[size_t(s)].fat);
    float far = 1e9f;
    if (std::fabs(out.x) > 1e-3f) far = minf(far, ((out.x > 0 ? box.hi.x : box.lo.x) - float(px)) / out.x);
    if (std::fabs(out.z) > 1e-3f) far = minf(far, ((out.z > 0 ? box.hi.z : box.lo.z) - float(pz)) / out.z);
    return clampf(far, 0, 100) + dx;
}

// Each piece of the line by itself: 0.6 wide sqrt(2 g head) per metre, the sharp-edged slot of the textbooks (Torricelli, with
// the discharge coefficient 0.60 to 0.62 of a long slit, e.g. Idelchik, Handbook of Hydraulic Resistance). In a gap under a few
// tenths of a mm it would be less, the walls hold the water there; a drip is what remains of that here.
template <class A1, class A2, class A3, class A4>
bool WaterSurface::Data::gapFlow(const WaterParams& p, World& world, float dt, size_t k, const Body& b, const Mat3& R, Vec3 here, float press, float room, A1&& in, A2&& take, A3&& give1, A4&& carry) {
    Vessel& v = vessels[k];
    Hold& o = holds[k];
    const float g = maxf(length(world.params.gravity), 1e-3f), yc = float(b.x.y - desc.origin.y), rho1 = maxf(p.density, 1.0f);
    const double unit = unitVolume();
    const Vec3 e = v.def.half;
    const bool throws = steps % uint64_t(sheetStride(p.quality)) == 0;
    bool flows = false;
    for (int n = 0; n < VesselDef::kGaps; ++n) {
        const VesselGap& q = v.def.gaps[n];
        if (!(q.wide > 0)) continue;
        int64_t* owed = o.owed + 4 * kSpouts + VesselDef::kLeaks + n * kPieces;
        const Vec3 la = q.a - v.def.centre, lb = q.b - v.def.centre, run = lb - la, half = (la + lb) * 0.5f;
        const float all = length(run);
        const int many = std::clamp(int(all / 0.1f + 0.5f), 1, kPieces);
        const Vec3 face = lengthSq(q.out) > 0 ? normalize(q.out) : std::fabs(half.x) / e.x >= std::fabs(half.z) / e.z ? Vec3{half.x > 0 ? 1.0f : -1.0f, 0, 0} : Vec3{0, 0, half.z > 0 ? 1.0f : -1.0f};
        const Vec3 out = mul(R, face), flat{out.x, 0, out.z}, level = lengthSq(flat) > 0.05f ? normalize(flat) : Vec3{};
        const Vec3 middle = o.at.p + mul(R, half), away1 = lengthSq(level) > 0 ? level : normalize(Vec3{middle.x, 0, middle.z + 1e-6f});
        const float far = besideBody(world, b, middle, away1), each = all / float(many);
        float y = 0;
        const double px = b.x.x + double(middle.x + away1.x * far), pz = b.x.z + double(middle.z + away1.z * far);
        const bool lake = levelAt(px, pz, y);
        const Vec3 stream = lake ? currentAt(px, pz) : Vec3{};
        float fast[kPieces] = {}; bool wet[kPieces] = {}, under[kPieces] = {};
        for (int m = 0; m < many; ++m) {
            const Vec3 l = la + run * ((float(m) + 0.5f) / float(many)), at1 = o.at.p + mul(R, l);
            const float head = in(l), to = lake ? maxf(0, y - yc - at1.y) : 0;
            under[m] = to > 0;
            if (head <= 0 && to <= 0) continue;
            const float differs = std::fabs(head - to), speed = std::sqrt(2 * (head > to ? press : g) * differs);
            const double cubic = std::min(double(0.6f * q.wide * each * speed * dt), double(room * differs));
            const Vec3 hole = here + cross(b.w, at1 - o.at.p);
            // the least flow is by the unit: what is less than one waits for its turn
            const int64_t want = int64_t(minf(float(cubic / unit) + noise01(steps * 977u + uint64_t(k), uint64_t(n * kPieces + m)), 2e9f));
            if (want <= 0) continue;
            if (to > head) {
                const int64_t got = takeAround(px, pz, dx, std::min(want, int64_t(double(v.capacity) / unit) - v.units));
                if (got <= 0) continue;
                flows = true; carry(at1, stream, got, true);
                give1(l, tmul(R, stream - hole - out * (0.5f * speed)), got);
                v.foam = minf(1, v.foam + float(double(got) * unit) * 3 / (4 * e.x * e.z * 0.1f));
            } else {
                const int64_t gone = take(l, want);
                if (gone <= 0) continue;
                owed[m] += gone; flows = true; wet[m] = true;
                // A gap between two panels is longer than wide and bent: it runs full, the loss is in its speed, not in a narrowed
                // jet (full pipe: discharge coefficient 1/sqrt(1 + losses), 0.6 at losses of 1.8 heads: inlet, bend, walls).
                fast[m] = 0.6f * speed; carry(at1, hole + out * fast[m], gone, false);
            }
        }
        // The curtain: neighbours that run go together, no more than a quarter of a metre in one piece.
        const int block = std::clamp(int(0.26f / each + 0.5f), 1, kPieces);
        for (int a = 0; a < many;) {
            if (owed[a] <= 0) { ++a; continue; }
            int to = a; int64_t sum = 0; float speed = 0; bool runs = false, below = false;
            while (to < many && to - a < block && owed[to] > 0) { sum += owed[to]; speed += fast[to]; runs |= wet[to]; below |= under[to]; ++to; }
            const float parts = float(to - a);
            speed /= parts;
            if (!runs || below || (throws && double(sum) * unit > double(kSpill) * 0.25)) {
                const Vec3 mid = la + run * ((float(a) + 0.5f * parts) / float(many)), at1 = o.at.p + mul(R, mid);
                const Vec3 half1 = mul(R, run) * (0.5f * parts / float(many)), mine = here + cross(b.w, at1 - o.at.p);
                const uint64_t place = uint64_t(k) * 1024 + uint64_t(n * kPieces + a);
                const float at2 = length(run) * (float(a) + 0.5f * parts) / float(many) + 1.7f * float(n);
                // Out of an upright seam: what is too slow for its surface tension stays on the paint and runs down it (Weber number
                // of the film; the limit of about 25 is a guess after jets that cling to a spout, Duez et al. 2010, PRL 104, 084503).
                const float weber = rho1 * speed * speed * q.wide / 0.072f, stays = std::fabs(half1.y) > 0.7f * length(half1) ? clampf(1.2f - weber / 25, 0.3f, 1.0f) : 0;
                const int64_t film = below ? 0 : int64_t(double(sum) * double(stays));
                if (film > 0) seep(p, moved(b.x, at1), half1, out, mine - Vec3{0, 0.4f, 0}, 0.12f * speed, q.wide, below, film, dt, place + 512, at2 + 0.4f);
                if (sum > film) seep(p, moved(b.x, at1), half1, out, mine, speed, q.wide, below, sum - film, dt, place, at2);
                for (int m = a; m < to; ++m) owed[m] = 0;
            }
            a = to;
        }
    }
    return flows;
}

void WaterSurface::Data::fillVessels(const WaterParams& p, World& world, float dt) {
    World::Data& wd = world.data();
    const Vec3 pull = world.params.gravity;
    const float g = maxf(length(pull), 1e-3f), rho = maxf(p.density, 1.0f);
    const double unit = unitVolume();
    for (size_t k = 0; k < vessels.size(); ++k) {
        Vessel& v = vessels[k];
        Hold& o = holds[k];
        if (!v.alive) continue;
        o.pulls = o.done = false; o.mass = 0;
        if (!wd.valid(v.def.body)) {   // its body is gone: the water falls down where it was
            const int64_t all = emptyVessel(k);
            int i, j;
            inflow -= all - (cellOf(v.centre.x, v.centre.z, i, j) && this->b[at(i, j)] < kWall ? giveSpread(i, j, all) : 0);
            v = {}; o = {};
            continue;
        }
        const int slot = slotOf(v.def.body);
        const Body& b = wd.bodies[size_t(slot)];
        const Vec3 e = v.def.half;
        const Quat axes = conj(b.axes);
        o.at = {rotate(b.q, rotate(axes, v.def.centre - b.center)), b.q * axes};
        const Mat3 R = toMat3(o.at.q);
        v.centre = moved(b.x, o.at.p); v.rotation = o.at.q;
        const bool awake = b.awake >= 0;
        const Vec3 here = awake || b.type == BodyType::Kinematic ? b.v + cross(b.w, o.at.p) : Vec3{};
        v.held = !v.def.enclosed && b.x.x > keepOut[0] && b.x.x < keepOut[2] && b.x.z > keepOut[1] && b.x.z < keepOut[3];
        if (!std::isfinite(b.x.x + b.x.y + b.x.z) || !finite(here)) {
            v.force = v.torque = {};
            o.known = o.solved = false; o.swing = o.drift = o.gotP = o.gotL = {}; o.got = 0;
            continue;
        }
        Swash& sw = o.swash;
        const bool open = !sw.c.empty(), moves = awake || b.type == BodyType::Kinematic;
        if (open) {
            sw.look(v, dt);
            Vec3 a = o.known && moves ? (here - o.v) * (1 / dt) : Vec3{}, turning = o.known && moves ? (b.w - sw.spin) * (1 / dt) : Vec3{};
            const float fast = length(a), most = 3 * g / maxf(e.x, e.z);
            if (!(fast < 50 * g)) { a = {}; turning = {}; }   // it was put somewhere else
            else if (fast > 3 * g) a = a * (3 * g / fast);
            if (const float t = length(turning); t > most) turning = turning * (most / t);
            const Vec3 spin = moves ? b.w : Vec3{}, down = tmul(R, pull - a);
            sw.spin = spin;
            const Vec3 felt = tmul(R, a - pull) * (1 / g);
            sw.felt = o.known ? sw.felt + (felt - sw.felt) * minf(1, dt / 0.12f) : felt;
            const float strong = length(sw.felt), upright = strong > 0.05f ? sw.felt.y / strong : R.cy.y;
            const bool liquid = tubFor(p, k);
            if (liquid) sw.tipped = false;
            else if (sw.tipped ? upright > 0.42f : upright < 0.31f) {   // 65 and 72 degrees
                sw.tipped = !sw.tipped;
                if (!sw.tipped) { std::fill(sw.u.begin(), sw.u.end(), 0.0f); std::fill(sw.w.begin(), sw.w.end(), 0.0f); }
                else { o.leant = strong > 0.05f ? sw.felt * (1 / strong) : Vec3{0, 1, 0}; o.swing = {}; }
            }
            if (!sw.tipped) { fillOpen(p, world, dt, k, slot, R, here, pull, down, tmul(R, spin), tmul(R, turning)); continue; }
        }

        // ---- the water plane swings
        // The surface and its swing are kept in the body's own frame: in a motion faster than its waves the water goes with the
        // walls, and it finds the level at the pace of those waves. (Kept in the world's frame it was level at once however fast
        // the hollow turned; shallow water in a long hollow then leapt from end to end and threw the body about.)
        const Vec3 was = o.known ? mul(R, o.leant) : v.normal;
        Submerged sub;
        float level;
        const bool begins = o.known && v.units > 0;
        {
            Vec3 a = o.known ? (here - o.v) * (1 / dt) : Vec3{};
            const float fast = length(a);
            if (!(fast < 50 * g)) a = {};                  // it was put somewhere else
            else if (fast > 3 * g) a = a * (3 * g / fast);
            const Vec3 felt = a - pull;
            const float strong = length(felt);
            const Vec3 to = strong > 0.05f * g ? felt * (1 / strong) : v.normal;
            if (!begins) { v.normal = to; o.swing = {}; o.drift = {}; }
            else {
                v.normal = was;
                Vec3 swing = mul(R, o.swing);
                levelOf(*o.hull, o.at, v.normal, double(v.units) * unit, sub);
                const float deep = sub.volume / maxf(sub.waterline, 1e-6f);
                const Vec3 off = to - v.normal, axis[3] = {R.cx, R.cy, R.cz};
                const float side[3] = {(1 + v.def.floorX) * e.x, 2 * e.y, (1 + v.def.floorZ) * e.z};
                Vec3 back;
                float slowest = 1e9f;
                for (int q = 0; q < 3; ++q) {
                    const float wave = 3.14159265f / side[q], w2 = minf(strong * wave * tanh1(wave * deep), 0.5f / (dt * dt));
                    back += axis[q] * (w2 * dot(off, axis[q]));
                    if (q != 1) slowest = minf(slowest, w2);
                }
                // walls and eddies: 1 % of the critical damping for a ripple, more the higher it swashes (tuned)
                const float brake = p.damping + std::sqrt(slowest) * (0.02f + 2 * v.def.baffled + 0.5f * length(off));
                swing = (swing + back * dt) * (1 / (1 + brake * dt));
                v.normal = normalize(v.normal + swing * dt);
                swing -= v.normal * dot(swing, v.normal);
                const float lean = dot(v.normal, to);
                if (lean < 0.5f && strong > 0.5f * g) {   // no steeper than 60 degrees against the pull; nearly weightless there is no such angle
                    const Vec3 across = v.normal - to * lean;
                    v.normal = lengthSq(across) > 1e-8f ? normalize(to * 0.5f + normalize(across) * 0.8660254f) : to;
                    swing = {};
                }
                o.swing = tmul(R, swing);
            }
        }
        level = levelOf(*o.hull, o.at, v.normal, double(v.units) * unit, sub);

        // ---- in and out
        const float yc = float(b.x.y - desc.origin.y), room = 4 * e.x * e.z;
        const int64_t before = v.units, holdsAt = int64_t(double(v.capacity) / unit);
        Vec3 inP = o.gotP, inL = o.gotL;
        int64_t fresh = o.got;
        o.gotP = o.gotL = {}; o.got = 0;
        bool flows = fresh > 0;
        // water that comes in at p with speed c; what goes out leaves with it instead of the speed of the rest
        const auto carry = [&](Vec3 at1, Vec3 c, int64_t units, bool in) {
            const Vec3 m = c * (float(double(units) * unit) * rho);
            if (in) { inP += m; inL += cross(at1, m); fresh += units; }
            else {
                const Vec3 rest1 = (here + cross(b.w, sub.center - o.at.p)) * (float(double(units) * unit) * rho);
                inP -= m - rest1; inL -= cross(at1, m) - cross(sub.center, rest1);
            }
        };
        const auto wantOf = [&](double cubic) { return int64_t(minf(float(cubic / unit), 2e9f)); };
        if (!v.def.enclosed)
            for (int s = 0; s < 4; ++s) {
                const float high = v.def.rim[s];
                if (high > 2 * e.y * 1.0001f) continue;
                const float up = high / (2 * e.y), sign = s & 1 ? 1.0f : -1.0f, wx = e.x * wideAt(v.def.floorX, up), wz = e.z * wideAt(v.def.floorZ, up);
                const float run = s < 2 ? wz : wx;
                const int many = std::clamp(int(std::ceil(2 * run / maxf(2 * dx, 0.25f))), 1, kSpouts);
                const float ds = 2 * run / float(many);
                const Vec3 outward = (s < 2 ? R.cx : R.cz) * sign, edge = s < 2 ? R.cz : R.cx;
                const Vec3 flat{outward.x, 0, outward.z}, out = lengthSq(flat) > 1e-4f ? normalize(flat) : Vec3{};
                for (int q = 0; q < many; ++q) {
                    const float t = -run + (float(q) + 0.5f) * ds;
                    const Vec3 at1 = o.at.p + mul(R, s < 2 ? Vec3{sign * wx, high - e.y, t} : Vec3{t, high - e.y, sign * wz}), beside = at1 + out * (0.06f + 0.75f * dx);
                    const double px = b.x.x + double(beside.x), pz = b.x.z + double(beside.z);
                    const float in = v.units > 0 ? maxf(0, level - dot(v.normal, at1)) : 0;
                    float y = 0;
                    const bool lake = levelAt(px, pz, y);
                    const float to = lake ? maxf(0, y - yc - at1.y) : 0;
                    int64_t& owed = o.owed[s * kSpouts + q];
                    if (in <= 0 && to <= 0 && owed == 0) continue;
                    const Vec3 rim = here + cross(b.w, at1 - o.at.p);
                    const float more = maxf(in, to), less = minf(in, to), part = more > 0 ? less / more : 0;
                    double cubic = double(0.4f * std::sqrt(2 * g) * ds * more * std::sqrt(more) * std::sqrt(maxf(0, 1 - part * std::sqrt(part))) * dt);
                    cubic = std::min(cubic, double(0.5f * room * std::fabs(to - in)));   // no further than level
                    if (to > in && v.held) {}   // in a LiquidZone it comes over the rim as liquid, see LiquidZone::Data::exchangeDrops()
                    else if (to > in) {
                        const Vec3 c = currentAt(px, pz);
                        cubic += double(maxf(0, dot(Vec3{rim.x - c.x, 0, rim.z - c.z}, out)) * 0.6f * to * ds * dt);   // it is driven against the water
                        const int64_t got = takeAround(px, pz, maxf(0.5f * ds, dx), std::min(wantOf(cubic), holdsAt - v.units));
                        v.units += got;
                        if (got > 0) { flows = true; carry(at1, {c.x, minf(rim.y, 0), c.z}, got, true); v.foam = minf(1, v.foam + float(double(got) * unit) * 6 / (room * 0.1f)); }
                    } else if (in > 0) {
                        const int64_t gone = std::min(wantOf(cubic), v.units);
                        const float speed = std::sqrt(0.6667f * g * in);
                        v.units -= gone; owed += gone;
                        if (gone > 0) { flows = true; carry(at1, rim + out * speed, gone, false); }
                    }
                    const bool stops = !(in > to);
                    if (owed > 0 && (stops || (steps % uint64_t(sheetStride(p.quality)) == 0 && double(owed) * unit > double(kSpill)))) {
                        int i, j;
                        const float fall = lake ? at1.y + yc - y : cellOf(px, pz, i, j) ? at1.y + yc - surfaceUnits(at(i, j)) : 1.0f;
                        spill(p, moved(b.x, at1), edge * (0.5f * ds), out, rim, std::sqrt(0.6667f * g * in), 0.69f * in, fall, owed, dt, uint64_t(k) * 128 + uint64_t(s * kSpouts + q));
                        owed = 0;
                    }
                }
            }
        for (int n = 0; n < VesselDef::kLeaks; ++n) {
            const VesselLeak& q = v.def.leaks[n];
            int64_t& owed = o.owed[4 * kSpouts + n];
            if (!(q.area > 0)) continue;
            const Vec3 at1 = rotate(b.q, rotate(axes, q.at - b.center)), away = at1 - o.at.p;
            const Vec3 flat{away.x, 0, away.z}, out = lengthSq(flat) > 1e-6f ? normalize(flat) : Vec3{1, 0, 0};
            const float in = v.units > 0 ? maxf(0, level - dot(v.normal, at1)) : 0;
            // the lake beside the whole body: in the place of a hull the grid has no level of its own
            float to = 0;
            double px = b.x.x + double(at1.x), pz = b.x.z + double(at1.z);
            {
                const float far = besideBody(world, b, at1, out);
                px += double(out.x * far); pz += double(out.z * far);
                float y;
                if (levelAt(px, pz, y)) to = maxf(0, y - yc - at1.y);
            }
            if (in <= 0 && owed > 0) { spill(p, moved(b.x, at1), {}, out, here + cross(b.w, away), 0, 0, to > 0 ? 0.0f : 1.0f, owed, dt, uint64_t(k) * 128 + uint64_t(4 * kSpouts + n)); owed = 0; }
            if (in <= 0 && to <= 0) continue;
            const float head = std::fabs(in - to), speed = std::sqrt(2 * g * head);
            const double cubic = std::min(double(0.6f * q.area * speed * dt), double(0.5f * room * head));
            const Vec3 hole = here + cross(b.w, away);
            if (to > in) {
                const Vec3 c = currentAt(px, pz);
                const int64_t got = takeAround(px, pz, dx, std::min(wantOf(cubic), holdsAt - v.units));
                v.units += got;
                if (got > 0) { flows = true; carry(at1, c, got, true); }
            } else {
                const int64_t gone = std::min(wantOf(cubic), v.units);
                v.units -= gone;
                if (gone > 0) { flows = true; carry(at1, hole + out * speed, gone, false); {
                    owed += gone;
                    if (to > 0 || (steps % uint64_t(sheetStride(p.quality)) == 0 && double(owed) * unit > double(kSpill))) { spill(p, moved(b.x, at1), Vec3{-out.z, 0, out.x} * (0.5f * q.width), out, hole, speed, q.width > 0 ? q.area / q.width : 0, to > 0 ? 0.0f : 1.0f, owed, dt, uint64_t(k) * 128 + uint64_t(4 * kSpouts + n)); owed = 0; }
                } }
            }
        }
        flows |= gapFlow(p, world, dt, k, b, R, here, g, 0.5f * room / float(kPieces),
            [&](Vec3 l) { return v.units > 0 ? maxf(0, (level - dot(v.normal, o.at.p + mul(R, l))) ) : 0.0f; },
            [&](Vec3, int64_t want) { const int64_t gone = std::min(want, v.units); v.units -= gone; return gone; },
            [&](Vec3, Vec3, int64_t got) { v.units += got; }, carry);
        v.foam *= 1 / (1 + dt / 1.2f);
        if (v.foam < 1e-3f) v.foam = 0;

        // ---- where the water is now, and what that asks of the body
        v.volume = float(double(v.units) * unit);
        if (v.units != before || !begins) level = levelOf(*o.hull, o.at, v.normal, double(v.units) * unit, sub);
        const Vec3 above = v.normal * (level - dot(v.normal, o.at.p));
        v.surface = moved(v.centre, above);
        const bool still = lengthSq(v.normal - was) < 1e-14f;
        Vec3 drift;
        if (begins && v.units > 0 && !still) {
            Submerged old;
            levelOf(*o.hull, o.at, was, double(v.units) * unit, old);
            drift = (sub.center - old.center) * (1 / dt);
            const float most = 2 * std::sqrt(g * maxf(e.x, e.z));
            if (lengthSq(drift) > most * most) drift = normalize(drift) * most;
        }
        {   // water does not speed up faster than the pull on it can drive it: what jumps (a plane held at 60 degrees) is no push
            const Vec3 more = drift - o.drift;
            const float most = 2 * g * dt;
            if (lengthSq(more) > most * most) drift = o.drift + normalize(more) * most;
        }
        o.leant = tmul(R, v.normal);
        if (open) {   // the columns show the same water
            const Vec3 q = o.leant;
            std::fill(sw.c.begin(), sw.c.end(), 0); std::fill(v.deep.begin(), v.deep.end(), 0.0f);
            const float up1 = maxf(q.y, 0.15f);
            sw.flood(v, v.units * Swash::kFine, -q.x / up1, -q.z / up1, true);
        }
        pushOf(k, slot, world, R, here, sub.center, drift, inP, inL, fresh, flows, length(o.swing) > 0.0316f, pull, rho, dt);
    }
}

// What the water that is in it now, and what came and went, ask of the body. centre, inP, inL: about its centre of mass.
void WaterSurface::Data::pushOf(size_t k, int slot, World& world, const Mat3& R, Vec3 here, Vec3 centre, Vec3 drift, Vec3 inP, Vec3 inL, int64_t fresh, bool flows, bool lively, Vec3 pull, float rho, float dt) {
    World::Data& wd = world.data();
    Vessel& v = vessels[k];
    Hold& o = holds[k];
    const Body& b = wd.bodies[size_t(slot)];
    const Vec3 e = v.def.half;
    const bool awake = b.awake >= 0, dynamic = b.type == BodyType::Dynamic && b.invMass > 0;
    {
        o.known = true; o.v = here;
        if (!awake && dynamic) {   // and the force that holds it stays the last one
            if (flows) wd.wakeBody(slot);
            o.drift = {}; o.swing = {};
            return;
        }
        if (dynamic && (flows || lively)) wd.bodies[size_t(slot)].sleepTime = 0;
        v.force = v.torque = {};
        if (v.units > 0 && dynamic) {
            const float m = o.mass = v.volume * rho, kept = m - float(double(fresh) * unitVolume()) * rho, deep = v.volume / (4 * e.x * e.z);
            o.centre = centre;
            const Vec3 size{(1 + v.def.floorX) * e.x, deep, (1 + v.def.floorZ) * e.z};
            o.inertia = turnedDiagonal(R, Vec3{size.y * size.y + size.z * size.z, size.x * size.x + size.z * size.z, size.x * size.x + size.y * size.y} * (0.5f * m / 12));   // half of it goes round with the walls
            const Vec3 slosh = (drift - o.drift) * m, c = (b.v + cross(b.w, o.centre)) * maxf(kept, 0) + pull * (m * dt) - slosh;
            o.p = c + inP;
            o.l = cross(o.centre, c) + inL + mul(o.inertia, b.w);
            o.pulls = true;
        } else if (dynamic && lengthSq(inP) > 0) {   // it has just run empty
            o.centre = o.at.p; o.inertia = {}; o.p = inP; o.l = inL; o.pulls = true;
        }
        o.drift = drift;
    }
}

// Water of an open vessel: down, turn, turning: the pull, the spin and its change, in the axes of the hollow.
void WaterSurface::Data::fillOpen(const WaterParams& p, World& world, float dt, size_t k, int slot, const Mat3& R, Vec3 here, Vec3 pull, Vec3 down, Vec3 turn, Vec3 turning) {
    World::Data& wd = world.data();
    Vessel& v = vessels[k];
    Hold& o = holds[k];
    Swash& sw = o.swash;
    const Body& b = wd.bodies[size_t(slot)];
    const Vec3 e = v.def.half;
    const float g = maxf(length(pull), 1e-3f), rho = maxf(p.density, 1.0f), press = clampf(-down.y, 0, 3 * g);
    const double unit = unitVolume();
    const float yc = float(b.x.y - desc.origin.y), area = sw.dx * sw.dz;
    constexpr int kN = Swash::kN;
    const int64_t most = int64_t(double(v.capacity) / unit);

    // Under the lake with its whole rim the pull along its floor is carried by the water around: what presses on its top grows
    // with the depth just so. Else the water would run to the low end of a car that has gone down, and heave it up on end there.
    if (v.units > 0 && R.cy.y > 0.2f) {
        float deepest = 1;
        for (int c = 0; c < 4 && deepest > 0; ++c) {
            const Vec3 at1 = o.at.p + mul(R, Vec3{c & 1 ? e.x : -e.x, e.y, c & 2 ? e.z : -e.z});
            float y = 0;
            deepest = levelAt(b.x.x + double(at1.x), b.x.z + double(at1.z), y) ? minf(deepest, y - yc - at1.y) : 0;
        }
        const float left = 1 - clampf(deepest * 10, 0, 1);   // from 10 cm on nothing of it is left
        down.x *= left; down.z *= left;
    }

    // ---- it swashes
    Vec3 drift;
    const bool liquid = inTub(k);
    if (liquid) {
        float lake[4];
        for (int s = 0; s < 4; ++s) {
            const float sign = s & 1 ? 1.0f : -1.0f;
            const Vec3 at1 = o.at.p + mul(R, s < 2 ? Vec3{sign * e.x, v.def.rim[s] - e.y, 0} : Vec3{0, v.def.rim[s] - e.y, sign * e.z}), way = (s < 2 ? R.cx : R.cz) * (sign * (0.1f + dx));
            float y = 0;
            lake[s] = v.def.rim[s] <= 2 * e.y * 1.0001f && R.cy.y > 0.3f && levelAt(b.x.x + double(at1.x + way.x), b.x.z + double(at1.z + way.z), y) && y - yc > at1.y ? v.def.rim[s] - e.y + (y - yc - at1.y) / R.cy.y : -1e9f;
        }
        tub.step(v, sw, down, turn, turning, lake, dt);
    } else if (v.units > 0) {
        const Vec3 was = sw.centre(v);
        const float wave = 3.14159265f / (2 * maxf(e.x, e.z));
        const float brake = p.damping + 0.02f * std::sqrt(g * wave * tanh1(wave * v.volume / (4 * e.x * e.z)));   // walls and eddies (tuned)
        sw.step(v, down, turn, turning, dt, brake);
        if (sw.calm <= 30) drift = mul(R, (sw.centre(v) - was) * (1 / dt));
    } else { sw.calm = 100; sw.lively = 0; }
    if (!liquid) {   // no faster than the pull on it can drive it
        const Vec3 more = drift - o.drift;
        const float top = 3 * g * dt;
        if (lengthSq(more) > top * top) drift = o.drift + normalize(more) * top;
    }

    // ---- in and out
    Vec3 inP = o.gotP, inL = o.gotL;
    int64_t fresh = o.got;
    o.gotP = o.gotL = {}; o.got = 0;
    bool flows = fresh > 0;
    const Vec3 middle = o.at.p + mul(R, sw.centre(v));
    const auto carry = [&](Vec3 at1, Vec3 c, int64_t units, bool in) {
        const float m = float(double(units) * unit) * rho;
        if (in) { inP += c * m; inL += cross(at1, c * m); fresh += units; }
        else {
            const Vec3 usual = (here + cross(b.w, middle - o.at.p)) * m;
            inP -= c * m - usual; inL -= cross(at1, c * m) - cross(middle, usual);
        }
    };
    const auto wantOf = [&](double cubic) { return int64_t(minf(float(cubic / unit), 2e9f)); };
    const bool throws = steps % uint64_t(sheetStride(p.quality)) == 0;
    if (liquid) {
        constexpr int kClumps = 5;
        struct Clump { int n = 0; Vec3 at, v; float xx = 0, zz = 0, x = 0, z = 0; } up[kClumps * kClumps];
        for (const Tub::Leaver& q : tub.out) {
            const Vec3 at1 = o.at.p + mul(R, q.at), speed = mul(R, q.v);
            flows = true; carry(at1, here + cross(b.w, at1 - o.at.p) + speed - o.drift, tub.per, false);
            if (q.side >= 0) {
                Tub::Way& w = tub.way[q.side * kSpouts + q.place];
                const float a = w.since > 6 ? 1.0f : 0.3f, sign = q.side & 1 ? 1.0f : -1.0f;
                w.speed += (sign * (q.side < 2 ? q.v.x : q.v.z) - w.speed) * a; w.slide += ((q.side < 2 ? q.v.z : q.v.x) - w.slide) * a;
                w.since = 0;
                o.owed[q.side * kSpouts + q.place] += tub.per;
                continue;
            }
            // thrown out over the top: what goes up side by side stays together, see below
            Clump& c = up[size_t(std::clamp(int((q.at.x + e.x) / (2 * e.x) * kClumps), 0, kClumps - 1) + kClumps * std::clamp(int((q.at.z + e.z) / (2 * e.z) * kClumps), 0, kClumps - 1))];
            ++c.n; c.at += at1; c.v += speed; c.xx += q.at.x * q.at.x; c.zz += q.at.z * q.at.z; c.x += q.at.x; c.z += q.at.z;
        }
        for (size_t m = 0; m < size_t(kClumps * kClumps); ++m) {
            const Clump& c = up[m];
            if (c.n == 0) continue;
            const float one = 1 / float(c.n);
            const Vec3 at1 = c.at * one, speed = c.v * one;
            const int64_t units = int64_t(c.n) * tub.per;
            if (int(drops.size()) >= desc.maxDrops) { inflow -= units; continue; }
            SprayDrop d;
            const uint64_t id = steps * 65537u + m;
            d.position = moved(b.x, at1); d.source = here + cross(b.w, at1 - o.at.p); d.velocity = d.source + speed;
            d.units = int32_t(std::min<int64_t>(units, 2000000000)); d.radius = det::cbrt(float(double(d.units) * unit * 0.2387324146));
            const float fast = length(speed);
            if (p.livingSpray) {
                // The sheet itself is still the liquid's, up to its lid. Over that it has torn: heaps as wide as the patch, few big
                // drops and more small ones.
                const float xx = c.xx * one - c.x * c.x * one * one, zz = c.zz * one - c.z * c.z * one * one, t = noise01(id, 1);
                d.fine = 0.0015f + 0.0085f * t * t * t; d.spread = 0.03f + 0.04f * noise01(id, 2) + 0.8f * std::sqrt(maxf(xx + zz, 0));
                d.loose = (0.15f + 0.35f * noise01(id, 3)) * minf(1.0f, 0.3f + 0.2f * fast);
            }
            drops.push_back(d);
        }
        for (Tub::Way& w : tub.way) ++w.since;
    }
    for (int s = 0; s < 4; ++s) {
        const float high = v.def.rim[s], sign = s & 1 ? 1.0f : -1.0f;
        if (high > 2 * e.y * 1.0001f) continue;
        const bool alongZ = s < 2;
        const float up = high / (2 * e.y), wx = e.x * wideAt(v.def.floorX, up), wz = e.z * wideAt(v.def.floorZ, up);
        const float ds = alongZ ? sw.dz * wz / e.z : sw.dx * wx / e.x, wide = alongZ ? sw.dx : sw.dz;
        const Vec3 outward = (alongZ ? R.cx : R.cz) * sign, edge = alongZ ? R.cz : R.cx;
        const Vec3 flat{outward.x, 0, outward.z}, out = lengthSq(flat) > 1e-4f ? normalize(flat) : Vec3{};
        const auto place = [&](float q) { const float t = (q + 0.5f - 0.5f * kN) * ds; return o.at.p + mul(R, alongZ ? Vec3{sign * wx, high - e.y, t} : Vec3{t, high - e.y, sign * wz}); };
        const auto lakeAt = [&](Vec3 at1, float& y) { const Vec3 beside = at1 + out * (0.06f + 0.75f * dx); return levelAt(b.x.x + double(beside.x), b.x.z + double(beside.z), y); };
        const auto columnOf = [&](int q) { return alongZ ? Swash::cell(s & 1 ? kN - 1 : 0, q) : Swash::cell(q, s & 1 ? kN - 1 : 0); };
        const auto heightAt = [&](size_t c, int i, int j) {   // over the rim, at the wall: half a column further on
            const size_t n = alongZ ? Swash::cell(s & 1 ? i - 1 : i + 1, j) : Swash::cell(i, s & 1 ? j - 1 : j + 1);
            const float y = v.floor[c] + v.deep[c], back = v.floor[n] + v.deep[n];
            return y - high + (v.deep[c] > 0 && v.deep[n] > 0 ? clampf(0.5f * (y - back), -wide, wide) : 0);
        };
        int64_t* owed = o.owed + s * kSpouts;
        bool near = false, any = false;   // the lake; water of its own at this rim
        for (int q = 0; q < kN && !any; ++q) { const size_t c = columnOf(q); any = owed[q] > 0 || heightAt(c, int(c) % kN, int(c) / kN) > 0; }
        for (int q = 1; q < kN && !near; q += 4) { float y = 0; const Vec3 at1 = place(float(q)); near = lakeAt(at1, y) && y - yc - at1.y > -0.3f; }
        if (!near && !any) continue;
        float fast[kN], slide[kN], tall[kN]; bool runs[kN];
        for (int q = 0; q < kN; ++q) {
            const size_t c = columnOf(q);
            const int i = int(c) % kN, j = int(c) / kN;
            fast[q] = slide[q] = tall[q] = 0; runs[q] = false;
            const float in = v.deep[c] > 0 ? maxf(0, heightAt(c, i, j)) : 0;
            if (!near && in <= 0) continue;
            const Vec3 at1 = place(float(q));
            float y = 0;
            const float to = near && lakeAt(at1, y) ? maxf(0, y - yc - at1.y) : 0;
            if (in <= 0 && to <= 0) continue;
            const Vec3 rim = here + cross(b.w, at1 - o.at.p);
            const float more = maxf(in, to), less = minf(in, to), part = less / more, pushes = in > to ? press : g;
            double cubic = double(0.4f * std::sqrt(2 * pushes) * ds * more * std::sqrt(more) * std::sqrt(maxf(0, 1 - part * std::sqrt(part))) * dt);
            cubic = std::min(cubic, double(0.5f * area * std::fabs(to - in)));   // no further than level
            if (to > in && v.held) {}   // in a LiquidZone it comes over the rim as liquid, see LiquidZone::Data::exchangeDrops()
            else if (to > in) {
                const double px = b.x.x + double(at1.x + out.x * (0.06f + 0.75f * dx)), pz = b.x.z + double(at1.z + out.z * (0.06f + 0.75f * dx));
                const Vec3 c1 = currentAt(px, pz);
                cubic += double(maxf(0, dot(Vec3{rim.x - c1.x, 0, rim.z - c1.z}, out)) * 0.6f * to * ds * dt);   // it is driven against the water
                const int64_t got = takeAround(px, pz, maxf(0.5f * ds, dx), std::min(wantOf(cubic), most - v.units));
                if (got <= 0) continue;
                const Vec3 speed{c1.x, minf(rim.y, 0), c1.z};
                v.units += got; flows = true; carry(at1, speed, got, true);
                const Vec3 rel = tmul(R, speed - rim - out * std::sqrt(0.6667f * g * to));
                sw.put(v, i, j, got * Swash::kFine, rel);
                if (liquid) {   // over the rim as it comes, a tongue two thirds as high as the water outside
                    const Vec3 l = tmul(R, at1 - o.at.p);
                    const float tall1 = 0.33f * maxf(to, 0.03f);
                    tub.put(v, l + Vec3{0, tall1, 0} - (alongZ ? Vec3{sign * 0.03f, 0, 0} : Vec3{0, 0, sign * 0.03f}), alongZ ? Vec3{0.03f, tall1, 0.5f * ds} : Vec3{0.5f * ds, tall1, 0.03f}, rel, got, steps * 1000003u + uint64_t(s * kSpouts + q));
                }
            } else if (liquid) {
                if (const Tub::Way& w = tub.way[s * kSpouts + q]; w.since < 24) { runs[q] = true; fast[q] = maxf(w.speed, 0.05f); slide[q] = w.slide; tall[q] = in; }
            } else if (in > 0) {
                const float outU = alongZ ? sign * sw.u[Swash::at(s & 1 ? kN - 1 : 1, j)] : sign * sw.w[Swash::at(i, s & 1 ? kN - 1 : 1)];
                fast[q] = std::sqrt(0.6667f * press * in) + 0.5f * maxf(outU, 0);
                slide[q] = alongZ ? 0.5f * (sw.w[Swash::at(i, j)] + sw.w[Swash::at(i, j + 1)]) : 0.5f * (sw.u[Swash::at(i, j)] + sw.u[Swash::at(i + 1, j)]);
                cubic += double(0.5f * maxf(outU, 0) * in * ds * dt);
                cubic = std::min(cubic, double(0.8f * in * ds * wide));
                const int64_t gone = sw.take(v, i, j, wantOf(cubic) * Swash::kFine) / Swash::kFine;
                runs[q] = true; tall[q] = in;
                if (gone <= 0) continue;
                v.units -= gone; owed[q] += gone; flows = true; carry(at1, rim + out * fast[q] + edge * slide[q], gone, false);
            }
        }
        // Over the rim in pieces of a sheet of about a quarter of a metre, as wide as it really runs there.
        const int block = std::clamp(int(0.26f / ds + 0.5f), 1, kN);
        for (int q = 0; q < kN; q += block) {
            int64_t sum = 0, part[kN] = {}; int first = kN, last = -1; bool goes = false; float speed = 0, side = 0, over = 0, all = 0;
            for (int n = q; n < std::min(q + block, kN); ++n) {
                goes |= runs[n];
                if (owed[n] <= 0) continue;
                // the liquid comes over the rim particle by particle: what waits there runs off within a tenth of a second or so
                part[n] = liquid && runs[n] && double(owed[n]) * unit > double(kSpill) ? std::max<int64_t>(1, owed[n] * sheetStride(p.quality) / 7) : owed[n];
                first = std::min(first, n); last = n; sum += part[n];
                const float m = float(double(part[n]) * unit); speed += fast[n] * m; side += slide[n] * m; over += tall[n] * m; all += m;
            }
            if (sum <= 0 || (goes && !(throws && double(sum) * unit > double(kSpill)))) continue;
            const Vec3 at1 = place(0.5f * float(first + last)), rim = here + cross(b.w, at1 - o.at.p) + edge * (side / all);
            const Vec3 beside = at1 + out * (0.06f + 0.75f * dx);
            const double px = b.x.x + double(beside.x), pz = b.x.z + double(beside.z);
            float y = 0; int i, j;
            const float fall = levelAt(px, pz, y) ? at1.y + yc - y : cellOf(px, pz, i, j) ? at1.y + yc - surfaceUnits(at(i, j)) : 1.0f;
            float thick = 0.69f * over / all;
            if (liquid) {   // measured, not reckoned from the level; what lumps of particles make of it is uneven, so a thinner one is a sheet still
                thick = all / maxf(speed / all * dt * float(sheetStride(p.quality)) * ds * float(last - first + 1), 1e-5f);
                if (thick > 0.25f * kFilmSheet) thick = maxf(thick, kFilmSheet);
            }
            spill(p, moved(b.x, at1), edge * (0.5f * ds * float(last - first + 1)), out, rim, speed / all, thick, fall, sum, dt, uint64_t(k) * 128 + uint64_t(s * kSpouts + q), ds * (0.5f * float(first + last) + 0.5f) + 1.7f * float(s + 1), liquid, here + cross(b.w, at1 - o.at.p));
            for (int n = q; n < std::min(q + block, kN); ++n) owed[n] -= part[n];
        }
    }
    const Quat axes = conj(b.axes);
    for (int n = 0; n < VesselDef::kLeaks; ++n) {
        const VesselLeak& q = v.def.leaks[n];
        int64_t& owed = o.owed[4 * kSpouts + n];
        if (!(q.area > 0)) continue;
        // Through the wall it is nearest to; a hole in the floor lets it out to the side.
        const Vec3 l = q.at - v.def.centre;
        const float fx = std::fabs(l.x) / e.x, fz = std::fabs(l.z) / e.z;
        const bool alongZ = fx >= fz;
        const Vec3 face = maxf(fx, fz) < 0.5f ? Vec3{1, 0, 0} : alongZ ? Vec3{l.x > 0 ? 1.0f : -1.0f, 0, 0} : Vec3{0, 0, l.z > 0 ? 1.0f : -1.0f}, line = alongZ ? Vec3{0, 0, 1} : Vec3{1, 0, 0};
        const Vec3 at1 = rotate(b.q, rotate(axes, q.at - b.center)), away = at1 - o.at.p, facing = mul(R, face), edge = mul(R, line);
        const Vec3 flat{facing.x, 0, facing.z}, out = lengthSq(flat) > 1e-6f ? normalize(flat) : Vec3{1, 0, 0};
        const int many = q.width > 0 ? std::clamp(int(q.width / (alongZ ? sw.dz : sw.dx) + 0.5f), 1, kN) : 9;   // a round hole draws from the nine columns around it
        const float each = q.width / float(many), slit = q.width > 0 ? q.area / q.width : 0;
        // the lake beside the whole body: in the place of a hull the grid has no level of its own
        float to = 0;
        double px = b.x.x + double(at1.x), pz = b.x.z + double(at1.z);
        {
            const float far = besideBody(world, b, at1, out);
            px += double(out.x * far); pz += double(out.z * far);
            float y;
            if (levelAt(px, pz, y)) to = maxf(0, y - yc - at1.y);
        }
        const Vec3 hole = here + cross(b.w, away);
        float fastest = 0, deepest = 0, lo = 1e9f, hi = -1e9f;
        for (int m = 0; m < many; ++m) {
            const float t = (float(m) + 0.5f - 0.5f * float(many)) * each;
            const Vec3 spot = l + (slit > 0 ? line * t : Vec3{float(m % 3 - 1) * sw.dx, 0, float(m / 3 - 1) * sw.dz});
            const int c = sw.column(v, clampf(spot.x, -e.x, e.x), clampf(spot.z, -e.z, e.z)), i = c % kN, j = c / kN;
            const float in = v.deep[size_t(c)] > 0 ? maxf(0, v.floor[size_t(c)] + v.deep[size_t(c)] - (l.y + e.y)) : 0;
            if (in <= 0 && to <= 0) continue;
            const float head = std::fabs(in - to), speed = std::sqrt(2 * (in > to ? press : g) * head), filled = slit > 0 && in > to ? minf(1, in / slit) : 1;
            const double cubic = std::min(double(0.6f * q.area / float(many) * filled * speed * dt), double((in > to ? 0.5f * area : 2 * e.x * e.z / float(many)) * head));
            const Vec3 at2 = at1 + edge * t;
            if (to > in) {
                const Vec3 c1 = currentAt(px, pz);
                const int64_t got = takeAround(px, pz, dx, std::min(wantOf(cubic), most - v.units));
                if (got <= 0) continue;
                v.units += got; flows = true; carry(at2, c1, got, true);
                sw.put(v, i, j, got * Swash::kFine, tmul(R, c1 - hole - out * (0.5f * speed)));
                if (liquid) tub.put(v, spot + Vec3{0, 0.02f, 0}, {0.02f, 0.02f, 0.02f}, tmul(R, c1 - hole - out * (0.5f * speed)), got, steps * 1000003u + uint64_t(700 + n * 20 + m));
            } else {
                const int64_t want = std::min(wantOf(cubic), v.units);
                int64_t gone = sw.take(v, i, j, want * Swash::kFine) / Swash::kFine;
                if (gone <= 0) continue;
                if (liquid) tub.take(c, gone);
                v.units -= gone; owed += gone; flows = true; carry(at2, hole + out * speed, gone, false);
                fastest = maxf(fastest, speed); deepest = maxf(deepest, minf(in, slit)); lo = minf(lo, t - 0.5f * each); hi = maxf(hi, t + 0.5f * each);
            }
        }
        if (owed > 0 && (fastest <= 0 || to > 0 || (throws && double(owed) * unit > double(kSpill)))) {
            const bool sheet = hi > lo && q.width > 0;
            spill(p, moved(b.x, at1 + (sheet ? edge * (0.5f * (lo + hi)) : Vec3{})), sheet ? edge * (0.5f * (hi - lo)) : Vec3{}, out, hole, fastest, deepest >= slit ? kFilmSheet : 0, to > 0 ? 0.0f : 1.0f, owed, dt, uint64_t(k) * 128 + uint64_t(4 * kSpouts + n));
            owed = 0;
        }
    }
    flows |= gapFlow(p, world, dt, k, b, R, here, press, 0.5f * area,
        [&](Vec3 l) {
            const int c = sw.column(v, clampf(l.x, -e.x, e.x), clampf(l.z, -e.z, e.z));
            float high = v.floor[size_t(c)] + v.deep[size_t(c)];
            if (liquid) {   // a column of particles is a rough measure: the mean of those around it on the same floor
                float sum = 0; int m = 0;
                for (int j = std::max(c / kN - 1, 0); j <= std::min(c / kN + 1, kN - 1); ++j) for (int i = std::max(c % kN - 1, 0); i <= std::min(c % kN + 1, kN - 1); ++i)
                    if (const size_t q = size_t(i + kN * j); v.floor[q] == v.floor[size_t(c)]) { sum += v.deep[q]; ++m; }
                high = v.floor[size_t(c)] + sum / float(m);
            } else if (!(v.deep[size_t(c)] > 0)) return 0.0f;
            return maxf(0, high - maxf(l.y + e.y, 0));
        },
        [&](Vec3 l, int64_t want) {
            const int c = sw.column(v, clampf(l.x, -e.x, e.x), clampf(l.z, -e.z, e.z));
            const int64_t gone = sw.take(v, c % kN, c / kN, std::min(want, v.units) * Swash::kFine) / Swash::kFine;
            v.units -= gone;
            if (liquid && gone > 0) tub.take(c, gone);
            return gone;
        },
        [&](Vec3 l, Vec3 speed, int64_t got) {
            const int c = sw.column(v, clampf(l.x, -e.x, e.x), clampf(l.z, -e.z, e.z));
            v.units += got;
            sw.put(v, c % kN, c / kN, got * Swash::kFine, speed);
            if (liquid) tub.put(v, l + Vec3{0, 0.02f, 0}, {0.02f, 0.02f, 0.02f}, speed, got, steps * 1000003u + uint64_t(v.units));
        }, carry);
    if (liquid) {
        tubSwept();
        const Liquid::Data& l = tub.water[0].data();
        double sum[3] = {};
        for (int32_t a = 0; a < l.count; ++a) { const auto& q = l.grains[size_t(a)]; sum[0] += double(q.u); sum[1] += double(q.v); sum[2] += double(q.w); }
        const double m = l.count > 0 ? 1.0 / l.count : 0;
        drift = mul(R, Vec3{float(sum[0] * m), float(sum[1] * m), float(sum[2] * m)});
        const float top = 4 * std::sqrt(g * maxf(e.x, e.z));
        if (lengthSq(drift) > top * top) drift = normalize(drift) * top;
    }
    v.foam *= 1 / (1 + dt / 1.2f);
    if (v.foam < 1e-3f) v.foam = 0;

    // ---- where the water is now
    v.volume = float(double(v.units) * unit);
    Vec3 normal; float level;
    if (v.units > 0) sw.plane(v, normal, level);
    else { normal = length(down) > 0.05f * g ? normalize(down * -1.0f) : Vec3{0, 1, 0}; level = -e.y; }
    v.normal = mul(R, normal); o.leant = normal; o.swing = {};
    v.surface = moved(v.centre, mul(R, Vec3{0, level, 0}));
    pushOf(k, slot, world, R, here, o.at.p + mul(R, sw.centre(v)), drift, inP, inL, fresh, flows, sw.lively > 0.02f, pull, rho, dt);
}

namespace {
void addLoadOf(Six& k, const WaterSurface::Data::Hold& o) {
    const float m = o.mass;
    const Vec3 c = o.centre * m;
    addSym(k, 0, Sym3{m, m, m, 0, 0, 0});
    addSym(k, 3, o.inertia + pointInertia(m, o.centre));
    k.a[0][4] += c.z; k.a[0][5] -= c.y; k.a[1][3] -= c.z; k.a[1][5] += c.x; k.a[2][3] += c.y; k.a[2][4] -= c.x;
    k.a[4][0] += c.z; k.a[5][0] -= c.y; k.a[3][1] -= c.z; k.a[5][1] += c.x; k.a[3][2] += c.y; k.a[4][2] -= c.x;
    const float r[6] = {o.p.x, o.p.y, o.p.z, o.l.x, o.l.y, o.l.z};
    for (int q = 0; q < 6; ++q) k.r[q] += r[q];
}
}  // namespace

bool WaterSurface::Data::vesselsOf(int body, Six& k) const {
    bool any = false;
    for (size_t q = 0; q < vessels.size(); ++q) if (vessels[q].alive && holds[q].pulls && vessels[q].def.body == body) { addLoadOf(k, holds[q]); any = true; }
    return any;
}

// The velocities at the end of the step are known: what the water of the vessels does to the body.
void WaterSurface::Data::vesselsDone(int body, Vec3 v1, Vec3 w1, float dt, Vec3& force, Vec3& torque) {
    force = torque = {};
    for (size_t q = 0; q < vessels.size(); ++q) {
        Hold& o = holds[q];
        if (!vessels[q].alive || !o.pulls || vessels[q].def.body != body) continue;
        const Vec3 p = (v1 + cross(w1, o.centre)) * o.mass;
        vessels[q].force = (o.p - p) * (1 / dt);
        vessels[q].torque = (o.l - cross(o.centre, p) - mul(o.inertia, w1)) * (1 / dt);
        force += vessels[q].force; torque += vessels[q].torque;
        o.done = true;
    }
}

void WaterSurface::Data::loadVessels(const WaterParams&, World& world, float dt) {
    World::Data& wd = world.data();
    for (size_t k = 0; k < vessels.size(); ++k) {
        Hold& o = holds[k];
        if (!vessels[k].alive || !o.pulls || o.done) continue;
        const int body = vessels[k].def.body;
        Body& b = wd.bodies[size_t(slotOf(body))];
        const float m = b.mass;
        const Vec3 weight = world.params.gravity * (m * b.gravityScale);
        const Sym3 inertia = turnedDiagonal(b.R, b.inertia);
        // as in coupleBodies(): what the contacts did in the last step is the guess for this one
        Vec3 outside = b.force, turn = b.torque;
        const Hold* old = lastOf(body);
        if (old) { outside += (b.v - old->v1) * (m / dt); turn += mul(inertia, b.w - old->w1) * (1 / dt); }
        Six s;
        addSym(s, 0, Sym3{m, m, m, 0, 0, 0});
        addSym(s, 3, inertia);
        const Vec3 p = b.v * m + (weight + outside) * dt, l = mul(inertia, b.w) + turn * dt;
        const float r[6] = {p.x, p.y, p.z, l.x, l.y, l.z};
        for (int q = 0; q < 6; ++q) s.r[q] = r[q];
        vesselsOf(body, s);
        solveSix(s);
        const Vec3 v1{s.r[0], s.r[1], s.r[2]}, w1{s.r[3], s.r[4], s.r[5]};
        Vec3 force, torque;
        vesselsDone(body, v1, w1, dt, force, torque);
        if (!finite(force) || !finite(torque)) continue;
        const Vec3 guess = outside - b.force, guessTurn = turn - b.torque;
        const Vec3 unturn{b.inertia.x > 0 ? 1 / b.inertia.x : 0.0f, b.inertia.y > 0 ? 1 / b.inertia.y : 0.0f, b.inertia.z > 0 ? 1 / b.inertia.z : 0.0f};
        b.force += force; b.torque += torque;
        foretell(body, v1 - guess * (dt / m), w1 - mul(turnedDiagonal(b.R, unturn), guessTurn) * dt);
    }
    for (Hold& o : holds) if (!o.done) o.solved = false;
}

void WaterSurface::Data::foretell(int body, Vec3 v1, Vec3 w1) {
    for (size_t q = 0; q < vessels.size(); ++q) if (vessels[q].alive && vessels[q].def.body == body) { holds[q].v1 = v1; holds[q].w1 = w1; holds[q].solved = holds[q].done; }
}
const WaterSurface::Data::Hold* WaterSurface::Data::lastOf(int body) const {
    for (size_t q = 0; q < vessels.size(); ++q) if (vessels[q].alive && vessels[q].def.body == body && holds[q].solved) return &holds[q];
    return nullptr;
}

}  // namespace d3::phys::dim3
