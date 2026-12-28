// D3 Physics 3D: hollows of bodies that hold water of their own.
//
// One step of a vessel:
//   1. the normal of its water plane swings about the pull it feels, which is the acceleration of the hollow minus gravity;
//   2. water passes the rims (weir: 0.6 * 2/3 sqrt(2 g) H^1.5 per metre, less where both sides stand above the rim, after
//      Villemonte 1947 with the exponent 1/2 for 0.385) and the leaks (Torricelli);
//   3. its mass goes into the 6 x 6 system of the body, so a light barrel full of water stays calm.
// Why a plane is enough: the centre of water of depth h in a box of length L goes sideways by slope L^2 / (12 h). With the
// frequency of the first wave, w^2 = g k tanh(k h) with k = pi / L, the swinging part of the mass is pi^2 / 12 = 0.82 in shallow
// water, where the first mode of the linear theory has 8 / pi^2 = 0.81 (Faltinsen & Timokha, Sloshing, 2009).
#include <algorithm>
#include <cmath>

#include "d3/core/detmath.h"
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
    for (VesselLeak& q : v.leaks) if (!(q.area > 0) || !std::isfinite(q.area) || !finite(q.at)) q = {}; else if (!(q.width > 0) || !std::isfinite(q.width)) q.width = 0;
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
    return int(k);
}

int64_t WaterSurface::Data::emptyVessel(size_t k) {
    int64_t all = vessels[k].units;
    vessels[k].units = 0; vessels[k].volume = 0;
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
}

const std::vector<Vessel>& WaterSurface::vessels() const { return d_->vessels; }

int64_t WaterSurface::giveVessel(int vessel, int64_t units) {
    Data& d = *d_;
    if (vessel < 0 || size_t(vessel) >= d.vessels.size() || !d.vessels[size_t(vessel)].alive || units <= 0) return 0;
    Vessel& v = d.vessels[size_t(vessel)];
    const int64_t fits = std::clamp<int64_t>(int64_t(double(v.capacity) / d.unitVolume()) - v.units, 0, units);
    v.units += fits; d.inflow += fits;
    v.volume = float(double(v.units) * d.unitVolume());
    return fits;
}
int64_t WaterSurface::takeVessel(int vessel, int64_t units) {
    Data& d = *d_;
    if (vessel < 0 || size_t(vessel) >= d.vessels.size() || !d.vessels[size_t(vessel)].alive || units <= 0) return 0;
    Vessel& v = d.vessels[size_t(vessel)];
    const int64_t took = std::min(units, v.units);
    v.units -= took; d.inflow -= took;
    v.volume = float(double(v.units) * d.unitVolume());
    return took;
}

// ---------------------------------------------------------------- over the rim

// Water that leaves at a place of the rim (or a leak: along = 0). A piece of a sheet where it falls, else straight into the cell.
// A film thinner than kFilmSheet would be torn into clouds by the wall it runs down: a few drops of it show, the rest is below.
void WaterSurface::Data::spill(const WaterParams& p, const DVec3& at1, Vec3 along, Vec3 out, Vec3 v, float speed, float fall, int64_t units, float dt, uint64_t place) {
    if (units <= 0) return;
    const Vec3 way = v + out * speed;
    const float flight = dt * float(sheetStride(p.quality));   // s between two pieces of one place
    const bool sheet = lengthSq(along) > 0;
    const float thick = sheet ? float(double(units) * unitVolume()) / (2 * length(along) * maxf(speed, 0.3f) * flight) : 0;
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
        if (sheet) {
            // Longer than its way in one step, so that the pieces of one place lie over each other; and each place is ahead of
            // its neighbours by a part of a step of its own, or the pieces of a row would stand like stairs.
            d.span = 0.5f * flight * 1.35f;
            const float lead = flight * 0.5f * noise01(97, place);
            d.position = moved(d.position, out * (speed * lead) + Vec3{0, -0.5f * p.gravity * lead * lead, 0});
            d.velocity.y -= p.gravity * lead;
            d.wide = along; d.source = v;
            d.along = (d.velocity - d.source) * d.span;
            d.grain[0] = float(at1.x * double(along.x) + at1.z * double(along.z)) / maxf(length(along), 1e-3f); d.grain[1] = -speed * float(steps & 0xFFFFF) * dt; d.grain[2] = length(d.along);
            d.torn = 0.3f * noise01(steps * 131 + 11, uint64_t(drops.size()));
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

// What comes into vessel k at r from its middle with this velocity; returns how much of it there was room for. The caller books the rest.
int64_t WaterSurface::Data::intoVessel(size_t k, Vec3 r, Vec3 velocity, int64_t units, float density) {
    Vessel& v = vessels[k];
    const int64_t fits = std::clamp<int64_t>(int64_t(double(v.capacity) / unitVolume()) - v.units, 0, units);
    if (fits <= 0) return 0;
    v.units += fits;
    const float m = float(double(fits) * unitVolume()) * density;
    holds[k].got += fits; holds[k].gotP += velocity * m; holds[k].gotL += cross(holds[k].at.p + r, velocity * m);
    v.foam = minf(1, v.foam + float(double(fits) * unitVolume()) * 6 / (4 * v.def.half.x * v.def.half.z * 0.1f));
    return fits;
}

// A drop that came down in a hollow stays there.
bool WaterSurface::Data::dropInVessel(const SprayDrop& d, bool lands, float density) {
    for (size_t k = 0; k < vessels.size(); ++k) {
        Vessel& v = vessels[k];
        if (!v.alive || v.def.enclosed || !holds[k].known) continue;
        const Vec3 r = between(v.centre, d.position), e = v.def.half;
        if (lengthSq(r) > lengthSq(e)) continue;
        const Vec3 q = invRotate(v.rotation, r);
        const float up = (q.y + e.y) / (2 * e.y);
        if (up < -0.1f || up > 1 || std::fabs(q.x) > e.x * wideAt(v.def.floorX, maxf(up, 0)) || std::fabs(q.z) > e.z * wideAt(v.def.floorZ, maxf(up, 0))) continue;
        const bool wet = v.units > 0 && dot(between(v.surface, d.position), v.normal) < 0;
        if (!lands && !wet && q.y + e.y > 0.03f + minf(d.radius, 0.02f) && d.held < 0.1f) return false;
        const int64_t fits = intoVessel(k, r, d.velocity, d.units, density);
        if (fits < d.units) { int i, j; const int64_t rest1 = d.units - fits; inflow -= rest1 - (cellOf(d.position.x, d.position.z, i, j) && this->b[at(i, j)] < kWall ? give(i, j, rest1) : 0); }
        return true;
    }
    return false;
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
        const bool awake = b.awake >= 0, dynamic = b.type == BodyType::Dynamic && b.invMass > 0;
        const Vec3 here = awake || b.type == BodyType::Kinematic ? b.v + cross(b.w, o.at.p) : Vec3{};
        v.held = !v.def.enclosed && b.x.x > keepOut[0] && b.x.x < keepOut[2] && b.x.z > keepOut[1] && b.x.z < keepOut[3];
        if (!std::isfinite(b.x.x + b.x.y + b.x.z) || !finite(here)) {
            v.force = v.torque = {};
            o.known = o.solved = false; o.swing = o.drift = o.gotP = o.gotL = {}; o.got = 0;
            continue;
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
                const float brake = p.damping + std::sqrt(slowest) * (0.02f + 0.5f * length(off));
                swing = (swing + back * dt) * (1 / (1 + brake * dt));
                v.normal = normalize(v.normal + swing * dt);
                swing -= v.normal * dot(swing, v.normal);
                const float lean = dot(v.normal, to);
                if (lean < 0.5f) {                         // no steeper than 60 degrees against the pull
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
        const int64_t before = v.units, holdsAt = int64_t(double(o.hull->volume) / unit);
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
                        spill(p, moved(b.x, at1), edge * (0.5f * ds), out, rim, std::sqrt(0.6667f * g * in), fall, owed, dt, uint64_t(k) * 64 + uint64_t(s * kSpouts + q));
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
                Aabb box = b.shape >= 0 ? wd.shapes[size_t(b.shape)].fat : Aabb{};
                for (int32_t s = b.shape; s >= 0; s = wd.shapes[size_t(s)].next) box = unite(box, wd.shapes[size_t(s)].fat);
                float far = 1e9f;
                if (std::fabs(out.x) > 1e-3f) far = minf(far, ((out.x > 0 ? box.hi.x : box.lo.x) - float(px)) / out.x);
                if (std::fabs(out.z) > 1e-3f) far = minf(far, ((out.z > 0 ? box.hi.z : box.lo.z) - float(pz)) / out.z);
                far = clampf(far, 0, 100) + dx;
                px += double(out.x * far); pz += double(out.z * far);
                float y;
                if (levelAt(px, pz, y)) to = maxf(0, y - yc - at1.y);
            }
            if (in <= 0 && owed > 0) { spill(p, moved(b.x, at1), {}, out, here + cross(b.w, away), 0, to > 0 ? 0.0f : 1.0f, owed, dt, uint64_t(k) * 64 + uint64_t(4 * kSpouts + n)); owed = 0; }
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
                    if (to > 0 || (steps % uint64_t(sheetStride(p.quality)) == 0 && double(owed) * unit > double(kSpill))) { spill(p, moved(b.x, at1), Vec3{-out.z, 0, out.x} * (0.5f * q.width), out, hole, speed, to > 0 ? 0.0f : 1.0f, owed, dt, uint64_t(k) * 64 + uint64_t(4 * kSpouts + n)); owed = 0; }
                } }
            }
        }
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
        o.known = true; o.v = here;
        if (!awake && dynamic) {   // and the force that holds it stays the last one
            if (flows) wd.wakeBody(slot);
            o.drift = {}; o.swing = {};
            continue;
        }
        if (dynamic && (flows || lengthSq(o.swing) > 1e-3f)) wd.bodies[size_t(slot)].sleepTime = 0;
        v.force = v.torque = {};
        if (v.units > 0 && dynamic) {
            const float m = o.mass = v.volume * rho, kept = m - float(double(fresh) * unit) * rho, deep = v.volume / room;
            o.centre = sub.center;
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
