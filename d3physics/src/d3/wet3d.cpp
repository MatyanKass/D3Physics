// D3 Physics 3D: water on bodies (d3/physics/d3/wet3d.h).
//
// The map is the six faces of a box; what leaves a face over an edge arrives on the face round the corner, except downwards
// off a side face: there it waits at the edge and leaves as a drop. A step: dip, catch resting drops, flow, run, dry, drip.
// Speeds of the flow: a thin film under gravity creeps at g h^2 / (3 nu) (Nusselt, 1916), under the shear of the air at
// tau h / (2 mu) with tau = 0.004 rho U^2 / 2; for h = 0.15 mm that is 0.07 m/s down a door, and as much at 20 m/s of wind.
// Drops stick until gravity and wind together overcome the line that holds their rim (Furmidge, see the header); the wind
// is taken to pull like gravity at 18 m/s, the order at which drops of some 15 mm^3 leave a flat plate.
#include "d3/physics/d3/wet3d.h"

#include <algorithm>
#include <cmath>
#include <cstring>

#include "d3/core/detmath.h"
#include "d3/core/hash.h"
#include "d3/physics/d3/water3d.h"
#include "d3/physics/d3/world.h"
#include "water3d_impl.h"

namespace d3::phys::dim3 {
namespace {

constexpr int kFaces = 6, kFaceCells = kWetU * kWetV;
constexpr float kG = 9.81f;
constexpr float kNu = 1e-6f;            // m^2/s
constexpr float kSigmaRho = 7.28e-5f;   // m^3/s^2, surface tension over density
constexpr float kCap = 1.28f;           // volume of a drop over the cube of its radius on the surface, at 70 degrees
constexpr float kWindG = 1 / 324.0f;    // s^2/m^2, see above
constexpr float kDropFull = 0.0001f;    // m of water as drops that cover a place on a wall; more runs together and flows

inline int axisOf(int f) { return f / 2; }
inline float signOf(int f) { return f & 1 ? -1.0f : 1.0f; }
constexpr int kAlong[3] = {2, 2, 0}, kAcross[3] = {1, 0, 1};   // the axes of u and v, by the axis of the normal
inline float at(Vec3 v, int k) { return k == 0 ? v.x : k == 1 ? v.y : v.z; }
inline void put(Vec3& v, int k, float x) { (k == 0 ? v.x : k == 1 ? v.y : v.z) = x; }

// The place of the middle of a cell, -1..1 along every axis of the box.
Vec3 unit(int f, int u, int v) {
    const int a = axisOf(f);
    Vec3 p;
    put(p, a, signOf(f));
    put(p, kAlong[a], (float(u) + 0.5f) * (2.0f / kWetU) - 1.0f);
    put(p, kAcross[a], (float(v) + 0.5f) * (2.0f / kWetV) - 1.0f);
    return p;
}
int cellOn(int f, Vec3 n) {
    const int a = axisOf(f);
    const int u = std::clamp(int((at(n, kAlong[a]) + 1) * (kWetU / 2)), 0, kWetU - 1), v = std::clamp(int((at(n, kAcross[a]) + 1) * (kWetV / 2)), 0, kWetV - 1);
    return f * kFaceCells + v * kWetU + u;
}
// Where the water goes from each cell towards +u, -u, +v, -v; below 0: it waits at the lower edge -1 - k.
struct Neighbours {
    int16_t to[kWetCells][4];
    Neighbours() {
        for (int f = 0; f < kFaces; ++f) for (int v = 0; v < kWetV; ++v) for (int u = 0; u < kWetU; ++u) {
            const int c = f * kFaceCells + v * kWetU + u, a = axisOf(f);
            for (int d = 0; d < 4; ++d) {
                const int iu = u + (d == 0) - (d == 1), iv = v + (d == 2) - (d == 3);
                if (iu >= 0 && iu < kWetU && iv >= 0 && iv < kWetV) { to[c][d] = int16_t(f * kFaceCells + iv * kWetU + iu); continue; }
                const int axis = d < 2 ? kAlong[a] : kAcross[a], side = 2 * axis + (d & 1);
                Vec3 p = unit(f, u, v);
                put(p, a, signOf(f) * 0.999f);
                if (side == 3 && a != 1) to[c][d] = int16_t(-1 - (a == 0 ? f : f - 2) * 16 - u);   // off a side face downwards
                else to[c][d] = int16_t(cellOn(side, p));
            }
        }
    }
};
const Neighbours& neighbours() { static const Neighbours n; return n; }

// The point on the lower edge of side face k/16 (+x -x +z -z), -1..1.
Vec3 edgeUnit(int k) {
    const int f = k / 16 < 2 ? k / 16 : k / 16 + 2;
    Vec3 p = unit(f, k % 16, 0);
    p.y = -1;
    return p;
}

float cellArea(const Vec3& half, int f) {
    const int a = axisOf(f);
    return (2 * at(half, kAlong[a]) / kWetU) * (2 * at(half, kAcross[a]) / kWetV);
}
// m^3 to units of the map; the box is at most tens of metres, so this fits.
inline int64_t unitsOf(double cubicMetres) { return int64_t(cubicMetres * (1.0 / kWetUnit) + 0.5); }
// A share of a whole number, rounded by the dice of this step and cell: small amounts move too, on average as they should.
inline int32_t share(int32_t n, float part, uint64_t a, uint64_t b) { return std::min(n, int32_t(float(n) * part + noise01(a, b))); }

// Across and along on the trail map, and what of the box lies there.
constexpr int kTrailAcross[3] = {2, 0, 0}, kTrailAlong[3] = {1, 2, 1};
int cellOfTrail(int f, float a, float l) {
    Vec3 p;
    put(p, axisOf(f), signOf(f));
    put(p, kTrailAcross[axisOf(f)], a * (2.0f / kWetTrailA) - 1);
    put(p, kTrailAlong[axisOf(f)], l * (2.0f / kWetTrailL) - 1);
    return cellOn(f, p);
}
void boxSurface(WetBody& b) {
    for (int c = 0; c < kWetCells; ++c) {
        const int f = c / kFaceCells, k = c % kFaceCells;
        b.spot[c] = b.def.centre + mul(unit(f, k % kWetU, k / kWetU), b.def.half);
        b.normal[c] = {};
        put(b.normal[c], axisOf(f), signOf(f));
    }
}
// Along the surface, what pulls at a drop there, in m/s^2: the pull on the body and the wind, that hits it or goes along it.
Vec3 pullAt(const WetBody& b, int c, Vec3& wind) {
    const Vec3 n = b.normal[c], p = b.spot[c] - b.def.centre;
    wind = b.air - n * dot(b.air, n);
    if (const float hit = -dot(b.air, n); hit > 0) {   // the air that hits a face head on goes off to its sides
        const Vec3 h = b.def.half, out{p.x / h.x, p.y / h.y, p.z / h.z};
        wind += (out - n * dot(out, n)) * (0.5f * hit);
    }
    return b.pull - n * dot(b.pull, n) + wind * (length(wind) * kG * kWindG);
}

}  // namespace

float wetHeldRadius(float pull, float hold) { return std::sqrt(2 * kSigmaRho * hold / (kCap * std::max(pull, 0.05f))); }

int Wetness::add(const WetDef& def) {
    size_t i = 0;
    while (i < bodies_.size() && bodies_[i].used) ++i;
    if (i >= 8) return -1;
    bodies_.reserve(8);
    if (i == bodies_.size()) bodies_.emplace_back(); else bodies_[i] = WetBody{};
    bodies_[i].def = def;
    bodies_[i].used = true;
    bodies_[i].trail.assign(size_t(kWetTrailBytes), 0);
    boxSurface(bodies_[i]);
    return int(i);
}
WetDef Wetness::around(const World& w, int body) {
    Vec3 lo{1e9f, 1e9f, 1e9f}, hi = lo * -1.0f;
    for (int id : w.shapes(body)) {
        ShapeView v;
        if (!w.shape(id, v) || v.sensor) continue;
        auto point = [&](Vec3 p, float r) { p = v.position + rotate(v.rotation, p); lo = vmin(lo, p - Vec3{r, r, r}); hi = vmax(hi, p + Vec3{r, r, r}); };
        if (v.type == ShapeType::Hull && v.hull) for (const Vec3& p : v.hull->verts) point(p, 0);
        else for (int k = 0; k < 8; ++k) point({k & 1 ? v.half.x : -v.half.x, k & 2 ? v.half.y : -v.half.y, k & 4 ? v.half.z : -v.half.z}, v.radius);
    }
    if (lo.x > hi.x) return {body, {}, {0.5f, 0.5f, 0.5f}};
    return {body, (lo + hi) * 0.5f, vmax((hi - lo) * 0.5f, Vec3{0.02f, 0.02f, 0.02f})};
}
void Wetness::fit(int i, const World& w) {
    if (i < 0 || i >= size() || !bodies_[size_t(i)].used || !w.alive(bodies_[size_t(i)].def.body)) return;
    WetBody& b = bodies_[size_t(i)];
    const int body = b.def.body;
    const DVec3 x = w.position(body);
    const Quat q = w.rotation(body), back = conj(q);
    boxSurface(b);
    for (int c = 0; c < kWetCells; ++c) {
        const int f = c / kFaceCells, a = axisOf(f);
        Vec3 way, from = b.spot[c];
        put(way, a, -signOf(f) * (2 * at(b.def.half, a) + 0.1f));
        put(from, a, at(from, a) + signOf(f) * 0.05f);
        for (const RayHit& h : w.raycastAll(moved(x, rotate(q, from)), rotate(q, way))) {
            if (h.body != body) continue;
            const Vec3 n = rotate(back, h.normal);
            if (at(n, a) * signOf(f) < 0.05f) continue;
            b.spot[c] = from + way * h.fraction;
            b.normal[c] = n;
            break;
        }
    }
}
void Wetness::remove(int i) {
    if (i < 0 || i >= size() || !bodies_[size_t(i)].used) return;
    WetBody& b = bodies_[size_t(i)];
    for (int c = 0; c < kWetCells; ++c) sum_.gone += int64_t(b.film[c]) + b.drops[c];
    for (int32_t e : b.edge) sum_.gone += e;
    for (const WetRunner& r : b.runners) if (r.face >= 0) sum_.gone += r.units;
    b = WetBody{};
}
void Wetness::rebind(int i, const WetDef& def) {
    if (i < 0 || i >= size() || !bodies_[size_t(i)].used) return;
    bodies_[size_t(i)].def = def;
    bodies_[size_t(i)].moving = false;
    boxSurface(bodies_[size_t(i)]);
}

void Wetness::rain(int i, float metres) {
    if (i < 0 || i >= size() || !bodies_[size_t(i)].used || !(metres > 0)) return;
    WetBody& b = bodies_[size_t(i)];
    // the face that looks up as the body saw it last: against the pull
    int up = 2;
    float most = 0;
    for (int f = 0; f < kFaces; ++f) { const float c = -signOf(f) * at(b.pull, axisOf(f)); if (c > most) { most = c; up = f; } }
    const float len = length(b.pull);
    const int64_t each = unitsOf(double(metres) * double(cellArea(b.def.half, up)) * double(len > 0 ? most / len : 1));
    for (int c = 0; c < kFaceCells; ++c) { b.drops[up * kFaceCells + c] += int32_t(each); sum_.rained += each; }
    b.wet = b.wet || each > 0;
}

void Wetness::land(int i, Vec3 local, int64_t units) {
    if (i < 0 || i >= size() || !bodies_[size_t(i)].used || units <= 0) return;
    WetBody& b = bodies_[size_t(i)];
    const Vec3 h = b.def.half, p = local - b.def.centre;
    const Vec3 n{p.x / h.x, p.y / h.y, p.z / h.z};
    // the nearest surface of the three faces it may have come to
    int c = 0;
    float best = 1e30f;
    for (const int f : {n.y > 0 ? 2 : 3, n.x > 0 ? 0 : 1, n.z > 0 ? 4 : 5}) {
        const int k = cellOn(f, n);
        const float far = std::fabs(at(b.spot[k] - local, axisOf(f)));
        if (far < best) { best = far; c = k; }
    }
    b.drops[c] += int32_t(std::min<int64_t>(units, 1 << 24));
    sum_.taken += std::min<int64_t>(units, 1 << 24);
    b.wet = true;
}

void Wetness::step(float dt, const World& world, WaterSurface* water) {
    if (!(dt > 0)) return;
    ++steps_;
    const double unitsEach = water ? water->unitVolume() / kWetUnit : 0;   // 16 for cells of 0.125 m
    int drips = 0;
    for (WetBody& b : bodies_) {
        if (!b.used) continue;
        const int body = b.def.body;
        if (body < 0 || !world.alive(body)) continue;
        const Vec3 x = world.position(body), half = b.def.half, centre = b.def.centre;
        const Quat q = world.rotation(body);
        const Vec3 v = world.linearVelocity(body), spin = world.angularVelocity(body);
        // what the body feels: gravity less its own acceleration, and the air that goes by
        Vec3 a = b.moving ? (v - b.last) * (1 / dt) : Vec3{};
        const float al = length(a);
        if (al > 25) a = a * (25 / al);
        b.last = v;
        b.moving = true;
        const Quat back = conj(q);
        const Vec3 pull = rotate(back, Vec3{0, -kG, 0} - a);
        b.pull = b.pull + (pull - b.pull) * std::min(1.0f, dt * 6);
        b.air = rotate(back, v * -1.0f);
        const float speed = length(v);

        if (water) {
            // ---- dipping: the surface at the four corners of the box
            float level[4];
            DVec3 spot[4];
            int wetCorner = -1;
            for (int k = 0; k < 4; ++k) {
                const Vec3 at3 = x + rotate(q, centre + Vec3{k & 1 ? half.x : -half.x, 0, k & 2 ? half.z : -half.z});
                const WaterSample s = water->sample(double(at3.x), double(at3.z));
                spot[k] = {double(at3.x), 0, double(at3.z)};
                level[k] = s.wet ? float(s.surface) : -1e9f;
                if (s.wet) wetCorner = k;
            }
            if (wetCorner >= 0 && std::max({level[0], level[1], level[2], level[3]}) > x.y + centre.y - 2 * std::max({half.x, half.y, half.z})) {
                const float run = std::min(0.3f, params.splash * speed * speed);
                const Vec3 going = speed > 0.5f ? b.air * (-1 / speed) : Vec3{};
                int64_t need = 0;
                int32_t* want = delta_, *heap = delta_ + kWetCells;   // to the film; of it to the drops
                std::memset(heap, 0, kWetCells * sizeof(int32_t));
                for (int f = 0; f < kFaces; ++f) {
                    const int ax = axisOf(f);
                    const float full = float(unitsOf(double(params.film) * double(cellArea(half, f))));
                    const float up = run * (at(going, ax) * signOf(f) > -0.3f ? 1.0f : 0.3f);
                    for (int cv = 0; cv < kWetV; ++cv) for (int cu = 0; cu < kWetU; ++cu) {
                        const int c = f * kFaceCells + cv * kWetU + cu;
                        const Vec3 n = unit(f, cu, cv);
                        const int near = (n.x > 0 ? 1 : 0) + (n.z > 0 ? 2 : 0);
                        const float y = x.y + rotate(q, b.spot[c]).y;
                        const int32_t more = y < level[near] + up && int32_t(full) > b.film[c] ? int32_t(full) - b.film[c] : 0;
                        want[c] = more;
                        need += more;
                    }
                }
                // Driving through water fast throws it up over the body: blobs of it, most of them in front.
                const float thrown = std::min(1.0f, (speed - 2) / 8) * dt * params.spray;
                if (thrown > 0 && std::min({level[0], level[1], level[2], level[3]}) > -1e8f && x.y + centre.y - half.y < std::max({level[0], level[1], level[2], level[3]})) {
                    for (int f = 0; f < kFaces; ++f) {
                        if (f == 3) continue;
                        const int ax = axisOf(f);
                        const float facing = at(going, ax) * signOf(f), blob = float(unitsOf(double(kDropFull) * double(cellArea(half, f))));
                        for (int k = 0; k < kFaceCells; ++k) {
                            const int c = f * kFaceCells + k;
                            const float ahead = at(unit(f, k % kWetU, k / kWetU), 0) * going.x + at(unit(f, k % kWetU, k / kWetU), 2) * going.z;
                            const float chance = thrown * (f == 2 ? 2.0f : 0.6f) * std::max(0.1f, 0.5f + 0.5f * std::max(facing, ahead));
                            if (noise01(steps_, uint64_t(c) + 7000) >= chance) continue;
                            const int32_t more = int32_t(blob * (0.5f + 2 * noise01(steps_, uint64_t(c) + 8000)));
                            if (b.drops[c] < int32_t(3 * blob)) { want[c] += more; need += more; heap[c] = more; }
                        }
                    }
                }
                if (need > 0 && unitsEach >= 1) {
                    const int64_t ask = int64_t(std::ceil(double(need) / unitsEach));
                    const DVec3 from = spot[wetCorner];
                    const int64_t got = -water->addUnits(from.x, from.z, -ask);
                    int64_t have = int64_t(double(got) * unitsEach), last = -1;
                    sum_.taken += have;
                    for (int c = 0; c < kWetCells && have > 0; ++c) {
                        if (!want[c]) continue;
                        const int32_t give = int32_t(std::min<int64_t>(want[c], have));
                        const int32_t beads = std::min(give, heap[c]);
                        b.drops[c] += beads;
                        b.film[c] += give - beads;
                        have -= give;
                        last = c;
                    }
                    if (last >= 0) b.film[last] += int32_t(have); else b.edge[0] += int32_t(have);
                    b.wet = b.wet || got > 0;
                }
            }
            // ---- drops that have come to rest on it
            WaterSurface::Data& d = water->data();
            size_t kept = 0;
            for (size_t k = 0; k < d.drops.size(); ++k) {
                const SprayDrop& s = d.drops[k];
                if (s.held > 0.02f && double(s.units) * unitsEach < 5e-6 / kWetUnit) {   // a gush runs off by itself
                    const Vec3 local = rotate(back, between(DVec3(x), s.position));
                    const Vec3 p = local - centre;
                    if (std::fabs(p.x) < half.x + 0.08f && std::fabs(p.y) < half.y + 0.08f && std::fabs(p.z) < half.z + 0.08f) {
                        const int64_t units = int64_t(double(s.units) * unitsEach);
                        d.inflow -= s.units;
                        land(int(&b - bodies_.data()), local, units);
                        continue;
                    }
                }
                if (kept != k) d.drops[kept] = d.drops[k];
                ++kept;
            }
            d.drops.resize(kept);
        }

        if (!b.wet) continue;
        flow(b, dt);
        run(b, dt);
        dry(b, dt, params.dryTime > 0 ? Vec3{} : rotate(conj(world.rotation(body)), params.sunFrom));

        // ---- lower edges drip
        const int64_t hangs = std::max<int64_t>(1, unitsOf(double(params.dripVolume / (1 + speed * speed * 0.01f))));   // the wind tears it off sooner
        const int32_t each = water && unitsEach >= 1 ? int32_t(std::max<int64_t>(1, int64_t(double(hangs) / unitsEach))) : 0;
        const int64_t one = each ? int64_t(double(each) * unitsEach) : hangs;
        auto drip = [&](Vec3 local, int64_t many) {   // a stream leaves as a string of drops
            ++drips;
            sum_.dripped += one * many;
            if (!each) return;
            const Vec3 arm = rotate(q, local);
            SprayDrop s;
            s.position = x + arm;
            s.velocity = v + cross(spin, x + arm - toVec3(world.centerOfMass(body)));
            s.units = int32_t(each * many);
            if (many > 1) { s.fine = det::cbrt(float(double(one) * kWetUnit * 0.2387)); s.spread = 0.012f; s.loose = 0.01f; }
            water->addDrop(s);
        };
        for (int n = 0, k = int(steps_ * 7 % 64); n < 64 && drips < params.drips * size(); ++n, k = (k + 23) % 64) {
            if (b.edge[k] < one) continue;
            const int64_t many = std::clamp<int64_t>(b.edge[k] / one / 32, 1, 16);
            b.edge[k] -= int32_t(one * many);
            const int f = k / 16 < 2 ? k / 16 : k / 16 + 2;
            const Vec3 out = edgeUnit(k);
            drip(Vec3{b.spot[f * kFaceCells + k % 16].x, centre.y - half.y, b.spot[f * kFaceCells + k % 16].z} + Vec3{out.x * 0.01f, -0.01f, out.z * 0.01f}, many);
        }
        // a face that hangs over drips from anywhere, once there is more than clings to it
        for (int n = 0; n < 4 && drips < params.drips * size(); ++n) {
            const int c = std::min(kWetCells - 1, int(noise01(steps_, uint64_t(n) + 6000) * float(kWetCells))), f = c / kFaceCells;
            if (dot(b.normal[c], b.pull) < 0.6f * kG || b.drops[c] < one + unitsOf(double(0.5f * kDropFull) * double(cellArea(half, f)))) continue;
            b.drops[c] -= int32_t(one);
            drip(b.spot[c] + b.normal[c] * 0.01f, 1);
        }
    }
}

// Film and drops move to the neighbouring cells by the pull and the wind along the face.
void Wetness::flow(WetBody& b, float dt) {
    const Neighbours& next = neighbours();
    int32_t* film = delta_, *drop = delta_ + kWetCells;
    std::memset(delta_, 0, sizeof(delta_));
    int32_t edge[64] = {};
    const Vec3 half = b.def.half;
    for (int f = 0; f < kFaces; ++f) {
        const int a = axisOf(f), au = kAlong[a], av = kAcross[a];
        const float area = cellArea(half, f), deep = float(kWetUnit) / area;   // m of film per unit
        const float lu = 2 * at(half, au) / kWetU, lv = 2 * at(half, av) / kWetV;
        const float most = float(unitsOf(double(kDropFull) * double(area)));
        for (int cv = 0; cv < kWetV; ++cv) for (int cu = 0; cu < kWetU; ++cu) {
            const int c = f * kFaceCells + cv * kWetU + cu;
            const int32_t have = b.film[c], beads = b.drops[c];
            if (have <= 0 && beads <= 0) continue;
            Vec3 wind;
            const Vec3 pull = pullAt(b, c, wind);
            const float au0 = at(wind, au), av0 = at(wind, av), blow = length(wind);
            const float pu = (at(pull, au)) / kG, pv = at(pull, av) / kG;   // of the wind too
            if (have > 0) {
                const Vec3 n = b.normal[c];
                const float h = std::min(0.0005f, float(have) * deep), fall = h * h / (3 * kNu), drag = 1.2f * h * blow, down = dot(b.pull, n);
                const float su = fall * (at(b.pull, au) - at(n, au) * down) + drag * au0, sv = fall * (at(b.pull, av) - at(n, av) * down) + drag * av0;
                const float fu = std::min(0.4f, std::fabs(su) * dt / lu), fv = std::min(0.4f, std::fabs(sv) * dt / lv);
                const int32_t mu = share(have, fu, steps_, uint64_t(c)), mv = share(have - mu, fv, steps_, uint64_t(c) + 1000);
                // some of what stays breaks up into drops: water beads on paint and glass
                const int32_t bead = share(have - mu - mv, dt * params.beading, steps_, uint64_t(c) + 2000);
                film[c] -= mu + mv + bead;
                drop[c] += bead;
                if (mu) { const int to = next.to[c][su > 0 ? 0 : 1]; if (to >= 0) film[to] += mu; else edge[-1 - to] += mu; }
                if (mv) { const int to = next.to[c][sv > 0 ? 2 : 3]; if (to >= 0) film[to] += mv; else edge[-1 - to] += mv; }
            }
            if (beads > 0) {
                // over the covering amount they run together and leave as film
                const float du = pu, dv = pv, drive = std::sqrt(du * du + dv * dv);
                const float bears = most / std::sqrt(std::clamp(drive, 0.12f, 1.0f));   // where it is flatter larger drops hold on
                const int32_t over = beads > int32_t(bears) ? beads - int32_t(bears) : 0;
                if (over) { drop[c] -= over; film[c] += over; }
                const float full2 = std::min(1.0f, float(beads) / most);
                if (drive > 0.55f && full2 > 0.5f) {   // crowded ones run together and go, more of them than run() can carry
                    const float speed = std::min(0.4f, 0.12f * (drive - 0.55f)) * (full2 - 0.5f);
                    const float fu = std::min(0.4f, speed * std::fabs(du) / drive * dt / lu), fv = std::min(0.4f, speed * std::fabs(dv) / drive * dt / lv);
                    const int32_t mu = share(beads - over, fu, steps_, uint64_t(c) + 3000), mv = share(beads - over - mu, fv, steps_, uint64_t(c) + 4000);
                    drop[c] -= mu + mv;
                    if (mu) { const int to = next.to[c][du > 0 ? 0 : 1]; if (to >= 0) drop[to] += mu; else edge[-1 - to] += mu; }
                    if (mv) { const int to = next.to[c][dv > 0 ? 2 : 3]; if (to >= 0) drop[to] += mv; else edge[-1 - to] += mv; }
                }
            }
        }
    }
    for (int c = 0; c < kWetCells; ++c) { b.film[c] += film[c]; b.drops[c] += drop[c]; }
    for (int k = 0; k < 64; ++k) b.edge[k] += edge[k];
}

// The drops that run: born where drops are crowded, stopped by rough spots, fed by what is in their way.
void Wetness::run(WetBody& b, float dt) {
    const Vec3 half = b.def.half;
    // trails dry: a part of the map a step
    constexpr int kParts = 24, kPart = kWetTrailBytes / 4 / kParts;
    {
        uint8_t* t = b.trail.data() + size_t(steps_ % kParts) * kPart * 4;
        const int lose = std::max(1, int(float(kParts) * dt * 255 / (params.dryTime > 0 ? 9.0f : 60.0f) * (1 + params.wind * length(b.air)) + 0.5f));   // 10 um of water at rest
        for (int k = 0; k < kPart; ++k, t += 4) {
            const int w = t[2] - lose;
            t[2] = uint8_t(w > 0 ? w : 0);
            t[3] = w > 0 ? t[3] : 0;
        }
    }
    int free = 0;
    for (int n = 0; n < 12; ++n) {   // births
        const int c = std::min(kWetCells - 1, int(noise01(steps_, uint64_t(n) + 9000) * float(kWetCells))), f = c / kFaceCells;
        const float most = float(unitsOf(double(kDropFull) * double(cellArea(half, f))));
        if (float(b.drops[c]) < 0.3f * most || float(b.drops[c]) < most * noise01(steps_, uint64_t(n) + 9100)) continue;
        Vec3 wind;
        const float r = wetHeldRadius(length(pullAt(b, c, wind)), params.hold) * (1.02f + 0.3f * noise01(steps_, uint64_t(n) + 9200));
        const int32_t units = int32_t(kCap * r * r * r * float(1 / kWetUnit));
        if (r > 0.0055f || units > b.drops[c]) continue;   // flatter than that it is a puddle
        while (free < kWetRunners && b.runners[free].face >= 0) ++free;
        if (free == kWetRunners) break;
        const Vec3 p = unit(f, c % kFaceCells % kWetU, c % kFaceCells / kWetU);
        const int a = axisOf(f), ka = kTrailAcross[a], kl = kTrailAlong[a];
        const float wideA = float(kWetTrailA) / float(ka == kAlong[a] ? kWetU : kWetV), wideL = float(kWetTrailL) / float(kl == kAlong[a] ? kWetU : kWetV);
        WetRunner& d = b.runners[free];
        d = {};
        d.face = f;
        d.a = std::clamp((at(p, ka) + 1) * (kWetTrailA / 2) + (noise01(steps_, uint64_t(n) + 9300) - 0.5f) * wideA, 0.0f, kWetTrailA - 0.01f);
        d.l = std::clamp((at(p, kl) + 1) * (kWetTrailL / 2) + (noise01(steps_, uint64_t(n) + 9400) - 0.5f) * wideL, 0.0f, kWetTrailL - 0.01f);
        d.from = d.a; d.column = int(d.a); d.row = int(d.l);
        d.units = units;
        b.drops[c] -= units;
    }
    auto across = [](float x, int column) { return uint8_t(std::clamp((x - float(column) + 1) * 85.0f, 0.0f, 255.0f)); };
    for (int i = 0; i < kWetRunners; ++i) {
        WetRunner& d = b.runners[i];
        if (d.face < 0) continue;
        const int f = d.face, ax = axisOf(f), ka = kTrailAcross[ax], kl = kTrailAlong[ax], c = cellOfTrail(f, d.a, d.l);
        const float la = 2 * at(half, ka) / kWetTrailA, ll = 2 * at(half, kl) / kWetTrailL, area = cellArea(half, f);
        Vec3 wind;
        const Vec3 pull = pullAt(b, c, wind);
        const float p = length(pull), r = det::cbrt(float(d.units) * float(kWetUnit / double(kCap)));
        // held by the line round it: more on a rough spot, less where it is wet already. Places are 9 mm wide.
        const uint64_t place = uint64_t(f) << 40 | uint64_t(d.a * la * 110) << 20 | uint64_t(d.l * ll * 110);
        const float rough = 0.8f + 0.7f * noise01(place, 77), least = wetHeldRadius(p, params.hold * rough);
        const float over = (r * r) / (least * least) - 1;   // force over what holds, less one
        const float want = over > 0 ? std::min(0.8f, 0.12f * over * r / 0.0023f) : 0;
        d.speed += (want - d.speed) * std::min(1.0f, dt * 12);
        d.still = d.speed < 0.002f ? d.still + dt : 0;
        if (d.units < 3 || d.still > 2.5f || p < 0.3f) {   // one of the many again; its picture dries with the trail
            b.drops[c] += d.units;
            d = {};
            continue;
        }
        const float go = std::min(d.speed * dt, 0.9f * ll);
        // it swerves to the sides from rough spot to rough spot
        const float lean = (noise01(place, 78) - 0.5f) * 0.9f;
        const float pa = at(pull, ka) / p + lean * std::fabs(at(pull, kl)) / p, pl = at(pull, kl) / p;
        const float a1 = d.a + go * pa / la, l1 = d.l + go * pl / ll;
        // what lies in its way comes with it, and a little stays behind
        if (go > 0) {
            const float path = 2 * r * go / area;
            const int32_t more = share(b.drops[c], std::min(0.5f, 0.7f * path), steps_, uint64_t(i) + 9500);
            const int32_t less = std::min(d.units, int32_t(3e-6f * 2 * r * go * float(1 / kWetUnit) + noise01(steps_, uint64_t(i) + 9700)));
            b.drops[c] += less - more;
            d.units += more - less;
            if (const int32_t extra = d.units - int32_t(6e-8 / kWetUnit); extra > 0) { d.units -= extra; b.film[c] += extra; }   // a rivulet
        }
        uint8_t* t = b.trail.data() + 4 * size_t((f * kWetTrailL + d.row) * kWetTrailA + d.column);
        const uint8_t wet = uint8_t(std::min(255.0f, 255 * std::sqrt(float(d.units) * float(kWetUnit / 6e-8))));
        const bool up = pl > 0, side = a1 < 0 || a1 >= kWetTrailA, end = l1 < 0 || l1 >= kWetTrailL;
        const int row = int(std::floor(l1));
        t[2] = wet;
        t[up ? 0 : 1] = across(d.from, d.column);
        t[up ? 1 : 0] = across(a1, d.column);
        if (!side && !end && row == d.row) {
            t[3] = uint8_t((up ? 1 : 128) + std::clamp(int((l1 - float(row)) * 127), 0, 126));
            d.a = a1; d.l = l1;
            continue;
        }
        t[3] = 0;
        if (!side && !end) { d.a = d.from = a1; d.l = l1; d.column = int(a1); d.row = row; continue; }
        // round the corner
        const int axis = side ? ka : kl;
        const int to = 2 * axis + ((side ? a1 : l1) < 0 ? 1 : 0);
        if (to == 3 && ax != 1) {
            const int u = c % kFaceCells % kWetU;
            b.edge[(ax == 0 ? f : f - 2) * 16 + u] += d.units;
            d = {};
            continue;
        }
        Vec3 n;
        put(n, ax, signOf(f) * 0.999f);
        put(n, ka, std::clamp(a1 * (2.0f / kWetTrailA) - 1, -0.999f, 0.999f));
        put(n, kl, std::clamp(l1 * (2.0f / kWetTrailL) - 1, -0.999f, 0.999f));
        d.face = to;
        d.a = d.from = (at(n, kTrailAcross[axis]) + 1) * (kWetTrailA / 2);
        d.l = (at(n, kTrailAlong[axis]) + 1) * (kWetTrailL / 2);
        d.column = int(d.a); d.row = int(d.l);
    }
}

float wetEvaporation(float kelvin, float humidity, float speed, float absorbed) {
    const float c = std::clamp(kelvin - 273.15f, -40.0f, 60.0f), q = 1 / (c + 243.04f), full = 610.94f * det::exp(17.625f * c * q), slope = full * 17.625f * 243.04f * q * q;
    const float watts = (slope * absorbed + (5.7f + 3.8f * std::max(speed, 0.0f)) * full * (1 - std::clamp(humidity, 0.0f, 1.0f))) / (slope + 66.0f);
    return std::max(0.0f, watts / 2.45e9f);   // J/m^3 to evaporate water
}

void Wetness::dry(WetBody& b, float dt, Vec3 sun) {   // sun: from where, in the body frame
    float loss[kFaces], mean = 0;   // m/s
    for (int f = 0; f < kFaces; ++f) {
        const float up = (f & 1 ? -1.0f : 1.0f) * (f < 2 ? sun.x : f < 4 ? sun.y : sun.z);
        loss[f] = params.dryTime > 0 ? params.film * (1 + params.wind * length(b.air)) / std::max(1.0f, params.dryTime)
                                     : wetEvaporation(params.kelvin, params.humidity, params.breeze + length(b.air), params.sun * std::max(0.0f, up));
        mean += loss[f] / float(kFaces);
    }
    bool any = false;
    for (int f = 0; f < kFaces; ++f) {
        const float each = float(double(loss[f]) * double(cellArea(b.def.half, f)) / kWetUnit) * dt;
        for (int k = 0; k < kFaceCells; ++k) {
            const int c = f * kFaceCells + k;
            if (b.film[c] <= 0 && b.drops[c] <= 0) continue;
            int32_t go = int32_t(each + noise01(steps_, uint64_t(c) + 5000));
            const int32_t fromFilm = std::min(go, b.film[c]);
            b.film[c] -= fromFilm;
            const int32_t fromDrops = std::min(go - fromFilm, b.drops[c]);
            b.drops[c] -= fromDrops;
            sum_.gone += fromFilm + fromDrops;
            any = any || b.film[c] > 0 || b.drops[c] > 0;
        }
    }
    for (int k = 0; k < 64; ++k) {   // at an edge it dries like a wet spot of 5 cm^2
        if (b.edge[k] <= 0) continue;
        const int32_t go = std::min(b.edge[k], int32_t(mean * 5e-4f * float(1 / kWetUnit) * dt + noise01(steps_, uint64_t(k) + 9900)));
        b.edge[k] -= go;
        sum_.gone += go;
        any = any || b.edge[k] > 0;
    }
    for (int k = 0; k < kWetRunners; ++k) {
        WetRunner& r = b.runners[k];
        if (r.face < 0) continue;
        const int32_t go = std::min(r.units, int32_t(mean * 5e-4f * float(1 / kWetUnit) * dt + noise01(steps_, uint64_t(k) + 10000)));
        r.units -= go;
        sum_.gone += go;
        any = true;
    }
    if (!any) std::fill(b.trail.begin(), b.trail.end(), uint8_t(0));
    b.wet = any;
}

void Wetness::copy(int i, uint8_t* film, uint8_t* drops) const {
    if (i < 0 || i >= size() || !bodies_[size_t(i)].used || !bodies_[size_t(i)].wet) { std::memset(film, 0, kWetCells); std::memset(drops, 0, kWetCells); return; }
    const WetBody& b = bodies_[size_t(i)];
    for (int f = 0; f < kFaces; ++f) {
        const double area = double(cellArea(b.def.half, f));
        const float kf = 255.0f / float(unitsOf(0.0002 * area)), kd = 255.0f / float(unitsOf(double(kDropFull) * area));
        for (int k = 0; k < kFaceCells; ++k) {
            const int c = f * kFaceCells + k;
            film[c] = uint8_t(std::min(255.0f, float(b.film[c]) * kf));
            drops[c] = uint8_t(std::min(255.0f, float(b.drops[c]) * kd));
        }
    }
}

int64_t Wetness::held() const {
    int64_t s = 0;
    for (const WetBody& b : bodies_) {
        if (!b.used) continue;
        for (int c = 0; c < kWetCells; ++c) s += int64_t(b.film[c]) + b.drops[c];
        for (int32_t e : b.edge) s += e;
        for (const WetRunner& r : b.runners) s += r.face >= 0 ? r.units : 0;
    }
    return s;
}

uint64_t Wetness::stateHash() const {
    StateHash h;
    h.u64(steps_);
    for (const WetBody& b : bodies_) {
        if (!b.used) continue;
        for (int c = 0; c < kWetCells; ++c) { h.i32(b.film[c]); h.i32(b.drops[c]); }
        for (int32_t e : b.edge) h.i32(e);
        for (const WetRunner& r : b.runners) if (r.face >= 0) { h.i32(r.face); h.i32(r.units); h.f32(r.a); h.f32(r.l); h.f32(r.speed); }
        h.f32(b.pull.x); h.f32(b.pull.y); h.f32(b.pull.z);
    }
    return h.value();
}

}  // namespace d3::phys::dim3
