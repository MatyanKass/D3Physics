// D3 Physics 3D: water on bodies (d3/physics/d3/wet3d.h).
//
// The map is the six faces of a box; what leaves a face over an edge arrives on the face round the corner, except downwards
// off a side face: there it waits at the edge and leaves as a drop. A step: dip, catch resting drops, flow, dry, drip.
// Speeds of the flow: a thin film under gravity creeps at g h^2 / (3 nu) (Nusselt, 1916), under the shear of the air at
// tau h / mu; for h = 0.15 mm that is 0.07 m/s down a door, and 0.14 m/s at 20 m/s of wind. Drops stick until gravity and
// wind together overcome the line that holds their rim; the threshold is tuned.
#include "d3/physics/d3/wet3d.h"

#include <algorithm>
#include <cmath>
#include <cstring>

#include "d3/core/hash.h"
#include "d3/physics/d3/water3d.h"
#include "d3/physics/d3/world.h"
#include "water3d_impl.h"

namespace d3::phys::dim3 {
namespace {

constexpr int kFaces = 6, kFaceCells = kWetU * kWetV;
constexpr float kG = 9.81f;
constexpr float kDropFull = 0.0001f;    // m of water as drops that cover a place; more runs together and flows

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

}  // namespace

int Wetness::add(const WetDef& def) {
    size_t i = 0;
    while (i < bodies_.size() && bodies_[i].used) ++i;
    if (i >= 8) return -1;
    bodies_.reserve(8);
    if (i == bodies_.size()) bodies_.emplace_back(); else bodies_[i] = WetBody{};
    bodies_[i].def = def;
    bodies_[i].used = true;
    return int(i);
}
void Wetness::remove(int i) {
    if (i < 0 || i >= size() || !bodies_[size_t(i)].used) return;
    WetBody& b = bodies_[size_t(i)];
    for (int c = 0; c < kWetCells; ++c) sum_.gone += int64_t(b.film[c]) + b.drops[c];
    for (int32_t e : b.edge) sum_.gone += e;
    b = WetBody{};
}
void Wetness::rebind(int i, const WetDef& def) {
    if (i < 0 || i >= size() || !bodies_[size_t(i)].used) return;
    bodies_[size_t(i)].def = def;
    bodies_[size_t(i)].moving = false;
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
    // Most drops come from above, and the box is higher than a bonnet: the top, unless clearly beside or before it.
    int f = 2;
    if (std::fabs(n.x) > 0.92f && std::fabs(n.x) >= std::fabs(n.z)) f = n.x > 0 ? 0 : 1;
    else if (std::fabs(n.z) > 0.94f) f = n.z > 0 ? 4 : 5;
    const int c = cellOn(f, n);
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
                        const float y = x.y + rotate(q, centre + mul(n, half)).y;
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
                            const float chance = thrown * (f == 2 ? 1.0f : 0.6f) * std::max(0.1f, 0.5f + 0.5f * std::max(facing, ahead));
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
                if (s.held > 0.02f) {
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
        dry(b, dt);

        // ---- lower edges drip
        const int64_t one = unitsOf(double(params.dripVolume));
        for (int n = 0, k = int(steps_ * 7 % 64); n < 64 && drips < params.drips * size(); ++n, k = (k + 23) % 64) {
            if (b.edge[k] < one) continue;
            ++drips;
            int64_t out = one;
            if (water && unitsEach >= 1) {
                const int32_t units = int32_t(std::max<int64_t>(1, int64_t(double(one) / unitsEach)));
                out = int64_t(double(units) * unitsEach);
                if (out > b.edge[k]) continue;
                const Vec3 n3 = edgeUnit(k), local = centre + mul(n3, half) + Vec3{n3.x * 0.02f, -0.02f, n3.z * 0.02f}, arm = rotate(q, local);
                SprayDrop s;
                s.position = x + arm;
                s.velocity = v + cross(spin, x + arm - toVec3(world.centerOfMass(body)));
                s.units = units;
                water->addDrop(s);
            }
            b.edge[k] -= int32_t(out);
            sum_.dripped += out;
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
        const float sign = signOf(f), area = cellArea(half, f);
        const float lu = 2 * at(half, au) / kWetU, lv = 2 * at(half, av) / kWetV;
        const float full = float(unitsOf(double(params.film) * double(area))), most = float(unitsOf(double(kDropFull) * double(area)));
        const float pu = at(b.pull, au) / kG, pv = at(b.pull, av) / kG;
        const float wu = at(b.air, au), wv = at(b.air, av), hit = std::max(0.0f, -at(b.air, a) * sign);
        for (int cv = 0; cv < kWetV; ++cv) for (int cu = 0; cu < kWetU; ++cu) {
            const int c = f * kFaceCells + cv * kWetU + cu;
            const int32_t have = b.film[c], beads = b.drops[c];
            if (have <= 0 && beads <= 0) continue;
            // the air that hits a face head on goes off to its sides
            const Vec3 n = unit(f, cu, cv);
            const float au0 = wu + hit * 0.5f * at(n, au), av0 = wv + hit * 0.5f * at(n, av), wind = std::sqrt(au0 * au0 + av0 * av0);
            if (have > 0) {
                const float h = std::min(2.0f, float(have) / full);
                const float su = 0.07f * h * h * pu + 0.14f * h * au0 * wind / 400, sv = 0.07f * h * h * pv + 0.14f * h * av0 * wind / 400;
                const float fu = std::min(0.4f, std::fabs(su) * dt / lu), fv = std::min(0.4f, std::fabs(sv) * dt / lv);
                const int32_t mu = share(have, fu, steps_, uint64_t(c)), mv = share(have - mu, fv, steps_, uint64_t(c) + 1000);
                // some of what stays breaks up into drops: water beads on paint and glass
                const int32_t bead = share(have - mu - mv, dt * 0.7f, steps_, uint64_t(c) + 2000);
                film[c] -= mu + mv + bead;
                drop[c] += bead;
                if (mu) { const int to = next.to[c][su > 0 ? 0 : 1]; if (to >= 0) film[to] += mu; else edge[-1 - to] += mu; }
                if (mv) { const int to = next.to[c][sv > 0 ? 2 : 3]; if (to >= 0) film[to] += mv; else edge[-1 - to] += mv; }
            }
            if (beads > 0) {
                // over the covering amount they run together and leave as film
                const int32_t over = beads > int32_t(most) ? beads - int32_t(most) : 0;
                if (over) { drop[c] -= over; film[c] += over; }
                const float du = pu + au0 * wind / 324, dv = pv + av0 * wind / 324, drive = std::sqrt(du * du + dv * dv);
                const float full2 = std::min(1.0f, float(beads) / most);
                if (drive > 0.55f && full2 > 0.3f) {   // the large ones run; the small ones stay behind
                    const float speed = std::min(0.4f, 0.12f * (drive - 0.55f)) * full2;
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

void Wetness::dry(WetBody& b, float dt) {
    const float rate = (1 + params.wind * length(b.air)) / std::max(1.0f, params.dryTime);
    bool any = false;
    for (int f = 0; f < kFaces; ++f) {
        const float each = float(unitsOf(double(params.film) * double(cellArea(b.def.half, f)))) * dt * rate;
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
    for (int32_t e : b.edge) any = any || e > 0;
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
        h.f32(b.pull.x); h.f32(b.pull.y); h.f32(b.pull.z);
    }
    return h.value();
}

}  // namespace d3::phys::dim3
