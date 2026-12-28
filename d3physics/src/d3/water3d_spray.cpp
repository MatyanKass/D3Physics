// D3 Physics 3D: the life of water that has left the surface (WaterParams::livingSpray).
//
// A drop is a parcel of whole units of the grid's water. Sheets, jets and falling crests are many parcels side by side.
// One step:
//   neighbours   parcels that touch share their motion, make room for each other and pull a little when they part. Pairs
//                push with equal and opposite impulses, read old velocities only, and so depend on no order. This is far
//                less than a pressure solver: a sheet in free flight has no pressure, only its collisions need one.
//   flight       gravity, drag of a ball (Abraham 1970, Phys. Fluids 13, 2194: Cd = 0.2924 (1 + 9.06 / sqrt Re)^2, and never
//                less than WaterParams::dropDrag), less in company; break-up by the wind above a Weber number of 12 (Pilch &
//                Erdman 1987, https://doi.org/10.1016/0301-9322(87)90063-2) within 5 (rho/rho_air)^0.5 D/v. The papers exist
//                as cited, but were not read: the numbers of the drag law and that 5 are from memory. The test holds the
//                fall speeds against measured ones.
//   walls        swept against the real shapes: what comes in along the normal stays as a push on the body, the rest slides
//   landing      volume, momentum and air go to the cell; the balance stays exact because units are whole numbers
// Splash particles beside a height field: Chentanez & Mueller 2010,
// https://matthias-research.github.io/pages/publications/hfFluid.pdf; theirs neither meet each other nor count volume.
//
// Surface tension is weak at this size: a sheet of 1 cm draws back at sqrt(2 sigma / rho h) = 0.12 m/s (Taylor, Culick; https://en.wikipedia.org/wiki/Taylor-Culick_speed), so
// what holds a sheet together is that its water flies the same way. WaterParams::dropCohesion exaggerates it for the eye.
#include "water3d_impl.h"

#include <algorithm>
#include <chrono>
#include <cmath>

#include "d3/core/detmath.h"
#include "d3/core/simd.h"
#include "world_impl.h"

namespace d3::phys::dim3 {
namespace {

using Clock = std::chrono::steady_clock;
float msSince(Clock::time_point t) { return std::chrono::duration<float, std::milli>(Clock::now() - t).count(); }

constexpr float kParcel = 0.032f;             // m: larger drops count as this among neighbours, and fall apart
constexpr float kReach = 1.6f;                 // two parcels feel each other up to this times the sum of their radii,
constexpr float kApart = 0.8f;                 // and rest at this: a body of water of equal balls has them there
constexpr float kPitch = 2 * kReach * kParcel;
constexpr float kFine = 0.0025f;               // m: smaller ones fly alone
constexpr float kMistRadius = 0.0002f;         // m
constexpr float kMistLife = 1.1f;              // s
constexpr float kFilm = 0.02f;                 // m: less water than this over a cell does not catch a drop that falls past a stone
constexpr float kAirDensity = 1.2f, kAirViscosity = 1.5e-5f;   // kg/m^3, m^2/s
constexpr float kTension = 0.072f;             // N/m, water
constexpr float kStableDrop = 0.0045f;            // m: about the largest radius with which a drop falls in one piece
constexpr float kSail = 0.55f;                 // wind that a sheet feels, of its speed
constexpr float kMistWide = 0.10f, kMistGrows = 0.5f;   // m and m/s, radius of a puff of haze
enum End : uint8_t { kFlies, kLands, kLost };

struct Seen { DVec3 at; Quat q; };
Seen placeOf(const Shape& s, const Body& b) {
    if (s.centred) return {b.x, b.q};
    return {moved(b.x, mul(b.R, s.local.p)), b.q * s.local.q};
}
// Distance to a convex shape and the way out. Hulls: to the farthest plane, which is less than the distance beside edges.
// A hull is done with at the first plane `enough` away: whoever asks has no use for more, and most hulls near a drop end there.
float gapTo(const Shape& s, const HullView& hull, Vec3 p, Vec3& n, float enough = 1e30f) {
    switch (s.c.type) {
        case ShapeType::Sphere: case ShapeType::Capsule: {
            const Vec3 e = s.c.type == ShapeType::Sphere ? p : p - Vec3{0, clampf(p.y, -s.c.half.y, s.c.half.y), 0};
            const float l = length(e);
            n = l > 1e-9f ? e * (1 / l) : Vec3{0, 1, 0};
            return l - s.c.radius;
        }
        case ShapeType::Box: {
            const Vec3 a = vabs(p) - s.c.half, out = vmax(a, {}), sign{p.x < 0 ? -1.0f : 1.0f, p.y < 0 ? -1.0f : 1.0f, p.z < 0 ? -1.0f : 1.0f};
            const float l = length(out);
            if (l > 0) { n = mul(out, sign) * (1 / l); return l; }
            if (a.x >= a.y && a.x >= a.z) { n = {sign.x, 0, 0}; return a.x; }
            if (a.y >= a.z) { n = {0, sign.y, 0}; return a.y; }
            n = {0, 0, sign.z};
            return a.z;
        }
        case ShapeType::Plane: n = s.planeNormal; return dot(n, p);
        case ShapeType::Hull: {
            float most = -1e30f;
            for (int f = 0; f < hull.faceCount; ++f) {
                const float d = dot(hull.normals[f], p) - hull.offsets[f];
                if (d > most) { most = d; n = hull.normals[f]; if (d >= enough) break; }
            }
            return most;
        }
        default: return 1e30f;
    }
}

// In the box of a shape, made larger by `more`. Reads one float past each corner, which lies in the same struct.
template <class N> bool within(simd::F4 a, const N& k, simd::F4 more) {
    using namespace simd;
    return (bits((a < loadu(&k.hi.x) + more) & (loadu(&k.lo.x) - more < a)) & 7) == 7;
}

// How far from its position a drop is drawn, m (the shaders spray.vert and mote.vert of the demo). Single ones: as thick as they are.
float reachOf(const SprayDrop& d) { return d.span > 0 ? length(d.wide) + 2 * length(d.along) : d.fine > 0 || d.mist ? 1.35f * d.spread + 0.01f : minf(d.radius, 0.02f); }

// What a cloud covers of the light through it: cross-section of its droplets over its own. 0..1
float shadeOf(const SprayDrop& d) { const float t = d.radius * d.radius * d.radius / (maxf(d.fine, 1e-4f) * maxf(d.spread * d.spread, d.radius * d.radius)); return t / (1 + t); }
float radiusOf(double units, double unitVolume) { return det::cbrt(float(units * unitVolume * 0.2387324146)); }

// A direction from two numbers in 0..1.
Vec3 anywhere(float a, float b) {
    float s, c;
    det::sincos(6.2831853f * a, s, c);
    const float u = 2 * b - 1, ring = std::sqrt(maxf(0, 1 - u * u));
    return {ring * c, u, ring * s};
}

}  // namespace

// ---------------------------------------------------------------- among each other

void WaterSurface::Data::dropNeighbours(const WaterParams& p, float dt) {
    using namespace simd;
    DropWork& k = work;
    const size_t n = drops.size();
    k.key.resize(n); k.key2.resize(n); k.order.resize(n); k.order2.resize(n);
    const auto cell = [](float v, int most) { return uint32_t(clampf(std::floor(v * (1 / kPitch)) + float(most / 2), 1, float(most - 2))); };
    for (size_t q = 0; q < n; ++q) {
        const Vec3 a = between(middle, drops[q].position);
        k.key[q] = cell(a.z, 2048) << 21 | cell(a.y, 1024) << 11 | cell(a.x, 2048);
        k.order[q] = int32_t(q);
    }
    for (int shift = 0; shift < 33; shift += 11) {
        int32_t from[2049] = {};
        for (size_t q = 0; q < n; ++q) ++from[((k.key[q] >> shift) & 2047) + 1];
        for (int b = 0; b < 2048; ++b) from[b + 1] += from[b];
        for (size_t q = 0; q < n; ++q) { const int32_t to = from[(k.key[q] >> shift) & 2047]++; k.key2[size_t(to)] = k.key[q]; k.order2[size_t(to)] = k.order[q]; }
        k.key.swap(k.key2); k.order.swap(k.order2);
    }
    // Only those that push others go on, close together. A piece of a sheet is flat, no ball; droplets of two clouds pass each other.
    for (auto* v : {&k.x, &k.y, &k.z, &k.r, &k.m, &k.vx, &k.vy, &k.vz}) v->resize(n + 4);
    k.cellKey.clear(); k.cellStart.clear();
    size_t many = 0;
    for (size_t q = 0; q < n; ++q) {
        const size_t drop = size_t(k.order[q]);
        SprayDrop& d = drops[drop];
        k.dv[drop] = {};
        d.crowd = 0;
        if (d.mist || d.radius < kFine || d.span > 0 || d.fine > 0) continue;
        const Vec3 a = between(middle, d.position);
        k.x[many] = a.x; k.y[many] = a.y; k.z[many] = a.z;
        k.r[many] = minf(d.radius, kParcel); k.m[many] = maxf(float(d.units), 1);
        k.vx[many] = d.velocity.x; k.vy[many] = d.velocity.y; k.vz[many] = d.velocity.z;
        k.order2[many] = int32_t(drop);
        if (many == 0 || k.key[q] != k.cellKey.back()) { k.cellKey.push_back(k.key[q]); k.cellStart.push_back(int32_t(many)); }
        ++many;
    }
    for (size_t q = many; q < many + 4; ++q) { k.x[q] = k.y[q] = k.z[q] = 1e9f; k.r[q] = 0; k.m[q] = 1; k.vx[q] = k.vy[q] = k.vz[q] = 0; }
    const int cells = int(k.cellKey.size());
    k.cellKey.push_back(0xFFFFFFFFu); k.cellStart.push_back(int32_t(many));

    const float share = minf(0.12f, 8 * dt), pull = p.dropCohesion * dt;
    jobs->chunks(cells, 48, [&](int, int c0, int c1, int) {
        // the cells are in order, so the first neighbour in each of the nine rows only moves on
        int row[9];
        for (int q = 0; q < 9; ++q) row[q] = -1;
        for (int c = c0; c < c1; ++c) {
            const uint32_t key = k.cellKey[size_t(c)];
            int first[9], last[9], rows = 0;
            for (int dz = -1; dz <= 1; ++dz) for (int dy = -1; dy <= 1; ++dy) {
                const int q = (dz + 1) * 3 + dy + 1;
                const uint32_t lo = key + (uint32_t(dz) << 21) + (uint32_t(dy) << 11) - 1;
                if (row[q] < 0) row[q] = int(std::lower_bound(k.cellKey.begin(), k.cellKey.end() - 1, lo) - k.cellKey.begin());
                while (k.cellKey[size_t(row[q])] < lo && row[q] < cells) ++row[q];
                int e = row[q];
                while (e < cells && k.cellKey[size_t(e)] <= lo + 2) ++e;
                if (e > row[q]) { first[rows] = k.cellStart[size_t(row[q])]; last[rows++] = k.cellStart[size_t(e)]; }
            }
            for (int32_t i = k.cellStart[size_t(c)]; i < k.cellStart[size_t(c) + 1]; ++i) {
                const size_t a = size_t(i), drop = size_t(k.order2[a]);
                const F4 x = splat(k.x[a]), y = splat(k.y[a]), z = splat(k.z[a]), r = splat(k.r[a]), m = splat(k.m[a]), vx = splat(k.vx[a]), vy = splat(k.vy[a]), vz = splat(k.vz[a]);
                const F4 one = splat(1), tiny = splat(1e-12f), firm = splat(0.35f), room = splat(6.0f), gentle = splat(0.8f), sharing = splat(share), pulling = splat(4 * pull);
                F4 ax = zero(), ay = zero(), az = zero(), crowd = zero();
                float nearest = 1e30f;
                for (int w = 0; w < rows; ++w) for (int32_t j = first[w]; j < last[w]; j += 4) {
                    const size_t b = size_t(j);
                    const F4 dx1 = x - loadu(&k.x[b]), dy1 = y - loadu(&k.y[b]), dz1 = z - loadu(&k.z[b]), d2 = dx1 * dx1 + dy1 * dy1 + dz1 * dz1;
                    const F4 rj = loadu(&k.r[b]), sum = r + rj, reach = sum * splat(kReach);
                    M4 in = (d2 < reach * reach) & (d2 > tiny);
                    if (j + 4 > last[w]) in = in & (set(0, 1, 2, 3) < splat(float(last[w] - j)));
                    if (!any(in)) continue;
                    const F4 d = sqrt(max(d2, tiny)), t = one / d, nx1 = dx1 * t, ny1 = dy1 * t, nz1 = dz1 * t, mj = loadu(&k.m[b]), mu = maskz(in, mj / (m + mj));
                    const F4 q = one - d / reach, near = q * q, rest = sum * splat(kApart), over = rest - d;
                    const F4 ux = loadu(&k.vx[b]) - vx, uy = loadu(&k.vy[b]) - vy, uz = loadu(&k.vz[b]) - vz, closing = ux * nx1 + uy * ny1 + uz * nz1;
                    const M4 touch = over > zero();
                    const F4 out = select(touch, firm * max(closing, zero()) + min(over * room, gentle), -(pulling * q * (one - q - q)));
                    const F4 along = mu * near * sharing, away = mu * out;
                    ax += along * ux + away * nx1; ay += along * uy + away * ny1; az += along * uz + away * nz1;
                    crowd += maskz(in, near * min(one, mj / m));
                    // two small ones that touch and fly alike become one
                    const M4 same = in & (d < sum * splat(0.6f)) & (sum < splat(0.018f)) & (ux * ux + uy * uy + uz * uz < splat(0.25f));
                    if (const int bitsOf = bits(same)) for (int l = 0; l < 4; ++l) if (bitsOf >> l & 1) { const float far = lane(d2, l); if (far < nearest) { nearest = far; k.out[drop].twin = k.order2[b + size_t(l)]; } }
                }
                const auto total = [](F4 v) { alignas(16) float t[4]; store(t, v); return (t[0] + t[1]) + (t[2] + t[3]); };
                k.dv[drop] = {total(ax), total(ay), total(az)};
                drops[drop].crowd = minf(1, total(crowd) * (1 / 1.2f));
            }
        }
    }, "drops: neighbours");
}

// ---------------------------------------------------------------- one drop

// A bluff body drags air along: at its side an eighth of its speed, less and less until 3 m away (tuned; no flow around it).
Vec3 WaterSurface::Data::draught(const DVec3& at) const {
    Vec3 sum;
    for (const Edge& e : edges) {
        if (e.body < 0) continue;
        const float far = lengthSq(between(e.at, at)), near = maxf(0.0f, 1 - far * (1 / 9.0f));
        sum += e.v * (0.12f * near * near);
    }
    return sum;
}

void WaterSurface::Data::moveDrop(SprayDrop& d, DropWork::Out& o, const WaterParams& p, const Ocean& ocean, const World* world, const NearShape* shapes, int count, int around, float dt) const {
    const World::Data* wd = world ? &world->data() : nullptr;
    d.velocity.y -= p.gravity * dt;
    {   // the air: exact for a steady fall, stable for any size
        if (d.span > 0) {   // a sheet across the wind is a sail: drag coefficient about 1 on its own area
            const Vec3 normal = cross(d.wide, d.along);
            const float area = length(normal), volume = float(double(d.units) * unitVolume());   // a quarter of its area, m^2
            if (area > 1e-7f) {
                const float thick = volume / (4 * area), blow = dot(d.velocity, normal) / area, light = 0.5f * kAirDensity / (maxf(1.0f, p.density) * maxf(thick, 2e-4f));
                if (p.dropDrag > 0) d.velocity -= normal * (blow / area * (1 - 1 / (1 + dt * light * std::fabs(blow))));
                // It flaps like a flag. The fastest wave grows at rate a V^2 / sqrt(2 sigma rho h) (long waves of a thin sheet, a: of the
                // air; from the balance of the film's mass, tension and the pressure of the wind), and at e^12 the sheet is through.
                // The air goes along with a wide sheet, so V is less than its speed (kSail, tuned). Thin ones tear anyhow.
                const float wind = kSail * length(d.velocity), film = maxf(thick, 2e-4f);
                // What pours calmly holds until a hole in it opens faster than it is carried down: at sqrt(2 sigma / (rho h)) (Taylor 1959,
                // Culick 1960), over half a metre here (tuned).
                const float tear = d.pours ? 2 * std::sqrt(2 * kTension / (maxf(1.0f, p.density) * film)) : 0.8f + 0.004f / maxf(thick, 1e-3f);
                d.torn += dt * (tear + (p.dropBreakup > 0 ? kAirDensity * wind * wind / (12 * std::sqrt(2 * kTension * maxf(1.0f, p.density) * film)) : 0.0f));
            } else d.torn += 2 * dt;
            d.wide += d.open * dt;
        }
        if (d.fine <= 0 && !d.mist && !(d.span > 0) && d.radius > kStableDrop && d.crowd < 0.3f && d.age > 0.1f && p.dropBreakup > 0) {   // no drop of that size holds together
            d.fine = kStableDrop * (0.3f + 0.5f * noise01(uint64_t(d.units), 5)); d.spread = 2.2f * d.radius; d.loose = 0.06f * length(d.velocity) + 0.2f + 5 * d.radius;
        }
        const bool cloud = d.fine > 0 && !d.mist && !(d.span > 0);
        const float size = cloud ? minf(d.fine, d.radius) : d.radius;
        if (cloud) d.crowd = shadeOf(d);
        const float v = length(d.velocity), a = std::sqrt(v) + 9.06f * std::sqrt(kAirViscosity / (2 * size));
        const float cdv = maxf(p.dropDrag * v, 0.2924f * a * a * minf(1, p.dropDrag * 1e6f));   // 0: no air at all
        const Vec3 wind = (cloud || d.mist) && !edges.empty() ? draught(d.position) : Vec3{};
        const float pull = 0.375f * kAirDensity / (maxf(1.0f, p.density) * size) * cdv * (1 - 0.8f * d.crowd);
        d.velocity = wind + (d.velocity - wind) * (1 / (1 + dt * pull));
        const float weber = kAirDensity * v * v * 2 * size * (1 - d.crowd) / kTension;
        if (weber > 12 && !d.mist && !(d.span > 0)) d.strain += dt * p.dropBreakup * v / (10 * size * std::sqrt(maxf(1.0f, p.density) / kAirDensity)); else d.strain = 0;
        if (cloud) {
            d.spread += d.loose * dt;
            d.loose *= 1 / (1 + dt * pull);
            if (d.strain >= 1) { d.strain = 0; d.fine = maxf(0.6f * d.fine, 2e-4f); }   // its droplets break, it stays
        }
    }
    // the piece before it has flown the same path one step longer
    if (d.span > 0) d.along = (d.velocity - d.source) * d.span + d.stretch * d.age;
    const DVec3 from = d.position;
    Vec3 way = d.velocity * dt;
    const float r = minf(d.radius, 0.02f);
    bool leant = false, stony = false, ground = false;
    Vec3 wall;
    float slow = 0;
    int i, j;
    if (wd && !(d.span > 0 && d.age < 0.002f)) {   // a sheet begins at the wall that throws it
        const float mass = float(double(d.units) * unitVolume()) * p.density;
        const Aabb box = Aabb{vmin({}, way), vmax({}, way)};
        const Vec3 at = toVec3(from);
        for (int round = 0; round < 2; ++round) {
            // the first wall on the way
            float soonest = 2;
            int hit = -1;
            Vec3 normal, relative;
            for (int q = 0; q < count; ++q) {
                const NearShape& near = shapes[q];
                const Shape& s = wd->shapes[size_t(near.shape)];
                const Body& b = wd->bodies[size_t(s.body)];
                const bool moves = near.moves;
                if (near.bounded) {
                    const Aabb& f = s.fat;
                    if (near.still && at.x > f.lo.x - dx && at.x < f.hi.x + dx && at.z > f.lo.z - dx && at.z < f.hi.z + dx) stony = true;
                    if (at.x + box.lo.x > near.hi.x || at.x + box.hi.x < near.lo.x || at.y + box.lo.y > near.hi.y || at.y + box.hi.y < near.lo.y || at.z + box.lo.z > near.hi.z || at.z + box.hi.z < near.lo.z) continue;
                }
                const Vec3 under = moves ? b.v + cross(b.w, between(b.x, from)) : Vec3{};
                const Vec3 rel = way - under * dt;     // seen from the body
                const float far = length(rel);
                if (s.concave()) {
                    if (far < 1e-7f) continue;
                    RayCastOut ray;
                    if (!rayShape(s, b, from, rel * (1 + r / far), 1, ray) || dot(ray.normal, rel) >= 0) continue;
                    const float t = maxf(0, ray.fraction * (far + r) - r) / far;
                    if (t < soonest) { soonest = t; hit = q; normal = ray.normal; relative = rel; }
                    continue;
                }
                const Seen pose{near.at, near.q};
                HullView hull;
                if (s.c.type == ShapeType::Hull) hull = viewOf(*s.hull);
                const Vec3 start = invRotate(pose.q, between(pose.at, from)), go = invRotate(pose.q, rel);
                Vec3 n1;
                float gone = 0, gap = gapTo(s, hull, start, n1, far + r + 1e-4f) - r;
                if (gap > far) continue;
                for (int step = 0; step < 12 && gap > 1e-4f && gone < far; ++step) {
                    gone += gap;
                    if (gone >= far) break;
                    gap = gapTo(s, hull, start + go * (gone / far), n1) - r;
                }
                if (gone >= far && far > 0) continue;
                const float t = far > 0 ? gone / far : 0;
                if (gap < 0 && gone == 0) {            // it starts inside: out, or back into the water if it is deep in there
                    if (gap < -0.25f) { o.end = kLands; return; }
                    d.position = moved(d.position, rotate(pose.q, n1 * -gap));
                }
                if (dot(n1, go) >= 0) continue;        // on its way out
                if (t < soonest) { soonest = t; hit = q; normal = rotate(pose.q, n1); relative = rel; }
            }
            if (hit < 0 || soonest > 1) break;
            const Shape& s = wd->shapes[size_t(shapes[hit].shape)];
            const Body& b = wd->bodies[size_t(s.body)];
            const Vec3 point = between(b.x, from) + way * soonest - normal * r, under = b.type != BodyType::Static && b.awake >= 0 ? b.v + cross(b.w, point) : Vec3{};
            const Vec3 v = d.velocity - under;
            const float in = dot(v, normal);
            const Vec3 along = v - normal * in;
            const float speed = length(along);
            // nothing bounces; along the wall the film is as thick as the drop is wide and rubs
            const Vec3 left = d.mist ? along : along * (1 / (1 + dt * p.dropWallDrag * speed / maxf(d.radius, 1e-3f)));
            Vec3 change = left - v;
            if (b.type == BodyType::Dynamic) {
                const Vec3 dir = lengthSq(change) > 0 ? normalize(change) : normal;
                const Vec3 turn = cross(point, dir);
                const float heavy = mass * (b.invMass + dot(turn, mul(turnedDiagonal(b.R, b.invI), turn)));
                change = change * (1 / (1 + heavy));   // a light body gives way
                if (o.body < 0 || o.body == s.body) {
                    if (o.body < 0) o.arm = point;
                    o.body = s.body;
                    o.push -= change * mass;
                }
            }
            if (-in > o.hard) { o.hard = -in; o.n = normal; }
            d.velocity += change;
            // to the wall, then along it for the rest of the step
            d.position = moved(d.position, way * soonest);
            way = (left + under) * (dt * (1 - soonest));
            leant = true; wall = normal; slow = length(left); ground = normal.y > 0.98f && !(b.invMass > 0) && lengthSq(b.v) < 1e-6f;
            (void)relative;
            if (round == 0 && lengthSq(way) > 0) {
                // one more wall may stand there: seen from here
                DVec3 there = moved(d.position, way);
                Vec3 t3 = toVec3(there);
                bool blocked = false;
                for (int q = 0; q < count && !blocked; ++q) {
                    if (q == hit) continue;
                    const Shape& s2 = wd->shapes[size_t(shapes[q].shape)];
                    if (s2.concave()) continue;
                    const NearShape& near = shapes[q];   // its box is wider than the shape by more than r
                    if (near.bounded && (t3.x > near.hi.x || t3.x < near.lo.x || t3.y > near.hi.y || t3.y < near.lo.y || t3.z > near.hi.z || t3.z < near.lo.z)) continue;
                    const Seen pose{near.at, near.q};
                    HullView hull;
                    if (s2.c.type == ShapeType::Hull) hull = viewOf(*s2.hull);
                    Vec3 n2;
                    const float gap = gapTo(s2, hull, invRotate(pose.q, between(pose.at, there)), n2, r) - r;
                    if (gap < 0) { n2 = rotate(pose.q, n2); const float back = dot(way, n2); if (back < 0) { way -= n2 * back; there = moved(d.position, way); t3 = toVec3(there); const float in2 = dot(d.velocity, n2); if (in2 < 0) d.velocity -= n2 * in2; } }
                }
            }
            break;
        }
    }
    d.position = moved(d.position, way);
    if (wd) {
        // Nothing passes a surface that has no inside, not even in the corner after a slide.
        const Vec3 went = between(from, d.position);
        const float far = length(went);
        if (leant && far > 1e-6f) for (int q = 0; q < count; ++q) {
            const Shape& s = wd->shapes[size_t(shapes[q].shape)];
            if (!s.concave()) continue;
            RayCastOut ray;
            if (!rayShape(s, wd->bodies[size_t(s.body)], from, went, 1, ray) || dot(ray.normal, went) >= 0) continue;
            d.position = moved(moved(from, went * ray.fraction), ray.normal * r);
            if (const float in = dot(d.velocity, ray.normal); in < 0) d.velocity -= ray.normal * in;
            break;
        }
        d.near = false; d.wall = {}; d.gap = d.face = 0;
        const float reach = reachOf(d) + 0.1f;
        const Vec3 a = toVec3(d.position);
        const simd::F4 at4 = simd::set(a.x, a.y, a.z, 0), reach4 = simd::splat(reach);
        for (int q = 0; q < around && !d.near; ++q) {
            d.near = !shapes[q].bounded || within(at4, shapes[q], reach4);
        }
    }
    if (d.mist) d.spread = maxf(d.spread, kMistWide) + kMistGrows * dt;
    d.age += dt;
    // ---- resting: on a flat roof it would stay for ever; it runs off somehow
    if (leant && ground) d.held += dt;                      // on standing level ground it is a film after a quarter of a second
    else if (leant && slow < 0.2f + 0.5f * p.gravity * dt) d.held += dt; else if (leant) d.held = maxf(0, d.held - 0.5f * dt);
    if (d.held > (ground || (stony && wall.y > 0.7f) ? 0.25f : 1.5f)) { o.end = kLands; return; }
    if (!finite(d.velocity) || (d.mist && d.age > kMistLife)) { o.end = kLands; return; }
    if (d.age > 30) { o.end = kLands; return; }
    // ---- the water below
    if (!cellOf(d.position.x, d.position.z, i, j)) {
        const double floor = desc.edge == WaterDesc::Sea ? desc.origin.y + double(desc.seaLevel) + double(ocean.waves.empty() ? 0.0f : ocean.height(d.position.x, d.position.z, time)) : desc.origin.y - 100.0;
        if (d.position.y <= floor) o.end = kLost;
        return;
    }
    const size_t c = at(i, j);
    float level = surfaceUnits(c);
    const float high = float(d.position.y - desc.origin.y);
    if (high > level + disp[c] + 0.1f + 2 * dx) return;   // far above it: no need to know better
    const bool deep = float(h[c]) * kMetre > kFilm;
    if (deep) { float y; if (levelAt(d.position.x, d.position.z, y)) level = y; }
    else if (stony) level -= maxf(1.5f * dx, 0.1f);    // the cell is as high as the middle of the stone: its real side decides
    const float below = level - high;
    if (below < 0) return;
    if (d.span > 0 && d.velocity.y > 0 && below < 0.5f) return;   // the root of a sheet may be under water; to move it would tear its row
    if (d.velocity.y > 0 && below < 0.5f && !d.mist) { d.position.y += double(below); return; }   // on its way up it stays on top of the water that rises with it
    o.end = kLands;
}

// ---------------------------------------------------------------- solids

int WaterSurface::Data::shapesNear(const World& world, const Aabb& box, bool outside, float dt, NearShape* out) const {
    const World::Data& wd = world.data();
    int32_t found[kNear];
    int count = 0;
    bool full = false;
    const auto take = [&](int si) {
        const Shape& s = wd.shapes[size_t(si)];
        if (s.sensor || (!outside && (si == wd.groundShape || s.c.type == ShapeType::HeightField))) return;   // the ground is that of the grid
        if (count >= kNear) { full = true; return; }
        found[count++] = si;
    };
    wd.moving.query(box, take);
    wd.still.query(box, take);
    for (int si : wd.planes) take(si);
    std::sort(found, found + count);
    for (int q = 0; q < count; ++q) {
        const Shape& s = wd.shapes[size_t(found[q])];
        const Body& b = wd.bodies[size_t(s.body)];
        const bool moves = b.type != BodyType::Static && b.awake >= 0;
        const float grow = 0.021f + (moves ? (length(b.v) + length(b.w) * b.outer) * dt : 0.0f);
        const Seen pose = placeOf(s, b);
        out[q] = {found[q], moves, s.c.type != ShapeType::Plane, b.type == BodyType::Static && !s.concave(), s.fat.lo - Vec3{grow, grow, grow}, s.fat.hi + Vec3{grow, grow, grow}, pose.at, pose.q};
    }
    return full ? -1 : count;
}

namespace {
// How far a convex shape reaches along n, m from its place; both in its own frame.
float topOf(const Shape& s, Vec3 n) {
    switch (s.c.type) {
        case ShapeType::Sphere: return s.c.radius;
        case ShapeType::Capsule: return std::fabs(n.y) * s.c.half.y + s.c.radius;
        case ShapeType::Box: return dot(vabs(n), s.c.half);
        case ShapeType::Hull: { float most = -1e30f; for (const Vec3& v : s.hull->verts) most = maxf(most, dot(v, n)); return most; }
        default: return 1e30f;
    }
}
}  // namespace

// The bodies have moved: out of them, and how much room there is.
bool WaterSurface::Data::settleDrop(SprayDrop& d, const World& world, const NearShape* shapes, int count, NearGap* more, float dt) const {
    const World::Data& wd = world.data();
    constexpr float kIn = 1e-4f;
    const float r = clampf(d.radius, 0.004f, 0.02f);
    const auto gapAt = [&](int q, const DVec3& p, Vec3& n, float enough) {   // to a convex shape
        const Shape& s = wd.shapes[size_t(shapes[q].shape)];
        HullView hull;
        if (s.c.type == ShapeType::Hull) hull = viewOf(*s.hull);
        const float gap = gapTo(s, hull, invRotate(shapes[q].q, between(shapes[q].at, p)), n, enough);
        n = rotate(shapes[q].q, n);
        return gap;
    };
    const auto convex = [&](int q) { return !wd.shapes[size_t(shapes[q].shape)].concave(); };
    const auto solidAt = [&](const DVec3& p) {
        const Vec3 a = toVec3(p);
        const simd::F4 a4 = simd::set(a.x, a.y, a.z, 0), none = simd::splat(0);
        Vec3 n;
        for (int q = 0; q < count; ++q) if (convex(q) && (!shapes[q].bounded || within(a4, shapes[q], none)) && gapAt(q, p, n, 0) < -kIn) return true;
        return false;
    };
    // ---- out by the nearest face of all it is in that leads into the open, rather by the one that came towards it
    // (bodies are made of several shapes: the nearest face of one lies as often as not inside of the next)
    const bool film = d.span > 0, cloud = !film && (d.fine > 0 || d.mist);
    float reach = reachOf(d);
    Vec3 a = toVec3(d.position);
    int others = 0;
    bool any = false;
    const auto measure = [&] {   // false: it is in one of them
        others = 0; any = false;
        bool free = true;
        const simd::F4 a4 = simd::set(a.x, a.y, a.z, 0), reach4 = simd::splat(reach);
        for (int q = 0; q < count; ++q) {
            const NearShape& k = shapes[q];
            if (k.bounded && !within(a4, k, reach4)) continue;
            any = true;
            if (!convex(q)) continue;
            NearGap& o = more[others++];
            o.q = int32_t(q);
            o.gap = gapAt(q, d.position, o.n, reach);
            free &= o.gap >= -kIn;
        }
        return free;
    };
    bool free = measure();
    for (int round = 0; round < 3 && !free; ++round) {
        float best = 1e30f, bestShut = 1e30f;
        DVec3 open = d.position, shut = d.position;
        for (int m = 0; m < others; ++m) {
            const int q = more[m].q;
            const Vec3 n = more[m].n;
            const float gap = more[m].gap;
            if (gap >= -kIn) continue;
            const Shape& s = wd.shapes[size_t(shapes[q].shape)];
            const Body& b = wd.bodies[size_t(s.body)];
            const Vec3 u = d.velocity - (shapes[q].moves ? b.v + cross(b.w, between(b.x, d.position)) : Vec3{});
            const auto look = [&](Vec3 n1, float deep) {
                const float price = deep * (dot(n1, u) < 0 ? 1.0f : 2.0f);
                if (price >= best) return;
                const DVec3 to = moved(d.position, n1 * (deep + r));
                int i, j;
                if (cellOf(to.x, to.z, i, j) && float(to.y - desc.origin.y) < float(this->b[at(i, j)]) * kMetre) return;   // into the ground
                if (solidAt(to)) { if (price < bestShut) { bestShut = price; shut = to; } return; }
                best = price; open = to;
            };
            const Vec3 p = invRotate(shapes[q].q, between(shapes[q].at, d.position));
            if (s.c.type == ShapeType::Box) {
                for (int k = 0; k < 6; ++k) {
                    const float sign = k & 1 ? 1.0f : -1.0f;
                    const Vec3 m = k < 2 ? Vec3{sign, 0, 0} : k < 4 ? Vec3{0, sign, 0} : Vec3{0, 0, sign};
                    look(rotate(shapes[q].q, m), dot(vabs(m), s.c.half) - dot(m, p));
                }
            } else if (s.c.type == ShapeType::Hull) {
                const HullView hull = viewOf(*s.hull);
                for (int f = 0; f < hull.faceCount; ++f) look(rotate(shapes[q].q, hull.normals[f]), hull.offsets[f] - dot(hull.normals[f], p));
            } else look(n, -gap);
        }
        if (!(best < 1e30f) && !(bestShut < 1e30f)) return false;
        d.position = best < 1e30f ? open : shut;
        a = toVec3(d.position);
        free = measure();
    }
    if (!free) return false;

    // ---- the wall next to it
    d.wall = {}; d.gap = d.face = 0;
    if (!film && !cloud) { d.near = false; return true; }
    int nearest = -1;
    float gap = reach;
    Vec3 wall;
    for (int m = 0; m < others; ++m) if (more[m].gap < gap) { gap = more[m].gap; nearest = more[m].q; wall = more[m].n; }
    if (any) for (int q = 0; q < count; ++q) {   // a surface: what it shows to the axes and to the flight
        if (convex(q) || !within(simd::set(a.x, a.y, a.z, 0), shapes[q], simd::splat(reach))) continue;
        const Shape& s = wd.shapes[size_t(shapes[q].shape)];
        const float v = length(d.velocity);
        for (int e = 0; e < 7; ++e) {
            const float sign = e & 1 ? reach : -reach;
            const Vec3 way = e < 2 ? Vec3{sign, 0, 0} : e < 4 ? Vec3{0, sign, 0} : e < 6 ? Vec3{0, 0, sign} : d.velocity * (reach / maxf(v, 1e-3f));
            RayCastOut ray;
            if (!rayShape(s, wd.bodies[size_t(s.body)], d.position, way, 1, ray)) continue;
            const float in = -dot(ray.normal, way) * ray.fraction;
            if (in > 0 && in < gap) { gap = in; nearest = q; wall = ray.normal; }
        }
    }
    d.near = any;
    if (nearest < 0) return true;
    // What stands wholly behind this wall is hidden by it already; for the rest a cloud draws together and a sheet is cut short.
    for (int m = 0; m < others; ++m) {
        const NearGap& o = more[m];
        if (o.q == nearest || o.gap >= reach) continue;
        const NearShape& k = shapes[o.q];
        const Shape& s = wd.shapes[size_t(k.shape)];
        const float top = dot(between(d.position, k.at), wall) + topOf(s, invRotate(k.q, wall));   // over the drop
        if (top <= -gap + 0.02f) continue;
        if (cloud) { d.spread = minf(d.spread, maxf(o.gap - 0.01f, 0.01f) / 1.35f); reach = reachOf(d); continue; }
        for (int turn = 0; turn < 4; ++turn) {
            int in = 0;
            for (int e = 0; e < 9; ++e) {
                const Vec3 x = d.wide * float(e % 3 - 1) + d.along * float(e / 3);
                if (dot(x, wall) < -gap) continue;
                Vec3 n;
                in += gapAt(o.q, moved(d.position, x), n, 0) < -0.01f;
            }
            if (!in) break;
            d.wide = d.wide * 0.6f; d.along = d.along * 0.6f; d.span *= 0.6f; d.stretch = d.stretch * 0.6f; d.torn += 0.08f;
        }
    }
    // Between two steps both are drawn a little back: the smaller of the two gaps.
    const Shape& s = wd.shapes[size_t(shapes[nearest].shape)];
    const Body& b = wd.bodies[size_t(s.body)];
    const Vec3 u = d.velocity - (shapes[nearest].moves ? b.v + cross(b.w, between(b.x, d.position)) : Vec3{});
    d.wall = wall; d.gap = maxf(0, gap - maxf(0, dot(u, wall)) * dt);
    if (shapes[nearest].bounded) {
        const Vec3 side = (s.fat.hi + s.fat.lo) * 0.5f - a;
        d.face = length(side - wall * dot(side, wall)) + 0.5f * length(s.fat.hi - s.fat.lo);
    } else d.face = 1e6f;
    return true;
}

void WaterSurface::settleDrops(World& world, float dt) {
    Data& d = *d_;
    if (!params.livingSpray || d.drops.empty() || !(dt > 0)) { d.settling.clear(); d.settlingOf = 0; return; }
    const auto t0 = Clock::now();
    if (d.settling.capacity() < size_t(d.desc.maxDrops)) { d.settling.reserve(size_t(d.desc.maxDrops)); d.settled.reserve(size_t(d.desc.maxDrops)); }
    // The order is that of the last step. Whoever took drops since then has only made their neighbours others.
    { size_t k = 0; for (const int32_t q : d.settling) if (size_t(q) < d.drops.size()) d.settling[k++] = q; d.settling.resize(k); }
    for (size_t q = std::min(d.settlingOf, d.drops.size()); q < d.drops.size(); ++q) if (d.drops[q].near) d.settling.push_back(int32_t(q));
    d.settlingOf = 0;
    const int n = int(d.settling.size());
    if (!n) return;
    d.settled.assign(d.drops.size(), 1);
    const auto look = [&](const auto& self, int from, int to) -> void {
        Data::NearShape shapes[Data::kNear];
        Data::NearGap gaps[Data::kNear];
        Aabb box{{1e30f, 1e30f, 1e30f}, {-1e30f, -1e30f, -1e30f}};
        bool outside = false;
        for (int k = from; k < to; ++k) {
            const SprayDrop& q = d.drops[size_t(d.settling[size_t(k)])];
            const float reach = reachOf(q) + 0.05f;
            const Vec3 a = toVec3(q.position), more{reach, reach, reach};
            box.lo = vmin(box.lo, a - more); box.hi = vmax(box.hi, a + more);
            int i, j;
            outside |= !d.cellOf(q.position.x, q.position.z, i, j);
        }
        int count = d.shapesNear(world, box, outside, 0, shapes);
        if (count < 0) {
            if (to - from > 1) { const int mid = (from + to) / 2; self(self, from, mid); self(self, mid, to); return; }
            count = Data::kNear;
        }
        for (int k = from; k < to; ++k) { const size_t q = size_t(d.settling[size_t(k)]); d.settled[q] = d.settleDrop(d.drops[q], world, shapes, count, gaps, dt); }
    };
    d.jobs->chunks(n, 24, [&](int, int from, int to, int) { look(look, from, to); }, "drops: solids");
    // no way out: its water goes to the pond under it
    size_t kept = 0;
    for (size_t q = 0; q < d.drops.size(); ++q) {
        if (!d.settled[q]) { d.inflow -= d.landDrop(d.drops[q], params, dt); continue; }
        if (kept != q) d.drops[kept] = d.drops[q];
        ++kept;
    }
    d.drops.resize(kept);
    d.settling.clear();
    d.stats.drops = int(kept);
    const float ms = msSince(t0);
    d.stats.msSpray += ms; d.stats.msPart[12] += ms; d.stats.msTotal += ms;
}

// ---------------------------------------------------------------- back to the grid

int64_t WaterSurface::Data::landDrop(const SprayDrop& d, const WaterParams& p, float dt) {
    int i, j;
    if (!cellOf(d.position.x, d.position.z, i, j) || b[at(i, j)] == kWall) return d.units;
    const size_t c = at(i, j);
    if (!d.mist && d.radius > 0.009f && d.velocity.y < -1.5f && rings.size() < 192 && float(h[c]) * kMetre > kFilm) rings.push_back({{d.position.x, desc.origin.y + double(surfaceUnits(c)), d.position.z}, minf(d.radius, 0.03f), 0});
    const int64_t fitted = give(i, j, d.units);
    if (d.position.x > keepOut[0] && d.position.x < keepOut[2] && d.position.z > keepOut[1] && d.position.z < keepOut[3]) fallen.push_back({i, j, int32_t(fitted)});
    if (d.mist || !finite(d.velocity)) return d.units - fitted;
    // Air under what it hits: as wide as it is, and never on one cell alone. Droplets do not go deep and take little.
    if (!air.empty()) {
        const float gives = float(double(d.units) * unitVolume()) * minf(d.fine > 0 ? 1.0f : 3.0f, p.airShare * lengthSq(d.velocity) / (0.4f * maxf(p.gravity, 0.01f)));
        if (d.spread > 1.5f * dx) giveAirAround(d.position.x, d.position.z, d.spread + 1.6f * dx, gives);
        else {
            const float unit = minf(gives / (16 * dx * dx) * kAirUnits, 1e8f);
            for (int e = -1; e <= 1; ++e) for (int a = -1; a <= 1; ++a) if (i + a >= 0 && j + e >= 0 && i + a < nx && j + e < nz) giveAir(i + a, j + e, int64_t(unit * float((2 - a * a) * (2 - e * e))));
        }
    }
    // Sideways: the faces of the cell take over what the drop had more than they. The new water has added its share at the
    // speed of the faces already.
    const auto was = [&](const std::vector<float>& v, size_t step) { return 0.5f * ((this->b[c - step] != kWall ? v[c - step] : 0.0f) + (this->b[c + step] != kWall ? v[c] : 0.0f)); };
    shove(c, double(fitted), d.velocity.x - was(u, 1), d.velocity.z - was(w, size_t(stride)));
    // Downwards: a blow on 3 x 3 cells during the next step.
    if (p.landingBlow > 0 && d.velocity.y < 0 && float(h[c]) * kMetre > kFilm && pressed.size() + 9 <= kBlows) {
        const float head = p.landingBlow * -d.velocity.y * float(double(fitted) / 1048576.0) / (maxf(p.gravity, 0.01f) * dt);   // m, if one cell took it
        for (int e = -1; e <= 1; ++e) for (int a = -1; a <= 1; ++a) {
            if (i + a < 0 || j + e < 0 || i + a >= nx || j + e >= nz || h[at(i + a, j + e)] <= 0) continue;
            pressed.push_back({int32_t((j + e) * nx + i + a), head * float((2 - a * a) * (2 - e * e)) * (1 / 16.0f)});
        }
    }
    return d.units - fitted;
}

// ---------------------------------------------------------------- the step

void WaterSurface::Data::liveDrops(const WaterParams& p, const Ocean& ocean, World* world, float dt) {
    const float quality = clampf(p.quality, 0, 1);
    const size_t most = size_t(desc.maxDrops), cap = size_t(dropRoom(quality));
    { size_t k = 0; for (DropRing& r : rings) { r.age += dt; if (r.age < 0.5f) rings[k++] = r; } rings.resize(k); }
    if (drops.empty()) return;
    if (rings.capacity() < 192) rings.reserve(192);
    if (drops.capacity() < most) drops.reserve(most);
    if (work.out.capacity() < most) {   // once
        for (auto* v : {&work.key, &work.key2}) v->reserve(most);
        for (auto* v : {&work.order, &work.order2}) v->reserve(most);
        for (auto* v : {&work.x, &work.y, &work.z, &work.r, &work.m, &work.vx, &work.vy, &work.vz}) v->reserve(most + 4);
        work.cellKey.reserve(most + 1); work.cellStart.reserve(most + 1);
        work.out.reserve(most); work.dv.reserve(most); settling.reserve(most); settled.reserve(most);
    }
    if (pressed.capacity() < kBlows) pressed.reserve(kBlows);
    if (sleepers.capacity() < kSleepers) sleepers.reserve(kSleepers);
    const double unit = unitVolume();
    const uint64_t seed = steps * 1000003u + 77;
    // A part of drop q flies on by itself; what it gains in momentum the drop loses.
    const auto part = [&](size_t q, float share, Vec3 dv, Vec3 aside, bool mist) {
        SprayDrop& d = drops[q];
        const int32_t units = int32_t(double(d.units) * double(share));
        if (units <= 0 || units >= d.units || drops.size() >= cap) return;
        SprayDrop s = d;
        s.units = units;
        s.radius = mist ? kMistRadius : radiusOf(double(units), unit);
        s.mist = mist; s.strain = 0; s.held = 0; s.span = 0; s.torn = 0; s.pours = false;
        if (mist) s.fine = s.spread = s.loose = 0;
        s.age = maxf(d.age, 1e-3f);
        if (world && d.near && lengthSq(aside) > 0.0016f)   // not through a wall
            if (const RayHit hit = world->raycast(d.position, aside); hit.hit) aside = aside * maxf(0, hit.fraction - 0.02f / length(aside));
        s.velocity += dv; s.position = moved(s.position, aside);
        d.velocity -= dv * (float(units) / float(d.units - units));
        d.units -= units;
        d.radius = radiusOf(double(d.units), unit);
        drops.push_back(s);
    };
    // ---- the new ones: no two alike. Large ones come apart, each sheds a few small ones and now and then some mist.
    for (size_t q = 0, n = drops.size(); q < n; ++q) {
        if (drops[q].age > 0) continue;
        drops[q].age = 1e-3f;
        if (int i, j; drops[q].air <= 0 && !foam.empty() && cellOf(drops[q].position.x, drops[q].position.z, i, j)) drops[q].air = minf(1, foam[at(i, j)] + 8 * float(air[at(i, j)]) / kAirUnits);   // as white as the water it comes from
        if (drops[q].radius < 0.004f) continue;
        if (drops[q].span > 0) {   // a sheet sheds little, from its rim
            const uint64_t id = uint64_t(q) * 64;
            if (quality > 0.3f && noise01(seed, id) < 0.25f) { const Vec3 to = anywhere(noise01(seed, id + 1), noise01(seed, id + 2)); part(q, 0.01f + 0.04f * noise01(seed, id + 3), to * (0.10f * length(drops[q].velocity)), {}, noise01(seed, id + 4) < 0.3f); }
            continue;
        }
        const float size = kParcel * (0.45f + 0.6f * noise01(seed, uint64_t(q) * 64 + 51));
        for (int k = 0; k < 6 && drops[q].radius > size && (drops.size() * 10 < cap * 8 || drops[q].radius > 1.05f * kParcel); ++k) {
            const uint64_t id = uint64_t(q) * 64 + uint64_t(k) * 2;
            const float a = noise01(seed, id), e = noise01(seed, id + 1);
            const float half = size * size * size / (drops[q].radius * drops[q].radius * drops[q].radius);
            part(q, minf(0.5f, half * (0.5f + 0.5f * a)), {}, anywhere(e, a) * (drops[q].radius * 1.2f), false);
        }
        const float speed = length(drops[q].velocity);
        const int shed = drops.size() * 10 < cap * 7 ? int(quality * 2.99f) : 0;
        for (int k = 0; k < shed; ++k) {
            const uint64_t id = uint64_t(q) * 64 + 32 + uint64_t(k) * 3;
            const float a = noise01(seed, id), e = noise01(seed, id + 1), s = noise01(seed, id + 2);
            const Vec3 to = anywhere(a, e);
            part(q, 0.004f + 0.05f * s * s * s, to * (0.12f * speed * (0.4f + s)), to * (1.5f * drops[q].radius), false);
        }
        if (speed > 3 && shed > 0 && noise01(seed, uint64_t(q) * 64 + 50) < 0.2f) part(q, 0.01f, {}, {}, true);
    }
    const size_t n = drops.size();
    work.out.assign(n, {});
    work.dv.assign(n, {});
    if (quality >= 0.2f || (steps & 1)) {
        dropNeighbours(p, quality >= 0.2f ? dt : 2 * dt);
        for (size_t q = 0; q < n; ++q) drops[q].velocity += work.dv[q];
    } else if (work.order.size() != n) {
        work.order.resize(n);
        for (size_t q = 0; q < n; ++q) work.order[q] = int32_t(q);
    }
    // ---- flight and walls. Drops that are neighbours ask for the shapes around them together.
    const auto fly = [&](const auto& self, int from, int to) -> void {
        NearShape shapes[kNear];
        int count = 0, close = 0;   // near its drawn size, near its way
        if (world) {
            Aabb box{{1e30f, 1e30f, 1e30f}, {-1e30f, -1e30f, -1e30f}}, tight = box;
            bool outside = false;
            for (int q = from; q < to; ++q) {
                const SprayDrop& d = drops[size_t(work.order[size_t(q)])];
                const float reach = reachOf(d);
                const Vec3 a = toVec3(d.position), e = a + d.velocity * dt, more = vabs(d.velocity) * dt, lo = vmin(a, e) - more, hi = vmax(a, e) + more, wide{reach, reach, reach};
                tight.lo = vmin(tight.lo, lo); tight.hi = vmax(tight.hi, hi);
                box.lo = vmin(box.lo, lo - wide); box.hi = vmax(box.hi, hi + wide);
                int i, j;
                outside |= !cellOf(d.position.x, d.position.z, i, j);
            }
            const Vec3 more{0.05f + dx, 0.1f, 0.05f + dx};
            count = shapesNear(*world, {box.lo - more, box.hi + more}, outside, dt, shapes);
            if (count < 0) {
                if (to - from > 1) { const int mid = (from + to) / 2; self(self, from, mid); self(self, mid, to); return; }
                count = kNear;
            }
            tight.lo -= more; tight.hi += more;
            for (int q = 0; q < count; ++q) {
                const NearShape& k = shapes[q];
                if (!k.bounded || (k.lo.x < tight.hi.x && k.hi.x > tight.lo.x && k.lo.y < tight.hi.y && k.hi.y > tight.lo.y && k.lo.z < tight.hi.z && k.hi.z > tight.lo.z)) { if (close != q) std::swap(shapes[close], shapes[q]); ++close; }
            }
        }
        for (int q = from; q < to; ++q) { const size_t k = size_t(work.order[size_t(q)]); moveDrop(drops[k], work.out[k], p, ocean, world, shapes, close, count, dt); }
    };
    jobs->chunks(int(n), 24, [&](int, int from, int to, int) { fly(fly, from, to); }, "drops: flight");
    // ---- one after the other: pushes, partings and landings
    size_t kept = 0;
    if (world) {
        World::Data& wd = world->data();
        // Sleepers wake when all that hits them in this step would move them; until then the ground takes it.
        sleepers.clear();
        for (size_t q = 0; q < n; ++q) {
            const DropWork::Out& o = work.out[q];
            if (o.body < 0 || wd.bodies[size_t(o.body)].awake >= 0) continue;
            size_t k = 0;
            while (k < sleepers.size() && sleepers[k].first != o.body) ++k;
            if (k == sleepers.size()) { if (k >= kSleepers) continue; sleepers.push_back({o.body, {}}); }
            sleepers[k].second += o.push;
        }
        for (const auto& k : sleepers) if (wd.bodies[size_t(k.first)].awake < 0 && lengthSq(k.second * wd.bodies[size_t(k.first)].invMass) > 0.03f * 0.03f) wd.wakeBody(k.first);
        for (size_t q = 0; q < n; ++q) {
            const DropWork::Out& o = work.out[q];
            if (o.body < 0) continue;
            Body* body = &wd.bodies[size_t(o.body)];
            if (body->awake < 0) continue;
            const Vec3 dv = o.push * body->invMass, dw = mul(turnedDiagonal(body->R, body->invI), cross(o.arm, o.push));
            const auto unlocked = [](Vec3 v, uint8_t locks) { return Vec3{(locks & 1) ? 0 : v.x, (locks & 2) ? 0 : v.y, (locks & 4) ? 0 : v.z}; };
            body->v += unlocked(dv, body->lockLinear); body->w += unlocked(dw, body->lockAngular);
        }
    }
    for (size_t q = 0; q < n; ++q) {
        const int32_t t = work.out[q].twin;
        if (t <= int32_t(q) || work.out[size_t(t)].twin != int32_t(q) || work.out[q].end || work.out[size_t(t)].end) continue;
        SprayDrop &a = drops[q], &e = drops[size_t(t)];
        const float s = float(e.units) / float(int64_t(a.units) + e.units);
        if (int64_t(a.units) + e.units > 2000000000) continue;
        a.velocity += (e.velocity - a.velocity) * s;
        a.position = moved(a.position, between(a.position, e.position) * s);
        a.air += (e.air - a.air) * s;
        a.units += e.units;
        a.radius = radiusOf(double(a.units), unit);
        e.units = 0;
    }
    // over the budget: the smallest go back first
    float least = 0;
    const float over = float(n) / float(cap);
    for (const auto& [most1, r] : {std::pair{1.0f, 0.001f}, {1.02f, 0.003f}, {1.05f, 0.006f}, {1.1f, 0.012f}, {1.15f, 0.02f}, {1.25f, 1.0f}}) if (over > most1) least = r;
    for (size_t q = 0; q < n; ++q) {
        const DropWork::Out& o = work.out[q];
        if (drops[q].units <= 0 || o.end || drops[q].radius < least) continue;
        const uint64_t id = uint64_t(q) * 64;
        if (drops[q].span > 0) {
            if (o.hard <= (drops[q].pours ? 2.0f : 0.5f) && drops[q].torn < 1) continue;   // what pours calmly runs on down a wall that it leans against
            // It falls into clouds of droplets where it was. Ribbons half a wave long, 2 pi sigma / (a V^2), roll up into threads and
            // these into droplets of 1.9 times their width (Rayleigh). The wind takes from the flight what goes into the spread:
            // for a share l of the speed there is energy for sqrt(2 l) of it sideways.
            const Vec3 a = drops[q].wide, e = drops[q].along, v = drops[q].velocity;
            const float speed = length(v), wind = maxf(kSail * speed, 0.5f), area = 4 * length(cross(a, e));
            const float film = area > 1e-6f ? minf(float(double(drops[q].units) * unit) / area, 0.03f) : 0.01f, half = 6.2832f * kTension / (kAirDensity * wind * wind);
            const float fine = clampf(0.94f * std::sqrt(1.2732f * film * minf(half, 0.05f)), 4e-4f, 5e-3f);
            const bool blown = drops[q].torn >= 1;
            const float wild = blown ? minf(0.14f + 0.006f * speed, 0.26f) * speed : 0.08f * speed;
            int pieces = quality > 0.6f ? 4 : quality > 0.3f ? 3 : 2;
            if (drops.size() * 10 > cap * 6) pieces = 2;
            if (drops[q].pours) pieces = blown ? 2 : 1;       // it came down smoothly, and the next one is close behind
            drops[q].pours = false;
            drops[q].span = 0; drops[q].torn = 0; drops[q].open = {}; drops[q].stretch = {};
            drops[q].fine = fine; drops[q].loose = 0.45f * wild;
            drops[q].spread = maxf(0.5f * (length(a) + length(e)), drops[q].radius);
            const size_t first = drops.size();
            for (int k = 1; k < pieces; ++k) {
                const uint64_t i6 = id + uint64_t(k) * 6;
                const float r1 = noise01(seed, i6), r2 = noise01(seed, i6 + 1), r3 = noise01(seed, i6 + 2), r4 = noise01(seed, i6 + 3), r5 = noise01(seed, i6 + 4), r6 = noise01(seed, i6 + 5);
                const size_t before = drops.size();
                part(q, 0.12f + 0.38f * r3, anywhere(r4, r5) * (wild * (0.4f + 0.6f * r6)), a * (1.6f * r1 - 0.8f) + e * (2 * r2), false);
                if (drops.size() > before) { SprayDrop& s = drops.back(); s.fine = clampf(fine * (0.35f + 1.3f * r6 * r6), 3e-4f, 6e-3f); s.age = drops[q].age; }
            }
            // what they have beside the common motion is paid by it, to the last bit of energy that is not there
            double all = double(drops[q].units), own = double(drops[q].units) * double(lengthSq(drops[q].velocity - v));
            for (size_t k = first; k < drops.size(); ++k) { all += double(drops[k].units); own += double(drops[k].units) * double(lengthSq(drops[k].velocity - v)); }
            if (speed > 0.01f) {
                const float lost = minf(0.55f * (float(own / all) + drops[q].loose * drops[q].loose) / (speed * speed), 0.2f);
                drops[q].velocity -= v * lost;
                for (size_t k = first; k < drops.size(); ++k) drops[k].velocity -= v * lost;
            }
            if (blown && speed > 6 && noise01(seed, id + 40) < minf(0.04f * speed, 0.7f)) part(q, 0.03f, {}, a * 0.5f, true);
            continue;
        }
        if (o.hard > 2 && drops[q].radius > 0.005f && quality > 0.3f && drops.size() * 10 < cap * 9) {
            // hit hard: it bursts to both sides along the wall with a part of the speed it lost
            const Vec3 any = anywhere(noise01(seed, id + 53), noise01(seed, id + 54)), side = any - o.n * dot(any, o.n);
            if (lengthSq(side) > 1e-4f) { const Vec3 dir = normalize(side); part(q, 0.35f + 0.15f * noise01(seed, id + 55), dir * (0.8f * o.hard), dir * drops[q].radius, false); }
            if (o.hard > 4 && noise01(seed, id + 56) < 0.3f) part(q, 0.02f, o.n * (0.15f * o.hard), {}, true);
        } else if (drops[q].strain >= 1) {
            drops[q].strain = 0;
            const Vec3 to = anywhere(noise01(seed, id + 57), noise01(seed, id + 58));
            part(q, 0.15f + 0.35f * noise01(seed, id + 59), to * (0.06f * length(drops[q].velocity)), to * drops[q].radius, drops[q].radius < 0.0012f);
        }
    }
    const size_t all = drops.size();
    work.order2.resize(all);
    for (size_t q = 0; q < all; ++q) {
        const SprayDrop d = drops[q];
        work.order2[q] = -1;
        if (d.units <= 0) continue;
        const uint8_t end = q < n ? work.out[q].end : uint8_t(kFlies);
        if (end == kLost) { inflow -= d.units; continue; }
        if (!vessels.empty() && dropInVessel(d, end == kLands, p.density, dt)) continue;
        if (end == kLands || (q < n && d.radius < least)) { inflow -= landDrop(d, p, dt); continue; }
        work.order2[q] = int32_t(kept);
        drops[kept++] = d;
    }
    drops.resize(kept);
    // those near solids, neighbours together, for settleDrops
    settling.clear();
    for (size_t q = 0; q < all; ++q) if (const int32_t to = work.order2[q < n ? size_t(work.order[q]) : q]; to >= 0 && drops[size_t(to)].near) settling.push_back(to);
    settlingOf = kept;
}

}  // namespace d3::phys::dim3
