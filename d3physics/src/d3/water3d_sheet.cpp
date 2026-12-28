// D3 Physics 3D: where water leaves the surface as a sheet (WaterParams::livingSpray): before and beside fast hulls and wheels,
// over a breaking crest, around a body that falls in.
//
// A sheet is many pieces (SprayDrop::span > 0), each a small flat parallelogram: `wide` along the line it left, and along the
// way half the distance to the piece thrown one step earlier. Pieces of a row fly the same path one after the other, so that
// is span * (velocity - source), and grows if the edge was slowing down. Nothing is stored about neighbours; there is no mesh.
//
// How fast. Seen from the hull the water comes at the relative speed U and, along a free surface, leaves no faster than it came
// (Bernoulli); it only changes direction. How much: what a jet of a small share of the depth carries, and all sheets of a body
// together never more than the share WaterParams::bowSpray of the power it loses to the water. The water comes out of the cells
// in front, and what it gained in horizontal momentum these lose: they have it from the body.
#include <algorithm>
#include <cmath>

#include "d3/core/detmath.h"
#include "water3d_impl.h"
#include "world_impl.h"

namespace d3::phys::dim3 {
namespace {

constexpr float kJet = 0.3f;        // thickness of the sheet before a hull, of the depth it stands in the water (tuned)
constexpr float kPlough = 0.22f;    // the same beside a wheel, of what it ploughs through (tuned)
constexpr float kLeast = 2.0f;      // m/s: slower ones push waves and no sheets

// Smooth noise 0..1 over a line and time: the same place on the line is thick or thin for a while. Out of that come fingers.
float rough(uint64_t seed, float s, float t) {
    const float fs = std::floor(s), ft = std::floor(t);
    float a = s - fs, b = t - ft;
    a = a * a * (3 - 2 * a); b = b * b * (3 - 2 * b);
    const auto at = [&](int i, int j) { return noise01(seed + uint64_t(int64_t(ft) + j) * 131071u, uint64_t(int64_t(fs) + i)); };
    const float lo = at(0, 0) + (at(1, 0) - at(0, 0)) * a, hi = at(0, 1) + (at(1, 1) - at(0, 1)) * a;
    return lo + (hi - lo) * b;
}

}  // namespace

// Momentum for the two faces of each axis of a cell: units * (x, z) m/s. As momentum() counts it.
void WaterSurface::Data::shove(size_t c, double units, float x, float z) {
    const auto axis = [&](std::vector<float>& v, size_t step, float speed) {
        const bool lo = b[c - step] != kWall, hi = b[c + step] != kWall;
        const double a = lo ? 0.5 * (double(h[c - step]) + double(h[c])) : 0, e = hi ? 0.5 * (double(h[c]) + double(h[c + step])) : 0;
        if (!(a + e > 0)) return;
        const float dv = float(units * double(speed) / (a + e));
        if (lo) v[c - step] += dv;
        if (hi) v[c] += dv;
    };
    axis(u, 1, x);
    axis(w, size_t(stride), z);
}

// Pieces are larger, not fewer in litres, when the budget is short: 1, 2 or 3 cells.
int WaterSurface::Data::sheetStride(float quality) const {
    const float full = float(drops.size()) / float(std::max(1, dropRoom(quality)));
    return std::min(4, (quality > 0.7f ? 1 : quality > 0.35f ? 2 : 3) + (full > 0.75f ? 2 : full > 0.45f ? 1 : 0));
}
int WaterSurface::Data::dropRoom(float quality) const {
    return std::max(std::min(desc.maxDrops, 64), int(float(desc.maxDrops) * (0.12f + 0.88f * clampf(quality, 0, 1))));
}

// One piece out of cell (i, j). Its water and its momentum come from there.
bool WaterSurface::Data::throwPiece(int i, int j, const SprayDrop& piece, double wanted, bool clear) {
    if (int(drops.size()) >= desc.maxDrops || i < 0 || j < 0 || i >= nx || j >= nz) return false;
    const size_t c = at(i, j);
    if (h[c] <= 0) return false;
    const int32_t units = int32_t(std::min(wanted, double(h[c] / 4)));
    if (units <= 0 || double(units) < 0.1 * wanted) return false;
    const float ux = 0.5f * (u[c] + u[c - 1]), wz = 0.5f * (w[c] + w[c - size_t(stride)]);
    h[c] -= units;
    shove(c, -double(units), piece.velocity.x - ux, piece.velocity.z - wz);
    wakeTile(i, j);
    SprayDrop d = piece;
    d.units = units;
    d.radius = det::cbrt(float(double(units) * unitVolume() * 0.2387324146));
    if (!foam.empty() && !clear) { d.air = minf(1, d.air + foam[c]); d.torn = minf(0.9f, d.torn + 0.7f * foam[c]); }   // water full of bubbles makes no film
    d.torn = minf(0.9f, d.torn + 0.35f * noise01(steps * 131 + 7, uint64_t(drops.size())));   // frayed, not cut off at one time of flight
    d.along = (d.velocity - d.source) * d.span;
    d.position = moved(d.position, d.along * -2.0f);   // after its first step it stands where the edge is then: joined to it
    drops.push_back(d);
    return true;
}

WaterSurface::Data::Edge* WaterSurface::Data::edgeOf(int32_t body, const DVec3& at1, Vec3 v, float dt) {
    if (edges.capacity() < kEdges) edges.reserve(kEdges);
    Edge* found = nullptr;
    size_t kept = 0;
    for (size_t q = 0; q < edges.size(); ++q) if (edges[q].step + 1 >= steps || edges[q].step >= steps) edges[kept++] = edges[q];
    edges.resize(kept);
    for (Edge& e : edges) if (e.body == body && e.step < steps && lengthSq(between(e.at, at1) - e.v * dt) < 0.3f * 0.3f) { found = &e; break; }
    if (!found) {
        if (edges.size() >= kEdges) return nullptr;
        edges.emplace_back();
        found = &edges.back();
        found->body = body; found->v = v;
    }
    found->dv = v - found->v;
    if (lengthSq(found->dv) > 9) found->dv = {};
    found->at = at1; found->v = v; found->step = steps;
    found->ran = length(v) * dt;
    found->run += found->ran;
    if (found->run > 4096) found->run -= 4096;
    return found;
}

// ---- before the hulls
void WaterSurface::Data::hullSheets(const WaterParams& p, const World& world, float dt) {
    if (!(p.bowSpray > 0) || hulls.empty()) return;
    const World::Data& wd = world.data();
    const int step = sheetStride(p.quality);
    if (fronts.capacity() < kFronts) fronts.reserve(kFronts);
    for (const Floater& f : floaters) {
        if (!f.out.found || f.asleep || size_t(f.body) >= wd.bodies.size()) continue;
        const Body& body = wd.bodies[size_t(f.body)];
        if (!body.alive || body.awake < 0) continue;
        Vec3 rel = body.v - currentAt(body.x.x, body.x.z);
        rel.y = 0;
        if (lengthSq(rel) < kLeast * kLeast) continue;
        // what it loses to the water; a body moved by hand has no limit but the one of the jet
        const float power = body.type == BodyType::Dynamic ? maxf(0.0f, -dot(f.out.force - f.out.buoyancy, body.v)) : 1e30f;
        const float limit = p.bowSpray * power * dt;
        const Edge* moved1 = edgeOf(f.id, body.x, Vec3{body.v.x, 0, body.v.z}, dt);
        const Vec3 dv = moved1 ? moved1->dv : Vec3{};
        float sum = 0;
        fronts.clear();
        for (const HullCell& q : hulls) {
            if (q.body != f.id || fronts.size() >= kFronts) continue;
            // the way out of the hull, from the cells around
            float ox = 0, oz = 0;
            for (int e = -2; e <= 2; ++e) for (int a = -2; a <= 2; ++a) {
                const int x = q.i + a, z = q.j + e;
                if (x < 0 || z < 0 || x >= nx || z >= nz) continue;
                const int32_t k = hullAt[at(x, z)];
                if (k >= 0) { ox -= float(a) * hulls[size_t(k)].share; oz -= float(e) * hulls[size_t(k)].share; }
            }
            const float l = std::sqrt(ox * ox + oz * oz);
            if (l < 0.5f) continue;
            const Vec3 n{ox / l, 0, oz / l};
            const bool alongX = std::fabs(n.x) >= std::fabs(n.z);
            const int si = alongX ? (n.x > 0 ? 1 : -1) : 0, sj = alongX ? 0 : (n.z > 0 ? 1 : -1), ai = q.i + si, aj = q.j + sj;
            if (ai < 0 || aj < 0 || ai >= nx || aj >= nz || hullAt[at(ai, aj)] >= 0) continue;
            const size_t c = at(ai, aj);
            if (h[c] <= 0 || (((alongX ? q.j : q.i) + int(steps)) % step + step) % step) continue;
            const Vec3 water{0.5f * (u[c] + u[c - 1]), 0, 0.5f * (w[c] + w[c - size_t(stride)])}, seen1 = q.velocity - water;
            const float in = seen1.x * n.x + seen1.z * n.z;
            if (in < kLeast) continue;
            // the level: near the mean one, the hump of the displaced water is not what is seen
            const float level = f.level + clampf(surfaceUnits(c) + disp[c] - f.level, -0.1f, 0.1f), bed = float(b[c]) * kMetre;
            const float deep = level - maxf(q.bottom, bed);
            if (deep < 0.02f || q.top < level) continue;
            const float fr = in / std::sqrt(maxf(p.gravity, 0.1f) * deep), some = clampf(0.5f * (fr - 1), 0, 1);   // slow: it gives way as a wave
            if (some <= 0) continue;
            const float most = maxf(std::fabs(n.x), std::fabs(n.z)), width = dx * float(step) / most;
            const Vec3 side{-n.z, 0, n.x};
            const DVec3 edge{left() + (double(q.i) + 0.5) * double(dx) + double(float(si) * (q.share - 0.5f) * dx + n.x * 0.03f), 0, top() + (double(q.j) + 0.5) * double(dx) + double(float(sj) * (q.share - 0.5f) * dx + n.z * 0.03f)};
            Front o;
            o.i = ai; o.j = aj;
            o.through = {seen1.x, 0, seen1.z};
            SprayDrop& d = o.piece;
            const float s = float(edge.x - body.x.x) * side.x + float(edge.z - body.x.z) * side.z, t = float(steps & 0xFFFFF) * dt;
            const uint64_t seed = uint64_t(f.body) * 7919u + 11;
            const float thick = rough(seed, s * 3.1f + 100, t * 6), quick = rough(seed + 1, s * 2.6f + 100, t * 3);
            d.velocity = water;
            o.rise = quick;
            d.source = {q.velocity.x, 0, q.velocity.z};   // the edge is where the hull cuts the water, it does not fall with the hull
            d.span = 0.5f * dt;
            d.stretch = (n * dot(dv, n) + Vec3{0, 0.63f * dot(dv, n), 0}) * -0.5f;
            d.wide = side * (0.5f * width);
            d.position = {edge.x, desc.origin.y + double(level), edge.z};
            d.grain[0] = s; d.grain[1] = moved1 ? moved1->run : 0; d.grain[2] = moved1 ? 0.5f * moved1->ran : 0;
            d.torn = 0.3f * (1 - thick);
            d.air = 0.04f;
            o.volume = kJet * some * (0.35f + 1.3f * thick) * deep * width * in * dt;
            fronts.push_back(o);
        }
        // The nose is a wedge: it shoves the water aside and up and takes little of it along, so the car passes it and it
        // stands beside the doors. Along the way it keeps 0.38 (corners) .. 0.52 (middle) of the car's speed; the rest of what
        // Bernoulli allows, seen from the hull, goes aside and up, from flat to steep as the place on the nose changes.
        float half = 0.1f;
        for (const Front& o : fronts) half = maxf(half, std::fabs(o.piece.grain[0]));
        for (Front& o : fronts) {
            const float go = length(o.through);
            const Vec3 ahead = o.through * (1 / maxf(go, 0.01f)), aside{-ahead.z, 0, ahead.x};
            const Vec3 from = between(body.x, o.piece.position);
            const float far = clampf(dot(from, aside) / half, -1, 1), wide = std::fabs(far), keep = 0.52f - 0.14f * wide;
            const float rest = go * std::sqrt(0.94f - (1 - keep) * (1 - keep));   // |velocity - car| <= 0.97 go
            float up, out;
            det::sincos(0.55f + 0.85f * o.rise, up, out);
            float side = rest * out * (0.55f + 0.45f * wide);
            up *= rest;
            if (up > 5.5f) up = 5.5f + 0.3f * (up - 5.5f);         // fast noses do not throw it over the camera
            if (side > 6.0f) side = 6.0f + 0.3f * (side - 6.0f);
            Vec3& w1 = o.piece.velocity;
            w1 += ahead * (go * keep) + aside * (far < 0 ? -side : side) + Vec3{0, up, 0};
            // Before the flat middle of a blunt nose the water can only go ahead and be run over: hardly any there, most off
            // the corners, where it is out of the way at once.
            o.volume *= 0.15f + 2.0f * wide * wide * wide;
            o.piece.position = moved(o.piece.position, aside * ((far < 0 ? -0.05f : 0.05f) * wide));   // off the corner, not under it
            sum += 0.5f * p.density * o.volume * lengthSq(w1);
        }
        // Every piece reaches to the middle between it and the next ones of its row, and goes on doing so while they part.
        for (Front& o : fronts) {
            const Vec3 side = normalize(o.piece.wide);
            const float width = length(o.piece.wide) * 2;
            const Front* next[2] = {nullptr, nullptr};
            float best[2] = {1.9f * width, 1.9f * width};
            for (const Front& e : fronts) {
                if (&e == &o) continue;
                const Vec3 to = between(o.piece.position, e.piece.position);
                const float s = dot(to, side), far = length(Vec3{to.x, 0, to.z});
                const int k = s > 0;
                if (std::fabs(s) > 0.3f * far && far < best[k]) { best[k] = far; next[k] = &e; }
            }
            Vec3 wide, open;
            for (int k = 0; k < 2; ++k) {
                const float sign = k ? 0.25f : -0.25f;
                if (next[k]) { const Vec3 to = between(o.piece.position, next[k]->piece.position); wide += Vec3{to.x, 0, to.z} * sign; open += (next[k]->piece.velocity - o.piece.velocity) * sign; }
                else wide += side * (0.25f * width);
            }
            o.wide = wide; o.piece.open = open;
        }
        for (Front& o : fronts) o.piece.wide = o.wide;
        const float share = sum > limit ? limit / sum : 1.0f;
        for (const Front& o : fronts) throwPiece(o.i, o.j, o.piece, double(o.volume * share) / unitVolume());
    }
}

// ---- beside a wheel: `sink` deep in the water, `along` its speed through it. Returns nothing; power: W that it loses there.
void WaterSurface::Data::wheelSheets(const WaterParams& p, const DVec3& hub, Vec3 ahead, Vec3 side, float radius, float width, float sink, float level, float along, Vec3 v, float power, float dt) {
    const float go = std::fabs(along);
    if (go < kLeast) return;
    const float way = along < 0 ? -1.0f : 1.0f, chord = std::sqrt(maxf(0.0f, minf(sink, radius) * (2 * radius - minf(sink, radius))));
    const float some = clampf(0.5f * (go / std::sqrt(maxf(p.gravity, 0.1f) * sink) - 0.5f), 0, 1);
    // One surface from flat to steep: seen from ahead a filled fan, whose rows part as they fly. All of it leaves one place.
    const int step = sheetStride(p.quality), many = step == 1 ? 4 : step == 2 ? 3 : 2;
    Edge* before = edgeOf(-1, hub, v, dt);
    if (before && many != before->many) { before->many = many; for (Vec3& t : before->threw) t = {}; }
    if (before) {   // the water jumps up and down in the hole of a wheel, the root of its sheet does not: 0.5 m/s
        if (std::fabs(level - before->level) < 0.5f) level = before->level + clampf(level - before->level, -0.5f * dt, 0.5f * dt);
        before->level = level;
    }
    const float under = clampf((2 * radius - sink) * 3 / radius, 0.15f, 1);   // wholly under water it only stirs
    for (int e = -1; e <= 1; e += 2) {
        const float s1 = float(e), off = 0.5f * width + 0.02f;
        // under the body it would only hit the body
        int i, j;
        if (!cellOf(hub.x + double(side.x * s1 * (off + 1.5f * dx)), hub.z + double(side.z * s1 * (off + 1.5f * dx)), i, j)) continue;
        if (!hullAt.empty()) if (const int32_t k = hullAt[at(i, j)]; k >= 0 && hulls[size_t(k)].share > 0.5f) continue;
        const Vec3 from = ahead * (way * 0.6f * chord) + side * (s1 * off);
        const float t = float(steps & 0xFFFFF) * dt;
        const uint64_t seed = uint64_t(e + 1) * 31 + uint64_t(int64_t(radius * 1000)) + (ahead.x * v.x + ahead.z * v.z < 0 ? 5 : 0);
        for (int q = 0; q < many; ++q) {
            const float high = (float(q) + 0.5f) / float(many), turn = 1.05f / float(many);
            const float thick = rough(seed, high * 3, t * 3), quick = rough(seed + 1, high * 2, t * 2);
            float up, out;
            det::sincos(0.22f + 1.05f * high, up, out);
            SprayDrop d;
            // seen from the wheel: 0.5 back, 0.84 aside or up, 0.98 at most of the speed with which the water comes. Fast
            // cars give it a smaller part: their fan would be a wall.
            const float go1 = go * (0.70f + 0.14f * quick) * (1 - 0.08f * high) / (1 + go * (1 / 60.0f));
            d.velocity = Vec3{v.x, 0, v.z} * 0.5f + side * (s1 * go1 * out) + Vec3{0, go1 * up, 0};
            d.source = {v.x, 0, v.z};
            d.span = 0.5f * dt;
            bool alone = false;
            Vec3* last = before ? &before->threw[(e > 0 ? 4 : 0) + q] : nullptr;
            if (last) {   // as fast as the piece before it was thrown; a gap where that one is missing
                if (lengthSq(*last) > 0) d.stretch = (*last - d.velocity) * 0.5f; else alone = true;
            }
            const Vec3 apart = side * (-s1 * up) + Vec3{0, out, 0};
            d.wide = apart * 0.02f + ahead * (0.12f * chord);
            d.open = apart * (0.5f * turn * go1);
            d.position = {hub.x + double(from.x), desc.origin.y + double(level), hub.z + double(from.z)};
            d.grain[0] = high * 1.6f; d.grain[1] = before ? before->run : 0; d.grain[2] = before ? 0.5f * before->ran : 0;
            d.torn = alone ? 0.65f : 0.3f * (1 - minf(thick, 1));   // no sheet to be a part of: a splash
            d.air = 0.05f;
            float volume = minf(kPlough * some * under * (0.6f + 0.8f * thick) * width * sink * go * dt / float(2 * many),
                                      0.25f * power * dt / (0.5f * p.density * lengthSq(d.velocity) * float(2 * many)));
            // it thickens by a fifth a step at most: a piece much thinner than the next is braked more, and the sheet would come apart
            float& gave = before ? before->gave[(e > 0 ? 4 : 0) + q] : volume;
            if (before && last && lengthSq(*last) > 0) volume = minf(volume, 1.2f * gave);
            gave = volume;
            const bool thrown = cellOf(d.position.x, d.position.z, i, j) && throwPiece(i, j, d, double(volume) / unitVolume());
            if (last) *last = thrown ? d.velocity : Vec3{};
        }
    }
}

// ---- over a crest that broke: its water has left the grid already. The piece starts on the crest, goes as fast as the event
// says and a little up, which costs it speed forward; that momentum stays in the wave.
void WaterSurface::Data::crestSheets(const WaterParams& p) {
    const int step = sheetStride(p.quality);
    for (const CrestEvent& e : crests) {
        const float speed = length(e.velocity);
        int i, j;
        if (!cellOf(e.position.x, e.position.z, i, j)) { inflow -= e.units; continue; }
        const int many = std::max(1, 4 / step);
        if (!(speed > 0.5f) || int(drops.size()) + many > desc.maxDrops) { inflow -= e.units - giveSpread(i, j, e.units); continue; }
        const Vec3 dir = e.velocity * (1 / speed), side{-dir.z, 0, dir.x};
        int64_t rest1 = e.units;
        for (int q = 0; q < many; ++q) {
            const float s = ((float(q) + 0.5f) / float(many) - 0.5f) * e.width;
            const DVec3 from{e.position.x + double(side.x * s), e.position.y, e.position.z + double(side.z * s)};
            const float s0 = float(from.x - desc.origin.x) * side.x + float(from.z - desc.origin.z) * side.z;
            const float quick = rough(77, s0 * 3.7f + 1000, float(steps & 0xFFFFF) * (1 / 9.0f)), up = 0.15f + 0.25f * quick;
            SprayDrop d;
            d.units = int32_t(q + 1 < many ? e.units / many : rest1);
            rest1 -= d.units;
            if (d.units <= 0) continue;
            d.radius = det::cbrt(float(double(d.units) * unitVolume() * 0.2387324146));
            d.velocity = dir * (speed * std::sqrt(1 - up * up)) + Vec3{0, speed * up, 0};
            shove(at(i, j), double(d.units), e.velocity.x - d.velocity.x, e.velocity.z - d.velocity.z);
            d.source = dir * (0.35f * speed);     // the crest runs on behind it
            d.span = 1 / 60.0f;
            d.wide = side * (0.55f * e.width / float(many));
            d.position = from;     // on the crest and no higher
            d.grain[0] = s0; d.grain[1] = float(double(steps % 4096) / 15); d.grain[2] = 1 / 30.0f;   // as at 4 m/s
            d.air = foam.empty() ? 0.15f : minf(1, 0.15f + foam[at(i, j)]);
            if (!foam.empty()) d.torn = minf(0.9f, 0.8f * foam[at(i, j)] + 0.3f * noise01(steps * 131 + 9, uint64_t(drops.size())));
            d.along = (d.velocity - d.source) * d.span;
            d.position = moved(d.position, d.along * -2.0f);
            drops.push_back(d);
        }
    }
    crests.clear();
}

// ---- the crown around a body that falls in, a row of its sheet every step while the body goes in.
// How fast it leaves: the edge of the splash of a disc of radius R runs as (t V / R)^(2/3), so what follows it is slower as
// the -1/3 power (measured and derived in Peters, van der Meer and Gordillo 2013, arxiv.org/abs/1211.6641; they see 1.6 V in the
// first moment, and no drops below a Weber number of 140, about 0.7 m/s here). kCrown, of the impact, is tuned: a crate from 5 m
// throws the tips of its crown up to 2 m.
namespace { constexpr float kCrown = 0.66f; }
void WaterSurface::Data::crownRow(const SplashEvent& e, const World* world, float dt) {
    // Around what goes in: the outline of the body from above, if it is one simple shape, but no larger than what hit the water.
    constexpr int kSides = 16;
    float far[kSides], cs[kSides], sn[kSides], mean = 0;
    for (int k = 0; k < kSides; ++k) { far[k] = 0.565f * e.size; det::sincos(6.2831853f * float(k) / float(kSides), sn[k], cs[k]); }
    DVec3 mid = e.position;
    Vec3 goes;
    if (world && world->alive(e.body)) {
        const World::Data& wd = world->data();
        const Body& b = wd.bodies[size_t(slotOf(e.body))];
        if (b.shape >= 0 && wd.shapes[size_t(b.shape)].next < 0 && !wd.shapes[size_t(b.shape)].concave() && wd.shapes[size_t(b.shape)].c.type != ShapeType::Plane) {
            const Shape& s = wd.shapes[size_t(b.shape)];
            const Quat turned = b.q * s.local.q;
            const Vec3 off = rotate(b.q, s.local.p);
            float hit[kSides];
            for (int k = 0; k < kSides; ++k) { const Vec3 way{cs[k], 0, sn[k]}; hit[k] = dot(rotate(turned, support(s.c, invRotate(turned, way))), way); mean += hit[k] * (1.0f / float(kSides)); }
            const float share = minf(1.0f, 0.62f * e.size / maxf(mean, 0.01f));
            for (int k = 0; k < kSides; ++k) far[k] = hit[k] * share;
            if (share > 0.8f) mid = {b.x.x + double(off.x), mid.y, b.x.z + double(off.z)};
            goes = {b.v.x, 0, b.v.z};
        }
    }
    const float rows = float(e.rows), s1 = (float(e.age) + 0.5f) / rows;
    const uint64_t seed = uint64_t(int64_t(e.position.x * 64)) * 7919u + uint64_t(int64_t(e.position.z * 64)) * 104729u + uint64_t(int64_t(e.speed * 256));
    const float circle = 6.2831853f * 0.565f * e.size;
    // Along the edge the water is thick or thin, and what is quick there stays quick: so the rim runs out into fingers.
    const auto speedAt = [&](float turn, float when, float& up, float& out) {
        const float slows = (1 - 0.45f * when * when * when) / det::cbrt(1 + 5 * when), s = turn * circle;   // the last of it hardly rises: the root stays on the water
        const float broad = rough(seed, s * 3.0f, 0), fine = rough(seed + 1, s * 9.0f, 0);
        const float finger = 0.62f + 0.35f * broad + 0.35f * fine * fine;
        up = kCrown * e.speed * slows * finger;
        out = (0.44f - 0.22f * when) * e.speed * slows * (0.8f + 0.4f * rough(seed + 2, s * 2.0f, 0));
    };
    for (int q = 0; q < e.around; ++q) {
        const float turn = (float(q) + 0.5f) / float(e.around);
        float s, c, up, out, up0 = 0, out0 = 0, upA, outA, upB, outB;
        det::sincos(6.2831853f * turn, s, c);
        float ring = 1e9f;   // the nearest of the lines that bound it
        for (int k = 0; k < kSides; ++k) { const float a = c * cs[k] + s * sn[k]; if (a > 0.5f) ring = minf(ring, far[k] / a); }
        ring += 0.02f;
        speedAt(turn, s1, up, out);
        if (e.age > 0) speedAt(turn, s1 - 1 / rows, up0, out0);
        const float step = 0.5f / float(e.around);
        speedAt(turn - step, s1, upA, outA); speedAt(turn + step, s1, upB, outB);
        const Vec3 away{c, 0, s}, side{-s, 0, c};
        SprayDrop d;
        d.velocity = away * out + Vec3{0, up, 0} + goes * 0.5f;
        d.source = goes;
        d.span = 0.5f * dt;
        if (e.age > 0) d.stretch = (away * (out0 - out) + Vec3{0, up0 - up, 0}) * 0.5f;
        d.wide = side * (3.1415927f * ring / float(e.around));
        d.open = side * (3.1415927f * out / float(e.around)) + (away * (outB - outA) + Vec3{0, upB - upA, 0}) * 0.5f;
        d.position = {mid.x + double(c * ring), desc.origin.y + double(e.level) + 0.01, mid.z + double(s * ring)};
        d.grain[0] = turn * circle; d.grain[1] = float(e.age) * dt * e.speed; d.grain[2] = 0.5f * dt * e.speed;
        d.torn = e.age == 0 ? 0.45f : e.age == 1 ? 0.12f : 0.0f;   // the rim gathers and drips
        d.air = 0.02f;
        const float thick = 0.6f + 0.8f * rough(seed + 4, turn * circle * 4, float(e.age) * 0.5f);
        const float volume = e.crown * (0.5f + s1) * thick / (rows * float(e.around));   // thin above, thick at the root
        int i, j;
        if (cellOf(d.position.x, d.position.z, i, j)) throwPiece(i, j, d, double(volume) / unitVolume(), true);
    }
}

// The same at once, out of a blast or a shot: threads and drops from all heights of a crown.
void WaterSurface::Data::crownBurst(const WaterParams& p, const SplashEvent& e, int64_t units, uint64_t seed) {
    const float ring = 0.55f * e.size;
    int many = std::min(3 * std::clamp(int(6.2831853f * ring / (dx * float(sheetStride(p.quality)))), 6, 48), 96);
    many = std::min(many, desc.maxDrops - int(drops.size()));
    int i, j;
    if (many < 3) { if (cellOf(e.position.x, e.position.z, i, j)) inflow -= units - give(i, j, units); else inflow -= units; return; }
    const float height = clampf(0.25f * e.size, 0.03f, 0.3f), up = 0.55f * e.speed, out = 0.22f * e.speed;
    int64_t rest1 = units;
    for (int q = 0; q < many; ++q) {
        const float turn = float(q) * 0.381966f - std::floor(float(q) * 0.381966f), thick = 0.35f + 1.3f * noise01(seed, uint64_t(q) * 2), quick = noise01(seed, uint64_t(q) * 2 + 1);
        float s, c;
        det::sincos(6.2831853f * turn, s, c);
        SprayDrop d;
        const int64_t part = q + 1 < many ? std::min(rest1, int64_t(double(units) * double(thick) / double(many))) : rest1;
        rest1 -= part;
        d.units = int32_t(std::min<int64_t>(part, 2000000000));
        if (part > d.units) inflow -= part - d.units;
        if (d.units <= 0) continue;
        d.radius = det::cbrt(float(double(d.units) * unitVolume() * 0.2387324146));
        const float wide = 0.4f + 1.5f * rough(seed + 3, turn * 9, 0);   // ragged: they do not land on one circle
        const float high = 0.15f + 0.95f * quick * std::sqrt(quick);     // most of it stays low
        d.velocity = Vec3{c * out * (0.5f + 0.9f * wide), up * high, s * out * (0.5f + 0.9f * wide)};
        d.position = moved(e.position, Vec3{c * ring, 0.02f + height * high, s * ring});
        d.fine = clampf(0.016f / e.speed, 0.001f, 0.004f) * (0.7f + 0.6f * thick);
        d.spread = clampf(1.5f * ring / float(many) * 3, 0.05f, 0.16f); d.loose = 0.07f * e.speed; d.air = 0.4f;
        drops.push_back(d);
    }
}

// Water thrown up at once out of a place: a crown and a column, with `energy` J to spend (they take under half of it) and
// `lean` m/s along the water on top. Returns the units thrown.
// Tuned to pictures of small charges: 7 m/s in the ring, up to 14 in the middle; a third of the water makes the column.
int64_t WaterSurface::Data::burst(const WaterParams& p, const DVec3& at, float level, float radius, float energy, Vec3 lean) {
    if (int(drops.size()) >= desc.maxDrops) return 0;
    const float volume = minf(energy / (0.5f * maxf(p.density, 1.0f) * 100), 0.4f * radius * radius * radius);   // 10 m/s in the mean, at most
    const int64_t got = takeAround(at.x, at.z, radius, int64_t(double(volume) / unitVolume()));
    const uint64_t seed = steps * 1000003u + uint64_t(int64_t(at.x * 64)) * 7919u + uint64_t(int64_t(at.z * 64)) * 104729u;
    const size_t first = drops.size();
    int64_t column = got / 3;
    SplashEvent e;
    e.position = {at.x, desc.origin.y + double(level), at.z}; e.size = 1.1f * radius; e.speed = 12;
    if (got > column) crownBurst(p, e, got - column, seed);
    const int many = std::min(int(10 + 50 * clampf(p.quality, 0, 1)), desc.maxDrops - int(drops.size()));
    for (int q = 0; q < many && column > 0; ++q) {
        const float r1 = noise01(seed + 7, uint64_t(q) * 4), r2 = noise01(seed + 7, uint64_t(q) * 4 + 1), r3 = noise01(seed + 7, uint64_t(q) * 4 + 2), r4 = noise01(seed + 7, uint64_t(q) * 4 + 3);
        SprayDrop s;
        s.units = int32_t(std::min<int64_t>(q + 1 < many ? int64_t(double(column) * double(0.4f + 1.2f * r4) / double(many - q)) : column, std::min<int64_t>(column, 2000000000)));
        if (s.units <= 0) continue;
        column -= s.units;
        s.radius = det::cbrt(float(double(s.units) * unitVolume() * 0.2387324146));
        float sn, cs;
        det::sincos(6.2831853f * r1, sn, cs);
        const float out = 0.35f * radius * r2, up = 4 + 10 * r3 * (1 - 0.5f * r2);
        s.position = moved(e.position, Vec3{cs * out, 0.05f + s.radius, sn * out});
        s.velocity = Vec3{cs * 1.8f * r2, up, sn * 1.8f * r2};
        s.fine = 0.0015f + 0.003f * r4; s.spread = 0.10f; s.loose = 0.9f; s.air = 0.6f;
        drops.push_back(s);
    }
    for (size_t k = first; k < drops.size(); ++k) { drops[k].velocity += lean; if (drops[k].span > 0) drops[k].source = lean; }
    int i, j;
    if (column > 0 && cellOf(at.x, at.z, i, j)) inflow -= column - give(i, j, column);
    return got;
}

float WaterSurface::blast(const DVec3& at, float radius, float energy) {
    Data& d = *d_;
    float y;
    if (!(radius > 0 && radius < 100 && energy > 0 && energy < 1e9f) || !std::isfinite(at.x) || !std::isfinite(at.y) || !std::isfinite(at.z) || !d.levelAt(at.x, at.z, y)) return 0;
    if (!params.livingSpray || !params.splashes || std::fabs(at.y - d.desc.origin.y - double(y)) > double(radius)) return 0;
    return float(double(d.burst(params, at, y, radius, energy, {})) * d.unitVolume());
}

}  // namespace d3::phys::dim3
