// D3 Physics 3D: soft things against each other.
//
// Once per step: which vertices come near which triangles (both ways), which vertices of a surface
// come near which pieces of a rope, which pieces of two ropes come near each other. Every sub-step:
// push them apart by equal and opposite impulses, with friction. The side a point was on at the
// beginning of the step stays the right one through the step, so nothing slips through in between.
#include <algorithm>
#include <cmath>

#include "soft_impl.h"

namespace d3::phys::dim3::soft {

using namespace simd;

namespace {

struct Room {                      // what the search for one pair works with
    Object& own;                   // owns the memory; its origin is the one everything is relative to
    const Object *points, *solid;  // whose vertices (pieces), against whose surface (pieces)
    int32_t pointsAt, solidAt;     // where they are in the list of objects
    Vec3 fromPoints, fromSolid;    // their origins
    Aabb boxOfPoints, boxOfSolid;  // where they can get to during the step
    float reach, margin, dt, mu;   // m, m, s
};

// Piece i of a rope lies between its points i and i + 1; triDead[i]: it has snapped, there is nothing.
bool isRope(const Object& o) { return o.kind == SoftKind::Rope; }

// Nearest places of the pieces p, p + d1 and a, a + d2.
void nearest(Vec3 p, Vec3 d1, Vec3 a, Vec3 d2, float& s, float& u) {
    const Vec3 g = p - a;
    const float A = maxf(lengthSq(d1), 1e-20f), E = maxf(lengthSq(d2), 1e-20f), f = dot(d2, g), C = dot(d1, g), B = dot(d1, d2), den = A * E - B * B;
    s = den > 1e-6f * A * E ? clampf((B * f - C * E) / den, 0, 1) : 0.5f;
    u = clampf((B * s + f) / E, 0, 1);
    s = clampf((B * u - C) / A, 0, 1);
    u = clampf((B * s + f) / E, 0, 1);
}

// Which side of a sheet something is on is told by the normals of the sheet, which turn with it: a trough
// closes around a rope and the rope is still above it. 0: along the sheet, beside its rim.
int sideOf(Vec3 n, Vec3 normal) { const float d = dot(n, normal); return d > 0.3f ? 1 : (d < -0.3f ? -1 : 0); }

// A rope lies on one side of a sheet. Where a point of it was thrown through, its neighbours know better:
// Object::sides, by vertex of the rope, zero where nothing is known.
void agree(const Room& r) {
    Object& o = r.own;
    const int n = r.points->n;
    o.known.assign(size_t(n), 0);
    o.sides.assign(size_t(n), 0);
    for (size_t q = 0; q < o.heldOver; ++q) {
        const Meeting& m = o.meetings[q];
        if (m.near && !m.line && m.points == r.pointsAt && m.solid == r.solidAt) o.known[size_t(m.i[0])] = m.face;
    }
    for (int i = 0; i < n; ++i) {
        const int own = o.known[size_t(i)];
        if (own == 0) continue;
        int votes = 0;
        for (int k = std::max(0, i - 3); k <= std::min(n - 1, i + 3); ++k) votes += own * o.known[size_t(k)];
        o.sides[size_t(i)] = int8_t(votes < 0 ? -own : own);
    }
}

// Vertices of r.points against the surface of r.solid; or, pieces: those of a rope against those of another
// rope or against the edges of the surface.
void lookAround(const Room& r, bool pieces) {
    Object& o = r.own;
    const Object &P = *r.points, &T = *r.solid;
    const bool line = isRope(T);
    const float half = pieces ? 0.75f * P.cell : 0.0f;     // the middle of a piece stands for it
    // ---- the points in question, and how fast they come
    o.cellItem.clear();
    const int count = pieces ? P.n - 1 : (P.surface > 0 ? P.surface : P.n);
    const auto place = [&](int i) { return pieces ? (at(P, i) + at(P, i + 1)) * 0.5f + r.fromPoints : at(P, i) + r.fromPoints; };
    const auto speedOf = [&](int i) { return pieces ? (speed(P, i) + speed(P, i + 1)) * 0.5f : speed(P, i); };
    const Aabb box = grown(r.boxOfSolid, half + P.way);   // where a point must be to get there
    {
        const V3x4 lo = splat3(box.lo.x - r.fromPoints.x, box.lo.y - r.fromPoints.y, box.lo.z - r.fromPoints.z), hi = splat3(box.hi.x - r.fromPoints.x, box.hi.y - r.fromPoints.y, box.hi.z - r.fromPoints.z);
        for (int i = 0; i < count; i += 4) {
            const V3x4 x{load(&P.x[size_t(i)]), load(&P.y[size_t(i)]), load(&P.z[size_t(i)])};
            const int in = bits((x.x >= lo.x) & (x.x <= hi.x) & (x.y >= lo.y) & (x.y <= hi.y) & (x.z >= lo.z) & (x.z <= hi.z));
            if (in) for (int l = 0; l < 4 && i + l < count; ++l) if (((in >> l) & 1) && !(pieces && P.triDead[size_t(i + l)])) o.cellItem.push_back(i + l);
        }
    }
    if (o.cellItem.empty()) return;
    // ---- the triangles in question: those with a vertex in the box or just beside it
    const size_t per = line ? 2 : 3;
    const int faces = int(T.shown.size() / per);
    const Aabb wide = grown(r.boxOfPoints, 1.6f * T.cell + T.way);
    o.inside.assign(size_t(T.n), 0);
    Vec3 mean;
    for (int32_t i : o.cellItem) mean += speedOf(i);
    mean = mean * (1.0f / float(o.cellItem.size()));
    float fast = 0;
    bool any = false;
    for (int i = 0; i < T.n; ++i) {
        const Vec3 x = at(T, i) + r.fromSolid;
        if (x.x < wide.lo.x || x.x > wide.hi.x || x.y < wide.lo.y || x.y > wide.hi.y || x.z < wide.lo.z || x.z > wide.hi.z) continue;
        o.inside[size_t(i)] = 1;
        any = true;
    }
    if (!any) return;
    Vec3 lo{1e30f, 1e30f, 1e30f}, hi = -lo;
    for (int32_t i : o.cellItem) { const Vec3 x = place(i); lo = vmin(lo, x); hi = vmax(hi, x); fast = maxf(fast, lengthSq(speedOf(i) - mean)); }
    const float around = r.reach + r.margin + half + std::sqrt(fast) * r.dt;  // of a triangle that moves like the points do on average
    if (!finite(lo) || !finite(hi) || !finite(hi - lo) || !finite(Vec3{around, 0, 0})) return;
    // ---- the points in a grid, cell after cell along x
    const size_t n = o.cellItem.size();
    float size = maxf(T.cell, around);
    int cx, cy, cz;
    for (;; size *= 1.3f) {
        const Vec3 many = (hi - lo) * (1.0f / size);
        if (!(many.x < 2e6f && many.y < 2e6f && many.z < 2e6f)) continue;
        cx = int(many.x) + 1; cy = int(many.y) + 1; cz = int(many.z) + 1;
        if (double(cx) * cy * cz <= 2.0 * double(n) + 64) break;
    }
    const float k = 1.0f / size;
    const auto cellOf = [&](float v, float from, int most) { return cellAt((v - from) * k, most); };
    const size_t cells = size_t(cx) * size_t(cy) * size_t(cz), stride = (n + 7) & ~size_t(3);
    o.cellStart.assign(cells + 2, 0);
    o.cellKey.resize(n);
    o.sorted.resize(stride * 3);
    o.order.resize(n);
    for (size_t q = 0; q < n; ++q) {
        const Vec3 x = place(o.cellItem[q]);
        o.cellKey[q] = uint32_t(cellOf(x.x, lo.x, cx) + cx * (cellOf(x.y, lo.y, cy) + cy * cellOf(x.z, lo.z, cz)));
        ++o.cellStart[o.cellKey[q] + 2];
    }
    for (size_t c = 0; c < cells; ++c) o.cellStart[c + 2] += o.cellStart[c + 1];
    float *X = o.sorted.data(), *Y = X + stride, *Z = Y + stride;
    for (size_t q = 0; q < n; ++q) {
        const size_t to = size_t(o.cellStart[o.cellKey[q] + 1]++);
        const Vec3 x = place(o.cellItem[q]);
        o.order[to] = o.cellItem[q];
        X[to] = x.x; Y[to] = x.y; Z[to] = x.z;
    }
    // which way out it was for those that touched, or nearly, when they looked around before
    o.known.assign(size_t(P.n), -1);
    for (size_t q = 0; q < o.meetings.size() && q < o.heldOver; ++q) {
        Meeting& m = o.meetings[q];
        if (!m.near || m.line != pieces || m.points != r.pointsAt || m.solid != r.solidAt) continue;
        m.next = o.known[size_t(m.i[0])];
        o.known[size_t(m.i[0])] = int32_t(q);
    }
    if (pieces) o.latest.assign(size_t(P.n), -1);
    o.nearest.assign(stride, 1e15f);
    o.best.resize(n);
    // ---- every triangle against the points around it; every point keeps the first one it meets
    const bool closed = T.kind == SoftKind::Body;           // it has an inside, and its triangles look out of it
    const float inner = r.reach + 0.5f * T.cell;
    // a piece of a rope against a piece or an edge from corner f to corner g; more: another piece goes on at its end
    const auto alongside = [&](Meeting m, int f, int g, Vec3 a, Vec3 b, bool more) {
        const int i = m.i[0], from = m.j[f], to = m.j[g];
        const Vec3 p = at(P, i) + r.fromPoints, d1 = at(P, i + 1) + r.fromPoints - p, d2 = b - a;
        float s, u;
        nearest(p, d1, a, d2, s, u);
        if ((s >= 1 && i + 2 < P.n && !P.triDead[size_t(i) + 1]) || (u >= 1 && more)) return;  // one per joint
        const Vec3 go = (speed(P, i) * (1 - s) + speed(P, i + 1) * s - speed(T, from) * (1 - u) - speed(T, to) * u) * r.dt;
        const Vec3 away = p + d1 * s - a - d2 * u;
        float dist = length(away);
        if (dist - r.reach > r.margin && dist - r.reach > r.margin + length(go)) return;
        Vec3 dir = dist > 1e-9f ? away * (1.0f / dist) : Vec3{0, 1, 0}, out;
        const bool sheet = !line && !closed;
        if (sheet) out = (Vec3{T.nx[size_t(from)], T.ny[size_t(from)], T.nz[size_t(from)]} * (1 - u) + Vec3{T.nx[size_t(to)], T.ny[size_t(to)], T.nz[size_t(to)]} * u) * float(o.sides[size_t(i)] + o.sides[size_t(i + 1)]);
        if (closed) out = Vec3{T.nx[size_t(from)], T.ny[size_t(from)], T.nz[size_t(from)]} + Vec3{T.nx[size_t(to)], T.ny[size_t(to)], T.nz[size_t(to)]};
        // Two sides of a loop pull in opposite ways: only what is known of these two. Around an end it may have gone.
        else if (lengthSq(out) < 0.25f && s > 0 && s < 1 && u > 0 && u < 1) for (int32_t q = o.known[size_t(i)]; q >= 0; q = o.meetings[size_t(q)].next) {
            const Meeting& was = o.meetings[size_t(q)];
            if ((was.j[0] == from && was.j[1] == to) || (was.j[0] == to && was.j[1] == from)) out = was.n;
        }
        if (dot(dir, out) < -0.3f * length(out) && dist < inner) { dir = -dir; dist = -dist; }
        const float gap = dist - r.reach, close = -dot(dir, go);
        if (gap > r.margin + maxf(0, close)) return;
        // an edge between two triangles comes twice
        for (int32_t q = o.latest[size_t(i)]; q >= 0; q = o.meetings[size_t(q)].next) if (o.meetings[size_t(q)].j[0] == to && o.meetings[size_t(q)].j[1] == from) return;
        m.j[0] = from; m.j[1] = m.j[2] = to;
        m.u = s; m.w[0] = 1 - u; m.w[1] = u; m.w[2] = 0;
        m.n = dir; m.side = 0; m.close = close;
        m.slack = maxf(0, -gap);
        m.next = o.latest[size_t(i)];
        o.latest[size_t(i)] = int32_t(o.meetings.size());
        o.meetings.push_back(m);
    };
    for (int t = 0; t < faces; ++t) {
        const int j[3] = {int(T.shown[size_t(t) * per]), int(T.shown[size_t(t) * per + 1]), int(T.shown[size_t(t) * per + per - 1])};
        if (!(o.inside[size_t(j[0])] | o.inside[size_t(j[1])] | o.inside[size_t(j[2])])) continue;
        const Vec3 a = at(T, j[0]) + r.fromSolid, b = at(T, j[1]) + r.fromSolid, c = at(T, j[2]) + r.fromSolid;
        const Vec3 a1 = a + (speed(T, j[0]) - mean) * r.dt, b1 = b + (speed(T, j[1]) - mean) * r.dt, c1 = c + (speed(T, j[2]) - mean) * r.dt;
        const Vec3 low = vmin(vmin(a, vmin(b, c)), vmin(a1, vmin(b1, c1))) - Vec3{around, around, around}, high = vmax(vmax(a, vmax(b, c)), vmax(a1, vmax(b1, c1))) + Vec3{around, around, around};
        if (high.x < lo.x || low.x > hi.x || high.y < lo.y || low.y > hi.y || high.z < lo.z || low.z > hi.z) continue;
        Vec3 nn = cross(b - a, c - a);
        const float len2 = lengthSq(nn);
        if (!pieces && !(len2 > 1e-20f)) continue;
        if (!finite(low) || !finite(high)) continue;
        const float inv = pieces ? 0.0f : 1.0f / std::sqrt(len2);
        nn = nn * inv;
        const Vec3 vt = line ? (speed(T, j[0]) + speed(T, j[1])) * 0.5f : (speed(T, j[0]) + speed(T, j[1]) + speed(T, j[2])) * (1.0f / 3);
        const int x0 = cellOf(low.x, lo.x, cx), x1 = cellOf(high.x, lo.x, cx), y0 = cellOf(low.y, lo.y, cy), y1 = cellOf(high.y, lo.y, cy), z0 = cellOf(low.z, lo.z, cz), z1 = cellOf(high.z, lo.z, cz);
        const V3x4 L = splat3(low.x, low.y, low.z), H = splat3(high.x, high.y, high.z);
        const float most = maxf(around + length(vt - mean) * r.dt, inner);  // inner: from behind
        // For four points at once: how far they are from the plane, and beyond which edge.
        V3x4 up, side[3];
        F4 level = zero(), rim[3] = {level, level, level};
        if (!pieces) {
            up = splat3(nn.x, nn.y, nn.z); level = splat(dot(nn, a));
            const Vec3 corner[3] = {a, b, c};
            for (int e = 0; e < 3; ++e) {
                const Vec3 along = corner[(e + 1) % 3] - corner[e], in = cross(along, nn) * (1.0f / maxf(length(along), 1e-20f));
                side[e] = splat3(in.x, in.y, in.z);
                rim[e] = splat(dot(in, corner[e]));
            }
        }
        for (int z = z0; z <= z1; ++z) for (int y = y0; y <= y1; ++y) {
            const size_t row = size_t(cx) * (size_t(y) + size_t(cy) * size_t(z));
            const int from = o.cellStart[row + size_t(x0)], to = o.cellStart[row + size_t(x1) + 1];
            for (int q = from; q < to; q += 4) {
                const F4 px = loadu(X + q), py = loadu(Y + q), pz = loadu(Z + q);
                int in = bits((px >= L.x) & (px <= H.x) & (py >= L.y) & (py <= H.y) & (pz >= L.z) & (pz <= H.z));
                if (!in) continue;
                if (q + 4 > to) in &= (1 << (to - q)) - 1;
                if (!pieces) {  // what follows finds nothing nearer than this
                    const V3x4 x{px, py, pz};
                    const F4 h = dot(up, x) - level, out = max(zero(), max(dot(side[0], x) - rim[0], max(dot(side[1], x) - rim[1], dot(side[2], x) - rim[2])));
                    const F4 far = min(loadu(&o.nearest[size_t(q)]), splat(most)) * splat(1.0001f);
                    in &= bits(h * h + out * out <= far * far);
                }
                for (int l = 0; l < 4; ++l) {
                    if (!((in >> l) & 1)) continue;
                    const size_t me = size_t(q + l);
                    const int i = o.order[me];
                    const Vec3 v = (speedOf(i) - vt) * r.dt;   // relative motion during the step
                    Meeting m;
                    m.points = r.pointsAt; m.solid = r.solidAt;
                    m.i[0] = i; m.i[1] = pieces ? i + 1 : i;
                    for (int e = 0; e < 3; ++e) m.j[e] = j[e];
                    m.reach = r.reach; m.mu = r.mu;
                    m.line = pieces;
                    if (pieces) {
                        if (line) alongside(m, 0, 1, a, b, t + 1 < faces && int(T.shown[size_t(t) * 2 + 2]) == j[1]);
                        else { alongside(m, 0, 1, a, b, false); alongside(m, 1, 2, b, c, false); alongside(m, 2, 0, c, a, false); }
                        continue;
                    }
                    // what lies against a solid is outside of it; else what was known
                    const int was = P.kind == SoftKind::Body ? sideOf({-P.nx[size_t(i)], -P.ny[size_t(i)], -P.nz[size_t(i)]}, nn) : (isRope(P) ? o.sides[size_t(i)] : o.known[size_t(i)] >= 0 ? o.meetings[size_t(o.known[size_t(i)])].face : 0);
                    float key;
                    {
                        const Vec3 p{X[me], Y[me], Z[me]};
                        const float h = dot(nn, p - a);
                        const float side = closed || (was != 0 && std::fabs(h) < inner ? was > 0 : h >= 0) ? 1.0f : -1.0f, gap = side * h - r.reach, close = -side * dot(nn, v);
                        if (gap > r.margin + maxf(0, close) || side * h < -inner) continue;
                        const float when = gap > 0 && close > 1e-9f ? minf(gap / close, 1) : 0.0f;  // where it reaches the surface
                        const Vec3 at1 = p + v * when;
                        const bool above = closest(at1, a, b, c, nn, inv, m.w);
                        const Vec3 away = at1 - a * m.w[0] - b * m.w[1] - c * m.w[2];
                        const float dist = length(away);
                        if (!above && (dist > r.reach + r.margin || side * h < 0)) continue;
                        m.u = 0;
                        m.close = close;
                        m.side = above ? int8_t(side) : int8_t(0);
                        m.n = above || !(dist > 1e-9f) ? nn * side : away * (1.0f / dist);
                        // straight beside an edge both sides look alike: it is still where it was
                        const int seen = above ? int(side) : sideOf(m.n, nn);
                        m.face = int8_t(seen != 0 ? seen : was);
                        m.slack = above ? maxf(0, -gap) : (when == 0 ? maxf(0, r.reach - dist) : 0.0f);
                        // a point just above an edge is outside, even if it is behind the other face there
                        key = when * length(v) + dist + (side * h < 0 ? 10 * inner : 0.0f);
                    }
                    if (key < o.nearest[me]) { o.nearest[me] = key; o.best[me] = m; }
                }
            }
        }
    }
    if (!pieces) for (size_t q = 0; q < n; ++q) if (o.nearest[q] < 1e14f) o.meetings.push_back(o.best[q]);
}

}  // namespace

// Boxes of torn or folded things are mostly empty.
bool reaches(const Object& a, const Object& b) {
    const Vec3 way = between(a.origin, b.origin);
    const Aabb box = grown({b.box.lo + way, b.box.hi + way}, 1.6f * maxf(a.cell, b.cell) + a.way);
    const V3x4 lo = splat3(box.lo.x, box.lo.y, box.lo.z), hi = splat3(box.hi.x, box.hi.y, box.hi.z);
    for (int i = 0; i < a.n; i += 4) {
        const V3x4 x{load(&a.x[size_t(i)]), load(&a.y[size_t(i)]), load(&a.z[size_t(i)])};
        const int in = bits((x.x >= lo.x) & (x.x <= hi.x) & (x.y >= lo.y) & (x.y <= hi.y) & (x.z >= lo.z) & (x.z <= hi.z));
        if (in & (a.n - i >= 4 ? 15 : (1 << (a.n - i)) - 1)) return true;
    }
    return false;
}

bool canMeet(const Object& a, const Object& b) {
    const auto fits = [](const Object& o) { return o.alive && o.def.collide && o.kind != SoftKind::Strands && !o.shown.empty(); };
    if (!fits(a) || !fits(b) || !passes(a.def.filter, b.def.filter)) return false;
    // tied to the same body: they meet there all the time
    for (const Pin& p : a.pins) if (p.body >= 0) for (const Pin& q : b.pins) if (p.body == q.body) return false;
    return true;
}

void findMeetings(Object& o, int self, const Step& s, float dt) {
    o.heldOver = o.meetings.size();
    o.hit = 0;
    for (const int32_t other : o.company) {
        const Object& b = (*s.objects)[size_t(other)];
        const Vec3 way = between(o.origin, b.origin);
        const Aabb there{b.box.lo + way, b.box.hi + way};
        Room r{o, &o, &b, self, other, {}, way, o.box, there, 0, 0, dt, 0};
        if (!overlap(o.box, there)) continue;
        const float d = o.def.thickness, e = b.def.thickness;
        r.reach = isRope(o) && isRope(b) ? d + e : maxf(d, e);  // the thickness of a rope is its radius
        r.margin = 0.25f * r.reach + length(s.gravity) * dt * dt + 0.002f;
        r.mu = std::sqrt(maxf(o.def.friction, 0) * maxf(b.def.friction, 0));
        const auto swap = [&] {
            std::swap(r.points, r.solid);
            std::swap(r.pointsAt, r.solidAt);
            std::swap(r.fromPoints, r.fromSolid);
            std::swap(r.boxOfPoints, r.boxOfSolid);
        };
        if (isRope(o) && isRope(b)) lookAround(r, true);
        else if (isRope(o) || isRope(b)) {
            if (isRope(b)) swap();
            agree(r);
            lookAround(r, false);
            lookAround(r, true);
        } else {
            lookAround(r, false);
            swap();
            lookAround(r, false);
        }
    }
    o.meetings.erase(o.meetings.begin(), o.meetings.begin() + std::ptrdiff_t(o.heldOver));
    for (const Meeting& m : o.meetings) o.hit = maxf(o.hit, m.close / m.reach);
}

// Only points are kept out of sheets, so a crumpled one can come to stick through another. Points beside each other
// are held on two sides of it then, although its rim is not near: they pull at the threads between them for ever.
bool tangledWith(Object& o, int self, const Step& s) {
    const std::vector<Object>& all = *s.objects;
    const auto atRim = [](const Object& t, int32_t v) {
        for (int32_t q = t.triStart[size_t(v)]; q < t.triStart[size_t(v) + 1]; ++q) {
            const size_t f = size_t(t.triList[size_t(q)]);
            if (t.triDead[f]) continue;
            const int32_t j[3] = {int32_t(t.tris[f * 3]), int32_t(t.tris[f * 3 + 1]), int32_t(t.tris[f * 3 + 2])};
            int32_t to[3];
            for (int k = 0; k < 3; ++k) if (j[k] != v && !beyond(t, j, k, to)) return true;
        }
        return false;
    };
    for (const int32_t other : o.company) for (int turn = 0; turn < 2; ++turn) {
        const int32_t a = turn ? other : self, b = turn ? self : other;
        const Object &P = all[size_t(a)], &T = all[size_t(b)];
        if (P.kind != SoftKind::Cloth || T.kind != SoftKind::Cloth) continue;
        int sides = 0;
        for (const Meeting& m : o.meetings) if (!m.line && m.points == a && m.solid == b) sides |= m.face > 0 ? 1 : (m.face < 0 ? 2 : 0);
        if (sides != 3) continue;
        o.known.assign(size_t(P.n), -1);
        for (size_t q = 0; q < o.meetings.size(); ++q) if (const Meeting& m = o.meetings[q]; !m.line && m.points == a && m.solid == b && m.face != 0) o.known[size_t(m.i[0])] = int32_t(q);
        for (size_t t = 0; t + 2 < P.shown.size(); t += 3) for (size_t k = 0; k < 3; ++k) {
            const int32_t u = o.known[P.shown[t + k]], v = o.known[P.shown[t + (k + 1) % 3]];
            if (u < 0 || v < 0) continue;
            const Meeting &x = o.meetings[size_t(u)], &y = o.meetings[size_t(v)];
            if (x.face * y.face > 0) continue;
            bool rim = false;
            for (int e = 0; e < 3 && !rim; ++e) rim = atRim(T, x.j[e]) || atRim(T, y.j[e]);
            if (!rim) return true;
        }
    }
    return false;
}

namespace {

// What does not take part in this step (it sleeps) is as firm as the world.
float inverse(const Object& o, int i) { return !o.active || o.held[size_t(i)] ? 0.0f : o.w[size_t(i)]; }

struct Facing {
    Object &P, &T;
    float wp[2];             // shares of the two ends
    Vec3 p[2], t[3], n;
    float a[2], b[3];        // what a unit of push does to each particle: share * inverse mass
    float wP = 0, wT = 0;    // inverse masses of the two places
    float depth = -1e30f;

    Facing(std::vector<Object>& all, Meeting& m, float raise)
        : P(all[size_t(m.points)]), T(all[size_t(m.solid)]), p{at(P, m.i[0]), at(P, m.i[1])}, t{at(T, m.j[0]), at(T, m.j[1]), at(T, m.j[2])}, n(m.n) {
        const Vec3 way = between(T.origin, P.origin);
        if (m.line) {  // they slide along each other
            nearest(p[0] + way, p[1] - p[0], t[0], t[1] - t[0], m.u, m.w[1]);
            m.w[0] = 1 - m.w[1];
        }
        wp[0] = 1 - m.u; wp[1] = m.u;
        for (int e = 0; e < 2; ++e) { a[e] = wp[e] * inverse(P, m.i[e]); wP += wp[e] * a[e]; }
        weigh(m);
        Vec3 away = way + p[0] * wp[0] + p[1] * wp[1] - t[0] * m.w[0] - t[1] * m.w[1] - t[2] * m.w[2];
        if (m.side != 0) {
            if (!lean(T, p[0] + way, m.j, float(m.side), m.reach, raise, m.slack, m.w, n)) return;
            for (int e = 0; e < 3; ++e) t[e] = at(T, m.j[e]);
            weigh(m);
            away = way + p[0] - t[0] * m.w[0] - t[1] * m.w[1] - t[2] * m.w[2];
        } else {
            const float l = length(away);
            if (dot(away, n) > 0.1f * l) n = away * (1.0f / l);
            m.n = n;
        }
        depth = m.reach - dot(n, away) - maxf(0, m.slack - raise);
    }
    void weigh(const Meeting& m) {
        wT = 0;
        for (int e = 0; e < 3; ++e) { b[e] = m.w[e] * inverse(T, m.j[e]); wT += m.w[e] * b[e]; }
    }
    void pushPoint(const Meeting& m, Vec3 v) {
        for (int e = 0; e < 2; ++e) if (a[e] > 0) setAt(P, m.i[e], at(P, m.i[e]) + v * a[e]);
    }
    void pushSolid(const Meeting& m, Vec3 v) {
        for (int e = 0; e < 3; ++e) if (b[e] > 0) setAt(T, m.j[e], at(T, m.j[e]) + v * b[e]);
    }
};

}  // namespace

// One after another; every second time backwards, so that no end of the list has the last word.
void solveMeetings(Object& o, const Step& s, float h, int sub, int since) {
    const float raise = s.params->pushout * h * float(since + 1);
    const size_t count = o.meetings.size();
    for (size_t k = 0; k < count; ++k) {
        Meeting& m = o.meetings[sub & 1 ? count - 1 - k : k];
        Facing c(*s.objects, m, raise);
        const float sum = c.wP + c.wT;
        if (!(sum > 0) || !(c.depth > -1e29f)) continue;
        m.near = c.depth > -m.reach;
        if (!(c.depth > 0)) continue;
        const auto feels = [](Object& q, int32_t other) { if (q.active && std::find(q.felt.begin(), q.felt.end(), other) == q.felt.end()) q.felt.push_back(other); };
        feels(c.P, m.solid);
        feels(c.T, m.points);
        const float load = c.depth / sum;                    // N*s*h
        o.jolt = maxf(o.jolt, load * maxf(maxf(c.a[0], c.a[1]), maxf(c.b[0], maxf(c.b[1], c.b[2]))) / m.reach);
        Vec3 slip;
        if (c.P.active) for (int e = 0; e < 2; ++e) slip += (c.p[e] - before(c.P, m.i[e])) * c.wp[e];
        if (c.T.active) for (int e = 0; e < 3; ++e) slip -= (c.t[e] - before(c.T, m.j[e])) * m.w[e];
        slip -= c.n * dot(slip, c.n);
        const float l = length(slip);
        Vec3 push = c.n * load;                              // on the point
        if (l > 1e-12f) push -= slip * minf(1.0f / sum, m.mu * load / l);
        c.pushPoint(m, push);
        c.pushSolid(m, -push);
    }
}

}  // namespace d3::phys::dim3::soft
