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

bool isRope(const Object& o) { return o.kind == SoftKind::Rope; }

// The place on the triangle that is closest to p, as weights of its corners. True: straight above it.
bool closest(Vec3 p, Vec3 a, Vec3 b, Vec3 c, Vec3 nn, float inv, float (&w)[3]) {
    w[0] = dot(cross(c - b, p - b), nn) * inv;
    w[1] = dot(cross(a - c, p - c), nn) * inv;
    w[2] = 1 - w[0] - w[1];
    if (w[0] >= 0 && w[1] >= 0 && w[2] >= 0) return true;
    const Vec3 v[3] = {a, b, c};
    float best = 1e30f;
    float out[3] = {1, 0, 0};
    for (int k = 0; k < 3; ++k) {
        const int m = (k + 1) % 3;
        const Vec3 e = v[m] - v[k];
        const float t = clampf(dot(p - v[k], e) / maxf(lengthSq(e), 1e-20f), 0, 1), d = lengthSq(p - v[k] - e * t);
        if (d >= best) continue;
        best = d;
        out[k] = 1 - t; out[m] = t; out[3 - k - m] = 0;
    }
    for (int k = 0; k < 3; ++k) w[k] = out[k];
    return false;
}

// Vertices of r.points against the surface or the pieces of r.solid.
void lookAround(const Room& r) {
    Object& o = r.own;
    const Object &P = *r.points, &T = *r.solid;
    const bool line = isRope(T), pieces = line && isRope(P);  // pieces: of a rope against a rope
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
            if (in) for (int l = 0; l < 4 && i + l < count; ++l) if ((in >> l) & 1) o.cellItem.push_back(i + l);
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
    float fastP = 0, fastT = 0;
    bool any = false;
    for (int i = 0; i < T.n; ++i) {
        const Vec3 x = at(T, i) + r.fromSolid;
        if (x.x < wide.lo.x || x.x > wide.hi.x || x.y < wide.lo.y || x.y > wide.hi.y || x.z < wide.lo.z || x.z > wide.hi.z) continue;
        o.inside[size_t(i)] = 1;
        any = true;
        fastT = maxf(fastT, lengthSq(speed(T, i) - mean));
    }
    if (!any) return;
    Vec3 lo{1e30f, 1e30f, 1e30f}, hi = -lo;
    for (int32_t i : o.cellItem) { const Vec3 x = place(i); lo = vmin(lo, x); hi = vmax(hi, x); fastP = maxf(fastP, lengthSq(speedOf(i) - mean)); }
    const float around = r.reach + r.margin + half + (std::sqrt(fastP) + std::sqrt(fastT)) * r.dt;
    if (!finite(lo) || !finite(hi) || !finite(Vec3{around, 0, 0})) return;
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
    const auto cellOf = [&](float v, float from, int most) { return int(clampf((v - from) * k, 0, float(most - 1))); };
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
    // which way out it was for those that touched in the last step
    o.known.assign(size_t(P.n), -1);
    for (size_t q = 0; q < o.meetings.size() && q < o.heldOver; ++q) {
        const Meeting& m = o.meetings[q];
        if (m.pressed && m.points == r.pointsAt && m.solid == r.solidAt) o.known[size_t(m.i[0])] = int32_t(q);
    }
    o.nearest.assign(n, 1e30f);
    o.best.resize(n);
    // ---- every triangle against the points around it; every point keeps the first one it meets
    const bool closed = T.kind == SoftKind::Body;           // it has an inside, and its triangles look out of it
    const float inner = r.reach + 0.5f * T.cell;
    for (int t = 0; t < faces; ++t) {
        const int j[3] = {int(T.shown[size_t(t) * per]), int(T.shown[size_t(t) * per + 1]), int(T.shown[size_t(t) * per + per - 1])};
        if (!(o.inside[size_t(j[0])] | o.inside[size_t(j[1])] | o.inside[size_t(j[2])])) continue;
        const Vec3 a = at(T, j[0]) + r.fromSolid, b = at(T, j[1]) + r.fromSolid, c = at(T, j[2]) + r.fromSolid;
        const Vec3 low = vmin(a, vmin(b, c)) - Vec3{around, around, around}, high = vmax(a, vmax(b, c)) + Vec3{around, around, around};
        if (high.x < lo.x || low.x > hi.x || high.y < lo.y || low.y > hi.y || high.z < lo.z || low.z > hi.z) continue;
        Vec3 nn = cross(b - a, c - a);
        const float len2 = lengthSq(nn);
        if (!line && !(len2 > 1e-20f)) continue;
        const float inv = line ? 0.0f : 1.0f / std::sqrt(len2);
        nn = nn * inv;
        const Vec3 vt = line ? (speed(T, j[0]) + speed(T, j[1])) * 0.5f : (speed(T, j[0]) + speed(T, j[1]) + speed(T, j[2])) * (1.0f / 3);
        const int x0 = cellOf(low.x, lo.x, cx), x1 = cellOf(high.x, lo.x, cx), y0 = cellOf(low.y, lo.y, cy), y1 = cellOf(high.y, lo.y, cy), z0 = cellOf(low.z, lo.z, cz), z1 = cellOf(high.z, lo.z, cz);
        const V3x4 L = splat3(low.x, low.y, low.z), H = splat3(high.x, high.y, high.z);
        for (int z = z0; z <= z1; ++z) for (int y = y0; y <= y1; ++y) {
            const size_t row = size_t(cx) * (size_t(y) + size_t(cy) * size_t(z));
            const int from = o.cellStart[row + size_t(x0)], to = o.cellStart[row + size_t(x1) + 1];
            for (int q = from; q < to; q += 4) {
                const F4 px = loadu(X + q), py = loadu(Y + q), pz = loadu(Z + q);
                int in = bits((px >= L.x) & (px <= H.x) & (py >= L.y) & (py <= H.y) & (pz >= L.z) & (pz <= H.z));
                if (!in) continue;
                if (q + 4 > to) in &= (1 << (to - q)) - 1;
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
                    const int32_t before = o.known[size_t(i)];
                    const Vec3 out = before >= 0 ? o.meetings[size_t(before)].n : Vec3{};
                    float key;
                    if (line) {
                        // nearest places of two pieces, or of a point and a piece
                        const Vec3 p = at(P, i) + r.fromPoints, d1 = pieces ? at(P, i + 1) + r.fromPoints - p : Vec3{}, d2 = b - a, g = p - a;
                        const float A = lengthSq(d1), E = maxf(lengthSq(d2), 1e-20f), f = dot(d2, g), C = dot(d1, g), B = dot(d1, d2), den = A * E - B * B;
                        float s = pieces && den > 1e-6f * A * E ? clampf((B * f - C * E) / den, 0, 1) : (pieces ? 0.5f : 0.0f);
                        float u = clampf((B * s + f) / E, 0, 1);
                        if (pieces) { s = clampf((B * u - C) / maxf(A, 1e-20f), 0, 1); u = clampf((B * s + f) / E, 0, 1); }
                        const Vec3 away = p + d1 * s - a - d2 * u;
                        float dist = length(away);
                        Vec3 dir = dist > 1e-9f ? away * (1.0f / dist) : Vec3{0, 1, 0};
                        if (dot(dir, out) < -0.3f && dist < 2 * r.reach) { dir = -dir; dist = -dist; }
                        const float gap = dist - r.reach;
                        if (gap > r.margin + maxf(0, -dot(dir, v))) continue;
                        m.u = s; m.w[0] = 1 - u; m.w[1] = u; m.w[2] = 0;
                        m.n = dir; m.side = 0; m.slack = maxf(0, -gap);
                        if (pieces) {  // several of them may count for one piece: keep all, but one per joint
                            if ((s >= 1 && i + 2 < P.n) || (u >= 1 && t + 1 < faces)) continue;
                            o.meetings.push_back(m);
                            continue;
                        }
                        key = dist;
                    } else {
                        const Vec3 p{X[me], Y[me], Z[me]};
                        const float h = dot(nn, p - a), facing = dot(nn, out);
                        const float side = closed || (std::fabs(facing) > 0.3f && std::fabs(h) < inner ? facing > 0 : h >= 0) ? 1.0f : -1.0f, gap = side * h - r.reach, close = -side * dot(nn, v);
                        if (gap > r.margin + maxf(0, close) || side * h < -inner) continue;
                        const float when = gap > 0 && close > 1e-9f ? minf(gap / close, 1) : 0.0f;  // where it reaches the surface
                        const Vec3 at1 = p + v * when;
                        const bool above = closest(at1, a, b, c, nn, inv, m.w);
                        const Vec3 away = at1 - a * m.w[0] - b * m.w[1] - c * m.w[2];
                        const float dist = length(away);
                        if (!above && (dist > r.reach + r.margin || side * h < 0)) continue;
                        m.u = 0;
                        m.side = above ? int8_t(side) : int8_t(0);
                        m.n = above || !(dist > 1e-9f) ? nn * side : away * (1.0f / dist);
                        m.slack = above ? maxf(0, -gap) : (when == 0 ? maxf(0, r.reach - dist) : 0.0f);
                        // a point just above an edge is outside, even if it is behind the other face there
                        key = when * length(v) + dist + (side * h < 0 ? 10 * inner : 0.0f);
                    }
                    if (key < o.nearest[me]) { o.nearest[me] = key; o.best[me] = m; }
                }
            }
        }
    }
    if (!pieces) for (size_t q = 0; q < n; ++q) if (o.nearest[q] < 1e29f) o.meetings.push_back(o.best[q]);
}

}  // namespace

bool canMeet(const Object& a, const Object& b) {
    const auto fits = [](const Object& o) { return o.alive && o.def.collide && o.kind != SoftKind::Strands && !o.shown.empty(); };
    if (!fits(a) || !fits(b) || !passes(a.def.filter, b.def.filter)) return false;
    // tied to the same body: they meet there all the time
    for (const Pin& p : a.pins) if (p.body >= 0) for (const Pin& q : b.pins) if (p.body == q.body) return false;
    return true;
}

void findMeetings(Object& o, int self, const Step& s) {
    o.heldOver = o.meetings.size();
    for (const int32_t other : o.company) {
        const Object& b = (*s.objects)[size_t(other)];
        const Vec3 way = between(o.origin, b.origin);
        const Aabb there{b.box.lo + way, b.box.hi + way};
        Room r{o, &o, &b, self, other, {}, way, o.box, there, 0, 0, o.dt, 0};
        if (!overlap(o.box, there)) continue;
        const float d = o.def.thickness, e = b.def.thickness;
        r.reach = isRope(o) && isRope(b) ? d + e : maxf(d, e);  // the thickness of a rope is its radius
        r.margin = 0.25f * r.reach + length(s.gravity) * o.dt * o.dt + 0.002f;
        r.mu = std::sqrt(maxf(o.def.friction, 0) * maxf(b.def.friction, 0));
        lookAround(r);
        if (isRope(o) && isRope(b)) continue;
        std::swap(r.points, r.solid);
        std::swap(r.pointsAt, r.solidAt);
        std::swap(r.fromPoints, r.fromSolid);
        std::swap(r.boxOfPoints, r.boxOfSolid);
        lookAround(r);
    }
    o.meetings.erase(o.meetings.begin(), o.meetings.begin() + std::ptrdiff_t(o.heldOver));
    o.contactCount += int(o.meetings.size());
}

// One after another; every second time backwards, so that no end of the list has the last word.
void solveMeetings(Object& o, const Step& s, float h, int sub) {
    std::vector<Object>& all = *s.objects;
    const float raise = s.params->pushout * h * float(sub + 1);
    const size_t count = o.meetings.size();
    for (size_t k = 0; k < count; ++k) {
        Meeting& m = o.meetings[sub & 1 ? count - 1 - k : k];
        Object &P = all[size_t(m.points)], &T = all[size_t(m.solid)];
        const float wp[2] = {1 - m.u, m.u};
        const Vec3 p[2] = {at(P, m.i[0]), at(P, m.i[1])}, t[3] = {at(T, m.j[0]), at(T, m.j[1]), at(T, m.j[2])};
        const Vec3 away = between(T.origin, P.origin) + p[0] * wp[0] + p[1] * wp[1] - t[0] * m.w[0] - t[1] * m.w[1] - t[2] * m.w[2];
        Vec3 n = m.n;
        if (m.side != 0) {
            const Vec3 c = cross(t[1] - t[0], t[2] - t[0]);
            const float l = length(c);
            if (!(l > 1e-12f)) continue;
            n = c * (float(m.side) / l);
        } else {
            const float l = length(away);
            if (dot(away, n) > 0.1f * l) n = away * (1.0f / l);
        }
        const float depth = m.reach - dot(n, away) - maxf(0, m.slack - raise);
        if (!(depth > 0)) continue;
        m.pressed = true;
        // what does not take part in this step (it sleeps) is as firm as the world
        const auto inverse = [](const Object& q, int i) { return !q.active || q.held[size_t(i)] ? 0.0f : q.w[size_t(i)]; };
        float a[2], b[3], sum = 0;
        for (int e = 0; e < 2; ++e) { a[e] = wp[e] * inverse(P, m.i[e]); sum += wp[e] * a[e]; }
        for (int e = 0; e < 3; ++e) { b[e] = m.w[e] * inverse(T, m.j[e]); sum += m.w[e] * b[e]; }
        if (!(sum > 0)) continue;
        Vec3 slip;
        if (P.active) for (int e = 0; e < 2; ++e) slip += (p[e] - before(P, m.i[e])) * wp[e];
        if (T.active) for (int e = 0; e < 3; ++e) slip -= (t[e] - before(T, m.j[e])) * m.w[e];
        slip -= n * dot(slip, n);
        const float l = length(slip);
        Vec3 push = n * depth;
        if (l > 1e-12f) push -= slip * minf(1.0f, m.mu * depth / l);
        push = push * (1.0f / sum);                          // N*s*h, on the point
        if (m.u == 0) { if (a[0] > 0) setAt(P, m.i[0], p[0] + push * a[0]); }
        else for (int e = 0; e < 2; ++e) if (a[e] > 0) setAt(P, m.i[e], p[e] + push * a[e]);
        for (int e = 0; e < 3; ++e) if (b[e] > 0) setAt(T, m.j[e], t[e] - push * b[e]);
    }
}

}  // namespace d3::phys::dim3::soft
