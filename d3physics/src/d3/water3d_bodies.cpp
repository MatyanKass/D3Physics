// D3 Physics 3D: bodies in the water, splashes, boats.
//
// A body in the water, one step:
//   1. columns: vertical lines through the body tell where it is in the grid;
//   2. a plane is laid through the water around it (and inside, as far as the ring agrees);
//   3. buoyancy from the exact volume below that plane, plus rho g times what each column at the
//      waterline differs from it - that is how a long ship feels a short wave;
//   4. drag: pressure and friction on every wetted triangle, added mass; everything that brakes is
//      solved implicitly as one 6 x 6 system, so light and flat bodies stay calm;
//   5. entrained water starts from rest: the growing added mass is the slamming force (von Karman 1929,
//      https://ntrs.nasa.gov/citations/19930081174);
//   6. the water gets the opposite: displaced volume as a hump, vertical force as pressure on the
//      surface (this digs the cavity), horizontal force as momentum of the flow.
//
// Jets. When the cavity of a falling body closes, the wall comes in with about q = sqrt(g H) (pressure of
// half the depth H) and the tip of the jet leaves with 2.5 .. 3.5 q: Gekle & Gordillo, Generation and
// breakup of Worthington jets after cavity collapse, J. Fluid Mech. 663 (2010),
// https://arxiv.org/abs/0907.5154. How much water it takes follows from the energy of the cavity.
#include <algorithm>
#include <cmath>

#include "d3/core/detmath.h"
#include "water3d_impl.h"
#include "water3d_six.h"
#include "world_impl.h"

namespace d3::phys::dim3 {

// ---------------------------------------------------------------- submerged volumes

namespace {

constexpr int kMaxPoly = 96;

// Calls fn(corners, count, outward normal) for the part of every face below the plane.
template <class F>
void wettedFaces(const HullView& h, const Transform& at, Vec3 n, float d, F&& fn) {
    Vec3 v[Hull::kMaxVerts];
    float s[Hull::kMaxVerts];
    const Mat3 R = toMat3(at.q);
    const int count = std::min(h.vertCount, int(Hull::kMaxVerts));
    Vec3 out[kMaxPoly];
    bool any = false;
    for (int i = 0; i < count; ++i) {
        v[i] = at.p + mul(R, h.verts[i]);
        s[i] = dot(n, v[i]) - d;
        any = any || s[i] < 0;
    }
    if (!any) return;
    for (int f = 0; f < h.faceCount; ++f) {
        int m = 0;
        const int from = h.faceStart[f], to = h.faceStart[f + 1];
        for (int k = from; k < to; ++k) {
            const int a = h.faceVerts[k], b = h.faceVerts[k + 1 < to ? k + 1 : from];
            if (s[a] <= 0 && m < kMaxPoly) out[m++] = v[a];
            // always cut from the same end, so that neighbouring faces share the point exactly
            if ((s[a] < 0 && s[b] > 0) || (s[a] > 0 && s[b] < 0)) {
                const int p = std::min(a, b), q = std::max(a, b);
                if (m < kMaxPoly) out[m++] = v[p] + (v[q] - v[p]) * (s[p] / (s[p] - s[q]));
            }
        }
        if (m >= 3) fn(out, m, mul(R, h.normals[f]));
    }
}

float acosf01(float x) { x = clampf(x, -1.0f, 1.0f); return det::atan2(std::sqrt(maxf(0.0f, 1.0f - x * x)), x); }

}  // namespace

Submerged submergedHull(const HullView& hull, const Transform& at, Vec3 n, float d) {
    // Cones from one point of the water plane over the wetted faces: the cut itself adds nothing.
    Submerged r;
    const Vec3 apex = at.p + n * (d - dot(n, at.p));
    double vol = 0, cx = 0, cy = 0, cz = 0, wl = 0;
    wettedFaces(hull, at, n, d, [&](const Vec3* p, int m, Vec3) {
        const Vec3 a = p[0] - apex;
        for (int k = 1; k + 1 < m; ++k) {
            const Vec3 b = p[k] - apex, c = p[k + 1] - apex, x = cross(b - a, c - a);
            const double t = double(dot(a, x)) / 6.0;
            vol += t;
            cx += t * double(a.x + b.x + c.x); cy += t * double(a.y + b.y + c.y); cz += t * double(a.z + b.z + c.z);
            wl -= 0.5 * double(dot(x, n));
        }
    });
    if (!(vol > 0)) return r;
    r.volume = float(vol);
    const double k = 0.25 / vol;
    r.center = apex + Vec3{float(cx * k), float(cy * k), float(cz * k)};
    r.waterline = maxf(0.0f, float(wl));
    return r;
}

Submerged submergedSphere(Vec3 c, float radius, Vec3 n, float d) {
    Submerged r;
    const float s = d - dot(n, c);  // height of the plane above the centre
    if (!(radius > 0) || s <= -radius) return r;
    if (s >= radius) { r.volume = 4.18879020f * radius * radius * radius; r.center = c; return r; }
    const float t = s + radius;     // height of the cap
    r.volume = 3.14159265f * t * t * (3 * radius - t) / 3.0f;
    const float z = 0.75f * (2 * radius - t) * (2 * radius - t) / (3 * radius - t);
    r.center = c - n * z;
    r.waterline = 3.14159265f * maxf(0.0f, radius * radius - s * s);
    return r;
}

Submerged submergedCapsule(float half, float radius, const Transform& at, Vec3 n, float d) {
    Submerged r;
    if (!(radius > 0) || !(half >= 0)) return r;
    const Vec3 axis = rotate(at.q, Vec3{0, 1, 0});
    const float s0 = d - dot(n, at.p), along = dot(n, axis), across = std::sqrt(maxf(0.0f, 1.0f - along * along));
    const float reach = half * std::fabs(along) + radius;
    if (s0 <= -reach) return r;
    if (s0 >= reach) { r.volume = 3.14159265f * radius * radius * (2 * half + 4.0f / 3.0f * radius); r.center = at.p; return r; }
    const Vec3 side = across > 1e-6f ? (n - axis * along) * (1.0f / across) : Vec3{};
    // Gauss-Legendre slices across the axis: the part of a disc under a chord is known exactly.
    static const float gx[8] = {-0.9602898565f, -0.7966664774f, -0.5255324099f, -0.1834346425f, 0.1834346425f, 0.5255324099f, 0.7966664774f, 0.9602898565f};
    static const float gw[8] = {0.1012285363f, 0.2223810345f, 0.3137066459f, 0.3626837834f, 0.3626837834f, 0.3137066459f, 0.2223810345f, 0.1012285363f};
    // cut the length where the slice changes its nature: ends of the straight part, plane meets the axis
    float cuts[8];
    int nc = 0;
    cuts[nc++] = -half - radius;
    cuts[nc++] = -half; cuts[nc++] = half;
    cuts[nc++] = half + radius;
    if (std::fabs(along) > 1e-6f)
        for (float e : {-radius * across, 0.0f, radius * across}) { const float y = (s0 + e) / along; if (y > -half - radius && y < half + radius) cuts[nc++] = y; }
    for (int q = 1; q < nc; ++q) for (int m = q; m > 0 && cuts[m] < cuts[m - 1]; --m) std::swap(cuts[m], cuts[m - 1]);
    double vol = 0, my = 0, ms = 0;
    for (int q = 0; q + 1 < nc; ++q) {
        const float m = 0.5f * (cuts[q] + cuts[q + 1]), w = 0.5f * (cuts[q + 1] - cuts[q]);
        if (w <= 0) continue;
        for (int g = 0; g < 8; ++g) {
            const float y = m + w * gx[g], over = maxf(0.0f, std::fabs(y) - half), rr = std::sqrt(maxf(0.0f, radius * radius - over * over));
            if (rr <= 0) continue;
            const float h = s0 - along * y;  // the plane above the axis here, measured along n
            float area, moment = 0;
            const float t = across > 1e-6f ? h / across : (h > 0 ? 1e9f : -1e9f);  // chord, from the axis along `side`
            if (t >= rr) area = 3.14159265f * rr * rr;
            else if (t <= -rr) continue;
            else {
                const float c = t / rr;
                area = rr * rr * (3.14159265f - acosf01(c) + c * std::sqrt(maxf(0.0f, 1.0f - c * c)));
                const float e = rr * rr - t * t;
                moment = -2.0f / 3.0f * e * std::sqrt(maxf(0.0f, e));
            }
            const double dw = double(w * gw[g]);
            vol += dw * double(area); my += dw * double(area * y); ms += dw * double(moment);
        }
    }
    if (!(vol > 0)) return r;
    r.volume = float(vol);
    r.center = at.p + axis * float(my / vol) + side * float(ms / vol);
    // ellipse of the cylinder, no better than that near the caps
    r.waterline = minf(3.14159265f * radius * radius / maxf(std::fabs(along), 0.05f), 2 * radius * (2 * half + 2 * radius));
    return r;
}

// ---------------------------------------------------------------- loads on the grid

void WaterSurface::Data::clearLoads() {
    for (int32_t c : touched) { disp[size_t(c)] = 0; load[size_t(c)] = 0; }
    if (!stands.empty()) for (int32_t c : touched) stands[size_t(c)] = 0;
    touched.clear();
    std::fill(rowLoaded.begin(), rowLoaded.end(), uint8_t(0));
}

// Volumes in m^3, spread over the four nearest cells: a moving body never jumps from cell to cell.
void WaterSurface::Data::clearHulls() {
    for (const HullCell& q : hulls) hullAt[at(q.i, q.j)] = -1;
    hulls.clear();
}

// The columns of a body, gathered in the cells of the grid.
void WaterSurface::Data::addHull(const Visit& v, const World& world) {
    const World::Data& wd = world.data();
    const Body& b = wd.bodies[size_t(v.slot)];
    if (hullAt.empty()) hullAt.assign(h.size(), -1);
    const float yc = float(b.x.y - desc.origin.y), part = v.cell / (dx * dx);
    const int32_t id = wd.bodyId(v.slot);
    const size_t mine = hulls.size();
    for (int32_t q = v.first; q < v.last; ++q) {
        const Column& c = columns[size_t(q)];
        int i, j;
        if (!cellOf(b.x.x + double(c.x), b.x.z + double(c.z), i, j)) continue;
        int32_t& k = hullAt[at(i, j)];
        if (k < 0) {
            k = int32_t(hulls.size());
            const Vec3 r{float(left() + (double(i) + 0.5) * double(dx) - b.x.x), 0.5f * (c.lo + c.hi), float(top() + (double(j) + 0.5) * double(dx) - b.x.z)};
            hulls.push_back({i, j, yc + c.lo, yc + c.hi, 0, b.v + cross(b.w, r), id});
        }
        HullCell& o = hulls[size_t(k)];
        if (size_t(k) < mine && o.share < part) { o.body = id; o.velocity = b.v; }
        o.bottom = minf(o.bottom, yc + c.lo); o.top = maxf(o.top, yc + c.hi);
        o.share = minf(1.0f, o.share + part);
    }
}

void WaterSurface::Data::addLoad(double x, double z, float volume, float headVolume) {
    const double fx = (x - left()) / double(dx) - 0.5, fz = (z - top()) / double(dx) - 0.5;
    if (!(fx > -1 && fz > -1 && fx < double(nx) && fz < double(nz))) return;
    const int i = int(std::floor(fx)), j = int(std::floor(fz));
    const float sx = float(fx - double(i)), sz = float(fz - double(j)), k = 1.0f / (dx * dx);
    for (int q = 0; q < 2; ++q)
        for (int p = 0; p < 2; ++p) {
            const int ci = std::max(0, std::min(nx - 1, i + p)), cj = std::max(0, std::min(nz - 1, j + q));
            const float a = (p ? sx : 1 - sx) * (q ? sz : 1 - sz) * k;
            const size_t c = at(ci, cj);
            if (disp[c] == 0 && load[c] == 0) touched.push_back(int32_t(c));
            disp[c] += volume * a;
            load[c] += volume * a + (h[c] > 0 ? headVolume * a : 0.0f);
            rowLoaded[size_t(cj / kTile)] = 1;
        }
}

// The dip in the water under a body moves on with it: water goes from its new place to its old one, unit by unit.
void WaterSurface::Data::carryDip(const Hump& from, const Visit& v, float share, float g) {
    const Hump& to = v.hump;
    const float scale = to.norm / from.norm;  // the volume it had, in both places
    float unit = share * from.head * kUnits;
    // The load already gave the water all the work that the body does. What the carried volume adds to that must not be
    // a gain, or rafts rock on it for ever: only so much is carried as the pressure (the filtered one that the flow
    // feels) takes along by itself. first: work against the pressure as it is; all: with what the move itself changes.
    float blurred;
    auto kinetic = [&](size_t c) {     // of the water of a cell, as a head
        const float u1 = u[c - 1], u2 = u[c], w1 = w[c - size_t(stride)], w2 = w[c];
        return 0.25f * (u1 * u1 + u2 * u2 + w1 * w1 + w2 * w2) / g;
    };
    auto head = [&](size_t c, float k) { return double(surfaceUnits(c) + load[c] - rest[c] - correctionAt(c, blurred) + k); };
    double first = 0, all = 0;
    carried.clear();
    eachUnder(from, [&](size_t c, int, float s) { const float k = kinetic(c); first += double(unit * s) * head(c, k); carried.push_back({int32_t(c), 0, s, k}); });
    const size_t old = carried.size();   // the rest goes back out at the new place
    for (int32_t q = v.firstUnder; q < v.lastUnder; ++q) {
        const size_t c = size_t(humpCells[size_t(q)].cell);
        const float s = humpCells[size_t(q)].weight, k = kinetic(c);
        first -= double(unit * scale * s) * head(c, k);
        carried.push_back({int32_t(c), 0, s, k});
    }
    if (first >= 0) return;
    int64_t sum = 0;
    int32_t deepest = 0;
    size_t middle = 0;
    auto carry = [&] {
        sum = 0; deepest = 0; middle = 0;
        const float back = -unit * scale;
        for (size_t k = 0; k < carried.size(); ++k) {
            const size_t c = size_t(carried[k].cell);
            const float amount = (k < old ? unit : back) * carried[k].weight;
            const int32_t q = std::max(int32_t(clampf(amount, -1e9f, 1e9f)), -h[c] / 2);
            h[c] += q;
            sum += q;
            carried[k].units = q;
            if (h[c] > deepest) { deepest = h[c]; middle = c; }
        }
    };
    carry();
    for (size_t k = carried.size(); k-- > 0;) {  // back again
        const size_t c = size_t(carried[k].cell);
        const double q = double(carried[k].units);
        all += 0.5 * q * head(c, carried[k].kinetic);
        h[c] -= carried[k].units;
        all += 0.5 * q * head(c, carried[k].kinetic);
    }
    if (2 * all > first) unit *= float(-0.5 * first / (all - first));
    carry();
    // rounding, and what a shallow place could not give
    if (sum != 0 && int64_t(h[middle]) - sum > 0 && int64_t(h[middle]) - sum < 2000000000) { h[middle] -= int32_t(sum); return; }
    inflow += sum;
}

namespace {

// The columns of a grid that a hull meets: fn(x, z, lo, hi), as chord() finds them one by one. What does not depend on the
// column is worked out once, and columns beside the hull are not asked. up: how much of each normal points up.
template <class F>
void chords(const Hull& hull, const Transform& at, Vec3 dir, const Aabb& box, float stepX, float stepZ, int cx, int cz, std::vector<float>& up, F&& fn) {
    const Mat3 R = toMat3(at.q);
    const Vec3 half = (hull.bounds.hi - hull.bounds.lo) * 0.5f, c = at.p + mul(R, center(hull.bounds)), e = vabs(R.cx) * half.x + vabs(R.cy) * half.y + vabs(R.cz) * half.z;
    const float room = 1e-3f + 1e-3f * maxf(half.x, maxf(half.y, half.z));
    const int i0 = std::max(0, int((c.x - e.x - room - box.lo.x) / stepX - 0.5f)), i1 = std::min(cx, int((c.x + e.x + room - box.lo.x) / stepX + 0.5f) + 1);
    const int j0 = std::max(0, int((c.z - e.z - room - box.lo.z) / stepZ - 0.5f)), j1 = std::min(cz, int((c.z + e.z + room - box.lo.z) / stepZ + 0.5f) + 1);
    const size_t faces = hull.normals.size();
    up.resize(faces);
    for (size_t f = 0; f < faces; ++f) up[f] = dot(hull.normals[f], dir);
    for (int j = j0; j < j1; ++j)
        for (int i = i0; i < i1; ++i) {
            const float x = box.lo.x + (float(i) + 0.5f) * stepX, z = box.lo.z + (float(j) + 0.5f) * stepZ;
            const Vec3 o = applyInv(at, Vec3{x, 0, z});
            float lo = -1e30f, hi = 1e30f;
            bool in = true;
            for (size_t f = 0; f < faces && in; ++f) {
                const float a = up[f], b = hull.offsets[f] - dot(hull.normals[f], o);
                if (std::fabs(a) < 1e-7f) { in = b >= 0; continue; }
                if (a > 0) hi = minf(hi, b / a); else lo = maxf(lo, b / a);
                in = lo < hi;
            }
            if (in) fn(x, z, lo, hi);
        }
}
// Vertical line through a convex shape: y from lo to hi, relative to the centre of mass. dir: up, as the shape sees it.
bool chord(const Shape& s, const Transform& at, Vec3 dir, float x, float z, float& lo, float& hi) {
    const Vec3 o = applyInv(at, Vec3{x, 0, z});
    lo = -1e30f; hi = 1e30f;
    if (s.c.type == ShapeType::Box) {
        const float d3[3] = {dir.x, dir.y, dir.z}, o3[3] = {o.x, o.y, o.z}, h3[3] = {s.c.half.x, s.c.half.y, s.c.half.z};
        for (int q = 0; q < 3; ++q) {
            const float a = d3[q], b1 = h3[q] - o3[q], b2 = h3[q] + o3[q];
            if (std::fabs(a) < 1e-7f) { if (b1 < 0 || b2 < 0) return false; continue; }
            hi = minf(hi, (a > 0 ? b1 : -b2) / a);
            lo = maxf(lo, (a > 0 ? -b2 : b1) / a);
            if (!(lo < hi)) return false;
        }
        return true;
    }
    auto slab = [&](Vec3 n, float off) {  // dot(n, o + t dir) <= off
        const float a = dot(n, dir), b = off - dot(n, o);
        if (std::fabs(a) < 1e-7f) return b >= 0;
        if (a > 0) hi = minf(hi, b / a); else lo = maxf(lo, b / a);
        return lo < hi;
    };
    auto ball = [&](Vec3 c, float r, float& a, float& b) {
        const Vec3 m = o - c;
        const float p = dot(m, dir), q = p * p - dot(m, m) + r * r;
        if (q <= 0) return false;
        const float w = std::sqrt(q);
        a = -p - w; b = -p + w;
        return true;
    };
    switch (s.c.type) {
        case ShapeType::Hull:
            for (size_t f = 0; f < s.hull->normals.size(); ++f) if (!slab(s.hull->normals[f], s.hull->offsets[f])) return false;
            return true;
        case ShapeType::Sphere: return ball({}, s.c.radius, lo, hi);
        case ShapeType::Capsule: {
            float a, b;
            bool any = false;
            lo = 1e30f; hi = -1e30f;
            for (float e : {-s.c.half.y, s.c.half.y}) if (ball({0, e, 0}, s.c.radius, a, b)) { lo = minf(lo, a); hi = maxf(hi, b); any = true; }
            const float qa = dir.x * dir.x + dir.z * dir.z, qb = o.x * dir.x + o.z * dir.z, qc = o.x * o.x + o.z * o.z - s.c.radius * s.c.radius, q = qb * qb - qa * qc;
            if (qa > 1e-10f && q > 0)
                for (float t : {(-qb - std::sqrt(q)) / qa, (-qb + std::sqrt(q)) / qa})
                    if (std::fabs(o.y + t * dir.y) <= s.c.half.y) { lo = minf(lo, t); hi = maxf(hi, t); any = true; }
            return any && lo < hi;
        }
        default: return false;
    }
}

// A shape that can touch nothing is a weight placed inside a body, such as the mass block of a drawn car: it displaces no water.
bool floats(const Shape& s) { return s.c.type <= ShapeType::Hull && !s.sensor && !(s.filter.category == 0 && s.filter.mask == 0 && s.filter.group <= 0); }

}  // namespace

// ---------------------------------------------------------------- bodies

void WaterSurface::Data::coupleBodies(const WaterParams& p, const Ocean& ocean, World& world, float dt) {
    World::Data& wd = world.data();
    const bool sea = desc.edge == WaterDesc::Sea;
    const float rho = p.density, g = maxf(p.gravity, 0.01f);
    std::swap(floaters, floaters2);  // floaters2: of the last step, sorted by slot
    floaters.clear();
    floaters2.erase(std::remove_if(floaters2.begin(), floaters2.end(), [&](const Floater& f) { return !wd.valid(f.id); }), floaters2.end());
    stats.bodies = 0;
    auto levelAnywhere = [&](double x, double z, float& y) {
        if (levelAt(x, z, y)) return true;
        int i, j;
        if (!sea || cellOf(x, z, i, j)) return false;
        y = desc.seaLevel + ocean.height(x, z, time);
        return !groundFn || groundFn(x, z) < desc.origin.y + double(y);
    };

    // Three rounds over all bodies. The water and the bodies must see each other at the same moment, else the
    // pair gains energy from nothing: first every body finds the surface around it, then all displace the
    // water, and only then the pressure of that common surface gives the forces.
    visits.clear();
    columns.clear();
    humpCells.clear();
    ++knownStep;
    const auto eachHollow = [&](int id, auto&& fn) {
        for (size_t q = 0; q < vessels.size(); ++q) if (vessels[q].alive && !vessels[q].def.enclosed && !vessels[q].held && vessels[q].def.body == id) fn(holds[q]);
    };
    auto look = [&](int slot, int before, bool moves, Looked& to) {   // reads only, but for `to`
        std::vector<Column>& columns = to.columns;
        std::vector<float>& faceUp = to.faceUp;
        const Body& b = wd.bodies[size_t(slot)];
        if (b.x.x > keepOut[0] && b.x.x < keepOut[2] && b.x.z > keepOut[1] && b.x.z < keepOut[3]) return;
        Aabb box;
        bool any = false;
        float bodyVolume = 0;
        for (int32_t s = b.shape; s >= 0; s = wd.shapes[size_t(s)].next) {
            const Shape& sh = wd.shapes[size_t(s)];
            if (!floats(sh)) continue;
            const Transform at{rotate(b.q, sh.local.p), b.q * sh.local.q};
            const Mat3 R = toMat3(at.q);
            Vec3 e;
            Vec3 c = at.p;
            if (sh.c.type == ShapeType::Hull) {
                const Aabb& hb = sh.hull->bounds;
                const Vec3 half = (hb.hi - hb.lo) * 0.5f;
                c = at.p + mul(R, center(hb));
                e = vabs(R.cx) * half.x + vabs(R.cy) * half.y + vabs(R.cz) * half.z;
                bodyVolume += sh.hull->volume;
            } else {
                const Vec3 half = sh.c.type == ShapeType::Sphere ? Vec3{} : sh.c.half;
                const float r = sh.c.type == ShapeType::Box ? 0.0f : sh.c.radius;
                e = vabs(R.cx) * half.x + vabs(R.cy) * half.y + vabs(R.cz) * half.z + Vec3{r, r, r};
                bodyVolume += sh.c.type == ShapeType::Box ? 8 * half.x * half.y * half.z : 3.14159265f * r * r * (2 * half.y + 4.0f / 3.0f * r);
            }
            box = any ? unite(box, Aabb{c - e, c + e}) : Aabb{c - e, c + e};
            any = true;
        }
        const int id = wd.bodyId(slot);
        eachHollow(id, [&](const Hold& o) {
            const Mat3 R = toMat3(o.at.q);
            const Vec3 half = (o.hull->bounds.hi - o.hull->bounds.lo) * 0.5f, e = vabs(R.cx) * half.x + vabs(R.cy) * half.y + vabs(R.cz) * half.z;
            box = any ? unite(box, Aabb{o.at.p - e, o.at.p + e}) : Aabb{o.at.p - e, o.at.p + e};
            any = true;
            bodyVolume += o.hull->volume;
        });
        if (!any || !(bodyVolume > 0) || !std::isfinite(b.x.x) || !std::isfinite(b.x.y) || !std::isfinite(b.x.z)) return;
        const float yc = float(b.x.y - desc.origin.y);
        if (!sea && (b.x.x + double(box.hi.x) < left() || b.x.x + double(box.lo.x) > left() + double(nx) * double(dx) || b.x.z + double(box.hi.z) < top() || b.x.z + double(box.lo.z) > top() + double(nz) * double(dx))) return;

        // ---- the water around: a ring first
        const Vec3 mid = center(box), ext = (box.hi - box.lo) * 0.5f;
        const float around = 1.25f * dx + 0.25f * maxf(ext.x, ext.z);  // outside of most of its own hump
        constexpr int kRing = 12;
        static const float rc[kRing] = {1, 0.8660254f, 0.5f, 0, -0.5f, -0.8660254f, -1, -0.8660254f, -0.5f, 0, 0.5f, 0.8660254f};
        float ringLo = 1e30f, ringHi = -1e30f;
        double sn = 0, sx = 0, sz = 0, sxx = 0, szz = 0, sxz = 0, sy = 0, sxy = 0, szy = 0;
        auto point = [&](float x, float z, float y, double w) {
            sn += w; sx += w * double(x); sz += w * double(z); sy += w * double(y);
            sxx += w * double(x * x); szz += w * double(z * z); sxz += w * double(x * z); sxy += w * double(x * y); szy += w * double(z * y);
        };
        int wetRing = 0;
        for (int k = 0; k < kRing; ++k) {
            const float x = mid.x + (ext.x + around) * rc[k], z = mid.z + (ext.z + around) * rc[(k + 9) % kRing];
            float y;
            if (!levelAnywhere(b.x.x + double(x), b.x.z + double(z), y)) continue;
            y -= yc;
            ringLo = minf(ringLo, y); ringHi = maxf(ringHi, y);
            ++wetRing;
            point(x, z, y, 1);
        }
        // nothing near: far above the water, or no water here
        if (wetRing == 0) { float y; if (!levelAnywhere(b.x.x, b.x.z, y)) return; ringLo = ringHi = y - yc; }
        const float splashRoom = 0.1f;
        if (box.lo.y > ringHi + splashRoom) return;

        // ---- columns
        const size_t first = columns.size();
        const float want = minf(dx, maxf(ext.x, ext.z) * (p.quality < 0.5f ? 0.5f : 0.25f));
        const int cx = std::max(2, std::min(128, int(std::ceil(2 * ext.x / want)))), cz = std::max(2, std::min(128, int(std::ceil(2 * ext.z / want))));
        const float stepX = 2 * ext.x / float(cx), stepZ = 2 * ext.z / float(cz), cell = stepX * stepZ;
        for (int32_t s = b.shape; s >= 0; s = wd.shapes[size_t(s)].next) {
            const Shape& sh = wd.shapes[size_t(s)];
            if (!floats(sh)) continue;
            const Transform at{rotate(b.q, sh.local.p), b.q * sh.local.q};
            const Vec3 up = invRotate(at.q, Vec3{0, 1, 0});
            if (sh.c.type == ShapeType::Hull) {
                chords(*sh.hull, at, up, box, stepX, stepZ, cx, cz, faceUp, [&](float x, float z, float lo, float hi) {
                    if (lo > ringHi + splashRoom) return;
                    Column c;
                    c.x = x; c.z = z; c.lo = lo; c.hi = hi;
                    columns.push_back(c);
                });
                continue;
            }
            for (int j = 0; j < cz; ++j)
                for (int i = 0; i < cx; ++i) {
                    Column c;
                    c.x = box.lo.x + (float(i) + 0.5f) * stepX;
                    c.z = box.lo.z + (float(j) + 0.5f) * stepZ;
                    if (!chord(sh, at, up, c.x, c.z, c.lo, c.hi)) continue;
                    if (c.lo > ringHi + splashRoom) continue;
                    columns.push_back(c);
                }
        }
        eachHollow(id, [&](const Hold& o) {
            chords(*o.hull, o.at, invRotate(o.at.q, Vec3{0, 1, 0}), box, stepX, stepZ, cx, cz, faceUp, [&](float x, float z, float lo, float hi) {
                if (lo > ringHi + splashRoom) return;
                Column c;
                c.x = x; c.z = z; c.lo = lo; c.hi = hi;
                columns.push_back(c);
            });
        });
        if (columns.size() == first) return;

        // least squares y = y0 + a x + c z
        float y0 = float(sy / sn), ax = 0, az = 0;
        {
            const double mx = sx / sn, mz = sz / sn, my = sy / sn;
            const double xx = sxx / sn - mx * mx, zz = szz / sn - mz * mz, xz = sxz / sn - mx * mz, xy = sxy / sn - mx * my, zy = szy / sn - mz * my;
            const double det = xx * zz - xz * xz;
            if (det > 1e-9 * (xx + zz) * (xx + zz) && ringHi > ringLo) {
                ax = clampf(float((xy * zz - zy * xz) / det), -0.7f, 0.7f);
                az = clampf(float((zy * xx - xy * xz) / det), -0.7f, 0.7f);
            }
            y0 = float(my - double(ax) * mx - double(az) * mz);
        }
        if (sn == 0) y0 = ringLo;
        for (size_t q = first; q < columns.size(); ++q) columns[q].level = y0 + ax * columns[q].x + az * columns[q].z;
        to.visits.push_back({slot, before, int32_t(first), int32_t(columns.size()), moves, box, bodyVolume, cell, y0, ax, az, {}});
    };

    // What is under the plane, and the drag of its faces in water that moves with out.water. Reads only.
    auto wet = [&](const Visit& at0, Wetted& out) {
        const Body& b = wd.bodies[size_t(at0.slot)];
        const Vec3 n = normalize(Vec3{-at0.ax, 1, -at0.az}), water = out.water;
        const float d = at0.y0 * n.y;
        Six& k = out.drag;
        k = {};
        float volume = 0;
        Vec3 moment;
        Sym3 ma{}, mi{};
        auto resist = [&](Vec3 at, Vec3 dir, float a) {  // force -a dir (dir . (v + w x at - water))
            const Vec3 t = cross(at, dir);
            const float j[6] = {dir.x, dir.y, dir.z, t.x, t.y, t.z};
            const float target = a * dot(dir, water);
            for (int q = 0; q < 6; ++q) {
                const float e = a * j[q];
                for (int o = 0; o < 6; ++o) k.a[q][o] += e * j[o];
                k.r[q] += target * j[q];
            }
        };
        constexpr float creep = 0.005f;  // m/s: below this drag grows linearly, so that slow bodies do come to rest
        auto resistAll = [&](Vec3 at, float a) { resist(at, {1, 0, 0}, a); resist(at, {0, 1, 0}, a); resist(at, {0, 0, 1}, a); };
        for (int32_t s = b.shape; s >= 0; s = wd.shapes[size_t(s)].next) {
            const Shape& sh = wd.shapes[size_t(s)];
            if (!floats(sh)) continue;
            const Transform at{rotate(b.q, sh.local.p), b.q * sh.local.q};
            const Mat3 R = toMat3(at.q);
            Submerged sub;
            float whole = 0;
            Vec3 size;                 // extents along the axes of the shape
            if (sh.c.type == ShapeType::Sphere) {
                const float r = sh.c.radius;
                sub = submergedSphere(at.p, r, n, d);
                whole = 4.18879020f * r * r * r;
                size = Vec3{1, 1, 1} * (r * 1.6119920f);  // the cube of the same volume
                if (sub.volume > 0) {
                    const float v = length(b.v + cross(b.w, at.p) - water), re = maxf(2 * r * v * 1e6f, 1e-3f);
                    // White, Viscous Fluid Flow: 24/Re + 6/(1 + sqrt Re) + 0.4
                    const float cd = 24.0f / re + 6.0f / (1.0f + std::sqrt(re)) + 0.4f;
                    resistAll(sub.center, 0.5f * rho * p.formDrag * cd * 3.14159265f * r * r * (sub.volume / whole) * (v + creep));
                    const float spin = 0.5f * rho * p.skinFriction * 12.566f * r * r * r * r * r * (length(b.w) + 0.2f) * 0.6f * (sub.volume / whole);
                    k.a[3][3] += spin; k.a[4][4] += spin; k.a[5][5] += spin;
                }
            } else if (sh.c.type == ShapeType::Capsule) {
                const float r = sh.c.radius, half = sh.c.half.y;
                sub = submergedCapsule(half, r, at, n, d);
                whole = 3.14159265f * r * r * (2 * half + 4.0f / 3.0f * r);
                size = {1.77f * r, 2 * half + 1.6f * r, 1.77f * r};
                if (sub.volume > 0) {
                    const float share = sub.volume / whole;
                    const Vec3 v = b.v + cross(b.w, at.p) - water, e = R.cy;
                    const Vec3 vn = v - e * dot(v, e);
                    Vec3 t1, t2;
                    basis(e, t1, t2);
                    const float an = 0.5f * rho * p.formDrag * (1.1f * 4 * r * half + 0.45f * 3.14159265f * r * r) * share * (length(vn) + creep);
                    const float aa = 0.5f * rho * (p.formDrag * 0.45f * 3.14159265f * r * r + p.skinFriction * 12.566f * r * half) * share * (std::fabs(dot(v, e)) + creep);
                    resist(sub.center, t1, an); resist(sub.center, t2, an); resist(sub.center, e, aa);
                    const float l = half + r, wt = length(b.w - e * dot(b.w, e)), swing = 0.5f * rho * p.formDrag * 1.1f * 2 * r * l * l * l * l * 0.5f * share * (wt + 0.02f);
                    const Sym3 turn{swing * (1 - e.x * e.x), swing * (1 - e.y * e.y), swing * (1 - e.z * e.z), -swing * e.x * e.y, -swing * e.x * e.z, -swing * e.y * e.z};
                    addSym(k, 3, turn);
                    const float roll = 0.5f * rho * p.skinFriction * 12.566f * half * r * r * r * r * share * (std::fabs(dot(b.w, e)) + 0.2f);
                    addSym(k, 3, Sym3{roll * e.x * e.x, roll * e.y * e.y, roll * e.z * e.z, roll * e.x * e.y, roll * e.x * e.z, roll * e.y * e.z});
                }
            } else {
                BoxHullStorage storage;
                const HullView view = sh.c.type == ShapeType::Box ? viewOfBox(sh.c.half, storage) : viewOf(*sh.hull);
                sub = submergedHull(view, at, n, d);
                if (sh.c.type == ShapeType::Box) { whole = 8 * sh.c.half.x * sh.c.half.y * sh.c.half.z; size = sh.c.half * 2.0f; }
                else { whole = sh.hull->volume; size = sh.hull->bounds.hi - sh.hull->bounds.lo; }
                if (sub.volume > 0)
                    wettedFaces(view, at, n, d, [&](const Vec3* v, int m, Vec3 nf) {
                        for (int q = 1; q + 1 < m; ++q) {
                            const Vec3 c = (v[0] + v[q] + v[q + 1]) * (1.0f / 3.0f);
                            const float area = 0.5f * length(cross(v[q] - v[0], v[q + 1] - v[0]));
                            const Vec3 vr = b.v + cross(b.w, c) - water;
                            const float vn = dot(vr, nf);
                            // pressure 0.8 in front, suction 0.35 behind: a cube gets the 1.15 of the tables... of its area
                            resist(c, nf, 0.5f * rho * p.formDrag * (vn > 0 ? 0.8f : 0.35f) * area * std::fabs(vn));
                            resistAll(c, 0.5f * rho * p.skinFriction * area * (length(vr) + creep));
                        }
                    });
            }
            if (!(sub.volume > 0)) continue;
            volume += sub.volume;
            moment += sub.center * sub.volume;
            // added mass: about 0.45 rho A^1.5 along each axis (disc 0.48, ball 0.38), quickly there on entry
            const float share = minf(1.0f, sub.volume / whole), quick = det::cbrt(share);
            auto of = [&](float area) { return 0.45f * rho * p.addedMass * area * std::sqrt(area) * quick; };
            const Vec3 m{of(size.y * size.z), of(size.x * size.z), of(size.x * size.y)};
            ma = ma + turnedDiagonal(R, m);
            if (sh.c.type != ShapeType::Sphere) {
                const Vec3 i{0.035f * (m.y * size.z * size.z + m.z * size.y * size.y), 0.035f * (m.x * size.z * size.z + m.z * size.x * size.x), 0.035f * (m.x * size.y * size.y + m.y * size.x * size.x)};
                mi = mi + turnedDiagonal(R, i);
            }
            // off the centre of mass it also turns; the coupling terms are left out
            mi = mi + pointInertia((m.x + m.y + m.z) / 3.0f, sub.center);
        }
        // an empty hollow floats like a solid part; the walls around it have the drag, the water in it is weight
        eachHollow(wd.bodyId(at0.slot), [&](const Hold& o) {
            const Submerged sub = submergedHull(viewOf(*o.hull), o.at, n, d);
            volume += sub.volume;
            moment += sub.center * sub.volume;
        });
        out.volume = volume; out.moment = moment; out.ma = ma; out.mi = mi;
    };
    auto waterAt = [&](const Visit& at0) {   // how the water around it moves
        const Body& b = wd.bodies[size_t(at0.slot)];
        const Floater* old = at0.old >= 0 ? &floaters2[size_t(at0.old)] : nullptr;
        Vec3 water = currentAt(b.x.x, b.x.z);
        int ci, cj;
        if (sea && !cellOf(b.x.x, b.x.z, ci, cj)) water = ocean.velocity(b.x.x, b.x.z, time, maxf(0.0f, at0.y0));
        if (old && old->found) water.y = clampf((at0.y0 + float(b.x.y - desc.origin.y) - old->level) / dt - at0.ax * b.v.x - at0.az * b.v.z, -4.0f, 4.0f) * 0.5f;
        return water;
    };

    auto forces = [&](const Visit& at0) {
        const int slot = at0.slot;
        Body& b = wd.bodies[size_t(slot)];
        const Floater* old = at0.old >= 0 ? &floaters2[size_t(at0.old)] : nullptr;
        const bool moves = at0.moves;
        const Aabb box = at0.box;
        const Vec3 mid = center(box);
        const float bodyVolume = at0.volume, cell = at0.cell, y0 = at0.y0, ax = at0.ax, az = at0.az;
        const float yc = float(b.x.y - desc.origin.y);
        Column* const mine = columns.data() + at0.first;
        const size_t mineCount = size_t(at0.last - at0.first);
        const Vec3 n = normalize(Vec3{-ax, 1, -az});

        // ---- what is under the plane
        Floater f;
        f.body = slot; f.id = wd.bodyId(slot);
        f.hump = at0.hump;
        f.level = y0 + yc; f.slopeX = ax; f.slopeZ = az;
        const Vec3 water = waterAt(at0);
        const Vec3 rel0 = b.v - water;
        Wetted fresh0;
        const Wetted* under0 = &wetted[size_t(&at0 - visits.data())];
        // Another body may have set the water going since then.
        if (!(under0->water.x == water.x && under0->water.y == water.y && under0->water.z == water.z)) { fresh0.water = water; wet(at0, fresh0); under0 = &fresh0; }
        Six k = under0->drag;          // implicit drag, about the centre of mass
        const float volume = under0->volume;
        const Vec3 moment = under0->moment;
        const Sym3 ma = under0->ma, mi = under0->mi;
        float crossSection = 0;
        // The plane is the water around; under the body the surface that includes the displaced volume counts:
        // it pushes back a body that dives faster than the water can leave, and it carries the waves away.
        float extraForce = 0;
        Vec3 extraTorque;
        float under = 0, waterline = 0;
        float line = 0, lineX = 0, lineZ = 0, lineXX = 0, lineZZ = 0, lineXZ = 0;
        for (size_t q = 0; q < mineCount; ++q) {
            const Column& c = mine[q];
            const float inPlane = clampf(c.level, c.lo, c.hi) - c.lo;
            under += inPlane;
            if (inPlane <= 0) continue;
            crossSection += cell;
            if (c.level < c.hi && c.level > c.lo) { line += 1; lineX += c.x; lineZ += c.z; lineXX += c.x * c.x; lineZZ += c.z * c.z; lineXZ += c.x * c.z; }
            float y;
            if (c.level >= c.hi || !p.pushWater || !levelAt(b.x.x + double(c.x), b.x.z + double(c.z), y)) continue;
            const float df = rho * g * cell * (clampf(y - yc - c.lo, 0.0f, 2 * (c.hi - c.lo)) - inPlane);
            extraForce += df;
            waterline += cell;
            extraTorque += cross(Vec3{c.x, 0, c.z}, Vec3{0, df, 0});
        }
        // The world moves the body in sub-steps with the force of the start of the step. The buoyancy is a spring; taken so
        // late it feeds every bob and roll by up to half its stiffness times dt. That much is braked, implicitly, and as much
        // again for the ripples that a real raft sends out and the grid is too coarse for: 1..2 % of the critical damping.
        if (moves && b.type == BodyType::Dynamic && line > 0) {
            const float a = rho * g * cell * dt;
            const int at3[3] = {1, 3, 5};     // up, about x, about z: a point (x, z) goes up with v.y - z w.x + x w.z
            const float m3[3][3] = {{line, -lineZ, lineX}, {-lineZ, lineZZ, -lineXZ}, {lineX, -lineXZ, lineXX}};
            for (int q = 0; q < 3; ++q) {
                for (int o = 0; o < 3; ++o) k.a[at3[q]][at3[o]] += a * m3[q][o];
                k.r[at3[q]] += a * m3[q][0] * water.y;
            }
        }
        f.share = minf(1.0f, volume / bodyVolume);
        f.found = volume > 0;
        f.asleep = !moves;
        if (!f.found) { floaters.push_back(f); return; }
        ++stats.bodies;
        const Vec3 centre = moment * (1.0f / volume);
        // Along the surface a body is pushed downhill. Where it moves the water, the slope is taken cell by cell
        // from the very surface its own hump pushes on, so both get the same momentum.
        Vec3 plain = n * (rho * g * volume / n.y);
        if (at0.hump.norm > 0) {
            // Through the filtered pressure, as the water feels the hump: so both get the same momentum.
            Vec3 slope;
            headsUnder(at0.hump);
            for (int32_t e = at0.firstUnder; e < at0.lastUnder; ++e) {
                const size_t c = size_t(humpCells[size_t(e)].cell);
                if (h[c] <= 0) continue;  // a splash may have taken the water since
                const float s = humpCells[size_t(e)].weight * at0.hump.norm;
                Vec3 q;
                slope += slopeUnder(c, q) * s;
                f.blurred += q * s;
            }
            // The blurred part is that of the last step. A force that comes late feeds the swing it should brake: carried on
            // to now by the change it just had.
            if (old && old->found && old->hump.norm > 0) slope += f.blurred - old->blurred;
            const float mean = slope.y;
            plain.x = -plain.y * clampf(slope.x, -1.5f, 1.5f); plain.z = -plain.y * clampf(slope.z, -1.5f, 1.5f);
            // up and down likewise: the level is the one the hump stands on
            const float hx = float(at0.hump.x - b.x.x), hz = float(at0.hump.z - b.x.z), wanted = rho * g * waterline * clampf(mean - yc - (y0 + ax * hx + az * hz), -1.0f, 1.0f);
            if (waterline > 0) extraForce = clampf(wanted, -plain.y, rho * g * (bodyVolume - volume));
        }
        const Vec3 lift = plain + Vec3{0, extraForce, 0};
        Vec3 liftTorque = cross(centre, plain) + extraTorque;
        // pressure on a ball goes through its centre, on a round rod through its axis: it can not spin them
        const Shape& only = wd.shapes[size_t(b.shape)];
        if (only.next < 0 && (only.c.type == ShapeType::Sphere || only.c.type == ShapeType::Capsule)) {
            const Vec3 through = cross(rotate(b.q, only.local.p), lift), e = rotate(b.q * only.local.q, Vec3{0, 1, 0});
            liftTorque = only.c.type == ShapeType::Sphere ? through : liftTorque - e * dot(liftTorque - through, e);
        }
        Vec3 hydro;                    // on the body, without the lift
        float braked = 0;              // its vertical part that the water feels as pressure: drag and slamming

        if (moves && b.type == BodyType::Dynamic && b.invMass > 0) {
            const float m = b.mass;
            const Vec3 weight = world.params.gravity * (m * b.gravityScale);
            const Sym3 inertia = turnedDiagonal(b.R, b.inertia);
            const float oldShare = old && old->found ? minf(1.0f, det::cbrt(maxf(old->share, 1e-6f)) / det::cbrt(maxf(f.share, 1e-6f))) : 0.0f;
            const Six drag = k;
            // Outside forces accelerate the carried water too. Applied ones are known. What contacts and joints did
            // shows in the difference to the velocity foretold in the last step: taken as lasting, so a moored or
            // lying body gets the full force of the water, and a kick is shared with the carried water one step late.
            Vec3 outside = b.force, outsideTurn = b.torque;
            if (old && old->solved) {
                outside += (b.v - old->v1) * (m / dt);
                outsideTurn += mul(inertia, b.w - old->w1) * (1.0f / dt);
            } else if (const Hold* held = lastOf(f.id)) {
                outside += (b.v - held->v1) * (m / dt);
                outsideTurn += mul(inertia, b.w - held->w1) * (1.0f / dt);
            }
            // Not when it turned round since: contacts that answer to what this very guess did take it to and fro, each time
            // stronger where the carried water weighs more than the body.
            f.kick = outside - b.force; f.kickTurn = outsideTurn - b.torque;
            if (old && dot(f.kick, old->kick) < 0) outside = b.force;
            if (old && dot(f.kickTurn, old->kickTurn) < 0) outsideTurn = b.torque;
            // carried water: what is new starts with the velocity of the water, the rest moves already
            const Sym3 kept = ma * oldShare, fresh = ma * (1 - oldShare);
            for (int q = 0; q < 6; ++q) { k.r[q] = drag.r[q] * dt; for (int o = 0; o < 6; ++o) k.a[q][o] = drag.a[q][o] * dt; }
            const Vec3 dp = (lift + weight + outside) * dt + b.v * m + mul(kept, b.v) + mul(fresh, water), dl = (liftTorque + outsideTurn) * dt + mul(inertia, b.w) + mul(mi, b.w) * oldShare;
            k.r[0] += dp.x; k.r[1] += dp.y; k.r[2] += dp.z; k.r[3] += dl.x; k.r[4] += dl.y; k.r[5] += dl.z;
            addSym(k, 0, Sym3{m, m, m, 0, 0, 0});
            addSym(k, 3, inertia);
            addSym(k, 0, ma);
            addSym(k, 3, mi);
            const bool loaded = vesselsOf(f.id, k);
            solveSix(k);
            const Vec3 v1{k.r[0], k.r[1], k.r[2]}, w1{k.r[3], k.r[4], k.r[5]};
            const Vec3 force = (v1 - b.v) * (m / dt) - weight - outside, torque = mul(inertia, w1 - b.w) * (1.0f / dt) - outsideTurn;
            if (finite(force) && finite(torque)) {
                // the last step's contacts are only a guess for this one
                const Vec3 guess = outside - b.force, guessTurn = outsideTurn - b.torque;
                f.v1 = v1 - guess * (dt / m);
                f.w1 = w1 - mul(turnedDiagonal(b.R, {b.inertia.x > 0 ? 1 / b.inertia.x : 0.0f, b.inertia.y > 0 ? 1 / b.inertia.y : 0.0f, b.inertia.z > 0 ? 1 / b.inertia.z : 0.0f}), guessTurn) * dt;
                f.solved = true;
                Vec3 inside, insideTurn;       // of the water in its hollows
                if (loaded) vesselsDone(f.id, v1, w1, dt, inside, insideTurn);
                if (!vessels.empty()) foretell(f.id, f.v1, f.w1);
                // slow at the turning point of a swing is not at rest
                // Up and down a stiff raft has that much a hair from its place, and bobs there for minutes: 4 mm are no reason.
                const Vec3 dv = v1 - b.v;
                const float bob = maxf(0.05f, 0.004f * rho * g * cell * line / (m + ma.yy)) * dt;
                if (dv.x * dv.x + dv.z * dv.z > 0.0025f * dt * dt || std::fabs(dv.y) > bob) b.sleepTime = 0;
                b.force += force;
                b.torque += torque;
                hydro = force - inside - lift;
                const float v6[6] = {v1.x, v1.y, v1.z, w1.x, w1.y, w1.z};
                braked = drag.r[1];
                for (int q = 0; q < 6; ++q) braked -= drag.a[1][q] * v6[q];
                braked -= mul(fresh, v1 - water).y / dt;
                f.out.force = force - inside;
                f.out.torque = torque - insideTurn;
            }
        } else if (b.type == BodyType::Kinematic) {
            Vec3 pushBack{k.r[0], k.r[1], k.r[2]};
            const float v[6] = {b.v.x, b.v.y, b.v.z, b.w.x, b.w.y, b.w.z};
            for (int q = 0; q < 6; ++q) { pushBack.x -= k.a[0][q] * v[q]; pushBack.y -= k.a[1][q] * v[q]; pushBack.z -= k.a[2][q] * v[q]; }
            hydro = pushBack;
            braked = pushBack.y;
        }
        f.out.found = true;
        f.out.submerged = f.share;
        f.out.volume = volume;
        f.out.buoyancy = lift;
        f.out.level = float(double(f.level));

        // ---- the water's share
        if (p.pushWater && under > 0) {
            const float speed2 = lengthSq(rel0);
            // pressure reaches the surface less and less from a deep body
            const float size = std::sqrt(maxf(crossSection, 1e-8f));
            const float below = maxf(0.0f, y0 - box.hi.y) / maxf(size, 1e-4f);
            float head = braked / (rho * g * maxf(crossSection, 1e-8f)) / (1.0f + below * below);
            head = clampf(head, -0.5f * speed2 / g, 10.0f);
            const bool stirs = moves && (speed2 > 4e-4f || lengthSq(b.w) > 4e-4f);
            const float share = 1.0f / float(mineCount);
            const Vec3 impulse = hydro * (-dt * share / rho);  // m^4/s per column
            const float most = std::sqrt(speed2);
            for (size_t e = 0; e < mineCount; ++e) {
                const Column& c = mine[e];
                if (clampf(c.level, c.lo, c.hi) <= c.lo) continue;
                const double x = b.x.x + double(c.x), z = b.x.z + double(c.z);
                if (moves) addLoad(x, z, 0, head * cell);
                int i, j;
                if (!stirs || !cellOf(x, z, i, j)) continue;
                wakeTile(i, j);
                const size_t q = at(i, j);
                const float depth = float(h[q]) * kMetre;
                if (depth < 0.02f) continue;
                const float per = 0.5f / (dx * dx * maxf(depth, 0.1f * dx));
                const float du = clampf(impulse.x * per, -most, most), dw = clampf(impulse.z * per, -most, most);
                if (h[q + 1] > 0) u[q] += du;
                if (h[q - 1] > 0) u[q - 1] += du;
                if (h[q + size_t(stride)] > 0) w[q] += dw;
                if (h[q - size_t(stride)] > 0) w[q - size_t(stride)] += dw;
            }
        }
        // ---- the air it tears in: a share of the power of its drag, against buoyancy over 30 cm. Below 0.8 m/s the surface stays whole.
        if (!air.empty() && moves && under > 0) {
            const float speed = length(rel0), across = std::sqrt(maxf(crossSection, 1e-8f)), below = maxf(0.0f, y0 - box.hi.y) / across;
            const float power = -dot(hydro, rel0) * clampf((speed - 0.8f) * 1.25f, 0.0f, 1.0f) / (1.0f + 16 * below * below);
            const float volumeOfAir = 0.1f * p.airShare * power * dt / (maxf(rho * g, 1e-3f) * 0.3f * float(mineCount));
            const int64_t each = power > 0 ? int64_t(minf(volumeOfAir / (dx * dx), 1.0f) * kAirUnits) : 0;
            int i, j;
            // in clumps, and the eddies carry it some way past the sides: not the outline of the hull in white
            const float reach = minf(0.3f, 0.3f * across);
            if (each > 0) for (size_t q = 0; q < mineCount; ++q) {
                const float sx = noise01(steps * 2, uint64_t(q)) + noise01(steps * 2, uint64_t(q) + 5000) - 1, sz = noise01(steps * 2 + 1, uint64_t(q)) + noise01(steps * 2 + 1, uint64_t(q) + 5000) - 1;
                if (!cellOf(b.x.x + double(mine[q].x + 1.5f * reach * sx), b.x.z + double(mine[q].z + 1.5f * reach * sz), i, j)) continue;
                const float part = churned(i, j);
                giveAir(i, j, int64_t(2 * part * float(each)), part);
            }
        }
        // ---- the bow wave of a fast body breaks up into drops, thrown ahead and to both sides
        if (p.bowSpray > 0 && !p.livingSpray && p.splashes && moves && under > 0 && y0 < box.hi.y) {
            const Vec3 ahead{rel0.x, 0, rel0.z};
            const float speed = length(ahead), power = -dot(hydro, rel0);
            if (speed > 2.5f && power > 0) {
                const Vec3 dir = ahead * (1 / speed), side{-dir.z, 0, dir.x};
                const float hx = 0.5f * (box.hi.x - box.lo.x), hz = 0.5f * (box.hi.z - box.lo.z), reach = std::fabs(dir.x) * hx + std::fabs(dir.z) * hz, wide = std::fabs(dir.z) * hx + std::fabs(dir.x) * hz;
                // drops leave with 0.6 of the speed; none larger than about 4 cm: what is more stays in the wave
                const int count = std::min(int(2 + 26 * clampf(p.quality, 0, 1) * minf(1.0f, wide)), desc.maxDrops - int(drops.size()));
                const float vol = minf(p.bowSpray * power * dt / maxf(0.18f * rho * speed * speed, 1e-3f), float(count) * 1.2e-4f) * minf(1.0f, (speed - 2.5f) * 0.4f);
                const double fx = b.x.x + double(0.5f * (box.hi.x + box.lo.x)) + double(dir.x * reach), fz = b.x.z + double(0.5f * (box.hi.z + box.lo.z)) + double(dir.z * reach);
                int64_t got = count > 0 ? takeAround(fx, fz, maxf(0.6f * wide, dx), int64_t(double(vol) / unitVolume())) : 0;
                const uint64_t seed = steps * 1000003u + uint64_t(slot) * 7919u;
                for (int q = 0; q < count && got > 0; ++q) {
                    const float r1 = 2 * noise01(seed, uint64_t(q) * 4) - 1, r2 = noise01(seed, uint64_t(q) * 4 + 1), r3 = noise01(seed, uint64_t(q) * 4 + 2), r4 = noise01(seed, uint64_t(q) * 4 + 3);
                    SprayDrop s;
                    s.units = int32_t(std::min<int64_t>(q + 1 < count ? int64_t(double(got) * double(2 * r4 * r4 + 0.33f) / double(count - q)) : got, std::min<int64_t>(got, 2000000000)));
                    if (s.units <= 0) continue;
                    got -= s.units;
                    s.radius = det::cbrt(float(double(s.units) * unitVolume() * 0.2387324146));
                    s.position = {fx + double(side.x * r1 * wide), desc.origin.y + double(f.level) + double(0.03f + s.radius), fz + double(side.z * r1 * wide)};
                    s.velocity = dir * (speed * (0.15f + 0.45f * r2)) + side * (speed * r1 * (0.2f + 0.3f * r3)) + Vec3{0, speed * (0.10f + 0.40f * r3 * (0.4f + 0.6f * r2)), 0};
                    drops.push_back(s);
                }
                if (got > 0) { int i, j; if (cellOf(fx, fz, i, j)) got -= give(i, j, got); inflow -= got; }
            }
        }
        // ---- falling in
        const float entry = -dot(rel0, n);
        if (p.splashes && moves && entry > 1.0f && (!old || !old->found) && f.share < 0.95f && splashes.size() < kSplashes) {
            const float footprint = cell * float(mineCount);
            const float size = std::sqrt(maxf(footprint, 1e-6f));
            if (entry * entry > 0.5f * g * size) {
                SplashEvent e;
                e.position = {b.x.x + double(mid.x), desc.origin.y + double(f.level), b.x.z + double(mid.z)};
                e.speed = entry;
                if (p.livingSpray) e.slide = {b.v.x, 0, b.v.z};
                e.size = size;
                e.body = wd.bodyId(slot);
                e.level = f.level;
                splashes.push_back(e);
            }
        }
        floaters.push_back(f);
    };

    // The awake ones, and those that fell asleep in the water: they still displace it.
    size_t o = 0;
    auto oldOf = [&](int slot) -> const Floater* {
        while (o < floaters2.size() && floaters2[o].body < slot) ++o;
        return o < floaters2.size() && floaters2[o].body == slot ? &floaters2[o] : nullptr;
    };
    // first look for sleepers whose water changed: they wake up now
    for (const Floater& f : floaters2) {
        if (!f.found || size_t(f.body) >= wd.bodies.size()) continue;
        const Body& b = wd.bodies[size_t(f.body)];
        if (!b.alive || b.awake >= 0 || b.type != BodyType::Dynamic) continue;
        float y;
        const bool wet = levelAnywhere(b.x.x, b.x.z, y);
        const Vec3 c = currentAt(b.x.x, b.x.z);
        if (!wet || std::fabs(y - f.level) > 0.01f + 0.02f * dx || lengthSq(c) > 0.01f) wd.wakeBody(f.body);
    }
    auto& list = wd.list2;  // scratch of the world, free between steps
    list.assign(wd.awakeBodies.begin(), wd.awakeBodies.end());
    for (const Floater& f : floaters2)
        if (f.found && size_t(f.body) < wd.bodies.size() && wd.bodies[size_t(f.body)].alive && wd.bodies[size_t(f.body)].awake < 0) list.push_back(f.body);
    std::sort(list.begin(), list.end());
    list.erase(std::unique(list.begin(), list.end()), list.end());
    asked.clear();
    for (int32_t slot : list) {
        const Body& b = wd.bodies[size_t(slot)];
        if (!b.alive || b.type == BodyType::Static || b.shape < 0) continue;
        const Floater* old = oldOf(slot);
        asked.push_back({slot, old ? int32_t(old - floaters2.data()) : -1});
    }
    // Side by side, a few bodies in a piece; put together in their order.
    constexpr int kTogether = 4;
    const int pieces = (int(asked.size()) + kTogether - 1) / kTogether;
    if (looked.size() < size_t(pieces)) looked.resize(size_t(pieces));
    const auto lookAt = [&](int c, int from, int to, int) {
        Looked& mine = looked[size_t(c)];
        mine.columns.clear(); mine.visits.clear();
        for (int q = from; q < to; ++q) look(asked[size_t(q)].first, asked[size_t(q)].second, wd.bodies[size_t(asked[size_t(q)].first)].awake >= 0, mine);
    };
    if (sea) for (int c = 0; c < pieces; ++c) lookAt(c, c * kTogether, std::min((c + 1) * kTogether, int(asked.size())), 0);   // it may ask the ground of the caller
    else jobs->chunks(int(asked.size()), kTogether, lookAt, "water: columns of bodies");
    for (int c = 0; c < pieces; ++c) {
        const int32_t first = int32_t(columns.size());
        columns.insert(columns.end(), looked[size_t(c)].columns.begin(), looked[size_t(c)].columns.end());
        for (Visit v : looked[size_t(c)].visits) { v.first += first; v.last += first; visits.push_back(v); }
    }
    list.clear();
    clearLoads();
    clearHulls();
    for (const Visit& v : visits) addHull(v, world);
    if (p.pushWater)
        for (Visit& v : visits) {
            // Displaced is what is below the slow mean level, not below the waves: the hump then depends on the
            // place of the body alone, and body and waves exchange energy without gaining any.
            const Body& b = wd.bodies[size_t(v.slot)];
            const float yc = float(b.x.y - desc.origin.y);
            float calm = 0, deepSum = 0;
            int wet = 0;
            for (int32_t q = v.first; q < v.last; ++q) {
                int i, j;
                if (!cellOf(b.x.x + double(columns[size_t(q)].x), b.x.z + double(columns[size_t(q)].z), i, j)) continue;
                const size_t c = at(i, j);
                if (calmDepth(c) > 0) { calm += rest[c]; deepSum += rest[c] - float(this->b[c]) * kMetre; ++wet; }
            }
            if (!wet) continue;
            const float level = calm / float(wet) - yc;
            float sum = 0, mx = 0, mz = 0, xx = 0, xz = 0, zz = 0;
            for (int32_t q = v.first; q < v.last; ++q) {
                const Column& c = columns[size_t(q)];
                const float in = clampf(level, c.lo, c.hi) - c.lo;
                if (in <= 0) continue;
                sum += in; mx += in * c.x; mz += in * c.z; xx += in * c.x * c.x; xz += in * c.x * c.z; zz += in * c.z * c.z;
            }
            if (!(sum > 0)) continue;
            // The water next to a body gives way at once (pressure, not gravity, moves it): the hump is wider than
            // the body, and the deeper the body the wider.
            const float k = 1.0f / sum, over = maxf(0.0f, level - v.box.hi.y), margin = 1.5f * dx + over;
            mx *= k; mz *= k;
            xx = 6 * (xx * k - mx * mx) + margin * margin; zz = 6 * (zz * k - mz * mz) + margin * margin; xz = 6 * (xz * k - mx * mz);
            const float det = 1.0f / maxf(xx * zz - xz * xz, 1e-12f);
            Hump& u = v.hump;
            u.x = b.x.x + double(mx); u.z = b.x.z + double(mz);
            u.reachX = std::sqrt(maxf(xx, 0.0f)); u.reachZ = std::sqrt(maxf(zz, 0.0f));
            u.xx = zz * det; u.zz = xx * det; u.xz = -xz * det;
            u.near = clampf(1.5f - 2 * over / maxf(minf(v.box.hi.x - v.box.lo.x, v.box.hi.z - v.box.lo.z), 1e-3f), 0.0f, 1.0f);
            float all = 0;
            v.firstUnder = int32_t(humpCells.size());
            eachUnder(u, [&](size_t c, int, float s) { all += s; humpCells.push_back({int32_t(c), s}); });
            v.lastUnder = int32_t(humpCells.size());
            if (!(all > 0)) continue;
            u.norm = 1.0f / all;
            const float head = u.head = sum * v.cell * u.norm / (dx * dx);
            // No cell gives away more water than it has in calm; what is missing there the others give, so that the push stays
            // that of the whole volume. (Cut off instead, it did work that the body did not do, and rafts rocked for ever.)
            float more = head;
            const auto push = [&](float& full, float& open) {
                full = open = 0;
                for (int32_t q = v.firstUnder; q < v.lastUnder; ++q) {
                    const float s = humpCells[size_t(q)].weight, most = calmDepth(size_t(humpCells[size_t(q)].cell));
                    if (more * s > most) full += most; else open += s;
                }
            };
            float full, open;
            for (int n = 0; n < 6; ++n) {
                push(full, open);
                if (full == 0 || open <= 0) break;
                const float next = minf((head * all - full) / open, 8 * head);
                if (!(next > 1.001f * more)) break;
                more = next;
            }
            // Small waves run into the place of a hull as if it were a hole. No bore, so no foam, unless hull and water pass
            // each other: all of it from 1.3 m/s on.
            float still = 0;
            if (!stands.empty()) {
                float ux = 0, uz = 0;
                for (int32_t q = v.firstUnder; q < v.lastUnder; ++q) { const size_t c = size_t(humpCells[size_t(q)].cell); ux += this->u[c]; uz += this->w[c]; }
                const float n = 1.0f / float(v.lastUnder - v.firstUnder), ex = b.v.x - ux * n, ez = b.v.z - uz * n;
                still = clampf(1.3f - std::sqrt(ex * ex + b.v.y * b.v.y + ez * ez), 0.0f, 1.0f);
            }
            for (int32_t q = v.firstUnder; q < v.lastUnder; ++q) {
                const size_t c = size_t(humpCells[size_t(q)].cell);
                if (still > 0) stands[c] = maxf(stands[c], still);
                const float add = minf(more * humpCells[size_t(q)].weight, calmDepth(c));
                if (disp[c] == 0 && load[c] == 0) touched.push_back(int32_t(c));
                disp[c] += add;
                load[c] += add;
                rowLoaded[(c / size_t(stride) - 1) / size_t(kTile)] = 1;
            }
            if (v.moves && v.old >= 0 && floaters2[size_t(v.old)].hump.head > 0) {
                // In water deeper than the body is wide the flow around it is quick and local; in shallow water it
                // has to pass as waves. The rest that stays behind makes the wake.
                const Hump& was = floaters2[size_t(v.old)].hump;
                const float deep = maxf(0.0f, deepSum / float(wet)), size = std::sqrt(sum * v.cell / maxf(maxf(level - v.box.lo.y, 0.0f), 1e-3f));
                const double ax = u.x - was.x, az = u.z - was.z;
                // full from a Froude number of 1/2 of its size on
                const float round = p.bowWave * u.near * clampf(4 * (b.v.x * b.v.x + b.v.z * b.v.z) / (g * size), 0.0f, 1.0f);
                if (ax * ax + az * az > 1e-12 && ax * ax + az * az < 4.0 * double(u.reachX * u.reachX + u.reachZ * u.reachZ)) carryDip(was, v, 0.9f * deep / (deep + 0.3f * size) * (1 - round), g);
            }
        }
    wetted.resize(visits.size());
    jobs->chunks(int(visits.size()), kTogether, [&](int, int from, int to, int) {
        for (int q = from; q < to; ++q) { wetted[size_t(q)].water = waterAt(visits[size_t(q)]); wet(visits[size_t(q)], wetted[size_t(q)]); }
    }, "water: wetted faces");
    for (const Visit& v : visits) {
        forces(v);
        // a sleeper keeps the level it fell asleep with, and reports the forces that hold it there
        const Floater* old = v.old >= 0 ? &floaters2[size_t(v.old)] : nullptr;
        if (!old || v.moves || floaters.empty() || floaters.back().body != v.slot) continue;
        if (old->asleep) floaters.back().level = old->level;
        floaters.back().out = old->out;
    }
}

Vec3 WaterSurface::addWheel(const DVec3& hub, Vec3 axle, float radius, float width, float spin, Vec3 v, float dt, float* torque) {
    if (torque) *torque = 0;
    Data& d = *d_;
    if (!(radius > 0 && radius < 100 && width > 0 && width < 100 && dt > 0 && dt < 1) || !std::isfinite(spin) || !finite(v) || !finite(axle)) return {};
    if (!std::isfinite(hub.x) || !std::isfinite(hub.y) || !std::isfinite(hub.z)) return {};
    int i, j;
    float y;
    if (!d.cellOf(hub.x, hub.z, i, j) || d.h[d.at(i, j)] <= 0 || !d.levelAt(hub.x, hub.z, y)) return {};
    const float rho = maxf(params.density, 1.0f), g = maxf(params.gravity, 0.1f);
    // The tyre is full of air and floats, on a rim that lets the water through: 0.6 of the cylinder with a rim of 0.63 of its
    // radius. How much of it is under water goes with the depth as 3 t^2 - 2 t^3, a little off a disc (0.5 +- 0.05).
    const float upright = std::sqrt(maxf(0.0f, 1 - axle.y * axle.y)), half = radius * upright + 0.5f * width * std::fabs(axle.y);
    const float t = clampf((y - float(hub.y - d.desc.origin.y) + half) / (2 * half), 0, 1);
    const float rises = -0.5f * rho * 0.8f * (2 * radius * width * upright + 3.14159265f * radius * radius * std::fabs(axle.y)) * t * std::fabs(v.y) * v.y;   // and up and down it is a plate
    const Vec3 lift{0, rho * g * 0.6f * 3.14159265f * radius * radius * width * t * t * (3 - 2 * t) + (std::isfinite(rises) ? clampf(rises, -1e5f, 1e5f) : 0.0f), 0};
    const Vec3 ahead0{-axle.z, 0, axle.x};   // axle x up, level
    if (!(lengthSq(ahead0) > 0.04f)) return lift;   // it lies on its side
    const Vec3 ahead = normalize(ahead0), side = normalize(Vec3{axle.x, 0, axle.z});
    const float low = float(hub.y - d.desc.origin.y) - radius, sink = minf(y - maxf(low, float(d.b[d.at(i, j)]) * kMetre), 2 * radius);
    if (!(sink > 0.005f)) return lift;
    const float chord = 2 * std::sqrt(maxf(0.0f, minf(sink, radius) * (2 * radius - minf(sink, radius))));
    const Vec3 rel = v - d.currentAt(hub.x, hub.z);
    const float along = clampf(dot(rel, ahead), -60, 60), across = clampf(dot(rel, side), -60, 60), tread = clampf(spin * radius, -100, 100), slip = along - tread;
    // Through the water like a plate of its own outline. The tread drags along what it slides over: friction over the wetted arc,
    // whose horizontal part is its chord. Under water the arc closes and only the arch over the wheel, which keeps the upper half
    // out of the stream, leaves a push. 0.02: between a rough drum (0.01) and paddles; chosen, not measured.
    const float bite = sink <= radius ? chord : maxf(2 * std::sqrt(maxf(0.0f, sink * (2 * radius - sink))), 0.5f * radius);
    const float pull = -0.5f * rho * 0.02f * width * bite * std::fabs(slip) * slip;
    const float fa = -0.5f * rho * 0.8f * width * sink * std::fabs(along) * along + pull;
    if (torque) *torque = -pull * radius;
    const float fs = -0.5f * rho * 0.7f * chord * sink * std::fabs(across) * across;
    const Vec3 force = ahead * fa + side * fs;
    const float reach = maxf(radius, d.dx), top = maxf(std::fabs(along) + std::fabs(across), std::fabs(slip));
    Vec3 dv = force * (-dt / (rho * maxf(sink, 0.05f) * reach * reach));
    const float most = 0.3f * top;
    if (lengthSq(dv) > most * most) dv = normalize(dv) * most;
    push(hub.x, hub.z, reach, dv);
    const float fast = maxf(top, std::fabs(tread));
    if (fast < 0.8f) return force + lift;
    const float power = std::fabs(fa * along) + std::fabs(fs * across) + 0.075f * rho * width * chord * slip * slip * std::fabs(slip);
    d.giveAirAround(hub.x, hub.z, reach, 0.1f * params.airShare * power * minf(1.0f, (fast - 0.8f) * 1.25f) * dt / (rho * g * 0.3f));
    const bool sheets = params.livingSpray && params.splashes;
    if (sheets) d.wheelSheets(params, hub, ahead, side, radius, width, sink, y, along, v, std::fabs(fa * along), dt);
    const int count = std::min(sheets ? 1 : int(1 + 5 * clampf(params.quality, 0, 1)), d.desc.maxDrops - int(d.drops.size()));
    if (!params.splashes || fast < 1.5f || count <= 0 || (sheets && std::fabs(tread) <= maxf(1.5f, 0.5f * std::fabs(along)))) return force + lift;
    // a film of 1.5 mm goes round with the tread and leaves behind; the wheel ploughs 2 % of its way through the water aside
    const float volume = (0.0015f * width * std::fabs(tread) + (sheets ? 0.0f : 0.02f) * width * sink * std::fabs(along)) * dt;
    int64_t got = d.takeAround(hub.x, hub.z, reach, int64_t(double(minf(volume, float(count) * 1.2e-4f)) / d.unitVolume()));
    const uint64_t seed = d.steps * 1000003u + uint64_t(int64_t(hub.x * 64)) * 7919u + uint64_t(int64_t(hub.z * 64)) * 104729u;
    const float turn = tread < 0 ? -1.0f : 1.0f;
    for (int q = 0; q < count && got > 0; ++q) {
        const float r1 = 2 * noise01(seed, uint64_t(q) * 4) - 1, r2 = noise01(seed, uint64_t(q) * 4 + 1), r3 = noise01(seed, uint64_t(q) * 4 + 2), r4 = noise01(seed, uint64_t(q) * 4 + 3);
        SprayDrop s;
        s.units = int32_t(std::min<int64_t>(q + 1 < count ? int64_t(double(got) * double(2 * r4 * r4 + 0.33f) / double(count - q)) : got, std::min<int64_t>(got, 2000000000)));
        if (s.units <= 0) continue;
        got -= s.units;
        s.radius = det::cbrt(float(double(s.units) * d.unitVolume() * 0.2387324146));
        const double level = d.desc.origin.y + double(y) + double(0.02f + s.radius);
        if (q % 2 == 0 && std::fabs(tread) > 0.5f * std::fabs(along)) {   // from the tread, somewhere between where it leaves the water and the height of the hub
            const float up = 0.35f + 0.6f * r2, back = std::sqrt(1 - up * up);
            const Vec3 from = ahead * (-turn * radius * up) + side * (0.5f * width * r1);
            s.position = {hub.x + double(from.x), std::max(level, hub.y - double(radius * back)), hub.z + double(from.z)};
            s.velocity = v + ahead * (-tread * back * (0.6f + 0.3f * r3)) + Vec3{0, std::fabs(tread) * up * (0.6f + 0.3f * r3), 0};
            if (sheets) { s.fine = 0.0012f + 0.0025f * r4; s.spread = 0.07f; s.loose = 0.07f * std::fabs(tread); }   // off a tread it comes as drops
        } else {   // ploughed aside
            const float s1 = r1 < 0 ? -1.0f : 1.0f;
            s.position = {hub.x + double(side.x * s1 * 0.6f * width), level, hub.z + double(side.z * s1 * 0.6f * width)};
            s.velocity = v * 0.4f + side * (s1 * fast * (0.15f + 0.35f * r2)) + Vec3{0, fast * (0.10f + 0.30f * r3), 0};
        }
        d.drops.push_back(s);
    }
    if (got > 0) d.inflow -= got - d.give(i, j, got);
    return force + lift;
}

WaterSurface::BodyWater WaterSurface::bodyWater(int body) const {
    const int slot = slotOf(body);
    if (body < 0) return {};
    auto it = std::lower_bound(d_->floaters.begin(), d_->floaters.end(), slot, [](const Data::Floater& f, int s) { return f.body < s; });
    return it != d_->floaters.end() && it->id == body ? it->out : BodyWater{};
}

// ---------------------------------------------------------------- splashes

// Takes up to `units` out of the cells around a point, more from the middle; returns what was taken.
int64_t WaterSurface::Data::takeAround(double x, double z, float radius, int64_t units) {
    if (units <= 0) return 0;
    const double r = std::max(double(radius), 0.75 * double(dx));
    const int i0 = std::max(0, int(std::floor((x - r - left()) / double(dx)))), i1 = std::min(nx - 1, int(std::floor((x + r - left()) / double(dx))));
    const int j0 = std::max(0, int(std::floor((z - r - top()) / double(dx)))), j1 = std::min(nz - 1, int(std::floor((z + r - top()) / double(dx))));
    float sum = 0;
    int64_t got = 0;
    for (int pass = 0; pass < 2; ++pass) {
        for (int j = j0; j <= j1; ++j)
            for (int i = i0; i <= i1; ++i) {
                const double a = left() + (double(i) + 0.5) * double(dx) - x, b2 = top() + (double(j) + 0.5) * double(dx) - z;
                const float s = 1.0f - float((a * a + b2 * b2) / (r * r));
                if (s <= 0) continue;
                const size_t c = at(i, j);
                if (pass == 0) { sum += s; continue; }
                const int64_t part = std::min(int64_t(double(units) * double(s / sum)), int64_t(h[c] / 3));  // never more than a third
                h[c] -= int32_t(part);
                got += part;
                wakeTile(i, j);
            }
        if (!(sum > 0)) return 0;
    }
    return got;
}

// `units` of water as `count` drops from around `at`. tip > 0: a jet, the drops share the speeds from
// slow to `tip` along `mean`; else a crown with speed |mean| up and `jitter` outwards.
void WaterSurface::Data::throwDrops(const DVec3& where, float spread, Vec3 mean, float jitter, int64_t units, int count, uint64_t seed, float tip) {
    count = std::min(count, desc.maxDrops - int(drops.size()));
    if (units <= 0) return;
    int64_t left64 = units;
    if (count <= 0) { int i, j; if (cellOf(where.x, where.z, i, j)) left64 -= give(i, j, units); inflow -= left64; return; }
    for (int q = 0; q < count; ++q) {
        SprayDrop s;
        // a jet is thick below and thin at the tip
        const float up = (float(q) + 0.5f) / float(count), thick = tip > 0 ? 0.05f + 2.85f * (1 - up) * (1 - up) : 1.0f;  // mean 1
        const int64_t part = q + 1 < count ? std::min(left64, int64_t(double(units) * double(thick) / double(count))) : left64;
        left64 -= part;
        s.units = int32_t(std::min<int64_t>(part, 2000000000));
        if (part > s.units) inflow -= part - s.units;  // only for absurdly small cells
        if (s.units <= 0) continue;
        s.radius = det::cbrt(float(double(s.units) * unitVolume() * 0.2387324146));
        const float a = 6.2831853f * noise01(seed, uint64_t(q) * 4 + 1), r = std::sqrt(noise01(seed, uint64_t(q) * 4 + 2)), e = noise01(seed, uint64_t(q) * 4 + 3);
        float sn, cs;
        det::sincos(a, sn, cs);
        if (tip > 0) {
            const float t = (float(q) + 0.5f) / float(count), v = tip * (0.2f + 0.8f * t * t * t);
            const Vec3 side{cs * r, 0, sn * r};
            s.position = moved(where, side * (spread * 0.3f * (1 - 0.7f * t)) + Vec3{0, 0.02f + s.radius + spread * t, 0});
            s.velocity = mean * v + side * (jitter * v);
        } else {
            const Vec3 side{cs, 0, sn};
            s.position = moved(where, side * spread + Vec3{0, 0.02f + s.radius, 0});
            s.velocity = mean * (0.4f + 0.8f * e) + side * (jitter * (0.5f + 0.8f * r));
        }
        drops.push_back(s);
    }
}

void WaterSurface::Data::splashStep(const WaterParams& p, World* world, float dt) {
    const float g = maxf(p.gravity, 0.01f);
    size_t kept = 0;
    for (size_t q = 0; q < splashes.size(); ++q) {
        SplashEvent e = splashes[q];
        if (e.thrown) continue;  // was shown for one step
        const uint64_t seed = steps * 1000003u + uint64_t(q);
        const double toUnit = 1.0 / unitVolume();
        const float area = e.size * e.size;
        if (e.age == 0 && p.crown > 0 && p.quality > 0.1f) {
            const float fr = e.speed * e.speed / (g * e.size);
            // a crown stands around what falls straight down; one that slides in throws it forward, and that are the sheets
            const float down = e.speed * e.speed / (e.speed * e.speed + lengthSq(e.slide));
            const float vol = 0.03f * p.crown * area * e.size * minf(1.0f, fr * 0.2f) * down;
            // It rises while the body goes in, which the water slows down: for about 1.8 size / speed. What is through in a step or two is only a burst.
            const float lasts = minf(1.8f * e.size / e.speed, 0.2f) / dt;
            const bool grows = p.livingSpray && lasts > 2.7f;
            const int64_t got = grows ? 0 : takeAround(e.position.x, e.position.z, 0.5f * e.size + dx, int64_t(double(vol) * toUnit));
            if (grows) {
                e.crown = 2 * vol; e.rows = std::clamp(int(lasts + 0.5f), 3, 12);
                e.around = std::clamp(int(3.6f * e.size / (0.35f * dx * float(sheetStride(p.quality)))), 8, 48);
            } else if (p.livingSpray) crownBurst(p, e, got, seed);
            else throwDrops(e.position, 0.55f * e.size, {0, 0.55f * e.speed, 0}, 0.3f * e.speed, got, int(8 + 40 * p.quality * minf(1.0f, fr * 0.1f)), seed, 0);
            if (!grows) giveAirAround(e.position.x, e.position.z, 0.8f * e.size + dx, p.airShare * 0.4f * area * e.size * minf(1.0f, fr * 0.2f) * down);
        }
        // A small thing that hits fast, as a shot: its cavity tears open and shuts at once. Crown and column, with a
        // twentieth of its energy of flight (tuned), which it gives up for them.
        if (e.age == 0 && p.livingSpray && p.crown > 0 && world && e.size < 1.2f && world->alive(e.body) && world->mass(e.body) > 0 && world->mass(e.body) < 200) {   // not a car, of which first only the nose goes in
            const Vec3 v = world->linearVelocity(e.body);
            const float speed = length(v), some = clampf((speed - 20) * (1 / 15.0f), 0, 1), share = 0.05f * some;
            if (share > 0) {
                const float energy = share * 0.5f * world->mass(e.body) * speed * speed;
                if (burst(p, e.position, e.level, maxf(1.5f * e.size, 4 * dx), energy, Vec3{v.x, 0, v.z} * 0.12f) > 0) world->setLinearVelocity(e.body, v * std::sqrt(1 - share));
            }
        }
        if (e.age < e.rows) crownRow(e, world, dt);
        // the water beside it is beaten white at once; the sheet above leaves without that air
        if (e.age < e.rows) giveAirAround(e.position.x, e.position.z, 0.8f * e.size + dx, p.airShare * 6 * e.crown / float(e.rows));
        ++e.age;
        const float age = float(e.age) * dt;
        // closing time of the cavity of a disc: 2.09 sqrt(D / 2g) fits the 70 ms of the 22 mm disc in Gekle & Gordillo
        const float closes = 2.09f * std::sqrt(e.size / (2 * g));
        bool fire = false;
        if (e.size >= 2.5f * dx) {  // the grid sees the cavity
            const double r = double(maxf(1.1f * e.size, 1.5f * dx));
            const int i0 = std::max(0, int(std::floor((e.position.x - r - left()) / double(dx)))), i1 = std::min(nx - 1, int(std::floor((e.position.x + r - left()) / double(dx))));
            const int j0 = std::max(0, int(std::floor((e.position.z - r - top()) / double(dx)))), j1 = std::min(nz - 1, int(std::floor((e.position.z + r - top()) / double(dx))));
            float deep = 0, vol = 0;
            for (int j = j0; j <= j1; ++j)
                for (int i = i0; i <= i1; ++i) {
                    const double a = left() + (double(i) + 0.5) * double(dx) - e.position.x, b2 = top() + (double(j) + 0.5) * double(dx) - e.position.z;
                    if (a * a + b2 * b2 > r * r) continue;
                    const size_t c = at(i, j);
                    const float dip = e.level - surfaceUnits(c) - disp[c];
                    if (dip > 0) { deep = maxf(deep, dip); vol += dip * dx * dx; }
                }
            e.cavityDepth = maxf(e.cavityDepth, deep);
            e.cavityVolume = maxf(e.cavityVolume, vol);
            fire = age > 0.5f * closes && vol < 0.35f * e.cavityVolume;
        } else if (age >= closes) {  // too small for the grid: estimated from the impact
            e.cavityDepth = minf(0.5f * e.speed * closes, 4 * e.size);
            e.cavityVolume = 0.5f * area * e.cavityDepth;
            fire = true;
        }
        // No jet while something still stands or floats in the hole: the water closes against it.
        if (int i, j; fire && p.livingSpray && !hullAt.empty() && cellOf(e.position.x, e.position.z, i, j) && hullAt[at(i, j)] >= 0) {
            giveAirAround(e.position.x, e.position.z, e.size, p.airShare * e.cavityVolume);
            continue;
        }
        if (fire && e.cavityDepth > 0.1f * e.size && p.jetSpeed > 0) {
            // q^2 = g H; speeds along the jet v = tip (0.2 + 0.8 s^3), mean of v^2 = 0.211 tip^2
            const float wall = std::sqrt(g * e.cavityDepth), tip = p.jetSpeed * wall;
            const float energy = p.jetEnergy * 0.5f * g * e.cavityVolume * e.cavityDepth;  // per density
            const float vol = minf(energy / (0.5f * 0.211f * tip * tip), 0.5f * e.cavityVolume);
            const int64_t got = takeAround(e.position.x, e.position.z, 0.6f * e.size, int64_t(double(vol) * toUnit));
            // the jet runs on the energy of the closing flow, which must not also pile up a needle of a cell or two
            const float calmer = std::sqrt(maxf(0.0f, 1.0f - 2 * p.jetEnergy));
            const double r = double(maxf(e.size, dx));
            for (int j = std::max(1, int((e.position.z - r - top()) / double(dx))); j <= std::min(nz - 2, int((e.position.z + r - top()) / double(dx))); ++j)
                for (int i = std::max(1, int((e.position.x - r - left()) / double(dx))); i <= std::min(nx - 2, int((e.position.x + r - left()) / double(dx))); ++i) { const size_t c = at(i, j); u[c] *= calmer; w[c] *= calmer; }
            const int count = int(6 + 60 * clampf(p.quality, 0, 1));
            DVec3 from = e.position;
            float y;
            if (levelAt(from.x, from.z, y)) from.y = desc.origin.y + double(y);
            throwDrops(from, 0.5f * e.size, {0, 1, 0}, 0.06f, got, count, seed ^ 0x5bd1e995u, tip);
            giveAirAround(e.position.x, e.position.z, e.size, p.airShare * e.cavityVolume);  // the cavity shuts over a part of its air
            e.jetSpeed = tip;
            e.jetVolume = float(double(got) * unitVolume());
            e.thrown = true;
        }
        if ((fire && !e.thrown) || age > 6.0f) continue;
        splashes[kept++] = e;
    }
    splashes.resize(kept);
}

// ---------------------------------------------------------------- boats

void driveBoat(const BoatDef& def, BoatState& st, World& world, WaterSurface& water, float dt) {
    st.thrust = st.rudderForce = {};
    st.propellerInWater = false;
    if (!world.alive(def.body) || !(dt > 0)) return;
    const Quat q = world.rotation(def.body);
    const DVec3 at = moved(world.worldPosition(def.body), rotate(q, def.propeller));
    const WaterSample s = water.sample(at.x, at.z);
    if (!s.wet || at.y > s.surface || at.y < s.surface - double(s.depth) - 0.5) return;
    st.propellerInWater = true;
    const float throttle = clampf(st.throttle, -1, 1), turn = clampf(st.rudder, -1, 1) * def.maxRudder;
    const Vec3 ahead = rotate(q, Vec3{0, 0, 1}), side = rotate(q, Vec3{1, 0, 0});
    const Vec3 flow = world.velocityAt(def.body, at) - s.velocity;
    const float v = dot(flow, ahead), rho = water.params.density;
    // thrust falls to nothing at the pitch speed; half of it astern
    const float pull = throttle * def.maxThrust * (throttle > 0 ? 1.0f : 0.5f) * clampf(1.0f - v * (throttle > 0 ? 1.0f : -1.0f) / maxf(def.pitchSpeed, 0.1f), 0.0f, 1.0f);
    st.thrust = ahead * pull;
    // the rudder stands in the wash of the screw: v^2 + 2 T / (rho A), momentum theory with a disc of the rudder's size
    const float wash = pull > 0 ? 2 * pull / (rho * maxf(def.rudderArea, 1e-3f) * 2.0f) : 0.0f;
    const float speed2 = v * v + wash;
    if (speed2 > 1e-4f) {
        const float drift = det::atan2(dot(flow, side), maxf(std::fabs(v), 0.3f));
        const float attack = clampf(turn + drift, -0.6f, 0.6f);  // stalls about there
        st.rudderForce = side * (-0.5f * rho * def.rudderArea * 4.0f * attack * speed2 * (v < -0.1f && pull <= 0 ? -1.0f : 1.0f));
        const float cap = world.mass(def.body) * 5.0f;
        const float f = length(st.rudderForce);
        if (f > cap) st.rudderForce = st.rudderForce * (cap / f);
    }
    if (pull != 0 || lengthSq(st.rudderForce) > 0) world.applyForce(def.body, st.thrust + st.rudderForce, at);
    // the wake: the water gets the opposite momentum
    const float depth = maxf(minf(s.depth, 2.0f), 0.1f), r = maxf(water.cell() * 1.5f, 0.5f);
    const Vec3 dv = (st.thrust + st.rudderForce) * (-dt / (rho * depth * 1.5708f * r * r));
    water.push(at.x, at.z, r, {clampf(dv.x, -1, 1), 0, clampf(dv.z, -1, 1)});
}

}  // namespace d3::phys::dim3
