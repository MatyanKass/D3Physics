// D3 Physics 3D: Flux - shadow tables.
//
// A table is a square window of cells seen from the light. Every shape is drawn into it on its own:
// for each cell of the window its box covers, entry and exit of the line of sight come from a closed
// formula, four cells at a time. Stored is the middle between entry and exit (A. Woo's midpoint
// shadow map): the lit side of a body lies clearly in front of it, so nothing shades itself.
// Meshes have no inside: their cells hold the depth of the skin itself, and the last bit of the number says
// so. Whether a surface close behind such a skin is the skin or something in its shadow cannot be told from
// the table; look() then asks for a short exact line.
// Glass has its own depth and a tint by the true length of the way through it (Beer-Lambert).
#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdlib>
#include <cstring>

#include "flux_impl.h"

namespace d3::phys::dim3::flux {

using namespace d3::simd;

static constexpr float kFar = 1e30f;
static constexpr float kDeepest = 2.0f;  // m: the middle of a very thick body is taken this deep

static F4 whole(F4 v) {  // the last bit cleared: not a skin
    constexpr float mask = std::bit_cast<float>(0xFFFFFFFEu);
    return {(M4{v.v} & M4{splat(mask).v}).v};
}
static float skin(float v) { return std::bit_cast<float>(std::bit_cast<uint32_t>(v) | 1u); }
static bool isSkin(float v) { return std::bit_cast<uint32_t>(v) & 1u; }

static uint32_t packTint(F4 v) {
    alignas(16) float t[4];
    store(t, clamp(v, zero(), splat(1.0f)) * splat(255.0f) + splat(0.5f));
    return uint32_t(t[0]) | (uint32_t(t[1]) << 8) | (uint32_t(t[2]) << 16) | (uint32_t(t[3]) << 24);
}
static F4 unpackTint(uint32_t v) {
    return set(float(v & 255), float((v >> 8) & 255), float((v >> 16) & 255), float(v >> 24)) * splat(1.0f / 255.0f);
}

void Table::init(int cells) {
    n = cells;
    for (auto* v : {&depth, &moving, &glass, &movingGlass}) std::vector<float>().swap(*v);
    for (auto* v : {&tint, &movingTint}) std::vector<uint32_t>().swap(*v);
    for (auto& v : depth16) std::vector<uint16_t>().swap(v);
    for (auto& v : glass16) std::vector<uint16_t>().swap(v);
    anyGlass = anyMovingGlass = anyMoving = anySkin = false;
}
void Table::clearFixed(const int q[4]) {
    for (int y = q[1]; y < q[3]; ++y) {
        const int64_t b = int64_t(y) * n + q[0], e = int64_t(y) * n + q[2];
        if (!depth.empty()) std::fill(depth.begin() + b, depth.begin() + e, kFar);
        if (anyGlass) { std::fill(glass.begin() + b, glass.begin() + e, kFar); std::fill(tint.begin() + b, tint.begin() + e, 0xFFFFFFFFu); }
    }
}
void Table::aimAt(const Table& t) {
    n = t.n; persp = t.persp; origin = t.origin; r = t.r; u = t.u; f = t.f; cell = t.cell; half = t.half; reach = t.reach;
    // the rest relies on it: a layer has room for the whole view or is empty
    const size_t cells = size_t(n) * size_t(n);
    if (moving.size() < cells) moving.clear();
    if (movingGlass.size() < cells) { movingGlass.clear(); movingTint.clear(); }
}
void Table::take(Table& b, bool asMoving) {
    const size_t cells = size_t(n) * size_t(n), layer = asMoving;
    bool& any = asMoving ? anyMovingGlass : anyGlass;
    std::vector<uint32_t>& T = asMoving ? movingTint : tint;
    // ---- forget the old, only where there was something
    const int whole[4] = {0, 0, n, n}, *was = asMoving ? movingRect : whole;
    if (!asMoving || anyMoving) for (int y = was[1]; y < was[3]; ++y) {
        const int64_t from = int64_t(y) * n + was[0], to = int64_t(y) * n + was[2];
        if (!depth16[layer].empty()) std::fill(depth16[layer].begin() + from, depth16[layer].begin() + to, uint16_t(65535));
        if (any) { std::fill(glass16[layer].begin() + from, glass16[layer].begin() + to, uint16_t(65535)); std::fill(T.begin() + from, T.begin() + to, 0xFFFFFFFFu); }
    }
    any = b.anyMovingGlass;
    anySkin = (asMoving && anySkin) || b.anySkin;
    b.anySkin = false;
    if (asMoving) { anyMoving = b.anyMoving; std::copy(b.movingRect, b.movingRect + 4, movingRect); }
    if (!b.anyMoving) return;
    const float scale = 1 / reach;
    const auto pack = [&](const std::vector<float>& in, std::vector<uint16_t>& out) {
        if (out.empty()) out.assign(cells, 65535);
        for (int y = b.movingRect[1]; y < b.movingRect[3]; ++y) for (int x = b.movingRect[0]; x < b.movingRect[2]; ++x) {
            const size_t k = size_t(y) * size_t(n) + size_t(x);
            out[k] = in[k] * scale > 1 ? uint16_t(65535) : uint16_t(2 * std::min(int(std::sqrt(maxf(in[k] * scale, 0)) * 32767.0f + 0.5f), 32766) + isSkin(in[k]));
        }
    };
    if (b.moving.size() >= cells) pack(b.moving, depth16[layer]);
    if (any) {
        pack(b.movingGlass, glass16[layer]);
        if (T.empty()) T.assign(cells, 0xFFFFFFFFu);
        for (int y = b.movingRect[1]; y < b.movingRect[3]; ++y) {
            const int64_t from = int64_t(y) * n + b.movingRect[0], to = int64_t(y) * n + b.movingRect[2];
            std::copy(b.movingTint.begin() + from, b.movingTint.begin() + to, T.begin() + from);
        }
    }
    b.clearMoving();
}
void Table::scroll(int dx, int dy) {
    auto shift = [&](auto& v) {
        if (v.empty()) return;
        const int w = n - std::abs(dx), sx = dx > 0 ? dx : 0, tx = dx > 0 ? 0 : -dx;
        for (int k = 0; k < n; ++k) {
            const int y = dy > 0 ? k : n - 1 - k, from = y + dy;
            if (from < 0 || from >= n) continue;
            std::memmove(&v[size_t(y) * size_t(n) + size_t(tx)], &v[size_t(from) * size_t(n) + size_t(sx)], size_t(w) * 4);
        }
    };
    if (std::abs(dx) < n && std::abs(dy) < n) {
        shift(depth);
        if (anyGlass) { shift(glass); shift(tint); }
    }
    origin = moved(origin, r * (float(dx) * cell) + u * (float(dy) * cell));
}
void Table::clearMoving() {
    if (!anyMoving) return;
    for (int y = movingRect[1]; y < movingRect[3]; ++y) {
        const size_t b = size_t(y) * size_t(n) + size_t(movingRect[0]), e = size_t(y) * size_t(n) + size_t(movingRect[2]);
        if (!moving.empty()) std::fill(moving.begin() + int64_t(b), moving.begin() + int64_t(e), kFar);
        if (anyMovingGlass) {
            std::fill(movingGlass.begin() + int64_t(b), movingGlass.begin() + int64_t(e), kFar);
            std::fill(movingTint.begin() + int64_t(b), movingTint.begin() + int64_t(e), 0xFFFFFFFFu);
        }
    }
    anyMoving = anyMovingGlass = false;
}

bool Table::window(const Solid& s, const int rect[4], int out[4], float& nearest) const {
    nearest = -1e30f;
    const Vec3 c = between(origin, s.at);
    // ---- the part of the window that the box of the shape covers
    float lo[2] = {-1e9f, -1e9f}, hi[2] = {1e9f, 1e9f};
    const float inv = 1.0f / cell;
    if (s.type != ShapeType::Plane) {
        const Vec3 m = c + mul(s.R, s.mid), a = s.R.cx * s.ext.x, b = s.R.cy * s.ext.y, d = s.R.cz * s.ext.z;
        if (!persp) {
            const float mr = dot(m, r), mu = dot(m, u);
            const float er = std::fabs(dot(a, r)) + std::fabs(dot(b, r)) + std::fabs(dot(d, r)), eu = std::fabs(dot(a, u)) + std::fabs(dot(b, u)) + std::fabs(dot(d, u));
            lo[0] = (mr - er) * inv; hi[0] = (mr + er) * inv;
            lo[1] = (mu - eu) * inv; hi[1] = (mu + eu) * inv;
            nearest = dot(m, f) - std::fabs(dot(a, f)) - std::fabs(dot(b, f)) - std::fabs(dot(d, f));
            if (nearest > reach) return false;
        } else {
            const float mf = dot(m, f), ef = std::fabs(dot(a, f)) + std::fabs(dot(b, f)) + std::fabs(dot(d, f));
            if (mf + ef <= 0 || mf - ef > reach) return false;
            nearest = mf - ef;
            for (int k = 0; k < 4; ++k) {  // beside the pyramid?
                const Vec3 side = f * half + (k & 2 ? u : r) * (k & 1 ? 1.0f : -1.0f);
                if (dot(m, side) + std::fabs(dot(a, side)) + std::fabs(dot(b, side)) + std::fabs(dot(d, side)) < 0) return false;
            }
            if (mf - ef > 1e-3f) {
                lo[0] = lo[1] = 1e9f; hi[0] = hi[1] = -1e9f;
                for (int k = 0; k < 8; ++k) {
                    const Vec3 p = m + a * (k & 1 ? 1.0f : -1.0f) + b * (k & 2 ? 1.0f : -1.0f) + d * (k & 4 ? 1.0f : -1.0f);
                    const float w = 1.0f / dot(p, f), x = (dot(p, r) * w + half) * inv, y = (dot(p, u) * w + half) * inv;
                    lo[0] = minf(lo[0], x); hi[0] = maxf(hi[0], x); lo[1] = minf(lo[1], y); hi[1] = maxf(hi[1], y);
                }
            }
        }
    }
    // cells whose centre may be covered
    const float N = float(n);
    if (hi[0] < 0 || hi[1] < 0 || lo[0] > N || lo[1] > N) return false;
    out[0] = std::max(rect[0], lo[0] <= 0.5f ? 0 : int(lo[0] + 0.5f)); out[2] = std::min(rect[2], hi[0] >= N ? n : int(hi[0] + 0.5f) + 1);
    out[1] = std::max(rect[1], lo[1] <= 0.5f ? 0 : int(lo[1] + 0.5f)); out[3] = std::min(rect[3], hi[1] >= N ? n : int(hi[1] + 0.5f) + 1);
    return out[0] < out[2] && out[1] < out[3];
}

// Returns the cells looked at.
int Table::draw(const Solid& s, const std::vector<SurfRow>& rows, bool intoMoving, const int rect[4]) {
    int q[4];
    float nearest;
    if (!window(s, rect, q, nearest)) return 0;
    const int area = (q[2] - q[0]) * (q[3] - q[1]);
    const int xa = q[0], ya = q[1], xb = q[2], yb = q[3];
    const Vec3 c = between(origin, s.at);
    const float inv = 1.0f / cell, N = float(n);
    std::vector<float>& D = intoMoving ? moving : depth;
    std::vector<float>& G = intoMoving ? movingGlass : glass;
    std::vector<uint32_t>& T = intoMoving ? movingTint : tint;
    const size_t cells = size_t(n) * size_t(n);
    const auto needDepth = [&] { if (D.size() < cells) D.assign(cells, kFar); };
    const auto needGlass = [&] { if (G.size() < cells) { G.assign(cells, kFar); T.assign(cells, 0xFFFFFFFFu); } };
    if (intoMoving) {
        if (!anyMoving) { movingRect[0] = movingRect[1] = n; movingRect[2] = movingRect[3] = 0; }
        movingRect[0] = std::min(movingRect[0], xa); movingRect[1] = std::min(movingRect[1], ya);
        movingRect[2] = std::max(movingRect[2], xb); movingRect[3] = std::max(movingRect[3], yb);
        anyMoving = true;
    }
    const float shift = persp ? -half : 0.0f;

    if (s.sheet()) {
        // triangles: the depth itself
        const Vec3 cr{dot(s.R.cx, r), dot(s.R.cy, r), dot(s.R.cz, r)}, cu{dot(s.R.cx, u), dot(s.R.cy, u), dot(s.R.cz, u)}, cf{dot(s.R.cx, f), dot(s.R.cy, f), dot(s.R.cz, f)};
        const Vec3 o{dot(c, r), dot(c, u), dot(c, f)};
        auto put = [&](const Triangle& t) {
            const uint16_t surf = s.ownSurf || t.material == 0 ? s.surf : uint16_t(t.material);
            const bool clear = surf < rows.size() && rows[surf].clear;
            Vec3 p[3];
            for (int i = 0; i < 3; ++i) p[i] = o + Vec3{dot(cr, t.v[i]), dot(cu, t.v[i]), dot(cf, t.v[i])};
            const Vec3 nn = cross(p[1] - p[0], p[2] - p[0]);
            const float nl = length(nn);
            if (!(nl > 0)) return;
            const Vec3 nt = nn * (1.0f / nl);
            float x0 = 0, x1 = N, yy0 = 0, yy1 = N;
            const bool front = !persp || (p[0].z > 1e-3f && p[1].z > 1e-3f && p[2].z > 1e-3f);
            if (persp && p[0].z <= 0 && p[1].z <= 0 && p[2].z <= 0) return;
            if (front) {
                x0 = yy0 = 1e9f; x1 = yy1 = -1e9f;
                for (const Vec3& q : p) {
                    const float w = persp ? 1.0f / q.z : 1.0f, x = (q.x * w - shift) * inv, y = (q.y * w - shift) * inv;
                    x0 = minf(x0, x); x1 = maxf(x1, x); yy0 = minf(yy0, y); yy1 = maxf(yy1, y);
                }
            }
            const int i0 = std::max(xa, int(clampf(x0 - 0.5f, 0, N))), i1 = std::min(xb, int(clampf(x1 + 1.5f, 0, N)));
            const int j0 = std::max(ya, int(clampf(yy0 - 0.5f, 0, N))), j1 = std::min(yb, int(clampf(yy1 + 1.5f, 0, N)));
            // edge planes through the light: which side of each edge the line of sight passes
            const Vec3 e0 = cross(p[0], p[1]), e1 = cross(p[1], p[2]), e2 = cross(p[2], p[0]);
            for (int j = j0; j < j1; ++j) for (int i = i0; i < i1; ++i) {
                const float x = (float(i) + 0.5f) * cell + shift, y = (float(j) + 0.5f) * cell + shift;
                float a, b, d, z;
                if (persp) {
                    const Vec3 q{x, y, 1};
                    a = dot(e0, q); b = dot(e1, q); d = dot(e2, q);
                    const float nd = dot(nt, q);
                    if (std::fabs(nd) < 1e-9f) continue;
                    z = dot(nt, p[0]) / nd;
                    if (z <= 1e-3f) continue;
                } else {
                    a = (p[1].x - p[0].x) * (y - p[0].y) - (p[1].y - p[0].y) * (x - p[0].x);
                    b = (p[2].x - p[1].x) * (y - p[1].y) - (p[2].y - p[1].y) * (x - p[1].x);
                    d = (p[0].x - p[2].x) * (y - p[2].y) - (p[0].y - p[2].y) * (x - p[2].x);
                    if (std::fabs(nt.z) < 1e-9f) continue;
                    z = p[0].z - (nt.x * (x - p[0].x) + nt.y * (y - p[0].y)) / nt.z;
                }
                if (!((a >= 0 && b >= 0 && d >= 0) || (a <= 0 && b <= 0 && d <= 0))) continue;
                const size_t k = size_t(j) * size_t(n) + size_t(i);
                const float at = skin(z);
                if (!clear) { needDepth(); anySkin = true; if (at < D[k]) D[k] = at; continue; }
                needGlass();
                const SurfRow& row = rows[surf];
                if (at < G[k]) G[k] = at;
                T[k] = packTint(unpackTint(T[k]) * skinTint(row, s.closed, persp ? std::fabs(nt.x * x + nt.y * y + nt.z) / std::sqrt(x * x + y * y + 1) : std::fabs(nt.z)));
                (intoMoving ? anyMovingGlass : anyGlass) = true;
            }
        };
        // what the window can see, as a box in the shape frame
        const float reachR = persp ? half * reach : 0.5f * N * cell;
        const Vec3 mw = persp ? f * (0.5f * reach) : r * reachR + u * reachR;
        const float ef = persp ? 0.5f * reach : 1e7f;
        const Vec3 mid = tmul(s.R, mw - c);
        auto ext = [&](Vec3 ax) { return std::fabs(dot(ax, r)) * reachR + std::fabs(dot(ax, u)) * reachR + std::fabs(dot(ax, f)) * ef; };
        const Vec3 e{ext(s.R.cx), ext(s.R.cy), ext(s.R.cz)};
        const Aabb box{mid - e, mid + e};
        if (s.mesh) forTriangles(*s.mesh, box, put);
        else if (s.field) forTriangles(*s.field, box, put);
        else if (s.voxels) forTriangles(*s.voxels, box, put);
        return area;
    }

    const bool clear = s.surf < rows.size() && rows[s.surf].clear;
    const Vec3 lr = tmul(s.R, r), lu = tmul(s.R, u), lf = tmul(s.R, f), lo0 = tmul(s.R, -c);
    // Seen from inside: a lamp in its housing, a headlight in the car. Such a shape casts no shadow.
    if (persp) {
        float a, b;
        if (chord(s, origin, f, a, b) && a < 0 && b > 0) return 0;
    }
    if (clear) needGlass(); else needDepth();
    // ---- an opaque box, by far the most common: slabs without the detour through chord4
    if (s.type == ShapeType::Box && !clear) {
        const F4 before = splat(nearest), deep = splat(kDeepest), h = splat(0.5f), z0 = zero();
        const F4 hx = splat(s.half.x), hy = splat(s.half.y), hz = splat(s.half.z), tiny = splat(1e-9f);
        const auto inverse = [&](F4 d) { return splat(1.0f) / select(abs(d) < tiny, select(d < z0, -tiny, tiny), d); };
        const F4 steps = set(0.5f, 1.5f, 2.5f, 3.5f);
        for (int j = ya; j < yb; ++j) {
            const float y = (float(j) + 0.5f) * cell + shift;
            float* line = &D[size_t(j) * size_t(n)];
            const Vec3 b = (persp ? lf : lo0) + lu * y;
            const F4 bx = splat(b.x), by = splat(b.y), bz = splat(b.z);
            F4 ix, iy, iz, ex, ey, ez;
            if (!persp) { ix = inverse(splat(lf.x)); iy = inverse(splat(lf.y)); iz = inverse(splat(lf.z)); ex = abs(ix) * hx; ey = abs(iy) * hy; ez = abs(iz) * hz; }
            for (int i = xa; i < xb; i += 4) {
                alignas(16) float part[4] = {-1e30f, -1e30f, -1e30f, -1e30f};  // cells beyond the window stay as they are
                const bool all = i + 4 <= xb;
                if (!all) for (int l = 0; l < xb - i; ++l) part[l] = line[i + l];
                const F4 old = all ? loadu(line + i) : load(part);
                if (!bits(before < old)) continue;  // hidden already
                const F4 x = (splat(float(i)) + steps) * splat(cell) + splat(shift);
                F4 cx, cy, cz;
                if (persp) {
                    ix = inverse(bx + splat(lr.x) * x); iy = inverse(by + splat(lr.y) * x); iz = inverse(bz + splat(lr.z) * x);
                    ex = abs(ix) * hx; ey = abs(iy) * hy; ez = abs(iz) * hz;
                    cx = splat(-lo0.x) * ix; cy = splat(-lo0.y) * iy; cz = splat(-lo0.z) * iz;
                } else { cx = -(bx + splat(lr.x) * x) * ix; cy = -(by + splat(lr.y) * x) * iy; cz = -(bz + splat(lr.z) * x) * iz; }
                const F4 t0 = max(max(cx - ex, cy - ey), cz - ez), t1 = min(min(cx + ex, cy + ey), cz + ez);
                M4 hit = t0 < t1;
                if (persp) hit = hit & (t0 > z0);
                const F4 middle = whole(t0 + min((t1 - t0) * h, deep)), now = select(hit & (middle < old), middle, old);
                if (all) storeu(line + i, now);
                else { store(part, now); for (int l = 0; l < xb - i; ++l) line[i + l] = part[l]; }
            }
        }
        return area;
    }
    for (int j = ya; j < yb; ++j) {
        const float y = (float(j) + 0.5f) * cell + shift;
        const size_t line = size_t(j) * size_t(n);
        for (int i = xa; i < xb; i += 4) {
            const F4 x = (set(float(i), float(i + 1), float(i + 2), float(i + 3)) + splat(0.5f)) * splat(cell) + splat(shift);
            V3x4 o, d;
            if (persp) {
                const Vec3 b = lf + lu * y;
                o = splat3(lo0.x, lo0.y, lo0.z);
                d = {splat(b.x) + splat(lr.x) * x, splat(b.y) + splat(lr.y) * x, splat(b.z) + splat(lr.z) * x};
            } else {
                const Vec3 b = lo0 + lu * y;
                o = {splat(b.x) + splat(lr.x) * x, splat(b.y) + splat(lr.y) * x, splat(b.z) + splat(lr.z) * x};
                d = splat3(lf.x, lf.y, lf.z);
            }
            F4 t0, t1;
            M4 hit = chord4(s, o, d, t0, t1);
            if (persp) hit = hit & (t0 > zero());
            int m = bits(hit);
            if (i + 4 > xb) m &= (1 << (xb - i)) - 1;
            if (!m) continue;
            const F4 middle = whole(t0 + min((t1 - t0) * splat(0.5f), splat(kDeepest)));
            if (!clear && i + 4 <= xb) {
                const F4 old = loadu(&D[line + size_t(i)]);
                storeu(&D[line + size_t(i)], select(hit & (middle < old), middle, old));
                continue;
            }
            alignas(16) float a[4], b[4], c4[4];
            store(a, t0); store(b, t1); store(c4, middle);
            for (int l = 0; l < 4; ++l) {
                if (!((m >> l) & 1)) continue;
                const size_t k = line + size_t(i + l);
                if (!clear) { if (c4[l] < D[k]) D[k] = c4[l]; continue; }
                if (!D.empty() && D[k] <= a[l]) continue;  // nobody looks at it through the wall before it
                const float tx = (float(i + l) + 0.5f) * cell + shift;
                const Vec3 dir = persp ? f + r * tx + u * y : f;
                const float len = length(dir);
                const Vec3 from = persp ? Vec3{} : r * tx + u * y;
                const Vec3 p = tmul(s.R, from + dir * a[l] - c);
                const float cosine = std::fabs(dot(normalAt(s, p), dir)) / len;
                if (c4[l] < G[k]) G[k] = c4[l];
                T[k] = packTint(unpackTint(T[k]) * paneTint(rows[s.surf], minf(b[l] - a[l], 100.0f) * len, cosine));
                (intoMoving ? anyMovingGlass : anyGlass) = true;
            }
        }
    }
    return area;
}

F4 Table::look(Vec3 rel, Vec3 normal, float slack, bool& inside, float& check) const {
    inside = false;
    check = 0;
    const F4 one = splat(1.0f);
    const float z = dot(rel, f), N = float(n);
    float x = dot(rel, r), y = dot(rel, u);
    if (persp) {
        if (z <= 1e-4f || z > reach) return one;
        x = x / z + half; y = y / z + half;
    }
    x = x / cell - 0.5f; y = y / cell - 0.5f;
    if (!(x > -0.5f && y > -0.5f && x < N - 0.5f && y < N - 0.5f)) return one;
    inside = true;
    x = clampf(x, 0, N - 1.001f); y = clampf(y, 0, N - 1.001f);
    const int ix = int(x), iy = int(y);
    const float fx = x - float(ix), fy = y - float(iy);
    // Where the plane of the surface is at the centres of the four cells around: comparing there
    // keeps slanted surfaces from shading themselves.
    alignas(16) float zs[4] = {z, z, z, z};
    const float nf = dot(normal, f), nr = dot(normal, r), nu = dot(normal, u);
    const float size = cell * (persp ? z : 1.0f);
    if (nf != 0 || nr != 0 || nu != 0) {
        const float limit = 4 * size, pn = persp ? dot(normal, rel) : 0;
        for (int k = 0; k < 4; ++k) {
            const float dx = float(k & 1) - fx, dy = float(k >> 1) - fy;
            float dz;
            if (persp) {
                const float w = nf + nr * ((x + dx + 0.5f) * cell - half) + nu * ((y + dy + 0.5f) * cell - half);
                dz = std::fabs(w) > 1e-6f ? pn / w - z : 0;
            } else dz = std::fabs(nf) > 1e-6f ? -(nr * dx + nu * dy) * cell / nf : 0;
            zs[k] = z + clampf(dz, -limit, limit);
        }
    }
    const size_t k0 = size_t(iy) * size_t(n) + size_t(ix), k1 = k0 + size_t(n);
    const auto depths = [&](const std::vector<float>& v, const std::vector<uint16_t>& p) {
        if (!packed) return v.empty() ? splat(kFar) : set(v[k0], v[k0 + 1], v[k1], v[k1 + 1]);
        if (p.empty()) return splat(kFar);
        const F4 code = set(float(p[k0]), float(p[k0 + 1]), float(p[k1]), float(p[k1 + 1])), share = code * splat(1.0f / 65534.0f);
        return select(code > splat(65534.5f), splat(kFar), share * share * splat(reach));
    };
    const float margin = 1e-3f + 2e-4f * z;
    const F4 Z = load(zs) - splat(margin);
    const F4 w = set((1 - fx) * (1 - fy), fx * (1 - fy), (1 - fx) * fy, fx * fy);
    M4 lit = Z < depths(depth, depth16[0]);
    if (anyMoving) lit = lit & (Z < depths(moving, depth16[1]));
    // Dark behind a skin that is hardly nearer than the surface: is it the surface itself, bent or rounded?
    if (bits(lit) != 15 && anySkin) {
        const float slope = (nf != 0 || nr != 0 || nu != 0) ? minf(4.0f, std::sqrt(nr * nr + nu * nu) / maxf(1e-3f, std::fabs(nf))) : 0;
        const float same = margin + slack + (packed ? 6.2e-5f * std::sqrt(z * reach) : 0.0f);
        const float reachOf = same + 0.01f + size * (0.5f + slope);
        const size_t kk[4] = {k0, k0 + 1, k1, k1 + 1};
        int m = bits(lit), doubt = 0;
        for (int k = 0; k < 4; ++k) {
            if (m >> k & 1) continue;
            float off = -kFar;  // how far the nearest thing is in front of the surface: least and most
            bool all = true;    // everything here that hides it is a skin
            for (int layer = 0; layer < (anyMoving ? 2 : 1); ++layer) {
                float d;
                bool isS;
                if (packed) {
                    if (depth16[layer].empty()) continue;
                    const uint16_t c = depth16[layer][kk[k]];
                    if (c == 65535) continue;
                    const float s = float(c & 65534) * (1.0f / 65534.0f);
                    d = s * s * reach; isS = c & 1;
                } else {
                    const std::vector<float>& v = layer ? moving : depth;
                    if (v.empty()) continue;
                    d = v[kk[k]]; isS = isSkin(d);
                }
                if (zs[k] - margin < d) continue;
                all = all && isS;
                off = maxf(off, zs[k] - d);
            }
            if (!all || off > reachOf) continue;
            m |= 1 << k;
            if (off > same) doubt = 1;
        }
        alignas(16) float on[4];
        for (int k = 0; k < 4; ++k) on[k] = m >> k & 1 ? 1.0f : 0.0f;
        lit = load(on) > zero();
        if (doubt) check = 2 * reachOf * (persp ? length(rel) / z : 1.0f);  // the skin may be slanted: farther here than in the cells around
    }
    if (bits(lit) != 0 && bits(lit) != 15) check = kFar;
    if (!anyGlass && !anyMovingGlass) {
        alignas(16) float t[4];
        store(t, maskz(lit, w));
        return splat(t[0] + t[1] + t[2] + t[3]);
    }
    alignas(16) float t[4], g[4], mg[4];
    store(t, maskz(lit, w));
    store(g, depths(glass, glass16[0])); store(mg, depths(movingGlass, glass16[1]));
    const size_t kk[4] = {k0, k0 + 1, k1, k1 + 1};
    F4 sum = zero();
    alignas(16) float zz[4];
    store(zz, Z);
    const int behind = bits(Z > load(g)) + 16 * bits(Z > load(mg));
    if (((behind & 15) != 0 && (behind & 15) != 15) || (behind >> 4 != 0 && behind >> 4 != 15)) check = kFar;
    for (int k = 0; k < 4; ++k) {
        if (t[k] <= 0) continue;
        F4 c = splat(t[k]);
        if (zz[k] > g[k]) c = c * unpackTint(tint[kk[k]]);
        if (zz[k] > mg[k]) c = c * unpackTint(movingTint[kk[k]]);
        sum += c;
    }
    return sum;
}

size_t Table::bytes() const {
    return (depth.capacity() + moving.capacity() + glass.capacity() + movingGlass.capacity() + tint.capacity() + movingTint.capacity()) * 4
         + (depth16[0].capacity() + depth16[1].capacity() + glass16[0].capacity() + glass16[1].capacity()) * 2;
}

}  // namespace d3::phys::dim3::flux
