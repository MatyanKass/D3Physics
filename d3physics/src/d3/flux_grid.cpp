// D3 Physics 3D: Flux - voxel levels.
//
// A shape is met by the lines that join cell centres along x, y and z, one pencil of parallel lines
// per axis, four lines at a time. Where a line enters or leaves the shape, the face between the two
// cells around that place gets a surface, with the exact place and normal. So the cost goes with the
// area of a shape, and a closed surface always separates the cells on its two sides.
#include <algorithm>
#include <cmath>
#include <cstring>

#include "flux_impl.h"

namespace d3::phys::dim3::flux {

using namespace d3::simd;

// The levels stand a little off the round numbers people build with: a wall exactly through the
// cell centres would be a tie.
static constexpr double kOff[3] = {0.0137, 0.0211, 0.0173};

void Grid::init(int cells, float cell) {
    n = cells; bn = cells / kBrick; h = cell;
    placed = false;
    const size_t b = size_t(bn) * size_t(bn) * size_t(bn);
    fixedPage.assign(b, kEmptyBrick);
    page.assign(b, kEmptyBrick);
    dirty.assign(b, 1);
    anyDirty = true;
    pool.clear(); freePages.clear(); movingPages.clear();
}

static DVec3 place(const int64_t c[3], float h) {
    const double s = double(h);
    return {(double(c[0]) + kOff[0]) * s, (double(c[1]) + kOff[1]) * s, (double(c[2]) + kOff[2]) * s};
}
DVec3 Grid::cornerPoint() const { return place(corner, h); }
DVec3 fieldCorner(const Field& f) { return place(f.corner, f.h); }

int32_t Grid::newPage() {
    if (freePages.empty()) { makeRoom(pool, pool.size() + 1); pool.emplace_back(); return int32_t(pool.size()) - 1; }
    const int32_t p = freePages.back();
    freePages.pop_back();
    return p;
}

Page& Grid::writable(int bx, int by, int bz, bool isMoving) {
    const size_t slot = size_t(brickSlot(bx, by, bz));
    if (!isMoving) {
        if (fixedPage[slot] < 0) {
            const int32_t p = newPage();
            std::memset(static_cast<void*>(&pool[size_t(p)]), fixedPage[slot] == kSolidBrick ? 0xFF : 0, sizeof(Page));
            if (fixedPage[slot] == kSolidBrick) std::memset(static_cast<void*>(pool[size_t(p)].face), 0, sizeof(pool[size_t(p)].face));
            fixedPage[slot] = p;
        }
        return pool[size_t(fixedPage[slot])];
    }
    if (page[slot] == fixedPage[slot]) {
        const int32_t from = fixedPage[slot], p = newPage();
        Page& to = pool[size_t(p)];
        if (from >= 0) std::memcpy(static_cast<void*>(&to), &pool[size_t(from)], sizeof(Page));
        else {
            std::memset(static_cast<void*>(&to), 0, sizeof(Page));
            if (from == kSolidBrick) std::memset(to.solid, 0xFF, sizeof to.solid);
        }
        page[slot] = p;
        movingPages.push_back(p);
    }
    return pool[size_t(page[slot])];
}

bool Grid::solidAt(int x, int y, int z) const {
    if (x < 0 || y < 0 || z < 0 || x >= n || y >= n || z >= n) return false;
    int32_t code;
    const Page* p = pageAt(x >> 3, y >> 3, z >> 3, code);
    if (!p) return code == kSolidBrick;
    return (p->solid[z & 7] >> ((x & 7) + 8 * (y & 7))) & 1;
}
const Face* Grid::faceAt(int x, int y, int z, int axis) const {
    if (x < 0 || y < 0 || z < 0 || x >= n || y >= n || z >= n) return nullptr;
    int32_t code;
    const Page* p = pageAt(x >> 3, y >> 3, z >> 3, code);
    if (!p) return nullptr;
    const Face& f = p->face[(x & 7) + 8 * ((y & 7) + 8 * (z & 7))][axis];
    return f.flags ? &f : nullptr;
}

void Grid::moveTo(const int64_t c[3]) {
    ++version;
    if (placed && c[0] == corner[0] && c[1] == corner[1] && c[2] == corner[2]) return;
    const int64_t old[3] = {corner[0], corner[1], corner[2]};
    for (int a = 0; a < 3; ++a) corner[a] = c[a];
    for (int bz = 0; bz < bn; ++bz) for (int by = 0; by < bn; ++by) for (int bx = 0; bx < bn; ++bx) {
        const int64_t w[3] = {(corner[0] >> 3) + bx, (corner[1] >> 3) + by, (corner[2] >> 3) + bz};
        bool kept = placed;
        for (int a = 0; a < 3; ++a) kept = kept && w[a] >= (old[a] >> 3) && w[a] < (old[a] >> 3) + bn;
        if (kept) continue;
        dirty[size_t(brickSlot(bx, by, bz))] = 1;
        anyDirty = true;
    }
    placed = true;
}

void Grid::markDirty(const DVec3& lo, const DVec3& hi) {
    const DVec3 c = cornerPoint();
    const double k = 1.0 / (double(h) * kBrick), a[3] = {(lo.x - c.x) * k, (lo.y - c.y) * k, (lo.z - c.z) * k}, b[3] = {(hi.x - c.x) * k, (hi.y - c.y) * k, (hi.z - c.z) * k};
    int from[3], to[3];
    for (int i = 0; i < 3; ++i) {
        // one cell of margin: faces belong to the cell before them
        const double m = 1.0 / kBrick;
        from[i] = a[i] - m < 0 ? 0 : (a[i] - m > double(bn) ? bn : int(a[i] - m));
        to[i] = b[i] + m < 0 ? -1 : (b[i] + m >= double(bn) ? bn - 1 : int(b[i] + m));
    }
    for (int z = from[2]; z <= to[2]; ++z) for (int y = from[1]; y <= to[1]; ++y) for (int x = from[0]; x <= to[0]; ++x) {
        dirty[size_t(brickSlot(x, y, z))] = 1;
        anyDirty = true;
    }
}

int Grid::refresh(const std::vector<Solid>& solids, const Boxes& boxes, int bz) {
    int lo[2] = {bn, bn}, hi[2] = {-1, -1};
    for (int by = 0; by < bn; ++by) for (int bx = 0; bx < bn; ++bx)
        if (dirty[size_t(brickSlot(bx, by, bz))]) { lo[0] = std::min(lo[0], bx); lo[1] = std::min(lo[1], by); hi[0] = std::max(hi[0], bx); hi[1] = std::max(hi[1], by); }
    if (hi[0] < 0) return 0;
    ++version;
    for (int by = lo[1]; by <= hi[1]; ++by) for (int bx = lo[0]; bx <= hi[0]; ++bx) {
        const size_t slot = size_t(brickSlot(bx, by, bz));
        dirty[slot] = 0;
        if (fixedPage[slot] >= 0) freePages.push_back(fixedPage[slot]);
        fixedPage[slot] = kEmptyBrick;
    }
    const Region r{{lo[0] * 8, lo[1] * 8, bz * 8}, {hi[0] * 8 + 8, hi[1] * 8 + 8, bz * 8 + 8}, false};
    const DVec3 o = cornerPoint();
    const float m = 2 * h;  // lines between centres reach out of the region
    boxes.visit(moved(o, Vec3{float(r.lo[0]) * h - m, float(r.lo[1]) * h - m, float(r.lo[2]) * h - m}), moved(o, Vec3{float(r.hi[0]) * h + m, float(r.hi[1]) * h + m, float(r.hi[2]) * h + m}),
                [&](size_t k) { if (solids[k].alive && solids[k].fixed) stamp(solids[k], r); });
    for (int by = lo[1]; by <= hi[1]; ++by) for (int bx = lo[0]; bx <= hi[0]; ++bx) {
        int32_t& code = fixedPage[size_t(brickSlot(bx, by, bz))];
        if (code < 0) continue;
        const Page& p = pool[size_t(code)];
        bool faces = false;
        for (int i = 0; i < kBrickCells && !faces; ++i) faces = p.face[i][0].flags || p.face[i][1].flags || p.face[i][2].flags;
        if (faces) continue;
        uint64_t all = ~0ull, any = 0;
        for (uint64_t s : p.solid) { all &= s; any |= s; }
        if (any && all != ~0ull) continue;
        freePages.push_back(code);
        code = any ? kSolidBrick : kEmptyBrick;
    }
    return (hi[0] - lo[0] + 1) * (hi[1] - lo[1] + 1);
}

void Grid::beginMoving() {
    ++version;
    for (int32_t p : movingPages) freePages.push_back(p);
    movingPages.clear();
    page = fixedPage;
    anyDirty = false;
    for (uint8_t d : dirty) if (d) { anyDirty = true; break; }
}
void Grid::stampMoving(const Solid& s) { stamp(s, Region{{0, 0, 0}, {n, n, n}, true}); }

void Grid::setSide(int x, int y, int z, int axis, bool b, float t, Vec3 normal, uint16_t surf, bool isMoving, bool clearSkin) {
    Face& f = writable(x >> 3, y >> 3, z >> 3, isMoving).face[(x & 7) + 8 * ((y & 7) + 8 * (z & 7))][axis];
    const uint8_t q = uint8_t(clampf(t, 0, 1) * 255.0f + 0.5f), flag = b ? kHasB : kHasA;
    if ((f.flags & flag) && (b ? f.tB : f.tA) <= q) return;
    f.flags |= flag;
    if (b) { f.tB = q; f.nB = packNormal(normal); f.surfB = surf; }
    else { f.tA = q; f.nA = packNormal(normal); f.surfA = surf; f.flags = uint8_t(clearSkin ? f.flags | kSkinA : f.flags & ~kSkinA); }
}
void Grid::mark(int x, int y, int z, int axis, float thick, uint8_t flag, bool isMoving) {
    Face& f = writable(x >> 3, y >> 3, z >> 3, isMoving).face[(x & 7) + 8 * ((y & 7) + 8 * (z & 7))][axis];
    f.flags |= flag;
    const int t = int(f.thick) + std::max(1, int(clampf(thick, 0, 1) * 255.0f + 0.5f));
    f.thick = uint8_t(t > 255 ? 255 : t);
}

void Grid::markSkin(int x, int y, int z, int axis, int halves, bool isMoving) {
    Face& f = writable(x >> 3, y >> 3, z >> 3, isMoving).face[(x & 7) + 8 * ((y & 7) + 8 * (z & 7))][axis];
    f.flags = uint8_t((f.flags & 31) | kClear | std::min(7, (f.flags >> kSkinShift) + halves) << kSkinShift);
}

void Grid::stamp(const Solid& s, const Region& r) {
    if (s.sheet()) stampSheet(s, r); else stampConvex(s, r);
}

void Grid::stampConvex(const Solid& s, const Region& r) {
    const DVec3 corner0 = cornerPoint();
    const Vec3 base = between(s.at, corner0);  // from the shape to the corner of the level
    const double inv = 1.0 / double(h);
    const double lo[3] = {(s.lo.x - corner0.x) * inv - 0.5, (s.lo.y - corner0.y) * inv - 0.5, (s.lo.z - corner0.z) * inv - 0.5};
    const double hi[3] = {(s.hi.x - corner0.x) * inv - 0.5, (s.hi.y - corner0.y) * inv - 0.5, (s.hi.z - corner0.z) * inv - 0.5};
    int from[3], to[3];
    for (int a = 0; a < 3; ++a) {  // centres that may be inside, and the region
        from[a] = lo[a] <= double(r.lo[a]) ? r.lo[a] : (lo[a] >= double(r.hi[a]) ? r.hi[a] : int(std::ceil(lo[a])));
        to[a] = hi[a] >= double(r.hi[a]) ? r.hi[a] : (hi[a] < double(r.lo[a]) ? r.lo[a] : int(std::floor(hi[a])) + 1);
        if (hi[a] + 1 < double(r.lo[a]) || lo[a] - 1 > double(r.hi[a])) return;
    }
    const bool clear = clearSurf && s.surf < clearSurf->size() && (*clearSurf)[s.surf];
    const uint8_t flag = clear ? kClear : kOpaque;
    const float k = 1.0f / h;
    for (int axis = 0; axis < 3; ++axis) {
        const int u = (axis + 1) % 3, v = (axis + 2) % 3;
        const Vec3 d = tmul(s.R, axisVec(axis, 1)), stepU = tmul(s.R, axisVec(u, h));
        const V3x4 D = splat3(d.x, d.y, d.z);
        for (int j = from[v]; j < to[v]; ++j) {
            const Vec3 row = tmul(s.R, base + axisVec(v, (float(j) + 0.5f) * h) + axisVec(u, 0.5f * h));
            for (int i = from[u]; i < to[u]; i += 4) {
                const F4 q = set(float(i), float(i + 1), float(i + 2), float(i + 3));
                const V3x4 o{splat(row.x) + splat(stepU.x) * q, splat(row.y) + splat(stepU.y) * q, splat(row.z) + splat(stepU.z) * q};
                F4 t0, t1;
                const int hit = bits(chord4(s, o, D, t0, t1));
                if (!hit) continue;
                alignas(16) float a0[4], a1[4], ox[4], oy[4], oz[4];
                // in cells, centres at whole numbers
                const F4 K = splat(k), half = splat(0.5f), low = splat(-4.0f), high = splat(float(n) + 4.0f);
                store(a0, clamp(t0 * K - half, low, high)); store(a1, clamp(t1 * K - half, low, high));
                store(ox, o.x); store(oy, o.y); store(oz, o.z);
                for (int l = 0; l < 4 && i + l < to[u]; ++l) {
                    if (!((hit >> l) & 1)) continue;
                    const int i0 = detail::cellFloor(a0[l]), i1 = detail::cellFloor(a1[l]);
                    const float f0 = a0[l] - float(i0), f1 = a1[l] - float(i1);
                    int c[3];
                    c[u] = i + l; c[v] = j;
                    const Vec3 o1{ox[l], oy[l], oz[l]};
                    if (i0 >= r.lo[axis] && i0 < r.hi[axis]) {
                        c[axis] = i0;
                        setSide(c[0], c[1], c[2], axis, false, f0, normalAt(s, o1 + d * ((a0[l] + 0.5f) * h)), s.surf, r.moving);
                        mark(c[0], c[1], c[2], axis, i0 == i1 ? f1 - f0 : 1 - f0, flag, r.moving);
                    }
                    if (i1 >= r.lo[axis] && i1 < r.hi[axis]) {
                        c[axis] = i1;
                        setSide(c[0], c[1], c[2], axis, true, 1 - f1, normalAt(s, o1 + d * ((a1[l] + 0.5f) * h)), s.surf, r.moving);
                        if (i0 != i1) mark(c[0], c[1], c[2], axis, f1, flag, r.moving);
                    }
                    const int b = std::max(i0 + 1, r.lo[axis]), e = std::min(i1, r.hi[axis] - 1);
                    if (clear) for (int m = b; m < e + (i1 >= r.hi[axis] ? 1 : 0); ++m) { c[axis] = m; mark(c[0], c[1], c[2], axis, 1, flag, r.moving); }
                    else if (axis == 0) {
                        for (int m = b; m <= e;) {
                            const int stop = std::min(e, m | 7);
                            const uint64_t line = ((0xFFull >> (7 - (stop & 7))) & (0xFFull << (m & 7))) << (8 * (c[1] & 7));
                            // a brick that is solid already need not be copied
                            const int32_t code = (r.moving ? page : fixedPage)[size_t(brickSlot(m >> 3, c[1] >> 3, c[2] >> 3))];
                            if (code != kSolidBrick) writable(m >> 3, c[1] >> 3, c[2] >> 3, r.moving).solid[c[2] & 7] |= line;
                            m = stop + 1;
                        }
                    }
                }
            }
        }
    }
}

namespace {
struct Tri2 { double x, y; };
// Twice the area of (a, b, p), the same number with the opposite sign when a and b are swapped.
inline double side(Tri2 a, Tri2 b, double px, double py) {
    const bool swap = b.x < a.x || (b.x == a.x && b.y < a.y);
    if (swap) std::swap(a, b);
    const double s = (b.x - a.x) * (py - a.y) - (b.y - a.y) * (px - a.x);
    return swap ? -s : s;
}
}  // namespace

struct Stamper {
    Grid& g; const Solid& s; const Grid::Region& r; Vec3 base; float k;
    void operator()(const Triangle& t) const {
        const uint16_t surf = s.ownSurf || t.material == 0 ? s.surf : uint16_t(t.material);
        const bool clear = g.clearSurf && surf < g.clearSurf->size() && (*g.clearSurf)[surf];
        Vec3 p[3];
        for (int i = 0; i < 3; ++i) { const Vec3 w = base + mul(s.R, t.v[i]); p[i] = {w.x * k - 0.5f, w.y * k - 0.5f, w.z * k - 0.5f}; }
        const Vec3 n = normalize(cross(p[1] - p[0], p[2] - p[0]));
        for (int axis = 0; axis < 3; ++axis) {
            const float na = get(n, axis);
            if (std::fabs(na) < 1e-6f) continue;
            const int u = (axis + 1) % 3, v = (axis + 2) % 3;
            Tri2 c[3];
            for (int i = 0; i < 3; ++i) c[i] = {double(get(p[i], u)), double(get(p[i], v))};
            const float ulo = minf(get(p[0], u), minf(get(p[1], u), get(p[2], u))), uhi = maxf(get(p[0], u), maxf(get(p[1], u), get(p[2], u)));
            const float vlo = minf(get(p[0], v), minf(get(p[1], v), get(p[2], v))), vhi = maxf(get(p[0], v), maxf(get(p[1], v), get(p[2], v)));
            const int i0 = std::max(r.lo[u], detail::cellFloor(clampf(ulo, -4, 1000))), i1 = std::min(r.hi[u] - 1, detail::cellFloor(clampf(uhi, -4, 1000)) + 1);
            const int j0 = std::max(r.lo[v], detail::cellFloor(clampf(vlo, -4, 1000))), j1 = std::min(r.hi[v] - 1, detail::cellFloor(clampf(vhi, -4, 1000)) + 1);
            for (int j = j0; j <= j1; ++j) for (int i = i0; i <= i1; ++i) {
                const double x = double(i), y = double(j);
                const double e0 = side(c[0], c[1], x, y), e1 = side(c[1], c[2], x, y), e2 = side(c[2], c[0], x, y);
                if (!((e0 >= 0 && e1 >= 0 && e2 >= 0) || (e0 <= 0 && e1 <= 0 && e2 <= 0))) continue;
                const float along = get(p[0], axis) + ((get(p[0], u) - float(i)) * get(n, u) + (get(p[0], v) - float(j)) * get(n, v)) / na;
                if (!(along > -4 && along < 1000)) continue;
                const int m = detail::cellFloor(along);
                if (m < r.lo[axis] || m >= r.hi[axis]) continue;
                int q[3];
                q[u] = i; q[v] = j; q[axis] = m;
                const Vec3 toA = na < 0 ? n : -n;
                g.setSide(q[0], q[1], q[2], axis, false, along - float(m), toA, surf, r.moving, clear);
                g.setSide(q[0], q[1], q[2], axis, true, 1 - (along - float(m)), -toA, surf, r.moving);
                if (clear) g.markSkin(q[0], q[1], q[2], axis, s.closed ? 1 : 2, r.moving);
                else g.mark(q[0], q[1], q[2], axis, 0, kOpaque, r.moving);
            }
        }
    }
};

void Grid::stampSheet(const Solid& s, const Region& r) {
    const DVec3 c = cornerPoint();
    // the region with a margin of one cell, seen from the shape
    const Vec3 lo{float(r.lo[0] - 1) * h, float(r.lo[1] - 1) * h, float(r.lo[2] - 1) * h}, hi{float(r.hi[0] + 1) * h, float(r.hi[1] + 1) * h, float(r.hi[2] + 1) * h};
    const Vec3 base = between(c, s.at);
    const Vec3 mid = tmul(s.R, (lo + hi) * 0.5f - base), e = (hi - lo) * 0.5f;
    const Vec3 ext{std::fabs(s.R.cx.x) * e.x + std::fabs(s.R.cx.y) * e.y + std::fabs(s.R.cx.z) * e.z,
                   std::fabs(s.R.cy.x) * e.x + std::fabs(s.R.cy.y) * e.y + std::fabs(s.R.cy.z) * e.z,
                   std::fabs(s.R.cz.x) * e.x + std::fabs(s.R.cz.y) * e.y + std::fabs(s.R.cz.z) * e.z};
    const Aabb box{mid - ext, mid + ext};
    const Stamper st{*this, s, r, base, 1.0f / h};
    if (s.mesh) forTriangles(*s.mesh, box, st);
    else if (s.field) forTriangles(*s.field, box, st);
    else if (s.voxels) forTriangles(*s.voxels, box, st);
}

size_t Grid::bytes() const {
    return pool.capacity() * sizeof(Page) + (fixedPage.capacity() + page.capacity() + freePages.capacity() + movingPages.capacity()) * 4 + dirty.capacity();
}

}  // namespace d3::phys::dim3::flux
