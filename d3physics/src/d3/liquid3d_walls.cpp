// D3 Physics 3D, Liquid: walls thinner than the cells, such as the sides of an open car bed.
//
// A wall of 4 cm fills a third of a face of 12.5 cm: by its share alone every face would stay open and the wall would leak.
// So the middle surface of a thin wall decides. Every cell middle is on one side of it; a face between two middles that it
// parts is shut. Three things follow from that:
//  - the pressures on both sides are apart, and both push the wall;
//  - the water between a cell middle and the wall moves with the wall. Its mass and its weight are added to the body, which
//    makes the push of still water exact again: that of a whole face less that of this water;
//  - particles give to and take from the nodes on their own side only, and are moved in the frame of the body along their
//    way, not only pushed out of where they ended: they never cross a wall.
// Limits: walls with less than two cells between them hold no pressure of their own; 64 plates at a time.
#include <algorithm>
#include <cmath>

#include "liquid3d_impl.h"
#include "world_impl.h"

namespace d3::phys::dim3 {

using namespace liq;

namespace {

constexpr float kRoom = 0.05f;     // share of a cell next to a plate that can still be water
constexpr float kSkin = 0.01f;     // cells that a particle stays away from a thin wall

Thin thinBox(Vec3 half) {
    int a = half.x <= half.y && half.x <= half.z ? 0 : (half.y <= half.z ? 1 : 2);
    Thin t;
    t.n = Vec3{};
    setAt(t.n, a, 1.0f);
    t.half = get(half, a);
    t.mid = minf(get(half, (a + 1) % 3), get(half, (a + 2) % 3));   // the second extent, for the moment
    return t;
}

// The thinnest direction of a hull, among the normals of its faces.
Thin thinHull(const Hull& u) {
    auto width = [&](size_t f) {
        float lo = 1e30f;
        for (const Vec3& v : u.verts) lo = minf(lo, dot(u.normals[f], v));
        return u.offsets[f] - lo;
    };
    Thin t;
    size_t best = 0;
    float least = 1e30f;
    std::vector<float> w(u.normals.size());
    for (size_t f = 0; f < w.size(); ++f) if ((w[f] = width(f)) < least) { least = w[f]; best = f; }
    t.n = u.normals[best];
    t.half = 0.5f * least;
    float second = 1e30f;
    for (size_t f = 0; f < w.size(); ++f) if (std::fabs(dot(u.normals[f], t.n)) < 0.3f) second = minf(second, w[f]);
    t.mid = second < 1e29f ? 0.5f * second : 0.0f;
    return t;
}

// Where the way a -> b, in the axes of the body, first comes nearer than the skin to a shape. Shapes are convex: slabs.
bool meets(const Hull1& u, float h, Vec3 a, Vec3 b, float& when, Vec3& normal) {
    const Vec3 p = tmul(u.R0, a - u.p0), d = tmul(u.R0, b - a);
    float in = -1e30f, out = when;
    Vec3 n{};
    auto plane = [&](Vec3 m, float off) {               // dot(m, x) <= off is inside
        const float s = dot(m, p) - off, v = dot(m, d);
        if (std::fabs(v) < 1e-9f) return s < 0;
        const float t = -s / v;
        if (v < 0) { if (t > in) { in = t; n = m; } }
        else out = minf(out, t);
        return true;
    };
    if (u.type == ShapeType::Hull) {
        for (int f = 0; f < u.faces; ++f) if (!plane(u.normals[f], u.offsets[f] / h + kSkin)) return false;
    } else if (u.type == ShapeType::Box) {
        for (int k = 0; k < 3; ++k) {
            Vec3 m{};
            setAt(m, k, 1.0f);
            if (!plane(m, get(u.half, k) + kSkin) || !plane(-m, get(u.half, k) + kSkin)) return false;
        }
    } else {                                            // round ones: a ball around the nearest place of the axis
        const float r = u.radius + kSkin, hy = u.type == ShapeType::Capsule ? u.half.y : 0.0f;
        for (int step = 0; step < 24; ++step) {         // walk as far as nothing can be
            const float t = step == 0 ? 0.0f : in, len = length(d);
            Vec3 x = p + d * t;
            x.y -= clampf(x.y, -hy, hy);
            const float away = length(x) - r;
            if (away < 1e-3f) {
                if (dot(x, d) >= 0) return false;       // on its way out
                when = maxf(t, 0.0f);
                normal = mul(u.R0, x * (1.0f / maxf(length(x), 1e-6f)));
                return true;
            }
            in = t + away / maxf(len, 1e-6f);
            if (in >= out) return false;
        }
        return false;
    }
    if (!(in < out) || out <= 0) return false;
    if (in < 0) {
        // It starts within the skin: only the face it is nearest to counts, and only if it goes on into it.
        float most = -1e30f;
        auto near = [&](Vec3 m, float off) { const float s = dot(m, p) - off; if (s > most) { most = s; n = m; } };
        if (u.type == ShapeType::Hull) for (int f = 0; f < u.faces; ++f) near(u.normals[f], u.offsets[f] / h + kSkin);
        else for (int k = 0; k < 3; ++k) { Vec3 m{}; setAt(m, k, 1.0f); near(m, get(u.half, k) + kSkin); near(-m, get(u.half, k) + kSkin); }
        if (dot(n, d) >= -1e-7f) return false;
        in = 0;
    }
    when = in;
    normal = mul(u.R0, n);
    return true;
}

bool holds(const float* reach, Vec3 lo, Vec3 hi, float more) {
    return hi.x > reach[0] - more && hi.y > reach[1] - more && hi.z > reach[2] - more && lo.x < reach[3] + more && lo.y < reach[4] + more && lo.z < reach[5] + more;
}

}  // namespace

void Liquid::Data::findThin(World* world) {
    thinOf.clear();
    World::Data& wd = world->data();
    for (Swimmer& s : swimmers) {
        s.thin = false;
        int filled = 0;   // with its hollows full a body has no thin walls
        for (const Lid& l : lids) filled += l.body == s.id;
        for (int32_t i = wd.bodies[size_t(s.slot)].shape; i >= 0; i = wd.shapes[size_t(i)].next) {
            const Shape& sh = wd.shapes[size_t(i)];
            if (!isWall(sh)) continue;
            Thin t;
            if (filled) {}
            else if (sh.c.type == ShapeType::Box) t = thinBox(sh.c.half);
            else if (sh.c.type == ShapeType::Hull && sh.hull->bounds.hi.x - sh.hull->bounds.lo.x > 0) {
                // only a look when it can be thin at all
                const Vec3 e = sh.hull->bounds.hi - sh.hull->bounds.lo;
                if (sh.hull->volume < 2.0f * h * maxf(e.x * e.y, maxf(e.y * e.z, e.x * e.z)) * 1.5f) t = thinHull(*sh.hull);
            }
            const float second = t.mid;
            t.on = t.half > 0 && 2 * t.half < 2 * h && second > h && second > 2 * t.half;
            t.mid = 0;
            if (t.on && sh.c.type == ShapeType::Hull) {
                float lo = 1e30f, hi = -1e30f;
                for (const Vec3& v : sh.hull->verts) { const float d = dot(t.n, v); lo = minf(lo, d); hi = maxf(hi, d); }
                t.mid = 0.5f * (lo + hi);
            }
            s.thin = s.thin || t.on;
            thinOf.push_back(t);
        }
        thinOf.resize(thinOf.size() + size_t(filled));
        sweeps = sweeps || s.thin;
    }
}

void Liquid::Data::makePlates() {
    if (!plates.empty()) std::fill(cellPlates.begin(), cellPlates.end(), uint64_t(0));
    plates.clear();
    for (size_t q = 0; q < swimmers.size(); ++q) {
        Swimmer& s = swimmers[q];
        if (!s.thin) continue;
        for (int u = s.hull0; u < s.hull1 && plates.size() < 64; ++u) {
            const Thin& t = thinOf[size_t(u)];
            if (!t.on) continue;
            Plate p;
            p.u = hulls[size_t(u)];
            p.n = mul(p.u.R, t.n);
            p.mid = dot(p.n, p.u.p) + t.mid / h;
            p.half = t.half / h;
            p.margin = 0.75f * t.half / h + 0.02f;
            p.swimmer = int32_t(q);
            p.down = minf(p.n.x, 0) + minf(p.n.y, 0) + minf(p.n.z, 0);
            p.up = maxf(p.n.x, 0) + maxf(p.n.y, 0) + maxf(p.n.z, 0);
            plates.push_back(p);
        }
    }
    if (plates.empty()) return;
    if (cellPlates.size() != cells()) { cellPlates.assign(cells(), 0); for (auto& v : shut) v.assign(cells(), 0); }
    for (size_t q = 0; q < plates.size(); ++q) {
        const Plate& p = plates[q];
        const Swimmer& s = swimmers[size_t(p.swimmer)];
        const float wide = 1.5f * (std::fabs(p.n.x) + std::fabs(p.n.y) + std::fabs(p.n.z)) + 0.01f, more = 1.5f + p.margin;
        const int size[3] = {sx, sy, sz};
        int b[6];
        for (int a = 0; a < 3; ++a) {
            b[a] = std::clamp(int(std::floor(get(p.u.lo, a) - more - 0.5f)), std::max(1, s.box[a] - 1), size[a] - 2);
            b[a + 3] = std::clamp(int(std::floor(get(p.u.hi, a) + more + 0.5f)), 1, std::min(size[a] - 2, s.box[a + 3] + 1));
        }
        for (int k = b[2]; k <= b[5]; ++k)
            for (int j = b[1]; j <= b[4]; ++j)
                for (int i = b[0]; i <= b[3]; ++i) {
                    if (std::fabs(p.n.x * (float(i) + 0.5f) + p.n.y * (float(j) + 0.5f) + p.n.z * (float(k) + 0.5f) - p.mid) > wide) continue;
                    const size_t c = size_t(at(i, j, k));
                    cellPlates[c] |= uint64_t(1) << q;
                    nearby[c] |= 4;
                }
    }
}

// Surely inside of a box, asked before the dearer distance: most ways through a wall cross it far from its edges.
static D3_INLINE bool insideBox(const Hull1& u, Vec3 x) {
    if (u.type != ShapeType::Box) return false;
    const Vec3 l = vabs(tmul(u.R, x - u.p));
    return l.x < u.half.x && l.y < u.half.y && l.z < u.half.z;
}

bool Liquid::Data::parted(uint64_t which, Vec3 a, Vec3 b) const {
    for (size_t q = 0; which; ++q, which >>= 1) {
        if (!(which & 1)) continue;
        const Plate& p = plates[q];
        const float da = dot(p.n, a) - p.mid, db = dot(p.n, b) - p.mid;
        if ((da >= 0) == (db >= 0)) continue;
        const Vec3 x = a + (b - a) * (da / (da - db));
        Vec3 n;
        if (insideBox(p.u, x) || distanceTo(p.u, x, h, n) <= p.margin) return true;
    }
    return false;
}

bool Liquid::Data::shutFace(int axis, int i, int j, int k, uint64_t which, int& by) const {
    const Vec3 b{float(i) + 0.5f, float(j) + 0.5f, float(k) + 0.5f};
    Vec3 a = b;
    setAt(a, axis, get(a, axis) - 1.0f);
    for (int q = 0; which; ++q, which >>= 1)
        if ((which & 1) && parted(uint64_t(1) << q, a, b)) { by = q; return true; }
    return false;
}

// How much of the cell around `m` is room for water of the side that `from` is on. Where a wall goes through it, that is
// the part on this side, whichever side the middle is on: counted whole or not at all, cells in corners seem half empty,
// and the water around them pushes into them without end.
float Liquid::Data::ownRoom(int c, Vec3 from, Vec3 m, uint64_t which) const {
    float part[3] = {1, 1, 1};     // by the axis a wall stands across: pieces of one wall overlap, walls of a corner multiply
    bool cut = false;
    for (size_t q = 0; which; ++q, which >>= 1) {
        if (!(which & 1)) continue;
        const Plate& p = plates[q];
        const float wide = std::fabs(p.n.x) + std::fabs(p.n.y) + std::fabs(p.n.z);
        const float here = dot(p.n, from) - p.mid, there = dot(p.n, m) - p.mid;
        const float side = here >= 0 ? there : -there;         // of the middle: negative across the wall
        if (side >= 0.5f * wide + p.half) continue;            // the wall does not reach into the cell
        Vec3 n;
        const Vec3 x = m - p.n * there;
        if (!insideBox(p.u, x) && distanceTo(p.u, x, h, n) > p.margin) continue;   // past its edge
        const Vec3 n2 = vabs(p.n);
        float& mine = part[n2.x >= n2.y && n2.x >= n2.z ? 0 : (n2.y >= n2.z ? 1 : 2)];
        mine = minf(mine, clampf((side - p.half) / wide + 0.5f, 0.0f, 1.0f));
        cut = true;
    }
    return cut ? part[0] * part[1] * part[2] * roomStatic[size_t(c)] : room[size_t(c)];
}

// Next to a plate the faces of a cell get weight from this side only: what would it be if all there were full?
void Liquid::Data::besideCells() {
    beside.clear();
    if (plates.empty()) return;
    const int layers = sz - 2;
    if (besideParts.size() < size_t(layers)) besideParts.resize(size_t(layers));
    jobs->chunks(layers, 1, [&](int part, int b0, int, int) {
        std::vector<Beside>& mine = besideParts[size_t(part)];
        mine.clear();
        const int k = b0 + 1;
        for (int j = 1; j < sy - 1; ++j)
            for (int i = 1; i < sx - 1; ++i) {
                const int c = at(i, j, k);
                if (!(nearby[size_t(c)] & 4)) continue;
                if (mine.capacity() < size_t(sx) * size_t(sy)) mine.reserve(size_t(sx) * size_t(sy));
                const uint64_t which = cellPlates[size_t(c)];
                const Vec3 middle{float(i) + 0.5f, float(j) + 0.5f, float(k) + 0.5f};
                // which of the 27 around are on this side
                float free[27];
                uint64_t cuts[27] = {};    // the walls that reach into it, and some that nearly do: ownRoom() looks closer
                { int p1 = 0; for (uint64_t m = which; m; ++p1, m >>= 1) {
                    if (!(m & 1)) continue;
                    const Plate& p = plates[size_t(p1)];
                    const float here = dot(p.n, middle) - p.mid, most = 0.5f * (p.up - p.down) + p.half + 1e-3f;
                    const Vec3 up = here >= 0 ? p.n : -p.n;
                    for (int q = 0; q < 27; ++q) if (std::fabs(here) + up.x * float(q % 3 - 1) + up.y * float(q / 3 % 3 - 1) + up.z * float(q / 9 - 1) < most) cuts[q] |= uint64_t(1) << p1;
                } }
                for (int q = 0; q < 27; ++q) {
                    const int di = q % 3 - 1, dj = q / 3 % 3 - 1, dk = q / 9 - 1;
                    if (!cuts[q]) { free[q] = room[size_t(c + di + dj * sx + dk * sx * sy)]; continue; }
                    free[q] = ownRoom(c + di + dj * sx + dk * sx * sy, middle, middle + Vec3{float(di), float(dj), float(dk)}, cuts[q]);
                }
                static const float w[3] = {0.125f, 0.75f, 0.125f};
                float all = 0;
                for (int a = 0; a < 3; ++a) {
                    const int step = a == 0 ? 1 : (a == 1 ? 3 : 9), p = a == 0 ? 3 : 1, r = a == 2 ? 3 : 9;
                    for (int side = 0; side < 2; ++side) {
                        if (shut[a][size_t(side ? c + stride[a] : c)]) continue;
                        for (int m = 0; m < 3; ++m)
                            for (int n = 0; n < 3; ++n) {
                                const int q = 13 + (m - 1) * p + (n - 1) * r;
                                all += 4.0f * w[m] * w[n] * (free[q] + free[q + (side ? step : -step)]);
                            }
                    }
                }
                mine.push_back({c, all});
            }
    }, "liquid walls.besideCells");
    for (int q = 0; q < layers; ++q) beside.insert(beside.end(), besideParts[size_t(q)].begin(), besideParts[size_t(q)].end());
}

void Liquid::Data::fillBeside() {
    jobs->range(int(beside.size()), 512, [&](int b, int e, int) {
        for (int q = b; q < e; ++q) {
            const Beside& o = beside[size_t(q)];
            float s = 0;
            for (int a = 0; a < 3; ++a)
                for (int side = 0; side < 2; ++side) {
                    const size_t f = size_t(side ? o.c + stride[a] : o.c);
                    if (!shut[a][f]) s += pair[a][2 * f + 1];
                }
            const float f = o.all > 1.0f ? s / o.all : 0.0f;
            fill[size_t(o.c)] = f;
            gap[size_t(o.c)] = room[size_t(o.c)] >= kRoom && f >= 0.5f ? 1.0f : 0.0f;   // corners of 4 cm walls leave less than half
        }
    }, "liquid walls.fillBeside");
}

// Which of these cells are air.
void Liquid::Data::airBeside() {
    for (const Beside& o : beside) gap[size_t(o.c)] = room[size_t(o.c)] >= kRoom && wet[size_t(o.c)] == 0 ? 1.0f : 0.0f;
}

namespace {
struct Nodes { int i, j, k; float fx, fy, fz; };
inline Nodes nodesOf(Vec3 x, int axis) {
    Vec3 y = x - Vec3{0.5f, 0.5f, 0.5f};
    setAt(y, axis, get(x, axis));
    const int i = int(y.x), j = int(y.y), k = int(y.z);
    return {i, j, k, y.x - float(i), y.y - float(j), y.z - float(k)};
}
inline Vec3 nodeAt(const Nodes& o, int q, int axis) {
    Vec3 x{float(o.i + (q & 1)) + 0.5f, float(o.j + (q >> 1 & 1)) + 0.5f, float(o.k + (q >> 2)) + 0.5f};
    setAt(x, axis, get(x, axis) - 0.5f);
    return x;
}
inline float weightOf(const Nodes& o, int q) { return (q & 1 ? o.fx : 1 - o.fx) * (q & 2 ? o.fy : 1 - o.fy) * (q & 4 ? o.fz : 1 - o.fz); }
}  // namespace

// Those of the plates that can stand between x and a node next to it, less than a cell away along each axis.
bool Liquid::Data::nearOnly(Vec3 x, uint64_t which, NearPlates& out) const {
    out.n = 0;
    uint64_t m = which;
    for (int32_t q = 0; m; ++q, m >>= 1) {
        if (!(m & 1)) continue;
        const Plate& p = plates[size_t(q)];
        const float here = dot(p.n, x) - p.mid;
        if (!(std::fabs(here) < p.up - p.down + 0.01f)) continue;
        out.of[out.n].q = q;
        out.of[out.n++].here = here;
    }
    return out.n > 0;
}

// Which nodes of an axis a particle deals with, and their weights. In a cell whose middle is behind the wall it may see
// hardly any: then those half a cell further in.
float Liquid::Data::seen(Vec3 x, int axis, const NearPlates& near, uint64_t which, int32_t* node, float* weight) const {
    float all = 0;
    for (int round = 0; round < 2; ++round) {
        if (round) {
            Vec3 y = x;
            uint64_t m = which;
            for (size_t q = 0; m; ++q, m >>= 1) {
                if (!(m & 1)) continue;
                const float d = dot(plates[q].n, x) - plates[q].mid;
                Vec3 n;
                if (std::fabs(d) < 0.9f && distanceTo(plates[q].u, x, h, n) < 0.9f) y += plates[q].n * (d >= 0 ? 0.5f : -0.5f);
            }
            if (parted(which, x, y)) return all;
            x = vmin(vmax(y, Vec3{1.5f, 1.5f, 1.5f}), Vec3{float(sx) - 2.0f, float(sy) - 2.0f, float(sz) - 2.0f});
        }
        const Nodes o = nodesOf(x, axis);
        // Most plates have the particle and all eight nodes on one side. The margin is far above the rounding, so that what is
        // left out here is what parted() would say no to.
        struct Close { int32_t plate; Vec3 n; float first; bool above; } close[64];
        int closeN = 0;
        const Vec3 first = nodeAt(o, 0, axis) - x;
        const auto look = [&](int q, float here) {
            const Plate& p = plates[size_t(q)];
            const float d = here + dot(p.n, first);
            if (here >= 0 ? d + p.down > 1e-3f : d + p.up < -1e-3f) return;
            close[closeN++] = {q, p.n, d, here >= 0};
        };
        if (!round) for (int m = 0; m < near.n; ++m) look(near.of[m].q, near.of[m].here);
        else { int q = 0; for (uint64_t m = which; m; ++q, m >>= 1) if (m & 1) look(q, dot(plates[size_t(q)].n, x) - plates[size_t(q)].mid); }
        const int c = at(o.i, o.j, o.k);
        const F4 wx = set(1 - o.fx, o.fx, 1 - o.fx, o.fx), wy = set(1 - o.fy, 1 - o.fy, o.fy, o.fy);
        storeu(weight, wx * wy * splat(1 - o.fz));
        storeu(weight + 4, wx * wy * splat(o.fz));
        for (int q = 0; q < 4; ++q) { node[q] = c + (q & 1) + (q >> 1) * sx; node[q + 4] = node[q] + sx * sy; }
        for (int m = 0; m < closeN; ++m) {
            const Close& p = close[m];
            const F4 d0 = set(p.first, p.first + p.n.x, p.first + p.n.y, p.first + p.n.x + p.n.y), d1 = d0 + splat(p.n.z);
            uint32_t across = uint32_t(p.above ? bits(d0 < splat(1e-3f)) | bits(d1 < splat(1e-3f)) << 4 : bits(d0 > splat(-1e-3f)) | bits(d1 > splat(-1e-3f)) << 4);
            for (int q = 0; across; ++q, across >>= 1)
                if ((across & 1) && weight[q] != 0 && shut[axis][size_t(node[q])] != p.plate + 1 && parted(uint64_t(1) << p.plate, x, nodeAt(o, q, axis))) weight[q] = 0;
        }
        all = 0;
        for (int q = 0; q < 8; ++q) all += weight[q];
        if (!closeN) break;   // they make 1
        if (all > 0.2f) break;
    }
    return all;
}

void Liquid::Data::giveCut(const Grain& g, int32_t index, uint64_t which, const NearPlates& near) {
    const Vec3 x{g.x, g.y, g.z};
    const float v[3] = {g.u, g.v, g.w};
    Seen mine;
    const int32_t slot = cache.n.fetch_add(1, std::memory_order_relaxed);
    const bool room1 = size_t(slot) < cache.of.size();
    Seen& keep = room1 ? cache.of[size_t(slot)] : mine;
    if (room1) cache.at[size_t(index)] = slot;
    keep.x = x;
    for (int a = 0; a < 3; ++a) {
        const int32_t* node = keep.node[a]; const float* weight = keep.weight[a];
        keep.all[a] = seen(x, a, near, which, keep.node[a], keep.weight[a]);
        for (int q = 0; q < 8; ++q) {
            const size_t c = size_t(node[q]);
            const float w = weight[q];
            if (w <= 0) continue;
            pair[a][2 * c] += w * v[a];
            pair[a][2 * c + 1] += w;
        }
    }
}

Vec3 Liquid::Data::takeCut(const Grain& g, int32_t index, uint64_t which, const NearPlates& near, Vec3& way) const {
    const Vec3 x{g.x, g.y, g.z}, own{g.u, g.v, g.w}, free = own + Vec3{0, fallNow, 0};
    Vec3 v;
    const int32_t slot = size_t(index) < cache.at.size() ? cache.at[size_t(index)] : -1;
    const Seen* kept = slot >= 0 ? &cache.of[size_t(slot)] : nullptr;
    if (kept && !(kept->x.x == x.x && kept->x.y == x.y && kept->x.z == x.z)) kept = nullptr;
    for (int a = 0; a < 3; ++a) {
        int32_t node1[8]; float weight1[8];
        const float all = kept ? kept->all[a] : seen(x, a, near, which, node1, weight1);
        const int32_t* node = kept ? kept->node[a] : node1;
        const float* weight = kept ? kept->weight[a] : weight1;
        float now = 0, change = 0;
        for (int q = 0; q < 8; ++q) {
            const size_t c = size_t(node[q]);
            const float w = weight[q];
            if (w <= 0) continue;
            const int by = shut[a][c];
            if (!by) { now += w * pair[a][2 * c]; change += w * pair[a][2 * c + 1]; continue; }
            // A shut face gives no flow but a wall: along it the water slides, and it does not hold what leaves it.
            const Plate& p = plates[size_t(by - 1)];
            const Swimmer& s = swimmers[size_t(p.swimmer)];
            const int32_t i = node[q] % sx, j = (node[q] / sx) % sy, k = node[q] / (sx * sy);
            Vec3 y{float(i) + 0.5f, float(j) + 0.5f, float(k) + 0.5f};
            setAt(y, a, get(y, a) - 0.5f);
            const Vec3 n = dot(p.n, x) >= p.mid ? p.n : -p.n;
            float into = dot(n, free - s.v - cross(s.w, (y - s.x0) * h));
            const size_t mine = get(x, a) >= get(y, a) ? c : c - size_t(stride[a]);
            if (into > 0 && !(wet[mine] > 0 && press[mine] > 0)) into = 0;
            const float u = get(free, a) - get(n, a) * into;
            now += w * u;
            change += w * (u - get(own, a));
        }
        if (all > 1e-6f) { now /= all; change /= all; } else { now = get(free, a); change = now - get(own, a); }
        setAt(way, a, now);
        setAt(v, a, now + flip * (get(own, a) + change - now));
    }
    return v;
}

// The water between shut faces and the middles of the cells: part of the body from here on.
void Liquid::Data::capture() {
    for (Swimmer& s : swimmers) {
        s.loaded = false;
        if (!s.thin) continue;
        for (int f = s.face0; f < s.face1; ++f) {
            SkinFace& o = skin[size_t(f)];
            if (!o.shut) continue;
            // The pressure is known in the middles: what lies between them and the wall rests on the wall. In cells that are
            // no water yet it is what the particles say.
            const float seen1 = pair[o.axis][size_t(o.c) * 2 + 1] * 0.125f;
            const bool w0 = wet[size_t(o.c - stride[o.axis])] > 0, w1 = wet[size_t(o.c)] > 0;
            float sure = (w0 ? o.below : 0.0f) + (w1 ? o.above : 0.0f);
            if (!w0 || !w1) sure += maxf(seen1 - maxf(sure, 0.0f), 0.0f) * (w0 || w1 ? 0.0f : 1.0f);
            o.weight = sure * o.part;
            o.water = maxf(o.weight, 0.0f);
            o.flow = pair[o.axis][size_t(o.c) * 2];
        }
        if (!s.moves) continue;
        double A[6][12] = {}, r[6] = {};
        for (int f = s.face0; f < s.face1; ++f) {
            const SkinFace& o = skin[size_t(f)];
            if (!o.shut) continue;
            const double m = double(impulseUnit) * double(o.water);
            const int i = o.c % sx, j = (o.c / sx) % sy, k = o.c / (sx * sy);
            Vec3 at0{float(i) + 0.5f, float(j) + 0.5f, float(k) + 0.5f}, e;
            setAt(at0, o.axis, get(at0, o.axis) - 0.5f);
            setAt(e, o.axis, 1.0f);
            const Vec3 t = cross((at0 - s.x) * h, e);
            const double J[6] = {e.x, e.y, e.z, t.x, t.y, t.z};
            const float n = get(plates[size_t(shut[o.axis][size_t(o.c)] - 1)].n, o.axis);
            const double mn = m * double(n) * double(n), give = mn * double(o.flow) + (o.axis == 1 ? double(impulseUnit) * double(o.weight) * double(fallNow) : 0.0);
            for (int a = 0; a < 6; ++a) { r[a] += J[a] * give; for (int b = 0; b < 6; ++b) A[a][b] += mn * J[a] * J[b]; }
        }
        // (M + A) V' = M V + r, and the inverse of M + A
        const double y[6] = {s.v.x, s.v.y, s.v.z, s.w.x, s.w.y, s.w.z};
        for (int a = 0; a < 6; ++a) for (int b = 0; b < 6; ++b) r[a] -= A[a][b] * y[b];
        const Sym3 I = inverse(s.invI);
        for (int a = 0; a < 3; ++a) A[a][a] += double(s.mass);
        const double In[3][3] = {{I.xx, I.xy, I.xz}, {I.xy, I.yy, I.yz}, {I.xz, I.yz, I.zz}};
        for (int a = 0; a < 3; ++a) for (int b = 0; b < 3; ++b) A[a + 3][b + 3] += In[a][b];
        for (int a = 0; a < 6; ++a) A[a][a + 6] = 1;
        bool good = true;
        for (int a = 0; a < 6 && good; ++a) {           // positive definite: no pivots
            const double d = A[a][a];
            if (!(d > 1e-30)) { good = false; break; }
            for (int b = 0; b < 12; ++b) A[a][b] /= d;
            for (int q = 0; q < 6; ++q) {
                if (q == a) continue;
                const double l = A[q][a];
                if (l != 0) for (int b = 0; b < 12; ++b) A[q][b] -= l * A[a][b];
            }
        }
        if (!good) continue;
        s.loaded = true;
        double dv[6] = {};
        for (int a = 0; a < 6; ++a) for (int b = 0; b < 6; ++b) { s.K[a][b] = float(0.5 * (A[a][b + 6] + A[b][a + 6])); dv[a] += A[a][b + 6] * r[b]; }
        s.v += Vec3{float(dv[0]), float(dv[1]), float(dv[2])};
        s.w += Vec3{float(dv[3]), float(dv[4]), float(dv[5])};
    }
}

void Liquid::Data::captured() {
    for (Swimmer& s : swimmers) {
        if (!s.thin) continue;
        const Vec3 v = s.v + s.dv, w = s.w + s.dw;
        double F[3] = {}, T[3] = {};
        for (int f = s.face0; f < s.face1; ++f) {
            const SkinFace& o = skin[size_t(f)];
            if (!o.shut) continue;
            const double m = double(impulseUnit) * double(o.water);
            const int i = o.c % sx, j = (o.c / sx) % sy, k = o.c / (sx * sy);
            Vec3 at0{float(i) + 0.5f, float(j) + 0.5f, float(k) + 0.5f}, e;
            setAt(at0, o.axis, get(at0, o.axis) - 0.5f);
            const Vec3 arm = (at0 - s.x) * h;
            const float n = get(plates[size_t(shut[o.axis][size_t(o.c)] - 1)].n, o.axis);
            setAt(e, o.axis, float(m * double(n) * double(n) * (double(o.flow) - double(get(v + cross(w, arm), o.axis))) + (o.axis == 1 ? double(impulseUnit) * double(o.weight) * double(fallNow) : 0.0)));
            const Vec3 t = cross(arm, e);
            for (int a = 0; a < 3; ++a) { F[a] += double(get(e, a)); T[a] += double(get(t, a)); }
        }
        s.gain += Vec3{float(F[0]), float(F[1]), float(F[2])};
        s.gainTurn += Vec3{float(T[0]), float(T[1]), float(T[2])};
    }
}

// The way of a particle from -> to while the bodies with thin walls go from x0, q0 to x, q: along it, and along the walls it
// meets. The end is outside of every shape of the last body it meets.
// Cells that the bounds of a hull touch: most particles are in none of them.
void Liquid::Data::markReach() {
    inReach.assign(cells(), 0);
    for (const Hull1& u : hulls) {
        int b[6];
        for (int a = 0; a < 3; ++a) {
            const int top1 = (a == 0 ? sx : a == 1 ? sy : sz) - 1;
            b[a] = int(clampf(std::floor(get(u.lo, a)), 0.0f, float(top1)));
            b[a + 3] = int(clampf(std::floor(get(u.hi, a)), 0.0f, float(top1)));
        }
        for (int k = b[2]; k <= b[5]; ++k) for (int j = b[1]; j <= b[4]; ++j) std::fill_n(&inReach[size_t(at(b[0], j, k))], b[3] - b[0] + 1, uint8_t(1));
    }
}

void Liquid::Data::aim() {
    markReach();
    sweepers.resize(swimmers.size());
    for (size_t k = 0; k < swimmers.size(); ++k) {
        const Swimmer& s = swimmers[k];
        Sweeper& o = sweepers[k];
        o = {};
        const auto put = [](float* to, const Mat3& m, Vec3 x) {
            const Vec3 one[4] = {mul(m, Vec3{1, 0, 0}), mul(m, Vec3{0, 1, 0}), mul(m, Vec3{0, 0, 1}), x};
            for (int c = 0; c < 4; ++c) for (int a = 0; a < 3; ++a) to[4 * c + a] = get(one[c], a);
        };
        put(o.then, toMat3(conj(s.q0)), s.x0);
        put(o.now, toMat3(conj(s.q)), s.x);
        for (int a = 0; a < 3; ++a) { o.least[a] = minf(s.reach0[a], s.reach1[a]) - 2 * kSkin; o.most[a] = maxf(s.reach0[a + 3], s.reach1[a + 3]) + 2 * kSkin; }
        o.least[3] = -1; o.most[3] = 1;
    }
    constexpr float kMore = kSkin + 2e-3f;   // far above the rounding: a quick no is one of the exact test, too
    hullBounds.resize(hulls.size() * 8);
    for (size_t u = 0; u < hulls.size(); ++u)
        for (int a = 0; a < 4; ++a) {
            hullBounds[u * 8 + size_t(a)] = a < 3 ? get(hulls[u].lo0, a) - kMore : -1;
            hullBounds[u * 8 + size_t(a) + 4] = a < 3 ? get(hulls[u].hi0, a) + kMore : 1;
        }
}

Vec3 Liquid::Data::swept(Vec3 from, Vec3 to, Vec3* v, bool& stuck) const {
    int bodies = 0, close = 0;
    for (int pass = 0; pass < 3; ++pass) {
    bodies = 0;
    for (const Swimmer& s : swimmers) {
        {   // the way in the axes of the body, roughly: does it come near the bounds of any shape?
            const Sweeper& quick = sweepers[size_t(&s - swimmers.data())];
            const F4 p = set(from.x, from.y, from.z, 0.0f), q = set(to.x, to.y, to.z, 0.0f);
            if (bits((max(p, q) <= loadu(quick.least)) | (min(p, q) >= loadu(quick.most)))) continue;
            const auto into = [](const float* m, F4 x) {
                alignas(16) float d[4];
                store(d, x - loadu(m + 12));
                return loadu(m) * splat(d[0]) + loadu(m + 4) * splat(d[1]) + loadu(m + 8) * splat(d[2]);
            };
            const F4 a = into(quick.then, p), b = into(quick.now, q), least = min(a, b), most = max(a, b);
            bool any = false;
            for (int u = s.hull0; u < s.hull1 && !any; ++u) {
                const float* bound = &hullBounds[size_t(u) * 8];
                any = !bits((most < loadu(bound)) | (least > loadu(bound + 4)));
            }
            if (!any) continue;
            ++close;
        }
        Vec3 a = rotate(conj(s.q0), from - s.x0), b = rotate(conj(s.q), to - s.x);
        bool met = false;
        for (int round = 0;; ++round) {
            float when = 1;
            Vec3 n;
            bool any = false;
            for (int u = s.hull0; u < s.hull1; ++u) {
                const Hull1& q = hulls[size_t(u)];
                if (maxf(a.x, b.x) < q.lo0.x - kSkin || maxf(a.y, b.y) < q.lo0.y - kSkin || maxf(a.z, b.z) < q.lo0.z - kSkin ||
                    minf(a.x, b.x) > q.hi0.x + kSkin || minf(a.y, b.y) > q.hi0.y + kSkin || minf(a.z, b.z) > q.hi0.z + kSkin) continue;
                Vec3 m;
                if (meets(q, h, a, b, when, m)) { any = true; n = m; }
            }
            if (!any) break;
            met = true;
            a += (b - a) * maxf(when, 0.0f);
            const Vec3 out = rotate(s.q, n);
            if (v) *v -= out * minf(0.0f, dot(*v - s.v - cross(s.w, rotate(s.q, a) * h), out));
            if (round == 5) { b = a; break; }
            b -= n * (dot(b - a, n) - 1e-5f);
        }
        if (met) { to = s.x + rotate(s.q, b); ++bodies; }
    }
    if (!close) return to;   // and it is in none of them
    if (bodies < 2) return outOfHulls(to, v);   // between two bodies: what one has moved, the other must see again
    }
    to = outOfHulls(to, v);
    stuck = inHulls(to, 0);
    return to;
}

// A way can start inside of a shape: where hulls overlap, or where a body came to the water and not the water to it. Stopping
// does not get such a particle out. It leaves by the nearest side, which for a thin wall is always the side it is on; never
// through a plate.
Vec3 Liquid::Data::outOfHulls(Vec3 x, Vec3* v) const {
    if (x.x >= 0 && x.y >= 0 && x.z >= 0 && x.x < float(sx) && x.y < float(sy) && x.z < float(sz) && !inReach[size_t(at(int(x.x), int(x.y), int(x.z)))]) return x;
    for (int round = 0; round < 2; ++round) {
        bool moved = false;
        for (const Swimmer& s : swimmers)
            for (int q = s.hull0; q < s.hull1; ++q) {
                const Hull1& u = hulls[size_t(q)];
                if (x.x < u.lo.x || x.y < u.lo.y || x.z < u.lo.z || x.x > u.hi.x || x.y > u.hi.y || x.z > u.hi.z) continue;
                Vec3 n;
                const float d = distanceTo(u, x, h, n);
                if (d >= -1e-4f) continue;
                const Vec3 y = x + n * (kSkin - d);
                if (!plates.empty() && parted(cellPlates[size_t(at(int(x.x), int(x.y), int(x.z)))], x, y)) continue;
                x = y;
                moved = true;
                if (v) *v -= n * minf(0.0f, dot(*v - s.v - cross(s.w, (x - s.x) * h), n));
            }
        if (!moved) return x;
    }
    if (!inHulls(x, 1e-4f)) return x;
    // Where two hulls share a face, the way out of one leads into the other: the nearest face that leads out of all.
    Vec3 best = x;
    float near = 1e30f;
    const uint64_t which = plates.empty() ? 0 : cellPlates[size_t(at(int(x.x), int(x.y), int(x.z)))];
    for (const Hull1& u : hulls) {
        if ((u.type != ShapeType::Hull && u.type != ShapeType::Box) || x.x < u.lo.x - kSkin || x.y < u.lo.y - kSkin || x.z < u.lo.z - kSkin || x.x > u.hi.x + kSkin || x.y > u.hi.y + kSkin || x.z > u.hi.z + kSkin) continue;
        const Vec3 l = tmul(u.R, x - u.p) * h;
        const bool box = u.type == ShapeType::Box;
        for (int f = 0; f < (box ? 6 : u.faces); ++f) {
            Vec3 n;
            if (box) setAt(n, f >> 1, f & 1 ? -1.0f : 1.0f); else n = u.normals[f];
            const float way = ((box ? get(u.half, f >> 1) * h : u.offsets[f]) - dot(n, l)) / h + kSkin;
            if (!(way > 0) || way >= near) continue;
            const Vec3 y = x + mul(u.R, n) * way;
            if (inHulls(y, 1e-4f) || (which && parted(which, x, y))) continue;
            near = way;
            best = y;
        }
    }
    return best;
}

void Liquid::Data::dropCrushed() {
    int32_t n = 0;
    for (int32_t a = 0; a < count; ++a) {
        if (crushed[size_t(a)]) continue;
        if (n != a) { grains[size_t(n)] = grains[size_t(a)]; keys[size_t(n)] = keys[size_t(a)]; }
        ++n;
    }
    if (n == count) return;
    ledger += count - n;                                // LiquidZone counts by itself what is there
    count = n;
    stats.particles = n;
}

// Water that was poured without a look at the bodies: what is inside of them is not added after all.
void Liquid::Data::dropInside(int32_t from) {
    int32_t n = from;
    for (int32_t a = from; a < count; ++a) {
        if (inHulls({grains[size_t(a)].x, grains[size_t(a)].y, grains[size_t(a)].z}, 0)) continue;
        grains[size_t(n++)] = grains[size_t(a)];
    }
    count = n;
    grains.resize(size_t(n));
    keyed = false;
    stats.particles = n;
}

bool Liquid::Data::inHulls(Vec3 x, float margin) const {
    const float pad = margin >= 0 ? 0.001f : 1.0f;
    for (const Hull1& u : hulls) {
        if (x.x < u.lo.x - pad || x.y < u.lo.y - pad || x.z < u.lo.z - pad || x.x > u.hi.x + pad || x.y > u.hi.y + pad || x.z > u.hi.z + pad) continue;
        Vec3 n;
        if (distanceTo(u, x, h, n) < -margin) return true;
    }
    return false;
}

void Liquid::Data::remember() {
    past.clear();
    if (sweeps) for (const Swimmer& s : swimmers) past.push_back({s.id, toWorld(s.x.x, s.x.y, s.x.z), s.q});
}

// Contacts, joints and the user move the bodies too: what the last step did not expect. The particles stand still while the
// walls go there, and are taken along by them. Around a body that is new here, or was put elsewhere, nothing is known:
// particles leave it by the nearest side.
void Liquid::Data::carry(World*) {
    bool any = false;
    for (Swimmer& s : swimmers) {
        s.x0 = s.x; s.q0 = s.q;
        std::copy(s.reach1, s.reach1 + 6, s.reach0);
        if (!sweeps) continue;
        any = true;
        const Past* old = nullptr;
        for (const Past& p : past) if (p.id == s.id) old = &p;
        const Vec3 x = old ? toGrid(old->x) : Vec3{};
        const float far = 8.0f + length(s.v) * 0.1f / h;
        if (!old || lengthSq(x - s.x) > far * far || std::fabs(old->q.x * s.q.x + old->q.y * s.q.y + old->q.z * s.q.z + old->q.w * s.q.w) < 0.7f) { s.fresh = true; continue; }
        s.fresh = false;
        s.x0 = x; s.q0 = old->q;
        Vec3 lo0{1e9f, 1e9f, 1e9f}, hi0 = -lo0;   // the bounds then: those in its own axes, turned
        for (int u = s.hull0; u < s.hull1; ++u) { lo0 = vmin(lo0, hulls[size_t(u)].lo0); hi0 = vmax(hi0, hulls[size_t(u)].hi0); }
        const Mat3 turn = toMat3(s.q0);
        const Vec3 mid = x + mul(turn, (lo0 + hi0) * 0.5f), half = (hi0 - lo0) * 0.5f;
        const Vec3 wide = vabs(mul(turn, Vec3{half.x, 0, 0})) + vabs(mul(turn, Vec3{0, half.y, 0})) + vabs(mul(turn, Vec3{0, 0, half.z})) + Vec3{0.01f, 0.01f, 0.01f};
        for (int a = 0; a < 3; ++a) { s.reach0[a] = get(mid, a) - get(wide, a); s.reach0[a + 3] = get(mid, a) + get(wide, a); }
    }
    if (any) {
        aim();
        const bool anew = std::any_of(swimmers.begin(), swimmers.end(), [](const Swimmer& s) { return s.fresh; });
        crushed.assign(size_t(count), 0);
        if (keys.size() < size_t(count)) keys.resize(size_t(count));
        const Vec3 lo{kPad - 0.9f, kPad - 0.9f, kPad - 0.9f}, hi{float(kPad + nx) + 0.9f, float(kPad + ny) + 0.9f, float(kPad + nz) + 0.9f};
        jobs->range(count, 4096, [&](int b, int e, int) {
            for (int a = b; a < e; ++a) {
                Grain& g = grains[size_t(a)];
                const Vec3 x{g.x, g.y, g.z};
                Vec3 y = x, v{g.u, g.v, g.w};
                if (!anew && !mayMeet(load(&g.x), load(&g.x))) continue;
                if (anew) for (const Swimmer& s : swimmers) {
                    if (!s.fresh || !holds(s.reach1, y, y, kSkin)) continue;
                    for (int u = s.hull0; u < s.hull1; ++u) {
                        Vec3 n;
                        const float d = distanceTo(hulls[size_t(u)], y, h, n);
                        if (d < kSkin) y += n * (kSkin - d);
                    }
                }
                bool stuck = false;
                y = swept(y, y, &v, stuck);
                if (stuck) crushed[size_t(a)] = 1;
                if (y.x == x.x && y.y == x.y && y.z == x.z) continue;
                const Vec3 o = y;
                y = vmin(vmax(y, lo), hi);
                if ((y.x != o.x || y.y != o.y || y.z != o.z) && inHulls(y, 0)) crushed[size_t(a)] = 1;
                g.x = y.x; g.y = y.y; g.z = y.z; g.u = v.x; g.v = v.y; g.w = v.z;
                if (keyed) keys[size_t(a)] = at(int(g.x), int(g.y), int(g.z));
            }
        }, "liquid walls.carry");
        dropCrushed();
    }
    for (Swimmer& s : swimmers) { s.x0 = s.x; s.q0 = s.q; std::copy(s.reach1, s.reach1 + 6, s.reach0); }
}

void Liquid::Data::settle(World& world) {
    unsettle();
    if (swimmers.empty() || count == 0) return;
    const World::Data& wd = world.data();
    const bool between = pending > 0;
    if (sweeps && between) return;   // nothing may be put through a thin wall, and which way it went is not known before it has moved
    hullsKept.swap(hulls);
    swimmersKept = swimmers;
    for (Swimmer& s : swimmers) {
        if (!wd.valid(s.id)) continue;
        const Body& b = wd.bodies[size_t(s.slot)];
        s.x = toGrid(b.x); s.q = b.q;
        if (b.type != BodyType::Static) { s.v = b.v; s.w = b.w; }
    }
    if (sweeps) {
        pose(&world);
        carry(&world);
        remember();
    } else {
        pose(&world);
        markReach();
        const size_t parts = size_t(count / 4096 + 1);
        if (asideParts.size() < parts) asideParts.resize(parts);
        for (auto& v : asideParts) v.clear();
        crushed.assign(size_t(count), 0);
        const Vec3 lo{float(kPad) + 1e-3f, float(kPad) + 1e-3f, float(kPad) + 1e-3f};
        const Vec3 hi{float(kPad + nx) - 1e-3f, float(kPad + ny) - 1e-3f, float(kPad + nz) - 1e-3f};
        jobs->chunks(count, 4096, [&](int part, int b, int e, int) {
            for (int a = b; a < e; ++a) {
                Grain& g = grains[size_t(a)];
                const Vec3 x{g.x, g.y, g.z};
                if (!inReach[size_t(at(int(x.x), int(x.y), int(x.z)))]) continue;
                if (!inHulls(x, 1e-4f)) continue;
                Vec3 v{g.u, g.v, g.w}, y = outOfHulls(x, &v);
                if (y.x == x.x && y.y == x.y && y.z == x.z) { if (!between) crushed[size_t(a)] = 1; continue; }
                for (int round = 0; round < 3; ++round) {   // not into the ground either
                    y = outOfGround(vmin(vmax(y, lo), hi), &v);
                    if (!inHulls(y, 1e-4f)) break;
                    y = outOfHulls(y, &v);
                }
                y = vmin(vmax(y, lo), hi);
                if (between) asideParts[size_t(part)].push_back({a, g});
                else if (inHulls(y, 1e-4f)) crushed[size_t(a)] = 1;
                g.x = y.x; g.y = y.y; g.z = y.z;
                if (between) continue;
                g.u = v.x; g.v = v.y; g.w = v.z;
                if (keyed) keys[size_t(a)] = at(int(g.x), int(g.y), int(g.z));
            }
        }, "liquid walls.settle");
        for (size_t p = 0; p < parts; ++p) aside.insert(aside.end(), asideParts[p].begin(), asideParts[p].end());
        if (!between) dropCrushed();
    }
    hulls.swap(hullsKept);
    swimmers.swap(swimmersKept);
}

void Liquid::Data::unsettle() {
    for (const Aside& a : aside) grains[size_t(a.grain)] = a.was;
    aside.clear();
}

}  // namespace d3::phys::dim3
