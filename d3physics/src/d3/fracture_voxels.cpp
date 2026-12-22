// Destruction of block worlds: a ball of cells goes away, what hangs in the air falls.
#include <algorithm>
#include <unordered_map>

#include "fracture_impl.h"

namespace d3::phys::dim3 {

namespace {

struct Cells {
    struct Size { int nx, ny, nz; } g;
    explicit Cells(const VoxelGrid& v) : g{v.nx, v.ny, v.nz} {}  // by value: the grid itself may be copied on the way
    size_t id(int x, int y, int z) const { return size_t(x) + size_t(g.nx) * (size_t(y) + size_t(g.ny) * size_t(z)); }
    void xyz(size_t i, int& x, int& y, int& z) const { x = int(i % size_t(g.nx)); y = int(i / size_t(g.nx) % size_t(g.ny)); z = int(i / (size_t(g.nx) * size_t(g.ny))); }
    template <class F> void around(size_t i, F&& f) const {
        int x, y, z;
        xyz(i, x, y, z);
        const size_t sy = size_t(g.nx), sz = size_t(g.nx) * size_t(g.ny);
        if (x > 0) f(i - 1);
        if (x + 1 < g.nx) f(i + 1);
        if (y > 0) f(i - sy);
        if (y + 1 < g.ny) f(i + sy);
        if (z > 0) f(i - sz);
        if (z + 1 < g.nz) f(i + sz);
    }
};

}  // namespace

Fracture::Carve Fracture::carveVoxels(int shape, const DVec3& center, float radius, float density) {
    Carve out;
    World& world = *d_->world;
    const VoxelGrid* g = world.voxels(shape);
    if (!g || !(radius > 0) || !std::isfinite(radius) || !(density > 0) || !std::isfinite(density) || !std::isfinite(center.x + center.y + center.z)) return out;
    World::Data& w = world.data();
    const Shape sh = w.shapes[size_t(slotOf(shape))];
    const Body was = w.bodies[size_t(sh.body)];
    const Transform pose{sh.userPosition, sh.userRotation};
    const Vec3 c = applyInv(pose, invRotate(userRotation(was), between(userPosition(was), center)));
    const float s = g->cell, r2 = radius * radius;
    auto low = [&](float v) { return std::max(0, int(clampf((v - radius) / s - 1, -1, 1e6f))); };
    auto high = [&](float v, int n) { return std::min(n - 1, int(clampf((v + radius) / s + 1, -1, 1e6f))); };
    std::vector<size_t> removed;
    for (int z = low(c.z); z <= high(c.z, g->nz); ++z)
        for (int y = low(c.y); y <= high(c.y, g->ny); ++y)
            for (int x = low(c.x); x <= high(c.x, g->nx); ++x) {
                const Vec3 m{(float(x) + 0.5f) * s, (float(y) + 0.5f) * s, (float(z) + 0.5f) * s};
                const uint8_t kind = world.voxels(shape)->at(x, y, z);
                if (!kind || lengthSq(m - c) > r2) continue;
                world.setVoxel(shape, x, y, z, 0);
                removed.push_back(Cells(*g).id(x, y, z));
                ++out.removed;
                ++out.byMaterial[kind];
            }
    if (removed.empty()) return out;
    g = world.voxels(shape);  // setVoxel may have made a copy
    const Cells cells(*g);

    // Is every neighbour of the hole still connected with the lowest layer? Searches start from all of
    // them at once and go on in turns; when two meet they become one, and when only one is left that has
    // not run dry, it is the rest of the world.
    std::vector<size_t> seeds;
    bool footing = false;  // cells of the lowest layer went away
    for (size_t i : removed) {
        int x, y, z;
        cells.xyz(i, x, y, z);
        footing = footing || y == 0;
        cells.around(i, [&](size_t n) { if (g->solid[n]) seeds.push_back(n); });
    }
    std::sort(seeds.begin(), seeds.end());
    seeds.erase(std::unique(seeds.begin(), seeds.end()), seeds.end());
    if (seeds.empty()) return out;
    std::unordered_map<size_t, int32_t> owner;  // only asked, never walked through
    owner.reserve(seeds.size() * 8);
    std::vector<int32_t> up(seeds.size()), live;
    struct Front { std::vector<size_t> done, open; bool grounded = false; };
    std::vector<Front> fronts(seeds.size());
    auto top = [&](int32_t i) { while (up[size_t(i)] != i) { up[size_t(i)] = up[size_t(up[size_t(i)])]; i = up[size_t(i)]; } return i; };
    auto grounded = [&](size_t i) { int x, y, z; cells.xyz(i, x, y, z); return y == 0; };
    for (size_t k = 0; k < seeds.size(); ++k) {
        up[k] = int32_t(k);
        live.push_back(int32_t(k));
        owner[seeds[k]] = int32_t(k);
        fronts[k].open.push_back(seeds[k]);
        fronts[k].grounded = grounded(seeds[k]);
    }
    std::vector<size_t> now;
    for (;;) {
        bool any = false;
        for (int32_t k : live) any = any || (!fronts[size_t(k)].grounded && !fronts[size_t(k)].open.empty());
        // one part is left and nobody touched the lowest layer: it hangs on it as before
        if (!any || (live.size() == 1 && !footing)) break;
        for (int32_t k : live) {
            if (top(k) != k || fronts[size_t(k)].grounded) continue;
            now.clear();
            now.swap(fronts[size_t(k)].open);
            int32_t mine = k;
            for (size_t at : now)
                cells.around(at, [&](size_t n) {
                    if (!g->solid[n]) return;
                    const auto [it, fresh] = owner.try_emplace(n, mine);
                    if (fresh) { fronts[size_t(mine)].open.push_back(n); fronts[size_t(mine)].grounded = fronts[size_t(mine)].grounded || grounded(n); return; }
                    const int32_t o = top(it->second);
                    if (o == mine) return;
                    const int32_t lo = std::min(mine, o), hi = std::max(mine, o);
                    Front &a = fronts[size_t(lo)], &b = fronts[size_t(hi)];
                    up[size_t(hi)] = lo;
                    a.grounded = a.grounded || b.grounded;
                    a.done.insert(a.done.end(), b.done.begin(), b.done.end());
                    a.open.insert(a.open.end(), b.open.begin(), b.open.end());
                    b = Front{};
                    mine = lo;
                });
            fronts[size_t(mine)].done.insert(fronts[size_t(mine)].done.end(), now.begin(), now.end());
        }
        live.erase(std::remove_if(live.begin(), live.end(), [&](int32_t k) { return top(k) != k; }), live.end());
    }
    if (live.size() == 1 && !footing) return out;
    std::vector<std::vector<size_t>> falls;
    for (int32_t k : live) if (!fronts[size_t(k)].grounded) falls.push_back(std::move(fronts[size_t(k)].done));
    for (std::vector<size_t>& part : falls) {
        if (part.empty()) continue;
        std::sort(part.begin(), part.end());
        // boxes as large as possible, of one material: along x, then y, then z
        std::vector<uint8_t> kind(part.size());
        for (size_t i = 0; i < part.size(); ++i) kind[i] = g->solid[part[i]];
        auto find = [&](size_t cell) -> long { const auto it = std::lower_bound(part.begin(), part.end(), cell); return it != part.end() && *it == cell ? long(it - part.begin()) : -1L; };
        std::vector<PieceDef> boxes;
        for (size_t i = 0; i < part.size(); ++i) {
            if (!kind[i]) continue;
            const uint8_t m = kind[i];
            int x, y, z;
            cells.xyz(part[i], x, y, z);
            auto solid = [&](int a, int b, int d) { if (a >= g->nx || b >= g->ny || d >= g->nz) return false; const long n = find(cells.id(a, b, d)); return n >= 0 && kind[size_t(n)] == m; };
            int ex = 1, ey = 1, ez = 1;
            while (solid(x + ex, y, z)) ++ex;
            auto row = [&](int b, int d) { for (int a = 0; a < ex; ++a) if (!solid(x + a, b, d)) return false; return true; };
            while (row(y + ey, z)) ++ey;
            auto sheet = [&](int d) { for (int b = 0; b < ey; ++b) if (!row(y + b, d)) return false; return true; };
            while (sheet(z + ez)) ++ez;
            for (int d = 0; d < ez; ++d) for (int b = 0; b < ey; ++b) for (int a = 0; a < ex; ++a) kind[size_t(find(cells.id(x + a, y + b, z + d)))] = 0;
            PieceDef p;
            p.half = Vec3{float(ex), float(ey), float(ez)} * (0.5f * s);
            p.position = Vec3{float(x), float(y), float(z)} * s + p.half;
            p.surface = m;
            boxes.push_back(p);
        }
        const Vec3 origin = boxes[0].position;
        for (PieceDef& p : boxes) p.position = p.position - origin;
        for (size_t i : part) { int x, y, z; cells.xyz(i, x, y, z); world.setVoxel(shape, x, y, z, 0); }
        g = world.voxels(shape);
        const Quat q = userRotation(was);
        BodyDef bd;
        bd.position = moved(userPosition(was), rotate(q, apply(pose, origin)));
        bd.rotation = normalize(q * pose.q);
        const int body = world.createBody(bd);
        if (body < 0) continue;
        const int slot = slotOf(body);
        ShapeDef sd;
        sd.density = density; sd.friction = sh.friction; sd.restitution = sh.restitution; sd.filter = sh.filter; sd.userData = sh.userData;
        int32_t tail = -1;
        for (const PieceDef& p : boxes) {
            sd.position = p.position;
            sd.material = p.surface;
            Shape b;
            b.c.type = ShapeType::Box;
            b.c.half = p.half;
            w.newShape(slot, sd, std::move(b), &tail);
        }
        w.updateMass(slot);
        w.refreshBoxes(slot);
        Body& b = w.bodies[size_t(slot)];
        if (was.type != BodyType::Static) { b.v = was.v + cross(was.w, between(was.x, b.x)); b.w = was.w; }
        out.bodies.push_back(body);
    }
    return out;
}

}  // namespace d3::phys::dim3
