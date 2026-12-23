// D3 Physics 3D: Flux - keeps its own list of shapes in step with the World.
//
// Shapes at rest are "fixed": they are in the voxels and tables for good. Those that move are drawn
// again when needed. A body that has not moved for half a second counts as fixed until it moves.
#include <algorithm>
#include <cmath>

#include "flux_impl.h"
#include "world_impl.h"

namespace d3::phys::dim3 {

using namespace flux;

static constexpr int kPark = 30;       // updates without motion
static constexpr int kScan = 2048;     // shapes looked at per update for changes of the still ones

static void describe(const World::Data& d, const Shape& s, const Body& b, Solid& o) {
    const bool known = o.type == s.c.type && o.mesh == s.mesh;
    o.type = s.c.type;
    if (!known) o.closed = o.type == ShapeType::Voxels || (o.type == ShapeType::Mesh && s.mesh && isClosed(*s.mesh));
    o.half = s.c.half; o.radius = s.c.radius;
    o.hull = s.hull; o.mesh = s.mesh; o.field = s.field; o.voxels = s.voxels;
    o.normal = normalize(s.planeNormal);
    o.body = d.bodyId(s.body);
    o.at = s.centred ? b.x : moved(b.x, mul(b.R, s.local.p));
    o.R = s.centred ? b.R : mul(b.R, toMat3(s.local.q));
    Aabb l;
    if (o.type == ShapeType::Sphere) l = {{-o.radius, -o.radius, -o.radius}, {o.radius, o.radius, o.radius}};
    else if (o.type == ShapeType::Box) l = {-o.half, o.half};
    else if (o.type == ShapeType::Capsule) l = {{-o.radius, -o.half.y - o.radius, -o.radius}, {o.radius, o.half.y + o.radius, o.radius}};
    else if (o.hull) l = o.hull->bounds;
    else if (o.mesh) l = o.mesh->bounds;
    else if (o.field) {
        const float x = 0.5f * float(o.field->nx - 1) * o.field->cell, z = 0.5f * float(o.field->nz - 1) * o.field->cell;
        l = {{-x, o.field->lo, -z}, {x, o.field->hi, z}};
    } else if (o.voxels) l = {{0, 0, 0}, {float(o.voxels->nx) * o.voxels->cell, float(o.voxels->ny) * o.voxels->cell, float(o.voxels->nz) * o.voxels->cell}};
    if (o.type == ShapeType::Plane) {
        o.mid = o.ext = {};
        const Vec3 n = mul(o.R, o.normal);
        o.lo = {-1e12, -1e12, -1e12}; o.hi = {1e12, 1e12, 1e12};
        // solid behind: bounded on the side it looks to, if that is along an axis
        const double top = o.at.x * double(n.x) + o.at.y * double(n.y) + o.at.z * double(n.z);
        if (n.y > 0.9999f) o.hi.y = top; else if (n.x > 0.9999f) o.hi.x = top; else if (n.z > 0.9999f) o.hi.z = top;
        return;
    }
    o.mid = (l.lo + l.hi) * 0.5f; o.ext = (l.hi - l.lo) * 0.5f;
    const Vec3 m = mul(o.R, o.mid), h = vabs(o.R.cx) * o.ext.x + vabs(o.R.cy) * o.ext.y + vabs(o.R.cz) * o.ext.z;
    o.lo = moved(o.at, m - h); o.hi = moved(o.at, m + h);
}

static bool same(const DVec3& a, const DVec3& b) { return a.x == b.x && a.y == b.y && a.z == b.z; }
static bool same(Quat a, Quat b) { return a.x == b.x && a.y == b.y && a.z == b.z && a.w == b.w; }

static bool reaches(const Lamp& l, const Solid& s) {
    const double r = double(maxf(l.reach, l.def.range) + l.def.drift);
    return s.lo.x < l.at.x + r && s.hi.x > l.at.x - r && s.lo.y < l.at.y + r && s.hi.y > l.at.y - r && s.lo.z < l.at.z + r && s.hi.z > l.at.z - r;
}

void Flux::Data::sync(const World& w, bool everything) {
    const World::Data& d = w.data();
    const size_t count = d.shapes.size() + 1;  // 0 is the ground plane of the World, i the shape i - 1
    if (solids.size() < count) { solids.resize(count); seenAt.resize(count); seenTurn.resize(count); stillFor.resize(count, 0); boxes.resize(count); }
    bool listStale = false;

    auto surfOf = [&](const Shape& s, int body, bool& own) {
        for (size_t g = 0; g < glows.size(); ++g) if (glows[g].body == body) { own = true; return uint16_t(256 + g); }
        own = false;
        return uint16_t(s.material);
    };
    {   // ---- the ground plane
        Solid& o = solids[0];
        const double y = double(w.params.groundHeight);
        if (w.params.groundPlane != o.alive || (o.alive && o.at.y != y)) {
            if (o.alive) solidChanged(o);
            o = Solid{};
            boxes.clear(0);
            if (w.params.groundPlane) {
                o.type = ShapeType::Plane; o.at = {0, y, 0}; o.normal = {0, 1, 0};
                o.lo = {-1e12, -1e12, -1e12}; o.hi = {1e12, y, 1e12};
                o.alive = o.fixed = true;
                boxes.put(0, o.lo, o.hi);
                solidChanged(o);
            }
            ++smallChange; ++bigChange; ++smallShape; ++bigShape;
        }
    }
    const auto lampsSee = [&](const Solid& s) { for (Lamp& l : lamps) if (l.alive && !l.movingStale && reaches(l, s)) l.movingStale = true; };
    auto look = [&](int slot) {
        if (slot == 0) return;
        Solid& o = solids[size_t(slot)];
        const Shape* s = size_t(slot) < count ? &d.shapes[size_t(slot) - 1] : nullptr;
        const bool there = s && s->body >= 0 && !s->sensor;
        if (!there) {
            if (!o.alive) return;
            if (o.fixed) solidChanged(o); else { listStale = true; lampsSee(o); }
            ++smallChange; ++smallShape;
            o = Solid{};
            boxes.clear(size_t(slot));
            return;
        }
        const Body& b = d.bodies[size_t(s->body)];
        const bool born = !o.alive || o.gen != s->gen;
        const bool turned = !born && (!same(seenAt[size_t(slot)], b.x) || !same(seenTurn[size_t(slot)], b.q));
        bool own;
        const uint16_t surf = surfOf(*s, d.bodyId(s->body), own);
        const bool other = !born && (o.surf != surf || o.type != s->c.type || o.radius != s->c.radius || o.voxels != s->voxels || o.mesh != s->mesh || o.hull != s->hull || o.field != s->field);
        const bool nowStatic = b.type == BodyType::Static;
        if (!born && !turned && !other) {
            if (o.fixed) return;
            if (nowStatic || ++stillFor[size_t(slot)] >= kPark) {  // park it
                o.fixed = true;
                listStale = true;
                lampsSee(o);
                solidChanged(o);
            }
            return;
        }
        if (!born && o.fixed) solidChanged(o);       // where it was
        if (born && o.alive && !o.fixed) listStale = true;
        if (o.alive && !o.fixed) lampsSee(o);
        describe(d, *s, b, o);
        boxes.put(size_t(slot), o.lo, o.hi);
        o.alive = true; o.gen = s->gen; o.shape = slot; o.surf = surf; o.ownSurf = own;
        seenAt[size_t(slot)] = b.x; seenTurn[size_t(slot)] = b.q;
        stillFor[size_t(slot)] = 0;
        const bool fixed = nowStatic || (born && everything);
        if (fixed) solidChanged(o);
        if (fixed != o.fixed || (born && !fixed)) listStale = true;
        o.fixed = fixed;
        ++smallChange; ++smallShape;
        if (nowStatic) { ++bigChange; ++bigShape; }
        for (auto& l : levels) l->sunMovingStale = true;
        lampsSee(o);
    };

    if (everything) for (size_t i = 0; i < solids.size(); ++i) look(int(i));
    else {
        const size_t known = moving.size();
        for (size_t i = 0; i < known; ++i) look(moving[i]);
        const int total = int(solids.size());
        for (int i = 0; i < std::min(kScan, total); ++i) {
            if (++scan >= total) scan = 0;
            if (solids[size_t(scan)].alive && !solids[size_t(scan)].fixed) continue;
            look(scan);
        }
    }
    if (listStale) {
        moving.clear();
        for (size_t i = 0; i < solids.size(); ++i) if (solids[i].alive && !solids[i].fixed) moving.push_back(int32_t(i));
        for (auto& l : levels) l->sunMovingStale = true;
    }
    stats.moving = int(moving.size());
    stats.solids = 0;
    if (everything || (updates & 63) == 0) for (const Solid& s : solids) stats.solids += s.alive;
}

void Flux::Data::solidChanged(const Solid& s) {
    for (auto& l : levels) {
        if (l->grid.placed) l->grid.markDirty(s.lo, s.hi);
        if (l->sunPlaced) {
            const int all[4] = {0, 0, l->sun.n, l->sun.n};
            int q[4];
            float nearest;
            if (l->sun.window(s, all, q, nearest)) {
                if (l->sunRects.size() < 4 * 32) l->sunRects.insert(l->sunRects.end(), q, q + 4);
                else { l->sunRects.assign(all, all + 4); }
            }
        }
    }
    for (Lamp& l : lamps) {
        if (!l.alive) continue;
        if (reaches(l, s)) l.stale = true;
    }
}

}  // namespace d3::phys::dim3
