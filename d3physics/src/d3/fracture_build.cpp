// Destruction: making things breakable, looking at the pieces, settings.
#include <algorithm>
#include <cstring>

#include "d3/core/hash.h"
#include "fracture_impl.h"

namespace d3::phys::dim3 {

using namespace cut;

namespace {

std::vector<FractureMaterial> builtins() {
    using P = FracturePattern;
    std::vector<FractureMaterial> m(kFractureBuiltinCount);
    auto set = [&](int i, const char* name, P pattern, float tough, float surface, float tension, float compression, float shear, float stiff, float ductility, float grain, float spread, float scatter, float stretch, bool holes) {
        m[size_t(i)] = {name, pattern, tough, surface, tension, compression, shear, stiff, ductility, grain, spread, scatter, stretch, holes};
    };
    //                                           J/m^2   J/m^2   tension compr.  shear   stiff
    set(kFractureGlass, "glass", P::Glass,       2000,   800,    4e7f,   5e8f,   3e7f,   7e10f,  0,    0.03f,  8, 0.15f, 1, false);
    set(kFractureConcrete, "concrete", P::Stone, 8000,   3000,   3e6f,   3e7f,   4e6f,   3e10f,  0,    0.08f,  3, 0.05f, 1, true);
    set(kFractureReinforced, "reinforced concrete", P::Stone, 60000, 20000, 1.2e7f, 4e7f, 8e6f, 3e10f, 4, 0.12f, 2, 0.03f, 1, true);
    set(kFractureStone, "stone", P::Stone,       10000,  4000,   8e6f,   1e8f,   1e7f,   5e10f,  0,    0.08f,  3, 0.05f, 1, true);
    set(kFractureBrick, "brick", P::Stone,       5000,   4000,   3e6f,   2e7f,   4e6f,   1.5e10f, 0,   0.06f,  3, 0.05f, 1, false);
    set(kFractureMortar, "mortar", P::Stone,     1500,   300,    3e5f,   1e7f,   5e5f,   1e10f,  0,    0.04f,  3, 0.05f, 1, false);
    set(kFractureWood, "wood", P::Wood,          40000,  15000,  4e7f,   4e7f,   8e6f,   1e10f,  0.3f, 0.03f,  2, 0.03f, 8, false);
    set(kFractureCeramic, "ceramic", P::Ceramic, 3000,   1200,   5e7f,   5e8f,   5e7f,   6e10f,  0,    0.025f, 5, 0.1f,  1, false);
    set(kFractureMetal, "metal", P::Metal,       1.2e6f, 4e5f,   2.5e8f, 2.5e8f, 1.5e8f, 2e11f,  10,   0.1f,   1, 0.02f, 1, false);
    set(kFractureIce, "ice", P::Ice,             1000,   400,    1e6f,   8e6f,   1e6f,   9e9f,   0,    0.05f,  4, 0.1f,  1, true);
    return m;
}

// Glue without a common face: a rod between the middles.
Bond rod(V a, V b, double volumeA, double volumeB) {
    Bond k;
    V n = unit(b - a), t1, t2;
    if (len(n) < 0.5) n = {0, 1, 0};
    frame(n, t1, t2);
    const double s = double(det::cbrt(float(std::min(volumeA, volumeB)))), area = 0.5 * s * s;
    k.at = toF((a + b) * 0.5); k.n = toF(n); k.t1 = toF(t1);
    k.area = float(area);
    k.i1 = k.i2 = float(area * area / 12);
    k.c1 = k.c2 = float(0.5 * std::sqrt(area));
    return k;
}

Aabb boxOfPiece(const Piece& p) {
    const Mat3 r = toMat3(p.pose.q);
    if (p.type == ShapeType::Sphere) return {p.pose.p - Vec3{p.radius, p.radius, p.radius}, p.pose.p + Vec3{p.radius, p.radius, p.radius}};
    Vec3 lo, hi;
    if (p.type == ShapeType::Hull) { lo = p.hull->bounds.lo; hi = p.hull->bounds.hi; }
    else { hi = p.type == ShapeType::Box ? p.half : Vec3{p.radius, p.half.y + p.radius, p.radius}; lo = -hi; }
    const Vec3 c = p.pose.p + mul(r, (lo + hi) * 0.5f), e = (hi - lo) * 0.5f, h = vabs(r.cx) * e.x + vabs(r.cy) * e.y + vabs(r.cz) * e.z;
    return {c - h, c + h};
}

bool usable(const FractureMaterial& m) {
    for (float v : {m.toughness, m.surfaceEnergy, m.tension, m.compression, m.shear, m.stiffness}) if (!(v > 0) || !std::isfinite(v)) return false;
    return m.ductility >= 0 && std::isfinite(m.ductility) && m.grain >= 0 && std::isfinite(m.grain) && m.spread >= 0 && m.scatter >= 0 && m.stretch >= 1 && std::isfinite(m.stretch);
}

}  // namespace

bool Fracture::Data::bondBetween(const Object& o, const Piece& a, const Hull& ha, const Piece& b, const Hull& hb, Bond& k) const {
    Patch t;
    if (!patchOf(ha, a.pose, hb, b.pose, double(o.gap), t)) return false;
    const double s = std::min(double(a.volume > 0 ? a.volume : b.volume), double(b.volume > 0 ? b.volume : a.volume));
    const double side = double(det::cbrt(float(s)));
    if (t.area < 1e-4 * side * side || !(t.i1 > 0) || !(t.i2 > 0)) return false;  // they touch at a corner
    k.at = toF(t.center); k.n = toF(t.n); k.t1 = toF(t.t1);
    k.area = float(t.area); k.i1 = float(t.i1); k.i2 = float(t.i2); k.c1 = float(t.c1); k.c2 = float(t.c2);
    return true;
}

// Bonds between all pieces that touch, and to the world.
void Fracture::Data::glue(Object& o, const BreakableDef& def) {
    const size_t n = o.pieces.size();
    std::vector<Aabb> box(n);
    std::vector<int32_t> order(n);
    for (size_t i = 0; i < n; ++i) { box[i] = grown(boxOfPiece(o.pieces[i]), 0.5f * o.gap + 1e-4f); order[i] = int32_t(i); hullOf(o.pieces[i]); }
    std::sort(order.begin(), order.end(), [&](int32_t a, int32_t b) { return box[size_t(a)].lo.x != box[size_t(b)].lo.x ? box[size_t(a)].lo.x < box[size_t(b)].lo.x : a < b; });
    auto glueOf = [&](int a, int b) {
        if (def.bond >= 0) return def.bond;
        const int ma = o.pieces[size_t(a)].material, mb = o.pieces[size_t(b)].material;
        return mat(ma).tension <= mat(mb).tension ? ma : mb;
    };
    std::vector<std::pair<int32_t, int32_t>> pairs;
    for (size_t x = 0; x < n; ++x)
        for (size_t y = x + 1; y < n && box[size_t(order[y])].lo.x <= box[size_t(order[x])].hi.x; ++y)
            if (dim3::overlap(box[size_t(order[x])], box[size_t(order[y])])) pairs.push_back(std::minmax(order[x], order[y]));
    std::sort(pairs.begin(), pairs.end());
    for (const auto& [a, b] : pairs) {
        Bond k;
        const Piece &pa = o.pieces[size_t(a)], &pb = o.pieces[size_t(b)];
        if (!pa.hull || !pb.hull || !bondBetween(o, pa, *pa.hull, pb, *pb.hull, k)) continue;
        k.a = a; k.b = b;
        k.material = glueOf(a, b);
        o.bonds.push_back(k);
    }
    if (o.anchored) {
        Piece ground;
        const Vec3 e = (def.anchor.hi - def.anchor.lo) * 0.5f;
        const bool given = e.x > 0 && e.y > 0 && e.z > 0;
        if (given) { ground.half = e; ground.pose.p = center(def.anchor); }
        else {
            // a slab under everything, across gravity
            Aabb all;
            for (const Aabb& b : box) all = unite(all, b);
            const Vec3 g0 = invRotate(userRotation(world->data().bodies[size_t(slotOf(o.body))]), world->params.gravity);
            const Vec3 g = lengthSq(g0) > 0 ? normalize(g0) : Vec3{0, -1, 0};
            float low = -1e30f;
            for (const Piece& p : o.pieces) for (Vec3 v : p.hull->verts) low = maxf(low, dot(g, apply(p.pose, v)));
            const float r = length(all.hi - all.lo) + 1;
            Vec3 t1, t2;
            basis(-g, t1, t2);
            ground.half = {r, 0.5f * r, r};
            ground.pose.q = toQuat(Mat3{t1, -g, cross(t1, -g)});
            const Vec3 c = center(all);
            ground.pose.p = c + g * (low - dot(g, c) + 0.5f * r);
        }
        const std::shared_ptr<const Hull> h = boxHull(ground.half);
        const int m = def.anchorMaterial;
        bool any = false;
        for (size_t i = 0; i < n; ++i) {
            const Piece& p = o.pieces[i];
            Bond k;
            if (!bondBetween(o, p, *p.hull, ground, *h, k)) {
                if (!given || !dim3::overlap(box[i], def.anchor)) continue;
                const Vec3 at = vmin(vmax(p.center, def.anchor.lo), def.anchor.hi);  // it reaches into the box
                k = rod(toV(p.center), toV(at), double(p.volume), double(p.volume));
                k.at = at;
            }
            k.a = int32_t(i); k.b = -1;
            k.material = m >= 0 ? m : (def.bond >= 0 ? def.bond : p.material);
            o.bonds.push_back(k);
            any = true;
        }
        if (!any) {  // it stands on a point: glue the lowest piece
            size_t best = 0;
            float low = -1e30f;
            const Vec3 up = rotate(ground.pose.q, Vec3{0, 1, 0});
            for (size_t i = 0; i < n; ++i) { const float s = -dot(up, o.pieces[i].center); if (s > low) { low = s; best = i; } }
            const Piece& p = o.pieces[best];
            const float s = 0.5f * det::cbrt(p.volume);
            Bond k = rod(toV(p.center), toV(p.center - up * (2 * s)), double(p.volume), double(p.volume));
            k.a = int32_t(best); k.b = -1;
            k.material = m >= 0 ? m : (def.bond >= 0 ? def.bond : p.material);
            o.bonds.push_back(k);
        }
    }
    connectLoose(o);
    for (Bond& k : o.bonds) if (k.material < 0) k.material = glueOf(k.a, k.b);
}

// Pieces of one body that touch nobody are held by rods, or they would fall off at the first hit.
void Fracture::Data::connectLoose(Object& o) {
    for (int round = 0; round < 32; ++round) {
        std::vector<int32_t> part;
        const int count = parts(o, part);
        const int real = count - (o.anchored && std::find(part.begin(), part.end(), 0) == part.end() ? 1 : 0);
        if (real <= 1) return;
        struct Best { float d = 1e30f; int32_t a = -1, b = -1; };
        std::vector<Best> best(static_cast<size_t>(count));
        for (size_t i = 0; i < part.size(); ++i)
            for (size_t j = i + 1; j < part.size(); ++j) {
                if (part[i] == part[j]) continue;
                const float d = lengthSq(o.pieces[i].center - o.pieces[j].center);
                for (int32_t p : {part[i], part[j]}) if (d < best[size_t(p)].d) best[size_t(p)] = {d, int32_t(i), int32_t(j)};
            }
        std::vector<std::pair<int32_t, int32_t>> add;
        for (const Best& b : best) if (b.a >= 0) add.push_back({b.a, b.b});
        std::sort(add.begin(), add.end());
        add.erase(std::unique(add.begin(), add.end()), add.end());
        for (const auto& [a, b] : add) {
            Bond k = rod(toV(o.pieces[size_t(a)].center), toV(o.pieces[size_t(b)].center), double(o.pieces[size_t(a)].volume), double(o.pieces[size_t(b)].volume));
            k.a = a; k.b = b; k.material = -1;
            o.bonds.push_back(k);
        }
    }
}

bool Fracture::Data::adopt(int body, const BreakableDef& given, const std::vector<int>* own) {
    World::Data& w = world->data();
    if (!w.valid(body) || find(body)) return false;
    BreakableDef def = given;
    auto known = [&](int m) { return m >= 0 && size_t(m) < materials.size(); };
    if (!known(def.material)) return false;
    if (!known(def.bond)) def.bond = -1;
    if (!known(def.anchorMaterial)) def.anchorMaterial = -1;
    if (!(def.gap >= 0) || !std::isfinite(def.gap)) def.gap = 0.02f;
    const Body& b = w.bodies[size_t(slotOf(body))];
    Object o;
    o.body = body;
    o.gap = def.gap;
    o.bondMaterial = def.bond;
    o.anchored = b.type == BodyType::Static;
    std::vector<std::pair<Vec3, std::shared_ptr<const Hull>>> boxes;  // bricks share a hull
    size_t count = 0;
    for (int32_t s = b.shape; s >= 0; s = w.shapes[size_t(s)].next, ++count) {
        const Shape& sh = w.shapes[size_t(s)];
        if (sh.sensor || sh.c.type > ShapeType::Hull) continue;
        Piece p;
        p.shape = w.shapeId(s);
        p.pose = {sh.userPosition, sh.userRotation};
        p.type = sh.c.type;
        p.half = sh.c.half;
        p.radius = sh.c.radius;
        p.hull = sh.hull;
        if (p.type == ShapeType::Box) {
            for (const auto& [e, h] : boxes) if (e.x == p.half.x && e.y == p.half.y && e.z == p.half.z) { p.hull = h; break; }
            if (!p.hull) { p.hull = boxHull(p.half); if (boxes.size() < 16) boxes.push_back({p.half, p.hull}); }
        }
        const MassProps m = massOf(sh.c, 1.0f);
        p.volume = m.mass;
        p.density = maxf(sh.density, 0);
        p.center = apply(p.pose, m.center);
        p.material = int16_t(own && count < own->size() && known((*own)[count]) ? (*own)[count] : def.material);
        p.source = ++sources;
        if (lengthSq(def.grain) > 0 && finite(def.grain)) p.grain = invRotate(p.pose.q, normalize(def.grain));
        if (!(p.volume > 0)) continue;
        o.pieces.push_back(std::move(p));
    }
    if (o.pieces.empty()) return false;
    glue(o, def);
    const int i = newObject(body);
    o.alive = true;
    if (def.standsAsBuilt && o.anchored && !o.bonds.empty()) {
        objects[size_t(i)] = o;
        solveAll(o);
        const float reserve = maxf(1, params->reserve);
        for (Bond& k : o.bonds) { if (k.load * reserve > 1) k.strength = k.load * reserve; k.load = 0; }
        o.solver.clear();
        o.solvedForce.clear();
    }
    else if (o.anchored && !o.bonds.empty()) o.phase = Object::Rebuild;  // may be too weak: look at the first step
    objects[size_t(i)] = std::move(o);
    index(i);
    return true;
}

// ---------------------------------------------------------------- the public face

Fracture::Fracture(World& world) : d_(std::make_unique<Data>()) {
    d_->world = &world;
    d_->params = &params;
    d_->materials = builtins();
}
Fracture::~Fracture() = default;
Fracture::Fracture(const Fracture& o, World& world) : params(o.params), d_(std::make_unique<Data>(*o.d_)) {
    d_->world = &world;
    d_->params = &params;
}

int Fracture::addMaterial(const FractureMaterial& m) {
    if (!usable(m) || d_->materials.size() >= 30000) return -1;
    d_->materials.push_back(m);
    return int(d_->materials.size()) - 1;
}
FractureMaterial& Fracture::material(int i) { return d_->materials[size_t(i < 0 || size_t(i) >= d_->materials.size() ? 0 : i)]; }
int Fracture::materialCount() const { return int(d_->materials.size()); }

bool Fracture::makeBreakable(int body, const BreakableDef& def) { return d_->adopt(body, def, nullptr); }

int Fracture::addStructure(const BodyDef& def, const std::vector<PieceDef>& pieces, const BreakableDef& how) {
    World& w = *d_->world;
    const int body = w.createBody(def);
    if (body < 0) return -1;
    World::Data& wd = w.data();
    const int slot = slotOf(body);
    int32_t tail = -1;
    std::vector<int> mats;
    for (const PieceDef& p : pieces) {
        Shape s;
        // the same limits as attachBox() and attachHull(): one endless piece would make the whole world endless
        if (p.hull) { if (p.hull->verts.size() < 4 || !soundOffset(p.hull->bounds.lo) || !soundOffset(p.hull->bounds.hi) || !(p.hull->innerRadius >= 0.1f * kSmallest)) continue; s.c.type = ShapeType::Hull; s.hull = p.hull; }
        else if (soundSize(p.half.x) && soundSize(p.half.y) && soundSize(p.half.z)) { s.c.type = ShapeType::Box; s.c.half = p.half; }
        else continue;
        if (!soundOffset(p.position)) continue;
        ShapeDef d;
        d.position = p.position; d.rotation = p.rotation;
        d.density = def.density; d.friction = def.friction; d.restitution = def.restitution; d.rollingResistance = def.rollingResistance;
        d.material = p.surface ? p.surface : def.material; d.filter = def.filter; d.userData = def.userData;
        wd.newShape(slot, d, std::move(s), &tail);
        mats.push_back(p.material);
    }
    if (tail < 0) { w.destroyBody(body); return -1; }
    wd.updateMass(slot);
    wd.refreshBoxes(slot);
    if (!d_->adopt(body, how, &mats)) { w.destroyBody(body); return -1; }
    return body;
}

int Fracture::addBrickWall(const BodyDef& def, float width, float height, Vec3 brick, const BreakableDef& how) {
    if (!(width > 0) || !(height > 0) || !(brick.x > 0) || !(brick.y > 0) || !(brick.z > 0) || !(width < 1e5f) || !(height < 1e5f)) return -1;
    const int across = std::clamp(int(width / (2 * brick.x) + 0.5f), 1, 4096), rows = std::clamp(int(height / (2 * brick.y) + 0.5f), 1, 4096);
    if (double(across) * double(rows) > 2e5) return -1;
    const float hx = 0.5f * width / float(across), hy = 0.5f * height / float(rows);
    std::vector<PieceDef> p;
    for (int r = 0; r < rows; ++r) {
        const float y = hy * float(2 * r + 1);
        PieceDef d;
        d.half = {hx, hy, brick.z};
        if (r % 2 == 0 || across == 1) for (int i = 0; i < across; ++i) { d.position = {hx * float(2 * i + 1) - 0.5f * width, y, 0}; p.push_back(d); }
        else {
            for (int i = 0; i + 1 < across; ++i) { d.position = {hx * float(2 * i + 2) - 0.5f * width, y, 0}; p.push_back(d); }
            d.half.x = 0.5f * hx;
            d.position = {-0.5f * width + 0.5f * hx, y, 0}; p.push_back(d);
            d.position = {0.5f * width - 0.5f * hx, y, 0}; p.push_back(d);
        }
    }
    return addStructure(def, p, how);
}

namespace {
Piece* pieceAt(Fracture::Data& d, int shape, Object** owner = nullptr) {
    const int body = d.world->shapeBody(shape);
    Object* o = d.find(body);
    if (!o || size_t(slotOf(shape)) >= d.pieceOf.size()) return nullptr;
    const int i = d.pieceOf[size_t(slotOf(shape))];
    if (i < 0 || size_t(i) >= o->pieces.size() || o->pieces[size_t(i)].shape != shape) return nullptr;
    if (owner) *owner = o;
    return &o->pieces[size_t(i)];
}
}  // namespace

void Fracture::setMaterial(int shape, int material) {
    if (Piece* p = pieceAt(*d_, shape)) if (material >= 0 && material < materialCount()) p->material = int16_t(material);
}
bool Fracture::isBreakable(int body) const { return d_->find(body) != nullptr; }
bool Fracture::isStructure(int body) const { const Object* o = d_->find(body); return o && o->anchored; }

void Fracture::hit(int body, int shape, const DVec3& point, Vec3 direction, float energy) {
    const Object* o = d_->find(body);
    if (!o || !(energy > 0) || !std::isfinite(energy) || !finite(direction) || !std::isfinite(point.x + point.y + point.z)) return;
    const Body& b = *d_->world->data().get(body);
    Blow k;
    k.body = body; k.shape = shape;
    k.point = invRotate(userRotation(b), between(userPosition(b), point));
    if (!pieceAt(*d_, shape) || d_->world->shapeBody(shape) != body) {  // the nearest piece
        float best = 1e30f;
        for (const Piece& p : o->pieces) { const float s = lengthSq(p.center - k.point); if (s < best) { best = s; k.shape = p.shape; } }
    }
    k.dir = invRotate(userRotation(b), normalize(direction));
    k.energy = energy;
    k.size = 0.05f;
    d_->asked.push_back(k);
}

void Fracture::blast(const DVec3& center, float radius, float energy, float impulse) {
    if (!(radius > 0) || !std::isfinite(radius) || !(energy >= 0) || !std::isfinite(energy) || !std::isfinite(center.x + center.y + center.z)) return;
    if (std::isfinite(impulse) && impulse > 0) d_->world->explode(center, radius, impulse);
    const World::Data& w = d_->world->data();
    std::vector<Blow> found;
    for (const Object& o : d_->objects) {
        if (!o.alive) continue;
        const Body* b = w.get(o.body);
        if (!b) continue;
        const Quat q = userRotation(*b);
        const Vec3 c = invRotate(q, between(userPosition(*b), center));
        for (const Piece& p : o.pieces) {
            const Aabb box = boxOfPiece(p);
            const Vec3 near = vmin(vmax(c, box.lo), box.hi), e = box.hi - box.lo, way = p.center - c;
            const float dist = length(near - c);
            if (dist >= radius) continue;
            const Vec3 n = lengthSq(way) > 0 ? normalize(way) : Vec3{0, -1, 0};
            const float area = std::fabs(n.x) * e.y * e.z + std::fabs(n.y) * e.x * e.z + std::fabs(n.z) * e.x * e.y;
            Blow k;
            k.body = o.body; k.shape = p.shape;
            k.point = near;
            k.dir = n;
            k.energy = energy * minf(area, radius * radius) * (1 - dist / radius);
            k.size = 1;
            if (k.energy > 0) found.push_back(k);
        }
    }
    std::stable_sort(found.begin(), found.end(), [](const Blow& a, const Blow& b) { return a.energy > b.energy; });
    d_->asked.insert(d_->asked.end(), found.begin(), found.end());
}

std::vector<int> Fracture::shatter(int body, const DVec3& point, Vec3 direction, int pieces) {
    std::vector<int> made;
    Object* o = d_->find(body);
    if (!o || pieces < 2 || !std::isfinite(point.x + point.y + point.z)) return made;
    const Body& b = *d_->world->data().get(body);
    Blow k;
    k.body = body;
    k.point = invRotate(userRotation(b), between(userPosition(b), point));
    float best = 1e30f;
    for (const Piece& p : o->pieces) {
        const Aabb box = boxOfPiece(p);
        const float s = lengthSq(vmin(vmax(k.point, box.lo), box.hi) - k.point);
        if (s < best) { best = s; k.shape = p.shape; }
    }
    k.dir = finite(direction) ? invRotate(userRotation(b), normalize(direction)) : Vec3{};
    k.cells = std::min(pieces, 4096);
    const int i = int(o - d_->objects.data());
    Data::Commit c;
    d_->strike(*o, k, c);
    if (c.changed) d_->commit(i, c, &made);
    return made;
}

void Fracture::breakBonds(int body, const DVec3& center, float radius) {
    Object* o = d_->find(body);
    if (!o || !(radius > 0)) return;
    const Body& b = *d_->world->data().get(body);
    const Vec3 c = invRotate(userRotation(b), between(userPosition(b), center));
    Data::Commit k;
    for (Bond& x : o->bonds) if (!x.broken && length(x.at - c) <= radius) { x.broken = true; k.changed = true; }
    if (k.changed) d_->commit(int(o - d_->objects.data()), k);
}

const std::vector<CrackEvent>& Fracture::cracks() const { return d_->cracks; }
const std::vector<SplitEvent>& Fracture::splits() const { return d_->splits; }
const std::vector<DustEvent>& Fracture::dust() const { return d_->dust; }
const std::vector<GoneEvent>& Fracture::gone() const { return d_->gone; }
const FractureStats& Fracture::stats() const { return d_->stats; }
int Fracture::debrisCount() const { return d_->debris; }

bool Fracture::piece(int shape, PieceInfo& out) const {
    Object* o = nullptr;
    const Piece* p = pieceAt(*d_, shape, &o);
    if (!p) return false;
    out.body = o->body; out.shape = shape;
    out.material = p->material; out.source = p->source;
    out.origin = p->origin;
    out.generation = p->generation;
    out.damage = p->damage;
    out.hull = p->hull;
    out.faces = p->faces;
    if (out.hull && out.faces.empty()) out.faces.assign(size_t(out.hull->faceCount()), kFaceOuter);
    return true;
}

bool Fracture::mesh(int shape, PieceMesh& m) const {
    m.positions.clear(); m.normals.clear(); m.uv.clear(); m.outer.clear(); m.inner.clear();
    Piece* p = pieceAt(*d_, shape);
    if (!p || !d_->hullOf(*p)) return false;
    const Hull& h = *p->hull;
    for (int f = 0; f < h.faceCount(); ++f) {
        const Vec3 n = h.normals[size_t(f)], a = vabs(n);
        const uint32_t first = uint32_t(m.positions.size());
        const int b = h.faceStart[size_t(f)], e = h.faceStart[size_t(f) + 1];
        for (int i = b; i < e; ++i) {
            const Vec3 v = h.verts[h.faceVerts[size_t(i)]], s = v + p->origin;
            m.positions.push_back(v);
            m.normals.push_back(n);
            const bool x = a.x >= a.y && a.x >= a.z, y = !x && a.y >= a.z;
            m.uv.push_back(x ? s.z : s.x);
            m.uv.push_back(y ? s.z : s.y);
        }
        std::vector<uint32_t>& to = p->faces.empty() || p->faces[size_t(f)] == kFaceOuter ? m.outer : m.inner;
        for (int i = 1; i + 1 < e - b; ++i) { to.push_back(first); to.push_back(first + uint32_t(i)); to.push_back(first + uint32_t(i) + 1); }
    }
    return true;
}

std::vector<BondInfo> Fracture::bonds(int body) const {
    std::vector<BondInfo> out;
    const Object* o = d_->find(body);
    if (!o) return out;
    const Body& b = *d_->world->data().get(body);
    for (const Bond& k : o->bonds) {
        if (k.broken) continue;
        out.push_back({o->pieces[size_t(k.a)].shape, k.b >= 0 ? o->pieces[size_t(k.b)].shape : -1, toVec3(moved(userPosition(b), rotate(userRotation(b), k.at))), k.area, k.load, k.b < 0});
    }
    return out;
}

float Fracture::load(int body) {
    Object* o = d_->find(body);
    if (!o || o->bonds.empty()) return 0;
    Object copy = *o;
    copy.solver.clear();
    d_->solveAll(copy);
    float most = 0;
    for (size_t i = 0; i < copy.bonds.size(); ++i) { o->bonds[i].load = copy.bonds[i].load; most = maxf(most, copy.bonds[i].load); }
    return most;
}

float Fracture::fade(int body) const {
    const Object* o = d_->find(body);
    if (!o || !o->debris || !(params.debrisLifetime > 0) || !(params.fadeTime > 0)) return 1;
    return clampf((params.debrisLifetime - o->age) / params.fadeTime, 0, 1);
}

uint64_t Fracture::stateHash() const {
    StateHash h;
    auto vec = [&](Vec3 v) { h.f32(v.x); h.f32(v.y); h.f32(v.z); };
    const Data& d = *d_;
    h.u64(d.cutsEver); h.u64(d.steps);
    h.i32(d.debris);
    h.u64(d.queue.size());
    for (const Object& o : d.objects) {
        h.u8(o.alive ? 1 : 0);
        if (!o.alive) continue;
        h.i32(o.body);
        h.f32(o.age); h.f32(o.restTime); h.f32(o.slowTime); h.i32(o.waited);
        h.u8(uint8_t(o.phase)); h.u8(o.anchored ? 1 : 0);
        for (const Piece& p : o.pieces) {
            h.i32(p.shape); h.i32(p.source); h.f32(p.volume); h.f32(p.damage);
            vec(p.pose.p); vec(p.origin); vec(p.center);
            if (p.hull && p.type == ShapeType::Hull) for (Vec3 v : p.hull->verts) vec(v);
        }
        for (const Bond& b : o.bonds) { h.i32(b.a); h.i32(b.b); h.f32(b.area); h.f32(b.health); h.f32(b.stiff); h.f32(b.strength); h.f32(b.load); }
    }
    return h.value();
}

size_t Fracture::memoryBytes() const {
    const Data& d = *d_;
    size_t n = sizeof(Data) + d.objects.capacity() * sizeof(Object) + (d.freeObjects.capacity() + d.objectOf.capacity() + d.pieceOf.capacity()) * 4 + (d.queue.capacity() + d.asked.capacity()) * sizeof(Blow);
    std::vector<const Hull*> hulls;
    for (const Object& o : d.objects) {
        n += o.pieces.capacity() * sizeof(Piece) + o.bonds.capacity() * sizeof(Bond) + (o.contactForce.capacity() + o.contactTorque.capacity() + o.solvedForce.capacity()) * sizeof(Vec3) + o.from.capacity() * 4;
        for (const Piece& p : o.pieces) { n += p.faces.capacity(); if (p.hull) hulls.push_back(p.hull.get()); }
        for (const StressSolver& s : o.solver) n += sizeof(StressSolver) + s.bytes();
    }
    std::sort(hulls.begin(), hulls.end(), std::less<const Hull*>());  // only to count shared ones once
    hulls.erase(std::unique(hulls.begin(), hulls.end()), hulls.end());
    for (const Hull* h : hulls)
        n += sizeof(Hull) + (h->verts.capacity() + h->normals.capacity()) * sizeof(Vec3) + h->offsets.capacity() * 4 + h->faceStart.capacity() * 2 + h->faceVerts.capacity() + h->edges.capacity() * sizeof(HullEdge);
    return n;
}

void Fracture::registerProperties(PropertyRegistry& reg, const std::string& prefix) {
    using O = PropOrigin;
    auto number = [&](const char* name, float* f, const char* units, double lo, double hi, const char* text) { reg.addFloat(prefix + name, f, units, lo, hi, text, O::Tuned); };
    auto other = [&](const char* name, PropType t, double lo, double hi, double def, const char* text, std::function<double()> get, std::function<void(double)> set) {
        Property p;
        p.path = prefix + name; p.type = t; p.units = "1"; p.min = lo; p.max = hi; p.def = def; p.description = text; p.origin = O::Tuned;
        p.get = std::move(get); p.set = std::move(set);
        reg.add(std::move(p));
    };
    auto whole = [&](const char* name, int* f, double lo, double hi, const char* text) { other(name, PropType::Int, lo, hi, *f, text, [f] { return double(*f); }, [f](double v) { *f = int(v); }); };
    auto flag = [&](const char* name, bool* f, const char* text) { other(name, PropType::Bool, 0, 1, *f, text, [f] { return *f ? 1.0 : 0.0; }, [f](double v) { *f = v != 0; }); };
    flag("enabled", &params.enabled, "Breakable bodies break");
    whole("maxPiecesPerHit", &params.maxPiecesPerHit, -1, 4096, "Most pieces one hit makes; -1: as many as its energy pays for");
    whole("maxPiecesPerStep", &params.maxPiecesPerStep, -1, 1e6, "Most pieces made in one step, the rest waits; -1: no limit");
    whole("maxDebris", &params.maxDebris, -1, 1e6, "Most moving bodies made by breaking; -1: no limit");
    whole("maxShapes", &params.maxShapes, -1, 1e6, "A body with more pieces is not cut any finer; -1: no limit");
    whole("maxGeneration", &params.maxGeneration, -1, 100, "How often pieces of pieces break; -1: no limit");
    number("minPiece", &params.minPiece, "m", 0, 10, "Smaller pieces become dust (cube root of the volume)");
    number("debrisLifetime", &params.debrisLifetime, "s", 0, 1e6, "Pieces disappear after this time; 0: never");
    number("fadeTime", &params.fadeTime, "s", 0, 60, "The last part of the lifetime, for fading out");
    number("maxSpin", &params.maxSpin, "rad/s", -1, 1e6, "Debris does not turn faster; -1: no limit");
    number("waste", &params.waste, "1", 0, 100, "Energy lost as heat and noise per energy that goes into cracks");
    number("fatigue", &params.fatigue, "1", 0, 1, "How fast hits that are too weak add up");
    number("strength", &params.strength, "1", 0.001, 1000, "Multiplies the strength of all materials");
    flag("stress", &params.stress, "Structures check whether they carry their load");
    whole("bondWork", &params.bondWork, -1, 1e8, "Bond visits per step for the load of structures; -1: all at once");
    whole("chainPerStep", &params.chainPerStep, -1, 1e6, "Most bonds broken by overload in one step; -1: no limit");
    number("reserve", &params.reserve, "1", 1, 100, "Structures built with standsAsBuilt carry this many times their load");
    auto seen = [&](const char* name, const char* text, std::function<double()> g) { reg.addReadOnly(prefix + name, PropType::Int, "1", text, std::move(g)); };
    seen("stats/debris", "Moving bodies made by breaking", [this] { return double(d_->debris); });
    seen("stats/waiting", "Hits that wait for a later step", [this] { return double(d_->queue.size()); });
    seen("stats/cells", "Pieces made in the last step", [this] { return double(d_->stats.cells); });
    seen("stats/bondsBroken", "Bonds broken in the last step", [this] { return double(d_->stats.bondsBroken); });
}

}  // namespace d3::phys::dim3
