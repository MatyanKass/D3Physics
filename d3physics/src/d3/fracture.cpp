// Destruction: from hits to pieces, and the household of the debris.
#include <algorithm>
#include <chrono>

#include "d3/core/hash.h"
#include "fracture_impl.h"

namespace d3::phys::dim3 {

using namespace cut;

namespace {
constexpr int kMostCells = 4096;
constexpr size_t kMostWaiting = 2048;
constexpr int kBusy = 16;      // cells cut in this step
constexpr int kPatience = 8;   // steps
inline double cube(double v) { return v * v * v; }
// How far a point is outside, measured along the face that it is furthest in front of; < 0: inside.
float overshoot(const Hull& h, Vec3 p) {
    float most = -1e30f;
    for (int f = 0; f < h.faceCount(); ++f) most = maxf(most, dot(h.normals[size_t(f)], p) - h.offsets[size_t(f)]);
    return most;
}
inline V place(const Transform& t, V v) { return toV(t.p) + turnV(t.q, v); }
}  // namespace

// ---------------------------------------------------------------- objects

Object* Fracture::Data::find(int body) {
    if (body < 0 || !world->data().valid(body)) return nullptr;
    const size_t s = size_t(slotOf(body));
    if (s >= objectOf.size() || objectOf[s] < 0) return nullptr;
    Object& o = objects[size_t(objectOf[s])];
    return o.alive && o.body == body ? &o : nullptr;
}
int Fracture::Data::newObject(int body) {
    int i;
    if (!freeObjects.empty()) { i = freeObjects.back(); freeObjects.pop_back(); }
    else { i = int(objects.size()); objects.push_back({}); }
    objects[size_t(i)] = Object{};
    objects[size_t(i)].alive = true;
    objects[size_t(i)].body = body;
    const size_t s = size_t(slotOf(body));
    if (objectOf.size() <= s) objectOf.resize(std::max(s + 1, objectOf.size() * 2), -1);
    objectOf[s] = i;
    return i;
}
void Fracture::Data::forget(int i) {
    Object& o = objects[size_t(i)];
    if (!o.alive) return;
    const size_t s = size_t(slotOf(o.body));
    if (s < objectOf.size() && objectOf[s] == i) objectOf[s] = -1;
    if (o.debris) --debris;
    o = Object{};
    freeObjects.push_back(i);
}
void Fracture::Data::index(int i) {
    const Object& o = objects[size_t(i)];
    for (size_t k = 0; k < o.pieces.size(); ++k) {
        if (o.pieces[k].shape < 0) continue;
        const size_t s = size_t(slotOf(o.pieces[k].shape));
        if (pieceOf.size() <= s) pieceOf.resize(std::max(s + 1, pieceOf.size() * 2), -1);
        pieceOf[s] = int32_t(k);
    }
}
std::shared_ptr<const Hull> Fracture::Data::hullOf(Piece& p) const {
    if (!p.hull) {
        if (p.type == ShapeType::Box) p.hull = boxHull(p.half);
        else if (p.type == ShapeType::Sphere) p.hull = ballHull(p.radius);
        else if (p.type == ShapeType::Capsule) p.hull = capsuleHull(p.half.y, p.radius);
    }
    return p.hull;
}

ShapeDef Fracture::Data::defOf(int shape) const {
    ShapeDef d;
    const World::Data& w = world->data();
    if (!w.validShape(shape)) return d;
    const Shape& s = w.shapes[size_t(slotOf(shape))];
    d.position = s.userPosition; d.rotation = s.userRotation;
    d.density = s.density; d.friction = s.friction; d.restitution = s.restitution; d.rollingResistance = s.rolling;
    d.surfaceVelocity = s.surfaceVelocity; d.material = s.material; d.filter = s.filter; d.userData = s.userData;
    return d;
}

// ---------------------------------------------------------------- hits

void Fracture::Data::gather() {
    const World::Data& w = world->data();
    const size_t before = queue.size();
    for (const HitEvent& h : world->hits()) {
        Object* oa = find(h.bodyA);
        Object* ob = find(h.bodyB);
        if (!oa && !ob) continue;
        auto bounce = [&](int shape) { return shape >= 0 && w.validShape(shape) ? w.shapes[size_t(slotOf(shape))].restitution : (shape == -1 ? w.params->groundRestitution : 0.0f); };
        const float e = clampf(maxf(bounce(h.shapeA), bounce(h.shapeB)), 0, 1);
        // the work done by the impulse: what a hit without bounce turns into heat and cracks
        const float energy = 0.5f * h.impulse * h.speed / (1 + e) * (oa && ob ? 0.5f : 1.0f);
        for (int side = 0; side < 2; ++side) {
            if (!(side ? ob : oa)) continue;
            Blow b;
            b.body = side ? h.bodyB : h.bodyA;
            b.shape = side ? h.shapeB : h.shapeA;
            b.other = side ? h.bodyA : h.bodyB;
            const Body* p = w.get(b.body);
            if (!p) continue;
            const Quat q = userRotation(*p);
            b.point = invRotate(q, between(userPosition(*p), DVec3(h.point)));
            b.dir = invRotate(q, side ? h.normal : -h.normal);
            b.energy = energy;
            b.impulse = h.impulse * (oa && ob ? 0.5f : 1.0f);
            const Body* t = w.get(b.other);
            b.size = t ? 2 * minf(t->inner, 1.0f) : 1.0f;
            b.speed = h.speed;
            b.fresh = true;
            queue.push_back(b);
        }
    }
    std::stable_sort(queue.begin() + long(before), queue.end(), [](const Blow& a, const Blow& b) { return a.energy > b.energy; });
    queue.insert(queue.end(), asked.begin(), asked.end());
    asked.clear();
    if (queue.size() > kMostWaiting) queue.resize(kMostWaiting);
}

void Fracture::Data::work() {
    if (queue.empty()) return;
    std::vector<Blow> todo;
    todo.swap(queue);
    // the blows of one body are worked off together
    std::vector<int32_t> next(todo.size(), -1), head, tail(objects.size(), -1);
    std::vector<int32_t> owner;
    for (size_t i = 0; i < todo.size(); ++i) {
        const Object* o = find(todo[i].body);
        if (!o) continue;
        const size_t k = size_t(o - objects.data());
        if (tail[k] < 0) { head.push_back(int32_t(i)); owner.push_back(int32_t(k)); }
        else next[size_t(tail[k])] = int32_t(i);
        tail[k] = int32_t(i);
    }
    later.clear();
    share = int32_t(todo.size());
    // first all the blows, then the new bodies: a blow may give an impulse back to a body that is about
    // to fall apart itself
    std::vector<Commit> commits(head.size());
    for (size_t g = 0; g < head.size(); ++g)
        for (int32_t i = head[g]; i >= 0; i = next[size_t(i)]) {
            strike(objects[size_t(owner[g])], todo[size_t(i)], commits[g]);
            share = std::max(1, share - 1);
        }
    for (size_t g = 0; g < head.size(); ++g) if (commits[g].changed) commit(owner[g], commits[g]);
    queue.insert(queue.end(), later.begin(), later.end());
    later.clear();
}

// How many pieces? With just enough energy to break it, as many as the surface energy allows; from
// there on in proportion to the energy (D. Grady, "Local inertial effects in dynamic fragmentation",
// 1982: the more violent, the larger the part that goes into motion and not into cracks).
int Fracture::Data::cellsFor(const Look& look, const FractureMaterial& m, double volume, double radius, bool whole, double ratio) const {
    const double grain = std::max(1e-3, std::max(double(m.grain), double(params->minPiece)));
    const double k = double(m.toughness) / double(m.surfaceEnergy);
    double v = volume, side = look.side;
    if (!whole) {
        v = look.thick < 1.5 * radius ? 2.8 * radius * radius * look.thick : 1.4 * cube(radius);
        side = std::min(side, 1.7 * radius);
        ratio = radius / grain;
    }
    double n, most;
    if (look.plate) { n = (1 + k / 2) * (1 + k / 2) * ratio; most = side * side / (grain * grain); }
    else { n = cube(1 + k / 2.2) * ratio; most = 2 * v / cube(grain); }
    double cap = params->maxPiecesPerHit >= 0 ? double(params->maxPiecesPerHit) : double(kMostCells);
    if (params->maxDebris >= 0) cap = std::min(cap, double(params->maxDebris));
    if (params->maxPiecesPerStep >= 0) {
        // the blows of one step divide what there is, so that a wall is not crushed on one side only
        const int left = params->maxPiecesPerStep - stats.cells;
        cap = std::min(cap, double(std::max(std::min(left, 4), left / std::max(1, share))));
    }
    return int(std::max(0.0, std::min(std::min(n, std::max(2.0, most)), std::min(cap, double(kMostCells)))));
}

void Fracture::Data::crack(const Object& o, CrackEvent& e, V point, V dir) {
    const Body* b = world->data().get(o.body);
    if (!b) return;
    const Quat q = userRotation(*b);
    e.point = toVec3(moved(userPosition(*b), rotate(q, toF(point))));
    e.normal = rotate(q, toF(dir));
    cracks.push_back(e);
}

Fracture::Data::Meeting Fracture::Data::meet(const Blow& b) const {
    const World::Data& w = world->data();
    Meeting m;
    const Body* me = w.get(b.body);
    if (!me) return m;
    m.at = moved(userPosition(*me), rotate(userRotation(*me), b.point));
    m.dir = rotate(userRotation(*me), b.dir);
    double v[2] = {0, 0};
    const Body* both[2] = {me, w.get(b.other)};
    for (int i = 0; i < 2; ++i) {
        const Body* x = both[i];
        if (!x || x->awake < 0) continue;
        const Vec3 r = between(x->x, m.at);
        v[i] = double(dot(x->v + cross(x->w, r), m.dir));
        if (x->type != BodyType::Dynamic) continue;
        const Vec3 l = tmul(x->R, cross(r, m.dir));
        m.k += double(x->invMass) + double(x->invI.x) * double(l.x) * double(l.x) + double(x->invI.y) * double(l.y) * double(l.y) + double(x->invI.z) * double(l.z) * double(l.z);
    }
    m.closing = v[1] - v[0];
    return m;
}

// The impulse of a hit that broke something was too large: the solver did not know that the thing
// would give way. Some of it is taken back, as much as the energy that is left allows. Equal and
// opposite at one point, so both momenta stay what they were.
void Fracture::Data::giveBack(const Blow& b, double energy) {
    if (!b.fresh || b.ahead || (b.other >= 0 && !world->alive(b.other)) || !(energy > 0) || !(b.impulse > 0)) return;
    const Meeting m = meet(b);
    if (!(m.k > 0)) return;
    const double q = std::min((std::sqrt(m.closing * m.closing + 2 * m.k * energy) - m.closing) / m.k, double(b.impulse));
    if (!(q > 0)) return;
    world->applyImpulse(b.body, m.dir * float(-q), m.at);
    world->applyImpulse(b.other, m.dir * float(q), m.at);
}

// The other way round: the hit is still to come, and what it breaks must be paid for.
void Fracture::Data::charge(const Blow& b, double energy) {
    if (!b.ahead || !(energy > 0)) return;
    const Meeting m = meet(b);
    if (!(m.k > 0) || !(m.closing > 0)) return;
    const double q = (m.closing - std::sqrt(std::max(0.0, m.closing * m.closing - 2 * m.k * energy))) / m.k;
    world->applyImpulse(b.body, m.dir * float(q), m.at);
    world->applyImpulse(b.other, m.dir * float(-q), m.at);
}

// A heavy thing that runs into a structure. If the pieces broke only after the step, the solver would
// have stopped the thing dead at each layer of bricks, and it would never get through. So the coming
// step is looked at: what is about to be hit hard enough comes loose now and pays with speed at once.
void Fracture::Data::lookAhead(float dt) {
    World::Data& w = world->data();
    struct Coming { float fraction; Blow blow; };
    std::vector<Coming> found;
    for (size_t i = 0; i < objects.size(); ++i) {
        const Object& o = objects[i];
        if (!o.alive || !o.anchored) continue;
        const Body& b = w.bodies[size_t(slotOf(o.body))];
        for (int32_t e = b.contacts; e >= 0;) {
            const Contact& c = w.contacts[size_t(e >> 1)];
            const bool isB = e & 1;
            e = isB ? c.nextB : c.nextA;
            if (c.flags & kSensor) continue;
            const Body& x = w.bodies[size_t(isB ? c.bodyA : c.bodyB)];
            if (x.type != BodyType::Dynamic || x.awake < 0 || lengthSq(x.v) <= world->params.hitSpeed * world->params.hitSpeed) continue;
            const int mine = isB ? c.shapeB : c.shapeA;
            const int k = size_t(mine) < pieceOf.size() ? pieceOf[size_t(mine)] : -1;
            if (k < 0 || size_t(k) >= o.pieces.size() || o.pieces[size_t(k)].shape != w.shapeId(mine)) continue;
            const Piece& p = o.pieces[size_t(k)];
            if (x.mass < p.volume * p.density) continue;  // light things bounce off, the usual way
            const Shape& s = w.shapes[size_t(isB ? c.shapeA : c.shapeB)];
            const Vec3 move = (x.v + world->params.gravity * (dt * x.gravityScale)) * dt;
            RayCastOut r;
            Moving m{&s.c, moved(x.x, mul(x.R, s.local.p)), x.q * s.local.q, move, 1};
            if (!castShape(m, w.shapes[size_t(mine)], b, 1, r) || lengthSq(r.normal) < 0.5f) continue;
            Blow h;
            h.body = o.body; h.shape = p.shape; h.other = w.bodyId(isB ? c.bodyA : c.bodyB);
            // where: the corner of the thing that goes first, held to the piece
            const Quat q = userRotation(b);
            const DVec3 tip = moved(moved(m.at, rotate(m.q, support(s.c, invRotate(m.q, -r.normal)))), move * r.fraction);
            const Aabb box = shapeBox(w.shapes[size_t(mine)], b);
            const Vec3 at = vmin(vmax(toVec3(tip), box.lo), box.hi);
            h.point = invRotate(q, between(userPosition(b), DVec3(at)));
            h.dir = invRotate(q, -r.normal);
            h.size = 2 * minf(x.inner, 1.0f);
            h.fresh = h.ahead = true;
            found.push_back({r.fraction, h});
        }
    }
    if (found.empty()) return;
    std::stable_sort(found.begin(), found.end(), [](const Coming& a, const Coming& b) { return a.fraction != b.fraction ? a.fraction < b.fraction : (a.blow.body != b.blow.body ? a.blow.body < b.blow.body : a.blow.shape < b.blow.shape); });
    share = int32_t(found.size());
    std::vector<int32_t> done;
    std::vector<Commit> commits;
    std::vector<int> movers, made;
    for (size_t i = 0; i < found.size(); ++i) {  // structure by structure, so that each is rebuilt once
        const int object = int(find(found[i].blow.body) ? find(found[i].blow.body) - objects.data() : -1);
        if (object < 0 || std::find(done.begin(), done.end(), object) != done.end()) continue;
        done.push_back(object);
        commits.push_back({});
        Commit& c = commits.back();
        const int body = found[i].blow.body;
        for (size_t k = i; k < found.size(); ++k) {
            Blow& b = found[k].blow;
            if (b.body != body) continue;
            const Meeting m = meet(b);
            if (m.k > 0 && m.closing > double(world->params.hitSpeed)) {
                b.speed = float(m.closing);
                b.energy = float(0.5 * m.closing * m.closing / m.k);
                strike(objects[size_t(object)], b, c);
                if (std::find(movers.begin(), movers.end(), b.other) == movers.end()) movers.push_back(b.other);
            }
            share = std::max(1, share - 1);
        }
    }
    for (size_t i = 0; i < done.size(); ++i) {
        if (!commits[i].changed) continue;
        std::vector<int> some;
        commit(done[i], commits[i], &some);
        made.insert(made.end(), some.begin(), some.end());
    }
    queue.insert(queue.end(), later.begin(), later.end());
    later.clear();
    shove(movers, made, dt);
}

// The new pieces stand in the way of the thing that broke them, and they have no contacts yet: in
// one step it would drive deep into them and wedge them sideways into the rest of the wall. So they
// take its speed now, by impulses without bounce: momentum stays, energy can only get less.
void Fracture::Data::shove(const std::vector<int>& movers, const std::vector<int>& made, float dt) {
    World::Data& w = world->data();
    struct Push { int32_t a, b; Vec3 n, ra, rb; float k; };  // n: from a to b
    std::vector<Push> list;
    for (int m : movers) {
        const Body* x = w.get(m);
        if (!x || x->type != BodyType::Dynamic) continue;
        for (int o : made) {
            const Body* y = w.get(o);
            if (!y || o == m) continue;
            const Vec3 move = (x->v - y->v) * dt;
            float best = 1;
            Push p{slotOf(m), slotOf(o), {}, {}, {}, 0};
            for (int32_t i = x->shape; i >= 0; i = w.shapes[size_t(i)].next) {
                const Shape& s = w.shapes[size_t(i)];
                if (s.sensor || s.c.type > ShapeType::Hull) continue;
                const Moving mov{&s.c, moved(x->x, mul(x->R, s.local.p)), x->q * s.local.q, move, 1};
                const Aabb way = boxOf(s.c, mov.at, mov.q);
                const Aabb all = unite(way, {way.lo + move, way.hi + move});
                for (int32_t j = y->shape; j >= 0; j = w.shapes[size_t(j)].next) {
                    const Aabb box = shapeBox(w.shapes[size_t(j)], *y);
                    if (!overlap(all, box) || !w.shouldCollide(i, j)) continue;
                    RayCastOut r;
                    if (!castShape(mov, w.shapes[size_t(j)], *y, best, r) || lengthSq(r.normal) < 0.5f || (p.k > 0 && r.fraction >= best)) continue;
                    best = r.fraction;
                    p.n = -r.normal;
                    // the middle of what they have in common
                    const Vec3 lo = vmax(way.lo + move * r.fraction, box.lo), hi = vmin(way.hi + move * r.fraction, box.hi);
                    const DVec3 at((lo + hi) * 0.5f);
                    p.ra = between(x->x, at);
                    p.rb = between(y->x, at);
                    p.k = 1;
                }
            }
            if (!(p.k > 0)) continue;
            const Vec3 ka = cross(mul(turnedDiagonal(x->R, x->invI), cross(p.ra, p.n)), p.ra), kb = cross(mul(turnedDiagonal(y->R, y->invI), cross(p.rb, p.n)), p.rb);
            p.k = x->invMass + y->invMass + dot(p.n, ka + kb);
            if (p.k > 0) list.push_back(p);
        }
    }
    std::vector<float> sum(list.size(), 0);
    for (int round = 0; round < 8; ++round)
        for (size_t i = 0; i < list.size(); ++i) {
            const Push& p = list[i];
            Body& a = w.bodies[size_t(p.a)];
            Body& b = w.bodies[size_t(p.b)];
            const float closing = dot(a.v + cross(a.w, p.ra) - b.v - cross(b.w, p.rb), p.n);
            const float now = maxf(0.0f, sum[i] + closing / p.k), q = now - sum[i];
            sum[i] = now;
            a.v -= p.n * (q * a.invMass);
            b.v += p.n * (q * b.invMass);
            a.w -= mul(turnedDiagonal(a.R, a.invI), cross(p.ra, p.n)) * q;
            b.w += mul(turnedDiagonal(b.R, b.invI), cross(p.rb, p.n)) * q;
        }
}

void Fracture::Data::strike(Object& o, const Blow& b, Commit& c) {
    const World::Data& w = world->data();
    int i = b.shape >= 0 && w.validShape(b.shape) && size_t(slotOf(b.shape)) < pieceOf.size() ? pieceOf[size_t(slotOf(b.shape))] : -1;
    if (i < 0 || size_t(i) >= o.pieces.size() || o.pieces[size_t(i)].shape != b.shape || o.pieces[size_t(i)].dead) {
        // a stronger hit of this step has already broken it: this one meets no resistance any more
        giveBack(b, double(b.energy));
        return;
    }
    const Piece& p = o.pieces[size_t(i)];
    const FractureMaterial m = mat(p.material);
    const double volume = double(p.volume), size = double(det::cbrt(p.volume));
    double left = double(b.energy), paid = 0;
    CrackEvent e{};
    e.body = o.body; e.shape = b.shape; e.material = p.material;
    const V point = toV(b.point), dir = toV(b.dir);

    Poly solid;
    const std::shared_ptr<const Hull> hull = hullOf(o.pieces[size_t(i)]);
    if (!hull || !fromHull(*hull, solid)) return;
    const Look look = lookAt(solid, volume);
    if (b.cells > 0) {
        if (cutPiece(o, i, b, look, 0, true, b.cells, 1e300, c, e, paid)) { e.energy = float(paid); c.changed = true; crack(o, e, point, dir); }
        return;
    }
    const double tough = std::max(1.0, double(m.toughness) * double(params->strength) * (1 - double(p.damage)));
    const double all = tough * volume / look.longest;          // breaks the whole piece
    const double r1 = std::sqrt(left / (6.2831853 * tough));   // a crater has 2 pi r^2 of new surface,
    const double radius = r1 < look.thick ? r1 : left / (6.2831853 * look.thick * tough);  // a hole 2 pi r t
    const double least = std::max(double(m.grain), 1.5 * double(params->minPiece));
    const bool fine = (params->maxGeneration < 0 || p.generation < params->maxGeneration) && size > 2 * double(params->minPiece);
    const bool room = params->maxShapes < 0 || int(o.pieces.size()) < params->maxShapes;
    double glue = 0;
    for (const Bond& k : o.bonds) if (!k.broken && (k.a == i || k.b == i)) glue += double(k.area) * double(mat(k.material).surfaceEnergy) * double(1 + mat(k.material).ductility) * double(k.health);
    glue *= double(params->strength);
    const bool local = m.holes && fine && room && left < all && radius >= least && look.longest >= 4 * std::max(radius, least);

    const auto cutNow = [&](bool whole) {
        const int cells = cellsFor(look, m, volume, radius, whole, left / all);
        double cost = 0;
        if (cells < 2 && params->maxPiecesPerStep >= 2 && stats.cells > params->maxPiecesPerStep - 2) {
            Blow k = b;
            k.energy = float(left);
            k.fresh = false;
            k.cutOnly = true;
            k.ahead = false;
            later.push_back(k);
        }
        if (cells < 2 || !cutPiece(o, i, b, look, radius, whole, cells, left, c, e, cost)) return false;
        left -= cost; paid += cost;
        c.changed = true;
        return true;
    };
    bool cut = false;
    double spare = 0;  // energy that never got into this piece
    if (local) cut = cutNow(false);
    if (glue > 0 && !cut && !b.cutOnly) {
        double cost = 0;
        flood(o, i, b, std::min(left, double(std::max(1.0f, m.spread)) * glue), e, cost);
        left -= cost; paid += cost;
        c.changed = c.changed || e.bonds > 0;
        bool loose = true;
        for (const Bond& k : o.bonds) loose = loose && (k.broken || (k.a != i && k.b != i));
        // once free, it flies on with the thing that hit it: no more than this can be done to it
        if (loose && b.speed > 0) { spare = left; left = std::min(left, 0.5 * volume * double(p.density) * double(b.speed) * double(b.speed)); spare -= left; }
    }
    if (!cut && fine && left >= all) cut = cutNow(true);
    if (!cut && m.pattern == FracturePattern::Metal) dent(o, i, b, c, e);
    if (!cut && !local && e.dent == 0) {
        // too weak, but not forgotten
        const double share = left / all;
        if (share > 0.25) o.pieces[size_t(i)].damage = std::min(0.9f, o.pieces[size_t(i)].damage + params->fatigue * float(std::min(1.0, share * share)));
    }
    if (!cut && e.bonds == 0 && e.dent == 0) return;
    if (!cut && e.bonds > 0) {
        double most = -1;
        for (const Bond& k : o.bonds) if (k.a == i || k.b == i) if (double(k.area) > most) { most = double(k.area); e.material = k.material; }
    }
    e.energy = float(paid);
    crack(o, e, point, dir);
    if (cut || e.bonds > 0) {
        const double rest = std::max(0.0, left), heat = std::min(rest, paid * double(maxf(params->waste, 0)));
        giveBack(b, rest - heat + spare);
        charge(b, paid + heat);
        if (cut) { c.blow = point; c.scatter += heat * double(clampf(m.scatter, 0, 1)); }
    }
}

// Metal takes the energy by flowing: a corner that was hit becomes flat, a face gets a dent that is
// only reported (the collision shape stays convex).
void Fracture::Data::dent(Object& o, int i, const Blow& b, Commit& c, CrackEvent& e) {
    Piece& p = o.pieces[size_t(i)];
    const FractureMaterial& m = mat(p.material);
    const double flow = 0.5 * double(b.energy) / (3 * double(m.tension) * std::max(0.01, double(params->strength)));  // m^3 pushed aside
    const double ball = std::max(0.02, 0.5 * double(b.size));
    const double depth = std::sqrt(flow / (3.14159265 * ball));
    if (depth < 5e-5) return;
    e.dent = float(depth);
    e.radius = float(std::sqrt(2 * ball * depth));
    if (o.pieces.size() != 1 || p.type == ShapeType::Sphere || p.type == ShapeType::Capsule || !p.hull) return;
    Poly solid, now;
    if (!fromHull(*p.hull, solid)) return;
    const V dir = turnV(conj(p.pose.q), toV(b.dir));
    double tip = 1e300, far = -1e300;
    for (int k = 0; k < solid.nv; ++k) { const double s = dot(dir, solid.at(k)); tip = std::min(tip, s); far = std::max(far, s); }
    const double before = volumeOf(solid);
    double lo = 0, hi = 0.2 * (far - tip);
    const double eps = 1e-7 * (far - tip);
    for (int k = 0; k < 20; ++k) {
        const double h = 0.5 * (lo + hi);
        const Clip r = clip(solid, -dir, -(tip + h), kRegion, eps, now);
        if (r == Clip::Cut && before - volumeOf(now) > flow) hi = h; else lo = h;
    }
    if (clip(solid, -dir, -(tip + hi), kRegion, eps, now) != Clip::Cut) return;
    const double flat = faceArea(now, now.nf - 1), size = double(det::cbrt(p.volume));
    if (flat > 0.1 * size * size || hi < 1e-3 * size) return;  // a face or an edge, or hardly anything
    Cell cell;
    if (!finish(now, cell)) return;
    e.dent = float(hi);
    e.radius = float(std::sqrt(flat / 3.14159265));
    c.defs.push_back(defOf(p.shape));
    c.defs.back().density *= float(before / cell.volume);  // the metal went somewhere: the mass stays
    Piece q = p;
    q.density = c.defs.back().density;
    q.shape = -1;
    q.type = ShapeType::Hull;
    q.hull = cell.hull;
    q.volume = cell.hull->volume;
    q.pose.p = toF(place(p.pose, cell.origin));
    q.origin = toF(toV(p.origin) + cell.origin);
    q.center = toF(place(q.pose, toV(cell.hull->centroid)));
    q.faces.clear();
    for (int32_t t : cell.tags) q.faces.push_back(t <= kSkin && !p.faces.empty() ? p.faces[size_t(kSkin - t)] : uint8_t(kFaceOuter));
    q.def = int32_t(c.defs.size()) - 1;
    p.dead = true;
    for (Bond& k : o.bonds) if (k.a == i) k.a = 1;
    o.pieces.push_back(std::move(q));
    if (!o.from.empty()) o.from.push_back(-1);
    c.changed = c.reshaped = true;
}

// Bonds break outwards from the hit, the nearest first, as long as the energy lasts.
void Fracture::Data::flood(Object& o, int piece, const Blow& b, double budget, CrackEvent& e, double& paid) {
    Rng r(nextSeed());
    std::vector<uint8_t> reached(o.pieces.size(), 0), listed(o.bonds.size(), 0);
    std::vector<int32_t> open;
    auto reach = [&](int i) {
        if (i < 0 || reached[size_t(i)]) return;
        reached[size_t(i)] = 1;
        for (size_t k = 0; k < o.bonds.size(); ++k)
            if (!listed[k] && !o.bonds[k].broken && (o.bonds[k].a == i || o.bonds[k].b == i)) { listed[k] = 1; open.push_back(int32_t(k)); }
    };
    reach(piece);
    while (!open.empty()) {
        size_t best = 0;
        float near = 1e30f;
        for (size_t k = 0; k < open.size(); ++k) {
            const float d = lengthSq(o.bonds[size_t(open[k])].at - b.point);
            if (d < near) { near = d; best = k; }
        }
        Bond& k = o.bonds[size_t(open[best])];
        open.erase(open.begin() + long(best));
        const FractureMaterial& m = mat(k.material);
        const double cost = double(k.area) * double(m.surfaceEnergy) * double(1 + m.ductility) * double(k.health) * double(params->strength) * (0.7 + 0.6 * double(r.uniform()));
        if (cost > budget) {
            if (budget > 0.05 * cost) k.health = maxf(0.05f, k.health - params->fatigue * float(budget / cost));
            break;
        }
        budget -= cost;
        paid += cost;
        k.broken = true;
        ++e.bonds;
        ++stats.bondsBroken;
        e.area += k.area;
        e.radius = maxf(e.radius, std::sqrt(near));
        reach(k.a);
        reach(k.b);
    }
}

bool Fracture::Data::cutPiece(Object& o, int i, const Blow& b, const Look& look, double radius, bool whole, int cells, double energy, Commit& c, CrackEvent& e, double& paid) {
    const Piece p = o.pieces[size_t(i)];
    const FractureMaterial& m = mat(p.material);
    Poly solid;
    if (!p.hull || !fromHull(*p.hull, solid)) return false;
    const Quat back = conj(p.pose.q);
    const V point = turnV(back, toV(b.point) - toV(p.pose.p));
    V dir = unit(turnV(back, toV(b.dir)));
    if (len(dir) < 0.5) dir = unit(toV(p.hull->centroid) - point);
    if (len(dir) < 0.5) dir = {0, -1, 0};
    const double eps = 1e-7 * look.longest;
    std::vector<Cell> made, rest;
    double area = 0;
    CutStats cs;
    const uint64_t seed = nextSeed();
    for (int tries = 0;; ++tries) {
        Plan plan;
        planCut(solid, double(p.volume), look, m, point, dir, toV(p.grain), radius, whole, cells, seed, plan);
        made.clear(); rest.clear();
        area = 0;
        Poly core, spare;
        core.copyFrom(solid);
        if (!whole) {
            // what lies outside the first plane is the first slice, and so on: exact, and no more
            // convex parts than planes
            for (size_t k = 0; k < plan.sideN.size(); ++k) {
                const Clip r = clip(core, plan.sideN[k], plan.sideD[k], kRegion - int(k), eps, spare);
                if (r == Clip::Empty) return false;
                if (r != Clip::Cut) continue;
                Poly slice;
                Cell cell;
                if (clip(core, -plan.sideN[k], -plan.sideD[k], kRegion - int(k), eps, slice) != Clip::Cut || !finish(slice, cell)) continue;
                rest.push_back(std::move(cell));
                core.copyFrom(spare);
            }
            if (rest.empty()) return false;
            for (int f = 0; f < core.nf; ++f) if (core.tag[f] <= kRegion && core.tag[f] > kSkin) area += faceArea(core, f);
        }
        voronoi(core, plan.seeds, plan.metric, eps, made, world->data().jobs, &cs);
        for (const Cell& x : made) area += 0.5 * x.cracked;
        paid = area * double(m.surfaceEnergy) * double(params->strength);
        if (paid <= energy || cells <= 2 || tries >= 4) break;
        cells = std::max(2, cells / 2);
    }
    if (energy < 1e299) paid = std::min(paid, energy);
    if (made.empty() || (whole && made.size() < 2)) return false;

    const World::Data& w = world->data();
    c.defs.push_back(defOf(p.shape));
    const int def = int(c.defs.size()) - 1;
    (void)w;
    auto child = [&](Cell& x) {
        Piece q;
        q.pose = {toF(place(p.pose, x.origin)), p.pose.q};
        q.hull = x.hull;
        q.origin = toF(toV(p.origin) + x.origin);
        q.source = p.source;
        q.material = p.material;
        q.generation = p.generation;
        q.density = p.density;
        q.volume = x.hull->volume;
        q.center = toF(place(q.pose, toV(x.hull->centroid)));
        q.grain = p.grain;
        q.def = def;
        for (int32_t t : x.tags) q.faces.push_back(t <= kSkin ? (p.faces.empty() ? uint8_t(kFaceOuter) : p.faces[size_t(kSkin - t)]) : uint8_t(kFaceInner));
        return q;
    };
    double inside = 0;
    for (Cell& x : made) {
        Piece q = child(x);
        inside += x.volume;
        ++q.generation;
        c.loose.push_back(std::move(q));
    }
    const size_t first = o.pieces.size();
    for (Cell& x : rest) {
        Piece q = child(x);
        q.damage = 0.5f * p.damage;
        // a sliver would only cost time in the structure
        if (x.volume < 0.05 * inside || x.volume < cube(2 * double(params->minPiece))) { c.loose.push_back(std::move(q)); continue; }
        o.pieces.push_back(std::move(q));
        if (!o.from.empty()) o.from.push_back(-2 - i);
    }
    // new glue: between the slices, and between them and the old neighbours
    const size_t old = o.bonds.size();
    std::vector<uint8_t> again(old, 0);
    for (size_t s = first; s < o.pieces.size(); ++s) {
        const Piece& ps = o.pieces[s];
        for (size_t t = first; t < s; ++t) {
            Bond k;
            Object loose;
            loose.gap = float(1e-4 * look.longest);
            if (!bondBetween(loose, o.pieces[t], *o.pieces[t].hull, ps, *ps.hull, k)) continue;
            k.a = int32_t(t); k.b = int32_t(s);
            k.material = p.material;
            o.bonds.push_back(k);
        }
        for (size_t n = 0; n < old; ++n) {
            const Bond was = o.bonds[n];
            if (was.broken || (was.a != i && was.b != i)) continue;
            Bond k;
            const int other = was.a == i ? was.b : was.a;
            if (other >= 0) {
                Piece& po = o.pieces[size_t(other)];
                hullOf(po);
                if (!bondBetween(o, ps, *ps.hull, po, *po.hull, k)) continue;
            } else {
                // the ground it was glued to: a thin block as large as the old patch
                const float thin = 0.01f;
                Piece ground;
                ground.half = {maxf(was.c2, 1e-4f), thin, maxf(was.c1, 1e-4f)};
                const std::shared_ptr<const Hull> h = boxHull(ground.half);
                const Vec3 n0 = was.n, t1 = was.t1;
                ground.pose.q = toQuat(Mat3{t1, n0, cross(t1, n0)});
                ground.pose.p = was.at + n0 * thin;
                if (!bondBetween(o, ps, *ps.hull, ground, *h, k)) continue;
            }
            k.a = int32_t(s); k.b = other;
            k.material = was.material; k.strength = was.strength; k.stiff = was.stiff; k.health = was.health;
            o.bonds.push_back(k);
            again[n] = 1;
        }
    }
    for (size_t n = 0; n < old; ++n) {
        Bond was = o.bonds[n];
        if (was.a != i && was.b != i) continue;
        o.bonds[n].broken = true;
        if (was.broken || again[n] || first == o.pieces.size()) continue;
        // glue without a common face goes over to the slice next to it, if the hole has left one
        const Vec3 at = was.at;
        size_t best = first;
        float near = 1e30f;
        for (size_t s = first; s < o.pieces.size(); ++s) {
            const float gap = overshoot(*o.pieces[s].hull, applyInv(o.pieces[s].pose, at));
            if (gap < near) { near = gap; best = s; }
        }
        if (near > maxf(2 * o.gap, 0.3f * det::cbrt(p.volume)) && !whole) continue;
        (was.a == i ? was.a : was.b) = int32_t(best);
        o.bonds.push_back(was);
    }
    o.pieces[size_t(i)].dead = true;
    ++stats.cuts;
    stats.cells += int(made.size());
    e.pieces += int(made.size());
    e.area += float(area);
    e.radius = whole ? float(0.5 * look.longest) : float(radius);
    return true;
}

// ---------------------------------------------------------------- new bodies

int Fracture::Data::parts(const Object& o, std::vector<int32_t>& part) const {
    const size_t n = o.pieces.size();
    std::vector<int32_t> up(n + 1);
    for (size_t i = 0; i <= n; ++i) up[i] = int32_t(i);
    auto top = [&](int32_t i) { while (up[size_t(i)] != i) { up[size_t(i)] = up[size_t(up[size_t(i)])]; i = up[size_t(i)]; } return i; };
    // the world is node 0, piece i is i + 1
    for (const Bond& b : o.bonds) {
        if (b.broken) continue;
        const int32_t x = top(b.a + 1), y = top(b.b + 1);
        if (x < y) up[size_t(y)] = x; else up[size_t(x)] = y;
    }
    std::vector<int32_t> number(n + 1, -1);
    int count = 0;
    if (o.anchored) number[0] = count++;
    part.assign(n, -1);
    for (size_t i = 0; i < n; ++i) {
        if (o.pieces[i].dead) continue;
        int32_t& k = number[size_t(top(int32_t(i) + 1))];
        if (k < 0) k = count++;
        part[i] = k;
    }
    return count;
}

void Fracture::Data::attach(int slot, Piece& p, const ShapeDef& from, int32_t& tail) {
    World::Data& w = world->data();
    ShapeDef d = from;
    d.position = p.pose.p;
    d.rotation = p.pose.q;
    d.density = p.density;
    Shape s;
    s.c.type = p.type;
    if (p.type == ShapeType::Hull) s.hull = p.hull;
    else { s.c.half = p.half; s.c.radius = p.radius; }
    w.newShape(slot, d, std::move(s), &tail);
    p.shape = w.shapeId(tail);
    p.def = -1;
}

int Fracture::Data::spawn(const Object& parent, const Body& was, std::vector<Piece>& pieces, std::vector<Bond>& bonds, const std::vector<ShapeDef>& defs) {
    World::Data& w = world->data();
    const Quat q = userRotation(was);
    // the frame of a single piece is that of its hull; a group keeps the axes of its parent
    Transform frame;
    if (pieces.size() == 1) frame = pieces[0].pose;
    else {
        double m = 0;
        V c;
        for (const Piece& p : pieces) { const double k = double(p.volume) * double(p.density); m += k; c += toV(p.center) * k; }
        frame.p = m > 0 ? toF(c * (1 / m)) : pieces[0].center;
    }
    for (Piece& p : pieces) {
        p.pose = pieces.size() == 1 ? Transform{} : Transform{p.pose.p - frame.p, p.pose.q};
        p.center = invRotate(frame.q, p.center - frame.p);
    }
    for (Bond& b : bonds) b.at = b.at - frame.p;
    BodyDef d;
    d.position = moved(userPosition(was), rotate(q, frame.p));
    d.rotation = normalize(q * frame.q);
    d.gravityScale = was.gravityScale; d.linearDamping = was.linearDamping; d.angularDamping = was.angularDamping;
    d.allowSleep = was.allowSleep; d.lockLinear = was.lockLinear; d.lockAngular = was.lockAngular; d.userData = was.userData;
    const int slot = w.newBody(d);
    if (slot < 0) return -1;
    int32_t tail = -1;
    for (Piece& p : pieces) attach(slot, p, defs[size_t(p.def)], tail);
    w.updateMass(slot);
    w.refreshBoxes(slot);
    Body& b = w.bodies[size_t(slot)];
    b.v = was.v + cross(was.w, between(was.x, b.x));  // it goes on as the part of the body that it was
    b.w = was.w;
    const int id = w.bodyId(slot);
    const int i = newObject(id);
    Object& o = objects[size_t(i)];
    o.pieces = std::move(pieces);
    o.bonds = std::move(bonds);
    o.debris = true;
    ++debris;
    o.gap = parent.gap;
    o.bondMaterial = parent.bondMaterial;
    index(i);
    splits.push_back({parent.body, id});
    return id;
}

void Fracture::Data::commit(int object, Commit& c, std::vector<int>* out) {
    World::Data& w = world->data();
    const int body = objects[size_t(object)].body, slot = slotOf(body);
    const Object parent = [&] { Object p; const Object& o = objects[size_t(object)]; p.body = o.body; p.gap = o.gap; p.bondMaterial = o.bondMaterial; return p; }();
    if (w.bodies[size_t(slot)].type != BodyType::Static) w.wakeBody(slot);
    std::vector<int32_t> part;
    const int count = parts(objects[size_t(object)], part);
    std::vector<double> mass(size_t(count), 0);
    std::vector<Piece> pieces;
    std::vector<Bond> bonds;
    int keep = -1;       // the part that stays in this body
    bool loosened = false;
    {
        Object& o = objects[size_t(object)];
        for (size_t i = 0; i < part.size(); ++i) if (part[i] >= 0) mass[size_t(part[i])] += double(o.pieces[i].volume) * double(o.pieces[i].density);
        if (o.anchored && mass[0] > 0) keep = 0;
        else {
            for (int k = 0; k < count; ++k) if (mass[size_t(k)] > 0 && (keep < 0 || mass[size_t(k)] > mass[size_t(keep)])) keep = k;
            loosened = o.anchored;
        }
        pieces.swap(o.pieces);
        bonds.swap(o.bonds);
    }
    // who goes where; surfaces must be read before the shapes are gone
    struct Group { std::vector<Piece> pieces; std::vector<Bond> bonds; };
    std::vector<Group> groups(static_cast<size_t>(count));
    std::vector<int32_t> number(pieces.size(), -1), size(static_cast<size_t>(count), 0), from;
    const bool hadFrom = !objects[size_t(object)].from.empty();
    std::vector<int32_t> oldFrom;
    oldFrom.swap(objects[size_t(object)].from);
    std::vector<Vec3> cf, ct;
    {
        Object& o = objects[size_t(object)];
        for (size_t i = 0; i < pieces.size(); ++i) {
            Piece& p = pieces[i];
            if (part[i] < 0) continue;
            if (part[i] != keep && p.def < 0) { c.defs.push_back(defOf(p.shape)); p.def = int32_t(c.defs.size()) - 1; }
            number[i] = size[size_t(part[i])]++;
            if (part[i] == keep) {
                int32_t f = hadFrom && i < oldFrom.size() ? oldFrom[i] : int32_t(i);
                if (f < -1) { const size_t mother = size_t(-2 - f); f = hadFrom && mother < oldFrom.size() ? oldFrom[mother] : int32_t(mother); }
                if (!hadFrom && p.shape < 0) f = -1;
                from.push_back(f);
                const bool had = i < o.contactForce.size();
                cf.push_back(had ? o.contactForce[i] : Vec3{});
                ct.push_back(had ? o.contactTorque[i] : Vec3{});
            }
        }
        for (const Bond& b : bonds) {
            if (b.broken) continue;
            Bond k = b;
            const int g = part[size_t(b.a)];
            k.a = number[size_t(b.a)];
            if (b.b >= 0) k.b = number[size_t(b.b)];
            groups[size_t(g)].bonds.push_back(k);
        }
    }
    Vec3 spin;  // angular momentum, if the shape itself changes
    if (c.reshaped) { const Body& b = w.bodies[size_t(slot)]; const Vec3 l = tmul(b.R, b.w); spin = mul(b.R, dim3::mul(l, b.inertia)); }
    const Body was = w.bodies[size_t(slot)];
    int32_t tail = -1;
    for (size_t i = 0; i < pieces.size(); ++i) {
        Piece& p = pieces[i];
        if (part[i] != keep || part[i] < 0) {
            if (p.shape >= 0 && w.validShape(p.shape)) w.freeShape(slotOf(p.shape));
            p.shape = -1;
        }
        if (part[i] >= 0) groups[size_t(part[i])].pieces.push_back(std::move(p));
    }
    if (keep >= 0) {
        Object& o = objects[size_t(object)];
        o.pieces = std::move(groups[size_t(keep)].pieces);
        o.bonds = std::move(groups[size_t(keep)].bonds);
        o.from = std::move(from);
        o.contactForce = std::move(cf);
        o.contactTorque = std::move(ct);
        o.solvedForce.clear();
        for (int32_t s = w.bodies[size_t(slot)].shape; s >= 0; s = w.shapes[size_t(s)].next) tail = s;
        const int32_t last = tail;
        for (Piece& p : o.pieces) if (p.shape < 0) attach(slot, p, c.defs[size_t(p.def)], tail);
        for (int32_t e = w.bodies[size_t(slot)].contacts; e >= 0;) { Contact& k = w.contacts[size_t(e >> 1)]; k.flags &= ~uint32_t(kKnown); e = (e & 1) ? k.nextB : k.nextA; }
        w.updateMass(slot);
        if (tail != last) w.refreshBoxes(slot, last >= 0 ? w.shapes[size_t(last)].next : -1);
        if (c.reshaped) { Body& b = w.bodies[size_t(slot)]; b.v = was.v; b.w = mul(turnedDiagonal(b.R, b.invI), spin); }
        index(object);
        if (loosened) {
            o.anchored = false;
            o.solver.clear();
            world->setBodyType(body, BodyType::Dynamic);
        }
        o.phase = (o.anchored || o.phase != Object::Quiet) && params->stress && !o.bonds.empty() ? Object::Rebuild : Object::Quiet;
        if (o.phase == Object::Quiet) { o.solver.clear(); o.from.clear(); }  // it does not fit any more
    }
    std::vector<int> made;
    // dust first: it has no body
    const Quat q = userRotation(was);
    const float dustVolume = params->minPiece > 0 ? params->minPiece * params->minPiece * params->minPiece : 0;
    for (Piece& p : c.loose) {
        if (p.volume < dustVolume) {
            const DVec3 at = moved(userPosition(was), rotate(q, p.center));
            dust.push_back({toVec3(at), was.v + cross(was.w, between(was.x, at)), p.volume * p.density, det::cbrt(p.volume), p.material});
            continue;
        }
        std::vector<Piece> one;
        std::vector<Bond> none;
        one.push_back(std::move(p));
        const int id = spawn(parent, was, one, none, c.defs);
        if (id >= 0) made.push_back(id);
    }
    if (c.scatter > 0 && made.size() > 1) {
        // Away from the hit, the near ones faster. What this would add in momentum and angular
        // momentum is taken out again; then the speeds are scaled to the energy there is.
        const DVec3 hit = moved(userPosition(was), rotate(q, toF(c.blow)));
        std::vector<V> push(made.size());
        double m = 0;
        V sum, mid;
        for (size_t i = 0; i < made.size(); ++i) {
            const Body& b = w.bodies[size_t(slotOf(made[i]))];
            const V r = toV(between(hit, b.x));
            const double l = len(r), k = double(b.mass);
            push[i] = l > 1e-9 ? r * (1 / (l * (1 + 4 * l))) : V{};
            m += k;
            sum += push[i] * k;
            mid += toV(between(was.x, b.x)) * k;
        }
        sum = sum * (1 / m);
        mid = mid * (1 / m);
        V turn;
        double in[6] = {};
        for (size_t i = 0; i < made.size(); ++i) {
            const Body& b = w.bodies[size_t(slotOf(made[i]))];
            const V r = toV(between(was.x, b.x)) - mid;
            const double k = double(b.mass);
            turn += cross(r, push[i] - sum) * k;
            in[0] += k * (r.y * r.y + r.z * r.z); in[1] += k * (r.x * r.x + r.z * r.z); in[2] += k * (r.x * r.x + r.y * r.y);
            in[3] -= k * r.x * r.y; in[4] -= k * r.x * r.z; in[5] -= k * r.y * r.z;
        }
        // pieces in one line cannot turn about it: a hair of inertia keeps the matrix invertible
        const double hair = 1e-9 * (in[0] + in[1] + in[2]);
        for (int i = 0; i < 3; ++i) in[i] += hair;
        const double a = in[1] * in[2] - in[5] * in[5], bb = in[4] * in[5] - in[3] * in[2], cc = in[3] * in[5] - in[4] * in[1];
        const double det = in[0] * a + in[3] * bb + in[4] * cc;
        V om;
        if (det > 0)
            om = V{a * turn.x + bb * turn.y + cc * turn.z, bb * turn.x + (in[0] * in[2] - in[4] * in[4]) * turn.y + (in[3] * in[4] - in[0] * in[5]) * turn.z,
                   cc * turn.x + (in[3] * in[4] - in[0] * in[5]) * turn.y + (in[0] * in[1] - in[3] * in[3]) * turn.z} * (1 / det);
        double quad = 0, lin = 0;
        for (size_t i = 0; i < made.size(); ++i) {
            const Body& b = w.bodies[size_t(slotOf(made[i]))];
            push[i] = push[i] - sum - cross(om, toV(between(was.x, b.x)) - mid);
            quad += 0.5 * double(b.mass) * dot(push[i], push[i]);
            lin += double(b.mass) * dot(push[i], toV(b.v));
        }
        if (quad > 0) {
            const double k = (-lin + std::sqrt(lin * lin + 4 * quad * c.scatter)) / (2 * quad);
            if (std::isfinite(k)) for (size_t i = 0; i < made.size(); ++i) w.bodies[size_t(slotOf(made[i]))].v += toF(push[i] * k);
        }
    }
    for (int g = 0; g < count; ++g) {
        if (g == keep || groups[size_t(g)].pieces.empty()) continue;
        const int id = spawn(parent, was, groups[size_t(g)].pieces, groups[size_t(g)].bonds, c.defs);
        if (id >= 0) made.push_back(id);
    }
    if (keep < 0) {
        forget(object);
        if (w.bodies[size_t(slot)].shape < 0) world->destroyBody(body);
        else w.updateMass(slot);
    }
    if (out) *out = std::move(made);
}

// ---------------------------------------------------------------- debris

// Splinters are smaller than what the contact solver was tuned for (its slack is 5 mm): lying on their
// corners some rock, turn or creep by a hair for ever, and one of them keeps its whole heap awake. So
// slow debris that touches something is braked (crumbs do not roll well), and what has not gone
// anywhere for half a second, or was slow for three seconds, counts as still.
void Fracture::Data::settle(Object& o, float dt) {
    World::Data& w = world->data();
    Body& b = w.bodies[size_t(slotOf(o.body))];
    if (b.awake < 0 || b.type != BodyType::Dynamic) { o.restTime = o.slowTime = 0; return; }
    if (params->maxSpin >= 0 && lengthSq(b.w) > params->maxSpin * params->maxSpin) b.w = normalize(b.w) * params->maxSpin;
    if (o.restTime <= 0) { o.restAt = b.x; o.restTurn = b.q; }
    o.restTime += dt;
    const float far = 2 * world->params.linearSlop, slow = 0.2f, enough = maxf(world->params.timeToSleep, 2 * dt);
    const Quat d = conj(o.restTurn) * b.q;
    const float turn = 2 * std::sqrt(d.x * d.x + d.y * d.y + d.z * d.z);  // rad, for small ones
    if (lengthSq(between(o.restAt, b.x)) > far * far || turn * b.outer > 2 * far || turn > 0.5f) o.restTime = 0;
    if (lengthSq(b.v) > slow * slow || lengthSq(b.w) * b.outer * b.outer > slow * slow) o.slowTime = 0;
    o.slowTime += dt;
    if (o.restTime < enough && o.slowTime <= dt) return;
    bool touches = false;
    for (int32_t e = b.contacts; e >= 0;) {
        const Contact& c = w.contacts[size_t(e >> 1)];
        const bool isB = e & 1;
        e = isB ? c.nextB : c.nextA;
        if (!(c.flags & kTouching) || (c.flags & kSensor)) continue;
        const Body& x = w.bodies[size_t(isB ? c.bodyA : c.bodyB)];
        if ((x.type == BodyType::Kinematic && x.awake >= 0) || lengthSq(w.shapes[size_t(isB ? c.shapeA : c.shapeB)].surfaceVelocity) > 0) { o.slowTime = 0; return; }  // it is carried
        touches = true;
    }
    if (!touches) { o.slowTime = 0; return; }  // the top of a flight
    if (o.restTime >= enough || o.slowTime >= 6 * enough) {
        b.v = b.w = {};
        b.sleepTime = maxf(b.sleepTime, world->params.timeToSleep);
        ++settled;
    } else {
        const float brake = 1 / (1 + 6 * dt);
        b.v = b.v * brake;
        b.w = b.w * brake;
    }
}

// A heap in which everything is still, by the measure above or by that of the world, goes to sleep.
void Fracture::Data::sleepHeaps() {
    World::Data& w = world->data();
    const int n = int(w.awakeBodies.size());
    if (settled == 0 || steps % 8 != 0 || !world->params.enableSleep || n == 0) return;
    std::vector<int32_t> up(static_cast<size_t>(n));
    std::vector<uint8_t> busy(static_cast<size_t>(n), 0);
    auto top = [&](int32_t i) { while (up[size_t(i)] != i) { up[size_t(i)] = up[size_t(up[size_t(i)])]; i = up[size_t(i)]; } return i; };
    for (int i = 0; i < n; ++i) {
        const Body& b = w.bodies[size_t(w.awakeBodies[size_t(i)])];
        up[size_t(i)] = i;
        busy[size_t(i)] = b.type != BodyType::Dynamic || b.sleepTime < world->params.timeToSleep || !b.allowSleep || b.joints >= 0;
    }
    for (int32_t ci : w.awakeContacts) {
        const Contact& c = w.contacts[size_t(ci)];
        if (!(c.flags & kTouching) || (c.flags & kSensor)) continue;
        const int32_t a = w.bodies[size_t(c.bodyA)].awake, b = w.bodies[size_t(c.bodyB)].awake;
        if (a < 0 || b < 0) continue;
        const int32_t x = top(a), y = top(b);
        up[size_t(std::max(x, y))] = std::min(x, y);
    }
    for (int32_t i = 0; i < n; ++i) if (busy[size_t(i)]) busy[size_t(top(i))] = 1;
    std::vector<int> heaps;
    for (int32_t i = 0; i < n; ++i) if (top(i) == i && !busy[size_t(i)]) heaps.push_back(w.bodyId(w.awakeBodies[size_t(i)]));
    for (int b : heaps) world->sleep(b);
}

void Fracture::Data::tidyDebris(float dt) {
    const World::Data& w = world->data();
    auto take = [&](int i, bool faded) {
        const int body = objects[size_t(i)].body;
        gone.push_back({body, toVec3(world->centerOfMass(body)), world->mass(body), faded});
        forget(i);
        world->destroyBody(body);
    };
    struct Old { int32_t awake; float key; int32_t object; };
    std::vector<Old> list;
    settled = 0;
    const bool over = params->maxDebris >= 0 && debris > params->maxDebris;
    for (size_t i = 0; i < objects.size(); ++i) {
        Object& o = objects[i];
        if (!o.alive || !o.debris) continue;
        o.age += dt;
        if (params->debrisLifetime > 0 && o.age > params->debrisLifetime) { take(int(i), true); continue; }
        settle(o, dt);
        if (!over) continue;
        const Body* b = w.get(o.body);
        if (!b) continue;
        list.push_back({b->awake >= 0 ? 1 : 0, b->awake >= 0 ? b->mass : -o.age, int32_t(i)});
    }
    sleepHeaps();
    if (!over || debris <= params->maxDebris) return;
    std::sort(list.begin(), list.end(), [](const Old& a, const Old& b) { return a.awake != b.awake ? a.awake < b.awake : (a.key != b.key ? a.key < b.key : a.object < b.object); });
    for (const Old& k : list) { if (debris <= params->maxDebris) break; take(k.object, false); }
}

// ---------------------------------------------------------------- the public step

void Fracture::step(float dt) {
    using Clock = std::chrono::steady_clock;
    auto ms = [](Clock::time_point a, Clock::time_point b) { return std::chrono::duration<float, std::milli>(b - a).count(); };
    const auto t0 = Clock::now();
    Data& d = *d_;
    if (!(dt > 0) || !std::isfinite(dt)) return;
    d.cracks.clear(); d.splits.clear(); d.dust.clear(); d.gone.clear();
    d.stats = {};
    for (size_t i = 0; i < d.objects.size(); ++i)  // somebody else may have destroyed the body or a shape
        if (d.objects[i].alive && !d.world->alive(d.objects[i].body)) d.forget(int(i));
    if (params.enabled) { d.gather(); d.work(); }
    else { d.queue.clear(); d.asked.clear(); }
    const auto t1 = Clock::now();
    if (params.enabled && params.stress) d.stress(dt);
    const auto t2 = Clock::now();
    if (params.enabled) d.lookAhead(dt);
    d.tidyDebris(dt);
    ++d.steps;
    for (const Object& o : d.objects) {
        if (!o.alive) continue;
        ++d.stats.objects;
        d.stats.pieces += int(o.pieces.size());
        d.stats.bonds += int(o.bonds.size());
        d.stats.solving += o.phase != Object::Quiet;
    }
    d.stats.debris = d.debris;
    d.stats.waiting = int(d.queue.size());
    const auto t3 = Clock::now();
    d.stats.msHits = ms(t0, t1); d.stats.msStress = ms(t1, t2); d.stats.msTotal = ms(t0, t3);
}

// ---------------------------------------------------------------- stress

bool Fracture::Data::loads(Object& o, float dt) {
    const World::Data& w = world->data();
    const Body& b = w.bodies[size_t(slotOf(o.body))];
    const size_t n = o.pieces.size();
    if (b.contacts < 0 && o.contactForce.empty()) return false;
    if (o.phase == Object::Quiet && b.awake < 0) {  // everything that touches it sleeps: nothing new
        bool news = b.contacts < 0;                 // the last one has left
        for (int32_t e = b.contacts; e >= 0 && !news;) {
            const Contact& c = w.contacts[size_t(e >> 1)];
            news = w.bodies[size_t((e & 1) ? c.bodyA : c.bodyB)].awake >= 0;
            e = (e & 1) ? c.nextB : c.nextA;
        }
        if (!news) return false;
    }
    if (o.contactForce.size() != n) { o.contactForce.assign(n, {}); o.contactTorque.assign(n, {}); }
    if (o.solvedForce.size() != n) o.solvedForce.assign(n, {});
    if (o.weight <= 0) {
        for (const Piece& p : o.pieces) o.weight += p.volume * p.density;
        o.weight *= maxf(1.0f, length(params ? world->params.gravity : Vec3{})) / float(n);
    }
    std::vector<Vec3>&force = pushes, &torque = twists;
    force.assign(n, {});
    torque.assign(n, {});
    struck.clear();  // pairs that hit each other: that load was a matter of energy
    for (const HitEvent& h : world->hits()) if (h.bodyA == o.body || h.bodyB == o.body) struck.push_back((uint64_t(uint32_t(h.shapeA)) << 32) | uint32_t(h.shapeB));
    std::sort(struck.begin(), struck.end());
    const Quat back = conj(userRotation(b));
    const Vec3 middle = b.center;
    const float k = 1 / dt, sub = float(std::max(1, world->params.substeps));
    for (int32_t e = b.contacts; e >= 0;) {
        const Contact& c = w.contacts[size_t(e >> 1)];
        const bool isB = e & 1;
        e = isB ? c.nextB : c.nextA;
        if (!(c.flags & kTouching) || (c.flags & kSensor) || !(c.m.total > 0)) continue;
        const int shape = isB ? c.shapeB : c.shapeA;
        if (size_t(shape) >= pieceOf.size()) continue;
        const int i = pieceOf[size_t(shape)];
        if (i < 0 || size_t(i) >= n || o.pieces[size_t(i)].shape != w.shapeId(shape)) continue;
        if (!struck.empty() && std::binary_search(struck.begin(), struck.end(), (uint64_t(uint32_t(w.shapeId(c.shapeA))) << 32) | uint32_t(w.shapeId(c.shapeB)))) continue;
        const Body& A = w.bodies[size_t(c.bodyA)];
        Vec3 at;
        float sum = 0;
        for (int q = 0; q < c.m.count; ++q) { const float j = c.m.p[q].jn + 1e-9f; at += c.m.p[q].pA * j; sum += j; }
        const Vec3 world_ = mul(A.R, at * (1 / sum)) + (isB ? between(b.x, A.x) : Vec3{});  // from the centre of mass
        const Vec3 f = rotate(back, mul(A.R, c.m.n * c.m.total + c.m.friction * sub)) * (isB ? k : -k);
        force[size_t(i)] += f;
        torque[size_t(i)] += cross(rotate(back, world_) + middle - o.pieces[size_t(i)].center, f);
    }
    bool changed = false;
    for (size_t i = 0; i < n; ++i) {
        o.contactForce[i] += (force[i] - o.contactForce[i]) * 0.2f;
        o.contactTorque[i] += (torque[i] - o.contactTorque[i]) * 0.2f;
        changed = changed || length(o.contactForce[i] - o.solvedForce[i]) > 0.1f * length(o.solvedForce[i]) + 0.5f * o.weight;
    }
    return changed;
}

void Fracture::Data::setLoads(Object& o) {
    StressSolver& s = o.solver[0];
    const World::Data& w = world->data();
    const Body& b = w.bodies[size_t(slotOf(o.body))];
    const Quat back = conj(userRotation(b));
    const size_t n = o.pieces.size();
    const bool pushed = o.contactForce.size() == n;
    if (o.anchored) {
        const V g = toV(rotate(back, world->params.gravity));
        for (size_t i = 0; i < n; ++i) s.setLoad(int(i), g * (double(o.pieces[i].volume) * double(o.pieces[i].density)) + (pushed ? toV(o.contactForce[i]) : V{}), pushed ? toV(o.contactTorque[i]) : V{});
    } else {
        // nothing holds it: the pushes from outside accelerate every piece, the bonds pass them on
        V f, t, mid;
        double m = 0;
        for (const Piece& p : o.pieces) { const double k = double(p.volume) * double(p.density); m += k; mid += toV(p.center) * k; }
        mid = mid * (1 / m);
        double in[6] = {};
        std::vector<Sym3> own(n);
        for (size_t i = 0; i < n; ++i) {
            const Piece& p = o.pieces[i];
            const V r = toV(p.center) - mid;
            const double k = double(p.volume) * double(p.density);
            if (pushed) { f += toV(o.contactForce[i]); t += toV(o.contactTorque[i]) + cross(r, toV(o.contactForce[i])); }
            Convex c{p.type, p.half, p.radius, p.hull.get()};
            own[i] = rotated(massOf(c, p.density).inertia, toMat3(p.pose.q));
            in[0] += k * (r.y * r.y + r.z * r.z) + double(own[i].xx); in[1] += k * (r.x * r.x + r.z * r.z) + double(own[i].yy); in[2] += k * (r.x * r.x + r.y * r.y) + double(own[i].zz);
            in[3] += -k * r.x * r.y + double(own[i].xy); in[4] += -k * r.x * r.z + double(own[i].xz); in[5] += -k * r.y * r.z + double(own[i].yz);
        }
        const double a = in[1] * in[2] - in[5] * in[5], bb = in[4] * in[5] - in[3] * in[2], cc = in[3] * in[5] - in[4] * in[1];
        const double det = in[0] * a + in[3] * bb + in[4] * cc;
        V al;
        if (det > 0)
            al = V{a * t.x + bb * t.y + cc * t.z, bb * t.x + (in[0] * in[2] - in[4] * in[4]) * t.y + (in[3] * in[4] - in[0] * in[5]) * t.z,
                   cc * t.x + (in[3] * in[4] - in[0] * in[5]) * t.y + (in[0] * in[1] - in[3] * in[3]) * t.z} * (1 / det);
        const V acc = f * (1 / m);
        for (size_t i = 0; i < n; ++i) {
            const Piece& p = o.pieces[i];
            const V r = toV(p.center) - mid;
            const double k = double(p.volume) * double(p.density);
            const V ia{double(own[i].xx) * al.x + double(own[i].xy) * al.y + double(own[i].xz) * al.z, double(own[i].xy) * al.x + double(own[i].yy) * al.y + double(own[i].yz) * al.z,
                       double(own[i].xz) * al.x + double(own[i].yz) * al.y + double(own[i].zz) * al.z};
            s.setLoad(int(i), (pushed ? toV(o.contactForce[i]) : V{}) - (acc + cross(al, r)) * k, (pushed ? toV(o.contactTorque[i]) : V{}) - ia);
        }
    }
    o.solvedForce = pushed ? o.contactForce : std::vector<Vec3>(n);
    s.start();
}

void Fracture::Data::solveAll(Object& o) {
    if (o.solver.empty()) o.solver.emplace_back();
    o.solver[0].tolerance = 1e-9;
    o.solver[0].build(o.pieces, o.bonds, materials);
    setLoads(o);
    o.solver[0].iterate(1 << 20);
    o.solver[0].evaluate(o.bonds, materials, params->strength);
}

void Fracture::Data::overload(int object) {
    Object& o = objects[size_t(object)];
    o.solver[0].evaluate(o.bonds, materials, params->strength);
    std::vector<int32_t> over;
    float most = 0;
    for (size_t i = 0; i < o.bonds.size(); ++i) {
        most = maxf(most, o.bonds[i].load);
        if (o.bonds[i].load > 1) over.push_back(int32_t(i));
    }
    if (over.empty()) { o.phase = Object::Quiet; return; }
    std::sort(over.begin(), over.end(), [&](int32_t a, int32_t b) { return o.bonds[size_t(a)].load != o.bonds[size_t(b)].load ? o.bonds[size_t(a)].load > o.bonds[size_t(b)].load : a < b; });
    CrackEvent e{};
    e.body = o.body; e.shape = -1; e.overload = true;
    e.material = o.bonds[size_t(over[0])].material;
    V at;
    // the most loaded ones go first; the others may be relieved when those are gone
    int left = params->chainPerStep >= 0 ? params->chainPerStep : 1 << 30;
    for (int32_t i : over) {
        Bond& b = o.bonds[size_t(i)];
        if (left-- <= 0 || b.load < 0.6f * most) break;
        const FractureMaterial& m = mat(b.material);
        b.stiff *= maxf(0.3f, 1 / b.load);
        if (b.stiff > 1 / (1 + maxf(m.ductility, 0)) && m.ductility > 0) continue;  // it stretches and hands load over
        b.broken = true;
        ++e.bonds;
        ++stats.bondsBroken;
        e.area += b.area;
        at += toV(b.at);
    }
    o.phase = Object::Rebuild;
    if (e.bonds == 0) return;
    e.energy = 0;
    crack(o, e, at * (1.0 / e.bonds), V{0, -1, 0});
    Commit c;
    commit(object, c);
}

void Fracture::Data::stress(float dt) {
    const World::Data& w = world->data();
    const int n = int(objects.size());
    if (n == 0) return;
    int budget = params->bondWork < 0 ? 1 << 30 : params->bondWork;
    const int whole = budget;
    int last = -1;
    if (turn >= n) turn = 0;
    for (int k = 0; k < n && budget > 0; ++k) {
        const int i = (turn + k) % n;
        {
            Object& o = objects[size_t(i)];
            if (!o.alive || o.bonds.empty()) continue;
            const Body& b = w.bodies[size_t(slotOf(o.body))];
            if (!o.anchored && b.awake < 0) continue;
            const bool changed = loads(o, dt);
            // Cutting and this do not go into the same step: while a wall is being knocked to pieces, each
            // solution would be out of date before it is used. But nobody waits for longer than that.
            if (stats.cells > kBusy && o.waited < kPatience) { ++o.waited; continue; }
            o.waited = 0;
            if (o.phase == Object::Quiet) {
                if (!changed) continue;
                o.phase = o.solver.empty() ? Object::Rebuild : Object::Solve;
                if (o.phase == Object::Solve) setLoads(o);
            }
            const int visits = std::max(1, int(o.bonds.size()));
            if (o.phase == Object::Rebuild) {
                if (o.solver.empty()) { o.solver.emplace_back(); o.from.clear(); }
                o.solver[0].build(o.pieces, o.bonds, materials, o.from.empty() ? nullptr : &o.from);
                o.from.resize(o.pieces.size());
                for (size_t q = 0; q < o.from.size(); ++q) o.from[q] = int32_t(q);
                setLoads(o);
                o.phase = Object::Solve;
                budget -= visits * 8;
            }
            if (!o.solver[0].solved() && budget > 0) {
                const int most = std::max(1, budget / visits);
                budget -= o.solver[0].iterate(most) * visits;
            }
            last = i;
            if (!o.solver[0].solved()) continue;
        }
        overload(i);
    }
    if (last >= 0) turn = last + (objects[size_t(last)].alive && objects[size_t(last)].phase != Object::Quiet ? 0 : 1);
    stats.bondVisits = whole - budget;
}

}  // namespace d3::phys::dim3
