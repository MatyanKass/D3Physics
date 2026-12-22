// D3 Physics 3D: from boxes that overlap to points that touch.
#include <algorithm>
#include <cmath>

#include "world_impl.h"

namespace d3::phys::dim3 {

// ---------------------------------------------------------------- pair set

int32_t* PairSet::find(uint64_t key) {
    if (slots_.empty()) return nullptr;
    for (size_t i = home(key);; i = (i + 1) & (slots_.size() - 1)) {
        if (!slots_[i].used) return nullptr;
        if (slots_[i].key == key) return &slots_[i].value;
    }
}
void PairSet::insert(uint64_t key, int32_t value) {
    if (size_t(count_ + 1) * 2 > slots_.size()) {
        std::vector<Slot> old = std::move(slots_);
        slots_.assign(old.empty() ? 64 : old.size() * 2, Slot{0, 0, 0});
        for (const Slot& s : old) {
            if (!s.used) continue;
            size_t i = home(s.key);
            while (slots_[i].used) i = (i + 1) & (slots_.size() - 1);
            slots_[i] = s;
        }
    }
    size_t i = home(key);
    while (slots_[i].used) i = (i + 1) & (slots_.size() - 1);
    slots_[i] = {key, value, 1};
    ++count_;
}
void PairSet::erase(uint64_t key) {
    if (slots_.empty()) return;
    const size_t mask = slots_.size() - 1;
    size_t i = home(key);
    while (slots_[i].used && slots_[i].key != key) i = (i + 1) & mask;
    if (!slots_[i].used) return;
    --count_;
    // close the gap so that later searches do not stop early
    size_t j = i;
    for (;;) {
        j = (j + 1) & mask;
        if (!slots_[j].used) break;
        const size_t h = home(slots_[j].key);
        const bool between = i <= j ? (h > i && h <= j) : (h > i || h <= j);
        if (between) continue;
        slots_[i] = slots_[j];
        i = j;
    }
    slots_[i].used = 0;
}

// ---------------------------------------------------------------- pairs

namespace {

inline uint64_t pairKey(int a, int b) { return a < b ? uint64_t(uint32_t(a)) << 32 | uint32_t(b) : uint64_t(uint32_t(b)) << 32 | uint32_t(a); }

inline bool passes(const Filter& a, const Filter& b) {
    if (a.group != 0 && a.group == b.group) return a.group > 0;
    return (a.category & b.mask) != 0 && (b.category & a.mask) != 0;
}

// How far the lowest corner of a world box is above a plane shape.
float aboveBox(const Shape& plane, const Body& b, const Aabb& box) {
    const Vec3 n = mul(b.R, rotate(plane.local.q, plane.planeNormal));
    const DVec3 p = moved(b.x, mul(b.R, plane.local.p));
    const Vec3 low{n.x > 0 ? box.lo.x : box.hi.x, n.y > 0 ? box.lo.y : box.hi.y, n.z > 0 ? box.lo.z : box.hi.z};
    return float(double(n.x) * (double(low.x) - p.x) + double(n.y) * (double(low.y) - p.y) + double(n.z) * (double(low.z) - p.z));
}

void link(std::vector<Contact>& contacts, Body& b, int contact, int side) {
    Contact& c = contacts[size_t(contact)];
    const int32_t head = b.contacts, me = contact * 2 + side;
    (side ? c.nextB : c.nextA) = head;
    (side ? c.prevB : c.prevA) = -1;
    if (head >= 0) { Contact& h = contacts[size_t(head >> 1)]; ((head & 1) ? h.prevB : h.prevA) = me; }
    b.contacts = me;
    ++b.contactCount;
}
void unlink(std::vector<Contact>& contacts, Body& b, int contact, int side) {
    Contact& c = contacts[size_t(contact)];
    const int32_t next = side ? c.nextB : c.nextA, prev = side ? c.prevB : c.prevA;
    if (next >= 0) { Contact& n = contacts[size_t(next >> 1)]; ((next & 1) ? n.prevB : n.prevA) = prev; }
    if (prev >= 0) { Contact& p = contacts[size_t(prev >> 1)]; ((prev & 1) ? p.nextB : p.nextA) = next; }
    else b.contacts = next;
    --b.contactCount;
}

}  // namespace

void World::Data::queueShape(int shape) {
    Shape& s = shapes[size_t(shape)];
    if (s.queued || s.c.type == ShapeType::Plane) return;
    s.queued = true;
    seekers.push_back(shape);
}

bool World::Data::shouldCollide(int i, int j) const {
    const Shape& a = shapes[size_t(i)];
    const Shape& b = shapes[size_t(j)];
    if (a.body == b.body || a.body < 0 || b.body < 0) return false;
    const Body& A = bodies[size_t(a.body)];
    const Body& B = bodies[size_t(b.body)];
    if (a.sensor || b.sensor) {
        if (a.sensor && b.sensor) return false;
        if ((a.sensor ? B : A).type == BodyType::Static) return false;  // a trigger looks for things that move
        if (a.c.type > ShapeType::Hull && b.c.type > ShapeType::Hull) return false;  // two surfaces have no inside to meet in
    } else if (A.type != BodyType::Dynamic && B.type != BodyType::Dynamic) return false;
    if (!passes(a.filter, b.filter)) return false;
    // joined bodies ignore each other unless the joint says otherwise
    const Body& few = A.joints < 0 ? A : B;
    const int other = &few == &A ? b.body : a.body;
    for (int32_t e = few.joints; e >= 0;) {
        const Joint& jt = joints[size_t(e >> 1)];
        const int32_t o = (e & 1) ? jt.a : jt.b;
        if (o == other && !jt.def.collideConnected) return false;
        e = (e & 1) ? jt.nextB : jt.nextA;
    }
    return true;
}

void World::Data::updatePairs() {
    if (seekers.empty()) return;
    const int n = int(seekers.size());
    constexpr int kGrain = 64;
    const int chunks = (n + kGrain - 1) / kGrain;
    if (int(pairChunks.size()) < chunks) pairChunks.resize(size_t(chunks));
    runner().chunks(n, kGrain, [&](int chunk, int begin, int end, int) {
        std::vector<uint64_t>& out = pairChunks[size_t(chunk)];
        out.clear();
        for (int k = begin; k < end; ++k) {
            const int si = seekers[size_t(k)];
            const Shape& s = shapes[size_t(si)];
            if (s.body < 0) continue;
            auto visit = [&](int32_t other) {
                if (other == si) return;
                const Shape& o = shapes[size_t(other)];
                if (o.queued && other < si) return;  // it will find us
                const uint64_t key = pairKey(si, other);
                if (o.body == s.body || pairs.find(key) || !shouldCollide(si, other)) return;
                out.push_back(key);
            };
            moving.query(s.fat, visit);
            if (bodies[size_t(s.body)].awake < 0) continue;
            still.query(s.fat, visit);
            for (int32_t p : planes)
                if (aboveBox(shapes[size_t(p)], bodies[size_t(shapes[size_t(p)].body)], s.fat) <= 0) visit(p);
        }
    });
    newPairs.clear();
    for (int c = 0; c < chunks; ++c) newPairs.insert(newPairs.end(), pairChunks[size_t(c)].begin(), pairChunks[size_t(c)].end());
    for (int32_t s : seekers) shapes[size_t(s)].queued = false;
    seekers.clear();
    std::sort(newPairs.begin(), newPairs.end());
    newPairs.erase(std::unique(newPairs.begin(), newPairs.end()), newPairs.end());

    for (uint64_t key : newPairs) {
        int a = int(key >> 32), b = int(key & 0xFFFFFFFFu);
        if (shapes[size_t(b)].c.type < shapes[size_t(a)].c.type) std::swap(a, b);
        const Shape& sa = shapes[size_t(a)];
        const Shape& sb = shapes[size_t(b)];
        int ci;
        if (!freeContacts.empty()) { ci = freeContacts.back(); freeContacts.pop_back(); }
        else { ci = int(contacts.size()); contacts.push_back({}); }
        Contact& c = contacts[size_t(ci)];
        c = Contact{};
        c.shapeA = a; c.shapeB = b; c.bodyA = sa.body; c.bodyB = sb.body;
        c.friction = std::sqrt(sa.friction * sb.friction);
        c.restitution = maxf(sa.restitution, sb.restitution);
        if (const float share = maxf(sa.rolling, sb.rolling); share > 0) {
            // of the radius of what rolls, whichever of the two it was given to: a ball or capsule, else the smaller solid
            const float ra = sa.c.radius, rb = sb.c.radius;
            const float ia = sa.c.type <= ShapeType::Hull ? bodies[size_t(sa.body)].inner : 1e30f, ib = sb.c.type <= ShapeType::Hull ? bodies[size_t(sb.body)].inner : 1e30f;
            const float r = ra > 0 && rb > 0 ? minf(ra, rb) : (ra > 0 || rb > 0 ? maxf(ra, rb) : minf(ia, ib));
            c.rolling = share * (r < 1e30f ? r : 0.0f);
        }
        if (sa.sensor || sb.sensor) c.flags |= kSensor;
        if (sb.c.type == ShapeType::Plane) c.flags |= kPlane;
        if (sb.concave()) {
            c.flags |= kFacets;
            if (!freeMore.empty()) { c.more = freeMore.back(); freeMore.pop_back(); }
            else { c.more = int(more.size()); more.push_back({}); }
            more[size_t(c.more)].count = 0;
        }
        if (lengthSq(sa.surfaceVelocity) + lengthSq(sb.surfaceVelocity) > 0) c.flags |= kBelt;
        link(contacts, bodies[size_t(c.bodyA)], ci, 0);
        link(contacts, bodies[size_t(c.bodyB)], ci, 1);
        pairs.insert(key, ci);
        c.flags |= kListed;
        untidy = untidy || (!awakeContacts.empty() && awakeContacts.back() > ci);
        awakeContacts.push_back(ci);
    }
}

void World::Data::destroyContact(int ci, bool wake) {
    Contact& c = contacts[size_t(ci)];
    if (c.flags & kPressed) {
        if (c.flags & kSensor) {
            const bool aIs = shapes[size_t(c.shapeA)].sensor;
            (inStep ? sensorEvents : laterSensors).push_back({bodyId(aIs ? c.bodyA : c.bodyB), shapeId(aIs ? c.shapeA : c.shapeB), bodyId(aIs ? c.bodyB : c.bodyA), shapeId(aIs ? c.shapeB : c.shapeA), false});
        } else (inStep ? ends : laterEnds).push_back({bodyId(c.bodyA), bodyId(c.bodyB), shapeId(c.shapeA), shapeId(c.shapeB)});
    }
    if (wake && (c.flags & kTouching) && !(c.flags & kSensor)) {
        const int a = c.bodyA, b = c.bodyB;
        wakeBody(a);
        wakeBody(b);
    }
    Contact& d = contacts[size_t(ci)];
    unlink(contacts, bodies[size_t(d.bodyA)], ci, 0);
    unlink(contacts, bodies[size_t(d.bodyB)], ci, 1);
    pairs.erase(pairKey(d.shapeA, d.shapeB));
    if (d.more >= 0) freeMore.push_back(d.more);
    d = Contact{};
    deadContacts.push_back(ci);
    untidy = true;
}

// ---------------------------------------------------------------- narrow phase

namespace {

// Gives the new points the impulses of the old ones: same features first, then the nearest.
void inherit(Manifold& now, const Manifold* old, int oldCount, float near) {
    const Manifold* best = nullptr;
    float d = 0.9f;
    for (int i = 0; i < oldCount; ++i) {
        const float x = dot(old[i].n, now.n);
        if (old[i].count && x > d) { d = x; best = &old[i]; }
    }
    if (!best) return;
    now.friction = best->friction;
    now.twist = best->twist;
    bool used[4] = {}, got[4] = {};
    for (int i = 0; i < now.count; ++i)
        for (int k = 0; k < best->count; ++k)
            if (!used[k] && best->p[k].id == now.p[i].id) { now.p[i].jn = best->p[k].jn; used[k] = got[i] = true; break; }
    for (int i = 0; i < now.count; ++i) {
        if (got[i]) continue;
        float r = near * near;
        int at = -1;
        for (int k = 0; k < best->count; ++k) {
            const float l = lengthSq(best->p[k].pA - now.p[i].pA);
            if (!used[k] && l < r) { r = l; at = k; }
        }
        if (at >= 0) { now.p[i].jn = best->p[at].jn; used[at] = true; }
    }
}

struct Frames {  // shape A -> core A, shape A -> core B
    const Shape* a;
    const Shape* b;
    Transform rel;  // shape B seen from shape A
    Vec3 toCoreA(Vec3 p) const { return a->centred ? p : apply(a->local, p); }
    Vec3 toCoreB(Vec3 p) const { const Vec3 q = applyInv(rel, p); return b->centred ? q : apply(b->local, q); }
};

void convert(const LocalManifold& l, const Frames& f, Manifold& m) {
    m.n = f.a->centred ? l.n : rotate(f.a->local.q, l.n);
    m.count = l.count;
    m.friction = {}; m.twist = 0; m.total = 0;
    for (int i = 0; i < l.count; ++i)
        m.p[i] = {f.toCoreA(l.pts[i].p), f.toCoreB(l.pts[i].p + l.n * l.pts[i].s), 0, l.pts[i].id};
}

}  // namespace

namespace {
struct Exit { Vec3 p, n; uint8_t material = 0; };  // a point of the surface and its normal
// The nearest face of the solid blocks around p, looking along the axes. False: p is not inside.
// Of equally near ones the upper wins, then -x, +x, -z, +z, -y.
bool wayOut(const VoxelGrid& g, Vec3 p, Exit& out) {
    const float k = 1.0f / g.cell;
    const int c[3] = {detail::cellFloor(p.x * k), detail::cellFloor(p.y * k), detail::cellFloor(p.z * k)};
    if (!g.at(c[0], c[1], c[2])) return false;
    static const int kWay[6][2] = {{1, 1}, {0, -1}, {0, 1}, {2, -1}, {2, 1}, {1, -1}};  // axis, side
    float best = 1e30f;
    for (const auto& w : kWay) {
        int at[3] = {c[0], c[1], c[2]};
        uint8_t last = 0;
        for (;;) {
            const uint8_t m = g.at(at[0], at[1], at[2]);
            if (!m) break;
            last = m;
            at[w[0]] += w[1];
        }
        const float face = float(w[1] > 0 ? at[w[0]] : at[w[0]] + 1) * g.cell, way = (face - get(p, w[0])) * float(w[1]);
        if (way >= best) continue;
        best = way;
        out.p = p;
        setAt(out.p, w[0], face);
        out.n = {};
        setAt(out.n, w[0], float(w[1]));
        out.material = last;
    }
    return true;
}
}  // namespace

// A convex against everything with a surface: facets with the same normal become one contact.
void World::Data::collideFacets(Contact& c, const Shape& a, const Shape& b, const Transform& rel, float margin, Manifold* old, int oldCount) {
    // the box of A in the frame of B
    const Aabb la = localBounds(a.c);
    const Vec3 half = (la.hi - la.lo) * 0.5f, mid = applyInv(rel, center(la));
    const Mat3 R = toMat3(rel.q);  // axes of B in A: |R^T| maps extents of A to B
    const Vec3 ext{std::fabs(R.cx.x) * half.x + std::fabs(R.cx.y) * half.y + std::fabs(R.cx.z) * half.z,
                   std::fabs(R.cy.x) * half.x + std::fabs(R.cy.y) * half.y + std::fabs(R.cy.z) * half.z,
                   std::fabs(R.cz.x) * half.x + std::fabs(R.cz.y) * half.y + std::fabs(R.cz.z) * half.z};
    const Aabb box{mid - ext - Vec3{margin, margin, margin}, mid + ext + Vec3{margin, margin, margin}};

    constexpr int kGroups = 1 + kMoreManifolds, kPoints = 72;  // a flat end of 64 corners across a seam
    struct Group { Vec3 n; float deepest; int count; uint8_t material; LocalPoint* pts; };
    Group g[kGroups];
    Scratch<LocalPoint, kGroups * kPoints> room;
    Scratch<LocalPoint, kFacetPoints> pts;
    int groups = 0;
    auto add = [&](const LocalManifold& m, uint8_t material) {  // its points are in pts
        float deep = 1e30f;
        for (int i = 0; i < m.count; ++i) deep = minf(deep, pts[i].s);
        int at = -1;
        for (int i = 0; i < groups; ++i) if (dot(g[i].n, m.n) > 0.9995f) { at = i; break; }
        if (at < 0) {
            if (groups < kGroups) { at = groups++; g[at].pts = room + at * kPoints; }
            else {  // no room: replace the shallowest if this one is deeper
                int worst = 0;
                for (int i = 1; i < kGroups; ++i) if (g[i].deepest > g[worst].deepest) worst = i;
                if (g[worst].deepest <= deep) return;
                at = worst;
            }
            g[at].n = m.n; g[at].count = 0; g[at].deepest = 1e30f; g[at].material = material;
        }
        Group& o = g[at];
        if (deep < o.deepest) { o.deepest = deep; o.n = m.n; o.material = material; }
        for (int i = 0; i < m.count; ++i) {
            bool twin = false;  // neighbours report shared corners twice
            for (int k = 0; k < o.count && !twin; ++k)
                if (lengthSq(o.pts[k].p - pts[i].p) < 1e-6f) { twin = true; if (pts[i].s < o.pts[k].s) o.pts[k] = pts[i]; }
            if (twin) continue;
            if (o.count == kPoints) o.count = reducePoints(o.pts, o.count, o.n);
            o.pts[o.count++] = pts[i];
        }
    };
    auto take = [&](const Triangle& t) {
        const Facet f = facetOf(t, rel);
        if (lengthSq(f.n) < 0.5f) return;
        LocalManifold m;
        collideFacet(a.c, f, margin, m, pts);
        if (m.count) add(m, f.material);
    };
    Exit out;
    if (b.c.type == ShapeType::Voxels && wayOut(*b.voxels, applyInv(rel, a.c.type == ShapeType::Hull ? a.c.hull->centroid : Vec3{}), out)) {
        // The middle is inside the rock, where no surface faces it: pushed out by the shortest way.
        const Vec3 n = rotate(rel.q, out.n);
        LocalManifold m;
        collidePlane(a.c, n, dot(n, apply(rel, out.p)), margin, m);
        for (int i = 0; i < m.count; ++i) pts[i] = m.pts[i];
        if (m.count) add(m, out.material);
    } else if (b.c.type == ShapeType::Mesh) forTriangles(*b.mesh, box, take);
    else if (b.c.type == ShapeType::HeightField) forTriangles(*b.field, box, take);
    else forTriangles(*b.voxels, box, take);

    // the deepest first: it is the one that lives inside the contact
    for (int i = 1; i < groups; ++i) for (int k = i; k > 0 && g[k].deepest < g[k - 1].deepest; --k) std::swap(g[k], g[k - 1]);
    const Frames f{&a, &b, rel};
    MoreManifolds& extra = more[size_t(c.more)];
    c.m.count = 0;
    extra.count = 0;
    const float near = 0.25f * maxf(bodies[size_t(a.body)].inner, 0.04f);
    for (int i = 0; i < groups; ++i) {
        LocalManifold l;
        l.n = g[i].n;
        l.count = g[i].count > 4 ? reducePoints(g[i].pts, g[i].count, l.n) : g[i].count;
        for (int k = 0; k < l.count; ++k) l.pts[k] = g[i].pts[k];
        Manifold& m = i == 0 ? c.m : extra.m[extra.count++];
        convert(l, f, m);
        m.material = g[i].material;
        inherit(m, old, oldCount, near);
    }
}

constexpr float kRestTurn = 0.02f;  // rad

void World::Data::updateContact(Contact& c) {
    c.flags &= ~uint32_t(kFull);
    const Shape& sa = shapes[size_t(c.shapeA)];
    const Shape& sb = shapes[size_t(c.shapeB)];
    const Body& A = bodies[size_t(c.bodyA)];
    const Body& B = bodies[size_t(c.bodyB)];
    if ((c.flags & kPlane) ? aboveBox(sb, B, sa.fat) > 0 : !dim3::overlap(sa.fat, sb.fat)) { c.flags |= kGone; return; }

    // Seen from the larger body, how far did the smaller one move since the last full collision?
    const bool smallB = B.outer < A.outer && !(c.flags & (kPlane | kFacets));
    const Body& S = smallB ? B : A;
    const Body& L = smallB ? A : B;
    const Vec3 p = tmul(L.R, between(L.x, S.x));
    const Quat q = conj(L.q) * S.q;
    if (c.flags & kKnown) {
        const Vec3 dp = p - c.relP;
        const float dx = q.x - c.relQ.x, dy = q.y - c.relQ.y, dz = q.z - c.relQ.z, dw = q.w - c.relQ.w;
        const float turn = 2.0f * std::sqrt(dx * dx + dy * dy + dz * dz + dw * dw) * S.outer;
        const float way = length(dp) + turn;
        if (way < c.slack) {  // as good as unmoved: the old points still hold
            const float rx = A.q.x - c.restQ.x, ry = A.q.y - c.restQ.y, rz = A.q.z - c.restQ.z, rw = A.q.w - c.restQ.w;
            if (rx * rx + ry * ry + rz * rz + rw * rw > kRestTurn * kRestTurn * 0.25f) {  // both turned together: a new rest pose
                c.restQ = A.q; c.restD = between(A.x, B.x);
                c.relP = p; c.relQ = q; c.slack -= way;
            }
            return;
        }
    }
    c.relP = p;
    c.relQ = q;
    c.restQ = A.q;
    c.restD = between(A.x, B.x);
    c.flags |= kKnown | kFull;

    const float still = minf(0.2f * params->linearSlop, 0.02f * maxf(S.inner, 0.005f));
    const float margin = (c.flags & kSensor) ? 0.0f : minf(params->speculativeDistance, minf(sa.speculative, sb.speculative));
    Transform rel{tmul(A.R, between(A.x, B.x)), conj(A.q) * B.q};
    if (!sa.centred || !sb.centred) rel = tmul(sa.local, mul(rel, sb.local));

    if (c.flags & kFacets) {
        Manifold old[1 + kMoreManifolds];
        int n = 0;
        if (c.flags & kTouching) {
            old[n++] = c.m;
            const MoreManifolds& e = more[size_t(c.more)];
            for (int i = 0; i < e.count; ++i) old[n++] = e.m[i];
        }
        collideFacets(c, sa, sb, rel, margin, old, n);
        c.slack = still;
        if (c.m.count) c.flags |= kTouching; else c.flags &= ~uint32_t(kTouching);
        return;
    }
    LocalManifold l;
    l.gap = 0;
    if (c.flags & kPlane) {
        const Vec3 n = rotate(rel.q, sb.planeNormal);
        collidePlane(sa.c, n, dot(n, rel.p), margin, l);
    } else {
        // Flying debris has many neighbours and touches few of them: one look along the line between
        // the two is often enough. Two balls do not need it.
        if (!(c.flags & kTouching) && sb.c.type != ShapeType::Sphere) l.gap = apartAtLeast(sa.c, sb.c, rel);
        if (!(l.gap > margin)) collide(sa.c, sb.c, rel, margin, c.cache, l);
    }
    if (l.count == 0) {
        c.m.count = 0;
        c.flags &= ~uint32_t(kTouching);
        c.slack = maxf(still, 0.95f * (l.gap - margin));  // far enough apart to skip the test for a while
        return;
    }
    const Manifold old = c.m;
    const bool had = (c.flags & kTouching) != 0;
    convert(l, Frames{&sa, &sb, rel}, c.m);
    c.m.material = 0;
    if (had) inherit(c.m, &old, 1, 0.25f * maxf(S.inner, 0.04f));
    c.slack = still;
    c.flags |= kTouching;
}

void World::Data::collideAll() {
    const int n = int(awakeContacts.size());
    // Each piece of the list notes what is out of the ordinary, so that nobody has to look at all
    // contacts once more on one thread.
    constexpr int kGrain = 64;
    const int chunks = (n + kGrain - 1) / kGrain;
    if (int(contactChunks.size()) < chunks) contactChunks.resize(size_t(chunks));
    runner().chunks(n, kGrain, [&](int chunk, int b, int e, int) {
        ContactChunk& o = contactChunks[size_t(chunk)];
        o.gone.clear(); o.wake.clear(); o.live.clear();
        o.full = 0;
        for (int i = b; i < e; ++i) {
            const int ci = awakeContacts[size_t(i)];
            Contact& c = contacts[size_t(ci)];
            updateContact(c);
            if (c.flags & kGone) { o.gone.push_back(ci); continue; }
            o.full += (c.flags & kFull) != 0;
            if (c.flags & (kTouching | kPressed)) o.live.push_back(ci);
            if (!(c.flags & kTouching) || (c.flags & kSensor)) continue;
            const Body& A = bodies[size_t(c.bodyA)];
            const Body& B = bodies[size_t(c.bodyB)];
            if (A.type == BodyType::Dynamic && A.awake < 0) o.wake.push_back(c.bodyA);
            if (B.type == BodyType::Dynamic && B.awake < 0) o.wake.push_back(c.bodyB);
        }
    });
    list.clear();
    liveContacts.clear();
    int full = 0, gone = 0;
    for (int k = 0; k < chunks; ++k) {
        const ContactChunk& o = contactChunks[size_t(k)];
        full += o.full;
        gone += int(o.gone.size());
        list.insert(list.end(), o.wake.begin(), o.wake.end());
        liveContacts.insert(liveContacts.end(), o.live.begin(), o.live.end());
    }
    if (gone) {
        size_t keep = 0;
        for (int k = 0; k < chunks; ++k) {
            const ContactChunk& o = contactChunks[size_t(k)];
            size_t next = 0;
            for (int i = k * kGrain; i < std::min(n, (k + 1) * kGrain); ++i) {
                const int ci = awakeContacts[size_t(i)];
                if (next < o.gone.size() && o.gone[next] == ci) { ++next; destroyContact(ci, false); continue; }
                awakeContacts[keep++] = ci;
            }
        }
        awakeContacts.resize(keep);
    }
    // the dead ones are out of the list now
    freeContacts.insert(freeContacts.end(), deadContacts.begin(), deadContacts.end());
    deadContacts.clear();
    stats.fullCollisions = full;
    const size_t before = awakeContacts.size();
    for (int32_t b : list) wakeBody(b);  // appends the contacts of the woken island
    for (size_t i = before; i < awakeContacts.size(); ++i)
        if (contacts[size_t(awakeContacts[i])].flags & (kTouching | kPressed)) liveContacts.push_back(awakeContacts[i]);
    if (awakeContacts.size() > before) std::sort(liveContacts.begin(), liveContacts.end());  // the order of awakeContacts after tidy()
}

void World::Data::contactEvents() {
    touching = 0;
    const float hitSpeed = params->hitSpeed;
    for (int32_t ci : liveContacts) {
        Contact& c = contacts[size_t(ci)];
        bool pressed = false;
        float total = c.m.total;
        if (c.flags & kTouching) {
            if (c.flags & kSensor) pressed = true;
            else {
                ++touching;
                if (c.more >= 0) for (int i = 0; i < more[size_t(c.more)].count; ++i) total += more[size_t(c.more)].m[i].total;
                pressed = total > 0;
            }
        }
        if (pressed != ((c.flags & kPressed) != 0)) {
            c.flags ^= kPressed;
            if (c.flags & kSensor) {
                const bool aIs = shapes[size_t(c.shapeA)].sensor;
                sensorEvents.push_back({bodyId(aIs ? c.bodyA : c.bodyB), shapeId(aIs ? c.shapeA : c.shapeB), bodyId(aIs ? c.bodyB : c.bodyA), shapeId(aIs ? c.shapeB : c.shapeA), pressed});
            } else (pressed ? begins : ends).push_back({bodyId(c.bodyA), bodyId(c.bodyB), shapeId(c.shapeA), shapeId(c.shapeB)});
        }
        if (pressed && !(c.flags & kSensor) && c.approach > hitSpeed) {
            const Body& A = bodies[size_t(c.bodyA)];
            Vec3 at;
            float w = 0;
            for (int i = 0; i < c.m.count; ++i) { const float k = c.m.p[i].jn + 1e-9f; at += c.m.p[i].pA * k; w += k; }
            const Shape& sa = shapes[size_t(c.shapeA)];
            const Shape& sb = shapes[size_t(c.shapeB)];
            hits.push_back({bodyId(c.bodyA), bodyId(c.bodyB), shapeId(c.shapeA), shapeId(c.shapeB), toVec3(moved(A.x, mul(A.R, at * (1.0f / w)))), mul(A.R, c.m.n), c.approach, total,
                            sa.material, (c.flags & kFacets) && c.m.material ? uint8_t(c.m.material) : sb.material});
        }
        c.approach = 0;
    }
}

}  // namespace d3::phys::dim3
