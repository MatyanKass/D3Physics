// D3 Physics 3D rigid bodies: spheres, boxes, a ground plane; soft-step solver.
#include "d3/physics/d3/world.h"

#include <algorithm>

#include "d3/core/hash.h"

namespace d3::phys::dim3 {

namespace {
constexpr float kTwoPi = 6.28318530717958647692f;
inline float maxf(float a, float b) { return a > b ? a : b; }
inline float minf(float a, float b) { return a < b ? a : b; }
inline float clampf(float v, float lo, float hi) { return v < lo ? lo : (v > hi ? hi : v); }

struct Candidate { Vec3 point; float sep; };

// Keep at most 4 points that span the contact patch: the deepest, the farthest from it,
// and one on each side of that line.
int reduce(Candidate* c, int n, Vec3 normal) {
    if (n <= 4) return n;
    int i0 = 0;
    for (int i = 1; i < n; ++i) if (c[i].sep < c[i0].sep) i0 = i;
    int i1 = -1; float best = -1;
    for (int i = 0; i < n; ++i) { if (i == i0) continue; Vec3 d = c[i].point - c[i0].point; float l = dot(d, d); if (l > best) { best = l; i1 = i; } }
    Vec3 e = c[i1].point - c[i0].point;
    int i2 = -1, i3 = -1; float hi = 1e-12f, lo = -1e-12f;
    for (int i = 0; i < n; ++i) {
        if (i == i0 || i == i1) continue;
        float area = dot(cross(e, c[i].point - c[i0].point), normal);
        if (area > hi) { hi = area; i2 = i; }
        if (area < lo) { lo = area; i3 = i; }
    }
    Candidate out[4];
    int m = 0;
    out[m++] = c[i0]; out[m++] = c[i1];
    if (i2 >= 0) out[m++] = c[i2];
    if (i3 >= 0) out[m++] = c[i3];
    for (int i = 0; i < m; ++i) c[i] = out[i];
    return m;
}

struct Frame { Vec3 c, u[3]; Vec3 e; };
Frame frameOf(Vec3 p, Quat q, Vec3 half) { return {p, {rotate(q, {1, 0, 0}), rotate(q, {0, 1, 0}), rotate(q, {0, 0, 1})}, half}; }
}  // namespace

Vec3 World::applyInvI(const Body& b, Vec3 v) const {
    Vec3 l = invRotate(b.q, v);
    return rotate(b.q, Vec3{l.x * b.invI.x, l.y * b.invI.y, l.z * b.invI.z});
}

void World::bounds(Body& b) const {
    Vec3 ext{b.radius, b.radius, b.radius};
    if (b.shape == ShapeType::Box) {
        Frame f = frameOf(b.p, b.q, b.half);
        ext = {std::fabs(f.u[0].x) * b.half.x + std::fabs(f.u[1].x) * b.half.y + std::fabs(f.u[2].x) * b.half.z,
               std::fabs(f.u[0].y) * b.half.x + std::fabs(f.u[1].y) * b.half.y + std::fabs(f.u[2].y) * b.half.z,
               std::fabs(f.u[0].z) * b.half.x + std::fabs(f.u[1].z) * b.half.y + std::fabs(f.u[2].z) * b.half.z};
    }
    b.lo = b.p - ext; b.hi = b.p + ext;
}

int World::addSphere(const BodyDef& def, float radius) {
    Body b;
    b.type = def.type; b.shape = ShapeType::Sphere; b.p = def.position; b.q = normalize(def.rotation);
    b.radius = radius; b.friction = def.friction; b.restitution = def.restitution; b.gravityScale = def.gravityScale;
    if (def.type == BodyType::Dynamic) {
        b.v = def.linearVelocity; b.w = def.angularVelocity;
        b.mass = def.density * 4.18879020478639f * radius * radius * radius;
        b.invMass = 1.0f / b.mass;
        float i = 0.4f * b.mass * radius * radius;
        b.invI = {1.0f / i, 1.0f / i, 1.0f / i};
    }
    bounds(b);
    bodies_.push_back(b);
    return int(bodies_.size()) - 1;
}

int World::addBox(const BodyDef& def, Vec3 h) {
    Body b;
    b.type = def.type; b.shape = ShapeType::Box; b.p = def.position; b.q = normalize(def.rotation);
    b.half = h; b.friction = def.friction; b.restitution = def.restitution; b.gravityScale = def.gravityScale;
    if (def.type == BodyType::Dynamic) {
        b.v = def.linearVelocity; b.w = def.angularVelocity;
        b.mass = def.density * 8.0f * h.x * h.y * h.z;
        b.invMass = 1.0f / b.mass;
        float k = b.mass / 3.0f;
        b.invI = {1.0f / (k * (h.y * h.y + h.z * h.z)), 1.0f / (k * (h.x * h.x + h.z * h.z)), 1.0f / (k * (h.x * h.x + h.y * h.y))};
    }
    bounds(b);
    bodies_.push_back(b);
    return int(bodies_.size()) - 1;
}

void World::wake(int body) {
    Body& b = bodies_[size_t(body)];
    b.sleepTime = 0;
    if (b.awake) return;
    b.awake = true;
    b.invMass = b.savedInvMass; b.invI = b.savedInvI;
}
void World::sleepBody(Body& b) {
    if (!b.awake) return;
    b.awake = false;
    b.savedInvMass = b.invMass; b.savedInvI = b.invI;
    b.invMass = 0; b.invI = {0, 0, 0};
    b.v = {0, 0, 0}; b.w = {0, 0, 0};
}
int World::awakeCount() const {
    int n = 0;
    for (const Body& b : bodies_) n += (b.type == BodyType::Dynamic && b.awake);
    return n;
}

void World::applyImpulse(int body, Vec3 imp, Vec3 point) {
    wake(body);
    Body& b = bodies_[size_t(body)];
    b.v += imp * b.invMass;
    b.w += applyInvI(b, cross(point - b.p, imp));
}

// ---------------------------------------------------------------- collision

bool World::collideGround(const Body& a, Contact& c, float margin) const {
    const float h = params.groundHeight;
    c.normal = {0, -1, 0};  // from the body towards the ground
    c.count = 0;
    if (a.shape == ShapeType::Sphere) {
        float sep = a.p.y - h - a.radius;
        if (sep > margin) return false;
        c.count = 1;
        c.p[0].point = {a.p.x, h + 0.5f * sep, a.p.z};
        c.p[0].separation = sep;
        return true;
    }
    Frame f = frameOf(a.p, a.q, a.half);
    Candidate cand[8];
    int n = 0;
    for (int i = 0; i < 8; ++i) {
        Vec3 v = f.c + f.u[0] * ((i & 1) ? f.e.x : -f.e.x) + f.u[1] * ((i & 2) ? f.e.y : -f.e.y) + f.u[2] * ((i & 4) ? f.e.z : -f.e.z);
        float sep = v.y - h;
        if (sep <= margin) cand[n++] = {Vec3{v.x, h + 0.5f * sep, v.z}, sep};
    }
    n = reduce(cand, n, c.normal);
    for (int i = 0; i < n; ++i) { c.p[i].point = cand[i].point; c.p[i].separation = cand[i].sep; }
    c.count = n;
    return n > 0;
}

// Normal points from a to b.
bool World::collide(const Body& a, const Body& b, Contact& c, float margin) const {
    c.count = 0;
    if (a.shape == ShapeType::Sphere && b.shape == ShapeType::Sphere) {
        Vec3 d = b.p - a.p;
        float dist = length(d), sep = dist - a.radius - b.radius;
        if (sep > margin) return false;
        c.normal = dist > 1e-9f ? d * (1.0f / dist) : Vec3{0, 1, 0};
        c.count = 1;
        c.p[0].point = a.p + c.normal * (a.radius + 0.5f * sep);
        c.p[0].separation = sep;
        return true;
    }
    if (a.shape != b.shape) {
        const Body& s = a.shape == ShapeType::Sphere ? a : b;
        const Body& bx = a.shape == ShapeType::Sphere ? b : a;
        Vec3 d = invRotate(bx.q, s.p - bx.p);
        Vec3 cl{clampf(d.x, -bx.half.x, bx.half.x), clampf(d.y, -bx.half.y, bx.half.y), clampf(d.z, -bx.half.z, bx.half.z)};
        Vec3 nl;
        float sep;
        Vec3 diff = d - cl;
        float dist = length(diff);
        if (dist > 1e-7f) { nl = diff * (1.0f / dist); sep = dist - s.radius; }
        else {  // centre inside the box: leave through the nearest face
            float px = bx.half.x - std::fabs(d.x), py = bx.half.y - std::fabs(d.y), pz = bx.half.z - std::fabs(d.z);
            if (px <= py && px <= pz) { nl = {d.x < 0 ? -1.0f : 1.0f, 0, 0}; cl.x = nl.x * bx.half.x; sep = -px - s.radius; }
            else if (py <= pz) { nl = {0, d.y < 0 ? -1.0f : 1.0f, 0}; cl.y = nl.y * bx.half.y; sep = -py - s.radius; }
            else { nl = {0, 0, d.z < 0 ? -1.0f : 1.0f}; cl.z = nl.z * bx.half.z; sep = -pz - s.radius; }
        }
        if (sep > margin) return false;
        Vec3 nw = rotate(bx.q, nl);  // from the box to the sphere
        c.normal = a.shape == ShapeType::Sphere ? -nw : nw;
        c.count = 1;
        c.p[0].point = bx.p + rotate(bx.q, cl) + nw * (0.5f * sep);
        c.p[0].separation = sep;
        return true;
    }
    // box - box: separating axes, then clip the incident face against the reference face
    Frame A = frameOf(a.p, a.q, a.half), B = frameOf(b.p, b.q, b.half);
    Vec3 t = B.c - A.c;
    float bestFace = -1e30f, bestEdge = -1e30f;
    int faceId = -1, edgeId = -1;
    Vec3 faceN, edgeN;
    auto project = [](const Frame& f, Vec3 L) { return std::fabs(dot(f.u[0], L)) * f.e.x + std::fabs(dot(f.u[1], L)) * f.e.y + std::fabs(dot(f.u[2], L)) * f.e.z; };
    for (int i = 0; i < 6; ++i) {
        Vec3 L = i < 3 ? A.u[i] : B.u[i - 3];
        float dist = dot(t, L), s = std::fabs(dist) - project(A, L) - project(B, L);
        if (s > margin) return false;
        if (s > bestFace) { bestFace = s; faceId = i; faceN = dist < 0 ? -L : L; }
    }
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) {
            Vec3 L = cross(A.u[i], B.u[j]);
            float l = length(L);
            if (l < 1e-4f) continue;  // parallel edges: the face axes cover it
            L = L * (1.0f / l);
            float dist = dot(t, L), s = std::fabs(dist) - project(A, L) - project(B, L);
            if (s > margin) return false;
            if (s > bestEdge) { bestEdge = s; edgeId = i * 3 + j; edgeN = dist < 0 ? -L : L; }
        }
    if (edgeId >= 0 && bestEdge > bestFace + 0.002f) {  // an edge pair only when clearly better than any face
        int i = edgeId / 3, j = edgeId % 3;
        Vec3 n = edgeN, pa = A.c, pb = B.c;
        for (int k = 0; k < 3; ++k) {
            if (k != i) pa += A.u[k] * (dot(n, A.u[k]) > 0 ? get(A.e, k) : -get(A.e, k));
            if (k != j) pb -= B.u[k] * (dot(n, B.u[k]) > 0 ? get(B.e, k) : -get(B.e, k));
        }
        Vec3 d1 = A.u[i], d2 = B.u[j], r = pa - pb;
        float bb = dot(d1, d2), cc = dot(d1, r), ff = dot(d2, r), den = 1.0f - bb * bb;
        float s = den > 1e-6f ? (bb * ff - cc) / den : 0.0f, u = den > 1e-6f ? (ff - bb * cc) / den : 0.0f;
        c.normal = n;
        c.count = 1;
        c.p[0].point = ((pa + d1 * s) + (pb + d2 * u)) * 0.5f;
        c.p[0].separation = bestEdge;
        return true;
    }
    bool refIsA = faceId < 3;
    const Frame& R = refIsA ? A : B;
    const Frame& I = refIsA ? B : A;
    int ri = faceId % 3;
    Vec3 nref = refIsA ? faceN : -faceN;  // out of the reference box, towards the other
    Vec3 faceCenter = R.c + nref * get(R.e, ri);
    int ii = 0;
    float most = -1;
    for (int k = 0; k < 3; ++k) { float d = std::fabs(dot(I.u[k], nref)); if (d > most) { most = d; ii = k; } }
    Vec3 fn = I.u[ii] * (dot(I.u[ii], nref) > 0 ? -1.0f : 1.0f);
    int k1 = (ii + 1) % 3, k2 = (ii + 2) % 3;
    Vec3 ic = I.c + fn * get(I.e, ii), a1 = I.u[k1] * get(I.e, k1), a2 = I.u[k2] * get(I.e, k2);
    Vec3 poly[16] = {ic + a1 + a2, ic - a1 + a2, ic - a1 - a2, ic + a1 - a2}, tmp[16];
    int n = 4;
    for (int side = 0; side < 4 && n > 0; ++side) {  // the four side planes of the reference face
        int ax = side < 2 ? (ri + 1) % 3 : (ri + 2) % 3;
        Vec3 pn = R.u[ax] * ((side & 1) ? -1.0f : 1.0f);
        float limit = get(R.e, ax);
        int m = 0;
        for (int v = 0; v < n; ++v) {
            Vec3 p0 = poly[v], p1 = poly[(v + 1) % n];
            float d0 = dot(p0 - R.c, pn) - limit, d1 = dot(p1 - R.c, pn) - limit;
            if (d0 <= 0) tmp[m++] = p0;
            if ((d0 < 0) != (d1 < 0) && d0 != d1) tmp[m++] = p0 + (p1 - p0) * (d0 / (d0 - d1));
        }
        n = m > 16 ? 16 : m;
        for (int v = 0; v < n; ++v) poly[v] = tmp[v];
    }
    Candidate cand[16];
    int m = 0;
    for (int v = 0; v < n; ++v) {
        float sep = dot(poly[v] - faceCenter, nref);
        if (sep <= margin) cand[m++] = {poly[v] - nref * (0.5f * sep), sep};
    }
    m = reduce(cand, m, nref);
    c.normal = faceN;
    for (int v = 0; v < m; ++v) { c.p[v].point = cand[v].point; c.p[v].separation = cand[v].sep; }
    c.count = m;
    return m > 0;
}

void World::findContacts(float dt) {
    const float margin = params.speculativeDistance;
    order_.resize(bodies_.size());
    for (size_t i = 0; i < bodies_.size(); ++i) {
        Body& b = bodies_[i];
        bounds(b);
        order_[i] = int(i);
        // look-ahead: a body that crosses a large share of its own size in one step sees further
        b.lookAhead = 0;
        if (params.continuous && b.type == BodyType::Dynamic && b.awake) {
            float travel = length(b.v) * dt;
            float size = b.shape == ShapeType::Sphere ? 2.0f * b.radius : 2.0f * minf(b.half.x, minf(b.half.y, b.half.z));
            if (travel > params.fastFraction * size) b.lookAhead = travel;
        }
    }
    std::sort(order_.begin(), order_.end(), [&](int x, int y) {
        float ax = bodies_[size_t(x)].lo.x, bx = bodies_[size_t(y)].lo.x;
        return ax < bx || (ax == bx && x < y);
    });
    scratch_.clear();
    for (size_t i = 0; i < order_.size(); ++i) {
        const Body& a = bodies_[size_t(order_[i])];
        for (size_t j = i + 1; j < order_.size(); ++j) {
            const Body& b = bodies_[size_t(order_[j])];
            if (b.lo.x - b.lookAhead > a.hi.x + margin + a.lookAhead) break;
            const float m = margin + a.lookAhead + b.lookAhead;
            if (b.lo.x > a.hi.x + m) continue;
            if (b.lo.y > a.hi.y + m || a.lo.y > b.hi.y + m || b.lo.z > a.hi.z + m || a.lo.z > b.hi.z + m) continue;
            if (a.type != BodyType::Dynamic && b.type != BodyType::Dynamic) continue;
            int ia = order_[i], ib = order_[j];
            if (ia > ib) std::swap(ia, ib);
            Contact c;
            c.key = (uint64_t(uint32_t(ia + 1)) << 32) | uint32_t(ib + 1);
            c.a = ia; c.b = ib;
            scratch_.push_back(c);
        }
    }
    if (params.groundPlane)
        for (size_t i = 0; i < bodies_.size(); ++i) {
            if (bodies_[i].type != BodyType::Dynamic || bodies_[i].lo.y > params.groundHeight + margin + bodies_[i].lookAhead) continue;
            Contact c;
            c.key = uint64_t(uint32_t(i + 1));  // high half 0: sorts before every body pair
            c.a = int(i); c.b = -1;
            scratch_.push_back(c);
        }
    std::sort(scratch_.begin(), scratch_.end(), [](const Contact& x, const Contact& y) { return x.key < y.key; });
    size_t old = 0, out = 0;
    for (size_t i = 0; i < scratch_.size(); ++i) {
        Contact c = scratch_[i];
        const Body& a = bodies_[size_t(c.a)];
        while (old < contacts_.size() && contacts_[old].key < c.key) ++old;
        const bool had = old < contacts_.size() && contacts_[old].key == c.key;
        const bool stillA = a.type != BodyType::Dynamic || !a.awake;
        const bool stillB = c.b < 0 || bodies_[size_t(c.b)].type != BodyType::Dynamic || !bodies_[size_t(c.b)].awake;
        // nothing moved: keep the contact exactly as it was when the bodies fell asleep
        if (had && stillA && stillB) { scratch_[out] = contacts_[old]; scratch_[out++].active = false; continue; }
        const float m = margin + a.lookAhead + (c.b < 0 ? 0.0f : bodies_[size_t(c.b)].lookAhead);
        bool hit = c.b < 0 ? collideGround(a, c, m) : collide(a, bodies_[size_t(c.b)], c, m);
        if (!hit) continue;
        c.friction = std::sqrt(a.friction * (c.b < 0 ? params.groundFriction : bodies_[size_t(c.b)].friction));
        c.restitution = maxf(a.restitution, c.b < 0 ? params.groundRestitution : bodies_[size_t(c.b)].restitution);
        if (had) {
            c.touching = contacts_[old].touching;
            // carry impulses to the nearest old point (within 3 cm, measured on body a)
            const Contact& prev = contacts_[old];
            for (int k = 0; k < c.count; ++k) {
                Vec3 local = invRotate(a.q, c.p[k].point - a.p);
                float best = 0.03f * 0.03f;
                for (int m = 0; m < prev.count; ++m) {
                    Vec3 d = prev.p[m].localA - local;
                    float l = dot(d, d);
                    if (l < best) { best = l; c.p[k].jn = prev.p[m].jn; c.p[k].jt1 = 0; c.p[k].jt2 = 0; }
                }
            }
        }
        scratch_[out++] = c;
    }
    scratch_.resize(out);
    contacts_.swap(scratch_);
    // A sleeping body touched by an awake one wakes up; repeated so a whole resting pile reacts in this step.
    if (params.enableSleep) {
        bool again = true;
        while (again) {
            again = false;
            for (Contact& c : contacts_) {
                if (c.b < 0) continue;
                Body& A = bodies_[size_t(c.a)];
                Body& B = bodies_[size_t(c.b)];
                if (A.type != BodyType::Dynamic || B.type != BodyType::Dynamic || A.awake == B.awake) continue;
                bool near = c.touching;
                for (int k = 0; k < c.count && !near; ++k) near = c.p[k].separation <= 2.0f * params.linearSlop;
                if (!near) continue;
                wake(A.awake ? c.b : c.a);
                again = true;
            }
            if (again)
                for (const Joint& j : joints_)
                    if (j.alive && j.b >= 0 && bodies_[size_t(j.a)].awake != bodies_[size_t(j.b)].awake) { wake(j.a); wake(j.b); }
        }
        for (Contact& c : contacts_) {
            const bool stillA = bodies_[size_t(c.a)].invMass == 0;
            const bool stillB = c.b < 0 || bodies_[size_t(c.b)].invMass == 0;
            c.active = !(stillA && stillB);
        }
    }
}

// ---------------------------------------------------------------- solver

void World::solve(float invH, bool useBias, Soft soft, Soft staticSoft) {
    static Body ground;  // immovable stand-in for the plane: zero inverse mass, identity transform
    for (Contact& c : contacts_) {
        if (!c.active) continue;
        Body& A = bodies_[size_t(c.a)];
        Body& B = c.b < 0 ? ground : bodies_[size_t(c.b)];
        Soft s = (A.invMass == 0 || B.invMass == 0) ? staticSoft : soft;
        Vec3 n = c.normal;
        auto apply = [&](const Point& p, Vec3 P) {
            A.v -= P * A.invMass; A.w -= applyInvI(A, cross(p.rA, P));
            if (B.invMass > 0) { B.v += P * B.invMass; B.w += applyInvI(B, cross(p.rB, P)); }
        };
        for (int k = 0; k < c.count; ++k) {
            Point& p = c.p[k];
            Vec3 d = (B.p + rotate(B.q, p.localB)) - (A.p + rotate(A.q, p.localA));
            float sep = dot(d, n) + p.separation, bias = 0, ms = 1, is = 0;
            if (sep > 0) bias = sep * invH;
            else if (useBias) { bias = maxf(s.biasRate * minf(sep + params.linearSlop, 0.0f), -params.contactPushout); ms = s.massScale; is = s.impulseScale; }
            Vec3 dv = (B.v + cross(B.w, p.rB)) - (A.v + cross(A.w, p.rA));
            float imp = -p.mn * ms * (dot(dv, n) + bias) - is * p.jn;
            float acc = maxf(p.jn + imp, 0.0f);
            imp = acc - p.jn;
            p.jn = acc;
            p.maxN = maxf(p.maxN, acc);
            apply(p, n * imp);
        }
        for (int k = 0; k < c.count; ++k) {  // friction: a square pyramid, each tangent limited by mu * normal
            Point& p = c.p[k];
            float lim = c.friction * p.jn;
            for (int axis = 0; axis < 2; ++axis) {
                Vec3 t = axis == 0 ? c.t1 : c.t2;
                float& j = axis == 0 ? p.jt1 : p.jt2;
                Vec3 dv = (B.v + cross(B.w, p.rB)) - (A.v + cross(A.w, p.rA));
                float imp = -(axis == 0 ? p.mt1 : p.mt2) * dot(dv, t);
                float acc = clampf(j + imp, -lim, lim);
                imp = acc - j;
                j = acc;
                apply(p, t * imp);
            }
        }
    }
}

void World::step(float dt) {
    if (!(dt > 0)) return;
    static Body ground;
    findContacts(dt);
    for (Contact& c : contacts_) {
        if (!c.active) continue;
        const Body& A = bodies_[size_t(c.a)];
        const Body& B = c.b < 0 ? ground : bodies_[size_t(c.b)];
        Vec3 n = c.normal;
        c.t1 = normalize(std::fabs(n.x) < 0.9f ? cross(n, Vec3{1, 0, 0}) : cross(n, Vec3{0, 1, 0}));
        c.t2 = cross(n, c.t1);
        for (int k = 0; k < c.count; ++k) {
            Point& p = c.p[k];
            p.rA = p.point - A.p; p.rB = p.point - B.p;
            p.localA = invRotate(A.q, p.rA); p.localB = invRotate(B.q, p.rB);
            auto mass = [&](Vec3 d) {
                float k2 = A.invMass + B.invMass + dot(d, cross(applyInvI(A, cross(p.rA, d)), p.rA));
                if (B.invMass > 0) k2 += dot(d, cross(applyInvI(B, cross(p.rB, d)), p.rB));
                return k2 > 0 ? 1.0f / k2 : 0.0f;
            };
            p.mn = mass(n); p.mt1 = mass(c.t1); p.mt2 = mass(c.t2);
            p.relVel = dot(n, (B.v + cross(B.w, p.rB)) - (A.v + cross(A.w, p.rA)));
            p.maxN = 0;
        }
    }
    int n = std::max(params.substeps, 1);
    float h = dt / float(n), invH = 1.0f / h;
    float hertz = minf(params.contactHertz, 0.25f * invH);
    auto makeSoft = [&](float hz) {
        float omega = kTwoPi * hz, a1 = 2.0f * params.contactDampingRatio + h * omega, a2 = h * omega * a1, a3 = 1.0f / (1.0f + a2);
        return Soft{omega / a1, a2 * a3, a3};
    };
    Soft soft = makeSoft(hertz), staticSoft = makeSoft(2.0f * hertz);
    Soft jointSoft;
    {
        float hz = minf(params.jointHertz, 0.25f * invH);
        float omega = kTwoPi * hz, a1 = 2.0f * params.jointDampingRatio + h * omega, a2 = h * omega * a1, a3 = 1.0f / (1.0f + a2);
        jointSoft = Soft{omega / a1, a2 * a3, a3};
    }
    for (int sub = 0; sub < n; ++sub) {
        for (Body& b : bodies_) {
            if (b.type != BodyType::Dynamic || !b.awake) continue;
            b.v += params.gravity * (h * b.gravityScale);
            if (params.gyroscopic && !(b.invI.x == b.invI.y && b.invI.y == b.invI.z)) {
                // implicit gyroscopic step in the body frame (one Newton iteration): stable for any spin
                Vec3 wb = invRotate(b.q, b.w);
                Vec3 I{1.0f / b.invI.x, 1.0f / b.invI.y, 1.0f / b.invI.z};
                Vec3 Iw{I.x * wb.x, I.y * wb.y, I.z * wb.z};
                Vec3 f = cross(wb, Iw) * h;
                // J = I + h * (skew(wb) * I - skew(Iw))
                float m[3][3] = {{I.x, h * (-wb.z * I.y + Iw.z), h * (wb.y * I.z - Iw.y)},
                                 {h * (wb.z * I.x - Iw.z), I.y, h * (-wb.x * I.z + Iw.x)},
                                 {h * (-wb.y * I.x + Iw.y), h * (wb.x * I.y - Iw.x), I.z}};
                Vec3 c0{m[0][0], m[1][0], m[2][0]}, c1{m[0][1], m[1][1], m[2][1]}, c2{m[0][2], m[1][2], m[2][2]};
                float det3 = dot(c0, cross(c1, c2));
                if (det3 != 0) {
                    float inv = 1.0f / det3;
                    Vec3 d{dot(f, cross(c1, c2)) * inv, dot(c0, cross(f, c2)) * inv, dot(c0, cross(c1, f)) * inv};
                    b.w = rotate(b.q, wb - d);
                }
            }
        }
        solveJoints(invH, true, jointSoft, true);
        for (Contact& c : contacts_) {  // warm start
            if (!c.active) continue;
            Body& A = bodies_[size_t(c.a)];
            Body& B = c.b < 0 ? ground : bodies_[size_t(c.b)];
            for (int k = 0; k < c.count; ++k) {
                const Point& p = c.p[k];
                Vec3 P = c.normal * p.jn + c.t1 * p.jt1 + c.t2 * p.jt2;
                A.v -= P * A.invMass; A.w -= applyInvI(A, cross(p.rA, P));
                if (B.invMass > 0) { B.v += P * B.invMass; B.w += applyInvI(B, cross(p.rB, P)); }
            }
        }
        solve(invH, true, soft, staticSoft);
        for (Body& b : bodies_) {
            if (b.type != BodyType::Dynamic || !b.awake) continue;
            b.p += b.v * h;
            b.q = integrate(b.q, b.w * h);
        }
        solveJoints(invH, false, jointSoft, false);
        solve(invH, false, soft, staticSoft);
    }
    touching_ = 0;
    for (Contact& c : contacts_) {  // restitution
        if (!c.active) { touching_ += c.touching; continue; }
        Body& A = bodies_[size_t(c.a)];
        Body& B = c.b < 0 ? ground : bodies_[size_t(c.b)];
        bool touch = false;
        for (int k = 0; k < c.count; ++k) {
            Point& p = c.p[k];
            touch = touch || p.maxN > 0;
            if (c.restitution == 0 || p.relVel > -params.restitutionThreshold || p.maxN == 0) continue;
            Vec3 dv = (B.v + cross(B.w, p.rB)) - (A.v + cross(A.w, p.rA));
            float imp = -p.mn * (dot(dv, c.normal) + c.restitution * p.relVel);
            float acc = maxf(p.jn + imp, 0.0f);
            imp = acc - p.jn;
            p.jn = acc;
            Vec3 P = c.normal * imp;
            A.v -= P * A.invMass; A.w -= applyInvI(A, cross(p.rA, P));
            if (B.invMass > 0) { B.v += P * B.invMass; B.w += applyInvI(B, cross(p.rB, P)); }
        }
        c.touching = touch;
        touching_ += touch;
    }
    if (params.enableSleep) updateSleep(dt);
    time_ += dt;
}

// ---------------------------------------------------------------- sleeping

void World::updateSleep(float dt) {
    parent_.resize(bodies_.size());
    for (size_t i = 0; i < bodies_.size(); ++i) parent_[i] = int(i);
    auto find = [&](int x) { while (parent_[size_t(x)] != x) { parent_[size_t(x)] = parent_[size_t(parent_[size_t(x)])]; x = parent_[size_t(x)]; } return x; };
    auto unite = [&](int x, int y) { x = find(x); y = find(y); if (x != y) parent_[size_t(x > y ? x : y)] = x < y ? x : y; };
    auto dynamic = [&](int i) { return i >= 0 && bodies_[size_t(i)].type == BodyType::Dynamic; };
    for (const Contact& c : contacts_)
        if (c.touching && dynamic(c.a) && dynamic(c.b)) unite(c.a, c.b);
    for (const Joint& j : joints_)
        if (j.alive && dynamic(j.a) && dynamic(j.b)) unite(j.a, j.b);
    const float lin2 = params.sleepLinear * params.sleepLinear, ang2 = params.sleepAngular * params.sleepAngular;
    for (Body& b : bodies_) {
        if (b.type != BodyType::Dynamic || !b.awake) continue;
        if (dot(b.v, b.v) < lin2 && dot(b.w, b.w) < ang2) b.sleepTime += dt; else b.sleepTime = 0;
    }
    // the island's clock is the smallest clock in it (kept in the root's lo.x slot would be hacky: use a pass)
    std::vector<float>& least = sleepScratch_;
    least.assign(bodies_.size(), 1e30f);
    for (size_t i = 0; i < bodies_.size(); ++i) {
        const Body& b = bodies_[i];
        if (b.type != BodyType::Dynamic) continue;
        int r = find(int(i));
        float t = b.awake ? b.sleepTime : 1e30f;
        if (t < least[size_t(r)]) least[size_t(r)] = t;
    }
    for (size_t i = 0; i < bodies_.size(); ++i) {
        Body& b = bodies_[i];
        if (b.type != BodyType::Dynamic || !b.awake) continue;
        if (least[size_t(find(int(i)))] >= params.timeToSleep) sleepBody(b);
    }
}

// ---------------------------------------------------------------- joints

int World::addJoint(const Joint& j) {
    for (size_t i = 0; i < joints_.size(); ++i)
        if (!joints_[i].alive) { joints_[i] = j; return int(i); }
    joints_.push_back(j);
    return int(joints_.size()) - 1;
}
int World::createBallJoint(int a, int b, Vec3 anchor) {
    if (a < 0 || a >= bodyCount() || b >= bodyCount() || a == b) return -1;
    wake(a); if (b >= 0) wake(b);
    Joint j; j.alive = true; j.type = 0; j.a = a; j.b = b;
    const Body& A = bodies_[size_t(a)];
    j.localA = invRotate(A.q, anchor - A.p);
    j.localB = b < 0 ? anchor : invRotate(bodies_[size_t(b)].q, anchor - bodies_[size_t(b)].p);
    Quat qb = b < 0 ? Quat{} : bodies_[size_t(b)].q;
    j.rel0 = Quat{-A.q.x, -A.q.y, -A.q.z, A.q.w} * qb;
    return addJoint(j);
}
int World::createHingeJoint(int a, int b, Vec3 anchor, Vec3 axis) {
    int id = createBallJoint(a, b, anchor);
    if (id < 0) return id;
    Joint& j = joints_[size_t(id)];
    j.type = 1;
    Vec3 n = normalize(axis);
    j.axisA = invRotate(bodies_[size_t(a)].q, n);
    j.axisB = b < 0 ? n : invRotate(bodies_[size_t(b)].q, n);
    return id;
}
int World::createWeldJoint(int a, int b, Vec3 anchor) {
    int id = createBallJoint(a, b, anchor);
    if (id >= 0) joints_[size_t(id)].type = 2;
    return id;
}
int World::createDistanceJoint(int a, int b, Vec3 pa, Vec3 pb, float len, bool rope) {
    if (a < 0 || a >= bodyCount() || b >= bodyCount() || a == b) return -1;
    wake(a); if (b >= 0) wake(b);
    Joint j; j.alive = true; j.type = 3; j.a = a; j.b = b; j.rope = rope;
    const Body& A = bodies_[size_t(a)];
    j.localA = invRotate(A.q, pa - A.p);
    j.localB = b < 0 ? pb : invRotate(bodies_[size_t(b)].q, pb - bodies_[size_t(b)].p);
    j.length = len < 0 ? length(pb - pa) : len;
    return addJoint(j);
}
void World::destroyJoint(int joint) {
    if (joint < 0 || joint >= jointCount() || !joints_[size_t(joint)].alive) return;
    wake(joints_[size_t(joint)].a);
    if (joints_[size_t(joint)].b >= 0) wake(joints_[size_t(joint)].b);
    joints_[size_t(joint)] = Joint{};
}
Vec3 World::jointAnchorA(int joint) const {
    const Joint& j = joints_[size_t(joint)];
    const Body& A = bodies_[size_t(j.a)];
    return A.p + rotate(A.q, j.localA);
}
Vec3 World::jointAnchorB(int joint) const {
    const Joint& j = joints_[size_t(joint)];
    if (j.b < 0) return j.localB;
    const Body& B = bodies_[size_t(j.b)];
    return B.p + rotate(B.q, j.localB);
}

void World::solveJoints(float invH, bool useBias, Soft soft, bool warm) {
    static Body ground;
    static const Vec3 kAxes[3] = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
    for (Joint& j : joints_) {
        if (!j.alive) continue;
        Body& A = bodies_[size_t(j.a)];
        Body& B = j.b < 0 ? ground : bodies_[size_t(j.b)];
        if (A.invMass == 0 && B.invMass == 0) continue;
        Vec3 rA = rotate(A.q, j.localA), rB = rotate(B.q, j.localB);
        auto linear = [&](Vec3 P) {
            A.v -= P * A.invMass; A.w -= applyInvI(A, cross(rA, P));
            if (B.invMass > 0) { B.v += P * B.invMass; B.w += applyInvI(B, cross(rB, P)); }
        };
        auto angular = [&](Vec3 L) {
            A.w -= applyInvI(A, L);
            if (B.invMass > 0) B.w += applyInvI(B, L);
        };
        auto linMass = [&](Vec3 d) {  // effective mass along one direction (distance joint)
            float k = A.invMass + B.invMass + dot(d, cross(applyInvI(A, cross(rA, d)), rA));
            if (B.invMass > 0) k += dot(d, cross(applyInvI(B, cross(rB, d)), rB));
            return k > 0 ? 1.0f / k : 0.0f;
        };
        auto angMass = [&](Vec3 d) {
            float k = dot(d, applyInvI(A, d));
            if (B.invMass > 0) k += dot(d, applyInvI(B, d));
            return k > 0 ? 1.0f / k : 0.0f;
        };
        const float ms = useBias ? soft.massScale : 1.0f, is = useBias ? soft.impulseScale : 0.0f;
        Vec3 sepv = (B.p + rB) - (A.p + rA);
        if (j.type == 3) {
            float len = length(sepv);
            Vec3 n = len > 1e-9f ? sepv * (1.0f / len) : Vec3{0, 1, 0};
            if (warm) linear(n * j.lin[0]);
            float C = len - j.length;
            float bias = 0, m = 1, i2 = 0;
            if (j.rope && C < 0) bias = C * invH;  // slack: may close the gap within this sub-step, no more
            else if (useBias) { bias = soft.biasRate * C; m = ms; i2 = is; }
            Vec3 dv = (B.v + cross(B.w, rB)) - (A.v + cross(A.w, rA));
            float imp = -linMass(n) * m * (dot(dv, n) + bias) - i2 * j.lin[0];
            float acc = j.lin[0] + imp;
            if (j.rope && acc > 0) acc = 0;  // a rope only pulls
            imp = acc - j.lin[0];
            j.lin[0] = acc;
            linear(n * imp);
            continue;
        }
        // angular rows first, the point last: the point is what must not drift
        Vec3 ax[3]; float err[3] = {0, 0, 0}; int rows = 0;
        if (j.type == 1) {
            Vec3 a = rotate(A.q, j.axisA), b = rotate(B.q, j.axisB);
            Vec3 u1 = normalize(std::fabs(a.x) < 0.9f ? cross(a, Vec3{1, 0, 0}) : cross(a, Vec3{0, 1, 0}));
            Vec3 u2 = cross(a, u1);
            Vec3 e = cross(a, b);
            ax[0] = u1; ax[1] = u2; err[0] = dot(e, u1); err[1] = dot(e, u2); rows = 2;
        } else if (j.type == 2) {
            Quat qe = (B.q * Quat{-j.rel0.x, -j.rel0.y, -j.rel0.z, j.rel0.w}) * Quat{-A.q.x, -A.q.y, -A.q.z, A.q.w};
            float s = qe.w < 0 ? -2.0f : 2.0f;
            for (int i = 0; i < 3; ++i) ax[i] = kAxes[i];
            err[0] = s * qe.x; err[1] = s * qe.y; err[2] = s * qe.z; rows = 3;
        }
        if (warm) {
            Vec3 L;
            for (int i = 0; i < rows; ++i) L += ax[i] * j.ang[i];
            if (rows) angular(L);
            linear(Vec3{j.lin[0], j.lin[1], j.lin[2]});
        }
        for (int i = 0; i < rows; ++i) {
            float cdot = dot(B.w - A.w, ax[i]);
            float imp = -angMass(ax[i]) * ms * (cdot + (useBias ? soft.biasRate * err[i] : 0.0f)) - is * j.ang[i];
            j.ang[i] += imp;
            angular(ax[i] * imp);
        }
        {
            // the point as one 3x3 block: rotation couples the axes strongly when the anchor is far
            // from the centre (a bob hanging 2 m from its joint), and three separate rows converge slowly
            Vec3 col[3];
            for (int i = 0; i < 3; ++i) {
                Vec3 e = kAxes[i];
                col[i] = e * (A.invMass + B.invMass) + cross(applyInvI(A, cross(rA, e)), rA);
                if (B.invMass > 0) col[i] += cross(applyInvI(B, cross(rB, e)), rB);
            }
            Vec3 dv = (B.v + cross(B.w, rB)) - (A.v + cross(A.w, rA));
            Vec3 acc{j.lin[0], j.lin[1], j.lin[2]};
            Vec3 rhs = (dv + (useBias ? sepv * soft.biasRate : Vec3{})) * ms;
            float det3 = dot(col[0], cross(col[1], col[2]));
            if (det3 != 0) {
                float inv = 1.0f / det3;
                Vec3 x{dot(rhs, cross(col[1], col[2])) * inv, dot(col[0], cross(rhs, col[2])) * inv, dot(col[0], cross(col[1], rhs)) * inv};
                Vec3 imp = -x - acc * is;
                j.lin[0] += imp.x; j.lin[1] += imp.y; j.lin[2] += imp.z;
                linear(imp);
            }
        }
    }
}

// ---------------------------------------------------------------- queries, read-outs

RayHit World::raycast(Vec3 o, Vec3 d) const {
    RayHit best;
    if (params.groundPlane && d.y < 0 && o.y > params.groundHeight) {
        float t = (params.groundHeight - o.y) / d.y;
        if (t < best.fraction) { best.hit = true; best.fraction = t; best.body = -1; best.point = o + d * t; best.normal = {0, 1, 0}; }
    }
    for (size_t i = 0; i < bodies_.size(); ++i) {
        const Body& b = bodies_[i];
        if (b.shape == ShapeType::Sphere) {
            Vec3 m = o - b.p;
            float a = dot(d, d), bb = dot(m, d), c = dot(m, m) - b.radius * b.radius;
            if (a == 0 || c < 0) continue;
            float disc = bb * bb - a * c;
            if (disc < 0) continue;
            float t = (-bb - std::sqrt(disc)) / a;
            if (t < 0 || t >= best.fraction) continue;
            best.hit = true; best.fraction = t; best.body = int(i); best.point = o + d * t; best.normal = normalize(best.point - b.p);
        } else {
            Vec3 lo = invRotate(b.q, o - b.p), ld = invRotate(b.q, d);
            float t0 = 0, t1 = best.fraction;
            int axis = -1;
            float sign = 0;
            bool miss = false;
            for (int k = 0; k < 3 && !miss; ++k) {
                float ok = get(lo, k), dk = get(ld, k), e = get(b.half, k);
                if (dk == 0) { if (std::fabs(ok) > e) miss = true; continue; }
                float ta = (-e - ok) / dk, tb = (e - ok) / dk, s = -1;
                if (ta > tb) { std::swap(ta, tb); s = 1; }
                if (ta > t0) { t0 = ta; axis = k; sign = s; }
                if (tb < t1) t1 = tb;
                if (t0 > t1) miss = true;
            }
            if (miss || axis < 0) continue;
            Vec3 nl{axis == 0 ? sign : 0.0f, axis == 1 ? sign : 0.0f, axis == 2 ? sign : 0.0f};
            best.hit = true; best.fraction = t0; best.body = int(i); best.point = o + d * t0; best.normal = rotate(b.q, nl);
        }
    }
    return best;
}

int World::contactPoints(int a, int b) const {
    if (a > b && b >= 0) std::swap(a, b);
    for (const Contact& c : contacts_)
        if ((c.a == a && c.b == b) || (b < 0 && c.a == a && c.b < 0)) return c.count;
    return 0;
}

float World::kineticEnergy() const {
    double e = 0;
    for (const Body& b : bodies_) {
        if (b.type != BodyType::Dynamic || !b.awake) continue;
        Vec3 wl = invRotate(b.q, b.w);
        e += 0.5 * double(b.mass) * double(dot(b.v, b.v)) + 0.5 * (double(wl.x * wl.x / b.invI.x) + double(wl.y * wl.y / b.invI.y) + double(wl.z * wl.z / b.invI.z));
    }
    return float(e);
}
float World::potentialEnergy() const {
    double e = 0;
    for (const Body& b : bodies_)
        if (b.type == BodyType::Dynamic) e -= double(b.mass) * double(b.gravityScale) * double(dot(params.gravity, b.p));
    return float(e);
}
Vec3 World::linearMomentum() const {
    Vec3 p;
    for (const Body& b : bodies_)
        if (b.type == BodyType::Dynamic) p += b.v * b.mass;
    return p;
}
Vec3 World::angularMomentum() const {
    Vec3 l;
    for (const Body& b : bodies_) {
        if (b.type != BodyType::Dynamic || !b.awake) continue;
        Vec3 wl = invRotate(b.q, b.w);
        l += rotate(b.q, Vec3{wl.x / b.invI.x, wl.y / b.invI.y, wl.z / b.invI.z}) + cross(b.p, b.v) * b.mass;
    }
    return l;
}
uint64_t World::stateHash() const {
    StateHash h;
    for (const Body& b : bodies_) {
        h.f32(b.p.x); h.f32(b.p.y); h.f32(b.p.z); h.f32(b.q.x); h.f32(b.q.y); h.f32(b.q.z); h.f32(b.q.w);
        h.f32(b.v.x); h.f32(b.v.y); h.f32(b.v.z); h.f32(b.w.x); h.f32(b.w.y); h.f32(b.w.z);
        h.u8(b.awake ? 1 : 0);
    }
    for (const Joint& j : joints_) { h.u8(j.alive ? 1 : 0); for (int i = 0; i < 3; ++i) { h.f32(j.lin[i]); h.f32(j.ang[i]); } }
    for (const Contact& c : contacts_) { h.u64(c.key); for (int k = 0; k < c.count; ++k) h.f32(c.p[k].jn); }
    h.f32(time_);
    return h.value();
}
void World::registerProperties(PropertyRegistry& reg, const std::string& prefix) {
    using O = PropOrigin;
    reg.addFloat(prefix + "gravity/x", &params.gravity.x, "m/s^2", -1000, 1000, "Gravity along X");
    reg.addFloat(prefix + "gravity/y", &params.gravity.y, "m/s^2", -1000, 1000, "Gravity along Y (Earth: -9.81)", O::Measured);
    reg.addFloat(prefix + "gravity/z", &params.gravity.z, "m/s^2", -1000, 1000, "Gravity along Z");
    reg.addFloat(prefix + "contactHertz", &params.contactHertz, "Hz", 1, 240, "Stiffness of the contact spring", O::Tuned);
    reg.addFloat(prefix + "contactDampingRatio", &params.contactDampingRatio, "1", 0.1, 100, "Damping of the contact spring", O::Tuned);
    reg.addFloat(prefix + "linearSlop", &params.linearSlop, "m", 0, 0.1, "Overlap left in place so resting contacts stay alive", O::Tuned);
    reg.addFloat(prefix + "groundHeight", &params.groundHeight, "m", -1e6, 1e6, "Height of the ground plane");
    reg.addFloat(prefix + "timeToSleep", &params.timeToSleep, "s", 0, 60, "Stillness before an island falls asleep", O::Tuned);
    reg.addFloat(prefix + "jointHertz", &params.jointHertz, "Hz", 1, 240, "Stiffness of joints", O::Tuned);
    reg.addReadOnly(prefix + "stats/awake", PropType::Int, "1", "Awake dynamic bodies", [this] { return double(awakeCount()); });
    reg.addReadOnly(prefix + "stats/bodies", PropType::Int, "1", "Bodies", [this] { return double(bodies_.size()); });
    reg.addReadOnly(prefix + "stats/contacts", PropType::Int, "1", "Touching pairs after the last step", [this] { return double(touching_); });
    reg.addReadOnly(prefix + "stats/kineticEnergy", PropType::Float, "J", "Kinetic energy", [this] { return double(kineticEnergy()); });
}

}  // namespace d3::phys::dim3
