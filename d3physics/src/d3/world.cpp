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

void World::applyImpulse(int body, Vec3 imp, Vec3 point) {
    Body& b = bodies_[size_t(body)];
    b.v += imp * b.invMass;
    b.w += applyInvI(b, cross(point - b.p, imp));
}

// ---------------------------------------------------------------- collision

bool World::collideGround(const Body& a, Contact& c) const {
    const float margin = params.speculativeDistance, h = params.groundHeight;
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
bool World::collide(const Body& a, const Body& b, Contact& c) const {
    const float margin = params.speculativeDistance;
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

void World::findContacts() {
    const float margin = params.speculativeDistance;
    order_.resize(bodies_.size());
    for (size_t i = 0; i < bodies_.size(); ++i) { bounds(bodies_[i]); order_[i] = int(i); }
    std::sort(order_.begin(), order_.end(), [&](int x, int y) {
        float ax = bodies_[size_t(x)].lo.x, bx = bodies_[size_t(y)].lo.x;
        return ax < bx || (ax == bx && x < y);
    });
    scratch_.clear();
    for (size_t i = 0; i < order_.size(); ++i) {
        const Body& a = bodies_[size_t(order_[i])];
        for (size_t j = i + 1; j < order_.size(); ++j) {
            const Body& b = bodies_[size_t(order_[j])];
            if (b.lo.x > a.hi.x + margin) break;
            if (b.lo.y > a.hi.y + margin || a.lo.y > b.hi.y + margin || b.lo.z > a.hi.z + margin || a.lo.z > b.hi.z + margin) continue;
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
            if (bodies_[i].type != BodyType::Dynamic || bodies_[i].lo.y > params.groundHeight + margin) continue;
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
        bool hit = c.b < 0 ? collideGround(a, c) : collide(a, bodies_[size_t(c.b)], c);
        if (!hit) continue;
        c.friction = std::sqrt(a.friction * (c.b < 0 ? params.groundFriction : bodies_[size_t(c.b)].friction));
        c.restitution = maxf(a.restitution, c.b < 0 ? params.groundRestitution : bodies_[size_t(c.b)].restitution);
        while (old < contacts_.size() && contacts_[old].key < c.key) ++old;
        if (old < contacts_.size() && contacts_[old].key == c.key) {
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
}

// ---------------------------------------------------------------- solver

void World::solve(float invH, bool useBias, Soft soft, Soft staticSoft) {
    static Body ground;  // immovable stand-in for the plane: zero inverse mass, identity transform
    for (Contact& c : contacts_) {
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
    findContacts();
    for (Contact& c : contacts_) {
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
    for (int sub = 0; sub < n; ++sub) {
        for (Body& b : bodies_)
            if (b.type == BodyType::Dynamic) b.v += params.gravity * (h * b.gravityScale);
        for (Contact& c : contacts_) {  // warm start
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
            if (b.type != BodyType::Dynamic) continue;
            b.p += b.v * h;
            b.q = integrate(b.q, b.w * h);
        }
        solve(invH, false, soft, staticSoft);
    }
    touching_ = 0;
    for (Contact& c : contacts_) {  // restitution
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
        touching_ += touch;
    }
    time_ += dt;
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
        if (b.type != BodyType::Dynamic) continue;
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
        if (b.type != BodyType::Dynamic) continue;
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
    }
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
    reg.addReadOnly(prefix + "stats/bodies", PropType::Int, "1", "Bodies", [this] { return double(bodies_.size()); });
    reg.addReadOnly(prefix + "stats/contacts", PropType::Int, "1", "Touching pairs after the last step", [this] { return double(touching_); });
    reg.addReadOnly(prefix + "stats/kineticEnergy", PropType::Float, "J", "Kinetic energy", [this] { return double(kineticEnergy()); });
}

}  // namespace d3::phys::dim3
