#include "solver.h"

#include <algorithm>

#include "world_impl.h"

namespace d3::phys::dim3 {

using namespace simd;

namespace {

// How often the points of one contact are solved against each other per pass. It costs a few
// multiplications on numbers that are already in registers, and makes boxes rest calmer.
constexpr int kInner = 2;

D3_INLINE V3x4 mul(const S3x4& m, V3x4 v) {
    return {m.xx * v.x + m.xy * v.y + m.xz * v.z, m.xy * v.x + m.yy * v.y + m.yz * v.z, m.xz * v.x + m.yz * v.y + m.zz * v.z};
}
D3_INLINE V3x4 operator-(V3x4 a) { return {-a.x, -a.y, -a.z}; }
D3_INLINE V3x4& operator+=(V3x4& a, V3x4 b) { a = a + b; return a; }
D3_INLINE V3x4& operator-=(V3x4& a, V3x4 b) { a = a - b; return a; }

D3_INLINE void rows(const float* a, const float* b, const float* c, const float* d, V3x4& out) {
    F4 x = load(a), y = load(b), z = load(c), w = load(d);
    transpose(x, y, z, w);
    out = {x, y, z};
}
struct Vel { V3x4 v, w; };
struct Pos { V3x4 p, r; };
D3_INLINE Vel gatherVel(const BodyState* s, const int32_t* i) {
    Vel o;
    rows(s[i[0]].v, s[i[1]].v, s[i[2]].v, s[i[3]].v, o.v);
    rows(s[i[0]].w, s[i[1]].w, s[i[2]].w, s[i[3]].w, o.w);
    return o;
}
D3_INLINE Pos gatherPos(const BodyState* s, const int32_t* i) {
    Pos o;
    rows(s[i[0]].dp, s[i[1]].dp, s[i[2]].dp, s[i[3]].dp, o.p);
    rows(s[i[0]].dr, s[i[1]].dr, s[i[2]].dr, s[i[3]].dr, o.r);
    return o;
}
D3_INLINE void scatterVel(BodyState* s, const int32_t* i, const Vel& o) {
    F4 a = o.v.x, b = o.v.y, c = o.v.z, d = zero();
    F4 e = o.w.x, f = o.w.y, g = o.w.z, h = zero();
    transpose(a, b, c, d);
    transpose(e, f, g, h);
    if (i[0]) { store(s[i[0]].v, a); store(s[i[0]].w, e); }
    if (i[1]) { store(s[i[1]].v, b); store(s[i[1]].w, f); }
    if (i[2]) { store(s[i[2]].v, c); store(s[i[2]].w, g); }
    if (i[3]) { store(s[i[3]].v, d); store(s[i[3]].w, h); }
}

D3_INLINE V3x4 each(V3x4 a, V3x4 b) { return {a.x * b.x, a.y * b.y, a.z * b.z}; }

// Everything the contact pushes with, applied once.
template <class Block>
D3_INLINE void push(const Block& c, V3x4 P, V3x4 L, Vel& A, Vel& B) {
    A.v -= each(P, c.mA);
    A.w -= mul(c.IA, L);
    if constexpr (Block::kTwo) {
        B.v += each(P, c.mB);
        B.w += mul(c.IB, L + cross(c.d, P));
    } else (void)B;
}

template <class Block>
D3_INLINE void warmBlock(Block& c, BodyState* s) {
    constexpr int N = Block::kPoints;
    Vel A = gatherVel(s, c.a), B{};
    if constexpr (Block::kTwo) B = gatherVel(s, c.b);
    const V3x4 F = c.t1 * c.j1 + cross(c.n, c.t1) * c.j2;
    F4 sum = c.j[0];
    V3x4 L = cross(c.r, F) + c.n * c.jt + c.l[0] * c.j[0];
    for (int i = 1; i < N; ++i) { sum += c.j[i]; L += c.l[i] * c.j[i]; }
    push(c, c.n * sum + F, L, A, B);
    scatterVel(s, c.a, A);
    if constexpr (Block::kTwo) scatterVel(s, c.write, B);
}

struct SolveNumbers { F4 invH, biasRate, massScale, impulseScale, minusPushout; };

template <bool kBias, class Block>
D3_INLINE void solveBlock(Block& c, BodyState* s, BlockExtra* extras, const SolveNumbers& q) {
    constexpr int N = Block::kPoints;
    constexpr bool two = Block::kTwo;
    Vel A = gatherVel(s, c.a), B{};
    const Pos pa = gatherPos(s, c.a);
    V3x4 dv, dw, dr;
    F4 gap;  // change of the gap that all points share
    if constexpr (two) {
        B = gatherVel(s, c.b);
        const Pos pb = gatherPos(s, c.b);
        dv = B.v - A.v; dw = B.w - A.w; dr = pb.r - pa.r;
        gap = dot(c.n, pb.p - pa.p) + dot(c.k0, pb.r);
    } else {
        dv = -A.v; dw = -A.w; dr = -pa.r;
        gap = -dot(c.n, pa.p);
    }
    auto relative = [&] {
        if constexpr (two) { dv = B.v - A.v; dw = B.w - A.w; }
        else { dv = -A.v; dw = -A.w; }
    };

    // Friction only in the relaxing pass, where the velocities are the real ones: rubbing against
    // the push that removes overlap keeps tall piles trembling.
    if constexpr (!kBias) {
        F4 sum = c.j[0];
        for (int i = 1; i < N; ++i) sum += c.j[i];
        if (c.extra >= 0 && extras[c.extra].hasRoll) {
            BlockExtra& e = extras[c.extra];
            V3x4 j = e.rollJ - mul(e.rollMass, dw);
            const F4 most = e.roll * sum, l2 = dot(j, j);
            j = j * select(l2 > most * most, most / sqrt(l2), splat(1.0f));
            const V3x4 L = j - e.rollJ;
            e.rollJ = j;
            A.w -= mul(c.IA, L);
            if constexpr (two) B.w += mul(c.IB, L);
            relative();
        }
        // at the centre of pressure: a circle of radius limit, plus a twist about the normal
        const F4 limit = c.mu * sum;
        V3x4 u = dv + cross(dw, c.r);
        if constexpr (two) u += cross(B.w, c.d);
        const V3x4 t2 = cross(c.n, c.t1);
        const F4 u1 = dot(c.t1, u) - c.g1, u2 = dot(t2, u) - c.g2;
        F4 a1 = c.j1 - (c.f11 * u1 + c.f12 * u2), a2 = c.j2 - (c.f12 * u1 + c.f22 * u2);
        const F4 l2 = a1 * a1 + a2 * a2;
        const M4 slips = l2 > limit * limit;
        const F4 scale = select(slips, limit / sqrt(l2), splat(1.0f));
        a1 = a1 * scale; a2 = a2 * scale;
        const F4 most = limit * c.arm;
        const F4 at = clamp(c.jt - c.ft * dot(c.n, dw), -most, most);
        const V3x4 P = c.t1 * (a1 - c.j1) + t2 * (a2 - c.j2);
        const V3x4 L = cross(c.r, P) + c.n * (at - c.jt);
        c.j1 = a1; c.j2 = a2; c.jt = at;
        push(c, P, L, A, B);
        relative();
    } else (void)extras;

    F4 vn = dot(c.n, dv);
    if constexpr (two) vn += dot(c.k0, B.w);
    F4 v[N], bias[N], mass[N], soft[N], done[N];
    for (int i = 0; i < N; ++i) {
        v[i] = vn + dot(c.l[i], dw);
        const F4 g = c.s[i] + gap + dot(c.l[i], dr);
        if constexpr (kBias) {
            const M4 apart = g > zero();
            bias[i] = select(apart, g * q.invH, max(g * q.biasRate, q.minusPushout));
            mass[i] = c.m[i] * select(apart, splat(1.0f), q.massScale);
            soft[i] = select(apart, splat(1.0f), splat(1.0f) - q.impulseScale);
        } else {
            bias[i] = max(g, zero()) * q.invH;
            mass[i] = c.m[i];
        }
        done[i] = zero();
    }
    for (int it = 0; it < (N > 1 ? kInner : 1); ++it) {
        for (int i = 0; i < N; ++i) {
            F4 want;
            if constexpr (kBias) want = c.j[i] * soft[i] - mass[i] * (v[i] + bias[i]);
            else want = c.j[i] - mass[i] * (v[i] + bias[i]);
            want = max(want, zero());
            const F4 dj = want - c.j[i];
            c.j[i] = want;
            done[i] += dj;
            if constexpr (N == 2) v[1 - i] += c.k[0] * dj;
            if constexpr (N == 4) {
                static constexpr int kAt[4][4] = {{-1, 0, 1, 2}, {0, -1, 3, 4}, {1, 3, -1, 5}, {2, 4, 5, -1}};
                for (int o = 0; o < 4; ++o) if (o != i) v[o] += c.k[kAt[i][o]] * dj;
            }
            if constexpr (N > 1) v[i] += c.kk[i] * dj;
        }
    }
    F4 total = done[0], now = c.j[0];
    V3x4 L = c.l[0] * done[0];
    for (int i = 1; i < N; ++i) { total += done[i]; now += c.j[i]; L += c.l[i] * done[i]; }
    if constexpr (!kBias) c.total += now;
    push(c, c.n * total, L, A, B);
    scatterVel(s, c.a, A);
    if constexpr (two) scatterVel(s, c.write, B);
}

template <class Block>
D3_INLINE void bounceBlock(Block& c, BodyState* s, const BlockExtra* extras, float threshold) {
    constexpr int N = Block::kPoints;
    if (c.extra < 0 || !extras[c.extra].hasBounce) return;
    const BlockExtra& e = extras[c.extra];
    Vel A = gatherVel(s, c.a), B{};
    if constexpr (Block::kTwo) B = gatherVel(s, c.b);
    const M4 pressed = c.total > zero();
    for (int i = 0; i < N; ++i) {
        V3x4 dv = -A.v, dw = -A.w;
        F4 vn = zero();
        if constexpr (Block::kTwo) { dv = B.v - A.v; dw = B.w - A.w; vn = dot(c.k0, B.w); }
        vn += dot(c.n, dv) + dot(c.l[i], dw);
        const M4 hit = pressed & (e.rel[i] < splat(-threshold));
        const F4 want = select(hit, max(c.j[i] - c.m[i] * (vn + e.bounce * e.rel[i]), zero()), c.j[i]);
        const F4 dj = want - c.j[i];
        c.j[i] = want;
        c.total += dj;
        push(c, c.n * dj, c.l[i] * dj, A, B);
    }
    scatterVel(s, c.a, A);
    if constexpr (Block::kTwo) scatterVel(s, c.write, B);
}

inline int lowestBit(uint64_t v) {  // v != 0
#if defined(_MSC_VER) && !defined(__clang__)
    int n = 0;
    while (!(v & 1)) { v >>= 1; ++n; }
    return n;
#else
    return __builtin_ctzll(v);
#endif
}

}  // namespace

// ---------------------------------------------------------------- building

template <class Op>
void ContactSolver::runPart(int color, int begin, int end, Op&& op) {
    int at = 0;
    for (int kind = 0; kind < 6 && at < end; ++kind) {
        const Span& r = table_[color][kind];
        const int b = std::max(begin - at, 0), e = std::min(end - at, r.count);
        for (int i = r.first + b; i < r.first + e; ++i) {
            switch (kind) {
                case 0: op(one1_[size_t(i)]); break;
                case 1: op(one2_[size_t(i)]); break;
                case 2: op(one4_[size_t(i)]); break;
                case 3: op(two1_[size_t(i)]); break;
                case 4: op(two2_[size_t(i)]); break;
                default: op(two4_[size_t(i)]); break;
            }
        }
        at += r.count;
    }
}

template <class Op>
void ContactSolver::run(Jobs& jobs, Op&& op) {
    constexpr int kLeast = 16;  // blocks worth handing over
    for (int c = 0; c < kColors; ++c) {
        int n = 0;
        for (const Span& r : table_[c]) n += r.count;
        if (!n) continue;
        const int grain = std::max(kLeast, n / (jobs.threads() * 3) + 1);
        if (jobs.threads() == 1 || n < 2 * kLeast || c == kSerial0 || c == kSerial1) runPart(c, 0, n, op);
        else jobs.range(n, grain, [&](int b, int e, int) { runPart(c, b, e, op); }, "bodies: solver");
    }
}

template <class Block>
void ContactSolver::fill(World::Data& d, Block& c, const int32_t* lanes, int32_t extra) {
    constexpr int N = Block::kPoints;
    constexpr bool two = Block::kTwo;
    struct alignas(16) Temp {
        float RA[9][4], RB[9][4], IA[6][4], n[3][4], f[3][4], now[3][4], rest[3][4], q[4][4], g[3][4];
        float pA[N][3][4], pB[N][3][4], j[N][4], has[N][4];
        float mA[3][4], mu[4], roll[4], bounce[4], jt[4], sign[4];
        float IB[two ? 6 : 1][4], mB[3][4];
    } t = {};
    auto vec = [](float (*to)[4], int k, Vec3 v) { to[0][k] = v.x; to[1][k] = v.y; to[2][k] = v.z; };
    auto mat = [&](float (*to)[4], int k, const Mat3& m) { vec(to, k, m.cx); vec(to + 3, k, m.cy); vec(to + 6, k, m.cz); };
    auto sym = [&](float (*to)[4], int k, const Sym3& m) { to[0][k] = m.xx; to[1][k] = m.yy; to[2][k] = m.zz; to[3][k] = m.xy; to[4][k] = m.xz; to[5][k] = m.yz; };
    bool belts = false, locks = false;
    for (int k = 0; k < 4; ++k) {
        c.a[k] = 0;
        if constexpr (two) c.b[k] = c.write[k] = 0;
        t.sign[k] = 1;
        t.q[3][k] = 1;
        if (lanes[k] < 0) continue;
        const Item& it = items_[size_t(lanes[k])];
        const Contact& ct = d.contacts[size_t(it.contact)];
        const Manifold& m = it.sub == 0 ? ct.m : d.more[size_t(ct.more)].m[it.sub - 1];
        const Body& A = d.bodies[size_t(ct.bodyA)];
        const Body& B = d.bodies[size_t(ct.bodyB)];
        c.a[k] = it.a;
        mat(t.RA, k, A.R);
        mat(t.RB, k, B.R);
        const BodyFixed& fa = d.fixed[size_t(it.a)];
        sym(t.IA, k, fa.I);
        const Body& first = it.flip ? B : A;
        locks |= first.lockLinear != 0;
        vec(t.mA, k, massAlong(fa.invMass, first.lockLinear));
        if constexpr (two) {
            c.b[k] = it.b; c.write[k] = it.write;
            const BodyFixed& fb = d.fixed[size_t(it.b)];
            sym(t.IB, k, fb.I);
            const Body& second = it.flip ? A : B;
            locks |= second.lockLinear != 0;
            vec(t.mB, k, massAlong(fb.invMass, second.lockLinear));
        }
        const float sign = t.sign[k] = it.flip ? -1.0f : 1.0f;
        vec(t.n, k, m.n);
        vec(t.f, k, m.friction * scale_);
        vec(t.now, k, between(A.x, B.x));
        vec(t.rest, k, ct.restD);
        t.q[0][k] = ct.restQ.x; t.q[1][k] = ct.restQ.y; t.q[2][k] = ct.restQ.z; t.q[3][k] = ct.restQ.w;
        t.jt[k] = m.twist * scale_;
        t.mu[k] = ct.friction;
        t.roll[k] = ct.rolling;
        t.bounce[k] = ct.restitution;
        if (ct.flags & kBelt) {
            const Shape& sa = d.shapes[size_t(ct.shapeA)];
            const Shape& sb = d.shapes[size_t(ct.shapeB)];
            const Vec3 va = beltOf(A, sa), vb = beltOf(B, sb);
            vec(t.g, k, (va - vb) * sign);
            belts = true;
        }
        const int count = std::min(m.count, N);
        for (int i = 0; i < count; ++i) {
            const ManifoldPoint& p = m.p[i];
            vec(t.pA[i], k, p.pA);
            vec(t.pB[i], k, p.pB);
            t.j[i][k] = p.jn * scale_;
            t.has[i][k] = 1;
        }
    }
    auto v3 = [](const float (*p)[4]) { return V3x4{load(p[0]), load(p[1]), load(p[2])}; };
    auto back = [&](const float (*m)[4], V3x4 v) { return V3x4{dot(v3(m), v), dot(v3(m + 3), v), dot(v3(m + 6), v)}; };  // transposed
    V3x4 rest[3];  // columns of the rotation of the contact's body A in the rest pose
    {
        const F4 x = load(t.q[0]), y = load(t.q[1]), z = load(t.q[2]), w = load(t.q[3]), one = splat(1.0f);
        const F4 x2 = x + x, y2 = y + y, z2 = z + z, xx = x * x2, yy = y * y2, zz = z * z2, xy = x * y2, xz = x * z2, yz = y * z2, wx = w * x2, wy = w * y2, wz = w * z2;
        rest[0] = {one - (yy + zz), xy + wz, xz - wy};
        rest[1] = {xy - wz, one - (xx + zz), yz + wx};
        rest[2] = {xz + wy, yz - wx, one - (xx + yy)};
    }
    auto turn = [&](V3x4 v) { return rest[0] * v.x + rest[1] * v.y + rest[2] * v.z; };
    const F4 sign = load(t.sign);
    const V3x4 n = turn(v3(t.n)), restD = v3(t.rest);
    const V3x4 nA = back(t.RA, n), nB = back(t.RB, n);       // the normal in the bodies as they are now
    const F4 nowGap = dot(n, v3(t.now));
    const V3x4 shift = restD * select(sign < zero(), splat(1.0f), zero());
    c.n = n * sign;
    const V3x4 dd = restD * -sign;                            // cA - cB of the block
    {   // a tangent without a square root (Duff et al., "Building an Orthonormal Basis, Revisited")
        const F4 one = splat(1.0f), sign = select(c.n.z < zero(), -one, one);
        const F4 a = -one / (sign + c.n.z), b = c.n.x * c.n.y * a;
        c.t1 = {one + sign * c.n.x * c.n.x * a, sign * b, -sign * c.n.x};
    }
    const V3x4 t2 = cross(c.n, c.t1);
    c.mA = v3(t.mA);
    c.IA = {load(t.IA[0]), load(t.IA[1]), load(t.IA[2]), load(t.IA[3]), load(t.IA[4]), load(t.IA[5])};
    V3x4 both = c.mA;                                         // of the two bodies along the world axes
    V3x4 k0{zero(), zero(), zero()};
    if constexpr (two) {
        c.mB = v3(t.mB);
        c.IB = {load(t.IB[0]), load(t.IB[1]), load(t.IB[2]), load(t.IB[3]), load(t.IB[4]), load(t.IB[5])};
        c.d = dd;
        k0 = c.k0 = cross(dd, c.n);
        both += c.mB;
    }
    // along the normal and the tangents; without locks all are the same number
    F4 mass = both.x, mass1 = mass, mass2 = mass, mass12 = zero();
    if (locks) {
        const V3x4 m1 = each(c.t1, both);
        mass = dot(c.n, each(c.n, both)); mass1 = dot(c.t1, m1); mass2 = dot(t2, each(t2, both)); mass12 = dot(t2, m1);
    }
    V3x4 lever[N], ia[N], ib[N];
    F4 weight = zero();
    V3x4 centre{zero(), zero(), zero()};
    F4 sum = zero();
    for (int i = 0; i < N; ++i) { c.j[i] = load(t.j[i]); sum += c.j[i]; }
    const F4 floorW = sum * splat(0.01f) + splat(1e-9f);
    for (int i = 0; i < N; ++i) {
        const V3x4 pA = v3(t.pA[i]);
        const F4 has = load(t.has[i]);
        c.s[i] = select(has > zero(), nowGap + dot(nB, v3(t.pB[i])) - dot(nA, pA), splat(1e6f));
        lever[i] = turn(pA) - shift;                          // seen from the centre of the block's body A
        c.l[i] = cross(lever[i], c.n);
        ia[i] = mul(c.IA, c.l[i]);
        if constexpr (two) ib[i] = mul(c.IB, c.l[i] + k0);
        const F4 w = (c.j[i] + floorW) * has;  // friction acts where the pressure is
        weight += w;
        centre += lever[i] * w;
    }
    (void)ib;
    c.r = centre * (splat(1.0f) / max(weight, splat(1e-30f)));
    auto coupling = [&](int i, int j) {
        F4 v = mass + dot(c.l[i], ia[j]);
        if constexpr (two) v += dot(c.l[i] + k0, ib[j]);
        return v;
    };
    F4 spread = zero();
    for (int i = 0; i < N; ++i) {
        const F4 kii = coupling(i, i), has = load(t.has[i]);
        c.kk[i] = kii;
        c.m[i] = select((kii > zero()) & (has > zero()), splat(1.0f) / kii, zero());
        const V3x4 off = lever[i] - c.r;
        spread += dot(off, off) * has;
    }
    if constexpr (N == 1) c.k[0] = zero();
    if constexpr (N == 2) c.k[0] = coupling(0, 1);
    if constexpr (N == 4) {
        c.k[0] = coupling(0, 1); c.k[1] = coupling(0, 2); c.k[2] = coupling(0, 3);
        c.k[3] = coupling(1, 2); c.k[4] = coupling(1, 3); c.k[5] = coupling(2, 3);
    }
    {   // friction
        F4 points = zero();
        for (int i = 0; i < N; ++i) points += load(t.has[i]);
        const V3x4 a1 = cross(c.r, c.t1), a2 = cross(c.r, t2), i1 = mul(c.IA, a1), i2 = mul(c.IA, a2);
        F4 k11 = mass1 + dot(a1, i1), k22 = mass2 + dot(a2, i2), k12 = mass12 + dot(a1, i2), kt = dot(c.n, mul(c.IA, c.n));
        if constexpr (two) {
            const V3x4 b1 = a1 + cross(dd, c.t1), b2 = a2 + cross(dd, t2), j1 = mul(c.IB, b1), j2 = mul(c.IB, b2);
            k11 += dot(b1, j1); k22 += dot(b2, j2); k12 += dot(b1, j2);
            kt += dot(c.n, mul(c.IB, c.n));
        }
        const F4 det = k11 * k22 - k12 * k12, inv = select(det > zero(), splat(1.0f) / det, zero());
        c.f11 = k22 * inv; c.f22 = k11 * inv; c.f12 = -k12 * inv;
        c.ft = select(kt > zero(), splat(1.0f) / kt, zero());
        c.mu = load(t.mu);
        c.arm = sqrt(spread / max(points, splat(1.0f))) + load(t.roll);
        const V3x4 f = turn(v3(t.f)) * sign;
        c.j1 = dot(f, c.t1); c.j2 = dot(f, t2); c.jt = load(t.jt);
        c.g1 = c.g2 = zero();
        if (belts) { const V3x4 g = v3(t.g); c.g1 = dot(g, c.t1); c.g2 = dot(g, t2); }
    }
    c.total = zero();
    c.extra = extra;

    // how fast the points close in: for bouncing and for hit events
    const BodyState* s = d.state.data();
    const Vel A = gatherVel(s, c.a);
    V3x4 dv = -A.v, dw = -A.w;
    F4 base = zero();
    if constexpr (two) { const Vel B = gatherVel(s, c.b); dv = B.v - A.v; dw = B.w - A.w; base = dot(k0, B.w); }
    base += dot(c.n, dv);
    F4 fastest = splat(1e30f), rel[N];
    for (int i = 0; i < N; ++i) {
        rel[i] = base + dot(c.l[i], dw);
        fastest = min(select(load(t.has[i]) > zero(), rel[i], splat(1e30f)), fastest);
    }
    alignas(16) float out[4];
    simd::store(out, fastest);
    for (int k = 0; k < 4; ++k) {
        if (lanes[k] < 0) continue;
        Contact& ct = d.contacts[size_t(items_[size_t(lanes[k])].contact)];
        // several manifolds of one contact may be filled on different threads: only the first reports
        if (items_[size_t(lanes[k])].sub == 0) ct.approach = -out[k];
    }
    if (extra >= 0) {
        BlockExtra& e = extras_[size_t(extra)];
        for (int i = 0; i < 4; ++i) e.rel[i] = i < N ? rel[i] : zero();
        e.bounce = load(t.bounce);
        e.roll = load(t.roll);
        e.rollJ = {zero(), zero(), zero()};
        e.hasBounce = any(e.bounce > zero());
        e.hasRoll = any(e.roll > zero());
        if (e.hasRoll) {  // inverse of IA + IB
            S3x4 m = c.IA;
            if constexpr (two) m = {m.xx + c.IB.xx, m.yy + c.IB.yy, m.zz + c.IB.zz, m.xy + c.IB.xy, m.xz + c.IB.xz, m.yz + c.IB.yz};
            const F4 a = m.yy * m.zz - m.yz * m.yz, b = m.xz * m.yz - m.xy * m.zz, g = m.xy * m.yz - m.xz * m.yy;
            const F4 det = m.xx * a + m.xy * b + m.xz * g, k = select(det > zero(), splat(1.0f) / det, zero());
            e.rollMass = {a * k, (m.xx * m.zz - m.xz * m.xz) * k, (m.xx * m.yy - m.xy * m.xy) * k, b * k, g * k, (m.xy * m.xz - m.xx * m.yz) * k};
        }
    }
}

template <class Block>
void ContactSolver::put(World::Data& d, const Block& c, const int32_t* lanes) {
    constexpr int N = Block::kPoints;
    alignas(16) float j[N][4], total[4], jt[4], fx[4], fy[4], fz[4];
    for (int i = 0; i < N; ++i) simd::store(j[i], c.j[i]);
    simd::store(total, c.total);
    simd::store(jt, c.jt);
    const V3x4 f = c.t1 * c.j1 + cross(c.n, c.t1) * c.j2;
    simd::store(fx, f.x); simd::store(fy, f.y); simd::store(fz, f.z);
    for (int k = 0; k < 4; ++k) {
        if (lanes[k] < 0) continue;
        const Item& it = items_[size_t(lanes[k])];
        Contact& ct = d.contacts[size_t(it.contact)];
        Manifold& m = it.sub == 0 ? ct.m : d.more[size_t(ct.more)].m[it.sub - 1];
        for (int i = 0; i < std::min(m.count, N); ++i) m.p[i].jn = j[i][k];
        m.total = maxf(total[k], 0);  // a bounce may take back a rounding error more than there was
        m.twist = jt[k];
        const Vec3 w{fx[k], fy[k], fz[k]};
        m.friction = invRotate(ct.restQ, it.flip ? -w : w);
        if (!(lengthSq(m.friction) + m.twist * m.twist + m.total * m.total < 1e30f)) {  // a broken number must not come back in the next step
            m.friction = {};
            m.twist = m.total = 0;
            for (ManifoldPoint& p : m.p) p.jn = 0;
        }
    }
}

void ContactSolver::build(World::Data& d, float h) {
    const WorldParams& p = *d.params;
    invH_ = 1.0f / h;
    scale_ = d.lastH > 0 ? h / d.lastH : 0.0f;
    pushout_ = p.contactPushout;
    const float hertz = minf(p.contactHertz, 0.25f * invH_);
    soft_ = makeSoft(hertz, p.contactDampingRatio, h);
    softStatic_ = makeSoft(2.0f * hertz, p.contactDampingRatio, h);

    items_.clear();
    used_.assign(2 * (d.awakeBodies.size() + 1), 0);
    for (auto& row : table_) for (Span& s : row) s = {};
    auto pick = [](uint64_t taken) {  // the lowest free one of 63; 63 = no room
        const uint64_t free = ~taken & 0x7FFFFFFFFFFFFFFFULL;
        return free ? lowestBit(free) : 63;
    };
    overflow_ = 0;
    for (int32_t ci : d.liveContacts) {
        const Contact& c = d.contacts[size_t(ci)];
        if (!(c.flags & kTouching) || (c.flags & kSensor)) continue;
        const Body& A = d.bodies[size_t(c.bodyA)];
        const Body& B = d.bodies[size_t(c.bodyB)];
        const bool da = A.type == BodyType::Dynamic && A.awake >= 0, db = B.type == BodyType::Dynamic && B.awake >= 0;
        if (!da && !db) continue;
        Item it;
        it.contact = ci;
        it.flip = !da;
        it.a = (da ? A : B).awake + 1;
        const Body& other = da ? B : A;
        it.b = other.awake + 1;
        const bool both = da && db;
        it.write = both ? it.b : 0;
        const int extra = c.more >= 0 ? d.more[size_t(c.more)].count : 0;
        for (int sub = 0; sub <= extra; ++sub) {
            const Manifold& m = sub == 0 ? c.m : d.more[size_t(c.more)].m[sub - 1];
            if (m.count == 0) continue;
            it.sub = int16_t(sub);
            it.kind = uint8_t((it.b ? 3 : 0) + (m.count == 1 ? 0 : (m.count == 2 ? 1 : 2)));
            uint64_t& ua = used_[size_t(it.a) * 2 + (both ? 0 : 1)];
            if (both) {
                uint64_t& ub = used_[size_t(it.b) * 2];
                const int col = pick(ua | ub);
                it.color = uint8_t(col);
                if (col < 63) { ua |= 1ULL << col; ub |= 1ULL << col; } else ++overflow_;
            } else {
                const int col = pick(ua);
                it.color = uint8_t(64 + col);
                if (col < 63) ua |= 1ULL << col; else ++overflow_;
            }
            ++table_[it.color][it.kind].count;
            items_.push_back(it);
        }
    }

    // items -> blocks
    int perKind[6] = {};
    colors_ = 0;
    cursor_.assign(size_t(kColors) * 6, 0);
    for (int c = 0; c < kColors; ++c) {
        bool usedColor = false;
        for (int k = 0; k < 6; ++k) {
            Span& s = table_[c][k];
            usedColor = usedColor || s.count > 0;
            s.first = perKind[k];
            if (c != kSerial0 && c != kSerial1) s.count = (s.count + 3) / 4;
            perKind[k] += s.count;
        }
        colors_ += usedColor;
    }
    blocks_ = 0;
    for (int k = 0; k < 6; ++k) { laneStart_[k] = blocks_ * 4; blocks_ += perKind[k]; }
    lanes_.assign(size_t(blocks_) * 4, -1);
    for (size_t i = 0; i < items_.size(); ++i) {
        const Item& it = items_[i];
        const int at = cursor_[size_t(it.color) * 6 + it.kind]++;
        const bool serial = it.color == kSerial0 || it.color == kSerial1;
        const int slot = serial ? at * 4 : at;
        lanes_[size_t(laneStart_[it.kind] + table_[it.color][it.kind].first * 4 + slot)] = int32_t(i);
    }
    auto grow = [](auto& v, int n) { if (int(v.size()) < n) v.resize(size_t(n + n / 4)); };
    grow(one1_, perKind[0]); grow(one2_, perKind[1]); grow(one4_, perKind[2]);
    grow(two1_, perKind[3]); grow(two2_, perKind[4]); grow(two4_, perKind[5]);
    // which blocks need the rare extras (numbered here, so that filling can run in parallel)
    extraOf_.assign(size_t(blocks_), -1);
    int extras = 0;
    bouncy_ = false;
    for (int b = 0; b < blocks_; ++b)
        for (int k = 0; k < 4; ++k) {
            const int32_t i = lanes_[size_t(b) * 4 + size_t(k)];
            if (i < 0) continue;
            const Contact& c = d.contacts[size_t(items_[size_t(i)].contact)];
            if (c.restitution > 0) bouncy_ = true;
            if ((c.restitution > 0 || c.rolling > 0) && extraOf_[size_t(b)] < 0) extraOf_[size_t(b)] = extras++;
        }
    if (int(extras_.size()) < extras) extras_.resize(size_t(extras + extras / 4));
    d.runner().range(blocks_, 24, [&](int b, int e, int) {
        for (int i = b; i < e; ++i) {
            int kind = 0;
            while (kind < 5 && i * 4 >= laneStart_[kind + 1]) ++kind;
            const int32_t* lanes = &lanes_[size_t(i) * 4];
            const size_t at = size_t(i - laneStart_[kind] / 4);
            switch (kind) {
                case 0: fill(d, one1_[at], lanes, extraOf_[size_t(i)]); break;
                case 1: fill(d, one2_[at], lanes, extraOf_[size_t(i)]); break;
                case 2: fill(d, one4_[at], lanes, extraOf_[size_t(i)]); break;
                case 3: fill(d, two1_[at], lanes, extraOf_[size_t(i)]); break;
                case 4: fill(d, two2_[at], lanes, extraOf_[size_t(i)]); break;
                default: fill(d, two4_[at], lanes, extraOf_[size_t(i)]); break;
            }
        }
    });
}

// ---------------------------------------------------------------- passes

void ContactSolver::warm(BodyState* s, Jobs& jobs) {
    run(jobs, [&](auto& b) { warmBlock(b, s); });
}

void ContactSolver::solve(BodyState* s, Jobs& jobs, bool bias) {
    const SolveNumbers moving{splat(invH_), splat(soft_.biasRate), splat(soft_.massScale), splat(soft_.impulseScale), splat(-pushout_)};
    const SolveNumbers fixed{splat(invH_), splat(softStatic_.biasRate), splat(softStatic_.massScale), splat(softStatic_.impulseScale), splat(-pushout_)};
    BlockExtra* e = extras_.data();
    if (bias) run(jobs, [&](auto& b) { solveBlock<true>(b, s, e, std::decay_t<decltype(b)>::kTwo ? moving : fixed); });
    else run(jobs, [&](auto& b) { solveBlock<false>(b, s, e, moving); });
}

void ContactSolver::bounce(BodyState* s, Jobs& jobs, float threshold) {
    if (!bouncy_) return;
    run(jobs, [&](auto& b) { bounceBlock(b, s, extras_.data(), threshold); });
}

void ContactSolver::store(World::Data& d) {
    d.runner().range(blocks_, 48, [&](int b, int e, int) {
        for (int i = b; i < e; ++i) {
            const int32_t* lanes = &lanes_[size_t(i) * 4];
            int kind = 0;
            const int at = i * 4;
            while (kind < 5 && at >= laneStart_[kind + 1]) ++kind;
            const size_t n = size_t(i - laneStart_[kind] / 4);
            switch (kind) {
                case 0: put(d, one1_[n], lanes); break;
                case 1: put(d, one2_[n], lanes); break;
                case 2: put(d, one4_[n], lanes); break;
                case 3: put(d, two1_[n], lanes); break;
                case 4: put(d, two2_[n], lanes); break;
                default: put(d, two4_[n], lanes); break;
            }
        }
    });
}

size_t ContactSolver::bytes() const {
    return items_.capacity() * sizeof(Item) + used_.capacity() * 8 + lanes_.capacity() * 4 + one1_.capacity() * sizeof(one1_[0]) +
           one2_.capacity() * sizeof(one2_[0]) + one4_.capacity() * sizeof(one4_[0]) + two1_.capacity() * sizeof(two1_[0]) +
           two2_.capacity() * sizeof(two2_[0]) + two4_.capacity() * sizeof(two4_[0]) + extras_.capacity() * sizeof(BlockExtra);
}

}  // namespace d3::phys::dim3
