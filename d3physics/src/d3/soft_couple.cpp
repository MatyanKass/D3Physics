// D3 Physics 3D: threads and rigid bodies as one system.
//
// A particle that is pinned to a body or pressed by it is "bound": it moves with the body, except
// that a pressed one may slide along the surface. For every line of threads the solver asks: what
// force does it put on the body, and how does that force change when the body moves? The second is a
// 6 x 6 matrix, found with six more right sides of the same tridiagonal system (static condensation).
// So the body and its threads are solved together, exactly within one direction of the threads, and
// a light sheet can carry any load without sharing out masses. The impulses the threads give are
// the ones the body gets: momentum stays to rounding.
//
// Everything that is not a line (coarse copy, tetrahedra, pairs, bends, gas) sees a bound particle
// as one with a share of the mass of the body, see W in soft_impl.h.
//
// Friction in the same solve: while a particle slides, the body drags it with a viscous coefficient
// `grip` that is adjusted until the drag is mu times the pressure: every sub-step a little, or, for a
// rope over a post, within the sub-step.
#include <algorithm>
#include <cmath>

#include "soft_impl.h"

namespace d3::phys::dim3::soft {

using namespace simd;

namespace {

// Four lines, R more right sides (0; 6: unit motions of a body, 3 shifts and 3 turns; 3: only shifts, if
// the body holds each line at one point: a turn shifts that point, too).
template <int R> struct Bay {
    V3x4 x, e, n;               // position; direction of the edge after; normal of the surface it slides on
    F4 w, wt, m;                // inverse masses: own, along the surface with the drag; own mass
    F4 yields;                  // Bound::yields
    F4 late;                    // more give of an edge that pulls only now, see ChainSet::seen
    F4 other;                   // sideways stiffness of the lines that cross here
    F4 len;
    F4 cut;                     // > 0: pushes with `low`
    F4 c, off, dia;             // the row of the system
    F4 q, inv, low, stiff;      // elimination of the edge after; its tension / length
    F4 S[6], T[9];
    F4 r[R + 1], lam[R + 1];
    V3x4 u[R + 1], y[R + 1], D[R + 1];
    F4 share;                   // beyond the reach of the body: its lam / that of the last edge within
    V3x4 z;                     // and the push of the edges there, per unit of that one
};

D3_INLINE V3x4 zero3() { return splat3(0, 0, 0); }
D3_INLINE V3x4 times(const F4* m, V3x4 v) {  // xx yy zz xy xz yz
    return {m[0] * v.x + m[3] * v.y + m[4] * v.z, m[3] * v.x + m[1] * v.y + m[5] * v.z, m[4] * v.x + m[5] * v.y + m[2] * v.z};
}
D3_INLINE V3x4 across(V3x4 e, V3x4 v) { return v - e * dot(e, v); }

// The answer of the lines to the motions of a body: BodySum. A body touches a line in a few places, the
// rest only passes the pull on. It is eliminated first, from both ends towards the body, with one right
// side instead of R; there every pull is a fixed share of that of the last edge within reach.
template <int R>
void respond(const Object& o, const ChainSet& s, const ChainGroup& g, int body, Bay<R>* bay, bool taut, BodySum& out) {
    const int m = g.points - 1;
    const F4 O = zero(), one = splat(1), tiny = splat(1e-12f), least = splat(1e-20f);
    // the body itself and those after it in the list; the others have asked already
    const auto counts = [&](const Bound& b) { return b.proxy == body || (b.yields > 0 && b.proxy > body); };
    int lo = m, hi = 0;
    Vec3 lever[4];              // of the point of each line that the body holds
    for (int k = 0; k <= m; ++k) for (int l = 0; l < 4; ++l) {
        const int i = particleOf(s, g, k, l), b = i < 0 ? -1 : o.boundOf[size_t(i)];
        if (b < 0 || !counts(o.bound[size_t(b)])) continue;
        lo = std::min(lo, k); hi = std::max(hi, k);
        if (o.bound[size_t(b)].proxy == body) lever[l] = o.bound[size_t(b)].r;
    }
    if (lo > hi) return;
    const int a = std::max(lo - 1, 0), b = std::min(hi, m - 1);  // the edges within reach; points a to b + 1

    // ---- how the pulls change: of the edges that do pull, and no others
    const auto pivot = [&](int k, F4 left) { return maskz(bay[k].lam[0] > O, one / max(left, tiny)); };
    for (int k = 0; k < a; ++k) {
        Bay<R>& A = bay[k];
        A.q = k > 0 ? A.off * bay[k - 1].inv : O;
        A.inv = pivot(k, A.dia - A.off * A.q);
    }
    for (int k = m - 1; k > b; --k) bay[k].inv = pivot(k, k + 1 < m ? bay[k].dia - bay[k + 1].off * bay[k + 1].off * bay[k + 1].inv : bay[k].dia);
    for (int k = a; k <= b; ++k) {
        Bay<R> &A = bay[k], &B = bay[k + 1];
        A.q = k > 0 ? A.off * bay[k - 1].inv : O;
        F4 dia = A.dia - A.off * A.q;
        if (k == b && b + 1 < m) dia = dia - B.off * B.off * B.inv;
        A.inv = pivot(k, dia);
        const auto goes = [&](const Bay<R>& p, int j) { return p.u[j] - across(p.n, p.u[j]) * (p.wt * p.m); };
        for (int j = 1; j <= R; ++j) A.r[j] = dot(A.e, goes(B, j) - goes(A, j)) + (k > a ? A.q * bay[k - 1].r[j] : O);
    }
    for (int k = b; k >= a; --k) for (int j = 1; j <= R; ++j) bay[k].lam[j] = bay[k].r[j] * bay[k].inv + (k < b ? bay[k + 1].q * bay[k + 1].lam[j] : O);
    for (int k = a - 1; k >= 0; --k) bay[k].share = k + 1 < a ? bay[k + 1].q * bay[k + 1].share : bay[a].q;
    for (int k = b + 1; k < m; ++k) bay[k].share = bay[k].off * bay[k].inv * (k > b + 1 ? bay[k - 1].share : one);

    // ---- motion, with the stiffness across the line, see solveLines
    const auto pull = [&](int k, int j) { return j == 0 || (k >= a && k <= b) ? bay[k].lam[j] : bay[k].share * bay[k < a ? a : b].lam[j]; };
    const auto pushOf = [&](int k, int j) {
        V3x4 p = zero3();
        if (k < m) p = p + bay[k].e * pull(k, j);
        if (k > 0) p = p - bay[k - 1].e * pull(k - 1, j);
        return p;
    };
    const auto bent = [&](int k, V3x4 before, V3x4 here, V3x4 after) {  // stiffness * these
        V3x4 p = zero3();
        if (k < m) p = p + across(bay[k].e, here - after) * bay[k].stiff;
        if (k > 0) p = p + across(bay[k - 1].e, here - before) * bay[k - 1].stiff;
        return p;
    };
    const auto load = [&](int k, int j) {  // right side of point k
        const Bay<R>& P = bay[k];
        return pushOf(k, j) - bent(k, k > 0 ? bay[k - 1].u[j] : P.u[j], P.u[j], k < m ? bay[k + 1].u[j] : P.u[j]) - across(P.n, P.u[j]) * P.m;
    };
    if (!taut) for (int k = a; k <= b + 1; ++k) {
        Bay<R>& P = bay[k];
        const F4 z = P.wt / (one + P.wt * P.other);
        for (int j = 0; j <= R; ++j) P.D[j] = across(P.n, pushOf(k, j) - across(P.n, P.u[j]) * P.m) * z;
    }
    else {
        const auto block = [&](int k, F4 (&E)[6]) {   // of the edge after k
            if (k < 0 || k >= m) { for (F4& x : E) x = O; return; }
            const V3x4 e = bay[k].e;
            const F4 f = bay[k].stiff;
            E[0] = f * (one - e.x * e.x); E[1] = f * (one - e.y * e.y); E[2] = f * (one - e.z * e.z);
            E[3] = O - f * e.x * e.y; E[4] = O - f * e.x * e.z; E[5] = O - f * e.y * e.z;
        };
        // G -= C S C for the neighbour with inverse pivot S behind the edge C; T = S C, by columns
        const auto fold = [&](const F4 (&C)[6], const F4* S, F4 (&G)[6], F4 (&T)[9]) {
            const V3x4 c0{C[0], C[3], C[4]}, c1{C[3], C[1], C[5]}, c2{C[4], C[5], C[2]};
            const V3x4 t0 = times(S, c0), t1 = times(S, c1), t2 = times(S, c2);
            G[0] -= dot(c0, t0); G[1] -= dot(c1, t1); G[2] -= dot(c2, t2); G[3] -= dot(c0, t1); G[4] -= dot(c0, t2); G[5] -= dot(c1, t2);
            T[0] = t0.x; T[1] = t0.y; T[2] = t0.z; T[3] = t1.x; T[4] = t1.y; T[5] = t1.z; T[6] = t2.x; T[7] = t2.y; T[8] = t2.z;
        };
        const auto carry = [&](const F4 (&T)[9], V3x4 y) { return V3x4{T[0] * y.x + T[1] * y.y + T[2] * y.z, T[3] * y.x + T[4] * y.y + T[5] * y.z, T[6] * y.x + T[7] * y.y + T[8] * y.z}; };
        const auto invert = [&](Bay<R>& P, const F4 (&G)[6]) {
            const F4 z = P.wt, free = one + z * P.other;
            const F4 A[6] = {free + z * G[0], free + z * G[1], free + z * G[2], z * G[3], z * G[4], z * G[5]};
            const F4 i0 = A[1] * A[2] - A[5] * A[5], i3 = A[4] * A[5] - A[3] * A[2], i4 = A[3] * A[5] - A[4] * A[1];
            const F4 det = z / max(A[0] * i0 + A[3] * i3 + A[4] * i4, least);
            F4* S = P.S;
            S[0] = i0 * det; S[3] = i3 * det; S[4] = i4 * det;
            S[1] = (A[0] * A[2] - A[4] * A[4]) * det; S[5] = (A[3] * A[4] - A[0] * A[5]) * det; S[2] = (A[0] * A[1] - A[3] * A[3]) * det;
            const V3x4 sn = times(S, P.n);               // never along the normal
            const F4 nn = dot(sn, P.n), f = maskz(nn > O, one / max(nn, least));
            S[0] -= f * sn.x * sn.x; S[1] -= f * sn.y * sn.y; S[2] -= f * sn.z * sn.z;
            S[3] -= f * sn.x * sn.y; S[4] -= f * sn.x * sn.z; S[5] -= f * sn.y * sn.z;
        };
        const auto unit = [&](int k) {
            V3x4 p = zero3();
            if (k < m) p = p + bay[k].e * bay[k].share;
            if (k > 0) p = p - bay[k - 1].e * bay[k - 1].share;
            return p;
        };
        F4 C[6], E[6], G[6], T[9];
        block(-1, C);
        for (int k = 0; k <= b + 1; ++k) {
            if (k == a) for (int i = m; i > b + 1; --i) {  // the other end first
                Bay<R>& P = bay[i];
                F4 back[6], front[6], H[6], U[9];
                block(i, back); block(i - 1, front);
                for (int c = 0; c < 6; ++c) H[c] = back[c] + front[c];
                P.y[0] = load(i, 0); P.z = unit(i);
                if (i < m) { fold(back, bay[i + 1].S, H, U); P.y[0] = P.y[0] + carry(U, bay[i + 1].y[0]); P.z = P.z + carry(U, bay[i + 1].z); }
                invert(P, H);
            }
            Bay<R>& P = bay[k];
            block(k, E);
            for (int c = 0; c < 6; ++c) G[c] = C[c] + E[c];
            if (k > 0) { fold(C, bay[k - 1].S, G, T); for (int c = 0; c < 9; ++c) P.T[c] = T[c]; }
            P.y[0] = load(k, 0);
            if (k > 0) P.y[0] = P.y[0] + carry(T, bay[k - 1].y[0]);
            if (k < a) { P.z = unit(k); if (k > 0) P.z = P.z + carry(T, bay[k - 1].z); }
            else for (int j = 1; j <= R; ++j) {
                P.y[j] = load(k, j);
                if (k > 0) P.y[j] = P.y[j] + carry(T, k > a ? bay[k - 1].y[j] : bay[k - 1].z * bay[a].lam[j]);
            }
            if (k == b + 1 && k < m) {
                const Bay<R>& N = bay[k + 1];
                fold(E, N.S, G, T);
                P.y[0] = P.y[0] + carry(T, N.y[0]);
                for (int j = 1; j <= R; ++j) P.y[j] = P.y[j] + carry(T, N.z * bay[b].lam[j]);
            }
            invert(P, G);
            for (int c = 0; c < 6; ++c) C[c] = E[c];
        }
        for (int k = b + 1; k >= a; --k) for (int j = 0; j <= R; ++j) {
            V3x4 d = times(bay[k].S, bay[k].y[j]);
            if (k <= b) {
                const F4* N = bay[k + 1].T;
                const V3x4 v = bay[k + 1].D[j];
                d = d + V3x4{N[0] * v.x + N[3] * v.y + N[6] * v.z, N[1] * v.x + N[4] * v.y + N[7] * v.z, N[2] * v.x + N[5] * v.y + N[8] * v.z};
            }
            bay[k].D[j] = d;
        }
    }

    // ---- what the bound ones hand to the bodies: the pull of the threads less their own change of motion
    for (int k = lo; k <= hi; ++k) {
        const Bay<R>& P = bay[k];
        int mine[4];
        double* to[4] = {};
        bool some = false;
        for (int l = 0; l < 4; ++l) {
            const int i = particleOf(s, g, k, l);
            mine[l] = i < 0 ? -1 : o.boundOf[size_t(i)];
            if (mine[l] >= 0 && !counts(o.bound[size_t(mine[l])])) mine[l] = -1;
            if (mine[l] < 0) continue;
            some = true;
            const int on = o.bound[size_t(mine[l])].proxy;
            if (on == body) { to[l] = out.K; continue; }
            size_t j = 0;
            while (j < out.others.size() && out.others[j].on != on) ++j;
            if (j == out.others.size()) out.others.push_back({on, body, {}});
        }
        if (!some) continue;
        for (int l = 0; l < 4; ++l) if (mine[l] >= 0 && !to[l])  // (they no longer move in memory)
            for (Between& q : out.others) if (q.on == o.bound[size_t(mine[l])].proxy) to[l] = q.K;
        for (int j = 0; j <= R; ++j) {
            const auto moves = [&](int i) { return bay[i].u[j] + bay[i].D[j]; };
            const V3x4 here = moves(k), f4 = pushOf(k, j) - bent(k, k > 0 ? moves(k - 1) : here, here, k < m ? moves(k + 1) : here) - here * P.m;
            alignas(16) float t[3][4];
            store(t[0], f4.x); store(t[1], f4.y); store(t[2], f4.z);
            for (int l = 0; l < 4; ++l) {
                if (mine[l] < 0) continue;
                const Vec3 f{t[0][l], t[1][l], t[2][l]}, c = cross(o.bound[size_t(mine[l])].r, f);
                const double w[6] = {double(f.x), double(f.y), double(f.z), double(c.x), double(c.y), double(c.z)};
                if (j == 0) { if (to[l] == out.K) for (int i = 0; i < 6; ++i) out.F[i] += w[i]; continue; }
                for (int i = 0; i < 6; ++i) to[l][i * 6 + j - 1] -= w[i];
                if constexpr (R == 3) {  // turns about x, y, z: axis cross r, along this axis
                    const double x = double(lever[l].x), y = double(lever[l].y), z = double(lever[l].z), turn[3][3] = {{0, z, -y}, {-z, 0, x}, {y, -x, 0}};
                    for (int c2 = 0; c2 < 3; ++c2) for (int i = 0; i < 6; ++i) to[l][i * 6 + 3 + c2] -= turn[j - 1][c2] * w[i];
                }
            }
        }
    }
}

// body: the bound particles of this proxy get the unit motions. Everybody's known motion is bound.u.
template <int R>
void solveLines(Object& o, ChainSet& s, const ChainGroup& g, bool crossed, float h, int body, Bay<R>* bay, BodySum* out) {
    const int m = g.points - 1, none = int(o.x.size()) - 1;
    const EdgeLanes* edge = &s.edges[size_t(g.edges)];
    float *longer = &s.longer[size_t(g.edges) * 4], *pull = s.pull.empty() ? nullptr : &s.pull[size_t(g.edges) * 4];
    const float ih2 = 1.0f / (h * h), damp = s.relax / (s.relax + h);
    const F4 O = zero(), one = splat(1), tiny = splat(1e-12f), least = splat(1e-20f), four = splat(4);
    const F4 k0 = splat(ih2 * (1 - damp)), k1 = splat(ih2 * s.slackening), keep = splat(damp);

    bool leads = R > 0;         // the first of the bodies on these lines keeps the notes
    for (int k = 0; k <= m; ++k) {
        Bay<R>& P = bay[k];
        alignas(16) float a[4][4], t[4], other[4] = {};
        int on[4];
        bool held = false;
        for (int l = 0; l < 4; ++l) {
            int i = particleOf(s, g, k, l);
            if (i < 0) i = none;
            const size_t j = size_t(i);
            a[0][l] = o.x[j]; a[1][l] = o.y[j]; a[2][l] = o.z[j]; a[3][l] = o.w[j];
            on[l] = o.boundOf[j];
            held = held || on[l] >= 0;
            t[l] = o.held[j] ? 0.0f : o.w[j];
            if (crossed && i != none && on[l] < 0 && !o.held[j]) other[l] = crossing(o, s, i);
        }
        P.x = {load(a[0]), load(a[1]), load(a[2])};
        P.w = load(a[3]);
        P.m = maskz(P.w > O, one / max(P.w, least));
        P.other = load(other);
        P.n = zero3();
        P.yields = O;
        for (V3x4& v : P.u) v = zero3();
        if (held) {
            alignas(16) float n[3][4] = {}, u[R + 1][3][4] = {}, yields[4] = {};
            for (int l = 0; l < 4; ++l) {
                if (on[l] < 0) continue;
                const Bound& b = o.bound[size_t(on[l])];
                if (!o.held[size_t(b.particle)]) t[l] = b.wt;
                yields[l] = b.yields;
                n[0][l] = b.n.x; n[1][l] = b.n.y; n[2][l] = b.n.z;
                u[0][0][l] = b.u.x; u[0][1][l] = b.u.y; u[0][2][l] = b.u.z;
                if constexpr (R > 0) {
                    leads = leads && !(b.yields > 0 && b.proxy < body);
                    if (b.proxy != body) continue;
                    for (int c = 0; c < 3; ++c) u[1 + c][c][l] = 1;
                    if constexpr (R > 3) {
                        u[4][1][l] = -b.r.z; u[4][2][l] = b.r.y;   // x axis cross r
                        u[5][0][l] = b.r.z; u[5][2][l] = -b.r.x;
                        u[6][0][l] = -b.r.y; u[6][1][l] = b.r.x;
                    }
                }
            }
            P.n = {load(n[0]), load(n[1]), load(n[2])};
            P.yields = load(yields);
            for (int j = 0; j <= R; ++j) P.u[j] = {load(u[j][0]), load(u[j][1]), load(u[j][2])};
        }
        P.wt = load(t);
    }
    const float bend = s.bend * ih2;
    if constexpr (R == 0) if (s.bend > 0) {              // a -> 2b <- c, only what is not bound
        const F4 two = splat(2), give = splat(bend);
        for (int c = 1; c <= 3; ++c) for (int k = c; k + 1 <= m; k += 3) {
            Bay<R> &A = bay[k - 1], &B = bay[k], &C = bay[k + 1];
            const M4 whole = (loadu(edge[k - 1].rest) >= O) & (loadu(edge[k].rest) >= O);
            const auto free = [&](const Bay<R>& p) { return select(p.wt == p.w, p.w, O); };
            const F4 a = free(A), b = free(B), d = free(C), q = maskz(whole & (a + b + d > O), one / max(a + four * b + d + give, tiny));
            const M4 all = (a > O) & (b > O) & (d > O);  // or momentum would be lost
            const V3x4 v = (A.x - B.x * two + C.x) * maskz(all, q);
            A.x = A.x - v * a; B.x = B.x + v * (b * two); C.x = C.x - v * d;
        }
    }

    // ---- lengths; again if edges that hardly push were counted on, see stretchChain
    for (int k = 0; k <= m; ++k) {
        Bay<R>& P = bay[k];
        P.cut = O;
        if (k == m) break;
        const V3x4 d = bay[k + 1].x - P.x;
        P.len = sqrt(dot(d, d));
        P.e = d * maskz(loadu(edge[k].rest) >= O, one / max(P.len, tiny));
        P.late = O;
        if constexpr (R == 0) P.late = maskz(loadu(&s.seen[size_t(g.edges + k) * 4]) <= O, P.yields + bay[k + 1].yields);
    }
    for (int pass = 0; pass < 6; ++pass) {
    for (int k = 0; k < m; ++k) {
        Bay<R> &A = bay[k], &B = bay[k + 1];
        const F4 rest = loadu(edge[k].rest), soft = loadu(edge[k].k);
        const M4 on = rest >= O;
        const F4 len = A.len;
        const auto along = [&](const Bay<R>& p, V3x4 a, V3x4 b) { return p.wt * (dot(a, b) - dot(a, p.n) * dot(b, p.n)); };
        // where the point goes with the body, less what its own inertia holds back while it slides
        const auto goes = [&](const Bay<R>& p, int j) { return p.u[j] - across(p.n, p.u[j]) * (p.wt * p.m); };
        const F4 sum = along(A, A.e, A.e) + along(B, A.e, A.e), off = k > 0 ? along(A, bay[k - 1].e, A.e) : O;
        A.q = k > 0 ? off * bay[k - 1].inv : O;
        A.dia = sum + soft * k0 + A.late;
        A.inv = maskz((A.cut <= O) & on & (sum + soft > O), one / max(A.dia - off * A.q, tiny));
        const F4 c = maskz(on, len - rest - keep * load(longer + 4 * k));
        A.off = off;
        A.c = c + dot(A.e, goes(B, 0) - goes(A, 0));
        A.r[0] = A.c + (k > 0 ? A.q * bay[k - 1].r[0] : O);
        if (pass > 0 && k > 0) A.r[0] = A.r[0] + off * maskz(bay[k - 1].cut > O, bay[k - 1].low);
        const F4 all = sum + A.yields + B.yields;  // or a pressed edge would kick the bodies apart
        A.low = min(c, O) / max(all + max(soft * k1, four * all), tiny);
    }
    F4 lam = O, wrong = O, some = O;
    for (int k = m - 1; k >= 0; --k) {
        Bay<R>& A = bay[k];
        const F4 raw = A.r[0] * A.inv + (k + 1 < m ? bay[k + 1].q * lam : O);
        const M4 cut = (A.cut > O) | (raw < A.low);
        wrong = max(wrong, maskz(A.cut <= O, (A.low - raw) * (A.w + bay[k + 1].w) / max(abs(loadu(edge[k].rest)), tiny)));
        lam = select(cut, A.low, raw);
        A.cut = maskz(cut, one);
        A.lam[0] = lam;
        some = max(some, A.cut);
    }
    if (any(some > O)) for (int k = 0; k < m; ++k) {
        Bay<R>& A = bay[k];
        const F4 want = (A.c + (k > 0 ? A.off * bay[k - 1].lam[0] : O) + (k + 1 < m ? bay[k + 1].off * bay[k + 1].lam[0] : O)) / max(A.dia, tiny);
        const M4 pulls = (A.cut > O) & (want > A.low);
        wrong = max(wrong, maskz(pulls, (want - A.low) * (A.w + bay[k + 1].w) / max(abs(loadu(edge[k].rest)), tiny)));
        A.cut = select(pulls, O, A.cut);
    }
    if (!any(wrong > splat(0.2f))) break;
    }
    if (leads) for (int k = 0; k < m; ++k) store(&s.seen[size_t(g.edges + k) * 4], max(bay[k].lam[0], O));
    for (int k = 0; k < m; ++k) bay[k].stiff = max(bay[k].lam[0], O) / max(loadu(edge[k].rest), tiny);

    // A line that is hardly taut does without its stiffness, like in stretchChain.
    F4 tight = O;
    for (int k = 0; k <= m; ++k) tight = max(tight, bay[k].wt * ((k < m ? bay[k].stiff : O) + (k > 0 ? bay[k - 1].stiff : O)));
    const bool taut = any(tight > splat(0.25f));
    if (!taut) for (int k = 0; k < m; ++k) bay[k].stiff = O;
    if constexpr (R > 0) { respond<R>(o, s, g, body, bay, taut, *out); return; }

    // ---- motion, with the stiffness across the line: S D = push - stiffness * u, block by block
    const auto pushOf = [&](int k, int j) {
        V3x4 p = zero3();
        if (k < m) p = p + bay[k].e * bay[k].lam[j];
        if (k > 0) p = p - bay[k - 1].e * bay[k - 1].lam[j];
        return p;
    };
    const auto turned = [&](int k, int j, bool whole) {   // stiffness * u, or * (u + D)
        const auto of = [&](int i) { return whole ? bay[i].u[j] + bay[i].D[j] : bay[i].u[j]; };
        V3x4 p = zero3();
        if (k < m) p = p + across(bay[k].e, of(k) - of(k + 1)) * bay[k].stiff;
        if (k > 0) p = p + across(bay[k - 1].e, of(k) - of(k - 1)) * bay[k - 1].stiff;
        return p;
    };
    if (!taut) for (int k = 0; k <= m; ++k) {
        Bay<R>& P = bay[k];
        const F4 z = P.wt / (one + P.wt * P.other);
        for (int j = 0; j <= R; ++j) P.D[j] = across(P.n, pushOf(k, j) - across(P.n, P.u[j]) * P.m) * z;
    }
    F4 C[6] = {O, O, O, O, O, O};
    if (taut) for (int k = 0; k <= m; ++k) {
        Bay<R>& P = bay[k];
        F4 E[6] = {O, O, O, O, O, O};
        if (k < m) {
            const V3x4 e = P.e;
            const F4 f = P.stiff;
            E[0] = f * (one - e.x * e.x); E[1] = f * (one - e.y * e.y); E[2] = f * (one - e.z * e.z);
            E[3] = O - f * e.x * e.y; E[4] = O - f * e.x * e.z; E[5] = O - f * e.y * e.z;
        }
        const V3x4 c0{C[0], C[3], C[4]}, c1{C[3], C[1], C[5]}, c2{C[4], C[5], C[2]};
        V3x4 t0 = zero3(), t1 = t0, t2 = t0;
        if (k > 0) { const F4* S = bay[k - 1].S; t0 = times(S, c0); t1 = times(S, c1); t2 = times(S, c2); }
        // everything times wt, so that the numbers are about 1; a fixed point has wt = 0 and does not move
        const F4 z = P.wt;
        const F4 free = one + z * P.other;
        const F4 a[6] = {free + z * (C[0] + E[0] - dot(c0, t0)), free + z * (C[1] + E[1] - dot(c1, t1)), free + z * (C[2] + E[2] - dot(c2, t2)),
                         z * (C[3] + E[3] - dot(c0, t1)), z * (C[4] + E[4] - dot(c0, t2)), z * (C[5] + E[5] - dot(c1, t2))};
        const F4 i0 = a[1] * a[2] - a[5] * a[5], i3 = a[4] * a[5] - a[3] * a[2], i4 = a[3] * a[5] - a[4] * a[1];
        const F4 det = z / max(a[0] * i0 + a[3] * i3 + a[4] * i4, least);
        F4* S = P.S;
        S[0] = i0 * det; S[3] = i3 * det; S[4] = i4 * det;
        S[1] = (a[0] * a[2] - a[4] * a[4]) * det; S[5] = (a[3] * a[4] - a[0] * a[5]) * det; S[2] = (a[0] * a[1] - a[3] * a[3]) * det;
        const V3x4 sn = times(S, P.n);                       // never along the normal
        const F4 nn = dot(sn, P.n), f = maskz(nn > O, one / max(nn, least));
        S[0] -= f * sn.x * sn.x; S[1] -= f * sn.y * sn.y; S[2] -= f * sn.z * sn.z;
        S[3] -= f * sn.x * sn.y; S[4] -= f * sn.x * sn.z; S[5] -= f * sn.y * sn.z;
        P.T[0] = t0.x; P.T[1] = t0.y; P.T[2] = t0.z; P.T[3] = t1.x; P.T[4] = t1.y; P.T[5] = t1.z; P.T[6] = t2.x; P.T[7] = t2.y; P.T[8] = t2.z;
        for (int j = 0; j <= R; ++j) {
            V3x4 y = pushOf(k, j) - turned(k, j, false) - across(P.n, P.u[j]) * P.m;
            if (k > 0) { const V3x4 b = bay[k - 1].y[j]; y = y + V3x4{dot(t0, b), dot(t1, b), dot(t2, b)}; }
            P.y[j] = y;
        }
        for (int j = 0; j < 6; ++j) C[j] = E[j];
    }
    if (taut) for (int k = m; k >= 0; --k) {
        Bay<R>& P = bay[k];
        for (int j = 0; j <= R; ++j) {
            V3x4 d = times(P.S, P.y[j]);
            if (k < m) {
                const F4* T = bay[k + 1].T;
                const V3x4 v = bay[k + 1].D[j];
                d = d + V3x4{T[0] * v.x + T[3] * v.y + T[6] * v.z, T[1] * v.x + T[4] * v.y + T[7] * v.z, T[2] * v.x + T[5] * v.y + T[8] * v.z};
            }
            P.D[j] = d;
        }
    }
    if constexpr (R == 0) for (int k = 0; k < m; ++k) {
        const F4 lam = bay[k].lam[0];
        float* e = longer + 4 * k;
        store(e, maskz(lam > O, loadu(edge[k].k) * k0 * lam + keep * load(e)));
        if (pull) store(pull + 4 * k, load(pull + 4 * k) + lam);
    }

    if constexpr (R == 0) {
        const size_t me = size_t(&g - s.groups.data());
        V3x4 sum = zero3();
        const bool note = taut || s.taut[me];
        s.taut[me] = taut;
        for (int k = 0; k <= m; ++k) {
            sum = sum + bay[k].D[0] * bay[k].other;
            if (!note) continue;
            alignas(16) float t[4];
            store(t, (k > 0 ? bay[k - 1].stiff : O) + (k < m ? bay[k].stiff : O));
            for (int l = 0; l < 4; ++l) { const int p = particleOf(s, g, k, l); if (p >= 0) s.across[size_t(p)] = t[l]; }
        }
        alignas(16) float t[3][4];
        store(t[0], sum.x); store(t[1], sum.y); store(t[2], sum.z);
        s.lost[me] = {t[0][0] + t[0][1] + t[0][2] + t[0][3], t[1][0] + t[1][1] + t[1][2] + t[1][3], t[2][0] + t[2][1] + t[2][2] + t[2][3]};
    }

    // ---- what the bound ones hand to the body: the pull of the threads less their own change of motion
    for (int k = 0; k <= m; ++k) {
        const Bay<R>& P = bay[k];
        alignas(16) float t[3][4];
        const auto forceOf = [&](int j) {
            const V3x4 f = pushOf(k, j) - turned(k, j, true) - (P.u[j] + P.D[j]) * P.m;
            store(t[0], f.x); store(t[1], f.y); store(t[2], f.z);
        };
        if constexpr (R == 0) {
            const V3x4 x = P.x + P.u[0] + P.D[0];
            alignas(16) float to[3][4];
            store(to[0], x.x); store(to[1], x.y); store(to[2], x.z);
            bool known = false;
            for (int l = 0; l < 4; ++l) {
                const int i = particleOf(s, g, k, l);
                if (i < 0) continue;
                const int b = o.boundOf[size_t(i)], pin = o.held[size_t(i)] - 1;
                if (b >= 0 || pin >= 0) {
                    if (!known) { known = true; forceOf(0); }
                    const Vec3 f{t[0][l], t[1][l], t[2][l]};
                    if (b >= 0) {
                        Bound& p = o.bound[size_t(b)];
                        p.P += f;
                        if (p.fixed) p.start += Vec3{to[0][l], to[1][l], to[2][l]} - at(o, i);  // its inertia is in f already
                    } else o.pins[size_t(pin)].push += f;
                }
                if (pin < 0 || b >= 0) setAt(o, i, {to[0][l], to[1][l], to[2][l]});
            }
        }
    }
}

// (A + K) q = f, A symmetric positive definite: 6 x 6, no pivoting.
bool solve6(double* A, double* f) {
    for (int i = 0; i < 6; ++i) {
        if (!(A[i * 7] > 0)) return false;
        const double d = 1.0 / A[i * 7];
        for (int j = i + 1; j < 6; ++j) {
            const double k = A[j * 6 + i] * d;
            for (int c = i; c < 6; ++c) A[j * 6 + c] -= k * A[i * 6 + c];
            f[j] -= k * f[i];
        }
    }
    for (int i = 5; i >= 0; --i) {
        for (int c = i + 1; c < 6; ++c) f[i] -= A[i * 6 + c] * f[c];
        f[i] /= A[i * 7];
    }
    return true;
}
// Mass and inertia of a body on the diagonal of a 6x6 system; a locked axis is as heavy as the world.
void addMass(double* A, const Proxy& b) {
    const auto inertia = [](float inv) { return 1.0f / maxf(inv, 1e-9f); };
    const Sym3 I = turnedDiagonal(b.R, {inertia(b.invI.x), inertia(b.invI.y), inertia(b.invI.z)});
    const float it[9] = {I.xx, I.xy, I.xz, I.xy, I.yy, I.yz, I.xz, I.yz, I.zz}, open[3] = {b.open.x, b.open.y, b.open.z};
    for (int i = 0; i < 3; ++i) A[i * 7] += open[i] > 0 ? double(inertia(b.invMass)) : 1e12;
    for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) A[(i + 3) * 6 + j + 3] += double(it[i * 3 + j]);
    for (int i = 0; i < 3; ++i) if ((b.lockTurn >> i) & 1) A[(i + 3) * 7] += 1e12;
}

// q += A^-1 f for all the bodies of a set of lines: alone directly, together by conjugate gradients,
// preconditioned with every body for itself. A few lines between them make few different eigenvalues.
void moveTogether(Mover* m, size_t n, const std::vector<Between>& betweens) {
    const auto alone = [](const Mover& b, const double* from, double* to) {
        double A[36];
        std::copy(b.A, b.A + 36, A);
        std::copy(from, from + 6, to);
        if (!solve6(A, to)) std::fill(to, to + 6, 0.0);
    };
    if (betweens.empty()) {
        for (size_t k = 0; k < n; ++k) { alone(m[k], m[k].f, m[k].z); for (int i = 0; i < 6; ++i) m[k].q[i] += m[k].z[i]; }
        return;
    }
    const auto find = [&](int proxy) { size_t k = 0; while (m[k].proxy != proxy) ++k; return k; };
    double rz = 0;
    for (size_t k = 0; k < n; ++k) {
        Mover& b = m[k];
        alone(b, b.f, b.z);
        for (int i = 0; i < 6; ++i) { b.r[i] = b.f[i]; b.p[i] = b.z[i]; rz += b.r[i] * b.z[i]; }
    }
    const double enough = 1e-16 * rz;
    for (size_t round = 0; round < 12 * n && round < 100 && rz > enough && rz > 0; ++round) {
        for (size_t k = 0; k < n; ++k) for (int i = 0; i < 6; ++i) {
            m[k].Ap[i] = 0;
            for (int j = 0; j < 6; ++j) m[k].Ap[i] += m[k].A[i * 6 + j] * m[k].p[j];
        }
        for (const Between& b : betweens) {
            Mover &on = m[find(b.on)], &by = m[find(b.by)];
            for (int i = 0; i < 6; ++i) for (int j = 0; j < 6; ++j) { on.Ap[i] += b.K[i * 6 + j] * by.p[j]; by.Ap[j] += b.K[i * 6 + j] * on.p[i]; }
        }
        double pAp = 0, next = 0;
        for (size_t k = 0; k < n; ++k) for (int i = 0; i < 6; ++i) pAp += m[k].p[i] * m[k].Ap[i];
        if (!(pAp > 0)) break;
        const double a = rz / pAp;
        for (size_t k = 0; k < n; ++k) {
            for (int i = 0; i < 6; ++i) { m[k].q[i] += a * m[k].p[i]; m[k].r[i] -= a * m[k].Ap[i]; }
            alone(m[k], m[k].r, m[k].z);
            for (int i = 0; i < 6; ++i) next += m[k].r[i] * m[k].z[i];
        }
        for (size_t k = 0; k < n; ++k) for (int i = 0; i < 6; ++i) m[k].p[i] = m[k].z[i] + next / rz * m[k].p[i];
        rz = next;
    }
}

}  // namespace

// Whether the body holds each of these lines at one point only.
static bool atOnePoint(const Object& o, const ChainSet& s, const ChainGroup& g, int body) {
    bool has[4] = {};
    for (int k = 0; k < g.points; ++k) for (int l = 0; l < 4; ++l) {
        const int i = particleOf(s, g, k, l), b = i < 0 ? -1 : o.boundOf[size_t(i)];
        if (b < 0 || o.bound[size_t(b)].proxy != body) continue;
        if (has[l]) return false;
        has[l] = true;
    }
    return true;
}

size_t baySize(int points) { return (size_t(points) + 1) * (sizeof(Bay<6>) / sizeof(float)); }

// The lines of a set that hold particles bound to a body that can move.
void solveBound(Object& o, ChainSet& s, bool crossed, const Step& st, float h, const Runner& run, std::vector<LineScratch>& scratch) {
    std::vector<Proxy>& proxies = *st.proxies;
    // who pulls at which lines
    o.lines.clear();
    for (const Bound& b : o.bound) {
        const int g = s.groupOf[size_t(b.particle)];
        if (g >= 0 && s.heavy[size_t(g)] == 2) o.lines.push_back({b.proxy, g});
    }
    std::sort(o.lines.begin(), o.lines.end(), [](const Pair& a, const Pair& b) { return a.a != b.a ? a.a < b.a : a.b < b.b; });
    o.lines.erase(std::unique(o.lines.begin(), o.lines.end(), [](const Pair& a, const Pair& b) { return a.a == b.a && a.b == b.b; }), o.lines.end());
    if (o.lines.empty()) return;
    s.seen.resize(s.longer.size());
    o.lineGroups.clear();
    for (const Pair& p : o.lines) o.lineGroups.push_back(p.b);
    std::sort(o.lineGroups.begin(), o.lineGroups.end());
    const bool shared = std::adjacent_find(o.lineGroups.begin(), o.lineGroups.end()) != o.lineGroups.end();
    o.lineGroups.erase(std::unique(o.lineGroups.begin(), o.lineGroups.end()), o.lineGroups.end());

    // The motion of all the bodies together. Which edges are slack depends on it: with more than one
    // body on a line it is worth a second look.
    for (Bound& p : o.bound) if (proxies[size_t(p.proxy)].dynamic) p.u = {};
    for (int pass = 0; pass < (shared ? 2 : 1); ++pass) {
        size_t movers = 0;
        o.betweens.clear();
        for (size_t first = 0; first < o.lines.size();) {
            size_t last = first;
            const int body = o.lines[first].a;
            while (last < o.lines.size() && o.lines[last].a == body) ++last;
            if (proxies[size_t(body)].dynamic) {
                const int count = int(last - first);
                if (int(o.sums.size()) < count) o.sums.resize(size_t(count));
                run.chunks(count, 1, [&](int c, int, int, int worker) {
                    BodySum& sum = o.sums[size_t(c)];
                    std::fill(sum.K, sum.K + 36, 0.0);
                    std::fill(sum.F, sum.F + 6, 0.0);
                    sum.others.clear();
                    const ChainGroup& g = s.groups[size_t(o.lines[first + size_t(c)].b)];
                    float* room = scratch[size_t(worker)].bay.data();
                    if (atOnePoint(o, s, g, body)) solveLines<3>(o, s, g, crossed, h, body, reinterpret_cast<Bay<3>*>(room), &sum);
                    else solveLines<6>(o, s, g, crossed, h, body, reinterpret_cast<Bay<6>*>(room), &sum);
                });
                if (movers == o.movers.size()) o.movers.emplace_back();
                Mover& m = o.movers[movers++];
                if (pass == 0) m = {};
                m.proxy = body;
                std::fill(m.A, m.A + 36, 0.0);
                std::fill(m.M, m.M + 36, 0.0);
                std::fill(m.f, m.f + 6, 0.0);
                addMass(m.M, proxies[size_t(body)]);
                const size_t own = o.betweens.size();
                for (int c = 0; c < count; ++c) {
                    const BodySum& sum = o.sums[size_t(c)];
                    for (int i = 0; i < 36; ++i) m.A[i] += sum.K[i];
                    for (int i = 0; i < 6; ++i) m.f[i] += sum.F[i];
                    for (const Between& b : sum.others) {
                        if (b.on < body || !proxies[size_t(b.on)].dynamic) continue;  // the other half is the same
                        size_t j = own;
                        while (j < o.betweens.size() && o.betweens[j].on != b.on) ++j;
                        if (j == o.betweens.size()) o.betweens.push_back(b);
                        else for (int i = 0; i < 36; ++i) o.betweens[j].K[i] += b.K[i];
                    }
                }
                for (int i = 0; i < 6; ++i) for (int j = 0; j < i; ++j) m.A[i * 6 + j] = m.A[j * 6 + i] = 0.5 * (m.A[i * 6 + j] + m.A[j * 6 + i]);
                for (int i = 0; i < 36; ++i) m.A[i] += m.M[i];
                for (int i = 0; i < 6; ++i) for (int j = 0; j < 6; ++j) m.f[i] -= m.M[i * 6 + j] * m.q[j];
            }
            first = last;
        }
        moveTogether(o.movers.data(), movers, o.betweens);
        for (size_t k = 0; k < movers; ++k) {
            const Mover& m = o.movers[k];
            const Vec3 move{float(m.q[0]), float(m.q[1]), float(m.q[2])}, turn{float(m.q[3]), float(m.q[4]), float(m.q[5])};
            for (Bound& p : o.bound) if (p.proxy == m.proxy) p.u = move + cross(turn, p.r);
        }
    }
    for (Bound& b : o.bound) if (!b.fixed) b.P = {};
    run.chunks(int(o.lineGroups.size()), 1, [&](int c, int, int, int worker) {
        solveLines<0>(o, s, s.groups[size_t(o.lineGroups[size_t(c)])], crossed, h, -1, reinterpret_cast<Bay<0>*>(scratch[size_t(worker)].bay.data()), nullptr);
    });
    handOver(o, st, h);
}

static Vec3 roundNormal(const Object& o, const Proxy& body, int round, Vec3 x, Vec3 n) {
    const Vec3 d = fromAxis(o.near[size_t(round)], body, between(o.origin, body.x), x);
    return dot(d, n) > 0.1f * length(d) ? normalize(d) : n;
}

// The bodies get b.P / h and move; the levers follow.
// turn: the normals follow; not while shares of the mass are out that were cut along the old ones.
void handOver(Object& o, const Step& st, float h, bool turn) {
    std::vector<Proxy>& proxies = *st.proxies;
    const float ih = 1.0f / h;
    for (Bound& b : o.bound) {
        if (b.fixed) continue;
        Proxy& body = proxies[size_t(b.proxy)];
        const Vec3 J = b.P * ih;
        b.J += J;
        if (!body.moves()) continue;
        body.dJ += J;
        body.dL += cross(b.r, J);
    }
    for (const Bound& b : o.bound) {
        Proxy& body = proxies[size_t(b.proxy)];
        if (b.fixed || !body.moves() || (body.dJ.x == 0 && body.dJ.y == 0 && body.dJ.z == 0)) continue;
        push(body, body.dJ, body.dL, h);
        body.dJ = body.dL = {};
    }
    for (Bound& b : o.bound) {
        if (b.fixed) continue;
        const Proxy& body = proxies[size_t(b.proxy)];
        b.P = b.u = {};
        b.r = at(o, b.particle) - between(o.origin, body.x);
        if (turn && b.round >= 0) b.n = roundNormal(o, body, b.round, at(o, b.particle), b.n);
    }
}

// The drag of crossing lines holds particles back as if the space did. The sum goes to what holds the
// thing: the pins of the world; without them everything that moves along is shifted alike.
void giveBack(Object& o, const ChainSet& s, const Step& st, float h) {
    Vec3 sum;
    for (const Vec3& v : s.lost) sum += v;
    if (sum.x == 0 && sum.y == 0 && sum.z == 0) return;
    float pull = 0;
    for (const Pin& p : o.pins) if (p.proxy < 0) pull += length(p.push);
    if (pull > 0) {
        for (Pin& p : o.pins) if (p.proxy < 0) p.push += sum * (length(p.push) / pull);
        return;
    }
    std::vector<Proxy>& proxies = *st.proxies;
    // o.mass is that of all particles; held ones do not move, and those that stick to a fixed body
    float mass = o.mass;
    for (const Pin& p : o.pins) if (o.boundOf[size_t(p.particle)] < 0 && o.w[size_t(p.particle)] > 0) mass -= 1.0f / o.w[size_t(p.particle)];
    for (const Bound& b : o.bound) if (b.fixed && !(b.wt > 0)) mass -= 1.0f / o.w[size_t(b.particle)];
    const auto bodies = [&](auto&& f) {   // each once
        for (size_t k = 0; k < o.bound.size(); ++k) {
            Proxy& b = proxies[size_t(o.bound[k].proxy)];
            bool first = b.dynamic && b.invMass > 0 && b.open.x * b.open.y * b.open.z > 0;
            for (size_t j = 0; j < k && first; ++j) first = o.bound[j].proxy != o.bound[k].proxy;
            if (first) f(b);
        }
    };
    bodies([&](Proxy& b) { mass += 1.0f / b.invMass; });
    if (!(mass > 1e-6f * o.mass)) return;
    const Vec3 d = sum * (1.0f / mass);
    float *X = o.x.data(), *Y = o.y.data(), *Z = o.z.data();
    const float* W = o.ws.data();
    const V3x4 all = splat3(d.x, d.y, d.z);
    for (int i = 0; i < o.n; i += 4) {
        const M4 on = load(W + i) > zero();
        store(X + i, load(X + i) + maskz(on, all.x)); store(Y + i, load(Y + i) + maskz(on, all.y)); store(Z + i, load(Z + i) + maskz(on, all.z));
    }
    for (Bound& b : o.bound) if (b.fixed && b.wt > 0) {  // it gives way as far as it can slide
        const Vec3 go = (d - b.n * dot(d, b.n)) * (b.wt / o.w[size_t(b.particle)]);
        setAt(o, b.particle, at(o, b.particle) - d + go);
        b.start += go;
    }
    bodies([&](Proxy& b) { push(b, d * (1.0f / (b.invMass * h)), {}, h); });
}

// ---------------------------------------------------------------- before and after

// A body that does not give way (static, driven, asleep) needs no common solve. Its particles are
// ordinary points of their lines that can only slide, W = wt (1 - n n^T), or not move at all. What the
// lines put on them is summed up in Object::fx .. and is settled once, in passLoads.

// What is bound to a body moves with it, or drags along it. Bound::away: how far the particle has gone from
// where the body holds it; stick: 1 held along the surface, too, 0 free there. The motion q of the body that
// takes up all their momentum: (K + sum G^T C G) q = sum G^T C away, G: motion at the particle, C: mass that is
// held. One after the other the body would get the push of a particle as if it were alone, and one lighter
// than the particle would answer with more than it got.
// (Fixed ones need no q; they are done one by one.)
static void weld(Object& o, const std::vector<Proxy>& proxies) {
    const auto held = [&](const Bound& b, Vec3 v) {  // C v
        const Vec3 up = b.n * dot(v, b.n);
        return (b.pin >= 0 ? v : up + (v - up) * b.stick) * (1.0f / o.w[size_t(b.particle)]);
    };
    for (size_t k = 0; k < o.bound.size(); ++k) {
        if (o.bound[k].fixed) continue;
        const int proxy = o.bound[k].proxy;
        const Proxy& body = proxies[size_t(proxy)];
        bool first = true;
        for (size_t j = 0; j < k && first; ++j) first = o.bound[j].proxy != proxy;
        if (!first) continue;
        double A[36] = {}, q[6] = {};
        if (body.dynamic) {
            addMass(A, body);
            for (const Bound& b : o.bound) {
                if (b.proxy != proxy) continue;
                for (int c = 0; c < 6; ++c) {
                    const Vec3 e{c % 3 == 0 ? 1.0f : 0.0f, c % 3 == 1 ? 1.0f : 0.0f, c % 3 == 2 ? 1.0f : 0.0f}, f = held(b, c < 3 ? e : cross(e, b.r)), t = cross(b.r, f);
                    const float v[6] = {f.x, f.y, f.z, t.x, t.y, t.z};
                    for (int i = 0; i < 6; ++i) A[i * 6 + c] += double(v[i]);
                }
                const Vec3 f = held(b, b.away), t = cross(b.r, f);
                const float v[6] = {f.x, f.y, f.z, t.x, t.y, t.z};
                for (int i = 0; i < 6; ++i) q[i] += double(v[i]);
            }
            if (!solve6(A, q)) std::fill(q, q + 6, 0.0);
        }
        const Vec3 move{float(q[0]), float(q[1]), float(q[2])}, turn{float(q[3]), float(q[4]), float(q[5])};
        for (Bound& b : o.bound) {
            if (b.proxy != proxy) continue;
            b.P = held(b, b.away - move - cross(turn, b.r));
            setAt(o, b.particle, at(o, b.particle) - b.P * o.w[size_t(b.particle)]);
        }
    }
}

void takeLoads(Object& o, const Step& s, float h) {
    std::vector<Proxy>& proxies = *s.proxies;
    o.bound.clear();
    // On what does not give way solveLine takes the pull along and across a line apart, which is three times as fast. A rope
    // pulled some percent tighter than its way over a post is long shakes with that; it is only one line and can afford both.
    const bool quick = o.kind != SoftKind::Rope;
    const auto add = [&](int particle, int proxy, Vec3 n, float part, float mu, int pin) {
        Bound b;
        b.particle = particle;
        b.proxy = proxy;
        b.pin = pin;
        b.n = n;
        b.mu = mu;
        const Proxy& body = proxies[size_t(proxy)];
        b.fixed = !body.dynamic && !o.chains.empty();
        const size_t i = size_t(particle);
        const float w = o.w[i];
        const Vec3 v = speed(o, particle), old = before(o, particle);
        b.r = at(o, particle) - between(o.origin, body.x);
        setAt(o, particle, old + v * h);
        if (pin >= 0) {
            b.r = o.pins[size_t(pin)].now - between(o.origin, body.x);
            b.away = at(o, particle) - o.pins[size_t(pin)].now;
        } else {
            const Vec3 u = body.v + cross(body.w, b.r);
            // a newcomer that arrives sliding must not stop the line it is part of
            const Vec3 slip = v - u - n * dot(v - u, n);
            const float grip = !(mu > 0) ? 0.0f : (o.grip[i] >= 0 ? o.grip[i] : (lengthSq(slip) > 0.05f * 0.05f ? 1.0f / w : 1e30f));
            b.wt = w / (1 + w * grip);
            if (b.wt < 1e-4f * w) b.wt = 0;
            b.stick = 1 - b.wt / w;
            b.away = (v - u) * h;                // the pair moves on with its common momentum
        }
        // for everything that is not a line: a share of the body
        const float least = 1e-4f * w;
        b.wn = least;
        b.ws = maxf(b.wt, least);
        if (body.dynamic) {
            const float many = 1.0f / shareOf(body, part), inv = maxf(body.invI.x, maxf(body.invI.y, body.invI.z)), side = (body.invMass + lengthSq(b.r) * inv) * many;
            b.yields = body.invMass + lengthSq(b.r) * inv;
            const float f = pin >= 0 ? side : feel(body, b.r, n) * many;
            b.wn = maxf(w * f / (w + f), least);
            b.ws = maxf(maxf(b.wt, w * side / (w + side)), b.wn);
        }
        const float c = std::sqrt(maxf(0, b.ws - b.wn));
        o.ws[i] = b.ws;
        o.lx[i] = n.x * c; o.ly[i] = n.y * c; o.lz[i] = n.z * c;
        o.boundOf[i] = int32_t(o.bound.size());
        o.carries[i] = 1;
        o.bound.push_back(b);
        for (ChainSet& set : o.chains) if (set.groupOf[i] >= 0) { uint8_t& heavy = set.heavy[size_t(set.groupOf[i])]; heavy = std::max(heavy, uint8_t(quick && b.fixed ? 1 : 2)); }
    };
    for (const Loaded& l : o.loaded) {
        const Proxy& body = proxies[size_t(l.proxy)];
        const Vec3 n = l.round >= 0 ? roundNormal(o, body, l.round, at(o, l.particle), l.n) : (l.offset < 0 ? l.n : mul(body.R, l.local));
        add(l.particle, l.proxy, n, l.part, l.mu, -1);
        Bound& b = o.bound.back();
        b.round = l.round;
        if (l.offset < 0) continue;
        // it presses, so whatever gap has opened closes
        const Vec3 x = at(o, l.particle) - n * dot(b.away, n), X = between(o.origin, body.x);
        const float gap = (l.round >= 0 ? length(fromAxis(o.near[size_t(l.round)], body, X, x)) : dot(n, x - X)) - l.offset;
        b.away += n * (maxf(gap, 0));
    }
    for (size_t k = 0; k < o.pins.size(); ++k) if (o.pins[k].proxy >= 0) add(o.pins[k].particle, o.pins[k].proxy, {}, length(o.pins[k].sum), 0, int(k));
    if (o.bound.empty()) return;
    weld(o, proxies);
    for (Bound& b : o.bound) {
        if (b.fixed) {  // held by something that stays where it is
            const float w = o.w[size_t(b.particle)];
            const Vec3 up = b.n * dot(b.away, b.n), move = b.pin >= 0 ? b.away : up + (b.away - up) * b.stick;
            b.P = move * (1.0f / w);
            setAt(o, b.particle, at(o, b.particle) - move);
            b.r = at(o, b.particle) - between(o.origin, proxies[size_t(b.proxy)].x);
        }
        b.start = at(o, b.particle);
    }
    handOver(o, s, h, false);
}

// What the shares of the body got from everything but the lines.
void settleLoads(Object& o, const Step& s, float h) {
    if (o.bound.empty()) return;
    std::vector<Proxy>& proxies = *s.proxies;
    for (Bound& b : o.bound) {
        const size_t i = size_t(b.particle);
        const Vec3 D = at(o, b.particle) - b.start;
        if (b.fixed) {
            const float iw = 1.0f / o.w[i], is = 1.0f / b.ws, along = dot(D, b.n);
            b.P += D * (is - iw) + (b.pin >= 0 ? D * iw : b.n * (along * (1.0f / b.wn - is + iw)));
            b.start = b.pin >= 0 ? b.start : at(o, b.particle) - b.n * along;
            setAt(o, b.particle, b.start);
            o.ws[i] = b.wt;
            o.lx[i] = o.ly[i] = o.lz[i] = 0;
            o.ux[i] = b.n.x; o.uy[i] = b.n.y; o.uz[i] = b.n.z;
            o.fx[i] = o.fy[i] = o.fz[i] = 0;
            continue;
        }
        b.P = D * (1.0f / b.ws - 1.0f / o.w[i]) + b.n * (dot(D, b.n) * (1.0f / b.wn - 1.0f / b.ws));
        b.start += D;
        o.ws[i] = o.w[i];
        o.lx[i] = o.ly[i] = o.lz[i] = 0;
    }
    // everyone moved as if it had its share for itself; now back to where the body really is
    for (Bound& b : o.bound) if (!b.fixed) b.local = b.pin >= 0 ? o.pins[size_t(b.pin)].local : tmul(proxies[size_t(b.proxy)].R, b.r);
    handOver(o, s, h);
    for (Bound& b : o.bound) {
        if (b.fixed) continue;
        const Proxy& body = proxies[size_t(b.proxy)];
        b.r = mul(body.R, b.local);
        b.away = at(o, b.particle) - between(o.origin, body.x) - b.r;
        b.stick = 0;
    }
    weld(o, proxies);
    handOver(o, s, h);
}

// A rope that hangs over a post and slides: the friction of every point is that share of its pressure, and the
// pressure comes from the tension, which the friction changes. The drag that stands for the friction is
// therefore sought within the sub-step. Taking the pressure of the last one would lag behind; a rope
// trembles under its load, and on average it would be held too hard. (Known from T2 / T1 = exp(mu angle).)
bool slides(const Object& o, const Step& s) {
    if (o.kind != SoftKind::Rope || o.pins.empty()) return false;
    for (const Loaded& l : o.loaded) if (l.mu > 0 && !(*s.proxies)[size_t(l.proxy)].dynamic) return true;
    return false;
}

void keepTrial(Object& o, const Step& s) {
    if (o.trial.empty()) o.trial.resize(1);
    Trial& t = o.trial[0];
    const ChainSet& c = o.chains[0];
    t.x = o.x; t.y = o.y; t.z = o.z; t.ws = o.ws;
    t.longer = c.longer; t.slack = c.slack; t.pull = c.pull; t.across = c.across; t.seen = c.seen; t.taut = c.taut; t.lost = c.lost; t.anyTaut = c.anyTaut;
    t.pins = o.pins;
    t.bodies.clear(); t.which.clear();
    const auto body = [&](int32_t p) {
        if (p < 0 || !(*s.proxies)[size_t(p)].moves() || std::find(t.which.begin(), t.which.end(), p) != t.which.end()) return;
        t.which.push_back(p);
        t.bodies.push_back((*s.proxies)[size_t(p)]);
    };
    for (const Pin& p : o.pins) body(p.proxy);
    for (const Loaded& l : o.loaded) body(l.proxy);
}

void undoTrial(Object& o, const Step& s) {
    const Trial& t = o.trial[0];
    ChainSet& c = o.chains[0];
    o.x = t.x; o.y = t.y; o.z = t.z; o.ws = t.ws;
    c.longer = t.longer; c.slack = t.slack; c.pull = t.pull; c.across = t.across; c.seen = t.seen; c.taut = t.taut; c.lost = t.lost; c.anyTaut = t.anyTaut;
    o.pins = t.pins;
    for (size_t k = 0; k < t.which.size(); ++k) (*s.proxies)[size_t(t.which[k])] = t.bodies[k];
}

// The impulse on what a fixed bound lies on, N*s.
static Vec3 pushOn(const Object& o, const Bound& b, float h) {
    const size_t i = size_t(b.particle);
    return (b.P + Vec3{o.fx[i], o.fy[i], o.fz[i]} - (at(o, b.particle) - b.start) * (1.0f / o.w[i])) * (1.0f / h);
}

// The drag until friction is at its limit, or the particle stands still. t: friction, N*s.
static float better(const Bound& b, float w, float t, float limit) {
    if (!(b.mu > 0)) return 0;
    const float had = b.wt > 0 ? maxf(1.0f / b.wt - 1.0f / w, 0.05f / w) : 1e4f / w;
    // (coming loose: at most to where the excess would move the particle alone, but not too fast)
    const float grip = t > limit ? minf(had * (limit / t), maxf(0.5f * had, limit / maxf((t - limit) * w, 1e-20f))) : (2.5f * t < limit ? 2.5f * had : had * (limit / maxf(t, 1e-20f)));
    return grip > 1e4f / w ? 1e30f : grip;
}

bool matchFriction(Object& o, const Step&, float h) {
    if (!o.chains[0].anyTaut) return true;
    float wrong = 0, all = 0;
    for (const Bound& b : o.bound) {
        if (!b.fixed || b.pin >= 0) continue;
        const Vec3 J = pushOn(o, b, h);
        const float into = maxf(0, -dot(J, b.n)), t = length(J + b.n * into), limit = b.mu * into;
        all += limit;
        if (b.wt > 0 || t > limit) wrong += std::fabs(t - limit);
    }
    if (!(wrong > 0.1f * all)) return true;
    for (const Bound& b : o.bound) {
        if (!b.fixed || b.pin >= 0) continue;
        const Vec3 J = pushOn(o, b, h);
        const float into = -dot(J, b.n);
        if (into > 0) o.grip[size_t(b.particle)] = better(b, o.w[size_t(b.particle)], length(J + b.n * into), b.mu * into);
    }
    return false;
}

void passLoads(Object& o, const Step& s, float h) {
    for (Bound& b : o.bound) {
        const size_t i = size_t(b.particle);
        o.boundOf[i] = -1;
        o.carries[i] = 0;
        for (ChainSet& set : o.chains) if (set.groupOf[i] >= 0) set.heavy[size_t(set.groupOf[i])] = 0;
        Proxy& body = (*s.proxies)[size_t(b.proxy)];
        if (b.fixed) {
            b.J = pushOn(o, b, h);
            if (body.moves()) push(body, b.J, cross(at(o, b.particle) - between(o.origin, body.x), b.J), h);
            o.ws[i] = o.w[i];
            o.ux[i] = o.uy[i] = o.uz[i] = 0;
        }
        if (b.pin >= 0) {
            Pin& p = o.pins[size_t(b.pin)];
            p.sum = b.J;
            p.total += b.J;
            body.carry(length(b.J));
            setAt(o, b.particle, between(o.origin, body.x) + mul(body.R, p.local));
            continue;
        }
        const float into = -dot(b.J, b.n), w = o.w[i];
        if (!(into > 0)) { o.into[i] = -1; o.press[i] = 0; o.grip[i] = -1; continue; }  // pulled off: touching is no reason to hold it again
        const float t = length(b.J + b.n * into), limit = b.mu * into;
        o.grip[i] = better(b, w, t, limit);
        o.into[i] = into;
        o.press[i] = b.mu > 0 ? maxf(0, limit - t) / b.mu * h * w : 0.0f;
    }
}

}  // namespace d3::phys::dim3::soft
