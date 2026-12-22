// D3 Physics 3D: the inner forces of soft things, one sub-step at a time.
//
// Sources of the ideas (the code is our own):
//   compliant constraints, one pass per small step - Macklin et al. 2016 and 2019,
//     https://matthias-research.github.io/pages/publications/XPBD.pdf and smallsteps.pdf there
//   a line of constraints is a tridiagonal system, solved exactly - Deul et al. 2018, "Direct
//     Position-Based Solver for Stiff Rods", https://doi.org/10.1111/cgf.13326
//   isometric bending, |sum c_i x_i|^2 with constant c_i - Bergou et al. 2006, "A Quadratic Bending
//     Model for Inextensible Surfaces", https://doi.org/10.2312/SGP/SGP06/227-230
//   stable neo-Hookean tetrahedra as two constraints - Macklin, Mueller 2021,
//     https://doi.org/10.1145/3487983.3488289; both are solved here together, so rest is rest
#include <algorithm>
#include <cmath>
#include <cstdlib>

#include "soft_impl.h"

namespace d3::phys::dim3::soft {

using namespace simd;

namespace {

constexpr int kFree = 1024;  // particles per chunk of the simple loops

D3_INLINE V3x4 load3(const AVec<float>& x, const AVec<float>& y, const AVec<float>& z, size_t i) { return {load(&x[i]), load(&y[i]), load(&z[i])}; }

// ---------------------------------------------------------------- chains

// Copies the four lines into nodes: 4 lanes per point.
void gather(const Object& o, const ChainSet& s, const ChainGroup& g, Node* node) {
    const float *x = o.x.data(), *y = o.y.data(), *z = o.z.data(), *w = o.ws.data();
    if (g.mode == ChainGroup::Column) {
        for (int k = 0; k < g.points; ++k) {
            const int i = g.first + k * g.stride;
            Node& n = node[k];
            n.x = loadu(x + i); n.y = loadu(y + i); n.z = loadu(z + i); n.w = loadu(w + i);
        }
    } else if (g.mode == ChainGroup::Row) {
        int k = 0;
        const int a = g.first, b = a + g.stride, c = b + g.stride, d = c + g.stride;
        for (; k + 4 <= g.points; k += 4) {
            auto turn = [&](const float* p, F4 Node::*m) {
                F4 r0 = loadu(p + a + k), r1 = loadu(p + b + k), r2 = loadu(p + c + k), r3 = loadu(p + d + k);
                transpose(r0, r1, r2, r3);
                node[k].*m = r0; node[k + 1].*m = r1; node[k + 2].*m = r2; node[k + 3].*m = r3;
            };
            turn(x, &Node::x); turn(y, &Node::y); turn(z, &Node::z); turn(w, &Node::w);
        }
        for (; k < g.points; ++k) {
            const int32_t i[4] = {a + k, b + k, c + k, d + k};
            Node& n = node[k];
            n.x = pick(x, i); n.y = pick(y, i); n.z = pick(z, i); n.w = pick(w, i);
        }
    } else {
        const int32_t* idx = &s.index[size_t(g.first)];
        const int32_t none = int32_t(o.x.size()) - 1;  // the last slot is always zero and never moves
        for (int k = 0; k < g.points; ++k, idx += 4) {
            int32_t i[4];
            for (int l = 0; l < 4; ++l) i[l] = idx[l] < 0 ? none : idx[l];
            Node& n = node[k];
            n.x = pick(x, i); n.y = pick(y, i); n.z = pick(z, i); n.w = pick(w, i);
        }
    }
}

void scatter(Object& o, const ChainSet& s, const ChainGroup& g, Node* node) {
    float *x = o.x.data(), *y = o.y.data(), *z = o.z.data();
    if (g.mode == ChainGroup::Column) {
        for (int k = 0; k < g.points; ++k) {
            const int i = g.first + k * g.stride;
            storeu(x + i, node[k].x); storeu(y + i, node[k].y); storeu(z + i, node[k].z);
        }
        return;
    }
    if (g.mode == ChainGroup::Row) {
        const int a = g.first, b = a + g.stride, c = b + g.stride, d = c + g.stride;
        int k = 0;
        for (; k + 4 <= g.points; k += 4) {
            auto turn = [&](float* p, F4 Node::*m) {
                F4 r0 = node[k].*m, r1 = node[k + 1].*m, r2 = node[k + 2].*m, r3 = node[k + 3].*m;
                transpose(r0, r1, r2, r3);
                storeu(p + a + k, r0); storeu(p + b + k, r1); storeu(p + c + k, r2); storeu(p + d + k, r3);
            };
            turn(x, &Node::x); turn(y, &Node::y); turn(z, &Node::z);
        }
        for (; k < g.points; ++k) {
            const int32_t i[4] = {a + k, b + k, c + k, d + k};
            alignas(16) float t[3][4];
            store(t[0], node[k].x); store(t[1], node[k].y); store(t[2], node[k].z);
            for (int l = 0; l < 4; ++l) { x[i[l]] = t[0][l]; y[i[l]] = t[1][l]; z[i[l]] = t[2][l]; }
        }
        return;
    }
    const int32_t* idx = &s.index[size_t(g.first)];
    for (int k = 0; k < g.points; ++k, idx += 4) {
        alignas(16) float t[3][4];
        store(t[0], node[k].x); store(t[1], node[k].y); store(t[2], node[k].z);
        for (int l = 0; l < 4; ++l) if (idx[l] >= 0) { x[idx[l]] = t[0][l]; y[idx[l]] = t[1][l]; z[idx[l]] = t[2][l]; }
    }
}

// a - 2b + c -> 0 (or the value it has in the rest shape): bending, 3 colours along the line.
void bendChain(Node* node, int points, const EdgeLanes* edge, F4 give, bool shaped) {
    const F4 two = splat(2), four = splat(4), none = zero(), tiny = splat(1e-12f), one = splat(1);
    for (int c = 1; c <= 3; ++c)
        for (int k = c; k + 1 < points; k += 3) {
            Node &A = node[k - 1], &B = node[k], &C = node[k + 1];
            const M4 whole = (loadu(edge[k - 1].rest) >= none) & (loadu(edge[k].rest) >= none);
            V3x4 g{A.x - two * B.x + C.x, A.y - two * B.y + C.y, A.z - two * B.z + C.z};
            if (shaped) g = g - V3x4{A.gx - two * B.gx + C.gx, A.gy - two * B.gy + C.gy, A.gz - two * B.gz + C.gz};
            const F4 s = maskz(whole, one / max(A.w + four * B.w + C.w + give, tiny));
            const F4 sa = s * A.w, sb = s * two * B.w, sc = s * C.w;
            A.x -= sa * g.x; A.y -= sa * g.y; A.z -= sa * g.z;
            B.x += sb * g.x; B.y += sb * g.y; B.z += sb * g.z;
            C.x -= sc * g.x; C.y -= sc * g.y; C.z -= sc * g.z;
        }
}

// All lengths of the line at once: (J W J^T + compliance) lambda = C is tridiagonal.
// lambda is force * h^2 (positive: tension).
// held(k, push): notes what pulls at the pinned particles and returns the inverse masses to move with: 0 for them.
template <class Held>
void stretchChain(Node* node, int points, const EdgeLanes* edge, float ih2, float slackening, float damp, float* longer, float* pull, bool holds, Held&& held) {
    const F4 none = zero(), tiny = splat(1e-12f), one = splat(1), four = splat(4), k0 = splat(ih2), k1 = splat(ih2 * slackening);
    // Kelvin-Voigt: force = k (e + relax de/dt). Written out, the stiffness grows by 1 / (1 - damp) and
    // the last elongation, times damp, is not resisted; damp = relax / (relax + h).
    const F4 keep = splat(damp), kt = k0 * splat(1 - damp);
    F4 px = none, py = none, pz = none, pinv = none, pr = none;
    const int m = points - 1;
    for (int k = 0; k < m; ++k) {
        Node &A = node[k], &B = node[k + 1];
        const F4 rest = loadu(edge[k].rest), soft = loadu(edge[k].k);
        const F4 dx = B.x - A.x, dy = B.y - A.y, dz = B.z - A.z;
        const F4 len = sqrt(dx * dx + dy * dy + dz * dz), sum = A.w + B.w;
        const M4 on = (rest >= none) & (sum > none);
        const F4 il = maskz(on, one / max(len, tiny));
        const F4 nx = dx * il, ny = dy * il, nz = dz * il;
        const F4 c = maskz(on, len - rest - keep * load(longer + 4 * k));
        const F4 off = A.w * (px * nx + py * ny + pz * nz);          // minus the entry beside the diagonal
        const F4 q = off * pinv;
        const F4 inv = one / max(sum + soft * kt - off * q, tiny);
        // A thread hardly pushes: by its own compliance or four times its lightness, whichever is
        // more. The sign of the force decides, so it is limited on the way back, not here: a taut
        // line full of tiny errors must pull as one.
        A.low = min(c, none) / max(sum + max(soft * k1, four * sum), tiny);
        const F4 r = c + q * pr;
        A.nx = nx; A.ny = ny; A.nz = nz; A.m = q; A.inv = inv; A.r = r;
        px = nx; py = ny; pz = nz; pinv = inv; pr = r;
    }
    F4 lam = none, qx = none, qy = none, qz = none, q = none;        // of the edge after the point
    F4 tight = none, after = none;                                   // stiffness across the line: tension / length
    F4 tx = none, ty = none, tz = none;                              // direction of the edge after the point
    for (int k = m; k >= 0; --k) {
        Node& P = node[k];
        F4 hx = none, hy = none, hz = none, mine = none, before = none, ex = none, ey = none, ez = none;
        if (k > 0) {
            Node& E = node[k - 1];
            mine = max(E.r * E.inv + (k < m ? q * lam : none), E.low);
            ex = E.nx; ey = E.ny; ez = E.nz;
            hx = ex * mine; hy = ey * mine; hz = ez * mine;
            float* e = longer + 4 * (k - 1);
            store(e, maskz(mine > none, loadu(edge[k - 1].k) * kt * mine + keep * load(e)));
            if (pull) store(pull + 4 * (k - 1), load(pull + 4 * (k - 1)) + mine);
            q = E.m;
            before = max(mine, none) / max(loadu(edge[k - 1].rest), tiny);
        }
        P.nx = qx - hx; P.ny = qy - hy; P.nz = qz - hz;              // the push on the point
        if (holds) P.w = held(k, V3x4{P.nx, P.ny, P.nz}, P.w);
        P.r = after;
        P.low = tx + ex; P.m = ty + ey; P.inv = tz + ez;             // the line at the point
        tx = ex; ty = ey; tz = ez;
        tight = max(tight, P.w * (before + after));
        after = before;
        lam = mine; qx = hx; qy = hy; qz = hz;
    }
    if (!any(tight > splat(0.25f))) {
        for (int k = 0; k <= m; ++k) {
            Node& P = node[k];
            P.x += P.w * P.nx; P.y += P.w * P.ny; P.z += P.w * P.nz;
        }
        return;
    }
    // A light line under high tension: the pushes turn as the line moves, and taken as they are they
    // would throw it sideways past its place, farther every time. So the part of the push across the
    // line moves it by D with (1 / w + tension / length * second difference) D = push: again
    // tridiagonal, stable at any tension, and the sum of momenta stays. (Tournier et al. 2015,
    // "Stable Constrained Dynamics", https://doi.org/10.1145/2766969, put this stiffness into the
    // whole system; for a line the two directions can be taken apart.)
    F4 c = none, dx = none, dy = none, dz = none;
    after = none;
    for (int k = 0; k <= m; ++k) {
        Node& P = node[k];
        const F4 back = P.w * after, next = P.w * P.r;
        const F4 inv = one / (one + back + next - back * c);
        const F4 a = (P.nx * P.low + P.ny * P.m + P.nz * P.inv) / max(P.low * P.low + P.m * P.m + P.inv * P.inv, tiny);
        const F4 ax = P.low * a, ay = P.m * a, az = P.inv * a;       // along the line: as it is
        P.x += P.w * ax; P.y += P.w * ay; P.z += P.w * az;
        dx = (P.w * (P.nx - ax) + back * dx) * inv; dy = (P.w * (P.ny - ay) + back * dy) * inv; dz = (P.w * (P.nz - az) + back * dz) * inv;
        c = next * inv;
        after = P.r;
        P.nx = dx; P.ny = dy; P.nz = dz; P.m = c;
    }
    dx = dy = dz = none;
    for (int k = m; k >= 0; --k) {
        Node& P = node[k];
        dx = P.nx + P.m * dx; dy = P.ny + P.m * dy; dz = P.nz + P.m * dz;
        P.x += dx; P.y += dy; P.z += dz;
        P.nx = dx; P.ny = dy; P.nz = dz;
    }
    // The turn of the line next to a pin changes what pulls at the pin.
    if (holds) for (int k = 0; k <= m; ++k) {
        V3x4 more = splat3(0, 0, 0);
        if (k > 0) more = more + V3x4{node[k - 1].nx, node[k - 1].ny, node[k - 1].nz} * node[k - 1].r;
        if (k < m) more = more + V3x4{node[k + 1].nx, node[k + 1].ny, node[k + 1].nz} * node[k].r;
        held(k, more, none);
    }
}

// ---------------------------------------------------------------- the same under loads

D3_INLINE V3x4 times(const F4* m, V3x4 v) {  // xx yy zz xy xz yz
    return {m[0] * v.x + m[3] * v.y + m[4] * v.z, m[3] * v.x + m[1] * v.y + m[5] * v.z, m[4] * v.x + m[5] * v.y + m[2] * v.z};
}
D3_INLINE void inverse(const F4* m, F4* out) {
    const F4 a = m[1] * m[2] - m[5] * m[5], b = m[4] * m[5] - m[3] * m[2], c = m[3] * m[5] - m[4] * m[1];
    const F4 k = splat(1) / max(m[0] * a + m[3] * b + m[4] * c, splat(1e-37f));
    out[0] = a * k; out[3] = b * k; out[4] = c * k;
    out[1] = (m[0] * m[2] - m[4] * m[4]) * k; out[5] = (m[3] * m[4] - m[0] * m[5]) * k; out[2] = (m[0] * m[1] - m[3] * m[3]) * k;
}

// W and 1 / W of every point. A massless one or a pin: both zero.
void gatherMass(const Object& o, const ChainSet& s, const ChainGroup& g, const Node* node, NodeW* mass) {
    const int32_t none = int32_t(o.x.size()) - 1;
    const F4 tiny = splat(1e-20f), one = splat(1);
    for (int k = 0; k < g.points; ++k) {
        int32_t i[4];
        for (int l = 0; l < 4; ++l) { const int p = particleOf(s, g, k, l); i[l] = p < 0 ? none : p; }
        NodeW& N = mass[k];
        const F4 w = node[k].w;
        const M4 on = w > zero();
        if (!o.full[0].empty()) {
            // about 1 kg, or the determinant leaves the range of a float
            F4 m[6];
            const F4 size = max(w, tiny);
            for (int j = 0; j < 6; ++j) { N.m[j] = pick(o.full[j].data(), i); m[j] = N.m[j] * size; }
            for (int j = 0; j < 3; ++j) m[j] = select(on, m[j], one);
            inverse(m, N.w);
            for (int j = 0; j < 6; ++j) N.w[j] = maskz(on, N.w[j] * size);
            continue;
        }
        const V3x4 c{pick(o.lx.data(), i), pick(o.ly.data(), i), pick(o.lz.data(), i)};
        const F4 iw = maskz(on, one / max(w, tiny)), f = maskz(on, iw / max(w - dot(c, c), w * splat(1e-7f)));
        N.w[0] = w - c.x * c.x; N.w[1] = w - c.y * c.y; N.w[2] = w - c.z * c.z;
        N.w[3] = zero() - c.x * c.y; N.w[4] = zero() - c.x * c.z; N.w[5] = zero() - c.y * c.z;
        N.m[0] = iw + f * c.x * c.x; N.m[1] = iw + f * c.y * c.y; N.m[2] = iw + f * c.z * c.z;
        N.m[3] = f * c.x * c.y; N.m[4] = f * c.x * c.z; N.m[5] = f * c.y * c.z;
    }
}

void bendHeavy(Node* node, const NodeW* mass, int points, const EdgeLanes* edge, F4 give) {
    const F4 two = splat(2), four = splat(4), none = zero(), tiny = splat(1e-12f), one = splat(1);
    for (int c = 1; c <= 3; ++c)
        for (int k = c; k + 1 < points; k += 3) {
            Node &A = node[k - 1], &B = node[k], &C = node[k + 1];
            const M4 whole = (loadu(edge[k - 1].rest) >= none) & (loadu(edge[k].rest) >= none);
            const F4 s = maskz(whole, one / max(A.w + four * B.w + C.w + give, tiny));  // of the lightest direction: safe
            const V3x4 g = V3x4{A.x - two * B.x + C.x, A.y - two * B.y + C.y, A.z - two * B.z + C.z} * s;
            const V3x4 a = times(mass[k - 1].w, g), b = times(mass[k].w, g) * two, d = times(mass[k + 1].w, g);
            A.x -= a.x; A.y -= a.y; A.z -= a.z;
            B.x += b.x; B.y += b.y; B.z += b.z;
            C.x -= d.x; C.y -= d.y; C.z -= d.z;
        }
}

// stretchChain with a mass that depends on the direction; the stiffness across the line is always
// in, block by block: (1 / W + sum of tension / length * (1 - e e^T)) D = push.
template <class Held>
void stretchHeavy(Node* node, NodeW* mass, int points, const EdgeLanes* edge, float ih2, float slackening, float damp, float* longer, float* pull, bool holds, Held&& held) {
    const F4 none = zero(), tiny = splat(1e-12f), one = splat(1), four = splat(4), k0 = splat(ih2), k1 = splat(ih2 * slackening);
    const F4 keep = splat(damp), kt = k0 * splat(1 - damp);
    F4 pinv = none, pr = none;
    V3x4 before = splat3(0, 0, 0);                                   // W times the direction of the edge before
    const int m = points - 1;
    for (int k = 0; k < m; ++k) {
        Node &A = node[k], &B = node[k + 1];
        const F4 rest = loadu(edge[k].rest), soft = loadu(edge[k].k);
        const V3x4 d{B.x - A.x, B.y - A.y, B.z - A.z};
        const F4 len = sqrt(dot(d, d));
        const M4 on = (rest >= none) & (A.w + B.w > none);
        const V3x4 n = d * maskz(on, one / max(len, tiny)), a = times(mass[k].w, n), b = times(mass[k + 1].w, n);
        const F4 sum = dot(a, n) + dot(b, n), c = maskz(on, len - rest - keep * load(longer + 4 * k));
        const F4 off = dot(before, n), q = off * pinv, inv = one / max(sum + soft * kt - off * q, tiny);
        A.low = min(c, none) / max(sum + max(soft * k1, four * sum), tiny);
        A.r = c + q * pr;
        A.nx = n.x; A.ny = n.y; A.nz = n.z; A.m = q; A.inv = inv;
        before = b; pinv = inv; pr = A.r;
    }
    F4 lam = none;
    for (int k = m - 1; k >= 0; --k) {
        Node& E = node[k];
        lam = max(E.r * E.inv + (k + 1 < m ? node[k + 1].m * lam : none), E.low);
        float* e = longer + 4 * k;
        store(e, maskz(lam > none, loadu(edge[k].k) * kt * lam + keep * load(e)));
        if (pull) store(pull + 4 * k, load(pull + 4 * k) + lam);
        E.r = lam;
        E.low = max(lam, none) / max(loadu(edge[k].rest), tiny);     // from here on: stiffness across the line
    }
    // forward: S = 1 / W + K - C S'^-1 C, with C = stiffness of the edge before
    F4 C[6] = {none, none, none, none, none, none}, Sinv[6] = {none, none, none, none, none, none};
    V3x4 y = splat3(0, 0, 0), last = y;                              // reduced right side; force of the edge before
    for (int k = 0; k <= m; ++k) {
        Node& P = node[k];
        NodeW& N = mass[k];
        const V3x4 next = k < m ? V3x4{P.nx, P.ny, P.nz} * P.r : splat3(0, 0, 0);
        const V3x4 push = next - last;
        last = next;
        const M4 free = held(k, push, P.w) > none;
        F4 E[6] = {none, none, none, none, none, none};
        if (k < m) {
            E[0] = P.low * (one - P.nx * P.nx); E[1] = P.low * (one - P.ny * P.ny); E[2] = P.low * (one - P.nz * P.nz);
            E[3] = none - P.low * P.nx * P.ny; E[4] = none - P.low * P.nx * P.nz; E[5] = none - P.low * P.ny * P.nz;
        }
        // T = S'^-1 C (kept for the way back), then C T
        const V3x4 c0{C[0], C[3], C[4]}, c1{C[3], C[1], C[5]}, c2{C[4], C[5], C[2]};
        const V3x4 t0 = times(Sinv, c0), t1 = times(Sinv, c1), t2 = times(Sinv, c2);
        F4 S[6] = {N.m[0] + C[0] + E[0] - dot(c0, t0), N.m[1] + C[1] + E[1] - dot(c1, t1), N.m[2] + C[2] + E[2] - dot(c2, t2),
                   N.m[3] + C[3] + E[3] - dot(c0, t1), N.m[4] + C[4] + E[4] - dot(c0, t2), N.m[5] + C[5] + E[5] - dot(c1, t2)};
        const F4 size = max(P.w, tiny);
        for (int j = 0; j < 6; ++j) S[j] = maskz(free, S[j] * size);
        for (int j = 0; j < 3; ++j) S[j] = select(free, S[j], one);
        inverse(S, Sinv);
        for (int j = 0; j < 6; ++j) { Sinv[j] = maskz(free, Sinv[j] * size); N.a[j] = Sinv[j]; C[j] = E[j]; }
        N.b[0] = t0.x; N.b[1] = t0.y; N.b[2] = t0.z; N.b[3] = t1.x; N.b[4] = t1.y; N.b[5] = t1.z; N.b[6] = t2.x; N.b[7] = t2.y; N.b[8] = t2.z;
        y = push + V3x4{dot(t0, y), dot(t1, y), dot(t2, y)};
        P.gx = y.x; P.gy = y.y; P.gz = y.z;
    }
    V3x4 D = splat3(0, 0, 0);
    for (int k = m; k >= 0; --k) {
        Node& P = node[k];
        V3x4 own = times(mass[k].a, V3x4{P.gx, P.gy, P.gz});
        if (k < m) {
            const F4* t = mass[k + 1].b;                             // T of the next one, times its D
            own = own + V3x4{t[0] * D.x + t[3] * D.y + t[6] * D.z, t[1] * D.x + t[4] * D.y + t[7] * D.z, t[2] * D.x + t[5] * D.y + t[8] * D.z};
        }
        D = own;
        P.x += D.x; P.y += D.y; P.z += D.z;
        P.gx = D.x; P.gy = D.y; P.gz = D.z;
    }
    if (holds) for (int k = 0; k <= m; ++k) {
        V3x4 more = splat3(0, 0, 0);
        for (int e = std::max(k - 1, 0); e <= std::min(k, m - 1); ++e) {
            const Node& E = node[e];
            const Node& other = node[e == k ? k + 1 : k - 1];
            const V3x4 d{other.gx, other.gy, other.gz}, n{E.nx, E.ny, E.nz};
            more = more + (d - n * dot(d, n)) * E.low;
        }
        held(k, more, none);
    }
}

void solveChains(Object& o, ChainSet& s, float h, const Runner& run, std::vector<Scratch>& scratch) {
    const float ih2 = 1.0f / (h * h);
    const F4 give = splat(s.bend * ih2);
    run.chunks(int(s.groups.size()), s.grain, [&](int, int b, int e, int worker) {
        Node* node = scratch[size_t(worker)].node.data();
        for (int i = b; i < e; ++i) {
            const ChainGroup& g = s.groups[size_t(i)];
            const EdgeLanes* edge = &s.edges[size_t(g.edges)];
            gather(o, s, g, node);
            if (s.shaped) for (int k = 0; k < g.points; ++k) {
                const size_t at = size_t(g.first + k * g.stride);
                node[k].gx = load(&o.gx[at]); node[k].gy = load(&o.gy[at]); node[k].gz = load(&o.gz[at]);
            }
            auto held = [&](int k, V3x4 push, F4 w) {
                if (!g.holds) return w;
                alignas(16) float t[4][4];
                store(t[0], push.x); store(t[1], push.y); store(t[2], push.z); store(t[3], w);
                for (int l = 0; l < 4; ++l) {
                    const int p = particleOf(s, g, k, l);
                    if (p < 0 || o.held[size_t(p)] == 0) continue;
                    o.pins[size_t(o.held[size_t(p)] - 1)].push += Vec3{t[0][l], t[1][l], t[2][l]};
                    t[3][l] = 0;
                }
                return load(t[3]);
            };
            float *longer = &s.longer[size_t(g.edges) * 4], *pull = s.pull.empty() ? nullptr : &s.pull[size_t(g.edges) * 4];
            const float damp = s.relax / (s.relax + h);
            if (s.heavy[size_t(i)] || getenv("HV")) {
                NodeW* mass = scratch[size_t(worker)].mass.data();
                gatherMass(o, s, g, node, mass);
                if (s.bend > 0) bendHeavy(node, mass, g.points, edge, give);
                stretchHeavy(node, mass, g.points, edge, ih2, s.slackening, damp, longer, pull, g.holds, held);
            } else {
                if (s.bend > 0) bendChain(node, g.points, edge, give, s.shaped);
                stretchChain(node, g.points, edge, ih2, s.slackening, damp, longer, pull, g.holds, held);
            }
            scatter(o, s, g, node);
        }
    });
}

// ---------------------------------------------------------------- pairs and bends of general meshes

D3_INLINE bool inRow(const int32_t* i) { return i[1] == i[0] + 1 && i[2] == i[0] + 2 && i[3] == i[0] + 3; }

D3_INLINE void take(const Object& o, const int32_t* i, bool row, V3x4& p, F4& w) {
    if (row) { p = {loadu(&o.x[size_t(i[0])]), loadu(&o.y[size_t(i[0])]), loadu(&o.z[size_t(i[0])])}; w = loadu(&o.ws[size_t(i[0])]); return; }
    p = {pick(o.x.data(), i), pick(o.y.data(), i), pick(o.z.data(), i)};
    w = pick(o.ws.data(), i);
}
D3_INLINE V3x4 takeLoad(const Object& o, const int32_t* i) { return {pick(o.lx.data(), i), pick(o.ly.data(), i), pick(o.lz.data(), i)}; }
D3_INLINE void give(Object& o, const int32_t* i, bool row, V3x4 p, int last) {
    if (row) { storeu(&o.x[size_t(i[0])], p.x); storeu(&o.y[size_t(i[0])], p.y); storeu(&o.z[size_t(i[0])], p.z); return; }
    alignas(16) float t[3][4];
    store(t[0], p.x); store(t[1], p.y); store(t[2], p.z);
    for (int l = 0; l < 4; ++l) if (i[l] != last) { o.x[size_t(i[l])] = t[0][l]; o.y[size_t(i[l])] = t[1][l]; o.z[size_t(i[l])] = t[2][l]; }
}

template <bool Heavy>
void solvePairs(Object& o, float h, const Runner& run) {
    const F4 k0 = splat(1.0f / (h * h)), k1 = k0 * splat(o.pairScale), none = zero(), tiny = splat(1e-12f), one = splat(1);
    const int last = int(o.x.size()) - 1;
    for (int c = 0; c < o.pairs.colors(); ++c) {
        const int first = o.pairs.start[size_t(c)], count = o.pairs.start[size_t(c) + 1] - first;
        run.chunks(count, 64, [&](int, int b, int e, int) {
            for (int i = first + b; i < first + e; ++i) {
                const PairBlock& p = o.pairs.blocks[size_t(i)];
                const bool ra = inRow(p.a), rb = inRow(p.b);
                V3x4 A, B;
                F4 wa, wb;
                take(o, p.a, ra, A, wa);
                take(o, p.b, rb, B, wb);
                const F4 rest = load(p.rest);
                const V3x4 d = B - A;
                const F4 len = sqrt(dot(d, d)), cc = len - rest;
                if constexpr (Heavy) {
                    const V3x4 la = takeLoad(o, p.a), lb = takeLoad(o, p.b), n = d * (one / max(len, tiny));
                    const F4 na = dot(la, n), nb = dot(lb, n);
                    const F4 s = maskz(rest >= none, cc / max(wa - na * na + wb - nb * nb + load(p.k) * select(cc < none, k1, k0), tiny));
                    give(o, p.a, ra, A + (n * wa - la * na) * s, last);
                    give(o, p.b, rb, B - (n * wb - lb * nb) * s, last);
                    continue;
                }
                const F4 s = maskz(rest >= none, cc / max((wa + wb + load(p.k) * select(cc < none, k1, k0)) * len, tiny));
                give(o, p.a, ra, A + d * (s * wa), last);
                give(o, p.b, rb, B - d * (s * wb), last);
            }
        });
    }
}

template <bool Heavy>
void solveBends(Object& o, float h, const Runner& run) {
    const F4 k0 = splat(1.0f / (h * h)), tiny = splat(1e-12f), none = zero();
    const int last = int(o.x.size()) - 1;
    for (int c = 0; c < o.bends.colors(); ++c) {
        const int first = o.bends.start[size_t(c)], count = o.bends.start[size_t(c) + 1] - first;
        run.chunks(count, 48, [&](int, int b, int e, int) {
            for (int i = first + b; i < first + e; ++i) {
                const BendBlock& t = o.bends.blocks[size_t(i)];
                V3x4 p[4], g = splat3(0, 0, 0);
                F4 w[4], sum = load(t.k) * k0;
                for (int j = 0; j < 4; ++j) {
                    take(o, t.p[j], false, p[j], w[j]);
                    const F4 k = load(t.c[j]);
                    g = g + p[j] * k;
                    sum += w[j] * k * k;
                }
                F4 s = splat(1) / max(sum, tiny);
                const F4 rest = load(t.rest);
                if (any(rest > none)) {  // curved at rest: keep the size of the curvature
                    const F4 len = sqrt(dot(g, g));
                    s = s * (len - rest) / max(len, tiny);
                }
                for (int j = 0; j < 4; ++j) {
                    V3x4 move = g * w[j];
                    if constexpr (Heavy) { const V3x4 l = takeLoad(o, t.p[j]); move = move - l * dot(l, g); }
                    give(o, t.p[j], false, p[j] - move * (s * load(t.c[j])), last);
                }
            }
        });
    }
}

// ---------------------------------------------------------------- tetrahedra

template <bool Heavy>
void solveTets(Object& o, float h, const Runner& run) {
    const float ih2 = 1.0f / (h * h);
    const F4 softMu = splat(ih2 / o.mu), softLa = splat(ih2 / o.lambda), rest = splat(1.0f + o.mu / o.lambda);
    const F4 tiny = splat(1e-20f), none = zero(), one = splat(1);
    const int last = int(o.x.size()) - 1;
    for (int c = 0; c < o.tets.colors(); ++c) {
        const int first = o.tets.start[size_t(c)], count = o.tets.start[size_t(c) + 1] - first;
        run.chunks(count, 32, [&](int, int b, int e, int) {
            for (int i = first + b; i < first + e; ++i) {
                const TetBlock& t = o.tets.blocks[size_t(i)];
                V3x4 p[4], F[3];
                F4 w[4], d[9];
                for (int j = 0; j < 4; ++j) take(o, t.p[j], false, p[j], w[j]);
                for (int j = 0; j < 9; ++j) d[j] = load(t.d[j]);
                const V3x4 e1 = p[1] - p[0], e2 = p[2] - p[0], e3 = p[3] - p[0];
                for (int j = 0; j < 3; ++j) F[j] = e1 * d[3 * j] + e2 * d[3 * j + 1] + e3 * d[3 * j + 2];
                const F4 volume = load(t.volume), iv = one / max(volume, tiny);
                const M4 on = volume > none;
                // shape: |F|; size: det F
                const F4 r = sqrt(dot(F[0], F[0]) + dot(F[1], F[1]) + dot(F[2], F[2])), ir = one / max(r, tiny);
                const V3x4 co[3] = {cross(F[1], F[2]), cross(F[2], F[0]), cross(F[0], F[1])};
                const F4 size = dot(F[0], co[0]) - rest;
                V3x4 a[4], v[4];
                for (int k = 0; k < 3; ++k) {
                    a[k + 1] = (F[0] * d[k] + F[1] * d[3 + k] + F[2] * d[6 + k]) * ir;
                    v[k + 1] = co[0] * d[k] + co[1] * d[3 + k] + co[2] * d[6 + k];
                }
                a[0] = splat3(0, 0, 0) - (a[1] + a[2] + a[3]);
                v[0] = splat3(0, 0, 0) - (v[1] + v[2] + v[3]);
                F4 aa = softMu * iv, av = none, vv = softLa * iv;
                V3x4 l[4];
                F4 sa[4], sv[4];
                for (int j = 0; j < 4; ++j) {
                    aa += w[j] * dot(a[j], a[j]); av += w[j] * dot(a[j], v[j]); vv += w[j] * dot(v[j], v[j]);
                    if constexpr (Heavy) {
                        l[j] = takeLoad(o, t.p[j]);
                        sa[j] = dot(l[j], a[j]); sv[j] = dot(l[j], v[j]);
                        aa -= sa[j] * sa[j]; av -= sa[j] * sv[j]; vv -= sv[j] * sv[j];
                    }
                }
                const F4 q = av / max(aa, tiny);
                const F4 lv = maskz(on, (q * r - size) / max(vv - q * av, tiny));
                const F4 la = maskz(on, (none - r - av * lv) / max(aa, tiny));
                for (int j = 0; j < 4; ++j) {
                    V3x4 move = (a[j] * la + v[j] * lv) * w[j];
                    if constexpr (Heavy) move = move - l[j] * (sa[j] * la + sv[j] * lv);
                    give(o, t.p[j], false, p[j] + move, last);
                }
            }
        });
    }
}

// ---------------------------------------------------------------- gas inside

// The pressure at the end of the sub-step, not at its beginning: a light skin on stiff air would explode otherwise.
void solvePressure(Object& o, float h) {
    const size_t n = o.x.size();
    std::fill(o.gx.begin(), o.gx.end(), 0.0f);
    std::fill(o.gy.begin(), o.gy.end(), 0.0f);
    std::fill(o.gz.begin(), o.gz.end(), 0.0f);
    double volume = 0;
    for (size_t t = 0; t + 2 < o.shown.size(); t += 3) {
        const int a = int(o.shown[t]), b = int(o.shown[t + 1]), c = int(o.shown[t + 2]);
        const Vec3 pa = at(o, a), pb = at(o, b), pc = at(o, c), s = cross(pb - pa, pc - pa) * (1.0f / 6.0f);
        volume += double(dot(pa, s));
        for (int i : {a, b, c}) { o.gx[size_t(i)] += s.x; o.gy[size_t(i)] += s.y; o.gz[size_t(i)] += s.z; }
    }
    double gain = 0;
    for (size_t i = 0; i < n; ++i) gain += double(o.ws[i]) * double(o.gx[i] * o.gx[i] + o.gy[i] * o.gy[i] + o.gz[i] * o.gz[i]);
    for (const Loaded& l : o.loaded) {
        const size_t i = size_t(l.particle);
        const double c = double(o.lx[i] * o.gx[i] + o.ly[i] * o.gy[i] + o.lz[i] * o.gz[i]);
        gain -= c * c;
    }
    gain *= double(h) * double(h);
    constexpr double kAir = 101325.0;
    const double gas = (kAir + double(o.gauge)) * double(o.restVolume), least = 0.05 * double(o.restVolume);
    volume = std::max(volume, least);
    double p = gas / volume - kAir;
    for (int k = 0; k < 4; ++k) {
        const double V = std::max(volume + gain * p, least);
        p -= (p - gas / V + kAir) / (1.0 + gain * gas / (V * V));
    }
    const float push = float(p) * h * h;
    for (size_t i = 0; i < n; ++i) {
        const float k = push * o.ws[i];
        o.x[i] += k * o.gx[i]; o.y[i] += k * o.gy[i]; o.z[i] += k * o.gz[i];
    }
    for (const Loaded& l : o.loaded) {
        const size_t i = size_t(l.particle);
        const float c = push * (o.lx[i] * o.gx[i] + o.ly[i] * o.gy[i] + o.lz[i] * o.gz[i]);
        o.x[i] -= c * o.lx[i]; o.y[i] -= c * o.ly[i]; o.z[i] -= c * o.lz[i];
    }
}

void solveTethers(Object& o) {
    // the anchor feels the pull too, so the sum of momenta stays
    for (const Tether& t : o.tethers) {
        const Vec3 d = at(o, t.particle) - at(o, t.anchor);
        const float l2 = lengthSq(d);
        if (l2 <= t.length * t.length) continue;
        const float len = std::sqrt(l2);
        const Vec3 n = d * (1.0f / len), a = weigh(o, t.particle, n), b = weigh(o, t.anchor, n);
        const float w = dot(a, n) + dot(b, n);
        if (!(w > 0)) continue;
        const float s = (len - t.length) / w;
        setAt(o, t.particle, at(o, t.particle) - a * s);
        setAt(o, t.anchor, at(o, t.anchor) + b * s);
    }
}

}  // namespace

// ---------------------------------------------------------------- free motion

void moveFree(Object& o, const Step& s, float h, const Runner& run) {
    const SoftParams& p = *s.params;
    const V3x4 g = splat3(s.gravity.x * o.def.gravityScale * h, s.gravity.y * o.def.gravityScale * h, s.gravity.z * o.def.gravityScale * h);
    const F4 H = splat(h), calm = splat(1.0f / (1.0f + h * o.def.damping)), none = zero(), one = splat(1);
    const bool air = p.airDensity > 0 && o.def.drag > 0 && !o.area.empty();
    const F4 along = splat(0.5f * p.airDensity * o.def.drag * (1.0f - clampf(o.def.lift, 0, 1)) * h);
    const F4 across = splat(0.5f * p.airDensity * o.def.drag * clampf(o.def.lift, 0, 1) * h);
    const V3x4 wind = splat3(p.wind.x, p.wind.y, p.wind.z);
    const F4 top = splat(p.maxSpeed), top2 = splat(p.maxSpeed * p.maxSpeed);
    const bool plain = o.kind == SoftKind::Rope || o.kind == SoftKind::Strands;  // round: the air pushes across the line
    const int n = (o.n + 3) & ~3;
    run.chunks(n, kFree, [&](int, int b, int e, int) {
        for (size_t i = size_t(b); i < size_t(e); i += 4) {
            const F4 w = load(&o.w[i]);
            const M4 on = w > none;
            V3x4 v = load3(o.vx, o.vy, o.vz, i) + g;
            if (air) {
                // normal and wind-wise parts of the drag, taken at the end of the sub-step (never overshoots)
                const V3x4 u = wind - v, m = load3(o.nx, o.ny, o.nz, i);
                const F4 k = load(&o.area[i]) * w, speed = sqrt(dot(u, u));
                F4 un = dot(u, m), c1, c2;
                if (plain) {  // m is the tangent: only the part across it counts
                    const V3x4 a = u - m * un;
                    c1 = (along + across) * k * sqrt(dot(a, a));
                    v = v + a * (c1 / (one + c1));
                } else {
                    c1 = along * k * abs(un);
                    c2 = across * k * speed;
                    const F4 div = one / (one + c1 + c2);
                    v = v + (u * c1 + m * (c2 * un)) * div;
                }
            }
            v = v * calm;
            const F4 v2 = dot(v, v);
            const M4 fast = v2 > top2;
            if (any(fast)) v = v * select(fast, top / sqrt(max(v2, one)), one);
            v = {maskz(on, v.x), maskz(on, v.y), maskz(on, v.z)};
            const V3x4 x = load3(o.x, o.y, o.z, i);
            store(&o.px[i], x.x); store(&o.py[i], x.y); store(&o.pz[i], x.z);
            store(&o.vx[i], v.x); store(&o.vy[i], v.y); store(&o.vz[i], v.z);
            store(&o.x[i], x.x + v.x * H); store(&o.y[i], x.y + v.y * H); store(&o.z[i], x.z + v.z * H);
        }
    });
}

void finishVelocities(Object& o, const Step&, float h, const Runner& run) {
    const F4 k = splat(1.0f / h);
    run.chunks((o.n + 3) & ~3, kFree, [&](int, int b, int e, int) {
        for (size_t i = size_t(b); i < size_t(e); i += 4) {
            const V3x4 v = (load3(o.x, o.y, o.z, i) - load3(o.px, o.py, o.pz, i)) * k;
            store(&o.vx[i], v.x); store(&o.vy[i], v.y); store(&o.vz[i], v.z);
        }
    });
}

// The whole sheet at once, on its coarse copy.
void solveCoarse(Object& o, float h, const Runner& run, std::vector<Scratch>& scratch, bool odd) {
    Object& c = o.coarse[0];
    const int cx = int(o.lineX.size()), cy = int(o.lineY.size()), nx = o.gridX;
    for (int r = 0; r < cy; ++r) for (int k = 0; k < cx; ++k) {
        const size_t i = size_t(r * cx + k);
        const Vec3 p = at(o, o.lineY[size_t(r)] * nx + o.lineX[size_t(k)]);
        setAt(c, int(i), p);
        c.px[i] = p.x; c.py[i] = p.y; c.pz[i] = p.z;
        c.ws[i] = c.w[i];
        c.held[i] = 0;
    }
    // What is heavier than cloth: loads and holders.
    auto corners = [&](int particle, int (&i)[4], float (&f)[4]) {
        const int r = particle / nx, k = particle % nx, first = o.cellY[size_t(r)] * cx + o.cellX[size_t(k)];
        const float a = o.partX[size_t(k)], b = o.partY[size_t(r)];
        i[0] = first; i[1] = first + 1; i[2] = first + cx; i[3] = first + cx + 1;
        f[0] = (1 - a) * (1 - b); f[1] = a * (1 - b); f[2] = (1 - a) * b; f[3] = a * b;
    };
    int i[4];
    float f[4];
    auto weigh = [&](int particle, float w) {
        corners(particle, i, f);
        for (int j = 0; j < 4; ++j) if (f[j] > 0) { float& cw = c.ws[size_t(i[j])]; cw = w > 0 && cw > 0 ? 1.0f / (1.0f / cw + f[j] / w) : 0.0f; }
    };
    c.pins.clear();
    for (const Pin& p : o.pins) weigh(p.particle, p.felt);
    const bool loads = !o.loaded.empty();
    if (loads) {
        for (size_t k = 0; k < c.x.size(); ++k) {
            const float m = c.ws[k] > 0 ? 1.0f / c.ws[k] : 0.0f;
            for (size_t j = 0; j < 6; ++j) c.full[j][k] = j < 3 ? m : 0.0f;
        }
        for (const Loaded& l : o.loaded) {
            corners(l.particle, i, f);
            const float own = 1.0f / o.w[size_t(l.particle)], side = 1.0f / l.wt, more = 1.0f / l.wn - side;
            const Vec3 n = l.n;
            const float m[6] = {side - own + more * n.x * n.x, side - own + more * n.y * n.y, side - own + more * n.z * n.z, more * n.x * n.y, more * n.x * n.z, more * n.y * n.z};
            for (int j = 0; j < 4; ++j) if (f[j] > 0 && c.ws[size_t(i[j])] > 0) for (size_t q = 0; q < 6; ++q) c.full[q][size_t(i[j])] += f[j] * m[q];
        }
        // ws: the scale of W, by which the small matrices are made about 1
        for (size_t k = 0; k < size_t(cx * cy); ++k) if (c.ws[k] > 0) c.ws[k] = 3.0f / (c.full[0][k] + c.full[1][k] + c.full[2][k]);
    }
    for (ChainSet& s : c.chains) std::fill(s.heavy.begin(), s.heavy.end(), uint8_t(loads));
    for (const Pin& p : o.pins) {
        if (p.felt > 0) continue;
        corners(p.particle, i, f);
        for (int j = 0; j < 4; ++j) {
            if (!(f[j] > 0)) continue;
            int32_t& number = c.held[size_t(i[j])];
            if (number == 0) { c.pins.push_back({}); c.pins.back().particle = i[j]; number = int32_t(c.pins.size()); }
            c.pins[size_t(number - 1)].strength = (c.pins[size_t(number - 1)].push.x += f[j]);  // sum of the shares
        }
    }
    for (Pin& p : c.pins) p.push = {};
    for (ChainSet& s : c.chains) for (ChainGroup& g : s.groups) g.holds = !c.pins.empty();
    const Runner here{nullptr, run.jobs ? 0 : run.worker};
    for (int pass = 0; pass < 2; ++pass) for (int s = 0; s < 2; ++s) solveChains(c, c.chains[size_t(odd ? 1 - s : s)], h, here, scratch);
    // spread the motion
    float most = 0;
    for (size_t k = 0; k < size_t(cx * cy); ++k) {
        c.px[k] = c.x[k] - c.px[k]; c.py[k] = c.y[k] - c.py[k]; c.pz[k] = c.z[k] - c.pz[k];
        most = maxf(most, maxf(std::fabs(c.px[k]), maxf(std::fabs(c.py[k]), std::fabs(c.pz[k]))));
    }
    if (most > 1e-7f)
        run.chunks(o.gridY, 16, [&](int, int b, int e, int) {
            for (int r = b; r < e; ++r) {
                const size_t up = size_t(o.cellY[size_t(r)] * cx), down = up + size_t(cx);
                const float t = o.partY[size_t(r)];
                for (AVec<float>* a : {&o.x, &o.y, &o.z}) {
                    const float* d = (a == &o.x ? c.px : (a == &o.y ? c.py : c.pz)).data();
                    float* out = a->data() + r * nx;
                    float left = d[up] + (d[down] - d[up]) * t;
                    out[0] += left;
                    for (int k = 0; k + 1 < cx; ++k) {
                        const float right = d[up + size_t(k) + 1] + (d[down + size_t(k) + 1] - d[up + size_t(k) + 1]) * t, slope = right - left;
                        const int last = o.lineX[size_t(k) + 1];
                        int j = o.lineX[size_t(k)] + 1;
                        for (; j + 4 <= last + 1; j += 4) storeu(out + j, loadu(out + j) + splat(left) + splat(slope) * loadu(&o.partX[size_t(j)]));
                        for (; j <= last; ++j) out[j] = out[j] + left + slope * o.partX[size_t(j)];
                        left = right;
                    }
                }
            }
        });
    for (Pin& p : o.pins) {
        corners(p.particle, i, f);
        if (p.felt > 0) p.push += (soft::at(o, p.particle) - p.now) * (1.0f / p.felt);
        else for (int j = 0; j < 4; ++j) if (f[j] > 0) { const Pin& q = c.pins[size_t(c.held[size_t(i[j])] - 1)]; p.push += q.push * (f[j] / q.strength); }
        setAt(o, p.particle, p.now);
    }
}

void settlePins(Object& o) {
    for (Pin& p : o.pins) {
        const size_t i = size_t(p.particle);
        p.push += (soft::at(o, p.particle) - p.now) * (1.0f / o.ws[i]);
        setAt(o, p.particle, p.now);
        o.ws[i] = p.felt;
    }
}

void solveInside(Object& o, const Step&, float h, const Runner& run, std::vector<Scratch>& scratch, bool odd) {
    if (!o.hold.empty()) {  // strands swing back to their shape
        const F4 h2 = splat(h * h), one = splat(1), none = zero();
        run.chunks((o.n + 3) & ~3, kFree, [&](int, int b, int e, int) {
            for (size_t i = size_t(b); i < size_t(e); i += 4) {
                const F4 k = load(&o.hold[i]) * h2, s = maskz(load(&o.ws[i]) > none, k / (one + k));
                const V3x4 x = load3(o.x, o.y, o.z, i), y = x + (load3(o.gx, o.gy, o.gz, i) - x) * s;
                store(&o.x[i], y.x); store(&o.y[i], y.y); store(&o.z[i], y.z);
            }
        });
    }
    if (!o.coarse.empty() && !getenv("NC")) solveCoarse(o, h, run, scratch, odd);
    if (o.closed && o.gauge != 0 && o.restVolume > 0) solvePressure(o, h);
    const bool heavy = !o.loaded.empty();
    if (!o.tets.blocks.empty()) heavy ? solveTets<true>(o, h, run) : solveTets<false>(o, h, run);
    if (!o.bends.blocks.empty()) heavy ? solveBends<true>(o, h, run) : solveBends<false>(o, h, run);
    if (!o.pairs.blocks.empty()) heavy ? solvePairs<true>(o, h, run) : solvePairs<false>(o, h, run);
    if (!o.tethers.empty()) solveTethers(o);
    settlePins(o);
    const int m = int(o.chains.size());
    for (int c = 0; c < m; ++c) solveChains(o, o.chains[size_t(odd ? m - 1 - c : c)], h, run, scratch);
}

// ---------------------------------------------------------------- normals

namespace {
D3_INLINE void putNormal(Object& o, size_t i, V3x4 a, F4 scale) {
    const F4 len = sqrt(dot(a, a)), k = splat(1) / max(len, splat(1e-20f));
    storeu(&o.nx[i], a.x * k); storeu(&o.ny[i], a.y * k); storeu(&o.nz[i], a.z * k);
    storeu(&o.area[i], len * scale);
}
}  // namespace

void updateNormals(Object& o, const Runner& run) {
    if (o.kind == SoftKind::Rope || o.kind == SoftKind::Strands) {
        // tangents, for the air; `area` is the shadow of the piece and never changes
        const int step = o.kind == SoftKind::Strands ? 4 : 1, len = o.kind == SoftKind::Strands ? o.points : o.n;
        const int lines = o.kind == SoftKind::Strands ? (o.n + 3) / 4 / len : 1;
        run.chunks(lines, 64, [&](int, int b, int e, int) {
            for (int s = b; s < e; ++s)
                for (int k = 0; k < len; ++k) {
                    const int base = s * 4 * len, hi = base + std::min(k + 1, len - 1) * step, lo = base + std::max(k - 1, 0) * step, me = base + k * step;
                    if (step == 4) {
                        const size_t a = size_t(lo), c = size_t(hi), i = size_t(me);
                        const V3x4 d = load3(o.x, o.y, o.z, c) - load3(o.x, o.y, o.z, a);
                        const F4 f = splat(1) / max(sqrt(dot(d, d)), splat(1e-20f));
                        store(&o.nx[i], d.x * f); store(&o.ny[i], d.y * f); store(&o.nz[i], d.z * f);
                    } else {
                        const Vec3 d = normalize(at(o, hi) - at(o, lo));
                        o.nx[size_t(me)] = d.x; o.ny[size_t(me)] = d.y; o.nz[size_t(me)] = d.z;
                    }
                }
        });
        return;
    }
    if (o.gridX > 0 && !o.torn) {
        const int nx = o.gridX, ny = o.gridY;
        const F4 quarter = splat(0.25f);
        run.chunks(ny, 16, [&](int, int b, int e, int) {
            for (int r = b; r < e; ++r) {
                const int up = std::max(r - 1, 0) * nx, down = std::min(r + 1, ny - 1) * nx, me = r * nx;
                auto one = [&](int c) {
                    const Vec3 a = cross(at(o, down + c) - at(o, up + c), at(o, me + std::min(c + 1, nx - 1)) - at(o, me + std::max(c - 1, 0)));
                    const float l = length(a), k = l > 0 ? 1.0f / l : 0.0f;
                    const size_t i = size_t(me + c);
                    o.nx[i] = a.x * k; o.ny[i] = a.y * k; o.nz[i] = a.z * k; o.area[i] = 0.25f * l;
                };
                auto get3 = [&](int i) { return V3x4{loadu(&o.x[size_t(i)]), loadu(&o.y[size_t(i)]), loadu(&o.z[size_t(i)])}; };
                one(0);
                int c = 1;
                for (; c + 4 < nx; c += 4) putNormal(o, size_t(me + c), cross(get3(down + c) - get3(up + c), get3(me + c + 1) - get3(me + c - 1)), quarter);
                for (; c < nx; ++c) one(c);
            }
        });
        return;
    }
    std::fill(o.nx.begin(), o.nx.end(), 0.0f);
    std::fill(o.ny.begin(), o.ny.end(), 0.0f);
    std::fill(o.nz.begin(), o.nz.end(), 0.0f);
    for (size_t t = 0; t + 2 < o.shown.size(); t += 3) {
        const int a = int(o.shown[t]), b = int(o.shown[t + 1]), c = int(o.shown[t + 2]);
        const Vec3 s = cross(at(o, b) - at(o, a), at(o, c) - at(o, a));
        for (int i : {a, b, c}) { o.nx[size_t(i)] += s.x; o.ny[size_t(i)] += s.y; o.nz[size_t(i)] += s.z; }
    }
    const F4 sixth = splat(1.0f / 6.0f);
    for (size_t i = 0; i < size_t((o.n + 3) & ~3); i += 4) putNormal(o, i, load3(o.nx, o.ny, o.nz, i), sixth);
}

// ---------------------------------------------------------------- staying bent

// The rest shape creeps after the strain that is above the yield point; the volume stays.
void flow(Object& o, float dt) {
    if (!(o.yield < 1e29f)) return;
    for (size_t b = 0; b < o.tets.blocks.size(); ++b) {
        TetBlock& t = o.tets.blocks[b];
        for (int l = 0; l < 4; ++l) {
            if (!(t.volume[l] > 0)) continue;
            const Vec3 p0 = at(o, t.p[0][l]), e[3] = {at(o, t.p[1][l]) - p0, at(o, t.p[2][l]) - p0, at(o, t.p[3][l]) - p0};
            Vec3 F[3];
            for (int j = 0; j < 3; ++j) F[j] = e[0] * t.d[3 * j][l] + e[1] * t.d[3 * j + 1][l] + e[2] * t.d[3 * j + 2][l];
            Sym3 s{0.5f * dot(F[0], F[0]), 0.5f * dot(F[1], F[1]), 0.5f * dot(F[2], F[2]), 0.5f * dot(F[0], F[1]), 0.5f * dot(F[0], F[2]), 0.5f * dot(F[1], F[2])};
            const float mean = (s.xx + s.yy + s.zz) * (1.0f / 3.0f);
            s.xx -= mean; s.yy -= mean; s.zz -= mean;
            const float size = std::sqrt(s.xx * s.xx + s.yy * s.yy + s.zz * s.zz + 2 * (s.xy * s.xy + s.xz * s.xz + s.yz * s.yz));
            float& done = o.plastic[b * 4 + size_t(l)];
            if (!(size > o.yield) || done >= o.maxPlastic) continue;
            // no more than a tenth at once: the formula is of first order
            const float want = minf(minf((size - o.yield) * minf(1.0f, o.creep * dt), o.maxPlastic - done), 0.1f), k = want / size;
            done += want;
            const Mat3 g{{1 - k * s.xx, -k * s.xy, -k * s.xz}, {-k * s.xy, 1 - k * s.yy, -k * s.yz}, {-k * s.xz, -k * s.yz, 1 - k * s.zz}};
            const float fix = 1.0f / det::cbrt(dot(g.cx, cross(g.cy, g.cz)));
            Vec3 c[3];
            for (int j = 0; j < 3; ++j) c[j] = {t.d[3 * j][l], t.d[3 * j + 1][l], t.d[3 * j + 2][l]};
            const Vec3 col[3] = {g.cx, g.cy, g.cz};
            for (int j = 0; j < 3; ++j) {
                const Vec3 m = (c[0] * col[j].x + c[1] * col[j].y + c[2] * col[j].z) * fix;
                t.d[3 * j][l] = m.x; t.d[3 * j + 1][l] = m.y; t.d[3 * j + 2][l] = m.z;
            }
        }
    }
}

}  // namespace d3::phys::dim3::soft
