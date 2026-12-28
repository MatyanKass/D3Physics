// D3 Physics 3D: the inner forces of soft things, one sub-step at a time.
//
// Sources of the ideas (the code is our own):
//   compliant constraints, one pass per small step - Macklin et al. 2016 and 2019,
//     https://matthias-research.github.io/pages/publications/XPBD.pdf and smallsteps.pdf there
//   a line of constraints is a tridiagonal system, solved exactly - Deul et al. 2018, "Direct
//     Position-Based Solver for Stiff Rods", https://doi.org/10.1111/cgf.13326
//   isometric bending, |sum c_i x_i|^2 with constant c_i - Bergou et al. 2006, "A Quadratic Bending
//     Model for Inextensible Surfaces", https://doi.org/10.2312/SGP/SGP06/227-230
//   fixed corotational tetrahedra, mu |F - R|^2 + lambda / 2 (det F - 1)^2 - Stomakhin et al. 2012,
//     "Energetically Consistent Invertible Elasticity", https://doi.org/10.2312/SCA/SCA12/025-032,
//     as two constraints that are solved together, like Macklin, Mueller 2021 do for another
//     material, https://doi.org/10.1145/3487983.3488289
//   the rotation R by a few steps from the last one - Mueller et al. 2016, "A Robust Method to
//     Extract the Rotational Part of Deformations", https://doi.org/10.1145/2994258.2994269
#include <algorithm>
#include <cmath>
#include <cstring>

#include "soft_impl.h"

namespace d3::phys::dim3::soft {

using namespace simd;

namespace {

constexpr int kFree = 1024;  // particles per chunk of the simple loops

D3_INLINE V3x4 load3(const AVec<float>& x, const AVec<float>& y, const AVec<float>& z, size_t i) { return {load(&x[i]), load(&y[i]), load(&z[i])}; }

// ---------------------------------------------------------------- chains

D3_INLINE V3x4 zero3() { return splat3(0, 0, 0); }
D3_INLINE float sum4(F4 v) { alignas(16) float t[4]; store(t, v); return t[0] + t[1] + t[2] + t[3]; }

// One array of particles to one number of every node, four lanes per point, and back.
template <class At> D3_INLINE void lift(const float* p, int none, const ChainSet& s, const ChainGroup& g, At&& at) {
    const int n = g.points;
    if (g.mode == ChainGroup::Column) {
        const float* from = p + g.first;
        for (int k = 0; k < n; ++k, from += g.stride) at(k) = loadu(from);
    } else if (g.mode == ChainGroup::Row) {
        const float *a = p + g.first, *b = a + g.stride, *c = b + g.stride, *d = c + g.stride;
        int k = 0;
        for (; k + 4 <= n; k += 4) {
            F4 r0 = loadu(a + k), r1 = loadu(b + k), r2 = loadu(c + k), r3 = loadu(d + k);
            transpose(r0, r1, r2, r3);
            at(k) = r0; at(k + 1) = r1; at(k + 2) = r2; at(k + 3) = r3;
        }
        for (; k < n; ++k) at(k) = simd::set(a[k], b[k], c[k], d[k]);
    } else {
        const int32_t* i = &s.index[size_t(g.first)];
        const auto of = [&](int32_t j) { return p[j < 0 ? none : j]; };  // the last slot is always zero and never moves
        for (int k = 0; k < n; ++k, i += 4) at(k) = simd::set(of(i[0]), of(i[1]), of(i[2]), of(i[3]));
    }
}
template <class At> D3_INLINE void drop(float* p, const ChainSet& s, const ChainGroup& g, At&& at) {
    const int n = g.points;
    const auto put = [](float* to, F4 v) { storeu(to, v); };
    if (g.mode == ChainGroup::Column) {
        float* to = p + g.first;
        for (int k = 0; k < n; ++k, to += g.stride) put(to, at(k));
        return;
    }
    int k = 0;
    float *a = p + g.first, *b = a + g.stride, *c = b + g.stride, *d = c + g.stride;
    const bool row = g.mode == ChainGroup::Row;
    if (row) for (; k + 4 <= n; k += 4) {
        F4 r0 = at(k), r1 = at(k + 1), r2 = at(k + 2), r3 = at(k + 3);
        transpose(r0, r1, r2, r3);
        put(a + k, r0); put(b + k, r1); put(c + k, r2); put(d + k, r3);
    }
    for (; k < n; ++k) {
        alignas(16) float t[4];
        store(t, at(k));
        for (int l = 0; l < 4; ++l) { const int i = particleOf(s, g, k, l); if (i >= 0) p[i] = t[l]; }
    }
}
void gather(const Object& o, const ChainSet& s, const ChainGroup& g, Node* node) {
    const int none = int(o.x.size()) - 1;
    lift(o.x.data(), none, s, g, [&](int k) -> F4& { return node[k].x.x; });
    lift(o.y.data(), none, s, g, [&](int k) -> F4& { return node[k].x.y; });
    lift(o.z.data(), none, s, g, [&](int k) -> F4& { return node[k].x.z; });
    lift(o.ws.data(), none, s, g, [&](int k) -> F4& { return node[k].w; });
}
void scatter(Object& o, const ChainSet& s, const ChainGroup& g, const Node* node) {
    drop(o.x.data(), s, g, [&](int k) { return node[k].x.x; });
    drop(o.y.data(), s, g, [&](int k) { return node[k].x.y; });
    drop(o.z.data(), s, g, [&](int k) { return node[k].x.z; });
}
void gatherShape(const Object& o, const ChainGroup& g, Node* node) {
    for (int k = 0; k < g.points; ++k) node[k].e = load3(o.gx, o.gy, o.gz, size_t(g.first + k * g.stride));
}

// The same as bendChain, but all points at once: (J W J^T + give) lambda = J x has five diagonals.
// A wire is thousands of times stiffer than its masses / h^2; one after the other the points would
// lose nearly all of that. Nothing moves yet: Node::d is the push on every point.
void bendStiff(Node* node, int points, const EdgeLanes* edge, F4 give, bool shaped) {
    const F4 two = splat(2), four = splat(4), none = zero(), one = splat(1);
    F4 d1 = none, d2 = none, l1 = none;          // inverse pivots of the two rows before; L(k - 1, k - 2)
    V3x4 r1 = zero3(), r2 = r1;
    M4 before = none > none, second = before;    // whether those rows exist
    for (int k = 1; k + 1 < points; ++k) {
        const Node &A = node[k - 1], &B = node[k], &C = node[k + 1];
        const M4 on = (loadu(edge[k - 1].rest) >= none) & (loadu(edge[k].rest) >= none);
        V3x4 g = A.x - B.x * two + C.x;
        if (shaped) g = g - (A.e - B.e * two + C.e);
        const F4 a1 = maskz(on & before, none - two * (A.w + B.w)), a2 = maskz(on & second, A.w);
        const F4 all = A.w + four * B.w + C.w, t = a1 - a2 * l1, u1 = t * d1, u2 = a2 * d2;
        const F4 pivot = maskz(on, one / (all + max(give, splat(1e-5f) * all) - a2 * u2 - t * u1));
        const V3x4 r = (g - r1 * u1 - r2 * u2) * maskz(on, one);
        Node& O = node[k];
        O.d = r * pivot; O.q = u1; O.lam = u2;
        r2 = r1; r1 = r; d2 = d1; d1 = pivot; l1 = u1; second = before; before = on;
    }
    // back: lambda, and at once what it does to the point after
    V3x4 y1 = zero3(), y2 = y1;                  // lambda of k + 1, k + 2
    F4 m1 = none, i1 = none, i2 = none;          // L(k + 1, k), L(k + 1, k - 1), L(k + 2, k)
    for (int k = points - 1; k >= 0; --k) {
        Node& O = node[k];
        const bool inner = k > 0 && k + 1 < points;
        const V3x4 y = inner ? O.d - y1 * m1 - y2 * i2 : zero3();
        m1 = inner ? O.q : none; i2 = i1; i1 = inner ? O.lam : none;
        if (k + 1 < points) node[k + 1].d = y1 * two - y - y2;
        y2 = y1; y1 = y;
    }
    node[0].d = zero3() - y2;
}

// Slide: some points lie on a surface that does not give way. They move along it only: W = w (1 - n n^T).
template <bool Slide> D3_INLINE V3x4 inPlane(const Node& p, V3x4 v) {
    if (Slide && p.rides) v = v - p.n * dot(p.n, v);
    return v;
}
template <bool Slide> D3_INLINE V3x4 respond(const Node& p, V3x4 push) { return inPlane<Slide>(p, push) * p.w; }
template <bool Slide> D3_INLINE void note(Node& p, V3x4 push) {
    if (Slide && p.rides) p.push = p.push + push;
}

// a - 2b + c -> 0 (or the value it has in the rest shape): bending, every point as if it were the
// only one. That is stable while `give` is more than 2 w (the largest factor of J W J^T is 16 w, its
// diagonal 6 w), and stiffer lines go to bendStiff.
template <bool Slide>
void bendChain(Node* node, int points, const EdgeLanes* edge, F4 give, bool shaped) {
    if (points < 3) return;
    const F4 four = splat(4), none = zero(), tiny = splat(1e-12f), one = splat(1);
    const auto way = [&](int k) {                // from k to k + 1, less what it is in the rest shape
        const V3x4 d = node[k + 1].x - node[k].x;
        return shaped ? d - (node[k + 1].e - node[k].e) : d;
    };
    V3x4 d = way(0), lam = zero3(), turn = lam;  // turn: how lambda grows from the point before to this one
    F4 wa = node[0].w, wb = node[1].w;
    M4 on = loadu(edge[0].rest) >= none;
    const auto move = [&](Node& p, V3x4 push) { note<Slide>(p, push); p.x = p.x + respond<Slide>(p, push); };
    for (int k = 1; k + 1 < points; ++k) {
        const V3x4 next = way(k);
        const M4 is = loadu(edge[k].rest) >= none;
        const F4 wc = node[k + 1].w;
        const V3x4 now = (next - d) * maskz(on & is, one / max(wa + four * wb + wc + give, tiny)), grows = now - lam;
        move(node[k - 1], turn - grows);
        lam = now; turn = grows; d = next; on = is; wa = wb; wb = wc;
    }
    move(node[points - 2], turn + lam);
    move(node[points - 1], zero3() - lam);
}

// All lengths of the line at once: (J W J^T + compliance) lambda = C is tridiagonal.
// lambda is force * h^2 (positive: tension).
// held(k, push): notes what pulls at the pinned particles and returns the inverse masses to move with: 0 for them.
// crossed: Node::drag is the sideways stiffness of the lines that cross this one; lost: what it swallowed.
// slack: 1 where an edge was hardly pushing at the end of the last sub-step.
// Slide: Node::push gets what the line puts on every point.
// Returns whether the line is taut: then Node::stiff is its own tension / length, of the edge after the point.
template <bool Slide, class Held>
bool stretchChain(Node* node, int points, const EdgeLanes* edge, float ih2, float slackening, float damp, float* longer, float* slack, float* pull, bool holds, bool crossed, Vec3& lost, Held&& held) {
    const F4 none = zero(), tiny = splat(1e-12f), one = splat(1), four = splat(4), k1 = splat(ih2 * slackening);
    // Kelvin-Voigt: force = k (e + relax de/dt). Written out, the stiffness grows by 1 / (1 - damp) and
    // the last elongation, times damp, is not resisted; damp = relax / (relax + h).
    const F4 keep = splat(damp), kt = splat(ih2 * (1 - damp));
    const int m = points - 1;
    {
        V3x4 e = zero3();
        F4 slip = none;                          // of the direction before along the normal
        for (int k = 0; k < m; ++k) {
            Node &A = node[k], &B = node[k + 1];
            const F4 rest = loadu(edge[k].rest), soft = loadu(edge[k].k);
            const V3x4 d = B.x - A.x;
            const F4 len = sqrt(dot(d, d));
            const M4 on = rest >= none;
            const V3x4 now = d * maskz(on, one / max(len, tiny));
            const F4 c = maskz(on, len - rest - keep * load(longer + 4 * k));
            F4 sum = A.w + B.w, off = dot(e, now);    // off: minus the entry beside the diagonal
            if (Slide && (A.rides | B.rides)) {
                const F4 a = A.rides ? dot(A.n, now) : none, b = B.rides ? dot(B.n, now) : none;
                sum = max(A.w * (one - a * a) + B.w * (one - b * b), none);
                off = off - slip * a;
                slip = b;
            }
            const F4 dia = sum + soft * kt;
            // A thread hardly pushes: by its own compliance or four times its lightness, whichever is
            // more. The sign of the force decides, so it is limited on the way back, not here: a taut
            // line full of tiny errors must pull as one.
            const F4 low = min(c, none) / max(sum + max(soft * k1, four * sum), tiny);
            A.e = now; A.d = {c, off * A.w, dia}; A.low = low;
            A.on = on & ((Slide ? dia : sum) > none);
            A.cut = (load(slack + 4 * k) > none) & (c < none);
            e = now;
        }
    }
    // A cut edge pushes with its limit, whatever the others do. Which edges those are is a guess, the
    // ones of the last sub-step; where it is wrong and matters (a crumpled line: the neighbours would
    // get a pull that holds against a push which does not exist) the line is solved again with those
    // known that push too much, and those let go that would pull after all (a primal-dual active set).
    const F4 part = splat(0.2f);                 // of the length of an edge: an error that matters
    for (int pass = 0; pass < 6; ++pass) {
        F4 inv = none, r = none, known = none, lam = none;
        for (int k = 0; k < m; ++k) {
            Node& A = node[k];
            const F4 c = A.d.x, off = A.d.y, dia = A.d.z, q = off * inv;
            r = c + q * r + off * known;
            inv = select(A.cut, none, maskz(A.on, one / max(dia - off * q, tiny)));
            known = maskz(A.cut, A.low);
            A.q = q; A.lam = r * inv;
        }
        M4 wrong = none > none, some = wrong;
        F4 q = none;
        for (int k = m - 1; k >= 0; --k) {
            Node& E = node[k];
            const F4 raw = E.lam + q * lam;
            const M4 less = raw < E.low, cut = E.cut | less;
            if (any(less)) wrong = wrong | ((E.low - raw) * (E.w + node[k + 1].w) > part * abs(loadu(edge[k].rest)));
            lam = select(cut, E.low, raw);
            E.cut = cut;
            E.lam = lam;
            q = E.q;
            some = some | cut;
        }
        if (!any(some)) break;
        F4 last = none;
        for (int k = 0; k < m; ++k) {
            Node& E = node[k];
            const F4 dia = E.d.z, more = E.d.x + E.d.y * last + (k + 1 < m ? node[k + 1].d.y * node[k + 1].lam : none) - E.low * dia;
            const M4 pulls = E.cut & (more > none);
            if (any(pulls)) {
                wrong = wrong | (pulls & (more * (E.w + node[k + 1].w) > part * abs(loadu(edge[k].rest)) * dia));
                E.cut = E.cut & (more <= none);
            }
            last = E.lam;
        }
        if (!any(wrong)) break;
    }
    M4 tight = none > none;                      // stiffness across the line, tension / length, against the mass
    for (int k = 0; k < m; ++k) {
        const Node& E = node[k];
        const F4 lam = E.lam;
        tight = tight | (lam * (E.w + node[k + 1].w) > splat(0.25f) * abs(loadu(edge[k].rest)));
        float* e = longer + 4 * k;
        store(e, maskz(lam > none, loadu(edge[k].k) * kt * lam + keep * load(e)));
        store(slack + 4 * k, maskz(E.cut, one));
        if (pull) store(pull + 4 * k, load(pull + 4 * k) + lam);
    }
    const bool taut = any(tight);
    if (crossed && !taut) {
        M4 much = none > none;
        for (int k = 0; k <= m; ++k) much = much | (node[k].w * node[k].drag > splat(0.25f));
        crossed = any(much);
    }
    V3x4 had = zero3();
    if (!taut && !crossed) {
        for (int k = 0; k <= m; ++k) {
            Node& P = node[k];
            V3x4 push = zero3() - had;
            if (k < m) { had = P.e * P.lam; push = push + had; }
            if (holds) P.w = held(k, push, P.w);
            note<Slide>(P, push);
            P.x = P.x + respond<Slide>(P, push);
        }
        return false;
    }
    // A light line under high tension: the pushes turn as the line moves, and taken as they are they
    // would throw it sideways past its place, farther every time. So the part of the push across the
    // line moves it by D with (1 / w + tension / length * second difference) D = push: again
    // tridiagonal, stable at any tension, and the sum of momenta stays. (Tournier et al. 2015,
    // "Stable Constrained Dynamics", https://doi.org/10.1145/2766969, put this stiffness into the
    // whole system; for a line the two directions can be taken apart.)
    // On a surface D is kept in the tangent plane at every step of the elimination. That is exact
    // where the surface is flat, and errs by the square of the angle between neighbours elsewhere.
    V3x4 d = zero3(), e = d;
    F4 c = none, before = none;
    for (int k = 0; k <= m; ++k) {
        Node& P = node[k];
        V3x4 push = zero3() - had, t = e;
        F4 after = none;
        if (k < m) {
            had = P.e * P.lam; push = push + had;
            e = P.e; t = t + e;
            after = max(P.lam, none) / max(loadu(edge[k].rest), tiny);
        }
        if (holds) P.w = held(k, push, P.w);
        note<Slide>(P, push);
        const F4 back = P.w * before, next = P.w * after;
        F4 pivot = one + back + next - back * c;
        if (crossed) pivot = pivot + P.w * P.drag;
        const F4 tt = max(dot(t, t), tiny), i = one / (pivot * tt), inv = tt * i;  // one division for both
        const V3x4 along = t * (dot(push, t) * (pivot * i));         // as it is
        P.x = P.x + respond<Slide>(P, along);
        d = inPlane<Slide>(P, (push - along) * P.w + d * back) * inv;
        c = next * inv;
        P.d = d; P.q = c; P.stiff = after;
        before = after;
    }
    d = zero3();
    V3x4 swallowed = d;
    for (int k = m; k >= 0; --k) {
        Node& P = node[k];
        d = inPlane<Slide>(P, P.d + d * P.q);
        P.x = P.x + d;
        P.d = d;
        if (crossed) swallowed = swallowed + d * P.drag;  // (d = 0 where it is held)
    }
    if (crossed) lost = {sum4(swallowed.x), sum4(swallowed.y), sum4(swallowed.z)};
    // The turn of the line next to a pin changes what pulls at the pin.
    if (holds || Slide) for (int k = 0; k <= m; ++k) {
        if (!holds && !node[k].rides) continue;
        V3x4 more = zero3();
        if (k > 0) more = (node[k - 1].d - node[k].d) * node[k - 1].stiff;
        if (k < m) more = more + (node[k + 1].d - node[k].d) * node[k].stiff;
        if (holds) held(k, more, none);
        note<Slide>(node[k], more);
    }
    return taut;
}

// Where one point after the other would lose more than a small part of the stiffness.
bool stiffBend(const Object& o, const ChainSet& s, float h) { return s.bend < 6 * o.lightest * h * h; }

// Bending that has to be solved as a whole, and that of lines with loads. Before the loads are
// settled: bound particles move with their share of the body and hand it over then.
void solveBending(Object& o, ChainSet& s, float h, const Runner& run, std::vector<LineScratch>& scratch) {
    if (!(s.bend > 0)) return;
    const bool all = stiffBend(o, s, h);
    if (!all && o.bound.empty()) return;
    const F4 give = splat(s.bend / (h * h));
    run.chunks(int(s.groups.size()), s.grain, [&](int, int b, int e, int worker) {
        Node* node = scratch[size_t(worker)].node.data();
        for (int i = b; i < e; ++i) {
            const ChainGroup& g = s.groups[size_t(i)];
            const bool heavy = s.heavy[size_t(i)] != 0;
            if (!all && s.heavy[size_t(i)] != 2) continue;
            gather(o, s, g, node);
            if (s.shaped) gatherShape(o, g, node);
            bendStiff(node, g.points, &s.edges[size_t(g.edges)], give, s.shaped);
            if (!heavy) {
                for (int k = 0; k < g.points; ++k) { Node& P = node[k]; P.x = P.x + P.d * P.w; }
                scatter(o, s, g, node);
                continue;
            }
            for (int k = 0; k < g.points; ++k) {
                alignas(16) float t[3][4];
                store(t[0], node[k].d.x); store(t[1], node[k].d.y); store(t[2], node[k].d.z);
                for (int l = 0; l < 4; ++l) { const int p = particleOf(s, g, k, l); if (p >= 0) setAt(o, p, at(o, p) + weigh(o, p, {t[0][l], t[1][l], t[2][l]})); }
            }
        }
    });
}

template <bool Slide>
void solveLine(Object& o, ChainSet& s, size_t i, bool crossed, bool soft, float h, Node* node) {
    const ChainGroup& g = s.groups[i];
    const EdgeLanes* edge = &s.edges[size_t(g.edges)];
    const float ih2 = 1.0f / (h * h), damp = s.relax / (s.relax + h);
    const int none = int(o.x.size()) - 1;
    gather(o, s, g, node);
    int32_t lanes[4];
    const auto who = [&](int k) { for (int l = 0; l < 4; ++l) { const int p = particleOf(s, g, k, l); lanes[l] = p < 0 ? none : p; } };
    if constexpr (Slide) for (int k = 0; k < g.points; ++k) {
        Node& p = node[k];
        const uint8_t* c = o.carries.data();
        if (g.mode == ChainGroup::Column) std::memcpy(&p.rides, c + g.first + k * g.stride, 4);
        else { who(k); p.rides = c[lanes[0]] | c[lanes[1]] | c[lanes[2]] | c[lanes[3]]; }
        if (!p.rides) continue;
        who(k);
        p.n = {pick(o.ux.data(), lanes), pick(o.uy.data(), lanes), pick(o.uz.data(), lanes)};
        p.push = zero3();
    }
    if (s.shaped) gatherShape(o, g, node);
    auto held = [&](int k, V3x4 push, F4 w) {
        alignas(16) float t[4][4];
        store(t[0], push.x); store(t[1], push.y); store(t[2], push.z); store(t[3], w);
        for (int l = 0; l < 4; ++l) {
            const int p = particleOf(s, g, k, l);
            if (p < 0 || o.held[size_t(p)] == 0 || o.boundOf[size_t(p)] >= 0) continue;
            o.pins[size_t(o.held[size_t(p)] - 1)].push += Vec3{t[0][l], t[1][l], t[2][l]};
            t[3][l] = 0;
        }
        return load(t[3]);
    };
    if (soft) bendChain<Slide>(node, g.points, edge, splat(s.bend * ih2), s.shaped);
    if (crossed) {
        const ChainSet* had = nullptr;
        for (const ChainSet& t : o.chains) {
            if (&t == &s || !t.anyTaut) continue;
            if (!had) lift(t.across.data(), none, s, g, [&](int k) -> F4& { return node[k].drag; });
            else {
                lift(t.across.data(), none, s, g, [&](int k) -> F4& { return node[k].q; });
                for (int k = 0; k < g.points; ++k) node[k].drag += node[k].q;
            }
            had = &t;
        }
        if constexpr (Slide) for (int k = 0; k < g.points; ++k) if (node[k].rides) node[k].drag = maskz(dot(node[k].n, node[k].n) <= zero(), node[k].drag);
    }
    Vec3& lost = s.lost[i] = {};
    float *longer = &s.longer[size_t(g.edges) * 4], *pull = s.pull.empty() ? nullptr : &s.pull[size_t(g.edges) * 4];
    const bool taut = stretchChain<Slide>(node, g.points, edge, ih2, s.slackening, damp, longer, &s.slack[size_t(g.edges) * 4], pull, g.holds, crossed, lost, held);
    scatter(o, s, g, node);
    if constexpr (Slide) for (int k = 0; k < g.points; ++k) {
        if (!node[k].rides) continue;
        alignas(16) float t[3][4];
        store(t[0], node[k].push.x); store(t[1], node[k].push.y); store(t[2], node[k].push.z);
        who(k);
        for (int l = 0; l < 4; ++l) if (o.carries[size_t(lanes[l])]) { const size_t p = size_t(lanes[l]); o.fx[p] += t[0][l]; o.fy[p] += t[1][l]; o.fz[p] += t[2][l]; }
    }
    if (!taut && !s.taut[i]) return;
    s.taut[i] = taut;
    drop(s.across.data(), s, g, [&](int k) { return !taut ? zero() : (k > 0 ? node[k - 1].stiff : zero()) + node[k].stiff; });
}

// All lines but those with a particle on a body that moves: solveBound.
void solveChains(Object& o, ChainSet& s, bool crossed, float h, const Runner& run, std::vector<LineScratch>& scratch) {
    const bool soft = s.bend > 0 && !stiffBend(o, s, h);
    run.chunks(int(s.groups.size()), s.grain, [&](int, int b, int e, int worker) {
        Node* node = scratch[size_t(worker)].node.data();
        for (size_t i = size_t(b); i < size_t(e); ++i) {
            if (s.heavy[i] == 0) solveLine<false>(o, s, i, crossed, soft, h, node);
            else if (s.heavy[i] == 1) solveLine<true>(o, s, i, crossed, soft, h, node);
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

// Row: sheets. Four of them are neighbours in a row at both ends, but for the last ones of a row.
template <bool Heavy, bool Row>
void solvePairs(Object& o, float h, const Runner& run) {
    const F4 k0 = splat(1.0f / (h * h)), k1 = k0 * splat(o.pairScale), none = zero(), tiny = splat(1e-12f), one = splat(1);
    const int last = int(o.x.size()) - 1;
    float *X = o.x.data(), *Y = o.y.data(), *Z = o.z.data();
    const float* W = o.ws.data();
    const uint8_t* loads = o.carries.data();
    const auto carries = [&](const int32_t* i) {
        return (loads[i[0]] | loads[i[1]] | loads[i[2]] | loads[i[3]]) != 0;
    };
    const auto put = [&](const int32_t* i, bool row, V3x4 p) {
        if (row) { storeu(X + i[0], p.x); storeu(Y + i[0], p.y); storeu(Z + i[0], p.z); }
        else give(o, i, false, p, last);
    };
    for (int c = 0; c < o.pairs.colors(); ++c) {
        const PairBlock* blocks = o.pairs.blocks.data() + o.pairs.start[size_t(c)];
        run.chunks(o.pairs.start[size_t(c) + 1] - o.pairs.start[size_t(c)], 64, [&](int, int b, int e, int) {
            for (int i = b; i < e; ++i) {
                const PairBlock& p = blocks[i];
                V3x4 A, B;
                F4 wa, wb;
                const bool ra = Row ? p.a[3] == p.a[0] + 3 : inRow(p.a), rb = Row ? ra : inRow(p.b);
                if (ra && rb) {
                    A = {loadu(X + p.a[0]), loadu(Y + p.a[0]), loadu(Z + p.a[0])}; wa = loadu(W + p.a[0]);
                    B = {loadu(X + p.b[0]), loadu(Y + p.b[0]), loadu(Z + p.b[0])}; wb = loadu(W + p.b[0]);
                } else {
                    take(o, p.a, ra, A, wa);
                    take(o, p.b, rb, B, wb);
                }
                const F4 rest = load(p.rest);
                const V3x4 d = B - A;
                const F4 len = sqrt(dot(d, d)), cc = len - rest, soft = load(p.k) * select(cc < none, k1, k0);
                if (Heavy && (carries(p.a) || carries(p.b))) {
                    const V3x4 la = takeLoad(o, p.a), lb = takeLoad(o, p.b), n = d * (one / max(len, tiny));
                    const F4 na = dot(la, n), nb = dot(lb, n);
                    const F4 s = maskz(rest >= none, cc / max(wa - na * na + wb - nb * nb + soft, tiny));
                    put(p.a, ra, A + (n * wa - la * na) * s);
                    put(p.b, rb, B - (n * wb - lb * nb) * s);
                    continue;
                }
                const V3x4 move = d * maskz(rest >= none, cc / max((wa + wb + soft) * len, tiny));
                put(p.a, ra, A + move * wa);
                put(p.b, rb, B - move * wb);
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
    const F4 softMu = splat(ih2 / (2 * o.mu)), softLa = splat(ih2 / maxf(o.lambda, 1e-6f * o.mu));
    const F4 tiny = splat(1e-20f), none = zero(), one = splat(1), two = splat(2);
    const int last = int(o.x.size()) - 1;
    for (int c = 0; c < o.tets.colors(); ++c) {
        const int first = o.tets.start[size_t(c)], count = o.tets.start[size_t(c) + 1] - first;
        run.chunks(count, 32, [&](int, int b, int e, int) {
            for (int i = first + b; i < first + e; ++i) {
                TetBlock& t = o.tets.blocks[size_t(i)];
                V3x4 p[4], F[3];
                F4 w[4], d[9];
                for (int j = 0; j < 4; ++j) take(o, t.p[j], false, p[j], w[j]);
                for (int j = 0; j < 9; ++j) d[j] = load(t.d[j]);
                const V3x4 e1 = p[1] - p[0], e2 = p[2] - p[0], e3 = p[3] - p[0];
                for (int j = 0; j < 3; ++j) F[j] = e1 * d[3 * j] + e2 * d[3 * j + 1] + e3 * d[3 * j + 2];
                const F4 volume = load(t.volume), iv = one / max(volume, tiny);
                const M4 on = volume > none;
                // the rotation nearest to F, from that of the last sub-step
                F4 qx = load(t.q[0]), qy = load(t.q[1]), qz = load(t.q[2]), qw = load(t.q[3]);
                V3x4 R[3];
                for (int turn = 0;; ++turn) {
                    R[0] = {one - two * (qy * qy + qz * qz), two * (qx * qy + qw * qz), two * (qx * qz - qw * qy)};
                    R[1] = {two * (qx * qy - qw * qz), one - two * (qx * qx + qz * qz), two * (qy * qz + qw * qx)};
                    R[2] = {two * (qx * qz + qw * qy), two * (qy * qz - qw * qx), one - two * (qx * qx + qy * qy)};
                    if (turn == 2) break;
                    const F4 along = max(abs(dot(R[0], F[0]) + dot(R[1], F[1]) + dot(R[2], F[2])), splat(1e-6f));
                    const V3x4 g = (cross(R[0], F[0]) + cross(R[1], F[1]) + cross(R[2], F[2])) * (splat(0.75f) / along);
                    const F4 nx = qx + g.x * qw + g.y * qz - g.z * qy, ny = qy + g.y * qw + g.z * qx - g.x * qz;
                    const F4 nz = qz + g.z * qw + g.x * qy - g.y * qx, nw = qw - g.x * qx - g.y * qy - g.z * qz;
                    const F4 il = one / sqrt(nx * nx + ny * ny + nz * nz + nw * nw);
                    qx = nx * il; qy = ny * il; qz = nz * il; qw = nw * il;
                }
                store(t.q[0], qx); store(t.q[1], qy); store(t.q[2], qz); store(t.q[3], qw);
                // shape: |F - R|; size: det F
                const V3x4 D[3] = {F[0] - R[0], F[1] - R[1], F[2] - R[2]};
                const F4 r = sqrt(dot(D[0], D[0]) + dot(D[1], D[1]) + dot(D[2], D[2])), ir = one / max(r, splat(1e-12f));
                const V3x4 co[3] = {cross(F[1], F[2]), cross(F[2], F[0]), cross(F[0], F[1])};
                const F4 size = dot(F[0], co[0]) - one;
                V3x4 a[4], v[4];
                for (int k = 0; k < 3; ++k) {
                    a[k + 1] = (D[0] * d[k] + D[1] * d[3 + k] + D[2] * d[6 + k]) * ir;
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
    double volume = 0, start = 0;
    for (size_t t = 0; t + 2 < o.shown.size(); t += 3) {
        const int a = int(o.shown[t]), b = int(o.shown[t + 1]), c = int(o.shown[t + 2]);
        const Vec3 pa = at(o, a), pb = at(o, b), pc = at(o, c), s = cross(pb - pa, pc - pa) * (1.0f / 6.0f);
        volume += double(dot(pa, s));
        start += double(dot(before(o, a), cross(before(o, b) - before(o, a), before(o, c) - before(o, a)))) / 6;
        for (int i : {a, b, c}) { o.gx[size_t(i)] += s.x; o.gy[size_t(i)] += s.y; o.gz[size_t(i)] += s.z; }
    }
    double gain = 0;
    for (size_t i = 0; i < n; ++i) gain += double(o.ws[i]) * double(o.gx[i] * o.gx[i] + o.gy[i] * o.gy[i] + o.gz[i] * o.gz[i]);
    for (const Bound& l : o.bound) {
        const size_t i = size_t(l.particle);
        const double c = double(o.lx[i] * o.gx[i] + o.ly[i] * o.gy[i] + o.lz[i] * o.gz[i]);
        gain -= c * c;
    }
    gain *= double(h) * double(h);
    constexpr double kAir = 101325.0;
    const double gas = (kAir + double(o.gauge)) * double(o.restVolume), least = 0.05 * double(o.restVolume);
    // p = gas / V - air and V = volume + gain p: a quadratic equation for V. The threads and what
    // touches the skin will push it back afterwards: about as much as in the last sub-step.
    const double free = volume;
    if (o.freeVolume > 0) volume += start - o.freeVolume;
    volume = std::max(volume, least);
    const double b = volume - gain * kAir, c = gain * gas, root = std::sqrt(b * b + 4 * c);
    const double V = b > 0 ? 0.5 * (b + root) : 2 * c / (root - b), p = gas / std::max(V, least) - kAir;
    o.freeVolume = free + gain * p;
    const float push = float(p) * h * h;
    for (size_t i = 0; i < n; ++i) {
        const float k = push * o.ws[i];
        o.x[i] += k * o.gx[i]; o.y[i] += k * o.gy[i]; o.z[i] += k * o.gz[i];
    }
    for (const Bound& l : o.bound) {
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
    const bool flutters = o.flutter > 0 && p.airDensity > 0, air = !flutters && p.airDensity > 0 && o.def.drag > 0 && !o.area.empty();
    const F4 along = splat(0.5f * p.airDensity * o.def.drag * (1.0f - clampf(o.def.lift, 0, 1)) * h);
    const F4 across = splat(0.5f * p.airDensity * o.def.drag * clampf(o.def.lift, 0, 1) * h);
    const V3x4 wind = splat3(p.wind.x, p.wind.y, p.wind.z);
    const F4 top = splat(p.maxSpeed), top2 = splat(p.maxSpeed * p.maxSpeed);
    const bool plain = o.kind == SoftKind::Rope || o.kind == SoftKind::Strands;  // round: the air pushes across the line
    const int n = (o.n + 3) & ~3;
    run.chunks(n, kFree, [&](int, int b, int e, int) {
        float *X = o.x.data(), *Y = o.y.data(), *Z = o.z.data(), *PX = o.px.data(), *PY = o.py.data(), *PZ = o.pz.data(), *VX = o.vx.data(), *VY = o.vy.data(), *VZ = o.vz.data();
        const float *NX = o.nx.data(), *NY = o.ny.data(), *NZ = o.nz.data(), *mass = o.w.data(), *area = o.area.data();
        for (size_t i = size_t(b); i < size_t(e); i += 4) {
            const F4 w = load(mass + i);
            const M4 on = w > none;
            const V3x4 had{load(VX + i), load(VY + i), load(VZ + i)};
            V3x4 v = had + g;
            if (air) {
                // normal and wind-wise parts of the drag; at most all of the difference within a sub-step
                const V3x4 u = wind - had, m{load(NX + i), load(NY + i), load(NZ + i)};
                const F4 k = load(area + i) * w, speed = sqrt(dot(u, u));
                F4 un = dot(u, m), c1, c2;
                if (plain) {  // m is the tangent: only the part across it counts
                    const V3x4 a = u - m * un;
                    c1 = (along + across) * k * sqrt(dot(a, a));
                    v = v + a * min(c1, one);
                } else {
                    c1 = along * k * abs(un);
                    c2 = across * k * speed;
                    const F4 div = one / max(one, c1 + c2);
                    v = v + (u * c1 + m * (c2 * un)) * div;
                }
            }
            if (flutters) v = v + V3x4{load(&o.bx[i]), load(&o.by[i]), load(&o.bz[i])};
            v = v * calm;
            const F4 v2 = dot(v, v);
            const M4 fast = v2 > top2;
            if (any(fast)) v = v * select(fast, top / sqrt(max(v2, one)), one);
            v = {maskz(on, v.x), maskz(on, v.y), maskz(on, v.z)};
            const V3x4 x{load(X + i), load(Y + i), load(Z + i)}, to = x + v * H;
            store(PX + i, x.x); store(PY + i, x.y); store(PZ + i, x.z);
            store(VX + i, v.x); store(VY + i, v.y); store(VZ + i, v.z);
            store(X + i, to.x); store(Y + i, to.y); store(Z + i, to.z);
        }
    });
}

// A sheet that cannot stretch does not fit on a round body: threads and diagonals disagree by a
// millimetre and answer each other in turns, so the folds flutter and creep for ever. Once the
// whole object hardly gets anywhere, a growing part of every move is taken back. What is in
// balance stays in balance; the rest fades until the object can sleep.
void settleDown(Object& o, const Runner& run) {
    const F4 back = splat(o.ease);
    run.chunks((o.n + 3) & ~3, kFree, [&](int, int b, int e, int) {
        for (size_t i = size_t(b); i < size_t(e); i += 4) {
            const M4 on = load(&o.ws[i]) > zero();
            const V3x4 x = load3(o.x, o.y, o.z, i), d = (load3(o.px, o.py, o.pz, i) - x) * maskz(on, back);
            store(&o.x[i], x.x + d.x); store(&o.y[i], x.y + d.y); store(&o.z[i], x.z + d.z);
        }
    });
}

void slowDown(Object& o, const Runner& run) {
    const F4 left = splat(1 - o.ease);
    run.chunks((o.n + 3) & ~3, kFree, [&](int, int b, int e, int) {
        for (size_t i = size_t(b); i < size_t(e); i += 4) { store(&o.vx[i], load(&o.vx[i]) * left); store(&o.vy[i], load(&o.vy[i]) * left); store(&o.vz[i], load(&o.vz[i]) * left); }
    });
}

void finishVelocities(Object& o, const Step& s, float h, const Runner& run) {
    const F4 k = splat(1.0f / h), top = splat(s.params->maxSpeed), top2 = top * top, one = splat(1), none = zero();
    const size_t chunks = size_t((o.n + kFree - 1) / kFree);
    if (o.wrong.size() < chunks) o.wrong.resize(chunks, 0);
    run.chunks((o.n + 3) & ~3, kFree, [&](int c, int b, int e, int) {
        for (size_t i = size_t(b); i < size_t(e); i += 4) {
            V3x4 v = (load3(o.x, o.y, o.z, i) - load3(o.px, o.py, o.pz, i)) * k;
            const F4 v2 = dot(v, v);
            const M4 fast = v2 > top2;  // a correction of centimetres in a very short step
            if (any(fast)) v = v * select(fast & (load(&o.w[i]) > none), top / sqrt(max(v2, one)), one);
            const M4 sound = v2 <= splat(1e30f);
            if (!all(sound)) {  // no number: it stays where it was, before anything else sees it
                const V3x4 x = select(sound, load3(o.x, o.y, o.z, i), load3(o.px, o.py, o.pz, i));
                store(&o.x[i], x.x); store(&o.y[i], x.y); store(&o.z[i], x.z);
                v = select(sound, v, splat3(0, 0, 0));
                o.wrong[size_t(c)] = 1;
            }
            store(&o.vx[i], v.x); store(&o.vy[i], v.y); store(&o.vz[i], v.z);
        }
    });
    for (size_t c = 0; c < chunks; ++c) if (o.wrong[c]) { o.broken = true; o.wrong[c] = 0; }
}

// The whole sheet at once, on its coarse copy.
// The long pieces are no springs beside the threads, or the cloth would be too stiff: they start to
// pull where the threads are longer than their tension explains. They learn the tension slowly, so
// that they still hold against everything quick.
static void allowTension(Object& o, float h) {
    const float learn = h / (h + 0.2f);
    Object& c = o.coarse[0];
    for (size_t s = 0; s < 2; ++s) {
        ChainSet& set = c.chains[s];
        const ChainSet& fine = o.chains[s];
        set.asMade = set.edges;
        const std::vector<int32_t>&line = s ? o.lineY : o.lineX, &way = s ? o.lineX : o.lineY;
        for (const ChainGroup& g : set.groups) for (int l = 0; l < 4; ++l) {
            const int first = particleOf(set, g, 0, l);
            if (first < 0) continue;
            const int number = line[size_t(s ? first / int(way.size()) : first)];  // of the thread below
            const ChainGroup& f = fine.groups[size_t(number / 4)];
            for (int k = 0; k + 1 < g.points; ++k) {
                float more = 0;
                for (int e = way[size_t(k)]; e < way[size_t(k) + 1]; ++e) more += fine.longer[size_t(f.edges + e) * 4 + size_t(number % 4)];
                float& rest = set.edges[size_t(g.edges + k)].rest[l];
                float& known = set.allowed[size_t(g.edges + k) * 4 + size_t(l)];
                known += (more - known) * learn;
                if (rest > 0) rest += known;
            }
        }
    }
}

void solveCoarse(Object& o, float h, const Runner& run, std::vector<LineScratch>& scratch, bool odd) {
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
    for (const Pin& p : o.pins) if (p.proxy < 0) weigh(p.particle, 0);
    // Loads are the business of the lines, which know the bodies: long pieces that end near one rest.
    for (const Bound& b : o.bound) {
        corners(b.particle, i, f);
        for (int j = 0; j < 4; ++j) if (f[j] > 0) c.boundOf[size_t(i[j])] = 0;
    }
    const auto rest = [&] {
        for (ChainSet& s : c.chains) for (const ChainGroup& g : s.groups) for (int k = 0; k + 1 < g.points; ++k) for (int l = 0; l < 4; ++l) {
            const int a = particleOf(s, g, k, l), b = particleOf(s, g, k + 1, l);
            float& r = s.edges[size_t(g.edges + k)].rest[l];
            if (a >= 0 && r > -1e29f && (c.boundOf[size_t(a)] == 0 || c.boundOf[size_t(b)] == 0)) r = -r;
        }
    };
    allowTension(o, h);
    if (!o.bound.empty()) rest();
    for (const Pin& p : o.pins) {
        if (p.proxy >= 0) continue;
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
    for (int pass = 0; pass < 2; ++pass) for (int s = 0; s < 2; ++s) solveChains(c, c.chains[size_t(odd ? 1 - s : s)], false, h, here, scratch);
    if (!o.bound.empty()) std::fill(c.boundOf.begin(), c.boundOf.end(), -1);
    for (ChainSet& s : c.chains) s.edges.swap(s.asMade);
    // spread the motion
    float most = 0;
    for (size_t k = 0; k < size_t(cx * cy); ++k) {
        c.px[k] = c.x[k] - c.px[k]; c.py[k] = c.y[k] - c.py[k]; c.pz[k] = c.z[k] - c.pz[k];
        most = maxf(most, maxf(std::fabs(c.px[k]), maxf(std::fabs(c.py[k]), std::fabs(c.pz[k]))));
    }
    if (most > 1e-7f) {
        // first along the coarse rows, then between them
        const size_t wide = size_t(nx + 3) & ~size_t(3);
        o.lanes.resize(size_t(cy) * wide * 3);
        for (int r = 0; r < cy; ++r) for (int a = 0; a < 3; ++a) {
            const float* d = (a == 0 ? c.px : (a == 1 ? c.py : c.pz)).data() + r * cx;
            float* out = o.lanes.data() + (size_t(r) * 3 + size_t(a)) * wide;
            for (int k = 0; k < nx; ++k) { const int cell = o.cellX[size_t(k)]; out[k] = d[cell] + (d[cell + 1] - d[cell]) * o.partX[size_t(k)]; }
        }
        run.chunks(o.gridY, 16, [&](int, int b, int e, int) {
            for (int r = b; r < e; ++r) {
                const F4 t = splat(o.partY[size_t(r)]);
                for (int a = 0; a < 3; ++a) {
                    const float *up = o.lanes.data() + (size_t(o.cellY[size_t(r)]) * 3 + size_t(a)) * wide, *down = up + 3 * wide;
                    float* out = (a == 0 ? o.x : (a == 1 ? o.y : o.z)).data() + r * nx;
                    int k = 0;
                    for (; k + 4 <= nx; k += 4) { const F4 u = load(up + k); storeu(out + k, loadu(out + k) + u + (load(down + k) - u) * t); }
                    for (; k < nx; ++k) out[k] = out[k] + up[k] + (down[k] - up[k]) * o.partY[size_t(r)];
                }
            }
        });
    }
    for (Pin& p : o.pins) {
        if (p.proxy >= 0) continue;
        corners(p.particle, i, f);
        for (int j = 0; j < 4; ++j) if (f[j] > 0) { const Pin& q = c.pins[size_t(c.held[size_t(i[j])] - 1)]; p.push += q.push * (f[j] / q.strength); }
        setAt(o, p.particle, p.now);
    }
}

void settlePins(Object& o) {
    for (Pin& p : o.pins) {
        const size_t i = size_t(p.particle);
        if (p.proxy >= 0) continue;
        p.push += (soft::at(o, p.particle) - p.now) * (1.0f / o.ws[i]);
        setAt(o, p.particle, p.now);
        o.ws[i] = 0;
    }
}

struct Motion { Vec3 push, spin; };  // of the whole thing * h, about c: sum m (x - p), sum m p x x
static Motion motionOf(const Object& o, Vec3 c) {
    double t[6] = {};
    for (int i = 0; i < o.n; ++i) {
        const float w = o.w[size_t(i)];
        if (!(w > 0)) continue;
        const Vec3 p = before(o, i) - c, x = at(o, i) - c, a = (x - p) * (1.0f / w), b = cross(p, x) * (1.0f / w);
        t[0] += double(a.x); t[1] += double(a.y); t[2] += double(a.z);
        t[3] += double(b.x); t[4] += double(b.y); t[5] += double(b.z);
    }
    return {{float(t[0]), float(t[1]), float(t[2])}, {float(t[3]), float(t[4]), float(t[5])}};
}

// The sideways stiffness of taut lines turns a thing a little. A balloon in the air has nothing to
// hold it, so it would begin to spin: give it back the motion it had.
static void turnBack(Object& o, Vec3 c, const Motion& had) {
    const Motion now = motionOf(o, c);
    Sym3 I{};
    for (int i = 0; i < o.n; ++i) {
        const float w = o.w[size_t(i)];
        if (!(w > 0)) continue;
        const Vec3 r = at(o, i) - c;
        const float m = 1.0f / w;
        I.xx += m * (r.y * r.y + r.z * r.z); I.yy += m * (r.x * r.x + r.z * r.z); I.zz += m * (r.x * r.x + r.y * r.y);
        I.xy -= m * r.x * r.y; I.xz -= m * r.x * r.z; I.yz -= m * r.y * r.z;
    }
    const Vec3 turn = mul(inverse(I), had.spin - now.spin), move = (had.push - now.push) * (1.0f / o.mass);
    if (!finite(turn)) return;
    for (int i = 0; i < o.n; ++i) if (o.w[size_t(i)] > 0) setAt(o, i, at(o, i) + move + cross(turn, at(o, i) - c));
}

// Every velocity goes a part of the way to that of the rigid body with the same momentum and spin.
void dampInside(Object& o, float dt) {
    const float part = o.innerDamping * dt / (1 + o.innerDamping * dt);
    Vec3 c, v, L;
    float mass = 0;
    for (int i = 0; i < o.n; ++i) if (o.w[size_t(i)] > 0) { const float m = 1.0f / o.w[size_t(i)]; mass += m; c += at(o, i) * m; v += speed(o, i) * m; }
    if (!(mass > 0)) return;
    c = c * (1.0f / mass);
    v = v * (1.0f / mass);
    Sym3 I{};
    for (int i = 0; i < o.n; ++i) {
        if (!(o.w[size_t(i)] > 0)) continue;
        const Vec3 r = at(o, i) - c;
        const float m = 1.0f / o.w[size_t(i)];
        L += cross(r, speed(o, i) - v) * m;
        I.xx += m * (r.y * r.y + r.z * r.z); I.yy += m * (r.x * r.x + r.z * r.z); I.zz += m * (r.x * r.x + r.y * r.y);
        I.xy -= m * r.x * r.y; I.xz -= m * r.x * r.z; I.yz -= m * r.y * r.z;
    }
    const Vec3 spin = mul(inverse(I), L);
    if (!finite(spin)) return;
    for (int i = 0; i < o.n; ++i) {
        const size_t k = size_t(i);
        if (!(o.w[k] > 0)) continue;
        const Vec3 had = speed(o, i), now = had + (v + cross(spin, at(o, i) - c) - had) * part;
        o.vx[k] = now.x; o.vy[k] = now.y; o.vz[k] = now.z;
    }
}

void solveInside(Object& o, const Step& st, float h, const Runner& run, std::vector<LineScratch>& scratch, bool odd) {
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
    // Taking turns keeps a cloth from leaning to one side. Under gas pressure two directions share a
    // great load, the last one gets more of it, and turns would make the skin tremble.
    const bool gas = o.closed && o.gauge != 0, loose = gas && o.pins.empty() && o.bound.empty();
    if (gas) odd = false;
    Vec3 center;
    Motion motion;
    if (loose) {
        for (int i = 0; i < o.n; ++i) if (o.w[size_t(i)] > 0) center += before(o, i) * (1.0f / (o.w[size_t(i)] * o.mass));
        motion = motionOf(o, center);
    }
    if (!o.coarse.empty()) solveCoarse(o, h, run, scratch, odd);
    if (o.closed && o.gauge != 0 && o.restVolume > 0) solvePressure(o, h);
    const bool heavy = !o.bound.empty();
    if (!o.tets.blocks.empty()) heavy ? solveTets<true>(o, h, run) : solveTets<false>(o, h, run);
    if (!o.bends.blocks.empty()) heavy ? solveBends<true>(o, h, run) : solveBends<false>(o, h, run);
    if (!o.pairs.blocks.empty()) {
        if (o.gridX > 0) heavy ? solvePairs<true, true>(o, h, run) : solvePairs<false, true>(o, h, run);
        else heavy ? solvePairs<true, false>(o, h, run) : solvePairs<false, false>(o, h, run);
    }
    if (!o.tethers.empty()) solveTethers(o);
    for (ChainSet& c : o.chains) solveBending(o, c, h, run, scratch);
    settlePins(o);
    settleLoads(o, st, h);
    const int m = int(o.chains.size());
    for (int c = 0; c < m; ++c) {
        ChainSet& set = o.chains[size_t(odd ? m - 1 - c : c)];
        bool crossed = false;
        if (!gas) for (const ChainSet& t : o.chains) crossed = crossed || (&t != &set && t.anyTaut);  // the gas pushes all the time: the drag would hold a part of that
        solveChains(o, set, crossed, h, run, scratch);
        if (heavy) solveBound(o, set, crossed, st, h, run, scratch);
        if (crossed) giveBack(o, set, st, h);
        set.anyTaut = std::find(set.taut.begin(), set.taut.end(), uint8_t(1)) != set.taut.end();
    }
    if (loose) turnBack(o, center, motion);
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
