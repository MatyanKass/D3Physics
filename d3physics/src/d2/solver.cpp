#include "solver.h"

#include <algorithm>

#include "world_impl.h"

namespace d3::phys::d2 {

using namespace simd;

namespace {

// How often the two points of a contact are solved against each other per pass: a few
// multiplications on numbers that are already in registers.
constexpr int kInner = 2;

struct Vel { F4 x, y, w, angle; };
struct Pos { F4 x, y, c, s; };
D3_INLINE Vel gatherVel(const BodyState* s, const int32_t* i) {
    Vel o{load(&s[i[0]].vx), load(&s[i[1]].vx), load(&s[i[2]].vx), load(&s[i[3]].vx)};
    transpose(o.x, o.y, o.w, o.angle);
    return o;
}
D3_INLINE Pos gatherPos(const BodyState* s, const int32_t* i) {
    Pos o{load(&s[i[0]].dx), load(&s[i[1]].dx), load(&s[i[2]].dx), load(&s[i[3]].dx)};
    transpose(o.x, o.y, o.c, o.s);
    return o;
}
D3_INLINE void scatterVel(BodyState* s, const int32_t* i, Vel o) {
    transpose(o.x, o.y, o.w, o.angle);
    if (i[0]) store(&s[i[0]].vx, o.x);
    if (i[1]) store(&s[i[1]].vx, o.y);
    if (i[2]) store(&s[i[2]].vx, o.w);
    if (i[3]) store(&s[i[3]].vx, o.angle);
}

// Impulse P along the normal with the angular part L (about the centre of A), F along the tangent.
template <class Block>
D3_INLINE void pushNormal(const Block& c, F4 P, F4 L, Vel& A, Vel& B) {
    const F4 px = c.nx * P, py = c.ny * P;
    A.x -= px * c.mA; A.y -= py * c.mA; A.w -= c.iA * L;
    if constexpr (Block::kTwo) { B.x += px * c.mB; B.y += py * c.mB; B.w += c.iB * (L + c.l0 * P); }
    else (void)B;
}
template <class Block>
D3_INLINE void pushTangent(const Block& c, F4 F, Vel& A, Vel& B) {
    const F4 px = c.ny * F, py = -(c.nx * F);
    A.x -= px * c.mA; A.y -= py * c.mA; A.w += c.iA * (c.u * F);
    if constexpr (Block::kTwo) { B.x += px * c.mB; B.y += py * c.mB; B.w -= c.iB * ((c.u + c.u0) * F); }
    else (void)B;
}
template <class Block>
D3_INLINE void turn(const Block& c, F4 T, Vel& A, Vel& B) {
    A.w -= c.iA * T;
    if constexpr (Block::kTwo) B.w += c.iB * T; else (void)B;
}

template <class Block>
D3_INLINE void warmBlock(Block& c, BodyState* s) {
    constexpr int N = Block::kPoints;
    Vel A = gatherVel(s, c.a), B{};
    if constexpr (Block::kTwo) B = gatherVel(s, c.b);
    F4 P = c.j[0], L = c.l[0] * c.j[0];
    if constexpr (N == 2) { P += c.j[1]; L += c.l[1] * c.j[1]; }
    pushNormal(c, P, L, A, B);
    pushTangent(c, c.jt, A, B);
    if (c.rolls) turn(c, c.rollJ, A, B);
    scatterVel(s, c.a, A);
    if constexpr (Block::kTwo) scatterVel(s, c.write, B);
}

struct SolveNumbers { F4 invH, slop, biasRate, massScale, keep, minusPushout; };

template <bool kBias, class Block>
D3_INLINE void solveBlock(Block& c, BodyState* s, const SolveNumbers& q) {
    constexpr int N = Block::kPoints;
    constexpr bool two = Block::kTwo;
    Vel A = gatherVel(s, c.a), B{};
    const Pos pa = gatherPos(s, c.a);
    F4 gap, dturn;  // change of the gap that both points share; turning of B against A
    if constexpr (two) {
        B = gatherVel(s, c.b);
        const Pos pb = gatherPos(s, c.b);
        gap = c.nx * (pb.x - pa.x) + c.ny * (pb.y - pa.y) + pb.c * (c.u + c.u0) - pa.c * c.u + pb.s * c.l0;
        dturn = pb.s - pa.s;
    } else {
        gap = -(c.nx * pa.x + c.ny * pa.y + pa.c * c.u);
        dturn = -pa.s;
    }

    F4 vn, dw;
    if constexpr (two) { vn = c.nx * (B.x - A.x) + c.ny * (B.y - A.y) + c.l0 * B.w; dw = B.w - A.w; }
    else { vn = -(c.nx * A.x + c.ny * A.y); dw = -A.w; }
    F4 v[N], bias[N], mass[N], keep[N], done[N];
    for (int i = 0; i < N; ++i) {
        v[i] = vn + c.l[i] * dw;
        const F4 g = c.s[i] + gap + c.l[i] * dturn;
        if constexpr (kBias) {  // still apart: may close exactly the gap; overlapping: a soft push
            const M4 apart = g > zero();
            bias[i] = select(apart, g * q.invH, max(min(g + q.slop, zero()) * q.biasRate, q.minusPushout));
            mass[i] = c.m[i] * select(apart, splat(1.0f), q.massScale);
            keep[i] = select(apart, splat(1.0f), q.keep);
        } else {
            bias[i] = max(g, zero()) * q.invH;
            mass[i] = c.m[i];
        }
        done[i] = zero();
    }
    for (int it = 0; it < (N == 2 ? kInner : 1); ++it)
        for (int i = 0; i < N; ++i) {
            F4 want = c.j[i];
            if constexpr (kBias) want = want * keep[i];
            want = max(want - mass[i] * (v[i] + bias[i]), zero());
            const F4 dj = want - c.j[i];
            c.j[i] = want;
            done[i] += dj;
            if constexpr (N == 2) { v[i] += c.kk[i] * dj; v[1 - i] += c.k * dj; }
        }
    F4 P = done[0], L = c.l[0] * done[0], now = c.j[0];
    if constexpr (N == 2) { P += done[1]; L += c.l[1] * done[1]; now += c.j[1]; }
    if constexpr (!kBias) c.total += now;
    pushNormal(c, P, L, A, B);
    // Friction after the normals: its limit is the impulse that really acted, so sliding friction is
    // exactly mu * N (the softened impulse of the other pass is smaller).
    if constexpr (!kBias) {
        if (c.rolls) {
            F4 dw = -A.w;
            if constexpr (two) dw += B.w;
            const F4 most = c.roll * now, want = clamp(c.rollJ - c.rollMass * dw, -most, most);
            turn(c, want - c.rollJ, A, B);
            c.rollJ = want;
        }
        F4 slip;
        if constexpr (two) slip = c.ny * (B.x - A.x) - c.nx * (B.y - A.y) - (c.u + c.u0) * B.w + c.u * A.w;
        else slip = c.nx * A.y - c.ny * A.x + c.u * A.w;
        const F4 most = c.mu * now, want = clamp(c.jt - c.ft * (slip - c.belt), -most, most);
        pushTangent(c, want - c.jt, A, B);
        c.jt = want;
    }
    scatterVel(s, c.a, A);
    if constexpr (two) scatterVel(s, c.write, B);
}

template <class Block>
D3_INLINE void bounceBlock(Block& c, BodyState* s, float threshold) {
    constexpr int N = Block::kPoints;
    if (!c.bounces) return;
    Vel A = gatherVel(s, c.a), B{};
    if constexpr (Block::kTwo) B = gatherVel(s, c.b);
    const M4 pressed = c.total > zero();
    for (int i = 0; i < N; ++i) {
        F4 vn = -(c.nx * A.x + c.ny * A.y) - c.l[i] * A.w;
        if constexpr (Block::kTwo) vn += c.nx * B.x + c.ny * B.y + (c.l[i] + c.l0) * B.w;
        const M4 hit = pressed & (c.rel[i] < splat(-threshold)) & (c.bounce > zero());
        const F4 want = select(hit, max(c.j[i] - c.m[i] * (vn + c.bounce * c.rel[i]), zero()), c.j[i]);
        const F4 dj = want - c.j[i];
        c.j[i] = want;
        c.total += dj;
        pushNormal(c, dj, c.l[i] * dj, A, B);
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

// ---------------------------------------------------------------- running over the blocks

template <class Op>
void ContactSolver::runPart(int color, int begin, int end, Op&& op) {
    int at = 0;
    for (int kind = 0; kind < 4 && at < end; ++kind) {
        const Span& r = table_[color][kind];
        const int b = std::max(begin - at, 0), e = std::min(end - at, r.count);
        for (int i = r.first + b; i < r.first + e; ++i) {
            switch (kind) {
                case 0: op(one1_[size_t(i)]); break;
                case 1: op(one2_[size_t(i)]); break;
                case 2: op(two1_[size_t(i)]); break;
                default: op(two2_[size_t(i)]); break;
            }
        }
        at += r.count;
    }
}

template <class Op>
void ContactSolver::run(Jobs& jobs, Op&& op) {
    constexpr int kLeast = 32;  // blocks worth handing over
    for (int c = 0; c < kColors; ++c) {
        int n = 0;
        for (const Span& r : table_[c]) n += r.count;
        if (!n) continue;
        const int grain = std::max(kLeast, n / (jobs.threads() * 3) + 1);
        if (jobs.threads() == 1 || n < 2 * kLeast || c == kSerial0 || c == kSerial1) runPart(c, 0, n, op);
        else jobs.range(n, grain, [&](int b, int e, int) { runPart(c, b, e, op); });
    }
}

template <class Op>
void ContactSolver::eachBlock(World::Data& d, Op&& op) {
    const Contact* contacts = d.contacts.data();
    const Body* bodies = d.bodies.data();
    d.runner().range(blocks_, 64, [&](int b, int e, int) {
        int kind = 0;
        for (int i = b; i < e; ++i) {
            while (i >= blockStart_[kind + 1]) ++kind;
            const size_t n = size_t(i - blockStart_[kind]);
            const int32_t* lanes = &lanes_[size_t(i) * 4];
            if (i + 3 < e)
                for (int k = 12; k < 16; ++k)
                    if (lanes[k] >= 0) {
                        const Item& it = items_[size_t(lanes[k])];
                        prefetch(&contacts[it.contact]);
                        prefetch(&bodies[it.bodyA]);
                        prefetch(&bodies[it.bodyB]);
                    }
            switch (kind) {
                case 0: op(one1_[n], lanes); break;
                case 1: op(one2_[n], lanes); break;
                case 2: op(two1_[n], lanes); break;
                default: op(two2_[n], lanes); break;
            }
        }
    });
}

// ---------------------------------------------------------------- building

template <class Block>
void ContactSolver::fill(World::Data& d, Block& c, const int32_t* lanes) {
    constexpr int N = Block::kPoints;
    constexpr bool two = Block::kTwo;
    struct alignas(16) Temp {
        float qa[2][4], qb[2][4], rest[2][4], n[2][4], shift[2][4], now[2][4], sign[4];
        float pA[N][2][4], pB[N][2][4], j[N][4], has[N][4];
        float mA[4], iA[4], mB[4], iB[4], mu[4], jt[4], belt[4], bounce[4], roll[4], jr[4];
    } t = {};
    auto rot = [](float (*to)[4], int k, Rot q) { to[0][k] = q.c; to[1][k] = q.s; };
    auto vec = [](float (*to)[4], int k, Vec2 v) { to[0][k] = v.x; to[1][k] = v.y; };
    const float scale = scale_;
    for (int k = 0; k < 4; ++k) {
        c.a[k] = 0;
        if constexpr (two) c.b[k] = c.write[k] = 0;
        t.sign[k] = 1;
        if (lanes[k] < 0) continue;
        const Item& it = items_[size_t(lanes[k])];
        const Contact& ct = d.contacts[size_t(it.contact)];
        const Body& A = d.bodies[size_t(ct.bodyA)];
        const Body& B = d.bodies[size_t(ct.bodyB)];
        const Body& first = it.flip ? B : A;
        c.a[k] = it.a;
        t.mA[k] = first.invMass; t.iA[k] = first.invI;
        if constexpr (two) {
            const Body& second = it.flip ? A : B;
            c.b[k] = it.b; c.write[k] = it.write;
            if (it.write) { t.mB[k] = second.invMass; t.iB[k] = second.invI; }
        }
        const float sign = t.sign[k] = it.flip ? -1.0f : 1.0f;
        rot(t.qa, k, A.q); rot(t.qb, k, B.q); rot(t.rest, k, ct.restQ);
        vec(t.n, k, ct.n);
        vec(t.shift, k, ct.restD);
        vec(t.now, k, B.c - A.c);
        t.mu[k] = ct.friction; t.jt[k] = ct.jt * scale;
        t.belt[k] = ct.belt; t.bounce[k] = ct.restitution;
        t.roll[k] = ct.rolling; t.jr[k] = ct.jr * scale * sign;
        for (int i = 0; i < N; ++i) {
            const ManifoldPoint& p = ct.p[i];
            vec(t.pA[i], k, p.pA); vec(t.pB[i], k, p.pB);
            t.j[i][k] = p.j * scale;
            t.has[i][k] = 1;
        }
    }
    auto turned = [](const float (*q)[4], F4 x, F4 y, F4& ox, F4& oy) {
        const F4 cc = load(q[0]), ss = load(q[1]);
        ox = cc * x - ss * y; oy = ss * x + cc * y;
    };
    const F4 one = splat(1.0f), sign = load(t.sign), flipped = select(sign < zero(), one, zero());
    F4 nx, ny;  // from the contact's A to its B
    turned(t.rest, load(t.n[0]), load(t.n[1]), nx, ny);
    const F4 sx = load(t.shift[0]), sy = load(t.shift[1]);
    const F4 away = nx * load(t.now[0]) + ny * load(t.now[1]);
    c.nx = nx * sign; c.ny = ny * sign;
    c.mA = load(t.mA); c.iA = load(t.iA);
    F4 mass = c.mA, l0 = zero();
    if constexpr (two) {
        const F4 ex = sx * -sign, ey = sy * -sign;  // cA - cB of the block
        l0 = c.l0 = ex * c.ny - ey * c.nx;
        c.u0 = ex * c.nx + ey * c.ny;
        c.mB = load(t.mB); c.iB = load(t.iB);
        mass += c.mB;
    }
    c.u = zero();
    for (int i = 0; i < N; ++i) {
        F4 ax, ay, bx, by, rx, ry;
        turned(t.qa, load(t.pA[i][0]), load(t.pA[i][1]), ax, ay);
        turned(t.qb, load(t.pB[i][0]), load(t.pB[i][1]), bx, by);
        turned(t.rest, load(t.pA[i][0]), load(t.pA[i][1]), rx, ry);
        rx -= sx * flipped; ry -= sy * flipped;     // seen from the centre of the block's A
        c.s[i] = away + nx * (bx - ax) + ny * (by - ay);
        c.l[i] = rx * c.ny - ry * c.nx;
        c.u += (rx * c.nx + ry * c.ny) * splat(1.0f / float(N));
        c.j[i] = load(t.j[i]);
    }
    auto coupling = [&](int i, int j) {
        F4 v = mass + c.iA * c.l[i] * c.l[j];
        if constexpr (two) v += c.iB * (c.l[i] + l0) * (c.l[j] + l0);
        return v;
    };
    const M4 has = load(t.has[0]) > zero();
    for (int i = 0; i < N; ++i) {
        c.kk[i] = coupling(i, i);
        c.m[i] = select(has & (c.kk[i] > zero()), one / c.kk[i], zero());
    }
    c.k = N == 2 ? coupling(0, N - 1) : zero();
    F4 kt = mass + c.iA * c.u * c.u, kr = c.iA;
    if constexpr (two) { kt += c.iB * (c.u + c.u0) * (c.u + c.u0); kr += c.iB; }
    c.ft = select(kt > zero(), one / kt, zero());
    c.mu = load(t.mu);
    c.jt = load(t.jt);
    c.belt = load(t.belt);
    c.total = zero();
    c.roll = load(t.roll);
    c.rollJ = load(t.jr);
    c.rollMass = select(kr > zero(), one / kr, zero());
    c.rolls = any(c.roll > zero());
    c.bounce = load(t.bounce);
    c.bounces = any(c.bounce > zero());

    // how fast the points close in: for bouncing and for events
    const BodyState* s = d.state.data();
    const Vel A = gatherVel(s, c.a);
    F4 vn = -(c.nx * A.x + c.ny * A.y), dw = -A.w, least = splat(1e30f);
    if constexpr (two) { const Vel B = gatherVel(s, c.b); vn += c.nx * B.x + c.ny * B.y + l0 * B.w; dw += B.w; }
    for (int i = 0; i < N; ++i) { c.rel[i] = vn + c.l[i] * dw; least = min(least, c.rel[i]); }
    alignas(16) float out[4];
    simd::store(out, least);
    for (int k = 0; k < 4; ++k)
        if (lanes[k] >= 0) d.contacts[size_t(items_[size_t(lanes[k])].contact)].approach = maxf(-out[k], 0.0f);
}

template <class Block>
void ContactSolver::put(World::Data& d, const Block& c, const int32_t* lanes) {
    constexpr int N = Block::kPoints;
    alignas(16) float j[N][4], total[4], jt[4], jr[4];
    for (int i = 0; i < N; ++i) simd::store(j[i], c.j[i]);
    simd::store(total, c.total);
    simd::store(jt, c.jt);
    simd::store(jr, c.rollJ);
    for (int k = 0; k < 4; ++k) {
        if (lanes[k] < 0) continue;
        const Item& it = items_[size_t(lanes[k])];
        Contact& ct = d.contacts[size_t(it.contact)];
        for (int i = 0; i < N; ++i) ct.p[i].j = j[i][k];
        ct.total = total[k];
        ct.jt = jt[k];
        ct.jr = it.flip ? -jr[k] : jr[k];
    }
}

void ContactSolver::build(World::Data& d, float h) {
    const WorldParams& p = *d.params;
    invH_ = 1.0f / h;
    scale_ = d.lastH > 0 ? h / d.lastH : 0.0f;
    pushout_ = p.contactPushout;
    slop_ = p.linearSlop;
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
    for (const World::Data::Live& l : d.live) {
        if (l.code < 2) continue;
        const int32_t A = d.seat[size_t(l.bodyA)], B = d.seat[size_t(l.bodyB)];
        const bool da = A & 1, db = B & 1;
        if (!da && !db) continue;
        Item it;
        it.contact = l.contact; it.bodyA = l.bodyA; it.bodyB = l.bodyB;
        it.flip = !da;
        it.a = (da ? A : B) >> 1;
        it.b = (da ? B : A) >> 1;
        const bool both = da && db;
        it.write = both ? it.b : 0;
        it.kind = uint8_t((it.b ? 2 : 0) + int(l.code >> 1) - 1);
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

    // items -> blocks
    int perKind[4] = {};
    colors_ = 0;
    for (int c = 0; c < kColors; ++c) {
        bool some = false;
        for (int k = 0; k < 4; ++k) {
            Span& s = table_[c][k];
            some = some || s.count > 0;
            s.first = perKind[k];
            if (c != kSerial0 && c != kSerial1) s.count = (s.count + 3) / 4;
            perKind[k] += s.count;
        }
        colors_ += some;
    }
    blocks_ = 0;
    for (int k = 0; k < 4; ++k) { blockStart_[k] = blocks_; blocks_ += perKind[k]; }
    blockStart_[4] = blocks_;
    lanes_.assign(size_t(blocks_) * 4, -1);
    cursor_.assign(size_t(kColors) * 4, 0);
    for (size_t i = 0; i < items_.size(); ++i) {
        const Item& it = items_[i];
        const int at = cursor_[size_t(it.color) * 4 + it.kind]++;
        const bool serial = it.color == kSerial0 || it.color == kSerial1;
        lanes_[size_t((blockStart_[it.kind] + table_[it.color][it.kind].first) * 4 + (serial ? at * 4 : at))] = int32_t(i);
    }
    auto grow = [](auto& v, int n) { if (int(v.size()) < n) v.resize(size_t(n + n / 4)); };
    grow(one1_, perKind[0]); grow(one2_, perKind[1]); grow(two1_, perKind[2]); grow(two2_, perKind[3]);
    eachBlock(d, [&](auto& c, const int32_t* lanes) { fill(d, c, lanes); });
    bouncy_ = false;
    for (int b = 0; b < perKind[0]; ++b) bouncy_ = bouncy_ || one1_[size_t(b)].bounces;
    for (int b = 0; b < perKind[1]; ++b) bouncy_ = bouncy_ || one2_[size_t(b)].bounces;
    for (int b = 0; b < perKind[2]; ++b) bouncy_ = bouncy_ || two1_[size_t(b)].bounces;
    for (int b = 0; b < perKind[3]; ++b) bouncy_ = bouncy_ || two2_[size_t(b)].bounces;
}

void ContactSolver::warm(BodyState* s, Jobs& jobs) {
    run(jobs, [&](auto& b) { warmBlock(b, s); });
}

void ContactSolver::solve(BodyState* s, Jobs& jobs, bool bias) {
    auto numbers = [&](const Soft& q) {
        return SolveNumbers{splat(invH_), splat(slop_), splat(q.biasRate), splat(q.massScale), splat(1.0f - q.impulseScale), splat(-pushout_)};
    };
    const SolveNumbers moving = numbers(soft_), still = numbers(softStatic_);
    if (bias)
        run(jobs, [&](auto& b) {
            using Block = std::remove_reference_t<decltype(b)>;
            if constexpr (Block::kTwo) solveBlock<true>(b, s, any(b.mB > zero()) ? moving : still);
            else solveBlock<true>(b, s, still);
        });
    else run(jobs, [&](auto& b) { solveBlock<false>(b, s, moving); });
}

void ContactSolver::bounce(BodyState* s, Jobs& jobs, float threshold) {
    if (bouncy_) run(jobs, [&](auto& b) { bounceBlock(b, s, threshold); });
}

void ContactSolver::store(World::Data& d) {
    eachBlock(d, [&](auto& c, const int32_t* lanes) { put(d, c, lanes); });
}

size_t ContactSolver::bytes() const {
    return items_.capacity() * sizeof(Item) + used_.capacity() * 8 + lanes_.capacity() * 4 + one1_.capacity() * sizeof(BlockOne<1>) +
           one2_.capacity() * sizeof(BlockOne<2>) + two1_.capacity() * sizeof(BlockTwo<1>) + two2_.capacity() * sizeof(BlockTwo<2>);
}

}  // namespace d3::phys::d2
