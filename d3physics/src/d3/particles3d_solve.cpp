// The solver of ParticleMatter: neighbour lists, pressures, shear stresses, bonds.
//
// The density error at the predicted place is made linear there (the coefficients c of the pairs are kept), so
// one iteration is two walks over the lists: displacements from stresses (spread) and stresses from
// displacements (correct), a projected Jacobi iteration on a symmetric system. The strain is the exact
// transpose of the force, with the corrected gradient L: a rigid turn makes no stress, and stresses make no
// momentum and no spin.
//
// Every pair is visited once and written to both ends. The particles are cut into slabs of fixed size; a slab
// writes into a buffer of its own that reaches over the slabs behind it, and the buffers are added up in a fixed
// order: the same bits with any number of threads. A walk is therefore two rounds: pairs(), then settle().
#include "particles3d_impl.h"

#include <algorithm>
#include <cmath>

#include "simd_more.h"

namespace d3::phys::dim3 {
using namespace simd;

namespace {
constexpr int kSlab = 768;  // particles, at least

inline void sleepStress(ParticleMatter::Data& d, size_t i) {  // one that sleeps: L of a full neighbourhood
    static constexpr int kPlace[9] = {0, 3, 4, 3, 1, 5, 4, 5, 2};
    for (int q = 0; q < 9; ++q) d.T[q][i] = d.shear[kPlace[q]][i] * (1 / d.carry);
}
D3_INLINE void turnStress(ParticleMatter::Data& d, size_t i, M4 on) {  // the four from i on, where `on`
    F4 v[6], l[6];
    for (int q = 0; q < 6; ++q) { v[q] = loadu(&d.shear[q][i]); l[q] = loadu(&d.L[q][i]); }
    static constexpr int kRow[3][3] = {{0, 3, 4}, {3, 1, 5}, {4, 5, 2}};  // of a symmetric matrix kept as xx yy zz xy xz yz
    for (int a = 0; a < 3; ++a) for (int b = 0; b < 3; ++b) {
        float* t = &d.T[a * 3 + b][i];
        storeu(t, select(on, v[kRow[a][0]] * l[kRow[0][b]] + v[kRow[a][1]] * l[kRow[1][b]] + v[kRow[a][2]] * l[kRow[2][b]], loadu(t)));
    }
}

// The lanes behind lane k of the own block.
inline F4 behind(int k) { return set(0, k < 1 ? 1.0f : 0.0f, k < 2 ? 1.0f : 0.0f, k < 3 ? 1.0f : 0.0f); }

// Zeroes the buffer of a slab for K numbers per particle.
template <int K> float* fresh(Slab& s) {
    const size_t size = size_t(s.reach - s.a) * K;
    if (s.out.size() < size) s.out.resize(size + size / 4);
    std::fill(s.out.begin(), s.out.begin() + std::ptrdiff_t(size), 0.0f);
    return s.out.data();
}
// Calls fn(first particle of the block, F4 sums[K]) for every block of slab t.
template <int K, class F> void settle(const std::vector<Slab>& slabs, int t, F&& fn) {
    const Slab& me = slabs[size_t(t)];
    const float* from[64];
    int32_t until[64];
    int count = 0;
    auto take = [&](const Slab& s) { if (s.reach > me.a && count < 64) { from[count] = s.out.data() + std::ptrdiff_t(me.a - s.a) * K; until[count++] = s.reach; } };
    take(me);
    for (int q = std::max(0, t - 63); q < t; ++q) take(slabs[size_t(q)]);
    for (int b = me.a; b < me.b; b += 4) {
        F4 sum[K];
        for (F4& v : sum) v = zero();
        for (int q = 0; q < count; ++q)
            if (b < until[q]) { const float* f = from[q] + std::ptrdiff_t(b - me.a) * K; for (int k = 0; k < K; ++k) sum[k] += loadu(f + k * 4); }
        fn(b, sum);
    }
}
D3_INLINE void give(float* f, F4 v) { storeu(f, loadu(f) - v); }
D3_INLINE void lend(float* f, F4 v) { storeu(f, loadu(f) + v); }
}  // namespace

// Lists, and all sums over the pairs that depend only on the predicted places and the speeds before the solver.
namespace {
void partnerIn(Slab& s, Touch& a) {  // finds the sum of the body in this slab
    a.partner = -1;
    if (a.body < 0) return;
    for (size_t k = 0; k < s.sums.size() && a.partner < 0; ++k) if (s.sums[k].body == a.body) a.partner = int32_t(k);
    if (a.partner < 0) { a.partner = int32_t(s.sums.size()); s.sums.push_back({a.body, {}, {}, 0}); }
}
}  // namespace

void ParticleMatter::Data::buildLists(Vec3 fall, float dt, int steps, bool forReaders, bool search) {
    // ---- slabs of whole blocks
    const int size = std::max(kSlab, (n / 63 + 4) & ~3), count = (n + size - 1) / size;
    if (int(slabs.size()) != count) slabs.resize(size_t(count));
    int sleepers = 0;
    for (int i = 0; i < n; ++i) sleepers += asleep[size_t(i)];
    const bool mixed = sleepers > 0;
    float inv[256], share[256];
    bool carries[256];
    // sum of c over a full neighbourhood
    const float full = 23.1f * 3 / (kReach * 2.07f) / (desc.spacing * desc.spacing);
    for (size_t k = 0; k < matters.size(); ++k) {
        inv[k] = kRef / matters[k].density; carries[k] = matters[k].solid();
        const float viscous = carries[k] ? 0 : 2 * matters[k].viscosity / matters[k].density * dt * float(steps) / carry;
        share[k] = minf(maxf(0, params->smoothing) * float(steps) / full + viscous, 0.4f / full);
    }
    // last: half of the velocity difference that a pair takes away, by particle
    for (int i = 0; i < n; ++i) {
        const size_t p = size_t(i);
        w[p] = inv[mat[p]];
        const float k = share[mat[p]];
        last[p] = 0.5f * (carries[mat[p]] ? k + firm[p] * maxf(0, 0.4f / full - k) : k);
    }
    if (mixed) for (int i = 0; i < n; ++i) up[size_t(i)] = asleep[size_t(i)] ? 0.0f : 1.0f;
    for (int k = 0; k < 4; ++k) w[size_t(n + k)] = last[size_t(n + k)] = up[size_t(n + k)] = 0;
    // what the pairs read, block by block: one address instead of ten
    enum { X, Y, Z, Vx, Vy, Vz, W, Lost, Last, Up, kRead };
    const size_t wide = solids ? 12 : size_t(kRead);  // spread() uses it, too
    if (record.size() < size_t(n + 4) * wide) record.resize(size_t(n + n / 4 + 4) * wide);
    runner().chunks((n + 3) / 4, 256, [&](int, int from, int to, int) {
        const Floats* all[kRead] = {&x, &y, &z, &vx, &vy, &vz, &w, &lost, &last, &up};
        for (int f = 0; f < kRead; ++f) { const float* v = all[f]->data(); for (int b = from; b < to; ++b) storeu(record.data() + (b * kRead + f) * 4, loadu(v + b * 4)); }
    });

    enum { Rho, Gx, Gy, Gz, Own, Flow, Sx, Sy, Sz, kLight, Moment = kLight, Wild, kRich, Xx = kRich, Yy, Zz, Xy, Xz, Yz, kFull };
    const int level = solids ? 2 : forReaders ? 1 : 0;  // Moment and Wild: only shear and those who read the matter need them
    auto pairs = [&](auto withLevel, Slab& s) {
        constexpr bool stress = decltype(withLevel)::value == 2, rich = decltype(withLevel)::value > 0;
        constexpr int K = stress ? kFull : rich ? kRich : kLight;
        float* const out = fresh<K>(s) - std::ptrdiff_t(s.a) * K;
        const float* const read = record.data();
        const int32_t* const lists = s.near.data();
        float* const values = s.c.data();
        const F4 fx = splat(fall.x), fy = splat(fall.y), fz = splat(fall.z), k3 = splat(3 / (h * rest)), ih = splat(1 / h), one = splat(1.0f), tiny = splat(1e-10f * h * h);
        F4 found = zero();
        for (int i = s.a; i < std::min(s.b, n); ++i) {
            const size_t p = size_t(i);
            const int blocksHere = blocks[p];
            if (!blocksHere) continue;
            const int32_t* near = lists + first[p];
            float* co = values + size_t(first[p]) * 4;
            const F4 xi = splat(x[p]), yi = splat(y[p]), zi = splat(z[p]), vxi = splat(vx[p]), vyi = splat(vy[p]), vzi = splat(vz[p]);
            const F4 wi = splat(w[p]), more = splat(1 + lost[p]), mine = splat(last[p]);
            const F4 upi = splat(mixed ? up[p] : 0.0f);
            F4 a[K];
            for (F4& v : a) v = zero();
            F4 lane = near[0] == (i & ~3) ? behind(i & 3) : one;
            for (int t = 0; t < blocksHere; ++t) {
                const float* j = read + std::ptrdiff_t(near[t]) * kRead;
                const F4 ex = xi - loadu(j + 4 * X), ey = yi - loadu(j + 4 * Y), ez = zi - loadu(j + 4 * Z);
                const F4 r2 = ex * ex + ey * ey + ez * ez;
                const F4 r = sqrt(max(r2, tiny));
                const F4 u = max(zero(), one - r * ih) * lane, u2 = u * u, rho = u2 * u;
                lane = one;
                const F4 c = maskz(r2 > tiny, k3 * u2 / r) * (more + loadu(j + 4 * Lost));
                storeu(co + t * 4, c);
                float* o = out + std::ptrdiff_t(near[t]) * K;
                const F4 cx = c * ex, cy = c * ey, cz = c * ez, second = c * r2, c2 = c * second;
                a[Rho] += rho; lend(o + 4 * Rho, rho);
                a[Gx] += cx; a[Gy] += cy; a[Gz] += cz;
                give(o + 4 * Gx, cx); give(o + 4 * Gy, cy); give(o + 4 * Gz, cz);
                a[Own] += loadu(j + 4 * W) * c2; lend(o + 4 * Own, wi * c2);
                if constexpr (rich) { found = found + maskz(c > zero(), one); a[Moment] += second; lend(o + 4 * Moment, second); }
                F4 ux = vxi - loadu(j + 4 * Vx), uy = vyi - loadu(j + 4 * Vy), uz = vzi - loadu(j + 4 * Vz);
                const F4 flow = cx * ux + cy * uy + cz * uz;
                a[Flow] += flow; lend(o + 4 * Flow, flow);
                if (mixed) {  // what sleeps does not fall: that part of the difference is no motion
                    const F4 only = upi - loadu(j + 4 * Up);
                    ux = ux - only * fx; uy = uy - only * fy; uz = uz - only * fz;
                }
                const F4 f = c * (mine + loadu(j + 4 * Last)), sx = f * ux, sy = f * uy, sz = f * uz;
                a[Sx] += sx; a[Sy] += sy; a[Sz] += sz;
                give(o + 4 * Sx, sx); give(o + 4 * Sy, sy); give(o + 4 * Sz, sz);
                if constexpr (rich) { const F4 wild = c * (ux * ux + uy * uy + uz * uz); a[Wild] += wild; lend(o + 4 * Wild, wild); }
                if constexpr (stress) {
                    const F4 q[6] = {cx * ex, cy * ey, cz * ez, cx * ey, cx * ez, cy * ez};
                    for (int k = 0; k < 6; ++k) { a[Xx + k] += q[k]; lend(o + 4 * (Xx + k), q[k]); }
                }
            }
            float* o = out + std::ptrdiff_t(i & ~3) * K + (i & 3);
            for (int k = 0; k < K; ++k) o[k * 4] += hsum(a[k]);
        }
        s.pairs = int(hsum(found));
    };
    runner().chunks(count, 1, [&](int si, int, int, int) {
        Slab& s = slabs[size_t(si)];
        s.pairs = 0;
        auto sums = [&] { if (level == 2) pairs(std::integral_constant<int, 2>{}, s); else if (level == 1) pairs(std::integral_constant<int, 1>{}, s); else pairs(std::integral_constant<int, 0>{}, s); };
        if (!search) { if (s.used) sums(); return; }  // the lists of the last sub-step
        s.a = si * size; s.b = std::min(s.a + size, (n + 3) & ~3); s.reach = s.a;
        s.used = 0;
        const int end = std::min(s.b, n);
        const F4 h2 = splat(h * h);
        const float *const X = x.data(), *const Y = y.data(), *const Z = z.data();
        // Only the half of the neighbours that comes later: the rest of the own row, and four rows of cells.
        static constexpr int kRow[5][2] = {{0, 0}, {0, 1}, {1, -1}, {1, 0}, {1, 1}};  // z, y
        int row = int(std::upper_bound(rows.begin(), rows.end() - 1, s.a, [](int v, const Cell& q) { return v < q.start; }) - rows.begin()) - 1;
        int at[5];  // the rows, or the first one behind
        for (int r = 0; r < 5; ++r) at[r] = int(std::lower_bound(rows.begin(), rows.end() - 1, rows[size_t(row)].key + uint32_t(kRow[r][0] * 1024 + kRow[r][1]), [](const Cell& q, uint32_t v) { return q.key < v; }) - rows.begin());
        for (; row + 1 < int(rows.size()) && rows[size_t(row)].start < end; ++row) {
            const uint32_t key = rows[size_t(row)].key;
            struct Range { int start, end, lo, hi; float dy, dz; int up, back; } range[5];  // the row, what is near along x, the edge of the row
            int count5 = 0;
            const float y0 = float(int(key & 1023) - kHalfY) * h, z0 = float(int(key >> 10) - kHalfX) * h;  // corner of the row
            for (int r = 0; r < 5; ++r) {
                const uint32_t want = key + uint32_t(kRow[r][0] * 1024 + kRow[r][1]);
                while (rows[size_t(at[r])].key < want) ++at[r];
                const Cell& q = rows[size_t(at[r])];
                if (q.key != want || at[r] + 1 >= int(rows.size())) continue;
                const int stop = rows[size_t(at[r]) + 1].start;
                range[count5++] = {q.start, stop, q.start, q.start, y0 + (kRow[r][1] > 0 ? h : 0), z0 + h, kRow[r][1], kRow[r][0]};
            }
            size_t room = 8;
            for (int r = 0; r < count5; ++r) room += size_t(range[r].end - range[r].start) / 4 + 2;
            if (s.scan.size() < room) s.scan.resize(room * 3 / 2);
            int c = int(std::upper_bound(cells.begin(), cells.end() - 1, std::max(rows[size_t(row)].start, s.a), [](int v, const Cell& q) { return v < q.start; }) - cells.begin()) - 1;
            auto allRest = [&](int cell) {  // it and all later neighbours sleep: no pairs
                if (!asleep[size_t(cells[size_t(cell)].start)]) return false;
                for (int r = 0; r < 5; ++r) {
                    const uint32_t from = cells[size_t(cell)].key + uint32_t(kRow[r][0] * (1 << 21) + kRow[r][1] * (1 << 11) - (r ? 1 : 0)), to = from + (r ? 2 : 1);
                    for (auto q = std::lower_bound(cells.begin(), cells.end() - 1, from, [](const Cell& v, uint32_t f) { return v.key < f; }); q->key <= to; ++q)
                        if (!asleep[size_t(q->start)]) return false;
                }
                return true;
            };
            bool deep = allRest(c);
            const int stop = std::min(rows[size_t(row) + 1].start, end);
            for (int i0 = std::max(rows[size_t(row)].start, s.a), i1; i0 < stop; i0 = i1) {  // up to four of one block and row
                i1 = std::min((i0 & ~3) + 4, stop);
                while (i0 >= cells[size_t(c) + 1].start) deep = allRest(++c);
                if (deep) {
                    i1 = std::min(i1, cells[size_t(c) + 1].start);
                    for (int i = i0; i < i1; ++i) { first[size_t(i)] = 0; blocks[size_t(i)] = 0; }
                    continue;
                }
                float y1 = Y[i0], y2 = y1, z2 = Z[i0];
                for (int i = i0 + 1; i < i1; ++i) { y1 = minf(y1, Y[i]); y2 = maxf(y2, Y[i]); z2 = maxf(z2, Z[i]); }
                int32_t* const list = s.scan.data();  // (room for all blocks of five rows)
                size_t nc = 0;
                int32_t taken = -4;
                for (int r = 0; r < count5; ++r) {
                    Range& q = range[r];
                    const float dy = q.up > 0 ? q.dy - y2 : q.up < 0 ? y1 - q.dy : 0, dz = q.back ? q.dz - z2 : 0, left = h * h - dy * dy - dz * dz;
                    if (left <= 0) continue;
                    const float half = std::sqrt(left), low = X[i0] - half, high = X[i1 - 1] + half;  // the part of the row that comes near
                    if (r > 0) {
                        while (q.lo < q.end && X[q.lo] < low) ++q.lo;
                        while (q.lo > q.start && X[q.lo - 1] >= low) --q.lo;
                    } else q.lo = i0;
                    q.hi = std::max(q.hi, q.lo);
                    while (q.hi < q.end && X[q.hi] <= high) ++q.hi;
                    while (q.hi > q.lo && X[q.hi - 1] > high) --q.hi;
                    for (int32_t j = std::max(q.lo & ~3, taken + 4); j < q.hi; j += 4) list[nc++] = taken = j;
                }
                if (s.near.size() < s.used + 4 * nc) s.near.resize((s.used + 4 * nc) * 3 / 2 + 64);
                for (int i = i0; i < i1; ++i) {
                    const size_t p = size_t(i), base = s.used;
                    int32_t* near = s.near.data() + base;
                    const F4 xi = splat(X[p]), yi = splat(Y[p]), zi = splat(Z[p]);
                    auto hits = [&](std::ptrdiff_t j) {
                        const F4 ex = xi - loadu(X + j), ey = yi - loadu(Y + j), ez = zi - loadu(Z + j);
                        return ex * ex + ey * ey + ez * ez < h2;
                    };
                    size_t k = 0;
                    if (nc) {  // of its own block, the first one, only what comes later
                        near[0] = list[0];
                        k = (bits(hits(list[0])) & 14 << (i & 3) & 15) != 0;
                    }
                    for (size_t t = 1; t < nc; ++t) {
                        near[k] = list[t];
                        k += touched(hits(list[t]));
                    }
                    s.used = base + k;
                    first[p] = int32_t(base); blocks[p] = int32_t(k);
                    if (k) s.reach = std::max(s.reach, near[k - 1] + 4);
                    if (solids) {
                        bool any = carries[mat[p]];
                        for (size_t t = 0; t < k && !any; ++t) for (int q = 0; q < 4; ++q) if (near[t] + q < n) any |= carries[mat[size_t(near[t] + q)]];
                        heavy[p] = any;
                    }
                }
            }
        }
        if (s.c.size() < s.used * 4) s.c.resize(s.used * 5);
        if (!s.used) return;
        s.reach = std::max(s.reach, s.b);
        sums();
    });

    // ---- what each particle makes of its sums
    const float omegaShear = shearOmega * 3;
    auto each = [&](auto withLevel, int si) {
        constexpr bool stress = decltype(withLevel)::value == 2, rich = decltype(withLevel)::value > 0;
        constexpr int K = stress ? kFull : rich ? kRich : kLight;
        Slab& s = slabs[size_t(si)];
        s.sums.clear();
        settle<K>(slabs, si, [&](int b, const F4* sum) {
            alignas(16) float v[kFull][4], solid[4] = {};
            for (int k = 0; k < K; ++k) store(v[k], sum[k]);
            for (int l = 0; l < 4 && b + l < n; ++l) {
                const size_t p = size_t(b + l);
                if (asleep[p]) { if constexpr (stress) { sleepStress(*this, p); dx[p] = dy[p] = dz[p] = 0; } px[p] = py[p] = pz[p] = evenX[p] = evenY[p] = evenZ[p] = 0; continue; }
                dense[p] = (v[Rho][l] + 1) / rest;  // its own share is 1
                // true pressure / lam here; what walls take away is made up for as in `lost`
                if constexpr (rich) {
                    bears[p] = clampf(v[Moment][l] * (1.0f / 3) * (1 + 2 / lossGain * lost[p]), 0.5f * carry, 2 * carry);
                    stirred[p] = std::sqrt(v[Wild][l] / full);
                }
                const Vec3 g{v[Gx][l], v[Gy][l], v[Gz][l]}, speed{vx[p], vy[p], vz[p]}, calmV = speed - fall;
                Vec3 all = g, drag = Vec3{v[Sx][l], v[Sy][l], v[Sz][l]} * -w[p];
                float own = v[Own][l], open = 1, now = -v[Flow][l] * dt;
                for (int q = 0; q < touchCount[p]; ++q) {
                    Touch& a = touches[size_t(touchFirst[p] + q)];
                    all += a.press * mirror;
                    open *= 1 - minf(1, a.share);
                    now -= mirror * dot(a.press, speed * dt - a.slide);
                    if (a.body >= 0) {
                        own += mirror * mirror * lengthSq(a.press) * w[p] * 0.5f;
                        partnerIn(s, a);
                    } else {  // the wall is a neighbour too, one that stands still
                        const Vec3 t = a.slide * (1 / dt) - calmV;
                        drag += (t - a.n * dot(a.n, t)) * (minf(1, wallDrag * a.rough * 2 * last[p] * full) * wallLoss(maxf(0, a.gap) / h));
                    }
                }
                qx[p] = drag.x; qy[p] = drag.y; qz[p] = drag.z;
                // How much of the error is new, made by the motion of this sub-step? That part is stopped at once. What was
                // there before is only bled off: undone in one step it would turn into speed, and water would never rest.
                // The same for a small gap: closing it freely would let matter sink at one place and be lifted at another,
                // an engine that stirs still water for ever. Only spray (more than `slack` missing) falls together freely.
                const float old = dense[p] - 1 + 1 - open - now;
                err[p] = minf(now, 0.2f) + (old > -slack ? bled * old : old + slack * (1 - bled));
                if constexpr (stress) {
                    made[p] = v[Flow][l] * dt;
                    if (carries[mat[p]]) {
                        // inverse of the second moment, held back where there are too few neighbours
                        const float small = 0.15f * carry;
                        const float a = v[Xx][l] + small, bb = v[Yy][l] + small, cc = v[Zz][l] + small, d = v[Xy][l], ee = v[Xz][l], f = v[Yz][l];
                        const float A = bb * cc - f * f, B = ee * f - d * cc, C = d * f - ee * bb;
                        const float det = a * A + d * B + ee * C, id_ = det > 1e-9f ? 1 / det : 0;
                        L[0][p] = A * id_; L[1][p] = (a * cc - ee * ee) * id_; L[2][p] = (a * bb - d * d) * id_;
                        L[3][p] = B * id_; L[4][p] = C * id_; L[5][p] = (d * ee - a * f) * id_;
                        // the strain answers with L squared, and L is large where neighbours are missing
                        const float l3 = std::fabs(L[3][p]), l4 = std::fabs(L[4][p]), l5 = std::fabs(L[5][p]);
                        const float most = maxf(L[0][p] + l3 + l4, maxf(L[1][p] + l3 + l5, L[2][p] + l4 + l5));
                        shearGain[p] = own > 0 ? omegaShear / (own * most * most) : 0;
                        solid[l] = 1;
                    } else {  // the slot may have belonged to a grain before the sort
                        for (Floats& t : T) t[p] = 0;
                        firm[p] = 0;
                    }
                }
                // the response of the density error to the pressure of the particle itself; the rest comes in correct()
                diag[p] = own + w[p] * lengthSq(all);
                const Vec3 even = (all + g) * w[p];  // where equal pressure everywhere would push it
                evenX[p] = even.x; evenY[p] = even.y; evenZ[p] = even.z;
                last[p] = lam[p];
            }
            if constexpr (stress) turnStress(*this, size_t(b), load(solid) > zero());
        });
    };
    runner().chunks(count, 1, [&](int si, int, int, int) { if (level == 2) each(std::integral_constant<int, 2>{}, si); else if (level == 1) each(std::integral_constant<int, 1>{}, si); else each(std::integral_constant<int, 0>{}, si); });
    int64_t pairsFound = 0;
    for (const Slab& s : slabs) pairsFound += s.pairs;
    if (level) stats.neighbours = n > sleepers ? float(2 * double(pairsFound) / double(n - sleepers)) : 0;
}

// Where the stresses push the particles; then the walls have the last word.
// kMoved: the particles moved since the pairs were looked at.
template <bool kMoved> void ParticleMatter::Data::spread(float dt, bool shearToo) {
    const bool rise = solids && !shearToo;  // only what the pressures changed by comes on top
    const float hard = hardAt * desc.spacing, volume = desc.spacing * desc.spacing * desc.spacing;
    const int count = int(slabs.size());
    if (solids && shearToo) runner().chunks((n + 3) / 4, 256, [&](int, int from, int to, int) {  // places and stresses, block by block
        for (int b = from; b < to; ++b) {
            const size_t p = size_t(b) * 4;
            float* o = record.data() + p * 12;
            const F4 l = loadu(&lam[p]);
            storeu(o, loadu(&x[p])); storeu(o + 4, loadu(&y[p])); storeu(o + 8, loadu(&z[p]));
            for (int q = 0; q < 9; ++q) { const F4 t = loadu(&T[q][p]); storeu(o + 12 + 4 * q, q % 4 == 0 ? t - l : t); }
        }
    });
    runner().chunks(count, 1, [&](int si, int, int, int) {
        Slab& s = slabs[size_t(si)];
        if (!s.used) return;
        float* const out = fresh<3>(s) - std::ptrdiff_t(s.a) * 3;
        const float *const X = x.data(), *const Y = y.data(), *const Z = z.data(), *const P = rise ? gone.data() : lam.data(), *const values = s.c.data();
        const int32_t* const lists = s.near.data();
        const bool some = solids && shearToo;
        const F4 k3 = splat(3 / (h * rest)), ih = splat(1 / h), one = splat(1.0f), tiny = splat(1e-10f * h * h);
        for (int i = s.a; i < std::min(s.b, n); ++i) {
            const size_t p = size_t(i);
            const int k = blocks[p];
            if (!k) continue;
            const F4 xi = splat(x[p]), yi = splat(y[p]), zi = splat(z[p]), li = splat(P[p]);
            F4 sx = zero(), sy = zero(), sz = zero();
            const int32_t* near = lists + first[p];
            const float* co = values + size_t(first[p]) * 4;
            if (!some || !heavy[p]) {
                const F4 more = splat(1 + lost[p]);
                F4 lane = kMoved && near[0] == (i & ~3) ? behind(i & 3) : one;
                for (int t = 0; t < k; ++t) {
                    const std::ptrdiff_t j = near[t];
                    const F4 ex = xi - loadu(X + j), ey = yi - loadu(Y + j), ez = zi - loadu(Z + j);
                    F4 f = li + loadu(P + j);
                    if constexpr (kMoved) {
                        const F4 r2 = ex * ex + ey * ey + ez * ez, r = sqrt(max(r2, tiny)), u = max(zero(), one - r * ih) * lane;
                        lane = one;
                        f = f * (maskz(r2 > tiny, k3 * (u * u) / r) * (more + loadu(lost.data() + j)));
                    } else f = f * loadu(co + t * 4);
                    const F4 fx = f * ex, fy = f * ey, fz = f * ez;
                    float* o = out + std::ptrdiff_t(near[t]) * 3;
                    sx += fx; sy += fy; sz += fz;
                    give(o, fx); give(o + 4, fy); give(o + 8, fz);
                }
            } else {
                F4 t0[9];
                for (int q = 0; q < 9; ++q) t0[q] = splat(T[q][p]);
                for (int q : {0, 4, 8}) t0[q] = t0[q] - li;
                for (int t = 0; t < k; ++t) {
                    const float* j = record.data() + std::ptrdiff_t(near[t]) * 12;
                    const F4 c = loadu(co + t * 4);
                    const F4 ex = c * (xi - loadu(j)), ey = c * (yi - loadu(j + 4)), ez = c * (zi - loadu(j + 8));
                    auto row = [&](int q) { return (t0[q] + loadu(j + 12 + 4 * q)) * ex + (t0[q + 1] + loadu(j + 16 + 4 * q)) * ey + (t0[q + 2] + loadu(j + 20 + 4 * q)) * ez; };
                    const F4 fx = row(0), fy = row(3), fz = row(6);
                    float* o = out + std::ptrdiff_t(near[t]) * 3;
                    sx = sx - fx; sy = sy - fy; sz = sz - fz;
                    lend(o, fx); lend(o + 4, fy); lend(o + 8, fz);
                }
            }
            float* o = out + std::ptrdiff_t(i & ~3) * 3 + (i & 3);
            o[0] += hsum(sx); o[4] += hsum(sy); o[8] += hsum(sz);
        }
    });
    runner().chunks(count, 1, [&](int si, int, int, int) {
        Slab& s = slabs[size_t(si)];
        for (Push& q : s.sums) { q.p = q.l = {}; q.weight = 0; }
        settle<3>(slabs, si, [&](int b, const F4* sum) {
            const F4 wb = loadu(&w[size_t(b)]);
            F4 all[3] = {sum[0], sum[1], sum[2]};
            if (solids) {
                float* const raw[3] = {&rawX[size_t(b)], &rawY[size_t(b)], &rawZ[size_t(b)]};
                for (int k = 0; k < 3; ++k) { if (rise) all[k] += loadu(raw[k]); storeu(raw[k], all[k]); }
            }
            storeu(&px[size_t(b)], all[0] * wb); storeu(&py[size_t(b)], all[1] * wb); storeu(&pz[size_t(b)], all[2] * wb);
            for (int i = b; i < std::min(b + 4, n); ++i) {
                const size_t p = size_t(i);
                if (asleep[p]) { px[p] = py[p] = pz[p] = 0; continue; }
                const int touching = touchCount[p];
                const bool bound = jelly && matters[mat[p]].stiffness > 0;
                if (!touching && !bound) continue;
                Vec3 at{px[p], py[p], pz[p]};
                if (bound) {
                    const Bond* bond = &bonds[size_t(id[p]) * kBonds];
                    Vec3 pull;
                    for (int q = 0; q < kBonds; ++q) {
                        if (bond[q].to < 0) continue;
                        const size_t j = size_t(where[size_t(bond[q].to)]);
                        const Vec3 d{x[p] - x[j], y[p] - y[j], z[p] - z[j]};
                        const float l2 = lengthSq(d);
                        if (l2 > 0) pull -= d * (bond[q].pull / std::sqrt(l2));
                    }
                    at += pull * w[p];
                }
                if (touching) {
                    const Vec3 u{vx[p] * dt, vy[p] * dt, vz[p] * dt};
                    const Touch* touch = &touches[size_t(touchFirst[p])];
                    const float mass = volume * kRef / w[p];
                    float normal[kMaxPlanes] = {};
                    Vec3 got[kMaxPlanes], slip[kMaxPlanes];
                    for (int q = 0; q < touching; ++q) {
                        const Touch& a = touch[q];
                        slip[q] = a.slide;
                        if (a.partner >= 0) { const Partner& body = partners[size_t(partnerOf[size_t(a.body)])]; slip[q] += (body.dv + cross(body.dw, a.arm)) * dt; }
                        got[q] = a.press * (maxf(0, lam[p]) * mirror * w[p]);
                        normal[q] = maxf(0, dot(got[q], a.n));
                        at += got[q];
                    }
                    for (int round = 0; round < (touching > 1 ? 3 : 1); ++round)
                        for (int q = 0; q < touching; ++q) {
                            const Touch& a = touch[q];
                            const float into = hard - a.gap - dot(a.n, at - (slip[q] - a.slide));
                            if (into > 0) { at += a.n * into; got[q] += a.n * into; normal[q] += into; }
                            if (a.mu > 0 && round == 0 && normal[q] > 0 && a.gap < desc.spacing) {  // only the layer that touches rubs
                                Vec3 t = u + at - slip[q];
                                t = t - a.n * dot(a.n, t);
                                const float way = length(t), most = a.mu * normal[q];
                                if (way > 1e-12f) { const Vec3 stop = t * -(way <= most ? 1.0f : most / way); at += stop; got[q] += stop; }
                            }
                        }
                    for (int q = 0; q < touching; ++q)
                        if (touch[q].partner >= 0) {
                            Push& sum = s.sums[size_t(touch[q].partner)];
                            const Vec3 impulse = got[q] * (-mass / dt);
                            sum.p += impulse; sum.l += cross(touch[q].arm, impulse);
                            if (normal[q] > 0) sum.weight += mass;
                        }
                }
                px[p] = at.x; py[p] = at.y; pz[p] = at.z;
            }
            if (solids) {  // the whole way, as the strain wants it
                const F4 step = splat(dt);
                const size_t q = size_t(b);
                storeu(&dx[q], loadu(&px[q]) + loadu(&vx[q]) * step); storeu(&dy[q], loadu(&py[q]) + loadu(&vy[q]) * step); storeu(&dz[q], loadu(&pz[q]) + loadu(&vz[q]) * step);
            }
        });
    });
    // bodies, in the order of the slabs
    for (Partner& q : partners) { q.push = q.spin = {}; q.weight = 0; }
    for (const Slab& t : slabs) for (const Push& s : t.sums) { Partner& q = partners[size_t(partnerOf[size_t(s.body)])]; q.push += s.p; q.spin += s.l; q.weight += s.weight; }
    for (Partner& q : partners) {
        const float share = 1 / (1 + 1.5f * q.weight * q.invMass);  // light bodies follow slowly, or they would overshoot
        q.dv += (unlocked((q.push + q.lift) * q.invMass, q.lockLinear) - q.dv) * share;
        q.dw += (unlocked(mul(q.invI, q.spin + q.liftSpin), q.lockAngular) - q.dw) * share;
    }
}

// The stresses answer to the errors that are left.
void ParticleMatter::Data::correct(bool firstTime, bool shearToo, float omega, float beta, float dt) {
    struct Rule { float yield, friction, thick, tension; bool carries; };
    Rule rules[256];
    const float unit = dt * dt / kRef;
    for (size_t k = 0; k < matters.size(); ++k) {
        const Matter& a = matters[k];
        rules[k] = {a.cohesion * unit * 1.41421356f, a.friction * 1.41421356f, 2 * a.viscosity * dt / kRef, a.tension * unit / carry, a.solid()};
    }
    const int count = int(slabs.size());
    // Numbers per particle: the density error taken away; the row sum (first time); the gradient of the way (solids).
    auto pairs = [&](auto withStress, auto withRow, Slab& s) {
        constexpr bool stress = decltype(withStress)::value, row = decltype(withRow)::value;
        constexpr int G = row ? 2 : 1, K = G + (stress ? 9 : 0);
        float* const out = fresh<K>(s) - std::ptrdiff_t(s.a) * K;
        const float *const X = x.data(), *const Y = y.data(), *const Z = z.data(), *const Ex = evenX.data(), *const Ey = evenY.data(), *const Ez = evenZ.data(), *const values = s.c.data();
        const int32_t* const lists = s.near.data();
        const float *const ax = solids ? dx.data() : px.data(), *const ay = solids ? dy.data() : py.data(), *const az = solids ? dz.data() : pz.data();
        for (int i = s.a; i < std::min(s.b, n); ++i) {
            const size_t p = size_t(i);
            const int k = blocks[p];
            if (!k) continue;
            const F4 xi = splat(x[p]), yi = splat(y[p]), zi = splat(z[p]), axi = splat(ax[p]), ayi = splat(ay[p]), azi = splat(az[p]);
            const F4 evx = splat(evenX[p]), evy = splat(evenY[p]), evz = splat(evenZ[p]);
            const int32_t* near = lists + first[p];
            const float* co = values + size_t(first[p]) * 4;
            F4 a[K];
            for (F4& v : a) v = zero();
            const bool full = stress && heavy[p];
            for (int t = 0; t < k; ++t) {
                const std::ptrdiff_t j = near[t];
                const F4 c = loadu(co + t * 4);
                float* o = out + std::ptrdiff_t(near[t]) * K;
                F4 ex = xi - loadu(X + j), ey = yi - loadu(Y + j), ez = zi - loadu(Z + j);
                const F4 ux = axi - loadu(ax + j), uy = ayi - loadu(ay + j), uz = azi - loadu(az + j);
                if constexpr (row) {
                    const F4 q = c * (ex * (evx - loadu(Ex + j)) + ey * (evy - loadu(Ey + j)) + ez * (evz - loadu(Ez + j)));
                    a[1] += q; lend(o + 4, q);
                }
                if constexpr (stress) if (full) {
                    ex = ex * c; ey = ey * c; ez = ez * c;
                    const F4 q[9] = {ux * ex, ux * ey, ux * ez, uy * ex, uy * ey, uy * ez, uz * ex, uz * ey, uz * ez};
                    for (int f = 0; f < 9; ++f) { a[G + f] += q[f]; lend(o + 4 * (G + f), q[f]); }
                    continue;
                }
                const F4 q = c * (ex * ux + ey * uy + ez * uz);
                a[0] += q; lend(o, q);
            }
            float* o = out + std::ptrdiff_t(i & ~3) * K + (i & 3);
            for (int f = 0; f < K; ++f) o[f * 4] += hsum(a[f]);
        }
    };
    auto each = [&](auto withStress, auto withRow, int si) {
        constexpr bool stress = decltype(withStress)::value, row = decltype(withRow)::value;
        constexpr int G = row ? 2 : 1, K = G + (stress ? 9 : 0);
        Slab& s = slabs[size_t(si)];
        s.error = 0; s.pressed = 0;
        settle<K>(slabs, si, [&](int b, const F4* sums) {
            alignas(16) float sum[K][4], solid[4] = {}, yields[4] = {}, rubs[4] = {}, thick[4] = {};
            for (int k = 0; k < K; ++k) store(sum[k], sums[k]);
            for (int l = 0; l < 4 && b + l < n; ++l) {
                const size_t p = size_t(b + l);
                if (asleep[p]) { if (solids) gone[p] = 0; continue; }
                const Rule& rule = rules[mat[p]];
                float now = err[p] - sum[0][l];
                if (solids) now += made[p];
                if constexpr (stress) now -= sum[G][l] + sum[G + 4][l] + sum[G + 8][l];
                const Vec3 at{px[p], py[p], pz[p]};
                float rows = row ? sum[G - 1][l] : 0;
                for (int q = 0; q < touchCount[p]; ++q) {
                    const Touch& a = touches[size_t(touchFirst[p] + q)];
                    Vec3 way = at;
                    if (a.partner >= 0) { const Partner& body = partners[size_t(partnerOf[size_t(a.body)])]; way -= (body.dv + cross(body.dw, a.arm)) * dt; }
                    now -= mirror * dot(a.press, way);  // the transpose of the push, or energy would not balance
                    if constexpr (row) rows += mirror * dot(a.press, Vec3{evenX[p], evenY[p], evenZ[p]});
                }
                if constexpr (row) {
                    // At a surface all neighbours push the same way and the own response says little about the sum. The
                    // answer to equal pressures is the row sum of the matrix: with it in the diagonal the iteration can
                    // not run away.
                    const float all = diag[p] + rowShare * maxf(0, rows);
                    diag[p] = all > 1e-6f ? 1 / all : 0;
                }
                const float before = lam[p];
                const float value = maxf(-rule.tension, before + omega * now * diag[p]);
                if (value > 0) { s.error += double(std::fabs(now)); ++s.pressed; }
                lam[p] = maxf(-rule.tension, value + beta * (value - last[p]));  // Nesterov: goes on in the same direction
                last[p] = value;
                if (solids) gone[p] = lam[p] - before;  // spread() has used `before`
                if constexpr (stress) if (rule.carries) { solid[l] = 1; yields[l] = rule.yield; rubs[l] = rule.friction; thick[l] = rule.thick; }
            }
            if constexpr (stress) {  // shear, all four at once
                const size_t q0 = size_t(b);
                const M4 on = load(solid) > zero();
                if (!bits(on)) return;
                const F4* v = sums + G;
                F4 m[6], g[9], strain[6], next[6];
                for (int q = 0; q < 6; ++q) m[q] = loadu(&L[q][q0]);
                static constexpr int kRow[3][3] = {{0, 3, 4}, {3, 1, 5}, {4, 5, 2}};
                for (int i = 0; i < 3; ++i) for (int k = 0; k < 3; ++k) g[i * 3 + k] = v[i * 3] * m[kRow[0][k]] + v[i * 3 + 1] * m[kRow[1][k]] + v[i * 3 + 2] * m[kRow[2][k]];
                const F4 half = splat(0.5f), nil = zero(), one = splat(1.0f), third = (g[0] + g[4] + g[8]) * splat(1.0f / 3);
                for (int q = 0; q < 3; ++q) strain[q] = g[q * 4] - third;
                strain[3] = (g[1] + g[3]) * half; strain[4] = (g[2] + g[6]) * half; strain[5] = (g[5] + g[7]) * half;
                const F4 gain = loadu(&shearGain[q0]);
                F4 size = nil;
                for (int q = 0; q < 6; ++q) { next[q] = loadu(&shear[q][q0]) + gain * strain[q]; const F4 n2 = next[q] * next[q]; size += q < 3 ? n2 : n2 + n2; }
                size = sqrt(size);
                // Up to the yield stress a solid; what is above it relaxes to viscosity * rate (Bingham).
                const F4 flow = load(thick), yield = load(yields) + load(rubs) * loadu(&bears[q0]) * max(nil, min(loadu(&calm[q0]), loadu(&lam[q0]) * splat(4.0f)));
                const F4 over = size - yield;
                const F4 f = select(over > nil, (yield + over * flow / (flow + gain + splat(1e-20f))) / size, one);
                // what holds is calmed like a solid, what flows is not
                const F4 holds = maskz(yield > nil, max(nil, min(one, one - splat(firmness) * over / yield)));
                storeu(&firm[q0], select(on, holds, loadu(&firm[q0])));
                for (int q = 0; q < 6; ++q) { float* t = &shear[q][q0]; storeu(t, select(on, next[q] * f, loadu(t))); }
                turnStress(*this, q0, on);
            }
        });
        // bonds: both ends keep a copy and compute the same numbers
        if (jelly) for (int i = s.a; i < std::min(s.b, n); ++i) {
            const size_t p = size_t(i);
            const Matter& a = matters[mat[p]];
            if (asleep[p] || !(a.stiffness > 0)) continue;
            const float soft = desc.spacing * desc.spacing / (a.stiffness * unit);  // 1 / stiffness of a bond
            for (int q = 0; q < kBonds; ++q) {
                Bond& bond = bonds[size_t(id[p]) * kBonds + size_t(q)];
                if (bond.to < 0) continue;
                const size_t j = size_t(where[size_t(bond.to)]);
                const Vec3 d{x[p] - x[j], y[p] - y[j], z[p] - z[j]}, r{px[p] - px[j], py[p] - py[j], pz[p] - pz[j]};
                const float len = length(d);
                if (!(len > 0)) continue;
                const float longer = len + dot(d, r) / len - bond.rest;
                bond.pull += (longer - bond.pull * soft) / (4 * (w[p] + w[j]) + soft);
            }
        }
    };
    auto walk = [&](auto withStress, auto withRow) {
        runner().chunks(count, 1, [&](int si, int, int, int) { Slab& s = slabs[size_t(si)]; if (s.used) pairs(withStress, withRow, s); });
        runner().chunks(count, 1, [&](int si, int, int, int) { each(withStress, withRow, si); });
    };
    using Yes = std::true_type; using No = std::false_type;
    if (solids && shearToo) { if (firstTime) walk(Yes{}, Yes{}); else walk(Yes{}, No{}); }
    else { if (firstTime) walk(No{}, Yes{}); else walk(No{}, No{}); }
}

void ParticleMatter::Data::solve(float dt, int iterations) {
    for (int k = 0; k < iterations; ++k) {
        // Shear costs three times the work of pressure and changes slowly: every second time is enough.
        const auto shearAt = [&](int q) { return solids && (iterations - 1 - q) % shearEvery == 0; };
        spread<false>(dt, k == 0 || shearAt(k - 1));
        correct(k == 0, shearAt(k), pressureOmega, k + 1 < iterations ? momentum * float(k + 1) / float(k + 4) : 0, dt);
    }
    spread<false>(dt, true);
    // friction goes by the pressure of the last moments: every dip of the noise would cost stress for good
    if (solids) for (int i = 0; i < n; ++i) if (!asleep[size_t(i)]) calm[size_t(i)] += calmRate * (lam[size_t(i)] - calm[size_t(i)]);
    double error = 0;
    int pressed = 0;
    for (const Slab& s : slabs) { error += s.error; pressed += s.pressed; }
    stats.compression = pressed ? float(error / pressed) : 0;
}

// New velocities and places. The calming of neighbours (qx, qy, qz) goes by the speeds before the solver: one walk less.
// The longest way from where the walls were looked for to the next predicted place, m.
float ParticleMatter::Data::reaches(Vec3 fall, float dt) const {
    float most = 0;
    for (int i = 0; i < n; ++i) {
        const size_t p = size_t(i);
        if (!asleep[p]) most = maxf(most, lengthSq(Vec3{px[p] + (vx[p] + fall.x) * dt, py[p] + (vy[p] + fall.y) * dt, pz[p] + (vz[p] + fall.z) * dt}));
    }
    return std::sqrt(most);
}

// A light sub-step: the forces follow the particles, neighbours and pressures stay. That is what keeps the springs
// between them stable; the errors wait for the next full one, which lets off twice as much.
void ParticleMatter::Data::coast(float dt, bool walls) {
    if (!walls) runner().chunks(n, 512, [&](int, int b, int e, int) {
        for (int i = b; i < e; ++i) {
            const size_t p = size_t(i);
            const Vec3 way{px[p] + vx[p] * dt, py[p] + vy[p] * dt, pz[p] + vz[p] * dt};  // since the walls were looked at
            for (int q = 0; q < touchCount[p] && !asleep[p]; ++q) {
                Touch& a = touches[size_t(touchFirst[p] + q)];
                const float before = wallSlope(maxf(0, a.gap) / h);
                a.gap += dot(a.n, way - a.slide);
                if (before > 0) a.press = a.press * minf(4, wallSlope(maxf(0, a.gap) / h) / before);
            }
        }
    });
    else runner().chunks(int(slabs.size()), 1, [&](int si, int, int, int) {  // the walls were looked for anew
        Slab& s = slabs[size_t(si)];
        s.sums.clear();
        for (int i = s.a; i < std::min(s.b, n); ++i) for (int q = 0; q < touchCount[size_t(i)]; ++q) partnerIn(s, touches[size_t(touchFirst[size_t(i)] + q)]);
    });
    std::fill_n(qx.begin(), n, 0.0f); std::fill_n(qy.begin(), n, 0.0f); std::fill_n(qz.begin(), n, 0.0f);
    spread<true>(dt, true);
}
void ParticleMatter::Data::finish(float dt, const World* world) {
    // the noise of a few iterations grows with the speed that gravity adds in one of them
    const float calmSpeed = params->sleepSpeed > 0 ? maxf(params->sleepSpeed, 0.5f * length(params->gravity) * dt) : 0, slow = calmSpeed * calmSpeed;
    auto settleDown = [&](size_t p) {
        x[p] += px[p]; y[p] += py[p]; z[p] += pz[p];
        vx[p] += qx[p]; vy[p] += qy[p]; vz[p] += qz[p];
        const float v2 = vx[p] * vx[p] + vy[p] * vy[p] + vz[p] * vz[p];
        // a single jolt only sets it back a little, or in a large pool some particle would always keep the others awake
        still[p] = uint16_t(v2 < slow ? std::min(int(still[p]) + 1, 120) : v2 < 4 * slow ? std::max(0, int(still[p]) - 4) : 0);
    };
    runner().chunks(int(slabs.size()), 1, [&](int si, int, int, int) {
        Slab& s = slabs[size_t(si)];
        s.candidates.clear();
        const float inv = 1 / dt;
        for (int i = s.a; i < std::min(s.b, n); ++i) {
            const size_t p = size_t(i);
            if (asleep[p]) continue;
            vx[p] += px[p] * inv; vy[p] += py[p] * inv; vz[p] += pz[p] * inv;
            if (world && px[p] * px[p] + py[p] * py[p] + pz[p] * pz[p] > (touchCount[p] ? 0.0025f : 0.0625f) * h * h) { s.candidates.push_back(i); continue; }
            settleDown(p);
        }
    });
    // Pushed far from the predicted place it may have met walls that were not near there: sweep it again.
    for (const Slab& s : slabs) for (int i : s.candidates) {
        const size_t p = size_t(i);
        const Vec3 from{ox[p], oy[p], oz[p]}, way = Vec3{x[p] + px[p], y[p] + py[p], z[p] + pz[p]} - from;
        QueryFilter filter;
        filter.mask = params->mask;
        const RayHit hit = world->raycast(moved(desc.origin, from), way, filter);
        if (hit.hit && hit.fraction < 1 && dot(way, hit.normal) < 0) {
            const float back = minf(0.1f * desc.spacing, hit.fraction * length(way));
            const Vec3 to = from + way * hit.fraction + hit.normal * back;
            px[p] = to.x - x[p]; py[p] = to.y - y[p]; pz[p] = to.z - z[p];
            vx[p] = (to.x - from.x) / dt; vy[p] = (to.y - from.y) / dt; vz[p] = (to.z - from.z) / dt;
        }
        settleDown(p);
    }
    if (jelly) for (int i = 0; i < n; ++i) {  // tear
        const size_t p = size_t(i);
        const Matter& a = matters[mat[p]];
        if (asleep[p] || !(a.stiffness > 0)) continue;
        for (int q = 0; q < kBonds; ++q) {
            Bond& bond = bonds[size_t(id[p]) * kBonds + size_t(q)];
            if (bond.to < 0) continue;
            const size_t j = size_t(where[size_t(bond.to)]);
            const float l2 = lengthSq(Vec3{x[p] - x[j], y[p] - y[j], z[p] - z[j]}), most = bond.rest * (1 + a.tear);
            if (l2 > most * most) {
                for (int r = 0; r < kBonds; ++r) { Bond& back = bonds[size_t(bond.to) * kBonds + size_t(r)]; if (back.to == id[p]) back.to = -1; }
                bond.to = -1;
            }
        }
    }
}

}  // namespace d3::phys::dim3
