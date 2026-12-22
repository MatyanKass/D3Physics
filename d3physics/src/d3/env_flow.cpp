// D3 Physics 3D: how the air of the grid moves. See env_grid.h for the layout.
//
//   moveAir        carries the velocity along with itself (upwind, second order with a limiter) and adds lift
//   solvePressure  finds the pressure that brings n R T / V back to that of the surroundings, by
//                  multigrid whose coarse levels are 4^3, 2^3 and 1 cell per brick, and applies it
//   carry          moves gases and energy through the faces: what leaves one cell enters the next
//   derive         temperature, pressure and lift from what is stored
//
// The limiter is the monotonised central one of van Leer (J. Comput. Phys. 23, 1977). Every flux is
// computed from the same numbers by the two bricks that share a face, so both get the same bits.
#include <algorithm>
#include <cmath>

#include "env_grid.h"

namespace d3::phys::dim3 {

using namespace d3::simd;

namespace {

// A brick with a border of two cells below and three above (four along x, to keep the rows aligned).
constexpr int kLx = 16, kLy = 13, kLz = 13, kLocal = kLx * kLy * kLz;
constexpr int spot(int x, int y, int z) { return (x + 4) + kLx * ((y + 2) + kLy * (z + 2)); }
constexpr int kStep[3] = {1, kLx, kLx * kLy};
struct alignas(16) Local { float f[kLocal + 16]; };
struct alignas(16) Faces { float x[kRows][12], y[9 * 8][8], z[9 * 8][8]; };  // y: x + 8 * (y + 9 * z), z: x + 8 * (y + 8 * z)

inline int nbIndex(int dx, int dy, int dz) { return (dx + 1) + 3 * ((dy + 1) + 3 * (dz + 1)); }
constexpr int kSideNb[6] = {12, 14, 10, 16, 4, 22};  // -x +x -y +y -z +z in Brick::nb

inline void copy8(float* to, const float* from) { store(to, load(from)); store(to + 4, load(from + 4)); }

// The upwind value with a limited slope, times the Courant number c, minus mixing.
// corr = (sign(c) - c) / 2 * smoothness
D3_INLINE F4 flux(F4 qm, F4 q0, F4 q1, F4 q2, F4 c, F4 corr, F4 mix) {
    const F4 d = q1 - q0;
    const M4 right = c > zero();
    const F4 up = select(right, q0 - qm, q2 - q1), q = select(right, q0, q1);
    const F4 most = min(abs(up), abs(d)) * splat(2.0f), mean = (up + d) * splat(0.5f);
    const F4 slope = maskz(up * d > zero(), min(max(mean, -most), most));
    return c * (q + corr * slope) - mix * d;
}
// Whole quanta: x + 1.5 * 2^8 has the quantum as its last bit while |x| < 128; above that 8 quanta.
D3_INLINE F4 toQuanta(F4 x) {
    const F4 round = select(abs(x) < splat(127.0f), splat(384.0f), splat(3072.0f));
    return (x + round) - round;
}
D3_INLINE F4 flux1(F4 q0, F4 q1, F4 c, F4 mix) { return c * select(c > zero(), q0, q1) - mix * (q1 - q0); }
D3_INLINE F4 slopeWeight(F4 c, F4 smooth) { return (select(c > zero(), splat(0.5f), splat(-0.5f)) - splat(0.5f) * c) * smooth; }

// Courant number and flux of the velocity component f through the faces at i, along Dir; the
// component itself lies along Comp. eddy: mixing by shear, (0.2 h)^2 |du/dx| after Smagorinsky.
template <int Comp, int Dir, bool Fine> D3_INLINE void windFace(const float* f, const float* vel, int i, F4 kk, F4 mix, F4 eddy, F4 half, F4 most, F4& F, F4& C) {
    constexpr int sc = kStep[Comp], sd = kStep[Dir];
    const F4 c = (loadu(vel + i - sc) + loadu(vel + i)) * kk, q0 = loadu(f + i - sd), q1 = loadu(f + i), d = q1 - q0;
    C = c;
    const M4 right = c > zero();
    const F4 q = select(right, q0, q1), m = min(mix + abs(d) * eddy, most);
    if constexpr (Fine) {
        const F4 up = select(right, q0 - loadu(f + i - 2 * sd), loadu(f + i + sd) - q1);
        const F4 cap = min(abs(up), abs(d)) * splat(2.0f), mean = (up + d) * half;
        const F4 slope = maskz(up * d > zero(), min(max(mean, -cap), cap));
        F = c * (q + (select(right, half, -half) - half * c) * slope) - m * d;
    } else F = c * q - m * d;
}
struct Wind { float kk, mix, eddy; };
// One component of the wind after a step, in `out` (and `edge` for upper faces of ours). The fluxes
// roll along: a row for x, two rows for y, two layers for z, so that everything stays in the cache.
template <int Comp, bool Fine> void windStep(const float* f, const Local* q, const float* lift, float push, const Wind& a, bool more, float* out, float* edge) {
    const F4 kk = splat(a.kk), mix = splat(a.mix), eddy = splat(a.eddy), half = splat(0.5f), most = splat(0.12f), pp = splat(push);
    const float *u = q[0].f, *v = q[1].f, *w = q[2].f;
    const int nx = Comp == 0 && more ? 9 : 8, ny = Comp == 1 && more ? 9 : 8, nz = Comp == 2 && more ? 9 : 8;
    F4 FY[2][3], CY[2][3], FZ[2][9][3], CZ[2][9][3];
    alignas(16) float line[12];
    auto layer = [&](int z) {
        for (int y = 0; y < ny; ++y)
            for (int x = 0; x < nx; x += 4) windFace<Comp, 2, Fine>(f, w, spot(x, y, z), kk, mix, eddy, half, most, FZ[z & 1][y][x >> 2], CZ[z & 1][y][x >> 2]);
    };
    auto row = [&](int y, int z) {
        for (int x = 0; x < nx; x += 4) windFace<Comp, 1, Fine>(f, v, spot(x, y, z), kk, mix, eddy, half, most, FY[y & 1][x >> 2], CY[y & 1][x >> 2]);
    };
    layer(0);
    for (int z = 0; z < nz; ++z) {
        layer(z + 1);
        const auto &F0 = FZ[z & 1], &F1 = FZ[(z + 1) & 1], &C0 = CZ[z & 1], &C1 = CZ[(z + 1) & 1];
        row(0, z);
        for (int y = 0; y < ny; ++y) {
            row(y + 1, z);
            F4 fx, cx;
            windFace<Comp, 0, Fine>(f, u, spot(0, y, z), kk, mix, eddy, half, most, fx, cx);
            const F4 *Fy0 = FY[y & 1], *Fy1 = FY[(y + 1) & 1], *Cy0 = CY[y & 1], *Cy1 = CY[(y + 1) & 1];
            for (int x = 0; x < nx; x += 4) {
                const int i = spot(x, y, z), j = x >> 2;
                F4 fn = zero(), cn = zero();
                if (x < 8) windFace<Comp, 0, Fine>(f, u, i + 4, kk, mix, eddy, half, most, fn, cn);
                const F4 q0 = loadu(f + i);
                const F4 dF = (fx - simd_ext::shifted(fx, fn)) + (Fy0[j] - Fy1[j]) + (F0[y][j] - F1[y][j]);
                const F4 dC = (simd_ext::shifted(cx, cn) - cx) + (Cy1[j] - Cy0[j]) + (C1[y][j] - C0[y][j]);
                fx = fn; cx = cn;
                F4 n = q0 + dF + q0 * dC;
                if (push != 0) n += (loadu(lift + i - kStep[Comp]) + loadu(lift + i)) * pp;
                store(line + x, n);
            }
            if (y < 8 && z < 8) copy8(out + 8 * (y + 8 * z), line);
            if (nx == 9) edge[y + 8 * z] = line[8];
            else if (y == 8) copy8(edge + 64 + 8 * z, line);
            else if (z == 8) copy8(edge + 128 + 8 * y, line);
        }
    }
}

template <class D> void gather(const D& d, const Brick& b, int field, float* q) {
    const float* s[7];
    s[6] = d.see(b, b.nb[13], field);
    for (int k = 0; k < 6; ++k) s[k] = d.see(b, b.nb[kSideNb[k]], field);
    for (int z = 0; z < 8; ++z)
        for (int y = 0; y < 8; ++y) {
            const int r = 8 * (y + 8 * z);
            float* t = q + spot(0, y, z);
            copy8(t, s[6] + r);
            t[-2] = s[0][r + 6]; t[-1] = s[0][r + 7];
            t[8] = s[1][r]; t[9] = s[1][r + 1];
        }
    for (int k = 0; k < 2; ++k)
        for (int j = 0; j < 8; ++j) {
            copy8(q + spot(0, k - 2, j), s[2] + 8 * (6 + k + 8 * j));
            copy8(q + spot(0, 8 + k, j), s[3] + 8 * (k + 8 * j));
            copy8(q + spot(0, j, k - 2), s[4] + 8 * (j + 8 * (6 + k)));
            copy8(q + spot(0, j, 8 + k), s[5] + 8 * (j + 8 * k));
        }
}

// Velocities need the edges of the block too, and the faces kept in kEdge where a neighbour is missing.
template <class D> void gatherVelocity(const D& d, const Brick& b, int comp, float* q) {
    const float* page[27];
    const float* edge[27];
    for (int k = 0; k < 27; ++k) {
        page[k] = d.see(b, b.nb[k], comp);
        edge[k] = d.airAt(b.nb[k]) ? d.pool.at(d.at(b.nb[k]).cur[kEdge]) : nullptr;
    }
    for (int z = -2; z < 11; ++z) {
        const int bz = z < 0 ? -1 : (z > 7 ? 1 : 0), zz = z & 7;
        for (int y = -2; y < 11; ++y) {
            const int by = y < 0 ? -1 : (y > 7 ? 1 : 0), yy = y & 7;
            const int n = nbIndex(0, by, bz), r = 8 * (yy + 8 * zz);
            float* t = q + spot(0, y, z);
            copy8(t, page[n] + r);
            t[-4] = t[-3] = 0;
            t[-2] = page[n - 1][r + 6]; t[-1] = page[n - 1][r + 7];
            t[8] = page[n + 1][r]; t[9] = page[n + 1][r + 1]; t[10] = page[n + 1][r + 2]; t[11] = page[n + 1][r + 3];
            if (comp == kU) {
                if (!edge[n + 1] && edge[n]) t[8] = edge[n][yy + 8 * zz];
            } else if (comp == kV) {
                if (y == 8) {
                    const int m = nbIndex(0, 0, bz);
                    if (!edge[n] && edge[m]) copy8(t, edge[m] + 64 + 8 * zz);
                    if (!edge[n - 1] && edge[m - 1]) t[-1] = edge[m - 1][64 + 7 + 8 * zz];
                    if (!edge[n + 1] && edge[m + 1]) t[8] = edge[m + 1][64 + 8 * zz];
                }
            } else if (z == 8) {
                const int m = nbIndex(0, by, 0);
                if (!edge[n] && edge[m]) copy8(t, edge[m] + 128 + 8 * yy);
                if (!edge[n - 1] && edge[m - 1]) t[-1] = edge[m - 1][128 + 7 + 8 * yy];
                if (!edge[n + 1] && edge[m + 1]) t[8] = edge[m + 1][128 + 8 * yy];
            }
        }
    }
}

// All 9 faces along each axis, as volume flow per area: velocity times the open share.
template <class D> void gatherFaces(const D& d, const Brick& b, Faces& f) {
    const float* u = d.pool.at(b.cur[kU]);
    const float* v = d.pool.at(b.cur[kV]);
    const float* w = d.pool.at(b.cur[kW]);
    const float* e = d.pool.at(b.cur[kEdge]);
    const int nx = b.nb[14], ny = b.nb[16], nz = b.nb[22];
    const float* un = d.airAt(nx) ? d.pool.at(d.at(nx).cur[kU]) : nullptr;
    const float* vn = d.airAt(ny) ? d.pool.at(d.at(ny).cur[kV]) : nullptr;
    const float* wn = d.airAt(nz) ? d.pool.at(d.at(nz).cur[kW]) : nullptr;
    for (int r = 0; r < kRows; ++r) {
        copy8(f.x[r], u + 8 * r);
        f.x[r][8] = un ? un[8 * r] : e[r];
        f.x[r][9] = f.x[r][10] = f.x[r][11] = 0;
    }
    for (int z = 0; z < 8; ++z) {
        for (int y = 0; y < 8; ++y) { copy8(f.y[y + 9 * z], v + 8 * (y + 8 * z)); copy8(f.z[y + 8 * z], w + 8 * (y + 8 * z)); }
        copy8(f.y[8 + 9 * z], vn ? vn + 64 * z : e + 64 + 8 * z);
        copy8(f.z[64 + z], wn ? wn + 8 * z : e + 128 + 8 * z);
    }
    if (b.cur[kOpenX] < 0) return;
    const float* ox = d.pool.at(b.cur[kOpenX]);
    const float* oy = d.pool.at(b.cur[kOpenY]);
    const float* oz = d.pool.at(b.cur[kOpenZ]);
    const float* oh = d.pool.at(b.cur[kOpenHi]);
    auto times8 = [](float* a, const float* o) { store(a, load(a) * load(o)); store(a + 4, load(a + 4) * load(o + 4)); };
    for (int r = 0; r < kRows; ++r) { times8(f.x[r], ox + 8 * r); f.x[r][8] *= oh[r]; }
    for (int z = 0; z < 8; ++z) {
        for (int y = 0; y < 8; ++y) { times8(f.y[y + 9 * z], oy + 8 * (y + 8 * z)); times8(f.z[y + 8 * z], oz + 8 * (y + 8 * z)); }
        times8(f.y[8 + 9 * z], oh + 64 + 8 * z);
        times8(f.z[64 + z], oh + 128 + 8 * z);
    }
}

inline float hmax(F4 a) { alignas(16) float t[4]; store(t, a); return maxf(maxf(t[0], t[1]), maxf(t[2], t[3])); }
inline double hsum(F4 a) { alignas(16) float t[4]; store(t, a); return double(t[0]) + double(t[1]) + double(t[2]) + double(t[3]); }

}  // namespace

// ---------------------------------------------------------------- what follows from the stored fields

void Environment::Data::derive(Brick& b, uint64_t rows, bool fromNext) {
    const float* n[kMaxChannels];
    F4 a[kMaxChannels], c[kMaxChannels], m[kMaxChannels];
    bool gas[kMaxChannels];
    int count = 0;
    for (int k = 0; k < int(channels.size()); ++k)
        if (b.channels >> k & 1u) {
            n[count] = pool.at(fromNext ? nxtOf(b, channelField(k)) : b.cur[channelField(k)]);
            a[count] = splat(channels[size_t(k)].a); c[count] = splat(channels[size_t(k)].b); m[count] = splat(channels[size_t(k)].mass);
            gas[count++] = channels[size_t(k)].gas > 0;
        }
    const float* E = pool.at(fromNext ? b.nxt[kE] : b.cur[kE]);
    float *T = cur(b, kT), *PE = cur(b, kPE), *lift = pool.at(fromNext ? b.nxt[kG] : b.cur[kG]);
    const F4 t0 = splat(float(kT0)), R = splat(float(kGasR)), p0 = splat(ambientP), rho = splat(ambientRho), half = splat(0.5f * ambientRho);
    const F4 tiny = splat(1e-6f), coldest = splat(-250.0f), one5 = splat(1.5f);
    for (int r = 0; r < kRows; ++r) {
        if (!(rows >> r & 1u)) continue;
        for (int i = 8 * r; i < 8 * r + 8; i += 4) {
            F4 A = tiny, B = zero(), N = zero(), M = zero();
            for (int k = 0; k < count; ++k) {
                const F4 x = load(n[k] + i);
                A += a[k] * x; B += c[k] * x; M += m[k] * x;
                if (gas[k]) N += x;
            }
            const F4 e = load(E + i);
            const F4 root = sqrt(max(A * A + (B + B) * e, zero()));
            const F4 t = max((e + e) / (A + root), coldest);
            const F4 temp = t0 + t, p = R * temp * N;
            store(T + i, temp);
            store(PE + i, p - p0);
            store(lift + i, (rho - M) * one5 / (M + half));
        }
    }
}

void Environment::Data::energyFlow(const Brick& b, float* G) const {
    const float *E = pool.at(b.cur[kE]), *T = pool.at(b.cur[kT]);
    const float* n[kMaxChannels];
    F4 a[kMaxChannels];
    int count = 0, gases = 0;
    for (int pass = 0; pass < 2; ++pass)  // gases first
        for (int k = 0; k < int(channels.size()); ++k)
            if ((b.channels >> k & 1u) && (channels[size_t(k)].gas > 0) == (pass == 0)) { n[count] = pool.at(b.cur[channelField(k)]); a[count++] = splat(channels[size_t(k)].a); gases += pass == 0; }
    const F4 t0 = splat(float(kT0)), R = splat(float(kGasR));
    for (int i = 0; i < kCells; i += 4) {
        F4 A = zero(), N = zero();
        for (int k = 0; k < gases; ++k) { const F4 x = load(n[k] + i); A += a[k] * x; N += x; }
        for (int k = gases; k < count; ++k) A += a[k] * load(n[k] + i);
        store(G + i, load(E + i) + R * load(T + i) * N + t0 * A);
    }
}
void Environment::Data::pressures(int brick, float* P) const {
    const Pressure& me = pressure[size_t(brick)];
    for (int r = 0; r < kRows; ++r) {
        F4 e = loadu(me.p[0][r] + 1), o = loadu(me.p[1][r] + 1), l, m;
        if ((r + (r >> 3)) & 1) std::swap(e, o);
        simd_ext::zip(e, o, l, m);
        store(P + 8 * r, l);
        store(P + 8 * r + 4, m);
    }
}

void Environment::Data::refreshRows() {
    each(active, [&](int i) { Brick& b = at(i); if (b.rows) { derive(b, b.rows, false); b.rows = 0; } }, 4);
}

// ---------------------------------------------------------------- velocity

void Environment::Data::moveAir(float dt) {
    if (movers.empty()) return;
    const bool fine = secondOrder;
    int steps = 1;
    float fastest = 0;
    for (int i : active) fastest = maxf(fastest, at(i).outflow);
    steps = std::max(1, std::min(substepLimit, int(std::ceil(fastest * dt / 0.7f))));
    // Lift is at most 3 g, on two faces of a cell for each axis: in a long tick, or under a strong pull, the air gets faster than it was.
    const Vec3 g = use.gravity;
    const float reach = fastest + 5 * length(g) * dt / h;
    if (reach * dt > 0.95f * float(steps)) steps = std::max(steps, std::min(substepLimit, int(std::ceil(minf(reach * dt / 0.9f, 1000.0f)))));
    const float sub = dt / float(steps), k = sub / h;
    const float throttle = reach * sub > 0.95f ? 0.95f / (reach * sub) : 1.0f;  // the same for all: what flows in must flow out
    const float mix = minf(use.mixing * sub / (h * h), 0.12f);
    for (int s = 0; s < steps; ++s) {
        auto take = [&](Brick& b) { for (int f : {kU, kV, kW}) b.nxt[f] = pool.takeRaw(); b.nxt[kEdge] = pool.take(0); };
        rolling(take, [&](int index) {
            Brick& b = at(index);
            Local q[3], lift;
            for (int c = 0; c < 3; ++c) gatherVelocity(*this, b, c, q[c].f);
            gather(*this, b, kLift, lift.f);
            const Wind wind{0.5f * k * throttle, mix, 0.04f * k * throttle};  // mixing by shear is an exchange as well: not throttled it blew up
            float* edge = pool.at(b.nxt[kEdge]);
            for (int c = 0; c < 3; ++c) {
                const bool more = !airAt(b.nb[c == 0 ? 14 : (c == 1 ? 16 : 22)]);  // the upper faces are ours
                using Step = void (*)(const float*, const Local*, const float*, float, const Wind&, bool, float*, float*);
                static constexpr Step kSteps[2][3] = {{windStep<0, false>, windStep<1, false>, windStep<2, false>}, {windStep<0, true>, windStep<1, true>, windStep<2, true>}};
                kSteps[fine][c](q[c].f, q, lift.f, -get(g, c) * sub * 0.5f, wind, more, pool.at(b.nxt[c]), edge);
            }
            if (b.cur[kOpenX] >= 0) {  // no wind through walls
                for (int c = 0; c < 3; ++c) {
                    const float* o = pool.at(b.cur[kOpenX + c]);
                    float* out = pool.at(b.nxt[c]);
                    for (int i = 0; i < kCells; i += 4) store(out + i, maskz(load(o + i) > zero(), load(out + i)));
                }
                const float* o = pool.at(b.cur[kOpenHi]);
                for (int i = 0; i < 192; ++i) if (!(o[i] > 0)) edge[i] = 0;
            }
        }, [&](Brick& b) { for (int f : {kU, kV, kW, kEdge}) renew(b, f); });
    }
}

// The largest speeds and the Courant numbers of the coming transport.
void Environment::Data::measureSpeed(float) {
    each(active, [&](int index) {
        Brick& b = at(index);
        Faces f;
        gatherFaces(*this, b, f);
        F4 most = zero(), speed = zero(), side[6] = {zero(), zero(), zero(), zero(), zero(), zero()};
        F4 first = zero(), last = zero();
        for (int z = 0; z < 8; ++z)
            for (int y = 0; y < 8; ++y) {
                const int r = y + 8 * z;
                F4 row = zero();
                for (int x = 0; x < 8; x += 4) {
                    const F4 x0 = load(f.x[r] + x), x1 = loadu(f.x[r] + x + 1), y0 = load(f.y[y + 9 * z] + x), y1 = load(f.y[y + 1 + 9 * z] + x), z0 = load(f.z[r] + x), z1 = load(f.z[r + 8] + x);
                    const F4 o = zero();
                    most = max(most, (max(x1, o) - min(x0, o)) + (max(y1, o) - min(y0, o)) + (max(z1, o) - min(z0, o)));
                    const F4 fast = max(max(abs(x0), abs(x1)), max(max(abs(y0), abs(y1)), max(abs(z0), abs(z1))));
                    row = max(row, fast);
                    if (x == 0) first = max(first, fast); else last = max(last, fast);
                }
                if (y == 0) side[2] = max(side[2], row);
                if (y == 7) side[3] = max(side[3], row);
                if (z == 0) side[4] = max(side[4], row);
                if (z == 7) side[5] = max(side[5], row);
                speed = max(speed, row);
            }
        b.outflow = hmax(most) / h;
        b.speed = hmax(speed);
        for (int k = 2; k < 6; ++k) b.sideSpeed[k] = hmax(side[k]);
        b.sideSpeed[0] = lane(first, 0);
        b.sideSpeed[1] = lane(last, 3);
        if (!std::isfinite(b.outflow)) b.outflow = 1e6f;
    }, 4);
}

// The same factor everywhere: then what flows into a cell still flows out of it. A limit for each
// face would pile up gas where it bites.
void Environment::Data::calmDown(float dt) {
    float fastest = 0;
    for (int i : active) fastest = maxf(fastest, at(i).outflow);
    const float can = 0.94f * float(substepLimit);
    stats.throttled = 1;
    if (!(fastest * dt > can)) return;
    const float share = can / (fastest * dt);
    stats.throttled = share;
    each(active, [&](int i) {
        Brick& b = at(i);
        for (int f : {kU, kV, kW, kEdge}) { float* v = cur(b, f); for (int c = 0; c < kCells; c += 4) store(v + c, load(v + c) * splat(share)); }
        b.outflow *= share;
        b.speed *= share;
        for (float& s : b.sideSpeed) s *= share;
    }, 4);
}

// ---------------------------------------------------------------- transport
// A float counts single quanta up to 512 mol/m^3 only, some 12 atmospheres. Where a cell holds more, the
// sums are made again in doubles and what the rounding dropped goes to the emptiest cell of the brick.
// Returns what found no place there.
template<class Faces> static double keepQuanta(const Faces& F, const float* now, float* next) {
    double rest = 0;
    int least = 0;
    for (int c = 0; c < kCells; ++c) {
        const int r = c >> 3, x = c & 7, ry = (r & 7) + 9 * (r >> 3);
        const double n = double(now[c]) + (double(F.x[r][x]) - double(F.x[r][x + 1])) + (double(F.y[ry][x]) - double(F.y[ry + 1][x])) + (double(F.z[r][x]) - double(F.z[r + 8][x]));
        next[c] = float(n);
        rest += n - double(next[c]);
        if (next[c] < next[least]) least = c;
    }
    const double sum = double(next[least]) + rest;
    if (sum < 0 || double(float(sum)) != sum) return rest;
    next[least] = float(sum);
    return 0;
}


void Environment::Data::carry(float dt) {
    stats.substeps = 0;
    if (movers.empty()) return;
    float fastest = 0;
    for (int i : active) fastest = maxf(fastest, at(i).outflow);
    const int steps = std::max(1, std::min(substepLimit, int(std::ceil(fastest * dt / 0.7f))));
    const float sub = dt / float(steps), mix = minf(use.mixing * sub / (h * h), 0.12f);
    const float throttle = fastest * sub > 0.95f ? 0.95f / (fastest * sub) : 1.0f, k = sub * throttle / h;
    stats.substeps = steps;
    stats.throttled = minf(stats.throttled, throttle);
    for (int i : active) {
        Brick& b = at(i);
        const float s = b.outflow * sub * throttle;
        // the limited value may be up to 1 + smooth times that of the cell: the cell must not run dry
        b.smooth = s > 0.5f ? minf(1.0f, 1.0f / minf(s, 0.95f) - 1.0f) : 1.0f;
    }
    const int channelCount = int(channels.size());
    for (int s = 0; s < steps; ++s) {
        ensureChannels();
        each(active, [&](int index) { const Brick& b = at(index); energyFlow(b, pool.at(b.cur[kG])); }, 4);
        auto take = [&](Brick& b) {
            for (int f : {kE, kG}) b.nxt[f] = pool.takeRaw();
            for (int ch = 0; ch < channelCount; ++ch) if (b.channels >> ch & 1u) nxtOf(b, channelField(ch)) = pool.takeRaw();
        };
        const double V = cellVolume();
        rolling(take, [&](int index) {
            Brick& b = at(index);
            Faces c, w, F, FE;  // Courant numbers, slope weights, flux, flux of energy
            Local q;
            std::memset(q.f, 0, sizeof q.f);
            gatherFaces(*this, b, c);
            {
                float smooth[6], slow[6];
                for (int d = 0; d < 6; ++d) {
                    const int n = b.nb[kSideNb[d]];
                    smooth[d] = airAt(n) ? minf(b.smooth, at(n).smooth) : b.smooth;
                    slow[d] = airAt(n) && at(n).frozen ? 0.0f : 1.0f;
                }
                const F4 kk = splat(k), sm = splat(b.smooth);
                auto prepare = [&](float* cc, float* ww, F4 kh, F4 sh) { const F4 v = load(cc) * kh; store(cc, v); store(ww, slopeWeight(v, sh)); };
                const F4 kx0 = set(k * slow[0], k, k, k), sx0 = set(smooth[0], b.smooth, b.smooth, b.smooth);
                for (int r = 0; r < kRows; ++r) {
                    prepare(c.x[r], w.x[r], kx0, sx0);
                    prepare(c.x[r] + 4, w.x[r] + 4, kk, sm);
                    prepare(c.x[r] + 8, w.x[r] + 8, splat(k * slow[1]), splat(smooth[1]));
                }
                for (int z = 0; z < 8; ++z)
                    for (int y = 0; y < 9; ++y) {
                        const F4 kh = y == 0 ? splat(k * slow[2]) : (y == 8 ? splat(k * slow[3]) : kk), sh = y == 0 ? splat(smooth[2]) : (y == 8 ? splat(smooth[3]) : sm);
                        for (int x = 0; x < 8; x += 4) prepare(c.y[y + 9 * z] + x, w.y[y + 9 * z] + x, kh, sh);
                    }
                for (int z = 0; z < 9; ++z) {
                    const F4 kh = z == 0 ? splat(k * slow[4]) : (z == 8 ? splat(k * slow[5]) : kk), sh = z == 0 ? splat(smooth[4]) : (z == 8 ? splat(smooth[5]) : sm);
                    for (int y = 0; y < 8; ++y) for (int x = 0; x < 8; x += 4) prepare(c.z[y + 8 * z] + x, w.z[y + 8 * z] + x, kh, sh);
                }
            }
            Faces mx;
            bool walls = b.cur[kOpenX] >= 0;
            if (!walls) {
                for (int d = 0; d < 6; ++d) walls = walls || (airAt(b.nb[kSideNb[d]]) && at(b.nb[kSideNb[d]]).frozen);
                if (walls) {
                    float* to = &mx.x[0][0];
                    static_assert(sizeof mx == (kRows * 12 + 2 * 9 * 8 * 8) * sizeof(float));
                    for (size_t i = 0; i < sizeof mx / sizeof(float); i += 4) store(to + i, splat(mix));
                }
            } else {  // no mixing through walls
                const float *ox = pool.at(b.cur[kOpenX]), *oy = pool.at(b.cur[kOpenY]), *oz = pool.at(b.cur[kOpenZ]), *oh = pool.at(b.cur[kOpenHi]);
                const F4 m4 = splat(mix);
                auto share8 = [&](float* a, const float* o) { store(a, m4 * load(o)); store(a + 4, m4 * load(o + 4)); };
                for (int r = 0; r < kRows; ++r) { share8(mx.x[r], ox + 8 * r); mx.x[r][8] = mix * oh[r]; mx.x[r][9] = mx.x[r][10] = mx.x[r][11] = 0; }
                for (int z = 0; z < 8; ++z) {
                    for (int y = 0; y < 8; ++y) { share8(mx.y[y + 9 * z], oy + 8 * (y + 8 * z)); share8(mx.z[y + 8 * z], oz + 8 * (y + 8 * z)); }
                    share8(mx.y[8 + 9 * z], oh + 64 + 8 * z);
                    share8(mx.z[64 + z], oh + 128 + 8 * z);
                }
            }
            if (walls) for (int d = 0; d < 6; ++d) if (airAt(b.nb[kSideNb[d]]) && at(b.nb[kSideNb[d]]).frozen) for (int i = 0; i < 64; ++i) {
                if (d < 2) mx.x[i][8 * d] = 0;
                else if (d < 4) mx.y[9 * (i >> 3) + 8 * (d - 2)][i & 7] = 0;
                else mx.z[64 * (d - 4) + (i >> 3)][i & 7] = 0;
            }
            auto fluxes = [&](bool simple, auto&& keep) {
                const F4 m0 = splat(mix);
                for (int z = 0; z < 8; ++z)
                    for (int y = 0; y < 8; ++y) {
                        const int r = y + 8 * z;
                        const float* p = q.f + spot(0, y, z);
                        for (int x = 0; x < 12; x += 4)
                            keep(F.x[r] + x, FE.x[r] + x, simple ? flux1(loadu(p + x - 1), load(p + x), load(c.x[r] + x), walls ? load(mx.x[r] + x) : m0) : flux(loadu(p + x - 2), loadu(p + x - 1), load(p + x), loadu(p + x + 1), load(c.x[r] + x), load(w.x[r] + x), walls ? load(mx.x[r] + x) : m0));
                    }
                for (int z = 0; z < 8; ++z)
                    for (int y = 0; y < 9; ++y) {
                        const int r = y + 9 * z;
                        const float* p = q.f + spot(0, y, z);
                        for (int x = 0; x < 8; x += 4)
                            keep(F.y[r] + x, FE.y[r] + x, simple ? flux1(load(p + x - kLx), load(p + x), load(c.y[r] + x), walls ? load(mx.y[r] + x) : m0) : flux(load(p + x - 2 * kLx), load(p + x - kLx), load(p + x), load(p + x + kLx), load(c.y[r] + x), load(w.y[r] + x), walls ? load(mx.y[r] + x) : m0));
                    }
                constexpr int sz = kLx * kLy;
                for (int z = 0; z < 9; ++z)
                    for (int y = 0; y < 8; ++y) {
                        const int r = y + 8 * z;
                        const float* p = q.f + spot(0, y, z);
                        for (int x = 0; x < 8; x += 4)
                            keep(F.z[r] + x, FE.z[r] + x, simple ? flux1(load(p + x - sz), load(p + x), load(c.z[r] + x), walls ? load(mx.z[r] + x) : m0) : flux(load(p + x - 2 * sz), load(p + x - sz), load(p + x), load(p + x + sz), load(c.z[r] + x), load(w.z[r] + x), walls ? load(mx.z[r] + x) : m0));
                    }
            };
            auto lost = [&](const Faces& f) {  // through missing neighbours
                double sum = 0;
                if (!airAt(b.nb[12])) for (int r = 0; r < kRows; ++r) sum -= double(f.x[r][0]);
                if (!airAt(b.nb[14])) for (int r = 0; r < kRows; ++r) sum += double(f.x[r][8]);
                for (int j = 0; j < 8; ++j) for (int i = 0; i < 8; ++i) {
                    if (!airAt(b.nb[10])) sum -= double(f.y[9 * j][i]);
                    if (!airAt(b.nb[16])) sum += double(f.y[8 + 9 * j][i]);
                    if (!airAt(b.nb[4])) sum -= double(f.z[j][i]);
                    if (!airAt(b.nb[22])) sum += double(f.z[64 + j][i]);
                }
                return sum;
            };
            bool open = false;
            for (int d = 0; d < 6; ++d) open = open || !airAt(b.nb[kSideNb[d]]);
            bool first = true;
            uint32_t present = 0, strong = 0;
            for (int ch = 0; ch < channelCount; ++ch) {
                if (!(b.channels >> ch & 1u)) continue;
                gather(*this, b, channelField(ch), q.f);
                const F4 e = splat(-float(kT0) * channels[size_t(ch)].a);
                const bool simple = minorMask >> ch & 1u;
                if (first) fluxes(simple, [&](float* f, float* fe, F4 v) { const F4 n = toQuanta(v); store(f, n); store(fe, n * e); });
                else fluxes(simple, [&](float* f, float* fe, F4 v) { const F4 n = toQuanta(v); store(f, n); store(fe, load(fe) + n * e); });
                first = false;
                const float* now = pool.at(b.cur[channelField(ch)]);
                float* next = pool.at(nxtOf(b, channelField(ch)));
                F4 most = zero(), sums = zero();
                for (int z = 0; z < 8; ++z)
                    for (int y = 0; y < 8; ++y) {
                        const int r = y + 8 * z, ry = y + 9 * z;
                        for (int x = 0; x < 8; x += 4) {
                            const F4 dx = load(F.x[r] + x) - loadu(F.x[r] + x + 1), dy = load(F.y[ry] + x) - load(F.y[ry + 1] + x), dz = load(F.z[r] + x) - load(F.z[r + 8] + x);
                            const F4 dF = dx + dy + dz, n = load(now + 8 * r + x) + dF;
                            most = max(most, abs(n));
                            sums = max(sums, max(max(abs(dx), abs(dy)), max(abs(dx + dy), abs(dF))));
                            store(next + 8 * r + x, n);
                        }
                    }
                const float m = hmax(most);
                if (maxf(m, hmax(sums)) > 500) b.out[ch] += keepQuanta(F, now, next);
                b.top[ch] = m;
                if (m > 0) present |= 1u << ch;
                if (m > 16 * kQuantum) strong |= 1u << ch;
                if (open) b.out[ch] += lost(F);
            }
            b.present = present;
            b.strong = strong;
            gather(*this, b, kG, q.f);
            fluxes(false, [&](float*, float* fe, F4 v) { store(fe, v + load(fe)); });
            const float* now = pool.at(b.cur[kE]);
            float* next = pool.at(b.nxt[kE]);
            for (int z = 0; z < 8; ++z)
                for (int y = 0; y < 8; ++y) {
                    const int r = y + 8 * z, ry = y + 9 * z;
                    for (int x = 0; x < 8; x += 4) {
                        const F4 dF = (load(FE.x[r] + x) - loadu(FE.x[r] + x + 1)) + (load(FE.y[ry] + x) - load(FE.y[ry + 1] + x)) + (load(FE.z[r] + x) - load(FE.z[r + 8] + x));
                        store(next + 8 * r + x, load(now + 8 * r + x) + dF);
                    }
                }
            if (open) b.outE += lost(FE);
            derive(b, ~uint64_t(0), true);
        }, [&](Brick& b) {
            renew(b, kE);
            renew(b, kG);
            for (int ch = 0; ch < channelCount; ++ch) if (b.channels >> ch & 1u) renew(b, channelField(ch));
        });
        for (int i : active) {
            Brick& b = at(i);
            for (int ch = 0; ch < channelCount; ++ch) if (b.out[ch] != 0) { ventedMoles[size_t(channels[size_t(ch)].substance)] += b.out[ch]; b.out[ch] = 0; }
            ventedEnergy += b.outE * V;
            b.outE = 0;
        }
    }
    if (movers.size() < active.size()) each(active, [&](int i) { if (at(i).frozen) derive(at(i), ~uint64_t(0), false); }, 4);  // their pages were borrowed
}

// ---------------------------------------------------------------- pressure

namespace {

alignas(16) const float kNothing[8] = {};

// Links of the coarse grids: open area over distance. Beyond the border (bit d of the mask) the
// pressure is zero half a fine cell away, whatever the level.
template <class Link> void coarsen(CoarseLinks& to, int border, Link&& link) {
    for (int d = 0; d < 6; ++d) {
        const int axis = d >> 1;
        auto coarse = [&](int size, int cx, int cy, int cz) {
            const int lo[3] = {cx * size, cy * size, cz * size};
            const bool out = (d & 1) ? lo[axis] + size == 8 : lo[axis] == 0;
            float sum = 0;
            for (int i = 0; i < size; ++i)
                for (int j = 0; j < size; ++j) {
                    int p[3] = {lo[0], lo[1], lo[2]};
                    p[axis] += (d & 1) ? size - 1 : 0;
                    p[(axis + 1) % 3] += i;
                    p[(axis + 2) % 3] += j;
                    sum += link(cellOf(p[0], p[1], p[2]), d);
                }
            return sum / ((border >> d & 1) && out ? 0.5f * float(size) + 0.5f : float(size));
        };
        for (int c = 0; c < 64; ++c) to.c1[d][c >> 2][c & 3] = coarse(2, c & 3, (c >> 2) & 3, c >> 4);
        for (int c = 0; c < 8; ++c) to.c2[d][c] = coarse(4, c & 1, (c >> 1) & 1, c >> 2);
        to.c3[d] = coarse(8, 0, 0, 0);
    }
}
// Bricks without walls differ only in where the air ends: one table for all.
const CoarseLinks& openLinks(int border) {
    struct Table { CoarseLinks of[64]; Table() { for (int m = 0; m < 64; ++m) coarsen(of[m], m, [](int, int) { return 1.0f; }); } };
    static const Table table;
    return table.of[border];
}
constexpr float kEnough = 0.02f;  // share of the imbalance at which another cycle is not worth it

// Unknown P, the overpressure at the end of the step:
//   (sum of links + s) P - sum of links * P(neighbour) = s * PE - h rho / dt * (outflow through the faces)
// with s = h^2 rho / (dt^2 gamma p): how compressible the cell is.
template <bool Walls> void sweep(Pressure& me, const Around& a, const FineLinks* w, int color) {
    const int o = 1 - color;
    for (int z = 0; z < 8; ++z)
        for (int y = 0; y < 8; ++y) {
            const int r = y + 8 * z, shift = color == 0 ? (y + z) & 1 : 1 - ((y + z) & 1);
            const float* c = me.p[o][r];
            const float* ym = y > 0 ? me.p[o][r - 1] : (a.side[2] ? a.side[2]->p[o][r + 7] : kNothing);
            const float* yp = y < 7 ? me.p[o][r + 1] : (a.side[3] ? a.side[3]->p[o][r - 7] : kNothing);
            const float* zm = z > 0 ? me.p[o][r - 8] : (a.side[4] ? a.side[4]->p[o][r + 56] : kNothing);
            const float* zp = z < 7 ? me.p[o][r + 8] : (a.side[5] ? a.side[5]->p[o][r - 56] : kNothing);
            F4 s;
            if (Walls) {
                s = loadu(c + shift) * load(w->a[0][color][r]) + loadu(c + shift + 1) * load(w->a[1][color][r]) + loadu(ym + 1) * load(w->a[2][color][r]) +
                    loadu(yp + 1) * load(w->a[3][color][r]) + loadu(zm + 1) * load(w->a[4][color][r]) + loadu(zp + 1) * load(w->a[5][color][r]);
            } else {
                s = (loadu(c + shift) + loadu(c + shift + 1)) + (loadu(ym + 1) + loadu(yp + 1)) + (loadu(zm + 1) + loadu(zp + 1));
            }
            storeu(me.p[color][r] + 1, (load(a.rhs + 256 * color + 4 * r) + s) * load(a.inv + 256 * color + 4 * r));
        }
}
void ghosts(Pressure& me, const Around& a, int color) {
    for (int r = 0; r < kRows; ++r) {
        me.p[color][r][0] = a.side[0] ? a.side[0]->p[color][r][4] : 0.0f;
        me.p[color][r][5] = a.side[1] ? a.side[1]->p[color][r][1] : 0.0f;
    }
}
void smooth(Pressure& me, const Around& a, const FineLinks* w, int times) {
    ghosts(me, a, 0);
    ghosts(me, a, 1);
    for (int t = 0; t < times; ++t)
        for (int c = 0; c < 2; ++c) { if (w) sweep<true>(me, a, w, c); else sweep<false>(me, a, w, c); }
}

// What is still wrong, summed over 2 x 2 x 2 cells.
template <bool Walls> double restrictTo1(Pressure& me, const Around& a, const FineLinks* w) {
    ghosts(me, a, 0);
    ghosts(me, a, 1);
    std::memset(me.r1, 0, sizeof me.r1);
    F4 norm = zero();
    for (int color = 0; color < 2; ++color) {
        const int o = 1 - color;
        for (int z = 0; z < 8; ++z)
            for (int y = 0; y < 8; ++y) {
                const int r = y + 8 * z, shift = color == 0 ? (y + z) & 1 : 1 - ((y + z) & 1);
                const float* c = me.p[o][r];
                const float* ym = y > 0 ? me.p[o][r - 1] : (a.side[2] ? a.side[2]->p[o][r + 7] : kNothing);
                const float* yp = y < 7 ? me.p[o][r + 1] : (a.side[3] ? a.side[3]->p[o][r - 7] : kNothing);
                const float* zm = z > 0 ? me.p[o][r - 8] : (a.side[4] ? a.side[4]->p[o][r + 56] : kNothing);
                const float* zp = z < 7 ? me.p[o][r + 8] : (a.side[5] ? a.side[5]->p[o][r - 56] : kNothing);
                F4 s;
                if (Walls) {
                    s = loadu(c + shift) * load(w->a[0][color][r]) + loadu(c + shift + 1) * load(w->a[1][color][r]) + loadu(ym + 1) * load(w->a[2][color][r]) +
                        loadu(yp + 1) * load(w->a[3][color][r]) + loadu(zm + 1) * load(w->a[4][color][r]) + loadu(zp + 1) * load(w->a[5][color][r]);
                } else {
                    s = (loadu(c + shift) + loadu(c + shift + 1)) + (loadu(ym + 1) + loadu(yp + 1)) + (loadu(zm + 1) + loadu(zp + 1));
                }
                const F4 inv = load(a.inv + 256 * color + 4 * r);
                const F4 e = maskz(inv > zero(), (load(a.rhs + 256 * color + 4 * r) + s) - loadu(me.p[color][r] + 1) / max(inv, splat(1e-9f)));
                norm += e * e;
                float* t = me.r1[(y >> 1) + 4 * (z >> 1)];
                store(t, load(t) + e);
            }
    }
    return hsum(norm);
}

void smooth1(Pressure& me, const Around& a, int times) {
    for (int r = 0; r < 16; ++r) {
        me.p1[r][0] = a.side[0] ? a.side[0]->p1[r][4] : 0.0f;
        me.p1[r][5] = a.side[1] ? a.side[1]->p1[r][1] : 0.0f;
    }
    const F4 odd = set(0, 1, 0, 1);
    for (int t = 0; t < times; ++t)
        for (int color = 0; color < 2; ++color)
            for (int z = 0; z < 4; ++z)
                for (int y = 0; y < 4; ++y) {
                    const int r = y + 4 * z;
                    const float* ym = y > 0 ? me.p1[r - 1] : (a.side[2] ? a.side[2]->p1[r + 3] : kNothing);
                    const float* yp = y < 3 ? me.p1[r + 1] : (a.side[3] ? a.side[3]->p1[r - 3] : kNothing);
                    const float* zm = z > 0 ? me.p1[r - 4] : (a.side[4] ? a.side[4]->p1[r + 12] : kNothing);
                    const float* zp = z < 3 ? me.p1[r + 4] : (a.side[5] ? a.side[5]->p1[r - 12] : kNothing);
                    const F4 s = loadu(me.p1[r]) * load(a.links->c1[0][r]) + loadu(me.p1[r] + 2) * load(a.links->c1[1][r]) + loadu(ym + 1) * load(a.links->c1[2][r]) +
                                 loadu(yp + 1) * load(a.links->c1[3][r]) + loadu(zm + 1) * load(a.links->c1[4][r]) + loadu(zp + 1) * load(a.links->c1[5][r]);
                    const F4 n = (load(me.r1[r]) + s) * load(me.inv1[r]);
                    const M4 mine = ((y + z + color) & 1) ? odd > zero() : odd == zero();
                    storeu(me.p1[r] + 1, select(mine, n, loadu(me.p1[r] + 1)));
                }
}
void restrictTo2(Pressure& me, const Around& a) {
    for (int r = 0; r < 16; ++r) {
        me.p1[r][0] = a.side[0] ? a.side[0]->p1[r][4] : 0.0f;
        me.p1[r][5] = a.side[1] ? a.side[1]->p1[r][1] : 0.0f;
    }
    for (float& v : me.r2) v = 0;
    for (int z = 0; z < 4; ++z)
        for (int y = 0; y < 4; ++y) {
            const int r = y + 4 * z;
            const float* ym = y > 0 ? me.p1[r - 1] : (a.side[2] ? a.side[2]->p1[r + 3] : kNothing);
            const float* yp = y < 3 ? me.p1[r + 1] : (a.side[3] ? a.side[3]->p1[r - 3] : kNothing);
            const float* zm = z > 0 ? me.p1[r - 4] : (a.side[4] ? a.side[4]->p1[r + 12] : kNothing);
            const float* zp = z < 3 ? me.p1[r + 4] : (a.side[5] ? a.side[5]->p1[r - 12] : kNothing);
            const F4 s = loadu(me.p1[r]) * load(a.links->c1[0][r]) + loadu(me.p1[r] + 2) * load(a.links->c1[1][r]) + loadu(ym + 1) * load(a.links->c1[2][r]) +
                         loadu(yp + 1) * load(a.links->c1[3][r]) + loadu(zm + 1) * load(a.links->c1[4][r]) + loadu(zp + 1) * load(a.links->c1[5][r]);
            const F4 inv = load(me.inv1[r]);
            alignas(16) float e[4];
            store(e, maskz(inv > zero(), (load(me.r1[r]) + s) - loadu(me.p1[r] + 1) / max(inv, splat(1e-9f))));
            float* t = me.r2 + 2 * ((y >> 1) + 2 * (z >> 1));
            t[0] += e[0] + e[1];
            t[1] += e[2] + e[3];
        }
}
inline float around2(const Pressure& me, const Around& a, int i) {
    const int x = i & 1, y = (i >> 1) & 1, z = i >> 2;
    float s = a.links->c2[0][i] * (x ? me.p2[i - 1] : (a.side[0] ? a.side[0]->p2[i + 1] : 0.0f));
    s += a.links->c2[1][i] * (!x ? me.p2[i + 1] : (a.side[1] ? a.side[1]->p2[i - 1] : 0.0f));
    s += a.links->c2[2][i] * (y ? me.p2[i - 2] : (a.side[2] ? a.side[2]->p2[i + 2] : 0.0f));
    s += a.links->c2[3][i] * (!y ? me.p2[i + 2] : (a.side[3] ? a.side[3]->p2[i - 2] : 0.0f));
    s += a.links->c2[4][i] * (z ? me.p2[i - 4] : (a.side[4] ? a.side[4]->p2[i + 4] : 0.0f));
    s += a.links->c2[5][i] * (!z ? me.p2[i + 4] : (a.side[5] ? a.side[5]->p2[i - 4] : 0.0f));
    return s;
}
constexpr int kOrder2[8] = {0, 3, 5, 6, 1, 2, 4, 7};  // even places, then odd ones
void smooth2(Pressure& me, const Around& a, int times) {
    for (int t = 0; t < times; ++t) for (int i : kOrder2) me.p2[i] = (me.r2[i] + around2(me, a, i)) * me.inv2[i];
}

}  // namespace

void Environment::Data::solvePressure(float dt) {
    if (linksDirty) makeLinks();
    if (movers.empty()) return;
    const float k = h * ambientRho / dt, s0 = h * h * ambientRho / (dt * dt * 1.4f * ambientP);
    arounds.resize(bricks.size());
    auto around = [&](int i) -> const Around& { return arounds[size_t(i)]; };
    std::vector<int>& all = active;
    std::vector<double>& norm = norms;
    norm.assign(bricks.size(), 0.0);
    for (int i : all) at(i).inv = pool.takeRaw();
    for (int i : all) {
        const Brick& b = at(i);
        Around& a = arounds[size_t(i)];
        for (int d = 0; d < 6; ++d) a.side[d] = airAt(b.nb[kSideNb[d]]) ? &pressure[size_t(b.nb[kSideNb[d]])] : nullptr;
        a.rhs = pool.at(b.cur[kPE]);
        a.inv = pool.at(b.inv);
        a.walls = b.links >= 0 ? &fineLinks[size_t(b.links)] : nullptr;
        a.links = a.walls ? &a.walls->coarse : &openLinks(b.border);
    }
    each(all, [&](int index) {
        Brick& b = at(index);
        Pressure& me = pressure[size_t(index)];
        const Around& ar = around(index);
        const CoarseLinks& co = *ar.links;
        double size = 0;
        Faces f;
        gatherFaces(*this, b, f);
        float* PE = pool.at(b.cur[kPE]);  // becomes the right side, sorted by colour
        alignas(16) float pe8[kCells];
        std::memcpy(pe8, PE, sizeof pe8);
        const F4 kk = splat(-k), p0 = splat(ambientP), low = splat(0.05f * ambientP), s0p = splat(s0 * ambientP), six = splat(6.0f), one = splat(1.0f);
        alignas(16) float s1[16][4] = {};
        for (int z = 0; z < 8; ++z)
            for (int y = 0; y < 8; ++y) {
                const int r = y + 8 * z, ry = y + 9 * z, p = (y + z) & 1;
                F4 rhs[2], s[2];
                for (int x = 0; x < 8; x += 4) {
                    const F4 div = (loadu(f.x[r] + x + 1) - load(f.x[r] + x)) + (load(f.y[ry + 1] + x) - load(f.y[ry] + x)) + (load(f.z[r + 8] + x) - load(f.z[r] + x));
                    const F4 pe = load(pe8 + 8 * r + x);
                    s[x >> 2] = s0p / max(p0 + pe, low);
                    rhs[x >> 2] = s[x >> 2] * pe + kk * div;
                }
                F4 re, ro, se, so;
                simd_ext::unzip(rhs[0], rhs[1], re, ro);
                simd_ext::unzip(s[0], s[1], se, so);
                if (p) { std::swap(re, ro); std::swap(se, so); }
                F4 ie, io;
                if (b.links >= 0) {
                    const FineLinks& w = fineLinks[size_t(b.links)];
                    F4 sum[2];
                    for (int c = 0; c < 2; ++c) sum[c] = load(w.a[0][c][r]) + load(w.a[1][c][r]) + load(w.a[2][c][r]) + load(w.a[3][c][r]) + load(w.a[4][c][r]) + load(w.a[5][c][r]);
                    const M4 me0 = sum[0] > zero(), me1 = sum[1] > zero();
                    ie = maskz(me0, one / (sum[0] + se)); io = maskz(me1, one / (sum[1] + so));
                    re = maskz(me0, re); ro = maskz(me1, ro);
                    se = maskz(me0, se); so = maskz(me1, so);
                } else { ie = one / (six + se); io = one / (six + so); }
                store(PE + 4 * r, re); store(PE + 256 + 4 * r, ro);
                size += hsum(re * re + ro * ro);
                store(ar.inv + 4 * r, ie); store(ar.inv + 256 + 4 * r, io);
                float* t = s1[(y >> 1) + 4 * (z >> 1)];
                store(t, load(t) + (se + so));
            }
        // the coarse levels: the same balance with the compressibility summed up
        float s2[8] = {}, s3 = 0;
        for (int r = 0; r < 16; ++r) {
            const F4 sum = load(co.c1[0][r]) + load(co.c1[1][r]) + load(co.c1[2][r]) + load(co.c1[3][r]) + load(co.c1[4][r]) + load(co.c1[5][r]);
            store(me.inv1[r], maskz(sum > zero(), one / max(sum + load(s1[r]), splat(1e-9f))));
            float* t = s2 + 2 * (((r & 3) >> 1) + 2 * (r >> 3));
            t[0] += s1[r][0] + s1[r][1];
            t[1] += s1[r][2] + s1[r][3];
        }
        for (int i = 0; i < 8; ++i) {
            const float sum = co.c2[0][i] + co.c2[1][i] + co.c2[2][i] + co.c2[3][i] + co.c2[4][i] + co.c2[5][i];
            me.inv2[i] = sum > 0 || s2[i] > 0 ? 1.0f / (sum + s2[i]) : 0.0f;
            s3 += s2[i];
        }
        const float sum = co.c3[0] + co.c3[1] + co.c3[2] + co.c3[3] + co.c3[4] + co.c3[5];
        me.inv3 = sum > 0 || s3 > 0 ? 1.0f / (sum + s3) : 0.0f;
        norm[size_t(index)] = size;
    }, 2);
    tops.assign(all.size() + 1, TopCell{});
    for (size_t k = 0; k < all.size(); ++k) {
        const Brick& b = at(all[k]);
        TopCell& t = tops[k];
        t.inv = pressure[size_t(all[k])].inv3;
        for (int d = 0; d < 6; ++d) { const int n = b.nb[kSideNb[d]]; t.nb[d] = int32_t(airAt(n) ? size_t(at(n).order) : all.size()); t.c[d] = around(all[k]).links->c3[d]; }
    }
    double whole = 0, left = 0;
    for (int i : all) whole += norm[size_t(i)];

    auto pre = [&](int i, int times) {
        const Around& a = around(i);
        smooth(pressure[size_t(i)], a, a.walls, times);
    };
    auto down = [&](int i) {
        Pressure& p = pressure[size_t(i)];
        const Around& a = around(i);
        norm[size_t(i)] = a.walls ? restrictTo1<true>(p, a, a.walls) : restrictTo1<false>(p, a, nullptr);
        std::memset(p.p1, 0, sizeof p.p1); std::memset(p.p2, 0, sizeof p.p2);
    };
    auto up = [&](int i) {
        Pressure& me = pressure[size_t(i)];
        const float* inv = pool.at(at(i).inv);
        for (int c = 0; c < 2; ++c)
            for (int r = 0; r < kRows; ++r) {
                const F4 e = maskz(load(inv + 256 * c + 4 * r) > zero(), loadu(me.p1[((r & 7) >> 1) + 4 * (r >> 4)] + 1));
                storeu(me.p[c][r] + 1, loadu(me.p[c][r] + 1) + e);
            }
    };
    for (int cycle = 0; cycle < cycles; ++cycle) {
        // Even bricks, then odd ones. What needs only finished neighbours is done in the same visit:
        // a brick that is in the cache is worth using.
        each(even, [&](int i) { pre(i, 1); });
        each(odd, [&](int i) { pre(i, 1); down(i); });
        each(even, down);
        left = 0;
        for (int i : all) left += norm[size_t(i)];
        if (cycle > 0 && left <= double(kEnough) * double(kEnough) * whole) break;
        for (const auto* list : {&even, &odd}) each(*list, [&](int i) { smooth1(pressure[size_t(i)], around(i), 2); }, 8);
        each(all, [&](int i) { restrictTo2(pressure[size_t(i)], around(i)); }, 8);
        for (const auto* list : {&even, &odd}) for (int i : *list) smooth2(pressure[size_t(i)], around(i), 2);
        for (int i : all) {
            Pressure& me = pressure[size_t(i)];
            const Around& a = around(i);
            float r = 0;
            for (int j = 0; j < 8; ++j) if (me.inv2[j] > 0) r += me.r2[j] + around2(me, a, j) - me.p2[j] / me.inv2[j];
            tops[size_t(at(i).order)].r = r;
        }
        // one number per brick: over-relaxed sweeps, more for a larger region
        const int sweeps = all.size() == 1 ? 1 : 6 + int(std::sqrt(double(all.size())));
        const float over = all.size() == 1 ? 1.0f : 1.4f;
        for (TopCell& t : tops) t.p = 0;
        for (int t = 0; t < sweeps; ++t)
            for (const auto* list : {&even, &odd})
                for (int i : *list) {
                    TopCell& me = tops[size_t(at(i).order)];
                    float sum = me.r;
                    for (int d = 0; d < 6; ++d) sum += me.c[d] * tops[size_t(me.nb[d])].p;
                    me.p += over * (sum * me.inv - me.p);
                }
        for (int i : all) { Pressure& me = pressure[size_t(i)]; const float v3 = tops[size_t(at(i).order)].p; for (float& v : me.p2) v += v3; }
        for (int i : all) { Pressure& me = pressure[size_t(i)]; for (float& v : me.p2) v += me.p3; }
        for (const auto* list : {&even, &odd}) for (int i : *list) smooth2(pressure[size_t(i)], around(i), 2);
        for (int i : all) {
            Pressure& me = pressure[size_t(i)];
            for (int r = 0; r < 16; ++r) {
                const float* t = me.p2 + 2 * (((r & 3) >> 1) + 2 * (r >> 3));
                storeu(me.p1[r] + 1, loadu(me.p1[r] + 1) + set(t[0], t[0], t[1], t[1]));
            }
        }
        for (const auto* list : {&even, &odd}) each(*list, [&](int i) { smooth1(pressure[size_t(i)], around(i), 2); }, 8);
        each(odd, up, 4);
        each(even, [&](int i) { up(i); pre(i, 2); });
        each(odd, [&](int i) { pre(i, 2); });
    }
    stats.residual = whole > 0 ? float(std::sqrt(left / whole)) : 0.0f;
    for (int i : all) pool.give(at(i).inv);

    const F4 g = splat(dt / (ambientRho * h));
    // A guard against nonsense, far above what the plan of a tick lets happen.
    const float fastest = 16 * float(substepLimit) * h / dt;
    const F4 top = splat(fastest);
    each(all, [&](int index) {
        Brick& b = at(index);
        alignas(16) float P[kCells], px[kRows] = {}, py[64] = {}, pz[64] = {};
        pressures(index, P);
        F4 most = zero();
        for (int i = 0; i < kCells; i += 4) most = max(most, load(P + i));
        b.peak = hmax(most);
        if (const int n = b.nb[12]; airAt(n)) for (int r = 0; r < kRows; ++r) px[r] = pressure[size_t(n)].p[(r + (r >> 3) + 1) & 1][r][4];
        if (const int n = b.nb[10]; airAt(n)) for (int i = 0; i < 64; ++i) py[i] = pressureAt(n, cellOf(i & 7, 7, i >> 3));
        if (const int n = b.nb[4]; airAt(n)) for (int i = 0; i < 64; ++i) pz[i] = pressureAt(n, 448 + i);
        float *u = pool.at(b.cur[kU]), *v = pool.at(b.cur[kV]), *w = pool.at(b.cur[kW]), *e = pool.at(b.cur[kEdge]);
        const bool walls = b.cur[kOpenX] >= 0;
        const float *ox = walls ? pool.at(b.cur[kOpenX]) : nullptr, *oy = walls ? pool.at(b.cur[kOpenY]) : nullptr, *oz = walls ? pool.at(b.cur[kOpenZ]) : nullptr;
        for (int z = 0; z < 8; ++z)
            for (int y = 0; y < 8; ++y) {
                const int i = 8 * (y + 8 * z);
                const float* down = y > 0 ? P + i - 8 : py + 8 * z;
                const float* back = z > 0 ? P + i - 64 : pz + i;
                for (int x = 0; x < 8; x += 4) {
                    const F4 c = load(P + i + x);
                    const F4 l = x == 0 ? set(px[i >> 3], P[i], P[i + 1], P[i + 2]) : loadu(P + i + x - 1);
                    F4 nu = load(u + i + x) - g * (c - l), nv = load(v + i + x) - g * (c - load(down + x)), nw = load(w + i + x) - g * (c - load(back + x));
                    if (walls) { nu = maskz(load(ox + i + x) > zero(), nu); nv = maskz(load(oy + i + x) > zero(), nv); nw = maskz(load(oz + i + x) > zero(), nw); }
                    store(u + i + x, min(max(nu, -top), top)); store(v + i + x, min(max(nv, -top), top)); store(w + i + x, min(max(nw, -top), top));
                }
            }
        const float gg = dt / (ambientRho * h);
        const float* oh = walls ? pool.at(b.cur[kOpenHi]) : nullptr;
        for (int j = 0; j < 8; ++j)
            for (int i = 0; i < 8; ++i) {
                const int n = i + 8 * j;
                if (!airAt(b.nb[14])) e[n] = walls && !(oh[n] > 0) ? 0 : clampf(e[n] + gg * P[7 + 8 * n], -fastest, fastest);
                if (!airAt(b.nb[16])) e[64 + n] = walls && !(oh[64 + n] > 0) ? 0 : clampf(e[64 + n] + gg * P[cellOf(i, 7, j)], -fastest, fastest);
                if (!airAt(b.nb[22])) e[128 + n] = walls && !(oh[128 + n] > 0) ? 0 : clampf(e[128 + n] + gg * P[cellOf(i, j, 7)], -fastest, fastest);
            }
    }, 2);
}

// Open shares of the faces near solids, and the coarse operators of the pressure solver.
void Environment::Data::makeLinks() {
    linksDirty = false;
    for (int index : active) {
        Brick& b = at(index);
        bool near = b.solid >= 0;
        for (int d = 0; d < 6 && !near; ++d) { const int n = b.nb[kSideNb[d]]; near = n >= 0 && at(n).solid >= 0; }
        bool shut = false;
        if (near) {
            for (int f = kOpenX; f <= kOpenHi; ++f) if (b.cur[f] < 0) b.cur[f] = pool.take(1);
            const Solid* me = b.solid >= 0 ? &solids[size_t(b.solid)] : nullptr;
            const Solid* side[6];
            for (int d = 0; d < 6; ++d) { const int n = b.nb[kSideNb[d]]; side[d] = n >= 0 && at(n).solid >= 0 ? &solids[size_t(at(n).solid)] : nullptr; }
            auto filled = [](const Solid* s, int c) { return s && s->mat[c] != 0; };
            float* hi = pool.at(b.cur[kOpenHi]);
            for (int axis = 0; axis < 3; ++axis) {
                const int step = axis == 0 ? 1 : (axis == 1 ? 8 : 64);
                float* o = pool.at(b.cur[kOpenX + axis]);
                for (int c = 0; c < kCells; ++c) {
                    const int place = (c / step) & 7;
                    const bool before = place > 0 ? filled(me, c - step) : filled(side[2 * axis], c + 7 * step);
                    int share = filled(me, c) || before ? 0 : 255;
                    if (share && me) share = me->face[axis][c];
                    const int j = axis == 0 ? c >> 3 : (axis == 1 ? (c & 7) + 8 * (c >> 6) : c & 63);
                    if (share && place == 0 && side[2 * axis]) share = std::min(share, int(side[2 * axis]->faceHi[axis][j]));
                    o[c] = float(share) * (1.0f / 255.0f);
                    if (share == 255) o[c] = 1;
                    shut = shut || share != 255;
                    if (place != 7) continue;
                    share = filled(me, c) || filled(side[2 * axis + 1], c - 7 * step) ? 0 : 255;
                    if (share && me) share = me->faceHi[axis][j];
                    if (share && side[2 * axis + 1]) share = std::min(share, int(side[2 * axis + 1]->face[axis][c - 7 * step]));
                    hi[64 * axis + j] = share == 255 ? 1.0f : float(share) * (1.0f / 255.0f);
                    shut = shut || share != 255;
                }
            }
        }
        b.sideOpen = 63;
        if (shut) {
            b.sideOpen = 0;
            for (int d = 0; d < 6; ++d)
                for (int j = 0; j < 64; ++j) {
                    const int a = d >> 1, c = a == 0 ? 8 * j : (a == 1 ? (j & 7) + 64 * (j >> 3) : j);
                    if ((d & 1 ? pool.at(b.cur[kOpenHi])[64 * a + j] : pool.at(b.cur[kOpenX + a])[c]) > 0) { b.sideOpen |= uint8_t(1u << d); break; }
                }
        }
        if (!shut) {
            for (int f = kOpenX; f <= kOpenHi; ++f) pool.give(b.cur[f]);
            if (b.links >= 0) { freeLinks.push_back(b.links); b.links = -1; }
        } else if (b.links < 0) {
            if (freeLinks.empty()) { freeLinks.push_back(int(fineLinks.size())); addOne(fineLinks); }
            b.links = freeLinks.back();
            freeLinks.pop_back();
        }
        const float* o[4];
        for (int f = 0; f < 4; ++f) o[f] = shut ? pool.at(b.cur[kOpenX + f]) : nullptr;
        auto link = [&](int c, int d) {  // open share of face d of a cell
            if (!shut) return 1.0f;
            const int axis = d >> 1, step = axis == 0 ? 1 : (axis == 1 ? 8 : 64), place = (c / step) & 7;
            if (!(d & 1)) return o[axis][c];
            if (place < 7) return o[axis][c + step];
            return o[3][64 * axis + (axis == 0 ? c >> 3 : (axis == 1 ? (c & 7) + 8 * (c >> 6) : c & 63))];
        };
        if (shut) {
            FineLinks& w = fineLinks[size_t(b.links)];
            for (int d = 0; d < 6; ++d)
                for (int c = 0; c < kCells; ++c) {
                    const int x = c & 7, y = (c >> 3) & 7, z = c >> 6, color = (x + y + z) & 1;
                    w.a[d][color][y + 8 * z][x >> 1] = link(c, d);
                }
        }
        b.border = 0;
        for (int d = 0; d < 6; ++d) if (!airAt(b.nb[kSideNb[d]])) b.border |= uint8_t(1u << d);
        if (shut) coarsen(fineLinks[size_t(b.links)].coarse, b.border, link);
    }
}

}  // namespace d3::phys::dim3
