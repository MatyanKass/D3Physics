// D3 Physics 3D, Liquid: what is water, and the pressure that keeps it from being squeezed.
//
// Unknown: q = p dt / (rho h) in the middle of every water cell. Conjugate gradients, preconditioned by one V-cycle over
// grids that halve in size. The coarse equations are sums of the fine ones (faces count about half: the way is twice as long; 0.55 was the quickest),
// so walls, bodies and the surface are in them without extra work. Bodies that can move add their own rows: a pressure
// q moves the body, the body moves the water.
#include <algorithm>
#include <cmath>
#include <cstring>

#include "liquid3d_impl.h"

namespace d3::phys::dim3 {

using namespace liq;

namespace {
constexpr int kRows = 64;
void countLayers(Level& l) {
    l.first.assign(size_t(l.sz) + 1, 0);
    for (const Row& r : l.rows) ++l.first[size_t(r.c / (l.sx * l.sy)) + 1];
    for (int k = 0; k < l.sz; ++k) l.first[size_t(k) + 1] += l.first[size_t(k)];
}
}  // namespace

// Rows with particles or deep cells, and two more on every side. Rows that fall out are wiped: everything that looks at
// its neighbours finds zeros there.
void Liquid::Data::findRows() {
    const int rows = sy * sz;
    rowWas.swap(rowOn);
    std::fill(rowOn.begin(), rowOn.end(), uint8_t(0));
    for (int k = 1; k < sz - 1; ++k)
        for (int j = 1; j < sy - 1; ++j) {
            const int r = j + sy * k, c = r * sx;
            if (!rowDeep[size_t(r)] && cellStart[size_t(c + sx)] == cellStart[size_t(c)]) continue;
            for (int n = std::max(1, k - 2); n <= std::min(sz - 2, k + 2); ++n)
                for (int m = std::max(1, j - 2); m <= std::min(sy - 2, j + 2); ++m) rowOn[size_t(m + sy * n)] = 1;
        }
    jobs->chunks(rows, 256, [&](int, int b, int e, int) {
        for (int r = b; r < e; ++r) {
            if (rowOn[size_t(r)] || !rowWas[size_t(r)]) continue;
            const size_t c = size_t(r) * size_t(sx), n = size_t(sx) * sizeof(float);
            for (auto* v : {&wet, &gap, &fill, &press, &vel[0], &vel[1], &vel[2], &drift[0], &drift[1], &drift[2]}) std::memset(v->data() + c, 0, n);
            for (auto& p : pair) std::memset(p.data() + 2 * c, 0, 2 * n);
        }
    }, "liquid pressure.findRows");
}

void Liquid::Data::classify() {
    const int sxy = sx * sy;
    const F4 half = splat(0.5f), one = splat(1.0f);
    // how full; `gap` holds the cells of free water for a moment
    eachRow([&](int c0, int) {
        const float *u = pair[0].data() + 2 * c0, *v = pair[1].data() + 2 * c0, *w = pair[2].data() + 2 * c0;
        const float *fu = &full[size_t(c0)], *ro = &room[size_t(c0)];
        const uint8_t* d = &dist[size_t(c0)];
        const F4 eighth = splat(1.0f / 48.0f), least = splat(0.05f);  // 6 faces, 8 particles
        for (int i = 0; i < sx; i += 4) {
            const F4 s = odds(loadu(u + 2 * i), loadu(u + 2 * i + 4)) + odds(loadu(u + 2 * i + 2), loadu(u + 2 * i + 6)) +
                         odds(loadu(v + 2 * i), loadu(v + 2 * i + 4)) + odds(loadu(v + 2 * (i + sx)), loadu(v + 2 * (i + sx) + 4)) +
                         odds(loadu(w + 2 * i), loadu(w + 2 * i + 4)) + odds(loadu(w + 2 * (i + sxy)), loadu(w + 2 * (i + sxy) + 4));
            const F4 g = loadu(fu + i);
            F4 f = maskz(g > least, s * eighth / max(g, least));
            if (std::max(std::max(d[i], d[i + 1]), std::max(d[i + 2], d[i + 3])) >= band) {
                float in[4];
                for (int q = 0; q < 4; ++q) in[q] = d[i + q] >= band ? 1.0f : 0.0f;
                f = select(loadu(in) > zero(), one, f);
            }
            storeu(&fill[size_t(c0 + i)], f);
            storeu(&gap[size_t(c0 + i)], maskz((loadu(ro + i) >= half) & (f >= half), one));
        }
    }, "liquid pressure.classify 1");
    fillBeside();
    // Cells more than half in a wall are water if free water stands at an open face of theirs.
    countRows.assign(size_t(sz), 0);
    eachRow([&](int c0, int k) {
        int first = sx, last = -1, n = 0;
        for (int c = c0; c < c0 + sx; c += 4) {
            const F4 ro = loadu(&room[size_t(c)]), g = loadu(&gap[size_t(c)]);
            F4 w = g;
            const M4 inWall = ro < half;
            if (any(inWall)) {
                F4 near = zero();
                for (int a = 0; a < 3; ++a) {
                    if (c - stride[a] >= 0) near = max(near, maskz(loadu(&open[a][size_t(c)]) > zero(), loadu(&gap[size_t(c - stride[a])])));
                    near = max(near, maskz(loadu(&open[a][size_t(c + stride[a])]) > zero(), loadu(&gap[size_t(c + stride[a])])));
                }
                if (rim.on) {  // what is beyond an open side is no cell of ours
                    alignas(16) float t[4];
                    store(t, near);
                    const bool beyond = k < kPad || k >= kPad + nz;
                    for (int q = 0; q < 4; ++q) if (beyond || c - c0 + q < kPad || c - c0 + q >= kPad + nx) t[q] = 0;
                    near = load(t);
                }
                near = maskz(inWall, near);
                w = max(w, near);
                storeu(&fill[size_t(c)], select(near > zero(), max(loadu(&fill[size_t(c)]), splat(0.75f)), loadu(&fill[size_t(c)])));
            }
            storeu(&wet[size_t(c)], w);
            storeu(&press[size_t(c)], maskz(w > zero(), loadu(&press[size_t(c)])));
            if (const int m = bits(w > zero())) {
                for (int q = 0; q < 4; ++q) if (m >> q & 1) { ++n; first = std::min(first, c - c0 + q); last = c - c0 + q; }
            }
        }
        rowWater[size_t(c0 / sx) * 2] = first;
        rowWater[size_t(c0 / sx) * 2 + 1] = last;
        countRows[size_t(k)] += n;
    }, "liquid pressure.classify 2");
    eachRow([&](int c0, int) {
        for (int c = c0; c < c0 + sx; c += 4) storeu(&gap[size_t(c)], maskz((loadu(&room[size_t(c)]) >= half) & (loadu(&wet[size_t(c)]) == zero()), one));
    }, "liquid pressure.classify 3");
    airBeside();
    int64_t total = 0;
    for (int32_t n : countRows) total += n;
    stats.waterCells = int(total);
}

// 1 / share of the way from the middle of water cells to the surface, towards the cells around; 0 where these are no air.
// How full a cell is grows with the height of the water above its middle along an S-shaped curve (the blur of the
// particles); the cubic straightens it to 1% of a cell. Without it the surface answers small waves 20% too softly.
D3_INLINE F4 Liquid::Data::stretch(F4 in, int c) const {
    const F4 out = loadu(&fill[size_t(c)]), half = splat(0.5f), one = splat(1.0f);
    const F4 t = clamp((in - half) / max(in - out, splat(1e-6f)), zero(), one);
    return loadu(&gap[size_t(c)]) / max(straight(t), splat(0.1f));
}

void Liquid::Data::buildLevels() {
    // the finest
    Level& l = level[0];
    for (Level& o : level)
        jobs->range(int(o.rows.size()), kRows, [&](int b, int e, int) {
            for (int r = b; r < e; ++r)
                for (auto* v : {&o.ax, &o.ay, &o.az, &o.diag, &o.inv, &o.q, &o.r, &o.t}) std::memset(v->data() + o.rows[size_t(r)].c, 0, size_t(o.rows[size_t(r)].n) * sizeof(float));
        }, "liquid pressure.buildLevels 1");
    l.rows.clear();
    for (int k = 1; k < sz - 1; ++k)
        for (int j = 1; j < sy - 1; ++j) {
            if (!rowOn[size_t(j + sy * k)]) continue;
            const int32_t first = rowWater[size_t(j + sy * k) * 2], last = rowWater[size_t(j + sy * k) * 2 + 1];
            if (last < first) continue;
            const int b = first & ~3;
            l.rows.push_back({at(b, j, k), ((last - b) | 3) + 1});
        }
    countLayers(l);
    std::vector<float>* lower[3] = {&l.ax, &l.ay, &l.az};
    jobs->chunks(int(l.rows.size()), kRows, [&](int, int b, int e, int) {
        for (int r = b; r < e; ++r)
            for (int c = l.rows[size_t(r)].c, end = c + l.rows[size_t(r)].n; c < end; c += 4) {
                const F4 w = loadu(&wet[size_t(c)]), in = loadu(&fill[size_t(c)]);
                F4 d = zero();
                M4 whole = w == splat(1.0f);
                for (int a = 0; a < 3; ++a) {
                    const int lo = c - stride[a], hi = c + stride[a];
                    const F4 ol = loadu(&open[a][size_t(c)]), oh = loadu(&open[a][size_t(hi)]);
                    const F4 joined = ol * loadu(&wet[size_t(lo)]) * w;
                    storeu(&(*lower[a])[size_t(c)], joined);
                    whole = whole & (joined == splat(1.0f)) & (oh * loadu(&wet[size_t(hi)]) == splat(1.0f));
                    d += joined + w * (oh * (loadu(&wet[size_t(hi)]) + stretch(in, hi)) + ol * stretch(in, lo));
                }
                l.plain[size_t(c >> 2)] = all(whole) ? 1 : 0;
                storeu(&l.diag[size_t(c)], d);
                storeu(&l.inv[size_t(c)], maskz(d > splat(1e-6f), splat(1.0f) / max(d, splat(1e-6f))));
            }
    }, "liquid pressure.buildLevels 2");
    // the coarser ones
    for (size_t n = 1; n < level.size(); ++n) {
        Level& f = level[n - 1];
        Level& o = level[n];
        const int fup = f.sx, fin = f.sx * f.sy;
        jobs->chunks((f.sz + 1) / 2, 2, [&](int, int k0, int k1, int) {
            const F4 share = splat(0.55f);
            for (int r = f.first[size_t(2 * k0)], re = f.first[size_t(std::min(2 * k1, f.sz))]; r < re; ++r) {
                const Row row = f.rows[size_t(r)];
                const int i0 = row.c % fup, j = (row.c / fup) % f.sy, k = row.c / fin;
                const int C0 = o.at((i0 >> 1) + 1, (j >> 1) + 1, (k >> 1) + 1);
                for (int m = 0; m < row.n; m += 4) {
                    const size_t c = size_t(row.c + m), C = size_t(C0 + (m >> 1));
                    // pairs of fine cells -> two coarse ones
                    auto give = [&](std::vector<float>& to, F4 v, bool first) {
                        alignas(16) float t[4];
                        store(t, v * share);
                        to[C] += first ? t[0] : t[0] + t[1];
                        to[C + 1] += first ? t[2] : t[2] + t[3];
                    };
                    const F4 ax = loadu(&f.ax[c]), ay = loadu(&f.ay[c]), az = loadu(&f.az[c]), d = loadu(&f.diag[c]);
                    if (!any(d > zero())) continue;
                    give(o.ax, ax, true);
                    if (!(j & 1)) give(o.ay, ay, false);
                    if (!(k & 1)) give(o.az, az, false);
                    const F4 in = ax + loadu(&f.ax[c + 1]) + ay + loadu(&f.ay[c + size_t(fup)]) + az + loadu(&f.az[c + size_t(fin)]);
                    const F4 rest = max(d - in, zero());
                    give(o.diag, maskz(rest > d * splat(1e-5f), rest) + maskz(d > zero(), splat(1e-20f)), false);
                }
            }
        }, "liquid pressure.buildLevels 3");
        o.rows.clear();
        const int up = o.sx, in = o.sx * o.sy;
        for (int k = 1; k < o.sz - 1; ++k)
            for (int j = 1; j < o.sy - 1; ++j) {
                int first = o.sx, last = -1;
                for (int i = 1; i < o.sx - 1; ++i) {
                    const size_t c = size_t(o.at(i, j, k));
                    if (o.diag[c] <= 0) continue;
                    if (first == o.sx) first = i;
                    last = i;
                    o.diag[c] += o.ax[c] + o.ax[c + 1] + o.ay[c] + o.ay[c + size_t(up)] + o.az[c] + o.az[c + size_t(in)];
                    o.inv[c] = o.diag[c] > 1e-6f ? 1.0f / o.diag[c] : 0.0f;
                }
                if (last >= first) { const int b = first & ~3; o.rows.push_back({o.at(b, j, k), ((last - b) | 3) + 1}); }
            }
        countLayers(o);
    }
}

namespace {

// (A x) of four cells
D3_INLINE F4 times(const Level& l, const float* x, int c, int up, int in) {
    const F4 X = loadu(x + c);
    if (l.plain[size_t(c >> 2)])  // the same sum without the ones
        return splat(6.0f) * X - (loadu(x + c - 1) + loadu(x + c + 1) + loadu(x + c - up) + loadu(x + c + up) + loadu(x + c - in) + loadu(x + c + in));
    return loadu(&l.diag[size_t(c)]) * X - (loadu(&l.ax[size_t(c)]) * loadu(x + c - 1) + loadu(&l.ax[size_t(c + 1)]) * loadu(x + c + 1) +
                                            loadu(&l.ay[size_t(c)]) * loadu(x + c - up) + loadu(&l.ay[size_t(c + up)]) * loadu(x + c + up) +
                                            loadu(&l.az[size_t(c)]) * loadu(x + c - in) + loadu(&l.az[size_t(c + in)]) * loadu(x + c + in));
}

}  // namespace

namespace {
D3_INLINE F4 inverse(const Level& l, int c) { return l.plain[size_t(c >> 2)] ? splat(1.0f / 6.0f) : loadu(&l.inv[size_t(c)]); }
}  // namespace

// Jacobi on l.q, in pairs of a short and a long stride (Chebyshev); back in the opposite order, which keeps the cycle
// symmetric as conjugate gradients need it.
void Liquid::Data::smooth(Level& l, const std::vector<float>& b, int sweeps, bool fromZero) {
    const int up = l.sx, in = l.sx * l.sy;
    const float strides[2] = {0.65f, 1.4f};
    F4 om = splat(strides[0]);
    int s = 0;
    if (fromZero) {
        jobs->range(int(l.rows.size()), kRows, [&](int r0, int r1, int) {
            for (int r = r0; r < r1; ++r)
                for (int c = l.rows[size_t(r)].c, e = c + l.rows[size_t(r)].n; c < e; c += 4)
                    storeu(&l.q[size_t(c)], om * inverse(l, c) * loadu(&b[size_t(c)]));
        }, "liquid pressure.smooth 1");
        s = 1;
    }
    for (; s < sweeps; ++s) {
        om = splat(strides[fromZero ? s & 1 : 1 - (s & 1)]);
        jobs->range(int(l.rows.size()), kRows, [&](int r0, int r1, int) {
            for (int r = r0; r < r1; ++r)
                for (int c = l.rows[size_t(r)].c, e = c + l.rows[size_t(r)].n; c < e; c += 4)
                    storeu(&l.t[size_t(c)], loadu(&l.q[size_t(c)]) + om * inverse(l, c) * (loadu(&b[size_t(c)]) - times(l, l.q.data(), c, up, in)));
        }, "liquid pressure.smooth 2");
        l.q.swap(l.t);
    }
}

// level[n].q from level[n].r (which it keeps)
void Liquid::Data::vcycle(size_t n) {
    Level& l = level[n];
    if (n + 1 == level.size()) { smooth(l, l.r, 24, true); return; }
    smooth(l, l.r, 2, true);
    Level& o = level[n + 1];
    const int up = l.sx, in = l.sx * l.sy;
    std::fill(o.r.begin(), o.r.end(), 0.0f);
    // rows are sorted by z: a coarse layer takes from two fine ones
    const std::vector<int32_t>& first = l.first;
    jobs->chunks((l.sz + 1) / 2, 2, [&](int, int k0, int k1, int) {
        for (int r = first[size_t(2 * k0)], re = first[size_t(std::min(2 * k1, l.sz))]; r < re; ++r) {
            const Row row = l.rows[size_t(r)];
            const int i0 = row.c % up, j = (row.c / up) % l.sy, k = row.c / in;
            float* to = &o.r[size_t(o.at((i0 >> 1) + 1, (j >> 1) + 1, (k >> 1) + 1))];
            for (int a = 0; a < row.n; a += 4) {
                alignas(16) float d[4];
                store(d, loadu(&l.r[size_t(row.c + a)]) - times(l, l.q.data(), row.c + a, up, in));
                to[a >> 1] += d[0] + d[1];
                to[(a >> 1) + 1] += d[2] + d[3];
            }
        }
    }, "liquid pressure.vcycle 1");
    vcycle(n + 1);
    jobs->range(int(l.rows.size()), kRows, [&](int r0, int r1, int) {
        for (int r = r0; r < r1; ++r) {
            const Row row = l.rows[size_t(r)];
            const int i0 = row.c % up, j = (row.c / up) % l.sy, k = row.c / in;
            const float* from = &o.q[size_t(o.at((i0 >> 1) + 1, (j >> 1) + 1, (k >> 1) + 1))];
            float* q = &l.q[size_t(row.c)];
            const float* inv = &l.inv[size_t(row.c)];
            for (int a = 0; a < row.n; ++a)
                if (inv[a] > 0) q[a] += from[a >> 1];
        }
    }, "liquid pressure.vcycle 2");
    smooth(l, l.r, 2, false);
}

void Liquid::Data::pushBodies(const std::vector<float>& q, std::vector<float>* out) {
    for (Swimmer& s : swimmers) {
        if (!s.moves && out) continue;
        double f[3] = {}, t[3] = {};
        for (int a = s.cell0; a < s.cell1; ++a) {
            const Touch& o = touches[size_t(a)];
            const double p = double(q[size_t(o.c)]);
            f[0] += p * double(o.f.x); f[1] += p * double(o.f.y); f[2] += p * double(o.f.z);
            t[0] += p * double(o.t.x); t[1] += p * double(o.t.y); t[2] += p * double(o.t.z);
        }
        const Vec3 F = Vec3{float(f[0]), float(f[1]), float(f[2])} * impulseUnit, T = Vec3{float(t[0]), float(t[1]), float(t[2])} * impulseUnit;
        Vec3 dv = F * s.invMass, dw = mul(s.invI, T);
        if (s.loaded) {
            const float y[6] = {F.x, F.y, F.z, T.x, T.y, T.z};
            float r[6];
            for (int a = 0; a < 6; ++a) { r[a] = 0; for (int b = 0; b < 6; ++b) r[a] += s.K[a][b] * y[b]; }
            dv = {r[0], r[1], r[2]}; dw = {r[3], r[4], r[5]};
        }
        if (!out) { s.gain = F; s.gainTurn = T; s.dv = dv; s.dw = dw; continue; }
        for (int a = s.cell0; a < s.cell1; ++a) {
            const Touch& o = touches[size_t(a)];
            (*out)[size_t(o.c)] += dot(o.f, dv) + dot(o.t, dw);
        }
    }
}

void Liquid::Data::applyA(const std::vector<float>& x, std::vector<float>& out) {
    const Level& l = level[0];
    jobs->range(int(l.rows.size()), kRows, [&](int r0, int r1, int) {
        for (int r = r0; r < r1; ++r)
            for (int c = l.rows[size_t(r)].c, e = c + l.rows[size_t(r)].n; c < e; c += 4) storeu(&out[size_t(c)], times(l, x.data(), c, sx, sx * sy));
    }, "liquid pressure.applyA");
    pushBodies(x, &out);
}

double Liquid::Data::dotRows(const std::vector<float>& a, const std::vector<float>& b) {
    const Level& l = level[0];
    const int n = int(l.rows.size());
    sums.assign(size_t((n + kRows - 1) / kRows), 0.0);
    jobs->chunks(n, kRows, [&](int chunk, int r0, int r1, int) {
        double sum = 0;
        for (int r = r0; r < r1; ++r) {
            F4 s = zero();
            for (int c = l.rows[size_t(r)].c, e = c + l.rows[size_t(r)].n; c < e; c += 4) s += loadu(&a[size_t(c)]) * loadu(&b[size_t(c)]);
            sum += double(hsum(s));
        }
        sums[size_t(chunk)] = sum;
    }, "liquid pressure.dotRows");
    double all = 0;
    for (double s : sums) all += s;
    return all;
}

float Liquid::Data::maxRows(const std::vector<float>& a) {
    const Level& l = level[0];
    const int n = int(l.rows.size());
    sums.assign(size_t((n + kRows - 1) / kRows), 0.0);
    jobs->chunks(n, kRows, [&](int chunk, int r0, int r1, int) {
        F4 s = zero();
        for (int r = r0; r < r1; ++r)
            for (int c = l.rows[size_t(r)].c, e = c + l.rows[size_t(r)].n; c < e; c += 4) s = max(s, abs(loadu(&a[size_t(c)])));
        sums[size_t(chunk)] = double(hmax(s));
    }, "liquid pressure.maxRows");
    double all = 0;
    for (double s : sums) all = std::max(all, s);
    return float(all);
}

void Liquid::Data::solve(const LiquidParams& p, float dt) {
    Level& l = level[0];
    const int n = int(l.rows.size());
    impulseUnit = p.density * h * h * h;
    // what flows out of every cell; where particles crowd, more shall flow out
    std::vector<float>& b = l.r;  // the residual lives where the cycle reads it
    const float g = p.gravity * dt, slow = maxf(dt, 1.0f / 240), spread = p.spread * h / slow, most = 0.25f * h / slow;
    const F4 half1 = splat(0.9f), one = splat(1.0f);
    jobs->range(n, kRows, [&](int r0, int r1, int) {
        for (int r = r0; r < r1; ++r)
            for (int c = l.rows[size_t(r)].c, e = c + l.rows[size_t(r)].n; c < e; c += 4) {
                const M4 on = loadu(&l.inv[size_t(c)]) > zero();
                storeu(&press[size_t(c)], maskz(on, loadu(&press[size_t(c)])));
                F4 out = zero();
                for (int a = 0; a < 3; ++a) {
                    const size_t up = size_t(c + stride[a]);
                    out += loadu(&open[a][up]) * loadu(&vel[a][up]) - loadu(&open[a][size_t(c)]) * loadu(&vel[a][size_t(c)]);
                }
                const F4 over = loadu(&fill[size_t(c)]) - one;
                M4 crowd = (loadu(&room[size_t(c)]) > half1) & ((over > zero()) | (over < zero()));
                // thin walls: a cell cut by a plate must give off what crowds in it too, or water ratchets into corners and
                // stays there, many times denser than water is, and is missing from the surface
                if (sweeps) crowd = crowd | ((loadu(&room[size_t(c)]) > splat(0.2f)) & (over > splat(0.5f)));
                if (any(crowd)) {
                    const int far = reach4(bytes4(&dist[size_t(c)]), 0, band - 1);  // the grid's own water is never crowded
                    if (far != 15) {
                        // too little water: only where it is on all sides, a gap between particles there shall close
                        F4 air = zero();
                        for (int a = 0; a < 3; ++a) air += loadu(&gap[size_t(c - stride[a])]) + loadu(&gap[size_t(c + stride[a])]);
                        crowd = crowd & ((over > zero()) | (air <= zero()));
                        if (far) crowd = crowd & (set(float(far & 1), float(far >> 1 & 1), float(far >> 2 & 1), float(far >> 3 & 1)) <= zero());
                        out -= maskz(crowd, clamp(over * splat(spread), splat(-most), splat(most)));
                    }
                }
                storeu(&b[size_t(c)], maskz(on, zero() - out));
            }
    }, "liquid pressure.solve 1");
    // pay back what the account owes: the deep water swells or shrinks as a whole, at most a tenth per second
    if (ledger != 0 && stats.waterCells > 0) {
        const float want = float(double(ledger) / (8.0 * double(stats.waterCells)));
        const float rate = clampf(want * 0.2f, -0.1f * dt, 0.1f * dt) * h / dt;
        jobs->range(n, kRows, [&](int r0, int r1, int) {
            for (int r = r0; r < r1; ++r)
                for (int c = l.rows[size_t(r)].c, e = c + l.rows[size_t(r)].n; c < e; ++c)
                    if (deep[size_t(c)]) b[size_t(c)] += rate;
        }, "liquid pressure.solve 2");
    }
    for (Swimmer& s : swimmers)
        for (int a = s.cell0; a < s.cell1; ++a) {
            const Touch& o = touches[size_t(a)];
            b[size_t(o.c)] -= dot(o.f, s.v) + dot(o.t, s.w);
        }
    std::vector<float>& q = press;
    applyA(q, adir);
    jobs->range(n, kRows, [&](int r0, int r1, int) {
        for (int r = r0; r < r1; ++r)
            for (int c = l.rows[size_t(r)].c, e = c + l.rows[size_t(r)].n; c < e; c += 4) storeu(&b[size_t(c)], loadu(&b[size_t(c)]) - loadu(&adir[size_t(c)]));
    }, "liquid pressure.solve 3");
    double rz = 0;
    int it = 0;
    const float enough = p.tolerance * g;
    float worst = maxRows(b);
    for (; it < p.iterations && worst > enough; ++it) {
        vcycle(0);
        const std::vector<float>& z = l.q;
        const double next = dotRows(b, z);
        const float beta = it == 0 || rz == 0 ? 0.0f : float(next / rz);
        rz = next;
        jobs->range(n, kRows, [&](int r0, int r1, int) {
            for (int r = r0; r < r1; ++r)
                for (int c = l.rows[size_t(r)].c, e = c + l.rows[size_t(r)].n; c < e; c += 4)
                    storeu(&dir[size_t(c)], it == 0 ? loadu(&z[size_t(c)]) : loadu(&z[size_t(c)]) + splat(beta) * loadu(&dir[size_t(c)]));
        }, "liquid pressure.solve 4");
        applyA(dir, adir);
        const double pap = dotRows(dir, adir);
        if (!(pap > 1e-30)) break;
        const F4 alpha = splat(float(rz / pap));
        jobs->range(n, kRows, [&](int r0, int r1, int) {
            for (int r = r0; r < r1; ++r)
                for (int c = l.rows[size_t(r)].c, e = c + l.rows[size_t(r)].n; c < e; c += 4) {
                    storeu(&q[size_t(c)], loadu(&q[size_t(c)]) + alpha * loadu(&dir[size_t(c)]));
                    storeu(&b[size_t(c)], loadu(&b[size_t(c)]) - alpha * loadu(&adir[size_t(c)]));
                }
        }, "liquid pressure.solve 5");
        worst = maxRows(b);
    }
    stats.iterations += it;
    stats.residual = worst;
    pushBodies(q, nullptr);
    // the new velocities
    eachRow([&](int c0, int) {
        for (int c = c0; c < c0 + sx; c += 4) {
            const F4 w = loadu(&wet[size_t(c)]), Q = loadu(&q[size_t(c)]), in = loadu(&fill[size_t(c)]);
            for (int a = 0; a < 3; ++a) {
                const int o = c - stride[a];
                const F4 w1 = loadu(&wet[size_t(o)]);
                const M4 on = (loadu(&open[a][size_t(c)]) > zero()) & (w + w1 > zero());
                if (!any(on)) continue;
                const F4 Q1 = loadu(&q[size_t(o)]), in1 = loadu(&fill[size_t(o)]);
                if (all(w * w1 == splat(1.0f)) && all(on)) { storeu(&vel[a][size_t(c)], loadu(&vel[a][size_t(c)]) - (Q - Q1)); continue; }
                // water on both sides: the difference; on one: as if q were 0 at the surface
                const F4 d = w * w1 * (Q - Q1) + w * Q * stretch(in, o) - w1 * Q1 * stretch(in1, c);
                storeu(&vel[a][size_t(c)], loadu(&vel[a][size_t(c)]) - maskz(on, d));
            }
        }
    }, "liquid pressure.solve 6");
}

// Half of what a particle at the surface reads lies in the air above, where no pressure acts. These faces take the push of
// their neighbours below; without it the skin of a wave lags behind the wave. What flies alone has no such neighbours.
void Liquid::Data::pushAbove() {
    const int sxy = sx * sy;
    const int around[6] = {-1, 1, -sx, sx, -sxy, sxy};
    eachRow([&](int c0, int k) {
        if (k < 2 || k > sz - 3) return;
        for (int a = 0; a < 3; ++a) {
            const float *p = pair[a].data(), *w = open[a].data();
            float* v = vel[a].data();
            const int s = stride[a];
            const int row = c0 / sx - sy * k;
            for (int i = 0; i < sx; i += 4) {
                const int c = c0 + i;
                const M4 bare = (odds(loadu(p + 2 * c), loadu(p + 2 * c + 4)) > zero()) & (loadu(&wet[size_t(c)]) + loadu(&wet[size_t(c - s)]) == zero()) & (loadu(w + c) > zero());
                const int m = bits(bare);
                if (!m) continue;
                for (int q = 0; q < 4; ++q) {
                    if (!(m >> q & 1)) continue;
                    float sum = 0, n = 0;
                    for (int o : around) {
                        const int f = c + q + o;
                        if (w[f] <= 0 || p[2 * f + 1] <= 0 || wet[size_t(f)] + wet[size_t(f - s)] == 0) continue;
                        sum += v[f] - p[2 * f] - (fallOf.on ? fallAt(a, i + q + (o == 1) - (o == -1), row + (o == sx) - (o == -sx), k + (o == sxy) - (o == -sxy)) : fallOf.base[a]);
                        n += 1;
                    }
                    if (n > 0) v[c + q] += sum / n;
                }
            }
        }
    }, "liquid pressure.pushAbove");
}

// pair: (old velocity, weight) -> (new velocity, change). Closed faces take what their open neighbours do: water slides
// along walls.
void Liquid::Data::toPairs() {
    eachRow([&](int c0, int k) {
        const int j = (c0 / sx) % sy;
        for (int a = 0; a < 3; ++a) {
            float* p = pair[a].data() + 2 * c0;
            const float* w = open[a].data() + c0;
            const float* v = vel[a].data() + c0;
            for (int i = 0; i < sx; i += 4) {
                const F4 l = loadu(p + 2 * i), r = loadu(p + 2 * i + 4);
                const F4 old = evens(l, r), weight = odds(l, r), nv = loadu(v + i);
                const M4 there = weight > zero();
                const int closed = bits(there & (loadu(w + i) <= zero()));
                F4 now4 = nv;
                if (closed) {
                    alignas(16) float t[4];
                    store(t, nv);
                    for (int q = 0; q < 4; ++q) {
                        if (!(closed >> q & 1)) continue;
                        if (const int by = plates.empty() ? 0 : shut[a][size_t(c0 + i + q)]) {   // it moves as the wall does
                            const Swimmer& s = swimmers[size_t(plates[size_t(by - 1)].swimmer)];
                            Vec3 at0{float(i + q) + 0.5f, float(j) + 0.5f, float(k) + 0.5f};
                            setAt(at0, a, get(at0, a) - 0.5f);
                            t[q] = get(s.v + s.dv + cross(s.w + s.dw, (at0 - s.x) * h), a);
                        } else t[q] = alongWall(a, i + q, j, k, p[2 * (i + q)]);
                    }
                    now4 = load(t);
                                    }
                const F4 change = maskz(there, now4 - old);
                storeu(p + 2 * i, ziplo(now4, change));
                storeu(p + 2 * i + 4, ziphi(now4, change));
            }
        }
    }, "liquid pressure.toPairs 1");
    // the closed faces join the flow only now: above, everybody must find the same
    eachRow([&](int c0, int) {
        for (int a = 0; a < 3; ++a)
            for (int c = c0; c < c0 + sx; c += 4)
                if (any(loadu(&open[a][size_t(c)]) <= zero())) storeu(&vel[a][size_t(c)], evens(loadu(&pair[a][size_t(2 * c)]), loadu(&pair[a][size_t(2 * c) + 4])));
    }, "liquid pressure.toPairs 2");
}

float Liquid::Data::alongWall(int a, int i, int j, int k, float old) const {
    const int along = a == 0 ? i : (a == 1 ? j : k), size = a == 0 ? nx : (a == 1 ? ny : nz);
    if (along <= kPad || along >= kPad + size) return 0;  // the box itself
    const float *w = open[a].data(), *v = vel[a].data();
    const int c = at(i, j, k), sxy = sx * sy;
    float s = 0, n = 0;
    for (int o : {c - 1, c + 1, c - sx, c + sx, c - sxy, c + sxy})
        if (o >= 0 && o < int(cells()) && w[o] > 0 && v[o] != 0) { s += w[o] * v[o]; n += w[o]; }
    if (n == 0)  // in a corner
        for (int z = -sxy; z <= sxy; z += sxy)
            for (int y = -sx; y <= sx; y += sx)
                for (int o = c + z + y - 1; o <= c + z + y + 1; ++o)
                    if (o >= 0 && o < int(cells()) && w[o] > 0 && v[o] != 0) { s += w[o] * v[o]; n += w[o]; }
    return n > 0 ? s / n : old;
}

}  // namespace d3::phys::dim3
