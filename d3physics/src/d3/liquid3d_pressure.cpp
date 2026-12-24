// D3 Physics 3D, Liquid: what is water, and the pressure that keeps it from being squeezed.
//
// Unknown: q = p dt / (rho h) in the middle of every water cell. Conjugate gradients, preconditioned by one V-cycle over
// grids that halve in size. The coarse equations are sums of the fine ones (faces count half: the way is twice as long),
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

void Liquid::Data::classify(const LiquidParams&) {
    const int sxy = sx * sy;
    const float eighth = 1.0f / 48.0f;  // 6 faces, 8 particles
    // how full
    jobs->chunks(sz - 2, 4, [&](int, int b, int e, int) {
        for (int k = b + 1; k < e + 1; ++k)
            for (int j = 1; j < sy - 1; ++j) {
                const int c0 = at(0, j, k);
                const float *u = pair[0].data() + 2 * c0, *v = pair[1].data() + 2 * c0, *w = pair[2].data() + 2 * c0;
                float* f = &fill[size_t(c0)];
                const float* fu = &full[size_t(c0)];
                for (int i = 0; i < sx; i += 4) {
                    const F4 s = odds(loadu(u + 2 * i), loadu(u + 2 * i + 4)) + odds(loadu(u + 2 * i + 2), loadu(u + 2 * i + 6)) +
                                 odds(loadu(v + 2 * i), loadu(v + 2 * i + 4)) + odds(loadu(v + 2 * (i + sx)), loadu(v + 2 * (i + sx) + 4)) +
                                 odds(loadu(w + 2 * i), loadu(w + 2 * i + 4)) + odds(loadu(w + 2 * (i + sxy)), loadu(w + 2 * (i + sxy) + 4));
                    const F4 g = loadu(fu + i);
                    storeu(f + i, maskz(g > splat(0.05f), s * splat(eighth) / max(g, splat(0.05f))));
                }
            }
    });
    std::fill(kind.begin(), kind.end(), uint8_t(2));
    jobs->chunks(sz - 2, 4, [&](int, int b, int e, int) {
        for (int k = b + 1; k < e + 1; ++k)
            for (int j = 1; j < sy - 1; ++j)
                for (int i = 1; i < sx - 1; ++i) {
                    const size_t c = size_t(at(i, j, k));
                    if (dist[c] >= band) fill[c] = 1;
                    if (room[c] >= 0.5f) kind[c] = fill[c] >= 0.5f ? 1 : 0;
                }
    });
    // Cells more than half in a wall: water if water stands at an open face of theirs. Marked 3 first, so that the order
    // of the cells does not matter.
    jobs->chunks(sz - 2, 1, [&](int, int k0, int, int) {
        const int k = k0 + 1;
        for (int j = 1; j < sy - 1; ++j)
            for (int i = 1; i < sx - 1; ++i) {
                const int c = at(i, j, k);
                if (kind[size_t(c)] != 2) continue;
                bool wet = false;
                for (int a = 0; a < 3; ++a) {
                    wet = wet || (open[a][size_t(c)] > 0 && isRegularWater(c - stride[a]));
                    wet = wet || (open[a][size_t(c + stride[a])] > 0 && isRegularWater(c + stride[a]));
                }
                marks[size_t(c)] = wet ? 1 : 0;
            }
    });
    int64_t total = 0;
    countRows.assign(size_t(sz), 0);
    jobs->chunks(sz, 4, [&](int, int b, int e, int) {
        for (int k = b; k < e; ++k) {
            int32_t n = 0;
            for (int j = 0; j < sy; ++j) {
                int first = sx, last = -1;
                for (int i = 0; i < sx; ++i) {
                    const size_t c = size_t(at(i, j, k));
                    if (marks[c]) { kind[c] = 1; fill[c] = maxf(fill[c], 0.75f); marks[c] = 0; }
                    if (kind[c] != 1) press[c] = 0;
                    if (kind[c] == 1) { if (first == sx) first = i; last = i; ++n; }
                }
                rowWater[size_t(j + sy * k) * 2] = first;
                rowWater[size_t(j + sy * k) * 2 + 1] = last;
            }
            countRows[size_t(k)] = n;
        }
    });
    for (int32_t n : countRows) total += n;
    stats.waterCells = int(total);
}

void Liquid::Data::buildLevels() {
    // the finest
    Level& l = level[0];
    l.rows.clear();
    for (int k = 1; k < sz - 1; ++k)
        for (int j = 1; j < sy - 1; ++j) {
            const int32_t first = rowWater[size_t(j + sy * k) * 2], last = rowWater[size_t(j + sy * k) * 2 + 1];
            if (last < first) continue;
            const int b = first & ~3;
            l.rows.push_back({at(b, j, k), ((last - b) | 3) + 1});
        }
    countLayers(l);
    std::fill(l.ax.begin(), l.ax.end(), 0.0f);
    std::fill(l.ay.begin(), l.ay.end(), 0.0f);
    std::fill(l.az.begin(), l.az.end(), 0.0f);
    std::fill(l.diag.begin(), l.diag.end(), 0.0f);
    std::fill(l.inv.begin(), l.inv.end(), 0.0f);
    std::fill(l.r.begin(), l.r.end(), 0.0f);
    std::fill(l.t.begin(), l.t.end(), 0.0f);
    std::vector<float>* lower[3] = {&l.ax, &l.ay, &l.az};
    jobs->chunks(int(l.rows.size()), kRows, [&](int, int b, int e, int) {
        for (int r = b; r < e; ++r)
            for (int c = l.rows[size_t(r)].c, end = c + l.rows[size_t(r)].n; c < end; ++c) {
                if (kind[size_t(c)] != 1) continue;
                float d = 0;
                for (int a = 0; a < 3; ++a)
                    for (int side = 0; side < 2; ++side) {
                        const int o = side ? c + stride[a] : c - stride[a];
                        const float w = open[a][size_t(side ? o : c)];
                        if (w <= 0) continue;
                        if (kind[size_t(o)] == 1) {
                            d += w;
                            if (!side) (*lower[a])[size_t(c)] = w;
                        } else if (kind[size_t(o)] == 0) d += w / surfaceShare(c, o);
                    }
                l.diag[size_t(c)] = d;
                l.inv[size_t(c)] = d > 1e-6f ? 1.0f / d : 0.0f;
            }
    });
    // the coarser ones
    for (size_t n = 1; n < level.size(); ++n) {
        Level& f = level[n - 1];
        Level& o = level[n];
        for (auto* v : {&o.ax, &o.ay, &o.az, &o.diag, &o.inv, &o.q, &o.r, &o.t}) std::fill(v->begin(), v->end(), 0.0f);
        jobs->chunks(o.sz - 2, 1, [&](int, int k0, int, int) {
            const int K = k0 + 1;
            for (int k = 2 * (K - 1); k < std::min(2 * K, f.sz - 1); ++k)
                for (int j = 1; j < f.sy - 1; ++j)
                    for (int i = 1; i < f.sx - 1; ++i) {
                        const size_t c = size_t(f.at(i, j, k));
                        if (f.diag[c] <= 0) continue;
                        const size_t C = size_t(o.at((i >> 1) + 1, (j >> 1) + 1, K));
                        if (!(i & 1)) o.ax[C] += 0.5f * f.ax[c];
                        if (!(j & 1)) o.ay[C] += 0.5f * f.ay[c];
                        if (!(k & 1)) o.az[C] += 0.5f * f.az[c];
                        const float in = f.ax[c] + f.ax[c + 1] + f.ay[c] + f.ay[c + size_t(f.sx)] + f.az[c] + f.az[c + size_t(f.sx) * size_t(f.sy)];
                        o.diag[C] += 0.5f * maxf(f.diag[c] - in, 0.0f) + 1e-20f;
                    }
        });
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
    return loadu(&l.diag[size_t(c)]) * X - (loadu(&l.ax[size_t(c)]) * loadu(x + c - 1) + loadu(&l.ax[size_t(c + 1)]) * loadu(x + c + 1) +
                                            loadu(&l.ay[size_t(c)]) * loadu(x + c - up) + loadu(&l.ay[size_t(c + up)]) * loadu(x + c + up) +
                                            loadu(&l.az[size_t(c)]) * loadu(x + c - in) + loadu(&l.az[size_t(c + in)]) * loadu(x + c + in));
}

}  // namespace

// Damped Jacobi on l.q.
void Liquid::Data::smooth(Level& l, const std::vector<float>& b, int sweeps, bool fromZero) {
    const int up = l.sx, in = l.sx * l.sy;
    const F4 om = splat(0.8f);
    int s = 0;
    if (fromZero) {
        jobs->range(int(l.rows.size()), kRows, [&](int r0, int r1, int) {
            for (int r = r0; r < r1; ++r)
                for (int c = l.rows[size_t(r)].c, e = c + l.rows[size_t(r)].n; c < e; c += 4)
                    storeu(&l.q[size_t(c)], om * loadu(&l.inv[size_t(c)]) * loadu(&b[size_t(c)]));
        });
        s = 1;
    }
    for (; s < sweeps; ++s) {
        jobs->range(int(l.rows.size()), kRows, [&](int r0, int r1, int) {
            for (int r = r0; r < r1; ++r)
                for (int c = l.rows[size_t(r)].c, e = c + l.rows[size_t(r)].n; c < e; c += 4)
                    storeu(&l.t[size_t(c)], loadu(&l.q[size_t(c)]) + om * loadu(&l.inv[size_t(c)]) * (loadu(&b[size_t(c)]) - times(l, l.q.data(), c, up, in)));
        });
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
    });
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
    });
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
        const Vec3 dv = F * s.invMass, dw = mul(s.invI, T);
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
    });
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
    });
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
    });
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
    auto inside = [&](int c) {  // water on all sides: a gap between particles there shall close
        for (int a = 0; a < 3; ++a) if (kind[size_t(c - stride[a])] == 0 || kind[size_t(c + stride[a])] == 0) return false;
        return true;
    };
    jobs->range(n, kRows, [&](int r0, int r1, int) {
        for (int r = r0; r < r1; ++r)
            for (int c = l.rows[size_t(r)].c, e = c + l.rows[size_t(r)].n; c < e; ++c) {
                if (l.inv[size_t(c)] <= 0) { b[size_t(c)] = 0; press[size_t(c)] = 0; continue; }
                float out = 0;
                for (int a = 0; a < 3; ++a)
                    out += open[a][size_t(c + stride[a])] * vel[a][size_t(c + stride[a])] - open[a][size_t(c)] * vel[a][size_t(c)];
                float over = fill[size_t(c)] - 1.0f;
                if (over < 0) over = minf(over + 0.05f, 0.0f);  // a few per cent less are noise
                if (over != 0 && dist[size_t(c)] < band - 1 && room[size_t(c)] > 0.9f && (over > 0 || inside(c))) out -= clampf(over * spread, -most, most);
                b[size_t(c)] = -out;
            }
    });
    // pay back what the account owes: the deep water swells or shrinks as a whole, at most a tenth per second
    if (ledger != 0 && stats.waterCells > 0) {
        const float want = float(double(ledger) / (8.0 * double(stats.waterCells)));
        const float rate = clampf(want * 0.2f, -0.1f * dt, 0.1f * dt) * h / dt;
        jobs->range(n, kRows, [&](int r0, int r1, int) {
            for (int r = r0; r < r1; ++r)
                for (int c = l.rows[size_t(r)].c, e = c + l.rows[size_t(r)].n; c < e; ++c)
                    if (deep[size_t(c)]) b[size_t(c)] += rate;
        });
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
    });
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
        });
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
        });
        worst = maxRows(b);
    }
    stats.iterations += it;
    stats.residual = worst;
    pushBodies(q, nullptr);
    // the new velocities, and what a particle reads: value and change
    jobs->chunks(sz - 1, 2, [&](int, int k0, int k1, int) {
        for (int k = std::max(1, k0); k < k1; ++k)
            for (int j = 1; j < sy - 1; ++j)
                for (int c = at(1, j, k), e = c + sx - 2; c < e; ++c)
                    for (int a = 0; a < 3; ++a) {
                        const int o = c - stride[a];
                        const bool up = kind[size_t(c)] == 1, down = kind[size_t(o)] == 1;
                        if (open[a][size_t(c)] <= 0 || !(up || down)) continue;
                        float d;
                        if (up && down) d = q[size_t(c)] - q[size_t(o)];
                        else if (up) d = kind[size_t(o)] == 0 ? q[size_t(c)] / surfaceShare(c, o) : 0;
                        else d = kind[size_t(c)] == 0 ? -q[size_t(o)] / surfaceShare(o, c) : 0;
                        vel[a][size_t(c)] -= d;
                    }
    });
}

// pair: weight -> (new velocity, change). Closed faces take what their open neighbours do: water slides along walls.
void Liquid::Data::toPairs() {
    jobs->chunks(sz - 2, 2, [&](int, int k0, int k1, int) {
        for (int k = k0 + 1; k < k1 + 1; ++k)
            for (int a = 0; a < 3; ++a) {
                float* p = pair[a].data();
                const float* v = vel[a].data();
                const float* w = open[a].data();
                for (int j = 1; j < sy - 1; ++j)
                    for (int i = 1, c = at(1, j, k); i < sx - 1; ++i, ++c) {
                        const float weight = p[2 * c + 1];
                        if (!(weight > 0)) continue;
                        const float old = p[2 * c] / weight;
                        const int along = a == 0 ? i : (a == 1 ? j : k), size = a == 0 ? nx : (a == 1 ? ny : nz);
                        if (along <= kPad || along >= kPad + size) { p[2 * c] = 0; p[2 * c + 1] = -old; continue; }  // the box itself
                        if (w[c] > 0) { p[2 * c] = v[c]; p[2 * c + 1] = v[c] - old; continue; }
                        float s = 0, n = 0;
                        for (int o : {c - 1, c + 1, c - sx, c + sx, c - sx * sy, c + sx * sy})
                            if (w[o] > 0 && v[o] != 0) { s += w[o] * v[o]; n += w[o]; }
                        if (n == 0)  // in a corner
                            for (int z = -sx * sy; z <= sx * sy; z += sx * sy)
                                for (int y = -sx; y <= sx; y += sx)
                                    for (int o = c + z + y - 1; o <= c + z + y + 1; ++o)
                                        if (o >= 0 && o < int(cells()) && w[o] > 0 && v[o] != 0) { s += w[o] * v[o]; n += w[o]; }
                        const float now = n > 0 ? s / n : old;
                        p[2 * c] = now;
                        p[2 * c + 1] = now - old;
                    }
            }
    });
}

}  // namespace d3::phys::dim3
