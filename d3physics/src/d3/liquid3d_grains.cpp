// D3 Physics 3D, Liquid: the particles. Sorting, and the two transfers between them and the grid.
#include <algorithm>
#include <cmath>
#include <cstring>

#include "liquid3d_impl.h"

namespace d3::phys::dim3 {

using namespace liq;

namespace {

constexpr int kChunk = 8192;  // particles

// Weights of one particle for one component: x is ready for pairs {node0, node0, node1, node1}.
struct Spot { int32_t c; float fx, fy, fz; };

D3_INLINE Spot spot(float x, float y, float z, int sx, int sxy) {
    const int i = int(x), j = int(y), k = int(z);
    return {i + sx * j + sxy * k, x - float(i), y - float(j), z - float(k)};
}

}  // namespace

void Liquid::Data::sort() {
    const int n = count;
    const int slabs = (sz + kSlab - 1) / kSlab, chunks = (n + kChunk - 1) / kChunk;
    const int slabCells = sx * sy * kSlab;
    keys.resize(size_t(n));
    order.resize(size_t(n));
    counts.assign(size_t(chunks + 1) * size_t(slabs), 0);
    slabStart.assign(size_t(slabs) + 1, 0);
    jobs->chunks(n, kChunk, [&](int chunk, int b, int e, int) {
        int32_t* count = &counts[size_t(chunk) * size_t(slabs)];
        for (int a = b; a < e; ++a) {
            const Grain& g = grains[size_t(a)];
            const int c = at(int(g.x), int(g.y), int(g.z));
            keys[size_t(a)] = c;
            ++count[c / slabCells];
        }
    });
    int32_t sum = 0;
    for (int s = 0; s < slabs; ++s) {
        slabStart[size_t(s)] = sum;
        for (int c = 0; c < chunks; ++c) {
            int32_t& v = counts[size_t(c) * size_t(slabs) + size_t(s)];
            const int32_t m = v;
            v = sum;
            sum += m;
        }
    }
    slabStart[size_t(slabs)] = sum;
    jobs->chunks(n, kChunk, [&](int chunk, int b, int e, int) {
        int32_t* put = &counts[size_t(chunk) * size_t(slabs)];
        for (int a = b; a < e; ++a) order[size_t(put[keys[size_t(a)] / slabCells]++)] = a;
    });
    // how many in every cell
    jobs->chunks(slabs, 1, [&](int, int s, int, int) {
        const int first = s * slabCells, last = std::min(first + slabCells, int(cells()));
        std::fill(cellStart.begin() + first, cellStart.begin() + last, 0);
        for (int a = slabStart[size_t(s)]; a < slabStart[size_t(s) + 1]; ++a) ++cellStart[size_t(keys[size_t(order[size_t(a)])])];
    });
    findBand();
    // how many there will be: deep cells need none, the innermost layer of the band is kept exactly full
    const int B = band;
    fresh.assign(size_t(slabs) + 1, 0);
    owed.assign(size_t(slabs), 0);
    const bool room4more = n < desc.maxParticles;
    jobs->chunks(slabs, 1, [&](int, int s, int, int) {
        const int first = s * slabCells, last = std::min(first + slabCells, int(cells()));
        int32_t total = 0, given = 0;
        for (int c = first; c < last; ++c) {
            const int32_t have = cellStart[size_t(c)];
            int32_t want = have;
            if (dist[size_t(c)] >= B - 1 || deep[size_t(c)]) {
                const int32_t u = units[size_t(c)];
                const bool now = dist[size_t(c)] > B && u > 0;
                if (now) want = 0;
                else if (deep[size_t(c)] || dist[size_t(c)] == B) want = u;
                else if (have < (u + 1) / 2) want = (u + 1) / 2;
                if (!room4more && want > have) want = have;
                // the account: a deep cell stands for u particles that are not there
                given += have + (deep[size_t(c)] ? u : 0) - want - (now ? u : 0);
                deep[size_t(c)] = now;
            }
            wanted[size_t(c)] = uint16_t(std::min(want, int32_t(65535)));
            if (want > 65535) given += want - 65535;
            total += wanted[size_t(c)];
        }
        fresh[size_t(s) + 1] = total;
        owed[size_t(s)] = given;
    });
    for (int s = 0; s < slabs; ++s) { fresh[size_t(s) + 1] += fresh[size_t(s)]; ledger += owed[size_t(s)]; }
    const int32_t m = fresh[size_t(slabs)];
    if (sorted.size() < size_t(m)) sorted.resize(size_t(m) + size_t(m) / 8);
    jobs->chunks(slabs, 1, [&](int, int s, int, int worker) {
        std::vector<int32_t>& put = histo[size_t(worker)];
        const int first = s * slabCells, last = std::min(first + slabCells, int(cells()));
        put.resize(size_t(slabCells));
        int32_t start = fresh[size_t(s)];
        for (int c = first; c < last; ++c) {
            cellStart[size_t(c)] = start;
            put[size_t(c - first)] = start;
            start += wanted[size_t(c)];
        }
        const int32_t end = start;
        for (int a = slabStart[size_t(s)]; a < slabStart[size_t(s) + 1]; ++a) {
            const int32_t from = order[size_t(a)], c = keys[size_t(from)];
            int32_t& to = put[size_t(c - first)];
            if (to < (c + 1 < last ? cellStart[size_t(c) + 1] : end)) sorted[size_t(to++)] = grains[size_t(from)];
        }
        for (int c = first; c < last; ++c)
            if (const int32_t e = c + 1 < last ? cellStart[size_t(c) + 1] : end; put[size_t(c - first)] < e) refill(c, cellStart[size_t(c)], put[size_t(c - first)], e);
    });
    cellStart[cells()] = m;
    slabStart = fresh;
    grains.swap(sorted);
    count = m;
}

// How many layers of cells lie between a cell and the nearest empty one: 0 .. band + 1.
void Liquid::Data::findBand() {
    const int sxy = sx * sy;
    if (band >= 250) return;  // everything is made of particles
    jobs->chunks(int(cells()), 16384, [&](int, int b, int e, int) {
        for (int c = b; c < e; ++c) {
            const bool empty = room[size_t(c)] >= 0.5f && !deep[size_t(c)] && cellStart[size_t(c)] <= (units[size_t(c)] >= 7 ? 1 : 0);
            marks[size_t(c)] = empty || (nearby[size_t(c)] & 2) ? 1 : 0;
            dist[size_t(c)] = marks[size_t(c)] ? 0 : 1;
        }
    });
    for (int r = 0; r < band; ++r) {
        // grow by one cell along x and y, then z
        jobs->chunks(sz, 4, [&](int, int k0, int k1, int) {
            for (int k = k0; k < k1; ++k) {
                uint8_t* to = &marks2[size_t(k) * size_t(sxy)];
                const uint8_t* m = &marks[size_t(k) * size_t(sxy)];
                for (int c = sx + 1; c < sxy - sx - 1; ++c)
                    to[c] = uint8_t(m[c] | m[c - 1] | m[c + 1] | m[c - sx] | m[c - sx - 1] | m[c - sx + 1] | m[c + sx] | m[c + sx - 1] | m[c + sx + 1]);
            }
        });
        jobs->chunks(sz - 2, 4, [&](int, int k0, int k1, int) {
            for (int k = k0 + 1; k < k1 + 1; ++k) {
                uint8_t* to = &marks[size_t(k) * size_t(sxy)];
                const uint8_t* m = &marks2[size_t(k) * size_t(sxy)];
                uint8_t* d = &dist[size_t(k) * size_t(sxy)];
                for (int c = 0; c < sxy; ++c) {
                    to[c] = uint8_t(m[c] | m[c - sxy] | m[c + sxy]);
                    d[c] = uint8_t(d[c] + (to[c] ^ 1));
                }
                for (int c = (kPad + ny) * sx; c < sxy; ++c) { to[c] = 1; d[c] = 0; }  // the open top
            }
        });
    }
    std::memset(marks.data(), 0, marks.size());
}

// New particles in cell c, places have .. end of the sorted list: in the empty eighths first, moving as the water does there.
void Liquid::Data::refill(int c, int32_t begin, int32_t have, int32_t end) {
    const int i = c % sx, j = (c / sx) % sy, k = c / (sx * sy);
    int taken[8] = {};
    for (int32_t a = begin; a < have; ++a) {
        const Grain& g = sorted[size_t(a)];
        ++taken[(g.x - float(i) >= 0.5f ? 1 : 0) + (g.y - float(j) >= 0.5f ? 2 : 0) + (g.z - float(k) >= 0.5f ? 4 : 0)];
    }
    for (int round = 0; have < end; ++round)
        for (int o = 0; o < 8 && have < end; ++o) {
            if (taken[o] > round) continue;
            Vec3 x{float(i) + (o & 1 ? 0.75f : 0.25f), float(j) + (o & 2 ? 0.75f : 0.25f), float(k) + (o & 4 ? 0.75f : 0.25f)};
            if (nearby[size_t(c)] && round < 8) {
                const Vec3 y = pushedOut(x);
                if (lengthSq(y - x) > 0.02f) continue;  // that eighth is in the wall
                x = y;
            }
            Grain& g = sorted[size_t(have++)];
            g.x = x.x; g.y = x.y; g.z = x.z; g.tag = 0;
            sampleFlow(g);
            taken[o] = round + 1;
        }
}

void Liquid::Data::sampleFlow(Grain& g) const {
    const float off[3][3] = {{0, 0.5f, 0.5f}, {0.5f, 0, 0.5f}, {0.5f, 0.5f, 0}};
    const float keep = apicShare;
    for (int axis = 0; axis < 3; ++axis) {
        const Spot o = spot(g.x - off[axis][0], g.y - off[axis][1], g.z - off[axis][2], sx, sx * sy);
        const float* f = drift[axis].data() + o.c;
        const int u = sx, v = sx * sy;
        const float x00 = f[0] + o.fx * (f[1] - f[0]), x10 = f[u] + o.fx * (f[u + 1] - f[u]);
        const float x01 = f[v] + o.fx * (f[v + 1] - f[v]), x11 = f[u + v] + o.fx * (f[u + v + 1] - f[u + v]);
        const float g0 = f[1] - f[0], g1 = f[u + 1] - f[u], g2 = f[v + 1] - f[v], g3 = f[u + v + 1] - f[u + v];
        const float y0 = x00 + o.fy * (x10 - x00), y1 = x01 + o.fy * (x11 - x01);
        const float d0 = g0 + o.fy * (g1 - g0), d1 = g2 + o.fy * (g3 - g2);
        float* c = axis == 0 ? g.u : (axis == 1 ? g.v : g.w);
        c[0] = y0 + o.fz * (y1 - y0);
        c[1] = keep * (d0 + o.fz * (d1 - d0));
        c[2] = keep * ((x10 - x00) + o.fz * ((x11 - x01) - (x10 - x00)));
        c[3] = keep * (y1 - y0);
    }
}

// The flow of the deep water carries itself: every face takes the velocity of the place its water comes from, with the
// error of the way there and back taken off (MacCormack; Selle et al. 2008).
void Liquid::Data::driftPass(float dt) {
    const int sxy = sx * sy;
    const float way = dt / h;
    const bool deepWater = band < 250;
    const float half[3][3] = {{0, 0.5f, 0.5f}, {0.5f, 0, 0.5f}, {0.5f, 0.5f, 0}};
    auto sample = [&](const float* f, float x, float y, float z, float& lo, float& hi) {
        const Spot o = spot(clampf(x, 1.0f, float(sx) - 2.01f), clampf(y, 1.0f, float(sy) - 2.01f), clampf(z, 1.0f, float(sz) - 2.01f), sx, sxy);
        const float* q = f + o.c;
        const F4 a = set(q[0], q[sx], q[sxy], q[sx + sxy]), b = set(q[1], q[sx + 1], q[sxy + 1], q[sx + sxy + 1]);
        alignas(16) float t[4];
        lo = -hmax(max(-a, -b)); hi = hmax(max(a, b));
        store(t, a + (b - a) * splat(o.fx));
        const float y0 = t[0] + o.fy * (t[1] - t[0]), y1 = t[2] + o.fy * (t[3] - t[2]);
        return y0 + o.fz * (y1 - y0);
    };
    // velocity at a face, from the faces around
    auto flowAt = [&](int a, int c) {
        Vec3 u;
        for (int b = 0; b < 3; ++b) {
            const float* v = now[b].data();
            if (b == a) { setAt(u, b, v[c]); continue; }
            const int l = c - stride[a];
            setAt(u, b, 0.25f * (v[c] + v[c + stride[b]] + v[l] + v[l + stride[b]]));
        }
        return u;
    };
    jobs->chunks(sz - 2, 2, [&](int, int k0, int k1, int) {
        for (int k = k0 + 1; k < k1 + 1; ++k)
            for (int j = 1; j < sy - 1; ++j)
                for (int a = 0; a < 3; ++a) {
                    const int c0 = at(0, j, k);
                    const float* p = pair[a].data() + 2 * c0;
                    float* to = now[a].data() + c0;
                    for (int i = 0; i < sx; i += 4) store(to + i, evens(load(p + 2 * i), load(p + 2 * i + 4)));
                }
    });
    if (!deepWater) return;
    auto each = [&](int least, auto&& fn) {
        jobs->chunks(sz - 2, 2, [&](int, int k0, int k1, int) {
            for (int k = k0 + 1; k < k1 + 1; ++k)
                for (int j = 1; j < sy - 1; ++j)
                    for (int i = 1; i < sx - 1; ++i) {
                        const int c = at(i, j, k);
                        for (int a = 0; a < 3; ++a) fn(a, c, i, j, k, std::max(dist[size_t(c)], dist[size_t(c - stride[a])]) >= least);
                    }
        });
    };
    each(band - 2, [&](int a, int c, int i, int j, int k, bool in) {
        if (!in) { ahead[a][size_t(c)] = now[a][size_t(c)]; return; }
        const Vec3 u = flowAt(a, c);
        float lo, hi;
        ahead[a][size_t(c)] = sample(now[a].data(), float(i) - u.x * way, float(j) - u.y * way, float(k) - u.z * way, lo, hi);
    });
    each(band - 1, [&](int a, int c, int i, int j, int k, bool in) {
        if (!in) { drift[a][size_t(c)] = ahead[a][size_t(c)]; return; }
        const Vec3 u = flowAt(a, c);
        float lo, hi, l2, h2;
        const float back = sample(ahead[a].data(), float(i) + u.x * way, float(j) + u.y * way, float(k) + u.z * way, l2, h2);
        const float one = sample(now[a].data(), float(i) - u.x * way, float(j) - u.y * way, float(k) - u.z * way, lo, hi);
        drift[a][size_t(c)] = clampf(one + 0.5f * (now[a][size_t(c)] - back), lo, hi);
    });
    (void)half;
}

void Liquid::Data::toGridPass() {
    const int slabs = (sz + kSlab - 1) / kSlab, sxy = sx * sy;
    const size_t all = cells();
    jobs->chunks(sz, kSlab, [&](int, int b, int e, int) {
        for (auto& p : pair) std::memset(&p[size_t(b) * size_t(sxy) * 2], 0, size_t(e - b) * size_t(sxy) * 2 * sizeof(float));
    });
    const float off[3][3] = {{0, 0.5f, 0.5f}, {0.5f, 0, 0.5f}, {0.5f, 0.5f, 0}};
    for (int colour = 0; colour < 2; ++colour)
        jobs->chunks((slabs + 1 - colour) / 2, 1, [&](int, int half, int, int) {
            const int s = half * 2 + colour;
            const int b = slabStart[size_t(s)], e = slabStart[size_t(s) + 1];
            const F4 one = set(0, 1, 0, 1), val = set(1, 0, 1, 0);
            for (int a = b; a < e; ++a) {
                const Grain& g = grains[size_t(a)];
                for (int axis = 0; axis < 3; ++axis) {
                    const Spot o = spot(g.x - off[axis][0], g.y - off[axis][1], g.z - off[axis][2], sx, sxy);
                    const float* c = axis == 0 ? g.u : (axis == 1 ? g.v : g.w);
                    float* to = pair[axis].data() + size_t(o.c) * 2;
                    const float base = c[0] - c[2] * o.fy - c[3] * o.fz;
                    const F4 a00 = set(base - c[1] * o.fx, 0, base + c[1] * (1.0f - o.fx), 0) + one;
                    const F4 wx = set(1.0f - o.fx, 1.0f - o.fx, o.fx, o.fx);
                    const F4 p00 = a00 * wx, dy = wx * val * splat(c[2]), dz = wx * val * splat(c[3]);
                    const float wy = o.fy, wz = o.fz;
                    float* r0 = to;
                    float* r1 = to + 2 * sx;
                    float* r2 = to + 2 * sxy;
                    float* r3 = r2 + 2 * sx;
                    storeu(r0, loadu(r0) + p00 * splat((1.0f - wy) * (1.0f - wz)));
                    storeu(r1, loadu(r1) + (p00 + dy) * splat(wy * (1.0f - wz)));
                    storeu(r2, loadu(r2) + (p00 + dz) * splat((1.0f - wy) * wz));
                    storeu(r3, loadu(r3) + (p00 + dy + dz) * splat(wy * wz));
                }
            }
        });
    // next to deep water the grid itself is the missing neighbours
    if (band < 250)
        jobs->chunks(sz - 2, 2, [&](int, int k0, int k1, int) {
            for (int c = (k0 + 1) * sxy; c < (k1 + 1) * sxy; ++c)
                for (int axis = 0; axis < 3; ++axis) {
                    if (std::max(dist[size_t(c)], dist[size_t(c - stride[axis])]) < band) continue;
                    float* p = &pair[axis][size_t(c) * 2];
                    const float missing = 8.0f - p[1];
                    if (missing > 0) { p[0] += missing * drift[axis][size_t(c)]; p[1] = 8.0f; }
                }
        });
    // momentum -> velocity; the weight stays where it is
    jobs->chunks(int(all / 4), 4096, [&](int, int b, int e, int) {
        for (int axis = 0; axis < 3; ++axis) {
            const float* p = pair[axis].data();
            float* v = vel[axis].data();
            for (int c = b * 4; c < e * 4; c += 4) {
                const F4 l = load(p + 2 * c), r = load(p + 2 * c + 4);
                const F4 m = evens(l, r), wt = odds(l, r);
                store(v + c, maskz(wt > zero(), m / max(wt, splat(1e-12f))));
            }
        }
    });
}

void Liquid::Data::toGrainsPass(float dt) {
    const int n = count, sxy = sx * sy;
    const float off[3][3] = {{0, 0.5f, 0.5f}, {0.5f, 0, 0.5f}, {0.5f, 0.5f, 0}};
    const float flip = 1.0f - apicShare, toCells = dt / h;
    const Vec3 lo{float(kPad) + 1e-3f, float(kPad) + 1e-3f, float(kPad) + 1e-3f};
    const Vec3 hi{float(kPad + nx) - 1e-3f, float(kPad + ny) - 1e-3f, float(kPad + nz) - 1e-3f};
    jobs->chunks(n, kChunk / 4, [&](int, int b, int e, int) {
        for (int a = b; a < e; ++a) {
            Grain& g = grains[size_t(a)];
            float* out[3] = {g.u, g.v, g.w};
            float pic[3];
            Vec3 grad[3];
            for (int axis = 0; axis < 3; ++axis) {
                const Spot o = spot(g.x - off[axis][0], g.y - off[axis][1], g.z - off[axis][2], sx, sxy);
                const float* f = pair[axis].data() + size_t(o.c) * 2;
                const F4 r00 = loadu(f), r10 = loadu(f + 2 * sx), r01 = loadu(f + 2 * sxy), r11 = loadu(f + 2 * sxy + 2 * sx);
                const F4 fy = splat(o.fy), fz = splat(o.fz);
                const F4 d0 = r10 - r00, d1 = r11 - r01;
                const F4 a0 = r00 + d0 * fy, a1 = r01 + d1 * fy;
                F4 gz = a1 - a0, s = a0 + gz * fz, gy = d0 + (d1 - d0) * fz, none = zero();
                transpose(s, gy, gz, none);  // s: value, d/dy, d/dz at the left node; gy: the change there; gz, none: right node
                const F4 left = s, change0 = gy, right = gz, change1 = none;
                const F4 diff = right - left, at0 = left + diff * splat(o.fx);
                alignas(16) float r[4];
                store(r, at0);
                const float slope = lane(diff, 0);
                const float du = lane(change0 + (change1 - change0) * splat(o.fx), 0);
                pic[axis] = r[0];
                out[axis][0] = r[0] + flip * (out[axis][0] + du - r[0]);
                grad[axis] = {slope, r[1], r[2]};
                out[axis][1] = slope * (1 - flip);
                out[axis][2] = r[1] * (1 - flip);
                out[axis][3] = r[2] * (1 - flip);
            }
            // along the flow, with its bend to second order
            const float half = 0.5f * toCells;
            const Vec3 v{pic[0], pic[1], pic[2]};
            const float reach = toCells * maxf(std::fabs(v.x), maxf(std::fabs(v.y), std::fabs(v.z)));
            const Vec3 mid = v + Vec3{dot(grad[0], v), dot(grad[1], v), dot(grad[2], v)} * (half * (reach > 1.0f ? 1.0f / reach : 1.0f));
            Vec3 x{g.x + mid.x * toCells, g.y + mid.y * toCells, g.z + mid.z * toCells};
            x = vmin(vmax(x, lo), hi);
            if (nearby[size_t(at(int(x.x), int(x.y), int(x.z)))]) {
                Vec3 own{g.u[0], g.v[0], g.w[0]};
                x = vmin(vmax(pushedOut(x, &own), lo), hi);
                g.u[0] = own.x; g.v[0] = own.y; g.w[0] = own.z;
            }
            g.x = x.x; g.y = x.y; g.z = x.z;
        }
    });
}

}  // namespace d3::phys::dim3
