// D3 Physics 3D, Liquid: the particles. Sorting, and the two transfers between them and the grid.
#include <algorithm>
#include <cmath>
#include <cstring>

#include "liquid3d_impl.h"

namespace d3::phys::dim3 {

using namespace liq;

namespace {

constexpr int kChunk = 8192;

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
    if (keys.size() < size_t(n)) keys.resize(size_t(n) + size_t(n) / 8);
    if (order.size() < size_t(n)) order.resize(size_t(n) + size_t(n) / 8);
    counts.assign(size_t(chunks + 1) * size_t(slabs), 0);
    slabStart.assign(size_t(slabs) + 1, 0);
    jobs->chunks(n, kChunk, [&](int chunk, int b, int e, int) {
        int32_t* count = &counts[size_t(chunk) * size_t(slabs)];
        for (int a = b; a < e; ++a) {
            const Grain& g = grains[size_t(a)];
            if (!keyed) keys[size_t(a)] = at(int(g.x), int(g.y), int(g.z));
            ++count[keys[size_t(a)] / slabCells];
        }
    }, "liquid grains.sort 1");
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
    }, "liquid grains.sort 2");
    // how many in every cell
    jobs->chunks(slabs, 1, [&](int, int s, int, int) {
        const int first = s * slabCells, last = std::min(first + slabCells, int(cells()));
        std::fill(cellStart.begin() + first, cellStart.begin() + last, 0);
        for (int a = slabStart[size_t(s)]; a < slabStart[size_t(s) + 1]; ++a) ++cellStart[size_t(keys[size_t(order[size_t(a)])])];
    }, "liquid grains.sort 3");
    findBand();
    // how many there will be: deep cells need none, the innermost layer of the band is kept exactly full
    const int B = band;
    fresh.assign(size_t(slabs) + 1, 0);
    owed.assign(size_t(slabs), 0);
    const bool room4more = n < desc.maxParticles;
    jobs->chunks(slabs, 1, [&](int, int s, int, int) {
        const int first = s * slabCells, last = std::min(first + slabCells, int(cells()));
        int32_t total = 0, given = 0;
        std::fill(rowDeep.begin() + first / sx, rowDeep.begin() + last / sx, uint8_t(0));
        for (int c = first; c < last; ++c) {
            const int32_t have = cellStart[size_t(c)];
            int32_t want = have;
            const int32_t held = rim.on ? rimWant(c) : -1;
            if (held >= 0 || dist[size_t(c)] >= B - 1 || deep[size_t(c)]) {
                const int32_t u = units[size_t(c)];
                const bool now = dist[size_t(c)] > B && u > 0;
                if (now) want = 0;
                else if (held >= 0) want = held;
                else if (deep[size_t(c)] || dist[size_t(c)] == B) want = u;
                else if (have < (u + 1) / 2) want = (u + 1) / 2;
                if (!room4more && want > have) want = have;
                // the account: a deep cell stands for u particles that are not there
                given += have + (deep[size_t(c)] ? u : 0) - want - (now ? u : 0);
                deep[size_t(c)] = now;
                if (now) rowDeep[size_t(c / sx)] = 1;
            }
            // no new water inside a body: with thin walls nothing would push it out again
            if (sweeps && want > have && (nearby[size_t(c)] & 2)) want = have + (want - have) * freeEighths(c) / 8;
            wanted[size_t(c)] = uint16_t(std::min(want, int32_t(65535)));
            if (want > 65535) given += want - 65535;
            total += wanted[size_t(c)];
        }
        fresh[size_t(s) + 1] = total;
        owed[size_t(s)] = given;
    }, "liquid grains.sort 4");
    for (int s = 0; s < slabs; ++s) { fresh[size_t(s) + 1] += fresh[size_t(s)]; ledger += owed[size_t(s)]; }
    if (rim.on) ledger = 0;  // flow through the sides of deep cells is in no particle count: LiquidZone keeps the books by itself
    const int32_t m = fresh[size_t(slabs)];
    if (rim.on) {
        if (eighths.size() < histo.size()) eighths.resize(histo.size());
        if (waiting.size() < histo.size()) waiting.resize(histo.size());
    }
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
        auto place = [&](int32_t from, int c) {
            int32_t& to = put[size_t(c - first)];
            if (to < (c + 1 < last ? cellStart[size_t(c) + 1] : end)) sorted[size_t(to++)] = grains[size_t(from)];
        };
        if (!rim.on) {
            for (int a = slabStart[size_t(s)]; a < slabStart[size_t(s) + 1]; ++a) place(order[size_t(a)], keys[size_t(order[size_t(a)])]);
        } else {
            // held columns: first one of every eighth below the surface, then what else has room
            std::vector<uint8_t>& taken = eighths[size_t(worker)];
            taken.assign(size_t(slabCells), 0);
            std::vector<int32_t>& later = waiting[size_t(worker)];
            later.clear();
            for (int a = slabStart[size_t(s)]; a < slabStart[size_t(s) + 1]; ++a) {
                const int32_t from = order[size_t(a)], c = keys[size_t(from)];
                if (!rimHolds(c)) { place(from, c); continue; }
                const Grain& g = grains[size_t(from)];
                const float x = g.x - float(int(g.x)), y = g.y - float(int(g.y)), z = g.z - float(int(g.z));
                const float top = clampf(rim.level[size_t(int(g.x) + sx * int(g.z))] - float(int(g.y)), 0.0f, 1.0f);
                const uint8_t bit = uint8_t(1u << ((x >= 0.5f ? 1 : 0) + (y >= 0.5f * top ? 2 : 0) + (z >= 0.5f ? 4 : 0)));
                uint8_t& have = taken[size_t(c - first)];
                if (y <= top && !(have & bit)) { have |= bit; place(from, c); }
                else later.push_back(from);
            }
            for (int32_t from : later) place(from, keys[size_t(from)]);
        }
        for (int c = first; c < last; ++c)
            if (const int32_t e = c + 1 < last ? cellStart[size_t(c) + 1] : end; put[size_t(c - first)] < e) refill(c, cellStart[size_t(c)], put[size_t(c - first)], e);
    }, "liquid grains.sort 5");
    cellStart[cells()] = m;
    slabStart = fresh;
    grains.swap(sorted);
    count = m;
    if (keys.size() < size_t(m)) keys.resize(size_t(m) + size_t(m) / 8);
    keyed = false;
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
    }, "liquid grains.findBand 1");
    for (int r = 0; r < band; ++r) {
        // grow by one cell along x and y, then z
        jobs->chunks(sz, 4, [&](int, int k0, int k1, int) {
            for (int k = k0; k < k1; ++k) {
                uint8_t* to = &marks2[size_t(k) * size_t(sxy)];
                const uint8_t* m = &marks[size_t(k) * size_t(sxy)];
                // rows are multiples of four: bytes in words of eight, 0 or 1 each
                auto near = [&](const uint8_t* p) { return bytes8(p) | bytes8(p - 1) | bytes8(p + 1); };
                int c = sx + 1;
                for (; c + 8 <= sxy - sx - 1; c += 8) put8(to + c, near(m + c) | near(m + c - sx) | near(m + c + sx));
                for (; c < sxy - sx - 1; ++c)
                    to[c] = uint8_t(m[c] | m[c - 1] | m[c + 1] | m[c - sx] | m[c - sx - 1] | m[c - sx + 1] | m[c + sx] | m[c + sx - 1] | m[c + sx + 1]);
            }
        }, "liquid grains.findBand 2");
        jobs->chunks(sz - 2, 4, [&](int, int k0, int k1, int) {
            for (int k = k0 + 1; k < k1 + 1; ++k) {
                uint8_t* to = &marks[size_t(k) * size_t(sxy)];
                const uint8_t* m = &marks2[size_t(k) * size_t(sxy)];
                uint8_t* d = &dist[size_t(k) * size_t(sxy)];
                int c = 0;
                for (; c + 8 <= sxy; c += 8) {
                    const uint64_t v = bytes8(m + c) | bytes8(m + c - sxy) | bytes8(m + c + sxy);
                    put8(to + c, v);
                    put8(d + c, bytes8(d + c) + (v ^ 0x0101010101010101ull));  // no carry: at most band + 1
                }
                for (; c < sxy; ++c) {
                    to[c] = uint8_t(m[c] | m[c - sxy] | m[c + sxy]);
                    d[c] = uint8_t(d[c] + (to[c] ^ 1));
                }
                for (c = (kPad + ny) * sx; c < sxy; ++c) { to[c] = 1; d[c] = 0; }  // the open top
            }
        }, "liquid grains.findBand 3");
    }
    std::memset(marks.data(), 0, marks.size());
}

// Where the o-th of the eight new particles of cell c goes; top: the water of a held column ends there.
Vec3 Liquid::Data::eighth(int c, int o, float top) const {
    const int i = c % sx, j = (c / sx) % sy, k = c / (sx * sy);
    return {float(i) + (o & 1 ? 0.75f : 0.25f), float(j) + top * (o & 2 ? 0.75f : 0.25f), float(k) + (o & 4 ? 0.75f : 0.25f)};
}
float Liquid::Data::topOf(int c) const {
    return rim.on && rimHolds(c) ? clampf(rim.level[size_t(c % sx + sx * (c / (sx * sy)))] - float((c / sx) % sy), 0.0f, 1.0f) : 1.0f;
}
int Liquid::Data::freeEighths(int c) const {
    int n = 0;
    const float top = topOf(c);
    for (int o = 0; o < 8; ++o) n += !inHulls(eighth(c, o, top), 0);
    return n;
}

// New particles in cell c, places have .. end of the sorted list: in the empty eighths first, moving as the water does there.
void Liquid::Data::refill(int c, int32_t begin, int32_t have, int32_t end) {
    const int i = c % sx, j = (c / sx) % sy, k = c / (sx * sy);
    int taken[8] = {};
    const float top = topOf(c);  // water up to here
    for (int32_t a = begin; a < have; ++a) {
        const Grain& g = sorted[size_t(a)];
        ++taken[(g.x - float(i) >= 0.5f ? 1 : 0) + (g.y - float(j) >= 0.5f * top ? 2 : 0) + (g.z - float(k) >= 0.5f ? 4 : 0)];
    }
    for (int round = 0; have < end; ++round)
        for (int o = 0; o < 8 && have < end; ++o) {
            if (taken[o] > round) continue;
            Vec3 x = eighth(c, o, top);
            if (sweeps && (nearby[size_t(c)] & 2) && inHulls(x, 0)) continue;     // freeEighths() has seen that others are left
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
    for (int axis = 0; axis < 3; ++axis) {
        const Spot o = spot(g.x - off[axis][0], g.y - off[axis][1], g.z - off[axis][2], sx, sx * sy);
        const float* f = drift[axis].data() + o.c;
        const int u = sx, v = sx * sy;
        const float x00 = f[0] + o.fx * (f[1] - f[0]), x10 = f[u] + o.fx * (f[u + 1] - f[u]);
        const float x01 = f[v] + o.fx * (f[v + 1] - f[v]), x11 = f[u + v] + o.fx * (f[u + v + 1] - f[u + v]);
        const float y0 = x00 + o.fy * (x10 - x00), y1 = x01 + o.fy * (x11 - x01);
        (axis == 0 ? g.u : (axis == 1 ? g.v : g.w)) = y0 + o.fz * (y1 - y0);
    }
}

// The flow of the deep water carries itself: every face takes the velocity of the place its water comes from, read from
// the 19 values around it by a polynomial of second order (Lax-Wendroff). Faces near the surface keep theirs.
void Liquid::Data::driftPass(float dt) {
    if (band >= 250) return;
    const int sxy = sx * sy;
    const float way = dt / h;
    const F4 W = splat(way), half = splat(0.5f), quarter = splat(0.25f);
    eachRow([&](int c0, int k) {
        const int j = (c0 / sx) % sy;
        for (int a = 0; a < 3; ++a) {
            const float* v = vel[a].data() + c0;
            float* to = drift[a].data() + c0;
            const uint8_t *d = &dist[size_t(c0)], *e = d - stride[a];
            for (int i = 0; i < sx; i += 4) {
                const F4 m = loadu(v + i);
                const int in = reach4(bytes4(d + i), bytes4(e + i), band - 1);
                if (!in || i == 0 || i + 4 >= sx) { storeu(to + i, m); if (!in) continue; }
                F4 u[3];
                for (int b = 0; b < 3; ++b) {
                    const float* w = vel[b].data() + c0 + i;
                    const int l = -stride[a], up = stride[b];
                    u[b] = b == a ? m * W : (loadu(w) + loadu(w + up) + loadu(w + l) + loadu(w + l + up)) * quarter * W;
                }
                const F4 sum = abs(u[0]) + abs(u[1]) + abs(u[2]);
                if (any(sum > splat(1.0f))) {  // farther than the 19 values reach
                    alignas(16) float t[3][4];
                    for (int b = 0; b < 3; ++b) store(t[b], u[b]);
                    for (int q = 0; q < 4; ++q) to[i + q] = in >> q & 1 ? mixed(vel[a].data(), float(i + q) - t[0][q], float(j) - t[1][q], float(k) - t[2][q]) : v[i + q];
                    continue;
                }
                const float* p = v + i;
                const F4 xm = loadu(p - 1), xp = loadu(p + 1), ym = loadu(p - sx), yp = loadu(p + sx), zm = loadu(p - sxy), zp = loadu(p + sxy);
                const F4 two = m + m;
                F4 r = m - half * (u[0] * (xp - xm - u[0] * (xp + xm - two)) + u[1] * (yp - ym - u[1] * (yp + ym - two)) + u[2] * (zp - zm - u[2] * (zp + zm - two)));
                auto across = [&](int s, int t) { return (loadu(p + s + t) - loadu(p + s - t)) - (loadu(p - s + t) - loadu(p - s - t)); };
                r = r + quarter * (u[0] * u[1] * across(1, sx) + u[0] * u[2] * across(1, sxy) + u[1] * u[2] * across(sx, sxy));
                r = clamp(r, min(m, min(min(min(xm, xp), min(ym, yp)), min(zm, zp))), max(m, max(max(max(xm, xp), max(ym, yp)), max(zm, zp))));  // no new peaks
                if (in == 15) { storeu(to + i, r); continue; }
                alignas(16) float t[4], n[4];
                store(t, r); store(n, m);
                for (int q = 0; q < 4; ++q) to[i + q] = in >> q & 1 ? t[q] : n[q];
            }
        }
    }, "liquid grains.driftPass");
}

float Liquid::Data::mixed(const float* f, float x, float y, float z) const {  // trilinear, at a place in units of the array
    const Spot o = spot(clampf(x, 1.0f, float(sx) - 2.01f), clampf(y, 1.0f, float(sy) - 2.01f), clampf(z, 1.0f, float(sz) - 2.01f), sx, sx * sy);
    const float* q = f + o.c;
    const int u = sx, v = sx * sy;
    const float x00 = q[0] + o.fx * (q[1] - q[0]), x10 = q[u] + o.fx * (q[u + 1] - q[u]);
    const float x01 = q[v] + o.fx * (q[v + 1] - q[v]), x11 = q[u + v] + o.fx * (q[u + v + 1] - q[u + v]);
    const float y0 = x00 + o.fy * (x10 - x00), y1 = x01 + o.fy * (x11 - x01);
    return y0 + o.fz * (y1 - y0);
}

void Liquid::Data::toGridPass(bool falls) {
    if (!plates.empty()) cache.start(size_t(count));
    const int slabs = (sz + kSlab - 1) / kSlab, sxy = sx * sy;
    eachRow([&](int c0, int) {
        for (auto& p : pair) std::memset(&p[size_t(c0) * 2], 0, size_t(sx) * 2 * sizeof(float));
    }, "liquid grains.toGridPass 1");
    for (int colour = 0; colour < 2; ++colour)
        jobs->chunks((slabs + 1 - colour) / 2, 1, [&](int, int half, int, int) {
            const int s = half * 2 + colour;
            const int b = slabStart[size_t(s)], e = slabStart[size_t(s) + 1];
            float* pu = pair[0].data();
            float* pv = pair[1].data();
            float* pw = pair[2].data();
            const F4 shift = splat(0.5f);
            NearPlates plate;
            for (int a = b; a < e; ++a) {
                const Grain& g = grains[size_t(a)];
                // where the particle is between the middles and between the corners of the cells
                const F4 x = load(&g.x), y = x - shift;
                const F4 ix = tofloat(trunc(x)), iy = tofloat(trunc(y));
                alignas(16) float f[4], m[4], fi[4], mi[4];
                store(f, x - ix); store(m, y - iy); store(fi, ix); store(mi, iy);
                const int ci = int(fi[0]), cj = int(fi[1]), ck = int(fi[2]), mx = int(mi[0]), my = int(mi[1]), mz = int(mi[2]);
                if (const size_t c0 = size_t(ci + sx * cj + sxy * ck); (nearby[c0] & 4) && nearOnly({g.x, g.y, g.z}, cellPlates[c0], plate)) { giveCut(g, a, cellPlates[c0], plate); continue; }
                auto give = [&](float* p, int c, float vel1, float wx, float wy, float wz) {
                    const F4 v = set((1.0f - wx) * vel1, 1.0f - wx, wx * vel1, wx);
                    const F4 near = v * splat(1.0f - wz), far = v * splat(wz);
                    const F4 lo = splat(1.0f - wy), hi = splat(wy);
                    float* r = p + size_t(c) * 2;
                    storeu(r, loadu(r) + near * lo);
                    storeu(r + 2 * sx, loadu(r + 2 * sx) + near * hi);
                    r += 2 * sxy;
                    storeu(r, loadu(r) + far * lo);
                    storeu(r + 2 * sx, loadu(r + 2 * sx) + far * hi);
                };
                give(pu, ci + sx * my + sxy * mz, g.u, f[0], m[1], m[2]);
                give(pv, mx + sx * cj + sxy * mz, g.v, m[0], f[1], m[2]);
                give(pw, mx + sx * my + sxy * ck, g.w, m[0], m[1], f[2]);
            }
        }, "liquid grains.toGridPass 2");
    // momentum -> velocity; next to deep water the grid itself is the missing neighbours
    eachRow([&](int c0, int k) {
        const F4 eight = splat(8.0f);
        const int row = c0 / sx - sy * k;
        for (int axis = 0; axis < 3; ++axis) {
            float* p = pair[axis].data() + 2 * c0;
            const float* dr = drift[axis].data() + c0;
            float* v = vel[axis].data() + c0;
            const uint8_t *d = &dist[size_t(c0)], *e = d - stride[axis];
            const float first = falls ? fallAt(axis, 0, row, k) : 0.0f, more = falls ? fallOf.by[axis][0] : 0.0f;
            for (int i = 0; i < sx; i += 4) {
                const F4 l = loadu(p + 2 * i), r = loadu(p + 2 * i + 4);
                F4 m = evens(l, r), w = odds(l, r);
                if (band < 250) {
                    if (const int in = reach4(bytes4(d + i), bytes4(e + i), band)) {
                        const F4 on = set(float(in & 1), float(in >> 1 & 1), float(in >> 2 & 1), float(in >> 3 & 1));
                        const F4 missing = on * max(eight - w, zero());
                        m += missing * loadu(dr + i);
                        w += missing;
                    }
                }
                const F4 old = maskz(w > zero(), m / max(w, splat(1e-12f)));
                storeu(p + 2 * i, ziplo(old, w));
                storeu(p + 2 * i + 4, ziphi(old, w));
                storeu(v + i, maskz(w > zero(), old + splat(first) + splat(more) * set(float(i), float(i + 1), float(i + 2), float(i + 3))));
            }
        }
    }, "liquid grains.toGridPass 3");
}

float Liquid::Data::fastest() {
    tops.assign(size_t(count / kChunk + 1), 0.0f);
    jobs->chunks(count, kChunk, [&](int chunk, int b, int e, int) {
        F4 m = zero();
        for (int a = b; a < e; ++a) m = max(m, abs(load(&grains[size_t(a)].u)));
        tops[size_t(chunk)] = hmax(m);
    }, "liquid grains.fastest");
    float top = 0;
    for (float t : tops) top = maxf(top, t);
    return top;
}

void Liquid::Data::toGrainsPass(float dt) {
    const int n = count, sxy = sx * sy;
    const F4 toCells = splat(dt / h), keep = splat(flip), shift = splat(0.5f);
    const Vec3 lo{float(kPad) + 1e-3f, float(kPad) + 1e-3f, float(kPad) + 1e-3f};
    const Vec3 hi{float(kPad + nx) - 1e-3f, float(kPad + ny) - 1e-3f, float(kPad + nz) - 1e-3f};
    const bool thinWalls = sweeps;
    if (thinWalls) { crushed.assign(size_t(n), 0); aim(); }
    const F4 least = set(lo.x, lo.y, lo.z, -1e30f), most = set(hi.x, hi.y, hi.z, 1e30f);
    jobs->chunks(n, kChunk / 4, [&](int, int b, int e, int) {
        const float *pu = pair[0].data(), *pv = pair[1].data(), *pw = pair[2].data();
        NearPlates plate;
        for (int a = b; a < e; ++a) {
            Grain& g = grains[size_t(a)];
            const Vec3 from{g.x, g.y, g.z};
            const F4 x = load(&g.x), own = load(&g.u), y = x - shift;
            const F4 ix = tofloat(trunc(x)), iy = tofloat(trunc(y));
            alignas(16) float f[4], m[4], fi[4], mi[4], d[4];
            store(f, x - ix); store(m, y - iy); store(fi, ix); store(mi, iy);
            // half the way ahead, at most a cell: there the flow is read that carries the particle
            const F4 half = clamp(own * toCells * shift, splat(-1.0f), splat(1.0f));
            store(d, half);
            const int ci = int(fi[0]), cj = int(fi[1]), ck = int(fi[2]), mx = int(mi[0]), my = int(mi[1]), mz = int(mi[2]);
            // rows of {value, change} of two faces; the sum over y and z, and its growth on the way ahead
            auto take = [&](const float* p, int c, float wy, float wz, F4& ahead) {
                const float* r = p + size_t(c) * 2;
                const F4 r00 = loadu(r), r10 = loadu(r + 2 * sx);
                r += 2 * sxy;
                const F4 r01 = loadu(r), r11 = loadu(r + 2 * sx);
                const F4 fy = splat(wy), fz = splat(wz), d0 = r10 - r00, d1 = r11 - r01;
                const F4 a0 = r00 + d0 * fy, gz = r01 + d1 * fy - a0;
                ahead = (d0 + (d1 - d0) * fz) * splat(d[1]) + gz * splat(d[2]);
                return a0 + gz * fz;
            };
            F4 to;
            if (const int c0 = ci + sx * cj + sxy * ck; (nearby[size_t(c0)] & 4) && nearOnly({g.x, g.y, g.z}, cellPlates[size_t(c0)], plate)) {
                Vec3 way;
                const Vec3 v = takeCut(g, a, cellPlates[size_t(c0)], plate, way);
                g.u = v.x; g.v = v.y; g.w = v.z;
                to = min(max(x + set(way.x, way.y, way.z, 0.0f) * toCells, least), most);
            } else {
            F4 au, av, aw, none = zero(), none2 = zero();
            F4 su = take(pu, ci + sx * my + sxy * mz, m[1], m[2], au);
            F4 sv = take(pv, mx + sx * cj + sxy * mz, f[1], m[2], av);
            F4 sw = take(pw, mx + sx * my + sxy * ck, m[1], f[2], aw);
            transpose(su, sv, sw, none);    // left value, left change, right value, right change, of the three directions
            transpose(au, av, aw, none2);
            const F4 fx = set(f[0], m[0], m[0], 0.0f);
            const F4 across = sw - su;
            const F4 pic = su + across * fx, change = sv + (none - sv) * fx;
            const F4 bent = pic + across * splat(d[0]) + au + (aw - au) * fx;
            store(&g.u, pic + keep * (own + change - pic));
            to = min(max(x + bent * toCells, least), most);
            }
            alignas(16) float q[4];
            store(q, to);
            int c = int(q[0]) + sx * int(q[1]) + sxy * int(q[2]);
            if (nearby[size_t(c)]) {
                Vec3 v{g.u, g.v, g.w};
                const Vec3 o = vmin(vmax(pushedOut({q[0], q[1], q[2]}, &v), lo), hi);
                g.u = v.x; g.v = v.y; g.w = v.z;
                q[0] = o.x; q[1] = o.y; q[2] = o.z;
                c = int(q[0]) + sx * int(q[1]) + sxy * int(q[2]);
            }
            if (thinWalls) {
                Vec3 v{g.u, g.v, g.w};
                bool stuck = false;
                const Vec3 o = mayMeet(x, load(q)) ? swept(from, {q[0], q[1], q[2]}, &v, stuck) : Vec3{q[0], q[1], q[2]};
                // squeezed between a body and the ground or a side it waits outside of the box, not in the wall; and if there is no room either, on the account
                g.u = v.x; g.v = v.y; g.w = v.z;
                const Vec3 beyond{0.9f, 0.9f, 0.9f}, p = vmin(vmax(o, lo - beyond), hi + beyond);
                if (stuck || ((p.x != o.x || p.y != o.y || p.z != o.z) && inHulls(p, 0))) crushed[size_t(a)] = 1;
                q[0] = p.x; q[1] = p.y; q[2] = p.z;
                c = int(q[0]) + sx * int(q[1]) + sxy * int(q[2]);
            }
            g.x = q[0]; g.y = q[1]; g.z = q[2];
            keys[size_t(a)] = c;
        }
    }, "liquid grains.toGrainsPass");
    keyed = true;
    if (thinWalls) dropCrushed();
}

}  // namespace d3::phys::dim3
