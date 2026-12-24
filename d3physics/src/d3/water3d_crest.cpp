// D3 Physics 3D: waves that break. A height field has one surface per column and cannot turn over; without a limit a front gets
// steeper from cell to cell until it stands as a wall or a spike. Real waves break long before that: a steady one at 30 degrees
// (Stokes). Here the surplus slides to the lower neighbour, in whole units, which only ever takes potential energy away.
// That water leaves a fast crest as a spray of drops is the idea of Chentanez and Mueller 2010, "Real-time simulation of
// large bodies of water with small scale details", https://matthias-research.github.io/pages/publications/hfFluid.pdf
#include <algorithm>
#include <cmath>

#include "d3/core/detmath.h"
#include "d3/core/simd.h"
#include "water3d_impl.h"

namespace d3::phys::dim3 {

using namespace d3::simd;

// Which rows of this tile have a front, inside or to the next tile, that is steeper than the limit. Bit j: row j.
uint32_t WaterSurface::Data::tooSteep(int t, int row, float drop) const {
    uint32_t rows = 0;
    const size_t up = size_t(stride);
    const F4 unit = splat(kMetre), most = splat(drop);
    for (int j = 0; j < kTile; ++j) {
        const size_t c0 = at(t * kTile, row * kTile + j);
        for (int i = 0; i < kTile; i += 4) {
            const size_t c = c0 + size_t(i);
            const auto y = [&](size_t q) { return tofloat(iloadu(b.data() + q) + iloadu(h.data() + q)) * unit + loadu(disp.data() + q); };
            const F4 here = y(c);
            if (any((abs(here - y(c + 1)) > most) | (abs(here - y(c + up)) > most))) { rows |= 1u << j; break; }
        }
    }
    return rows;
}

void WaterSurface::Data::breakCrests(const WaterParams& p) {
    const size_t up = size_t(stride), tiles = size_t(tx) * size_t(tz);
    // levelled to the limit, but only what is 4 % above it: the last hair takes most of the rounds
    const float drop = p.breakSlope * dx, most = 1.04f * drop, g = maxf(p.gravity, 0.0f);
    constexpr int kBlock = 4, kPerTile = kTile / kBlock, kRounds = 40;
    if (steep.size() != tiles) { steep.assign(tiles, 0); steep2.assign(tiles, 0); crestAt.assign(tiles, -1); }
    bool more = false;
    for (int row = 0; row < tz; ++row)
        for (int t = 0; t < tx; ++t) { const size_t q = size_t(row * tx + t); steep[q] = process[q] || active[q]; more = more || steep[q]; }
    int blocks = 0;
    // Pairs of cells, every one levelled exactly to the limit; what that does to the pairs beside it is for the next round.
    for (int round = 0; more && round < kRounds; ++round) {
        std::fill(steep2.begin(), steep2.end(), uint8_t(0));
        more = false;
        for (int row = 0; row < tz; ++row)
            for (int t = 0; t < tx; ++t) {
                const size_t tile = size_t(row * tx + t);
                if (!steep[tile]) continue;
                const uint32_t rows = tooSteep(t, row, most);
                if (!rows) continue;
                bool changed = false;
                for (int colour = 0; colour < 4; ++colour) {
                    const bool across = colour >= 2;
                    const size_t next = across ? up : 1;
                    for (int j = across ? colour & 1 : 0; j < kTile; j += across ? 2 : 1) {
                        if (!(rows >> j & 1)) continue;
                        for (int i = across ? 0 : colour & 1; i < kTile; i += across ? 1 : 2) {
                            const int ci = t * kTile + i, cj = row * kTile + j;
                            if (across ? cj + 1 >= nz : ci + 1 >= nx) continue;
                            const size_t c = at(ci, cj), n = c + next;
                            const float yc = surfaceUnits(c) + disp[c], yn = surfaceUnits(n) + disp[n], fall = std::fabs(yc - yn) - drop;
                            if (!(fall > most - drop)) continue;
                            const bool forward = yc > yn;
                            const size_t high = forward ? c : n, low = forward ? n : c;
                            // a ledge: water falls over it as steeply as it likes
                            if (h[high] <= 0 || b[low] >= kWall || float(b[high] - b[low]) * kMetre > drop) continue;
                            const int32_t move = std::min(h[high], int32_t(0.5f * fall * kUnits));
                            if (move <= 0) continue;
                            // speed of the falling water: what it had down the front and what the fall sets free
                            const float speed = maxf((across ? w[c] : u[c]) * (forward ? 1.0f : -1.0f), 0.0f), v = std::sqrt(speed * speed + g * fall);
                            const int32_t thrown = int32_t(float(move) * p.crestThrow * clampf(v - 1.0f, 0.0f, 1.0f));
                            h[high] -= move; h[low] += move - thrown;
                            changed = true;
                            if (thrown <= 0) continue;
                            if (crestAt[tile] < 0) {
                                crestAt[tile] = blocks;
                                blocks += kPerTile * kPerTile;
                                if (crestSums.size() < size_t(blocks)) crestSums.resize(size_t(blocks));
                                std::fill(crestSums.begin() + (blocks - kPerTile * kPerTile), crestSums.begin() + blocks, CrestSum{});
                            }
                            CrestSum& s = crestSums[size_t(crestAt[tile] + (j / kBlock) * kPerTile + i / kBlock)];
                            const double k = double(thrown), vs = double(forward ? v : -v);
                            s.units += thrown;
                            s.x += k * (double(ci) + (across ? 0.5 : 1.0)); s.z += k * (double(cj) + (across ? 1.0 : 0.5)); s.y += k * double(maxf(yc, yn));
                            s.vx += k * (across ? double(u[c]) : vs); s.vz += k * (across ? vs : double(w[c]));
                        }
                    }
                }
                if (!changed) continue;
                more = true;
                for (int dz = -1; dz <= 1; ++dz)
                    for (int dxx = -1; dxx <= 1; ++dxx) {
                        const int x = t + dxx, z = row + dz;
                        if (x < 0 || z < 0 || x >= tx || z >= tz) continue;
                        steep2[size_t(z * tx + x)] = 1;
                    }
                wakeTile(t * kTile, row * kTile);
                if (t + 1 < tx) wakeTile((t + 1) * kTile, row * kTile);
                if (row + 1 < tz) wakeTile(t * kTile, (row + 1) * kTile);
            }
        std::swap(steep, steep2);
    }
    if (blocks == 0) return;
    const int64_t least = int64_t(2e-5 / unitVolume()) + 1;   // 20 ml: less goes back at once
    for (size_t tile = 0; tile < tiles; ++tile) {
        if (crestAt[tile] < 0) continue;
        for (int q = 0; q < kPerTile * kPerTile; ++q) {
            const CrestSum& s = crestSums[size_t(crestAt[tile] + q)];
            if (s.units <= 0) continue;
            const double k = 1.0 / double(s.units);
            const int i = std::clamp(int(s.x * k), 0, nx - 1), j = std::clamp(int(s.z * k), 0, nz - 1);
            if (s.units < least || s.units > 2000000000) inflow -= s.units - giveSpread(i, j, s.units);
            else crests.push_back({{left() + s.x * k * double(dx), desc.origin.y + s.y * k, top() + s.z * k * double(dx)}, {float(s.vx * k), 0, float(s.vz * k)}, int32_t(s.units), float(kBlock) * dx});
        }
        crestAt[tile] = -1;
    }
}

void WaterSurface::Data::crestsToDrops() {
    for (size_t q = 0; q < crests.size(); ++q) {
        const CrestEvent& e = crests[q];
        const float size = det::cbrt(float(double(e.units) * unitVolume()));   // m, of a cube with that volume
        const int count = std::min(std::clamp(int(size * 40), 1, 6), desc.maxDrops - int(drops.size()));
        const float speed = std::sqrt(e.velocity.x * e.velocity.x + e.velocity.z * e.velocity.z), turn = speed > 0 ? 1 / speed : 0.0f;
        const Vec3 ahead{e.velocity.x * turn, 0, e.velocity.z * turn}, side{-ahead.z, 0, ahead.x};
        int32_t left = e.units;
        // They start on the crest itself, side by side, and none is faster than the crest was: no energy is added.
        for (int k = 0; k < count; ++k) {
            SprayDrop s;
            s.units = k + 1 < count ? e.units / count : left;
            left -= s.units;
            if (s.units <= 0) continue;
            const uint64_t seed = steps * 64 + q;
            const float a = noise01(seed, uint64_t(k) * 3), b2 = noise01(seed, uint64_t(k) * 3 + 1), r = noise01(seed, uint64_t(k) * 3 + 2), v = speed * (0.6f + 0.4f * a);
            const Vec3 way = normalize(ahead + side * (0.5f * b2 - 0.25f) + Vec3{0, 0.6f * r, 0});
            s.radius = det::cbrt(float(double(s.units) * unitVolume() * 0.2387324146));
            s.position = moved(e.position, side * (e.width * ((float(k) + 0.5f) / float(count) - 0.5f)));
            s.velocity = way * v;
            drops.push_back(s);
        }
        if (left > 0) { int i, j; inflow -= left - (cellOf(e.position.x, e.position.z, i, j) ? giveSpread(i, j, left) : 0); }
    }
    crests.clear();
}

}  // namespace d3::phys::dim3
