#include "d3/physics/d3/hotvolume.h"

#include <algorithm>
#include <cmath>
#include <vector>

#include "d3/core/detmath.h"

namespace d3::phys::dim3 {

namespace {

constexpr float kWide = 1.45f;   // reach of the kernel over the radius of the parcel

struct Group { bool used = false; Vec3 lo, hi; int count = 0; };
struct Was { bool used = false; Vec3 middle, drift; };
float reachOf(const HotPuff& p) { return kWide * p.radius * (p.stretch > 1.05f ? det::pow(p.stretch, 0.6667f) : 1.0f); }

}  // namespace

struct HotVolumes::Data {
    int boxes = 0, most = 0, side = 0;
    std::vector<HotBox> box;
    std::vector<std::vector<uint8_t>> matter, light;
    std::vector<Was> was;
    std::vector<int> group;
    std::vector<Group> groups;
    std::vector<float> field;    // 7 a cell: soot, soil, droplets, sums for temperature, flame, age; all of the extinction
    std::vector<float> deep;     // two layers of optical depth, towards the sun and the sky

    void fill(int n, const HotPuff* puffs, int count, Vec3 sun, int group);
};

HotVolumes::HotVolumes(int maxBoxes, int maxCells) : d_(new Data) {
    Data& d = *d_;
    d.most = std::clamp(maxBoxes, 1, 8);
    d.side = std::clamp(maxCells, 8, 128);
    const size_t all = size_t(d.side) * size_t(d.side) * size_t(d.side);
    d.box.resize(size_t(d.most));
    d.was.resize(size_t(d.most));
    d.matter.resize(size_t(d.most));
    d.light.resize(size_t(d.most));
    for (int i = 0; i < d.most; ++i) { d.matter[size_t(i)].resize(all * 4); d.light[size_t(i)].resize(all * 4); }
    d.field.resize(all * 7);
    d.deep.resize(size_t(d.side) * size_t(d.side) * 4);
    d.group.reserve(4096);
    d.groups.resize(32);
}
HotVolumes::~HotVolumes() = default;
int HotVolumes::count() const { return d_->boxes; }
const HotBox& HotVolumes::box(int i) const { return d_->box[size_t(i)]; }
const uint8_t* HotVolumes::matter(int i) const { return d_->matter[size_t(i)].data(); }
const uint8_t* HotVolumes::light(int i) const { return d_->light[size_t(i)].data(); }

int HotVolumes::build(const HotPuff* puffs, int count, Vec3 sun, int cells, float dt) {
    Data& d = *d_;
    cells = std::clamp(cells, 8, d.side);
    count = std::min(count, 4096);
    // ---- parcels that lie close together share a box; when there are too many boxes the nearest two become one
    d.group.assign(size_t(count), -1);
    for (Group& g : d.groups) g = Group{};
    auto gap = [](const Group& a, const Group& b) {
        float s = 0;
        for (int i = 0; i < 3; ++i) { const float al = (&a.lo.x)[i], ah = (&a.hi.x)[i], bl = (&b.lo.x)[i], bh = (&b.hi.x)[i], x = maxf(0, maxf(bl - ah, al - bh)); s += x * x; }
        return s;
    };
    auto join = [&](int a, int b) {
        Group& g = d.groups[size_t(a)];
        const Group& h = d.groups[size_t(b)];
        g.lo = vmin(g.lo, h.lo); g.hi = vmax(g.hi, h.hi); g.count += h.count;
        for (int& k : d.group) if (k == b) k = a;
        d.groups[size_t(b)] = Group{};
    };
    for (int i = 0; i < count; ++i) {
        const HotPuff& p = puffs[i];
        if (!(p.extinction * p.fade > 0) || !(p.radius > 0)) continue;
        const float r = reachOf(p);
        Group one;
        one.used = true; one.count = 1;
        one.lo = {p.x - r, p.y - r, p.z - r}; one.hi = {p.x + r, p.y + r, p.z + r};
        int at = -1, spare = -1;
        float best = 1e30f;
        for (int k = 0; k < int(d.groups.size()); ++k) {
            if (!d.groups[size_t(k)].used) { if (spare < 0) spare = k; continue; }
            const float s = gap(d.groups[size_t(k)], one);
            if (s < best) { best = s; at = k; }
        }
        if (at >= 0 && (best < 1.0f || spare < 0)) { Group& g = d.groups[size_t(at)]; g.lo = vmin(g.lo, one.lo); g.hi = vmax(g.hi, one.hi); ++g.count; d.group[size_t(i)] = at; }
        else { d.groups[size_t(spare)] = one; d.group[size_t(i)] = spare; }
    }
    for (;;) {
        int n = 0, a = -1, b = -1;
        float best = 1e30f;
        for (int i = 0; i < int(d.groups.size()); ++i) if (d.groups[size_t(i)].used) {
            ++n;
            for (int j = i + 1; j < int(d.groups.size()); ++j) if (d.groups[size_t(j)].used) { const float s = gap(d.groups[size_t(i)], d.groups[size_t(j)]); if (s < best) { best = s; a = i; b = j; } }
        }
        if (a < 0 || (n <= d.most && best > 0)) break;
        join(a, b);
    }
    // ---- one box after the other
    std::vector<Was>& was = d.was;
    Was now[8];
    d.boxes = 0;
    for (int k = 0; k < int(d.groups.size()); ++k) {
        const Group& g = d.groups[size_t(k)];
        if (!g.used) continue;
        const int n = d.boxes++;
        HotBox& o = d.box[size_t(n)];
        o = HotBox{};
        const Vec3 whole = g.hi - g.lo;
        // cells grow in steps and their corners stay on a lattice of their own size, or everything would swim
        float cell = 0.08f;
        const float need = maxf(whole.x, maxf(whole.y, whole.z)) / float(cells - 2);
        while (cell < need && cell < 1e4f) cell *= 1.189207f;
        o.cell = cell;
        const float* lo = &g.lo.x;
        const float* hi = &g.hi.x;
        for (int i = 0; i < 3; ++i) {
            (&o.x)[i] = std::floor(lo[i] / cell) * cell;
            (&o.nx)[i] = float(std::clamp((int(std::ceil((hi[i] - (&o.x)[i]) / cell)) + 1 + 3) / 4 * 4, 8, std::max(8, cells / 4 * 4)));
        }
        // ---- its middle, size and drift
        double w = 0, x = 0, y = 0, z = 0, xx = 0, vx = 0, vy = 0, vz = 0, age = 0, soil = 0, mist = 0, shade = 0;
        for (int i = 0; i < count; ++i) if (d.group[size_t(i)] == k) {
            const HotPuff& p = puffs[i];
            const double m = double(p.extinction) * double(p.radius) * double(p.radius) * double(p.radius) * double(p.fade);
            w += m; x += m * double(p.x); y += m * double(p.y); z += m * double(p.z);
            vx += m * double(p.vx); vy += m * double(p.vy); vz += m * double(p.vz); age += m * double(p.age); soil += m * double(p.soil); mist += m * double(p.mist); shade += m * double(p.soil) * double(p.shade);
            o.hot = maxf(o.hot, p.temperature);
        }
        const double inv = 1 / std::max(w, 1e-30);
        x *= inv; y *= inv; z *= inv;
        for (int i = 0; i < count; ++i) if (d.group[size_t(i)] == k) {
            const HotPuff& p = puffs[i];
            const double m = double(p.extinction) * double(p.radius) * double(p.radius) * double(p.radius) * double(p.fade), a = double(p.x) - x, b = double(p.y) - y, c = double(p.z) - z;
            xx += m * (a * a + b * b + c * c + 0.6 * double(p.radius) * double(p.radius));
        }
        o.cx = float(x); o.cy = float(y); o.cz = float(z); o.size = std::sqrt(float(xx * inv));
        o.vx = float(vx * inv); o.vy = float(vy * inv); o.vz = float(vz * inv); o.age = float(age * inv);
        o.shade = soil > 1e-30 ? float(shade / soil) : 0.5f; o.soil = float(soil * inv); o.mist = float(mist * inv); o.soot = 1 - o.soil - o.mist;
        int last = -1;
        float near = 16;
        for (int i = 0; i < d.most; ++i) if (was[size_t(i)].used) { const float s = lengthSq(was[size_t(i)].middle - Vec3{o.cx, o.cy, o.cz}); if (s < near) { near = s; last = i; } }
        Was& m = now[n];
        m.used = true;
        m.middle = {o.cx, o.cy, o.cz};
        if (last >= 0) m.drift = was[size_t(last)].drift + Vec3{o.vx, o.vy, o.vz} * dt - (m.middle - was[size_t(last)].middle);
        o.driftX = m.drift.x; o.driftY = m.drift.y; o.driftZ = m.drift.z;
        d.fill(n, puffs, count, sun, k);
    }
    for (int i = 0; i < d.most; ++i) was[size_t(i)] = i < d.boxes ? now[i] : Was{};
    return d.boxes;
}

void HotVolumes::Data::fill(int n, const HotPuff* puffs, int count, Vec3 sun, int k) {
    HotBox& o = box[size_t(n)];
    const int nx = int(o.nx), ny = int(o.ny), nz = int(o.nz);
    const size_t all = size_t(nx) * size_t(ny) * size_t(nz);
    std::fill(field.begin(), field.begin() + std::ptrdiff_t(all * 7), 0.0f);
    const float inv = 1 / o.cell;
    for (int i = 0; i < count; ++i) {
        if (group[size_t(i)] != k) continue;
        const HotPuff& p = puffs[i];
        const float a = maxf(kWide * p.radius, 1.25f * o.cell), r3 = p.radius / a;
        const float top = p.extinction * p.fade * 4.375f * r3 * r3 * r3;   // the same amount in a softer ball: 4.375 = (4 pi / 3) / (32 pi / 105)
        float along = 1, thick = 1;
        Vec3 way{0, 1, 0};
        if (p.stretch > 1.05f) {
            const float s = det::cbrt(p.stretch), fast = p.vx * p.vx + p.vy * p.vy + p.vz * p.vz;
            if (fast > 0.01f) { way = Vec3{p.vx, p.vy, p.vz} * (1 / std::sqrt(fast)); along = 1 / (s * s); thick = s; }
        }
        const float reach = a / along * inv, across = 1 / (a * a) * thick * thick, extra = along * along / (a * a) - across;
        const float px = (p.x - o.x) * inv - 0.5f, py = (p.y - o.y) * inv - 0.5f, pz = (p.z - o.z) * inv - 0.5f;
        const int x0 = std::max(0, int(std::ceil(px - reach))), x1 = std::min(nx - 1, int(std::floor(px + reach)));
        const int y0 = std::max(0, int(std::ceil(py - reach))), y1 = std::min(ny - 1, int(std::floor(py + reach)));
        const int z0 = std::max(0, int(std::ceil(pz - reach))), z1 = std::min(nz - 1, int(std::floor(pz + reach)));
        const float soil = p.soil, mist = p.mist, soot = 1 - soil - mist, warm = p.temperature, young = det::exp(-0.5f * p.age);
        for (int z = z0; z <= z1; ++z) for (int y = y0; y <= y1; ++y) {
            float* c = &field[(size_t(z) * size_t(ny) + size_t(y)) * size_t(nx) * 7 + size_t(x0) * 7];
            const float dy = (float(y) - py) * o.cell, dz = (float(z) - pz) * o.cell;
            for (int x = x0; x <= x1; ++x, c += 7) {
                const float dx = (float(x) - px) * o.cell, on = dx * way.x + dy * way.y + dz * way.z;
                const float u = (dx * dx + dy * dy + dz * dz) * across + on * on * extra;
                if (u >= 1) continue;
                const float e = top * (1 - u) * (1 - u);
                c[0] += e * soot; c[1] += e * soil; c[2] += e * mist; c[3] += e * warm; c[4] += e * p.flame; c[5] += e * young; c[6] += e;
            }
        }
    }
    double sum = 0, squares = 0;
    for (size_t c = 0; c < all; ++c) { const double e = double(field[c * 7 + 6]); sum += e; squares += e * e; }
    o.thick = float(squares / std::max(sum, 1e-30));
    // ---- light from above, layer by layer. The way through a layer is cell / sun.y long and moves sideways.
    const size_t layer = size_t(nx) * size_t(nz);
    float* sunNow = deep.data();
    float* sunNext = sunNow + layer;
    float* skyNow = sunNext + layer;
    float* skyNext = skyNow + layer;
    std::fill(deep.begin(), deep.begin() + std::ptrdiff_t(layer * 4), 0.0f);
    const float sy = maxf(sun.y, 0.15f), mx = sun.x / sy, mz = sun.z / sy, longer = o.cell * std::sqrt(1 + mx * mx + mz * mz);
    uint8_t* A = matter[size_t(n)].data();
    uint8_t* B = light[size_t(n)].data();
    auto byte = [](float v) { return uint8_t(minf(maxf(v, 0.0f), 1.0f) * 255 + 0.5f); };
    const int ix = int(std::floor(mx)), iz = int(std::floor(mz));
    const float fx = mx - float(ix), fz = mz - float(iz);
    for (int y = ny - 1; y >= 0; --y) {
        auto old = [&](const float* v, int x, int z) { return x < 0 || z < 0 || x >= nx || z >= nz ? 0.0f : v[size_t(z) * size_t(nx) + size_t(x)]; };
        for (int z = 0; z < nz; ++z) for (int x = 0; x < nx; ++x) {
            const size_t c = (size_t(z) * size_t(ny) + size_t(y)) * size_t(nx) + size_t(x), l = size_t(z) * size_t(nx) + size_t(x);
            const float* f = &field[c * 7];
            const float e = f[6];
            const float s = (old(sunNow, x + ix, z + iz) * (1 - fx) + old(sunNow, x + ix + 1, z + iz) * fx) * (1 - fz) + (old(sunNow, x + ix, z + iz + 1) * (1 - fx) + old(sunNow, x + ix + 1, z + iz + 1) * fx) * fz;
            const float h = 0.4f * old(skyNow, x, z) + 0.15f * (old(skyNow, x - 1, z) + old(skyNow, x + 1, z) + old(skyNow, x, z - 1) + old(skyNow, x, z + 1));
            sunNext[l] = s + e * longer;
            skyNext[l] = h + e * o.cell;
            uint8_t* a = A + c * 4;
            uint8_t* b = B + c * 4;
            if (e > 1e-5f) {
                const float w = 1 / e;
                a[0] = byte(std::sqrt(f[0] / kDense)); a[1] = byte(std::sqrt(f[1] / kDense)); a[2] = byte(std::sqrt(f[2] / kDense));
                a[3] = byte((f[3] * w - 600) / 2000);
                b[2] = byte(f[4] * w); b[3] = byte(f[5] * w);
            } else { a[0] = a[1] = a[2] = a[3] = b[2] = b[3] = 0; }
            b[0] = byte(1 / (1 + s + 0.5f * e * longer)); b[1] = byte(1 / (1 + h + 0.5f * e * o.cell));
        }
        std::swap(sunNow, sunNext);
        std::swap(skyNow, skyNext);
    }
}

}  // namespace d3::phys::dim3
