#include "d3/physics/d3/matter_surface3d.h"

#include <algorithm>
#include <cmath>

#include "d3/core/hash.h"
#include "d3/core/jobs.h"
#include "particles3d_impl.h"
#include "simd_more.h"

namespace d3::phys::dim3 {
using namespace d3::simd;
namespace {
Jobs& alone() { static Jobs one(1); return one; }
// Eigenvectors of a symmetric matrix by Jacobi rotations; only + - * / sqrt, so the same bits everywhere.
void eigen(float a[3][3], float v[3][3]) {
    for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) v[i][j] = i == j ? 1.0f : 0.0f;
    for (int sweep = 0; sweep < 5; ++sweep)
        for (int p = 0; p < 2; ++p) for (int q = p + 1; q < 3; ++q) {
            if (std::fabs(a[p][q]) < 1e-9f * (std::fabs(a[p][p]) + std::fabs(a[q][q])) || a[p][q] == 0) continue;
            const float th = (a[q][q] - a[p][p]) / (2 * a[p][q]), t = (th >= 0 ? 1.0f : -1.0f) / (std::fabs(th) + std::sqrt(th * th + 1));
            const float c = 1 / std::sqrt(t * t + 1), s = t * c;
            for (int k = 0; k < 3; ++k) { const float x = a[k][p], y = a[k][q]; a[k][p] = c * x - s * y; a[k][q] = s * x + c * y; }
            for (int k = 0; k < 3; ++k) { const float x = a[p][k], y = a[q][k]; a[p][k] = c * x - s * y; a[q][k] = s * x + c * y; }
            for (int k = 0; k < 3; ++k) { const float x = v[k][p], y = v[k][q]; v[k][p] = c * x - s * y; v[k][q] = s * x + c * y; }
        }
}
}  // namespace

template <class F> void MatterSurface::near(Vec3 p, F&& visit) const {
    const int x = int(p.x / reach_), y = int(p.y / reach_), z = int(p.z / reach_);
    for (int k = std::max(0, z - 1); k <= std::min(bz_ - 1, z + 1); ++k)
        for (int j = std::max(0, y - 1); j <= std::min(by_ - 1, y + 1); ++j) {
            const size_t row = size_t(bx_) * (size_t(j) + size_t(by_) * size_t(k));
            for (int32_t i = bins_[row + size_t(std::max(0, x - 1))]; i < bins_[row + size_t(std::min(bx_ - 1, x + 1)) + 1]; ++i) {
                const Vec3 d = raw_[size_t(i)] - p;
                const float r2 = lengthSq(d);
                if (r2 < reach_ * reach_) visit(d, r2);
            }
        }
}

void MatterSurface::update(const ParticleMatter& from, int matter) {
    const ParticleMatter::Data& d = from.data();
    jobs_ = d.jobs;
    spacing_ = d.desc.spacing;
    vertices_.clear(); normals_.clear(); indices_.clear(); ellipsoids_.clear();
    const float gap = d.desc.spacing;
    auto sound = [](float v, float low, float high, float other) { return v >= low && v <= high ? v : other; };
    reach_ = gap * sound(params.reach, 1, 4, 2.2f);
    radius_ = gap * sound(params.radius, 0.1f, 2, 0.9f);
    cell_ = gap * sound(params.cell, 0.2f, 4, 0.75f);
    const float smooth = sound(params.smooth, 0, 1, 0.6f);
    Vec3 lo{1e30f, 1e30f, 1e30f}, hi = lo * -1.0f;
    int count = 0;
    for (int i = 0; i < d.n; ++i) {
        const size_t p = size_t(i);
        if (matter >= 0 && d.mat[p] != matter) continue;
        lo = {minf(lo.x, d.x[p]), minf(lo.y, d.y[p]), minf(lo.z, d.z[p])};
        hi = {maxf(hi.x, d.x[p]), maxf(hi.y, d.y[p]), maxf(hi.z, d.z[p])};
        ++count;
    }
    raw_.resize(size_t(count)); centres_.resize(size_t(count)); who_.resize(size_t(count)); order_.resize(size_t(count));
    if (!count) { nx_ = ny_ = nz_ = stride_ = 0; field_.clear(); return; }
    const double most = double(std::clamp(params.maxNodes, 1000, 200000000));
    auto nodes = [&](float c) {
        const float edge = reach_ + 1.5f * c;
        nx_ = int(minf(1e6f, (hi.x - lo.x + 2 * edge) / c)) + 2; ny_ = int(minf(1e6f, (hi.y - lo.y + 2 * edge) / c)) + 2; nz_ = int(minf(1e6f, (hi.z - lo.z + 2 * edge) / c)) + 2;
        return double(nx_) * ny_ * nz_;
    };
    while (nodes(cell_) > most) cell_ *= 1.1f;
    const float edge = reach_ + 1.5f * cell_;
    const Vec3 corner = lo - Vec3{edge, edge, edge};
    origin_ = moved(d.desc.origin, corner);
    stride_ = (nx_ + 7) & ~3;  // room for a whole batch behind the last node
    // ---- into bins
    auto binsFor = [&](int nodesAlong) { return int(float(nodesAlong) * cell_ / reach_) + 1; };
    bx_ = binsFor(nx_); by_ = binsFor(ny_); bz_ = binsFor(nz_);
    bins_.assign(size_t(bx_) * size_t(by_) * size_t(bz_) + 1, 0);
    auto binOf = [&](Vec3 p) { return size_t(int(p.x / reach_)) + size_t(bx_) * (size_t(int(p.y / reach_)) + size_t(by_) * size_t(int(p.z / reach_))); };
    for (int i = 0, k = 0; i < d.n; ++i) {
        const size_t p = size_t(i);
        if (matter >= 0 && d.mat[p] != matter) continue;
        centres_[size_t(k)] = Vec3{d.x[p], d.y[p], d.z[p]} - corner;
        ++bins_[binOf(centres_[size_t(k)])];
        order_[size_t(k++)] = i;
    }
    int32_t sum = 0;
    for (int32_t& b : bins_) { const int32_t c = b; b = sum; sum += c; }
    for (int k = 0; k < count; ++k) { const int32_t at = bins_[binOf(centres_[size_t(k)])]++; raw_[size_t(at)] = centres_[size_t(k)]; who_[size_t(at)] = order_[size_t(k)]; }
    for (size_t b = bins_.size() - 1; b > 0; --b) bins_[b] = bins_[b - 1];
    bins_[0] = 0;
    Jobs& jobs = jobs_ ? *jobs_ : alone();
    // ---- smoothed centres: noise of a few per cent of a spacing would show as bumps
    jobs.chunks(count, 256, [&](int, int b, int e, int) {
        const float inv = 1 / reach_;
        for (int i = b; i < e; ++i) {
            Vec3 mean;
            float all = 0;
            near(raw_[size_t(i)], [&](Vec3 r, float r2) { const float q = std::sqrt(r2) * inv, k = 1 - q * q * q; mean += r * k; all += k; });
            centres_[size_t(i)] = raw_[size_t(i)] + mean * (smooth / all);  // it is its own neighbour: all >= 1
        }
    });
    // ---- the field. A centre moves less than reach, so it is looked for two bins around.
    const size_t layer = size_t(stride_) * size_t(ny_), total = layer * size_t(nz_);
    field_.resize(total);
    sums_.resize(total * 4);
    jobs.chunks(nz_, 4, [&](int, int zb, int ze, int) {
        float* s = sums_.data();
        std::fill(s + size_t(zb) * layer * 4, s + size_t(ze) * layer * 4, 0.0f);
        const int b0 = std::max(0, int(float(zb) * cell_ / reach_) - 2), b1 = std::min(bz_ - 1, int(float(ze) * cell_ / reach_) + 2);
        const size_t plane = size_t(bx_) * size_t(by_);
        const float ic = 1 / cell_, r2 = reach_ * reach_;
        const F4 one = splat(1.0f), inv = splat(1 / r2), c4 = splat(cell_), lane = set(0, 1, 2, 3);
        for (int32_t i = bins_[size_t(b0) * plane]; i < bins_[size_t(b1 + 1) * plane]; ++i) {
            const Vec3 p = centres_[size_t(i)];
            const int z0 = std::max(zb, int((p.z - reach_) * ic) + 1), z1 = std::min(ze - 1, int((p.z + reach_) * ic));
            const int y0 = std::max(0, int((p.y - reach_) * ic) + 1), y1 = std::min(ny_ - 1, int((p.y + reach_) * ic));
            for (int z = z0; z <= z1; ++z) for (int y = y0; y <= y1; ++y) {
                const float dy = p.y - float(y) * cell_, dz = p.z - float(z) * cell_, left = r2 - dy * dy - dz * dz;
                if (left <= 0) continue;
                const float half = std::sqrt(left);
                const int x0 = std::max(0, int((p.x - half) * ic) + 1), x1 = std::min(nx_ - 1, int((p.x + half) * ic));
                const F4 yy = splat(dy), zz = splat(dz), rest = splat(dy * dy + dz * dz);
                float* row = s + (layer * size_t(z) + size_t(stride_) * size_t(y)) * 4;
                for (int x = x0; x <= x1; x += 4) {
                    const F4 dx = splat(p.x - float(x) * cell_) - lane * c4;
                    const F4 u = max(zero(), one - (dx * dx + rest) * inv), k = u * u * u;
                    const F4 kx = k * dx, ky = k * yy, kz = k * zz;
                    float* o = row + size_t(x) * 4;  // four numbers per node
                    const F4 a = ziplo(k, ky), b = ziplo(kx, kz), c = ziphi(k, ky), e = ziphi(kx, kz);
                    storeu(o, loadu(o) + ziplo(a, b)); storeu(o + 4, loadu(o + 4) + ziphi(a, b));
                    storeu(o + 8, loadu(o + 8) + ziplo(c, e)); storeu(o + 12, loadu(o + 12) + ziphi(c, e));
                }
            }
        }
        for (size_t q = size_t(zb) * layer; q < size_t(ze) * layer; ++q) {
            const float w = s[q * 4];
            if (!(w > 1e-6f)) { field_[q] = reach_; continue; }
            const Vec3 off = Vec3{s[q * 4 + 1], s[q * 4 + 2], s[q * 4 + 3]} * (1 / w);
            // where the kernel fades out the mean jumps about: fade to outside
            field_[q] = length(off) - radius_ * minf(1, 20 * w);
        }
    });
}

float MatterSurface::distance(const DVec3& point) const {
    if (field_.empty()) return 1e30f;
    const Vec3 p = between(origin_, point) * (1 / cell_);
    if (!(p.x >= 0 && p.y >= 0 && p.z >= 0 && p.x < float(nx_ - 1) && p.y < float(ny_ - 1) && p.z < float(nz_ - 1))) return reach_;
    const int x = int(p.x), y = int(p.y), z = int(p.z);
    const float fx = p.x - float(x), fy = p.y - float(y), fz = p.z - float(z);
    const size_t s = size_t(stride_), layer = s * size_t(ny_), at = size_t(x) + s * size_t(y) + layer * size_t(z);
    auto along = [&](size_t q) { return field_[q] + (field_[q + 1] - field_[q]) * fx; };
    const float a = along(at), b = along(at + s), c = along(at + layer), e = along(at + layer + s);
    const float low = a + (b - a) * fy, high = c + (e - c) * fy;
    return low + (high - low) * fz;
}

void MatterSurface::buildMesh() {
    vertices_.clear(); normals_.clear(); indices_.clear();
    if (field_.empty()) return;
    const size_t s = size_t(stride_), layer = s * size_t(ny_);
    // A vertex belongs to the edge from a node in one of 7 directions (bits x, y, z). Two layers of nodes are kept.
    edges_.assign(layer * 7 * 2, -1);
    auto gradient = [&](int x, int y, int z) {
        const size_t q = size_t(x) + s * size_t(y) + layer * size_t(z);
        auto slope = [&](int at, int most, size_t step) { return (at + 1 < most ? field_[q + step] : field_[q]) - (at > 0 ? field_[q - step] : field_[q]); };
        return Vec3{slope(x, nx_, 1), slope(y, ny_, s), slope(z, nz_, layer)};
    };
    static constexpr int kPath[6][4] = {{0, 1, 3, 7}, {0, 2, 6, 7}, {0, 4, 5, 7}, {0, 5, 1, 7}, {0, 3, 2, 7}, {0, 6, 4, 7}};  // all right-handed
    // two inside: p, q | r, s in even order
    static constexpr int kPairs[6][4] = {{0, 1, 2, 3}, {0, 2, 3, 1}, {0, 3, 1, 2}, {1, 2, 0, 3}, {1, 3, 2, 0}, {2, 3, 0, 1}};
    static constexpr int kSingle[4][4] = {{0, 1, 2, 3}, {1, 0, 3, 2}, {2, 0, 1, 3}, {3, 0, 2, 1}};
    for (int z = 0; z + 1 < nz_; ++z) {
        if (z) std::fill(edges_.begin() + std::ptrdiff_t(layer * 7 * size_t((z + 1) & 1)), edges_.begin() + std::ptrdiff_t(layer * 7 * (size_t((z + 1) & 1) + 1)), -1);
        for (int y = 0; y + 1 < ny_; ++y) for (int x = 0; x + 1 < nx_; ++x) {
            const size_t q = size_t(x) + s * size_t(y) + layer * size_t(z);
            const float f[8] = {field_[q], field_[q + 1], field_[q + s], field_[q + s + 1], field_[q + layer], field_[q + layer + 1], field_[q + layer + s], field_[q + layer + s + 1]};
            int in = 0;
            for (int k = 0; k < 8; ++k) in |= int(f[k] < 0) << k;
            if (in == 0 || in == 255) continue;
            auto vertex = [&](int a, int b) {
                const int base = a & b, dir = a ^ b, end = a | b;
                const int bx = x + (base & 1), by = y + (base >> 1 & 1), bz = z + (base >> 2);
                int32_t& known = edges_[(layer * size_t(bz & 1) + s * size_t(by) + size_t(bx)) * 7 + size_t(dir - 1)];
                if (known >= 0) return uint32_t(known);
                const float t = clampf(f[base] / (f[base] - f[end]), 0.01f, 0.99f);  // no needles of zero length
                const Vec3 way{float(dir & 1), float(dir >> 1 & 1), float(dir >> 2)};
                known = int32_t(vertices_.size());
                vertices_.push_back((Vec3{float(bx), float(by), float(bz)} + way * t) * cell_);
                const Vec3 g0 = gradient(bx, by, bz), g1 = gradient(x + (end & 1), y + (end >> 1 & 1), z + (end >> 2)), g = g0 * (1 - t) + g1 * t;
                const float len = length(g);
                normals_.push_back(len > 0 ? g * (1 / len) : Vec3{0, 1, 0});
                return uint32_t(known);
            };
            auto face = [&](uint32_t a, uint32_t b, uint32_t c) { indices_.push_back(a); indices_.push_back(b); indices_.push_back(c); };
            for (const int* tet : kPath) {
                int mask = 0;
                for (int k = 0; k < 4; ++k) mask |= (in >> tet[k] & 1) << k;
                if (mask == 0 || mask == 15) continue;
                const int size = (mask & 1) + (mask >> 1 & 1) + (mask >> 2 & 1) + (mask >> 3);
                if (size == 2) {
                    const int* o = nullptr;
                    for (const int* c : kPairs) if (mask == (1 << c[0] | 1 << c[1])) o = c;
                    const uint32_t pr = vertex(tet[o[0]], tet[o[2]]), ps = vertex(tet[o[0]], tet[o[3]]), qs = vertex(tet[o[1]], tet[o[3]]), qr = vertex(tet[o[1]], tet[o[2]]);
                    face(pr, ps, qs); face(pr, qs, qr);
                } else {
                    const int alone1 = size == 1 ? mask : 15 ^ mask;
                    const int* o = kSingle[alone1 == 1 ? 0 : alone1 == 2 ? 1 : alone1 == 4 ? 2 : 3];
                    const uint32_t a = vertex(tet[o[0]], tet[o[1]]), b = vertex(tet[o[0]], tet[o[2]]), c = vertex(tet[o[0]], tet[o[3]]);
                    if (size == 1) face(a, b, c); else face(a, c, b);
                }
            }
        }
    }
}

void MatterSurface::buildEllipsoids() {
    ellipsoids_.resize(raw_.size());
    Jobs& jobs = jobs_ ? *jobs_ : alone();
    const float flat = clampf(params.flatness, 1, 100), ball = 0.62035f * spacing_;  // 4/3 pi r^3 = one particle
    jobs.chunks(int(raw_.size()), 128, [&](int, int b, int e, int) {
        for (int i = b; i < e; ++i) {
            const size_t p = size_t(i);
            MatterEllipsoid& o = ellipsoids_[p];
            o.centre = centres_[p]; o.index = who_[p];
            Vec3 mean;
            float all = 0, m[6] = {};
            int count = 0;
            near(raw_[p], [&](Vec3 r, float r2) {
                const float q = std::sqrt(r2) / reach_, k = 1 - q * q * q;
                mean += r * k; all += k; ++count;
                m[0] += k * r.x * r.x; m[1] += k * r.y * r.y; m[2] += k * r.z * r.z; m[3] += k * r.x * r.y; m[4] += k * r.x * r.z; m[5] += k * r.y * r.z;
            });
            mean = mean * (1 / all);
            for (float& v : m) v /= all;
            float a[3][3] = {{m[0] - mean.x * mean.x, m[3] - mean.x * mean.y, m[4] - mean.x * mean.z}, {0, m[1] - mean.y * mean.y, m[5] - mean.y * mean.z}, {0, 0, m[2] - mean.z * mean.z}}, v[3][3];
            a[1][0] = a[0][1]; a[2][0] = a[0][2]; a[2][1] = a[1][2];
            eigen(a, v);
            float size[3] = {1, 1, 1};
            int order[3] = {0, 1, 2};
            if (count > 6) {  // a few drops tell nothing about a direction
                for (int k = 0; k < 3; ++k) size[k] = std::sqrt(maxf(0, a[k][k]));
                std::stable_sort(order, order + 3, [&](int l, int r) { return size[l] > size[r]; });
                const float least = size[order[0]] / flat;
                for (float& l : size) l = maxf(l, least);
                if (!(size[0] * size[1] * size[2] > 0)) size[0] = size[1] = size[2] = 1;
            }
            // the same volume for all: that of a particle. Cube root by Newton from the mean, which is close above.
            const float cube = size[0] * size[1] * size[2];
            float root = (size[0] + size[1] + size[2]) * (1.0f / 3);
            for (int k = 0; k < 8; ++k) root -= (root * root * root - cube) / (3 * root * root);
            for (int k = 0; k < 3; ++k) { const int c = order[k]; o.axis[k] = Vec3{v[0][c], v[1][c], v[2][c]} * (ball * size[c] / root); }
        }
    });
}

size_t MatterSurface::memoryBytes() const {
    return sizeof *this + (field_.capacity() + sums_.capacity() + who_.capacity() + bins_.capacity() + edges_.capacity() + order_.capacity() + indices_.capacity()) * 4 +
           (raw_.capacity() + centres_.capacity() + vertices_.capacity() + normals_.capacity()) * sizeof(Vec3) + ellipsoids_.capacity() * sizeof(MatterEllipsoid);
}
uint64_t MatterSurface::stateHash() const {
    StateHash h;
    for (int z = 0; z < nz_; ++z) for (int y = 0; y < ny_; ++y) for (int x = 0; x < nx_; ++x) h.f32(field_[size_t(x) + size_t(stride_) * (size_t(y) + size_t(ny_) * size_t(z))]);
    for (const Vec3& v : vertices_) { h.f32(v.x); h.f32(v.y); h.f32(v.z); }
    for (uint32_t i : indices_) h.u32(i);
    for (const MatterEllipsoid& e : ellipsoids_) for (const Vec3& v : e.axis) { h.f32(v.x); h.f32(v.y); h.f32(v.z); }
    return h.value();
}

}  // namespace d3::phys::dim3
