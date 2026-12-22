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

// Open addressing over a sorted list of places; `slots` holds numbers of the list or -1.
size_t mix(int x, int y, int z) { return size_t(uint32_t(x) * 73856093u ^ uint32_t(y) * 19349663u ^ uint32_t(z) * 83492791u) * 0x9E3779B1u >> 7; }
void sizeSlots(std::vector<int32_t>& slots, size_t count) {
    size_t want = 16;
    while (want < count * 2) want *= 2;
    slots.assign(want, -1);
}
template <class T> int find(const std::vector<int32_t>& slots, const std::vector<T>& list, int x, int y, int z) {
    if (slots.empty()) return -1;
    for (size_t at = mix(x, y, z);; ++at) {
        const int32_t k = slots[at & (slots.size() - 1)];
        if (k < 0) return -1;
        const T& t = list[size_t(k)];
        if (t.x == x && t.y == y && t.z == z) return k;
    }
}
void enter(std::vector<int32_t>& slots, int32_t number, int x, int y, int z) {
    size_t at = mix(x, y, z);
    while (slots[at & (slots.size() - 1)] >= 0) ++at;
    slots[at & (slots.size() - 1)] = number;
}
constexpr int kB = MatterSurface::kBrick, kNodes = MatterSurface::kBrickNodes;
}  // namespace

int MatterSurface::binAt(int x, int y, int z) const { return find(binSlots_, bins_, x, y, z); }
int MatterSurface::brickAt(int x, int y, int z) const { return find(brickSlots_, bricks_, x, y, z); }
float MatterSurface::value(int x, int y, int z) const {
    const int b = x >= 0 && y >= 0 && z >= 0 ? brickAt(x / kB, y / kB, z / kB) : -1;
    return b < 0 ? reach_ : field_[size_t(b) * kNodes + size_t(x % kB + kB * (y % kB + kB * (z % kB)))];
}
void MatterSurface::dense(std::vector<float>& out) const {
    out.assign(size_t(nx_) * size_t(ny_) * size_t(nz_), reach_);
    for (size_t b = 0; b < bricks_.size(); ++b) {
        const int x0 = bricks_[b].x * kB, y0 = bricks_[b].y * kB, z0 = bricks_[b].z * kB, wide = std::min(kB, nx_ - x0);
        if (wide <= 0) continue;
        for (int z = 0; z < kB && z0 + z < nz_; ++z) for (int y = 0; y < kB && y0 + y < ny_; ++y)
            std::copy_n(&field_[b * kNodes + size_t(kB * (y + kB * z))], wide, &out[size_t(x0) + size_t(nx_) * (size_t(y0 + y) + size_t(ny_) * size_t(z0 + z))]);
    }
}

MatterSurface::Rows MatterSurface::around(const Bin& bin) const {
    Rows r{};
    r.count = 0;
    for (int k = -1; k <= 1; ++k) for (int j = -1; j <= 1; ++j) {
        // bins next to each other in x are next to each other in the list
        int first = -1, last = -1;
        for (int i = -1; i <= 1; ++i) { const int b = binAt(bin.x + i, bin.y + j, bin.z + k); if (b >= 0) { if (first < 0) first = b; last = b; } }
        if (first < 0) continue;
        r.from[r.count] = bins_[size_t(first)].start; r.to[r.count++] = bins_[size_t(last) + 1].start;
    }
    return r;
}
template <class F> void MatterSurface::near(const Rows& rows, Vec3 p, F&& visit) const {
    for (int k = 0; k < rows.count; ++k)
        for (int32_t i = rows.from[k]; i < rows.to[k]; ++i) {
            const Vec3 d = raw_[size_t(i)] - p;
            const float r2 = lengthSq(d);
            if (r2 < reach_ * reach_) visit(d, r2);
        }
}

// Sorts order_ (into centres_) by z, y, x of the bins, one axis at a time; within a bin the order stays.
void MatterSurface::sortIntoBins() {
    const size_t count = order_.size();
    spare_.resize(count); pairs_.resize(count);
    for (size_t k = 0; k < count; ++k) spare_[k] = int32_t(k);
    auto axis = [&](float Vec3::* along) {
        int most = 0;
        for (const Vec3& p : centres_) most = std::max(most, int(p.*along / reach_));
        counts_.assign(size_t(most) + 2, 0);
        for (const Vec3& p : centres_) ++counts_[size_t(int(p.*along / reach_)) + 1];
        for (size_t k = 1; k < counts_.size(); ++k) counts_[k] += counts_[k - 1];
        for (int32_t k : spare_) pairs_[size_t(counts_[size_t(int(centres_[size_t(k)].*along / reach_))]++)] = k;
        spare_.swap(pairs_);
    };
    axis(&Vec3::x); axis(&Vec3::y); axis(&Vec3::z);
    bins_.clear();
    for (size_t i = 0; i < count; ++i) {
        const Vec3 p = centres_[size_t(spare_[i])];
        raw_[i] = p;
        who_[i] = order_[size_t(spare_[i])];
        const Bin b{int(p.x / reach_), int(p.y / reach_), int(p.z / reach_), int32_t(i)};
        if (bins_.empty() || bins_.back().x != b.x || bins_.back().y != b.y || bins_.back().z != b.z) bins_.push_back(b);
    }
    sizeSlots(binSlots_, bins_.size());
    for (size_t k = 0; k < bins_.size(); ++k) enter(binSlots_, int32_t(k), bins_[k].x, bins_[k].y, bins_[k].z);
    bins_.push_back({-1, -1, -1, int32_t(count)});
}

// The bricks within reach of a centre, and one node more: so the mesh finds every cell with a node inside. False: more
// than `most` nodes.
bool MatterSurface::findBricks(double most) {
    const float ic = 1 / (cell_ * float(kB)), far = reach_ + 1.01f * cell_;
    const int limit = int(minf(float(most / kNodes), 2e6f));
    bricks_.clear(); pairs_.clear();
    sizeSlots(brickSlots_, 64);
    int known[6] = {-1, -1, -1, -1, -1, -1};
    size_t from = 0, to = 0;  // the pairs of the last particle: the next one mostly has the same bricks
    for (size_t i = 0; i < centres_.size(); ++i) {
        const Vec3 p = centres_[i];
        const int box[6] = {int((p.x - far) * ic), int((p.y - far) * ic), int((p.z - far) * ic), int((p.x + far) * ic), int((p.y + far) * ic), int((p.z + far) * ic)};
        if (i && std::equal(box, box + 6, known)) {
            for (size_t q = from; q < to; q += 2) { const int32_t b = pairs_[q]; pairs_.push_back(b); pairs_.push_back(int32_t(i)); }
        } else {
            std::copy(box, box + 6, known);
            const size_t start = pairs_.size();
            for (int z = box[2]; z <= box[5]; ++z) for (int y = box[1]; y <= box[4]; ++y) for (int x = box[0]; x <= box[3]; ++x) {
                int32_t b = brickAt(x, y, z);
                if (b < 0) {
                    b = int32_t(bricks_.size());
                    if (b >= limit) return false;
                    bricks_.push_back({x, y, z});
                    if (bricks_.size() * 2 > brickSlots_.size()) {
                        sizeSlots(brickSlots_, bricks_.size() * 2);
                        for (size_t k = 0; k < bricks_.size(); ++k) enter(brickSlots_, int32_t(k), bricks_[k].x, bricks_[k].y, bricks_[k].z);
                    } else enter(brickSlots_, b, x, y, z);
                }
                pairs_.push_back(b); pairs_.push_back(int32_t(i));
            }
            from = start; to = pairs_.size();
        }
    }
    // sorted by place, and the particles of each
    const size_t n = bricks_.size();
    spare_.resize(n); counts_.resize(n);
    for (size_t k = 0; k < n; ++k) spare_[k] = int32_t(k);
    std::sort(spare_.begin(), spare_.end(), [&](int32_t l, int32_t r) {
        const Brick &a = bricks_[size_t(l)], &b = bricks_[size_t(r)];
        return a.z != b.z ? a.z < b.z : a.y != b.y ? a.y < b.y : a.x < b.x;
    });
    for (size_t k = 0; k < n; ++k) counts_[size_t(spare_[k])] = int32_t(k);
    feltFirst_.assign(n + 1, 0);
    for (size_t q = 0; q < pairs_.size(); q += 2) { pairs_[q] = counts_[size_t(pairs_[q])]; ++feltFirst_[size_t(pairs_[q]) + 1]; }
    for (size_t k = 0; k < n; ++k) { feltFirst_[k + 1] += feltFirst_[k]; counts_[k] = feltFirst_[k]; }
    felt_.resize(pairs_.size() / 2);
    for (size_t q = 0; q < pairs_.size(); q += 2) felt_[size_t(counts_[size_t(pairs_[q])]++)] = pairs_[q + 1];
    std::sort(bricks_.begin(), bricks_.end(), [](const Brick& a, const Brick& b) { return a.z != b.z ? a.z < b.z : a.y != b.y ? a.y < b.y : a.x < b.x; });
    sizeSlots(brickSlots_, n);
    for (size_t k = 0; k < n; ++k) enter(brickSlots_, int32_t(k), bricks_[k].x, bricks_[k].y, bricks_[k].z);
    return true;
}

void MatterSurface::fillBrick(int brick) {
    constexpr int kWide = kB + 4;  // a batch may run over the end of a row
    alignas(16) float s[4][kWide * kB * kB] = {};  // weight, and centres times weight
    const Brick at = bricks_[size_t(brick)];
    const float ic = 1 / cell_, r2 = reach_ * reach_;
    const Vec3 corner = Vec3{float(at.x), float(at.y), float(at.z)} * (cell_ * float(kB));
    const F4 one = splat(1.0f), inv = splat(1 / r2), c4 = splat(cell_), lane = set(0, 1, 2, 3);
    auto first = [&](float v) { return std::max(0, v <= 0 ? 0 : int(v) + 1); };
    auto last = [&](float v) { return v < 0 ? -1 : std::min(kB - 1, int(v)); };
    for (int32_t q = feltFirst_[size_t(brick)]; q < feltFirst_[size_t(brick) + 1]; ++q) {
        const Vec3 p = centres_[size_t(felt_[size_t(q)])] - corner;
        const int z0 = first((p.z - reach_) * ic), z1 = last((p.z + reach_) * ic), y0 = first((p.y - reach_) * ic), y1 = last((p.y + reach_) * ic);
        for (int z = z0; z <= z1; ++z) for (int y = y0; y <= y1; ++y) {
            const float dy = p.y - float(y) * cell_, dz = p.z - float(z) * cell_, left = r2 - dy * dy - dz * dz;
            if (left <= 0) continue;
            const float half = std::sqrt(left);
            const int x0 = first((p.x - half) * ic), x1 = last((p.x + half) * ic);
            const F4 yy = splat(dy), zz = splat(dz), rest = splat(dy * dy + dz * dz);
            const int row = kWide * (y + kB * z);
            for (int x = x0; x <= x1; x += 4) {
                const F4 dx = splat(p.x - float(x) * cell_) - lane * c4;
                const F4 u = max(zero(), one - (dx * dx + rest) * inv), k = u * u * u;
                const F4 add[4] = {k, k * dx, k * yy, k * zz};
                for (int c = 0; c < 4; ++c) { float* o = &s[c][row + x]; storeu(o, loadu(o) + add[c]); }
            }
        }
    }
    float* out = &field_[size_t(brick) * kNodes];
    const F4 outside = splat(reach_), least = splat(1e-6f), size = splat(radius_), fade = splat(20.0f);
    for (int row = 0; row < kB * kB; ++row) for (int x = 0; x < kB; x += 4, out += 4) {
        const int at4 = kWide * row + x;
        const F4 w = loadu(&s[0][at4]), a = loadu(&s[1][at4]), b = loadu(&s[2][at4]), c = loadu(&s[3][at4]);
        // where the kernel fades out the mean jumps about: fade to outside
        const F4 off = sqrt(a * a + b * b + c * c) / max(w, least) - size * min(one, fade * w);
        storeu(out, select(w > least, off, outside));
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
    order_.clear();
    for (int i = 0; i < d.n; ++i) {
        const size_t p = size_t(i);
        if (matter >= 0 && d.mat[p] != matter) continue;
        lo = {minf(lo.x, d.x[p]), minf(lo.y, d.y[p]), minf(lo.z, d.z[p])};
        hi = {maxf(hi.x, d.x[p]), maxf(hi.y, d.y[p]), maxf(hi.z, d.z[p])};
        order_.push_back(i);
    }
    const int count = int(order_.size());
    raw_.resize(size_t(count)); centres_.resize(size_t(count)); who_.resize(size_t(count));
    if (!count) { nx_ = ny_ = nz_ = 0; field_.clear(); bricks_.clear(); bins_.clear(); binSlots_.clear(); brickSlots_.clear(); return; }
    float edge = reach_ + 1.5f * cell_;
    Vec3 corner = lo - Vec3{edge, edge, edge};
    for (size_t k = 0; k < size_t(count); ++k) { const size_t p = size_t(order_[k]); centres_[k] = Vec3{d.x[p], d.y[p], d.z[p]} - corner; }
    sortIntoBins();
    Jobs& jobs = jobs_ ? *jobs_ : alone();
    const size_t wide = size_t(count) + 4;
    soa_.assign(wide * 3, 0.0f);
    for (size_t k = 0; k < size_t(count); ++k) { soa_[k] = raw_[k].x; soa_[k + wide] = raw_[k].y; soa_[k + 2 * wide] = raw_[k].z; }
    // ---- smoothed centres: noise of a few per cent of a spacing would show as bumps
    jobs.chunks(int(bins_.size()) - 1, 32, [&](int, int b, int e, int) {
        const F4 inv = splat(1 / reach_), far = splat(reach_ * reach_), one = splat(1.0f), lane = set(0, 1, 2, 3);
        for (int bin = b; bin < e; ++bin) {
            const Rows rows = around(bins_[size_t(bin)]);
            for (int32_t i = bins_[size_t(bin)].start; i < bins_[size_t(bin) + 1].start; ++i) {
                const Vec3 p = raw_[size_t(i)];
                const F4 px = splat(p.x), py = splat(p.y), pz = splat(p.z);
                F4 mx = zero(), my = zero(), mz = zero(), all = zero();
                for (int k = 0; k < rows.count; ++k)
                    for (int32_t q = rows.from[k]; q < rows.to[k]; q += 4) {
                        const F4 x = loadu(&soa_[size_t(q)]) - px, y = loadu(&soa_[size_t(q) + wide]) - py, z = loadu(&soa_[size_t(q) + 2 * wide]) - pz, r2 = x * x + y * y + z * z;
                        const F4 u = sqrt(r2) * inv, w = maskz((r2 < far) & (lane < splat(float(rows.to[k] - q))), one - u * u * u);
                        mx = mx + x * w; my = my + y * w; mz = mz + z * w; all = all + w;
                    }
                centres_[size_t(i)] = p + Vec3{hsum(mx), hsum(my), hsum(mz)} * (smooth / hsum(all));  // it is its own neighbour: the sum is at least 1
            }
        }
    });
    // ---- the grid
    const double most = double(std::clamp(params.maxNodes, 8 * kNodes, 200000000));
    while (!findBricks(most)) {
        cell_ *= 1.1f;
        const float more = reach_ + 1.5f * cell_ - edge;
        edge += more;
        for (Vec3& p : raw_) p += Vec3{more, more, more};
        for (Vec3& p : centres_) p += Vec3{more, more, more};
    }
    corner = lo - Vec3{edge, edge, edge};
    origin_ = moved(d.desc.origin, corner);
    nx_ = int((hi.x - lo.x + 2 * edge) / cell_) + 2; ny_ = int((hi.y - lo.y + 2 * edge) / cell_) + 2; nz_ = int((hi.z - lo.z + 2 * edge) / cell_) + 2;
    field_.resize(bricks_.size() * kNodes);
    jobs.chunks(int(bricks_.size()), 4, [&](int, int b, int e, int) { for (int k = b; k < e; ++k) fillBrick(k); });
}

float MatterSurface::distance(const DVec3& point) const {
    if (field_.empty()) return 1e30f;
    const Vec3 p = between(origin_, point) * (1 / cell_);
    if (!(p.x >= 0 && p.y >= 0 && p.z >= 0 && p.x < float(nx_ - 1) && p.y < float(ny_ - 1) && p.z < float(nz_ - 1))) return reach_;
    const int x = int(p.x), y = int(p.y), z = int(p.z);
    const float fx = p.x - float(x), fy = p.y - float(y), fz = p.z - float(z);
    auto along = [&](int j, int k) { const float a = value(x, y + j, z + k); return a + (value(x + 1, y + j, z + k) - a) * fx; };
    const float a = along(0, 0), b = along(1, 0), c = along(0, 1), e = along(1, 1);
    const float low = a + (b - a) * fy, high = c + (e - c) * fy;
    return low + (high - low) * fz;
}

// ---------------------------------------------------------------- the mesh

namespace {
constexpr int kPath[6][4] = {{0, 1, 3, 7}, {0, 2, 6, 7}, {0, 4, 5, 7}, {0, 5, 1, 7}, {0, 3, 2, 7}, {0, 6, 4, 7}};  // all right-handed
// two inside: p, q | r, s in even order
constexpr int kPairs[6][4] = {{0, 1, 2, 3}, {0, 2, 3, 1}, {0, 3, 1, 2}, {1, 2, 0, 3}, {1, 3, 2, 0}, {2, 3, 0, 1}};
constexpr int kSingle[4][4] = {{0, 1, 2, 3}, {1, 0, 3, 2}, {2, 0, 1, 3}, {3, 0, 2, 1}};
constexpr int tetMask(int in, const int* tet) { int m = 0; for (int k = 0; k < 4; ++k) m |= (in >> tet[k] & 1) << k; return m; }
constexpr int bitsOf(int m) { int n = 0; for (; m; m &= m - 1) ++n; return n; }
struct TriangleTable { uint8_t of[256] = {}; };
constexpr TriangleTable countTriangles() {  // a named function: MSVC dies of a lambda with a struct of its own here
    TriangleTable t;
    for (int in = 0; in < 256; ++in) for (const auto& tet : kPath) { const int n = bitsOf(tetMask(in, tet)); t.of[in] = uint8_t(t.of[in] + (n == 2 ? 2 : n == 1 || n == 3)); }
    return t;
}
constexpr TriangleTable kTriangles = countTriangles();  // of a cell, by which of its corners are inside
constexpr int kPad = kB + 3;  // a brick with one node more below and two above
constexpr int kStep[3] = {1, kPad, kPad * kPad};
int cornerSigns(const float* f) {
    int in = 0;
    for (int k = 0; k < 8; ++k) in |= int(f[(k & 1) + (k >> 1 & 1) * kStep[1] + (k >> 2) * kStep[2]] < 0) << k;
    return in;
}
}  // namespace

// A vertex belongs to the edge from a node in one of 7 directions (bits x, y, z), and with it to the brick of that
// node. So every brick knows its vertices alone, and its neighbours find them by counting.
void MatterSurface::buildMesh() {
    vertices_.clear(); normals_.clear(); indices_.clear();
    if (field_.empty()) return;
    Jobs& jobs = jobs_ ? *jobs_ : alone();
    const int count = int(bricks_.size());
    // f[0] is node (0, 0, 0) of the brick
    auto fetch = [&](int brick, float* all) {
        const Brick at = bricks_[size_t(brick)];
        const float* data[27];
        for (int k = 0; k < 27; ++k) { const int b = brickAt(at.x + k % 3 - 1, at.y + k / 3 % 3 - 1, at.z + k / 9 - 1); data[k] = b < 0 ? nullptr : &field_[size_t(b) * kNodes]; }
        for (int z = -1; z < kB + 2; ++z) for (int y = -1; y < kB + 2; ++y) {
            const int side = 3 * ((y + kB) / kB) + 9 * ((z + kB) / kB), row = kB * (((y + kB) % kB) + kB * ((z + kB) % kB));
            const float *l = data[side], *m = data[side + 1], *r = data[side + 2];
            *all++ = l ? l[row + kB - 1] : reach_;
            for (int x = 0; x < kB; ++x) *all++ = m ? m[row + x] : reach_;
            for (int x = 0; x < 2; ++x) *all++ = r ? r[row + x] : reach_;
        }
        return 1 + kStep[1] + kStep[2];
    };
    // ---- which bricks the surface runs through
    spare_.resize(size_t(count));
    jobs.chunks(count, 16, [&](int, int b, int e, int) {
        for (int k = b; k < e; ++k) {
            float all[kPad * kPad * kPad];
            const float* f = all + fetch(k, all);
            int in = 0;
            for (int z = 0; z <= kB; ++z) for (int y = 0; y <= kB; ++y) for (int x = 0; x <= kB; ++x) in += f[x + y * kStep[1] + z * kStep[2]] < 0;
            spare_[size_t(k)] = in > 0 && in < (kB + 1) * (kB + 1) * (kB + 1);
        }
    });
    cut_.clear();
    for (int k = 0; k < count; ++k) { if (spare_[size_t(k)]) { spare_[size_t(k)] = int32_t(cut_.size()); cut_.push_back(k); } else spare_[size_t(k)] = -1; }
    const size_t cuts = cut_.size();
    vertexFirst_.assign(cuts + 1, 0); indexFirst_.assign(cuts + 1, 0);
    edgeMask_.resize(cuts * kNodes); edgeFirst_.resize(cuts * kNodes);
    // ---- count
    jobs.chunks(int(cuts), 8, [&](int, int b, int e, int) {
        for (int c = b; c < e; ++c) {
            float all[kPad * kPad * kPad];
            const float* f = all + fetch(cut_[size_t(c)], all);
            int vertices = 0, triangles = 0;
            for (int n = 0; n < kNodes; ++n) {
                const int in = cornerSigns(f + n % kB + n / kB % kB * kStep[1] + n / (kB * kB) * kStep[2]);
                const int mask = ((in & 1) ? ~in : in) >> 1 & 127;  // corners on the other side than this node
                edgeMask_[size_t(c) * kNodes + size_t(n)] = uint8_t(mask);
                edgeFirst_[size_t(c) * kNodes + size_t(n)] = uint16_t(vertices);
                vertices += bitsOf(mask);
                triangles += kTriangles.of[in];
            }
            vertexFirst_[size_t(c) + 1] = vertices; indexFirst_[size_t(c) + 1] = triangles * 3;
        }
    });
    for (size_t c = 0; c < cuts; ++c) { vertexFirst_[c + 1] += vertexFirst_[c]; indexFirst_[c + 1] += indexFirst_[c]; }
    vertices_.resize(size_t(vertexFirst_[cuts])); normals_.resize(vertices_.size()); indices_.resize(size_t(indexFirst_[cuts]));
    // ---- write
    jobs.chunks(int(cuts), 8, [&](int, int b, int e, int) {
        for (int c = b; c < e; ++c) {
            const Brick at = bricks_[size_t(cut_[size_t(c)])];
            float all[kPad * kPad * kPad];
            const float* f = all + fetch(cut_[size_t(c)], all);
            int beside[8];  // the cut brick at (+0/1, +0/1, +0/1)
            for (int k = 0; k < 8; ++k) { const int n = brickAt(at.x + (k & 1), at.y + (k >> 1 & 1), at.z + (k >> 2)); beside[k] = n < 0 ? -1 : spare_[size_t(n)]; }
            size_t v = size_t(vertexFirst_[size_t(c)]);
            uint32_t* out = indices_.data() + indexFirst_[size_t(c)];
            for (int n = 0; n < kNodes; ++n) {
                const int x = n % kB, y = n / kB % kB, z = n / (kB * kB);
                const float* q = f + x + y * kStep[1] + z * kStep[2];
                auto gradient = [&](const float* g) { return Vec3{g[1] - g[-1], g[kStep[1]] - g[-kStep[1]], g[kStep[2]] - g[-kStep[2]]}; };
                for (int dir = 1, mask = edgeMask_[size_t(c) * kNodes + size_t(n)]; mask; ++dir, mask >>= 1) {
                    if (!(mask & 1)) continue;
                    const float* end = q + (dir & 1) + (dir >> 1 & 1) * kStep[1] + (dir >> 2) * kStep[2];
                    const float t = clampf(*q / (*q - *end), 0.01f, 0.99f);  // no needles of zero length
                    vertices_[v] = (Vec3{float(at.x * kB + x), float(at.y * kB + y), float(at.z * kB + z)} + Vec3{float(dir & 1), float(dir >> 1 & 1), float(dir >> 2)} * t) * cell_;
                    const Vec3 g = gradient(q) * (1 - t) + gradient(end) * t;
                    const float len = length(g);
                    normals_[v++] = len > 0 ? g * (1 / len) : Vec3{0, 1, 0};
                }
                const int in = cornerSigns(q);
                if (!kTriangles.of[in]) continue;
                auto vertex = [&](int a, int d) {
                    const int base = a & d, dir = a ^ d, bx = x + (base & 1), by = y + (base >> 1 & 1), bz = z + (base >> 2);
                    const int who = beside[(bx >> 3) | (by >> 3) << 1 | (bz >> 3) << 2];
                    const size_t node = size_t(who) * kNodes + size_t((bx & 7) + kB * ((by & 7) + kB * (bz & 7)));
                    return uint32_t(vertexFirst_[size_t(who)] + edgeFirst_[node] + bitsOf(edgeMask_[node] & ((1 << (dir - 1)) - 1)));
                };
                auto face = [&](uint32_t i, uint32_t j, uint32_t k) { *out++ = i; *out++ = j; *out++ = k; };
                for (const int* tet : kPath) {
                    const int mask = tetMask(in, tet);
                    if (mask == 0 || mask == 15) continue;
                    const int size = bitsOf(mask);
                    if (size == 2) {
                        const int* o = nullptr;
                        for (const int* p : kPairs) if (mask == (1 << p[0] | 1 << p[1])) o = p;
                        const uint32_t pr = vertex(tet[o[0]], tet[o[2]]), ps = vertex(tet[o[0]], tet[o[3]]), qs = vertex(tet[o[1]], tet[o[3]]), qr = vertex(tet[o[1]], tet[o[2]]);
                        face(pr, ps, qs); face(pr, qs, qr);
                    } else {
                        const int single = size == 1 ? mask : 15 ^ mask;
                        const int* o = kSingle[single == 1 ? 0 : single == 2 ? 1 : single == 4 ? 2 : 3];
                        const uint32_t i = vertex(tet[o[0]], tet[o[1]]), j = vertex(tet[o[0]], tet[o[2]]), k = vertex(tet[o[0]], tet[o[3]]);
                        if (size == 1) face(i, j, k); else face(i, k, j);
                    }
                }
            }
        }
    });
}

void MatterSurface::buildEllipsoids() {
    ellipsoids_.resize(raw_.size());
    Jobs& jobs = jobs_ ? *jobs_ : alone();
    const float flat = clampf(params.flatness, 1, 100), ball = 0.62035f * spacing_;  // 4/3 pi r^3 = one particle
    if (raw_.empty()) return;
    jobs.chunks(int(bins_.size()) - 1, 16, [&](int, int b, int e, int) {
        Rows rows{};
        for (int bin = b; bin < e; ++bin) for (size_t p = size_t(bins_[size_t(bin)].start), end = size_t(bins_[size_t(bin) + 1].start); p < end; ++p) {
            if (p == size_t(bins_[size_t(bin)].start)) rows = around(bins_[size_t(bin)]);
            MatterEllipsoid& o = ellipsoids_[p];
            o.centre = centres_[p]; o.index = who_[p];
            Vec3 mean;
            float all = 0, m[6] = {};
            int count = 0;
            near(rows, raw_[p], [&](Vec3 r, float r2) {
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
    size_t sum = sizeof *this;
    auto add = [&](const auto& v) { sum += v.capacity() * sizeof(v[0]); };
    add(raw_); add(centres_); add(soa_); add(who_); add(order_); add(spare_); add(counts_); add(bins_); add(binSlots_); add(brickSlots_); add(bricks_);
    add(pairs_); add(feltFirst_); add(felt_); add(field_); add(cut_); add(vertexFirst_); add(indexFirst_); add(edgeMask_); add(edgeFirst_);
    add(vertices_); add(normals_); add(indices_); add(ellipsoids_);
    return sum;
}
uint64_t MatterSurface::stateHash() const {
    StateHash h;
    for (const Brick& b : bricks_) { h.i32(b.x); h.i32(b.y); h.i32(b.z); }
    for (float v : field_) h.f32(v);
    for (const Vec3& v : vertices_) { h.f32(v.x); h.f32(v.y); h.f32(v.z); }
    for (uint32_t i : indices_) h.u32(i);
    for (const MatterEllipsoid& e : ellipsoids_) for (const Vec3& v : e.axis) { h.f32(v.x); h.f32(v.y); h.f32(v.z); }
    return h.value();
}

}  // namespace d3::phys::dim3
