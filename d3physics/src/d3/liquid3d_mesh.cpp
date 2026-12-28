// D3 Physics 3D, Liquid: the surface as triangles.
//
// Surface nets: one vertex in every cube of eight cell middles that the surface passes, in the
// middle of its crossings. The field is how full the cells are, blurred a little. Where water is thinner than a cell it
// never gets half full; there the level sinks with the largest value around, so a sheet stays a sheet until its
// particles stand alone.
#include <algorithm>
#include <cmath>
#include <cstring>

#include "liquid3d_impl.h"

namespace d3::phys::dim3 {

using namespace liq;

namespace {

// The level of the surface where the fullest cell around holds m.
D3_INLINE F4 levelFor(F4 m) {
    const F4 t = clamp((m - splat(0.12f)) * splat(1.0f / 0.68f), zero(), splat(1.0f));  // 0: hardly anything, 1: a body of water
    return select(m < splat(0.12f), splat(1.0f), m * (splat(0.92f) - splat(0.42f) * t));
}

}  // namespace

// field: > 0 in water, for the cells of the active rows; -0.5 elsewhere
void Liquid::Data::drawnField() {
    const int sxy = sx * sy;
    const size_t n = cells() + 8;
    if (field.size() != n) { field.assign(n, -0.5f); fieldTmp.assign(n, 0.0f); meshRow.assign(rowOn.size(), 0); }
    // rows that were drawn last time and are not now
    for (int r = 0; r < sy * sz; ++r) {
        if (meshRow[size_t(r)] && !rowOn[size_t(r)]) {
            std::fill_n(&field[size_t(r) * size_t(sx)], sx, -0.5f);
            std::memset(&fieldTmp[size_t(r) * size_t(sx)], 0, size_t(sx) * 4);
        }
        meshRow[size_t(r)] = rowOn[size_t(r)];
    }
    // cells in walls continue the water next to them, so that the surface ends in the wall and not before it
    eachRow([&](int c0, int k) {
        for (int c = c0; c < c0 + sx; c += 4) {
            const M4 inWall = loadu(&room[size_t(c)]) < splat(0.5f);
            F4 f = min(loadu(&fill[size_t(c)]), splat(1.0f));
            if (any(inWall)) {
                F4 m = zero(), count = zero();
                for (int o : {-1, 1, -sx, sx, -sxy, sxy}) {
                    if (c + o < 0 || (k == sz - 2 && o == sxy)) continue;
                    const F4 free = maskz(loadu(&room[size_t(c + o)]) >= splat(0.5f), splat(1.0f));
                    m += free * min(loadu(&fill[size_t(c + o)]), splat(1.0f));
                    count += free;
                }
                f = select(inWall, m / max(count, splat(1.0f)), f);
            }
            storeu(&fieldTmp[size_t(c)], f);
        }
    }, "liquid mesh.drawnField 1");
    eachRow([&](int c0, int k) {
        if (k < 1 || k > sz - 2) return;
        const float* f = fieldTmp.data();
        for (int c = c0; c < c0 + sx; c += 4) {
            const F4 m = loadu(f + c), xm = loadu(f + c - 1), xp = loadu(f + c + 1), ym = loadu(f + c - sx), yp = loadu(f + c + sx), zm = loadu(f + c - sxy), zp = loadu(f + c + sxy);
            const F4 sides = xm + xp + ym + yp + zm + zp;
            F4 most = max(m, max(max(max(xm, xp), max(ym, yp)), max(zm, zp)));
            // blurred only inside bodies of water: thin things would vanish
            const F4 body = clamp((most - splat(0.6f)) * splat(3.0f), zero(), splat(1.0f));
            const F4 v = m + body * splat(0.4f) * (sides * splat(1.0f / 6.0f) - m);
            storeu(&field[size_t(c)], v - levelFor(most));
        }
    }, "liquid mesh.drawnField 2");
}

void Liquid::surface(LiquidMesh& out) { d_->mesh(out); }

void Liquid::Data::mesh(LiquidMesh& out) {
    drawnField();
    const int sxy = sx * sy;
    if (vertexOf.size() != cells()) vertexOf.assign(cells(), -1);
    layerVerts.resize(size_t(sz));
    layerIndex.resize(size_t(sz));
    const float* f = field.data();
    // inside the box: middles of cells from kPad to kPad + n - 1, and half a cell beyond at walls
    const int i0 = std::max(kPad - 1, drawn[0]), i1 = std::min(kPad + nx - 1, drawn[2]), j0 = kPad - 1, j1 = std::min(kPad + ny - 1, sy - 3), k0 = std::max(kPad - 1, drawn[1]), k1 = std::min(kPad + nz - 1, drawn[3]);
    jobs->chunks(k1 - k0 + 1, 2, [&](int, int kb, int ke, int) {
        for (int k = k0 + kb; k < k0 + ke; ++k) {
            std::vector<float>& v = layerVerts[size_t(k)];
            v.clear();
            int32_t made = 0;
            for (int j = j0; j <= j1; ++j) {
                const int r = j + sy * k;
                int32_t* index = &vertexOf[size_t(r) * size_t(sx)];
                if (!(rowOn[size_t(r)] | rowOn[size_t(r + 1)] | rowOn[size_t(r + sy)] | rowOn[size_t(r + sy + 1)])) continue;
                for (int i = i0; i <= i1; i += 4) {
                    const int c = i + sx * r;
                    // which of the four cubes have water and air
                    int all = 15, some = 0;
                    if (i + 5 <= sx)
                        for (int o : {0, 1, sx, sx + 1, sxy, sxy + 1, sxy + sx, sxy + sx + 1}) {
                            const int m = bits(loadu(f + c + o) > zero());
                            all &= m; some |= m;
                        }
                    else { all = 0; some = 15; }
                    int todo = some & ~all;
                    for (int q = 0; todo && q < 4 && i + q <= i1; ++q, todo >>= 1) {
                        if (!(todo & 1)) continue;
                        const float* p = f + c + q;
                        const float g[8] = {p[0], p[1], p[sx], p[sx + 1], p[sxy], p[sxy + 1], p[sxy + sx], p[sxy + sx + 1]};
                        Vec3 sum;
                        int n = 0;
                        bool seen = false;  // inside walls nobody looks
                        for (int e = 0; e < 12; ++e) {
                            static const uint8_t from[12] = {0, 2, 4, 6, 0, 1, 4, 5, 0, 1, 2, 3}, axis[12] = {0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2, 2};
                            const int a = from[e], b = a + (1 << axis[e]);
                            if ((g[a] > 0) == (g[b] > 0)) continue;
                            const auto cell = [&](int o) { return size_t(c + q + (o & 1) + (o & 2 ? sx : 0) + (o & 4 ? sxy : 0)); };
                            seen = seen || room[cell(a)] >= 0.5f || room[cell(b)] >= 0.5f;
                            const float t = g[a] / (g[a] - g[b]);
                            Vec3 x{float(a & 1), float(a >> 1 & 1), float(a >> 2 & 1)};
                            setAt(x, axis[e], g[a] > 0 ? straight(t) : 1.0f - straight(1.0f - t));
                            sum += x;
                            ++n;
                        }
                        if (!seen) continue;
                        const Vec3 x = sum * (1.0f / float(n));
                        // the way out of the water
                        const float X = x.x, Y = x.y, Z = x.z;
                        auto mix = [](float a, float b, float t) { return a + t * (b - a); };
                        Vec3 grad{mix(mix(g[1] - g[0], g[3] - g[2], Y), mix(g[5] - g[4], g[7] - g[6], Y), Z),
                                  mix(mix(g[2] - g[0], g[3] - g[1], X), mix(g[6] - g[4], g[7] - g[5], X), Z),
                                  mix(mix(g[4] - g[0], g[5] - g[1], X), mix(g[6] - g[2], g[7] - g[3], X), Y)};
                        const float len = length(grad);
                        const Vec3 normal = len > 1e-9f ? grad * (-1.0f / len) : Vec3{0, 1, 0};
                        const Vec3 at0{float(i + q) + 0.5f + X, float(j) + 0.5f + Y, float(k) + 0.5f + Z};
                        const Vec3 flow{mixed(vel[0].data(), at0.x - normal.x * 0.5f, at0.y - 0.5f - normal.y * 0.5f, at0.z - 0.5f - normal.z * 0.5f),
                                        mixed(vel[1].data(), at0.x - 0.5f - normal.x * 0.5f, at0.y - normal.y * 0.5f, at0.z - 0.5f - normal.z * 0.5f),
                                        mixed(vel[2].data(), at0.x - 0.5f - normal.x * 0.5f, at0.y - 0.5f - normal.y * 0.5f, at0.z - normal.z * 0.5f)};
                        // How much water a look straight into the surface goes through, at most 16 cells: the sum of the shares
                        // on the way, so that a sheet thinner than a cell has the thickness of its water and not that of the cell.
                        const auto share = [&](float s) {
                            const Vec3 y = at0 - normal * s - Vec3{0.5f, 0.5f, 0.5f};
                            if (!(y.x > 0 && y.y > 0 && y.z > 0 && y.x < float(sx - 2) && y.y < float(sy - 2) && y.z < float(sz - 2))) return 0.0f;
                            return mixed(fieldTmp.data(), y.x, y.y, y.z);
                        };
                        float thick = 0.5f * (share(-0.75f) + share(-0.25f));
                        for (float s = 0.25f; s < 2.0f; s += 0.5f) thick += 0.5f * share(s);
                        for (float s = 2.5f; s < 16.0f; s += 1.0f) {
                            const Vec3 y = at0 - normal * s;
                            const int a = int(y.x), b2 = int(y.y), c2 = int(y.z);
                            if (a < 1 || b2 < 1 || c2 < 1 || a > sx - 2 || b2 > sy - 2 || c2 > sz - 2) break;
                            const size_t cc = size_t(at(a, b2, c2));
                            if (fieldTmp[cc] < 0.12f || room[cc] < 0.25f) break;
                            thick += fieldTmp[cc];
                        }
                        // where it ends in a wall or in the side of the box it has to stay
                        bool held = i + q <= kPad || k <= kPad || i + q >= kPad + nx - 2 || k >= kPad + nz - 2;
                        for (int o = 0; o < 8 && !held; ++o) held = room[size_t(c + q + (o & 1) + (o & 2 ? sx : 0) + (o & 4 ? sxy : 0))] < 0.99f;
                        thick = maxf(thick, 0.02f);
                        index[i + q] = made++;
                        const float row[LiquidMesh::kFloats] = {(at0.x - float(kPad)) * h, (at0.y - float(kPad)) * h, (at0.z - float(kPad)) * h,
                                                                normal.x, normal.y, normal.z, flow.x, flow.y, flow.z, (held ? -thick : thick) * h};
                        v.insert(v.end(), row, row + LiquidMesh::kFloats);
                    }
                }
            }
        }
    }, "liquid mesh.mesh 1");
    layerFirst.assign(size_t(sz) + 1, 0);
    for (int k = k0; k <= k1; ++k) layerFirst[size_t(k) + 1] = layerFirst[size_t(k)] + int32_t(layerVerts[size_t(k)].size() / LiquidMesh::kFloats);
    // one quad around every edge between two cell middles that crosses the surface; edges in walls need none
    jobs->chunks(k1 - k0 + 1, 2, [&](int, int kb, int ke, int) {
        for (int k = k0 + kb; k < k0 + ke; ++k) {
            std::vector<uint32_t>& t = layerIndex[size_t(k)];
            t.clear();
            const uint32_t here = uint32_t(layerFirst[size_t(k)]), below = uint32_t(layerFirst[size_t(std::max(k, 1) - 1)]);
            for (int j = j0; j <= j1; ++j) {
                const int r = j + sy * k;
                if (!(rowOn[size_t(r)] | rowOn[size_t(r + 1)] | rowOn[size_t(r + sy)])) continue;
                const int32_t* V = &vertexOf[size_t(r) * size_t(sx)];
                for (int i = i0; i <= i1; ++i) {
                    const int c = i + sx * r;
                    const bool in = f[c] > 0, free = room[size_t(c)] >= 0.5f;
                    auto passes = [&](int o) { return in != (f[c + o] > 0) && (free || room[size_t(c + o)] >= 0.5f); };
                    auto quad = [&](uint32_t a, uint32_t b, uint32_t c2, uint32_t d, bool flip) {
                        if (flip) std::swap(b, d);
                        for (uint32_t x : {a, b, c2, a, c2, d}) t.push_back(x);
                    };
                    // the edge along x from cell c: the cubes around it are (j-1..j, k-1..k)
                    if (i < i1 + 1 && j > j0 && k > k0 && passes(1))
                        quad(here + uint32_t(V[i]), here + uint32_t(V[i - sx]), below + uint32_t(V[i - sx - sxy]), below + uint32_t(V[i - sxy]), !in);
                    if (j < j1 + 1 && i > i0 && k > k0 && passes(sx))
                        quad(here + uint32_t(V[i]), below + uint32_t(V[i - sxy]), below + uint32_t(V[i - 1 - sxy]), here + uint32_t(V[i - 1]), !in);
                    if (k < k1 + 1 && i > i0 && j > j0 && passes(sxy))
                        quad(here + uint32_t(V[i]), here + uint32_t(V[i - 1]), here + uint32_t(V[i - 1 - sx]), here + uint32_t(V[i - sx]), !in);
                }
            }
        }
    }, "liquid mesh.mesh 2");
    size_t nv = 0, ni = 0;
    for (int k = k0; k <= k1; ++k) { nv += layerVerts[size_t(k)].size(); ni += layerIndex[size_t(k)].size(); }
    out.vertices.resize(nv);
    out.indices.resize(ni);
    nv = ni = 0;
    for (int k = k0; k <= k1; ++k) {
        std::copy(layerVerts[size_t(k)].begin(), layerVerts[size_t(k)].end(), out.vertices.begin() + ptrdiff_t(nv));
        std::copy(layerIndex[size_t(k)].begin(), layerIndex[size_t(k)].end(), out.indices.begin() + ptrdiff_t(ni));
        nv += layerVerts[size_t(k)].size(); ni += layerIndex[size_t(k)].size();
    }
    // The noise of the particles is as large as the cells: every vertex goes half of the way to the middle of its
    // neighbours, and its thickness with it. Those marked by a thickness below 0 stay.
    // Normals of the triangles around, by area: the slope of the field ripples with the place of the surface in its cell.
    // The quads of a layer touch the vertices of two: first the even layers, then the odd ones.
    float* V = out.vertices.data();
    constexpr int F = LiquidMesh::kFloats;
    firstIndex.assign(size_t(sz) + 1, 0);
    for (int k = k0; k <= k1; ++k) firstIndex[size_t(k) + 1] = firstIndex[size_t(k)] + int64_t(layerIndex[size_t(k)].size());
    eased.assign(out.vertices.size() / size_t(F) * 5, 0.0f);
    const auto eachTriangle = [&](auto&& f, const char* name) {
        for (int colour = 0; colour < 2; ++colour)
            jobs->chunks((k1 - k0 + 2 - colour) / 2, 1, [&](int, int q, int, int) {
                const int k = k0 + 2 * q + colour;
                for (int64_t t = firstIndex[size_t(k)]; t < firstIndex[size_t(k) + 1]; t += 3) f(&out.indices[size_t(t)]);
            }, name);
    };
    eachTriangle([&](const uint32_t* i) {
        const float *a = V + size_t(i[0]) * F, *b = V + size_t(i[1]) * F, *c = V + size_t(i[2]) * F;
        const float sum[5] = {a[0] + b[0] + c[0], a[1] + b[1] + c[1], a[2] + b[2] + c[2], std::fabs(a[9]) + std::fabs(b[9]) + std::fabs(c[9]), 3.0f};
        for (int o = 0; o < 3; ++o) for (int m = 0; m < 5; ++m) eased[size_t(i[o]) * 5 + size_t(m)] += sum[m];
    }, "liquid mesh.ease 1");
    turned.assign(out.vertices.size() / size_t(F), Vec3{});
    jobs->range(int(turned.size()), 4096, [&](int b, int e, int) {
        for (int v = b; v < e; ++v) {
            const float* m = &eased[size_t(v) * 5];
            float* p = V + size_t(v) * F;
            const bool held = p[9] < 0;
            p[9] = std::fabs(p[9]);
            if (!(m[4] > 0)) continue;
            const float one = 1.0f / m[4];
            p[9] = 0.4f * p[9] + 0.6f * m[3] * one;
            if (!held) for (int a = 0; a < 3; ++a) p[a] = 0.4f * p[a] + 0.6f * m[a] * one;
        }
    }, "liquid mesh.ease 2");
    eachTriangle([&](const uint32_t* i) {
        const float *a = V + size_t(i[0]) * F, *b = V + size_t(i[1]) * F, *c = V + size_t(i[2]) * F;
        const Vec3 n = cross(Vec3{b[0] - a[0], b[1] - a[1], b[2] - a[2]}, Vec3{c[0] - a[0], c[1] - a[1], c[2] - a[2]});
        for (int o = 0; o < 3; ++o) turned[i[o]] += n;
    }, "liquid mesh.mesh 3");
    jobs->range(int(turned.size()), 4096, [&](int b, int e, int) {
        for (int v = b; v < e; ++v) {
            const float len = length(turned[size_t(v)]);
            if (!(len > 1e-12f)) continue;  // the slope of the field stays
            const Vec3 n = turned[size_t(v)] * (1.0f / len);
            float* p = V + size_t(v) * F;
            p[3] = n.x; p[4] = n.y; p[5] = n.z;
        }
    }, "liquid mesh.mesh 4");
    out.origin = desc.origin;
    out.time = time;
}

}  // namespace d3::phys::dim3
