// D3 Physics 3D: solids for soft bodies, skins that follow them, and dents.
//
// The tetrahedraliser is a lattice: cubes whose middle is inside the solid, five tetrahedra each,
// mirrored from cube to cube so that the faces match. The outer corners are then pulled onto the
// surface as far as the tetrahedra around them allow. Details smaller than a cell are lost: that
// is what a skin (bindSkin) is for.
#include <algorithm>
#include <cmath>

#include "d3/core/hash.h"
#include "soft_impl.h"

namespace d3::phys::dim3::soft {

namespace {

float volume6(Vec3 a, Vec3 b, Vec3 c, Vec3 d) { return dot(b - a, cross(c - a, d - a)); }

// Cuts the chosen cells of a lattice. keep(x, y, z), corner(x, y, z).
template <class Keep, class Corner>
TetMesh cut(int nx, int ny, int nz, Keep&& keep, Corner&& corner) {
    TetMesh out;
    std::vector<int32_t> number(size_t(nx + 1) * size_t(ny + 1) * size_t(nz + 1), -1);
    static const int kTets[5][4] = {{0, 3, 5, 6}, {1, 0, 3, 5}, {2, 0, 3, 6}, {4, 0, 5, 6}, {7, 3, 5, 6}};  // corner bits: x, y, z
    for (int z = 0; z < nz; ++z) for (int y = 0; y < ny; ++y) for (int x = 0; x < nx; ++x) {
        if (!keep(x, y, z)) continue;
        const int mirror = (x + y + z) & 1;
        for (const auto& t : kTets) {
            int32_t v[4];
            for (int j = 0; j < 4; ++j) {
                const int c = t[j] ^ mirror, cx = x + (c & 1), cy = y + ((c >> 1) & 1), cz = z + (c >> 2);
                int32_t& n = number[size_t(cx) + size_t(nx + 1) * (size_t(cy) + size_t(ny + 1) * size_t(cz))];
                if (n < 0) { n = int32_t(out.verts.size()); out.verts.push_back(corner(cx, cy, cz)); }
                v[j] = n;
            }
            if (volume6(out.verts[size_t(v[0])], out.verts[size_t(v[1])], out.verts[size_t(v[2])], out.verts[size_t(v[3])]) < 0) std::swap(v[2], v[3]);
            out.tets.insert(out.tets.end(), v, v + 4);
        }
    }
    return out;
}

Vec3 nearestOnTriangle(Vec3 p, Vec3 a, Vec3 b, Vec3 c) {
    const Vec3 ab = b - a, ac = c - a, ap = p - a;
    const float d1 = dot(ab, ap), d2 = dot(ac, ap);
    if (d1 <= 0 && d2 <= 0) return a;
    const Vec3 bp = p - b;
    const float d3 = dot(ab, bp), d4 = dot(ac, bp);
    if (d3 >= 0 && d4 <= d3) return b;
    const float vc = d1 * d4 - d3 * d2;
    if (vc <= 0 && d1 >= 0 && d3 <= 0) return a + ab * (d1 / maxf(d1 - d3, 1e-30f));
    const Vec3 cp = p - c;
    const float d5 = dot(ab, cp), d6 = dot(ac, cp);
    if (d6 >= 0 && d5 <= d6) return c;
    const float vb = d5 * d2 - d1 * d6;
    if (vb <= 0 && d2 >= 0 && d6 <= 0) return a + ac * (d2 / maxf(d2 - d6, 1e-30f));
    const float va = d3 * d6 - d5 * d4;
    if (va <= 0 && d4 - d3 >= 0 && d5 - d6 >= 0) return b + (c - b) * ((d4 - d3) / maxf((d4 - d3) + (d5 - d6), 1e-30f));
    const float k = 1.0f / (va + vb + vc);
    return a + ab * (vb * k) + ac * (vc * k);
}

}  // namespace

TetMesh boxTets(Vec3 half, int nx, int ny, int nz) {
    return cut(nx, ny, nz, [](int, int, int) { return true; },
               [&](int x, int y, int z) { return Vec3{half.x * (2 * float(x) / float(nx) - 1), half.y * (2 * float(y) / float(ny) - 1), half.z * (2 * float(z) / float(nz) - 1)}; });
}

TetMesh meshTets(const Vec3* v, int n, const uint32_t* t, int count, float cell) {
    Aabb box;
    for (int i = 0; i < n; ++i) box = unite(box, {v[i], v[i]});
    const Vec3 size = box.hi - box.lo;
    int dim[3];
    Vec3 low;
    for (int a = 0; a < 3; ++a) {
        dim[a] = std::max(1, int(get(size, a) / cell + 0.5f));
        if (dim[a] > 256) return {};
        setAt(low, a, 0.5f * (get(box.lo, a) + get(box.hi, a)) - 0.5f * cell * float(dim[a]));
    }
    const int nx = dim[0], ny = dim[1], nz = dim[2];
    // Which middles are inside: along each column in Y, count the surfaces below. The columns are
    // shifted by a hair, so that they do not run along edges of the mesh.
    std::vector<uint8_t> in(size_t(nx) * size_t(ny) * size_t(nz), 0);
    std::vector<float> cross1;
    for (int z = 0; z < nz; ++z) for (int x = 0; x < nx; ++x) {
        const float px = low.x + (float(x) + 0.50137f) * cell, pz = low.z + (float(z) + 0.50073f) * cell;
        cross1.clear();
        for (int k = 0; k < count; ++k) {
            const Vec3 a = v[t[3 * k]], b = v[t[3 * k + 1]], c = v[t[3 * k + 2]];
            const float wa = (b.x - px) * (c.z - pz) - (b.z - pz) * (c.x - px), wb = (c.x - px) * (a.z - pz) - (c.z - pz) * (a.x - px);
            const float wc = (a.x - px) * (b.z - pz) - (a.z - pz) * (b.x - px);
            if (!((wa >= 0 && wb >= 0 && wc >= 0) || (wa <= 0 && wb <= 0 && wc <= 0)) || wa + wb + wc == 0) continue;
            cross1.push_back((a.y * wa + b.y * wb + c.y * wc) / (wa + wb + wc));
        }
        for (int y = 0; y < ny; ++y) {
            const float py = low.y + (float(y) + 0.5f) * cell;
            int below = 0;
            for (float h : cross1) below += h < py;
            in[size_t(x) + size_t(nx) * (size_t(y) + size_t(ny) * size_t(z))] = uint8_t(below & 1);
        }
    }
    TetMesh out = cut(nx, ny, nz, [&](int x, int y, int z) { return in[size_t(x) + size_t(nx) * (size_t(y) + size_t(ny) * size_t(z))] != 0; },
                      [&](int x, int y, int z) { return low + Vec3{float(x), float(y), float(z)} * cell; });
    // The outer corners go to the surface.
    const size_t m = out.verts.size();
    std::vector<int32_t> start(m + 1, 0), item(out.tets.size());
    for (int32_t i : out.tets) ++start[size_t(i) + 1];
    for (size_t i = 0; i < m; ++i) start[i + 1] += start[i];
    std::vector<int32_t> fill(start.begin(), start.end() - 1);
    for (size_t i = 0; i < out.tets.size(); ++i) item[size_t(fill[size_t(out.tets[i])]++)] = int32_t(i / 4);
    std::vector<uint8_t> outer(m, 0);
    for (size_t i = 0; i < m; ++i) {  // a corner inside the solid has all eight cells around it
        const Vec3 g = (out.verts[i] - low) * (1.0f / cell);
        const int x = int(g.x + 0.5f), y = int(g.y + 0.5f), z = int(g.z + 0.5f);
        for (int k = 0; k < 8; ++k) {
            const int cx = x - (k & 1), cy = y - ((k >> 1) & 1), cz = z - (k >> 2);
            if (cx < 0 || cy < 0 || cz < 0 || cx >= nx || cy >= ny || cz >= nz || !in[size_t(cx) + size_t(nx) * (size_t(cy) + size_t(ny) * size_t(cz))]) outer[i] = 1;
        }
    }
    const float least = 0.15f * cell * cell * cell;  // of 6 V; the small tetrahedra have 1, the middle one 2
    for (size_t i = 0; i < m; ++i) {
        if (!outer[i]) continue;
        const Vec3 p = out.verts[i];
        Vec3 best = p;
        float d2 = 1e30f;
        for (int k = 0; k < count; ++k) {
            const Vec3 q = nearestOnTriangle(p, v[t[3 * k]], v[t[3 * k + 1]], v[t[3 * k + 2]]);
            const float l = lengthSq(q - p);
            if (l < d2) { d2 = l; best = q; }
        }
        for (float share = 1; share > 0.1f; share *= 0.5f) {
            out.verts[i] = p + (best - p) * share;
            bool good = true;
            for (int32_t k = start[i]; k < start[i + 1] && good; ++k) {
                const int32_t* e = &out.tets[size_t(item[size_t(k)]) * 4];
                good = volume6(out.verts[size_t(e[0])], out.verts[size_t(e[1])], out.verts[size_t(e[2])], out.verts[size_t(e[3])]) > least;
            }
            if (good) break;
            out.verts[i] = p;
        }
    }
    return out;
}

TetMesh hullTets(const Hull& h, float cell) {
    std::vector<uint32_t> t;
    for (int f = 0; f < h.faceCount(); ++f)
        for (int k = h.faceStart[size_t(f)] + 1; k + 1 < h.faceStart[size_t(f) + 1]; ++k) {
            t.push_back(h.faceVerts[h.faceStart[size_t(f)]]);
            t.push_back(h.faceVerts[size_t(k)]);
            t.push_back(h.faceVerts[size_t(k) + 1]);
        }
    return meshTets(h.verts.data(), int(h.verts.size()), t.data(), int(t.size() / 3), cell);
}

}  // namespace d3::phys::dim3::soft

namespace d3::phys::dim3 {

using soft::Object;

// ---------------------------------------------------------------- skins

SoftSkin SoftWorld::bindSkin(int object, const Vec3* verts, int count) const {
    SoftSkin s;
    const Object* o = d_->get(object);
    if (!o || o->kind != SoftKind::Body || !verts || count <= 0) return s;
    struct Tet { int32_t p[4]; Vec3 x, r[3]; };
    std::vector<Tet> tets;
    Aabb box;
    for (const soft::TetBlock& b : o->tets.blocks)
        for (int l = 0; l < 4; ++l) {
            if (!(b.volume[l] > 0)) continue;
            Tet t;
            for (int j = 0; j < 4; ++j) t.p[j] = b.p[j][l];
            const Vec3 a = o->restAt[size_t(t.p[0])], e1 = o->restAt[size_t(t.p[1])] - a, e2 = o->restAt[size_t(t.p[2])] - a, e3 = o->restAt[size_t(t.p[3])] - a;
            const float k = 1.0f / dot(e1, cross(e2, e3));
            t.x = a;
            t.r[0] = cross(e2, e3) * k; t.r[1] = cross(e3, e1) * k; t.r[2] = cross(e1, e2) * k;
            tets.push_back(t);
            for (int32_t i : t.p) box = unite(box, {o->restAt[size_t(i)], o->restAt[size_t(i)]});
        }
    // tetrahedra by cells of a coarse grid
    const float cell = maxf(2 * o->cell, 1e-4f);
    const Vec3 size = box.hi - box.lo;
    const int dim[3] = {std::min(64, int(size.x / cell) + 1), std::min(64, int(size.y / cell) + 1), std::min(64, int(size.z / cell) + 1)};
    auto slot = [&](float v, int a) { return std::clamp(int((v - get(box.lo, a)) / get(size, a) * float(dim[a])), 0, dim[a] - 1); };
    std::vector<std::vector<int32_t>> cells(size_t(dim[0]) * size_t(dim[1]) * size_t(dim[2]));
    for (size_t i = 0; i < tets.size(); ++i) {
        Aabb b;
        for (int32_t p : tets[i].p) b = unite(b, {o->restAt[size_t(p)], o->restAt[size_t(p)]});
        for (int z = slot(b.lo.z, 2); z <= slot(b.hi.z, 2); ++z) for (int y = slot(b.lo.y, 1); y <= slot(b.hi.y, 1); ++y) for (int x = slot(b.lo.x, 0); x <= slot(b.hi.x, 0); ++x)
            cells[size_t(x + dim[0] * (y + dim[1] * z))].push_back(int32_t(i));
    }
    for (int i = 0; i < count; ++i) {
        const Vec3 p = finite(verts[i]) ? verts[i] : box.lo;
        float best = -1e30f, w[4] = {1, 0, 0, 0};
        int32_t who = 0;
        auto test = [&](int32_t k) {
            const Tet& t = tets[size_t(k)];
            const Vec3 d = p - t.x;
            const float b1 = dot(t.r[0], d), b2 = dot(t.r[1], d), b3 = dot(t.r[2], d), b0 = 1 - b1 - b2 - b3;
            const float least = minf(minf(b0, b1), minf(b2, b3));
            if (least > best) { best = least; who = k; w[0] = b0; w[1] = b1; w[2] = b2; w[3] = b3; }
        };
        for (int32_t k : cells[size_t(slot(p.x, 0) + dim[0] * (slot(p.y, 1) + dim[1] * slot(p.z, 2)))]) test(k);
        if (best < -0.5f) for (size_t k = 0; k < tets.size(); ++k) test(int32_t(k));  // outside: the tetrahedron that has to stretch least
        for (int j = 0; j < 4; ++j) { s.tet.push_back(tets[size_t(who)].p[j]); s.weight.push_back(w[j]); }
    }
    return s;
}

void SoftWorld::skinPositions(int object, const SoftSkin& s, float* out, int stride) const {
    const Object* o = d_->get(object);
    if (!o || !out) return;
    for (int i = 0; i < s.count(); ++i, out += stride) {
        float x = 0, y = 0, z = 0;
        for (size_t j = 0; j < 4; ++j) {
            const size_t p = size_t(s.tet[size_t(i) * 4 + j]);
            const float w = s.weight[size_t(i) * 4 + j];
            if (p >= size_t(o->n)) continue;
            x += w * o->x[p]; y += w * o->y[p]; z += w * o->z[p];
        }
        out[0] = x; out[1] = y; out[2] = z;
    }
}

// ---------------------------------------------------------------- strands between strands

StrandFollowers SoftWorld::makeFollowers(int object, const Vec3* roots, int count) const {
    StrandFollowers f;
    const Object* o = d_->get(object);
    if (!o || o->kind != SoftKind::Strands || !roots || count <= 0) return f;
    for (int i = 0; i < count; ++i) {
        float d2[3] = {1e30f, 1e30f, 1e30f};
        int32_t who[3] = {0, 0, 0};
        for (int s = 0; s < o->strands; ++s) {
            const float l = lengthSq(roots[i] - o->restAt[size_t(strandVertex(object, s, 0))]);
            int at = 3;
            while (at > 0 && l < d2[at - 1]) --at;
            for (int j = 2; j > at; --j) { d2[j] = d2[j - 1]; who[j] = who[j - 1]; }
            if (at < 3) { d2[at] = l; who[at] = s; }
        }
        float w[3], sum = 0;
        for (int j = 0; j < 3; ++j) { w[j] = j < o->strands ? 1.0f / (d2[j] + 1e-10f) : 0.0f; sum += w[j]; }
        for (int j = 0; j < 3; ++j) {
            f.guide.push_back(who[j]);
            f.weight.push_back(w[j] / sum);
            f.offset.push_back(roots[i] - o->restAt[size_t(strandVertex(object, who[j], 0))]);
        }
    }
    return f;
}

void SoftWorld::followerPositions(int object, const StrandFollowers& f, float* out, int stride) const {
    const Object* o = d_->get(object);
    if (!o || o->kind != SoftKind::Strands || !out) return;
    // how the frame of the strands is turned now, from the pose of the roots
    const Quat q = o->rootTurn;
    for (int i = 0; i < f.count(); ++i) {
        Vec3 off;
        size_t base[3];
        for (size_t j = 0; j < 3; ++j) {
            const size_t e = size_t(i) * 3 + j;
            off += f.offset[e] * f.weight[e];
            const int g = f.guide[e] < o->strands ? f.guide[e] : 0;
            base[j] = size_t(g / 4 * 4 * o->points + g % 4);
        }
        off = rotate(q, off);
        for (size_t k = 0; k < size_t(o->points); ++k, out += stride) {
            Vec3 p = off;
            for (size_t j = 0; j < 3; ++j) p += soft::at(*o, int(base[j] + 4 * k)) * f.weight[size_t(i) * 3 + j];
            out[0] = p.x; out[1] = p.y; out[2] = p.z;
        }
    }
}

// ---------------------------------------------------------------- dents

DentMesh::DentMesh(const Vec3* v, int n, const uint32_t* t, int count) {
    if (!v || n <= 0) return;
    rest_.assign(v, v + n);
    if (t) for (int i = 0; i < count; ++i) if (t[3 * i] < uint32_t(n) && t[3 * i + 1] < uint32_t(n) && t[3 * i + 2] < uint32_t(n)) tris_.insert(tris_.end(), t + 3 * i, t + 3 * i + 3);
    pos_ = rest_;
    updateNormals();
}

float DentMesh::hit(Vec3 point, Vec3 direction, float energy) {
    const Vec3 dir = normalize(direction);
    if (!(energy >= params.minEnergy) || !std::isfinite(energy) || !finite(point) || !finite(dir) || lengthSq(dir) == 0 || !(params.yieldPressure > 0) || !(params.radius > 0)) return 0;
    // A bowl of radius R and depth D, D (1 - r^2 / R^2)^2, holds pi R^2 D / 3. Small dents keep D = 0.3 R.
    const float volume = energy / params.yieldPressure;
    const float R = minf(params.radius, det::cbrt(volume / 0.314159265f)), D = minf(3 * volume / (3.14159265f * R * R), params.maxDepth);
    const float crumple = clampf(params.crumple, 0, 1);
    bool any = false;
    for (size_t i = 0; i < pos_.size(); ++i) {
        const float r2 = lengthSq(pos_[i] - point) / (R * R);
        if (r2 >= 1) continue;
        uint32_t noise = uint32_t(i) * 2654435761u;
        noise ^= noise >> 15;
        const float bowl = D * (1 - r2) * (1 - r2) * (1 - crumple * float(noise & 1023u) * (1.0f / 1023.0f));
        Vec3 off = pos_[i] + dir * bowl - rest_[i];
        const float l = length(off);
        if (l > params.maxDepth) off = off * (params.maxDepth / l);
        pos_[i] = rest_[i] + off;
        any = true;
    }
    if (!any) return 0;
    updateNormals();
    ++version_;
    return D;
}

int DentMesh::apply(const World& w, int body) {
    if (!w.alive(body)) return 0;
    const DVec3 at = w.worldPosition(body);
    const Quat q = w.rotation(body);
    int n = 0;
    for (const HitEvent& e : w.hits()) {
        if (e.bodyA != body && e.bodyB != body) continue;
        const Vec3 in = e.bodyA == body ? -e.normal : e.normal;
        n += hit(invRotate(q, between(at, DVec3{e.point})), invRotate(q, in), 0.5f * e.impulse * e.speed) > 0;
    }
    return n;
}

void DentMesh::repair(float share) {
    share = share >= 0 ? minf(share, 1.0f) : 0.0f;
    for (size_t i = 0; i < pos_.size(); ++i) pos_[i] = share >= 1 ? rest_[i] : pos_[i] + (rest_[i] - pos_[i]) * share;
    updateNormals();
    ++version_;
}

float DentMesh::damage() const {
    double sum = 0;
    for (size_t i = 0; i < pos_.size(); ++i) sum += double(length(pos_[i] - rest_[i]));
    return pos_.empty() ? 0.0f : float(sum / double(pos_.size()) / double(maxf(params.maxDepth, 1e-6f)));
}

void DentMesh::updateNormals() {
    normal_.assign(pos_.size(), Vec3{});
    for (size_t t = 0; t + 2 < tris_.size(); t += 3) {
        const uint32_t a = tris_[t], b = tris_[t + 1], c = tris_[t + 2];
        const Vec3 s = cross(pos_[b] - pos_[a], pos_[c] - pos_[a]);
        normal_[a] += s; normal_[b] += s; normal_[c] += s;
    }
    for (Vec3& n : normal_) n = normalize(n);
}

uint64_t DentMesh::stateHash() const {
    StateHash h;
    for (const Vec3& p : pos_) { h.f32(p.x); h.f32(p.y); h.f32(p.z); }
    return h.value();
}

}  // namespace d3::phys::dim3
