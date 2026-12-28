// D3 Physics 3D: collision geometry.
//
// Cooked, immutable data that many shapes can share: convex hulls, triangle meshes, height
// fields and voxel grids. Worlds keep them by shared pointer, so copying a world (= taking a
// snapshot) does not copy a level.
//
// Conventions: right-handed, faces are counter-clockwise seen from outside, plane normals point
// outwards, SI units.
#pragma once

#include <algorithm>
#include <cstdint>
#include <memory>
#include <vector>

#include "d3/physics/d3/math3.h"

namespace d3::phys::dim3 {

struct MassProps {
    float mass = 0;
    Vec3 center;
    Sym3 inertia;  // about `center`
};

// ---------------------------------------------------------------- convex hull

struct HullEdge { uint8_t v0, v1, f0, f1; };  // v0 -> v1 runs counter-clockwise on face f0

struct Hull {
    static constexpr int kMaxVerts = 64;
    std::vector<Vec3> verts;
    std::vector<Vec3> normals;        // one per face
    std::vector<float> offsets;       // dot(normal, x) = offset on the face
    std::vector<uint16_t> faceStart;  // faces + 1 entries into faceVerts
    std::vector<uint8_t> faceVerts;
    std::vector<HullEdge> edges;
    Aabb bounds;
    float volume = 0;
    Vec3 centroid;
    Sym3 unitInertia;                 // about the centroid, density 1
    float innerRadius = 0;            // of the largest ball around the centroid that fits inside
    // For the air: the silhouette along each axis, m^2; the share of it that is flat faces square to the axis (1: a
    // box, 0: the side of a barrel); the middle of the surface, where the air pushes.
    Vec3 shadow, flat, skin;
    int faceCount() const { return int(normals.size()); }
};

// Convex hull of a point cloud. Coplanar triangles are merged into polygons (contact points need
// real faces). At most maxVerts vertices are kept, the most important ones first.
// Returns null if the points are flat, too few, or not finite.
std::shared_ptr<const Hull> buildHull(const Vec3* points, int count, int maxVerts = 32);
void measureSkin(Hull& h);   // fills shadow, flat and skin from the faces; buildHull and the others below do it
std::shared_ptr<const Hull> makeBoxHull(Vec3 half);
std::shared_ptr<const Hull> makeCylinderHull(float radius, float halfHeight, int sides = 20);  // axis Y
std::shared_ptr<const Hull> makeConeHull(float radius, float height, int sides = 20);           // axis Y, base at -height/4

// The solid part on the inner side of a plane (dot(n, x) <= d); null if nothing (or everything
// thinner than `tolerance`) is left.
std::shared_ptr<const Hull> clipHull(const Hull& h, Vec3 n, float d, float tolerance = 1e-4f);

// What the narrow phase needs, without owning it: a hull, a box or a triangle.
struct HullView {
    const Vec3* verts = nullptr;
    const Vec3* normals = nullptr;
    const float* offsets = nullptr;
    const uint16_t* faceStart = nullptr;
    const uint8_t* faceVerts = nullptr;
    const HullEdge* edges = nullptr;
    int vertCount = 0, faceCount = 0, edgeCount = 0;
};
HullView viewOf(const Hull& h);
struct BoxHullStorage { Vec3 v[8]; float d[6]; };
HullView viewOfBox(Vec3 half, BoxHullStorage& storage);

// ---------------------------------------------------------------- triangle mesh

struct Triangle {
    Vec3 v[3];
    int index = 0;       // in the mesh; cell * 2 + 0/1 in a height field
    uint8_t material = 0;
    // Bit k: the edge v[k] -> v[k+1] sticks out (convex) or is open, so a body may touch it from
    // the side. A cleared bit means flat or concave: contacts there use the triangle normal, which
    // is what keeps a box from tripping over the seams of a flat floor.
    uint8_t edgeFlags = 7;
};

struct TriMesh {
    std::vector<Vec3> verts;
    std::vector<uint32_t> indices;    // 3 per triangle, in tree order
    std::vector<uint8_t> materials;   // per triangle, may be empty
    std::vector<uint8_t> edgeFlags;
    // Tree: four children per node. child >= 0: node index; child < 0: ~(first << 3 | count - 1).
    struct alignas(16) Node { float lox[4], loy[4], loz[4], hix[4], hiy[4], hiz[4]; int32_t child[4]; };
    std::vector<Node> nodes;
    Aabb bounds;
    int triangleCount() const { return int(indices.size() / 3); }
    Triangle triangle(int i) const;
};
// Triangles thinner than a hair are dropped. `materials` may be null.
std::shared_ptr<const TriMesh> buildMesh(const Vec3* verts, int vertCount, const uint32_t* indices, int triCount, const uint8_t* materials = nullptr);

// ---------------------------------------------------------------- height field and voxels

struct HeightField {
    int nx = 0, nz = 0;            // samples
    float cell = 1;                // m between samples
    std::vector<float> heights;    // nx * nz, row z first; centred: x from -(nx-1)/2*cell
    std::vector<uint8_t> materials;  // per cell (nx-1)*(nz-1), 255 = hole; may be empty
    float lo = 0, hi = 0;
    Vec3 vertex(int x, int z) const { return {(float(x) - 0.5f * float(nx - 1)) * cell, heights[size_t(z) * size_t(nx) + size_t(x)], (float(z) - 0.5f * float(nz - 1)) * cell}; }
    float heightAt(float x, float z) const;  // local, clamped to the border
};
std::shared_ptr<const HeightField> makeHeightField(int nx, int nz, float cell, std::vector<float> heights, std::vector<uint8_t> materials = {});

// A block world: 0 = empty, anything else is the material of a solid cube.
struct VoxelGrid {
    int nx = 0, ny = 0, nz = 0;
    float cell = 1;
    std::vector<uint8_t> solid;  // x + nx * (y + ny * z); the corner of cell (0,0,0) is the local origin
    uint8_t at(int x, int y, int z) const {
        if (x < 0 || y < 0 || z < 0 || x >= nx || y >= ny || z >= nz) return 0;
        return solid[size_t(x) + size_t(nx) * (size_t(y) + size_t(ny) * size_t(z))];
    }
};

// ---------------------------------------------------------------- visiting triangles

// Calls fn(const Triangle&) for the triangles whose boxes touch `box` (all in the local space of
// the geometry), always in the same order.
template <class F> void forTriangles(const TriMesh& m, const Aabb& box, F&& fn);
template <class F> void forTriangles(const HeightField& h, const Aabb& box, F&& fn);
template <class F> void forTriangles(const VoxelGrid& g, const Aabb& box, F&& fn);

struct RayCastOut { float fraction = 1; Vec3 normal; int triangle = -1; uint8_t material = 0; };
// A ray that misses by less than the rounding error, or by `slack` (m), hits: no ray slips between two triangles.
bool rayTriangle(Vec3 o, Vec3 d, const Triangle& t, float maxFraction, RayCastOut& out, float slack = 0);
bool rayCast(const TriMesh& m, Vec3 o, Vec3 d, float maxFraction, RayCastOut& out);
bool rayCast(const HeightField& h, Vec3 o, Vec3 d, float maxFraction, RayCastOut& out);
bool rayCast(const VoxelGrid& g, Vec3 o, Vec3 d, float maxFraction, RayCastOut& out);
bool rayCast(const HullView& h, Vec3 o, Vec3 d, float maxFraction, RayCastOut& out);

// ---------------------------------------------------------------- convex distance (GJK)

// A convex body as "points + rounding radius": a ball is 1 point, a capsule 2, a box 8.
struct ConvexPoints {
    const Vec3* pts = nullptr;
    int count = 0;
    float radius = 0;
};
struct DistanceOut {
    float distance = 0;   // between the surfaces, 0 when they overlap
    Vec3 pointA, pointB;  // on the surfaces, in the frame of A
    Vec3 normal;          // from A to B (frame of A); zero when the cores overlap
    int iterations = 0;
    int featureCount = 0; // points in the final simplex
};
// `bInA`: where B is, seen from A.
DistanceOut convexDistance(const ConvexPoints& a, const ConvexPoints& b, const Transform& bInA);

struct CastOut { bool hit = false; float fraction = 1; Vec3 normal, point; };  // normal from A to B, frame of A
// B moves by `translation` (frame of A). hit with fraction 0 when they touch at the start.
CastOut convexCast(const ConvexPoints& a, const ConvexPoints& b, const Transform& bInA, Vec3 translation, float maxFraction = 1);

// ---------------------------------------------------------------- implementation of the visitors

namespace detail {
inline bool boxOverlap(Vec3 lo, Vec3 hi, const Aabb& b) {
    return lo.x <= b.hi.x && b.lo.x <= hi.x && lo.y <= b.hi.y && b.lo.y <= hi.y && lo.z <= b.hi.z && b.lo.z <= hi.z;
}
int nodeOverlap(const TriMesh::Node& n, const Aabb& box);  // bit per child
uint8_t heightEdgeFlags(const HeightField& h, int x, int z, int half);
// Kept within +-1e9: a larger float has no int, and what the CPUs make of it differs.
inline int cellFloor(float v) { v = v > -1e9f ? (v < 1e9f ? v : 1e9f) : -1e9f; const int i = int(v); return v < float(i) ? i - 1 : i; }
}  // namespace detail

template <class F> void forTriangles(const TriMesh& m, const Aabb& box, F&& fn) {
    if (m.nodes.empty()) return;
    int32_t stack[96];
    int top = 0;
    stack[top++] = 0;
    while (top > 0) {
        const int32_t id = stack[--top];
        if (id < 0) {
            const uint32_t code = uint32_t(~id);
            const int first = int(code >> 3), count = int(code & 7u) + 1;
            for (int i = first; i < first + count; ++i) {
                const Triangle t = m.triangle(i);
                if (detail::boxOverlap(vmin(t.v[0], vmin(t.v[1], t.v[2])), vmax(t.v[0], vmax(t.v[1], t.v[2])), box)) fn(t);
            }
            continue;
        }
        const TriMesh::Node& n = m.nodes[size_t(id)];
        const int hits = detail::nodeOverlap(n, box);
        for (int k = 3; k >= 0; --k)
            if ((hits >> k) & 1) stack[top++] = n.child[k];
    }
}

template <class F> void forTriangles(const HeightField& h, const Aabb& box, F&& fn) {
    if (box.lo.y > h.hi || box.hi.y < h.lo) return;
    const float ox = 0.5f * float(h.nx - 1), oz = 0.5f * float(h.nz - 1), k = 1.0f / h.cell;
    const int x0 = std::max(0, detail::cellFloor(box.lo.x * k + ox)), x1 = std::min(h.nx - 2, detail::cellFloor(box.hi.x * k + ox));
    const int z0 = std::max(0, detail::cellFloor(box.lo.z * k + oz)), z1 = std::min(h.nz - 2, detail::cellFloor(box.hi.z * k + oz));
    for (int z = z0; z <= z1; ++z)
        for (int x = x0; x <= x1; ++x) {
            const int cell = z * (h.nx - 1) + x;
            const uint8_t mat = h.materials.empty() ? uint8_t(0) : h.materials[size_t(cell)];
            if (mat == 255) continue;
            const Vec3 a = h.vertex(x, z), b = h.vertex(x + 1, z), c = h.vertex(x, z + 1), d = h.vertex(x + 1, z + 1);
            const float lo = minf(minf(a.y, b.y), minf(c.y, d.y)), hi = maxf(maxf(a.y, b.y), maxf(c.y, d.y));
            if (lo > box.hi.y || hi < box.lo.y) continue;
            Triangle t;
            t.material = mat;
            t.v[0] = a; t.v[1] = c; t.v[2] = b; t.index = cell * 2; t.edgeFlags = detail::heightEdgeFlags(h, x, z, 0);
            fn(t);
            t.v[0] = d; t.v[1] = b; t.v[2] = c; t.index = cell * 2 + 1; t.edgeFlags = detail::heightEdgeFlags(h, x, z, 1);
            fn(t);
        }
}

// Only faces between a solid and an empty cell exist, so a body never feels the inside of a wall.
template <class F> void forTriangles(const VoxelGrid& g, const Aabb& box, F&& fn) {
    const float k = 1.0f / g.cell;
    const int x0 = std::max(0, detail::cellFloor(box.lo.x * k)), x1 = std::min(g.nx - 1, detail::cellFloor(box.hi.x * k));
    const int y0 = std::max(0, detail::cellFloor(box.lo.y * k)), y1 = std::min(g.ny - 1, detail::cellFloor(box.hi.y * k));
    const int z0 = std::max(0, detail::cellFloor(box.lo.z * k)), z1 = std::min(g.nz - 1, detail::cellFloor(box.hi.z * k));
    static const int kDir[6][3] = {{-1, 0, 0}, {1, 0, 0}, {0, -1, 0}, {0, 1, 0}, {0, 0, -1}, {0, 0, 1}};
    // corners of each face, counter-clockwise from outside
    static const int kFace[6][4][3] = {{{0, 0, 0}, {0, 0, 1}, {0, 1, 1}, {0, 1, 0}}, {{1, 0, 0}, {1, 1, 0}, {1, 1, 1}, {1, 0, 1}},
                                       {{0, 0, 0}, {1, 0, 0}, {1, 0, 1}, {0, 0, 1}}, {{0, 1, 0}, {0, 1, 1}, {1, 1, 1}, {1, 1, 0}},
                                       {{0, 0, 0}, {0, 1, 0}, {1, 1, 0}, {1, 0, 0}}, {{0, 0, 1}, {1, 0, 1}, {1, 1, 1}, {0, 1, 1}}};
    for (int z = z0; z <= z1; ++z)
        for (int y = y0; y <= y1; ++y)
            for (int x = x0; x <= x1; ++x) {
                const uint8_t mat = g.at(x, y, z);
                if (!mat) continue;
                for (int f = 0; f < 6; ++f) {
                    const int* d = kDir[f];
                    if (g.at(x + d[0], y + d[1], z + d[2])) continue;
                    Vec3 c[4];
                    uint8_t flags[4];
                    for (int i = 0; i < 4; ++i) {
                        const int* p = kFace[f][i];
                        const int* q = kFace[f][(i + 1) & 3];
                        c[i] = {float(x + p[0]) * g.cell, float(y + p[1]) * g.cell, float(z + p[2]) * g.cell};
                        // the neighbour across edge i lies in the direction both corners share, other than the face's own
                        int side[3];
                        for (int a = 0; a < 3; ++a) side[a] = d[a] != 0 ? 0 : (p[a] == q[a] ? (p[a] ? 1 : -1) : 0);
                        const bool wall = g.at(x + side[0] + d[0], y + side[1] + d[1], z + side[2] + d[2]) != 0;  // concave corner
                        const bool flat = g.at(x + side[0], y + side[1], z + side[2]) != 0;                       // the surface goes on
                        flags[i] = (wall || flat) ? 0 : 1;
                    }
                    Triangle t;
                    t.material = mat;
                    const int id = (x + g.nx * (y + g.ny * z)) * 6 + f;
                    t.v[0] = c[0]; t.v[1] = c[1]; t.v[2] = c[2]; t.index = id * 2;
                    t.edgeFlags = uint8_t(flags[0] | (flags[1] << 1));       // the diagonal c2 -> c0 is flat
                    fn(t);
                    t.v[0] = c[2]; t.v[1] = c[3]; t.v[2] = c[0]; t.index = id * 2 + 1;
                    t.edgeFlags = uint8_t(flags[2] | (flags[3] << 1));
                    fn(t);
                }
            }
}

}  // namespace d3::phys::dim3
