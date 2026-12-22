// D3 Physics 3D: the surface of particle matter, for drawing.
//
//   MatterSurface s;
//   s.update(matter);      // a distance field on a sparse grid: ray march it, or upload its bricks
//   s.buildMesh();         // and / or a closed triangle mesh
//   s.buildEllipsoids();   // and / or one flat ellipsoid per particle, for screen-space splats
//
// The field is the distance to the weighted mean of the particle centres near a point, less a radius (Zhu & Bridson
// 2005, "Animating sand as a fluid", https://doi.org/10.1145/1073204.1073298); centres are smoothed first and the
// ellipsoids follow the spread of the neighbours (Yu & Turk 2013, "Reconstructing surfaces of particle-based fluids
// using anisotropic kernels", https://doi.org/10.1145/2421636.2421641).
// The mesh is cut out of six tetrahedra per cell: no ambiguous cases, always closed, about twice the triangles that
// cubes would need.
//
// The grid is sparse: bricks of 8 x 8 x 8 nodes, only where matter is near, so drops scattered far and wide cost what
// they are, not the space between them.
//
// Limits: the field is a distance within half a spacing of the surface (to about 0.1 spacings); further away it is
// only right in sign. Matter that needs more than maxNodes gets coarser cells.
// Same input, same bits, on every CPU and with any number of threads (those of the ParticleMatter are used).
#pragma once

#include <cstdint>
#include <vector>

#include "d3/physics/d3/particles3d.h"

namespace d3::phys::dim3 {

struct MatterSurfaceParams {
    float cell = 0.75f;          // spacings, edge of a grid cell
    float reach = 2.2f;          // spacings, how far a particle is felt
    float radius = 0.9f;         // spacings; with the other values as they are, the mesh holds the volume of the particles
    float smooth = 0.6f;         // 0..1: how far centres move to the mean of their neighbours; needs radius 0.67 at 0, 1.05 at 1
    float flatness = 4;          // longest to shortest axis of an ellipsoid at most
    int maxNodes = 1500000;      // stored ones; cells grow until they fit (4 bytes each)
};

struct MatterEllipsoid {
    Vec3 centre;                 // relative to MatterSurface::origin()
    Vec3 axis[3];                // half axes, m, longest first, at right angles; all have the volume of one particle
    int index;                   // of the particle, now
};

class MatterSurface {
public:
    MatterSurfaceParams params;
    // The matter with this number, or all of it (-1).
    void update(const ParticleMatter& from, int matter = -1);
    void buildMesh();
    void buildEllipsoids();

    // ---- the field: node (x, y, z), 0 <= x < nx() and so on, lies at origin() + (x, y, z) * cell(); m, negative inside
    struct Brick { int32_t x, y, z; };           // holds the nodes 8 x .. 8 x + 7 and so on; sorted by z, y, x
    static constexpr int kBrick = 8, kBrickNodes = 512;
    const std::vector<Brick>& bricks() const { return bricks_; }
    const std::vector<float>& field() const { return field_; }  // [kBrickNodes * brick + x + 8 * (y + 8 * z)], x y z in the brick
    int brickAt(int x, int y, int z) const;      // number of a brick by its place; -1: none, all outside
    float value(int x, int y, int z) const;      // of a node; reach where there is no brick
    void dense(std::vector<float>& out) const;   // all nx() * ny() * nz() nodes, x fastest, e.g. for a 3D texture
    int nx() const { return nx_; }
    int ny() const { return ny_; }
    int nz() const { return nz_; }
    float cell() const { return cell_; }
    DVec3 origin() const { return origin_; }
    float distance(const DVec3& point) const;    // between the nodes; `reach` where nothing is near

    // ---- the mesh, relative to origin(); triangles run counter-clockwise seen from outside
    const std::vector<Vec3>& vertices() const { return vertices_; }
    const std::vector<Vec3>& normals() const { return normals_; }
    const std::vector<uint32_t>& indices() const { return indices_; }
    const std::vector<MatterEllipsoid>& ellipsoids() const { return ellipsoids_; }

    size_t memoryBytes() const;
    uint64_t stateHash() const;                  // of the field and the mesh

private:
    struct Bin { int32_t x, y, z, start; };      // particles close together; its edge is the reach
    struct Rows { int32_t from[9], to[9]; int count; };
    int binAt(int x, int y, int z) const;
    Rows around(const Bin& bin) const;           // the particles of a bin and its neighbours
    template <class F> void near(const Rows& rows, Vec3 p, F&& visit) const;
    void sortIntoBins();
    bool findBricks(double most);
    void fillBrick(int brick);
    int nx_ = 0, ny_ = 0, nz_ = 0;
    float cell_ = 0, reach_ = 0, radius_ = 0, spacing_ = 0;
    DVec3 origin_;
    Jobs* jobs_ = nullptr;
    std::vector<Vec3> raw_, centres_;            // by bins
    std::vector<float> soa_;                     // raw_ once more: all x, all y, all z
    std::vector<int32_t> who_, order_, spare_, counts_;
    std::vector<Bin> bins_;                      // sorted by z, y, x; one more at the end
    std::vector<int32_t> binSlots_, brickSlots_; // hash tables, never walked through
    std::vector<Brick> bricks_;
    std::vector<int32_t> pairs_, feltFirst_, felt_;  // which particles a brick feels
    std::vector<float> field_;
    // of the bricks the surface runs through
    std::vector<int32_t> cut_, vertexFirst_, indexFirst_;
    std::vector<uint8_t> edgeMask_;              // per node: which of the 7 edges that start there are cut
    std::vector<uint16_t> edgeFirst_;            // vertices of the brick before this node
    std::vector<Vec3> vertices_, normals_;
    std::vector<uint32_t> indices_;
    std::vector<MatterEllipsoid> ellipsoids_;
};

}  // namespace d3::phys::dim3
