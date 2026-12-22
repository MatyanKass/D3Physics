// D3 Physics 3D: the surface of particle matter, for drawing.
//
//   MatterSurface s;
//   s.update(matter);      // a distance field on a grid: ray march it, or upload it as a 3D texture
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
// Limits: the grid is one box around all particles, not sparse: matter scattered far and wide gets coarser cells
// (see maxNodes). The field is a distance within half a spacing of the
// surface (to about 0.1 spacings); further away it is only right in sign.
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
    int maxNodes = 1500000;      // cells grow until the grid fits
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

    // ---- the field: value [x + stride() * (y + ny() * z)] at origin() + (x, y, z) * cell(); m, negative inside
    int nx() const { return nx_; }
    int ny() const { return ny_; }
    int nz() const { return nz_; }
    int stride() const { return stride_; }
    float cell() const { return cell_; }
    DVec3 origin() const { return origin_; }
    const std::vector<float>& field() const { return field_; }
    float distance(const DVec3& point) const;    // between the nodes; `reach` where nothing is near

    // ---- the mesh, relative to origin(); triangles run counter-clockwise seen from outside
    const std::vector<Vec3>& vertices() const { return vertices_; }
    const std::vector<Vec3>& normals() const { return normals_; }
    const std::vector<uint32_t>& indices() const { return indices_; }
    const std::vector<MatterEllipsoid>& ellipsoids() const { return ellipsoids_; }

    size_t memoryBytes() const;
    uint64_t stateHash() const;                  // of the field and the mesh

private:
    template <class F> void near(Vec3 p, F&& visit) const;
    int nx_ = 0, ny_ = 0, nz_ = 0, stride_ = 0;
    int bx_ = 0, by_ = 0, bz_ = 0;               // bins of size reach
    float cell_ = 0, reach_ = 0, radius_ = 0, spacing_ = 0;
    DVec3 origin_;
    Jobs* jobs_ = nullptr;
    std::vector<float> field_, sums_;
    std::vector<Vec3> raw_, centres_;            // by bins
    std::vector<int32_t> who_, bins_, edges_, order_;
    std::vector<Vec3> vertices_, normals_;
    std::vector<uint32_t> indices_;
    std::vector<MatterEllipsoid> ellipsoids_;
};

}  // namespace d3::phys::dim3
