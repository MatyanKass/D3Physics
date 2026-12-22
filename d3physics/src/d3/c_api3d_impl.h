// Shared by the files of the C interface.
#pragma once
#include "d3/core/jobs.h"
#include "d3/core/registry.h"
#include "d3/physics/c_api3d.h"
#include "d3/physics/d3/world.h"
#include <memory>

struct d3p3_world {
    std::unique_ptr<d3::phys::dim3::World> own;  // null: the world of a d3p3_sim
    d3::phys::dim3::World& w;
    d3::PropertyRegistry reg;                    // points into w
    std::unique_ptr<d3::Jobs> jobs;
    d3p3_world() : own(std::make_unique<d3::phys::dim3::World>()), w(*own) { w.registerProperties(reg, ""); }
    explicit d3p3_world(const d3::phys::dim3::World& o) : own(std::make_unique<d3::phys::dim3::World>(o)), w(*own) { w.setJobs(nullptr); w.registerProperties(reg, ""); }
    struct Borrow {};
    d3p3_world(d3::phys::dim3::World& o, Borrow) : w(o) { w.registerProperties(reg, ""); }
    d3p3_world(const d3p3_world&) = delete;
    d3p3_world& operator=(const d3p3_world&) = delete;
    ~d3p3_world() { if (own) w.setJobs(nullptr); }
};
struct d3p3_geometry {
    std::shared_ptr<const d3::phys::dim3::Hull> hull;
    std::shared_ptr<const d3::phys::dim3::TriMesh> mesh;
    std::shared_ptr<const d3::phys::dim3::HeightField> field;
    std::shared_ptr<const d3::phys::dim3::VoxelGrid> voxels;
};

namespace d3::phys::dim3::capi {
inline Vec3 in(d3p3_vec v) { return {v.x, v.y, v.z}; }
inline DVec3 in(d3p3_pos v) { return {v.x, v.y, v.z}; }
inline Quat in(d3p3_quat q) { return {q.x, q.y, q.z, q.w}; }
inline d3p3_vec out(Vec3 v) { return {v.x, v.y, v.z}; }
inline d3p3_pos out(const DVec3& v) { return {v.x, v.y, v.z}; }
inline d3p3_quat out(Quat q) { return {q.x, q.y, q.z, q.w}; }
}  // namespace d3::phys::dim3::capi
