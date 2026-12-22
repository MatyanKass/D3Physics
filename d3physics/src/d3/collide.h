// D3 Physics 3D: narrow phase. Where and how deep do two shapes touch?
//
// Everything happens in the frame of shape A, so a contact 5 km from the origin is as exact as
// one at the origin. Normals point from A to B.
#pragma once

#include <cstdint>
#include <type_traits>

#include "d3/physics/d3/geometry.h"
#include "d3/physics/d3/world.h"

namespace d3::phys::dim3 {

// One convex shape as the narrow phase sees it.
struct Convex {
    ShapeType type = ShapeType::Sphere;
    Vec3 half;           // box half extents; capsule: half.y is the half length of the segment
    float radius = 0;    // sphere, capsule
    const Hull* hull = nullptr;
};

// Room for up to N of something, not cleared: clearing these arrays was a tenth of the time of two hulls.
template <class T, int N> struct Scratch {
    static_assert(std::is_trivially_copyable_v<T> && std::is_trivially_destructible_v<T>);
    alignas(T) unsigned char raw[size_t(N) * sizeof(T)];
    operator T*() { return reinterpret_cast<T*>(raw); }
    operator const T*() const { return reinterpret_cast<const T*>(raw); }
};

struct LocalPoint {
    Vec3 p;            // on the surface of A
    float s = 0;       // gap along the normal, negative = overlap; the point on B is p + n * s
    uint32_t id = 0;   // which features meet here: the same id next step means the same contact
};
struct LocalManifold {
    Vec3 n;
    int count = 0;
    float gap = 0;     // when count is 0: the shapes are at least this far apart
    LocalPoint pts[4];
};

// A flat piece of a mesh, a height field or a voxel wall: 3 or 4 corners, solid behind.
struct Facet {
    Vec3 v[4];
    int count = 3;
    Vec3 n;
    uint8_t edgeFlags = 15;  // bit k: v[k] -> v[k+1] sticks out; see Triangle::edgeFlags
    uint8_t material = 0;
    int index = 0;
};
Facet facetOf(const Triangle& t, const Transform& toA);  // in the frame of A, scaled by nothing

// Points closer than `margin` are reported even when the shapes do not touch yet.
// `cache` remembers the axis that worked last time (0 = nothing); it speeds up the next call.
void collide(const Convex& a, const Convex& b, const Transform& bInA, float margin, uint32_t& cache, LocalManifold& out);

// A convex against the half space dot(n, x) <= d (frame of A).
void collidePlane(const Convex& a, Vec3 n, float d, float margin, LocalManifold& out);

// A convex against one facet (frame of A). Contacts across a flat or concave edge use the facet
// normal, so a box does not trip over the seams of a floor. With `every` (room for kFacetPoints) all
// points go there instead of out.pts and out.count may be more than 4: choosing four per facet and then
// four of those does not find the corners that hold the body.
constexpr int kFacetPoints = Hull::kMaxVerts * 2 + 8;
void collideFacet(const Convex& a, const Facet& f, float margin, LocalManifold& out, LocalPoint* every = nullptr);

// Picks 4 points that hold the body as well as all of them would: the outer corners and the deepest.
int reducePoints(LocalPoint* pts, int count, Vec3 n);

// ---------------------------------------------------------------- shape helpers

Aabb localBounds(const Convex& c);
Vec3 support(const Convex& c, Vec3 dir);        // farthest point of the surface
// At least so far apart, seen along the line between the two origins and with a hull taken as its box.
// Cheap, may be far too small; for pairs that only fly past each other.
float apartAtLeast(const Convex& a, const Convex& b, const Transform& bInA);
ConvexPoints pointsOf(const Convex& c, Vec3 (&storage)[8]);  // for GJK
MassProps massOf(const Convex& c, float density);

}  // namespace d3::phys::dim3
