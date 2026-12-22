// D3 Physics 3D: cutting convex solids. Internal; the public side is d3/physics/d3/fracture.h.
//
// A Voronoi cell is the solid cut by the planes half way to the other seeds, nearest seeds first,
// until the rest are too far away to matter (the "security radius" of C. Rycroft, Voro++, 2009,
// https://math.lbl.gov/voro++/). Every cell is made on its own from the same solid, so cells can be
// made on any number of threads. Doubles inside, floats in the finished hulls; + - * / sqrt only.
#pragma once

#include <cmath>
#include <cstdint>
#include <memory>
#include <vector>

#include "d3/physics/d3/geometry.h"

namespace d3 { class Jobs; struct Rng; }

namespace d3::phys::dim3::cut {

struct V { double x = 0, y = 0, z = 0; };
inline V operator+(V a, V b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
inline V operator-(V a, V b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
inline V operator-(V a) { return {-a.x, -a.y, -a.z}; }
inline V operator*(V a, double s) { return {a.x * s, a.y * s, a.z * s}; }
inline V& operator+=(V& a, V b) { a.x += b.x; a.y += b.y; a.z += b.z; return a; }
inline double dot(V a, V b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
inline V cross(V a, V b) { return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x}; }
inline double len(V a) { return std::sqrt(dot(a, a)); }
inline V unit(V a) { const double l = len(a); return l > 0 ? a * (1.0 / l) : V{}; }
inline V toV(Vec3 a) { return {double(a.x), double(a.y), double(a.z)}; }
inline Vec3 toF(V a) { return {float(a.x), float(a.y), float(a.z)}; }
inline void frame(V n, V& t1, V& t2) {
    t1 = unit(cross(n, std::fabs(n.x) < 0.57735 ? V{1, 0, 0} : (std::fabs(n.y) < 0.57735 ? V{0, 1, 0} : V{0, 0, 1})));
    t2 = cross(n, t1);
}

// A convex solid on the operating table: vertex loops per face, counter-clockwise from outside.
struct Poly {
    static constexpr int kVerts = 128, kFaces = 96, kLoops = 768;
    int nv = 0, nf = 0;
    double x[kVerts], y[kVerts], z[kVerts];
    V n[kFaces];
    double d[kFaces];         // dot(n, x) = d
    int32_t tag[kFaces];      // who made the face, see below
    uint16_t start[kFaces + 1] = {0};
    uint8_t loop[kLoops];
    V at(int i) const { return {x[i], y[i], z[i]}; }
    void copyFrom(const Poly& o);
};
// Tags: 0.. = the seed on the other side of the crack; kRegion - k = plane k that separates a damaged
// region from the rest; kSkin - f = face f of the original solid.
constexpr int32_t kRegion = -1000, kSkin = -2000;

bool fromHull(const Hull& h, Poly& p);

enum class Clip { Same, Empty, Cut, Failed };
// Keeps dot(n, x) <= d. Corners within eps of the plane count as lying on it.
Clip clip(const Poly& in, V n, double d, int32_t tag, double eps, Poly& out);
// The same, but never fails: moves the plane by a few eps if the solid is too awkward. `failures`
// counts the hopeless cases (the plane is then ignored).
Clip clipSafe(const Poly& in, V n, double d, int32_t tag, double eps, Poly& out, int* failures = nullptr);

double volumeOf(const Poly& p, V* centroid = nullptr);
double faceArea(const Poly& p, int face, V* centroid = nullptr);

// A finished piece: its hull, relative to `origin` (which is close to the centroid).
struct Cell {
    std::shared_ptr<const Hull> hull;
    V origin;
    std::vector<int32_t> tags;     // per face of the hull
    double volume = 0;
    double cracked = 0;            // m^2 of faces with a tag >= 0
    int seed = 0;
};
// Null hull when it is too thin to be a body. Needs at most Hull::kMaxVerts corners.
bool finish(const Poly& p, Cell& out);

// Distance measured with a ruler that is `stretch` times longer along `axis`: cells grow long that way.
struct Metric {
    V axis;
    double k = 1;                  // 1 / stretch^2
    V of(V u) const { return k == 1 ? u : u + axis * ((k - 1) * dot(axis, u)); }
    double sq(V u) const { const double a = k == 1 ? 0 : dot(axis, u); return dot(u, u) + (k - 1) * a * a; }
};

struct CutStats { int clips = 0, failures = 0, lost = 0; };

// Cuts `solid` into the cells of the seeds, in the order of the seeds; empty cells are left out. A
// cell with too many corners for a hull becomes two. The cells fill the solid exactly.
void voronoi(const Poly& solid, const std::vector<V>& seeds, const Metric& metric, double eps, std::vector<Cell>& out, Jobs* jobs, CutStats* stats = nullptr);

// ---------------------------------------------------------------- where two solids touch

struct Patch {
    V center, n, t1;               // n: from A to B; t1 in the plane
    double area = 0;
    double i1 = 0, i2 = 0;         // second moments of the area about t1 and t2 = n x t1, m^4
    double c1 = 0, c2 = 0;         // farthest corner from the t1 and t2 axes, m
};
// The largest pair of facing flat faces no more than `gap` apart (or overlapping by it). All in the
// frame in which the poses are given.
bool patchOf(const Hull& a, const Transform& ta, const Hull& b, const Transform& tb, double gap, Patch& out);

std::shared_ptr<const Hull> boxHull(Vec3 half);                  // like makeBoxHull, forty times faster
std::shared_ptr<const Hull> ballHull(float radius);              // 42 corners, the volume of the ball
std::shared_ptr<const Hull> capsuleHull(float half, float radius);  // axis Y, the volume of the capsule

}  // namespace d3::phys::dim3::cut
