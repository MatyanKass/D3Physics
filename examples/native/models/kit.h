// A small modelling kit for the build machine: smooth bodies given by fields, meshed, cut along curves, thinned out.
//
// A field is a function that is negative inside, zero on the surface and grows by about 1 per metre. Bodies made that
// way have exact normals everywhere, so highlights run without dents however few triangles are left.
// Ideas: surface nets - S. F. Gibson, "Constrained Elastic Surface Nets" (1998); quadric error simplification -
// Garland and Heckbert, "Surface Simplification Using Quadric Error Metrics" (1997); smooth minimum - I. Quilez.
#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <functional>
#include <string>
#include <vector>

#include "det.h"
#include "models.h"

namespace models::kit {

constexpr double kPi = 3.14159265358979323846;

struct V { double x = 0, y = 0, z = 0; };
inline V operator+(V a, V b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
inline V operator-(V a, V b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
inline V operator-(V a) { return {-a.x, -a.y, -a.z}; }
inline V operator*(V a, double s) { return {a.x * s, a.y * s, a.z * s}; }
inline V& operator+=(V& a, V b) { a = a + b; return a; }
inline double dot(V a, V b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
inline V cross(V a, V b) { return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x}; }
inline double len(V a) { return std::sqrt(dot(a, a)); }
inline V unit(V a) { const double l = len(a); return l > 1e-300 ? a * (1 / l) : V{0, 1, 0}; }
inline V lerp(V a, V b, double t) { return a + (b - a) * t; }
inline double lerp(double a, double b, double t) { return a + (b - a) * t; }
inline double sq(double a) { return a * a; }
// 0 below a, 1 above b, twice smooth
inline double step(double a, double b, double x) { const double t = std::clamp((x - a) / (b - a), 0.0, 1.0); return t * t * t * (t * (t * 6 - 15) + 10); }
inline double bell(double x, double width) { const double t = x / width; return det::exp(-t * t); }
// Smooth minimum and maximum; k: how far around the edge the rounding reaches (a fillet of radius of about 1.5 k). Twice smooth.
inline double smin(double a, double b, double k) { if (k <= 0) return std::min(a, b); const double h = std::max(k - std::fabs(a - b), 0.0) / k; return std::min(a, b) - h * h * h * k / 6; }
inline double smax(double a, double b, double k) { return -smin(-a, -b, k); }

struct M3 { V x{1, 0, 0}, y{0, 1, 0}, z{0, 0, 1}; };   // columns
inline V operator*(const M3& m, V v) { return m.x * v.x + m.y * v.y + m.z * v.z; }
M3 turnX(double a); M3 turnY(double a); M3 turnZ(double a);
M3 operator*(const M3& a, const M3& b);

// A curve y(x) through the given points, twice smooth (natural cubic), straight outside of them.
class Curve {
public:
    Curve() = default;
    Curve(std::initializer_list<std::array<double, 2>> p);
    double operator()(double x) const { return at(x, false); }
    double slope(double x) const { return at(x, true); }
private:
    double at(double x, bool slope) const;
    std::vector<double> x_, y_, m_;   // m: second derivative
};

// A closed outline in a plane with rounded corners: signed distance, negative inside.
class Outline {
public:
    struct P { double x, y, r; };     // corner and its rounding radius
    Outline() = default;
    Outline(std::vector<P> corners, int arc = 8);
    double operator()(double x, double y) const;
    const std::vector<std::array<double, 2>>& points() const { return p_; }
private:
    std::vector<std::array<double, 2>> p_;
};
// Distance to an open line
double toLine(const std::vector<std::array<double, 2>>& line, double x, double y);
std::vector<std::array<double, 2>> smoothLine(const std::vector<std::array<double, 2>>& through, int perSpan = 8);

using Field = std::function<double(V)>;
V gradient(const Field& f, V p, double h = 1e-4);
V project(const Field& f, V p, int rounds = 4);
// Where a ray first gets into the body (or out of it). from itself if it does not within `most` metres
V reach(const Field& f, V from, V dir, double most = 3);
double boxField(V p, V half, double r);                       // rounded box, r inside of `half`
double capsuleField(V p, V a, V b, double r);

struct Tri { int v[3]; int label; };
struct Mesh {
    std::vector<V> p;
    std::vector<Tri> t;
    std::vector<uint8_t> hold;    // vertex lies on a cut line
    int add(V q) { p.push_back(q); hold.push_back(0); return int(p.size()) - 1; }
    void tri(int a, int b, int c, int label = 0) { if (a != b && b != c && a != c) t.push_back({{a, b, c}, label}); }
    void quad(int a, int b, int c, int d, int label = 0) { tri(a, b, c, label); tri(a, c, d, label); }
};

// The surface of f inside a box, cells of size h. half: only x >= 0 of a symmetric body, with its rim exactly on x = 0.
Mesh net(const Field& f, V lo, V hi, double h, bool half = false);
// Puts an edge line where g = 0 on the surface of f. where: only edges whose middle passes.
void cut(Mesh& m, const Field& f, const Field& g, const std::function<bool(V)>& where = nullptr);
void relabel(Mesh& m, const std::function<int(V middle, int label)>& f);
Mesh take(const Mesh& m, const std::function<bool(int label)>& which);   // a copy of some triangles
void drop(Mesh& m, const std::function<bool(int label)>& which);
void compact(Mesh& m);
void append(Mesh& m, const Mesh& more);
void flip(Mesh& m);
// Takes triangles away while the surface stays within `error` metres. Lines between labels and rims stay.
// f: vertices stay on it and triangles must not turn away from its normals. longest: of an edge, m.
void thin(Mesh& m, double error, const Field* f = nullptr, double longest = 1e9, size_t aim = 0, double lineError = -1);
// Moves a region (every triangle of `piece`) by `move` and joins its rim to where it was with walls into `walls`.
void sink(Mesh& piece, const std::function<V(V)>& move, Mesh* walls);
std::vector<std::vector<int>> rims(const Mesh& m);             // open edges as loops or lines, surface on the left

// What ends up in a model: corners with normals, one list per material.
struct Out {
    struct Corner { V p, n; double u = 0, v = 0, ao = 1, extra = 0; };
    struct Group { MaterialId material; std::vector<Corner> c; };   // three corners a triangle
    std::vector<Group> groups;
    std::vector<Corner>& of(MaterialId m);
    void tri(MaterialId m, Corner a, Corner b, Corner c);
    void quad(MaterialId m, const Corner& a, const Corner& b, const Corner& c, const Corner& d) { tri(m, a, b, c); tri(m, a, c, d); }
    size_t triangles() const;
};
using Uv = std::function<std::array<double, 2>(V p, V n)>;
Uv boxUv(double perMetre);                                     // from the side that the normal looks at
// With the normals of f, or by the angle between triangles (smooth below `crease` radians)
void put(Out& o, const Mesh& m, MaterialId mat, const Field& f, const Uv& uv = nullptr);
void put(Out& o, const Mesh& m, MaterialId mat, double crease, const Uv& uv = nullptr);
void put(Out& o, const Out& from, const M3& turn, V move, double scale = 1);
void mirror(Out& o, size_t from = 0);                          // adds x -> -x of everything
Out mirrored(const Out& o);

// Turned about the X axis (wheels) or the Y axis (barrels): profile points (radius, along), outside on the left when
// going along the profile with the axis to the right. sharp: hard edge at that point.
struct Turned { double r, a; bool sharp = false; double v = -1; };
void turnedX(Out& o, MaterialId m, const std::vector<Turned>& p, int sides, double u = 1, double from = 0, double to = 2 * kPi);
void turnedY(Out& o, MaterialId m, const std::vector<Turned>& p, int sides, double u = 1);
// A round bar along points
void tube(Out& o, MaterialId m, const std::vector<V>& line, double r, int sides, bool caps = true, double uvPerMetre = 1);
// Box with cut edges. grain: which axis the u of the texture follows (0 x, 1 y, 2 z)
void block(Out& o, MaterialId m, V centre, V half, double bevel, const M3& turn = {}, int grain = 2, double uvPerMetre = 1, double shift = 0);

// A flat picture: the part u0..u1, v0..v1 of the texture (v downwards) on a plate that looks along `axes`.z, its right hand along axes.x
void sticker(Out& o, MaterialId m, V centre, double halfWide, double halfHigh, const M3& axes, double u0, double v0, double u1, double v1);
// A flat band along points, `across` its half width
void ribbon(Out& o, MaterialId m, const std::vector<V>& line, V across, double thick);

// Convex hull corners, for collision shapes
Hull hullOf(const std::vector<V>& points);
Hull fit(const std::vector<V>& points, int most);      // the corners that reach farthest, a few of many

// Builds a Model
struct PartIn { std::string name; Part::Kind kind = Part::Body; V pivot; std::vector<Out> lods; std::vector<double> errors; std::vector<float> places; };
struct Occlusion { int rays = 48; double reach = 1.2; double floor = -1e9; };   // floor: y of the ground that covers too
void occlude(std::vector<PartIn*> parts, const Occlusion& how, const std::vector<std::pair<const Out*, V>>& also = {});
void finish(Model& m, const std::vector<PartIn>& parts);

struct Dice { uint32_t s; explicit Dice(uint32_t seed) : s(seed * 2654435769u + 12345u) {} double operator()() { s = s * 1664525u + 1013904223u; uint32_t v = s; v ^= v >> 15; v *= 2246822519u; v ^= v >> 13; return v / 4294967296.0; } double operator()(double a, double b) { return a + (b - a) * (*this)(); } };
double noise(V p, uint32_t seed = 0);                          // about -1..1, smooth, wavelength 1
double fbm(V p, int octaves, uint32_t seed = 0);

}  // namespace models::kit
