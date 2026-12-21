// D3 Physics 3D: vectors and quaternions for the solver (deterministic: only + - * / sqrt).
#pragma once

#include <cmath>

#include "d3/core/detmath.h"
#include "d3/core/math.h"

namespace d3::phys::dim3 {

struct Vec3 {
    float x = 0, y = 0, z = 0;
};
inline Vec3 operator+(Vec3 a, Vec3 b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
inline Vec3 operator-(Vec3 a, Vec3 b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
inline Vec3 operator-(Vec3 a) { return {-a.x, -a.y, -a.z}; }
inline Vec3 operator*(Vec3 a, float s) { return {a.x * s, a.y * s, a.z * s}; }
inline Vec3 operator*(float s, Vec3 a) { return {a.x * s, a.y * s, a.z * s}; }
inline Vec3& operator+=(Vec3& a, Vec3 b) { a.x += b.x; a.y += b.y; a.z += b.z; return a; }
inline Vec3& operator-=(Vec3& a, Vec3 b) { a.x -= b.x; a.y -= b.y; a.z -= b.z; return a; }
inline float dot(Vec3 a, Vec3 b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
inline Vec3 cross(Vec3 a, Vec3 b) { return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x}; }
inline float length(Vec3 v) { return std::sqrt(dot(v, v)); }
inline Vec3 normalize(Vec3 v) {
    float l = length(v);
    return l > 0 ? v * (1.0f / l) : Vec3{0, 0, 0};
}
inline float get(Vec3 v, int i) { return i == 0 ? v.x : (i == 1 ? v.y : v.z); }

// Places in the world are doubles: 10 km from the origin a float only resolves 1 mm, a double
// a nanometre. Everything relative (offsets, velocities, shapes) stays in floats.
struct DVec3 {
    double x = 0, y = 0, z = 0;
    DVec3() = default;
    DVec3(double x_, double y_, double z_) : x(x_), y(y_), z(z_) {}
    DVec3(Vec3 v) : x(double(v.x)), y(double(v.y)), z(double(v.z)) {}  // implicit on purpose
};
inline Vec3 toVec3(const DVec3& a) { return {float(a.x), float(a.y), float(a.z)}; }
inline Vec3 between(const DVec3& from, const DVec3& to) { return {float(to.x - from.x), float(to.y - from.y), float(to.z - from.z)}; }
inline DVec3 moved(const DVec3& a, Vec3 d) { return {a.x + double(d.x), a.y + double(d.y), a.z + double(d.z)}; }

struct Quat {
    float x = 0, y = 0, z = 0, w = 1;
};
inline Quat operator*(Quat a, Quat b) {
    return {a.w * b.x + a.x * b.w + a.y * b.z - a.z * b.y, a.w * b.y - a.x * b.z + a.y * b.w + a.z * b.x,
            a.w * b.z + a.x * b.y - a.y * b.x + a.z * b.w, a.w * b.w - a.x * b.x - a.y * b.y - a.z * b.z};
}
inline Quat normalize(Quat q) {
    float l = std::sqrt(q.x * q.x + q.y * q.y + q.z * q.z + q.w * q.w);
    float k = l > 0 ? 1.0f / l : 0.0f;
    return {q.x * k, q.y * k, q.z * k, l > 0 ? q.w * k : 1.0f};
}
inline Quat axisAngle(Vec3 axis, float angle) {
    float s, c;
    det::sincos(0.5f * angle, s, c);
    Vec3 a = normalize(axis);
    return {a.x * s, a.y * s, a.z * s, c};
}
inline Vec3 rotate(Quat q, Vec3 v) {
    Vec3 u{q.x, q.y, q.z};
    Vec3 t = cross(u, v) * 2.0f;
    return v + t * q.w + cross(u, t);
}
inline Vec3 invRotate(Quat q, Vec3 v) { return rotate(Quat{-q.x, -q.y, -q.z, q.w}, v); }
// Advance by the small rotation vector d (rad): q' = normalize(q + (d, 0) * q / 2).
inline Quat integrate(Quat q, Vec3 d) {
    Quat dq = Quat{d.x, d.y, d.z, 0} * q;
    return normalize(Quat{q.x + 0.5f * dq.x, q.y + 0.5f * dq.y, q.z + 0.5f * dq.z, q.w + 0.5f * dq.w});
}


inline Quat conj(Quat q) { return {-q.x, -q.y, -q.z, q.w}; }
inline float maxf(float a, float b) { return a > b ? a : b; }
inline float minf(float a, float b) { return a < b ? a : b; }
using d3::clampf;
inline float lengthSq(Vec3 v) { return dot(v, v); }
inline Vec3 vmin(Vec3 a, Vec3 b) { return {minf(a.x, b.x), minf(a.y, b.y), minf(a.z, b.z)}; }
inline Vec3 vmax(Vec3 a, Vec3 b) { return {maxf(a.x, b.x), maxf(a.y, b.y), maxf(a.z, b.z)}; }
inline Vec3 vabs(Vec3 a) { return {std::fabs(a.x), std::fabs(a.y), std::fabs(a.z)}; }
inline Vec3 mul(Vec3 a, Vec3 b) { return {a.x * b.x, a.y * b.y, a.z * b.z}; }
inline Vec3 lerp(Vec3 a, Vec3 b, float t) { return a + (b - a) * t; }
inline void setAt(Vec3& v, int i, float s) { (i == 0 ? v.x : (i == 1 ? v.y : v.z)) = s; }
inline bool finite(Vec3 v) { return std::isfinite(v.x) && std::isfinite(v.y) && std::isfinite(v.z); }

// Two unit vectors that make a right-handed frame with the unit vector n: cross(t1, t2) = n.
inline void basis(Vec3 n, Vec3& t1, Vec3& t2) {
    t1 = normalize(std::fabs(n.x) < 0.57735f ? cross(n, Vec3{1, 0, 0}) : (std::fabs(n.y) < 0.57735f ? cross(n, Vec3{0, 1, 0}) : cross(n, Vec3{0, 0, 1})));
    t2 = cross(n, t1);
}

struct Mat3 {
    Vec3 cx{1, 0, 0}, cy{0, 1, 0}, cz{0, 0, 1};  // columns
};
inline Mat3 toMat3(Quat q) {
    const float x2 = q.x + q.x, y2 = q.y + q.y, z2 = q.z + q.z;
    const float xx = q.x * x2, yy = q.y * y2, zz = q.z * z2, xy = q.x * y2, xz = q.x * z2, yz = q.y * z2;
    const float wx = q.w * x2, wy = q.w * y2, wz = q.w * z2;
    return {{1.0f - (yy + zz), xy + wz, xz - wy}, {xy - wz, 1.0f - (xx + zz), yz + wx}, {xz + wy, yz - wx, 1.0f - (xx + yy)}};
}
inline Vec3 mul(const Mat3& m, Vec3 v) { return m.cx * v.x + m.cy * v.y + m.cz * v.z; }
inline Vec3 tmul(const Mat3& m, Vec3 v) { return {dot(m.cx, v), dot(m.cy, v), dot(m.cz, v)}; }  // transpose(m) * v
inline Mat3 mul(const Mat3& a, const Mat3& b) { return {mul(a, b.cx), mul(a, b.cy), mul(a, b.cz)}; }
inline Mat3 tmul(const Mat3& a, const Mat3& b) { return {tmul(a, b.cx), tmul(a, b.cy), tmul(a, b.cz)}; }  // transpose(a) * b
inline Quat toQuat(const Mat3& m) {
    const float m00 = m.cx.x, m11 = m.cy.y, m22 = m.cz.z, t = m00 + m11 + m22;
    Quat q;
    if (t > 0) { float s = std::sqrt(t + 1.0f) * 2.0f; q = {(m.cy.z - m.cz.y) / s, (m.cz.x - m.cx.z) / s, (m.cx.y - m.cy.x) / s, 0.25f * s}; }
    else if (m00 > m11 && m00 > m22) { float s = std::sqrt(1.0f + m00 - m11 - m22) * 2.0f; q = {0.25f * s, (m.cy.x + m.cx.y) / s, (m.cz.x + m.cx.z) / s, (m.cy.z - m.cz.y) / s}; }
    else if (m11 > m22) { float s = std::sqrt(1.0f + m11 - m00 - m22) * 2.0f; q = {(m.cy.x + m.cx.y) / s, 0.25f * s, (m.cz.y + m.cy.z) / s, (m.cz.x - m.cx.z) / s}; }
    else { float s = std::sqrt(1.0f + m22 - m00 - m11) * 2.0f; q = {(m.cz.x + m.cx.z) / s, (m.cz.y + m.cy.z) / s, 0.25f * s, (m.cx.y - m.cy.x) / s}; }
    return normalize(q);
}

// Symmetric 3x3 matrix: inertia tensors and their inverses.
struct Sym3 {
    float xx = 0, yy = 0, zz = 0, xy = 0, xz = 0, yz = 0;
};
inline Vec3 mul(const Sym3& m, Vec3 v) {
    return {m.xx * v.x + m.xy * v.y + m.xz * v.z, m.xy * v.x + m.yy * v.y + m.yz * v.z, m.xz * v.x + m.yz * v.y + m.zz * v.z};
}
inline Sym3 operator+(const Sym3& a, const Sym3& b) { return {a.xx + b.xx, a.yy + b.yy, a.zz + b.zz, a.xy + b.xy, a.xz + b.xz, a.yz + b.yz}; }
inline Sym3 operator*(const Sym3& a, float s) { return {a.xx * s, a.yy * s, a.zz * s, a.xy * s, a.xz * s, a.yz * s}; }
inline Sym3 inverse(const Sym3& m) {
    const float a = m.yy * m.zz - m.yz * m.yz, b = m.xz * m.yz - m.xy * m.zz, c = m.xy * m.yz - m.xz * m.yy;
    const float d = m.xx * a + m.xy * b + m.xz * c;
    if (d == 0) return {};
    const float k = 1.0f / d;
    return {a * k, (m.xx * m.zz - m.xz * m.xz) * k, (m.xx * m.yy - m.xy * m.xy) * k, b * k, c * k, (m.xy * m.xz - m.xx * m.yz) * k};
}
// r * m * transpose(r): the same tensor seen after the rotation r.
inline Sym3 rotated(const Sym3& m, const Mat3& r) {
    const Vec3 a = mul(m, Vec3{r.cx.x, r.cy.x, r.cz.x}), b = mul(m, Vec3{r.cx.y, r.cy.y, r.cz.y}), c = mul(m, Vec3{r.cx.z, r.cy.z, r.cz.z});
    const Vec3 rx{r.cx.x, r.cy.x, r.cz.x}, ry{r.cx.y, r.cy.y, r.cz.y}, rz{r.cx.z, r.cy.z, r.cz.z};
    return {dot(rx, a), dot(ry, b), dot(rz, c), dot(rx, b), dot(rx, c), dot(ry, c)};
}
// Inertia of a mass m moved by d away from its centre: m * (|d|^2 E - d d^T).
inline Sym3 pointInertia(float m, Vec3 d) {
    return {m * (d.y * d.y + d.z * d.z), m * (d.x * d.x + d.z * d.z), m * (d.x * d.x + d.y * d.y), -m * d.x * d.y, -m * d.x * d.z, -m * d.y * d.z};
}

struct Transform {
    Vec3 p;
    Quat q;
};
inline Vec3 apply(const Transform& t, Vec3 v) { return t.p + rotate(t.q, v); }
inline Vec3 applyInv(const Transform& t, Vec3 v) { return invRotate(t.q, v - t.p); }
inline Transform mul(const Transform& a, const Transform& b) { return {apply(a, b.p), a.q * b.q}; }           // b in the frame a
inline Transform tmul(const Transform& a, const Transform& b) { return {applyInv(a, b.p), conj(a.q) * b.q}; }  // b as seen from a

struct Aabb {
    Vec3 lo{1e30f, 1e30f, 1e30f}, hi{-1e30f, -1e30f, -1e30f};
};
inline bool overlap(const Aabb& a, const Aabb& b) {
    return a.lo.x <= b.hi.x && b.lo.x <= a.hi.x && a.lo.y <= b.hi.y && b.lo.y <= a.hi.y && a.lo.z <= b.hi.z && b.lo.z <= a.hi.z;
}
inline bool contains(const Aabb& a, const Aabb& b) {
    return a.lo.x <= b.lo.x && a.lo.y <= b.lo.y && a.lo.z <= b.lo.z && a.hi.x >= b.hi.x && a.hi.y >= b.hi.y && a.hi.z >= b.hi.z;
}
inline Aabb unite(const Aabb& a, const Aabb& b) { return {vmin(a.lo, b.lo), vmax(a.hi, b.hi)}; }
inline Aabb grown(const Aabb& a, float m) { return {a.lo - Vec3{m, m, m}, a.hi + Vec3{m, m, m}}; }
inline float halfArea(const Aabb& a) { Vec3 d = a.hi - a.lo; return d.x * d.y + d.y * d.z + d.z * d.x; }
inline Vec3 center(const Aabb& a) { return (a.lo + a.hi) * 0.5f; }

}  // namespace d3::phys::dim3
