// D3 Physics 3D: vectors and quaternions for the solver (deterministic: only + - * / sqrt).
#pragma once

#include <cmath>

#include "d3/core/detmath.h"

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

}  // namespace d3::phys::dim3
