// D3 Physics 2D: vectors and rotations. Angles never go through the system trig
// functions (see d3/core/detmath.h); a rotation is stored as (cos, sin) and advanced
// without trig at all.
#pragma once

#include <cmath>

#include "d3/core/detmath.h"

namespace d3::phys::d2 {

struct Vec2 {
    float x = 0, y = 0;
};
inline Vec2 operator+(Vec2 a, Vec2 b) { return {a.x + b.x, a.y + b.y}; }
inline Vec2 operator-(Vec2 a, Vec2 b) { return {a.x - b.x, a.y - b.y}; }
inline Vec2 operator-(Vec2 a) { return {-a.x, -a.y}; }
inline Vec2 operator*(Vec2 a, float s) { return {a.x * s, a.y * s}; }
inline Vec2 operator*(float s, Vec2 a) { return {a.x * s, a.y * s}; }
inline Vec2& operator+=(Vec2& a, Vec2 b) { a.x += b.x; a.y += b.y; return a; }
inline Vec2& operator-=(Vec2& a, Vec2 b) { a.x -= b.x; a.y -= b.y; return a; }
inline float dot(Vec2 a, Vec2 b) { return a.x * b.x + a.y * b.y; }
inline float cross(Vec2 a, Vec2 b) { return a.x * b.y - a.y * b.x; }
inline Vec2 cross(float s, Vec2 v) { return {-s * v.y, s * v.x}; }  // angular velocity x arm
inline Vec2 cross(Vec2 v, float s) { return {s * v.y, -s * v.x}; }
inline Vec2 perp(Vec2 v) { return {-v.y, v.x}; }  // 90 degrees counter-clockwise
inline float lengthSq(Vec2 v) { return dot(v, v); }
inline float length(Vec2 v) { return std::sqrt(dot(v, v)); }
inline Vec2 normalize(Vec2 v) {
    float l = length(v);
    return l > 0 ? v * (1.0f / l) : Vec2{0, 0};
}

struct Rot {
    float c = 1, s = 0;
};
inline Rot makeRot(float angle) { Rot r; det::sincos(angle, r.s, r.c); return r; }
inline float angleOf(Rot q) { return det::atan2(q.s, q.c); }
inline Vec2 rotate(Rot q, Vec2 v) { return {q.c * v.x - q.s * v.y, q.s * v.x + q.c * v.y}; }
inline Vec2 invRotate(Rot q, Vec2 v) { return {q.c * v.x + q.s * v.y, -q.s * v.x + q.c * v.y}; }
// Advance a rotation by a small angle (rad) and renormalise: no trig, error ~ angle^3 / 3.
inline Rot integrate(Rot q, float dAngle) {
    float c = q.c - dAngle * q.s, s = q.s + dAngle * q.c;
    float m = std::sqrt(c * c + s * s);
    float inv = m > 0 ? 1.0f / m : 0.0f;
    return {c * inv, s * inv};
}

}  // namespace d3::phys::d2
