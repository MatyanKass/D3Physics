// The little mathematics the picture needs. Not the physics: this may differ from device to device.
#pragma once
#include <algorithm>
#include <cmath>

namespace app {

struct V3 { float x = 0, y = 0, z = 0; };
inline V3 operator+(V3 a, V3 b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
inline V3 operator-(V3 a, V3 b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
inline V3 operator*(V3 a, float s) { return {a.x * s, a.y * s, a.z * s}; }
inline float dot(V3 a, V3 b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
inline V3 cross(V3 a, V3 b) { return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x}; }
inline float len(V3 a) { return std::sqrt(dot(a, a)); }
inline V3 unit(V3 a) { const float l = len(a); return l > 0 ? a * (1 / l) : a; }
struct Q4 { float x = 0, y = 0, z = 0, w = 1; };
inline V3 turn(Q4 q, V3 v) { const V3 u{q.x, q.y, q.z}, t = cross(u, v) * 2; return v + t * q.w + cross(u, t); }
inline float lerp(float a, float b, float t) { return a + (b - a) * t; }
inline V3 lerp(V3 a, V3 b, float t) { return a + (b - a) * t; }
inline Q4 nlerp(Q4 a, Q4 b, float t) {
    const float s = a.x * b.x + a.y * b.y + a.z * b.z + a.w * b.w < 0 ? -t : t, r = 1 - t;
    Q4 q{a.x * r + b.x * s, a.y * r + b.y * s, a.z * r + b.z * s, a.w * r + b.w * s};
    const float l = 1 / std::sqrt(std::max(1e-12f, q.x * q.x + q.y * q.y + q.z * q.z + q.w * q.w));
    return {q.x * l, q.y * l, q.z * l, q.w * l};
}

struct M4 { float m[16]; };   // columns, as OpenGL has them
inline M4 mul(const M4& a, const M4& b) {
    M4 o;
    for (int c = 0; c < 4; ++c) for (int r = 0; r < 4; ++r) { float s = 0; for (int k = 0; k < 4; ++k) s += a.m[k * 4 + r] * b.m[c * 4 + k]; o.m[c * 4 + r] = s; }
    return o;
}
inline M4 lookAt(V3 eye, V3 at) {
    const V3 f = unit(at - eye), s = unit(cross(f, std::fabs(f.y) > 0.99f ? V3{0, 0, 1} : V3{0, 1, 0})), u = cross(s, f);
    return {{s.x, u.x, -f.x, 0, s.y, u.y, -f.y, 0, s.z, u.z, -f.z, 0, -dot(s, eye), -dot(u, eye), dot(f, eye), 1}};
}
inline M4 perspective(float fov, float aspect, float n, float f) {
    const float t = 1 / std::tan(fov / 2);
    return {{t / aspect, 0, 0, 0, 0, t, 0, 0, 0, 0, (f + n) / (n - f), -1, 0, 0, 2 * f * n / (n - f), 0}};
}
inline M4 orthographic(float r, float n, float f) {
    return {{1 / r, 0, 0, 0, 0, 1 / r, 0, 0, 0, 0, -2 / (f - n), 0, 0, 0, -(f + n) / (f - n), 1}};
}

}  // namespace app
