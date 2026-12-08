// D3 core math: small, header-only, column-major matrices (same layout as GLSL).
// Conventions: right-handed world, +Y up, +X east, +Z south. Vulkan clip space
// (Y down in NDC is handled by the projection), reverse-Z depth (near = 1, far = 0).
#pragma once

#include <cmath>
#include <cstdint>

namespace d3 {

constexpr float kPi = 3.14159265358979323846f;
constexpr float kDegToRad = kPi / 180.0f;

struct vec2 { float x = 0, y = 0; };
struct vec3 {
    float x = 0, y = 0, z = 0;
    vec3() = default;
    constexpr vec3(float a, float b, float c) : x(a), y(b), z(c) {}
    explicit constexpr vec3(float s) : x(s), y(s), z(s) {}
    float& operator[](int i) { return (&x)[i]; }
    float operator[](int i) const { return (&x)[i]; }
};
struct vec4 {
    float x = 0, y = 0, z = 0, w = 0;
    vec4() = default;
    constexpr vec4(float a, float b, float c, float d) : x(a), y(b), z(c), w(d) {}
    constexpr vec4(vec3 v, float d) : x(v.x), y(v.y), z(v.z), w(d) {}
    vec3 xyz() const { return {x, y, z}; }
    float& operator[](int i) { return (&x)[i]; }
    float operator[](int i) const { return (&x)[i]; }
};

inline vec3 operator+(vec3 a, vec3 b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
inline vec3 operator-(vec3 a, vec3 b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
inline vec3 operator-(vec3 a) { return {-a.x, -a.y, -a.z}; }
inline vec3 operator*(vec3 a, vec3 b) { return {a.x * b.x, a.y * b.y, a.z * b.z}; }
inline vec3 operator*(vec3 a, float s) { return {a.x * s, a.y * s, a.z * s}; }
inline vec3 operator*(float s, vec3 a) { return a * s; }
inline vec3 operator/(vec3 a, float s) { return a * (1.0f / s); }
inline vec3 operator/(vec3 a, vec3 b) { return {a.x / b.x, a.y / b.y, a.z / b.z}; }
inline vec3& operator+=(vec3& a, vec3 b) { a = a + b; return a; }
inline vec3& operator-=(vec3& a, vec3 b) { a = a - b; return a; }
inline vec3& operator*=(vec3& a, float s) { a = a * s; return a; }
inline float dot(vec3 a, vec3 b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
inline vec3 cross(vec3 a, vec3 b) {
    return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}
inline float length(vec3 a) { return std::sqrt(dot(a, a)); }
inline vec3 normalize(vec3 a) { float l = length(a); return l > 0 ? a / l : vec3(0, 1, 0); }
inline vec3 vmin(vec3 a, vec3 b) { return {std::fmin(a.x, b.x), std::fmin(a.y, b.y), std::fmin(a.z, b.z)}; }
inline vec3 vmax(vec3 a, vec3 b) { return {std::fmax(a.x, b.x), std::fmax(a.y, b.y), std::fmax(a.z, b.z)}; }
inline vec3 vexp(vec3 a) { return {std::exp(a.x), std::exp(a.y), std::exp(a.z)}; }
inline float clampf(float v, float lo, float hi) { return v < lo ? lo : (v > hi ? hi : v); }
inline float lerpf(float a, float b, float t) { return a + (b - a) * t; }
inline float luminance(vec3 c) { return 0.2126f * c.x + 0.7152f * c.y + 0.0722f * c.z; }

// Column-major 4x4: m[c][r].
struct mat4 {
    vec4 c[4];
    static mat4 identity() {
        mat4 m;
        m.c[0] = {1, 0, 0, 0}; m.c[1] = {0, 1, 0, 0};
        m.c[2] = {0, 0, 1, 0}; m.c[3] = {0, 0, 0, 1};
        return m;
    }
    float& at(int row, int col) { return c[col][row]; }
    float at(int row, int col) const { return c[col][row]; }
};

inline mat4 operator*(const mat4& a, const mat4& b) {
    mat4 r;
    for (int col = 0; col < 4; ++col)
        for (int row = 0; row < 4; ++row) {
            float s = 0;
            for (int k = 0; k < 4; ++k) s += a.at(row, k) * b.at(k, col);
            r.at(row, col) = s;
        }
    return r;
}
inline vec4 operator*(const mat4& m, vec4 v) {
    vec4 r;
    for (int row = 0; row < 4; ++row)
        r[row] = m.at(row, 0) * v.x + m.at(row, 1) * v.y + m.at(row, 2) * v.z + m.at(row, 3) * v.w;
    return r;
}
inline vec3 transformPoint(const mat4& m, vec3 p) {
    vec4 r = m * vec4(p, 1.0f);
    return r.xyz() / r.w;
}

inline mat4 translate(vec3 t) {
    mat4 m = mat4::identity();
    m.c[3] = {t.x, t.y, t.z, 1};
    return m;
}
inline mat4 scale(vec3 s) {
    mat4 m = mat4::identity();
    m.c[0].x = s.x; m.c[1].y = s.y; m.c[2].z = s.z;
    return m;
}
inline mat4 rotateY(float a) {
    mat4 m = mat4::identity();
    float c = std::cos(a), s = std::sin(a);
    m.c[0] = {c, 0, -s, 0};
    m.c[2] = {s, 0, c, 0};
    return m;
}

// View matrix looking from eye along forward (unit), with world up.
inline mat4 lookDir(vec3 eye, vec3 fwd, vec3 up) {
    vec3 f = normalize(fwd);
    vec3 s = normalize(cross(f, up));
    vec3 u = cross(s, f);
    mat4 m = mat4::identity();
    m.at(0, 0) = s.x; m.at(0, 1) = s.y; m.at(0, 2) = s.z;
    m.at(1, 0) = u.x; m.at(1, 1) = u.y; m.at(1, 2) = u.z;
    m.at(2, 0) = -f.x; m.at(2, 1) = -f.y; m.at(2, 2) = -f.z;
    m.at(0, 3) = -dot(s, eye);
    m.at(1, 3) = -dot(u, eye);
    m.at(2, 3) = dot(f, eye);
    return m;
}

// Reverse-Z infinite perspective for Vulkan: depth 1 at near, -> 0 at infinity.
// Flips Y so +Y is up on screen.
inline mat4 perspectiveRevZ(float fovY, float aspect, float zNear) {
    float f = 1.0f / std::tan(fovY * 0.5f);
    mat4 m;
    m.at(0, 0) = f / aspect;
    m.at(1, 1) = -f;
    m.at(2, 2) = 0.0f;
    m.at(2, 3) = zNear;
    m.at(3, 2) = -1.0f;
    return m;
}

// Orthographic for shadow maps, Vulkan depth [0,1] (forward Z), Y flipped.
inline mat4 orthoVk(float l, float r, float b, float t, float n, float f) {
    mat4 m = mat4::identity();
    m.at(0, 0) = 2.0f / (r - l);
    m.at(1, 1) = -2.0f / (t - b);
    m.at(2, 2) = -1.0f / (f - n);
    m.at(0, 3) = -(r + l) / (r - l);
    m.at(1, 3) = (t + b) / (t - b);
    m.at(2, 3) = -n / (f - n);
    return m;
}

// Forward-Z perspective for Vulkan (depth 0 at near, 1 at far), Y flipped. For light
// views (spot / ceiling lamp shadow maps).
inline mat4 perspectiveVk(float fovY, float aspect, float zNear, float zFar) {
    float f = 1.0f / std::tan(fovY * 0.5f);
    mat4 m;
    m.at(0, 0) = f / aspect;
    m.at(1, 1) = -f;
    m.at(2, 2) = zFar / (zNear - zFar);
    m.at(2, 3) = zNear * zFar / (zNear - zFar);
    m.at(3, 2) = -1.0f;
    return m;
}

inline mat4 inverse(const mat4& mm) {
    const float* m = &mm.c[0].x;
    float inv[16];
    inv[0] = m[5] * m[10] * m[15] - m[5] * m[11] * m[14] - m[9] * m[6] * m[15] + m[9] * m[7] * m[14] + m[13] * m[6] * m[11] - m[13] * m[7] * m[10];
    inv[4] = -m[4] * m[10] * m[15] + m[4] * m[11] * m[14] + m[8] * m[6] * m[15] - m[8] * m[7] * m[14] - m[12] * m[6] * m[11] + m[12] * m[7] * m[10];
    inv[8] = m[4] * m[9] * m[15] - m[4] * m[11] * m[13] - m[8] * m[5] * m[15] + m[8] * m[7] * m[13] + m[12] * m[5] * m[11] - m[12] * m[7] * m[9];
    inv[12] = -m[4] * m[9] * m[14] + m[4] * m[10] * m[13] + m[8] * m[5] * m[14] - m[8] * m[6] * m[13] - m[12] * m[5] * m[10] + m[12] * m[6] * m[9];
    inv[1] = -m[1] * m[10] * m[15] + m[1] * m[11] * m[14] + m[9] * m[2] * m[15] - m[9] * m[3] * m[14] - m[13] * m[2] * m[11] + m[13] * m[3] * m[10];
    inv[5] = m[0] * m[10] * m[15] - m[0] * m[11] * m[14] - m[8] * m[2] * m[15] + m[8] * m[3] * m[14] + m[12] * m[2] * m[11] - m[12] * m[3] * m[10];
    inv[9] = -m[0] * m[9] * m[15] + m[0] * m[11] * m[13] + m[8] * m[1] * m[15] - m[8] * m[3] * m[13] - m[12] * m[1] * m[11] + m[12] * m[3] * m[9];
    inv[13] = m[0] * m[9] * m[14] - m[0] * m[10] * m[13] - m[8] * m[1] * m[14] + m[8] * m[2] * m[13] + m[12] * m[1] * m[10] - m[12] * m[2] * m[9];
    inv[2] = m[1] * m[6] * m[15] - m[1] * m[7] * m[14] - m[5] * m[2] * m[15] + m[5] * m[3] * m[14] + m[13] * m[2] * m[7] - m[13] * m[3] * m[6];
    inv[6] = -m[0] * m[6] * m[15] + m[0] * m[7] * m[14] + m[4] * m[2] * m[15] - m[4] * m[3] * m[14] - m[12] * m[2] * m[7] + m[12] * m[3] * m[6];
    inv[10] = m[0] * m[5] * m[15] - m[0] * m[7] * m[13] - m[4] * m[1] * m[15] + m[4] * m[3] * m[13] + m[12] * m[1] * m[7] - m[12] * m[3] * m[5];
    inv[14] = -m[0] * m[5] * m[14] + m[0] * m[6] * m[13] + m[4] * m[1] * m[14] - m[4] * m[2] * m[13] - m[12] * m[1] * m[6] + m[12] * m[2] * m[5];
    inv[3] = -m[1] * m[6] * m[11] + m[1] * m[7] * m[10] + m[5] * m[2] * m[11] - m[5] * m[3] * m[10] - m[9] * m[2] * m[7] + m[9] * m[3] * m[6];
    inv[7] = m[0] * m[6] * m[11] - m[0] * m[7] * m[10] - m[4] * m[2] * m[11] + m[4] * m[3] * m[10] + m[8] * m[2] * m[7] - m[8] * m[3] * m[6];
    inv[11] = -m[0] * m[5] * m[11] + m[0] * m[7] * m[9] + m[4] * m[1] * m[11] - m[4] * m[3] * m[9] - m[8] * m[1] * m[7] + m[8] * m[3] * m[5];
    inv[15] = m[0] * m[5] * m[10] - m[0] * m[6] * m[9] - m[4] * m[1] * m[10] + m[4] * m[2] * m[9] + m[8] * m[1] * m[6] - m[8] * m[2] * m[5];
    float det = m[0] * inv[0] + m[1] * inv[4] + m[2] * inv[8] + m[3] * inv[12];
    mat4 r;
    float* o = &r.c[0].x;
    float id = det != 0 ? 1.0f / det : 0.0f;
    for (int i = 0; i < 16; ++i) o[i] = inv[i] * id;
    return r;
}

// Deterministic hash RNG (PCG-style) for seeded content.
struct Rng {
    uint64_t state;
    explicit Rng(uint64_t seed) : state(seed * 6364136223846793005ULL + 1442695040888963407ULL) {}
    uint32_t next() {
        uint64_t old = state;
        state = old * 6364136223846793005ULL + 1442695040888963407ULL;
        uint32_t xorshifted = uint32_t(((old >> 18u) ^ old) >> 27u);
        uint32_t rot = uint32_t(old >> 59u);
        return (xorshifted >> rot) | (xorshifted << ((32 - rot) & 31));
    }
    float uniform() { return float(next() >> 8) * (1.0f / 16777216.0f); }
    float range(float a, float b) { return a + (b - a) * uniform(); }
};

}  // namespace d3
