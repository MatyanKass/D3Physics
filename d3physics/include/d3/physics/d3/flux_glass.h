// D3 Physics 3D: glass and water by closed formulas - for the CPU and, line by line the same, for
// shaders (shaders/flux_glass.glsl). No table lookups in the scene, no rays.
//
//   what passes a pane    glassTransmit(): Beer-Lambert along the bent way, both surfaces reflect
//   how it bends the view plateShift(): a pane moves the picture sideways, it does not turn it
//                         screenShift(): a curved or wavy surface shifts what is behind it
//   what it focuses       causticGain(): brightness of light behind a curved surface
//
// Known physics: Snell, Fresnel, Beer-Lambert, the thin lens. Limits: no colour fringes unless you call
// it with one index per colour; causticGain() is geometrical optics for one smooth patch - where several
// patches throw light on one spot, add them up (or draw a mesh of the surface moved along its bent light).
#pragma once

#include <cmath>

#include "d3/physics/d3/math3.h"

namespace d3::phys::dim3 {

// Share of unpolarised light that one clean surface throws back. `cosine`: of the angle of incidence on
// the side the light comes from; `ior`: index behind the surface over the index before it.
inline float glassFresnel(float cosine, float ior) {
    const float c = minf(std::fabs(cosine), 1.0f), g2 = ior * ior - 1 + c * c;
    if (g2 <= 0) return 1;  // total reflection
    const float g = std::sqrt(g2), a = (g - c) / (g + c), b = (c * (g + c) - 1) / (c * (g - c) + 1);
    return minf(1.0f, 0.5f * a * a * (1 + b * b));
}
// The same as a row of `size` bytes over the cosine 0..1, for a one-dimensional texture.
inline void fillFresnelTable(float ior, uint8_t* out, int size) {
    for (int i = 0; i < size; ++i) out[i] = uint8_t(glassFresnel(size > 1 ? float(i) / float(size - 1) : 1.0f, ior) * 255.0f + 0.5f);
}
// Cosine inside the glass of light that arrives with `cosine` outside.
inline float glassInside(float cosine, float ior) { return std::sqrt(maxf(1 - (1 - cosine * cosine) / (ior * ior), 0)); }

// Share of light that passes a pane of `thickness` m at this angle; absorption in 1/m.
inline float glassTransmit(float cosine, float thickness, float absorption, float ior) {
    const float r = glassFresnel(cosine, ior);
    return (1 - r) / (1 + r) * det::exp(-absorption * thickness / maxf(glassInside(cosine, ior), 1e-3f));
}

// Snell. `d`: unit direction of the light, `n`: unit normal against it, `eta`: index before / index behind.
// Zero vector: total reflection.
inline Vec3 bend(Vec3 d, Vec3 n, float eta) {
    const float c = -dot(n, d), k = 1 - eta * eta * (1 - c * c);
    if (k < 0) return {};
    return d * eta + n * (eta * c - std::sqrt(k));
}

// A flat pane shifts the line of sight sideways by this vector (m) and leaves its direction alone.
// `view`: unit direction of sight, `n`: unit normal of the pane towards the eye.
inline Vec3 plateShift(Vec3 view, Vec3 n, float thickness, float ior) {
    const float c = -dot(n, view), ci = maxf(glassInside(c, ior), 1e-3f);
    // the part of the direction along the pane, times what the bent way lacks: t (tan i - tan t) along the pane,
    // seen across the line of sight
    const Vec3 along = view + n * c;                      // length sin i
    const Vec3 miss = along * (thickness * (1 / (ior * ci) - 1 / maxf(c, 1e-3f)));
    return miss - view * dot(miss, view);
}

struct Shift2 { float x = 0, y = 0; };
// Where to read the picture behind a transparent surface, as an offset in texture coordinates (0..1).
// `n`: unit normal in view space (x right, y up, z to the eye); `behind`: metres from the surface to what is
// seen through it (depth difference), `depth`: metres from the eye to that; `focalX/Y`: elements 0 and 5 of the
// projection matrix. First order in the tilt: a ray through one surface turns by (1 - 1 / ior) times the tilt.
inline Shift2 screenShift(Vec3 n, float ior, float behind, float depth, float focalX, float focalY) {
    const float turn = (1 - 1 / ior) * behind / maxf(depth, 1e-3f) / maxf(n.z, 0.2f);
    return {-0.5f * focalX * n.x * turn, -0.5f * focalY * n.y * turn};
}

// How much brighter light gets at `distance` m behind a surface with these two principal curvatures (1/m,
// positive: bulging against the light). 1: flat. The focus of a lens has no size here: `most` bounds it.
inline float causticGain(float curvature1, float curvature2, float ior, float distance, float most = 16) {
    const float k = distance * (1 - 1 / ior);
    const float a = std::fabs(1 - k * curvature1) * std::fabs(1 - k * curvature2);
    return minf(1 / maxf(a, 1e-6f), most);
}
// The same for water whose normals are known: `divergence` = d n.x / d x + d n.z / d z of the unit normal (1/m),
// at normal incidence and for small waves. Cheap: one pair of derivatives in a shader.
inline float waterCaustic(float divergence, float ior, float distance, float most = 8) {
    return clampf(1 / maxf(1 - distance * (1 - 1 / ior) * divergence, 1 / most), 0, most);
}

}  // namespace d3::phys::dim3
