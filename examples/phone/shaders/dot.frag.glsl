#include "common.glsl"
in vec4 vC; flat in float vPx; out vec4 o;
// a round spot of radius r; one smaller than a pixel gets fainter instead of square
float spot(float d, float r){ float R = max(r, 0.9 * vPx); return min(1.0, r * r / (R * R) * 1.6) * smoothstep(R + 0.5 * vPx, max(0.0, R - 0.8 * vPx), d); }
void main(){ vec2 p = gl_PointCoord * 2.0 - 1.0; float a = vC.a * smoothstep(1.0, 0.2, dot(p, p));
  if (vC.a > 1.0) { // a drop of the physics, drawn as the handful it breaks up into
    float s = floor(vC.a * 0.5), k = 0.0; a = 0.0;
    float near = smoothstep(0.08, 0.02, vPx);
    for (int i = 0; i < 14; ++i) { k += 1.0; vec3 q = fract(sin(vec3(s * 1.7 + k * 12.9, s * 2.3 + k * 78.2, s + k * 37.7)) * 4375.85); float r = (0.04 + 0.10 * q.z * q.z * q.z) * (1.0 - 0.45 * near), d = length((p - (q.xy * 2.0 - 1.0) * 0.8) * vec2(1.0, 1.0 - 0.3 * near)); a = max(a, spot(d, r) * mix(0.8, 0.30 + 0.5 * smoothstep(0.35, 0.8, d / r), near)); } }
  o = vec4(vC.rgb, a); }
