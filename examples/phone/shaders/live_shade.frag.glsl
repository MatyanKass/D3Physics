// How much light of the sun and the sky reaches each cell of a box half as fine, and how much fire is around it. uP[0]: that
// box; uT0: the burnt field; uT1: the same picture of the step before (moved as the box), to steady it.
#include "live.glsl"
out vec4 o;   // sun 0..1, sky 0..1, light of the fire
float thick(vec3 p, vec3 F){ vec4 q = field(uT0, p, F); return q.z * smoothstep(1330.0, 1080.0, q.w); }
float glow(vec3 p, vec3 F){ vec4 q = field(uT0, p, F); float h = max(q.w - 1000.0, 0.0) / 600.0; return q.z * h * h * h; }
void main(){
  vec3 n = uP[0].xyz, F = n * 2.0, p = (vec3(cellAt(CELLS)) + 0.5) * 2.0; float dx = uP[1].w, a = 0.0, b = 0.0, g = 0.0, h = 0.0, k = uP[8].x * dx, s = 1.5;
  for (int i = 0; i < 6; i++) { a += thick(p + SUN * h, F) * s; b += thick(p + vec3(0.35 * sin(float(i) * 2.4), 1.0, 0.35 * cos(float(i) * 2.4)) * h, F) * s; h += s; s *= 1.45; }
  float r = 3.0; for (int i = 0; i < 10; i++) { float z = 1.0 - (float(i) + 0.5) * 0.2, w = float(i) * 2.39996, l = sqrt(1.0 - z * z); g += glow(p + vec3(l * cos(w), z, l * sin(w)) * r, F); r += 1.1; }
  o = vec4(exp(-a * k), exp(-b * k * 0.7), g * 0.1, 0.0);
  o = mix(o, field(uT1, p * 0.5 * uP[8].w + uP[2].xyz * 0.5, n), 0.6);
}
