#include "common.glsl"
#include "light.glsl"
in vec2 vQ; in vec2 vS; flat in vec4 fA; flat in vec4 fB; out vec4 o; uniform sampler2D uTile; uniform int uQ;
void main(){ // a drop alone, blurred by its flight. A large one stands for a cluster: round droplets with gaps, thicker in the middle
  float e = 1.0 - dot(vQ, vQ); if (e <= 0.0) discard;
  float n = 1.0; vec3 c = mix(vec3(0.72, 0.82, 0.86), vec3(1.02, 1.05, 1.05), 0.4 + 0.5 * fA.y);
  if (uQ > 0 && fB.w > 3.5) { vec4 a = texture(uTile, vS * 1.35), b = texture(uTile, vS * 0.62 + 0.41); float da = 1.0 - smoothstep(0.72, 0.85, a.b), db = 1.0 - smoothstep(0.62, 0.78, b.b);
    n = mix(0.6, max(max(da, db), 0.45 * e * e), smoothstep(3.5, 8.0, fB.w)); c *= 0.86 + 0.25 * max(a.g * da, b.g * db); }
  else c += vec3(1.1, 1.0, 0.8) * smoothstep(0.8, 1.0, fract(fB.x * 7.7)) * e * e;
  o = vec4(tone(c), 0.9 * fA.x * n * smoothstep(0.0, 0.7, e));
}
