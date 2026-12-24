#include "common.glsl"
#include "light.glsl"
in vec2 vQ; flat in vec4 fA; flat in vec4 fB; out vec4 o;
void main(){ // a drop is a small lens: the sky upside down in it, a dark rim, the sun as a point
  float e = 1.0 - dot(vQ, vQ); if (e <= 0.0) discard;
  float up = vQ.y * sign(fB.w + 1e-4), big = smoothstep(1.5, 4.0, fB.z);
  vec3 c = mix(vec3(0.62, 0.72, 0.74), mix(vec3(0.20, 0.34, 0.36), vec3(0.80, 0.88, 0.92), smoothstep(0.5, -0.6, up)), big);
  c = mix(c, vec3(0.93, 0.95, 0.96), 0.6 * fA.y); c += vec3(1.3, 1.2, 1.0) * smoothstep(0.25, 0.0, length(vQ - vec2(0.15, 0.35 * sign(fB.w + 1e-4)))) * (0.35 + 0.65 * big);
  o = vec4(tone(c), fA.x * smoothstep(0.0, 0.5, e) * mix(0.75, 0.85, fA.y));
}
