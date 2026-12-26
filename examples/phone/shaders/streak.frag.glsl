#include "common.glsl"
#include "light.glsl"
in vec2 vQ; in vec3 vP; flat in vec4 fA; out vec4 o;
void main(){ // a ring where a drop fell, with flecks of foam in its middle: the sky on its outer side, the dark of the water on the inner one
  float l = length(vQ), f = (l - 0.82) / 0.16;
  if (l < fA.y) { // where it went in: a few white flecks, bubbles that soon burst
    vec2 c = floor(vP.xz * 40.0); float h = fract(sin(dot(c, vec2(12.9898, 78.233))) * 43758.5453), g = fract(h * 57.31); if (h > 0.55 * (1.0 - fA.x) * (1.0 - l / fA.y)) discard;
    o = vec4(tone(vec3(0.75, 0.80, 0.82) * (0.8 + 0.4 * g)), 0.75 * (1.0 - fA.x)); return; }
  if (abs(f) >= 1.0) discard; float a = 1.0 - f * f; vec3 d = normalize(vP - uEye);
  o = vec4(tone(f > 0.0 ? sky(vec3(d.x, 0.35, d.z)) : vec3(0.10, 0.24, 0.24)), a * a * 0.16 * (1.0 - fA.x));
}
