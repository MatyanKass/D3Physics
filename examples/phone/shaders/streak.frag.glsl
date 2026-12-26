#include "common.glsl"
#include "light.glsl"
in vec2 vQ; in vec3 vP; flat in vec4 fA; out vec4 o;
void main(){ // a ring where a drop fell: the sky on its outer side, the dark of the water on the inner one
  float l = length(vQ), f = (l - 0.82) / 0.16; if (abs(f) >= 1.0) discard; float a = 1.0 - f * f; vec3 d = normalize(vP - uEye);
  o = vec4(tone(f > 0.0 ? sky(vec3(d.x, 0.35, d.z)) : vec3(0.10, 0.24, 0.24)), a * a * 0.16 * (1.0 - fA.x));
}
