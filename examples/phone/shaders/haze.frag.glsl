// Adds up: the bend to the right and up, mrad; and, to know how far away the hot air is, its weight and its weight times distance.
#include "common.glsl"
precision highp sampler3D;
uniform sampler3D uNoise; uniform float uTime;
in vec2 vC; flat in vec4 vB; flat in float vFar; out vec4 o;
void main(){
  float r2 = dot(vC, vC); if (r2 >= 1.0) discard;
  float w = (1.0 - r2) * (1.0 - r2) * vB.x * 1000.0;
  // eddies of a third of the ball, a ninth and a twentieth; they rise with it and turn over as they go
  vec3 p = vec3(vC.x * 0.75, (vC.y - vB.y) * 0.62, vB.z * 7.0 + uTime * 0.13) + vB.z * vec3(3.7, 5.3, 0.0);
  vec2 n = (textureLod(uNoise, p, 0.0).rb - 0.5) * 3.0 + (textureLod(uNoise, p * 2.7 + 0.37, 1.0).rb - 0.5) * 1.8 + (textureLod(uNoise, p * 5.9 + 0.71, 2.0).br - 0.5) * 1.2;
  o = vec4(n * w, w, w * vFar);
}
