#include "common.glsl"
uniform highp sampler2D uFill; uniform vec4 uGrid; uniform mat4 uMat; out vec3 vP, vN; out vec2 vR;
void main(){ int w = 129; vec2 q = vec2(gl_VertexID % w, gl_VertexID / w) / 128.0; float e = 1.0 / 128.0;
  #define B(d) textureLod(uFill, q + d, 0.0).g
  vP = vec3(uGrid.x + q.x * uGrid.z, B(vec2(0.0)) + uGrid.w, uGrid.y + q.y * uGrid.z); float k = 2.0 * e * uGrid.z;
  vN = normalize(vec3(B(vec2(-e, 0.0)) - B(vec2(e, 0.0)), k, B(vec2(0.0, -e)) - B(vec2(0.0, e)))); vR = vec2(99.0, 0.0); gl_Position = uMat * vec4(vP, 1.0); }
