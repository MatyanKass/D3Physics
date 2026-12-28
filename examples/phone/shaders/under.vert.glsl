#include "common.glsl"
uniform highp sampler2D uWave, uFill; uniform vec4 uGrid; uniform mat4 uMat; out vec3 vP;
void main(){   // the surface of the pond, as in pond.vert.glsl
  int w = textureSize(uWave, 0).x; vec2 q = (vec2(gl_VertexID % w, gl_VertexID / w) + 0.5) / float(w); vec4 m = textureLod(uWave, q, 0.0), f = textureLod(uFill, q, 0.0);
  vP = vec3(uGrid.x + q.x * uGrid.z, (f.r - f.g < 0.03 ? f.r : m.b) + uGrid.w, uGrid.y + q.y * uGrid.z); gl_Position = uMat * vec4(vP, 1.0); }
