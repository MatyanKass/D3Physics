#include "common.glsl"
uniform highp sampler2D uWave, uFill; uniform vec4 uGrid; uniform mat4 uMat; out vec3 vP; flat out vec3 vWall;
uniform vec4 uVes[100]; uniform highp ivec2 uIn;   // see hollows.glsl
void main(){
  vWall = vec3(0.0);
  if (uIn.y >= 0 && gl_VertexID > 3) {   // the four sides of the water in it, from its floor to its plane: 4 corners each
    int k = uIn.y * 5, i = gl_VertexID / 4 - 1; vec4 q = uVes[k + 1], p = uVes[k + 3]; vec3 h = uVes[k + 2].xyz, up = turn(q, vec3(0.0, 1.0, 0.0));
    float a = (i & 1) != 0 ? 1.0 : -1.0, b = (gl_VertexID & 2) != 0 ? 1.0 : -1.0; vec3 l = i < 2 ? vec3(a, 0.0, b) : vec3(b, 0.0, a), r = turn(q, l * vec3(h.x, 0.0, h.z));
    float level = clamp((p.w - dot(p.xyz, r)) / max(dot(p.xyz, up), 0.05), -h.y, h.y);
    vWall = turn(q, i < 2 ? vec3(a, 0.0, 0.0) : vec3(0.0, 0.0, a)); vP = uVes[k].xyz + r + up * ((gl_VertexID & 1) != 0 ? level : -h.y); gl_Position = uMat * vec4(vP, 1.0); return;
  }
  if (uIn.y >= 0) {   // the water plane of one of them: 4 corners
    int k = uIn.y * 5; vec4 q = uVes[k + 1], p = uVes[k + 3]; vec3 h = uVes[k + 2].xyz, up = turn(q, vec3(0.0, 1.0, 0.0)), r = turn(q, vec3(((gl_VertexID & 2) != 0 ? h.x : -h.x) * max(1.0, uVes[k].w), 0.0, ((gl_VertexID & 1) != 0 ? h.z : -h.z) * max(1.0, uVes[k + 2].w)));
    vP = uVes[k].xyz + r + up * ((p.w - dot(p.xyz, r)) / max(dot(p.xyz, up), 0.05)); gl_Position = uMat * vec4(vP, 1.0); return;
  }
  int w = textureSize(uWave, 0).x; vec2 q = (vec2(gl_VertexID % w, gl_VertexID / w) + 0.5) / float(w); vec4 m = textureLod(uWave, q, 0.0), f = textureLod(uFill, q, 0.0);
  float y = f.r - f.g < 0.03 ? f.r : m.b; vP = vec3(uGrid.x + q.x * uGrid.z, y + uGrid.w, uGrid.y + q.y * uGrid.z); gl_Position = uMat * vec4(vP, 1.0); }
