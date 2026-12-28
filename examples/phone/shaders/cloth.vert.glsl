#include "common.glsl"
// A sheet of cloth: one patch, drawn once for every cell of the solver's grid, bent by the points and slopes of its corners
// (a Hermite patch, so that no cell shows). demo_cloth() in demo.cpp fills the texture: three texels a point.
layout(location=0) in vec4 aPatch;   // place in the cell; -1 or 1: the quarter it belongs to
uniform mat4 uMat; uniform highp sampler2D uCloth; uniform vec4 uSheet; uniform vec2 uSize;   // first texel, points across, points down; m
out vec3 vP, vN, vU, vV, vM; out vec2 vS, vWear; out vec2 vCell; flat out vec2 vCut;
vec4 at(int i){ return texelFetch(uCloth, ivec2(i & 255, i >> 8), 0); }
// what the two ends of an edge count for: places in x and y, slopes in z and w; d: the same for the slope of the curve
void ends(float t, float side, bool cut, out vec4 h, out vec4 d){
  if (cut) { h = side < 0.0 ? vec4(1.0, 0.0, t, 0.0) : vec4(0.0, 1.0, 0.0, t - 1.0); d = side < 0.0 ? vec4(0.0, 0.0, 1.0, 0.0) : vec4(0.0, 0.0, 0.0, 1.0); return; }
  float a = t * t, b = a * t;
  h = vec4(2.0 * b - 3.0 * a + 1.0, 3.0 * a - 2.0 * b, b - 2.0 * a + t, b - a);
  d = vec4(6.0 * a - 6.0 * t, 6.0 * t - 6.0 * a, 3.0 * a - 4.0 * t + 1.0, 3.0 * a - 2.0 * t);
}
void main(){
  ivec3 s = ivec3(uSheet.xyz + 0.5); int nx = s.y, w = nx - 1, c = gl_InstanceID % w, r = gl_InstanceID / w, i = r * nx + c;
  vec4 p[4], u[4], v[4];
  for (int k = 0; k < 4; k++) { int j = s.x + 3 * (i + (k & 1) + (k >> 1) * nx); p[k] = at(j); u[k] = at(j + 1); v[k] = at(j + 2); }
  int state = int(p[0].w + 0.5);
  bool cutU = (state & 1) != 0, cutV = (state & 2) != 0;
  vec4 hu, du, hv, dv; ends(aPatch.x, aPatch.z, cutU, hu, du); ends(aPatch.y, aPatch.w, cutV, hv, dv);
  vec3 q = vec3(0.0), qu = q, qv = q; vec2 wear = vec2(0.0);
  for (int k = 0; k < 4; k++) {
    int a = k & 1, b = k >> 1;
    q += p[k].xyz * (hu[a] * hv[b]) + u[k].xyz * (hu[a + 2] * hv[b]) + v[k].xyz * (hu[a] * hv[b + 2]);
    qu += p[k].xyz * (du[a] * hv[b]) + u[k].xyz * (du[a + 2] * hv[b]) + v[k].xyz * (du[a] * hv[b + 2]);
    qv += p[k].xyz * (hu[a] * dv[b]) + u[k].xyz * (hu[a + 2] * dv[b]) + v[k].xyz * (hu[a] * dv[b + 2]);
    wear += vec2(u[k].w, v[k].w) * ((a == 0 ? 1.0 - aPatch.x : aPatch.x) * (b == 0 ? 1.0 - aPatch.y : aPatch.y));
  }
  vec2 cell = uSize / vec2(w, s.z - 1);
  vP = q; vN = cross(qu, qv); vU = qu / cell.x; vV = qv / cell.y;
  vM = vec3(dot(vU, vU), dot(vV, vV), dot(vU, vV));   // how the cloth is drawn together: 1, 1, 0 as it was made
  vS = (vec2(c, r) + aPatch.xy) * cell; vCell = aPatch.xy; vCut = vec2(cutU, cutV); vWear = wear;
  gl_Position = uMat * vec4(q, 1.0);
  if ((state & 4) != 0) gl_Position = vec4(2.0, 2.0, 2.0, 1.0);
}
