// The box around one standing flame; its back faces are drawn, so that the eye may be inside it.
#include "common.glsl"
uniform mat4 uMat;
uniform vec4 uBase;   // foot of the flame, diameter m
uniform vec4 uSize;   // spare, height of the box m
uniform vec4 uBox;    // middle of the box from the foot along x and z, its half widths, m
out vec3 vW;
void main(){
  int i = gl_VertexID, a = i / 12, s = (i / 6) & 1, k = i % 6;                     // axis, side, corner
  int c = k == 0 ? 0 : k == 1 ? 1 : k == 2 ? 3 : k == 3 ? 0 : k == 4 ? 3 : 2;
  vec3 p; float u = float(c & 1), v = float(c >> 1), w = float(s);
  if ((s == 0) == (a != 1)) { float t = u; u = v; v = t; }
  p = a == 0 ? vec3(w, u, v) : a == 1 ? vec3(u, w, v) : vec3(u, v, w);
  vW = uBase.xyz + vec3(uBox.x, 0.0, uBox.y) + (p * vec3(2.0, 1.0, 2.0) - vec3(1.0, 0.04, 1.0)) * vec3(uBox.z, uSize.y, uBox.w);
  gl_Position = uMat * vec4(vW, 1.0);
}
