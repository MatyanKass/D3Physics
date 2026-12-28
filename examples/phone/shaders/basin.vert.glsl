#include "common.glsl"
#include "basin.glsl"
uniform mat4 uMat; out vec3 vP; out vec2 vAt;
const int SIDE = 40;   // quads along each side, no buffers
void main(){
  int cell = gl_VertexID / 6, k = gl_VertexID % 6; ivec2 c = ivec2(cell % SIDE, cell / SIDE) + ivec2(k == 2 || k == 1 || k == 5 ? 1 : 0, k == 1 || k == 4 || k == 5 ? 1 : 0);
  vAt = vec2(c) / float(SIDE); vec3 h = uB[2].xyz; vec4 w = columns(vAt);
  float up = clamp((w.x + h.y) / (2.0 * h.y), 0.0, 1.0); vec2 wide = mix(vec2(uB[0].w, uB[2].w), vec2(1.0), up);
  // over the rim it may stand in the middle, at the walls it runs over
  vec2 wall = (0.5 - abs(vAt - 0.5)) * 2.0 * h.xz; float y = min(w.x, uB[4].w + 0.5 * min(wall.x, wall.y));
  vec2 xz = (vAt * 2.0 - 1.0) * h.xz; xz = clamp(xz, -h.xz * wide, h.xz * wide);
  vP = uB[0].xyz + turn(uB[1], vec3(xz.x, y + 0.003, xz.y)); gl_Position = uMat * vec4(vP, 1.0);
}
