#include "live.glsl"
out vec4 o;   // the curl of the velocity uT0, 1/s, and its length
void main(){
  ivec3 N = CELLS, c = cellAt(N); const ivec2 e = ivec2(1, 0);
  vec3 a = cellOf(uT0, c + e.xyy, N).xyz - cellOf(uT0, c - e.xyy, N).xyz, b = cellOf(uT0, c + e.yxy, N).xyz - cellOf(uT0, c - e.yxy, N).xyz, d = cellOf(uT0, c + e.yyx, N).xyz - cellOf(uT0, c - e.yyx, N).xyz;
  o.xyz = vec3(b.z - d.y, d.x - a.z, a.y - b.x) * 0.5 / uP[1].w; o.w = length(o.xyz);
}
