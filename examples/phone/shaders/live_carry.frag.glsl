// Fuel, lost heat, soot and temperature go with the gas: the first half of MacCormack's step (Selle and others, J. Sci. Comput. 35, 2008).
#include "live.glsl"
out vec4 o;               // uT0: fuel share, heat lost K, soot, K; uT1: velocity
void main(){
  vec3 n = uP[0].xyz, x = (vec3(cellAt(CELLS)) + 0.5) * uP[8].w + uP[2].xyz, v = field(uT1, x, n).xyz, at = x - v * uP[2].w * uP[8].w / uP[1].w;
  o = beyond(at, n) || beyond(x, n) ? vec4(0.0, 0.0, 0.0, uP[5].y) : field(uT0, at, n);
}
