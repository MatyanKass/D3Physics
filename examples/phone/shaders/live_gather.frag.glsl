// What moves the gas has cells twice as wide as what burns: the mean of eight. o: how fast it swells 1/s, 0, soot, K
#include "live.glsl"
out vec4 o;                  // uT0: the burnt field; uT1: swelling. uP[0]: the wide cells
vec4 eight(sampler2D t, ivec3 c, ivec3 F){
  vec2 s = 1.0 / vec2(textureSize(t, 0)); ivec3 q = c * 2; return 0.5 * (textureLod(t, (vec2(on(q, F)) + 1.0) * s, 0.0) + textureLod(t, (vec2(on(q + ivec3(0, 0, 1), F)) + 1.0) * s, 0.0));
}
void main(){
  ivec3 c = cellAt(CELLS), F = CELLS * 2; vec4 q = eight(uT0, c, F); o = vec4(eight(uT1, c, F).x, 0.0, q.z, q.w);
}
