#include "live.glsl"
out vec4 o;   // uT0: the fine pressure; uT1: what the coarse cells found, added
void main(){ ivec3 c = cellAt(CELLS); o = texelFetch(uT0, on(c, CELLS), 0); if (o.z > -0.5) o.x += field(uT1, (vec3(c) + 0.5) * 0.5, uP[0].xyz * 0.5).x; }
