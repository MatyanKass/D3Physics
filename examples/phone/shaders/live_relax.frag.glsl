// One round of Jacobi for the pressure; uP[8].x: how far beyond (or short of) the mean of the neighbours.
#include "live.glsl"
out vec4 o;
void main(){
  ivec3 N = CELLS, c = cellAt(N); o = texelFetch(uT0, on(c, N), 0);
  if (o.z < 0.5) return;
  int m = int(o.z + 0.5); float s = 0.0, k = 0.0;
  for (int i = 0; i < 6; i++) if (((m >> i) & 1) == 1) { ivec3 q = c; q[i >> 1] += (i & 1) * 2 - 1; k += 1.0; if (within(q, N)) s += texelFetch(uT0, on(q, N), 0).x; else s -= o.x; }
  o.x = mix(o.x, (s - o.y) / k, uP[8].x);
}
