// What the fine cells have not reached goes to cells twice as large. uP[0]: the coarse box; uT0: the fine pressure.
#include "live.glsl"
out vec4 o;
bool solid(ivec3 c, ivec3 F){ int k = 0; for (int i = 0; i < 8; i++) if (texelFetch(uT0, on(c * 2 + ivec3(i & 1, (i >> 1) & 1, i >> 2), F), 0).z < -0.5) k++; return k > 3; }
void main(){
  ivec3 N = CELLS, F = N * 2, c = cellAt(N); float r = 0.0; int walls = 0;
  for (int j = 0; j < 8; j++) {
    ivec3 q = c * 2 + ivec3(j & 1, (j >> 1) & 1, j >> 2); vec4 p = texelFetch(uT0, on(q, F), 0);
    if (p.z < -0.5) { walls++; continue; }
    int m = int(p.z + 0.5); float s = 0.0;
    for (int i = 0; i < 6; i++) if (((m >> i) & 1) == 1) { ivec3 k = q; k[i >> 1] += (i & 1) * 2 - 1; s += (within(k, F) ? texelFetch(uT0, on(k, F), 0).x : -p.x) - p.x; }
    r += p.y - s;
  }
  if (walls > 3) { o = vec4(0.0, 0.0, -1.0, 0.0); return; }
  float open = 0.0;
  for (int i = 0; i < 6; i++) { ivec3 k = c; k[i >> 1] += (i & 1) * 2 - 1; if (!within(k, N) || !solid(k, F)) open += float(1 << i); }
  o = vec4(0.0, r * 0.5, open, 0.0);
}
