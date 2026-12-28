// What the pressure has to undo. o: pressure to start from, m/s; divergence times the cell, m/s; which of the six neighbours are open (bits), -1: solid
#include "live.glsl"
out vec4 o;                  // uT0: velocity; uT1: swelling; uT2: solids; uT3: pressure of the step before
void main(){
  ivec3 N = CELLS, c = cellAt(N); vec4 S = texelFetch(uT2, on(c, N), 0);
  if (S.a > 0.5) { o = vec4(0.0, 0.0, -1.0, 0.0); return; }
  vec3 v = texelFetch(uT0, on(c, N), 0).xyz; float r = 0.0, open = 0.0;
  for (int i = 0; i < 6; i++) {
    int a = i >> 1; ivec3 e = ivec3(0); e[a] = (i & 1) * 2 - 1; ivec3 k = c + e; float face = v[a];
    if (!within(k, N)) open += float(1 << i);
    else { vec4 s = texelFetch(uT2, on(k, N), 0); if (s.a > 0.5) face = s[a]; else { face = 0.5 * (face + texelFetch(uT0, on(k, N), 0)[a]); open += float(1 << i); } }
    r += face * float(e[a]);
  }
  vec3 x = (vec3(c) + 0.5) * uP[8].w + uP[2].xyz;
  o = vec4(beyond(x, uP[0].xyz) ? 0.0 : cellOf(uT3, ivec3(x), N).x, r - texelFetch(uT1, on(c, N), 0).x * uP[1].w, open, 0.0);
}
