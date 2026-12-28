#include "live.glsl"
out vec4 o;   // the velocity uT0 without what the pressure uT1 takes; uT2: solids
void main(){
  ivec3 N = CELLS, c = cellAt(N); vec4 S = texelFetch(uT2, on(c, N), 0); 
  if (S.a > 0.5) {   // Just inside a wall the gas is taken to slide along it: the layer that sticks to it is far thinner than a cell. A ball of petrol sticks: it would run out along the ground.
    vec4 sum = vec4(0.0); float k = 0.0;
    for (int i = 0; i < 6; i++) { int a = i >> 1; ivec3 q = c; q[a] += (i & 1) * 2 - 1; if (uP[7].z <= 0.0 && within(q, N) && texelFetch(uT2, on(q, N), 0).a < 0.5) { vec4 v = texelFetch(uT0, on(q, N), 0); v[a] = S[a]; sum += v; k += 1.0; } }
    o = k > 0.0 ? sum / k : vec4(S.xyz, 0.0); return;
  }
  vec4 p = texelFetch(uT1, on(c, N), 0), was = texelFetch(uT0, on(c, N), 0); int m = int(p.z + 0.5); vec3 v = was.xyz;
  for (int i = 0; i < 6; i++) { int a = i >> 1, e = (i & 1) * 2 - 1; ivec3 k = c; k[a] += e; float q = p.x; if (((m >> i) & 1) == 1) q = within(k, N) ? texelFetch(uT1, on(k, N), 0).x : -p.x; v[a] -= 0.5 * float(e) * (q - p.x); }
  o = vec4(clamp(v, vec3(-60.0), vec3(60.0)), was.w);
}
