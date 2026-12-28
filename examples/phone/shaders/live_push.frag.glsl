// The gas carries its own velocity; hot gas rises; eddies that the cells smear are fed again (Fedkiw, Stam, Jensen 2001); the
// wind comes in from the sides; the front of a blast sweeps through; what is solid moves as it does.
#include "live.glsl"
out vec4 o;                  // uT0: velocity; uT1: burnt field, now; uT2: curl; uT3: solids and sources
void main(){
  ivec3 N = CELLS, c = cellAt(N); vec4 S = texelFetch(uT3, on(c, N), 0);
  if (S.a > 0.5) { o = vec4(S.xyz, 0.0); return; }
  vec3 n = uP[0].xyz, m = vec3(c) + 0.5, x = m + uP[2].xyz; float dt = uP[2].w, dx = uP[1].w; vec3 wind = windAt(uP[1].y + m.y * dx);
  vec3 v = field(uT0, x, n).xyz, at = x - v * dt / dx; vec4 q = texelFetch(uT1, on(c, N), 0);
  v = beyond(at, n) || beyond(x, n) ? wind : field(uT0, at, n).xyz;
  float lift = q.w / uP[5].y - 1.0; v.y += dt * 9.81 * lift / (1.0 + 0.55 * max(lift, 0.0));
  if (!beyond(x, n) && (lift > 0.06 || q.z > 0.01)) {
    ivec3 k = ivec3(x); const ivec2 e = ivec2(1, 0); vec3 w = cellOf(uT2, k, N).xyz;
    vec3 g = vec3(cellOf(uT2, k + e.xyy, N).w - cellOf(uT2, k - e.xyy, N).w, cellOf(uT2, k + e.yxy, N).w - cellOf(uT2, k - e.yxy, N).w, cellOf(uT2, k + e.yyx, N).w - cellOf(uT2, k - e.yyx, N).w);
    v += uP[8].x * dt * dx * cross(g / sqrt(dot(g, g) + 1e-4), w);
  }
  float stir = max(min(lift, 2.0), 0.8 * min(q.z, 1.0));   // dust and smoke that have cooled still roll
  if (stir > 0.05) {   // eddies about as large as a few cells, that so coarse a field does not make by itself: they ride up with the gas
    vec3 w = uP[1].xyz + m * dx, t = vec3(0.0, uP[3].w, 0.0); float a = 0.30 / (dx * 7.0), b = 0.30 / (dx * 3.2);
    vec3 e = textureLod(uNoise, (w - t * 1.3) * a, 0.0).rab + textureLod(uNoise, (w - t * 2.1) * b + 0.31, 0.0).bra - 1.0;
    v += dt * uP[8].y * stir * e;
  }
  if (S.x > 0.0 && S.y > 1.5) { vec3 r = m * dx - uP[6].xyz; r.y = 0.75 * max(r.y, 0.0); v = r / max(length(r), 0.5 * dx) * S.y; v.y += 0.4 * S.y; }
  else if (S.x > 0.0) v.y = max(v.y, max(S.y, 0.0));
  if (uP[6].w > 0.0) { vec3 r = m * dx - uP[6].xyz; float d = length(r), k = smoothstep(uP[7].x, 0.0, uP[6].w - d) * step(d, uP[6].w); v += r / max(d, 0.1) * k * uP[7].y * min(dt * 60.0, 1.0); }
  float rim = min(min(m.x, n.x - m.x), min(m.z, n.z - m.z));   // near the sides the air is that of the world
  v = mix(v, vec3(wind.x, max(v.y, 0.0), wind.z), clamp((5.0 - rim) / 5.0, 0.0, 1.0) * min(12.0 * dt, 1.0) * (dot(v.xz - wind.xz, m.xz - 0.5 * n.xz) > 0.0 ? 1.0 : 0.25));
  o = vec4(clamp(v, vec3(-60.0), vec3(60.0)), 0.0);
}
