// The second half of the step, and what burns: fuel burns as fast as it mixes (Burke and Schumann 1928), so temperature
// follows from the mixture and from the heat that soot has radiated away. As tools/fire_solver.h, that is checked against films.
#include "live.glsl"
const float SMOKE = 0.30;   // what is not burnt of the soot, for as much fuel as there is air for: it leaves the tips as smoke
layout(location=0) out vec4 o; layout(location=1) out vec4 oGrow;   // 1/s, how fast the gas swells
void main(){                 // uT0: before; uT1: velocity; uT2: after the first half; uT3: solids and sources
  ivec3 N = CELLS, c = cellAt(N); vec3 n = uP[0].xyz, x = (vec3(c) + 0.5) * uP[8].w + uP[2].xyz; float dt = uP[2].w, s = dt / uP[1].w;
  vec4 S = texelFetch(uT3, on(c, N), 0); oGrow = vec4(0.0);
  if (S.a > 0.5) {   // nothing goes through a wall: just inside it is as the gas before it, so that a flame lies on it and is not cut off half a cell away
    vec4 sum = vec4(0.0); float k = 0.0;
    for (int i = 0; i < 6; i++) { ivec3 q = c; q[i >> 1] += (i & 1) * 2 - 1; if (within(q, N) && texelFetch(uT3, on(q, N), 0).a < 0.5) { sum += texelFetch(uT2, on(q, N), 0); k += 1.0; } }
    o = k > 0.0 ? sum / k : vec4(0.0, 0.0, 0.0, uP[5].y); return;
  }
  vec3 v = gasAt(uT1, x, n), at = x - v * s * uP[8].w; vec4 r = texelFetch(uT2, on(c, N), 0);
  if (!beyond(at, n - 1.0) && !beyond(x, n) && all(greaterThan(at, vec3(1.0)))) {
    vec4 back = field(uT2, vec3(c) + 0.5 + v * s, n), was = uP[8].w == 1.0 ? cellOf(uT0, ivec3(x), N) : field(uT0, x, n);
    ivec3 b = ivec3(floor(at - 0.5)); vec4 lo = vec4(1e9), hi = vec4(-1e9);
    for (int i = 0; i < 8; i++) { vec4 q = cellOf(uT0, b + ivec3(i & 1, (i >> 1) & 1, i >> 2), N); lo = min(lo, q); hi = max(hi, q); }
    r = clamp(r + 0.5 * (was - back), lo, hi);
  }
  if (S.z > 0.0) r.x += max(S.x - r.x, 0.0) * min(S.z * dt, 1.0); else if (S.x > 0.0) r.x = max(r.x, S.x);   // skin that gives off so much a second; a pool that keeps its share
  if (S.x > 0.0 && S.y > 1.5) r.z = max(r.z, 0.7);   // thrown up petrol is alight and sooty from the first
  if (uP[7].z < 0.0) {   // behind a body that rushes along the wake tears the flame: the longer it is on its way the more air is in it, in streaks
    vec3 w = uP[1].xyz + (vec3(c) + 0.5) * uP[1].w; float k = textureLod(uNoise, w * 0.9, 0.0).r * 0.6 + textureLod(uNoise, w * 2.3, 0.0).b * 0.4;
    r.xz *= exp(-dt * -uP[7].z * 2.2 * smoothstep(40.0, 420.0, r.y) * smoothstep(0.34, 0.60, k));
  }
  if (uP[7].w == 0.0) {   // near the walls and the top of the box more and more air comes in: the richest gas burns longest, so a flame that gets there ends in a point of its own
    vec3 m = vec3(c) + 0.5, e = min(m, n - m); r.xz *= exp(-dt * 11.0 * smoothstep(uP[7].z > 0.0 ? 0.15 : 0.25, uP[7].z > 0.0 ? 0.03 : 0.05, min(min(e.x, e.z), n.y - m.y) / n.x));
  }
  float before = r.w, z = clamp(r.x, 0.0, 1.0), f = z / ZST, up = rise(z), lost = clamp(r.y, 0.0, up), T = uP[5].y + up - lost;
  float warm = clamp((T - 1150.0) / 350.0, 0.0, 1.0), make = uP[4].x * ((uP[7].z > 0.0 ? 0.12 : 0.24) + 1.1 * smoothstep(0.0, 0.5, r.z)) * warm * clamp((f - 1.05) * 3.0, 0.0, 1.0) * clamp((6.0 - f) / 3.0, 0.0, 1.0), burn = uP[4].y * warm * clamp((1.15 - f) * 3.0, 0.0, 1.0);
  // the first soot comes slowly and then grows on what there is: a flame on a wall is thin and faint at its foot
  float soot = max(0.0, (r.z + dt * make * min(f, 2.0) + dt * burn * min(r.z, SMOKE * f)) / (1.0 + dt * (burn + make)));
  if (S.z > 0.0 && S.y < 0.0) soot = min(soot, 1.0 + S.y);
  if (S.x > 0.0 && S.z == 0.0 && S.y < 1.5) soot = min(soot, 0.26);   // over a pool lies clear vapour; soot comes higher up
  float t4 = T / 1800.0; t4 *= t4; lost = min(lost + dt * uP[4].z * min(soot + 0.12, 1.0) * t4 * t4, up); T = uP[5].y + up - lost;
  if (uP[7].z > 0.0) {   // a ball of petrol: all of the swelling counts. What is too much for one step comes with the next, for the cell keeps the heat to which it has swollen
    float g = clamp(log(T / max(before, 200.0)) / dt, -uP[7].z, uP[7].z); T = max(before, 200.0) * exp(g * dt); oGrow = vec4(g);
    if (S.x > 0.0 && S.y > 1.5) oGrow += S.y;   // and the spray brings its own vapour along
  } else oGrow = vec4(clamp((T - before) / (max(before, 250.0) * dt), -25.0, 25.0));
  o = vec4(z < 2e-4 ? 0.0 : z, lost, soot < 2e-4 ? 0.0 : soot, T);
}
