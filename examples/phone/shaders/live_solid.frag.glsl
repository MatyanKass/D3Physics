// What stands and moves in the box and what gives off fuel. o: of a solid cell its velocity, 1; of a free one the share of
// fuel that is kept there, how fast it streams off (m/s), how fast the share is reached (1/s, 0: at once), 0.
#include "live.glsl"
uniform vec4 uList[92];   // solids, 5 each: middle, kind (0 box, 1 ball, 2 capsule along y); half size, how much it burns; turn; velocity, share of fuel; spin, seed
out vec4 o;               // then sources, 2 each: middle, radius; kind (0 a disc, 1 a ball that flies apart), share of fuel, m/s (1/s for a blast), seed
void main(){
  ivec3 c = cellAt(CELLS); float dx = uP[1].w; vec3 p = (vec3(c) + 0.5) * dx; o = vec4(0.0);
  if (p.y + uP[1].y < uP[5].x) { o.a = 1.0; return; }
  int ns = int(uP[5].z), nq = int(uP[5].w); float t = uP[3].w;
  for (int i = 0; i < ns; i++) {
    vec4 a = uList[i * 5], h = uList[i * 5 + 1], q = uList[i * 5 + 2], v = uList[i * 5 + 3], w = uList[i * 5 + 4];
    vec3 r = p - a.xyz, l = unturn(q, r); float d;
    if (a.w < 0.5) { vec3 e = abs(l) - max(h.xyz, vec3(0.6 * dx)); d = length(max(e, 0.0)) + min(max(e.x, max(e.y, e.z)), 0.0); }
    else if (a.w < 1.5) d = length(l) - max(h.x, 0.6 * dx);
    else { l.y -= clamp(l.y, -h.y, h.y); d = length(l) - max(h.x, 0.6 * dx); }
    if (d < 0.0) { o = vec4(v.xyz + cross(w.xyz, r), 1.0); return; }
    if (h.w > 0.0 && d < 1.25 * dx) {   // vapour comes out of its skin
      float n = textureLod(uNoise, l * 0.8 + vec3(w.w * 7.0, t * 0.045, w.w * 3.0), 0.0).r * 0.62 + textureLod(uNoise, l * 1.1 + vec3(t * 0.08, w.w * 5.0, 0.0), 0.0).b * 0.38;
      float top = max(turn(q, step(max(abs(l.x) - h.x, abs(l.z) - h.z), abs(l.y) - h.y) * vec3(0.0, sign(l.y), 0.0)).y, 0.0);   // more from on top, where it lies in its own flame
      float lid = smoothstep(0.30, 0.55, n + 0.06 * h.w + 0.18);
      // A wall burns from a foot upwards, without gaps: what burns below heats what is above it. The foot runs in waves around the body, so
      // the noise knows no height; patches of it with ends below would let the flame hang down like drops.
      float reach = max(h.x * abs(turn(q, vec3(1.0, 0.0, 0.0)).y) + h.y * abs(turn(q, vec3(0.0, 1.0, 0.0)).y) + h.z * abs(turn(q, vec3(0.0, 0.0, 1.0)).y), 0.05), high = 0.5 + 0.5 * r.y / reach;
      // The foot goes up and down along the wall and in time: broad low bows with narrow notches between them, that point upwards.
      vec3 wall = vec3(r.x * 0.9 + w.w * 7.0, t * 0.16, r.z * 0.9 + w.w * 3.0); float notch = max(1.0 - abs(textureLod(uNoise, wall, 0.0).r - 0.5) * 9.0, 0.0);
      float foot = -0.06 + 0.34 * notch * notch + 0.20 * smoothstep(0.42, 0.72, textureLod(uNoise, wall * 0.5 + 0.4, 0.0).r) + 0.25 * (1.0 - h.w);
      // streams of gas side by side, thin or missing between, that run up
      float stream = smoothstep(0.30, 0.48, textureLod(uNoise, vec3(r.x * 2.2 + w.w, r.y * 0.35 - t * 0.45, r.z * 2.2), 0.0).r);
      float side = smoothstep(foot - 0.03, foot + 0.10, high);
      float fan = (0.3 + 0.7 * h.w) * (1.0 + 0.07 * min(length(v.xyz - uP[3].xyz * 0.7), 14.0));   // moving air fans the embers
      // The sheet on a wall is thinner than a cell at its foot and grows upwards: y below 0 says how much soot the cell can hold there, 1 + y.
      float full = smoothstep(foot - 0.05, foot + 0.60, high); full = 0.02 + 0.88 * (0.12 + 0.88 * full) * full * mix(mix(0.8, 0.08, smoothstep(foot, foot + 0.30, high)), 1.0, stream);
      o.xyz = vec3(v.w * mix(mix(0.60, 0.75, high) * mix(0.85, 1.1, stream), 1.0, top), mix(full - 1.0, 0.7, top), mix(side * 14.0, lid * 5.5, top) * uP[8].z * fan);
      if (o.z < 0.02) o.xyz = vec3(0.0);
    }
  }
  for (int i = 0; i < nq; i++) {
    vec4 a = uList[ns * 5 + i * 2], b = uList[ns * 5 + i * 2 + 1]; vec3 r = p - a.xyz;
    if (b.x > 1.5) {          // a blast: spray that turns to vapour, more of it in some directions; y: how fast that adds volume, 1/s
      float d = length(r), n = textureLod(uNoise, r / max(d, dx) * 0.33 + b.w, 0.0).r * 0.6 + textureLod(uNoise, r / max(d, dx) * 0.9 + b.w, 0.0).g * 0.4;
      if (d < a.w * (uP[7].w > 0.0 ? 0.35 + 1.5 * smoothstep(0.36, 0.66, n) : 0.45 + 1.15 * smoothstep(0.30, 0.70, n) + 0.7 * smoothstep(0.0, -0.45, r.y / a.w) * smoothstep(0.42, 0.62, n))) {   // spray and vapour in rich clots with air between: it burns all through, not only around
        float clot = textureLod(uNoise, r / a.w * 0.45 + b.w * 1.7, 0.0).r * 0.6 + textureLod(uNoise, r / a.w * 0.9 + b.w, 0.0).b * 0.4;
        o = vec4(b.y * mix(0.10, 1.0, smoothstep(0.40, 0.66, clot)) * mix(0.75, 1.0, smoothstep(-0.4, 0.4, r.y / a.w)), max(b.z * mix(0.3, 1.8, smoothstep(0.35, 0.68, n)), 1.6), 0.0, 0.0);
      }
      continue;
    }
    if (b.x < 0.5 && r.y > -dx && r.y < 1.6 * dx) {
      float n = textureLod(uNoise, vec3(p.x + uP[1].x, t * 0.35, p.z + uP[1].z) * 0.19 + b.w, 0.0).r * 0.6 + textureLod(uNoise, vec3(p.x + uP[1].x, t * 0.6, p.z + uP[1].z) * 0.55 + b.w, 0.0).b * 0.4;
      float e = smoothstep(1.0, 0.82, length(r.xz) / a.w + (b.z > 1.0 ? 0.5 * (n - 0.5) : 1.0 * (n - 0.50) + 0.3 * max(r.y, 0.0) / dx)), g = e * b.y * (b.z > 1.0 ? 1.0 : clamp(0.55 + (n - 0.42) * 3.0, 0.3, 1.5));
      if (g > o.x) o.xy = vec2(g, b.z);
    }
  }
}
