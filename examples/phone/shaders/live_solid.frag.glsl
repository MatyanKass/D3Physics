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
    if (d < 0.0) {
      o = vec4(v.xyz + cross(w.xyz, r), 1.0);
      if (h.w > 0.0 && a.w < 0.5) { vec3 e = abs(l) - h.xyz; float m = max(e.x, max(e.y, e.z)); if (e.y < m) { vec3 out_ = turn(q, step(m, e) * sign(l)); o.xyz += out_ * (0.15 + 0.10 * clamp(dot(out_, v.xyz - uP[3].xyz * 0.7), 0.0, 3.0)) * h.w; } }   // vapour streams out of a burning wall and swells: the flame stands off it
      return;
    }
    if (h.w > 0.0 && d < max(1.25 * dx, 0.044)) {   // vapour comes out of its skin and fills a layer of some centimetres
      float n = textureLod(uNoise, l * 0.8 + vec3(w.w * 7.0, t * 0.045, w.w * 3.0), 0.0).r * 0.62 + textureLod(uNoise, l * 1.1 + vec3(t * 0.08, w.w * 5.0, 0.0), 0.0).b * 0.38;
      float top = max(turn(q, step(max(abs(l.x) - h.x, abs(l.z) - h.z), abs(l.y) - h.y) * vec3(0.0, sign(l.y), 0.0)).y, 0.0);   // more from on top, where it lies in its own flame
      float lid = smoothstep(0.30, 0.55, n + 0.06 * h.w + 0.18);
      // A wall gives off gas in patches, more of them low down, that wander; none along its upper edge. What leaves a patch runs up the wall and
      // ends in a tongue by itself. It leaves clear and gets its soot on the way (y below 0: the soot that the cell can hold is 1 + y).
      float reach = max(h.x * abs(turn(q, vec3(1.0, 0.0, 0.0)).y) + h.y * abs(turn(q, vec3(0.0, 1.0, 0.0)).y) + h.z * abs(turn(q, vec3(0.0, 0.0, 1.0)).y), 0.05), high = 0.5 + 0.5 * r.y / reach;
      float patch_ = textureLod(uNoise, r * vec3(1.5, 0.6, 1.5) + vec3(w.w * 7.0, t * 0.10, w.w * 3.0), 0.0).r * 0.65 + textureLod(uNoise, r * vec3(3.7, 1.6, 3.7) + vec3(w.w, t * 0.45, 0.0), 0.0).b * 0.35;
      // Where the air blows against the wall it presses the flame to it: a thin sheet that needs more gas to live, all along the wall, and that the air carries up and round the edges.
      vec3 e = abs(l) - h.xyz; float front = a.w < 0.5 ? clamp(0.6 * dot(turn(q, step(max(e.x, max(e.y, e.z)), e) * sign(l)), v.xyz - uP[3].xyz * 0.7), 0.0, 1.0) : 0.0;
      float side = smoothstep(0.51, 0.58, patch_ + 0.08 * h.w + 0.07 * front) * smoothstep(0.85 + 0.1 * front, 0.40 + 0.2 * front, high) * (1.0 + 1.2 * front);
      float fan = (0.3 + 0.7 * h.w) * (1.0 + 0.07 * min(length(v.xyz - uP[3].xyz * 0.7), 14.0));   // moving air fans the embers
      o.xyz = vec3(v.w * mix(0.95, 1.0, top), mix(-0.97, 0.7, top), mix(side * 22.0, lid * 7.0, top) * uP[8].z * fan);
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
