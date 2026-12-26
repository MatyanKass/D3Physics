// Water in the air. One quad per drop or piece of a sheet: the ellipse that its real size, its flight while the shutter is open
// (1/60 s) and one dot of the target make on the screen. Its water is spread over that area, so a sheet seen along its edge is
// a thin line and the thicker for it.
// uPass 0: into the field (thickness, white, mist, nearness), what stands together or is large enough to be seen as a body;
// uPass 1: straight into the picture, the single small ones.
#include "common.glsl"
layout(location=0) in vec4 aP; layout(location=1) in vec4 aV; layout(location=2) in vec4 aL; layout(location=3) in vec4 aW; layout(location=4) in vec4 aB;
uniform mat4 uMat; uniform vec3 uEye, uVel; uniform vec2 uPx; uniform float uPass; // uPx: dots of the target, and of the picture, to a metre at 1 m; uVel: m/s of the camera that goes along
out vec2 vQ; out vec2 vS; flat out vec4 fA; flat out vec4 fB;
void main(){
  vec2 c = vec2((gl_VertexID & 1) * 2 - 1, (gl_VertexID & 2) - 1); vec3 to = aP.xyz - uEye; float far = max(length(to), 0.1); vec3 d = to / far;
  float px = uPx.x / far, r = aP.w, film = step(1.5, aL.w), mist = step(0.5, aL.w) * (1.0 - film), torn = film > 0.5 ? aL.w - 2.0 : 1.0, cloud = (1.0 - film) * (1.0 - mist) * step(1e-4, aW.x);
  float body = max(0.7 * smoothstep(0.35, 0.8, aV.w) * (1.0 - mist), max(film, cloud)), share = mist > 0.5 ? 1.0 - uPass : uPass > 0.5 ? 1.0 - body : body;
  gl_Position = vec4(2.0, 2.0, 2.0, 1.0); vQ = c; vS = vec2(0.0); fA = fB = vec4(0.0); share *= smoothstep(0.5, 1.6, far); if (share < 0.02) return; // on the lens it would cover half the picture
  vec3 e1 = normalize(cross(d, vec3(0.0, 1.0, 0.0)) + vec3(1e-4, 0.0, 0.0)), e2 = cross(e1, d);
  // the ellipse x' S^-1 x = 1
  vec2 a = vec2(dot(aW.xyz, e1), dot(aW.xyz, e2)) * film, b = vec2(dot(aB.xyz, e1), dot(aB.xyz, e2)) * film, v = vec2(dot(aV.xyz - uVel, e1), dot(aV.xyz - uVel, e2)) / 120.0;
  v *= min(1.0, 0.035 * far / max(length(v), 1e-5)); // half the way in 1/60 s, and no more than a small share of the picture
  float seed = aL.y; vec2 way = vec2(dot(aV.xyz, e1), dot(aV.xyz, e2)); v += cloud * way * 0.9 * aW.x / max(length(aV.xyz), 1.0); // large droplets run ahead, fine ones stay behind
  float round = film > 0.5 ? 0.008 : mist > 0.5 ? 0.08 + 0.4 * aL.z : cloud > 0.5 ? 1.35 * aW.x + 0.01 : uPass > 0.5 ? min(0.8 * r + 0.002, r * r * 90.0 + 0.8 * r) + step(0.005, r) * 1.6 * r : r * mix(2.8, 3.2, aV.w) + 0.015; round = max(round, (uPass > 0.5 ? 0.6 : 1.4) / px);
  float w = 4.4, xx = w * (a.x * a.x + b.x * b.x) + v.x * v.x * (1.0 - film) + round * round, yy = w * (a.y * a.y + b.y * b.y) + v.y * v.y * (1.0 - film) + round * round, xy = w * (a.x * a.y + b.x * b.y) + v.x * v.y * (1.0 - film);
  float mid = 0.5 * (xx + yy), dif = 0.5 * (xx - yy), root = sqrt(dif * dif + xy * xy), l1 = mid + root, l2 = max(mid - root, 1e-8);
  vec2 x = root > 1e-7 * mid ? (abs(dif + root) > abs(xy) ? normalize(vec2(dif + root, xy)) : normalize(vec2(xy, root - dif))) : vec2(1.0, 0.0), y = vec2(-x.y, x.x); float len = sqrt(l1), wide = sqrt(l2);
  vec2 q = x * (c.x * len) + y * (c.y * wide); float volume = 4.18879 * r * r * r, thick = share * volume * 0.95493 / (len * wide); // (1 - s^2)^2 over the ellipse is pi / 3
  if (cloud > 0.5) thick *= 0.0018 / clamp(aW.y, 0.0004, 0.006); // droplets hide by their cross-section, 0.75 / radius per m of water; the field counts 420 / m
  if (mist > 0.5) thick = share * 0.0045 * smoothstep(0.0, 0.1, aL.z) * (1.0 - smoothstep(0.4, 1.1, aL.z)) / (wide * len);
  else if (uPass > 0.5) thick = share * min(1.0, 3.5 * r * r / (len * wide) + 0.1);
  gl_Position = uMat * vec4(aP.xyz + aB.xyz * film + e1 * q.x + e2 * q.y, 1.0);
  if (film > 0.5) { // where this dot is in its sheet: along the edge that threw it, and back in time
    vec2 k = vec2(yy * q.x - xy * q.y, xx * q.y - xy * q.x) * (w / max(xx * yy - xy * xy, 1e-12));
    vS = vec2(aW.w + dot(a, k) * length(aW.xyz), aB.w - aV.w * (1.0 + dot(b, k)));
  } else vS = vec2(c.x * len * (cloud > 0.5 ? wide / len : 1.0), c.y * wide) + seed * vec2(7.31, 3.17);
  fA = vec4(thick, aL.x, mist, cloud); fB = vec4(seed, film, torn, wide * px);
}
