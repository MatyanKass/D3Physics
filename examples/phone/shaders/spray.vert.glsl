// Water in the air that no eye sees as single drops, and what it does to the water below. One quad per drop, cloud or piece of a
// sheet: the ellipse that its real size and its flight while the shutter is open make on the screen, its water spread over it.
// uPass 0: into the field (cover by droplets and water, clear water, haze, nearness); 2: its shadow on the water, 3: its mirror
// picture there, both into the field, too; 1: rings on the water, straight into the picture.
#include "common.glsl"
#include "wall.glsl"
layout(location=0) in vec4 aP; layout(location=1) in vec4 aV; layout(location=2) in vec4 aL; layout(location=3) in vec4 aW; layout(location=4) in vec4 aB; layout(location=5) in vec4 aC;
uniform mat4 uMat; uniform vec3 uEye, uVel; uniform vec2 uPx; uniform float uPass, uLevel; // uPx: dots of the target to a metre at 1 m; uVel: m/s of the camera that goes along; uLevel: of calm water
out vec2 vQ; out vec2 vS; out vec2 vM; flat out vec4 fA; flat out vec4 fB; out vec3 vP; out float vG;
void main(){
  vec2 c = vec2((gl_VertexID & 1) * 2 - 1, (gl_VertexID & 2) - 1); gl_Position = vec4(2.0, 2.0, 2.0, 1.0); vQ = c; vS = vM = vec2(0.0); fA = fB = vec4(0.0); vP = vec3(0.0); vG = 1.0;
  vec3 at = aP.xyz, flip = vec3(1.0); float r = aP.w, kind = aL.w, film = step(1.5, kind), mist = step(0.5, kind) * (1.0 - film), pours = film * step(aV.w, -1e-6), torn = film > 0.5 ? max(kind - 2.0, 0.8 * (1.0 - pours) * smoothstep(0.07, 0.22, aL.z)) : 1.0, /* what has flown a fifth of a second is grain and drops, whole or not */ cloud = (1.0 - film) * (1.0 - mist) * step(1e-4, aW.x);
  if (uPass > 0.5 && uPass < 1.5) { // a ring runs outwards on the water
    if (kind < 3.5 || kind > 4.5) return; float R = 0.03 + 1.2 * r + 0.45 * aL.z; vP = at + vec3(c.x * R, 0.012, c.y * R); if (length(vP - uEye) < 0.5) return; gl_Position = uMat * vec4(vP, 1.0); fA = vec4(aL.z * 2.0, (0.05 + 3.0 * r) / R, 0.0, 0.0); return; } // how old, and how far the speckle of foam reaches
  if (kind > 3.5) return;
  float body = max(0.7 * smoothstep(0.35, 0.8, aV.w) * (1.0 - mist), max(max(film, cloud), mist)); if (body < 0.02) return;
  float over = at.y - uLevel; if (uPass > 1.5) { if (over < 0.05) return; if (uPass > 2.5) { at.y = uLevel - over; flip.y = -1.0; } else at -= SUN * (over / SUN.y); }
  vec3 to = at - uEye; float far = max(length(to), 0.1); vec3 d = to / far; float px = uPx.x / far; body *= smoothstep(0.5, 1.6, far); // on the lens it would cover half the picture
  vec3 e1 = normalize(cross(d, vec3(0.0, 1.0, 0.0)) + vec3(1e-4, 0.0, 0.0)), e2 = cross(e1, d); if (uPass > 1.5 && uPass < 2.5) { e1 = vec3(1.0, 0.0, 0.0); e2 = vec3(0.0, 0.0, 1.0); }
  vec3 W = aW.xyz * flip, B = aB.xyz * flip; if (uPass > 1.5 && uPass < 2.5) { W -= SUN * (W.y / SUN.y); B -= SUN * (B.y / SUN.y); } vec3 V = (aV.xyz - uVel) * flip;
  // the ellipse x' S^-1 x = 1
  vec2 a = vec2(dot(W, e1), dot(W, e2)) * film, b = vec2(dot(B, e1), dot(B, e2)) * film, v = vec2(dot(V, e1), dot(V, e2)) / 120.0;
  v *= min(1.0, 0.035 * far / max(length(v), 1e-5)); // half the way in 1/60 s, and no more than a small share of the picture
  float seed = aL.y; vec3 fly = aV.xyz * flip; v += cloud * vec2(dot(fly, e1), dot(fly, e2)) * 0.9 * aW.x / max(length(aV.xyz), 1.0); // large droplets run ahead, fine ones stay behind
  float round = film > 0.5 ? 0.006 : mist > 0.5 ? aW.x : cloud > 0.5 ? 1.2 * aW.x + 0.01 : r * mix(2.8, 3.2, aV.w) + 0.015; round = max(round, 1.4 / px); if (uPass > 2.5) round += 0.15; else if (uPass > 1.5) { round += 0.12 + 0.12 * over; v *= 0.3; }   // the drops of a cloud lie apart: its shadow is a soft patch, no streak
  // beside a solid a cloud is flat: it ends at the wall and is as thick again as it is far from it
  vec4 wall = wallOf(aC); vec3 lean = vec3(0.0); vec2 n2 = vec2(0.0); wall.xyz *= flip;
  if (aC.w > 0.0 && film < 0.5 && (uPass < 1.5 || uPass > 2.5) && wall.w < round) {
    float small = smoothstep(0.5, 1.2, aC.w / round), h = mix(round, 0.5 * (round + wall.w), small); lean = wall.xyz * ((h - wall.w) * small); vec2 n = vec2(dot(wall.xyz, e1), dot(wall.xyz, e2));
    n2 = n * sqrt(max(round * round - h * h, 0.0)); v -= n * dot(v, n) * small;
  }
  float w = 4.4, xx = w * (a.x * a.x + b.x * b.x) + v.x * v.x * (1.0 - film) + round * round - n2.x * n2.x, yy = w * (a.y * a.y + b.y * b.y) + v.y * v.y * (1.0 - film) + round * round - n2.y * n2.y, xy = w * (a.x * a.y + b.x * b.y) + v.x * v.y * (1.0 - film) - n2.x * n2.y;
  float mid = 0.5 * (xx + yy), dif = 0.5 * (xx - yy), root = sqrt(dif * dif + xy * xy), l1 = mid + root, l2 = max(mid - root, 1e-8);
  vec2 x = root > 1e-7 * mid ? (abs(dif + root) > abs(xy) ? normalize(vec2(dif + root, xy)) : normalize(vec2(xy, root - dif))) : vec2(1.0, 0.0), y = vec2(-x.y, x.x); float len = sqrt(l1), wide = sqrt(l2);
  vec2 q = x * (c.x * len) + y * (c.y * wide); at += lean; float volume = 4.18879 * r * r * r, thick = body * volume * 0.95493 / (len * wide); // (1 - s^2)^2 over the ellipse is pi / 3
  if (cloud > 0.5) thick *= 0.0018 / clamp(aW.y, 0.0004, 0.006); // droplets hide by their cross-section, 0.75 / radius per m of water; the field counts 420 / m
  thick *= mix(1.0, 0.3, cloud * smoothstep(0.08, 0.32, aW.x)); // far apart they are seen one by one: mote.vert
  if (mist > 0.5) thick = body * 0.0022 * smoothstep(0.0, 0.12, aL.z) * (1.0 - smoothstep(0.3, 1.1, aL.z)) / (wide * len);
  vM = c * vec2(len * 0.6, wide) + seed * vec2(2.9, 1.3); // metres of the piece itself, a little drawn together along its flight
  vP = at + B * film + e1 * q.x + e2 * q.y; gl_Position = uMat * vec4(vP, 1.0);
  if (film > 0.5) { // where this dot is in its sheet: along the edge that threw it, and back in time
    vec2 k = vec2(yy * q.x - xy * q.y, xx * q.y - xy * q.x) * (w / max(xx * yy - xy * xy, 1e-12));
    vS = vec2(aW.w + dot(a, k) * length(aW.xyz), aB.w - abs(aV.w) * (1.0 + dot(b, k)));
    if (aC.w > 0.0 && uPass < 0.5) { vec3 o = W * dot(a, k) + B * (1.0 + dot(b, k)); float up = dot(o, wall.xyz); vG = max(wall.w + up, length(o - wall.xyz * up) - aC.w); }   // how far this dot is from the wall
  } else vS = vec2(c.x * len * (cloud > 0.5 ? 0.45 : 1.0), c.y * wide) + seed * vec2(7.31, 3.17);
  if (uPass > 1.5) thick = min(thick, uPass > 2.5 ? 0.0006 : 0.0025);   // a cluster of clouds makes no white ball in the mirror
  if (film > 0.5 && aC.w > 0.0 && abs(wall.y) < 0.6) thick *= mix(0.04, 1.0, smoothstep(0.03, 0.15, wall.w));   // clear water running down a wall is hardly seen
  float own = min(length(aV.xyz), length(aV.xyz - uVel));   // m/s against the ground or against what the camera goes along with
  fA = vec4(thick, cloud > 0.5 ? clamp(1.6 * aL.x + smoothstep(2.8, 4.5, own), 0.0, 1.0) : aL.x, mist, film > 0.5 ? max(smoothstep(3.0, 4.5, own), step(0.0, aV.y)) - 1.0 : cloud); /* w of a sheet: below 0 it is slow; of a cloud: how white; slow water without bubbles is large clear drops */ fB = vec4(seed, film * (1.0 + step(aV.y, -0.3)) * (1.0 - pours) + pours * (3.0 + min(aL.z, 0.9)), /* 2: a sheet that falls, from 3: a curtain out of a gap and its age in s */ film > 0.5 ? torn : cloud * max(smoothstep(0.08, 0.30, aW.x), smoothstep(0.12, 0.35, aL.z)), wide * px); // of a cloud: how far it has come apart
}
