#include "common.glsl"
#include "light.glsl"
in vec3 vP, vN, vL; in float vEx; flat in vec4 fRot; flat in vec3 fPos, fScale; flat in vec2 fLook; out vec4 o;
void main(){
  vec3 n = normalize(vN) * (gl_FrontFacing ? 1.0 : -1.0), c = vec3(0.5); float gloss = 0.15, mirror = 0.04; float k = fLook.x, s = fLook.y;
  vec3 ln = abs(unturn(fRot, n));
  vec2 uv = ln.x > ln.y && ln.x > ln.z ? vL.zy : ln.y > ln.z ? vL.xz : vL.xy;
  vec3 ember = vec3(0.0);
  if (k < 3.5) { // crate
    float burnt = fract(k) * 2.04, glow = floor(s) / 15.0; s = fract(s);   // charred 0..1, embers 0..1
    float plank = floor((uv.y + 8.0) / 0.2), gap = smoothstep(0.0, 0.012, abs(fract((uv.y + 8.0) / 0.2) - 0.5) * 0.2 - 0.0) ;
    float seam = smoothstep(0.475, 0.5, abs(fract((uv.y + 8.0) / 0.2) - 0.5));
    c = mix(vec3(0.55,0.36,0.19), vec3(0.68,0.48,0.27), hash(vec2(plank, floor(s * 63.0)))) * (0.85 + 0.25 * noise(uv * vec2(4.0, 45.0) + s * 40.0));
    vec2 b = fScale.x > 0.3 ? abs(uv) : vec2(0.0); if (max(b.x, b.y) > 0.31) c *= 0.8; c *= 1.0 - 0.6 * seam; gloss = 0.05;
    if (burnt > 0.0) {   // char from the edges and the top inwards, cracked across the grain; embers in the cracks
      vec3 e = abs(vL) / fScale; float edge = max(min(max(e.x, e.y), max(e.y, e.z)), min(e.x, e.z)), up = vL.y / fScale.y * 0.25 * abs(unturn(fRot, vec3(0.0, 1.0, 0.0)).y);
      float big = noise(uv * 5.0 + s * 31.0), charred = smoothstep(0.0, 0.25, burnt * 1.7 - (1.0 - edge) * 0.9 - big * 0.6 + up);
      // Charred wood shrinks and splits into small blocks: long cracks along the grain, short ones across it from one to the
      // next. The grain runs along the planks. Each block is a little cushion; seen from far off they melt into one black.
      vec2 g = uv + 0.016 * vec2(noise(uv * 13.0 + s * 9.0) - 0.5, noise(uv * vec2(6.0, 11.0) + 5.0) - 0.5) + 0.010 * vec2(noise(uv * 41.0) - 0.5, noise(uv * 37.0 + 5.0) - 0.5);
      g.y += 0.022 * sin(g.y * 71.0 + 2.0);   // rows of unlike height
      float row = floor(g.y / 0.042), h0 = hash(vec2(row, floor(s * 63.0) + 3.0)), wide = 0.050 + 0.045 * h0, col = floor(g.x / wide + h0 * 9.0);
      vec2 in_ = vec2(fract(g.x / wide + h0 * 9.0) * wide, fract(g.y / 0.042) * 0.042), size = vec2(wide, 0.042), far_ = min(in_, size - in_);
      float own = hash(vec2(col, row + 17.0)), blur = max(length(fwidth(uv)), 1e-4), split = 0.0016 + 0.0034 * noise(uv * 21.0 + 3.0), d = min(far_.x, far_.y * 1.25);
      float crack = (1.0 - smoothstep(split - blur, split + blur + 0.0015, d)) * clamp(0.010 / blur, 0.0, 1.0);
      float black = smoothstep(0.35, 0.9, charred);
      vec3 coal = vec3(0.026, 0.025, 0.025) * (0.55 + 0.9 * own) * (0.75 + 0.5 * noise(uv * vec2(30.0, 160.0)));
      coal += vec3(0.020) * smoothstep(0.004, 0.016, d);                        // the cushion catches more of the sky than its rim
      c = mix(c, vec3(0.20, 0.105, 0.045) * (0.7 + 0.6 * noise(uv * vec2(8.0, 60.0))), smoothstep(0.0, 0.35, charred + burnt * 0.25));   // scorched brown first
      c = mix(c, coal * (1.0 - 0.85 * crack), black);
      // ash: a thin pale film that is left on rims and edges, where the coal burns away first
      float rim = smoothstep(0.90, 0.99, edge) * 0.8 + 0.45 * smoothstep(0.55, 0.85, noise(uv * 5.0 + s * 23.0) + 0.25 * own - 0.1), film = smoothstep(0.35, 0.8, noise(uv * 9.0 + s * 23.0) * 0.6 + noise(uv * 60.0) * 0.45);
      c = mix(c, vec3(0.42, 0.41, 0.39), black * smoothstep(0.55, 1.0, burnt) * clamp(rim * film, 0.0, 0.5));
      gloss = mix(gloss, 0.16, black);
      // embers: bright in the cracks, a dull red in whole blocks, only where it is hot
      float hot = glow * black * smoothstep(0.42, 0.95, 0.55 * noise(uv * 3.1 + s * 17.0) + 0.35 * noise(uv * 9.0) + 0.25 * smoothstep(0.80, 1.0, edge));
      ember = hot * (crack * vec3(3.0, 0.55, 0.05) * smoothstep(0.25, 0.9, noise(uv * 17.0 + 3.0)) * 1.4 + (0.03 + 0.30 * own * own * own) * vec3(1.6, 0.17, 0.012));
    }
  } else if (k < 4.5) { c = mix(vec3(0.52,0.20,0.12), vec3(0.68,0.32,0.20), s) * (0.8 + 0.35 * noise(uv * 40.0 + s * 90.0)); gloss = 0.03; }
  else if (k < 6.5) { c = mix(vec3(0.16,0.33,0.40), vec3(0.62,0.58,0.45), step(0.5, s)); c *= 0.9 + 0.15 * noise(uv * 12.0); gloss = 0.5; mirror = 0.12; }
  else if (k < 7.5) { c = vec3(0.56,0.55,0.52) * (0.8 + 0.3 * noise(uv * 9.0 + s * 9.0)); gloss = 0.03; }
  else if (k < 8.5) { float y = vL.y; c = abs(y - 0.08) < 0.07 ? vec3(0.9) : vec3(0.93,0.32,0.06); gloss = 0.2; }
  else if (k < 9.5) { c = mix(vec3(0.88,0.66,0.20), vec3(0.20,0.20,0.21), step(0.82, abs(sin(vL.y * 26.0)))); gloss = 0.2; }
  else if (k < 10.5) { c = mix(vec3(0.75,0.12,0.10), vec3(0.92,0.90,0.84), step(0.5, fract(atan(vL.x, vL.z) * 0.955 + 0.5))); gloss = 0.6; }
  else if (k > 11.5 && k < 12.5) { vec3 q = vL + s * 9.0; float g = (noise(q.xy * 7.0) + noise(q.yz * 7.0) + noise(q.zx * 7.0)) / 3.0, h = (noise(q.xy * 29.0) + noise(q.yz * 31.0) + noise(q.zx * 27.0)) / 3.0; g = clamp((g - 0.5) * 1.9 + 0.5, 0.0, 1.0); h = clamp((h - 0.5) * 1.8 + 0.5, 0.0, 1.0); c = mix(vec3(0.30,0.25,0.21), vec3(0.52,0.45,0.38), g) * (0.65 + 0.6 * h); float wet = smoothstep(0.10, 0.0, vP.y + 0.3 - 0.12 * g) * step(abs(vP.x - 34.0), 16.0) * step(abs(vP.z + 38.0), 16.0); c *= mix(1.0, 0.45, wet); gloss = mix(0.05, 0.5, wet); vec3 m = normalize(vL * vec3(0.64, 1.8, 1.0)); n = normalize(mix(n, turn(fRot, m), 0.93) + 0.45 * vec3(noise(q.yz * 6.0) + noise(q.xy * 21.0 + 3.0) - 1.0, noise(q.zx * 7.0 + 5.0) + noise(q.yz * 23.0) - 1.0, noise(q.xy * 6.5 + 9.0) + noise(q.zx * 19.0) - 1.0)); }
  else if (k < 11.5) { c = vEx > 0.5 ? vec3(0.88,0.86,0.80) : vec3(0.62,0.09,0.07); gloss = 0.05; }
  else if (k < 20.5) { // paint
    vec3 p0 = vec3(0.80,0.20,0.06), p1 = vec3(0.10,0.24,0.55), p2 = vec3(0.12,0.40,0.24), p3 = vec3(0.72,0.55,0.12), p4 = vec3(0.55,0.57,0.58), p5 = vec3(0.30,0.33,0.20), p6 = vec3(0.12,0.12,0.13);
    c = s < 0.5 ? p0 : s < 1.5 ? p1 : s < 2.5 ? p2 : s < 3.5 ? p3 : s < 4.5 ? p4 : s < 5.5 ? p5 : p6;
    vec3 u = vL / fScale; if (abs(u.x) < 0.22 && s < 2.5) c = vec3(0.90,0.88,0.82);
    if (u.y < -0.45) c = vec3(0.06); gloss = 1.0; mirror = 0.06;
    if (abs(u.z) > 0.93 && abs(u.x) > 0.5 && abs(u.x) < 0.85 && abs(u.y - 0.15) < 0.3) { c = u.z > 0.0 ? vec3(1.8,1.7,1.4) : vec3(1.3,0.10,0.05); gloss = 0.2; }
  } else if (k < 21.5) { c = vec3(0.03,0.04,0.05); gloss = 1.0; mirror = 0.10; vec3 u = vL / fScale; if (u.y > 0.8 && s != 4.0) { c = vec3(0.12); } }
  else { float r = length(vL.yz) / fScale.y; c = r < 0.62 ? vec3(0.62) * (0.45 + 0.55 * step(0.0, sin(atan(vL.y, vL.z) * 5.0))) : vec3(0.05); gloss = r < 0.62 ? 0.6 : 0.03; }
  if (vEx > 0.5 && (k < 10.6 || k > 11.5)) c = mix(c, vec3(dot(c, vec3(0.33))), 0.3) * 1.15;
  o = vec4(tone(lit(c, vP, n, gloss, mirror) + ember), 1.0);
}
