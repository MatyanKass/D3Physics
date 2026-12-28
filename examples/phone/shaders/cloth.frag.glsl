#include "common.glsl"
#include "light.glsl"
in vec3 vP, vN, vU, vV, vM; in vec2 vS, vWear, vCell; flat in vec2 vCut; out vec4 o;
uniform vec2 uSize, uKind; uniform float uFine;   // m; what it is: 0 flag, 1 banner, 2 tarpaulin, 3 canvas, and its colour; 0: the cheapest look
// Folds finer than the grid: cloth that is shorter than it was made along d has to go somewhere. For a wave the slope
// follows from the length that is missing: c = 1 - slope^2 / 4.
vec2 fold(vec2 d, float period, float seed){
  float c = sqrt(max(d.x * d.x * vM.x + d.y * d.y * vM.y + 2.0 * d.x * d.y * vM.z, 0.0)), slope = min(2.0 * sqrt(max(1.0 - c - 0.004, 0.0)), 0.7);
  float x = dot(vS, d) / period + 1.6 * noise(vS * 2.3 / period * vec2(0.25) + seed), far = fwidth(x);
  float runs = smoothstep(0.25, 0.75, noise(vec2(dot(vS, d), dot(vS, vec2(-d.y, d.x)) * 0.35) / period * 0.7 + seed * 3.0));   // none goes all the way across
  return d * (slope * runs * (1.0 - smoothstep(0.2, 0.55, far)) * cos(6.2832 * x));
}
float ring(vec2 p, float r, float w){ return abs(length(p) - r) - w; }
float bar(vec2 p, vec2 b){ vec2 q = abs(p) - b; return length(max(q, 0.0)) + min(max(q.x, q.y), 0.0); }
float letterD(vec2 p){ float a = p.x > 0.0 ? ring(p, 0.40, 0.10) : min(bar(p - vec2(0.0, 0.40), vec2(0.06, 0.10)), bar(p + vec2(0.0, 0.40), vec2(0.06, 0.10))); return min(a, bar(p + vec2(0.13, 0.0), vec2(0.10, 0.5))); }
float letter3(vec2 p){ vec2 q = vec2(p.x, abs(p.y) - 0.225); float a = ring(q, 0.225, 0.10); return p.x < 0.0 && abs(p.y) < 0.33 ? max(a, 0.33 - abs(p.y)) : a; }
float mark(vec2 p){ return min(letterD(p + vec2(0.42, 0.0)), letter3(p - vec2(0.36, 0.0))); }   // "D3", 1 high
void main(){
  vec2 toRim = min(vS, uSize - vS); float rim = min(toRim.x, toRim.y);
  vec2 px = fwidth(vS) + 1e-6; float pixel = max(px.x, px.y);
  float char_ = vWear.y, wet = vWear.x;
  if (vCut.x + vCut.y > 0.5) {   // a tear: the threads that ran across it hang out of both sides, each as long as it broke
    vec2 left = 0.5 - abs(vCell - 0.5), cell = left;   // 0 at the points that hold, 0.5 where it parted
    for (int k = 0; k < 2; k++) if (vCut[k] > 0.5) {
      float n = k == 0 ? vS.y : vS.x, id = floor(n / 0.004), across = abs(fract(n / 0.004) - 0.5) * 2.0;
      float long_ = 0.26 + 0.10 * noise(vec2(n * 31.0, float(k) * 7.0 + 3.0)), hang = long_ + 0.15 * hash(vec2(id, 5.0 + float(k)));
      if (left[k] > hang || (left[k] > long_ && across > 0.62)) discard;
    }
  }
  if (char_ > 0.5 && char_ + 0.25 * (noise(vS * 34.0) - 0.5) + 0.12 * (noise(vS * 120.0) - 0.5) > 0.86) discard;   // burnt away
  vec3 n = normalize(vN), face = n; float side = gl_FrontFacing ? 1.0 : -1.0;
  vec2 s = vec2(0.0); float weave = 1.0, gloss = 0.12, thin = 0.30, mirror = 0.04;
  vec3 c; float k = uKind.x, soft = 1.2 * pixel;
  vec2 mid = vS - 0.5 * uSize;
  bool hem = false; float eye = 1.0;
  if (k < 0.5) {   // a flag of nylon: a red field, a white band with the mark
    float y = mid.y / uSize.y, d = mark(vec2(mid.x + 0.05 * uSize.x, -mid.y) / 0.62) * 0.62;
    c = mix(vec3(0.55, 0.035, 0.03), vec3(0.80, 0.79, 0.75), smoothstep(0.31 * uSize.y + soft, 0.31 * uSize.y - soft, abs(mid.y)));
    c = mix(c, vec3(0.05, 0.07, 0.12), smoothstep(soft, -soft, d));
    thin = 0.42; gloss = 0.16; hem = true;
  } else if (k < 1.5) {   // a banner across the road
    float edge = min(vS.y, uSize.y - vS.y); vec2 q = floor(vS / 0.15);
    c = vec3(0.80, 0.79, 0.76);
    float x = mid.x + 0.45 * abs(mid.y), chev = abs(fract(abs(mid.x) / 0.9 + 0.5 * abs(mid.y) / 0.9) - 0.5) - 0.25;
    if (abs(mid.x) > 1.15) c = mix(c, vec3(0.62, 0.05, 0.03), smoothstep(soft, -soft, chev * 0.9));
    c = mix(c, vec3(0.05, 0.06, 0.09), smoothstep(soft, -soft, mark(vec2(mid.x, -mid.y) / 1.15) * 1.15));
    if (edge < 0.30) { vec2 f = abs(fract(vS / 0.15) - 0.5); float even = mod(q.x + q.y, 2.0), blur = clamp(pixel / 0.15, 0.0, 1.0); c = mix(mix(vec3(0.045), vec3(0.80, 0.79, 0.76), even), vec3(0.42), smoothstep(0.35, 1.0, blur)); }
    thin = 0.16; gloss = 0.30; hem = true;
  } else if (k < 2.5) {   // a tarpaulin of woven plastic
    c = uKind.y < 0.5 ? vec3(0.030, 0.105, 0.30) : uKind.y < 1.5 ? vec3(0.055, 0.115, 0.055) : vec3(0.36, 0.13, 0.03);
    if (side < 0.0) c = mix(c, vec3(0.30, 0.32, 0.34), 0.5);
    thin = 0.10; gloss = 0.55; mirror = 0.05; hem = true;
  } else {   // canvas in stripes
    float t = abs(fract(vS.x / 0.5) - 0.5) - 0.25;
    c = mix(vec3(0.78, 0.74, 0.64), vec3(0.09, 0.24, 0.17), smoothstep(soft, -soft, t * 0.5)); thin = 0.22; gloss = 0.03; hem = true;
  }
  if (uFine > 0.5) {
    float per = k < 0.5 ? 0.085 : k < 1.5 ? 0.12 : k < 2.5 ? 0.10 : 0.11;
    s = fold(vec2(1.0, 0.0), per, 1.0) + fold(vec2(0.0, 1.0), per * 1.1, 4.0) + fold(vec2(0.7071, 0.7071), per * 0.9, 7.0) + fold(vec2(-0.7071, 0.7071), per * 0.95, 9.0);
    // the weave: threads over and under each other, gone before they are finer than a dot of the picture
    float size = k < 0.5 ? 0.0016 : k < 1.5 ? 0.0024 : k < 2.5 ? 0.0032 : 0.0022, seen = 1.0 - smoothstep(0.18, 0.5, pixel / size);
    if (seen > 0.0) {
      vec2 t = vS / size, f = abs(fract(t) - 0.5) * 2.0; float over = mod(floor(t.x) + floor(t.y), 2.0);
      float h = over > 0.5 ? 1.0 - f.x * f.x : 1.0 - f.y * f.y;
      weave = mix(1.0, 0.62 + 0.5 * h, seen); s += seen * 0.30 * (over > 0.5 ? vec2((fract(t.x) - 0.5) * 2.0, 0.0) : vec2(0.0, (fract(t.y) - 0.5) * 2.0));
      c *= 1.0 + 0.10 * seen * (hash(floor(over > 0.5 ? vec2(t.x, 3.0) : vec2(t.y, 8.0))) - 0.5);
    }
    if (k < 0.5) { vec2 g = abs(fract(vS / 0.0085) - 0.5); float line = smoothstep(0.40, 0.47, max(g.x, g.y)) * (1.0 - smoothstep(0.15, 0.5, pixel / 0.0085)); c *= 1.0 - 0.05 * line; thin *= 1.0 - 0.2 * line; }   // ripstop
    if (hem) {   // turned over twice and sewn, with eyelets
      float w = k < 0.5 ? 0.028 : 0.045, inside = smoothstep(w - soft, w + soft, rim);
      thin *= mix(0.35, 1.0, inside); c *= mix(0.90, 1.0, inside);
      vec2 away = toRim.x < toRim.y ? vec2(vS.x * 2.0 < uSize.x ? -1.0 : 1.0, 0.0) : vec2(0.0, vS.y * 2.0 < uSize.y ? -1.0 : 1.0);
      s += away * 0.6 * exp(-pow((rim - w) / max(0.004, pixel), 2.0)) * (1.0 - smoothstep(0.004, 0.02, pixel));
      float along = toRim.x < toRim.y ? vS.y : vS.x, stitch = smoothstep(0.0012 + pixel, 0.0012, abs(rim - w + 0.007)) * step(0.35, fract(along / 0.006));
      c = mix(c, vec3(0.75), 0.55 * stitch * (1.0 - smoothstep(0.001, 0.003, pixel)));
    }
  }
  if (hem && k > 0.5 && k < 2.5 && rim < 0.06) {   // brass eyelets
    float gap = k < 1.5 ? 0.5 : 0.5; vec2 m = uSize / max(floor(uSize / gap + 0.5), 1.0), q = toRim.x < toRim.y ? vec2(toRim.x - 0.022, (fract(vS.y / m.y + 0.5) - 0.5) * m.y) : vec2((fract(vS.x / m.x + 0.5) - 0.5) * m.x, toRim.y - 0.022);
    float r = length(q); if (r < 0.007 && pixel < 0.006) discard;
    float brass = smoothstep(0.0145 + soft, 0.0145, r); c = mix(c, vec3(0.42, 0.32, 0.14), brass); gloss = mix(gloss, 0.9, brass); thin *= 1.0 - brass;
  }
  c *= weave;
  // wet: the water fills the gaps between the threads, less light comes back and more goes through
  c *= mix(1.0, 0.50, wet); gloss = mix(gloss, max(gloss, 0.45), wet); thin *= 1.0 + 0.5 * wet;
  if (char_ > 0.0) { float b = smoothstep(0.10, 0.75, char_ + 0.3 * (noise(vS * 40.0) - 0.5)); c = mix(c, vec3(0.018, 0.015, 0.013), b); thin *= 1.0 - b; gloss *= 1.0 - b; }
  // a height that falls along s turns the normal
  vec3 U = normalize(vU), V = normalize(vV);
  n = normalize(n - (U * s.x + V * s.y) * 0.9) * side; face *= side;
  if (dot(n, normalize(vP - uEye)) > 0.0) n = face;
  vec3 light = lit(c, vP, n, gloss, mirror);
  float through = max(-dot(n, SUN), 0.0);
  if (through > 0.0) {   // the sun on the other side: its light comes through, coloured twice
    float far = length(vP - uEye);
    light += c * sqrt(c) * vec3(1.55, 1.38, 1.12) * (1.8 * thin * through) * shade(vP, -n) * daylight() * exp(-far * uHaze);
  }
  o = vec4(tone(light), 1.0);
}
