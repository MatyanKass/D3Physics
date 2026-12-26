#include "common.glsl"
#include "light.glsl"
#include "water.glsl"
in vec3 vP; out vec4 o;
// The picture without the water and its depths (only with uQ > 0). uLens: (f + n) / (n - f) and 2 f n / (n - f) of the lens.
// uRise: the heights (y) of the view's axes: forwards, and to the right and the upper rim of the picture at a distance of 1.
uniform sampler2D uBehind; uniform highp sampler2D uDepth; uniform vec2 uLens; uniform vec3 uRise;
// What the picture shows at uv. x: m behind the water here, below 0 it stands before it; y: m below the water here
vec2 room(vec2 uv){
  float z = uLens.y / (textureLod(uDepth, uv, 0.0).r * 2.0 - 1.0 + uLens.x); vec2 q = uv * 2.0 - 1.0;
  return vec2(z - 1.0 / gl_FragCoord.w, vP.y - uEye.y - z * (uRise.x + q.x * uRise.y + q.y * uRise.z));
}
// 1: light bent at the water can come from there
float reached(vec2 r){ return smoothstep(0.0, 0.10, r.x) * smoothstep(-0.08, 0.0, r.y); }
void main(){
  vec2 q = (vP.xz - uGrid.xy) / uGrid.z; vec4 f = texture(uFill, q), m = texture(uWave, q), go = texture(uGo, q);
  float depth = vP.y - uGrid.w - f.g; if (depth < 0.0005) discard;
  float far = length(vP - uEye), edge = smoothstep(0.0, 0.03, depth), speed = m.a; vec3 d = (vP - uEye) / far;
  // ripples smaller than a cell: carried by the water, higher in fast water, and a light wind over all
  float amp = (0.035 + 0.16 * smoothstep(0.1, 1.6, speed)) * edge * exp(-0.025 * far); vec2 rip = vec2(0.0), wind = vec2(0.10, 0.045) * uTime;
  vec2 pa = vP.xz - go.xy + uPhase.xy, pb = vP.xz - go.zw + uPhase.xy * 1.7 + 0.9;
  rip = mix(texture(uRipple, (pb - wind) / 2.1).rg, texture(uRipple, (pa - wind) / 2.1).rg, uPhase.z) - 0.5;
  if (uQ > 0) rip += 0.7 * (texture(uRipple, (vP.zx * vec2(1.0, -1.0) + wind * 1.7) / 3.7).rg - 0.5) + 0.6 * (texture(uRipple, (pa + wind.yx) / 0.83).rg - 0.5);
  vec3 n = normalize(vec3(-m.x, 1.0, -m.y) + vec3(rip.x, 0.0, rip.y) * amp * 2.2);
  float sun = shade(vP, vec3(0.0, 1.0, 0.0));
  // the bed, bent by the slope, coloured by the way through the water
  vec2 uv = gl_FragCoord.xy / vec2(textureSize(uBehind, 0)); float down = max(0.35, -refract(d, vec3(0, 1, 0), 0.75).y), way = depth / down;
  vec3 plain = untone(textureLod(uBehind, uv, 0.0).rgb), bed = plain; float touch = 1.0, full = way, sunk = 0.0;
  if (uQ > 0) {
    // the straight view always ends behind the water; a bent one may hit what stands before or above it: then less bent
    float r0 = max(room(uv).x, 0.0), slant = far * gl_FragCoord.w; touch = smoothstep(0.0, 0.04, r0);
    vec2 bend = n.xz / (1.0 + 2.5 * length(n.xz)) * vec2(1.0, -1.0) * min(min(way, 1.5), 1.5 * r0) * mix(0.05, 0.14, smoothstep(0.1, 0.4, depth - room(uv).y)) * smoothstep(0.0, 0.08, min(uv, 1.0 - uv)), u1 = uv + bend, u2 = uv + 0.4 * bend;
    vec2 r1 = room(u1), r2 = room(u2); float k1 = reached(r1), k2 = reached(r2);
    if (k2 > 0.0) bed = mix(bed, untone(textureLod(uBehind, u2, 0.0).rgb), k2);
    if (k1 * k2 > 0.0) bed = mix(bed, untone(textureLod(uBehind, u1, 0.0).rgb), k1 * k2);
    way = min(way, mix(mix(r0, r2.x, k2), r1.x, k1 * k2) * slant); sunk = clamp(mix(mix(room(uv).y, r2.y, k2), r1.y, k1 * k2), 0.0, depth);
    vec2 there = (vP.xz + d.xz * way - uGrid.xy) / uGrid.z; sunk *= smoothstep(0.06, 0.25, vP.y - sunk - uGrid.w - texture(uFill, there).g); // the bed itself: 0
  }
  vec3 dye = vec3(0.95, 0.20, 0.17), through = exp(-dye * way * 1.25) * exp(-3.0 * sunk), /* a thing that stands in the water fades into it as a whole; the bed is painted with that */ lightIn = vec3(0.34,0.42,0.54) + vec3(1.55,1.38,1.12) * SUN.y * sun;
  vec3 c = bed * through + vec3(0.012, 0.085, 0.095) * (1.0 - through) * lightIn;
  // a crest with the sun behind it glows green
  c += vec3(0.02, 0.22, 0.14) * smoothstep(0.08, 0.35, depth) * smoothstep(1.6, 0.8, length(m.xy)) * smoothstep(0.02, 0.22, vP.y - uGrid.w) * pow(max(dot(normalize(d.xz + 1e-5), normalize(SUN.xz)), 0.0), 3.0) * sun * (0.6 + 0.4 * smoothstep(0.02, 0.25, length(m.xy)));   // not 0 on the crest, where the slope is
  // milk: bubbles of 1.5 mm scatter; 150 / m of what they scatter does not go on forwards
  float wisp = mix(texture(uRipple, pb / 1.7).b, texture(uRipple, pa / 1.7).b, uPhase.z), cloud = f.b * 150.0 / down * way / max(full, 1e-3); cloud *= smoothstep(0.0, 1.0, 0.35 * cloud + 2.6 * (wisp - 0.5) + 0.45 + 0.5 * (texture(uTile, pa / 5.1).a - 0.5)) * 1.3; float milk = cloud / (1.0 + cloud);
  c = mix(c, vec3(0.86, 0.95, 0.93) * lightIn * 0.62 * exp(-dye * min(depth, 0.5) * 0.9), milk * edge);
  // foam
  vec2 w = foamAt(vP.xz, go, f.a, far); vec3 nf = normalize(n + vec3(rip.x, 0.0, rip.y) * 0.5); c = mix(c, foamLight(vP, nf, w.y), w.x);
  // the sky over it all: at a flat angle it wins over the foam, too
  float s = 0.02 + 0.98 * pow(1.0 - clamp(-dot(d, n), 0.0, 1.0), 5.0); vec3 r = reflect(d, n); r.y = abs(r.y);
  c = mix(c, sky(r), s * edge * (1.0 - 0.65 * w.x));
  float gloss = mix(900.0, 90.0, smoothstep(2.0, 45.0, far)); c += vec3(1.6, 1.4, 1.1) * min(1.0, 0.12 + 5.0 * s) * sun * edge * (1.0 - w.x) * (gloss / 260.0) * pow(max(dot(r, SUN), 0.0), gloss);
  o = vec4(tone(mix(plain, c, touch)), 1.0);   // no hard line where it meets things
}
