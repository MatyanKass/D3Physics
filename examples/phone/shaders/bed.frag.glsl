#include "common.glsl"
#include "light.glsl"
#include "ground.glsl"
#include "water.glsl"
in vec3 vP, vN; in vec2 vR; out vec4 o;
void main(){
  vec2 q = (vP.xz - uGrid.xy) / uGrid.z; vec4 f = texture(uFill, q); float far = length(vP - uEye), detail = exp(-far * 0.03), wet = 0.0, depth = f.r - f.g;
  for (int k = 0; k < 4; ++k) wet += 0.25 * texture(uLook, q + (vec2(k & 1, k >> 1) - 0.5) * 0.011 + 0.004 * (vec2(noise(vP.xz * 3.0), noise(vP.zx * 3.0)) - 0.5)).b;
  vec3 n = normalize(vN), c = groundColor(vP, vR, detail);
  float under = smoothstep(0.0, 0.012, depth), damp = smoothstep(0.05, 0.75, wet + 0.25 * (noise(vP.xz * 5.0) - 0.5)), torn = texture(uRipple, vP.xz / vec2(2.7, 5.3)).b, film = smoothstep(0.0, 0.05, wet - 0.62 - 0.75 * torn) * (1.0 - under);
  c *= mix(vec3(1.0), vec3(0.42, 0.40, 0.40), max(damp, under));
  n = normalize(n + (1.0 - film) * (1.0 - under) * detail * 0.10 * vec3(noise(vP.xz * 23.0) - 0.5, 0.0, noise(vP.zx * 23.0 + 7.0) - 0.5));
  vec3 r = lit(c, vP, n, mix(0.04, mix(0.35, 1.0, film), damp) * (1.0 - under), 0.02 + 0.10 * film);
  if (depth > 0.02 && uQ > 0) { // a net of light: the curved surface above gathers and spreads the sun
    vec2 s = q + SUN.xz / (SUN.y * uGrid.z) * depth * 0.7; float e = 0.6 * depth / uGrid.z + 1.0 / 256.0; vec4 go = texture(uGo, s);
    vec2 a = vec2(texture(uWave, s + vec2(e, 0.0)).x - texture(uWave, s - vec2(e, 0.0)).x, texture(uWave, s + vec2(0.0, e)).y - texture(uWave, s - vec2(0.0, e)).y);
    float net = (a.x + a.y) / (2.0 * e * uGrid.z) * depth * 0.25; vec2 p = vP.xz - go.xy;
    vec2 k = texture(uRipple, p / 1.9 + vec2(uTime * 0.03, 0.0)).ba - texture(uRipple, p.yx / 1.9 - vec2(0.0, uTime * 0.035)).ba; float line = 1.0 - smoothstep(0.0, 0.16, abs(k.x));
    float sun = shade(vP, n); r += c * daylight() * vec3(1.35,1.38,1.20) * SUN.y * (1.0 - sun) * 0.6 * (1.0 - exp(-1.6 * depth));   // light scattered in the water fills the shadow
    r += c * daylight() * vec3(1.55,1.38,1.12) * sun * (clamp(1.0 / max(0.35, 1.0 + net) - 1.0, -0.5, 1.5) + (line - 0.35) * 0.55 * smoothstep(0.02, 0.35, depth) * exp(-depth * 0.8));
  }
  if (under < 1.0) { vec2 w = foamAt(vP.xz, texture(uGo, q), f.a, far); r = mix(r, foamLight(vP, normalize(vec3(0.0, 1.0, 0.0)), w.y), w.x * (1.0 - under) * 0.9); }
  o = vec4(tone(r), 0.0);   // 0: ground of the pond, all else 1. The water asks for it in the copy of the picture
}
