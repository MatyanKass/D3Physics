// The field of the drops and sheets as one body of water. Thickness adds up where they overlap and fades to nothing at the rim,
// so thin water lets everything through and has no outline. The front bulges by half the thickness, but only where it is thick;
// the way through it colours, air in it whitens. After van der Laan, Green & Sainz 2009 (Screen Space Fluid Rendering with
// Curvature Flow), but the smooth thickness stands for the smoothed depth: no blur passes.
#include "common.glsl"
#include "light.glsl"
in vec2 uv; out vec4 o; uniform sampler2D uField, uBehind; uniform vec3 uF, uS, uU; uniform float uPx, uGain; uniform int uQ;
void main(){
  vec4 f = texture(uField, uv); f.rg /= uGain; if (f.r < 0.00015 && f.b < 0.004) discard;
  vec2 e = 1.0 / vec2(textureSize(uField, 0)); vec2 q = uv * 2.0 - 1.0; vec3 d = normalize(uF + q.x * uS + q.y * uU);
  float haze = 1.0 - exp(-f.b); vec3 c = vec3(0.0); float cover = 0.0;
  if (f.r > 0.00015) {
    float far = 1.0 / max(f.a, 1e-3), m = far / uPx; // metres between two dots of the field
    vec2 g = vec2(texture(uField, uv + vec2(e.x, 0.0)).r - texture(uField, uv - vec2(e.x, 0.0)).r, texture(uField, uv + vec2(0.0, e.y)).r - texture(uField, uv - vec2(0.0, e.y)).r) / (2.0 * m * uGain);
    float deep = smoothstep(0.002, 0.025, f.r); g *= mix(0.25, 1.0, deep) / (1.0 + 1.2 * length(g)); cover = 1.0 - exp(-f.r * 420.0);
    vec3 n = normalize(uS / length(uS) * -g.x + uU / length(uU) * -g.y - uF); vec3 p = uEye + d * far;
    float sun = uQ > 0 ? shade(p, SUN) : 1.0, white = 1.0 - exp(-14.0 * f.r - 260.0 * f.g);
    // white water is lit from all sides and through itself: bright against the sun too
    float through = 0.35 * pow(max(dot(d, SUN), 0.0), 3.0); vec3 light = vec3(0.40,0.48,0.58) + vec3(1.55,1.38,1.12) * sun * (0.42 + 0.35 * max(dot(n, SUN), 0.0) + 0.2 * max(n.y, 0.0) + through);
    vec2 bent = clamp(uv - g * min(f.r, 0.012) * 2.5 / far, 0.002, 0.998);
    c = untone(texture(uBehind, bent).rgb) * exp(-vec3(0.95, 0.20, 0.17) * f.r * 7.0) + vec3(0.02, 0.10, 0.10) * light * (1.0 - exp(-f.r * 10.0));
    float s = 0.02 + 0.98 * pow(1.0 - clamp(-dot(d, n), 0.0, 1.0), 5.0); vec3 r = reflect(d, n); c = mix(c, sky(vec3(r.x, abs(r.y), r.z)), min(0.6, s) + 0.05);
    c = mix(c, vec3(0.86, 0.92, 0.93) * light * 0.80, white);
    c += vec3(1.6, 1.4, 1.1) * sun * 0.7 * (1.0 - white) * pow(max(dot(r, SUN), 0.0), 60.0);
  }
  vec3 h = vec3(0.80, 0.86, 0.88) * 1.25; float a = cover + haze * (1.0 - cover);
  o = vec4(tone(mix(h, c, cover / max(a, 1e-4) * (1.0 - 0.5 * haze))), a);
}
