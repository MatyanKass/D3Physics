// The field of the drops as one body of water. Thickness adds up where they overlap, so the edge of the body is where it falls
// below a millimetre or so: sharp, though the field is coarse. The front bulges by half the thickness, which gives the slope;
// the way through it colours, air in it whitens. After van der Laan, Green & Sainz 2009 (Screen Space Fluid Rendering with
// Curvature Flow), but the smooth thickness stands for the smoothed depth: no blur passes.
#include "common.glsl"
#include "light.glsl"
in vec2 uv; out vec4 o; uniform sampler2D uField, uBehind; uniform vec3 uF, uS, uU; uniform float uPx; uniform int uQ;
void main(){
  vec4 f = texture(uField, uv); if (f.r < 0.0004 && f.b < 0.004) discard;
  vec2 e = 1.0 / vec2(textureSize(uField, 0)); vec2 q = uv * 2.0 - 1.0; vec3 d = normalize(uF + q.x * uS + q.y * uU);
  float haze = 1.0 - exp(-f.b); vec3 c = vec3(0.0); float cover = 0.0;
  if (f.r > 0.0004) {
    float far = 1.0 / max(f.a, 1e-3), m = far / uPx; // metres between two dots of the field
    vec2 g = vec2(texture(uField, uv + vec2(e.x, 0.0)).r - texture(uField, uv - vec2(e.x, 0.0)).r, texture(uField, uv + vec2(0.0, e.y)).r - texture(uField, uv - vec2(0.0, e.y)).r) / (2.0 * m);
    cover = smoothstep(0.0006, 0.0022, f.r);
    vec3 n = normalize(uS / length(uS) * -g.x * 1.1 + uU / length(uU) * -g.y * 1.1 - uF); vec3 p = uEye + d * far;
    float sun = uQ > 0 ? shade(p, SUN) : 1.0, white = 1.0 - exp(-3.0 * f.r - 70.0 * f.g);
    vec3 light = vec3(0.34,0.42,0.54) + vec3(1.55,1.38,1.12) * sun * (0.35 + 0.65 * max(dot(n, SUN), 0.0));
    vec2 bent = clamp(uv - g * min(f.r * 6.0, 0.05) / far * 2.0, 0.002, 0.998);
    c = untone(texture(uBehind, bent).rgb) * exp(-vec3(0.95, 0.20, 0.17) * f.r * 9.0) + vec3(0.02, 0.10, 0.10) * light * (1.0 - exp(-f.r * 12.0));
    c = mix(c, vec3(0.80, 0.88, 0.88) * light * 0.75, white);
    float s = 0.02 + 0.98 * pow(1.0 - clamp(-dot(d, n), 0.0, 1.0), 5.0); vec3 r = reflect(d, n); c = mix(c, sky(vec3(r.x, abs(r.y), r.z)), s * (1.0 - 0.6 * white));
    c += vec3(1.6, 1.4, 1.1) * sun * (0.25 + 1.6 * (1.0 - white)) * pow(max(dot(r, SUN), 0.0), 60.0);
  }
  vec3 h = vec3(0.80, 0.86, 0.88) * 1.25; float a = cover + haze * (1.0 - cover);
  o = vec4(tone(mix(h, c, cover / max(a, 1e-4) * (1.0 - 0.5 * haze))), a);
}
