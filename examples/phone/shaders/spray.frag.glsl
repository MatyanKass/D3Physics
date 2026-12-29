// The field of the spray as light sees it. Droplets scatter: bright towards the sun, grey-blue where the sun has to come
// through much water first, which is asked of the field itself on the way to the sun and upwards. Clear water bends and colours
// what is behind it and shines. After an idea of van der Laan, Green & Sainz 2009 (Screen Space Fluid Rendering with Curvature
// Flow), but the thickness stands for the smoothed depth: no blur passes.
#include "common.glsl"
#include "light.glsl"
in vec2 uv; out vec4 o; uniform sampler2D uField, uBehind; uniform vec3 uF, uS, uU; uniform float uPx, uGain; uniform int uQ; uniform highp vec2 uLens; // near, far
void main(){
  vec4 f = texture(uField, uv); f.rg /= uGain; f.r *= smoothstep(0.0001, 0.0012, f.r); /* a hard edge, as Ihmsen et al. 2012 found better than a soft one: what is thinner are the single drops */ float whole = f.r + f.g; if (whole < 0.0001 && abs(f.b) < 0.004) discard;
  vec2 e = 1.0 / vec2(textureSize(uField, 0)), q = uv * 2.0 - 1.0; vec3 d = normalize(uF + q.x * uS + q.y * uU), c = vec3(0.0); float cover = 0.0, mu = max(dot(d, SUN), 0.0);
  float ahead = 0.10 + 1.5 * mu * mu * mu * mu; // droplets throw the light forwards
  if (whole > 0.0001) {
    float far = 1.0 / max(f.a, 1e-3), m = far / uPx; // metres between two dots of the field
    vec3 p = uEye + d * far; float sun = uQ > 0 ? shade(p, SUN) : 1.0;
    // through how much water the sun and the sky come: the field on the way there, 1 m of the world is `toSun` of the picture
    vec2 toSun = vec2(dot(SUN, uS) / dot(uS, uS), dot(SUN, uU) / dot(uU, uU)) * 0.5 / far, toSky = vec2(0.0, uU.y / dot(uU, uU)) * 0.5 / far; float deep = 0.35 * f.r, roof = 0.3 * f.r;
    if (uQ > 0) { deep += 0.5 * texture(uField, uv + toSun * 0.18).r / uGain; roof += 0.6 * texture(uField, uv + toSky * 0.30).r / uGain; }
    if (uQ > 1) deep += 0.6 * texture(uField, uv + toSun * 0.45).r / uGain + 0.6 * texture(uField, uv + toSun * 0.95).r / uGain;
    float open = exp(-105.0 * deep), above = exp(-60.0 * roof), scatter = 1.0 - exp(-520.0 * f.r), thin = exp(-260.0 * f.r);
    vec3 day = daylight(), beam = vec3(1.55, 1.38, 1.12) * sun * day, white = vec3(0.44, 0.50, 0.56) * day * (0.55 + 0.45 * above) + beam * (open * (0.46 + ahead * (0.5 + 0.8 * thin)) + 0.10);
    if (uQ > 0) white *= clamp(1.0 + 0.45 * log2((f.r + 0.0008) / (texture(uField, uv + toSun * 0.05).r / uGain + 0.0008)), 0.62, 1.3);   // the side of a clump that turns to the sun
    white *= mix(vec3(0.72, 0.90, 0.92), vec3(0.96, 0.98, 0.98), 0.25 + 0.75 * open); // light that went a long way through it is greener
    // clear water
    vec2 g = vec2(texture(uField, uv + vec2(e.x, 0.0)).g - texture(uField, uv - vec2(e.x, 0.0)).g, texture(uField, uv + vec2(0.0, e.y)).g - texture(uField, uv - vec2(0.0, e.y)).g) / (2.0 * m * uGain);
    g *= 5.0 / (1.0 + 3.0 * length(g)); vec3 n = normalize(uS / length(uS) * -g.x + uU / length(uU) * -g.y - uF), r = reflect(d, n); vec2 bent = clamp(uv - g * 0.02 / max(far, 1.0), 0.002, 0.998);
    if (texture(uBehind, bent).a > f.a * 1.04 + 0.004) bent = uv; // what is nearer than the water cannot be seen through it
    float glass = 1.0 - exp(-700.0 * f.g), s = 0.02 + 0.98 * pow(1.0 - clamp(-dot(d, n), 0.0, 1.0), 5.0);
    vec3 clear = untone(texture(uBehind, bent).rgb) * exp(-vec3(1.2, 0.3, 0.27) * min(f.g * 5.0, 1.0)) + vec3(0.02, 0.09, 0.09) * (0.5 * day + beam * 0.6) * (1.0 - exp(-f.g * 5.0));
    clear = mix(clear, sky(vec3(r.x, abs(r.y), r.z)), min(0.40, s + 0.03) * min(1.0, f.g * 500.0)) + vec3(1.6, 1.4, 1.1) * day * sun * 1.6 * pow(max(dot(r, SUN), 0.0), 50.0);
    cover = 1.0 - (1.0 - scatter) * (1.0 - glass); c = mix(clear, white, scatter / max(cover, 1e-4));
  }
  // where it is, for the edges of what stands in front; the nearest of four dots, or it would end before its own rim. Haze: anywhere
  gl_FragDepth = 0.0;
  if (whole > 0.0001) { ivec2 g0 = ivec2(floor(uv * vec2(textureSize(uField, 0)) - 0.5)), last = textureSize(uField, 0) - 1; float close = 0.0; for (int k = 0; k < 4; ++k) close = max(close, texelFetch(uField, clamp(g0 + ivec2(k & 1, k >> 1), ivec2(0), last), 0).a);
    gl_FragDepth = clamp(0.5 + 0.5 * (uLens.y + uLens.x - 2.0 * uLens.x * uLens.y * max(close, 1e-3)) / (uLens.y - uLens.x) - 1e-5, 0.0, 1.0); }
  float haze = 1.0 - exp(-max(f.b, 0.0)), dark = 0.45 * (1.0 - exp(min(f.b, 0.0))); vec3 h = (vec3(0.36, 0.44, 0.52) + vec3(1.55, 1.38, 1.12) * (0.22 + 0.7 * ahead)) * daylight();
  float back = 1.0 - (1.0 - haze) * (1.0 - dark), a = cover + back * (1.0 - cover);
  o = vec4(tone(mix(h * haze / max(back, 1e-4), c, cover / max(a, 1e-4))), a);
}
