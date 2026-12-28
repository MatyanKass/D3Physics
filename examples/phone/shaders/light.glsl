#include "sky.glsl"
uniform sampler2DShadow uShadow; uniform mat4 uSunMat; uniform vec3 uEye; uniform float uHaze;   // uHaze: 1/m, 3.912 / visibility (Koschmieder)
// The fires: place and strength; colour and the square of the radius of what burns. Their light has no shadows.
uniform vec4 uHotAt[4], uHotCol[4]; uniform int uHots;
uniform vec4 uBlock[6]; uniform int uBlocks;   // crates between a fire and what it lights, as balls; the crate that burns and the one that is lit do not count
float passed(vec3 p, vec3 n, vec3 t, float r){
  float v = 1.0;
  for (int j = 0; j < uBlocks; j++) { vec3 b = uBlock[j].xyz - p, q = b - t; float k = dot(b, t) / r; if (k <= 0.0 || k >= 1.0 || dot(q, q) < 0.45 || (dot(b, n) < -0.25 && dot(b, b) < 0.55)) continue; float R = uBlock[j].w, wide = 0.10 + 0.45 * k; v *= mix(0.12, 1.0, smoothstep(R * (1.0 - wide), R * (1.25 + wide), length(b - t * k))); }
  return v;
}
vec3 hotLight(vec3 p, vec3 n){
  vec3 c = vec3(0.0);
  for (int i = 0; i < uHots; i++) { vec3 t = uHotAt[i].xyz - p; float r = dot(t, t); vec3 g = uHotCol[i].rgb * uHotAt[i].w * max(dot(n, t) / sqrt(r + 0.01) * 0.9 + 0.1, 0.0) / (0.4 + r * (1.0 + 0.06 * r / (1.0 + uHotCol[i].a)) + uHotCol[i].a); c += max(g.r, max(g.g, g.b)) > 0.004 ? g * passed(p, n, t, r) : g; }
  return c / (1.0 + 0.45 * max(c.r, max(c.g, c.b)));   // right beside the fire an eye does not see all of it
}
float hash(vec2 p){ p = fract(p * vec2(123.34, 345.45)); p += dot(p, p + 34.345); return fract(p.x * p.y); }
float noise(vec2 p){ vec2 i = floor(p), f = fract(p); f = f * f * (3.0 - 2.0 * f); return mix(mix(hash(i), hash(i + vec2(1,0)), f.x), mix(hash(i + vec2(0,1)), hash(i + vec2(1,1)), f.x), f.y); }
float shade(vec3 p, vec3 n){
  vec4 s = uSunMat * vec4(p + n * 0.05, 1.0); vec3 c = s.xyz * 0.5 + 0.5;
  vec2 e = abs(s.xy); float edge = smoothstep(0.85, 1.0, max(e.x, e.y));
  if (edge >= 1.0) return 1.0;
  float o = 1.0 / float(textureSize(uShadow, 0).x), v = 0.0;
  v += texture(uShadow, c + vec3(-o, -0.5 * o, -0.0008)); v += texture(uShadow, c + vec3(0.5 * o, -o, -0.0008));
  v += texture(uShadow, c + vec3(o, 0.5 * o, -0.0008)); v += texture(uShadow, c + vec3(-0.5 * o, o, -0.0008));
  return mix(v * 0.25, 1.0, edge);
}
vec3 lit(vec3 albedo, vec3 p, vec3 n, float gloss, float mirror){
  vec3 d = normalize(p - uEye); float nl = max(dot(n, SUN), 0.0), s = nl > 0.0 ? shade(p, n) : 0.0;
  vec3 amb = mix(vec3(0.16,0.15,0.13), vec3(0.34,0.42,0.54), n.y * 0.5 + 0.5);
  vec3 c = albedo * (amb + vec3(1.55,1.38,1.12) * nl * s) * daylight();
  c += albedo * hotLight(p, n);
  vec3 r = reflect(d, n); float f = mirror + (1.0 - mirror) * pow(1.0 - max(dot(-d, n), 0.0), 5.0);
  c = mix(c, sky(r), f * gloss * step(-0.05, r.y));
  c += vec3(1.6,1.4,1.1) * daylight() * gloss * s * pow(max(dot(r, SUN), 0.0), 60.0);
  float far = length(p - uEye);
  return mix(c, sky(vec3(d.x, max(d.y, 0.01), d.z)), 1.0 - exp(-far * far * 0.000006 - far * uHaze));
}
