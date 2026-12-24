// 2.56 m of pattern in 512 dots, without seams: r lace (high on the threads), g bubbles, b which bubble goes first, a a slow unrest.
#include "common.glsl"
in vec2 uv; out vec4 o; uniform float uKind;
vec2 h2(vec2 p, float n){ p = mod(p, n); vec3 q = fract(vec3(p.xyx) * vec3(0.1031, 0.1030, 0.0973)); q += dot(q, q.yzx + 33.33); return fract((q.xx + q.yz) * q.zy); }
float soft(vec2 p, float n){ vec2 i = floor(p), f = fract(p); f = f * f * f * (f * (f * 6.0 - 15.0) + 10.0); return mix(mix(h2(i, n).x, h2(i + vec2(1,0), n).x, f.x), mix(h2(i + vec2(0,1), n).x, h2(i + vec2(1,1), n).x, f.x), f.y); }
float fbm(vec2 u, float n){ float s = 0.0, a = 0.5; for (int k = 0; k < 5; ++k) { s += a * soft(u * n, n); n *= 2.0; a *= 0.5; } return s / 0.97; }
float net(vec2 u, float n){ vec2 p = u * n, i = floor(p), f = p - i; float a = 9.0, b = 9.0; for (int y = -1; y <= 1; ++y) for (int x = -1; x <= 1; ++x) { vec2 g = vec2(x, y), d = g + 0.08 + 0.84 * h2(i + g, n) - f; float l = dot(d, d); if (l < a) { b = a; a = l; } else b = min(b, l); } return sqrt(b) - sqrt(a); }
vec2 bub(vec2 u, float n, float lo, float hi){ vec2 p = u * n, i = floor(p), f = p - i; vec2 r = vec2(0.0, 1.0); for (int y = -1; y <= 1; ++y) for (int x = -1; x <= 1; ++x) { vec2 g = vec2(x, y), q = h2(i + g, n), z = h2(i + g + 17.0, n); float R = mix(lo, hi, z.x * z.x), d = length(g + q - f) / R; if (d < 1.0) { float k = 0.35 * smoothstep(1.0, 0.9, d) + 0.65 * smoothstep(0.45, 0.85, d) * smoothstep(1.0, 0.9, d) + 0.9 * smoothstep(0.35, 0.1, length(g + q - f + vec2(0.3, -0.3) * R) / R); if (k > r.x) r = vec2(k, z.y); } } return r; }
void main(){
  if (uKind > 0.5) { // ripples: slope of an unrest, as a normal map
    float e = 1.0 / 512.0; vec2 w = vec2(fbm(uv + 0.3, 4.0), fbm(uv + 0.7, 4.0)) * 0.12;
    #define R(q) (0.6 * fbm((q) + w, 10.0) + 0.4 * abs(fbm((q).yx + w, 14.0) - 0.5) * 2.0)
    float a = R(uv), b = R(uv + vec2(e, 0.0)), c = R(uv + vec2(0.0, e)); o = vec4(vec2(a - b, a - c) * 14.0 + 0.5, a, 1.0); return; }
  vec2 w = uv + 0.03 * (vec2(fbm(uv, 6.0), fbm(uv + 0.37, 6.0)) - 0.5);
  float big = 1.0 - smoothstep(0.0, 0.55, net(w, 11.0)), small = 1.0 - smoothstep(0.0, 0.6, net(w + 0.21, 27.0)), dust = fbm(uv + 0.5, 32.0);
  float lace = clamp(0.62 * max(big, 0.72 * small * (0.4 + 0.9 * big)) + 0.38 * small * dust + 0.25 * (fbm(uv + 0.1, 5.0) - 0.45), 0.0, 1.0);
  vec2 b1 = bub(uv, 40.0, 0.10, 0.42), b2 = bub(uv + 0.31, 90.0, 0.15, 0.45); vec2 b = b1.x > b2.x ? b1 : b2;
  o = vec4(lace, b.x, b.y, fbm(uv + 0.8, 3.0)); }
