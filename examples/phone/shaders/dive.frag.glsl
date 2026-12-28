#include "common.glsl"
#include "light.glsl"
#include "hollows.glsl"
// An eye in the pond, or one in a dry cab below its level: the water between the eye, or the pane, and what it sees.
in vec2 uv; out vec4 o;
uniform sampler2D uBehind; uniform highp sampler2D uDepth, uFill, uWave; uniform vec2 uLens; uniform vec4 uGrid; uniform vec3 uF, uS, uU;
const float NEAR = 0.15;
float level(vec2 xz, out float deep){   // of the water there, m; deep below 0: there is none
  vec2 q = (xz - uGrid.xy) / uGrid.z; vec4 f = texture(uFill, q); deep = max(abs(q.x - 0.5), abs(q.y - 0.5)) < 0.5 ? f.r - f.g : -1.0;
  return (deep < 0.03 ? f.r : texture(uWave, q).b) + uGrid.w;
}
void main(){
  vec2 a = uv * 2.0 - 1.0; vec3 ray = uF + uS * a.x + uU * a.y; float slant = length(ray); vec3 d = ray / slant;
  float t0 = NEAR * slant, t1 = uLens.y / (textureLod(uDepth, uv, 0.0).r * 2.0 - 1.0 + uLens.x) * slant, dry = 0.0, deep;
  for (int turn = 0; turn < 2; ++turn) for (int i = 0; i < uIn.x; ++i) {   // through the dry rooms the eye is in or looks through first
    vec3 p = uEye + d * (t0 + 0.002), l; if (!inside(i, p, l)) continue;
    if (dot(uVes[i * 5 + 3].xyz, p - uVes[i * 5].xyz) < uVes[i * 5 + 3].w && uVes[i * 5 + 4].x > 0.0) continue;   // flooded up to here
    vec3 e = unturn(uVes[i * 5 + 1], d), h = uVes[i * 5 + 2].xyz * vec3(max(1.0, uVes[i * 5].w), 1.0, max(1.0, uVes[i * 5 + 2].w)), s = (sign(e) * h - l) / (sign(e) * max(abs(e), 1e-4));
    t0 += max(min(s.x, min(s.y, s.z)), 0.0) + 0.004; dry = 1.0;
  }
  if (t0 >= t1) discard;
  vec3 p = uEye + d * t0; float y = level(p.xz, deep), below = y - p.y; if (deep < 0.01 || below < 0.0) discard;
  float way = t1 - t0; if (d.y > 0.01) way = min(way, below / d.y + 0.3); if (d.y < -0.01) way = min(way, max(deep - below, 0.0) / -d.y + 0.3);
  // what floats in the water softens outlines, the more of it lies between
  vec2 e = min(way * 0.35, 2.0) / vec2(textureSize(uBehind, 0)); vec3 c = textureLod(uBehind, uv, 0.0).rgb * 0.36;
  for (int i = 0; i < 4; ++i) c += textureLod(uBehind, uv + e * (vec2(i & 1, i >> 1) * 2.0 - 1.0), 0.0).rgb * 0.16;
  c = untone(c); vec3 dye = vec3(0.95, 0.20, 0.17), through = exp(-dye * way * 1.25), light = (vec3(0.34,0.42,0.54) + vec3(1.55,1.38,1.12) * SUN.y) * daylight() * exp(-dye * max(below - 0.5 * way * d.y, 0.0) * 0.8);
  c = c * through + vec3(0.012, 0.085, 0.095) * (1.0 - through) * light;
  // where the water stands on the lens: a dark line with a bright one below it
  float px = below / (length(vec2(dFdx(p.y), dFdy(p.y))) + 1e-5); if (dry < 0.5) c *= 1.0 - 0.55 * smoothstep(7.0, 2.0, px) + 0.25 * smoothstep(4.0, 9.0, px) * smoothstep(15.0, 9.0, px);
  o = vec4(tone(c), 1.0);
}
