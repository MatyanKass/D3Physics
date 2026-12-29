#include "common.glsl"
#include "light.glsl"
#include "water.glsl"
#include "basin.glsl"
// The water of basin.frag.glsl on a mesh that may stand up, overturn and run over the rim.
in vec3 vP, vL, vN, vV; in float vThick; out vec4 o;
uniform sampler2D uBehind; uniform highp sampler2D uDepth; uniform vec2 uLens;   // as in pond.frag.glsl
// m of way from the water here to what stands behind it at uv
float gap(vec2 uv, float slant){ return (uLens.y / (textureLod(uDepth, uv, 0.0).r * 2.0 - 1.0 + uLens.x) - 1.0 / gl_FragCoord.w) * slant; }
void main(){
  vec3 h = uB[2].xyz, n0 = normalize(vN), d = vP - uEye; float far = length(d); d /= far; if (dot(n0, d) > 0.0) n0 = normalize(n0 - 1.05 * dot(n0, d) * d);
  vec2 xz = vL.xz, vAt = xz / (2.0 * h.xz) + 0.5; vec4 w = columns(clamp(vAt, 0.0, 1.0)); float speed = length(vV), deep = max(vThick, 0.0), mm = deep * 1000.0;
  vec3 up = turn(uB[1], vec3(0.0, 1.0, 0.0)); float level = clamp(dot(n0, up), 0.0, 1.0), steep = 1.0 - level;
  float stir = clamp(max(w.z, 0.0) + 0.45 * smoothstep(1.2, 3.2, speed) * smoothstep(0.12, 0.45, steep) + 0.35 * smoothstep(1.8, 3.8, speed), 0.0, 1.0);
  // ripples: small, from the shaking of the body and from what falls in; they ride on the water
  vec2 rip = texture(uRipple, xz / 1.13 + vec2(0.11, 0.07) * uTime).rg + texture(uRipple, xz.yx / 0.71 - vec2(0.09, 0.13) * uTime).rg - 1.0; float grain = texture(uRipple, xz / 0.83 + 0.4).r - 0.5;
  float amp = (0.035 + 0.22 * stir + 0.10 * smoothstep(0.2, 1.5, speed)) * smoothstep(1.0, 25.0, mm) * exp(-0.03 * far) * smoothstep(0.2, 0.8, level); vec2 slope = vec2(0.0);
  vec3 n = normalize(n0 + turn(uB[1], vec3(rip.x, 0.0, rip.y)) * amp); float cosine = max(-dot(d, n), 0.0);
  vec2 uv = gl_FragCoord.xy / vec2(textureSize(uBehind, 0)); float slant = far * gl_FragCoord.w, behind = 1.0;
  vec3 plain = untone(textureLod(uBehind, uv, 0.0).rgb), bed = plain; float way = min(deep / max(-dot(refract(d, n, 0.75), n), 0.4), 1.5);
  if (uQ > 0) {
    behind = max(gap(uv, slant), 0.0);
    vec2 bend = uv + ((n.xz - n0.xz) + rip * amp) * 0.10 * min(deep, 0.3) * smoothstep(0.0, 0.05, min(uv, 1.0 - uv)); if (gap(bend, slant) > 0.004) bed = untone(textureLod(uBehind, bend, 0.0).rgb);
    way = min(way, behind);
  }
  float sun = shade(vP, vec3(0.0, 1.0, 0.0)); vec3 light = (vec3(0.36,0.42,0.50) + vec3(1.55,1.38,1.12) * SUN.y * sun) * daylight();
  // The water of the pond, twice as thick as there with what was on the floor, and with clouds of bubbles while it is stirred
  float puff = uQ < 1 ? 0.6 : smoothstep(0.30, 0.75, texture(uTile, xz / 2.3 + 0.02 * uTime).a * 0.5 + texture(uRipple, xz / 0.9 - 0.05 * uTime).b * 0.5 + 0.25 * stir);
  vec3 through = exp(-vec3(3.0, 1.35, 1.25) * way * 1.3), c = bed * 0.75 * through + vec3(0.030, 0.105, 0.105) * light * (1.0 - through);
  c = mix(c, vec3(0.66, 0.86, 0.83) * light * 0.50, 0.55 * puff * smoothstep(0.05, 0.8, stir) * (1.0 - exp(-6.0 * way)));
  // What it mirrors: the sky, or the walls around it where the ray does not clear them
  vec3 r = reflect(d, n), l = unturn(uB[1], r); vec3 here = vL;
  vec2 t = max((sign(l.xz) * h.xz - here.xz) / (abs(l.xz) + 1e-4) * sign(l.xz), 0.0); float first = min(t.x, t.y);
  float shut = t.x < t.y ? (l.x < 0.0 ? uShut.x : uShut.y) : (l.z < 0.0 ? uShut.z : uShut.w), top = uB[4].w + 0.62 * shut, over = here.y + l.y * first - top;
  float open = smoothstep(-0.10, 0.10, over); vec3 mirrored = mix(vec3(0.035, 0.036, 0.038) * (light + 0.2 * daylight()), sky(vec3(r.x, abs(r.y), r.z)), open);
  float fresnel = 0.03 + 0.97 * pow(1.0 - cosine, 5.0);
  c = mix(c, mirrored, fresnel);
  float gloss = mix(700.0, 90.0, smoothstep(2.0, 40.0, far)); c += vec3(1.6, 1.4, 1.1) * daylight() * sun * open * (0.10 + 4.0 * fresnel) * (gloss / 260.0) * pow(max(dot(r, SUN), 0.0), gloss);
  // foam where it is stirred, and the bright line where it meets a wall
  float foam = 0.55 * stir * smoothstep(2.0, 12.0, mm); vec2 lace = foamAt(xz, vec4(0.0), foam, far); c = mix(c, foamLight(vP, n, lace.y) * vec3(0.93, 0.90, 0.84), lace.x * 0.9);
  c += mirrored * 0.22 * smoothstep(8.0, 25.0, mm) * smoothstep(0.016, 0.006, behind) * smoothstep(0.0, 0.004, behind);
  float cover = smoothstep(1.0, 9.0, mm + 5.0 * grain) * (uQ > 0 ? smoothstep(0.0, 0.006, behind) : 1.0);
  o = vec4(tone(mix(plain, c, cover)), 1.0);
}
