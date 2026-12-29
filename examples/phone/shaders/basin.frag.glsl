#include "common.glsl"
#include "light.glsl"
#include "water.glsl"
#include "basin.glsl"
in vec3 vP; in vec2 vAt; out vec4 o;
uniform sampler2D uBehind; uniform highp sampler2D uDepth; uniform vec2 uLens;   // as in pond.frag.glsl
// m of way from the water here to what stands behind it at uv
float gap(vec2 uv, float slant){ return (uLens.y / (textureLod(uDepth, uv, 0.0).r * 2.0 - 1.0 + uLens.x) - 1.0 / gl_FragCoord.w) * slant; }
void main(){
  vec3 h = uB[2].xyz; vec4 w = columns(vAt); if (w.z < -1.5) discard; float deep = max(w.y, 0.0), stir = clamp(w.z, 0.0, 1.0), far = length(vP - uEye);
  const float E = 0.03; vec2 e = E / (2.0 * h.xz);
  vec2 slope = vec2(columns(vAt + vec2(e.x, 0.0)).x - columns(vAt - vec2(e.x, 0.0)).x, columns(vAt + vec2(0.0, e.y)).x - columns(vAt - vec2(0.0, e.y)).x) / (2.0 * E);
  vec2 xz = (vAt * 2.0 - 1.0) * h.xz; float mm = deep * 1000.0;
  // ripples: small, from the shaking of the body and from what falls in
  vec2 rip = texture(uRipple, xz / 1.13 + vec2(0.11, 0.07) * uTime).rg + texture(uRipple, xz.yx / 0.71 - vec2(0.09, 0.13) * uTime).rg - 1.0; float grain = texture(uRipple, xz / 0.83 + 0.4).r - 0.5;
  float amp = (0.035 + 0.30 * stir + 0.25 * min(length(slope), 0.6)) * smoothstep(1.0, 25.0, mm) * exp(-0.03 * far);
  vec3 n = turn(uB[1], normalize(vec3(-slope.x + rip.x * amp, 1.0, -slope.y + rip.y * amp))), d = (vP - uEye) / far; float cosine = max(-dot(d, n), 0.0);
  vec2 uv = gl_FragCoord.xy / vec2(textureSize(uBehind, 0)); float slant = far * gl_FragCoord.w, behind = 1.0;
  vec3 plain = untone(textureLod(uBehind, uv, 0.0).rgb), bed = plain; float way = min(deep / max(-refract(d, n, 0.75).y, 0.4), 1.5);
  if (uQ > 0) {
    behind = max(gap(uv, slant), 0.0);
    vec2 bend = uv + (slope * vec2(-1.0, 1.0) + rip * amp) * 0.10 * min(deep, 0.3) * smoothstep(0.0, 0.05, min(uv, 1.0 - uv)); if (gap(bend, slant) > 0.004) bed = untone(textureLod(uBehind, bend, 0.0).rgb);
    way = min(way, behind);
  }
  float sun = shade(vP, vec3(0.0, 1.0, 0.0)); vec3 light = (vec3(0.36,0.42,0.50) + vec3(1.55,1.38,1.12) * SUN.y * sun) * daylight();
  // The water of the pond, twice as thick as there with what was on the floor, and with clouds of bubbles while it is stirred
  float puff = uQ < 1 ? 0.6 : smoothstep(0.30, 0.75, texture(uTile, xz / 2.3 + 0.02 * uTime).a * 0.5 + texture(uRipple, xz / 0.9 - 0.05 * uTime).b * 0.5 + 0.25 * stir);
  vec3 through = exp(-vec3(3.0, 1.35, 1.25) * way * 1.3), c = bed * 0.75 * through + vec3(0.030, 0.105, 0.105) * light * (1.0 - through);
  c = mix(c, vec3(0.66, 0.86, 0.83) * light * 0.50, 0.75 * puff * smoothstep(0.0, 0.6, stir) * (1.0 - exp(-6.0 * way)));
  // What it mirrors: the sky, or the walls around it where the ray does not clear them
  vec3 r = reflect(d, n), l = unturn(uB[1], r); vec3 here = vec3(xz.x, w.x, xz.y);
  vec2 t = (sign(l.xz) * h.xz - here.xz) / (abs(l.xz) + 1e-4) * sign(l.xz); float first = min(t.x, t.y);
  float shut = t.x < t.y ? (l.x < 0.0 ? uShut.x : uShut.y) : (l.z < 0.0 ? uShut.z : uShut.w), top = uB[4].w + 0.62 * shut, over = here.y + l.y * first - top;
  float open = smoothstep(-0.10, 0.10, over); vec3 mirrored = mix(vec3(0.035, 0.036, 0.038) * (light + 0.2 * daylight()), sky(vec3(r.x, abs(r.y), r.z)), open);
  float fresnel = 0.03 + 0.97 * pow(1.0 - cosine, 5.0);
  c = mix(c, mirrored, fresnel);
  float gloss = mix(700.0, 90.0, smoothstep(2.0, 40.0, far)); c += vec3(1.6, 1.4, 1.1) * daylight() * sun * open * (0.10 + 4.0 * fresnel) * (gloss / 260.0) * pow(max(dot(r, SUN), 0.0), gloss);
  // foam where it is stirred, and the bright line where it meets a wall
  float foam = 0.55 * stir * smoothstep(2.0, 12.0, mm); vec2 lace = foamAt(xz, vec4(0.0), foam, far); c = mix(c, foamLight(vP, n, lace.y) * vec3(0.93, 0.90, 0.84), lace.x * 0.9);
  c += mirrored * 0.22 * smoothstep(8.0, 25.0, mm) * smoothstep(0.016, 0.006, behind) * smoothstep(0.0, 0.004, behind);
  // A film ends in a ragged soft edge; the floor it has left stays dark and glossy for a while
  float wet = smoothstep(0.35, 0.65, w.w + 0.5 * grain) * 0.8; vec3 damp = mix(plain * (1.0 - 0.45 * wet), mirrored, wet * (0.02 + 0.55 * pow(1.0 - cosine, 5.0)));
  float cover = smoothstep(0.3, 2.2, mm + 1.6 * grain) * (uQ > 0 ? smoothstep(0.0, 0.006, behind) : 1.0);
  o = vec4(tone(mix(damp, c, cover)), 1.0);
}
