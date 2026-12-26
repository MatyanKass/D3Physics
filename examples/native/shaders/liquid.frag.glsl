#include "common.glsl"
#include "light.glsl"
#include "water.glsl"
// The same water as pond.frag.glsl (colour, foam, sky, glitter) on a surface that may stand up and overturn: slope and the way
// through the water come from the mesh instead of the height field.
in vec3 vP, vN, vV; in float vThick; out vec4 o;
uniform sampler2D uBehind; uniform highp sampler2D uDepth; uniform vec2 uLens;
float behind(vec2 uv){ return uLens.y / (textureLod(uDepth, uv, 0.0).r * 2.0 - 1.0 + uLens.x) - 1.0 / gl_FragCoord.w; }   // m, what the picture shows at uv lies behind the water here
void main(){
  vec2 q = (vP.xz - uGrid.xy) / uGrid.z; vec4 f = texture(uFill, q), go = texture(uGo, q); vec3 n0 = normalize(vN), to = vP - uEye; float far = length(to); vec3 d = to / far;
  if (dot(n0, d) > 0.0) n0 = normalize(n0 - 1.05 * dot(n0, d) * d);   // seen past the rim of a wave
  float flat_ = smoothstep(0.3, 0.8, n0.y), speed = length(vV);
  float amp = (0.035 + 0.16 * smoothstep(0.1, 1.6, speed)) * exp(-0.025 * far) * smoothstep(0.0, 0.05, vThick); vec2 wind = vec2(0.10, 0.045) * uTime;
  vec2 pa = vP.xz - go.xy + uPhase.xy, pb = vP.xz - go.zw + uPhase.xy * 1.7 + 0.9;
  vec2 rip = mix(texture(uRipple, (pb - wind) / 2.1).rg, texture(uRipple, (pa - wind) / 2.1).rg, uPhase.z) - 0.5;
  if (uQ > 0) rip += 0.7 * (texture(uRipple, (vP.zx * vec2(1.0, -1.0) + wind * 1.7) / 3.7).rg - 0.5);
  vec3 n = normalize(n0 + vec3(rip.x, 0.0, rip.y) * amp * 2.2 * flat_);
  float sun = shade(vP, n0), way = max(vThick, 0.0) / max(0.35, -dot(refract(d, n0, 0.75), n0));
  vec2 uv = gl_FragCoord.xy / vec2(textureSize(uBehind, 0)); vec3 plain = untone(textureLod(uBehind, uv, 0.0).rgb), bed = plain; float touch = 1.0;
  if (uQ > 0) {
    float r0 = max(behind(uv), 0.0), slant = far * gl_FragCoord.w; touch = smoothstep(0.0, 0.04, r0); way = min(way, r0 * slant);
    vec2 bend = n.xz / (1.0 + 2.5 * length(n.xz)) * vec2(1.0, -1.0) * min(way, 1.5) * 0.10 * smoothstep(0.0, 0.08, min(uv, 1.0 - uv)), u1 = uv + bend;
    bed = mix(bed, untone(textureLod(uBehind, u1, 0.0).rgb), smoothstep(0.0, 0.10, behind(u1)));
  }
  vec3 dye = vec3(0.95, 0.20, 0.17), through = exp(-dye * way * 1.25), lightIn = vec3(0.34,0.42,0.54) + vec3(1.55,1.38,1.12) * SUN.y * sun;
  vec3 c = bed * through + vec3(0.012, 0.085, 0.095) * (1.0 - through) * lightIn;
  c += vec3(0.02, 0.22, 0.14) * smoothstep(1.2, 0.2, vThick) * smoothstep(0.02, 0.22, vP.y - uGrid.w) * pow(max(dot(normalize(d.xz + 1e-5), normalize(SUN.xz)), 0.0), 3.0) * sun * 0.6;   // the sun through a crest
  float white = smoothstep(0.16, 0.02, vThick) * smoothstep(1.0, 4.0, speed);   // thin fast water is full of air
  vec2 w = foamAt(vP.xz, go, clamp(f.a * (0.3 + 0.7 * flat_) + white, 0.0, 1.0), far); c = mix(c, foamLight(vP, n, w.y), w.x);
  float s = 0.02 + 0.98 * pow(1.0 - clamp(-dot(d, n), 0.0, 1.0), 5.0); vec3 r = reflect(d, n); r.y = abs(r.y);
  c = mix(c, sky(r), s * (1.0 - 0.65 * w.x));
  float gloss = mix(900.0, 90.0, smoothstep(2.0, 45.0, far)); c += vec3(1.6, 1.4, 1.1) * min(1.0, 0.12 + 5.0 * s) * sun * (1.0 - w.x) * (gloss / 260.0) * pow(max(dot(r, SUN), 0.0), gloss);
  o = vec4(tone(mix(plain, c, touch)), 1.0);
}
