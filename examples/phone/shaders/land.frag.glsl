#include "common.glsl"
#include "light.glsl"
#include "ground.glsl"
in vec3 vP, vN; in vec2 vR; out vec4 o;
uniform vec4 uScorch[8]; uniform int uScorches;   // where blasts have blackened the ground: x, z, radius m, strength
// how much of the ground is left unburnt, and how burnt it is
float unburnt(vec2 p){
  float left = 1.0;
  for (int i = 0; i < uScorches; i++) {
    vec4 s = uScorch[i]; vec2 d = p - s.xy; float r = length(d) / s.z;
    if (r > 1.7) continue;
    // soot lies in streaks outwards from the middle, torn at the rim
    vec2 dir = d / max(length(d), 1e-3);
    float ray = noise(dir * 7.0 + s.xy) * 0.6 + noise(dir * 19.0 + s.xy.yx) * 0.4;
    r += (noise(p * 2.3) - 0.5) * 0.55 + (noise(p * 8.0) - 0.5) * 0.25 - (ray - 0.5) * 0.9 * smoothstep(0.25, 0.9, r);
    left *= 1.0 - s.w * smoothstep(1.15, 0.2, r) * (0.75 + 0.35 * noise(p * 4.0));
  }
  return clamp(left, 0.0, 1.0);
}
uniform sampler2D uWet; uniform vec3 uWetAt;   // what drops have wetted, 256 cells of 0.2 m around uWetAt.xy, z 0: nothing (demo_wet)
void main(){
  float detail = exp(-length(vP - uEye) * 0.03), wet = 0.0; vec3 c = groundColor(vP, vR, detail);
  if (uScorches > 0) c = mix(vec3(0.022, 0.019, 0.017) * (0.7 + 0.8 * noise(vP.xz * 11.0)), c, unburnt(vP.xz));
  vec2 off = abs(vP.xz - uWetAt.xy);
  if (uWetAt.z > 0.0 && max(off.x, off.y) < 25.0) {   // single drops first, then all of it
    float w = texture(uWet, vP.xz / 51.2).r; if (w > 0.0) wet = smoothstep(0.0, 0.30, w + 0.55 * noise(vP.xz * 23.0) * noise(vP.xz * 7.0 + 3.7) - 0.24 + 0.2 * w) * min(1.0, w * 12.0) * smoothstep(25.0, 21.0, max(off.x, off.y));
  }
  o = vec4(tone(lit(c * (1.0 - 0.52 * wet), vP, normalize(vN), 0.04 + 0.55 * wet, 0.02 + 0.015 * wet)), 1.0);
}
