#include "common.glsl"
#include "light.glsl"
#include "ground.glsl"
in vec3 vP, vN; in vec2 vR; out vec4 o;
uniform sampler2D uWet; uniform vec3 uWetAt;   // what drops have wetted, 256 cells of 0.2 m around uWetAt.xy, z 0: nothing (demo_wet)
void main(){
  float detail = exp(-length(vP - uEye) * 0.03), wet = 0.0; vec3 c = groundColor(vP, vR, detail);
  vec2 off = abs(vP.xz - uWetAt.xy);
  if (uWetAt.z > 0.0 && max(off.x, off.y) < 25.0) {   // single drops first, then all of it
    float w = texture(uWet, vP.xz / 51.2).r; if (w > 0.0) wet = smoothstep(0.0, 0.30, w + 0.55 * noise(vP.xz * 23.0) * noise(vP.xz * 7.0 + 3.7) - 0.24 + 0.2 * w) * min(1.0, w * 12.0) * smoothstep(25.0, 21.0, max(off.x, off.y));
  }
  o = vec4(tone(lit(c * (1.0 - 0.52 * wet), vP, normalize(vN), 0.04 + 0.55 * wet, 0.02 + 0.015 * wet)), 1.0);
}
