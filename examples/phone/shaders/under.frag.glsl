#include "common.glsl"
#include "light.glsl"
#include "water.glsl"
#include "hollows.glsl"
// The surface of the pond seen from below: steeper than 48.6 degrees off the vertical the light does not get out (n = 1.333) and
// the bed is mirrored, inside that cone the whole world above is pressed together (Snell's window).
in vec3 vP; out vec4 o;
uniform sampler2D uBehind; uniform highp sampler2D uDepth; uniform vec2 uLens; uniform vec3 uRise; uniform mat4 uMat;
// What the picture shows at the place p, if it is there and on the asked side of the water. w: how sure
vec4 shown(vec3 p, float side){
  vec4 q = uMat * vec4(p, 1.0); vec2 a = q.xy / max(q.w, 0.01); if (q.w < 0.2 || max(abs(a.x), abs(a.y)) > 1.0) return vec4(0.0);
  vec2 uv = a * 0.5 + 0.5; float z = min(uLens.y / (textureLod(uDepth, uv, 0.0).r * 2.0 - 1.0 + uLens.x), 200.0), y = uEye.y + z * (uRise.x + a.x * uRise.y + a.y * uRise.z);
  return vec4(untone(textureLod(uBehind, uv, 0.0).rgb), smoothstep(1.0, 0.8, max(abs(a.x), abs(a.y))) * smoothstep(-0.02, 0.10, (y - vP.y) * side));
}
void main(){
  vec2 q = (vP.xz - uGrid.xy) / uGrid.z; vec4 f = texture(uFill, q), m = texture(uWave, q), go = texture(uGo, q); float depth = vP.y - uGrid.w - f.g; if (depth < 0.0005 || hollow(vP)) discard;
  float far = length(vP - uEye); vec3 d = (vP - uEye) / far; vec2 pa = vP.xz - go.xy + uPhase.xy, pb = vP.xz - go.zw + uPhase.xy * 1.7 + 0.9, wind = vec2(0.10, 0.045) * uTime;
  vec2 rip = mix(texture(uRipple, (pb - wind) / 2.1).rg, texture(uRipple, (pa - wind) / 2.1).rg, uPhase.z) - 0.5 + 0.6 * (texture(uRipple, (pa + wind.yx) / 0.83).rg - 0.5);
  float amp = (0.035 + 0.16 * smoothstep(0.1, 1.6, m.a)) * smoothstep(0.0, 0.03, depth) * exp(-0.05 * far);
  vec3 n = normalize(vec3(-m.x, 1.0, -m.y) + vec3(rip.x, 0.0, rip.y) * amp * 2.2), out1 = refract(d, -n, 1.333), back = reflect(d, -n);
  vec3 dye = vec3(0.95, 0.20, 0.17), light = (vec3(0.34,0.42,0.54) + vec3(1.55,1.38,1.12) * SUN.y) * daylight();
  // mirrored: the bed, dimmed by the way down to it and tinted by the water on it
  float way = depth / max(-back.y, 0.08); vec4 bed = shown(vP + back * min(way, 12.0), -1.0); vec3 through = exp(-dye * min(way, 40.0) * 1.25);
  vec3 c = mix(vec3(0.42, 0.36, 0.26) * light, bed.rgb, bed.a) * through + vec3(0.012, 0.085, 0.095) * (1.0 - through) * light;
  float up = dot(out1, n); if (up > 0.0) {   // no light gets out where refract() gives 0
    vec4 t = shown(vP + out1 * 6.0, 1.0); vec3 above = mix(sky(out1), t.rgb, t.a);
    c = mix(above, c, clamp(0.02 + 0.98 * pow(1.0 - up, 5.0), 0.0, 1.0));
  }
  float milk = f.b * 150.0 * min(depth, 0.6); c = mix(c, vec3(0.45, 0.52, 0.50) * light, milk / (1.0 + milk));
  vec2 w = foamAt(vP.xz, go, f.a, far); c = mix(c, vec3(0.34, 0.40, 0.40) * light, w.x * (0.6 + 0.4 * w.y));   // foam lets only some light down
  o = vec4(tone(c), 1.0);
}
