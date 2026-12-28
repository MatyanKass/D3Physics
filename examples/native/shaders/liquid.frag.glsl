#include "common.glsl"
#include "light.glsl"
#include "water.glsl"
#include "hollows.glsl"
// The same water as pond.frag.glsl (colour, foam, sky, glitter) on a surface that may stand up and overturn: slope and the way
// through the water come from the mesh instead of the height field.
in vec3 vP, vN, vV; in float vThick; out vec4 o;
uniform sampler2D uBehind; uniform highp sampler2D uDepth; uniform vec2 uLens; uniform vec3 uRise; uniform vec4 uHole; uniform vec3 uVel;   // uVel: m/s of what the camera goes along with
// What the picture shows at uv, as in pond.frag.glsl. x: m behind the water here; y: m below it
vec2 room(vec2 uv){
  float z = uLens.y / (textureLod(uDepth, uv, 0.0).r * 2.0 - 1.0 + uLens.x); vec2 q = uv * 2.0 - 1.0;
  return vec2(z - 1.0 / gl_FragCoord.w, vP.y - uEye.y - z * (uRise.x + q.x * uRise.y + q.y * uRise.z));
}
void main(){
  float own = 0.0, behind = 1.0; { vec3 l; for (int i = 0; i < uIn.x; ++i) if (inside(i, vP, l)) { if (uVes[i * 5 + 4].y < -0.5) discard; own = 1.0; } }   // closed: a cabin; else the bed of a truck
  vec2 q = (vP.xz - uGrid.xy) / uGrid.z; vec4 f = texture(uFill, q), go = texture(uGo, q), m = texture(uWave, q); vec3 n0 = normalize(vN), to = vP - uEye; float far = length(to); vec3 d = to / far;
  if (own > 0.5) f.ba = vec2(0.0);   // the milk and foam there are those of the pond under it
  // near its edge the box is drawn as the height field next to it
  vec2 in_ = min(vP.xz - uHole.xy, uHole.zw - vP.xz); float rim = 1.0 - smoothstep(0.05, 0.8, min(in_.x, in_.y)), depth = max(vP.y - uGrid.w - f.g, 0.0), wide = 1.0 - smoothstep(0.45, 1.2, min(in_.x, in_.y)), thick = mix(vThick, depth, wide);   // the mesh does not know well how deep it is near its edge
  n0 = normalize(mix(n0, normalize(vec3(-m.x, 1.0, -m.y)), rim));
  if (dot(n0, d) > 0.0) n0 = normalize(n0 - 1.05 * dot(n0, d) * d);   // seen past the rim of a wave
  float flat_ = smoothstep(0.3, 0.8, n0.y), speed = mix(length(vV), m.a, rim) * (1.0 - own);   // in a truck it rides along
  float amp = (0.035 + 0.10 * own + 0.16 * smoothstep(0.1, 1.6, speed)) * exp(-0.025 * far) * smoothstep(0.0, 0.05, thick); vec2 wind = vec2(0.10, 0.045) * uTime;
  vec2 pa = vP.xz - go.xy + uPhase.xy, pb = vP.xz - go.zw + uPhase.xy * 1.7 + 0.9;
  vec2 rip = mix(texture(uRipple, (pb - wind) / 2.1).rg, texture(uRipple, (pa - wind) / 2.1).rg, uPhase.z) - 0.5;
  if (uQ > 0) rip += 0.7 * (texture(uRipple, (vP.zx * vec2(1.0, -1.0) + wind * 1.7) / 3.7).rg - 0.5);
  vec3 n = normalize(n0 + vec3(rip.x, 0.0, rip.y) * amp * 2.2 * flat_);
  float sun = shade(vP, n0), down = max(0.35, -dot(refract(d, n0, 0.75), n0)), way = max(thick, 0.0) / down, full = way, sunk = 0.35 * thick;
  vec2 uv = gl_FragCoord.xy / vec2(textureSize(uBehind, 0)); vec4 seen = textureLod(uBehind, uv, 0.0); vec3 plain = untone(seen.rgb); vec4 bed = vec4(plain, seen.a); float touch = 1.0;
  if (uQ > 0) {
    float r0 = max(room(uv).x, 0.0); behind = r0; float slant = far * gl_FragCoord.w; touch = smoothstep(0.0, 0.04, r0);
    vec2 bend = n.xz / (1.0 + 2.5 * length(n.xz)) * vec2(1.0, -1.0) * min(min(way, r0 * slant), 1.5) * 0.10 * smoothstep(0.0, 0.08, min(uv, 1.0 - uv)), u1 = uv + bend;
    vec2 r1 = room(u1); float k1 = smoothstep(0.0, 0.10, r1.x); vec4 t = textureLod(uBehind, u1, 0.0); bed = mix(bed, vec4(untone(t.rgb), t.a), k1);
    way = min(way, mix(r0, r1.x, k1) * slant); sunk = clamp(mix(room(uv).y, r1.y, k1), 0.0, thick);
  } else way *= 1.0 - 0.3 * bed.a;
  vec3 dye = vec3(0.95, 0.20, 0.17), through = exp(-dye * way * 1.25), lightIn = vec3(0.34,0.42,0.54) + vec3(1.55,1.38,1.12) * SUN.y * sun;
  float dull = bed.a * (1.0 - exp(-6.0 * sunk)), lost = bed.a * 0.6 * (1.0 - exp(-1.5 * sunk)); bed.rgb = mix(bed.rgb, dot(bed.rgb, vec3(0.25, 0.6, 0.15)) * vec3(1.20, 1.0, 0.62), 0.85 * dull);
  bed.rgb = mix(bed.rgb, vec3(0.24, 0.20, 0.14) * lightIn, lost);
  vec3 c = bed.rgb * through + vec3(0.012, 0.085, 0.095) * (1.0 - through) * lightIn;
  float thin = mix(smoothstep(1.2, 0.2, thick), smoothstep(0.08, 0.35, depth) * smoothstep(1.6, 0.8, length(m.xy)) * (0.6 + 0.4 * smoothstep(0.02, 0.25, length(m.xy))) / 0.6, wide);
  c += vec3(0.02, 0.22, 0.14) * thin * smoothstep(0.02, 0.22, vP.y - uGrid.w) * pow(max(dot(normalize(d.xz + 1e-5), normalize(SUN.xz)), 0.0), 3.0) * pow(1.0 - abs(d.y), 3.0) * 1.3 * sun * 0.6;   // the sun through a crest
  // milk of bubbles, as in the pond
  float wisp = mix(texture(uRipple, pb / 1.7).b, texture(uRipple, pa / 1.7).b, uPhase.z), cloud = f.b * 150.0 / down * way / max(full, 1e-3); cloud *= smoothstep(0.0, 1.0, 0.35 * cloud + 2.6 * (wisp - 0.5) + 0.45 + 0.5 * (texture(uTile, pa / 5.1).a - 0.5)) * 1.3; float milk = cloud / (1.0 + cloud);
  c = mix(c, vec3(0.86, 0.95, 0.93) * lightIn * 0.62 * exp(-dye * min(thick, 0.5) * 0.9), milk * smoothstep(0.0, 0.03, thick));
  if (own > 0.5) { vec3 r = reflect(d, n); r.y = abs(r.y); c = caught(c, max(thick, 0.0), behind, lightIn, sky(r), clamp(-dot(d, n), 0.0, 1.0)); }
  float white = (1.0 - rim) * smoothstep(0.16, 0.02, thick) * smoothstep(1.0, 4.0, min(speed, length(vV - uVel)));   // thin fast water is full of air; what clings to a moving car is not fast
  vec2 w = foamAt(vP.xz, go, clamp(f.a * (0.3 + 0.7 * flat_) + white, 0.0, 1.0), far); c = mix(c, foamLight(vP, n, w.y), w.x);
  float s = 0.02 + 0.98 * pow(1.0 - clamp(-dot(d, n), 0.0, 1.0), 5.0); vec3 r = reflect(d, n); r.y = abs(r.y);
  c = mix(c, sky(r), s * (1.0 - 0.65 * w.x) * (1.0 - own));
  float gloss = mix(900.0, 90.0, smoothstep(2.0, 45.0, far)); c += vec3(1.6, 1.4, 1.1) * min(1.0, 0.12 + 5.0 * s) * sun * (1.0 - w.x) * (gloss / 260.0) * pow(max(dot(r, SUN), 0.0), gloss);
  o = vec4(tone(mix(plain, c, touch)), 1.0);
}
