// Glass without ray tracing: the way of one ray through a ball or a box is exact (Snell twice),
// then the picture behind is read where that ray would leave the screen; colour by Beer-Lambert.
#include "common.glsl"
#include "light.glsl"
in vec3 vP, vN, vL; in float vEx; flat in vec4 fRot; flat in vec3 fPos, fScale; flat in vec2 fLook; out vec4 o;
uniform sampler2D uBehind; uniform mat4 uView; uniform float uBall;
vec3 behind(vec3 p, vec3 d, vec2 own){
  vec3 far = p + d * 9.0; vec4 c = uView * vec4(far, 1.0);
  vec2 uv = c.w > 0.0 ? c.xy / c.w * 0.5 + 0.5 : vec2(-1.0); vec2 b = smoothstep(vec2(0.0), vec2(0.06), uv) * smoothstep(vec2(1.0), vec2(0.94), uv);
  return mix(sky(d), untone(texture(uBehind, clamp(uv, 0.001, 0.999)).rgb), b.x * b.y);
}
void main(){
  vec3 n = normalize(vN), d = normalize(vP - uEye), ld = unturn(fRot, d), ln = unturn(fRot, n);
  vec3 lr = refract(ld, ln, 1.0 / 1.5), out1 = d; float way = 0.05; vec3 exitP = vP;
  if (uBall > 0.5) { way = max(-2.0 * dot(lr, ln) * fScale.x, 0.0); vec3 e = vL + lr * way; vec3 r2 = refract(lr, -normalize(e), 1.5); out1 = turn(fRot, dot(r2, r2) > 0.0 ? r2 : reflect(lr, -normalize(e))); exitP = fPos + turn(fRot, e); }
  else if (uBall > -0.5) {
    vec3 inv = 1.0 / (abs(lr) + 1e-5), t = (fScale - vL * sign(lr)) * inv; way = max(min(min(t.x, t.y), t.z), 0.0);
    vec3 e = vL + lr * way, en = t.x < t.y && t.x < t.z ? vec3(-sign(lr.x), 0, 0) : t.y < t.z ? vec3(0, -sign(lr.y), 0) : vec3(0, 0, -sign(lr.z));
    vec3 r2 = refract(lr, en, 1.5); if (dot(r2, r2) == 0.0) { r2 = reflect(lr, en); } out1 = turn(fRot, r2); exitP = fPos + turn(fRot, e);
  }
  vec3 dye = fLook.y < 0.33 ? vec3(1.4,0.35,0.55) : fLook.y < 0.66 ? vec3(0.3,0.55,1.6) : vec3(1.3,0.8,0.25);
  vec3 c = behind(exitP, normalize(out1), gl_FragCoord.xy) * exp(-dye * (way * 0.35 + (uBall > 0.5 ? 0.0 : 0.05)));
  float f = 0.04 + 0.96 * pow(1.0 - clamp(-dot(d, n), 0.0, 1.0), 5.0); vec3 r = reflect(d, n);
  c = mix(c, sky(vec3(r.x, abs(r.y), r.z)), f) + vec3(2.0,1.8,1.4) * pow(max(dot(r, SUN), 0.0), 400.0);
  if (vEx > 0.5) c = mix(c, vec3(0.75,0.95,0.90), 0.45);
  o = vec4(tone(c), 1.0);
}
