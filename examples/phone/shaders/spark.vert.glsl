// Sparks and burning bits, with no state: where each is follows from its source, its number and the time. One source is
// eight numbers (place, age; speed, count, seed, life); the sources are instanced, uEach sparks each. A source with
// speed under 5 m/s is a fire that keeps throwing them (age is its running clock); a faster one is a burst, born at age 0.
#include "common.glsl"
layout(location=0) in vec4 aP; layout(location=1) in vec4 aS;
uniform mat4 uMat; uniform vec3 uEye, uWind; uniform float uPx;   // uPx: dots to a metre at 1 m
uniform int uEach; uniform vec2 uRes;                          // half the picture, dots
// the parcels that hide most (place, radius m; extinction 1/m): sparks are drawn after the field, so smoke in front of
// one has to be reckoned here
uniform vec4 uVeil[32]; uniform float uVeilK[32]; uniform int uVeils;
out vec2 vQ; flat out float vT, vGain, vClod;
vec4 rnd(uint n){ uvec4 q = uvec4(n) * uvec4(1597334677u, 3812015801u, 2798796415u, 1979697957u); q = (q ^ (q >> 15u)) * 2246822519u; q ^= q >> 13u; q *= 3266489917u; return vec4(q >> 16u) / 65535.0; }
void main(){
  gl_Position = vec4(2.0, 2.0, 2.0, 1.0); vQ = vec2(0.0); vT = vGain = vClod = 0.0;
  int n = gl_InstanceID % uEach; if (float(n) >= aS.y) return;
  uint id = uint(aS.z * 65535.0) * 8192u + uint(n); vec4 a = rnd(id), b = rnd(id + 4194304u);
  bool clod = aS.w < 0.0; bool jet = clod && aS.x > 50.0; vClod = jet ? 2.0 : clod ? 1.0 : 0.0;   // a dark bit of soil or stone; a clod so fast that its dust stays behind it as a pointed streak
  float speed = aS.x, age = aP.w, life = abs(aS.w) * (0.35 + 0.9 * a.w), t;
  bool burst = speed >= 5.0;
  if (burst) { t = age; if (t > life) return; }
  else { float turns = age / life + b.x; t = fract(turns) * life; uint lap = uint(floor(turns)); a = rnd(id + lap * 7919u); if (t > age) return; }
  float z = a.x, w = 6.2831853 * a.y, l = sqrt(max(1.0 - z * z, 0.0));
  vec3 dir = vec3(l * cos(w), z, l * sin(w)), p = aP.xyz, v, q0, q1;
  if (clod) dir.y = 0.25 + 0.75 * dir.y;
  float drag = jet ? 5.0 + 4.0 * b.y : clod ? 0.25 + 0.9 * b.y * b.y : burst ? 1.6 + 2.0 * b.y : 1.1, t2 = jet ? t * 0.22 : max(t - (clod ? 0.012 : burst && aS.w > 1.0 ? 0.045 : 0.022), 0.0);
  if (burst) v = dir * speed * (0.3 + 0.9 * a.z * a.z);
  else { p += vec3(b.z - 0.5, 0.0, b.w - 0.5) * 0.45; v = vec3(dir.x * 0.5, 1.0 + speed * a.z, dir.z * 0.5); }
  vec3 fall = vec3(uWind.x * drag, clod ? -9.81 : burst ? -9.81 + 1.0 : 0.6 - 2.2 * b.y * b.y, uWind.z * drag);   // gravity, lift of hot air, wind
  for (int k = 0; k < 2; k++) {
    float s = k == 0 ? t : t2, e = 1.0 - exp(-drag * s);
    vec3 at = p + (v - fall / drag) * e / drag + fall * s / drag;
    at += vec3(sin(s * 9.0 + b.z * 40.0), 0.4 * sin(s * 7.0 + b.w * 40.0), cos(s * 8.0 + b.z * 17.0)) * (clod ? 0.0 : burst ? 0.04 : 0.09) * min(s * 3.0, 1.0);
    at.y = max(at.y, 0.02);
    if (k == 0) q0 = at; else q1 = at;
  }
  vec4 c0 = uMat * vec4(q0, 1.0), c1 = uMat * vec4(q1, 1.0); if (c0.w < 0.3 || c1.w < 0.3) return;
  float x = t / life, hot = (burst ? 1750.0 : 1500.0) - 650.0 * x * (0.6 + 0.8 * b.y);
  if (clod && t > 0.1 && q0.y <= aP.y - 0.05) return;   // it has landed
  float wide = (jet ? (0.05 + 0.13 * b.x * b.x) * (1.0 + 3.5 * t) : clod ? 0.008 + 0.035 * b.x * b.x * b.x : (burst && aS.w > 1.0 ? 0.010 + 0.035 * b.x * b.x : 0.003 + 0.008 * b.x * b.x)) * uPx / c0.w, shown = max(wide, 0.7);
  int vid = gl_VertexID; vec2 q = vec2(float(vid & 1), float(vid >> 1));
  vec2 way = (c0.xy / c0.w - c1.xy / c1.w) * uRes; float len = length(way); vec2 d = len > 1e-3 ? way / len : vec2(1.0, 0.0), side = vec2(-d.y, d.x);
  vec4 c = q.x < 0.5 ? c1 : c0;
  c.xy += (d * (q.x * 2.0 - 1.0) + side * (q.y * 2.0 - 1.0)) * shown / uRes * c.w;
  gl_Position = c; vQ = vec2(q.x, q.y * 2.0 - 1.0); vT = hot;
  vec3 ray = q0 - uEye; float len3 = length(ray), depth = 0.0; ray /= len3;
  for (int i = 0; i < uVeils; i++) {
    vec3 oc = uVeil[i].xyz - uEye; float r = uVeil[i].w, m = dot(oc, ray), d2 = dot(oc, oc) - m * m;
    if (d2 >= r * r) continue;
    float h = sqrt(r * r - d2);
    depth += uVeilK[i] * max(min(m + h, len3) - max(m - h, 0.0), 0.0);
  }
  if (burst && aS.w > 1.0) depth += 6.0 * (1.0 - smoothstep(0.14, 0.30, t));   // drops of burning petrol come out of the ball
  vGain = min(wide / shown, 1.0) * smoothstep(1.0, 0.75, x) * (jet ? (0.35 + 0.5 * b.w) * (1.0 - x) : clod ? 1.0 / (1.0 + 0.10 * len) : (0.6 + 0.4 * sin(t * 37.0 + b.w * 61.0)) / (1.0 + 0.03 * len)) * exp(-depth);
}
