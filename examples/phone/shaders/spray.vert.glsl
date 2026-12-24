// Water in the air. One quad per drop, stretched along the way it flies while the shutter is open (1/50 s).
// uPass 0: into the field (thickness, white, mist, nearness), what stands together or is large enough to be seen as a body;
// uPass 1: straight into the picture, the single small ones.
#include "common.glsl"
layout(location=0) in vec4 aP; layout(location=1) in vec4 aV; layout(location=2) in vec4 aL;
uniform mat4 uMat; uniform vec3 uEye; uniform vec2 uPx; uniform float uPass; // uPx: dots of the target, and of the picture, to a metre at 1 m
out vec2 vQ; flat out vec4 fA; flat out vec4 fB;
void main(){
  vec2 c = vec2((gl_VertexID & 1) * 2 - 1, (gl_VertexID & 2) - 1); vec3 to = aP.xyz - uEye; float far = max(length(to), 0.1); vec3 d = to / far;
  float px = uPx.x / far, r = aP.w, mist = aL.w, body = max(smoothstep(0.12, 0.4, aV.w), smoothstep(1.5, 3.0, r * uPx.y / far)) * (1.0 - mist), share = mist > 0.5 ? 1.0 - uPass : uPass > 0.5 ? 1.0 - body : body;
  gl_Position = vec4(2.0, 2.0, 2.0, 1.0); vQ = c; fA = fB = vec4(0.0); share *= smoothstep(0.4, 1.2, far); if (share < 0.02) return; // on the lens it would cover half the picture
  vec3 v = aV.xyz - d * dot(aV.xyz, d); float go = length(v); vec3 x = go > 0.05 ? v / go : normalize(cross(d, vec3(0.0, 1.0, 0.0)) + 1e-4), y = cross(d, x);
  float wide, len, thick, volume = 4.18879 * r * r * r;
  if (mist > 0.5) { wide = 0.10 + 0.35 * aL.z; len = wide + go * 0.01; thick = share * 0.030 * smoothstep(0.0, 0.1, aL.z) * (1.0 - smoothstep(0.5, 1.1, aL.z)) / (wide * len); thick *= 0.06; }
  else if (uPass < 0.5) { wide = max(r * mix(1.35, 2.1, aV.w), 1.3 / px); len = wide + go * 0.012; thick = share * volume / (3.14159 * wide * len); }
  else { wide = max(r * 0.8, 0.75 / px); len = max(wide, r) + go * 0.008; thick = share * min(1.0, 0.64 * r * r / (wide * wide)); }
  vec3 p = aP.xyz + (x * c.x * len + y * c.y * wide); gl_Position = uMat * vec4(p, 1.0);
  fA = vec4(thick, aL.x, mist, aV.w); fB = vec4(aL.y, wide / len, wide * px, dot(y, vec3(0.0, 1.0, 0.0)));
}
