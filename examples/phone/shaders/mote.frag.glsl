#include "common.glsl"
#include "sky.glsl"
flat in vec4 vC; flat in vec4 vS; out vec4 o;
void main(){ // a drop, drawn out along its way; a larger one is a bent thread, bright below and dark above as a lens is
  vec2 q = gl_PointCoord * 2.0 - 1.0; float l = dot(q, vS.xy), w = dot(q, vec2(-vS.y, vS.x)) * vS.z; w += vS.w * (1.5 * sin(l * 3.0 + vS.w * 31.0) + 0.8 * sin(l * 6.7 + vS.w * 57.0));
  float body = max(abs(l) - (1.0 - 1.0 / vS.z), 0.0) * vS.z, e = 1.0 - (body * body + w * w); if (e <= 0.0) discard;
  float up = -q.y * vS.z; vec3 c = vC.rgb * (1.0 + smoothstep(1.2, 3.0, abs(vS.w) * 6.0) * (-0.35 * clamp(up, -1.0, 1.0)));
  o = vec4(tone(c), vC.a * smoothstep(0.0, 0.45, e));
}
