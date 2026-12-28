#include "common.glsl"
#include "sky.glsl"
flat in vec4 vC; flat in vec4 vS; flat in float vD; out vec4 o;
uniform sampler2D uBehind; uniform vec2 uDots;   // the picture without them; one over the dots of the target
void main(){ // a drop, drawn out along its way; a larger one is a bent thread, bright below and dark above as a lens is
  vec2 q = gl_PointCoord * 2.0 - 1.0; float l = dot(q, vS.xy), w = dot(q, vec2(-vS.y, vS.x)) * vS.z; w += vS.w * (1.5 * sin(l * 3.0 + vS.w * 31.0) + 0.8 * sin(l * 6.7 + vS.w * 57.0));
  float body = max(abs(l) - (1.0 - 1.0 / vS.z), 0.0) * vS.z, e = 1.0 - (body * body + w * w); if (e <= 0.0) discard;
  float up = -q.y * vS.z; vec3 c = vC.rgb * (1.0 + smoothstep(1.2, 3.0, abs(vS.w) * 6.0) * (-0.35 * clamp(up, -1.0, 1.0)));
  if (vD > 0.0) {   // clear water turns what is behind it upside down: the sky below, the ground above, a dark rim, and now and then the glint of the sun
    float low = smoothstep(-0.7, 0.8, q.y); vec2 at = gl_FragCoord.xy * uDots;
    vec3 seen = untone(textureLod(uBehind, clamp(at + vec2(-q.x, 4.0 * q.y) * 0.012, 0.002, 0.998), 0.0).rgb);
    vec3 glass = mix(seen * 0.8, 0.5 * seen + 0.42 * vec3(0.52, 0.60, 0.70), low) * (1.0 - 0.45 * smoothstep(0.35, 0.95, 1.0 - e)) + max(vC.rgb - vec3(1.35), 0.0);
    c = mix(c, glass, vD);
  }
  o = vec4(tone(c), vC.a * smoothstep(0.0, 0.45, e));
}
