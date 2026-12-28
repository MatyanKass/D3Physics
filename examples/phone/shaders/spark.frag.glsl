// A glowing bit: a short thin streak, added to the picture.
#include "common.glsl"
#include "sky.glsl"
uniform sampler2D uBB; uniform highp sampler2D uDepth;
uniform vec3 uOwn;   // 1 / size of the picture, and 1 if the depths of what is solid are tested here (glass wrote its own)
in vec2 vQ; flat in float vT, vGain, vClod; uniform vec3 uSoil; out vec4 o;
void main(){
  if (uOwn.z > 0.5 && gl_FragCoord.z > texture(uDepth, gl_FragCoord.xy * uOwn.xy).r) discard;
  if (vClod > 0.5) { float a = min(vGain, 1.0) * smoothstep(1.0, 0.5, abs(vQ.y)) * smoothstep(0.0, 0.3, vQ.x) * smoothstep(1.0, 0.7, vQ.x); o = vec4(tone(uSoil * 0.35) * a, a); return; }
  vec3 c = texture(uBB, vec2((vT - 700.0) / 1900.0 * (255.0 / 256.0) + 0.5 / 256.0, 0.5)).rgb;
  c = c * 2.2 + vec3(0.25, 0.09, 0.02);
  o = vec4(tone(c) * vGain * (1.0 - vQ.y * vQ.y) * smoothstep(0.0, 0.7, vQ.x) * smoothstep(1.0, 0.85, vQ.x), 0.0);   // bright head, fading tail
}
