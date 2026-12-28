// A glowing bit: a short thin streak, added to the picture.
#include "common.glsl"
#include "sky.glsl"
uniform sampler2D uBB;
in vec2 vQ; flat in float vT, vGain; out vec4 o;
void main(){
  vec3 c = texture(uBB, vec2((vT - 700.0) / 1900.0 * (255.0 / 256.0) + 0.5 / 256.0, 0.5)).rgb;
  c = c * 2.2 + vec3(0.25, 0.09, 0.02);
  o = vec4(tone(c) * vGain * (1.0 - vQ.y * vQ.y) * smoothstep(0.0, 0.7, vQ.x) * smoothstep(1.0, 0.85, vQ.x), 0.0);   // bright head, fading tail
}
