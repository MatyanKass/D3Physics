// Balls of hot air that bend what is seen through them (fire_haze.h), as cards that face the eye.
#include "common.glsl"
uniform mat4 uMat; uniform vec3 uEye, uS, uU;   // unit vectors to the right and up
uniform vec4 uBall[80];                          // two each: middle, radius m; bend rad, scroll, seed, spare
out vec2 vC; flat out vec4 vB; flat out float vFar;
void main(){
  vec4 b = uBall[gl_InstanceID * 2]; vB = uBall[gl_InstanceID * 2 + 1];
  vC = vec2(float(gl_VertexID & 1), float(gl_VertexID >> 1)) * 2.0 - 1.0; vFar = length(b.xyz - uEye);
  gl_Position = uMat * vec4(b.xyz + (uS * vC.x + uU * vC.y) * b.w, 1.0);
}
