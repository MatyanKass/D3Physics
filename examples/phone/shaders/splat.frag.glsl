#include "common.glsl"
in vec2 vQ; flat in vec4 fA; flat in vec4 fB; out vec4 o; uniform highp sampler2D uDepth; uniform sampler2D uTile; uniform vec4 uLens; uniform int uQ; // near, far of the camera, field pixels to texture
void main(){
  float s = 1.0 - dot(vQ, vQ); if (s <= 0.0) discard;
  float z = texture(uDepth, gl_FragCoord.xy * uLens.zw).r * 2.0 - 1.0, wall = 2.0 * uLens.x * uLens.y / (uLens.y + uLens.x - z * (uLens.y - uLens.x)), here = 1.0 / gl_FragCoord.w;
  float front = smoothstep(-0.02, 0.03 + 0.25 * fA.z, wall - here); if (front <= 0.0) discard;
  vec4 n = uQ > 0 ? texture(uTile, vec2(vQ.x, vQ.y * fB.y) * mix(0.075, 0.045, fA.w) + fB.x * vec2(7.31, 3.17)) : vec4(0.5); float t;
  if (fA.z > 0.5) t = 3.0 * s * s * fA.x * front * (0.5 + n.a);
  else { // no smooth egg: threads and holes, the same for as long as it lives, and the more torn the more alone it is
    float torn = mix(0.85, 0.32, fA.w); s = max(0.0, s - torn * (1.15 - 1.1 * n.r - 0.35 * n.a)); t = 4.5 * s * s * (1.0 + torn) * fA.x * front; }
  o = fA.z > 0.5 ? vec4(0.0, 0.0, t, 0.0) : vec4(t, t * fA.y, 0.0, 1.0 / here);
}
