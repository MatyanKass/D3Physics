#include "common.glsl"
in vec2 vQ; in vec2 vS; in vec3 vP; flat in vec4 fA; flat in vec4 fB; out vec4 o; uniform highp sampler2D uDepth; uniform sampler2D uTile; uniform vec3 uEye; uniform vec4 uLens; uniform float uGain, uPass, uLevel; uniform int uQ; // near, far of the camera, field pixels to texture
void main(){ // x: m of water that scatters (counted as droplets of 1.8 mm), y: m of clear water, z: haze, below 0 shade, w: nearness
  float s = 1.0 - dot(vQ, vQ); if (s <= 0.0) discard; s *= s;
  float z = texture(uDepth, gl_FragCoord.xy * uLens.zw).r * 2.0 - 1.0, wall = 2.0 * uLens.x * uLens.y / (uLens.y + uLens.x - z * (uLens.y - uLens.x)), here = 1.0 / gl_FragCoord.w;
  if (uPass > 1.5) { // on the water, wherever its surface is seen
    float y = uEye.y + (vP.y - uEye.y) * wall / here, t = s * fA.x * (fA.z > 0.5 ? 1.0 : 200.0) * smoothstep(0.32, 0.14, abs(y - uLevel)); if (uPass < 2.5 && wall < here - 1.5) discard;
    o = vec4(0.0, 0.0, uPass > 2.5 ? 0.05 * t : -0.8 * t, 0.0); return; }
  float front = smoothstep(-0.03, 0.05 + 0.3 * fA.z, wall - here); if (front <= 0.0) discard;
  float t = s * fA.x * front;
  if (fA.z > 0.5) { o = vec4(0.0, 0.0, t * (uQ > 0 ? 0.3 + 1.4 * texture(uTile, vQ * 0.12 + fB.x * vec2(7.31, 3.17)).a : 1.0), 0.0); return; }
  float white = 1.0;
  if (fB.y > 0.5) { // a sheet: glassy, wrinkled along its flight; then holes that eat it up, and what is left between them is torn water
    vec4 n = texture(uTile, vS * vec2(1.9, 0.7)); float solid = n.r;
    if (uQ > 0) { vec4 m = texture(uTile, vS * vec2(4.3, 1.9) + 0.37); solid = 0.42 * n.r + 0.38 * m.r + 0.2 * n.a; }
    float gone = mix(-0.25, 0.60, fB.z) + 0.9 * (1.0 - smoothstep(0.0, 0.45, s)); /* its rim is eaten first, unless the next piece lies over it */ t *= smoothstep(gone, gone + 0.14, solid) * (0.35 + 1.7 * solid);
    t *= mix(1.0, 1.8 * smoothstep(0.42, 0.60, texture(uTile, vS * vec2(3.4, 1.7) + 0.61).r + 0.30 * s - 0.20 * fB.z), clamp(0.45 + 1.2 * fB.z, 0.0, 1.0)); // as it tears it turns to grain, never a smooth patch
    white = clamp(0.04 + 1.1 * fB.z * fB.z + 0.4 * fA.y + 0.35 * fB.z * solid, 0.0, 1.0);
    white = clamp(white + 0.45 * smoothstep(0.42, 0.72, texture(uTile, vS * vec2(6.0, 1.1) + 0.21).r), 0.0, 1.0); // white threads and ridges along the flight in the glass
  } else { // droplets too many to draw: grain, and a ragged edge
    vec2 q = vQ * 0.5 + fB.x * vec2(7.31, 3.17); vec4 n = texture(uTile, vS * 1.3); float full = smoothstep(0.004, 0.02, fA.x), grain = texture(uTile, vS * 2.1 + 0.41).r; if (uQ > 0) grain = 0.45 * grain + 0.55 * texture(uTile, q).r; // drops and the holes between them, never wool: some grain in metres, some as large as the cloud
    t *= smoothstep(0.43, 0.60, grain + (0.30 - 0.22 * fB.z) * s + 0.06 * full - 0.05 * fB.z) * 1.9 * smoothstep(0.10, 0.55, sqrt(s) + 2.2 * (n.a - 0.5) + 1.2 * (grain - 0.5)) * 0.75;
  }
  o = vec4(t * white, t * (1.0 - white), 0.0, 0.0) * uGain; o.a = 1.0 / max(here, 1.0);
}
