#include "common.glsl"
in vec2 vQ; in vec2 vS; in vec2 vM; in vec3 vP; in float vG; flat in vec4 fA; flat in vec4 fB; out vec4 o; uniform highp sampler2D uDepth, uBelow; uniform sampler2D uTile; uniform vec3 uEye; uniform vec4 uLens; uniform float uGain, uPass, uLevel; uniform int uQ; // near, far of the camera, field pixels to texture
// What a piece breaks into, without the cells of a net: drops of a few cm (the round dots of the tile) in clumps of a finer
// unrest. Both lie in metres of the piece itself, so that one that grows has more drops, not larger ones. 0 to 1.
float grain(vec2 s, vec2 m){ float drop = texture(uTile, s).g, clump = uQ > 0 ? texture(uTile, m).a + texture(uTile, m * 2.7 + 0.37).a - 1.0 : 1.8 * texture(uTile, m * 2.7 + 0.37).a - 0.9; return clamp(0.30 + 1.1 * clump + 0.75 * drop, 0.0, 1.0); }
void main(){ // x: m of water that scatters (counted as droplets of 1.8 mm), y: m of clear water, z: haze, below 0 shade, w: nearness
  float s = 1.0 - dot(vQ, vQ); if (s <= 0.0) discard; s *= s;
  float z = texture(uDepth, gl_FragCoord.xy * uLens.zw).r * 2.0 - 1.0, wall = 2.0 * uLens.x * uLens.y / (uLens.y + uLens.x - z * (uLens.y - uLens.x)), here = 1.0 / gl_FragCoord.w;
  if (uPass > 1.5) { // on the water, wherever its surface is seen
    if (abs(texture(uBelow, gl_FragCoord.xy * uLens.zw).r * 2.0 - 1.0 - z) < 1e-6) discard;   // no water there: a deck, a lid
    float y = uEye.y + (vP.y - uEye.y) * wall / here, t = s * fA.x * (fA.z > 0.5 ? 1.0 : 200.0) * smoothstep(0.32, 0.14, abs(y - uLevel)); if (uPass < 2.5 && wall < here - 1.5) discard;
    o = vec4(0.0, 0.0, uPass > 2.5 ? 0.03 * t * pow(1.0 - abs(uEye.y - y) / length(vec3(uEye.x - vP.x, uEye.y - y, uEye.z - vP.z)), 4.0) * (0.4 + 1.2 * texture(uTile, vP.xz * 0.7).a) /* as much as the water mirrors at that angle */ : -0.8 * t, 0.0); return; }
  float front = smoothstep(-0.03, 0.05 + 0.3 * fA.z, wall - here); if (front <= 0.0) discard;
  float t = s * fA.x * front * smoothstep(-0.03, 0.0, vG);
  if (fA.z > 0.5) { o = vec4(0.0, 0.0, t * (uQ > 0 ? 0.3 + 1.4 * texture(uTile, vQ * 0.12 + fB.x * vec2(7.31, 3.17)).a : 1.0), 0.0); return; }
  float white = 1.0;
  if (fB.y > 0.5) { // a sheet: glassy, wrinkled along its flight; then holes that eat it up, and what is left between them is torn water
    float whole = t, thick = smoothstep(0.012, 0.05, fA.x) * step(1.5, fB.y); // centimetres of water pour as one body, whatever its age
    vec4 n = texture(uTile, vS * vec2(3.4, 0.9)); float solid = n.r;
    if (uQ > 0) { vec4 m = texture(uTile, vS * vec2(8.7, 2.3) + 0.37); solid = 0.42 * n.r + 0.38 * m.r + 0.2 * n.a; }
    float torn = max(smoothstep(0.15, 0.55, fB.z), 1.0 - smoothstep(0.002, 0.012, fA.x)); // grown past what its water covers: grain, not a net with holes
    if (torn > 0.0) solid = mix(solid, grain(vM * vec2(1.1, 2.0), vM * vec2(2.3, 6.1) + 0.13), torn);
    float gone = mix(-0.25, 0.60, fB.z) + 0.9 * (1.0 - smoothstep(0.0, 0.45, s)); /* its rim is eaten first, unless the next piece lies over it */ t *= smoothstep(gone, gone + 0.24, solid) * (0.35 + 1.7 * solid);
    t *= mix(1.0, 1.8 * smoothstep(0.40, 0.68, texture(uTile, vS * vec2(7.3, 2.1) + 0.61).r + 0.30 * s - 0.20 * fB.z), clamp(0.45 + 1.2 * fB.z, 0.0, 1.0)); // as it tears it turns to grain, never a smooth patch
    t *= 1.0 - (uQ > 0 ? 0.8 : 0.2) * smoothstep(0.15, 0.55, fB.z) * (1.0 - smoothstep(0.002, 0.012, fA.x)); // torn and thin: it is single drops now (mote.vert), little is left here
    float strand = 0.6 * texture(uTile, vS * vec2(5.0, 0.45) + 0.13).r + 0.4 * texture(uTile, vS * vec2(13.0, 0.9) + 0.57).r;   // the fall draws a lip of water out into strands, a finger apart
    whole *= smoothstep(0.52, 0.86, 0.55 * s + strand * (1.0 - 0.25 * s) - 0.25 * fB.z) * smoothstep(0.0, 0.35, s) * (0.25 + 1.5 * strand);
    white = mix(white, 0.10 + 0.8 * fB.z * smoothstep(0.35, 0.7, strand), thick); t = mix(t, whole, thick); t *= 1.0 + 0.6 * fA.w * (1.0 - thick); // what only runs down is clear, no scraps
    white = clamp(0.04 + 1.1 * fB.z * fB.z + 0.4 * fA.y + 0.35 * fB.z * solid, 0.0, 1.0);
    white = clamp(white + 0.45 * smoothstep(0.42, 0.72, texture(uTile, vS * vec2(6.0, 1.1) + 0.21).r), 0.0, 1.0) * (1.0 + 0.7 * fA.w); // white threads and ridges along the flight in the glass; fewer where it only runs out
  } else { // droplets too many to draw: grain, and a ragged edge
    if (fA.w > 0.5) t *= 0.22 + 0.78 * fA.y;   // slow clear water hides little: it is the single drops of mote.vert
    vec4 n = texture(uTile, vS * 1.3); float full = smoothstep(0.004, 0.02, fA.x), fine = grain(vM * vec2(1.0, 1.7) + 0.29, vM * vec2(1.5, 4.6) + 0.41); // drops and the holes between them, drawn out along the flight, never wool
    t *= smoothstep(0.43, 0.60, fine + (0.30 - 0.22 * fB.z) * s + 0.06 * full - 0.05 * fB.z) * 1.9 * smoothstep(0.10, 0.55, sqrt(s) + 2.2 * (n.a - 0.5) + 1.2 * (fine - 0.5)) * 0.75;
    t *= 1.0 - (uQ > 0 ? 0.65 : 0.15) * smoothstep(0.3, 1.0, fB.z) * (1.0 - smoothstep(0.002, 0.012, fA.x)); // come apart and thin: single drops now (mote.vert)
  }
  float air = white * 0.0016 * (1.0 - exp(-t / 0.0016));   // the air is in its skin: a thicker sheet is not whiter
  if (fB.y < 0.5) { float w = fA.w > 0.5 ? 0.12 + 0.88 * fA.y : 1.0; air = 0.004 * (1.0 - exp(-t / 0.004)) * w; t *= 1.0 - w; } else t -= air;   // slow water without bubbles is clear
  o = vec4(air, t, 0.0, 0.0) * uGain; o.a = 1.0 / max(here, 1.0);
}
