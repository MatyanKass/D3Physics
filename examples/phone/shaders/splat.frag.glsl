#include "common.glsl"
in vec2 vQ; in vec2 vS; flat in vec4 fA; flat in vec4 fB; out vec4 o; uniform highp sampler2D uDepth; uniform sampler2D uTile; uniform vec4 uLens; uniform float uGain; uniform int uQ; // near, far of the camera, field pixels to texture
void main(){
  float s = 1.0 - dot(vQ, vQ); if (s <= 0.0) discard; s *= s;
  float z = texture(uDepth, gl_FragCoord.xy * uLens.zw).r * 2.0 - 1.0, wall = 2.0 * uLens.x * uLens.y / (uLens.y + uLens.x - z * (uLens.y - uLens.x)), here = 1.0 / gl_FragCoord.w;
  float front = smoothstep(-0.03, 0.05 + 0.3 * fA.z, wall - here); if (front <= 0.0) discard;
  float t = s * fA.x * front, air = fA.y;
  if (fA.z > 0.5) { o = vec4(0.0, 0.0, t * (uQ > 0 ? 0.5 + texture(uTile, vQ * 0.15 + fB.x * vec2(7.31, 3.17)).a : 1.0), 0.0); return; }
  if (uQ > 0) {
    if (fB.y > 0.5) { // a sheet: ripples drawn out along its flight, then holes that eat it up
      vec4 n = texture(uTile, vS * vec2(1.1, 0.55)), m = texture(uTile, vS * vec2(2.6, 1.7) + 0.37); float solid = 0.45 * n.r + 0.35 * m.r + 0.2 * m.a, gone = mix(-0.30, 0.62, fB.z);
      t *= smoothstep(gone, gone + 0.28, solid) * (0.5 + 1.4 * solid); air = min(1.0, air + 0.55 * fB.z + 0.25 * m.r);
    } else if (fA.w > 0.5) { // a cloud: droplets with gaps, the more of them the thicker
      vec4 a = texture(uTile, vS * 1.1), b = texture(uTile, vS * 0.47 + 0.41); float full = smoothstep(0.004, 0.02, fA.x), rag = smoothstep(0.10, 0.55, sqrt(s) + 1.5 * (0.55 * b.a + 0.45 * a.r - 0.5)); // ragged, no disc
      t *= rag * mix(2.2 * max(1.0 - smoothstep(0.60, 0.85, a.b), 0.8 * a.r * b.r) + 0.15, 1.0, full) * (0.6 + 0.8 * b.a); air = 1.0;
    } else { float n = texture(uTile, vS * 1.4).r; t *= 0.4 + 1.5 * n; air = min(1.0, air + 0.5); }
  } else { air = min(1.0, air + (fB.y > 0.5 ? 0.6 * fB.z : 0.45)); if (fA.w > 0.5) { vec4 n = texture(uTile, vS * 0.7); float b = n.b; t *= smoothstep(0.10, 0.55, sqrt(s) + 1.2 * (n.a - 0.5)) * mix(2.0 * (1.0 - smoothstep(0.55, 0.9, b)) + 0.15, 1.0, smoothstep(0.004, 0.02, fA.x)); } }
  o = vec4(t * uGain, t * air * uGain, 0.0, 1.0 / max(here, 1.0));
}
