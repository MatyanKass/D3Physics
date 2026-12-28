// The pond. The physics gives height, depth and current of every cell, and how much air is in the water, foam on it and
// how wet the ground is; everything here only shows that. Three small passes prepare it on the card:
//   uFill  height (carried a cell on into the dry), ground, air, foam      uGo  how far the water has carried two patterns
//   uWave  slope of the smoothed height, height, speed                     uTile  bubbles, lace and ripples, painted once
// A pattern is carried along for two seconds and starts anew while the other one covers for it: it never tears.
#include "common.glsl"
uniform highp sampler2D uField, uBed, uGo; uniform sampler2D uLook; uniform vec4 uStep; uniform vec2 uKeep; in vec2 uv;
layout(location=0) out vec4 oFill; layout(location=1) out vec4 oGo;
ivec2 N; vec4 at(ivec2 c){ return texelFetch(uField, clamp(c, ivec2(0), N - 1), 0); }
void main(){
  N = textureSize(uField, 0); ivec2 c = ivec2(gl_FragCoord.xy); vec4 m = at(c); float bed = texelFetch(uBed, c, 0).r, y = m.r; vec4 look = texelFetch(uLook, c, 0); vec2 v = m.ba;
  if (m.g <= 0.002) { float s = 0.0, k = 0.0, most = 0.0; vec4 l = vec4(0.0); vec2 w = vec2(0.0);
    for (int j = -1; j <= 1; ++j) for (int i = -1; i <= 1; ++i) { ivec2 q = c + ivec2(i, j); vec4 t = at(q); if (t.g > 0.002) { float g = (i * j == 0 ? 2.0 : 1.0) * (t.g > 0.03 ? 1.0 : 0.01); most = max(most, t.g); s += g * t.r; k += g; l += g * texelFetch(uLook, clamp(q, ivec2(0), N - 1), 0); w += g * t.ba; } }
    bool stone = m.r > bed + 0.04;
    // standing water goes on level into the stone, whose outline then ends it; a film on its flank does not hang in the air.
    // Deep in the stone the water at rest: what lay a metre below pulled the smoothed edge down cell by cell
    y = k > 0.0 ? min(s / k, stone ? m.r + (most > 0.03 ? 0.5 : -0.02) : bed + 0.004) : stone ? max(bed - 0.05, uStep.w) : bed - 0.05; if (k > 0.0) { v = w / k; if (stone) look = l / k; } else if (stone) look = vec4(0.0); }
  else if (m.r - m.g > bed + 0.04) bed = m.r - m.g; // a film that runs over a stone
  oFill = vec4(y - uStep.w, bed - uStep.w, look.r * look.r * 0.25, look.g);
  // where was this water a moment ago
  vec2 back = uv - v * uStep.x * uStep.y; vec4 g = texture(uGo, back) + vec4(v, v) * uStep.x; oGo = g * uKeep.xxyy;
}
