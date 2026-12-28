// Burning gas on the graphics chip (examples/phone/live_fire.h says in which order these passes run). A box of cells is laid
// flat into a picture, slice beside slice, so that one draw goes over all of it. Units: m, s, K; pressure in m/s (a step of it
// from cell to cell is a change of speed). For the picture only: nothing of it goes back into the physics.
#include "common.glsl"
precision highp sampler3D;
uniform sampler3D uNoise;
uniform vec4 uP[9];          // 0 cells x y z, slices in a row; 1 corner of the box m, edge of a cell m; 2 cells that the box has moved since the last step, s of the step;
                             // 3 wind at 10 m, time s; 4 soot made, soot burnt 1/s, cooling K/s, heat of the flame K; 5 ground m, K of the air, solids, sources; 6 front of a blast: middle, radius m; 7 its thickness m, speed of the gas m/s, how fast gas may swell 1/s, 0: as a fire, under 0: how fast the fire itself moves m/s, how heavy its dust is; 8 of the pass, .w: edge of a cell now to that of the step before
uniform sampler2D uT0, uT1, uT2, uT3;
#define CELLS ivec3(uP[0].xyz)
#define COLS int(uP[0].w)
const float ZST = 0.065;     // share of fuel for which there is just enough air
ivec2 on(ivec3 c, ivec3 n){ return ivec2(c.x + (c.z % COLS) * n.x, c.y + (c.z / COLS) * n.y); }
ivec3 cellAt(ivec3 n){ ivec2 g = ivec2(gl_FragCoord.xy), t = g / n.xy; return ivec3(g - t * n.xy, t.y * COLS + t.x); }
bool within(ivec3 c, ivec3 n){ return all(greaterThanEqual(c, ivec3(0))) && all(lessThan(c, n)); }
vec4 cellOf(sampler2D t, ivec3 c, ivec3 n){ return texelFetch(t, on(clamp(c, ivec3(0), n - 1), n), 0); }
vec4 field(sampler2D t, vec3 p, vec3 n){   // p in cells, 0.5 the middle of the first; between eight cells
  p = clamp(p, vec3(0.5), n - 0.5); float z = p.z - 0.5, k = floor(z), c = uP[0].w; vec2 s = 1.0 / vec2(textureSize(t, 0));
  float k1 = min(k + 1.0, n.z - 1.0);
  vec2 a = vec2(mod(k, c), floor(k / c)) * n.xy, b = vec2(mod(k1, c), floor(k1 / c)) * n.xy;
  return mix(textureLod(t, (a + p.xy) * s, 0.0), textureLod(t, (b + p.xy) * s, 0.0), z - k);
}
bool beyond(vec3 p, vec3 n){ return any(lessThan(p.xz, vec2(0.0))) || any(greaterThan(p, n)); }
vec3 windAt(float y){ return uP[3].xyz * pow(clamp((y - uP[5].x) / 10.0, 0.002, 2.0), 0.14); }
// K above the air of a mixture that has lost no heat
float rise(float z){ float f = z / ZST; return uP[4].w * (f <= 1.0 ? f * (2.0 - f) * 0.5 + f * 0.5 : max((1.0 - z) / (1.0 - ZST) * 0.22, 1.0 / (1.0 + 0.42 * (f - 1.0) + 0.10 * (f - 1.0) * (f - 1.0)))); }
// Velocity uV (cells twice as wide) at x, in cells of what burns, with the eddies that it is too coarse for: as strong as the gas turns there (.w).
vec3 gasAt(sampler2D uV, vec3 x, vec3 n){
  vec4 v = field(uV, x * 0.5, n * 0.5); if (v.w < 0.02) return v.xyz;
  float dx = uP[1].w, a = 0.25 / (dx * 5.0), e = 0.06, t = uP[3].w; vec3 w = uP[1].xyz + x * dx - vec3(uP[3].x * 0.5, 2.2, uP[3].z * 0.5) * t; w = w * a;
  vec3 A = textureLod(uNoise, w, 0.0).rba, X = textureLod(uNoise, w + vec3(e, 0.0, 0.0), 0.0).rba - A, Y = textureLod(uNoise, w + vec3(0.0, e, 0.0), 0.0).rba - A, Z = textureLod(uNoise, w + vec3(0.0, 0.0, e), 0.0).rba - A;
  return v.xyz + v.w * vec3(Y.z - Z.y, Z.x - X.z, X.y - Y.x) * 4.0;
}
