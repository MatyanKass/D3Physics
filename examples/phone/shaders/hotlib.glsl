// Fire, smoke and the air around them, shared by the passes of the hot field. Radiance is linear, in the units of
// light.glsl (the sun is about 1.5), and tone() of common.glsl turns it into the picture.
// What is physics here and what is drawn by taste: the colour and brightness of hot soot follow Planck's law (the table
// uBB); how much light a flame gives per metre, its temperatures, the noise that shapes it and the shimmer are chosen
// by eye.
#include "common.glsl"
#include "sky.glsl"
precision highp sampler3D;
uniform sampler3D uNoise;                 // 32^3, tiles: smooth, billows, smooth, fine; one tile has 4 large cells
uniform sampler2D uBB;                    // black body, 700 .. 2600 K: linear sRGB, luminance 0.8 at 1500 K
uniform highp sampler2D uDepth;           // of the scene
uniform vec4 uLens;                       // near, far, 1 / width and 1 / height of the target
uniform vec3 uEye, uAhead;
uniform int uDirect;                      // 1: no float targets, straight into the picture
uniform vec4 uHotAt[4], uHotCol[4]; uniform int uHots;   // lights of the fires: place, strength; colour, radius^2
uniform float uPix;                       // one dot of the field across, at 1 m of distance
// The mip level of the noise for a sample that is `scale` tiles of noise to a metre, seen from `far` m: detail finer
// than the field can hold is averaged away before it is sampled, else it breaks up into squares as the field is enlarged.
float noiseLod(float scale, float far){ return log2(max(uPix * far * scale * 32.0 * 1.4, 1.0)); }
vec3 blackbody(float t){ return texture(uBB, vec2((t - 700.0) / 1900.0 * (255.0 / 256.0) + 0.5 / 256.0, 0.5)).rgb; }
// Bright fire as a camera takes it: its colours are not quite apart, so what is far too bright for it ends white, not yellow.
// By eye, after films of real fires.
vec3 camera(vec3 c){ return vec3(c.r, c.g * 0.72, c.b + 0.11 * pow(max(c.g, 0.0), 1.9)); }
// how far along a ray the scene is, at this pixel of the target
float sceneFar(vec3 rd){
  float d = texture(uDepth, gl_FragCoord.xy * uLens.zw).r, z = 2.0 * uLens.x * uLens.y / (uLens.y + uLens.x - (2.0 * d - 1.0) * (uLens.y - uLens.x));
  return d >= 1.0 ? 1e5 : z / max(dot(rd, uAhead), 0.05);
}
// light of the fires on a small body of smoke at p; it has no side of its own
vec3 glowAround(vec3 p){
  vec3 c = vec3(0.0);
  for (int i = 0; i < uHots; i++) { vec3 t = uHotAt[i].xyz - p; c += uHotCol[i].rgb * uHotAt[i].w / (0.4 + dot(t, t) + 3.0 * uHotCol[i].a); }
  return c;
}
// without a float target the mixing happens after tone mapping: very hot light is held back, green half way between
// keeping its own hue (all orange, no yellow core) and keeping its full strength (olive where it mixes with black soot)
vec3 capped(vec3 c){ float k = min(1.0, 2.1 / max(c.r, 1e-3)); return vec3(c.r * k, mix(c.g * k, min(c.g, 1.15), 0.5), c.b * k); }
// what the pass writes: light added and share of the light behind that gets through
vec4 hotOut(vec3 light, float cover){
  if (uDirect == 1) return vec4(tone(capped(light / max(cover, 0.02))), cover);
  return vec4(light, 1.0 - cover);
}
