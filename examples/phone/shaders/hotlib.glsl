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
vec3 blackbody(float t){ return texture(uBB, vec2((t - 700.0) / 1900.0 * (255.0 / 256.0) + 0.5 / 256.0, 0.5)).rgb; }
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
// without a float target the mixing happens after tone mapping: very hot light is held back at its own hue, else yellow
// mixed with black soot turns olive
vec3 capped(vec3 c){ c *= min(1.0, 1.9 / max(c.r, 1e-3)); c.g *= mix(1.0, 0.55, smoothstep(0.8, 1.8, c.r)); return c; }
// what the pass writes: light added and share of the light behind that gets through
vec4 hotOut(vec3 light, float cover){
  if (uDirect == 1) return vec4(tone(capped(light / max(cover, 0.02))), cover);
  return vec4(light, 1.0 - cover);
}
