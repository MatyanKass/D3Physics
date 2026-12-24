#include "common.glsl"
#include "light.glsl"
#include "ground.glsl"
in vec3 vP, vN; in vec2 vR; out vec4 o;
void main(){ float detail = exp(-length(vP - uEye) * 0.03); o = vec4(tone(lit(groundColor(vP, vR, detail), vP, normalize(vN), 0.04, 0.02)), 1.0); }
