#include "common.glsl"
in vec4 vC; in float vR; out vec4 o; uniform highp sampler2D uDepth; uniform vec2 uLens;   // depths behind the dust and the lens as in pond.frag.glsl; uLens 0: not at hand
void main(){
  vec2 p = gl_PointCoord * 2.0 - 1.0; float a = vC.a * smoothstep(1.0, 0.2, dot(p, p));
  if (uLens.y != 0.0) a *= clamp((uLens.y / (texelFetch(uDepth, ivec2(gl_FragCoord.xy), 0).r * 2.0 - 1.0 + uLens.x) - 1.0 / gl_FragCoord.w) / (0.7 * vR), 0.0, 1.0);   // it ends softly at the ground, not in a straight line
  o = vec4(vC.rgb, a);
}
