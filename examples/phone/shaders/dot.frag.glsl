#include "common.glsl"
in vec4 vC; out vec4 o;
void main(){ vec2 p = gl_PointCoord * 2.0 - 1.0; o = vec4(vC.rgb, vC.a * smoothstep(1.0, 0.2, dot(p, p))); }
