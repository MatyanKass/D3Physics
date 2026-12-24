#include "common.glsl"
#include "sky.glsl"
in vec2 uv; uniform vec3 uF, uS, uU; out vec4 o; void main(){ vec2 p = uv * 2.0 - 1.0; o = vec4(tone(sky(normalize(uF + uS * p.x + uU * p.y))), 1.0); }
