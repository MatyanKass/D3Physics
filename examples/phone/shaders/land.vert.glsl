#include "common.glsl"
layout(location=0) in vec3 aPos; layout(location=1) in vec3 aNor; layout(location=2) in vec2 aRoad; uniform mat4 uMat; out vec3 vP, vN; out vec2 vR; void main(){ vP = aPos; vN = aNor; vR = aRoad; gl_Position = uMat * vec4(aPos, 1.0); }
