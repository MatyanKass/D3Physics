#include "common.glsl"
layout(location=0) in vec4 aP; layout(location=1) in vec4 aC; uniform mat4 uMat; uniform float uH; out vec4 vC; out float vR; void main(){ vC = aC; vR = max(aP.w, 0.02); gl_Position = uMat * vec4(aP.xyz, 1.0); gl_PointSize = clamp(uH * aP.w / gl_Position.w, 1.0, 300.0); }
