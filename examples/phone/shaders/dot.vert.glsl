#include "common.glsl"
layout(location=0) in vec4 aP; layout(location=1) in vec4 aC; uniform mat4 uMat; uniform float uH; out vec4 vC; flat out float vPx; void main(){ vC = aC; gl_Position = uMat * vec4(aP.xyz, 1.0); gl_PointSize = clamp(uH * aP.w / gl_Position.w, 1.0, 300.0); vPx = 2.0 / gl_PointSize; }
