#include "common.glsl"
layout(location=0) in vec4 aP; layout(location=1) in vec4 aC; uniform mat4 uMat; uniform float uH; out vec4 vC; out float vR;
uniform vec4 uVes[100]; uniform highp ivec2 uIn; out highp vec3 vAt; flat out highp vec3 vSide, vUp; flat out int vNear;   // see hollows.glsl
void main(){
  vC = aC; vR = max(aP.w, 0.02); gl_Position = uMat * vec4(aP.xyz, 1.0); gl_PointSize = clamp(uH * aP.w / gl_Position.w, 1.0, 300.0);
  // Where its picture stands in the world: smoke of a tyre is round the car, not in its bed or its cab.
  float r = gl_PointSize * gl_Position.w / uH; vAt = aP.xyz; vNear = 0;
  vSide = normalize(vec3(uMat[0][0], uMat[1][0], uMat[2][0])) * r; vUp = normalize(vec3(uMat[0][1], uMat[1][1], uMat[2][1])) * r;
  for (int i = 0; i < uIn.x; ++i) if (distance(aP.xyz, uVes[i * 5].xyz) < length(uVes[i * 5 + 2].xyz) * max(1.0, max(uVes[i * 5].w, uVes[i * 5 + 2].w)) + r) vNear |= 1 << i;
}
