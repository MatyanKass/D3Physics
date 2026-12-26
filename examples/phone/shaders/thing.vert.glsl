#include "common.glsl"
layout(location=0) in vec3 aPos; layout(location=1) in vec3 aNor; layout(location=2) in float aEx;
layout(location=3) in vec3 iPos; layout(location=4) in vec4 iRot; layout(location=5) in vec3 iScale; layout(location=6) in vec2 iLook;
uniform mat4 uMat; uniform float uCap;
out vec3 vP, vN, vL; out float vEx; flat out vec4 fRot; flat out vec3 fPos, fScale; flat out vec2 fLook;
void main(){
  vec3 l = uCap > 0.5 ? aPos * iScale.x + vec3(0.0, aEx * iScale.y, 0.0) : aPos * iScale;
  vec3 n = uCap > 0.5 ? aNor : normalize(aNor / iScale);
  vL = l; vEx = uCap > 0.5 ? 0.0 : aEx; vP = iPos + turn(iRot, l); vN = turn(iRot, n);
  fRot = iRot; fPos = iPos; fScale = iScale; fLook = iLook;
  gl_Position = uMat * vec4(vP, 1.0);
}
