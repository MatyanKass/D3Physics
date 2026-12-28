#include "common.glsl"
layout(location=0) in vec4 aPos; layout(location=1) in vec4 aNor; layout(location=2) in vec2 aUv;
layout(location=3) in vec4 iPos; layout(location=4) in vec4 iRot; layout(location=5) in vec4 iTint; layout(location=6) in vec4 iLamps;
uniform mat4 uMat; uniform vec4 uUnpack;   // iPos.w: size, negative: mirrored left to right
out vec3 vP, vN; out vec2 vUv; out float vAo; flat out vec4 fTint, fLamps, fRot, fAt;
void main(){
  vec3 side = vec3(sign(iPos.w), 1.0, 1.0);
  vP = iPos.xyz + turn(iRot, (uUnpack.xyz + aPos.xyz * uUnpack.w) * side * abs(iPos.w)); vN = turn(iRot, aNor.xyz * side);
  vUv = aUv * 16.0; vAo = aPos.w; fTint = iTint; fLamps = iLamps; fRot = iRot; fAt = iPos;
  gl_Position = uMat * vec4(vP, 1.0);
}
