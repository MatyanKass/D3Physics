#include "common.glsl"
#include "basin.glsl"
// The liquid in the bed of a car: a mesh from the middle of the hollow, in its axes (LiquidMesh), drawn where uB puts that.
layout(location=0) in vec3 aPos; layout(location=1) in vec3 aNor; layout(location=2) in vec3 aVel; layout(location=3) in float aThick;
uniform mat4 uMat; uniform float uBack; out vec3 vP, vL, vN, vV; out float vThick;
void main(){
  vec3 h = uB[2].xyz; vL = aPos + aVel * uBack; float below = smoothstep(0.02, -0.02, vL.y - uB[4].w);   // the mesh ends half a cell within the walls
  vL.xz = mix(vL.xz, clamp(vL.xz, -h.xz, h.xz), below); vL.y = max(vL.y, 0.002 - h.y);
  vP = uB[0].xyz + turn(uB[1], vL); vN = turn(uB[1], aNor); vV = aVel; vThick = aThick; gl_Position = uMat * vec4(vP, 1.0);
}
