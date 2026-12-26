#include "common.glsl"
// The surface of a LiquidZone: place, normal out of the water, speed of the water, metres of water behind it.
layout(location=0) in vec3 aPos; layout(location=1) in vec3 aNor; layout(location=2) in vec3 aVel; layout(location=3) in float aThick;
uniform mat4 uMat; uniform float uBack; out vec3 vP, vN, vV; out float vThick;   // uBack: s, from the step to the moment shown
void main(){ vP = aPos + aVel * uBack; vN = aNor; vV = aVel; vThick = aThick; gl_Position = uMat * vec4(vP, 1.0); }
