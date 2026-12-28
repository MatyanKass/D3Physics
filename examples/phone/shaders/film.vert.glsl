// A film of fire on a card that stands in the scene (examples/phone/film.h; where cards stand: fire_cards.h).
#include "common.glsl"
uniform mat4 uMat; uniform vec3 uEye, uAhead;
uniform vec4 uFoot;   // middle of the foot m; strength
uniform vec4 uAxis;   // across the card, unit; width of the film m
uniform vec4 uUp;     // from the foot to the upper edge m; where the foot is, share of the width
uniform vec4 uFrame;  // the two frames, how far between them, how much lower the near rim of the bed is seen (share of the height)
out vec2 vAt; out vec3 vW;
void main(){
  vAt = vec2(float(gl_VertexID & 1), mix(-uFrame.w, 1.0, float(gl_VertexID >> 1)));
  vW = uFoot.xyz + uAxis.xyz * uAxis.w * (vAt.x - uUp.w) + uUp.xyz * vAt.y;
  gl_Position = uMat * vec4(vW, 1.0);
}
