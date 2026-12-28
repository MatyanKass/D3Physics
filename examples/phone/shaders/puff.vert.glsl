// One parcel of hot gas, smoke or dust: a square that covers its ragged ball as seen from the eye.
#include "common.glsl"
layout(location=0) in vec4 aP;   // place, radius
layout(location=1) in vec4 aV;   // velocity, temperature K
layout(location=2) in vec4 aL;   // extinction 1/m, flame 0..1, sunlight 0..1, age s
layout(location=3) in vec4 aB;   // seed, kind (0 fireball, 1 smoke, 2 dust), fade, spare
uniform mat4 uMat; uniform vec3 uEye; uniform float uBack;   // s: between the steps
out vec3 vW; flat out vec4 vP, vL, vB; flat out float vT;
void main(){
  vec3 c = aP.xyz + aV.xyz * uBack; float r = aP.w, big = r * 1.3;
  vec2 q = vec2(float(gl_VertexID & 1), float(gl_VertexID >> 1)) * 2.0 - 1.0;
  vec3 to = c - uEye; float d = length(to);
  vP = vec4(c, r); vL = aL; vB = aB; vT = aV.w;
  vec3 f = to / max(d, 1e-4), s = normalize(cross(f, abs(f.y) > 0.99 ? vec3(1, 0, 0) : vec3(0, 1, 0))), u = cross(s, f);
  if (d < big * 1.25) {   // the eye is in it or by it: the whole picture
      gl_Position = vec4(q, 0.0, 1.0);
    mat4 m = inverse(uMat); vec4 w = m * vec4(q, 0.0, 1.0); vW = w.xyz / w.w; return;
  }
  float h = big * d / sqrt(d * d - big * big);
  vW = c + (s * q.x + u * q.y) * h;
  gl_Position = uMat * vec4(vW, 1.0);
  gl_Position.z = min(gl_Position.z, gl_Position.w * 0.9999);
}
