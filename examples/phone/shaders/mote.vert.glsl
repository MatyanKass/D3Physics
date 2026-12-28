// The single drops that a cloud of droplets stands for: one point each, no texture. Where a drop is in its cloud comes from a
// hash of the cloud and its own number, so it stays the same drop: it goes outwards as the cloud grows, large ones run ahead
// and fine ones stay behind. Sheets that tear shed theirs from the holes. One instance per cloud, gl_VertexID counts its drops.
#include "common.glsl"
#include "light.glsl"
#include "wall.glsl"
layout(location=0) in vec4 aP; layout(location=1) in vec4 aV; layout(location=2) in vec4 aL; layout(location=3) in vec4 aW; layout(location=4) in vec4 aB; layout(location=5) in vec4 aC;
uniform mat4 uMat; uniform vec3 uVel; uniform float uPx; uniform int uQ; // uPx: dots to a metre at 1 m
flat out vec4 vC; flat out vec4 vS; // light, cover; way on the screen (x, y down), length over width, bend
vec4 rnd(uint n){ uvec4 q = uvec4(n) * uvec4(1597334677u, 3812015801u, 2798796415u, 1979697957u); q = (q ^ (q >> 15u)) * 2246822519u; q ^= q >> 13u; q *= 3266489917u; return vec4(q >> 16u) / 65535.0; }
void main(){
  gl_Position = vec4(2.0, 2.0, 2.0, 1.0); gl_PointSize = 1.0; vC = vS = vec4(0.0);
  float kind = aL.w, torn = kind - 2.0; bool film = kind > 1.5 && kind < 3.5, cloud = kind < 0.5 && aW.x > 0.0; if (kind > 3.5 || (kind > 0.5 && !film)) return;
  if (!film && !cloud && gl_VertexID > 0) return;
  uint id = uint(aL.y * 65535.0) * 64u + uint(gl_VertexID); vec4 a = rnd(id), b = rnd(id + 4194304u);
  vec3 p = aP.xyz; float r = min(aP.w, 0.0045), share = 1.0; vec3 v = aV.xyz; float speed = max(length(v), 0.1);
  if (cloud) {
    float big = a.w * a.w; big *= big; float rel = 0.45 + 1.9 * big; r = clamp(aW.y, 0.0012, 0.006) * rel * 1.25; r = min(r, 0.0075);
    float z = 2.0 * a.x - 1.0, w = 6.2831853 * a.y, l = sqrt(max(1.0 - z * z, 0.0)); vec3 dir = vec3(l * cos(w), z, l * sin(w));
    p += dir * aW.x * (0.25 + 1.35 * a.z * a.z + 0.25 * b.x) + v / speed * aW.x * (1.6 * (rel - 0.8)) ;
  } else if (film) {
    if (a.w > 1.6 * torn - 0.25 || b.w > 0.6 + 0.4 * clamp(torn, 0.0, 1.0)) return;
    p += aB.xyz * (2.0 * a.x) + aW.xyz * (2.2 * a.y - 1.1) + (b.xyz - 0.5) * 0.10 * torn; r = 0.0015 + 0.0045 * a.z * a.z;
  }
  if (aC.w > 0.0) { vec4 wall = wallOf(aC); vec3 o = p - aP.xyz; float up = dot(o, wall.xyz), in1 = wall.w + up - 0.004; if (in1 < 0.0 && length(o - wall.xyz * up) < aC.w) p -= wall.xyz * in1; }   // it ran against the wall
  vec3 to = p - uEye; float far = length(to); if (far < 0.5) return; vec3 d = to / far;
  float px = uPx / far, wide = 2.0 * r * px; vec4 c = uMat * vec4(p, 1.0), e = uMat * vec4(p + (v - uVel) * 0.012, 1.0); if (c.w < 0.2 || e.w < 0.2) return;
  // its way while the shutter is open (1/80 s), on the screen in dots
  vec2 way = (e.xy / e.w - c.xy / c.w) * vec2(1.0, -1.0); float path = length(way) * 0.5 * uPx;
  float cover = min(1.0, 1.3 * wide * wide); wide = max(wide, 1.0); path = min(path, 14.0 + 2.0 * wide);
  cover *= mix(1.0, wide / (wide + path), 0.55); if (cover < 0.05) return;
  cover *= mix(1.0, 0.45, smoothstep(4.0, 12.0, wide)); // so near it is seen to be clear
  float size = min(wide + path, 60.0);
  // water bends the light: a drop shows the whole sky upside down, against the sun it glares, some of them more
  float mu = max(dot(d, SUN), 0.0), sun = uQ > 1 ? shade(p, SUN) : 1.0, luck = b.z;
  vec3 light = vec3(0.48, 0.54, 0.60) * (0.5 + 0.8 * luck) + vec3(1.55, 1.38, 1.12) * sun * (0.45 * luck + 0.12 + 1.6 * mu * mu * mu * luck + 2.5 * step(0.93, luck));
  vC = vec4(light, cover * (cloud ? 0.95 : 1.0) * smoothstep(0.5, 1.5, far)); vS = vec4(path > 0.5 ? way / max(length(way), 1e-6) : vec2(1.0, 0.0), size / wide, (b.y - 0.5) * smoothstep(2.2, 5.0, wide));
  gl_Position = c; gl_PointSize = size + 1.0;
}
