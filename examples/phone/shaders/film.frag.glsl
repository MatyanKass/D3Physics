// A film of fire. What glows comes out of the film as light and as the colour of a body at that temperature; soot hides what is
// behind it and is lit by the sun, the sky and by its own fire. Between two frames each is moved along its own motion.
#include "hotlib.glsl"
in vec2 vAt; in vec3 vW; out vec4 o;
precision highp sampler2DArray;
uniform sampler2DArray uFine, uMid, uSide;
uniform vec4 uFoot, uAxis, uUp, uFrame;
uniform vec4 uMove;    // share of the picture a frame that full motion is; radius of the bed m; depth of the fire m
uniform vec4 uGlow;    // light of code 255; how bright a camera that is set for the scene sees it; how much soot hides; 1: cloud of petrol, 2: of explosive
uniform vec4 uTint;    // blue at the foot 0..1; share of the height that is blue; height of the film m; share of the height in which the foot fades in
float lightOf(float code){ return (exp2(code * 5.930737) - 1.0) / 60.0; }
void main(){
  // seen from above the bed is an ellipse: its near rim lies lower on the screen
  float r = (vAt.x - uUp.w) * uAxis.w / uMove.z, low = uFrame.w * sqrt(max(0.0, 1.0 - r * r));
  vec2 at = vec2(vAt.x, vAt.y + low * (1.0 - clamp((vAt.y + low) / (6.0 * uFrame.w + 0.05), 0.0, 1.0)));
  if (at.y < 0.0) discard;
  vec4 m0 = texture(uMid, vec3(at, uFrame.x)), m1 = texture(uMid, vec3(at, uFrame.y));
  vec2 p0 = at - (m0.gb * 255.0 - 128.0) / 127.0 * uMove.xy * uFrame.z, p1 = at + (m1.gb * 255.0 - 128.0) / 127.0 * uMove.xy * (1.0 - uFrame.z);
  vec2 f0 = texture(uFine, vec3(p0, uFrame.x)).rg, f1 = texture(uFine, vec3(p1, uFrame.y)).rg;
  float light = mix(lightOf(f0.r), lightOf(f1.r), uFrame.z) * uGlow.x;
  vec4 m = mix(m0, m1, uFrame.z);
  float cloud = uGlow.w, cover = cloud > 0.5 ? mix(f0.g, f1.g, uFrame.z) : m.a;
  // behind what is solid; the fire has a depth, so that it is not cut along a line
  vec3 rd = vW - uEye; float far = length(rd); rd /= far;
  float seen = clamp((sceneFar(rd) - far + uFrame.w * uTint.z * 1.2 * (1.0 - at.y)) / uMove.w + 0.5, 0.0, 1.0);
  vec2 rim = smoothstep(vec2(0.0), vec2(0.04), vAt.x < 0.5 ? vec2(vAt.x, 1.0) : vec2(1.0 - vAt.x, 1.0)) ;
  seen *= rim.x * smoothstep(1.0, 0.93, at.y) * uFoot.w * smoothstep(0.05, 0.6, far);
  if (uGlow.w > 0.5) { float a = min(min(vAt.x, 1.0 - vAt.x) * 1.4, 1.0 - at.y); seen *= smoothstep(0.0, 0.16, a); }   // the cloud never ends at the edge of its picture
  // The film of a charge has a flat sheet of gas along the ground; the dust there is drawn as a cloud, and the sheet would end it in a hard dark line.
  if (uGlow.w > 1.5) seen *= smoothstep(0.0, mix(0.05, 0.22, smoothstep(0.08, 0.28, abs(vAt.x - 0.5))), at.y);
  if (uTint.w > 0.0) { float a = 0.5 + 0.3 * sin(vAt.x * 23.0 + uFoot.x * 9.0) + 0.2 * sin(vAt.x * 51.0 + uFoot.z * 7.0); seen *= smoothstep(0.4 * uTint.w * a, uTint.w * (0.5 + 0.5 * a), at.y); }
  cover = 1.0 - pow(1.0 - min(cover, 0.996), uGlow.z * seen);
  light *= seen * uGlow.y;
  if (cover < 0.004 && light < 0.003) discard;
  vec3 hue = blackbody(900.0 + 1400.0 * m.r); hue /= dot(hue, vec3(0.2126, 0.7152, 0.0722));
  vec3 c = camera(hue * light);
  c += vec3(0.05, 0.14, 0.55) * uTint.x * smoothstep(uTint.y, 0.0, at.y) * cover * 1.6;
  if (cover > 0.01) {
    vec3 day = daylight(); float s = dot(SUN, uAxis.xyz), toEye = -dot(SUN, rd);
    float sun = 0.35, open = 0.6;
    if (cloud > 0.5) {
      vec4 l = mix(texture(uSide, vec3(p0, uFrame.x)), texture(uSide, vec3(p1, uFrame.y)), uFrame.z);
      sun = max(-s, 0.0) * l.r + max(s, 0.0) * l.g + SUN.y * l.b + max(toEye, 0.0) * m.a + max(-toEye, 0.0) * 0.25 * (1.0 - cover);
      open = 0.55 * l.b + 0.45 * m.a;
      if (cloud > 1.5) { sun = 1.5 * sun * sun / (0.35 + sun); open *= 0.75; }   // a side in the sun and a dark one
    }
    vec3 smoke = (vec3(1.55, 1.38, 1.12) * sun + vec3(0.36, 0.44, 0.56) * open + vec3(0.13, 0.115, 0.09) * 0.6) * day;
    if (cloud > 0.5) { float near = lightOf(textureLod(uFine, vec3(at, uFrame.x), 4.0).r) + lightOf(textureLod(uFine, vec3(at, uFrame.x), 5.5).r); smoke += vec3(1.0, 0.34, 0.07) * near * uGlow.x * uGlow.y * 1.5; }
    smoke += glowAround(vW) * 0.05;
    c += (cloud > 1.5 ? mix(vec3(0.150, 0.130, 0.108), vec3(0.108, 0.103, 0.098), smoothstep(0.05, 0.5, at.y)) : cloud > 0.5 ? vec3(0.095, 0.09, 0.088) : vec3(0.16, 0.155, 0.15)) * smoke * cover;
  }
  if (uDirect == 1) { float k = clamp(max(cover, dot(c, vec3(0.45))), 0.02, 1.0); o = vec4(tone(capped(c / k)), k); return; }
  o = vec4(c, 1.0 - cover);
}
