#include "common.glsl"
in vec2 uv; uniform sampler2D uPic; out vec4 o;
void main(){ // soft edges only where neighbours differ
  vec2 e = 1.0 / vec2(textureSize(uPic, 0)); vec3 m = texture(uPic, uv).rgb, W = vec3(0.3,0.6,0.1);
  float a = dot(texture(uPic, uv + vec2(-e.x,-e.y)).rgb, W), b = dot(texture(uPic, uv + vec2(e.x,-e.y)).rgb, W), c = dot(texture(uPic, uv + vec2(-e.x,e.y)).rgb, W), d = dot(texture(uPic, uv + e).rgb, W), l = dot(m, W);
  float lo = min(l, min(min(a, b), min(c, d))), hi = max(l, max(max(a, b), max(c, d)));
  vec2 g = vec2(-((a + b) - (c + d)), (a + c) - (b + d)); g = clamp(g / (min(abs(g.x), abs(g.y)) + 0.02), -6.0, 6.0) * e;
  vec3 s = 0.5 * (texture(uPic, uv + g * -0.1667).rgb + texture(uPic, uv + g * 0.1667).rgb), t = 0.5 * s + 0.25 * (texture(uPic, uv - 0.5 * g).rgb + texture(uPic, uv + 0.5 * g).rgb); float tl = dot(t, W);
  o = vec4(hi - lo < 0.06 ? m : (tl < lo || tl > hi) ? s : t, 1.0);
}
