#include "common.glsl"
uniform highp sampler2D uFill, uField; uniform float uCell; out vec4 o; ivec2 N;
float h(ivec2 c){ return texelFetch(uFill, clamp(c, ivec2(0), N - 1), 0).r; }
void main(){ N = textureSize(uFill, 0); ivec2 c = ivec2(gl_FragCoord.xy); float a[9]; for (int j = 0; j < 3; ++j) for (int i = 0; i < 3; ++i) a[3 * j + i] = h(c + ivec2(i - 1, j - 1));
  float gx = (a[2] - a[0] + 2.0 * (a[5] - a[3]) + a[8] - a[6]) / (8.0 * uCell), gz = (a[6] - a[0] + 2.0 * (a[7] - a[1]) + a[8] - a[2]) / (8.0 * uCell);
  o = vec4(gx, gz, a[4] * 0.5 + 0.125 * (a[1] + a[3] + a[5] + a[7]), length(texelFetch(uField, c, 0).ba)); }
