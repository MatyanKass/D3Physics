// The hot field over the picture: brought up to the size of the picture along the edges of what is solid, the light
// behind it bent by the front of a blast and by hot air, and tone mapped once more. Where there is nothing, the
// picture is written back as it was.
#include "common.glsl"
#include "sky.glsl"
precision highp sampler3D;
uniform sampler2D uPic, uHot; uniform highp sampler2D uDepth; uniform sampler3D uNoise;
uniform vec4 uLens;                    // near, far, 1 / size of the picture
uniform vec3 uEye, uF, uS, uU;         // forward; right and up, as long as half the view at distance 1
uniform vec4 uShock[4], uWave[4];      // middle, radius m; thickness m, rise of density, gain, flash 0..1
uniform vec4 uFog[4];                  // droplets behind the front in damp air: inner and outer radius m, 1/m of them
uniform float uGlare;                  // of what outshines the picture, scattered in the lens
uniform int uShocks;
uniform sampler2D uHaze; uniform float uHazy;   // bend of hot air, mrad, weight, distance (haze.frag); how many times stronger it is drawn, 0: none
uniform vec2 uMirage;                  // 0..1 (fire_haze.h), time s
uniform sampler2D uCards;               // the films of fire, in a field of their own
uniform sampler2D uThin; uniform float uThinFar;   // live fire: how much thinner than the air what lies on the way is, m; how far away it burns, m, 0: none
uniform ivec2 uCardsAt;                 // 0 none, 1 before the clouds, 2 behind them; how much finer that field is
in vec2 uv; out vec4 o;
// the colour x for which tone(x) is d
vec3 untoneExact(vec3 d){
  vec3 y = pow(min(d, vec3(0.999)), vec3(2.2)), a = 2.51 - 2.43 * y, b = 0.59 * y - 0.03;
  return (b + sqrt(b * b + 0.56 * y * a)) / (2.0 * a) / 0.7;
}
float viewZ(float d){ return 2.0 * uLens.x * uLens.y / (uLens.y + uLens.x - (2.0 * d - 1.0) * (uLens.y - uLens.x)); }
// a coarse level of the field through a cubic B-spline, so that its squares are not seen
vec3 soft(sampler2D uHot, vec2 at, int level){
  vec2 size = vec2(textureSize(uHot, level)), px = at * size - 0.5, base = floor(px), f = px - base, f2 = f * f, f3 = f2 * f;
  vec2 w0 = (1.0 - f) * (1.0 - f) * (1.0 - f) / 6.0, w1 = (3.0 * f3 - 6.0 * f2 + 4.0) / 6.0, w3 = f3 / 6.0, g0 = w0 + w1, g1 = 1.0 - g0;
  vec2 t0 = (base - 0.5 + w1 / g0) / size, t1 = (base + 1.5 + w3 / g1) / size; float l = float(level);
  return g0.y * (g0.x * textureLod(uHot, t0, l).rgb + g1.x * textureLod(uHot, vec2(t1.x, t0.y), l).rgb) + g1.y * (g0.x * textureLod(uHot, vec2(t0.x, t1.y), l).rgb + g1.x * textureLod(uHot, t1, l).rgb);
}
void main(){
  vec2 at = gl_FragCoord.xy * uLens.zw, q = at * 2.0 - 1.0;
  float depth = texture(uDepth, at).r, z = viewZ(depth);
  vec3 ray = uF + uS * q.x + uU * q.y; float far = depth >= 1.0 ? 1e5 : z * length(ray); vec3 rd = normalize(ray);
  vec2 off = vec2(0.0); float dust = 0.0, ring = 0.0, fog = 0.0, flash = 0.0;
  for (int i = 0; i < uShocks; i++) {
    vec3 oc = uEye - uShock[i].xyz; float R = uShock[i].w, b = dot(oc, rd), d2 = max(dot(oc, oc) - b * b, 0.0);
    if (uFog[i].z > 0.0 && d2 < uFog[i].y * uFog[i].y) {
      float a1 = sqrt(uFog[i].y * uFog[i].y - d2), a0 = sqrt(max(uFog[i].x * uFog[i].x - d2, 0.0));
      fog += uFog[i].z * (max(min(-b - a0, far) - max(-b - a1, 0.0), 0.0) + max(min(-b + a1, far) - max(-b + a0, 0.0), 0.0));
    }
    flash += uWave[i].w * exp(-sqrt(d2) * 0.35) * step(-b, far + 2.0) * step(b, 0.0);
    if (far < 1e4 && uWave[i].y > 0.0) {   // dust jumps off the ground as the front passes, the less the farther
      vec3 g = uEye + rd * far; float d = distance(g.xz, uShock[i].xz), after = R - d;
      if (after > 0.0 && abs(g.y - uShock[i].y) < 0.7) dust += min(3.0 * uWave[i].y, 1.0) * exp(-d * 0.10) * smoothstep(0.0, 1.0, after) * exp(-after * 0.05) * min(0.05 / max(-rd.y, 0.03), 1.0) * smoothstep(0.35, 0.65, textureLod(uNoise, vec3(g.xz * 0.35, 0.3), 0.0).r);
    }
    if (d2 >= R * R) continue;
    float Ri = max(R - uWave[i].x, 0.0), H = sqrt(R * R - d2), h = sqrt(max(Ri * Ri - d2, 0.0));
    // the two crossings of the shell, only as far as the scene lets the ray go
    float path = max(min(-b - h, far) - max(-b - H, 0.0), 0.0) + max(min(-b + H, far) - max(-b + h, 0.0), 0.0);
    // the way it bends: towards or away from the middle of the ball on the screen
    vec3 c = -oc; float cz = dot(c, uF);
    vec2 mid = cz > 0.5 ? vec2(dot(c, uS) / dot(uS, uS), dot(c, uU) / dot(uU, uU)) / cz : vec2(0.0, -1.0);
    vec2 out_ = (q - mid) * vec2(length(uS), length(uU)); out_ /= max(length(out_), 1e-4);
    float bend = path / max(2.0 * sqrt(2.0 * R * uWave[i].x), 0.05) * uWave[i].y * uWave[i].z;
    off -= out_ * bend / vec2(length(uS), length(uU)) * 0.5;
    ring += bend;
  }
  vec4 hot = vec4(0.0, 0.0, 0.0, 1.0);
  vec2 size = vec2(textureSize(uHot, 0)), px = at * size - 0.5, base = floor(px), f = px - base;
  float sum = 0.0, edge = 0.0; vec4 acc = vec4(0.0);
  // Depths as stored are a straight line across any flat face. The smaller of the two steps to the sides is the slope of
  // what is here: a sample that lies on it belongs to the same face, however steeply that is seen.
  vec2 e = uLens.zw;
  float ax = texture(uDepth, at + vec2(e.x, 0.0)).r - depth, bx = depth - texture(uDepth, at - vec2(e.x, 0.0)).r;
  float ay = texture(uDepth, at + vec2(0.0, e.y)).r - depth, by = depth - texture(uDepth, at - vec2(0.0, e.y)).r;
  vec2 slope = vec2(abs(ax) < abs(bx) ? ax : bx, abs(ay) < abs(by) ? ay : by);
  for (int k = 0; k < 4; k++) {
    vec2 c = vec2(float(k & 1), float(k >> 1)), t = (base + c + 0.5) / size;
    vec2 w2 = mix(1.0 - f, f, c);
    float want = viewZ(clamp(depth + dot(slope, (t - at) / e), 0.0, 1.0)), zt = viewZ(texture(uDepth, t).r);
    float off_ = max(abs(zt - want) / z - 0.01, 0.0);
    float w = w2.x * w2.y / (0.02 + off_ * 8.0) + 1e-6;
    edge = max(edge, off_);
    acc += texture(uHot, t) * w; sum += w;
  }
  hot = acc / sum;
  if (edge < 0.01) {
    // All on one face: enlarge with a cubic B-spline (four filtered fetches), which unlike straight lines between four
    // dots leaves no squares and diamonds in what is many times smaller than the picture.
    vec2 f2 = f * f, f3 = f2 * f;
    vec2 w0 = (1.0 - f) * (1.0 - f) * (1.0 - f) / 6.0, w1 = (3.0 * f3 - 6.0 * f2 + 4.0) / 6.0, w3 = f3 / 6.0, w2_ = 1.0 - w0 - w1 - w3;
    vec2 g0 = w0 + w1, g1 = w2_ + w3, t0 = (base - 0.5 + w1 / g0) / size, t1 = (base + 1.5 + w3 / g1) / size;
    hot = g0.y * (g0.x * texture(uHot, t0) + g1.x * texture(uHot, vec2(t1.x, t0.y))) + g1.y * (g0.x * texture(uHot, vec2(t0.x, t1.y)) + g1.x * texture(uHot, t1));
  }
  vec2 front = off;    // hot air does not bend the flame that makes it: that light starts inside it
  if (uHazy > 0.0) {   // hot air: what stands right behind it hardly moves, the horizon does
    vec4 k = texture(uHaze, at);
    if (k.b > 1e-5) {
      vec2 in_ = clamp(min(at, 1.0 - at) * 16.0, 0.0, 1.0);
      off += k.rg * 0.001 * uHazy * clamp((far - k.a / k.b) / far, 0.0, 1.0) * mix(0.3, 1.0, hot.a) * in_.x * in_.y / (2.0 * vec2(length(uS), length(uU)));
    }
  }
  if (uThinFar > 0.0 && far > uThinFar) {   // light turns towards the colder, denser air, by the slope of the refraction summed on the way (Gladstone and Dale)
    vec2 e = 2.0 / vec2(textureSize(uThin, 1)); vec2 metres = 4.0 * e * uThinFar * vec2(length(uS), length(uU));
    vec2 slope_ = vec2(textureLod(uThin, at + vec2(e.x, 0.0), 1.0).r - textureLod(uThin, at - vec2(e.x, 0.0), 1.0).r, textureLod(uThin, at + vec2(0.0, e.y), 1.0).r - textureLod(uThin, at - vec2(0.0, e.y), 1.0).r) / metres;
    off -= clamp(slope_ * 2.7e-4 * 11.0, -0.004, 0.004) * (far - uThinFar) / far / (2.0 * vec2(length(uS), length(uU)));
  }
  if (uMirage.x > 0.0 && far > 25.0) {   // air over a road in the sun, looked along at a flat angle
    float flat_ = smoothstep(0.035, 0.006, abs(rd.y)) * smoothstep(25.0, 110.0, far);
    if (flat_ > 0.0) off.y += uMirage.x * flat_ * 0.0011 / (2.0 * length(uU)) * (textureLod(uNoise, vec3(at.x * 9.0 * uLens.w / uLens.z, rd.y * 34.0 - uMirage.y * 0.23, uMirage.y * 0.35), 0.0).r - 0.5) * 4.0;
  }
  vec4 bg = texture(uPic, at);
  if (dot(off, off) > 1e-9) {
    vec2 to = clamp(at + off, uLens.zw, 1.0 - uLens.zw);
    // nothing that stands in front may be dragged into what is behind it
    if (texture(uDepth, to).r >= 1.0 || viewZ(texture(uDepth, to).r) > min(z, 1e4) * 0.97) bg.rgb = texture(uPic, to).rgb;
  }
  vec3 c = bg.rgb;
  if (ring > 0.0005) c = mix(c, c * 1.12 + 0.02, min(ring * 25.0, 0.5));   // the front catches the light: a faint rim
  if (dust > 0.0) c = mix(c, c * 0.5 + vec3(0.33, 0.31, 0.28), min(dust, 0.6));
  if (fog > 0.0) c = mix(c, vec3(0.86, 0.88, 0.90), 1.0 - exp(-fog));
  if (uCardsAt.x > 0) {
    vec4 k = texture(uCards, at + front);
    if (uThinFar > 0.0) {   // the marched flame starts at a different depth in each pixel; its neighbours even that out
      // a plain mean over 3 x 3 dots of that field, wherever between them this dot lies: over so many the pattern of depths is even
      vec2 n = vec2(textureSize(uCards, 0)), x = (at + front) * n - 0.5, b = floor(x), f1 = x - b, l = (b - 0.5 + 1.0 / (2.0 - f1)) / n, r = (b + 1.5 + f1 / (1.0 + f1)) / n, wl = (2.0 - f1) / 3.0, wr = (1.0 + f1) / 3.0;
      k = wl.y * (wl.x * texture(uCards, l) + wr.x * texture(uCards, vec2(r.x, l.y))) + wr.y * (wl.x * texture(uCards, vec2(l.x, r.y)) + wr.x * texture(uCards, r));
    }
    hot = uCardsAt.x == 1 ? vec4(k.rgb + k.a * hot.rgb, k.a * hot.a) : vec4(hot.rgb + hot.a * k.rgb, k.a * hot.a);
    if (uGlare > 0.0) { int n = uCardsAt.y > 1 ? 1 : 0; hot.rgb += uGlare * (soft(uCards, at, 2 + n) * 0.05 + soft(uCards, at, 4 + n) * 0.05 + soft(uCards, at, 6 + n) * 0.06); }
  }
  if (uGlare > 0.0) {   // three widths of the scattered light
    hot.rgb += uGlare * (soft(uHot, at, 2) * 0.05 + soft(uHot, at, 4) * 0.05 + soft(uHot, at, 6) * 0.06);
    hot.rgb += vec3(1.0, 0.93, 0.82) * flash * 5.0;
  }
  if (hot.a < 0.999 || dot(hot.rgb, vec3(1.0)) > 0.0005) {
    vec3 back = untoneExact(c);
    // Before a bright sky a camera is set darker and takes a thin flame as pale orange. Red light alone, added to a sky that has more blue than red, would come out pink.
    float faint = smoothstep(0.12, 0.45, back.b) * smoothstep(0.02, 0.35, hot.a) * smoothstep(0.0, 0.5, 1.0 - hot.b / max(hot.r, 1e-4));   // smoke, that is grey, stays
    hot.g = max(hot.g, min(hot.r, 1.4) * 0.33 * faint); hot.a *= 1.0 - faint * 0.30 * smoothstep(0.0, 0.6, hot.r);
    c = tone(hot.rgb + hot.a * back);
  }
  o = vec4(c, bg.a);
}
