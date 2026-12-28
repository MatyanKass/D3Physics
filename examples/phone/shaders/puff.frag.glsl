// A parcel as the chord of a ball whose skin is torn by noise. The noise sits in the parcel, rolls as it ages and is
// drawn out by the rise, so that the detail moves with the gas instead of standing on the screen.
#include "hotlib.glsl"
in vec3 vW; flat in vec4 vP, vL, vB; flat in float vT; out vec4 o;
uniform int uOct;                        // 1 .. 3
uniform int uPlain;                      // 1: no noise, an even ball; for the test against exp(-extinction * chord)
void main(){
  vec3 rd = normalize(vW - uEye), oc = uEye - vP.xyz; float r = vP.w, kind = vB.y;
  // dust lies flat: a ball squeezed to 0.55 of its height, lengths along the ray with it
  float squeeze = kind > 1.5 ? 1.8 : 1.0; vec3 sq = vec3(1.0, squeeze, 1.0); oc *= sq; vec3 sd = rd * sq; float stretch = length(sd); sd /= stretch;
  float b = dot(oc, sd), d2 = max(dot(oc, oc) - b * b, 0.0), q = sqrt(d2) / r;
  if (q > 1.3) discard;
  // the point of the skin that is seen, in radii from the middle; with the eye inside, a point ahead of it, so that the
  // smoke there still has a shape
  float far = length(vP.xyz - uEye);
  vec3 p = (oc + sd * max(-b - sqrt(max(r * r - d2, 0.0)), min(0.55 * r, max(b, 0.0) + 0.55 * r) * step(length(oc), r))) / r;
  float seed = vB.x, age = vL.w;
  // it rolls about a level axis of its own, fast when young
  float a = (seed - 0.5) * 2.0 + 2.2 * (1.0 - exp(-age * 0.9)) + 0.15 * age, ax = seed * 39.0;
  vec3 k = vec3(cos(ax), 0.0, sin(ax)), pr = p * cos(a) + cross(k, p) * sin(a) + k * dot(k, p) * (1.0 - cos(a));
  vec3 at = pr * (0.30 + 0.08 * fract(seed * 7.0)) + seed * vec3(7.31, 3.17, 5.93) - vec3(0.0, age * 0.05, 0.0);
  // one radius is about a third of a tile of the noise
  float lod = noiseLod(0.34 / r, far), lod2 = noiseLod(0.92 / r, far);
  vec4 n = textureLod(uNoise, at, lod);
  vec4 m = uOct > 1 ? textureLod(uNoise, at * 2.7 + (n.rbr - 0.5) * 0.35 + vec3(0.0, -age * 0.12, 0.0), lod2) : n;
  float billow = uOct > 1 ? n.g * 0.6 + m.g * 0.4 : n.g;
  if (uOct > 2) billow = billow * 0.8 + 0.2 * textureLod(uNoise, at * 6.9 + m.b * 0.2, noiseLod(2.35 / r, far)).g;
  // a parcel that fills much of the picture needs finer grain, or it is a smooth ball
  float closeUp = 1.0 - smoothstep(0.006, 0.02, uPix * far / r);
  if (uOct > 1 && closeUp > 0.0) billow += (textureLod(uNoise, at * 8.3 + m.rgb * 0.25, noiseLod(2.8 / r, far)).g - 0.53) * 0.35 * closeUp;
  billow = (billow - 0.53) * 1.7 + 0.56;
  if (uPlain == 1) billow = 0.56;
  // ragged skin: the radius goes out on a billow and in between two
  float edge = q + (0.56 - billow) * 0.95;
  // (with no float target the picture is full size and unfiltered: there the skin is softer); old smoke frays, and a
  // parcel of few dots of the field gets a wider skin than one of many
  float soft = max(mix(0.62, 0.40, smoothstep(0.8, 3.0, age)) - min(uPix * far / r, 0.4), 0.2);
  float body = kind > 1.5 ? smoothstep(1.12, 0.3, edge + (m.r - 0.5) * 0.8) : smoothstep(1.04, uDirect == 1 && kind > 0.5 ? 0.3 : soft, edge);
  if (body <= 0.0) discard;
  float re = r * clamp(1.0 + (billow - 0.56) * 0.95, 0.5, 1.3), h = sqrt(max(re * re - d2, 0.0016 * r * r));
  float t0 = max((-b - h) / stretch, uLens.x), t1 = min((-b + h) / stretch, sceneFar(rd)), l = max(t1 - t0, 0.0);
  if (l <= 0.0) discard;
  float thick = max(0.15 + 2.3 * (n.r - 0.25) + (m.a - 0.5) * 0.7, 0.05);
  if (uPlain == 1) thick = 1.0;
  float near = smoothstep(0.1 * r, 0.8 * r + 0.6, length(vP.xyz - uEye));
  float cover = (1.0 - exp(-vL.x * l * thick * body)) * vB.z * mix(0.25, 1.0, near);
  if (cover < 0.004) discard;
  // the side that faces the sun, and the billows' own shade: less noise towards the sun is more light
  vec3 nr = normalize(p * 0.5 + (n.rba - 0.5) * 1.5 + (m.gra - 0.5) * 0.9);
  float relief = uOct > 1 ? clamp(0.5 + 2.6 * (n.g - textureLod(uNoise, at + SUN * 0.055, lod).g), 0.0, 1.0) : 0.5;
  float face = clamp(dot(nr, SUN) * 0.5 + 0.5, 0.0, 1.0);
  float sun = vL.z * (0.12 + 1.15 * face * face) * (0.35 + 1.3 * relief);
  vec3 albedo = kind > 1.5 ? vec3(0.27, 0.215, 0.155) : kind > 0.5 ? mix(vec3(0.085, 0.082, 0.08), vec3(0.22, 0.215, 0.21), smoothstep(1.0, 6.0, age)) : mix(vec3(0.055, 0.047, 0.043), vec3(0.11, 0.103, 0.098), smoothstep(1.0, 3.5, age));
  vec3 amb = mix(vec3(0.16, 0.14, 0.12), vec3(0.40, 0.49, 0.62), nr.y * 0.5 + 0.5) * (0.45 + 0.75 * billow);
  vec3 light = albedo * (amb + vec3(1.55, 1.38, 1.12) * sun * 1.35 + (kind > 0.5 ? glowAround(vP.xyz + p * r) * (kind > 1.5 ? 0.12 : 0.3) * (0.4 + relief) : vec3(0.0)));   // a fireball is not lit by itself
  // glowing soot: hot and cold patches side by side, so that black lies over bright
  if (vT > 750.0 && kind < 1.5) {
    float mot = smoothstep(0.20, 0.80, m.r * 0.3 + n.b * 0.55 + n.r * 0.15 + (billow - 0.56) * 0.4);
    // the skin that the air has reached is colder than what lies under it
    float tp = 293.0 + (vT - 293.0) * (0.50 + 0.78 * mot - 0.05 * smoothstep(0.55, 1.0, q));
    // shown cooler than it is above 1200 K, as a camera that is set for the fire holds it: else everything hot is one
    // flat white and yellow
    vec3 glow = blackbody(tp > 1200.0 ? 1200.0 + (tp - 1200.0) * 0.62 : tp) * (0.8 + 1.2 * vL.y * mot);
    // once the fresh fuel is gone only veins between the black clods still show what is inside
    // (where the veins are too fine to be seen they are their mean)
    float vein = mix(1.0 - smoothstep(0.02, 0.2, abs(m.a - 0.5 + (n.r - 0.5) * 0.8)), 0.3, clamp(lod2 - 0.5, 0.0, 1.0));
    glow *= mix(0.12 + 2.2 * vein * mot, 1.0, clamp(vL.y * 1.6 + 1.0 - age * 1.4, 0.0, 1.0));
    light = mix(light, light * 0.25, clamp((tp - 900.0) / 500.0, 0.0, 1.0)) + glow * 0.40;
  }
  o = hotOut(light * cover, cover);
}
