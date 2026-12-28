// A standing fire, marched: a tongue above the burner that swells and necks in as it puffs (the puff travels upwards),
// torn more the higher, with pieces that break off. The gas speeds up as it rises, so the pattern is taken at the time
// it left the foot (McCaffrey's near field, u = 6.8 sqrt(z) m/s; NBSIR 79-1910) and seems to run upwards faster and faster.
#include "hotlib.glsl"
in vec3 vW; out vec4 o;
uniform vec4 uBase, uSize;   // foot, diameter; half width, box height, flame height (Heskestad) m, puff frequency Hz
uniform vec4 uMove;          // lean of the axis along x and z (m sideways a metre of height), seed, 1 for a gas burner
uniform vec4 uBox;           // middle of the box from the foot along x and z, its half widths, m
uniform vec4 uNow;           // puff phase 0..1, time s, power W, spare
uniform int uSteps, uOct;
void main(){
  vec3 rd = normalize(vW - uEye), inv = 1.0 / (rd + vec3(1e-5));
  vec3 mid = uBase.xyz + vec3(uBox.x, 0.0, uBox.y);
  vec3 lo = mid - vec3(uBox.z, 0.04 * uSize.y, uBox.w), hi = mid + vec3(uBox.z, 0.96 * uSize.y, uBox.w);
  vec3 ta = (lo - uEye) * inv, tb = (hi - uEye) * inv, tn = min(ta, tb), tf = max(ta, tb);
  float t0 = max(max(max(tn.x, tn.y), tn.z), uLens.x), t1 = min(min(min(tf.x, tf.y), tf.z), sceneFar(rd));
  if (t1 <= t0) discard;
  float D = uBase.w, L = max(uSize.z, 0.35 * D), phase = uNow.x, time = uNow.y, seed = uMove.z;
  float H = L * 1.45 * (1.0 + 0.3 * sin(6.2831853 * phase));
  float ds = (t1 - t0) / float(uSteps), jit = fract(52.9829189 * fract(dot(gl_FragCoord.xy, vec2(0.06711056, 0.00583715))));
  vec3 light = vec3(0.0); float trans = 1.0;
  // A wide fire has more and taller tongues and puffs more slowly (frequency ~ 1 / sqrt(D)); at D = 0.7 m these are 1.
  float wide = sqrt(D / 0.7), across = 0.42 / (0.7 * wide), rate = 2.1 / wide;
  for (int i = 0; i < uSteps; i++) {
    float along = t0 + (float(i) + 0.38 + 0.24 * jit) * ds;
    vec3 p = uEye + rd * along - uBase.xyz;
    float z = max(p.y, 0.0), tau = 2.0 * sqrt(z) / 6.8, zr = z / H;
    p.xz -= uMove.xy * z;
    // the noise is of a gas that left the foot tau ago
    vec3 at = vec3(p.x, 0.0, p.z) * across + vec3(seed * 3.0, (tau - time) * rate, seed * 5.0);
    vec4 n = textureLod(uNoise, at, noiseLod(across, along));
    float lod2 = noiseLod(across * 2.4, along);
    vec4 m = uOct > 1 ? textureLod(uNoise, at * vec3(2.4, 2.9, 2.4) + (n.rba - 0.5) * 0.4 + vec3(0.0, -time * 1.7 / wide, 0.0), lod2) : n;
    vec2 sway = (n.rb - 0.5) * D * (0.25 + 1.1 * zr);
    float neck = 1.0 + 0.34 * sin(6.2831853 * (phase - z / L * 0.9)) * smoothstep(0.0, 0.5, zr);
    float R = 0.5 * D * max(1.02 - 0.72 * zr, 0.12) * neck;
    float rr = length(p.xz + sway) / R;
    float f = 1.0 - rr + (m.g - 0.55) * (0.9 + 2.2 * zr) + (m.r - 0.5) * (0.5 + 1.2 * zr) - max(zr - 0.55, 0.0) * 1.15;
    f -= smoothstep(0.02, -0.04, p.y) * 4.0;
    float body = smoothstep(0.0, 0.22, f) * smoothstep(0.05, 0.9, along);   // thinner right at the eye, or it is one flat colour
    if (body > 0.0) {
      // tongues: thin bright sheets where the noise folds
      float sheet = mix(1.0 - smoothstep(0.0, 0.34, abs(m.a - 0.5 + (n.g - 0.55) * 0.5)), 0.4, clamp(lod2 - 0.5, 0.0, 1.0));
      float T = mix(1500.0, 1290.0, clamp(zr, 0.0, 1.0)) + (m.r - 0.5) * 620.0 + sheet * 140.0 + smoothstep(0.1, 0.6, f) * 40.0;
      float e = body * (0.10 + 1.15 * sheet) * (0.25 + 1.5 * m.r * m.r) * ds * (2.6 / max(D, 0.2));
      vec3 glow = blackbody(T) * e * (1.0 - 0.35 * smoothstep(0.7, 1.3, zr));
      // blue at the foot of a gas flame, where there is no soot yet
      glow += uMove.w * vec3(0.05, 0.14, 0.55) * body * smoothstep(0.24, 0.03, zr) * smoothstep(0.55, 0.95, rr) * ds * (2.0 / max(D, 0.2));
      float a = 1.0 - exp(-body * (2.1 + 0.6 * zr) * ds / max(D, 0.2) * 1.3);
      light += trans * glow; trans *= 1.0 - a * 0.9;
      if (trans < 0.03) break;
    }
  }
  float cover = 1.0 - trans;
  if (cover < 0.004 && dot(light, vec3(1.0)) < 0.004) discard;
  if (uDirect == 1) { float c = clamp(max(cover, dot(light, vec3(0.45))), 0.02, 1.0); o = vec4(tone(capped(light / c)), c); return; }
  o = vec4(light, trans);
}
