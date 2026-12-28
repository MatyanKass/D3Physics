// A standing fire, marched: thin glowing sheets around the gas that rises from the burner. It swells and necks in as it
// puffs (the puff travels upwards), is torn more the higher, and pieces break off. The gas speeds up as it rises, so the pattern is taken at the time
// it left the foot (McCaffrey's near field, u = 6.8 sqrt(z) m/s; NBSIR 79-1910) and seems to run upwards faster and faster.
#include "hotlib.glsl"
in vec3 vW; out vec4 o;
uniform vec4 uBase, uSize;   // foot, diameter; half width, box height, flame height (Heskestad) m, puff frequency Hz
uniform vec4 uMove;          // lean of the axis along x and z (m sideways a metre of height), seed, fuel: 0 wood, 1 gas, 2 petrol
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
  float D = uBase.w, L = max(uSize.z, 0.35 * D), phase = uNow.x, time = uNow.y, seed = uMove.z, oil = step(1.5, uMove.w), gas = uMove.w * (1.0 - oil);
  float H = L * 1.5 * (1.0 + 0.3 * sin(6.2831853 * phase));
  float ds = (t1 - t0) / float(uSteps), jit = fract(52.9829189 * fract(dot(gl_FragCoord.xy, vec2(0.06711056, 0.00583715))));
  vec3 light = vec3(0.0); float trans = 1.0;
  // A wide fire has more and taller tongues and puffs more slowly (frequency ~ 1 / sqrt(D)); at D = 0.7 m these are 1.
  float wide = sqrt(D / 0.7), across = 0.70 / wide, rate = 1.6 / wide;
  // The flame is where fuel and air meet: a thin sheet, seen bright where the eye looks along it, hardly at all where it
  // looks through it. It cannot be drawn thinner than a step of the march.
  float thin = max(0.030 * wide, 0.75 * ds) / (0.5 * D);
  for (int i = 0; i < uSteps; i++) {
    float along = t0 + (float(i) + jit) * ds;
    vec3 p = uEye + rd * along - uBase.xyz;
    float z = max(p.y, 0.0), tau = 2.0 * sqrt(z) / 6.8, zr = z / H;
    p.xz -= uMove.xy * z * (0.55 + 0.45 * min(zr, 1.0));   // bent over, not only tilted
    // the noise is of a gas that left the foot tau ago
    vec3 at = vec3(p.x, 0.0, p.z) * across + vec3(seed * 3.0, (tau - time) * rate, seed * 5.0);
    vec4 n = textureLod(uNoise, at, noiseLod(across, along));
    vec4 m = uOct > 1 ? textureLod(uNoise, at * vec3(2.3, 2.1, 2.3) + (n.rba - 0.5) * 0.35 + vec3(0.0, -time * 1.3 / wide, 0.0), noiseLod(across * 2.3, along)) : n;
    vec2 sway = (n.rb - 0.5) * D * (0.15 + 1.2 * zr);
    float neck = 1.0 + 0.28 * sin(6.2831853 * (phase - z / L * 0.9)) * smoothstep(0.0, 0.5, zr);
    float R = 0.5 * D * max(1.05 - 0.72 * zr, 0.16) * neck, rr = length(p.xz + sway) / R;
    // f: fuel over what the air can burn, as a distance in radii of the foot; 0 on the sheet
    float f = (1.0 - rr) * (R / (0.5 * D)) + (n.g - 0.53) * (0.5 + 2.3 * zr) + (m.g - 0.53) * (0.32 + 0.95 * zr) - max(zr - 0.30, 0.0) * 1.25;
    f -= smoothstep(0.02, -0.04, p.y) * 4.0 + smoothstep(0.12, 0.0, p.y - 0.25 * m.a) * 0.5 + smoothstep(0.80, 0.95, p.y / uSize.y) * 3.0;
    float sheet = exp(-f * f / (thin * thin)), in_ = smoothstep(0.0, 0.3, f);
    // folds of the sheet inside, where air was rolled in
    float w = (m.r - 0.5) * 1.6 + (n.a - 0.5) * 1.2, fold = exp(-w * w / (0.02 + 0.6 * thin * thin)) * in_;
    float k = (sheet + 0.75 * fold + (0.10 + 0.45 * oil) * in_) * smoothstep(0.05, 0.6, along);
    if (k > 0.004) {
      float hot = clamp(1.0 - 0.75 * zr, 0.0, 1.0) * 0.6 + 0.4 * clamp(m.b * 1.6 - 0.3, 0.0, 1.0);
      float T = mix(1180.0, 1560.0, hot) - 190.0 * smoothstep(0.0, 1.5 * thin, -f) ;
      float len = ds / (0.10 * wide);
      vec3 glow = blackbody(T) * k * len * mix(1.05, 1.5, uNight) * (1.0 - 0.55 * gas) * (1.0 + 1.7 * oil) * (1.0 + 1.6 * in_ * smoothstep(0.5, 0.0, zr) * (1.0 - oil));
      // blue at the foot, where there is no soot yet: all round a gas flame, a trace of it on wood
      glow += (0.10 + gas) * vec3(0.05, 0.14, 0.55) * sheet * smoothstep(0.30, 0.03, zr) * len * 0.9;
      light += trans * glow; trans *= exp(-k * len * (0.16 + 0.9 * oil));
      if (trans < 0.03) break;
    }
  }
  float cover = 1.0 - trans;
  if (cover < 0.004 && dot(light, vec3(1.0)) < 0.004) discard;
  if (uDirect == 1) { float c = clamp(max(cover, dot(light, vec3(0.45))), 0.02, 1.0); o = vec4(tone(capped(light / c)), c); return; }
  o = vec4(light, trans);
}
