// The box of burning gas, looked through from the eye to what is solid: soot that glows by its temperature and hides what is
// behind it, cold smoke in the light of the sun, the sky and the fire. oBend: how much thinner than the air the hot gas on the way is, m.
#include "hotlib.glsl"
in vec3 vW; layout(location=0) out vec4 o; layout(location=1) out vec4 oBend;
uniform vec4 uBoxAt, uBoxN;   // corner m, edge of a cell m; cells along the sides, slices in a row
uniform vec4 uLook;           // how much full soot hides where it glows, where it is cold, 1/m; light of it to a metre; the mixture in which most of it glows, 1: just enough air
uniform vec4 uAirK;           // K of the air, heat of the flame K; time s; how finely it is stepped, cells
uniform vec4 uGo;             // m/s, how the fine shapes drift
uniform vec4 uTone;           // colour of what is cold; over 0: a ball of petrol, whose cells are coarse, and how much of its cold soot shows: at first what mixes with air at its rim is a skin far thinner than a cell, and burns; over 1: the dust of a charge, how firm its rim is
uniform sampler2D uField, uShade;
const float ZST = 0.065;
// what is seen of a cell is its hottest sheet, so rich gas looks hotter than its mean
float rise(float z){ float f = z / ZST; return uAirK.y * (f <= 1.0 ? f * (2.0 - f) * 0.5 + f * 0.5 : 1.0 / (1.0 + 0.16 * (f - 1.0))); }
vec4 field(sampler2D t, vec3 p, vec3 n){
  p = clamp(p, vec3(0.5), n - 0.5); float z = p.z - 0.5, k = floor(z), k1 = min(k + 1.0, n.z - 1.0), c = uBoxN.w; vec2 s = 1.0 / vec2(textureSize(t, 0));
  return mix(textureLod(t, (vec2(mod(k, c), floor(k / c)) * n.xy + p.xy) * s, 0.0), textureLod(t, (vec2(mod(k1, c), floor(k1 / c)) * n.xy + p.xy) * s, 0.0), z - k);
}
// Wood, gas and pools: cells fine enough to carry the shape. Soot glows where fuel meets air, in a skin of millimetres: thinner than any
// step. So what a step crosses is summed exactly along the mixture from one end to the other: no layers, and the skin is bright where it is seen along.
float skin(float f, float w){ return w * tanh((f - 1.15) / w); }
vec4 flame(vec3 rd, float t0, float t1, float jit, out float thin){
  float dx = uBoxAt.w, day = daylight().r, ds = dx * 0.9, trans = 1.0, t = t0 + jit * ds, was = 0.0, rough = smoothstep(0.026, 0.034, dx); vec3 light = vec3(0.0); thin = 0.0; bool first = true;
  float T0 = uAirK.z * 1.7, turn = abs(fract(T0) * 2.0 - 1.0); vec3 go0 = uGo.xyz * (fract(T0) / 1.7), go1 = uGo.xyz * (fract(T0 + 0.5) / 1.7), slim = vec3(0.9, 0.405, 0.9) * min(1.0, 0.042 / dx);   // as far as the place is bent goes by the cells, so must the width of the folds, or the gas is folded over itself into grains
  for (int i = 0; i < 260 && t < t1; i++) {
    vec3 p = uEye + rd * t, q = (p - uBoxAt.xyz) / dx; vec4 m = field(uField, q, uBoxN.xyz);
    if (m.w < uAirK.x + 8.0 && m.z < 0.004) { t += ds * 1.6; was = m.x / ZST; first = false; continue; }
    if (rough > 0.0) {   // cells too wide for tongues, on phones: the place is bent by noise that goes with the gas, drawn out upwards, and is born again and again
      vec3 b = mix(textureLod(uNoise, (p - go0) * slim, 0.0).rab, textureLod(uNoise, (p - go1) * slim + 0.37, 0.0).rab, turn) - 0.5;
      m = field(uField, q + b * vec3(7.0, 12.0, 7.0) * rough, uBoxN.xyz);
    }
    float f = m.x / ZST, T = uAirK.x + max(0.0, rise(clamp(m.x, 0.0, 1.0)) - 0.7 * m.y), w = mix(0.28, 0.2, rough), d = f - was;
    if (first) d = 0.0, first = false;
    float g = abs(d) > 0.02 ? (skin(f, w) - skin(was, w)) / d : 1.0 - pow(tanh((f - 1.15) / w), 2.0); was = f;
    thin += (1.0 - uAirK.x / max(m.w, uAirK.x)) * ds * trans;
    float edge = uGo.w * smoothstep(0.0, 0.05, min(min(min(q.x, uBoxN.x - q.x), min(q.z, uBoxN.z - q.z)), uBoxN.y - q.y) / uBoxN.x);   // live_burn lets flames end before the walls of the box; what smoke is left thins out
    float hot = smoothstep(1300.0, 1700.0, T), sheet = m.z * smoothstep(0.03, 0.16, m.z) * (g + mix(0.12, 0.04, rough) * smoothstep(1.0, 1.6, f)) * hot * edge, ks = m.z * uLook.y * 0.6 * smoothstep(1250.0, 900.0, T) * edge, kf = sheet * uLook.x * 3.3, k = kf + ks;
    if (k > 0.001) {
      float cut = 1.0 - exp(-k * ds), mean = trans * (1.0 - 0.5 * cut), h = clamp((T - 1450.0) / 550.0, 0.0, 1.0);
      light += mean * sheet * ds * mix(120.0, 130.0, rough) * uLook.z * mix(0.05, 1.0, h * h) * mix(vec3(1.0, 0.09, 0.004), vec3(1.0, 0.29, 0.032), h);
      if (ks > 0.0) {
        vec4 l = field(uShade, q * 0.5, uBoxN.xyz * 0.5);
        vec3 lit = (vec3(1.55, 1.38, 1.12) * l.x + vec3(0.36, 0.44, 0.56) * l.y + vec3(0.06)) * day + vec3(1.0, 0.36, 0.08) * l.z * 0.4;
        light += trans * cut * ks / k * uTone.rgb * lit;
      }
      trans *= 1.0 - cut; if (trans < 0.01) { trans = 0.0; break; }
    }
    t += ds;
  }
  // A camera set for the scene: where much hot soot lies one behind another it takes the flame as cream white, thin sheets stay orange.
  float L = light.r; light *= 0.45 + 1.4 * L / (L + 4.0); light.g += 0.025 * light.r * light.r / (1.0 + 0.10 * light.r); light.b += 0.10 * light.g * light.g / (1.0 + 0.10 * light.g);
  return vec4(light, trans);
}
void main(){
  vec3 rd = normalize(vW - uEye), inv = 1.0 / (rd + vec3(1e-5)), size = uBoxN.xyz * uBoxAt.w, ta = (uBoxAt.xyz - uEye) * inv, tb = (uBoxAt.xyz + size - uEye) * inv, tn = min(ta, tb), tf = max(ta, tb);
  float t0 = max(max(max(tn.x, tn.y), tn.z), uLens.x), end = min(min(tf.x, tf.y), tf.z), t1 = min(end, sceneFar(rd)); if (t1 <= t0) discard;
  float dx = uBoxAt.w, ds = dx * uAirK.w, jit = fract(52.9829189 * fract(dot(gl_FragCoord.xy, vec2(0.06711056, 0.00583715))));
  if (uTone.w == 0.0) { float thin; o = flame(rd, t0, t1, jit, thin); oBend = vec4(thin, 0.0, 0.0, 1.0); if (o.a > 0.998 && thin < 1e-4 && o.r < 0.002) discard; return; }
  vec3 light = vec3(0.0); float trans = 1.0, thin = 0.0, day = daylight().r;
  float wide = 2.0 * dx;   // the shapes that noise adds here go by the cells of the velocity
  vec3 axis = normalize(uGo.xyz + vec3(0.0, 1e-3, 0.0)); float blur = 0.25 * length(uGo.xyz) * 0.018 / dx, t = t0 + jit * ds;
  for (int i = 0; i < 260 && t < t1; i++) {
    vec3 p = uEye + rd * t, q = (p - uBoxAt.xyz) / dx; vec4 a = field(uField, q, uBoxN.xyz);
    if (a.w < uAirK.x + 8.0 && a.z < 0.004) { t += ds * 1.6; continue; }
    // Shapes finer than a cell: the place is bent by noise that goes with the gas, is drawn out along its way and is born again and again.
    float T0 = uAirK.z * 1.7, w = abs(fract(T0) * 2.0 - 1.0); vec3 pa = p - uGo.xyz * (fract(T0) / 1.7), pb = p - uGo.xyz * (fract(T0 + 0.5) / 1.7);
    float foot = smoothstep(2.0, 16.0, q.y);   // on the ground the fire holds on to what burns: bent less there, or the rim of a pool becomes a straight fold
    vec3 n0 = (pa - 0.66 * axis * dot(pa, axis)) / wide * 0.055, n1 = (pb - 0.66 * axis * dot(pb, axis)) / wide * 0.055 + 0.37;
    vec3 bend = mix(textureLod(uNoise, n0, 0.0).rab, textureLod(uNoise, n1, 0.0).rab, w) - 0.5; { float al = dot(bend, axis); bend -= axis * (al + 1.0 * max(0.22 - abs(al), 0.0)); }   // drawn out only the way the gas goes, most along sharp ridges: points at the tips, broad bows at the foot
    vec3 at = q + bend * mix(2.4, 8.4, foot);
    float fine = smoothstep(3.0, 9.0, wide / (uPix * t));   // so near that a cell is many dots wide: folds of the sheet that are smaller still
    if (fine > 0.0) at += fine * 4.8 * (mix(textureLod(uNoise, n0 * vec3(2.7) + 0.13, 0.0).brg, textureLod(uNoise, n1 * vec3(2.7) + 0.61, 0.0).brg, w) - 0.5);
    vec4 m = 0.5 * (field(uField, at - axis * blur, uBoxN.xyz) + field(uField, at + axis * blur, uBoxN.xyz));   // as long as a camera's shutter is open
    float torn = 1.0, fold = 0.0;
    if (uTone.w > 0.0 && m.z > 0.002) {   // the rim of the cloud is smeared over a few cells: billows, seen as knobs with narrow folds between them, give it back its edge
      vec3 ka = pa / wide * 0.10 + bend * 0.25, kb = pb / wide * 0.10 + bend * 0.25 + 0.37;
      float b0 = mix(textureLod(uNoise, ka, 0.0).g, textureLod(uNoise, kb, 0.0).g, w), b1 = mix(textureLod(uNoise, ka * 2.7, 0.0).g, textureLod(uNoise, kb * 2.7 + 0.61, 0.0).g, w), b2 = mix(textureLod(uNoise, ka * 6.3, 0.0).g, textureLod(uNoise, kb * 6.3 + 0.21, 0.0).g, w);
      float knob = clamp((b0 * 0.50 + b1 * 0.33 + b2 * 0.17 - 0.53) * 2.6 + 0.5, 0.0, 1.0);
      m.z *= smoothstep(0.0, 0.25, m.z * (uTone.w > 1.0 ? uTone.w : mix(2.6, 7.0, smoothstep(1300.0, 900.0, m.w))) - (1.0 - knob) * 0.95);
float grain = (clamp((b0 * 0.55 + b1 * 0.30 + b2 * 0.15 - 0.53) * 2.8 + 0.5, 0.0, 1.0) - mix(0.66, 0.70, min(uTone.w, 1.0)));   // the ridges have met the cold air, the hollows look into the heat
      if (uTone.w < 1.0) {   // a young ball of fuel: a few great billows with smaller ones on them; where two meet a fold goes deep, filled with soot that has cooled
        float g0 = mix(textureLod(uNoise, ka * 0.26, 0.0).g, textureLod(uNoise, kb * 0.26, 0.0).g, w), g1 = mix(textureLod(uNoise, ka * 0.62 + 0.4, 0.0).b, textureLod(uNoise, kb * 0.62 + 0.7, 0.0).b, w);
        float young = 1.0 - smoothstep(0.75, 1.0, uTone.w), big = smoothstep(0.0, 0.11, abs(g0 - 0.5)), mid = smoothstep(0.0, 0.10, abs(g1 - 0.5));
        fold = young * (1.0 - big * mix(0.45, 1.0, mid));
        m.z *= 1.0 - 0.75 * fold * smoothstep(1.0, 0.3, m.z);
        grain = mix(grain, 0.5 * grain + 0.10 + 0.75 * fold - 0.5 * (g0 - 0.5), young);
      }
      m.y += 1000.0 * grain * smoothstep(0.0, 0.3, m.z);
      torn = mix(smoothstep(0.44, 0.60, mix(textureLod(uNoise, ka * 0.42, 0.0).r, textureLod(uNoise, kb * 0.42, 0.0).r, w) * 0.7 + b0 * 0.3), 1.0, smoothstep(0.6, 1.0, uTone.w));   // soot comes to the skin in patches first
    }
    thin += (1.0 - uAirK.x / max(a.w, uAirK.x)) * ds * trans;
    float side = min(min(min(q.x, uBoxN.x - q.x), min(q.z, uBoxN.z - q.z)), uBoxN.y - q.y), edge = smoothstep(0.0, 0.15 * uBoxN.x, side + min(side, 12.0) * 4.0 * bend.x) * uGo.w;   // what leaves the box thins out in shreds, not at a wall
    // Where soot has only begun, at the foot, or has nearly burnt away, at the tips, the flame is faint.
    // Soot glows in the sheet where fuel meets air (Burke and Schumann 1928); richer gas within it is dark and clear.
    float f = m.x / ZST, T = uAirK.x + max(0.0, rise(clamp(m.x, 0.0, 1.0)) - 0.7 * m.y), b = (f - uLook.w) / (f > uLook.w ? 0.66 : 0.36), sheet = m.z * smoothstep(0.0, 0.55, m.z) * exp(-b * b) * smoothstep(1480.0, 1780.0, T) * edge;   // scraps that cool go out
    float kf = sheet * uLook.x * mix(2.0, 1.0, smoothstep(1400.0, 1760.0, T)),
      ks = m.z * uLook.y * (uTone.w > 0.0 ? smoothstep(1560.0, 1150.0, T) * max(min(uTone.w, 1.0) * torn, fold) : smoothstep(1250.0, 900.0, T)) * edge, k = kf + ks;
    if (sheet + ks > 0.001) {
      float cut = 1.0 - exp(-k * ds), mean = trans * (1.0 - 0.5 * cut); vec3 c = blackbody(T), hue = blackbody(0.55 * T + 760.0); c = hue * (c.r / max(hue.r, 1e-4));  c = vec3(c.r, c.g * mix(0.56, 0.62, day), c.b * 0.6);
      light += mean * sheet * ds * uLook.z * c;                 // light and opacity are set apart: how a camera sees a thin bright flame by day
      if (ks > 0.0) {
        vec4 l = field(uShade, q * 0.5, uBoxN.xyz * 0.5);       // what gets here of the sun, of the sky; light of the fire around
        vec3 lit = (vec3(1.55, 1.38, 1.12) * l.x + vec3(0.36, 0.44, 0.56) * l.y + vec3(0.06)) * day + vec3(1.0, 0.36, 0.08) * l.z * 0.4;
        light += trans * cut * ks / k * uTone.rgb * lit;
      }
      trans *= 1.0 - cut; if (trans < 0.01) { trans = 0.0; break; }
    }
    t += ds;
  }
  float glare = max(light.r - 2.5 * light.b - 0.5, 0.0); light.g += 0.13 * glare * glare / (1.0 + 0.35 * glare);   // lit smoke and dust are grey and stay as they are
  light.b += 0.24 * light.g * light.g / (1.0 + 0.3 * light.g);   // what is far too bright for a camera goes to a warm white, not to lemon
  oBend = vec4(thin, 0.0, 0.0, 1.0);
  if (trans > 0.998 && thin < 1e-4 && light.r < 0.002) discard;
  o = vec4(light, trans);
}
