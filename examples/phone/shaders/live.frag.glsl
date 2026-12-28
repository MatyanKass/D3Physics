// The box of burning gas, looked through from the eye to what is solid: soot that glows by its temperature and hides what is
// behind it, cold smoke in the light of the sun, the sky and the fire. oBend: how much thinner than the air the hot gas on the way is, m.
#include "hotlib.glsl"
in vec3 vW; layout(location=0) out vec4 o; layout(location=1) out vec4 oBend;
uniform vec4 uBoxAt, uBoxN;   // corner m, edge of a cell m; cells along the sides, slices in a row
uniform vec4 uLook;           // 1/m of full soot that glows, that is cold; brightness; share of the air that the fuel uses from which on soot glows
uniform vec4 uAirK;           // K of the air, heat of the flame K; time s; how finely it is stepped, cells
uniform vec4 uGo;             // m/s, how the fine shapes drift
uniform sampler2D uField, uShade;
const float ZST = 0.065;
float rise(float z){ float f = z / ZST; return uAirK.y * (f <= 1.0 ? f * (2.0 - f) * 0.5 + f * 0.5 : max((1.0 - z) / (1.0 - ZST) * 0.22, 1.0 / (1.0 + 0.42 * (f - 1.0) + 0.10 * (f - 1.0) * (f - 1.0)))); }
vec4 field(sampler2D t, vec3 p, vec3 n){
  p = clamp(p, vec3(0.5), n - 0.5); float z = p.z - 0.5, k = floor(z), k1 = min(k + 1.0, n.z - 1.0), c = uBoxN.w; vec2 s = 1.0 / vec2(textureSize(t, 0));
  return mix(textureLod(t, (vec2(mod(k, c), floor(k / c)) * n.xy + p.xy) * s, 0.0), textureLod(t, (vec2(mod(k1, c), floor(k1 / c)) * n.xy + p.xy) * s, 0.0), z - k);
}
void main(){
  vec3 rd = normalize(vW - uEye), inv = 1.0 / (rd + vec3(1e-5)), size = uBoxN.xyz * uBoxAt.w, ta = (uBoxAt.xyz - uEye) * inv, tb = (uBoxAt.xyz + size - uEye) * inv, tn = min(ta, tb), tf = max(ta, tb);
  float t0 = max(max(max(tn.x, tn.y), tn.z), uLens.x), end = min(min(tf.x, tf.y), tf.z), t1 = min(end, sceneFar(rd)); if (t1 <= t0) discard;
  float dx = uBoxAt.w, ds = dx * uAirK.w, jit = fract(52.9829189 * fract(dot(gl_FragCoord.xy, vec2(0.06711056, 0.00583715))));
  vec3 light = vec3(0.0); float trans = 1.0, thin = 0.0, day = daylight().r;
  float t = t0 + jit * ds;
  for (int i = 0; i < 260 && t < t1; i++) {
    vec3 p = uEye + rd * t, q = (p - uBoxAt.xyz) / dx; vec4 a = field(uField, q, uBoxN.xyz);
    if (a.w < uAirK.x + 8.0 && a.z < 0.004) { t += ds * 1.6; continue; }
    // shapes finer than a cell: the place is bent by noise that rises with the gas and is born again and again
    float T0 = uAirK.z * 1.7, w = abs(fract(T0) * 2.0 - 1.0); vec3 n0 = (p - uGo.xyz * (fract(T0) / 1.7)) / dx * 0.055, n1 = (p - uGo.xyz * (fract(T0 + 0.5) / 1.7)) / dx * 0.055 + 0.37;
    vec3 bend = mix(textureLod(uNoise, n0, 0.0).rab, textureLod(uNoise, n1, 0.0).rab, w) - 0.5;
    bend += 0.5 * (mix(textureLod(uNoise, n0 * 2.7, 0.0).bra, textureLod(uNoise, n1 * 2.7, 0.0).bra, w) - 0.5);
    vec4 m = field(uField, q + bend * vec3(2.6, 3.4, 2.6), uBoxN.xyz);
    thin += (1.0 - uAirK.x / max(a.w, uAirK.x)) * ds * trans;
    float side = min(min(min(q.x, uBoxN.x - q.x), min(q.z, uBoxN.z - q.z)), uBoxN.y - q.y), edge = smoothstep(0.0, 7.0, side);
    float f = m.x / ZST, T = uAirK.x + max(0.0, rise(clamp(m.x, 0.0, 1.0)) - m.y), hot = clamp((T - 1200.0) / 400.0, 0.0, 1.0), e = smoothstep(uLook.w, uLook.w + 0.5, f);
    float kf = m.z * uLook.x * hot * e, ks = m.z * uLook.y * (1.0 - hot), k = (kf + ks) * edge;
    if (k > 0.002) {
      float cut = 1.0 - exp(-k * ds); vec3 c = blackbody(T) * uLook.z * hot * hot;
      if (ks > 0.0) {
        vec4 l = field(uShade, q * 0.5, uBoxN.xyz * 0.5);   // what gets here of the sun, of the sky; light of the fire around
        vec3 lit = (vec3(1.55, 1.38, 1.12) * l.x + vec3(0.36, 0.44, 0.56) * l.y + vec3(0.06)) * day + vec3(1.0, 0.36, 0.08) * l.z * uLook.z;
        c = (camera(c) * kf + vec3(0.10, 0.096, 0.093) * lit * ks) / (kf + ks);
      } else c = camera(c);
      light += trans * cut * c; trans *= 1.0 - cut; if (trans < 0.01) { trans = 0.0; break; }
    }
    t += ds;
  }
  oBend = vec4(thin, 0.0, 0.0, 1.0);
  if (trans > 0.998 && thin < 1e-4) discard;
  o = vec4(light, trans);
}
