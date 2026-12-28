// A cloud, marched. What is where and how much sun and sky gets there comes from the physics as two 3D textures
// (HotVolumes); noise carves the billows that are finer than its cells. The noise moves and grows with the cloud.
#include "hotlib.glsl"
in vec3 vW; out vec4 o;
uniform sampler3D uMatter, uGlow;
uniform vec4 uBoxAt, uBoxN;     // corner m, edge of a cell m; cells along the sides
uniform vec4 uCloud, uDrift;    // middle, size m; how far the gas moved through the middle m, how thick the cloud is 1/m
uniform vec4 uSoil;             // colour of the dust; seed
uniform vec4 uSky;              // light of the sun, of the sky (1: day); spare
uniform int uSteps, uOct;
float od(float x){ return 1.0 / max(x, 0.004) - 1.0; }
void main(){
  vec3 rd = normalize(vW - uEye), inv = 1.0 / (rd + vec3(1e-5)), size = uBoxN.xyz * uBoxAt.w;
  vec3 ta = (uBoxAt.xyz - uEye) * inv, tb = (uBoxAt.xyz + size - uEye) * inv, tn = min(ta, tb), tf = max(ta, tb);
  float t0 = max(max(max(tn.x, tn.y), tn.z), uLens.x), t1 = min(min(min(tf.x, tf.y), tf.z), sceneFar(rd));
  if (t1 <= t0) discard;
  float ds = (t1 - t0) / float(uSteps), jit = fract(52.9829189 * fract(dot(gl_FragCoord.xy, vec2(0.06711056, 0.00583715))));
  // a billow is a third of the cloud across, but neither finer than the hand nor larger than a car
  float tile = clamp(1.35 * uCloud.w, 0.9, 6.5);
  vec3 foot = vec3(uCloud.x, uBoxAt.y, uCloud.z), light = vec3(0.0); float trans = 1.0;
  // long steps through clear air, short ones through what is thick
  float t = t0 + jit * ds, go = ds;
  for (int i = 0; i < uSteps * 2; i++) {
    t += i == 0 ? 0.0 : go; if (t > t1) break;
    go = ds;
    vec3 p = uEye + rd * t, q = (p - uBoxAt.xyz) / size;
    vec3 at = (p - uCloud.xyz - uDrift.xyz) / tile + uSoil.w * vec3(3.7, 1.9, 5.3);
    vec4 n = textureLod(uNoise, at, noiseLod(1.0 / tile, t));
    q += (n.rba - 0.5) * 2.0 / uBoxN.xyz;   // the cells must not be seen
    vec4 m = textureLod(uMatter, q, 0.0);
    vec3 k = m.rgb * m.rgb * 24.0; float e = k.r + k.g + k.b;
    if (e < 0.003) continue;
    go = ds * 0.5;
    vec4 g = textureLod(uGlow, q, 0.0);
    vec4 n2 = uOct > 1 ? textureLod(uNoise, at * 2.63 + n.rbr * 0.22 + 0.31, noiseLod(2.63 / tile, t)) : n;
    float bill = n.g * 0.56 + n2.g * 0.44;
    if (uOct > 1) bill = bill * 0.80 + 0.20 * textureLod(uNoise, at * 7.1 + n2.b * 0.25, noiseLod(7.1 / tile, t)).g;
    // young soil flies in rays from the charge
    float ray = k.g / e * smoothstep(0.55, 0.95, g.a);
    if (ray > 0.01) { vec3 v = p - foot; float r = length(v); vec4 s = textureLod(uNoise, v / max(r, 0.05) * 1.7 + r / tile * 0.10, noiseLod(1.7 / max(r, 0.3), t)); bill = mix(bill, s.g * 0.65 + n2.g * 0.35, ray); }
    bill = clamp((bill - 0.53) * 2.6 + 0.5, 0.0, 1.0);
    float s = 1.0 - exp(-1.25 * sqrt(e / clamp(uDrift.w, 0.02, 2.0))), old = 1.0 - g.a;
    float body = smoothstep(0.0, mix(0.22, 0.60, old), s - (1.0 - bill) * mix(0.72, 0.80, old));
    e *= body * 1.7;
    if (e < 0.003) continue;
    vec3 mix_ = k / max(k.r + k.g + k.b, 1e-4);
    vec3 albedo = mix_.r * vec3(0.115, 0.112, 0.110) + mix_.g * uSoil.rgb + mix_.b * mix(vec3(0.93), uSoil.rgb * 1.5, smoothstep(0.0, 0.15, mix_.g));   // mist that carries dust has its colour
    // light that has been scattered many times gets deeper than a straight ray, the more the whiter the smoke
    float white = max(albedo.r, albedo.g), a = od(g.r), h = od(g.g), many = 0.18 + 0.45 * white;
    float relief = uOct > 1 ? clamp(0.5 + 2.4 * (n.g - textureLod(uNoise, at + SUN * 0.05, noiseLod(1.0 / tile, t)).g) + 1.1 * (n2.g - 0.53), 0.0, 1.0) : bill;
    float sun = (mix(exp(-a * 0.8), exp(-a * 0.16), many)) * (0.40 + 1.15 * relief);
    float open = mix(exp(-h * 0.7), 1.0 / (1.0 + 0.35 * h), many) * (0.62 + 0.55 * bill);
    vec3 c = albedo * (vec3(1.55, 1.38, 1.12) * sun * 0.95 * uSky.x + (vec3(0.36, 0.44, 0.56) * open + vec3(0.13, 0.115, 0.09) * (0.35 + 0.65 * open)) * uSky.y);
    c += albedo * glowAround(p) * mix(0.15, 0.06, uNight) * (0.45 + 0.8 * relief) * exp(-0.25 * e);
    if (m.a > 0.02) {   // glowing soot. Its skin, that the air has reached, is colder than what lies under it.
      float T = 600.0 + 2000.0 * m.a, mot = clamp(bill * 0.55 + n2.r * 0.35 + (n.b - 0.5) * 0.8 + 0.12, 0.0, 1.0);
      float tp = 293.0 + (T - 293.0) * (0.55 + 0.62 * mot);
      float fresh = g.b;
      vec3 b = blackbody(min(tp > 1250.0 ? 1250.0 + (tp - 1250.0) * mix(0.55, 1.0, fresh) : tp, 2600.0));
      c = c * (1.0 - 0.7 * smoothstep(900.0, 1300.0, tp)) + b * mix(0.32, 1.6, fresh) * smoothstep(720.0, 950.0, tp);
    }
    float cut = 1.0 - exp(-e * go * smoothstep(0.1, 0.9, t));
    light += trans * cut * c; trans *= 1.0 - cut;
    if (trans < 0.012) { trans = 0.0; break; }
  }
  if (trans > 0.997) discard;
  o = hotOut(light, 1.0 - trans);
}
