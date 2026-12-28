#include "common.glsl"
#include "light.glsl"
#include "wet.glsl"
#include "char.glsl"
uniform float uWetCar;   // this model is a car
uniform sampler2D uBehind; uniform mat4 uView;   // the picture so far, for drops on glass
in vec3 vP, vN; in vec2 vUv; in float vAo; flat in vec4 fTint, fLamps, fRot, fAt; out vec4 o;
uniform float uTime;
uniform sampler2D uTex; uniform vec4 uBase, uSurf, uGlow; uniform vec2 uKind;
// uBase: colour, alpha. uSurf: roughness, metal, lacquer, bump. uGlow: light, which lamp (0 always). uKind: takes the tint, has holes (1 leaves, 2 the far picture of a tree)
vec3 around(vec3 r, float rough){   // what a surface sees in the direction r: sharp sky for smooth ones, its mean for rough ones
  vec3 even = mix(vec3(0.20,0.19,0.16), vec3(0.42,0.50,0.60), smoothstep(-0.6, 0.6, r.y)) * daylight();
  return mix(sky(r), even, smoothstep(0.15, 0.75, rough));
}
vec3 share(vec3 f0, float rough, float nv){   // of the light around that is reflected; fit of B. Karis, "Physically Based Shading on Mobile", 2014
  vec4 r = rough * vec4(-1.0, -0.0275, -0.572, 0.022) + vec4(1.0, 0.0425, 1.04, -0.04);
  float a = min(r.x * r.x, exp2(-9.28 * nv)) * r.x + r.y; vec2 k = vec2(-1.04, 1.04) * a + r.zw; return f0 * k.x + k.y;
}
float glint(float nh, float rough){ float a = max(rough * rough, 0.003), q = nh * nh * (a * a - 1.0) + 1.0; return min(a * a / (3.14159 * q * q), 60.0); }
void main(){
  vec4 t = texture(uTex, vUv); if (uKind.y > 0.5 && t.a < 0.5) discard;
  vec3 n0 = normalize(vN) * (gl_FrontFacing || uKind.y > 0.5 ? 1.0 : -1.0)   /* leaves have the normals of the whole crown */, n = n0, d = normalize(vP - uEye);
  if (uSurf.w > 0.0) {   // the height in the texture as a slope, from the neighbours on the screen; gone in the distance
    vec3 px = dFdx(vP), py = dFdy(vP), a = cross(py, n0), b = cross(n0, px); float det = dot(px, a), hx = dFdx(t.a), hy = dFdy(t.a), far = length(vP - uEye);
    n = normalize(abs(det) * n0 - 0.004 * uSurf.w * exp(-far * 0.12) * sign(det) * (hx * a + hy * b) + n0 * 1e-9);
  }
  vec3 base = (uKind.x > 0.5 ? mix(uBase.rgb, fTint.rgb, fTint.a) : uBase.rgb) * t.rgb * 2.0;
  float rough = uSurf.x, metal = uSurf.y, nl = max(dot(n, SUN), 0.0), nv = max(dot(n, -d), 0.02), s;
  if (uKind.y > 0.5) {   // light comes through leaves; the crown's own shadow is looked up a little nearer to the sun, a far picture has it painted in
    nl = max(0.0, dot(n, SUN) * 0.6 + 0.4) * (0.35 + 0.65 * vAo); s = uKind.y > 1.5 ? 1.0 : shade(vP + SUN * 0.35, n0);
  } else s = dot(n0, SUN) > 0.0 ? shade(vP, n0) : 0.0;
  vec3 ember = vec3(0.0);
  if (fLamps.w < 0.0) {   // a crate that burns or has burnt (Wardrobe::put): lamps are its number, embers, 0, -char
    vec3 l = unturn(fRot, vP - fAt.xyz), ln = abs(unturn(fRot, n0)); float soft = 1.0 - rough, shine = 0.0;
    vec2 uv = ln.x > ln.y && ln.x > ln.z ? l.zy : ln.y > ln.z ? l.xz : l.xy;
    burn(l, vec3(0.4 * abs(fAt.w)), fRot, vP.y - fAt.y, uv, ln, fLamps.x, -fLamps.w, fLamps.y, uTime, base, n, soft, shine, ember);
    rough = clamp(1.0 - soft, 0.3, 1.0); metal *= 1.0 + fLamps.w; nl = max(dot(n, SUN), 0.0); nv = max(dot(n, -d), 0.02);
  }
  Wet w = Wet(0.0, 0.0, 1.0, n, vec3(0.0), 0.0, vec3(0.0));
  float lacquer = uSurf.z;
  if (uWetCar > 0.5) {
    w = wetSurface(vP, n, normalize(vN), s, uSurf.z > 0.0 || uBase.a < 1.0 || uSurf.y > 0.5 ? 0.0 : 1.0);
    base *= w.dark; n = w.n; lacquer = max(lacquer, w.gloss * 0.9);
    nl = max(dot(n, SUN), 0.0); nv = max(dot(n, -d), 0.02);
  } else if (uKind.y < 0.5) { float wl = drowned(vP); base *= mix(1.0, 0.5, wl); rough = mix(rough, 0.15, wl); }
  vec3 f0 = mix(vec3(0.04 * (1.0 - 0.9 * max(w.film, w.cover))), base, metal),   /* under water (n 1.33) plastic mirrors a tenth; the water itself is the clear coat below */ body = base * (1.0 - metal), h = normalize(SUN - d), sun = vec3(1.55,1.38,1.12) * s * daylight();
  vec3 amb = mix(vec3(0.16,0.15,0.13), vec3(0.34,0.42,0.54), n.y * 0.5 + 0.5) * vAo * daylight();
  float open = clamp(vAo * 1.6 - 0.15, 0.0, 1.0);   // a corner that sees little sky does not mirror it either
  vec3 mirror = around(reflect(d, n), rough) * share(f0, rough, nv) * open + f0 * sun * glint(max(dot(n, h), 0.0), rough) * nl * 0.8;
  vec3 c = body * (amb + sun * nl);
  c += base * hotLight(vP, n);
  c += mirror; float alpha = uBase.a;
  if (uBase.a < 1.0 && !gl_FrontFacing) { c = body * (amb + sun * nl) * 0.3; lacquer = 0.0; mirror *= 0.15; }   // a pane from inside mirrors the dark cab, not the sky
  if (lacquer > 0.0) {   // the clear coat, or the water on it
    vec3 nc = max(w.film, w.cover) > 0.0 ? n : n0;
    float f = lacquer * (0.04 + 0.96 * pow(1.0 - max(dot(nc, -d), 0.0), 5.0)); vec3 r = reflect(d, nc);
    c = c * (1.0 - f) + f * around(r, 0.0) * open + lacquer * sun * 0.04 * glint(max(dot(nc, h), 0.0), 0.08);
  }
  c += w.add + ember;
  float lamp = uGlow.w < 0.5 ? 1.0 : uGlow.w < 1.5 ? fLamps.x : uGlow.w < 2.5 ? fLamps.y : uGlow.w < 3.5 ? fLamps.z : max(fLamps.w, 0.0);
  c += uGlow.rgb * lamp * t.rgb * 2.0;
  if (alpha < 1.0) {
    alpha = clamp((gl_FrontFacing ? alpha : 0.3 * alpha) + (gl_FrontFacing ? 0.96 : 0.2) * pow(1.0 - nv, 5.0) + dot(mirror, vec3(0.33)) * 0.25, 0.0, 1.0);
    if (w.cover + w.film > 0.0) {   // water on a pane is clear and bends what is behind it: a drop shows it upside down
      vec2 at = gl_FragCoord.xy / vec2(textureSize(uBehind, 0)); vec4 q = uView * vec4(w.lean, 0.0);
      vec3 seen = textureLod(uBehind, clamp(at - q.xy * mix(0.03, 0.10, w.cover), 0.002, 0.998), 0.0).rgb;   // toned already
      float on = max(w.cover, 0.7 * w.film);
      vec3 bent = mix(seen * mix(1.0, clamp(w.dark, 0.0, 1.4), 0.8 * w.cover), tone(c), alpha) + (gl_FrontFacing ? 0.5 : 0.25) * w.add;
      float all = mix(alpha, 1.0, on); o = vec4(mix(tone(c) * alpha, bent, on) / max(all, 1e-3), all); return;
    }
  }
  float far = length(vP - uEye);
  o = vec4(tone(mix(c, sky(vec3(d.x, max(d.y, 0.01), d.z)), 1.0 - exp(-far * far * 0.000006))), alpha);
}
