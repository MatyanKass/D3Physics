uniform sampler2D uFill, uWave, uGo, uTile, uRipple, uLook; uniform vec4 uGrid, uPhase; uniform float uTime; uniform int uQ;
// how much of a place is covered: x cover, y how thick. F: foam of the physics
vec2 foamOne(vec2 p, float F, float far){
  vec4 t = texture(uTile, p / 2.56), s = uQ > 0 ? texture(uTile, p.yx / 0.97 + 0.37) : t; float wide = texture(uTile, p.yx / 7.3 + 0.2).a;
  float L = t.r * 0.86 + s.r * 0.18, G = clamp(F * (0.45 + 1.1 * wide) + 0.35 * F * (t.a - 0.5), 0.0, 1.0);
  float soft = 0.07 + 0.012 * far, lace = smoothstep(-soft, soft, L - 1.02 + 1.12 * smoothstep(0.10, 0.95, G));
  float ring = max(t.g * smoothstep(0.0, 0.06, 1.5 * G + 0.02 - t.b), uQ > 0 ? s.g * smoothstep(0.0, 0.06, 1.8 * G - s.b) : 0.0) * smoothstep(0.004, 0.03, F);
  return vec2(max(lace, ring * 0.8), lace * G);
}
vec2 foamAt(vec2 p, vec4 go, float F, float far){
  if (F < 0.004) return vec2(0.0);
  vec2 a = foamOne(p - go.xy + uPhase.xy, F, far); if (uQ < 1) return a;
  return mix(foamOne(p - go.zw + uPhase.xy * 1.7 + 0.9, F, far), a, uPhase.z);
}
vec3 foamLight(vec3 p, vec3 n, float thick){ float s = shade(p, vec3(0.0, 1.0, 0.0)); return vec3(0.90,0.92,0.93) * (mix(vec3(0.30,0.34,0.40), vec3(0.36,0.43,0.54), n.y) * 1.15 + vec3(1.55,1.38,1.12) * max(dot(n, SUN), 0.0) * s) * (0.72 + 0.28 * thick) * daylight(); }
