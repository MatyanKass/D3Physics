uniform float uNight;   // 0 day .. 1 a night with a moon
vec3 daylight(){ return mix(vec3(1.0), vec3(0.030, 0.040, 0.062), uNight); }
vec3 sky(vec3 d){
  float h = max(d.y, 0.0);
  vec3 c = mix(vec3(0.80,0.82,0.80), vec3(0.23,0.42,0.68), pow(h, 0.55));
  c = mix(c, vec3(0.34,0.36,0.30), smoothstep(0.0, -0.12, d.y));
  float s = max(dot(d, SUN), 0.0);
  return (c + vec3(1.0,0.75,0.45) * (0.25 * pow(s, 12.0) + 6.0 * smoothstep(0.9993, 0.9998, s))) * daylight();
}
vec3 tone(vec3 c){ c *= 0.70; return pow(clamp((c * (2.51 * c + 0.03)) / (c * (2.43 * c + 0.59) + 0.14), 0.0, 1.0), vec3(1.0 / 2.2)); }
vec3 untone(vec3 c){ return pow(c, vec3(2.2)) * 1.25; }
