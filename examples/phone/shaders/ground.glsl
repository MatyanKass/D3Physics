vec3 groundColor(vec3 p, vec2 vR, float detail){
  float g1 = noise(p.xz * 0.11), g2 = noise(p.xz * 1.7), g3 = mix(0.5, noise(p.xz * 11.0), detail);
  vec3 grass = mix(vec3(0.17,0.25,0.08), vec3(0.36,0.37,0.14), g1 * 0.7 + g2 * 0.3) * (0.7 + 0.6 * g3);
  vec3 tar = vec3(0.115,0.118,0.125) * (0.85 + 0.35 * g3 + 0.12 * g1);
  float side = abs(vR.x), r = length(p.xz), road = 1.0 - smoothstep(7.9, 8.3, side), yard = 1.0 - smoothstep(65.5, 66.3, r);
  vec3 line = vec3(0.80,0.78,0.70);
  float paint = max(smoothstep(0.14, 0.08, side) * step(0.5, fract(vR.y / 8.0)), smoothstep(0.12, 0.07, abs(side - 7.2)));
  tar = mix(tar, line, paint * road * 0.85);
  vec2 q = abs(fract(p.xz / 10.0 + 0.5) - 0.5) * 10.0; tar = mix(tar, line, (1.0 - road) * yard * smoothstep(0.07, 0.03, min(q.x, q.y)) * 0.28 * detail);
  float kerb = road * smoothstep(7.4, 7.5, side); if (kerb > 0.0) tar = mix(tar, mix(vec3(0.62,0.10,0.07), line, step(0.5, fract(vR.y / 3.0))), kerb * 0.9);
  vec3 c = mix(grass, tar, max(road, yard));
  // sand: around the pond, blown a little over the tar
  float sand = max(smoothstep(-0.005, -0.03, p.y + 0.02 * g2), smoothstep(1.6, 0.4, max(abs(p.x - 34.0), abs(p.z + 38.0)) - 15.6 + 1.2 * g2)) * (1.0 - road);
  return mix(c, vec3(0.64,0.52,0.35) * (0.80 + 0.22 * g3 + 0.14 * g2 + 0.06 * noise(p.xz * 60.0) * detail), sand);
}
