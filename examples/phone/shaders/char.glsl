// Wood that burns: char from the edges and the top inwards, cracked across the grain, embers in the cracks. l: the place in the
// box of half size `size` turned by rot; up_: m above its middle; uv: of the face, the boards are 0.2 m wide; ln: the normal in
// the box, without sign; s: a number of the box; burnt, glow: 0..1. Wants light.glsl.
// Blocks of unlike size: how far the nearest crack is, 0 in it, in cells; own: a number of the block.
float blocks(vec2 p, out float own) {
  vec2 i = floor(p), f = p - i; float a = 9.0, b = 9.0; own = 0.0;
  for (int y = -1; y < 2; ++y) for (int x = -1; x < 2; ++x) { vec2 c = vec2(float(x), float(y)); float h = hash(i + c); vec2 q = c + 0.1 + 0.8 * vec2(h, fract(h * 57.31)) - f; float d = max(abs(q.x), abs(q.y)) + 0.35 * min(abs(q.x), abs(q.y)); if (d < a) { b = a; a = d; own = fract(h * 13.7); } else if (d < b) b = d; }
  return b - a;
}
void burn(vec3 l, vec3 size, vec4 rot, float up_, vec2 uv, vec3 ln, float s, float burnt, float glow, float time, inout vec3 c, inout vec3 n, inout float gloss, inout float mirror, out vec3 ember) {
  float plank = floor((uv.y + 8.0) / 0.2), seam = smoothstep(0.475, 0.5, abs(fract((uv.y + 8.0) / 0.2) - 0.5));
  vec3 e = abs(l) / size; float edge = max(min(max(e.x, e.y), max(e.y, e.z)), min(e.x, e.z)), up = l.y / size.y * 0.25 * abs(unturn(rot, vec3(0.0, 1.0, 0.0)).y);
  float big = noise(uv * 5.0 + s * 31.0), charred = smoothstep(0.0, 0.25, burnt * 1.7 - (1.0 - edge) * 0.9 - big * 0.6 + up);
  // Charred wood shrinks and splits: deep wavy cracks along the grain, short ones across it, and each block again into
  // crumbs of a centimetre. Every block lies a little tilted, so some shine like satin and their neighbours are black.
  float blur = max(length(fwidth(uv)), 1e-4), own, own2;
  vec2 g = uv + 0.020 * vec2(noise(uv * 11.0 + s * 9.0) - 0.5, noise(uv * vec2(5.0, 9.0) + 5.0) - 0.5) + 0.006 * vec2(noise(uv * 60.0) - 0.5, noise(uv * 53.0 + 5.0) - 0.5);
  float d1 = blocks(g * vec2(13.0, 44.0) + s * 50.0, own), d2 = blocks(g * vec2(60.0, 105.0) + s * 20.0, own2);
  float open = 0.05 + 0.16 * smoothstep(0.35, 0.8, noise(uv * 8.0 + 3.0));
  float crack = (1.0 - smoothstep(open - blur * 25.0, open + blur * 25.0 + 0.05, d1)) * clamp(0.02 / blur, 0.0, 1.0), fine = (1.0 - smoothstep(0.03, 0.10 + blur * 60.0, d2)) * clamp(0.006 / blur, 0.0, 1.0);
  float gap = smoothstep(0.445, 0.475, abs(fract((uv.y + 8.0) / 0.2 + 0.05 * (noise(uv * vec2(9.0, 3.0) + 7.0) - 0.5)) - 0.5)), black = smoothstep(0.35, 0.9, charred), fibre = noise(uv * vec2(26.0, 260.0));
  vec3 coal = vec3(0.021, 0.021, 0.022) * (0.5 + 0.7 * own + 0.4 * own2) * (0.7 + 0.6 * fibre) * (0.65 + 0.8 * hash(vec2(plank, 5.0 + floor(s * 63.0))));
  c = mix(c, vec3(0.20, 0.105, 0.045) * (0.7 + 0.6 * noise(uv * vec2(8.0, 60.0))) * (1.0 - 0.5 * seam), smoothstep(0.0, 0.35, charred + burnt * 0.25));   // scorched brown first
  c = mix(c, coal * (1.0 - 0.9 * crack) * (1.0 - 0.55 * fine) * (1.0 - 0.95 * gap), black);
  vec2 tilt = (vec2(own, fract(own * 7.31)) - 0.5) * 0.9 + (vec2(own2, fract(own2 * 5.17)) - 0.5) * 0.5;
  n = normalize(n + turn(rot, ln.x > ln.y && ln.x > ln.z ? vec3(0.0, tilt.yx) : ln.y > ln.z ? vec3(tilt.x, 0.0, tilt.y) : vec3(tilt, 0.0)) * black * clamp(0.012 / blur, 0.0, 1.0));
  crack = max(crack, gap); gloss = mix(gloss, 0.26 * (1.0 - crack), black); mirror = mix(mirror, 0.045 * (1.0 - crack), black);
  // ash: a thin uneven grey film, left where the coal has burnt longest
  float ash = smoothstep(0.48, 0.80, 0.55 * noise(uv * 4.0 + s * 23.0) + 0.30 * noise(uv * 23.0) + 0.15 * own2 + 0.18 * smoothstep(0.88, 0.99, edge)) * (0.35 + 0.65 * noise(uv * 90.0));
  c = mix(c, vec3(0.34, 0.335, 0.325), black * smoothstep(0.6, 1.0, burnt) * ash * 0.6 * (1.0 - crack));
  // embers: a few patches, most at the lower edges and corners; they swell and fade slowly as the air comes and goes
  float low = clamp(0.5 - up_ / (2.0 * size.y), 0.0, 1.0), where = 0.60 * noise(uv * 4.3 + s * 17.0) + 0.25 * noise(uv * 13.0) + 0.16 * smoothstep(0.80, 1.0, edge) + 0.14 * low;
  float breath = 0.75 + 0.25 * sin(time * 0.9 + 9.0 * noise(uv * 3.0 + s * 40.0)) * sin(time * 0.37 + s * 40.0), hot = glow * black * smoothstep(0.58, 0.95, where) * breath * (1.0 + 1.2 * uNight);   // an eye used to the dark sees them twice as bright
  ember = hot * (crack * smoothstep(0.35, 0.75, noise(uv * 31.0 + 8.0)) * (0.25 + 0.75 * own) * vec3(2.6, 0.42, 0.03) + own2 * own2 * own2 * smoothstep(0.35, 0.9, hot) * vec3(0.9, 0.10, 0.006));
}
