// The water of one open vessel, from the columns of the physics (demo_vessel_cells). uB: middle and floorX; turn; half size and
// floorZ; -; -, damp, slot, height of its rim over its middle. uShut: 1 where a side (-x, +x, -z, +z) is closed far above the rim.
// uColumns: 8 fields of 16 x 16 one over the other, each with a border of 2; x: height of the surface over the middle, y: depth,
// z: white by air, w: wet floor.
uniform vec4 uB[5], uShut; uniform highp sampler2D uColumns;
vec4 columns(vec2 at){   // smooth in height and slope: a B-spline of third degree, by four looks between texels
  vec2 p = at * 16.0 - 0.5, i = floor(p), f = p - i, g = 1.0 - f;
  vec2 w0 = g * g * g / 6.0, w1 = (4.0 - 3.0 * f * f * (2.0 - f)) / 6.0, w2 = (4.0 - 3.0 * g * g * (2.0 - g)) / 6.0, w3 = f * f * f / 6.0, a = w0 + w1, b = w2 + w3;
  vec2 s = 1.0 / vec2(20.0, 160.0), o = i + 2.5 + vec2(0.0, 20.0 * uB[4].z), l = (o - 1.0 + w1 / a) * s, r = (o + 1.0 + w3 / b) * s;
  return (textureLod(uColumns, l, 0.0) * a.x + textureLod(uColumns, vec2(r.x, l.y), 0.0) * b.x) * a.y + (textureLod(uColumns, vec2(l.x, r.y), 0.0) * a.x + textureLod(uColumns, r, 0.0) * b.x) * b.y;
}
