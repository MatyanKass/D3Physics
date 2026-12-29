#include "common.glsl"
#include "light.glsl"
#include "water.glsl"
#include "hollows.glsl"
in vec3 vP; flat in vec3 vWall; out vec4 o;
// The picture without the water and its depths (only with uQ > 0). uLens: (f + n) / (n - f) and 2 f n / (n - f) of the lens.
// uRise: the heights (y) of the view's axes: forwards, and to the right and the upper rim of the picture at a distance of 1.
uniform sampler2D uBehind; uniform highp sampler2D uDepth; uniform vec2 uLens; uniform vec3 uRise;
// What the picture shows at uv. x: m behind the water here, below 0 it stands before it; y: m below the water here
vec2 room(vec2 uv){
  float z = uLens.y / (textureLod(uDepth, uv, 0.0).r * 2.0 - 1.0 + uLens.x); vec2 q = uv * 2.0 - 1.0;
  return vec2(z - 1.0 / gl_FragCoord.w, vP.y - uEye.y - z * (uRise.x + q.x * uRise.y + q.y * uRise.z));
}
// 1: light bent at the water can come from there
float reached(vec2 r){ return smoothstep(0.0, 0.10, r.x) * smoothstep(-0.08, 0.0, r.y); }
// The windscreen leans back over the front of the room: no water before it. l: in the room, h: its half size.
bool screened(vec3 l, vec3 h){ return l.z > h.z - 1.3 * max(0.0, l.y - 0.24 * h.y); }
// Water behind the panes of a car, seen from the side: what stands in it fades with the way of the ray through the room.
vec4 roomful(){
  int k = uIn.y * 5; vec3 d = normalize(vP - uEye); if (dot(d, vWall) > -0.02 || uVes[k + 4].y >= 0.0) discard;
  vec3 h = uVes[k + 2].xyz, l = unturn(uVes[k + 1], vP - uVes[k].xyz); if (screened(l - vec3(0.0, 0.0, 0.002), h)) discard;
  vec3 v = unturn(uVes[k + 1], d), t = (h * sign(v) - l) / (v + sign(v) * 1e-5 + 1e-7);
  vec4 p = uVes[k + 3]; float over = dot(d, p.xyz), below = p.w - dot(p.xyz, vP - uVes[k].xyz), way = min(min(max(t.x, 0.0), max(t.y, 0.0)), max(t.z, 0.0));
  if (over > 1e-4) way = min(way, max(below, 0.0) / over);
  vec2 uv = gl_FragCoord.xy / vec2(textureSize(uBehind, 0)); if (uQ > 0) way = min(way, max(room(uv).x, 0.0) * length(vP - uEye) * gl_FragCoord.w);
  vec3 lightIn = (vec3(0.34,0.42,0.54) + vec3(1.55,1.38,1.12) * SUN.y * shade(vP + vec3(0.0, 0.8, 0.0), vec3(0.0, 1.0, 0.0))) * 0.45 * daylight(), c = untone(textureLod(uBehind, uv, 0.0).rgb);
  c = mix(c * exp(-vec3(0.95, 0.20, 0.17) * 1.6 * way), vec3(0.075, 0.150, 0.130) * lightIn, 1.0 - exp(-1.5 * way));
  c += vec3(0.30, 0.36, 0.38) * lightIn * smoothstep(0.022, 0.006, below) * smoothstep(0.0, 0.05, way);   // the line it draws on the pane
  return vec4(tone(c), 1.0);
}
void main(){
  vec2 q = (vP.xz - uGrid.xy) / uGrid.z, place = vP.xz; vec4 f, m, go = vec4(0.0); float depth, crest = 0.0, drowned = 1.0, cab = 0.0, side = 1.0;
  if (uIn.y >= 0 && dot(vWall, vWall) > 0.5) { o = roomful(); return; }
  if (uIn.y < 0) {
    f = texture(uFill, q); m = texture(uWave, q); go = texture(uGo, q); crest = vP.y - uGrid.w; depth = crest - f.g; if (depth < 0.0005 || hollow(vP)) discard;
  } else {   // water in a vessel: its patterns go along with it, what lies in it is no thing in the pond
    int k = uIn.y * 5; vec3 l, n0 = uVes[k + 3].xyz; if (!inside(uIn.y, vP, l)) discard;
    float foamy = uVes[k + 4].y; if (foamy < 0.0) { foamy = -1.0 - foamy; cab = 1.0; } f = vec4(0.0, 0.0, 0.0003 * foamy, 0.3 * foamy); m = vec4(-n0.xz / max(n0.y, 0.2), vP.y, 0.25 + 1.5 * foamy);
    place = l.xz; depth = l.y + uVes[k + 2].y;
    if (cab > 0.5) { if (screened(l, uVes[k + 2].xyz)) discard; float up = depth / (2.0 * uVes[k + 2].y); vec2 w = uVes[k + 2].xz * mix(vec2(uVes[k].w, uVes[k + 2].w), vec2(1.0), up) - abs(l.xz); side = smoothstep(0.0, 0.07, min(w.x, w.y)); }   // no hard end where no wall is drawn
    drowned = 0.0; if (depth < 0.0005) discard;
  }
  float far = length(vP - uEye), edge = smoothstep(0.0, 0.03, depth), speed = m.a; vec3 d = (vP - uEye) / far;
  // ripples smaller than a cell: carried by the water, higher in fast water, and a light wind over all
  float own = uIn.y >= 0 ? 1.0 : 0.0, behind = 1.0; // own: water in a vessel
  float amp = (0.035 + 0.10 * own + 0.16 * smoothstep(0.1, 1.6, speed)) * edge * exp(-0.025 * far); vec2 rip = vec2(0.0), wind = vec2(0.10, 0.045) * uTime;
  vec2 pa = place - go.xy + uPhase.xy, pb = place - go.zw + uPhase.xy * 1.7 + 0.9;
  rip = mix(texture(uRipple, (pb - wind) / 2.1).rg, texture(uRipple, (pa - wind) / 2.1).rg, uPhase.z) - 0.5;
  if (uQ > 0) rip += 0.7 * (texture(uRipple, (place.yx * vec2(1.0, -1.0) + wind * 1.7) / 3.7).rg - 0.5) + 0.6 * (texture(uRipple, (pa + wind.yx) / 0.83).rg - 0.5);
  vec3 n = normalize(vec3(-m.x, 1.0, -m.y) + vec3(rip.x, 0.0, rip.y) * amp * 2.2);
  float sun = shade(vP, vec3(0.0, 1.0, 0.0));
  // the bed, bent by the slope, coloured by the way through the water
  vec2 uv = gl_FragCoord.xy / vec2(textureSize(uBehind, 0)); float down = max(0.35, -refract(d, vec3(0, 1, 0), 0.75).y), way = depth / down;
  // a: 1 where a thing stands in the water, 0 on the ground
  vec4 seen = textureLod(uBehind, uv, 0.0); vec3 plain = untone(seen.rgb); vec4 bed = vec4(plain, seen.a); float touch = 1.0, full = way, sunk = 0.35 * depth;
  if (uQ > 0) {
    // How far light is bent follows from the water alone. If it depended on what is behind, it would jump at every outline and tear it.
    float r0 = max(room(uv).x, 0.0); behind = r0; float slant = far * gl_FragCoord.w; touch = smoothstep(0.0, 0.04, r0);
    vec2 lean = -m.xy + 0.8 * amp * rip, bend = lean / (1.0 + 2.5 * length(lean)) * vec2(1.0, -1.0) * min(depth, 1.0) * 0.14 * smoothstep(0.0, 0.08, min(uv, 1.0 - uv)), u1 = uv + bend, u2 = uv + 0.4 * bend;
    // it may come from what stands before or above the water: then less bent
    vec2 r1 = room(u1), r2 = room(u2); float k1 = reached(r1), k2 = reached(r2);
    if (k2 > 0.0) { vec4 t = textureLod(uBehind, u2, 0.0); bed = mix(bed, vec4(untone(t.rgb), t.a), k2); }
    if (k1 * k2 > 0.0) { vec4 t = textureLod(uBehind, u1, 0.0); bed = mix(bed, vec4(untone(t.rgb), t.a), k1 * k2); }
    way = min(way, mix(mix(r0, r2.x, k2), r1.x, k1 * k2) * slant); sunk = clamp(mix(mix(room(uv).y, r2.y, k2), r1.y, k1 * k2), 0.0, depth);
  } else way *= 1.0 - 0.3 * bed.a;
  if (uIn.y >= 0) way = 2.5 * way + 0.3;   // caught water is stirred and dirty: half a metre of it on a dark floor must still read as water
  else way += bed.a * drowned * (1.3 * sunk + 0.35 * min(crest > 0.0 ? crest : 0.0, 0.5));   // the light that shows a thing down there has come down through the water, too; a hump beside it is thicker than its cells show
  vec3 dye = vec3(0.95, 0.20, 0.17), through = exp(-dye * way * 1.25), lightIn = (vec3(0.34,0.42,0.54) + vec3(1.55,1.38,1.12) * SUN.y * sun) * daylight();
  // The deeper a thing, the more of its own colour is lost in light from the wet sand around, so that it turns green with it and not blue.
  bed.a *= drowned;
  float dull = bed.a * (1.0 - exp(-6.0 * sunk)), lost = bed.a * 0.6 * (1.0 - exp(-1.5 * sunk)); bed.rgb = mix(bed.rgb, dot(bed.rgb, vec3(0.25, 0.6, 0.15)) * vec3(1.20, 1.0, 0.62), 0.85 * dull);
  bed.rgb = mix(bed.rgb, vec3(0.24, 0.20, 0.14) * lightIn, lost);
  vec3 c = bed.rgb * through + vec3(0.012, 0.085, 0.095) * (1.0 - through) * lightIn;
  // a crest with the sun behind it glows green, for an eye that looks through it and not down on it
  c += vec3(0.02, 0.22, 0.14) * smoothstep(0.08, 0.35, depth) * smoothstep(1.6, 0.8, length(m.xy)) * smoothstep(0.02, 0.22, crest) * pow(max(dot(normalize(d.xz + 1e-5), normalize(SUN.xz)), 0.0), 3.0) * pow(1.0 - abs(d.y), 3.0) * 1.3 * sun * daylight() * (0.6 + 0.4 * smoothstep(0.02, 0.25, length(m.xy)));   // not 0 on the crest, where the slope is
  // milk: bubbles of 1.5 mm scatter; 150 / m of what they scatter does not go on forwards
  float wisp = mix(texture(uRipple, pb / 1.7).b, texture(uRipple, pa / 1.7).b, uPhase.z), cloud = f.b * 150.0 / down * max(way, 0.75 * bed.a * full * smoothstep(0.0, 0.06, way)) / max(full, 1e-3); cloud *= smoothstep(0.0, 1.0, 0.35 * cloud + 2.6 * (wisp - 0.5) + 0.45 + 0.5 * (texture(uTile, pa / 5.1).a - 0.5)) * 1.3; float milk = cloud / (1.0 + cloud);
  c = mix(c, vec3(0.86, 0.95, 0.93) * lightIn * 0.62 * exp(-dye * min(depth, 0.5) * 0.9), milk * edge);
  if (own > 0.5) {
    vec3 r = reflect(d, n), over = sky(vec3(r.x, abs(r.y), r.z));
    if (cab > 0.5) {   // indoors it mirrors the dark dash and seats, and the windows only behind and beside them
      vec3 l = unturn(uVes[uIn.y * 5 + 1], r); float up = abs(l.y) / max(length(l.xz), 0.05);
      over = mix(vec3(0.030, 0.031, 0.034) * (lightIn + 0.3 * daylight()), over, 0.7 * smoothstep(0.45, 0.75, up) * smoothstep(1.7, 1.1, up) * smoothstep(0.5, -0.2, l.z / max(length(l.xz), 0.05))); lightIn *= 0.30;
    }
    c = caught(c, depth, behind, lightIn, over, clamp(-dot(d, n), 0.0, 1.0));
  }
  // foam
  vec2 w = foamAt(place, go, f.a, far); vec3 nf = normalize(n + vec3(rip.x, 0.0, rip.y) * 0.5); c = mix(c, foamLight(vP, nf, w.y), w.x);
  // the sky over it all: at a flat angle it wins over the foam, too
  float s = 0.02 + 0.98 * pow(1.0 - clamp(-dot(d, n), 0.0, 1.0), 5.0); vec3 r = reflect(d, n); r.y = abs(r.y);
  c = mix(c, sky(r), s * edge * (1.0 - 0.65 * w.x) * (1.0 - own));
  float gloss = mix(900.0, 90.0, smoothstep(2.0, 45.0, far)); c += vec3(1.6, 1.4, 1.1) * daylight() * min(1.0, 0.12 + 5.0 * s) * sun * edge * (1.0 - w.x) * (gloss / 260.0) * pow(max(dot(r, SUN), 0.0), gloss);
  // the fires mirrored in it: the wider what burns looks from here, the wider the glint
  for (int i = 0; i < uHots; i++) {
    vec3 t = uHotAt[i].xyz - vP; float d2 = dot(t, t), wide = (uHotCol[i].a + 0.02) / d2, spread = clamp(2.0 / wide, 6.0, 600.0);
    c += uHotCol[i].rgb * min(uHotAt[i].w, 60.0) * s / (0.4 + d2 + uHotCol[i].a) * (pow(max(dot(r, t / sqrt(d2)), 0.0), spread) * min(spread, 60.0) * 0.5 + 0.15) * edge;
  }
  o = vec4(tone(mix(plain, c, touch * side)), 1.0);   // no hard line where it meets things
}
