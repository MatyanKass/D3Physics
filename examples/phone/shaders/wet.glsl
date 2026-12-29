// Water on the car (d3/physics/d3/wet3d.h): the maps of film and drops say how much there is where, the small drops that
// hold on are made up here, in the frame of the body, so that they stick to it; the drops that run and their trails come
// from the map of trails. Needs common.glsl and light.glsl before. Costs one test while dry.
uniform vec4 uWetPos, uWetRot;     // of the body; pos.w: 1 there is water on it
uniform sampler2D uCarWet;         // 96 x 296: rows 0..7 six faces of 16 x 8 side by side, r film, g drops, b how far below the face the car begins, a the height of the pond there; then 48 rows of trails for each face
uniform vec3 uWetMid, uWetHalf;    // the box in its frame, m
uniform vec3 uWetDown;             // where water on it is pulled to, wind included, in g

struct Wet {
    float film;    // 0..1, a closed film of water here
    float cover;   // 0..1, this spot is under a drop
    float dark;    // factor of the colour of the surface
    vec3 n;        // the normal with drops and ripples
    vec3 add;      // light through and off the drops
    float gloss;   // 0..1, shine of the water, film or far drops
    vec3 lean;     // of the surface of the water against the surface under it: a lens
};

float wetHash(vec2 p) { vec3 q = fract(vec3(p.xyx) * vec3(0.1031, 0.103, 0.0973)); q += dot(q, q.yzx + 33.33); return fract((q.x + q.y) * q.z); }

// One size of drops: s in metres on the face, cell the spacing, most the radius that holds on here. Returns the radius of the
// drop at this place, 0: none; d the place in it, -1..1 across.
float beads(vec2 s, float cell, float have, vec2 down, float most, float seed, out vec2 d) {
    float t = 0.6 + seed; mat2 R = mat2(cos(t), sin(t), -sin(t), cos(t));   // every size in a grid of its own
    vec2 g = R * s / cell + seed * vec2(7.13, 3.71), id = floor(g);
    d = vec2(9.0);
    if (wetHash(id + seed) > have) return 0.0;
    float big = wetHash(id.yx * 1.37 + seed + 11.0), rad = min((0.075 + 0.30 * big * big * big) * cell, most) / cell;   // few large ones, many small
    vec2 c = vec2(0.5) + (vec2(wetHash(id * 1.71 + 3.1), wetHash(id * 2.33 + 1.9)) - 0.5) * (1.0 - 2.6 * rad);
    vec2 v = (fract(g) - c) * R;   // back to the axes of the face
    float a = wetHash(id * 3.3) * 6.28, squeeze = 0.18 * wetHash(id.yx + 5.0);   // none is quite round
    vec2 e = vec2(cos(a), sin(a)); v += e * dot(v, e) * squeeze;
    float pull = length(down);
    if (pull > 0.3) { vec2 w = down / pull; float along = dot(v, w); v += w * along * (along < 0.0 ? -0.22 : 0.06) * min(pull, 1.5) * smoothstep(0.12, 0.3, rad); }   // it sags: long above, full below
    d = v / rad;
    return rad * cell;
}

// The light in a drop: q the place in it, -1..1; n0 the surface; T, B its axes; have: how much of it is on this dot of the picture.
void lens(inout Wet w, vec2 q, float have, vec3 n0, vec3 T, vec3 B, float sunlit, vec3 view, float flatter) {
    float far = min(length(q), 1.0), high = sqrt(1.0 - 0.88 * far * far);   // a cap of 70 degrees
    vec3 side = (T * q.x + B * q.y) * 0.94 * flatter, nb = normalize(n0 * high + side);
    // it gathers the light that comes in on one side at the other: the sky from above, and the sun
    vec3 from = normalize(vec3(0.0, 1.0, 0.0) + SUN * 2.2 * sunlit); from -= n0 * dot(from, n0);
    float steep = length(from), to = dot(side, from) / max(steep, 1e-3);   // 1: the side the light comes from
    float rim = smoothstep(0.55, 0.98, far);
    float shade = 0.62 * rim * (0.35 + 0.65 * smoothstep(-0.35, 0.6, to)) * mix(0.75, 1.0, steep) + 0.16 * smoothstep(-0.2, 0.8, to) * steep;
    float lit = steep * smoothstep(0.15, 0.85, -to) * (1.0 - smoothstep(0.86, 1.0, far));
    w.dark *= 1.0 + have * (lit * (0.35 + 0.75 * sunlit) - shade);
    vec3 r = reflect(view, nb);
    w.add += have * (vec3(5.0, 4.5, 3.6) * sunlit * pow(max(dot(r, SUN), 0.0), 90.0) + vec3(0.10, 0.105, 0.11) * lit * (1.0 + sunlit));
    w.n = normalize(mix(w.n, nb, have));
    w.lean = mix(w.lean, nb - n0, have);
    w.cover = max(w.cover, have); w.gloss = max(w.gloss, have);
}

// n0: the normal towards the eye, out: the one that points out of the car.
Wet wetSurface(vec3 p, vec3 n0, vec3 outer, float sunlit, float porous) {
    Wet w = Wet(0.0, 0.0, 1.0, n0, vec3(0.0), 0.0, vec3(0.0));
    if (uWetPos.w < 0.5) return w;
    float fw = length(fwidth(p)) * 0.7;   // m of the surface in a dot of the picture
    vec3 l = unturn(uWetRot, p - uWetPos.xyz), q = (l - uWetMid) / uWetHalf, ln = unturn(uWetRot, outer), an = abs(ln);
    if (max(abs(q.x), max(abs(q.y), abs(q.z))) > 1.2) return w;
    int f; vec2 uv, s, al, cell; vec3 eu, ev, pull = uWetDown - ln * dot(uWetDown, ln); vec2 down;   // uv, s: along u and v of the map; al: of the trails
    if (an.x > an.y && an.x > an.z) { f = ln.x > 0.0 ? 0 : 1; uv = q.zy; s = l.zy; down = pull.zy; eu = vec3(0, 0, 1); ev = vec3(0, 1, 0); al = q.zy; cell = uWetHalf.zy; }
    else if (an.y > an.z) { f = ln.y > 0.0 ? 2 : 3; uv = q.zx; s = l.zx; down = pull.zx; eu = vec3(0, 0, 1); ev = vec3(1, 0, 0); al = q.xz; cell = uWetHalf.xz; }
    else { f = ln.z > 0.0 ? 4 : 5; uv = q.xy; s = l.xy; down = pull.xy; eu = vec3(1, 0, 0); ev = vec3(0, 1, 0); al = q.xy; cell = uWetHalf.xy; }
    // tangents along the surface, not along the box
    vec3 T = turn(uWetRot, eu); T = normalize(T - n0 * dot(T, n0));
    vec3 B = turn(uWetRot, ev); B = normalize(B - n0 * dot(B, n0));
    // ragged borders: the map is coarse
    vec2 rag = vec2(noise(s * 9.0 + 3.0), noise(s * 9.0 + 17.0)) - 0.5 + 0.5 * (vec2(noise(s * 31.0), noise(s * 31.0 + 5.0)) - 0.5);
    vec2 t = vec2(float(f * 16) + clamp((uv.x * 0.5 + 0.5) * 16.0 + rag.x * 1.3, 0.5, 15.5), clamp((uv.y * 0.5 + 0.5) * 8.0 + rag.y * 1.3, 0.5, 7.5));
    vec2 m = textureLod(uCarWet, t / vec2(96.0, 296.0), 0.0).rg;
    // no water comes to what lies deeper than the outside of the car: seats, dashboard, the inside of a door
    vec2 at0 = vec2(float(f * 16) + clamp((uv.x * 0.5 + 0.5) * 16.0, 0.5, 15.5), clamp((uv.y * 0.5 + 0.5) * 8.0, 0.5, 7.5));
    float thick = 2.0 * (f < 2 ? uWetHalf.x : f < 4 ? uWetHalf.y : uWetHalf.z), side = f < 2 ? q.x : f < 4 ? q.y : q.z;
    vec2 ba = textureLod(uCarWet, at0 / vec2(96.0, 296.0), 0.0).ba;
    float deep = (0.5 - 0.5 * side * (f % 2 == 0 ? 1.0 : -1.0) - ba.x) * thick;
    // below the surface of the pond there are no drops and no film with a face of its own, only water; it climbs a few mm at its edge
    float above = ba.y > 0.0 && deep < 0.13 ? p.y - (-0.3 + (ba.y * 255.0 - 128.0) / 200.0) : 1.0;
    if (above < 0.0) { w.film = 1.0; w.dark = porous > 0.5 ? 0.5 : 0.84; return w; }
    m *= 1.0 - smoothstep(0.10, 0.16, deep);
    float wetness = m.r + m.g;
    if (wetness <= 0.004) return w;
    if (above < 0.006 && porous < 0.5 && fw < 0.012) {
        w.film = w.gloss = 1.0; w.dark = 0.84; w.lean = (vec3(0.0, 1.0, 0.0) - n0 * n0.y) * 0.7 * (1.0 - above / 0.006); w.n = normalize(n0 + w.lean); return w;
    }
    if (porous > 0.5) {   // it soaks: dark, no drops
        w.film = 0.5 * smoothstep(0.25, 0.8, m.r); w.gloss = w.film; w.dark = mix(1.0, 0.5, smoothstep(0.02, 0.3, wetness));
        return w;
    }
    vec3 view = normalize(p - uEye);
    // ---- drops that run, and their trails. A dot of the picture sees three cells of its row and of the nearer row beside it.
    vec2 head = vec2(9.0); float trail = 0.0, headR = 0.0, lie = 0.0, across = 0.0;
    float near = 1.0 - smoothstep(0.004, 0.012, fw);
    if (near > 0.0) {
        vec2 g = clamp((al * 0.5 + 0.5) * vec2(96.0, 48.0), vec2(0.0), vec2(95.99, 47.99)); cell *= 2.0 / vec2(96.0, 48.0);   // m
        ivec2 id = ivec2(floor(g)); int other = fract(g.y) > 0.5 ? 1 : -1;
        for (int k = 0; k < 6; ++k) {
            ivec2 c = id + ivec2(k % 3 - 1, k < 3 ? 0 : other);
            if (c.x < 0 || c.x > 95 || c.y < 0 || c.y > 47) continue;
            vec4 e = texelFetch(uCarWet, ivec2(c.x, 8 + f * 48 + c.y), 0) * 255.0;
            if (e.b < 0.5) continue;
            vec2 at = g - vec2(c); vec2 ends = e.rg / 85.0 - 1.0; float hy = e.a > 0.5 ? (e.a > 127.5 ? (e.a - 128.0) / 126.0 : (e.a - 1.0) / 126.0) : -1.0;
            bool up = e.a < 127.5;
            float wet = e.b / 255.0;
            if (hy >= 0.0) {
                float r = 0.0040 * pow(wet, 0.667);
                vec2 v = (at - vec2(up ? ends.y : ends.x, hy)) * cell;
                if (length(v) < length(head) || headR == 0.0) { head = v; headR = r; }
            }
            if (k > 2 || (hy >= 0.0 && (up ? at.y > hy : at.y < hy))) continue;
            float x = hy < 0.0 ? mix(ends.x, ends.y, at.y) : up ? mix(ends.x, ends.y, at.y / max(hy, 0.01)) : mix(ends.y, ends.x, (1.0 - at.y) / max(1.0 - hy, 0.01));
            float way = (at.x - x) * cell.x + 0.0012 * (noise(vec2(float(c.x) * 7.0, g.y * cell.y * 90.0)) - 0.5), wide = mix(0.0012, 0.0030, wet);
            float on = (1.0 - smoothstep(wide - 0.5 * fw - 0.0004, wide + 0.5 * fw + 0.0004, abs(way))) * min(1.0, 2.0 * wide / fw);
            lie = max(lie, 1.0 - smoothstep(wide + 0.0008, wide + 0.0035, abs(way)));   // no drops here: it took them along
            // it breaks up as it dries
            on *= smoothstep(0.0, 0.25, wet + 0.35 * (noise(vec2(float(c.x) * 3.0, g.y * cell.y * 160.0)) - 0.65));
            if (on > trail) { trail = on; across = clamp(way / wide, -1.0, 1.0); }
        }
        trail *= near;
    }
    float film = smoothstep(0.15, 0.7, m.r);
    w.film = film; w.gloss = film;
    w.dark = mix(1.0, 0.84, film);   // less light comes back from under water
    if (film > 0.0) {   // never quite flat: ripples drawn out along the flow
        vec2 go = f == 2 || f == 3 ? vec2(1.0, 0.0) : vec2(0.0, 1.0), run = vec2(dot(s, vec2(-go.y, go.x)), dot(s, go));
        vec2 many = f == 2 ? vec2(22.0, 15.0) : vec2(70.0, 9.0), r = vec2(noise(run * many), noise(run * many + 31.0)) - 0.5;
        if (f == 2) r += 1.3 * (vec2(noise(s * 61.0), noise(s * 57.0 + 13.0)) - 0.5);   // drops and dirt under it break up the mirror: no white bars on a ribbed floor
        r *= (f == 2 ? 0.10 : 0.12) * film * (1.0 - smoothstep(0.004, 0.012, fw));
        w.n = normalize(w.n + T * r.x + B * r.y); w.lean = T * r.x + B * r.y;
    }
    if (trail > 0.0) lens(w, vec2(across * 0.8, 0.0) * (f == 2 || f == 3 ? mat2(0, 1, 1, 0) : mat2(1)), 0.6 * trail, n0, T, B, sunlit, view, 0.7);
    if (headR > 0.0) {
        vec2 v = f == 2 || f == 3 ? head.yx : head, go = down / max(length(down), 1e-3);
        float along = dot(v, go); v += go * along * (along < 0.0 ? -0.45 : 0.0);   // a tail behind it
        float r = length(v) / headR, on = (1.0 - smoothstep(1.0 - min(0.5, 0.5 * fw / headR), 1.0 + 0.5 * fw / headR, r)) * min(1.0, 2.0 * headR / fw) * near;
        if (on > 0.0) { lens(w, v / headR, on, n0, T, B, sunlit, view, 1.0); return w; }
    }
    // ---- drops that hold on
    float have = smoothstep(0.01, 0.6, m.g + 0.3 * m.r) * (1.0 - smoothstep(0.75, 1.0, m.r)) * (1.0 - max(lie * near, trail));
    have *= 0.45 + 1.1 * noise(s * 4.5 + float(f) * 7.0);   // they keep to patches, never an even spread
    if (have <= 0.0) return w;
    float most = clamp(0.0033 / sqrt(max(length(down), 0.05)), 0.0025, 0.0075);
    most *= 0.40 + 0.95 * smoothstep(0.25, 0.75, noise(s * 3.1 + 2.7 * float(f)));   // in one place they have joined to large ones, in another they are fine
    float cells[3] = float[3](0.021, 0.0105, 0.0055), share[3] = float[3](0.8, 0.75, 0.75);
    for (int k = 0; k < 3; ++k) {
        float see = 1.0 - smoothstep(0.35, 0.8, fw / cells[k]), h = min(1.0, have * share[k] * (k == 2 ? smoothstep(0.0, 0.3, m.g) : 1.0));   // the fine ones dry first
        // too far to be seen one by one: what they do to the whole, a veil of sky and a shade deeper
        w.gloss = max(w.gloss, (1.0 - see) * h * 0.6); w.dark *= 1.0 - 0.06 * (1.0 - see) * h;
        if (see <= 0.0) continue;
        vec2 d; float r = beads(s, cells[k], h, down, most, float(k) * 5.3 + float(f), d);
        if (r <= 0.0) continue;
        float far = length(d), soft = 0.6 * fw / r, on = see * (1.0 - smoothstep(1.0 - min(soft, 0.6), 1.0 + soft, far)) * min(1.0, 1.6 * r / fw);
        // the shadow beside it
        if (on <= 0.0) { if (far < 1.5) { vec2 st = vec2(dot(SUN, T), dot(SUN, B)); w.dark *= 1.0 - 0.4 * sunlit * see * clamp(-dot(d, st) / far, 0.0, 1.0) * (1.0 - smoothstep(1.0, 1.5, far)); } continue; }
        lens(w, d, on, n0, T, B, sunlit, view, 1.0);
        break;
    }
    return w;
}

// For what has no map: dark and shining below the water of the pond.
float drowned(vec3 p) {
    return step(abs(p.x - 34.0), 16.0) * step(abs(p.z + 38.0), 16.0) * smoothstep(0.06, -0.02, p.y + 0.3 + 0.025 * noise(p.xz * 14.0));
}
