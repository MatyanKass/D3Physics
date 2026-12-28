// Water on a car (d3/physics/d3/wet3d.h): the maps of film and drops say where, the drops themselves are made up here, in
// the frame of the body, so that they stick to it. Needs common.glsl and light.glsl before. Costs one test while dry.
uniform highp int uWetN;                    // cars with water on them
uniform sampler2D uCarWet;                     // 96 x 32: a row of six faces of 16 x 8 for each car; r film, g drops
uniform vec4 uWetPos[4], uWetRot[4];        // of the body
uniform vec3 uWetMid[4], uWetHalf[4], uWetDown[4];   // the box in its frame; where water on it is pulled to (with the wind)

struct Wet {
    float film;    // 0..1, a closed film of water here
    float cover;   // 0..1, this spot is under a drop
    float dark;    // factor of the colour of the surface
    vec3 n;        // the normal with drops and ripples
    vec3 add;      // light of the sun through and off the drops
    float gloss;   // 0..1, shine of the water, film or far drops
};

float wetHash(vec2 p) { vec3 q = fract(vec3(p.xyx) * vec3(0.1031, 0.103, 0.0973)); q += dot(q, q.yzx + 33.33); return fract((q.x + q.y) * q.z); }

// One size of drops: s in metres on the face, cell the spacing. Returns the cover; d the place in the drop, -1..1 across.
float beads(vec2 s, float cell, float have, vec2 down, float seed, out vec2 d, out float far) {
    vec2 g = s / cell + seed * vec2(7.13, 3.71), id = floor(g);
    d = vec2(0.0); far = 9.0;
    if (wetHash(id + seed) > have) return 0.0;
    float big = wetHash(id.yx * 1.37 + seed + 11.0), rad = 0.15 + 0.29 * big * big;   // few large ones, many small
    vec2 c = vec2(0.5) + (vec2(wetHash(id * 1.71 + 3.1), wetHash(id * 2.33 + 1.9)) - 0.5) * (1.0 - 2.0 * rad);
    vec2 v = fract(g) - c;
    // the outline is not quite a circle: each drop sits a little its own way
    v += 0.16 * rad * vec2(sin(v.y * 19.0 + wetHash(id) * 40.0), sin(v.x * 17.0 + wetHash(id.yx) * 40.0));
    float pull = length(down);
    if (pull > 0.45 && rad > 0.27) {   // large ones are drawn out into a tail against the way they are pulled
        vec2 a = down / pull; float along = dot(v, a), across = dot(v, vec2(-a.y, a.x));
        float tail = clamp((pull - 0.45) * 1.6, 0.0, 1.6);
        if (along < 0.0) { along /= 1.0 + tail; across *= 1.0 + 0.9 * tail * clamp(-along / rad, 0.0, 1.0); }
        v = a * along + vec2(-a.y, a.x) * across;
    }
    d = v / rad;
    far = length(d);
    return 1.0 - smoothstep(0.86, 1.0, far);
}

Wet wetSurface(vec3 p, vec3 n0, float sunlit, float porous) {
    Wet w = Wet(0.0, 0.0, 1.0, n0, vec3(0.0), 0.0);
    if (uWetN == 0) return w;
    float fw = length(fwidth(p));   // m of the surface in a dot of the picture
    int i = 0; vec3 l = vec3(0.0), q = vec3(0.0);
    for (; i < uWetN; ++i) {
        l = unturn(uWetRot[i], p - uWetPos[i].xyz); q = (l - uWetMid[i]) / uWetHalf[i];
        if (max(abs(q.x), max(abs(q.y), abs(q.z))) < 1.12) break;
    }
    if (i == uWetN) return w;
    vec3 ln = unturn(uWetRot[i], n0), an = abs(ln);
    int f; vec2 uv, s, down; vec3 eu, ev;
    if (an.x > an.y && an.x > an.z) { f = ln.x > 0.0 ? 0 : 1; uv = q.zy; s = l.zy; down = uWetDown[i].zy; eu = vec3(0, 0, 1); ev = vec3(0, 1, 0); }
    else if (an.y > an.z) { f = ln.y > 0.0 ? 2 : 3; uv = q.zx; s = l.zx; down = uWetDown[i].zx; eu = vec3(0, 0, 1); ev = vec3(1, 0, 0); }
    else { f = ln.z > 0.0 ? 4 : 5; uv = q.xy; s = l.xy; down = uWetDown[i].xy; eu = vec3(1, 0, 0); ev = vec3(0, 1, 0); }
    // tangents along the surface, not along the box
    vec3 T = turn(uWetRot[i], eu); T = normalize(T - n0 * dot(T, n0));
    vec3 B = turn(uWetRot[i], ev); B = normalize(B - n0 * dot(B, n0));
    // ragged borders: the map is coarse
    vec2 rag = vec2(noise(s * 9.0 + 3.0), noise(s * 9.0 + 17.0)) - 0.5 + 0.5 * (vec2(noise(s * 31.0), noise(s * 31.0 + 5.0)) - 0.5);
    vec2 t = vec2(float(f * 16) + clamp((uv.x * 0.5 + 0.5) * 16.0 + rag.x * 1.3, 0.5, 15.5), float(i * 8) + clamp((uv.y * 0.5 + 0.5) * 8.0 + rag.y * 1.3, 0.5, 7.5));
    vec2 m = textureLod(uCarWet, t / vec2(96.0, 32.0), 0.0).rg;
    if (m.r + m.g <= 0.004) return w;
    // where water has run: narrow ways, down the flanks and back over the top
    vec2 run = f == 2 || f == 3 ? vec2(s.y, s.x) : vec2(s.x, s.y);
    float way = run.x + 0.014 * (noise(vec2(run.y * 11.0, run.x * 3.0)) - 0.5) * 2.0;
    float trail = smoothstep(0.74, 0.86, noise(vec2(way * 24.0, run.y * 3.5 + float(f) * 9.0))) * smoothstep(0.05, 0.3, m.r + m.g) * step(f == 2 ? 0.25 : 0.0, abs(f == 2 ? length(down) : 1.0));
    float film = clamp(smoothstep(0.2, 0.75, m.r) + 0.3 * trail, 0.0, 1.0);
    float have = smoothstep(0.02, 0.55, m.g + 0.4 * m.r) * (1.0 - 0.75 * trail) * (1.0 - smoothstep(0.8, 1.0, m.r)) * (porous > 0.5 ? 0.0 : 1.0);
    have *= 0.35 + 1.3 * noise(s * 4.5 + float(f) * 7.0);   // drops keep to patches, never an even spread
    w.film = film;
    w.dark = porous > 0.5 ? mix(1.0, 0.45, smoothstep(0.02, 0.3, m.r + m.g)) : mix(1.0, 0.86, film) * mix(1.0, 0.93, smoothstep(0.05, 0.4, m.r + m.g));
    w.gloss = film;
    if (film > 0.0) {   // the film is never quite flat: ripples drawn out along the flow
        vec2 r = vec2(noise(run * vec2(60.0, 9.0)), noise(run * vec2(60.0, 9.0) + 31.0)) - 0.5;
        w.n = normalize(w.n + (T * r.x + B * r.y) * 0.11 * film);
    }
    if (have <= 0.0) return w;
    vec2 sunT = vec2(dot(SUN, T), dot(SUN, B)); sunT /= length(sunT) + 1e-4;
    vec3 view = normalize(p - uEye);
    float cells[3] = float[3](0.042, 0.022, 0.011), share[3] = float[3](0.38, 0.55, 0.7);
    for (int k = 0; k < 3; ++k) {
        float see = 1.0 - smoothstep(0.22, 0.6, fw / cells[k]);
        // too far to be seen one by one: what they do to the whole, a veil of sky and a shade deeper
        if (see < 1.0) { w.gloss = max(w.gloss, (1.0 - see) * min(1.0, have) * 0.75); w.dark *= 1.0 - 0.05 * (1.0 - see) * min(1.0, have); }
        if (see <= 0.0) continue;
        vec2 d; float far;
        float c = beads(s + 0.003 * vec2(noise(s * 55.0), noise(s * 55.0 + 9.0)), cells[k], have * share[k], down, float(k) * 5.3 + float(f), d, far);
        if (far >= 1.45) continue;
        float side = dot(d, sunT) / max(far, 1.0);   // 1 towards the sun, -1 away from it
        if (c <= 0.0) { w.dark *= 1.0 - 0.45 * see * clamp(-dot(d, sunT) / far, 0.0, 1.0) * (1.0 - smoothstep(1.0, 1.45, far)); continue; }   // its shadow beside it
        c *= see;
        float high = sqrt(max(1.0 - far * far, 0.0));
        vec3 nb = normalize(n0 * (0.35 + high) + (T * d.x + B * d.y) * 1.1);
        w.n = normalize(mix(w.n, nb, c));
        w.cover = c;
        // a drop is a lens: dark where it faces the sun, bright where it throws the light on the far side
        w.dark *= 1.0 + c * (-0.5 * side - 0.55 * smoothstep(0.62, 1.0, far) + 0.16);
        vec3 r = reflect(view, nb);
        // the sun, and a small dot of the sky in every drop, lit or not
        w.add = c * sunlit * (vec3(3.6, 3.3, 2.7) * pow(max(dot(r, SUN), 0.0), 40.0) + vec3(0.34, 0.29, 0.22) * pow(max(-side, 0.0), 2.0) * (1.0 - smoothstep(0.7, 1.0, far)));
        w.add += c * vec3(0.55, 0.62, 0.72) * (1.0 - smoothstep(0.12, 0.34, length(d - vec2(0.18, 0.42) * vec2(sign(sunT.x), 1.0))));
        w.gloss = max(w.gloss, c);
        break;
    }
    return w;
}

// For what has no map: dark and shining below the water of the pond.
float drowned(vec3 p) {
    return step(abs(p.x - 34.0), 16.0) * step(abs(p.z + 38.0), 16.0) * smoothstep(0.06, -0.02, p.y + 0.3 + 0.025 * noise(p.xz * 14.0));
}
