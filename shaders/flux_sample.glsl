// D3 Physics, Flux: light from the voxel levels and the sun's shadow tables. GLSL ES 3.00.
// A snippet: paste or #include it below "#version 300 es" and
//     precision highp float; precision highp sampler3D;
//
// Upload (C++ side): FluxTextureInfo i = flux.textureInfo();
//     one GL_TEXTURE_3D, GL_RGB9_E5, i.width x i.height x i.depth, GL_LINEAR, GL_CLAMP_TO_EDGE, no mipmaps;
//     whenever flux.textureVersion(l) changes: flux.fillTexture(l, buffer) and glTexSubImage3D of the slices
//     l * cells .. (l + 1) * cells - 1 (GL_RGB, GL_UNSIGNED_INT_5_9_9_9_REV); then set the uniforms.
//     64 cells and 3 levels: 192 x 128 x 192, 19 MB. OpenGL ES promises 256 per side: 128 cells need more.
// uFluxLevel[l]: xyz = i.level[l].corner + flux.origin() - (origin of your shader space), w = i.level[l].cell.
//
// Layout: side s of the light cube (0 +x, 1 -x, 2 +y, 3 -y, 4 +z, 5 -z) lies at x block s / 2, y block s & 1.
// Each texel is the irradiance (W/m^2) on a surface in the middle of the cell that faces this side.
uniform sampler3D uFlux;
uniform vec4 uFluxLevel[5];
uniform int uFluxLevels;
uniform float uFluxCells;

// The finest level that holds the point, -1: none.
int fluxLevelOf(vec3 p) {
    for (int l = 0; l < uFluxLevels; ++l) {
        vec3 q = (p - uFluxLevel[l].xyz) / uFluxLevel[l].w;
        if (all(greaterThan(q, vec3(1.0))) && all(lessThan(q, vec3(uFluxCells - 1.0)))) return l;
    }
    return -1;
}
vec3 fluxFetch(int level, int side, vec3 cell) {
    vec3 q = clamp(cell, vec3(0.5), vec3(uFluxCells - 0.5));  // never across the seam between blocks
    q += vec3(side >> 1, side & 1, level) * uFluxCells;
    return texture(uFlux, q / vec3(3.0 * uFluxCells, 2.0 * uFluxCells, uFluxCells * float(uFluxLevels))).rgb;
}

// Indirect light on a surface at p with normal n, W/m^2. Multiply by albedo / pi for radiance.
// Three reads. `off`: how many cells to step off the surface along n: 1.0 is safe against light from behind
// a wall that is thinner than a cell, 0.5 is a little sharper where walls are thick.
vec3 fluxIndirect(vec3 p, vec3 n, float off) {
    int l = fluxLevelOf(p);
    if (l < 0) return vec3(0.0);
    vec3 cell = (p - uFluxLevel[l].xyz) / uFluxLevel[l].w + n * off, w = n * n;
    return w.x * fluxFetch(l, n.x >= 0.0 ? 0 : 1, cell) + w.y * fluxFetch(l, n.y >= 0.0 ? 2 : 3, cell) + w.z * fluxFetch(l, n.z >= 0.0 ? 4 : 5, cell);
}
// The same as flux.indirect() weighs it: exact for the net flow of light. Six reads.
vec3 fluxIndirectFull(vec3 p, vec3 n, float off) {
    int l = fluxLevelOf(p);
    if (l < 0) return vec3(0.0);
    vec3 cell = (p - uFluxLevel[l].xyz) / uFluxLevel[l].w + n * off, a = 0.5 * (n * n + n), b = 0.5 * (n * n - n);
    return max(a.x * fluxFetch(l, 0, cell) + b.x * fluxFetch(l, 1, cell) + a.y * fluxFetch(l, 2, cell) + b.y * fluxFetch(l, 3, cell)
             + a.z * fluxFetch(l, 4, cell) + b.z * fluxFetch(l, 5, cell), vec3(0.0));
}
// Light in the air, for smoke, dust and leaves: mean of the six sides.
vec3 fluxAir(vec3 p) {
    int l = fluxLevelOf(p);
    if (l < 0) return vec3(0.0);
    vec3 cell = (p - uFluxLevel[l].xyz) / uFluxLevel[l].w, sum = vec3(0.0);
    for (int s = 0; s < 6; ++s) sum += fluxFetch(l, s, cell);
    return sum / 6.0;
}

// ---- the sun: Flux::sunShadow(level). Both depth tables as GL_R32F with GL_NEAREST, the tint as GL_RGBA8.
struct FluxSunTable { vec3 corner; vec3 right; vec3 up; vec3 forward; float cell; float size; };  // corner in your shader space

// Share of sunlight at p on a surface with normal n: 0..1 by four comparisons. Times irradiance * max(-dot(n, forward), 0).
float fluxSun(highp sampler2D fixedDepth, highp sampler2D movingDepth, FluxSunTable t, vec3 p, vec3 n) {
    vec3 q = p - t.corner;
    float z = dot(q, t.forward), facing = dot(n, t.forward);
    if (facing >= 0.0) return 0.0;
    vec2 at = vec2(dot(q, t.right), dot(q, t.up)) / t.cell - 0.5;
    if (any(lessThan(at, vec2(0.0))) || any(greaterThan(at, vec2(t.size - 1.001)))) return 1.0;
    ivec2 i = ivec2(at);
    vec2 f = at - vec2(i);
    // the plane of the surface at the four cell centres: slanted surfaces do not shade themselves
    vec2 slope = -vec2(dot(n, t.right), dot(n, t.up)) * t.cell / facing;
    float limit = 4.0 * t.cell, bias = 1e-3 + 2e-4 * abs(z), sum = 0.0;
    for (int k = 0; k < 4; ++k) {
        ivec2 c = ivec2(k & 1, k >> 1);
        float here = z + clamp(dot(vec2(c) - f, slope), -limit, limit) - bias;
        float d = min(texelFetch(fixedDepth, i + c, 0).r, texelFetch(movingDepth, i + c, 0).r);
        vec2 w = mix(1.0 - f, f, vec2(c));
        sum += here < d ? w.x * w.y : 0.0;
    }
    return sum;
}
