// D3 Physics, Flux: light from the voxel levels and the sun's shadow tables. GLSL ES 3.00, GLSL 4.50 for Vulkan.
// A snippet: paste or #include it below "#version 300 es" and
//     precision highp float; precision highp int; precision highp sampler3D;
// or below "#version 450". No implicit derivatives: it works in every shader stage and in branches.
//
// Upload (C++ side): FluxTextureInfo i = flux.textureInfo(true);
//     one 3D texture, RGB9_E5 (GL_RGB9_E5, VK_FORMAT_E5B9G9R9_UFLOAT_PACK32), i.width x i.height x i.depth, linear filter,
//     clamped to the edge, no mipmaps. Whenever flux.textureVersion(l) changes: flux.fillTexture(l, buffer, true) and copy two
//     blocks: the slices l * cells .. (l + 1) * cells - 1 with the light, and the cube of cells^3 texels at
//     (l % 3 * cells, l / 3 * cells, levels * cells) with the places of surfaces. Then set the inputs.
//     64 cells and 3 levels: 192 x 128 x 256, 24 MB. OpenGL ES promises 256 per side: more needs a look at the limit.
//     textureInfo(false) leaves the surfaces out: then only the calls with `off` may be used.
//
// Inputs, one of:
//   (nothing defined)  plain uniforms, for OpenGL and WebGL.
//   FLUX_VULKAN        a uniform block (std140, 96 bytes: vec4 level[5]; vec4 info = cells, levels, 0, 0) and a combined image
//                      sampler. Defaults: FLUX_SET 0, FLUX_BLOCK_BINDING 0, FLUX_TEXTURE_BINDING 1; define your own before.
//   FLUX_OWN_INPUTS    define uFlux, uFluxLevel, uFluxLevels (int) and uFluxCells (float) yourself, for example as members
//                      of your frame block.
// uFluxLevel[l]: xyz = i.level[l].corner + flux.origin() - (origin of your shader space), w = i.level[l].cell.
//
// Layout: side s of the light cube (0 +x, 1 -x, 2 +y, 3 -y, 4 +z, 5 -z) lies at x block s / 2, y block s & 1.
// Each texel is the irradiance (W/m^2) on a surface in the middle of the cell that faces this side.
#if defined(FLUX_VULKAN)
#ifndef FLUX_SET
#define FLUX_SET 0
#endif
#ifndef FLUX_BLOCK_BINDING
#define FLUX_BLOCK_BINDING 0
#endif
#ifndef FLUX_TEXTURE_BINDING
#define FLUX_TEXTURE_BINDING 1
#endif
layout(std140, set = FLUX_SET, binding = FLUX_BLOCK_BINDING) uniform FluxBlock { vec4 level[5]; vec4 info; } fluxBlock;
layout(set = FLUX_SET, binding = FLUX_TEXTURE_BINDING) uniform sampler3D uFlux;
#define uFluxLevel fluxBlock.level
#define uFluxLevels int(fluxBlock.info.y)
#define uFluxCells fluxBlock.info.x
#elif !defined(FLUX_OWN_INPUTS)
uniform sampler3D uFlux;
uniform vec4 uFluxLevel[5];
uniform int uFluxLevels;
uniform float uFluxCells;
#endif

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
    return textureLod(uFlux, q / vec3(textureSize(uFlux, 0)), 0.0).rgb;
}
// Way from the middle of a cell to the nearest surface towards its next and its previous neighbours, in cells: 0..1, 1.05: none.
void fluxWalls(int level, vec3 cell, out vec3 next, out vec3 previous) {
    ivec3 at = ivec3(cell) + ivec3(level % 3, level / 3, uFluxLevels) * int(uFluxCells);
    vec3 v = floor(texelFetch(uFlux, at, 0).rgb * 16.0 + 0.5);
    previous = floor((v + 0.5) / 22.0);
    next = (v - 22.0 * previous) * 0.05;
    previous *= 0.05;
}
// 1 for each axis along which a surface lies between the middle of cell c and the place c + f, 0 for the others. The surface that
// is being lit, through s with normal n, does not count. All in cells.
vec3 fluxBeyond(vec3 c, vec3 f, vec3 s, vec3 n, vec3 next, vec3 previous) {
    vec3 side = mix(vec3(-1.0), vec3(1.0), step(0.0, f)), way = mix(previous, next, step(0.0, f));
    vec3 own = max(dot(c - s, n), 0.05) / max(-n * side, vec3(1e-3));
    return (1.0 - step(abs(f), way)) * (1.0 - step(own - 0.1, way)) * side;
}
// The part of f that leads through no surface, at most half a cell along each axis.
vec3 fluxOpen(vec3 f, vec3 next, vec3 previous) {
    return clamp(f, vec3(-0.5), vec3(0.5)) * step(1.02, mix(previous, next, step(0.0, f)));
}
// Where to read the light of a surface at p with normal n, in cells of the level: the first cell whose middle lies in front of
// the surface and on this side of all others, shifted towards its neighbours for the filter, but never through a surface.
// n: the geometric normal, not one from a normal map. v: direction from p to the eye, or 0; it decides in the last twentieth of
// a cell before a corner. Two reads of the places, three to five beside other surfaces.
vec3 fluxPlace(int level, vec3 p, vec3 n, vec3 v) {
    vec3 s = (p - uFluxLevel[level].xyz) / uFluxLevel[level].w, an = abs(n), lo = vec3(1.5), hi = vec3(uFluxCells - 1.5), next, previous;
    vec3 q = clamp(s + 0.5 * n + 0.1 * v, lo - 0.49, hi + 0.49), c = floor(q) + 0.5;
    float most = max(an.x, max(an.y, an.z));
    // On a slanted surface that middle may still lie behind it. One step along the largest part of n is always enough.
    if (dot(c - s, n) < 0.0) c = clamp(c + sign(n) * (an.x == most ? vec3(1.0, 0.0, 0.0) : (an.y == most ? vec3(0.0, 1.0, 0.0) : vec3(0.0, 0.0, 1.0))), lo, hi);
    fluxWalls(level, c, next, previous);
    // Another surface between that middle and q: to the cell behind it.
    vec3 b = fluxBeyond(c, q - c, s, n, next, previous);
    if (b != vec3(0.0)) {
        c = clamp(c + b, lo, hi);
        fluxWalls(level, c, next, previous);
    }
    // On walls along the axes only sideways: the light changes little on the way out, and the filter stays on one layer.
    float flat_ = smoothstep(0.9, 0.99, most);
    vec3 f = q - c;
    f = fluxOpen(f - n * (dot(f, n) * flat_), next, previous);
    // Round an edge: the filter also reads the cell across. Seen from the neighbour that counts most, is it open?
    vec3 a = abs(f);
    float largest = max(a.x, max(a.y, a.z));
    if (a.x + a.y + a.z - largest < 0.001) return c + f;
    vec3 k = a.x == largest ? vec3(1.0, 0.0, 0.0) : (a.y == largest ? vec3(0.0, 1.0, 0.0) : vec3(0.0, 0.0, 1.0)), to = k * sign(f);
    fluxWalls(level, c + to, next, previous);
    b = fluxBeyond(c + to, f - k * f, s, n, next, previous) * (1.0 - k);
    if (b != vec3(0.0)) {
        // Then q may be behind that surface while c is not: when the way over the other neighbour crosses one too.
        vec3 next2, previous2;
        fluxWalls(level, c + b, next2, previous2);
        if (dot(fluxBeyond(c + b, k * f, s, n, next2, previous2), to) > 0.5) {
            c = clamp(c + to + b, lo, hi);
            fluxWalls(level, c, next, previous);
            f = q - c;
            return c + fluxOpen(f - n * (dot(f, n) * flat_), next, previous);
        }
    }
    return c + f * max(k, step(1.02, mix(previous, next, step(0.0, f))));
}

// Light on a surface with normal n read at one place, W/m^2. Three reads.
vec3 fluxFacing(int level, vec3 cell, vec3 n) {
    vec3 w = n * n;
    return w.x * fluxFetch(level, n.x >= 0.0 ? 0 : 1, cell) + w.y * fluxFetch(level, n.y >= 0.0 ? 2 : 3, cell) + w.z * fluxFetch(level, n.z >= 0.0 ? 4 : 5, cell);
}
// The same as flux.indirect() weighs it: exact for the net flow of light. Six reads.
vec3 fluxFacingFull(int level, vec3 cell, vec3 n) {
    vec3 a = 0.5 * (n * n + n), b = 0.5 * (n * n - n);
    return max(a.x * fluxFetch(level, 0, cell) + b.x * fluxFetch(level, 1, cell) + a.y * fluxFetch(level, 2, cell) + b.y * fluxFetch(level, 3, cell)
             + a.z * fluxFetch(level, 4, cell) + b.z * fluxFetch(level, 5, cell), vec3(0.0));
}
// Indirect light on a surface at p with normal n seen from the direction v, W/m^2. Multiply by albedo / pi for radiance.
// Needs the places of surfaces in the texture: textureInfo(true).
vec3 fluxIndirect(vec3 p, vec3 n, vec3 v) {
    int l = fluxLevelOf(p);
    return l < 0 ? vec3(0.0) : fluxFacing(l, fluxPlace(l, p, n, v), n);
}
vec3 fluxIndirectFull(vec3 p, vec3 n, vec3 v) {
    int l = fluxLevelOf(p);
    return l < 0 ? vec3(0.0) : fluxFacingFull(l, fluxPlace(l, p, n, v), n);
}
// Without them: `off`: how many cells to step off the surface along n. 1.0 is safe against light from behind a wall that is
// thinner than a cell but reads light a cell further out, and beside corners it still mixes in cells behind the next wall.
vec3 fluxIndirect(vec3 p, vec3 n, float off) {
    int l = fluxLevelOf(p);
    return l < 0 ? vec3(0.0) : fluxFacing(l, (p - uFluxLevel[l].xyz) / uFluxLevel[l].w + n * off, n);
}
vec3 fluxIndirectFull(vec3 p, vec3 n, float off) {
    int l = fluxLevelOf(p);
    return l < 0 ? vec3(0.0) : fluxFacingFull(l, (p - uFluxLevel[l].xyz) / uFluxLevel[l].w + n * off, n);
}
// Light in the air, for smoke, dust and leaves: mean of the six sides.
vec3 fluxAir(vec3 p) {
    int l = fluxLevelOf(p);
    if (l < 0) return vec3(0.0);
    vec3 cell = (p - uFluxLevel[l].xyz) / uFluxLevel[l].w, sum = vec3(0.0);
    for (int s = 0; s < 6; ++s) sum += fluxFetch(l, s, cell);
    return sum / 6.0;
}

// ---- the sun: Flux::sunShadow(level). Both depth tables as R32F, the tint as RGBA8, nearest texel. Keep all 32 bits: the last
// one tells the skin of a mesh, whose depth is that of the surface itself, from solids, whose depth is that of their middle.
struct FluxSunTable { vec3 corner; vec3 right; vec3 up; vec3 forward; float cell; float size; };  // corner in your shader space

float fluxSunDepth(highp sampler2D fixedDepth, highp sampler2D movingDepth, ivec2 c, float margin) {
    float a = texelFetch(fixedDepth, c, 0).r, b = texelFetch(movingDepth, c, 0).r;
    if ((floatBitsToInt(a) & 1) != 0) a += margin;
    if ((floatBitsToInt(b) & 1) != 0) b += margin;
    return min(a, b);
}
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
    float margin = 0.01 + t.cell * (0.5 + min(length(slope) / t.cell, 4.0));
    for (int k = 0; k < 4; ++k) {
        ivec2 c = ivec2(k & 1, k >> 1);
        float here = z + clamp(dot(vec2(c) - f, slope), -limit, limit) - bias;
        vec2 w = mix(1.0 - f, f, vec2(c));
        sum += here < fluxSunDepth(fixedDepth, movingDepth, i + c, margin) ? w.x * w.y : 0.0;
    }
    return sum;
}
