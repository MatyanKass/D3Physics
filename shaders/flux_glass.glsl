// D3 Physics, Flux: glass and water by closed formulas. GLSL ES 3.00 (WebGL2, GTX 1660, phones).
// A snippet: paste or #include it below "#version 300 es" and the precision lines.
// The same formulas in C++, tested: d3/physics/d3/flux_glass.h. No loops, no rays; at most one texture
// read per call, and that one is yours. Lengths in metres, absorption in 1/m, directions of unit length.
//
// A window pane in a fragment shader:
//     float c = dot(n, -view);
//     vec3 through = texture(uScene, uv + fluxScreenShift(nView, 1.5, behind, depth, uProjection)).rgb
//                    * fluxGlassTransmit(c, 0.006, uAbsorption, 1.5);
//     colour = through + reflection * fluxPaneReflection(c, 1.5);

// Share that one clean surface throws back; ior: index behind over index before the surface.
float fluxFresnel(float cosine, float ior) {
    float c = min(abs(cosine), 1.0), g2 = ior * ior - 1.0 + c * c;
    if (g2 <= 0.0) return 1.0;
    float g = sqrt(g2), a = (g - c) / (g + c), b = (c * (g + c) - 1.0) / (c * (g - c) + 1.0);
    return min(1.0, 0.5 * a * a * (1.0 + b * b));
}
// Both surfaces of a pane with all the light that goes to and fro between them.
float fluxPaneReflection(float cosine, float ior) {
    float r = fluxFresnel(cosine, ior);
    return 2.0 * r / (1.0 + r);
}
float fluxInside(float cosine, float ior) {  // cosine of the bent way
    return sqrt(max(1.0 - (1.0 - cosine * cosine) / (ior * ior), 0.0));
}
// Colour of light behind a pane: Beer-Lambert along the bent way.
vec3 fluxGlassTransmit(float cosine, float thickness, vec3 absorption, float ior) {
    return (1.0 - fluxPaneReflection(cosine, ior)) * exp(-absorption * (thickness / max(fluxInside(cosine, ior), 1e-3)));
}
// Colour of something seen through `way` metres of water or thick glass, with the light the stuff itself
// scatters to the eye.
vec3 fluxDepthColour(vec3 behind, vec3 scattered, float way, vec3 absorption) {
    return mix(scattered, behind, exp(-absorption * way));
}

// A flat pane moves the line of sight sideways by this (m) and does not turn it.
vec3 fluxPlateShift(vec3 view, vec3 n, float thickness, float ior) {
    float c = -dot(n, view);
    vec3 miss = (view + n * c) * (thickness * (1.0 / (ior * max(fluxInside(c, ior), 1e-3)) - 1.0 / max(c, 1e-3)));
    return miss - view * dot(miss, view);
}
// Offset in texture coordinates at which to read the picture behind a curved, wavy or frosted surface.
// n: normal in view space, z to the eye; behind: metres from the surface to what is seen; depth: from the
// eye to that. If the pixel found there lies before the surface, read the unshifted one instead.
vec2 fluxScreenShift(vec3 n, float ior, float behind, float depth, mat4 projection) {
    float turn = (1.0 - 1.0 / ior) * behind / max(depth, 1e-3) / max(n.z, 0.2);
    return -0.5 * vec2(projection[0][0] * n.x, projection[1][1] * n.y) * turn;
}
// The same per colour: glass bends blue more. Read the picture three times at shift * these factors.
vec3 fluxColourFringe(float ior, float abbe) {  // abbe: 60 crown glass, 30 flint, 56 water
    float spread = 0.5 / max(abbe, 1.0);         // half of (n_F - n_C) / (n_d - 1)
    return vec3(1.0 - spread, 1.0, 1.0 + spread);
}

// Light patterns on the ground below water: gain by the bend of the surface above. divergence: d n.x / d x +
// d n.z / d z of the normal of the water, 1/m; distance: depth of the water. Multiply sunlight with it.
float fluxWaterCaustic(float divergence, float ior, float distance, float most) {
    return clamp(1.0 / max(1.0 - distance * (1.0 - 1.0 / ior) * divergence, 1.0 / most), 0.0, most);
}
