# Models of the demo

Everything is made by code in this folder: smooth bodies as fields, meshed, cut along design curves and thinned out.
`models.h` is all that the program needs; the kit runs on the build machine.

## Getting them
- `models_bake models.bin [models.gen.h]` writes all models once, at build time. In the program: `load(library, bytes, size)`.
  The file is packed (steps from the vertex before, static range ANS): 6.0 MB of models in 3.4 MB, unpacked in some 50 ms on a PC core.
- `texture(id)` makes the textures at start: 9.5 MB with all sizes, some 0.2 s together on one core of a busy PC.
  Each may be made on a thread of its own. `TreeCards` is a picture of the baked plants: take it from `library.textures`.
  Upload as RGBA8, all sizes are there, `GL_REPEAT`, trilinear; anisotropy 2..4 helps the ground view of planks and treads.

## Drawing
1. One vertex buffer and one `GL_UNSIGNED_SHORT` index buffer per model (or one for all, with base offsets).
   16 bytes a vertex: `p, ao` = 4 x `GL_SHORT` normalised, `n` = 4 x `GL_BYTE` normalised, `uv` = 2 x `GL_SHORT` normalised.
   Place in the part = `centre + p * scale`; `uv * 16` is the texture coordinate. ES 3.0 has no base vertex: add
   `firstVertex * 16` to the attribute offsets.
2. For every part pick a LOD, draw its ranges with `material(range.material)`. Back faces are culled except `twoSided`.
   Ranges with `alpha < 1` come last in the list; draw them after all opaque things, without writing depth.
3. Colour: `base = colour * texture.rgb * 2` (textures hold 0.5 for "as it is"), all linear, no sRGB format.
   `ao` multiplies the light of the sky (not the sun). `coat` is a second smooth layer: Fresnel 0.04, mirror of the sky.
   `detail`: height in the texture's alpha; bump with `dFdx/dFdy` of the height, or leave it out on weak phones.
   `emission` counts when its `lamp` is on (`Always`: always). `tint` materials may get another colour per object.
   `cutout`: `discard` below alpha 0.5; the small sizes keep the coverage. Leaves need three things:
   never turn their normals for back faces (they are those of the clump and the crown); soft sun, as light comes
   through: `sun * max(0.0, dot(n, SUN) * 0.6 + 0.4) * (0.35 + 0.65 * ao)`; and look up their shadow some 0.35 m towards
   the sun. The far pictures (`CardTree`) take no shadow from trees, or one half of the cross turns black.
4. Cars: `Body` parts at the pose of the chassis body. `Wheel` at `Vehicle::wheelPose()`, times half a turn about Y for
   wheels with x < 0 (the outside of the wheel is +X). `Caliper` at the same hub with the steering but without the spin,
   on the right hand side mirrored (x -> -x, front faces turn over). `SteeringWheel`: `pivot`, `turn`, then about local Z.
   `Cabin` is the inside of a car: draw it from near only (the demo: LOD 0 always, the coarser one within 2.5 m).
   `GaugeSpeed`, `GaugeRpm`: needles, turned about local Z by `kGaugeSweep * value / kGaugeKmh` (or `kGaugeRpm`).
   `places` holds the hubs at rest, for pictures and checks.

LOD by size on the screen: 0 above about 250 px height, 1 above 60 px, 2 below (weak phones: one step coarser).

Wheels rise more on hard landings than the drawn wings allow: draw them at most `kCoupeRoom` / `kPickupRoom`
(`vehicles.h`) above their place at rest.

Plants: `Body` LODs near, the `Card` part from about 60 m (two crossed pictures; one turned to the eye also works).
Wind: move x and z by `n.w` (0 at the ground, 1 at the tips) times some cm.

## The same bytes everywhere
The baked file and the textures are equal, byte by byte, from gcc and clang on x64 (libstdc++) and from clang on arm64 (libc++, qemu): only
+ - * / and sqrt, the rest in `det.h`, and `-ffp-contract=off` (set in CMakeLists.txt; a build without it must set
the flag itself). Never call the dice twice in one list of arguments: compilers work them out in different order;
and give every sort a full order, as C++ libraries leave equal things in different places.
`models_test` holds the two checksums; new shapes or pictures need new numbers, checked with a second compiler.

## What there is
Sizes in metres; origin: g = on the ground in the middle, c = in the middle of the body.

| Model | Size, origin | Triangles by LOD | Hulls |
|---|---|---|---|
| coupe | 1.98 x 1.16 x 4.20, g | 52695 / 11570 / 1544 | 3 |
| pickup | 2.15 x 1.71 x 5.23, g | 63944 / 12879 / 1836 | 27 |
| lorry | flatbed with drop sides, g | 44471 / 9404 / 1052 | 7 |
| buggy | open, with a rear wing, g | 29024 / 4586 / 1430 | 21 |
| crate | 0.80 x 0.80 x 0.80, c | 1264 / 292 / 12 | 1 |
| drum rusty, drum fire, drum plastic | 0.60 x 0.90, g | about 800..1000 / 360..560 / 110..140 | 1 |
| gas bottle | 0.30 x 1.20, g | 972 / 580 / 176 | 1 |
| fuel can | 0.17 x 0.47 x 0.35, g | 472 / 216 / 12 | 1 |
| bench | 1.80 x 0.86 x 0.55, g | 836 / 228 / 180 | 6 |
| cable reel | 0.83 x 1.20 x 1.20, g | 1208 / 408 / 80 | 1 |
| sign | 0.74 x 2.64, g | 332 / 268 / 120 | 4 |
| container red, blue | 6.06 x 2.59 x 2.44, g | 2856 / 564 / 12 | 1 |
| rowboat | 1.36 x 0.62 x 3.20, at the keel | 1376 / 400 / 200 | 35 |
| crate 2 (slats) | 0.80 x 0.80 x 0.80, c | 876 / 300 / 12 | 1 |
| chest (painted) | 0.80 x 0.80 x 0.80, c | 1144 / 428 / 12 | 1 |
| carton | 0.80 x 0.80 x 0.80, c | 116 / 54 / 12 | 1 |
| plank | 0.20 x 1.60 x 0.80, c | 352 / 12 | 1 |
| barrel | 0.60 x 0.90 x 0.60, c | 1932 / 768 / 96 | 1 |
| barrel red | 0.60 x 0.90 x 0.60, c | 1932 / 768 / 96 | 1 |
| cone | 0.30 x 0.60 x 0.30, 0.15 above the ground | 500 / 144 / 30 | 1 |
| brick 1 | 0.25 x 0.11 x 0.12, c | 720 / 44 / 12 | 1 |
| brick 2 | 0.25 x 0.11 x 0.12, c | 726 / 44 / 12 | 1 |
| brick 3 | 0.25 x 0.11 x 0.12, c | 746 / 44 / 12 | 1 |
| brick 4 | 0.25 x 0.11 x 0.12, c | 726 / 44 / 12 | 1 |
| tyre | 0.64 x 0.21 x 0.64, c | 1360 / 264 / 80 | 1 |
| tyre stack | 0.65 x 0.82 x 0.65, g | 5440 / 1056 / 40 | 1 |
| tyre wall | 3.19 x 0.61 x 0.67, g | 3984 / 1224 / 200 | 1 |
| barrier | 2.00 x 0.88 x 0.60, g | 536 / 40 / 32 | 3 |
| ramp | 5.00 x 1.71 x 8.03, g | 2532 / 368 / 6 | 1 |
| flag pole | 0.24 x 4.40 x 0.24, c | 372 / 102 | 2 |
| raft | 2.98 x 0.32 x 1.99, c | 3044 / 492 / 12 | 1 |
| beach ball | 2.00 x 2.00 x 2.00, c | 1248 / 288 / 120 | 0 |
| fence | 2.58 x 1.27 x 0.14, g | 248 / 48 / 48 | 1 |
| lamp post | 0.48 x 6.08 x 2.26, g | 678 / 226 / 72 | 2 |
| start gate | 10.84 x 5.28 x 0.84, g | 2496 / 952 / 148 | 3 |
| stone 1 | 2.32 x 1.34 x 1.79, c | 1386 / 394 / 112 | 1 |
| stone 2 | 2.34 x 1.28 x 1.79, c | 1374 / 396 / 106 | 1 |
| stone 3 | 2.37 x 1.47 x 1.88, c | 1466 / 416 / 122 | 1 |
| stone 4 | 2.32 x 1.24 x 1.86, c | 1340 / 376 / 104 | 1 |
| stone 5 | 2.30 x 1.43 x 1.83, c | 1446 / 430 / 120 | 1 |
| tree oak | 8.31 x 7.16 x 6.76, g | 544 / 136 / card 4 | 1 |
| tree birch | 5.48 x 8.59 x 4.60, g | 408 / 118 / card 4 | 1 |
| tree pine | 3.95 x 8.78 x 3.93, g | 432 / 200 / card 4 | 1 |
| bush | 2.58 x 1.45 x 2.43, g | 68 / 18 / card 4 | 0 |
| grass | 0.52 x 0.43 x 0.59, g | 8 / 4 | 0 |
| tree oak 2 | 6.89 x 8.43 x 8.46, g | 544 / 136 / card 4 | 1 |
| tree oak 3 | 6.82 x 6.03 x 6.65, g | 526 / 136 / card 4 | 1 |
| tree birch 2 | 4.60 x 7.24 x 4.32, g | 408 / 118 / card 4 | 1 |
| tree pine 2 | 3.66 x 7.39 x 3.77, g | 432 / 200 / card 4 | 1 |
| tree pine 3 | 4.16 x 10.50 x 4.18, g | 432 / 200 / card 4 | 1 |
| bush 2 | 2.37 x 1.51 x 2.77, g | 68 / 18 / card 4 | 0 |

The numbers of the vehicles are with four wheels. Stones and the ball are made with a radius of about 1 to be scaled
evenly; the ball has no hull, use a sphere. The rest fits the shapes of the demo (crate 0.4, barrel 0.3 x 0.45, half brick
0.125 x 0.055 x 0.06, wedge 5 x 1.7 x 8, raft 3 x 0.3 x 2). Put a bigger crate as `crate` with a scale.
Variants of a tree share the far picture of the first one, in their own size.
Fences: one piece every 2.5 m along x. The start gate is passed along z.

## Physics
`Model::hulls` are convex, at most 64 points: call the engine's `buildHull(points, count, 64)`, its default is 32.
`vehicles.h` (needs the engine) does this for a car: `makeBody`, and `pickupDef()` is the proposal for the pickup.
How far the drawings stick out of their hulls: coupe 3 cm, pickup, lorry and buggy up to 3.5 cm (without mirrors, bars,
tubes, step, axles), stones 3 % of their radius, loose things up to 3.5 cm. The beds of the pickup and the lorry, the tub of
the buggy and the rowing boat are hollows with walls around them.
`lorryDef()` (3600 kg) and `buggyDef()` (780 kg) drive them, presets 8 and 9 of the demo. Of the two boxes of today's arcade car the coupe sticks out by up to 26 cm (tail).
The hulls of the fence, lamp post and gate are coarse (up to 33 cm). Trees: only the trunk is solid.

    tools/build3d.sh        # the engine, build/3d/libd3.a
    M=examples/native/models
    g++ -std=c++20 -O2 -ffp-contract=off -Id3core/include -Id3physics/include -I$M $M/test_vehicles.cpp $M/file.cpp \
        $M/materials.cpp $M/textures.cpp build/3d/libd3.a -lpthread -o build/vehicles_test
    build/vehicles_test build/models/models.bin

## Looking at them
`models_preview coupe out.ppm 0 35 12 6.5 30` (lod, yaw, pitch, distance, field of view), see the top of `preview.cpp`.
