# Models of the demo

Everything is made by code in this folder: smooth bodies as fields, meshed, cut along design curves and thinned out.
`models.h` is all that the program needs; the kit runs on the build machine.

## Getting them
- `models_bake models.bin [models.gen.h]` writes all models once, at build time. In the program: `load(library, bytes, size)`.
- Textures are not in the file: `texture(id)` makes them at start (any thread, a few ms each on a PC). Upload as RGBA8,
  all sizes are there, `GL_REPEAT`, trilinear; anisotropy 2..4 helps the ground view of planks and treads.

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
   `cutout`: `discard` below alpha 0.5; the small sizes keep the coverage. Do not turn the normals of leaves for back
   faces: they are those of the whole crown, so that a heap of flat cards is lit like one round thing.
4. Cars: `Body` parts at the pose of the chassis body. `Wheel` at `Vehicle::wheelPose()`, times half a turn about Y for
   wheels with x < 0 (the outside of the wheel is +X). `Caliper` at the same hub with the steering but without the spin,
   on the right hand side mirrored (x -> -x, front faces turn over). `SteeringWheel`: `pivot`, `turn`, then about local Z.
   `places` holds the hubs at rest, for pictures and checks.

LOD by size on the screen: 0 above about 250 px height, 1 above 60 px, 2 below (weak phones: one step coarser).

## Looking at them
`models_preview coupe out.ppm 0 35 12 6.5 30` (lod, yaw, pitch, distance, field of view), see the top of `preview.cpp`.
