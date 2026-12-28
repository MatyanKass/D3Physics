// The things of the demo as triangle meshes, made by code. No files, no graphics interface: plain bytes to upload.
// How to draw them: README.md in this folder.
//
// Frames as in the physics: +Y up, +Z forward, +X left, metres; triangles are counter-clockwise from outside.
// A car's origin lies on the ground under its middle, like the body frame of vehiclePreset(); a loose object's
// origin is the origin of its physics body.
#pragma once
#include <cstddef>
#include <cstdint>
#include <memory>
#include <string>
#include <vector>

namespace models {

// 16 bytes. place = Part::centre + p[0..2] / 32767 * Part::scale. As normalised shorts and bytes in OpenGL ES 3.0.
struct Vertex {
    int16_t p[3];
    int16_t ao;       // 0 dark .. 32767 open sky: share of the sky that the object itself does not cover
    int8_t n[4];      // normal / 127; [3] is a free number: Part::Kind::Plant how far it sways 0..127, else 0
    int16_t uv[2];    // uv = value / 32767 * kUvSpan
};
constexpr float kUvSpan = 16;

enum class MaterialId : uint8_t {
    Paint, PaintDark, PlasticBlack, GapDark, Chrome, RimMetal, RimDark, SteelBrushed, DiscSteel, CaliperPaint,
    Rubber, Tread, Glass, GlassTint, LampGlass, LampReflector, LampHead, LampBrake, LampRed, LampAmber,
    Mesh, Plate, Interior, InteriorDark, Leather, Underbody,
    Wood, WoodEnd, Steel, PaintBlue, PaintWhite, PaintRed, ConeOrange, Brick, Concrete, Stone, BallPanels,
    Bark, Leaves, Needles, Grass, CardTree, Checker, RopeFibre, Cloth, LampLight, BallRed, BallBlue,
    WoodDark, WoodGrey, Cardboard, Tape, Ink, PaintOlive, PaintYellow, RustMetal, PlasticBlue, Ember, Dial, Screen, Carpet, Belt,
    Count
};

enum class TextureId : uint8_t {
    None, Flakes, RubberSide, Tread, Brushed, Concrete, Wood, WoodEnd, Bark, Leaves, Needles, Grass, Stone, Brick,
    Grille, Rust, Leather, TreeCards, Checker, Rope, Panel, Worn,
    Count
};

struct Material {
    const char* name;
    float colour[3];          // linear light, base colour; the texture's rgb is a factor around 1 (rgb * 2)
    float alpha;              // 1 opaque; less: draw after the opaque ones, back to front
    float roughness, metal;   // 0..1
    float coat;               // 0..1, a second smooth layer of lacquer on top (roughness 0.04)
    float emission[3];        // linear light added; lamps: the value when lit, see `lamp`
    TextureId texture;
    float detail;             // strength of the height in the texture's alpha as a bump
    enum Lamp : uint8_t { Always, Head, Brake, Reverse, Amber } lamp;   // what lights the emission
    bool tint;                // colour may be replaced per object (paint)
    bool cutout;              // texture alpha < 0.5: no pixel. Such textures have no height
    bool twoSided;
};
const Material& material(MaterialId m);

struct Range { MaterialId material; uint32_t first, count; };   // of indices

struct Lod {
    uint32_t firstVertex = 0, vertices = 0;   // into Model::vertices; indices count from firstVertex
    std::vector<Range> ranges;                // at most one per material, transparent ones last
    float error = 0;                          // m, about how far the shape is from the full one
    uint32_t triangles() const { uint32_t n = 0; for (const Range& r : ranges) n += r.count / 3; return n; }
};

// One piece that moves as a whole.
struct Part {
    enum Kind : uint8_t {
        Body,       // stands still in the frame of the object
        Wheel,      // turns and steers: draw at Vehicle::wheelPose; right hand wheels turned half a circle about Y
        Caliper,    // steers but does not turn; same place, mirrored in the same way
        SteeringWheel,  // turns about its local Z at `pivot`
        Plant, Card,
        GaugeSpeed, GaugeRpm,   // needles: turn about their local Z by -kGaugeSweep * share of the full scale
        Cabin,      // what is inside a closed car: only worth drawing near it
    } kind = Body;
    std::string name;
    float pivot[3] = {0, 0, 0};               // where its origin belongs in the frame of the object
    std::vector<float> places;                // wheels and calipers: x, y, z of every hub at rest, order of the physics
    float turn[4] = {0, 0, 0, 1};             // and how it is turned there (x, y, z, w)
    float centre[3] = {0, 0, 0}, scale = 1;   // to unpack vertices, in the frame of the part
    float lo[3] = {0, 0, 0}, hi[3] = {0, 0, 0};   // bounds, same frame
    std::vector<Lod> lods;                    // finest first; a missing coarse one: do not draw the part
};

constexpr float kGaugeSweep = 4.712389f, kGaugeKmh = 220, kGaugeRpm = 8000;   // rad and full scale of the dials

struct Hull { std::vector<float> points; };   // x, y, z ...: corners of a convex body for buildHull()

struct Model {
    std::string name;
    std::vector<Vertex> vertices;
    std::vector<uint16_t> indices;            // counted from Lod::firstVertex
    std::vector<Part> parts;
    float paint[3] = {0, 0, 0};               // colour for `tint` materials that suits it; all 0: that of the material
    std::vector<Hull> hulls;                  // collision shapes that fit the drawing
    const Part* part(const char* n) const { for (const Part& p : parts) if (p.name == n) return &p; return nullptr; }
};

// RGBA bytes with all smaller sizes behind it (box filter), the largest first. rgb: factor * 128, stored without
// gamma; alpha: height, or for cut-outs the shape. All repeat in both directions.
struct Texture { TextureId id; int width = 0, height = 0, mips = 0; std::vector<uint8_t> bytes; };

struct Library {
    std::vector<Model> models;
    std::vector<Texture> textures;            // the ones that texture() cannot make: TreeCards, pictures of the plants
    const Model* find(const char* name) const { for (const Model& m : models) if (m.name == name) return &m; return nullptr; }
};

// Makes everything from formulas. Seconds, not milliseconds: meant for the build machine (bake.cpp).
Library build();
Model buildModel(const std::string& name);    // one of modelNames(), with occlusion
std::vector<std::string> modelNames();

// Cheap: a load of what the bake tool wrote. false: not such a file or damaged.
std::vector<uint8_t> save(const Library& l);
inline constexpr uint32_t kFileVersion = 2;   // of save(); an older file does not load, and models_in.cpp does not compile with it
bool load(Library& out, const uint8_t* bytes, size_t size);

Texture texture(TextureId id);                // made on the spot, some ms each; may run on any thread; TreeCards: empty
void addMips(Texture& t, bool cutout);        // from the first width * height * 4 bytes

}  // namespace models
