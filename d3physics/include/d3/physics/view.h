// D3 Physics: the built-in lightweight view - pictures of what the engine is doing,
// drawn on the CPU. Meant for seeing and checking, not for beauty (that is D3 Graphics).
#pragma once

#include <string>

#include "d3/core/image.h"
#include "d3/physics/cells/cell_bodies.h"
#include "d3/physics/cells/cell_world.h"
#include "d3/physics/d2/light.h"
#include "d3/physics/d2/particles.h"
#include "d3/physics/d2/world.h"

namespace d3::phys::view {

enum class CellMode {
    Material,     // every cell in the colour of its material; hot cells glow
    Temperature,  // heat map: blue (cold) - black (ambient) - red - yellow (hot)
    Pressure,     // pressure (gas; liquids and powders: the weight above): green = 1 atm, white above, blue below
    Radiation,    // radiation level: dark (none) - green - pale yellow (strong)
    Current,      // electric current: black = none, yellow = the strongest in the picture
};

// One cell = scale x scale pixels.
Image renderCells(const cells::CellWorld& w, int scale = 2, CellMode mode = CellMode::Material);
// The same world seen at an angle: every non-gas cell is a small block `depth` pixels
// deep, with lit top and shaded side faces. Only a view: the simulation stays 2D.
Image renderCellsOblique(const cells::CellWorld& w, int scale = 3, int depth = 6);

// Pixel-art look for rea-box: every cell is one "pixel" of the art, with a stable grain per cell
// (sand is speckled, wood has stripes), outlines where a solid or powder meets gas, a lighter rim
// on liquid surfaces that ripples with time, flickering flames and a glow around fire and
// red-hot cells. `frame` drives the animation; the same world and frame give the same picture.
struct PixelStyle {
    int scale = 4;              // screen pixels per cell
    float grain = 0.12f;        // brightness spread of the per-cell grain, 0..1
    bool outlines = true;       // dark edge where a solid/powder meets gas
    bool liquidRim = true;      // light rim on liquid surfaces
    bool glow = true;           // fire and red-hot cells light up neighbouring gas
    bool shading = true;        // a little top light: lower cells of a column are darker
    uint32_t sky = 0;           // 0: the colour of material 0 (air); otherwise 0xAARRGGBB
    int depth = 0;              // 2D+: screen pixels of thickness drawn up and to the right of solid cells (0 = flat)
};
Image renderCellsPixel(const cells::CellWorld& w, const PixelStyle& style = {}, long frame = -1);
// Pieces (physical objects made of cells) over a picture from renderCellsPixel with the same scale:
// every cell turned with its body; `highlight` >= 0 outlines that piece (the edit tool's selection).
void drawPieces(Image& img, const cells::CellWorld& w, const cells::CellBodies& b, const PixelStyle& style = {}, int highlight = -1);
// The same, one cell = one RGBA pixel (bytes R, G, B, A; rows top to bottom), for uploading as
// a texture: out must hold width * height * 4 bytes. Draw it scaled with nearest filtering.
void writeCellsRGBA(const cells::CellWorld& w, uint8_t* out, const PixelStyle& style = {}, long frame = -1);
// Palette icons. materialIcon: the material drawn by its own cell rules inside a dark frame, as a
// heap (powder), a drop (liquid), puffs (gas) or a full plate (solid). elementIcon: a plate with
// the chemical symbol in a 3x5 pixel font and the atomic number in the corner (0: none).
Image materialIcon(const cells::CellWorld& w, int material, int size = 16);
Image elementIcon(const std::string& symbol, int z, uint32_t plateRgb, int size = 16);
uint32_t elementPlateColor(int z);  // by group: non-metals blue, noble gases violet, actinides green...
void drawText3x5(Image& img, int x, int y, const std::string& text, Color c, int scale = 1);

struct Camera2D {
    d2::Vec2 center{0, 0};
    float pixelsPerMeter = 40.0f;
    int width = 640, height = 360;
};
// Bodies: static grey, dynamic coloured by index; contact points as red dots.
Image renderWorld(const d2::World& w, const Camera2D& cam);
// Draws the bodies of a World over an existing picture (for example over renderCells()).
void drawBodies(Image& img, const d2::World& w, const Camera2D& cam, bool skipStatic = true);
// The camera under which a World drawn over renderCells(cellWorld, scale) lines up with the cells.
Camera2D cellCamera(const cells::CellWorld& w, int scale, d2::Vec2 origin = {});
// Draws ropes, sheets and soft balls (their links) over a picture made with the same camera.
void drawParticles(Image& img, const d2::Particles& p, const Camera2D& cam);
// Illuminance on one layer of a 2D+ scene (white = brightest in the picture), with the
// outlines of every layer's objects drawn on top.
Image renderLight(const d2::LayerScene& scene, int layer, const Camera2D& cam);

}  // namespace d3::phys::view
