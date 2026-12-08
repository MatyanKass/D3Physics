// D3 Physics: the built-in lightweight view - pictures of what the engine is doing,
// drawn on the CPU. Meant for seeing and checking, not for beauty (that is D3 Graphics).
#pragma once

#include "d3/core/image.h"
#include "d3/physics/cells/cell_world.h"
#include "d3/physics/d2/light.h"
#include "d3/physics/d2/particles.h"
#include "d3/physics/d2/world.h"

namespace d3::phys::view {

enum class CellMode {
    Material,     // every cell in the colour of its material; hot cells glow
    Temperature,  // heat map: blue (cold) - black (ambient) - red - yellow (hot)
    Pressure,     // gas pressure: green = 1 atm, towards white above, towards blue below
    Current,      // electric current: black = none, yellow = the strongest in the picture
};

// One cell = scale x scale pixels.
Image renderCells(const cells::CellWorld& w, int scale = 2, CellMode mode = CellMode::Material);
// The same world seen at an angle: every non-gas cell is a small block `depth` pixels
// deep, with lit top and shaded side faces. Only a view: the simulation stays 2D.
Image renderCellsOblique(const cells::CellWorld& w, int scale = 3, int depth = 6);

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
