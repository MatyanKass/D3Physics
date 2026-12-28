// D3 Physics 3D: a piece of a WaterSurface that is a real body of liquid.
//
// The height field (WaterSurface) is right for a sea and wrong where a wave overturns or a car plunges in. A LiquidZone is
// a box of Liquid that sits in it, stays in place or follows a point. In a rim along its sides the liquid follows the
// height field; inside, the height field copies the liquid. So waves run in and out, and what happens in the zone goes
// on outside. This takes the place of both step() calls:
//
//     zone.step(dt, &world);   // water.step() and liquid.step()
//     world.step(dt);
//
// Water is counted once: height field outside the core + liquid inside + what is owed at the moment = volumeUnits(),
// which only sources, addWater() and the like change. What is owed goes back to the height field in the rim.
//
// A height field around a 3D grid is the setting of Chentanez, Mueller & Kim 2014, "Coupling 3D Eulerian, heightfield and
// particle methods for interactive simulation of large scale liquid phenomena"; the rim and its books here are our own.
//
// Limits: the height field knows no motion in depth, so short waves on deep water are partly thrown back at the rim
// (cells of 0.5 m, water 1.5 m deep, waves 10-15 cm high: 4 % at a length of 16 m, 5 % at 8 m, 11 % at 4 m; on 3 m of water
// 8 % at 8 m). Waves lower than half a cell of liquid lose more: 2 cm high ones 9-18 %. LiquidParams::band is always 3 here.
// Water that flies out through the top or over the sides goes on as WaterSurface::drops(). Bodies in the core feel the
// liquid, others the height field; a body on the edge feels the one its middle is in. Air, foam and wet ground are those of the height field.
#pragma once

#include <memory>

#include "d3/physics/d3/liquid3d.h"
#include "d3/physics/d3/water3d.h"

namespace d3::phys::dim3 {

struct LiquidZoneDesc {
    DVec3 centre;               // x, z: middle of the box; y: its lower side
    float sizeX = 7.5f, height = 3, sizeZ = 7.5f;  // m; sizeX and sizeZ become whole cells of the height field
    float cell = 0.125f;        // m; becomes a whole part of a cell of the height field
    int rim = 0;                // width of the rim in cells of the height field, 0: about 8 cells of liquid
    int every = 1;              // 2: the liquid steps in every second call, twice as far: half the work, spread over both calls. It is one call
                                // ahead then; surface() takes the vertices back by their velocity
};

class LiquidZone {
public:
    LiquidZone(WaterSurface& water, const LiquidZoneDesc& desc);  // `water`, at least 8 x 8 cells, must stay where it is and outlive the zone
    // The same in three calls of build(), so that no step pays for all of it. The first two only prepare; the third takes the water as
    // it is then. Until that, live() is false, the height field knows nothing of the box, and only build() may be called.
    struct InParts {};
    LiquidZone(WaterSurface& water, const LiquidZoneDesc& desc, InParts);
    bool build();                                 // returns live()
    bool live() const;
    LiquidZone(const LiquidZone& other, WaterSurface& water);     // goes on from there on `water`, a copy of the other's
    ~LiquidZone();                                // gives the water back: the surface stays, what flies becomes drops, to the unit
    LiquidZone(LiquidZone&&) noexcept;
    LiquidZone& operator=(LiquidZone&&) noexcept;

    void step(float dt, World* world = nullptr);
    // After world.step(): no particle is left inside of a body that has moved. What finds no room beside it is owed, to the unit.
    // Optional: without it particles lie up to a step's way deep in moving bodies until the next step. In a half step (`every`) it is for
    // the picture only, and does nothing around bodies with walls thinner than the cells.
    void settle(World& world);
    // Moves the box by whole cells of the height field when its middle is more than an eighth of it away from the point.
    // Returns whether it moved. It waits while half of a step is still to come (`every`), at most every - 1 calls. Water that comes in is that of the height field.
    bool moveTo(double x, double z);

    Liquid& liquid();
    const Liquid& liquid() const;
    // The part to be drawn: it ends in the middle of the rim. With the world, after its step: around a body the surface goes along
    // with it to where the body is now, else it lags one or two steps and stands through its walls.
    void surface(LiquidMesh& out, const World* world = nullptr);
    // Where the liquid is drawn and the height field is not: x0, z0, x1, z1.
    struct Rect { double x0, z0, x1, z1; bool holds(double x, double z) const { return x > x0 && x < x1 && z > z0 && z < z1; } };
    Rect rect() const;
    // How much of its own shape surface() shows: 0 is that of the height field. To let a zone come and go without a jump.
    void show(float share);
    Rect core() const;                            // here the height field is a copy

    int64_t volumeUnits() const;                  // both waters, in WaterSurface::unitVolume(); constant but for sources
    int64_t owedUnits() const;                    // the part of it that is in neither at the moment
    double volume() const;                        // m^3
    uint64_t stateHash() const;
    size_t memoryBytes() const;
    float msTotal() const;                        // of the last step, height field included

    struct Data;
    Data& data() { return *d_; }

private:
    std::unique_ptr<Data> d_;
};

}  // namespace d3::phys::dim3
