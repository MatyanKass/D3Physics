// D3 Physics: rigid bodies living in the cell world (rea-box: a crate on a sand pile, a
// log floating in water, a floor that burns away under a barrel).
//
//   terrain  - solid and powder cells become static boxes of the rigid World, rebuilt
//              whenever those cells change;
//   liquids  - every liquid cell covered by a dynamic body pushes it up with the weight
//              of that cell of liquid (Archimedes) and slows it down (drag).
//
// Honest limits: bodies do not push cells aside - a body sinking into water does not
// raise the water level, and a body cannot dig into sand; powders hold bodies like solid
// ground; gases do not act on bodies; heat does not pass between cells and bodies.
#pragma once

#include <vector>

#include "d3/physics/cells/cell_world.h"
#include "d3/physics/d2/world.h"

namespace d3::phys::cells {

class CellBodies {
public:
    // origin: world position of the lower-left corner of cell (0, 0).
    CellBodies(d2::World& world, const CellWorld& cellWorld, d2::Vec2 origin = {}) : w_(world), c_(cellWorld), origin_(origin) {}

    float fluidDrag = 3.0f;      // 1/s: how fast a liquid takes away the speed of what moves through it (tuned)
    float terrainFriction = 0.6f;

    // Call once per frame before world.step(): rebuilds the terrain if cells changed and
    // applies the forces of liquids.
    void update();

    int terrainBoxes() const { return boxes_; }
    int rebuilds() const { return rebuilds_; }
    // Share of the body's area that is under liquid, 0..1 (from the last update).
    float submerged(int body) const { return body < int(sub_.size()) ? sub_[size_t(body)] : 0.0f; }

private:
    void rebuildTerrain();
    void applyLiquids();

    d2::World& w_;
    const CellWorld& c_;
    d2::Vec2 origin_;
    int terrain_ = -1, boxes_ = 0, rebuilds_ = 0;
    uint64_t maskHash_ = 0;
    std::vector<float> sub_;
};

}  // namespace d3::phys::cells
