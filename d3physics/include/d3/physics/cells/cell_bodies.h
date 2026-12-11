// D3 Physics: rigid bodies living in the cell world (rea-box: a crate on a sand pile, a
// log floating in water, a floor that burns away under a barrel).
//
//   terrain  - solid and powder cells become static boxes of the rigid World, rebuilt
//              whenever those cells change;
//   liquids  - every liquid cell covered by a dynamic body pushes it up with the weight
//              of that cell of liquid (Archimedes) and slows it down (drag).
//   blast    - where gas pressure differs across a body, the body is pushed from the high
//              side to the low side (force = pressure difference x area).
//
// Honest limits: a body pushes cells only straight up (a crate pressed sideways into sand
// does not plough it), and only while it overlaps the cell centres; powders hold bodies like solid
// ground; gas flows through a body's outline, so a body feels a blast passing by but
// cannot hold a pressure difference like a piston; heat does not pass between cells and bodies.
#pragma once

#include <vector>

#include "d3/physics/cells/cell_world.h"
#include "d3/physics/d2/world.h"

namespace d3::phys::cells {

class CellBodies {
public:
    // origin: world position of the lower-left corner of cell (0, 0).
    CellBodies(d2::World& world, const CellWorld& cellWorld, d2::Vec2 origin = {}) : w_(world), c_(cellWorld), origin_(origin) {}
    // With a world it may change: bodies also push cells aside (displace = true by default).
    CellBodies(d2::World& world, CellWorld& cellWorld, d2::Vec2 origin = {}) : w_(world), c_(cellWorld), mut_(&cellWorld), origin_(origin) {}
    // Bodies take their cells: water and sand inside a body move up out of it (a sinking crate
    // raises the water, sand piles on a crate instead of falling through it). Needs the
    // non-const constructor.
    bool displace = true;

    float fluidDrag = 3.0f;      // 1/s: how fast a liquid takes away the speed of what moves through it (tuned)
    float terrainFriction = 0.6f;
    float gasPush = 1.0f;        // multiplier of the force of gas pressure differences (1 = physical, 1 atm = 101325 Pa)

    // Call once per frame before world.step(): rebuilds the terrain if cells changed and
    // applies the forces of liquids.
    void update();
    // Take the terrain out of the rigid World (bodies that rested on it wake and fall); nothing
    // else in the World changes. The next update() builds it again unless enabled is false.
    void removeTerrain();
    bool enabled = true;  // false: update() does nothing (and leaves no terrain behind once removed)
    void setOrigin(d2::Vec2 origin) { origin_ = origin; maskHash_ = ~maskHash_; }  // rebuilt at the next update
    d2::Vec2 origin() const { return origin_; }
    int terrainBody() const { return terrain_; }
    void removeBlocks() { if (mut_) mut_->clearBlocked(); prev_.clear(); }

    // A crate of cells: a dynamic box w x h cells with its lower-left corner at cell (x, y), as heavy as
    // that material (shape material = the cell material, so an iron crate is pulled by magnets).
    int addCrate(int x, int y, int wCells, int hCells, int material);
    // Electromagnets: every electromagnet cell with current pulls dynamic shapes whose ShapeDef.material
    // is a magnetic cell material (iron) towards itself: pull x magnet x amperes / (1 + (r / 4 cells)^2)
    // newtons, out to magnetRange cells, at most magnetMaxG times the body's weight in all. Tuned for play.
    float magnetPull = 0.05f;
    int magnetRange = 32;
    float magnetMaxG = 30.0f;
    d2::Vec2 magnetForce(int body) const { return body < int(magF_.size()) ? magF_[size_t(body)] : d2::Vec2{}; }

    int terrainBoxes() const { return boxes_; }
    int rebuilds() const { return rebuilds_; }
    // Share of the body's area that is under liquid, 0..1 (from the last update).
    float submerged(int body) const { return body < int(sub_.size()) ? sub_[size_t(body)] : 0.0f; }

private:
    void rebuildTerrain();
    void applyLiquids();
    void applyMagnets();

    d2::World& w_;
    const CellWorld& c_;
    CellWorld* mut_ = nullptr;
    void displaceCells();
    d2::Vec2 origin_;
    int terrain_ = -1, boxes_ = 0, rebuilds_ = 0;
    uint64_t maskHash_ = 0;
    std::vector<float> sub_;
    std::vector<d2::Vec2> magF_;
    std::vector<int> magnets_;
    std::vector<std::pair<int, int>> covered_;
    std::vector<uint8_t> prev_;  // cells taken at the last update
};

}  // namespace d3::phys::cells
