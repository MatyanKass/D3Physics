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

#include <string>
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
    void setOrigin(d2::Vec2 origin) { origin_ = origin; groundStale_ = true; }  // rebuilt at the next update
    d2::Vec2 origin() const { return origin_; }
    int terrainBody() const { return terrain_; }
    void removeBlocks() { if (mut_) mut_->clearBlocked(); prev_.clear(); }

    // A crate of cells: a dynamic box w x h cells with its lower-left corner at cell (x, y), as heavy as
    // that material (shape material = the cell material, so an iron crate is pulled by magnets).
    int addCrate(int x, int y, int wCells, int hCells, int material);
    // Electromagnets: every electromagnet cell with current pulls dynamic shapes whose ShapeDef.material
    // is a magnetic cell material (iron) towards itself: pull x magnet x amperes / (1 + (r / 4 cells)^2)
    // newtons, out to magnetRange cells, at most magnetMaxG times the body's weight in all. Tuned for play.
    float magnetPull = 0.5f;
    int magnetRange = 32;
    float magnetMaxG = 30.0f;
    d2::Vec2 magnetForce(int body) const { return body >= 0 && body < int(magF_.size()) ? magF_[size_t(body)] : d2::Vec2{}; }

    // ---- pieces: drawn cells turned into a physical object (the rea-box "physics selection" tool)
    // makePiece takes the solid and powder cells in the rectangle (or where mask[(y - y0) * w + (x - x0)] != 0)
    // out of the field and makes one rigid body of them, as heavy as their materials; returns the
    // piece id or -1 if there was nothing to take. releasePiece puts its cells back into the field
    // where the body is now (cells that would land on something else are lost).
    struct PieceProps {
        bool fixed = false;        // does not move (still pushes and holds things)
        float friction = 0.6f, bounce = 0.0f;
        float densityScale = 1.0f; // x the density of its materials
        float gravityScale = 1.0f;
    };
    int makePiece(int x0, int y0, int x1, int y1, const uint8_t* mask = nullptr);
    bool releasePiece(int piece);
    int pieceCount() const { return int(pieces_.size()); }
    // A piece whose body was destroyed from outside (its id may now belong to another body) is dead.
    bool pieceAlive(int piece) const {
        if (piece < 0 || piece >= int(pieces_.size())) return false;
        const Piece& p = pieces_[size_t(piece)];
        return p.body >= 0 && w_.isAlive(p.body) && w_.bodyGeneration(p.body) == p.gen;
    }
    void destroyPiece(int piece);  // removes the object and its cells
    // Save / load the pieces (cells, temperatures, properties, place, angle, speed), to keep next to
    // CellWorld::save. Materials are matched by name. Loading replaces the current pieces; piece ids
    // stay the same. On failure nothing changes.
    std::vector<uint8_t> savePieces() const;
    bool loadPieces(const uint8_t* data, size_t size, std::string* error = nullptr);
    // Destroy the CellBodies before the World and the CellWorld it holds; do not destroy piece bodies
    // directly (use destroyPiece or releasePiece).
    int pieceBody(int piece) const { return pieceAlive(piece) ? pieces_[size_t(piece)].body : -1; }
    int pieceAt(d2::Vec2 worldPoint) const;  // -1 if none
    PieceProps pieceProps(int piece) const { return pieceAlive(piece) ? pieces_[size_t(piece)].props : PieceProps{}; }
    void setPieceProps(int piece, const PieceProps& p);  // rebuilds the body where it is, keeping its speed
    // move and turn (the edit tool: the game pauses, the player sets a place and an angle, e.g. 45 or 90 degrees)
    void setPiecePose(int piece, d2::Vec2 position, float angle);
    // drawing: w x h cells, material per cell (-1 empty) and temperature, cell (0, 0) lower-left;
    // cellCenter gives the world centre of a cell as the body is now
    int pieceWidth(int piece) const { return pieceAlive(piece) ? pieces_[size_t(piece)].w : 0; }
    int pieceHeight(int piece) const { return pieceAlive(piece) ? pieces_[size_t(piece)].h : 0; }
    int pieceMaterial(int piece, int cx, int cy) const;
    float pieceTemperature(int piece, int cx, int cy) const;
    d2::Vec2 pieceCellCenter(int piece, int cx, int cy) const;
    // the hand tool: hold a piece at a point and pull it towards where the finger is, in real time
    bool grab(d2::Vec2 worldPoint);       // true if a piece is under the point
    void dragTo(d2::Vec2 worldPoint) { handTarget_ = worldPoint; }
    void letGo() { handPiece_ = -1; }
    int heldPiece() const { return handPiece_; }
    float handStiffness = 120.0f;         // 1/s^2: how hard the hand pulls (tuned for play)
    float handMaxG = 40.0f;               // at most this many times the piece's weight
    int powderRebuildEvery = 8;           // frames: moving powder rebuilds the ground at most this often (solid changes: at once)

    int terrainBoxes() const { return boxes_; }
    int rebuilds() const { return rebuilds_; }
    // Share of the body's area that is under liquid, 0..1 (from the last update).
    float submerged(int body) const { return body >= 0 && body < int(sub_.size()) ? sub_[size_t(body)] : 0.0f; }

private:
    void rebuildTerrain();
    void applyLiquids();
    void applyMagnets();
    void applyHand();
    void buildPieceBody(int piece, d2::Vec2 position, float angle, d2::Vec2 velocity, float spin);

    d2::World& w_;
    const CellWorld& c_;
    CellWorld* mut_ = nullptr;
    void displaceCells();
    d2::Vec2 origin_;
    int terrain_ = -1, boxes_ = 0, rebuilds_ = 0;
    std::vector<uint8_t> ground_;   // per cell at the last rebuild: 1 solid, 2 powder, 0 other
    bool groundStale_ = true;
    std::vector<float> sub_;
    std::vector<d2::Vec2> magF_;
    struct Piece {
        int body = -1, w = 0, h = 0;
        std::vector<int16_t> mat;    // -1 empty
        std::vector<float> temp;
        d2::Vec2 local;              // body coordinates of the lower-left corner of cell (0, 0)
        PieceProps props;
        uint32_t gen = 0;            // World::bodyGeneration of body
    };
    int pieceOfBody(int body) const;
    uint32_t terrainGen_ = 0;
    int framesSincePowder_ = 0;
    bool blockedClean_ = true;
    std::vector<Piece> pieces_;
    int handPiece_ = -1;
    d2::Vec2 handLocal_, handTarget_;
    std::vector<int> magnets_;
    std::vector<std::pair<int, int>> covered_;
    std::vector<uint8_t> prev_;  // cells taken at the last update
};

}  // namespace d3::phys::cells
