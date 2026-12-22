// D3 Physics 3D: destruction. Bodies are cut when they are hit, walls and bridges fall apart.
//
//     World world;
//     Fracture fracture(world);
//     int vase = world.addBox(...);
//     fracture.makeBreakable(vase, kFractureCeramic);
//     loop: world.step(dt); fracture.step(dt);     // always in this pair
//
// What happens in fracture.step():
//  1. Hits. Every hit the World reports on a breakable shape carries an energy. The energy decides:
//     nothing, a local hole, or the whole piece in Voronoi cells, small ones near the hit. What the
//     new surfaces cost is taken from the motion; the rest is given back to the two bodies, so a car
//     goes on through a wall instead of stopping dead at it. For the same reason heavy things that are
//     about to run into a structure are looked at one step ahead: what they will hit comes loose first.
//  2. Bonds. A structure is ONE body with many pieces that are glued together along their faces. It
//     costs nothing until something touches it. Hits break bonds near by; gravity and the bodies that
//     stand on it load the rest, and what is overloaded breaks, a few bonds per step, until the
//     remains stand or everything lies on the ground. What has lost its support falls as one body.
//     Pieces of debris do not fight for ever over a hair's breadth: what lies still is put to sleep.
//  3. Limits. Pieces per hit, pieces per step, debris in the world, smallest piece. Each can be
//     switched off with -1 (no limit). Work that does not fit in a step waits in a queue; it is
//     counted in pieces and bonds, never in milliseconds, so the result is the same on every device.
//
// Mass, momentum and angular momentum of the pieces equal those of the body to rounding (dust takes
// its share with it, see DustEvent), and the kinetic energy never grows.
//
// Honest limits. Fracture energies and strengths are game-sized round numbers, not a material test.
// Cracks appear at once, they do not grow. The load on bonds comes from linear beams between the
// centres of the pieces: exact for a cantilever or a column, an estimate where the load can choose
// between ways. Pieces are convex: meshes, height fields and planes do not break, a sphere or a
// capsule becomes a many-sided hull of the same volume when it is cut. Joints on a body that is cut
// to pieces are lost; joints on a structure stay with its largest part. A dent in metal moves the
// centre of mass by a hair, which changes the angular momentum about far points by as much.
// Pieces around a hole stay glued: later hits make more of them (params.maxShapes stops that).
#pragma once

#include <cstdint>
#include <memory>
#include <string>
#include <vector>

#include "d3/core/registry.h"
#include "d3/physics/d3/world.h"

namespace d3::phys::dim3 {

enum class FracturePattern : uint8_t {
    Glass,     // thin: cracks along rays and rings around the hit; thick: long shards
    Stone,     // crushed near the hit, blocks further away
    Wood,      // splinters along the grain, snaps at the hit
    Ceramic,   // a few large shards, some small ones
    Metal,     // dents; torn in two when the energy is enormous
    Ice,       // plates and shards
};

struct FractureMaterial {
    std::string name;
    FracturePattern pattern = FracturePattern::Stone;
    float toughness = 8000;      // J/m^2: energy per cross-section that breaks a whole piece (the impact strength of a data sheet)
    float surfaceEnergy = 3000;  // J per m^2 of new crack, with everything that is lost along the way: more = fewer pieces
    float tension = 3e6f;        // Pa, what a bond carries before it breaks
    float compression = 3e7f;    // Pa
    float shear = 4e6f;          // Pa
    float stiffness = 3e10f;     // Pa, how the load divides between bonds
    float ductility = 0;         // 0: brittle; 5: a bond yields and carries on until it is stretched 6 times
    float grain = 0.08f;         // m, usual size of the smallest pieces
    float spread = 3;            // a hit breaks bonds worth this many times those of the piece it met
    float scatter = 0.1f;        // share of that waste that throws the pieces apart instead
    float stretch = 1;           // how much longer pieces are along the grain
    bool holes = true;           // a hit too weak for the whole piece may still cut out a part
};

enum BuiltinFracture {
    kFractureGlass, kFractureConcrete, kFractureReinforced, kFractureStone, kFractureBrick, kFractureMortar,
    kFractureWood, kFractureCeramic, kFractureMetal, kFractureIce, kFractureBuiltinCount
};

struct FractureParams {
    bool enabled = true;
    int maxPiecesPerHit = 32;      // -1: as many as the energy pays for (at most 4096)
    int maxPiecesPerStep = 64;     // cells made in one step, the rest waits; -1: no limit
    int maxDebris = 400;           // bodies made by breaking; the oldest sleeping, then the smallest go first; -1: no limit
    int maxShapes = 256;           // of one body; a structure with more is not cut any finer, only its bonds break; -1: no limit
    int maxGeneration = 4;         // a piece of a piece of a piece ...; -1: no limit
    float minPiece = 0.02f;        // m, cube root of the volume; what is smaller becomes dust
    float debrisLifetime = 0;      // s, then the piece fades away; 0: stays
    float fadeTime = 1;            // s, the last part of the lifetime, see fade()
    float maxSpin = 60.0f;         // rad/s, of debris; -1: no limit. Beyond about 1 rad per step contacts add energy
    float waste = 0.5f;            // J lost as heat and noise for every joule that goes into cracks; the rest stays motion
    float fatigue = 0.3f;          // how fast hits that are too weak add up; 0: never
    float strength = 1;            // multiplies everything a material can bear: difficulty
    bool stress = true;            // structures check whether they can carry their load
    int bondWork = 12000;          // bond visits per step for that, about 0.05 us each
    int chainPerStep = 24;         // most bonds that overload may break in one step: how fast a collapse runs
    float reserve = 1.5f;          // a structure built with standsAsBuilt can carry this many times its load
    uint32_t seed = 1;             // other numbers give other cracks
};

// ---------------------------------------------------------------- building

struct BreakableDef {
    int material = kFractureConcrete;
    int bond = -1;                 // material of the bonds between pieces; -1: the weaker of the two pieces
    float gap = 0.02f;             // m, faces closer than this are glued
    bool standsAsBuilt = true;     // raise the strength of bonds that could not even carry the untouched structure
    // Static bodies: what holds them. Pieces that touch the box are glued to the world there. An empty
    // box: everything within `gap` of the lowest point along gravity.
    Aabb anchor;                   // in the frame of the body
    int anchorMaterial = -1;       // -1: like `bond`
    Vec3 grain;                    // wood: direction of the fibres in the frame of the body; 0: the longest side of each piece
};

struct PieceDef {                  // a part of a structure
    Vec3 position;                 // in the frame of the structure
    Quat rotation;
    Vec3 half;                     // a box
    std::shared_ptr<const Hull> hull;  // or a hull
    int material = -1;             // -1: that of the structure
    uint8_t surface = 0;           // the `material` byte of the shape
};

// ---------------------------------------------------------------- what happened, filled by step()

struct CrackEvent {                // for sound and pictures: one per hit that broke or dented something
    int body, shape;               // what was hit; may be gone now
    int material;                  // of the piece (bonds: of the bond)
    Vec3 point, normal;            // world; into the body
    float energy;                  // J that went into cracks
    float area;                    // m^2 of new crack surface
    int pieces;                    // cells made
    int bonds;                     // bonds broken
    float dent;                    // m, depth; only metal
    float radius;                  // m, of the broken region or of the dent
    bool overload;                 // broke under load, not from a hit
};
struct SplitEvent { int parent, body; };             // a new body that came out of `parent` (which may be gone)
struct DustEvent {                 // a piece too small for a body
    Vec3 point, velocity;
    float mass, size;              // kg, m
    int material;
};
struct GoneEvent { int body; Vec3 point; float mass; bool faded; };  // debris taken away by a limit or by its age

struct FractureStats {
    int objects = 0, pieces = 0, bonds = 0, debris = 0, waiting = 0;
    int cuts = 0, cells = 0, bondsBroken = 0, solving = 0, bondVisits = 0;
    float msHits = 0, msStress = 0, msTotal = 0;
};

// ---------------------------------------------------------------- pictures

enum FaceKind : uint8_t { kFaceOuter = 0, kFaceInner = 1 };  // skin of the original, or a crack

// Triangles of one piece in the frame of its shape. Corners are not shared between faces. Texture
// coordinates are metres on the plane of the face in the frame of the original solid, so the pattern
// runs on from piece to piece.
struct PieceMesh {
    std::vector<Vec3> positions, normals;
    std::vector<float> uv;                 // 2 per position
    std::vector<uint32_t> outer, inner;    // triangles
};
struct PieceInfo {
    int body = -1, shape = -1;
    int material = 0;
    int source = 0;                        // number of the original solid; the same for all its pieces
    Vec3 origin;                           // where the frame of this piece was in the original solid (axes are the same)
    int generation = 0;                    // 0: whole
    float damage = 0;                      // 0..1
    std::shared_ptr<const Hull> hull;      // relative to the frame of the shape
    std::vector<uint8_t> faces;            // FaceKind per face of the hull
};

struct BondInfo { int shapeA, shapeB; Vec3 point; float area, load; bool toWorld; };  // load: 1 = breaks

class Fracture {
public:
    FractureParams params;

    explicit Fracture(World& world);
    ~Fracture();
    Fracture(const Fracture& other, World& world);  // a snapshot that belongs to a copy of the world
    Fracture(const Fracture&) = delete;
    Fracture& operator=(const Fracture&) = delete;

    int addMaterial(const FractureMaterial& m);     // returns its number
    FractureMaterial& material(int i);              // built-in ones may be changed too
    int materialCount() const;

    // Makes a body breakable. Its spheres, boxes, capsules and hulls become pieces; pieces that touch
    // are glued; pieces that touch nobody are glued to the nearest one. False: no such body, or
    // nothing in it can break.
    bool makeBreakable(int body, const BreakableDef& def);
    bool makeBreakable(int body, int material) { BreakableDef d; d.material = material; return makeBreakable(body, d); }
    // One body made of many pieces. -1 if nothing is left after throwing out nonsense.
    int addStructure(const BodyDef& def, const std::vector<PieceDef>& pieces, const BreakableDef& how);
    // A wall of bricks in running bond in the plane x, y; its middle bottom is at the position of the body.
    int addBrickWall(const BodyDef& def, float width, float height, Vec3 brickHalf, const BreakableDef& how);
    BreakableDef brickWork() const { BreakableDef d; d.material = kFractureBrick; d.bond = kFractureMortar; return d; }
    void setMaterial(int shape, int material);
    bool isBreakable(int body) const;
    bool isStructure(int body) const;               // breakable and still glued to the world

    void step(float dt);                            // after world.step(dt)

    // Break something without a contact: bullets, tools, scripts. Done in the next step().
    void hit(int body, int shape, const DVec3& point, Vec3 direction, float energy);
    // Breaks and pushes. energy: J/m^2 that reach a surface at the centre; impulse: see World::explode.
    void blast(const DVec3& center, float radius, float energy, float impulse);
    // Cuts a piece now into about `pieces` cells around a point, whatever its strength. Returns the new bodies.
    std::vector<int> shatter(int body, const DVec3& point, Vec3 direction, int pieces);
    void breakBonds(int body, const DVec3& center, float radius);

    // Voxel shapes (static or kinematic). Removes the cells whose centre is in the ball; parts that
    // are no longer connected to the lowest layer (y = 0 of the grid) become bodies made of boxes. The
    // boxes keep the material byte of their cells.
    struct Carve { int removed = 0; std::vector<int> bodies; int byMaterial[256] = {}; };
    Carve carveVoxels(int shape, const DVec3& center, float radius, float density = 2000);

    const std::vector<CrackEvent>& cracks() const;
    const std::vector<SplitEvent>& splits() const;
    const std::vector<DustEvent>& dust() const;
    const std::vector<GoneEvent>& gone() const;
    const FractureStats& stats() const;

    bool piece(int shape, PieceInfo& out) const;
    bool mesh(int shape, PieceMesh& out) const;
    std::vector<BondInfo> bonds(int body) const;
    float load(int body);                           // solves now: the highest load of a bond, 1 = breaks
    float fade(int body) const;                     // 1: solid, falls to 0 before the piece disappears
    int debrisCount() const;

    uint64_t stateHash() const;                     // without the World
    size_t memoryBytes() const;
    void registerProperties(PropertyRegistry& reg, const std::string& prefix);

    struct Data;

private:
    std::unique_ptr<Data> d_;
};

}  // namespace d3::phys::dim3
