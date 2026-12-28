// D3 Physics 3D: wet bodies, for pictures.
//
// A body that asks for it carries a small map of the water on it: the six faces of a box in its frame, 16 x 8 cells each,
// with a film and with drops. Water comes from dipping (the pond's surface over a cell, and what the bow throws a little
// higher), from drops that rest on the body, and from rain(). Film runs down the faces by gravity less the body's own
// acceleration (to the outside in a turn) and is dragged by the air the body drives through (up the windscreen); it breaks
// up into drops. Small drops hold on by the line round them; larger ones than wetHeldRadius() run, one by one: they take up
// what lies in their way and leave a trail. Lower edges drip real drops, and it all evaporates.
//
// Bodies do not feel it. The water is counted: held() == taken + rained - dripped - gone, to the unit.
//
// Limits, honestly: a box, not the shape of the body; fit() lets every cell know the slope of the real surface, but its
// water still goes to the next cell of the box. At most kWetRunners drops of a body run at a time, the rest wait. It dries
// as fast as the air, wind and sun of WetParams have it, a tenth of an hour to an hour; dryTime makes it a fixed time. Units: SI, amounts in
// units of 2^-30 m^3 (about a microlitre). Same input, same bits.
#pragma once

#include <cstdint>
#include <vector>

#include "d3/physics/d3/math3.h"

namespace d3::phys::dim3 {

class World;
class WaterSurface;

constexpr int kWetU = 16, kWetV = 8, kWetCells = 6 * kWetU * kWetV;   // faces +x -x +y -y +z -z
constexpr double kWetUnit = 1.0 / 1073741824.0;                        // m^3
constexpr int kWetRunners = 160;
// Trails of the drops that run, for pictures: every face 96 cells across the way that water usually takes on it and 48 along
// it: +-x: across z, along y; +-y: across x, along z; +-z: across x, along y. Four bytes a cell, all 0 without a trail:
// where it comes in and where it goes out, across, (b / 85 - 1) cells from the cell's lower side ("in" is at the lower end
// of the cell); how wet, 255 a drop of 60 mm^3 just now, by the square root of the volume; and the head, if it is in this
// cell: 1..127 from the lower to the upper end while it goes that way, 128..254 the same while it goes back.
constexpr int kWetTrailA = 96, kWetTrailL = 48, kWetTrailBytes = 6 * kWetTrailA * kWetTrailL * 4;

struct WetDef {
    int body = -1;
    Vec3 centre;                // of the box in the body frame, m
    Vec3 half{1, 0.5f, 2};      // m
};

struct WetParams {
    float film = 0.00015f;      // m, the film a dipped place keeps
    float dryTime = 0;          // s until that film and its drops are gone at rest, shorter by 1 + wind * speed; 0: as the air below has it
    float wind = 0.08f;         // s/m
    float kelvin = 293.15f;     // of the air
    float humidity = 0.5f;      // of the air, 0..1
    float breeze = 2.5f;        // m/s, wind past a body at rest
    float sun = 500;            // W/m^2 that a face square to the sun takes up: 700 of sunshine on middling paint; 0: shade
    Vec3 sunFrom{0, 1, 0};      // unit vector to the sun
    float splash = 0.012f;      // s^2/m: the pond reaches this times speed^2 higher on a moving body, at most 0.3 m
    float spray = 4.0f;         // 1/s: how often a place on top gets a splash when the body drives through water at 10 m/s
    float dripVolume = 6e-8f;   // m^3, of a drop that leaves a lower edge (4.9 mm across)
    int drips = 4;              // at most per body and step
    float beading = 0.7f;       // 1/s, share of the film that breaks up into drops
    float hold = 0.45f;         // cosine of the receding less that of the advancing contact angle: about 60 and 87 degrees, waxed paint or glass
};

// m, radius of the largest drop that holds on where `pull` (m/s^2) pulls it along the surface: weight 1.28 rho R^3 a (a cap of
// 70 degrees) against 2 R sigma hold (C. G. L. Furmidge, 1962). 2.3 mm on a wall under gravity.
float wetHeldRadius(float pull, float hold);
// m/s of water that evaporates from a wet face, never below 0: L E = (D R + h (e_s - e)) / (D + g) (H. L. Penman, 1948) with
// h = 5.7 + 3.8 speed W/(m^2 K) for a plate in the wind (W. H. McAdams, 1954), e_s by Magnus, D its slope, g = 66 Pa/K.
// absorbed: W/m^2 of radiation the face takes up. 0.15 mm at 20 C, half humid, 2.5 m/s: 14 minutes in the sun, 70 in shade.
float wetEvaporation(float kelvin, float humidity, float speed, float absorbed);

// A drop that runs.
struct WetRunner {
    int face = -1;              // -1: free
    float a = 0, l = 0;         // cells of the trail map
    float from = 0;             // cells, where it came into this cell of the map, across
    int column = 0, row = 0;    // the cell
    float speed = 0;            // m/s
    int32_t units = 0;
    float still = 0;            // s
};

struct WetBody {
    WetDef def;
    bool used = false;
    int32_t film[kWetCells] = {}, drops[kWetCells] = {};
    int32_t edge[64] = {};      // water waiting at lower edges to drip, by place along them
    Vec3 spot[kWetCells];       // m, body frame: the surface at the middle of a cell
    Vec3 normal[kWetCells];     // of it
    WetRunner runners[kWetRunners];
    std::vector<uint8_t> trail; // kWetTrailBytes
    Vec3 pull{0, -9.81f, 0};    // m/s^2 in the body frame: gravity less the body's acceleration, smoothed
    Vec3 air;                   // m/s of the air past the body, body frame
    Vec3 last;                  // m/s, velocity of the last step
    bool moving = false;        // `last` holds
    bool wet = false;           // anything in the maps
};

class Wetness {
public:
    WetParams params;

    int add(const WetDef& def);                 // the index; at most 8
    // The box round the shapes of a body, and the surface behind every cell of a map by rays at the body. fit() takes some
    // 0.1 ms, and is for once: after add() or rebind(), which take the surface of the box.
    static WetDef around(const World& world, int body);
    void fit(int index, const World& world);
    void remove(int index);                     // its water counts as gone
    void rebind(int index, const WetDef& def);  // the same maps on another body (it was made anew, or is another car)
    int size() const { return int(bodies_.size()); }
    const WetBody& body(int index) const { return bodies_[size_t(index)]; }

    // After WaterSurface::step and World::step. water may be null: then nothing is dipped or picked up, drips are gone.
    void step(float dt, const World& world, WaterSurface* water);

    void rain(int index, float metres);         // this much water falls on the faces that look up
    // A drop of `units` of WetUnit hit the body at this place of its frame. For whoever owns the collisions.
    void land(int index, Vec3 local, int64_t units);

    // kWetCells values each, 0..255: film over 0.2 mm, drops over 0.1 mm of water.
    void copy(int index, uint8_t* film, uint8_t* drops) const;
    const uint8_t* trail(int index) const { return bodies_[size_t(index)].trail.data(); }   // kWetTrailBytes

    int64_t held() const;                       // in the maps, in drops that run and at the edges
    struct Balance { int64_t taken = 0, rained = 0, dripped = 0, gone = 0; };
    const Balance& balance() const { return sum_; }
    uint64_t stateHash() const;

private:
    void flow(WetBody& b, float dt);
    void run(WetBody& b, float dt);
    void dry(WetBody& b, float dt, Vec3 sun);
    std::vector<WetBody> bodies_;
    Balance sum_;
    uint64_t steps_ = 0;
    int32_t delta_[2 * kWetCells] = {};
};

}  // namespace d3::phys::dim3
