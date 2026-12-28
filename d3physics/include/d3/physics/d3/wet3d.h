// D3 Physics 3D: wet bodies, for pictures.
//
// A body that asks for it carries a small map of the water on it: the six faces of a box in its frame, 16 x 8 cells each,
// with a film and with drops. Water comes from dipping (the pond's surface over a cell, and what the bow throws a little
// higher), from drops that rest on the body, and from rain(). It runs down the faces by gravity less the body's own
// acceleration (to the outside in a turn) and is dragged by the air the body drives through (up the windscreen), film
// leaves drops behind, lower edges drip real drops, and it all evaporates.
//
// Bodies do not feel it. The water is counted: held() == taken + rained - dripped - gone, to the unit.
//
// Limits, honestly: a box, not the shape of the body; the flow is a transport on the map with speeds of the right order
// (a film of 0.1 mm creeps at centimetres a second), no Navier-Stokes; drying is far faster than the 10..30 minutes of a
// real car, so that it can be seen (WetParams::dryTime). Units: SI, amounts in units of 2^-30 m^3 (about a microlitre).
// Same input, same bits.
#pragma once

#include <cstdint>
#include <vector>

#include "d3/physics/d3/math3.h"

namespace d3::phys::dim3 {

class World;
class WaterSurface;

constexpr int kWetU = 16, kWetV = 8, kWetCells = 6 * kWetU * kWetV;   // faces +x -x +y -y +z -z
constexpr double kWetUnit = 1.0 / 1073741824.0;                        // m^3

struct WetDef {
    int body = -1;
    Vec3 centre;                // of the box in the body frame, m
    Vec3 half{1, 0.5f, 2};      // m
};

struct WetParams {
    float film = 0.00015f;      // m, the film a dipped place keeps
    float dryTime = 90.0f;      // s until that film and its drops are gone at rest
    float wind = 0.08f;         // dryTime is shorter by 1 + wind * speed (m/s)
    float splash = 0.012f;      // s^2/m: the pond reaches this times speed^2 higher on a moving body, at most 0.3 m
    float spray = 4.0f;         // 1/s: how often a place on top gets a splash when the body drives through water at 10 m/s
    float dripVolume = 6e-8f;   // m^3, of a drop that leaves a lower edge (4.9 mm across)
    int drips = 2;              // at most per body and step
};

struct WetBody {
    WetDef def;
    bool used = false;
    int32_t film[kWetCells] = {}, drops[kWetCells] = {};
    int32_t edge[64] = {};      // water waiting at lower edges to drip, by place along them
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

    int64_t held() const;                       // in the maps and at the edges
    struct Balance { int64_t taken = 0, rained = 0, dripped = 0, gone = 0; };
    const Balance& balance() const { return sum_; }
    uint64_t stateHash() const;

private:
    void flow(WetBody& b, float dt);
    void dry(WetBody& b, float dt);
    std::vector<WetBody> bodies_;
    Balance sum_;
    uint64_t steps_ = 0;
    int32_t delta_[2 * kWetCells] = {};
};

}  // namespace d3::phys::dim3
