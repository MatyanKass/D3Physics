// The parcels of a HotGas as density fields: up to a few boxes of cells, ready to be uploaded as 3D textures and marched.
//
// Each parcel is spread over the cells that it covers, its mass of soot, soil and droplets kept; the light of the sun and
// of the sky that gets to every cell is worked out on the same cells. No memory is taken after the constructor.
// Deterministic: the same parcels in the same order give the same bytes on every machine.
#pragma once

#include <cstdint>
#include <memory>

#include "d3/physics/d3/hotgas.h"

namespace d3::phys::dim3 {

struct HotBox {  // 24 floats
    float x, y, z, cell;               // corner of the box; edge of a cell, m
    float nx, ny, nz, shade;           // cells along the sides; HotSoil::shade of its dust
    float cx, cy, cz, size;            // middle of the cloud and how far it reaches (root mean square), m
    float vx, vy, vz, age;             // its mean velocity; age of what is in it (by extinction), s
    float driftX, driftY, driftZ, hot; // how far the gas has moved through its own middle, m; hottest parcel, K
    float soil, soot, mist, thick;     // shares of the extinction; its typical extinction, 1/m
};

class HotVolumes {
public:
    // First texture: extinction of soot, soil, droplets as sqrt(k / kDense); temperature as (T - 600 K) / 2000 K.
    // Second: sun and sky as 1 / (1 + optical depth on the way to them), flame 0..1, age as exp(-age / 2 s).
    static constexpr float kDense = 24.0f;   // 1/m

    explicit HotVolumes(int maxBoxes = 3, int maxCells = 48);   // cells along a side
    ~HotVolumes();
    HotVolumes(const HotVolumes&) = delete;
    HotVolumes& operator=(const HotVolumes&) = delete;
    // Once per step, dt s after the last call. sun: unit, towards it. Returns the number of boxes.
    int build(const HotPuff* puffs, int count, Vec3 sun, int cells, float dt);
    int count() const;
    const HotBox& box(int i) const;
    const uint8_t* matter(int i) const;     // 4 * nx * ny * nz bytes, x first, then y, then z
    const uint8_t* light(int i) const;
private: struct Data; std::unique_ptr<Data> d_;
};

}  // namespace d3::phys::dim3
