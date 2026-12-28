// D3 Physics 3D: hot gas in the open: fireballs, flames, smoke, and the front of a blast, as moving parcels.
//
// One way: it reads the wind and the burning cells of an Environment, and writes nothing back into it or into a World.
// Deterministic: the same calls give the same bits on every machine. No memory is taken after the constructor.
// Limits of the model: parcels do not feel walls or bodies, only the ground; no detonation chemistry.
#pragma once

#include <cstdint>
#include <memory>

#include "d3/physics/d3/environment.h"

namespace d3::phys::dim3 {

// Every record is floats only, without padding. World coordinates, m, s, K, W.
struct HotParams {
    int maxPuffs = 600, maxFlames = 8, maxBlasts = 4;
    float ambient = 293.15f, pressure = 101325.0f;
    Vec3 wind;                                   // m/s, where there is no grid
    Vec3 sun{0.48029f, 0.72043f, -0.50030f};     // towards the sun
    uint64_t seed = 1;
    float (*ground)(void* user, double x, double z) = nullptr;  // null: y = 0
    void* user = nullptr;
};
struct HotBlast  { DVec3 position; float fuelKg = 2.0f, chargeKg = 0.5f; };  // chargeKg: TNT equivalent of the front
struct HotBurner { uint32_t key = 0; DVec3 position; float diameter = 0.7f, power = 0; int gas = 0; };  // m, W

struct HotPuff {   // 16 floats
    float x, y, z, radius;              // m
    float vx, vy, vz, temperature;      // m/s, K
    float extinction, flame, sunLight, age;  // 1/m inside; 0..1; 0..1; s
    float seed, kind, fade, spare;      // 0..1; 0 fireball, 1 smoke, 2 dust; 0..1; 0
};
struct HotFlame {  // 12 floats
    float x, y, z, diameter;            // base, m
    float power, height, puffHz, phase; // W; m (Heskestad); Hz; 0..1 (advances with time)
    float windX, windZ, seed, blue;     // m/s; 0..1; 1 for a gas burner
};
struct HotLight { float x, y, z, radius, power, temperature, spare0, spare1; };      // 8 floats, power = radiated W
struct HotShock { float x, y, z, radius, overpressure, age, thickness, density; };   // 8 floats; Pa; density = rho2/rho1 - 1
struct HotTotals { double fuelEnergy = 0, heat = 0, radiated = 0, droppedEnergy = 0, massIn = 0, mass = 0, droppedMass = 0; };   // J, kg, since the start

class HotGas {
public:
    explicit HotGas(const HotParams& p = {});   // all memory is taken here
    ~HotGas();
    HotGas(const HotGas&) = delete;
    HotGas& operator=(const HotGas&) = delete;
    void burner(const HotBurner& b);            // add or update by key; power 0 removes
    void blast(const HotBlast& b);
    void step(float dt, const Environment* air = nullptr);  // fixed dt; with air it finds burners itself (keys >= 1<<31)
    void setBudget(int puffs);                  // <= maxPuffs
    int puffs(HotPuff* out, int max) const;  int flames(HotFlame* out, int max) const;
    int lights(HotLight* out, int max) const;    // at most 4, strongest first
    int shocks(HotShock* out, int max) const;
    HotTotals totals() const;  uint64_t stateHash() const;
private: struct Data; std::unique_ptr<Data> d_;
};

}  // namespace d3::phys::dim3
