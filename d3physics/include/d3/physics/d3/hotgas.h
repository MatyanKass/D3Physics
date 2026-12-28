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
// The ground where a blast lies. loose: 0 rock, asphalt .. 1 dry earth or sand; wet: 0 dry .. 1 soaked. A charge that is
// buried digs in earth, whatever lies on top. shade: colour of its dust, 0 grey stone .. 0.5 brown earth .. 1 sand.
struct HotSoil { float loose = 0.7f, wet = 0, shade = 0.5f; };

struct HotParams {
    bool findFires = true;             // the burning cells of the Environment become burners of their own; false: only those told by burner()
    int maxPuffs = 600, maxFlames = 8, maxBlasts = 4;
    float ambient = 293.15f, pressure = 101325.0f;
    Vec3 wind;                                   // m/s, where there is no grid
    Vec3 sun{0.48029f, 0.72043f, -0.50030f};     // towards the sun
    uint64_t seed = 1;
    float (*ground)(void* user, double x, double z) = nullptr;  // null: y = 0
    void* user = nullptr;
    float humidity = 0.5f;                       // relative, 0..1
    HotSoil (*soil)(void* user, double x, double z) = nullptr;  // null: HotSoil{}
    // How much of the way from `from` along `way` is free of walls, 0..1; null: all of it. Asked when a blast starts.
    float (*open)(void* user, const DVec3& from, Vec3 way) = nullptr;
};
// chargeKg: high explosive, TNT equivalent. fuelKg: petrol or gas that the charge throws about and lights. A charge
// without fuel has no burning ball: a flash, then the soot of its own products and the soil it digs out. depth: m of
// soil over the charge (0: it lies on the ground or above it).
struct HotBlast  { DVec3 position; float fuelKg = 2.0f, chargeKg = 0.5f, depth = 0; };
struct HotBurner { uint32_t key = 0; DVec3 position; float diameter = 0.7f, power = 0; int gas = 0; };  // m, W; 0 wood, 1 gas, 2 petrol

struct HotPuff {   // 20 floats
    float x, y, z, radius;              // m
    float vx, vy, vz, temperature;      // m/s, K
    float extinction, flame, sunLight, age;  // 1/m inside; 0..1; 0..1; s
    float seed, kind, fade, stretch;    // 0..1; 0 fireball, 1 smoke, 2 dust; 0..1; length over width, along the velocity
    float soil, mist, shade, petrol;    // shares of the extinction that are soil and water droplets, the rest is soot; HotSoil::shade; 1: the cloud of a blast with fuel or of a charge that lies open
};
struct HotFlame {  // 12 floats
    float x, y, z, diameter;            // base, m
    float power, height, puffHz, phase; // W; m (Heskestad); Hz; 0..1 (advances with time)
    float windX, windZ, seed, blue;     // m/s; 0..1; HotBurner::gas
};
struct HotLight { float x, y, z, radius, power, temperature, spare0, spare1; };      // 8 floats, power = radiated W
struct HotShock {  // 12 floats
    float x, y, z, radius, overpressure, age, thickness, density;   // Pa; density = rho2/rho1 - 1
    // The cloud that the drop of pressure behind the front makes in damp air: its shell, m, and how opaque it is, 0..1.
    float cloudInner, cloudOuter, cloud, flash;   // flash: 1 at the detonation, dies in some 10 ms
};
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
    // The air: K, relative humidity 0..1, Pa. With an Environment its temperature and pressure count, not these.
    void weather(float temperature, float humidity, float pressure = 101325.0f);
    int puffs(HotPuff* out, int max) const;  int flames(HotFlame* out, int max) const;
    int lights(HotLight* out, int max) const;    // at most 4, strongest first
    int shocks(HotShock* out, int max) const;
    HotTotals totals() const;  uint64_t stateHash() const;
private: struct Data; std::unique_ptr<Data> d_;
};

}  // namespace d3::phys::dim3
