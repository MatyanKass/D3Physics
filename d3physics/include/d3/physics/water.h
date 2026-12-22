// D3Physics: water in an open rectangular container (tray, tank, pan).
//
// Model: the shallow-water (Saint-Venant) equations on a staggered grid, solved in the
// container's own frame. The container may be tilted, shaken, swung or thrown: all of
// that enters as one vector, the effective gravity felt inside the container
// (gravity minus the container's own acceleration, i.e. minus what an accelerometer
// fixed to it reads). Mass is conserved exactly (flux form with a positivity limiter),
// dry patches of the bottom are handled, waves reflect off the walls.
//
// On top of the long waves a second, cheap layer carries short ripples (the dispersive
// capillary-gravity waves the shallow-water equations cannot represent); it is excited
// by steep fronts and by jolts, and only changes what is displayed, never the volume.
//
// Units: metres, seconds, m/s^2. Container frame: +X and +Z along the bottom, +Y up
// (out of the open top). Cell (i, j) is at x = (i + 0.5) * dx - sizeX / 2, likewise z.
#pragma once

#include <cstdint>
#include <vector>

#include "d3/core/math.h"
#include "d3/core/registry.h"

namespace d3::phys {

// Every tunable of the model in one list: X(name, default, units, min, max, origin, description).
// The struct below and the registry entries are both generated from it, so a parameter
// cannot exist without being registered (tests/test_registry.cpp checks the count).
// Origin: Tuned = chosen by eye for a 36 x 17 cm tray, Measured = from a physical value.
#define D3_WATER_PARAMS(X) \
    X(frictionBase,        0.25f,   "1/s",   0.0,  20.0,  Tuned,    "Linear damping of the flow, always on") \
    X(frictionViscous,     6e-6f,   "m^2/s", 0.0,  1e-3,  Tuned,    "Viscous bottom friction: rate = this / depth^2, strong in thin films") \
    X(frictionTurbulent,   0.025f,  "1",     0.0,  1.0,   Tuned,    "Turbulent bottom drag: rate = this * |speed| / depth") \
    X(cfl,                 0.35f,   "1",     0.05, 0.45,  Exact,    "Courant number of the long-wave sub-step (stability bound 0.5)") \
    X(minGravity,          0.6f,    "m/s^2", 0.05, 9.81,  Tuned,    "Floor for the gravity pressing water onto the bottom (free fall would give 0)") \
    X(maxGravity,          45.0f,   "m/s^2", 9.81, 200.0, Tuned,    "Ceiling for the same; also the limit of what a hand can do to a tray") \
    X(rippleSpeed,         0.26f,   "m/s",   0.05, 1.0,   Measured, "Speed of the display ripples; capillary-gravity waves of 1-3 cm travel at 0.23-0.30 m/s") \
    X(rippleSource,        1.2f,    "1",     0.0,  10.0,  Tuned,    "How strongly steep fronts feed the ripple layer") \
    X(rippleRestore,       60.0f,   "1/s^2", 0.0,  1000.0, Tuned,   "Weak spring pulling ripples back to zero") \
    X(rippleDamping,       3.5f,    "1/s",   0.0,  100.0, Tuned,    "Decay rate of ripples") \
    X(rippleMaxHeight,     0.0008f, "m",     0.0,  0.01,  Tuned,    "Amplitude limit of ripples") \
    X(joltThreshold,       1.5f,    "m/s^2", 0.0,  100.0, Tuned,    "Change of gravity within one step above which the surface roughens") \
    X(joltGain,            1.2e-4f, "s",     0.0,  0.01,  Tuned,    "Ripple velocity kick per m/s^2 of jolt") \
    X(sprayRise,           0.32f,   "m/s",   0.01, 10.0,  Tuned,    "Surface rise speed (4x4 cell average) above which droplets are thrown") \
    X(sprayRate,           40.0f,   "1/m",   0.0,  1000.0, Tuned,   "Droplets per block per metre of excess rise") \
    X(sprayMinDepth,       0.006f,  "m",     0.0,  1.0,   Tuned,    "No spray from water shallower than this") \
    X(liftoffGravity,      0.8f,    "m/s^2", 0.0,  50.0,  Tuned,    "Upward effective gravity above which water leaves the bottom as blobs") \
    X(dropletDrag,         0.6f,    "1/s",   0.0,  20.0,  Tuned,    "Air drag on droplets") \
    X(wallBounce,          0.35f,   "1",     0.0,  1.0,   Tuned,    "Restitution of a droplet off the glass walls") \
    X(lidHeight,           2.4f,    "1",     1.0,  100.0, Tuned,    "Lid above the tray, in wall heights (the phone screen in tray mode)") \
    X(lidBounce,           0.25f,   "1",     0.0,  1.0,   Tuned,    "Restitution of a droplet off the lid") \
    X(dropletMaxLife,      12.0f,   "s",     0.1,  600.0, Tuned,    "A droplet older than this is returned to the water")

struct WaterTankParams {
#define D3_X(name, def, units, lo, hi, origin, desc) float name = def;
    D3_WATER_PARAMS(D3_X)
#undef D3_X
};

struct WaterTankDesc {
    float sizeX = 0.36f, sizeZ = 0.17f;  // inner size of the bottom, m
    int nx = 128, nz = 60;               // cells
    int maxSubsteps = 40;                // per step(); past it the water lags behind (see timeLag())
    float restDepth = 0.045f;            // m of water when level
    float wallHeight = 0.09f;            // m; the displayed surface never climbs above it
};

// A drop of water in flight (container frame).
struct Droplet {
    vec3 p, v;
    float r = 0.002f;   // m
    float life = 0;     // s since it left the surface
};

class WaterTank {
public:
    static constexpr size_t kMaxDroplets = 3000;
    const std::vector<Droplet>& droplets() const { return drops_; }
    void init(const WaterTankDesc& d);
    void reset();

    // Advances by dt (sub-stepped internally to stay stable).
    //   gravity: effective gravity in the container frame; at rest (0, -9.81, 0).
    //   yawRate: angular velocity of the container about its +Y axis, rad/s.
    void step(float dt, vec3 gravity, float yawRate = 0.0f);

    // Pushes water down in a disc (a finger tap, a dropped object); volume is kept.
    void poke(float x, float z, float radius, float depthChange);

    const WaterTankDesc& desc() const { return d_; }
    // Tunables; may be changed between steps. init() and reset() keep them.
    WaterTankParams& params() { return p_; }
    const WaterTankParams& params() const { return p_; }
    // Registers every parameter, the grid description and the read-outs under prefix
    // (e.g. "water/"). The tank must outlive the registry entries.
    void registerProperties(PropertyRegistry& reg, const std::string& prefix);
    // Displayed water depth above the bottom per cell, nx * nz, row-major in z
    // (index = j * nx + i). Long waves + ripples, clamped to [0, wallHeight].
    const std::vector<float>& depth() const { return shown_; }
    // Column-wise maximum / mean of the displayed depth along X (side-view profile).
    void profileX(std::vector<float>& maxOut, std::vector<float>& meanOut) const;

    float volume() const;         // m^3: height field + droplets in flight (ripples carry none)
    float kineticEnergy() const;  // J per kg/m^3 of density, for tests and tuning
    float maxSpeed() const { return maxSpeed_; }
    // Simulated time the water is behind the caller's clock, s. Grows only when a step
    // would need more than maxSubsteps (very violent input): the water then moves in slow
    // motion instead of blowing up, and this is where that becomes visible.
    float timeLag() const { return lag_; }
    int lastSubsteps() const { return lastSubsteps_; }
    // Hash of the complete state (fields, droplets, RNG): equal hashes = bit-identical tanks.
    uint64_t stateHash() const;

private:
    WaterTankDesc d_;
    WaterTankParams p_;
    float dx_ = 0, dz_ = 0;
    static constexpr int kPad = 4;       // floats in front of each row
    size_t stride_ = 0;                  // floats from row to row in all fields but shown_
    std::vector<float> h_, u_, w_;       // depth (cells), x-velocity (nx+1 faces), z-velocity (nz+1 faces)
    std::vector<float> su_, sw_, fu_, fw_;  // per face: acceleration but for the pressure, damping factor of a sub-step
    std::vector<float> r_, rv_, dh_;     // ripple height, its rate, last dh/dt
    std::vector<float> src_, nextR_, flux_, rowMin_;
    std::vector<float> shown_;
    vec3 prevG_{0, -9.81f, 0};
    float prevYaw_ = 0;
    bool first_ = true;
    float maxSpeed_ = 0;
    Rng rng_{20261127};
    float time_ = 0;
    float lag_ = 0;
    int lastSubsteps_ = 0;

    std::vector<Droplet> drops_;
    void spray(float dt, vec3 gravity);
    void emit(int i, int j, float volume, vec3 vel);
    float takeWater(int i, int j, float want);
    void friction(float dt);
    void advection(float ax, float az, float yawRate, float yawAccel);
    void waveStep(float dt, float g, bool last);
    void rippleSource();
    void rippleStep(float dt, float jolt);
    void publish();
    size_t at(int i, int j) const { return size_t(j) * stride_ + size_t(i + kPad); }
    float& H(int i, int j) { return h_[at(i, j)]; }
    float& U(int i, int j) { return u_[at(i, j)]; }
    float& W(int i, int j) { return w_[at(i, j)]; }
};

}  // namespace d3::phys
