// The air and the cars: one source of air, wind, side force, slipstream. Against formulas and the
// measured data named at each check; checks of our own tables and fits are called that.
#include <cinttypes>
#include <cmath>
#include <vector>

#include "check.h"
#include "d3/physics/d3/environment.h"
#include "d3/physics/d3/vehicle.h"

using namespace d3;
using namespace d3::phys::dim3;

namespace {
constexpr float kDt = 1.0f / 60.0f;

World flat() { World w; w.params.groundPlane = true; return w; }

// Full throttle on an endless flat road; with `air` the still air of an Environment is stepped too.
float topSpeed(bool air) {
    World w = flat();
    Environment env;
    Vehicle c(w, vehiclePreset(VehiclePreset::Arcade), {0, 0, 0});
    c.input.throttle = 1;
    for (int i = 0; i < 2400; ++i) { c.update(w, kDt); if (air) env.step(kDt, &w); w.step(kDt); }
    return c.state().speed;
}

// Gas, brake and steering on flat ground without an Environment: what old scenes must keep.
void scripted(uint64_t& state, DVec3& at) {
    World w = flat();
    Vehicle c(w, vehiclePreset(VehiclePreset::Arcade), {0, 0.05f, 0});
    for (int i = 0; i < 900; ++i) {
        c.input.throttle = i < 500 ? 1.0f : 0.3f;
        c.input.brake = i > 700 && i < 760 ? 0.8f : 0.0f;
        c.input.steer = i > 300 && i < 420 ? 0.5f : (i > 600 ? -0.3f : 0.0f);
        c.update(w, kDt);
        w.step(kDt);
    }
    state = c.stateHash();
    at = w.position(c.body());
}

constexpr float kPiF = 3.14159265f;

// The speed a coasting car loses in 1 s; with `warm` it drives through cells of the air grid, which it stirs.
float lost(float speed, bool warm) {
    World w = flat();
    EnvParams ep;
    Environment env(ep);
    VehicleDef d = vehiclePreset(VehiclePreset::Arcade);
    d.gearbox.automatic = false;
    Vehicle c(w, d, {0, 0, 0}, {}, {0, 0, speed});
    for (int i = 0; i < 60; ++i) {
        if (warm && i % 6 == 0) for (float z = -2; z < speed + 4; z += 2) env.addHeat({0, 1, z}, 1.5f, 200);
        c.input.gear = 0;
        c.update(w, kDt);
        env.step(kDt, &w);
        w.step(kDt);
    }
    if (warm) CHECK(env.at(moved(w.position(c.body()), {0, 1, 0})).temperature > 293.2f, "the car left the warm cells");
    return speed - w.linearVelocity(c.body()).z;
}

// The force of the air alone: cars in a world without gravity and ground, so no tyre takes part.
// The first one is the car asked about; `ahead` > 0 puts a second one that many metres before it.
Vec3 airForce(const AeroDef& aero, Vec3 velocity, Vec3 wind, float ahead = 0, float* share = nullptr, Vec3* torque = nullptr) {
    World w;
    w.params.gravity = {};
    EnvParams ep;
    ep.wind = wind; ep.windProfile = 0; ep.shelterLength = 0;
    Environment env(ep);
    VehicleDef d = vehiclePreset(VehiclePreset::Arcade);
    d.aero = aero;
    std::vector<Vehicle> cars;
    cars.emplace_back(w, d, DVec3{0, 50, 0}, Quat{}, velocity);
    if (ahead > 0) cars.emplace_back(w, d, DVec3{0, 50, double(ahead)}, Quat{}, velocity);
    for (Vehicle& c : cars) c.update(w, kDt);
    env.step(kDt, &w);
    w.step(kDt);
    // the body moved and turned by the wind a little in that step: put it back
    w.setTransform(cars[0].body(), {0, 50, 0}, {});
    w.setLinearVelocity(cars[0].body(), velocity);
    w.setAngularVelocity(cars[0].body(), {});
    cars[0].update(w, kDt);
    if (share) *share = 0;
    if (torque) *torque = cars[0].state().torque;
    return cars[0].state().force;
}

// The slipstream of the library (env_world.cpp): share of the leader's speed left in the air x m behind it, on its axis.
float wakeShare(float dragArea, float x) {
    const float s = std::sqrt(dragArea / (3.6f * kPiF)) + 0.2f * std::cbrt(dragArea * x);
    return dragArea / (4 * kPiF * s * s);
}
}  // namespace

int main() {
    // T1. Still air is one air: an Environment without wind must not add a second drag.
    {
        const float alone = topSpeed(false), inAir = topSpeed(true);
        std::printf("top speed: %.3f m/s without Environment, %.3f in its still air\n", double(alone), double(inAir));
        CHECK(std::fabs(inAir - alone) < 0.05f, "top speed %g m/s in still air, %g without it", inAir, alone);
    }
    // T0. A drive without an Environment keeps its bits (recorded before the air was changed).
    {
        uint64_t h = 0;
        DVec3 p;
        scripted(h, p);
        CHECK(h == 0x1201b34ad124b967ull, "state %016" PRIx64, h);
        CHECK(p.x == -117.83220672607422 && p.y == -0.0086543112993240356 && p.z == 504.53292846679688, "at %.17g %.17g %.17g", p.x, p.y, p.z);
    }
    // T1b. Also inside cells of the air grid, which the car stirs itself.
    for (float v : {10.0f, 40.0f}) {
        const float a = lost(v, false), b = lost(v, true);
        CHECK(std::fabs(b - a) < 0.01f * a, "at %g m/s: %g m/s lost in warm cells, %g in none", v, b, a);
    }
    // T2. Behind another car the air comes along: less drag than alone.
    {
        const AeroDef aero = vehiclePreset(VehiclePreset::Arcade).aero;
        const float alone = airForce(aero, {0, 0, 40}, {}).z, behind = airForce(aero, {0, 0, 40}, {}, 10).z;
        const float most = 1 - wakeShare(aero.drag, 10);  // (1 - share)^2 of the drag at least stays
        CHECK(std::fabs(alone / (-0.6f * aero.drag * 1600) - 1) < 1e-3f, "alone: %g N", alone);
        CHECK(behind < 0 && behind / alone < most && behind / alone > most * most * most - 0.01f, "behind / alone = %g", behind / alone);
    }
    // T3. A side wind of 15 m/s on a car that stands: 1/2 rho Cd A v^2, once.
    {
        const float f = airForce(vehiclePreset(VehiclePreset::Arcade).aero, {}, {15, 0, 0}).x;
        CHECK(std::fabs(f / (0.5f * 1.2f * 0.65f * 225) - 1) < 1e-3f, "%g N", f);
    }
    return finish("aero3d");
}
