// The first program with D3 Physics in 3D: a car drives through a brick wall next to a pond and a cloth, then a
// charge goes off. Prints what happens; draws nothing. docs/3d.md walks through it.
#include "d3/physics/d3/simulation.h"
#include "d3/physics/d3/vehicle.h"
#include <cstdio>
using namespace d3;
using namespace d3::phys::dim3;

int main() {
    SimulationDef def;
    def.threads = 2;                         // the result does not depend on it
    Simulation sim(def);
    sim.world.params.groundPlane = true;     // an endless floor at y = 0; metres, kilograms, seconds, y is up

    // A wall that breaks where it is hit.
    BodyDef place; place.type = BodyType::Static; place.position = {0, 0, 20};
    sim.fracture().addBrickWall(place, 4, 1.5f, {0.12f, 0.06f, 0.06f}, sim.fracture().brickWork());

    // A pond of 8 x 8 m, one metre deep, and a crate that falls into it.
    WaterDesc pond; pond.origin = {-14, 0, 0}; pond.nx = pond.nz = 32; pond.cell = 0.25f;
    WaterSurface& water = sim.water(pond);
    water.setGround([](double, double) { return 0.0; });
    water.fill(1.0);
    BodyDef crate; crate.position = {-14, 3, 0}; crate.density = 500;
    const int crateId = sim.world.addBox(crate, {0.3f, 0.3f, 0.3f});

    // A cloth hung by two corners.
    const int cloth = sim.soft().addCloth({}, {6, 2.5, 0}, {}, 17, 17, 1, 1);
    sim.soft().pin(cloth, 0);
    sim.soft().pin(cloth, 16);

    // A car. It is driven before every step.
    Vehicle car(sim.world, vehiclePreset(VehiclePreset::Realistic), {0, 0.05, 0});
    car.input.throttle = 1;
    sim.beforeStep = [&](Simulation& s, float dt) { car.update(s.world, dt); };

    int cracks = 0;
    for (int i = 0; i < 60 * 8; ++i) {
        if (i == 60 * 6) sim.explode({0, 0.5, 20}, 1e6);   // a quarter of a kilogram of TNT
        sim.step(1.0f / 60);
        cracks += int(sim.fracture().cracks().size());
        if (i % 60 == 59)
            std::printf("%d s: car %5.1f km/h, crate at %5.2f m, %4d bodies, %3d cracks, step %.2f ms, %.1f MB\n", (i + 1) / 60,
                        double(car.state().speed) * 3.6, double(sim.world.position(crateId).y), sim.world.bodyCount(), cracks,
                        double(sim.stats().msTotal), double(sim.memoryBytes()) / 1048576);
    }
    std::printf("state %016llx: the same on every machine\n", static_cast<unsigned long long>(sim.stateHash()));
    return 0;
}
