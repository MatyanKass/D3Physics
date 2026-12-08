// One fixed, violent scenario used by the determinism test and the benchmark.
#pragma once

#include "d3/physics/water.h"

// Advances the tank by one step of the scenario; everything derives from the seeded rng.
inline void scenarioStep(d3::phys::WaterTank& t, d3::Rng& r, int i) {
    using d3::vec3;
    // One random draw per statement: argument evaluation order differs between compilers.
    float gx = r.range(-30, 30);
    float gy = r.range(-45, 5);
    float gz = r.range(-30, 30);
    float yaw = r.range(-10, 10);
    vec3 g(gx, gy, gz);
    if (i % 200 < 30) g = vec3(0, 0, 0);
    if (i % 400 >= 300) g = vec3(0, -9.81f, 0);
    t.step(1 / 60.0f, g, yaw);
    if (i % 97 == 0) {
        float px = r.range(-0.1f, 0.1f);
        float pz = r.range(-0.05f, 0.05f);
        t.poke(px, pz, 0.03f, 0.02f);
    }
}
