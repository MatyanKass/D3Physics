// How a fire of the demo goes over to a crate, as rules with numbers from the literature; feedFires() of demo.cpp uses them.
#pragma once

#include <algorithm>

namespace d3fire {

// Heat that a crate gets from a fire, W/m^2. x, y, z: from the fire to the crate, m; power, W; the wind, m/s.
// Radiation, 0.3 of the power over a sphere, and the flame itself (25 kW/m^2) where the wind lays it on the crate.
inline float heatOn(float x, float y, float z, float power, float windX, float windZ) {
    const float r2 = std::max(0.25f, x * x + y * y + z * z);
    const float along = x * windX + z * windZ, v2 = windX * windX + windZ * windZ;
    const bool laid = v2 > 9 && along > 0 && r2 < 2.2f && along * along > 0.6f * r2 * v2;
    return 0.3f * power / (12.566f * r2) + (laid ? 25000.0f : 0.0f);
}
constexpr float kLeastHeat = 12000;   // W/m^2; with less wood does not light, however long
// Wood lights when the integral of q^2 has reached pi/4 k rho c (Tig - T0)^2 (J. Quintiere, Fundamentals of Fire
// Phenomena, ch. 7); k rho c 0.2e6 dry, more with its water (damp 0..1); it lights 330 K above the air.
inline float doseToLight(float damp) { return 0.785f * 0.2e6f * (1 + 4 * damp) * 330 * 330; }
// The dose after dt s of q W/m^2; it cools down again when there is too little.
inline float doseAfter(float dose, float q, float dt) { return q > kLeastHeat ? dose + q * q * dt : std::max(0.0f, dose - 2e6f * dt); }

}  // namespace d3fire
