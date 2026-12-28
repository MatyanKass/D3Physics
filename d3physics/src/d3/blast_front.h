// The front of a blast in open air, shared by Environment::explode and HotGas (internal header).
#pragma once

#include <cmath>

#include "d3/physics/d3/math3.h"

namespace d3::phys::dim3 {

// Overpressure at distance R (m) from a charge, Pa; W3: cube root of the kilograms of TNT (Sadovsky).
inline float blastPressure(float W3, float R) { const float z = W3 / R; return 1e6f * z * (0.085f + z * (0.3f + 0.8f * z)); }

// The radius of the front after dt more seconds. It slows down fast near the charge: steps of a share of the
// radius. A tenth (what Environment does) runs about 2 % ahead; HotGas takes a fiftieth.
inline float advanceBlastFront(float radius, float W3, float dt, float ambientP, float sound, float share = 0.1f) {
    float left = dt;
    for (int k = 0; k < 200 && left > 0; ++k) {
        const float r = maxf(radius, 0.3f * W3 + 1e-3f), speed = sound * std::sqrt(1 + 0.857143f * blastPressure(W3, r) / ambientP), t = k < 199 ? minf(left, share * r / speed) : left;
        radius += speed * t;
        left = left - t > 1e-9f ? left - t : 0;
    }
    return radius;
}

}  // namespace d3::phys::dim3
