// D3 Physics 2D: wind as a simple field - a steady flow plus slow gusts - and the air
// drag it puts on rigid bodies and on ropes and soft bodies.
//
// Drag is the textbook quadratic law: F = 1/2 * rho * Cd * A * |v| * v, with v the speed
// of the air relative to the body and A the width the body shows to the flow (per metre
// of depth). The same formula gives a falling body its terminal speed.
//
// Honest limits: this is not a simulated flow - bodies do not shelter each other, there
// are no eddies behind obstacles and no lift. The grid flow solver of the plan (section
// 4.12) is not made yet.
#pragma once

#include "d3/physics/d2/particles.h"
#include "d3/physics/d2/world.h"

namespace d3::phys::d2 {

struct Wind {
    Vec2 velocity{0, 0};          // m/s, the steady part
    float gust = 0.0f;            // m/s, amplitude of the gusts along the steady direction
    float gustLength = 8.0f;      // m, size of a gust
    float gustPeriod = 4.0f;      // s
    float airDensity = 1.2f;      // kg/m^3
    float dragCoefficient = 1.0f; // 1.0 is typical for blunt bodies, 0.47 for a sphere

    // Air velocity at a point and time.
    Vec2 at(Vec2 p, float time) const {
        if (gust == 0) return velocity;
        float s, c;
        det::sincos(6.28318530717958647692f * (time / gustPeriod - (p.x + 0.37f * p.y) / gustLength), s, c);
        Vec2 dir = normalize(velocity);
        if (dir.x == 0 && dir.y == 0) dir = {1, 0};
        return velocity + dir * (gust * s);
    }
    // Adds drag forces to every dynamic body; call before world.step().
    void apply(World& w, float time) const;
    // Changes particle velocities by the drag over dt; call before particles.step().
    void apply(Particles& p, float time, float dt) const;
};

}  // namespace d3::phys::d2
