#include "d3/physics/d2/wind.h"

#include "world_impl.h"

namespace d3::phys::d2 {

void Wind::apply(World& world, float time) const {
    World::Data& w = world.data();
    for (const Shape& s : w.shapes) {
        if (s.body < 0) continue;
        const Body& b = w.bodies[size_t(s.body)];
        if (b.type != BodyType::Dynamic) continue;
        const Vec2 c = b.origin + rotate(b.q, s.localCenter), air = at(c, time);
        if (b.awake < 0 && dot(air, air) < 1.0f) continue;  // a sleeping body is woken only by wind strong enough to matter
        const Vec2 rel = air - (b.v + cross(b.w, c - b.c));
        const float speed = length(rel);
        if (speed < 1e-6f) continue;
        float width;
        if (s.count == 0) width = 2.0f * s.radius;
        else {  // how wide the polygon is across the flow
            const Vec2 across = perp(rel) * (1.0f / speed);
            float lo = 1e30f, hi = -1e30f;
            for (int i = 0; i < s.count; ++i) {
                const float d = dot(b.origin + rotate(b.q, s.localVerts[i]), across);
                lo = d < lo ? d : lo; hi = d > hi ? d : hi;
            }
            width = hi - lo;
        }
        world.applyForce(s.body, rel * (0.5f * airDensity * dragCoefficient * width * speed), c);
    }
}

void Wind::apply(Particles& p, float time, float dt) const {
    for (int i = 0; i < p.count(); ++i) {
        float m = p.mass(i);
        if (m <= 0) continue;
        Vec2 rel = at(p.position(i), time) - p.velocity(i);
        float speed = length(rel);
        if (speed < 1e-6f) continue;
        // implicit in the speed, so a very light particle cannot overshoot the wind
        float k = 0.5f * airDensity * dragCoefficient * 2.0f * p.radius(i) * speed * dt / m;
        p.setVelocity(i, p.velocity(i) + rel * (k / (1.0f + k)));
    }
}

}  // namespace d3::phys::d2
