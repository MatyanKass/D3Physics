#include "d3/physics/d2/wind.h"

namespace d3::phys::d2 {

void Wind::apply(World& w, float time) const {
    for (int s = 0; s < w.shapeCount(); ++s) {
        if (!w.shapeAlive(s)) continue;
        int body = w.shapeBody(s);
        if (w.bodyType(body) != BodyType::Dynamic || !w.isAwake(body)) {
            // a sleeping body is woken only by wind strong enough to matter
            if (w.bodyType(body) != BodyType::Dynamic) continue;
            Vec2 air = at(w.shapeCenter(s), time);
            if (dot(air, air) < 1.0f) continue;
        }
        Vec2 c = w.shapeCenter(s), rel = at(c, time) - w.pointVelocity(body, c);
        float speed = length(rel);
        if (speed < 1e-6f) continue;
        float width;
        if (w.shapeType(s) == ShapeType::Circle) width = 2.0f * w.shapeRadius(s);
        else {  // how wide the polygon is across the flow
            Vec2 across = perp(rel) * (1.0f / speed);
            float lo = 1e30f, hi = -1e30f;
            for (int i = 0; i < w.shapeVertexCount(s); ++i) {
                float d = dot(w.shapeVertex(s, i), across);
                lo = d < lo ? d : lo; hi = d > hi ? d : hi;
            }
            width = hi - lo;
        }
        w.applyForce(body, rel * (0.5f * airDensity * dragCoefficient * width * speed), c);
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
