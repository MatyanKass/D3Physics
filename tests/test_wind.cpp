// Wind and air drag against the quadratic drag law.
#include <cmath>

#include "check.h"
#include "d3/physics/d2/wind.h"

using namespace d3;
using namespace d3::phys::d2;

static const float kDt = 1 / 60.0f;

int main() {
    // 1. Terminal speed of a falling light ball: m g = 1/2 rho Cd A v^2.
    {
        World w;
        Wind air;
        BodyDef bd; bd.position = {0, 1000};
        int b = w.createBody(bd);
        w.addCircle(b, {}, 0.1f, ShapeDef{.density = 30.0f});
        for (int i = 0; i < 1200; ++i) { air.apply(w, float(i) * kDt); w.step(kDt); }
        float want = std::sqrt(2.0f * w.mass(b) * 9.81f / (1.2f * 1.0f * 0.2f));
        CHECK(std::fabs(-w.linearVelocity(b).y - want) / want < 0.01f, "terminal speed %g m/s, formula %g", -w.linearVelocity(b).y, want);
    }
    // 2. A weightless ball in a steady wind ends up moving with the wind.
    {
        World w; w.params.gravity = {0, 0};
        Wind wind; wind.velocity = {6, 0};
        BodyDef bd;
        int b = w.createBody(bd);
        w.addCircle(b, {}, 0.1f, ShapeDef{.density = 5.0f});
        for (int i = 0; i < 1800; ++i) { wind.apply(w, float(i) * kDt); w.step(kDt); }
        CHECK(std::fabs(w.linearVelocity(b).x - 6.0f) < 0.1f, "ball in a 6 m/s wind moves at %g m/s", w.linearVelocity(b).x);
    }
    // 3. A box shows more width to the wind edge-on than a thin plate does: force ratio = width ratio.
    {
        auto pushed = [](float hx, float hy) {
            World w; w.params.gravity = {0, 0};
            Wind wind; wind.velocity = {10, 0};
            BodyDef bd;
            int b = w.createBody(bd);
            w.addBox(b, hx, hy);
            wind.apply(w, 0);
            w.step(kDt);
            return w.linearVelocity(b).x * w.mass(b) / kDt;  // the force
        };
        float tall = pushed(0.05f, 1.0f), flat = pushed(1.0f, 0.05f);
        float want = 0.5f * 1.2f * 1.0f * 2.0f * 100.0f;
        CHECK(std::fabs(tall - want) / want < 0.01f && std::fabs(tall / flat - 20.0f) < 0.3f, "drag on a tall plate %g N (formula %g), tall / flat = %g (20)", tall, want, tall / flat);
    }
    // 4. A hanging rope in a steady wind leans at the angle where drag balances weight:
    //    tan(angle) = drag per particle / weight per particle.
    {
        Particles s;
        s.params.damping = 0.5f;
        int first = s.makeRope({0, 0}, {0, -2}, 20, 0.2f);
        Wind wind; wind.velocity = {4, 0};
        for (int i = 0; i < 2400; ++i) { wind.apply(s, float(i) * kDt, kDt); s.step(kDt); }
        float m = s.mass(first + 10), drag = 0.5f * 1.2f * 1.0f * 2.0f * s.radius(first + 10) * 16.0f;
        float want = drag / (m * 9.81f);
        Vec2 a = s.position(first + 10), b = s.position(first + 15);
        float got = (b.x - a.x) / (a.y - b.y);
        CHECK(std::fabs(got - want) / want < 0.05f, "rope leans with tan = %g, drag / weight = %g", got, want);
    }
    // 5. Gusts: the wind speed swings around the steady value by the gust amplitude.
    {
        Wind wind; wind.velocity = {5, 0}; wind.gust = 2;
        float lo = 1e9f, hi = -1e9f;
        for (int i = 0; i < 400; ++i) { float v = wind.at({1.0f, 2.0f}, float(i) * 0.01f).x; lo = std::fmin(lo, v); hi = std::fmax(hi, v); }
        CHECK(std::fabs(lo - 3.0f) < 0.01f && std::fabs(hi - 7.0f) < 0.01f, "gusty wind between %g and %g m/s, expected 3..7", lo, hi);
    }
    return finish("wind");
}
