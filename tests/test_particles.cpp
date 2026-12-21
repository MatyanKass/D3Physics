// Ropes, cloth and soft bodies (XPBD) against statics and simple dynamics.
#include <cinttypes>
#include <cmath>

#include "check.h"
#include "d3/core/hash.h"
#include "d3/physics/d2/particles.h"

using namespace d3;
using namespace d3::phys::d2;

static const float kDt = 1 / 60.0f;

int main() {
    // 1. Hooke's law: a 2 kg weight on a spring of 500 N/m stretches it by m g / k, and
    //    oscillates with T = 2 pi sqrt(m / k).
    {
        Particles s;
        int top = s.addParticle({0, 0}, 0), bob = s.addParticle({0, -1}, 2.0f);
        s.addDistance(top, bob, 1.0f, 1.0f / 500.0f);
        float prevV = 0, tFirst = -1, tLast = -1;
        int peaks = 0;
        for (int i = 0; i < 600; ++i) {
            s.step(kDt);
            float v = s.velocity(bob).y;
            if (prevV < 0 && v >= 0) {  // lowest point, once per period
                float t = (float(i) + prevV / (prevV - v)) * kDt;
                if (tFirst < 0) tFirst = t;
                tLast = t; ++peaks;
            }
            prevV = v;
        }
        float T = (tLast - tFirst) / float(peaks - 1), wantT = 2 * 3.14159265f * std::sqrt(2.0f / 500.0f);
        CHECK(std::fabs(T - wantT) / wantT < 0.01f, "spring period %g s, expected %g", T, wantT);
        s.params.damping = 5.0f;
        for (int i = 0; i < 1200; ++i) s.step(kDt);
        float stretch = -s.position(bob).y - 1.0f, want = 2.0f * 9.81f / 500.0f;
        CHECK(std::fabs(stretch - want) / want < 0.01f, "spring stretch %g m, m g / k = %g", stretch, want);
    }
    // 2. Pendulum on an inextensible link: length kept, energy kept, period 2 pi sqrt(L / g).
    {
        Particles s;
        int top = s.addParticle({0, 0}, 0), bob = s.addParticle({0.3f, -std::sqrt(4.0f - 0.09f)}, 1.0f);
        s.addDistance(top, bob);
        float e0 = s.kineticEnergy() + s.potentialEnergy(), worstLen = 0, prev = s.position(bob).x, tFirst = -1, tLast = -1;
        int crossings = 0;
        for (int i = 0; i < 1200; ++i) {
            s.step(kDt);
            worstLen = std::fmax(worstLen, std::fabs(length(s.position(bob)) - 2.0f));
            float x = s.position(bob).x;
            if (prev > 0 && x <= 0) { float t = (float(i) + prev / (prev - x)) * kDt; if (tFirst < 0) tFirst = t; tLast = t; ++crossings; }
            prev = x;
        }
        float e1 = s.kineticEnergy() + s.potentialEnergy(), swing = 9.81f * (2.0f - std::sqrt(4.0f - 0.09f));
        float T = (tLast - tFirst) / float(crossings - 1), wantT = 2 * 3.14159265f * std::sqrt(2.0f / 9.81f) * (1.0f + 0.15f * 0.15f / 16.0f * 4.0f);
        CHECK(worstLen < 1e-3f, "pendulum link stretched by %g m", worstLen);
        CHECK(e1 <= e0 + 1e-4f && e0 - e1 < 0.2f * swing, "pendulum energy changed by %g J of %g J of swing in 20 s", e1 - e0, swing);
        CHECK(std::fabs(T - wantT) / wantT < 0.01f, "pendulum period %g s, expected %g", T, wantT);
    }
    // 3. A rope hung between two nails takes the shape of a catenary: the sag at the
    //    middle matches the formula.
    {
        Particles s;
        const float span = 4.0f, L = 5.0f;
        const int seg = 50;
        int first = s.makeRope({0, 0}, {span, 0}, seg, 1.0f, 0.0f, true);
        for (int i = 0; i < seg; ++i) {  // lay it out slack: rest length L / seg
            (void)i;
        }
        Particles r;
        for (int i = 0; i <= seg; ++i) r.addParticle({span * float(i) / float(seg), 0}, (i == 0 || i == seg) ? 0.0f : 1.0f / float(seg));
        for (int i = 0; i < seg; ++i) r.addDistance(i, i + 1, L / float(seg));
        r.params.damping = 2.0f;
        for (int i = 0; i < 2400; ++i) r.step(kDt);
        // catenary: L = 2 a sinh(span / 2a), sag = a (cosh(span / 2a) - 1)
        double lo = 0.1, hi = 100;
        for (int it = 0; it < 200; ++it) { double a = 0.5 * (lo + hi); if (2 * a * std::sinh(span / (2 * a)) > L) lo = a; else hi = a; }
        double a = 0.5 * (lo + hi), sag = a * (std::cosh(span / (2 * a)) - 1);
        CHECK(std::fabs(-r.position(seg / 2).y - float(sag)) / float(sag) < 0.02f, "catenary sag %g m, formula %g", -r.position(seg / 2).y, sag);
        float total = 0;
        for (int i = 0; i < seg; ++i) total += length(r.position(i + 1) - r.position(i));
        CHECK(std::fabs(total - L) / L < 0.01f, "rope length %g m, made %g", total, L);
        (void)first;
    }
    // 4. A 20 kg body on a rope of 0.2 kg (tether): it hangs at rope length, the rope
    //    stays whole, and it swings like a pendulum.
    {
        World w;
        Particles s;
        BodyDef ceil; ceil.type = BodyType::Static;
        int anchor = w.createBody(ceil);
        BodyDef bd; bd.position = {0, -2.25f};
        int body = w.createBody(bd);
        w.addBox(body, 0.25f, 0.25f, ShapeDef{.density = 80});  // 20 kg
        int first = s.tether(w, anchor, {0, 0}, body, {0, -2.0f}, 20, 0.2f);
        s.params.damping = 1.0f;
        for (int i = 0; i < 600; ++i) { w.step(kDt); s.step(kDt, &w); }
        CHECK(std::fabs(w.position(body).y + 2.25f) < 0.01f && length(w.linearVelocity(body)) < 0.05f, "hanging body at y = %g (expected -2.25), speed %g", w.position(body).y, length(w.linearVelocity(body)));
        float ropeLen = 0;
        for (int i = 0; i < 20; ++i) ropeLen += length(s.position(first + i + 1) - s.position(first + i));
        CHECK(std::fabs(ropeLen - 2.0f) < 0.02f, "the visible rope is %g m long, made 2", ropeLen);
        CHECK(length(s.position(first + 20) - w.worldPoint(body, {0, 0.25f})) < 1e-4f, "the rope end left the body");
        s.params.damping = 0;
        w.applyImpulse(body, {20.0f * 0.5f, 0}, w.centerOfMass(body));
        float prev = w.position(body).x, tFirst = -1, tLast = -1;
        int crossings = 0;
        for (int i = 0; i < 900; ++i) {
            w.step(kDt); s.step(kDt, &w);
            float x = w.position(body).x;
            if (prev > 0 && x <= 0) { float t = (float(i) + prev / (prev - x)) * kDt; if (tFirst < 0) tFirst = t; tLast = t; ++crossings; }
            prev = x;
        }
        float T = crossings > 1 ? (tLast - tFirst) / float(crossings - 1) : 0, wantT = 2 * 3.14159265f * std::sqrt(2.25f / 9.81f);
        CHECK(std::fabs(T - wantT) / wantT < 0.05f, "body on a rope swings with %g s, a 2.25 m pendulum has %g", T, wantT);
    }
    // 5. A block of jelly dropped on the ground: it keeps its shape and comes to rest.
    {
        World w;
        BodyDef gd; gd.type = BodyType::Static; gd.position = {0, -0.5f};
        w.addBox(w.createBody(gd), 20, 0.5f);
        Particles s;
        s.params.damping = 1.0f;
        s.params.substeps = 20;
        s.makeSheet({-0.4f, 1.8f}, 0.8f, 0.8f, 9, 9, 5.0f, 1e-5f);
        for (int i = 0; i < 600; ++i) s.step(kDt, &w);
        float lo = 1e9f, hi = -1e9f, left = 1e9f, right = -1e9f;
        for (int i = 0; i < s.count(); ++i) {
            lo = std::fmin(lo, s.position(i).y); hi = std::fmax(hi, s.position(i).y);
            left = std::fmin(left, s.position(i).x); right = std::fmax(right, s.position(i).x);
        }
        CHECK(lo > -0.001f && lo < 0.05f, "jelly: lowest particle at %g m", lo);
        CHECK(hi - lo > 0.7f && hi - lo < 0.85f && right - left > 0.75f && right - left < 0.95f, "jelly: %g m tall, %g m wide (made 0.8 x 0.8)", hi - lo, right - left);
        CHECK(s.kineticEnergy() < 0.05f, "jelly still moves: %g J", s.kineticEnergy());
    }
    // 5b. A rope dropped across a box drapes over it: nothing inside, nothing torn, ends hang down.
    {
        World w;
        BodyDef gd; gd.type = BodyType::Static; gd.position = {0, -0.5f};
        w.addBox(w.createBody(gd), 20, 0.5f);
        BodyDef bd; bd.type = BodyType::Static; bd.position = {0, 0.5f};
        w.addBox(w.createBody(bd), 0.5f, 0.5f);
        Particles s;
        s.params.damping = 1.0f;
        s.params.substeps = 20;
        int first = s.makeRope({-1.2f, 1.5f}, {1.2f, 1.5f}, 48, 0.3f, 0.0f, false);
        for (int i = 0; i < 900; ++i) s.step(kDt, &w);
        int inside = 0;
        float worst = 0, top = -1e9f, endL = s.position(first).y, endR = s.position(first + 48).y;
        for (int i = 0; i < s.count(); ++i) { inside += w.overlapPoint(s.position(i)) >= 0; top = std::fmax(top, s.position(i).y); }
        for (int k = 0; k < s.distanceCount(); ++k) {
            int a, b;
            s.distanceEnds(k, a, b);
            worst = std::fmax(worst, length(s.position(b) - s.position(a)) / s.distanceRest(k) - 1.0f);
        }
        CHECK(inside == 0, "draped rope: %d particles inside the box or the ground", inside);
        CHECK(worst < 0.05f, "draped rope: a link is %g %% longer", 100.0f * worst);
        CHECK(top > 1.0f && top < 1.06f && endL < 0.5f && endR < 0.5f, "draped rope: top at %g m, ends at %g and %g m (box top is at 1 m)", top, endL, endR);
    }
    // 6. A soft ball keeps its area, comes to rest on the ground, and weighs on a scale.
    {
        World w;
        BodyDef gd; gd.type = BodyType::Static; gd.position = {0, -0.5f};
        w.addBox(w.createBody(gd), 20, 0.5f);
        Particles s;
        s.params.damping = 0.5f;
        s.makeBall({0, 1.5f}, 0.5f, 24, 3.0f);
        float a0 = s.loopArea(0), worst = 0;
        for (int i = 0; i < 600; ++i) { s.step(kDt, &w); worst = std::fmax(worst, std::fabs(s.loopArea(0) - a0) / a0); }
        CHECK(worst < 0.02f, "soft ball area changed by up to %g %%", 100.0f * worst);
        float lowest = 1e9f, highest = -1e9f;
        for (int i = 0; i < s.count(); ++i) { lowest = std::fmin(lowest, s.position(i).y); highest = std::fmax(highest, s.position(i).y); }
        CHECK(lowest > -0.001f && lowest < 0.05f && highest > 0.8f && highest < 1.05f, "soft ball rests between y = %g and %g", lowest, highest);
        CHECK(s.kineticEnergy() < 0.1f, "soft ball still moves: %g J", s.kineticEnergy());
    }
    // 7. Determinism.
    {
        auto run = [] {
            World w;
            BodyDef gd; gd.type = BodyType::Static; gd.position = {0, -0.5f};
            w.addBox(w.createBody(gd), 20, 0.5f);
            BodyDef bd; bd.position = {0.5f, 0.3f};
            int box = w.createBody(bd);
            w.addBox(box, 0.3f, 0.3f);
            Particles s;
            s.makeSheet({-1, 2}, 2.0f, 1.0f, 15, 8, 0.4f);
            s.makeBall({2, 1.5f}, 0.4f, 16, 1.0f);
            int rope = s.makeRope({-3, 3}, {-3, 1}, 12, 0.3f);
            (void)rope;
            for (int i = 0; i < 400; ++i) { w.step(kDt); s.step(kDt, &w); }
            StateHash h; h.u64(w.stateHash()); h.u64(s.stateHash());
            return h.value();
        };
        uint64_t a = run(), b = run();
        std::printf("particles hash: 0x%016" PRIx64 "\n", a);
        CHECK(a == b, "two runs differ");
        const uint64_t golden = 0x3d006015640b4e0dULL;
        CHECK(a == golden, "hash differs from golden");
    }
    return finish("particles");
}
