// D3Physics water tank: conservation, rest, hydrostatic tilt, robustness.
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <algorithm>

#include "d3/core/detmath.h"
#include "d3/physics/water.h"

using namespace d3;
using namespace d3::phys;

#include "check.h"

// Every part runs alone too: `d3p_test_water 7` (ctest does that, the parts then run side by side).
int main(int argc, char** argv) {
    auto on = [&](int part) { return argc < 2 || std::atoi(argv[1]) == part; };
    WaterTankDesc d;
    // 1. Rest stays at rest.
    if (on(1)) {
        WaterTank t; t.init(d);
        float v0 = t.volume();
        for (int i = 0; i < 300; ++i) t.step(1 / 60.0f, vec3(0, -9.81f, 0));
        CHECK(std::fabs(t.volume() - v0) < 1e-7f, "volume drift at rest");
        CHECK(t.kineticEnergy() < 1e-12f, "motion at rest: %g", t.kineticEnergy());
    }
    // 2. Constant tilt settles to the hydrostatic slope dh/dx = ax / g.
    if (on(2)) {
        WaterTank t; t.init(d);
        float v0 = t.volume();
        vec3 g(1.0f, -9.76f, 0.0f);
        for (int i = 0; i < 60 * 40; ++i) t.step(1 / 60.0f, g);
        const auto& h = t.depth();
        int j = d.nz / 2;
        float slope = (h[size_t(j) * d.nx + d.nx - 10] - h[size_t(j) * d.nx + 10]) / ((d.nx - 20) * d.sizeX / d.nx);
        CHECK(std::fabs(slope - 1.0f / 9.76f) < 0.01f, "hydrostatic slope %g, expected %g", slope, 1.0f / 9.76f);
        CHECK(std::fabs(t.volume() - v0) / v0 < 1e-4f, "volume changed by %g", (t.volume() - v0) / v0);
    }
    // 3. Violent shaking, free fall, slamming: finite, non-negative, volume kept.
    if (on(3)) {
        WaterTank t; t.init(d);
        float v0 = t.volume();
        Rng r(7);
        bool ok = true;
        for (int i = 0; i < 60 * 30; ++i) {
            float gx = r.range(-30, 30), gy = r.range(-45, 5), gz = r.range(-30, 30);
            float yaw = r.range(-10, 10);
            vec3 g(gx, gy, gz);
            if (i % 200 < 30) g = vec3(0, 0, 0);
            t.step(1 / 60.0f, g, yaw);
            if (i % 97 == 0) {
                float px = r.range(-0.1f, 0.1f), pz = r.range(-0.05f, 0.05f);
                t.poke(px, pz, 0.03f, 0.02f);
            }
        }
        for (float h : t.depth()) if (!(h >= 0.0f && h <= d.wallHeight + 1e-6f)) ok = false;
        CHECK(ok, "depth out of range after shaking");
        CHECK(std::isfinite(t.kineticEnergy()), "energy not finite");
        CHECK(std::fabs(t.volume() - v0) / v0 < 1e-3f, "volume changed by %g under shaking", (t.volume() - v0) / v0);
        // and it calms down again
        for (int i = 0; i < 60 * 30; ++i) t.step(1 / 60.0f, vec3(0, -9.81f, 0));
        CHECK(t.kineticEnergy() < 1e-7f, "does not settle: %g", t.kineticEnergy());
    }
    // 4. Sloshing period of the first mode: T = 2L / sqrt(g h) for shallow water.
    if (on(4)) {
        WaterTank t; t.init(d);
        for (int i = 0; i < 30; ++i) t.step(1 / 240.0f, vec3(0.8f, -9.81f, 0));
        float prev = 0; int crossings = 0; float tFirst = 0, tLast = 0;
        for (int i = 0; i < 240 * 6; ++i) {
            t.step(1 / 240.0f, vec3(0, -9.81f, 0));
            float e = t.depth()[size_t(d.nz / 2) * d.nx + 2] - d.restDepth;
            if (i > 0 && prev < 0 && e >= 0) { if (!crossings) tFirst = i / 240.0f; tLast = i / 240.0f; ++crossings; }
            prev = e;
        }
        float T = crossings > 1 ? (tLast - tFirst) / float(crossings - 1) : 0;
        float expect = 2 * d.sizeX / std::sqrt(9.81f * d.restDepth);
        CHECK(std::fabs(T - expect) / expect < 0.12f, "slosh period %g s, expected about %g s", T, expect);
    }
    // 5. A hard tilt dries half the bottom; back on the level the water must spread evenly again.
    if (on(5)) {
        WaterTank t; t.init(d);
        for (int i = 0; i < 60 * 4; ++i) t.step(1 / 60.0f, vec3(7.0f, -7.0f, 0));
        for (int i = 0; i < 60 * 40; ++i) t.step(1 / 60.0f, vec3(0, -9.81f, 0));
        float lo = 1, hi = 0;
        for (float h : t.depth()) { lo = std::fmin(lo, h); hi = std::fmax(hi, h); }
        CHECK(hi - lo < 0.002f, "water stays uneven on the level: %g..%g m", lo, hi);
    }
    // 6. Toss: gravity reversed for a moment throws the water up as droplets, all of it comes back.
    if (on(6)) {
        WaterTank t; t.init(d);
        float v0 = t.volume();
        size_t most = 0;
        for (int i = 0; i < 20; ++i) { t.step(1 / 60.0f, vec3(0, 12.0f, 0)); most = std::max(most, t.droplets().size()); }
        CHECK(most > 200, "only %zu droplets on a toss", most);
        CHECK(std::fabs(t.volume() - v0) / v0 < 1e-3f, "volume changed by %g with droplets in flight", (t.volume() - v0) / v0);
        for (int i = 0; i < 60 * 20; ++i) t.step(1 / 60.0f, vec3(0, -9.81f, 0));
        CHECK(t.droplets().empty(), "%zu droplets never landed", t.droplets().size());
        CHECK(std::fabs(t.volume() - v0) / v0 < 1e-3f, "volume changed by %g after landing", (t.volume() - v0) / v0);
    }
    // 7. Long run: 10 000 steps of gentle rocking, volume kept to float precision.
    if (on(7)) {
        WaterTank t; t.init(d);
        float v0 = t.volume();
        for (int i = 0; i < 10000; ++i) {
            float a = 1.5f * det::sin(float(i) * 0.05f);
            t.step(1 / 60.0f, vec3(a, -9.81f, 0.3f * det::cos(float(i) * 0.031f)));
        }
        CHECK(std::fabs(t.volume() - v0) / v0 < 1e-4f, "volume changed by %g over 10 000 steps", (t.volume() - v0) / v0);
        CHECK(t.timeLag() == 0.0f, "gentle rocking must not lag, lag = %g s", t.timeLag());
    }
    // 8. Lag is reported, not hidden: with a tiny sub-step cap violent input falls behind
    //    by exactly the time that was not simulated.
    if (on(8)) {
        WaterTankDesc dl = d;
        dl.maxSubsteps = 2;
        WaterTank t; t.init(dl);
        for (int i = 0; i < 60; ++i) t.step(1 / 60.0f, vec3(20.0f, -40.0f, 0));
        CHECK(t.timeLag() > 0.1f && t.timeLag() < 1.0f, "expected a visible lag, got %g s", t.timeLag());
        CHECK(t.lastSubsteps() == 2, "sub-steps %d, cap 2", t.lastSubsteps());
    }
    // 9. Grids that do not divide by four behave the same: volume, rest, mirror symmetry; and wrong
    //    input (broken numbers, zero sizes) changes nothing.
    if (on(9)) {
        for (int nx : {2, 5, 30, 63}) {
            WaterTankDesc o; o.nx = nx; o.nz = nx / 2 + 1;
            WaterTank t, m; t.init(o); m.init(o);
            t.params().joltGain = m.params().joltGain = 0;  // the only noise
            t.params().sprayRate = m.params().sprayRate = 0;
            const float v0 = t.volume();
            float apart = 0;
            for (int i = 0; i < 600; ++i) {
                const float a = 4 * det::sin(float(i) * 0.05f);
                t.step(1 / 60.0f, vec3(a, -9.81f, 0.5f * a), 0.4f);
                m.step(1 / 60.0f, vec3(-a, -9.81f, 0.5f * a), -0.4f);
                for (int j = 0; j < o.nz; ++j)
                    for (int k = 0; k < nx; ++k) apart = std::fmax(apart, std::fabs(t.depth()[size_t(j * nx + k)] - m.depth()[size_t(j * nx + nx - 1 - k)]));
            }
            CHECK(apart < 1e-3f, "grid %d: the mirrored tank differs by %g m", nx, apart);
            CHECK(std::fabs(t.volume() - v0) / v0 < 1e-5f, "grid %d: volume changed by %g", nx, (t.volume() - v0) / v0);
        }
        const float nan = std::nanf("");
        WaterTankDesc bad; bad.nx = 0; bad.nz = -3; bad.sizeX = nan; bad.restDepth = -1;
        WaterTank b; b.init(bad);
        b.step(1 / 60.0f, vec3(1, -9.81f, 0));
        b.step(1 / 60.0f, vec3(nan, -9.81f, 0), nan); b.step(nan, vec3(0, -9.81f, 0)); b.step(-1, vec3()); b.step(1 / 60.0f, vec3(0, INFINITY, 0));
        b.poke(nan, 0, 1, 1); b.poke(0, 0, 0, 1);
        CHECK(std::isfinite(b.volume()) && b.volume() > 0 && std::isfinite(b.kineticEnergy()), "broken input got in: volume %g", b.volume());
    }
    return finish("water");
}
