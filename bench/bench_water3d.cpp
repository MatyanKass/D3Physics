// Water surface: ms per step(1/60 s) of a 256 x 256 grid with every tile awake, with bodies, and asleep.
// Best and median of 300 steps: on a shared machine the best one is what the code costs.
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <vector>

#include "d3/core/jobs.h"
#include "d3/physics/d3/water3d.h"
#include "d3/physics/d3/world.h"

using namespace d3;
using namespace d3::phys::dim3;
using Clock = std::chrono::steady_clock;

struct Times { double best, median; };
template <class F> static Times measure(int n, F&& f) {
    std::vector<double> ms;
    for (int i = 0; i < n; ++i) {
        const auto t0 = Clock::now();
        f();
        ms.push_back(std::chrono::duration<double, std::milli>(Clock::now() - t0).count());
    }
    std::sort(ms.begin(), ms.end());
    return {ms[0], ms[ms.size() / 2]};
}

int main() {
    const float dt = 1 / 60.0f;
    WaterDesc d; d.nx = d.nz = 256; d.cell = 0.5f;
    auto stir = [](WaterSurface& s) { for (int k = 0; k < 64; ++k) s.addWater((k % 8 - 3.5) * 16, (k / 8 - 3.5) * 16, 4); };
    auto ground = [](double x, double z) { return -6 + 2 * std::sin(x * 0.1) * std::cos(z * 0.13); };
    for (int threads : {1, 2, 4}) {
        Jobs jobs(threads);
        for (int dispersion = 1; dispersion >= 0; --dispersion) {
            WaterSurface s(d);
            s.setJobs(&jobs);
            s.params.dispersion = dispersion != 0; s.params.calmFlow = 0;
            s.setGround(ground); s.fill(0); stir(s);
            for (int i = 0; i < 120; ++i) s.step(dt);
            const Times t = measure(300, [&] { s.step(dt); });
            std::printf("256x256 awake, %s, %d thread(s): best %.3f ms, median %.3f ms (%d tiles)\n", dispersion ? "dispersive" : "plain     ", threads, t.best, t.median, s.stats().awakeTiles);
        }
    }
    {
        WaterSurface s(d);
        s.setGround(ground); s.fill(0);
        World w;
        for (int i = 0; i < 100; ++i) { BodyDef b; b.density = 500; b.position = {(i % 10 - 4.5) * 5.0, 0.5, (i / 10 - 4.5) * 5.0}; w.addBox(b, {0.5f, 0.3f, 0.7f}); }
        for (int i = 0; i < 120; ++i) { s.step(dt, &w); w.step(dt); }
        double bodies = 1e9;
        const Times t = measure(300, [&] { s.step(dt, &w); bodies = std::min(bodies, double(s.stats().msBodies)); w.step(dt); });
        std::printf("100 floating boxes, water and world: best %.3f ms, median %.3f ms; of it coupling %.3f ms\n", t.best, t.median, bodies);
    }
    {
        WaterSurface s(d);
        s.setGround(ground); s.fill(0);
        for (int i = 0; i < 120; ++i) s.step(dt);
        const Times t = measure(300, [&] { s.step(dt); });
        std::printf("asleep: best %.4f ms; memory %.1f MB\n", t.best, double(s.memoryBytes()) / 1048576);
    }
}
