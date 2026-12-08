// Benchmark B10 of the plan: water tank 128 x 60, the violent scenario and a calm one.
// Prints milliseconds per step(1/60 s). Target: <= 1 ms on a weak phone, <= 0.5 ms on an
// old desktop (plan, section 8.2).
#include <algorithm>
#include <chrono>
#include <cinttypes>
#include <cstdio>
#include <vector>

#include "../tests/scenario.h"

using namespace d3;
using namespace d3::phys;
using Clock = std::chrono::steady_clock;

static void report(const char* name, std::vector<double>& ms, double substeps) {
    std::sort(ms.begin(), ms.end());
    double sum = 0;
    for (double v : ms) sum += v;
    std::printf("%-28s mean %.3f ms   median %.3f ms   p99 %.3f ms   max %.3f ms   sub-steps/step %.1f\n", name,
                sum / double(ms.size()), ms[ms.size() / 2], ms[ms.size() * 99 / 100], ms.back(), substeps);
}

int main() {
    const int steps = 3000;
    {
        WaterTank t; t.init(WaterTankDesc{});
        std::vector<double> ms; double sub = 0;
        for (int i = 0; i < steps; ++i) {
            float a = 1.5f * float((i % 120) - 60) / 60.0f;
            auto t0 = Clock::now();
            t.step(1 / 60.0f, vec3(a, -9.81f, 0));
            ms.push_back(std::chrono::duration<double, std::milli>(Clock::now() - t0).count());
            sub += t.lastSubsteps();
        }
        report("B10 calm rocking 128x60", ms, sub / steps);
    }
    {
        WaterTank t; t.init(WaterTankDesc{});
        Rng r(7);
        std::vector<double> ms; double sub = 0;
        for (int i = 0; i < steps; ++i) {
            auto t0 = Clock::now();
            scenarioStep(t, r, i);
            ms.push_back(std::chrono::duration<double, std::milli>(Clock::now() - t0).count());
            sub += t.lastSubsteps();
        }
        report("B10 violent shaking 128x60", ms, sub / steps);
        std::printf("state hash 0x%016" PRIx64 ", lag %.3f s\n", t.stateHash(), double(t.timeLag()));
    }
    return 0;
}
