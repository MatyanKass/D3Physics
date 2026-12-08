// 3D rigid bodies: piles of boxes and balls on the ground plane, ms per step(1/60 s).
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <vector>

#include "d3/core/math.h"
#include "d3/physics/d3/world.h"

using namespace d3;
using namespace d3::phys::dim3;
using Clock = std::chrono::steady_clock;

int main() {
    for (int n : {200, 1000}) {
        World w; w.params.groundPlane = true;
        Rng r(5);
        for (int i = 0; i < n; ++i) {
            float px = r.range(-4, 4), pz = r.range(-4, 4), an = r.range(-3, 3);
            BodyDef bd; bd.position = {px, 1.0f + 0.2f * float(i), pz}; bd.rotation = axisAngle({px, 1.0f, pz}, an);
            if (i % 3 == 0) w.addSphere(bd, 0.3f); else w.addBox(bd, {0.35f, 0.25f, 0.3f});
        }
        for (int i = 0; i < 900; ++i) w.step(1 / 60.0f);
        std::vector<double> ms;
        for (int i = 0; i < 200; ++i) {
            auto t0 = Clock::now();
            w.step(1 / 60.0f);
            ms.push_back(std::chrono::duration<double, std::milli>(Clock::now() - t0).count());
        }
        std::sort(ms.begin(), ms.end());
        double sum = 0;
        for (double v : ms) sum += v;
        std::printf("3D pile of %4d: contacts %5d  mean %.3f ms  median %.3f ms  p99 %.3f ms\n", n, w.contactCount(), sum / 200, ms[100], ms[198]);
    }
    return 0;
}
