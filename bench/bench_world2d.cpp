// Benchmarks B1/B2 of the plan (scaled): a pyramid and a pile of mixed bodies.
// Prints milliseconds per step(1/60 s) with the default 4 sub-steps.
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <vector>

#include "d3/core/math.h"
#include "d3/physics/d2/world.h"

using namespace d3;
using namespace d3::phys::d2;
using Clock = std::chrono::steady_clock;

static void run(const char* name, World& w, int steps) {
    std::vector<double> ms;
    for (int i = 0; i < steps; ++i) {
        auto t0 = Clock::now();
        w.step(1 / 60.0f);
        ms.push_back(std::chrono::duration<double, std::milli>(Clock::now() - t0).count());
    }
    std::sort(ms.begin(), ms.end());
    double sum = 0;
    for (double v : ms) sum += v;
    std::printf("%-34s bodies %5d  contacts %5d  mean %.3f ms  median %.3f ms  p99 %.3f ms\n", name, w.bodyCount(), w.contactCount(),
                sum / double(ms.size()), ms[ms.size() / 2], ms[ms.size() * 99 / 100]);
}

static void ground(World& w) {
    BodyDef bd; bd.type = BodyType::Static; bd.position = {0, -0.5f};
    w.addBox(w.createBody(bd), 200, 0.5f);
}

int main() {
    for (int base : {20, 40}) {
        World w; ground(w);
        for (int row = 0; row < base; ++row)
            for (int k = 0; k < base - row; ++k) {
                BodyDef bd; bd.position = {float(k) - 0.5f * float(base - 1 - row), 0.5f + float(row)};
                w.addBox(w.createBody(bd), 0.5f, 0.5f);
            }
        char name[64];
        std::snprintf(name, sizeof name, "pyramid, base %d", base);
        run(name, w, 300);
    }
    for (int n : {500, 2000}) {
        World w; ground(w);
        BodyDef wd; wd.type = BodyType::Static;
        int walls = w.createBody(wd);
        w.addBox(walls, 0.5f, 100, {}, {-15.5f, 100});
        w.addBox(walls, 0.5f, 100, {}, {15.5f, 100});
        Rng r(5);
        for (int i = 0; i < n; ++i) {
            float px = r.range(-14, 14), an = r.range(-3, 3);
            BodyDef bd; bd.position = {px, 1.0f + 0.25f * float(i)}; bd.angle = an;
            int b = w.createBody(bd);
            if (i % 3 == 0) w.addCircle(b, {}, 0.3f); else w.addBox(b, 0.35f, 0.25f);
        }
        for (int i = 0; i < 900; ++i) w.step(1 / 60.0f);  // let it fall and pile up
        char name[64];
        std::snprintf(name, sizeof name, "settled pile of %d", n);
        run(name, w, 300);
    }
    return 0;
}
