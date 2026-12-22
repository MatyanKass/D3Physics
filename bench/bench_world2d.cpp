// Benchmarks B1/B2 of the plan (scaled): a pyramid and a pile of mixed bodies.
// Prints milliseconds per step(1/60 s) with the default 4 sub-steps. "awake" rows forbid sleep:
// the honest price of the solver, for one thread and for more (the hash must not change).
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <vector>

#include "d3/core/jobs.h"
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
    std::printf("%-34s bodies %5d  contacts %5d  min %.3f  mean %.3f  median %.3f  p99 %.3f ms\n", name, w.bodyCount(), w.contactCount(),
                ms[0], sum / double(ms.size()), ms[ms.size() / 2], ms[ms.size() * 99 / 100]);
}

static void ground(World& w) {
    BodyDef bd; bd.type = BodyType::Static; bd.position = {0, -0.5f};
    w.addBox(w.createBody(bd), 200, 0.5f);
}

static void pyramid(World& w, int base) {
    ground(w);
    for (int row = 0; row < base; ++row)
        for (int k = 0; k < base - row; ++k) {
            BodyDef bd; bd.position = {float(k) - 0.5f * float(base - 1 - row), 0.5f + float(row)};
            w.addBox(w.createBody(bd), 0.5f, 0.5f);
        }
}

static void pile(World& w, int n) {
    ground(w);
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
}

int main() {
    char name[64];
    for (int base : {20, 40}) {
        World w; pyramid(w, base);
        std::snprintf(name, sizeof name, "pyramid, base %d", base);
        run(name, w, 300);
    }
    for (int n : {500, 2000}) {
        World w; pile(w, n);
        for (int i = 0; i < 900; ++i) w.step(1 / 60.0f);  // let it fall and pile up
        std::snprintf(name, sizeof name, "settled pile of %d", n);
        run(name, w, 300);
    }
    for (int threads : {1, 2, 4}) {
        Jobs jobs(threads);
        for (int scene = 0; scene < 4; ++scene) {
            World w;
            w.params.enableSleep = false;
            w.setJobs(&jobs);
            if (scene < 2) pyramid(w, scene ? 60 : 40); else pile(w, 2000);
            for (int i = 0; i < (scene == 2 ? 120 : 600); ++i) w.step(1 / 60.0f);
            static const char* const kNames[] = {"awake pyramid 40", "awake pyramid 60", "awake 2000 falling", "awake pile of 2000"};
            std::snprintf(name, sizeof name, "%s, %d thread%s", kNames[scene], threads, threads > 1 ? "s" : "");
            run(name, w, 300);
            std::printf("    hash %016llx  %.1f MB\n", static_cast<unsigned long long>(w.stateHash()), double(w.memoryBytes()) / 1048576.0);
        }
    }
    return 0;
}
