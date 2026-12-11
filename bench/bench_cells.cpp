#include <cstdlib>
// Benchmark B12 of the plan for rea-box: a 512 x 288 cell world, ms per tick.
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <vector>

#include "d3/physics/cells/cell_world.h"

using namespace d3::phys::cells;
using Clock = std::chrono::steady_clock;

static void run(const char* name, CellWorld& w, int ticks) {
    std::vector<double> ms;
    for (int i = 0; i < ticks; ++i) {
        auto t0 = Clock::now();
        w.tick();
        ms.push_back(std::chrono::duration<double, std::milli>(Clock::now() - t0).count());
    }
    std::sort(ms.begin(), ms.end());
    double sum = 0;
    for (double v : ms) sum += v;
    std::printf("%-44s mean %.2f ms  median %.2f ms  p99 %.2f ms\n", name, sum / double(ms.size()), ms[ms.size() / 2], ms[ms.size() * 99 / 100]);
}

// Usage: d3p_bench_cells [threads]   (0 = all cores, default 1)
int main(int argc, char** argv) {
    const int threads = argc > 1 ? std::atoi(argv[1]) : 1;
    std::printf("threads: %d\n", threads);
    {
        CellWorld w(512, 288); w.addStandardMaterials(); w.params.threads = threads;
        run("512x288, only still air", w, 200);
    }
    {
        CellWorld w(512, 288); w.addStandardMaterials(); w.params.threads = threads;
        int wall = w.findMaterial("wall"), sand = w.findMaterial("sand"), water = w.findMaterial("water"), wood = w.findMaterial("wood"), fire = w.findMaterial("fire");
        w.fill(0, 0, 511, 0, wall); w.fill(0, 0, 0, 287, wall); w.fill(511, 0, 511, 287, wall);
        w.fill(40, 150, 200, 250, sand); w.fill(260, 120, 470, 240, water); w.fill(100, 40, 400, 44, wood); w.fill(100, 39, 140, 39, fire);
        w.params.heatSpeed = 30;
        run("512x288, sand + water falling, plank burning", w, 300);
        run("512x288, the same scene later", w, 300);
    }
    {
        CellWorld w(1024, 1024); w.addStandardMaterials(); w.params.threads = threads;
        w.fill(0, 0, 1023, 0, w.findMaterial("wall"));
        w.fill(1, 1, 1022, 614, w.findMaterial("sand"));  // 60 % settled sand
        w.run(30);
        run("1024x1024, 60% settled sand", w, 100);
        w.fill(500, 900, 540, 940, w.findMaterial("water"));
        run("1024x1024, the same + a lump of water falling", w, 100);
        w.params.sleep = false;
        run("1024x1024, the same, sleep off", w, 100);
    }
    // optimization modes on a square field: settled ground, falling lumps of water and sand, a fire
    const char* names[5] = {"off", "light", "medium", "strong", "ultra"};
    for (int side : {512, 1024, 2048}) {
        for (int level = side >= 2048 ? 1 : 0; level <= 4; ++level) {
            CellWorld w(side, side); w.addStandardMaterials(); w.setOptimization(level); w.params.threads = threads;
            auto M = [&](const char* n) { return w.findMaterial(n); };
            w.fill(0, 0, side - 1, 0, M("wall")); w.fill(0, 0, 0, side - 1, M("wall")); w.fill(side - 1, 0, side - 1, side - 1, M("wall"));
            w.fill(1, 1, side - 2, side * 4 / 10, M("sand"));
            w.fill(side / 8, side / 2, side / 4, side * 7 / 10, M("water"));
            w.fill(side / 2, side / 2, side * 5 / 8, side * 6 / 10, M("sand"));
            w.fill(side * 3 / 4, side * 45 / 100, side * 7 / 8, side * 46 / 100, M("wood")); w.set(side * 3 / 4, side * 46 / 100 + 1, M("fire"));
            w.params.heatSpeed = 30;
            w.run(20);
            char label[80];
            std::snprintf(label, sizeof label, "%dx%d, optimization %s", side, side, names[level]);
            run(label, w, side >= 2048 ? 30 : 60);
        }
    }
    return 0;
}
