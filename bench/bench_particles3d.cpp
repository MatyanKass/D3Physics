// Particle matter: ms per step(1/60 s) of 10000 particles, awake. Best and median: on a shared machine the best
// one is what the code costs.
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <vector>

#include "d3/core/jobs.h"
#include "d3/physics/d3/particles3d.h"
#include "d3/physics/d3/world.h"

using namespace d3;
using namespace d3::phys::dim3;
using Clock = std::chrono::steady_clock;

int main() {
    const float dt = 1 / 60.0f;
    struct Case { const char* name; Matter matter; float quality; int threads; } cases[] = {
        {"water, quality 1  ", Matter::water(), 1, 1}, {"water, quality 1  ", Matter::water(), 1, 2}, {"water, quality 1  ", Matter::water(), 1, 4},
        {"water, quality 0.3", Matter::water(), 0.3f, 1}, {"water, quality 0  ", Matter::water(), 0, 1}, {"water, quality 0  ", Matter::water(), 0, 4},
        {"sand,  quality 1  ", Matter::sand(), 1, 1}, {"sand,  quality 1  ", Matter::sand(), 1, 4}};
    for (const Case& c : cases) {
        World w;
        w.params.groundPlane = true;
        BodyDef s; s.type = BodyType::Static;
        for (int k = -1; k <= 1; k += 2) { s.position = {k * 1.5, 1, 0}; w.addBox(s, {0.25f, 1, 1.5f}); s.position = {0, 1, k * 0.75}; w.addBox(s, {1.5f, 1, 0.25f}); }
        ParticleDesc d; d.spacing = 0.05f;
        ParticleMatter p(d);
        p.params.sleeping = false; p.params.quality = c.quality;
        Jobs jobs(c.threads);
        p.setJobs(&jobs);
        p.addBox({-1.25, 0, -0.5}, {0, 2.5 * 20 / 25, 0.5}, p.addMatter(c.matter));
        for (int i = 0; i < 120; ++i) p.step(dt, &w);
        std::vector<double> ms;
        ParticleStats best;
        for (int i = 0; i < 120; ++i) {
            const auto t0 = Clock::now();
            p.step(dt, &w);
            ms.push_back(std::chrono::duration<double, std::milli>(Clock::now() - t0).count());
            if (ms.back() <= *std::min_element(ms.begin(), ms.end())) best = p.stats();
        }
        std::sort(ms.begin(), ms.end());
        std::printf("%s %d thread(s), %d particles: best %.2f ms, median %.2f ms; %d sub-steps x %d; sort %.2f, walls %.2f, lists %.2f, solve %.2f; %.0f neighbours, %.1f MB\n", c.name, c.threads, p.count(),
                    ms[0], ms[ms.size() / 2], best.substeps, best.iterations, best.msSort, best.msWalls, best.msLists, best.msSolve, best.neighbours, double(p.memoryBytes()) / 1048576);
    }
}
