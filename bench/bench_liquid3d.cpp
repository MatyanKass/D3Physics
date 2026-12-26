// A body of liquid: ms per step with a car-size box plunging in, for the real-time sizes, and the time of its mesh.
// Best and median of 70 steps: on a shared machine the best one is what the code costs.
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>

#include "d3/core/jobs.h"
#include "d3/physics/d3/liquid3d.h"
#include "d3/physics/d3/world.h"

using namespace d3;
using namespace d3::phys::dim3;
using Clock = std::chrono::steady_clock;

struct Phase { const char* name; float LiquidStats::*ms; std::vector<float> all; };

static void run(int nx, int ny, int nz, int threads, float hz) {
    Jobs jobs(threads);
    LiquidDesc d; d.nx = nx; d.ny = ny; d.nz = nz;
    Liquid l(d);
    l.setJobs(&jobs);
    const float x = float(nx) * d.cell, y = float(ny) * d.cell, z = float(nz) * d.cell;
    l.fill({0, 0, 0}, {x, y, z}, [=](const DVec3& p) { return p.y < y * 0.5 + 0.25 * std::sin(p.x * 2) * std::cos(p.z * 1.5); });
    World w;
    BodyDef b; b.position = {x / 2, y * 0.5 + 1.1, z / 2}; b.density = 350; b.linearVelocity = {-4, -3, 1};
    w.addBox(b, {2, 0.6f, 0.9f});
    std::vector<double> step, mesh;
    Phase phases[] = {{"sort", &LiquidStats::msSort, {}}, {"to grid", &LiquidStats::msToGrid, {}}, {"bodies", &LiquidStats::msSolid, {}},
                      {"pressure", &LiquidStats::msPressure, {}}, {"to particles", &LiquidStats::msToParticles, {}}};
    int iterations = 0;
    LiquidMesh m;
    for (int s = 0; s < 90; ++s) {
        const auto t0 = Clock::now();
        l.step(1 / hz, &w);
        const auto t1 = Clock::now();
        l.surface(m);
        const auto t2 = Clock::now();
        w.step(1 / hz);
        if (s < 20) continue;
        for (Phase& p : phases) p.all.push_back(l.stats().*p.ms);
        iterations += l.stats().iterations;
        step.push_back(std::chrono::duration<double, std::milli>(t1 - t0).count());
        mesh.push_back(std::chrono::duration<double, std::milli>(t2 - t1).count());
    }
    std::sort(step.begin(), step.end());
    std::sort(mesh.begin(), mesh.end());
    std::printf("%3d x %2d x %3d, %d threads, %2.0f Hz: step %6.2f / %6.2f ms, mesh %5.2f / %5.2f ms, %d particles, %.0f MB\n", nx, ny, nz, threads, double(hz),
                step[0], step[step.size() / 2], mesh[0], mesh[mesh.size() / 2], l.count(), double(l.memoryBytes()) / 1e6);
    std::printf("   ");
    for (Phase& p : phases) { std::sort(p.all.begin(), p.all.end()); std::printf(" %s %.2f,", p.name, double(p.all[p.all.size() / 4])); }
    std::printf(" %.1f iterations\n", iterations / 70.0);
}

int main(int argc, char** argv) {
    if (argc > 4) { run(std::atoi(argv[1]), std::atoi(argv[2]), std::atoi(argv[3]), std::atoi(argv[4]), argc > 5 ? float(std::atof(argv[5])) : 60.0f); return 0; }
    for (int threads : {1, 2, 3})
        for (float hz : {60.0f, 30.0f}) run(60, 24, 60, threads, hz);
    for (int threads : {1, 2, 3}) run(40, 20, 40, threads, 60);
    for (int threads : {1, 3}) run(96, 40, 96, threads, 60);
}
