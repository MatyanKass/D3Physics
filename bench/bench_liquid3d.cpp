// A body of liquid: ms per step with a car-size box plunging in, for the real-time sizes, and the time of its mesh.
// Best and median of 70 steps: on a shared machine the best one is what the code costs.
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <vector>

#include "d3/core/jobs.h"
#include "d3/physics/d3/liquid3d.h"
#include "d3/physics/d3/world.h"

using namespace d3;
using namespace d3::phys::dim3;
using Clock = std::chrono::steady_clock;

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
    LiquidMesh m;
    for (int s = 0; s < 90; ++s) {
        const auto t0 = Clock::now();
        l.step(1 / hz, &w);
        const auto t1 = Clock::now();
        l.surface(m);
        const auto t2 = Clock::now();
        w.step(1 / hz);
        if (s < 20) continue;
        step.push_back(std::chrono::duration<double, std::milli>(t1 - t0).count());
        mesh.push_back(std::chrono::duration<double, std::milli>(t2 - t1).count());
    }
    std::sort(step.begin(), step.end());
    std::sort(mesh.begin(), mesh.end());
    std::printf("%3d x %2d x %3d, %d threads, %2.0f Hz: step %6.2f / %6.2f ms, mesh %5.2f / %5.2f ms, %d particles, %.0f MB\n", nx, ny, nz, threads, double(hz),
                step[0], step[step.size() / 2], mesh[0], mesh[mesh.size() / 2], l.count(), double(l.memoryBytes()) / 1e6);
}

int main() {
    for (int threads : {1, 2, 4})
        for (float hz : {60.0f, 30.0f}) run(60, 24, 60, threads, hz);
    for (int threads : {1, 2, 4}) run(96, 40, 96, threads, 60);
}
