// Time of the 3D environment on one thread and more. A tick is the whole work once: air, pressure,
// transport, chemistry, solids. With quality below 0.95 it is spread over 2 or 4 calls of step().
//   bench_env3d [threads]
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <memory>

#include "d3/core/jobs.h"
#include "d3/physics/d3/environment.h"

using namespace d3;
using namespace d3::phys::dim3;

static const float kDt = 1.0f / 60;
static double now() { return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now().time_since_epoch()).count(); }

// A stone room of n^3 cells of 0.25 m with a burning table in it.
static void room(Environment& e, int n) {
    const double h = double(e.params.cellSize), L = n * h, m = 0.5 * L;
    e.setSolid({-h, -h, -h}, {L + h, L + h, L + h}, kEnvStone);
    e.setSolid({0, 0, 0}, {L, L, L}, 0);
    e.setSolid({m - 1, 0.5, m - 0.5}, {m + 1, 0.75, m + 0.5}, kEnvWood);
    e.keepActive({0, 0, 0}, {L, L, L});
    EnvSource s;
    s.position = {m, 0.25, m};
    s.gas = "CH4";
    s.moles = 0.1f;
    e.addSource(s);
}
static void premixed(Environment& e) {  // 10 648 cells of hot mixture, all of them reacting
    const double h = double(e.params.cellSize);
    e.keepActive({0, 0, 0}, {24 * h, 24 * h, 24 * h});
    for (int z = 1; z < 23; ++z) for (int y = 1; y < 23; ++y) for (int x = 1; x < 23; ++x) {
        const DVec3 p{(x + 0.5) * h, (y + 0.5) * h, (z + 0.5) * h};
        e.addGas(p, 0, "CH4", 0.04, 293.15f);
        if (e.params.kinetic) e.addHeat(p, 0, 12000);
    }
}

// The best, mean and worst of `ticks` ticks, after `warm` ticks. lit: room size to hold a pilot flame in, 0 = none.
static void run(const char* name, Environment& e, Jobs* jobs, int warm, int ticks, int lit) {
    e.setJobs(jobs);
    for (int i = 0; i < warm; ++i) { if (lit && i < 30) e.ignite({0.125 * lit, 0.4, 0.125 * lit}, 0.5f); e.step(kDt); }
    double best = 1e9, sum = 0, worst = 0, chemistry = 0;
    int cells = 0;
    EnvStats at;
    for (int i = 0; i < ticks; ++i) {
        const double t0 = now();
        e.step(kDt);
        const double t = now() - t0;
        sum += t;
        worst = std::max(worst, t);
        chemistry = std::max(chemistry, double(e.stats().msChemistry));
        cells = std::max(cells, e.stats().reactingCells);
        if (t < best) { best = t; at = e.stats(); }
    }
    std::printf("%-46s %7.3f ms best %7.3f mean %7.3f worst | flow %.2f pressure %.2f transport %.2f chemistry %.2f (worst %.2f) solids %.2f | %d bricks, %d substeps, %d cells react\n", name, best, sum / ticks, worst,
                double(at.msFlow), double(at.msPressure), double(at.msTransport), double(at.msChemistry), chemistry, double(at.msSolids), at.bricks, at.substeps, cells);
}

// The cloud goes off, eight times over. The same input does the same work, so the least time of a step
// over the runs is its own time without that of other programs; the worst of these counts.
static void blast(bool kinetic, float quality, Jobs* jobs) {
    constexpr int kSteps = 60;
    double least[kSteps], work = 0;
    std::fill(least, least + kSteps, 1e9);
    int bricks = 0;
    for (int turn = 0; turn < 8; ++turn) {
        EnvParams p;
        p.kinetic = kinetic;
        p.quality = quality;
        Environment e(p);
        e.setJobs(jobs);
        premixed(e);
        if (!kinetic) e.ignite({3, 3, 3}, 6);
        for (double& t : least) {
            const double t0 = now();
            e.step(kDt);
            t = std::min(t, now() - t0);
            work = std::max(work, double(e.stats().work));
            bricks = std::max(bricks, e.stats().bricks);
        }
    }
    double sum = 0;
    for (double t : least) sum += t;
    std::printf("10648 cells of methane%s, quality %.1f, per step(): %7.3f ms mean %7.3f worst | work %.0f, %d bricks\n", kinetic ? ", kinetic" : "", double(quality), sum / kSteps, *std::max_element(least, least + kSteps), work, bricks);
}

int main(int argc, char** argv) {
    const int threads = argc > 1 ? std::atoi(argv[1]) : 1;
    std::unique_ptr<Jobs> jobs = threads > 1 ? std::make_unique<Jobs>(threads) : nullptr;
    std::printf("%d thread(s)\n", threads);
    for (float q : {1.0f, 0.6f, 0.2f}) {
        EnvParams p;
        p.quality = q;
        Environment e(p);
        room(e, 32);
        char name[80];
        std::snprintf(name, sizeof name, "burning room 32^3, quality %.1f, per step()", double(q));
        run(name, e, jobs.get(), 240, 240, 32);
    }
    {
        Environment e;
        e.keepActive({0, 0, 0}, {8, 8, 8});
        run("still room 32^3, a tick", e, jobs.get(), 30, 60, 0);
    }
    {
        EnvParams p;
        p.maxBricks = 700;
        Environment e(p);
        room(e, 64);
        run("burning room 64^3, per step()", e, jobs.get(), 60, 30, 64);
    }
    {
        Environment e;
        e.keepActive({0, 0, 0}, {8, 8, 8});
        EnvSource warm;  // a person: 100 W keep the air of the whole room moving
        warm.position = {4, 1, 4};
        warm.radius = 0.4f;
        warm.heat = 100;
        e.addSource(warm);
        run("room 32^3 with a warm body, a tick", e, jobs.get(), 120, 60, 0);
    }
    for (int k = 0; k < 2; ++k) for (float q : {1.0f, 0.4f}) blast(k == 1, q, jobs.get());
    return 0;
}
