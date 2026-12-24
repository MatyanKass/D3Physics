// Runs the physics without a picture: the speed test against the fingerprints of the web version, and the whole
// scene on one thread against several. Exit code 0: all equal.
#include <cstdio>
#include <cstdlib>
#include <cstring>

#include "sim.h"

int main(int argc, char** argv) {
    const int threads = argc > 1 ? std::atoi(argv[1]) : 0;
    const int steps = argc > 2 ? std::atoi(argv[2]) : 240;
    const app::Cores c = app::findCores();
    int bad = 0;
    std::printf("cores big/all %s, threads chosen %d\n", c.text.c_str(), c.threads);
    if (steps > 0) {
        uint64_t h[2];
        for (int k = 0; k < 2; ++k) {
            app::Sim sim(k ? (threads ? threads : c.threads) : 1);
            sim.send({app::Command::Quality, {0}});
            app::Input in; in.gas = 1; in.steer = 0.1f; sim.input(in);
            sim.step(steps / 2);
            sim.send({app::Command::Blast}); sim.send({app::Command::Crates, {50}}); sim.send({app::Command::Place, {37, 0.1f, -70, 0, 14}});
            const double t = app::seconds();
            sim.step(steps / 2);
            h[k] = sim.hash();
            std::printf("scene, %d threads: %016llx, %.2f ms a step\n", sim.threads(), (unsigned long long)h[k], (app::seconds() - t) * 1000 / (steps / 2));
        }
        if (h[0] != h[1]) { ++bad; std::printf("DIFFERENT\n"); }
    }
    for (int world = 1; world < app::kWorlds && steps > 0; ++world) {   // the heavier ones
        uint64_t h[2]; double ms[2];
        for (int k = 0; k < 2; ++k) {
            app::Sim sim(k ? (threads ? threads : c.threads) : 1);
            sim.send({app::Command::World, {float(world)}}); sim.send({app::Command::Quality, {0}});
            app::Input in; in.gas = 1; sim.input(in);
            const double t = app::seconds();
            sim.step(steps);
            h[k] = sim.hash(); ms[k] = (app::seconds() - t) * 1000 / steps;
        }
        bad += h[0] != h[1];
        std::printf("world %d: %016llx %016llx %s, %.2f and %.2f ms a step with the snapshot\n", world, (unsigned long long)h[0], (unsigned long long)h[1], h[0] == h[1] ? "same" : "DIFFERENT", ms[0], ms[1]);
    }
    app::Sim sim(threads);
    sim.pause(true);
    sim.start();
    sim.bench();
    while (sim.benchState().running) std::this_thread::sleep_for(std::chrono::milliseconds(20));
    const auto b = sim.benchState();
    for (int i = 0; i < app::kScenes; ++i) {
        const auto& r = b.rows[i];
        const bool ok = r.one == app::kExpected[i] && r.many == r.one;
        bad += !ok;
        std::printf("%d: 1 thread %6.2f /%6.2f ms, %d threads %6.2f /%6.2f ms, %08x %08x %s\n", i, r.oneMs, r.oneWorst, sim.threads(), r.manyMs, r.manyWorst, r.one, r.many, ok ? "ok" : "WRONG");
    }
    return bad;
}
