// Runs the physics without a picture: the speed test against the fingerprints of the web version, and the whole
// scene on one thread against several. Exit code 0: all equal.
#include <cstdio>
#include <cstdlib>
#include <cstring>

#include "sim.h"

#if D3_DEMO_MODELS
namespace app { const models::Library* modelLibrary(); }
#endif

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
            std::printf("scene, %d threads: %016llx (short %08x), %.2f ms a step\n", sim.threads(), (unsigned long long)h[k], uint32_t(h[k] ^ (h[k] >> 32)), (app::seconds() - t) * 1000 / (steps / 2));
        }
        if (h[0] != h[1]) { ++bad; std::printf("DIFFERENT\n"); }
    }
#if D3_DEMO_MODELS
    for (int car : {0, 7}) if (steps > 0) {   // with shapes that fit the models: hashes of their own
        uint64_t h[2];
        for (int k = 0; k < 2; ++k) {
            app::Sim sim(k ? (threads ? threads : c.threads) : 1);
            sim.useModels(app::modelLibrary());
            sim.send({app::Command::Quality, {0}}); sim.send({app::Command::Car, {float(car)}});
            app::Input in; in.gas = 1; in.steer = 0.1f; sim.input(in);
            sim.step(steps / 2);
            sim.send({app::Command::Blast}); sim.send({app::Command::Crates, {50}}); sim.send({app::Command::Place, {37, 0.1f, -70, 0, 14}});
            sim.step(steps / 2);
            h[k] = sim.hash();
        }
        bad += h[0] != h[1];
        std::printf("scene with models, %s: %016llx %016llx %s\n", car ? "pickup" : "coupe", (unsigned long long)h[0], (unsigned long long)h[1], h[0] == h[1] ? "same" : "DIFFERENT");
    }
#endif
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
        const bool ok = r.print[0] == app::kExpected[i] && r.same();
        bad += !ok;
        std::printf("%d: ms 1 thread %.2f, 2 %.2f, %d %.2f, near %.2f, warm %.2f; loops %d shared %d alone, %.1f wake-ups; %08x %s\n", i, r.ms[0], r.ms[1], sim.threads(), r.ms[2], r.ms[3], r.ms[4], r.loops, r.alone, double(r.wakes), r.print[0], ok ? "ok" : "WRONG");
    }
    return bad;
}
