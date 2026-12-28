// Runs the physics without a picture: the speed test against the fingerprints of the web version, and the whole
// scene on one thread against several. Exit code 0: all equal.
#include <vector>
#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <cstring>

#include "sim.h"

#if D3_DEMO_MODELS
namespace app { const models::Library* modelLibrary(); }
#endif

// d3demo_check pond THREADS STEPS: where the time of the pond with a car and 50 crates goes. Compare only runs on the same
// processors with nothing else on them: taskset -c 2,3 d3demo_check pond 2 600
static int pond(int threads, int steps) {
    app::Sim sim(threads);
    sim.send({app::Command::Quality, {0}});
    app::Input in; in.gas = 0.3f; in.steer = 0.4f; sim.input(in);
    sim.send({app::Command::Place, {37, 0.1f, -70, 0, 14}}); sim.step(90); sim.send({app::Command::Crates, {50}}); sim.step(60);
    double ms[8] = {}, water[3] = {}, step = 0, copy = 0, worst = 0, cpu = 0, wait = 0;
    for (int i = 0; i < steps; ++i) {
        sim.step(1);
        app::Events events;
        const app::Frame& f = *sim.look(events).now;
        for (size_t k = 0; k < 8; ++k) ms[k] += double(f.ms[k]);
        for (size_t k = 0; k < 3; ++k) water[k] += double(f.waterMs[k]);
        step += double(f.stepMs); copy += double(f.copyMs); cpu += double(f.cpuMs); wait += double(f.waitMs); worst = std::max(worst, double(f.stepMs));
    }
    const double n = steps;
    std::printf("%d threads: step %.2f ms (worst %.1f), snapshot %.2f, own time on the processor %.2f of %.2f, waiting for others %.2f; water %.2f = bodies %.2f + flow %.2f + spray %.2f; bodies %.2f, soft %.2f, air %.2f\n", sim.threads(), step / n, worst, copy / n, cpu / n, (step + copy) / n, wait / n,
                ms[3] / n, water[0] / n, water[1] / n, water[2] / n, ms[0] / n, ms[7] / n, ms[6] / n);
    std::printf("%-20s %6s %8s %8s %10s %10s %7s %9s\n", "loop", "chunks", "shared", "alone", "ms shared", "ms alone", "choice", "ms/step");
    for (const d3::Jobs::Loop& l : sim.loops()) if (double(l.total) / (n + 150) > 0.02) std::printf("%-20s %6d %8llu %8llu %10.3f %10.3f %7s %9.3f\n", l.what, l.count, (unsigned long long)l.shared, (unsigned long long)l.alone, double(l.sharedMs), double(l.aloneMs), l.share ? "shared" : "alone", double(l.total) / (n + 150));
    return 0;
}

// d3demo_check volume THREADS STEPS SIZE: a drive from the shore into the pond and around with the box of liquid.
static int volume(int threads, int steps, int size) {
    app::Sim sim(threads);
    sim.send({app::Command::Quality, {0}}); sim.send({app::Command::Volume, {float(size)}});
    sim.send({app::Command::Place, {37, 0.1f, -74, 0, 9}});
    std::vector<double> half[2], all;
    int boxes = 0, there = 0; double copy = 0, mesh = 0, grains = 0, high = 0;
    app::Events events;
    std::printf("new boxes (step: ms, cells high):");
    for (int i = 0; i < steps; ++i) {
        app::Input in; in.gas = 0.55f; in.steer = i % 600 < 200 ? 0.0f : 0.45f; sim.input(in);
        sim.step(1);
        const app::Frame& f = *sim.look(events).now;
        const double ms = threads == 1 ? double(f.cpuMs) : double(f.stepMs + f.copyMs);
        if (f.zoneNew != boxes) { boxes = f.zoneNew; std::printf(" %d: %.1f, %d;", i, ms, f.zoneCells[1]); }
        if (std::getenv("D3_SLOW") && ms > std::atof(std::getenv("D3_SLOW"))) std::printf("\n  step %d: %.1f ms, zone %.1f, mesh %.1f, copy %.1f, parts %.1f %.1f %.1f %.1f %.1f %.1f %.1f %.1f", i, ms, double(f.zoneMs), double(f.surfaceMs), double(f.copyMs), double(f.ms[0]), double(f.ms[1]), double(f.ms[2]), double(f.ms[3]), double(f.ms[4]), double(f.ms[5]), double(f.ms[6]), double(f.ms[7]));
        if (!(f.zoneMs > 0)) continue;
        ++there; half[i & 1].push_back(ms); all.push_back(ms); copy += double(f.copyMs); mesh += double(f.surfaceMs); grains += f.zoneGrains; high += f.zoneCells[1];
    }
    std::printf("\n");
    if (!there) { std::printf("no box at all\n"); return 1; }
    auto at = [](std::vector<double>& v, double q) { std::sort(v.begin(), v.end()); return v.empty() ? 0 : v[size_t(q * double(v.size() - 1))]; };
    std::printf("size %d, %d threads: box in %d of %d steps, %d boxes, %.1f cells high, %.0f particles; whole step %s median %.2f and %.2f in turn, 95%% %.2f, 99%% %.2f, worst %.2f; snapshot %.2f with the mesh %.2f\n", size, sim.threads(), there, steps, boxes, high / there, grains / there,
                threads == 1 ? "(processor time)" : "", at(half[0], 0.5), at(half[1], 0.5), at(all, 0.95), at(all, 0.99), at(all, 1), copy / there, mesh / there);
    return 0;
}

// d3demo_check pace: how evenly pictures move when steps take long. No threads and no clock: the times are made up.
static int pace() {
    struct Case { const char* name; double hz; double (*cost)(int); double least; } cases[] = {
        {"5 ms", 60, [](int) { return 0.005; }, 0.95},
        {"5 ms, display 120 Hz", 120, [](int) { return 0.005; }, 0.95},
        {"8 and 22 ms in turn", 120, [](int i) { return i & 1 ? 0.022 : 0.008; }, 0.9},
        {"20 ms: too slow for real time", 120, [](int) { return 0.020; }, 0.75},
        {"5 ms, one of 45 ms every 2 s", 120, [](int i) { return i % 120 == 60 ? 0.045 : 0.005; }, 0},
        {"6 ms, 24 ms for a second", 120, [](int i) { return i % 240 > 180 ? 0.024 : 0.006; }, 0},
    };
    int bad = 0;
    for (const Case& c : cases) {
        const double each = 1 / 60.0, frame = 1 / c.hz;
        std::vector<app::Beat> beats; std::vector<double> ready;
        app::Beat b; double next = 0, now = 0;
        for (int i = 0; i < 1200; ++i) {
            now = std::max(now, next); next = app::beginOf(next, now, each);
            const double due = next; now += c.cost(i); next += each;
            b.next(due, now, each, 0); beats.push_back(b); ready.push_back(now);
        }
        // the picture before: one step behind and a bit, at the pace of the clock
        app::Playhead p; int count = 0, still = 0, oldStill = 0; double last = 0, least = 9, most = 0, old = 0, oldLeast = 9, oldMost = 0; size_t k = 0;
        for (double t = 0.1; t < ready.back() - 0.1; t += frame) {
            while (k + 1 < ready.size() && ready[k + 1] <= t) ++k;
            const double at = p.show(beats[k], t, frame), way = (at - last) * each / frame; last = at;
            const double q = std::clamp(double(beats[k].step) + (t - beats[k].due - each - 1.25 * c.cost(0)) / each, double(beats[k].step) - 1, double(beats[k].step)), step = (q - old) * each / frame; old = q;
            if (t < 2) continue;
            ++count; still += way < 0.3; oldStill += step < 0.3;
            least = std::min(least, way); most = std::max(most, way); oldLeast = std::min(oldLeast, step); oldMost = std::max(oldMost, step);
        }
        const bool ok = most <= 1.25 && least >= c.least && still <= count / 50;
        bad += !ok;
        std::printf("%-32s way of a picture %.2f to %.2f of its time, %.1f%% stand still (simple rule: %.2f to %.2f, %.1f%%), simulation at %.2f of real time %s\n", c.name, least, most, 100.0 * still / count, oldLeast, oldMost, 100.0 * oldStill / count, double(beats.size()) * each / ready.back(), ok ? "ok" : "WRONG");
    }
    // The box of liquid on devices of different speed: 10 minutes, what the size settles at and how often it changes.
    struct Device { const char* name; double rest, box[3]; int asked, settles, changes; } devices[] = {
        {"fast", 3, {0, 3, 6}, 2, 2, 0}, {"middle", 5, {0, 5, 11}, 2, 1, 9}, {"weak", 8, {0, 7, 14}, 1, 0, 9}, {"hopeless", 14, {0, 9, 20}, 2, 0, 2},
    };
    for (const Device& d : devices) {
        app::VolumeGuard g;
        int size = d.asked, changes = 0, steps[3] = {};
        for (int i = 0; i < 36000; ++i) {
            const double took = d.rest + d.box[size] + (i & 1 ? 1.5 : -1.5);
            const int next = g.next(d.asked, took, 1000 / 60.0);
            changes += next != size; size = next; ++steps[size];
        }
        const int most = int(std::max_element(steps, steps + 3) - steps);
        const bool ok = most == d.settles && changes <= d.changes;
        bad += !ok;
        std::printf("volume guard, %s device: asked %d, mostly %d (%.1f%% of the time), %d changes %s\n", d.name, d.asked, most, steps[most] / 360.0, changes, ok ? "ok" : "WRONG");
    }
    return bad;
}

// d3demo_check live THREADS SECONDS SIZE: the thread of the app at its own pace, in the pond with the box of liquid, and a
// display of 120 Hz without a picture: how evenly it would move, and what the guard does.
static int live(int threads, double seconds, int size) {
    app::Sim sim(threads);
    sim.send({app::Command::Volume, {float(size)}}); sim.send({app::Command::Place, {37, 0.1f, -52, 0, 6}});
    app::Input in; in.gas = 0.4f; in.steer = 0.45f; sim.input(in);
    sim.start();
    app::Playhead head; app::Events events;
    double last = app::seconds(), sum = 0; const double from = last;
    int count = 0, still = 0, jump = 0, boxed = 0, was = -1; uint64_t first = 0, step = 0; float worst = 0;
    while (last - from < seconds) {
        std::this_thread::sleep_for(std::chrono::microseconds(8333));
        const double now = app::seconds(), dt = now - last, before = head.at(), at = head.show(sim.beat(), now, dt);
        last = now;
        const app::Sim::View v = sim.look(events, at);
        if (!v.now) continue;
        if (v.now->volume != was) { was = v.now->volume; std::printf("  %.1f s: size %d, step %.1f ms\n", now - from, was, double(v.now->stepMs + v.now->copyMs)); }
        if (now - from < 1) { first = v.now->step; continue; }
        const double way = (at - before) * double(v.now->each) / dt;
        ++count; still += way < 0.3; jump += way > 1.5; boxed += v.now->zoneMs > 0;
        if (v.now->step != step) { step = v.now->step; worst = std::max(worst, v.now->stepMs + v.now->copyMs); sum += double(v.now->stepMs + v.now->copyMs); }
    }
    std::printf("size %d, %d threads: %d pictures, %.1f%% stand still, %.1f%% jump, box in %.0f%%; simulation at %.2f of real time, mean step %.1f ms, worst %.1f\n", size, sim.threads(), count, 100.0 * still / count, 100.0 * jump / count, 100.0 * boxed / count,
                double(step - first) / 60 / (seconds - 1), sum / double(step - first), double(worst));
    return 0;
}

int main(int argc, char** argv) {
    if (argc > 1 && !std::strcmp(argv[1], "live")) return live(argc > 2 ? std::atoi(argv[2]) : 0, argc > 3 ? std::atof(argv[3]) : 20, argc > 4 ? std::atoi(argv[4]) : 1);
    if (argc > 1 && !std::strcmp(argv[1], "pace")) return pace();
    if (argc > 1 && !std::strcmp(argv[1], "volume")) return volume(argc > 2 ? std::atoi(argv[2]) : 0, argc > 3 ? std::atoi(argv[3]) : 900, argc > 4 ? std::atoi(argv[4]) : 1);
    if (argc > 1 && !std::strcmp(argv[1], "pond")) return pond(argc > 2 ? std::atoi(argv[2]) : 0, argc > 3 ? std::atoi(argv[3]) : 600);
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
    std::vector<uint64_t> seen;
    for (int car : {0, 7, 8, 9}) if (steps > 0) {   // with shapes that fit the models: hashes of their own
        uint64_t h[2];
        for (int k = 0; k < 2; ++k) {
            app::Sim sim(k ? (threads ? threads : c.threads) : 1);
            sim.useModels(app::modelLibrary());
            sim.send({app::Command::Car, {float(car)}}); sim.send({app::Command::Reset});   // the yard is built anew, with the models
            sim.send({app::Command::Quality, {0}});
            app::Input in; in.gas = 1; in.steer = 0.1f; sim.input(in);
            sim.step(steps / 2);
            sim.send({app::Command::Blast}); sim.send({app::Command::Crates, {50}}); sim.send({app::Command::Place, {37, 0.1f, -70, 0, 14}});
            sim.step(steps / 2);
            h[k] = sim.hash();
        }
        if (std::find(seen.begin(), seen.end(), h[0]) != seen.end()) { ++bad; std::printf("another car, the same hash: the models are not in the scene\n"); }
        seen.push_back(h[0]);
        bad += h[0] != h[1];
        std::printf("scene with models, %s: %016llx %016llx %s\n", car == 9 ? "buggy" : car == 8 ? "lorry" : car ? "pickup" : "coupe", (unsigned long long)h[0], (unsigned long long)h[1], h[0] == h[1] ? "same" : "DIFFERENT");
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
    if (steps > 0) {   // the box of liquid around the car, in the pond
        uint64_t h[2]; int seen[2] = {};
        for (int k = 0; k < 2; ++k) {
            app::Sim sim(k ? (threads ? threads : c.threads) : 1);
            sim.send({app::Command::Quality, {0}}); sim.send({app::Command::Volume, {1}}); sim.send({app::Command::Place, {37, 0.1f, -52, 0, 8}});
            app::Input in; in.gas = 0.3f; sim.input(in);
            app::Events events;
            for (int i = 0; i < steps; ++i) { sim.step(); seen[k] += sim.look(events).now->zoneMs > 0; }
            h[k] = sim.hash();
        }
        bad += h[0] != h[1] || !seen[0];
        std::printf("volume of water: %016llx %016llx %s, there in %d of %d steps\n", (unsigned long long)h[0], (unsigned long long)h[1], h[0] == h[1] ? "same" : "DIFFERENT", seen[0], steps);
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
    for (const auto& size : b.volume) {
        for (int way = 0; way < 3; ++way) {
            const app::VolumeRow& r = size[way];
            const bool ok = r.print == size[0].print && r.missing == 0;
            bad += !ok;
            std::printf("volume %dx%dx%d, %d threads: %.2f ms, heavy calls %.2f, mesh %.2f; order %.2f, to grid %.2f, bodies %.2f, pressure %.2f, to particles %.2f; %d particles, missing in %d; %08x %s\n", r.cells[0], r.cells[1], r.cells[2], way < 2 ? way + 1 : sim.threads(),
                        double(r.mean), double(r.heavy), double(r.surface), double(r.phase[0]), double(r.phase[1]), double(r.phase[2]), double(r.phase[3]), double(r.phase[4]), r.particles, r.missing, r.print, ok ? "ok" : "WRONG");
        }
    }
    return bad;
}
