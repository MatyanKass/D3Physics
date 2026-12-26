// Jobs: every chunk runs exactly once, whatever sleeps, nests or competes.
#include <atomic>
#include <chrono>
#include <string>
#include <thread>
#include <vector>

#include "check.h"
#include "d3/core/jobs.h"

using namespace d3;

int main() {
    for (int threads : {1, 2, 4, 7}) {
        std::atomic<int> started{0};
        Jobs jobs(threads, [&](int worker) { if (worker > 0 && worker < threads) ++started; });
        uint32_t seed = 5;
        auto rnd = [&](int n) { seed = seed * 1664525u + 1013904223u; return int((seed >> 8) % uint32_t(n)); };
        std::vector<int> hit;
        long wrong = 0, workers = 0;
        auto loop = [&](int count, int grain, int work) {
            hit.assign(size_t(count), 0);
            std::atomic<int> outside{0};
            jobs.chunks(count, grain, [&](int chunk, int b, int e, int w) {
                if (b != chunk * grain || w < 0 || w >= threads) ++outside;
                volatile float x = 1;
                for (int i = b; i < e; ++i) { ++hit[size_t(i)]; for (int k = 0; k < work; ++k) x = x * 1.0001f; }
            });
            workers += outside;
            for (int h : hit) wrong += h != 1;
        };
        for (int round = 0; round < 60; ++round) {
            Jobs::Step awake(round % 3 ? &jobs : nullptr);
            for (int i = 0; i < 40; ++i) loop(1 + rnd(900), 1 + rnd(40), rnd(3) ? rnd(8) : rnd(300));
            if (round % 7 == 0) std::this_thread::sleep_for(std::chrono::milliseconds(3));   // they fall asleep, inside of a step as well
        }
        CHECK(wrong == 0, "%ld items not run exactly once, %d threads", wrong, threads);
        CHECK(workers == 0, "%ld chunks with a wrong range or worker", workers);
        // a loop inside a chunk, and a second thread with loops of its own
        std::atomic<long> sum{0};
        std::thread other([&] { for (int k = 0; k < 300; ++k) { Jobs::Step awake(&jobs); jobs.chunks(64, 4, [&](int, int b, int e, int) { sum += e - b; }); } });
        for (int k = 0; k < 300; ++k) {
            Jobs::Step awake(&jobs);
            jobs.chunks(16, 1, [&](int, int, int, int) { jobs.chunks(8, 2, [&](int, int b, int e, int) { sum += e - b; }); });
        }
        other.join();
        CHECK(sum == 300 * 64 + 300 * 16 * 8, "%ld", sum.load());
        CHECK(started == jobs.threads() - 1, "%d", started.load());
        // the quicker way wins: slow helpers lose, chunks that only wait gain
        if (jobs.threads() > 1) {
            auto wait = [](int us) { std::this_thread::sleep_for(std::chrono::microseconds(us)); };
            auto until = [](std::chrono::microseconds t) { const auto end = std::chrono::steady_clock::now() + t; while (std::chrono::steady_clock::now() < end) {} };
            Jobs::Step awake(&jobs);
            const Jobs::Stats a = jobs.stats();
            // Slow helpers. Where they come too late to take a chunk, sharing costs nothing and may stay: what counts is how often they were waited for.
            int waited = 0;
            for (int k = 0; k < 300; ++k) {
                std::atomic<bool> helped{false};
                jobs.chunks(32, 1, [&](int, int, int, int w) { until(std::chrono::microseconds(2)); if (w > 0) { helped = true; wait(2000); } });
                waited += helped;
            }
            const Jobs::Stats b = jobs.stats();
            for (int k = 0; k < 40; ++k) jobs.chunks(8, 1, [&](int, int, int, int) { wait(2000); });
            const Jobs::Stats c = jobs.stats();
            CHECK(waited < 60, "waited for slow helpers in %d of 300 loops, %d alone", waited, int(b.alone - a.alone));
            CHECK(c.shared - b.shared > 30, "%d of 40 shared", int(c.shared - b.shared));
        }
        // what is known about a kind of loop
        for (int i = 0; i < 30; ++i) jobs.chunks(8, 1, [](int, int, int, int) { const auto end = std::chrono::steady_clock::now() + std::chrono::microseconds(20); while (std::chrono::steady_clock::now() < end) {} }, "named");
        if (jobs.threads() > 1) {
            int found = 0;
            for (const Jobs::Loop& l : jobs.loops()) if (std::string(l.what) == "named") { ++found; CHECK(l.count == 8 && l.shared + l.alone == 30 && l.total >= l.aloneMs, "%d chunks, %d + %d", l.count, int(l.shared), int(l.alone)); }
            CHECK(found == 1, "%d", found);
        }
        // many short loops in one step need one wake-up, not one each
        if (jobs.threads() > 1) {
            std::this_thread::sleep_for(std::chrono::milliseconds(20));
            const Jobs::Stats before = jobs.stats();
            Jobs::Step awake(&jobs);
            for (int i = 0; i < 200; ++i) loop(400, 10, 40);
            CHECK(jobs.stats().wakes - before.wakes < 100, "%d", int(jobs.stats().wakes - before.wakes));
            CHECK(jobs.stats().shared + jobs.stats().alone - before.shared - before.alone == 200, "%d", int(jobs.stats().shared));
        }
    }
    return finish("jobs3d");
}
