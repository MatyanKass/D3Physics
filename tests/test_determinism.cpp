// Determinism of the water tank.
//   D0: same build, same input -> the same state hash after every step.
//   D3 (cross-platform): the hash after the scenario equals a golden value stored here.
//       Every platform and compiler runs this same test, so if Windows x64, Linux x64 and
//       arm64 all pass, they are bit-identical to each other.
#include <cinttypes>
#include <thread>
#include <vector>

#include <atomic>
#include "check.h"
#include "d3/core/parallel.h"
#include "scenario.h"

using namespace d3;
using namespace d3::phys;

static std::vector<uint64_t> run(int steps) {
    WaterTank t;
    t.init(WaterTankDesc{});
    Rng r(7);
    std::vector<uint64_t> hashes;
    hashes.reserve(size_t(steps));
    for (int i = 0; i < steps; ++i) {
        scenarioStep(t, r, i);
        hashes.push_back(t.stateHash());
    }
    return hashes;
}

int main() {
    const int steps = 1200;
    std::vector<uint64_t> a, b;
    std::thread other([&] { b = run(steps); });
    a = run(steps);
    other.join();
    int firstDiff = -1;
    for (int i = 0; i < steps && firstDiff < 0; ++i)
        if (a[size_t(i)] != b[size_t(i)]) firstDiff = i;
    CHECK(firstDiff < 0, "D0: two runs diverge at step %d", firstDiff);

    // The state must actually change, otherwise equal hashes prove nothing.
    CHECK(a[0] != a[1] && a[100] != a[steps - 1], "hash does not follow the state");

    // reset() returns to the exact initial state, RNG included.
    {
        WaterTank t; t.init(WaterTankDesc{});
        uint64_t h0 = t.stateHash();
        Rng r(7);
        for (int i = 0; i < 300; ++i) scenarioStep(t, r, i);
        t.reset();
        CHECK(t.stateHash() == h0, "reset() does not restore the initial state");
        Rng r2(7);
        for (int i = 0; i < 300; ++i) scenarioStep(t, r2, i);
        CHECK(t.stateHash() == a[299], "a run after reset() differs from a fresh run");
    }

    const uint64_t golden[] = {0x79b722cb43b15388ULL, 0x100b7c5f9386b1f3ULL};
    std::printf("hash after 300 steps:  0x%016" PRIx64 "\nhash after %d steps: 0x%016" PRIx64 "\n", a[299], steps, a[size_t(steps) - 1]);
    CHECK(a[299] == golden[0], "D3: step 300 hash 0x%016" PRIx64 " differs from golden 0x%016" PRIx64, a[299], golden[0]);
    CHECK(a[size_t(steps) - 1] == golden[1], "D3: final hash 0x%016" PRIx64 " differs from golden 0x%016" PRIx64, a[size_t(steps) - 1], golden[1]);
    // The worker pool runs every chunk exactly once, also when short batches of changing size follow
    // each other so closely that a worker wakes after its batch is over (run this one with TSan).
    {
        std::vector<std::atomic<int>> hits(40);
        int wrong = 0;
        for (int batch = 0; batch < 20000; ++batch) {
            const int n = 2 + batch * 7 % 31;
            for (std::atomic<int>& h : hits) h.store(0, std::memory_order_relaxed);
            parallelFor(n, 4, [&](int i) { hits[size_t(i)].fetch_add(1, std::memory_order_relaxed); });
            for (int i = 0; i < int(hits.size()); ++i) wrong += hits[size_t(i)].load(std::memory_order_relaxed) != (i < n ? 1 : 0);
        }
        CHECK(wrong == 0, "%d chunks did not run exactly once", wrong);
    }
    return finish("determinism");
}
