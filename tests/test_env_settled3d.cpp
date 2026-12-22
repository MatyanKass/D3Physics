// The settled step of the 3D environment takes no memory from the heap; the kinetic mode gives the
// same bits on every machine and for any number of threads.
#include <atomic>
#include <cstdlib>
#include <new>
#include <optional>

#include "check.h"
#include "d3/core/jobs.h"
#include "d3/physics/d3/environment.h"

static std::atomic<long> gTaken{0};
void* operator new(std::size_t n) { ++gTaken; if (void* p = std::malloc(n ? n : 1)) return p; std::abort(); }
void* operator new(std::size_t n, std::align_val_t a) {
    ++gTaken;
    const std::size_t k = std::size_t(a);
    char* raw = static_cast<char*>(std::malloc(n + k + sizeof(void*)));
    if (!raw) std::abort();
    char* p = raw + sizeof(void*);
    p += (k - reinterpret_cast<std::uintptr_t>(p) % k) % k;
    reinterpret_cast<void**>(p)[-1] = raw;
    return p;
}
void operator delete(void* p) noexcept { std::free(p); }
void operator delete(void* p, std::size_t) noexcept { std::free(p); }
void operator delete(void* p, std::align_val_t) noexcept { if (p) std::free(static_cast<void**>(p)[-1]); }
void operator delete(void* p, std::size_t, std::align_val_t) noexcept { if (p) std::free(static_cast<void**>(p)[-1]); }

using namespace d3;
using namespace d3::phys::dim3;
static const float kDt = 1.0f / 60;

static void furnish(Environment& e) {  // a closed stone room with a burner under a wooden shelf
    e.setSolid({-0.25, -0.25, -0.25}, {4.25, 4.25, 4.25}, kEnvStone);
    e.setSolid({0, 0, 0}, {4, 4, 4}, 0);
    e.setSolid({1, 1, 1}, {3, 1.25, 2}, kEnvWood);
    e.keepActive({0, 0, 0}, {4, 4, 4});
    EnvSource s;
    s.position = {2, 0.25, 1.5};
    s.gas = "CH4";
    s.moles = 0.05f;
    e.addSource(s);
}

static void noAllocations(int threads, bool kinetic, float quality) {
    std::optional<Jobs> jobs;
    if (threads > 1) jobs.emplace(threads);
    EnvParams p;
    p.kinetic = kinetic;
    p.quality = quality;
    Environment e(p);
    e.setJobs(jobs ? &*jobs : nullptr);
    furnish(e);
    // ten seconds: by then the smoke has been in every brick (pages are taken when a gas first gets there)
    for (int i = 0; i < 600; ++i) { if (i < 40) e.ignite({2, 0.5, 1.5}, 0.5f); e.step(kDt); }
    const long before = gTaken;
    int reacting = 0;
    for (int i = 0; i < 120; ++i) { e.step(kDt); reacting = std::max(reacting, e.stats().reactingCells); }
    const long taken = gTaken - before;
    std::printf("%d thread(s)%s, quality %.1f: %ld allocations in 120 steps, up to %d cells react\n", threads, kinetic ? ", kinetic" : "", double(quality), taken, reacting);
    CHECK(taken == 0, "%ld allocations in the settled step", taken);
    CHECK(reacting > 0, "nothing burns: %d", reacting);
}

static uint64_t kineticScene(int threads) {
    Jobs jobs(threads);
    EnvParams p;
    p.kinetic = true;
    Environment e(p);
    e.setJobs(&jobs);
    furnish(e);
    e.addGas({2, 2.5, 2}, 0.8f, "H2", 6, 293.15f);
    e.addGas({2, 1.8, 3}, 0.5f, "CO", 3, 400);
    for (int i = 0; i < 60; ++i) { if (i < 20) e.ignite({2, 0.5, 1.5}, 0.5f); if (i == 30) e.ignite({2, 2.5, 2}, 0.4f); e.step(kDt); }
    return e.stateHash();
}

// The smallest set-up meant for a phone: cells of half a metre, 32 bricks in use, 1500 units of work per
// step. A crate burns in a hut with a door while a gas bottle leaks outside.
static uint64_t phoneScene(int threads) {
    Jobs jobs(threads);
    EnvParams p;
    p.cellSize = 0.5f;
    p.quality = 0;
    p.maxBricks = 128;
    Environment e(p);
    e.setJobs(&jobs);
    e.setSolid({-0.5, -0.5, -0.5}, {4.5, 3.5, 4.5}, kEnvStone);
    e.setSolid({0, 0, 0}, {4, 3, 4}, 0);
    e.setSolid({4, 0, 1}, {4.5, 2, 2.5}, 0);
    e.setSolid({1, 0, 1}, {2, 1, 2}, kEnvWood);
    EnvSource s;
    s.position = {6, 0.5, 2};
    s.gas = "CH4";
    s.moles = 0.5f;
    e.addSource(s);
    const EnvTotals t0 = e.totals();
    float work = 0;
    int bricks = 0;
    size_t bytes = 0;
    for (int i = 0; i < 600; ++i) {
        if (i < 120) e.ignite({2.2, 0.8, 1.5}, 0.8f);
        if (i == 300) e.ignite({6, 1, 2}, 0.8f);
        e.step(kDt);
        work = std::max(work, e.stats().work);
        bricks = std::max(bricks, e.stats().bricks);
        bytes = std::max(bytes, e.memoryBytes());
    }
    const EnvTotals t1 = e.totals();
    if (threads == 1) std::printf("phone: %d bricks, %.2f MB, work %.0f\n", bricks, double(bytes) / 1048576, double(work));
    CHECK(work <= 1500, "work %g", double(work));
    CHECK(bricks <= 32 && bytes < 32 * 80 * 1024, "%d bricks, %.0f KB", bricks, double(bytes) / 1024);
    for (size_t k = 0; k < t0.atoms.size(); ++k) CHECK(t0.atoms[k] == t1.atoms[k], "element %d: %g mol lost", int(k), t0.atoms[k] - t1.atoms[k]);
    return e.stateHash();
}

int main() {
    const uint64_t phone = phoneScene(1);
    for (int t : {2, 4}) CHECK(phoneScene(t) == phone, "%d threads give other bits on a phone", t);
    std::printf("golden phone hash: 0x%016llx\n", static_cast<unsigned long long>(phone));
    CHECK(phone == 0xa411ba41eaa605cbULL, "golden hash changed: 0x%016llx", static_cast<unsigned long long>(phone));
    noAllocations(1, false, 1.0f);
    noAllocations(1, false, 0.5f);
    noAllocations(1, true, 1.0f);
    noAllocations(3, false, 1.0f);
    const uint64_t one = kineticScene(1);
    for (int t : {2, 4}) CHECK(kineticScene(t) == one, "%d threads give other bits", t);
    std::printf("golden kinetic hash: 0x%016llx\n", static_cast<unsigned long long>(one));
    CHECK(one == 0xd3085116714a6d34ULL, "golden hash changed: 0x%016llx", static_cast<unsigned long long>(one));
    return finish("env_settled3d");
}
