// D3 core: many short parallel loops inside one simulation step.
//
// parallelFor() of parallel.h wakes sleeping threads through a mutex, which costs tens of
// microseconds: fine for one long job per step, too slow for a solver that needs a hundred
// short ones. Here the workers keep spinning for a moment between loops, so a loop starts
// in about a microsecond, and go to sleep when the step is over.
//
// Determinism: chunks() always cuts the work into the same pieces, whatever the number of
// threads. Work that gathers output per chunk and joins it in chunk order gives the same
// result on one thread and on eight.
//
// A loop started from inside a chunk, or from a second thread while the workers are busy, runs on
// the thread that asked for it.
//
// A host engine with its own job system can plug it in with Jobs(ExternalJobs).
#pragma once

#include <cstdint>
#include <memory>
#include <type_traits>

namespace d3 {

struct ExternalJobs {
    // Must call fn(ctx, chunk, worker) for every chunk 0..count-1 and return when all are done.
    // worker is 0..threads-1 and never used by two chunks at the same time.
    void (*run)(void* user, int count, void (*fn)(void* ctx, int chunk, int worker), void* ctx) = nullptr;
    void* user = nullptr;
    int threads = 1;
};

class Jobs {
public:
    explicit Jobs(int threads = 1);  // counts the calling thread; 0 = all cores
    explicit Jobs(const ExternalJobs& external);
    ~Jobs();
    Jobs(const Jobs&) = delete;
    Jobs& operator=(const Jobs&) = delete;

    int threads() const { return threads_; }

    // fn(chunk, begin, end, worker) over pieces of `grain` items. The pieces do not depend on
    // the number of threads.
    template <class F>
    void chunks(int count, int grain, F&& fn) {
        if (count <= 0) return;
        if (grain < 1) grain = 1;
        const int n = (count + grain - 1) / grain;
        struct Ctx { std::remove_reference_t<F>* fn; int count, grain; } ctx{&fn, count, grain};
        auto call = [](void* c, int chunk, int worker) {
            Ctx& x = *static_cast<Ctx*>(c);
            const int b = chunk * x.grain, e = b + x.grain < x.count ? b + x.grain : x.count;
            (*x.fn)(chunk, b, e, worker);
        };
        if (threads_ <= 1 || n == 1) { for (int i = 0; i < n; ++i) call(&ctx, i, 0); return; }
        dispatch(n, call, &ctx);
    }
    // fn(begin, end, worker) when the pieces do not matter.
    template <class F>
    void range(int count, int grain, F&& fn) {
        if (count <= 0) return;
        if (threads_ <= 1 || count <= grain) { fn(0, count, 0); return; }
        chunks(count, grain, [&](int, int b, int e, int w) { fn(b, e, w); });
    }

private:
    void dispatch(int count, void (*fn)(void*, int, int), void* ctx);
    struct Impl;
    std::unique_ptr<Impl> impl_;
    ExternalJobs external_;
    int threads_ = 1;
};

}  // namespace d3
