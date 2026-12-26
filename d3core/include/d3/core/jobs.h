// D3 core: many short parallel loops inside one simulation step.
//
// parallelFor() of parallel.h wakes sleeping threads through a mutex, which costs tens of
// microseconds: fine for one long job per step, too slow for a solver that needs a hundred
// short ones. Here the workers keep spinning for a moment between loops, so a loop starts
// in about a microsecond, and go to sleep when the step is over. Jobs::Step around a whole step keeps
// them awake through its serial parts too: one wake-up a step instead of one per loop, which on a phone
// costs 20..200 us each.
//
// A loop that is not quicker shared runs on the caller. Both ways are timed while it runs, per place in the
// program and size, and the quicker one is kept (the other is tried again now and then); the results never
// depend on it.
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
#include <functional>
#include <memory>
#include <type_traits>
#include <vector>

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
    // `started` runs first on every new thread (1..threads-1), e.g. to choose its processors or priority.
    Jobs(int threads, const std::function<void(int worker)>& started);
    explicit Jobs(const ExternalJobs& external);
    ~Jobs();
    Jobs(const Jobs&) = delete;
    Jobs& operator=(const Jobs&) = delete;

    int threads() const { return threads_; }

    // Around one step of a simulation: wakes the workers and keeps them from falling asleep in it (for 2 ms
    // without work at most). May be nested. Null or one thread: does nothing.
    class Step {
    public:
        explicit Step(Jobs* j) : j_(j) { if (j_) j_->open(); }
        ~Step() { if (j_) j_->close(); }
        Step(const Step&) = delete;
        Step& operator=(const Step&) = delete;
    private:
        Jobs* j_;
    };

    // Since the start, for tests and tuning.
    struct Stats {
        uint64_t shared = 0;   // loops given to the workers
        uint64_t alone = 0;    // done by the caller because that is quicker
        uint64_t chunks = 0;   // in the shared ones
        uint64_t wakes = 0;    // times that sleeping workers had to be woken
        double waited = 0;     // s the caller had nothing left to do in a loop but the last chunks of others
    };
    Stats stats() const;
    // What was learnt about every kind of loop (place in the program and size), for tuning. Ask between steps.
    struct Loop {
        const char* what = "";     // the name given to chunks() or range()
        int count = 0;             // chunks of the last one
        uint64_t shared = 0, alone = 0;   // runs each way
        float sharedMs = 0, aloneMs = 0;  // a whole loop, as last measured; 0: not known
        float total = 0;           // ms spent in it since the start, on the clock
        bool share = false;        // the choice of the last run that was no trial
    };
    std::vector<Loop> loops() const;

    // fn(chunk, begin, end, worker) over pieces of `grain` items. The pieces do not depend on
    // the number of threads.
    template <class F>
    void chunks(int count, int grain, F&& fn, const char* what = "") {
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
        dispatch(n, call, &ctx, what);
    }
    // fn(begin, end, worker) when the pieces do not matter.
    template <class F>
    void range(int count, int grain, F&& fn, const char* what = "") {
        if (count <= 0) return;
        if (threads_ <= 1 || count <= grain) { fn(0, count, 0); return; }
        chunks(count, grain, [&](int, int b, int e, int w) { fn(b, e, w); }, what);
    }

private:
    void open();
    void close();
    void dispatch(int count, void (*fn)(void*, int, int), void* ctx, const char* what);
    struct Impl;
    std::unique_ptr<Impl> impl_;
    ExternalJobs external_;
    int threads_ = 1;
};

}  // namespace d3
