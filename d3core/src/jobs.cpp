#include "d3/core/jobs.h"

#include "d3/core/parallel.h"

#if !defined(D3_NO_THREADS)
#include <atomic>
#include <condition_variable>
#include <mutex>
#include <thread>
#include <vector>
#if defined(__SSE2__) || defined(_M_X64)
#include <emmintrin.h>
#endif
#endif

namespace d3 {

#if defined(D3_NO_THREADS)

struct Jobs::Impl {};
Jobs::Jobs(int) {}
Jobs::Jobs(const ExternalJobs& e) : external_(e), threads_(e.run && e.threads > 1 ? e.threads : 1) {}
Jobs::~Jobs() = default;
void Jobs::dispatch(int count, void (*fn)(void*, int, int), void* ctx) {
    if (external_.run) { external_.run(external_.user, count, fn, ctx); return; }
    for (int i = 0; i < count; ++i) fn(ctx, i, 0);
}

#else

namespace {
inline void pause() {
#if defined(__SSE2__) || defined(_M_X64)
    _mm_pause();
#elif defined(__aarch64__)
    __asm__ __volatile__("yield");
#endif
}
}  // namespace

// The whole hand-over goes through one 64-bit word: [batch : 24][count : 20][next : 20].
// A worker takes a chunk with compare-and-swap; if that succeeds, the batch cannot finish
// before this chunk is done, so the job fields it reads afterwards belong to this batch.
struct Jobs::Impl {
    static constexpr uint64_t kField = (1u << 20) - 1;
    alignas(64) std::atomic<uint64_t> word{0};
    alignas(64) std::atomic<int> remaining{0};
    alignas(64) std::atomic<int> sleepers{0};
    std::atomic<bool> quit{false};
    std::atomic<bool> busy{false};
    void (*fn)(void*, int, int) = nullptr;
    void* ctx = nullptr;
    uint64_t batch = 0;
    std::mutex m;
    std::condition_variable wake;
    std::vector<std::thread> workers;

    static bool hasWork(uint64_t w) { return (w & kField) < ((w >> 20) & kField); }

    bool takeOne(int worker) {
        uint64_t w = word.load(std::memory_order_acquire);
        while (hasWork(w)) {
            if (word.compare_exchange_weak(w, w + 1, std::memory_order_acq_rel, std::memory_order_acquire)) {
                fn(ctx, int(w & kField), worker);
                remaining.fetch_sub(1, std::memory_order_acq_rel);
                return true;
            }
        }
        return false;
    }
    void loop(int worker) {
        int idle = 0;
        while (!quit.load(std::memory_order_relaxed)) {
            if (takeOne(worker)) { idle = 0; continue; }
            if (++idle < 4000) { pause(); continue; }          // ~50..100 us: the gaps inside a step
            if (idle < 4020) { std::this_thread::yield(); continue; }
            std::unique_lock<std::mutex> l(m);
            sleepers.fetch_add(1, std::memory_order_seq_cst);
            wake.wait(l, [&] { return quit.load() || hasWork(word.load(std::memory_order_seq_cst)); });
            sleepers.fetch_sub(1, std::memory_order_seq_cst);
            idle = 0;
        }
    }
};

Jobs::Jobs(int threads) {
    if (threads <= 0) threads = hardwareThreads();
    threads_ = threads > 64 ? 64 : threads;
    if (threads_ <= 1) return;
    impl_ = std::make_unique<Impl>();
    for (int i = 1; i < threads_; ++i) impl_->workers.emplace_back([this, i] { impl_->loop(i); });
}
Jobs::Jobs(const ExternalJobs& e) : external_(e), threads_(e.run && e.threads > 1 ? e.threads : 1) {}
Jobs::~Jobs() {
    if (!impl_) return;
    { std::lock_guard<std::mutex> l(impl_->m); impl_->quit = true; }
    impl_->wake.notify_all();
    for (std::thread& t : impl_->workers) t.join();
}

void Jobs::dispatch(int count, void (*fn)(void*, int, int), void* ctx) {
    if (external_.run) { external_.run(external_.user, count, fn, ctx); return; }
    Impl& s = *impl_;
    // more chunks than the word can hold (never in practice): run them here
    constexpr int kMax = int(Impl::kField) - 1;
    // called from inside a chunk, or by a second thread that shares this object: the workers are taken
    if (count > kMax || s.busy.exchange(true, std::memory_order_acquire)) { for (int i = 0; i < count; ++i) fn(ctx, i, 0); return; }
    s.fn = fn; s.ctx = ctx;
    s.remaining.store(count, std::memory_order_relaxed);
    s.batch = (s.batch + 1) & 0xFFFFFF;
    s.word.store((s.batch << 40) | (uint64_t(count) << 20), std::memory_order_seq_cst);
    if (s.sleepers.load(std::memory_order_seq_cst) > 0) {
        std::lock_guard<std::mutex> l(s.m);
        s.wake.notify_all();
    }
    while (s.takeOne(0)) {}
    int spins = 0;
    while (s.remaining.load(std::memory_order_acquire) != 0) {
        if (++spins < 2000) pause(); else std::this_thread::yield();
    }
    s.busy.store(false, std::memory_order_release);
}

#endif

}  // namespace d3
