#include "d3/core/jobs.h"

#include "d3/core/parallel.h"

#if !defined(D3_NO_THREADS)
#include <algorithm>
#include <atomic>
#include <bit>
#include <chrono>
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
Jobs::Jobs(int, const std::function<void(int)>&) {}
void Jobs::open() {}
Jobs::Stats Jobs::stats() const { return {}; }
std::vector<Jobs::Loop> Jobs::loops() const { return {}; }
void Jobs::close() {}
Jobs::Jobs(const ExternalJobs& e) : external_(e), threads_(e.run && e.threads > 1 ? e.threads : 1) {}
Jobs::~Jobs() = default;
void Jobs::dispatch(int count, void (*fn)(void*, int, int), void* ctx, const char*) {
    if (external_.run) { external_.run(external_.user, count, fn, ctx); return; }
    for (int i = 0; i < count; ++i) fn(ctx, i, 0);
}

#else

namespace {
inline void pause() {
#if defined(__SSE2__) || defined(_M_X64)
    _mm_pause();
#elif defined(__aarch64__)
    __asm__ __volatile__("isb");     // waits some tens of cycles like the x86 pause; "yield" does nothing on most cores
#elif defined(__arm__) && !defined(__thumb__)
    __asm__ __volatile__("yield");
#elif defined(__arm__)
    __asm__ __volatile__("dmb ish");
#endif
}
using Clock = std::chrono::steady_clock;
inline int64_t now() { return std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now().time_since_epoch()).count(); }

constexpr int64_t kLinger = 60000;     // ns a worker spins for the next loop outside of a Step,
constexpr int64_t kLingerStep = 2000000;   // and inside of one
constexpr int64_t kPolite = 100000;    // ns of spinning after which it lets others run in between
constexpr float kWorthIt = 5000;       // ns of work in a loop that pay for its start with awake workers,
constexpr float kWorthWaking = 60000;  // and with sleeping ones
constexpr float kGain = 0.9f;          // sharing has to take at most this part of the time alone to be kept
constexpr uint32_t kFirst = 5;         // runs of each way before the first choice: one can be bad luck
constexpr uint32_t kRetry = 128, kTries = 3;   // of so many runs so few go the way not chosen: the load and the clocks change
constexpr float kLongest = 400000;     // ns: a loop that would take longer alone is not tried alone, that would be felt
constexpr float kGrab = 1500;          // ns: chunks shorter than this are taken several at a time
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

    std::atomic<int> grab{1};
    std::atomic<uint64_t> wakes{0}, shared{0}, alone{0}, chunks{0}, waited{0};   // see Stats
    std::atomic<int> steps{0};             // open Steps
    uint32_t alarms = 0;                   // under the mutex, as every change of `sleepers`
    // What a chunk took lately, by the function that runs it and by the size of the loop (powers of two). Two that
    // meet in a slot only guess worse. Sharing is judged by the clock on the wall, start and stragglers included: with
    // busy or slow processors it can lose although the work is long enough.
    struct Cost {
        void (*fn)(void*, int, int) = nullptr;
        const char* what = "";
        int size = 0, count = 0;
        double total = 0;                  // ns
        bool share = false;
        uint32_t runs = 0, sharedRuns = 0, aloneRuns = 0;
        float alone = 0;                   // ns a chunk on the caller
        float shared = 0;                  // ns a chunk of the whole shared loop, 0: not known yet
    };
    Cost costs[512];
    // One bad moment counts at most `most` times the usual: few for the caller alone, for whom being put aside is
    // bad luck; many for a shared loop, where waiting for a straggler is what sharing costs.
    static void learn(float& mean, float ns, float most) { mean = mean > 0 ? mean + (std::min(ns, most * mean) - mean) * (ns < mean ? 0.35f : 0.2f) : ns; }

    static bool hasWork(uint64_t w) { return (w & kField) < ((w >> 20) & kField); }

    // Returns how many chunks it did.
    int take(int worker) {
        uint64_t w = word.load(std::memory_order_acquire);
        while (hasWork(w)) {
            const int first = int(w & kField), left = int((w >> 20) & kField) - first, n = std::min(left, grab.load(std::memory_order_relaxed));
            if (word.compare_exchange_weak(w, w + uint64_t(n), std::memory_order_acq_rel, std::memory_order_acquire)) {
                for (int i = first; i < first + n; ++i) fn(ctx, i, worker);
                remaining.fetch_sub(n, std::memory_order_acq_rel);
                return n;
            }
        }
        return 0;
    }
    void loop(int worker) {
        int spins = 0;
        int64_t since = 0;
        while (!quit.load(std::memory_order_relaxed)) {
            if (take(worker)) { spins = 0; continue; }
            pause();
            if (++spins % 64) continue;
            const int64_t t = now();
            if (spins == 64) { since = t; continue; }
            const int64_t idle = t - since;
            if (idle < (steps.load(std::memory_order_relaxed) > 0 ? kLingerStep : kLinger)) {
                if (idle > kPolite) std::this_thread::yield();
                continue;
            }
            std::unique_lock<std::mutex> l(m);
            sleepers.fetch_add(1, std::memory_order_seq_cst);
            if (hasWork(word.load(std::memory_order_seq_cst))) sleepers.fetch_sub(1, std::memory_order_seq_cst);   // it came just now
            else { const uint32_t heard = alarms; wake.wait(l, [&] { return quit.load() || alarms != heard; }); }
            spins = 0;
        }
    }
    // Whoever wakes them also takes them off the list: it may take long until they run, and one call is enough.
    // False: nobody sleeps.
    bool wakeAll() {
        if (sleepers.load(std::memory_order_seq_cst) == 0) return false;
        std::lock_guard<std::mutex> l(m);
        ++alarms;
        sleepers.store(0, std::memory_order_seq_cst);
        wake.notify_all();
        return true;
    }
};

Jobs::Jobs(int threads) : Jobs(threads, {}) {}
Jobs::Jobs(int threads, const std::function<void(int)>& started) {
    if (threads <= 0) threads = hardwareThreads();
    threads_ = threads > 64 ? 64 : threads;
    if (threads_ <= 1) return;
    impl_ = std::make_unique<Impl>();
    for (int i = 1; i < threads_; ++i) impl_->workers.emplace_back([this, i, started] { if (started) started(i); impl_->loop(i); });
}
void Jobs::open() {
    if (!impl_ || impl_->steps.fetch_add(1, std::memory_order_seq_cst) > 0) return;
    impl_->wakes += impl_->wakeAll();
}
Jobs::Stats Jobs::stats() const { return impl_ ? Stats{impl_->shared, impl_->alone, impl_->chunks, impl_->wakes, double(impl_->waited) * 1e-9} : Stats{}; }
std::vector<Jobs::Loop> Jobs::loops() const {
    std::vector<Loop> out;
    if (impl_) for (const Impl::Cost& c : impl_->costs) if (c.fn) out.push_back({c.what, c.count, c.sharedRuns, c.aloneRuns, c.shared * float(c.count) * 1e-6f, c.alone * float(c.count) * 1e-6f, float(c.total * 1e-6), c.share});
    std::sort(out.begin(), out.end(), [](const Loop& a, const Loop& b) { return a.total > b.total; });
    return out;
}
void Jobs::close() { if (impl_) impl_->steps.fetch_sub(1, std::memory_order_seq_cst); }
Jobs::Jobs(const ExternalJobs& e) : external_(e), threads_(e.run && e.threads > 1 ? e.threads : 1) {}
Jobs::~Jobs() {
    if (!impl_) return;
    { std::lock_guard<std::mutex> l(impl_->m); impl_->quit = true; }
    impl_->wake.notify_all();
    for (std::thread& t : impl_->workers) t.join();
}

void Jobs::dispatch(int count, void (*fn)(void*, int, int), void* ctx, const char* what) {
    if (external_.run) { external_.run(external_.user, count, fn, ctx); return; }
    Impl& s = *impl_;
    // more chunks than the word can hold (never in practice): run them here
    constexpr int kMax = int(Impl::kField) - 1;
    // called from inside a chunk, or by a second thread that shares this object: the workers are taken
    if (count > kMax || s.busy.exchange(true, std::memory_order_acquire)) { for (int i = 0; i < count; ++i) fn(ctx, i, 0); return; }
    const int size = std::bit_width(unsigned(count));
    Impl::Cost& cost = s.costs[((reinterpret_cast<uintptr_t>(fn) >> 4) + uintptr_t(size)) * 0x9E3779B97F4A7C15u >> 55];
    if (cost.fn != fn || cost.size != size) { cost = {}; cost.fn = fn; cost.size = size; }
    cost.what = what; cost.count = count;
    const float whole = cost.alone > 0 ? cost.alone * float(count) : 1e9f;
    const bool asleep = s.sleepers.load(std::memory_order_relaxed) == threads_ - 1;
    const bool again = ++cost.runs % kRetry < kTries;
    bool share = whole >= (asleep ? kWorthWaking : kWorthIt);
    if (share && cost.sharedRuns >= kFirst) {
        const bool better = cost.shared < kGain * cost.alone, tryAlone = whole < kLongest;
        cost.share = better || !tryAlone;
        if (tryAlone && cost.aloneRuns < kFirst) share = false;
        else share = better ? !(again && tryAlone) : again;
    }
    const int64_t t0 = now();
    if (!share) {
        s.alone.fetch_add(1, std::memory_order_relaxed);
        for (int i = 0; i < count; ++i) fn(ctx, i, 0);
        const int64_t took = now() - t0;
        cost.total += double(took);
        Impl::learn(cost.alone, float(took) / float(count), 4);
        ++cost.aloneRuns;
        s.busy.store(false, std::memory_order_release);
        return;
    }
    s.shared.fetch_add(1, std::memory_order_relaxed); s.chunks.fetch_add(uint64_t(count), std::memory_order_relaxed);
    s.fn = fn; s.ctx = ctx;
    s.grab.store(cost.alone > 0 ? std::clamp(int(kGrab / std::max(cost.alone, 1.0f)), 1, std::max(1, count / (2 * threads_))) : 1, std::memory_order_relaxed);
    s.remaining.store(count, std::memory_order_relaxed);
    s.batch = (s.batch + 1) & 0xFFFFFF;
    s.word.store((s.batch << 40) | (uint64_t(count) << 20), std::memory_order_seq_cst);
    const bool woke = s.wakeAll();
    s.wakes += woke;
    int mine = 0;
    while (const int n = s.take(0)) mine += n;
    const int64_t t1 = now();
    for (int spins = 0; s.remaining.load(std::memory_order_acquire) != 0;) {
        pause();
        if (++spins % 64 == 0 && now() - t1 > kPolite) std::this_thread::yield();
    }
    // The caller's own chunks tell roughly what it would be alone, where that is not tried.
    if (mine > 0 && (cost.alone <= 0 || whole >= kLongest)) Impl::learn(cost.alone, float(t1 - t0) / float(mine), 4);
    const int64_t end = now(), took = end - t0;
    s.waited.fetch_add(uint64_t(end - t1), std::memory_order_relaxed);
    cost.total += double(took);
    const float ns = float(took) / float(count);   // a wake-up belongs to the step, not to this loop; good news counts anyway
    if (!woke || ns < cost.shared) { Impl::learn(cost.shared, ns, 30); ++cost.sharedRuns; }
    s.busy.store(false, std::memory_order_release);
}

#endif

}  // namespace d3
