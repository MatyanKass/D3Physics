#include "d3/core/parallel.h"

#if !defined(D3_NO_THREADS)
#include <atomic>
#include <condition_variable>
#include <mutex>
#include <thread>
#include <vector>
#endif

namespace d3 {

#if defined(D3_NO_THREADS)

int hardwareThreads() { return 1; }
void parallelFor(int count, int, const std::function<void(int)>& job) {
    for (int i = 0; i < count; ++i) job(i);
}

#else

int hardwareThreads() {
    unsigned n = std::thread::hardware_concurrency();
    return n == 0 ? 1 : int(n);
}

namespace {

// One batch at a time (callers queue on `gate`). Workers sleep between batches.
class Pool {
public:
    ~Pool() {
        { std::lock_guard<std::mutex> l(m_); quit_ = true; }
        wake_.notify_all();
        for (std::thread& t : workers_) t.join();
    }
    void run(int count, int threads, const std::function<void(int)>& job) {
        std::lock_guard<std::mutex> one(gate_);
        const int helpers = threads - 1;
        {
            std::lock_guard<std::mutex> l(m_);
            while (int(workers_.size()) < helpers) workers_.emplace_back([this] { work(); });
            job_ = &job; count_ = count; next_.store(0); pending_ = count; ++batch_; allowed_ = helpers;
        }
        wake_.notify_all();
        drain();
        std::unique_lock<std::mutex> l(m_);
        done_.wait(l, [this] { return pending_ == 0 && busy_ == 0; });
        job_ = nullptr;
        allowed_ = 0;  // a worker that wakes only now must not join: it would read the next batch while it is being set up
    }

private:
    void drain() {
        for (;;) {
            int i = next_.fetch_add(1);
            if (i >= count_) return;
            (*job_)(i);
            std::lock_guard<std::mutex> l(m_);
            if (--pending_ == 0) done_.notify_all();
        }
    }
    void work() {
        unsigned long seen = 0;
        for (;;) {
            {
                std::unique_lock<std::mutex> l(m_);
                wake_.wait(l, [&] { return quit_ || (batch_ != seen && allowed_ > 0); });
                if (quit_) return;
                seen = batch_; --allowed_; ++busy_;
            }
            drain();
            std::lock_guard<std::mutex> l(m_);
            if (--busy_ == 0) done_.notify_all();
        }
    }
    std::mutex gate_, m_;
    std::condition_variable wake_, done_;
    std::vector<std::thread> workers_;
    const std::function<void(int)>* job_ = nullptr;
    std::atomic<int> next_{0};
    int count_ = 0, pending_ = 0, allowed_ = 0, busy_ = 0;
    unsigned long batch_ = 0;
    bool quit_ = false;
};

}  // namespace

void parallelFor(int count, int threads, const std::function<void(int)>& job) {
    if (count <= 0) return;
    if (threads > count) threads = count;
    if (threads <= 1) { for (int i = 0; i < count; ++i) job(i); return; }
    static Pool pool;
    pool.run(count, threads, job);
}

#endif

}  // namespace d3
