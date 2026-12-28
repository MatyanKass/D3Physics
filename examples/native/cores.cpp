#include "sim.h"

#include <algorithm>
#include <bit>
#include <cstdio>
#include <vector>

#if defined(__linux__)
#include <sched.h>
#include <sys/resource.h>
#include <sys/syscall.h>
#include <time.h>
#include <unistd.h>
#if defined(__ANDROID__)
#include <dlfcn.h>
#endif
#elif defined(_WIN32)
#define WIN32_LEAN_AND_MEAN
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#include <psapi.h>
#undef near
#undef far
#endif

namespace app {

// Big cores: at least half as fast as the best one. One of them is left for drawing; more than four threads gain
// little in scenes of this size.
Cores findCores() {
    Cores c;
    c.all = std::max(1u, std::thread::hardware_concurrency());
    std::vector<long> speed;
#if defined(__linux__)
    for (int i = 0; i < 64; ++i) {
        long v = 0;
        for (const char* what : {"cpu_capacity", "cpufreq/cpuinfo_max_freq"}) {
            char path[128];
            std::snprintf(path, sizeof path, "/sys/devices/system/cpu/cpu%d/%s", i, what);
            if (FILE* f = std::fopen(path, "r")) { if (std::fscanf(f, "%ld", &v) != 1) v = 0; std::fclose(f); }
            if (v > 0) break;
        }
        if (v <= 0) break;
        speed.push_back(v);
    }
    if (int(speed.size()) < c.all) speed.clear();
#endif
    c.big = c.all;
    if (!speed.empty()) {
        c.all = int(speed.size());
        const long best = *std::max_element(speed.begin(), speed.end());
        uint64_t mask = 0;
        c.big = 0;
        for (size_t i = 0; i < speed.size(); ++i) if (2 * speed[i] >= best) { ++c.big; mask |= uint64_t(1) << i; }
        if (c.big < c.all && c.big >= 3) c.mask = mask;   // with one or two big ones the small ones have to help
    }
#if defined(__linux__)
    for (int i = 0; i < c.all && i < 64 && !speed.empty(); ++i) {   // groups: "0 1 2 3 4 5"
        char path[128];
        std::snprintf(path, sizeof path, "/sys/devices/system/cpu/cpu%d/cpufreq/related_cpus", i);
        uint64_t group = 0;
        if (FILE* f = std::fopen(path, "r")) { int k; while (std::fscanf(f, "%d", &k) == 1) if (k >= 0 && k < 64) group |= uint64_t(1) << k; std::fclose(f); }
        if (2 * speed[size_t(i)] >= *std::max_element(speed.begin(), speed.end()) && std::popcount(group) > std::popcount(c.near)) c.near = group;
    }
    if (std::popcount(c.near) >= c.all || std::popcount(c.near) < 3) c.near = 0;
#endif
    c.threads = std::clamp(c.big - 1, std::min(2, c.all), 4);
    char t[64];
    std::snprintf(t, sizeof t, "%d/%d", c.big, c.all);
    c.text = t;
    if (c.near) c.text += ", рядом " + std::to_string(std::popcount(c.near));
    return c;
}

void raisePriority(int nice) {
#if defined(__linux__)
    setpriority(PRIO_PROCESS, id_t(syscall(SYS_gettid)), nice);   // Android allows it, others may refuse
#elif defined(_WIN32)
    SetThreadPriority(GetCurrentThread(), nice < -6 ? THREAD_PRIORITY_HIGHEST : THREAD_PRIORITY_ABOVE_NORMAL);
#endif
}

int threadId() {
#if defined(__linux__)
    return int(syscall(SYS_gettid));
#else
    return 0;
#endif
}
void keepOn(const std::vector<int>& threads, uint64_t mask) {
#if defined(__linux__)
    cpu_set_t set; CPU_ZERO(&set);
    for (int i = 0; i < 64; ++i) if (!mask || (mask >> i & 1)) CPU_SET(i, &set);
    for (int t : threads) sched_setaffinity(t, sizeof set, &set);
#else
    (void)threads; (void)mask;
#endif
}
float fastestNow() {
    long best = 0;
#if defined(__linux__)
    for (int i = 0; i < 64; ++i) {
        char path[128];
        std::snprintf(path, sizeof path, "/sys/devices/system/cpu/cpu%d/cpufreq/scaling_cur_freq", i);
        FILE* f = std::fopen(path, "r");
        if (!f) break;
        long v = 0;
        if (std::fscanf(f, "%ld", &v) == 1) best = std::max(best, v);
        std::fclose(f);
    }
#endif
    return float(best) * 1e-6f;   // kHz
}
double threadCpu(double* kernel) {
#if defined(_WIN32)
    FILETIME a, b, k, u;
    if (!GetThreadTimes(GetCurrentThread(), &a, &b, &k, &u)) return 0;
    auto s = [](FILETIME t) { return double((uint64_t(t.dwHighDateTime) << 32) | t.dwLowDateTime) * 1e-7; };
    if (kernel) *kernel = s(k);
    return s(k) + s(u);
#else
#if defined(__linux__)
    if (kernel) { rusage u; getrusage(RUSAGE_THREAD, &u); *kernel = double(u.ru_stime.tv_sec) + double(u.ru_stime.tv_usec) * 1e-6; }
#else
    if (kernel) *kernel = 0;
#endif
    timespec t; clock_gettime(CLOCK_THREAD_CPUTIME_ID, &t);
    return double(t.tv_sec) + double(t.tv_nsec) * 1e-9;
#endif
}
uint64_t pageFaults() {
#if defined(_WIN32)
    PROCESS_MEMORY_COUNTERS m{};
    return K32GetProcessMemoryInfo(GetCurrentProcess(), &m, sizeof m) ? m.PageFaultCount : 0;
#elif defined(__linux__)
    rusage u; getrusage(RUSAGE_SELF, &u);
    return uint64_t(u.ru_minflt) + uint64_t(u.ru_majflt);
#else
    return 0;
#endif
}

#if defined(__ANDROID__)
namespace {
// By the names and types of the NDK documentation (developer.android.com/ndk/reference/group/a-performance-hint): sessions
// from Android 13 on, setPreferPowerEfficiency from 15, notifyWorkloadIncrease and isFeatureSupported from 16.
struct HintApi {
    void* (*manager)() = nullptr;
    void* (*create)(void*, const int32_t*, size_t, int64_t) = nullptr;
    int (*report)(void*, int64_t) = nullptr;
    void (*close)(void*) = nullptr;
    int (*efficient)(void*, bool) = nullptr;
    int (*increase)(void*, bool, bool, const char*) = nullptr;
    bool (*supported)(int) = nullptr;
    HintApi() {
        auto get = [](auto& f, const char* n) { f = reinterpret_cast<std::remove_reference_t<decltype(f)>>(dlsym(RTLD_DEFAULT, n)); };
        get(manager, "APerformanceHint_getManager"); get(create, "APerformanceHint_createSession");
        get(report, "APerformanceHint_reportActualWorkDuration"); get(close, "APerformanceHint_closeSession");
        get(efficient, "APerformanceHint_setPreferPowerEfficiency"); get(increase, "APerformanceHint_notifyWorkloadIncrease"); get(supported, "APerformanceHint_isFeatureSupported");
    }
    bool ok() const { return manager && create && report && close; }
};
const HintApi& hintApi() { static const HintApi a; return a; }
}  // namespace
WorkHint::~WorkHint() { if (session_) hintApi().close(session_); }
void WorkHint::make(const std::vector<int>& threads, double target) {
    const HintApi& a = hintApi();
    if (asked_.exchange(1) || !a.ok()) return;
    std::vector<int32_t> t(threads.begin(), threads.end());
    if (void* m = a.manager()) session_ = a.create(m, t.data(), t.size(), int64_t(target * 1e9));
    if (session_ && a.efficient) efficient_ = a.efficient(session_, false);
    if (session_) asked_ = 2;
}
void WorkHint::report(double took) {
    if (!session_ || !(took > 0)) return;
    ++sent_;
    if (const int e = hintApi().report(session_, int64_t(took * 1e9))) { ++failed_; error_ = e; }
}
void WorkHint::more(const char* why) { if (session_ && hintApi().increase && hintApi().increase(session_, true, false, why) == 0) ++notes_; }
std::string WorkHint::state() const {
    if (asked_ < 2) return hintApi().ok() ? "не дали" : "нет";
    std::string s = "есть, отчётов " + std::to_string(sent_);
    if (hintApi().supported && !hintApi().supported(0)) s += ", но телефон их не поддерживает";   // APERF_HINT_SESSIONS
    if (failed_) s += ", отказов " + std::to_string(failed_) + " (" + std::to_string(error_) + ")";
    s += efficient_ == 0 ? ", бережливость снята" : "";
    if (hintApi().increase) s += ", предупреждений " + std::to_string(notes_);
    return s;
}
#else
WorkHint::~WorkHint() = default;
void WorkHint::make(const std::vector<int>&, double) {}
void WorkHint::report(double) {}
void WorkHint::more(const char*) {}
std::string WorkHint::state() const { return "нет"; }
#endif

}  // namespace app
