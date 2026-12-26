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
double threadCpu() {
#if defined(_WIN32)
    FILETIME a, b, k, u;
    if (!GetThreadTimes(GetCurrentThread(), &a, &b, &k, &u)) return 0;
    auto s = [](FILETIME t) { return double((uint64_t(t.dwHighDateTime) << 32) | t.dwLowDateTime) * 1e-7; };
    return s(k) + s(u);
#else
    timespec t; clock_gettime(CLOCK_THREAD_CPUTIME_ID, &t);
    return double(t.tv_sec) + double(t.tv_nsec) * 1e-9;
#endif
}

#if defined(__ANDROID__)
namespace {
struct HintApi {   // by the names and types of the NDK documentation, there from API 33 on
    void* (*manager)() = nullptr;
    void* (*create)(void*, const int32_t*, size_t, int64_t) = nullptr;
    int (*report)(void*, int64_t) = nullptr;
    void (*close)(void*) = nullptr;
    HintApi() {
        auto get = [](auto& f, const char* n) { f = reinterpret_cast<std::remove_reference_t<decltype(f)>>(dlsym(RTLD_DEFAULT, n)); };
        get(manager, "APerformanceHint_getManager"); get(create, "APerformanceHint_createSession");
        get(report, "APerformanceHint_reportActualWorkDuration"); get(close, "APerformanceHint_closeSession");
    }
    bool ok() const { return manager && create && report && close; }
};
const HintApi& hintApi() { static const HintApi a; return a; }
}  // namespace
WorkHint::~WorkHint() { if (session_) hintApi().close(session_); }
void WorkHint::make(const std::vector<int>& threads, double target) {
    const HintApi& a = hintApi();
    if (session_ || !a.ok()) return;
    std::vector<int32_t> t(threads.begin(), threads.end());
    if (void* m = a.manager()) session_ = a.create(m, t.data(), t.size(), int64_t(target * 1e9));
}
void WorkHint::report(double took) { if (session_ && took > 0) hintApi().report(session_, int64_t(took * 1e9)); }
#else
WorkHint::~WorkHint() = default;
void WorkHint::make(const std::vector<int>&, double) {}
void WorkHint::report(double) {}
#endif

}  // namespace app
