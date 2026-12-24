#include "sim.h"

#include <algorithm>
#include <cstdio>
#include <vector>

#if defined(__linux__)
#include <sched.h>
#include <sys/resource.h>
#include <sys/syscall.h>
#include <unistd.h>
#elif defined(_WIN32)
#define WIN32_LEAN_AND_MEAN
#define NOMINMAX
#include <windows.h>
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
    c.threads = std::clamp(c.big - 1, std::min(2, c.all), 4);
    char t[64];
    std::snprintf(t, sizeof t, "%d/%d", c.big, c.all);
    c.text = t;
    return c;
}

void raisePriority(int nice) {
#if defined(__linux__)
    setpriority(PRIO_PROCESS, id_t(syscall(SYS_gettid)), nice);   // Android allows it, others may refuse
#elif defined(_WIN32)
    SetThreadPriority(GetCurrentThread(), nice < -6 ? THREAD_PRIORITY_HIGHEST : THREAD_PRIORITY_ABOVE_NORMAL);
#endif
}

}  // namespace app
