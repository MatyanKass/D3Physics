// Minimal test harness shared by all D3Physics tests: no framework, plain executables.
#pragma once

#include <cstdio>

static int g_fails = 0;
static int g_checks = 0;
#define CHECK(c, ...) \
    do { \
        ++g_checks; \
        if (!(c)) { \
            ++g_fails; \
            std::printf("FAIL %s:%d: ", __FILE__, __LINE__); \
            std::printf(__VA_ARGS__); \
            std::printf("\n"); \
        } \
    } while (0)

static inline int finish(const char* name) {
    if (g_fails) std::printf("%s: %d of %d FAILED\n", name, g_fails, g_checks);
    else std::printf("%s: all %d passed\n", name, g_checks);
    return g_fails ? 1 : 0;
}
