// Run jobs 0..count-1 on a shared pool of threads and wait for all of them.
// The caller splits work so that jobs touch disjoint data; then the result does not depend on
// the number of threads or on timing. threads <= 1 (or count <= 1): everything on the caller.
#pragma once

#include <functional>

// D3_NO_THREADS: no threads at all (WebAssembly in a plain web page has none).
#if defined(__wasm__) && !defined(_REENTRANT) && !defined(D3_NO_THREADS)
#define D3_NO_THREADS 1
#endif

namespace d3 {

int hardwareThreads();  // at least 1
void parallelFor(int count, int threads, const std::function<void(int)>& job);

}  // namespace d3
