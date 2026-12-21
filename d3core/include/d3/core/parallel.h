// Run jobs 0..count-1 on a shared pool of threads and wait for all of them.
// The caller splits work so that jobs touch disjoint data; then the result does not depend on
// the number of threads or on timing. threads <= 1 (or count <= 1): everything on the caller.
#pragma once

#include <functional>

namespace d3 {

int hardwareThreads();  // at least 1
void parallelFor(int count, int threads, const std::function<void(int)>& job);

}  // namespace d3
