// D3 core: the "black box" - a ring of recent snapshots of a simulation, so that a
// moment that went wrong can be replayed. Works with any world that can be copied
// (every D3 Physics world is a plain value: copy = full snapshot).
#pragma once

#include <cstddef>
#include <vector>

namespace d3 {

template <class World>
class BlackBox {
public:
    // Keeps the last `capacity` snapshots, one every `interval` steps.
    explicit BlackBox(size_t capacity, long interval = 1) : cap_(capacity), interval_(interval < 1 ? 1 : interval) {}

    // Call once per step, after the step. `step` must grow.
    void record(const World& w, long step) {
        if (step % interval_ != 0) return;
        if (ring_.size() < cap_) { ring_.push_back({step, w}); return; }
        ring_[next_] = {step, w};
        next_ = (next_ + 1) % cap_;
    }
    // The newest snapshot taken at or before `step`. Returns the step it belongs to, or -1.
    long restore(long step, World& out) const {
        long best = -1;
        const World* found = nullptr;
        for (const Entry& e : ring_)
            if (e.step <= step && e.step > best) { best = e.step; found = &e.world; }
        if (found) out = *found;
        return best;
    }
    long oldest() const {
        long o = -1;
        for (const Entry& e : ring_)
            if (o < 0 || e.step < o) o = e.step;
        return o;
    }
    size_t size() const { return ring_.size(); }

private:
    struct Entry { long step; World world; };
    std::vector<Entry> ring_;
    size_t cap_, next_ = 0;
    long interval_;
};

}  // namespace d3
