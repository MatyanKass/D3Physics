// Which moment of the simulation a picture shows. The simulation takes steps of a fixed size at its own pace; pictures come
// at the pace of the display. The playhead runs behind the newest step, far enough that the next one is there in time, at
// the speed the simulation really has. A late step or a slow device bends that speed; it never makes the picture stop
// and jump.
#pragma once
#include <algorithm>
#include <cmath>
#include <cstdint>

namespace app {

// What the simulation tells about its pace. One value for a step, made when it is ready.
struct Beat {
    uint64_t step = 0;       // number of the newest step
    double due = 0;          // s, when it should have begun
    double each = 1 / 60.0;  // s between steps when all goes well
    double slack = 0;        // s after `due` within which the steps of the last seconds were ready
    double stretch = 1;      // how much longer than `each` the steps are apart, 1: real time
    int era = 0;             // another number: another scene

    // Next step: due and ready at these times.
    void next(double dueNow, double ready, double eachNow, int eraNow) {
        const double gap = step ? std::clamp((dueNow - due) / eachNow, 1.0, 4.0) : 1.0, late = std::clamp(ready - dueNow, 0.0, 4 * eachNow);
        stretch += (gap - stretch) * (gap > stretch ? 0.25 : 0.05);
        if (stretch < 1.002) stretch = 1;
        slack = std::max(late, slack + (late - slack) * 0.01);   // up at once, down in seconds
        ++step; due = dueNow; each = eachNow; era = eraNow;
    }
};

// When a step may begin. Up to half a step of delay is caught up with, so that dear and cheap steps in turn keep real time;
// what is more is dropped: the simulation runs slower instead of piling up steps.
inline double beginOf(double due, double now, double each) { return std::max(due, now - 0.5 * each); }

class Playhead {
public:
    static constexpr int kSteps = 4;   // so many of the newest steps must be kept to be shown
    // The moment to show at `now`, `dt` after the last picture, in steps; between beat.step - kSteps + 1 and beat.step.
    double show(const Beat& b, double now, double dt) {
        const double speed = 1 / (b.each * b.stretch), wait = b.each * b.stretch + std::min(b.slack + 0.003, 1.5 * b.each * b.stretch);
        const double aim = double(b.step) + (now - b.due - wait) * speed;
        if (b.era != era_ || std::fabs(aim - at_) > 4) at_ = aim;   // another scene, or it has been standing still
        else {
            const double way = dt * speed, off = std::clamp(aim - at_ - way, -1.0, 1.0);
            at_ += way * (1 + (off < 0 ? 0.6 : 0.2) * off);   // slower at once when steps begin to take longer, and back unseen
        }
        era_ = b.era;
        at_ = std::clamp(at_, double(b.step) - (kSteps - 1), double(b.step));
        return at_;
    }
    double at() const { return at_; }

private:
    double at_ = -1e9;
    int era_ = -1;
};

// How large the box of liquid may be so that steps stay cheap enough: it goes down a size, or away, before the pictures or
// the other parts suffer. It comes back when what it cost fits again, and after every relapse it waits longer.
class VolumeGuard {
public:
    static constexpr int kSizes = 3;   // 0: no box
    // After every step: the size asked for, what the whole step took, and its length, in ms. Returns the size to use.
    int next(int asked, double took, double each) {
        if (asked != asked_) { asked_ = size_ = std::clamp(asked, 0, kSizes - 1); over_ = back_ = 0; mean_ = std::min(mean_, 0.5 * each); wait_ = 8; std::fill(need_, need_ + kSizes, 0.0); }
        const double dt = each * 1e-3;
        mean_ += (took - mean_) * 0.06;           // about 0.3 s: over dear and cheap steps in turn
        for (double& n : need_) n *= 1 - dt / 120; // a device cools down, a scene gets empty
        back_ += dt;
        over_ = back_ > 1 && mean_ > 0.8 * each ? over_ + dt : 0;   // the last change needs a moment to show
        if (size_ > 0 && over_ > 0.25) {
            need_[size_] = mean_;
            if (back_ < 30 && rose_) wait_ = std::min(2 * wait_, 240.0);
            --size_; over_ = 0; back_ = 0; rose_ = false; mean_ = std::min(mean_, 0.6 * each);
        } else if (size_ < asked_ && back_ > wait_ && mean_ < 0.45 * each && need_[size_ + 1] < 0.72 * each) { ++size_; back_ = 0; rose_ = true; }
        return size_;
    }
    int size() const { return size_; }
    double mean() const { return mean_; }

private:
    int asked_ = -1, size_ = 0;
    double mean_ = 0, over_ = 0, back_ = 0, wait_ = 8, need_[kSizes] = {};
    bool rose_ = false;
};

// How fine live fire may be, by what it alone costs the card: it goes down a size, at last to films, before the picture gets
// slow, and comes back when what it cost up there is known to fit, or after a time that doubles with every relapse.
class LiveGuard {
public:
    static constexpr float kLeast = 3;   // ms, always allowed
    // What fire may take of a picture of `budget` ms when all of it, fire too, takes `all`: what the rest leaves, less a reserve.
    static float room(float budget, float all, float took) { return std::max(kLeast, 0.75f * budget - std::max(0.0f, all - took)); }
    // Every picture: what it took, ms (below 0: not known), what it may take, whether live fire is seen, s since the last picture, the size asked for
    // (0 films), the least size. Returns the size to use.
    int next(float took, float most, bool seen, float dt, int asked, int least = 0) {
        if (asked != asked_) { if (asked_ < 0 || asked < size_ || size_ == asked_) size_ = asked; asked_ = asked; }
        since_ += dt;
        if (took < 0) return size_ = asked;
        if (since_ < 1) mean_ = took;                       // films and new cells change places first
        else if (seen) mean_ += (took - mean_) * std::min(4 * dt, 1.0f);
        over_ = seen && since_ > 1 && mean_ > most ? over_ + dt : 0;
        if (size_ > std::min(least, asked) && over_ > 0.5f) {
            if (rose_ && since_ < 20) wait_ = std::min(2 * wait_, 240.0f);
            // twice as dear as allowed: past the next size, that costs about half of this one
            size_ -= size_ > 1 && mean_ > 2.5f * most ? 2 : 1; size_ = std::max(size_, std::min(least, asked)); since_ = over_ = 0; rose_ = false;
        } else if (size_ < asked_ && since_ > wait_ && mean_ < kRise[size_] * most) { ++size_; since_ = over_ = 0; rose_ = true; }
        return size_;
    }
    int size() const { return size_; }
private:
    // what a size may cost if the next one is to fit: from films any, from the coarse cells (one box, half the dots) to the middle ones about 8 times, from there twice
    static constexpr float kRise[4] = {1e9f, 0.12f, 0.45f, 0};
    int asked_ = -1, size_ = 0; float mean_ = 0, over_ = 0, since_ = 0, wait_ = 12; bool rose_ = false;
};

}  // namespace app
