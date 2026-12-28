#include "sound.h"

#include <algorithm>
#include <cmath>

#include "sound_mix.h"

#if defined(__SSE2__) || defined(_M_X64)
#include <emmintrin.h>
#endif

namespace app {

using snd::kBlock;

namespace {
// What dies away ends in numbers so small that a processor takes a hundred times longer over them: here they are zero.
struct NoTiny {
#if defined(__SSE2__) || defined(_M_X64)
    unsigned was = _mm_getcsr();
    NoTiny() { _mm_setcsr(was | 0x8040); }
    ~NoTiny() { _mm_setcsr(was); }
#elif defined(__aarch64__) && defined(__GNUC__)
    uint64_t was = 0;
    NoTiny() { __asm__ volatile("mrs %0, fpcr" : "=r"(was)); const uint64_t now = was | (uint64_t(1) << 24); __asm__ volatile("msr fpcr, %0" : : "r"(now)); }
    ~NoTiny() { __asm__ volatile("msr fpcr, %0" : : "r"(was)); }
#else
    NoTiny() {}
#endif
};
}  // namespace

Synth::Synth(float hz) : mix_(std::make_unique<snd::Mixer>()) { rate(hz); }
Synth::~Synth() = default;
void Synth::rate(float hz) { hz_ = hz; open_ = 0; }   // no click at the start

void Synth::hear(const d3sound::Scene& s, const d3sound::Event* e, int n, const d3sound::Ears& ears) {
    // the events first: they are never heard before the scene they belong to is under way
    uint32_t in = eventIn_.load(std::memory_order_relaxed); const uint32_t out = eventOut_.load(std::memory_order_acquire);
    int lost = 0;
    for (int i = 0; i < n; ++i) { if (in - out >= kEvents) { ++lost; continue; } events_[in % kEvents] = e[i]; ++in; }
    if (lost) dropped_.fetch_add(lost, std::memory_order_relaxed);
    eventIn_.store(in, std::memory_order_release);
    const uint32_t at = sceneIn_.load(std::memory_order_relaxed);
    if (at - sceneOut_.load(std::memory_order_acquire) >= kScenes) return;
    scenes_[at % kScenes] = {s, ears};
    sceneIn_.store(at + 1, std::memory_order_release);
}

void Synth::fill() {
    const uint32_t in = sceneIn_.load(std::memory_order_acquire); uint32_t out = sceneOut_.load(std::memory_order_relaxed);
    if (in != out) {   // only the newest counts
        const Now& now = scenes_[(in - 1) % kScenes];
        mix_->take(now.scene, now.ears);
        const float aim = std::sqrt(std::clamp(now.scene.pace, 0.05f, 1.0f));
        pace_ += (aim - pace_) * 0.12f; if (std::fabs(aim - pace_) < 0.002f) pace_ = aim;
        sceneOut_.store(in, std::memory_order_release);
    }
    const uint32_t have = eventIn_.load(std::memory_order_acquire); uint32_t took = eventOut_.load(std::memory_order_relaxed);
    if (in != 0) { for (; took != have; ++took) mix_->event(events_[took % kEvents]); eventOut_.store(took, std::memory_order_release); }
    float l[kBlock], r[kBlock];
    mix_->block(l, r);
    for (int i = 0; i < kBlock; ++i) { l_[(made_ + uint32_t(i)) % kHeld] = l[i]; r_[(made_ + uint32_t(i)) % kHeld] = r[i]; }
    made_ += kBlock;
}

void Synth::render(float* out, int frames, int channels) {
    const NoTiny guard;
    const float rise = 100 / hz_;
    for (int i = 0; i < frames; ++i) {
        const uint32_t k = uint32_t(int64_t(at_));
        while (made_ - k < 4 || made_ - k > kHeld) fill();
        const float t = float(at_ - std::floor(at_));
        auto take = [&](const float* v) {   // cubic; at the rate of the mixer it passes the samples as they are
            const float a = v[k % kHeld], b = v[(k + 1) % kHeld], c = v[(k + 2) % kHeld], d = v[(k + 3) % kHeld];
            return b + 0.5f * t * (c - a + t * (2 * a - 5 * b + 4 * c - d + t * (3 * (b - c) + d - a)));
        };
        open_ = std::min(1.0f, open_ + rise);
        const float g = open_ * (0.6f + 0.4f * pace_), l = std::clamp(take(l_) * g, -1.0f, 1.0f), r = std::clamp(take(r_) * g, -1.0f, 1.0f);
        if (channels == 1) *out++ = 0.5f * (l + r);
        else { *out++ = l; *out++ = r; for (int c = 2; c < channels; ++c) *out++ = 0; }
        at_ += double(snd::kRate / hz_ * pace_);
        if (at_ >= 4294967296.0) at_ -= 4294967296.0;   // with made_
    }
}

}  // namespace app
