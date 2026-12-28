#include "sound.h"

#include <algorithm>
#include <cmath>

namespace app {

namespace { constexpr float kPi = 3.14159265f; }

Synth::Synth(float hz) { rate(hz); }
void Synth::rate(float hz) {
    hz_ = hz;
    noise_.resize(size_t(hz));
    uint32_t s = 1;
    for (float& v : noise_) { s = s * 1664525u + 1013904223u; v = float(s >> 8) / 8388608.0f - 1; }
    const float w = 2 * kPi * 1100 / hz_, a = std::sin(w) / (2 * 3), n = 1 / (1 + a);   // a band around 1100 Hz
    squeal_ = {}; squeal_.b0 = a * n; squeal_.b2 = -a * n; squeal_.a1 = -2 * std::cos(w) * n; squeal_.a2 = (1 - a) * n;
}
float Synth::Filter::run(float x) {
    const float y = b0 * x + b1 * x1 + b2 * x2 - a1 * y1 - a2 * y2 + 1e-20f;
    x2 = x1; x1 = x; y2 = y1; y1 = y;
    return y;
}
// second order low pass (the bilinear transform of the analogue one)
void Synth::low(Filter& f, float hz, float q) const {
    const float w = 2 * kPi * std::clamp(hz, 20.0f, 0.45f * hz_) / hz_, c = std::cos(w), a = std::sin(w) / (2 * q), n = 1 / (1 + a);
    f.b1 = (1 - c) * n; f.b0 = f.b2 = f.b1 / 2; f.a1 = -2 * c * n; f.a2 = (1 - a) * n;
}
void Synth::bang(float strength, float bright) {
    const uint32_t i = in_.load(std::memory_order_relaxed);
    queue_[i % kQueue].strength.store(strength, std::memory_order_relaxed);
    queue_[i % kQueue].bright.store(bright, std::memory_order_relaxed);
    in_.store(i + 1, std::memory_order_release);
}

void Synth::render(float* out, int frames, int channels) {
    const uint32_t in = in_.load(std::memory_order_acquire);
    if (in - out_ > kQueue) out_ = in - kQueue;
    for (; out_ != in; ++out_) {
        const float k = queue_[out_ % kQueue].strength.load(std::memory_order_relaxed), b = queue_[out_ % kQueue].bright.load(std::memory_order_relaxed);
        const bool big = k > 30;
        Bang& x = bangs_[nextBang_ = (nextBang_ + 1) % 8];
        const float v = std::min(0.9f, big ? 0.18f * std::sqrt(k - 30) : 0.06f * std::sqrt(k)), t = big ? 1.6f : 0.18f;
        x = {}; x.gain = v; x.left = int(t * hz_); x.fall = std::pow(0.001f / v, 1 / (t * hz_)); x.at = uint32_t(b * 0.3f * hz_);
        low(x.f, big ? 110 + 5 * (k - 30) : 400 + 2600 * b, 1.12f);
    }
    const float rpm = rpm_, load = load_, skid = skid_;
    const float quick = 1 - std::exp(-1 / (0.03f * hz_)), calm = 1 - std::exp(-1 / (0.05f * hz_));
    const float freq = std::max(20.0f, rpm / 30), loud = 0.10f + 0.16f * load, cut = 350 + 1500 * load + rpm * 0.1f, tyre = skid > 0.3f ? 0.12f * skid : 0;
    const float times[3] = {1, 0.5f, 2.01f}, share[3] = {0.5f, 0.35f, 0.15f};
    const size_t N = noise_.size();
    for (int i = 0; i < frames; ++i) {
        freq_ += (freq - freq_) * quick; eng_ += (loud - eng_) * calm; tyre_ += (tyre - tyre_) * calm;
        open_ = std::min(1.0f, open_ + 20 / hz_);   // no click at the start
        if (i % 32 == 0) { cut_ += (cut - cut_) * std::min(1.0f, 32 * calm); low(engine_, cut_, 1.12f); }
        float e = 0;
        for (int k = 0; k < 3; ++k) {   // two saws and a square, their jumps rounded over a sample to each side
            const float d = freq_ * times[k] / hz_;
            float& p = phase_[k];
            p += d; if (p >= 1) p -= 1;
            auto edge = [d](float t) { if (t < d) { t /= d; return t + t - t * t - 1; } if (t > 1 - d) { t = (t - 1) / d; return t * t + t + t + 1; } return 0.0f; };
            if (k == 1) { float q = p + 0.5f; if (q >= 1) q -= 1; e += share[k] * ((p < 0.5f ? 1.0f : -1.0f) + edge(p) - edge(q)); }
            else e += share[k] * (2 * p - 1 - edge(p));
        }
        const float n = noise_[noiseAt_]; noiseAt_ = uint32_t((noiseAt_ + 1) % N);
        float s = engine_.run(e) * eng_ + squeal_.run(n) * tyre_;
        for (Bang& b : bangs_) if (b.left > 0) { s += b.f.run(noise_[b.at]) * b.gain; b.gain *= b.fall; b.at = uint32_t((b.at + 1) % N); --b.left; }
        s *= 0.5f * open_;
        s = s / (1 + std::max(0.0f, std::fabs(s) - 0.6f));   // many blows at once: softer instead of torn
        for (int c = 0; c < channels; ++c) *out++ = std::clamp(s, -1.0f, 1.0f);
    }
}

}  // namespace app
