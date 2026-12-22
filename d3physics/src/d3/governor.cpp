#include "d3/physics/d3/governor.h"
#include <algorithm>
#include <cmath>

namespace d3::phys::dim3 {

namespace {
constexpr float kSmooth = 0.12f;      // weight of a new step in the mean: about 8 steps
// Rigid, Debris, Spray, Water, Particles, Light, Air, Soft
constexpr float kLadder[Governor::kRungs][kParts] = {
    {1, 1.00f, 1.00f, 1.00f, 1.00f, 1.00f, 1.00f, 1.00f},
    {1, 0.70f, 0.70f, 1.00f, 1.00f, 1.00f, 1.00f, 1.00f},
    {1, 0.45f, 0.45f, 1.00f, 1.00f, 1.00f, 1.00f, 1.00f},
    {1, 0.30f, 0.30f, 0.75f, 0.75f, 1.00f, 1.00f, 1.00f},
    {1, 0.25f, 0.20f, 0.45f, 0.50f, 1.00f, 1.00f, 1.00f},
    {1, 0.20f, 0.15f, 0.45f, 0.50f, 0.70f, 0.70f, 1.00f},
    {1, 0.15f, 0.10f, 0.30f, 0.35f, 0.50f, 0.50f, 0.75f},
    {1, 0.12f, 0.05f, 0.30f, 0.25f, 0.35f, 0.30f, 0.50f},
    {1, 0.10f, 0.00f, 0.15f, 0.10f, 0.25f, 0.15f, 0.50f},
    {1, 0.05f, 0.00f, 0.00f, 0.00f, 0.15f, 0.00f, 0.25f},
};
}  // namespace

QualityMix Governor::ladder(int rung) {
    QualityMix q;
    const float* row = kLadder[std::clamp(rung, 0, kRungs - 1)];
    std::copy(row, row + kParts, q.of.begin());
    return q;
}

int Governor::clampRung(int r) const {
    const int lo = std::clamp(params.best, 0, kRungs - 1);
    return std::clamp(r, lo, std::clamp(params.worst, lo, kRungs - 1));
}

int Governor::rung() const { return params.fixed >= 0 ? std::min(params.fixed, kRungs - 1) : clampRung(rung_); }

void Governor::set(int rung) {
    rung_ = clampRung(rung);
    started_ = false;
    over_ = easy_ = 0;
    sinceRise_ = 1e9f;
}

bool Governor::report(const std::array<float, size_t(kParts)>& ms, float dt) {
    if (params.fixed >= 0 || !(dt > 0) || !std::isfinite(dt)) return false;
    const int now = rung();
    rung_ = now;
    float sum = 0;
    for (float v : ms) sum += std::isfinite(v) && v > 0 ? v : 0;
    // one hiccup of the system is not a reason to give anything up
    const float share = started_ ? std::min(1.0f, (4 * mean_ + 0.5f) / std::max(sum, 1e-6f)) : 1.0f;
    for (size_t i = 0; i < ms.size(); ++i) {
        const float v = std::isfinite(ms[i]) && ms[i] > 0 ? ms[i] * share : 0;
        part_[i] = started_ ? part_[i] + (v - part_[i]) * kSmooth : v;
    }
    mean_ = started_ ? mean_ + (sum * share - mean_) * kSmooth : sum;
    started_ = true;
    sinceRise_ += dt;

    over_ = mean_ > params.budgetMs ? over_ + dt : 0;
    easy_ = mean_ < params.budgetMs * params.comfort ? easy_ + dt : 0;

    // the first rung in that direction which changes something that costs time here
    auto next = [&](int step) {
        const QualityMix from = ladder(now);
        for (int r = now + step; r == clampRung(r); r += step) {
            const QualityMix to = ladder(r);
            for (int p = 0; p < kParts; ++p)
                if (to.of[size_t(p)] != from.of[size_t(p)] && part_[size_t(p)] > 0.03f * mean_) return r;
        }
        return step < 0 ? clampRung(now + step) : now;   // up is always free to try; down would only cost quality
    };
    if (over_ >= params.downAfter) {
        const int to = next(1);
        over_ = 0;
        if (to == now) return false;
        if (sinceRise_ < 5) patience_ = std::min(patience_ * 2, std::max(1.0f, 60 / std::max(params.upAfter, 0.01f)));
        set(to);
        return true;
    }
    if (easy_ >= params.upAfter * patience_) {
        const int to = next(-1);
        easy_ = 0;
        if (to == now) return false;
        set(to);
        sinceRise_ = 0;
        return true;
    }
    if (sinceRise_ > 120) patience_ = 1;
    return false;
}

}  // namespace d3::phys::dim3
