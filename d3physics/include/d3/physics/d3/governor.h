// D3 Physics 3D: keeps a slow device fluent. The governor watches how long the steps take and moves
// along a ladder of quality settings: small debris is given up first, then water, then light and air,
// cloth last. Rigid bodies, joints, vehicles and characters are never touched: the game stays the same.
//
// Measured time differs from device to device, so the rung does too. Where every device must compute the
// same (network games, replays), let one of them decide and give its rung() to the others with set(), in
// the same step; or fix it for all with params.fixed.
#pragma once
#include <array>
#include <cstddef>

namespace d3::phys::dim3 {

enum class Part : int { Rigid, Debris, Spray, Water, Particles, Light, Air, Soft, Count };
constexpr int kParts = int(Part::Count);

/// Share of full quality, 0..1, for each part. Rigid is always 1.
struct QualityMix {
    std::array<float, std::size_t(kParts)> of{1, 1, 1, 1, 1, 1, 1, 1};
    float operator[](Part p) const { return of[std::size_t(p)]; }
};

struct GovernorParams {
    float budgetMs = 8.0f;    ///< for one step. 60 steps/s have 16.7 ms, and the picture needs some of them
    float comfort = 0.65f;    ///< better quality is tried only below this share of the budget
    float downAfter = 0.4f;   ///< s over budget before quality falls
    float upAfter = 3.0f;     ///< s of comfort before it rises; doubles (up to 60 s) each time a rise did not hold
    int best = 0;             ///< the ladder is used from here ...
    int worst = 9;            ///< ... to here
    int fixed = -1;           ///< >= 0: always this rung, nothing is measured
};

class Governor {
public:
    static constexpr int kRungs = 10;   ///< 0: everything, 9: a very weak phone
    GovernorParams params;

    /// Once per step with what it took. `ms`: per part, for one step. Returns true if the rung changed.
    bool report(const std::array<float, std::size_t(kParts)>& ms, float dt);
    int rung() const;
    void set(int rung);                 ///< jump there; measuring starts afresh
    QualityMix quality() const { return ladder(rung()); }
    float averageMs() const { return mean_; }

    static QualityMix ladder(int rung);

private:
    int clampRung(int r) const;
    int rung_ = 0;
    float mean_ = 0, over_ = 0, easy_ = 0, patience_ = 1, sinceRise_ = 1e9f;
    std::array<float, std::size_t(kParts)> part_{};
    bool started_ = false;
};

}  // namespace d3::phys::dim3
