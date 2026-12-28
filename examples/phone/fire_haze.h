// Hot air bends light: where it stands and how strongly it does, for the page and the native demo. Only for the picture.
//
// Refractivity goes with density (Gladstone and Dale 1863): n - 1 = 2.7e-4 * 293 K / T at 1 atm. A ray that crosses a ball of
// turbulent hot gas of radius R meets about 2 R / l eddies of size l, each bends it by about the difference of n between the
// eddy and the air, to this side or that: the root of the number of eddies times that difference, with l = R / 3. What is seen
// through it shifts by that angle times the share of the way that lies behind the hot air (hotup.frag.glsl).
#pragma once

#include <algorithm>
#include <cmath>

#include "d3/core/detmath.h"
#include "fire_event.h"

namespace d3fire {

struct Haze {   // 8 floats
    float x, y, z, radius;   // m
    float bend;              // rad, root mean square in the middle
    float scroll;            // radii that the eddies have risen inside the ball: of flames, that stand; a parcel takes its eddies along
    float seed, spare;
};
constexpr int kHazes = 40;
// The physical shift of a crate fire 10 m away is about a third of a pixel at 1080p; it is drawn this many times stronger, for looks.
constexpr float kHazeLooks = 11;

inline float hazeBend(float kelvin, float ambient) {
    return kelvin > ambient ? 2.7e-4f * 293 * (1 / ambient - 1 / kelvin) * 2.45f : 0.0f;
}
// Shimmer over a road in the sun, 0..1: only from 30 C on, by day, in dry and calm air. weather: FrameData::weather
inline float mirage(const float* weather) {
    const float wind = std::sqrt(weather[0] * weather[0] + weather[2] * weather[2]);
    auto ramp = [](float v, float a, float b) { return std::clamp((v - a) / (b - a), 0.0f, 1.0f); };
    return weather[4] < 303 ? 0.0f : (0.4f + 0.6f * ramp(weather[4], 303, 313)) * (1 - ramp(wind, 1.5f, 4)) * (1 - ramp(weather[3], 0.4f, 0.7f)) * (1 - ramp(weather[6], 0, 0.3f)) * (1 - ramp(weather[5], 0, 0.3f));
}
// The balls of hot air that count most as seen from `eye`. now: s, any clock that runs evenly.
inline int hazes(const FrameData& f, double now, float ex, float ey, float ez, Haze* out, int most) {
    float score[kHazes]; int n = 0; most = std::min(most, kHazes);
    auto put = [&](const Haze& h) {
        const float dx = h.x - ex, dy = h.y - ey, dz = h.z - ez, s = h.bend * h.radius * h.radius / (dx * dx + dy * dy + dz * dz + 1);
        if (!(h.bend > 4e-6f)) return;   // a fiftieth of a pixel
        int at = n;
        while (at > 0 && score[at - 1] < s) --at;
        if (at >= most) return;
        for (int i = std::min(n, most - 1); i > at; --i) { out[i] = out[i - 1]; score[i] = score[i - 1]; }
        out[at] = h; score[at] = s; n = std::min(n + 1, most);
    };
    const float ambient = f.weather[4] > 200 ? f.weather[4] : 293.0f;
    for (size_t i = 0; i + size_t(kPuffFloats) <= f.puffs.size(); i += size_t(kPuffFloats)) {
        const float* p = &f.puffs[i];
        put({p[0], p[1], p[2], 1.35f * p[3], hazeBend(p[7], ambient), 0, p[12], 0});
    }
    // the flames themselves and the clear hot air above their tips
    for (size_t i = 0; i + 12 <= f.flames.size(); i += 12) {
        const float* p = &f.flames[i];
        const float D = std::max(p[3], 0.1f), kw = std::max(p[4] / 1000, 0.01f), rise = 1.9f * d3::det::pow(kw, 0.2f), tall = std::max(p[5], 0.3f * D);   // McCaffrey 1979
        for (int k = 0; k < 2; ++k) {
            const float high = k ? 1.25f * tall : 0.5f * tall, r = (k ? 0.55f : 0.5f) * D + 0.35f * tall, lean = std::min(1.2f / rise, 1.5f) * high * 0.6f;
            put({p[0] + p[8] * lean, p[1] + high, p[2] + p[9] * lean, r, hazeBend(k ? 700.0f : 1100.0f, ambient) * std::min(1.0f, kw / 20), float(std::fmod(now * double(rise / r), 64.0)), p[10], 0});
        }
    }
    return n;
}

}  // namespace d3fire
