#include "sound_modal.h"

namespace app::snd {

using namespace d3sound;

// How well a surface of `size` metres pushes the air at f: below ka = 1 it hardly does.
static float radiates(float f, float size) { const float x = 2 * kPi * f * size / kAir; return x * x / (1 + x * x); }

void modesOf(int matter, const float* half, float mass, Rng& rng, Modes& m) {
    float a = 2 * std::max({half[0], half[1], half[2]}), c = 2 * std::min({half[0], half[1], half[2]}), b = 2 * (half[0] + half[1] + half[2]) - a - c;
    a = clamp(a, 0.03f, 6); b = clamp(b, 0.02f, 4); c = clamp(c, 0.004f, 3);
    m = {}; m.crushHz = 2500;
    // loss: share of the energy lost in a radian, twice; rub: 1/s, lost to the ground and the air whatever the pitch
    auto add = [&](float f, float loud, float loss, float rub) {
        if (m.n == kModes || f < 28 || f > 16000) return;
        const int k = m.n++;
        m.hz[k] = f * rng.between(0.985f, 1.015f);
        m.fall[k] = kPi * f * loss + rub;
        // the place of the blow decides how much each mode gets
        m.loud[k] = loud * std::fabs(std::cos(rng.between(0, kPi))) * radiates(f, 0.5f * a);
    };
    switch (matter) {
        case kWood: {
            if (c > 0.3f * b && b > 0.25f) {            // a crate: its boards ring, the hollow answers, the nails rattle
                const float h = 0.020f, v = 3900;       // m; m/s along the grain of pine
                const float hollow = 0.32f * kAir / a;
                add(hollow, 0.9f, 0.05f, 22);
                const float f = plateHz(v, h, 0.75f * a, 0.5f * b, 1, 1) * 0.6f;
                for (int i = 0; i < 5; ++i) add(f * kBar[i] * rng.between(0.93f, 1.07f), 1.0f / (1 + 0.28f * float(i)), 0.030f, 18);
                for (int i = 0; i < 4; ++i) add(f * (1.55f + 1.27f * float(i)) * rng.between(0.9f, 1.1f), 0.7f / (1 + 0.25f * float(i)), 0.034f, 20);
                m.touch = 0.65f; m.crush = 0.30f; m.crushHz = 1900;
            } else {                                    // a plank: a bar
                const float f = barHz(3900, c, a);
                for (int i = 0; i < 5; ++i) add(f * kBar[i], 1.0f / (1 + 0.3f * float(i)), 0.022f, 14);
                add(0.65f * 3900 * c / (b * b), 0.4f, 0.03f, 20);
                m.touch = 0.9f; m.crush = 0.25f; m.crushHz = 2600;
            }
            break;
        }
        case kSteel: {
            if (c > 0.35f * a) {                        // a drum: lids of 1 mm and a shell of 1 mm with two hoops
                const float r = 0.5f * c, len = a, h = 0.0011f, v = 5200;
                static constexpr float lid[] = {1, 2.08f, 3.41f, 3.89f, 5.0f, 5.95f, 6.82f, 8.28f};   // a held round plate
                const float f = 0.469f * v * h / (r * r);
                for (int i = 1; i < 6; ++i) add(f * lid[i] * 1.15f, 0.55f, 0.006f, 5.5f);
                // the hoops shorten the shell to thirds
                for (int k = 1; k <= 2; ++k) for (int w = 3; w <= 6; ++w) add(shellHz(v, h, r, len * 0.62f, k, w + k), 1.0f / (1 + 0.16f * float(w - 3) + 0.25f * float(k)), 0.0035f, 4.5f);
                m.touch = 0.45f; m.crush = 0.12f; m.crushHz = 3800;
            } else {                                    // a plate or a pipe
                const float h = std::max(0.004f, 0.25f * c), f = barHz(5200, h, a);
                for (int i = 0; i < 5; ++i) add(std::max(f, 90.0f) * kBar[i], 1.0f / (1 + 0.2f * float(i)), 0.004f, 5);
                for (int i = 0; i < 6; ++i) add(plateHz(5200, h, a, b, 1 + i % 3, 1 + i / 2) + 60, 0.7f, 0.004f, 6);
                m.touch = 0.4f; m.crush = 0.12f; m.crushHz = 4200;
            }
            break;
        }
        case kClay: case kCement: case kRock: {
            const float v = matter == kClay ? 2300.0f : matter == kCement ? 3300.0f : 4000.0f, f = std::max(barHz(v, std::min(c, 0.5f * a), a), 0.32f * v / (a * 6));
            for (int i = 0; i < 4; ++i) add(f * kBar[i] * 0.8f, 1.0f / (1 + 0.5f * float(i)), matter == kRock ? 0.012f : 0.022f, 30);
            add(0.55f * v / (a + b), 0.5f, 0.02f, 40);
            add(mix(85, 260, clamp(0.25f / a, 0, 1)), 1.4f, 0.12f, 40);      // it thuds on what it falls on
            m.touch = matter == kRock ? 0.16f : 0.2f; m.crush = 0.6f; m.crushHz = matter == kRock ? 2600.0f : 2100.0f;
            break;
        }
        case kPane: {
            const float h = clamp(c, 0.004f, 0.012f), f = c > 0.3f * a ? 0.45f * 5300 / a : plateHz(5300, h, a, b, 1, 1);
            for (int i = 0; i < 9; ++i) {
                const float one = float(i % 3 + 1), two = float(i / 3 + 1), hz = c > 0.3f * a ? f * (1 + 0.55f * float(i)) : std::max(f, 45.0f) * (one * one + two * two) * 0.5f;
                // a thin free pane pushes the air from one face to the other: below ka = 1 it is heard once more weaker than a box
                add(hz, 2.0f * radiates(hz, 0.5f * a) / (1 + 0.12f * float(i)), 0.0035f, mass > 0 ? 9.0f : 16.0f);
            }
            m.touch = 0.2f; m.crush = 0.15f; m.crushHz = 6000;
            break;
        }
        case kCarBody: {                                // sheets with bitumen on them, held at their edges, over a hollow
            for (int i = 0; i < 4; ++i) add(rng.between(55, 75) * (1 + 0.62f * float(i)), 1.1f, 0.05f, 13);
            for (int i = 0; i < 6; ++i) add(rng.between(240, 320) * std::pow(1.42f, float(i)), 0.6f / (1 + 0.25f * float(i)), 0.024f, 18);
            m.touch = 2.2f; m.crush = 0.8f; m.crushHz = 1500;
            break;
        }
        case kPlastic: {
            const float f = 150 * 0.6f / a;
            for (int i = 0; i < 5; ++i) add(f * (1 + 0.83f * float(i)), 1.0f / (1 + 0.4f * float(i)), 0.09f, 25);
            m.touch = 2.0f; m.crush = 0.3f; m.crushHz = 1200;
            break;
        }
        case kRubber: {
            const float f = clamp(60 / a, 60, 400);
            add(f, 1.4f, 0.10f, 14); add(f * 1.9f, 0.6f, 0.12f, 20); add(f * 3.1f, 0.3f, 0.14f, 20);
            m.touch = 3.5f; m.crush = 0.2f; m.crushHz = 900;
            break;
        }
        default:                                        // flesh, cloth, earth
            add(75, 1.6f, 0.2f, 30); add(140, 0.8f, 0.2f, 40); add(260, 0.3f, 0.25f, 50);
            m.touch = 6; m.crush = 0.35f; m.crushHz = 500;
            break;
    }
}

void Voice::place(const Pan& p) {
    toL_ = p.l; toR_ = p.r; dl_ = std::clamp(p.dl, 0, 39); dr_ = std::clamp(p.dr, 0, 39);
    air_.hz(p.corner); ear_[0].set(p.angleL); ear_[1].set(p.angleR);
}
void Voice::start(const Modes& m, float gain, float touchMs, const Pan& p, int wait, Rng& rng) {
    *this = {};
    on = true; n_ = m.n; gain_ = gain; wait_ = wait; rng_.s = rng.next() | 1;
    for (int k = 0; k < kModes; ++k) {
        a1_[k] = a2_[k] = b_[k] = y1_[k] = y2_[k] = 0;
        if (k >= m.n) continue;
        const float w = 2 * kPi * m.hz[k] / kRate, r = std::exp(-m.fall[k] / kRate);
        a1_[k] = 2 * r * std::cos(w); a2_[k] = -r * r; b_[k] = std::sin(w) * m.loud[k];
    }
    len_ = std::max(2.0f, touchMs * 0.001f * kRate); at_ = 0;
    crush_ = m.crush; crushFall_ = std::exp(-1 / (kRate * 0.001f * (4 + 2.5f * touchMs)));
    grit_.band(m.crushHz, 0.6f); rough_.hz(3000); rough2_.hz(3000);
    place(p); gl_ = toL_; gr_ = toR_;
    loud = gain * std::max(p.l, p.r);
}
void Voice::drive(float force, float corner, float bump, float wobble) {
    want_ = force; bump_ = bump; wobble_ = wobble; rough_.hz(corner); rough2_.hz(corner);
}
void Voice::render(float* L, float* R, float* echo, float echoes) {
    if (wait_ >= kBlock) { wait_ -= kBlock; return; }
    const int from = wait_; wait_ = 0;
    float peak = 0; const int rows = (n_ + 3) & ~3;
    const float ease1 = 1.0f / 256, step = kPi / len_, area = 2 / len_;
    for (int t = from; t < kBlock; ++t) {
        float x = 0;
        if (at_ < len_) { x = 0.5f * area * (1 - std::cos(2 * step * at_)); at_ += 1; }   // the force of the blow; its sum is 1
        float noise = 0;
        const float w = rng_.white();
        if (crush_ > 1e-4f) { noise = grit_.run(w) * crush_; crush_ *= crushFall_; }
        if (key) {
            press_ += (want_ - press_) * ease1;
            wobbleAt_ += wobble_ / kRate; if (wobbleAt_ >= 1) wobbleAt_ -= std::floor(wobbleAt_);
            const float uneven = 1 - bump_ + bump_ * 2 * std::fabs(wobbleAt_ - 0.5f) * 2;
            const float s = rough2_.run(rough_.run(w)) * press_ * uneven;
            x += 0.05f * s; noise += 0.30f * s;
        }
        float y, sum[4] = {};
        for (int g = 0; g < rows; g += 4) for (int k = g; k < g + 4; ++k) { const float v = a1_[k] * y1_[k] + a2_[k] * y2_[k] + b_[k] * x; y2_[k] = y1_[k]; y1_[k] = v; sum[k - g] += v; }
        y = sum[0] + sum[1] + sum[2] + sum[3];
        y = air_.run((y + noise) * gain_);
        peak = std::max(peak, std::fabs(y));
        gl_ += (toL_ - gl_) * ease1; gr_ += (toR_ - gr_) * ease1;
        L[t + dl_] += ear_[0].run(y) * gl_; R[t + dr_] += ear_[1].run(y) * gr_;
        echo[t] += y * echoes;
    }
    loud = std::max(0.86f * loud, peak * std::max(toL_, toR_));
    if (loud < 1.5e-5f && at_ >= len_ && !(key && want_ > 0)) on = false;
}

}  // namespace app::snd
