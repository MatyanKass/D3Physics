// Things that are struck: the modes of a body by its material and size, driven by the force of the contact.
// Impacts as in K. van den Doel, P. G. Kry, D. K. Pai, "FoleyAutomatic", SIGGRAPH 2001; frequencies from the formulas of
// plates, bars and shells (N. H. Fletcher, T. D. Rossing, "The Physics of Musical Instruments", 2nd ed., ch. 2, 3).
#pragma once
#include "../phone/sound_event.h"
#include "sound_dsp.h"

namespace app::snd {

constexpr int kModes = 12;
struct Modes { int n = 0; float hz[kModes], fall[kModes], loud[kModes]; float touch, crush, crushHz; };   // Hz; 1/s; ms; share of noise; Hz

// ratios of a bar with free ends
constexpr float kBar[5] = {1, 2.756f, 5.404f, 8.933f, 13.344f};
// Hz: bar of thickness h and length l; c: speed of sound along it, m/s
inline float barHz(float c, float h, float l) { return 1.028f * c * h / (l * l); }
// Hz: mode (m, n) of a supported plate a by b
inline float plateHz(float c, float h, float a, float b, int m, int n) { return 0.453f * c * h * (float(m * m) / (a * a) + float(n * n) / (b * b)); }
// Hz: m half waves along and n waves around a cylinder with held ends (Donnell and Mushtari, without the inertia in the skin)
inline float shellHz(float c, float h, float radius, float length, int m, int n) {
    constexpr float nu2 = 0.09f;
    const float l = float(m) * kPi * radius / length, s = l * l + float(n * n), b = h * h / (12 * radius * radius);
    return c / (2 * kPi * radius) * std::sqrt((1 - nu2) * l * l * l * l / (s * s) + b * s * s);
}

// A body struck at a random place. mass 0: it is held fast.
void modesOf(int matter, const float* half, float mass, Rng& rng, Modes& m);

// Where a short sound is: gains, delays and filters of both ears.
struct Pan { float l = 0.7f, r = 0.7f; int dl = 0, dr = 0; float angleL = 0, angleR = 0, corner = 20000; };

struct Voice {
    bool on = false, near = false;
    int key = 0;                       // body that slides on; 0: a blow
    float loud = 0;                    // of what is left
    void start(const Modes& m, float gain, float touchMs, const Pan& p, int wait, Rng& rng);
    void drive(float force, float corner, float bump, float wobble);   // for what slides or rolls
    void place(const Pan& p);
    // Adds a block; the ears may hear it up to 40 samples late, so L and R are longer than a block.
    void render(float* L, float* R, float* echo, float echoes);
    void stop() { on = false; }
private:
    int n_ = 0;
    alignas(32) float a1_[kModes], a2_[kModes], b_[kModes], y1_[kModes], y2_[kModes];
    float gain_ = 0, len_ = 0, at_ = 0, crush_ = 0, crushFall_ = 0, press_ = 0, want_ = 0, bump_ = 0, wobble_ = 0, wobbleAt_ = 0;
    int wait_ = 0, dl_ = 0, dr_ = 0;
    Pole air_, rough_, rough2_; Biquad grit_;
    Ear ear_[2]; float gl_ = 0, gr_ = 0, toL_ = 0, toR_ = 0;
    Rng rng_;
};

}  // namespace app::snd
