// All that sounds in the scene, from what d3sound::Scene and Event say, mixed for two ears. One block of kBlock samples at
// kRate at a time. No memory is taken and nothing is waited for after the constructor.
#pragma once
#include "../phone/sound_event.h"
#include "sound_engine.h"
#include "sound_modal.h"

namespace app::snd {

struct V { float x = 0, y = 0, z = 0; };
constexpr int kLate = 40;              // samples that an ear may be behind the other

// A place that makes sound all the time and may move: the pitch bends by itself, as the way to the ear is a delay.
struct Emitter {
    Line line;
    void render(const float* in, V rel, float gain, float corner, float* L, float* R);
    void reset() { fresh = true; }
private:
    bool fresh = true;
    float away = 0, fade = 0, dl = 0, dr = 0, gl = 0, gr = 0;
    Pole air; Ear ear[2];
};

class Mixer {
public:
    enum Part { kEngines, kTyres, kWind, kWater, kFire, kBlows, kBlasts, kParts };
    Mixer();
    void seed(uint32_t n) { rng_.s = n * 2654435761u | 1u; }   // another run of the same chances
    void take(const d3sound::Scene& s, const d3sound::Ears& e);
    void event(const d3sound::Event& e);
    void block(float* L, float* R);
    unsigned mute = 0;                 // bits of Part: for tests
    int voices() const;
private:
    static constexpr int kVoices = 16, kBursts = 14, kBooms = 3, kWashes = 6, kHills = 6, kTail = 4;
    struct Tyres {
        Biquad road, tread, rumble, soft, spray, shush, wash; float v = 0, hard = 0, sand = 0, turf = 0, wet = 0, cry[2] = {}, plough = 0, wade = 0, at[2] = {}, bend[2] = {}, walk[2] = {};
    };
    struct CarVoice { int preset = -1; float level = 0; Engine engine; Emitter tail, front, road; Tyres tyres; };
    struct Burst { int kind = 0; float t = 0, life = 0, rate = 0, gain = 0, size = 0, spread = 0; V at; Pan pan; };
    struct Wash { float t = -1, life = 0, gain = 0, hz = 0, wait = 0; Biquad f; Pan pan; Ear ear[2]; Pole air; bool near = false; };
    struct Boom { float t = 0; bool on = false; float peak = 0, time = 0, gain = 0, rumble = 0, life = 0, hz = 0, rise = 0; Biquad body; Pole air, body2; Ear ear[2]; Pan pan; };
    struct Flame { V at; float power = 0, wide = 1, gas = 0, gl = 0, gr = 0, flick = 1, aim = 1; Biquad roar, hiss; Pole soft; };

    Pan panOf(V at, float reach = 1.5f) const;
    V rel(V at) const { return {at.x - ear_.x, at.y - ear_.y, at.z - ear_.z}; }
    static float far(V r) { return std::sqrt(r.x * r.x + r.y * r.y + r.z * r.z); }
    void strike(int matter, const float* half, float mass, float energy, V at, bool near, float share);
    Voice* freeVoice(float loud);
    void burst(int kind, V at, float life, float rate, float gain, float size, float spread);
    void wash(V at, float gain, float hz, float life, bool near);
    void bubble(float radius, float gain, const Pan& p);
    void tick(float hz, float fall, float gain, const Pan& p, float rise = 0);
    void drum(float gain);
    void cars(); void tyres(CarVoice& c, const d3sound::Car& s, float* out);
    void wind(); void water(); void fires(); void rubs(); void bursts(); void washes(); void booms(); void echo();

    d3sound::Scene s_{};
    d3sound::Ears e_{};
    bool any_ = false;
    V ear_, was_, ahead_{0, 0, 1}, right_{-1, 0, 0};
    float inside_ = 0, under_ = 0, air_ = 0, deaf_ = 0, ring_ = 0, ringAt_ = 0, gust_ = 0.5f, gustAim_ = 0.5f, humid_ = 0.5f;
    float l_[kBlock + kLate] = {}, r_[kBlock + kLate] = {}, nl_[kBlock + kLate] = {}, nr_[kBlock + kLate] = {}, echo_[kBlock] = {};   // outside; in the cab, and what is heard straight in it
    float bl_[kBlock + kLate] = {}, br_[kBlock + kLate] = {}, duck_ = 1, duckHold_ = 0, duckTo_ = 1;   // blasts go past what they press down
    float blow_[4][kBlock + kLate] = {}, blowG_ = 1, blowE_ = 0;   // all that is struck and rubbed: outside, in the cab
    Rng rng_;
    CarVoice car_[d3sound::kCars];
    Voice voice_[kVoices], rub_[d3sound::kRubs];
    Pings pings_, cabPings_;
    Burst burst_[kBursts]; Wash wash_[kWashes]; Boom boom_[kBooms]; Flame flame_[d3sound::kFires];
    Biquad windF_[2], windHigh_[2], pondF_, spray_, deep_, cabF_[2], cabG_[2], seaF_[2], seaG_[2], deafF_[2], hum_[2];
    Biquad cut_[2];
    float windG_ = 0, leafG_ = 0, pondG_ = 0, pondL_ = 0.7f, pondR_ = 0.7f, sprayG_ = 0, sprayL_ = 0.7f, sprayR_ = 0.7f, deepG_ = 0, swell_ = 0, swellAim_ = 0;
    Line hills_, tail_[kTail]; float tapAt_[kHills] = {}, tapL_[kHills] = {}, tapR_[kHills] = {}; Pole tapF_[2], tailF_[kTail]; Biquad send_;
    float limit_ = 1, last_[2][kBlock] = {}, lastPeak_ = 0;
    float recent_[16] = {};            // blows of late, by material
    int clock_ = 0;
};

}  // namespace app::snd
