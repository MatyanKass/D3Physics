// A piston engine by its firing: every cylinder gives a pressure pulse when its exhaust valve opens, pipes and silencer
// ring to it, the intake sucks, the block knocks. After the ideas of S. Baldan and others, "Physically informed car engine
// sound synthesis for virtual and augmented environments", IEEE SIVE 2015; own code.
#pragma once
#include "sound_dsp.h"

namespace app::snd {

struct EngineDef {
    const char* name;
    int cylinders;
    float fires[12];        // degrees of the crank within a cycle of 720
    uint8_t bank[12];       // which exhaust pipe
    int banks;
    float blow, stroke;     // ms: of the gas that rushes out when the valve opens, at most; share of the pushed rest
    float pipe[2];          // m, from the valves to the mouth
    float ring;             // 0..1, how much an end of the pipe throws back
    float box, muffle;      // m, length of the silencer; Hz, what it lets through
    float throat[2];        // Hz, of the intake
    float suck;             // loudness of the intake
    float knock, block[3];  // of the combustion in the block; Hz
    float rough;            // spread of the pulses at idle
    float turbo, whistle[2];// 0: none; Hz at rest and at full boost
    float pops;             // chance of a bang in the exhaust at closed throttle
    float whine;            // teeth of the gears that are heard, per turn of the crank
    float loud;
};
const EngineDef& engineOf(int preset);     // by the numbers of the demo's cars

struct EngineIn { float rpm = 0, load = 0, gas = 0, idle = 800, most = 7000, sunk = 0, brake = 0, speed = 0; int gear = 1; };

class Engine {
public:
    Engine();
    void start(int preset);                // forgets everything
    int preset() const { return preset_; }
    const EngineDef& def() const { return *d_; }
    // One block. tail: the mouth of the exhaust, front: intake and block.
    void render(const EngineIn& in, float* tail, float* front);
    float boost() const { return boost_; }
    float hz() const { return rpm_ / 60 * float(d_->cylinders) / 2; }   // of the firing
private:
    const EngineDef* d_;
    int preset_ = -1;
    Rng rng_;
    float rpm_ = 0, load_ = 0, gas_ = 0, turn_ = 0, wander_ = 0, wild_ = 0, boost_ = 0, valve_ = 0, air_ = 0, brakes_ = 0, whineAt_ = 0, whistleAt_ = 0, clunk_ = 0, clatter_ = 0, spit_ = 0;
    int fire_ = 0, pilot_ = 0, gear_ = 1; bool shifted_ = false;
    int open_ = 0, in_ = 0;
    float own_[12] = {};                   // no two cylinders are the same
    struct Bank { float a = 0, b = 0, c = 0, d = 0, flow = 0, e = 0, last = 0; Line pipe, box; Pole soft, wall; } bank_[2];
    float i1_ = 0, i2_ = 0;
    Biquad muffle_, throat_[2], block_[3], hiss_, blowOff_, clang_, breath_, rattle_[2];
    Pole mouth_, edge_, dull_;
};

}  // namespace app::snd
