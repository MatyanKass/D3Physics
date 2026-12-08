// D3 Physics: the built-in lightweight sound.
//
// Physics knows what happened (an impact with this impulse between these materials); this
// file turns it into numbers a sound engine can use, and into audible sound when no sound
// engine is attached:
//   - emitSoundEvents(): contact events of a 2D world -> SoundEvent (impact, sliding);
//   - impactVoice() + renderVoice(): modal synthesis, a few decaying sines whose pitch
//     comes from the material's wave speed and the body's size;
//   - propagate(): delay from the distance and the speed of sound at the air temperature,
//     1/r spreading, and per-octave-band loss through the bodies in the way;
//   - SoundRecorder: an ISoundSink that mixes all of it into a mono buffer; encodeWav().
//
// Honest limits: no reverberation, no diffraction, no binaural rendering - that is the job
// of D3 Sound, which receives the same events through ISoundSink. The modal model treats
// every body as a free bar one tenth as thick as it is long; real pitch depends on shape.
#pragma once

#include <cstdint>
#include <string>
#include <vector>

#include "d3/core/bridge.h"
#include "d3/physics/d2/world.h"

namespace d3::phys {

// Speed of sound in air, m/s: 331.3 * sqrt(1 + T / 273.15).
float speedOfSound(float temperatureC);

// Sends one event per contact that began this step (Impact, if the impulse is at least
// minImpulse) and one per sliding contact faster than minSlideSpeed (Slide).
// materials[shape material index]; returns the number of events sent.
int emitSoundEvents(const d2::World& w, const Material* materials, int materialCount, ISoundSink& sink, float minImpulse = 0.01f,
                    float minSlideSpeed = 0.05f);

constexpr int kModes = 4;
struct ModalVoice {
    float freq[kModes] = {};   // Hz
    float decay[kModes] = {};  // 1/s, amplitude falls as exp(-decay * t)
    float gain[kModes] = {};   // amplitude at t = 0
};
// Free bar of length `size`, thickness size / 10: f1 = 0.1028 * c / size, then the
// free-free ratios 2.756, 5.404, 8.933; decay = pi * f * lossFactor; gain ~ impulse.
ModalVoice impactVoice(const Material& m, float size, float impulse);

// Adds the voice to a mono buffer starting at sample `start`; the buffer grows if needed.
// bandGain (optional, kBands values) scales each mode by the gain of its nearest octave band.
void renderVoice(const ModalVoice& v, float sampleRate, float seconds, std::vector<float>& buffer, size_t start, const float* bandGain = nullptr);

struct Arrival {
    float distance = 0;
    float delay = 0;           // s
    float gain[kBands] = {};   // amplitude factor per octave band
    int blockers = 0;          // bodies between source and listener
};
Arrival propagate(const d2::World& w, const Material* materials, int materialCount, d2::Vec2 source, d2::Vec2 listener, float temperatureC = 20.0f,
                  int ignoreBodyA = -1, int ignoreBodyB = -1);

// 16-bit mono PCM WAV; samples outside [-1, 1] are clipped.
std::vector<uint8_t> encodeWav(const std::vector<float>& samples, int sampleRate);
bool writeWav(const std::string& path, const std::vector<float>& samples, int sampleRate);

// Built-in sink: what a listener at a fixed point hears.
class SoundRecorder : public ISoundSink {
public:
    SoundRecorder(const d2::World& w, const Material* materials, int materialCount, d2::Vec2 listener, int sampleRate = 44100)
        : w_(w), m_(materials), n_(materialCount), listener_(listener), rate_(sampleRate) {}
    void onSoundEvent(const SoundEvent& e) override;

    float temperatureC = 20.0f;
    float gainPerNs = 0.02f;   // buffer amplitude per N*s of impulse at 1 m (tuned)
    float ringSeconds = 1.5f;  // how long each impact is rendered

    const std::vector<float>& buffer() const { return buf_; }
    const std::vector<SoundEvent>& events() const { return events_; }
    int sampleRate() const { return rate_; }

private:
    const d2::World& w_;
    const Material* m_;
    int n_;
    d2::Vec2 listener_;
    int rate_;
    std::vector<float> buf_;
    std::vector<SoundEvent> events_;
};

}  // namespace d3::phys
