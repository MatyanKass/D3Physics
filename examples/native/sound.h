// The sound of the demo, made from the physics while it plays; no recordings. sound_mix.h says how.
#pragma once
#include <atomic>
#include <cstdint>
#include <memory>

#include "../phone/sound_event.h"

namespace app {

namespace snd { class Mixer; }

// Makes the samples. One thread tells it what goes on, another is in render(): they share two rings without locks. render()
// takes no memory and never waits.
class Synth {
public:
    explicit Synth(float rate = 48000);
    ~Synth();
    Synth(const Synth&) = delete;
    Synth& operator=(const Synth&) = delete;
    void rate(float hz);                        // of the device; not while render() runs
    // What goes on now, what happened since the last call, and who listens. If nobody renders, most of it is dropped.
    void hear(const d3sound::Scene& s, const d3sound::Event* e, int n, const d3sound::Ears& ears);
    void render(float* out, int frames, int channels);   // -1..1
    snd::Mixer& mixer() { return *mix_; }       // for tests
    int64_t dropped() const { return dropped_.load(std::memory_order_relaxed); }   // events that found no place

private:
    void fill();                                // one more block at the inner rate
    struct Now { d3sound::Scene scene; d3sound::Ears ears; };
    static constexpr uint32_t kScenes = 8, kEvents = 256;   // powers of two
    Now scenes_[kScenes];
    d3sound::Event events_[kEvents];
    alignas(64) std::atomic<uint32_t> sceneIn_{0}, eventIn_{0};
    alignas(64) std::atomic<uint32_t> sceneOut_{0}, eventOut_{0};
    std::atomic<int64_t> dropped_{0};
    std::unique_ptr<snd::Mixer> mix_;
    // From the inner rate to that of the device; slowed down it runs like a tape, an octave lower.
    float hz_ = 48000, pace_ = 1, open_ = 0;
    static constexpr uint32_t kHeld = 256;
    float l_[kHeld] = {}, r_[kHeld] = {};
    uint32_t made_ = 0; double at_ = 0;
};

class Speaker {   // each platform has its own
public:
    virtual ~Speaker() = default;
    virtual void tick() {}                      // now and then, from the thread that draws: headphones may have been pulled out
};
std::unique_ptr<Speaker> openSpeaker(Synth& s);  // null: no sound here

}  // namespace app
