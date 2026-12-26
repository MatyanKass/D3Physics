// Engine, tyres and blows, made from oscillators and noise like in the web page; no recordings.
#pragma once
#include <atomic>
#include <cstdint>
#include <memory>
#include <vector>

namespace app {

// Makes the samples. set() and bang() may be called while another thread is in render().
class Synth {
public:
    explicit Synth(float rate = 48000);
    void rate(float hz);                        // before the first render()
    void set(float rpm, float load, float skid) { rpm_ = rpm; load_ = load; skid_ = skid; }
    void bang(float strength, float brightness);   // brightness 0..1
    void render(float* out, int frames, int channels);

private:
    struct Filter { float b0 = 0, b1 = 0, b2 = 0, a1 = 0, a2 = 0, x1 = 0, x2 = 0, y1 = 0, y2 = 0; float run(float x); };
    struct Bang { float gain = 0, fall = 1; int left = 0; uint32_t at = 0; Filter f; };
    void low(Filter& f, float hz, float q) const;
    std::atomic<float> rpm_{0}, load_{0}, skid_{0};
    static constexpr uint32_t kQueue = 16;
    struct { std::atomic<float> strength{0}, bright{0}; } queue_[kQueue];
    std::atomic<uint32_t> in_{0};
    uint32_t out_ = 0;
    float hz_ = 48000, phase_[3] = {}, freq_ = 20, eng_ = 0, cut_ = 700, tyre_ = 0, open_ = 0;
    uint32_t noiseAt_ = 0;
    std::vector<float> noise_;
    Filter engine_, squeal_;
    Bang bangs_[8];
    int nextBang_ = 0;
};

class Speaker {   // each platform has its own
public:
    virtual ~Speaker() = default;
    virtual void tick() {}                      // now and then, from the thread that draws: headphones may have been pulled out
};
std::unique_ptr<Speaker> openSpeaker(Synth& s);  // null: no sound here

}  // namespace app
