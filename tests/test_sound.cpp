// Built-in sound: events from contacts, modal synthesis, propagation, WAV.
#include <cinttypes>
#include <cmath>

#include "check.h"
#include "d3/core/hash.h"
#include "d3/physics/sound.h"

using namespace d3;
using namespace d3::phys;
using namespace d3::phys::d2;

struct Collect : ISoundSink {
    std::vector<SoundEvent> events;
    void onSoundEvent(const SoundEvent& e) override { events.push_back(e); }
};

int main() {
    const Material* mats = builtinMaterials();

    // 1. Speed of sound against the handbook: 331.3 m/s at 0 C, 343.2 at 20 C.
    CHECK(std::fabs(speedOfSound(0) - 331.3f) < 0.01f && std::fabs(speedOfSound(20) - 343.2f) < 0.1f, "speed of sound: %g, %g", speedOfSound(0), speedOfSound(20));

    // 2. A steel ball dropped on concrete: one Impact event whose impulse is the momentum
    //    the ball lost, m * v (restitution 0.3 -> m * v * 1.3).
    World w;
    {
        BodyDef gd; gd.type = BodyType::Static; gd.position = {0, -0.5f};
        ShapeDef gs; gs.material = kConcrete; gs.restitution = 0;
        w.addBox(w.createBody(gd), 50, 0.5f, gs);
    }
    BodyDef bd; bd.position = {0, 3.0f};
    int ball = w.createBody(bd);
    ShapeDef bs; bs.material = kSteel; bs.restitution = 0.3f; bs.density = 7850;
    w.addCircle(ball, {}, 0.1f, bs);
    Collect col;
    SoundRecorder rec(w, mats, kBuiltinMaterialCount, {10, 1});
    float vBefore = 0;
    int impacts = 0;
    SoundEvent first;
    for (int i = 0; i < 240; ++i) {
        float v = -w.linearVelocity(ball).y;
        w.step(1 / 240.0f);
        size_t had = col.events.size();
        emitSoundEvents(w, mats, kBuiltinMaterialCount, col);
        emitSoundEvents(w, mats, kBuiltinMaterialCount, rec);
        for (size_t k = had; k < col.events.size(); ++k)
            if (col.events[k].kind == SoundEvent::Impact && impacts++ == 0) { first = col.events[k]; vBefore = v; }
    }
    CHECK(impacts >= 1, "no impact event for a dropped ball");
    float m = w.mass(ball), want = m * vBefore * 1.3f;
    CHECK(std::fabs(first.impulse - want) / want < 0.03f, "impact impulse %g N*s, momentum change is %g", first.impulse, want);
    CHECK(std::fabs(first.speed - vBefore) / vBefore < 0.02f, "impact speed %g, ball was falling at %g", first.speed, vBefore);
    CHECK(first.materialA == &mats[kConcrete] && first.materialB == &mats[kSteel], "materials of the pair are wrong");
    CHECK(std::fabs(first.sizeB - std::sqrt(3.14159265f * 0.01f)) < 1e-4f, "body size %g", first.sizeB);

    // 3. Modal voice: pitch from material and size, decay from the loss factor.
    {
        ModalVoice v = impactVoice(mats[kSteel], 0.5f, 1.0f);
        CHECK(std::fabs(v.freq[0] - 1028.0f) < 0.5f && std::fabs(v.freq[1] / v.freq[0] - 2.756f) < 1e-4f, "steel bar 0.5 m: f1 = %g Hz", v.freq[0]);
        ModalVoice half = impactVoice(mats[kSteel], 0.25f, 1.0f);
        CHECK(std::fabs(half.freq[0] / v.freq[0] - 2.0f) < 1e-5f, "half the size must sound an octave higher");
        CHECK(impactVoice(mats[kWood], 0.5f, 1.0f).decay[0] > 5.0f * v.decay[0], "wood must ring out faster than steel");
        // render one mode and measure it
        ModalVoice one;
        one.freq[0] = 440.0f; one.decay[0] = 3.0f; one.gain[0] = 0.8f;
        std::vector<float> buf;
        const float rate = 48000;
        renderVoice(one, rate, 1.0f, buf, 0);
        int crossings = 0;
        for (size_t i = 1; i < 24000; ++i) crossings += (buf[i - 1] < 0) != (buf[i] < 0);
        CHECK(std::abs(crossings - 440) <= 1, "rendered tone: %d zero crossings in 0.5 s, 440 Hz gives 440", crossings);
        float peakEarly = 0, peakLate = 0;
        for (size_t i = 0; i < 480; ++i) peakEarly = std::fmax(peakEarly, std::fabs(buf[i]));
        for (size_t i = 24000; i < 24480; ++i) peakLate = std::fmax(peakLate, std::fabs(buf[i]));
        float ratio = peakLate / peakEarly, wantRatio = std::exp(-3.0f * 0.5f);
        CHECK(std::fabs(ratio - wantRatio) / wantRatio < 0.02f, "decay: amplitude ratio %g after 0.5 s, exp(-1.5) = %g", ratio, wantRatio);
        CHECK(std::fabs(peakEarly - 0.8f) < 0.01f, "initial amplitude %g, gain 0.8", peakEarly);
    }

    // 4. Propagation: delay = distance / c(T); a concrete wall takes its insulation per band.
    {
        World s;
        Arrival open = propagate(s, mats, kBuiltinMaterialCount, {0, 0}, {34.32f, 0}, 20.0f);
        CHECK(std::fabs(open.delay - 0.1f) < 1e-4f, "delay over 34.32 m at 20 C: %g s", open.delay);
        CHECK(std::fabs(open.gain[3] - 1.0f / 34.32f) < 1e-6f && open.blockers == 0, "spreading gain %g", open.gain[3]);
        Arrival cold = propagate(s, mats, kBuiltinMaterialCount, {0, 0}, {34.32f, 0}, -20.0f);
        CHECK(cold.delay > open.delay * 1.07f, "colder air must be slower: %g vs %g s", cold.delay, open.delay);
        BodyDef wd; wd.type = BodyType::Static; wd.position = {5, 0};
        ShapeDef ws; ws.material = kConcrete;
        s.addBox(s.createBody(wd), 0.1f, 5, ws);
        Arrival wall = propagate(s, mats, kBuiltinMaterialCount, {0, 0}, {10, 0}, 20.0f);
        float db125 = -20.0f * std::log10(wall.gain[0] * 10.0f), db8k = -20.0f * std::log10(wall.gain[6] * 10.0f);
        CHECK(wall.blockers == 1 && std::fabs(db125 - 35.0f) < 0.01f && std::fabs(db8k - 65.0f) < 0.01f, "concrete wall: %g dB at 125 Hz, %g dB at 8 kHz (table: 35, 65)", db125, db8k);
    }

    // 5. The recorder heard the ball: sound starts at impact time + distance / c, not before.
    {
        const std::vector<float>& buf = rec.buffer();
        size_t firstSound = 0;
        while (firstSound < buf.size() && buf[firstSound] == 0.0f) ++firstSound;
        float dist = length(Vec2{10, 1} - Vec2{first.x, first.y});
        float wantT = first.time + dist / speedOfSound(20);
        CHECK(!buf.empty() && std::fabs(float(firstSound) / 44100.0f - wantT) < 1e-3f, "first sound at %g s, expected %g", float(firstSound) / 44100.0f, wantT);
        std::vector<uint8_t> wav = encodeWav(buf, 44100);
        CHECK(wav.size() == 44 + buf.size() * 2 && wav[0] == 'R' && wav[8] == 'W' && wav[22] == 1 && wav[34] == 16, "WAV header");
        uint32_t rate = uint32_t(wav[24]) | uint32_t(wav[25]) << 8 | uint32_t(wav[26]) << 16;
        CHECK(rate == 44100, "WAV sample rate %u", rate);
        StateHash h;
        for (uint8_t b : wav) h.u8(b);
        std::printf("recorded %zu samples, WAV hash 0x%016" PRIx64 "\n", buf.size(), h.value());
        const uint64_t golden = 0x0623f970e56d66b3ULL;
        CHECK(h.value() == golden, "WAV hash 0x%016" PRIx64 " differs from golden 0x%016" PRIx64, h.value(), golden);
    }
    return finish("sound");
}
