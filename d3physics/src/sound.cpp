#include "d3/physics/sound.h"

#include <cstdio>

#include "d3/core/detmath.h"

namespace d3::phys {

using d2::Vec2;

float speedOfSound(float tC) { return 331.3f * std::sqrt(1.0f + tC / 273.15f); }

int emitSoundEvents(const d2::World& w, const Material* mats, int n, ISoundSink& sink, float minImpulse, float minSlideSpeed) {
    int sent = 0;
    auto mat = [&](int shape) -> const Material* {
        int m = w.shapeMaterial(shape);
        return (mats && m >= 0 && m < n) ? &mats[m] : nullptr;
    };
    for (const d2::ContactEvent& c : w.contactEvents()) {
        SoundEvent e;
        e.time = w.time();
        e.x = c.point.x; e.y = c.point.y;
        e.bodyA = c.bodyA; e.bodyB = c.bodyB;
        e.materialA = mat(c.shapeA); e.materialB = mat(c.shapeB);
        e.sizeA = std::sqrt(w.shapeArea(c.shapeA)); e.sizeB = std::sqrt(w.shapeArea(c.shapeB));
        if (c.began && c.normalImpulse >= minImpulse) {
            e.kind = SoundEvent::Impact;
            e.impulse = c.normalImpulse;
            e.speed = c.approachSpeed;
            sink.onSoundEvent(e);
            ++sent;
        } else if (!c.began && c.tangentSpeed >= minSlideSpeed) {
            e.kind = SoundEvent::Slide;
            e.impulse = c.normalImpulse;
            e.speed = c.tangentSpeed;
            sink.onSoundEvent(e);
            ++sent;
        }
    }
    return sent;
}

ModalVoice impactVoice(const Material& m, float size, float impulse) {
    static const float ratio[kModes] = {1.0f, 2.756f, 5.404f, 8.933f};
    ModalVoice v;
    float f1 = size > 0 ? 0.1028f * m.soundSpeed / size : 0.0f;
    float g = impulse;
    for (int k = 0; k < kModes; ++k) {
        v.freq[k] = f1 * ratio[k];
        v.decay[k] = 3.14159265358979323846f * v.freq[k] * m.lossFactor;
        v.gain[k] = g;
        g *= 0.5f;
    }
    return v;
}

void renderVoice(const ModalVoice& v, float rate, float seconds, std::vector<float>& buf, size_t start, const float* bandGain) {
    if (!(rate > 0) || !(seconds > 0)) return;
    size_t count = size_t(seconds * rate);
    if (buf.size() < start + count) buf.resize(start + count, 0.0f);
    for (int k = 0; k < kModes; ++k) {
        if (!(v.freq[k] > 0) || v.freq[k] >= 0.5f * rate || v.gain[k] == 0) continue;
        float g = v.gain[k];
        if (bandGain) {
            int best = 0;
            for (int b = 1; b < kBands; ++b)  // nearest band on a log scale: boundaries at f * sqrt(2)
                if (v.freq[k] > kBandHz[b] * 0.70710678f) best = b;
            g *= bandGain[best];
        }
        // decaying sine as a two-pole recurrence: y[n] = 2 r cos(w) y[n-1] - r^2 y[n-2]
        float s, c;
        det::sincos(6.28318530717958647692f * v.freq[k] / rate, s, c);
        float r = det::exp(-v.decay[k] / rate);
        float a1 = 2.0f * r * c, a2 = r * r;
        float y2 = 0.0f, y1 = g * r * s;  // y[0] = 0, y[1]
        for (size_t i = 1; i < count; ++i) {
            buf[start + i] += y1;
            float y = a1 * y1 - a2 * y2;
            y2 = y1; y1 = y;
        }
    }
}

Arrival propagate(const d2::World& w, const Material* mats, int n, Vec2 src, Vec2 listener, float tC, int ignoreA, int ignoreB) {
    Arrival a;
    a.distance = d2::length(listener - src);
    a.delay = a.distance / speedOfSound(tC);
    float spread = 1.0f / (a.distance > 1.0f ? a.distance : 1.0f);  // relative to 1 m
    for (float& g : a.gain) g = spread;
    if (a.distance < 1e-6f) return a;
    Vec2 dir = (listener - src) * (1.0f / a.distance), o = src;
    static const Material unknown;
    for (int guard = 0; guard < 64; ++guard) {
        Vec2 d = listener - o;
        if (d2::dot(d, dir) <= 1e-4f) break;
        d2::RayHit h = w.raycast(o, d);
        if (!h.hit) break;
        d2::RayHit e = w.raycastExit(h.shape, h.point + dir * 1e-4f, dir);
        if (h.body != ignoreA && h.body != ignoreB) {
            int mi = w.shapeMaterial(h.shape);
            const Material& m = (mats && mi >= 0 && mi < n) ? mats[mi] : unknown;
            for (int b = 0; b < kBands; ++b) a.gain[b] *= det::exp(-m.insulationDb[b] * 0.11512925464970228f);  // 10^(-R/20)
            ++a.blockers;
        }
        if (!e.hit) break;
        o = e.point + dir * 1e-4f;
    }
    return a;
}

std::vector<uint8_t> encodeWav(const std::vector<float>& samples, int rate) {
    std::vector<uint8_t> out;
    auto u32 = [&](uint32_t v) { for (int k = 0; k < 4; ++k) out.push_back(uint8_t(v >> (8 * k))); };
    auto u16 = [&](uint16_t v) { out.push_back(uint8_t(v)); out.push_back(uint8_t(v >> 8)); };
    auto tag = [&](const char* t) { for (int k = 0; k < 4; ++k) out.push_back(uint8_t(t[k])); };
    uint32_t bytes = uint32_t(samples.size()) * 2;
    tag("RIFF"); u32(36 + bytes); tag("WAVE");
    tag("fmt "); u32(16); u16(1); u16(1); u32(uint32_t(rate)); u32(uint32_t(rate) * 2); u16(2); u16(16);
    tag("data"); u32(bytes);
    for (float s : samples) {
        float c = s < -1.0f ? -1.0f : (s > 1.0f ? 1.0f : s);
        float scaled = c * 32767.0f;
        int v = int(scaled >= 0 ? scaled + 0.5f : scaled - 0.5f);
        u16(uint16_t(int16_t(v)));
    }
    return out;
}

bool writeWav(const std::string& path, const std::vector<float>& samples, int rate) {
    std::vector<uint8_t> bytes = encodeWav(samples, rate);
#ifdef _MSC_VER
    std::FILE* f = nullptr;
    if (fopen_s(&f, path.c_str(), "wb") != 0) f = nullptr;
#else
    std::FILE* f = std::fopen(path.c_str(), "wb");
#endif
    if (!f) return false;
    bool ok = std::fwrite(bytes.data(), 1, bytes.size(), f) == bytes.size();
    return std::fclose(f) == 0 && ok;
}

void SoundRecorder::onSoundEvent(const SoundEvent& e) {
    events_.push_back(e);
    if (e.kind != SoundEvent::Impact) return;  // sliding noise is left to D3 Sound
    Arrival a = propagate(w_, m_, n_, {e.x, e.y}, listener_, temperatureC, e.bodyA, e.bodyB);
    size_t start = size_t((e.time + a.delay) * float(rate_));
    for (int side = 0; side < 2; ++side) {
        const Material* m = side == 0 ? e.materialA : e.materialB;
        float size = side == 0 ? e.sizeA : e.sizeB;
        if (!m || !(size > 0) || size > 10.0f) continue;  // ground-sized bodies do not ring
        ModalVoice v = impactVoice(*m, size, e.impulse * gainPerNs);
        renderVoice(v, float(rate_), ringSeconds, buf_, start, a.gain);
    }
}

}  // namespace d3::phys
