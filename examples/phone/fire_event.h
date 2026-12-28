// What a fire or an explosion hands to the picture and the sound of the demo. Floats only; no graphics here.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

#include "d3/core/detmath.h"

namespace d3fire {

// A source of sparks, 8 floats. speed < 5 m/s: a fire that keeps throwing them, else a burst. life < 0: a burst of
// dark clods that live -life s and fall.
struct Ember  { float x, y, z, age, speed, count, seed, life; };
struct Scorch { float x, z, radius, strength; };                          // 4 floats
struct Boom   { float x, y, z, age, chargeKg, fuelKg, seed, spare; };     // 8 floats; spare: 1 = in water, -1 = in the soil
constexpr int kPuffs = 1200, kPuffFloats = 20, kFlames = 8, kGlows = 4, kShocks = 4, kShockFloats = 12, kEmbers = 16, kScorches = 8, kBooms = 4, kBoxes = 3, kBoxFloats = 24;
struct FrameData {   // each vector holds whole records of the structs named; native snapshot; capacity reserved once
    std::vector<float> puffs, flames, glows /*HotLight; of power -1: a crate that throws a shadow*/, shocks, embers, scorch, booms, boxes /*HotBox*/, fires, solids /*for live fire, live_fire.h*/, clock /*puffs that each flame has played, fire_cards.h*/;
    std::vector<uint8_t> matter[kBoxes], light[kBoxes];   // of HotVolumes, RGBA
    float weather[8] = {0, 0, 0, 0.5f, 293.15f, 0, 0, 0};   // wind x y z m/s; humidity 0..1; K; wetness of the ground 0..1; 1 at night; visibility, m
};

// Visibility, m, by relative humidity (I. Gultepe, J. A. Milbrandt 2010, their mean curve, valid above 30 %).
inline float visibility(float humidity) { return 1000 * std::max(0.3f, 192.30f - 41.46f * d3::det::log(100 * std::clamp(humidity, 0.3f, 1.0f))); }

// ---------------------------------------------------------------- what a blast does to somebody who watches it

struct FeelState { float heard[kBooms] = {}; float seed[kBooms] = {}; };   // by the seed of the boom: 1 = its bang was given
struct Feel { float dx, dy, dz, loud; };  // camera offset, m; bang loudness 0 = none, 30 far .. 60 near, given once per boom; duller with distance

// Overpressure of a charge in the open, kPa, after Sadovsky; for the shake only.
inline float feltPressure(float chargeKg, float r) {
    const float z = std::max(r, 0.5f) / d3::det::cbrt(std::max(chargeKg, 1e-3f));
    return 84 / z + 270 / (z * z) + 700 / (z * z * z);
}

// Shake and bang come with the sound, r / 343 s after the flash. How far the picture moves for so many kPa is by taste.
inline Feel feel(const float* booms, int n, float ex, float ey, float ez, FeelState& s) {
    Feel f{0, 0, 0, 0};
    FeelState now;
    n = std::min(n, kBooms);
    for (int i = 0; i < n; ++i) {
        const float* b = booms + i * 8;
        const float x = ex - b[0], y = ey - b[1], z = ez - b[2], r = std::sqrt(x * x + y * y + z * z), t = b[3] - r / 343.0f;
        float heard = 0;
        for (int k = 0; k < kBooms; ++k) if (s.heard[k] > 0 && s.seed[k] == b[6]) heard = 1;
        if (t >= 0) {
            if (heard == 0) { f.loud = std::max(f.loud, 30.0f + 30.0f / (1 + r / 25) * (b[7] > 0 ? 0.6f : 1.0f)); heard = 1; }
            const float a = std::min(0.22f, 0.016f * feltPressure(b[4], r)) * (b[7] > 0 ? 0.5f : 1.0f) * d3::det::exp(-t / 0.28f), p = 6.2831853f * b[6];
            f.dx += a * 0.7f * d3::det::sin(47.0f * t + p);
            f.dy += a * d3::det::sin(61.0f * t + 2 * p);
            f.dz += a * 0.7f * d3::det::sin(53.0f * t + 3 * p);
        }
        now.seed[i] = b[6]; now.heard[i] = heard;
    }
    s = now;
    return f;
}

// ---------------------------------------------------------------- what is left of a blast besides its gas

struct Charge { float x, y, z, fuelKg, chargeKg, depth, loose, wet, high; bool water; };   // high: m above the ground; loose, wet: of the soil

// The haze of a blast in water, burnt ground, sources of sparks and clods. For the eye only. No memory is taken after
// the constructor.
class After {
public:
    static constexpr int kMist = 60;

    After() { puffs_.reserve(size_t(kMist)); }
    // Of `all` parcels that a picture may have, how many are kept for this and not for the gas.
    static int share(int all) { return std::clamp(all / 8, 0, kMist); }
    void budget(int all) { most_ = share(all); while (int(puffs_.size()) > most_) puffs_.erase(puffs_.begin()); }

    void blast(const Charge& q) {
        ++count_;
        if (booms_ == kBooms) { for (int i = 1; i < kBooms; ++i) { boom_[i - 1] = boom_[i]; soil_[i - 1] = soil_[i]; } --booms_; }
        soil_[booms_] = q.high < 1 && !q.water ? q.loose * (1 + q.wet) * (q.depth > 0 ? 2.0f : 1.0f) : 0.0f;
        boom_[booms_++] = {q.x, q.y, q.z, 0, q.chargeKg, q.fuelKg, rnd(0, 0), q.water ? 1.0f : q.depth > 0 ? -1.0f : 0.0f};
        if (q.water) {
            // the finest of the spray: a column and a ring of haze, sizes after the crown that the water throws up itself
            const float w = d3::det::cbrt(std::max(q.chargeKg, 0.05f));
            const int n = std::min(40, most_);
            for (int i = 0; i < n; ++i) {
                const float a = 6.2831853f * rnd(i, 1), out = std::sqrt(rnd(i, 2)), up = rnd(i, 3), c = d3::det::cos(a), s = d3::det::sin(a);
                Smoke p{};
                p.x = q.x + 1.2f * w * out * c; p.z = q.z + 1.2f * w * out * s; p.y = q.y + 0.2f;
                p.vx = 3.0f * out * c; p.vz = 3.0f * out * s; p.vy = (3 + 17 * up) * (1 - 0.6f * out);
                p.size = (0.32f + 0.25f * rnd(i, 4)) * w; p.grow = 0.5f + 0.5f * rnd(i, 5); p.life = 1.2f + 2.4f * rnd(i, 6); p.thick = 1.1f; p.seed = rnd(i, 7); p.drag = 1.6f;
                put(p);
            }
            return;
        }
        if (q.high < 2 && q.depth <= 0) {
            if (scorches_ == kScorches) { for (int i = 1; i < kScorches; ++i) scorch_[i - 1] = scorch_[i]; --scorches_; }
            // soot of the products near the charge; a burning ball blackens what it touches
            scorch_[scorches_++] = {q.x, q.z, 1.2f * d3::det::cbrt(q.chargeKg) + 1.5f * d3::det::cbrt(q.fuelKg), 0};
        }
    }

    void step(float dt, float windX, float windZ) {
        time_ += dt;
        for (int i = 0; i < booms_; ++i) boom_[i].age += dt;
        while (booms_ > 0 && boom_[0].age > 14) { for (int i = 1; i < booms_; ++i) { boom_[i - 1] = boom_[i]; soil_[i - 1] = soil_[i]; } --booms_; }
        // the oldest burnt patch pales before its place is needed
        for (int i = 0; i < scorches_; ++i) {
            const float aim = i == 0 && scorches_ == kScorches ? 0 : 0.95f;
            scorch_[i].strength += std::clamp(aim - scorch_[i].strength, -0.7f * dt, 8 * dt);
        }
        if (scorches_ == kScorches && scorch_[0].strength <= 0) { for (int i = 1; i < scorches_; ++i) scorch_[i - 1] = scorch_[i]; --scorches_; }
        size_t kept = 0;
        for (size_t i = 0; i < puffs_.size(); ++i) {
            Smoke p = puffs_[i];
            p.age += dt;
            if (p.age >= p.life) continue;
            const float k = std::min(1.0f, p.drag * dt);
            p.vx += (windX - p.vx) * k; p.vz += (windZ - p.vz) * k; p.vy += (-0.8f - p.vy) * k;
            p.x += p.vx * dt; p.y += p.vy * dt; p.z += p.vz * dt;
            puffs_[kept++] = p;
        }
        puffs_.resize(kept);
    }

    int booms() const { return booms_; }
    int scorches() const { return scorches_; }

    // Adds its records to `f`, whose flames are there already.
    void write(FrameData& f) const {
        for (const Smoke& p : puffs_) {
            if (f.puffs.size() >= size_t(kPuffs * kPuffFloats)) break;
            const float t = p.age / p.life, r = p.size + p.grow * std::sqrt(p.age), thin = p.size / r;
            const float v[kPuffFloats] = {p.x, p.y, p.z, r, p.vx, p.vy, p.vz, 290, p.thick * thin / r, 0, 1, p.age, p.seed, 1, (1 - t) * std::min(1.0f, p.age * 20), 1 + 1.2f * thin, 0, 1, 0, 0};
            f.puffs.insert(f.puffs.end(), v, v + kPuffFloats);
        }
        auto ember = [&f](const Ember& e) { if (f.embers.size() < size_t(kEmbers) * 8) f.embers.insert(f.embers.end(), &e.x, &e.x + 8); };
        for (int i = 0; i < booms_; ++i) {
            const Boom& b = boom_[i];
            if (b.spare <= 0 && b.age < 2.4f) {
                if (b.fuelKg > 0) ember({b.x, b.y + 0.2f, b.z, b.age, 24, std::clamp(45 * b.fuelKg, 30.0f, 200.0f), b.seed, 1.8f});
                else ember({b.x, b.y + 0.1f, b.z, b.age, 55, std::clamp(70 * b.chargeKg, 30.0f, 200.0f), b.seed, 0.45f});
            }
            if (soil_[i] > 0.02f && !(b.fuelKg > 0) && b.age < 4) ember({b.x, b.y, b.z, b.age, 26, std::clamp(450 * soil_[i] * std::sqrt(b.chargeKg), 20.0f, 600.0f), std::fmod(b.seed + 0.37f, 1.0f), -3.0f});
            if (b.spare == 0 && !(b.fuelKg > 0) && b.age < 1.2f) ember({b.x, b.y + 0.1f, b.z, b.age, 85, std::clamp(44 * std::sqrt(b.chargeKg), 14.0f, 60.0f), std::fmod(b.seed + 0.71f, 1.0f), -1.0f});   // jets of dust, spark.vert.glsl
            f.booms.insert(f.booms.end(), &b.x, &b.x + 8);
        }
        for (size_t i = 0; i + 12 <= f.flames.size(); i += 12) {
            const float* q = &f.flames[i];
            ember({q[0], q[1] + 0.25f * q[5], q[2], float(std::fmod(time_, 3600.0)), 1.6f, std::clamp(q[4] * (q[11] > 0.5f ? 0.0003f : 0.0006f), 4.0f, 90.0f), q[10], 1.7f});
        }
        for (int i = 0; i < scorches_; ++i) f.scorch.insert(f.scorch.end(), &scorch_[i].x, &scorch_[i].x + 4);
    }

private:
    struct Smoke { float x, y, z, vx, vy, vz, age, life, size, grow, thick, seed, drag; };   // grow: m after 1 s; thick: optical depth through it at first
    void put(const Smoke& p) { if (most_ <= 0) return; if (int(puffs_.size()) >= most_) puffs_.erase(puffs_.begin()); puffs_.push_back(p); }
    float rnd(int i, uint32_t what) const {   // 0..1, by the number of the blast
        uint32_t h = count_ * 2654435761u ^ (uint32_t(i) * 2246822519u + what * 3266489917u);
        h ^= h >> 15; h *= 2246822519u; h ^= h >> 13; h *= 3266489917u; h ^= h >> 16;
        return float(h >> 8) / 16777216.0f;
    }

    std::vector<Smoke> puffs_;
    Boom boom_[kBooms] = {};
    float soil_[kBooms] = {};
    Scorch scorch_[kScorches] = {};
    int booms_ = 0, scorches_ = 0, most_ = share(600);
    uint32_t count_ = 0;
    double time_ = 0;
};

}  // namespace d3fire
