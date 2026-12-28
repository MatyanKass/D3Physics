// Which film of fire is shown where: turns the standing flames and the petrol balls of a FrameData into cards. How large a
// flame is, how fast it puffs and how far it leans come from the physics (HotFlame, Boom, the wind); the films (film.h) give
// what it looks like. For the picture only: nothing here is read back.
#pragma once

#include "film.h"
#include "fire_event.h"

namespace d3fire {

struct Card {               // the uniforms of film.vert/frag, 32 floats
    float foot[4], axis[4], up[4], frame[4], move[4], glow[4], tint[4];
    float film, far, radius, spare;   // number of the film; distance from the eye; m around its middle that it covers
};
constexpr int kCardFloats = 32, kCards = 32;
static_assert(sizeof(Card) == kCardFloats * 4);

enum FilmKind { Pool, Pool4, Pool8, Wood, Wood4, Carpet, GasFilm, BallFilm, ChargeFilm, kFilms };
inline int filmKind(const char* name) {
    const char* names[kFilms] = {"pool", "pool4", "pool8", "crate", "crate4", "carpet", "gas", "ball", "charge"};
    for (int i = 0; i < kFilms; ++i) if (!std::strcmp(name, names[i])) return i;
    return -1;
}

// Frames that each fire has played. Keeps its place when the fire grows, as the rate of its film then changes.
class FilmClock {
public:
    void step(const FrameData& f, float dt, std::vector<float>& out) {
        out.clear();
        Seat now[kFlames];
        const int n = std::min(int(f.flames.size() / 12), kFlames);
        for (int i = 0; i < n; ++i) {
            const float* p = &f.flames[size_t(i) * 12];
            now[i] = {p[10], p[10] * 977.0f};
            for (const Seat& s : seats_) if (s.seed == p[10]) now[i].at = s.at;
            now[i].at = std::fmod(now[i].at + dt * p[6], 4096.0f);   // in puffs
            out.push_back(now[i].at);
        }
        std::copy(now, now + kFlames, seats_);
    }
private:
    struct Seat { float seed = -1, at = 0; };
    Seat seats_[kFlames];
};

// The cards as seen from `eye`, the farthest first. films: by FilmKind, null where there is none.
inline int cards(const FrameData& f, const d3film::Film* const* films, float ex, float ey, float ez, float back, Card* out, int most) {
    int n = 0;
    auto put = [&](const Card& c) { if (n < most && c.foot[3] > 0.01f) out[n++] = c; };
    const float night = f.weather[6];
    for (int i = 0; i < int(f.flames.size() / 12) && i < int(f.clock.size()); ++i) {
        const float* p = &f.flames[size_t(i) * 12];
        const float D = std::max(p[3], 0.1f), kw = std::max(p[4] / 1000, 1.0f), gas = p[11], seed = p[10];
        const float dx = ex - p[0], dz = ez - p[2], dy = ey - (p[1] + 0.3f * p[5]), flat = std::max(std::sqrt(dx * dx + dz * dz), 0.05f);
        const float tx = dx / flat, tz = dz / flat;   // towards the eye
        const float wind = std::sqrt(p[8] * p[8] + p[9] * p[9]), wx = wind > 0.01f ? p[8] / wind : 1, wz = wind > 0.01f ? p[9] / wind : 0;
        // the same shape is found at the same speed over sqrt(size); the films are of 0.5 m
        const float tongue = gas > 1.5f && D > 1.6f ? 0.25f : 1.0f;   // a wide film burns in tongues, each leans by itself
        const float like = wind * std::sqrt(0.5f / (D * tongue)), aside = std::fabs(wx * tz - wz * tx);
        const bool low = gas > 1.5f;                                    // a film of petrol: lower than wide
        const int calm = gas > 1.5f ? (low ? Carpet : Pool) : gas > 0.5f ? GasFilm : Wood;
        int windy = gas > 0.5f && gas < 1.5f ? -1 : like > 5.5f ? Pool8 : like > 1.6f ? (gas > 1.5f ? Pool4 : Wood4) : -1;
        if (windy >= 0 && !films[windy]) windy = films[Pool4] ? int(Pool4) : -1;
        const float share = windy >= 0 ? std::clamp((aside - 0.35f) * 5, 0.0f, 1.0f) : 0;
        for (int pass = 0; pass < 2; ++pass) {
            const int kind = pass ? windy : calm; const float part = pass ? share : 1 - share;
            if (kind < 0 || part <= 0) continue;
            const d3film::Film* q = films[kind];
            if (!q) q = films[Pool];
            if (!q) continue;
            // leaning: the wind over the speed of the gas in the flame, 1.9 Q^0.2 m/s (McCaffrey); a film taken in wind leans by itself
            const float lean = std::min(wind / (1.9f * d3::det::pow(kw * tongue * tongue, 0.2f)), 1.5f), own = q->lean;
            const float size = D / q->size, tall = std::max(p[5], 0.3f * D);
            const float stand = pass ? size : std::clamp(tall / q->tall, 0.6f * size, 1.5f * size), shear = (lean - own) * (pass ? 0.5f : tongue < 1 ? 1.2f : 0.8f);
            Card c{};
            float ax = tz, az = -tx;   // across the view
            if (pass) { ax = wx; az = wz; }
            else if (std::fmod(seed * 31, 1.0f) > 0.5f) { ax = -ax; az = -az; }
            const float high = q->high * stand, steep = std::clamp(dy / flat, 0.0f, 3.0f), tip = std::min(steep, 1.0f) * 0.45f;
            const float board = gas < 0.5f ? 0.3f : 0;   // the power of a crate sits in its middle, the flames stand on its lid
            const float set[4] = {p[0], p[1] + board, p[2], part}; std::copy(set, set + 4, c.foot);
            const float axis[4] = {ax, 0, az, q->wide * size}; std::copy(axis, axis + 4, c.axis);
            const float up[4] = {wx * shear * high - tx * tip * high * 0.6f, high, wz * shear * high - tz * tip * high * 0.6f, q->foot / q->wide}; std::copy(up, up + 4, c.up);
            // one puff of a fire of this width takes sqrt(D) / 1.5 s; so many frames of the film are one puff of its own
            const float frames = q->rate * std::sqrt(q->size) / 1.5f, at = std::fmod((f.clock[size_t(i)] + p[6] * back) * frames + seed * 640 + 8 * float(q->n), float(q->n));
            const int k = std::min(int(at), q->n - 1);
            const float sink = std::min(0.5f * D * steep / std::sqrt(1 + steep * steep), 0.45f * D) / high;
            const float frame[4] = {float(k), float((k + 1) % q->n), at - float(k), sink}; std::copy(frame, frame + 4, c.frame);
            const float move[4] = {q->moveX, q->moveY, 0.55f * D, (gas < 0.5f ? 0.3f : 0.9f) * D}; std::copy(move, move + 4, c.move);
            // a camera opens up at night
            const float glow[4] = {q->light, (gas > 0.5f && gas < 1.5f ? 0.5f : 1.0f) * (gas > 0.5f && gas < 1.5f ? 1.0f : 1.5f - 0.3f * night), gas > 1.5f ? 1.8f : gas > 0.5f ? 0.8f : 1.6f, 0}; std::copy(glow, glow + 4, c.glow);
            const float tint[4] = {gas > 0.5f && gas < 1.5f ? 1.0f : 0.12f, 0.16f, high, 0}; std::copy(tint, tint + 4, c.tint);
            c.film = float(q - films[kind] ? Pool : kind); c.far = std::sqrt(flat * flat + dy * dy); c.radius = 0.6f * std::max(high * (1 + std::fabs(shear)), q->wide * size);
            if (low && D > 1.6f) {
                // A wide film of petrol burns as a ragged line of many short tongues: five smaller pictures in different moments
                // stand all over it, side by side as seen from here, near and far.
                const Card whole = c;
                for (int m = 0; m < 5; ++m) {
                    const auto hash = [&](float a) { return std::fmod(seed * 91 + a * float(m + 1), 1.0f); };
                    const float over = (float(m) - 2 + 0.7f * (hash(0.618f) - 0.5f)) * 0.17f * D, near = (hash(0.755f) - 0.5f) * 0.5f * D, big = 0.56f + 0.16f * hash(0.382f), up_ = 0.48f + 0.36f * hash(0.569f);
                    c = whole; c.foot[0] += tz * over + tx * near; c.foot[2] += -tx * over + tz * near;
                    const float way = !pass && (m & 1) ? -big : big; c.axis[0] *= way < 0 ? -1.0f : 1.0f; c.axis[2] *= way < 0 ? -1.0f : 1.0f; c.axis[3] *= big;
                    for (int j = 0; j < 3; ++j) c.up[j] *= up_;
                    const int k2 = (k + m * q->n / 5 + m) % q->n; c.frame[0] = float(k2); c.frame[1] = float((k2 + 1) % q->n); c.frame[3] = std::min(0.45f, whole.frame[3] * big / up_);
                    c.tint[2] *= up_; c.far = std::max(0.0f, whole.far - near); c.radius *= std::max(big, up_);
                    put(c);
                }
                // their feet are one low sheet of flame: the whole width twice, pressed flat
                for (int m = 0; m < 2; ++m) {
                    const float near = (m ? -0.12f : 0.16f) * D, flat_ = 0.27f - 0.05f * float(m), wide = 0.92f;
                    c = whole; c.foot[0] += tx * near; c.foot[2] += tz * near;
                    const float way = !pass && m ? -wide : wide; c.axis[0] *= way < 0 ? -1.0f : 1.0f; c.axis[2] *= way < 0 ? -1.0f : 1.0f; c.axis[3] *= wide;
                    for (int j = 0; j < 3; ++j) c.up[j] *= flat_;
                    const int k2 = (k + (2 * m + 1) * q->n / 4) % q->n; c.frame[0] = float(k2); c.frame[1] = float((k2 + 1) % q->n); c.frame[3] = std::min(0.45f, whole.frame[3] / flat_);
                    c.tint[2] *= flat_; c.far = std::max(0.0f, whole.far - near); c.radius *= wide;
                    put(c);
                }
                continue;
            }
            put(c);
            if (gas < 0.5f && pass == 0) {   // and they creep up the side that is seen
                const float side = (std::fmod(seed * 53, 1.0f) - 0.5f) * 0.45f * D;
                c.foot[0] += tx * 0.60f * D - tz * side; c.foot[1] -= 0.55f; c.foot[2] += tz * 0.60f * D + tx * side; c.foot[3] *= 0.8f;
                c.axis[0] = -c.axis[0]; c.axis[2] = -c.axis[2]; c.axis[3] *= 0.75f; c.up[1] *= 0.7f; c.far = std::max(0.0f, c.far - 0.6f * D);
                const int k2 = (k + q->n / 2) % q->n; c.frame[0] = float(k2); c.frame[1] = float((k2 + 1) % q->n); c.frame[3] = 0; c.tint[3] = 0.30f;
                put(c);
            }
        }
    }
    for (size_t i = 0; i + 8 <= f.booms.size(); i += 8) {
        const float* b = &f.booms[i];
        const bool petrol = b[5] > 0;
        const d3film::Film* q = films[petrol ? BallFilm : ChargeFilm];
        if (!q || b[7] != 0) continue;   // in water or in the soil
        // sizes go with the cube root of the fuel (A. F. Roberts 1982), times of what rises by its own heat with the root of the size
        const float size = petrol ? d3::det::cbrt(b[5] / 2.8f) : 1.3f * d3::det::cbrt(b[4]), life = (b[3] + back) / std::sqrt(size) + (petrol ? 0.0f : 0.12f), end = q->rate;
        // Before its top comes to the ceiling of the calculation the film runs slower and slower, and the picture as a whole
        // grows from its foot at the pace the cloud had
        const float easy = petrol ? 3.0f : 1.8f, soft = 0.9f, late = std::max(0.0f, life - easy), age = std::min(life, easy) + soft * (1 - d3::det::exp(-late / soft)), missed = life - age;
        const float dx = ex - b[0], dy = ey - b[1] - 3 * size, dz = ez - b[2], flat = std::max(std::sqrt(dx * dx + dz * dz), 0.5f), tx = dx / flat, tz = dz / flat;
        const float at = d3::det::pow(std::clamp((age - 0.03f) / end, 0.0f, 1.0f), 1 / 1.7f) * float(q->n - 1);
        const int k = std::min(int(at), q->n - 2);
        const float grown = (q->wide0 + (1 - q->wide0) * std::clamp(age / end, 0.0f, 1.0f)) * (1 + 0.13f * missed), left = std::max(0.0f, 1 - missed / 8), high = q->high * size * grown;
        // the wind takes along what floats; the foot, that still burns, stays behind for a while
        const float t = b[3], tx_ = f.weather[0] * 0.7f * t, tz_ = f.weather[2] * 0.7f * t, away = std::sqrt(tx_ * tx_ + tz_ * tz_), reach = 0.9f * high, tie = away > reach ? 1 - reach / away : 0;
        Card c{};
        const float foot[4] = {b[0] + tx_ * tie, b[1], b[2] + tz_ * tie, left > 0 ? 1.0f : 0.0f}; std::copy(foot, foot + 4, c.foot);
        const float turn = std::fmod(b[6] * 13, 1.0f) > 0.5f ? -1.0f : 1.0f;
        const float axis[4] = {tz * turn, 0, -tx * turn, q->wide * size * grown}; std::copy(axis, axis + 4, c.axis);
        const float up[4] = {tx_ * (1 - tie), high, tz_ * (1 - tie), q->foot / q->wide}; std::copy(up, up + 4, c.up);
        const float frame[4] = {float(k), float(k + 1), at - float(k), std::min(1.2f * size * std::max(dy, 0.0f) / (flat + std::max(dy, 0.0f)), 1.2f * size) / high}; std::copy(frame, frame + 4, c.frame);
        const float move[4] = {q->moveX, q->moveY, 3.5f * size, 4 * size}; std::copy(move, move + 4, c.move);
        const float glow[4] = {q->light, 1 + 0.3f * night, left * left, petrol ? 1.0f : 2.0f}; std::copy(glow, glow + 4, c.glow);
        c.tint[2] = high; c.film = petrol ? BallFilm : ChargeFilm; c.far = std::sqrt(flat * flat + dy * dy); c.radius = 0.75f * std::max(high + away * (1 - tie), q->wide * size * grown);
        put(c);
    }
    std::sort(out, out + n, [](const Card& a, const Card& b) { return a.far > b.far; });
    return n;
}

}  // namespace d3fire
