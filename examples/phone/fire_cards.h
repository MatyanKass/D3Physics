// Which film of fire is shown where: turns the standing flames and the petrol balls of a FrameData into cards. How large a
// flame is, how fast it puffs and how far it leans come from the physics (HotFlame, Boom, the wind); the films (film.h) give
// what it looks like. For the picture only: nothing here is read back.
#pragma once

#include "film.h"
#include "fire_event.h"
#include "live_fire.h"

namespace d3fire {

struct Card {               // the uniforms of film.vert/frag, 32 floats
    float foot[4], axis[4], up[4], frame[4], move[4], glow[4], tint[4];
    float film, far, radius, spare;   // number of the film; distance from the eye; m around its middle that it covers
};
constexpr int kCardFloats = 32, kCards = 32;
static_assert(sizeof(Card) == kCardFloats * 4);

enum FilmKind { Pool, Pool4, Pool8, Wood, Wood4, Petrol, Petrol4, Petrol8, GasFilm, BallFilm, ChargeFilm, kFilms };
inline int filmKind(const char* name) {
    const char* names[kFilms] = {"pool", "pool4", "pool8", "crate", "crate4", "petrol", "petrol4", "petrol8", "gas", "ball", "charge"};
    for (int i = 0; i < kFilms; ++i) if (!std::strcmp(name, names[i])) return i;
    return -1;
}

// The films of petrol on the ground hold the smoke that comes off the whole sheet too: how high and how far down the wind they
// reach, m, for a sheet D m wide with flames `tall` m high. Beyond that the smoke is parcels (demo.cpp).
struct Reach { float high, along; };
inline float petrolStand(float D, float tall) { return std::clamp(tall / D / 0.35f, 0.8f, 1.25f); }
inline Reach petrolReach(float D, float tall, float wind) {
    const float like = wind * std::sqrt(6 / D);
    return like > 1.8f ? Reach{1.28f * D * petrolStand(D, tall), 1.66f * D} : Reach{1.92f * D * petrolStand(D, tall), 1e3f};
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
inline int cards(const FrameData& f, const d3film::Film* const* films, float ex, float ey, float ez, float back, Card* out, int most, const LiveFire* live = nullptr) {
    int n = 0;
    auto put = [&](const Card& c) { if (n < most && c.foot[3] > 0.01f) out[n++] = c; };
    const float night = f.weather[6];
    for (int i = 0; i < int(f.flames.size() / 12) && i < int(f.clock.size()); ++i) {
        const float* p = &f.flames[size_t(i) * 12]; const float film = 1 - (live ? live->shows(p[0], p[1], p[2]) : 0.0f); if (film < 0.01f) continue;
        const float D = std::max(p[3], 0.1f), kw = std::max(p[4] / 1000, 1.0f), gas = p[11], seed = p[10];
        const float dx = ex - p[0], dz = ez - p[2], dy = ey - (p[1] + 0.3f * p[5]), flat = std::max(std::sqrt(dx * dx + dz * dz), 0.05f);
        const float tx = dx / flat, tz = dz / flat;   // towards the eye
        const float wind = std::sqrt(p[8] * p[8] + p[9] * p[9]), wx = wind > 0.01f ? p[8] / wind : 1, wz = wind > 0.01f ? p[9] / wind : 0;
        // the same shape is found at the same speed over sqrt(size); the films are of 0.5 m, those of petrol of 6 m
        const bool low = gas > 1.5f;                                    // a sheet of petrol
        const float like = wind * std::sqrt((low ? 6.0f : 0.5f) / D), aside = std::fabs(wx * tz - wz * tx);
        const int calm = low ? Petrol : gas > 0.5f ? GasFilm : Wood;
        int windy = gas > 0.5f && gas < 1.5f ? -1 : low ? (like > 5.5f ? Petrol8 : like > 1.8f ? Petrol4 : -1) : like > 5.5f ? Pool8 : like > 1.6f ? Wood4 : -1;
        if (windy >= 0 && !films[windy]) windy = low ? (films[Petrol8] ? int(Petrol8) : -1) : films[Pool4] ? int(Pool4) : -1;
        const float share = windy < 0 ? 0.0f : low ? 1.0f : std::clamp((aside - 0.35f) * 5, 0.0f, 1.0f);
        for (int pass = 0; pass < 2; ++pass) {
            const int kind = pass ? windy : calm; const float part = (pass ? share : 1 - share) * film;
            if (kind < 0 || part <= 0) continue;
            const d3film::Film* q = films[kind];
            if (!q) q = films[Pool];
            if (!q) continue;
            // leaning: the wind over the speed of the gas in the flame, 1.9 Q^0.2 m/s (McCaffrey); a film taken in wind leans by itself
            const float lean = std::min(wind / (1.9f * d3::det::pow(kw, 0.2f)), 1.5f), own = q->lean;
            const float size = D / q->size, tall = std::max(p[5], 0.3f * D);
            const float stand = low ? size * petrolStand(D, tall) : pass ? size : std::clamp(tall / q->tall, 0.6f * size, 1.5f * size), shear = (lean - own) * (low ? pass ? 0.25f : 0.6f : pass ? 0.5f : 0.8f);
            Card c{};
            float ax = tz, az = -tx;   // across the view
            float brief = 1;           // looked at along the wind the film of a sheet still faces the eye, only narrower
            if (pass && low) { const float way = tz * wx - tx * wz < 0 ? -1.0f : 1.0f; ax = tz * way; az = -tx * way; brief = std::max(aside, 0.55f); }
            else if (pass) { ax = wx; az = wz; }
            else if (std::fmod(seed * 31, 1.0f) > 0.5f) { ax = -ax; az = -az; }
            const float high = q->high * stand, steep = std::clamp(dy / flat, 0.0f, 3.0f), tip = std::min(steep, 1.0f) * 0.45f;
            const float board = gas < 0.5f ? 0.3f : 0;   // the power of a crate sits in its middle, the flames stand on its lid
            const float set[4] = {p[0], p[1] + board, p[2], part}; std::copy(set, set + 4, c.foot);
            const float axis[4] = {ax, 0, az, q->wide * size * brief}; std::copy(axis, axis + 4, c.axis);
            const float up[4] = {wx * shear * high - tx * tip * high * 0.6f, high, wz * shear * high - tz * tip * high * 0.6f, q->foot / q->wide}; std::copy(up, up + 4, c.up);
            // one puff of a fire of this width takes sqrt(D) / 1.5 s; so many frames of the film are one puff of its own
            const float frames = q->rate * std::sqrt(q->size) / 1.5f, at = std::fmod((f.clock[size_t(i)] + p[6] * back) * frames + seed * 640 + 8 * float(q->n), float(q->n));
            const int k = std::min(int(at), q->n - 1);
            const float sink = std::min(0.5f * D * steep / std::sqrt(1 + steep * steep), 0.45f * D) / high;
            const float frame[4] = {float(k), float((k + 1) % q->n), at - float(k), sink}; std::copy(frame, frame + 4, c.frame);
            const float move[4] = {q->moveX, q->moveY, 0.55f * D, (gas < 0.5f ? 0.3f : 0.9f) * D}; std::copy(move, move + 4, c.move);
            // a camera opens up at night
            const float glow[4] = {q->light, (gas > 0.5f && gas < 1.5f ? 0.5f : 1.0f) * (gas > 0.5f ? 1.0f : 1.5f - 0.3f * night), low ? 1.3f : gas > 0.5f ? 0.8f : 1.6f, low ? 1.0f : 0.0f}; std::copy(glow, glow + 4, c.glow);
            const float tint[4] = {low ? 0.0f : gas > 0.5f ? 1.0f : 0.12f, 0.16f, high, 0}; std::copy(tint, tint + 4, c.tint);
            c.film = float(q - films[kind] ? Pool : kind); c.far = std::sqrt(flat * flat + dy * dy); c.radius = 0.6f * std::max(high * (1 + std::fabs(shear)), q->wide * size);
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
        if (!q || b[7] != 0 || (live && live->shows(b[0], b[1] + 0.3f, b[2]) > 0.5f)) continue;   // in water or in the soil
        // sizes go with the cube root of the fuel (A. F. Roberts 1982), times of what rises by its own heat with the root of the size
        const float size = petrol ? d3::det::cbrt(b[5] / 2.8f) : 1.3f * d3::det::cbrt(b[4]), life = (b[3] + back) / std::sqrt(size) + (petrol ? 0.0f : 0.12f), end = q->rate;
        // Before its top comes to the ceiling of the calculation the film runs slower and slower, and the picture as a whole
        // grows from its foot at the pace the cloud had
        const float easy = petrol ? 3.0f : 1.8f, soft = 0.9f, late = std::max(0.0f, life - easy), age = std::min(life, easy) + soft * (1 - d3::det::exp(-late / soft)), missed = life - age;
        const float dx = ex - b[0], dy = ey - b[1] - 3 * size, dz = ez - b[2], flat = std::max(std::sqrt(dx * dx + dz * dz), 0.5f), tx = dx / flat, tz = dz / flat;
        const float at = d3::det::pow(std::clamp((age - 0.03f) / end, 0.0f, 1.0f), 1 / 1.7f) * float(q->n - 1);
        const int k = std::min(int(at), q->n - 2);
        const float grown = (q->wide0 + (1 - q->wide0) * std::clamp(age / end, 0.0f, 1.0f)) * (1 + 0.13f * missed), left = std::max(0.0f, 1 - missed / 8),
            burst = petrol ? 0.0f : d3::det::exp(-b[3] / 0.30f),   // a charge first throws its cloud out low and wide, then the heat lifts it
            high = q->high * size * grown * (1 - 0.38f * burst), broad = q->wide * size * grown * (1 + 0.45f * burst);
        // the wind takes along what floats; the foot, that still burns, stays behind for a while
        const float t = b[3], tx_ = f.weather[0] * 0.7f * t, tz_ = f.weather[2] * 0.7f * t, away = std::sqrt(tx_ * tx_ + tz_ * tz_), reach = 0.9f * high, gone = std::clamp((t / std::sqrt(size) - 0.8f) / 1.8f, 0.0f, 1.0f),
                    tie = std::max(away > reach ? 1 - reach / away : 0.0f, gone);   // by then it has left the ground and drifts as a whole
        Card c{};
        const float foot[4] = {b[0] + tx_ * tie, b[1], b[2] + tz_ * tie, left > 0 ? 1.0f : 0.0f}; std::copy(foot, foot + 4, c.foot);
        const float turn = std::fmod(b[6] * 13, 1.0f) > 0.5f ? -1.0f : 1.0f;
        const float axis[4] = {tz * turn, 0, -tx * turn, broad}; std::copy(axis, axis + 4, c.axis);
        const float up[4] = {tx_ * (1 - tie), high, tz_ * (1 - tie), q->foot / q->wide}; std::copy(up, up + 4, c.up);
        const float frame[4] = {float(k), float(k + 1), at - float(k), std::min(1.2f * size * std::max(dy, 0.0f) / (flat + std::max(dy, 0.0f)), 1.2f * size) / high}; std::copy(frame, frame + 4, c.frame);
        const float move[4] = {q->moveX, q->moveY, 3.5f * size, 4 * size}; std::copy(move, move + 4, c.move);
        const float glow[4] = {q->light, 1 + 0.3f * night, left * left, petrol ? 1.0f : 2.0f}; std::copy(glow, glow + 4, c.glow);
        c.tint[2] = high; c.tint[3] = petrol ? 0.55f * gone : 0.0f; c.film = petrol ? BallFilm : ChargeFilm; c.far = std::sqrt(flat * flat + dy * dy); c.radius = 0.75f * std::max(high + away * (1 - tie), broad);
        put(c);
    }
    std::sort(out, out + n, [](const Card& a, const Card& b) { return a.far > b.far; });
    return n;
}

}  // namespace d3fire
