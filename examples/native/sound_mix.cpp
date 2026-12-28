#include "sound_mix.h"

#include <cstring>

namespace app::snd {

using namespace d3sound;

static V vec(const float* p) { return {p[0], p[1], p[2]}; }
static float dot(V a, V b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
// a sine by a parabola, x in turns, 0..1: its small odd harmonics are welcome here
static float wave(float x) { x = 2 * x - 1; return -4 * x * (1 - std::fabs(x)); }

enum { kShards, kRubble, kSplinters, kDirt, kBubbles, kCrumple };

// ---------------------------------------------------------------- places

void Emitter::render(const float* in, V r, float gain, float corner, float* L, float* R) {
    const float d = std::max(0.3f, std::sqrt(r.x * r.x + r.y * r.y + r.z * r.z));
    // r.x is to the right, r.z ahead
    const float angle = std::acos(clamp(r.x / d, -1, 1));
    const float want = std::min(d, 200.0f) / kAir * kRate, wantL = Ear::delay(kPi - angle) * kRate, wantR = Ear::delay(angle) * kRate;
    if (fresh) { away = want; dl = wantL; dr = wantR; fade = 0; fresh = false; gl = gr = gain; air.y = 0; }
    // nothing goes faster than half the sound here: a larger jump is a cut of the camera, and is faded over
    const bool jump = std::fabs(want - away) > 0.5f * kBlock;
    const float fade0 = fade;
    if (jump) { fade = std::max(0.0f, fade - 0.125f); if (fade <= 0) away = want; } else fade = std::min(1.0f, fade + 0.125f);
    const float to = jump ? away : want, toL = dl + (wantL - dl) * 0.12f, toR = dr + (wantR - dr) * 0.12f;
    air.hz(corner); ear[0].set(kPi - angle); ear[1].set(angle);
    const float lean = 0.28f * r.x / d;
    for (int t = 0; t < kBlock; ++t) line.put(in[t]);
    const float n = 1.0f / kBlock, g1 = gain;
    for (int t = 0; t < kBlock; ++t) {
        const float k = float(t + 1) * n, a = away + (to - away) * k, base = float(kBlock - t) + 2 + a, g = (gl + (g1 - gl) * k) * (fade0 + (fade - fade0) * k);
        L[t] += ear[0].run(line.smooth(base + dl + (toL - dl) * k)) * g * (1 - lean);
        R[t] += ear[1].run(line.smooth(base + dr + (toR - dr) * k)) * g * (1 + lean);
    }
    away = to; dl = toL; dr = toR; gl = gr = g1;
}

Mixer::Mixer() {
    for (CarVoice& c : car_) { c.tail.line.make(15); c.front.line.make(15); c.road.line.make(15); }
    hills_.make(17);
    for (Line& l : tail_) l.make(13);
    for (int i = 0; i < 2; ++i) { cut_[i].high(24); hum_[i].band(105, 1.4f); windHigh_[i].band(3400, 0.5f); tapF_[i].hz(1100); }
    for (Pole& p : tailF_) p.hz(1500);
    pondF_.band(900, 0.5f); spray_.band(4200, 0.45f); deep_.low(140, 0.9f); send_.low(1400);
    for (int i = 0; i < kFires; ++i) flame_[i].hiss.high(3200);
}

Pan Mixer::panOf(V at, float reach) const {
    const V r = rel(at); const float d = std::max(0.2f, far(r)), side = dot(r, right_) / d, front = dot(r, ahead_) / d;
    Pan p; p.angleR = std::acos(clamp(side, -1, 1)); p.angleL = kPi - p.angleR;
    // near by both ears get the same
    // and a little of the old way of panning: over two speakers the delay between the ears says little
    const float lean = 0.28f * side, g = 1 / std::max(d, reach); p.l = g * (1 - lean); p.r = g * (1 + lean);
    p.dl = int(Ear::delay(p.angleL) * kRate); p.dr = int(Ear::delay(p.angleR) * kRate);
    p.corner = airCorner(d, humid_) * mix(0.55f, 1, ramp(-0.6f, 0.4f, front));   // the shell of the ear shades what is behind
    return p;
}

// ---------------------------------------------------------------- what comes in

// All its floats are numbers: a place gone wild must not stay in the filters for ever.
template <class T> static bool sane(const T& v) {
    static_assert(sizeof(T) % 4 == 0);
    const unsigned char* p = reinterpret_cast<const unsigned char*>(&v);   // whole numbers among them are small: never like inf or nan, but for -1
    for (size_t i = 0; i < sizeof(T); i += 4) { uint32_t u; std::memcpy(&u, p + i, 4); if ((u & 0x7f800000u) == 0x7f800000u && u < 0xffffff00u) return false; }
    return true;
}

void Mixer::take(const Scene& s, const Ears& e) {
    if (!sane(s) || !sane(e)) return;
    if (!any_ || s.era != s_.era) {
        for (Voice& v : rub_) v.stop();
        for (CarVoice& c : car_) { c.tail.reset(); c.front.reset(); c.road.reset(); }
        for (Burst& b : burst_) b.life = 0;
        ear_ = was_ = vec(e.at);
    }
    s_ = s; e_ = e; any_ = true;
    // what slides on keeps its voice, by its body
    bool had[kRubs] = {};
    for (const Rub& r : s.rub) {
        if (r.body == 0 && r.force == 0) continue;
        const int key = r.body + 1; int k = -1;
        for (int i = 0; i < kRubs; ++i) if (rub_[i].on && rub_[i].key == key && !had[i]) k = i;
        if (k < 0) {
            for (int i = 0; i < kRubs; ++i) if (!rub_[i].on) { k = i; break; }
            if (k < 0) continue;
            Modes m; modesOf(r.matter, r.size, 1, rng_, m); m.crush = 0;
            rub_[k].start(m, 1, 0, panOf(vec(r.at)), 0, rng_); rub_[k].key = key;
        }
        had[k] = true;
        Pan p = panOf(vec(r.at)); rub_[k].near = r.matter == kCarBody; rub_[k].place(p);
        // the ground is a row of small bumps: the faster over it, the higher the sound; what rolls feels only the long ones
        const bool rolls = r.slide < 0.35f * r.roll, soft = r.on == kTurf || r.on == kSand;
        const float v = rolls ? r.roll : r.slide, wide = std::max({r.size[0], r.size[1], r.size[2]});
        const float force = (rolls ? 0.32f : 1.0f) * (soft ? 0.35f : 1.0f) * std::min(0.45f, 0.010f * std::pow(r.force * v, 0.42f)) * clamp(v * 1.5f, 0, 1);
        rub_[k].drive(force, rolls ? 90 + 55 * v : (soft ? 250.0f : 420.0f) + (soft ? 60.0f : 420.0f) * v, rolls ? 0.75f : 0.25f, rolls ? v / (2 * kPi * std::max(0.05f, wide)) * 2 : 3 + v * 2);
    }
    for (int i = 0; i < kRubs; ++i) if (!had[i]) rub_[i].drive(0, 400, 0, 0);
}

Voice* Mixer::freeVoice(float loud) {
    Voice* least = &voice_[0];
    for (Voice& v : voice_) { if (!v.on) return &v; if (v.loud < least->loud) least = &v; }
    return least->loud < 0.25f * loud ? least : nullptr;   // full: only for something much louder
}
void Mixer::strike(int matter, const float* half, float mass, float energy, V at, bool near, float share) {
    if (mute >> kBlows & 1) return;
    const Pan p = panOf(at);
    // a hundred times the energy is heard as three or four times as loud, not ten: the ear and the speaker have less room than the world
    static constexpr float level[] = {0.5f, 0.5f, 0.4f, 1.1f, 1.2f, 0.42f, 0.85f, 1.2f, 1.0f, 0.9f, 1.3f, 0.3f, 1.2f, 0.75f, 0.4f, 0.4f};
    // many at once: each a little softer, or a wall that falls would be one roar
    float& crowd = recent_[matter & 15]; const float room = 1 / std::sqrt(1 + 0.8f * crowd + 0.35f * crowd * crowd); crowd += 1;
    // the same blow shakes a heavy body less: shards against a car are taps, a wall is a crash
    const float gain = 0.42f * room * share * level[matter & 15] * std::min(4.0f, std::pow(energy / std::max(1.0f, mass / 100), 0.36f));
    const float loud = gain * p.l;
    if (loud < 0.0012f) return;
    Voice* v = freeVoice(loud);
    if (!v) return;
    Modes m; modesOf(matter, half, mass, rng_, m);
    // a harder blow presses longer over the bumps but shorter in all: Hertz, t ~ (m^2 / v)^(1/5)
    const float speed = mass > 0 ? std::sqrt(2 * energy / mass) : 3.0f, touch = m.touch * clamp(std::pow(std::max(mass, 0.05f) / 20, 0.33f), 0.35f, 2.5f) * clamp(std::pow(std::max(speed, 0.1f) / 3, -0.2f), 0.6f, 1.6f);
    v->start(m, gain, touch, p, int(far(rel(at)) / kAir * kRate), rng_); v->near = near;
}
void Mixer::burst(int kind, V at, float life, float rate, float gain, float size, float spread) {
    Burst* b = nullptr;
    for (Burst& q : burst_) if (q.life <= 0) { b = &q; break; }
    if (!b) { b = &burst_[0]; for (Burst& q : burst_) if ((q.life - q.t) * q.gain < (b->life - b->t) * b->gain) b = &q; }
    *b = {kind, -far(rel(at)) / kAir, life, rate, gain, size, spread, at, panOf(at)};
}
void Mixer::wash(V at, float gain, float hz, float life, bool near) {
    Wash* w = &wash_[0];
    for (Wash& q : wash_) { if (q.t < 0) { w = &q; break; } if (q.gain * (1 - q.t / q.life) < w->gain * (1 - w->t / w->life)) w = &q; }
    *w = {}; w->t = 0; w->life = life; w->gain = gain; w->hz = hz; w->wait = far(rel(at)) / kAir; w->near = near;
    w->pan = panOf(at); w->ear[0].set(w->pan.angleL); w->ear[1].set(w->pan.angleR); w->air.hz(w->pan.corner);
}

void Mixer::event(const Event& e) {
    if (!any_ || !sane(e)) return;
    const V at = vec(e.at); const float r = far(rel(at));
    const bool mine = e.mine > 0;
    switch (e.kind) {
        case Event::Hit: {
            const float crowd = recent_[e.a & 15], room = 1 / std::sqrt(1 + 0.8f * crowd + 0.35f * crowd * crowd);
            strike(e.a, e.size, e.mass, e.energy, at, mine, 1);
            if (mute >> kBlows & 1) break;
            if (e.a == kCarBody && e.energy > 250) {   // sheets fold
                burst(kCrumple, at, clamp(0.10f + 0.00002f * e.energy, 0.1f, 0.5f), 160, 0.22f * room * std::min(5.0f, std::pow(e.energy / 250, 0.4f)), 1, 0.5f);
                if (e.energy > 6000) burst(kShards, at, 0.6f, 40, 0.10f * room, 0.03f, 1);
            }
            break;
        }
        case Event::Break: {
            if (mute >> kBlows & 1) break;
            float& crowd = recent_[e.a & 15];
            const float n = clamp(e.speed, 1, 40), k = std::min(4.0f, std::pow(std::max(e.energy, 1.0f), 0.2f)) / std::sqrt(1 + 0.6f * crowd);
            if (e.a == kPane) {
                const float half[3] = {0.22f, 0.17f, 0.003f};   // it is in pieces before it can ring as a whole
                strike(kPane, half, 0, std::min(400.0f, 20 + e.energy), at, false, 0.7f);
                wash(at, 0.16f * k, 5200, 0.09f, false);
                burst(kShards, at, 0.9f, 18 + 9 * n, 0.15f * k, 0.09f, 1.2f);
            } else if (e.a == kWood) {
                const float half[3] = {0.35f, 0.05f, 0.012f};
                strike(kWood, half, 0, 30 + e.energy, at, false, 1);
                burst(kSplinters, at, 0.28f, 45, 0.35f * k, 0.3f, 0.4f);
            } else if (e.a == kSteel) {
                burst(kCrumple, at, 0.12f, 120, 0.12f * k, 1, 0.3f);
            } else {
                const float half[3] = {std::max(0.06f, 0.5f * e.size[0]), 0.06f, 0.06f};
                strike(e.a, half, 0, 10 + e.energy, at, false, 0.9f);
                wash(at, 0.10f * k, e.a == kClay ? 1500 : 1100, 0.14f, false);
                burst(kRubble, at, 1.0f, 12 + 4 * n, 0.12f * k, 0.12f, 0.8f);
            }
            break;
        }
        case Event::Splash: {
            if (mute >> kWater & 1) break;
            float& crowd = recent_[kWater & 15];
            const float k = std::min(3.0f, std::pow(e.energy / 50, 0.33f)), soft = 1 / (1 + crowd); crowd += 1;
            wash(at, 1.0f * k * soft, clamp(1500 / k, 420, 1700), clamp(0.28f * k, 0.25f, 1.3f), false);
            burst(kBubbles, at, clamp(0.35f * k, 0.3f, 1.4f), 90, 0.36f * k * soft, clamp(0.004f * k, 0.003f, 0.02f), 1.2f * k);
            // the hollow that shuts behind it
            Pan p = panOf(at); const float R = clamp(0.012f * k, 0.01f, 0.045f);
            for (float q : {1.0f, 0.8f}) if (float(rng_.unit()) < 0.8f) tick(bubbleHz(R * q), 9 + 2.0f / (10 * R), 0.5f * k * soft, p, 0.5f);
            break;
        }
        case Event::Landing: {
            if (mute >> kTyres & 1) break;
            const float k = std::min(2.2f, std::pow(e.speed, 0.8f) * 0.45f) * clamp(std::pow(e.mass / 1500, 0.2f), 0.7f, 1.6f);
            const Pan p = panOf(at, 3); const float seat = 0.7f - 0.45f * inside_;   // the seat takes it
            for (int i = 0; i < 4; ++i) tick(rng_.between(42, 62) * (1 + 0.55f * float(i)), 16 + 5 * float(i), seat * k / (1 + float(i)), p);
            if (e.speed > 2.5f) burst(kCrumple, at, 0.09f, 90, 0.07f * k, 1, 0.5f);
            break;
        }
        case Event::Blast: {
            if (mute >> kBlasts & 1) break;
            Boom* b = &boom_[0];
            for (Boom& q : boom_) { if (!q.on) { b = &q; break; } if (q.t > b->t) b = &q; }
            const bool petrol = e.a == 1, wet = e.b > 0, buried = e.b < 0;
            const float W = std::max(0.05f, e.energy + 0.1f * e.speed), R = std::max(3.0f, r), z = R / std::cbrt(W);
            *b = {};
            b->on = true; b->t = e.age - r / kAir;
            // M. A. Sadovsky 1952: kPa, and the time of overpressure, s: 1.35 ms * W^(1/6) * sqrt(R)
            b->peak = 84 / z + 270 / (z * z) + 700 / (z * z * z);
            b->time = 1.35e-3f * std::pow(W, 1 / 6.0f) * std::sqrt(R);
            // the ear stands 40 dB more than the speaker has: pressed together, 1 kPa comes near full, more goes into the limiter
            b->gain = 1.35f * std::pow(b->peak, 0.75f) * (petrol ? 0.6f : 1.0f) * (wet ? 0.55f : buried ? 0.75f : 1.0f);
            b->rise = wet || buried ? 700.0f : petrol ? 1400.0f : 20000.0f;
            b->rumble = (petrol ? 2.2f : 1.5f) * std::pow(b->peak, 0.73f); b->life = petrol ? 1.5f : 0.75f; b->hz = petrol ? 190.0f : 240.0f;
            b->pan = panOf(at); b->ear[0].set(b->pan.angleL); b->ear[1].set(b->pan.angleR);
            b->air.hz(std::min(b->rise, b->pan.corner)); b->body2.hz(std::min(4000.0f, b->pan.corner));
            if (wet) { wash(at, 2.2f, 520, 2.0f, false); burst(kBubbles, at, 2.6f, 110, 0.35f, 0.012f, 4); }
            else if (!petrol || buried) burst(kDirt, at, buried ? 5.0f : 3.6f, buried ? 85.0f : 50.0f, 0.42f, 0.02f, 9);
            // the ear itself: above some 2 kPa it is dull for a while and whistles
            const float hurt = clamp(std::log2(std::max(b->peak, 0.01f) / 1.8f) * 0.33f, 0, 1) * (1 - 0.5f * inside_);
            if (hurt > 0) { ring_ = std::max(ring_, hurt); }
            break;
        }
    }
}

// ---------------------------------------------------------------- the small ones

void Mixer::tick(float hz, float fall, float gain, const Pan& p, float rise) {
    // the shadow of the head at just this pitch
    constexpr float beta = 2 * kAir / 0.0875f; const float w = 2 * kPi * hz;
    auto shade = [&](float angle) { const float a = Ear::alpha(angle); return std::sqrt((a * a * w * w + beta * beta) / (w * w + beta * beta)); };
    const float air = 1 / std::sqrt(1 + square(hz / p.corner));
    pings_.add(l_, r_, int(rng_.next() & (kBlock - 1)), hz, fall, gain * p.l * air * shade(p.angleL), gain * p.r * air * shade(p.angleR), rise);
}
// Loudness of a bubble against its size: K. van den Doel, 2005: ~ r^1.5; the pitch rises as it comes up.
void Mixer::bubble(float r, float gain, const Pan& p) {
    const float d = bubbleFall(r);
    tick(bubbleHz(r), d, gain * rng_.between(0.3f, 1.0f), p, rng_.unit() < 0.35f ? 0.1f * d : 0.0f);
}
// A drop on the sheets of the own car.
void Mixer::drum(float gain) {
    const float g = gain * rng_.between(0.25f, 1), a = rng_.unit(), l = g * std::sqrt(1 - a), r = g * std::sqrt(a);
    const int at = int(rng_.next() & (kBlock - 1));
    cabPings_.add(nl_, nr_, at, rng_.between(140, 420), rng_.between(40, 80), l, r);
    cabPings_.add(nl_, nr_, at, rng_.between(700, 2600), rng_.between(180, 420), 0.6f * l, 0.6f * r);
}

void Mixer::bursts() {
    constexpr float dt = kBlock / kRate;
    for (Burst& b : burst_) {
        if (b.life <= 0) continue;
        b.t += dt;
        if (b.t < 0) continue;
        if (b.t > b.life) { b.life = 0; continue; }
        const float u = b.t / b.life;
        float rate = b.rate;
        switch (b.kind) {
            case kShards: rate *= u < 0.12f ? 3.0f : 1.6f * (1 - u); break;
            case kRubble: rate *= 1.8f * (1 - u) * (1 - u) + 0.1f; break;
            case kSplinters: rate *= 1.5f * (1 - u); break;
            // clods go up at tens of m/s and come back after seconds: few, then many, then the last
            case kDirt: rate *= 2.2f * ramp(0.10f, 0.42f, u) * (1 - ramp(0.5f, 1, u)); break;
            case kBubbles: rate *= 1.8f * (1 - u); break;
            default: rate *= 1.4f * (1 - u); break;
        }
        for (int n = rng_.count(rate * dt); n > 0; --n) {
            const V at{b.at.x + b.spread * rng_.white(), b.at.y, b.at.z + b.spread * rng_.white()};
            Pan p = b.pan;
            if (b.spread > 0.7f) p = panOf(at);
            const float g = b.gain * std::pow(rng_.unit() + 0.02f, 0.8f);   // few loud ones, many soft
            switch (b.kind) {
                case kShards: {   // a splinter of 1..9 cm and 4..6 mm, with free edges: rings high and short
                    const float a = b.size * rng_.between(0.2f, 1), f = clamp(0.95f * 5300 * 0.005f / (a * a) * 0.5f, 1400, rng_.between(7000, 13000));
                    const float d = rng_.between(18, 70);
                    tick(f, d, 1.5f * g, p); tick(f * rng_.between(1.6f, 1.9f), 1.6f * d, 0.8f * g, p); if (g > 0.4f * b.gain) tick(f * rng_.between(2.3f, 2.9f), 2.2f * d, 0.5f * g, p);
                    break;
                }
                case kRubble: { const float a = b.size * rng_.between(0.15f, 1), f = clamp(130 / a, 500, 5200); tick(f, 90 + 0.05f * f, 2.2f * g, p); tick(f * 1.53f, 160 + 0.06f * f, 1.4f * g, p); tick(rng_.between(110, 240), 60, 1.2f * g, p); break; }
                case kSplinters: { const float f = rng_.between(500, 3300); tick(f, 260, 2.2f * g, p); tick(f * 1.8f, 420, 1.6f * g, p); tick(rng_.between(180, 420), 70, 1.2f * g, p); break; }
                case kDirt: { const float f = rng_.between(140, 700); tick(f, 75, 1.8f * g, p); tick(f * rng_.between(3, 7), 330, 1.2f * g, p); break; }
                case kBubbles: { const float a = b.size * std::pow(rng_.between(0.12f, 1), 1.6f); bubble(std::max(a, 0.0006f), 1.2f * g, p); break; }
                default: { const float f = rng_.between(170, 2600); tick(f, 90 + 0.12f * f, 1.4f * g, p); tick(f * 2.41f, 300, g, p); break; }
            }
        }
    }
}

void Mixer::washes() {
    constexpr float dt = kBlock / kRate;
    for (Wash& w : wash_) {
        if (w.t < 0) continue;
        if (w.wait > 0) { w.wait -= dt; continue; }
        const float u = w.t / w.life, v = (w.t + dt) / w.life;
        auto shape = [&](float q) { return std::min(1.0f, q * 12) * square(std::max(0.0f, 1 - q)); };
        w.f.band(w.hz * (1.35f - 0.7f * u), 0.55f);
        const float g0 = w.gain * shape(u), g1 = w.gain * shape(v);
        float *L = w.near ? nl_ : l_, *R = w.near ? nr_ : r_;
        for (int t = 0; t < kBlock; ++t) {
            const float x = w.air.run(w.f.run(rng_.white()) * (g0 + (g1 - g0) * float(t) / kBlock));
            L[t + w.pan.dl] += w.ear[0].run(x) * w.pan.l; R[t + w.pan.dr] += w.ear[1].run(x) * w.pan.r; echo_[t] += 0.5f * x;
        }
        w.t += dt; if (w.t >= w.life) w.t = -1;
    }
}

// F. G. Friedlander 1946: p = P (1 - t/T) e^(-t/T); then the body of the hot cloud, low and slow.
void Mixer::booms() {
    constexpr float dt = 1 / kRate;
    for (Boom& b : boom_) {
        if (!b.on) continue;
        // when the front is here, all the rest steps back: by 14 dB for one that hurts, not at all for a far thud
        if (b.t >= -dt * kBlock && b.t < dt * kBlock) {
            const float deep = clamp(std::log2(std::max(b.peak, 0.01f) / 0.35f) / 3.4f, 0, 1);
            duckTo_ = std::min(duckHold_ > 0 ? duckTo_ : 1.0f, 1 - 0.8f * deep); duckHold_ = std::max(duckHold_, 0.15f + 0.35f * deep);
        }
        b.body.low(mix(70, b.hz, std::exp(-std::max(b.t, 0.0f) / (0.5f * b.life))), 0.8f);
        for (int t = 0; t < kBlock; ++t, b.t += dt) {
            float x = 0, y = 0;
            if (b.t >= 0) {
                const float u = b.t / b.time;
                if (u < 12) x = b.gain * (1 - u) * std::exp(-u);
                y = b.rumble * std::min(1.0f, b.t * 60) * std::exp(-b.t / b.life);
            }
            const float n = y > 1e-5f ? b.body2.run(b.body.run(rng_.white())) * y * 3.2f : 0;
            const float s = b.air.run(x) + n;
            // a small speaker has no 30 Hz: the overtones of the bent wave let the ear add it
            const float z = 0.75f * bend(1.4f * s) + 0.35f * s;
            bl_[t + b.pan.dl] += b.ear[0].run(z); br_[t + b.pan.dr] += b.ear[1].run(z); echo_[t] += 60 * z;
        }
        if (b.t > 7 * b.life + 0.5f) b.on = false;
    }
}

// ---------------------------------------------------------------- cars

void Mixer::tyres(CarVoice& c, const Car& s, float* out) {
    Tyres& q = c.tyres;
    const float k = ease(0.05f), v = std::fabs(s.speed), heavy = s.length > 2.6f ? 1.0f : 0.0f;
    q.v += (v - q.v) * k; q.hard += (s.hard - q.hard) * k; q.sand += (s.sand - q.sand) * k; q.turf += (s.turf - q.turf) * k; q.wet += (s.wet - q.wet) * k;
    q.wade += (s.wade - q.wade) * ease(0.08f); q.plough += (s.plough - q.plough) * k;
    const float hard = clamp(q.hard, 0, 1.6f), loose = clamp(q.sand + q.turf, 0, 1.6f), wet = clamp(q.wet, 0, 1);
    // about 35 dB for ten times the speed; the horn of tread and road has its peak near 1 kHz (U. Sandberg, Euronoise 2003)
    const float speed = std::pow(q.v / 25, 1.75f), slow = clamp(q.v / 25, 0, 2);
    const float road = 0.62f * hard * speed, tread = 0.20f * hard * speed * (1 + 1.5f * heavy), low = 0.95f * (hard + 1.3f * loose) * std::pow(slow, 1.4f), soft = 0.8f * loose * std::pow(slow, 1.1f), spray = 0.50f * wet * hard * slow * slow, shush = 0.35f * std::min(3.0f, std::sqrt(q.plough)), wash = 0.12f * std::min(2.2f, std::pow(q.wade, 0.6f));
    q.road.band(mix(980, 760, heavy), 0.75f); q.tread.band(clamp(q.v / (heavy > 0 ? 0.045f : 0.030f), 60, 3000), 5); q.rumble.band(85, 0.8f);
    q.soft.band(q.sand > q.turf ? 620.0f : 260.0f, 0.55f); q.spray.high(3000); q.shush.band(900, 0.5f); q.wash.band(mix(620, 1100, clamp(q.v / 12, 0, 1)), 0.45f);
    // rubber sticks and slips: a cry of some hundred Hz to 1.2 kHz, two axles that never agree
    const float cry = clamp((s.squeal - 0.25f) / 3.5f, 0, 1);
    float cry0[2] = {q.cry[0], q.cry[1]}, step[2];
    for (int i = 0; i < 2; ++i) {
        q.cry[i] += (cry * (i ? 0.7f : 1.0f) - q.cry[i]) * ease(cry > q.cry[i] ? 0.035f : 0.07f);
        q.walk[i] += (rng_.white() * 0.5f - q.walk[i]) * 0.02f;
        const float hz = mix(i ? 760.0f : 905.0f, i ? 470.0f : 560.0f, heavy) * (1 + 0.35f * q.walk[i] - 0.10f * clamp(s.squeal / 12, 0, 1) + 0.12f * cry);
        q.bend[i] += (hz - q.bend[i]) * (q.bend[i] > 0 ? 0.08f : 1.0f); step[i] = q.bend[i] / kRate;
    }
    for (int t = 0; t < kBlock; ++t) {
        const float w = rng_.white(), u = float(t) / kBlock;
        float x = road * q.road.run(w) + tread * q.tread.run(w) + low * q.rumble.run(w) + soft * q.soft.run(w) + spray * q.spray.run(w) + shush * q.shush.run(w) + wash * q.wash.run(w);
        for (int i = 0; i < 2; ++i) {
            q.at[i] += step[i] * (1 + 0.10f * w); if (q.at[i] >= 1) q.at[i] -= 1;
            const float g = cry0[i] + (q.cry[i] - cry0[i]) * u;
            if (g > 1e-4f) { const float a = wave(q.at[i]); float two = q.at[i] * 2; two -= std::floor(two); x += 0.55f * g * bend(2.2f * (a + 0.45f * wave(two))) * (0.75f + 0.25f * w); }
        }
        out[t] = x;
    }
    // stones and grains that fly
    if (loose > 0.05f && q.v > 0.5f) {
        const Pan p = panOf(vec(s.at), 3);
        for (int n = rng_.count(kBlock / kRate * std::min(170.0f, (9 * q.v + 40 * q.plough) * loose)); n > 0; --n) tick(rng_.between(q.sand > q.turf ? 1800.0f : 500.0f, q.sand > q.turf ? 6500.0f : 2600.0f), rng_.between(500, 1400), 1.1f * rng_.unit() * rng_.unit() * (0.3f + slow), p);
    }
}

void Mixer::cars() {
    float tail[kBlock], front[kBlock], road[kBlock];
    for (int i = 0; i < kCars; ++i) {
        CarVoice& c = car_[i]; const Car& s = s_.car[i];
        const float was = c.level;
        if (s.preset != c.preset) {   // out with the old one first
            c.level = std::max(0.0f, c.level - 0.04f);
            if (c.level <= 0) { c.preset = s.preset; if (s.preset >= 0) { c.engine.start(s.preset); c.tail.reset(); c.front.reset(); c.road.reset(); c.tyres = {}; } }
            if (c.preset < 0) continue;
        } else if (s.preset < 0) continue;
        else c.level = std::min(1.0f, c.level + 0.02f);
        const V at = vec(s.at), nose = vec(s.ahead), eye = rel(at);
        const float r = far(eye);
        if (i > 0 && r > 190) continue;
        const float half = s.length, cab = i == 0 ? inside_ : 0;
        EngineIn in; in.rpm = s.rpm; in.load = s.load; in.gas = s.gas; in.idle = s.idle; in.most = s.most; in.sunk = s.sunk; in.brake = s.brake; in.speed = s.speed; in.gear = s.gear;
        c.engine.render(in, tail, front);
        tyres(c, s, road);
        const bool noEngine = mute >> kEngines & 1, noTyres = mute >> kTyres & 1;
        for (int t = 0; t < kBlock; ++t) { const float g = was + (c.level - was) * float(t) / kBlock; tail[t] *= noEngine ? 0 : g; front[t] *= noEngine ? 0 : g; road[t] *= noTyres ? 0 : g; echo_[t] += 0.9f * tail[t] + 0.15f * front[t]; }
        auto place = [&](float along) { return V{eye.x + nose.x * along, eye.y + nose.y * along, eye.z + nose.z * along}; };
        auto turned = [&](V v) { return V{dot(v, right_), v.y, dot(v, ahead_)}; };
        const float corner = airCorner(r, humid_);
        const V back = place(-half), hood = place(0.75f * half);
        // in the cab the engine comes through the floor and the wall, not round the car
        auto level = [&](V v, float gain, float reach) { return gain / std::max(far(v), reach); };
        // the mouth sounds mostly away from the car
        const float behind = 0.72f + 0.28f * clamp(dot(back, nose) / std::max(far(back), 0.3f), -1, 1);
        c.tail.render(tail, turned(back), level(back, mix(0.105f * behind, 0.026f, cab), 2), corner, l_, r_);
        c.front.render(front, turned(hood), level(hood, mix(0.13f, 0.022f, cab), 2), corner, cab > 0.5f ? nl_ : l_, cab > 0.5f ? nr_ : r_);
        c.road.render(road, turned(eye), level(eye, mix(1.45f, 0.65f, cab), 2.5f), corner, l_, r_);
        if (cab > 0.5f) for (int t = 0; t < kBlock; ++t) { const float x = 0.006f * tail[t] + 0.018f * road[t]; nl_[t] += x; nr_[t] += x; }
        if (i > 0) continue;
        // ---- only the player's
        const Pan p = panOf(at, 2);
        if (!noTyres && s.jolt > 0.9f && rng_.unit() < 0.0025f * s.jolt) { const float g = 0.16f * std::min(4.0f, s.jolt) * (1 - 0.65f * inside_); tick(rng_.between(70, 130), 45, 2.0f * g, p); tick(rng_.between(300, 700), 130, 0.6f * g, p); }
        if (mute >> kWater & 1) continue;
        constexpr float dt = kBlock / kRate;
        if (s.wade > 0.02f) for (int n = rng_.count(dt * std::min(140.0f, 50 * std::pow(s.wade, 0.7f))); n > 0; --n) bubble(0.0012f + 0.010f * std::pow(rng_.unit(), 2.5f), 0.16f, p);
        if (s.sunk > 0.05f) {   // the exhaust blows big bubbles
            const Pan q = panOf({at.x - nose.x * half, at.y, at.z - nose.z * half}, 2);
            for (int n = rng_.count(dt * s.sunk * (9 + 26 * clamp(s.rpm / s.most, 0, 1))); n > 0; --n) bubble(rng_.between(0.009f, 0.038f), 0.32f * s.sunk, q);
        }
        if (s.drips > 0 && s.wade <= 0) for (int n = rng_.count(dt * 9 * s.drips); n > 0; --n) bubble(rng_.between(0.0009f, 0.0024f), 0.12f, p);
        const float drops = s.drops + 260 * s_.rain;
        for (int n = rng_.count(dt * std::min(320.0f, drops)); n > 0; --n) drum(0.075f * (inside_ > 0.5f ? 1.0f : 3.0f / std::max(3.0f, r)));
    }
}

// ---------------------------------------------------------------- air, water, fire

void Mixer::wind() {
    const bool quiet = mute >> kWind & 1;
    if (rng_.unit() < 0.004f) gustAim_ = rng_.unit();
    gust_ += (gustAim_ - gust_) * ease(0.7f);
    // pressure goes with the square of the speed; what the ears hear in a wind grows even a little faster
    const float v = air_ * (0.75f + 0.5f * gust_), aim = quiet ? 0 : 0.18f * std::pow(v / 30, 2.2f), blow = far(vec(s_.wind)), leaves = quiet ? 0 : 0.010f * std::min(14.0f, square(blow / 5)) * (0.4f + 1.2f * gust_) + 0.0012f;
    const float g0 = windG_, h0 = leafG_;
    windG_ += (aim - windG_) * ease(0.08f); leafG_ += (leaves - leafG_) * ease(0.3f);
    for (int e = 0; e < 2; ++e) {
        windF_[e].low(clamp(140 + 17 * v * (0.8f + 0.4f * gust_), 100, 1500), 0.75f);
        float* to = e ? r_ : l_; float* in = e ? nr_ : nl_;
        const float cab = inside_;
        for (int t = 0; t < kBlock; ++t) {
            const float u = float(t) / kBlock, w = rng_.white(), a = windF_[e].run(w) * (g0 + (windG_ - g0) * u) * 2.2f;
            to[t] += a * (1 - 0.6f * cab) + windHigh_[e].run(w) * (h0 + (leafG_ - h0) * u); in[t] += 0.30f * cab * a;
        }
    }
}

void Mixer::water() {
    if (mute >> kWater & 1) return;
    constexpr float dt = kBlock / kRate;
    const Pan p = panOf(vec(s_.pond), 5), q = panOf(vec(s_.spray), 3);
    // small waves run up the beach: a wash that swells and falls, and bubbles
    if (rng_.unit() < 0.003f) swellAim_ = square(rng_.unit());
    swell_ += (swellAim_ - swell_) * ease(0.5f);
    const float live = std::min(0.9f, std::sqrt(s_.waves / 0.02f));
    // a shower: as the root of its power while light, then level off (a car in the pond brings down 10 kW), so that it stays under the engine
    const float light = 0.06f * std::sqrt(s_.falling / 20), soft = light / std::sqrt(square(0.15f) + square(light));
    const float g0 = pondG_, h0 = sprayG_, d0 = deepG_;
    pondG_ += (0.9f * live * (0.35f + swell_) - pondG_) * ease(0.15f);
    sprayG_ += (0.15f * soft - sprayG_) * ease(0.05f);
    deepG_ += (0.25f * under_ - deepG_) * ease(0.1f);
    const float pl = pondL_, pr = pondR_, sl = sprayL_, sr = sprayR_, k = ease(0.1f), sh = 0.35f;
    auto lean = [&](const Pan& a, bool right) { return (right ? a.r : a.l) * (1 + sh * std::cos(right ? a.angleR : a.angleL)); };
    pondL_ += (lean(p, false) - pondL_) * k; pondR_ += (lean(p, true) - pondR_) * k; sprayL_ += (lean(q, false) - sprayL_) * k; sprayR_ += (lean(q, true) - sprayR_) * k;
    if (g0 + pondG_ > 1e-4f || h0 + sprayG_ > 1e-4f || d0 + deepG_ > 1e-4f) for (int t = 0; t < kBlock; ++t) {
        const float u = float(t) / kBlock, w = rng_.white(), a = pondF_.run(w) * (g0 + (pondG_ - g0) * u), b = spray_.run(w) * (h0 + (sprayG_ - h0) * u), c = deep_.run(w) * (d0 + (deepG_ - d0) * u);
        l_[t] += a * mix(pl, pondL_, u) + b * mix(sl, sprayL_, u) + c; r_[t] += a * mix(pr, pondR_, u) + b * mix(sr, sprayR_, u) + c;
    }
    for (int n = rng_.count(dt * std::min(45.0f, 16 * live * (0.3f + swell_))); n > 0; --n) bubble(0.0015f + 0.007f * square(rng_.unit()), 0.9f, p);
    for (int n = rng_.count(dt * std::min(160.0f, 2.2f * s_.falling)); n > 0; --n) bubble(rng_.between(0.0006f, 0.0032f), 0.10f, q);
}

void Mixer::fires() {
    if (mute >> kFire & 1) return;
    constexpr float dt = kBlock / kRate;
    const float blow = far(vec(s_.wind));
    for (int i = 0; i < kFires; ++i) {
        Flame& f = flame_[i]; const Fire& s = s_.fire[i];
        const float was = f.power;
        if (s.power > 0) { f.at = vec(s.at); f.wide = std::max(0.2f, s.wide); f.gas = s.gas; }
        f.power += (s.power - f.power) * ease(0.15f);
        if (f.power < 50 && was < 50) continue;
        // it puffs at 1.5 / sqrt(D) Hz (B. M. Cetegen, T. A. Ahmed 1993); the roar is the heat released unevenly, below some 400 Hz
        const float puff = 1.5f / std::sqrt(f.wide), P = f.power / 90000;
        if (rng_.unit() < 2.5f * puff * (1 + 0.12f * blow) * dt) f.aim = rng_.between(0.35f, 1.5f + 0.05f * blow);
        const float a = f.flick; f.flick += (f.aim - f.flick) * ease(0.05f / puff);
        const Pan p = panOf(f.at, 1.5f);
        f.roar.low(clamp(330 / std::sqrt(f.wide) * (0.7f + 0.5f * f.flick), 90, 700), 0.7f);
        f.soft.hz(p.corner);
        const float g = 0.8f * std::pow(P, 0.55f) * (1 + 0.03f * blow), h = 0.055f * std::pow(P, 0.5f) * (f.gas == 1 ? 1.8f : 1.0f);
        const float gl = p.l * (1 + 0.12f * std::cos(p.angleL)), gr = p.r * (1 + 0.12f * std::cos(p.angleR));
        if (f.gl == 0) { f.gl = gl; f.gr = gr; }
        for (int t = 0; t < kBlock; ++t) {
            const float u = float(t) / kBlock, m = a + (f.flick - a) * u, w = rng_.white(), x = f.soft.run(f.roar.run(w) * g * m + f.hiss.run(w) * h * (0.55f + 0.45f * m));
            l_[t] += x * mix(f.gl, gl, u); r_[t] += x * mix(f.gr, gr, u);
        }
        f.gl = gl; f.gr = gr;
        // wood: steam and gas burst its cells; many small ones, few loud
        const float wood = f.gas == 0 ? 1.0f : f.gas == 1 ? 0.0f : 0.12f;
        for (int n = rng_.count(dt * wood * std::min(26.0f, 13 * std::sqrt(P)) * (0.5f + 0.7f * f.flick)); n > 0; --n) {
            const float c = 0.14f * std::min(9.0f, std::pow(rng_.unit() + 0.004f, -0.62f)), hz = rng_.between(900, 5200);
            tick(hz, rng_.between(500, 1500), c, p); tick(hz * rng_.between(1.3f, 2.4f), rng_.between(700, 2200), 0.8f * c, p);
            if (c > 0.4f) { tick(rng_.between(260, 620), 130, 0.8f * c, p); burst(kSplinters, f.at, 0.09f, 50, 0.10f * c, 0.3f, 0); }
        }
    }
}

// ---------------------------------------------------------------- the hills answer

void Mixer::echo() {
    if (clock_ % 16 == 0) for (int i = 0; i < kHills; ++i) {   // six slopes behind the track, 190 m from the middle of the map
        const float a = 0.5f + 1.0472f * float(i), R = 178 + 14 * std::sin(2.7f * float(i));
        const V at{R * std::cos(a), 6, R * std::sin(a)}; const V d = rel(at); const float r = std::max(20.0f, far(d)), side = dot(d, right_) / r;
        tapAt_[i] = std::min(2 * r / kAir * kRate, 120000.0f); const float g = 0.55f / r;
        tapL_[i] = g * (1 - 0.55f * side); tapR_[i] = g * (1 + 0.55f * side);
    }
    static constexpr int size[kTail] = {4127, 5333, 6451, 7919};   // samples; about 1.4 s to fall by 60 dB
    for (int t = 0; t < kBlock; ++t) {
        hills_.put(send_.run(echo_[t] + 1e-15f));
        float l = 0, r = 0;
        for (int i = 0; i < kHills; ++i) {   // a slope is rough and deep: it answers over some 30 m of way
            const uint32_t d = uint32_t(tapAt_[i]);
            const float x = 0.40f * hills_.get(d) + 0.33f * hills_.get(d + 1511) + 0.25f * hills_.get(d + 3803);
            l += x * tapL_[i]; r += x * tapR_[i];
        }
        l = tapF_[0].run(l); r = tapF_[1].run(r);
        float v[kTail], sum = 0;
        for (int i = 0; i < kTail; ++i) { v[i] = tailF_[i].run(tail_[i].get(uint32_t(size[i]))); sum += v[i]; }
        for (int i = 0; i < kTail; ++i) tail_[i].put((i & 1 ? r : l) + 0.0006f * echo_[t] + 1e-15f + 0.55f * (v[i] - 0.5f * sum));
        l_[t] += l + 0.45f * (v[0] + v[2]); r_[t] += r + 0.45f * (v[1] + v[3]);
    }
}

// ---------------------------------------------------------------- together

int Mixer::voices() const { int n = pings_.living + cabPings_.living; for (const Voice& v : voice_) n += v.on; for (const Voice& v : rub_) n += v.on; for (const CarVoice& c : car_) n += c.preset >= 0; for (const Boom& b : boom_) n += b.on; for (const Wash& w : wash_) n += w.t >= 0; return n; }

void Mixer::block(float* L, float* R) {
    if (!any_) { std::memset(L, 0, sizeof(float) * kBlock); std::memset(R, 0, sizeof(float) * kBlock); return; }
    ++clock_;
    for (float& v : recent_) v *= 1 - ease(0.18f);
    // the head: smoothed, as its place comes with the pictures
    const V to = vec(e_.at); const V d{to.x - ear_.x, to.y - ear_.y, to.z - ear_.z};
    const float k = far(d) > 12 ? 1.0f : ease(0.03f);
    ear_ = {ear_.x + d.x * k, ear_.y + d.y * k, ear_.z + d.z * k};
    const V a = vec(e_.ahead); const float flat = std::max(1e-3f, std::hypot(a.x, a.z)), q = k >= 1 ? 1.0f : ease(0.05f);
    ahead_ = {ahead_.x + (a.x / flat - ahead_.x) * q, 0, ahead_.z + (a.z / flat - ahead_.z) * q};
    const float n = std::max(1e-3f, std::hypot(ahead_.x, ahead_.z)); ahead_.x /= n; ahead_.z /= n;
    right_ = {-ahead_.z, 0, ahead_.x};
    // the air that passes the head
    const V go{(ear_.x - was_.x) * kRate / kBlock, 0, (ear_.z - was_.z) * kRate / kBlock}; was_ = ear_;
    const float past = std::hypot(go.x - s_.wind[0], go.z - s_.wind[2]);
    if (past < 120) air_ += (past - air_) * ease(0.15f);
    inside_ += (e_.inside - inside_) * ease(0.05f); under_ += (e_.under - under_) * ease(0.04f);

    cars(); wind(); water(); fires(); washes(); bursts(); booms();
    for (Voice& v : voice_) if (v.on) { const bool in = v.near && inside_ > 0.5f; v.render(blow_[in ? 2 : 0], blow_[in ? 3 : 1], echo_, 0.35f); }
    if (!(mute >> kBlows & 1)) for (Voice& v : rub_) if (v.on) { const bool in = v.near && inside_ > 0.5f; v.render(blow_[in ? 2 : 0], blow_[in ? 3 : 1], echo_, 0.2f); }
    {   // a heap that falls is a hundred blows, but it must stay under a blast: together they are held to one loudness
        float top = 0, sum = 0; for (auto& b : blow_) for (int t = 0; t < kBlock; ++t) { top = std::max(top, std::fabs(b[t])); sum += b[t] * b[t]; }
        blowE_ += (sum / kBlock - blowE_) * ease(0.06f);   // the first knock passes, what goes on is held
        const float most = std::min(1.0f, 0.16f / std::sqrt(blowE_ + 1e-9f)), g0 = blowG_, g1 = std::min(most, 0.9f / std::max(top, 0.9f));
        blowG_ += (g1 - blowG_) * (g1 < blowG_ ? 0.5f : ease(0.15f));
        float* to[4] = {l_, r_, nl_, nr_};
        for (int i = 0; i < 4; ++i) {
            for (int t = 0; t < kBlock; ++t) to[i][t] += blow_[i][t] * (g0 + (blowG_ - g0) * float(t + 1) / kBlock);
            std::memmove(blow_[i], blow_[i] + kBlock, sizeof(float) * kLate); std::memset(blow_[i] + kLate, 0, sizeof(float) * kBlock);
        }
    }
    pings_.render(l_, r_); cabPings_.render(nl_, nr_);
    echo();

    // the walls of the cab, the water over the head, the ear after a blast
    if (ring_ > 0) { deaf_ = std::max(deaf_, ring_); }
    const float corner = 20000 * std::pow(900.0f / 20000, inside_), sea = 20000 * std::pow(420.0f / 20000, under_), dull = 20000 * std::pow(1500.0f / 20000, std::min(1.0f, deaf_));
    const float duck0 = duck_;
    if (duckHold_ > 0) { duckHold_ -= kBlock / kRate; duck_ += (duckTo_ - duck_) * 0.6f; } else duck_ += (1 - duck_) * ease(0.28f);
    float out[2][kBlock], peak = 0;
    for (int e = 0; e < 2; ++e) {
        float* x = e ? r_ : l_; float* y = e ? nr_ : nl_; float* z = e ? br_ : bl_;
        cabF_[e].low(corner, 0.6f); seaF_[e].low(sea, 0.7f); deafF_[e].low(dull, 0.6f);
        const float g = 1 - 0.42f * inside_, boom = 0.3f * inside_, duck = 1 - 0.45f * std::min(1.0f, deaf_), wet = 1 - 0.35f * under_;
        for (int t = 0; t < kBlock; ++t) {
            const float back = duck0 + (duck_ - duck0) * float(t + 1) / kBlock, o = cabF_[e].run(x[t] * back + z[t]), v = (o * g + boom * hum_[e].run(o) + y[t] * back) * wet;
            out[e][t] = cut_[e].run(deafF_[e].run(seaF_[e].run(v)) * duck) * 0.80f;
        }
        std::memmove(x, x + kBlock, sizeof(float) * kLate); std::memset(x + kLate, 0, sizeof(float) * kBlock);
        std::memmove(y, y + kBlock, sizeof(float) * kLate); std::memset(y + kLate, 0, sizeof(float) * kBlock);
        std::memmove(z, z + kBlock, sizeof(float) * kLate); std::memset(z + kLate, 0, sizeof(float) * kBlock);
    }
    if (deaf_ > 1e-3f) {
        const float g = 0.012f * std::min(1.0f, deaf_);
        for (int t = 0; t < kBlock; ++t) { ringAt_ += 5200 / kRate; if (ringAt_ >= 1) ringAt_ -= 1; const float x = g * std::sin(2 * kPi * ringAt_); out[0][t] += x; out[1][t] += 0.8f * x; }
        deaf_ *= 1 - ease(1.1f);
    } else deaf_ = 0;
    ring_ = 0;
    std::memset(echo_, 0, sizeof echo_);

    // The limiter: a block late, so it knows what comes. The gain at the seam of two blocks fits both, and between the
    // seams it goes straight: so no sample can pass 0.89 (-1 dB).
    for (int e = 0; e < 2; ++e) for (int t = 0; t < kBlock; ++t) { if (!(std::fabs(out[e][t]) < 1e6f)) out[e][t] = 0; peak = std::max(peak, std::fabs(out[e][t])); }
    const float most = 0.89f, now = std::max(peak, lastPeak_), fits = now > most ? most / now : 1.0f, g0 = limit_;
    limit_ = std::min(fits, limit_ + (1 - limit_) * ease(0.35f));
    for (int t = 0; t < kBlock; ++t) { const float g = g0 + (limit_ - g0) * float(t + 1) / kBlock; L[t] = last_[0][t] * g; R[t] = last_[1][t] * g; }
    std::memcpy(last_, out, sizeof last_); lastPeak_ = peak;
}

}  // namespace app::snd
