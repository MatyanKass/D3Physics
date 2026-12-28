#include "sound_engine.h"

namespace app::snd {

// Firing orders and what a pipe of that length does are of real engines of the kind; loudness and damping by ear of the
// spectrum, there is no measured car behind them.
static constexpr EngineDef kEngines[] = {
    // a cross-plane V8 of a pickup, order 1-8-4-3-6-5-7-2: evenly spaced, but each bank fires 90-180-270-180: the burble
    {"petrol V8", 8, {0, 90, 180, 270, 360, 450, 540, 630}, {0, 1, 1, 0, 1, 0, 0, 1}, 2, 0.50f, 0.7f, {3.3f, 3.6f}, 0.72f, 0.62f, 2200, {165, 390}, 0.45f, 0.10f, {820, 1700, 3100}, 0.16f, 0, {0, 0}, 0.01f, 11, 1.0f},
    // straight six with a turbo: 1-5-3-6-2-4, two manifolds of three; smooth, a howl at speed
    {"turbo six", 6, {0, 120, 240, 360, 480, 600}, {0, 1, 0, 1, 0, 1}, 2, 0.36f, 0.45f, {2.5f, 2.55f}, 0.74f, 0.42f, 3000, {240, 620}, 0.8f, 0.06f, {1100, 2300, 4100}, 0.12f, 1, {2600, 8200}, 0.10f, 17, 1.0f},
    // diesel lorry, six in line: knocks by its hard combustion, a slow turbo that sings, low pipe
    {"diesel six", 6, {0, 120, 240, 360, 480, 600}, {0, 0, 0, 1, 1, 1}, 2, 0.70f, 0.8f, {3.9f, 3.9f}, 0.58f, 0.85f, 1100, {95, 210}, 0.3f, 1.0f, {620, 1350, 2500}, 0.09f, 1, {1300, 5200}, 0, 19, 1.25f},
    // air cooled boxer four of a buggy, short open pipes
    {"boxer four", 4, {0, 180, 360, 540}, {0, 1, 0, 1}, 2, 0.42f, 0.5f, {1.15f, 1.3f}, 0.7f, 0.25f, 3600, {210, 520}, 0.6f, 0.22f, {950, 2100, 3700}, 0.18f, 0, {0, 0}, 0.06f, 13, 0.95f},
    // turbo four of a rally car
    {"turbo four", 4, {0, 180, 360, 540}, {0, 0, 0, 0}, 1, 0.38f, 0.5f, {2.3f, 2.3f}, 0.75f, 0.35f, 3400, {230, 560}, 0.7f, 0.09f, {1000, 2200, 3900}, 0.13f, 1, {2800, 8800}, 0.22f, 23, 1.0f},
    // family car
    {"petrol four", 4, {0, 180, 360, 540}, {0, 0, 0, 0}, 1, 0.5f, 0.6f, {3.1f, 3.1f}, 0.55f, 0.6f, 1000, {190, 430}, 0.4f, 0.09f, {900, 1900, 3300}, 0.09f, 0, {0, 0}, 0, 15, 0.8f},
    // V12 diesel of a tank
    {"diesel twelve", 12, {0, 60, 120, 180, 240, 300, 360, 420, 480, 540, 600, 660}, {0, 1, 0, 1, 0, 1, 0, 1, 0, 1, 0, 1}, 2, 0.75f, 0.8f, {2.6f, 2.8f}, 0.55f, 0.9f, 1000, {80, 180}, 0.4f, 0.8f, {500, 1100, 2100}, 0.10f, 1, {1100, 4300}, 0, 21, 1.4f},
    // four in line of a motorcycle
    {"motorcycle four", 4, {0, 180, 360, 540}, {0, 0, 0, 0}, 1, 0.25f, 0.4f, {1.3f, 1.3f}, 0.72f, 0.38f, 4500, {380, 900}, 0.8f, 0.08f, {1500, 3000, 5200}, 0.10f, 0, {0, 0}, 0.03f, 14, 0.9f},
};
const EngineDef& engineOf(int preset) {
    //                      arcade drift rally lorry real tank moto pickup lorry buggy
    static constexpr int of[] = {1, 1, 4, 2, 5, 6, 7, 0, 2, 3};
    return kEngines[preset >= 0 && preset < 10 ? of[preset] : 5];
}

Engine::Engine() : d_(&kEngines[0]) { for (Bank& b : bank_) { b.pipe.make(11); b.box.make(10); } }

void Engine::start(int preset) {
    d_ = &engineOf(preset); preset_ = preset;
    rng_.s = 77 + uint32_t(preset + 2) * 7919u;
    rpm_ = load_ = gas_ = turn_ = wander_ = wild_ = boost_ = valve_ = air_ = brakes_ = clunk_ = clatter_ = spit_ = i1_ = i2_ = 0;
    fire_ = pilot_ = open_ = in_ = 0; gear_ = 1; shifted_ = false;
    for (float& v : own_) v = rng_.white();
    for (Bank& b : bank_) { b.a = b.b = b.c = b.d = b.flow = b.e = b.last = 0; b.pipe.clear(); b.box.clear(); b.soft.y = b.wall.y = 0; }
    for (int i = 0; i < 3; ++i) { block_[i].band(d_->block[i], 4.0f + float(i)); block_[i].clear(); }
    for (int i = 0; i < 2; ++i) { throat_[i].band(d_->throat[i], 2.2f); throat_[i].clear(); }
    muffle_.low(d_->muffle, 0.8f); muffle_.clear();
    hiss_.high(2200); hiss_.clear(); blowOff_.clear(); clang_.band(d_->muffle > 1200 ? 340.0f : 190.0f, 3); clang_.clear();
    rattle_[0].band(1700, 0.8f); rattle_[1].band(2800, 1.5f); for (Biquad& q : rattle_) q.clear();
    breath_.band(1500, 0.6f); breath_.clear();
    mouth_.hz(130); mouth_.y = 0; edge_.hz(650); edge_.y = 0; dull_.hz(20000); dull_.y = 0;
}

void Engine::render(const EngineIn& in, float* tail, float* front) {
    const EngineDef& d = *d_;
    const int n = d.cylinders;
    if (rpm_ <= 0) rpm_ = std::max(in.rpm, in.idle);
    // events between blocks: gears, brakes, the throttle that shuts
    if (in.gear != gear_) { gear_ = in.gear; clunk_ = 1; }
    if (d.knock > 0.5f && brakes_ > 0.4f && in.brake < 0.1f) { air_ = 1; brakes_ = 0; }   // air brakes let go
    brakes_ = std::max(in.brake, brakes_ - 0.002f);
    if (d.turbo > 0 && gas_ > 0.5f && in.gas < 0.2f && boost_ > 0.35f) valve_ = std::max(valve_, boost_);
    gas_ += (in.gas - gas_) * ease(0.03f);
    const float high = clamp(rpm_ / in.most, 0, 1.2f);
    const float spool = clamp(in.load * ramp(0.15f, 0.55f, high) + 0.12f * high, 0, 1);
    boost_ += (spool - boost_) * ease(spool > boost_ ? (d.knock > 0.5f ? 0.8f : 0.45f) : 0.35f);
    if (d.turbo > 0) { blowOff_.band(1400 + 3200 * valve_, 0.9f); }
    clang_.band(d.muffle > 1200 ? 340.0f : 190.0f, 3);
    dull_.hz(mix(20000, 260, in.sunk));   // the mouth under water: only the low part comes through
    const float idling = 1 - ramp(1.05f, 2.2f, rpm_ / in.idle);
    // no engine keeps its speed to the last digit, and its cylinders change: nothing comes back the same
    for (float& v : own_) v = 0.999f * v + 0.03f * rng_.white();
    wander_ += (rng_.white() * (0.70f * idling + 0.10f) - wander_) * ease(0.25f);   // about 2 % at idle, 0.3 % under load

    const float dt = 1 / kRate, soft = 1 - std::exp(-dt / 0.022f), pull = 1 - std::exp(-dt / 0.03f), target = std::max(in.rpm, 0.6f * in.idle);
    // widths of the pulses: the gas rushes out in its own time, the piston pushes the rest in the time of its stroke
    const float turnMs = 60000 / std::max(rpm_, 300.0f), rush = std::min(d.blow, 0.10f * turnMs), push = 0.11f * turnMs, gulp = 0.10f * turnMs;
    const float ka = 1 - std::exp(-1000 * dt / rush), kb = 1 - std::exp(-1000 * dt / push), ki = 1 - std::exp(-1000 * dt / gulp), kf = 1 - std::exp(-1000 * dt / (2.5f * rush));
    const float na = 1 / ka, nb = 1 / kb, ni = 1 / ki;   // each pulse with the same height, about 0.37
    const float hot = mix(430, 560, clamp(load_, 0, 1));    // m/s, sound in the exhaust gas
    float len[2]; for (int b = 0; b < d.banks; ++b) len[b] = clamp(2 * d.pipe[b] / hot * kRate, 8, 2000);
    const float boxLen = clamp(2 * d.box / 420 * kRate, 8, 1000);
    for (int b = 0; b < d.banks; ++b) { bank_[b].wall.hz(mix(1600, 3600, clamp(load_, 0, 1))); bank_[b].soft.hz(2600); }
    const float whineHz = rpm_ / 60 * d.whine, singHz = mix(d.whistle[0], d.whistle[1], boost_);
    const float whine = 0.012f * clamp(std::fabs(in.speed) / 8, 0, 1) * (0.35f + load_) * (in.gear < 0 ? 4.0f : 1.0f) / (1 + float(std::max(0, in.gear - 1)) * 0.6f);
    const float sing = d.turbo > 0 ? (d.knock > 0.5f ? 0.030f : 0.012f) * boost_ * boost_ : 0;
    const float edge = clamp(d.muffle / 1100, 0.7f, 3.0f) * (0.5f + 0.9f * clamp(load_, 0, 1));
    const float roar = 0.55f + 0.45f * high;

    for (int t = 0; t < kBlock; ++t) {
        rpm_ += (target - rpm_) * soft; load_ += (in.load - load_) * pull;
        turn_ += rpm_ * 6 * dt * (1 + wander_);   // degrees
        const float force = (0.13f + 0.87f * load_) * roar;
        float knock = 0;
        // compare in the order of the cycle; each pointer walks round once in 720 degrees
        auto due = [&](int k, float late) { return turn_ >= d.fires[k % n] + late + 720 * float(k / n); };
        // the nozzles: a small shot 14 degrees early, then the main one
        if (d.knock > 0.5f) while (due(pilot_, -14)) { ++pilot_; spit_ += 0.5f + 0.3f * rng_.unit(); }
        while (due(fire_, 0)) {
            const int k = fire_++ % n;
            // a diesel knocks hard even when it has nothing to do: its fuel burns at once
            const float hard = d.knock > 0.5f ? 0.55f + 0.45f * load_ : 0.25f + 0.75f * load_;
            if (d.knock > 0.5f) { clatter_ += hard * (0.75f + 0.25f * own_[k] + 0.35f * rng_.white()); spit_ += 0.6f; }
            knock += d.knock * hard * (1 + 0.18f * own_[k] + (0.25f + 0.5f * idling) * rng_.white());
        }
        while (due(open_, 140)) {
            const int k = open_++ % n; Bank& b = bank_[d.bank[k]];
            const float p = force * (1 + d.rough * (0.35f + 0.65f * idling) * (0.6f * own_[k] + rng_.white()) );
            b.a += p * na; b.c += p * d.stroke * nb;
            // fuel that did not burn goes off in the hot pipe
            if (d.pops > 0 && load_ < 0.08f && high > 0.5f && rng_.unit() < d.pops * high) { const float bang = rng_.between(1.2f, 3.0f); b.a += bang * na; b.e = bang; }
        }
        while (due(in_, 430)) { ++in_; i1_ += (0.12f + 0.88f * load_) * ni; }
        if (turn_ >= 720 && fire_ >= n && (d.knock <= 0.5f || pilot_ >= n) && open_ >= n && in_ >= n) { turn_ -= 720; fire_ -= n; if (d.knock > 0.5f) pilot_ -= n; open_ -= n; in_ -= n; }

        // pulses: critically damped, t e^(-t/T)
        float out = 0, puff = 0, met[2] = {};
        for (int b = 0; b < d.banks; ++b) {
            Bank& q = bank_[b];
            const float da = q.a * ka, dc = q.c * kb; q.a -= da; q.b += da - q.b * ka; q.c -= dc; q.d += dc - q.d * kb;
            q.flow += (q.b - q.flow) * kf; q.e -= q.e * 0.0009f;
            const float noise = rng_.white();
            met[b] = q.b + q.d + noise * (q.flow * (0.10f + 0.28f * load_ * high) + 0.25f * q.e);
        }
        for (int b = 0; b < d.banks; ++b) {
            Bank& q = bank_[b];
            const float x = d.banks > 1 ? 0.68f * met[b] + 0.32f * met[1 - b] : met[b];   // a short pipe joins the two
            // the pipe: closed at the valves, open at its mouth, which turns the wave over
            const float back = q.pipe.get(len[b]);
            const float y = x - d.ring * q.wall.run(back);
            q.pipe.put(y);
            const float s = bend(1.6f * y) * 1.1f;      // strong waves steepen
            const float z = s + 0.42f * q.box.get(boxLen);
            q.box.put(q.soft.run(z));
            out += s + 0.7f * z; puff += q.flow;
        }
        const float quiet = muffle_.run(out);
        // what leaves a small mouth is the change of the flow: the lows go
        float gone = quiet - mouth_.run(quiet);
        gone += edge * (gone - edge_.run(gone));   // the steep fronts of a pipe that is hardly silenced
        const float w = rng_.white();
        tail[t] = dull_.run(d.loud * (gone + 0.05f * breath_.run(w) * puff));

        const float di = i1_ * ki; i1_ -= di; i2_ += di - i2_ * ki;
        const float wide = 0.25f + 0.75f * gas_;
        float f = d.suck * wide * (throat_[0].run(i2_ + 0.10f * w * i2_) + 0.7f * throat_[1].run(i2_ + 0.25f * w * i2_)) * 1.3f;
        const float hit = knock * (d.knock > 0.5f ? 14.0f : 8.0f) + 0.004f * w * (0.4f + high);
        f += 0.8f * block_[0].run(hit) + 0.7f * block_[1].run(hit) + 0.5f * block_[2].run(hit);
        if (d.knock > 0.5f) {   // the hard rise of the pressure shakes the block at 1 to 4 kHz, needles and valves tick above it
            f += 22.0f * rattle_[0].run(w * clatter_) + 8.0f * rattle_[1].run(w * (0.5f * clatter_ + spit_));
            clatter_ -= clatter_ * dt / 0.0022f; spit_ -= spit_ * dt / 0.0007f;
        }
        if (sing > 1e-5f) { whistleAt_ += singHz * dt; if (whistleAt_ >= 1) whistleAt_ -= 1; f += sing * (std::sin(2 * kPi * whistleAt_) + 0.35f * w); }
        whineAt_ += whineHz * dt; if (whineAt_ >= 1) whineAt_ -= std::floor(whineAt_);
        f += whine * std::sin(2 * kPi * whineAt_);
        if (valve_ > 1e-3f) { f += 0.5f * valve_ * blowOff_.run(w); valve_ -= valve_ * dt / 0.11f; } else valve_ = 0;
        if (air_ > 1e-3f) { f += 0.35f * air_ * hiss_.run(w); air_ -= air_ * dt / 0.16f; } else air_ = 0;
        if (clunk_ > 1e-3f) { f += (d.knock > 0.5f ? 0.6f : 0.16f) * clang_.run(clunk_ * w); clunk_ -= clunk_ * dt / 0.02f; } else clunk_ = 0;
        front[t] = d.loud * f;
    }
}

}  // namespace app::snd
