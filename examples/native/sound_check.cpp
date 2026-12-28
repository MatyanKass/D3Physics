// The sound without ears: formulas, limits and costs, and wave files to look at.
//   d3sound_check            tests; exit code 0: all hold
//   d3sound_check wav DIR    every sound and some drives, 48 kHz stereo
//   d3sound_check tour FILE  all of them in one minute, 44.1 kHz, and the list of times
//   d3sound_check cost       ms for 10 ms of sound
#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <string>
#include <thread>
#include <vector>

#include "sim.h"
#include "sound.h"
#include "sound_mix.h"

#if D3_DEMO_MODELS
namespace app { const models::Library* modelLibrary(); }
#endif

using namespace app;
using namespace app::snd;
using d3sound::Event;

static int bad = 0;
static void check(bool ok, const char* what, double got = 0, double want = 0) { std::printf("%s %s: %.4g (%.4g)\n", ok ? "ok  " : "BAD ", what, got, want); bad += !ok; }
static void near(double got, double want, double share, const char* what) { check(std::fabs(got - want) <= share * std::fabs(want), what, got, want); }

// ---------------------------------------------------------------- measuring

using Wave = std::vector<float>;   // stereo, interleaved
static void save(const std::string& name, const Wave& w, int rate) {
    FILE* f = std::fopen(name.c_str(), "wb");
    if (!f) { std::printf("cannot write %s\n", name.c_str()); ++bad; return; }
    const uint32_t bytes = uint32_t(w.size() * 2), r = uint32_t(rate);
    struct { char a[4]; uint32_t n; char b[8]; uint32_t k; uint16_t kind, ch; uint32_t rate, per; uint16_t each, bits; char d[4]; uint32_t m; } h = {{'R', 'I', 'F', 'F'}, 36 + bytes, {'W', 'A', 'V', 'E', 'f', 'm', 't', ' '}, 16, 1, 2, r, r * 4, 4, 16, {'d', 'a', 't', 'a'}, bytes};
    std::fwrite(&h, 1, 44, f);
    for (float v : w) { const int16_t s = int16_t(std::lround(clamp(v, -1, 1) * 32767)); std::fwrite(&s, 2, 1, f); }
    std::fclose(f);
}
static float peakOf(const Wave& w) { float p = 0; for (float v : w) p = std::max(p, std::fabs(v)); return p; }
static double rmsOf(const Wave& w, size_t from, size_t to) { double s = 0; for (size_t i = from; i < to; ++i) s += double(w[i]) * double(w[i]); return std::sqrt(s / double(std::max<size_t>(1, to - from))); }
// LUFS after ITU-R BS.1770: K weighting at 48 kHz, blocks of 400 ms, both gates.
static double loudness(const Wave& w) {
    std::vector<double> z(w.size() / 2);
    for (int c = 0; c < 2; ++c) {
        double x1 = 0, x2 = 0, y1 = 0, y2 = 0, u1 = 0, u2 = 0;
        for (size_t i = 0; i < z.size(); ++i) {
            const double x = double(w[2 * i + size_t(c)]);
            const double y = 1.53512485958697 * x - 2.69169618940638 * x1 + 1.19839281085285 * x2 + 1.69065929318241 * y1 - 0.73248077421585 * y2;
            const double u = y - 2 * y1 + y2 + 1.99004745483398 * u1 - 0.99007225036621 * u2;
            x2 = x1; x1 = x; y2 = y1; y1 = y; u2 = u1; u1 = u; z[i] += u * u;
        }
    }
    std::vector<double> part;
    const size_t n = 19200, hop = 4800;
    for (size_t i = 0; i + n <= z.size(); i += hop) { double s = 0; for (size_t k = 0; k < n; ++k) s += z[i + k]; part.push_back(s / double(n)); }
    auto mean = [&](double least) { double s = 0; int k = 0; for (double p : part) if (p > least) { s += p; ++k; } return k ? s / k : 1e-12; };
    const double abs = std::pow(10, (-70 + 0.691) / 10);
    return -0.691 + 10 * std::log10(mean(0.1 * mean(abs) > abs ? 0.1 * mean(abs) : abs));
}
// The loudest 0.4 s, LUFS ("momentary" of ITU-R BS.1770 / EBU R 128): what the ear remembers of a crash or a blast.
static double momentary(const Wave& w, int rate = 48000) {
    const size_t n = 2 * size_t(0.4 * rate), step = 2 * size_t(0.05 * rate); double most = -99;
    for (size_t i = 0; i + n <= w.size(); i += step) most = std::max(most, loudness(Wave(w.begin() + std::ptrdiff_t(i), w.begin() + std::ptrdiff_t(i + n))));
    return most;
}
// Clicks: a jump in the slope that stands far above its surroundings of 3 ms, in the quiet of both sides.
static int clicks(const Wave& w, bool say = false) {
    int n = 0;
    for (size_t c = 0; c < 2; ++c) {
        std::vector<float> d(w.size() / 2);
        for (size_t i = 2; i < d.size(); ++i) d[i] = std::fabs(w[2 * i + c] - 2 * w[2 * i - 2 + c] + w[2 * i - 4 + c]);
        for (size_t i = 200; i + 200 < d.size(); ++i) {
            if (d[i] < 0.02f) continue;
            float side = 0;
            for (size_t k = 5; k < 150; ++k) side = std::max({side, d[i - k], d[i + k]});
            if (d[i] > 8 * side) { ++n; if (say) std::printf("  click at %.4f s: %.3f against %.4f\n", double(i) / 48000, double(d[i]), double(side)); }
        }
    }
    return n;
}
// Strength at f, Goertzel with a Hann window.
static double tone(const std::vector<float>& x, double f, double rate = 48000) {
    double a = 0, b = 0; const double w = 2 * 3.14159265358979 * f / rate, n = double(x.size());
    for (size_t i = 0; i < x.size(); ++i) { const double h = 0.5 - 0.5 * std::cos(2 * 3.14159265358979 * double(i) / n); a += h * double(x[i]) * std::cos(w * double(i)); b += h * double(x[i]) * std::sin(w * double(i)); }
    return std::sqrt(a * a + b * b) / n * 4;
}
static double loudest(const std::vector<float>& x, double lo, double hi, double step) { double best = 0, at = 0; for (double f = lo; f <= hi; f += step) if (const double t = tone(x, f); t > best) { best = t; at = f; } return at; }
static std::vector<float> left(const Wave& w, double from, double to, int rate = 48000) { std::vector<float> o; for (size_t i = size_t(from * rate); i < size_t(to * rate) && 2 * i < w.size(); ++i) o.push_back(w[2 * i]); return o; }

// ---------------------------------------------------------------- a stage with one thing on it

static uint32_t chance = 0;   // which run of the chances; 0 is the usual one
struct Stage {
    int rate;
    Synth synth;
    d3sound::Scene s{};
    d3sound::Ears e{{0, 1.5f, 0}, {0, 0, 1}, 0, 0};
    std::vector<Event> events;
    Wave out;
    explicit Stage(int hz = 48000) : rate(hz), synth(float(hz)) { if (chance) synth.mixer().seed(chance); s.pace = 1; for (d3sound::Car& c : s.car) c.preset = -1; s.level = -100; if (const char* m = std::getenv("D3_ONLY")) synth.mixer().mute = ~unsigned(std::atoi(m)); }
    void step() {
        synth.hear(s, events.data(), int(events.size()), e); events.clear();
        const size_t n = size_t(rate / 60), from = out.size();
        out.resize(from + 2 * n);
        for (size_t i = 0; i < n; i += 100) synth.render(&out[from + 2 * i], int(std::min<size_t>(100, n - i)), 2);
    }
    void run(double seconds, const std::function<void(double)>& f = {}) { const int n = int(std::lround(seconds * 60)); for (int i = 0; i < n; ++i) { if (f) f(i / 60.0); step(); } }
    d3sound::Car& car(int preset, float rpm, float load) {
        d3sound::Car& c = s.car[0]; const EngineDef& d = engineOf(preset);
        static const float idle[] = {900, 900, 900, 600, 900, 600, 1300, 750, 600, 950}, most[] = {8000, 7600, 7200, 2400, 7000, 2600, 12500, 5200, 3200, 7200};
        (void)d; c = {}; c.preset = preset; c.at[2] = 6; c.ahead[2] = 1; c.length = preset == 8 || preset == 3 ? 3.5f : 2; c.idle = idle[preset]; c.most = most[preset]; c.rpm = rpm; c.load = c.gas = load; c.gear = 1; c.hard = 1;
        return c;
    }
    void hit(int a, int b, V at, V half, float mass, float speed, float share = 0.4f) {
        Event q{}; q.kind = Event::Hit; q.a = a; q.b = b; q.at[0] = at.x; q.at[1] = at.y; q.at[2] = at.z; q.size[0] = half.x; q.size[1] = half.y; q.size[2] = half.z; q.mass = mass; q.speed = speed; q.energy = share * 0.5f * mass * speed * speed; events.push_back(q);
    }
    void breaks(int a, V at, float energy, float pieces, float wide) { Event q{}; q.kind = Event::Break; q.a = a; q.at[0] = at.x; q.at[1] = at.y; q.at[2] = at.z; q.energy = energy; q.speed = pieces; q.size[0] = wide; events.push_back(q); }
    void splash(V at, float energy) { Event q{}; q.kind = Event::Splash; q.a = d3sound::kWater; q.at[0] = at.x; q.at[1] = at.y; q.at[2] = at.z; q.energy = energy; q.speed = 6; events.push_back(q); }
    void blast(float r, float kg, float petrol, int where = 0) { Event q{}; q.kind = Event::Blast; q.a = petrol > 0; q.b = where; q.at[2] = r; q.energy = kg; q.speed = petrol; events.push_back(q); }
};

// A drive in the real simulation, the ears behind the car (0), in the cab (1) or at a fixed place (2).
struct Drive {
    Stage st; Sim sim{3}; int look; V place; float yawX = 0, yawZ = 1;
    Drive(int rate, int look_, V place_ = {}) : st(rate), look(look_), place(place_) {
#if D3_DEMO_MODELS
        sim.useModels(modelLibrary());
#endif
        sim.send({Command::Quality, {0}});
    }
    void run(double seconds, const std::function<Input(double)>& f) {
        const int n = int(std::lround(seconds * 60));
        Events ev;
        for (int i = 0; i < n; ++i) {
            sim.input(f(i / 60.0)); sim.step(1);
            const Frame& now = *sim.look(ev).now;
            st.s = now.sound; st.events = ev.sounds;
            const d3sound::Car& c = st.s.car[0];
            yawX += (c.ahead[0] - yawX) * 0.08f; yawZ += (c.ahead[2] - yawZ) * 0.08f;
            if (look == 0) st.e = {{c.at[0] - yawX * 6.5f, c.at[1] + 3, c.at[2] - yawZ * 6.5f}, {yawX, -0.2f, yawZ}, 0, 0};
            else if (look == 1) st.e = {{c.at[0], c.at[1] + 1.2f, c.at[2]}, {c.ahead[0], 0, c.ahead[2]}, 1, 0};
            else { const float x = c.at[0] - place.x, z = c.at[2] - place.z, l = std::max(1.0f, std::hypot(x, z)); st.e = {{place.x, place.y, place.z}, {x / l, 0, z / l}, 0, 0}; }
            if (std::getenv("D3_EVENTS")) for (const Event& q : st.events) std::printf("  %.2f s: kind %d, %d on %d, %.1f J, %.1f m/s, %.1f kg, %.2f %.2f %.2f\n", double(i) / 60, q.kind, q.a, q.b, double(q.energy), double(q.speed), double(q.mass), double(q.size[0]), double(q.size[1]), double(q.size[2]));
            st.step();
        }
    }
};

// ---------------------------------------------------------------- the sounds one by one

struct Piece { const char* name; std::function<Wave(int)> make; };
static Wave engineRun(int rate, int preset, bool cab) {
    Stage st(rate); st.e.inside = cab; if (cab) st.e.at[2] = 6;
    const EngineDef& d = engineOf(preset); const float most = st.car(preset, 0, 0).most, idle = st.s.car[0].idle, top = 0.88f * most;
    float rpm = idle;
    st.run(1.6, [&](double) { st.car(preset, idle, 0.03f); });
    st.run(5.2, [&](double t) { const double u = std::fmod(t, 2.6); const int g = 1 + int(t / 2.6); const bool shift = u > 2.42; rpm = shift ? mix(top, 0.62f * top, float((u - 2.42) / 0.18)) : mix(g == 1 ? idle : 0.62f * top, top, float(u / 2.42)); d3sound::Car& c = st.car(preset, rpm, shift ? 0 : 1); c.gear = g; c.speed = float(t) * (d.knock > 0.5f ? 2 : 5); });
    st.run(1.8, [&](double t) { d3sound::Car& c = st.car(preset, mix(top, 1.4f * idle, float(t / 1.8)), 0); c.gear = 2; c.brake = t < 1.2 ? 0.8f : 0; });
    return st.out;
}
static std::vector<Piece> pieces() {
    std::vector<Piece> p;
    static const struct { const char* name; int preset; } engines[] = {{"engine_pickup_v8", 7}, {"engine_coupe_turbo6", 0}, {"engine_lorry_diesel", 8}, {"engine_buggy_boxer", 9}};
    for (const auto& q : engines) { p.push_back({q.name, [q](int r) { return engineRun(r, q.preset, false); }}); }
    p.push_back({"engine_pickup_cab", [](int r) { return engineRun(r, 7, true); }});
    static const struct { const char* name; int preset; bool cab; } idles[] = {{"idle_pickup", 7, false}, {"idle_lorry", 8, false}, {"idle_cab", 7, true}};
    for (const auto& q : idles) p.push_back({q.name, [q](int r) { Stage st(r); st.e.inside = q.cab; if (q.cab) st.e.at[2] = 6; const float idle = st.car(q.preset, 0, 0).idle; st.car(q.preset, idle, 0.03f); st.run(13); return st.out; }});
    auto rolling = [](float hard, float sand, float turf, float wet) { return [=](int r) { Stage st(r); st.synth.mixer().mute = 1u << Mixer::kEngines | 1u << Mixer::kWind; st.run(4, [&](double t) { d3sound::Car& c = st.car(0, 2000, 0.2f); c.hard = hard; c.sand = sand; c.turf = turf; c.wet = wet; c.speed = float(5 + 7 * t); }); return st.out; }; };
    p.push_back({"tyres_asphalt", rolling(1, 0, 0, 0)}); p.push_back({"tyres_wet", rolling(1, 0, 0, 1)}); p.push_back({"tyres_sand", rolling(0, 1, 0, 0)}); p.push_back({"tyres_grass", rolling(0, 0, 1, 0)});
    p.push_back({"tyres_squeal", [](int r) { Stage st(r); st.synth.mixer().mute = 1u << Mixer::kEngines | 1u << Mixer::kWind; st.run(3, [&](double t) { d3sound::Car& c = st.car(0, 2000, 0.2f); c.speed = 16 - 4 * float(t); c.squeal = t > 0.3 && t < 2.3 ? 4 + 2 * float(std::sin(5 * t)) : 0; }); return st.out; }});
    p.push_back({"skid_on_sand", [](int r) { Stage st(r); st.synth.mixer().mute = 1u << Mixer::kEngines | 1u << Mixer::kWind; st.run(2.5, [&](double t) { d3sound::Car& c = st.car(0, 2000, 0.2f); c.hard = 0; c.sand = 1; c.speed = 12 - 4 * float(t); c.plough = t < 2 ? 6 : 0; }); return st.out; }});
    p.push_back({"suspension", [](int r) { Stage st(r); st.synth.mixer().mute = 1u << Mixer::kEngines | 1u << Mixer::kWind; st.run(3, [&](double t) { d3sound::Car& c = st.car(0, 900, 0); c.speed = 8; c.jolt = 2.5f; if (std::fabs(t - 1.5) < 0.005) { Event q{}; q.kind = Event::Landing; q.a = d3sound::kCarBody; q.speed = 3.5f; q.mass = 1300; q.mine = 1; q.at[2] = 6; st.events.push_back(q); } }); return st.out; }});
    p.push_back({"wind", [](int r) { Stage st(r); st.run(4, [&](double t) { st.s.wind[0] = float(3 + 9 * t); }); return st.out; }});
    p.push_back({"splash", [](int r) { Stage st(r); st.run(3.5, [&](double t) { if (t < 0.001) st.splash({1, 0, 5}, 40); if (std::fabs(t - 1) < 0.005) st.splash({-2, 0, 8}, 900); if (std::fabs(t - 1.05) < 0.01) st.s.falling = 90; st.s.falling *= 0.97f; st.s.spray[2] = 8; }); return st.out; }});
    p.push_back({"pond", [](int r) { Stage st(r); st.s.waves = 0.03f; st.s.pond[2] = 10; st.run(5); return st.out; }});
    p.push_back({"drops_on_the_car", [](int r) { Stage st(r); st.e.inside = 1; st.e.at[2] = 6; st.synth.mixer().mute = 1u << Mixer::kEngines; st.run(3, [&](double t) { d3sound::Car& c = st.car(0, 900, 0); c.drops = float(20 + 60 * t); }); return st.out; }});
    p.push_back({"under_water", [](int r) { Stage st(r); st.e.under = 1; st.run(4, [&](double) { d3sound::Car& c = st.car(7, 1600, 0.5f); c.sunk = 1; c.wade = 1; c.speed = 1; }); return st.out; }});
    auto hits = [](int m, V half, float mass) { return [=](int r) { Stage st(r); st.run(3, [&](double t) { const float v[] = {1.2f, 3, 6}; for (int i = 0; i < 3; ++i) if (std::fabs(t - 0.05 - 0.9 * i) < 0.005) st.hit(m, d3sound::kAsphalt, {float(i - 1) * 2, 0.4f, 4}, half, mass, v[i]); }); return st.out; }; };
    p.push_back({"hit_crate", hits(d3sound::kWood, {0.4f, 0.4f, 0.4f}, 60)}); p.push_back({"hit_drum", hits(d3sound::kSteel, {0.3f, 0.45f, 0.3f}, 60)}); p.push_back({"hit_brick", hits(d3sound::kClay, {0.125f, 0.055f, 0.06f}, 3)});
    p.push_back({"hit_stone", hits(d3sound::kRock, {0.2f, 0.15f, 0.2f}, 40)}); p.push_back({"hit_car", hits(d3sound::kCarBody, {0.9f, 0.5f, 1.9f}, 1300)}); p.push_back({"hit_ball", hits(d3sound::kRubber, {0.4f, 0.4f, 0.4f}, 300)}); p.push_back({"hit_cone", hits(d3sound::kPlastic, {0.2f, 0.3f, 0.2f}, 3)});
    p.push_back({"glass_breaks", [](int r) { Stage st(r); st.run(2.5, [&](double t) { if (t < 0.001) st.breaks(d3sound::kPane, {0, 1, 5}, 60, 20, 0.5f); }); return st.out; }});
    p.push_back({"wood_breaks", [](int r) { Stage st(r); st.run(1.5, [&](double t) { if (t < 0.001) st.breaks(d3sound::kWood, {0, 1, 5}, 120, 6, 0.3f); }); return st.out; }});
    p.push_back({"brick_wall_breaks", [](int r) { Stage st(r); st.run(2, [&](double t) { if (t < 0.4) st.breaks(d3sound::kClay, {float(2 * t), 1, 6}, 90, 10, 0.2f); }); return st.out; }});
    auto rub = [](int m, V half, float slide, float roll) { return [=](int r) { Stage st(r); st.run(3, [&](double t) { d3sound::Rub q{}; q.body = 5; q.matter = m; q.on = d3sound::kAsphalt; q.at[2] = 4; q.size[0] = half.x; q.size[1] = half.y; q.size[2] = half.z; const float k = float(std::max(0.0, 1 - t / 2.6)); q.slide = slide * k; q.roll = roll * k; q.force = 600; st.s.rub[0] = t < 2.6 ? q : d3sound::Rub{}; }); return st.out; }; };
    p.push_back({"scrape_crate", rub(d3sound::kWood, {0.4f, 0.4f, 0.4f}, 4, 0)}); p.push_back({"scrape_steel", rub(d3sound::kCarBody, {0.9f, 0.5f, 1.9f}, 8, 0)}); p.push_back({"roll_drum", rub(d3sound::kSteel, {0.3f, 0.45f, 0.3f}, 0, 3.5f)});
    p.push_back({"camp_fire", [](int r) { Stage st(r); st.s.fire[0] = {{0, 0.5f, 3}, 90000, 0.7f, 0}; st.run(6); return st.out; }});
    p.push_back({"petrol_fire_wind", [](int r) { Stage st(r); st.s.fire[0] = {{0, 0.5f, 12}, 4e6f, 5, 2}; st.s.wind[0] = 8; st.run(4); return st.out; }});
    auto boom = [](float d, float kg, float petrol, int where, double s) { return [=](int r) { Stage st(r); st.run(s, [&](double t) { if (t < 0.001) st.blast(d, kg, petrol, where); }); return st.out; }; };
    p.push_back({"blast_20m", boom(20, 1, 0, 0, 6)}); p.push_back({"blast_150m", boom(150, 1, 0, 0, 6)}); p.push_back({"petrol_20m", boom(20, 0.1f, 3, 0, 6)}); p.push_back({"blast_in_water", boom(20, 1, 0, 1, 5)});
    p.push_back({"passing_by", [](int r) { Stage st(r); st.run(5, [&](double t) { d3sound::Car& c = st.car(0, 5200, 0.7f); c.speed = 30; c.at[0] = float(-75 + 30 * t); c.at[2] = 6; c.ahead[0] = 1; c.ahead[2] = 0; }); return st.out; }});
    p.push_back({"slowed_down", [](int r) { Stage st(r); st.run(4, [&](double t) { st.s.pace = t > 1.2 && t < 3 ? 0.25f : 1; st.car(7, 2600, 0.6f); }); return st.out; }});
    // ---- the real thing
    auto still = [](double) { return Input{}; };
    for (int preset : {7, 0, 8, 9}) {
        static const char* names[] = {"drive_coupe", "", "", "", "", "", "", "drive_pickup", "drive_lorry", "drive_buggy"};
        p.push_back({names[preset], [preset, still](int r) { Drive d(r, 0); d.sim.send({Command::Car, {float(preset)}}); d.sim.send({Command::Place, {-40, 0.1f, 50, 1.5708f, 0}}); d.run(1.2, still); d.run(7.5, [](double t) { Input in; in.gas = t < 5 ? 1.0f : 0.0f; in.steer = t > 3.5 && t < 5 ? 0.5f : 0; in.brake = t > 5.6 ? 1.0f : 0.0f; return in; }); return d.st.out; }});
    }
    p.push_back({"drive_cab", [still](int r) { Drive d(r, 1); d.sim.send({Command::Car, {7}}); d.run(1, still); d.run(6, [](double) { Input in; in.gas = 0.9f; in.steer = 0.15f; return in; }); return d.st.out; }});
    p.push_back({"drive_same_outside", [still](int r) { Drive d(r, 0); d.sim.send({Command::Car, {7}}); d.run(1, still); d.run(6, [](double) { Input in; in.gas = 0.9f; in.steer = 0.15f; return in; }); return d.st.out; }});
    p.push_back({"drive_pond", [still](int r) { Drive d(r, 0); d.sim.send({Command::Car, {7}}); d.sim.send({Command::Place, {30, 0.1f, -66, 0, 11}}); d.run(9, [](double) { Input in; in.gas = 0.7f; return in; }); return d.st.out; }});
    p.push_back({"drive_crates", [](int r) { Drive d(r, 0); d.sim.send({Command::Car, {7}}); d.sim.send({Command::Place, {-27, 0.1f, 10, 0, 16}}); d.run(5, [](double t) { Input in; in.gas = t < 1.6 ? 1.0f : 0.0f; in.brake = t > 2.5 ? 1.0f : 0; return in; }); return d.st.out; }});
    p.push_back({"drive_drums", [](int r) { Drive d(r, 0); d.sim.send({Command::Car, {7}}); d.sim.send({Command::Place, {31, 0.1f, -1, 3.1416f, 14}}); d.run(5, [](double t) { Input in; in.gas = t < 1.0 ? 0.6f : 0.0f; in.brake = t > 1.4 ? 1.0f : 0; return in; }); return d.st.out; }});
    p.push_back({"drive_glass", [](int r) { Drive d(r, 0); d.sim.send({Command::Car, {0}}); d.sim.send({Command::Place, {24, 0.1f, -6, 0, 16}}); d.run(4, [](double t) { Input in; in.gas = t < 1.5 ? 1.0f : 0.0f; in.brake = t > 2 ? 1.0f : 0; return in; }); return d.st.out; }});
    p.push_back({"scene_blast", [still](int r) { Drive d(r, 0); d.sim.send({Command::Car, {7}}); d.run(0.5, still); d.sim.send({Command::Blast, {}}); d.run(6, still); return d.st.out; }});
    p.push_back({"scene_camp_fire", [still](int r) { Drive d(r, 2, {-13, 1.6f, -38}); d.run(5, still); return d.st.out; }});
    return p;
}

// ---------------------------------------------------------------- tests

static void formulas() {
    near(bubbleHz(0.001f), 3260, 0.02, "Minnaert: a bubble of 1 mm, Hz");
    near(absorption(1000), 0.00466, 0.05, "air at 20 C, 50 %: 1 kHz, dB/m (ISO 9613-1, table 1)");
    near(absorption(4000), 0.0286, 0.08, "air: 4 kHz, dB/m");
    near(absorption(8000), 0.1050, 0.08, "air: 8 kHz, dB/m");
    near(Ear::delay(kPi) + 0.0f, 0.000656, 0.01, "sound from one side reaches the other ear, s (Woodworth)");
    near(Ear::alpha(0), 2, 0.001, "ear towards the source at high pitch: twice, +6 dB"); near(Ear::alpha(150 * kPi / 180), 0.1, 0.01, "in the shadow: 0.1");
    near(kBar[1], 2.756, 0.001, "bar, second mode"); near(barHz(5200, 0.01f, 0.5f), 213.8, 0.01, "steel bar 10 mm by 0.5 m, Hz");
    // the shell formula against its two limits
    { const float c = 5200, h = 0.001f, r = 0.29f, l = 0.88f; near(shellHz(c, h, r, 1000, 1, 3), c / (2 * kPi * r) * h / std::sqrt(12.0f) / r * 9, 0.01, "shell, long: a ring that bends, n = 3");
      float least = 1e9f; int at = 0; for (int n = 2; n < 12; ++n) if (const float f = shellHz(c, h, r, l, 1, n); f < least) { least = f; at = n; } check(at >= 4 && at <= 7 && least > 80 && least < 250, "steel drum: its lowest mode has 4 to 7 waves around, Hz", double(least), at); }
    // filters
    for (float f : {200.0f, 1000.0f, 5000.0f}) { Biquad b; b.low(f); std::vector<float> x(48000); for (size_t i = 0; i < x.size(); ++i) x[i] = b.run(std::sin(2 * kPi * f * float(i) / kRate)); near(tone(left([&] { Wave w; for (float v : x) { w.push_back(v); w.push_back(v); } return w; }(), 0.5, 1), f), 0.7071, 0.03, "low pass at its corner"); }
}

static void behaviour() {
    // firing frequency = rpm / 60 * cylinders / 2: an engine gives lines at multiples of rpm / 120 and nothing between
    for (int preset : {0, 7, 8, 9}) {
        const float rpm = preset == 8 ? 1500.0f : 3000.0f; Engine en; en.start(preset);
        EngineIn in; in.rpm = rpm; in.load = in.gas = 0.9f; in.idle = 700; in.most = preset == 8 ? 3200 : 6000;
        std::vector<float> x; float tail[kBlock], front[kBlock];
        for (int i = 0; i < 1500; ++i) { en.render(in, tail, front); if (i >= 750) for (float v : tail) x.push_back(v); }
        const double fire = double(rpm) / 60 * en.def().cylinders / 2;
        near(loudest(x, 0.8 * fire, 1.2 * fire, 0.5), fire, 0.01, (std::string("firing frequency, Hz: ") + en.def().name).c_str());
        const double line = tone(x, fire) + tone(x, 2 * fire), gap = tone(x, fire + double(rpm) / 240) + tone(x, 2 * fire + double(rpm) / 240);
        check(line > 5 * gap, "  its lines stand over what is between, times", line / gap, 5);
    }
    // a cross-plane V8 has half orders of its banks, an even six much less of them
    { auto uneven = [](int preset) { Engine en; en.start(preset); EngineIn in; in.rpm = 2400; in.load = in.gas = 0.8f; in.most = 6000; std::vector<float> x; float a[kBlock], b[kBlock]; for (int i = 0; i < 1500; ++i) { en.render(in, a, b); if (i >= 750) for (float v : a) x.push_back(v); }
        const double rev = 40, fire = rev * en.def().cylinders / 2; double low = 0; for (double k = 0.5; k * rev < fire - 1; k += 0.5) low += square(tone(x, k * rev)); return std::sqrt(low) / tone(x, fire); };
      const double v8 = uneven(7), six = uneven(0); check(v8 > 1.3 * six, "burble under the firing: V8 against straight six", v8, six); }
    // a car that passes at 30 m/s: the pitch falls from 1 + v / c to 1 - v / c (the ear moves, or both a little: 0.8 % from the other formula)
    { Stage st; st.synth.mixer().mute = ~0u; Emitter em; em.line.make(15); std::vector<float> x; float in[kBlock]; double ph = 0;
      for (int i = 0; i < 750 * 6; ++i) { const float t = float(i) * kBlock / kRate; for (float& v : in) { v = float(std::sin(ph)); ph += 2 * 3.14159265 * 800 / 48000; } float L[kBlock + kLate] = {}, R[kBlock + kLate] = {}; em.render(in, {0, 0, -90 + 30 * t}, 1, 20000, L, R); for (int k = 0; k < kBlock; ++k) x.push_back(L[k]); }
      const std::vector<float> a(x.begin() + 24000, x.begin() + 72000), b(x.end() - 72000, x.end() - 24000);
      near(loudest(a, 780, 940, 0.5), 800 * (1 + 30 / 343.0), 0.002, "coming at 30 m/s, Hz"); near(loudest(b, 700, 800, 0.5), 800 * (1 - 30 / 343.0), 0.002, "going, Hz"); }
    // a blast is heard r / 343 s after its flash, and lasts as Sadovsky has it
    for (float r : {20.0f, 150.0f}) { Stage st; st.run(3, [&](double t) { if (t < 0.001) st.blast(r, 1, 0); }); size_t i = 0; const float top = peakOf(st.out); while (i < st.out.size() && std::fabs(st.out[i]) < 0.1f * top) ++i; near(double(i) / 2 / 48000, double(r) / 343, r > 100 ? 0.02 : 0.06, "blast arrives, s"); }
    { Stage a, b; for (Stage* s : {&a, &b}) s->run(6, [&](double t) { if (t < 0.001) s->blast(s == &a ? 20 : 150, 1, 0); }); const double la = double(peakOf(a.out)), lb = double(peakOf(b.out)); check(la > 1.6 * lb && lb > 0.05, "blast at 20 m louder than at 150 m, which still is loud", la, lb); check(loudness(b.out) < loudness(a.out) - 4, "  LUFS", loudness(a.out), loudness(b.out));
      const double tail = rmsOf(a.out, size_t(2 * 48000 * 2.2), size_t(2 * 48000 * 3.2)); check(tail > 1e-4, "  the hills and the falling earth are heard after 2 s", tail, 1e-4); }
    // from the right: earlier and louder in the right ear
    { Stage st; st.hit(d3sound::kWood, 1, {-5, 1.5f, 0}, {0.4f, 0.4f, 0.4f}, 60, 4); st.run(0.6); double l = 0, r = 0; for (size_t i = 0; i < st.out.size(); i += 2) { l += double(st.out[i] * st.out[i]); r += double(st.out[i + 1] * st.out[i + 1]); } check(r > 1.5 * l, "a blow at -x, facing +z, is louder on the right", r / l, 1.5); }
    // further is softer and duller
    { auto at = [](float r) { Stage st; st.hit(d3sound::kClay, 1, {0, 1.5f, r}, {0.12f, 0.06f, 0.06f}, 3, 6); st.run(1); return st.out; }; near(peakOf(at(5)) / peakOf(at(20)), 4, 0.6, "four times as far: about a quarter"); }
    // slowed down: an octave lower
    { auto pitch = [](float pace) { Stage st; st.synth.mixer().mute = ~1u; st.s.pace = pace; st.car(8, 1500, 0.9f); st.run(3); return loudest(left(st.out, 1.5, 2.9), 30, 90, 0.25); }; near(pitch(1) / pitch(0.25f), 2, 0.02, "slowed down four times: pitch, times"); }
    // the rate of the device does not change the pitch
    { Stage st(44100); st.synth.mixer().mute = ~1u; st.car(8, 1500, 0.9f); st.run(3); std::vector<float> x = left(st.out, 1.5, 2.9, 44100); double best = 0, at = 0; for (double f = 60; f < 90; f += 0.25) if (const double t = tone(x, f, 44100); t > best) { best = t; at = f; } near(at, 75, 0.01, "44.1 kHz: firing of a six at 1500 rpm, Hz"); }
}

// Everything at once, as loud as it gets.
static void crowd(Stage& st, double t, Rng& rng) {
    for (int i = 0; i < 4; ++i) { static const int kinds[] = {7, 0, 8, 9}; st.car(kinds[i], 0, 0); d3sound::Car c = st.car(kinds[i], 4000, 1); c.at[0] = float(3 * i - 5); c.speed = 25; c.squeal = 6; c.sand = 0.5f; c.wade = 1; c.jolt = 4; c.drops = 200; c.sunk = 0.3f; st.s.car[i] = c; }
    std::swap(st.s.car[0], st.s.car[3]); d3sound::Car first = st.s.car[3]; st.s.car[3] = st.s.car[0]; st.s.car[0] = first;
    for (int i = 0; i < 6; ++i) { st.s.fire[i] = {{float(i) - 3, 0.5f, 8}, 3e5f, 1, 0}; d3sound::Rub q{}; q.body = i + 1; q.matter = d3sound::kSteel; q.at[0] = float(i); q.at[2] = 4; q.size[0] = 0.3f; q.size[1] = 0.45f; q.size[2] = 0.3f; q.slide = 5; q.force = 900; st.s.rub[i] = q; }
    st.s.waves = 0.1f; st.s.falling = 200; st.s.wind[0] = 12;
    for (int k = 0; k < 4; ++k) st.hit(k == 0 ? d3sound::kSteel : k == 1 ? d3sound::kWood : k == 2 ? d3sound::kClay : d3sound::kCarBody, 1, {8 * rng.white(), 1, 8 * rng.white()}, {0.3f, 0.45f, 0.3f}, 60, 5 + 5 * rng.unit());
    if (rng.unit() < 0.1f) st.breaks(d3sound::kPane, {2, 1, 5}, 80, 20, 0.5f);
    if (rng.unit() < 0.05f) st.splash({2, 0, 6}, 2000);
    if (std::fmod(t, 1.5) < 0.01) st.blast(20, 1, t > 2 ? 3.0f : 0.0f);
}
static void limits() {
    Stage st; Rng rng; int most = 0;
    st.run(6, [&](double t) { crowd(st, t, rng); most = std::max(most, st.synth.mixer().voices()); });
    const float p = peakOf(st.out); int flat = 0; for (size_t i = 2; i < st.out.size(); ++i) flat += std::fabs(st.out[i]) >= 0.999f;
    check(p <= 0.9f && p > 0.5f, "everything at once: peak", double(p), 0.89); check(flat == 0, "  samples at the stop", flat); check(most < 260, "  voices", most, 260);
    { Stage q; q.run(1); check(peakOf(q.out) < 0.02f, "an empty scene is nearly still", double(peakOf(q.out)), 0.02); }
    { Stage q; q.car(7, 3000, 1); q.run(1); q.s.car[0].at[0] = NAN; q.run(0.5); q.car(7, 3000, 1); q.run(2); const double r = rmsOf(q.out, q.out.size() - 48000, q.out.size()); check(r > 0.005 && peakOf(q.out) <= 1, "a place that is no number does no lasting harm", r); }
}
static double cost(bool print) {
    Stage st; Rng rng; st.run(1, [&](double t) { crowd(st, t, rng); });
    std::vector<double> ms; std::vector<float> b(960);
    for (int i = 0; i < 500; ++i) { crowd(st, i / 60.0, rng); st.synth.hear(st.s, st.events.data(), int(st.events.size()), st.e); st.events.clear(); const double t = threadCpu(); st.synth.render(b.data(), 480, 2); ms.push_back((threadCpu() - t) * 1000); }
    std::sort(ms.begin(), ms.end());
    Stage one; one.car(7, 3000, 0.7f).speed = 20; one.s.fire[0] = {{0, 0, 9}, 9e4f, 0.7f, 0}; one.s.waves = 0.02f; one.run(1);
    double usual = threadCpu(); for (int i = 0; i < 300; ++i) { one.synth.hear(one.s, nullptr, 0, one.e); one.synth.render(b.data(), 480, 2); } usual = (threadCpu() - usual) / 300 * 1000;
    if (print) std::printf("10 ms of sound: everything at once %.3f ms (median), 99%% %.3f, worst %.3f; one car, a fire and the pond %.3f ms\n", ms[250], ms[495], ms.back(), usual);
    return ms[250];
}
// Does a steady sound come back? Three seconds of it against every place 0.5 to 11 s later: 1 is a loop. Three, for a tone is like itself for a while.
static float comesBack(const Wave& w) {
    std::vector<float> x; for (size_t i = 0; i + 12 <= w.size(); i += 12) { float s = 0; for (size_t k = 0; k < 12; k += 2) s += w[i + k]; x.push_back(s / 6); }   // 8 kHz
    const size_t n = 24000, from = 8000; float most = 0;
    double e0 = 0; for (size_t i = 0; i < n; ++i) e0 += double(x[from + i] * x[from + i]);
    for (size_t lag = 4000; from + lag + n <= x.size() && lag <= 88000; ++lag) {
        float s = 0, e = 0; for (size_t i = 0; i < n; ++i) { const float b = x[from + lag + i]; s += x[from + i] * b; e += b * b; }
        most = std::max(most, s / float(std::sqrt(e0 * double(e) + 1e-20)));
    }
    return most;
}
static void repeats() {
    {   // the measure itself: the same ten seconds with a loop of 5 s in them
        Stage st; st.s.fire[0] = {{0, 0.5f, 3}, 90000, 0.7f, 0}; st.run(15); Wave w = st.out;
        for (size_t i = 2 * 48000 * 6; i < w.size(); ++i) w[i] = w[i - 2 * 48000 * 5];
        const float c = comesBack(w); check(c > 0.95f, "a loop of 5 s is found", double(c), 1);
    }
    auto noLoop = [](const char* name, const std::function<void(Stage&)>& set) { Stage st; set(st); st.run(15); const float c = comesBack(st.out); check(c < 0.6f, name, double(c), 0); };
    noLoop("the camp fire does not come back within 11 s", [](Stage& st) { st.s.fire[0] = {{0, 0.5f, 3}, 90000, 0.7f, 0}; });
    noLoop("the pond does not", [](Stage& st) { st.s.waves = 0.03f; st.s.pond[2] = 10; });
    noLoop("the wind does not", [](Stage& st) { st.s.wind[0] = 12; });
    noLoop("the tyres do not", [](Stage& st) { st.synth.mixer().mute = 1u << Mixer::kEngines; d3sound::Car& c = st.car(0, 2000, 0.2f); c.hard = 1; c.speed = 20; });
    noLoop("the pickup at idle does not", [](Stage& st) { st.car(7, st.car(7, 0, 0).idle, 0.03f); });
    noLoop("the lorry at idle does not", [](Stage& st) { st.car(8, st.car(8, 0, 0).idle, 0.03f); });
    noLoop("the pickup at 3000 rpm does not", [](Stage& st) { st.car(7, 3000, 0.7f); });
}
// What the ear expects of the loudest 0.4 s of each.
static void balance() {
    // drops and knocks fall by chance: the mean of several runs, not the luck of one
    auto mean = [](const char* name, double (*how)(const Wave&)) { double sum = 0; for (uint32_t n = 1; n <= 6; ++n) { chance = n; for (const Piece& p : pieces()) if (!std::strcmp(p.name, name)) sum += how(p.make(48000)) / 6; } chance = 0; return sum; };
    auto most = [](const Wave& w) { return momentary(w); };
    auto of = [](const char* name) { for (const Piece& p : pieces()) if (!std::strcmp(p.name, name)) return momentary(p.make(48000)); return 99.0; };
    const double blast = of("blast_20m"), scene = of("scene_blast"), crates = of("drive_crates"), glass = of("drive_glass"), drums = of("drive_drums"), drive = of("drive_pickup"), pond = mean("drive_pond", most), cab = of("drive_cab"), idle = of("idle_pickup"), idleCab = of("idle_cab");
    for (double v : {crates, glass, drums, drive, pond, cab, of("drive_coupe"), of("wind")}) check(std::min(blast, scene) > v + 4, "a blast at 20 m is the loudest by 4 LU", v, std::min(blast, scene));
    for (double v : {crates, glass, drums}) check(v > drive + 2.5, "a crash stands over the engine", v, drive);
    // over the whole drive: its loudest moment is a knock, which is felt inside too
    const double whole[2] = {mean("drive_cab", loudness), mean("drive_same_outside", loudness)};
    check(whole[0] < whole[1] - 2, "the same drive is softer in the cab", whole[0], whole[1]);
    check(of("engine_pickup_cab") < of("engine_pickup_v8") - 2, "and the engine alone too", of("engine_pickup_cab"), of("engine_pickup_v8"));
    check(pond < drive + 1, "wading is no louder than driving", pond, drive);
    check(idle < drive - 10 && idleCab < idle, "idle is quiet, in the cab more", idle, drive);
}

static void threads() {   // for TSan: one tells, one renders, one more opens and shuts
    Synth s(48000); std::atomic<bool> end{false}; float top = 0;
    std::thread play([&] { std::vector<float> b(960); while (!end) { s.render(b.data(), 480, 2); for (float v : b) top = std::max(top, std::fabs(v)); std::this_thread::yield(); } });
    Stage st; Rng rng; for (int i = 0; i < 600; ++i) { crowd(st, i / 60.0, rng); s.hear(st.s, st.events.data(), int(st.events.size()), st.e); st.events.clear(); std::this_thread::sleep_for(std::chrono::microseconds(300)); }
    end = true; play.join();
    check(top > 0.1f && top <= 1, "two threads", double(top), 0.89);
}

static void report(const char* name, const Wave& w) {
    const float p = peakOf(w); const int c = clicks(w, true); const double l = loudness(w);
    std::printf("%-22s %5.1f s  peak %.3f  %6.1f LUFS  loudest 0.4 s %6.1f  clicks %d%s\n", name, double(w.size()) / 96000, double(p), l, momentary(w), c, p < 0.004f ? "  SILENT" : p > 0.95f ? "  TOO LOUD" : "");
    bad += p < 0.004f || p > 0.95f;
}

int main(int argc, char** argv) {
    const std::string what = argc > 1 ? argv[1] : "test";
    if (what == "wav" && argc > 2) {
        for (const Piece& p : pieces()) { if (argc > 3 && !std::strstr(p.name, argv[3])) continue; const Wave w = p.make(48000); report(p.name, w); save(std::string(argv[2]) + "/" + p.name + ".wav", w, 48000); }
        return bad != 0;
    }
    if (what == "tour" && argc > 2) {
        // name, from and to within the piece, s
        static const struct { const char* name; double from, to; } list[] = {
            {"idle_pickup", 1, 2.6}, {"engine_pickup_v8", 1.6, 5.0}, {"engine_pickup_cab", 1.6, 4.0}, {"engine_coupe_turbo6", 1.6, 5.6}, {"idle_lorry", 1, 3.4}, {"engine_lorry_diesel", 1.6, 5.4}, {"engine_buggy_boxer", 1.6, 4.2}, {"passing_by", 1.2, 4.0},
            {"tyres_asphalt", 2.6, 3.6}, {"tyres_sand", 2.4, 3.4}, {"tyres_squeal", 0.2, 1.8}, {"pond", 0.5, 2.5}, {"splash", 0.8, 2.6}, {"drive_pond", 2.6, 5.4}, {"under_water", 1, 2.4}, {"hit_crate", 0.9, 2.4}, {"hit_drum", 0.9, 2.7},
            {"glass_breaks", 0, 1.4}, {"drive_glass", 0, 2.6}, {"drive_crates", 0, 2.8}, {"camp_fire", 1, 3.6}, {"drive_pickup", 3.4, 5.4}, {"scene_blast", 0.1, 4.6}, {"blast_150m", 0.2, 3.4}, {"petrol_20m", 0, 3.0}};
        Wave all; const std::vector<Piece> ps = pieces(); const int rate = 44100;
        for (const auto& q : list) for (const Piece& p : ps) if (!std::strcmp(p.name, q.name)) {
            const Wave w = p.make(rate); const size_t a = 2 * size_t(q.from * rate), b = std::min(w.size(), 2 * size_t(q.to * rate)), fade = size_t(0.03 * rate);
            std::printf("%5.1f s  %s\n", double(all.size() / 2) / rate, p.name);
            for (size_t i = a; i < b; ++i) all.push_back(w[i] * std::min({1.0f, q.from > 0 ? float((i - a) / 2) / float(fade) : 1.0f, float((b - i) / 2) / float(fade)}));
        }
        std::printf("%.1f s in all, peak %.3f\n", double(all.size() / 2) / rate, double(peakOf(all)));
        save(argv[2], all, rate);
        return bad != 0;
    }
    if (what == "cost") { cost(true); return 0; }
    if (what == "orders") {   // dB of the lines of the firing against the first
        for (int preset : {7, 0, 8, 9}) { Stage st; st.synth.mixer().mute = ~1u; const float rpm = preset == 8 ? 1600.0f : 3600.0f; st.car(preset, rpm, 0.9f); st.run(3); const std::vector<float> x = left(st.out, 1.5, 2.9); const double f = double(rpm) / 120 * engineOf(preset).cylinders; std::printf("%-12s", engineOf(preset).name); for (int k = 1; k <= 12; ++k) { double best = 0; for (double d = -3; d <= 3; d += 0.5) best = std::max(best, tone(x, f * k + d)); static double one; if (k == 1) one = best; std::printf(" %5.1f", 20 * std::log10(best / one)); } std::printf("\n"); }
        return 0;
    }
    if (what == "threads") { threads(); return bad != 0; }
    formulas(); behaviour(); limits(); repeats(); balance(); threads();
    std::printf(bad ? "%d BAD\n" : "all hold\n", bad);
    return bad != 0;
}
