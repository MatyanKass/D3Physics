#include "app.h"
#include "../phone/live_fire.h"

#include <cstdarg>
#include <cstdio>
#include <cstring>

#ifndef D3_DEMO_MODELS
#define D3_DEMO_MODELS 0
#endif

#ifdef D3_FIRE_MOCK
#include D3_FIRE_MOCK   // a header outside the repository with made-up fires, for pictures
#endif

namespace app {
namespace {

const char* const kCars[] = {"Аркада", "Дрифт", "Ралли", "Грузовик", "Реалистичная", "Танк", "Мотоцикл", "Пикап", "Бортовой грузовик", "Багги"};
const char* const kSceneNames[kScenes] = {"Куча, 200 тел", "Куча, 1000 тел", "Пирамида, 210", "20 машин", "12 манекенов", "Стена и ядра"};
const char* const kWorldNames[kWorlds] = {"Двор", "300 тел", "1000 тел", "3000 тел", "Большая стена", "20 машин"};
constexpr float kInk[4] = {0.949f, 0.941f, 0.918f, 1}, kDim[4] = {0.725f, 0.714f, 0.675f, 1}, kPanel[4] = {0.078f, 0.094f, 0.11f, 0.62f}, kHot[4] = {1, 0.541f, 0.239f, 1},
                kDark[4] = {0.106f, 0.071f, 0.031f, 1}, kBad[4] = {1, 0.35f, 0.3f, 1}, kGood[4] = {0.55f, 0.9f, 0.55f, 1};
constexpr float kPondX = 34, kPondZ = -38;
constexpr int kSides[] = {360, 432, 540, 648, 720, 864, 1080, 1440, 2160};   // px of the shorter side of the picture

std::string say(const char* f, ...) {   // decimal commas are put in by num()
    char b[400];
    va_list a; va_start(a, f); std::vsnprintf(b, sizeof b, f, a); va_end(a);
    return b;
}
std::string num(double v, int digits) {
    std::string s = say("%.*f", digits, v);
    for (char& c : s) if (c == '.') c = ',';
    return s;
}
// Where the driver's eyes are, for cars with a cabin; else above the bonnet.
V3 driverEye(int preset, float lift) {
    switch (D3_DEMO_MODELS ? preset : 10) {
        case 0: case 1: case 2: case 4: return {0.355f, 1.10f + lift, -0.20f};
        case 7: return {0.40f, 1.49f, 0.02f};
        case 8: return {0.48f, 2.00f, 1.58f};
        case 9: return {0.29f, 1.24f, -0.40f};
        default: return {0, preset == 3 ? 2.6f : 1.25f, 0.5f};
    }
}
float away(V3 eye) { return std::hypot(eye.x - kPondX, eye.z - kPondZ); }

}  // namespace

// What the button blows up (demo_blast_kind) and in what weather (demo_weather).
static const char* const kCharges[] = {"Взрывчатка", "Бензин", "Заряд в земле"};
struct Sky { const char* name; float wind, humidity, celsius, wet, night; };
static constexpr Sky kSkies[] = {{"Погода: ясно", 2.5f, 0.5f, 20, 0, 0}, {"Погода: ветер", 9, 0.4f, 18, 0, 0}, {"Погода: буря", 20, 0.6f, 14, 0, 0}, {"Погода: сыро", 1, 0.97f, 8, 0.4f, 0}, {"Погода: после дождя", 3, 0.8f, 14, 1, 0}, {"Погода: ночь", 1.5f, 0.6f, 12, 0, 1}};

App::App(int threads, bool byHand, int shadowSize, bool simple) : plain(simple), sim_(threads), byHand_(byHand), shadowSize_(shadowSize) {
    if (!font_.loadSystem()) logLine("no font with Russian letters found");
    else logLine("font: " + font_.path());
    buttons_ = {{kCars[0], Key::Car, {}, false}, {"Шар", Key::Ball, {}, false}, {"Взрыв", Key::Blast, {}, false}, {"Ящики", Key::Crates, {}, false}, {"Замедление", Key::Slow, {}, false},
                {"Камера", Key::Cam, {}, false}, {"На колёса", Key::Upright, {}, false}, {"Заново", Key::Reset, {}, false}, {"Звук", Key::Sound, {}, false}, {"Тест скорости", Key::Test, {}, false}, {"Сцены", Key::Worlds, {}, false}, {"Объёмная вода", Key::Volume, {}, false}, {kCharges[0], Key::Charge, {}, false}, {kSkies[0].name, Key::Weather, {}, false}};
    puffs_.reserve(600);
#if D3_DEMO_MODELS
    if (!plain) { const double t = seconds(); sim_.useModels(modelLibrary()); logLine("models: " + num((seconds() - t) * 1000, 0) + " ms"); }
#endif
    if (!byHand) sim_.start();
}
App::~App() = default;

bool App::makeGl() {
    if (!gl_) {
        gl_ = makeGlRenderer();
#if D3_DEMO_MODELS
        const models::Library* l = plain ? nullptr : modelLibrary();
        wardrobe_.make(l, &sim_.decor()); gl_->useModels(l, atOnce);
#endif
    }
    ready_ = gl_->make(sim_, shadowSize_);
    if (!ready_) { error = gl_->error(); logLine("renderer: " + error); }
    else logLine("renderer: " + gl_->card() + (gl_->countsTime() ? ", counts its time" : ", does not count its time"));
    return ready_;
}
void App::dropGl(bool gone) { if (gl_ && ready_) gl_->drop(gone); ready_ = false; }
void App::pause(bool on) { paused_ = on; sim_.pause(on || test_ == 4); if (on) letGo(); sound(soundOn_ && !on); last_ = 0; }
void App::advance(int n) { sim_.step(n); }

// ---------------------------------------------------------------- hands

void App::press(Key k) {
    switch (k) {
        case Key::Car: preset_ = (preset_ + 1) % (D3_DEMO_MODELS && !plain ? 10 : 7); buttons_[0].text = kCars[preset_]; sim_.send({Command::Car, {float(preset_)}}); break;
        case Key::Ball: { const V3 f = unit(at_ - eye_), p = eye_ + f * 1.5f; sim_.send({Command::Ball, {p.x, p.y, p.z, f.x, f.y + 0.04f, f.z}}); break; }
        case Key::Blast: sim_.send({Command::Blast, {}}); break;
        case Key::Crates: sim_.send({Command::Crates, {50}}); break;
        case Key::Slow: slow_ = !slow_; buttons_[4].on = slow_; sim_.send({Command::Slow, {slow_ ? 1.0f : 0.0f}}); break;
        case Key::Cam: mode_ = (mode_ + 1) % 3; break;
        case Key::Upright: sim_.send({Command::Upright, {}}); break;
        case Key::Reset: sim_.send({Command::Reset, {}}); break;
        case Key::Sound: soundOn_ = !soundOn_; sound(soundOn_); break;
        case Key::Test: startTest(); break;
        case Key::Charge: charge_ = (charge_ + 1) % 3; buttons_[12].text = kCharges[charge_]; sim_.send({Command::Kind_, {float(charge_)}}); break;
        case Key::Weather: {
            sky_ = (sky_ + 1) % int(std::size(kSkies));
            const Sky& k = kSkies[sky_];
            buttons_[13].text = k.name; sim_.send({Command::Weather, {k.wind, 0.405f, k.humidity, k.celsius, k.wet, k.night}});
            break;
        }
        case Key::Worlds: menuOpen_ = !menuOpen_; buttons_[10].on = menuOpen_; break;
        case Key::Volume: volume_ = !volume_; buttons_[11].on = volume_; sim_.send({Command::Volume, {volumeSize()}}); break;
        case Key::Back: if (menuOpen_) press(Key::Worlds); if (test_ == 4) { test_ = 0; sim_.send({Command::Volume, {volumeSize()}}); sim_.pause(paused_); } break;
        default: break;
    }
}
void App::key(Key k, bool down) {
    if (int(k) < int(Key::Car)) { keys_[int(k)] = down; return; }
    if (down && (test_ == 0 || k == Key::Back)) press(k);
}
// Off: the speaker is given back altogether, so it costs nothing.
void App::sound(bool on) {
    if (on && !speaker_) speaker_ = openSpeaker(synth_);
    else if (!on) speaker_.reset();
    if (on && !speaker_) soundOn_ = false;
    buttons_[8].on = soundOn_;
}
void App::letGo() { fingers_.clear(); for (bool& k : keys_) k = false; }

void App::finger(int id, bool down, float px, float py) {
    const float u = std::max(0.1f, win_.density), x = px / u, y = py / u;
    fingers_.erase(std::remove_if(fingers_.begin(), fingers_.end(), [&](const Finger& f) { return f.id == id; }), fingers_.end());
    if (!down) return;
    if (test_) { if (test_ == 4 && close_.has(x, y, 8)) press(Key::Back); return; }
    if (menuOpen_ && !buttons_[10].at.has(x, y, 2)) {   // a choice, or a touch beside it that closes it
        for (int i = 0; i < kWorlds; ++i) if (menu_[i].has(x, y)) { world_ = i; sim_.send({Command::World, {float(i)}}); }
        press(Key::Worlds);
        return;
    }
    Finger f{id, Camera, x, y, -1};
    if (win_.touch) {
        const Role roles[] = {Nitro, Hand, Brake, Gas};
        for (int i = 0; i < 4; ++i) if (pedal_[i].has(x, y, 4)) f.role = roles[i];
        if (stick_.has(x, y, 12)) f.role = Stick;
    }
    for (size_t i = 0; i < buttons_.size(); ++i) if (buttons_[i].at.has(x, y, 2)) { f.role = Press; f.button = int(i); }
    if (f.role == Camera && statRect_.has(x, y, 6)) { statLong_ = !statLong_; shownAt_ = 0; f.role = Used; }
    fingers_.push_back(f);
    if (f.role == Press) press(buttons_[size_t(f.button)].key);
}
void App::move(int id, float px, float py) {
    const float u = std::max(0.1f, win_.density), x = px / u, y = py / u;
    for (Finger& f : fingers_) if (f.id == id) {
        if (f.role == Camera) { orbit_ -= (x - f.x) * 0.006f; lift_ = std::clamp(lift_ + (y - f.y) * 0.004f, -0.25f, 1.1f); held_ = 2.5f; }
        else if (win_.touch && (f.role == Gas || f.role == Brake || f.role == Hand || f.role == Nitro)) {   // a thumb may slide from one pedal to the next
            const Role roles[] = {Nitro, Hand, Brake, Gas};
            for (int i = 0; i < 4; ++i) if (pedal_[i].has(x, y, 4)) f.role = roles[i];
        }
        f.x = x; f.y = y;
    }
}
void App::control() {
    Input in;
    in.gas = keys_[int(Key::Up)]; in.brake = keys_[int(Key::Down)]; in.hand = keys_[int(Key::Hand)]; in.nitro = keys_[int(Key::Nitro)];
    in.steer = float(keys_[int(Key::Right)]) - float(keys_[int(Key::Left)]);
    for (const Finger& f : fingers_) switch (f.role) {
        case Gas: in.gas = 1; break; case Brake: in.brake = 1; break; case Hand: in.hand = 1; break; case Nitro: in.nitro = 1; break;
        case Stick: in.steer += std::clamp((f.x - stick_.x - stick_.w / 2) / (stick_.w / 2 - 26), -1.0f, 1.0f); break;
        default: break;
    }
    in.gas = std::max(in.gas, pad_.gas); in.brake = std::max(in.brake, pad_.brake); in.hand = std::max(in.hand, pad_.hand); in.nitro = std::max(in.nitro, pad_.nitro);
    in.steer = std::clamp(in.steer + pad_.steer, -1.0f, 1.0f);
    if (test_) in = {};
    sim_.input(in);
}

// ---------------------------------------------------------------- camera

void App::follow(const Sim::View& v, float mix, float dt) {
    const auto& b = v.now->info;
    const auto& a = v.before && v.before->era == v.now->era ? v.before->info : b;
    V3 p{b[0], b[1], b[2]}, was{a[0], a[1], a[2]};
    Q4 q{b[3], b[4], b[5], b[6]};
    if (len(p - was) < 3) { p = lerp(was, p, mix); q = nlerp({a[3], a[4], a[5], a[6]}, q, mix); }
    const V3 vel{b[7], b[8], b[9]}, f = turn(q, {0, 0, 1});
    const float fast = std::hypot(vel.x, vel.z);
    const float want = fast > 3 && dot(vel, f) > 0 ? std::atan2(vel.x, vel.z) : std::atan2(f.x, f.z);
    float d = want - yaw_;
    d = std::atan2(std::sin(d), std::cos(d));
    yaw_ += snap_ ? d : d * (1 - std::exp(-4 * dt));
    held_ -= dt;
    if (held_ < 0 && fast > 4) { orbit_ *= std::exp(-2 * dt); lift_ *= std::exp(-2 * dt); }
    const float reach[] = {6.2f, 13, 0}, high[] = {2.1f, 5, 0};
    const float y = yaw_ + orbit_, far = reach[mode_] * (preset_ == 3 || preset_ == 5 || preset_ == 8 ? 1.5f : 1.0f) + fast * 0.03f, up = high[mode_] * (preset_ == 3 || preset_ == 8 ? 1.6f : 1.0f) + far * std::sin(lift_);
    snap_ = false;
    glide_ = fixed_ ? V3{} : vel;
    if (fixed_) return;
    if (ride_) { eye_ = p + turn(q, rideEye_); at_ = p + turn(q, rideAt_); return; }
    if (mode_ == 2) { eye_ = p + turn(q, driverEye(plain ? 10 : preset_, v.now->cars.empty() ? 0.0f : v.now->cars[0].lift)); at_ = eye_ + turn(q, {std::sin(orbit_), -lift_ * 0.5f, std::cos(orbit_)}); }
    else { at_ = p + V3{0, 1.1f, 0}; eye_ = p + V3{-std::sin(y) * far, 1 + up, -std::cos(y) * far}; }
}

// ---------------------------------------------------------------- smoke, dust, fire: only for the eye

void App::puff(V3 p, V3 v, float size, float life, const float* rgb, float a) {
    if (puffs_.size() >= 550) puffs_.erase(puffs_.begin());
    Puff q{p, v, size, life, 0, {0, 0, 0}, a};
    std::copy(rgb, rgb + 3, q.rgb);
    puffs_.push_back(q);
}
void App::smoke(float dt) {
    for (Puff& s : puffs_) { s.age += dt; s.p = s.p + s.v * dt; s.v = s.v * std::max(0.0f, 1 - 1.5f * dt); }
    puffs_.erase(std::remove_if(puffs_.begin(), puffs_.end(), [](const Puff& s) { return s.age >= s.life; }), puffs_.end());
}
void App::effects(const Events& e) {
    static const float dust[] = {0.72f, 0.68f, 0.62f}, crack[] = {0.70f, 0.66f, 0.60f}, skid[] = {0.82f, 0.82f, 0.80f};
    int i = 0;
    for (const Spark& s : e.sparks) {
        const V3 at{s.p[0], s.p[1], s.p[2]};
        ++i;
        if (s.kind < 0) continue;
        if (s.kind > 1.5f) {
            if (s.kind > 30) continue;   // a blast: its fire and smoke are in Frame::fx
            const float n = std::min(5.0f, s.kind / 2);
            for (int j = 0; float(j) < n; ++j) {
                V3 p = at, v; p.x += spread(0.4f); p.y += spread(0.3f); p.z += spread(0.4f); v.x = spread(2); v.y = random() * 2.2f; v.z = spread(2);
                puff(p, v, 0.7f, 0.8f + random(), crack, 0.4f);
            }
        } else if (i % 2 == 0) puff(at, {s.v[0] * 0.4f, s.v[1] * 0.4f + 0.3f, s.v[2] * 0.4f}, 0.35f, 0.8f, dust, 0.4f);
    }
    for (const Skid& s : e.skids) {
        V3 p{s.p[0], s.p[1] + 0.15f, s.p[2]}, v{0, 0.5f, 0}; p.x += spread(0.1f); p.z += spread(0.1f); v.x = spread(0.4f); v.z = spread(0.4f);
        puff(p, v, 0.8f, 0.9f, skid, 0.25f * s.much);
    }
}
// Hands the scene to the sound, with the place of the camera as that of the ears.
void App::listen(const Frame& f) {
    if (!speaker_) return;
    d3sound::Ears e{{eye_.x, eye_.y, eye_.z}, {at_.x - eye_.x, at_.y - eye_.y, at_.z - eye_.z}, mode_ == 2 && !fixed_ && !ride_ ? 1.0f : 0.0f, 0};
    const float l = std::max(1e-3f, len(at_ - eye_));
    for (float& v : e.ahead) v /= l;
    if (eye_.y < f.sound.level && std::max(std::fabs(eye_.x - kPondX), std::fabs(eye_.z - kPondZ)) < 16) e.under = e.inside > 0 ? 0.6f : 1.0f;
    synth_.hear(f.sound, events_.sounds.data(), int(events_.sounds.size()), e);
}
void App::dots() {
    dots_.clear(); far_.clear();
    for (size_t i = 0; i < puffs_.size(); ++i) { const V3 d = puffs_[i].p - eye_; far_.push_back({-dot(d, d), int(i)}); }
    std::sort(far_.begin(), far_.end());
    for (const auto& f : far_) {
        const Puff& s = puffs_[size_t(f.second)];
        const float t = s.age / s.life;
        dots_.push_back({{s.p.x, s.p.y, s.p.z}, s.size * (0.4f + 1.3f * t), {s.rgb[0], s.rgb[1], s.rgb[2], s.a * (1 - t)}});
    }
}

// ---------------------------------------------------------------- every frame

// The look of fire for this device, and the number of parcels of hot gas asked of the simulation with it.
void App::flames(const Frame* f) {
    if (fireLook < 0) fireLook = fireTop_ = win_.touch ? 1 : 2;
    constexpr int kAsked[] = {160, 600, 1200, 4000};
    const int puffs = std::min(kAsked[std::clamp(fireLook, 0, 3)], d3fire::kPuffs);   // the snapshot holds no more
    if (puffs != firePuffs_) { firePuffs_ = puffs; sim_.send({Command::Fire, {float(puffs)}}); }
    fx_ = f ? &f->fx : nullptr;
#ifdef D3_FIRE_MOCK
    mockFire(fx_, fireLook);
#endif
}

// A device that cannot keep up gets a cheaper look of the water (near it) and then fewer pixels; one with time to spare
// gets more. What was given back and had to go again soon is tried half as often.
void App::ease(float dt) {
    if (byHand_) return;
    if (test_) return;
    const float budget = 1000 / std::clamp(win_.hz, 60.0f, 144.0f);
    const GpuTimes g = gl_->times();
    const bool near = away(eye_) < 40;
    paceBack_ += dt;
    if (paceBack_ > 120) paceWait_ = std::max(8.0f, paceWait_ - 0.1f * dt);
    paceSlow_ = fps_ < 42 || (g.known && g.all > 15.5f) ? paceSlow_ + dt : 0;
    paceEasy_ = fps_ > 55 ? paceEasy_ + dt : 0;
    const int shorter = std::min(win_.w, win_.h);
    // only fire that is on the screen costs anything worth giving up
    // and only a card that is late, or whose clock is not known, is helped by less of it
    const bool burning = gl_->fireSeen() > 0.01f && (!g.known || (g.all > 0.75f * budget && g.fire + g.flow > 0.2f * g.all));
    if (paceSlow_ > 2.5f && ((burning && fireLook > 0) || (near && waterLook > 0) || level_ > 0)) {
        if (burning && fireLook > 0) --fireLook; else if (near && waterLook > 0) --waterLook; else --level_;
        if (paceBack_ < 15) paceWait_ = std::min(240.0f, 2 * paceWait_);
        paceSlow_ = paceEasy_ = 0;
    } else if (paceEasy_ > paceWait_) {
        paceEasy_ = 0;
        if (waterLook < 2 && (!g.known || g.all < 0.6f * budget)) { ++waterLook; paceBack_ = 0; return; }
        if (fireLook < fireTop_ && (!g.known || g.all < 0.6f * budget)) { ++fireLook; paceBack_ = 0; return; }
        if (level_ + 1 >= int(std::size(kSides)) || kSides[level_] >= shorter) return;
        const float grows = std::min(1.0f, float(kSides[level_ + 1]) / float(shorter)) / (float(kSides[level_]) / float(shorter));
        // without a clock on the card only the way back up to where it began
        if (g.known ? g.all * grows * grows < 0.6f * budget : level_ < 3) { ++level_; paceBack_ = 0; }
    }
}

void App::frame(const View2D& win, double now) {
    if (!ready_ || win.w <= 0 || win.h <= 0) return;
    const double cpu = threadCpu();
    const bool resized = win.w != win_.w || win.h != win_.h || win.density != win_.density || std::memcmp(win.inset, win_.inset, sizeof win.inset) != 0 || win.touch != win_.touch;
    win_ = win;
    if (resized) letGo();
    if (level_ < 0) level_ = 3;
    layout();

    // the moment this picture is shown: a whole number of display frames after the last one, drawn slowly to the clock
    const double raw = last_ > 0 ? now - last_ : 0;
    last_ = now;
    const float dt = float(std::clamp(raw, 0.0, 0.1));
    if (raw <= 0 || raw > 0.5) clock_ = now;
    else if (win.hz > 20 && !byHand_) {
        const double period = 1.0 / double(win.hz);
        clock_ += std::max(1.0, std::round((now - clock_) / period)) * period;
        clock_ += (now - clock_) * 0.06;
    } else clock_ = now;
    if (raw > 0) fps_ = 1 / (1 / fps_ + (std::max(dt, 0.001f) - 1 / fps_) * 0.05f);

    control();
    sim_.wantWater(away(eye_) < 170);
    const double was = playhead_.at(), at = byHand_ ? 1e300 : playhead_.show(sim_.beat(), clock_, clock_ - clockWas_);
    clockWas_ = clock_;
    const Sim::View v = sim_.look(events_, at);
    float mix = 1;
    if (v.now) {
        const Frame& f = *v.now;
        if (f.era != seenEra_) { seenEra_ = f.era; puffs_.clear(); snap_ = true; }
        if (f.step != seenStep_) { phys_ += (f.stepMs - phys_) * 0.08f; for (size_t k = 0; k < 8; ++k) part_[k] += (f.ms[k] - part_[k]) * 0.08f; zone_ += ((f.zoneMs > 0 ? f.zoneMs + f.surfaceMs : 0) - zone_) * 0.08f; }
        if (v.before && !byHand_) mix = float(std::clamp((at - double(v.before->step)) / double(v.now->step - v.before->step), 0.0, 1.0));
        // how evenly the pictures move: the largest and the smallest way of the last seconds, in steps, against the time that passed
        if (raw > 0 && raw < 0.2 && !byHand_) { const double way = (at - was) * double(f.each) / raw; if (last_ - evenFrom_ > 2) { evenFrom_ = last_; evenLow_ = evenMin_; evenHigh_ = evenMax_; evenMin_ = 9; evenMax_ = 0; } evenMin_ = std::min(evenMin_, float(way)); evenMax_ = std::max(evenMax_, float(way)); }
        const float slow = byHand_ ? 1 / 60.0f : dt * (1 / 60.0f) / f.each;
        effects(events_); smoke(slow);
        if (test_ != 2 && test_ != 3) follow(v, mix, dt);
        dots();
        listen(f);
        seenStep_ = f.step;
    }
    if (speaker_) speaker_->tick();
    test(v, dt);
    flames(v.now);
    ease(dt);

    Scene s;
    s.before = v.before; s.now = test_ == 1 || test_ == 2 ? nullptr : v.now; s.mix = mix;
    s.eye = eye_; s.at = at_; s.hulls = &events_.hulls; s.dots = &dots_; s.waterLook = waterLook; s.glide = glide_; s.coarser = waterLook == 0 || level_ < 2 || sizeof(void*) == 4;
    const float scale = forceScale > 0 ? forceScale : std::min(1.0f, float(kSides[level_]) / float(std::min(win.w, win.h)));
    s.fx = test_ == 1 || test_ == 2 ? nullptr : fx_; s.fireLook = fireLook; { const GpuTimes g = gl_->times(); const int cells = win_.touch || fireLook < 2 || !g.known ? fireLook : 3; s.liveLook = byHand_ ? fireLook : test_ == 3 ? testLive_ : liveGuard_.next(g.known ? g.fire + g.flow : -1, LiveGuard::room(1000 / 60.0f, g.all, g.fire + g.flow), gl_->fireSeen() > 0.01f, dt, cells, win_.touch ? 0 : 1); } s.haze = haze; s.flowOnly = flowOnly; s.time = v.now ? v.now->time : 0;
    if (s.fx) {   // the shake of a blast, when its sound arrives
        const d3fire::Feel felt = d3fire::feel(s.fx->booms.data(), int(s.fx->booms.size() / 8), eye_.x, eye_.y, eye_.z, feel_);
        const V3 shake{felt.dx, felt.dy, felt.dz};
        s.eye = s.eye + shake; s.at = s.at + shake;
    }
    s.width = picW_ = std::max(2, int(std::lround(float(win.w) * scale))); s.height = picH_ = std::max(2, int(std::lround(float(win.h) * scale)));
#if D3_DEMO_MODELS
    wardrobe_.dress(s);
#endif
    buildHud(v);
    gl_->draw(s, hud_, win.w, win.h);
    cpuMs_ = float((seconds() - now) * 1000) - gl_->waited();
    cpuOwn_ = float((threadCpu() - cpu) * 1000);
    hint_.make({threadId()}, 0.003);
    hint_.report(double(cpuOwn_) * 1e-3);
}

// ---------------------------------------------------------------- the speed test

void App::startTest() {
    if (test_ || byHand_) return;
    letGo();
    if (menuOpen_) press(Key::Worlds);
    soundOn_ = false; sound(false);
    pond_ = {}; pond_.thermalBefore = win_.thermal; frameTimes_.clear();
    test_ = 1;
    sim_.bench();
}
constexpr double kFireStage = 4;   // s for each size of the cells
// What live fire costs with these cells, for the table and the log.
std::string App::liveLine(int size) const {
    const auto& q = pond_.live[size]; const double n = std::max(1, q.n); const d3fire::LiveLevel l = d3fire::liveLevel(size);
    const std::string what = size ? "огонь, клеток " + std::to_string(2 * l.n[0]) + "×" + std::to_string(2 * l.n[1]) + "×" + std::to_string(2 * l.n[2]) : std::string("огонь плёнками");
    return what + ": " + (q.n ? "видеокарта " + num(float((q.fire + q.flow) / n), 2) + " мс (газ " + num(float(q.flow / n), 2) + ", картинка " + num(float(q.fire / n), 2) + "), худшее " + num(float(q.worst), 1) + ", весь кадр " + num(float(q.all / n), 1) : "часов видеокарты нет")
         + ", кадр каждые " + num(float(1000 * q.frame / std::max(1, q.frames)), 1) + " мс";
}
void App::test(const Sim::View& v, float) {
    if (test_ == 1 && !sim_.benchState().running) {
        test_ = 2; testFrom_ = 0;
        sim_.pause(false);
        sim_.send({Command::Slow, {0}}); slow_ = false; buttons_[4].on = false;
        sim_.send({Command::Quality, {0}}); sim_.send({Command::Volume, {0}}); sim_.send({Command::World, {0}}); world_ = 0; sim_.send({Command::Place, {37, 0.1f, -70, 0, 14}});
        pond_.seen = v.now ? uint64_t(v.now->era) : 0;
        logLine("test: scenes done, now the pond");
    } else if (test_ == 2 && v.now && uint64_t(v.now->era) != pond_.seen) {
        test_ = 3; testFrom_ = last_; pond_.seen = 0; pond_.from = v.now->step;
        eye_ = {18, 4, -58}; at_ = {34, -0.5f, -40};
    } else if (test_ == 3 && v.now) {
        const double t = last_ - testFrom_;
        if (t > 1.5 && !pond_.crates) { pond_.crates = true; pond_.crateStep = v.now->step; sim_.send({Command::Crates, {50}}); }
        static double before = 0;
        if (t > 9 && testLive_ != 0) {   // then live fire near by, each size of its cells in turn, the last with films
            if (testLive_ > 3) { testLook_ = fireLook; testLive_ = 3; testSince_ = last_; testShots_ = 0; before = 0; }
            else if (last_ - testSince_ > kFireStage && testShots_ > 16) { --testLive_; testSince_ = last_; testShots_ = 0; before = 0; }
        }
        const bool fires = testLive_ < 4;
        if (fires) {
            fireLook = 2; eye_ = {-14.0f, 1.6f, -41.6f}; at_ = {-16, 0.8f, -38}; ++testShots_;
            if (last_ - testSince_ > 2 && testShots_ > 10) {   // films and new cells have changed places by then, and the card's clock, some pictures late, tells of these cells
                auto& to = pond_.live[testLive_]; const GpuTimes g = gl_->times();
                if (before > 0) { to.frame += last_ - before; ++to.frames; }
                before = last_;
                if (g.known) { ++to.n; to.fire += g.fire; to.flow += g.flow; to.all += g.all; to.worst = std::max(to.worst, double(g.fire + g.flow)); }
            }
        }
        if (t > 1 && !fires) {   // the first second does not count
            if (before > 0) { const double d = last_ - before; ++pond_.frames; pond_.time += d; if (d > pond_.worst) { pond_.worst = d; pond_.worstEnd = seconds(); } pond_.cpu += double(cpuMs_); pond_.own += double(cpuOwn_); frameTimes_.push_back(d); }
            before = last_;
            if (v.now->step != pond_.seen) {
                pond_.seen = v.now->step; ++pond_.steps;
                for (size_t k = 0; k < 8; ++k) pond_.part[k] += double(v.now->ms[k]);
                pond_.step += double(v.now->stepMs); pond_.loops += v.now->loops; pond_.alone += v.now->alone; pond_.wakes += v.now->wakes;
                if (pond_.steps % 60 == 30) pond_.ghz = std::max(pond_.ghz, fastestNow());
                if (double(v.now->stepMs) > pond_.stepWorst) {   // where its time went, without the big fields
                    pond_.stepWorst = double(v.now->stepMs);
                    Frame& w = pond_.worst_; w.step = v.now->step; w.ms = v.now->ms; w.stepMs = v.now->stepMs; w.copyMs = v.now->copyMs; w.gridMs = v.now->gridMs; w.cpuMs = v.now->cpuMs; w.waitMs = v.now->waitMs;
                    w.waterPart = v.now->waterPart; w.kernelMs = v.now->kernelMs; w.faults = v.now->faults; w.end = v.now->end; w.waterMs = v.now->waterMs; w.zoneGrains = int(v.now->drops.size() / 24);
                } pond_.copy += double(v.now->copyMs);
            }
            const GpuTimes g = gl_->times();
            if (g.known) {
                ++pond_.gpuFrames;
                pond_.gpu.water += g.water; pond_.gpu.shadow += g.shadow; pond_.gpu.solid += g.solid; pond_.gpu.clear += g.clear; pond_.gpu.spray += g.spray; pond_.gpu.fire += g.fire; pond_.gpu.flow += g.flow; pond_.gpuWorst.fire = std::max(pond_.gpuWorst.fire, g.fire + g.flow); pond_.gpu.last += g.last; pond_.gpu.all += g.all;
                pond_.gpuWorst.all = std::max(pond_.gpuWorst.all, g.all);
            }
        }
        if (testLive_ == 0 && last_ - testSince_ > kFireStage && testShots_ > 16) {
            before = 0; test_ = 4; fireLook = testLook_; testLive_ = 4;
            for (int k = 3; k >= 0; --k) logLine("test: " + liveLine(k));
            sim_.send({Command::Quality, {-1}});
            sim_.pause(true);
            std::sort(frameTimes_.begin(), frameTimes_.end());
            for (int i = 0; i < kScenes; ++i) { const BenchRow r = sim_.benchState().rows[i]; logLine(say("test: %s | 1: %.2f | 2: %.2f | %d: %.2f, worst %.2f | near: %.2f | warm: %.2f | GHz %.2f %.2f %.2f %.2f %.2f | loops %d + %d alone, wakes %.1f | %08x %s", kSceneNames[i], r.ms[0], r.ms[1], sim_.threads(), r.ms[2], r.worst[2], r.ms[3], r.ms[4], double(r.ghz[0]), double(r.ghz[1]), double(r.ghz[2]), double(r.ghz[3]), double(r.ghz[4]), r.loops, r.alone, double(r.wakes), r.print[0], r.print[0] == kExpected[i] && r.same() ? "ok" : "WRONG")); }
        }
    }
}

// ---------------------------------------------------------------- the layer on top

void App::box(Rect r, float radius, const float* c, bool line) {
    const float u = win_.density, hx = r.w * u / 2, hy = r.h * u / 2, cx = (r.x + r.w / 2) * u, cy = (r.y + r.h / 2) * u;
    HudVertex v[4];
    for (int i = 0; i < 4; ++i) { const float sx = i & 1 ? 1.0f : -1.0f, sy = i & 2 ? 1.0f : -1.0f; v[i] = {cx + sx * hx, cy + sy * hy, sx * hx, sy * hy, hx, hy, std::min({radius * u, hx, hy}), line ? std::max(1.0f, u) : 0.0f, {c[0], c[1], c[2], c[3]}}; }
    for (int i : {0, 1, 2, 2, 1, 3}) hud_.v.push_back(v[i]);
}
float App::text(float x, float y, const std::string& s, float size, const float* c, float align, bool shadow) {
    const float u = win_.density;
    const int px = std::max(6, int(std::lround(size * u)));
    const float w = font_.width(s, px);
    static const float black[4] = {0, 0, 0, 0.75f};
    for (int pass = shadow ? 0 : 1; pass < 2; ++pass) {
        const float* k = pass ? c : black;
        float at = std::round(x * u - w * align) + (pass ? 0 : std::max(1.0f, u * 0.5f));
        const float base = std::round(y * u) + (pass ? 0 : std::max(1.0f, u * 0.8f));
        for (const char* p = s.c_str(); *p;) {
            const Font::Glyph& g = font_.glyph(Font::next(p), px);
            if (g.ink) {
                const float X = std::round(at);
                HudVertex v[4];
                for (int i = 0; i < 4; ++i) v[i] = {X + (i & 1 ? g.x1 : g.x0), base + (i & 2 ? g.y1 : g.y0), i & 1 ? g.u1 : g.u0, i & 2 ? g.v1 : g.v0, 0, 0, -1, 0, {k[0], k[1], k[2], k[3]}};
                for (int i : {0, 1, 2, 2, 1, 3}) hud_.v.push_back(v[i]);
            }
            at += g.step;
        }
    }
    return w / u;
}

void App::layout() {
    const float u = win_.density, W = float(win_.w) / u, H = float(win_.h) / u;
    const float l = std::max(10.0f, win_.inset[0] / u + 4), t = std::max(10.0f, win_.inset[1] / u + 4), r = W - std::max(10.0f, win_.inset[2] / u + 4), b = win_.inset[3] / u;
    const bool low = H < 430;
    const float high = low ? 34.0f : 40.0f, size = low ? 12.0f : 14.0f, pad = low ? 9.0f : 13.0f, gap = low ? 4.0f : 6.0f;
    float x = l, y = low ? std::max(6.0f, win_.inset[1] / u + 2) : t;
    for (Button& k : buttons_) {
        const float w = font_.width(k.text, std::max(6, int(std::lround(size * u)))) / u + 2 * pad;
        if (x + w > r && x > l) { x = l; y += high + gap; }
        k.at = {x, y, w, high};
        x += w + gap;
    }
    statY_ = y + high + 8;
    {   // the list hangs under its button
        const Rect& b0 = buttons_[10].at;
        const int columns = low ? 2 : 1;
        const float w = 150, x0 = std::clamp(b0.x, l, std::max(l, r - float(columns) * (w + gap)));
        for (int i = 0; i < kWorlds; ++i) menu_[i] = {x0 + float(i % columns) * (w + gap), b0.y + high + gap + float(i / columns) * (high + gap), w, high};
    }
    const bool narrow = W < 500;
    const float bottom = H - b, row = low ? 50.0f : 58.0f, big = low ? 68.0f : 78.0f, wide = narrow ? 74.0f : 84.0f;
    const float px = r - 4 - 2 * wide - 8, py = bottom - (low ? 12.0f : 22.0f) - big - 8 - row;
    pedal_[0] = {px, py, wide, row}; pedal_[1] = {px + wide + 8, py, wide, row};
    pedal_[2] = {px, py + row + 8, wide, big}; pedal_[3] = {px + wide + 8, py + row + 8, wide, big};
    const float sw = narrow ? 136.0f : 150.0f;
    stick_ = {l + 8, bottom - (low ? 16.0f : 26.0f) - 92, sw, 92};
    speedY_ = narrow && win_.touch ? bottom - 178 : bottom - (low ? 6.0f : 14.0f);
}

void App::buildHud(const Sim::View& v) {
    hud_.v.clear();
    const float u = win_.density, W = float(win_.w) / u, H = float(win_.h) / u;
    if (showHud && !test_) {
        const bool low = H < 430;
        for (size_t i = 0; i < buttons_.size(); ++i) {
            const Button& k = buttons_[i];
            bool hot = k.on;
            for (const Finger& f : fingers_) hot = hot || (f.role == Press && f.button == int(i));
            box(k.at, 10, hot ? kHot : kPanel, true);
            const float size = low ? 12.0f : 14.0f;
            text(k.at.x + k.at.w / 2, k.at.y + k.at.h / 2 + size * 0.36f, k.text, size, hot ? kDark : kInk, 0.5f);
        }
        if (v.now && last_ - shownAt_ > 0.2) {
            shownAt_ = last_;
            const auto& i = v.now->info;
            speed_ = say("%d", int(std::lround(std::fabs(i[10]) * 3.6f)));
            gear_ = "км/ч · " + (i[12] < 0 ? std::string("R") : i[12] == 0 ? std::string("N") : say("%d", int(i[12])));
            rpm_ = std::clamp(i[11] / std::max(1.0f, i[22]), 0.0f, 1.0f);
            const GpuTimes g = gl_->times();
            stat_ = {say("%d кадров/с", int(std::lround(fps_))) + (win_.hz > 0 ? say(" из %d", int(std::lround(win_.hz))) : ""), "физика " + num(phys_, 1) + " мс"};
            if (statLong_) {
                stat_[1] += say(", потоков %d", sim_.threads());
                for (const std::string& s : {"  вода " + num(part_[3], 1) + ", воздух " + num(part_[6], 1), "  тела " + num(part_[0] + part_[1], 1) + ", ткань " + num(part_[7], 1), volume_ ? v.now->zoneMs > 0 ? "  объёмная вода " + num(zone_, 1) : std::string(v.now->volume ? "  объёмной воды сейчас нет" : "  объёмная вода убрана: не хватает времени") : std::string(),
                     g.known ? "видеокарта " + num(g.all, 1) + " мс" : "рисование " + num(cpuMs_, 1) + " мс",
                     "ход картинки " + num(evenLow_, 2) + "–" + num(evenHigh_, 2),   // the way of a picture against its time: 1 is even
                     say("тел %d, движутся %d", int(i[16]), int(i[17])), say("кусков %d", int(i[18])), "память " + num(i[20], 1) + " МБ",
                     say("качество %d из 10", 10 - int(i[28])), say("вода %d×%d, вид %d из 3", v.now->waterN, v.now->waterN, waterLook + 1), say("огонь, вид %d из 3", fireLook + 1) + (g.known ? ", клетки " + say("%d", liveGuard_.size()) + ", " + num(g.fire + g.flow, 1) + " мс" : ""), say("модели: %d тыс. треугольников", gl_->triangles() / 1000), say("картинка %d×%d", picW_, picH_)}) if (!s.empty()) stat_.push_back(s);
            }
        }
        const float x = std::max(12.0f, win_.inset[0] / u + 6), size = low ? 11.0f : 12.0f, step = size * 1.35f;
        // next to the pads there is little room in height: two columns there
        const size_t rows = low && statLong_ ? (stat_.size() + 1) / 2 : stat_.size();
        statRect_ = {x, statY_, rows < stat_.size() ? 320.0f : 160.0f, float(std::max(size_t(2), rows)) * step + 4};
        for (size_t k = 0; k < stat_.size(); ++k) text(x + (k / rows ? 160.0f : 0.0f), statY_ + size + float(k % rows) * step, stat_[k], size, kInk, 0, true);
        const float big = W < 500 ? 32.0f : low ? 26.0f : 42.0f;
        text(W / 2, speedY_ - 28, speed_, big, kInk, 0.5f, true);
        text(W / 2, speedY_ - 12, gear_, 12, kInk, 0.5f, true);
        static const float back[4] = {0, 0, 0, 0.45f};
        box({W / 2 - 65, speedY_ - 6, 130, 5}, 3, back, false);
        if (rpm_ > 0.02f) box({W / 2 - 65, speedY_ - 6, 130 * rpm_, 5}, 3, kHot, false);
        if (win_.touch) {
            box(stick_, 46, kPanel, true);
            float steer = 0; bool on[4] = {};
            for (const Finger& f : fingers_) {
                if (f.role == Stick) steer = std::clamp((f.x - stick_.x - stick_.w / 2) / (stick_.w / 2 - 26), -1.0f, 1.0f);
                on[0] |= f.role == Nitro; on[1] |= f.role == Hand; on[2] |= f.role == Brake; on[3] |= f.role == Gas;
            }
            static const float knob[4] = {1, 1, 1, 0.28f};
            box({stick_.x + stick_.w / 2 - 31 + steer * (stick_.w / 2 - 34), stick_.y + stick_.h / 2 - 31, 62, 62}, 31, knob, false);
            const char* names[] = {"Нитро", "Ручник", "Тормоз", "Газ"};
            for (int i = 0; i < 4; ++i) {
                const Rect& r = pedal_[i];
                box(r, 10, on[i] ? kHot : kPanel, true);
                text(r.x + r.w / 2, r.y + r.h / 2 + 5, names[i], i < 2 ? 13.0f : 16.0f, on[i] ? kDark : kInk, 0.5f);
            }
        }
        if (menuOpen_) for (int i = 0; i < kWorlds; ++i) {
            static const float solid[4] = {0.078f, 0.094f, 0.11f, 0.92f};
            const Rect& r = menu_[i];
            box(r, 10, i == world_ ? kHot : solid, true);
            text(r.x + 14, r.y + r.h / 2 + 5, kWorldNames[i], 14, i == world_ ? kDark : kInk);
        }
        if (!v.now) text(W / 2, H / 2, "Загружаю физику…", 16, kInk, 0.5f);
    }
    if (const float share = gl_->loaded(); share < 1 && !byHand_ && !test_) {   // under a second, on the first start
        static const float solid[4] = {0.078f, 0.094f, 0.11f, 1}, faint[4] = {1, 1, 1, 0.15f};
        box({-20, -20, W + 40, H + 40}, 0, solid, false);
        text(W / 2, H / 2 - 14, "Загрузка", 20, kInk, 0.5f);
        box({W / 2 - 90, H / 2 + 6, 180, 6}, 3, faint, false); box({W / 2 - 90, H / 2 + 6, std::max(6.0f, 180 * share), 6}, 3, kHot, false);
    }
    if (test_) testTable();
    hud_.atlas = &font_.atlas(); hud_.atlasVersion = font_.version();
}

// Everything on one screen: the owner sends a single screenshot of it.
void App::testTable() {
    const float u = win_.density, W = float(win_.w) / u, H = float(win_.h) / u;
    const auto b = sim_.benchState();
    if (test_ == 3) { text(W / 2, H - 20 - win_.inset[3] / u, testLive_ < 4 ? "Тест: огонь" : "Тест: пруд", 14, kInk, 0.5f, true); return; }
    static const float dim[4] = {0.07f, 0.086f, 0.10f, 0.86f};
    box({-20, -20, W + 40, H + 40}, 0, dim, false);
    const float l = std::max(12.0f, win_.inset[0] / u + 8), r = W - std::max(12.0f, win_.inset[2] / u + 8), top = std::max(10.0f, win_.inset[1] / u + 6), bottom = H - std::max(10.0f, win_.inset[3] / u + 6);
    std::vector<std::string> notes;
    if (test_ == 4) {
        const double n = std::max(1, pond_.steps), f = std::max(1, pond_.frames), g = std::max(1, pond_.gpuFrames);
        const double* p = pond_.part;
        for (int k = 3; k >= 0; --k) notes.push_back(liveLine(k));
        notes.push_back("Пруд, машина и 50 ящиков, полное качество:");
        notes.push_back("физика " + num(pond_.step / n, 1) + " мс: вода " + num(p[3] / n, 2) + ", тела " + num(p[0] / n, 2) + ", мягкое " + num(p[7] / n, 2)
                        + ", воздух " + num(p[6] / n, 2) + ", разрушение " + num(p[1] / n, 2) + "; снимок " + num(pond_.copy / n, 2) + "; циклов на потоки " + num(pond_.loops / n, 0) + ", мелких " + num(pond_.alone / n, 0) + ", побудок " + num(pond_.wakes / n, 1));
        {
            const Frame& w = pond_.worst_;
            notes.push_back("худший шаг " + num(w.stepMs, 1) + " мс: вода " + num(w.ms[3], 1) + ", тела " + num(w.ms[0], 1) + ", мягкое " + num(w.ms[7], 1) + ", воздух " + num(w.ms[6], 1) + ", разрушение " + num(w.ms[1], 1) + ", сетка пруда " + num(w.gridMs, 1)
                            + "; работал " + num(w.cpuMs, 1) + " из " + num(w.stepMs + w.copyMs, 1) + ", ждал другие потоки " + num(w.waitMs, 1));
            {   // what that step is made of and whether the pictures stood still at the same moment: then it was not the water
                std::string fine;
                std::array<int, kWaterParts> order{};
                for (size_t k = 0; k < order.size(); ++k) order[k] = int(k);
                std::sort(order.begin(), order.end(), [&](int x, int y) { return w.waterPart[size_t(x)] > w.waterPart[size_t(y)]; });
                for (size_t k = 0; k < 4; ++k) fine += (k ? ", " : "") + std::string(waterPart(order[k])) + " " + num(w.waterPart[size_t(order[k])], 1);
                notes.push_back("  вода по частям: " + fine + "; система " + num(w.kernelMs, 1) + ", новых страниц " + num(double(w.faults), 0) + "; шаг " + std::to_string(w.step - pond_.from) + ", ящики на " + std::to_string(pond_.crateStep - pond_.from)
                                + ", капель " + std::to_string(w.zoneGrains) + "; худший кадр " + num(pond_.worst * 1000, 1) + " кончился на " + num((pond_.worstEnd - w.end) * 1000, 0) + " мс позже");
            }
            std::string kinds;   // ms alone / shared, * what is in use
            int shown = 0;
            for (const d3::Jobs::Loop& k : sim_.loops()) {
                if (!*k.what || shown == 8) continue;
                kinds += (shown++ ? "; " : "") + std::string(k.what) + " " + num(k.aloneMs, 2) + (k.share ? "/" : "*/") + num(k.sharedMs, 2) + (k.share ? "*" : "");
            }
            notes.push_back("циклы, мс одному/с потоками, * выбрано: " + kinds);
        }
        const double low = frameTimes_.empty() ? 0 : frameTimes_[size_t(double(frameTimes_.size() - 1) * 0.99)];
        notes.push_back("кадры: " + num(f / std::max(0.001, pond_.time), 0) + " в секунду" + (win_.hz > 0 ? say(" из %d Гц", int(std::lround(win_.hz))) : "") + ", худший " + num(pond_.worst * 1000, 1) + " мс, 99% до " + num(low * 1000, 1)
                        + " мс; процессор на кадр " + num(pond_.own / f, 1) + " мс (с ожиданием " + num(pond_.cpu / f, 1) + ")");
        if (pond_.gpuFrames) notes.push_back("видеокарта " + num(pond_.gpu.all / g, 1) + " мс, худшее " + num(pond_.gpuWorst.all, 1) + ": сцена " + num(pond_.gpu.solid / g, 1) + ", пруд " + num(pond_.gpu.clear / g, 1) + ", брызги, дым, стекло " + num(pond_.gpu.spray / g, 2) + ", огонь " + num(pond_.gpu.fire / g, 2) + ", тени " + num(pond_.gpu.shadow / g, 1)
                        + ", волны " + num(pond_.gpu.water / g, 1) + ", вывод " + num(pond_.gpu.last / g, 1));
        else notes.push_back("видеокарта своё время не сообщает");
        for (const auto& size : b.volume) {
            const VolumeRow &r = size[0], &many = size[2];
            if (!r.cells[0]) { notes.push_back("объёмной воды в тесте не было"); continue; }
            const auto pair = [&](const VolumeRow& k) { return num(k.mean, 1) + "/" + num(k.heavy, 1); };
            const bool same = size[1].print == r.print && many.print == r.print && r.missing + size[1].missing + many.missing == 0;
            notes.push_back(say("объёмная вода %d×%d×%d, в среднем/тяжёлый шаг, мс: 1 поток ", r.cells[0], r.cells[1], r.cells[2]) + pair(r) + ", 2 " + pair(size[1]) + say(", %d ", sim_.threads()) + pair(many) + "; сетка для показа " + num(many.surface, 1)
                            + "; одному: порядок " + num(r.phase[0], 1) + ", на сетку " + num(r.phase[1], 1) + ", тела " + num(r.phase[2], 1) + ", давление " + num(r.phase[3], 1) + ", на частицы " + num(r.phase[4], 1) + say("; частиц %d тыс., %08x ", r.particles / 1000, r.print) + (same ? "верно" : "НЕ СОШЛОСЬ"));
        }
        const char* heat[] = {"нет", "слабый", "заметный", "сильный", "критический", "аварийный", "отключение"};
        auto warm = [&](int k) { return std::string(k < 0 || k > 6 ? "неизвестен" : heat[k]); };
        notes.push_back(say("картинка %d×%d, окно %d×%d, вода вид %d из 3", picW_, picH_, win_.w, win_.h, waterLook + 1));
        notes.push_back("нагрев: до теста " + warm(pond_.thermalBefore) + ", после " + warm(win_.thermal) + (win_.headroom >= 0 ? ", доля до замедления " + num(win_.headroom, 2) : ""));
        if (b.rows[1].ghz[0] > 0) notes.push_back("такт быстрейшего ядра, ГГц: до теста " + num(b.ghzBefore, 1) + ", 1 поток " + num(b.rows[1].ghz[kOne], 1) + ", 2 " + num(b.rows[1].ghz[kTwo], 1) + ", все " + num(b.rows[1].ghz[kMany], 1) + ", тепло " + num(b.rows[1].ghz[kWarm], 1) + ", пруд " + num(pond_.ghz, 1));
        else notes.push_back("такт ядер прочитать нельзя");
        notes.push_back(win_.device + (win_.device.empty() ? "" : "; ") + gl_->card() + "; ядра " + findCores().text + (win_.power.empty() ? "" : "; " + win_.power));
        notes.push_back("подсказки системе: физика " + sim_.hinted() + "; рисование " + hint_.state());
    }
    // the size of the letters follows from the room there is
    const float width = r - l;
    float size = 13;
    std::vector<std::string> lines;
    for (; size > 6; size -= 0.5f) {
        lines.clear();
        const int px = std::max(6, int(std::lround(size * u)));
        for (const std::string& s : notes) {   // break at spaces
            std::string line;
            size_t at = 0;
            while (at < s.size()) {
                size_t e = s.find(' ', at);
                if (e == std::string::npos) e = s.size();
                const std::string word = s.substr(at, e - at), longer = line.empty() ? word : line + " " + word;
                if (!line.empty() && font_.width(longer, px) / u > width) { lines.push_back(line); line = word; } else line = longer;
                at = e + 1;
            }
            lines.push_back(line);
        }
        const float need = 1.7f * size + 7 * size * 1.55f + float(lines.size()) * size * 1.35f + size;
        if (need <= bottom - top - 40 && font_.width("Куча, 1000 тел", px) / u + 7 * 3.5f * size + 7.2f * size <= width) break;
    }
    float y = top + size * 1.3f;
    text(l, y, test_ == 4 ? "Тест скорости, мс на шаг физики" : "Тест скорости", size * 1.25f, kInk);
    close_ = {r - 92, top, 92, 34};
    if (test_ == 4) { box(close_, 10, kPanel, true); text(close_.x + 46, close_.y + 22, "Закрыть", 13, kInk, 0.5f); }
    y += std::max(size * 1.9f, test_ == 4 ? 34.0f : 0.0f);
    const float name = font_.width("Куча, 1000 тел", std::max(6, int(std::lround(size * u)))) / u + size, hash = 6.2f * size, cell = std::min(6.0f * size, (width - name - hash) / 7);
    text(l, y, "Потоков:", size * 0.9f, kDim);
    const std::string many = say("%d", sim_.threads()), heads[] = {"1", "2", many, "худшее", many + " рядом", many + " тепло", "побудок"};
    for (int k = 0; k < 7; ++k) text(l + name + cell * float(k + 1), y, heads[k], size * 0.9f, kDim, 1);
    text(l + name + 7 * cell + hash, y, "отпечаток", size * 0.9f, kDim, 1);
    for (int i = 0; i < kScenes; ++i) {
        y += size * 1.55f;
        const bool done = i < b.done, now = test_ == 1 && i == b.scene;
        text(l, y, kSceneNames[i], size, done || now ? kInk : kDim);
        if (now && !done) text(l + name + cell, y, "считаю…", size, kHot, 1);
        if (!done) continue;
        const BenchRow& q = b.rows[i];
        const double v[] = {q.ms[kOne], q.ms[kTwo], q.ms[kMany], q.worst[kMany], q.ms[kNear], q.ms[kWarm], double(q.wakes)};
        for (int k = 0; k < 7; ++k) text(l + name + cell * float(k + 1), y, num(v[k], k < 6 ? 2 : 1), size, k < 3 ? kInk : kDim, 1);
        const bool right = q.print[0] == kExpected[i], ok = right && q.same();
        text(l + name + 7 * cell + hash, y, ok ? say("%08x", q.print[0]) : right ? "потоки ≠" : "не тот", size * 0.95f, ok ? kGood : kBad, 1);
    }
    y += size * 0.5f;
    for (const std::string& s : lines) { y += size * 1.35f; text(l, y, s, size, kInk); }
    static bool told = false;
    if (test_ != 4) told = false;
    else if (!told) { told = true; for (const std::string& s : notes) logLine("test: " + s); }
}

}  // namespace app
