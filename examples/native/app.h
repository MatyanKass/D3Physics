// The program without its window: camera, hands, texts, effects, speed test. The platform files feed it.
#pragma once
#include <memory>
#include <string>
#include <vector>

#include "dress.h"
#include "font.h"
#include "pace.h"
#include "render.h"
#include "sim.h"
#include "sound.h"

namespace app {

void logLine(const std::string& s);   // each platform has its own

struct View2D {
    int w = 0, h = 0;
    float density = 1;                   // pixels per unit of the layout (Android: dp)
    float inset[4] = {0, 0, 0, 0};       // px, what a cut-out takes: left, top, right, bottom
    float hz = 0;                        // of the display; 0: unknown
    int thermal = -1;                    // Android's PowerManager.THERMAL_STATUS_*, -1: unknown
    float headroom = -1;                 // 1: about to be slowed down; < 0: unknown
    std::string device;
    std::string power;                    // what the phone is told about saving power, for the speed test
    bool touch = true;                   // show the pads
};

enum class Key { Up, Down, Left, Right, Hand, Nitro, Car, Ball, Blast, Crates, Slow, Cam, Upright, Reset, Sound, Test, Worlds, Volume, Charge, Weather, Back };

class App {
public:
    App(int threads, bool byHand, int shadowSize, bool simple = false);   // simple: the plain shapes and the scene of the web version
    ~App();
    bool makeGl();                         // with a current context
    void dropGl(bool contextGone);
    bool drawing() const { return ready_; }
    void frame(const View2D& win, double now);
    void pause(bool on);
    void finger(int id, bool down, float x, float y);   // pressed or lifted
    void move(int id, float x, float y);
    void sound(bool on);
    void letGo();                          // all fingers and keys
    void pad(const Input& in) { pad_ = in; }   // a gamepad, every frame
    void key(Key k, bool down);
    bool testing() const { return test_ != 0; }
    void startTest();
    bool testDone() const { return test_ == 4; }

    // for pictures
    void advance(int steps);
    void showAll() { statLong_ = true; }
    void ride(V3 eye, V3 at) { ride_ = true; rideEye_ = eye; rideAt_ = at; }   // a camera on the car, in its axes
    void fix(V3 eye, V3 at) { fixed_ = true; eye_ = eye; at_ = at; }
    Sim& sim() { return sim_; }
    int waterLook = 2;
    LiveGuard liveGuard_; int testLive_ = 4, testLook_ = 0, testShots_ = 0; double testSince_ = 0; std::string liveLine(int size) const;
    int fireLook = -1;                     // 0 weak .. 2 full, 3 for stills; -1: by the kind of device
    float forceScale = 0;                  // of the picture against the window; 0: chosen by speed
    bool haze = true;                      // hot air bends light
    bool showHud = true;
    const bool plain;
    bool flowOnly = false;   // see Scene
    bool atOnce = false;                   // makeGl() waits for all textures: for pictures
    std::string error;

private:
    struct Puff { V3 p, v; float size, life, age; float rgb[3]; float a; };
    struct Rect { float x, y, w, h; bool has(float px, float py, float grow = 0) const { return px >= x - grow && px < x + w + grow && py >= y - grow && py < y + h + grow; } };
    int charge_ = 0, sky_ = 0;   // which charge, which weather
    struct Button { const char* text; Key key; Rect at; bool on; };
    enum Role { Nothing, Camera, Used, Stick, Gas, Brake, Hand, Nitro, Press };
    struct Finger { int id; Role role; float x, y; int button; };

    void layout();
    void press(Key k);
    void control();
    void follow(const Sim::View& v, float mix, float dt);
    void effects(const Events& e);
    void listen(const Frame& f);
    void flames(const Frame* f);
    void puff(V3 p, V3 v, float size, float life, const float* rgb, float a);
    void smoke(float dt);
    void dots();
    void ease(float dt);
    void test(const Sim::View& v, float dt);
    void buildHud(const Sim::View& v);
    void testTable();
    float random() { seed_ = seed_ * 1664525u + 1013904223u; return float(seed_ >> 8) / 16777216.0f; }
    float spread(float s) { return (random() * 2 - 1) * s; }
    // drawing the layer on top; sizes in units of the layout
    void box(Rect r, float radius, const float* c, bool line);
    float text(float x, float y, const std::string& s, float size, const float* c, float align = 0, bool shadow = false);   // y: base line

    Sim sim_;
    bool byHand_;
    int shadowSize_;
    std::unique_ptr<Renderer> gl_;
    Wardrobe wardrobe_;
    bool ready_ = false, paused_ = false;
    Font font_{kAtlas};
    Hud hud_;
    View2D win_;
    std::vector<HullMesh> early_;
    Events events_;

    // camera
    bool ride_ = false; V3 rideEye_, rideAt_;
    bool fixed_ = false, snap_ = true;
    V3 eye_{0, 5, -62}, at_{0, 1, -52}, glide_{};
    Input pad_;                           // a gamepad
    WorkHint hint_;                       // of the thread that draws
    bool volume_ = false;                 // real liquid around the car
    float zone_ = 0;                      // ms, of it
    float volumeSize() const { return !volume_ ? 0.0f : win_.touch ? 1.0f : 2.0f; }
    float yaw_ = 0, orbit_ = 0, lift_ = 0, held_ = 0;
    int mode_ = 0;

    // hands
    std::vector<Button> buttons_;
    std::vector<Finger> fingers_;
    Rect stick_{}, pedal_[4]{}, close_{};
    Rect statRect_{}, menu_[8]{};
    bool menuOpen_ = false, statLong_ = false;
    int world_ = 0;
    float statY_ = 0, speedY_ = 0;
    bool keys_[8] = {};
    int preset_ = 0;
    bool slow_ = false, soundOn_ = false;

    // effects
    std::vector<Puff> puffs_;
    std::vector<Dot> dots_;
    std::vector<std::pair<float, int>> far_;
    Synth synth_;
    std::unique_ptr<Speaker> speaker_;   // after what it plays
    const d3fire::FrameData* fx_ = nullptr;   // fires and blasts of the frame that is drawn
    d3fire::FeelState feel_;
    int fireTop_ = 2, firePuffs_ = 0;
    uint32_t seed_ = 12345;
    uint64_t seenStep_ = 0;
    int seenEra_ = 0;

    // time
    double last_ = 0, clock_ = 0, clockWas_ = 0, evenFrom_ = 0;
    Playhead playhead_;
    float evenMin_ = 9, evenMax_ = 0, evenLow_ = 1, evenHigh_ = 1;
    float fps_ = 60, phys_ = 0, cpuMs_ = 0, cpuOwn_ = 0, part_[8] = {};
    double shownAt_ = 0;
    std::vector<std::string> stat_;
    std::string speed_ = "0", gear_ = "км/ч";
    float rpm_ = 0;
    int level_ = -1, picW_ = 0, picH_ = 0;
    float paceSlow_ = 0, paceEasy_ = 0, paceWait_ = 8, paceBack_ = 1e9f;

    // speed test
    int test_ = 0;           // 1 scenes, 2 the pond is being made, 3 the pond, 4 the table
    double testFrom_ = 0;
    struct { Frame worst_; double loops = 0, alone = 0, wakes = 0, own = 0; float ghz = 0; int frames = 0, steps = 0, gpuFrames = 0; double time = 0, worst = 0, cpu = 0; uint64_t from = 0, crateStep = 0; double worstEnd = 0; double part[8] = {}, step = 0, stepWorst = 0, copy = 0; GpuTimes gpu, gpuWorst; struct { double fire = 0, flow = 0, all = 0, worst = 0, frame = 0; int n = 0, frames = 0; } live[4]; uint64_t seen = 0; int thermalBefore = -1; bool crates = false; } pond_;
    std::vector<double> frameTimes_;
};

}  // namespace app
