// The physics of the demo on its own thread, with a fixed step. The thread that draws takes the last two steps
// and shows a moment between them, so the picture is smooth at any frame rate.
#pragma once
#include <array>
#include <condition_variable>
#include <cstdint>
#include <memory>
#include <mutex>
#include <string>
#include <thread>
#include <vector>

namespace app {

double seconds();  // a clock that never jumps

struct Item {          // one shape to draw, see demo_items() in ../phone/demo.cpp
    int kind, shape;   // 0 box, 1 ball, 2 capsule, 3 hull, 4 wheel, 5 car body, 6 cabin
    float v[12];       // place, turn, size, look, seed: what the shader takes
    uint32_t birth;    // differs when a hull with the same number is another one
};
struct Drop { float p[3], v[3], r; };                    // m, m/s, m
struct Spark { float p[3], v[3], kind; };                // demo_sparks()
struct Skid { float p[3], much; };
struct HullMesh { int shape; std::vector<float> v; };    // 7 floats a corner

// A car as a whole, for those that are drawn as models. The shapes of the same car are among the items, too: kinds 4..6,
// `shape` = its place in Frame::cars.
struct CarPose {
    int preset = 0, colour = 0, wheels = 0;
    float body[7], wheel[8][7];   // place, turn
    float steer[8];               // rad, left is positive
    bool right[8];                // side of the car
    float lift = 0;               // m, how much higher the body sits than that of the arcade car
    float brake = 0, back = 0;    // lamps, 0..1
};
// A surface that is made anew in every step, such as a volume of liquid: room for it, nothing fills it yet. Written on the
// thread of the physics (its workers may share the work), read by the renderer; keeps its memory from step to step.
struct Skin {
    enum Look { Water } look = Water;
    std::vector<float> v;         // 6 floats a corner: place, normal
    std::vector<uint32_t> index;  // triangles, counter-clockwise from outside
};

// Everything the picture needs of one step.
struct Frame {
    uint64_t step = 0;
    int era = 0;              // changes when the scene is made anew
    int pondEra = 0;          // changes when the pond is made anew: fetch bed() again
    double due = 0;           // s, the moment this step stands for
    double time = 0;          // s of physics since the start
    float each = 1 / 60.0f;   // s of real time between steps
    std::array<float, 32> info{};
    std::vector<Item> items;
    std::vector<CarPose> cars;      // the player's first
    std::vector<Skin> skins;
    std::vector<float> cloth;       // 7 floats a corner
    std::vector<float> fire;        // demo_fire()
    std::vector<Drop> drops;
    bool water = false;             // the two below are filled
    int waterN = 0;                 // cells along a side
    std::vector<float> flow;        // 4 a cell
    std::vector<uint8_t> look;      // 4 a cell
    std::vector<float> fields;      // instead of flow, for cards that cannot draw into fractions: demo_fields()
    float weight = 0;               // of the first pattern in `fields`
    std::array<float, 8> ms{};      // of this step, per d3::phys::dim3::Part
    float stepMs = 0, copyMs = 0;
};

struct Events {            // since the last look
    std::vector<Spark> sparks;
    std::vector<Skid> skids;
    std::vector<HullMesh> hulls;
    void clear() { sparks.clear(); skids.clear(); hulls.clear(); }
};

struct Input { float gas = 0, brake = 0, steer = 0, hand = 0, nitro = 0; };

struct Command {
    enum Kind { World, Car, Upright, Reset, Ball, Blast, Crates, Slow, Pond, Place, Quality } kind;
    float a[6] = {};
};

struct BenchRow {
    double oneMs = 0, oneWorst = 0, manyMs = 0, manyWorst = 0;
    uint32_t one = 0, many = 0;   // fingerprints on one thread and on all
};
// What Command::World makes: the yard as it is, or the yard with more in it, to look for the limit of a device.
constexpr int kWorlds = 6;     // yard, 300, 1000 and 3000 bodies, a large wall, 20 cars
constexpr int kScenes = 6;
extern const uint32_t kExpected[kScenes];   // the fingerprints of the web version

class Sim {
public:
    explicit Sim(int threads = 0);   // 0: chosen from the processor
    ~Sim();
    void start();                    // the thread; without it step() runs it by hand
    void step(int n = 1);            // by hand, for pictures and tests
    void pause(bool on);
    void send(const Command& c);
    void input(const Input& in);
    void wantWater(bool on);
    void wantFields(bool on);        // the processor prepares the water, on the coarse grid
    void bed(std::vector<float>& out, int& n, int& pondEra);   // ground under the pond, n * n
    std::vector<float> land() const; // kSide * kSide corners of 8 floats, demo_terrain(); does not touch the running scene
    void forgetHulls();              // the card lost them: send all again
    int threads() const { return threads_; }
    uint64_t hash();                 // by hand only

    struct View { const Frame* before = nullptr; const Frame* now = nullptr; };
    View look(Events& out);          // both stay valid until the next call

    void bench();                    // starts the speed test
    struct BenchState { bool running = false; int scene = 0, done = 0; BenchRow rows[kScenes]; };
    BenchState benchState();

private:
    void loop();
    void begin();                    // on the thread that steps
    void doStep(double due);
    void obey();
    void runBench();
    void attach();
    void grain(bool fields);
    int take();
    struct Impl;
    std::unique_ptr<Impl> p_;
    int threads_;
};

// How many threads for the physics, and which processors they may use (bit mask, 0: any).
struct Cores { int all = 1, big = 1, threads = 1; uint64_t mask = 0; std::string text; };
Cores findCores();
void raisePriority(int nice);   // of the calling thread, where allowed

}  // namespace app
