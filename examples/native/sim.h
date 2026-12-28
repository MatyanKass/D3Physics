// The physics of the demo on its own thread, with a fixed step. The thread that draws takes the last two steps
// and shows a moment between them, so the picture is smooth at any frame rate.
#pragma once
#include <array>
#include <atomic>
#include <condition_variable>
#include <cstdint>
#include <memory>
#include <mutex>
#include <string>
#include <thread>
#include <vector>

#include "d3/core/jobs.h"
#include "../phone/fire_event.h"
#include "../phone/sound_event.h"
#include "pace.h"

namespace models { struct Library; }
namespace app {

double seconds();  // a clock that never jumps

struct Item {          // one shape to draw, see demo_items() in ../phone/demo.cpp
    int kind, shape;   // 0 box, 1 ball, 2 capsule, 3 hull, 4 wheel, 5 car body, 6 cabin
    float v[12];       // place, turn, size, look, seed: what the shader takes
    uint32_t birth;    // differs when a hull with the same number is another one
    int model = -1;    // drawn as this model of the library where there is one,
    float scale = 1;   // so much larger
    // Where to find a shape of kinds 0..3 in a list: its number counts the reuse of a place in the bits above the low 20,
    // so the number itself runs into millions.
    int place() const { return shape & 0xfffff; }
};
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
    float kmh = 0, rpm = 0;       // for the dials
};
// A thing that never moves: trees, fences, lamps. Its frame stands on the ground.
struct Decor { int model; float place[3], yaw, scale; };
// A surface that is made anew in every step: a volume of liquid. Written on the thread of the physics (its workers share
// the work), read by the renderer; keeps its memory from step to step.
struct Skin {
    enum Look { Water } look = Water;
    std::vector<float> v;         // 10 floats a corner: place, normal, m/s, m of water behind it
    float hole[4] = {0, 0, 0, 0}; // x0, z0, x1, z1: there it takes the place of the pond's own surface
    std::vector<uint32_t> index;  // triangles, counter-clockwise from outside
};

// Everything the picture needs of one step.
constexpr int kWaterParts = 13;     // WaterStats::kParts
const char* waterPart(int part);    // its name
struct Frame {
    uint64_t step = 0;
    int era = 0;              // changes when the scene is made anew
    int pondEra = 0;          // changes when the pond is made anew: fetch bed() again
    double due = 0;           // s, the moment this step stands for
    double time = 0;          // s of physics since the start
    d3fire::FrameData fx;     // fire and explosions
    d3sound::Scene sound{};   // what goes on, for the ear
    float each = 1 / 60.0f;   // s of real time between steps
    std::array<float, 32> info{};
    std::vector<Item> items;
    std::vector<CarPose> cars;      // the player's first
    std::vector<Skin> skins;
    Skin tub;                       // the liquid in the bed of the car, from the middle of the hollow in its axes; no triangles: none
    int tubAt = -1;                 // its hollow, a number in `vessels`
    std::vector<float> cloth;       // 7 floats a corner
    std::vector<float> drops;       // demo_drops(): 24 floats each, water in the air
    std::vector<float> vessels;     // demo_vessels(): 20 floats each, hollows with water of their own
    std::vector<float> cells;       // demo_vessel_cells(): 1024 floats each, the water of the open ones
    std::vector<uint8_t> wet;       // demo_wet(), empty: the ground is dry
    std::array<float, 3> wetAt{};
    std::vector<uint8_t> carWet;    // demo_car_wet(), empty: the car is dry
    std::array<float, 16> carWetAt{};   // demo_car_wet_info()
    bool water = false;             // the two below are filled
    int waterN = 0;                 // cells along a side
    std::vector<float> flow;        // 4 a cell
    std::vector<uint8_t> look;      // 4 a cell
    std::vector<float> fields;      // instead of flow, for cards that cannot draw into fractions: demo_fields()
    float weight = 0;               // of the first pattern in `fields`
    std::array<float, 8> ms{};      // of this step, per d3::phys::dim3::Part
    int volume = 0;                 // size of the box of liquid there may be now, see Command::Volume
    float zoneMs = 0, surfaceMs = 0; // the volume of liquid, 0: there is none now; its mesh
    float waitMs = 0;                // of the step: waiting for the last pieces of other threads
    std::array<float, 3> waterMs{};  // of the water: bodies, flow, spray
    std::array<float, kWaterParts> waterPart{};   // the same finer, see waterPart
    float kernelMs = 0;             // of cpuMs: inside the system (fresh memory, calls)
    int faults = 0;                 // pages of memory the whole program touched for the first time meanwhile
    double end = 0;                 // seconds() at the end of the step
    float stepMs = 0, copyMs = 0;   // the picture's data are the second
    float gridMs = 0;               // of stepMs: the pond got another grid
    float cpuMs = 0;                // that this thread really ran in both; less: it waited or was put aside
    int loops = 0, alone = 0, wakes = 0;   // of the workers, see Jobs::Stats
    int zoneCells[3] = {}, zoneGrains = 0, zoneNew = 0;   // box of liquid: its cells, particles, how many boxes there have been
};

struct Events {            // since the last look
    std::vector<Spark> sparks;
    std::vector<Skid> skids;
    std::vector<HullMesh> hulls;
    std::vector<d3sound::Event> sounds;
    void clear() { sparks.clear(); skids.clear(); hulls.clear(); sounds.clear(); }
};

struct Input { float gas = 0, brake = 0, steer = 0, hand = 0, nitro = 0; };

struct Command {
    enum Kind { World, Car, Upright, Reset, Ball, Blast, Crates, Slow, Pond, Place, Quality, Volume, Fire, Kind_, Weather, Fill, Prop } kind;   // Volume: real liquid around the car, 0 off, 1 a box of 5 m, 2 one of 7.5 m; Fire: parcels of hot gas; Kind_: of the charge; Weather: demo_weather(); Fill: so many m^3 into every open vessel, for pictures; Prop: demo_prop(), too
    float a[6] = {};
};

// The ways the speed test runs every scene.
enum Way { kOne, kTwo, kMany, kNear, kWarm, kWays };   // threads: 1, 2, all; all on one group of cores; all, with the rest of the processor kept busy
struct BenchRow {
    double ms[kWays] = {}, worst[kWays] = {};
    uint32_t print[kWays] = {};   // fingerprints
    float ghz[kWays] = {};        // the fastest core just after, 0: unknown
    int loops = 0, alone = 0; float wakes = 0;   // a step, all threads
    bool same() const { for (uint32_t p : print) if (p != print[0]) return false; return true; }
};
// What Command::World makes: the yard as it is, or the yard with more in it, to look for the limit of a device.
constexpr int kWorlds = 6;     // yard, 300, 1000 and 3000 bodies, a large wall, 20 cars
constexpr int kScenes = 6;
constexpr int kVolumes = 2;    // 40 x 20 x 40 and 60 x 24 x 60 cells of liquid
struct VolumeRow {             // ms a step of 1/60 s
    float mean = 0, heavy = 0, surface = 0;   // height field included; of the dearer half of the steps; the mesh for drawing
    float phase[5] = {};       // of the last step of the liquid (it lasts two calls): order, to the grid, bodies, pressure, to the particles
    int cells[3] = {}, particles = 0, missing = 0;   // steps in which there was no volume
    uint32_t print = 0;
};
VolumeRow volumeRun(bool large, d3::Jobs* jobs, int steps);
extern const uint32_t kExpected[kScenes];   // the fingerprints of the web version

class Sim {
public:
    explicit Sim(int threads = 0);   // 0: chosen from the processor
    ~Sim();
    // Before the first step: collision shapes that fit the drawn models, the pickup, and scenery. Null: the scene of the
    // web version, to the bit.
    void useModels(const models::Library* l);
    const std::vector<Decor>& decor() const { return decor_; }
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
    std::string hinted();            // what the system said to the hints about the work
    std::vector<d3::Jobs::Loop> loops(); // what the threads learnt about each kind of loop, renewed every second
    uint64_t hash();                 // by hand only

    struct View { const Frame* before = nullptr; const Frame* now = nullptr; };
    Beat beat();                     // of the newest step
    View look(Events& out, double at = 1e300);   // the steps on both sides of the moment `at` (Playhead); both stay valid until the next call

    void bench();                    // starts the speed test
    struct BenchState { bool running = false; int scene = 0, done = 0; float ghzBefore = 0; BenchRow rows[kScenes]; VolumeRow volume[kVolumes][3]; };   // volume: on 1, 2 and all threads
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
    void quality();
    void volume(bool anew);
    struct Impl;
    std::unique_ptr<Impl> p_;
    int threads_;
    const models::Library* library_ = nullptr;
    std::vector<Decor> decor_;
};

// How many threads for the physics, and which processors they may use (bit mask, 0: any).
struct Cores {
    int all = 1, big = 1, threads = 1;
    uint64_t mask = 0;
    uint64_t near = 0;                // the largest group of big ones that share a clock (and mostly a cache); 0: no groups known
    std::string text;
};
Cores findCores();
void raisePriority(int nice);   // of the calling thread, where allowed
int threadId();
void keepOn(const std::vector<int>& threads, uint64_t mask);   // 0: anywhere
float fastestNow();             // GHz of the fastest core at this moment, 0: not readable
double threadCpu(double* kernel = nullptr);   // s of processor time of the calling thread; the part of it inside the system
uint64_t pageFaults();          // of the whole program so far

// Android 13 and newer: tells the system how long the work of these threads takes and how long it should take; it
// chooses clocks and cores by that instead of guessing from the load. Elsewhere nothing. One session for each group of
// threads with a duration of its own.
class WorkHint {
public:
    ~WorkHint();
    void make(const std::vector<int>& threads, double target);   // s
    void report(double took);
    void more(const char* why);      // much more work than usual is about to come (Android 16)
    std::string state() const;       // for the speed test
private:
    void* session_ = nullptr;
    std::atomic<int> sent_{0}, failed_{0}, error_{0}, notes_{0}, efficient_{-1}, asked_{0};
};

}  // namespace app
