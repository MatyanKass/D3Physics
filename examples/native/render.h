// What draws. The rest of the program knows only this, so another graphics interface can take its place.
#pragma once
#include <memory>
#include <string>
#include <vector>

#include "sim.h"
#include "vec.h"

namespace app {

struct Dot { float p[3], size, c[4]; };   // smoke, dust, drops: see dot.frag.glsl; c[3] > 1: a drop

struct Scene {
    const Frame* before = nullptr;        // may be null
    const Frame* now = nullptr;
    float mix = 1;                        // 0: before, 1: now
    V3 eye, at;
    const std::vector<HullMesh>* hulls = nullptr;   // new since the last picture
    const std::vector<Dot>* dots = nullptr;         // far ones first
    float fire[4] = {0, -99, 0, 0};       // place and strength of its light
    int waterLook = 2;                    // 0 cheap .. 2 full
    int width = 0, height = 0;            // of the picture before it is stretched to the window
};

// The buttons and texts: triangles in window pixels, y down.
struct HudVertex { float x, y, u, v, halfX, halfY, radius, border, c[4]; };   // radius < 0: a letter, u and v in the atlas
struct Hud {
    std::vector<HudVertex> v;
    const std::vector<uint8_t>* atlas = nullptr;    // kAtlas * kAtlas, one byte a dot
    int atlasVersion = 0;
};
constexpr int kAtlas = 1024;

struct GpuTimes { bool known = false; float water = 0, shadow = 0, solid = 0, clear = 0, last = 0, all = 0; };   // ms

class Renderer {
public:
    virtual ~Renderer() = default;
    virtual bool make(Sim& sim, int shadowSize) = 0;   // with a context; false: error() says why
    virtual void drop(bool contextGone) = 0;           // frees everything, or forgets it if the context is gone
    virtual void draw(const Scene& s, const Hud& hud, int windowW, int windowH) = 0;
    virtual GpuTimes times() const = 0;
    virtual bool countsTime() const = 0;
    virtual float waited() const = 0;                  // ms, for the card, in the last draw()
    virtual std::string card() const = 0;
    const std::string& error() const { return error_; }
protected:
    std::string error_;
};
std::unique_ptr<Renderer> makeGlRenderer();

}  // namespace app
