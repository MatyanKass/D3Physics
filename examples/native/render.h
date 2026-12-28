// What draws. The rest of the program knows only this, so another graphics interface can take its place.
#pragma once
#include <memory>
#include <string>
#include <vector>

#include "sim.h"
#include "vec.h"

namespace models { struct Library; }
namespace app {

struct Dot { float p[3], size, c[4]; };   // smoke, dust, flames: see dot.frag.glsl

struct MeshItem {                         // one part of a model, see models/models.h
    int model = 0, part = 0;
    float place[3], turn[4];
    bool mirror = false;                  // left to right
    float scale = 1;
    float size = 1;                       // m, of the whole thing: chooses the level of detail
    float tint[4] = {1, 1, 1, 0};         // linear light, share
    float lamps[4] = {0, 0, 0, 0};        // head, brake, reverse, amber: 0..1
};

struct Scene {
    const Frame* before = nullptr;        // may be null
    const Frame* now = nullptr;
    float mix = 1;                        // 0: before, 1: now
    V3 eye, at;
    V3 glide{};                           // m/s, of the eye: what flies along with it is not blurred
    const std::vector<HullMesh>* hulls = nullptr;   // new since the last picture
    const std::vector<Dot>* dots = nullptr;         // far ones first
    const std::vector<MeshItem>* meshes = nullptr;
    const std::vector<uint8_t>* dressed = nullptr;  // by Frame::cars: drawn as a model, not from its shapes
    const d3fire::FrameData* fx = nullptr;   // fires and blasts, see phone/fire_event.h
    bool haze = true;                     // hot air bends light; off for comparisons
    int liveLook = 3;                     // cells of live fire: 0 films .. 3 the finest; below the full look no finer than fireLook
    int fireLook = 2;                     // 0 weak .. 2 full, 3 for stills
    bool flowOnly = false;                // only live fire goes on by a step, nothing is drawn: before a still
    double time = 0;                      // s, for what trembles and flickers
    bool modelItems = false;              // the items and scenery that have a model are among the meshes
    int coarser = 0;                      // steps of detail less for weak devices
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

struct GpuTimes { bool known = false; float water = 0, shadow = 0, solid = 0, clear = 0, spray = 0, fire = 0, last = 0, flow = 0, all = 0; };   // ms

class Renderer {
public:
    virtual ~Renderer() = default;
    virtual void useModels(const models::Library* l, bool atOnce) = 0; // before make(); stays the caller's
    virtual bool make(Sim& sim, int shadowSize) = 0;   // with a context; false: error() says why
    virtual void drop(bool contextGone) = 0;           // frees everything, or forgets it if the context is gone
    virtual void draw(const Scene& s, const Hud& hud, int windowW, int windowH) = 0;
    virtual GpuTimes times() const = 0;
    virtual bool countsTime() const = 0;
    virtual float waited() const = 0;                  // ms, for the card, in the last draw()
    virtual std::string card() const = 0;
    virtual int triangles() const = 0;                 // of the models in the last picture, without shadows
    virtual float loaded() const = 0;                  // 0..1, textures on the card
    virtual float fireSeen() const = 0;                // share of the last picture that fire and smoke covered
    const std::string& error() const { return error_; }
protected:
    std::string error_;
};
std::unique_ptr<Renderer> makeGlRenderer();

}  // namespace app
