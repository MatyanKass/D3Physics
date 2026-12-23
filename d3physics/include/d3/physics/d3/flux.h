// D3 Physics 3D: Flux - one transport of energy for light, radiant heat, sound and ionising
// radiation, without ray tracing and without a graphics card.
//
// How it works, in short.
//   1. Voxel levels. Nested boxes of 32..128 cells around the viewer, each coarser than the one
//      inside it. Surfaces do not fill cells, they live on the faces between cells: a face is
//      closed if the line between the two cell centres meets a shape. A closed surface therefore
//      separates the cells on its two sides however thin it is, and nothing leaks through it. A mesh or
//      height field stops light from both of its sides, whichever way its triangles are wound.
//   2. Shadow tables. Light that comes straight from the sun or a lamp is not taken from the
//      voxels: every shape is drawn into a small table of depths seen from the light, in closed
//      form. Edges are as sharp as a table cell, 1/r^2 and the cosine law are exact, coloured
//      glass tints by its true thickness. Moving bodies are redrawn every step in the sun table next
//      to the viewer, every second to fourth step in the far ones; lamps take turns, face by face.
//   3. Lattice sweeps. Light from surfaces and the sky moves through the voxels layer by layer.
//      A layer is shifted by whole cells only, so nothing is smeared (no "false scattering") and
//      energy is neither made nor lost on the way. Empty space costs nothing: only faces with a
//      surface and the cells next to them are touched. The directions change from cycle to cycle
//      and the results are averaged, which removes the "ray effect". When nothing changes, the
//      sweeps fall asleep.
//   The same sweeps carry the reverberation of sound (seven octave bands instead of colours);
//   dose and the way through walls use the exact chords of the shapes.
//
// Known physics: the discrete ordinates method and its ray effect (K. D. Lathrop 1968,
// https://www.ans.org/pubs/journals/nse/article-20218/), turning the set of directions against it
// (Camminady, Frank, Kuepper, Kusch, https://arxiv.org/abs/1808.05846), long characteristics,
// ambient cubes (Valve), midpoint shadow maps (A. Woo), Beer-Lambert, Fresnel, Snell, Sabine,
// Maekawa's formula for barriers, Stefan-Boltzmann. Alternatives that were measured against it:
// a cell by cell upwind sweep and radiance cascades (https://arxiv.org/abs/2607.20384), see
// tools/flux_candidates.cpp: the upwind sweep gave the same error for ten times the time; our plain,
// untuned cascades gave more error for more time, which says little about good ones. Our own arrangement: surfaces on faces with the exact crossing point,
// the sweep that only visits surfaces, and tables for direct light feeding it.
//
// Honest limits. Surfaces scatter light evenly (no mirrors, no gloss). Indirect light has the
// resolution of a cell; openings are rounded to whole cells. Indirect light lags by some tenths of
// a second; shadows of lamps lag by a step or more if many lamps are near moving bodies. Glass does not bend the light that travels in the sweeps.
// Sound: diffraction by a closed formula, no room modes. Not a tool for radiation protection.
//
// Memory comes with need: no sun, no glass, no listener - no tables for them. 32 cells and 2 levels take 4 to 9 MB
// by the number of surfaces, 64 and 3 about 90 MB in a town (tests, bench/bench_flux3d.cpp). Fires: LampDef::drift.
//
// Units: SI. Light in W/m^2 per channel (red, green, blue, radiant heat); lux() converts.
#pragma once

#include <cstdint>
#include <memory>
#include <string>
#include <vector>

#include "d3/core/bridge3d.h"
#include "d3/core/material.h"
#include "d3/core/registry.h"
#include "d3/physics/d3/world.h"

namespace d3::phys::dim3 {

// Energy in the four channels of light. `heat` is thermal radiation relative to surroundings at the
// ambient temperature: a wall at ambient temperature shines 0, a colder one less than 0. The part of
// sunlight that heats without being seen also goes here.
struct Radiant {
    float r = 0, g = 0, b = 0, heat = 0;
};
inline Radiant operator+(Radiant a, Radiant b) { return {a.r + b.r, a.g + b.g, a.b + b.b, a.heat + b.heat}; }
inline Radiant operator-(Radiant a, Radiant b) { return {a.r - b.r, a.g - b.g, a.b - b.b, a.heat - b.heat}; }
inline Radiant operator*(Radiant a, Radiant b) { return {a.r * b.r, a.g * b.g, a.b * b.b, a.heat * b.heat}; }
inline Radiant operator*(Radiant a, float s) { return {a.r * s, a.g * s, a.b * s, a.heat * s}; }
inline float total(Radiant a) { return a.r + a.g + a.b + a.heat; }
// Illuminance of such light: 1 W/m^2 in each colour channel is 683 lx (sunlight comes out right).
inline float lux(Radiant e) { return 683.0f * (0.2126f * e.r + 0.7152f * e.g + 0.0722f * e.b); }

// How a surface treats energy: one row of the table that everything here works with.
struct FluxMaterial {
    Radiant albedo{0.5f, 0.5f, 0.5f, 0.1f};   // share scattered back; 1 - albedo.heat is the emissivity
    Radiant emission;                         // W/m^2 that the surface shines by itself (lamps, lava)
    float temperature = 0;                    // K; 0: as warm as the surroundings
    bool clear = false;                       // glass, water: light goes through
    Radiant absorption{2, 2, 2, 100};         // clear: 1/m, Beer-Lambert
    float ior = 1.5f;                         // clear: refractive index
    float gamma = 7.7f;                       // 1/m: attenuation of gamma rays of 662 keV
    float soundAbsorption[kBands] = {0.05f, 0.05f, 0.05f, 0.05f, 0.05f, 0.05f, 0.05f};
    float soundLossDb[kBands] = {20, 20, 20, 20, 20, 20, 20};  // through a wall of `wallThickness`; +6 dB per doubling
    float wallThickness = 0.1f;               // m; also the thickness of meshes that are only a skin.
    // A clear mesh that is not closed is a whole pane: `wallThickness` and both of its surfaces. Of a closed one each side
    // counts half of that. The same for the sun, lamps, the sky and light in the room.
};
// From the common material table. Colour is not in it: grey by reflectance (0: 0.5).
FluxMaterial fluxMaterial(const Material& m);

struct FluxSun {
    Vec3 direction{0, -1, 0};      // where the light goes
    Radiant irradiance;            // W/m^2 on a surface that faces it; clear noon: 145, 145, 135, 500
};
struct FluxSky {                   // radiance, W/m^2/sr
    Radiant zenith, horizon, ground;
};

enum class LampType : uint8_t { Point, Spot };
struct LampDef {
    LampType type = LampType::Point;
    DVec3 position;
    Vec3 direction{0, -1, 0};      // Spot
    Radiant intensity{1, 1, 1, 0}; // W/sr along the axis; a point lamp of P watts has P / 4 pi
    float innerAngle = 0.35f, outerAngle = 0.5f;  // rad from the axis: full light, no light
    float radius = 0.03f;          // m: size of the lamp; bounds the light very near to it
    float range = 30;              // m: no light beyond
    bool shadows = true;
    bool on = true;
    int body = -1;                 // rides on this body: position and direction in its frame
    // For fires and other lamps that tremble all the time:
    int table = 0;                 // cells per side and face of its shadow tables, 0: params.lampTable. 32..64 will do for a fire
    float drift = 0;               // m: its shadows stay as they are until it is this far from where they were drawn.
                                   // Its light always comes from where it is
};

struct GammaSource {
    DVec3 position;
    float doseRate = 1e-6f;        // Gy/s at 1 m without anything in between
    bool buildup = true;           // count scattered rays too: factor 1 + optical depth
};

struct FluxParams {
    // structure: changing these starts from scratch
    int cells = 64;                // per axis and level: 32, 64 or 128
    int levels = 3;                // 1..5
    int ratio = 4;                 // each level is this much coarser: 2, 4 or 8
    float cellSize = 0.5f;         // m, finest level. 64 cells, ratio 4: 32 m, 128 m, 512 m wide
    int directions = 4;            // per 1/24 of the sphere and cycle: 1..8. 4 = 96 directions
    int sunTable = 512;            // cells of the sun's shadow tables per side, one per level
    int lampTable = 128;           // cells per side and face: 1 face for spots up to 45 degrees, 6 otherwise
    int soundLevel = 0;            // the level whose voxels carry reverberation: coarser for wide halls
    int soundDirections = 2;       // like `directions`
    // live
    int budget = 700;              // work per update() for the sweeps, about 2 us per unit on one core of a shared 2 GHz server
    int soundBudget = 250;         // the same for reverberation, used only if a listener is set
    int tableBudget = 300;         // work per update() for shadow tables of lamps, in the same units. Face by face: what is
                                   // left over is drawn next time; faces never drawn yet are asked by the true shapes meanwhile
    int lampsPerUpdate = 2;        // lamps whose shadows are drawn again per update, in turn. Until its turn a lamp that moved
                                   // keeps shadows seen from where it was: right on the ground, a little late
    float airAbsorption = 1;       // factor on the absorption of sound by air at 20 degC, 70 % humidity
    float ambientTemperature = 293.15f;  // K
    int movingAverage = 6;         // cycles averaged while something moves (a new one counts 2 / (n + 2)): more = calmer, slower
    int settleCycles = 12;         // cycles averaged before a still scene falls asleep
    float lead = 1.0f;             // shifts the levels ahead of a moving viewer, in cycle times
};

struct FluxStats {
    int solids = 0, moving = 0;    // shapes known
    int surfels = 0, probes = 0;   // of all levels
    int cycles = 0;                // finished ones, all levels
    int sleeping = 0;              // levels with nothing to do
    int tables = 0;                // shadow tables drawn in this update; a point lamp has six
    int work = 0;                  // units used in this update
    float msTables = 0, msSweeps = 0, msSound = 0, msTotal = 0;
};

// Where energy goes, W per channel over the last cycle of a level.
struct EnergyBooks {
    Radiant emitted;    // by lamps and shining surfaces, first landing on a surface
    Radiant absorbed;
    Radiant escaped;    // out of the level minus into it
};

// What a listener hears of a source. Gains are of energy, relative to the source at 1 m in the open:
// 1/r^2 without anything in between. The amplitude is their square root.
struct SoundPath {
    bool reached = false;          // false: no way through the air was found, only through walls
    float distance = 0;            // m, the straight line
    float pathLength = 0;          // m, the shortest way through the air
    float delay = 0;               // s, along that way
    Vec3 direction;                // from the listener to where the sound seems to come from; zero: from everywhere
    float direct[kBands] = {};     // straight, through walls if there are any
    float around[kBands] = {};     // around corners (diffraction); 0 if the line of sight is free
    float reverb[kBands] = {};     // of the reverberation
    float occlusion[kBands] = {};  // 0 open .. 1 silent: amplitude of direct + around that is missing against
                                   // the same distance in the open. Use 1 - occlusion as a filter.
};
struct RoomSound {
    float rt60[kBands] = {};       // s, reverberation time where the listener is
    float volume = 0;              // m^3 of air filled by the sound
    float meanFreePath = 0;        // m between two reflections
    float open = 0;                // share of the losses that leaves into the open: 1 under a free sky, where
                                   // rt60 means little and the reverberation is faint
    bool ready = false;            // the first estimates are finished
};

// The layout of the light field for a graphics card, see shaders/flux_sample.glsl.
struct FluxTextureInfo {
    int width = 0, height = 0, depth = 0;  // RGB9_E5, all levels in one 3D texture
    int cells = 0, levels = 0;
    bool walls = false;                    // the last `cells` slices say where surfaces are
    // per level: corner (m, relative to `origin`) and cell size
    struct Level { float corner[3]; float cell; } level[5];
};

class Flux : public ILightProvider3D, public ISoundPathProvider3D {
public:
    FluxParams params;

    Flux();
    ~Flux() override;
    Flux(const Flux&) = delete;
    Flux& operator=(const Flux&) = delete;

    void setJobs(Jobs* jobs);      // null: one thread. Results do not depend on it.

    // ---- the scene. Shapes come from the World; material numbers are those of its shapes.
    void setMaterial(uint8_t index, const FluxMaterial& m);
    const FluxMaterial& material(uint8_t index) const;
    // This body glows or is warm, whatever its material says.
    void setBodyGlow(int body, Radiant emission, float temperatureK = 0);
    void setSun(const FluxSun& sun);
    void setSky(const FluxSky& sky);
    int addLamp(const LampDef& def);
    void setLamp(int lamp, const LampDef& def);   // moving a lamp every step is fine
    void removeLamp(int lamp);
    bool lampAlive(int lamp) const;
    int addGammaSource(const GammaSource& s);
    void removeGammaSource(int id);

    // Once per step, after World::step(). Does a bounded amount of work, counted, not timed.
    void update(const World& w, const DVec3& viewer);
    // Finishes `cycles` whole cycles of every level at once: after loading a scene.
    void settle(const World& w, const DVec3& viewer, int cycles = 8);

    // ---- light at a point, W/m^2. `normal`: the side that is lit.
    Radiant irradiance(const DVec3& p, Vec3 normal) const;  // direct + indirect
    Radiant direct(const DVec3& p, Vec3 normal) const;      // sun and lamps with their shadows
    Radiant indirect(const DVec3& p, Vec3 normal) const;    // from surfaces and the sky
    Radiant around(const DVec3& p) const;                   // mean over all directions a surface may face
    // How well a creature at `p` can be seen, lux: the brightest of its six sides.
    float brightness(const DVec3& p) const;
    // Light that plants use, micromol photons / m^2 / s on a leaf that faces up.
    float plantLight(const DVec3& p) const;
    // Net heating of a surface, W/m^2: absorbed light and heat minus its own thermal radiation.
    float heating(const DVec3& p, Vec3 normal, uint8_t material, float surfaceTemperatureK) const;
    // The same over the whole surface of a ball, box or capsule, W. Other shapes: as their box.
    float bodyHeating(const World& w, int body, float surfaceTemperatureK) const;
    // Share of light that gets from a to b in a straight line, by the true shapes.
    Radiant transmission(const DVec3& a, const DVec3& b, int ignoreBody = -2) const;

    // ---- ionising radiation
    float doseRate(const DVec3& p) const;                   // Gy/s

    // ---- sound
    // Starts to work on reverberation around this point. `body`: the listener's own, it muffles nothing.
    void setListener(const DVec3& p, int body = -2);
    void clearListener();
    SoundPath soundPath(const DVec3& source, int sourceBody = -2) const;
    RoomSound room() const;
    float temperatureC = 20;             // of the air: speed of sound

    // ---- for a graphics engine
    // `walls`: with the places of surfaces, so that a shader can read the cell right in front of a surface and never one behind
    // a wall. They take `cells` slices more, after those of all levels: the block of level l starts at the texel
    // (l % 3 * cells, l / 3 * cells, levels * cells). A texel holds one number per axis, 0..483, as 16 * value in r (x), g (y),
    // b (z): a + 22 * b, where a is the way from the middle of the cell to the nearest surface towards the next cell and b the
    // same towards the previous one, in twentieths of a cell. 21: no surface up to the middle of that neighbour, or the neighbour
    // lies outside of the level. In a cell whose middle is inside of something: the way out of it, 20 if longer. Clear panes count as surfaces.
    FluxTextureInfo textureInfo(bool walls = false) const;
    // Writes one level: `out` points to the texel (0,0,0) of the whole texture (width * height * depth). Pass the same `walls`.
    void fillTexture(int level, uint32_t* out, bool walls = false) const;
    uint32_t textureVersion(int level) const;    // changes when the level has new data, light or walls
    DVec3 origin() const;                        // the texture coordinates are relative to this
    // Shadow table of the sun: depths along `direction` in metres, row by row, and the transform.
    // Depths of solids lie in their middle. Those of meshes and height fields lie on the surface itself and have the last
    // bit of the number set: compare with a margin of about 0.01 m + cell * (0.5 + slope), or they shade themselves
    // (fluxSun in shaders/flux_sample.glsl does).
    // A null pointer: nothing of that kind casts a shadow here; use a table of 1e30, or of white for the tint.
    struct Shadow { const float* depth = nullptr; const float* movingDepth = nullptr; const uint32_t* tint = nullptr; int size = 0; Vec3 right, up, forward; DVec3 corner; float cell = 0; };
    Shadow sunShadow(int level) const;

    // ---- bridge.h
    LightSample3D light(const Point3D& p, const float normal[3]) const override;
    void setListener3D(const Point3D& p) override;
    SoundArrival3D soundPath3D(const Point3D& source) const override;

    const FluxStats& stats() const;
    EnergyBooks books(int level) const;
    int levelAt(const DVec3& p) const;           // -1: outside of all
    bool asleep() const;                         // nothing left to improve
    size_t memoryBytes() const;
    uint64_t stateHash() const;
    void registerProperties(PropertyRegistry& reg, const std::string& prefix);

    struct Data;
    const Data& data() const { return *d_; }

private:
    std::unique_ptr<Data> d_;
};

// The World as the shared geometry source for other engines.
class WorldGeometry3D : public IGeometrySource3D {
public:
    WorldGeometry3D(const World& w, const Material* materials, int materialCount) : w_(w), m_(materials), n_(materialCount) {}
    GeometryHit3D raycast(const Point3D& origin, const float direction[3]) const override;
    bool pointInside(const Point3D& p) const override;

private:
    const World& w_;
    const Material* m_;
    int n_;
};

}  // namespace d3::phys::dim3
