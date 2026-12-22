// D3 core: the 3D interfaces through which D3 Physics, D3 Sound and D3 Graphics talk; the
// 2D ones are in bridge.h.
//
// Each has a built-in light implementation in D3 Physics (d3/physics/d3/flux.h), so physics
// works alone, and may be replaced by the full engine. Whoever asks does not care who answers.
// Places are doubles in metres (worlds are up to 100 km wide), directions are floats.
#pragma once

#include "d3/core/material.h"

namespace d3 {

struct Point3D { double x = 0, y = 0, z = 0; };

struct GeometryHit3D {
    bool hit = false;
    Point3D point;
    float normal[3] = {0, 0, 0};         // outward
    float fraction = 1;                  // along the ray
    int shape = -1, body = -1;           // body -1 with hit: the ground plane
    int triangle = -1;                   // of a mesh, height field or block world
    int materialIndex = 0;
    const Material* material = nullptr;  // nullptr: unknown, treat as opaque and matte
};

// Scene geometry, owned by D3 Physics.
struct IGeometrySource3D {
    virtual ~IGeometrySource3D() = default;
    // The nearest hit on the way from `origin` to `origin + direction`.
    virtual GeometryHit3D raycast(const Point3D& origin, const float direction[3]) const = 0;
    virtual bool pointInside(const Point3D& p) const = 0;
};

struct LightSample3D {
    float irradiance[4] = {0, 0, 0, 0};  // W/m^2: red, green, blue, radiant heat above the surroundings
    float illuminance = 0;               // lux
};

// Light as a physical quantity: stealth, plants, solar panels, heating. Built-in: Flux.
struct ILightProvider3D {
    virtual ~ILightProvider3D() = default;
    virtual LightSample3D light(const Point3D& p, const float normal[3]) const = 0;
};

struct SoundArrival3D {
    float delay = 0;                     // s
    float direction[3] = {0, 0, 0};      // unit, from the listener to where the sound comes from
    float direct[kBands] = {};           // amplitude factors per octave band, 1 = the source at 1 m
    float reverb[kBands] = {};           // amplitude of the reverberation
    float occlusion[kBands] = {};        // 0 open .. 1 silent, of the straight line
    float rt60[kBands] = {};             // s, 0: not known yet
};

// How sound gets from a source to the listener. Built-in: Flux. Full: D3 Sound.
struct ISoundPathProvider3D {
    virtual ~ISoundPathProvider3D() = default;
    virtual void setListener3D(const Point3D& p) = 0;
    virtual SoundArrival3D soundPath3D(const Point3D& source) const = 0;
};

}  // namespace d3
