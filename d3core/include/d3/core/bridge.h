// D3 core: the interfaces through which D3 Physics, D3 Sound and D3 Graphics talk.
//
// Each interface has a built-in lightweight implementation inside D3 Physics (so the
// physics engine works alone) and can be replaced by the full engine: D3 Graphics as the
// light provider, D3 Sound as the sound sink. Whoever asks does not care which one answers.
#pragma once

#include "d3/core/material.h"

namespace d3 {

struct GeometryHit2D {
    bool hit = false;
    float x = 0, y = 0, nx = 0, ny = 0;  // point and outward normal
    float fraction = 1;                  // along the ray
    int shape = -1, body = -1;
    const Material* material = nullptr;  // nullptr: unknown, treat as opaque and matte
};

// Scene geometry, owned by D3 Physics. D3 Sound and D3 Graphics cast their rays here
// instead of keeping their own copy of the world.
struct IGeometrySource2D {
    virtual ~IGeometrySource2D() = default;
    virtual GeometryHit2D raycast(float ox, float oy, float dx, float dy) const = 0;
    virtual bool pointInside(float x, float y) const = 0;
};

// Light as a physical quantity. Built-in: d3::phys::d2::LayerScene (cheap shadows between
// 2D+ layers). Full: D3 Graphics.
struct ILightProvider2D {
    virtual ~ILightProvider2D() = default;
    // Illuminance at a point of a layer, in the units of the light intensities.
    virtual float illuminance(int layer, float x, float y) const = 0;
};

struct SoundEvent {
    enum Kind { Impact, Slide };
    Kind kind = Impact;
    float time = 0;              // s, simulation clock
    float x = 0, y = 0;          // where
    float impulse = 0;           // N*s along the normal (Impact), per step (Slide)
    float speed = 0;             // m/s: approach speed (Impact) or sliding speed (Slide)
    float sizeA = 0, sizeB = 0;  // m, characteristic size of the two bodies
    int bodyA = -1, bodyB = -1;
    const Material* materialA = nullptr;
    const Material* materialB = nullptr;
};

// Receives what physics makes audible. Built-in: d3::phys::SoundRecorder (modal synth).
// Full: D3 Sound.
struct ISoundSink {
    virtual ~ISoundSink() = default;
    virtual void onSoundEvent(const SoundEvent& e) = 0;
};

}  // namespace d3
