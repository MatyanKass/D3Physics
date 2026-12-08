// D3 core: one material for all three engines - mechanics (D3 Physics), acoustics
// (D3 Sound) and optics (D3 Graphics) - so a surface is described once.
//
// The built-in table is a starting set of round reference values (handbook order of
// magnitude, not measurements of a particular sample). Projects are expected to bring
// their own table; D3 Sound keeps exact per-band data for its materials.
#pragma once

namespace d3 {

constexpr int kBands = 7;  // octave bands 125, 250, 500, 1000, 2000, 4000, 8000 Hz - the same as D3 Sound
constexpr float kBandHz[kBands] = {125, 250, 500, 1000, 2000, 4000, 8000};

struct Material {
    const char* name = "";
    // mechanics
    float density = 1000;       // kg/m^3
    float friction = 0.6f;      // Coulomb coefficient against itself
    float restitution = 0.0f;
    // acoustics
    float absorption[kBands] = {0.05f, 0.05f, 0.05f, 0.05f, 0.05f, 0.05f, 0.05f};  // share of sound energy not reflected
    float insulationDb[kBands] = {20, 20, 20, 20, 20, 20, 20};                     // sound reduction through the material, dB
    float soundSpeed = 3000;    // m/s, longitudinal waves in the solid: sets the pitch of an impact
    float lossFactor = 0.01f;   // internal damping: how fast an impact rings out
    // optics
    float reflectance = 0.0f;   // share of light energy reflected (mirror-like in the 2D tracer)
    float transmittance = 0.0f; // share passing through (refracted by ior)
    float ior = 1.0f;           // refractive index
};

enum BuiltinMaterial { kSteel, kGlass, kWood, kConcrete, kWater, kMirror, kBuiltinMaterialCount };

inline const Material* builtinMaterials() {
    static const Material m[kBuiltinMaterialCount] = {
        {"steel", 7850, 0.6f, 0.3f, {0.02f, 0.02f, 0.02f, 0.02f, 0.02f, 0.02f, 0.02f}, {15, 20, 25, 30, 34, 38, 42}, 5000, 0.001f, 0.6f, 0.0f, 1.0f},
        {"glass", 2500, 0.4f, 0.3f, {0.35f, 0.25f, 0.18f, 0.12f, 0.07f, 0.04f, 0.03f}, {18, 22, 28, 32, 34, 30, 36}, 5200, 0.002f, 0.08f, 0.90f, 1.5f},
        {"wood", 500, 0.5f, 0.2f, {0.28f, 0.22f, 0.17f, 0.09f, 0.10f, 0.11f, 0.11f}, {15, 18, 22, 25, 27, 28, 30}, 3800, 0.01f, 0.3f, 0.0f, 1.0f},
        {"concrete", 2400, 0.7f, 0.1f, {0.01f, 0.01f, 0.02f, 0.02f, 0.02f, 0.03f, 0.03f}, {35, 38, 43, 50, 56, 61, 65}, 3700, 0.02f, 0.3f, 0.0f, 1.0f},
        {"water", 1000, 0.0f, 0.0f, {0.01f, 0.01f, 0.01f, 0.01f, 0.02f, 0.02f, 0.03f}, {10, 10, 10, 10, 10, 10, 10}, 1480, 0.0f, 0.02f, 0.95f, 1.33f},
        {"mirror", 2500, 0.4f, 0.3f, {0.03f, 0.03f, 0.03f, 0.03f, 0.03f, 0.03f, 0.03f}, {18, 22, 28, 32, 34, 30, 36}, 5200, 0.002f, 0.95f, 0.0f, 1.0f},
    };
    return m;
}

}  // namespace d3
