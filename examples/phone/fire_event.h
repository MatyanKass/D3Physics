// What a fire or an explosion hands to the picture and the sound of the demo. Floats only; no graphics here.
#pragma once

#include <vector>

namespace d3fire {

struct Ember  { float x, y, z, age, speed, count, seed, life; };          // 8 floats: a source of sparks
struct Scorch { float x, z, radius, strength; };                          // 4 floats
struct Boom   { float x, y, z, age, chargeKg, fuelKg, seed, spare; };     // 8 floats
constexpr int kPuffs = 1200, kFlames = 8, kGlows = 4, kShocks = 4, kEmbers = 16, kScorches = 8, kBooms = 4;
struct FrameData {   // each vector holds whole records of the structs named; native snapshot; capacity reserved once
    std::vector<float> puffs, flames, glows /*HotLight*/, shocks, embers, scorch, booms;
};
struct FeelState { float lastAge[kBooms] = {}; float seed[kBooms] = {}; };
struct Feel { float dx, dy, dz, loud; };  // camera offset, m; bang loudness 0 = none, given once per boom
inline Feel feel(const float* /*booms*/, int /*n*/, float /*ex*/, float /*ey*/, float /*ez*/, FeelState& /*s*/) { return {}; }

}  // namespace d3fire
