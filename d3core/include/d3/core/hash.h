// D3 core: state hashing for determinism checks.
//
// FNV-1a, 64 bit, fed with the exact bytes of the values in a fixed (little-endian) order,
// so the same simulation state gives the same hash on every platform. Not cryptographic:
// it only has to tell "bit-identical" from "differs somewhere".
#pragma once

#include <cstdint>
#include <cstring>
#include <vector>

namespace d3 {

class StateHash {
public:
    void u8(uint8_t b) { h_ = (h_ ^ b) * 1099511628211ULL; }
    void u32(uint32_t v) { for (int k = 0; k < 4; ++k) u8(uint8_t(v >> (8 * k))); }
    void u64(uint64_t v) { for (int k = 0; k < 8; ++k) u8(uint8_t(v >> (8 * k))); }
    void i32(int32_t v) { u32(uint32_t(v)); }
    // Floats are hashed by bit pattern: -0 and +0 differ, every NaN payload differs.
    void f32(float f) { uint32_t b; std::memcpy(&b, &f, 4); u32(b); }
    void f32s(const std::vector<float>& v) { u64(v.size()); for (float f : v) f32(f); }
    uint64_t value() const { return h_; }

private:
    uint64_t h_ = 1469598103934665603ULL;
};

}  // namespace d3
