// Letters from a TrueType font of the system, painted into one picture. Written from the description of the format
// (Apple's TrueType Reference Manual: cmap 4 and 12, loca, glyf, hmtx). No hints, no kerning. No font is shipped.
#pragma once
#include <cstdint>
#include <string>
#include <unordered_map>
#include <vector>

namespace app {

class Font {
public:
    explicit Font(int atlasSize) : size_(atlasSize), atlas_(size_t(atlasSize) * size_t(atlasSize), 0) {}
    bool load(const std::string& path);            // false: not usable, or without Russian letters
    bool loadSystem();                             // tries the usual places
    struct Glyph { float x0, y0, x1, y1, u0, v0, u1, v1, step; bool ink; };   // px from the pen on the base line, y down
    const Glyph& glyph(uint32_t code, int px);     // px: height of the em
    float width(const std::string& utf8, int px);
    static uint32_t next(const char*& s);          // one letter of UTF-8
    const std::vector<uint8_t>& atlas() const { return atlas_; }
    int version() const { return version_; }
    const std::string& path() const { return path_; }

private:
    struct Point { float x, y; bool on; };
    int index(uint32_t code) const;
    void outline(int glyph, float a, float b, float c, float d, float e, float f, std::vector<std::vector<Point>>& out, int depth) const;
    uint32_t u8(size_t at) const { return at < data_.size() ? data_[at] : 0; }
    uint32_t u16(size_t at) const { return u8(at) << 8 | u8(at + 1); }
    int s16(size_t at) const { return int16_t(uint16_t(u16(at))); }
    uint32_t u32(size_t at) const { return u16(at) << 16 | u16(at + 2); }
    size_t table(const char* tag) const;

    int size_;
    std::vector<uint8_t> atlas_, data_;
    int version_ = 0, x_ = 1, y_ = 1, row_ = 0;
    size_t loca_ = 0, glyf_ = 0, hmtx_ = 0, cmap_ = 0;
    int unitsPerEm_ = 1000, longLoca_ = 0, glyphs_ = 0, metrics_ = 1, cmapFormat_ = 0;
    std::unordered_map<uint64_t, Glyph> known_;
    std::string path_;
};

}  // namespace app
