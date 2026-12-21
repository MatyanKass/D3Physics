// D3 core: a tiny image for pictures without a graphics card - tests, bug reports,
// servers. RGBA8 buffer, a few drawing primitives, PNG output (uncompressed inside a
// valid zlib stream: bigger files, no dependency).
#pragma once

#include <cstdint>
#include <cstdio>
#include <string>
#include <vector>

namespace d3 {

inline uint32_t crc32(const uint8_t* data, size_t n, uint32_t crc = 0) {
    crc = ~crc;
    for (size_t i = 0; i < n; ++i) {
        crc ^= data[i];
        for (int k = 0; k < 8; ++k) crc = (crc >> 1) ^ (0xEDB88320u & (0u - (crc & 1u)));
    }
    return ~crc;
}
inline uint32_t adler32(const uint8_t* data, size_t n) {
    uint32_t a = 1, b = 0;
    for (size_t i = 0; i < n; ++i) { a = (a + data[i]) % 65521u; b = (b + a) % 65521u; }
    return (b << 16) | a;
}

struct Color {
    uint8_t r = 0, g = 0, b = 0, a = 255;
};
inline Color fromArgb(uint32_t argb) { return {uint8_t(argb >> 16), uint8_t(argb >> 8), uint8_t(argb), uint8_t(argb >> 24)}; }
inline Color shade(Color c, float k) {
    auto f = [k](uint8_t v) { float x = float(v) * k; return uint8_t(x > 255 ? 255 : (x < 0 ? 0 : x)); };
    return {f(c.r), f(c.g), f(c.b), c.a};
}
inline Color mix(Color a, Color b, float t) {
    auto f = [t](uint8_t x, uint8_t y) { return uint8_t(float(x) + (float(y) - float(x)) * t + 0.5f); };
    return {f(a.r, b.r), f(a.g, b.g), f(a.b, b.b), 255};
}

class Image {
public:
    Image(int width, int height, Color fill = {0, 0, 0, 255}) : w_(width), h_(height), px_(size_t(width) * size_t(height), fill) {}
    int width() const { return w_; }
    int height() const { return h_; }
    // y grows downwards, as in image files
    void set(int x, int y, Color c) { if (x >= 0 && y >= 0 && x < w_ && y < h_) px_[size_t(y) * size_t(w_) + size_t(x)] = c; }
    Color get(int x, int y) const { return px_[size_t(y) * size_t(w_) + size_t(x)]; }
    void fillRect(int x0, int y0, int x1, int y1, Color c) {  // inclusive
        for (int y = y0 < 0 ? 0 : y0; y <= y1 && y < h_; ++y)
            for (int x = x0 < 0 ? 0 : x0; x <= x1 && x < w_; ++x) px_[size_t(y) * size_t(w_) + size_t(x)] = c;
    }
    void line(int x0, int y0, int x1, int y1, Color c) {
        int dx = x1 > x0 ? x1 - x0 : x0 - x1, dy = y1 > y0 ? y1 - y0 : y0 - y1;
        int sx = x0 < x1 ? 1 : -1, sy = y0 < y1 ? 1 : -1, err = dx - dy;
        for (int guard = 0; guard < 100000; ++guard) {
            set(x0, y0, c);
            if (x0 == x1 && y0 == y1) break;
            int e2 = 2 * err;
            if (e2 > -dy) { err -= dy; x0 += sx; }
            if (e2 < dx) { err += dx; y0 += sy; }
        }
    }
    void fillCircle(int cx, int cy, int r, Color c) {
        for (int y = -r; y <= r; ++y)
            for (int x = -r; x <= r; ++x)
                if (x * x + y * y <= r * r) set(cx + x, cy + y, c);
    }
    // Convex polygon, any winding.
    void fillConvex(const float* xs, const float* ys, int n, Color c) {
        float lo = ys[0], hi = ys[0];
        for (int i = 1; i < n; ++i) { if (ys[i] < lo) lo = ys[i]; if (ys[i] > hi) hi = ys[i]; }
        for (int y = int(lo); y <= int(hi); ++y) {
            float fy = float(y) + 0.5f, xa = 1e30f, xb = -1e30f;
            for (int i = 0; i < n; ++i) {
                int j = (i + 1) % n;
                float y0 = ys[i], y1 = ys[j];
                if ((fy < y0) == (fy < y1)) continue;
                float x = xs[i] + (xs[j] - xs[i]) * (fy - y0) / (y1 - y0);
                if (x < xa) xa = x;
                if (x > xb) xb = x;
            }
            if (xa <= xb) fillRect(int(xa + 0.5f), y, int(xb - 0.5f), y, c);
        }
    }

    std::vector<uint8_t> encodePng() const {
        std::vector<uint8_t> raw;
        raw.reserve(size_t(h_) * (size_t(w_) * 4 + 1));
        for (int y = 0; y < h_; ++y) {
            raw.push_back(0);  // filter: none
            for (int x = 0; x < w_; ++x) { Color c = get(x, y); raw.push_back(c.r); raw.push_back(c.g); raw.push_back(c.b); raw.push_back(c.a); }
        }
        std::vector<uint8_t> z = {0x78, 0x01};
        for (size_t pos = 0; pos < raw.size() || pos == 0;) {  // stored deflate blocks of at most 65535 bytes
            size_t n = raw.size() - pos < 65535 ? raw.size() - pos : 65535;
            bool last = pos + n >= raw.size();
            z.push_back(last ? 1 : 0);
            z.push_back(uint8_t(n)); z.push_back(uint8_t(n >> 8)); z.push_back(uint8_t(~n)); z.push_back(uint8_t((~n) >> 8));
            z.insert(z.end(), raw.begin() + long(pos), raw.begin() + long(pos + n));
            pos += n;
            if (last) break;
        }
        uint32_t ad = adler32(raw.data(), raw.size());
        for (int k = 3; k >= 0; --k) z.push_back(uint8_t(ad >> (8 * k)));
        std::vector<uint8_t> out = {0x89, 'P', 'N', 'G', 0x0D, 0x0A, 0x1A, 0x0A};
        auto chunk = [&](const char* type, const std::vector<uint8_t>& data) {
            uint32_t n = uint32_t(data.size());
            for (int k = 3; k >= 0; --k) out.push_back(uint8_t(n >> (8 * k)));
            std::vector<uint8_t> body(type, type + 4);
            body.insert(body.end(), data.begin(), data.end());
            out.insert(out.end(), body.begin(), body.end());
            uint32_t c = crc32(body.data(), body.size());
            for (int k = 3; k >= 0; --k) out.push_back(uint8_t(c >> (8 * k)));
        };
        std::vector<uint8_t> ihdr;
        for (int k = 3; k >= 0; --k) ihdr.push_back(uint8_t(uint32_t(w_) >> (8 * k)));
        for (int k = 3; k >= 0; --k) ihdr.push_back(uint8_t(uint32_t(h_) >> (8 * k)));
        ihdr.insert(ihdr.end(), {8, 6, 0, 0, 0});  // 8 bits, RGBA
        chunk("IHDR", ihdr);
        chunk("IDAT", z);
        chunk("IEND", {});
        return out;
    }
    bool savePng(const std::string& path) const {
        std::vector<uint8_t> bytes = encodePng();
#ifdef _MSC_VER
        std::FILE* f = nullptr;
        if (fopen_s(&f, path.c_str(), "wb") != 0) f = nullptr;
#else
        std::FILE* f = std::fopen(path.c_str(), "wb");
#endif
        if (!f) return false;
        bool ok = std::fwrite(bytes.data(), 1, bytes.size(), f) == bytes.size();
        return std::fclose(f) == 0 && ok;
    }

private:
    int w_, h_;
    std::vector<Color> px_;
};

}  // namespace d3
