// Films of fire: small moving pictures of a burning gas computed by tools/fire_bake.cpp, and how they are packed.
// A film is a stack of planes of bytes. Each frame of each plane is cut in blocks of 8 x 8, turned into cosines, rounded and
// written by an adaptive binary range coder (the scheme of G. N. N. Martin, "Range encoding", 1979; the shape of the bit
// models is that of the public LZMA description). Reading takes no memory besides the planes. For the picture only.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <vector>

namespace d3film {

struct Film {
    char name[8];
    int32_t w, h, n;            // dots and frames of the fine plane; the coarse ones are half as large
    int32_t fine, coarse;       // number of planes of each
    float wide, high, foot;     // m that the picture spans; m from its left edge to the middle of the fire
    float rate;                 // frames a second
    float moveX, moveY;         // what 127 steps from 128 mean in the planes of motion: share of the picture a frame
    float light, size;          // code 255 of light: linear radiance; width of the fire that was computed, m
    float tall, lean;           // how high the flame stands on the average, m; how far it leans, m a metre of height
    float loop;                 // 1: the last frame goes on into the first
    float wide0;                // of a ball: how wide the first picture is over the last (wide, high); it grows evenly with time
    int32_t bytes;              // packed
};
constexpr float kSpread = 60;   // light = (exp2(code / 255 * log2(1 + kSpread)) - 1) / kSpread * Film::light
constexpr float kCool = 900, kSpan = 1400;   // K: colour of light = the colour of a body at kCool + code / 255 * kSpan

// ---- the coder

struct Bit { uint16_t p = 1024; };
class Writer {
public:
    std::vector<uint8_t> out;
    void bit(Bit& m, int b) {
        const uint32_t r = (range_ >> 11) * m.p;
        if (!b) { range_ = r; m.p = uint16_t(m.p + ((2048 - m.p) >> 5)); } else { low_ += r; range_ -= r; m.p = uint16_t(m.p - (m.p >> 5)); }
        while (range_ < (1u << 24)) { range_ <<= 8; shift(); }
    }
    void raw(int b) { range_ >>= 1; if (b) low_ += range_; while (range_ < (1u << 24)) { range_ <<= 8; shift(); } }
    void end() { for (int i = 0; i < 5; ++i) shift(); }
private:
    void shift() {
        if (uint32_t(low_) < 0xFF000000u || (low_ >> 32)) {
            uint8_t c = cache_;
            do { if (!first_) out.push_back(uint8_t(c + uint8_t(low_ >> 32))); first_ = false; c = 0xFF; } while (--pending_);
            cache_ = uint8_t(low_ >> 24);
        }
        ++pending_; low_ = uint32_t(low_) << 8;
    }
    uint64_t low_ = 0; uint32_t range_ = 0xFFFFFFFFu; uint8_t cache_ = 0; uint64_t pending_ = 1; bool first_ = true;
};
class Reader {
public:
    Reader(const uint8_t* p, size_t n) : p_(p), end_(p + n) { for (int i = 0; i < 4; ++i) code_ = code_ << 8 | next(); }
    int bit(Bit& m) {
        const uint32_t r = (range_ >> 11) * m.p; int b;
        if (code_ < r) { range_ = r; m.p = uint16_t(m.p + ((2048 - m.p) >> 5)); b = 0; } else { code_ -= r; range_ -= r; m.p = uint16_t(m.p - (m.p >> 5)); b = 1; }
        while (range_ < (1u << 24)) { range_ <<= 8; code_ = code_ << 8 | next(); }
        return b;
    }
    int raw() { range_ >>= 1; const int b = code_ >= range_; if (b) code_ -= range_; while (range_ < (1u << 24)) { range_ <<= 8; code_ = code_ << 8 | next(); } return b; }
private:
    uint32_t next() { return p_ < end_ ? *p_++ : 0; }
    const uint8_t *p_, *end_; uint32_t range_ = 0xFFFFFFFFu, code_ = 0;
};

// ---- the planes

struct Models { Bit empty[3], zero[64][3], more[64][14], last[64], dcZero[3], dcMore[14]; };
inline const uint8_t* zigzag() {
    static const std::vector<uint8_t> z = [] { std::vector<uint8_t> v; for (int s = 0; s < 15; ++s) for (int k = 0; k <= s; ++k) { const int y = s % 2 ? k : s - k, x = s - y; if (x < 8 && y < 8) v.push_back(uint8_t(x + 8 * y)); } return v; }();
    return z.data();
}
inline const float* cosines() {   // [frequency * 8 + place], orthonormal
    static const std::vector<float> c = [] { std::vector<float> v(64); for (int f = 0; f < 8; ++f) for (int x = 0; x < 8; ++x) v[size_t(f * 8 + x)] = float(std::cos((2 * x + 1) * f * 3.14159265358979 / 16) * (f ? 0.5 : 0.35355339059327)); return v; }();
    return c.data();
}
// Steps of rounding: coarser for what is fine. `q` for the mean level.
inline float step(int at, float q) { const int x = at & 7, y = at >> 3; return q * (1 + 0.20f * float(x + y)); }

template <class C, class F> void magnitude(C& c, Bit* m, int& v, F&& code) {   // |v| - 1 as unary up to 12, then Elias-gamma
    int a = std::abs(v) - 1, i = 0;
    for (; i < 13; ++i) { const int b = code(c, m[i], a > i); if (!b) break; }
    if (i == 13) {
        int rest = a - 13 + 1, bits = 0; while ((rest >> (bits + 1)) > 0) ++bits;
        int k = 0; while (code(c, m[13], k < bits)) ++k;
        int r = 1; for (int j = k - 1; j >= 0; --j) r = r << 1 | c.pass((rest >> j) & 1);
        i = 12 + r;
    }
    const int s = c.pass(v < 0); v = s ? -(i + 1) : i + 1;
}
struct Out { Writer& w; int pass(int b) { w.raw(b); return b; } int code(Bit& m, int b) { w.bit(m, b); return b; } };
struct In { Reader& r; int pass(int) { return r.raw(); } int code(Bit& m, int) { return r.bit(m); } };

// One block of rounded cosines in zigzag order, both ways: a Reader fills `q`, a Writer leaves it as it is.
template <class C> void block(C& c, Models& m, int* q, int near, int guess) {
    auto code = [](C& k, Bit& b, int v) { return k.code(b, v); };
    int last = 0; for (int i = 1; i < 64; ++i) if (q[i]) last = i;
    int d = q[0] - guess;
    if (!c.code(m.empty[near], last > 0 || d != 0)) { q[0] = guess; for (int i = 1; i < 64; ++i) q[i] = 0; return; }
    if (c.code(m.dcZero[near], d != 0)) magnitude(c, m.dcMore, d, code); else d = 0;
    q[0] = d + guess;
    int before = 2;
    for (int i = 1; i < 64; ++i) {
        if (!c.code(m.last[i], i <= last)) { for (; i < 64; ++i) q[i] = 0; return; }
        // zeros up to the next one that is not
        while (i < 63 && !c.code(m.zero[i][before], q[i] != 0)) { q[i++] = 0; before = 0; }
        magnitude(c, m.more[i], q[i], code);
        before = std::abs(q[i]) > 1 ? 2 : 1;
    }
}
// A frame, w x h (multiples of 8).
template <class C> void frame(C& c, Models& m, uint8_t* p, int w, int h, float quality, bool read, std::vector<int>& row) {
    const float* cs = cosines(); const uint8_t* zz = zigzag();
    row.assign(size_t(w / 8) * 2 + 2, 0);   // mean level and whether it is not flat, of the blocks above
    int* level = row.data(); int* busy = level + w / 8;
    for (int y = 0; y < h; y += 8) {
        int left = 0, was = 0;
        for (int x = 0; x < w; x += 8) {
            int q[64] = {}; float f[64], g[64];
            uint8_t* o = p + x + y * w;
            if (!read) {
                for (int j = 0; j < 8; ++j) for (int u = 0; u < 8; ++u) { float s = 0; for (int i = 0; i < 8; ++i) s += cs[u * 8 + i] * (float(o[i + j * w])); f[u + 8 * j] = s; }
                for (int v = 0; v < 8; ++v) for (int u = 0; u < 8; ++u) { float s = 0; for (int j = 0; j < 8; ++j) s += cs[v * 8 + j] * f[u + 8 * j]; g[u + 8 * v] = s; }
                for (int i = 0; i < 64; ++i) { const float r = g[zz[i]] / step(zz[i], quality); q[i] = i ? int(std::fabs(r) + 0.36f) * (r < 0 ? -1 : 1) : int(std::floor(r + 0.5f)); }
            }
            const int k = x / 8, guess = x && y ? (std::abs(left - level[k]) > 24 ? level[k] : (left + level[k]) / 2) : x ? left : y ? level[k] : 0;
            block(c, m, q, was + busy[k], guess);
            left = level[k] = q[0]; was = 0; for (int i = 1; i < 64; ++i) was |= q[i] != 0;
            busy[k] = was;
            for (float& v : g) v = 0;
            for (int i = 0; i < 64; ++i) g[zz[i]] = float(q[i]) * step(zz[i], quality);
            if (read) {
                if (!was) { const uint8_t b = uint8_t(std::clamp(g[0] / 8 + 0.5f, 0.0f, 255.0f)); for (int j = 0; j < 8; ++j) std::memset(o + j * w, b, 8); continue; }
                for (int v = 0; v < 8; ++v) for (int i = 0; i < 8; ++i) { float s = 0; for (int u = 0; u < 8; ++u) s += cs[u * 8 + i] * g[u + 8 * v]; f[i + 8 * v] = s; }
                for (int j = 0; j < 8; ++j) for (int i = 0; i < 8; ++i) { float s = 0; for (int v = 0; v < 8; ++v) s += cs[v * 8 + j] * f[i + 8 * v]; o[i + j * w] = uint8_t(std::clamp(s + 0.5f, 0.0f, 255.0f)); }
            }
        }
    }
}

// The packed planes of a film; `planes`: the fine ones first, each w * h * n bytes (the coarse ones a quarter).
// quality: step of rounding for each plane. Every plane starts with fresh models and four bytes: its length, its step * 256.
inline std::vector<uint8_t> pack(const Film& f, const std::vector<std::vector<uint8_t>>& planes, const std::vector<float>& quality) {
    std::vector<uint8_t> out; std::vector<int> row;
    for (size_t p = 0; p < planes.size(); ++p) {
        const int d = int(p) < f.fine ? 1 : 2, w = f.w / d, h = f.h / d; Writer k; Models m; Out c{k};
        std::vector<uint8_t> copy = planes[p];
        for (int i = 0; i < f.n; ++i) frame(c, m, copy.data() + size_t(w) * size_t(h) * size_t(i), w, h, quality[p], false, row);
        k.end();
        const uint32_t head[2] = {uint32_t(k.out.size()), uint32_t(quality[p] * 256)};
        out.insert(out.end(), reinterpret_cast<const uint8_t*>(head), reinterpret_cast<const uint8_t*>(head + 2)); out.insert(out.end(), k.out.begin(), k.out.end());
    }
    return out;
}
// Unpacks plane `which`; false if the data is cut short.
inline bool unpack(const Film& f, const uint8_t* data, int which, std::vector<uint8_t>& out) {
    size_t at = 0; std::vector<int> row;
    for (int p = 0; p < f.fine + f.coarse; ++p) {
        uint32_t head[2]; if (at + 8 > size_t(f.bytes)) return false;
        std::memcpy(head, data + at, 8); at += 8; if (at + head[0] > size_t(f.bytes)) return false;
        if (p == which) {
            const int d = p < f.fine ? 1 : 2, w = f.w / d, h = f.h / d;
            out.resize(size_t(w) * size_t(h) * size_t(f.n));
            Reader k(data + at, head[0]); Models m; In c{k};
            for (int i = 0; i < f.n; ++i) frame(c, m, out.data() + size_t(w) * size_t(h) * size_t(i), w, h, float(head[1]) / 256, true, row);
            return true;
        }
        at += head[0];
    }
    return false;
}

// A file of films: "D3F1", their number, then each with its head.
inline std::vector<std::pair<Film, const uint8_t*>> open(const uint8_t* data, size_t size) {
    std::vector<std::pair<Film, const uint8_t*>> v; int32_t n = 0;
    if (size < 8 || std::memcmp(data, "D3F1", 4)) return v;
    std::memcpy(&n, data + 4, 4); size_t at = 8;
    for (int i = 0; i < n; ++i) {
        Film f; if (at + sizeof f > size) break;
        std::memcpy(&f, data + at, sizeof f); at += sizeof f;
        if (f.bytes < 0 || at + size_t(f.bytes) > size || f.w < 8 || f.h < 8 || f.n < 1 || f.w > 1024 || f.h > 1024 || f.n > 256 || f.fine < 1 || f.fine > 2 || f.coarse < 0 || f.coarse > 8 || f.w % 16 || f.h % 16) break;
        v.push_back({f, data + at}); at += size_t(f.bytes);
    }
    return v;
}

// The planes of a film as they go to the graphics chip, x first, then y (upwards), then the frame. `small`: half as wide and
// high. fine: bytes of light, or of light and cover (2 a dot). mid: colour, motion x, motion y, cover (of a film with one
// fine plane) or light from the eye. side (only with two fine planes): light from the left, the right, above; 255.
struct Sheets { std::vector<uint8_t> fine, mid, side; int w = 0, h = 0; };
inline bool sheets(const Film& f, const uint8_t* data, bool small, Sheets& out) {
    std::vector<uint8_t> v;
    auto put = [&](int plane, std::vector<uint8_t>& to, int channel, int channels) {
        if (!unpack(f, data, plane, v)) return false;
        const int d = plane < f.fine ? 1 : 2; const size_t w = size_t(f.w / d), h = size_t(f.h / d);
        if (!small) { to.resize(w * h * size_t(f.n) * size_t(channels)); for (size_t i = 0; i < v.size(); ++i) to[i * size_t(channels) + size_t(channel)] = v[i]; return true; }
        const size_t W = w / 2, H = h / 2; to.resize(W * H * size_t(f.n) * size_t(channels));
        for (size_t k = 0; k < size_t(f.n); ++k) for (size_t y = 0; y < H; ++y) for (size_t x = 0; x < W; ++x) {
            const uint8_t* p = &v[k * w * h + 2 * y * w + 2 * x];
            to[(k * W * H + y * W + x) * size_t(channels) + size_t(channel)] = uint8_t((p[0] + p[1] + p[w] + p[w + 1] + 2) / 4);
        }
        return true;
    };
    out.w = small ? f.w / 2 : f.w; out.h = small ? f.h / 2 : f.h; out.side.clear();
    bool ok = true;
    for (int i = 0; i < f.fine; ++i) ok = ok && put(i, out.fine, i, f.fine);
    for (int i = 0; i < 3; ++i) ok = ok && put(f.fine + i, out.mid, i, 4);
    if (f.fine == 1) return ok && put(f.fine + 3, out.mid, 3, 4);
    ok = ok && put(f.fine + 6, out.mid, 3, 4);
    for (int i = 0; i < 3; ++i) ok = ok && put(f.fine + 3 + i, out.side, i, 4);
    for (size_t i = 3; i < out.side.size(); i += 4) out.side[i] = 255;
    return ok;
}

}  // namespace d3film
