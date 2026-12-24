#include "font.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>

#if !defined(_WIN32)
#include <dirent.h>
#endif

namespace app {

size_t Font::table(const char* tag) const {
    const int n = int(u16(4));
    for (int i = 0; i < n; ++i) { const size_t r = 12 + size_t(i) * 16; if (r + 16 <= data_.size() && std::memcmp(&data_[r], tag, 4) == 0) return u32(r + 8); }
    return 0;
}

bool Font::load(const std::string& path) {
    FILE* f = std::fopen(path.c_str(), "rb");
    if (!f) return false;
    data_.clear();
    uint8_t part[65536];
    for (size_t n; (n = std::fread(part, 1, sizeof part, f)) > 0 && data_.size() < (64u << 20);) data_.insert(data_.end(), part, part + n);
    std::fclose(f);
    const uint32_t kind = u32(0);
    if (kind != 0x00010000 && kind != 0x74727565) return false;   // no collections, no PostScript outlines
    const size_t head = table("head"), maxp = table("maxp"), hhea = table("hhea"), cmap = table("cmap");
    loca_ = table("loca"); glyf_ = table("glyf"); hmtx_ = table("hmtx");
    if (!head || !maxp || !hhea || !cmap || !loca_ || !glyf_ || !hmtx_) return false;
    unitsPerEm_ = std::max(16, int(u16(head + 18))); longLoca_ = int(u16(head + 50)); glyphs_ = int(u16(maxp + 4)); metrics_ = std::max(1, int(u16(hhea + 34)));
    cmap_ = 0; cmapFormat_ = 0;
    for (int i = 0, n = int(u16(cmap + 2)); i < n; ++i) {
        const size_t at = cmap + u32(cmap + 4 + size_t(i) * 8 + 4);
        const int format = int(u16(at)), platform = int(u16(cmap + 4 + size_t(i) * 8));
        if ((platform == 0 || platform == 3) && (format == 4 || format == 12) && format > cmapFormat_) { cmap_ = at; cmapFormat_ = format; }
    }
    if (!cmap_ || !index(0x42F) || !index('0')) return false;
    known_.clear(); std::fill(atlas_.begin(), atlas_.end(), uint8_t(0)); x_ = y_ = 1; row_ = 0; ++version_;
    path_ = path;
    return true;
}

bool Font::loadSystem() {
    for (const char* p : {"/system/fonts/Roboto-Regular.ttf", "/system/fonts/RobotoStatic-Regular.ttf", "/system/fonts/NotoSans-Regular.ttf", "/system/fonts/DroidSans.ttf",
                          "C:\\Windows\\Fonts\\segoeui.ttf", "C:\\Windows\\Fonts\\arial.ttf", "C:\\Windows\\Fonts\\tahoma.ttf",
                          "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf", "/usr/share/fonts/TTF/DejaVuSans.ttf", "/usr/share/fonts/truetype/liberation/LiberationSans-Regular.ttf",
                          "/usr/share/fonts/liberation-sans/LiberationSans-Regular.ttf", "/usr/share/fonts/truetype/noto/NotoSans-Regular.ttf"})
        if (load(p)) return true;
#if !defined(_WIN32)
    for (const char* dir : {"/system/fonts", "/usr/share/fonts/truetype", "/usr/share/fonts/TTF"}) if (DIR* d = opendir(dir)) {   // whatever has Russian letters
        std::vector<std::string> names;
        while (const dirent* e = readdir(d)) { const std::string n = e->d_name; if (n.size() > 4 && n.substr(n.size() - 4) == ".ttf") names.push_back(n); }
        closedir(d);
        std::sort(names.begin(), names.end());
        for (const std::string& n : names) if (load(std::string(dir) + "/" + n)) return true;
    }
#endif
    data_.clear();
    return false;
}

int Font::index(uint32_t code) const {
    if (cmapFormat_ == 12) {
        const uint32_t n = std::min(u32(cmap_ + 12), 100000u);
        for (uint32_t i = 0; i < n; ++i) { const size_t g = cmap_ + 16 + size_t(i) * 12; if (code >= u32(g) && code <= u32(g + 4)) return int(u32(g + 8) + code - u32(g)); }
        return 0;
    }
    if (code > 0xFFFF) return 0;
    const size_t n = u16(cmap_ + 6);   // twice the number of segments
    for (size_t i = 0; i < n; i += 2) {
        const uint32_t end = u16(cmap_ + 14 + i), start = u16(cmap_ + 16 + n + i);
        if (code > end) continue;
        if (code < start) return 0;
        const uint32_t delta = u16(cmap_ + 16 + 2 * n + i); const size_t at = cmap_ + 16 + 3 * n + i; const uint32_t off = u16(at);
        if (!off) return int((code + delta) & 0xFFFF);
        const uint32_t g = u16(at + off + 2 * (code - start));
        return g ? int((g + delta) & 0xFFFF) : 0;
    }
    return 0;
}

void Font::outline(int glyph, float a, float b, float c, float d, float e, float f, std::vector<std::vector<Point>>& out, int depth) const {
    if (glyph < 0 || glyph >= glyphs_ || depth > 5) return;
    const size_t g = size_t(glyph), from = longLoca_ ? u32(loca_ + g * 4) : u16(loca_ + g * 2) * 2, to = longLoca_ ? u32(loca_ + g * 4 + 4) : u16(loca_ + g * 2 + 2) * 2;
    if (to <= from) return;
    size_t p = glyf_ + from;
    const int contours = s16(p);
    p += 10;
    if (contours < 0) {   // put together from others
        for (uint32_t flags = 0x20; flags & 0x20;) {
            flags = u16(p); const int part = int(u16(p + 2)); p += 4;
            float dx, dy, m[4] = {1, 0, 0, 1};
            if (flags & 1) { dx = float(s16(p)); dy = float(s16(p + 2)); p += 4; } else { dx = float(int8_t(u8(p))); dy = float(int8_t(u8(p + 1))); p += 2; }
            if (!(flags & 2)) dx = dy = 0;
            auto fixed = [&] { const float v = float(s16(p)) / 16384; p += 2; return v; };
            if (flags & 8) m[0] = m[3] = fixed(); else if (flags & 0x40) { m[0] = fixed(); m[3] = fixed(); } else if (flags & 0x80) for (float& v : m) v = fixed();
            outline(part, a * m[0] + c * m[1], b * m[0] + d * m[1], a * m[2] + c * m[3], b * m[2] + d * m[3], a * dx + c * dy + e, b * dx + d * dy + f, out, depth + 1);
            if (p >= data_.size()) return;
        }
        return;
    }
    const size_t ends = p; p += size_t(contours) * 2;
    const int points = contours ? int(u16(ends + size_t(contours - 1) * 2)) + 1 : 0;
    p += 2 + u16(p);
    std::vector<uint8_t> flags;
    while (int(flags.size()) < points && p < data_.size()) { const uint8_t v = uint8_t(u8(p++)); flags.push_back(v); if (v & 8) for (uint32_t n = u8(p++); n > 0 && int(flags.size()) < points; --n) flags.push_back(v); }
    if (int(flags.size()) < points) return;
    std::vector<Point> all(static_cast<size_t>(points));
    for (int axis = 0; axis < 2; ++axis) {
        const uint8_t small = axis ? 4 : 2, same = axis ? 32 : 16;
        int v = 0;
        for (size_t i = 0; i < all.size(); ++i) {
            if (flags[i] & small) { const int k = int(u8(p++)); v += flags[i] & same ? k : -k; } else if (!(flags[i] & same)) { v += s16(p); p += 2; }
            (axis ? all[i].y : all[i].x) = float(v);
        }
    }
    size_t first = 0;
    for (int k = 0; k < contours; ++k) {
        const size_t last = u16(ends + size_t(k) * 2);
        if (last >= all.size() || last < first) return;
        std::vector<Point> line;
        for (size_t i = first; i <= last; ++i) line.push_back({a * all[i].x + c * all[i].y + e, b * all[i].x + d * all[i].y + f, (flags[i] & 1) != 0});
        out.push_back(std::move(line));
        first = last + 1;
    }
}

const Font::Glyph& Font::glyph(uint32_t code, int px) {
    const uint64_t key = uint64_t(px) << 32 | code;
    if (const auto it = known_.find(key); it != known_.end()) return it->second;
    Glyph g{};
    if (data_.empty()) { g.step = float(px) * 0.5f; return known_[key] = g; }
    const int id = index(code);
    const float s = float(px) / float(unitsPerEm_);
    g.step = float(u16(hmtx_ + size_t(std::min(id, metrics_ - 1)) * 4)) * s;
    std::vector<std::vector<Point>> shape;
    outline(id, s, 0, 0, -s, 0, 0, shape, 0);
    // curves to short lines
    struct Edge { float x0, y0, x1, y1; int way; };
    std::vector<Edge> edges;
    float lo[2] = {1e9f, 1e9f}, hi[2] = {-1e9f, -1e9f};
    for (const auto& l : shape) {
        const size_t n = l.size();
        if (n < 2) continue;
        Point pen = l[0].on ? l[0] : l[n - 1].on ? l[n - 1] : Point{(l[0].x + l[n - 1].x) / 2, (l[0].y + l[n - 1].y) / 2, true};
        const Point start = pen;
        auto to = [&](float x, float y) {
            lo[0] = std::min({lo[0], pen.x, x}); hi[0] = std::max({hi[0], pen.x, x}); lo[1] = std::min({lo[1], pen.y, y}); hi[1] = std::max({hi[1], pen.y, y});
            if (pen.y < y) edges.push_back({pen.x, pen.y, x, y, 1}); else if (pen.y > y) edges.push_back({x, y, pen.x, pen.y, -1});
            pen.x = x; pen.y = y;
        };
        auto curve = [&](Point c, Point e) { const Point b = pen; for (int i = 1; i <= 8; ++i) { const float t = float(i) / 8, u = 1 - t; to(u * u * b.x + 2 * u * t * c.x + t * t * e.x, u * u * b.y + 2 * u * t * c.y + t * t * e.y); } };
        bool have = false; Point bend{};
        for (size_t i = l[0].on ? 1 : 0; i < n; ++i) {
            const Point q = l[i];
            if (q.on) { if (have) curve(bend, q); else to(q.x, q.y); have = false; }
            else { if (have) curve(bend, {(bend.x + q.x) / 2, (bend.y + q.y) / 2, true}); bend = q; have = true; }
        }
        if (have) curve(bend, start); else to(start.x, start.y);
    }
    if (edges.empty()) return known_[key] = g;
    const int x0 = int(std::floor(lo[0])) - 1, y0 = int(std::floor(lo[1])) - 1, w = int(std::ceil(hi[0])) + 1 - x0, h = int(std::ceil(hi[1])) + 1 - y0;
    if (x_ + w + 1 > size_) { x_ = 1; y_ += row_ + 1; row_ = 0; }
    if (x_ + w + 1 > size_ || y_ + h + 1 > size_) return known_[key] = g;   // full: a gap instead of a letter
    // 8 lines a dot, how much of a dot is covered along each of them exactly
    constexpr int kLines = 8;
    std::vector<float> row(static_cast<size_t>(w));
    std::vector<std::pair<float, int>> hits;
    for (int y = 0; y < h; ++y) {
        std::fill(row.begin(), row.end(), 0.0f);
        for (int k = 0; k < kLines; ++k) {
            const float at = float(y + y0) + (float(k) + 0.5f) / kLines;
            hits.clear();
            for (const Edge& e : edges) if (at >= e.y0 && at < e.y1) hits.push_back({e.x0 + (e.x1 - e.x0) * (at - e.y0) / (e.y1 - e.y0) - float(x0), e.way});
            std::sort(hits.begin(), hits.end());
            int inside = 0;
            for (size_t i = 0; i + 1 < hits.size(); ++i) {
                inside += hits[i].second;
                if (!inside) continue;
                const float a = hits[i].first, b = hits[i + 1].first;
                for (int x = std::max(0, int(a)); x < w && float(x) < b; ++x) row[size_t(x)] += std::max(0.0f, std::min(b, float(x + 1)) - std::max(a, float(x))) / kLines;
            }
        }
        for (int x = 0; x < w; ++x) atlas_[size_t(y_ + y) * size_t(size_) + size_t(x_ + x)] = uint8_t(std::min(1.0f, row[size_t(x)]) * 255 + 0.5f);
    }
    const float t = 1 / float(size_);
    g = {float(x0), float(y0), float(x0 + w), float(y0 + h), float(x_) * t, float(y_) * t, float(x_ + w) * t, float(y_ + h) * t, g.step, true};
    x_ += w + 1; row_ = std::max(row_, h); ++version_;
    return known_[key] = g;
}

uint32_t Font::next(const char*& s) {
    const uint8_t a = uint8_t(*s++);
    if (a < 0x80) return a;
    const int more = a >= 0xF0 ? 3 : a >= 0xE0 ? 2 : 1;
    uint32_t c = a & (0x3Fu >> more);
    for (int i = 0; i < more && *s; ++i) c = c << 6 | (uint8_t(*s++) & 0x3F);
    return c;
}
float Font::width(const std::string& t, int px) {
    float w = 0;
    for (const char* s = t.c_str(); *s;) w += glyph(next(s), px).step;
    return w;
}

}  // namespace app
