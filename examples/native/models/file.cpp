// "D3MO", version, size of the plain stream, tables, coded stream. The plain stream is everything in order, little endian as all the machines we run on.
// It is coded byte by byte with a static range ANS (J. Duda, "Asymmetric numeral systems", arXiv:1311.2540; own code): each kind of byte (Kind) has its
// own table of 4096 slots, positions and indices are stored as steps from the one before. Whole numbers only; one look into a table a byte.
#include <algorithm>
#include <cstring>

#include "models.h"

namespace models {

namespace {
constexpr uint32_t kMagic = 0x4F4D3344, kVersion = kFileVersion, kSlots = 4096, kLow = 1u << 23, kMaxPlain = 64u << 20;
// Kinds of byte: plain; a texture's four channels; a normal's three and the free number; then for each 16 bit field (x, y, z, ao, u, v, index)
// the high byte and the low byte, apart for steps below 256 and above.
enum Kind { kPlain, kTexel, kNormal = 5, kField = 9, kFields = 7, kKinds = kField + kFields * 3 };
uint16_t zig(int a, int b) { const int16_t d = int16_t(uint16_t(a - b)); return uint16_t((uint16_t(d) << 1) ^ uint16_t(d < 0 ? 0xFFFF : 0)); }
int16_t zag(uint16_t v, int b) { return int16_t(uint16_t(((v >> 1) ^ ((v & 1) ? 0xFFFF : 0)) + b)); }

struct Writer {
    std::vector<uint8_t> b, kinds;
    void put(uint8_t v, int kind) { b.push_back(v); kinds.push_back(uint8_t(kind)); }
    void raw(const void* p, size_t n) { const uint8_t* c = static_cast<const uint8_t*>(p); for (size_t i = 0; i < n; ++i) put(c[i], kPlain); }
    void u(uint32_t v) { raw(&v, 4); }
    void s(const std::string& v) { u(uint32_t(v.size())); raw(v.data(), v.size()); }
    void step(int now, int last, int field) { const uint16_t z = zig(now, last); const int k = kField + field * 3; put(uint8_t(z >> 8), k); put(uint8_t(z), k + (z < 256 ? 1 : 2)); }
    template <class T> void list(const std::vector<T>& v) { u(uint32_t(v.size())); raw(v.data(), v.size() * sizeof(T)); }
    void list(const std::vector<Vertex>& v) {
        u(uint32_t(v.size())); Vertex a{};
        for (const Vertex& x : v) {
            for (int i = 0; i < 3; ++i) step(x.p[i], a.p[i], i);
            step(x.ao, a.ao, 3); step(x.uv[0], a.uv[0], 4); step(x.uv[1], a.uv[1], 5);
            for (int i = 0; i < 4; ++i) put(uint8_t(x.n[i] - a.n[i]), kNormal + i);
            a = x;
        }
    }
    void list(const std::vector<uint16_t>& v) { u(uint32_t(v.size())); int a = 0; for (uint16_t x : v) { step(x, a, 6); a = x; } }
    void list(const std::vector<uint8_t>& v) { u(uint32_t(v.size())); for (size_t i = 0; i < v.size(); ++i) put(uint8_t(v[i] - (i < 4 ? 0 : v[i - 4])), kTexel + int(i & 3)); }

    std::vector<uint8_t> coded() const {
        std::vector<uint32_t> f(size_t(kKinds) * 256), start(f.size());
        for (size_t i = 0; i < b.size(); ++i) ++f[size_t(kinds[i]) * 256 + b[i]];
        std::vector<uint8_t> o;
        const auto out = [&](uint32_t v, int bytes) { for (int i = 0; i < bytes; ++i) o.push_back(uint8_t(v >> (8 * i))); };
        out(kMagic, 4); out(kVersion, 4); out(uint32_t(b.size()), 4);
        for (int k = 0; k < kKinds; ++k) {
            uint32_t* n = &f[size_t(k) * 256]; uint64_t all = 0; uint32_t sum = 0, used = 0;
            for (int i = 0; i < 256; ++i) all += n[i];
            for (int i = 0; i < 256; ++i) if (n[i]) { n[i] = std::max(1u, uint32_t(uint64_t(n[i]) * kSlots / all)); sum += n[i]; ++used; }
            while (used && sum != kSlots) { uint32_t* top = std::max_element(n, n + 256); if (sum < kSlots) { *top += kSlots - sum; sum = kSlots; } else { --*top; --sum; } }
            out(used, 2); uint32_t at = 0;
            for (int i = 0; i < 256; ++i) if (n[i]) { out(uint32_t(i), 1); out(n[i], 2); start[size_t(k) * 256 + size_t(i)] = at; at += n[i]; }
        }
        std::vector<uint8_t> back; uint32_t x = kLow;     // the last byte first, so that reading goes forwards
        for (size_t i = b.size(); i-- > 0;) {
            const size_t k = size_t(kinds[i]) * 256 + b[i]; const uint32_t n = f[k];
            while (x >= ((kLow / kSlots) << 8) * n) { back.push_back(uint8_t(x)); x >>= 8; }
            x = (x / n) * kSlots + x % n + start[k];
        }
        out(x, 4); o.insert(o.end(), back.rbegin(), back.rend());
        return o;
    }
};
struct Reader {
    struct Slot { uint16_t size, offset; uint8_t byte; };
    const uint8_t* p; const uint8_t* end; size_t left = 0; bool ok = true; uint32_t x = kLow; std::vector<Slot> slots;   // left: plain bytes to come
    Reader(const uint8_t* bytes, size_t size) : p(bytes), end(bytes + size), slots(size_t(kKinds) * kSlots) {
        if (in(4) != kMagic || in(4) != kVersion) ok = false;
        left = in(4); if (left > kMaxPlain) ok = false;
        for (size_t k = 0; ok && k < kKinds; ++k) {
            uint32_t at = 0;
            for (uint32_t used = in(2); ok && used > 0; --used) {
                const uint8_t v = uint8_t(in(1)); const uint32_t n = in(2);
                if (n == 0 || at + n > kSlots) { ok = false; break; }
                for (uint32_t i = 0; i < n; ++i) slots[k * kSlots + at + i] = {uint16_t(n), uint16_t(i), v};
                at += n;
            }
            if (at != 0 && at != kSlots) ok = false;
        }
        x = in(4); if (x < kLow || x >= kLow << 8) ok = false;
        if (!ok) left = 0;
    }
    uint32_t in(int bytes) { uint32_t v = 0; if (end - p < bytes) { ok = false; return 0; } for (int i = 0; i < bytes; ++i) v |= uint32_t(*p++) << (8 * i); return v; }
    uint8_t get(int kind) {
        if (!ok || left == 0) { ok = false; return 0; }
        const Slot& s = slots[size_t(kind) * kSlots + (x & (kSlots - 1))];
        x = s.size * (x / kSlots) + s.offset; --left;
        while (x < kLow) { if (p == end || s.size == 0) { ok = false; return 0; } x = x << 8 | *p++; }
        return s.byte;
    }
    bool done() const { return ok && left == 0 && p == end && x == kLow; }
    void raw(void* o, size_t n) { uint8_t* c = static_cast<uint8_t*>(o); if (n > left) { ok = false; std::memset(o, 0, n); return; } for (size_t i = 0; i < n; ++i) c[i] = get(kPlain); }
    uint32_t u() { uint32_t v = 0; raw(&v, 4); return v; }
    uint32_t count(size_t each) { const uint32_t n = u(); if (size_t(n) * each > left) { ok = false; return 0; } return n; }
    std::string s() { std::string v(count(1), ' '); raw(v.data(), v.size()); return v; }
    int16_t step(int last, int field) { const int k = kField + field * 3; const uint32_t hi = get(k), lo = get(k + (hi ? 2 : 1)); return zag(uint16_t(hi << 8 | lo), last); }
    template <class T> void list(std::vector<T>& v) { v.resize(count(sizeof(T))); raw(v.data(), v.size() * sizeof(T)); }
    void list(std::vector<Vertex>& v) {
        v.resize(count(16)); Vertex a{};
        for (Vertex& x1 : v) {
            for (int i = 0; i < 3; ++i) a.p[i] = step(a.p[i], i);
            a.ao = step(a.ao, 3); a.uv[0] = step(a.uv[0], 4); a.uv[1] = step(a.uv[1], 5);
            for (int i = 0; i < 4; ++i) a.n[i] = int8_t(uint8_t(a.n[i] + get(kNormal + i)));
            x1 = a;
        }
    }
    void list(std::vector<uint16_t>& v) { v.resize(count(2)); int a = 0; for (uint16_t& i : v) { i = uint16_t(step(a, 6)); a = i; } }
    void list(std::vector<uint8_t>& v) { v.resize(count(1)); for (size_t i = 0; i < v.size(); ++i) v[i] = uint8_t(get(kTexel + int(i & 3)) + (i < 4 ? 0 : v[i - 4])); }
};
}  // namespace

std::vector<uint8_t> save(const Library& l) {
    Writer w; w.u(uint32_t(l.models.size()));
    for (const Model& m : l.models) {
        w.s(m.name); w.raw(m.paint, 12); w.list(m.vertices); w.list(m.indices); w.u(uint32_t(m.hulls.size()));
        for (const Hull& h : m.hulls) w.list(h.points);
        w.u(uint32_t(m.parts.size()));
        for (const Part& p : m.parts) {
            w.s(p.name); w.u(p.kind); w.raw(p.pivot, 12); w.raw(p.turn, 16); w.raw(p.centre, 12); w.raw(&p.scale, 4); w.raw(p.lo, 12); w.raw(p.hi, 12); w.list(p.places);
            w.u(uint32_t(p.lods.size()));
            for (const Lod& d : p.lods) { w.u(d.firstVertex); w.u(d.vertices); w.raw(&d.error, 4); w.u(uint32_t(d.ranges.size())); for (const Range& r : d.ranges) { w.u(uint32_t(r.material)); w.u(r.first); w.u(r.count); } }
        }
    }
    w.u(uint32_t(l.textures.size()));
    for (const Texture& t : l.textures) { w.u(uint32_t(t.id)); w.u(uint32_t(t.width)); w.u(uint32_t(t.height)); w.list(std::vector<uint8_t>(t.bytes.begin(), t.bytes.begin() + t.width * t.height * 4)); }
    return w.coded();
}

bool load(Library& out, const uint8_t* bytes, size_t size) {
    Reader r(bytes, size); Library l;
    if (!r.ok) return false;
    const uint32_t n = r.count(16);
    for (uint32_t i = 0; i < n && r.ok; ++i) {
        Model m; m.name = r.s(); r.raw(m.paint, 12); r.list(m.vertices); r.list(m.indices);
        m.hulls.resize(r.count(4)); for (Hull& h : m.hulls) r.list(h.points);
        m.parts.resize(r.count(60));
        for (Part& p : m.parts) {
            p.name = r.s(); const uint32_t kind = r.u(); if (kind > Part::Cabin) return false; p.kind = Part::Kind(kind); r.raw(p.pivot, 12); r.raw(p.turn, 16); r.raw(p.centre, 12); r.raw(&p.scale, 4); r.raw(p.lo, 12); r.raw(p.hi, 12); r.list(p.places);
            p.lods.resize(r.count(16));
            for (Lod& d : p.lods) {
                d.firstVertex = r.u(); d.vertices = r.u(); r.raw(&d.error, 4); d.ranges.resize(r.count(12));
                for (Range& g : d.ranges) {
                    const uint32_t mat = r.u(); g.first = r.u(); g.count = r.u();
                    if (mat >= uint32_t(MaterialId::Count) || uint64_t(g.first) + g.count > m.indices.size() || g.count % 3) return false;
                    g.material = MaterialId(mat);
                    for (uint32_t k = g.first; k < g.first + g.count; ++k) if (m.indices[k] >= d.vertices) return false;
                }
                if (uint64_t(d.firstVertex) + d.vertices > m.vertices.size()) return false;
            }
        }
        l.models.push_back(std::move(m));
    }
    const uint32_t pictures = r.count(16);
    for (uint32_t i = 0; i < pictures && r.ok; ++i) {
        Texture t; t.id = TextureId(r.u()); const uint32_t w = r.u(), h = r.u(); r.list(t.bytes);
        if (t.id >= TextureId::Count || w == 0 || w > 2048 || w != h || (w & (w - 1)) || t.bytes.size() != size_t(w) * h * 4) return false;
        t.width = int(w); t.height = int(h); addMips(t, true); l.textures.push_back(std::move(t));
    }
    if (!r.done()) return false;
    out = std::move(l);
    return true;
}

}  // namespace models
