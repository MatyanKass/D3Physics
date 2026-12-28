// "D3MO", version, then everything in order, little endian as all the machines we run on.
#include <cstring>

#include "models.h"

namespace models {

namespace {
constexpr uint32_t kMagic = 0x4F4D3344, kVersion = 1;
struct Writer {
    std::vector<uint8_t> b;
    void raw(const void* p, size_t n) { const uint8_t* c = static_cast<const uint8_t*>(p); b.insert(b.end(), c, c + n); }
    void u(uint32_t v) { raw(&v, 4); }
    void s(const std::string& v) { u(uint32_t(v.size())); raw(v.data(), v.size()); }
    template <class T> void list(const std::vector<T>& v) { u(uint32_t(v.size())); raw(v.data(), v.size() * sizeof(T)); }
};
struct Reader {
    const uint8_t* p; size_t left; bool ok = true;
    void raw(void* o, size_t n) { if (n > left) { ok = false; std::memset(o, 0, n); return; } if (n) std::memcpy(o, p, n); p += n; left -= n; }
    uint32_t u() { uint32_t v = 0; raw(&v, 4); return v; }
    uint32_t count(size_t each) { const uint32_t n = u(); if (size_t(n) * each > left) { ok = false; return 0; } return n; }
    std::string s() { std::string v(count(1), ' '); raw(v.data(), v.size()); return v; }
    template <class T> void list(std::vector<T>& v) { v.resize(count(sizeof(T))); raw(v.data(), v.size() * sizeof(T)); }
};
}  // namespace

std::vector<uint8_t> save(const Library& l) {
    Writer w; w.u(kMagic); w.u(kVersion); w.u(uint32_t(l.models.size()));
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
    return w.b;
}

bool load(Library& out, const uint8_t* bytes, size_t size) {
    Reader r{bytes, size}; Library l;
    if (r.u() != kMagic || r.u() != kVersion) return false;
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
    if (!r.ok || r.left) return false;
    out = std::move(l);
    return true;
}

}  // namespace models
