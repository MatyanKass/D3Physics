// D3 Physics 3D: LiquidFilm, the surface of a Liquid on disk.
//
// file:  "D3LQ" version cell fps | frame | frame ...
// frame: "FRAM" size of the rest, checksum of the rest | origin, time, vertices, indices, extra
#include "d3/physics/d3/liquidfilm3d.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>

#include "liquid3d_impl.h"

namespace d3::phys::dim3 {

using namespace liq;

namespace liq {

constexpr uint32_t kFilmMagic = 0x514C3344u, kFrameMagic = 0x4D415246u, kStateMagic = 0x53514C44u;
constexpr size_t kHeadBytes = 16, kFrameHead = 20;
constexpr float kGrid = 512.0f, kSpeed = 256.0f, kThick = 2048.0f;

// FNV-1a over words of 8 bytes; quick enough for hundreds of MB
uint64_t checksum(const uint8_t* p, size_t n) {
    uint64_t h = 1469598103934665603ULL ^ uint64_t(n);
    for (; n >= 8; n -= 8, p += 8) { uint64_t v; std::memcpy(&v, p, 8); h = (h ^ v) * 1099511628211ULL; h ^= h >> 32; }
    for (; n > 0; --n, ++p) h = (h ^ *p) * 1099511628211ULL;
    return h ^ (h >> 29);
}

struct Pen {
    std::vector<uint8_t>& to;
    template <class T> void one(const T& v) { const size_t n = to.size(); to.resize(n + sizeof(T)); std::memcpy(&to[n], &v, sizeof(T)); }
    void raw(const void* p, size_t n) { const size_t o = to.size(); to.resize(o + n); if (n) std::memcpy(&to[o], p, n); }
    void small(uint32_t v) { while (v >= 128) { to.push_back(uint8_t(v | 128)); v >>= 7; } to.push_back(uint8_t(v)); }
    template <class T> void list(const std::vector<T>& v, size_t n) { one(uint64_t(n)); raw(v.data(), n * sizeof(T)); }
};
struct Eye {
    const uint8_t* p; const uint8_t* end; bool good = true;
    bool raw(void* to, size_t n) { if (size_t(end - p) < n) { good = false; std::memset(to, 0, n); return false; } if (n) std::memcpy(to, p, n); p += n; return true; }
    template <class T> T one() { T v{}; raw(&v, sizeof(T)); return v; }
    uint32_t small() {
        uint32_t v = 0;
        for (int s = 0; s < 35; s += 7) { if (p == end) break; const uint8_t b = *p++; v |= uint32_t(b & 127) << s; if (!(b & 128)) return v; }
        good = false;
        return 0;
    }
    template <class T> bool list(std::vector<T>& v, size_t most) {
        const uint64_t n = one<uint64_t>();
        if (!good || n > most || n * sizeof(T) > uint64_t(end - p)) { good = false; return false; }
        if (v.size() < n) v.resize(size_t(n));
        return raw(v.data(), size_t(n) * sizeof(T));
    }
};

int16_t round16(float v) { return int16_t(std::floor(clampf(v, -32767.0f, 32767.0f) + 0.5f)); }

// A direction in two numbers: the octahedron folded flat (Cigolle et al. 2014, "A survey of efficient representations for
// independent unit vectors").
void fold(Vec3 n, int16_t out[2]) {
    const float s = 1.0f / maxf(std::fabs(n.x) + std::fabs(n.y) + std::fabs(n.z), 1e-9f);
    float a = n.x * s, b = n.z * s;
    if (n.y < 0) { const float c = (1 - std::fabs(b)) * (a < 0 ? -1.0f : 1.0f); b = (1 - std::fabs(a)) * (b < 0 ? -1.0f : 1.0f); a = c; }
    out[0] = round16(a * 32767); out[1] = round16(b * 32767);
}
Vec3 unfold(const int16_t in[2]) {
    float a = float(in[0]) / 32767, b = float(in[1]) / 32767;
    const float y = 1 - std::fabs(a) - std::fabs(b);
    if (y < 0) { const float c = (1 - std::fabs(b)) * (a < 0 ? -1.0f : 1.0f); b = (1 - std::fabs(a)) * (b < 0 ? -1.0f : 1.0f); a = c; }
    const Vec3 v{a, y, b};
    return v * (1.0f / maxf(length(v), 1e-9f));
}

void writeMesh(const LiquidMesh& m, float cell, std::vector<uint8_t>& out) {
    Pen o{out};
    const size_t n = m.vertices.size() / LiquidMesh::kFloats;
    o.one(m.origin.x); o.one(m.origin.y); o.one(m.origin.z); o.one(m.time);
    o.one(uint32_t(n)); o.one(uint32_t(m.indices.size()));
    const float scale = kGrid / cell;
    for (size_t v = 0; v < n; ++v) {
        const float* f = &m.vertices[v * LiquidMesh::kFloats];
        uint64_t p = 0;
        for (int a = 0; a < 3; ++a) p |= uint64_t(std::clamp(int64_t(f[a] * scale + 1024.5f), int64_t(0), int64_t(0x1FFFFF))) << (21 * a);  // 2 cells below 0
        o.one(p);
        int16_t t[6];
        fold({f[3], f[4], f[5]}, t);
        for (int a = 0; a < 3; ++a) t[2 + a] = round16(f[6 + a] * kSpeed);
        t[5] = round16(f[9] / cell * kThick);
        o.raw(t, sizeof t);
    }
    int32_t last = 0;
    for (uint32_t i : m.indices) {  // steps between neighbours are small
        const int32_t d = int32_t(i) - last;
        o.small((uint32_t(d) << 1) ^ uint32_t(d >> 31));
        last = int32_t(i);
    }
}
bool readMesh(Eye& in, float cell, LiquidMesh& m) {
    m.origin.x = in.one<double>(); m.origin.y = in.one<double>(); m.origin.z = in.one<double>(); m.time = in.one<double>();
    const uint32_t n = in.one<uint32_t>(), k = in.one<uint32_t>();
    if (!in.good || uint64_t(n) * 20 + k > uint64_t(in.end - in.p)) return false;
    m.vertices.resize(size_t(n) * LiquidMesh::kFloats);
    m.indices.resize(k);
    for (uint32_t v = 0; v < n; ++v) {
        float* f = &m.vertices[size_t(v) * LiquidMesh::kFloats];
        const uint64_t p = in.one<uint64_t>();
        int16_t t[6];
        in.raw(t, sizeof t);
        for (int a = 0; a < 3; ++a) { f[a] = (float((p >> (21 * a)) & 0x1FFFFF) - 1024.0f) * (cell / kGrid); f[6 + a] = float(t[2 + a]) / kSpeed; }
        const Vec3 q = unfold(t);
        f[3] = q.x; f[4] = q.y; f[5] = q.z;
        f[9] = float(t[5]) * cell / kThick;
    }
    int32_t last = 0;
    for (uint32_t& i : m.indices) {
        const uint32_t z = in.small();
        last += int32_t(z >> 1) ^ -int32_t(z & 1);
        if (last < 0 || uint32_t(last) >= n) return false;
        i = uint32_t(last);
    }
    return in.good;
}

bool seekTo(std::FILE* f, int64_t at) {
#if defined(_WIN32)
    return _fseeki64(f, at, SEEK_SET) == 0;
#else
    return fseeko(f, off_t(at), SEEK_SET) == 0;
#endif
}

struct FrameAt { int64_t at; uint32_t size; };
// The frames that are whole, going by their sizes.
bool findFrames(std::FILE* f, float& cell, float& fps, std::vector<FrameAt>& frames, int64_t& end) {
    uint8_t head[kHeadBytes];
    frames.clear();
    if (std::fseek(f, 0, SEEK_END) != 0) return false;
#if defined(_WIN32)
    const int64_t size = _ftelli64(f);
#else
    const int64_t size = int64_t(ftello(f));
#endif
    if (!seekTo(f, 0) || std::fread(head, 1, sizeof head, f) != sizeof head) return false;
    Eye e{head, head + sizeof head};
    if (e.one<uint32_t>() != kFilmMagic || e.one<uint32_t>() != kLiquidFilmVersion) return false;
    cell = e.one<float>(); fps = e.one<float>();
    if (!(cell > 0) || !(fps > 0) || !std::isfinite(cell) || !std::isfinite(fps)) return false;
    end = int64_t(kHeadBytes);
    for (;;) {
        uint8_t h[kFrameHead];
        if (end + int64_t(sizeof h) > size || !seekTo(f, end) || std::fread(h, 1, sizeof h, f) != sizeof h) break;
        Eye q{h, h + sizeof h};
        if (q.one<uint32_t>() != kFrameMagic) break;
        const uint64_t n = q.one<uint64_t>();
        if (n > 0xFFFFFFFFu || end + int64_t(sizeof h) + int64_t(n) > size) break;
        frames.push_back({end, uint32_t(n)});
        end += int64_t(sizeof h) + int64_t(n);
    }
    return true;
}

}  // namespace liq

// ---------------------------------------------------------------- the whole state, for a break

void Liquid::Data::pack(std::vector<uint8_t>& out) const {
    Pen o{out};
    o.one(uint32_t(kStateMagic)); o.one(uint32_t(kLiquidFilmVersion));
    o.one(int32_t(nx)); o.one(int32_t(ny)); o.one(int32_t(nz)); o.one(h);
    o.one(desc.origin.x); o.one(desc.origin.y); o.one(desc.origin.z);
    o.one(time); o.one(steps); o.one(seeds); o.one(int32_t(band)); o.one(ledger); o.one(lastDt); o.one(lastSub);
    o.list(grains, size_t(count));
    o.list(rowOn, rowOn.size());
    // cells of the rows with something in them
    for (size_t r = 0; r < rowOn.size(); ++r) {
        if (!rowOn[r]) continue;
        const size_t c = r * size_t(sx), n = size_t(sx);
        for (const auto* v : {&vel[0], &vel[1], &vel[2], &drift[0], &drift[1], &drift[2], &press, &fill}) o.raw(v->data() + c, n * 4);
        o.raw(&deep[c], n);
    }
}
bool Liquid::Data::unpack(const uint8_t* p, size_t size) {
    Eye e{p, p + size};
    if (e.one<uint32_t>() != kStateMagic || e.one<uint32_t>() != kLiquidFilmVersion) return false;
    if (e.one<int32_t>() != nx || e.one<int32_t>() != ny || e.one<int32_t>() != nz || e.one<float>() != h) return false;
    DVec3 o;
    o.x = e.one<double>(); o.y = e.one<double>(); o.z = e.one<double>();
    if (o.x != desc.origin.x || o.y != desc.origin.y || o.z != desc.origin.z) { desc.origin = o; bakeGround(); }
    time = e.one<double>(); steps = e.one<uint64_t>(); seeds = e.one<uint32_t>(); band = e.one<int32_t>(); ledger = e.one<int64_t>();
    lastDt = e.one<float>(); lastSub = e.one<float>();
    const uint8_t* at0 = e.p;
    const uint64_t n = e.one<uint64_t>();
    e.p = at0;
    if (!e.list(grains, size_t(desc.maxParticles) * 2)) return false;
    count = int32_t(n);
    if (!e.list(rowOn, rowOn.size())) return false;
    for (auto* v : {&vel[0], &vel[1], &vel[2], &drift[0], &drift[1], &drift[2], &press, &fill, &wet, &gap}) std::fill(v->begin(), v->end(), 0.0f);
    for (auto& q : pair) std::fill(q.begin(), q.end(), 0.0f);
    std::fill(deep.begin(), deep.end(), uint8_t(0));
    std::fill(dist.begin(), dist.end(), uint8_t(0));
    for (size_t r = 0; r < rowOn.size(); ++r) {
        if (!rowOn[r]) continue;
        const size_t c = r * size_t(sx), m = size_t(sx);
        for (auto* v : {&vel[0], &vel[1], &vel[2], &drift[0], &drift[1], &drift[2], &press, &fill}) e.raw(v->data() + c, m * 4);
        e.raw(&deep[c], m);
    }
    for (int32_t a = 0; a < count; ++a) {  // a damaged file must not write outside the grid
        const Grain& g = grains[size_t(a)];
        if (!(g.x >= 1 && g.y >= 1 && g.z >= 1 && g.x < float(sx - 1) && g.y < float(sy - 1) && g.z < float(sz - 1))) { count = 0; return false; }
    }
    keyed = false;
    before.clear();
    room = roomStatic;
    full = fullStatic;
    for (int a = 0; a < 3; ++a) open[a] = openStatic[a];
    for (uint8_t& v : nearby) v &= 1;
    stats.particles = count;
    return e.good;
}
void Liquid::saveState(std::vector<uint8_t>& out) const { out.clear(); d_->pack(out); }
bool Liquid::loadState(const std::vector<uint8_t>& in) { return d_->unpack(in.data(), in.size()); }

// ---------------------------------------------------------------- writing

struct LiquidFilmMaker::Data {
    std::FILE* file = nullptr;
    std::string path, error;
    float cell = 0.125f;
    int frames = 0;
    int64_t end = 0;
    bool good = true;
    LiquidMesh mesh;
    std::vector<uint8_t> block;
    ~Data() { if (file) std::fclose(file); }
    bool fail(const char* what) { error = what; good = false; return false; }
};

LiquidFilmMaker::LiquidFilmMaker() : d_(std::make_unique<Data>()) {}
LiquidFilmMaker::~LiquidFilmMaker() = default;
int LiquidFilmMaker::frames() const { return d_->frames; }
int64_t LiquidFilmMaker::bytes() const { return d_->end; }
const std::string& LiquidFilmMaker::error() const { return d_->error; }

bool LiquidFilmMaker::open(const std::string& path, const Liquid& liquid, float fps) {
    d_ = std::make_unique<Data>();
    Data& d = *d_;
    if (!(fps > 0) || !std::isfinite(fps)) return d.fail("frames per second must be positive");
    d.path = path;
    d.cell = liquid.desc().cell;
    d.file = std::fopen(path.c_str(), "wb");
    if (!d.file) return d.fail("cannot write the file");
    std::vector<uint8_t> h;
    Pen o{h};
    o.one(uint32_t(kFilmMagic)); o.one(uint32_t(kLiquidFilmVersion)); o.one(d.cell); o.one(fps);
    if (std::fwrite(h.data(), 1, h.size(), d.file) != h.size()) return d.fail("disk full");
    d.end = int64_t(h.size());
    return true;
}

bool LiquidFilmMaker::add(Liquid& liquid, const std::vector<uint8_t>& extra) {
    Data& d = *d_;
    if (!d.file || !d.good) return false;
    liquid.surface(d.mesh);
    d.block.assign(kFrameHead, 0);
    writeMesh(d.mesh, d.cell, d.block);
    Pen o{d.block};
    o.list(extra, extra.size());
    const uint64_t n = d.block.size() - kFrameHead;
    if (n > 0xFFFFFFFFu) return d.fail("a frame is larger than 4 GB");
    const uint64_t sum = checksum(d.block.data() + kFrameHead, size_t(n));
    const uint32_t magic = kFrameMagic;
    std::memcpy(&d.block[0], &magic, 4); std::memcpy(&d.block[4], &n, 8); std::memcpy(&d.block[12], &sum, 8);
    if (std::fwrite(d.block.data(), 1, d.block.size(), d.file) != d.block.size()) return d.fail("disk full");
    d.end += int64_t(d.block.size());
    ++d.frames;
    return true;
}

bool LiquidFilmMaker::pause(const Liquid& liquid, const std::vector<uint8_t>& extra) {
    Data& d = *d_;
    if (!d.file || !d.good || std::fflush(d.file) != 0) return false;
    std::vector<uint8_t> s, all;
    liquid.saveState(s);
    Pen o{all};
    o.one(uint32_t(kStateMagic)); o.one(uint32_t(kLiquidFilmVersion)); o.one(int32_t(d.frames)); o.one(d.end);
    o.list(s, s.size());
    o.list(extra, extra.size());
    o.one(checksum(all.data(), all.size()));
    // first beside, then in place: a break in the middle leaves the old state
    const std::string path = d.path + ".state", fresh = path + ".new";
    std::FILE* f = std::fopen(fresh.c_str(), "wb");
    if (!f) { d.error = "cannot write the state"; return false; }
    const bool wrote = std::fwrite(all.data(), 1, all.size(), f) == all.size();
    if (std::fclose(f) != 0 || !wrote) { d.error = "disk full"; std::remove(fresh.c_str()); return false; }
#if defined(_WIN32)
    std::remove(path.c_str());
#endif
    if (std::rename(fresh.c_str(), path.c_str()) != 0) { d.error = "cannot write the state"; return false; }
    return true;
}

bool LiquidFilmMaker::resume(const std::string& path, Liquid& liquid, std::vector<uint8_t>* extra) {
    d_ = std::make_unique<Data>();
    Data& d = *d_;
    d.path = path;
    std::FILE* f = std::fopen((path + ".state").c_str(), "rb");
    if (!f) return d.fail("no state to go on from");
    std::vector<uint8_t> all;
    uint8_t part[65536];
    for (size_t n; (n = std::fread(part, 1, sizeof part, f)) > 0;) all.insert(all.end(), part, part + n);
    std::fclose(f);
    if (all.size() < 32) return d.fail("the state is damaged");
    uint64_t sum;
    std::memcpy(&sum, &all[all.size() - 8], 8);
    if (sum != checksum(all.data(), all.size() - 8)) return d.fail("the state is damaged");
    Eye e{all.data(), all.data() + all.size() - 8};
    if (e.one<uint32_t>() != kStateMagic || e.one<uint32_t>() != kLiquidFilmVersion) return d.fail("a state of another version");
    const int32_t frames = e.one<int32_t>();
    const int64_t end = e.one<int64_t>();
    std::vector<uint8_t> state, rest;
    if (!e.list(state, all.size()) || !e.list(rest, all.size())) return d.fail("the state is damaged");
    d.file = std::fopen(path.c_str(), "r+b");
    if (!d.file) return d.fail("the film is gone");
    std::vector<FrameAt> have;
    float fps;
    int64_t whole = 0;
    if (!findFrames(d.file, d.cell, fps, have, whole) || int(have.size()) < frames || whole < end) return d.fail("the film is shorter than its state says");
    if (d.cell != liquid.desc().cell || !liquid.loadState(state)) return d.fail("the state is of another liquid");
    // What lies behind is overwritten; a zero in place of the next frame's mark hides what is not.
    const uint32_t none = 0;
    if (!seekTo(d.file, end)) return d.fail("cannot write the file");
    if (whole > end && std::fwrite(&none, 4, 1, d.file) != 1) return d.fail("cannot write the file");
    if (!seekTo(d.file, end)) return d.fail("cannot write the file");
    d.frames = frames;
    d.end = end;
    if (extra) *extra = std::move(rest);
    return true;
}

bool LiquidFilmMaker::close() {
    Data& d = *d_;
    if (!d.file) return false;
    const bool closed = std::fclose(d.file) == 0;
    d.file = nullptr;
    return closed && d.good;
}

// ---------------------------------------------------------------- reading

struct LiquidFilm::Data {
    std::FILE* file = nullptr;
    std::string error;
    float cell = 0, fps = 0;
    std::vector<FrameAt> frames;
    std::vector<uint8_t> block;
    ~Data() { if (file) std::fclose(file); }
};

LiquidFilm::LiquidFilm() : d_(std::make_unique<Data>()) {}
LiquidFilm::~LiquidFilm() = default;
int LiquidFilm::frames() const { return int(d_->frames.size()); }
float LiquidFilm::framesPerSecond() const { return d_->fps; }
float LiquidFilm::cell() const { return d_->cell; }
const std::string& LiquidFilm::error() const { return d_->error; }

bool LiquidFilm::open(const std::string& path) {
    d_ = std::make_unique<Data>();
    d_->file = std::fopen(path.c_str(), "rb");
    if (!d_->file) { d_->error = "cannot open the file"; return false; }
    int64_t end;
    if (!findFrames(d_->file, d_->cell, d_->fps, d_->frames, end)) { d_->error = "not a liquid film of this version"; d_->frames.clear(); return false; }
    return true;
}

bool LiquidFilm::read(int frame, LiquidMesh& out, std::vector<uint8_t>* extra) {
    Data& d = *d_;
    if (!d.file || frame < 0 || frame >= int(d.frames.size())) { d.error = "no such frame"; return false; }
    const FrameAt f = d.frames[size_t(frame)];
    d.block.resize(kFrameHead + f.size);
    if (!seekTo(d.file, f.at) || std::fread(d.block.data(), 1, d.block.size(), d.file) != d.block.size()) { d.error = "cannot read the frame"; return false; }
    uint64_t sum;
    std::memcpy(&sum, &d.block[12], 8);
    if (sum != checksum(d.block.data() + kFrameHead, f.size)) { d.error = "the frame is damaged"; return false; }
    Eye e{d.block.data() + kFrameHead, d.block.data() + d.block.size()};
    std::vector<uint8_t> rest;
    if (!readMesh(e, d.cell, out) || !e.list(rest, f.size)) { d.error = "the frame is damaged"; return false; }
    if (extra) *extra = std::move(rest);
    return true;
}

bool LiquidFilm::at(double seconds, LiquidMesh& out) {
    if (d_->frames.empty()) return false;
    const double f = std::clamp(seconds * double(d_->fps), 0.0, double(d_->frames.size() - 1));
    const int near = int(f + 0.5);
    if (!read(near, out)) return false;
    const float dt = float((f - near) / double(d_->fps));
    for (size_t v = 0; v + LiquidMesh::kFloats <= out.vertices.size(); v += LiquidMesh::kFloats)
        for (size_t a = 0; a < 3; ++a) out.vertices[v + a] += dt * out.vertices[v + 6 + a];
    out.time += double(dt);
    return true;
}

}  // namespace d3::phys::dim3
