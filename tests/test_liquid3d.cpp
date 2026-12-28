// A body of liquid against formulas: hydrostatics, Airy, Ritter, solitary waves, Archimedes, a jet on a plate, exact volume.
#include <atomic>
#include <cinttypes>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <new>

#include "check.h"
#include "d3/core/jobs.h"
#include "d3/physics/d3/liquid3d.h"
#include "d3/physics/d3/liquidfilm3d.h"
#include "d3/physics/d3/world.h"

using namespace d3;
using namespace d3::phys::dim3;

static std::atomic<int64_t> g_news{0};
void* operator new(size_t n) { ++g_news; if (void* p = std::malloc(n ? n : 1)) return p; std::abort(); }
void operator delete(void* p) noexcept { std::free(p); }
void operator delete(void* p, size_t) noexcept { std::free(p); }

static const float kDt = 1 / 60.0f;
static const double kG = 9.81;

static LiquidDesc box(int nx, int ny, int nz, float cell = 0.125f) { LiquidDesc d; d.nx = nx; d.ny = ny; d.nz = nz; d.cell = cell; return d; }

// Height of the surface over column (i, k), m: water in the column, by its share of every cell.
static double heightAt(const Liquid& l, int i, int k) {
    double h = 0;
    for (int j = 0; j < l.desc().ny; ++j) h += std::min(1.0f, l.fillAt(i, j, k));
    return h * double(l.desc().cell);
}
static double meanHeight(const Liquid& l, int i) {
    double h = 0;
    for (int k = 0; k < l.desc().nz; ++k) h += heightAt(l, i, k);
    return h / l.desc().nz;
}

static void rest() {
    Liquid l(box(16, 16, 16));
    l.fill({0, 0, 0}, {2, 1.5, 2});
    const double e0 = l.kineticEnergy() + l.potentialEnergy(0);
    for (int i = 0; i < 300; ++i) l.step(kDt);
    for (int j : {0, 4, 8}) {
        const double p = double(l.pressureAt(8, j, 8)), want = 1000 * kG * (1.5 - (j + 0.5) * 0.125);
        CHECK(std::fabs(p - want) < 0.02 * 1000 * kG * 1.5, "pressure in layer %d: %g Pa, not %g", j, p, want);
    }
    CHECK(l.stats().maxSpeed < 0.03f, "still water moves with %g m/s", double(l.stats().maxSpeed));
    const double e1 = l.kineticEnergy() + l.potentialEnergy(0);
    CHECK(std::fabs(e1 / e0 - 1) < 0.003, "still water changed its energy by %g", e1 / e0 - 1);
}

static void standingWave() {
    // Half a wave of 4 m in a closed channel 2 m deep: omega^2 = g k tanh(k h).
    Liquid l(box(16, 24, 8));
    const double k = 6.283185307 / 4, h = 2;
    l.fill({0, 0, 0}, {2, 3, 1}, [&](const DVec3& p) { return p.y < h + 0.12 * std::cos(k * p.x); });
    const double want = 6.283185307 / std::sqrt(kG * k * std::tanh(k * h));
    double last = 0, first = 0, end = 0;
    int ups = 0;
    for (int s = 1; s < 400 && ups < 4; ++s) {
        l.step(kDt);
        double m = 0;
        for (int i = 0; i < 16; ++i) m += meanHeight(l, i) * std::cos(k * (i + 0.5) * 0.125);
        if (last < 0 && m >= 0) { const double t = s - m / (m - last); (ups++ == 0 ? first : end) = t; }
        last = m;
    }
    const double period = (end - first) / 60 / (ups - 1);
    CHECK(ups == 4 && std::fabs(period / want - 1) < 0.06, "period %g s, not %g", period, want);
}

static void damBreak() {
    // Ritter: over the place of the dam the depth is 4/9 of that before, for as long as the reservoir lasts; the front
    // is slower than 2 sqrt(g h).
    Liquid l(box(200, 12, 4));
    l.fill({0, 0, 0}, {12.5, 1, 0.5});
    const int64_t v0 = l.volumeUnits();
    double mean = 0;
    int n = 0;
    double front = 0;
    for (int s = 1; s <= 120; ++s) {
        l.step(kDt);
        if (s >= 60) { mean += meanHeight(l, 100); ++n; }
        if (s == 60) for (int i = 100; i < 200; ++i) if (meanHeight(l, i) > 0.03) front = (i + 1) * 0.125 - 12.5;
    }
    mean /= n;
    CHECK(std::fabs(mean - 4.0 / 9) < 0.05, "depth over the dam %g, not 0.444", mean);
    const double limit = 2 * std::sqrt(kG);
    CHECK(front < limit && front > 0.6 * limit, "front at %g m after 1 s; Ritter's is at %g", front, limit);
    CHECK(l.volumeUnits() == v0, "the dam break changed the volume");
}

// A solitary wave of height H on water of depth d around x0, running to +x (dir 1) or -x: Boussinesq / Rayleigh profile.
struct Solitary {
    double H, d, x0; int dir;
    double k() const { return std::sqrt(0.75 * H / (d * d * d)); }
    double c() const { return std::sqrt(kG * (d + H)); }
    double eta(double x) const { const double q = 1 / std::cosh(k() * (x - x0)); return H * q * q; }
    Vec3 flow(double x, double y) const {
        const double e = eta(x), u = c() * e / (d + e);
        return {float(dir * u), float(dir * y / (d + e) * 2 * k() * std::tanh(k() * (x - x0)) * e * (c() - u)), 0};
    }
};

static void solitaryWaves() {
    // Two waves meet head on, pass through one another and go on.
    const Solitary a{0.3, 1, 4, 1}, b{0.3, 1, 16, -1};
    Liquid l(box(160, 16, 4));
    l.fill({0, 0, 0}, {20, 2, 0.5}, [&](const DVec3& p) { return p.y < 1 + a.eta(p.x) + b.eta(p.x); },
           [&](const DVec3& p) { return p.x < 10 ? a.flow(p.x, p.y) : b.flow(p.x, p.y); });
    double top = 0;
    for (int s = 1; s <= 150; ++s) {
        l.step(kDt);
        for (int i = 70; i < 90; ++i) top = std::max(top, meanHeight(l, i) - 1);
    }
    double left = 0, right = 0, at = 0;
    for (int i = 0; i < 80; ++i) left = std::max(left, meanHeight(l, i) - 1);
    for (int i = 80; i < 160; ++i) if (meanHeight(l, i) - 1 > right) { right = meanHeight(l, i) - 1; at = (i + 0.5) * 0.125; }
    CHECK(top > 0.55 && top < 0.75, "where they meet the water rises by %g, not a little more than 0.6", top);
    CHECK(left > 0.24 && right > 0.24 && left < 0.34 && right < 0.34, "after it they are %g and %g high, not 0.3", left, right);
    const double want = 4 + a.c() * 2.5;
    CHECK(std::fabs(at - want) < 0.8, "the crest is at %g, not %g", at, want);
}

static void overturning() {
    // On a slope of 1:15 the front gets steep and falls over: air below water in many columns, which no height field can hold.
    const Solitary a{0.8, 1.5, 3, 1};
    Liquid l(box(216, 36, 4));
    l.setGround([](double x, double) { return x < 6 ? 0.0 : (x - 6) / 15; });
    l.fill({0, 0, 0}, {27, 4.5, 0.5}, [&](const DVec3& p) { return p.y < 1.5 + a.eta(p.x); }, [&](const DVec3& p) { return a.flow(p.x, p.y); });
    const int64_t v0 = l.volumeUnits();
    int most = 0;
    for (int s = 1; s <= 320; ++s) {
        l.step(kDt);
        if (s < 200) { CHECK(s != 199 || most == 0, "it broke in deep water"); }
        if (s % 4) continue;
        int over = 0;
        for (int i = 0; i < 216; ++i) {
            // from above: water, at least a whole cell of air, water
            int state = 0;
            for (int j = 35; j >= 0; --j) {
                const float f = 0.5f * (l.fillAt(i, j, 1) + l.fillAt(i, j, 2));
                if (state == 0 && f > 0.5f) state = 1;
                else if (state == 1 && f < 0.25f) state = 2;
                else if (state == 2 && f > 0.5f) { ++over; break; }
            }
        }
        most = std::max(most, over);
    }
    CHECK(most >= 3, "at most %d columns with air under water", most);
    CHECK(l.volumeUnits() == v0, "the breaker changed the volume");
}

static void floating() {
    for (float density : {250.0f, 600.0f}) {
        World w;
        Liquid l(box(24, 24, 24));
        l.fill({0, 0, 0}, {3, 1.5, 3});
        BodyDef b;
        b.position = {1.5, 1.5 + 0.4 - 0.8 * double(density) / 1000 + 0.05, 1.5};
        b.density = density;
        const int id = w.addBox(b, {0.4f, 0.4f, 0.4f});
        double y = 0, up = 0;
        int n = 0;
        for (int s = 0; s < 600; ++s) {
            l.step(kDt, &w);
            w.step(kDt);
            if (s >= 300) { Vec3 f, t; l.bodyPush(id, f, t); y += w.position(id).y; up += double(f.y); ++n; }
        }
        y /= n; up /= n;
        const double weight = double(density) * 0.512 * kG;
        // it stands in the basin: the level rises by the displaced volume
        const double under = 0.8 * double(density) / 1000, level = 1.5 + 0.64 * under / 9, want = level - under + 0.4;
        CHECK(std::fabs(up / weight - 1) < 0.02, "density %g: the push is %g N, not %g", double(density), up, weight);
        CHECK(std::fabs(y - want) < 0.045, "density %g: it floats at %g m, not %g", double(density), y, want);
    }
}

static void jet() {
    // Water flying against a wide plate without gravity: force = rho A v^2.
    World w;
    w.params.gravity = {0, 0, 0};
    BodyDef b;
    b.type = BodyType::Static;
    b.position = {4.25, 2, 2};
    const int plate = w.addBox(b, {0.25f, 1.6f, 1.6f});
    Liquid l(box(40, 32, 32));
    l.params.gravity = 0;
    const float v = 4;
    l.fill({0.5, 1.5, 1.5}, {3.5, 2.5, 2.5}, {}, [&](const DVec3&) { return Vec3{v, 0, 0}; });
    double force = 0;
    int n = 0;
    for (int s = 0; s < 45; ++s) {
        l.step(kDt, &w);
        Vec3 f, t;
        if (s >= 18 && s < 40 && l.bodyPush(plate, f, t)) { force += double(f.x); ++n; }  // the first metre has spread, the last has not come
    }
    force /= n;
    const double want = 1000 * 1.0 * 16;
    CHECK(std::fabs(force / want - 1) < 0.12, "the jet pushes with %g N, not %g", force, want);
}

static void balance() {
    // Free flight without gravity keeps the momentum; a wild basin keeps the volume to the last particle.
    Liquid f(box(40, 16, 16));
    f.params.gravity = 0;
    f.fill({0.5, 0.5, 0.5}, {2, 1.5, 1.5}, {}, [](const DVec3&) { return Vec3{1.5f, 0.1f, -0.1f}; });
    const Vec3 m0 = f.momentum();
    for (int s = 0; s < 60; ++s) f.step(kDt);
    const Vec3 m1 = f.momentum();
    CHECK(length(m1 - m0) < 0.01f * length(m0), "flying water lost momentum: %g of %g", double(length(m1 - m0)), double(length(m0)));

    Liquid l(box(32, 24, 24));
    l.fill({0, 0, 0}, {1.5, 2.5, 3});
    const int64_t v0 = l.volumeUnits();
    int64_t owed = 0;
    double before = l.kineticEnergy() + l.potentialEnergy(0), most = 0;
    for (int s = 0; s < 1500; ++s) {
        l.step(kDt);
        if (s % 50 == 0) { owed = std::max(owed, std::abs(l.owedUnits())); most = std::max(most, l.kineticEnergy() + l.potentialEnergy(0)); }
        if (l.volumeUnits() != v0) { CHECK(false, "step %d: %" PRId64 " units, not %" PRId64, s, l.volumeUnits(), v0); break; }
    }
    CHECK(owed < v0 / 50, "%" PRId64 " of %" PRId64 " units were not in the picture", owed, v0);
    CHECK(most < 1.03 * before, "energy grew from %g to %g J", before, most);
    double level = 0;
    for (int i = 0; i < 32; ++i) level += meanHeight(l, i) / 32;
    CHECK(std::fabs(level - 0.9375) < 0.03, "after 25 s the level is %g, not 0.9375", level);
}

static void everywhere() {
    // Particles in every cell (band = 0): a drop into a basin comes to rest at the height its volume asks for, no fuller, no emptier.
    Liquid l(box(24, 24, 24));
    l.params.band = 0;
    l.fill({0, 0, 0}, {3, 1, 3});
    l.fill({1, 1.5, 1}, {2, 2.5, 2});
    const int64_t v0 = l.volumeUnits();
    for (int s = 0; s < 600; ++s) l.step(kDt);
    double level = 0;
    for (int i = 0; i < 24; ++i) level += meanHeight(l, i) / 24;
    CHECK(l.volumeUnits() == v0 && l.count() == v0, "particles were lost");
    CHECK(std::fabs(level - (1 + 1.0 / 9)) < 0.03, "the level is %g, not 1.111", level);
}

static uint64_t scene(int threads, uint64_t* half = nullptr) {
    Jobs jobs(threads);
    World w;
    Liquid l(box(48, 20, 24));
    l.setJobs(&jobs);
    l.setGround([](double x, double) { return x < 3 ? 0.0 : (x - 3) * 0.2; });
    l.fill({0, 0, 0}, {2, 2.2, 3});
    l.fill({2, 0, 0}, {6, 1, 3});
    BodyDef b;
    b.position = {3.5, 1.6, 1.5};
    b.density = 300;
    w.addBox(b, {0.4f, 0.2f, 0.5f});
    for (int s = 0; s < 90; ++s) {
        l.step(kDt, &w);
        w.step(kDt);
        if (half && s == 44) *half = l.stateHash();
    }
    LiquidMesh m;
    l.surface(m);
    uint64_t h = l.stateHash();
    for (float v : m.vertices) h = (h ^ uint64_t(int64_t(v * 4096))) * 1099511628211ULL;
    for (uint32_t i : m.indices) h = (h ^ i) * 1099511628211ULL;
    return h;
}

static void sameBits() {
    const uint64_t a = scene(1);
    CHECK(a == scene(2), "two threads give other bits");
    CHECK(a == scene(4), "four threads give other bits");
    const uint64_t golden = 0x89ff57a34a30237eull;  // x64 (gcc, clang), arm64 and WASM
    std::printf("liquid hash %016" PRIx64 "\n", a);
    CHECK(a == golden, "other bits than the golden hash: %016" PRIx64, a);
}

static void surface() {
    // A ball of water: closed, turned the right way, normals outward, volume and area of a ball.
    Liquid l(box(32, 32, 32, 0.0625f));
    l.params.gravity = 0;
    l.fill({0, 0, 0}, {2, 2, 2}, [](const DVec3& p) { return length(toVec3(p) - Vec3{1, 1, 1}) < 0.6f; });
    l.step(1e-4f);
    LiquidMesh m;
    l.surface(m);
    const int F = LiquidMesh::kFloats;
    double volume = 0, area = 0, far = 0;
    auto at = [&](uint32_t i) { const float* v = &m.vertices[size_t(i) * size_t(F)]; return Vec3{v[0], v[1], v[2]}; };
    for (size_t t = 0; t < m.indices.size(); t += 3) {
        const Vec3 a = at(m.indices[t]), b = at(m.indices[t + 1]), c = at(m.indices[t + 2]);
        volume += double(dot(a - Vec3{1, 1, 1}, cross(b - Vec3{1, 1, 1}, c - Vec3{1, 1, 1}))) / 6;
        area += 0.5 * double(length(cross(b - a, c - a)));
    }
    int wrong = 0;
    for (size_t v = 0; v < m.vertices.size(); v += size_t(F)) {
        const Vec3 x = Vec3{m.vertices[v], m.vertices[v + 1], m.vertices[v + 2]} - Vec3{1, 1, 1}, n{m.vertices[v + 3], m.vertices[v + 4], m.vertices[v + 5]};
        far = std::max(far, std::fabs(double(length(x)) - 0.6));
        if (dot(n, x) < 0.85f * length(x)) ++wrong;
    }
    CHECK(m.vertices.size() / size_t(F) * 2 == m.indices.size() / 3 + 4, "the skin is not closed: %zu vertices, %zu triangles", m.vertices.size() / size_t(F), m.indices.size() / 3);
    CHECK(std::fabs(volume / 0.9048 - 1) < 0.06, "volume inside the skin %g, not 0.905 m^3", volume);
    CHECK(std::fabs(area / 4.5239 - 1) < 0.06, "area %g, not 4.52 m^2", area);
    CHECK(far < 0.05 && wrong == 0, "a vertex is %g m off the ball, %d normals are wrong", far, wrong);
}

// How much water is behind the surface: of a sheet thinner than a cell that of its particles, of a pool at most 16 cells.
static void thickness() {
    for (const double t : {0.03, 0.06, 0.12}) {
        Liquid l(box(32, 32, 32, 0.0625f));
        l.params.gravity = 0;
        l.fill({0, 1, 0}, {2, 1 + t, 2});
        l.step(1e-4f);
        LiquidMesh m;
        l.surface(m);
        double sum = 0;
        int n = 0;
        for (size_t v = 0; v < m.vertices.size(); v += LiquidMesh::kFloats) {
            const float* p = &m.vertices[v];
            if (p[0] < 0.3f || p[0] > 1.7f || p[2] < 0.3f || p[2] > 1.7f) continue;
            sum += double(p[9]); ++n;
        }
        const double real = l.volume() / 4;   // m^3 over 2 x 2 m
        CHECK(n > 100 && std::fabs(sum / n / real - 1) < 0.2, "a sheet of %g m is drawn as one of %g m", real, sum / std::max(n, 1));
    }
}

static void noAllocations() {
    World w;
    Liquid l(box(32, 20, 20));
    l.fill({0, 0, 0}, {1.5, 2, 2.5});
    l.fill({1.5, 0, 0}, {4, 1, 2.5});
    BodyDef b;
    b.position = {2.8, 1.4, 1.25};
    b.density = 400;
    w.addBox(b, {0.3f, 0.2f, 0.3f});
    LiquidMesh m;
    for (int s = 0; s < 240; ++s) { l.step(kDt, &w); w.step(kDt); l.surface(m); }
    int64_t in = 0;
    for (int s = 0; s < 60; ++s) { const int64_t n = g_news; l.step(kDt, &w); in += g_news - n; w.step(kDt); }
    CHECK(in == 0, "%" PRId64 " allocations in 60 steps", in);
}

static void film() {
    const std::string path = "liquid3d_test.d3lq";
    auto make = [](Liquid& l) { l.fill({0, 0, 0}, {1, 1.5, 1}); };
    auto advance = [](Liquid& l) { for (int s = 0; s < 2; ++s) l.step(kDt); };
    std::vector<uint64_t> hashes;
    LiquidMesh last;
    {
        Liquid l(box(24, 16, 8));
        make(l);
        for (int f = 0; f < 12; ++f) { advance(l); hashes.push_back(l.stateHash()); }
        l.surface(last);
    }
    {
        Liquid l(box(24, 16, 8));
        make(l);
        LiquidFilmMaker film1;
        CHECK(film1.open(path, l, 30), "cannot write: %s", film1.error().c_str());
        for (int f = 0; f < 6; ++f) { advance(l); film1.add(l, {uint8_t(f)}); }
        CHECK(film1.pause(l, {7, 8, 9}), "cannot pause: %s", film1.error().c_str());
        for (int f = 0; f < 3; ++f) { advance(l); film1.add(l); }  // lost: the power went out
        CHECK(film1.close(), "cannot close");
    }
    {
        Liquid l(box(24, 16, 8));
        LiquidFilmMaker film1;
        std::vector<uint8_t> extra;
        CHECK(film1.resume(path, l, &extra) && film1.frames() == 6 && extra.size() == 3 && extra[2] == 9, "cannot resume: %s", film1.error().c_str());
        CHECK(l.stateHash() == hashes[5], "the state changed in the file");
        for (int f = 6; f < 12; ++f) { advance(l); film1.add(l, {uint8_t(f)}); CHECK(l.stateHash() == hashes[size_t(f)], "frame %d differs after a break", f); }
        CHECK(film1.close(), "cannot close");
        Liquid other(box(16, 16, 8));
        LiquidFilmMaker film2;
        CHECK(!film2.resume(path, other), "the state fits a liquid of another size");
    }
    {
        LiquidFilm film1;
        LiquidMesh m;
        std::vector<uint8_t> extra;
        CHECK(film1.open(path) && film1.frames() == 12 && film1.framesPerSecond() == 30, "%d frames: %s", film1.frames(), film1.error().c_str());
        CHECK(film1.read(11, m, &extra) && extra.size() == 1 && extra[0] == 11, "cannot read: %s", film1.error().c_str());
        bool same = m.indices == last.indices && m.vertices.size() == last.vertices.size();
        double off = 0, turn = 0;
        for (size_t v = 0; same && v < m.vertices.size(); v += size_t(LiquidMesh::kFloats)) {
            for (size_t a = 0; a < 3; ++a) off = std::max(off, std::fabs(double(m.vertices[v + a] - last.vertices[v + a])));
            for (size_t a = 3; a < 6; ++a) turn = std::max(turn, std::fabs(double(m.vertices[v + a] - last.vertices[v + a])));
        }
        CHECK(same && off < 0.0003 && turn < 0.0005, "the surface changed in the file: %g m, normals %g", off, turn);
        CHECK(film1.at(0.21, m), "no picture between frames");
    }
    // one wrong byte is found; a short file plays up to where it ends
    std::vector<uint8_t> all;
    if (std::FILE* f = std::fopen(path.c_str(), "rb")) { int c; while ((c = std::fgetc(f)) != EOF) all.push_back(uint8_t(c)); std::fclose(f); }
    auto put = [&](size_t n) { if (std::FILE* f = std::fopen(path.c_str(), "wb")) { std::fwrite(all.data(), 1, n, f); std::fclose(f); } };
    all[all.size() - 40] ^= 4;
    put(all.size());
    { LiquidFilm f; LiquidMesh m; CHECK(f.open(path) && f.read(10, m) && !f.read(11, m), "a damaged frame was read"); }
    put(all.size() - 100);
    { LiquidFilm f; LiquidMesh m; CHECK(f.open(path) && f.frames() == 11 && f.read(10, m), "a short film does not play"); }
    all[4] = 99;
    put(all.size());
    { LiquidFilm f; CHECK(!f.open(path), "a film of another version was opened"); }
    std::remove(path.c_str());
    std::remove((path + ".state").c_str());
}

int main(int argc, char** argv) {
    struct { const char* name; void (*run)(); } all[] = {{"rest", rest}, {"wave", standingWave}, {"dam", damBreak}, {"solitary", solitaryWaves}, {"breaker", overturning}, {"floating", floating},
        {"jet", jet}, {"balance", balance}, {"everywhere", everywhere}, {"surface", surface}, {"thickness", thickness}, {"allocations", noAllocations}, {"film", film}, {"bits", sameBits}};
    for (auto& t : all) if (argc < 2 || std::strcmp(argv[1], t.name) == 0) t.run();
    return finish("liquid3d");
}
