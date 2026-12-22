// Spray, the trade between lake and particles, and the drawn surface of particle matter.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <limits>
#include <map>
#include <vector>

#include "check.h"
#include "d3/core/jobs.h"
#include "d3/physics/d3/matter_surface3d.h"
#include "d3/physics/d3/spray3d.h"
#include "d3/physics/d3/world.h"

using namespace d3;
using namespace d3::phys::dim3;
static const float kDt = 1.0f / 60;

struct MeshFacts { double volume = 0, area = 0; int open = 0, wrong = 0; };
// Closed: every directed edge meets its opposite exactly once.
static MeshFacts look(const MatterSurface& s) {
    MeshFacts f;
    std::map<std::pair<uint32_t, uint32_t>, int> edges;
    const auto& v = s.vertices(); const auto& ix = s.indices();
    for (size_t t = 0; t + 2 < ix.size(); t += 3) {
        const Vec3 a = v[ix[t]], b = v[ix[t + 1]], c = v[ix[t + 2]], n = cross(b - a, c - a);
        f.volume += double(dot(a, cross(b, c))) / 6; f.area += double(length(n)) / 2;
        if (length(n) > 1e-3f * s.cell() * s.cell() && dot(n, s.normals()[ix[t]] + s.normals()[ix[t + 1]] + s.normals()[ix[t + 2]]) < 0) ++f.wrong;
        for (int k = 0; k < 3; ++k) ++edges[{ix[t + size_t(k)], ix[t + size_t((k + 1) % 3)]}];
    }
    for (const auto& e : edges) { const auto back = edges.find({e.first.second, e.first.first}); if (e.second != 1 || back == edges.end()) ++f.open; }
    return f;
}

static void surface() {
    ParticleDesc d; d.spacing = 0.05f; d.origin = {1000, 50, -300};
    ParticleMatter p(d);
    p.addBall({1000, 50, -300}, 0.45f, p.addMatter(Matter::water()));
    MatterSurface s;
    s.update(p); s.buildMesh(); s.buildEllipsoids();
    const MeshFacts f = look(s);
    const double volume = p.count() * double(p.particleVolume()), r = std::cbrt(volume * 0.2387324);
    CHECK(f.open == 0 && f.wrong == 0 && s.indices().size() > 3000, "%d open edges, %d triangles turned, %zu in all", f.open, f.wrong, s.indices().size() / 3);
    CHECK(std::fabs(f.volume / volume - 1) < 0.05, "mesh holds %.4f m^3, particles %.4f", f.volume, volume);
    CHECK(f.area < 1.1 * 12.566 * r * r, "area %.3f, ball %.3f", f.area, 12.566 * r * r);
    // the field against the ball: near the surface it is the distance
    double worst = 0;
    for (int k = 0; k < 200; ++k) {
        const double a = k * 2.399963, y = 1 - (k + 0.5) / 100, q = std::sqrt(1 - y * y);
        for (double off : {-0.02, 0.0, 0.03}) worst = std::max(worst, std::fabs(double(s.distance({1000 + (r + off) * q * std::cos(a), 50 + (r + off) * y, -300 + (r + off) * q * std::sin(a)})) - off));
    }
    CHECK(worst < 0.4 * 0.05, "field off by %.4f m", worst);
    // ellipsoids: axes at right angles, all the same volume, flat along the normal at the surface
    int flat = 0, outer = 0;
    bool square = true;
    const float ball = 0.62035f * 0.05f;
    for (const MatterEllipsoid& e : s.ellipsoids()) {
        const float a = length(e.axis[0]), b = length(e.axis[1]), c = length(e.axis[2]);
        square &= std::fabs(dot(e.axis[0], e.axis[1])) < 1e-4f * a * b && std::fabs(dot(e.axis[0], e.axis[2])) < 1e-4f * a * c && std::fabs(a * b * c / (ball * ball * ball) - 1) < 1e-3f && a >= b && b >= c && a <= 4.01f * c;
        const DVec3 at = moved(s.origin(), e.centre);
        const Vec3 out = between(DVec3{1000, 50, -300}, at);
        if (length(out) > 0.42f) { ++outer; flat += std::fabs(dot(normalize(e.axis[2]), normalize(out))) > 0.8f; }
    }
    CHECK(square && int(s.ellipsoids().size()) == p.count(), "ellipsoids");
    CHECK(outer > 50 && flat > 0.8 * outer, "%d of %d lie flat", flat, outer);

    // a splash of many pieces is closed too, and the same on any number of threads
    World w; w.params.groundPlane = true;
    ParticleMatter q; const int m = q.addMatter(Matter::water()), sand = q.addMatter(Matter::sand());
    q.addBox({-0.4, 0, -0.4}, {0.4, 0.2, 0.4}, m); q.addBall({0, 0.8, 0}, 0.2f, m, {0, -6, 0}); q.addBox({0.5, 0, -0.2}, {0.8, 0.3, 0.2}, sand);
    for (int i = 0; i < 25; ++i) q.step(kDt, &w);
    uint64_t one = 0;
    for (int threads : {1, 2, 4}) {
        Jobs jobs(threads); q.setJobs(&jobs);
        s.update(q); s.buildMesh(); s.buildEllipsoids();
        if (threads == 1) { one = s.stateHash(); const MeshFacts g = look(s); CHECK(g.open == 0, "splash: %d open edges", g.open); }
        CHECK(s.stateHash() == one, "threads change the surface");
    }
    q.setJobs(nullptr);
    std::printf("surface hash 0x%016llx\n", (unsigned long long)one);
    CHECK(one == 0xd26d0ec251973e80ULL, "golden hash changed: 0x%016llx", (unsigned long long)one);
    s.update(q, sand); s.buildEllipsoids();
    int grains = 0; for (int i = 0; i < q.count(); ++i) grains += q.matterOf(i) == sand;
    CHECK(int(s.ellipsoids().size()) == grains, "one matter alone: %zu of %d", s.ellipsoids().size(), grains);
    // when nodes run out the cells get coarse, not the memory huge
    s.params.maxNodes = 30000;
    s.update(q); s.buildMesh();
    CHECK(s.field().size() <= 30000 && s.cell() > 0.04f && look(s).open == 0, "%zu nodes, cells of %.3f m", s.field().size(), s.cell());
    s.params = {};
    ParticleMatter none; s.update(none); s.buildMesh(); s.buildEllipsoids();
    CHECK(s.field().empty() && s.indices().empty() && s.ellipsoids().empty() && s.distance({0, 0, 0}) > 1, "nothing");
    s.params.cell = std::numeric_limits<float>::quiet_NaN(); s.params.reach = -1; s.params.maxNodes = -5; s.update(q); s.buildMesh();
    CHECK(s.nx() > 0, "nonsense parameters");
}

// The grid is sparse: far drops cost no more than near ones. Its field is the sum over all centres, done here node by node.
static void sparse() {
    double volume = 0;
    size_t nodes = 0, bytes = 0;
    for (double apart : {0.6, 40.0}) {
        ParticleMatter p; const int m = p.addMatter(Matter::water());
        for (int i = 0; i < 6; ++i) p.addBall({apart * (i % 3), 0.02 * i, apart * (i / 3)}, 0.21f, m);  // the origin is a corner of a cell of particles
        MatterSurface s;
        s.update(p); s.buildMesh(); s.buildEllipsoids();
        const MeshFacts f = look(s);
        CHECK(f.open == 0 && f.wrong == 0 && std::fabs(s.cell() - 0.75f * p.desc().spacing) < 1e-6f, "%.1f m apart: %d open, %d turned, cells of %.3f m", apart, f.open, f.wrong, s.cell());
        if (apart < 1) { volume = f.volume; nodes = s.field().size(); bytes = s.memoryBytes(); }
        else CHECK(std::fabs(f.volume / volume - 1) < 0.02 && s.field().size() < 4 * nodes && s.memoryBytes() < 4 * bytes, "far apart: %.4f of %.4f m^3, %zu nodes instead of %zu", f.volume, volume, s.field().size(), nodes);
        const float reach = 2.2f * p.desc().spacing, radius = 0.9f * p.desc().spacing;
        double worst = 0;
        int inside = 0, compared = 0;
        const int step = apart < 1 ? 1 : 0;
        std::vector<float> all;
        if (step) s.dense(all);
        for (size_t b = 0; b < s.bricks().size(); ++b) for (int n = 0; n < 512; ++n) {
            const auto k = s.bricks()[b];
            const int x = k.x * 8 + n % 8, y = k.y * 8 + n / 8 % 8, z = k.z * 8 + n / 64;
            const Vec3 at = Vec3{float(x), float(y), float(z)} * s.cell();
            double w = 0, o[3] = {};
            for (const MatterEllipsoid& e : s.ellipsoids()) {
                const Vec3 d = e.centre - at;
                const double u = 1 - double(lengthSq(d)) / (double(reach) * reach), q = u > 0 ? u * u * u : 0;
                w += q; o[0] += q * double(d.x); o[1] += q * double(d.y); o[2] += q * double(d.z);
            }
            const float v = s.value(x, y, z);
            if (w > 0.01) { worst = std::max(worst, std::fabs(double(v) - (std::sqrt(o[0] * o[0] + o[1] * o[1] + o[2] * o[2]) / w - double(radius) * std::min(1.0, 20 * w)))); ++compared; }
            inside += v < 0;
            CHECK(v == s.field()[b * 512 + size_t(n)] && (!step || x >= s.nx() || y >= s.ny() || z >= s.nz() || v == all[size_t(x) + size_t(s.nx()) * (size_t(y) + size_t(s.ny()) * size_t(z))]), "node %d %d %d", x, y, z);
        }
        CHECK(compared > 1000 && inside > 100 && worst < (apart < 1 ? 1e-4 : 1e-3), "field off by %.6f m at %d nodes", worst, compared);
    }
}

static WaterDesc lakeDesc() { WaterDesc d; d.nx = d.nz = 64; d.cell = 0.1f; return d; }

// Water poured from a height into a lake: units stay to the last one, the sideways momentum arrives.
static void trade() {
    WaterSurface lake(lakeDesc());
    lake.fill(0.6f);
    ParticleDesc d; d.spacing = 0.05f;
    ParticleMatter p(d);
    const int m = p.addMatter(Matter::water());
    WaterExchange ex(lake, p, m);
    CHECK(std::fabs(double(ex.particleUnits()) * lake.unitVolume() / double(p.particleVolume()) - 1) < 1e-3, "units of a particle");
    p.addBox({-0.3, 1.0, -0.3}, {0.3, 1.6, 0.3}, m, {3, 0, 0});
    const int n = p.count();
    const double given = double(p.momentum().x);
    const int64_t all = lake.volumeUnits() + ex.particleUnits() * p.count() + ex.bank();
    bool exact = true;
    double wave = 0, moved = 0;
    int joined = 0;
    for (int i = 0; i < 50; ++i) {
        p.step(kDt); ex.step(kDt); lake.step(kDt);
        joined += ex.joined() - ex.thrown();
        exact &= lake.volumeUnits() + ex.particleUnits() * p.count() + ex.bank() == all;
        for (double x = -2; x < 2; x += 0.1) wave = std::max(wave, lake.sample(x, 0).surface - 0.6);
        if (i == 34) for (double x = -3.15; x < 3.2; x += 0.1) for (double z = -3.15; z < 3.2; z += 0.1) { const WaterSample s = lake.sample(x, z); moved += double(s.velocity.x) * double(s.depth) * 0.01 * 1000; }
    }
    CHECK(exact, "units got lost");
    CHECK(p.count() < n / 20 && joined == n - p.count(), "%d of %d still particles, %d joined", p.count(), n, joined);
    CHECK(wave > 0.03, "wave of %.3f m", wave);
    CHECK(moved > 0.6 * given && moved < 1.4 * given, "momentum %.0f of %.0f N s", moved, given);

    // back again: a bucket
    const int64_t before = lake.volumeUnits() + ex.particleUnits() * p.count() + ex.bank();
    const int got = ex.lift(0, 0, 40, {0, 3, 0}, {0, 0, 0});
    CHECK(got == 40 && lake.volumeUnits() + ex.particleUnits() * p.count() + ex.bank() == before, "bucket of %d", got);
}

// The cube of the task: it falls in, the water closes, a jet rises; its drops become particles and all come back.
static void splash() {
    World w;
    WaterDesc desc = lakeDesc(); desc.nx = desc.nz = 96;
    WaterSurface lake(desc);
    lake.fill(1.5f);
    ParticleDesc d; d.spacing = 0.05f;
    ParticleMatter p(d);
    WaterExchange ex(lake, p, p.addMatter(Matter::water()));
    Spray spray(3000);
    BodyDef b; b.density = 2500; b.position = {0, 5, 0}; b.linearVelocity = {0, -4, 0};
    w.addBox(b, {0.3f, 0.3f, 0.3f});
    const int64_t all = lake.volumeUnits();
    bool exact = true;
    double top = 0;
    int thrown = 0;
    for (int i = 0; i < 300; ++i) {
        p.step(kDt, &w); ex.step(kDt); lake.step(kDt, &w); w.step(kDt);
        spray.step(kDt, &p, &lake);
        thrown += ex.thrown();
        top = std::max(top, p.count() ? [&] { double h = 0; for (int k = 0; k < p.count(); ++k) h = std::max(h, p.position(k).y); return h; }() : 0.0);
        exact &= lake.volumeUnits() + ex.particleUnits() * (p.count() + p.stats().lost) + ex.bank() == all;  // lost: flew over the edge
    }
    CHECK(exact, "units got lost");
    CHECK(p.stats().lost < thrown / 10, "%d flew over the edge", int(p.stats().lost));
    CHECK(thrown > 20 && top > 2.0, "%d particles thrown, up to %.2f m", thrown, top);
    CHECK(p.count() < thrown / 10, "%d of %d never came back", p.count(), thrown);
}

static void foam() {
    // still water makes none, a splash does
    World w; w.params.groundPlane = true;
    ParticleMatter p; const int m = p.addMatter(Matter::water());
    p.addBox({-0.5, 0, -0.5}, {0.5, 0.3, 0.5}, m);
    Spray s(2000);
    CHECK(p.stir(0) == 0, "stirred before the first step");
    for (int i = 0; i < 3; ++i) { p.step(kDt, &w); s.step(kDt, &p, nullptr, &w); }
    CHECK(s.points().empty(), "%zu points in still water", s.points().size());
    p.addBall({0, 0.9, 0}, 0.2f, m, {0, -8, 0});
    size_t most = 0;
    int kinds[3] = {};
    for (int i = 0; i < 40; ++i) { p.step(kDt, &w); s.step(kDt, &p, nullptr, &w); most = std::max(most, s.points().size()); for (const SprayPoint& q : s.points()) ++kinds[int(q.kind)]; }
    CHECK(most > 50 && most <= 2000 && kinds[0] && kinds[1] && kinds[2], "%zu points; spray %d, foam %d, bubbles %d", most, kinds[0], kinds[1], kinds[2]);
    for (int i = 0; i < 400; ++i) { p.step(kDt, &w); s.step(kDt, &p, nullptr, &w); }
    int left[3] = {};
    for (const SprayPoint& q : s.points()) ++left[int(q.kind)];
    CHECK(s.points().size() < most / 10, "left: spray %d, foam %d, bubbles %d of %zu; height %.3f", left[0], left[1], left[2], most, s.points().empty() ? 0.0 : double(s.points()[0].position.y));
    // a bubble in a lake rises with `rise`, then floats as foam and goes
    WaterSurface lake(lakeDesc()); lake.fill(1);
    Spray t(10); t.add({0, 0.4, 0}, {}, 0.005f, 1);
    for (int i = 0; i < 60; ++i) t.step(kDt, nullptr, &lake);
    CHECK(t.points().size() == 1 && t.points()[0].kind == SprayKind::Bubble && std::fabs(t.points()[0].position.y - 0.4f - 0.25f * 0.95f) < 0.02f, "bubble");
    for (int i = 0; i < 180; ++i) t.step(kDt, nullptr, &lake);
    CHECK(t.points().empty(), "foam stays for ever");
    // a drop in air: parabola with linear drag
    t.add({0, 5, 0}, {2, 3, 0}, 0.005f, 9);
    for (int i = 0; i < 60; ++i) t.step(kDt, nullptr, nullptr);
    const double k = 0.4, e = std::exp(-k), y = 5 - 9.81 / k + (3 + 9.81 / k) * (1 - e) / k;
    CHECK(std::fabs(double(t.points()[0].position.y) - y) < 0.1 && std::fabs(double(t.points()[0].position.x) - 2 * (1 - e) / k) < 0.02, "drop at %.3f, formula %.3f", double(t.points()[0].position.y), y);
    // nonsense
    const float nan = std::numeric_limits<float>::quiet_NaN();
    const size_t had = t.points().size();
    t.add({double(nan), 0, 0}, {}, 1, 1); t.add({0, 0, 0}, {nan, 0, 0}, 1, 1); t.add({0, 0, 0}, {}, 1, nan); t.step(nan, nullptr); t.step(-1, nullptr);
    CHECK(t.points().size() == had, "nonsense points");
    Spray none(-3); none.add({0, 0, 0}, {}, 1, 1); CHECK(none.points().empty(), "no room");
}

int main(int argc, char** argv) {
    struct { const char* name; void (*f)(); } all[] = {{"surface", surface}, {"sparse", sparse}, {"trade", trade}, {"splash", splash}, {"foam", foam}};
    for (auto& t : all) if (argc < 2 || !std::strcmp(argv[1], t.name)) t.f();
    return finish("spray3d");
}
