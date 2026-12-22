// Matter made of particles: pressure, floating, friction, bonds, tightness, balance, determinism.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <limits>
#include <vector>

#include "check.h"
#include "d3/core/jobs.h"
#include "d3/physics/d3/particles3d.h"
#include "d3/physics/d3/world.h"

using namespace d3;
using namespace d3::phys::dim3;

static const float kDt = 1 / 60.0f;

// An open box with walls 0.5 m thick; the floor is the ground plane.
static void tank(World& w, float a, float b, float high) {
    w.params.groundPlane = true;
    BodyDef s; s.type = BodyType::Static;
    for (int k = -1; k <= 1; k += 2) {
        s.position = {double(k) * double(a + 0.25f), double(high) / 2, 0}; w.addBox(s, {0.25f, high / 2, b + 0.5f});
        s.position = {0, double(high) / 2, double(k) * double(b + 0.25f)}; w.addBox(s, {a + 0.5f, high / 2, 0.25f});
    }
}
static void run(ParticleMatter& p, World& w, int steps) { for (int i = 0; i < steps; ++i) { p.step(kDt, &w); w.step(kDt); } }
static double topOf(const ParticleMatter& p) { double h = -1e9; for (int i = 0; i < p.count(); ++i) h = std::max(h, p.position(i).y); return h; }
static double rms(const ParticleMatter& p) { double s = 0; for (int i = 0; i < p.count(); ++i) s += double(lengthSq(p.velocity(i))); return std::sqrt(s / std::max(1, p.count())); }

// p = rho g h at every depth, averaged over half a second; the volume stays; the water comes to rest.
static void pressure() {
    World w; tank(w, 0.4f, 0.4f, 2);
    ParticleDesc d; d.spacing = 0.05f;
    ParticleMatter p(d);
    p.params.sleeping = false;
    const int water = p.addMatter(Matter::water());
    const int n = p.addBox({-0.4, 0, -0.4}, {0.4, 0.8, 0.4}, water);
    run(p, w, 180);
    double sum[4] = {}, need[4] = {};
    for (int k = 0; k < 30; ++k) {
        run(p, w, 1);
        for (int b = 0; b < 4; ++b) {
            const double y = 0.1 + 0.18 * b;
            double s = 0; int m = 0, above = 0;
            for (int i = 0; i < p.count(); ++i) { const double h = p.position(i).y; if (std::fabs(h - y) < 0.05) { s += double(p.pressure(i)); ++m; } above += h > y; }
            sum[b] += s / m / 30;
            need[b] += double(above) * double(p.particleVolume()) * 1000 * 9.81 / 0.64 / 30;  // the weight on that plane
        }
    }
    for (int b = 0; b < 4; ++b) CHECK(std::fabs(sum[b] / need[b] - 1) < 0.08, "pressure at %.2f m: %.0f Pa, weight above %.0f Pa", 0.1 + 0.18 * b, sum[b], need[b]);
    CHECK(p.count() == n, "lost %d particles", n - p.count());
    const double level = topOf(p) + 0.025;
    CHECK(std::fabs(level - 0.8) < 0.04, "surface at %.3f of 0.8 m", level);
    CHECK(rms(p) < 0.12, "still moving with %.3f m/s", rms(p));
}

// A box of 30% of the density of water, one of 70%, a ball of 50%: how deep they float, and that the balance
// of forces is their weight.
static void floating() {
    World w; tank(w, 0.6f, 0.6f, 2);
    ParticleDesc d; d.spacing = 0.06f;
    ParticleMatter p(d);
    p.params.sleeping = false;
    p.addBox({-0.6, 0, -0.6}, {0.6, 0.6, 0.6}, p.addMatter(Matter::water()));
    BodyDef b;
    b.density = 300; b.position = {-0.3, 0.75, -0.3}; const int light = w.addBox(b, {0.15f, 0.15f, 0.15f});
    b.density = 700; b.position = {0.3, 0.75, 0.3}; const int heavy = w.addBox(b, {0.15f, 0.15f, 0.15f});
    b.density = 3000; b.position = {0.3, 0.8, -0.3}; const int stone = w.addSphere(b, 0.1f);
    run(p, w, 300);
    double y[3] = {}, up = 0;
    for (int k = 0; k < 60; ++k) {
        run(p, w, 1);
        y[0] += w.position(light).y / 60; y[1] += w.position(heavy).y / 60; y[2] += w.position(stone).y / 60;
        Vec3 f, t;
        p.bodyPush(heavy, f, t);
        up += double(f.y) / 60;
    }
    const double level = [&] { double s = 0; int m = 0; std::vector<double> h; for (int i = 0; i < p.count(); ++i) h.push_back(p.position(i).y); std::sort(h.begin(), h.end()); for (size_t i = h.size() * 95 / 100; i < h.size(); ++i) { s += h[i]; ++m; } return s / m + 0.03; }();
    const double in0 = (level - y[0] + 0.15) / 0.3, in1 = (level - y[1] + 0.15) / 0.3;
    CHECK(std::fabs(in0 - 0.3) < 0.15 && std::fabs(in1 - 0.7) < 0.15, "floating depth %.2f (0.30) and %.2f (0.70)", in0, in1);
    const double weight = double(w.mass(heavy)) * 9.81;
    CHECK(std::fabs(up / weight - 1) < 0.05, "carried with %.1f N of %.1f N", up, weight);
    CHECK(y[2] < 0.16, "the stone hangs at %.2f", y[2]);
}

int main(int argc, char** argv) {
    struct { const char* name; void (*f)(); } all[] = {{"pressure", pressure}, {"floating", floating}};
    for (auto& t : all) if (argc < 2 || !std::strcmp(argv[1], t.name)) t.f();
    return finish("particles3d");
}
