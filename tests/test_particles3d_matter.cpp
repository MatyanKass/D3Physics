// Materials of ParticleMatter: sand, thick liquids, snow, jelly against their formulas.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <limits>
#include <vector>

#include "check.h"
#include "d3/core/detmath.h"
#include "d3/core/jobs.h"
#include "d3/physics/d3/particles3d.h"
#include "d3/physics/d3/world.h"

using namespace d3;
using namespace d3::phys::dim3;

static const float kDt = 1 / 60.0f;

static void run(ParticleMatter& p, World& w, int steps) { for (int i = 0; i < steps; ++i) { p.step(kDt, &w); w.step(kDt); } }
static double topOf(const ParticleMatter& p) { double h = -1e9; for (int i = 0; i < p.count(); ++i) h = std::max(h, p.position(i).y); return h; }
static double rms(const ParticleMatter& p) { double s = 0; for (int i = 0; i < p.count(); ++i) s += double(lengthSq(p.velocity(i))); return std::sqrt(s / std::max(1, p.count())); }

// A thick layer of sand on a slope: holds below its angle of friction, slides with g (sin a - mu cos a) above it.
static void friction() {
    for (float mu : {0.3f, 0.6f}) for (float part : {0.7f, 1.6f}) {
        World w; w.params.groundPlane = true; w.params.groundFriction = 2;
        BodyDef b; b.type = BodyType::Static;
        ShapeDef smooth; smooth.friction = 0;
        for (int k = -1; k <= 1; k += 2) { b.position = {0, 1, k * 0.5}; w.attachBox(w.createBody(b), smooth, {5, 1, 0.25f}); }
        ParticleDesc d; d.spacing = 0.05f;
        ParticleMatter p(d);
        p.params.sleeping = false;
        Matter sand = Matter::sand(); sand.friction = mu; sand.wallFriction = 2;
        p.addBox({-1.2, 0, -0.25}, {1.2, 0.35, 0.25}, p.addMatter(sand));
        const float tn = part * mu;
        for (int i = -40; i <= 60; ++i) {  // the slope grows within a second
            const float t = tn * maxf(0, float(i)) / 60, c = 1 / std::sqrt(1 + t * t);
            p.params.gravity = Vec3{t, -1, 0} * (9.81f * c);
            p.step(kDt, &w);
        }
        auto middle = [&] { double s = 0; int n = 0; for (int i = 0; i < p.count(); ++i) if (std::fabs(p.position(i).x) < 0.4 && p.position(i).y > 0.12) { s += double(p.velocity(i).x); ++n; } return s / std::max(1, n); };
        const double v0 = middle();
        for (int i = 0; i < 18; ++i) p.step(kDt, &w);
        const double a = (middle() - v0) / 0.3, need = part < 1 ? 0 : 9.81 * double(tn - mu) / std::sqrt(1.0 + double(tn * tn));
        if (part < 1) CHECK(middle() < 0.25 && a < 0.15, "mu %.1f, slope %.2f: creeps with %.2f m/s, %.2f m/s^2", mu, tn, middle(), a);
        else CHECK(a > 0.55 * need && a < 1.2 * need, "mu %.1f, slope %.2f: slides with %.2f m/s^2, formula %.2f", mu, tn, a, need);
    }
}

// A column of sand falls into a heap that stands still, sleeps and costs nothing; water runs flat.
static void heap() {
    double high[3] = {};
    for (int kind = 0; kind < 3; ++kind) {
        World w; w.params.groundPlane = true; w.params.groundFriction = 1;
        ParticleDesc d; d.spacing = 0.06f;
        ParticleMatter p(d);
        Matter m = kind == 0 ? Matter::water() : Matter::sand();
        m.friction = kind == 0 ? 0 : (kind == 1 ? 0.3f : 0.8f); m.wallFriction = kind == 0 ? 0 : 1;
        p.addBox({-0.3, 0, -0.3}, {0.3, 0.7, 0.3}, p.addMatter(m));
        run(p, w, 240);
        high[kind] = topOf(p);
        if (kind == 2) CHECK(p.stats().awake == 0 && rms(p) == 0, "%d grains awake", p.stats().awake);
    }
    CHECK(high[0] < 0.1 && high[1] > 1.5 * high[0] && high[2] > 1.15 * high[1], "heaps: water %.2f, loose sand %.2f, rough sand %.2f m", high[0], high[1], high[2]);
}

// A viscous sheet on a slope: the surface runs with rho g sin(a) H^2 / (2 eta) (Nusselt).
static void viscous() {
    for (float eta : {200.0f, 600.0f}) {
        World w; w.params.groundPlane = true; w.params.groundFriction = 100;
        BodyDef b; b.type = BodyType::Static;
        ShapeDef smooth; smooth.friction = 0;
        for (int k = -1; k <= 1; k += 2) { b.position = {0, 1, k * 0.45}; w.attachBox(w.createBody(b), smooth, {5, 1, 0.25f}); }
        ParticleDesc d; d.spacing = 0.04f;
        ParticleMatter p(d);
        p.params.sleeping = false;
        Matter goo; goo.viscosity = eta; goo.wallFriction = 100;
        p.addBox({-1, 0, -0.2}, {1, 0.32, 0.2}, p.addMatter(goo));
        p.params.gravity = {1, -9.6f, 0};
        double v = 0;
        for (int i = 0; i < 90; ++i) {
            p.step(kDt, &w);
            if (i < 70) continue;
            double s = 0; int n = 0;
            for (int k = 0; k < p.count(); ++k) if (std::fabs(p.position(k).x) < 0.3 && p.position(k).y > 0.24) { const double y = p.position(k).y / 0.32; s += double(p.velocity(k).x) / (y * (2 - y)); ++n; }
            v += s / n / 20;
        }
        const double need = 1000 * 1.0 * 0.32 * 0.32 / 2 / double(eta);
        CHECK(v > 0.6 * need && v < 1.4 * need, "viscosity %.0f: %.3f m/s, formula %.3f", eta, v, need);
    }
}

// Snow stands as a block where sand falls apart. A jelly block bends by rho g H^2 / (2 G) under a sideways pull and
// comes back to its shape.
static void solids() {
    double wide[2] = {};
    for (int kind = 0; kind < 2; ++kind) {
        World w; w.params.groundPlane = true;
        ParticleDesc d; d.spacing = 0.05f;
        ParticleMatter p(d);
        p.addBox({-0.2, 0, -0.2}, {0.2, 0.4, 0.2}, p.addMatter(kind ? Matter::snow() : Matter::sand()));
        run(p, w, 150);
        for (int i = 0; i < p.count(); ++i) wide[kind] += std::fabs(p.position(i).x) * 4 / 0.4 / p.count();  // 1: as at the start
    }
    CHECK(wide[1] < 1.12 && wide[0] > 1.3, "width: snow %.2f, sand %.2f", wide[1], wide[0]);

    World w; w.params.groundPlane = true; w.params.groundFriction = 100;
    ParticleDesc d; d.spacing = 0.05f;
    ParticleMatter p(d);
    p.params.sleeping = false;
    Matter jelly = Matter::jelly(); jelly.stiffness = 8000; jelly.wallFriction = 100;
    p.addBox({-0.5, 0, -0.25}, {0.5, 0.4, 0.25}, p.addMatter(jelly));
    std::vector<int> ids; std::vector<double> at;
    run(p, w, 120);
    for (int i = 0; i < p.count(); ++i) if (p.position(i).y > 0.3 && std::fabs(p.position(i).x) < 0.3) { ids.push_back(p.idOf(i)); at.push_back(p.position(i).x); }
    auto shift = [&] { double s = 0; for (size_t k = 0; k < ids.size(); ++k) s += p.position(p.indexOf(ids[k])).x - at[k]; return s / double(ids.size()); };
    p.params.gravity = {3, -9.81f, 0};
    double bent = 0;
    for (int i = 0; i < 240; ++i) { run(p, w, 1); if (i >= 120) bent += shift() / 120; }
    const double need = 1000 * 3 * 0.4 * 0.4 / 2 / 8000;
    CHECK(bent > 0.6 * need && bent < 1.5 * need, "jelly bends by %.4f m, formula %.4f", bent, need);
    p.params.gravity = {0, -9.81f, 0};
    run(p, w, 120);
    double back = 0;  // it still wobbles, 4 H / sqrt(G / rho) = 0.57 s: the mean of two swings
    for (int i = 0; i < 68; ++i) { run(p, w, 1); back += shift() / 68; }
    CHECK(std::fabs(back) < 0.15 * need, "jelly stays bent by %.4f m", back);
}

// A dam breaks in a closed pool. In the end every particle sleeps and the step costs next to nothing.
static void rest() {
    World w; w.params.groundPlane = true;
    BodyDef b; b.type = BodyType::Static;
    for (int k = -1; k <= 1; k += 2) { b.position = {k * 2.0, 3, 0}; w.addBox(b, {1, 4, 3}); b.position = {0, 3, k * 2.0}; w.addBox(b, {3, 4, 1}); }  // 7 m: a drop that jumps higher would rest on top
    ParticleMatter p;
    p.params.quality = 0.3f;
    p.addBox({-1, 0, -1}, {0, 1.6, 1}, p.addMatter(Matter::water()));
    int i = 0;
    for (; i < 1200 && (i < 60 || p.stats().awake); ++i) p.step(kDt, &w);
    CHECK(p.stats().awake == 0 && rms(p) == 0, "%d of %d awake after %.0f s", p.stats().awake, p.count(), double(i) / 60);
    CHECK(topOf(p) > 0.7 && topOf(p) < 0.95, "level %.2f", topOf(p));
}

// A still pool sleeps soon, walls and edges too; then a step costs nothing. A falling ball wakes it, and it calms again.
static void asleep() {
    for (double at : {0.0, 0.1}) {
        World w; w.params.groundPlane = true;
        BodyDef b; b.type = BodyType::Static;
        for (int k = -1; k <= 1; k += 2) { b.position = {k * 0.95, 1, 0}; w.addBox(b, {0.25f, 1, 1.5f}); b.position = {0, 1, k * 0.95}; w.addBox(b, {1.5f, 1, 0.25f}); }
        ParticleDesc d; d.spacing = 0.07f;
        ParticleMatter p(d);
        p.addBox({-0.7, 0, -0.7}, {0.7, 0.6, 0.7}, p.addMatter(Matter::water()));
        auto calm = [&] { int i = 0; for (; i < 900 && (i < 60 || p.stats().awake); ++i) { p.step(kDt, &w); w.step(kDt); } return double(i) / 60; };
        const double first = calm();
        CHECK(p.stats().awake == 0 && first < 10, "%d of %d awake after %.1f s", p.stats().awake, p.count(), first);
        p.step(kDt, &w);
        const uint64_t before = p.stateHash();
        for (int i = 0; i < 100; ++i) p.step(kDt, &w);
        CHECK(p.stats().substeps == 0 && p.stateHash() == before, "something moves in its sleep");
        BodyDef ball; ball.position = {at, 1.5, 0}; ball.density = 2000;
        const int id = w.addSphere(ball, 0.15f);
        int most = 0;
        for (int i = 0; i < 60; ++i) { p.step(kDt, &w); w.step(kDt); most = std::max(most, p.stats().awake); }
        CHECK(most > p.count() / 4 && w.position(id).y < 0.6, "the ball woke %d particles, it is at %.2f m", most, w.position(id).y);
        const double again = calm();
        CHECK(p.stats().awake == 0, "%d awake %.1f s after the ball", p.stats().awake, again);
    }
}

int main(int argc, char** argv) {
    struct { const char* name; void (*f)(); } all[] = {{"friction", friction}, {"heap", heap}, {"viscous", viscous}, {"solids", solids}, {"rest", rest}, {"asleep", asleep}};
    for (auto& t : all) if (argc < 2 || !std::strcmp(argv[1], t.name)) t.f();
    return finish("particles3d_matter");
}
