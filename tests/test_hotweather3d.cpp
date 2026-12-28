// A blast in the weather of its scene, HotVolumes and the event around a blast (examples/phone/fire_event.h), against
// formulas computed here.
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstring>
#include <vector>

#include "../examples/phone/fire_event.h"
#include "check.h"
#include "d3/physics/d3/environment.h"
#include "d3/physics/d3/hotgas.h"
#include "d3/physics/d3/hotvolume.h"
#include "d3/physics/d3/world.h"

using namespace d3;
using namespace d3::phys::dim3;

static const float kDt = 1.0f / 60;
static HotSoil g_soil;

struct Cloud { double x = 0, y = 0, soil = 0, top = 0, all = 0, reach = 0; };
static Cloud look(const HotGas& h) {
    std::vector<HotPuff> v(1200);
    v.resize(size_t(h.puffs(v.data(), int(v.size()))));
    Cloud c;
    for (const HotPuff& q : v) {
        const double shadow = double(q.extinction) * double(q.radius) * double(q.radius) * double(q.radius) * 4.18879;   // m^2
        c.all += shadow; c.x += shadow * double(q.x); c.y += shadow * double(q.y);
        if (q.soil > 0.5f) c.soil += shadow * double(q.soil);
        c.top = std::max(c.top, double(q.y));
        c.reach = std::max(c.reach, std::sqrt(double(q.x * q.x + q.z * q.z)));
    }
    c.x /= std::max(c.all, 1e-9); c.y /= std::max(c.all, 1e-9);
    return c;
}
static HotParams on(float loose, float wet) {
    g_soil = {loose, wet, 0.5f};
    HotParams p;
    p.soil = [](void*, double, double) { return g_soil; };
    return p;
}

// The cloud goes with the wind, and one in a stronger wind is thinner.
static void wind() {
    double at[3];
    int i = 0;
    for (float u : {0.0f, 3.0f, 9.0f}) {
        HotParams p = on(0.6f, 0);
        p.wind = {u, 0, 0};
        HotGas h(p);
        h.blast({{0, 0.1, 0}, 0, 1});
        for (int k = 0; k < 180; ++k) h.step(kDt);
        const Cloud c = look(h);
        at[i++] = c.x;
        CHECK(std::fabs(c.x - 3 * double(u)) < 0.35 * 3 * double(u) + 0.6, "3 s in %g m/s: %g m", double(u), c.x);
        CHECK(c.y > 1, "it rises: %g m", c.y);
    }
    std::printf("3 s after 1 kg in 0, 3, 9 m/s of wind: %.1f, %.1f, %.1f m downwind\n", at[0], at[1], at[2]);
}

// Fog behind the front. The rule by hand: suction 0.35 bar W^(1/3) / R (Brode), adiabatic cooling, Magnus' formula.
static double es(double T) { const double c = T - 273.15; return 610.94 * std::exp(17.625 * c / (c + 243.04)); }
static double fogRadius(double T, double rh) {   // m for 1 kg; 0: none beyond 1.6 m
    for (double r = 60; r > 1.6; r -= 0.01) { const double s = 1 - 0.35 / r / 1.01325, cold = T * std::pow(s, 0.2857); if (rh * es(T) * s > es(cold)) return r; }
    return 0;
}
static void fog() {
    for (float rh : {0.2f, 0.4f, 0.6f, 0.8f, 0.95f}) {
        HotParams p = on(0.1f, 0);
        p.humidity = rh;
        HotGas h(p);
        h.blast({{0, 0.1, 0}, 0, 1});
        float most = 0;
        for (int i = 0; i < 300; ++i) {
            h.step(0.001f);
            HotShock s;
            if (h.shocks(&s, 1) == 1 && s.cloud > 0) { most = std::max(most, s.cloudOuter); CHECK(s.cloudInner < s.cloudOuter && s.cloudOuter <= s.radius * 1.001f, "a shell behind the front"); }
        }
        const double want = fogRadius(293.15, double(rh));
        std::printf("humidity %.0f %%: fog out to %.1f m, by hand %.1f m\n", double(rh) * 100, double(most), want);
        CHECK(want == 0 ? most == 0 : std::fabs(double(most) / want - 1) < 0.1, "fog out to %g m, by hand %g", double(most), want);
    }
    // damp cold air: the plume is whiter
    float white[2];
    int i = 0;
    for (float rh : {0.3f, 0.98f}) {
        HotParams p = on(0.02f, 0);
        p.humidity = rh; p.ambient = 276;
        HotGas h(p);
        h.blast({{0, 0.1, 0}, 3, 0.1f});
        for (int k = 0; k < 480; ++k) h.step(kDt);
        std::vector<HotPuff> v(1200);
        v.resize(size_t(h.puffs(v.data(), 1200)));
        float m = 0, all = 0;
        for (const HotPuff& q : v) { const float s = q.extinction * q.radius * q.radius * q.radius; m += s * q.mist; all += s; }
        white[i++] = m / all;
    }
    std::printf("share of water in the plume of 3 kg of petrol after 8 s at 3 C: %.2f in dry air, %.2f in damp air\n", white[0], white[1]);
    CHECK(white[1] > white[0] + 0.1f, "droplets %g and %g", white[0], white[1]);
}

// The dust by the ground: wet soil gives less by Fecan's threshold, asphalt hardly any; what is buried throws higher.
static void ground() {
    auto after = [](float loose, float wet, float depth) {
        HotGas h(on(loose, wet));
        h.blast({{0, 0.1, 0}, 0, 1, depth});
        for (int k = 0; k < 40; ++k) h.step(kDt);
        return look(h);
    };
    const Cloud dry = after(0.7f, 0, 0), damp = after(0.7f, 0.2f, 0), wet = after(0.7f, 1, 0), hard = after(0.1f, 0, 0), deep = after(0.7f, 0, 0.35f);
    std::printf("dust 0.7 s after 1 kg: dry %.0f, damp %.0f, soaked %.0f, asphalt %.0f, buried %.0f m^2 of shadow; top %.1f m, buried %.1f m\n", dry.soil, damp.soil, wet.soil, hard.soil, deep.soil, dry.top, deep.top);
    CHECK(damp.soil < 0.7 * dry.soil && wet.soil < damp.soil, "dust: dry %g, damp %g, soaked %g", dry.soil, damp.soil, wet.soil);
    CHECK(hard.soil < 0.35 * dry.soil, "asphalt gives %g of %g", hard.soil, dry.soil);
    CHECK(deep.top > 1.3 * dry.top && deep.soil > dry.soil, "a buried charge throws %g m high, on the ground %g", deep.top, dry.top);
}

// A wall on one side keeps the cloud from going there.
static void wall() {
    HotParams p = on(0.7f, 0);
    p.open = [](void*, const DVec3& from, Vec3 way) { const double x = from.x + double(way.x); return x > 1 ? float(std::max(0.0, (1 - from.x) / double(way.x))) : 1.0f; };   // at x = 1
    HotGas h(p);
    h.blast({{0, 0.1, 0}, 0, 1});
    for (int k = 0; k < 18; ++k) h.step(kDt);
    std::vector<HotPuff> v(1200);
    v.resize(size_t(h.puffs(v.data(), 1200)));
    double left = 0, right = 0;
    for (const HotPuff& q : v) { const double s = double(q.extinction * q.radius * q.radius * q.radius); if (q.x < -1.5f) left += s; if (q.x > 1.5f) right += s; }
    CHECK(right < 0.25 * left, "behind the wall %g, on the open side %g", right, left);
}

// The grids hold what the parcels hold, and the light is less below than above.
static void volumes() {
    HotGas h(on(0.7f, 0));
    h.blast({{0, 0.1, 0}, 2, 0.5f});
    HotVolumes a(3, 48), b(3, 48);
    std::vector<HotPuff> v(1200);
    for (int k = 0; k < 90; ++k) {
        h.step(kDt);
        const int n = h.puffs(v.data(), 1200), boxes = a.build(v.data(), n, {0, 1, 0}, 40, kDt);
        CHECK(boxes >= 1 && boxes <= 3 && b.build(v.data(), n, {0, 1, 0}, 40, kDt) == boxes, "%d boxes", boxes);
        if (k % 30 != 29) continue;
        double parcels = 0, cells = 0;
        for (int i = 0; i < n; ++i) parcels += double(v[size_t(i)].extinction * v[size_t(i)].fade) * 4.18879 * std::pow(double(v[size_t(i)].radius), 3);
        for (int i = 0; i < boxes; ++i) {
            const HotBox& q = a.box(i);
            const size_t all = size_t(q.nx) * size_t(q.ny) * size_t(q.nz);
            CHECK(q.nx <= 48 && q.ny <= 48 && q.nz <= 48 && q.cell > 0, "size of a box");
            for (size_t c = 0; c < all; ++c) for (size_t j = 0; j < 3; ++j) { const double s = a.matter(i)[c * 4 + j] / 255.0; cells += s * s * double(HotVolumes::kDense) * std::pow(double(q.cell), 3); }
            CHECK(std::memcmp(a.matter(i), b.matter(i), all * 4) == 0 && std::memcmp(a.light(i), b.light(i), all * 4) == 0, "the same twice");
        }
        CHECK(std::fabs(cells / parcels - 1) < 0.08, "the grids hold %g m^2, the parcels %g", cells, parcels);
    }
}

// Sound and shake come at r / 343 s, the bang once.
static void event() {
    using namespace d3fire;
    FeelState s;
    float boom[8] = {0, 0, 0, 0, 1, 0, 0.3f, 0};
    int bangs = 0;
    float first = -1, near = 0;
    for (int i = 0; i < 240; ++i) {
        boom[3] = float(i) * kDt;
        const Feel f = feel(boom, 1, 100, 0, 0, s);
        const float move = std::fabs(f.dx) + std::fabs(f.dy) + std::fabs(f.dz);
        if (f.loud > 0) { ++bangs; first = boom[3]; }
        CHECK(boom[3] >= 100 / 343.0f || move == 0, "shaken before the sound");
        near = std::max(near, move);
    }
    CHECK(bangs == 1 && std::fabs(first - 100 / 343.0f) <= kDt, "%d bangs, the first after %g s", bangs, first);
    FeelState t;
    float far = 0;
    for (int i = 0; i < 240; ++i) { boom[3] = float(i) * kDt; const Feel f = feel(boom, 1, 200, 0, 0, t); far = std::max(far, std::fabs(f.dx) + std::fabs(f.dy) + std::fabs(f.dz)); }
    CHECK(far < near, "shake %g at 200 m, %g at 100 m", far, near);
    CHECK(visibility(0.98f) < visibility(0.5f) && visibility(0.5f) > 20000, "visibility %g m", visibility(0.5f));

    After a;
    a.budget(600);
    FrameData f;
    for (int i = 0; i < 1800; ++i) {
        if (i % 40 == 0 && i < 600) a.blast({float(i), 0.1f, 0, 0, 1, 0, 0.7f, 0, 0.1f, i % 80 == 0});
        a.step(kDt, 2, 0);
        for (auto* q : {&f.puffs, &f.embers, &f.scorch, &f.booms}) q->clear();
        a.write(f);
        CHECK(f.scorch.size() <= size_t(kScorches) * 4 && f.booms.size() <= size_t(kBooms) * 8 && f.embers.size() <= size_t(kEmbers) * 8 && f.puffs.size() <= size_t(kPuffs) * size_t(kPuffFloats), "more records than a picture holds");
    }
    CHECK(f.booms.empty() && f.embers.empty() && f.puffs.empty() && !f.scorch.empty(), "what is left after a while: burnt ground only");
}

// The ballast box of a car collides with nothing: the front of an Environment's blast must not push it.
static void ballast() {
    float speed[2];
    for (int with = 0; with < 2; ++with) {
        World w;
        w.params.gravity = {0, 0, 0};
        Environment e{EnvParams{}};
        BodyDef d;
        d.position = {6, 0, 0};
        d.density = 200;
        const int id = w.addBox(d, {0.2f, 0.2f, 0.2f});
        const float mass = w.mass(id);
        if (with) { ShapeDef s; s.filter = {0, 0, 0}; s.density = 0; s.position = {0, 0, 1}; w.attachBox(id, s, {0.5f, 0.5f, 0.5f}); }
        CHECK(std::fabs(w.mass(id) / mass - 1) < 1e-4f, "mass %g, was %g", w.mass(id), mass);
        e.explode({0, 0, 0}, 4.6e6);
        for (int i = 0; i < 30; ++i) { e.step(kDt, &w); w.step(kDt); }
        speed[with] = w.linearVelocity(id).x;
    }
    CHECK(speed[0] > 0.1f && std::fabs(speed[1] / speed[0] - 1) < 0.02f, "%g m/s, with a box that touches nothing %g", speed[0], speed[1]);
}

static void cost() {
    for (const auto& [asked, cells] : {std::pair{160, 24}, std::pair{600, 40}, std::pair{1200, 56}}) {
        HotGas h(on(0.7f, 0));
        h.setBudget(asked);
        h.blast({{0, 0.1, 0}, 2, 0.5f});
        HotVolumes a(3, 56);
        std::vector<HotPuff> v(1200);
        double ms = 0;
        for (int k = 0; k < 120; ++k) {
            h.step(kDt);
            const int n = h.puffs(v.data(), 1200);
            const auto from = std::chrono::steady_clock::now();
            a.build(v.data(), n, {0.48f, 0.72f, -0.5f}, cells, kDt);
            ms += std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - from).count();
        }
        std::printf("grids of %d parcels, %d cells: %.2f ms\n", asked, cells, ms / 120);
    }
}

int main() {
    cost();
    wind();
    fog();
    ground();
    wall();
    volumes();
    event();
    ballast();
    return finish("hotweather3d");
}
