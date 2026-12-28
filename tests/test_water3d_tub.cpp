// The water of an open hollow as a real liquid that goes with the body (WaterSurface::setLiquidVessel), and the gaps it runs
// out of: the account to the unit over a rough drive, the slope under brakes, the time to run empty, what the body feels.
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <vector>

#include "d3/core/jobs.h"
#include "d3/physics/d3/liquid3d.h"
#include "d3/physics/d3/water3d.h"
#include "d3/physics/d3/world.h"
#include "check.h"

using namespace d3;
using namespace d3::phys::dim3;

static const float kDt = 1 / 60.0f, kG = 9.81f;
static const Vec3 kBed{0.795f, 0.2465f, 0.805f};

static void walls(World& w, int body, Vec3 half) {
    const float t = 0.025f;
    ShapeDef s;
    const auto wall = [&](Vec3 at, Vec3 h) { s.position = at; w.attachBox(body, s, h); };
    wall({0, -half.y - t, 0}, {half.x + 2 * t, t, half.z + 2 * t});
    for (float q : {-1.0f, 1.0f}) { wall({q * (half.x + t), 0, 0}, {t, half.y, half.z + 2 * t}); wall({0, 0, q * (half.z + t)}, {half.x, half.y, t}); }
}
static WaterSurface yard(float level) {
    WaterDesc d; d.cell = 0.25f; d.nx = d.nz = 96;
    WaterSurface s(d);
    s.setGround([](double, double) { return -3.0; });
    if (level > -3) s.fillLake(0, 0, double(level));
    s.params.livingSpray = true;
    return s;
}
static int bedOf(World& w, WaterSurface& s, int body, VesselDef v = {}) {
    (void)w;
    v.body = body; v.half = kBed;
    for (int i = 0; i < 2; ++i) v.blocks[i] = {i ? 0.70f : -0.70f, 0.15f, 0.125f, 0.545f, 0.408f};
    return s.addVessel(v);
}
static double litres(const WaterSurface& s, int v) { return 1000 * double(s.vessels()[size_t(v)].units) * s.unitVolume(); }

// Speeds up, brakes, turns, jumps: nothing is lost, and what is left in the bed plus what flew is what was poured in.
static void drive() {
    World w; WaterSurface s = yard(-4);
    Jobs jobs(3);
    BodyDef b; b.type = BodyType::Kinematic; b.position = {0, -2, 0};
    const int body = w.createBody(b);
    walls(w, body, kBed);
    const int v = bedOf(w, s, body);
    s.setLiquidVessel(v);
    s.giveVessel(v, int64_t(0.55 / s.unitVolume()));
    WaterSurface t = s; World w2; const int body2 = w2.createBody(b); walls(w2, body2, kBed); t.setJobs(&jobs);
    double forward = 0;
    float spin = 0; Vec3 speed;
    double worst = 0, sum = 0; int n = 0;
    for (int i = 0; i < 600; ++i) {
        const float a = i < 120 ? 0.0f : i < 200 ? 4.0f : i < 260 ? -7.0f : i < 420 ? 0.0f : i < 470 ? 5.0f : 0;
        speed.z += a * kDt;
        spin = i > 300 && i < 420 ? 1.2f : 0;
        speed.y = i > 480 && i < 540 ? (i / 6 % 2 ? 1.2f : -1.2f) : 0;
        for (World* q : {&w, &w2}) { q->setLinearVelocity(q == &w ? body : body2, speed); q->setAngularVelocity(q == &w ? body : body2, {0, spin, 0}); }
        const auto t0 = std::chrono::steady_clock::now();
        s.step(kDt, &w);
        const double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
        worst = std::max(worst, ms); sum += ms; ++n;
        t.step(kDt, &w2);
        w.step(kDt); w2.step(kDt);
        if (i == 199) forward = double(s.vessels()[size_t(v)].normal.z);
        if (s.volumeUnits() != s.inflowUnits()) { CHECK(false, "step %d: %lld units off", i, (long long)(s.volumeUnits() - s.inflowUnits())); break; }
        if (i % 60 == 59) std::printf("  %.1f s: %.0f l, normal %.2f %.2f %.2f, drops %d\n", (i + 1) / 60.0, litres(s, v), double(s.vessels()[size_t(v)].normal.x), double(s.vessels()[size_t(v)].normal.y), double(s.vessels()[size_t(v)].normal.z), int(s.drops().size()));
    }
    CHECK(std::fabs(forward - 0.378) < 0.06, "it runs to the tail when the car speeds up: normal z %f", forward);
    CHECK(s.stateHash() == t.stateHash(), "one and three threads differ");
    std::printf("drive: %.2f ms a step, worst %.2f\n", sum / n, worst);
}

// Slits along the tail and its sides against the integral of 0.6 w sqrt(2 g h).
static void empties() {
    for (int liquid = 0; liquid < 2; ++liquid) {
        World w; WaterSurface s = yard(-4);
        BodyDef b; b.type = BodyType::Kinematic; b.position = {0, 0, 0};
        const int body = w.createBody(b);
        walls(w, body, kBed);
        VesselDef d;
        const float low = -kBed.y, tail = -kBed.z - 0.05f;   // the lines are on the outside of the walls
        d.gaps[0] = {{-0.7f, low, tail}, {0.7f, low, tail}, 0.003f, {0, 0, -1}};
        for (int i = 0; i < 2; ++i) d.gaps[1 + i] = {{i ? 0.7f : -0.7f, low, tail}, {i ? 0.7f : -0.7f, low + 0.4f, tail}, 0.003f, {0, 0, -1}};
        const int v = bedOf(w, s, body, d);
        if (liquid) s.setLiquidVessel(v);
        const double full = 0.8;
        s.giveVessel(v, int64_t(full / s.unitVolume()));
        const double base = double(4 * kBed.x * kBed.z), boxes = 2 * 0.25 * 1.09;
        double left = full, half = 0, want = 0;
        for (int i = 0; i < 60 * 200 && (half == 0 || want == 0); ++i) {
            double h = left / (base - boxes);
            if (h > 0.408) h = 0.408 + (left - 0.408 * (base - boxes)) / base;
            const double side = std::min(h, 0.4), root = std::sqrt(2 * 9.81);
            const double q = 0.6 * 0.003 * root * (1.4 * std::sqrt(h) + 2 * 2 / 3.0 * (std::pow(h, 1.5) - std::pow(h - side, 1.5)));
            left -= q / 60;
            if (want == 0 && left < 0.25 * full) want = i / 60.0;
            s.step(kDt, &w); w.step(kDt);
            if (half == 0 && litres(s, v) < 250 * full) half = i / 60.0;
        }
        std::printf("empties %s: three quarters in %.1f s, formula %.1f s\n", liquid ? "liquid" : "columns", half, want);
        CHECK(std::fabs(half / want - 1) < 0.06, "%f against %f", half, want);
        CHECK(s.volumeUnits() == s.inflowUnits(), "account");
    }
}

// Water and body alone in space: what one gives the other gets. And its weight on a scale.
static void momentum() {
    World w; w.params.gravity = {0, -kG, 0};
    WaterSurface s = yard(-4);
    BodyDef b; b.position = {0, 5, 0}; b.allowSleep = false; b.lockAngular = 7;
    const int body = w.createBody(b);
    walls(w, body, kBed); w.setMass(body, 600);
    const int v = bedOf(w, s, body);
    s.setLiquidVessel(v);
    s.giveVessel(v, int64_t(0.35 / s.unitVolume()));
    w.setGravityScale(body, 1);
    double push = 0, mx = 0, my = 0;
    for (int i = 0; i < 480; ++i) {   // held up by a force: weight of both
        w.applyForce(body, {i < 40 ? 1500.0f : 0.0f, (600 + float(litres(s, v))) * kG, 0});
        push += i < 40 ? 1500.0 / 60 : 0;
        s.step(kDt, &w); w.step(kDt);
        if (i >= 240) { mx += double(w.linearVelocity(body).x) / 240; my += double(w.linearVelocity(body).y) / 240; }
    }
    const Vec3 u{float(mx), float(my), 0};   // the mean of four seconds: it still swings
    std::printf("momentum: %.3f m/s, expected %.3f; up %.3f; %.0f l\n", double(u.x), push / 950, double(u.y), litres(s, v));
    CHECK(std::fabs(double(u.x) - push / 950) < 0.06, "%f", double(u.x));
    CHECK(std::fabs(u.y) < 0.05f, "%f", double(u.y));
}

// At 15 m/s it runs out as at rest: what is behind the car stays behind. (The bed once drove over its own drops and never emptied.)
static void leavesBehind() {
    double left[2] = {};
    for (int fast = 0; fast < 2; ++fast) {
        World w; WaterSurface s = yard(-4);
        BodyDef b; b.type = BodyType::Kinematic; b.position = {0, 0, fast ? -11.0 : 0.0};
        const int body = w.createBody(b);
        walls(w, body, kBed);
        VesselDef d;
        d.gaps[0] = {{-0.7f, -kBed.y, -kBed.z - 0.05f}, {0.7f, -kBed.y, -kBed.z - 0.05f}, 0.02f, {0, -1, -0.35f}};
        const int v = bedOf(w, s, body, d);
        s.setLiquidVessel(v);
        s.giveVessel(v, int64_t(0.4 / s.unitVolume()));
        w.setLinearVelocity(body, {0, 0, fast ? 15.0f : 0.0f});
        for (int i = 0; i < 80; ++i) { s.step(kDt, &w); w.step(kDt); }
        left[fast] = litres(s, v);
        CHECK(s.volumeUnits() == s.inflowUnits(), "account");
    }
    std::printf("out of 400 l after 1.3 s: %.1f l at rest, %.1f l at 15 m/s\n", left[0], left[1]);
    CHECK(400 - left[0] > 20, "nothing ran out: %f", left[0]);
    CHECK(std::fabs((400 - left[1]) / (400 - left[0]) - 1) < 0.1, "%f against %f", left[1], left[0]);
}

int main() { drive(); empties(); leavesBehind(); momentum(); return finish("water3d_tub"); }
