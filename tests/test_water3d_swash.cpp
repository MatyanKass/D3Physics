// The columns of water in an open vessel against theory: period of the first wave along both sides, steady tilt under
// acceleration and in a turn, a dam break on a dry floor, blocks on the floor, a bump, films that come to rest, thrown on its side.
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <vector>

#include "d3/physics/d3/water3d.h"
#include "d3/physics/d3/world.h"
#include "check.h"

using namespace d3;
using namespace d3::phys::dim3;

static const float kDt = 1 / 60.0f, kG = 9.81f;
static constexpr int kN = Vessel::kCells;

struct Tank {
    World w;
    WaterSurface s;
    int body = -1, vessel = -1;
    static WaterDesc desc() { WaterDesc d; d.cell = 0.25f; d.nx = d.nz = 64; return d; }
    Tank(Vec3 half, float volume, VesselDef v = {}, Quat turn = {}) : s(desc()) {
        s.setGround([](double, double) { return -3.0; });
        BodyDef b; b.type = BodyType::Kinematic; b.position = {0, 2, 0}; b.rotation = turn;
        body = w.addBox(b, {half.x + 0.05f, 0.05f, half.z + 0.05f});
        v.body = body; v.half = half;
        vessel = s.addVessel(v);
        s.giveVessel(vessel, int64_t(double(volume) / s.unitVolume()));
    }
    const Vessel& v() const { return s.vessels()[size_t(vessel)]; }
    void step(Vec3 velocity = {}, Vec3 spin = {}) { w.setLinearVelocity(body, velocity); w.setAngularVelocity(body, spin); s.step(kDt, &w); w.step(kDt); }
    int64_t outside() const { return s.volumeUnits() - s.inflowUnits(); }
    float high(int i, int j) const { const size_t k = size_t(i + kN * j); return v().floor[k] + v().deep[k]; }
    double inside() const { double sum = 0; for (float d : v().deep) sum += double(d); return sum * double(4 * v().def.half.x * v().def.half.z) / (kN * kN); }
};

// Along x and z, shallow and deep: T = 2 pi / sqrt(g k tanh(k h)). The free swing keeps its size for several turns.
static void period() {
    for (float L : {0.6f, 1.6f, 4.0f}) for (float h : {0.05f, 0.2f, 0.9f}) for (bool alongX : {true, false}) {
        if (h > L) continue;
        const float wide = 0.7f;
        Tank t({alongX ? L / 2 : wide / 2, 0.6f, alongX ? wide / 2 : L / 2}, L * wide * h);
        t.s.params.damping = 0;
        const int push = std::max(4, int(0.1f * L / std::sqrt(kG * h) / kDt));
        float last = 0; double first = -1, end = -1; int turns = 0; float early = 0, late = 0;
        const double k = 3.14159265 / double(L), want = 6.2831853 / std::sqrt(double(kG) * k * std::tanh(k * double(h)));
        for (int i = 0; i < push + int(6.5 * want * 60); ++i) {
            const float speed = i < push ? 0.02f * L : 0;
            t.step(alongX ? Vec3{speed, 0, 0} : Vec3{0, 0, speed});
            float x = 0;   // the first wave of the surface
            for (int a = 0; a < kN; ++a) { const double c = std::cos(3.14159265 * (a + 0.5) / kN); x += float(c) * (alongX ? t.high(a, 7) : t.high(7, a)); }
            if (i > push + 2 && last < 0 && x >= 0) { const double at = double(i) - double(x / (x - last)); if (first < 0) first = at; else { end = at; ++turns; } }
            const double when = double(i - push) / 60 / want;
            if (when > 0 && when < 1.2) early = std::max(early, std::fabs(x));
            if (when > 5) late = std::max(late, std::fabs(x));
            last = x;
        }
        const double is = turns ? (end - first) / turns / 60 : 0;
        CHECK(std::fabs(is - want) < 0.02 * want, "%.1f m along %s, %.2f m deep: period %.3f s, theory %.3f", double(L), alongX ? "x" : "z", double(h), is, want);
        CHECK(late > (h < 0.1f ? 0.3f : 0.4f) * early && late < 1.02f * early, "the swing goes from %.4f to %.4f in 5 turns", double(early), double(late));
    }
}

// Held in an acceleration a the surface leans by atan(a / g); on a slope it is level; in a turn it is a part of a paraboloid.
static void tilt() {
    for (float a : {1.0f, 4.0f}) {
        Tank t({0.8f, 0.6f, 0.8f}, 1.6f * 1.6f * 0.35f);
        t.s.params.damping = 1;
        float speed = 0, now = 0;
        for (int i = 0; i < 1500; ++i) { now = std::min(a, now + 0.02f); speed += now * kDt; t.step({0, 0, speed}); }
        const float slope = (t.high(8, 2) - t.high(8, 13)) / (11 * 1.6f / kN);
        CHECK(std::fabs(slope - a / kG) < 0.01f, "at %.0f m/s^2 the surface leans %.4f, a / g is %.4f", double(a), double(slope), double(a / kG));
        CHECK(std::fabs(t.v().normal.z - (a / kG) / std::sqrt(1 + a * a / kG / kG)) < 0.01f, "normal %.3f", double(t.v().normal.z));
    }
    Tank t({0.8f, 0.6f, 0.8f}, 0.5f, {}, axisAngle({1, 0, 0}, 0.3f));
    t.s.params.damping = 1;
    for (int i = 0; i < 1500; ++i) t.step();
    CHECK(t.v().normal.y > 0.99999f, "on a slope of 0.3 it is level: normal %.4f %.4f %.4f", double(t.v().normal.x), double(t.v().normal.y), double(t.v().normal.z));
    Tank r({0.8f, 0.6f, 0.8f}, 1.6f * 1.6f * 0.3f);
    r.s.params.damping = 1;
    const float spin = 2.5f;
    for (int i = 0; i < 2400; ++i) r.step({}, {0, spin * std::min(1.0f, float(i) / 1200), 0});
    const float x0 = 0.05f, x1 = (12.5f / kN - 0.5f) * 1.6f, want = spin * spin / (2 * kG) * (x1 * x1 - x0 * x0), is = r.high(12, 8) - r.high(8, 8);
    CHECK(std::fabs(is - want) < 0.05f * want, "spinning it stands %.4f m higher 0.45 m out, theory %.4f", double(is), double(want));
}

// Ritter 1892: behind a dam that is gone, h = (2 c - x / t)^2 / (9 g); 4/9 of the depth stands at the dam. Where 2 % of the depth
// stands runs with (2 - 3 sqrt(0.02)) c = 1.58 c. Sixteen columns of first order are slower at the thin tip: 1.3 c.
static void damBreak() {
    const float L = 4, h = 0.4f, c = std::sqrt(kG * h);
    VesselDef d; d.blocks[0] = {};
    Tank t({L / 2, 0.8f, 0.5f}, 0, d);
    t.s.params.damping = 0;
    t.step();
    for (int j = 0; j < 40; ++j) for (int i = 0; i < 40; ++i) {   // half full, as drops that rest on the floor
        SprayDrop r; r.position = {-L / 2 + (i + 0.5) * L / 80, 2 - 0.8 + 0.01, -0.5 + (j + 0.5) / 40.0};
        r.units = int32_t(double(h) * double(L / 2) / 1600 / t.s.unitVolume()); r.radius = 0.005f; r.held = 1;
        t.s.addDrop(r);
    }
    t.step();
    const double all = t.inside();
    CHECK(std::fabs(all - double(h * L / 2)) < 0.002, "%.4f m^3 in it", all);
    double front0 = 0, front1 = 0; float dam = 0; int n = 0;
    for (int i = 1; i <= 26; ++i) {   // a wave from the wall is back at the dam after 60 steps
        t.step();
        int far = 0;
        for (int a = 0; a < kN; ++a) if (t.high(a, 8) > 0.02f * h) far = a;
        const float over = t.high(far, 8), before = t.high(far - 1, 8);
        const double at = (far + double(over / (over + before))) / kN * double(L) - double(L) / 2;
        if (i == 8) front0 = at;
        if (i == 26) front1 = at;
        if (i >= 14) { dam += 0.5f * (t.high(7, 8) + t.high(8, 8)); ++n; }
    }
    const double speed = (front1 - front0) / (18.0 / 60);
    std::printf("dam break: front %.2f c, %.3f of the depth at the dam\n", speed / double(c), double(dam / float(n) / h));
    CHECK(speed > 1.25 * double(c) && speed < 1.65 * double(c), "front %.2f m/s, 1.58 c is %.2f", speed, 1.58 * double(c));
    CHECK(std::fabs(dam / float(n) / h - 4 / 9.0f) < 0.04f, "%.3f of the depth at the dam, Ritter 0.444", double(dam / float(n) / h));
}

// A block on the floor takes its place away; low water stands around it, nothing under it; what falls on it runs down.
static void blocks() {
    VesselDef d; d.blocks[0] = {0.5f, 0, 0.3f, 0.4f, 0.4f};
    Tank t({0.8f, 0.5f, 0.8f}, 0.3f, d);
    CHECK(std::fabs(t.v().capacity - (1.6f * 1.6f - 0.6f * 0.8f) * 1 - 0.6f * 0.8f * 0.6f) < 0.03f, "%.3f m^3 fit in", double(t.v().capacity));
    for (int i = 0; i < 600; ++i) t.step();
    int solid = 0, wet = 0;
    for (size_t k = 0; k < t.v().floor.size(); ++k) if (t.v().floor[k] > 0) { ++solid; wet += t.v().deep[k] > 0; }
    CHECK(solid == 6 * 8 && wet == 0, "%d columns of the block, %d wet", solid, wet);
    CHECK(std::fabs(t.high(2, 2) - 0.3f / (1.6f * 1.6f - solid * 0.01f)) < 0.001f, "it stands %.4f m high", double(t.high(2, 2)));
    const int64_t all = t.outside();
    for (int i = 0; i < 20; ++i) { SprayDrop r; r.position = {0.5, 2 - 0.5 + 0.41, 0.01 * i}; r.units = int32_t(0.0002 / t.s.unitVolume()); r.radius = 0.01f; r.held = 1; t.s.addDrop(r); }
    t.step();
    double on = 0; for (size_t k = 0; k < t.v().floor.size(); ++k) if (t.v().floor[k] > 0) on += double(t.v().deep[k]) * 0.01;
    CHECK(on > 0.003, "%.2f litres fell on it", 1000 * on);
    for (int i = 0; i < 900; ++i) t.step();
    on = 0; for (size_t k = 0; k < t.v().floor.size(); ++k) if (t.v().floor[k] > 0) on += double(t.v().deep[k]) * 0.01;
    CHECK(on < 0.0015, "%.2f litres are still on it", 1000 * on);
    CHECK(t.outside() == all, "account off by %lld", (long long)(t.outside() - all));
}

// Driven hard to and fro, over bumps, spinning, tipped over and back: no volume lost, columns and the whole agree, numbers stay sane;
// then it comes to rest, level, and a small rest of water is a film and dry places.
static void rough() {
    VesselDef d; d.blocks[0] = {-0.7f, 0.1f, 0.15f, 0.4f, 0.4f}; d.blocks[1] = {0.7f, 0.1f, 0.15f, 0.4f, 0.4f}; d.rim[3] = 9;
    Tank t({0.8f, 0.25f, 0.8f}, 0.35f, d);
    const int64_t all = t.outside();
    double worst = 0; float fastest = 0, last = 0;
    for (int i = 0; i < 1500; ++i) {
        const float s = float(i) * kDt;
        t.step({3 * std::sin(3 * s), i < 900 ? 1.2f * std::sin(23 * s) : 0, 4 * std::sin(2.1f * s)}, {i < 900 ? 0.8f * std::sin(5 * s) : i < 1000 ? 1.5f : i < 1100 ? -1.5f : 0, 0, 0});
        const double is = t.inside(), want = double(t.v().units) * t.s.unitVolume();
        worst = std::max(worst, std::fabs(is - want) / std::max(want, 1e-4));
        for (float q : t.v().deep) fastest = std::max(fastest, q);
        CHECK(t.outside() == all, "step %d: account off by %lld", i, (long long)(t.outside() - all));
        CHECK(std::isfinite(t.v().normal.x) && std::isfinite(t.v().force.y), "step %d", i);
        last = t.v().volume;
    }
    std::printf("rough drive: columns and whole differ by %.1e, highest water %.2f m, %.1f of 350 litres stayed\n", worst, double(fastest), double(last * 1000));
    CHECK(worst < 1e-3, "columns and the whole differ by %g", worst);
    CHECK(fastest < 1.5f, "water %.2f m high", double(fastest));

    Tank p({0.8f, 0.25f, 0.8f}, 0.0f, d);
    p.step();
    for (int i = 0; i < 100; ++i) { SprayDrop r; r.position = {0.05, 2 - 0.24, -0.35}; r.units = int32_t(0.00002 / p.s.unitVolume()); r.radius = 0.01f; r.held = 1; p.s.addDrop(r); for (int n = 0; n < 6; ++n) p.step(); }
    for (int i = 0; i < 1200; ++i) p.step();
    int wet = 0; for (float q : p.v().deep) wet += q > 0;
    CHECK(wet > 4 && wet < 120, "2 litres on a dry floor wet %d of 256 columns", wet);
    const std::vector<float> before = p.v().deep;
    for (int i = 0; i < 60; ++i) p.step();
    CHECK(p.v().deep == before, "it lies still");
}

// Only a report: a vessel under way, one at rest, an empty one.
static void cost() {
    for (int kind = 0; kind < 3; ++kind) {
        Tank t({0.8f, 0.25f, 0.8f}, kind == 2 ? 0 : 0.3f), none({0.8f, 0.25f, 0.8f}, 0);
        none.s.removeVessel(none.vessel);
        const auto run = [&](Tank& q) {
            double best = 1e9;
            for (int r = 0; r < 5; ++r) {
                const auto a = std::chrono::steady_clock::now();
                for (int i = 0; i < 200; ++i) { q.w.setLinearVelocity(q.body, {kind == 0 ? std::sin(float(i) * 0.05f) : 0, 0, 0}); q.s.step(kDt, &q.w); }
                best = std::min(best, std::chrono::duration<double>(std::chrono::steady_clock::now() - a).count() / 200 * 1e6);
            }
            return best;
        };
        for (int i = 0; i < 1500; ++i) t.step();
        const double with = run(t), without = run(none);
        std::printf("%s: %.1f us a step\n", kind == 0 ? "swashing" : kind == 1 ? "at rest" : "empty", with - without);
    }
}

int main() {
    period(); tilt(); damBreak(); blocks(); rough(); cost();
    return finish("water3d_swash");
}
