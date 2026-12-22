// Cloth and ropes against formulas: how far they hang, swing, stretch, brake in the air, what they
// carry, when they tear, and that nothing falls through or appears from nothing.
#include <cmath>
#include <cstdio>

#include "check.h"
#include "d3/physics/d3/soft.h"

using namespace d3;
using namespace d3::phys::dim3;

static constexpr float kDt = 1.0f / 60.0f, kG = 9.81f;
static const Quat kFlat = axisAngle({1, 0, 0}, -1.5707963f);  // a cloth that lies in XZ

static Vec3 pinSum(const SoftWorld& s, int o) {
    Vec3 f;
    for (int i = 0; i < s.view(o).vertices; ++i) if (s.pinned(o, i)) f += s.pinForce(o, i);
    return f;
}
static void border(SoftWorld& s, int c, int nx, int ny) {
    for (int i = 0; i < nx * ny; ++i) if (i % nx == 0 || i % nx == nx - 1 || i / nx == 0 || i / nx == ny - 1) s.pin(c, i);
}
static void corners(SoftWorld& s, int c, int nx, int ny) {
    for (int i : {0, nx - 1, nx * (ny - 1), nx * ny - 1}) s.pin(c, i);
}
static float largestStretch(const SoftWorld& s, int c, int nx, int ny, float cell) {
    const SoftView v = s.view(c);
    float most = 0;
    for (int i = 0; i < nx * ny; ++i) {
        if (i % nx) most = std::fmax(most, length(v.at(i) - v.at(i - 1)) / cell);
        if (i / nx) most = std::fmax(most, length(v.at(i) - v.at(i - nx)) / cell);
    }
    return most;
}

int main() {
    // 1. A hanging rope is a catenary: length L between points D apart gives L = 2a sinh(D / 2a),
    //    sag = a (cosh(D / 2a) - 1), tension in the middle = weight per metre * a.
    {
        World w; SoftWorld s; RopeDef d; d.thickness = 0.01f; d.stretch = 1e7f; d.damping = 0.6f;
        const int r = s.addRope(d, {-4, 10, 0}, {4, 10, 0}, 200, 10.0f), end = s.ropeEnd(r);
        s.pin(r, 0); s.pin(r, end);
        for (int i = 0; i < 1800; ++i) s.step(w, kDt);
        double a = 3;
        for (int k = 0; k < 60; ++k) { const double f = 2 * a * std::sinh(4 / a) - 10, g = 2 * std::sinh(4 / a) - 8 / a * std::cosh(4 / a); a -= f / g; }
        const double sag = a * (std::cosh(4 / a) - 1), weight = double(s.mass(r)) * double(kG);
        const double got = 10 - s.vertex(r, end / 2).y;
        const Vec3 f = s.pinForce(r, 0);
        std::printf("catenary: sag %.4f (%.4f), tension %.3f (%.3f), pin %.3f (%.3f)\n", got, sag, double(s.tension(r, end / 2)), weight / 10 * a, double(-f.y), weight / 2);
        CHECK(std::fabs(got - sag) < 0.005, "sag %g, formula %g", got, sag);
        CHECK(std::fabs(double(s.tension(r, end / 2)) / (weight / 10 * a) - 1) < 0.01, "tension in the middle");
        CHECK(std::fabs(double(-f.y) / (weight / 2) - 1) < 0.01, "a pin carries half the weight");
        CHECK(!s.isAwake(r), "a rope at rest sleeps");
    }
    // 2. Stretch under a load is F L / EA at any number of sub-steps and pieces.
    {
        for (int sub : {2, 4, 8, 16}) for (int pieces : {10, 100}) {
            World w; SoftWorld s; s.params.substeps = sub; s.params.enableSleep = false;
            RopeDef d; d.thickness = 0.01f; d.stretch = 5e4f; d.density = 100; d.stretchDamping = 0.02f;
            const int r = s.addRope(d, {0, 10, 0}, {0, 8, 0}, pieces);
            BodyDef bd; bd.position = {0, 7.9f, 0}; bd.density = 1000;
            const int b = w.addBox(bd, {0.25f, 0.1f, 0.25f});   // 50 kg
            s.pin(r, 0); s.pin(r, s.ropeEnd(r), b);
            for (int i = 0; i < 900; ++i) s.step(w, kDt);
            const float load = w.mass(b) * kG, want = load * 2 / 5e4f, got = s.ropeLength(r) - 2;
            std::printf("rope %d pieces, %d sub-steps: stretch %.5f (%.5f), tension %.1f (%.1f)\n", pieces, sub, double(got), double(want), double(s.tension(r, 0)), double(load));
            CHECK(std::fabs(got / want - 1) < 0.08f, "stretch %g, F/k %g at %d sub-steps, %d pieces", double(got), double(want), sub, pieces);
            CHECK(std::fabs(w.linearVelocity(b).y) < 0.01f, "the load does not come to rest");
        }
    }
    // 3. Pendulum: a heavy bob on a light rope, T = 2 pi sqrt(L / g).
    {
        World w; SoftWorld s; s.params.enableSleep = false; s.params.airDensity = 0;
        RopeDef d; d.damping = 0; d.density = 50; d.thickness = 0.005f;
        const float L = 1.0f, amp = 0.1f;
        BodyDef bd; bd.position = {L * std::sin(amp), -L * std::cos(amp), 0}; bd.density = 8000;
        const int b = w.addSphere(bd, 0.05f), r = s.addRope(d, {0, 0, 0}, bd.position, 20);
        s.pin(r, 0); s.pin(r, s.ropeEnd(r), b);
        double first = 0, last = 0; int crossings = 0; float old = bd.position.x > 0 ? 1.0f : -1.0f;
        for (int i = 0; i < 1200; ++i) {
            s.step(w, kDt);
            const float x = w.position(b).x;
            if (old * x < 0) { const double t = i + 1 - double(x / (x - old)); if (!crossings) first = t; last = t; ++crossings; }
            old = x;
        }
        const double T = 2 * (last - first) / (crossings - 1) / 60, want = 2 * 3.14159265 * std::sqrt(double(L) / double(kG));
        std::printf("pendulum: %.4f s (%.4f)\n", T, want);
        CHECK(std::fabs(T / want - 1) < 0.01, "period %g, formula %g", T, want);
    }
    // 4. A cloth that hangs from its top edge: its weight at the pins, its length W L / 2 / (E b).
    {
        World w; SoftWorld s; ClothDef d; d.stretch = 200; d.density = 0.4f; d.shear = 0;  // the diagonals would carry too
        const int N = 33, c = s.addCloth(d, {0, 3, 0}, {}, N, N, 1, 2);
        for (int i = 0; i < N; ++i) s.pin(c, i);
        for (int i = 0; i < 1200; ++i) s.step(w, kDt);
        const double W = double(s.mass(c) * kG), got = 4 - s.vertex(c, N * N - N / 2 - 1).y - 2, want = W * 2 / (2 * 200.0);
        std::printf("hanging cloth: longer by %.5f (%.5f), pins %.3f (%.3f)\n", got, want, double(-pinSum(s, c).y), W);
        CHECK(std::fabs(got / want - 1) < 0.05, "stretch under its own weight %g, formula %g", got, want);
        CHECK(std::fabs(double(-pinSum(s, c).y) / W - 1) < 0.01, "weight at the pins");
    }
    // 5. A sheet that falls flat reaches v = sqrt(2 m g / (rho Cd A)).
    {
        World w; SoftWorld s; ClothDef d; d.damping = 0;
        const int c = s.addCloth(d, {0, 100, 0}, kFlat, 17, 17, 1, 1);
        for (int i = 0; i < 240; ++i) s.step(w, kDt);
        const float v = -s.momentum(c).y / s.mass(c), want = std::sqrt(2 * 0.2f * kG / (1.2f * d.drag));
        std::printf("falling sheet: %.4f m/s (%.4f)\n", double(v), double(want));
        CHECK(std::fabs(v / want - 1) < 0.02f, "terminal speed %g, formula %g", double(v), double(want));
    }
    // 6. A ball hits a free cloth in space: momentum is only passed on.
    {
        World w; w.params.gravity = {0, 0, 0}; SoftWorld s; s.params.airDensity = 0;
        ClothDef d; d.damping = 0; const int c = s.addCloth(d, {0, 0, 0}, {}, 33, 33, 1, 1);
        BodyDef bd; bd.position = {0.1f, 0.05f, -0.5f}; bd.linearVelocity = {0, 0, 10}; bd.density = 100;
        const int b = w.addSphere(bd, 0.15f);
        const Vec3 p0 = w.linearVelocity(b) * w.mass(b);
        for (int i = 0; i < 40; ++i) s.step(w, kDt);
        const Vec3 pb = w.linearVelocity(b) * w.mass(b), pc = s.momentum(c), sum = pb + pc;
        std::printf("ball %.4f + cloth %.4f = %.4f of %.4f kg m/s\n", double(pb.z), double(pc.z), double(sum.z), double(p0.z));
        CHECK(pc.z > 0.02f * p0.z, "the cloth was not moved");
        CHECK(length(sum - p0) < 0.005f * p0.z, "momentum %g %g %g, was %g", double(sum.x), double(sum.y), double(sum.z), double(p0.z));
    }
    // 7. Balls and boxes on a cloth held at its border: they stay on it, at rest, and it carries them.
    {
        struct Case { float mass, stretch; bool box, all; };
        for (const Case& k : {Case{1, 2e4f, false, true}, {20, 2e4f, false, true}, {1, 2e4f, true, false}, {50, 2e5f, true, true}}) {
            World w; SoftWorld s; ClothDef d; d.stretch = k.stretch; const int N = 33;
            const int c = s.addCloth(d, {0, 2, 0}, kFlat, N, N, 2, 2);
            if (k.all) border(s, c, N, N); else corners(s, c, N, N);
            BodyDef bd; bd.position = {0.05f, 2.4f, 0.03f};
            int b;
            if (k.box) { bd.density = k.mass / 0.064f; b = w.addBox(bd, {0.2f, 0.2f, 0.2f}); }
            else { bd.density = k.mass / (4.18879f * 0.008f); b = w.addSphere(bd, 0.2f); }
            float low = 10, most = 0, energy = 0;
            for (int i = 0; i < 900; ++i) {
                s.step(w, kDt);
                low = std::fmin(low, w.position(b).y);
                most = std::fmax(most, largestStretch(s, c, N, N, 2.0f / 32));
                energy = std::fmax(energy, k.mass * (kG * (w.position(b).y - 2.4f) + 0.5f * lengthSq(w.linearVelocity(b))));
            }
            Vec3 f; for (int i = 0; i < 60; ++i) { s.step(w, kDt); f += pinSum(s, c) * (1 / 60.0f); }
            const float want = (k.mass + s.mass(c)) * kG;
            std::printf("%s %g kg: lowest %.3f, now %.3f (v %.3f), stretch %.3f, pins %.2f (%.2f), energy gained %.4f J\n", k.box ? "box" : "ball", double(k.mass), double(low), double(w.position(b).y),
                        double(length(w.linearVelocity(b))), double(most), double(-f.y), double(want), double(energy));
            CHECK(low > 1.0f, "it fell through");
            CHECK(std::fabs(-f.y / want - 1) < 0.05f, "pins carry %g of %g N", double(-f.y), double(want));
            CHECK(energy < 0.02f * k.mass * kG, "energy from nothing");
        }
    }
    return finish("soft3d");
}
