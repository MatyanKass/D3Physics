// Solid bodies, balloons, wires, hair, tears and dents against formulas.
#include <cmath>
#include <cstdio>

#include "check.h"
#include "d3/core/detmath.h"
#include "d3/physics/d3/soft.h"

using namespace d3;
using namespace d3::phys::dim3;

static constexpr float kDt = 1.0f / 60.0f, kG = 9.81f;
static const Quat kFlat = axisAngle({1, 0, 0}, -1.5707963f);

static void ball(float R, int around, int up, std::vector<Vec3>& v, std::vector<uint32_t>& t) {
    v.push_back({0, R, 0});
    for (int j = 1; j < up; ++j) for (int i = 0; i < around; ++i) {
        const float a = kPi * float(j) / float(up), b = 2 * kPi * float(i) / float(around);
        v.push_back({R * det::sin(a) * det::cos(b), R * det::cos(a), R * det::sin(a) * det::sin(b)});
    }
    v.push_back({0, -R, 0});
    const auto id = [&](int j, int i) { return uint32_t(j == 0 ? 0 : (j == up ? 1 + (up - 1) * around : 1 + (j - 1) * around + i % around)); };
    for (int j = 0; j < up; ++j) for (int i = 0; i < around; ++i) {
        if (j > 0) for (uint32_t k : {id(j, i), id(j, i + 1), id(j + 1, i)}) t.push_back(k);
        if (j < up - 1) for (uint32_t k : {id(j, i + 1), id(j + 1, i + 1), id(j + 1, i)}) t.push_back(k);
    }
}
static float volumeOf(const Vec3* v, const std::vector<uint32_t>& t) {
    float sum = 0;
    for (size_t i = 0; i + 2 < t.size(); i += 3) sum += dot(v[t[i]], cross(v[t[i + 1]], v[t[i + 2]])) / 6;
    return sum;
}

int main() {
    // 1. A bar of rubber pulled by a weight: longer by F L / (E A).
    {
        World w; SoftWorld s; s.params.enableSleep = false; SoftBodyDef d; d.young = 2e5f; d.poisson = 0.3f; d.density = 200;
        const int r = s.addSoftBox(d, {0, 2, 0}, {}, {0.1f, 0.5f, 0.1f}, 2, 10, 2);
        BodyDef bd; bd.position = {0, 1.4f, 0}; bd.density = 10 / (0.2f * 0.2f * 0.2f); const int b = w.addBox(bd, {0.1f, 0.1f, 0.1f});
        const int n = s.view(r).vertices;
        for (int i = 0; i < n; ++i) { const float y = float(s.vertex(r, i).y); if (y > 2.49f) s.pin(r, i); else if (y < 1.51f) s.pin(r, i, b); }
        for (int i = 0; i < 900; ++i) s.step(w, kDt);
        const float load = (w.mass(b) + s.mass(r) / 2) * kG, want = load / (2e5f * 0.04f), got = 1.4f - w.position(b).y;
        std::printf("rubber bar: longer by %.5f (%.5f)\n", double(got), double(want));
        CHECK(std::fabs(got / want - 1) < 0.08f, "stretch %g, formula %g", double(got), double(want));
    }
    // 2. A jelly cube falls: free fall first, then its volume stays, it comes to rest and falls asleep.
    {
        World w; w.params.groundPlane = true; SoftWorld s; SoftBodyDef d; d.young = 2e4f; d.poisson = 0.48f;
        const int o = s.addSoftBox(d, {0, 2, 0}, axisAngle(normalize(Vec3{1, 0, 1}), 0.4f), {0.25f, 0.25f, 0.25f}, 4, 4, 4);
        const float v0 = s.volume(o); float lo = v0, hi = v0, deepest = 1;
        CHECK(std::fabs(v0 - 0.125f) < 1e-4f && std::fabs(s.mass(o) - 125) < 0.1f, "volume %g, mass %g", double(v0), double(s.mass(o)));
        for (int i = 0; i < 30; ++i) s.step(w, kDt);
        const float fell = 2 - float(s.centerOfMass(o).y), t = 0.5f, want = 0.5f * kG * t * t;
        CHECK(std::fabs(fell / want - 1) < 0.05f, "fell %g m in half a second, formula %g", double(fell), double(want));
        for (int i = 0; i < 870; ++i) {
            s.step(w, kDt);
            lo = std::fmin(lo, s.volume(o)); hi = std::fmax(hi, s.volume(o));
            const SoftView v = s.view(o);
            for (int k = 0; k < v.vertices; ++k) deepest = std::fmin(deepest, float(s.vertex(o, k).y));
        }
        std::printf("jelly: fell %.4f (%.4f), volume %.4f .. %.4f of %.4f, lowest %.4f, asleep %d\n", double(fell), double(want), double(lo), double(hi), double(v0), double(deepest), !s.isAwake(o));
        // A front at speed v squeezes a material with sound speed c by v / c at most (c^2 = K / rho);
        // at rest its own weight squeezes it by rho g H / 2 K on average.
        const float K = 2e4f / (3 * (1 - 2 * 0.48f)), hit = std::sqrt(2 * kG * 1.7f), squeezed = 1 - lo / v0, rest = 1 - s.volume(o) / v0;
        std::printf("jelly: squeezed by %.3f in the impact (at most %.3f), %.4f at rest (about %.4f)\n", double(squeezed), double(hit / std::sqrt(K / 1000)), double(rest), double(1000 * kG * 0.25f / K));
        CHECK(squeezed < hit / std::sqrt(K / 1000) && hi < 1.04f * v0, "volume between %g and %g of %g", double(lo), double(hi), double(v0));
        CHECK(rest > 0 && rest < 0.03f, "volume at rest %g of %g", double(s.volume(o)), double(v0));
        CHECK(deepest > 0, "it sank into the ground: %g", double(deepest));
        CHECK(!s.isAwake(o), "it does not fall asleep");
    }
    // 3. A soft cube and a hard one collide in space.
    {
        World w; w.params.gravity = {0, 0, 0}; SoftWorld s; SoftBodyDef d; d.damping = 0; d.friction = 0;
        const int o = s.addSoftBox(d, {0, 0, 0}, {}, {0.2f, 0.2f, 0.2f}, 4, 4, 4);
        BodyDef bd; bd.position = {-1, 0.05f, 0}; bd.linearVelocity = {4, 0, 0}; const int b = w.addBox(bd, {0.2f, 0.2f, 0.2f});
        const float p0 = w.mass(b) * 4, e0 = p0 * 2;
        for (int i = 0; i < 60; ++i) s.step(w, kDt);
        const Vec3 p = s.momentum(o) + w.linearVelocity(b) * w.mass(b);
        const float e = 0.5f * s.mass(o) * lengthSq(s.momentum(o) * (1 / s.mass(o))) + 0.5f * w.mass(b) * lengthSq(w.linearVelocity(b));
        std::printf("soft and hard cube: momentum %.3f of %.3f, speeds %.3f and %.3f, energy %.0f of %.0f J\n", double(p.x), double(p0), double(s.momentum(o).x / s.mass(o)), double(w.linearVelocity(b).x), double(e), double(e0));
        CHECK(length(p - Vec3{p0, 0, 0}) < 0.01f * p0, "momentum %g %g %g of %g", double(p.x), double(p.y), double(p.z), double(p0));
        CHECK(s.momentum(o).x / s.mass(o) > w.linearVelocity(b).x, "they do not part");
        CHECK(e < e0, "energy from nothing");
    }
    // 4. Rubber springs back, clay stays bent.
    {
        float height[2];
        for (int clay = 0; clay < 2; ++clay) {
            World w; w.params.groundPlane = true; SoftWorld s; SoftBodyDef d; d.young = 5e4f; if (clay) d.yield = 0.02f;
            const int o = s.addSoftBox(d, {0, 0.21f, 0}, {}, {0.2f, 0.2f, 0.2f}, 4, 4, 4);
            BodyDef bd; bd.position = {0, 0.6f, 0}; bd.density = 60 / 0.05f; const int b = w.addBox(bd, {0.25f, 0.1f, 0.5f});
            for (int i = 0; i < 180; ++i) s.step(w, kDt);
            const float pressed = w.position(b).y;
            w.destroyBody(b);
            for (int i = 0; i < 240; ++i) s.step(w, kDt);
            float top = 0; for (int i = 0; i < s.view(o).vertices; ++i) top = std::fmax(top, float(s.vertex(o, i).y));
            height[clay] = top;
            std::printf("%s: plate at %.3f, height afterwards %.4f, volume %.4f of 0.064\n", clay ? "clay" : "rubber", double(pressed), double(top), double(s.volume(o)));
        }
        CHECK(height[0] > 0.38f, "rubber is %g high instead of 0.4", double(height[0]));
        CHECK(height[1] < 0.36f, "clay sprang back to %g", double(height[1]));
    }
    // 5. A balloon: the gas law, and a plate that lies on it presses a flat of area weight / pressure.
    {
        std::vector<Vec3> v; std::vector<uint32_t> t; ball(0.5f, 32, 16, v, t);
        World w; w.params.gravity = {0, 0, 0}; SoftWorld s; s.params.enableSleep = false; ClothDef d; d.pressure = 2000; d.stretch = 2e4f;
        const int o = s.addClothMesh(d, {0, 3, 0}, {}, v.data(), int(v.size()), t.data(), int(t.size() / 3));
        const float v0 = s.volume(o);
        CHECK(std::fabs(v0 - volumeOf(v.data(), t)) < 1e-3f, "volume of the skin %g", double(v0));
        for (int i = 0; i < 300; ++i) s.step(w, kDt);
        // Laplace: p = 2 T / R, T = stretch * strain (threads along both directions)
        const float grown = std::cbrt(s.volume(o) / v0) - 1, inside = (101325 + 2000) * v0 / s.volume(o) - 101325, skin = 2 * 2e4f * grown / (0.5f * (1 + grown));
        std::printf("balloon: grown by %.4f, pressure left %.0f Pa, skin balances %.0f Pa\n", double(grown), double(inside), double(skin));
        // (air + p0) / (1 + g)^3 - air = 2 E g / R for small g.
        const float should = 2000 / (2 * 2e4f / 0.5f + 3 * (101325 + 2000));
        std::printf("balloon: formula %.4f\n", double(should));
        CHECK(grown > 0.9f * should && grown < 1.25f * should, "grown by %g, formula %g", double(grown), double(should));
        std::printf("balloon: drifts with %.5f m/s after 5 s\n", double(length(s.momentum(o)) / s.mass(o)));
        // Rounding: a vertex is off by 3e-8 m in each of 4800 sub-steps of 1 ms, always the same way in a thing
        // at rest; the mean of 482 of them is 6 mm/s. (Lost forces would be metres per second.)
        CHECK(length(s.momentum(o)) / s.mass(o) < 6e-3f, "a balloon must not fly off by itself");

        World g; g.params.groundPlane = true; SoftWorld q; q.params.enableSleep = false;
        const int c = q.addClothMesh(d, {0, 0.52f, 0}, {}, v.data(), int(v.size()), t.data(), int(t.size() / 3));
        BodyDef bd; bd.position = {0, 1.15f, 0}; bd.density = 30 / 0.16f; bd.lockAngular = 7; bd.lockLinear = 5; bd.linearDamping = 3; const int b = g.addBox(bd, {1, 0.02f, 1});
        for (int i = 0; i < 600; ++i) q.step(g, kDt);
        const float V = q.volume(c), p = (101325 + 2000) * v0 / V - 101325, want = g.mass(b) * kG / p;
        const SoftView view = q.view(c); const float plate = g.position(b).y - 0.02f - d.thickness;
        // the area between touching and not touching rings belongs half to the flat
        double flat = 0;
        for (int i = 0; i + 2 < view.indexCount; i += 3) {
            const Vec3 A = view.at(int(view.indices[i])), B = view.at(int(view.indices[i + 1])), C = view.at(int(view.indices[i + 2]));
            const float oy = float(view.origin.y); int on = 0; for (Vec3 P : {A, B, C}) on += P.y + oy > plate - 0.002f;
            flat += double(0.5f * length(cross(B - A, C - A)) * float(on) / 3);
        }
        std::printf("plate on it: gas %.0f Pa, flat %.4f m^2 (%.4f), plate at %.3f, speed %.4f\n", double(p), flat, double(want), double(plate), double(g.linearVelocity(b).y));
        // its rim cannot be known better than half the distance of the rings, 0.5 * pi / 16
        const float rim = std::sqrt(float(flat) / 3.14159265f), wanted = std::sqrt(want / 3.14159265f);
        CHECK(std::fabs(rim - wanted) < 0.049f, "radius of the flat %g, formula %g", double(rim), double(wanted));
        CHECK(std::fabs(g.linearVelocity(b).y) < 0.02f, "the plate does not come to rest");
    }
    // 6. Wire: a clamped one bends by w L^4 / 8 EI, a twisted one swings with 2 pi sqrt(I L / GJ).
    {
        World w; SoftWorld s; RopeDef d; d.thickness = 0.005f; d.density = 1000; d.bend = 0.05f; d.stretch = 1e5f; d.damping = 2;
        const int r = s.addRope(d, {0, 1, 0}, {0.51f, 1, 0}, 51);
        s.pin(r, 0); s.pin(r, 1);
        for (int i = 0; i < 1200; ++i) s.step(w, kDt);
        const float perM = s.mass(r) / 0.51f * kG, L = 0.5f, want = perM * L * L * L * L / (8 * 0.05f), got = 1 - float(s.vertex(r, 51).y);
        std::printf("clamped wire: tip lower by %.5f (%.5f)\n", double(got), double(want));
        CHECK(std::fabs(got / want - 1) < 0.08f, "deflection %g, formula %g", double(got), double(want));
    }
    {
        World w; SoftWorld s; s.params.enableSleep = false; RopeDef d; d.thickness = 0.005f; d.density = 200; d.twist = 0.2f; d.damping = 0;
        BodyDef top; top.type = BodyType::Static; top.position = {0, 2.1f, 0}; const int a = w.addBox(top, {0.1f, 0.1f, 0.1f});
        BodyDef bd; bd.position = {0, 0.95f, 0}; bd.density = 1000; bd.angularVelocity = {0, 1, 0}; const int b = w.addBox(bd, {0.2f, 0.05f, 0.2f});
        const int r = s.addRope(d, {0, 2, 0}, {0, 1, 0}, 20); s.pin(r, 0, a); s.pin(r, 20, b);
        const float I = w.mass(b) * (0.16f + 0.16f) / 12, want = 2 * kPi * std::sqrt(I * 1.0f / 0.2f);
        double first = 0, last = 0; int n = 0; float old = 1;
        for (int i = 0; i < 1500; ++i) { s.step(w, kDt); const float x = w.angularVelocity(b).y; if (old * x < 0) { const double T = i + 1 - double(x / (x - old)); if (!n) first = T; last = T; ++n; } old = x; }
        const double T = n > 1 ? 2 * (last - first) / (n - 1) / 60 : 0;
        std::printf("torsion: period %.3f s (%.3f)\n", T, double(want));
        CHECK(std::fabs(T / double(want) - 1) < 0.03, "period %g, formula %g", T, double(want));
    }
    // 7. Ropes break and cloth tears at the force they are made for, not before.
    for (float mass : {50.0f, 75.0f}) {
        World w; SoftWorld s; RopeDef d; d.thickness = 0.01f; d.breakForce = 60 * kG; d.stretch = 1e6f; d.stretchDamping = 0.02f;
        const int r = s.addRope(d, {0, 5, 0}, {0, 3, 0}, 40);
        BodyDef bd; bd.position = {0, 2.9f, 0}; bd.density = mass / 0.008f; bd.gravityScale = 1; const int b = w.addBox(bd, {0.1f, 0.1f, 0.1f});
        s.pin(r, 0); s.pin(r, 40, b);
        int tears = 0; for (int i = 0; i < 300; ++i) { w.setGravityScale(b, std::fmin(1.0f, float(i) / 200)); s.step(w, kDt); tears += int(s.tears().size()); }
        std::printf("rope for 60 kg under %.0f kg: %d tears\n", double(mass), tears);
        CHECK((tears > 0) == (mass > 60), "%d tears under %g kg", tears, double(mass));
        CHECK((w.position(b).y > 2.5f) == (mass < 60), "the load is at %g", double(w.position(b).y));
    }
    for (float mass : {40.0f, 75.0f}) {
        World w; SoftWorld s; ClothDef d; d.tearForce = 60 * kG; d.stretch = 1e5f; d.stretchDamping = 0.02f; const int N = 17;  // 1 m wide
        const int c = s.addCloth(d, {0, 3, 0}, {}, N, N, 1, 1);
        BodyDef bd; bd.position = {0, 2.45f, 0}; bd.density = mass / (1.1f * 0.1f * 0.1f); const int b = w.addBox(bd, {0.55f, 0.05f, 0.05f});
        for (int i = 0; i < N; ++i) { s.pin(c, i); s.pin(c, N * (N - 1) + i, b); }
        int tears = 0; for (int i = 0; i < 360; ++i) { w.setGravityScale(b, std::fmin(1.0f, float(i) / 200)); s.step(w, kDt); tears += int(s.tears().size()); }
        std::printf("cloth for 60 kg/m under %.0f kg/m: %d tears, load at %.3f\n", double(mass), tears, double(w.position(b).y));
        CHECK((tears > 0) == (mass > 60), "%d tears under %g kg/m", tears, double(mass));
        CHECK((w.position(b).y > 2) == (mass < 60), "the load is at %g", double(w.position(b).y));
    }
    // 8. Wind across a stretched cloth: rho / 2 * Cd * A * v^2 at the pins.
    {
        World w; w.params.gravity = {0, 0, 0}; SoftWorld s; s.params.wind = {0, 0, 10}; ClothDef d; d.stretch = 1e5f; d.damping = 1; const int N = 17;
        const int c = s.addCloth(d, {0, 3, 0}, {}, N, N, 1, 1);
        for (int i = 0; i < N * N; ++i) if (i % N == 0 || i % N == N - 1 || i / N == 0 || i / N == N - 1) s.pin(c, i);
        for (int i = 0; i < 600; ++i) s.step(w, kDt);
        Vec3 f; for (int i = 0; i < N * N; ++i) if (s.pinned(c, i)) f += s.pinForce(c, i);
        const float want = 0.5f * 1.2f * d.drag * 100;
        std::printf("wind: %.3f N at the pins (%.3f)\n", double(f.z), double(want));
        CHECK(std::fabs(f.z / want - 1) < 0.05f, "force of the wind %g, formula %g", double(f.z), double(want));
    }
    // 9. Hair on a head: keeps its length, stays rooted while the head turns, swings back to its shape;
    //    followers reproduce the guides.
    {
        World w; w.params.gravity = {0, 0, 0}; SoftWorld s; StrandsDef d; d.collide = false; d.damping = 2;
        BodyDef bd; bd.type = BodyType::Kinematic; bd.position = {0, 2, 0}; const int head = w.addSphere(bd, 0.1f);
        const Vec3 roots[3] = {{0, 0.1f, 0}, {0.1f, 0, 0}, {0, 0, 0.1f}}, along[3] = {{0, 0.2f, 0}, {0.2f, 0, 0}, {0, 0, 0.2f}};
        const int h = s.addStrands(d, {0, 2, 0}, {}, roots, along, 3, head);
        CHECK(h >= 0, "no strands"); if (h < 0) return finish("soft3d_bodies");
        const Vec3 mine[2] = {roots[1], (roots[0] + roots[1] + roots[2]) * (1 / 3.0f)};
        const StrandFollowers f = s.makeFollowers(h, mine, 2);
        std::vector<float> out(size_t(2 * d.points * 3));
        float root = 0, longest = 0, shortest = 9; Quat q;
        for (int i = 0; i < 480; ++i) {
            if (i < 120) q = axisAngle({0, 1, 0}, 3.0f * float(i + 1) / 60);
            w.moveTo(head, {0, 2, 0}, q, kDt);
            s.step(w, kDt);
            for (int k = 0; k < 3; ++k) {
                float len = 0;
                for (int p = 1; p < d.points; ++p) len += length(between(s.vertex(h, s.strandVertex(h, k, p - 1)), s.vertex(h, s.strandVertex(h, k, p))));
                longest = std::fmax(longest, len); shortest = std::fmin(shortest, len);
                root = std::fmax(root, length(toVec3(s.vertex(h, s.strandVertex(h, k, 0))) - Vec3{0, 2, 0} - rotate(w.rotation(head), roots[k])));
            }
        }
        s.followerPositions(h, f, out.data());
        const SoftView v = s.view(h); float apart = 0, home = 0;
        for (int p = 0; p < d.points; ++p) apart = std::fmax(apart, length(Vec3{out[size_t(3 * p)], out[size_t(3 * p + 1)], out[size_t(3 * p + 2)]} - v.at(s.strandVertex(h, 1, p))));
        for (int k = 0; k < 3; ++k) home = std::fmax(home, length(toVec3(s.vertex(h, s.strandVertex(h, k, d.points - 1))) - Vec3{0, 2, 0} - rotate(w.rotation(head), roots[k] + along[k])));
        std::printf("hair: length %.4f .. %.4f of 0.2, root off by %.5f, tip from its shape %.4f, follower from its guide %.6f\n", double(shortest), double(longest), double(root), double(home), double(apart));
        CHECK(longest < 0.204f && shortest > 0.19f, "length");
        CHECK(root < 1e-3f, "roots leave the head: %g", double(root));
        CHECK(home < 0.01f, "it does not swing back: %g", double(home));
        CHECK(apart < 1e-4f, "a follower on a guide is not the guide: %g", double(apart));
    }
    // 10. A skin finer than the lattice: at rest it is where it was made, then it moves along.
    {
        std::vector<Vec3> v; std::vector<uint32_t> t; ball(0.3f, 24, 12, v, t);
        World w; w.params.gravity = {0, 0, 0}; SoftWorld s; SoftBodyDef d; d.damping = 0;
        const Quat q = axisAngle({0, 0, 1}, 0.5f);
        const int o = s.addSoftMesh(d, {5, 1, 0}, q, v.data(), int(v.size()), t.data(), int(t.size() / 3), 0.12f);
        CHECK(o >= 0, "no soft ball"); if (o < 0) return finish("soft3d_bodies");
        const SoftSkin skin = s.bindSkin(o, v.data(), int(v.size()));
        std::vector<Vec3> p(v.size());
        const auto off = [&](Vec3 by) { s.skinPositions(o, skin, &p[0].x); float m = 0; for (size_t i = 0; i < v.size(); ++i) m = std::fmax(m, length(toVec3(moved(s.view(o).origin, p[i])) - Vec3{5, 1, 0} - rotate(q, v[i]) - by)); return m; };
        const float rest = off({});
        s.setVelocity(o, {1, 0, 0});
        for (int i = 0; i < 60; ++i) s.step(w, kDt);
        const float later = off({1, 0, 0});
        std::printf("skin: %d vertices, %.6f off at rest, %.6f after a metre; volume %.4f of %.4f\n", skin.count(), double(rest), double(later), double(s.volume(o)), double(volumeOf(v.data(), t)));
        CHECK(rest < 1e-4f && later < 1e-3f, "skin off by %g and %g", double(rest), double(later));
        CHECK(std::fabs(s.volume(o) / volumeOf(v.data(), t) - 1) < 0.1f, "volume of the lattice");
        const int h = s.addSoftHull(d, {0, 5, 0}, {}, *makeCylinderHull(0.2f, 0.3f), 0.1f);
        CHECK(h >= 0 && std::fabs(s.volume(h) / (kPi * 0.04f * 0.6f) - 1) < 0.12f, "soft cylinder of %g m^3", h < 0 ? 0.0 : double(s.volume(h)));
    }
    // 11. Dents: volume pressed in = energy / yield pressure; from a real crash too.
    {
        const int N = 81; std::vector<Vec3> v; std::vector<uint32_t> t;
        for (int j = 0; j < N; ++j) for (int i = 0; i < N; ++i) {
            v.push_back({float(i - 40) * 0.025f, 0, float(j - 40) * 0.025f});
            if (i + 1 < N && j + 1 < N) { const uint32_t a = uint32_t(j * N + i), n = uint32_t(N); for (uint32_t k : {a, a + n, a + 1, a + 1, a + n, a + n + 1}) t.push_back(k); }
        }
        DentMesh m(v.data(), int(v.size()), t.data(), int(t.size() / 3)); m.params.crumple = 0;
        CHECK(m.hit({0, 0, 0}, {0, -1, 0}, 10) == 0 && m.version() == DentMesh(v.data(), int(v.size()), t.data(), int(t.size() / 3)).version(), "a weak hit leaves a mark");
        for (float energy : {3000.0f, 30000.0f}) {
            m.repair();
            const float depth = m.hit({0.1f, 0, 0}, {0, -1, 0}, energy);
            double sum = 0; float most = 0; for (const Vec3& p : m.positions()) { sum -= double(p.y) * 0.025 * 0.025; most = std::fmax(most, -p.y); }
            std::printf("dent of %.0f J: depth %.4f (%.4f), volume %.6f (%.6f)\n", double(energy), double(depth), double(most), sum, double(energy / m.params.yieldPressure));
            CHECK(std::fabs(sum / double(energy / m.params.yieldPressure) - 1) < 0.15, "volume of the dent %g, formula %g", sum, double(energy / m.params.yieldPressure));
        }
        m.repair(); CHECK(m.damage() == 0 && length(m.normals()[3000] - Vec3{0, 1, 0}) < 1e-3f, "repair");
        for (int i = 0; i < 50; ++i) m.hit({0, 0, 0}, {0, -1, 0}, 1e6f);
        float most = 0; for (const Vec3& p : m.positions()) most = std::fmax(most, length(p - v[size_t(&p - m.positions().data())]));
        CHECK(most <= m.params.maxDepth * 1.001f, "deeper than maxDepth: %g", double(most));

        World w; w.params.gravity = {0, 0, 0}; BodyDef bd; bd.type = BodyType::Static; w.addBox(bd, {0.2f, 0.5f, 2});
        bd.type = BodyType::Dynamic; bd.position = {-3, 0, 0}; bd.linearVelocity = {15, 0, 0}; bd.density = 500; const int car = w.addBox(bd, {1, 0.5f, 0.6f});
        std::vector<Vec3> bv; std::vector<uint32_t> bt;  // the front of the car as a fine sheet
        for (int j = 0; j < 21; ++j) for (int i = 0; i < 21; ++i) { bv.push_back({1, float(j - 10) * 0.05f, float(i - 10) * 0.06f}); if (i < 20 && j < 20) { const uint32_t a = uint32_t(j * 21 + i); for (uint32_t k : {a, a + 1, a + 21, a + 1, a + 22, a + 21}) bt.push_back(k); } }
        DentMesh front(bv.data(), int(bv.size()), bt.data(), int(bt.size() / 3)); int events = 0;
        for (int i = 0; i < 60; ++i) { w.step(kDt); events += front.apply(w, car); }
        std::printf("crash at 15 m/s: %d hits, damage %.3f\n", events, double(front.damage()));
        CHECK(events > 0 && front.damage() > 0.01f, "the crash left no dent");
        for (const Vec3& p : front.positions()) if (!(p.x <= 1.01f)) { CHECK(false, "a dent points outwards: %g", double(p.x)); break; }
    }
    // 12. A rope lies on the lid it is pinned to: without gravity nothing moves. On a static lid it stays on top.
    {
        float spin = 0, speed = 0; int stopped = 0;
        for (float half : {0.1f, 0.2f, 0.4f}) for (int pieces : {12, 24, 48}) for (int ends = 1; ends < 3; ++ends) {
            World w; w.params.gravity = {}; SoftWorld s;
            const int rope = s.addRope({}, DVec3{-0.6, 0, 0}, DVec3{0.6, 0, 0}, pieces);
            int box[2];
            for (int e = 0; e < ends; ++e) {
                BodyDef d; d.density = 500; d.position = {e ? -0.6 : 0.6, -double(half), 0};
                box[e] = w.addBox(d, {half, half, 0.1f});
                s.pin(rope, e ? 0 : pieces, box[e]);
            }
            for (int i = 0; i < 120; ++i) {
                s.step(w, kDt);
                stopped += int(s.stats().stopped);
                for (int e = 0; e < ends; ++e) { spin = std::fmax(spin, length(w.angularVelocity(box[e]))); speed = std::fmax(speed, length(w.linearVelocity(box[e]))); }
            }
        }
        CHECK(spin < 0.1f && speed < 0.01f && stopped == 0, "a rope turns the box it is pinned to: %g 1/s, %g m/s, stopped %d", double(spin), double(speed), stopped);
        std::printf("rope on its own lid: %g 1/s, %g m/s\n", double(spin), double(speed));
        for (BodyType type : {BodyType::Static, BodyType::Kinematic}) {
            World w; SoftWorld s;
            BodyDef d; d.type = type; d.position = {0, -0.1, 0};
            const int lid = w.addBox(d, {0.5f, 0.1f, 0.1f}), rope = s.addRope({}, DVec3{0, 0.02, 0}, DVec3{0.4, 0.02, 0}, 8);
            s.pin(rope, 0, lid);
            for (int i = 0; i < 120; ++i) s.step(w, kDt);
            const double end = s.vertex(rope, 8).y;
            if (type == BodyType::Static) CHECK(end > 0.01, "a rope fell through the static lid it is pinned to: %g", end);
            else CHECK(end < -0.1, "a rope still touches the moving lid it is pinned to: %g", end);
        }
    }
    return finish("soft3d_bodies");
}
