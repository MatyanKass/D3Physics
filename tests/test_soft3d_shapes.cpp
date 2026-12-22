// Cloth and ropes against every shape of the World: distances measured here, not by the module.
#include <cmath>
#include <cstdio>
#include <functional>

#include "check.h"
#include "d3/core/detmath.h"
#include "d3/physics/d3/soft.h"

using namespace d3;
using namespace d3::phys::dim3;

static constexpr float kDt = 1.0f / 60.0f;
static const Quat kFlat = axisAngle({1, 0, 0}, -1.5707963f);

static float boxDistance(Vec3 p, Vec3 h) {
    const Vec3 q{std::fabs(p.x) - h.x, std::fabs(p.y) - h.y, std::fabs(p.z) - h.z};
    const Vec3 o{std::fmax(q.x, 0.0f), std::fmax(q.y, 0.0f), std::fmax(q.z, 0.0f)};
    return length(o) + std::fmin(std::fmax(q.x, std::fmax(q.y, q.z)), 0.0f);
}
static float hills(float x, float z) { return 0.25f * det::sin(2.5f * x) * det::cos(2.0f * z); }

int main() {
    // 1. A cloth dropped, and one thrown at 40 m/s, on each shape: no vertex ends up inside.
    {
        const Vec3 half{0.4f, 0.3f, 0.5f};
        const Quat tilt = axisAngle(normalize(Vec3{1, 2, 0.5f}), 0.6f);
        std::vector<Vec3> mv; std::vector<uint32_t> mi; std::vector<float> field;
        const int G = 25; const float cell = 0.125f;
        for (int z = 0; z < G; ++z) for (int x = 0; x < G; ++x) {
            const float px = (float(x) - 12) * cell, pz = (float(z) - 12) * cell;
            mv.push_back({px, hills(px, pz), pz}); field.push_back(hills(px, pz));
            if (x + 1 < G && z + 1 < G) { const uint32_t a = uint32_t(z * G + x), g = uint32_t(G); for (uint32_t i : {a, a + g, a + 1, a + 1, a + g, a + g + 1}) mi.push_back(i); }
        }
        const auto field3 = makeHeightField(G, G, cell, field);
        VoxelGrid blocks; blocks.nx = 6; blocks.ny = 3; blocks.nz = 6; blocks.cell = 0.25f; blocks.solid.assign(108, 0);
        for (int z = 0; z < 6; ++z) for (int x = 0; x < 6; ++x) for (int y = 0; y < ((x + z) % 3 == 0 ? 3 : 1); ++y) blocks.solid[size_t(x + 6 * (y + 3 * z))] = 1;
        const auto hullBox = makeBoxHull(half);
        const auto block = [&](Vec3 p) {
            p = p + Vec3{0.75f, 0, 0.75f};
            float d = 1e9f;
            for (int z = 0; z < 6; ++z) for (int x = 0; x < 6; ++x) {
                const float h = (x + z) % 3 == 0 ? 0.375f : 0.125f;
                d = std::fmin(d, boxDistance(p - Vec3{(float(x) + 0.5f) * 0.25f, h, (float(z) + 0.5f) * 0.25f}, {0.125f, h, 0.125f}));
            }
            return d;
        };
        struct Case { const char* name; std::function<void(World&, const BodyDef&)> make; std::function<float(Vec3)> distance; Quat q; bool onlyFrom = false; };
        const Case cases[] = {
            {"sphere", [](World& w, const BodyDef& b) { w.addSphere(b, 0.5f); }, [](Vec3 p) { return length(p) - 0.5f; }, tilt},
            {"box", [&](World& w, const BodyDef& b) { w.addBox(b, half); }, [&](Vec3 p) { return boxDistance(p, half); }, tilt},
            {"capsule", [](World& w, const BodyDef& b) { w.addCapsule(b, 0.4f, 0.25f); }, [](Vec3 p) { p.y -= std::fmax(-0.4f, std::fmin(p.y, 0.4f)); return length(p) - 0.25f; }, axisAngle({0, 0, 1}, 1.3f)},
            {"hull", [&](World& w, const BodyDef& b) { w.addHull(b, hullBox); }, [&](Vec3 p) { return boxDistance(p, half); }, tilt},
            {"mesh", [&](World& w, const BodyDef& b) { w.addMesh(b, buildMesh(mv.data(), int(mv.size()), mi.data(), int(mi.size() / 3))); }, [&](Vec3 p) { return std::fabs(p.x) < 1.49f && std::fabs(p.z) < 1.49f ? p.y - field3->heightAt(p.x, p.z) : 1.0f; }, {}},
            {"height field", [&](World& w, const BodyDef& b) { w.addHeightField(b, field3); }, [&](Vec3 p) { return std::fabs(p.x) < 1.49f && std::fabs(p.z) < 1.49f ? p.y - field3->heightAt(p.x, p.z) : 1.0f; }, {}},
            {"voxels", [&](World& w, const BodyDef& b) { BodyDef c = b; c.position = {-0.75f, 0, -0.75f}; w.addVoxels(c, std::make_shared<const VoxelGrid>(blocks)); }, block, {}},
            {"plane", [](World& w, const BodyDef& b) { w.addPlane(b, {0, 1, 0}); }, [](Vec3 p) { return p.y; }, axisAngle({0, 0, 1}, 0.3f)},
        };
        for (const Case& k : cases) for (float speed : {0.0f, 40.0f}) {
            World w; SoftWorld s; ClothDef d; const int N = 41, c = s.addCloth(d, {0, 1.2f, 0}, kFlat, N, N, 1.6f, 1.6f);
            BodyDef b; b.type = BodyType::Static; b.rotation = k.q; k.make(w, b);
            s.setVelocity(c, {0, -speed, 0});
            float deepest = 1, last = 1; int touching = 0; const Quat back = conj(k.q);
            for (int i = 0; i < 180; ++i) {
                s.step(w, kDt);
                last = 1; touching = 0;
                for (int j = 0; j < N * N; ++j) { const float x = k.distance(rotate(back, toVec3(s.vertex(c, j)))); last = std::fmin(last, x); touching += x < 0.012f; }
                deepest = std::fmin(deepest, last);
            }
            std::printf("%-12s at %2.0f m/s: deepest %.4f, at the end %.4f, %d vertices touch\n", k.name, double(speed), double(deepest), double(last), touching);
            CHECK(deepest > 0.0f, "%s at %g m/s: a vertex went %g m inside", k.name, double(speed), double(-deepest));
            CHECK(last > 0.008f, "%s at %g m/s: thickness is not kept: %g", k.name, double(speed), double(last));
        }
    }
    // 2. A small heavy ball, a corner and a capsule between the vertices of a coarse cloth do not poke through.
    for (int kind = 0; kind < 3; ++kind) {
        World w; SoftWorld s; ClothDef d; d.stretch = 1e5f; const int N = 17, c = s.addCloth(d, {0, 2, 0}, kFlat, N, N, 2, 2);
        for (int i = 0; i < N * N; ++i) if (i % N == 0 || i % N == N - 1 || i / N == 0 || i / N == N - 1) s.pin(c, i);
        BodyDef bd; bd.position = {0.06f, 2.3f, 0.06f}; bd.density = 2000; int b;
        if (kind == 0) b = w.addSphere(bd, 0.04f);
        else if (kind == 1) { bd.rotation = axisAngle(normalize(Vec3{1, 0, -1}), 0.9553f); b = w.addBox(bd, {0.06f, 0.06f, 0.06f}); }
        else b = w.addCapsule(bd, 0.1f, 0.03f);
        float low = 10;
        for (int i = 0; i < 600; ++i) { s.step(w, kDt); low = std::fmin(low, w.position(b).y); }
        std::printf("small %s: lowest %.3f, now %.3f, v %.4f\n", kind == 0 ? "ball" : kind == 1 ? "box on a corner" : "capsule upright", double(low), double(w.position(b).y), double(length(w.linearVelocity(b))));
        CHECK(low > 1.7f, "it went through the cloth");
    }
    // 3. Rope over a post: it holds while T2 / T1 < exp(mu * pi) = 2.57, for 7 ratios up to 2.2 and also if the World
    // takes 1 or 8 sub-steps. Slipping, each run is a little different: 48 with ratios from 3.2 to 3.6, the mean and
    // every single one.
    // slips: from 1/3 s to 1 s, after the jerk with which the slack goes out of the rope; whole: from the start.
    float slips = 0, whole = 0;
    int near = 0;
    constexpr int kRuns = 48;
    for (int run = -7; run < kRuns; ++run) {
        const float ratio = run < 0 ? 2.4f + 0.2f * float(run) : 3.2f + 0.4f * float(run) / float(kRuns - 1);
        World w; SoftWorld s; RopeDef d; d.thickness = 0.01f; d.friction = 0.3f; d.density = 300;
        if (run < 0) w.params.substeps = run % 3 == 0 ? 4 : (run % 3 == -1 ? 1 : 8);
        BodyDef post; post.type = BodyType::Static; post.friction = 0.3f; post.rotation = axisAngle({1, 0, 0}, 1.5707963f); w.addCapsule(post, 0.5f, 0.2f);
        std::vector<DVec3> p; const float R = 0.2105f;
        for (int i = 0; i < 30; ++i) p.push_back({-R, -1.0f + float(i) / 30, 0});
        for (int i = 0; i <= 20; ++i) { const float a = 3.14159265f * float(i) / 20; p.push_back({-R * det::cos(a), R * det::sin(a), 0}); }
        for (int i = 29; i >= 0; --i) p.push_back({R, -1.0f + float(i) / 30, 0});
        const int r = s.addRope(d, p.data(), int(p.size()));
        BodyDef bd; bd.position = {-R, -1.1f, 0}; bd.density = 5000; const int a = w.addBox(bd, {0.05f, 0.1f, 0.05f});
        bd.position.x = R; bd.density = 5000 * ratio; const int b = w.addBox(bd, {0.05f, 0.1f, 0.05f});
        s.pin(r, 0, a); s.pin(r, s.ropeEnd(r), b);
        float early = 0;
        for (int i = 0; i < 60; ++i) { s.step(w, kDt); if (i == 19) early = -w.linearVelocity(b).y; }
        // (later the light body would arrive at the post)
        const float v = -w.linearVelocity(b).y, y0 = w.position(b).y; for (int i = 0; i < (run < 0 ? 120 : 30); ++i) s.step(w, kDt);
        // slipping: (M2 - M1 e) g = (M2 + M1 e) a with e = exp(mu pi), ropes without mass
        const float e = std::exp(0.3f * 3.14159265f), want = ratio > e ? (ratio - e) / (ratio + e) * 9.81f : 0;
        if (run < 0) std::printf("post, ratio %.1f (holds to %.2f): moved %.4f in 2 s, speed after 1 s %.3f (%.3f)\n", double(ratio), double(e), double(y0 - w.position(b).y), double(v), double(want));
        if (ratio < e) CHECK(std::fabs(y0 - w.position(b).y) < 0.005f, "the rope slips although friction holds it");
        else {
            const float now = (v - early) * 1.5f / want, all = v / want;
            slips += now / float(kRuns); whole += all / float(kRuns);
            near += std::fabs(now - 1) < 0.3f && std::fabs(all - 1) < 0.3f;
        }
    }
    std::printf("post, slipping: %.3f of the acceleration of the formula, %.3f of the speed; %d of %d runs within 30 %%\n", double(slips), double(whole), near, kRuns);
    CHECK(near * 10 >= kRuns * 9, "only %d of %d runs are within 30 %% of the formula", near, kRuns);
    CHECK(std::fabs(whole - 1) < 0.15f, "slipping: %g of the speed of the formula", double(whole));
    CHECK(std::fabs(slips - 1) < 0.15f, "slipping: %g of the acceleration of the formula", double(slips));
    // 4. A cloth on a slope slides with a = g (sin - mu cos), or stays.
    for (float mu : {0.2f, 0.8f}) {
        const float angle = 0.5f;
        World w; SoftWorld s; s.params.airDensity = 0; ClothDef d; d.friction = mu; d.damping = 0;
        BodyDef b; b.type = BodyType::Static; b.friction = mu; b.rotation = axisAngle({0, 0, 1}, angle); w.addPlane(b, {0, 1, 0});
        const Vec3 n{-std::sin(angle), std::cos(angle), 0}, down{-std::cos(angle), -std::sin(angle), 0};
        const int c = s.addCloth(d, DVec3(n * 0.0101f), b.rotation * kFlat, 17, 17, 1, 1);
        for (int i = 0; i < 60; ++i) s.step(w, kDt);
        const float v = dot(s.momentum(c), down) / s.mass(c), want = std::fmax(0.0f, 9.81f * (std::sin(angle) - mu * std::cos(angle)));
        std::printf("slope, friction %.1f: %.4f m/s after 1 s (%.4f)\n", double(mu), double(v), double(want));
        CHECK(std::fabs(v - want) < 0.03f * 9.81f, "speed %g, formula %g", double(v), double(want));
    }
    // 5. Self collision: a folded cloth keeps its layers apart.
    {
        float gap[2];
        for (int on = 0; on < 2; ++on) {
            World w; w.params.groundPlane = true; SoftWorld s; ClothDef d; d.selfCollision = on; d.selfDistance = 0.03f;
            const int N = 33, c = s.addCloth(d, {0, 0.8f, 0}, axisAngle({0, 1, 0}, 0.2f), N, N, 1.2f, 1.2f);
            for (int i = 0; i < 300; ++i) s.step(w, kDt);
            const SoftView v = s.view(c); gap[on] = 1;
            for (int i = 0; i < N * N; ++i) for (int j = 0; j < i; ++j) {
                const int dx = std::abs(i % N - j % N), dy = std::abs(i / N - j / N);
                if (dx + dy > 3) gap[on] = std::fmin(gap[on], length(v.at(i) - v.at(j)));
            }
            std::printf("crumpled cloth, self collision %d: closest layers %.4f, pairs %d, %.2f ms\n", on, double(gap[on]), s.stats().selfPairs, double(s.stats().msTotal));
        }
        CHECK(gap[1] > 0.02f, "layers closer than two thirds of the distance: %g", double(gap[1]));
        CHECK(gap[0] < gap[1], "the comparison without self collision shows no difference");
    }
    return finish("soft3d_shapes");
}
