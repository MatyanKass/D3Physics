// The rules of the house: same bits on any number of threads, snapshots, no memory taken in a settled
// step, sleep, quality, wrong input.
#include <atomic>
#include <cinttypes>
#include <cmath>
#include <cstdio>
#include <cstdint>
#include <cstdlib>
#include <limits>
#include <new>

#include "check.h"
#include "d3/core/detmath.h"
#include "d3/core/jobs.h"
#include "d3/physics/d3/soft.h"

static std::atomic<int64_t> g_news{0};
// Every block remembers where malloc put it: aligned_alloc does not exist everywhere.
static void* take(size_t n, size_t align) {
    ++g_news;
    char* raw = static_cast<char*>(std::malloc(n + align + sizeof(void*)));
    if (!raw) std::abort();
    const uintptr_t at = (reinterpret_cast<uintptr_t>(raw) + sizeof(void*) + align - 1) / align * align;
    reinterpret_cast<void**>(at)[-1] = raw;
    return reinterpret_cast<void*>(at);
}
static void give(void* p) { if (p) std::free(static_cast<void**>(p)[-1]); }
void* operator new(size_t n) { return take(n, 16); }
void* operator new(size_t n, std::align_val_t a) { return take(n, size_t(a)); }
void* operator new(size_t n, const std::nothrow_t&) noexcept { return take(n, 16); }  // std::stable_sort
void* operator new(size_t n, std::align_val_t a, const std::nothrow_t&) noexcept { return take(n, size_t(a)); }
void operator delete(void* p) noexcept { give(p); }
void operator delete(void* p, size_t) noexcept { give(p); }
void operator delete(void* p, std::align_val_t) noexcept { give(p); }
void operator delete(void* p, size_t, std::align_val_t) noexcept { give(p); }

using namespace d3;
using namespace d3::phys::dim3;

static constexpr float kDt = 1.0f / 60.0f;
static const Quat kFlat = axisAngle({1, 0, 0}, -1.5707963f);

// One of everything.
struct Scene {
    World w;
    SoftWorld s;
    int cloth = -1, rope = -1, hair = -1, jelly = -1, flag = -1, box = -1;
    explicit Scene(DVec3 at = {}) {
        w.params.groundPlane = true;
        s.params.wind = {2, 0, 1};
        BodyDef bd; bd.type = BodyType::Static; bd.position = {at.x, 0.5, at.z}; w.addSphere(bd, 0.5f);
        ClothDef c; c.selfCollision = true;
        cloth = s.addCloth(c, {at.x, 1.4, at.z}, kFlat, 49, 49, 1.5f, 1.5f);
        ClothDef f; f.tearForce = 400;
        flag = s.addCloth(f, {at.x + 3, 3, at.z}, {}, 25, 17, 1.5f, 1);
        for (int i = 0; i < 25; ++i) s.pin(flag, i);
        bd.type = BodyType::Dynamic; bd.position = {at.x + 3, 1, at.z + 3}; box = w.addBox(bd, {0.2f, 0.2f, 0.2f});
        rope = s.addRope({}, {at.x + 3, 4, at.z + 3}, {at.x + 3, 1.2, at.z + 3}, 100, 3.0f);
        s.pin(rope, 0); s.pin(rope, s.ropeEnd(rope), box);
        std::vector<Vec3> roots, along;
        for (int i = 0; i < 100; ++i) { roots.push_back({float(i % 10) * 0.02f, 0, float(i / 10) * 0.02f}); along.push_back({0, 0.3f, 0}); }
        hair = s.addStrands({}, {at.x - 3, 0.01, at.z}, {}, roots.data(), along.data(), 100);
        SoftBodyDef j; j.young = 3e4f; jelly = s.addSoftBox(j, {at.x - 3, 1, at.z + 2}, axisAngle({1, 0, 0}, 0.3f), {0.2f, 0.2f, 0.2f}, 4, 4, 4);
        bd.position = {at.x - 3, 2, at.z + 2}; bd.density = 300; w.addBox(bd, {0.15f, 0.15f, 0.15f});
    }
    void run(int steps) { for (int i = 0; i < steps; ++i) s.step(w, kDt); }
};

// What the first scene lacks: a pulley, a balloon under a plate, a wire, clay, a net that tears.
static uint64_t otherScene(int threads) {
    Jobs jobs(threads);
    World w; w.params.groundPlane = true; w.setJobs(&jobs);
    SoftWorld s; s.setJobs(&jobs);
    BodyDef bd; bd.type = BodyType::Static; bd.position = {0, 3, 0}; bd.rotation = axisAngle({1, 0, 0}, 1.5707963f); w.addCapsule(bd, 0.3f, 0.2f);
    std::vector<DVec3> line;
    for (int i = 0; i < 20; ++i) line.push_back({-0.21, 2 + i * 0.05, 0});
    for (int i = 0; i <= 12; ++i) { const float a = 3.14159265f * float(i) / 12; line.push_back({double(-0.21f * det::cos(a)), double(3 + 0.21f * det::sin(a)), 0}); }
    for (int i = 19; i >= 0; --i) line.push_back({0.21, 2 + i * 0.05, 0});
    const int rope = s.addRope({}, line.data(), int(line.size()));
    bd = {}; bd.position = {-0.21, 1.9, 0}; s.pin(rope, 0, w.addBox(bd, {0.05f, 0.1f, 0.05f}));
    bd.position.x = 0.21; bd.density = 3000; s.pin(rope, s.ropeEnd(rope), w.addBox(bd, {0.05f, 0.1f, 0.05f}));

    std::vector<Vec3> v{{0, 0.3f, 0}, {0, -0.3f, 0}}; std::vector<uint32_t> t;
    for (int j = 1; j < 8; ++j) for (int i = 0; i < 16; ++i) {
        const float a = 3.14159265f * float(j) / 8, b = 6.2831853f * float(i) / 16;
        v.push_back({0.3f * det::sin(a) * det::cos(b), 0.3f * det::cos(a), 0.3f * det::sin(a) * det::sin(b)});
    }
    const auto at = [](int j, int i) { return uint32_t(2 + (j - 1) * 16 + i % 16); };
    for (int i = 0; i < 16; ++i) {
        t.insert(t.end(), {0, at(1, i + 1), at(1, i), 1, at(7, i), at(7, i + 1)});
        for (int j = 1; j < 7; ++j) t.insert(t.end(), {at(j, i), at(j, i + 1), at(j + 1, i + 1), at(j, i), at(j + 1, i + 1), at(j + 1, i)});
    }
    ClothDef skin; skin.pressure = 1000;
    s.addClothMesh(skin, {3, 0.4, 0}, {}, v.data(), int(v.size()), t.data(), int(t.size() / 3));
    bd = {}; bd.position = {3, 0.9, 0}; bd.density = 100; w.addBox(bd, {0.3f, 0.02f, 0.3f});

    RopeDef wire; wire.thickness = 0.005f; wire.bend = 0.05f; wire.twist = 0.02f;
    const int stick = s.addRope(wire, {-3, 1, 0}, {-2, 1, 0}, 30, 1.0f);
    s.pin(stick, 0); s.pin(stick, 1);
    SoftBodyDef clay; clay.yield = 0.02f; s.addSoftBox(clay, {-3, 1.5, 3}, axisAngle({0, 0, 1}, 0.4f), {0.2f, 0.2f, 0.2f}, 3, 3, 3);
    ClothDef net; net.tearForce = 60; const int n = s.addCloth(net, {3, 2, 3}, kFlat, 21, 21, 1, 1);
    for (int i = 0; i < 21; ++i) { s.pin(n, i); s.pin(n, 420 + i); }
    bd.position = {3, 3, 3}; bd.density = 3000; w.addBox(bd, {0.15f, 0.15f, 0.15f});
    int tears = 0;
    for (int i = 0; i < 150; ++i) { s.step(w, kDt); tears += int(s.tears().size()); }
    CHECK(tears > 0, "the net was to tear");
    return s.stateHash() ^ w.stateHash() * 3;
}

// A tarpaulin drawn by its front edge over a thin post that never moves. Returns how often its rest a thread that is not torn is long
// at worst, half a second after the catch.
static float caughtOnPost(int& tears) {
    World w; SoftWorld s;
    BodyDef b; b.type = BodyType::Static; b.position = {0, 1, 0}; w.addBox(b, {0.03f, 1, 0.03f});
    ClothDef d = clothOf(Fabric::Tarpaulin); d.thickness = 0.07f; d.pushes = false; d.tearForce = 6000;
    const int n = 17; const float cell = 2.0f / float(n - 1);
    const int c = s.addCloth(d, {-1.3, 1.7, 0}, axisAngle({1, 0, 0}, -1.5707963f), n, n, 2, 2);
    std::vector<uint8_t> cut(size_t(n * n), 0);
    for (int i = 0; i < n; ++i) s.pin(c, i * n + n - 1);
    float worst = 0; tears = 0;
    for (int k = 0; k < 120; ++k) {
        const SoftView v = s.view(c);
        for (int i = 0; i < n; ++i) { const Vec3 p = v.at(i * n + n - 1); s.movePin(c, i * n + n - 1, {v.origin.x + double(p.x) + 12.0 / 60, 1.4, v.origin.z + double(p.z)}); }
        s.step(w, kDt);
        for (const SoftTear& t : s.tears()) if (t.b >= 0) { cut[size_t(std::min(t.a, t.b))] |= std::abs(t.a - t.b) == 1 ? 1 : 2; ++tears; }
        if (k < 40) continue;
        const SoftView u = s.view(c);
        for (int i = 0; i < n * n; ++i) {
            if (i % n + 1 < n && !(cut[size_t(i)] & 1)) worst = std::max(worst, length(u.at(i + 1) - u.at(i)) / cell);
            if (i / n + 1 < n && !(cut[size_t(i)] & 2)) worst = std::max(worst, length(u.at(i + n) - u.at(i)) / cell);
        }
    }
    return worst;
}

int main() {
    {
        int tears = 0; const float worst = caughtOnPost(tears);
        std::printf("tarpaulin over a post: longest whole thread %.2f of its rest, %d tears\n", double(worst), tears);
        CHECK(worst < 1.6f, "a thread is drawn out %.2f times and holds", double(worst));
        CHECK(tears > 0, "it was to tear");
    }
    // 1. Threads, snapshots, golden hash.
    {
        uint64_t one = 0, world = 0;
        for (int threads : {1, 2, 4}) {
            Jobs jobs(threads); Scene a; a.s.setJobs(&jobs); a.w.setJobs(&jobs); a.run(240);
            const uint64_t h = a.s.stateHash(), g = a.w.stateHash();
            if (threads == 1) { one = h; world = g; std::printf("soft scene hash: 0x%016" PRIx64 "\n", h); }
            CHECK(h == one && g == world, "%d threads: other bits", threads);
        }
        Scene a; a.run(120);
        World w = a.w; SoftWorld s = a.s;
        a.run(120);
        for (int i = 0; i < 120; ++i) s.step(w, kDt);
        CHECK(a.s.stateHash() == one, "without jobs: other bits");
        CHECK(s.stateHash() == one && w.stateHash() == world, "a snapshot goes on differently");
        const uint64_t golden = 0x1ddd3a4880580357ULL;
        CHECK(one == golden, "hash differs from golden");
    }
    {
        const uint64_t one = otherScene(1), golden = 0xf09b3f9e7f258a89ULL;
        std::printf("other scene hash: 0x%016" PRIx64 "\n", one);
        CHECK(one == otherScene(2) && one == otherScene(4), "other scene: other bits with threads");
        CHECK(one == golden, "other scene: hash differs from golden");
    }
    // 2. Far from the origin (100 km) everything stays as fine as near it.
    {
        Scene a, b(DVec3{100000, 0, 100000}); a.run(60); b.run(60);
        float off = 0;
        for (int o : {a.flag, a.rope, a.hair}) for (int i = 0; i < a.s.view(o).vertices; ++i) {
            const DVec3 p = a.s.vertex(o, i), q = b.s.vertex(o, i);
            off = std::fmax(off, length(Vec3{float(q.x - 100000 - p.x), float(q.y - p.y), float(q.z - 100000 - p.z)}));
        }
        std::printf("100 km away: off by %.5f m after a second\n", double(off));
        CHECK(off < 0.02f, "off by %g m", double(off));
    }
    // 3. A settled step takes no memory; a scene at rest sleeps and costs nothing; a push wakes it.
    {
        Scene a; a.run(400);  // until everything has fallen onto something
        int64_t most = 0; int with = 0;
        for (int i = 0; i < 200; ++i) { const int64_t n = g_news; a.s.step(a.w, kDt); const int64_t d = g_news - n; most = std::max(most, d); with += d > 0; }
        std::printf("memory taken in %d of 200 steps, at most %d times\n", with, int(most));
        CHECK(with <= 4, "%d of 200 steps take memory", with);

        World w; w.params.groundPlane = true; SoftWorld s;
        BodyDef bd; bd.type = BodyType::Static; bd.position = {0, 0.5, 0}; w.addSphere(bd, 0.5f);
        const int c = s.addCloth({}, {0, 1.2, 0}, kFlat, 33, 33, 1.5f, 1.5f), g = s.addCloth({}, {5, 0.3, 0}, kFlat, 33, 33, 1, 1), r = s.addRope({}, {8, 0.5, 0}, {9, 0.5, 0}, 50);
        int slept = -1;
        for (int i = 0; i < 1200 && slept < 0; ++i) { s.step(w, kDt); if (!s.isAwake(c) && !s.isAwake(g) && !s.isAwake(r)) slept = i; }
        std::printf("cloths and rope on the ground sleep after %.1f s (over a ball %d, flat %d, rope %d)\n", slept / 60.0, !s.isAwake(c), !s.isAwake(g), !s.isAwake(r));
        CHECK(slept > 0, "something never falls asleep");
        const uint64_t h = s.stateHash(); for (int i = 0; i < 60; ++i) s.step(w, kDt);
        CHECK(slept < 0 || s.stateHash() == h, "sleeping things move");
        CHECK(slept < 0 || s.stats().msTotal < 0.05f, "sleeping things cost %g ms", double(s.stats().msTotal));
        bd.type = BodyType::Dynamic; bd.position = {5, 1, 0}; w.addSphere(bd, 0.1f);
        bool woke = false; for (int i = 0; i < 60; ++i) { s.step(w, kDt); woke = woke || s.isAwake(g); }
        CHECK(woke, "a falling ball does not wake the cloth");
    }
    // The same for soft objects that lie on each other.
    {
        World w; w.params.groundPlane = true; SoftWorld s; s.params.enableSleep = false;
        s.addSoftBox({}, {0, 0.2, 0}, {}, {0.15f, 0.15f, 0.15f}, 4, 4, 4);
        s.addCloth({}, {0, 0.4, 0}, kFlat, 17, 17, 0.6f, 0.6f);
        s.addRope({}, DVec3{-0.1, 0.5, 0}, DVec3{0.1, 0.5, 0.01}, 10);
        for (int i = 0; i < 600; ++i) s.step(w, kDt);
        int64_t most = 0, with = 0;
        for (int i = 0; i < 200; ++i) { const int64_t n = g_news; s.step(w, kDt); const int64_t d = g_news - n; most = std::max(most, d); with += d > 0; }
        std::printf("soft things on each other: %d contacts, allocations in %lld of 200 steps, at most %lld\n", s.stats().contacts, static_cast<long long>(with), static_cast<long long>(most));
        CHECK(with <= 4, "%lld steps with allocations", static_cast<long long>(with));
    }
    // 4. Quality: less work, frozen at 0.
    {
        double ms[2];
        for (int k = 0; k < 2; ++k) {
            World w; SoftWorld s; s.params.enableSleep = false; const int c = s.addCloth({}, {0, 3, 0}, {}, 65, 65, 2, 2); s.pin(c, 0); s.pin(c, 64);
            s.setQuality(c, k ? 0.2f : 1.0f); double sum = 0;
            for (int i = 0; i < 240; ++i) { s.step(w, kDt); if (i >= 120) sum += double(s.stats().msTotal); }
            ms[k] = sum / 120;
            CHECK(s.centerOfMass(c).y > 1.5 && s.centerOfMass(c).y < 3, "quality %d: it is at %g", k, s.centerOfMass(c).y);
            s.setQuality(c, 0); const uint64_t h = s.stateHash(); s.step(w, kDt); CHECK(s.stateHash() == h, "quality 0 does not freeze");
        }
        std::printf("quality 1: %.3f ms, 0.2: %.3f ms\n", ms[0], ms[1]);
        CHECK(ms[1] < 0.5 * ms[0], "low quality is not cheaper");
    }
    // 5. Wrong input is refused or harmless.
    {
        World w; w.params.groundPlane = true; SoftWorld s;
        const float nan = std::numeric_limits<float>::quiet_NaN(), inf = std::numeric_limits<float>::infinity();
        ClothDef c; RopeDef r; SoftBodyDef b; StrandsDef t;
        CHECK(s.addCloth(c, {0, 0, 0}, {}, 0, 5, 1, 1) < 0 && s.addCloth(c, {0, 0, 0}, {}, 1, 5, 1, 1) < 0, "a cloth of nothing");
        CHECK(s.addCloth(c, {double(nan), 0, 0}, {}, 5, 5, 1, 1) < 0 && s.addCloth(c, {0, 0, 0}, {}, 5, 5, 0, 1) < 0 && s.addCloth(c, {0, 0, 0}, {}, 5, 5, inf, 1) < 0, "bad sizes");
        c.density = 0; CHECK(s.addCloth(c, {0, 0, 0}, {}, 5, 5, 1, 1) < 0, "no mass"); c.density = nan; CHECK(s.addCloth(c, {0, 0, 0}, {}, 5, 5, 1, 1) < 0, "NaN mass"); c = {};
        CHECK(s.addClothMesh(c, {0, 0, 0}, {}, nullptr, 0, nullptr, 0) < 0, "no mesh");
        const Vec3 v[3] = {{0, 0, 0}, {1, 0, 0}, {0, 1, 0}}; const uint32_t bad[3] = {0, 1, 7}, same[3] = {0, 0, 1};
        CHECK(s.addClothMesh(c, {0, 0, 0}, {}, v, 3, bad, 1) < 0 && s.addClothMesh(c, {0, 0, 0}, {}, v, 3, same, 1) < 0, "bad triangles");
        CHECK(s.addRope(r, nullptr, 5) < 0 && s.addRope(r, {0, 0, 0}, {0, 0, 0}, 5) < 0 && s.addRope(r, {0, 0, 0}, {1, 0, 0}, 0) < 0, "bad ropes");
        CHECK(s.addSoftBox(b, {0, 0, 0}, {}, {0, 1, 1}, 2, 2, 2) < 0 && s.addSoftBox(b, {0, 0, 0}, {}, {1, 1, 1}, 0, 2, 2) < 0 && s.addSoftMesh(b, {0, 0, 0}, {}, v, 3, same, 1, 0.1f) < 0, "bad bodies");
        CHECK(s.addSoftHull(b, {0, 0, 0}, {}, *makeBoxHull({1, 1, 1}), 0) < 0 && s.addSoftHull(b, {0, 0, 0}, {}, *makeBoxHull({1, 1, 1}), nan) < 0, "cells of nothing");
        CHECK(s.addStrands(t, {0, 0, 0}, {}, nullptr, nullptr, 3) < 0 && s.addStrands(t, {0, 0, 0}, {}, v, v, 0) < 0, "no strands");
        CHECK(s.objectCount() == 0, "%d objects from nothing", s.objectCount());
        for (int o : {-1, 0, 12345, 1 << 30}) {
            s.pin(o, 0); s.unpin(o, 0); s.movePin(o, 0, {0, 0, 0}); s.setPinStrength(o, 0, 1); s.destroy(o); s.wake(o); s.setQuality(o, 1); s.setPressure(o, 1); s.setTearForce(o, 1);
            s.setVelocity(o, {}); s.applyImpulse(o, 0, {}); s.teleport(o, {}); (void)s.vertex(o, 0); (void)s.velocity(o, 0); (void)s.pinForce(o, 0); (void)s.view(o); (void)s.mass(o); (void)s.centerOfMass(o);
            (void)s.momentum(o); (void)s.volume(o); (void)s.tension(o, 0); (void)s.ropeLength(o); (void)s.kind(o); (void)s.userData(o); (void)s.pinned(o, 0); (void)s.strandVertex(o, 0, 0);
            float xyz[3]; s.copyPositions(o, xyz); const SoftSkin k = s.bindSkin(o, v, 3); s.skinPositions(o, k, xyz); const StrandFollowers f = s.makeFollowers(o, v, 1); s.followerPositions(o, f, xyz);
            CHECK(!s.alive(o) && !s.isAwake(o), "a dead number lives");
        }
        const int a = s.addCloth(c, {0, 1, 0}, kFlat, 9, 9, 1, 1), n = s.addRope(r, {0, 2, 0}, {1, 2, 0}, 5);
        for (int i : {-1, 81, 1 << 30}) { s.pin(a, i); s.unpin(a, i); s.applyImpulse(a, i, {1, 1, 1}); (void)s.vertex(a, i); (void)s.velocity(a, i); (void)s.tension(n, i); (void)s.strandVertex(n, i, i); CHECK(!s.pinned(a, i), "pinned nothing"); }
        s.pin(a, 0, 777); s.applyImpulse(a, 3, {nan, 0, 0}); s.setVelocity(a, {0, inf, 0}); s.teleport(a, {nan, 0, 0}); s.movePin(a, 0, {double(nan), 0, 0}); s.explode({0, 0, 0}, nan, 1); s.explode({0, 0, 0}, 0, 1); s.setQuality(a, nan);
        s.setQuality(a, 1); s.step(w, 0); s.step(w, -1); s.step(w, nan);
        BodyDef bd; bd.position = {0, 3, 0}; const int body = w.addBox(bd, {0.1f, 0.1f, 0.1f});
        s.pin(n, 0, body); for (int i = 0; i < 30; ++i) s.step(w, kDt);
        w.destroyBody(body); for (int i = 0; i < 30; ++i) s.step(w, kDt);
        CHECK(!s.pinned(n, 0), "pinned to a body that is gone");
        for (int i = 0; i < 81; ++i) CHECK(std::isfinite(s.vertex(a, i).y), "NaN got in");
        s.explode({0, 0, 0}, 5, 5); for (int i = 0; i < 60; ++i) s.step(w, kDt);
        CHECK(std::isfinite(s.centerOfMass(a).y), "the explosion made NaN");
        s.destroy(a); CHECK(!s.alive(a) && s.alive(n) && s.objectCount() == 1, "destroy");
        const int again = s.addCloth(c, {0, 1, 0}, kFlat, 9, 9, 1, 1); CHECK(again != a && !s.alive(a), "an old number came back to life");
        s.step(w, kDt); CHECK(s.memoryBytes() > 1000, "memoryBytes");
    }
    // 6. World pins move, teleports carry everything along.
    {
        World w; SoftWorld s; const int r = s.addRope({}, {0, 5, 0}, {0, 4, 0}, 20); s.pin(r, 0);
        for (int i = 0; i < 300; ++i) { s.movePin(r, 0, {double(i + 1) * 0.01, 5, 0}); s.step(w, kDt); }
        CHECK(std::fabs(s.vertex(r, 0).x - 3) < 1e-3, "the pin is at %g", s.vertex(r, 0).x);
        const DVec3 end = s.vertex(r, 20); s.teleport(r, {0, 100, 0});
        CHECK(std::fabs(s.vertex(r, 20).y - end.y - 100) < 1e-3, "teleport"); s.step(w, kDt);
        CHECK(std::fabs(s.vertex(r, 0).y - 105) < 1e-3 && std::fabs(s.vertex(r, 20).y - end.y - 100) < 0.05, "the pin stayed behind: %g", s.vertex(r, 0).y);
    }
    // 7. The World: a force from before the sleep does not act a second time after it.
    {
        World w; BodyDef bd; bd.position = {0, 5, 0}; const int b = w.addSphere(bd, 0.2f);
        const Vec3 up{0, w.mass(b) * 9.81f, 0};
        w.step(kDt); w.setLinearVelocity(b, {}); w.applyForce(b, up); w.sleep(b); w.step(kDt); w.applyForce(b, up); w.step(kDt);
        CHECK(length(w.linearVelocity(b)) < 1e-3f, "%g m/s out of the sleep", double(w.linearVelocity(b).y));
    }
    // 8. Put into the ground: it comes out at `pushout`, what is above falls (from 0.5 m: 3.13 m/s), and it lies still.
    for (bool rope : {true, false}) {
        World w; w.params.groundPlane = true; SoftWorld s; s.params.enableSleep = false;
        int o[3];
        for (int k = 0; k < 3; ++k) {
            if (rope) o[k] = s.addRope({}, {-5, 0.3, double(k)}, {5, 0.5, double(k)}, 1000, 11);  // sags to 1.6 m below it
            else { ClothDef c; o[k] = s.addCloth(c, {0, -0.5, k * 2.0}, axisAngle({0, 0, 1}, 0.5f) * kFlat, 17, 17, 1, 1); }
        }
        const int n = s.view(o[0]).vertices;
        float fast = 0, late = 0, low = 0;
        for (int i = 0; i < 240; ++i) {
            s.step(w, kDt);
            for (int k = 0; k < 3; ++k) for (int j = 0; j < n; ++j) {
                const float v = length(s.velocity(o[k], j));
                fast = std::isfinite(v) ? std::fmax(fast, v) : 1e30f;
                if (i > 200) { late = std::fmax(late, v); low = std::fmin(low, float(s.vertex(o[k], j).y)); }
            }
        }
        std::printf("%s put into the ground: %.2f m/s at most, %.4f in the end\n", rope ? "ropes" : "cloths", double(fast), double(late));
        CHECK(fast < (rope ? 3.2f : 3.0f) && late < 0.05f && low > -1e-3f, "%s: %g m/s, in the end %g, lowest %g m", rope ? "ropes" : "cloths", double(fast), double(late), double(low));
    }
    // 9. A rope pinned over a post and pulled a few percent tighter than the way over it is long: nothing it could do is
    // right, but it keeps still.
    for (float tight : {-0.02f, 0.01f, 0.03f, 0.1f}) {
        World w; SoftWorld s; s.params.enableSleep = false; RopeDef d; const float R = 0.4f + d.thickness;
        BodyDef b; b.type = BodyType::Static; b.friction = 0.3f; b.rotation = axisAngle({1, 0, 0}, kPi / 2); w.addCapsule(b, 0.5f, 0.4f);
        const int r = s.addRope(d, {-1, 0.55, 0}, {1, 0.55, 0}, 60), end = s.ropeEnd(r); s.pin(r, 0); s.pin(r, end);
        double lo = -1.5, hi = 0.4;  // the height of the pins: two tangents and the arc between them
        for (int k = 0; k < 40; ++k) {
            const double y = 0.5 * (lo + hi), D = std::sqrt(1 + y * y), way = 2 * (std::sqrt(D * D - double(R * R)) + double(R) * (std::atan2(1.0, y) - std::acos(double(R) / D)));
            (way > 2 * (1 + double(tight)) ? lo : hi) = y;
        }
        float late = 0;
        for (int i = 0; i < 180; ++i) {
            const double y = 0.55 + (lo - 0.55) * std::fmin(1.0, i / 60.0);
            s.movePin(r, 0, {-1, y, 0}); s.movePin(r, end, {1, y, 0}); s.step(w, kDt);
            if (i > 120) for (int j = 0; j <= 60; ++j) { const float v = length(s.velocity(r, j)); late = std::isfinite(v) ? std::fmax(late, v) : 1e30f; }
        }
        CHECK(late < 0.05f, "a rope %g too tight shakes at %g m/s", double(tight), double(late));
    }
    return finish("soft3d_rules");
}
