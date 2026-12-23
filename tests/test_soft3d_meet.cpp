// Soft things against each other: momentum, weight, friction, nothing passes through, sleep.
#include <algorithm>
#include <cinttypes>
#include <cmath>
#include <cstdio>
#include <limits>
#include <tuple>
#include <vector>

#include "d3/core/detmath.h"
#include "d3/core/jobs.h"
#include "d3/physics/d3/soft.h"
#include "../d3physics/src/d3/soft_impl.h"
#include "check.h"

using namespace d3;
using namespace d3::phys::dim3;

// The places of particles are private: no user can write nan there, a bug could.
auto& inner(SoftWorld& s);
template <auto Member> struct Opened { friend auto& inner(SoftWorld& s) { return *(s.*Member); } };
template struct Opened<&SoftWorld::d_>;

namespace {

constexpr float kDt = 1.0f / 60, kG = 9.81f;
const Quat kFlat = axisAngle({1, 0, 0}, -1.5707963f);

Vec3 place(const SoftWorld& s, int o, int i) { return toVec3(s.vertex(o, i)); }
float lowest(const SoftWorld& s, int o) { float y = 1e9f; for (int i = 0; i < s.view(o).vertices; ++i) y = std::fmin(y, place(s, o, i).y); return y; }
float carried(const SoftWorld& s, int o) { float f = 0; for (int i = 0; i < s.view(o).vertices; ++i) if (s.pinned(o, i)) f -= s.pinForce(o, i).y; return f; }
void pinRim(SoftWorld& s, int o, int n) { for (int i = 0; i < n; ++i) for (int v : {i, (n - 1) * n + i, i * n, i * n + n - 1}) s.pin(o, v); }

// Height of the point above the surface, straight up; 9 if it is not over it.
float above(const SoftWorld& s, int cloth, Vec3 p) {
    const SoftView v = s.view(cloth);
    const Vec3 at = toVec3(v.origin);
    float best = 9;
    for (int t = 0; t < v.indexCount; t += 3) {
        const Vec3 a = v.at(int(v.indices[t])) + at, b = v.at(int(v.indices[t + 1])) + at - a, c = v.at(int(v.indices[t + 2])) + at - a, q = p - a;
        const float det = b.x * c.z - c.x * b.z;
        if (std::fabs(det) < 1e-12f) continue;
        const float u = (q.x * c.z - c.x * q.z) / det, w = (b.x * q.z - q.x * b.z) / det;
        if (u < 0 || w < 0 || u + w > 1) continue;
        const float h = q.y - b.y * u - c.y * w;
        if (std::fabs(h) < std::fabs(best)) best = h;
    }
    return best;
}

uint64_t manyThings(int threads) {
    Jobs jobs(threads);
    World w; w.params.groundPlane = true;
    SoftWorld s;
    if (threads > 1) s.setJobs(&jobs);
    for (int k = 0; k < 3; ++k) {
        const double x = 3 * k;
        SoftBodyDef b;
        s.addSoftBox(b, {x, 0.17, 0}, {}, {0.15f, 0.15f, 0.15f}, 4, 4, 4);
        ClothDef c; c.density = 0.1f * float(k + 1);
        const int sheet = s.addCloth(c, {x, 0.4, 0}, kFlat, 21 + 20 * (k == 1), 21 + 20 * (k == 1), 0.7f, 0.7f);
        RopeDef r;
        r.thickness = 0.01f;
        const int rope = s.addRope(r, DVec3{x - 0.4, 0.5, 0.05}, DVec3{x + 0.3, 0.6, -0.05}, 24);
        s.setVelocity(rope, {0, -3.0f * float(k), 0});
        s.setVelocity(sheet, {0.5f, 0, 0});
    }
    for (int i = 0; i < 60; ++i) s.step(w, kDt);
    return s.stateHash();
}

}  // namespace

int main() {
    // 1. Two jellies collide without gravity: the sum of the momenta stays, and they part again.
    {
        World w; w.params.gravity = {};
        SoftWorld s; SoftBodyDef d; d.damping = 0;
        const int a = s.addSoftBox(d, {-0.4, 0, 0}, {}, {0.15f, 0.15f, 0.15f}, 5, 5, 5), b = s.addSoftBox(d, {0.4, 0.07, 0.03}, {}, {0.15f, 0.15f, 0.15f}, 4, 4, 4);
        s.setVelocity(a, {2, 0, 0}); s.setVelocity(b, {-1, 0, 0});
        const Vec3 before = s.momentum(a) + s.momentum(b);
        int contacts = 0;
        for (int i = 0; i < 90; ++i) { s.step(w, kDt); contacts += s.stats().contacts; }
        const Vec3 off = s.momentum(a) + s.momentum(b) - before;
        const float va = s.momentum(a).x / s.mass(a), vb = s.momentum(b).x / s.mass(b);
        std::printf("two jellies: momentum %.3f, off by %.5f; %.3f and %.3f m/s after\n", double(before.x), double(length(off)), double(va), double(vb));
        CHECK(contacts > 0 && length(off) < 1e-3f * length(before), "momentum is off by %g", double(length(off)));
        CHECK(vb > va && vb - va < 3.0f, "they part with %g m/s after meeting with 3", double(vb - va));
    }
    // 2. A rope 45 times as heavy per point as the sheet falls on it: it stays on top, the rim carries both.
    // With 10 m/s it is thrown back up a metre and may come down beside it.
    for (float speed : {0.0f, 5.0f, 10.0f}) {
        World w; SoftWorld s; ClothDef c; RopeDef r; r.thickness = 0.01f;
        const int sheet = s.addCloth(c, {0, 1, 0}, kFlat, 33, 33, 1, 1);
        pinRim(s, sheet, 33);
        const int rope = s.addRope(r, DVec3{-0.3, 1.1, 0.013}, DVec3{0.3, 1.1, 0.02}, 20);
        s.setVelocity(rope, {0, -speed, 0});
        float gap = 9, force = 0;
        for (int i = 0; i < 480; ++i) {
            s.step(w, kDt);
            if (i % 4 == 0 && (speed <= 5 || i < 60)) for (int k = 0; k < s.view(rope).vertices; ++k) gap = std::fmin(gap, above(s, sheet, place(s, rope, k)));
            if (i >= 360) force += carried(s, sheet) / 120;
        }
        const float weight = (s.mass(sheet) + s.mass(rope)) * kG;
        std::printf("rope on a sheet, %.0f m/s: rim carries %.4f N, weight %.4f, smallest height %.4f\n", double(speed), double(force), double(weight), double(gap));
        CHECK(speed > 5 || std::fabs(force / weight - 1) < 0.02f, "the rim carries %g of %g N", double(force), double(weight));
        CHECK(gap > 0.005f, "the rope came to %g m", double(gap));
    }
    // 3. A sheet falls on a sheet with 10 m/s.
    {
        World w; SoftWorld s; ClothDef c; c.friction = 1;
        const int lower = s.addCloth(c, {0, 1, 0}, kFlat, 33, 33, 1, 1), upper = s.addCloth(c, {0.013, 1.1, 0.017}, kFlat, 21, 21, 0.5f, 0.5f);
        pinRim(s, lower, 33);
        s.setVelocity(upper, {0, -10, 0});
        float gap = 9;
        for (int i = 0; i < 300; ++i) {
            s.step(w, kDt);
            if (i % 4 == 0) for (int k = 0; k < 21 * 21; ++k) gap = std::fmin(gap, above(s, lower, place(s, upper, k)));
        }
        const float weight = (s.mass(lower) + s.mass(upper)) * kG;
        std::printf("sheet on a sheet: rim carries %.4f N, weight %.4f, smallest height %.4f\n", double(carried(s, lower)), double(weight), double(gap));
        CHECK(std::fabs(carried(s, lower) / weight - 1) < 0.02f, "the rim carries %g of %g N", double(carried(s, lower)), double(weight));
        CHECK(gap > 0.004f, "the upper sheet came to %g m", double(gap));
    }
    // 4. A rope over a stretched rope: it hangs there, both ends down.
    for (float speed : {0.0f, 10.0f}) {
        World w; SoftWorld s; RopeDef r; r.thickness = 0.01f; r.friction = 1;
        const int a = s.addRope(r, DVec3{-0.5, 1, 0}, DVec3{0.5, 1, 0}, 20), b = s.addRope(r, DVec3{0.012, 1.1, -0.5}, DVec3{0.012, 1.1, 0.5}, 20);
        s.pin(a, 0); s.pin(a, 20);
        s.setVelocity(b, {0, -speed, 0});
        float force = 0;
        for (int i = 0; i < 480; ++i) { s.step(w, kDt); if (i >= 240) force += carried(s, a) / 240; }
        float top = -9;
        for (int k = 0; k <= 20; ++k) top = std::fmax(top, place(s, b, k).y);
        const float weight = (s.mass(a) + s.mass(b)) * kG;
        std::printf("rope on a rope, %.0f m/s: pins carry %.4f N, weight %.4f, top %.4f over %.4f\n", double(speed), double(force), double(weight), double(top), double(place(s, a, 10).y));
        CHECK(top > place(s, a, 10).y + 0.015f, "the rope fell off or through: %g", double(top));
        CHECK(std::fabs(force / weight - 1) < 0.05f, "the pins carry %g of %g N", double(force), double(weight));
    }
    // 5. A sheet on a slope made of another one: a = g (sin - mu cos), or it stays.
    for (float mu : {0.2f, 0.8f}) {
        World w; SoftWorld s; ClothDef c; c.friction = mu; c.damping = 0; c.drag = 0; c.lift = 0;
        const float tilt = 0.4f;
        const Quat q = axisAngle({0, 0, 1}, -tilt) * kFlat;
        const Vec3 down = rotate(axisAngle({0, 0, 1}, -tilt), Vec3{1, 0, 0}), up = rotate(axisAngle({0, 0, 1}, -tilt), Vec3{0, 1, 0});
        const int slope = s.addCloth(c, {0, 0, 0}, q, 41, 21, 2, 1);
        for (int i = 0; i < 41 * 21; ++i) s.pin(slope, i);
        const Vec3 at = down * -0.5f + up * 0.0105f;
        const int sheet = s.addCloth(c, {at.x, at.y, at.z}, q, 13, 13, 0.4f, 0.4f);
        for (int i = 0; i < 40; ++i) s.step(w, kDt);
        const float v = dot(s.momentum(sheet), down) / s.mass(sheet), want = std::fmax(0.0f, det::sin(tilt) - mu * det::cos(tilt)) * kG * 40 * kDt;
        std::printf("sheet on a sloping sheet, friction %.1f: %.4f m/s (%.4f)\n", double(mu), double(v), double(want));
        CHECK(std::fabs(v - want) < 0.05f * kG * 40 * kDt * det::sin(tilt), "speed %g, formula %g", double(v), double(want));
    }
    // 6. A cloth on a jelly: they fall asleep and wake up together.
    {
        World w; w.params.groundPlane = true; SoftWorld s; SoftBodyDef b; ClothDef c;
        const int jelly = s.addSoftBox(b, {0, 0.21, 0}, {}, {0.2f, 0.2f, 0.2f}, 6, 6, 6), sheet = s.addCloth(c, {0, 0.45, 0}, kFlat, 17, 17, 0.5f, 0.5f);
        int i = 0;
        for (; i < 1200 && (s.isAwake(jelly) || s.isAwake(sheet)); ++i) s.step(w, kDt);
        float top = -9;
        for (int k = 0; k < 17 * 17; ++k) top = std::fmax(top, place(s, sheet, k).y);
        std::printf("cloth on a jelly: asleep after %d steps, top of the cloth %.4f\n", i, double(top));
        CHECK(!s.isAwake(jelly) && !s.isAwake(sheet), "no sleep within 20 s");
        CHECK(top > 0.39f, "the cloth fell through: %g", double(top));
        SoftWorld copy = s; World other = w;
        s.applyImpulse(jelly, 0, {0, 0.05f, 0});
        for (int k = 0; k < 3; ++k) s.step(w, kDt);
        CHECK(s.isAwake(jelly) && s.isAwake(sheet), "one woke up, the other did not");
        copy.destroy(jelly);
        for (int k = 0; k < 120; ++k) copy.step(other, kDt);
        CHECK(lowest(copy, sheet) < 0.05f && place(copy, sheet, 144).y < 0.05f, "it hangs in the air: %g", double(place(copy, sheet, 144).y));
    }
    // 7. Far from each other they are as if alone, bit for bit; and so if the filter says so.
    {
        const auto run = [&](bool first, bool second, float x, int group) {
            World w; SoftWorld s; ClothDef c; c.filter.group = group; std::vector<float> out;
            const int a = first ? s.addCloth(c, {0, 1, 0}, kFlat, 13, 13, 0.5f, 0.5f) : -1, b = second ? s.addCloth(c, {x, 1.05, 0}, kFlat, 9, 9, 0.3f, 0.3f) : -1;
            if (first) { s.pin(a, 0); s.pin(a, 12); }
            for (int i = 0; i < 60; ++i) { s.step(w, kDt); if (first && second) CHECK(s.stats().contacts == 0, "contacts"); }
            for (int o : {a, b}) if (o >= 0) for (int i = 0; i < s.view(o).vertices; ++i) { const Vec3 p = place(s, o, i); out.push_back(p.x); out.push_back(p.y); out.push_back(p.z); }
            return out;
        };
        for (const auto& [x, group] : {std::pair<float, int>{2.0f, 0}, std::pair<float, int>{0.0f, -1}}) {
            std::vector<float> one = run(true, false, x, group);
            const std::vector<float> two = run(false, true, x, group), both = run(true, true, x, group);
            one.insert(one.end(), two.begin(), two.end());
            CHECK(one == both, "two sheets that do not touch change each other (x = %g)", double(x));
        }
    }
    // 8. Any number of threads, same bits; wild speeds stay finite.
    {
        const uint64_t one = manyThings(1), golden = 0xec92911dd1417952ULL;
        std::printf("meeting scene hash: 0x%016" PRIx64 "\n", one);
        CHECK(one == manyThings(2) && one == manyThings(4), "other bits with threads");
        CHECK(one == golden, "hash differs from golden");
        World w; w.params.groundPlane = true; SoftWorld s; SoftBodyDef d; ClothDef c; RopeDef r;
        const int a = s.addSoftBox(d, {0, 1, 0}, {}, {0.2f, 0.2f, 0.2f}, 3, 3, 3), b = s.addCloth(c, {0.5, 1, 0}, {}, 17, 17, 1, 1), e = s.addRope(r, DVec3{-0.5, 1, 0}, DVec3{-0.5, 2, 0}, 9);
        s.setVelocity(a, {200, 0, 0}); s.setVelocity(b, {-200, 0, 0}); s.setVelocity(e, {300, 0, 0});
        for (int i = 0; i < 120; ++i) s.step(w, kDt);
        for (int o : {a, b, e}) CHECK(finite(s.momentum(o)) && finite(place(s, o, 0)), "not finite");
    }
    // 9. Self collision: the pairs from the grid are those of a plain double loop.
    {
        uint32_t seed = 7;
        const auto random = [&] { seed = seed * 1664525u + 1013904223u; return float(seed >> 8) / 16777216.0f; };
        for (const auto& [count, wide, speed] : {std::tuple<int, float, float>{1000, 1.0f, 0.5f}, std::tuple<int, float, float>{777, 0.2f, 0.0f}, std::tuple<int, float, float>{501, 2.0f, 100.0f}, std::tuple<int, float, float>{3, 0.01f, 1.0f}}) {
            soft::Object o;
            o.n = count; o.selfCollision = true; o.cell = 0.05f; o.selfDistance = 0.04f; o.dt = kDt;
            for (auto* a : {&o.x, &o.y, &o.z, &o.vx, &o.vy, &o.vz}) a->resize(size_t(count + 7) & ~size_t(3));
            for (int i = 0; i < count; ++i) {
                const size_t k = size_t(i);
                o.x[k] = wide * random() - 3; o.y[k] = 0.3f * wide * random(); o.z[k] = wide * random();
                o.vx[k] = 5 + speed * random(); o.vy[k] = speed * random(); o.vz[k] = speed * random();
                Vec3 rest; rest.x = 0.3f * random(); rest.y = 0.3f * random();
                o.restAt.push_back(rest);
            }
            soft::findSelf(o, {});
            double mean[3] = {}, fast = 0;
            for (int i = 0; i < count; ++i) { mean[0] += double(o.vx[size_t(i)]) / count; mean[1] += double(o.vy[size_t(i)]) / count; mean[2] += double(o.vz[size_t(i)]) / count; }
            for (int i = 0; i < count; ++i) fast = std::fmax(fast, std::hypot(double(o.vx[size_t(i)]) - mean[0], double(o.vy[size_t(i)]) - mean[1], double(o.vz[size_t(i)]) - mean[2]));
            const double reach = 0.04 + std::fmin(2 * fast * double(kDt), 0.04);
            std::vector<std::pair<int, int>> got, want;
            int border = 0;  // too close to the limit for float
            const auto far = [&](int i, int j, double& d, double& r) {
                const size_t a = size_t(i), b = size_t(j);
                d = std::hypot(double(o.x[a]) - double(o.x[b]), double(o.y[a]) - double(o.y[b]), double(o.z[a]) - double(o.z[b]));
                r = std::hypot(double(o.restAt[a].x) - double(o.restAt[b].x), double(o.restAt[a].y) - double(o.restAt[b].y));
            };
            const auto unsure = [&](double d, double r) { return std::fabs(d - reach) < 1e-5 || std::fabs(r - 0.105) < 1e-6; };
            double d, r;
            for (const auto& p : o.selfPairs) { far(p.a, p.b, d, r); if (!unsure(d, r)) got.push_back({p.a, p.b}); }
            for (int i = 0; i < count; ++i) for (int j = i + 1; j < count; ++j) { far(i, j, d, r); if (unsure(d, r)) ++border; else if (d <= reach && r >= 0.105) want.push_back({i, j}); }
            std::sort(got.begin(), got.end());
            std::printf("self collision, %d points: %zu pairs, by brute force %zu, on the limit %d\n", count, got.size(), want.size(), border);
            CHECK(got == want, "the grid finds other pairs");
        }
    }
    // 12. A place or a speed that is no number, or far beyond all measure, in one of three things that touch: it is
    // stopped and counted once, goes on, and nobody else notices more than that it stopped.
    {
        const float inf = std::numeric_limits<float>::infinity(), bad[] = {std::nanf(""), inf, -inf, 1e30f, -3e38f};
        int stopped = 0, runs = 0;
        for (int who = 0; who < 4; ++who) for (int which = 0; which < 5; ++which) {
            World w; w.params.groundPlane = true; SoftWorld s; ClothDef c; c.selfCollision = true;
            const bool rope = who == 3;  // the third thing: a cloth on the other, or a rope with a ball on it
            const int id[3] = {s.addSoftBox({}, {0, 0.15, 0}, {}, {0.15f, 0.15f, 0.15f}, 3, 3, 3), s.addCloth(c, {0, 0.36, 0}, kFlat, 17, 17, 0.8f, 0.8f),
                               rope ? s.addRope({}, {-0.5, 0.43, 0}, {0.5, 0.43, 0}, 30) : s.addCloth(c, {0.02, 0.39, 0.01}, kFlat, 17, 17, 0.8f, 0.8f)};
            BodyDef bd; bd.position = {rope ? 0.0 : 2.0, 0.55, 0}; bd.density = 300; const int ball = w.addSphere(bd, 0.05f);
            for (int i = 0; i < 20; ++i) s.step(w, kDt);
            auto& d = inner(s);
            soft::Object& o = d.objects[size_t(std::min(who, 2))];
            const size_t at = size_t(o.n / 2);
            const float v = bad[which];
            if ((which + who) % 2) o.y[at] = v; else o.vx[at] = v;
            if (which == 4) o.x[0] = v;
            {   // the searches by themselves: with this in it, and with the World none the wiser
                const soft::Step st{&d.proxies, &d.objects, &w.data(), &s.params, w.params.gravity};
                soft::Object copy = o;
                soft::findSelf(copy, {});
                for (int k = 0; k < 3; ++k) { soft::Object a = d.objects[size_t(k)]; a.company = {0, 1, 2}; a.company.erase(a.company.begin() + k); a.box = {{-3, -3, -3}, {3, 3, 3}}; soft::findMeetings(a, k, st, kDt); }
            }
            float fast = 0, far = 0;
            for (int i = 0; i < 30; ++i) {
                s.step(w, kDt);
                for (int k = 0; k < 3; ++k) for (int p = 0; p < s.view(id[k]).vertices; ++p) {
                    const float u = length(s.velocity(id[k], p)); const DVec3 x = s.vertex(id[k], p);
                    fast = std::isfinite(u) ? std::fmax(fast, u) : inf;
                    far = std::isfinite(x.x + x.y + x.z) ? std::fmax(far, float(std::fmax(std::fabs(x.x), std::fmax(std::fabs(x.y), std::fabs(x.z))))) : inf;
                }
                fast = std::isfinite(length(w.linearVelocity(ball))) ? std::fmax(fast, length(w.linearVelocity(ball))) : inf;
            }
            ++runs; stopped += s.stats().stopped;
            CHECK(fast < 10 && far < 2, "thing %d, case %d: %g m/s, %g m away", who, which, double(fast), double(far));
            CHECK(s.stats().stopped == 1, "thing %d, case %d: stopped %d times", who, which, s.stats().stopped);
        }
        std::printf("no numbers: %d of %d stopped\n", stopped, runs);
        SoftWorld s; World w; const int r = s.addRope({}, {0, 0, 0}, {1, 0, 0}, 10);
        s.teleport(r, {1e30f, 0, 0}); CHECK(s.vertex(r, 0).x < 1, "teleported out of the world"); s.step(w, kDt);
    }
    return finish("soft3d_meet");
}
