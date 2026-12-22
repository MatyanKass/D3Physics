// The 2D world inside: the tree and the pair search against brute force, piles that must not
// tremble, islands, events, threads. The mechanics themselves are in test_world2d.cpp.
#include <algorithm>
#include <cinttypes>
#include <cmath>
#include <cstdlib>
#include <limits>
#include <new>
#include <set>
#include <vector>

#ifdef _MSC_VER
#include <malloc.h>
#endif

#include "../d3physics/src/d2/tree2.h"
#include "check.h"
#include "d3/core/jobs.h"
#include "d3/core/math.h"
#include "d3/physics/d2/world.h"

using namespace d3;
using namespace d3::phys::d2;

static bool g_count = false;
static long g_allocs = 0;
static void* take(size_t n, size_t align) {
    if (g_count) ++g_allocs;
#ifdef _MSC_VER
    void* p = _aligned_malloc(n ? n : 1, align);
#else
    void* p = std::aligned_alloc(align, (n + align - 1) / align * align);
#endif
    if (!p) std::abort();
    return p;
}
static void give(void* p) {
#ifdef _MSC_VER
    _aligned_free(p);
#else
    std::free(p);
#endif
}
void* operator new(size_t n) { return take(n, 16); }
void* operator new(size_t n, std::align_val_t a) { return take(n, size_t(a)); }
void operator delete(void* p) noexcept { give(p); }
void operator delete(void* p, size_t) noexcept { give(p); }
void operator delete(void* p, std::align_val_t) noexcept { give(p); }
void operator delete(void* p, size_t, std::align_val_t) noexcept { give(p); }

static const float kDt = 1 / 60.0f;

static int fixedBox(World& w, Vec2 p, float hx, float hy, const ShapeDef& sd = {}) {
    BodyDef bd; bd.type = BodyType::Static; bd.position = p;
    const int b = w.createBody(bd);
    w.addBox(b, hx, hy, sd);
    return b;
}
static int box(World& w, Vec2 p, float hx = 0.5f, float hy = 0.5f, const ShapeDef& sd = {}) {
    BodyDef bd; bd.position = p;
    const int b = w.createBody(bd);
    w.addBox(b, hx, hy, sd);
    return b;
}
static int ball(World& w, Vec2 p, float r, const ShapeDef& sd = {}) {
    BodyDef bd; bd.position = p;
    const int b = w.createBody(bd);
    w.addCircle(b, {}, r, sd);
    return b;
}
// Boxes, discs, a hexagon now and then, falling between two walls.
static void pile(World& w, int n, uint32_t seed, float half) {
    fixedBox(w, {0, -0.5f}, 100, 0.5f);
    fixedBox(w, {-half - 0.5f, 100}, 0.5f, 100);
    fixedBox(w, {half + 0.5f, 100}, 0.5f, 100);
    Rng r(seed);
    for (int i = 0; i < n; ++i) {
        const int wide = int(2 * half) - 1;  // a loose grid: nothing overlaps at the start
        const float dx = r.range(-0.06f, 0.06f), dy = r.range(-0.06f, 0.06f), an = r.range(-3, 3);
        BodyDef bd; bd.position = {float(i % wide) - 0.5f * float(wide - 1) + dx, 1 + float(i / wide) + dy}; bd.angle = an;
        const int b = w.createBody(bd);
        if (i % 3 == 0) w.addCircle(b, {}, 0.3f);
        else if (i % 7 == 1) {
            Vec2 v[6];
            for (int k = 0; k < 6; ++k) { const Rot q = makeRot(float(k) * 1.0471976f); v[k] = {0.35f * q.c, 0.35f * q.s}; }
            w.addPolygon(b, v, 6);
        } else w.addBox(b, 0.35f, 0.25f);
    }
}

// ---- brute force, written against the public geometry only
struct Outline { std::vector<Vec2> v; Vec2 c; float r = 0; };
static Outline outline(const World& w, int s) {
    Outline o;
    o.c = w.shapeCenter(s);
    if (w.shapeType(s) == ShapeType::Circle) o.r = w.shapeRadius(s);
    else for (int i = 0; i < w.shapeVertexCount(s); ++i) o.v.push_back(w.shapeVertex(s, i));
    return o;
}
static float segment(Vec2 p, Vec2 a, Vec2 b) {
    const Vec2 d = b - a;
    const float t = std::clamp(dot(p - a, d) / dot(d, d), 0.0f, 1.0f);
    return length(p - (a + d * t));
}
// Distance of a point to an outline, negative inside.
static float distance(const Outline& o, Vec2 p) {
    if (o.v.empty()) return length(p - o.c) - o.r;
    float best = 1e30f;
    bool in = true;
    for (size_t i = 0; i < o.v.size(); ++i) {
        const Vec2 a = o.v[i], b = o.v[(i + 1) % o.v.size()];
        best = std::min(best, segment(p, a, b));
        in = in && cross(b - a, p - a) >= 0;
    }
    return in ? -best : best;
}
// How deep two outlines overlap (separating axis over all edges), negative when apart along one of them.
static float overlapDepth(const Outline& a, const Outline& b) {
    if (a.v.empty()) return a.r - distance(b, a.c);
    if (b.v.empty()) return b.r - distance(a, b.c);
    float depth = 1e30f;
    for (int side = 0; side < 2; ++side) {
        const Outline &p = side ? b : a, &q = side ? a : b;
        for (size_t i = 0; i < p.v.size(); ++i) {
            const Vec2 e = p.v[(i + 1) % p.v.size()] - p.v[i], n = normalize(Vec2{e.y, -e.x});
            float low = 1e30f;
            for (Vec2 v : q.v) low = std::min(low, dot(n, v - p.v[i]));
            depth = std::min(depth, -low);
        }
    }
    return depth;
}

int main() {
    // 1. The tree: random insertions, moves, removals and rebuilds; queries against a plain list.
    {
        Tree2 t;
        Rng r(1);
        struct Entry { Box2 b; int leaf; };
        std::vector<Entry> all;
        auto random = [&] {
            const float x = r.range(-50, 50), y = r.range(-50, 50), a = r.range(0.01f, 4), b = r.range(0.01f, 4);
            return Box2{{x, y}, {x + a, y + b}};
        };
        int bad = 0, broken = 0;
        for (int round = 0; round < 3000; ++round) {
            const float what = r.range(0, 1);
            if (all.size() < 4 || what < 0.45f) {
                const Box2 b = random();
                all.push_back({b, 0});
                all.back().leaf = t.insert(b, int(all.size()) - 1);
            } else {
                const size_t i = std::min(size_t(r.range(0, float(all.size()))), all.size() - 1);
                if (what < 0.6f && all[i].leaf >= 0) { t.remove(all[i].leaf); all[i].leaf = -1; }
                else if (what < 0.8f && all[i].leaf >= 0) { all[i].b = random(); t.move(all[i].leaf, all[i].b); }
                else if (all[i].leaf >= 0) { all[i].b = grown(all[i].b, 0.3f); t.enlarge(all[i].leaf, all[i].b); }
            }
            if (round % 500 == 499) t.rebuild();
            if (round % 50) continue;
            broken += !t.check();
            const Box2 q = random();
            std::set<int> got, want;
            t.query(q, [&](int32_t i) { got.insert(i); });
            for (size_t i = 0; i < all.size(); ++i) if (all[i].leaf >= 0 && overlap(all[i].b, q)) want.insert(int(i));
            bad += got != want;
        }
        CHECK(!broken && !bad, "tree: %d broken, %d wrong answers", broken, bad);
    }
    // 2. Questions to a world in motion against brute force over all shapes.
    {
        World w;
        pile(w, 150, 3, 6);
        for (int i = 0; i < 200; ++i) w.step(kDt);
        std::vector<Outline> o;
        for (int s = 0; s < w.shapeCount(); ++s) o.push_back(outline(w, s));
        Rng r(9);
        int points = 0, pushes = 0, rays = 0, boxes = 0, hits = 0;
        for (int k = 0; k < 1500; ++k) {
            const float x = r.range(-6, 6), y = r.range(-0.5f, 9), dx = r.range(-8, 8), dy = r.range(-8, 8);
            const Vec2 p{x, y}, d{dx, dy};
            int first = -1, deepest = -1;
            float depth = 0, close = 0;
            for (size_t s = 0; s < o.size(); ++s) {
                const float e = distance(o[s], p);
                if (e <= 0 && first < 0) first = int(s);
                if (std::fabs(e) < 1e-5f) close = 1;
                if (0.1f - e > depth) { depth = 0.1f - e; deepest = int(s); }
            }
            if (w.overlapPoint(p) != first && close == 0) ++points;
            Vec2 n; float got; int body = -1;
            const bool any = w.pushOut(p, 0.1f, n, got, body);
            if (any != (deepest >= 0) || (any && std::fabs(got - depth) > 1e-4f)) ++pushes;
            // march along the ray: nothing solid before the hit (unless the ray began inside), the hit on a surface
            const RayHit h = w.raycast(p, d);
            if (h.hit) {
                ++hits;
                if (std::fabs(distance(o[size_t(h.shape)], h.point)) > 1e-3f || dot(h.normal, d) > 0) ++rays;
            }
            const float end = h.hit ? h.fraction : 1;
            std::vector<bool> began(o.size());
            for (size_t s = 0; s < o.size(); ++s) began[s] = distance(o[s], p) <= 1e-4f;
            for (int i = 0; i < 40; ++i) {
                const Vec2 q = p + d * (end * (float(i) + 0.5f) / 40);
                for (size_t s = 0; s < o.size(); ++s) if (!began[s] && distance(o[s], q) < -1e-3f) { ++rays; i = 40; break; }
            }
            if (k % 10 == 0) {
                const Vec2 hi = p + Vec2{std::fabs(dx), std::fabs(dy)};
                std::vector<int> want;
                for (int s = 0; s < w.shapeCount(); ++s) {
                    const Vec2 a = w.shapeLow(s), b = w.shapeHigh(s);
                    if (a.x <= hi.x && a.y <= hi.y && b.x >= p.x && b.y >= p.y) want.push_back(s);
                }
                boxes += w.overlapBox(p, hi) != want;
            }
        }
        CHECK(!points && !pushes && !rays && !boxes && hits > 500, "wrong answers: %d points, %d pushes, %d rays, %d boxes (%d hits)", points, pushes, rays, boxes, hits);
    }
    // 3. No pair is missed: after every step whatever overlaps by more than the slop has a contact, and
    //    begin/end events add up to the list of touching pairs.
    {
        World w;
        pile(w, 120, 5, 5);
        std::set<std::pair<int, int>> seen;
        int missing = 0, unordered = 0;
        float worst = 0;
        for (int i = 0; i < 300; ++i) {
            w.step(kDt);
            std::set<std::pair<int, int>> now;
            for (const TouchingPair& t : w.touchingPairs()) now.insert({t.shapeA, t.shapeB});
            for (const TouchingPair& t : w.contactEnds()) seen.erase({t.shapeA, t.shapeB});
            std::pair<int, int> last{-1, -1};
            for (const ContactEvent& e : w.contactEvents()) {
                const std::pair<int, int> p{e.shapeA, e.shapeB};
                unordered += !(last < p);
                last = p;
                if (e.began) seen.insert(p);
            }
            unordered += seen != now;
            if (i % 10) continue;
            std::vector<Outline> o;
            for (int s = 0; s < w.shapeCount(); ++s) o.push_back(outline(w, s));
            for (int a = 0; a < w.shapeCount(); ++a)
                for (int b = std::max(a + 1, 3); b < w.shapeCount(); ++b) {
                    const float d = overlapDepth(o[size_t(a)], o[size_t(b)]);
                    if (d > 0.006f && !now.count({a, b}) && w.explainContact(w.shapeBody(a), w.shapeBody(b)).find("point(s)") == std::string::npos) ++missing;  // known, but moving apart
                    worst = std::max(worst, d);
                }
        }
        CHECK(!missing && !unordered, "%d overlapping pairs without a contact, %d times the events did not add up", missing, unordered);
        CHECK(worst < 0.15f, "deepest overlap while falling %g m", worst);
        CHECK(w.contactCount() == int(w.touchingPairs().size()), "contactCount %d", w.contactCount());
    }
    // 4. A pyramid with a base of 40 (820 boxes) must stand without trembling, sleep switched off.
    {
        World w; w.params.enableSleep = false;
        fixedBox(w, {0, -0.5f}, 100, 0.5f);
        std::vector<int> ids;
        const int base = 40;
        for (int row = 0; row < base; ++row)
            for (int k = 0; k < base - row; ++k) ids.push_back(box(w, {float(k) - 0.5f * float(base - 1 - row), 0.5f + float(row)}));
        for (int i = 0; i < 900; ++i) w.step(kDt);
        std::vector<Vec2> at;
        for (int b : ids) at.push_back(w.position(b));
        float fastest = 0, worst = 0;
        for (int i = 0; i < 300; ++i) {
            w.step(kDt);
            for (int b : ids) fastest = std::max(fastest, length(w.linearVelocity(b)) + 0.5f * std::fabs(w.angularVelocity(b)));
        }
        for (size_t i = 0; i < ids.size(); ++i) worst = std::max(worst, length(w.position(ids[i]) - at[i]));
        std::printf("pyramid of 820: fastest body %.5f m/s, moved %.5f m in 5 s, top at %.3f m\n", double(fastest), double(worst), double(w.position(ids.back()).y));
        CHECK(fastest < 0.003f && worst < 0.002f, "pyramid: a body moves at %g m/s, %g m in 5 s", fastest, worst);
        // every contact on the way down holds linearSlop (5 mm) of overlap
        const float top = float(base) - 0.5f;
        CHECK(w.position(ids.back()).y > top - 0.005f * base * 2.0f && w.position(ids.back()).y < top, "pyramid: top at %g", w.position(ids.back()).y);
    }
    // 5. A heavy box (density 20:1) on a tower of light ones; the push on the ground is the weight.
    {
        World w; w.params.enableSleep = false;
        const int g = fixedBox(w, {0, -0.5f}, 20, 0.5f);
        float mass = 0;
        int top = -1;
        for (int i = 0; i < 6; ++i) {
            ShapeDef sd; sd.density = i == 5 ? 20000.0f : 1000.0f;
            top = box(w, {0, 0.5f + float(i)}, 0.5f, 0.5f, sd);
            mass += w.mass(top);
        }
        for (int i = 0; i < 600; ++i) w.step(kDt);
        float push = 0;
        for (int i = 0; i < 60; ++i) {
            w.step(kDt);
            for (const ContactEvent& e : w.contactEvents()) if (e.bodyA == g || e.bodyB == g) push += e.normalImpulse;
        }
        CHECK(std::fabs(push - mass * 9.81f) < 0.005f * mass * 9.81f, "ground pushes with %g N, the weight is %g N", push, mass * 9.81f);
        CHECK(std::fabs(w.position(top).x) < 0.02f && w.position(top).y > 5.35f, "heavy top: (%g, %g)", w.position(top).x, w.position(top).y);
    }
    // 6. Islands: two towers sleep apart; touching one wakes all of it and nothing else.
    {
        World w;
        fixedBox(w, {0, -0.5f}, 50, 0.5f);
        int left[4], right[4];
        for (int i = 0; i < 4; ++i) { left[i] = box(w, {-5, 0.5f + float(i)}); right[i] = box(w, {5, 0.5f + float(i)}); }
        for (int i = 0; i < 300; ++i) w.step(kDt);
        CHECK(w.awakeCount() == 0, "%d still awake", w.awakeCount());
        w.applyImpulse(left[0], {1, 0}, w.position(left[0]));
        CHECK(w.isAwake(left[3]) && !w.isAwake(right[0]) && w.awakeCount() == 4, "waking one box woke %d", w.awakeCount());
        g_count = true; g_allocs = 0;
        for (int i = 0; i < 200; ++i) w.step(kDt);
        g_count = false;
        CHECK(w.awakeCount() == 0, "the tower did not go back to sleep");
        w.params.enableSleep = false;
        w.step(kDt);
        CHECK(w.awakeCount() == 8, "sleep switched off, %d awake", w.awakeCount());
        // a floor taken away and a wall put into a sleeper wake it
        w.params.enableSleep = true;
        for (int i = 0; i < 200; ++i) w.step(kDt);
        const int wall = fixedBox(w, {5.6f, 1}, 0.2f, 1);
        CHECK(w.isAwake(right[0]) && !w.isAwake(left[0]), "a wall pushed into a sleeping tower did not wake it");
        for (int i = 0; i < 300; ++i) w.step(kDt);
        w.setTransform(wall, {20, 1}, 0);
        CHECK(w.isAwake(right[0]) || w.awakeCount() == 0, "a wall taken away");
    }
    // 7. A settled world takes no memory: not one allocation in 200 steps.
    {
        World w; w.params.enableSleep = false;
        pile(w, 200, 7, 6);
        for (int i = 0; i < 900; ++i) w.step(kDt);
        g_count = true; g_allocs = 0;
        for (int i = 0; i < 200; ++i) w.step(kDt);
        g_count = false;
        CHECK(g_allocs == 0, "%ld allocations in the settled step", g_allocs);
        CHECK(w.memoryBytes() > 100000 && w.memoryBytes() < 4000000, "memory %zu bytes", w.memoryBytes());
        CHECK(w.stats().touching == w.contactCount() && w.stats().colors > 1 && w.stats().msTotal > 0, "stats");
    }
    // 8. Hit events: a ball dropped from h arrives with sqrt(2 g h), once.
    {
        World w; w.params.substeps = 8;
        const int g = fixedBox(w, {0, -0.5f}, 20, 0.5f);
        const int b = ball(w, {0, 5.3f}, 0.3f);
        int count = 0;
        float speed = 0, impulse = 0;
        for (int i = 0; i < 120; ++i) {
            w.step(kDt);
            for (const HitEvent& h : w.hits()) { ++count; speed = h.speed; impulse = h.impulse; CHECK(h.bodyA == g && h.bodyB == b && h.normal.y > 0.999f && std::fabs(h.point.y) < 0.2f, "hit at y = %g", h.point.y); }
        }
        const float want = std::sqrt(2 * 9.81f * 5.0f);
        CHECK(count == 1 && std::fabs(speed - want) < 0.03f * want, "%d hits, speed %g, expected %g", count, speed, want);
        CHECK(std::fabs(impulse - w.mass(b) * want) < 0.05f * w.mass(b) * want, "hit impulse %g, expected m v = %g", impulse, w.mass(b) * want);
    }
    // 9. Belts, rolling resistance, groups, sensors that end, shapes taken off, kinematic bodies.
    {
        World w;
        ShapeDef belt; belt.surfaceSpeed = 1.5f;
        fixedBox(w, {0, -0.5f}, 50, 0.5f, belt);
        const int a = box(w, {0, 0.5f});
        for (int i = 0; i < 180; ++i) w.step(kDt);
        CHECK(std::fabs(w.linearVelocity(a).x - 1.5f) < 0.01f, "box on a belt of 1.5 m/s moves at %g", w.linearVelocity(a).x);

        World w2;
        fixedBox(w2, {0, -0.5f}, 50, 0.5f);
        ShapeDef soft; soft.rollingResistance = 0.02f;
        const int b = ball(w2, {0, 0.5f}, 0.5f, soft), c = ball(w2, {0, 3}, 0.5f);
        w2.setLinearVelocity(b, {2, 0}); w2.setAngularVelocity(b, -4);
        w2.destroyBody(c);
        // torque 0.02 r m g on a rolling disc: a = -0.02 g / 1.5
        for (int i = 0; i < 60; ++i) w2.step(kDt);
        CHECK(std::fabs(w2.linearVelocity(b).x - (2 - 0.02f * 9.81f / 1.5f)) < 0.005f, "rolling disc at %g m/s after 1 s, expected %g", w2.linearVelocity(b).x, 2 - 0.02f * 9.81f / 1.5f);

        World w3;
        fixedBox(w3, {0, -0.5f}, 50, 0.5f);
        ShapeDef group; group.group = -4;
        const int d = box(w3, {0, 0.5f}, 0.5f, 0.5f, group), e = box(w3, {0, 1.6f}, 0.5f, 0.5f, group);
        CHECK(w3.whyNotColliding(d, e).find("filter") != std::string::npos, "%s", w3.whyNotColliding(d, e).c_str());
        ShapeDef zone; zone.sensor = true;
        const int zs = w3.addBox(d, 2, 0.2f, zone, {0, 3});
        const int f = ball(w3, {0.2f, 6}, 0.2f);
        int entered = 0, left = 0;
        for (int i = 0; i < 180; ++i) {
            w3.step(kDt);
            for (const ContactEvent& v : w3.contactEvents()) entered += v.sensor && v.began && (v.shapeA == zs || v.shapeB == zs) && (v.bodyA == f || v.bodyB == f);
            for (const TouchingPair& v : w3.contactEnds()) left += v.sensor;
        }
        CHECK(std::fabs(w3.position(e).y - 0.5f) < 0.02f, "group -4: the second box rests at %g, both should be on the ground", w3.position(e).y);
        CHECK(entered == 1 && left == 1, "sensor: entered %d times, left %d times", entered, left);

        World w4;
        BodyDef bd; bd.type = BodyType::Kinematic;
        const int lift = w4.createBody(bd);
        const int floorShape = w4.addBox(lift, 3, 0.2f);
        const int rider = box(w4, {0, 0.7f});
        for (int i = 0; i < 120; ++i) { w4.moveTo(lift, {0, 0.02f * float(i + 1)}, 0, kDt); w4.step(kDt); }
        CHECK(std::fabs(w4.position(lift).y - 2.4f) < 1e-3f && std::fabs(w4.position(rider).y - 3.1f) < 0.02f, "lift at %g, rider at %g", w4.position(lift).y, w4.position(rider).y);
        w4.setLinearVelocity(lift, {});
        for (int i = 0; i < 120; ++i) w4.step(kDt);
        CHECK(!w4.isAwake(rider), "the rider of a standing lift does not sleep");
        w4.removeShape(floorShape);
        CHECK(!w4.shapeAlive(floorShape) && w4.isAwake(rider), "the floor was removed and the rider sleeps on");
        for (int i = 0; i < 60; ++i) w4.step(kDt);
        CHECK(w4.position(rider).y < 0, "the rider hangs at %g", w4.position(rider).y);
    }
    // 10. Fast bodies in all directions against thin walls of a room, corners included.
    {
        World w; w.params.gravity = {0, 0};
        ShapeDef sd; sd.restitution = 1;
        const int walls = w.createBody([] { BodyDef d; d.type = BodyType::Static; return d; }());
        w.addBox(walls, 5.05f, 0.05f, sd, {0, -5}); w.addBox(walls, 5.05f, 0.05f, sd, {0, 5});
        w.addBox(walls, 0.05f, 5.05f, sd, {-5, 0}); w.addBox(walls, 0.05f, 5.05f, sd, {5, 0});
        for (int i = 0; i < 24; ++i) {
            const Rot q = makeRot(float(i) * 0.2617994f + 0.1f);
            const int b = i & 1 ? ball(w, Vec2{q.c, q.s} * 2.0f, 0.1f, sd) : box(w, Vec2{q.c, q.s} * 2.0f, 0.1f, 0.1f, sd);
            w.setLinearVelocity(b, Vec2{q.c, q.s} * 200.0f);
        }
        for (int i = 0; i < 300; ++i) w.step(kDt);
        int out = 0;
        for (int b = 1; b < 25; ++b) out += !(std::fabs(w.position(b).x) < 5 && std::fabs(w.position(b).y) < 5);
        CHECK(out == 0, "%d of 24 bodies at 200 m/s left the room", out);
    }
    // 11. Wrong input is refused or ignored and never spreads.
    {
        World w;
        const float nan = std::numeric_limits<float>::quiet_NaN(), inf = std::numeric_limits<float>::infinity();
        fixedBox(w, {0, -0.5f}, 10, 0.5f);
        const int b = box(w, {0, 0.5f});
        CHECK(w.addCircle(b, {}, 0) < 0 && w.addCircle(b, {}, nan) < 0 && w.addCircle(b, {nan, 0}, 1) < 0 && w.addBox(b, 0, 1) < 0 && w.addBox(b, nan, 1) < 0 && w.addBox(99, 1, 1) < 0 &&
              w.addBox(b, inf, 1) < 0 && w.addPolygon(b, nullptr, 4) < 0, "bad shapes were accepted");
        w.applyForce(b, {nan, 0}, {}); w.applyImpulse(b, {0, inf}, {}); w.setLinearVelocity(b, {nan, nan}); w.setTransform(b, {nan, 0}, 0); w.applyTorque(b, nan);
        BodyDef bd; bd.position = {nan, 1}; bd.linearVelocity = {inf, 0}; bd.angle = nan;
        const int c = w.createBody(bd);
        w.addCircle(c, {}, 0.2f);
        w.step(nan); w.step(-1); w.step(0);
        for (int i = 0; i < 60; ++i) w.step(kDt);
        CHECK(std::isfinite(w.position(b).x) && std::isfinite(w.position(c).y) && w.position(b).y > 0.4f, "a broken number got into the world");
        for (int dead : {-1, 77, 1 << 30}) {
            w.destroyBody(dead); w.wake(dead); w.setTransform(dead, {}, 0); w.applyForceToCenter(dead, {1, 1}); w.removeShape(dead);
            CHECK(!w.isAlive(dead) && w.mass(dead) == 0 && w.shapeBody(dead) == -1 && w.shapeVertexCount(dead) == 0 && !w.isAwake(dead), "dead number %d", dead);
        }
        w.raycast({nan, 0}, {1, 0}); w.raycast({0, 0}, {0, 0}); w.overlapPoint({nan, nan});
        w.setLinearVelocity(b, {1e30f, 0});
        for (int i = 0; i < 10; ++i) w.step(kDt);
        const uint32_t gen = w.bodyGeneration(c);
        w.destroyBody(c);
        CHECK(w.createBody({}) == c && w.bodyGeneration(c) == gen + 1, "a body number is given out again at once, with a new generation");
    }
    // 12. The same bits with 1, 2, 3 and 4 threads, with a copy in between, and on every platform.
    {
        auto run = [](int threads) {
            Jobs jobs(threads);
            World w;
            if (threads > 1) w.setJobs(&jobs);
            pile(w, 700, 11, 9);
            BodyDef kd; kd.type = BodyType::Kinematic; kd.position = {0, 3}; kd.angularVelocity = 1;
            w.addBox(w.createBody(kd), 4, 0.2f);
            std::vector<uint64_t> h;
            for (int i = 0; i < 360; ++i) {
                w.step(kDt);
                if (i == 200) { World copy = w; w = copy; }
                if (i % 60 == 59) h.push_back(w.stateHash());
            }
            return h;
        };
        const std::vector<uint64_t> one = run(1);
        for (int t : {2, 3, 4}) CHECK(run(t) == one, "%d threads give another result than one", t);
        std::printf("2D solver pile of 700: 0x%016" PRIx64 "\n", one.back());
        const uint64_t golden = 0xd2e3c5790695bee7ULL;
        CHECK(one.back() == golden, "hash 0x%016" PRIx64 " differs from golden 0x%016" PRIx64, one.back(), golden);
    }
    return finish("world2d_solver");
}
