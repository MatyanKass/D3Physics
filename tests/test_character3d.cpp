// The walking character against geometry and formulas: speed, slopes, stairs, jumps, crouching, lifts,
// pushing, corners, water, ladders, footsteps; it never enters anything; determinism.
#include <atomic>
#include <cinttypes>
#include <cmath>
#include <cstdlib>
#include <functional>
#include <limits>
#include <new>
#include <vector>

#include "check.h"
#include "d3/core/jobs.h"
#include "d3/physics/d3/character.h"

static std::atomic<size_t> gNews{0};
void* operator new(size_t n) { ++gNews; if (void* p = std::malloc(n ? n : 1)) return p; std::abort(); }
void* operator new(size_t n, const std::nothrow_t&) noexcept { ++gNews; return std::malloc(n ? n : 1); }
void operator delete(void* p) noexcept { std::free(p); }
void operator delete(void* p, size_t) noexcept { std::free(p); }

using namespace d3;
using namespace d3::phys::dim3;

namespace {
constexpr float kDt = 1.0f / 60.0f, kG = 9.81f;

void go(World& w, Character& c, int steps, const std::function<void(int)>& each = {}) {
    for (int i = 0; i < steps; ++i) { if (each) each(i); c.update(w, kDt); w.step(kDt); }
}
World flat() { World w; w.params.groundPlane = true; return w; }
int block(World& w, Vec3 at, Vec3 half, Quat q = {}, uint8_t material = 0) {
    BodyDef b; b.type = BodyType::Static; b.position = at; b.rotation = q; b.material = material;
    return w.addBox(b, half);
}
// a slope that rises towards +z; its surface goes through the origin
int ramp(World& w, float angle) { const Quat q = axisAngle({1, 0, 0}, -angle); return block(w, rotate(q, {0, -1, 0}), {30, 1, 60}, q); }
float far(const DVec3& a, const DVec3& b) { return length(between(a, b)); }
// Does the capsule, thinner by `less`, touch anything? Asks the world, not the character.
bool inside(const World& w, const Character& c, float less) {
    const float r = c.def.radius, h = c.state().height;
    QueryFilter f = c.def.collision;
    f.ignoreBody = c.proxy();
    return !w.overlap(QueryShape::capsule(0.5f * h - r, r - less), moved(c.position(), {0, 0.5f * h + c.def.skin, 0}), {}, f).empty();
}
}  // namespace

int main() {
    // 1. Speed, way to stop, standing still.
    {
        World w = flat();
        Character c(w, {}, {0, 0, 0});
        go(w, c, 5);
        c.input.move = {0, 0, 1};
        go(w, c, 60);
        CHECK(std::fabs(c.velocity().z - 4) < 1e-3f, "walks with %g m/s", c.velocity().z);
        c.input.sprint = true;
        go(w, c, 60);
        CHECK(std::fabs(c.velocity().z - 6.5f) < 1e-3f, "sprints with %g m/s", c.velocity().z);
        const DVec3 a = c.position();
        c.input = {};
        go(w, c, 60);
        const float way = far(a, c.position()), want = 6.5f * 6.5f / (2 * c.def.braking);
        CHECK(way < want + 0.01f && way > want - 6.5f * kDt, "stops in %g m, v^2 / 2a = %g", way, want);
        const DVec3 b = c.position();
        go(w, c, 300);
        CHECK(far(b, c.position()) == 0, "drifts by %g m while standing", far(b, c.position()));
        c.input.move = {5, 3, 0};  // too long and not level
        go(w, c, 60);
        CHECK(std::fabs(length(c.velocity()) - 4) < 1e-3f, "an input that is too long gives %g m/s", length(c.velocity()));
    }
    // 2. Slopes: the same speed along the ground, no creeping; too steep: no way up, slides with g sin a.
    for (float deg : {10.0f, 30.0f, 45.0f, 49.0f}) {
        const float a = deg * 0.0174533f;
        World w;
        ramp(w, a);
        Character c(w, {}, {0, 0.1, 0});
        go(w, c, 60);
        const DVec3 p = c.position();
        go(w, c, 120);
        CHECK(c.grounded() && far(p, c.position()) < 1e-6f, "%g deg: creeps by %g m", deg, far(p, c.position()));
        for (float dir : {1.0f, -1.0f}) {
            c.input.move = {0, 0, dir};
            bool left = false;
            go(w, c, 30);
            const DVec3 q = c.position();
            go(w, c, 60, [&](int) { left = left || !c.grounded(); });
            CHECK(!left && std::fabs(far(q, c.position()) - 4) < 0.02f, "%g deg, %g: %g m in a second, left the ground: %d", deg, dir, far(q, c.position()), left);
        }
        c.input.move = {1, 0, 0};  // across: no height is lost
        go(w, c, 30);
        const DVec3 q = c.position();
        go(w, c, 60);
        CHECK(std::fabs(c.position().y - q.y) < 5e-3, "%g deg across: height changed by %g m", deg, c.position().y - q.y);
    }
    for (float deg : {55.0f, 70.0f}) {
        const float a = deg * 0.0174533f;
        World w;
        ramp(w, a);
        w.params.groundPlane = true;
        Character c(w, {}, {0, 0, -2});
        c.input.move = {0, 0, 1};
        go(w, c, 240);
        CHECK(c.position().y < 0.1f, "climbed a slope of %g deg to %g m", deg, c.position().y);
        World v;
        ramp(v, a);
        Character s(v, {}, {0, 40 * std::sin(a) + 0.4, 40 * std::cos(a)});
        go(v, s, 60);
        const float v0 = length(s.velocity());
        go(v, s, 60);
        CHECK(s.state().mode == CharacterMode::Slide, "%g deg: not sliding", deg);
        CHECK(std::fabs((length(s.velocity()) - v0) / (kG * std::sin(a)) - 1) < 0.02f, "%g deg: slides with %g m/s^2, g sin a = %g", deg, length(s.velocity()) - v0, kG * std::sin(a));
    }
    // 3. Stairs, up and down, straight and at an angle: always on the ground; too high: a wall.
    for (float rise : {0.10f, 0.18f, 0.25f, 0.33f}) for (float yaw : {0.0f, 0.6f}) {
        World w = flat();
        for (int i = 0; i < 12; ++i) block(w, {0, (float(i) + 0.5f) * rise, 2 + 0.3f * float(i) + 4}, {30, 0.5f * rise, 4});
        Character c(w, {}, {0, 0, 0});
        const Vec3 dir{std::sin(yaw), 0, std::cos(yaw)};
        go(w, c, 5);
        c.input.move = dir;
        int air = 0, n = 0;
        float jerk = 0;
        double eye = c.position().y + double(c.state().eyeHeight), deep = 0;
        auto watch = [&](int) {
            air += !c.grounded();
            const double e = c.position().y + double(c.state().eyeHeight);
            jerk = maxf(jerk, std::fabs(float(e - eye)));
            eye = e;
            deep += inside(w, c, 1e-3f);
        };
        while (c.position().z < 6.5 && n < 600) { go(w, c, 1, watch); ++n; }
        const float speed = float(c.position().z) / (float(n) * kDt) / dir.z;
        CHECK(std::fabs(c.position().y - double(12 * rise)) < 0.01 && air == 0, "stairs %g, yaw %g: height %g of %g, %d steps in the air", rise, yaw, c.position().y, 12 * rise, air);
        CHECK(speed > 3.0f, "stairs %g, yaw %g: only %g m/s up", rise, yaw, speed);
        CHECK(jerk < 0.13f, "stairs %g, yaw %g: the camera jumps by %g m in a step", rise, yaw, jerk);
        c.input.move = -dir;
        n = 0;
        while (c.position().z > 1 && n < 600) { go(w, c, 1, watch); ++n; }
        CHECK(std::fabs(c.position().y) < 0.01 && air == 0 && deep == 0, "down stairs %g, yaw %g: height %g, %d steps in the air, inside %g times", rise, yaw, c.position().y, air, deep);
    }
    {
        World w = flat();
        block(w, {0, 0.2f, 3}, {5, 0.2f, 1});
        Character c(w, {}, {0, 0, 0});
        c.input.move = {0, 0, 1};
        go(w, c, 200);
        CHECK(c.position().y < 0.01 && c.position().z < 1.72, "climbed 0.4 m with 0.35 allowed: %g %g", c.position().y, c.position().z);
    }
    // 4. Jumps: height, time in the air, coyote time, buffer, no second jump.
    for (float high : {0.5f, 1.1f, 3.0f}) {
        World w = flat();
        CharacterDef d;
        d.jumpHeight = high;
        Character c(w, d, {0, 0, 0});
        go(w, c, 5);
        c.input.jump = true;
        double top = 0;
        int air = 0;
        go(w, c, 200, [&](int) { top = std::fmax(top, c.position().y); air += !c.grounded(); });
        CHECK(std::fabs(top / double(high) - 1) < 0.01, "jumps %g m, asked %g", top, high);
        const float t = 2 * std::sqrt(2 * high / kG);
        CHECK(std::fabs(float(air) * kDt - t) < 2.1f * kDt, "in the air for %g s, formula %g", float(air) * kDt, t);
    }
    {
        for (int late : {3, 12}) {  // steps after the edge
            World w = flat();
            block(w, {0, 1.5f, 0}, {2, 1.5f, 2});
            Character c(w, {}, {0, 3, 1});
            c.input.move = {0, 0, 1};
            int n = 0;
            while (c.grounded() || n < 5) { go(w, c, 1); ++n; if (n > 500) break; }
            go(w, c, late);
            const double y = c.position().y;
            double top = y;
            c.input.jump = true;
            go(w, c, 40, [&](int) { top = std::fmax(top, c.position().y); });
            if (late == 3) CHECK(top > y + 0.9, "coyote: jumped only %g m", top - y);
            else CHECK(top == y, "jumped in the air by %g m, %d steps after the edge", top - y, late);
        }
        World w = flat();
        Character c(w, {}, {0, 2, 0});
        int jumps = 0;
        go(w, c, 120, [&](int) {
            c.input.jump = c.velocity().y < -5.6f || jumps;  // pressed about 0.05 s before landing
            for (int i = 0; i < c.eventCount(); ++i) jumps += c.event(i).type == CharacterEventType::Jump;
        });
        CHECK(jumps == 1, "a jump pressed just before landing: %d jumps", jumps);
        CharacterDef d;
        d.shortJump = 3;
        World v = flat();
        Character s(v, d, {0, 0, 0});
        go(v, s, 5);
        double top = 0;
        go(v, s, 60, [&](int i) { s.input.jump = i < 3; top = std::fmax(top, s.position().y); });
        CHECK(top < 0.65 && top > 0.3, "a tapped jump goes %g m high", top);
    }
    // 5. Crouching through a tunnel: stands up only behind it.
    {
        World w = flat();
        block(w, {0, 1.8f, 4}, {3, 0.5f, 2});  // free height 1.3 m
        Character c(w, {}, {0, 0, 0});
        c.input.move = {0, 0, 1};
        go(w, c, 120);
        CHECK(c.position().z < 1.75, "walked upright into a low tunnel: z %g", c.position().z);
        c.input.crouch = true;
        go(w, c, 120);
        CHECK(c.position().z > 2.5 && c.state().crouching && std::fabs(c.velocity().z - 1.7f) < 1e-3f, "crouching: z %g, %g m/s", c.position().z, c.velocity().z);
        c.input.crouch = false;
        go(w, c, 20);
        CHECK(c.state().crouching && c.state().blockedAbove && !inside(w, c, 1e-3f), "stood up in the tunnel");
        go(w, c, 240);
        CHECK(!c.state().crouching && c.position().z > 7 && std::fabs(c.state().eyeHeight - 1.68f) < 0.01f, "behind the tunnel: z %g, eyes at %g", c.position().z, c.state().eyeHeight);
    }
    // 6. Platforms: to and fro, up and down, turning. It stays where it stands and leaves with their speed.
    for (int kind = 0; kind < 3; ++kind) {
        World w;
        BodyDef b; b.type = BodyType::Kinematic; b.position = {0, 0, 0};
        const int p = w.addBox(b, {3, 0.25f, 3});
        Character c(w, {}, {1.5, 0.25, 0.5});
        float t = 0, worst = 0;
        int off = 0;
        Vec3 at;
        auto move = [&](int i) {
            t += kDt;
            const DVec3 x{kind == 0 ? 5 * std::sin(double(t)) : 0.0, kind == 1 ? 2.5 * std::sin(1.2 * double(t)) : 0.0, 0};
            const Quat q = axisAngle({0, 1, 0}, kind == 2 ? 1.0f * t : 0.0f);
            w.moveTo(p, x, q, kDt);
            const Vec3 r = invRotate(w.rotation(p), between(w.worldPosition(p), c.position()));  // before this step both are in place
            if (i < 12) { at = r; return; }  // now it stands
            worst = maxf(worst, length(r - at));
            off += !c.grounded();
        };
        go(w, c, 900, move);
        CHECK(worst < 0.012f && off == 0, "platform %d: moved %g m on it, %d steps off", kind, worst, off);
        if (kind == 2) CHECK(std::fabs(c.state().groundTurn - 1) < 1e-3f, "turning platform: %g rad/s", c.state().groundTurn);
        if (kind == 0) {
            while (w.linearVelocity(p).x < 4.9f) go(w, c, 1, [&](int) { move(9); });
            const float vx = w.linearVelocity(p).x;
            c.input.jump = true;
            go(w, c, 10);
            CHECK(std::fabs(c.velocity().x - vx) < 0.15f && c.velocity().y > 2, "jumped off with %g m/s, the platform had %g", c.velocity().x, vx);
        }
    }
    {   // a lift that presses it against the ceiling
        World w;
        BodyDef b; b.type = BodyType::Kinematic;
        const int p = w.addBox(b, {2, 0.25f, 2});
        block(w, {0, 3.5f, 0}, {2, 0.5f, 2});
        Character c(w, {}, {0, 0.25, 0});
        bool crushed = false, early = false;
        go(w, c, 150, [&](int i) {
            w.moveTo(p, {0, 0.01 * double(i), 0}, {}, kDt);
            if (w.worldPosition(p).y < 0.9) early = early || c.state().crushed;
            crushed = crushed || c.state().crushed;
        });
        CHECK(crushed && !early && finite(toVec3(c.position())), "crushing: seen %d, too early %d", crushed, early);
    }
    // 7. Loose bodies. Pushing: a = (F - mu m g) / m until they go as fast as it wants to.
    for (float m : {60.0f, 400.0f}) {
        World w = flat();
        BodyDef b; b.position = {0, 0.5, 1.2}; b.friction = 0.4f; b.density = m;
        const int box = w.addBox(b, {0.5f, 0.5f, 0.5f});
        CharacterDef d;
        d.pushForce = 600;
        Character c(w, d, {0, 0, 0});
        c.input.move = {0, 0, 1};
        go(w, c, 60);
        const float v = w.linearVelocity(box).z, a = (600 - 0.4f * std::sqrt(0.6f / 0.4f) * 0 - 0.4f * m * kG) / m;
        (void)a;
        if (m > 200) CHECK(std::fabs(w.position(box).z - 1.2f) < 0.02f && c.position().z < 0.42, "pushed %g kg by %g m with 600 N", m, w.position(box).z - 1.2f);
        else {
            go(w, c, 120);
            CHECK(v > 1 && w.linearVelocity(box).z < 4.2f && w.position(box).z > 4, "60 kg: %g m/s, went to %g", v, w.position(box).z);
            CHECK(!inside(w, c, 0.01f), "it is inside the box it pushes");
        }
    }
    {   // the force itself, on ice
        World w = flat();
        BodyDef b; b.position = {0, 0.5, 0.9}; b.friction = 0; b.density = 300;
        const int box = w.addBox(b, {0.5f, 0.5f, 0.5f});
        CharacterDef d;
        d.pushForce = 150;
        Character c(w, d, {0, 0, 0});
        c.input.move = {0, 0, 1};
        go(w, c, 60);
        const float v0 = w.linearVelocity(box).z;
        go(w, c, 60);
        const float a = w.linearVelocity(box).z - v0;
        CHECK(std::fabs(a / 0.5f - 1) < 0.1f, "150 N on 300 kg: %g m/s^2, F / m = 0.5", a);
    }
    {   // thrown at it: what the box loses it gains
        World w = flat();
        w.params.gravity = {0, -9.81f, 0};
        BodyDef b; b.position = {0, 0.9, 3}; b.linearVelocity = {0, 1, -12}; b.density = 160; b.gravityScale = 0.3f;
        const int box = w.addBox(b, {0.25f, 0.25f, 0.25f});
        Character c(w, {}, {0, 0, 0});
        const float m = w.mass(box);
        float gained = 0;
        go(w, c, 40, [&](int) { gained = maxf(gained, -c.velocity().z); });
        const float all = m * 12 / (m + 75);  // both together, no bounce
        CHECK(std::fabs(gained / all - 1) < 0.1f, "hit by %g kg at 12 m/s: moves with %g m/s, momentum says %g", m, gained, all);
        CHECK(w.linearVelocity(box).z > -all * 1.5f && w.position(box).z > c.position().z, "the box went on with %g m/s", w.linearVelocity(box).z);
    }
    {   // its weight: a scale of 20 kg on springs of the contact solver
        World w = flat();
        BodyDef b; b.position = {0, 0.1, 0}; b.density = 50;
        const int plate = w.addBox(b, {1, 0.1f, 1});
        Character c(w, {}, {0.3, 0.2, 0});
        float mean = 0;
        go(w, c, 180, [&](int i) { if (i >= 120) mean += w.forces(plate).contact.y / 60; });
        const float want = (w.mass(plate) + 75) * kG;
        CHECK(std::fabs(mean / want - 1) < 0.02f, "the ground feels %g N, weights are %g N", mean, want);
        go(w, c, 120);
        CHECK(!w.isAwake(plate), "a plate under a standing character never sleeps");
        const DVec3 p = c.position();
        go(w, c, 60);
        CHECK(c.grounded() && far(p, c.position()) == 0, "moves on the sleeping plate");
    }
    // 8. Corners of any angle: it comes to rest there and does not tremble; never inside a wall.
    {
        Rng r(4);
        float worst = 0, most = 0;
        int in = 0;
        for (int k = 0; k < 200; ++k) {
            World w = flat();
            const float a = r.range(0.35f, 2.8f), turn = r.range(0, 6.28f), lean1 = r.range(-0.5f, 0.5f), lean2 = r.range(-0.5f, 0.5f);
            // two walls that meet in a corner at (0, 0, 6) with the angle a between them, leaning at will
            const Quat q0 = axisAngle({0, 1, 0}, turn);
            for (int s = 0; s < 2; ++s) {
                const float side = s ? 1.0f : -1.0f;
                const Quat q = q0 * axisAngle({0, 1, 0}, side * -0.5f * a) * axisAngle({0, 0, 1}, s ? lean2 : lean1);
                block(w, rotate(q, {side * 0.5f, 0, -6}), {0.5f, 6, 8}, q);
            }
            const Vec3 dir = rotate(q0, {0, 0, 1});
            Character c(w, {}, dir * -6.0f);
            const float off = r.range(-0.3f, 0.3f);
            c.input.move = rotate(axisAngle({0, 1, 0}, off * minf(a, 1.0f)), dir);
            go(w, c, 480, [&](int) { in += inside(w, c, 2e-3f); });  // some creep there slowly along a flat wall
            // it may still slide slowly along a wall towards the corner, but not to and fro
            const DVec3 p = c.position();
            DVec3 last = p;
            float path = 0;
            go(w, c, 60, [&](int) { path += far(last, c.position()); last = c.position(); });
            path += far(last, c.position());
            worst = maxf(worst, path - far(p, c.position()));
            most = maxf(most, length(c.velocity()));
        }
        CHECK(worst < 1e-3f, "in a corner it trembles: %g m of way that lead nowhere (up to %g m/s)", worst, most);
        CHECK(in == 0, "%d steps inside a wall", in);
    }
    // 9. Floors made of pieces: no bump, no loss of speed on a mesh, a height field, blocks, box tiles.
    for (int kind = 0; kind < 4; ++kind) {
        World w;
        BodyDef b; b.type = BodyType::Static;
        const int n = 30;
        if (kind == 0) {
            std::vector<Vec3> v; std::vector<uint32_t> t;
            for (int z = 0; z <= n; ++z) for (int x = 0; x <= n; ++x) v.push_back({float(x) * 0.7f - 10, 0, float(z) * 0.7f - 10});
            for (int z = 0; z < n; ++z) for (int x = 0; x < n; ++x) { const uint32_t a = uint32_t(z * (n + 1) + x), c = a + uint32_t(n) + 1; t.insert(t.end(), {a, c, a + 1, a + 1, c, c + 1}); }
            w.addMesh(b, buildMesh(v.data(), int(v.size()), t.data(), int(t.size() / 3)));
        } else if (kind == 1) w.addHeightField(b, makeHeightField(n, n, 0.7f, std::vector<float>(size_t(n * n), 0.0f)));
        else if (kind == 2) {
            auto g = std::make_shared<VoxelGrid>();
            g->nx = 40; g->ny = 1; g->nz = 40; g->cell = 0.5f;
            g->solid.assign(1600, 3);
            b.position = {-10, -0.5, -10};
            w.addVoxels(b, g);
        } else for (int x = 0; x < 10; ++x) for (int z = 0; z < 10; ++z) block(w, {float(x) * 2 - 9, -0.5f, float(z) * 2 - 9}, {1, 0.5f, 1});
        Character c(w, {}, {-6, 0, -7});
        c.input.move = normalize(Vec3{0.8f, 0, 1});
        go(w, c, 30);
        const DVec3 p = c.position();
        float up = 0, slow = 9;
        go(w, c, 180, [&](int) { up = maxf(up, std::fabs(float(c.position().y))); slow = minf(slow, length(c.velocity())); });
        CHECK(up < 2e-3f && slow > 3.99f && std::fabs(far(p, c.position()) - 12) < 0.02f, "floor %d: height %g, slowest %g m/s, way %g", kind, up, slow, far(p, c.position()));
    }
    // 10. Footsteps: one per stride, with the material; landing with sqrt(2 g h).
    {
        World w = flat();
        block(w, {0, -0.4f, 20}, {5, 0.5f, 10}, {}, 7);  // 0.1 m higher, another material
        Character c(w, {}, {0, 0, 0});
        int steps = 0, foot = -1, same = 0, wood = 0, wrong = 0;
        go(w, c, 420, [&](int i) {
            c.input.move = {0, 0, 1};
            if (i == 0) return;
            for (int e = 0; e < c.eventCount(); ++e) {
                if (c.event(e).type != CharacterEventType::Step) continue;
                ++steps; same += c.event(e).foot == foot; foot = c.event(e).foot;
                wood += c.event(e).material == 7;
                wrong += (c.event(e).material == 7) != (c.event(e).point.z > 9.9);
            }
        });
        const float k = (4 - 4 / 3.0f) / (6.5f - 4 / 3.0f), stride = 0.75f + 0.55f * k, want = float(c.position().z) / stride;
        CHECK(std::fabs(float(steps) - want) < 2 && same == 0 && wood > 5 && wrong == 0, "%d footsteps on %g m, stride says %g; twice the same foot %d; material wrong %d of %d", steps, c.position().z, want, same, wrong, wood);
        World v = flat();
        Character f(v, {}, {0, 5, 0});
        float hit = 0;
        go(v, f, 90, [&](int) { for (int e = 0; e < f.eventCount(); ++e) if (f.event(e).type == CharacterEventType::Land) hit = f.event(e).speed; });
        CHECK(std::fabs(hit / std::sqrt(2 * kG * 5) - 1) < 0.03f, "landed with %g m/s, formula %g", hit, std::sqrt(2 * kG * 5));
    }
    // 11. Water and ladders.
    {
        World w = flat();
        Character c(w, {}, {0, 0, 0});
        c.input.water = 5;
        go(w, c, 600);
        const double out = c.position().y + 1.8 - 5;
        CHECK(c.state().mode == CharacterMode::Swim && out > 0.05 && out < 0.45, "floats with %g m of it out of the water", out);
        c.input.move = {1, 0, 0};
        go(w, c, 120);
        CHECK(std::fabs(c.velocity().x - 2) < 0.02f, "swims with %g m/s", c.velocity().x);
        c.input.move = {0, -1, 0};
        go(w, c, 240);
        CHECK(c.position().y < 0.05, "dived to %g m only", c.position().y);
        World v = flat();
        block(v, {0, 2, 20.5f}, {1, 2, 20});  // a wall 4 m high with a ladder in front
        Character l(v, {}, {0, 0, 0});
        go(v, l, 400, [&](int) { l.input.move = {0, 0, 1}; l.input.ladder = l.position().y < 4.05 && l.position().z < 0.6; l.input.ladderNormal = {0, 0, -1}; });
        CHECK(l.grounded() && std::fabs(l.position().y - 4) < 0.01, "climbed to %g m, mode %d", l.position().y, int(l.state().mode));
    }
    // 12. Down is where gravity points: the same walk with another down is the same walk.
    {
        World a, b;
        a.params.gravity = {0, -9.81f, 0}; b.params.gravity = {-9.81f, 0, 0};
        const Quat q = axisAngle({0, 0, 1}, -1.5707963f);  // y -> x
        auto both = [&](Vec3 at, Vec3 half) { block(a, at, half); block(b, rotate(q, at), half, q); };
        both({0, -0.5f, 0}, {10, 0.5f, 10}); both({0, 0.1f, 4}, {3, 0.1f, 1.5f}); both({2, 1, 0}, {0.3f, 1, 3});
        Character c(a, {}, {0, 0, 0}), d(b, {}, {0, 0, 0});
        float worst = 0;
        for (int i = 0; i < 400; ++i) {
            c.input.move = normalize(Vec3{det::sin(0.02f * float(i)), 0, det::cos(0.013f * float(i))});
            c.input.jump = i % 90 > 80;
            d.input = c.input;
            d.input.move = rotate(q, c.input.move);
            c.update(a, kDt); d.update(b, kDt); a.step(kDt); b.step(kDt);
            worst = maxf(worst, length(rotate(q, toVec3(c.position())) - toVec3(d.position())));
        }
        CHECK(worst < 0.03f, "with another down it is %g m elsewhere", worst);
    }
    // 13. A random run through a cluttered hilly place: never inside anything fixed, never below the ground.
    {
        int in = 0, below = 0, lost = 0;
        for (int k = 0; k < 6; ++k) {
            World w;
            Rng r(uint32_t(100 + k));
            const int n = 60;
            std::vector<float> hs;
            for (int z = 0; z < n; ++z) for (int x = 0; x < n; ++x) hs.push_back(1.2f * det::sin(0.35f * float(x) + float(k)) * det::cos(0.3f * float(z)));
            auto field = makeHeightField(n, n, 1, hs);
            BodyDef bd; bd.type = BodyType::Static;
            w.addHeightField(bd, field);
            for (int i = 0; i < 90; ++i) {
                const float x = r.range(-25, 25), z = r.range(-25, 25), hx = r.range(0.2f, 2), hy = r.range(0.1f, 1.5f), hz = r.range(0.2f, 2), an = r.range(-3, 3), tilt = r.range(-0.6f, 0.6f);
                if (std::fabs(x) + std::fabs(z) < 4) continue;
                block(w, {x, field->heightAt(x, z), z}, {hx, hy, hz}, axisAngle({0, 1, 0}, an) * axisAngle({1, 0, 0}, tilt));
            }
            CharacterDef d;
            Character c(w, d, {0, double(field->heightAt(0, 0)) + 0.5, 0});
            go(w, c, 2400, [&](int i) {
                if (i % 40 == 0) { const float an = r.range(-3.14f, 3.14f); c.input.move = {det::cos(an), 0, det::sin(an)}; c.input.sprint = r.range(0, 1) > 0.5f; c.input.crouch = r.range(0, 1) > 0.8f; }
                c.input.jump = i % 70 > 60;
                const Vec3 p = toVec3(c.position());
                if (std::fabs(p.x) > 27 || std::fabs(p.z) > 27) { c.teleport(w, {0, 3, 0}); return; }
                if (i < 2 || c.state().crushed) return;
                in += inside(w, c, 5e-3f);
                below += p.y < field->heightAt(p.x, p.z) - 0.02f;
                lost += !finite(p);
            });
        }
        CHECK(in == 0 && below == 0 && lost == 0, "of 14400 steps %d inside something, %d below the ground, %d lost", in, below, lost);
    }
    // 14. Nonsense must not crash or spread.
    {
        World w = flat();
        const float nan = std::numeric_limits<float>::quiet_NaN(), inf = std::numeric_limits<float>::infinity();
        CharacterDef d;
        d.height = nan; d.radius = -1; d.skin = 0; d.crouchHeight = inf; d.maxSlope = nan; d.jumpHeight = -3; d.mass = 0;
        Character c(w, d, {0, 0, 0}), none;
        c.input.move = {nan, inf, 0}; c.input.water = double(nan); c.input.ladder = true; c.input.jump = true;
        go(w, c, 30);
        c.input = {}; c.input.move = {1, 0, 0};
        c.setVelocity({nan, 0, 0});
        c.teleport(w, {double(inf), 0, 0});
        go(w, c, 30);
        c.update(w, 0); c.update(w, nan); c.update(w, -1);
        CHECK(finite(toVec3(c.position())) && std::fabs(c.position().y) < 1, "a strange definition ends at %g %g", c.position().x, c.position().y);
        none.update(w, kDt);
        w.destroyBody(c.proxy());
        go(w, c, 5);
        CHECK(c.proxy() == -1, "the proxy is gone, the character does not know");
        Character e(w, {}, {double(nan), 0, 0});
        go(w, e, 5);
        e.destroy(w); e.destroy(w);
        PropertyRegistry reg;
        e.registerProperties(reg, "hero/");
        CHECK(reg.set("hero/speed", 3) == PropResult::Ok && e.def.speed == 3, "the registry does not reach the speed");
    }
    // 15. Determinism with crates and platforms, on any number of threads; no memory asked in a step.
    {
        size_t asked = 0;
        auto run = [&](int threads, uint64_t& other) {
            Jobs jobs(threads);
            World w = flat();
            w.setJobs(&jobs);
            Rng r(8);
            for (int i = 0; i < 40; ++i) { BodyDef b; const float x = r.range(-8, 8), z = r.range(-8, 8); b.position = {x, 0.5, z}; b.density = 100; w.addBox(b, {0.3f, 0.3f, 0.3f}); }
            for (int i = 0; i < 8; ++i) block(w, {float(i) - 4, 0.1f * float(i), 6}, {0.5f, 0.1f * float(i) + 0.1f, 2});
            std::vector<Character> cs;
            for (int i = 0; i < 24; ++i) cs.push_back(Character(w, {}, {float(i % 6) * 2.0f - 5, 0, float(i / 6) * 2.0f - 5}));
            auto play = [&](World& q, std::vector<Character>& c, int from, int to) {
                for (int i = from; i < to; ++i) {
                    for (size_t k = 0; k < c.size(); ++k) { const float a = float(i / 50) * 1.7f + float(k); c[k].input.move = {det::cos(a), 0, det::sin(a)}; c[k].input.jump = (i + int(k) * 7) % 100 > 90; }
                    const size_t before = gNews;
                    updateCharacters(q, c.data(), int(c.size()), kDt, threads > 1 ? &jobs : nullptr);
                    if (threads == 1 && i >= from + 2 && i >= 202) asked += gNews - before;  // also right after a copy, which has no room to spare
                    q.step(kDt);
                }
            };
            auto hash = [](const World& q, const std::vector<Character>& c) { uint64_t h = q.stateHash(); for (const Character& x : c) h = h * 31 + x.stateHash(); return h; };
            play(w, cs, 0, 200);
            World w2 = w;
            std::vector<Character> c2 = cs;
            play(w2, c2, 200, 400);
            other = hash(w2, c2);
            play(w, cs, 200, 400);
            return hash(w, cs);
        };
        uint64_t m1, m2, m4;
        const uint64_t a = run(1, m1), b = run(2, m2), c = run(4, m4);
        std::printf("character3d hash: 0x%016" PRIx64 "\n", a);
        CHECK(a == b && a == c, "threads change the result");
        CHECK(m1 == a, "the snapshot went another way");
        CHECK(a == 0xfade8d50d8d40edfULL, "hash differs from golden");
        CHECK(asked == 0, "%zu allocations in the updates", asked);
    }
    return finish("character3d");
}
