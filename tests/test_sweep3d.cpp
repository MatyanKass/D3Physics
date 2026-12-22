// Fast bodies: none is held in the air while it topples over a corner, none passes a wall.
#include "check.h"
#include "../d3physics/src/d3/world_impl.h"
#include "d3/physics/d3/world.h"

using namespace d3;
using namespace d3::phys::dim3;

int main() {
    constexpr float dt = 1.0f / 60.0f;
    Rng r(5);
    auto any = [&](float s) { const float x = r.range(-s, s), y = r.range(-s, s), z = r.range(-s, s); return Vec3{x, y, z}; };

    // A box tumbling over the ground: its centre must move with the velocity it reports.
    // The sweep knows nothing of rotation, so a stop at a contact may still cost up to three steps in
    // a row (1 box of these 200); hanging means longer than that: without the smaller copy it was 399.
    int frozen = 0;
    for (int k = 0; k < 200; ++k) {
        World w;
        w.params.groundPlane = true;
        BodyDef d;
        d.position = {0, double(r.range(1, 3)), 0};
        const Vec3 axis = any(3);
        d.rotation = normalize(Quat{axis.x, axis.y, axis.z, 1});
        d.linearVelocity = any(15);
        d.linearVelocity.y = -std::fabs(d.linearVelocity.y);
        d.angularVelocity = any(8);
        const int id = w.addBox(d, {0.9f, 0.35f, 2.1f});
        int still = 0, longest = 0;
        for (int i = 0; i < 400; ++i) {
            const DVec3 a = w.position(id);
            w.step(dt);
            const DVec3 b = w.position(id);
            const float v = length(w.linearVelocity(id)), moved = length(Vec3{float(b.x - a.x), float(b.y - a.y), float(b.z - a.z)}) / dt;
            still = v > 1 && moved < 0.1f * v ? still + 1 : 0;
            longest = std::max(longest, still);
        }
        frozen += longest > 5;
        CHECK(w.position(id).y > 0.3 && w.position(id).y < 2.2, "box %d ends at height %g", k, w.position(id).y);
    }
    CHECK(frozen == 0, "%d of 200 boxes hung in the air with a growing velocity", frozen);

    // Thin wall: boxes shot at it at up to 300 m/s, spinning, from any distance (touching too).
    int through = 0;
    for (int k = 0; k < 400; ++k) {
        World w;
        w.params.gravity = {};
        BodyDef wall;
        wall.type = BodyType::Static;
        w.addBox(wall, {20, 20, 0.05f});
        BodyDef d;
        const Vec3 at = any(3), spin = any(20);
        d.position = {double(at.x), double(at.y), -0.36 - double(k % 4 == 0 ? 0.0f : r.range(0, 6))};
        d.linearVelocity = {at.y, at.x, r.range(20, 300)};
        d.angularVelocity = spin;
        const int id = w.addBox(d, {0.3f, 0.2f, 0.3f});
        bool out = false;
        for (int i = 0; i < 60; ++i) { w.step(dt); const DVec3 p = w.position(id); out |= p.z > 0.05 && std::fabs(p.x) < 19 && std::fabs(p.y) < 19; }
        through += out;
    }
    CHECK(through == 0, "%d of 400 boxes went through the wall", through);

    // The same for chains of three thin boxes that are a crew: one part at an edge must not hold them all
    // in the air. In flight nothing but gravity works, so the energy cannot grow.
    float gain = 0;
    int longest = 0;
    for (int k = 0; k < 200; ++k) {
        World w;
        w.params.groundPlane = true;
        BodyDef d;
        d.type = BodyType::Static;
        d.position = {0, 0.5, 0};
        w.addBox(d, {1, 0.5f, 1});
        d.type = BodyType::Dynamic;
        d.linearVelocity = any(10);
        d.angularVelocity = {};
        const Vec3 at = any(1);
        int id[3];
        for (int i = 0; i < 3; ++i) {
            d.position = {double(at.x) + 0.5 * i, 2.2 + double(at.y), double(at.z)};
            id[i] = w.addBox(d, {0.24f, 0.03f, 0.05f});
            if (i) w.createBallJoint(id[i], id[i - 1], {double(at.x) + 0.5 * i - 0.25, 2.2 + double(at.y), double(at.z)});
            w.data().get(id[i])->crew = slotOf(id[0]);
        }
        float least = 1e9f, first = w.kineticEnergy() + w.potentialEnergy();
        int still = 0;
        for (int i = 0; i < 300; ++i) {
            const DVec3 a = w.position(id[1]);
            w.step(dt);
            const float e = w.kineticEnergy() + w.potentialEnergy(), v = length(w.linearVelocity(id[1]));
            still = v > 1 && length(between(a, DVec3(w.position(id[1])))) < 0.1f * v * dt ? still + 1 : 0;
            longest = std::max(longest, still);
            least = minf(least, e);
            gain = maxf(gain, (e - least) / first);
        }
    }
    std::printf("chains as crews: energy grows by %.3f at most, held in the air for %d steps at most\n", double(gain), longest);
    CHECK(gain < 0.15f && longest <= 3, "a crew hangs in the air for %d steps and gains %g of its energy", longest, gain);

    // Two balls on a rod-like weld, one flies at a wall, the other past it. Stopped alone, the first
    // one tears the joint open for a step; as a crew both stop at the same moment. What still opens then
    // is the joint itself giving way to the blow: the third run starts at the wall, nothing is swept.
    float open[3] = {0, 0, 0};
    bool entered = false;
    for (int crew = 0; crew < 3; ++crew) {
        const double from = crew == 2 ? -0.151 : -1.35;
        World w;
        w.params.gravity = {};
        BodyDef wall;
        wall.type = BodyType::Static;
        wall.position = {-2, 0, 0};
        w.addBox(wall, {1.5f, 5, 0.1f});  // its edge is at x = -0.5
        BodyDef d;
        d.linearVelocity = {0, 0, 30};
        d.position = {-1, 0, from};
        const int a = w.addSphere(d, 0.05f);
        d.position = {0, 0, from};
        const int b = w.addSphere(d, 0.05f);
        const int j = w.createWeldJoint(a, b, {-0.5, 0, from});
        if (crew) for (int id : {a, b}) w.data().get(id)->crew = slotOf(a);
        for (int i = 0; i < 60; ++i) {
            w.step(dt);
            open[crew] = maxf(open[crew], length(w.jointAnchorA(j) - w.jointAnchorB(j)));
            const Vec3 p = w.position(a);
            entered = entered || (p.x > -3.5f && p.x < -0.5f && std::fabs(p.z) < 0.1f);
        }
    }
    std::printf("joint opens by %.3f m alone, %.3f m as a crew, %.3f m without a sweep\n", double(open[0]), double(open[1]), double(open[2]));
    CHECK(!entered, "the ball was inside the wall");
    CHECK(open[0] > 2 * open[2] && open[1] < 1.1f * open[2], "a crew should open its joint no more than the blow itself does");
    return finish("sweep3d");
}
