// D3 Physics 3D: faults that a reader of the core found. Each block failed before its fix.
#include "check.h"
#include "../d3physics/src/d3/world_impl.h"
#include "d3/physics/d3/fracture.h"
#include "d3/physics/d3/world.h"

using namespace d3;
using namespace d3::phys::dim3;

int main() {
    constexpr float dt = 1.0f / 60.0f;

    // One or two moving shapes: when the wear of the tree called for a new one, the boxes of so small a tree
    // were noted, but never written into its nodes. Until the next move the body was invisible for rays.
    for (int count : {1, 2}) {
        World w;
        w.params.gravity = {};
        BodyDef d;
        d.linearVelocity = {20, 0, 0};
        int id[2] = {-1, -1};
        for (int i = 0; i < count; ++i) { d.position = {0, 0, 5.0 * i}; id[i] = w.addSphere(d, 0.2f); }
        int missed = 0, asked = 0;
        for (int i = 0; i < 1500; ++i) {
            w.step(dt);
            for (int k = 0; k < count; ++k) {
                const DVec3 p = w.worldPosition(id[k]);
                ++asked;
                missed += w.raycast({p.x + 0.19, p.y + 2, p.z}, {0, -4, 0}).body != id[k];
            }
        }
        CHECK(missed == 0, "%d of %d rays missed one of %d flying balls", missed, asked, count);
    }
    // Cutting and working out the load of a structure are the two long parts of a step in which things
    // break. They must not meet in one step, and the load must not wait for ever: a wall is hit by a
    // row of balls, one every other step.
    {
        World w;
        w.params.groundPlane = true;
        Fracture f(w);
        BodyDef d;
        d.type = BodyType::Static;
        const int wall = w.createBody(d);
        for (int row = 0; row < 10; ++row)
            for (int i = 0; i < 14; ++i) {
                ShapeDef brick;
                brick.position = {-3.9f + 0.6f * float(i), 0.15f + 0.3f * float(row), 0};
                w.attachBox(wall, brick, {0.3f, 0.15f, 0.12f});
            }
        BreakableDef bd;
        bd.material = kFractureBrick;
        CHECK(f.makeBreakable(wall, bd), "the wall is not breakable");
        d.type = BodyType::Dynamic;
        d.density = 7800;
        int together = 0, waited = 0, longest = 0, busy = 0, solved = 0;
        for (int i = 0; i < 240; ++i) {
            if (i < 60 && i % 2 == 0) {
                d.position = {-3.0 + 0.2 * (i / 2), 1.0 + 0.3 * (i / 2 % 5), 1.5};
                d.linearVelocity = {0, 0, -25};
                w.addSphere(d, 0.12f);
            }
            w.step(dt);
            f.step(dt);
            const FractureStats& s = f.stats();
            busy += s.cells > 16;
            solved += s.bondVisits > 0;
            const bool put = s.cells > 16 && s.bondVisits == 0;
            waited = put ? waited + 1 : 0;
            longest = std::max(longest, waited);
            together += s.cells > 16 && s.bondVisits > 0;
        }
        std::printf("balls at a wall: %d steps with much cutting, %d with loads, %d with both, loads wait %d steps at most\n", busy, solved, together, longest);
        CHECK(busy > 5 && solved > 5, "the scene does too little: %d, %d", busy, solved);
        CHECK(together * 8 <= busy && longest <= 8, "%d of %d steps do both, longest wait %d", together, busy, longest);
    }
    // Locks along one or two axes: the solver must count with a body that does not give way there.
    for (uint8_t lock : {2, 3, 6, 7}) {
        World w;
        BodyDef d;
        d.lockLinear = lock; d.lockAngular = 7; d.density = 800; d.friction = 0;
        const int shelf = w.addBox(d, {0.5f, 0.1f, 0.5f});  // 80 kg
        d = {};
        d.position = {0, 0.6, 0};
        const int load = w.addBox(d, {0.5f, 0.5f, 0.5f});
        w.setMass(load, 1e5f);
        // a rail car of 1 kg that carries a ton on a ball joint
        d = {};
        d.position = {10, 0, 0}; d.lockLinear = lock; d.lockAngular = 7;
        const int car = w.addBox(d, {0.1f, 0.1f, 0.1f});
        w.setMass(car, 1);
        d = {};
        d.position = {10.3, -1, 0};
        const int ton = w.addBox(d, {0.2f, 0.2f, 0.2f});
        w.setMass(ton, 1000);
        const int j = w.createBallJoint(ton, car, {10, 0, 0});
        float open = 0, low = 1, moved = 0;
        for (int i = 0; i < 120; ++i) {
            w.step(dt);
            open = maxf(open, length(w.jointAnchorA(j) - w.jointAnchorB(j)));
            low = minf(low, w.position(load).y);
            moved = maxf(moved, std::fabs(w.position(shelf).y) + std::fabs(w.position(car).y));
        }
        CHECK(low > 0.595f && moved == 0, "lock %d: the load sinks to %g of 0.6 m, the shelf moves by %g", lock, low, moved);
        CHECK(open < 0.002f, "lock %d: the joint of the rail car opens by %g m", lock, open);
    }
    // A smooth ball hits a smooth one that is locked along x, off centre. By hand: the impulse along the
    // normal is  -vn / (n . (1/ma + Mb^-1) n)  with Mb^-1 = 1/mb for y and z only.
    {
        World w;
        w.params.gravity = {};
        BodyDef d;
        d.friction = 0;
        d.position = {0, 0, 0};
        d.linearVelocity = {4, 1, 0};
        const int a = w.addSphere(d, 0.5f);
        d.linearVelocity = {};
        d.lockLinear = 1;
        d.position = {1.2, 1.0, 0};
        const int b = w.addSphere(d, 0.5f);
        w.setMass(a, 3); w.setMass(b, 1);
        for (int i = 0; i < 60 && w.touchBegins().empty(); ++i) w.step(dt);
        for (int i = 0; i < 3; ++i) w.step(dt);
        const Vec3 va = w.linearVelocity(a), vb = w.linearVelocity(b), P = (Vec3{4, 1, 0} - va) * 3.0f;
        CHECK(length(vb) > 0.5f, "they never met");
        const Vec3 n = normalize(P);
        const float want = dot(n, Vec3{4, 1, 0}) / (1.0f / 3 + n.y * n.y + n.z * n.z);
        CHECK(std::fabs(length(P) - want) < 0.03f * want && std::fabs(vb.y - P.y) < 1e-3f && vb.x == 0, "impulse %g, by hand %g; the locked ball takes %g of %g along y", length(P), want, vb.y, P.y);
    }
    return finish("review3d");
}
