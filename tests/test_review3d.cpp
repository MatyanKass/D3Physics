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
    return finish("review3d");
}
