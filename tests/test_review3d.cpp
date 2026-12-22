// D3 Physics 3D: faults that a reader of the core found. Each block failed before its fix.
#include "check.h"
#include "../d3physics/src/d3/world_impl.h"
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
    return finish("review3d");
}
