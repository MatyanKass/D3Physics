// Rigid bodies in the cell world: terrain from cells, Archimedes.
#include <cmath>

#include "check.h"
#include "d3/physics/cells/cell_bodies.h"

using namespace d3;
using namespace d3::phys;
using namespace d3::phys::cells;

static const float kDt = 1 / 60.0f;

int main() {
    // 1. A crate dropped onto a ledge made of wall cells rests on it; when the ledge is
    //    removed, the crate falls to the floor.
    {
        CellWorld cw(80, 60); cw.addStandardMaterials(); cw.params.cellSize = 0.05f;
        int wall = cw.findMaterial("wall"), air = cw.findMaterial("air");
        cw.fill(0, 0, 79, 1, wall);       // floor, top at y = 0.1 m
        cw.fill(20, 20, 60, 21, wall);    // ledge, top at y = 1.1 m
        d2::World w;
        CellBodies link(w, cw);
        d2::BodyDef bd; bd.position = {2.0f, 2.0f};
        int crate = w.createBody(bd);
        w.addBox(crate, 0.2f, 0.2f);
        for (int i = 0; i < 180; ++i) { link.update(); w.step(kDt); }
        CHECK(std::fabs(w.position(crate).y - 1.3f) < 0.02f, "crate on the ledge at y = %g, expected 1.3", w.position(crate).y);
        CHECK(link.terrainBoxes() == 2 && link.rebuilds() == 1, "terrain: %d boxes, %d rebuilds (expected 2 and 1)", link.terrainBoxes(), link.rebuilds());
        cw.fill(20, 20, 60, 21, air);     // the ledge is gone
        for (int i = 0; i < 180; ++i) { link.update(); w.step(kDt); }
        CHECK(std::fabs(w.position(crate).y - 0.3f) < 0.02f, "after the ledge vanished the crate is at y = %g, expected 0.3", w.position(crate).y);
        CHECK(link.rebuilds() == 2, "terrain rebuilt %d times, expected 2", link.rebuilds());
    }
    // 2. A crate rests on a pile of sand that formed by itself.
    {
        CellWorld cw(80, 60); cw.addStandardMaterials(); cw.params.cellSize = 0.05f;
        int wall = cw.findMaterial("wall"), sand = cw.findMaterial("sand");
        cw.fill(0, 0, 79, 1, wall); cw.fill(0, 0, 1, 59, wall); cw.fill(78, 0, 79, 59, wall);
        cw.fill(2, 2, 77, 9, sand);  // a bed of sand 0.4 m deep, top at 0.5 m
        d2::World w;
        CellBodies link(w, cw);
        d2::BodyDef bd; bd.position = {2.0f, 1.5f};
        int crate = w.createBody(bd);
        w.addBox(crate, 0.2f, 0.2f);
        for (int i = 0; i < 240; ++i) { cw.tick(); link.update(); w.step(kDt); }
        CHECK(std::fabs(w.position(crate).y - 0.7f) < 0.02f, "crate on sand at y = %g, expected 0.7", w.position(crate).y);
    }
    // 3. Archimedes: a wooden block (600 kg/m^3) floats with 60 % of it under water; an
    //    iron one sinks to the bottom; a light one (200) floats higher.
    {
        CellWorld cw(80, 60); cw.addStandardMaterials(); cw.params.cellSize = 0.05f;
        int wall = cw.findMaterial("wall"), water = cw.findMaterial("water");
        cw.fill(0, 0, 79, 1, wall); cw.fill(0, 0, 1, 59, wall); cw.fill(78, 0, 79, 59, wall);
        cw.fill(2, 2, 77, 31, water);  // surface at y = 1.6 m
        d2::World w;
        CellBodies link(w, cw);
        auto block = [&](float x, float density) {
            d2::BodyDef bd; bd.position = {x, 2.0f}; bd.fixedRotation = true;
            int b = w.createBody(bd);
            d2::ShapeDef sd; sd.density = density;
            w.addBox(b, 0.25f, 0.25f, sd);
            return b;
        };
        int wood = block(1.0f, 600), iron = block(2.0f, 7870), cork = block(3.0f, 200);
        for (int i = 0; i < 1200; ++i) { link.update(); w.step(kDt); }
        // draft = density ratio * height; bottom of the block = surface - draft
        float woodBottom = w.position(wood).y - 0.25f, corkBottom = w.position(cork).y - 0.25f;
        CHECK(std::fabs(woodBottom - (1.6f - 0.6f * 0.5f)) < 0.05f, "wood floats with its bottom at %g m, Archimedes says %g", woodBottom, 1.6f - 0.3f);
        CHECK(std::fabs(corkBottom - (1.6f - 0.2f * 0.5f)) < 0.05f, "cork floats with its bottom at %g m, Archimedes says %g", corkBottom, 1.6f - 0.1f);
        CHECK(std::fabs(w.position(iron).y - 0.35f) < 0.02f, "iron block at y = %g, expected on the bottom at 0.35", w.position(iron).y);
        CHECK(std::fabs(link.submerged(wood) - 0.6f) < 0.1f && link.submerged(iron) == 1.0f, "submerged shares: wood %g, iron %g", link.submerged(wood), link.submerged(iron));
        CHECK(length(w.linearVelocity(wood)) < 0.02f, "the floating block still bobs at %g m/s", length(w.linearVelocity(wood)));
    }
    return finish("cell_bodies");
}
