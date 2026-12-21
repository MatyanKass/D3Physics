// Rigid bodies in the cell world: terrain from cells, Archimedes.
#include <cmath>

#include "check.h"
#include "d3/physics/cells/cell_bodies.h"
#include "d3/physics/d2/particles.h"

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
        CellBodies link(w, static_cast<const CellWorld&>(cw));  // read-only: cells are not pushed aside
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
    // 3b. The same with bodies taking their cells: the water level rises by the volume under
    //     water, the blocks float at their draft below the new level, water does not stay inside them.
    {
        CellWorld cw(80, 60); cw.addStandardMaterials(); cw.params.cellSize = 0.05f;
        int wall = cw.findMaterial("wall"), water = cw.findMaterial("water");
        cw.fill(0, 0, 79, 1, wall); cw.fill(0, 0, 1, 59, wall); cw.fill(78, 0, 79, 59, wall);
        cw.fill(2, 2, 77, 31, water);  // surface at y = 1.6 m, 3.8 m wide
        d2::World w;
        CellBodies link(w, cw);
        auto block = [&](float x, float density) {
            d2::BodyDef bd; bd.type = d2::BodyType::Dynamic; bd.position = {x, 2.0f}; bd.fixedRotation = true;
            int b = w.createBody(bd);
            d2::ShapeDef sd; sd.density = density;
            w.addBox(b, 0.25f, 0.25f, sd);
            return b;
        };
        int wood = block(1.0f, 600), iron = block(2.0f, 7870);
        for (int i = 0; i < 1500; ++i) { cw.tick(); link.update(); w.step(kDt); }
        int top = 0;
        for (int y = 2; y < 60; ++y) if (cw.get(70, y) == water) top = y;
        const float surface = float(top + 1) * 0.05f;
        // displaced: wood 0.6 x 0.25 m^2 (0.15), iron 0.25 m^2 -> 0.40 m^2 over 3.8 m = +0.105 m
        CHECK(std::fabs(surface - (1.6f + 0.105f)) < 0.06f, "water level %g m, expected about %g", surface, 1.6f + 0.105f);
        float woodBottom = w.position(wood).y - 0.25f;
        CHECK(std::fabs(link.submerged(wood) - 0.6f) < 0.1f, "wood submerged share %g, Archimedes says 0.6", link.submerged(wood));
        CHECK(std::fabs(woodBottom - (surface - 0.3f)) < 0.06f, "wood bottom %g m, surface - draft = %g", woodBottom, surface - 0.3f);
        CHECK(std::fabs(w.position(iron).y - 0.35f) < 0.03f, "iron at %g, expected on the bottom at 0.35", w.position(iron).y);
        int inside = 0;
        for (int y = 0; y < 60; ++y) for (int x = 0; x < 80; ++x) inside += cw.blocked(x, y) && cw.get(x, y) == water;
        CHECK(inside == 0, "%d water cells left inside the blocks", inside);
    }
    // 3c. Sand poured onto a crate stays on it instead of falling through.
    {
        CellWorld cw(60, 60); cw.addStandardMaterials(); cw.params.cellSize = 0.05f;
        int wall = cw.findMaterial("wall"), sand = cw.findMaterial("sand");
        cw.fill(0, 0, 59, 1, wall);
        d2::World w;
        CellBodies link(w, cw);
        d2::BodyDef bd; bd.type = d2::BodyType::Dynamic; bd.position = {1.5f, 0.35f};
        int crate = w.createBody(bd); w.addBox(crate, 0.4f, 0.25f);
        for (int i = 0; i < 60; ++i) { cw.tick(); link.update(); w.step(kDt); }
        cw.fill(26, 30, 33, 34, sand);  // a lump of sand above the middle of the crate
        for (int i = 0; i < 240; ++i) { cw.tick(); link.update(); w.step(kDt); }
        int onTop = 0, under = 0;
        for (int y = 0; y < 60; ++y) for (int x = 0; x < 60; ++x) if (cw.get(x, y) == sand) { if (y >= 12) ++onTop; else if (x >= 23 && x <= 36) ++under; }
        CHECK(onTop > 20 && under == 0, "sand on the crate %d cells, under it %d", onTop, under);
    }
    // 4. Blast: compressed gas on the left of a block pushes it to the right; with equal
    //    pressure all around nothing moves.
    {
        CellWorld cw(120, 20); cw.addStandardMaterials(); cw.params.cellSize = 0.05f;
        int wall = cw.findMaterial("wall");
        cw.fill(0, 0, 119, 1, wall); cw.fill(0, 18, 119, 19, wall); cw.fill(0, 0, 1, 19, wall); cw.fill(118, 0, 119, 19, wall);
        cw.params.heatSpeed = 0;
        d2::World w; w.params.gravity = {0, 0};
        CellBodies link(w, cw);
        d2::BodyDef bd; bd.position = {2.0f, 0.5f};
        int block = w.createBody(bd);
        w.addBox(block, 0.25f, 0.25f, d2::ShapeDef{.friction = 0});
        for (int i = 0; i < 60; ++i) { cw.tick(); link.update(); w.step(kDt); }
        CHECK(std::fabs(w.linearVelocity(block).x) < 1e-3f, "block moves in still air: %g m/s", w.linearVelocity(block).x);
        for (int y = 2; y < 18; ++y)
            for (int x = 2; x < 30; ++x) cw.setTemperature(x, y, 1465.75f);  // five times the ambient: 5 atm on the left
        float peak = 0;
        for (int i = 0; i < 120; ++i) { cw.tick(); link.update(); w.step(kDt); peak = std::fmax(peak, w.linearVelocity(block).x); }
        // upper bound: the full 4 atm on a 0.5 m face for the whole 2 s; lower bound: a clear push
        float bound = 4.0f * 101325.0f * 0.5f * 2.0f / w.mass(block);
        CHECK(peak > 1.0f && peak < bound, "blast pushed the block to %g m/s (must be between 1 and %g)", peak, bound);
        CHECK(w.position(block).x > 2.2f, "block did not move away from the blast: x = %g", w.position(block).x);
    }
    // Taking the ground out keeps everything else in the World: a crate hanging on a rope joint
    // from a fixed post stays hung; a crate resting on the ground falls; moving the origin moves the ground.
    {
        CellWorld cw(40, 30); cw.addStandardMaterials(); cw.params.cellSize = 0.05f;
        cw.fill(0, 0, 39, 1, cw.findMaterial("wall"));
        d2::World w;
        CellBodies link(w, cw);
        d2::BodyDef pd; pd.type = d2::BodyType::Static; pd.position = {1.5f, 1.4f};
        int post = w.createBody(pd); w.addBox(post, 0.05f, 0.05f);
        d2::BodyDef bd; bd.type = d2::BodyType::Dynamic; bd.position = {1.5f, 0.9f};
        int hung = w.createBody(bd); w.addBox(hung, 0.1f, 0.1f);
        int rope = w.createDistanceJoint(hung, post, {1.5f, 1.0f}, {1.5f, 1.35f}, 0.35f, true);
        bd.position = {0.5f, 0.3f};
        int resting = w.createBody(bd); w.addBox(resting, 0.1f, 0.1f);
        for (int i = 0; i < 120; ++i) { link.update(); w.step(kDt); }
        const int ground = link.terrainBody();
        link.enabled = false;
        link.removeTerrain();
        for (int i = 0; i < 60; ++i) { link.update(); w.step(kDt); }
        CHECK(!w.isAlive(ground) && link.terrainBody() < 0, "ground still in the World");
        CHECK(std::fabs(w.position(hung).y - 0.9f) < 0.03f && w.position(resting).y < -0.5f, "after removing the ground: hung y %g (want 0.9), resting y %g (want fallen)", w.position(hung).y, w.position(resting).y);
        (void)rope;
        link.enabled = true;
        link.setOrigin({0.0f, -3.0f});
        bd.position = {1.0f, -2.0f};
        int crate = w.createBody(bd); w.addBox(crate, 0.1f, 0.1f);
        for (int i = 0; i < 120; ++i) { link.update(); w.step(kDt); }
        CHECK(std::fabs(w.position(crate).y - (-3.0f + 0.1f + 0.1f)) < 0.02f, "crate on the moved ground at y %g, want %g", w.position(crate).y, -2.8f);
    }
    // A rope (particles) tethered to a crate lets it go after detach().
    {
        d2::World w;
        d2::BodyDef pd; pd.type = d2::BodyType::Static; pd.position = {0, 3};
        int post = w.createBody(pd); w.addBox(post, 0.05f, 0.05f);
        d2::BodyDef bd; bd.type = d2::BodyType::Dynamic; bd.position = {0, 2};
        int crate = w.createBody(bd); w.addBox(crate, 0.1f, 0.1f);
        d2::Particles p;
        int first = p.tether(w, post, {0, 2.95f}, crate, {0, 2.1f}, 8, 0.05f);
        for (int i = 0; i < 60; ++i) { p.step(kDt, &w); w.step(kDt); }
        float held = w.position(crate).y;
        p.detach(first + 8, &w);
        for (int i = 0; i < 60; ++i) { p.step(kDt, &w); w.step(kDt); }
        CHECK(held > 1.9f && w.position(crate).y < held - 3.0f && !p.attached(first + 8) && p.attached(first), "detach: crate held at %g, then at %g", held, w.position(crate).y);
    }
    // Electromagnet: a coil fed by a one-cell battery lifts an iron crate, not a wooden one; off, it falls.
    {
        auto run = [](const char* crateMat, bool on, float* lifted) {
            CellWorld cw(80, 60); cw.addStandardMaterials(); cw.params.cellSize = 0.05f;
            int wall = cw.findMaterial("wall"), cu = cw.findMaterial("copper"), em = cw.findMaterial("electromagnet"), bat = cw.findMaterial("battery");
            cw.fill(0, 0, 79, 1, wall);
            cw.fill(30, 20, 50, 20, em);                 // the coil
            cw.set(29, 20, on ? bat : cu);              // + in front (the coil), - behind
            cw.set(28, 20, cu); cw.fill(28, 21, 28, 22, cu); cw.fill(28, 22, 51, 22, cu); cw.fill(51, 20, 51, 21, cu);
            d2::World w;
            CellBodies link(w, cw);
            int crate = link.addCrate(39, 2, 2, 2, cw.findMaterial(crateMat));
            float y0 = 0;
            for (int i = 0; i < 120; ++i) { cw.tick(); link.update(); w.step(kDt); if (i == 0) y0 = w.position(crate).y; }
            *lifted = w.position(crate).y - y0;
            return link.magnetForce(crate).y;
        };
        float upIron = 0, upWood = 0, upOff = 0;
        float f = run("iron", true, &upIron);
        run("wood", true, &upWood);
        run("iron", false, &upOff);
        CHECK(upIron > 0.3f && std::fabs(upWood) < 0.02f && std::fabs(upOff) < 0.02f && f >= 0.0f,
              "electromagnet: iron rose %g m (pull %g N), wood %g m, switched off %g m", double(upIron), double(f), double(upWood), double(upOff));
    }
    // Pieces: a drawn block becomes one physical object, falls, turns, is held by the hand, goes back into cells.
    {
        CellWorld cw(80, 60); cw.addStandardMaterials(); cw.params.cellSize = 0.05f;
        int wall = cw.findMaterial("wall"), iron = cw.findMaterial("iron"), wood = cw.findMaterial("wood");
        cw.fill(0, 0, 79, 1, wall);
        cw.fill(30, 30, 39, 34, wood); cw.fill(30, 35, 39, 36, iron);   // a wooden box with a steel lid
        d2::World w;
        CellBodies link(w, cw);
        const int id = link.makePiece(28, 28, 42, 40);
        CHECK(id >= 0 && cw.count(wood) == 0 && cw.count(iron) == 0 && link.pieceWidth(id) == 10 && link.pieceHeight(id) == 7,
              "piece: id %d, %d wood cells left in the field, %d x %d", id, cw.count(wood), link.pieceWidth(id), link.pieceHeight(id));
        const float m = w.mass(link.pieceBody(id));
        const float expect = (50 * 600.0f + 20 * 7870.0f) * 0.05f * 0.05f;
        CHECK(std::fabs(m - expect) < 0.01f * expect, "piece mass %g, expected %g", double(m), double(expect));
        for (int i = 0; i < 180; ++i) { cw.tick(); link.update(); w.step(kDt); }
        const float rest = w.position(link.pieceBody(id)).y;
        CHECK(rest < 0.4f && link.pieceAt(link.pieceCellCenter(id, 5, 3)) == id, "piece fell to y = %g", double(rest));
        // edit: turn it by 90 degrees in the air and fix it there
        link.setPiecePose(id, {2.0f, 2.0f}, 1.5707963f);
        CellBodies::PieceProps pr = link.pieceProps(id); pr.fixed = true;
        link.setPieceProps(id, pr);
        for (int i = 0; i < 60; ++i) { cw.tick(); link.update(); w.step(kDt); }
        const d2::Vec2 c00 = link.pieceCellCenter(id, 0, 0);
        CHECK(std::fabs(w.position(link.pieceBody(id)).y - 2.0f) < 1e-4f && std::fabs(w.angle(link.pieceBody(id)) - 1.5707963f) < 1e-4f,
              "a fixed piece moved to y %g, angle %g", double(w.position(link.pieceBody(id)).y), double(w.angle(link.pieceBody(id))));
        // the hand: let it go free, grab it and lift it
        pr.fixed = false; link.setPieceProps(id, pr);
        CHECK(link.grab(c00), "grab missed the piece");
        link.dragTo({2.5f, 2.6f});
        for (int i = 0; i < 180; ++i) { cw.tick(); link.update(); w.step(kDt); }
        const d2::Vec2 held = link.pieceCellCenter(id, 0, 0);
        CHECK(std::fabs(held.x - 2.5f) < 0.1f && std::fabs(held.y - 2.6f) < 0.1f, "held point at %g %g, wanted 2.5 2.6", double(held.x), double(held.y));
        link.letGo();
        for (int i = 0; i < 240; ++i) { cw.tick(); link.update(); w.step(kDt); }
        CHECK(link.releasePiece(id) && cw.count(wood) + cw.count(iron) >= 60 && !link.pieceAlive(id),
              "released: %d wood and %d iron cells back", cw.count(wood), cw.count(iron));
    }
    // Regressions from the code review: rotated release keeps the cells, mask offset, stale piece body, -1 ids.
    {
        CellWorld cw(80, 60); cw.addStandardMaterials(); cw.params.cellSize = 0.05f;
        int wood = cw.findMaterial("wood");
        cw.fill(30, 30, 49, 49, wood);
        d2::World w; w.params.gravity = {0, 0};
        CellBodies link(w, cw);
        const int id = link.makePiece(30, 30, 49, 49);
        link.setPiecePose(id, w.position(link.pieceBody(id)), 0.7853982f);
        link.releasePiece(id);
        CHECK(cw.count(wood) >= 380, "a piece released at 45 degrees kept %d of 400 cells", cw.count(wood));
        uint8_t mask[6] = {0, 0, 1, 0, 0, 0};
        cw.set(0, 5, wood);
        CHECK(link.makePiece(-2, 5, 3, 5, mask) >= 0, "mask past the left edge took nothing");
        const int p2 = link.makePiece(30, 30, 49, 49);
        const int body = link.pieceBody(p2);
        w.destroyBody(body);
        d2::BodyDef bd; const int other = w.createBody(bd); w.addBox(other, 0.1f, 0.1f);
        CHECK(!link.pieceAlive(p2) && !link.releasePiece(p2) && w.isAlive(other), "a stale piece id touched another body");
        CHECK(link.submerged(-1) == 0.0f && link.magnetForce(-1).x == 0.0f, "-1 ids");
    }
    // Pieces are saved and loaded: same cells, place, angle; a cut file changes nothing.
    {
        CellWorld cw(80, 60); cw.addStandardMaterials(); cw.params.cellSize = 0.05f;
        cw.fill(0, 0, 79, 1, cw.findMaterial("wall")); cw.fill(30, 30, 35, 33, cw.findMaterial("iron"));
        d2::World w;
        CellBodies link(w, cw);
        const int id = link.makePiece(30, 30, 35, 33);
        link.setPiecePose(id, {2.0f, 2.0f}, 0.5f);
        std::vector<uint8_t> file = link.savePieces();
        d2::World w2;
        CellBodies link2(w2, cw);
        std::vector<uint8_t> cut(file.begin(), file.end() - 3);
        CHECK(!link2.loadPieces(cut.data(), cut.size()) && link2.pieceCount() == 0, "a cut piece file was accepted");
        CHECK(link2.loadPieces(file.data(), file.size()) && link2.pieceAlive(id) && link2.pieceMaterial(id, 2, 2) == cw.findMaterial("iron"),
              "pieces did not load");
        const d2::Vec2 a = link.pieceCellCenter(id, 3, 1), b = link2.pieceCellCenter(id, 3, 1);
        CHECK(std::fabs(a.x - b.x) < 1e-5f && std::fabs(a.y - b.y) < 1e-5f && std::fabs(w.mass(link.pieceBody(id)) - w2.mass(link2.pieceBody(id))) < 1e-3f,
              "loaded piece at %g %g, saved at %g %g", double(b.x), double(b.y), double(a.x), double(a.y));
    }
    return finish("cell_bodies");
}
