// Renders a few pictures of the engine at work into the given folder (default: gallery).
//   ./d3p_gallery [folder]
#include <cstdio>
#include <string>

#include "d3/core/math.h"
#include "d3/physics/cells/cell_bodies.h"
#include "d3/physics/view.h"

using namespace d3;
using namespace d3::phys;
using namespace d3::phys::d2;

int main(int argc, char** argv) {
    std::string dir = argc > 1 ? argv[1] : "gallery";
    auto save = [&](const Image& img, const char* name) {
        std::string path = dir + "/" + name;
        std::printf("%s %s (%d x %d)\n", img.savePng(path) ? "wrote" : "FAILED", path.c_str(), img.width(), img.height());
    };
    // 1. Cell world: sand, water in two vessels, oil, a burning plank, ice, a hot wire.
    {
        cells::CellWorld w(240, 135); w.addStandardMaterials();
        int wall = w.findMaterial("wall"), sand = w.findMaterial("sand"), water = w.findMaterial("water"), oil = w.findMaterial("oil"), wood = w.findMaterial("wood"),
            fire = w.findMaterial("fire"), ice = w.findMaterial("ice"), plus = w.findMaterial("battery+"), minus = w.findMaterial("battery-"),
            nichrome = w.findMaterial("nichrome"), copper = w.findMaterial("copper"), iron = w.findMaterial("iron");
        w.params.heatSpeed = 30;
        w.fill(0, 0, 239, 1, wall); w.fill(0, 0, 1, 134, wall); w.fill(238, 0, 239, 134, wall);
        w.fill(80, 8, 81, 60, wall);                    // divider with a gap below: communicating vessels
        w.fill(120, 2, 121, 70, wall);
        w.fill(2, 2, 79, 45, water);
        w.fill(20, 46, 60, 52, oil);
        w.fill(150, 60, 230, 61, wood); w.fill(150, 59, 160, 59, fire);
        w.fill(140, 100, 175, 125, sand);
        w.fill(190, 90, 205, 100, ice);
        w.fill(125, 2, 236, 3, iron);
        w.set(130, 20, plus); w.fill(131, 20, 140, 20, copper); w.fill(141, 20, 200, 20, nichrome); w.fill(201, 20, 210, 20, copper); w.set(211, 20, minus);
        w.run(150);
        save(view::renderCells(w, 4), "cells_150_ticks.png");
        save(view::renderCellsPixel(w), "cells_150_ticks_pixel.png");
        save(view::renderCells(w, 4, view::CellMode::Temperature), "cells_150_ticks_heat.png");
        save(view::renderCells(w, 4, view::CellMode::Current), "cells_150_ticks_current.png");
        w.run(1350);
        save(view::renderCells(w, 4), "cells_1500_ticks.png");
        save(view::renderCellsPixel(w), "cells_1500_ticks_pixel.png");
        save(view::renderCellsOblique(w, 4, 8), "cells_1500_ticks_oblique.png");
        save(view::renderCells(w, 4, view::CellMode::Temperature), "cells_1500_ticks_heat.png");
    }
    // 2. Rigid bodies: a pyramid hit by a ball, and a chain.
    {
        World w;
        BodyDef gd; gd.type = BodyType::Static; gd.position = {0, -0.5f};
        w.addBox(w.createBody(gd), 30, 0.5f);
        for (int row = 0; row < 8; ++row)
            for (int k = 0; k < 8 - row; ++k) {
                BodyDef bd; bd.position = {float(k) - 0.5f * float(7 - row) + 2.0f, 0.5f + float(row)};
                w.addBox(w.createBody(bd), 0.5f, 0.5f);
            }
        BodyDef ball; ball.position = {-9, 3}; ball.linearVelocity = {14, 2};
        ShapeDef heavy; heavy.density = 4000;
        w.addCircle(w.createBody(ball), {}, 0.8f, heavy);
        BodyDef anchor; anchor.type = BodyType::Static; anchor.position = {-6, 9};
        int prev = w.createBody(anchor);
        for (int i = 0; i < 8; ++i) {
            BodyDef ld; ld.position = {-5.5f + float(i), 9};
            int link = w.createBody(ld);
            ShapeDef ls; ls.mask = 0;
            w.addBox(link, 0.5f, 0.12f, ls);
            w.createRevoluteJoint(prev, link, {-6.0f + float(i), 9});
            prev = link;
        }
        view::Camera2D cam; cam.center = {0, 4.5f}; cam.pixelsPerMeter = 36; cam.width = 960; cam.height = 400;
        save(view::renderWorld(w, cam), "bodies_0s.png");
        for (int i = 0; i < 48; ++i) w.step(1 / 60.0f);
        save(view::renderWorld(w, cam), "bodies_0.8s.png");
        for (int i = 0; i < 132; ++i) w.step(1 / 60.0f);
        save(view::renderWorld(w, cam), "bodies_3s.png");
    }
    // 2b. Soft things: a rope draped over a box, a block of jelly, a soft ball, a crate on a rope.
    {
        World w;
        BodyDef gd; gd.type = BodyType::Static; gd.position = {0, -0.5f};
        w.addBox(w.createBody(gd), 30, 0.5f);
        BodyDef bd; bd.type = BodyType::Static; bd.position = {-3, 0.5f};
        w.addBox(w.createBody(bd), 0.5f, 0.5f);
        BodyDef beam; beam.type = BodyType::Static; beam.position = {4, 4};
        int ceiling = w.createBody(beam);
        w.addBox(ceiling, 1.5f, 0.1f);
        BodyDef cd; cd.position = {4, 1.75f}; cd.linearVelocity = {2.5f, 0};
        int crate = w.createBody(cd);
        w.addBox(crate, 0.35f, 0.35f);
        Particles s;
        s.params.substeps = 20; s.params.damping = 0.5f;
        s.makeRope({-4.2f, 1.6f}, {-1.8f, 1.6f}, 48, 0.3f, 0.0f, false);
        s.makeSheet({-0.9f, 2.2f}, 0.9f, 0.9f, 10, 10, 5.0f, 1e-5f);
        s.makeBall({1.6f, 1.2f}, 0.5f, 28, 3.0f);
        s.tether(w, ceiling, {4, 3.9f}, crate, {4, 2.1f}, 18, 0.2f);
        view::Camera2D cam; cam.center = {0, 2.0f}; cam.pixelsPerMeter = 80; cam.width = 960; cam.height = 400;
        for (int i = 0; i < 70; ++i) { w.step(1 / 60.0f); s.step(1 / 60.0f, &w); }
        Image img = view::renderWorld(w, cam);
        view::drawParticles(img, s, cam);
        save(img, "soft_1.2s.png");
        for (int i = 0; i < 230; ++i) { w.step(1 / 60.0f); s.step(1 / 60.0f, &w); }
        img = view::renderWorld(w, cam);
        view::drawParticles(img, s, cam);
        save(img, "soft_5s.png");
    }
    // 2c. Rea-box in miniature: bodies in the cell world. A crate floats, an iron block has
    //     sunk, a crate sits on sand, and a barrel stands on a wooden shelf that is on fire.
    {
        cells::CellWorld cw(200, 110); cw.addStandardMaterials(); cw.params.cellSize = 0.05f; cw.params.heatSpeed = 30;
        int wall = cw.findMaterial("wall"), sand = cw.findMaterial("sand"), water = cw.findMaterial("water"), wood = cw.findMaterial("wood"), fire = cw.findMaterial("fire");
        cw.fill(0, 0, 199, 1, wall); cw.fill(0, 0, 1, 109, wall); cw.fill(198, 0, 199, 109, wall);
        cw.fill(90, 2, 91, 45, wall);
        cw.fill(2, 2, 89, 35, water);
        cw.fill(92, 2, 140, 12, sand);
        cw.fill(150, 40, 197, 41, wood); cw.fill(150, 39, 156, 39, fire);
        World w;
        cells::CellBodies link(w, cw);
        auto block = [&](float x, float y, float h, float density) {
            BodyDef bd; bd.position = {x, y};
            ShapeDef sd; sd.density = density;
            int b = w.createBody(bd);
            w.addBox(b, h, h, sd);
            return b;
        };
        block(1.2f, 2.6f, 0.3f, 500); block(3.0f, 2.6f, 0.25f, 7870); block(5.6f, 1.8f, 0.3f, 800);
        BodyDef barrel; barrel.position = {8.8f, 2.6f};
        w.addCircle(w.createBody(barrel), {}, 0.3f);
        view::Camera2D cam = view::cellCamera(cw, 5);
        for (int frame = 0; frame <= 900; ++frame) {
            if (frame == 150 || frame == 500 || frame == 900) {
                Image img = view::renderCells(cw, 5);
                view::drawBodies(img, w, cam);
                save(img, frame == 150 ? "reabox_2.5s.png" : (frame == 500 ? "reabox_8s.png" : "reabox_15s.png"));
            }
            cw.tick(); link.update(); w.step(1 / 60.0f);
        }
    }
    // 3. 2D+: objects on one layer, their shadows on a backdrop from a sun and from a lamp.
    {
        World objects, backdrop;
        BodyDef bd; bd.type = BodyType::Static;
        bd.position = {-4, 0}; objects.addBox(objects.createBody(bd), 1, 1);
        bd.position = {0, 1}; objects.addCircle(objects.createBody(bd), {}, 1.0f);
        bd.position = {4, -0.5f}; bd.angle = 0.6f; objects.addBox(objects.createBody(bd), 1.5f, 0.4f);
        LayerScene scene;
        scene.addLayer({"objects", &objects, 1.0f, {}});
        int back = scene.addLayer({"backdrop", &backdrop, 2.0f, {}});
        view::Camera2D cam; cam.center = {0, 0}; cam.pixelsPerMeter = 40; cam.width = 640; cam.height = 360;
        LightLayer sun; sun.name = "sun"; sun.kind = LightKind::Sun; sun.direction = {0.8f, -0.5f}; sun.directionDepth = 1;
        int isun = scene.addLight(sun);
        save(view::renderLight(scene, back, cam), "light_sun.png");
        scene.light(isun).intensity = 0;
        LightLayer lamp; lamp.name = "lamp"; lamp.kind = LightKind::Lamp; lamp.position = {0, -1}; lamp.depth = 0; lamp.range = 3;
        scene.addLight(lamp);
        save(view::renderLight(scene, back, cam), "light_lamp.png");
        scene.light(isun).intensity = 0.5f; scene.layer(0).shadows.strength = 0.6f;
        save(view::renderLight(scene, back, cam), "light_both_soft.png");
    }
    return 0;
}
