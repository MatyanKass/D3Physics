// The C interface gives the same results as the C++ classes, and survives null handles.
#include <cmath>
#include <vector>

#include <cstring>

#include "check.h"
#include "d3/physics/c_api.h"
#include "d3/physics/cells/cell_world.h"
#include "d3/physics/d2/world.h"

int main() {
    using namespace d3::phys;
    d3p_world* w = d3p_world_create(0, -9.81f);
    int ground = d3p_body_create(w, 0, 0, -0.5f, 0);
    d3p_body_add_box(w, ground, 50, 0.5f, 1000, 0.6f, 0);
    int ball = d3p_body_create(w, 2, 0, 3, 0);
    d3p_body_add_circle(w, ball, 0.25f, 1000, 0.6f, 0);
    d2::World ref;
    d2::BodyDef gd; gd.type = d2::BodyType::Static; gd.position = {0, -0.5f};
    ref.addBox(ref.createBody(gd), 50, 0.5f);
    d2::BodyDef bd; bd.position = {0, 3};
    int rb = ref.createBody(bd);
    ref.addCircle(rb, {}, 0.25f);
    for (int i = 0; i < 180; ++i) { d3p_world_step(w, 1 / 60.0f); ref.step(1 / 60.0f); }
    float x, y, a;
    d3p_body_get(w, ball, &x, &y, &a);
    CHECK(std::fabs(y - 0.25f) < 0.01f && d3p_world_contact_count(w) == 1, "ball through the C interface rests at y = %g", y);
    CHECK(d3p_world_hash(w) == ref.stateHash(), "C interface and C++ class disagree");
    float hx, hy, nx, ny;
    int body = -1;
    CHECK(d3p_world_raycast(w, 5, 5, 0, -10, &hx, &hy, &nx, &ny, &body) == 1 && body == ground && std::fabs(hy) < 1e-5f && ny > 0.99f, "ray through the C interface");
    d3p_body_apply_impulse(w, ball, 100, 0, x, y);
    float vx, vy, av;
    d3p_body_get_velocity(w, ball, &vx, &vy, &av);
    CHECK(vx > 0.5f, "impulse through the C interface: vx = %g", vx);
    d3p_world_destroy(w);

    d3p_cells* c = d3p_cells_create(40, 30, 0.01f);
    int sand = d3p_cells_material(c, "sand"), wall = d3p_cells_material(c, "wall");
    CHECK(sand > 0 && wall > 0 && d3p_cells_material(c, "unobtainium") == -1, "material lookup");
    d3p_cells_fill(c, 0, 0, 39, 0, wall);
    d3p_cells_set(c, 20, 25, sand);
    cells::CellWorld cr(40, 30); cr.addStandardMaterials();
    cr.fill(0, 0, 39, 0, wall); cr.set(20, 25, sand);
    for (int i = 0; i < 60; ++i) { d3p_cells_tick(c); cr.tick(); }
    CHECK(d3p_cells_get(c, 20, 1) == sand && d3p_cells_hash(c) == cr.stateHash(), "cells through the C interface");
    d3p_cells_set_temperature(c, 5, 5, 900.0f);
    CHECK(d3p_cells_temperature(c, 5, 5) == 900.0f, "temperature through the C interface");
    std::vector<uint8_t> rgba(40 * 30 * 4);
    d3p_cells_render(c, 0, rgba.data());
    const uint8_t* px = &rgba[(size_t(30 - 1 - 1) * 40 + 20) * 4];  // the sand grain at (20, 1); top row first
    CHECK(px[0] == 0xD8 && px[1] == 0xC0 && px[2] == 0x80 && px[3] == 0xFF, "rendered sand pixel (%d, %d, %d)", px[0], px[1], px[2]);
    d3p_cells_set(c, -5, 1000, sand); d3p_cells_set(c, 1, 1, 9999);  // out of range: ignored
    {   // the functions Kinex wraps as cells.* commands
        d3p_cells* k = d3p_cells_create(64, 48, 0.02f);
        int x0, y0, x1, y1;
        d3p_cells_take_dirty(k, &x0, &y0, &x1, &y1);
        CHECK(d3p_cells_take_dirty(k, &x0, &y0, &x1, &y1) == 0, "a fresh world reports changes twice");
        int ksand = d3p_cells_material(k, "sand"), kwall = d3p_cells_material(k, "wall");
        d3p_cells_fill(k, 0, 0, 63, 0, kwall);
        d3p_cells_take_dirty(k, &x0, &y0, &x1, &y1);
        int n = d3p_cells_paint(k, ksand, 30, 30, 3);
        CHECK(n == 29, "disc of radius 3 has %d cells, expected 29", n);
        CHECK(d3p_cells_take_dirty(k, &x0, &y0, &x1, &y1) == 1 && x0 == 27 && x1 == 33 && y0 == 27 && y1 == 33, "dirty rectangle after the brush: %d..%d, %d..%d", x0, x1, y0, y1);
        d3p_cells_set_phases(k, 0);
        uint64_t h0 = d3p_cells_hash(k);
        d3p_cells_step(k, 5);
        CHECK(d3p_cells_materials(k)[30 * 64 + 30] == ksand && d3p_cells_take_dirty(k, &x0, &y0, &x1, &y1) == 0 && h0 != d3p_cells_hash(k), "with every phase off the sand must hang still (the clock still runs)");
        d3p_cells_set_phases(k, 63);
        d3p_cells_step(k, 200);
        d3p_cell_stats s = d3p_cells_stats(k);
        d3p_cell_probe pr = d3p_cells_probe(k, 30, 1), out = d3p_cells_probe(k, -1, 0);
        CHECK(s.ticks == 205 && s.cells_by_state[2] == 29 && s.cells_by_state[3] == 64 && s.cells_by_state[0] == 64 * 48 - 93, "stats: ticks %lld, powder %d, solid %d", s.ticks, s.cells_by_state[2], s.cells_by_state[3]);
        CHECK(pr.material == ksand && pr.temperature_k > 280 && out.material == -1, "probe: material %d at the bottom of the heap", pr.material);
        CHECK(d3p_cells_take_dirty(k, &x0, &y0, &x1, &y1) == 1 && y0 == 1 && y1 == 33, "falling sand: dirty rows %d..%d", y0, y1);
        CHECK(d3p_cells_width(k) == 64 && d3p_cells_height(k) == 48 && d3p_cells_material_count(k) >= 18 && d3p_cells_material_state(k, ksand) == 2 &&
              std::strcmp(d3p_cells_material_name(k, ksand), "sand") == 0 && (d3p_cells_material_color(k, ksand) >> 24) == 0xFF && d3p_cells_temperatures(k)[0] > 280, "palette and raw fields");
        {   // motion, focus events, material info
            d3p_cells* m = d3p_cells_create(16, 16, 0.02f);
            int msand = d3p_cells_material(m, "sand"), wtr = d3p_cells_material(m, "water"), ice = d3p_cells_material(m, "ice");
            d3p_cells_set(m, 5, 10, msand);
            d3p_cells_set_focus(m, 0, 0, 15, 15);
            d3p_cells_fill(m, 10, 0, 12, 0, ice);
            for (int ix = 10; ix <= 12; ++ix) d3p_cells_set_temperature(m, ix, 0, 2000.0f);  // enough for the latent heat at once
            d3p_cells_step(m, 1);
            const int8_t* mo = d3p_cells_motion(m);
            int ev[64];
            int nev = d3p_cells_events(m, ev, 16);
            CHECK(d3p_cells_get(m, 5, 9) == msand && mo[(9 * 16 + 5) * 2] == 0 && mo[(9 * 16 + 5) * 2 + 1] == 1, "falling sand: motion (%d, %d)", mo[(9 * 16 + 5) * 2], mo[(9 * 16 + 5) * 2 + 1]);
            bool melted = false;
            for (int e = 0; e < nev && e < 16; ++e) melted = melted || (ev[e * 4 + 2] == ice && ev[e * 4 + 3] == wtr);
            for (int i = 0; i < 600 && !melted; ++i) {
                d3p_cells_step(m, 1);
                nev = d3p_cells_events(m, ev, 16);
                for (int e = 0; e < nev && e < 16; ++e) melted = melted || (ev[e * 4 + 2] == ice && ev[e * 4 + 3] == wtr);
            }
            CHECK(melted, "no ice -> water event inside the focus");
            d3p_material_info fi = d3p_cells_material_info(m, d3p_cells_material(m, "fire")), wi = d3p_cells_material_info(m, wtr);
            CHECK(fi.emissive == 1 && wi.state == 1 && wi.opacity > 0 && wi.opacity < 1 && d3p_cells_material_info(m, -5).state == -1, "material info");
            d3p_cells_destroy(m);
        }
        d3p_cells_destroy(k);
    }
    d3p_cells_destroy(c);

    // null handles: nothing happens, zeros come back
    d3p_world_step(nullptr, 1.0f);
    d3p_body_get(nullptr, 0, &x, &y, &a);
    CHECK(x == 0 && y == 0 && d3p_body_create(nullptr, 2, 0, 0, 0) == -1 && d3p_cells_get(nullptr, 0, 0) == -1 && d3p_world_hash(nullptr) == 0, "null handles");
    d3p_cells_tick(nullptr); d3p_world_destroy(nullptr); d3p_cells_destroy(nullptr);
    return finish("c_api");
}
