/* D3 Physics: a plain C interface for other languages and engines (Kinex scripting,
 * D3 Sound's JavaScript, tools). It covers the 2D rigid world and the cell world; the
 * C++ headers remain the full interface. All functions are safe to call with a null
 * handle (they do nothing and return zeros). Units are SI. */
#ifndef D3_PHYSICS_C_API_H
#define D3_PHYSICS_C_API_H

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef struct d3p_world d3p_world;
typedef struct d3p_cells d3p_cells;
typedef struct d3p_cell_bodies d3p_cell_bodies;

/* ---- 2D rigid bodies ---- */
d3p_world* d3p_world_create(float gravity_x, float gravity_y);
void d3p_world_destroy(d3p_world* w);
/* type: 0 static, 1 kinematic, 2 dynamic. Returns the body id. */
int d3p_body_create(d3p_world* w, int type, float x, float y, float angle);
void d3p_body_destroy(d3p_world* w, int body);
int d3p_body_add_box(d3p_world* w, int body, float half_width, float half_height, float density, float friction, float restitution);
int d3p_body_add_circle(d3p_world* w, int body, float radius, float density, float friction, float restitution);
void d3p_world_step(d3p_world* w, float dt);
void d3p_body_get(const d3p_world* w, int body, float* x, float* y, float* angle);
void d3p_body_get_velocity(const d3p_world* w, int body, float* vx, float* vy, float* angular);
void d3p_body_set_velocity(d3p_world* w, int body, float vx, float vy, float angular);
void d3p_body_apply_impulse(d3p_world* w, int body, float ix, float iy, float px, float py);
/* Returns 1 on a hit and fills the outputs (any of them may be null). */
int d3p_world_raycast(const d3p_world* w, float ox, float oy, float dx, float dy, float* hit_x, float* hit_y, float* normal_x, float* normal_y, int* body);
int d3p_world_contact_count(const d3p_world* w);
uint64_t d3p_world_hash(const d3p_world* w);

/* ---- cell world ---- */
d3p_cells* d3p_cells_create(int width, int height, float cell_size);  /* with the standard materials */
void d3p_cells_destroy(d3p_cells* c);
int d3p_cells_material(const d3p_cells* c, const char* name);          /* id or -1 */
void d3p_cells_set(d3p_cells* c, int x, int y, int material);
void d3p_cells_fill(d3p_cells* c, int x0, int y0, int x1, int y1, int material);
int d3p_cells_get(const d3p_cells* c, int x, int y);
float d3p_cells_temperature(const d3p_cells* c, int x, int y);
void d3p_cells_set_temperature(d3p_cells* c, int x, int y, float kelvin);
void d3p_cells_tick(d3p_cells* c);
/* Writes width * height * 4 bytes of RGBA (top row first) into `out`. mode: 0 material, 1 heat, 2 pressure, 3 current. */
void d3p_cells_render(const d3p_cells* c, int mode, uint8_t* out);
uint64_t d3p_cells_hash(const d3p_cells* c);

/* Brush: a disc of `radius` cells. Returns the number of cells set. */
int d3p_cells_paint(d3p_cells* c, int material, int x, int y, int radius);
typedef struct d3p_cell_probe { int material; float temperature_k; float pressure_atm; float humidity; } d3p_cell_probe;
d3p_cell_probe d3p_cells_probe(const d3p_cells* c, int x, int y);  /* material -1 outside the world */
typedef struct d3p_cell_stats {
    long long ticks;
    int cells_by_state[4];   /* gas, liquid, powder, solid */
    double mass_kg_per_m;    /* per metre of depth */
    double heat_j_per_m;
} d3p_cell_stats;
d3p_cell_stats d3p_cells_stats(const d3p_cells* c);
void d3p_cells_step(d3p_cells* c, int ticks);
/* Bits: 1 movement, 2 liquid levels, 4 gas pressure, 8 heat, 16 electricity, 32 phase changes/burning, 64 humidity, 128 contact rules (reactions). */
void d3p_cells_set_phases(d3p_cells* c, unsigned flags);
/* Threads for gas pressure and heat: 0 = all cores, 1 = one (default). The result is the same for any value. */
void d3p_cells_set_threads(d3p_cells* c, int threads);
/* 0 off, 1 light (default, exact), 2 medium, 3 strong, 4 ultra: see CellWorld::setOptimization. */
void d3p_cells_set_optimization(d3p_cells* c, int level);
int d3p_cells_width(const d3p_cells* c);
int d3p_cells_height(const d3p_cells* c);
/* Raw fields, width * height values, row y = 0 (the bottom) first. Valid until the world is destroyed. */
const uint8_t* d3p_cells_materials(const d3p_cells* c);
const float* d3p_cells_temperatures(const d3p_cells* c);
const float* d3p_cells_humidities(const d3p_cells* c);  /* 0..1, how full the pores are */
void d3p_cells_set_humidity(d3p_cells* c, int x, int y, float humidity);
/* Rectangle (inclusive) of cells whose material changed since the last call. Returns 0 if none. */
int d3p_cells_take_dirty(d3p_cells* c, int* x0, int* y0, int* x1, int* y1);
/* Save / load the whole field (binary, little-endian, versioned; a loaded world continues bit for bit).
   d3p_cells_save returns the size needed; it writes only if capacity is enough (pass NULL, 0 to ask the size).
   d3p_cells_load returns 1 on success; on failure the world is unchanged. */
size_t d3p_cells_save(const d3p_cells* c, uint8_t* out, size_t capacity);
int d3p_cells_load(d3p_cells* c, const uint8_t* data, size_t size);
/* Smooth drawing: int8 (dx, dy) per cell, where its content was one tick ago; 0, 0 = did not move. */
const int8_t* d3p_cells_motion(const d3p_cells* c);
/* High zoom: set the rectangle you look at; d3p_cells_events lists cells inside it that changed
   material in the last tick (water -> steam etc.) for decorative particles. Does not change the world.
   Writes up to `capacity` events (x, y, from, to as 4 ints each); returns how many there were. */
void d3p_cells_set_focus(d3p_cells* c, int x0, int y0, int x1, int y1);
int d3p_cells_events(const d3p_cells* c, int* out, int capacity);
/* Everything about one material for drawing. */
typedef struct d3p_material_info {
    int state;              /* 0 gas, 1 liquid, 2 powder, 3 solid */
    uint32_t color;         /* 0xAARRGGBB */
    float density;          /* kg/m^3 */
    int emissive;           /* 1: glows by itself (fire) */
    float glow_from_k;      /* glows red-hot above this temperature (0: never) */
    float opacity;          /* 0..1 for light passing through: gas ~0, liquid ~0.3, powder/solid 1 */
    float porosity;         /* gets darker when wet */
} d3p_material_info;
d3p_material_info d3p_cells_material_info(const d3p_cells* c, int material);
void d3p_cells_set_seed(d3p_cells* c, uint32_t seed);
/* 1 realistic (default): containers burst under pressure, glass cracks from heat shock, batteries overheat
   and burst into fire and gas; 0 simple: none of that (melting, boiling, burning stay). */
void d3p_cells_set_realistic(d3p_cells* c, int on);
int d3p_cells_realistic(const d3p_cells* c);
void d3p_cells_set_pressure(d3p_cells* c, int x, int y, float atm);  /* gas cells only */
/* Bodies on and in the cells: solid and powder cells become static ground of `w`, liquids hold
   bodies up, and bodies take their cells (water and sand are pushed out of them; switch off with
   d3p_cell_bodies_set_displace). (ox, oy): world position of cell (0, 0). Call update after
   d3p_cells_step and before every d3p_world_step. */
/* Destroy cell_bodies before the world and the cells it was made with. */
d3p_cell_bodies* d3p_cell_bodies_create(d3p_world* w, d3p_cells* c, float ox, float oy);
void d3p_cell_bodies_set_displace(d3p_cell_bodies* cb, int on);
void d3p_cell_bodies_update(d3p_cell_bodies* cb);
void d3p_cell_bodies_set_origin(d3p_cell_bodies* cb, float ox, float oy);
void d3p_cell_bodies_set_enabled(d3p_cell_bodies* cb, int enabled);  /* 0: also takes the ground out */
float d3p_cell_bodies_submerged(const d3p_cell_bodies* cb, int body);  /* 0..1 */
void d3p_cell_bodies_destroy(d3p_cell_bodies* cb);                     /* takes the ground out of the world */
/* Directional cells (pumps, conveyors): 0 up, 1 right, 2 down, 3 left. A stroke of a directional
   material faces along the drag (draw right, then up: the corner turns up). */
void d3p_cells_set_direction(d3p_cells* c, int x, int y, int dir);
int d3p_cells_direction(const d3p_cells* c, int x, int y);
void d3p_cells_set_slowness(d3p_cells* c, int x, int y, int slow);   /* carriers move every slow+1 ticks */
int d3p_cells_carried(const d3p_cells* c, int x, int y);              /* material inside a carrier, -1 none */
int d3p_cells_paint_stroke(d3p_cells* c, int material, int x0, int y0, int x1, int y1, int radius);
/* Machines: control channels 0..15 (control rods), energy made by turbines. */
void d3p_cells_set_control(d3p_cells* c, int channel, float value);
double d3p_cells_energy(const d3p_cells* c);
double d3p_cells_power(const d3p_cells* c);
/* Ready-made scenes: id "reactor", "small-reactor". Fills `out` with the size; returns 0 if unknown. */
int d3p_preset_size(const char* id, int* width, int* height);
int d3p_cells_build_preset(d3p_cells* c, const char* id);
/* Palette. */
int d3p_cells_material_count(const d3p_cells* c);
uint32_t d3p_cells_material_color(const d3p_cells* c, int material);  /* 0xAARRGGBB */
const char* d3p_cells_material_name(const d3p_cells* c, int material);
int d3p_cells_material_state(const d3p_cells* c, int material);       /* 0 gas, 1 liquid, 2 powder, 3 solid; -1 unknown */
int d3p_cells_material_hidden(const d3p_cells* c, int material);      /* 1: old, not for the palette */
/* rea-box palette in order (our blocks first). kind: "cell" or "crate"; strings live as long as the library.
   Returns 0 past the end. */
int d3p_palette_count(void);
int d3p_palette_item(int i, const char** id, const char** name_ru, const char** group, const char** kind, const char** material);
int d3p_palette_variant_count(int i);
const char* d3p_palette_variant_ru(int i, int variant);
/* Variants (sieve: 0 liquids and powders, 1 liquids, 2 powders): new cells get the paint variant. */
void d3p_cells_set_paint_variant(d3p_cells* c, int variant);
void d3p_cells_set_variant(d3p_cells* c, int x, int y, int variant);
int d3p_cells_variant(const d3p_cells* c, int x, int y);
int d3p_cells_material_variants(const d3p_cells* c, int material);    /* how many, 0 = none */
/* Taps ("source"): what it pours, -1 = learns from the first touch. */
void d3p_cells_set_source(d3p_cells* c, int x, int y, int material);
int d3p_cells_source(const d3p_cells* c, int x, int y);
/* Batteries are one cell: + on the side it faces (d3p_cells_set_direction), - on the opposite side. */
float d3p_cells_current(const d3p_cells* c, int x, int y);             /* A */
/* Signals (light electrics): wire value 0/1 or bus channels; lamps and lasers lit; switches.
   Lasers face 8 ways (0 up, 1 up-right, 2 right ... 7 up-left). d3p_cells_beams writes x0,y0,x1,y1 per
   beam fired last tick (up to capacity) and returns how many there were. */
int d3p_cells_signal(const d3p_cells* c, int x, int y);
int d3p_cells_lit(const d3p_cells* c, int x, int y);
void d3p_cells_set_switch(d3p_cells* c, int x, int y, int on);
int d3p_cells_switch_on(const d3p_cells* c, int x, int y);
int d3p_cells_beams(const d3p_cells* c, int* out, int capacity);
/* Physical objects made of drawn cells (tools: physics selection, physics properties, hand).
   make_piece takes the solid and powder cells in the rectangle out of the field (returns -1 if none);
   release puts them back where the object is. Props: fixed (0/1), friction, bounce, density_scale,
   gravity_scale. Pose: world position of the body and angle in radians (pause the game while editing).
   Drawing: size in cells, material per cell (-1 empty), world centre of a cell. */
int d3p_cell_bodies_make_piece(d3p_cell_bodies* cb, int x0, int y0, int x1, int y1);
int d3p_cell_bodies_release_piece(d3p_cell_bodies* cb, int piece);
void d3p_cell_bodies_destroy_piece(d3p_cell_bodies* cb, int piece);
/* Save the pieces next to d3p_cells_save (same size convention); load replaces them, 1 on success. */
size_t d3p_cell_bodies_save_pieces(const d3p_cell_bodies* cb, uint8_t* out, size_t capacity);
int d3p_cell_bodies_load_pieces(d3p_cell_bodies* cb, const uint8_t* data, size_t size);   /* the object and its cells are gone; never destroy a piece body with d3p_body_destroy */
int d3p_cell_bodies_piece_at(const d3p_cell_bodies* cb, float wx, float wy);
int d3p_cell_bodies_piece_body(const d3p_cell_bodies* cb, int piece);
void d3p_cell_bodies_set_piece_props(d3p_cell_bodies* cb, int piece, int fixed, float friction, float bounce, float density_scale, float gravity_scale);
void d3p_cell_bodies_set_piece_pose(d3p_cell_bodies* cb, int piece, float wx, float wy, float angle);
int d3p_cell_bodies_piece_size(const d3p_cell_bodies* cb, int piece, int* w, int* h);
int d3p_cell_bodies_piece_material(const d3p_cell_bodies* cb, int piece, int cx, int cy);
void d3p_cell_bodies_piece_cell_center(const d3p_cell_bodies* cb, int piece, int cx, int cy, float* wx, float* wy);
int d3p_cell_bodies_grab(d3p_cell_bodies* cb, float wx, float wy);   /* hand: 1 if a piece was under the finger */
void d3p_cell_bodies_drag_to(d3p_cell_bodies* cb, float wx, float wy);
void d3p_cell_bodies_let_go(d3p_cell_bodies* cb);
/* A physical crate of cells (iron is pulled by electromagnets); returns the body. */
int d3p_cell_bodies_add_crate(d3p_cell_bodies* cb, int x, int y, int w, int h, int material);

#ifdef __cplusplus
}
#endif
#endif
