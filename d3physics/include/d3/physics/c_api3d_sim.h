/* D3 Physics: a plain C interface to a whole 3D simulation: the world of c_api3d.h together with
 * vehicles, characters, things that break, water, particles, cloth, fire and light.
 *
 * d3p3_sim_world() gives the world inside; every d3p3_ function works on it, except that it is
 * stepped, copied and destroyed with the simulation. The rules of c_api3d.h hold here too.
 * A part (water, air, light ...) is made by its ..._make() or its first use and costs nothing before.
 * Lists: `out` may be null; the answer is how many there are, at most `capacity` are written. */
#ifndef D3_PHYSICS_C_API3D_SIM_H
#define D3_PHYSICS_C_API3D_SIM_H

#include "d3/physics/c_api3d.h"

#ifdef __cplusplus
extern "C" {
#endif

typedef struct d3p3_sim d3p3_sim;

/* ---- the whole ---- */
/* threads: 0 = all cores. adaptive: 1 lets a slow device lower the quality; then two devices may differ. */
d3p3_sim* d3p3_sim_create(int threads, int adaptive);
void d3p3_sim_destroy(d3p3_sim* s);
d3p3_sim* d3p3_sim_copy(const d3p3_sim* s);             /* everything but the light; for rollback and saves */
d3p3_world* d3p3_sim_world(d3p3_sim* s);                /* belongs to the simulation: do not destroy */
void d3p3_sim_step(d3p3_sim* s, float dt);
int d3p3_sim_update(d3p3_sim* s, float seconds);        /* real time in, fixed steps of 1/60 s out: how many */
float d3p3_sim_alpha(const d3p3_sim* s);                /* 0..1: how far the picture is between the last two steps */
uint64_t d3p3_sim_hash(const d3p3_sim* s);
size_t d3p3_sim_memory(const d3p3_sim* s);              /* bytes */
void d3p3_sim_set_viewer(d3p3_sim* s, d3p3_pos p);      /* light is best around it */
void d3p3_sim_explode(d3p3_sim* s, d3p3_pos center, double joules);   /* 4.6e6: 1 kg of TNT */
int d3p3_sim_rung(const d3p3_sim* s);                   /* 0: full quality .. 9: a very weak phone */
void d3p3_sim_set_rung(d3p3_sim* s, int rung);          /* for games over a network: give all the same */
/* 0 rigid bodies, vehicles and characters, 1 debris, 2 spray, 3 water, 4 particles, 5 light, 6 air, 7 cloth; -1 all: ms of the last step */
float d3p3_sim_ms(const d3p3_sim* s, int part);
/* Settings of all parts by name: "world/gravity/y", "water/quality" ... Answers as d3p3_world_set. */
int d3p3_sim_set(d3p3_sim* s, const char* name, double value);
double d3p3_sim_get(d3p3_sim* s, const char* name);

/* ---- vehicles: moved by the step ---- */
enum { D3P3_ARCADE, D3P3_DRIFT, D3P3_RALLY, D3P3_TRUCK, D3P3_REALISTIC, D3P3_TANK, D3P3_MOTORCYCLE };
typedef struct d3p3_vehicle_input { float throttle, brake, steer, handbrake, nitro, pitch, roll, yaw; } d3p3_vehicle_input;  /* 0..1; steer, pitch, roll, yaw -1..1 */
typedef struct d3p3_vehicle_state {
    int body, gear, wheels_on_ground;
    float speed, rpm, engine_load, drift_angle, air_time, landing, nitro;
    float air_share;   /* of the air at the car that is the slipstream of others, 0..1 */
} d3p3_vehicle_state;
/* The car in the air, areas in m^2; see AeroDef in d3/vehicle.h. side 0: no side force. */
typedef struct d3p3_vehicle_aero { float drag, lift_front, lift_rear, air_density, side, side_point, side_height, tow_drag, dirty_front; } d3p3_vehicle_aero;
typedef struct d3p3_wheel { d3p3_pos position; d3p3_quat rotation; float radius, width, skid; int grounded; } d3p3_wheel;  /* axle along X */
int d3p3_vehicle_create(d3p3_sim* s, int preset, d3p3_pos position, d3p3_quat rotation);
void d3p3_vehicle_destroy(d3p3_sim* s, int vehicle);
void d3p3_vehicle_drive(d3p3_sim* s, int vehicle, const d3p3_vehicle_input* input);
int d3p3_vehicle_read(const d3p3_sim* s, int vehicle, d3p3_vehicle_state* out);   /* 0: no such vehicle */
int d3p3_vehicle_wheels(const d3p3_sim* s, int vehicle, d3p3_wheel* out, int capacity);
int d3p3_vehicle_aero_get(const d3p3_sim* s, int vehicle, d3p3_vehicle_aero* out);   /* 0: no such vehicle */
void d3p3_vehicle_aero_set(d3p3_sim* s, int vehicle, const d3p3_vehicle_aero* aero);
void d3p3_vehicle_aero_yaw(int preset, d3p3_vehicle_aero* out);   /* the preset's numbers with a side force */

/* ---- characters: moved by the step ---- */
typedef struct d3p3_character_state { d3p3_pos feet; d3p3_vec velocity, ground_normal; int grounded, ground_body, crouching; float eye_height, air_time; } d3p3_character_state;
int d3p3_character_create(d3p3_sim* s, d3p3_pos feet, float radius, float height);  /* 0: usual size */
void d3p3_character_destroy(d3p3_sim* s, int character);
void d3p3_character_move(d3p3_sim* s, int character, d3p3_vec direction, int jump, int sprint, int crouch);  /* length 0..1 */
void d3p3_character_teleport(d3p3_sim* s, int character, d3p3_pos feet);
int d3p3_character_read(const d3p3_sim* s, int character, d3p3_character_state* out);

/* ---- things that break ---- */
enum { D3P3_GLASS, D3P3_CONCRETE, D3P3_REINFORCED, D3P3_STONE, D3P3_BRICK, D3P3_MORTAR, D3P3_WOOD, D3P3_CERAMIC, D3P3_METAL, D3P3_ICE };
int d3p3_breakable(d3p3_sim* s, int body, int material);     /* 1: done */
int d3p3_brick_wall(d3p3_sim* s, d3p3_pos bottom, d3p3_quat rotation, float width, float height, d3p3_vec brick_half);  /* a static body */
int d3p3_shatter(d3p3_sim* s, int body, d3p3_pos point, d3p3_vec direction, int pieces, int* out, int capacity);  /* the new bodies */
typedef struct d3p3_crack { int body, material, pieces, bonds; d3p3_vec point, normal; float energy, area; } d3p3_crack;
int d3p3_cracks(const d3p3_sim* s, d3p3_crack* out, int capacity);   /* of the last step */

/* ---- lakes and seas ---- */
int d3p3_water_make(d3p3_sim* s, d3p3_pos middle, int nx, int nz, float cell, int sea);  /* 0: there is one already. sea 1: goes on for ever */
void d3p3_water_size(const d3p3_sim* s, int* nx, int* nz, float* cell);
void d3p3_water_ground(d3p3_sim* s, const float* heights);           /* nx * nz world heights, row z first */
void d3p3_water_ground_from_world(d3p3_sim* s, double top, double bottom, double otherwise);
void d3p3_water_fill(d3p3_sim* s, double level);
void d3p3_water_fill_lake(d3p3_sim* s, double x, double z, double level);
void d3p3_water_wind(d3p3_sim* s, float speed, float direction_rad, int waves);   /* sea waves */
int d3p3_water_source(d3p3_sim* s, d3p3_pos center, float radius, float cubic_metres_per_second);
typedef struct d3p3_water_sample { int wet; double surface; float depth; d3p3_vec normal, velocity; } d3p3_water_sample;
d3p3_water_sample d3p3_water_at(const d3p3_sim* s, double x, double z);
int d3p3_water_heights(const d3p3_sim* s, float* out, int capacity);  /* above the height of `middle` */
/* Bubbles, foam and wet ground, for pictures; off at first, "water/air/on" is the same switch. 3 floats per cell: m^3 of air
   under a square metre, cover of foam 0..1, wetness of the ground 0..1. Returns how many floats, 0 while it is off. */
void d3p3_water_air(d3p3_sim* s, int on);
int d3p3_water_look(const d3p3_sim* s, float* out, int capacity);
void d3p3_water_add_air(d3p3_sim* s, double x, double z, float radius, float cubic_metres);
/* a wheel in the water for the next dt seconds; hub 3, axle 3 (unit, left), velocity 3; force_out 3 (N, may be null). See WaterSurface::addWheel. */
void d3p3_water_add_wheel(d3p3_sim* s, const double* hub, const float* axle, float radius, float width, float spin, const float* velocity, float dt, float* force_out);
int d3p3_water_drops(const d3p3_sim* s, float* xyzr, int capacity);   /* 4 floats each */
/* The same with all a picture needs; see SprayDrop in water3d.h. Volumes are whole units of d3p3_water_unit() m^3, so that none gets
 * lost. Living drops, sheets, breaking waves and bow waves are switched by name: "water/drops/live", "water/drops/cohesion",
 * "water/break/on", "water/break/throw", "water/bodies/bowWave", "water/splash/bowSpray" ... */
typedef struct d3p3_water_drop {
    d3p3_pos position; d3p3_vec velocity; float radius; int units;
    float air; int mist;                        /* 0..1 white by bubbles; 1: a puff of fine droplets */
    float span; d3p3_vec wide, along; float torn;  /* span > 0: a piece of a sheet; torn 0 whole .. 1 drops */
    float fine, spread;                         /* fine > 0: a cloud of droplets of this radius, within `spread` m */
} d3p3_water_drop;
int d3p3_water_spray(const d3p3_sim* s, d3p3_water_drop* out, int capacity);
double d3p3_water_unit(const d3p3_sim* s);
int d3p3_water_add_drop(d3p3_sim* s, d3p3_pos p, d3p3_vec velocity, int units);   /* new water. 0: too many drops, it went into the grid below */
/* What breaking waves threw forward in the last step; it becomes drops in the next one unless it is taken. Who takes it owes its
 * units: bring them back with d3p3_water_add_drop. take 1: takes all, but only if all fit. Returns how many there are. */
typedef struct d3p3_water_crest { d3p3_pos position; d3p3_vec velocity; int units; float width; } d3p3_water_crest;
int d3p3_water_crests(d3p3_sim* s, d3p3_water_crest* out, int capacity, int take);
/* What of the moving bodies stood in the columns of the grid; heights above that of `middle`, share 0..1 of the cell */
typedef struct d3p3_water_hull { int i, j; float bottom, top, share; d3p3_vec velocity; int body; } d3p3_water_hull;
int d3p3_water_hulls(const d3p3_sim* s, d3p3_water_hull* out, int capacity);
float d3p3_water_submerged(const d3p3_sim* s, int body);              /* 0..1 */
/* ---- vessels: hollows of bodies that keep water of their own (a truck bed, a boat, a flooding cabin). See VesselDef in d3/water3d.h.
 * centre and half: the hollow in the body frame, y up. rim: height of the wall above the floor on -x, +x, -z, +z, m; negative: as high
 * as the hollow. enclosed 1: the body's solid shapes fill this place already, water comes and goes through leaks only. A leak with
 * area 0 is none; width: of a level slit, for pictures. */
typedef struct d3p3_water_leak { d3p3_vec at; float area, width; } d3p3_water_leak;
typedef struct d3p3_water_vessel_def { int body; d3p3_vec centre, half; float floor_x, floor_z, rim[4]; int enclosed; d3p3_water_leak leaks[4]; } d3p3_water_vessel_def;
d3p3_water_vessel_def d3p3_water_vessel_def_default(void);           /* body -1, 1 x 1 x 1 m, open, no leaks */
int d3p3_water_vessel_add(d3p3_sim* s, const d3p3_water_vessel_def* def);   /* its number; -1: no water, no such body, or no hollow */
void d3p3_water_vessel_remove(d3p3_sim* s, int vessel);              /* its water goes where it stands */
/* held: the zone of liquid moves its water now. units of d3p3_water_unit() m^3. surface: a point of the water plane, normal its normal.
 * force, torque: of the water on the body in the last step, N and N*m about the centre of mass. */
typedef struct d3p3_water_vessel { int held; long long units; float volume, capacity; d3p3_pos centre; d3p3_quat rotation; d3p3_pos surface; d3p3_vec normal; float foam; d3p3_vec force, torque; } d3p3_water_vessel;
int d3p3_water_vessel_slots(const d3p3_sim* s);                      /* numbers run below this */
int d3p3_water_vessel_read(const d3p3_sim* s, int vessel, d3p3_water_vessel* out);  /* 0: no vessel of that number */
long long d3p3_water_vessel_give(d3p3_sim* s, int vessel, long long units);  /* new water into it: what fitted */
long long d3p3_water_vessel_take(d3p3_sim* s, int vessel, long long units);  /* what was taken; it leaves the water's account */

/* ---- water on bodies, for pictures (d3/physics/d3/wet3d.h): a map of film and drops on the faces of a box in the body's
   frame. Bodies do not feel it. Off until a body asks. At most 8. */
int d3p3_wet_add(d3p3_sim* s, int body, d3p3_vec centre, d3p3_vec half);     /* -1: none */
void d3p3_wet_remove(d3p3_sim* s, int wet);
void d3p3_wet_rain(d3p3_sim* s, int wet, float metres);                      /* this much water falls on what looks up */
/* 6 * 16 * 8 = 768 bytes each, faces +x -x +y -y +z -z: film (255: 0.2 mm), drops (255: 0.1 mm). Returns 768, 0: no such map */
int d3p3_wet_copy(const d3p3_sim* s, int wet, unsigned char* film, unsigned char* drops);
double d3p3_wet_held(const d3p3_sim* s);                                     /* m^3 on all bodies */

/* ---- a zone of real liquid in that water: waves that overturn, sheets, splashes around a body. See WaterZoneDef in d3/simulation.h.
   Off by default. It comes and goes by itself: with the water under it, and with the quality. */
typedef struct d3p3_water_zone_def {
    int body;                               /* it follows this one; -1: it stays at x, z */
    double x, z;
    float size_x, height, size_z, cell;     /* m */
    int every;                              /* 2: the liquid steps every second time, half the work per step */
    float quality, fade;                    /* below this share of the water's quality it goes; s to come and go */
} d3p3_water_zone_def;
d3p3_water_zone_def d3p3_water_zone_def_default(void);   /* 5 x 2.5 x 5 m, cells of 12.5 cm, every 2 */
int d3p3_water_zone(d3p3_sim* s, const d3p3_water_zone_def* def);     /* 1: done. 0: no water, or nonsense. null: removes it */
/* ms of the last step of the liquid: sorting, to the grid, bodies, pressure, to the particles; zone: all of it, with the height field */
typedef struct d3p3_water_zone_state { int present, particles, cells_x, cells_y, cells_z; double x0, z0, x1, z1; float ms_sort, ms_to_grid, ms_bodies, ms_pressure, ms_to_particles, ms_zone; } d3p3_water_zone_state;
int d3p3_water_zone_read(const d3p3_sim* s, d3p3_water_zone_state* out);  /* 1: it is there. Between x0, z0 and x1, z1 the mesh is drawn, not the heights */
/* The surface, made anew at every call. 10 floats per vertex: place from `origin` 3, normal 3, velocity 3 in m/s, m of water behind it;
   triangles counter-clockwise from the air. Returns the number of indices; the arrays live until the next call or the end of the simulation. */
int d3p3_water_zone_mesh(d3p3_sim* s, const float** vertices, int* vertex_count, const unsigned** indices, d3p3_pos* origin);

/* ---- matter of particles ---- */
enum { D3P3_WATER, D3P3_HONEY, D3P3_MUD, D3P3_SAND, D3P3_SNOW, D3P3_JELLY };
int d3p3_particles_make(d3p3_sim* s, d3p3_pos origin, float spacing, int max_particles);  /* 0: made already */
int d3p3_particles_box(d3p3_sim* s, d3p3_pos lo, d3p3_pos hi, int matter);                /* how many were added */
int d3p3_particles_ball(d3p3_sim* s, d3p3_pos center, float radius, int matter, d3p3_vec velocity);
int d3p3_particles_source(d3p3_sim* s, d3p3_pos center, d3p3_vec direction, float radius, float speed, int matter);
int d3p3_particles_read(const d3p3_sim* s, float* xyz, uint8_t* matter, int capacity);    /* relative to origin */

/* ---- cloth, ropes, jelly ---- */
int d3p3_cloth(d3p3_sim* s, d3p3_pos middle, d3p3_quat rotation, int nx, int ny, float width, float height, float density, float tear_force);  /* kg/m^2; N/m, 0: never */
int d3p3_rope(d3p3_sim* s, d3p3_pos a, d3p3_pos b, int segments, float radius, float break_force);   /* N, 0: never */
int d3p3_soft_box(d3p3_sim* s, d3p3_pos middle, d3p3_quat rotation, d3p3_vec half, int cells, float density, float young);  /* cells: along the longest side */
void d3p3_soft_destroy(d3p3_sim* s, int object);
void d3p3_soft_pin(d3p3_sim* s, int object, int vertex, int body);    /* body -1: to the world */
void d3p3_soft_unpin(d3p3_sim* s, int object, int vertex);
void d3p3_soft_wind(d3p3_sim* s, d3p3_vec wind);
int d3p3_soft_read(const d3p3_sim* s, int object, float* xyz, float* normals, int capacity, d3p3_pos* origin);  /* vertices, relative to origin; normals: zero for ropes */
int d3p3_soft_indices(const d3p3_sim* s, int object, uint32_t* out, int capacity);  /* 3 per triangle, ropes 2 per piece */

/* ---- air, heat, smoke, fire ---- */
int d3p3_air_make(d3p3_sim* s, float cell, int max_bricks);           /* m; about 50 KB per brick. 0: made already */
int d3p3_air_gas(d3p3_sim* s, d3p3_pos p, float radius, const char* substance, double moles);  /* "CH4"; 0: unknown */
void d3p3_air_heat(d3p3_sim* s, d3p3_pos p, float radius, double joules);
void d3p3_air_ignite(d3p3_sim* s, d3p3_pos p, float radius);
void d3p3_air_spray(d3p3_sim* s, d3p3_pos p, float radius, double kilograms);  /* water on a fire */
void d3p3_air_wind(d3p3_sim* s, d3p3_vec wind);
typedef struct d3p3_air_sample { d3p3_vec velocity; float temperature, overpressure, oxygen, smoke, flame; } d3p3_air_sample;  /* K, Pa, share, 1/m, W/m^3 */
d3p3_air_sample d3p3_air_at(const d3p3_sim* s, d3p3_pos p);
int d3p3_fires(const d3p3_sim* s, float* xyz_watt_kelvin_radius, int capacity);  /* 6 floats each: to draw flames */

/* ---- light and sound paths ---- */
void d3p3_light_sun(d3p3_sim* s, d3p3_vec direction, float r, float g, float b, float heat);  /* W/m^2; clear noon 145 145 135 500 */
void d3p3_light_sky(d3p3_sim* s, float r, float g, float b);                                /* W/m^2/sr */
int d3p3_light_lamp(d3p3_sim* s, d3p3_pos p, float r, float g, float b, float range);        /* W/sr */
void d3p3_light_remove_lamp(d3p3_sim* s, int lamp);
void d3p3_light_at(const d3p3_sim* s, d3p3_pos p, d3p3_vec normal, float rgbh[4]);           /* W/m^2 */
float d3p3_light_lux(const d3p3_sim* s, d3p3_pos p);                                        /* how well one is seen there */
void d3p3_sound_listener(d3p3_sim* s, d3p3_pos p, int body);
/* Gains of energy in seven octave bands 125 Hz .. 8 kHz, 1 = at 1 m in the open. Returns the delay in s. */
float d3p3_sound_path(const d3p3_sim* s, d3p3_pos source, float direct[7], float around[7], float reverb[7]);

#ifdef __cplusplus
}
#endif
#endif
