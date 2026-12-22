/* D3 Physics: a plain C interface to the 3D world, for other languages and engines
 * (JavaScript through WebAssembly, Kinex, C#, Python). The C++ headers remain the full interface.
 *
 * Rules: SI units, Y up, quaternions x y z w. Bodies, shapes and joints are numbers; -1 means
 * "none" or "could not be made". Old numbers, null handles and nonsense arguments are harmless:
 * the call does nothing or answers zeros. Fill a definition with its ..._default() function first,
 * so that a newer library with more fields keeps working after a recompile.
 * One world must not be used from two threads at once; different worlds may. */
#ifndef D3_PHYSICS_C_API3D_H
#define D3_PHYSICS_C_API3D_H

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef struct d3p3_world d3p3_world;
typedef struct d3p3_geometry d3p3_geometry;  /* a hull, mesh, height field or block world; may be shared by many shapes */
typedef struct d3p3_vec { float x, y, z; } d3p3_vec;
typedef struct d3p3_pos { double x, y, z; } d3p3_pos;
typedef struct d3p3_quat { float x, y, z, w; } d3p3_quat;

/* ---- world ---- */
d3p3_world* d3p3_world_create(void);                     /* gravity 0 -9.81 0, one thread */
void d3p3_world_destroy(d3p3_world* w);
d3p3_world* d3p3_world_copy(const d3p3_world* w);        /* a snapshot: continues exactly like the original; one thread */
void d3p3_world_set_threads(d3p3_world* w, int threads); /* 0 = all cores; the result is the same with any number */
void d3p3_world_step(d3p3_world* w, float dt);
uint64_t d3p3_world_hash(const d3p3_world* w);
size_t d3p3_world_memory(const d3p3_world* w);           /* bytes */
/* Every parameter and measurement by name: "gravity/y", "substeps", "groundPlane", "stats/awake" ...
   set returns 0 done, 1 no such name, 2 read-only, 3 out of range. */
int d3p3_world_set(d3p3_world* w, const char* name, double value);
double d3p3_world_get(const d3p3_world* w, const char* name);   /* 0 if there is no such name */
int d3p3_world_param_count(const d3p3_world* w);
/* The strings live as long as the world. Any output may be null. Returns 0 past the end. */
int d3p3_world_param(const d3p3_world* w, int i, const char** name, const char** units, const char** description, double* min, double* max, double* def);

/* ---- geometry: release it any time, shapes keep what they use ---- */
d3p3_geometry* d3p3_hull(const float* xyz, int count, int max_vertices);           /* convex hull of points; max_vertices up to 64 */
d3p3_geometry* d3p3_cylinder(float radius, float half_height, int sides);          /* along Y */
d3p3_geometry* d3p3_cone(float radius, float height, int sides);
/* Counter-clockwise triangles seen from outside. materials: one byte per triangle or null. */
d3p3_geometry* d3p3_mesh(const float* xyz, int vertex_count, const uint32_t* indices, int triangle_count, const uint8_t* materials);
/* nx * nz heights, row z first, centred. materials: (nx-1)*(nz-1) bytes, 255 = a hole, or null. */
d3p3_geometry* d3p3_height_field(int nx, int nz, float cell, const float* heights, const uint8_t* materials);
/* Blocks: x + nx * (y + ny * z), 0 = empty; the corner of block 0 0 0 is the origin. */
d3p3_geometry* d3p3_voxels(int nx, int ny, int nz, float cell, const uint8_t* blocks);
void d3p3_geometry_release(d3p3_geometry* g);

/* ---- bodies ---- */
enum { D3P3_STATIC = 0, D3P3_KINEMATIC = 1, D3P3_DYNAMIC = 2 };
typedef struct d3p3_body_def {
    int type;
    d3p3_pos position;
    d3p3_quat rotation;
    d3p3_vec velocity, spin;          /* m/s, rad/s */
    float gravity_scale, linear_damping, angular_damping;
    int allow_sleep;
    int bullet;                       /* 1: swept against moving bodies too */
    int lock_linear, lock_angular;    /* bits 1, 2, 4: world x, y, z */
    uint64_t user;
} d3p3_body_def;
d3p3_body_def d3p3_body_def_default(void);     /* dynamic, at the origin */
int d3p3_body_create(d3p3_world* w, const d3p3_body_def* def);  /* without a shape */
void d3p3_body_destroy(d3p3_world* w, int body);
int d3p3_body_alive(const d3p3_world* w, int body);
int d3p3_body_count(const d3p3_world* w);
int d3p3_bodies(const d3p3_world* w, int* out, int capacity);   /* returns how many there are */

typedef struct d3p3_shape_def {
    d3p3_vec position;                /* relative to the body */
    d3p3_quat rotation;
    float density, friction, restitution, rolling_resistance;
    d3p3_vec surface_velocity;        /* a conveyor belt */
    int sensor;                       /* 1: reports, pushes nobody */
    int material;                     /* 0..255, your own table */
    uint32_t category, mask;          /* collide if each category is in the other's mask */
    int32_t group;                    /* shared and not 0: positive always, negative never */
} d3p3_shape_def;
d3p3_shape_def d3p3_shape_def_default(void);
/* def may be null for the defaults. Each returns the shape. */
int d3p3_add_sphere(d3p3_world* w, int body, const d3p3_shape_def* def, float radius);
int d3p3_add_box(d3p3_world* w, int body, const d3p3_shape_def* def, float half_x, float half_y, float half_z);
int d3p3_add_capsule(d3p3_world* w, int body, const d3p3_shape_def* def, float half_height, float radius);  /* along Y */
int d3p3_add_plane(d3p3_world* w, int body, const d3p3_shape_def* def, float nx, float ny, float nz);         /* static bodies */
int d3p3_add_geometry(d3p3_world* w, int body, const d3p3_shape_def* def, const d3p3_geometry* g);
typedef struct d3p3_shape_view {      /* for drawing */
    int kind;                         /* 0 sphere, 1 box, 2 capsule (along Y), 3 hull, 4 mesh, 5 height field, 6 blocks, 7 plane; -1: no such shape */
    int body;
    d3p3_vec position;                /* in the frame of the body */
    d3p3_quat rotation;
    d3p3_vec half;                    /* box; capsule: half.y without the caps */
    float radius;
    d3p3_vec normal;                  /* plane */
    int material, sensor;
} d3p3_shape_view;
d3p3_shape_view d3p3_shape_get(const d3p3_world* w, int shape);
int d3p3_shapes(const d3p3_world* w, int body, int* out, int capacity);   /* returns how many the body has */
void d3p3_shape_destroy(d3p3_world* w, int shape);
int d3p3_shape_body(const d3p3_world* w, int shape);
void d3p3_shape_set_surface(d3p3_world* w, int shape, float friction, float restitution);
void d3p3_shape_set_velocity(d3p3_world* w, int shape, d3p3_vec v);
void d3p3_shape_set_filter(d3p3_world* w, int shape, uint32_t category, uint32_t mask, int32_t group);
void d3p3_shape_set_voxel(d3p3_world* w, int shape, int x, int y, int z, int material);

/* ---- state ---- */
d3p3_pos d3p3_position(const d3p3_world* w, int body);
d3p3_quat d3p3_rotation(const d3p3_world* w, int body);
d3p3_vec d3p3_velocity(const d3p3_world* w, int body);
d3p3_vec d3p3_spin(const d3p3_world* w, int body);
float d3p3_mass(const d3p3_world* w, int body);
uint64_t d3p3_user(const d3p3_world* w, int body);
int d3p3_awake(const d3p3_world* w, int body);
/* The fast way to draw: 7 floats per body (x y z relative to the origin, quaternion x y z w).
   Pass the camera as the origin and far places stay exact. Dead bodies give a zero quaternion. */
void d3p3_poses(const d3p3_world* w, const int* bodies, int count, d3p3_pos origin, float* out);
void d3p3_set_pose(d3p3_world* w, int body, d3p3_pos position, d3p3_quat rotation);            /* teleport */
void d3p3_move_to(d3p3_world* w, int body, d3p3_pos position, d3p3_quat rotation, float dt);   /* kinematic: be there after dt */
void d3p3_set_velocity(d3p3_world* w, int body, d3p3_vec velocity);
void d3p3_set_spin(d3p3_world* w, int body, d3p3_vec spin);
void d3p3_set_type(d3p3_world* w, int body, int type);
void d3p3_set_mass(d3p3_world* w, int body, float kg);
void d3p3_wake(d3p3_world* w, int body);
void d3p3_sleep(d3p3_world* w, int body);
void d3p3_force(d3p3_world* w, int body, d3p3_vec newton);                       /* at the centre of mass, for the next step */
void d3p3_force_at(d3p3_world* w, int body, d3p3_vec newton, d3p3_pos point);
void d3p3_torque(d3p3_world* w, int body, d3p3_vec newton_metre);
void d3p3_impulse_at(d3p3_world* w, int body, d3p3_vec newton_second, d3p3_pos point);
void d3p3_explode(d3p3_world* w, d3p3_pos center, float radius, float impulse);  /* N*s per m^2 at the centre */

/* ---- joints: A is mounted on B or on the world (-1); motion is that of A seen from B ---- */
enum { D3P3_BALL = 0, D3P3_HINGE, D3P3_WELD, D3P3_DISTANCE, D3P3_SLIDER, D3P3_WHEEL, D3P3_MOTOR };
typedef struct d3p3_joint_def {
    int type, body_a, body_b;
    d3p3_pos anchor_a, anchor_b;      /* world space; all but D3P3_DISTANCE use anchor_a for both */
    d3p3_vec axis, axis2;             /* world space; axis2: what a wheel spins about */
    int collide_connected;
    int limit; float lower, upper;    /* rad or m */
    int motor; float motor_speed, motor_force;
    float spring_hertz, spring_damping, spring_target;
    float cone_angle;                 /* ball; < 0: free */
    int twist_limit; float twist_lower, twist_upper;
    float length; int rope;           /* distance; length < 0: as it is now */
    float max_force, max_torque;      /* motor joint */
    float break_force, break_torque;
} d3p3_joint_def;
d3p3_joint_def d3p3_joint_def_default(void);
int d3p3_joint_create(d3p3_world* w, const d3p3_joint_def* def);
void d3p3_joint_destroy(d3p3_world* w, int joint);
int d3p3_joint_alive(const d3p3_world* w, int joint);
float d3p3_joint_position(const d3p3_world* w, int joint);   /* rad or m */
float d3p3_joint_force(const d3p3_world* w, int joint);      /* N */
float d3p3_joint_torque(const d3p3_world* w, int joint);     /* N*m */
void d3p3_joint_set_motor(d3p3_world* w, int joint, int on, float speed, float force);
void d3p3_joint_set_limit(d3p3_world* w, int joint, int on, float lower, float upper);
void d3p3_joint_set_spring(d3p3_world* w, int joint, float hertz, float damping, float target);
void d3p3_joint_set_target(d3p3_world* w, int joint, d3p3_pos position, d3p3_quat rotation);  /* motor joint: a hand */
void d3p3_joint_set_steer(d3p3_world* w, int joint, float angle);                             /* wheel */

/* ---- questions ---- */
typedef struct d3p3_hit { int hit, body, shape, triangle, material; float fraction; d3p3_vec point, normal; } d3p3_hit;
d3p3_hit d3p3_raycast(const d3p3_world* w, d3p3_pos origin, d3p3_vec translation, uint32_t mask, int ignore_body);  /* ignore_body -2: nobody */
d3p3_hit d3p3_sweep_sphere(const d3p3_world* w, d3p3_pos origin, float radius, d3p3_vec translation, uint32_t mask, int ignore_body);
int d3p3_overlap_sphere(const d3p3_world* w, d3p3_pos center, float radius, uint32_t mask, int* out, int capacity);  /* returns how many there are */

/* ---- what happened in the last step; each returns how many there were and writes up to capacity ---- */
typedef struct d3p3_touch { int body_a, body_b, shape_a, shape_b; } d3p3_touch;          /* body -1: the ground plane */
typedef struct d3p3_impact { int body_a, body_b, shape_a, shape_b, material_a, material_b; d3p3_vec point, normal; float speed, impulse; } d3p3_impact;
typedef struct d3p3_sense { int sensor_body, sensor_shape, body, shape, entered; } d3p3_sense;
int d3p3_touch_begins(const d3p3_world* w, d3p3_touch* out, int capacity);
int d3p3_touch_ends(const d3p3_world* w, d3p3_touch* out, int capacity);
int d3p3_impacts(const d3p3_world* w, d3p3_impact* out, int capacity);
int d3p3_senses(const d3p3_world* w, d3p3_sense* out, int capacity);
int d3p3_joint_breaks(const d3p3_world* w, int* out, int capacity);
/* The on-board computer: why two bodies do or do not touch, in words. Returns the length of the text;
   writes at most capacity bytes with a closing zero. */
size_t d3p3_explain(const d3p3_world* w, int body_a, int body_b, char* out, size_t capacity);

#ifdef __cplusplus
}
#endif
#endif
