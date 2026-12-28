/* D3 Physics: a plain C interface to HotGas (d3/physics/d3/hotgas.h): fireballs, smoke, dust, flames and
 * the front of a blast, as moving parcels. Same rules as c_api3d.h: SI units, Y up, temperatures in
 * kelvin; null handles and nonsense arguments are harmless. It reads nothing from a d3p3_world and
 * changes nothing in one.
 *
 * Records are floats only; `out` receives at most max_records of them and the answer is how many were
 * written. The fields, in order:
 *   puff  (20): x y z radius[m], vx vy vz[m/s] temperature[K], extinction[1/m] flame[0..1] sunLight[0..1]
 *               age[s], seed[0..1] kind(0 fireball, 1 smoke, 2 dust) fade[0..1] stretch, soil[0..1] mist[0..1] spare spare
 *   flame (12): x y z diameter[m], power[W] height[m] puffHz phase[0..1], windX windZ[m/s] seed blue(0 or 1)
 *   light  (8): x y z radius[m], power[W, radiated] temperature[K] spare spare
 *   shock  (12): x y z radius[m], overpressure[Pa] age[s] thickness[m] density(rho2/rho1 - 1),
 *               fog of damp air: inner outer[m] cover[0..1], flash[0..1] */
#ifndef D3_PHYSICS_C_API3D_HOT_H
#define D3_PHYSICS_C_API3D_HOT_H

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef struct d3p3_hot d3p3_hot;
typedef struct d3p3_hot_params {
    int max_puffs, max_flames, max_blasts;
    float ambient;                    /* K */
    float pressure;                   /* Pa */
    float wind[3];                    /* m/s */
    float sun[3];                     /* towards the sun */
    uint64_t seed;
    float (*ground)(void* user, double x, double z);  /* height of the ground, m; null: 0 */
    void* user;
} d3p3_hot_params;

enum { D3P3_HOT_PUFF_FLOATS = 20, D3P3_HOT_FLAME_FLOATS = 12, D3P3_HOT_LIGHT_FLOATS = 8, D3P3_HOT_SHOCK_FLOATS = 12 };

d3p3_hot_params d3p3_hot_params_default(void);
d3p3_hot* d3p3_hot_create(const d3p3_hot_params* params);  /* null: the defaults; all memory is taken here */
void d3p3_hot_destroy(d3p3_hot* h);
/* fuel_kg: hydrocarbon that burns in the fireball; charge_kg: TNT equivalent of the front */
void d3p3_hot_blast(d3p3_hot* h, const double pos[3], float fuel_kg, float charge_kg);
/* Add or update the burner with this key (below 2^31); power W, 0 removes it. gas: 1 for a gas flame. */
void d3p3_hot_burner(d3p3_hot* h, uint32_t key, const double pos[3], float diameter, float power, int gas);
void d3p3_hot_step(d3p3_hot* h, float dt);                  /* a fixed dt */
void d3p3_hot_set_budget(d3p3_hot* h, int puffs);           /* at most max_puffs */
int d3p3_hot_puffs(const d3p3_hot* h, float* out, int max_records);
int d3p3_hot_flames(const d3p3_hot* h, float* out, int max_records);
int d3p3_hot_lights(const d3p3_hot* h, float* out, int max_records);   /* at most 4, strongest first */
int d3p3_hot_shocks(const d3p3_hot* h, float* out, int max_records);
uint64_t d3p3_hot_hash(const d3p3_hot* h);

#ifdef __cplusplus
}
#endif
#endif
