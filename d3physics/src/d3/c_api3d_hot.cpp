#include "d3/physics/c_api3d_hot.h"

#include "d3/physics/d3/hotgas.h"

using namespace d3::phys::dim3;

static_assert(sizeof(HotPuff) == D3P3_HOT_PUFF_FLOATS * sizeof(float));
static_assert(sizeof(HotFlame) == D3P3_HOT_FLAME_FLOATS * sizeof(float));
static_assert(sizeof(HotLight) == D3P3_HOT_LIGHT_FLOATS * sizeof(float));
static_assert(sizeof(HotShock) == D3P3_HOT_SHOCK_FLOATS * sizeof(float));

struct d3p3_hot {
    HotGas gas;
};

extern "C" {

d3p3_hot_params d3p3_hot_params_default(void) {
    const HotParams p;
    return {p.maxPuffs, p.maxFlames, p.maxBlasts, p.ambient, p.pressure, {p.wind.x, p.wind.y, p.wind.z}, {p.sun.x, p.sun.y, p.sun.z}, p.seed, nullptr, nullptr};
}
d3p3_hot* d3p3_hot_create(const d3p3_hot_params* c) {
    const d3p3_hot_params d = c ? *c : d3p3_hot_params_default();
    HotParams p;
    p.maxPuffs = d.max_puffs;
    p.maxFlames = d.max_flames;
    p.maxBlasts = d.max_blasts;
    if (d.ambient > 0) p.ambient = d.ambient;
    if (d.pressure > 0) p.pressure = d.pressure;
    p.wind = {d.wind[0], d.wind[1], d.wind[2]};
    p.sun = {d.sun[0], d.sun[1], d.sun[2]};
    p.seed = d.seed;
    p.ground = d.ground;
    p.user = d.user;
    return new d3p3_hot{HotGas(p)};
}
void d3p3_hot_destroy(d3p3_hot* h) { delete h; }
void d3p3_hot_blast(d3p3_hot* h, const double pos[3], float fuel_kg, float charge_kg) {
    if (h && pos) h->gas.blast({{pos[0], pos[1], pos[2]}, fuel_kg, charge_kg});
}
void d3p3_hot_burner(d3p3_hot* h, uint32_t key, const double pos[3], float diameter, float power, int gas) {
    if (h && pos) h->gas.burner({key, {pos[0], pos[1], pos[2]}, diameter, power, gas});
}
void d3p3_hot_step(d3p3_hot* h, float dt) { if (h) h->gas.step(dt); }
void d3p3_hot_set_budget(d3p3_hot* h, int puffs) { if (h) h->gas.setBudget(puffs); }
int d3p3_hot_puffs(const d3p3_hot* h, float* out, int max_records) { return h && out ? h->gas.puffs(reinterpret_cast<HotPuff*>(out), max_records) : 0; }
int d3p3_hot_flames(const d3p3_hot* h, float* out, int max_records) { return h && out ? h->gas.flames(reinterpret_cast<HotFlame*>(out), max_records) : 0; }
int d3p3_hot_lights(const d3p3_hot* h, float* out, int max_records) { return h && out ? h->gas.lights(reinterpret_cast<HotLight*>(out), max_records) : 0; }
int d3p3_hot_shocks(const d3p3_hot* h, float* out, int max_records) { return h && out ? h->gas.shocks(reinterpret_cast<HotShock*>(out), max_records) : 0; }
uint64_t d3p3_hot_hash(const d3p3_hot* h) { return h ? h->gas.stateHash() : 0; }

}  // extern "C"
