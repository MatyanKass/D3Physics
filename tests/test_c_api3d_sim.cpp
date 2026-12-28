// The C interface of the whole simulation: used the way another language would, and abused.
#include "check.h"
#include "d3/physics/c_api3d_sim.h"
#include <cinttypes>
#include <cmath>
#include <cstring>
#include <vector>

static const float kDt = 1.0f / 60, kNan = NAN;
static const d3p3_quat kNo = {0, 0, 0, 1};

static d3p3_sim* scene(int threads) {
    d3p3_sim* s = d3p3_sim_create(threads, 0);
    CHECK(d3p3_sim_set(s, "world/groundPlane", 1) == 0, "ground plane by name");
    d3p3_vehicle_create(s, D3P3_ARCADE, {0, 0.05, -20}, kNo);
    d3p3_character_create(s, {5, 0, 0}, 0, 0);
    d3p3_brick_wall(s, {0, 0, 0}, kNo, 3, 1.2f, {0.12f, 0.06f, 0.06f});
    d3p3_water_make(s, {-15, 0, 0}, 32, 32, 0.25f, 0);
    std::vector<float> ground(32 * 32, 0.0f);
    d3p3_water_ground(s, ground.data());
    d3p3_water_fill(s, 1.0);
    d3p3_particles_make(s, {10, 0, 0}, 0.1f, 1000);
    d3p3_particles_box(s, {9.7, 0.05, -0.3}, {10.3, 0.65, 0.3}, D3P3_WATER);
    const int c = d3p3_cloth(s, {5, 3, 5}, kNo, 9, 9, 1, 1, 0.2f, 0);
    d3p3_soft_pin(s, c, 0, -1);
    d3p3_air_make(s, 0.25f, 48);
    d3p3_air_gas(s, {-5, 1, 8}, 0.5f, "CH4", 1.5);
    d3p3_air_ignite(s, {-5, 1, 8}, 0.4f);
    return s;
}

// Crests, hulls and drops of the water: every unit that is taken comes back.
static void water() {
    d3p3_sim* s = d3p3_sim_create(1, 0);
    CHECK(d3p3_water_spray(s, nullptr, 0) == 0 && d3p3_water_crests(s, nullptr, 0, 1) == 0 && d3p3_water_hulls(s, nullptr, 0) == 0 && d3p3_water_unit(s) == 0 && !d3p3_water_add_drop(s, {0, 1, 0}, {0, 0, 0}, 5), "water that is not there");
    CHECK(d3p3_water_make(s, {0, 0, 0}, 64, 64, 0.25f, 0) == 1, "make");
    d3p3_water_ground(s, std::vector<float>(64 * 64, -1.0f).data());
    d3p3_water_fill(s, 0);
    const double unit = d3p3_water_unit(s);
    CHECK(std::fabs(unit * 1048576 - 0.0625) < 1e-12, "unit %g", unit);
    for (const char* n : {"water/break/on", "water/drops/live"}) CHECK(d3p3_sim_set(s, n, 1) == 0 && d3p3_sim_get(s, n) == 1, "%s", n);
    for (const char* n : {"water/break/throw", "water/break/slope", "water/bodies/bowWave", "water/splash/bowSpray", "water/drops/cohesion", "water/drops/breakup", "water/drops/wallDrag", "water/drops/landingBlow", "water/splash/dropDrag"}) CHECK(d3p3_sim_set(s, n, 0.5) == 0 && d3p3_sim_get(s, n) == 0.5, "%s", n);
    d3p3_body_def bd = d3p3_body_def_default(); bd.position = {-4, 0.5, 0}; bd.velocity = {14, -3, 0};
    const int box = d3p3_body_create(d3p3_sim_world(s), &bd);
    d3p3_shape_def sd = d3p3_shape_def_default(); sd.density = 900;
    d3p3_add_box(d3p3_sim_world(s), box, &sd, 1, 0.4f, 0.7f);
    std::vector<d3p3_water_crest> c(512); std::vector<d3p3_water_hull> h(1024); std::vector<d3p3_water_drop> d(4096);
    int64_t taken = 0; int thrown = 0, cells = 0, most = 0; bool sane = true;
    const double before = d3p3_sim_get(s, "water/volume");
    for (int i = 0; i < 90; ++i) {
        d3p3_sim_step(s, kDt);
        const int n = d3p3_water_crests(s, c.data(), 512, 1);
        thrown += n;
        if (n > 0) CHECK(d3p3_water_crests(s, nullptr, 0, 0) == 0, "taken crests are still there");
        for (int q = 0; q < n; ++q) { sane = sane && c[size_t(q)].units > 0 && c[size_t(q)].width > 0; taken += c[size_t(q)].units; d3p3_water_add_drop(s, c[size_t(q)].position, c[size_t(q)].velocity, c[size_t(q)].units); }
        const int m = std::min(d3p3_water_hulls(s, h.data(), 1024), 1024);
        for (int q = 0; q < m; ++q) { const d3p3_water_hull& x = h[size_t(q)]; sane = sane && x.body == box && x.i >= 0 && x.j >= 0 && x.i < 64 && x.j < 64 && x.top >= x.bottom && x.share > 0 && x.share < 1.001f; }
        cells = std::max(cells, m);
        const int k = std::min(d3p3_water_spray(s, d.data(), 4096), 4096);
        for (int q = 0; q < k; ++q) sane = sane && d[size_t(q)].units > 0 && d[size_t(q)].radius > 0 && std::isfinite(d[size_t(q)].position.y);
        most = std::max(most, k);
    }
    CHECK(sane && thrown > 0 && taken > 0 && cells >= 30 && most > 0, "%d crests, %d cells under the box, %d drops", thrown, cells, most);
    CHECK(std::fabs(d3p3_sim_get(s, "water/volume") - before) < 1e-4 * before, "volume %g, before %g", d3p3_sim_get(s, "water/volume"), before);
    CHECK(!d3p3_water_add_drop(s, {NAN, 0, 0}, {0, 0, 0}, 5) && !d3p3_water_add_drop(s, {0, 1, 0}, {0, INFINITY, 0}, 5) && !d3p3_water_add_drop(s, {0, 1, 0}, {0, 0, 0}, -5), "bad drops");
    d3p3_sim_destroy(s);
    CHECK(d3p3_water_spray(nullptr, d.data(), 9) == 0 && d3p3_water_crests(nullptr, c.data(), 9, 1) == 0 && d3p3_water_hulls(nullptr, h.data(), 9) == 0 && d3p3_water_unit(nullptr) == 0, "nothing");
}

// A vessel on a body at rest: the water stands at volume over floor, and it weighs rho g V.
static void vessels() {
    d3p3_sim* s = d3p3_sim_create(1, 0);
    d3p3_water_vessel_def def = d3p3_water_vessel_def_default();
    CHECK(def.body == -1 && def.half.x == 0.5f && !def.enclosed && def.leaks[0].area == 0, "defaults");
    CHECK(d3p3_water_vessel_add(s, &def) == -1 && d3p3_water_vessel_slots(s) == 0 && !d3p3_water_vessel_read(s, 0, nullptr) && d3p3_water_vessel_give(s, 0, 5) == 0, "no water");
    d3p3_water_make(s, {0, 0, 0}, 32, 32, 0.25f, 0);
    d3p3_water_ground(s, std::vector<float>(32 * 32, -3.0f).data());
    d3p3_water_fill(s, -2);
    CHECK(d3p3_water_vessel_add(s, &def) == -1 && d3p3_water_vessel_add(s, nullptr) == -1, "no body");
    d3p3_body_def bd = d3p3_body_def_default(); bd.position = {0, 2, 0}; bd.type = D3P3_DYNAMIC; 
    def.body = d3p3_body_create(d3p3_sim_world(s), &bd);
    d3p3_shape_def sd = d3p3_shape_def_default(); sd.position = {0, -0.55f, 0};   // a thick floor under the hollow
    d3p3_add_box(d3p3_sim_world(s), def.body, &sd, 0.55f, 0.05f, 0.55f);
    { d3p3_body_def g = d3p3_body_def_default(); g.type = 0; g.position = {0, 1.3, 0}; sd.position = {0, 0, 0}; d3p3_add_box(d3p3_sim_world(s), d3p3_body_create(d3p3_sim_world(s), &g), &sd, 2, 0.1f, 2); }
    const int v = d3p3_water_vessel_add(s, &def);
    CHECK(v == 0 && d3p3_water_vessel_slots(s) == 1, "vessel %d", v);
    const double unit = d3p3_water_unit(s);
    const long long want = static_cast<long long>(0.3 / unit);
    CHECK(d3p3_water_vessel_give(s, v, want) == want, "given");
    d3p3_water_vessel q{};
    for (int i = 0; i < 120; ++i) d3p3_sim_step(s, 1 / 60.0f);
    CHECK(d3p3_water_vessel_read(s, v, &q) && q.units == want && std::fabs(q.volume - 0.3f) < 1e-4f && std::fabs(q.capacity - 1) < 1e-4f && !q.held, "%lld units, %g of %g m^3", q.units, double(q.volume), double(q.capacity));
    CHECK(std::fabs(q.surface.y - (q.centre.y - 0.5 + 0.3)) < 1e-3 && q.normal.y > 0.999f && std::fabs(q.centre.y - 2) < 5e-3, "surface at %g", q.surface.y);
    CHECK(std::fabs(q.force.y + 300 * 9.81f) < 0.01f * 300 * 9.81f, "weighs %g N", double(q.force.y));
    CHECK(d3p3_water_vessel_take(s, v, 2 * want) == want && d3p3_water_vessel_read(s, v, &q) && q.units == 0, "taken");
    d3p3_water_vessel_remove(s, v);
    CHECK(!d3p3_water_vessel_read(s, v, &q) && !d3p3_water_vessel_read(s, -1, &q) && d3p3_water_vessel_give(nullptr, 0, 1) == 0 && d3p3_water_vessel_slots(nullptr) == 0, "gone");
    d3p3_sim_destroy(s);
}

int main() {
    water();
    vessels();
    {   // a plain use of everything
        d3p3_sim* s = scene(1);
        d3p3_world* w = d3p3_sim_world(s);
        d3p3_body_def bd = d3p3_body_def_default(); bd.position = {-15, 3, 0};
        const int crate = d3p3_body_create(w, &bd);
        d3p3_shape_def sd = d3p3_shape_def_default(); sd.density = 400;
        d3p3_add_box(w, crate, &sd, 0.3f, 0.3f, 0.3f);
        d3p3_vehicle_input in{}; in.throttle = 1;
        d3p3_vehicle_drive(s, 0, &in);
        d3p3_character_move(s, 0, {1, 0, 0}, 0, 0, 0);
        float fastest = 0, hot = 0, under = 0; int cracks = 0, fires = 0;
        for (int i = 0; i < 200; ++i) {
            d3p3_sim_step(s, kDt);
            d3p3_vehicle_state v; CHECK(d3p3_vehicle_read(s, 0, &v) == 1, "vehicle");
            fastest = std::fmax(fastest, v.speed);
            hot = std::fmax(hot, d3p3_air_at(s, {-5, 1, 8}).temperature);
            cracks += d3p3_cracks(s, nullptr, 0); fires += d3p3_fires(s, nullptr, 0);
            under = d3p3_water_submerged(s, crate);
        }
        d3p3_vehicle_aero a, yaw;
        d3p3_vehicle_aero_yaw(D3P3_ARCADE, &yaw);
        CHECK(d3p3_vehicle_aero_get(s, 0, &a) == 1 && a.side == 0 && yaw.side > 2 && yaw.drag == a.drag, "aero: side %g", a.side);
        a.side = yaw.side; a.drag = -1;  // a bad number changes nothing
        d3p3_vehicle_aero_set(s, 0, &a);
        CHECK(d3p3_vehicle_aero_get(s, 0, &a) == 1 && a.side == yaw.side && a.drag == yaw.drag, "aero set: %g %g", a.side, a.drag);
        CHECK(fastest > 8, "the car reached %g m/s", double(fastest));
        CHECK(cracks > 0 && d3p3_body_count(w) > 6, "%d cracks, %d bodies", cracks, d3p3_body_count(w));
        CHECK(hot > 700 && fires > 0, "%g K, %d fires", double(hot), fires);
        CHECK(under > 0.2f && under < 0.7f, "a crate of 400 kg/m^3 is %.0f %% under", double(under) * 100);
        d3p3_character_state p; CHECK(d3p3_character_read(s, 0, &p) && p.feet.x > 7 && p.grounded, "the character walked to %g", p.feet.x);
        d3p3_wheel wheels[4]; CHECK(d3p3_vehicle_wheels(s, 0, wheels, 4) == 4 && wheels[0].radius > 0.1f, "wheels");
        d3p3_water_sample q = d3p3_water_at(s, -15, 2); CHECK(q.wet && std::fabs(q.surface - 1.01) < 0.1, "water at %g", q.surface);
        int nx, nz; float cell; d3p3_water_size(s, &nx, &nz, &cell); CHECK(nx == 32 && nz == 32 && cell == 0.25f, "size");
        std::vector<float> h(size_t(nx * nz)); CHECK(d3p3_water_heights(s, h.data(), nx * nz) == nx * nz && h[500] > 0.8f, "heights");
        CHECK(d3p3_water_look(s, h.data(), nx * nz) == 0, "no air yet");
        { d3p3_water_air(s, 1); for (int i = 0; i < 3; ++i) d3p3_sim_step(s, 1 / 60.0f); d3p3_water_add_air(s, -15, 2, 1, 0.05f); std::vector<float> look(size_t(nx * nz * 3)); float air = 0; CHECK(d3p3_water_look(s, look.data(), nx * nz * 3) == nx * nz * 3, "look"); for (int i = 0; i < nx * nz; ++i) air += look[size_t(3 * i)] * cell * cell; CHECK(air > 0.04f && air < 0.06f && look[3 * 500 + 2] == 1, "%g m^3 of air", double(air)); }
        { const double hub[3]{-15, 0.2, 2}; const float axle[3]{1, 0, 0}, v[3]{0, 0, 5}; float f[3]{9, 9, 9}; d3p3_water_add_wheel(s, hub, axle, 0.35f, 0.2f, 0, v, 1 / 60.0f, f); CHECK(f[2] <= 0, "wheel: %g %g N", double(f[0]), double(f[2])); d3p3_water_add_wheel(s, nullptr, axle, 0.35f, 0.2f, 0, v, 1 / 60.0f, f); CHECK(f[2] == 0, "wheel without a place"); d3p3_water_add_wheel(nullptr, hub, axle, 1, 1, 1, v, 1, nullptr); }
        std::vector<float> xyz(3000); std::vector<uint8_t> kind(1000);
        const int n = d3p3_particles_read(s, xyz.data(), kind.data(), 1000);
        CHECK(n > 150 && kind[0] == D3P3_WATER && std::fabs(xyz[0]) < 5, "%d particles", n);
        std::vector<float> cv(243), cn(243); std::vector<uint32_t> ci(384); d3p3_pos origin;
        CHECK(d3p3_soft_read(s, 0, cv.data(), cn.data(), 81, &origin) == 81 && d3p3_soft_indices(s, 0, ci.data(), 384) == 384 && ci[383] < 81, "cloth");
        CHECK(std::fabs(cn[0] * cn[0] + cn[1] * cn[1] + cn[2] * cn[2] - 1) < 0.01f, "normals");
        CHECK(d3p3_sim_get(s, "water/quality") == 1 && d3p3_sim_set(s, "water/quality", 0.5) == 0 && d3p3_sim_get(s, "water/quality") == 0.5, "settings");
        CHECK(d3p3_sim_set(s, "water/quality", 7) == 3 && d3p3_sim_set(s, "nothing", 1) == 1 && d3p3_sim_set(s, "water/quality", NAN) == 3, "bad settings");
        CHECK(d3p3_sim_ms(s, -1) > 0 && d3p3_sim_memory(s) > 100000, "stats");
        d3p3_sim_explode(s, {0, 0.5, 1}, 1e6);
        for (int i = 0; i < 20; ++i) d3p3_sim_step(s, kDt);
        d3p3_world_destroy(w);             // not ours: must do nothing
        d3p3_world_set_threads(w, 3);
        d3p3_sim_step(s, kDt);
        d3p3_vehicle_destroy(s, 0); d3p3_character_destroy(s, 0);
        CHECK(!d3p3_vehicle_read(s, 0, nullptr) && !d3p3_character_read(s, 0, nullptr), "still there");
        CHECK(d3p3_vehicle_create(s, D3P3_TRUCK, {0, 0.1, 30}, kNo) == 0, "the free number is used again");
        d3p3_sim_step(s, kDt);
        d3p3_sim_destroy(s);
    }
    {   // threads and copies
        uint64_t h[3];
        for (int k = 0; k < 3; ++k) {
            d3p3_sim* s = scene(k == 1 ? 3 : 1);
            d3p3_vehicle_input in{}; in.throttle = 1; in.steer = 0.1f; d3p3_vehicle_drive(s, 0, &in);
            for (int i = 0; i < 120; ++i) {
                if (k == 2 && i == 50) { d3p3_sim* c = d3p3_sim_copy(s); for (int j = 0; j < 5; ++j) d3p3_sim_step(s, kDt); d3p3_sim_destroy(s); s = c; }
                d3p3_sim_step(s, kDt);
            }
            h[k] = d3p3_sim_hash(s);
            d3p3_sim_destroy(s);
        }
        std::printf("c_api3d_sim hash: 0x%016" PRIx64 "\n", h[0]);
        CHECK(h[0] == 0x891c256679bf0810ull, "golden hash");
        CHECK(h[0] == h[1], "threads"); CHECK(h[0] == h[2], "copy");
    }
    {   // light and sound
        d3p3_sim* s = d3p3_sim_create(1, 0);
        d3p3_sim_set(s, "world/groundPlane", 1);
        const int lamp = d3p3_light_lamp(s, {0, 3, 0}, 5, 5, 5, 20);
        d3p3_light_sky(s, 0, 0, 0);
        d3p3_sound_listener(s, {0, 1.5, 0}, -1);
        for (int i = 0; i < 5; ++i) d3p3_sim_step(s, kDt);
        float e[4]; d3p3_light_at(s, {0, 1, 0}, {0, 1, 0}, e);
        CHECK(std::fabs(e[0] - 1.25f) < 0.15f, "5 W/sr at 2 m give %g W/m^2 instead of 1.25", double(e[0]));
        float direct[7]; const float delay = d3p3_sound_path(s, {0, 1.5, 34.3}, direct, nullptr, nullptr);
        CHECK(std::fabs(delay - 0.1f) < 0.003f, "sound over 34.3 m takes %g s", double(delay));
        CHECK(std::fabs(direct[2] * 34.3f * 34.3f - 1) < 0.2f, "1/r^2: %g", double(direct[2] * 34.3f * 34.3f));
        d3p3_light_remove_lamp(s, lamp); d3p3_light_remove_lamp(s, lamp); d3p3_light_remove_lamp(s, 77);
        d3p3_sim_destroy(s);
    }
    {   // nothing is there, or everything is nonsense
        for (int round = 0; round < 2; ++round) {
            d3p3_sim* s = round ? d3p3_sim_create(1, 0) : nullptr;
            const d3p3_pos bad = {NAN, 0, 0}, far = {0, 0, 0};
            float f[8]; d3p3_vehicle_input in{kNan, 5, -9, kNan, 1, 0, 0, 0};
            d3p3_sim_step(s, kNan); d3p3_sim_update(s, kNan); d3p3_sim_explode(s, bad, 1); d3p3_sim_explode(s, far, -1); d3p3_sim_set_viewer(s, bad);
            CHECK(d3p3_vehicle_create(s, 99, far, kNo) == -1 && d3p3_vehicle_create(s, 0, bad, kNo) == -1, "vehicle");
            d3p3_vehicle_drive(s, 0, &in); d3p3_vehicle_drive(s, -1, nullptr); d3p3_vehicle_destroy(s, 3); CHECK(d3p3_vehicle_wheels(s, 3, nullptr, 0) == 0, "wheels");
            d3p3_character_move(s, 0, {kNan, 0, 0}, 1, 1, 1); d3p3_character_teleport(s, 0, bad); d3p3_character_destroy(s, -1);
            CHECK(!d3p3_breakable(s, 5, D3P3_GLASS) && !d3p3_breakable(s, -1, -1) && d3p3_brick_wall(s, far, kNo, kNan, 1, {1, 1, 1}) == -1 && d3p3_brick_wall(s, far, kNo, 1e6f, 1e6f, {0.1f, 0.1f, 0.1f}) == -1, "break");
            CHECK(d3p3_shatter(s, 9, far, {0, 1, 0}, 10, nullptr, 0) == 0 && d3p3_cracks(s, nullptr, 9) == 0, "shatter");
            CHECK(!d3p3_water_at(s, 0, 0).wet && d3p3_water_heights(s, f, 8) == 0 && d3p3_water_look(s, f, 8) == 0 && d3p3_water_drops(s, f, 2) == 0 && d3p3_water_source(s, far, 1, 1) == -1, "water that is not there");
            CHECK(!d3p3_water_make(s, bad, 1, 1, 1, 0) && !d3p3_water_make(s, far, 1 << 30, 1 << 30, 1, 0) && !d3p3_particles_make(s, far, 0, 5) && !d3p3_air_make(s, kNan, 5), "make");
            CHECK(d3p3_cloth(s, far, kNo, 1, 1, 1, 1, 0, 0) == -1 && d3p3_rope(s, bad, far, 5, 0, 0) == -1 && d3p3_soft_box(s, far, kNo, {0, 1, 1}, 4, 0, 0) == -1, "soft");
            d3p3_soft_pin(s, 0, 0, 0); d3p3_soft_unpin(s, 4, 4); d3p3_soft_destroy(s, 8); CHECK(d3p3_soft_read(s, 0, nullptr, nullptr, 0, nullptr) == 0, "no cloth");
            CHECK(d3p3_particles_box(s, far, far, 42) == 0 && !d3p3_air_gas(s, far, 1, "unobtainium", 1) && !d3p3_air_gas(s, far, 1, nullptr, 1) && d3p3_fires(s, f, 1) == 0, "matter");
            d3p3_light_sun(s, {0, 0, 0}, 1, 1, 1, 1); d3p3_light_at(s, far, {0, 0, 0}, f); CHECK(f[0] == 0 && d3p3_light_lux(s, bad) == 0 && d3p3_sound_path(s, far, nullptr, nullptr, nullptr) >= 0, "light");
            CHECK(d3p3_sim_set(s, nullptr, 1) == 1 && d3p3_sim_get(s, "x") == 0 && d3p3_sim_ms(s, 99) == 0, "names");
            d3p3_sim* c = d3p3_sim_copy(s); d3p3_sim_step(c, kDt); d3p3_sim_destroy(c);
            d3p3_sim_step(s, kDt);
            d3p3_sim_destroy(s);
        }
        d3p3_sim* s = d3p3_sim_create(1, 1);
        d3p3_sim_set_rung(s, 5); CHECK(d3p3_sim_rung(s) == 5, "rung");
        CHECK(d3p3_vehicle_create(s, 0, {0, 1, 0}, {0, 0, 0, 0}) == 0, "a rotation of zeros means none");
        for (int i = 0; i < 10; ++i) d3p3_sim_step(s, kDt);
        d3p3_vehicle_state v; d3p3_vehicle_read(s, 0, &v); CHECK(std::isfinite(v.speed), "finite");
        d3p3_sim_destroy(s);
    }
    return finish("c_api3d_sim");
}
