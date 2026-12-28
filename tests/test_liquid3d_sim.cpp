// The zone of liquid as a part of Simulation: it comes where there is water and goes with the quality, to the unit and without a jump.
#include "check.h"

#include <algorithm>
#include <cinttypes>
#include <cmath>
#include <string>
#include <vector>

#include "d3/physics/c_api3d_sim.h"
#include "d3/physics/d3/simulation.h"

using namespace d3;
using namespace d3::phys::dim3;

static const float kDt = 1 / 60.0f;

// A pond with a beach on the side of -x; a box of the size of a car.
static int beach(Simulation& s, double x, float speed) {
    WaterDesc d; d.nx = 128; d.nz = 96; d.cell = 0.5f;   // wide enough that no drop of the splash flies over its side, which would be an outflow
    WaterSurface& w = s.water(d);
    auto ground = [](double q, double) { return q < -4 ? std::min(1.0, -1.5 + (-4 - q) * 0.2) : -1.5; };
    w.setGround(ground);
    w.fill(0);
    BodyDef b;
    b.position = {x, 1.2, 0};
    b.density = 350;
    b.linearVelocity = {speed, 0, 0};
    return s.world.addBox(b, {2, 0.6f, 0.9f});
}
static int64_t units(Simulation& s) { return s.liquid() ? s.liquid()->volumeUnits() : s.water().volumeUnits(); }
static float heightAt(Simulation& s, double x, double z) { const WaterSample q = s.water().sample(x, z); return q.wet ? float(q.surface) : -99.0f; }

static void comesAndGoes() {
    // Over land there is no zone, over water there is one, and back on land it is gone; not a unit is lost.
    Simulation s;
    const int car = beach(s, -18, 12);
    WaterZoneDef z; z.body = car;
    s.waterZone(z);
    const int64_t v0 = units(s);
    bool dry = false, wet = false, again = false;
    int64_t wrong = 0;
    for (int i = 0; i < 420; ++i) {
        const DVec3 p = s.world.position(car);
        if (p.x < 6 && i < 200) s.world.setLinearVelocity(car, {12, s.world.linearVelocity(car).y, 0});
        if (i == 240) { s.world.setTransform(car, {-26, 3, 0}, Quat{}); s.world.setLinearVelocity(car, {}); }
        s.step(kDt);
        if (i < 5) dry = !s.liquid();
        if (i > 5 && i < 240) wet = wet || s.liquid();
        if (i == 419) again = !s.liquid();
        wrong = std::max(wrong, std::abs(units(s) - v0));
    }
    CHECK(dry && wet && again, "over land %d, over water %d, on land again %d", dry, wet, again);
    CHECK(wrong == 0, "%lld units were wrong", (long long)wrong);
}

// How far a car is afloat (Simulation::afloat): by its depth in the open water, by its weight in the particles.
static void howAfloat() {
    Simulation s;
    const int box = beach(s, 8, 0);
    CHECK(s.afloat(box) == 0 && s.afloat(-1) == 0 && s.afloat(99) == 0, "afloat in the air");
    for (int i = 0; i < 360; ++i) s.step(kDt);
    const float sheet = s.afloat(box);
    CHECK(std::fabs(sheet - 0.35f) < 0.03f, "of a box of density 350 is %g under water", double(sheet));
    WaterZoneDef z; z.body = box;
    s.waterZone(z);
    double sum = 0;
    for (int i = 0; i < 240; ++i) { s.step(kDt); if (i >= 120) sum += double(s.afloat(box)) / 120; }
    CHECK(s.liquid() && std::fabs(sum - 0.2) < 0.03, "the particles carry %g of it, not a fifth for all of its weight", sum);
}

static void withoutJump() {
    // The governor takes the quality down and up again while a box floats in the zone: neither the surface nor the box may jump.
    Simulation s;
    const int box = beach(s, 6, 0);
    WaterZoneDef z; z.body = box;
    s.waterZone(z);
    for (int i = 0; i < 420; ++i) s.step(kDt);
    CHECK(s.liquid() != nullptr, "no zone");
    const int64_t v0 = units(s);
    auto look = [&] { std::vector<float> h; for (int k = -10; k <= 10; ++k) for (int i = -10; i <= 10; ++i) h.push_back(heightAt(s, 6 + 0.3 * i, 0.3 * k)); return h; };
    std::vector<float> last = look();
    Vec3 v = s.world.linearVelocity(box);
    float usual = 0, jump = 0, kick = 0;
    int changes = 0;
    for (int i = 0; i < 420; ++i) {
        s.governor.params.fixed = i >= 60 && i < 240 ? 5 : 0;
        const bool had = s.liquid() != nullptr;
        s.step(kDt);
        const std::vector<float> h = look();
        float most = 0;
        const DVec3 p = s.world.position(box);
        for (size_t q = 0; q < h.size(); ++q) {
            const double x = 6 + 0.3 * (int(q % 21) - 10), y = 0.3 * (int(q / 21) - 10);
            if (std::fabs(x - p.x) < 2.6 && std::fabs(y - p.z) < 1.5) continue;  // what the grid shows under a body is no surface
            most = std::max(most, std::fabs(h[q] - last[q]));
        }
        const Vec3 v1 = s.world.linearVelocity(box);
        if (had != (s.liquid() != nullptr)) ++changes;
        if (i < 60) usual = std::max(usual, most); else jump = std::max(jump, most);
        kick = std::max(kick, length(v1 - v));
        last = h; v = v1;
        CHECK(units(s) == v0, "step %d: %lld units", i, (long long)(units(s) - v0));
    }
    std::printf("zone goes and comes: surface %.1f mm in a step (%.1f before), box %.3f m/s\n", double(jump) * 1000, double(usual) * 1000, double(kick));
    CHECK(changes == 2, "it changed %d times", changes);
    CHECK(jump < 0.03f, "the surface jumped by %g m", double(jump));
    CHECK(kick < 0.1f, "the box was kicked by %g m/s", double(kick));
}

static uint64_t drive(int threads, bool cloned) {
    SimulationDef def; def.threads = threads;
    Simulation first(def);
    const int car = beach(first, -10, 10);
    WaterZoneDef z; z.body = car;
    first.waterZone(z);
    for (int i = 0; i < 75; ++i) first.step(kDt);
    if (!cloned) { for (int i = 0; i < 76; ++i) first.step(kDt); return first.stateHash(); }
    std::unique_ptr<Simulation> copy = first.clone();
    CHECK(copy->stateHash() == first.stateHash(), "the copy is another one");
    for (int i = 0; i < 20; ++i) first.step(kDt);    // the first goes on and must not disturb the copy
    first.remove(Part::Water);
    for (int i = 0; i < 76; ++i) copy->step(kDt);
    return copy->stateHash();
}
static void sameBits() {
    const uint64_t a = drive(1, false);
    CHECK(a == drive(3, false), "three threads give other bits");
    CHECK(a == drive(2, true), "a copy goes another way");
    std::printf("simulation with a zone: %016" PRIx64 "\n", a);
    const uint64_t golden = 0xfd67cf87deb70b5bull;   // changes only when the liquid, the water or their coupling is meant to behave differently
    CHECK(a == golden, "other bits than the golden hash");
}

static void fromC() {
    d3p3_sim* s = d3p3_sim_create(1, 0);
    d3p3_water_zone_def d = d3p3_water_zone_def_default();
    CHECK(d3p3_water_zone(s, &d) == 0, "a zone without water");
    d3p3_water_make(s, {0, 0, 0}, 48, 48, 0.5f, 0);
    std::vector<float> ground(48 * 48, -1.5f);
    d3p3_water_ground(s, ground.data());
    d3p3_water_fill(s, 0);
    CHECK(d3p3_water_zone_read(s, nullptr) == 0 && d3p3_water_zone_mesh(s, nullptr, nullptr, nullptr, nullptr) == 0, "a zone nobody asked for");
    CHECK(d3p3_water_zone(s, &d) == 1, "no zone");
    for (int i = 0; i < 30; ++i) d3p3_sim_step(s, kDt);
    d3p3_water_zone_state q;
    CHECK(d3p3_water_zone_read(s, &q) == 1 && q.present && q.cells_x == 40 && q.particles > 10000 && q.x1 > q.x0, "state: %d cells, %d particles", q.cells_x, q.particles);
    const float* v; const unsigned* t; int n; d3p3_pos o;
    const int m = d3p3_water_zone_mesh(s, &v, &n, &t, &o);
    bool good = m > 300 && m % 3 == 0 && n > 100;
    for (int i = 0; good && i < m; ++i) good = t[i] < unsigned(n);
    for (int i = 0; good && i < n; ++i) good = std::fabs(o.y + double(v[10 * i + 1])) < 0.06;
    CHECK(good, "mesh: %d indices, %d vertices", m, n);
    d.cell = NAN;
    CHECK(d3p3_water_zone(s, &d) == 0 && d3p3_water_zone_read(s, nullptr) == 1, "nonsense was taken");
    CHECK(d3p3_water_zone(s, nullptr) == 1 && d3p3_water_zone_read(s, &q) == 0 && !q.present, "it is still there");
    d3p3_sim_destroy(s);
}

int main(int argc, char** argv) {
    struct { const char* name; void (*run)(); } all[] = {{"comes", comesAndGoes}, {"afloat", howAfloat}, {"jump", withoutJump}, {"bits", sameBits}, {"c", fromC}};
    for (auto& t : all) if (argc < 2 || std::string(argv[1]) == t.name) t.run();
    return finish("liquid3d_sim");
}
