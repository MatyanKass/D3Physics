// The 3D environment and the bodies of a World: blasts, drag, shelter, slipstreams, walls, burning
// and melting bodies. Compared with the formulas, worked out here once more.
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <limits>
#include <string>
#include <vector>

#include "check.h"
#include "d3/core/hash.h"
#include "d3/core/jobs.h"
#include "d3/physics/d3/environment.h"
#include "d3/physics/d3/world.h"

using namespace d3;
using namespace d3::phys::dim3;

static const float kDt = 1.0f / 60;
static int box(World& w, DVec3 at, Vec3 half, float density, BodyType type = BodyType::Dynamic) {
    BodyDef d;
    d.type = type;
    d.position = at;
    d.density = density;
    return w.addBox(d, half);
}
static double worstAtoms(const EnvTotals& a, const EnvTotals& b) {
    double w = 0;
    for (size_t i = 0; i < a.atoms.size(); ++i) w = std::max(w, std::fabs(a.atoms[i] - b.atoms[i]));
    return w;
}

// Impulse per area 200 W^(2/3) / R Pa s (Sadovsky), a fifth of it behind a wall; the wave arrives
// after less time than sound needs, later the farther.
static void blast() {
    World w;
    w.params.gravity = {0, 0, 0};
    EnvParams p;
    p.maxBricks = 27;
    Environment e(p);
    const double joules = 4.6e6;  // 1 kg of TNT
    const float half = 0.2f, density = 200, R[3] = {4, 8, 16};
    int id[3];
    for (int k = 0; k < 3; ++k) id[k] = box(w, {k == 0 ? double(R[k] + half) : 0, k == 1 ? double(R[k] + half) : 0, k == 2 ? -double(R[k] + half) : 0}, {half, half, half}, density);  // not in one another's shadow
    box(w, {0, 0, 5}, {1, 1, 0.1f}, 1000, BodyType::Static);
    const int hidden = box(w, {0, 0, double(8 + half)}, {half, half, half}, density);
    e.explode({0, 0, 0}, joules);
    double when[3] = {}, v[3] = {}, behind = 0;
    bool boom = false;
    for (int i = 0; i < 30; ++i) {
        e.step(kDt, &w);
        for (const EnvEvent& x : e.events()) boom = boom || (x.kind == EnvEvent::Boom && std::fabs(double(x.energy) - joules) < 1);
        w.step(kDt);
        for (int k = 0; k < 3; ++k) {
            const double now = double(length(w.linearVelocity(id[k])));
            if (when[k] == 0 && now > 0.05) { when[k] = (i + 1) * double(kDt); v[k] = now; }
        }
        behind = std::max(behind, double(w.linearVelocity(hidden).z));
    }
    const double perArea = 1.0 / (double(density) * 2 * double(half));  // m/s per Pa s
    for (int k = 0; k < 3; ++k) {
        const double want = 200.0 / double(R[k]) * perArea;
        CHECK(std::fabs(v[k] - want) < 0.05 * want, "at %g m: %g m/s, by hand %g", double(R[k]), v[k], want);
        CHECK(when[k] > 0 && when[k] < double(R[k]) / 340 + 0.03, "at %g m after %g s", double(R[k]), when[k]);
    }
    CHECK(when[0] < when[2], "all at once");
    CHECK(std::fabs(behind - 0.2 * 200 / 8 * perArea) < 0.1 * 0.2 * 200 / 8 * perArea, "behind a wall: %g m/s", behind);
    CHECK(boom, "no bang");
    std::printf("1 kg of TNT: boxes of 80 kg/m^2 get %.3f %.3f %.3f m/s at 4, 8, 16 m; %.3f behind a wall at 8 m\n", v[0], v[1], v[2], behind);
}

// A falling ball ends at sqrt(2 m g / (rho Cd A)), Cd = 0.42 at Re 7e4; a free cube takes the speed of the wind on.
static void drag() {
    World w;
    Environment e;
    BodyDef d;
    d.position = {0, 5000, 0};
    d.density = 50;
    const float r = 0.05f;
    const int ball = w.addSphere(d, r);
    for (int i = 0; i < 60 * 20; ++i) { e.step(kDt, &w); w.step(kDt); }
    const double rho = 1.204, want = std::sqrt(2 * 50 * 4.0 / 3 * double(r) * 9.81 / (rho * 0.42)), got = -double(w.linearVelocity(ball).y);
    std::printf("terminal speed %.3f m/s, by hand %.3f m/s\n", got, want);
    CHECK(std::fabs(got - want) < 0.02 * want, "%g against %g", got, want);
    CHECK(e.brickCount() == 0, "a falling ball woke %d bricks", e.brickCount());

    World z;
    z.params.gravity = {0, 0, 0};
    EnvParams p;
    p.wind = {8, 0, 0};
    p.windProfile = 0;
    Environment g(p);
    d.position = {0, 0, 0};
    d.density = 2;
    const float a = 0.1f;   // half a side; 1.05: Hoerner
    const int leaf = z.addBox(d, {a, a, a});
    // v' = k (U - v)^2 with k = rho A / (2 m): v = U (1 - 1 / (1 + k U t))
    const double k = rho * 1.05 / (2 * 2.0 * 2 * double(a));
    for (int i = 0; i < 120; ++i) { g.step(kDt, &z); z.step(kDt); }
    const double hand = 8 * (1 - 1 / (1 + k * 8 * 2));
    CHECK(std::fabs(double(z.linearVelocity(leaf).x) - hand) < 0.01 * hand, "a leaf after 2 s: %g m/s, by hand %g", double(z.linearVelocity(leaf).x), hand);
}

// Gale: a light box starts to move, a heavy one sleeps on, one behind a wall as well.
static void gale() {
    World w;
    BodyDef ground;
    ground.type = BodyType::Static;
    w.addPlane(ground, {0, 1, 0});
    const int light = box(w, {0, 0.5, 0}, {0.5f, 0.5f, 0.5f}, 20), heavy = box(w, {0, 0.5, 5}, {0.5f, 0.5f, 0.5f}, 1000), sheltered = box(w, {0, 0.5, 10}, {0.5f, 0.5f, 0.5f}, 20);
    box(w, {-2, 2, 10}, {0.2f, 2, 2}, 1000, BodyType::Static);
    EnvParams p;
    p.windProfile = 0;
    Environment e(p);
    for (int i = 0; i < 180; ++i) { e.step(kDt, &w); w.step(kDt); }
    CHECK(!w.isAwake(light) && !w.isAwake(heavy), "boxes should sleep in still air");
    e.params.wind = {20, 0, 0};  // 240 N on 1 m^2, friction holds 0.6 * 196 N
    for (int i = 0; i < 180; ++i) { e.step(kDt, &w); w.step(kDt); }
    CHECK(w.position(light).x > 0.5, "the light box moved %g m", w.position(light).x);
    CHECK(std::fabs(w.position(heavy).x) < 0.01 && !w.isAwake(heavy), "the heavy box moved %g m, awake %d", w.position(heavy).x, w.isAwake(heavy));
    CHECK(std::fabs(w.position(sheltered).x) < 0.01, "the sheltered box moved %g m", w.position(sheltered).x);
    const Vec3 open = e.windAt({0, 1, 0}, w), calm = e.windAt({-1.5, 1, 10}, w);
    CHECK(std::fabs(open.x - 20) < 0.01f && calm.x < 0.4f * open.x && calm.x > 0, "wind %g, behind the wall %g", double(open.x), double(calm.x));
}

// Slipstream: the missing momentum behind a car equals its drag at any distance.
static void slipstream() {
    Environment e;
    const float CdA = 0.7f, U = 40;
    for (double x : {15.0, 25.0}) {
        e.addWake({0, 0, 0}, {U, 0, 0}, CdA);
        e.step(kDt);
        double sum = 0;
        for (double y = -6; y < 6; y += 0.1) for (double z = -6; z < 6; z += 0.1) sum += double(e.windAt({-x, y, z}).x) * 0.01;
        const double want = 0.5 * double(CdA) * double(U);  // integral of u over the section, m^3/s
        std::printf("slipstream %.0f m behind a car: %.2f m/s on the axis, flow %.2f m^3/s, drag asks for %.2f\n", x, double(e.windAt({-x, 0, 0}).x), sum, want);
        CHECK(std::fabs(sum - want) < 0.03 * want, "wake flow %g against %g", sum, want);
    }
    // the follower: a body in the slipstream loses less speed than one beside it
    World w;
    w.params.gravity = {0, 0, 0};
    BodyDef d;
    d.linearVelocity = {U, 0, 0};
    d.density = 200;
    d.position = {0, 0, 0};
    w.addBox(d, {2, 0.7f, 0.9f});
    d.position = {-8, 0, 0};
    const int follower = w.addBox(d, {2, 0.7f, 0.9f});
    d.position = {-8, 0, 40};
    const int lonely = w.addBox(d, {2, 0.7f, 0.9f});
    Environment g;
    for (int i = 0; i < 120; ++i) { g.step(kDt, &w); w.step(kDt); }
    const double a = double(U - w.linearVelocity(follower).x), b = double(U - w.linearVelocity(lonely).x);
    std::printf("  two seconds at 40 m/s cost %.2f m/s alone and %.2f m/s in the slipstream\n", b, a);
    CHECK(a < 0.85 * b && a > 0.3 * b, "follower loses %g m/s, alone %g", a, b);
}

// A room built of static bodies, walls thinner than a cell: holds pressure like p V = n R T says,
// until a wall is taken away.
static void rooms() {
    World w;
    const float t = 0.05f;
    int door = -1;
    // inside: x 0 .. 2, y 0 .. 2, z 0 .. 2
    for (int a = 0; a < 3; ++a)
        for (int s = 0; s < 2; ++s) {
            DVec3 at{1, 1, 1};
            Vec3 half{1.1f, 1.1f, 1.1f};
            (a == 0 ? at.x : a == 1 ? at.y : at.z) = s ? 2.0 + double(t) * 0.5 : -double(t) * 0.5;
            (a == 0 ? half.x : a == 1 ? half.y : half.z) = t * 0.5f;
            const int id = box(w, at, half, 1000, BodyType::Static);
            if (a == 0 && s) door = id;
        }
    Environment e;
    e.keepActive({0, 0, 0}, {2, 2, 2});
    e.step(kDt, &w);
    const EnvTotals t0 = e.totals();
    e.addHeat({1, 1, 1}, 0.5f, 20000);
    for (int i = 0; i < 60; ++i) e.step(kDt, &w);
    double p = 0, T = 0;
    for (double x = 0.125; x < 2; x += 0.25) for (double y = 0.125; y < 2; y += 0.25) for (double z = 0.125; z < 2; z += 0.25) { const AirSample s = e.at({x, y, z}); p += double(s.overpressure) / 512; T += 1 / double(s.temperature); }
    const double held = e.totals().gasEnergy, want = 101325 * (512 / T / 293.15 - 1), outside = double(e.at({2.4, 1, 1}).temperature);
    CHECK(p > 900 && std::fabs(p - want) < 0.03 * want, "room of thin walls: %g Pa, gas law %g Pa", p, want);
    CHECK(std::fabs(outside - 293.15) < 0.5 && std::fabs(e.totals().energy - t0.energy) < 1, "heat got out: %g K, %g J (%g)", outside, e.totals().energy - t0.energy, held);
    w.destroyBody(door);
    e.refreshSolids({1.9, 0, 0}, {2.2, 2, 2});
    for (int i = 0; i < 60; ++i) e.step(kDt, &w);
    const double after = double(e.at({1, 1, 1}).overpressure);
    std::printf("room of thin static bodies: %.0f Pa (gas law %.0f Pa); without one wall %.1f Pa\n", p, want, after);
    CHECK(std::fabs(after) < 20, "open room holds %g Pa", after);
    CHECK(std::fabs(e.totals().energy - t0.energy) < 5, "energy drifts by %g J", e.totals().energy - t0.energy);
}

// A moving wall carries the air along; a fan of air moves a body.
static void carrying() {
    World w;
    w.params.gravity = {0, 0, 0};
    BodyDef d;
    d.type = BodyType::Kinematic;
    d.linearVelocity = {3, 0, 0};
    d.position = {-1, 0, 0};
    const int wall = w.addBox(d, {0.3f, 1, 1});
    Environment e;
    e.keepActive({-2, -2, -2}, {4, 2, 2});
    for (int i = 0; i < 40; ++i) { e.step(kDt, &w); w.step(kDt); }
    const DVec3 x = w.worldPosition(wall);
    const double in = double(e.at(x).velocity.x), ahead = double(e.at({x.x + 0.6, 0, 0}).velocity.x);
    CHECK(std::fabs(in - 3) < 0.6 && ahead > 0.8, "air in the wall %g m/s, ahead %g m/s, wall 3 m/s", in, ahead);

    World z;
    z.params.gravity = {0, 0, 0};
    const int leaf = box(z, {0, 0, 0}, {0.1f, 0.1f, 0.1f}, 5);
    Environment g;
    EnvSource fan;
    fan.position = {-0.5, 0, 0};
    fan.radius = 0.5f;
    fan.wind = {6, 0, 0};
    fan.windRate = 20;
    g.addSource(fan);
    for (int i = 0; i < 120; ++i) { g.step(kDt, &z); z.step(kDt); }
    CHECK(z.linearVelocity(leaf).x > 0.5f && z.linearVelocity(leaf).x < 7, "the fan drives the leaf at %g m/s", double(z.linearVelocity(leaf).x));
}

// Bodies with a heat of their own: warmed by hand, melted, set on fire, burned out; the ledger holds.
static void bodies() {
    World w;
    w.params.gravity = {0, 0, 0};
    Environment e;
    const int iron = box(w, {0, 0, 0}, {0.1f, 0.1f, 0.1f}, 7870), ice = box(w, {3, 0, 0}, {0.05f, 0.05f, 0.05f}, 917), plain = box(w, {6, 0, 0}, {0.05f, 0.05f, 0.05f}, 917);
    EnvBody b;
    b.material = kEnvIron;
    e.bindBody(iron, b);
    b.material = kEnvIce;
    b.temperature = 263.15f;
    e.bindBody(ice, b);
    e.step(kDt, &w);
    const EnvTotals t0 = e.totals();
    const EnvMaterial* m = e.material(kEnvIron);
    const double C = 0.008 * double(m->density) * double(m->heatCapacity);
    e.heatBody(iron, C * 500);
    CHECK(std::fabs(double(e.bodyState(iron).temperature) - 793.15) < 1, "iron at %g K", double(e.bodyState(iron).temperature));
    // cooling: radiation and film, dT/dt = -(e s (T^4 - Ta^4) + h (T - Ta)) A / C; h between 5 and 15
    double T[2] = {793.15, 793.15};
    for (int k = 0; k < 2; ++k)
        for (int i = 0; i < 60 * 60; ++i) T[k] -= (0.7 * 5.670374e-8 * (std::pow(T[k], 4) - std::pow(293.15, 4)) + (k ? 15 : 5) * (T[k] - 293.15)) * 0.24 / C / 60;
    const double latent = 0.001 * 917 * 3.34e5;
    e.heatBody(ice, 0.001 * 917 * 2090 * 10 + 0.5 * latent);
    CHECK(std::fabs(double(e.bodyState(ice).melted) - 0.5) < 0.02, "ice is melted to %g", double(e.bodyState(ice).melted));
    bool melted = false;
    for (int i = 0; i < 60 * 60; ++i) {
        if (i == 60) e.heatBody(ice, 0.6 * latent);
        e.step(kDt, &w);
        for (const EnvEvent& v : e.events()) melted = melted || (v.kind == EnvEvent::BodyMelted && v.body == ice);
    }
    const double cooled = double(e.bodyState(iron).temperature);
    std::printf("iron cube of 793 K after a minute: %.1f K, by hand %.1f .. %.1f K\n", cooled, T[1], T[0]);
    CHECK(cooled > T[1] - 1 && cooled < T[0] + 1, "iron %g K, by hand %g .. %g", cooled, T[1], T[0]);
    CHECK(melted && e.bodyState(ice).melted == 1, "ice did not melt");
    CHECK(!e.bodyState(plain).bound && e.bodyState(iron).bound, "bound?");
    CHECK(std::fabs(e.totals().energy - t0.energy) < 5, "energy drifts by %g J", e.totals().energy - t0.energy);
    w.destroyBody(iron);
    e.step(kDt, &w);
    CHECK(!e.bodyState(iron).bound && std::fabs(e.totals().energy - t0.energy) < 5, "a removed body leaves %g J behind", e.totals().energy - t0.energy);

    // a thin board of wood in the flame of a burner; the budget of bricks is small, the burner keeps its own
    World z;
    z.params.gravity = {0, 0, 0};
    EnvParams q;
    q.maxBricks = 24;
    Environment g(q);
    const int board = box(z, {0, 0.5, 0}, {0.3f, 0.005f, 0.3f}, 500);
    b.material = kEnvWood;
    b.temperature = 293.15f;
    g.bindBody(board, b);
    EnvSource s;
    s.position = {0, 0, 0};
    s.gas = "CH4";
    s.moles = 0.2f;
    g.addSource(s);
    g.params.pushBodies = false;
    g.step(kDt, &z);
    const EnvTotals s0 = g.totals();
    double lit = 0, out = 0;
    for (int i = 0; i < 60 * 60 && out == 0; ++i) {
        if (i < 60) g.ignite({0, 0.3, 0}, 0.4f);
        g.step(kDt, &z);
        for (const EnvEvent& v : g.events()) {
            if (v.kind == EnvEvent::BodyIgnited && v.body == board && lit == 0) lit = i / 60.0;
            if (v.kind == EnvEvent::BodyBurnedOut && v.body == board) out = i / 60.0;
        }
    }
    std::printf("a board of 1 cm over a burner of 160 kW burns after %.1f s, is burned out after %.1f s, %.0f %% left\n", lit, out, double(g.bodyState(board).fuel) * 100);
    CHECK(lit > 0.3 && lit < 60, "the board burns after %g s", lit);
    CHECK(g.bodyState(board).fuel < 0.9f, "%g of the board is left", double(g.bodyState(board).fuel));
    CHECK(worstAtoms(s0, g.totals()) < 1e-6, "atoms %g", worstAtoms(s0, g.totals()));
    CHECK(std::fabs(g.totals().energy - s0.energy) < 1e-6 * g.totals().addedEnergy + 50, "energy drifts by %g J", g.totals().energy - s0.energy);
}

static void nonsense() {
    World w;
    Environment e;
    const float nan = std::numeric_limits<float>::quiet_NaN();
    const int id = box(w, {0, 0, 0}, {0.1f, 0.1f, 0.1f}, 100);
    EnvBody b;
    b.material = 200;
    e.bindBody(id, b);
    CHECK(!e.bodyState(id).bound, "unknown material");
    b.material = kEnvWood;
    b.temperature = nan;
    b.thickness = nan;
    e.bindBody(id, b);
    e.bindBody(-5, b);
    e.bindBody(12345, b);
    e.heatBody(id, double(nan));
    e.heatBody(777, 100);
    e.unbindBody(-1);
    e.explode({double(nan), 0, 0}, 1e6);
    e.explode({0, 0, 0}, -1);
    e.explode({0, 0, 0}, double(nan));
    e.addWake({0, 0, 0}, {nan, 0, 0}, 1);
    e.mapMaterial(3, 250);
    e.refreshSolids({double(nan), 0, 0}, {1, 1, 1});
    for (int i = 0; i < 30; ++i) { if (i == 15) w.destroyBody(id); e.step(kDt, &w); w.step(kDt); }
    CHECK(std::isfinite(e.totals().energy) && !e.bodyState(id).bound, "energy %g", e.totals().energy);
}

// Everything at once, with 1, 2 and 4 threads.
static uint64_t scene(Jobs* jobs) {
    World w;
    BodyDef ground;
    ground.type = BodyType::Static;
    w.addPlane(ground, {0, 1, 0});
    box(w, {1.6, 1, 0}, {0.1f, 1, 2}, 1000, BodyType::Static);
    int id[6];
    for (int i = 0; i < 6; ++i) id[i] = box(w, {-0.6 + 0.45 * (i % 3), 0.2 + 0.41 * (i / 3), 0}, {0.2f, 0.2f, 0.2f}, 500);
    EnvParams p;
    p.maxBricks = 40;
    p.wind = {3, 0, 1};
    p.gust = 0.3f;
    Environment e(p);
    e.setJobs(jobs);
    EnvBody b;
    b.material = kEnvWood;
    for (int i : id) e.bindBody(i, b);
    EnvSource s;
    s.position = {0, 0.15, 0.6};
    s.gas = "C8H18";
    s.moles = 0.03f;
    s.temperature = 420;
    e.addSource(s);
    for (int i = 0; i < 180; ++i) {
        if (i < 40) e.ignite({0, 0.4, 0.6}, 0.4f);
        if (i == 120) e.explode({-2, 0.5, 0}, 2e5);
        e.step(kDt, &w);
        w.step(kDt);
    }
    StateHash h;
    h.u64(e.stateHash());
    h.u64(w.stateHash());
    return h.value();
}
static void sameBits() {
    const uint64_t one = scene(nullptr);
    for (int threads : {2, 4}) {
        Jobs jobs(threads);
        const uint64_t many = scene(&jobs);
        CHECK(many == one, "%d threads give another result", threads);
    }
    std::printf("golden environment and world hash: 0x%016llx\n", (unsigned long long)one);
    CHECK(one == 0x330a4f4800fa61e0ULL, "golden hash changed: 0x%016llx", (unsigned long long)one);
}

static const char* only = nullptr;  // run just this part
template <class F> static void timed(const char* name, F&& f) {
    if (only && std::string(only) != name) return;
    const auto t0 = std::chrono::steady_clock::now();
    f();
    std::printf("  [%s %.2f s]\n", name, std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
}
int main(int argc, char** argv) {
    if (argc > 1) only = argv[1];
    timed("blast", blast);
    timed("drag", drag);
    timed("gale", gale);
    timed("slipstream", slipstream);
    timed("rooms", rooms);
    timed("carrying", carrying);
    timed("bodies", bodies);
    timed("nonsense", nonsense);
    timed("sameBits", sameBits);
    return finish("env_world3d");
}
