// Air of the 3D environment against laws it does not contain: a still atmosphere, p V = n R T,
// exact counts of atoms, plume correlations, the shift of a cloud in the wind.
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <limits>

#include "check.h"
#include "d3/core/jobs.h"
#include "d3/physics/d3/environment.h"

using namespace d3;
using namespace d3::phys::dim3;

static const float kDt = 1.0f / 60;

static double worstAtoms(const EnvTotals& a, const EnvTotals& b) {
    double w = 0;
    for (size_t i = 0; i < a.atoms.size(); ++i) w = std::max(w, std::fabs(a.atoms[i] - b.atoms[i]));
    return w;
}
// Walls of stone one cell thick around the box, which lies on the grid.
static void room(Environment& e, DVec3 lo, DVec3 hi, uint8_t m = kEnvStone) {
    const double h = double(e.params.cellSize);
    e.setSolid({lo.x - h, lo.y - h, lo.z - h}, {hi.x + h, hi.y + h, hi.z + h}, m);
    e.setSolid(lo, hi, 0);
    e.keepActive(lo, hi);
}
static uint8_t foam(Environment& e) { return uint8_t(e.addMaterial({"foam", 0.0f, 100, 1000, 0.0f, 0, 0, 0, 0, {}})); }  // takes no heat
// fn(centre, temperature, velocity at the lower faces) over all cells with air
template <class F> static void cells(const Environment& e, F&& fn) {
    const double h = double(e.params.cellSize);
    for (int b = 0; b < e.brickCount(); ++b) {
        const EnvBrickView v = e.brick(b);
        for (int c = 0; c < 512; ++c) {
            const DVec3 p{v.origin.x + ((c & 7) + 0.5) * h, v.origin.y + (((c >> 3) & 7) + 0.5) * h, v.origin.z + ((c >> 6) + 0.5) * h};
            if (e.solidAt(p) == 0) fn(p, v.temperature[c], Vec3{v.velocity[0][c], v.velocity[1][c], v.velocity[2][c]});
        }
    }
}
static double maxSpeed(const Environment& e) {
    double m = 0;
    cells(e, [&](const DVec3&, float, Vec3 v) { m = std::max(m, double(std::max({std::fabs(v.x), std::fabs(v.y), std::fabs(v.z)}))); });
    return m;
}

static void stillAir() {
    for (int k = 0; k < 4; ++k) {
        EnvParams p;
        if (k == 1) { p.ambientTemperature = 250; p.ambientPressure = 70000; }
        if (k == 2) { p.ambientTemperature = 320; p.ambientOxygen = 0.3f; p.cellSize = 0.1f; }
        if (k == 3) p.quality = 0;
        Environment e(p);
        const double s = 8.0 * double(p.cellSize);
        e.keepActive({-s, 0, 0}, {s, 2 * s, s});
        for (int i = 0; i < 120; ++i) e.step(kDt);
        CHECK(e.brickCount() == 4, "bricks %d", e.brickCount());
        CHECK(maxSpeed(e) == 0 && e.stats().maxOverpressure == 0, "case %d: ordinary air moved by itself: %g m/s", k, maxSpeed(e));
        const AirSample a = e.at({0.1, 0.1, 0.1});
        CHECK(std::fabs(a.temperature - p.ambientTemperature) < 0.02f, "T %g", double(a.temperature));
        const double rho = double(p.ambientPressure) / (8.314462618 * double(p.ambientTemperature)) * (double(p.ambientOxygen) * 0.031998 + (1 - double(p.ambientOxygen)) * 0.028014);
        CHECK(std::fabs(double(a.density) - rho) < 1e-3 * rho, "density %g against %g", double(a.density), rho);
    }
    Environment e;  // nothing kept: the bricks go away again
    e.addHeat({1, 1, 1}, 0.3f, 50);
    CHECK(e.brickCount() >= 1, "no brick woke up");
    for (int i = 0; i < 400; ++i) e.step(kDt);
    CHECK(e.brickCount() == 0, "%d bricks are left after a breath of warm air", e.brickCount());
}

// Warm above cold stays; cold above warm turns over.
static void layers() {
    double speed[2];
    for (int k = 0; k < 2; ++k) {
        EnvParams p;
        p.mixing = 0;
        Environment e(p);
        room(e, {0, 0, 0}, {2, 2, 2}, foam(e));
        for (int y = 0; y < 8; ++y)
            for (int z = 0; z < 8; ++z)
                for (int x = 0; x < 8; ++x) e.addHeat({(x + 0.5) * 0.25, (y + 0.5) * 0.25, (z + 0.5) * 0.25}, 0, 40.0 * (k ? 7 - y : y));  // 2.7 K per layer
        if (k) e.addHeat({0.6, 0.4, 0.6}, 0, 100);
        for (int i = 0; i < 300; ++i) e.step(kDt);
        speed[k] = maxSpeed(e);
    }
    std::printf("layers: stable %.4f m/s, unstable %.3f m/s\n", speed[0], speed[1]);
    CHECK(speed[0] < 0.02, "stratified air moves at %g m/s", speed[0]);
    CHECK(speed[1] > 0.2, "cold air above warm air only moves at %g m/s", speed[1]);
}

// Heat in a closed box: dp = (gamma - 1) Q / V, no atom and no joule lost.
static void sealedBox() {
    Environment e;
    room(e, {0, 0, 0}, {2, 2, 2}, foam(e));
    const EnvTotals t0 = e.totals();
    e.addHeat({0.7, 0.5, 1.1}, 0.4f, 40000);
    e.addGas({1.4, 1.5, 0.6}, 0.3f, "CO2", 5, 293.15f);
    double mean = 0;
    for (int i = 0; i < 120; ++i) e.step(kDt);
    int n = 0;
    double heat = 0;
    CHECK(e.brickCount() == 1, "a shut room woke %d bricks outside", e.brickCount() - 1);
    cells(e, [&](const DVec3& p, float T, Vec3) { mean += double(e.at(p).overpressure); heat += 1 / double(T); ++n; });
    mean /= n;
    const EnvTotals t1 = e.totals();
    // the same gas by hand: moles and cp of N2, O2, CO2 at constant volume
    const double V = 8, n0 = 101325 / (8.314462618 * 293.15) * V;
    const double T0 = 293.15, T1 = n / heat;  // equal pressure everywhere: the mean by moles is the harmonic one by volume
    const double p1 = (n0 + 5) * 8.314462618 * T1 / V;
    std::printf("sealed box: mean overpressure %.0f Pa, from p V = n R T %.0f Pa, mean T %.2f K, walls took %.0f J\n", mean, p1 - 101325, T1, t1.solidEnergy - t0.solidEnergy);
    CHECK(std::fabs(mean - (p1 - 101325)) < 0.01 * (p1 - 101325), "pressure of the solver and gas law differ");
    // gas that is pushed in brings n R T of work with it
    const double cv = n0 * (29.1 - 8.314) + 5 * (37.1 - 8.314), dT = (40000 + 5 * 8.314462618 * T0 - (t1.solidEnergy - t0.solidEnergy) - (t1.ventedEnergy - t0.ventedEnergy)) / cv;
    CHECK(std::fabs(T1 - (T0 + dT)) < 0.01 * dT, "mean temperature %g, by hand %g", T1, T0 + dT);
    CHECK(worstAtoms(t0, t1) == 0, "atoms changed by %g mol", worstAtoms(t0, t1));
    CHECK(std::fabs(t1.energy - t0.energy) < 0.05, "energy changed by %g J of 40000", t1.energy - t0.energy);
    CHECK(std::fabs(e.moles("CO2") - 5) < 1e-3, "CO2 %g", e.moles("CO2"));
}

// A steady heater: speed and temperature on the axis of a plume, B. McCaffrey, NBSIR 79-1910 (1979):
// u = 1.1 Q^(1/3) z^(-1/3), dT / T0 = (1.1 / (0.9 sqrt(2 g)))^2 (z / Q^(2/5))^(-5/3), Q in kW, z in m.
static void plume() {
    EnvParams p;
    p.maxBricks = 700;
    Environment e(p);
    EnvSource s;
    s.position = {0, 0.5, 0};
    s.radius = 0.4f;
    s.heat = 50000;
    e.addSource(s);
    double u[3] = {}, dT[3] = {};
    int n = 0;
    for (int i = 0; i < 600; ++i) {
        e.step(kDt);
        if (i < 360) continue;
        ++n;
        for (int k = 0; k < 3; ++k) {  // the plume sways: take the best place of a small patch
            double bu = 0, bt = 0;
            for (double x = -0.75; x <= 0.8; x += 0.25) for (double z = -0.75; z <= 0.8; z += 0.25) { const AirSample a = e.at({x, 0.5 + 2.0 + k, z}); bu = std::max(bu, double(a.velocity.y)); bt = std::max(bt, double(a.temperature) - 293.15); }
            u[k] += bu; dT[k] += bt;
        }
    }
    for (int k = 0; k < 3; ++k) {
        const double z = 2.0 + k, Q = 50, uu = 1.1 * std::pow(Q, 1 / 3.0) * std::pow(z, -1 / 3.0), tt = 293.15 * std::pow(1.1 / (0.9 * std::sqrt(2 * 9.81)), 2) * std::pow(z / std::pow(Q, 0.4), -5 / 3.0);
        std::printf("plume 50 kW, %.0f m up: %.2f m/s (McCaffrey %.2f), +%.0f K (%.0f)\n", z, u[k] / n, uu, dT[k] / n, tt);
        CHECK(u[k] / n > 0.6 * uu && u[k] / n < 1.6 * uu, "plume speed %g against %g", u[k] / n, uu);
        CHECK(dT[k] / n > 0.4 * tt && dT[k] / n < 2.5 * tt, "plume temperature %g against %g", dT[k] / n, tt);
    }
}

// Bricks that come and go must not change what happens.
static void sparseIsDense() {
    double height[2], speed[2], hot[2];
    int bricks[2];
    for (int k = 0; k < 2; ++k) {
        Environment e;
        if (k) e.keepActive({-4, -2, -4}, {4, 10, 4});
        e.addHeat({0.1, 1.1, 0.1}, 0.6f, 2e5);
        for (int i = 0; i < 120; ++i) e.step(kDt);
        double w = 0, y = 0;
        hot[k] = 0;
        cells(e, [&](const DVec3& p, float T, Vec3) { const double d = std::max(0.0, double(T) - 294); w += d; y += d * p.y; hot[k] = std::max(hot[k], double(T)); });
        height[k] = y / w - 1.1;
        speed[k] = maxSpeed(e);
        bricks[k] = e.brickCount();
    }
    std::printf("sparse %d bricks: rose %.3f m, %.3f m/s, %.1f K; dense %d bricks: %.3f m, %.3f m/s, %.1f K\n", bricks[0], height[0], speed[0], hot[0], bricks[1], height[1], speed[1], hot[1]);
    CHECK(bricks[0] * 4 < bricks[1], "not sparse");
    CHECK(std::fabs(height[0] - height[1]) < 0.04 * height[1], "height %g and %g", height[0], height[1]);
    CHECK(std::fabs(speed[0] - speed[1]) < 0.05 * speed[1], "speed %g and %g", speed[0], speed[1]);
    CHECK(std::fabs(hot[0] - hot[1]) < 0.05 * (hot[1] - 293), "temperature %g and %g", hot[0], hot[1]);
}

// The wind carries a cloud at its own speed, and counts stay exact while bricks come and go.
static void cloudInWind() {
    EnvParams p;
    p.wind = {4, 0, 0};
    p.windProfile = 0;
    p.gravity = {0, 0, 0};
    Environment e(p);
    e.addGas({1, 1, 1}, 0.6f, "CO", 4, 293.15f);
    const EnvTotals t0 = e.totals();
    auto centre = [&](double& spread) {
        double w = 0, x = 0, xx = 0;
        // through the public samples: density of CO is not visible, the share of oxygen is
        for (double px = -4; px < 16; px += 0.25) for (double py = -1; py < 3; py += 0.25) for (double pz = -1; pz < 3; pz += 0.25) {
            const double d = 0.2095 - double(e.at({px + 0.125, py + 0.125, pz + 0.125}).oxygen);
            if (d < 1e-5) continue;
            w += d; x += d * px; xx += d * px * px;
        }
        spread = std::sqrt(std::max(0.0, xx / w - x / w * x / w));
        return x / w;
    };
    double s0, s1;
    const double x0 = centre(s0);
    for (int i = 0; i < 120; ++i) e.step(kDt);
    const double x1 = centre(s1);
    const EnvTotals t1 = e.totals();
    std::printf("cloud: moved %.3f m in 2 s of 4 m/s wind, width %.2f -> %.2f m, %d bricks\n", x1 - x0, s0, s1, e.brickCount());
    CHECK(std::fabs(x1 - x0 - 8) < 0.25, "the cloud moved %g m instead of 8", x1 - x0);
    CHECK(s1 < 3 * s0, "the cloud smeared out from %g to %g m", s0, s1);
    CHECK(worstAtoms(t0, t1) == 0, "atoms %g", worstAtoms(t0, t1));
}

static void heavyAndLight() {
    double y[2];
    for (int k = 0; k < 2; ++k) {
        Environment e;
        e.addGas({1, 3, 1}, 0.5f, k ? "H2" : "CO2", 10, 293.15f);
        for (int i = 0; i < 60; ++i) e.step(kDt);
        double w = 0, s = 0;
        for (double px = -3; px < 5; px += 0.25) for (double py = -3; py < 9; py += 0.25) for (double pz = -3; pz < 5; pz += 0.25) {
            const double d = 0.2095 - double(e.at({px + 0.125, py + 0.125, pz + 0.125}).oxygen);
            if (d > 1e-5) { w += d; s += d * (py + 0.125); }
        }
        y[k] = s / w - 3;
    }
    std::printf("after 1 s carbon dioxide is %.2f m lower, hydrogen %.2f m higher\n", -y[0], y[1]);
    CHECK(y[0] < -0.3 && y[1] > 0.3, "CO2 %g, H2 %g", y[0], y[1]);
}

// A room with a doorway: shut it holds the pressure, open it breathes out.
static void door() {
    Environment e;
    room(e, {0, 0, 0}, {2, 2, 2}, foam(e));
    e.setSolid({2, 0, 0.5}, {2.25, 1.5, 1.5}, 0);
    const int id = e.addDoor({2.1, 0, 0.5}, {2.15, 1.5, 1.5}, 0);
    CHECK(id == 0, "door %d", id);
    e.addHeat({1, 0.6, 1}, 0.6f, 30000);
    for (int i = 0; i < 30; ++i) e.step(kDt);
    const double shut = double(e.at({1, 1, 1}).overpressure), out = double(e.at({2.6, 1.4, 1}).velocity.x);
    e.setDoor(id, 1);
    EnvSource s;
    s.position = {0.6, 0.5, 1};
    s.heat = 5000;
    e.addSource(s);
    double open = 0, top = 0, low = 0;
    for (int i = 0; i < 900; ++i) {
        e.step(kDt);
        if (i < 600) continue;
        open += double(e.at({1, 1, 1}).overpressure) / 300;
        for (double z = 0.6; z < 1.5; z += 0.25) { top += double(e.at({2.1, 1.4, z}).velocity.x) / 1200; low += double(e.at({2.1, 0.1, z}).velocity.x) / 1200; }
    }
    std::printf("door: shut %.0f Pa, open %.2f Pa; through it %.2f m/s above, %.2f m/s below\n", shut, open, top, low);
    CHECK(shut > 1000 && std::fabs(open) < 20, "pressure %g shut, %g open", shut, open);
    CHECK(std::fabs(out) < 0.01, "air passes the shut door at %g m/s", out);
    CHECK(top > 0.1 && low < -0.05, "warm air should leave above (%g) and cold air enter below (%g)", top, low);
}

static uint64_t busyScene(int threads, float quality, double* ms = nullptr) {
    Jobs jobs(threads);
    EnvParams p;
    p.quality = quality;
    p.maxBricks = 200;
    Environment e(p);
    e.setJobs(&jobs);
    e.setSolid({-2, -0.25, -2}, {2, 0, 2}, kEnvStone);
    e.setSolid({0.5, 0, 0.5}, {1, 0.75, 1}, kEnvWood);
    EnvSource s;
    s.position = {-0.6, 0.3, 0.1};
    s.gas = "CH4";
    s.moles = 0.1f;
    e.addSource(s);
    e.addHeat({0.2, 1, 0.3}, 0.5f, 1e5);
    double t = 0;
    for (int i = 0; i < 90; ++i) {
        if (i < 30) { e.ignite({-0.6, 0.6, 0.1}, 0.3f); e.ignite({0.7, 0.5, 0.4}, 0.3f); }
        e.step(kDt);
        t += double(e.stats().msTotal);
    }
    if (ms) *ms = t / 90;
    return e.stateHash();
}
static void sameBits() {
    for (float q : {1.0f, 0.4f, 0.0f}) {
        const uint64_t one = busyScene(1, q);
        for (int t : {2, 4}) CHECK(busyScene(t, q) == one, "quality %g: %d threads give other bits", double(q), t);
        if (q == 1.0f) {
            std::printf("golden environment hash: 0x%016llx\n", static_cast<unsigned long long>(one));
            CHECK(one == 0xab983743fbf1b4f7ULL, "golden hash changed: 0x%016llx", static_cast<unsigned long long>(one));
        }
    }
    Environment e;
    e.addHeat({0, 1, 0}, 0.5f, 1e5);
    for (int i = 0; i < 20; ++i) e.step(kDt);
    Environment copy(e), other;
    other = e;
    CHECK(copy.stateHash() == e.stateHash(), "a copy differs");
    for (int i = 0; i < 40; ++i) { e.step(kDt); copy.step(kDt); }
    CHECK(copy.stateHash() == e.stateHash(), "a copy goes another way");
    CHECK(other.stateHash() != e.stateHash(), "the copy was not independent");
    Environment m(std::move(copy));
    m.step(kDt);
    e.step(kDt);
    CHECK(m.stateHash() == e.stateHash(), "moved object differs");
}

static void nonsense() {
    const float nan = std::numeric_limits<float>::quiet_NaN(), inf = std::numeric_limits<float>::infinity();
    const double dn = double(nan);
    EnvParams bad;
    bad.cellSize = nan; bad.quality = nan; bad.ambientTemperature = nan; bad.ambientPressure = -5; bad.ambientOxygen = 7;
    Environment b(bad);
    b.addHeat({0, 0, 0}, 0.5f, 1000);
    b.step(kDt);
    CHECK(std::isfinite(b.at({0, 0, 0}).temperature), "bad parameters");
    Environment e;
    const DVec3 wrong[3] = {{dn, 0, 0}, {double(inf), 0, 0}, {1e300, 0, 0}};
    for (const DVec3& p : wrong) {
        e.addHeat(p, 1, 1000); e.addGas(p, 1, "CO2", 1); e.ignite(p, 1); e.addWind(p, 1, {1, 0, 0}); e.spray(p, 1, 1); e.explode(p, 1e6);
        e.setSolid(p, {1, 1, 1}, 1); e.setSolid({0, 0, 0}, p, 1); e.addDoor(p, p, 0); e.keepActive(p, {1, 1, 1}); e.addWake(p, {10, 0, 0}, 1);
        e.electrolyse(p, 100, 2); e.photosynthesise(p, 100);
        CHECK(std::isfinite(e.at(p).temperature) && e.solidAt(p) == 0 && e.solidTemperature(p) == 0 && e.opticalDepth(p, {0, 0, 0}) == 0, "sample at nowhere");
        (void)e.windAt(p);
    }
    e.addHeat({0, 0, 0}, nan, dn); e.addHeat({0, 0, 0}, -1, 100); e.addHeat({0, 0, 0}, inf, 100);
    CHECK(!e.addGas({0, 0, 0}, 1, "unobtainium", 1) && !e.addGas({0, 0, 0}, 1, "CO2", -1) && !e.addGas({0, 0, 0}, 1, "iron", 1) && !e.addGas({0, 0, 0}, 1, "CO2", dn), "nonsense gas");
    e.addWind({0, 0, 0}, 1, {nan, 0, 0});
    e.explode({0, 0, 0}, -1);
    e.setSolid({0, 0, 0}, {1, 1, 1}, 200);
    e.setSource(77, {}); e.removeSource(-3); e.setDoor(5, 1); e.unbindBody(-1); e.heatBody(3, 100); e.bindBody(-5, {});
    CHECK(e.addMaterial({"x", nan, 1, 1, 0, 0, 0, 0, 0, {}}) == 0 && e.addMaterial({"x", 1, 0, 1, 0, 0, 0, 0, 0, {}}) == 0 && e.addMaterial({"x", 1, 1, 1, 0, 0, 0, 0, 0, {{"nothing", 1}}}) == 0, "bad material accepted");
    CHECK(e.material(0) == nullptr && e.material(-1) == nullptr && e.material(99) == nullptr && e.material(kEnvWood) != nullptr, "material()");
    EnvSource s;
    s.position = {dn, 0, 0}; s.radius = nan; s.moles = inf; s.heat = nan; s.gas = "CO2"; s.temperature = nan; s.wind = {nan, 0, 0}; s.windRate = nan;
    e.addSource(s);
    e.step(0); e.step(-1); e.step(nan); e.step(inf);
    for (int i = 0; i < 10; ++i) e.step(kDt);
    e.params.wind = {nan, 0, 0}; e.params.gust = nan; e.params.quality = 9; e.params.gravity = {0, nan, 0};
    e.step(kDt);
    e.params = EnvParams{};
    for (int i = 0; i < 10; ++i) e.step(kDt);
    CHECK(std::isfinite(e.stats().maxSpeed) && std::isfinite(e.totals().energy), "nonsense got inside");
    CHECK(e.brick(-1).temperature == nullptr && e.brick(100000).temperature == nullptr, "brick()");
    PropertyRegistry reg;
    e.registerProperties(reg, "env/");
    reg.set("env/quality", 0.5);
    CHECK(reg.find("env/quality") != nullptr && e.params.quality == 0.5f, "properties");
}

static void budget() {
    EnvParams p;
    p.maxBricks = 20;
    Environment e(p);
    e.addHeat({0, 1, 0}, 0.8f, 2e6);
    for (int i = 0; i < 120; ++i) e.step(kDt);
    CHECK(e.brickCount() <= 20, "%d bricks of 20", e.brickCount());
    e.addHeat({40, 1, 0}, 0.3f, 1e5);  // something new still finds a place
    CHECK(e.at({40, 1, 0}).inGrid && e.brickCount() <= 20, "a full grid takes nothing new");
}

template <class F> static void timed(const char* name, F&& f) {
    const auto t0 = std::chrono::steady_clock::now();
    f();
    std::printf("  [%s %.2f s]\n", name, std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
}
int main() {
    timed("stillAir", stillAir);
    timed("layers", layers);
    timed("sealedBox", sealedBox);
    timed("plume", plume);
    timed("sparseIsDense", sparseIsDense);
    timed("cloudInWind", cloudInWind);
    timed("heavyAndLight", heavyAndLight);
    timed("door", door);
    timed("nonsense", nonsense);
    timed("budget", budget);
    timed("sameBits", sameBits);
    return finish("env_flow3d");
}
