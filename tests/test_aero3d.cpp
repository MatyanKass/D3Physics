// The air and the cars: one source of air, wind, side force, slipstream. Against formulas and the
// measured data named at each check; checks of our own tables and fits are called that.
#include <cinttypes>
#include <cmath>
#include <vector>

#include "check.h"
#include "d3/core/detmath.h"
#include "d3/core/jobs.h"
#include "d3/physics/d3/environment.h"
#include "d3/physics/d3/vehicle.h"

using namespace d3;
using namespace d3::phys::dim3;

namespace {
constexpr float kDt = 1.0f / 60.0f;

World flat() { World w; w.params.groundPlane = true; return w; }

// Full throttle on an endless flat road; with `air` the still air of an Environment is stepped too.
float topSpeed(bool air) {
    World w = flat();
    Environment env;
    Vehicle c(w, vehiclePreset(VehiclePreset::Arcade), {0, 0, 0});
    c.input.throttle = 1;
    for (int i = 0; i < 2400; ++i) { c.update(w, kDt); if (air) env.step(kDt, &w); w.step(kDt); }
    return c.state().speed;
}

// Gas, brake and steering on flat ground without an Environment: what old scenes must keep.
void scripted(uint64_t& state, DVec3& at) {
    World w = flat();
    Vehicle c(w, vehiclePreset(VehiclePreset::Arcade), {0, 0.05f, 0});
    for (int i = 0; i < 900; ++i) {
        c.input.throttle = i < 500 ? 1.0f : 0.3f;
        c.input.brake = i > 700 && i < 760 ? 0.8f : 0.0f;
        c.input.steer = i > 300 && i < 420 ? 0.5f : (i > 600 ? -0.3f : 0.0f);
        c.update(w, kDt);
        w.step(kDt);
    }
    state = c.stateHash();
    at = w.position(c.body());
}

constexpr float kPiF = 3.14159265f;

// The speed a coasting car loses in 1 s; with `warm` it drives through cells of the air grid, which it stirs.
float lost(float speed, bool warm) {
    World w = flat();
    EnvParams ep;
    Environment env(ep);
    VehicleDef d = vehiclePreset(VehiclePreset::Arcade);
    d.gearbox.automatic = false;
    Vehicle c(w, d, {0, 0, 0}, {}, {0, 0, speed});
    for (int i = 0; i < 60; ++i) {
        if (warm && i % 6 == 0) for (float z = -2; z < speed + 4; z += 2) env.addHeat({0, 1, z}, 1.5f, 200);
        c.input.gear = 0;
        c.update(w, kDt);
        env.step(kDt, &w);
        w.step(kDt);
    }
    if (warm) CHECK(env.at(moved(w.position(c.body()), {0, 1, 0})).temperature > 293.2f, "the car left the warm cells");
    return speed - w.linearVelocity(c.body()).z;
}

// The force of the air alone: cars in a world without gravity and ground, so no tyre takes part.
// The first one is the car asked about; `ahead` > 0 puts a second one that many metres before it.
Vec3 airForce(const AeroDef& aero, Vec3 velocity, Vec3 wind, float ahead = 0, float* share = nullptr, Vec3* torque = nullptr,
              float wheel = 0, DVec3* com = nullptr, const AeroDef* leader = nullptr) {
    World w;
    w.params.gravity = {};
    EnvParams ep;
    ep.wind = wind; ep.windProfile = 0; ep.shelterLength = 0;
    Environment env(ep);
    VehicleDef d = vehiclePreset(VehiclePreset::Arcade);
    d.aero = aero;
    if (wheel > 0) for (WheelDef& t : d.wheels) t.position.z = t.position.z > 0 ? 0.5f * wheel : -0.5f * wheel;
    std::vector<Vehicle> cars;
    cars.reserve(2);
    cars.emplace_back(w, d, DVec3{0, 50, 0}, Quat{}, velocity);
    if (leader) d.aero = *leader;
    if (ahead > 0) cars.emplace_back(w, d, DVec3{0, 50, double(ahead)}, Quat{}, velocity);
    if (com) *com = w.centerOfMass(cars[0].body());
    for (Vehicle& c : cars) c.update(w, kDt);
    env.step(kDt, &w);
    w.step(kDt);
    // the body moved and turned by the wind a little in that step: put it back
    w.setTransform(cars[0].body(), {0, 50, 0}, {});
    w.setLinearVelocity(cars[0].body(), velocity);
    w.setAngularVelocity(cars[0].body(), {});
    cars[0].update(w, kDt);
    if (share) *share = cars[0].state().airShare;
    if (torque) *torque = cars[0].state().torque;
    return cars[0].state().force;
}

// The slipstream of the library (env_world.cpp): share of the leader's speed left in the air x m behind it, on its axis.
float wakeShare(float dragArea, float x) {
    const float s = std::sqrt(dragArea / (3.6f * kPiF)) + 0.2f * std::cbrt(dragArea * x);
    return dragArea / (4 * kPiF * s * s);
}

// An aero with a side force and nothing else.
AeroDef sideOnly(float drag, float side, float point) {
    AeroDef a;
    a.drag = drag; a.side = side; a.sidePoint = point; a.liftFront = a.liftRear = 0;
    return a;
}
// Air of `speed` m/s that meets a standing car `deg` from ahead, coming from its right (it blows to +X, its left).
Vec3 from(float deg, float speed) {
    float s, c;
    det::sincos(deg * kPiF / 180, s, c);
    return {speed * s, 0, -speed * c};
}

// A car coasting in neutral at 30 m/s through a side wind: place and nose after 3 s.
void crossWind(float wind, double& x, float& nose, bool openDiffs = false) {
    World w = flat();
    EnvParams ep;
    ep.wind = {wind, 0, 0}; ep.windProfile = 0;
    Environment env(ep);
    VehicleDef d = vehiclePreset(VehiclePreset::Arcade);
    d.aero = yawAero(VehiclePreset::Arcade);
    d.gearbox.automatic = false;
    if (openDiffs) d.axleDiff.type = d.centerDiff.type = DiffType::Open;
    Vehicle c(w, d, {0, 0, 0}, {}, {0, 0, 30});
    for (int i = 0; i < 180; ++i) { c.input.gear = 0; c.update(w, kDt); env.step(kDt, &w); w.step(kDt); }
    x = w.position(c.body()).x;
    nose = rotate(w.rotation(c.body()), {0, 0, 1}).x;
}

// The same drive by the textbook linear single-track car, written apart from the library: two axles whose side
// force is 3 mu N / peakAngle per tyre (the brush model at small slip), the air from the rows of the DrivAer
// table with the point of yawAero (0.25 wheelbases where the table has 0.40). No roll, no relaxation.
void bicycle(double wind, double& x, double& yaw) {
    const double m = 1250, Iz = 2100, L = 2.7, zc = 0.05, a = 1.35 - zc, b = 1.35 + zc, dt = 1.0 / 600;
    const double Cf = 3 * 1.6 * m * 9.81 * b / L / 0.15, Cr = 3 * 1.6 * m * 9.81 * a / L / 0.15;
    const double deg[7] = {0, 10, 20, 30, 45, 60, 90}, cfx[7] = {-.114, -.120, -.134, -.148, -.175, -.129, .068};
    const double cfy[7] = {.007, .141, .275, .393, .489, .459, .440}, cmz[7] = {.004, .056, .102, .118, .116, .092, -.025};
    double u = 30, v = 0, r = 0, psi = 0;
    x = 0;
    for (int k = 0; k < 1800; ++k) {
        const double ax = wind - (u * std::sin(psi) + v * std::cos(psi)), az = -(u * std::cos(psi) - v * std::sin(psi));
        const double along = ax * std::sin(psi) + az * std::cos(psi), side = ax * std::cos(psi) - az * std::sin(psi);
        const double beta = std::atan2(std::fabs(side), -along) * 180 / 3.14159265358979, q = 0.6 * (along * along + side * side), sg = side > 0 ? 1 : -1;
        int i = 1;
        while (i < 6 && beta > deg[i]) ++i;
        const double t = (beta - deg[i - 1]) / (deg[i] - deg[i - 1]);
        auto at = [&](const double* c) { return c[i - 1] + t * (c[i] - c[i - 1]); };
        const double Fx = q * 5 * at(cfx), Fy = sg * q * 5 * at(cfy), N = sg * q * 5 * L * at(cmz) * (0.25 / 0.40) - zc * Fy;
        const double Ff = -Cf * std::atan2(v + a * r, u), Fr = -Cr * std::atan2(v - b * r, u);
        v += ((Fy + Ff + Fr) / m - u * r) * dt;
        u += (Fx / m - 0.012 * 9.81 + v * r) * dt;
        r += (N + a * Ff - b * Fr) / Iz * dt;
        psi += r * dt;
        x += (u * std::sin(psi) + v * std::cos(psi)) * dt;
    }
    yaw = psi;
}

// Twenty cars with side forces in a gusty side wind, close enough to sit in each other's wake.
uint64_t field(int threads) {
    Jobs jobs(threads);
    World w = flat();
    w.setJobs(&jobs);
    EnvParams ep;
    ep.wind = {12, 0, 4}; ep.gust = 0.3f;
    Environment env(ep);
    env.setJobs(&jobs);
    std::vector<Vehicle> cars;
    for (int i = 0; i < 20; ++i) {
        VehicleDef d = vehiclePreset(VehiclePreset(i % 4));
        d.aero = yawAero(VehiclePreset(i % 4));
        cars.emplace_back(w, d, DVec3{6.0 * (i % 4), 0.05, 9.0 * (i / 4)}, Quat{}, Vec3{0, 0, 20});
        cars.back().input.throttle = 0.5f; cars.back().input.steer = 0.05f * float(i % 3 - 1);
    }
    float most = 0;
    for (int i = 0; i < 240; ++i) {
        updateVehicles(w, cars.data(), int(cars.size()), kDt, &jobs);
        for (const Vehicle& c : cars) most = maxf(most, c.state().airShare);
        env.step(kDt, &w);
        w.step(kDt);
    }
    CHECK(most > 0.05f, "no car was ever in a slipstream: %g", most);
    uint64_t h = 0;
    for (const Vehicle& c : cars) h = h * 1099511628211ull ^ c.stateHash();
    return h;
}
}  // namespace

int main() {
    // T1. Still air is one air: an Environment without wind must not add a second drag.
    {
        const float alone = topSpeed(false), inAir = topSpeed(true);
        std::printf("top speed: %.3f m/s without Environment, %.3f in its still air\n", double(alone), double(inAir));
        CHECK(std::fabs(inAir - alone) < 0.05f, "top speed %g m/s in still air, %g without it", inAir, alone);
    }
    // T0. A drive without an Environment keeps its bits (recorded before the air was changed).
    {
        uint64_t h = 0;
        DVec3 p;
        scripted(h, p);
        CHECK(h == 0x1201b34ad124b967ull, "state %016" PRIx64, h);
        CHECK(p.x == -117.83220672607422 && p.y == -0.0086543112993240356 && p.z == 504.53292846679688, "at %.17g %.17g %.17g", p.x, p.y, p.z);
    }
    // T1b. Also inside cells of the air grid, which the car stirs itself.
    for (float v : {10.0f, 40.0f}) {
        const float a = lost(v, false), b = lost(v, true);
        CHECK(std::fabs(b - a) < 0.01f * a, "at %g m/s: %g m/s lost in warm cells, %g in none", v, b, a);
    }
    // T2. Behind another car the air comes along: less drag than alone.
    {
        const AeroDef aero = vehiclePreset(VehiclePreset::Arcade).aero;
        const float alone = airForce(aero, {0, 0, 40}, {}).z, behind = airForce(aero, {0, 0, 40}, {}, 10).z;
        const float most = 1 - wakeShare(aero.drag, 10);  // (1 - share)^2 of the drag at least stays
        CHECK(std::fabs(alone / (-0.6f * aero.drag * 1600) - 1) < 1e-3f, "alone: %g N", alone);
        CHECK(behind < 0 && behind / alone < most && behind / alone > most * most * most - 0.01f, "behind / alone = %g", behind / alone);
    }
    // T3. A side wind of 15 m/s on a car that stands: 1/2 rho Cd A v^2, once.
    {
        const float f = airForce(vehiclePreset(VehiclePreset::Arcade).aero, {}, {15, 0, 0}).x;
        CHECK(std::fabs(f / (0.5f * 1.2f * 0.65f * 225) - 1) < 1e-3f, "%g N", f);
    }
    // T4. Our curve table and the axes: at 10 deg the wind tunnel rows of the DrivAer table come back
    // (CFx -0.120, CFy -0.141, CMz -0.056 on 5 m^2 and 2.5 m). A check of table, signs and interpolation only.
    {
        DVec3 com;
        Vec3 T;
        const Vec3 F = airForce(sideOnly(0.57f, 2.2f, 0.40f), {}, from(10, 30), 0, nullptr, &T, 2.5f, &com);
        const float moment = T.y + float(com.z) * F.x - float(com.x) * F.z;  // about the middle between the axles
        const float q = 0.5f * 1.2f * 900;
        CHECK(std::fabs(F.z / (-0.120f * q * 5) - 1) < 0.03f, "along %g N", F.z);
        CHECK(std::fabs(F.x / (0.141f * q * 5) - 1) < 0.03f, "side %g N", F.x);
        CHECK(std::fabs(moment / (0.056f * q * 5 * 2.5f) - 1) < 0.03f, "yaw moment %g N*m", moment);
    }
    // T5. Against cars this curve was not made from: NASA/JPL 1978, full scale. The side area is set from the
    // 20 deg point, the force at 9 deg is the prediction. The van shows the limit of one curve shape.
    {
        struct Car { const char* name; float area, cy9, cy20, within; };
        for (const Car& k : {Car{"Chevette", 1.765f, 0.419f, 0.913f, 0.05f}, Car{"Horizon", 1.906f, 0.413f, 0.893f, 0.05f}, Car{"van", 2.593f, 0.581f, 1.062f, 0.20f}}) {
            const float side = k.cy20 * k.area / 0.625f, measured = k.cy9 * k.area * 0.6f * 900;
            const float f = airForce(sideOnly(0.65f, side, 0.25f), {}, from(9, 30)).x;
            std::printf("%s: side force at 9 deg %.0f N, measured %.0f N\n", k.name, double(f), double(measured));
            CHECK(std::fabs(f / measured - 1) < k.within, "%s: %g N, measured %g N", k.name, f, measured);
        }
    }
    // T6. The air takes energy, never gives: the force never points against the air as it meets the car.
    for (float side : {0.3f, 2.2f, 8.0f}) {
        float worst = 0;
        for (int deg = -180; deg <= 180; ++deg) {
            const Vec3 air = from(float(deg), 30);
            worst = minf(worst, dot(airForce(sideOnly(0.65f, side, 0.25f), {}, air), air));
        }
        CHECK(worst >= -0.01f, "side %g: the force does %g W", side, worst);
    }
    // T7. A side wind turns the nose away from it (the force acts ahead of the middle); mirrored, mirrored.
    {
        double a, b;
        float na, nb;
        crossWind(20, a, na);
        crossWind(-20, b, nb);
        std::printf("side wind 20 m/s at 30 m/s, 3 s: %.2f m, nose %.2f deg\n", a, double(det::atan2(na, 1) * 180 / kPiF));
        CHECK(a > 0.2 && na > 0.001f, "moved %g m, nose %g", a, na);
        CHECK(std::fabs(a + b) < 0.02 * a && std::fabs(na + nb) < 0.02f * na, "not mirrored: %g and %g m, nose %g and %g", a, b, na, nb);
    }
    // T8. The whole car against the single-track formula. With open differentials: the preset's limited-slip ones
    // hold the car against turning (2.3 m and 2.8 deg instead of 3.4 m and 4.3 deg in this wind).
    {
        double x, ref, yaw;
        float nose;
        crossWind(20, x, nose, true);
        bicycle(20, ref, yaw);
        std::printf("open differentials: %.2f m and %.2f deg, single-track formula %.2f m and %.2f deg\n", x, std::asin(double(nose)) * 180 / 3.14159265, ref, yaw * 180 / 3.14159265);
        CHECK(std::fabs(x / ref - 1) < 0.08, "%g m, formula %g m", x, ref);
        CHECK(std::fabs(std::asin(double(nose)) / yaw - 1) < 0.08, "%g rad, formula %g rad", std::asin(double(nose)), yaw);
    }
    // T9. One and three threads, the same bits.
    {
        const uint64_t a = field(1), b = field(3);
        CHECK(a == b, "1 thread %016" PRIx64 ", 3 threads %016" PRIx64, a, b);
    }
    // T10. A FIT, not validation: two 1:10 vans in file, gap 0.5 car lengths, drag of the second -42 % (R4).
    {
        AeroDef a = sideOnly(0.65f, 0, 0);
        a.towDrag = 1.06f;
        const float alone = airForce(a, {0, 0, 30}, {}).z, behind = airForce(a, {0, 0, 30}, {}, 6.75f).z;
        std::printf("6.75 m behind: %.2f of the drag\n", double(behind / alone));
        CHECK(std::fabs(behind / alone - 0.58f) < 0.05f, "%g of the drag", behind / alone);
    }
    // T11. A FIT: front downforce a following F1 car kept in 2019, 55 % at 10 m and 65 % at 20 m (news, R5).
    {
        AeroDef a = sideOnly(0.65f, 0, 0), lead = sideOnly(1.3f, 0, 0);
        a.liftFront = 1; a.dirtyFront = 1.4f;
        const float alone = airForce(a, {0, 0, 40}, {}).y;
        const float x[2] = {10, 20}, keeps[2] = {0.55f, 0.64f};
        for (int i = 0; i < 2; ++i) {
            const float f = airForce(a, {0, 0, 40}, {}, x[i], nullptr, nullptr, 0, nullptr, &lead).y;
            std::printf("%g m behind: %.2f of the front downforce\n", double(x[i]), double(f / alone));
            CHECK(std::fabs(f / alone - keeps[i]) < 0.05f, "%g m: %g kept", x[i], f / alone);
        }
    }
    // T12. The own wake is not a slipstream: alone, in a side wind and with a tail wind faster than the car.
    for (const Vec3 wind : {Vec3{20, 0, 0}, Vec3{0, 0, 40}}) {
        float share = -1;
        const Vec3 f = airForce(sideOnly(0.65f, 2.2f, 0.25f), {0, 0, 10}, wind, 0, &share);
        CHECK(share == 0, "share %g", share);
        CHECK(std::isfinite(f.x), "force %g", f.x);
    }
    return finish("aero3d");
}
