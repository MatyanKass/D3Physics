// Both vehicles in the engine: they stand level, drive, turn, brake and stay upright, and the drawn tyres
// do not come through the drawn body. How to run it: README.md.
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iterator>

#include "vehicles.h"

using namespace d3;
using namespace d3::phys::dim3;

int bad = 0;
#define CHECK(c) do { if (!(c)) { ++bad; std::printf("  FAILED %s\n", #c); } } while (0)

// Raises the drawn wheel until a triangle of the body lies more than 5 mm inside of it, m
float roomAbove(const models::Model& m, const WheelDef& w, float most) {
    auto at = [&](const models::Part& p, const models::Vertex& v) { const float s = p.scale / 32767; return Vec3{p.centre[0] + v.p[0] * s, p.centre[1] + v.p[1] * s, p.centre[2] + v.p[2] * s}; };
    std::vector<float> radius(41, 0.0f);     // of the wheel at x = -0.2 .. 0.2 m
    for (const models::Part& p : m.parts) if (p.kind == models::Part::Wheel) for (uint32_t i = 0; i < p.lods[0].vertices; ++i) {
        const Vec3 q = at(p, m.vertices[p.lods[0].firstVertex + i]); const int k = int(std::lround(double(q.x) * 100)) + 20;
        if (k >= 0 && k <= 40) radius[size_t(k)] = std::max(radius[size_t(k)], std::hypot(q.y, q.z));
    }
    for (size_t k = 1; k <= 20; ++k) radius[k] = std::max(radius[k], radius[k - 1]);        // as wide as anything further out
    for (size_t k = 40; k-- > 21;) radius[k] = std::max(radius[k], radius[k + 1]);
    CHECK(std::fabs(radius[20] - w.radius) < 0.02f);
    const models::Part& p = m.parts[0]; const models::Lod& l = p.lods[0]; float room = most; const char* name = ""; Vec3 at0{};
    for (const models::Range& r : l.ranges) for (uint32_t i = r.first; i < r.first + r.count; i += 3) {
        Vec3 q[3]; for (uint32_t k = 0; k < 3; ++k) q[k] = at(p, m.vertices[l.firstVertex + m.indices[i + k]]);
        if (q[0].y < w.position.y + 0.1f) continue;    // axles and springs move with the wheel
        for (int a = 0; a <= 6; ++a) for (int b = 0; a + b <= 6; ++b) {
            const Vec3 x = q[0] * (a / 6.0f) + q[1] * (b / 6.0f) + q[2] * ((6 - a - b) / 6.0f) - w.position;
            const int k = int(std::lround(double(x.x) * 100)) + 20; if (k < 0 || k > 40) continue;
            const float rr = radius[size_t(k)] - 0.005f; if (rr <= 0 || std::fabs(x.z) > rr) continue;
            { const float up = std::max(0.0f, x.y - std::sqrt(rr * rr - x.z * x.z)); if (up < room) { room = up; name = models::material(r.material).name; at0 = x + w.position; } }
        }
    }
    if (room < most) std::printf("  nearest: %s at %.2f %.2f %.2f\n", name, double(at0.x), double(at0.y), double(at0.z));
    return room;
}

void drive(const models::Model& m, const VehicleDef& def, float least) {
    std::printf("%s\n", m.name.c_str());
    for (size_t i = 0; i < 4; i += 2) { const float room = roomAbove(m, def.wheels[i], 0.4f); std::printf("  room above tyre %zu: %.3f m, bump %.3f m\n", i, double(room), double(def.wheels[i].bump)); CHECK(room >= least); }
    World w; w.params.groundPlane = true;
    BodyDef at; at.position = {0, 0.05, 0};
    const int body = models::makeBody(w, m, def.chassis, at); CHECK(body >= 0); if (body < 0) return;
    Vehicle car(w, def, body); const float dt = 1.0f / 60; float most = 0;
    auto run = [&](float s) { for (int i = 0; i < int(s * 60 + 0.5f); ++i) { car.update(w, dt); w.step(dt); for (int k = 0; k < 4; ++k) most = std::max(most, car.wheel(k).travel); } };
    auto up = [&] { Vec3 u, f; DVec3 a, b; Quat q; car.wheelPose(w, 0, a, q); car.wheelPose(w, 1, b, q); (void)u; (void)f; return double(std::fabs(float(a.y - b.y))); };
    run(3);
    DVec3 hub; Quat turn; car.wheelPose(w, 0, hub, turn);
    std::printf("  at rest: hub %.3f m high (drawn %.3f), left/right %.3f m\n", hub.y, double(def.wheels[0].position.y), up()); CHECK(std::fabs(hub.y - double(def.wheels[0].position.y)) < 0.03 && up() < 0.005);
    car.input.throttle = 1; float t = 0; while (car.state().speed < 27.8f && t < 30) { run(1.0f / 60); t += 1.0f / 60; }
    std::printf("  0-100 km/h in %.1f s", double(t)); CHECK(t < 15);
    run(10); std::printf(", after 10 s more %.0f km/h\n", double(car.state().speed) * 3.6);
    car.input.steer = 1; run(3); std::printf("  full lock at speed: %d wheels on the ground, hubs differ by %.2f m\n", car.state().wheelsOnGround, up()); CHECK(car.state().wheelsOnGround >= 3 && up() < 0.5);
    car.input.steer = 0; car.input.throttle = 0; car.input.brake = 1; car.def.assist.autoReverse = false; t = 0; while (car.state().speed > 0.5f && t < 20) { run(1.0f / 60); t += 1.0f / 60; }
    std::printf("  stops in %.1f s\n", double(t)); CHECK(t < 12);
    std::printf("  highest wheel so far %.3f m above rest", double(most)); most = 0;
    for (float h : {0.5f, 1.5f}) {
        at.position = {0, double(h), 50}; Vehicle jump(w, def, models::makeBody(w, m, def.chassis, at)); most = 0;
        for (int i = 0; i < 180; ++i) { jump.update(w, dt); w.step(dt); for (int k = 0; k < 4; ++k) most = std::max(most, jump.wheel(k).travel); }
        std::printf(", after a fall of %.1f m %.3f m", double(h), double(most)); w.destroyBody(jump.body());
    }
    std::printf("\n");
}

int main(int argc, char** argv) {
    std::ifstream f(argc > 1 ? argv[1] : "build/models/models.bin", std::ios::binary);
    const std::vector<char> b((std::istreambuf_iterator<char>(f)), {});
    models::Library l; if (!models::load(l, reinterpret_cast<const uint8_t*>(b.data()), b.size())) { std::printf("no models.bin: bake first\n"); return 1; }
    for (const models::Model& m : l.models) { if (m.name == "coupe") drive(m, vehiclePreset(VehiclePreset::Arcade), models::kCoupeRoom); if (m.name == "pickup") drive(m, models::pickupDef(), models::kPickupRoom); if (m.name == "lorry") drive(m, models::lorryDef(), models::kLorryRoom); if (m.name == "buggy") drive(m, models::buggyDef(), models::kBuggyRoom); }
    std::printf("%s\n", bad ? "FAILED" : "ok");
    return bad != 0;
}
