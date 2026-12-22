// Wheels on light loose things: bricks are not shot away, tiles and a plank carry the car, a stone in the air
// gets no more than the wheel can give it. And: a pendulum does not fall asleep where it turns back.
#include <cinttypes>
#include <cmath>
#include <vector>

#include "check.h"
#include "d3/physics/d3/simulation.h"
#include "d3/physics/d3/vehicle.h"

using namespace d3;
using namespace d3::phys::dim3;

namespace {
constexpr float kDt = 1.0f / 60.0f;

int floorOf(World& w) {
    BodyDef f;
    f.type = BodyType::Static;
    f.position = {0, -0.5, 0};
    f.friction = 0.8f;
    return w.addBox(f, {200, 0.5f, 200});
}

// Kinetic energy may only come from the car: its motion before, its engine and gravity. Returns the fastest piece.
float throughWall(VehiclePreset preset, float density, int rays) {
    Simulation s;
    s.governor.params.fixed = 0;
    floorOf(s.world);
    std::vector<PieceDef> ps;
    const float bx = 0.25f, by = 0.1f, d = 0.12f;
    for (int r = 0; r < 10; ++r) {
        auto put = [&](float x, float hx) { PieceDef p; p.position = {x, by * float(2 * r + 1) - 1, 0}; p.half = {hx, by, d}; ps.push_back(p); };
        if (r % 2 == 0) for (int i = 0; i < 10; ++i) put(bx * float(2 * i + 1) - 2.5f, bx);
        else { put(0.5f * bx - 2.5f, 0.5f * bx); for (int i = 1; i < 10; ++i) put(bx * 2 * float(i) - 2.5f, bx); put(2.5f - 0.5f * bx, 0.5f * bx); }
    }
    BodyDef b;
    b.type = BodyType::Static;
    b.position = {0, 1, 0};
    b.density = density;
    auto how = s.fracture().brickWork();
    how.material = kFractureBrick;
    s.fracture().addStructure(b, ps, how);
    Vehicle car(s.world, vehiclePreset(preset), DVec3{0, 0, -30});
    car.def.rays = rays;
    car.input.throttle = 1;
    float top = 0;
    for (int i = 0; i < 360; ++i) {
        if (s.world.position(car.body()).z > 4) { car.input.throttle = 0; car.input.handbrake = 1; }
        car.update(s.world, kDt);
        s.step(kDt);
        for (int k : s.world.bodies()) if (k != car.body() && s.world.position(k).y > -1) top = std::fmax(top, length(s.world.linearVelocity(k)));
    }
    CHECK(s.world.position(car.body()).z > 0, "the car did not get through, z %.2f", s.world.position(car.body()).z);
    return top;
}
}  // namespace

int main() {
    for (VehiclePreset p : {VehiclePreset::Arcade, VehiclePreset::Rally}) for (float density : {500.0f, 1800.0f}) for (int rays : {1, 3}) {
        const float top = throughWall(p, density, rays);
        CHECK(top < 60, "a piece of the wall flies at %.0f m/s", top);  // the car does about 14; before the fix 900 to 2500
    }
    // A tile of 3.2 kg under each wheel. Contacts are springs of contactHertz for the mass they carry, so a light tile
    // under a heavy load sinks by at most F / (m (2 pi f)^2).
    {
        float height[2] = {}, moved = 0, sink = 0;
        for (int with = 0; with < 2; ++with) {
            World w;
            floorOf(w);
            std::vector<int> tiles;
            Vehicle car(w, vehiclePreset(VehiclePreset::Realistic), DVec3{0, with ? 0.06 : 0.0, 0});
            if (with) for (const WheelDef& wd : car.def.wheels) {
                BodyDef t;
                t.type = BodyType::Dynamic;
                t.density = 500;
                t.friction = 0.8f;
                const DVec3 at = w.position(car.body());
                t.position = {at.x + double(wd.position.x), 0.02, at.z + double(wd.position.z)};
                tiles.push_back(w.addBox(t, {0.2f, 0.02f, 0.2f}));
            }
            for (int i = 0; i < 240; ++i) { car.update(w, kDt); w.step(kDt); }
            height[with] = float(w.position(car.body()).y);
            for (int i = 0; i < 60; ++i) { car.update(w, kDt); w.step(kDt); moved = std::fmax(moved, length(w.linearVelocity(car.body()))); }
            for (size_t i = 0; i < tiles.size(); ++i) {
                const float om = 2 * 3.14159265f * w.params.contactHertz, most = car.wheel(int(i)).load / (w.mass(tiles[i]) * om * om), y = float(w.position(tiles[i]).y);
                CHECK(y > 0.02f - most && y < 0.0205f, "tile at %.4f m, may sink by %.4f", double(y), double(most));
                sink = std::fmax(sink, most);
            }
        }
        std::printf("on tiles of 4 cm the car stands %.1f mm higher, moves at %.4f m/s\n", double((height[1] - height[0]) * 1000), double(moved));
        CHECK(height[1] - height[0] > 0.04f - sink && height[1] - height[0] < 0.042f, "the car sinks into the tiles: %.1f mm", double((height[1] - height[0]) * 1000));
        CHECK(moved < 0.02f, "the car does not come to rest on tiles: %.3f m/s", double(moved));
    }
    // Two light planks over a gap of 2 m carry a car that drives across.
    {
        World w;
        BodyDef f;
        f.type = BodyType::Static;
        f.friction = 0.8f;
        f.position = {0, -1, -11}; w.addBox(f, {5, 1, 10});
        f.position = {0, -1, 11}; w.addBox(f, {5, 1, 10});
        VehicleDef def = vehiclePreset(VehiclePreset::Realistic);
        BodyDef p;
        p.type = BodyType::Dynamic;
        p.density = 500;
        p.friction = 0.8f;
        const float x = std::fabs(def.wheels[0].position.x);
        for (float side : {-x, x}) { p.position = {double(side), 0.03, 0}; w.addBox(p, {0.25f, 0.03f, 1.6f}); }
        Vehicle car(w, def, DVec3{0, 0, -8});
        double low = 10;
        const double start = w.position(car.body()).y;
        for (int i = 0; i < 480; ++i) {
            car.input.throttle = w.linearVelocity(car.body()).z < 3 ? 0.3f : 0.0f;
            car.update(w, kDt);
            w.step(kDt);
            if (std::fabs(w.position(car.body()).z) < 5) low = std::fmin(low, w.position(car.body()).y);
        }
        std::printf("over the planks: lowest %.3f m of %.3f, at z %.1f m\n", low, start, w.position(car.body()).z);
        CHECK(w.position(car.body()).z > 3 && low > start - 0.1, "the planks did not carry the car");
    }
    // A pendulum that swings by 3 degrees goes on swinging and does not stop askew.
    for (float l : {0.5f, 1.0f, 3.0f, 10.0f}) {
        World w;
        BodyDef a, b;
        a.type = BodyType::Static;
        const int hook = w.addSphere(a, 0.05f);
        b.type = BodyType::Dynamic;
        b.position = {double(l) * 0.05, -double(l) * 0.99875, 0};
        const int bob = w.addSphere(b, 0.1f);
        CHECK(w.createDistanceJoint(hook, bob, {0, 0, 0}, b.position) >= 0, "no joint");
        for (int i = 0; i < 1200; ++i) {
            w.step(kDt);
            const DVec3 at = w.position(bob);
            if (w.awakeCount() == 0) { CHECK(std::fabs(at.x) < 0.02 * double(l), "a pendulum of %.1f m sleeps at %.3f rad", double(l), at.x / double(l)); break; }
        }
    }
    return finish("vehicle3d_loose");
}
