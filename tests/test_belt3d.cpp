// Conveyor belts: surfaceVelocity is given in the frame of the body, whatever its axes of inertia are.
#include "check.h"
#include "../d3physics/src/d3/world_impl.h"
#include "d3/physics/d3/vehicle.h"
#include "d3/physics/d3/world.h"

using namespace d3;
using namespace d3::phys::dim3;

int main() {
    constexpr float dt = 1.0f / 60.0f;
    // A deck with a belt on a long keel that lies across the frame of the body: 30 degrees off, so the
    // axes of inertia are, too. What rides on the deck must reach the speed of the belt.
    auto ferry = [](World& w, float keel, float yaw, BodyType type) {
        w.params.groundPlane = true;
        BodyDef d;
        d.type = type;
        d.position = {0, 0.5, 0};
        d.rotation = {0, det::sin(yaw / 2), 0, det::cos(yaw / 2)};
        const int b = w.createBody(d);
        ShapeDef s;
        s.density = 4000;
        s.friction = 1;
        s.rotation = {0, det::sin(keel / 2), 0, det::cos(keel / 2)};
        w.attachBox(b, s, {12, 0.5f, 3});
        s.rotation = {};
        s.position = {0, 0.75f, 0};
        s.density = 100;
        s.surfaceVelocity = {1.5f, 0, 0.5f};
        w.attachBox(b, s, {8, 0.25f, 8});
        return b;
    };
    for (BodyType type : {BodyType::Static, BodyType::Kinematic, BodyType::Dynamic})
        for (float keel : {0.0f, 0.5f, -1.0f})
            for (float yaw : {0.0f, 0.7f}) {
                World w;
                const int b = ferry(w, keel, yaw, type);
                const Quat axes = w.data().get(b)->axes;
                CHECK(type != BodyType::Dynamic || keel == 0 || length(rotate(axes, {1, 0, 0}) - Vec3{1, 0, 0}) > 0.3f, "the axes of inertia should lie across the body");
                BodyDef d;
                d.position = {0, 1.8, 0};
                d.friction = 1;
                d.density = 100;
                const int box = w.addBox(d, {0.3f, 0.3f, 0.3f});
                for (int i = 0; i < 120; ++i) w.step(dt);
                const Vec3 v = w.linearVelocity(box) - w.linearVelocity(b), want = rotate(w.rotation(b), {1.5f, 0, 0.5f});
                CHECK(length(v - want) < 0.02f, "type %d keel %g yaw %g: a box on the belt goes %g %g %g, the belt %g %g %g", int(type), double(keel), double(yaw), double(v.x), double(v.y), double(v.z), double(want.x), double(want.y), double(want.z));
            }

    // the wheels of a braked car are carried the same way
    for (float keel : {0.0f, 0.5f}) {
        World w;
        const int b = ferry(w, keel, 0.7f, BodyType::Dynamic);
        VehicleDef d = vehiclePreset(VehiclePreset::Realistic);
        d.brakeTorque = 6000;
        for (WheelDef& q : d.wheels) q.brake = 1;
        Vehicle car(w, d, {0, 1.55, 0});
        car.input.brake = 1;
        car.input.handbrake = 1;
        for (int i = 0; i < 180; ++i) { car.update(w, dt); w.step(dt); }
        const Vec3 v = w.linearVelocity(car.body()) - w.linearVelocity(b), want = rotate(w.rotation(b), {1.5f, 0, 0.5f});
        CHECK(length(v - want) < 0.05f, "keel %g: a braked car on the belt goes %g %g %g, the belt %g %g %g", double(keel), double(v.x), double(v.y), double(v.z), double(want.x), double(want.y), double(want.z));
    }
    return finish("belt3d");
}
