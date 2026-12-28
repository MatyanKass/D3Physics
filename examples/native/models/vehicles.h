// Optional, needs the engine: the bodies of the drawn vehicles in the physics world, and the pickup, the lorry and the buggy as vehicles.
// models.h does not need this file.
//
//   const Model* m = ...the model "pickup"...;
//   const VehicleDef def = pickupDef();
//   Vehicle car(world, def, makeBody(world, *m, def.chassis, where));
//
// The coupe belongs to vehiclePreset(VehiclePreset::Arcade); its two boxes fit the drawing within 0.26 m, its hulls
// within 0.05 m. Limits: the hulls of a car count as solid (no open windows, the bed of the pickup is open).
#pragma once

#include "d3/physics/d3/vehicle.h"
#include "models.h"

namespace models {

// Like d3's makeChassis, with the convex hulls of the model in place of the two boxes. Mass and centre of mass come
// from `c`. Returns the body, or -1.
inline int makeBody(d3::phys::dim3::World& w, const Model& m, const d3::phys::dim3::ChassisDef& c, const d3::phys::dim3::BodyDef& where) {
    using namespace d3;
    using namespace d3::phys::dim3;
    std::vector<std::shared_ptr<const d3::phys::dim3::Hull>> hulls;
    float volume = 0; Vec3 moment{};
    for (const models::Hull& h : m.hulls) {
        std::vector<Vec3> p;
        for (size_t i = 0; i + 2 < h.points.size(); i += 3) p.push_back({h.points[i], h.points[i + 1], h.points[i + 2]});
        auto q = buildHull(p.data(), int(p.size()), d3::phys::dim3::Hull::kMaxVerts);
        if (!q) return -1;
        volume += q->volume; moment = moment + q->centroid * q->volume; hulls.push_back(q);
    }
    if (hulls.empty() || !(c.mass > 0)) return -1;
    BodyDef bd = where; bd.type = BodyType::Dynamic;
    const int body = w.createBody(bd);
    if (body < 0) return -1;
    constexpr float kShell = 0.4f;       // of the mass sits in the hulls, the rest in a block that touches nothing
    ShapeDef s; s.friction = c.friction; s.restitution = c.restitution; s.material = c.material; s.filter = c.filter;
    s.density = kShell * c.mass / volume;
    bool ok = true;
    for (const auto& h : hulls) ok = ok && w.attachHull(body, s, h) >= 0;
    const Vec3 half{c.half.x * 0.9f, c.half.y * 0.5f, c.half.z * 0.85f};
    ShapeDef b; b.position = (c.centerOfMass - moment * (kShell / volume)) * (1.0f / (1 - kShell));
    b.density = (1 - kShell) * c.mass / (8 * half.x * half.y * half.z);
    b.filter = {0, 0, 0};
    ok = ok && w.attachBox(body, b, half) >= 0;
    if (!ok) { w.destroyBody(body); return -1; }
    return body;
}

// How far a tyre can rise above its place at rest before the drawn one touches the drawn wing, m. WheelState::travel
// can be larger on a hard landing: draw the wheel at most this high.
constexpr float kCoupeRoom = 0.06f, kPickupRoom = 0.11f, kLorryRoom = 0.085f, kBuggyRoom = 0.07f;

// A proposal: 2.1 t, four driven wheels, long and soft springs. Hubs and tyre size are those of the drawing.
inline d3::phys::dim3::VehicleDef pickupDef() {
    using namespace d3::phys::dim3;
    VehicleDef d = vehiclePreset(VehiclePreset::Rally);
    d.chassis.mass = 2100;
    d.chassis.half = {0.92f, 0.28f, 2.5f}; d.chassis.offset = {0, 0.85f, 0};              // when boxes must do
    d.chassis.cabinHalf = {0.75f, 0.33f, 0.85f}; d.chassis.cabinOffset = {0, 1.46f, 0.05f};
    d.chassis.centerOfMass = {0, 0.62f, 0.10f};
    for (int i = 0; i < 4; ++i) {
        WheelDef& w = d.wheels[size_t(i)];
        w.position = {i & 1 ? -0.82f : 0.82f, 0.42f, i < 2 ? 1.62f : -1.56f};
        w.radius = 0.42f; w.width = 0.28f; w.mass = 38;
        w.hertz = 1.5f; w.damping = 0.45f; w.rebound = 0.65f; w.bump = 0.17f; w.antiRoll = 0.6f;
        w.tyre.grip = 1.05f; w.tyre.gripSide = 0.95f; w.tyre.slide = 0.9f; w.tyre.relaxation = 0.35f; w.tyre.rolling = 0.016f;
    }
    d.engine.maxRpm = 5200; d.engine.idleRpm = 750; d.engine.inertia = 0.3f; d.engine.points = 6;
    const float rpm[6] = {900, 1600, 2600, 3600, 4500, 5200}, torque[6] = {380, 540, 580, 540, 460, 340};
    for (int i = 0; i < 6; ++i) { d.engine.rpm[i] = rpm[i]; d.engine.torque[i] = torque[i]; }
    d.gearbox.final = 3.9f; d.gearbox.upRpm = 4700; d.gearbox.downRpm = 2100; d.gearbox.shiftTime = 0.15f;
    d.maxSteer = 0.62f; d.brakeTorque = 4200; d.handbrakeTorque = 5200;
    d.aero.drag = 1.15f; d.aero.liftFront = d.aero.liftRear = 0;
    d.aero.side = 3.5f; d.aero.sidePoint = 0.15f; d.aero.sideHeight = 0.6f; d.aero.towDrag = 1; d.aero.dirtyFront = 1.4f;   // side wind and slipstream, see yawAero
    d.assist.rollInfluence = 0.45f; d.assist.steerSpeed = 2.6f; d.assist.drift = 0; d.assist.stability = 0.5f; d.assist.traction = 0.4f;
    return d;
}

// The flatbed lorry: 3.6 t empty, driven by the rear axle, stiff at the back.
inline d3::phys::dim3::VehicleDef lorryDef() {
    d3::phys::dim3::VehicleDef d = pickupDef();
    d.chassis.mass = 3600;
    d.chassis.half = {1.05f, 0.45f, 2.75f}; d.chassis.offset = {0, 1.05f, 0};
    d.chassis.cabinHalf = {1.0f, 0.42f, 0.80f}; d.chassis.cabinOffset = {0, 1.95f, 1.85f};
    d.chassis.centerOfMass = {0, 0.82f, 0.35f};
    for (int i = 0; i < 4; ++i) {
        d3::phys::dim3::WheelDef& w = d.wheels[size_t(i)];
        w.position = {i & 1 ? -0.90f : 0.90f, 0.46f, i < 2 ? 1.80f : -1.55f};
        w.radius = 0.46f; w.width = 0.30f; w.mass = 60; w.drive = i < 2 ? 0.0f : 1.0f;
        w.hertz = i < 2 ? 1.6f : 1.9f; w.damping = 0.5f; w.rebound = 0.7f; w.bump = 0.14f; w.antiRoll = 0.8f;
        w.tyre.grip = 0.92f; w.tyre.gripSide = 0.86f;
    }
    d.engine.maxRpm = 3200; d.engine.idleRpm = 600; d.engine.inertia = 0.9f;
    const float rpm[6] = {700, 1100, 1500, 2000, 2600, 3200}, torque[6] = {620, 820, 880, 830, 700, 500};
    for (int i = 0; i < 6; ++i) { d.engine.rpm[i] = rpm[i]; d.engine.torque[i] = torque[i]; }
    d.gearbox.final = 4.6f; d.gearbox.upRpm = 2800; d.gearbox.downRpm = 1300; d.gearbox.shiftTime = 0.22f;
    d.maxSteer = 0.66f; d.brakeTorque = 7500; d.handbrakeTorque = 9000;
    d.aero.side = 8; d.aero.sidePoint = 0.1f; d.aero.sideHeight = 1.4f; d.aero.towDrag = 1; d.aero.dirtyFront = 1.4f;   // side wind and slipstream, see yawAero
    d.aero.drag = 2.6f; d.assist.rollInfluence = 0.35f; d.assist.steerSpeed = 1.9f;
    return d;
}

// The open buggy: 780 kg, four driven wheels, long travel, a wing that presses a little.
inline d3::phys::dim3::VehicleDef buggyDef() {
    d3::phys::dim3::VehicleDef d = pickupDef();
    d.chassis.mass = 780;
    d.chassis.half = {0.62f, 0.25f, 1.65f}; d.chassis.offset = {0, 0.70f, 0.1f};
    d.chassis.cabinHalf = {0.55f, 0.36f, 0.50f}; d.chassis.cabinOffset = {0, 1.2f, -0.35f};
    d.chassis.centerOfMass = {0, 0.50f, -0.10f};
    for (int i = 0; i < 4; ++i) {
        d3::phys::dim3::WheelDef& w = d.wheels[size_t(i)];
        w.position = {i & 1 ? -0.84f : 0.84f, 0.42f, i < 2 ? 1.22f : -1.14f};
        w.mass = 26; w.hertz = 1.7f; w.damping = 0.5f; w.bump = 0.16f; w.antiRoll = 0.5f;
        w.tyre.grip = 1.15f; w.tyre.gripSide = 1.05f;
    }
    d.engine.maxRpm = 7200; d.engine.idleRpm = 950; d.engine.inertia = 0.10f;
    const float rpm[6] = {1100, 2400, 3800, 5000, 6200, 7200}, torque[6] = {130, 190, 225, 235, 215, 170};
    for (int i = 0; i < 6; ++i) { d.engine.rpm[i] = rpm[i]; d.engine.torque[i] = torque[i]; }
    d.gearbox.final = 4.4f; d.gearbox.upRpm = 6600; d.gearbox.downRpm = 3200;
    d.maxSteer = 0.60f; d.brakeTorque = 1700; d.handbrakeTorque = 2100;
    d.aero.side = 1.4f; d.aero.sidePoint = 0.1f; d.aero.sideHeight = 0.6f; d.aero.towDrag = 1;   // an open frame; a guess
    d.aero.drag = 0.95f; d.assist.steerSpeed = 3.2f;
    return d;
}

}  // namespace models
