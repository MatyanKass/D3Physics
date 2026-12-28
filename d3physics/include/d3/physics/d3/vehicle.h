// D3 Physics 3D: vehicles. Cars, trucks, tanks, motorcycles.
//
// A vehicle is one rigid body (the chassis) of a World plus wheels that are not bodies: every step
// each wheel looks for the ground with a few rays, and a small model of its own (suspension, tyres,
// engine, gearbox, differentials) runs in `substeps` short steps and gives the chassis one mean
// force and torque for the world step. What a wheel stands on gets the opposite force, so a car
// loads the bridge, the trailer and the plank it stands on.
//
// The tyre is a brush model: the tread bends by u (m), u' = -slip speed - |V| u / relaxation, and
// the bent tread pulls with 1 - (1 - |u| / most)^3 of the grip; past the peak the grip falls towards
// the sliding value. One state for both directions gives combined slip by itself, and at standstill
// the same equation is a spring: a parked car stands perfectly still on a slope and falls asleep.
// Ideas: brush model and relaxation length - H. B. Pacejka, "Tire and Vehicle Dynamics"
// (3rd ed., 2012), https://doi.org/10.1016/C2010-0-68548-8; friction as
// bending bristles - Canudas de Wit et al., "A New Model for Control of Systems with Friction" (1995),
// https://doi.org/10.1109/9.376053.
//
// Honest limits: wheels have no mass of their own in the vertical direction (no wheel hop); they feel
// the ground only below them, so walls and high kerbs are the business of the chassis shape; the
// ground under a wheel counts as flat within one step; no tyre temperature, wear or pressure. The
// assists marked "arcade" push the body with forces that come from nowhere; all of them can be 0.
//
// Frames: the body looks along +Z, up is +Y, +X is LEFT (right-handed; the glTF convention). In the
// presets the origin of the body lies on the ground under the middle of the car at rest.
// Units: SI, angles in radians, engine speed in rpm. steer = +1 turns right.
//
//   World w; ...
//   Vehicle car(w, vehiclePreset(VehiclePreset::Arcade), {0, 0, 0});
//   car.input.throttle = 1;
//   car.update(w, dt); w.step(dt);      // every step, in this order
//
// A Vehicle is a value: copy it together with the World and you have a snapshot.
#pragma once

#include <cstdint>
#include <memory>
#include <string>
#include <vector>

#include "d3/physics/d3/world.h"

namespace d3::phys::dim3 {

constexpr int kMaxWheels = 12;
constexpr int kMaxGears = 10;
constexpr int kTorquePoints = 8;

// What a material does to a tyre. Index: the material number that rays report.
struct Surface {
    float grip = 1;       // times the grip of the tyre
    float slide = 1;      // times the share of grip that is left when sliding (loose ground: > 1)
    float rolling = 0;    // added rolling resistance, share of the load: sand 0.1, grass 0.03
    float drag = 0;       // N*s/m per N of load: mud and water that brake with speed
};
struct SurfaceTable { Surface of[256]; };

struct TyreDef {
    float grip = 1.1f;            // peak friction coefficient at the static load
    float gripSide = 1.0f;        // sideways / lengthways
    float peakSlip = 0.10f;       // slip ratio with the most grip
    float peakAngle = 0.14f;      // rad (as a tangent), slip angle with the most grip
    float slide = 0.8f;           // share of the peak left when sliding
    float falloff = 2.5f;         // how many times the peak slip until half of the loss is there
    float loadSensitivity = 0.08f;// grip lost when the load doubles (share)
    float relaxation = 0.25f;     // m rolled until the side force has built up
    float rolling = 0.012f;       // rolling resistance, share of the load
    float camberThrust = 0;       // side force per load and per sin(lean): 1 for a motorcycle
};

struct WheelDef {
    Vec3 position;                // hub at rest, body frame
    float radius = 0.33f, width = 0.22f;
    float mass = 20;              // kg, only for its spin (inertia = 0.7 m r^2)
    int axle = 0;                 // wheels of one axle share a differential and an anti-roll bar
    float steer = 0;              // share of the steering angle: 1 front, -0.2 a steered rear axle
    float drive = 0;              // share of the drive torque (relative, any scale)
    float brake = 1;              // share of brakeTorque
    float handbrake = 0;          // share of handbrakeTorque
    // suspension, given by what it does and not by N/m: it fits any mass
    float hertz = 1.8f;           // natural frequency of the body on this wheel
    float damping = 0.45f;        // damping ratio when the wheel goes up
    float rebound = 0.6f;         // and when it goes down
    float bump = 0.12f;           // m the hub can rise above its place at rest
    float droop = 0;              // m it can hang below; 0: until the spring is slack
    float antiRoll = 0.5f;        // stiffness of the anti-roll bar / the spring
    TyreDef tyre;
};

struct EngineDef {
    int points = 6;               // of the torque curve at full throttle
    float rpm[kTorquePoints] = {1000, 2000, 3500, 5000, 6200, 7000};
    float torque[kTorquePoints] = {220, 290, 340, 350, 320, 260};  // N*m
    float idleRpm = 900, maxRpm = 7000;
    float inertia = 0.15f;        // kg m^2, with the flywheel
    float braking = 60;           // N*m at maxRpm with the throttle closed
};

struct GearboxDef {
    int gears = 6;
    float ratio[kMaxGears] = {3.4f, 2.3f, 1.7f, 1.3f, 1.05f, 0.87f};
    float reverse = 3.2f;
    float final = 3.7f;
    float shiftTime = 0.15f;      // s without drive
    float upRpm = 6500, downRpm = 2800;  // at full throttle; less gas shifts up earlier
    float efficiency = 0.92f;
    float clutch = 0;             // N*m it can carry; 0: twice the engine
    bool automatic = true;        // off: input.gear decides
};

enum class DiffType : uint8_t { Open, Limited, Locked };
struct DiffDef {
    DiffType type = DiffType::Limited;
    float preload = 60;           // N*m that always try to keep both sides equal
    float lock = 0.3f;            // plus this share of the torque that passes through
};

struct AeroDef {
    float drag = 0.65f;           // Cd * A, m^2
    float liftFront = 0.2f, liftRear = 0.3f;  // downforce: -Cl * A at the front and rear axle, m^2
    float airDensity = 1.2f;
    // The car at an angle to the air (side wind, sliding). side = 0: none of it, drag along the air and no side force.
    // The force follows curves over the yaw angle taken from one saloon shape (DrivAer wind tunnel data) and acts
    // at one point, so yaw and roll moments come from the lever. It is off the real car by 16 % for a van at 9 deg.
    float side = 0;               // Cy * A at 90 deg yaw, m^2
    float sidePoint = 0.25f;      // where it acts at small yaw, wheelbases ahead of the middle between the axles
    float sideHeight = 0.5f;      // m above the origin of the vehicle frame
    // In the slipstream of others (share of the air that is their wake, see Environment). Fitted, not measured:
    // the air is slower there by itself; these add what a slower air alone does not give.
    float towDrag = 1;            // drag times 1 - towDrag * share
    float dirtyFront = 1;         // front downforce times 1 - dirtyFront * share
};

struct AssistDef {
    // what real cars have; 0 = off, 1 = full
    float abs = 1, traction = 0.5f, stability = 0.5f;
    // the driver's hands
    float steerLimit = 1;         // no more steering angle than the front tyres can use at this speed
    float counterSteer = 0.3f;    // the front wheels follow the slide by themselves
    float steerSpeed = 3.0f;      // full lock per second, turning in (twice as fast back)
    bool autoReverse = true;      // brake at standstill = reverse
    bool autoHold = true;         // stands still without gas, also on a slope
    // arcade
    float rollInfluence = 0.6f;   // 1: side forces act on the road, 0: at the centre of mass (cannot tip over)
    float drift = 0;              // holds the slide at the angle that the stick asks for
    float driftAngle = 0.7f;      // rad at full stick
    float airControl = 0.5f;      // turning in the air by pitch, roll and yaw inputs
    float airLevel = 0.3f;        // lands on its wheels
    float airGravity = 0;         // additional gravity in the air, share: jumps feel less floaty
    float selfRight = 1;          // lying on the side or the roof it rolls back
    float nitroForce = 0;         // N along the body
    float nitroSeconds = 3, nitroRefill = 0.1f;  // tank; s of nitro per s without it
    // motorcycle: holds the lean that the turn needs. 1 = never falls by itself.
    float balance = 0;
    float maxLean = 0.85f;        // rad
};

// The body made by makeChassis (or by the Vehicle constructor). Any other dynamic body will do too.
struct ChassisDef {
    float mass = 1300;            // kg, everything
    Vec3 half{0.9f, 0.3f, 2.1f}, offset{0, 0.55f, 0};      // lower box
    Vec3 cabinHalf{0.7f, 0.25f, 0.9f}, cabinOffset{0, 1.1f, -0.2f};  // zero size: none
    Vec3 centerOfMass{0, 0.45f, 0};
    float friction = 0.3f, restitution = 0.1f;
    uint8_t material = 0;
    Filter filter;
};

enum class VehicleKind : uint8_t {
    Car,
    Skid,        // tracks: all wheels of a side turn together, steering by speed difference
    Motorcycle,  // leans into turns, needs assist.balance
};

struct VehicleDef {
    VehicleKind kind = VehicleKind::Car;
    ChassisDef chassis;
    std::vector<WheelDef> wheels;       // at most kMaxWheels
    EngineDef engine;
    GearboxDef gearbox;
    DiffDef axleDiff, centerDiff;       // between left and right; between driven axles
    float maxSteer = 0.6f;              // rad
    float ackermann = 0.7f;             // 1: the inner wheel turns as much more as the circle needs
    float brakeTorque = 2200;           // N*m per wheel at full pedal
    float handbrakeTorque = 3000;
    float turnRate = 1.0f;              // Skid: rad/s at full steer
    float turnTorque = 30000;           // Skid: N*m between the sides
    AeroDef aero;
    AssistDef assist;
    std::shared_ptr<const SurfaceTable> surfaces;  // null: all materials alike
    QueryFilter probe;                  // what counts as ground; the chassis itself never does
    int rays = 3;                       // per wheel, 1..5: 1 is cheapest, more climb kerbs more smoothly
    int substeps = 8;                   // of the vehicle inside one world step
};

enum class VehiclePreset { Arcade, Drift, Rally, Truck, Realistic, Tank, Motorcycle };
VehicleDef vehiclePreset(VehiclePreset p);
// The preset's aero with a side force, for def.aero. The presets themselves have none (side = 0). Tank and
// motorcycle come back as they are.
AeroDef yawAero(VehiclePreset p);

struct VehicleInput {
    float throttle = 0, brake = 0;      // 0..1
    float steer = 0;                    // -1..1, right is positive
    float handbrake = 0;                // 0..1
    float nitro = 0;                    // 0..1
    float pitch = 0, roll = 0, yaw = 0; // -1..1, in the air: nose down, right side down, nose right
    int gear = 1;                       // manual box: -1, 0 (neutral), 1..gears
    float clutch = 0;                   // 0..1, 1 = pedal pressed
    float afloat = 0;                   // 0..1, share of the car under water (WaterSurface::bodyWater): from 0.2 on the arcade help in the air only keeps it level
    float wading[kMaxWheels] = {};      // N*m, each wheel: what the water holds it back with (WaterSurface::addWheel)
};

// For graphics and sound, after update().
struct WheelState {
    bool grounded = false;
    int body = -1, shape = -1, triangle = -1;  // stands on; body -1: the ground plane (or nothing)
    uint8_t material = 0;
    DVec3 point;                  // contact point, world
    Vec3 normal{0, 1, 0};
    float load = 0;               // N
    float forceLong = 0, forceSide = 0;  // N, on the car: forward, left
    float slipRatio = 0;          // > 0 spinning, < 0 locking
    float slipAngle = 0;          // rad
    float slip = 0;               // of both, 1 = at the peak of the grip
    float slipSpeed = 0;          // m/s of rubber over ground
    float skid = 0;               // 0..1: smoke, marks, squeal
    float travel = 0;             // m above the place at rest
    float compression = 0;        // 0 hanging .. 1 fully compressed
    float steer = 0;              // rad, left is positive
    float spin = 0;               // rad/s
    float angle = 0;              // rad, wrapped to one turn
};
struct VehicleState {
    float speed = 0;              // m/s forward (negative: backwards)
    float rpm = 0;
    int gear = 1;                 // -1 reverse, 0 neutral
    bool shifting = false;
    float throttle = 0;           // what the engine got after the assists
    float engineLoad = 0;         // 0..1 of the torque at this rpm; the main input of an engine sound
    float driftAngle = 0;         // rad between the nose and the way it goes, nose to the right positive
    int wheelsOnGround = 0;
    float airTime = 0;            // s since the last wheel left the ground
    float landing = 0;            // m/s of the touchdown in this step, else 0
    float nitro = 1;              // 0..1 left in the tank
    bool nitroOn = false;
    bool abs = false, traction = false, stability = false;  // working right now
    bool asleep = false;
    Vec3 force, torque;           // N, N*m on the chassis in the last step, without gravity
    float airShare = 0;          // of the air at the car that is the slipstream of others, 0..1
};

class Vehicle {
public:
    VehicleDef def;               // may be changed at any time between steps
    VehicleInput input;

    Vehicle() = default;
    // Makes the chassis body. `where`: the body frame (see the top of the file).
    Vehicle(World& w, const VehicleDef& d, const DVec3& where, Quat rotation = {}, Vec3 velocity = {});
    // Uses a dynamic body of your own.
    Vehicle(World& w, const VehicleDef& d, int chassisBody);

    void update(World& w, float dt) { prepare(w, dt); apply(w); }
    // The two halves of update(): prepare() only reads the world, so many vehicles can do it at once.
    void prepare(const World& w, float dt);
    void apply(World& w);

    int body() const { return body_; }
    const VehicleState& state() const { return state_; }
    int wheelCount() const { return count_; }
    const WheelState& wheel(int i) const { return wheels_[i < 0 || i >= kMaxWheels ? 0 : i]; }
    // Where to draw a wheel: its X axis is the axle (left), the origin the hub.
    Transform wheelLocal(int i) const;                                // in the body frame
    void wheelPose(const World& w, int i, DVec3& position, Quat& rotation) const;

    // Takes the static load of the wheels from the mass and centre of the body as they are now.
    // Call it after changing the mass for good or the places of the wheels; cargo needs no call.
    void refresh(const World& w);
    void reset();                 // engine, wheels and gear as at the start (after a teleport)
    float staticLoad(int i) const { return i >= 0 && i < count_ ? load0_[i] : 0; }  // N

    uint64_t stateHash() const;
    size_t memoryBytes() const { return sizeof(*this) + def.wheels.capacity() * sizeof(WheelDef); }
    void registerProperties(PropertyRegistry& reg, const std::string& prefix);

private:
    void readGround(const World& w, float dt);
    void drive(float dt);
    void steer(float dt);

    // the ground under a wheel and everything that stays the same within a step
    struct Contact {
        Vec3 r, n, f, s;          // lever from the centre of mass, normal, forward, left (world axes)
        Vec3 push;                // where the load points: the normal, or from an edge to the hub
        Vec3 ground;              // velocity of the ground
        float upn = 1, lift = 1;  // suspension axis . normal, . push
        float z = 0;              // m, place of the hub that touches the ground
        float share = 0;          // kg that this wheel may stop alone without overshooting
        float soft = 1;           // < 1 on light bodies: weaker tyre, so that they are not shaken
        float grip = 1, slide = 1, rolling = 0;
        float give = 0;           // kg, how much of a movable ground the load has to move here
        float away = 0;           // m/s, how fast that ground goes away along the load
        float most = 0;           // N, the load it can take in this step
        bool near = false;        // ground within reach of this step
        bool moves = false;       // stands on a body that can move
    };

    int body_ = -1;
    int count_ = 0;
    VehicleState state_;
    WheelState wheels_[kMaxWheels];
    Contact contact_[kMaxWheels];
    float load0_[kMaxWheels] = {};
    float bendX_[kMaxWheels] = {}, bendY_[kMaxWheels] = {};  // m, of the tread
    float spin_[kMaxWheels] = {};
    float angle_[kMaxWheels] = {};
    Vec3 push_[kMaxWheels];                                  // N on the ground, mean of the step
    struct Footing { int32_t body = -1; float away = 0, give = 0, load = 0; } footing_[kMaxWheels];  // the movable ground of the last step; load in N*s
    float engine_ = 0;            // rad/s
    float steer_ = 0;             // rad, left positive
    float shift_ = 0;             // s left without drive
    float sinceShift_ = 1, limiter_ = 0, lying_ = 0;
    float nitro_ = 1;
    float cut_ = 1;               // traction control
    int gear_ = 1;
    int probe_ = 0;               // which wheel looks at the ground while asleep
    // of this step
    bool idle_ = false, wake_ = false, live_ = false;
    VehicleInput used_;
    // the chassis at the start of the step
    struct Chassis { DVec3 x; Mat3 R; Vec3 v, w, g; Sym3 invI; float mass = 0, invMass = 0; Vec3 toFrame; float ahead = 0; Vec3 air; float share = 0; } c_;
};

// Many vehicles: prepare() in parallel, apply() in order. The result does not depend on the threads.
struct VehicleStats { int vehicles = 0, asleep = 0; float ms = 0; };
VehicleStats updateVehicles(World& w, Vehicle* vehicles, int count, float dt, Jobs* jobs = nullptr);

// The body that the presets describe: boxes for collisions and a hidden ballast that puts the centre
// of mass where it belongs. -1 if the numbers make no sense.
int makeChassis(World& w, const ChassisDef& c, const BodyDef& where);

}  // namespace d3::phys::dim3
