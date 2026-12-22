// D3 Physics 3D: a human body of 16 rigid parts.
//
// Built from height and mass. The shares of mass are those of de Leva, "Adjustments to
// Zatsiorsky-Seluyanov's segment inertia parameters", J. Biomechanics 29 (1996), values for men,
// https://doi.org/10.1016/0021-9290(95)00178-6 ; sizes and joint limits are rounded by hand.
//
// It can be limp, or follow a pose (an animation) in two ways that mix freely, per limb:
//   muscle - joints turn towards the pose with limited torque. The body behaves: it falls, is held
//            up by what it holds on to, and gives way when hit;
//   pin    - every part is pulled to its place in the world. The animation is followed exactly and
//            hits still show. Without pins nothing keeps the balance: it will fall.
//
// Bones: in the rest pose the man stands, arms down, looks along +z, his left is +x, and every bone
// has the rotation "none". So the rotation of a bone in a pose is
//   (rotation of the bone in the animation) * inverse(its rotation in the bind pose),
// and only the pelvis needs a place.
//
// Use, every step:  ragdoll.follow(pose);  ragdoll.update(world, dt);  world.step(dt);
//
// Honest limits: no fingers, no shoulder blades, cones instead of real joint shapes; small parts turn
// more slowly than real ones (at least 0.4 of the inertia of their parent), which keeps the limits;
// hard blows still open joints by some cm and bend them past their limits for a few steps; muscles do not
// know what they carry, so heavy limbs sag a little (`hertz` says how much); it does not balance or
// stand up by itself: `state()` tells when and how to start that animation.
#pragma once

#include <cstddef>
#include <cstdint>
#include <string>

#include "d3/physics/d3/world.h"

namespace d3::phys::dim3 {

enum class Bone : uint8_t { Pelvis, Spine, Chest, Head, UpperArmL, LowerArmL, HandL, UpperArmR, LowerArmR, HandR, ThighL, ShinL, FootL, ThighR, ShinR, FootR };
constexpr int kBones = 16;

struct RagdollPose {
    DVec3 root;            // middle of the pelvis
    Quat bone[kBones];     // in the world, see above
};
RagdollPose mix(const RagdollPose& a, const RagdollPose& b, float t);  // t = 0: a, 1: b

struct RagdollDef {
    float height = 1.8f;   // m
    float mass = 75;       // kg
    float friction = 0.6f;
    float linearDamping = 0.05f, angularDamping = 0.2f;  // 1/s
    float jointFriction = 10;  // 1/s: how fast light parts stop turning against their neighbours
    float sleepAfter = 3;      // s: limp and slower than 0.1 m/s on average for so long, it is put to sleep; 0: never
    Filter filter;         // of all parts; joined parts never touch each other
    uint8_t material = 0;
    // muscles
    float strength = 1;    // 1: a trained man of 75 kg and 1.8 m; the torque grows with mass * height
    float hertz = 5;       // how fast a joint returns to the pose
    float damping = 1;     // 1: without swinging over
    // pins
    float pinHertz = 8;
    float pinAcceleration = 150;  // m/s^2, the most a pin may do
    // hits
    float recovery = 0.8f; // s until a limb that was hit has its full strength again
};

struct RagdollState {
    DVec3 root;            // middle of the pelvis
    Vec3 velocity;         // m/s of the whole body
    float muscle = 0, pin = 0;  // now
    float error = 0;       // rad, mean difference of the joints from the pose; 0 while limp
    float stillTime = 0;   // s it has been lying still: time to get up
    bool faceUp = false;   // lies on its back
    bool asleep = false;
    // where to put the character for getting up: the ground under the pelvis and the direction it will look in
    DVec3 feet;
    Vec3 facing{0, 0, 1};
};

class Ragdoll {
public:
    RagdollDef def;
    // Shares per bone, on top of what fade() does: 0: this limb hangs, 1: normal. A muscle belongs to the
    // joint between a bone and its parent.
    float muscle[kBones], pin[kBones];

    Ragdoll();
    Ragdoll(World& w, const RagdollDef& def, const DVec3& feet, Vec3 facing = {0, 0, 1});
    void destroy(World& w);

    static int parent(int bone);                    // -1: the pelvis
    static const char* name(int bone);
    int body(Bone b) const { return body_[int(b)]; }
    int joint(Bone b) const { return joint_[int(b)]; }  // to its parent; -1: the pelvis or torn off

    // ---- poses
    RagdollPose rest(const DVec3& feet, Vec3 facing = {0, 0, 1}) const;  // standing, arms down
    RagdollPose pose(const World& w) const;                              // as it is now
    DVec3 place(const RagdollPose& p, Bone b) const;                     // middle of that bone in the pose
    // Puts it there at once. `before` is the pose dt earlier: gives the speed. Use it when a character dies.
    void set(World& w, const RagdollPose& p, const RagdollPose* before = nullptr, float dt = 0);

    // ---- following
    void follow(const RagdollPose& p) { target_ = p; hasTarget_ = true; }  // where it should be after the next step
    void fade(float muscle, float pin, float seconds);                     // 0, 0: limp; 1, 0: muscles; 1, 1: the animation
    // Knocks a bone and lets that limb go slack for a while: 1 completely, its neighbours half as much, and so on.
    void hit(World& w, Bone b, Vec3 impulse, const DVec3& point, float slack = 0.8f);
    void update(World& w, float dt);                                       // before world.step(dt)

    const RagdollState& state() const { return state_; }
    uint64_t stateHash() const;                     // of what is not in the world
    size_t memoryBytes() const { return sizeof(*this); }
    void registerProperties(PropertyRegistry& reg, const std::string& prefix);

private:
    void muscles(World& w, float dt, float share);
    void pins(World& w, float dt, float share);
    void calm(World& w, float dt);
    void look(const World& w, float dt);

    int body_[kBones], joint_[kBones], motor_[kBones];
    float size_ = 1.8f;                             // m, the height it was built with
    float inertia_[kBones];                         // kg m^2 that hangs on the joint, seen from it
    float stiffer_[kBones];                         // that, compared with what the solver believes
    float slack_[kBones];
    Quat asked_[kBones];                            // last target of the motors, seen from the parent
    float askedTorque_[kBones], askedHertz_[kBones];
    RagdollPose target_, last_;
    bool hasTarget_ = false, hasLast_ = false, quiet_ = false;
    float calmTime_ = 0;                            // s in which its parts moved with less than 0.1 m/s (mean square)
    float muscleNow_ = 0, pinNow_ = 0, muscleGoal_ = 0, pinGoal_ = 0, muscleRate_ = 0, pinRate_ = 0;
    RagdollState state_;
};

}  // namespace d3::phys::dim3
