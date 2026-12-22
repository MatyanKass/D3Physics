// D3 Physics 3D: a walking character.
//
// An upright capsule that is not a body: it goes where it is told and slides along what it meets,
// so it never tips over, bounces or jitters. Every step: free itself from what moved into it, walk
// or fall along the surfaces it touches (all of them at once, so corners are quiet), climb stairs,
// stick to the ground, ride on what it stands on. A thin skin of air is kept to every surface.
//
// The world feels it: it presses on what it stands on, pushes loose bodies with a limited force and
// is hit by them. Everybody else (rays, triggers, other characters) sees the `proxy` body.
//
// Use, every step:  character.input = ...;  character.update(world, dt);  world.step(dt);
// Kinematic lifts and doors should get their moveTo() before that.
//
// Honest limits: the capsule never lies down; a platform that turns over sideways lets it slide
// off; a body lighter than the character is pushed, not climbed; crushing is only reported.
#pragma once

#include <cstddef>
#include <cstdint>

#include "d3/physics/d3/world.h"

namespace d3::phys::dim3 {

struct CharacterDef {
    float height = 1.8f, radius = 0.3f;  // m, of the whole capsule
    float crouchHeight = 1.1f;           // m
    float eyeBelowTop = 0.12f;           // m
    float mass = 75;                     // kg
    float skin = 0.015f;                 // m of air kept to all surfaces
    // ground
    float speed = 4, sprintSpeed = 6.5f, crouchSpeed = 1.7f;  // m/s at full input
    float acceleration = 40, braking = 50;                    // m/s^2
    float maxSlope = 0.87f;              // rad: steeper ground is a slide
    float stepUp = 0.35f, stepDown = 0.35f;                   // m
    // air
    float airAcceleration = 12;          // m/s^2, never faster than the speed on the ground
    float jumpHeight = 1.1f;             // m
    float shortJump = 1;                 // gravity is multiplied by this while rising with the button released; 2: short hops
    float coyoteTime = 0.1f;             // s after an edge in which a jump still works
    float jumpBuffer = 0.12f;            // s before landing in which a jump is remembered
    float gravityScale = 1;
    float maxFallSpeed = 55;             // m/s
    // water and ladders
    float swimSpeed = 2, swimAcceleration = 8;                // m/s, m/s^2
    float swimDepth = 0.7f;              // share of the height under water where swimming starts
    float climbSpeed = 2;                // m/s
    // others
    float pushForce = 500;               // N, the most it pushes loose bodies with
    float knockback = 1;                 // 0: hits do not move it
    float walkStride = 0.75f, runStride = 1.3f;               // m between two steps at `speed` / 3 and at sprintSpeed
    bool proxy = true;                   // a kinematic body that others can see, as tall as the character is now
    // Bodies do not bump into the proxy (the character handles that itself). It is found by rays
    // and characters, and by sensors whose filter category contains this bit.
    Filter proxyFilter{2u, 0x80000000u, 0};
    QueryFilter collision;               // what it collides with
};

struct CharacterInput {
    Vec3 move;                // direction in the world, length 0..1 of the full speed; swimming: also up and down
    bool sprint = false, crouch = false;
    bool jump = false;        // held down; the moment it goes down counts
    // Hooks: tell it where the water is and when it is at a ladder.
    double water = -1e30;     // height of the surface here (against gravity, so y as a rule)
    Vec3 waterFlow;           // m/s
    bool ladder = false;
    Vec3 ladderNormal;        // from the ladder to the character; moving against it climbs, away from it goes down
};

enum class CharacterMode : uint8_t { Ground, Air, Slide, Swim, Climb };
enum class CharacterEventType : uint8_t { Step, Land, Jump, Splash };
struct CharacterEvent {
    CharacterEventType type = CharacterEventType::Step;
    int foot = 0;             // 0, 1: left, right
    DVec3 point;              // on the ground
    float speed = 0;          // m/s: Step: of the walk; Land, Splash: downwards; Jump: upwards
    int body = -1, shape = -1;
    uint8_t material = 0;
};

struct CharacterState {
    CharacterMode mode = CharacterMode::Air;
    Vec3 velocity;            // m/s in the world, as really moved
    Vec3 groundNormal{0, 1, 0};
    Vec3 groundVelocity;      // m/s of the ground under the feet
    float groundTurn = 0;     // rad/s about up: add it to the direction the character looks in
    int groundBody = -1, groundShape = -1;  // -1 on the ground: the ground plane
    uint8_t groundMaterial = 0;
    float airTime = 0;        // s
    float height = 1.8f;      // m now
    bool crouching = false;
    bool blockedAbove = false;  // wants to stand up but cannot
    bool pushing = false;     // against a loose body
    bool crushed = false;     // no room left: something heavy presses it against something
    float eyeHeight = 1.68f;  // m above the feet, smooth over stairs and crouching: put the camera here
    float viewOffset = 0;     // m: add it to the height of the mesh to smooth stairs
};

class Character {
public:
    static constexpr int kMaxEvents = 4;
    CharacterDef def;
    CharacterInput input;

    Character() = default;
    Character(World& w, const CharacterDef& d, const DVec3& feet);

    void update(World& w, float dt) { prepare(w, dt); apply(w); }
    // The two halves: prepare() only reads the world and may run in parallel for many characters.
    void prepare(const World& w, float dt);
    void apply(World& w);

    DVec3 position() const { return moved(feet_, up_ * -def.skin); }  // of the feet, on the ground
    void teleport(World& w, const DVec3& feet);      // keeps the speed
    Vec3 velocity() const { return state_.velocity; }
    void setVelocity(Vec3 v);                        // m/s; leaves the ground if it goes up
    const CharacterState& state() const { return state_; }
    bool grounded() const { return state_.mode == CharacterMode::Ground; }
    // What happened in the last update: footsteps, landing, jumping.
    int eventCount() const { return events_; }
    const CharacterEvent& event(int i) const { return event_[i]; }

    int proxy() const { return proxy_; }             // body, -1: none
    void destroy(World& w);                          // removes the proxy

    uint64_t stateHash() const;
    size_t memoryBytes() const { return sizeof(*this); }
    void registerProperties(PropertyRegistry& reg, const std::string& prefix);

private:
    struct Touch { Vec3 n, at; float gap = 0, mass = 0; int shape = -1, triangle = -1, body = -1; uint8_t material = 0; bool loose = false; };
    static constexpr int kMaxTouch = 24;
    struct Touches { Touch t[kMaxTouch]; int count = 0; };
    struct Ground { bool found = false, walkable = false; Vec3 n, point; float drop = 0; int body = -1, shape = -1; uint8_t material = 0; };
    struct Push { int body = -1; Vec3 impulse, at; bool steady = false; };  // at: from the feet

    void gather(const World& w, float reach, Touches& out) const;
    QueryFilter filter(int ignore) const;
    RayHit sweep(const World& w, const DVec3& feet, float height, Vec3 move, int ignore = -2) const;
    float way(const World& w, const DVec3& feet, float height, Vec3 move, RayHit& h, int ignore = -2) const;
    Vec3 trueNormal(const World& w, const RayHit& h) const;
    bool walkable(Vec3 n) const;
    void free(const World& w);
    Ground findGround(const World& w, float reach) const;
    Vec3 alongGround(Vec3 wish, const Touches& t) const;
    bool climbStep(const World& w, Vec3 wish, float& done);
    void walk(const World& w, float dt);
    void fall(const World& w, float dt);
    void slide(const World& w, Vec3 move, Vec3& velocity);
    void meetBodies(const World& w, float dt);
    void carry(const World& w, float dt);
    void stand(const Ground& g, const World& w);
    void leave();
    void push(int body, Vec3 impulse, Vec3 at, bool steady);
    void tell(CharacterEventType type, float speed);
    Vec3 middle(float height) const { return up_ * (0.5f * height); }

    DVec3 feet_;              // of the capsule: a skin above the ground
    Vec3 up_{0, 1, 0};
    Quat turn_;               // of the capsule: Y to up
    Vec3 v_;                  // on the ground: along it, relative to it; else in the world
    CharacterState state_;
    int proxy_ = -1, proxyShape_ = -1;
    float sinceGround_ = 1e9f, sinceJump_ = 1e9f, sinceWish_ = 1e9f, wedged_ = 0;  // s
    float walked_ = 0;        // m since the last step
    int foot_ = 0, events_ = 0, pushes_ = 0;
    float eye_ = 0;
    float dt_ = 0;
    bool held_ = false, moved_ = true;
    CharacterEvent event_[kMaxEvents];
    Push push_[8];
};

// Many characters: prepare() in parallel, apply() in order. The result does not depend on the threads.
struct CharacterStats { int characters = 0; float ms = 0; };
CharacterStats updateCharacters(World& w, Character* characters, int count, float dt, Jobs* jobs = nullptr);

}  // namespace d3::phys::dim3
