// What one step of the simulation says to the sound: floats and whole numbers of 4 bytes only, so that the native program
// can pass it between threads and the web page to its audio worklet as plain memory. No sound is made here.
#pragma once
#include <cstdint>

namespace d3sound {

// The materials of demo.cpp (enum Look) by the same numbers.
enum Matter : int32_t { kNone = 0, kAsphalt, kTurf, kWood, kClay, kPane, kSteel, kCement, kPlastic, kFlesh, kRubber, kFabric, kRock, kCarBody, kSand, kWater };

struct Event {
    enum Kind : int32_t { Hit, Break, Splash, Blast, Landing } kind;
    int32_t a, b;           // Matter of the thing and of what it met. Blast: a = 0 charge, 1 petrol; b = 0 on the ground, 1 in water, -1 in the soil
    float at[3];            // m
    float energy;           // J. Blast: kg of explosive
    float speed;            // m/s. Blast: kg of petrol
    float size[3];          // m, half the box around the thing
    float mass;             // kg of the thing, 0: it stands fast
    float mine;             // 1: the player's car is one of the two
    float age;              // s since it happened
};

struct Car {
    int32_t preset;         // the car's number in the demo, -1: none
    float at[3], ahead[3];  // m; the nose, a unit vector
    float length;           // m, half of it
    float rpm, load, gas, idle, most;   // rpm; 0..1; 0..1; rpm; rpm
    int32_t gear;
    float speed, brake;     // m/s; 0..1
    float hard, sand, turf; // wheels that roll on asphalt, on sand, on earth or grass; each with its load against that at rest
    float squeal, plough;   // m/s of sliding times share of the load: on asphalt; on soft ground
    float wet;              // 0..1, of the ground under the wheels
    float wade;             // m^3/s of water that the wheels and the body push aside
    float sunk;             // 0..1, how far the mouth of the exhaust is under water
    float drops;            // drops a second that hit the body
    float drips;            // 0..1: water on it that runs off
    float nitro, jolt;      // 0..1; m/s, the fastest of its dampers
};

struct Fire { float at[3], power, wide, gas; };                     // W; m; 0 wood, 1 gas, 2 petrol
struct Rub { int32_t body, matter, on; float at[3], size[3], slide, roll, force; };   // m/s; m/s; N

constexpr int kCars = 4, kFires = 6, kRubs = 6;
struct Scene {              // the last step; events travel on their own
    int32_t era;            // another number: a new scene
    float pace;             // 1 real time, 0.25 slowed down four times
    float wind[3], wet;     // m/s; 0..1
    float rain;             // 0..1
    float pond[3], waves;   // the middle of what moves in the pond, m; J/kg of its moving water, mean
    float spray[3], falling;// the middle of the drops in the air; W, energy that they bring down
    float level;            // m, of the pond
    Car car[kCars];         // the player's first
    Fire fire[kFires];
    Rub rub[kRubs];
};

// Who listens. Filled by the program around.
struct Ears { float at[3], ahead[3]; float inside, under; };        // m; unit vector; 0..1: in the cab; 0..1: head under water

}  // namespace d3sound
