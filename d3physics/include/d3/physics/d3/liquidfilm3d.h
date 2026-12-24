// D3 Physics 3D: liquid for the cinema. Compute once, as slowly as it takes, write to a file, play back at any speed.
//
//     LiquidFilmMaker film;
//     film.open("wave.d3lq", liquid, 30);                      // or resume(...) after a break
//     while (film.frames() < 300) {
//         for (int s = 0; s < 4; ++s) { liquid.step(1 / 120.0f, &world); world.step(1 / 120.0f); }
//         film.add(liquid, extra);                             // extra: whatever belongs to the frame, poses of bodies say
//         if (paused) { film.pause(liquid, extra); return; }   // leaves wave.d3lq and wave.d3lq.state
//     }
//
// A frame is the surface (LiquidMesh), rounded to 1/512 of a cell, 1/256 m/s and about 0.01 degrees; roughly 25 bytes per
// vertex. Only one frame is in memory at a time, when writing and when reading. Every frame has a checksum, and a file that
// ends in the middle of one plays up to there. All numbers are little-endian.
#pragma once

#include <cstdint>
#include <memory>
#include <string>
#include <vector>

#include "d3/physics/d3/liquid3d.h"

namespace d3::phys::dim3 {

constexpr uint32_t kLiquidFilmVersion = 1;

class LiquidFilmMaker {
public:
    LiquidFilmMaker();
    ~LiquidFilmMaker();
    bool open(const std::string& path, const Liquid& liquid, float framesPerSecond);  // overwrites the file
    bool add(Liquid& liquid, const std::vector<uint8_t>& extra = {});                 // a frame; false: disk full or not open
    // Writes the whole state of the liquid (and `extra`, the rest of the scene) next to the film. The film stays open.
    bool pause(const Liquid& liquid, const std::vector<uint8_t>& extra = {});
    // Goes on where pause() was called last: the liquid gets its state back and frames written after it are cut off. The
    // liquid must be of the same size, with the same ground. What follows has the same bits as without a break.
    bool resume(const std::string& path, Liquid& liquid, std::vector<uint8_t>* extra = nullptr);
    int frames() const;
    int64_t bytes() const;                                      // written so far
    bool close();                                               // false: something was not written
    const std::string& error() const;

private:
    struct Data;
    std::unique_ptr<Data> d_;
};

class LiquidFilm {
public:
    LiquidFilm();
    ~LiquidFilm();
    bool open(const std::string& path);                         // reads the table of frames, not the frames
    int frames() const;
    float framesPerSecond() const;
    float cell() const;                                         // m
    bool read(int frame, LiquidMesh& out, std::vector<uint8_t>* extra = nullptr);  // false: damaged or not there
    // The surface at a time between frames: the nearest frame with its vertices moved along their velocity.
    bool at(double seconds, LiquidMesh& out);
    const std::string& error() const;

private:
    struct Data;
    std::unique_ptr<Data> d_;
};

}  // namespace d3::phys::dim3
