// D3 Physics 3D: a body of liquid. Waves that overturn, jets, sheets, splashes, a box filled by a hose.
//
// Where WaterSurface keeps one height per column, a Liquid fills space: particles carry the water and its motion, a
// grid makes it incompressible (FLIP: particles take the change of the grid's motion, and a small share of the motion).
// Ideas from papers, no code: walls and bodies cut the cells by the share of volume they fill and move together with the
// pressure, after Batty, Bertails & Bridson 2007, "A fast variational framework for accurate solid-fluid coupling";
// particles only near the surface, after Ferstl et al. 2016, "Narrow band FLIP for liquid simulations".
//
// Limits: no viscosity, no surface tension, no air (a closed bubble collapses). Waves shorter than about 16 cells run too
// slowly (8 cells: by a fifth), sheets thinner than about a cell tear into holes and drops. The memory is that of the whole
// box, 300 to 600 bytes per cell with its particles. surface() builds the whole mesh anew every time.
//
// Units: SI. Y is up. Same input, same bits, on every CPU and with any number of threads.
#pragma once

#include <cstdint>
#include <functional>
#include <memory>
#include <vector>

#include "d3/physics/d3/geometry.h"
#include "d3/physics/d3/math3.h"

namespace d3 { class Jobs; }

namespace d3::phys::dim3 {

class World;

struct LiquidDesc {
    DVec3 origin;                   // the lower corner
    int nx = 64, ny = 32, nz = 64;  // cells
    float cell = 0.125f;            // m
    int maxParticles = 1 << 20;
};

// A box of liquid that goes with something that moves: the bed of a truck, a tank. All lengths and velocities of the Liquid
// are then in the axes of that frame, and gravity in LiquidParams is only the scale of the solver's tolerance.
struct LiquidFrame {
    bool on = false;
    DVec3 pivot;                    // the point of the frame `pull` is given at
    Vec3 pull;                      // m/s^2: gravity less the acceleration of the pivot
    Vec3 spin, turning;             // rad/s and rad/s^2 of the frame: centrifugal, Coriolis and Euler forces come from these
};
struct LiquidBox { DVec3 lo, hi; }; // a solid along the axes, at rest

struct LiquidParams {
    float gravity = 9.81f;          // m/s^2
    LiquidFrame frame;              // on: no band, particles everywhere
    float density = 1000.0f;        // kg/m^3
    float flip = 0.95f;             // share of the motion finer than the grid that particles keep per step; 0: calm, 1: lively
    int iterations = 12;            // of the pressure, at most
    float tolerance = 4e-3f;        // stop when no cell gains or loses more than this share of what gravity moves in a step
    float travel = 3.0f;            // cells a particle may fly per sub-step
    int maxSubsteps = 4;
    int band = 3;                   // cells: only so near to the surface and to bodies there are particles; 0: everywhere
    float spread = 0.3f;            // share per step by which cells with too many particles expand: keeps the volume
};

struct LiquidStats {
    int particles = 0, waterCells = 0, substeps = 0, iterations = 0, bodies = 0;
    float residual = 0;             // m/s, worst cell after the last solve
    float maxSpeed = 0;             // m/s
    float msSort = 0, msToGrid = 0, msSolid = 0, msPressure = 0, msToParticles = 0, msTotal = 0;
};

// The surface for any renderer. It ends in the walls and is open at the sides of the box. To draw between two steps,
// move the vertices by their velocity.
struct LiquidMesh {
    static constexpr int kFloats = 10;   // per vertex: position from `origin` in m, normal out of the water, velocity of the
                                         // water in m/s, and how much water is behind the surface straight in, m (at most 16 cells)
    std::vector<float> vertices;
    std::vector<uint32_t> indices;       // triangles, counter-clockwise seen from the air
    DVec3 origin;
    double time = 0;
};

class Liquid {
public:
    LiquidParams params;

    explicit Liquid(const LiquidDesc& desc = {});
    ~Liquid();
    Liquid(const Liquid&);                        // a snapshot; it works on one thread until setJobs()
    Liquid(Liquid&&) noexcept;
    Liquid& operator=(Liquid&&) noexcept;

    void setJobs(Jobs* jobs);
    const LiquidDesc& desc() const;

    // Call before world.step(dt): it leaves the push of the water in the bodies.
    void step(float dt, World* world = nullptr);

    void setGround(std::function<double(double x, double z)> height);  // world heights, m
    void setBoxes(const std::vector<LiquidBox>& boxes);                // walls and blocks besides the ground

    // Water in every place `inside` says yes to, 8 particles per cell. Returns how many were added.
    int fill(const DVec3& lo, const DVec3& hi, const std::function<bool(const DVec3&)>& inside = {},
             const std::function<Vec3(const DVec3&)>& velocity = {});
    void clear();

    int count() const;
    DVec3 position(int index) const;
    Vec3 velocity(int index) const;
    float particleVolume() const;                    // m^3
    // The account of water, in particles: what is drawn (particles and full cells) plus what is owed to it. Only fill()
    // and clear() change it.
    int64_t volumeUnits() const;
    int64_t owedUnits() const;                       // the part that is not in the picture at the moment, + or -
    double volume() const { return double(volumeUnits()) * double(particleVolume()); }
    float fillAt(int i, int j, int k) const;         // share of water in a cell, about; > 0.5 is inside
    float pressureAt(int i, int j, int k) const;     // Pa, of the last step
    void surface(LiquidMesh& out);                   // of the last step
    Vec3 momentum() const;                           // N s
    double kineticEnergy() const;                    // J
    double potentialEnergy(double worldLevel) const; // J
    bool bodyPush(int body, Vec3& force, Vec3& torque) const;  // N and N m about the centre of mass, mean of the last step
    const LiquidStats& stats() const;
    size_t memoryBytes() const;
    uint64_t stateHash() const;
    // Everything the next step depends on, except params, ground and bodies. loadState: false if it is of another size or damaged.
    void saveState(std::vector<uint8_t>& out) const;
    bool loadState(const std::vector<uint8_t>& in);

    struct Data;
    Data& data() { return *d_; }
    const Data& data() const { return *d_; }

private:
    std::unique_ptr<Data> d_;
};

}  // namespace d3::phys::dim3
