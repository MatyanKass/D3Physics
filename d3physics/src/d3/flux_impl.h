// D3 Physics 3D: the inside of Flux. The public side is d3/physics/d3/flux.h.
//
//   flux_shapes.cpp  shapes of the World as Flux sees them; chords; what lies between two points
//   flux_grid.cpp    voxel levels: surfaces on the faces between cells
//   flux_table.cpp   shadow tables of the sun and the lamps
//   flux_sweep.cpp   lattice sweeps: energy from surface to surface
//   flux_sound.cpp   paths and reverberation of sound
//   flux.cpp         light, schedule, questions, the public class
#pragma once

#include <cmath>
#include <cstdint>
#include <memory>
#include <vector>

#include "collide.h"
#include "d3/core/hash.h"
#include "d3/core/jobs.h"
#include "d3/core/simd.h"
#include "d3/physics/d3/flux.h"

namespace d3::phys::dim3::flux {

using simd::F4;
using simd::M4;
using simd::V3x4;

template <class T> inline T& at(std::vector<T>& v, size_t i) { return v[i]; }
inline Vec3 axisVec(int a, float s) { return {a == 0 ? s : 0.0f, a == 1 ? s : 0.0f, a == 2 ? s : 0.0f}; }
inline F4 f4(const Radiant& r) { return simd::set(r.r, r.g, r.b, r.heat); }
inline Radiant radiant(F4 v) { alignas(16) float t[4]; simd::store(t, v); return {t[0], t[1], t[2], t[3]}; }

// ---------------------------------------------------------------- shapes

struct Solid {
    ShapeType type = ShapeType::Sphere;
    DVec3 at;                      // of the shape frame
    Mat3 R;
    Vec3 half;
    float radius = 0;
    std::shared_ptr<const Hull> hull;
    std::shared_ptr<const TriMesh> mesh;
    std::shared_ptr<const HeightField> field;
    std::shared_ptr<const VoxelGrid> voxels;
    Vec3 normal;                   // Plane, world axes; solid behind
    Vec3 mid, ext;                 // box in the shape frame (not for planes)
    DVec3 lo, hi;                  // world box
    int32_t body = -1;             // id, -1: the ground plane
    int32_t shape = -1;            // slot in the World
    uint32_t gen = 0;
    uint16_t surf = 0;
    bool ownSurf = false;          // surf comes from the body, not from triangles
    bool fixed = false;
    bool alive = false;
    bool closed = false;           // a mesh without borders, a block world: has an inside
    bool sheet() const { return type == ShapeType::Mesh || type == ShapeType::HeightField || type == ShapeType::Voxels; }
};

// The world boxes of all solids side by side: four are tested at once, first those of whole groups of 16.
struct Boxes {
    static constexpr size_t kGroup = 16;
    struct Six { std::vector<float> lo[3], hi[3]; } one, group;  // rounded outwards; a dead slot is an empty box
    size_t count = 0;
    static float pad(double v) { return float(std::fabs(v) * 2.4e-7) + 1e-3f; }
    void resize(size_t n) {
        n = (n + 63) & ~size_t(63);  // whole groups, and a multiple of four of them
        if (n <= count) return;
        count = n;
        for (int a = 0; a < 3; ++a) { one.lo[a].resize(n, 3e30f); one.hi[a].resize(n, -3e30f); group.lo[a].resize(n / kGroup, 3e30f); group.hi[a].resize(n / kGroup, -3e30f); }
    }
    void reset() { count = 0; for (Six* s : {&one, &group}) for (int a = 0; a < 3; ++a) { s->lo[a].clear(); s->hi[a].clear(); } }
    void clear(size_t i) { for (int a = 0; a < 3; ++a) { one.lo[a][i] = 3e30f; one.hi[a][i] = -3e30f; } fit(i / kGroup); }
    void put(size_t i, const DVec3& l, const DVec3& h) {
        const double L[3] = {l.x, l.y, l.z}, H[3] = {h.x, h.y, h.z};
        for (int a = 0; a < 3; ++a) { one.lo[a][i] = float(L[a]) - pad(L[a]); one.hi[a][i] = float(H[a]) + pad(H[a]); }
        fit(i / kGroup);
    }
    void fit(size_t g) {
        for (int a = 0; a < 3; ++a) {
            float l = 3e30f, h = -3e30f;
            for (size_t i = g * kGroup; i < (g + 1) * kGroup; ++i) { l = minf(l, one.lo[a][i]); h = maxf(h, one.hi[a][i]); }
            group.lo[a][g] = l; group.hi[a][g] = h;
        }
    }
    // test(boxes, first of four) -> bits of those that may matter; fn(slot), ascending.
    template <class T, class F> void walk(T&& test, F&& fn) const {
        for (size_t g = 0; g < count / kGroup; g += 4) for (int m = test(group, g), k = 0; m; m >>= 1, ++k) if (m & 1)
            for (size_t i = (g + size_t(k)) * kGroup, e = i + kGroup; i < e; i += 4)
                for (int b = test(one, i), j = 0; b; b >>= 1, ++j) if (b & 1) fn(i + size_t(j));
    }
    // Every solid whose box may touch the given one.
    template <class F> void visit(const DVec3& l, const DVec3& h, F&& fn) const {
        const F4 lx = simd::splat(float(l.x) - pad(l.x)), ly = simd::splat(float(l.y) - pad(l.y)), lz = simd::splat(float(l.z) - pad(l.z));
        const F4 hx = simd::splat(float(h.x) + pad(h.x)), hy = simd::splat(float(h.y) + pad(h.y)), hz = simd::splat(float(h.z) + pad(h.z));
        walk([&](const Six& s, size_t i) {
            return simd::bits((simd::loadu(&s.lo[0][i]) <= hx) & (simd::loadu(&s.hi[0][i]) >= lx) & (simd::loadu(&s.lo[1][i]) <= hy) & (simd::loadu(&s.hi[1][i]) >= ly) & (simd::loadu(&s.lo[2][i]) <= hz) & (simd::loadu(&s.hi[2][i]) >= lz));
        }, fn);
    }
    // The same for an endless beam along r x u: x0..x1 along r and y0..y1 along u, in metres from `o`.
    template <class F> void visitBeam(const DVec3& o, Vec3 r, Vec3 u, float x0, float x1, float y0, float y1, F&& fn) const {
        const F4 half = simd::splat(0.5f), ox = simd::splat(float(o.x)), oy = simd::splat(float(o.y)), oz = simd::splat(float(o.z));
        const float extra = pad(std::fabs(o.x) + std::fabs(o.y) + std::fabs(o.z)) * 2;
        walk([&](const Six& s, size_t i) {
            const F4 lx = simd::loadu(&s.lo[0][i]), hx = simd::loadu(&s.hi[0][i]), ly = simd::loadu(&s.lo[1][i]), hy = simd::loadu(&s.hi[1][i]), lz = simd::loadu(&s.lo[2][i]), hz = simd::loadu(&s.hi[2][i]);
            const F4 cx = (lx + hx) * half - ox, cy = (ly + hy) * half - oy, cz = (lz + hz) * half - oz, ex = (hx - lx) * half, ey = (hy - ly) * half, ez = (hz - lz) * half;
            auto outside = [&](Vec3 n, float a, float b) {
                const F4 c = cx * simd::splat(n.x) + cy * simd::splat(n.y) + cz * simd::splat(n.z);
                const F4 e = ex * simd::splat(std::fabs(n.x)) + ey * simd::splat(std::fabs(n.y)) + ez * simd::splat(std::fabs(n.z));
                return (c - e > simd::splat(b + extra)) | (c + e < simd::splat(a - extra));
            };
            return ~simd::bits(outside(r, x0, x1) | outside(u, y0, y1) | (hx < lx)) & 15;
        }, fn);
    }
    size_t bytes() const { return count * 24 + count / kGroup * 24; }
};

// Four parallel or fanned-out lines against one convex solid. o and d are in the shape frame.
// Entry t0 and exit t1 (t0 < t1) where the mask is set.
M4 chord4(const Solid& s, const V3x4& o, const V3x4& d, F4& t0, F4& t1);
bool chord(const Solid& s, const DVec3& origin, Vec3 d, float& t0, float& t1);
Vec3 normalAt(const Solid& s, Vec3 local);  // of a point on the surface, shape frame -> world axes

// Where a line goes through the skin of a mesh, height field or block world, in order, from either side.
struct Crossing { float t, cosine; uint16_t surf; bool in; };  // t: share of the line; in: from the side the triangle looks to
constexpr int kCrossings = 64;
int crossings(const Solid& s, Vec3 o, Vec3 l, Crossing out[kCrossings]);  // o + l * t, 0 <= t < 1, shape frame
bool isClosed(const TriMesh& m);            // every edge has a neighbour on the other side

// ---------------------------------------------------------------- voxel levels

enum FaceFlag : uint8_t { kOpaque = 1, kClear = 2, kHasA = 4, kHasB = 8, kSkinA = 16 };  // kSkinA: surfA is a clear skin
constexpr int kSkinShift = 5;      // the three bits above: clear skins on the line, in halves of their nominal thickness, up to 7

// What lies on the line from the centre of a cell (side A) to the next one along an axis (side B).
struct Face {
    uint16_t surfA, surfB;         // rows of the material table
    uint16_t nA, nB;               // normals, see packNormal
    uint8_t tA, tB;                // way from the own centre to the surface, 255 = to the other centre
    uint8_t thick;                 // solid part of the line, same scale; skins apart
    uint8_t flags;
};
constexpr int kBrick = 8, kBrickCells = 512;
struct Page {
    Face face[kBrickCells][3];     // x + 8 * (y + 8 * z), axis
    uint64_t solid[8];             // bit x + 8 y of plane z: the centre is inside something opaque
};
constexpr int32_t kEmptyBrick = -1, kSolidBrick = -2;

uint16_t packNormal(Vec3 n);
Vec3 unpackNormal(uint16_t p);

struct Grid {
    int n = 0, bn = 0;             // cells, bricks per axis
    float h = 1;                   // m
    int64_t corner[3] = {0, 0, 0}; // in cells of this level, multiples of 8
    bool placed = false;
    std::vector<int32_t> fixedPage, page;  // per brick, addressed by world brick modulo bn
    std::vector<Page> pool;
    std::vector<int32_t> freePages, movingPages;
    std::vector<uint8_t> dirty;    // per brick: must be stamped again
    bool anyDirty = false;
    uint32_t version = 0;          // changes with the contents

    void init(int cells, float cell);
    DVec3 cornerPoint() const;     // world place of the corner of cell 0
    int brickSlot(int bx, int by, int bz) const {
        const int m = bn - 1;
        return int(((corner[0] >> 3) + bx) & m) + bn * (int(((corner[1] >> 3) + by) & m) + bn * int(((corner[2] >> 3) + bz) & m));
    }
    const Page* pageAt(int bx, int by, int bz, int32_t& code) const {
        code = page[size_t(brickSlot(bx, by, bz))];
        return code >= 0 ? &pool[size_t(code)] : nullptr;
    }
    bool solidAt(int x, int y, int z) const;
    const Face* faceAt(int x, int y, int z, int axis) const;  // null: open
    void moveTo(const int64_t c[3]);                          // new bricks become dirty
    void markDirty(const DVec3& lo, const DVec3& hi);
    // Stamps dirty bricks of one plane bz again from the fixed solids; returns the bricks done.
    int refresh(const std::vector<Solid>& solids, const Boxes& boxes, int bz);
    void beginMoving();                                       // forget moving shapes
    void stampMoving(const Solid& s);
    size_t bytes() const;

private:
    struct Region { int lo[3], hi[3]; bool moving; };
    int32_t newPage();
    Page& writable(int bx, int by, int bz, bool moving);
    void stamp(const Solid& s, const Region& r);
    void stampConvex(const Solid& s, const Region& r);
    void stampSheet(const Solid& s, const Region& r);
    void setSide(int x, int y, int z, int axis, bool b, float t, Vec3 n, uint16_t surf, bool moving, bool clearSkin = false);
    void mark(int x, int y, int z, int axis, float thick, uint8_t flag, bool moving);
    void markSkin(int x, int y, int z, int axis, int halves, bool moving);  // clear
    friend struct Stamper;
    const std::vector<uint8_t>* clearSurf = nullptr;
public:
    void setClearTable(const std::vector<uint8_t>* t) { clearSurf = t; }
};

// ---------------------------------------------------------------- material rows

struct SurfRow {
    alignas(16) float albedo[4];
    alignas(16) float emit[4];     // W/m^2, own light and heat above the surroundings
    alignas(16) float absorb[4];   // 1/m
    float ior = 1, gamma = 0;
    float bounce[kBands], pass[kBands];  // sound: 1 - absorption; energy through a wall of refThickness
    float refThickness = 0.1f;
    float lossDb[kBands];
    bool clear = false;
};

// Mean transmission and reflection of an uncoated pane for light from all sides, and per angle.
float fresnel(float cosine, float ior);
float paneReflection(float cosine, float ior);  // both surfaces, incoherent
F4 paneTint(const SurfRow& s, float length, float cosine);  // length: m of glass along the way
// Light through the skin of a clear mesh, once: `wallThickness` of an open one; half of it, and one of the two surfaces, of a closed one.
F4 skinTint(const SurfRow& s, bool closed, float cosine);

// Room for n elements without the doubling of std::vector: an eighth to spare.
template <class V> void makeRoom(V& v, size_t n) { if (v.capacity() < n) v.reserve(n + n / 8 + 4); }

// ---------------------------------------------------------------- shadow tables

// Depths seen from a light through a square window. Orthographic: the way along `f` from the
// plane through `origin`. Perspective: the same, rays spread from `origin`.
struct Table {
    int n = 0;
    bool persp = false;
    DVec3 origin;                  // corner of the window (ortho) or the light itself
    Vec3 r, u, f;                  // right, up, forward: unit vectors
    float cell = 0;                // ortho: m per cell; persp: tangent per cell
    float half = 0;                // persp: tangent at the edge
    float reach = 0;               // m
    std::vector<float> depth, moving;        // nearest opaque thing: fixed shapes, moving shapes
    std::vector<float> glass, movingGlass;   // nearest clear thing
    std::vector<uint32_t> tint, movingTint;  // what all clear things on the way let through, RGBA8
    bool anyGlass = false, anyMovingGlass = false, anyMoving = false;
    bool anySkin = false;                    // depths of meshes: odd numbers, see flux_table.cpp
    int movingRect[4] = {0, 0, 0, 0};        // x0 y0 x1 y1 touched by moving shapes
    // Tables of lamps keep 16 bits per depth instead: (code / 65534)^2 of `reach`, 65535: nothing there; the last bit says
    // skin here too. The rounding stays below the margin of look() for ranges up to 800 m. They are drawn in a common Table and then taken over.
    bool packed = false;
    std::vector<uint16_t> depth16[2], glass16[2];  // fixed, moving

    void init(int cells);                    // frees everything: memory comes with the first shape of its kind
    void clearFixed(const int rect[4]);      // x0 y0 x1 y1
    void clearMoving();
    void take(Table& brush, bool asMoving);  // what is in the moving layer of the brush; wipes the brush
    void aimAt(const Table& t);              // the same view, own memory
    int draw(const Solid& s, const std::vector<SurfRow>& rows, bool intoMoving, const int rect[4]);
    void scroll(int dx, int dy);             // ortho: the window moves by whole cells; the new part is not drawn yet
    bool window(const Solid& s, const int rect[4], int out[4], float& nearest) const;  // the cells its box may cover, its least depth
    // Share of light that arrives at the point `rel` (from origin) of a surface with this normal
    // (zero: a point in the air). `inside` is false outside of the window.
    // `check`: how many metres of the line from the point to the light need an exact look. 0: none; kWholeWay: some of the
    // four cells around see the light and some do not; in between: the answer holds unless a skin is that near.
    // `slack`: how far the point may lie off its surface, m.
    static constexpr float kWholeWay = 1e30f;
    F4 look(Vec3 rel, Vec3 normal, float slack, bool& inside, float& check) const;
    size_t bytes() const;
};

// ---------------------------------------------------------------- lattice sweeps

struct Surfel {                    // one visible side of a closed face
    int32_t cell;                  // of the air in front
    uint16_t surf, normal;
    uint8_t axis, side;            // side 0: A, looks along -axis; 1: B, looks along +axis
    uint8_t t, tilted;             // way from the cell centre to the surface / 255; not parallel to the face
};
struct Wall {                      // a closed face and its surfels, -1: none
    int32_t cell;                  // side A
    int32_t a, b;                  // surfels
    uint16_t glass;                // 0: opaque, else 1 + index of the pane
    uint8_t axis, tilted;
};
struct Through { int32_t a, b, wall; };  // sound: two surfels on the two sides of a wall that lets some through
// Energy let through, tabled over 0..1. A face with a surface: over the cosine to it, with Fresnel and the
// bent way inside. A step within something thick: over the share of the step in the true length of the way.
struct Pane { alignas(16) float t[4][4]; bool skin; };

// What a finished cycle leaves for the questions: irradiance on six sides of each probe.
struct Field {
    int n = 0, groups = 1;
    float h = 0;
    int64_t corner[3] = {0, 0, 0};
    bool valid = false;
    std::vector<int32_t> probe;    // per cell, -1: none
    std::vector<uint8_t> open;     // bits 0..2: the face to +x, +y, +z is open; 3: solid
    std::vector<int32_t> cells;    // of each probe
    std::vector<uint8_t> cut;      // probe * 6: way from the centre to the surface towards +x -x +y .., 255 = one cell
    std::vector<F4> e;             // probe * 6 * groups; sides +x -x +y -y +z -z; empty in the one being made
    int cellOf(int x, int y, int z) const { return x + n * (y + n * z); }
};
// The steps of a slanted surface have more area than the surface: |n|_1 times as much.
inline float surfelShare(Vec3 n) { return 1.0f / (std::fabs(n.x) + std::fabs(n.y) + std::fabs(n.z)); }
// Irradiance on a surface with normal n from the six sides.
F4 evaluate(const F4* six, Vec3 n);
// Six sides at a point p (in cells from the corner) that belongs to `cell`, only from cells that can be
// reached from there. False: nothing there.
bool gather(const Field& f, Vec3 p, int32_t cell, int group, F4 out[6]);

DVec3 fieldCorner(const Field& f);

struct Direction { float a, b, weight; uint32_t phaseU, phaseV; };  // slopes against the main axis

// One direction bundle in flight: the rays of one octant and main axis.
struct Sweeper {
    int octant = 0, main = 0, lane = 0;
    Direction dir[8];
    Vec3 d[8];                     // unit vectors
    uint32_t phaseU[8], phaseV[8];
    int su[8], sv[8];
    std::vector<F4> rays;          // [k][n rows][2 n columns][group]: columns never wrap, rows do
    std::vector<F4*> row;          // [k][v]: + u * groups is the ray that is in cell (u, v) now
    std::vector<F4> out;           // what left the level
    std::vector<F4> in;            // what came in
};

struct Lists;                      // events of one main axis, flux_sweep.cpp

constexpr int kOctants = 8, kLanes = 2, kSweepers = 4;

// Sweeps over one grid. Light: 1 group of four channels, sound: 2.
struct Transport {
    Grid* grid = nullptr;
    int n = 0, groups = 1, perCycle = 1;
    std::vector<Surfel> surfels;
    std::vector<Wall> walls;
    std::vector<Pane> panes;
    std::vector<F4> shine;         // radiance leaving each surfel, by group
    std::vector<F4> gloom;         // mean radiance arriving at each surfel
    std::vector<F4> pass;          // sound: energy let into each wall, by group
    std::vector<Through> through;
    std::vector<int32_t> lastIn;   // while the lists are made: the wall by which a line went into something solid
    bool sounding = false;
    Field field, next;             // published; being made
    std::vector<F4> acc[kLanes];   // probe (in the order of the main axis) * 6 * groups
    std::vector<F4> sum;           // probe * 6 * groups
    std::unique_ptr<Lists> lists;
    Sweeper sweeper[kSweepers];
    double weight[6] = {};         // of the directions that hit each side
    int axis = 0, round = 0, layer = 0;
    uint64_t cycle = 0;            // chooses the directions
    std::vector<F4> escaped, entered;  // by side of the level and group; after finishSums the first groups
                                       // hold the sums, in irradiance on a cell face; rays within solids do not count
    std::vector<float> border[6];      // low and high side of each axis: 1 where the cell there is air

    // light coming in from outside: constant per direction, or from the records of a coarser level
    struct Inflow { virtual ~Inflow() = default; virtual void prepare() const {} virtual void at(const Sweeper& s, int k, int face, int layer, int g, F4* out) const = 0; };
    const Inflow* inflow = nullptr;
    // record for a finer level
    struct Record {
        int nc = 0;                // cells of the finer level in ours, per axis
        int64_t corner[3] = {0, 0, 0};
        std::vector<F4> rays;      // slot * 3 * nc * nc
        bool valid = false;
    } record;

    Transport();
    ~Transport();
    Transport& operator=(Transport&&) noexcept;
    void init(Grid* g, int groups, int perCycle);
    // Surfels, walls, probes, open bits: begin, every plane of bricks in turn, end. The grid must not change meanwhile.
    void beginLists(bool sound);
    void listPlane(const std::vector<SurfRow>& rows, int bz);
    void endLists();
    void beginSweeps();
    void beginAxis();                    // events of the main axis `axis`
    void beginRound();
    // Moves all four sweepers on by some layers; false: the round is over.
    bool advance(int layers, Jobs* jobs);
    void endAxis();
    void finishSums();                   // sum becomes irradiance
    int64_t axisCost() const;            // work of one round
    size_t bytes() const;
    static int slotOf(int octant, int main, int k, int perCycle) { return ((octant * 3 + main) * perCycle) + k; }

private:
    template <int G> void run(Sweeper& s, int from, int to);
    void aim(Sweeper& s, int k);           // sets the row pointers
    template <int G> void refillColumn(Sweeper& s, int k, int layer);
    template <int G> void refillRow(Sweeper& s, int k, int layer);
    void recordLayer(const Sweeper& s, int w);
};

Direction direction(uint64_t cycle, int k, int perCycle, int octant, int main);

// ---------------------------------------------------------------- the module

struct SkyInflow : Transport::Inflow {
    FluxSky sky;
    float dim = 1;
    int fineCells = 64;
    F4 radiance(Vec3 travel) const;
    void at(const Sweeper& s, int k, int face, int layer, int g, F4* out) const override;
};
struct CoarseInflow : Transport::Inflow {
    const Transport *coarse = nullptr, *fine = nullptr;
    const SkyInflow* sky = nullptr;
    int ratio = 4;
    // From Flux::Data, `scene`: the shapes in a box, and whether light passes between two points in it.
    const void* scene = nullptr;
    void (*collect)(const void* scene, const DVec3& lo, const DVec3& hi, std::vector<uint32_t>& shapes) = nullptr;
    bool (*clear)(const void* scene, const std::vector<uint32_t>& shapes, const DVec3& a, const DVec3& b) = nullptr;
    mutable std::vector<uint32_t> shapes;
    // For the six sides of the finer level, 2 * axis + (1: the high one), and each of its cells there, i + n * j along the
    // next two axes: a cell of the record, i + 256 * j along the same axes, on the same side of every wall, 65535: none. A coarse cell
    // cut by a wall has its centre on one side only. Made for these corners and this cycle of the coarser level:
    mutable std::vector<uint16_t> map;
    mutable int64_t from[7] = {INT64_MIN, 0, 0, 0, 0, 0, 0};
    void prepare() const override;     // before the sweeps go on: `at` is called from several threads
    void at(const Sweeper& s, int k, int face, int layer, int g, F4* out) const override;
};

enum class Stage : uint8_t { Start, Refresh, Lists, Shade, Sweep, Finish };

struct Level {
    Grid grid;
    Transport light;
    SkyInflow sky;
    CoarseInflow outer;
    Stage stage = Stage::Start;
    int cursor = 0;
    int age = 0;                   // cycles since something big changed
    uint32_t seenBig = 0, seenSmall = 0;
    bool asleep = false;
    int64_t credit = 0;
    int startedAt = 0, lasted = 30;  // updates
    uint32_t version = 0;
    EnergyBooks books;
    std::vector<F4> landed;        // per surfel: direct irradiance
    Table sun;
    bool sunPlaced = false;
    std::vector<int32_t> sunRects;  // 4 numbers each: parts to draw again
    bool sunMovingStale = true;
};

struct Lamp {
    LampDef def;
    bool alive = false;
    uint32_t gen = 0;
    DVec3 at;
    Vec3 dir;
    Table face[6];                 // each remembers where the lamp was when it was drawn
    int faces = 0;
    uint8_t drawn = 0;             // bit per face: holds something true
    uint8_t staleFaces = 0, movingFaces = 0;  // to draw again: all, moving shapes only
    int next = 0;                  // face of the running turn
    float cosInner = 1, cosOuter = 0;
    DVec3 from;                    // where it was when `stale` was set last
    float reach = 0;               // range the tables are drawn for
    bool stale = true;             // everything
    bool movingStale = true;
};

struct Glow { int body = -1; Radiant emission; float temperature = 0; uint8_t material = 0; };

enum class Hear : uint8_t { Start, Ear, Lists, Shade, Sweep, Finish, Way };

struct SoundState {
    bool on = false;
    DVec3 at;                      // of the listener
    DVec3 used;                    // where the running cycle believes it to be
    int body = -2;                 // of the listener: does not muffle
    Transport tr;                  // over the grid of light level `level`, two groups: eight bands, seven used
    SkyInflow silence;
    Hear stage = Hear::Start;
    int cursor = 0, age = 0, level = 0;
    int64_t credit = 0;
    bool asleep = false;
    uint32_t seenBig = 0, seenSmall = 0, gridVersion = 0;
    Table ear[6];                  // what the listener can see
    std::vector<float> landed;     // per surfel: 1/m^2, straight from a source of 1 W at the listener
    float rt60[kBands] = {}, volume = 0, meanFreePath = 0, open = 0;
    // The shortest way through the air from the listener to every cell, for the field `tr.field`.
    std::vector<uint8_t> toward;   // per cell: which neighbour is nearer to the listener, 255: not reached, 254: here
    std::vector<uint16_t> way;     // tenths of a cell
    std::vector<int32_t> ring[18];
    int64_t wayCorner[3] = {0, 0, 0};
    int32_t wayFrom = -1;
    int wayCost = 0;
    bool wayValid = false;
};

}  // namespace d3::phys::dim3::flux

namespace d3::phys::dim3 {

struct Flux::Data {
    FluxParams* params = nullptr;
    FluxParams built;              // what the structure was made for
    Jobs* jobs = nullptr;
    FluxMaterial materials[256];
    std::vector<flux::Glow> glows;
    std::vector<flux::SurfRow> rows;   // 256 materials, then the glows
    std::vector<uint8_t> clear;
    bool rowsStale = true;

    FluxSun sun;
    FluxSky sky;
    bool sunOn = false;
    Vec3 sunRight, sunUp;
    std::vector<flux::Lamp> lamps;
    std::vector<GammaSource> gammas;
    std::vector<uint8_t> gammaAlive;

    std::vector<flux::Solid> solids;   // 0: the ground plane of the World, i: its shape slot i - 1
    flux::Boxes boxes;
    std::vector<DVec3> seenAt;
    std::vector<Quat> seenTurn;
    std::vector<int32_t> stillFor;     // updates without motion
    std::vector<int32_t> moving;       // slots, ascending
    int scan = 0;
    std::vector<std::pair<float, int32_t>> order;  // shapes to draw, near ones first

    std::vector<std::unique_ptr<flux::Level>> levels;
    flux::SoundState sound;
    uint32_t bigChange = 1, smallChange = 1;
    uint32_t bigShape = 1, smallShape = 1;  // the same without what concerns light only
    int updates = 0, cycles = 0, lampCursor = 0;
    DVec3 viewer, lastViewer;
    Vec3 speed;                        // m per update
    bool started = false;
    FluxStats stats;

    // flux_shapes.cpp
    void sync(const World& w, bool everything);
    void solidChanged(const flux::Solid& s);    // marks everything fixed that depends on this shape
    template <class F> void alongSolid(const flux::Solid& s, const DVec3& a, Vec3 d, float len, F&& fn) const;
    template <class F> void alongSegment(const DVec3& a, Vec3 d, int ignoreBody, F&& fn, int ignoreToo = -2) const;
    simd::F4 transmit(const DVec3& a, const DVec3& b, int ignoreBody) const;
    simd::F4 through(const flux::Solid& s, const DVec3& a, Vec3 d, bool lampAtEnd) const;  // light on the way from a to a + d

    // flux.cpp
    void build();
    void updateRows();
    void drawTables(bool all);
    int drawFace(flux::Lamp& l, int face);      // returns the work done
    void drawLamps(bool all, int work);
    flux::Table brush;                          // where the tables of lamps are drawn before they are packed
    void inOrder(const flux::Table& t, int32_t slot);  // adds to `order`
    simd::F4 directAt(const DVec3& p, Vec3 n, float slack = 0) const;  // slack: how far p may lie off its surface, m
    bool indirectAt(const DVec3& p, simd::F4 six[6], int from = 0) const;
    // Share of a + d * t, 0..1, before the line enters a shape. Shapes around `a` do not count.
    float freeUntil(const DVec3& a, Vec3 d) const;
    // The cell whose light a point shares: the nearest one whose centre it sees by the true shapes. -1: none.
    int32_t homeCell(const flux::Field& f, const DVec3& p) const;
    // Light on the way from p along d by the true shapes; d ends at the lamp, or is 1 m towards the sun.
    simd::F4 sees(const DVec3& p, Vec3 d, bool sun, int ignoreBody) const;
    // Does a mesh, height field or block world stand between p and p + d? The others are right in the tables.
    bool skinBetween(const DVec3& p, Vec3 d, int ignoreBody, bool clearToo) const;
    int64_t work(int level, int64_t budget);    // one level goes on; returns the work done
    void startCycle(flux::Level& l, int index);
    void shade(flux::Level& l, int index, int b, int e);
    void finishCycle(flux::Level& l, int part);

    // flux_sound.cpp
    int64_t soundWork(int64_t budget);
    void restartSound();
    void finishSound();
    int spreadWay(int steps);                   // returns the cells looked at, 0: done
    float speedOfSound = 343.2f;
};

// One shape on the way from a to a + d: fn(material row, metres inside, cosine at the entry, entry, exit);
// entry and exit as shares of d, not cut off at its ends.
template <class F> void Flux::Data::alongSolid(const flux::Solid& s, const DVec3& a, Vec3 d, float len, F&& fn) const {
    using namespace flux;
    if (!s.sheet()) {
        float t0, t1;
        if (!chord(s, a, d, t0, t1)) return;
        const float e = maxf(t0, 0), f = minf(t1, 1);
        if (!(e < f)) return;
        const Vec3 p = tmul(s.R, between(s.at, a) + d * (t0 > 0 ? t0 : t1));
        fn(s.surf, (f - e) * len, std::fabs(dot(normalAt(s, p), d)) / len, t0, t1);
        return;
    }
    Crossing c[kCrossings];
    const int n = crossings(s, tmul(s.R, between(s.at, a)), tmul(s.R, d), c);
    if (!s.closed) {  // every crossing is a wall of nominal thickness
        for (int i = 0; i < n; ++i) fn(c[i].surf, rows[c[i].surf].refThickness, c[i].cosine, c[i].t, c[i].t);
        return;
    }
    int depth = 0, least = 0;
    for (int i = 0; i < n; ++i) { depth += c[i].in ? 1 : -1; least = depth < least ? depth : least; }
    depth = -least;  // a itself is so deep inside
    float from = 0;
    int first = 0;
    for (int i = 0; i < n; ++i) {
        if (c[i].in) { if (depth++ == 0) { from = c[i].t; first = i; } }
        else if (--depth == 0) fn(c[first].surf, (c[i].t - from) * len, c[first].cosine, from, c[i].t);
    }
    if (depth > 0 && n > 0) fn(c[first].surf, (1 - from) * len, c[first].cosine, from, 1.0f);
}

// Everything solid on the way from a to a + d: fn(row of the material, metres inside, cosine at the
// entry). Shapes that contain an end count with the part between the ends. Overlapping shapes count twice.
template <class F> void Flux::Data::alongSegment(const DVec3& a, Vec3 d, int ignoreBody, F&& fn, int ignoreToo) const {
    using namespace flux;
    const float len = length(d);
    if (!(len > 1e-6f)) return;
    const DVec3 b = moved(a, d);
    const DVec3 low{std::fmin(a.x, b.x), std::fmin(a.y, b.y), std::fmin(a.z, b.z)}, high{std::fmax(a.x, b.x), std::fmax(a.y, b.y), std::fmax(a.z, b.z)};
    boxes.visit(low, high, [&](size_t slot) {
        const Solid& s = solids[slot];
        if (!s.alive || (s.body >= 0 && (s.body == ignoreBody || s.body == ignoreToo))) return;
        alongSolid(s, a, d, len, [&](uint16_t surf, float inside, float cosine, float, float) { fn(surf, inside, cosine); });
    });
}

}  // namespace d3::phys::dim3
