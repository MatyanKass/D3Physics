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
    bool sheet() const { return type == ShapeType::Mesh || type == ShapeType::HeightField || type == ShapeType::Voxels; }
};

// Four parallel or fanned-out lines against one convex solid. o and d are in the shape frame.
// Entry t0 and exit t1 (t0 < t1) where the mask is set.
M4 chord4(const Solid& s, const V3x4& o, const V3x4& d, F4& t0, F4& t1);
bool chord(const Solid& s, const DVec3& origin, Vec3 d, float& t0, float& t1);
Vec3 normalAt(const Solid& s, Vec3 local);  // of a point on the surface, shape frame -> world axes

// ---------------------------------------------------------------- voxel levels

enum FaceFlag : uint8_t { kOpaque = 1, kClear = 2, kHasA = 4, kHasB = 8 };

// What lies on the line from the centre of a cell (side A) to the next one along an axis (side B).
struct Face {
    uint16_t surfA, surfB;         // rows of the material table
    uint16_t nA, nB;               // normals, see packNormal
    uint8_t tA, tB;                // way from the own centre to the surface, 255 = to the other centre
    uint8_t thick;                 // solid part of the line, same scale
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
    int refresh(const std::vector<Solid>& solids, int bz);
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
    void setSide(int x, int y, int z, int axis, bool b, float t, Vec3 n, uint16_t surf, bool moving);
    void mark(int x, int y, int z, int axis, float thick, uint8_t flag, bool moving);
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
    int movingRect[4] = {0, 0, 0, 0};        // x0 y0 x1 y1 touched by moving shapes

    void init(int cells);
    void clearFixed(const int rect[4]);      // x0 y0 x1 y1
    void clearMoving();
    void draw(const Solid& s, const std::vector<SurfRow>& rows, bool intoMoving, const int rect[4]);
    void scroll(int dx, int dy);             // ortho: the window moves by whole cells; the new part is not drawn yet
    bool window(const Solid& s, const int rect[4], int out[4]) const;  // the cells its box may cover
    // Share of light that arrives at the point `rel` (from origin) of a surface with this normal
    // (zero: a point in the air). `inside` is false outside of the window.
    F4 look(Vec3 rel, Vec3 normal, bool& inside) const;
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
struct Pane { alignas(16) float along[4], slant[4]; };  // energy let through when crossed head-on or sideways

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
    std::vector<F4> e;             // probe * 6 * groups; sides +x -x +y -y +z -z
    int cellOf(int x, int y, int z) const { return x + n * (y + n * z); }
};
// Irradiance on a surface with normal n from the six sides.
F4 evaluate(const F4* six, Vec3 n);
// Six sides at a point (in cells from the corner), only from cells the point can see. False: nothing there.
bool gather(const Field& f, Vec3 p, int group, F4 out[6]);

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
    std::vector<F4> pass;          // sound: energy let through each wall, by group (empty: opaque)
    Field field, next;             // published; being made
    std::vector<F4> acc[kLanes];   // probe (in the order of the main axis) * 6 * groups
    std::vector<F4> sum;           // probe * 6 * groups
    std::unique_ptr<Lists> lists;
    Sweeper sweeper[kSweepers];
    double weight[6] = {};         // of the directions that hit each side
    int axis = 0, round = 0, layer = 0;
    uint64_t cycle = 0;            // chooses the directions
    std::vector<F4> escaped, entered;  // of the whole cycle, by group

    // light coming in from outside: constant per direction, or from the records of a coarser level
    struct Inflow { virtual ~Inflow() = default; virtual void at(const Sweeper& s, int k, int face, int layer, int g, F4* out) const = 0; };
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
    void init(Grid* g, int groups, int perCycle);
    void buildLists(const std::vector<SurfRow>& rows, bool sound);  // surfels, walls, probes, open bits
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
    Table face[6];
    int faces = 0;
    float cosInner = 1, cosOuter = 0;
    bool stale = true;             // everything
    bool movingStale = true;
};

struct Glow { int body = -1; Radiant emission; float temperature = 0; uint8_t material = 0; };

struct SoundState {
    bool on = false, fresh = false, ready = false;
    DVec3 at;                      // of the listener
    DVec3 used;                    // where the running cycle believes it to be
    Transport tr;
    SkyInflow silence;
    Stage stage = Stage::Start;
    int cursor = 0, age = 0, level = 0;
    uint32_t seenBig = 0;
    Table ear[6];                  // what the listener can see
    float rt60[kBands] = {}, volume = 0, meanFreePath = 0;
    std::vector<F4> landed;
    F4 total[2], lost[2];          // running sums of a cycle
    // the shortest way through the air from the listener, in cells of the grid
    std::vector<float> way;
    int64_t wayCorner[3] = {0, 0, 0};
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

    std::vector<flux::Solid> solids;   // by shape slot of the World
    std::vector<DVec3> seenAt;
    std::vector<Quat> seenTurn;
    std::vector<int32_t> stillFor;     // updates without motion
    std::vector<int32_t> moving;       // slots, ascending
    int scan = 0;

    std::vector<std::unique_ptr<flux::Level>> levels;
    flux::SoundState sound;
    uint32_t bigChange = 1, smallChange = 1;
    int updates = 0, cycles = 0, lampCursor = 0;
    DVec3 viewer, lastViewer;
    Vec3 speed;                        // m per update
    bool started = false;
    FluxStats stats;

    // flux_shapes.cpp
    void sync(const World& w, bool everything);
    void solidChanged(const flux::Solid& s);    // marks everything fixed that depends on this shape
    template <class F> void alongSegment(const DVec3& a, Vec3 d, int ignoreBody, F&& fn) const;
    simd::F4 transmit(const DVec3& a, const DVec3& b, int ignoreBody) const;

    // flux.cpp
    void build();
    void updateRows();
    void drawTables(bool all);
    void drawLamp(flux::Lamp& l);
    simd::F4 directAt(const DVec3& p, Vec3 n) const;
    bool indirectAt(const DVec3& p, simd::F4 six[6], int from = 0) const;
    int64_t work(int level, int64_t budget);    // one level goes on; returns the work done
    void startCycle(flux::Level& l, int index);
    void shade(flux::Level& l, int index, int b, int e);
    void finishCycle(flux::Level& l, int index);

    // flux_sound.cpp
    int64_t soundWork(int64_t budget);
    void restartSound();
};

// Everything solid on the way from a to a + d: fn(row of the material, metres inside, cosine at the
// entry). Shapes that contain an end count with the part between the ends. Overlapping shapes count twice.
template <class F> void Flux::Data::alongSegment(const DVec3& a, Vec3 d, int ignoreBody, F&& fn) const {
    using namespace flux;
    const float len = length(d);
    if (!(len > 1e-6f)) return;
    const DVec3 b = moved(a, d);
    const double lx = std::fmin(a.x, b.x), hx = std::fmax(a.x, b.x), ly = std::fmin(a.y, b.y), hy = std::fmax(a.y, b.y), lz = std::fmin(a.z, b.z), hz = std::fmax(a.z, b.z);
    for (const Solid& s : solids) {
        if (!s.alive || s.lo.x > hx || s.hi.x < lx || s.lo.y > hy || s.hi.y < ly || s.lo.z > hz || s.hi.z < lz || (s.body == ignoreBody && ignoreBody >= -1)) continue;
        if (!s.sheet()) {
            float t0, t1;
            if (!chord(s, a, d, t0, t1)) continue;
            const float e = maxf(t0, 0), f = minf(t1, 1);
            if (!(e < f)) continue;
            const Vec3 p = tmul(s.R, between(s.at, a) + d * (t0 > 0 ? t0 : t1));
            fn(s.surf, (f - e) * len, std::fabs(dot(normalAt(s, p), d)) / len);
            continue;
        }
        // a skin: an entry and the exit after it are one body, a lonely crossing is a wall of nominal thickness
        const Vec3 o = tmul(s.R, between(s.at, a)), l = tmul(s.R, d);
        float from = 0, entry = -1, cosine = 1;
        uint16_t surf = s.surf;
        for (int guard = 0; guard < 32 && from < 1; ++guard) {
            RayCastOut hit;
            const Vec3 start = o + l * from;
            const bool any = s.mesh ? rayCast(*s.mesh, start, l, 1 - from, hit) : (s.field ? rayCast(*s.field, start, l, 1 - from, hit) : (s.voxels ? rayCast(*s.voxels, start, l, 1 - from, hit) : false));
            if (!any) break;
            const float t = from + hit.fraction, c = dot(hit.normal, l) / len;
            if (!s.ownSurf && hit.material) surf = hit.material;
            if (c < 0 && entry < 0) { entry = t; cosine = -c; }
            else { fn(surf, entry >= 0 ? (t - entry) * len : rows[surf].refThickness, entry >= 0 ? cosine : std::fabs(c)); entry = -1; }
            from = t + 1e-4f / len;
        }
        if (entry >= 0) fn(surf, minf((1 - entry) * len, rows[surf].refThickness), cosine);
    }
}

}  // namespace d3::phys::dim3
