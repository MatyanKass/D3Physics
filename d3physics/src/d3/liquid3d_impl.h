// D3 Physics 3D: what a Liquid is made of. Internal; the public side is d3/physics/d3/liquid3d.h.
//
// A box of cells with a border of two on every side. Lengths are in cells, velocities in m/s, pressure q = p dt / (rho h)
// in m/s, so the velocity of a face changes by a plain difference of q. Face (a, c) is the lower face of cell c along a.
//
// The particles are sorted by cell in every step. Slabs of kSlab layers in z are the unit of work of the transfers:
// a slab writes at most one layer beyond itself, so first all even slabs work, then all odd ones, and the sums come out
// in the same order with any number of threads.
#pragma once

#include <algorithm>
#include <atomic>
#include <cstring>
#include <functional>
#include <memory>
#include <vector>

#include "d3/core/jobs.h"
#include "d3/core/simd.h"
#include "d3/physics/d3/liquid3d.h"
#include "d3/physics/d3/world.h"
#include "simd_more.h"

namespace d3::phys::dim3 { struct Shape; }
namespace d3::phys::dim3::liq {

using namespace d3::simd;

// a1 a3 b1 b3
D3_INLINE F4 odds(F4 a, F4 b) {
#if D3_SIMD_SSE2
    return {_mm_shuffle_ps(a.v, b.v, 0xDD)};
#elif D3_SIMD_NEON
    return {vuzp2q_f32(a.v, b.v)};
#elif D3_SIMD_WASM
    return {wasm_i32x4_shuffle(a.v, b.v, 1, 3, 5, 7)};
#else
    return {{{a.v.f[1], a.v.f[3], b.v.f[1], b.v.f[3]}}};
#endif
}

// See Data::stretch.
D3_INLINE F4 straight(F4 t) { return t + splat(1.26f) * (t - splat(0.5f)) * t * (splat(1.0f) - t); }
inline float straight(float t) { return t + 1.26f * (t - 0.5f) * t * (1.0f - t); }

constexpr int kPad = 2;
constexpr int kSlab = 4;

// eight or four bytes at once
D3_INLINE uint64_t bytes8(const uint8_t* p) { uint64_t v; std::memcpy(&v, p, 8); return v; }
D3_INLINE uint32_t bytes4(const uint8_t* p) { uint32_t v; std::memcpy(&v, p, 4); return v; }
D3_INLINE void put8(uint8_t* p, uint64_t v) { std::memcpy(p, &v, 8); }

// bit k: byte k of a or b is at least `least`; the bytes are small, a and b below `least` + 128
D3_INLINE int reach4(uint32_t a, uint32_t b, int least) {
    if (least > 127) return 0;
    const uint32_t up = uint32_t(128 - least) * 0x01010101u, t = ((a + up) | (b + up)) & 0x80808080u;
    return t ? int((t >> 7) * 0x01020408u >> 24) : 0;
}

struct alignas(16) Grain {   // a particle: half a cache line
    float x, y, z, tag;   // cells from the corner of the border; tag: number of the seed, for nobody but the user
    float u, v, w, spare; // m/s
};

struct Row { int32_t c, n; };  // cells c .. c + n - 1, n a multiple of 4

struct Level {
    int sx = 0, sy = 0, sz = 0;
    std::vector<float> ax, ay, az;  // of the lower faces: 0 unless water on both sides
    std::vector<float> diag, inv;
    std::vector<float> q, r, t;
    std::vector<uint8_t> plain;     // per four cells: 1 when water is all around, so every face is 1; the finest only
    std::vector<Row> rows;
    std::vector<int32_t> first;     // row of every layer in z
    size_t cells() const { return size_t(sx) * size_t(sy) * size_t(sz); }
    int at(int i, int j, int k) const { return i + sx * (j + sy * k); }
};

// A body of the World as the water sees it in this step.
struct Hull1 {                      // one convex shape, in cells relative to the grid
    ShapeType type;
    Vec3 p; Mat3 R;                 // pose
    Vec3 half; float radius = 0;
    const Vec3* normals = nullptr; const float* offsets = nullptr; int faces = 0;  // in metres
    Vec3 lo, hi;                    // bounds, cells
    Vec3 p0; Mat3 R0;               // pose in the body, cells
    Vec3 lo0, hi0;                  // bounds there
};
// A wall thinner than two cells: its middle surface divides the cells. What it crosses between the middles of two cells is
// shut, however little of the face it fills.
struct Plate {
    Hull1 u;                        // at the pose of the last cut
    Vec3 n; float mid = 0;          // the plane: dot(n, x) = mid, cells
    float half = 0;                 // of its thickness, cells
    float margin = 0;               // cells: plates that meet at a corner overlap by it
    int32_t swimmer = 0;
    float down = 0, up = 0;         // sums of the parts of n below and above 0: how far the corners of a cell lie to its sides
};
// The plates near a particle, and how far it is above each.
struct NearPlates { int n = 0; struct { int32_t q; float here; } of[64]; };
struct Thin { bool on = false; Vec3 n; float mid = 0, half = 0; };   // of a hull, in its own axes, metres
// A hollow of a body whose water somebody else keeps (a Vessel): to the liquid it is solid, up to the rim.
struct Lid { int32_t body = -1; Vec3 at; Quat turn; Vec3 half; std::shared_ptr<const Hull> hull; };   // in the principal axes, metres
struct Swimmer {
    int32_t slot = -1, id = -1;
    Quat q;                         // principal axes
    Vec3 x;                         // centre of mass, cells
    Vec3 v, w;                      // expected without the water, m/s and rad/s
    float invMass = 0; Sym3 invI{}; // world axes
    float mass = 0;
    int32_t hull0 = 0, hull1 = 0;
    int32_t face0 = 0, face1 = 0;   // into faces
    int32_t cell0 = 0, cell1 = 0;   // into touches
    int box[6] = {};                // i0 j0 k0 i1 j1 k1, inclusive
    Vec3 dv, dw, gain, gainTurn;    // given by the water in this sub-step: velocities, N s and N m s
    Vec3 force, torque;             // of everything else, m/s^2 and rad/s^2
    Vec3 push, twist;               // of the water, sum over the step, N s and N m s
    bool moves = false;
    // with thin walls only
    bool thin = false;
    Vec3 x0; Quat q0;               // before the way of the last sub-step
    float reach0[6] = {}, reach1[6] = {};   // bounds of the hulls then and now
    bool fresh = false;             // nothing is known of where it was
    bool loaded = false;            // K holds: the water at shut faces moves with the body
    float K[6][6] = {};             // inverse of its mass and moments with that water
};
bool isWall(const Shape& s);
float distanceTo(const Hull1& s, Vec3 at, float h, Vec3& n);   // cells, positive outside, and its direction
struct SkinFace { int32_t c; int32_t axis; float part; bool shut = false; float below = 0, above = 0, water = 0, weight = 0, flow = 0; };
// part: share of the face the body closes. Of a shut one: how far the middles of the cells below and above it are from the
// wall, cells (negative: in it); the water between them and the wall that moves with it, and that rests on it; its velocity
struct Touch { int32_t c; Vec3 f, t; };                            // d(outflow of cell c) / d(velocity of the body)

}  // namespace d3::phys::dim3::liq

namespace d3::phys::dim3 {

struct Liquid::Data {
    LiquidDesc desc;
    Jobs* jobs = nullptr;
    struct Own {                                  // a copy gets one of its own
        std::unique_ptr<Jobs> p;
        Own() = default;
        Own(const Own&) : p(std::make_unique<Jobs>(1)) {}
        Own& operator=(const Own&) = delete;
    } own;
    int nx = 0, ny = 0, nz = 0, sx = 0, sy = 0, sz = 0;
    int stride[3] = {};
    float h = 0.125f;
    double time = 0;
    uint64_t steps = 0;
    uint32_t seeds = 0;

    std::vector<liq::Grain> grains, sorted;       // the first `count` count
    int32_t count = 0;
    // Deep water needs no particles: a cell more than `band` layers away from any empty cell or body is deep, full by
    // definition, and its flow lives on the grid alone. The account of water stays exact: particles + units of the deep
    // cells + ledger never changes by itself. The ledger is what the picture owes to the account, and is paid back by
    // letting the water swell a little.
    int band = 255;
    int64_t ledger = 0;
    float flip = 0.95f;
    std::vector<uint8_t> deep, dist, units, marks2;
    std::vector<uint16_t> wanted;
    bool keyed = false;                           // keys hold the cells of the particles
    std::vector<float> tops;                      // per chunk
    std::vector<int32_t> fresh, owed;
    std::vector<float> drift[3];                  // the flow after the pressure, carried along by itself
    std::vector<int32_t> cellStart;               // cells + 1
    std::vector<int32_t> keys, order;
    std::vector<int32_t> counts;                  // chunks * slabs
    std::vector<int32_t> slabStart;
    std::vector<std::vector<int32_t>> histo;      // per thread

    std::vector<float> pair[3];                   // momentum and weight, later new velocity and change
    std::vector<float> vel[3];
    std::vector<float> openStatic[3], open[3];    // free share of the volume around a face
    std::vector<float> roomStatic, room;          // free share of a cell
    std::vector<float> fullStatic, full;          // what a full neighbourhood would weigh
    std::vector<float> wall;                      // distance to the ground, cells (positive: outside); middle of the cell
    std::vector<float> fill;                      // 1: full of water
    std::vector<float> wet, gap;                  // 1: water (also cells in a wall with water at an open face); 1: air
    std::vector<uint8_t> rowOn, rowWas, rowDeep;  // rows along x (j + sy k) with work in them
    std::vector<uint8_t> marks;
    std::vector<int32_t> countRows;
    std::vector<float> press, dir, adir;          // q of the last solve; CG
    std::vector<liq::Level> level;
    std::vector<int32_t> rowWater;                // per row: first and last water cell

    std::vector<liq::Swimmer> swimmers, before;
    struct Sleeper { int32_t id; Vec3 push; };
    std::vector<Sleeper> sleepers, sleepersBefore;  // bodies asleep in the water, and the push that holds them, N
    std::vector<liq::Hull1> hulls;
    std::vector<liq::SkinFace> skin;
    std::vector<std::vector<liq::SkinFace>> skinParts;  // per chunk
    std::vector<liq::Touch> touches;
    std::vector<uint8_t> nearby;                  // cells where a particle must ask for walls: 1 ground, 2 bodies, 4 thin walls
    // Thin walls (liquid3d_walls.cpp). Empty, and without cost, while no body has any.
    std::vector<liq::Lid> lids;                   // set by LiquidZone before every step
    bool sweeps = false;                          // some body has them: particles are swept along all bodies
    std::vector<liq::Thin> thinOf;                // per hull of the swimmers, in their order
    std::vector<liq::Plate> plates;               // at most 64
    std::vector<uint64_t> cellPlates;             // which of them can stand between a particle in the cell and its nodes
    std::vector<uint8_t> shut[3];                 // of the lower faces: plate + 1
    struct Past { int32_t id; DVec3 x; Quat q; };
    std::vector<Past> past;                       // where the particles last knew the bodies with thin walls
    struct Beside { int32_t c; float all; };
    std::vector<Beside> beside;                   // cells next to plates, and the weight that full water would give their faces
    std::vector<std::vector<Beside>> besideParts;
    float fallNow = 0;                            // m/s that gravity gives in the sub-step
    struct Sweeper { float then[16], now[16], least[4], most[4]; };   // per swimmer, for the quick no of swept(): columns into its axes and its place, then and now; bounds of both
    std::vector<float> hullBounds;                            // of the hulls in the axes of their bodies, with a margin: 4 + 4 each
    std::vector<Sweeper> sweepers;
    bool mayMeet(simd::F4 from, simd::F4 to) const {                      // else swept() changes nothing
        using namespace simd;
        const F4 hi = max(from, to), lo = min(from, to);
        for (const Sweeper& s : sweepers) if (!(bits((hi <= loadu(s.least)) | (lo >= loadu(s.most))) & 7)) return true;
        return false;
    }
    void markReach();                                         // fills inReach
    void aim();                                               // before swept(), whenever the bodies have moved
    void findThin(World* world);
    void makePlates();
    bool parted(uint64_t which, Vec3 a, Vec3 b) const;        // a plate stands between
    bool shutFace(int axis, int i, int j, int k, uint64_t which, int& by) const;
    float ownRoom(int c, Vec3 from, Vec3 m, uint64_t which) const;
    void besideCells();
    void fillBeside();
    void airBeside();
    bool nearOnly(Vec3 x, uint64_t which, liq::NearPlates& out) const;
    float seen(Vec3 x, int axis, const liq::NearPlates& near, uint64_t which, int32_t* node, float* weight) const;
    // What seen() said while the particles gave: they take with the same weights from the same places. By the number of the
    // particle; who finds no room, or has been moved since, asks anew, so that the answers never depend on the threads.
    struct Seen { Vec3 x; float all[3]; int32_t node[3][8]; float weight[3][8]; };
    struct SeenCache {
        std::vector<Seen> of;
        std::vector<int32_t> at;                  // per particle: into `of`, -1: not there
        std::atomic<int32_t> n{0};                // asked for
        SeenCache() = default;
        SeenCache(const SeenCache&) {}
        SeenCache& operator=(const SeenCache&) = delete;
        void start(size_t count) {
            const size_t need = size_t(n.load());
            if (need > of.size()) of.resize(need + need / 4 + 64);
            if (at.size() < count) at.resize(count + count / 8);
            std::fill(at.begin(), at.end(), -1);
            n = 0;
        }
    } cache;
    void giveCut(const liq::Grain& g, int32_t index, uint64_t which, const liq::NearPlates& near);
    Vec3 takeCut(const liq::Grain& g, int32_t index, uint64_t which, const liq::NearPlates& near, Vec3& way) const;     // new velocity; way: the flow that carries it
    void capture();
    void captured();                              // after the pressure: its share of the push
    Vec3 swept(Vec3 from, Vec3 to, Vec3* v, bool& stuck) const;   // stuck: between bodies, there is no room
    Vec3 outOfGround(Vec3 x, Vec3* v) const;
    Vec3 outOfHulls(Vec3 x, Vec3* v) const;
    void dropCrushed();                           // what found no place goes to the account
    std::vector<uint8_t> crushed;                 // per particle, only while there are plates
    bool inHulls(Vec3 x, float margin) const;
    void carry(World* world);                     // the bodies are not where the last step expected them
    void remember();
    // After the world has moved: no particle stays in a body. In the middle of a step (stepForces() done, stepMotion() not) they
    // are only shown elsewhere: unsettle() puts them back, or their way would be counted twice.
    struct Aside { int32_t grain; liq::Grain was; };
    std::vector<Aside> aside;
    std::vector<std::vector<Aside>> asideParts;
    std::vector<uint8_t> inReach;
    std::vector<liq::Hull1> hullsKept; std::vector<liq::Swimmer> swimmersKept;
    void settle(World& world);
    void unsettle();
    std::vector<int32_t> touchOf;                 // per cell, scratch, -1

    std::function<double(double, double)> groundFn;
    std::vector<LiquidBox> boxes;
    // What pulls in the sub-step, m/s: on a lower face of axis a, a linear function of the place (LiquidFrame), else gravity.
    struct Fall { bool on = false; float base[3] = {}, by[3][3] = {}; } fallOf;
    void setFall(const LiquidParams& p, float dt);
    float fallAt(int a, int i, int j, int k) const {              // cells with the border
        const float at1[3] = {float(i) + (a == 0 ? 0.0f : 0.5f), float(j) + (a == 1 ? 0.0f : 0.5f), float(k) + (a == 2 ? 0.0f : 0.5f)};
        return fallOf.base[a] + fallOf.by[a][0] * at1[0] + fallOf.by[a][1] * at1[1] + fallOf.by[a][2] * at1[2];
    }
    void bakeBoxes();
    // Open sides (LiquidZone): in a rim of `width` cells the water is led to follow a height field. The outermost two
    // columns hold exactly what they should. One value per column i + sx k; lengths in cells, m/s.
    struct Rim {
        bool on = false;
        int width = 8;
        float hold = 0.02f;                       // how hard the rim leads next to the held columns, share per step
        std::vector<float> level, bed, u, w, rise;  // surface, ground, flow (mean over the depth), dh/dt
        std::vector<float> bendU, bendW;          // (wave number * depth)^2 along x and z: deep down the flow of a short wave is weaker
        std::vector<float> lead;                  // 0 inside .. 1 held
        std::vector<uint8_t> held;                // per cell: 1 in the outermost two columns
        std::vector<float> under;                 // three per column: what rimFlow divides by
    } rim;
    void openRim(int width);
    void rimFaces();
    void rimUnder();                              // after the rim has learnt: its denominators
    void rimPass();
    bool rimHolds(int c) const {                  // one of the two outermost columns
        return rim.held[size_t(c)] != 0;
    }
    int32_t rimWant(int c) const;
    std::vector<std::vector<uint8_t>> eighths;    // per thread
    std::vector<std::vector<int32_t>> waiting;    // per thread
    Vec3 rimFlow(size_t column, float y) const;
    void shift(int di, int dk);                   // the box moves by whole cells: what was in cell i + di is now in cell i
    int drawn[4] = {0, 0, 1 << 20, 1 << 20};      // columns whose surface is drawn: i0 k0 i1 k1
    // drawing (liquid3d_mesh.cpp)
    std::vector<float> field, fieldTmp;
    std::vector<uint8_t> meshRow;
    std::vector<int32_t> vertexOf, layerFirst;
    std::vector<int64_t> firstIndex;
    std::vector<Vec3> turned;
    std::vector<float> eased;
    std::vector<std::vector<float>> layerVerts;
    std::vector<std::vector<uint32_t>> layerIndex;
    void drawnField();
    void mesh(LiquidMesh& out);

    float lastDt = 0, lastSub = 0;
    // A step in two halves, so that LiquidZone can spread it over two calls: the pressure and the push on the bodies, then
    // the way of the particles. Nothing may change the particles in between.
    void stepForces(const LiquidParams& p, float dt, World* world);
    void stepMotion();
    float pending = 0;                            // s: a second half to come
    LiquidStats stats;
    std::vector<double> sums;                     // per chunk

    size_t cells() const { return size_t(sx) * size_t(sy) * size_t(sz); }
    int at(int i, int j, int k) const { return i + sx * (j + sy * k); }  // with border
    Vec3 toGrid(const DVec3& p) const {
        return {float((p.x - desc.origin.x) / double(h)) + float(liq::kPad), float((p.y - desc.origin.y) / double(h)) + float(liq::kPad),
                float((p.z - desc.origin.z) / double(h)) + float(liq::kPad)};
    }
    DVec3 toWorld(float x, float y, float z) const {
        return {desc.origin.x + (double(x) - liq::kPad) * double(h), desc.origin.y + (double(y) - liq::kPad) * double(h),
                desc.origin.z + (double(z) - liq::kPad) * double(h)};
    }

    void init(const LiquidDesc& d, bool bake = true);  // false: the caller bakes the ground
    void pack(std::vector<uint8_t>& out) const;
    bool unpack(const uint8_t* p, size_t size);
    int add(const DVec3& lo, const DVec3& hi, const std::function<bool(const DVec3&)>& inside, const std::function<Vec3(const DVec3&)>& velocity);
    void bakeGround();
    void convolveRoom(const int* box);
    // one sub-step
    void gather(World* world);         // once per step: which bodies are here
    void pose(World* world);                                  // their shapes at the present place
    void cutCells();                                          // open, room, full
    void touchCells();                                        // after classify
    Vec3 pushedOut(Vec3 x, Vec3* v = nullptr) const;          // of the ground and the bodies; v: loses what goes into them
    int clearBodies(World* world);    // takes away the particles that are inside of bodies; how many
    void sort();
    void toGridPass(bool falls);
    float fastest();
    void classify();
    void solve(const LiquidParams& p, float dt);
    void pushAbove();
    void toPairs();
    void findRows();
    template <class F> void eachRow(F&& fn, const char* what) {     // fn(first cell, k) for the rows with work in them
        jobs->chunks(sz, 2, [&](int, int b, int e, int) {
            for (int k = b; k < e; ++k)
                for (int j = 1; j < sy - 1; ++j)
                    if (rowOn[size_t(j + sy * k)]) fn(at(0, j, k), k);
        }, what);
    }
    liq::F4 stretch(liq::F4 in, int c) const;
    float alongWall(int axis, int i, int j, int k, float old) const;
    void findBand();
    void setBand(int b);
    int64_t deepUnits() const;
    template <class F> void eachPart(F&& fn) const;
    void refill(int c, int32_t begin, int32_t have, int32_t end);
    Vec3 eighth(int c, int o, float top) const;
    float topOf(int c) const;
    int freeEighths(int c) const;
    void dropInside(int32_t from);                // particles from this one on that are inside of bodies
    void sampleFlow(liq::Grain& g) const;
    void driftPass(float dt);
    float mixed(const float* f, float x, float y, float z) const;
    void toGrainsPass(float dt);
    void predict(float dt);                                   // the bodies without the push of the water
    void advance(World* world, float dt);                     // and with it, by one sub-step
    void release(World* world, float dt);
    void hold(World* world);                                  // the push of the last step once more
    // pressure
    void buildLevels();
    void smooth(liq::Level& l, const std::vector<float>& b, int sweeps, bool fromZero);
    void vcycle(size_t n);
    void applyA(const std::vector<float>& x, std::vector<float>& out);
    void pushBodies(const std::vector<float>& q, std::vector<float>* out);  // out: outflow it causes; none: keep dv, dw
    float impulseUnit = 0;                                    // N s per m/s of q on one cell
    double dotRows(const std::vector<float>& a, const std::vector<float>& b);
    float maxRows(const std::vector<float>& a);
};

}  // namespace d3::phys::dim3
