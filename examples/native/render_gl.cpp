// The renderer of the web demo in OpenGL ES 3.0, with the same shaders.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstring>
#include <unordered_map>
#include <utility>

#include "gl.h"
#if D3_DEMO_MODELS
#include "mesh_gl.h"
#endif
#include "../phone/fire_cards.h"
#include "../phone/fire_haze.h"
#include "live_gl.h"
#include "render.h"
#include "films.gen.h"
#include "shaders.gen.h"

namespace app {
namespace {

constexpr float kPondX = 34, kPondZ = -38, kPondSize = 32, kPondLevel = -0.3f, kSunHalf = 30, kLife = 2.4f, kNear = 0.15f, kFar = 900;
constexpr int kLand = 257, kBed = 129, kTile = 512, kMaxDots = 1500, kMaxDrops = 4200;
const V3 kSun = unit({0.48f, 0.72f, -0.5f});

// EXT_disjoint_timer_query
constexpr GLenum kTimeElapsed = 0x88BF, kQueryResult = 0x8866, kQueryReady = 0x8867, kDisjoint = 0x8FBB;
using GetQuery64 = void (*)(GLuint, GLenum, unsigned long long*);

struct Program {
    GLuint id = 0;
    std::unordered_map<std::string, GLint> at;
    GLint operator[](const char* n) const { auto i = at.find(n); return i == at.end() ? -1 : i->second; }
};
struct Mesh { GLuint vao = 0, vb = 0; int n = 0; float radius = 0; };
struct HullPiece : Mesh { uint32_t birth = 0; uint64_t seen = 0; };

using Verts = std::vector<float>;
void corner(Verts& v, V3 p, V3 n, float extra) { v.insert(v.end(), {p.x, p.y, p.z, n.x, n.y, n.z, extra}); }

float& axis(V3& v, int a) { return a == 0 ? v.x : a == 1 ? v.y : v.z; }
// A box of half size 1; `round` rounds its edges, `cut` draws the top in (a cabin).
Verts cube(float round = 0, bool cut = false) {
    Verts v;
    const int N = round > 0 ? 5 : 1;
    const float fine[] = {-1, -1 + round * 0.4f, -1 + round, 1 - round, 1 - round * 0.4f, 1}, plain[] = {-1, 1};
    const float* steps = round > 0 ? fine : plain;
    for (int a = 0; a < 3; ++a) for (float s : {-1.0f, 1.0f}) for (int i = 0; i < N; ++i) for (int j = 0; j < N; ++j) {
        const int ij[6][2] = {{i, j}, {i + 1, j}, {i + 1, j + 1}, {i, j}, {i + 1, j + 1}, {i, j + 1}};
        for (const auto& c : ij) {
            V3 p, n;
            axis(p, a) = s; axis(p, (a + 1) % 3) = steps[c[0]] * s; axis(p, (a + 2) % 3) = steps[c[1]];
            axis(n, a) = s;
            if (round > 0) {
                const float m = 1 - round;
                const V3 in{std::clamp(p.x, -m, m), std::clamp(p.y, -m, m), std::clamp(p.z, -m, m)};
                n = unit(p - in); p = in + n * round;
            }
            if (cut) { const float t = (p.y + 1) / 2; p.x *= 1 - 0.18f * t; p.z *= 1 - 0.34f * t; }
            corner(v, p, n, 0);
        }
    }
    return v;
}
constexpr float kPi = 3.14159265f;
Verts ball(bool capsule) {
    Verts v;
    const int A = 18, B = 12;
    auto at = [&](int i, int j) { const float a = float(i) / A * 2 * kPi, b = float(j) / B * kPi; return V3{std::sin(b) * std::sin(a), std::cos(b), std::sin(b) * std::cos(a)}; };
    for (int j = 0; j < B; ++j) for (int i = 0; i < A; ++i) {
        const int c[6][2] = {{i, j}, {i, j + 1}, {i + 1, j + 1}, {i, j}, {i + 1, j + 1}, {i + 1, j}};
        for (const auto& q : c) { const V3 p = at(q[0], q[1]); corner(v, p, p, capsule ? (j < B / 2 ? 1.0f : -1.0f) : 0.0f); }
    }
    if (capsule) for (int i = 0; i < A; ++i) {
        const int c[6][2] = {{i, 1}, {i, -1}, {i + 1, -1}, {i, 1}, {i + 1, -1}, {i + 1, 1}};
        for (const auto& q : c) { const float a = float(q[0]) / A * 2 * kPi; const V3 p{std::sin(a), 0, std::cos(a)}; corner(v, p, p, float(q[1])); }
    }
    return v;
}
Verts wheel() {
    Verts v;
    const int N = 22;
    auto c = [&](int i, float x) { const float a = float(i) / N * 2 * kPi; return V3{x, std::sin(a), std::cos(a)}; };
    for (int i = 0; i < N; ++i) {
        const float q[6][2] = {{0, -1}, {0, 1}, {1, 1}, {0, -1}, {1, 1}, {1, -1}};
        for (const auto& k : q) { const V3 p = c(i + int(k[0]), k[1]); corner(v, p, {0, p.y, p.z}, 0); }
        for (float s : {-1.0f, 1.0f}) { corner(v, c(s > 0 ? i + 1 : i, s), {s, 0, 0}, 0); corner(v, c(s > 0 ? i : i + 1, s), {s, 0, 0}, 0); corner(v, {s, 0, 0}, {s, 0, 0}, 0); }
    }
    return v;
}

// Six planes of a view: is a ball inside?
struct Frustum {
    float p[6][4];
    explicit Frustum(const M4& m) {
        for (int i = 0; i < 6; ++i) {
            const int r = i / 2; const float s = i & 1 ? -1.0f : 1.0f; float l = 0;
            for (int k = 0; k < 4; ++k) { p[i][k] = m.m[k * 4 + 3] + s * m.m[k * 4 + r]; if (k < 3) l += p[i][k] * p[i][k]; }
            l = 1 / std::sqrt(std::max(l, 1e-12f)); for (float& x : p[i]) x *= l;
        }
    }
    bool sees(const float* c, float r) const {
        for (const auto& q : p) if (q[0] * c[0] + q[1] * c[1] + q[2] * c[2] + q[3] < -r) return false;
        return true;
    }
};

// ---- fire: the two tables that the shaders of the hot field read, made at start

// A body at t kelvin in linear sRGB, with luminance 0.8 at 1500 K and as Planck's law says at other temperatures.
// CIE 1931 as the multi-lobe fit of C. Wyman, P.-P. Sloan, P. Shirley, "Simple Analytic Approximations to the CIE XYZ
// Color Matching Functions", JCGT 2(2), 2013, https://jcgt.org/published/0002/02/01/
void planck(double t, double out[3]) {
    auto lobe = [](double l, double m, double a, double b) { const double x = (l - m) * (l < m ? a : b); return std::exp(-0.5 * x * x); };
    double X = 0, Y = 0, Z = 0;
    for (int l = 380; l <= 780; l += 5) {
        const double m = l * 1e-9, B = 3.7418e-16 / (std::pow(m, 5) * (std::exp(1.4388e-2 / (m * t)) - 1));
        X += B * (1.056 * lobe(l, 599.8, 0.0264, 0.0323) + 0.362 * lobe(l, 442.0, 0.0624, 0.0374) - 0.065 * lobe(l, 501.1, 0.0490, 0.0382));
        Y += B * (0.821 * lobe(l, 568.8, 0.0213, 0.0247) + 0.286 * lobe(l, 530.9, 0.0613, 0.0322));
        Z += B * (1.217 * lobe(l, 437.0, 0.0845, 0.0278) + 0.681 * lobe(l, 459.0, 0.0385, 0.0725));
    }
    out[0] = std::max(0.0, 3.2406 * X - 1.5372 * Y - 0.4986 * Z);
    out[1] = std::max(0.0, -0.9689 * X + 1.8758 * Y + 0.0415 * Z);
    out[2] = std::max(0.0, 0.0557 * X - 0.2040 * Y + 1.0570 * Z);
}
constexpr int kBodies = 256;
constexpr float kCold = 700, kHotest = 2600;   // K
std::vector<float> blackTable() {
    std::vector<float> t(size_t(kBodies) * 4, 1);
    auto lum = [](const double* c) { return 0.2126 * c[0] + 0.7152 * c[1] + 0.0722 * c[2]; };
    double ref[3]; planck(1500, ref);
    for (int i = 0; i < kBodies; ++i) {
        double c[3]; planck(double(kCold) + double(kHotest - kCold) * i / (kBodies - 1), c);
        const double k = 0.8 / lum(ref);
        for (int j = 0; j < 3; ++j) t[size_t(i) * 4 + size_t(j)] = float(std::min(c[j] * k, 6e4));
    }
    return t;
}

constexpr int kNoise = 32;
float latticeValue(int x, int y, int z, int seed) {
    uint32_t h = uint32_t(x) * 374761393u + uint32_t(y) * 668265263u + uint32_t(z) * 2147483647u + uint32_t(seed) * 1274126177u;
    h = (h ^ (h >> 13)) * 1103515245u; h ^= h >> 16;
    return float(h & 0xffff) / 65535.0f;
}
// Tiling noise in the unit cube: value noise of `cells` cells to a side ...
float valueNoise(float x, float y, float z, int cells, int seed) {
    const float p[3] = {x * float(cells), y * float(cells), z * float(cells)};
    int i[3]; float f[3];
    for (int k = 0; k < 3; ++k) { i[k] = int(std::floor(p[k])); f[k] = p[k] - float(i[k]); f[k] = f[k] * f[k] * (3 - 2 * f[k]); }
    float sum = 0;
    for (int c = 0; c < 8; ++c) {
        const int d[3] = {c & 1, (c >> 1) & 1, c >> 2};
        float w = 1;
        for (int k = 0; k < 3; ++k) w *= d[k] ? f[k] : 1 - f[k];
        sum += w * latticeValue((i[0] + d[0]) % cells, (i[1] + d[1]) % cells, (i[2] + d[2]) % cells, seed);
    }
    return sum;
}
// ... and billows: how near the nearest of one point a cell is (S. Worley, "A cellular texture basis function", 1996).
float billowNoise(float x, float y, float z, int cells, int seed) {
    const float p[3] = {x * float(cells), y * float(cells), z * float(cells)};
    const int i[3] = {int(std::floor(p[0])), int(std::floor(p[1])), int(std::floor(p[2]))};
    float best = 9;
    for (int n = 0; n < 27; ++n) {
        const int d[3] = {i[0] + n % 3 - 1, i[1] + n / 3 % 3 - 1, i[2] + n / 9 - 1};
        const int w[3] = {(d[0] + cells) % cells, (d[1] + cells) % cells, (d[2] + cells) % cells};
        float sum = 0;
        for (int k = 0; k < 3; ++k) { const float e = float(d[k]) + latticeValue(w[0], w[1], w[2], seed + k + 1) - p[k]; sum += e * e; }
        best = std::min(best, sum);
    }
    return std::max(0.0f, 1 - std::sqrt(best));
}
std::vector<uint8_t> noiseTable() {
    std::vector<uint8_t> t(size_t(kNoise) * kNoise * kNoise * 4);
    size_t at = 0;
    for (int k = 0; k < kNoise; ++k) for (int j = 0; j < kNoise; ++j) for (int i = 0; i < kNoise; ++i) {
        const float x = float(i) / kNoise, y = float(j) / kNoise, z = float(k) / kNoise;
        const float v[4] = {0.62f * valueNoise(x, y, z, 4, 1) + 0.26f * valueNoise(x, y, z, 8, 2) + 0.12f * valueNoise(x, y, z, 16, 3),
                            0.72f * billowNoise(x, y, z, 4, 11) + 0.28f * billowNoise(x, y, z, 8, 17) + 0.12f,
                            0.62f * valueNoise(x, y, z, 4, 4) + 0.26f * valueNoise(x, y, z, 8, 5) + 0.12f * valueNoise(x, y, z, 16, 6),
                            0.6f * valueNoise(x, y, z, 8, 7) + 0.4f * valueNoise(x, y, z, 16, 8)};
        for (float c : v) t[at++] = uint8_t(std::clamp(c, 0.0f, 1.0f) * 255 + 0.5f);
    }
    return t;
}

// The levels of the look of fire.
struct FireLevel { int divide, card, octaves, glows, sparks; bool shock, shimmer; int march; };   // divide: of the clouds, card: of the flames; march: steps through a cloud
constexpr FireLevel kFire[4] = {{4, 2, 1, 1, 100, false, false, 14}, {4, 2, 2, 2, 400, true, true, 24}, {2, 1, 2, 4, 1500, true, true, 40}, {1, 1, 3, 4, 5000, true, true, 72}};

class GlRenderer final : public Renderer {
public:
    int triangles() const override {
#if D3_DEMO_MODELS
        return library_ ? meshes_.triangles() : 0;
#else
        return 0;
#endif
    }
    float fireSeen() const override { return fireShare_; }
    float loaded() const override {
#if D3_DEMO_MODELS
        return library_ ? meshes_.loaded() : 1.0f;
#else
        return 1;
#endif
    }
    void useModels(const models::Library* l, bool atOnce) override { library_ = l; atOnce_ = atOnce; }
    bool make(Sim& sim, int shadowSize) override;
    void drop(bool contextGone) override;
    void draw(const Scene& s, const Hud& hud, int windowW, int windowH) override;
    GpuTimes times() const override { return gpu_; }
    bool countsTime() const override { return getQuery_ != nullptr; }
    std::string card() const override { return card_; }
    float waited() const override { return waited_; }

private:
    enum { Thing, Land, Glass, Shadow, DotP, Sky, Last, Pond, Bed, Fill, Wave, Tile, Basin, HudP, SplatP, StreakP, MoteP, SprayP, NearP, LiquidP, TubP, MeshP, MeshS, MeshH, CloudP, FlameP, SparkP, HotUpP, HazeP, UnderP, DiveP, ClothP, ClothS, LiveP, FlowP, kPrograms = FlowP + d3fire::kLivePasses };
    struct Batch { int kind, first, count; };                      // of instances in ib_
    struct Loose { const HullPiece* piece; float v[12]; };

    bool program(int which, const char* vs, const char* fs);
    GLuint texture(int w, int h, GLenum internal, GLenum fmt, GLenum type, GLenum filter, bool levels = false);
    GLuint aim(std::initializer_list<GLuint> t);
    Mesh mesh(const Verts& v, GLenum usage);
    void grid(int w, bool pond, GLuint& vao, GLuint& ib, int& n);
    void target(int w, int h);
    void pond(const Frame& f);
    void pondFree();
    void pondPass(const Frame& f);
    static constexpr int kHollows = 20;   // as in hollows.glsl
    void pondUse(const Program& p, const Scene& s);
    bool sealCab(const Scene& s, float* out, int n);
    bool sealed_ = false; float seal_[20] = {};   // the box around the car the eye is in
    bool dives(const Scene& s, float over) const;
    void under(const Scene& s, const M4& pv, const M4& sun, V3 f, V3 side, V3 up, const float* ves, int vesN);
    void dive(const Scene& s, const M4& pv, const M4& sun, V3 f, V3 side, V3 up, const float* ves, int vesN);
    int vessels(const Scene& s, float* out, int* wet, int& wetN);
    static constexpr int kBasins = 8;     // as in basin.glsl
    int basins(const Scene& s, float* out);   // with their columns in basin_
    GLuint basin_ = 0, wet_ = 0; float wetIs_ = -1;
    void bind(const Program& p, std::initializer_list<std::pair<const char*, GLuint>> list);
    void sort(const Scene& s);
    void cloth(const Scene& s);
    void things(const std::vector<Batch>& batches, const std::vector<Loose>& loose, const Program& p, const Frustum& see);
    void drawCloth(const Program& p, int look);
    struct SheetGl { int first, nx, ny; float w, h, kind, color; } sheet_[16] = {}; int sheetN_ = 0, clothRows_ = 0; GLuint clothTex_ = 0; Mesh patch_[2];
    void common(const Program& p, const M4& pv, const M4& sun, const Scene& s);
    void copy(bool depth);
    void hud(const Hud& h, int w, int ht);
    void section(int which);
    void spray(const Scene& s, const M4& pv, const M4& sun, V3 f, V3 side, V3 up, float t, float aspect);
    void airFree();
    void hotMake();
    void hotFree();
    void lights(const Scene& s);
    void liveDraw(int w, int h, float time);
    void liveBoxes();
    void air(const Program& p, const Scene& s);
    void lightsUse(const Program& p);
    void fire(const Scene& s, const M4& pv, const M4& sun, V3 f, V3 side, V3 up, float t, float aspect);
    struct { int w = 0, h = 0; GLuint t = 0, fb = 0; } hot_;   // the coarse field of fire and smoke
    struct { GLuint t = 0, fb = 0; } solid_;   // depths of what is solid, kept before glass writes over them
    bool solidNow_ = false;                    // ... in this picture
    float fireShare_ = 0;                      // of the picture that fire and smoke covered last
    GLuint bbTex_ = 0, noiseTex_ = 0, sparkVao_ = 0, sparkVb_ = 0;
    std::vector<float> bb_;
    GLuint cloudTex_[d3fire::kBoxes * 2] = {}; int cloudN_[d3fire::kBoxes][3] = {};   // matter and light of each cloud
    struct HotItem { float far; int cloud; };
    struct { int w = 0, h = 0; GLuint t = 0, fb = 0; } cardField_, haze_, thin_;   LiveGl live_; bool liveCan_ = false;   // the field of the films; where hot air bends light
    d3film::Film filmHead_[d3fire::kFilms];
    const d3film::Film* filmOf_[d3fire::kFilms] = {};
    GLuint filmTex_[d3fire::kFilms * 3] = {};
    int filmNext_ = 0; bool small_ = false;
    void filmMake(int kind, const d3film::Film& f, const uint8_t* data);
    std::vector<HotItem> hotOrder_;
    std::vector<std::pair<float, int>> veils_;
    float glowAt_[16] = {}, glowCol_[16] = {};
    int glows_ = 0, blocks_ = 0; float blockAt_[24] = {};

    const models::Library* library_ = nullptr;
    bool atOnce_ = false;
#if D3_DEMO_MODELS
    MeshPass meshes_;
#endif
    void meshes(int pass, int program);
    Sim* sim_ = nullptr;
    Program P[kPrograms];
    Mesh geo_[7];
    std::unordered_map<int, HullPiece> hulls_;
    std::vector<Batch> bag_, clear_;
    std::vector<Loose> bagHulls_, clearHulls_;
    std::vector<float> inst_, clothV_;
    std::vector<int> lastOf_;          // Item::place() -> its place in the frame before
    std::vector<std::pair<const Item*, const Item*>> order_[2][7];
    uint64_t tick_ = 0;
    GLuint ib_ = 0, landVao_ = 0, landVb_ = 0, landIb_ = 0, empty_ = 0, shadowFb_ = 0, shadowTex_ = 0, dotVao_ = 0, dotVb_ = 0, hudVao_ = 0, hudVb_ = 0, atlas_ = 0;
    int landN_ = 0, shadowSize_ = 1024, atlasVersion_ = -1;
    struct { int w = 0, h = 0; GLuint color = 0, copy = 0, depth = 0, below = 0, fb = 0, fb2 = 0; } tgt_;   // below: depths of what lies behind the water
    struct { int w = 0, h = 0; GLuint t = 0, back = 0, fb = 0, fb2 = 0; } air_;   // thickness of the water in the air, coarse
    GLuint dropVao_ = 0, dropVb_ = 0, skinVao_ = 0, skinVb_ = 0, skinIb_ = 0, tubVao_ = 0, tubVb_ = 0, tubIb_ = 0; int tubN_ = 0, basinOf_[8] = {}; uint64_t tubStep_ = ~uint64_t(0);
    GLuint carWet_ = 0; const void* carWetIs_ = nullptr; double carWetAt_ = 0;   // of the frame that is in it
    void carWet(const Program& p, const Scene& s);   // water on the car, shaders/wet.glsl
    int skinN_ = 0; uint64_t skinStep_ = ~uint64_t(0);
    void skin(const Frame& f);
    std::vector<float> dropV_;
    struct {
        int W = 0, era = -1, n = 0, bedN = 0, turn = 0;
        GLuint field = 0, look = 0, ground = 0, fill = 0, wave = 0, go[2] = {}, fbFill[2] = {}, fbWave = 0, vao = 0, ib = 0, bedVao = 0, bedIb = 0, tile = 0, ripple = 0;
        double seen = -1, clock = 0; uint64_t step = 0; float weight = 0; std::vector<float> bed;
    } pond_;
    bool fractions_ = false;
    std::string card_;
    // time on the card: a ring of queries, read when they are ready
    static constexpr int kSections = 8, kRing = 5;
    void (*genQueries_)(GLsizei, GLuint*) = nullptr;
    void (*beginQuery_)(GLenum, GLuint) = nullptr;
    void (*endQuery_)(GLenum) = nullptr;
    void (*getQueryU_)(GLuint, GLenum, GLuint*) = nullptr;
    GetQuery64 getQuery_ = nullptr;
    bool disjoint_ = false;               // the card may say that a measurement is worth nothing
    GLuint query_[kRing][kSections] = {};
    bool asked_[kRing] = {};
    int ring_ = 0, open_ = -1;
    bool counting_ = false;
    GLsync fence_[2] = {};
    float waited_ = 0;
    GpuTimes gpu_;
};

bool GlRenderer::program(int which, const char* vs, const char* fs) {
    Program& p = P[which];
    p.at.clear();
    p.id = glCreateProgram();
    for (int k = 0; k < 2; ++k) {
        const char* name = k ? fs : vs;
        std::string text;
        for (const ShaderText& t : kShaders) if (std::strcmp(t.name, name) == 0) text = t.text;
        // The same texture is used by vertex and pixel shaders: its precision has to be the same in both, and lowp, the
        // default, is not enough for heights.
        const std::string mark = "precision highp float;";
        const size_t at = text.find(mark);
        if (at != std::string::npos) text.insert(at + mark.size(), " precision highp sampler2D;");
        if (k && which == Pond) {   // the surface of a liquid takes its place inside of uHole
            const std::string start = "void main(){\n  vec2 q";
            const size_t m = text.find(start);
            if (m == std::string::npos) { error_ = "pond.frag: no place for the hole"; return false; }
            text.replace(m, start.size(), "uniform vec4 uHole;\nvoid main(){\n  if (all(greaterThan(vP.xz, uHole.xy)) && all(lessThan(vP.xz, uHole.zw))) discard;\n  vec2 q");
        }
        // The net of light on the bed comes from the curvature of the height field. At the edge of the box of liquid the field has
        // a kink (a wave is steeper inside than where the field carries it on), which would be drawn as a straight bright line.
        if (k && which == Bed) {
            const std::string net = "net = (a.x + a.y) / (2.0 * e * uGrid.z) * depth * 0.25;", start = "void main(){";
            const size_t n = text.find(net);
            if (n == std::string::npos) { error_ = "bed.frag: no net of light"; return false; }
            text.insert(n + net.size(), " if (uHole.z > uHole.x) { vec2 p_ = uGrid.xy + s * uGrid.z, in_ = min(p_ - uHole.xy, uHole.zw - p_); float w_ = e * uGrid.z; net *= smoothstep(0.7 * w_, 1.7 * w_, abs(min(in_.x, in_.y))); }");
            text.insert(text.find(start), "uniform vec4 uHole;\n");
        }
        const GLuint s = glCreateShader(k ? GL_FRAGMENT_SHADER : GL_VERTEX_SHADER);
        const char* c = text.c_str();
        glShaderSource(s, 1, &c, nullptr);
        glCompileShader(s);
        GLint ok = 0;
        glGetShaderiv(s, GL_COMPILE_STATUS, &ok);
        if (!ok) { char log[2000] = ""; glGetShaderInfoLog(s, sizeof log, nullptr, log); error_ = std::string(name) + ": " + log; glDeleteShader(s); return false; }
        glAttachShader(p.id, s);
        glDeleteShader(s);
    }
    glLinkProgram(p.id);
    GLint ok = 0;
    glGetProgramiv(p.id, GL_LINK_STATUS, &ok);
    if (!ok) { char log[2000] = ""; glGetProgramInfoLog(p.id, sizeof log, nullptr, log); error_ = std::string(vs) + " + " + fs + ": " + log; return false; }
    GLint n = 0;
    glGetProgramiv(p.id, GL_ACTIVE_UNIFORMS, &n);
    for (GLint i = 0; i < n; ++i) {
        char name[100]; GLint size; GLenum type;
        glGetActiveUniform(p.id, GLuint(i), sizeof name, nullptr, &size, &type, name);
        p.at[name] = glGetUniformLocation(p.id, name);
    }
    return true;
}

GLuint GlRenderer::texture(int w, int h, GLenum internal, GLenum fmt, GLenum type, GLenum filter, bool levels) {
    GLuint t;
    glGenTextures(1, &t);
    glBindTexture(GL_TEXTURE_2D, t);
    glTexImage2D(GL_TEXTURE_2D, 0, GLint(internal), w, h, 0, fmt, type, nullptr);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, levels ? GL_LINEAR_MIPMAP_NEAREST : GLint(filter));
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GLint(filter));
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_S, GL_CLAMP_TO_EDGE);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_T, GL_CLAMP_TO_EDGE);
    if (levels) glGenerateMipmap(GL_TEXTURE_2D);
    return t;
}
GLuint GlRenderer::aim(std::initializer_list<GLuint> t) {
    GLuint fb;
    glGenFramebuffers(1, &fb);
    glBindFramebuffer(GL_FRAMEBUFFER, fb);
    GLenum to[4]; int n = 0;
    for (GLuint x : t) { to[n] = GLenum(GL_COLOR_ATTACHMENT0 + n); glFramebufferTexture2D(GL_FRAMEBUFFER, to[n], GL_TEXTURE_2D, x, 0); ++n; }
    glDrawBuffers(n, to);
    return fb;
}

Mesh GlRenderer::mesh(const Verts& v, GLenum usage) {
    Mesh m;
    m.n = int(v.size() / 7);
    glGenVertexArrays(1, &m.vao); glGenBuffers(1, &m.vb);
    glBindVertexArray(m.vao);
    glBindBuffer(GL_ARRAY_BUFFER, m.vb);
    glBufferData(GL_ARRAY_BUFFER, GLsizeiptr(v.size() * 4), v.data(), usage);
    glEnableVertexAttribArray(0); glVertexAttribPointer(0, 3, GL_FLOAT, GL_FALSE, 28, nullptr);
    glEnableVertexAttribArray(1); glVertexAttribPointer(1, 3, GL_FLOAT, GL_FALSE, 28, reinterpret_cast<void*>(12));
    glEnableVertexAttribArray(2); glVertexAttribPointer(2, 1, GL_FLOAT, GL_FALSE, 28, reinterpret_cast<void*>(24));
    glBindVertexArray(0);
    for (size_t i = 0; i + 6 < v.size(); i += 7) m.radius = std::max(m.radius, len({v[i], v[i + 1], v[i + 2]}));
    return m;
}

// w * w corners that the vertex shader finds by their number.
void GlRenderer::grid(int w, bool, GLuint& vao, GLuint& ib, int& n) {
    std::vector<uint32_t> t;
    t.reserve(size_t(w - 1) * size_t(w - 1) * 6);
    for (int z = 0; z + 1 < w; ++z) for (int x = 0; x + 1 < w; ++x) {
        const uint32_t a = uint32_t(z * w + x), b = a + uint32_t(w);
        t.insert(t.end(), {a, b, a + 1, a + 1, b, b + 1});
    }
    n = int(t.size());
    glGenVertexArrays(1, &vao); glGenBuffers(1, &ib);
    glBindVertexArray(vao);
    glBindBuffer(GL_ELEMENT_ARRAY_BUFFER, ib);
    glBufferData(GL_ELEMENT_ARRAY_BUFFER, GLsizeiptr(t.size() * 4), t.data(), GL_STATIC_DRAW);
    glBindVertexArray(0);
}

bool GlRenderer::make(Sim& sim, int shadowSize) {
    sim_ = &sim; shadowSize_ = shadowSize; error_.clear();
    card_ = reinterpret_cast<const char*>(glGetString(GL_RENDERER));
    std::string ext;
    GLint n = 0;
    glGetIntegerv(GL_NUM_EXTENSIONS, &n);
    for (GLint i = 0; i < n; ++i) { ext += ' '; ext += reinterpret_cast<const char*>(glGetStringi(GL_EXTENSIONS, GLuint(i))); }
    ext += ' ';
    auto has = [&](const char* e) { return ext.find(std::string(" ") + e + " ") != std::string::npos; };
    if (!program(Thing, "thing.vert", "thing.frag") || !program(Land, "land.vert", "land.frag") || !program(Glass, "thing.vert", "glass.frag") || !program(ClothP, "cloth.vert", "cloth.frag") || !program(ClothS, "cloth.vert", "none.frag")
        || !program(Shadow, "thing.vert", "none.frag") || !program(DotP, "dot.vert", "dot.frag") || !program(Sky, "full.vert", "sky.frag")
        || !program(Last, "full.vert", "last.frag") || !program(Pond, "pond.vert", "pond.frag") || !program(Basin, "basin.vert", "basin.frag") || !program(UnderP, "under.vert", "under.frag") || !program(DiveP, "full.vert", "dive.frag") || !program(Bed, "bed.vert", "bed.frag")
        || !program(Fill, "full.vert", "fill.frag") || !program(Wave, "full.vert", "wave.frag") || !program(Tile, "full.vert", "tile.frag")
        || !program(SplatP, "spray.vert", "splat.frag") || !program(StreakP, "spray.vert", "streak.frag") || !program(MoteP, "mote.vert", "mote.frag") || !program(SprayP, "full.vert", "spray.frag") || !program(NearP, "full.vert", "near.frag")
        || !program(LiquidP, "liquid.vert", "liquid.frag") || !program(TubP, "tub.vert", "tub.frag")
        || !program(CloudP, "cloud.vert", "cloud.frag") || !program(FlameP, "film.vert", "film.frag") || !program(SparkP, "spark.vert", "spark.frag") || !program(HotUpP, "full.vert", "hotup.frag") || !program(HazeP, "haze.vert", "haze.frag") || !program(HudP, "hud.vert", "hud.frag")) return false;
#if D3_DEMO_MODELS
    if (library_ && (!program(MeshP, "mesh.vert", "mesh.frag") || !program(MeshS, "mesh.vert", "none.frag") || !program(MeshH, "mesh.vert", "holes.frag"))) return false;
#endif

    fractions_ = has("GL_EXT_color_buffer_float") || has("GL_EXT_color_buffer_half_float");
    if (fractions_) {   // believe it only when it works: two at once, as the water needs
        const GLuint a = texture(4, 4, GL_RGBA16F, GL_RGBA, GL_HALF_FLOAT, GL_LINEAR), b = texture(4, 4, GL_RGBA16F, GL_RGBA, GL_HALF_FLOAT, GL_LINEAR), fb = aim({a, b});
        fractions_ = glCheckFramebufferStatus(GL_FRAMEBUFFER) == GL_FRAMEBUFFER_COMPLETE;
        const GLuint t[] = {a, b}; glDeleteFramebuffers(1, &fb); glDeleteTextures(2, t);
    }
    if (fractions_) {   // live fire; a card that cannot do it keeps the films
        bool all = program(LiveP, "cloud.vert", "live.frag");
        for (int i = 0; i < d3fire::kLivePasses && all; ++i) all = program(FlowP + i, "full.vert", (std::string(d3fire::liveProgram(i)) + ".frag").c_str());
        liveCan_ = all; if (!all) { std::fprintf(stderr, "live fire: %s\n", error_.c_str()); error_.clear(); }
    }
    sim.wantFields(!fractions_);

    if (has("GL_EXT_disjoint_timer_query") || has("GL_EXT_disjoint_timer_query_webgl2")) {
        genQueries_ = reinterpret_cast<decltype(genQueries_)>(glProc("glGenQueriesEXT"));
        beginQuery_ = reinterpret_cast<decltype(beginQuery_)>(glProc("glBeginQueryEXT"));
        endQuery_ = reinterpret_cast<decltype(endQuery_)>(glProc("glEndQueryEXT"));
        getQueryU_ = reinterpret_cast<decltype(getQueryU_)>(glProc("glGetQueryObjectuivEXT"));
        getQuery_ = reinterpret_cast<GetQuery64>(glProc("glGetQueryObjectui64vEXT"));
        disjoint_ = true;
    } else if (glGetString(GL_VERSION) && !std::strstr(reinterpret_cast<const char*>(glGetString(GL_VERSION)), "OpenGL ES")) {   // OpenGL 3.3 has the same as a part of itself
        genQueries_ = reinterpret_cast<decltype(genQueries_)>(glProc("glGenQueries"));
        beginQuery_ = reinterpret_cast<decltype(beginQuery_)>(glProc("glBeginQuery"));
        endQuery_ = reinterpret_cast<decltype(endQuery_)>(glProc("glEndQuery"));
        getQueryU_ = reinterpret_cast<decltype(getQueryU_)>(glProc("glGetQueryObjectuiv"));
        getQuery_ = reinterpret_cast<GetQuery64>(glProc("glGetQueryObjectui64v"));
    }
    if (getQuery_) {
        if (!genQueries_ || !beginQuery_ || !endQuery_ || !getQueryU_) getQuery_ = nullptr;
        if (getQuery_) genQueries_(kRing * kSections, &query_[0][0]);
    }

    const Verts shapes[] = {cube(), ball(false), ball(true), {}, wheel(), cube(0.32f), cube(0.4f, true)};
    glGenBuffers(1, &ib_);
    for (int k = 0; k < 7; ++k) if (k != 3) {
        geo_[k] = mesh(shapes[k], GL_STATIC_DRAW);
        glBindVertexArray(geo_[k].vao);
        for (GLuint a = 3; a < 7; ++a) { glEnableVertexAttribArray(a); glVertexAttribDivisor(a, 1); }
    }
    glGenVertexArrays(1, &empty_);

    shadowTex_ = texture(shadowSize, shadowSize, GL_DEPTH_COMPONENT24, GL_DEPTH_COMPONENT, GL_UNSIGNED_INT, GL_LINEAR);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_COMPARE_MODE, GL_COMPARE_REF_TO_TEXTURE);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_COMPARE_FUNC, GL_LEQUAL);
    glGenFramebuffers(1, &shadowFb_);
    glBindFramebuffer(GL_FRAMEBUFFER, shadowFb_);
    glFramebufferTexture2D(GL_FRAMEBUFFER, GL_DEPTH_ATTACHMENT, GL_TEXTURE_2D, shadowTex_, 0);
    const GLenum none = GL_NONE; glDrawBuffers(1, &none); glReadBuffer(GL_NONE);

    glGenVertexArrays(1, &dotVao_); glGenBuffers(1, &dotVb_);
    glBindVertexArray(dotVao_); glBindBuffer(GL_ARRAY_BUFFER, dotVb_);
    glEnableVertexAttribArray(0); glVertexAttribPointer(0, 4, GL_FLOAT, GL_FALSE, 32, nullptr);
    glEnableVertexAttribArray(1); glVertexAttribPointer(1, 4, GL_FLOAT, GL_FALSE, 32, reinterpret_cast<void*>(16));

    glGenVertexArrays(1, &skinVao_); glGenBuffers(1, &skinVb_); glGenBuffers(1, &skinIb_);
    glGenVertexArrays(1, &tubVao_); glGenBuffers(1, &tubVb_); glGenBuffers(1, &tubIb_);
    for (int k = 0; k < 2; ++k) {
        glBindVertexArray(k ? tubVao_ : skinVao_); glBindBuffer(GL_ARRAY_BUFFER, k ? tubVb_ : skinVb_); glBindBuffer(GL_ELEMENT_ARRAY_BUFFER, k ? tubIb_ : skinIb_);
        for (GLuint a = 0; a < 4; ++a) { glEnableVertexAttribArray(a); glVertexAttribPointer(a, a < 3 ? 3 : 1, GL_FLOAT, GL_FALSE, 40, reinterpret_cast<void*>(size_t(a) * 12)); }
    }
    glBindVertexArray(0);
    glGenVertexArrays(1, &dropVao_); glGenBuffers(1, &dropVb_);
    glBindVertexArray(dropVao_); glBindBuffer(GL_ARRAY_BUFFER, dropVb_);
    for (GLuint a = 0; a < 6; ++a) { glEnableVertexAttribArray(a); glVertexAttribPointer(a, 4, GL_FLOAT, GL_FALSE, 96, reinterpret_cast<void*>(size_t(a) * 16)); glVertexAttribDivisor(a, 1); }

    glGenVertexArrays(1, &hudVao_); glGenBuffers(1, &hudVb_);
    glBindVertexArray(hudVao_); glBindBuffer(GL_ARRAY_BUFFER, hudVb_);
    for (GLuint a = 0; a < 3; ++a) { glEnableVertexAttribArray(a); glVertexAttribPointer(a, 4, GL_FLOAT, GL_FALSE, 48, reinterpret_cast<void*>(size_t(a) * 16)); }
    atlas_ = texture(kAtlas, kAtlas, GL_R8, GL_RED, GL_UNSIGNED_BYTE, GL_LINEAR);
    carWet_ = texture(96, 296, GL_RGBA8, GL_RGBA, GL_UNSIGNED_BYTE, GL_LINEAR);

    hotMake();

    // the land; the pond draws its own bed
    const std::vector<float> land = sim.land();
    std::vector<uint32_t> t;
    for (int z = 0; z + 1 < kLand; ++z) for (int x = 0; x + 1 < kLand; ++x) {
        if (x > 136 && x < 152 && z > 100 && z < 116) continue;
        const uint32_t a = uint32_t(z * kLand + x), b = a + kLand;
        t.insert(t.end(), {a, b, a + 1, a + 1, b, b + 1});
    }
    landN_ = int(t.size());
    glGenVertexArrays(1, &landVao_); glGenBuffers(1, &landVb_); glGenBuffers(1, &landIb_);
    glBindVertexArray(landVao_);
    glBindBuffer(GL_ARRAY_BUFFER, landVb_); glBufferData(GL_ARRAY_BUFFER, GLsizeiptr(land.size() * 4), land.data(), GL_STATIC_DRAW);
    glBindBuffer(GL_ELEMENT_ARRAY_BUFFER, landIb_); glBufferData(GL_ELEMENT_ARRAY_BUFFER, GLsizeiptr(t.size() * 4), t.data(), GL_STATIC_DRAW);
    glEnableVertexAttribArray(0); glVertexAttribPointer(0, 3, GL_FLOAT, GL_FALSE, 32, nullptr);
    glEnableVertexAttribArray(1); glVertexAttribPointer(1, 3, GL_FLOAT, GL_FALSE, 32, reinterpret_cast<void*>(12));
    glEnableVertexAttribArray(2); glVertexAttribPointer(2, 2, GL_FLOAT, GL_FALSE, 32, reinterpret_cast<void*>(24));
    glBindVertexArray(0);

    // two patterns for the water, painted once
    glDisable(GL_DEPTH_TEST); glDisable(GL_CULL_FACE);
    glBindVertexArray(empty_);
    for (int k = 0; k < 2; ++k) {
        const GLuint x = texture(kTile, kTile, GL_RGBA8, GL_RGBA, GL_UNSIGNED_BYTE, GL_LINEAR), fb = aim({x});
        glViewport(0, 0, kTile, kTile);
        glUseProgram(P[Tile].id); glUniform1f(P[Tile]["uKind"], float(k)); glDrawArrays(GL_TRIANGLES, 0, 3);
        glBindTexture(GL_TEXTURE_2D, x);
        glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_S, GL_REPEAT); glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_T, GL_REPEAT);
        glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_LINEAR_MIPMAP_LINEAR);
        glGenerateMipmap(GL_TEXTURE_2D);
        if (has("GL_EXT_texture_filter_anisotropic")) glTexParameterf(GL_TEXTURE_2D, 0x84FE, 4);
        glDeleteFramebuffers(1, &fb);
        (k ? pond_.ripple : pond_.tile) = x;
    }
    grid(kBed, false, pond_.bedVao, pond_.bedIb, pond_.bedN);
    sim.forgetHulls();
#if D3_DEMO_MODELS
    if (library_) meshes_.make(*library_, has("GL_EXT_texture_filter_anisotropic"), atOnce_);
#endif
    const GLenum e = glGetError();
    if (e != GL_NO_ERROR) { char b[40]; std::snprintf(b, sizeof b, "OpenGL error 0x%04x", e); error_ = b; return false; }
    return true;
}

void GlRenderer::meshes(int pass, int which) {
#if D3_DEMO_MODELS
    const Program& p = P[which];
    meshes_.draw(MeshPass::Pass(pass), [&p](const char* n) { return p[n]; });
#else
    (void)pass; (void)which;
#endif
}

void GlRenderer::drop(bool gone) {
#if D3_DEMO_MODELS
    meshes_.drop(gone);
#endif
    if (!gone) {
        for (GLsync f : fence_) if (f) glDeleteSync(f);
        pondFree(); target(0, 0); hotFree();
        for (Program& p : P) glDeleteProgram(p.id);
        for (Mesh& m : geo_) { glDeleteVertexArrays(1, &m.vao); glDeleteBuffers(1, &m.vb); }
        for (auto& h : hulls_) { glDeleteVertexArrays(1, &h.second.vao); glDeleteBuffers(1, &h.second.vb); }
        const GLuint va[] = {patch_[0].vao, patch_[1].vao, empty_, landVao_, dotVao_, hudVao_, pond_.bedVao, dropVao_, skinVao_, tubVao_}, b[] = {patch_[0].vb, patch_[1].vb, ib_, landVb_, landIb_, dotVb_, hudVb_, pond_.bedIb, dropVb_, skinVb_, skinIb_, tubVb_, tubIb_}, t[] = {shadowTex_, atlas_, pond_.tile, pond_.ripple, basin_, wet_, carWet_, clothTex_};
        glDeleteVertexArrays(10, va); glDeleteBuffers(13, b); glDeleteTextures(8, t); glDeleteFramebuffers(1, &shadowFb_);
    }
    patch_[0] = patch_[1] = {}; clothTex_ = 0; clothRows_ = sheetN_ = 0;
    hulls_.clear(); tgt_ = {}; air_ = {}; hot_ = {}; cardField_ = {}; haze_ = {}; thin_ = {}; live_.forget(); solid_ = {}; skinStep_ = ~uint64_t(0); skinN_ = 0; pond_ = {}; basin_ = wet_ = carWet_ = 0; carWetIs_ = nullptr; wetIs_ = -1; atlasVersion_ = -1; getQuery_ = nullptr; fence_[0] = fence_[1] = nullptr; gpu_ = {}; open_ = -1; ring_ = 0;
    for (bool& a : asked_) a = false;
}

void GlRenderer::target(int w, int h) {
    if (tgt_.w == w && tgt_.h == h) return;
    if (tgt_.w) { const GLuint t[] = {tgt_.color, tgt_.copy, tgt_.depth, tgt_.below}, f[] = {tgt_.fb, tgt_.fb2}; glDeleteTextures(4, t); glDeleteFramebuffers(2, f); }
    airFree();
    if (hot_.w) { glDeleteTextures(1, &hot_.t); glDeleteFramebuffers(1, &hot_.fb); hot_ = {}; }
    if (cardField_.w) { glDeleteTextures(1, &cardField_.t); glDeleteFramebuffers(1, &cardField_.fb); cardField_ = {}; }
    if (haze_.w) { glDeleteTextures(1, &haze_.t); glDeleteFramebuffers(1, &haze_.fb); haze_ = {}; }
    if (solid_.t) { glDeleteTextures(1, &solid_.t); glDeleteFramebuffers(1, &solid_.fb); solid_ = {}; }
    tgt_ = {};
    if (!w) return;
    tgt_.w = w; tgt_.h = h;
    tgt_.color = texture(w, h, GL_RGBA8, GL_RGBA, GL_UNSIGNED_BYTE, GL_LINEAR);
    tgt_.copy = texture(w, h, GL_RGBA8, GL_RGBA, GL_UNSIGNED_BYTE, GL_LINEAR);
    tgt_.depth = texture(w, h, GL_DEPTH_COMPONENT24, GL_DEPTH_COMPONENT, GL_UNSIGNED_INT, GL_NEAREST);
    tgt_.fb = aim({tgt_.color}); glFramebufferTexture2D(GL_FRAMEBUFFER, GL_DEPTH_ATTACHMENT, GL_TEXTURE_2D, tgt_.depth, 0);
    tgt_.below = texture(w, h, GL_DEPTH_COMPONENT24, GL_DEPTH_COMPONENT, GL_UNSIGNED_INT, GL_NEAREST);
    tgt_.fb2 = aim({tgt_.copy}); glFramebufferTexture2D(GL_FRAMEBUFFER, GL_DEPTH_ATTACHMENT, GL_TEXTURE_2D, tgt_.below, 0);
    if (glCheckFramebufferStatus(GL_FRAMEBUFFER) != GL_FRAMEBUFFER_COMPLETE) error_ = "no target with depths";
}

// ---------------------------------------------------------------- the pond

void GlRenderer::pondFree() {
    const GLuint t[] = {pond_.field, pond_.look, pond_.ground, pond_.fill, pond_.wave, pond_.go[0], pond_.go[1]}, f[] = {pond_.fbFill[0], pond_.fbFill[1], pond_.fbWave};
    glDeleteTextures(7, t); glDeleteFramebuffers(3, f); glDeleteVertexArrays(1, &pond_.vao); glDeleteBuffers(1, &pond_.ib);
}
void GlRenderer::pond(const Frame& f) {
    if (pond_.era == f.pondEra) return;
    int n = 0, era = 0;
    sim_->bed(pond_.bed, n, era);
    if (n != f.waterN) return;          // it changed again since this frame: the next one fits
    if (pond_.W) pondFree();
    const int W = pond_.W = n;
    pond_.era = f.pondEra;
    grid(W, true, pond_.vao, pond_.ib, pond_.n);
    pond_.field = texture(W, W, GL_RGBA32F, GL_RGBA, GL_FLOAT, GL_NEAREST);
    pond_.look = texture(W, W, GL_RGBA8, GL_RGBA, GL_UNSIGNED_BYTE, GL_LINEAR);
    pond_.ground = texture(W, W, GL_R32F, GL_RED, GL_FLOAT, GL_NEAREST);
    glTexSubImage2D(GL_TEXTURE_2D, 0, 0, 0, W, W, GL_RED, GL_FLOAT, pond_.bed.data());
    for (GLuint* t : {&pond_.fill, &pond_.wave, &pond_.go[0], &pond_.go[1]}) *t = texture(W, W, GL_RGBA16F, GL_RGBA, GL_HALF_FLOAT, GL_LINEAR);
    pond_.fbFill[0] = pond_.fbFill[1] = pond_.fbWave = 0;
    if (fractions_) {
        glClearColor(0, 0, 0, 0);
        for (int k = 0; k < 2; ++k) { pond_.fbFill[k] = aim({pond_.fill, pond_.go[k]}); glClear(GL_COLOR_BUFFER_BIT); }
        pond_.fbWave = aim({pond_.wave});
    }
    pond_.seen = -1; pond_.step = 0; pond_.clock = 0; pond_.turn = 0;
}
void GlRenderer::pondPass(const Frame& f) {
    if (!f.water || f.waterN != pond_.W || f.step == pond_.step) return;
    const int W = pond_.W;
    pond_.step = f.step;
    const float dt = pond_.seen < 0 ? 0 : std::clamp(float(f.time - pond_.seen), 0.0f, 0.1f);
    pond_.seen = f.time;
    glActiveTexture(GL_TEXTURE0);
    glBindTexture(GL_TEXTURE_2D, pond_.look); glTexSubImage2D(GL_TEXTURE_2D, 0, 0, 0, W, W, GL_RGBA, GL_UNSIGNED_BYTE, f.look.data());
    if (!f.fields.empty()) {
        const size_t n = size_t(W) * size_t(W) * 4;
        const GLuint t[] = {pond_.fill, pond_.go[pond_.turn], pond_.wave};
        for (size_t k = 0; k < 3; ++k) { glBindTexture(GL_TEXTURE_2D, t[k]); glTexSubImage2D(GL_TEXTURE_2D, 0, 0, 0, W, W, GL_RGBA, GL_FLOAT, f.fields.data() + k * n); }
        pond_.weight = f.weight;
        return;
    }
    if (f.flow.empty() || !fractions_) return;
    glBindTexture(GL_TEXTURE_2D, pond_.field); glTexSubImage2D(GL_TEXTURE_2D, 0, 0, 0, W, W, GL_RGBA, GL_FLOAT, f.flow.data());
    auto part = [](double x) { return x - std::floor(x); };
    const double was = part(pond_.clock / kLife); pond_.clock += double(dt); const double now = part(pond_.clock / kLife);
    const GLuint old = pond_.go[pond_.turn];
    pond_.turn ^= 1; pond_.weight = float(1 - std::fabs(2 * now - 1));
    glDisable(GL_DEPTH_TEST); glDisable(GL_CULL_FACE); glBindVertexArray(empty_); glViewport(0, 0, W, W);
    glBindFramebuffer(GL_FRAMEBUFFER, pond_.fbFill[pond_.turn]);
    glUseProgram(P[Fill].id); bind(P[Fill], {{"uField", pond_.field}, {"uBed", pond_.ground}, {"uGo", old}, {"uLook", pond_.look}});
    glUniform4f(P[Fill]["uStep"], dt, 1 / kPondSize, 0, kPondLevel);
    glUniform2f(P[Fill]["uKeep"], now < was ? 0.0f : 1.0f, part(now + 0.5) < part(was + 0.5) ? 0.0f : 1.0f);
    glDrawArrays(GL_TRIANGLES, 0, 3);
    glBindFramebuffer(GL_FRAMEBUFFER, pond_.fbWave);
    glUseProgram(P[Wave].id); bind(P[Wave], {{"uFill", pond_.fill}, {"uField", pond_.field}});
    glUniform1f(P[Wave]["uCell"], kPondSize / float(W)); glDrawArrays(GL_TRIANGLES, 0, 3);
}
void GlRenderer::bind(const Program& p, std::initializer_list<std::pair<const char*, GLuint>> list) {
    int i = 1;
    for (const auto& t : list) { const GLint u = p[t.first]; if (u >= 0) { glActiveTexture(GLenum(GL_TEXTURE0 + i)); glBindTexture(GL_TEXTURE_2D, t.second); glUniform1i(u, i); } ++i; }
    glActiveTexture(GL_TEXTURE0);
}
void GlRenderer::pondUse(const Program& p, const Scene& s) {
    bind(p, {{"uBehind", tgt_.copy}, {"uDepth", tgt_.below}, {"uFill", pond_.fill}, {"uWave", pond_.wave}, {"uGo", pond_.go[pond_.turn]}, {"uTile", pond_.tile}, {"uRipple", pond_.ripple}, {"uLook", pond_.look}});
    glUniform4f(p["uGrid"], kPondX - kPondSize / 2, kPondZ - kPondSize / 2, kPondSize, kPondLevel);
    glUniform4f(p["uPhase"], 0, 0, pond_.weight, 0);
    glUniform1f(p["uTime"], float(std::fmod(s.now->time - double((1 - s.mix) / 60), 1000.0)));
    glUniform1i(p["uQ"], s.waterLook);
}

// The nearest twenty, between the two steps, as hollows.glsl wants them. wet: those with water to draw.
int GlRenderer::vessels(const Scene& s, float* out, int* wet, int& wetN) {
    const std::vector<float>& now = s.now->vessels;
    const std::vector<float>* old = s.before && s.before->era == s.now->era && s.before->vessels.size() == now.size() ? &s.before->vessels : nullptr;
    std::fill(out, out + kHollows * 20, 0.0f);
    std::vector<int> order;
    for (int i = 0; i < int(now.size() / 20); ++i) {   // an empty one higher than the pond ever stands cuts nothing
        const float* v = &now[size_t(i) * 20];
        if (v[16] > 0 || v[1] - len({v[7], v[8], v[9]}) * std::max({1.0f, v[10], v[11]}) < 1.5f) order.push_back(i);
    }
    const auto away = [&](int i) { return std::hypot(now[size_t(i) * 20] - s.eye.x, now[size_t(i) * 20 + 2] - s.eye.z); };
    std::sort(order.begin(), order.end(), [&](int a, int b) { return away(a) < away(b); });
    const int n = std::min(int(order.size()), kHollows);
    for (int k = 0; k < n; ++k) {
        float v[18];
        const float *b = &now[size_t(order[size_t(k)]) * 20], *a = old ? &(*old)[size_t(order[size_t(k)]) * 20] : b;
        const float far = std::fabs(a[0] - b[0]) + std::fabs(a[1] - b[1]) + std::fabs(a[2] - b[2]), sign = a[3] * b[3] + a[4] * b[4] + a[5] * b[5] + a[6] * b[6] < 0 ? -1.0f : 1.0f;
        for (int q = 0; q < 18; ++q) v[q] = far > 3 ? b[q] : lerp(a[q] * (q > 2 && q < 7 ? sign : 1.0f), b[q], s.mix);
        const float turn = 1 / std::sqrt(v[3] * v[3] + v[4] * v[4] + v[5] * v[5] + v[6] * v[6]), up = 1 / std::sqrt(v[12] * v[12] + v[13] * v[13] + v[14] * v[14]);
        const float o[20] = {v[0], v[1], v[2], v[10], v[3] * turn, v[4] * turn, v[5] * turn, v[6] * turn, v[7], v[8], v[9], v[11], v[12] * up, v[13] * up, v[14] * up, v[15], v[16], v[17], 0, 0};
        std::copy(o, o + 20, out + 20 * k);
        if (v[16] > 0.002f * 4 * v[7] * v[9]) wet[wetN++] = k;
    }
    return n < kHollows && sealCab(s, out, n) ? n + 1 : n;
}
// From inside a car no water is seen in its own wheel arches: one more dry box around all its rooms, when the eye is in one.
bool GlRenderer::sealCab(const Scene& s, float* out, int n) {
    sealed_ = false;
    const auto local = [&](const float* v, V3 p) { return turn({-v[4], -v[5], -v[6], v[7]}, p - V3{v[0], v[1], v[2]}); };
    for (int k = 0; k < n; ++k) {
        const float* v = out + 20 * k;
        const V3 e = local(v, s.eye);
        if (v[17] > -0.5f || std::fabs(e.x) > v[8] * std::max(1.0f, v[3]) || std::fabs(e.y) > v[9] || std::fabs(e.z) > v[10] * std::max(1.0f, v[11])) continue;
        V3 lo{}, hi{};
        for (int j = 0; j < n; ++j) {
            const float* b = out + 20 * j;
            if (std::fabs(b[4] * v[4] + b[5] * v[5] + b[6] * v[6] + b[7] * v[7]) < 0.99999f) continue;
            const V3 c = local(v, {b[0], b[1], b[2]});
            if (len(c) > 6) continue;
            lo = {std::min(lo.x, c.x - b[8]), std::min(lo.y, c.y - b[9]), std::min(lo.z, c.z - b[10])}; hi = {std::max(hi.x, c.x + b[8]), std::max(hi.y, c.y + b[9]), std::max(hi.z, c.z + b[10])};
        }
        const V3 mid = V3{v[0], v[1], v[2]} + turn({v[4], v[5], v[6], v[7]}, (lo + hi) * 0.5f);
        const float o[20] = {mid.x, mid.y, mid.z, 1, v[4], v[5], v[6], v[7], (hi.x - lo.x) * 0.5f + 0.08f, (hi.y - lo.y) * 0.5f, (hi.z - lo.z) * 0.5f + 0.05f, 1, 0, 1, 0, -10, 0, 0, 0, 0};
        std::copy(o, o + 20, out + 20 * n);
        std::copy(o, o + 20, seal_);
        return sealed_ = true;
    }
    return false;
}

// Is the eye, or the near edge of the picture before it, below the level of the pond?
bool GlRenderer::dives(const Scene& s, float over) const {   // over: m that count as below
    const Frame& f = *s.now;
    const int n = f.waterN;
    const bool made = !f.fields.empty();
    const std::vector<float>& v = made ? f.fields : f.flow;
    if (!pond_.W || n != pond_.W || v.size() < size_t(n) * size_t(n) * 4) return false;
    const float x = (s.eye.x - kPondX) / kPondSize + 0.5f, z = (s.eye.z - kPondZ) / kPondSize + 0.5f;
    if (!(x > 0 && x < 1 && z > 0 && z < 1)) return false;
    const float* c = &v[(size_t(z * float(n)) * size_t(n) + size_t(x * float(n))) * 4];
    return s.eye.y < c[0] + (made ? kPondLevel : 0) + over && (made ? c[0] - c[1] : c[1]) > 0.02f;
}
// The surface from below, see under.frag.glsl.
void GlRenderer::under(const Scene& s, const M4& pv, const M4& sun, V3 f, V3 side, V3 up, const float* ves, int vesN) {
    const Program& p = P[UnderP];
    common(p, pv, sun, s); pondUse(p, s);
    glUniform2f(p["uLens"], (kFar + kNear) / (kNear - kFar), 2 * kFar * kNear / (kNear - kFar)); glUniform3f(p["uRise"], f.y, side.y, up.y);
    glUniform4fv(p["uVes[0]"], kHollows * 5, ves); glUniform2i(p["uIn"], vesN, -1);
    glCullFace(GL_FRONT); glBindVertexArray(pond_.vao); glDrawElements(GL_TRIANGLES, pond_.n, GL_UNSIGNED_INT, nullptr); glCullFace(GL_BACK);
}
// The water before the eye, see dive.frag.glsl. side and up: to the edges of the picture at a distance of 1.
void GlRenderer::dive(const Scene& s, const M4& pv, const M4& sun, V3 f, V3 side, V3 up, const float* ves, int vesN) {
    const Program& p = P[DiveP];
    copy(true); common(p, pv, sun, s); pondUse(p, s);
    glUniform2f(p["uLens"], (kFar + kNear) / (kNear - kFar), 2 * kFar * kNear / (kNear - kFar));
    glUniform3f(p["uF"], f.x, f.y, f.z); glUniform3f(p["uS"], side.x, side.y, side.z); glUniform3f(p["uU"], up.x, up.y, up.z);
    glUniform4fv(p["uVes[0]"], kHollows * 5, ves); glUniform2i(p["uIn"], vesN, -1);
    glDisable(GL_DEPTH_TEST); glDepthMask(GL_FALSE); glBindVertexArray(empty_); glDrawArrays(GL_TRIANGLES, 0, 3); glDepthMask(GL_TRUE); glEnable(GL_DEPTH_TEST);
}

// The nearest open vessels with wet floors: 20 floats each as in basin.glsl, and their columns between the two steps.
int GlRenderer::basins(const Scene& s, float* out) {
    const std::vector<float>& now = s.now->vessels;
    std::vector<int> order;
    for (int i = 0; i < int(now.size() / 20); ++i) if (now[size_t(i) * 20 + 18] >= 0) order.push_back(i);
    if (order.empty()) return 0;
    const Frame* old = s.before && s.before->era == s.now->era && s.before->vessels.size() == now.size() ? s.before : nullptr;
    const auto away = [&](int i) { return std::hypot(now[size_t(i) * 20] - s.eye.x, now[size_t(i) * 20 + 2] - s.eye.z); };
    std::sort(order.begin(), order.end(), [&](int a, int b) { return away(a) < away(b); });
    int n = 0;
    std::vector<float> field;
    for (int i : order) {
        const float *b = &now[size_t(i) * 20], *a = old ? &old->vessels[size_t(i) * 20] : b;
        if (n == kBasins || away(i) > 120) break;
        const float jump = std::fabs(a[0] - b[0]) + std::fabs(a[1] - b[1]) + std::fabs(a[2] - b[2]), sign = a[3] * b[3] + a[4] * b[4] + a[5] * b[5] + a[6] * b[6] < 0 ? -1.0f : 1.0f, mix = jump > 3 ? 1 : s.mix;
        float v[7], turn = 0;
        for (int q = 0; q < 7; ++q) v[q] = lerp(a[q] * (q > 2 ? sign : 1.0f), b[q], mix);
        for (int q = 3; q < 7; ++q) turn += v[q] * v[q];
        turn = 1 / std::sqrt(turn);
        const int code = int(b[18]), slot = code & 7;
        const float o[20] = {v[0], v[1], v[2], b[10], v[3] * turn, v[4] * turn, v[5] * turn, v[6] * turn, b[7], b[8], b[9], b[11], 0, 0, 0, 0, float(code >> 3), b[17], float(n), b[19]};
        std::copy(o, o + 20, out + 20 * n); basinOf_[n] = i;
        const float* c = &s.now->cells[size_t(slot) * 1024];
        const float* c0 = old && a[18] >= 0 ? &old->cells[size_t(int(a[18]) & 7) * 1024] : c;
        field.resize(20 * 20 * 4);
        for (int j = 0; j < 20; ++j) for (int k = 0; k < 20; ++k) {
            const size_t at = size_t(std::clamp(j - 2, 0, 15) * 16 + std::clamp(k - 2, 0, 15)) * 4;
            for (size_t q = 0; q < 4; ++q) field[size_t(j * 20 + k) * 4 + q] = lerp(c0[at + q], c[at + q], mix);
        }
        if (!basin_) basin_ = texture(20, 20 * kBasins, GL_RGBA16F, GL_RGBA, GL_HALF_FLOAT, GL_LINEAR);
        glBindTexture(GL_TEXTURE_2D, basin_); glTexSubImage2D(GL_TEXTURE_2D, 0, 0, 20 * n, 20, 20, GL_RGBA, GL_FLOAT, field.data());
        ++n;
    }
    return n;
}

// ---------------------------------------------------------------- things

// Between the two steps: place and turn; what has jumped or is new stands where it is.
void between(const Item& a, const Item& b, float t, float* o) {
    std::memcpy(o, b.v, sizeof b.v);
    const float dx = b.v[0] - a.v[0], dy = b.v[1] - a.v[1], dz = b.v[2] - a.v[2];
    if (dx * dx + dy * dy + dz * dz > 9 || a.v[7] != b.v[7] || a.v[8] != b.v[8] || a.v[9] != b.v[9]) return;
    for (int k = 0; k < 3; ++k) o[k] = lerp(a.v[k], b.v[k], t);
    const Q4 q = nlerp({a.v[3], a.v[4], a.v[5], a.v[6]}, {b.v[3], b.v[4], b.v[5], b.v[6]}, t);
    o[3] = q.x; o[4] = q.y; o[5] = q.z; o[6] = q.w;
}

void GlRenderer::sort(const Scene& s) {
    ++tick_;
    for (auto& a : order_) for (auto& l : a) l.clear();
    const Frame* old = s.before && s.before->era == s.now->era && s.mix < 1 ? s.before : nullptr;
    if (old) {
        int most = 0;
        for (const Item& i : old->items) if (i.kind < 4) most = std::max(most, i.place());
        lastOf_.assign(size_t(most) + 1, -1);
        for (size_t k = 0; k < old->items.size(); ++k) if (old->items[k].kind < 4) lastOf_[size_t(old->items[k].place())] = int(k);
    }
    for (size_t k = 0; k < s.now->items.size(); ++k) {
        const Item& i = s.now->items[k];
        if (i.model >= 0 && s.modelItems) continue;
        if (i.kind > 3 && s.dressed && size_t(i.shape) < s.dressed->size() && (*s.dressed)[size_t(i.shape)]) continue;
        const Item* was = nullptr;
        if (old && i.kind < 4) {
            const int at = size_t(i.place()) < lastOf_.size() ? lastOf_[size_t(i.place())] : -1;
            if (at >= 0 && old->items[size_t(at)].shape == i.shape && old->items[size_t(at)].kind == i.kind && old->items[size_t(at)].birth == i.birth) was = &old->items[size_t(at)];
        } else if (old) {   // the parts of the car come last and in the same order
            const size_t back = s.now->items.size() - k;
            if (back <= old->items.size() && old->items[old->items.size() - back].kind == i.kind) was = &old->items[old->items.size() - back];
        }
        order_[i.v[10] == 5 ? 1 : 0][i.kind].push_back({&i, was});
    }
    inst_.clear(); bagHulls_.clear(); clearHulls_.clear();
    for (int c = 0; c < 2; ++c) {
        std::vector<Batch>& out = c ? clear_ : bag_;
        out.clear();
        for (int kind = 0; kind < 7; ++kind) {
            if (kind != 3 && !order_[c][kind].empty()) out.push_back({kind, int(inst_.size() / 12), int(order_[c][kind].size())});
            for (const auto& i : order_[c][kind]) {
                float v[12];
                if (i.second) between(*i.second, *i.first, s.mix, v); else std::memcpy(v, i.first->v, sizeof v);
                if (kind != 3) { inst_.insert(inst_.end(), v, v + 12); continue; }
                auto h = hulls_.find(i.first->shape);
                if (h == hulls_.end()) continue;
                h->second.seen = tick_;
                Loose l; l.piece = &h->second; std::memcpy(l.v, v, sizeof v);
                (c ? clearHulls_ : bagHulls_).push_back(l);
            }
        }
    }
    for (auto h = hulls_.begin(); h != hulls_.end();) {
        if (h->second.seen == tick_) { ++h; continue; }
        glDeleteVertexArrays(1, &h->second.vao); glDeleteBuffers(1, &h->second.vb); h = hulls_.erase(h);
    }
    glBindBuffer(GL_ARRAY_BUFFER, ib_);
    glBufferData(GL_ARRAY_BUFFER, GLsizeiptr(inst_.size() * 4), inst_.data(), GL_STREAM_DRAW);
}

// The sheets of cloth: their points go into a picture that cloth.vert reads, see cloths.h for the order.
void GlRenderer::cloth(const Scene& s) {
    const std::vector<float>& b = s.now->cloth;
    sheetN_ = 0;
    if (b.empty()) return;
    constexpr int kWide = 256;
    clothV_.resize((b.size() + kWide * 4 - 1) / (kWide * 4) * (kWide * 4));
    std::copy(b.begin(), b.end(), clothV_.begin());
    const std::vector<float>* a = s.before && s.before->era == s.now->era && s.before->cloth.size() == b.size() && s.mix < 1 ? &s.before->cloth : nullptr;
    for (size_t i = 0; i + 16 <= b.size() && sheetN_ < 16; ++sheetN_) {
        const float* h = &b[i];
        const size_t first = i + 16, n = size_t(h[6]);
        sheet_[sheetN_] = {int(first / 4), int(h[0]), int(h[1]), h[2], h[3], h[4], h[5]};
        if (a && (*a)[i] == h[0]) for (size_t k = first; k < first + n; k += 4) for (size_t j = 0; j < 3; ++j) clothV_[k + j] = lerp((*a)[k + j], b[k + j], s.mix);
        i = first + n;
    }
    const int rows = int(clothV_.size() / (kWide * 4));
    glActiveTexture(GL_TEXTURE1);
    if (rows > clothRows_) { if (clothTex_) glDeleteTextures(1, &clothTex_); clothTex_ = texture(kWide, rows, GL_RGBA32F, GL_RGBA, GL_FLOAT, GL_NEAREST); clothRows_ = rows; }
    glBindTexture(GL_TEXTURE_2D, clothTex_);
    glTexSubImage2D(GL_TEXTURE_2D, 0, 0, 0, kWide, rows, GL_RGBA, GL_FLOAT, clothV_.data());
}

void one(const float* v) {   // the instance of a single thing
    glVertexAttrib3fv(3, v); glVertexAttrib4fv(4, v + 3); glVertexAttrib3fv(5, v + 7); glVertexAttrib2fv(6, v + 10);
}
// look 0: half as many corners and none of the fine work
void GlRenderer::drawCloth(const Program& p, int look) {
    if (!sheetN_) return;
    const int fine = look > 0 ? 1 : 0;
    Mesh& m = patch_[fine];
    if (!m.vao) {
        const int k = fine ? 3 : 1;   // squares along a quarter of the cell
        Verts v;
        for (int q = 0; q < 4; ++q) for (int y = 0; y < k; ++y) for (int x = 0; x < k; ++x) for (int c : {0, 1, 2, 2, 1, 3}) {
            const float sx = q & 1 ? 1.0f : -1.0f, sy = q & 2 ? 1.0f : -1.0f;
            v.insert(v.end(), {float((q & 1) * k + x + (c & 1)) / float(2 * k), float((q >> 1) * k + y + (c >> 1)) / float(2 * k), sx, sy});
        }
        glGenVertexArrays(1, &m.vao); glGenBuffers(1, &m.vb); glBindVertexArray(m.vao); glBindBuffer(GL_ARRAY_BUFFER, m.vb);
        glBufferData(GL_ARRAY_BUFFER, GLsizeiptr(v.size() * 4), v.data(), GL_STATIC_DRAW);
        glEnableVertexAttribArray(0); glVertexAttribPointer(0, 4, GL_FLOAT, GL_FALSE, 16, nullptr);
        m.n = int(v.size() / 4);
    }
    glDisable(GL_CULL_FACE);
    bind(p, {{"uCloth", clothTex_}});
    glUniform1f(p["uFine"], look > 0 ? 1.0f : 0.0f);
    glBindVertexArray(m.vao);
    for (int i = 0; i < sheetN_; ++i) {
        const SheetGl& q = sheet_[i];
        glUniform4f(p["uSheet"], float(q.first), float(q.nx), float(q.ny), 0); glUniform2f(p["uSize"], q.w, q.h); glUniform2f(p["uKind"], q.kind, q.color);
        glDrawArraysInstanced(GL_TRIANGLES, 0, m.n, (q.nx - 1) * (q.ny - 1));
    }
    glEnable(GL_CULL_FACE);
}
void GlRenderer::things(const std::vector<Batch>& batches, const std::vector<Loose>& loose, const Program& p, const Frustum& see) {
    const GLint ball = p["uBall"];
    glBindBuffer(GL_ARRAY_BUFFER, ib_);
    for (const Batch& b : batches) {
        glUniform1f(p["uCap"], b.kind == 2 ? 1.0f : 0.0f);
        if (ball >= 0) glUniform1f(ball, b.kind == 1 ? 1.0f : b.kind == 0 ? 0.0f : -1.0f);
        glBindVertexArray(geo_[b.kind].vao);
        size_t at = size_t(b.first) * 48;
        const int size[] = {3, 4, 3, 2};
        for (GLuint k = 0; k < 4; ++k) { glVertexAttribPointer(3 + k, size[k], GL_FLOAT, GL_FALSE, 48, reinterpret_cast<void*>(at)); at += size_t(size[k]) * 4; }
        glDrawArraysInstanced(GL_TRIANGLES, 0, geo_[b.kind].n, b.count);
    }
    if (loose.empty()) return;
    glUniform1f(p["uCap"], 0); if (ball >= 0) glUniform1f(ball, -1);
    for (const Loose& l : loose) {
        if (!see.sees(l.v, l.piece->radius)) continue;
        glBindVertexArray(l.piece->vao); one(l.v); glDrawArrays(GL_TRIANGLES, 0, l.piece->n);
    }
}

// ---------------------------------------------------------------- a picture

void GlRenderer::common(const Program& p, const M4& pv, const M4& sun, const Scene& s) {
    glUseProgram(p.id);
    glUniformMatrix4fv(p["uMat"], 1, GL_FALSE, pv.m); glUniformMatrix4fv(p["uSunMat"], 1, GL_FALSE, sun.m);
    glUniform3f(p["uEye"], s.eye.x, s.eye.y, s.eye.z); glUniform1i(p["uShadow"], 0); lightsUse(p);
    glActiveTexture(GL_TEXTURE0); glBindTexture(GL_TEXTURE_2D, shadowTex_);   // whatever was uploaded in between
    glUniform1f(p["uTime"], float(std::fmod(s.now->time - double((1 - s.mix) / 60), 1000.0)));
    air(p, s);
}
// The hour and the haze of the scene.
void GlRenderer::air(const Program& p, const Scene& s) {
    glUniform1f(p["uNight"], s.fx ? s.fx->weather[6] : 0); glUniform1f(p["uHaze"], s.fx && s.fx->weather[7] > 0 ? 3.912f / s.fx->weather[7] : 0);
}
// Uploads nothing while the car is dry. The place of the box follows the drawn body between the steps.
void GlRenderer::carWet(const Program& p, const Scene& s) {
    const Frame& f = *s.now;
    if (p["uCarWet"] < 0) return;
    glActiveTexture(GLenum(GL_TEXTURE0 + 7)); glBindTexture(GL_TEXTURE_2D, carWet_);
    glUniform1i(p["uCarWet"], 7);
    if (p["uBehind"] >= 0) { glActiveTexture(GLenum(GL_TEXTURE0 + 6)); glBindTexture(GL_TEXTURE_2D, tgt_.copy); glUniform1i(p["uBehind"], 6); glActiveTexture(GLenum(GL_TEXTURE0 + 7)); }
    if (f.carWet.empty()) { glUniform4f(p["uWetPos"], 0, 0, 0, 0); glActiveTexture(GL_TEXTURE0); return; }
    if (carWetIs_ != &f || carWetAt_ != f.time) { carWetIs_ = &f; carWetAt_ = f.time; glTexSubImage2D(GL_TEXTURE_2D, 0, 0, 0, 96, 296, GL_RGBA, GL_UNSIGNED_BYTE, f.carWet.data()); }
    const float* a = f.carWetAt.data();
    V3 at{a[0], a[1], a[2]}; Q4 q{a[3], a[4], a[5], a[6]};
    if (s.before && s.before->era == f.era && s.mix < 1 && !s.before->cars.empty() && !f.cars.empty()) {
        const float* b0 = s.before->cars[0].body; const float* b1 = f.cars[0].body;
        if (len(V3{b1[0], b1[1], b1[2]} - V3{b0[0], b0[1], b0[2]}) < 3) {
            at = lerp({b0[0], b0[1], b0[2]}, {b1[0], b1[1], b1[2]}, s.mix);
            q = nlerp({b0[3], b0[4], b0[5], b0[6]}, {b1[3], b1[4], b1[5], b1[6]}, s.mix);
        }
    }
    glUniform4f(p["uWetPos"], at.x, at.y, at.z, 1); glUniform4f(p["uWetRot"], q.x, q.y, q.z, q.w);
    glUniform3f(p["uWetMid"], a[7], a[8], a[9]); glUniform3f(p["uWetHalf"], a[10], a[11], a[12]); glUniform3f(p["uWetDown"], a[13], a[14], a[15]);
    glActiveTexture(GL_TEXTURE0);
}
void GlRenderer::copy(bool depth) {
    glBindFramebuffer(GL_READ_FRAMEBUFFER, tgt_.fb); glBindFramebuffer(GL_DRAW_FRAMEBUFFER, tgt_.fb2);
    glBlitFramebuffer(0, 0, tgt_.w, tgt_.h, 0, 0, tgt_.w, tgt_.h, GL_COLOR_BUFFER_BIT | (depth ? GL_DEPTH_BUFFER_BIT : 0), GL_NEAREST);
    glBindFramebuffer(GL_FRAMEBUFFER, tgt_.fb);
}
void GlRenderer::section(int which) {   // -1 ends the last one
    if (!counting_) return;
    if (open_ >= 0) endQuery_(kTimeElapsed);
    open_ = which;
    if (which >= 0) beginQuery_(kTimeElapsed, query_[ring_][which]);
}

void GlRenderer::draw(const Scene& s, const Hud& h, int windowW, int windowH) {
    auto flow = [&] {
        if (liveCan_ && s.fx) live_.step(*s.fx, s.fireLook < 2 ? std::min(s.fireLook, s.liveLook) : s.liveLook, s.time, s.eye.x, s.eye.y, s.eye.z, &P[FlowP], noiseTex_, empty_);
        float space[16]; live_.fire.space(space); demo_live_space(space);
    };
    if (s.flowOnly) { flow(); return; }
    {   // at most two pictures on their way: more would only be older when they are seen
        const double t = seconds();
        std::swap(fence_[0], fence_[1]);
        if (fence_[0]) { glClientWaitSync(fence_[0], GL_SYNC_FLUSH_COMMANDS_BIT, 200000000); glDeleteSync(fence_[0]); fence_[0] = nullptr; }
        waited_ = float((seconds() - t) * 1000);
    }
    counting_ = getQuery_ != nullptr;
    if (counting_) {
        ring_ = (ring_ + 1) % kRing;
        if (asked_[ring_]) {
            GLuint ready = 0; GLint broken = 0;
            getQueryU_(query_[ring_][6], kQueryReady, &ready);
            if (disjoint_) glGetIntegerv(kDisjoint, &broken);
            if (!ready) counting_ = false;   // never wait for it
            else {
                asked_[ring_] = false;
                unsigned long long v[kSections] = {};
                for (int k = 0; k < kSections; ++k) getQuery_(query_[ring_][k], kQueryResult, &v[k]);
                if (!broken) {
                    float* to[] = {&gpu_.water, &gpu_.shadow, &gpu_.solid, &gpu_.clear, &gpu_.spray, &gpu_.fire, &gpu_.last, &gpu_.flow};
                    gpu_.all = 0; gpu_.known = true;
                    for (int k = 0; k < kSections; ++k) { *to[k] = float(double(v[k]) * 1e-6); gpu_.all += *to[k]; }
                }
            }
        }
        if (counting_) asked_[ring_] = true;
    }
    if (s.hulls) for (const HullMesh& m : *s.hulls) {
        HullPiece& p = hulls_[m.shape];
        if (p.vao) { glDeleteVertexArrays(1, &p.vao); glDeleteBuffers(1, &p.vb); }
        static_cast<Mesh&>(p) = mesh(m.v, GL_STATIC_DRAW);
        p.seen = tick_;
    }
    if (h.atlas && h.atlasVersion != atlasVersion_) {
        glActiveTexture(GL_TEXTURE0); glBindTexture(GL_TEXTURE_2D, atlas_); glPixelStorei(GL_UNPACK_ALIGNMENT, 1);
        glTexSubImage2D(GL_TEXTURE_2D, 0, 0, 0, kAtlas, kAtlas, GL_RED, GL_UNSIGNED_BYTE, h.atlas->data());
        glPixelStorei(GL_UNPACK_ALIGNMENT, 4); atlasVersion_ = h.atlasVersion;
    }
    section(7); flow();
    section(0);
    if (s.now) {
        target(s.width, s.height);
        sort(s); cloth(s);
        pond(*s.now); pondPass(*s.now); skin(*s.now);
        const int w = tgt_.w, ht = tgt_.h;
        const float aspect = float(w) / float(ht), fov = aspect > 1 ? 1.0f : 1.35f, t = std::tan(fov / 2);
        const M4 pv = mul(perspective(fov, aspect, kNear, kFar), lookAt(s.eye, s.at));
        const V3 f = unit(s.at - s.eye), side = unit(cross(f, {0, 1, 0})), up = cross(side, f), mid = s.at + V3{f.x, 0, f.z} * 12;
        const float step = 2 * kSunHalf / float(shadowSize_) * 8;
        const V3 c{std::round(mid.x / step) * step, std::round(mid.y / step) * step, std::round(mid.z / step) * step};
        const M4 sun = mul(orthographic(kSunHalf, 1, 140), lookAt(c + kSun * 70, c));
        const Frustum see(pv), light(sun);
        bool models = false;
#if D3_DEMO_MODELS
        if (library_ && s.meshes) {
            MeshPass::Lens lens;
            lens.eye = s.eye; lens.pixels = float(ht) / (2 * t);
            lens.sees = [&](const float* q, float r) { return see.sees(q, r); }; lens.lit = [&](const float* q, float r) { return light.sees(q, r); };
            meshes_.sort(*s.meshes, lens, s.coarser);
            models = meshes_.any();
        }
#endif
        glEnable(GL_DEPTH_TEST); glEnable(GL_CULL_FACE);
        section(1);
        glBindFramebuffer(GL_FRAMEBUFFER, shadowFb_); glViewport(0, 0, shadowSize_, shadowSize_); glClear(GL_DEPTH_BUFFER_BIT);
        glUseProgram(P[Shadow].id); glUniformMatrix4fv(P[Shadow]["uMat"], 1, GL_FALSE, sun.m);
        glEnable(GL_POLYGON_OFFSET_FILL); glPolygonOffset(1.5f, 2);
        things(bag_, bagHulls_, P[Shadow], light); glUseProgram(P[ClothS].id); glUniformMatrix4fv(P[ClothS]["uMat"], 1, GL_FALSE, sun.m); drawCloth(P[ClothS], 0);
        if (models) for (int which : {MeshS, MeshH}) { glUseProgram(P[which].id); glUniformMatrix4fv(P[which]["uMat"], 1, GL_FALSE, sun.m); meshes(which == MeshS ? 2 : 3, which); }
        glDisable(GL_POLYGON_OFFSET_FILL);
        lights(s);
        section(2);
        glBindFramebuffer(GL_FRAMEBUFFER, tgt_.fb); glViewport(0, 0, w, ht); glClear(GL_DEPTH_BUFFER_BIT | GL_COLOR_BUFFER_BIT);
        glActiveTexture(GL_TEXTURE0); glBindTexture(GL_TEXTURE_2D, shadowTex_);
        common(P[Thing], pv, sun, s); carWet(P[Thing], s); things(bag_, bagHulls_, P[Thing], see); common(P[ClothP], pv, sun, s); drawCloth(P[ClothP], s.waterLook);
        if (models) { common(P[MeshP], pv, sun, s); carWet(P[MeshP], s); meshes(0, MeshP); }
        common(P[Land], pv, sun, s);
        if (!s.now->wet.empty()) {
            glActiveTexture(GL_TEXTURE1);   // unit 0 holds the shadows
            if (!wet_) { wet_ = texture(256, 256, GL_R8, GL_RED, GL_UNSIGNED_BYTE, GL_LINEAR); glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_S, GL_REPEAT); glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_T, GL_REPEAT); }
            if (wetIs_ != s.now->wetAt[2]) { wetIs_ = s.now->wetAt[2]; glBindTexture(GL_TEXTURE_2D, wet_); glTexSubImage2D(GL_TEXTURE_2D, 0, 0, 0, 256, 256, GL_RED, GL_UNSIGNED_BYTE, s.now->wet.data()); }
            bind(P[Land], {{"uWet", wet_}});
        } else bind(P[Land], {{"uWet", pond_.tile}});   // a sampler wants a texture
        glUniform3f(P[Land]["uWetAt"], s.now->wetAt[0], s.now->wetAt[1], s.now->wet.empty() ? 0.0f : 1.0f);
        {
            const int n = s.fx ? std::min(int(s.fx->scorch.size() / 4), d3fire::kScorches) : 0;
            glUniform1i(P[Land]["uScorches"], n);
            if (n) glUniform4fv(P[Land]["uScorch[0]"], n, s.fx->scorch.data());
        }
        glBindVertexArray(landVao_); glDrawElements(GL_TRIANGLES, landN_, GL_UNSIGNED_INT, nullptr);
        if (pond_.W) {
            common(P[Bed], pv, sun, s); pondUse(P[Bed], s);
            const float* edge = skinN_ ? s.now->skins[0].hole : nullptr;
            glUniform4f(P[Bed]["uHole"], edge ? edge[0] : 1, edge ? edge[1] : 1, edge ? edge[2] : 0, edge ? edge[3] : 0);
            glEnable(GL_POLYGON_OFFSET_FILL); glPolygonOffset(-1, -2);
            glBindVertexArray(pond_.bedVao); glDrawElements(GL_TRIANGLES, pond_.bedN, GL_UNSIGNED_INT, nullptr);
            glDisable(GL_POLYGON_OFFSET_FILL);
        }
        const Program& sky = P[Sky];
        glUseProgram(sky.id); air(sky, s);
        glUniform3f(sky["uF"], f.x, f.y, f.z); glUniform3f(sky["uS"], side.x * t * aspect, side.y * t * aspect, side.z * t * aspect); glUniform3f(sky["uU"], up.x * t, up.y * t, up.z * t);
        glDepthFunc(GL_LEQUAL); glBindVertexArray(empty_); glDrawArrays(GL_TRIANGLES, 0, 3); glDepthFunc(GL_LESS);
        section(3);
        bool dives = this->dives(s, 0.25f);
        bool indoors = false;   // the eye is in a room of its own: its panes come after the water
        float ves[kHollows * 20]; int vesN = 0; sealed_ = false;
        const V3 wide = side * (t * aspect), high = up * t;
        const bool pondSeen = pond_.W && std::hypot(s.eye.x - kPondX, s.eye.z - kPondZ) < 160;
        if (pondSeen) {
            copy(s.waterLook > 0); common(P[Pond], pv, sun, s); pondUse(P[Pond], s);
            glUniform2f(P[Pond]["uLens"], (kFar + kNear) / (kNear - kFar), 2 * kFar * kNear / (kNear - kFar)); glUniform3f(P[Pond]["uRise"], f.y, side.y * t * aspect, up.y * t);
            const float* hole = skinN_ ? s.now->skins[0].hole : nullptr;
            glUniform4f(P[Pond]["uHole"], hole ? hole[0] : 1, hole ? hole[1] : 1, hole ? hole[2] : 0, hole ? hole[3] : 0);
            int wet[kHollows], wetN = 0;
            vesN = vessels(s, ves, wet, wetN);
            // from a cab the panes that stand in the water show it from inside, though the driver's head is above
            for (int k = 0; k < vesN && this->dives(s, 2.0f); ++k) {
                const float* v = ves + 20 * k;
                const V3 l = turn({-v[4], -v[5], -v[6], v[7]}, s.eye - V3{v[0], v[1], v[2]});
                indoors |= std::fabs(l.x) < v[8] * std::max(1.0f, v[3]) && std::fabs(l.y) < v[9] && std::fabs(l.z) < v[10] * std::max(1.0f, v[11]);
            }
            dives |= indoors;
            glUniform4fv(P[Pond]["uVes[0]"], kHollows * 5, ves); glUniform2i(P[Pond]["uIn"], vesN, -1);
            glBindVertexArray(pond_.vao); glDrawElements(GL_TRIANGLES, pond_.n, GL_UNSIGNED_INT, nullptr);
            glUniform4f(P[Pond]["uHole"], 1, 1, 0, 0); glBindVertexArray(empty_);
            for (int k = 0; k < wetN; ++k) { glUniform2i(P[Pond]["uIn"], vesN, wet[k]); for (int q = 0; q < (ves[wet[k] * 20 + 17] < 0 ? 5 : 1); ++q) glDrawArrays(GL_TRIANGLE_STRIP, 4 * q, 4); }   // a room: its sides too
            if (dives) under(s, pv, sun, f, wide, high, ves, vesN);
            if (skinN_) {
                const Program& l = P[LiquidP];
                common(l, pv, sun, s); pondUse(l, s);
                glUniform2f(l["uLens"], (kFar + kNear) / (kNear - kFar), 2 * kFar * kNear / (kNear - kFar)); glUniform1f(l["uBack"], (s.mix - 1) / 60); glUniform3f(l["uVel"], s.glide.x, s.glide.y, s.glide.z);
                glUniform3f(l["uRise"], f.y, side.y * t * aspect, up.y * t); glUniform4f(l["uHole"], hole[0], hole[1], hole[2], hole[3]);
                glUniform4fv(l["uVes[0]"], kHollows * 5, ves); glUniform2i(l["uIn"], vesN, -1);
                glDisable(GL_CULL_FACE);   // the back of an overturning wave
                glEnable(GL_BLEND); glBlendFunc(GL_ONE, GL_ONE_MINUS_SRC_ALPHA);   // sheets of it in the air
                glBindVertexArray(skinVao_); glDrawElements(GL_TRIANGLES, skinN_, GL_UNSIGNED_INT, nullptr);
                glDisable(GL_BLEND); glEnable(GL_CULL_FACE);
            }
        }
        if (float open[kBasins * 20]; const int openN = basins(s, open)) {   // water in open vessels, after the pond so that it lies over what is seen in it
            const Program& b = P[Basin];
            copy(s.waterLook > 0 && !pondSeen); common(b, pv, sun, s);   // where the pond is drawn uBelow stays without it, for the spray
            bind(b, {{"uBehind", tgt_.copy}, {"uDepth", tgt_.below}, {"uTile", pond_.tile}, {"uRipple", pond_.ripple}, {"uColumns", basin_}});
            glUniform4f(b["uPhase"], 0, 0, 1, 0); glUniform1f(b["uTime"], float(std::fmod(s.now->time - double((1 - s.mix) / 60), 1000.0))); glUniform1i(b["uQ"], s.waterLook);
            glUniform2f(b["uLens"], (kFar + kNear) / (kNear - kFar), 2 * kFar * kNear / (kNear - kFar));
            glBindVertexArray(empty_);
            for (int k = 0; k < openN; ++k) {
                const int shut = int(open[20 * k + 16]);
                glUniform4fv(b["uB[0]"], 5, open + 20 * k); glUniform4f(b["uShut"], float(shut & 1), float(shut >> 1 & 1), float(shut >> 2 & 1), float(shut >> 3 & 1));
                glDrawArrays(GL_TRIANGLES, 0, 40 * 40 * 6);
            }
            for (int k = 0; tubN_ && k < openN; ++k) if (basinOf_[k] == s.now->tubAt) {   // and the liquid of the car's bed on the wet floor
                const Program& l = P[TubP];
                const int shut = int(open[20 * k + 16]);
                common(l, pv, sun, s);
                bind(l, {{"uBehind", tgt_.copy}, {"uDepth", tgt_.below}, {"uTile", pond_.tile}, {"uRipple", pond_.ripple}, {"uColumns", basin_}});
                glUniform4f(l["uPhase"], 0, 0, 1, 0); glUniform1f(l["uTime"], float(std::fmod(s.now->time - double((1 - s.mix) / 60), 1000.0))); glUniform1i(l["uQ"], s.waterLook);
                glUniform2f(l["uLens"], (kFar + kNear) / (kNear - kFar), 2 * kFar * kNear / (kNear - kFar)); glUniform1f(l["uBack"], (s.mix - 1) / 60);
                glUniform4fv(l["uB[0]"], 5, open + 20 * k); glUniform4f(l["uShut"], float(shut & 1), float(shut >> 1 & 1), float(shut >> 2 & 1), float(shut >> 3 & 1));
                glDisable(GL_CULL_FACE); glBindVertexArray(tubVao_); glDrawElements(GL_TRIANGLES, tubN_, GL_UNSIGNED_INT, nullptr); glEnable(GL_CULL_FACE);
            }
        }
        if (dives && indoors) dive(s, pv, sun, f, wide, high, ves, vesN);
        if (models) {
            const bool lens = !s.now->carWet.empty();   // drops on the panes show what is behind them, bent
            if (lens) copy(false);
            common(P[MeshP], pv, sun, s); carWet(P[MeshP], s);
            glUniformMatrix4fv(P[MeshP]["uView"], 1, GL_FALSE, pv.m);
            glEnable(GL_BLEND); glBlendFuncSeparate(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA, GL_ONE, GL_ONE_MINUS_SRC_ALPHA); glDepthMask(GL_FALSE);
            if (lens) { glCullFace(GL_FRONT); meshes(1, MeshP); glCullFace(GL_BACK); }   // seen from the cab too
            meshes(1, MeshP);
            glDepthMask(GL_TRUE); glDisable(GL_BLEND);
        }
        if (dives && !indoors) dive(s, pv, sun, f, wide, high, ves, vesN);
        section(4);
        spray(s, pv, sun, f, side, up, t, aspect);
        const int dots = s.dots ? std::min(int(s.dots->size()), kMaxDots) : 0;
        if (dots) {
            glUseProgram(P[DotP].id); glUniformMatrix4fv(P[DotP]["uMat"], 1, GL_FALSE, pv.m); glUniform1f(P[DotP]["uH"], float(ht) / t);
            const bool soft = s.waterLook > 0 && pond_.W && std::hypot(s.eye.x - kPondX, s.eye.z - kPondZ) < 160;   // then the depths were copied for the pond
            bind(P[DotP], {{"uDepth", tgt_.below}}); glUniform2f(P[DotP]["uLens"], (kFar + kNear) / (kNear - kFar), soft ? 2 * kFar * kNear / (kNear - kFar) : 0);
            if (!vesN) { int wet[kHollows], wetN = 0; vesN = vessels(s, ves, wet, wetN); }
            glUniform4fv(P[DotP]["uVes[0]"], kHollows * 5, ves); glUniform2i(P[DotP]["uIn"], vesN, -1);
            glBindVertexArray(dotVao_); glBindBuffer(GL_ARRAY_BUFFER, dotVb_); glBufferData(GL_ARRAY_BUFFER, dots * 32, s.dots->data(), GL_STREAM_DRAW);
            glEnable(GL_BLEND); glBlendFunc(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA); glDepthMask(GL_FALSE);
            glDrawArrays(GL_POINTS, 0, dots);
            glDepthMask(GL_TRUE); glDisable(GL_BLEND);
        }
        const bool hot = s.fx && (!s.fx->boxes.empty() || !s.fx->flames.empty() || !s.fx->shocks.empty() || !s.fx->embers.empty());
        if (!clear_.empty() || !clearHulls_.empty()) {
            // Fire is laid over glass too, clipped by what is solid: those depths are kept aside before the glass
            // writes its own. The glass itself is drawn as without any fire.
            if (hot) {
                if (!solid_.t) {
                    solid_.t = texture(tgt_.w, tgt_.h, GL_DEPTH_COMPONENT24, GL_DEPTH_COMPONENT, GL_UNSIGNED_INT, GL_NEAREST);
                    glGenFramebuffers(1, &solid_.fb); glBindFramebuffer(GL_FRAMEBUFFER, solid_.fb);
                    glFramebufferTexture2D(GL_FRAMEBUFFER, GL_DEPTH_ATTACHMENT, GL_TEXTURE_2D, solid_.t, 0);
                    const GLenum none = GL_NONE; glDrawBuffers(1, &none);
                }
                glBindFramebuffer(GL_READ_FRAMEBUFFER, tgt_.fb); glBindFramebuffer(GL_DRAW_FRAMEBUFFER, solid_.fb);
                glBlitFramebuffer(0, 0, tgt_.w, tgt_.h, 0, 0, tgt_.w, tgt_.h, GL_DEPTH_BUFFER_BIT, GL_NEAREST);
                glBindFramebuffer(GL_FRAMEBUFFER, tgt_.fb);
                solidNow_ = true;
            }
            copy(false); common(P[Glass], pv, sun, s); glUniformMatrix4fv(P[Glass]["uView"], 1, GL_FALSE, pv.m);
            bind(P[Glass], {{"uBehind", tgt_.copy}}); glBindTexture(GL_TEXTURE_2D, shadowTex_);
            things(clear_, clearHulls_, P[Glass], see);
        }
        section(5);
        fire(s, pv, sun, f, side, up, t, aspect);
        const GLenum depth = GL_DEPTH_ATTACHMENT;   // a card that works in tiles need not write it out
        glInvalidateFramebuffer(GL_FRAMEBUFFER, 1, &depth);
        section(6);
        glBindFramebuffer(GL_FRAMEBUFFER, 0); glViewport(0, 0, windowW, windowH);
        glClear(GL_COLOR_BUFFER_BIT);
        glDisable(GL_DEPTH_TEST); glDisable(GL_CULL_FACE);
        glUseProgram(P[Last].id); glActiveTexture(GL_TEXTURE0); glBindTexture(GL_TEXTURE_2D, tgt_.color); glUniform1i(P[Last]["uPic"], 0);
        glBindVertexArray(empty_); glDrawArrays(GL_TRIANGLES, 0, 3);
    } else {
        for (int k = 1; k < 7; ++k) section(k);
        glBindFramebuffer(GL_FRAMEBUFFER, 0); glViewport(0, 0, windowW, windowH);
        glClearColor(0.125f, 0.149f, 0.169f, 1); glClear(GL_COLOR_BUFFER_BIT); glClearColor(0, 0, 0, 0);
        glDisable(GL_DEPTH_TEST); glDisable(GL_CULL_FACE);
    }
    hud(h, windowW, windowH);
    section(-1);
    glBindVertexArray(0);
    fence_[0] = glFenceSync(GL_SYNC_GPU_COMMANDS_COMPLETE, 0);
}

void GlRenderer::skin(const Frame& f) {
    if (f.tub.index.empty() || f.tubAt < 0) tubN_ = 0, tubStep_ = ~uint64_t(0);
    else if (tubStep_ != f.step) {
        tubStep_ = f.step; tubN_ = int(f.tub.index.size());
        glBindVertexArray(0);
        glBindBuffer(GL_ARRAY_BUFFER, tubVb_); glBufferData(GL_ARRAY_BUFFER, GLsizeiptr(f.tub.v.size() * 4), f.tub.v.data(), GL_STREAM_DRAW);
        glBindBuffer(GL_ELEMENT_ARRAY_BUFFER, tubIb_); glBufferData(GL_ELEMENT_ARRAY_BUFFER, GLsizeiptr(f.tub.index.size() * 4), f.tub.index.data(), GL_STREAM_DRAW);
    }
    if (f.skins.empty() || f.skins[0].index.empty()) { skinN_ = 0; skinStep_ = ~uint64_t(0); return; }
    if (skinStep_ == f.step) return;
    skinStep_ = f.step;
    const Skin& k = f.skins[0];
    skinN_ = int(k.index.size());
    glBindVertexArray(0);
    glBindBuffer(GL_ARRAY_BUFFER, skinVb_); glBufferData(GL_ARRAY_BUFFER, GLsizeiptr(k.v.size() * 4), k.v.data(), GL_STREAM_DRAW);
    glBindBuffer(GL_ELEMENT_ARRAY_BUFFER, skinIb_); glBufferData(GL_ELEMENT_ARRAY_BUFFER, GLsizeiptr(k.index.size() * 4), k.index.data(), GL_STREAM_DRAW);
}
void GlRenderer::airFree() {
    if (!air_.w) return;
    const GLuint t[] = {air_.t, air_.back}, f[] = {air_.fb, air_.fb2};
    glDeleteTextures(2, t); glDeleteFramebuffers(2, f); air_ = {};
}
// Water in the air as in the web version: what stands together goes into a coarse field of thickness that is laid over the
// picture as a body of water, single drops are streaks. Only the part of the picture that they cover is touched.
void GlRenderer::spray(const Scene& s, const M4& pv, const M4& sun, V3 f, V3 side, V3 up, float t, float aspect) {
    int n = std::min(int(s.now->drops.size() / 24), kMaxDrops);
    const int w = tgt_.w, h = tgt_.h;
    dropV_.assign(s.now->drops.begin(), s.now->drops.begin() + std::ptrdiff_t(n) * 24);
    if (sealed_) {   // what splashes in the wheel arches is not seen from the seats
        int kept = 0;
        for (int k = 0; k < n; ++k) {
            const float* a = &dropV_[size_t(k) * 24];
            const V3 l = turn({-seal_[4], -seal_[5], -seal_[6], seal_[7]}, V3{a[0], a[1], a[2]} - V3{seal_[0], seal_[1], seal_[2]});
            if (std::fabs(l.x) < seal_[8] && std::fabs(l.y) < seal_[9] && std::fabs(l.z) < seal_[10]) continue;
            std::copy(a, a + 24, &dropV_[size_t(kept++) * 24]);
        }
        n = kept;
    }
    if (!n) return;
    const float back = (s.mix - 1) / 60;   // they fly on between the steps
    float x0 = 1, x1 = -1, y0 = 1, y1 = -1;
    for (int k = 0; k < n; ++k) {
        float* a = &dropV_[size_t(k) * 24];
        for (int i = 0; i < 3; ++i) a[i] += a[4 + i] * back;
        const float speed = len({a[4], a[5], a[6]}), kind = a[11];
        const float reach = kind == 1 ? 0.7f : kind == 4 ? 0.3f : kind == 0 && a[12] > 0 ? 2.4f * a[12] + 0.05f + 0.0084f * speed
                          : kind > 0 ? 2.1f * (len({a[12], a[13], a[14]}) + len({a[16], a[17], a[18]})) + 0.02f : 0.12f + 0.012f * speed;
        for (int k = 0; k < (s.waterLook > 0 ? 2 : 1); ++k) {   // itself and its shadow on the water
            const float o = float(k) * std::max(0.0f, a[1] - kPondLevel), at[3] = {a[0] - 0.48029f / 0.72043f * o, a[1] - o, a[2] + 0.5003f / 0.72043f * o};
            auto row = [&](int r) { return pv.m[r] * at[0] + pv.m[4 + r] * at[1] + pv.m[8 + r] * at[2] + pv.m[12 + r]; };
            const float W = row(3);
            if (W < 0.2f) continue;
            const float m = reach / (W * t) + 0.01f, x = row(0) / W, y = row(1) / W;
            x0 = std::min(x0, x - m); x1 = std::max(x1, x + m); y0 = std::min(y0, y - m); y1 = std::max(y1, y + m);
        }
    }
    x0 = std::max(-1.0f, x0); y0 = std::max(-1.0f, y0); x1 = std::min(1.0f, x1); y1 = std::min(1.0f, y1);
    if (x1 <= x0 || y1 <= y0) return;
    auto cut = [&](int W, int H) {
        const int a = int(std::floor((x0 * 0.5f + 0.5f) * float(W))), b = int(std::floor((y0 * 0.5f + 0.5f) * float(H)));
        glScissor(a, b, int(std::ceil((x1 * 0.5f + 0.5f) * float(W))) - a, int(std::ceil((y1 * 0.5f + 0.5f) * float(H))) - b);
    };
    const int coarse[] = {4, 3, 2}, step = coarse[std::clamp(s.waterLook, 0, 2)], aw = (w + step - 1) / step, ah = (h + step - 1) / step;
    if (air_.w != aw || air_.h != ah) {
        airFree();
        air_.w = aw; air_.h = ah;
        air_.t = fractions_ ? texture(aw, ah, GL_RGBA16F, GL_RGBA, GL_HALF_FLOAT, GL_LINEAR) : texture(aw, ah, GL_RGBA8, GL_RGBA, GL_UNSIGNED_BYTE, GL_LINEAR);
        air_.back = texture(aw, ah, GL_RGBA8, GL_RGBA, GL_UNSIGNED_BYTE, GL_LINEAR);
        air_.fb = aim({air_.t}); air_.fb2 = aim({air_.back});
        glBindTexture(GL_TEXTURE_2D, shadowTex_);
    }
    glBindBuffer(GL_ARRAY_BUFFER, dropVb_); glBufferData(GL_ARRAY_BUFFER, GLsizeiptr(n) * 96, dropV_.data(), GL_STREAM_DRAW);
    const float gain = fractions_ ? 1.0f : 33.0f, near = float(h) / (2 * t), nearA = float(ah) / (2 * t);   // dots to a metre at 1 m; 8 bits hold up to 3 cm of water
    glEnable(GL_BLEND); glDepthMask(GL_FALSE); glDisable(GL_CULL_FACE); glDisable(GL_DEPTH_TEST);
    glBindFramebuffer(GL_READ_FRAMEBUFFER, tgt_.fb); glBindFramebuffer(GL_DRAW_FRAMEBUFFER, air_.fb2);
    glBlitFramebuffer(0, 0, w, h, 0, 0, aw, ah, GL_COLOR_BUFFER_BIT, GL_LINEAR);
    glBindFramebuffer(GL_FRAMEBUFFER, air_.fb2); glViewport(0, 0, aw, ah); glDisable(GL_BLEND); glColorMask(GL_FALSE, GL_FALSE, GL_FALSE, GL_TRUE);
    const Program& behind = P[NearP];   // how near the copy is, for the clear water
    glUseProgram(behind.id); glUniform4f(behind["uLens"], kNear, kFar, 0, 0); bind(behind, {{"uDepth", tgt_.depth}});
    glBindVertexArray(empty_); glDrawArrays(GL_TRIANGLES, 0, 3); glColorMask(GL_TRUE, GL_TRUE, GL_TRUE, GL_TRUE); glEnable(GL_BLEND);
    glEnable(GL_SCISSOR_TEST);
    glBindFramebuffer(GL_FRAMEBUFFER, air_.fb); glViewport(0, 0, aw, ah); cut(aw, ah); glClearColor(0, 0, 0, 0); glClear(GL_COLOR_BUFFER_BIT);
    glBlendEquationSeparate(GL_FUNC_ADD, GL_MAX); glBlendFunc(GL_ONE, GL_ONE);
    auto fly = [&](const Program& p, float px, float pass) {
        common(p, pv, sun, s);
        glUniform3f(p["uVel"], s.glide.x, s.glide.y, s.glide.z); glUniform2f(p["uPx"], px, near); glUniform1f(p["uPass"], pass); glUniform1f(p["uLevel"], kPondLevel); glUniform1i(p["uQ"], s.waterLook);
    };
    const Program& splat = P[SplatP];
    fly(splat, nearA, 0); glUniform1f(splat["uGain"], gain); glUniform4f(splat["uLens"], kNear, kFar, 1 / float(aw), 1 / float(ah));
    bind(splat, {{"uDepth", tgt_.depth}, {"uTile", pond_.tile}, {"uBelow", tgt_.below}});
    glBindVertexArray(dropVao_); glDrawArraysInstanced(GL_TRIANGLE_STRIP, 0, 4, n);
    // its shadow and its mirror picture on the water: these need numbers below 0
    for (int pass = 2; fractions_ && pass < 2 + std::clamp(s.waterLook, 0, 2); ++pass) { glUniform1f(splat["uPass"], float(pass)); glDrawArraysInstanced(GL_TRIANGLE_STRIP, 0, 4, n); }
    glBlendEquation(GL_FUNC_ADD); glBlendFunc(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA);
    glBindFramebuffer(GL_FRAMEBUFFER, tgt_.fb); glViewport(0, 0, w, h); cut(w, h);
    const Program& over = P[SprayP];
    common(over, pv, sun, s);
    glUniform3f(over["uF"], f.x, f.y, f.z); glUniform3f(over["uS"], side.x * t * aspect, side.y * t * aspect, side.z * t * aspect); glUniform3f(over["uU"], up.x * t, up.y * t, up.z * t);
    glUniform1f(over["uPx"], nearA); glUniform1f(over["uGain"], gain); glUniform1i(over["uQ"], s.waterLook);
    bind(over, {{"uField", air_.t}, {"uBehind", air_.back}});
    glUniform2f(over["uLens"], kNear, kFar); glEnable(GL_DEPTH_TEST);   // the field is coarse: the edges of things are found again dot by dot
    glBindVertexArray(empty_); glDrawArrays(GL_TRIANGLES, 0, 3);
    glDisable(GL_SCISSOR_TEST);
    glBindVertexArray(dropVao_);
    if (s.waterLook > 0) { fly(P[StreakP], near, 1); glDrawArraysInstanced(GL_TRIANGLE_STRIP, 0, 4, n); }
    const Program& mote = P[MoteP];
    common(mote, pv, sun, s);
    bind(mote, {{"uBehind", air_.back}}); glUniform2f(mote["uDots"], 1 / float(w), 1 / float(h));
    const int each[] = {5, 14, 32};
    glUniform3f(mote["uVel"], s.glide.x, s.glide.y, s.glide.z); glUniform1f(mote["uPx"], near); glUniform1i(mote["uQ"], s.waterLook);
    glDrawArraysInstanced(GL_POINTS, 0, each[std::clamp(s.waterLook, 0, 2)], n);
    glDepthMask(GL_TRUE); glEnable(GL_CULL_FACE); glDisable(GL_BLEND);
}

// ---------------------------------------------------------------- fire, smoke, the front of a blast

// Dust in daylight: grey stone, brown earth, sand (HotSoil::shade 0, 0.5, 1); wet it is darker.
static V3 dustColour(float shade, float wet) {
    const V3 a{0.125f, 0.110f, 0.092f}, b{0.19f, 0.157f, 0.122f}, c{0.50f, 0.41f, 0.29f};
    const float t = 2 * shade, damp = 1 - 0.55f * wet;
    return (t < 1 ? a + (b - a) * t : b + (c - b) * (t - 1)) * damp;
}

void GlRenderer::hotMake() {
    bb_ = blackTable();
    bbTex_ = texture(kBodies, 1, GL_RGBA16F, GL_RGBA, GL_FLOAT, GL_LINEAR);
    glTexSubImage2D(GL_TEXTURE_2D, 0, 0, 0, kBodies, 1, GL_RGBA, GL_FLOAT, bb_.data());
    const std::vector<uint8_t> n = noiseTable();
    glGenTextures(1, &noiseTex_);
    glBindTexture(GL_TEXTURE_3D, noiseTex_);
    glTexImage3D(GL_TEXTURE_3D, 0, GL_RGBA8, kNoise, kNoise, kNoise, 0, GL_RGBA, GL_UNSIGNED_BYTE, n.data());
    for (GLenum k : {GLenum(GL_TEXTURE_WRAP_S), GLenum(GL_TEXTURE_WRAP_T), GLenum(GL_TEXTURE_WRAP_R)}) glTexParameteri(GL_TEXTURE_3D, k, GL_REPEAT);
    glGenerateMipmap(GL_TEXTURE_3D);
    glTexParameteri(GL_TEXTURE_3D, GL_TEXTURE_MIN_FILTER, GL_LINEAR_MIPMAP_LINEAR); glTexParameteri(GL_TEXTURE_3D, GL_TEXTURE_MAG_FILTER, GL_LINEAR);
    glBindTexture(GL_TEXTURE_3D, 0);
    glGenTextures(d3fire::kBoxes * 2, cloudTex_);
    for (GLuint c : cloudTex_) {
        glBindTexture(GL_TEXTURE_3D, c);
        for (GLenum k : {GLenum(GL_TEXTURE_WRAP_S), GLenum(GL_TEXTURE_WRAP_T), GLenum(GL_TEXTURE_WRAP_R)}) glTexParameteri(GL_TEXTURE_3D, k, GL_CLAMP_TO_EDGE);
        for (GLenum k : {GLenum(GL_TEXTURE_MIN_FILTER), GLenum(GL_TEXTURE_MAG_FILTER)}) glTexParameteri(GL_TEXTURE_3D, k, GL_LINEAR);
    }
    glBindTexture(GL_TEXTURE_3D, 0);
    std::memset(cloudN_, 0, sizeof cloudN_);
    filmNext_ = 0;
    glGenVertexArrays(1, &sparkVao_); glGenBuffers(1, &sparkVb_);
    glBindVertexArray(sparkVao_); glBindBuffer(GL_ARRAY_BUFFER, sparkVb_);
    for (GLuint a = 0; a < 2; ++a) { glEnableVertexAttribArray(a); glVertexAttribPointer(a, 4, GL_FLOAT, GL_FALSE, 32, reinterpret_cast<void*>(size_t(a) * 16)); }
    glBindVertexArray(0);
}
void GlRenderer::filmMake(int kind, const d3film::Film& f, const uint8_t* data) {
    d3film::Sheets s;
    if (!d3film::sheets(f, data, small_, s)) return;
    GLint before = 4; glGetIntegerv(GL_UNPACK_ALIGNMENT, &before); glPixelStorei(GL_UNPACK_ALIGNMENT, 1);
    auto sheet = [&](GLuint& t, const std::vector<uint8_t>& v, int w, int h, GLenum inside, GLenum layout) {
        glGenTextures(1, &t); glBindTexture(GL_TEXTURE_2D_ARRAY, t);
        glTexImage3D(GL_TEXTURE_2D_ARRAY, 0, GLint(inside), w, h, f.n, 0, layout, GL_UNSIGNED_BYTE, v.data());
        for (GLenum k : {GLenum(GL_TEXTURE_WRAP_S), GLenum(GL_TEXTURE_WRAP_T)}) glTexParameteri(GL_TEXTURE_2D_ARRAY, k, GL_CLAMP_TO_EDGE);
        glGenerateMipmap(GL_TEXTURE_2D_ARRAY);
        glTexParameteri(GL_TEXTURE_2D_ARRAY, GL_TEXTURE_MIN_FILTER, GL_LINEAR_MIPMAP_LINEAR); glTexParameteri(GL_TEXTURE_2D_ARRAY, GL_TEXTURE_MAG_FILTER, GL_LINEAR);
    };
    GLuint* t = &filmTex_[kind * 3];
    sheet(t[0], s.fine, s.w, s.h, f.fine == 2 ? GL_RG8 : GL_R8, f.fine == 2 ? GL_RG : GL_RED);
    sheet(t[1], s.mid, s.w / 2, s.h / 2, GL_RGBA8, GL_RGBA);
    if (!s.side.empty()) sheet(t[2], s.side, s.w / 2, s.h / 2, GL_RGBA8, GL_RGBA);
    glBindTexture(GL_TEXTURE_2D_ARRAY, 0); glPixelStorei(GL_UNPACK_ALIGNMENT, before);
    filmHead_[kind] = f; filmOf_[kind] = &filmHead_[kind];
}
void GlRenderer::hotFree() {
    live_.drop(); if (thin_.w) { glDeleteTextures(1, &thin_.t); glDeleteFramebuffers(1, &thin_.fb); thin_ = {}; }
    glDeleteTextures(d3fire::kFilms * 3, filmTex_); std::memset(filmTex_, 0, sizeof filmTex_); std::memset(filmOf_, 0, sizeof filmOf_);
    const GLuint t[] = {bbTex_, noiseTex_}, v[] = {sparkVao_}, b[] = {sparkVb_};
    glDeleteTextures(2, t); glDeleteTextures(d3fire::kBoxes * 2, cloudTex_); glDeleteVertexArrays(1, v); glDeleteBuffers(1, b);
}
// The lights of the fires, from what they radiate. How strong the light is drawn is by taste, its colour is the table's.
void GlRenderer::lights(const Scene& s) {
    glows_ = 0;
    if (!s.fx) return;
    const int n = int(s.fx->glows.size() / 8), most = kFire[std::clamp(s.fireLook, 0, 3)].glows;
    blocks_ = 0;
    for (int i = 0; i < n; ++i) {
        const float* g = &s.fx->glows[size_t(i) * 8];
        if (g[4] < 0) { if (blocks_ < 6 && s.fireLook > 0) std::copy(g, g + 4, &blockAt_[4 * blocks_++]); continue; }
        if (glows_ >= most) continue;
        const float power = std::max(g[4], 0.0f);
        float w = power <= 10500 ? power / 1500 : std::min(400.0f, 7 * std::sqrt(power / 10500));
        const float big = std::clamp((w - 10) / 90, 0.0f, 1.0f);
        w *= std::max(0.42f * s.fx->weather[6], 0.12f + 0.88f * big * big * (3 - 2 * big));   // by day a small fire hardly lights what is around it
        if (w < 0.02f) continue;
        const int k = std::clamp(int((g[5] - kCold) / (kHotest - kCold) * (kBodies - 1) + 0.5f), 0, kBodies - 1);
        const float* c = &bb_[size_t(k) * 4];
        const float top = std::max({c[0], c[1], c[2], 1e-6f});
        float* at = &glowAt_[glows_ * 4]; float* col = &glowCol_[glows_ * 4];
        at[0] = g[0]; at[1] = g[1]; at[2] = g[2]; at[3] = w;
        for (int j = 0; j < 3; ++j) col[j] = c[j] / top;
        col[1] += 0.16f + 0.12f * s.fx->weather[6]; col[2] += 0.05f + 0.03f * s.fx->weather[6];   // as an eye used to daylight sees it: less red than the table
        col[3] = g[3] * g[3];
        ++glows_;
    }
}
void GlRenderer::lightsUse(const Program& p) {
    glUniform1i(p["uHots"], glows_); glUniform1i(p["uBlocks"], blocks_);
    if (blocks_) glUniform4fv(p["uBlock[0]"], blocks_, blockAt_);
    if (glows_) { glUniform4fv(p["uHotAt[0]"], glows_, glowAt_); glUniform4fv(p["uHotCol[0]"], glows_, glowCol_); }
}

// Live fire is drawn into the field of the films; a second picture beside it takes how much thin hot air lies on the way.
void GlRenderer::liveDraw(int w, int h, float) {
    if (thin_.w != w || thin_.h != h) {
        if (thin_.w) { glDeleteTextures(1, &thin_.t); glDeleteFramebuffers(1, &thin_.fb); }
        thin_.w = w; thin_.h = h; glActiveTexture(GL_TEXTURE8); thin_.t = texture(w, h, GL_RGBA16F, GL_RGBA, GL_HALF_FLOAT, GL_LINEAR, true); thin_.fb = aim({cardField_.t, thin_.t}); glActiveTexture(GL_TEXTURE0);
    }
    glBindFramebuffer(GL_FRAMEBUFFER, thin_.fb); glViewport(0, 0, w, h);
    const GLfloat none[4] = {0, 0, 0, 0}; glDisable(GL_SCISSOR_TEST); glClearBufferfv(GL_COLOR, 1, none); glEnable(GL_SCISSOR_TEST);
}
void GlRenderer::liveBoxes() {
    const Program& q = P[LiveP];
    glUniform1i(q["uField"], 6); glUniform1i(q["uShade"], 7); glBindVertexArray(empty_);
    glEnable(GL_CULL_FACE); glCullFace(GL_FRONT);
    for (const d3fire::LiveView& v : live_.fire.views) {
        glActiveTexture(GL_TEXTURE6); glBindTexture(GL_TEXTURE_2D, live_.texture(v, false)); glActiveTexture(GL_TEXTURE7); glBindTexture(GL_TEXTURE_2D, live_.texture(v, true)); glActiveTexture(GL_TEXTURE0);
        glUniform4fv(q["uBoxAt"], 1, v.at); glUniform4fv(q["uBoxN"], 1, v.n); glUniform4fv(q["uLook"], 1, v.look); glUniform4fv(q["uAirK"], 1, v.air); glUniform4fv(q["uGo"], 1, v.go); glUniform4fv(q["uTone"], 1, v.tone);
        glDrawArrays(GL_TRIANGLES, 0, 36);
    }
    glCullFace(GL_BACK); glDisable(GL_CULL_FACE);
}

// Fire and smoke go into a coarse field of light and what gets through, far ones first, clipped by the depths of the
// scene; the field is then laid over a copy of the picture and the copy is given back.
void GlRenderer::fire(const Scene& s, const M4& pv, const M4& sun, V3 f, V3 side, V3 up, float t, float aspect) {
    const GLuint depths = solidNow_ ? solid_.t : tgt_.depth;
    const bool own = solidNow_;
    solidNow_ = false; fireShare_ = 0;
    if (filmNext_ >= 0) {   // one film a picture, from the first on, so that no picture waits for all
        const auto all = d3film::open(reinterpret_cast<const uint8_t*>(kFilmWords), kFilmSize);
        if (filmNext_ == 0) small_ = s.fireLook < 2;
        if (size_t(filmNext_) < all.size()) { const auto& [head, data] = all[size_t(filmNext_++)]; if (const int k = d3fire::filmKind(head.name); k >= 0) filmMake(k, head, data); }
        else filmNext_ = -1;
    }
    if (!s.fx) return;
    const d3fire::FrameData& x = *s.fx;
    const int level = std::clamp(s.fireLook, 0, 3);
    const FireLevel& L = kFire[level];
    const int clouds = std::min(int(x.boxes.size() / size_t(d3fire::kBoxFloats)), d3fire::kBoxes);
    const int shocks = L.shock ? std::min(int(x.shocks.size() / size_t(d3fire::kShockFloats)), d3fire::kShocks) : 0, embers = std::min(int(x.embers.size() / 8), d3fire::kEmbers);
    const float back = (s.mix - 1) / 60, time = float(std::fmod(s.time, 1000.0));
    d3fire::Card card[d3fire::kCards];
    int cards = d3fire::cards(x, filmOf_, s.eye.x, s.eye.y, s.eye.z, back, card, d3fire::kCards, liveCan_ ? &live_.fire : nullptr);
    std::vector<d3fire::LiveView>& live = live_.fire.views;
    d3fire::Haze haze[d3fire::kHazes];
    const bool bends = L.shimmer && fractions_ && s.haze;
    int hazes = bends ? d3fire::hazes(x, double(time), s.eye.x, s.eye.y, s.eye.z, haze, d3fire::kHazes) : 0;
    const float mirage = bends ? d3fire::mirage(x.weather) : 0;
    if (!clouds && !cards && !shocks && !embers && !hazes && live.empty() && !(mirage > 0)) return;
    const int w = tgt_.w, h = tgt_.h;

    // what they cover of the picture
    float x0 = 1, x1 = -1, y0 = 1, y1 = -1;
    auto cover = [&](V3 c, float r) {
        const V3 d = c - s.eye;
        const float z = dot(d, f);
        if (z < -r) return false;
        if (z < r * 1.5f + kNear) { x0 = y0 = -1; x1 = y1 = 1; return true; }
        const float px = dot(d, side) / z, py = dot(d, up) / z, m = r / (z - r);
        const float ax = px / (t * aspect), ay = py / t, mx = m * (1 + std::fabs(px)) / (t * aspect), my = m * (1 + std::fabs(py)) / t;
        if (ax - mx > 1 || ax + mx < -1 || ay - my > 1 || ay + my < -1) return false;
        x0 = std::min(x0, ax - mx); x1 = std::max(x1, ax + mx); y0 = std::min(y0, ay - my); y1 = std::max(y1, ay + my);
        return true;
    };
    hotOrder_.clear();
    for (int i = 0; i < clouds; ++i) {
        const float* p = &x.boxes[size_t(i) * size_t(d3fire::kBoxFloats)];
        const V3 half{p[4] * p[3] / 2, p[5] * p[3] / 2, p[6] * p[3] / 2}, c{p[0] + half.x, p[1] + half.y, p[2] + half.z}, mid{p[8], p[9], p[10]};
        if (cover(c, len(half))) hotOrder_.push_back({len(mid - s.eye), i});
    }
    {
        int kept = 0;
        for (int i = 0; i < cards; ++i) {
            const d3fire::Card& c = card[i];
            if (cover(V3{c.foot[0] + 0.5f * c.up[0], c.foot[1] + 0.5f * c.up[1], c.foot[2] + 0.5f * c.up[2]}, c.radius)) card[kept++] = c;
        }
        cards = kept;
    }
    std::erase_if(live, [&](const d3fire::LiveView& v) { return !cover({v.mid[0], v.mid[1], v.mid[2]}, v.radius); });
    const bool films = cards > 0, field = !hotOrder_.empty() || films || !live.empty();
    for (int i = 0; i < shocks; ++i) { const float* p = &x.shocks[size_t(i) * size_t(d3fire::kShockFloats)]; cover({p[0], p[1], p[2]}, std::max(p[3], p[9])); }
    {
        int kept = 0;
        for (int i = 0; i < hazes; ++i) if (cover({haze[i].x, haze[i].y, haze[i].z}, haze[i].radius)) haze[kept++] = haze[i];
        hazes = kept;
        if (mirage > 0) { x0 = y0 = -1; x1 = y1 = 1; }
    }
    x0 = std::max(-1.0f, x0); y0 = std::max(-1.0f, y0); x1 = std::min(1.0f, x1); y1 = std::min(1.0f, y1);
    const bool seen = x1 > x0 && y1 > y0;
    if (seen && field) fireShare_ = (x1 - x0) * (y1 - y0) / 4;
    std::sort(hotOrder_.begin(), hotOrder_.end(), [](const HotItem& a, const HotItem& b) { return a.far != b.far ? a.far > b.far : a.cloud < b.cloud; });

    glActiveTexture(GL_TEXTURE1); glBindTexture(GL_TEXTURE_2D, depths);
    glActiveTexture(GL_TEXTURE2); glBindTexture(GL_TEXTURE_2D, bbTex_);
    glActiveTexture(GL_TEXTURE3); glBindTexture(GL_TEXTURE_3D, noiseTex_);
    glActiveTexture(GL_TEXTURE0);
    glDisable(GL_CULL_FACE); glDisable(GL_DEPTH_TEST); glDepthMask(GL_FALSE);
    auto cut = [&](int W, int H, float grow) {
        const int a = std::max(0, int(std::floor((x0 * 0.5f + 0.5f) * float(W))) - 2), b = std::max(0, int(std::floor((y0 * 0.5f + 0.5f) * float(H))) - 2);
        const int c = std::min(W, int(std::ceil((x1 * 0.5f + 0.5f) * float(W))) + 2), d = std::min(H, int(std::ceil((std::min(1.0f, y1 + grow) * 0.5f + 0.5f) * float(H))) + 2);
        return std::array<int, 4>{a, b, c, d};
    };

    if (seen && (field || shocks || hazes || mirage > 0)) {
        const bool direct = !fractions_;
        const int k = direct ? 1 : L.divide, fw = (w + k - 1) / k, fh = (h + k - 1) / k;
        if (!direct) {
            if (hot_.w != fw || hot_.h != fh) {
                if (hot_.w) { glDeleteTextures(1, &hot_.t); glDeleteFramebuffers(1, &hot_.fb); }
                hot_.w = fw; hot_.h = fh;
                hot_.t = texture(fw, fh, GL_RGBA16F, GL_RGBA, GL_HALF_FLOAT, GL_LINEAR, true);
                hot_.fb = aim({hot_.t});
            }
            glBindFramebuffer(GL_FRAMEBUFFER, hot_.fb); glViewport(0, 0, fw, fh);
            glClearColor(0, 0, 0, 1); glClear(GL_COLOR_BUFFER_BIT); glClearColor(0, 0, 0, 0);
        } else {
            copy(false);
            glBindFramebuffer(GL_FRAMEBUFFER, tgt_.fb2); glViewport(0, 0, w, h);
        }
        const auto box = cut(direct ? w : fw, direct ? h : fh, 0);
        glEnable(GL_SCISSOR_TEST); glScissor(box[0], box[1], box[2] - box[0], box[3] - box[1]);
        glEnable(GL_BLEND);
        if (direct) glBlendFuncSeparate(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA, GL_ZERO, GL_ONE);
        else glBlendFuncSeparate(GL_ONE, GL_SRC_ALPHA, GL_ZERO, GL_SRC_ALPHA);
        auto use = [&](const Program& p, int fw, int fh) {
            glUseProgram(p.id);
            glUniformMatrix4fv(p["uMat"], 1, GL_FALSE, pv.m);
            glUniform3f(p["uEye"], s.eye.x, s.eye.y, s.eye.z); glUniform3f(p["uAhead"], f.x, f.y, f.z);
            glUniform4f(p["uLens"], kNear, kFar, 1.0f / float(direct ? w : fw), 1.0f / float(direct ? h : fh));
            glUniform1i(p["uDepth"], 1); glUniform1i(p["uBB"], 2); glUniform1i(p["uNoise"], 3);
            glUniform1f(p["uPix"], 2 * t / float(direct ? h : fh));
            glUniform1i(p["uDirect"], direct); glUniform1i(p["uOct"], direct ? 1 : L.octaves);
            lightsUse(p); air(p, s);
        };
        for (int i = 0; i < clouds; ++i) {
            const float* p = &x.boxes[size_t(i) * size_t(d3fire::kBoxFloats)];
            const int n[3] = {int(p[4]), int(p[5]), int(p[6])};
            const size_t bytes = size_t(n[0]) * size_t(n[1]) * size_t(n[2]) * 4;
            for (int k = 0; k < 2; ++k) {
                const std::vector<uint8_t>& v = k ? x.light[i] : x.matter[i];
                if (v.size() < bytes) continue;
                glBindTexture(GL_TEXTURE_3D, cloudTex_[i * 2 + k]);
                if (std::memcmp(cloudN_[i], n, sizeof n)) glTexImage3D(GL_TEXTURE_3D, 0, GL_RGBA8, n[0], n[1], n[2], 0, GL_RGBA, GL_UNSIGNED_BYTE, v.data());
                else glTexSubImage3D(GL_TEXTURE_3D, 0, 0, 0, 0, n[0], n[1], n[2], GL_RGBA, GL_UNSIGNED_BYTE, v.data());
            }
            std::memcpy(cloudN_[i], n, sizeof n);
        }
        glBindTexture(GL_TEXTURE_3D, 0);
        if (!hotOrder_.empty()) {
            const Program& q = P[CloudP];
            use(q, fw, fh);
            glUniform1i(q["uSteps"], direct ? std::min(L.march, 16) : L.march); glUniform1i(q["uMatter"], 4); glUniform1i(q["uGlow"], 5);
            { const float day = 1 - 0.965f * x.weather[6]; glUniform4f(q["uSky"], day, day, 0, 0); }
            for (const HotItem& it : hotOrder_) {
                const int c = it.cloud;
                const float* b = &x.boxes[size_t(c) * size_t(d3fire::kBoxFloats)];
                glActiveTexture(GL_TEXTURE4); glBindTexture(GL_TEXTURE_3D, cloudTex_[c * 2]);
                glActiveTexture(GL_TEXTURE5); glBindTexture(GL_TEXTURE_3D, cloudTex_[c * 2 + 1]);
                glActiveTexture(GL_TEXTURE0);
                const float vx = b[12] * back, vy = b[13] * back, vz = b[14] * back;
                glUniform4f(q["uBoxAt"], b[0] + vx, b[1] + vy, b[2] + vz, b[3]); glUniform4f(q["uBoxN"], b[4], b[5], b[6], b[7]);
                glUniform4f(q["uCloud"], b[8] + vx, b[9] + vy, b[10] + vz, b[11]); glUniform4f(q["uDrift"], b[16], b[17], b[18], b[23]);
                const V3 earth = dustColour(b[7], x.weather[5]);
                glUniform4f(q["uSoil"], earth.x, earth.y, earth.z, 0);
                glEnable(GL_CULL_FACE); glCullFace(GL_FRONT);
                glBindVertexArray(empty_); glDrawArrays(GL_TRIANGLES, 0, 36);
                glCullFace(GL_BACK); glDisable(GL_CULL_FACE);
            }
        }
        // the films in a field of their own, that is finer: they cost a few reads a dot
        const int kc = direct ? 1 : live.empty() ? L.card : std::max(L.card, live[0].at[3] < 0.028f && live[0].tone[3] == 0 ? 1 : 2),   // flames of fine cells have edges as thin as a dot; for coarser ones and for blasts half as fine will do
                   cw = (w + kc - 1) / kc, ch = (h + kc - 1) / kc;
        bool ahead = true;   // the flames lie before the clouds
        if (films || !live.empty()) {
            if (!hotOrder_.empty()) ahead = (live.empty() ? card[cards - 1].far : live.back().far) < hotOrder_.back().far + 1;
            if (!direct) {
                if (cardField_.w != cw || cardField_.h != ch) {
                    if (cardField_.w) { glDeleteTextures(1, &cardField_.t); glDeleteFramebuffers(1, &cardField_.fb); }
                    cardField_.w = cw; cardField_.h = ch;
                    cardField_.t = texture(cw, ch, GL_RGBA16F, GL_RGBA, GL_HALF_FLOAT, GL_LINEAR, true);
                    cardField_.fb = aim({cardField_.t});
                }
                glBindFramebuffer(GL_FRAMEBUFFER, cardField_.fb); glViewport(0, 0, cw, ch);
                glDisable(GL_SCISSOR_TEST); glClearColor(0, 0, 0, 1); glClear(GL_COLOR_BUFFER_BIT); glClearColor(0, 0, 0, 0); glEnable(GL_SCISSOR_TEST);
                const auto part = cut(cw, ch, 0); glScissor(part[0], part[1], part[2] - part[0], part[3] - part[1]);
            }
            const Program& q = P[FlameP];
            use(q, cw, ch);
            glUniform1i(q["uFine"], 6); glUniform1i(q["uMid"], 7); glUniform1i(q["uSide"], 8);
            glBindVertexArray(empty_);
            for (int i = 0; i < cards; ++i) {
                const d3fire::Card& c = card[i]; const GLuint* t = &filmTex_[int(c.film) * 3];
                glActiveTexture(GL_TEXTURE6); glBindTexture(GL_TEXTURE_2D_ARRAY, t[0]); glActiveTexture(GL_TEXTURE7); glBindTexture(GL_TEXTURE_2D_ARRAY, t[1]); glActiveTexture(GL_TEXTURE8); glBindTexture(GL_TEXTURE_2D_ARRAY, t[2] ? t[2] : t[1]);
                glUniform4fv(q["uFoot"], 1, c.foot); glUniform4fv(q["uAxis"], 1, c.axis); glUniform4fv(q["uUp"], 1, c.up); glUniform4fv(q["uFrame"], 1, c.frame); glUniform4fv(q["uMove"], 1, c.move); glUniform4fv(q["uGlow"], 1, c.glow); glUniform4fv(q["uTint"], 1, c.tint);
                glDrawArrays(GL_TRIANGLE_STRIP, 0, 4);
            }
            for (int i = 6; i < 9; ++i) { glActiveTexture(GLenum(GL_TEXTURE0 + i)); glBindTexture(GL_TEXTURE_2D_ARRAY, 0); }
            if (!direct && !live.empty()) { liveDraw(cw, ch, time); use(P[LiveP], cw, ch); liveBoxes(); }
            glActiveTexture(GL_TEXTURE0);
        }
        if (hazes) {   // where hot air bends the light, a quarter as fine as the picture
            const int hw = (w + 3) / 4, hh = (h + 3) / 4;
            if (haze_.w != hw || haze_.h != hh) {
                if (haze_.w) { glDeleteTextures(1, &haze_.t); glDeleteFramebuffers(1, &haze_.fb); }
                haze_.w = hw; haze_.h = hh; haze_.t = texture(hw, hh, GL_RGBA16F, GL_RGBA, GL_HALF_FLOAT, GL_LINEAR); haze_.fb = aim({haze_.t});
            }
            glBindFramebuffer(GL_FRAMEBUFFER, haze_.fb); glViewport(0, 0, hw, hh); glDisable(GL_SCISSOR_TEST); glClear(GL_COLOR_BUFFER_BIT); glEnable(GL_SCISSOR_TEST);
            const auto part = cut(hw, hh, 0); glScissor(part[0], part[1], part[2] - part[0], part[3] - part[1]);
            const Program& q = P[HazeP]; glUseProgram(q.id); glBlendFunc(GL_ONE, GL_ONE);
            glUniformMatrix4fv(q["uMat"], 1, GL_FALSE, pv.m); glUniform3f(q["uEye"], s.eye.x, s.eye.y, s.eye.z); glUniform3f(q["uS"], side.x, side.y, side.z); glUniform3f(q["uU"], up.x, up.y, up.z);
            glUniform1i(q["uNoise"], 3); glUniform1f(q["uTime"], time); glUniform4fv(q["uBall[0]"], hazes * 2, &haze[0].x);
            glBindVertexArray(empty_); glDrawArraysInstanced(GL_TRIANGLE_STRIP, 0, 4, hazes);
        }
        glDisable(GL_BLEND);

        if (!direct) {
            glBindFramebuffer(GL_FRAMEBUFFER, tgt_.fb2); glViewport(0, 0, w, h);
        }
        // the glare of what is hotter than the picture can show reaches past the fire itself: the field needs its coarse levels
        float glare = 0;
        for (int i = 0; i < clouds; ++i) glare = std::max(glare, x.boxes[size_t(i) * size_t(d3fire::kBoxFloats) + 19]);
        for (int i = 0; i < shocks; ++i) glare = std::max(glare, x.shocks[size_t(i) * size_t(d3fire::kShockFloats) + 11]);
        if (films || !live.empty()) glare = std::max(glare, 0.3f);
        if (direct || !L.shock) glare = 0;
        if (glare > 0) {
            glActiveTexture(GL_TEXTURE5); glBindTexture(GL_TEXTURE_2D, hot_.t); glGenerateMipmap(GL_TEXTURE_2D); if (films || !live.empty()) { glBindTexture(GL_TEXTURE_2D, cardField_.t); glGenerateMipmap(GL_TEXTURE_2D); } glActiveTexture(GL_TEXTURE0);
            if (x.weather[6] > 0.3f) { x0 = y0 = -1; x1 = y1 = 1; }   // in the dark it is seen all over the picture
            x0 = std::max(-1.0f, x0 - 0.3f); x1 = std::min(1.0f, x1 + 0.3f); y0 = std::max(-1.0f, y0 - 0.4f); y1 = std::min(1.0f, y1 + 0.4f);
        }
        const auto all = cut(w, h, 0);
        glScissor(all[0], all[1], all[2] - all[0], all[3] - all[1]);
        if (!direct) {
            const Program& u = P[HotUpP];
            glUseProgram(u.id);
            glActiveTexture(GL_TEXTURE4); glBindTexture(GL_TEXTURE_2D, tgt_.color);
            glActiveTexture(GL_TEXTURE5); glBindTexture(GL_TEXTURE_2D, hot_.t);
            glActiveTexture(GL_TEXTURE0);
            glUniform1i(u["uPic"], 4); glUniform1i(u["uHot"], 5); glUniform1f(u["uGlare"], glare > 0 ? live.empty() ? 1.0f : 0.12f + 0.88f * x.weather[6] : 0.0f);   // by day a camera is set darker: the light in its lens is not seen
            glUniform1i(u["uDepth"], 1); glUniform1i(u["uNoise"], 3);
            glUniform4f(u["uLens"], kNear, kFar, 1.0f / float(w), 1.0f / float(h));
            glUniform3f(u["uEye"], s.eye.x, s.eye.y, s.eye.z); glUniform3f(u["uF"], f.x, f.y, f.z);
            glUniform3f(u["uS"], side.x * t * aspect, side.y * t * aspect, side.z * t * aspect); glUniform3f(u["uU"], up.x * t, up.y * t, up.z * t);
            float at4[16] = {}, wave[16] = {}, fog[16] = {};
            for (int i = 0; i < shocks; ++i) {
                const float* p = &x.shocks[size_t(i) * size_t(d3fire::kShockFloats)];
                for (int j = 0; j < 4; ++j) at4[i * 4 + j] = p[j];
                wave[i * 4] = std::max(p[6], 0.05f); wave[i * 4 + 1] = p[7]; wave[i * 4 + 2] = 0.11f;   // how strongly it is shown: by taste
                wave[i * 4 + 3] = p[11]; fog[i * 4] = p[8]; fog[i * 4 + 1] = p[9]; fog[i * 4 + 2] = p[10];
            }
            glUniform1i(u["uShocks"], shocks);
            if (shocks) { glUniform4fv(u["uShock[0]"], shocks, at4); glUniform4fv(u["uWave[0]"], shocks, wave); glUniform4fv(u["uFog[0]"], shocks, fog); }
            glUniform1f(u["uHazy"], hazes ? d3fire::kHazeLooks : 0.0f); glUniform1i(u["uHaze"], 7); glUniform2f(u["uMirage"], mirage, time);
            glActiveTexture(GL_TEXTURE7); glBindTexture(GL_TEXTURE_2D, hazes ? haze_.t : hot_.t);
            glActiveTexture(GL_TEXTURE6); glBindTexture(GL_TEXTURE_2D, films || !live.empty() ? cardField_.t : hot_.t); glActiveTexture(GL_TEXTURE0);
            glUniform1i(u["uCards"], 6); glUniform2i(u["uCardsAt"], films || !live.empty() ? ahead ? 1 : 2 : 0, L.divide / kc);
            glActiveTexture(GL_TEXTURE8); glBindTexture(GL_TEXTURE_2D, live.empty() ? hot_.t : thin_.t); glActiveTexture(GL_TEXTURE0); glUniform1i(u["uThin"], 8);
            glUniform1f(u["uThinFar"], live.empty() || !bends ? 0.0f : live.back().far);
            glBindVertexArray(empty_); glDrawArrays(GL_TRIANGLES, 0, 3);
            glActiveTexture(GL_TEXTURE7); glBindTexture(GL_TEXTURE_2D, 0); glActiveTexture(GL_TEXTURE6); glBindTexture(GL_TEXTURE_2D, 0); glActiveTexture(GL_TEXTURE0);
        }
        glDisable(GL_SCISSOR_TEST);
        glBindFramebuffer(GL_READ_FRAMEBUFFER, tgt_.fb2); glBindFramebuffer(GL_DRAW_FRAMEBUFFER, tgt_.fb);
        const auto r = direct ? box : all;
        glBlitFramebuffer(r[0], r[1], r[2], r[3], r[0], r[1], r[2], r[3], GL_COLOR_BUFFER_BIT, GL_NEAREST);
    }
    glBindFramebuffer(GL_FRAMEBUFFER, tgt_.fb); glViewport(0, 0, w, h);

    if (embers) {   // sparks are too small for the coarse field
        const Program& p = P[SparkP];
        glUseProgram(p.id);
        const int each = std::min(600, L.sparks / embers);
        glUniformMatrix4fv(p["uMat"], 1, GL_FALSE, pv.m); glUniform3f(p["uEye"], s.eye.x, s.eye.y, s.eye.z);
        glUniform3f(p["uWind"], x.weather[0], x.weather[1], x.weather[2]); glUniform1f(p["uPx"], float(h) / (2 * t)); glUniform2f(p["uRes"], float(w) / 2, float(h) / 2);
        { const V3 e = dustColour(clouds ? x.boxes[7] : 0.5f, x.weather[5]); glUniform3f(p["uSoil"], e.x, e.y, e.z); }
        glUniform1i(p["uEach"], each); glUniform1i(p["uBB"], 2);
        const int puffs = int(x.puffs.size() / size_t(d3fire::kPuffFloats));
        // the parcels that hide most, by what they take out of the light times how large they look
        float veil[32 * 4], thick[32];
        std::vector<std::pair<float, int>>& v = veils_;
        v.clear();
        for (int i = 0; i < puffs; ++i) {
            const float* q = &x.puffs[size_t(i) * size_t(d3fire::kPuffFloats)];
            const V3 d{q[0] - s.eye.x, q[1] - s.eye.y, q[2] - s.eye.z};
            const float k = q[8] * q[14] * 0.8f, score = k * q[3] * q[3] * q[3] / (dot(d, d) + 1);
            if (q[3] > 0 && score > 0) v.push_back({-score, i});
        }
        const int veils = std::min(int(v.size()), 32);
        std::partial_sort(v.begin(), v.begin() + veils, v.end());
        for (int i = 0; i < veils; ++i) {
            const float* q = &x.puffs[size_t(v[size_t(i)].second) * size_t(d3fire::kPuffFloats)];
            veil[i * 4] = q[0] + q[4] * back; veil[i * 4 + 1] = q[1] + q[5] * back; veil[i * 4 + 2] = q[2] + q[6] * back;
            veil[i * 4 + 3] = q[3] * (q[13] > 1.5f ? 0.75f : 0.95f); thick[i] = q[8] * q[14] * 0.8f;
        }
        glUniform1i(p["uVeils"], veils);
        if (veils) { glUniform4fv(p["uVeil[0]"], veils, veil); glUniform1fv(p["uVeilK[0]"], veils, thick); }
        // where glass wrote depths of its own, the sparks are tested here against what is solid
        glUniform3f(p["uOwn"], 1.0f / float(w), 1.0f / float(h), own ? 1.0f : 0.0f); glUniform1i(p["uDepth"], own ? 1 : 2);   // never the depths that are attached here
        glBindVertexArray(sparkVao_); glBindBuffer(GL_ARRAY_BUFFER, sparkVb_); glBufferData(GL_ARRAY_BUFFER, embers * 32, x.embers.data(), GL_STREAM_DRAW);
        for (GLuint a = 0; a < 2; ++a) glVertexAttribDivisor(a, GLuint(each));
        if (!own) glEnable(GL_DEPTH_TEST);
        glEnable(GL_BLEND); glBlendFuncSeparate(GL_ONE, GL_ONE_MINUS_SRC_ALPHA, GL_ZERO, GL_ONE);   // sparks have no alpha and add
        glDrawArraysInstanced(GL_TRIANGLE_STRIP, 0, 4, GLsizei(embers * each));
        glDisable(GL_BLEND);
    }
    glDepthMask(GL_TRUE); glEnable(GL_DEPTH_TEST); glEnable(GL_CULL_FACE); glBlendFunc(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA);
    (void)sun;
}

void GlRenderer::hud(const Hud& h, int w, int ht) {
    if (h.v.empty()) return;
    glUseProgram(P[HudP].id); glUniform2f(P[HudP]["uWin"], float(w), float(ht)); glUniform1i(P[HudP]["uAtlas"], 0);
    glActiveTexture(GL_TEXTURE0); glBindTexture(GL_TEXTURE_2D, atlas_);
    glBindVertexArray(hudVao_); glBindBuffer(GL_ARRAY_BUFFER, hudVb_);
    glBufferData(GL_ARRAY_BUFFER, GLsizeiptr(h.v.size() * sizeof(HudVertex)), h.v.data(), GL_STREAM_DRAW);
    glEnable(GL_BLEND); glBlendFuncSeparate(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA, GL_ONE, GL_ONE);
    glDrawArrays(GL_TRIANGLES, 0, GLsizei(h.v.size()));
    glDisable(GL_BLEND);
}

}  // namespace

std::unique_ptr<Renderer> makeGlRenderer() { return std::make_unique<GlRenderer>(); }

}  // namespace app
