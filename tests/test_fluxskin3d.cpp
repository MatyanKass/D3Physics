// Flux and meshes: skins without an inside. No light through or around thin walls whatever they are made of and wherever
// they stand between the cells; shadows of bent meshes against rays; clear skins against Beer-Lambert for the sun and,
// integrated over the opening, for the sky; sound through a wall built as a mesh.
#include <cinttypes>
#include <cmath>
#include <vector>

#include "check.h"
#include "d3/core/jobs.h"
#include "d3/physics/d3/flux.h"

using namespace d3;
using namespace d3::phys::dim3;

static uint64_t g_state = 88172645463325252ull;
static float rnd() { g_state ^= g_state << 13; g_state ^= g_state >> 7; g_state ^= g_state << 17; return float(g_state >> 40) * (1.0f / 16777216.0f); }

enum Kind { kBox, kMesh, kSkin, kSkinTurned };
static BodyDef still(int material) { BodyDef b; b.type = BodyType::Static; b.material = uint8_t(material); return b; }
static void slab(World& w, Vec3 lo, Vec3 hi, Kind kind, int material) {
    BodyDef b = still(material);
    if (kind == kBox) { b.position = (lo + hi) * 0.5f; w.addBox(b, (hi - lo) * 0.5f); return; }
    Vec3 v[8];
    for (int i = 0; i < 8; ++i) v[i] = {i & 1 ? hi.x : lo.x, i & 2 ? hi.y : lo.y, i & 4 ? hi.z : lo.z};
    const uint32_t t[36] = {0, 2, 1, 1, 2, 3, 4, 5, 6, 5, 7, 6, 0, 1, 4, 1, 5, 4, 2, 6, 3, 3, 6, 7, 0, 4, 2, 2, 4, 6, 1, 3, 5, 3, 7, 5};
    w.addMesh(b, buildMesh(v, 8, t, 12));
}
// One layer of triangles: corner, two edges.
static void skin(World& w, Vec3 o, Vec3 a, Vec3 b, bool turned, int material) {
    const Vec3 v[4] = {o, o + a, o + b, o + a + b};
    const uint32_t t[6] = {0, 1, 2, 2, 1, 3}, r[6] = {0, 2, 1, 2, 3, 1};
    w.addMesh(still(material), buildMesh(v, 4, turned ? r : t, 2));
}
static FluxMaterial grey(float albedo) { FluxMaterial m; m.albedo = {albedo, albedo, albedo, 0.1f}; return m; }
static float green(uint32_t p) { return float((p >> 9) & 511) * std::ldexp(1.0f, int(p >> 27) - 24); }

int main() {
    // 1. A dark room beside a bright one: X x 1.5 x 1.5 m, a divider at x = 1.5 + part of a cell. The darkest side must stay
    //    below 1 % of what the lit side has, in every cell of the field, at every point of its walls next to the divider.
    {
        const char* names[] = {"box of 2 cm", "mesh of 2 cm", "one skin", "one skin, turned"};
        for (const Kind kind : {kBox, kMesh, kSkin, kSkinTurned}) for (const float h : {0.0625f, 0.125f, 0.25f, 0.5f}) {
            double lit = 1e30, cells = 0, asked = 0, direct = 0;
            for (int k = 0; k < 5; ++k) {
                World w; Flux f;
                const float x = 1.5f + h * (float(k) * 0.23f), t = 0.2f, X = 3, Y = 1.5f, Z = 1.5f;
                f.params.levels = 2; f.params.ratio = 2; f.params.cells = 32; f.params.cellSize = h;
                f.setMaterial(1, grey(0.7f));
                const Kind walls = kind == kBox ? kBox : kMesh;
                slab(w, {-t, -t, -t}, {X + t, 0, Z + t}, walls, 1); slab(w, {-t, Y, -t}, {X + t, Y + t, Z + t}, walls, 1);
                slab(w, {-t, 0, -t}, {0, Y, Z + t}, walls, 1); slab(w, {X, 0, -t}, {X + t, Y, Z + t}, walls, 1);
                slab(w, {0, 0, -t}, {X, Y, 0}, walls, 1); slab(w, {0, 0, Z}, {X, Y, Z + t}, walls, 1);
                if (kind < kSkin) slab(w, {x, 0, 0}, {x + 0.02f, Y, Z}, kind, 1); else skin(w, {x, 0, 0}, {0, Y, 0}, {0, 0, Z}, kind == kSkinTurned, 1);
                LampDef l; l.position = {0.75, 1.3, 0.75}; l.intensity = {0.5f, 0.5f, 0.5f, 0};
                f.addLamp(l);
                f.settle(w, {double(X) * 0.5, 0.7, 0.75}, 4);
                const FluxTextureInfo i = f.textureInfo();
                std::vector<uint32_t> px(size_t(i.width) * size_t(i.height) * size_t(i.depth));
                f.fillTexture(0, px.data());
                const Vec3 o = toVec3(f.origin());
                for (int q = 0; q < 32 * 32 * 32; ++q) {
                    const int c[3] = {q % 32, q / 32 % 32, q / 1024};
                    const Vec3 p = o + Vec3{float(c[0]) + 0.5f, float(c[1]) + 0.5f, float(c[2]) + 0.5f} * h;
                    if (p.x < x + 0.02f || p.x > X || p.y < 0 || p.y > Y || p.z < 0 || p.z > Z) continue;
                    for (int s = 0; s < 6; ++s) cells = std::fmax(cells, double(green(px[size_t(s / 2 * 32 + c[0]) + size_t(i.width) * (size_t((s & 1) * 32 + c[1]) + size_t(i.height) * size_t(c[2]))])));
                }
                lit = std::fmin(lit, double(f.irradiance({double(x) - 0.03, 0, 0.75}, {0, 1, 0}).g));
                for (int j = 0; j < 600; ++j) {
                    const float a = rnd(), b = rnd(), d = 0.0205f + 0.3f * a * a;
                    const DVec3 floor{double(x + d), 0, double(Z * b)}, side{double(x + d), double(Y * b), 0}, top{double(x + d), double(Y), double(Z * b)};
                    direct = std::fmax(direct, double(f.direct(floor, {0, 1, 0}).g + f.direct(side, {0, 0, 1}).g));
                    if (j % 6 == 0) asked = std::fmax(asked, double(f.indirect(floor, {0, 1, 0}).g + f.indirect(side, {0, 0, 1}).g + f.indirect(top, {0, -1, 0}).g + f.indirect({double(x + 0.021f), double(Y * a), double(Z * b)}, {1, 0, 0}).g));
                }
            }
            CHECK(lit > 0.02 && cells < 0.01 * lit && asked < 0.01 * lit && direct == 0, "%s, cells of %g m: lit side %.4f W/m^2, dark side: cells up to %.6f, asked %.6f, direct %.6f", names[kind], h, lit, cells, asked, direct);
        }
    }
    // 1b. The same rooms turned any way: walls slanted to the cells, levels 2 and 4 times coarser that begin inside of the room.
    for (const Kind kind : {kBox, kMesh, kSkin}) for (const float h : {0.0625f, 0.25f}) {
        double lit = 1e30, dark = 0, direct = 0;
        for (int k = 0; k < 6; ++k) {
            const Quat turn = k < 3 ? axisAngle({0, 1, 0}, 0.2f + 0.31f * float(k)) : axisAngle(normalize(Vec3{0.4f, 1, 0.3f * float(k + 2)}), 0.5f * float(k + 2));
            const auto at = [&](Vec3 p) { const Vec3 q = rotate(turn, p); return DVec3{double(q.x), double(q.y), double(q.z)}; };
            World w; Flux f;
            f.params.levels = 2; f.params.ratio = k & 1 ? 2 : 4; f.params.cells = 32; f.params.cellSize = h;
            f.setMaterial(1, grey(0.7f));
            const float x = 1.5f, t = 0.2f, X = 3, Y = 1.5f, Z = 1.5f;
            const Vec3 parts[7][2] = {{{-t, -t, -t}, {X + t, 0, Z + t}}, {{-t, Y, -t}, {X + t, Y + t, Z + t}}, {{-t, 0, -t}, {0, Y, Z + t}}, {{X, 0, -t}, {X + t, Y, Z + t}}, {{0, 0, -t}, {X, Y, 0}}, {{0, 0, Z}, {X, Y, Z + t}}, {{x, 0, 0}, {x + 0.02f, Y, Z}}};
            for (int i = 0; i < (kind == kSkin ? 6 : 7); ++i) slab(w, parts[i][0], parts[i][1], kind == kBox ? kBox : kMesh, 1);
            if (kind == kSkin) skin(w, {x, 0, 0}, {0, Y, 0}, {0, 0, Z}, false, 1);
            for (int i = 0; i < w.bodyCount(); ++i) w.setTransform(i, at(toVec3(w.worldPosition(i))), turn);
            LampDef l; l.position = at({0.75f, 1.3f, 0.75f}); l.intensity = {0.5f, 0.5f, 0.5f, 0};
            f.addLamp(l);
            f.settle(w, at({1.5f, 0.7f, 0.75f}), 4);
            lit = std::fmin(lit, double(f.irradiance(at({x - 0.3f, 0, 0.75f}), rotate(turn, {0, 1, 0})).g));
            for (int i = 0; i < 1500; ++i) {
                const float a = rnd(), y = 0.001f + 1.498f * rnd(), z = 0.001f + 1.498f * rnd(), d = 0.0205f + 0.5f * a * a * a;
                const Vec3 p[4] = {{x + d, 0, z}, {x + d, y, 0}, {x + d, Y, z}, {x + 0.0205f, y, z}}, n[4] = {{0, 1, 0}, {0, 0, 1}, {0, -1, 0}, {1, 0, 0}};
                direct = std::fmax(direct, double(f.direct(at(p[i & 3]), rotate(turn, n[i & 3])).g));
                dark = std::fmax(dark, double(f.indirect(at(p[i & 3]), rotate(turn, n[i & 3])).g));
            }
        }
        CHECK(lit > 0.5 && dark < 0.002 * lit && direct == 0, "turned rooms %d, cells of %g m: lit side %.3f W/m^2, dark side up to %.6f, direct %.6f", int(kind), h, lit, dark, direct);
    }
    // 2. A ball of triangles over a bumpy field, sun and lamp: every point against rays. Bent skins do not shade themselves.
    {
        World w; Flux f;
        f.params.levels = 1; f.params.cells = 32; f.params.cellSize = 0.5f; f.params.sunTable = 256; f.params.lampTable = 128;
        std::vector<float> heights(33 * 33);
        for (int z = 0; z < 33; ++z) for (int x = 0; x < 33; ++x) heights[size_t(z * 33 + x)] = 0.25f * std::sin(0.9f * float(x)) * std::cos(0.7f * float(z));
        const auto field = makeHeightField(33, 33, 0.5f, heights);
        w.addHeightField(still(1), field);
        std::vector<Vec3> v;
        std::vector<uint32_t> t;
        const int N = 24, M = 12;
        for (int j = 0; j <= M; ++j) for (int i = 0; i < N; ++i) {
            const float a = 6.2831853f * float(i) / float(N), b = 3.14159265f * float(j) / float(M);
            v.push_back({std::sin(b) * std::cos(a), std::cos(b), std::sin(b) * std::sin(a)});
        }
        for (int j = 0; j < M; ++j) for (int i = 0; i < N; ++i) {
            const uint32_t a = uint32_t(j * N + i), b = uint32_t(j * N + (i + 1) % N), c = a + uint32_t(N), d = b + uint32_t(N);
            for (const uint32_t q : {a, b, c, b, d, c}) t.push_back(q);
        }
        BodyDef b = still(1); b.position = {0.3, 1.6, -0.2};
        w.addMesh(b, buildMesh(v.data(), int(v.size()), t.data(), int(t.size() / 3)));
        for (int pass = 0; pass < 2; ++pass) {
            FluxSun s; s.direction = normalize(Vec3{0.5f, -1, 0.25f}); s.irradiance = {100, 100, 100, 0};
            LampDef l; l.position = {-1.5, 4, -1}; l.intensity = {100, 100, 100, 0}; l.range = 50;
            if (pass) { f.setSun({}); f.addLamp(l); } else f.setSun(s);
            f.settle(w, {0, 0, 0}, 1);
            int wrong = 0, dark = 0, count = 0;
            for (int i = 0; i < 8000; ++i) {
                const float x = rnd(), z = rnd();
                const RayHit h = w.raycast({double(x * 10 - 5), i & 1 ? 5.0 : 0.55, double(z * 10 - 5)}, {0, -6, 0});
                if (!h.hit) continue;
                const DVec3 p{double(x * 10 - 5), (i & 1 ? 5.0 : 0.55) - 6 * double(h.fraction), double(z * 10 - 5)}, from = moved(p, h.normal * 2e-3f);
                const Vec3 way = pass ? between(from, l.position) : s.direction * -20.0f;
                if (dot(h.normal, way) < 0.05f * length(way)) continue;
                const bool shadow = w.raycast(from, way).hit;
                const float r2 = lengthSq(way), full = pass ? 100 * dot(h.normal, way) / (r2 * std::sqrt(r2)) : 100 * -dot(h.normal, s.direction);
                const float got = f.direct(p, h.normal).g / full;
                ++count; dark += shadow;
                wrong += std::fabs(got - (shadow ? 0.0f : 1.0f)) > 0.02f;
            }
            CHECK(count > 5000 && dark > 200 && wrong <= count / 500, "bent meshes under the %s: %d of %d points wrong, %d dark", pass ? "lamp" : "sun", wrong, count, dark);
        }
    }
    // 3. A sheet of cloth and a pane over a black box, open skin and closed plate: the sun behind it by Beer-Lambert, the sky by the
    //    same law integrated over the opening. The nominal thickness counts, once for the open skin, half per side for the closed plate.
    for (int pass = 0; pass < 4; ++pass) {
        World w; Flux f;
        const bool closed = pass & 1, glass = pass & 2;
        f.params.levels = 1; f.params.cells = 32; f.params.cellSize = 0.125f; f.params.settleCycles = 1000;
        f.setMaterial(1, grey(0));
        FluxMaterial m; m.clear = true; m.ior = glass ? 1.5f : 1.0f; m.wallThickness = 0.005f; m.absorption = {200, 100, 0, 0};
        f.setMaterial(2, m);
        const float A = 1, H = 1.5f, t = 0.2f;  // the box: 2 A x H x 2 A
        slab(w, {-A - t, -t, -A - t}, {A + t, 0, A + t}, kBox, 1);
        slab(w, {-A - t, 0, -A - t}, {-A, H, A + t}, kBox, 1); slab(w, {A, 0, -A - t}, {A + t, H, A + t}, kBox, 1);
        slab(w, {-A, 0, -A - t}, {A, H, -A}, kBox, 1); slab(w, {-A, 0, A}, {A, H, A + t}, kBox, 1);
        if (closed) slab(w, {-A - t, H, -A - t}, {A + t, H + 0.002f, A + t}, kMesh, 2); else skin(w, {-A - t, H, -A - t}, {2 * (A + t), 0, 0}, {0, 0, 2 * (A + t)}, false, 2);
        FluxSun s; s.direction = normalize(Vec3{0.2f, -1, 0.1f}); s.irradiance = {100, 100, 100, 0};
        FluxSky k; k.zenith = k.horizon = k.ground = {10, 10, 10, 0};
        f.setSun(s); f.setSky(k);
        f.settle(w, {0, 0.75, 0}, 48);
        const auto pass1 = [&](double c, double a) {  // through both surfaces and the bent way
            const double n = double(m.ior), ct = std::sqrt(1 - (1 - c * c) / (n * n)), rs = (c - n * ct) / (c + n * ct), rp = (n * c - ct) / (n * c + ct), R = 0.5 * (rs * rs + rp * rp);
            return (1 - R) / (1 + R) * std::exp(-a * 0.005 / ct);
        };
        const Radiant sun = f.direct({0.05, 0, 0.03}, {0, 1, 0}), exact = f.transmission({0.05, 0.001, 0.03}, moved({0.05, 0.001, 0.03}, s.direction * -3.0f)), sky = f.indirect({0.05, 0, 0.03}, {0, 1, 0});
        const double c = -double(s.direction.y);
        double want[3] = {};
        const double y = double(H) - 0.0625;  // answers hold for half a cell above the floor
        for (int i = 0; i < 200; ++i) for (int j = 0; j < 200; ++j) {
            const double x = (i + 0.5) * 0.01 - 1.05, z = (j + 0.5) * 0.01 - 1.03, r2 = x * x + z * z + y * y, co = y / std::sqrt(r2);
            for (int q = 0; q < 3; ++q) want[q] += 10 * co * co / r2 * 1e-4 * pass1(co, q == 0 ? 200 : (q == 1 ? 100 : 0));
        }
        const double r = pass1(c, 200), g = pass1(c, 100), tol = closed && glass ? 0.01 : 0.004;  // one surface after the other: light between them is lost
        CHECK(std::fabs(double(sun.r) / (100 * c) - r) < tol + 0.004 && std::fabs(double(sun.g) / (100 * c) - g) < tol + 0.004, "sun through %s %s: %.4f %.4f, formula %.4f %.4f", closed ? "a closed" : "an open", glass ? "pane" : "cloth", double(sun.r) / (100 * c), double(sun.g) / (100 * c), r, g);
        CHECK(std::fabs(double(exact.r) - r) < tol && std::fabs(double(exact.g) - g) < tol, "the same by the exact line: %.4f %.4f", double(exact.r), double(exact.g));
        CHECK(std::fabs(double(sky.r) / want[0] - 1) < 0.03 && std::fabs(double(sky.g) / want[1] - 1) < 0.03 && std::fabs(double(sky.b) / want[2] - 1) < 0.03, "sky through it: %.3f %.3f %.3f W/m^2, integral %.3f %.3f %.3f", double(sky.r), double(sky.g), double(sky.b), want[0], want[1], want[2]);
    }
    // 4. Sound and gamma rays through a wall of 20 cm: a box and the same wall as a mesh.
    {
        float loss[2][3] = {};
        for (int pass = 0; pass < 2; ++pass) {
            World w; Flux f;
            f.params.levels = 1; f.params.cells = 32; f.params.cellSize = 0.5f;
            FluxMaterial m = grey(0.5f); m.gamma = 10; m.wallThickness = 0.05f;
            f.setMaterial(1, m);
            slab(w, {1, -4, -4}, {1.2f, 4, 4}, pass ? kMesh : kBox, 1);
            GammaSource g; g.doseRate = 1; g.position = {0, 0, 0}; g.buildup = false;
            f.addGammaSource(g);
            f.setListener({0, 0, 0});
            f.settle(w, {0, 0, 0}, 4);
            const SoundPath p = f.soundPath({3, 0.1, 0.2});
            loss[pass][0] = f.doseRate({3, 0, 0}); loss[pass][1] = p.direct[2]; loss[pass][2] = p.reverb[2];
        }
        const float want = std::exp(-2.0f) / 9;
        CHECK(std::fabs(loss[0][0] / want - 1) < 1e-3f && std::fabs(loss[1][0] / want - 1) < 1e-3f, "gamma through box and mesh: %g %g, formula %g", loss[0][0], loss[1][0], want);
        CHECK(loss[0][1] > 0 && std::fabs(loss[1][1] / loss[0][1] - 1) < 1e-3f, "sound straight through box and mesh: %g %g", loss[0][1], loss[1][1]);
        CHECK(std::fabs(loss[1][2] - loss[0][2]) <= 0.1f * loss[0][2], "reverberation behind box and mesh: %g %g", loss[0][2], loss[1][2]);
    }
    // 5. The places of surfaces in the texture against rays between the middles of cells, on both levels, one and four threads:
    //    a turned box, thin walls as box, mesh and skin, a clear pane, a ball. Rays see a mesh from one side: cast both ways.
    {
        World w; Flux f; Jobs jobs(4);
        f.params.levels = 2; f.params.ratio = 2; f.params.cells = 32; f.params.cellSize = 0.25f;
        FluxMaterial glass; glass.clear = true; f.setMaterial(2, glass);
        BodyDef b = still(1); b.position = {1.03, 0.4, -0.7}; b.rotation = axisAngle(normalize(Vec3{0.3f, 1, 0.2f}), 0.5f);
        w.addBox(b, {0.9f, 0.6f, 0.45f});
        const BodyDef box = b;
        b = still(1); b.position = {-1.1, 1.2, 1.3}; w.addSphere(b, 0.8f);
        slab(w, {-2.61f, -2, -2}, {-2.6f, 2, 2}, kBox, 1); slab(w, {2.53f, -2, -2}, {2.54f, 2, 2}, kMesh, 1);
        skin(w, {-2, -1.47f, -2}, {4, 0.3f, 0.1f}, {0.2f, 0.2f, 4}, false, 1); skin(w, {-2, 2.2f, -2}, {4, 0.3f, 0.1f}, {0.2f, 0.2f, 4}, true, 1);
        slab(w, {-2, -1.2f, 2.3f}, {2, 1.5f, 2.31f}, kBox, 2);
        f.settle(w, {0, 0, 0}, 1);
        const FluxTextureInfo i = f.textureInfo(true), plain = f.textureInfo();
        CHECK(i.walls && !plain.walls && i.depth == 32 * 3 && plain.depth == 32 * 2 && i.width == 96 && i.height == 64, "size %d x %d x %d", i.width, i.height, i.depth);
        std::vector<uint32_t> px(size_t(i.width) * size_t(i.height) * size_t(i.depth), 7u), four = px, light = px;
        for (int l = 0; l < 2; ++l) { f.fillTexture(l, px.data(), true); f.fillTexture(l, light.data()); }
        f.setJobs(&jobs);
        for (int l = 0; l < 2; ++l) f.fillTexture(l, four.data(), true);
        f.setJobs(nullptr);
        const size_t slices = size_t(i.width) * size_t(i.height) * 64;
        CHECK(px == four && std::equal(px.begin(), px.begin() + std::ptrdiff_t(slices), light.begin()) && light[slices] == 7u, "threads or the light itself changed");
        int walls = 0, none = 0, within = 0, wrong = 0;
        float worst = 0;
        for (int l = 0; l < 2; ++l) for (int q = 0; q < 32 * 32 * 32; ++q) {
            const int c[3] = {q % 32, q / 32 % 32, q / 1024};
            const uint32_t v = px[size_t(l * 32 + c[0]) + size_t(i.width) * (size_t(c[1]) + size_t(i.height) * size_t(64 + c[2]))];
            const float h = i.level[l].cell;
            const DVec3 o = f.origin(), p{o.x + double(i.level[l].corner[0] + (float(c[0]) + 0.5f) * h), o.y + double(i.level[l].corner[1] + (float(c[1]) + 0.5f) * h), o.z + double(i.level[l].corner[2] + (float(c[2]) + 0.5f) * h)};
            wrong += v >> 27 != 20;
            const Vec3 in = invRotate(box.rotation, between(box.position, p)), ball{float(p.x + 1.1), float(p.y - 1.2), float(p.z - 1.3)};
            const bool inside = (std::fabs(in.x) < 0.9f && std::fabs(in.y) < 0.6f && std::fabs(in.z) < 0.45f) || dot(ball, ball) < 0.64f;
            for (int s = 0; s < 6; ++s) {
                const int a = s >> 1, m = int(v >> (9 * a)) & 511, got = s & 1 ? m / 22 : m % 22, to = c[a] + (s & 1 ? -1 : 1);
                if (to < 0 || to > 31) { wrong += got != 21; continue; }
                Vec3 d;
                setAt(d, a, s & 1 ? -h : h);
                const RayHit there = w.raycast(p, d);
                const std::vector<RayHit> back = w.raycastAll({p.x + double(d.x), p.y + double(d.y), p.z + double(d.z)}, -d);
                float way = there.hit ? there.fraction : 2;
                if (inside) { way = back.empty() ? 1 : 1 - back[0].fraction; ++within; }  // the way out
                else for (const RayHit& r : back) if (r.fraction > 0) way = std::fmin(way, 1 - r.fraction);
                if (way > 1) { none += got == 21; wrong += got != 21; continue; }
                ++walls;
                if (got == 21) { ++wrong; continue; }
                worst = std::fmax(worst, std::fabs(float(got) * 0.05f - way));
            }
        }
        CHECK(wrong == 0 && worst < 0.03f && walls > 5000 && none > 50000 && within > 1000, "places of surfaces: %d wrong, off by at most %.3f of a cell; %d surfaces, %d from inside, %d without", wrong, worst, walls, within, none);
        Flux empty;
        std::vector<uint32_t> small(size_t(3 * 64) * size_t(2 * 64) * size_t(4 * 64), 7u);
        empty.fillTexture(0, small.data(), true); empty.fillTexture(-1, small.data(), true); empty.fillTexture(9, small.data(), true); empty.fillTexture(0, nullptr, true);
    }
    // 6. The same bits on one, two and four threads and on every platform: skins, closed and clear, fixed and moving, while the
    //    levels travel through walls.
    {
        uint64_t hash[3];
        for (int k = 0; k < 3; ++k) {
            World w; Flux f; Jobs jobs(1 << k);
            f.setJobs(&jobs);
            f.params.levels = 2; f.params.ratio = 2; f.params.cells = 32; f.params.cellSize = 0.25f; f.params.budget = 200;
            f.setMaterial(1, grey(0.6f));
            FluxMaterial cloth; cloth.clear = true; cloth.ior = 1; cloth.wallThickness = 0.005f; cloth.absorption = {200, 100, 50, 0}; f.setMaterial(2, cloth);
            slab(w, {-6, -0.2f, -6}, {6, 0, 6}, kMesh, 1); slab(w, {-3, 0, 1.01f}, {3, 2.5f, 1.03f}, kMesh, 1);
            skin(w, {1.13f, 0, -3}, {0, 2.5f, 0}, {0.3f, 0, 4}, false, 1); skin(w, {-3, 2.5f, -3}, {6, 0, 0}, {0, 0.1f, 4}, true, 2);
            const Vec3 v[4] = {{-0.5f, 0, 0}, {0.5f, 0, 0}, {-0.5f, 1, 0.1f}, {0.5f, 1, 0.1f}};
            const uint32_t t[6] = {0, 1, 2, 2, 1, 3};
            BodyDef b; b.type = BodyType::Kinematic; b.material = 1;
            const int door = w.addMesh(b, buildMesh(v, 4, t, 2));
            FluxSun s; s.direction = normalize(Vec3{0.4f, -1, 0.3f}); s.irradiance = {100, 90, 80, 300}; f.setSun(s);
            FluxSky y; y.zenith = {10, 15, 25, 0}; y.horizon = {15, 16, 18, 0}; y.ground = {5, 5, 5, 0}; f.setSky(y);
            LampDef l; l.position = {-1, 2, -1}; l.intensity = {5, 4, 3, 1}; f.addLamp(l);
            for (int i = 0; i < 80; ++i) {
                w.setTransform(door, {-1.0 + 0.02 * i, 0.1, 0.02 * i}, axisAngle({0, 1, 0}, 0.04f * float(i)));
                f.update(w, {-1.5 + 0.03 * i, 1, -1.0 + 0.02 * i});
            }
            uint64_t x = f.stateHash();
            const FluxTextureInfo i = f.textureInfo(true);
            std::vector<uint32_t> px(size_t(i.width) * size_t(i.height) * size_t(i.depth));
            for (int q = 0; q < 2; ++q) f.fillTexture(q, px.data(), true);
            for (const uint32_t p : px) x = (x ^ p) * 1099511628211ull;
            hash[k] = x;
        }
        CHECK(hash[0] == hash[1] && hash[0] == hash[2], "threads: %016" PRIx64 " %016" PRIx64 " %016" PRIx64, hash[0], hash[1], hash[2]);
        constexpr uint64_t kGolden = 0xabade6c523c36153ull;
        CHECK(hash[0] == kGolden, "golden hash: %016" PRIx64, hash[0]);
    }
    return finish("flux skins 3D");
}
