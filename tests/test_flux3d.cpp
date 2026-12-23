// Flux, light and heat, against closed formulas: distance and cosine laws, Beer-Lambert, shadow edges,
// white furnace, view factors, energy balance, leaks, thermal equilibrium, dose, the light field for a
// graphics card, sleeping, moving bodies, travel, threads, wrong input.
#include <atomic>
#include <cinttypes>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <new>

#include "check.h"
#include "d3/core/hash.h"
#include "d3/core/jobs.h"
#include "d3/physics/d3/flux.h"

using namespace d3;
using namespace d3::phys::dim3;

static std::atomic<long> g_allocations{0};
void* operator new(size_t n) { ++g_allocations; if (void* p = std::malloc(n ? n : 1)) return p; std::abort(); }
void* operator new(size_t n, const std::nothrow_t&) noexcept { return ::operator new(n); }
void operator delete(void* p) noexcept { std::free(p); }
void operator delete(void* p, size_t) noexcept { std::free(p); }
void operator delete(void* p, const std::nothrow_t&) noexcept { std::free(p); }

static int block(World& w, Vec3 at, Vec3 half, int material, Quat turn = {}, BodyType type = BodyType::Static) {
    BodyDef b; b.type = type; b.position = at; b.rotation = turn; b.material = uint8_t(material);
    return w.addBox(b, half);
}
// The inside is lo..hi; walls of thickness t outside of it. Materials -x +x -y +y -z +z.
static void room(World& w, Vec3 lo, Vec3 hi, float t, const int (&m)[6], Quat turn = {}) {
    const Vec3 c = (lo + hi) * 0.5f, h = (hi - lo) * 0.5f;
    for (int a = 0; a < 3; ++a) for (int s = 0; s < 2; ++s) {
        Vec3 e = h + Vec3{t, t, t}, at;
        setAt(e, a, 0.5f * t);
        setAt(at, a, (s ? 1.0f : -1.0f) * (get(h, a) + 0.5f * t));
        block(w, rotate(turn, c + at), e, m[2 * a + s], turn);
    }
}
static FluxMaterial grey(float albedo, float shine = 0) {
    FluxMaterial m;
    m.albedo = {albedo, albedo, albedo, albedo};
    m.emission = {shine, shine, shine, 0};
    return m;
}
// View factor of a small plate at the origin, looking along +z, of the parallel rectangle x0..x1, y0..y1 at z = d.
static double facing(double x0, double x1, double y0, double y1, double d) {
    auto corner = [&](double a, double b) {
        const double X = a / d, Y = b / d, p = std::sqrt(1 + X * X), q = std::sqrt(1 + Y * Y);
        return (X / p * std::atan(Y / p) + Y / q * std::atan(X / q)) / (2 * 3.14159265358979);
    };
    return corner(x1, y1) - corner(x0, y1) - corner(x1, y0) + corner(x0, y0);
}

static uint64_t g_state = 88172645463325252ull;
static float rnd() { g_state ^= g_state << 13; g_state ^= g_state >> 7; g_state ^= g_state << 17; return float(g_state >> 40) * (1.0f / 16777216.0f); }

// A small town with cars that drive, a torch, coloured glass: everything at once.
struct Town {
    World w;
    Flux f;
    int car[4], torch = -1;
    explicit Town(Jobs* jobs, bool sound) {
        w.params.groundPlane = true;
        f.params.cells = 32; f.params.levels = 2; f.params.cellSize = 0.5f;
        f.params.lampTable = 64; f.params.sunTable = 128;
        f.setJobs(jobs);
        FluxMaterial g; g.clear = true; g.absorption = {5, 200, 200, 200};
        f.setMaterial(1, grey(0.6f)); f.setMaterial(2, grey(0.3f, 20)); f.setMaterial(3, g);
        block(w, {-4, 2, -3}, {1.5f, 2, 2}, 1); block(w, {5, 1.5f, 2}, {1, 1.5f, 3}, 1, axisAngle({0, 1, 0}, 0.4f));
        block(w, {0, 1.5f, -6}, {2, 1.5f, 0.01f}, 3); block(w, {-6, 0.5f, 5}, {0.5f, 0.5f, 0.5f}, 2);
        for (int i = 0; i < 4; ++i) car[i] = block(w, {float(i) * 2 - 3, 0.5f, 3}, {0.9f, 0.45f, 0.45f}, 1, {}, BodyType::Kinematic);
        FluxSun s; s.direction = {0.4f, -0.8f, 0.3f}; s.irradiance = {140, 140, 120, 400};
        FluxSky k; k.zenith = {10, 15, 30, -20}; k.horizon = {25, 25, 30, 0}; k.ground = {5, 5, 5, 0};
        f.setSun(s); f.setSky(k);
        LampDef l; l.type = LampType::Spot; l.body = car[0]; l.position = {1, 0, 0}; l.direction = {1, -0.1f, 0}; l.intensity = {900, 900, 800, 0}; l.range = 20;
        torch = f.addLamp(l);
        if (sound) f.setListener({0, 1.5, 0});
    }
    void run(int steps, int from = 0) {
        for (int i = from; i < from + steps; ++i) {
            for (int c = 0; c < 4; ++c) w.setTransform(car[c], {double(c) * 2 - 3 + 0.02 * double(i % 200), 0.5, 3.0 - double(c)}, axisAngle({0, 1, 0}, 0.01f * float(i % 200)));
            f.update(w, {0.03 * double(i), 1.5, 0});
        }
    }
};

int main() {
    // 1. A lamp in the open: I cos / r^2; the cone of a spot; nothing beyond the range.
    {
        World w; Flux f;
        f.params.levels = 1; f.params.cells = 32;
        LampDef l; l.position = {1, 2, 3}; l.intensity = {10, 20, 30, 40}; l.range = 1000;
        const int id = f.addLamp(l);
        f.settle(w, {0, 0, 0}, 1);
        for (int i = 0; i < 50; ++i) {
            const float x = rnd(), y = rnd(), z = rnd(), a = rnd(), b = rnd(), c = rnd();
            const Vec3 d = Vec3{x - 0.5f, y - 0.5f, z - 0.5f} * 40, n = normalize(Vec3{a - 0.5f, b - 0.5f, c - 0.5f});
            const float r = length(d), want = 20 * std::fmax(0.0f, -dot(n, d)) / (r * r * r), got = f.direct(moved(l.position, d), n).g;
            CHECK(std::fabs(got - want) <= 1e-4f * want + 1e-9f, "lamp at %.2f m: %g, formula %g", r, got, want);
        }
        l.type = LampType::Spot; l.direction = {0, 0, 1}; l.innerAngle = 0.2f; l.outerAngle = 0.4f;
        f.setLamp(id, l);
        f.update(w, {0, 0, 0});
        const auto at = [&](float angle) { return f.direct(moved(l.position, Vec3{std::sin(angle), 0, std::cos(angle)} * 5.0f), {-std::sin(angle), 0, -std::cos(angle)}).r; };
        CHECK(std::fabs(at(0.19f) - 0.4f) < 1e-4f && at(0.41f) == 0 && at(0.3f) > 0.02f && at(0.3f) < 0.38f, "spot: %g inside, %g at the edge, %g outside", at(0.19f), at(0.3f), at(0.41f));
        l.range = 4;
        f.setLamp(id, l);
        CHECK(at(0) == 0, "no light beyond the range: %g", at(0));
        CHECK(f.plantLight({1, 3, 4}) == 0 && f.lampAlive(id), "a leaf above the lamp gets nothing: %g", f.plantLight({1, 3, 4}));
    }
    // 2. Glass: Beer-Lambert by the true way, both surfaces reflect; twice the thickness, a slanted way.
    {
        World w; Flux f;
        f.params.levels = 1; f.params.cells = 32;
        FluxMaterial g; g.clear = true; g.absorption = {5, 50, 100, 20}; g.ior = 1.5f;
        f.setMaterial(1, g);
        block(w, {0, 0, 0}, {2, 2, 0.01f}, 1); block(w, {10, 0, 0}, {2, 2, 0.02f}, 1);
        FluxSun s; s.direction = {0, 0, 1}; s.irradiance = {100, 100, 100, 100};
        f.setSun(s);
        f.settle(w, {0, 0, 0}, 1);
        const float R = 0.04f, both = (1 - R) / (1 + R);  // incoherent sum over all inner reflections
        const float want1 = both * std::exp(-5 * 0.02f), want2 = both * std::exp(-50 * 0.02f), want4 = both * std::exp(-50 * 0.04f);
        const Radiant a = f.transmission({0, 0, -1}, {0, 0, 1}), b = f.transmission({10, 0, -1}, {10, 0, 1});
        CHECK(std::fabs(a.r - want1) < 1e-3f && std::fabs(a.g - want2) < 1e-3f && std::fabs(b.g - want4) < 1e-3f, "glass: %g %g %g, formula %g %g %g", a.r, a.g, b.g, want1, want2, want4);
        const Radiant c = f.transmission({-1, 0, -1}, {1, 0, 1});
        const float sinT = std::sqrt(0.5f) / 1.5f, cosT = std::sqrt(1 - sinT * sinT), ci = std::sqrt(0.5f);
        const float rs = (ci - 1.5f * cosT) / (ci + 1.5f * cosT), rp = (1.5f * ci - cosT) / (1.5f * ci + cosT), Rr = 0.5f * (rs * rs + rp * rp);
        const float slant = (1 - Rr) / (1 + Rr) * std::exp(-50 * 0.02f / cosT);  // the bent way inside
        CHECK(std::fabs(c.g - slant) < 0.01f, "glass at 45 degrees: %g, formula %g", c.g, slant);
        const Radiant behind = f.direct({0.3, 0.2, 1}, {0, 0, -1}), front = f.direct({0.3, 0.2, -1}, {0, 0, -1});
        CHECK(std::fabs(front.g - 100) < 1e-3f && std::fabs(behind.g - 100 * want2) < 0.4f && std::fabs(behind.r - 100 * want1) < 0.4f, "sun behind the pane: %g %g, formula %g %g", behind.r, behind.g, 100 * want1, 100 * want2);
    }
    // 3. Shadow edges against exact lines of sight: sun and lamp, turned box and ball on a floor.
    {
        World w; Flux f;
        w.params.groundPlane = true;
        f.params.levels = 1; f.params.cells = 32; f.params.cellSize = 0.5f; f.params.sunTable = 512; f.params.lampTable = 256;
        block(w, {0, 1, 0}, {0.8f, 0.5f, 0.3f}, 0, axisAngle(normalize(Vec3{1, 2, 0.5f}), 0.7f));
        BodyDef b; b.type = BodyType::Static; b.position = {2, 1.2f, 1};
        w.addSphere(b, 0.6f);
        FluxSun s; s.direction = normalize(Vec3{0.5f, -1, 0.25f}); s.irradiance = {100, 100, 100, 100};
        LampDef l; l.position = {-1, 4, -2}; l.intensity = {100, 100, 100, 0}; l.range = 50;
        for (int pass = 0; pass < 2; ++pass) {
            if (pass == 0) f.setSun(s); else { f.setSun({}); f.addLamp(l); }
            f.settle(w, {0, 0, 0}, 1);
            int wrong = 0, dark = 0, far = 0;
            const int count = 20000;
            for (int i = 0; i < count; ++i) {
                const float x = rnd(), z = rnd();
                const DVec3 p{double(x * 10 - 5), 0, double(z * 10 - 5)};
                auto blocked = [&](const DVec3& q) {
                    const DVec3 from = moved(q, {0, 1e-4f, 0});
                    return w.raycast(from, pass == 0 ? s.direction * -20.0f : between(from, l.position)).hit;
                };
                const bool shadow = blocked(p);
                const float r2 = lengthSq(between(l.position, p)), full = pass == 0 ? 100 * -s.direction.y : 100 * 4 / (r2 * std::sqrt(r2));
                const bool ours = f.direct(p, {0, 1, 0}).g < 0.5f * full;
                dark += shadow;
                if (ours == shadow) continue;
                ++wrong;
                // is the true edge within two cells of the table?
                const float cell = (pass == 0 ? 32 * 0.5f * 1.2f / 512 : 2.0f / 256 * std::sqrt(r2)) * 2;
                bool edge = false;
                for (int k = 0; k < 16 && !edge; ++k) edge = blocked(moved(p, Vec3{std::cos(0.3927f * float(k)), 0, std::sin(0.3927f * float(k))} * cell)) != shadow;
                far += !edge;
            }
            CHECK(dark > 300 && far == 0 && wrong < count / 100, "%s shadow: %d of %d points wrong, %d of them further than two cells from the edge; %d dark", pass ? "lamp" : "sun", wrong, count, far, dark);
        }
    }
    // 4. White furnace: every wall shines M and reflects a: E = M / (1 - a) everywhere on every side.
    //    Square with the voxels, turned, and with a ball and a box inside.
    for (int pass = 0; pass < 2; ++pass) {
        World w; Flux f;
        f.params.levels = 1; f.params.cells = 32; f.params.cellSize = 0.25f;
        const Quat turn = pass ? axisAngle(normalize(Vec3{0.3f, 1, 0.2f}), 0.5f) : Quat{};
        room(w, {-2, -1.5f, -2}, {2, 1.5f, 2}, 0.3f, {1, 1, 1, 1, 1, 1}, turn);
        f.setMaterial(1, grey(0.5f, 10));
        if (pass) { BodyDef b; b.type = BodyType::Static; b.position = {0.8f, -0.4f, 0.3f}; b.material = 1; w.addSphere(b, 0.6f); block(w, {-0.9f, 0.2f, -0.5f}, {0.4f, 0.5f, 0.3f}, 1, axisAngle({1, 0, 0}, 0.6f)); }
        f.settle(w, {0, 0, 0}, 30);
        float most = 0;
        for (int i = 0; i < 300; ++i) {
            const float x = rnd(), y = rnd(), z = rnd(), a = rnd(), b = rnd(), c = rnd();
            const DVec3 p = rotate(turn, Vec3{3.8f * x - 1.9f, 2.8f * y - 1.4f, 3.8f * z - 1.9f});
            if (w.overlap(QueryShape::sphere(0.02f), p, Quat{}).size()) continue;
            most = std::fmax(most, std::fabs(f.indirect(p, normalize(Vec3{a - 0.5f, b - 0.5f, c - 0.5f})).g / 20 - 1));
        }
        CHECK(most < 0.01f, "white furnace %d: the worst point is %.2f %% off", pass, 100 * most);
        const EnergyBooks e = f.books(0);
        CHECK(std::fabs((e.absorbed.g + e.escaped.g) / e.emitted.g - 1) < 0.01f, "furnace books: %g sent out, inside and outside; %g taken in, %g gone", e.emitted.g, e.absorbed.g, e.escaped.g);
    }
    // 5. View factors: black room, one wall shines; then through a doorway in a partition. Indirect light has
    //    the resolution of a cell: the answer is that of the middle of the cell in front, 0.125 m off the wall.
    for (int pass = 0; pass < 2; ++pass) {
        World w; Flux f;
        f.params.levels = 1; f.params.cells = 32; f.params.cellSize = 0.25f;
        room(w, {-2, -1.5f, -3}, {2, 1.5f, 3}, 0.3f, {1, 1, 1, 1, 1, 2});
        f.setMaterial(1, grey(0)); f.setMaterial(2, grey(0, 100));
        const float x0 = -0.5f, x1 = 1, y1 = 0.5f;  // of the doorway, floor to y1, at z = 0; edges between cells
        if (pass) { block(w, {-1.25f, 0, 0}, {0.75f, 1.5f, 0.01f}, 1); block(w, {1.5f, 0, 0}, {0.5f, 1.5f, 0.01f}, 1); block(w, {0.25f, 1, 0}, {0.75f, 0.5f, 0.01f}, 1); }
        f.params.settleCycles = 100;
        f.settle(w, {0, 0, 0}, 64);
        const double D = 5.875, k = D / 2.875;
        double worst = 0, sumE = 0, sumW = 0;
        for (int i = 0; i < 24; ++i) {
            const double x = -1.75 + 0.5 * (i % 8), y = -1.0 + 1.0 * (i / 8);
            double want;
            if (!pass) want = 100 * facing(-2 - x, 2 - x, -1.5 - y, 1.5 - y, D);
            else {  // the part of the far wall seen through the doorway, projected
                const double a = std::fmax(-2.0, x + k * (double(x0) - x)), b = std::fmin(2.0, x + k * (double(x1) - x)), d = std::fmin(1.5, y + k * (double(y1) - y));
                const double c = std::fmax(-1.5, y + k * (-1.5 - y));
                want = b > a && d > c ? 100 * facing(a - x, b - x, c - y, d - y, D) : 0;
            }
            const double got = double(f.indirect({x, y, -3}, {0, 0, 1}).g);
            worst = std::fmax(worst, std::fabs(got - want));
            sumE += got; sumW += want;
        }
        CHECK(std::fabs(sumE / sumW - 1) < 0.03, "view factor %s: mean %.3f, formula %.3f W/m^2", pass ? "through a doorway" : "of a wall", sumE / 24, sumW / 24);
        CHECK(worst < 0.25 * sumW / 24, "view factor: worst point %.3f off, mean %.3f", worst, sumW / 24);
    }
    // 6. Energy: a lamp in a closed room; the same with one side open to a black sky, where the light is
    //    uneven: walls are sampled in the middle of the cells before them, so the books close better with
    //    smaller cells.
    {
        float gap[3] = {};
        for (int pass = 0; pass < 3; ++pass) {
            World w; Flux f;
            f.params.levels = 1; f.params.cells = pass == 2 ? 64 : 32; f.params.cellSize = pass == 2 ? 0.125f : 0.25f;
            room(w, {-2, -1.5f, -2}, {2, 1.5f, 2}, 0.3f, {1, 1, 1, 1, 1, 1});
            if (pass) w.destroyBody(5);
            f.setMaterial(1, grey(0.6f));
            LampDef l; l.position = {0.3f, 0.4f, -0.2f}; l.intensity = {10, 10, 10, 10}; l.range = 1000;
            f.addLamp(l);
            f.params.settleCycles = 100;
            f.settle(w, {0, 0, 0}, 6);
            EnergyBooks e;
            for (int i = 0; i < 24; ++i) {  // the books of one cycle are noisy: 96 directions
                f.settle(w, {0, 0, 0}, 1);
                const EnergyBooks b = f.books(0);
                e.emitted.g += b.emitted.g / 24; e.absorbed.g += b.absorbed.g / 24; e.escaped.g += b.escaped.g / 24;
            }
            const float power = 4 * 3.14159265f * 10;
            if (!pass) CHECK(std::fabs(e.emitted.g / power - 1) < 0.02f, "a lamp of %g W: %g W land on the walls", power, e.emitted.g);
            gap[pass] = std::fabs((e.absorbed.g + e.escaped.g) / e.emitted.g - 1);
            CHECK(gap[pass] < 0.02f && (pass ? e.escaped.g > 5 : std::fabs(e.escaped.g) < 0.01f), "books %d: %.2f W in, %.2f absorbed, %.2f escaped", pass, e.emitted.g, e.absorbed.g, e.escaped.g);
        }
        CHECK(gap[2] < 0.7f * gap[1], "the gap in the books shrinks with the cells: %.2f %%, %.2f %%", 100 * gap[1], 100 * gap[2]);
    }
    // 7. No leaks: a dark box with walls of 1 cm in voxels of 50 cm under sun, sky and a lamp, in 20 poses.
    {
        double inside = 0, outside = 0;
        for (int i = 0; i < 20; ++i) {
            World w; Flux f;
            w.params.groundPlane = true;
            f.params.levels = 2; f.params.cells = 32; f.params.cellSize = 0.5f; f.params.sunTable = 256; f.params.lampTable = 64;
            const float a = rnd(), b = rnd(), c = rnd(), r = rnd(), x = rnd(), z = rnd();
            const Quat turn = i ? axisAngle(normalize(Vec3{a - 0.5f, b - 0.5f, c - 0.5f}), 3 * r) : Quat{};
            room(w, {-1.5f, -1.5f, -1.5f}, {1.5f, 1.5f, 1.5f}, 0.01f, {1, 1, 1, 1, 1, 1}, turn);
            FluxSun s; s.direction = {0.4f, -0.8f, 0.3f}; s.irradiance = {150, 150, 150, 500};
            FluxSky k; k.zenith = k.horizon = k.ground = {30, 30, 30, 0};
            LampDef l; l.position = {3 * x + 2.5f, 1, 2 * z}; l.intensity = {1000, 1000, 1000, 0};
            f.setSun(s); f.setSky(k); f.addLamp(l);
            f.settle(w, {0, 0, 0}, 5);
            for (int j = 0; j < 100; ++j) {
                const float px = rnd(), py = rnd(), pz = rnd(), nx = rnd(), ny = rnd(), nz = rnd();
                const Vec3 p = Vec3{px - 0.5f, py - 0.5f, pz - 0.5f} * 2.96f, n = normalize(Vec3{nx - 0.5f, ny - 0.5f, nz - 0.5f});
                inside = std::fmax(inside, double(total(f.irradiance(rotate(turn, p), n))));
            }
            outside = std::fmax(outside, double(f.irradiance({0, 6, 0}, {0, 1, 0}).g));
        }
        CHECK(inside == 0 && outside > 200, "thin box: %g W/m^2 inside, %g outside", inside, outside);
    }
    // 8. Heat: walls at T fill a room with sigma (T^4 - T0^4); a body at T neither warms nor cools; a ball
    //    of another temperature gains area * emissivity * sigma (T^4 - Tb^4).
    {
        World w; Flux f;
        f.params.levels = 1; f.params.cells = 32; f.params.cellSize = 0.25f;
        room(w, {-2, -1.5f, -2}, {2, 1.5f, 2}, 0.3f, {1, 1, 1, 2, 1, 1});
        BodyDef b; b.type = BodyType::Static; b.position = {0, 0, 0}; b.material = 3;
        const int ball = w.addSphere(b, 0.3f);
        for (int i = 1; i <= 3; ++i) { FluxMaterial m = grey(0); m.albedo.heat = 0.1f * float(i); m.temperature = 400; f.setMaterial(uint8_t(i), m); }
        f.settle(w, {0, 0, 0}, 40);
        const float sigma = 5.670374e-8f, want = sigma * (std::pow(400.0f, 4.0f) - std::pow(293.15f, 4.0f)), full = sigma * std::pow(400.0f, 4.0f);
        const float got = f.irradiance({0.5, 0.7, -0.6}, {0, 0.6f, 0.8f}).heat;
        CHECK(std::fabs(got / want - 1) < 0.01f, "radiant heat between walls of 400 K: %.1f W/m^2 above the surroundings, formula %.1f", got, want);
        const float even = f.heating({0, 1.5, 0}, {0, -1, 0}, 2, 400);
        CHECK(std::fabs(even) < 0.005f * full, "equal temperatures exchange nothing: %.2f of %.0f W/m^2", even, full);
        const float area = 4 * 3.14159265f * 0.09f, gain = f.bodyHeating(w, ball, 300), expect = area * 0.7f * sigma * (std::pow(400.0f, 4.0f) - std::pow(300.0f, 4.0f));
        CHECK(std::fabs(gain / expect - 1) < 0.02f, "a ball of 300 K gains %.1f W, formula %.1f", gain, expect);
    }
    // 9. Under a sky of even radiance L: E = pi L on open ground, half of it on a wall that sees no ground light.
    {
        World w; Flux f;
        w.params.groundPlane = true;
        f.params.cells = 32; f.params.levels = 3; f.params.cellSize = 0.5f;
        f.setMaterial(0, grey(0));
        FluxSky k; k.zenith = k.horizon = {10, 10, 10, 0};  // black ground beyond the levels as well
        f.setSky(k);
        f.settle(w, {0, 0, 0}, 24);
        const float up = f.indirect({0.3, 0, 0.2}, {0, 1, 0}).g, side = f.indirect({0.3, 1, 0.2}, {1, 0, 0}).g, down = f.indirect({0.3, 1, 0.2}, {0, -1, 0}).g;
        CHECK(std::fabs(up / 31.4159f - 1) < 0.01f && std::fabs(side / 15.708f - 1) < 0.04f && std::fabs(down) < 0.02f, "open sky: %.2f up, %.2f sideways, %.3f down; pi L = 31.42", up, side, down);
        CHECK(std::fabs(f.brightness({0.3, 1, 0.2}) - lux({up, up, up, 0})) < 0.03f * lux({up, up, up, 0}), "brightness is that of the brightest side");
        const float leaf = f.plantLight({0.3, 0, 0.2});
        CHECK(std::fabs(leaf - up * (5.10f + 4.60f + 3.89f)) < 0.01f * leaf, "photons for plants: %g", leaf);
    }
    // 10. Coloured glass colours the light in a room, not only the patch of sun: ratio of the channels.
    {
        World w; Flux f;
        f.params.levels = 1; f.params.cells = 32; f.params.cellSize = 0.25f;
        room(w, {-2, -1.5f, -2}, {2, 1.5f, 2}, 0.3f, {1, 3, 1, 1, 1, 1});
        f.setMaterial(1, grey(0.5f));
        FluxMaterial g; g.clear = true; g.absorption = {0, 10, 1000, 0};
        f.setMaterial(3, g);
        FluxSky k; k.zenith = k.horizon = k.ground = {10, 10, 10, 0};
        f.setSky(k);
        f.settle(w, {0, 0, 0}, 20);
        const Radiant e = f.indirect({-1.9, 0, 0}, {1, 0, 0});
        // 0.3 m of glass, seen from 4 m away at 0..45 degrees, inside at 0..28: between exp(-3) and exp(-3.4)
        CHECK(e.r > 1 && e.b < 1e-6f * e.r && e.g / e.r > std::exp(-3.5f) && e.g / e.r < std::exp(-2.9f), "light through thick green-stopping glass: %g %g %g", e.r, e.g, e.b);
    }
    // 11. Meshes, height fields and block worlds cast shadows and stop light.
    {
        World w; Flux f;
        f.params.levels = 1; f.params.cells = 32; f.params.cellSize = 0.25f; f.params.sunTable = 256;
        const Vec3 v[8] = {{-1, -1, -1}, {1, -1, -1}, {-1, 1, -1}, {1, 1, -1}, {-1, -1, 1}, {1, -1, 1}, {-1, 1, 1}, {1, 1, 1}};
        const uint32_t tri[36] = {0, 2, 1, 1, 2, 3, 4, 5, 6, 5, 7, 6, 0, 1, 4, 1, 5, 4, 2, 6, 3, 3, 6, 7, 0, 4, 2, 2, 4, 6, 1, 3, 5, 3, 7, 5};
        BodyDef b; b.type = BodyType::Static; b.position = {0.1f, 1.2f, 0.07f}; b.material = 1;
        w.addMesh(b, buildMesh(v, 8, tri, 12));
        std::vector<float> flat(41 * 41, 0.0f);
        b.position = {0, -1, 0};
        w.addHeightField(b, makeHeightField(41, 41, 0.5f, flat));
        b.position = {2.5, -1, -3};
        VoxelGrid grid; grid.nx = grid.ny = grid.nz = 2; grid.cell = 0.6f; grid.solid.assign(8, 1);
        w.addVoxels(b, std::make_shared<const VoxelGrid>(grid));
        f.setMaterial(1, grey(0.5f));
        FluxSun s; s.direction = {0, -1, 0}; s.irradiance = {100, 100, 100, 0};
        FluxSky k; k.zenith = k.horizon = k.ground = {10, 10, 10, 0};
        f.setSun(s); f.setSky(k);
        f.settle(w, {0, 0, 0}, 6);
        const float open = f.direct({-3, -1, 2}, {0, 1, 0}).g, underMesh = f.direct({0.5, -1, 0.4}, {0, 1, 0}).g, onBlock = f.direct({3, 0.2, -2.5}, {0, 1, 0}).g, underBlock = f.direct({3, -1.0, -2.5}, {0, 1, 0}).g;
        CHECK(std::fabs(open - 100) < 0.01f && underMesh == 0 && std::fabs(onBlock - 100) < 0.01f && underBlock == 0, "ground %g, under the mesh %g, on the blocks %g, below them %g", open, underMesh, onBlock, underBlock);
        const float dark = total(f.irradiance({0.3, 1.4, 0.2}, {0, 1, 0})), sky = f.indirect({-3, -1, 2}, {0, 1, 0}).g;
        CHECK(dark == 0 && sky > 25 && sky < 40, "in the closed mesh %g; on the ground beside %g (pi L = 31.4)", dark, sky);
    }
    // 12. Gamma rays: 1/r^2, exp(-mu d), build-up 1 + mu d.
    {
        World w; Flux f;
        f.params.levels = 1; f.params.cells = 32;
        FluxMaterial m; m.gamma = 20;
        f.setMaterial(1, m);
        block(w, {0, 0, 1}, {3, 3, 0.05f}, 1);
        GammaSource g; g.doseRate = 1e-3f;
        const int a = f.addGammaSource(g);
        f.update(w, {0, 0, 0});
        CHECK(std::fabs(f.doseRate({0, 0, -2}) / 2.5e-4f - 1) < 1e-4f, "dose rate at 2 m: %g", f.doseRate({0, 0, -2}));
        const float want = 1e-3f / 4 * std::exp(-2.0f) * 3;
        CHECK(std::fabs(f.doseRate({0, 0, 2}) / want - 1) < 1e-3f, "behind 10 cm of lead-like stuff: %g, formula %g", f.doseRate({0, 0, 2}), want);
        f.removeGammaSource(a);
        CHECK(f.doseRate({0, 0, 2}) == 0, "no source, no dose");
    }
    // 13. The light field for a graphics card holds what the questions answer.
    {
        Town t(nullptr, false);
        t.f.settle(t.w, {0, 1.5, 0}, 6);
        const FluxTextureInfo i = t.f.textureInfo();
        std::vector<uint32_t> px(size_t(i.width) * size_t(i.height) * size_t(i.depth), 0xFFFFFFFFu);
        for (int l = 0; l < i.levels; ++l) t.f.fillTexture(l, px.data());
        auto decode = [](uint32_t p, int c) { return float((p >> (9 * c)) & 511) * std::ldexp(1.0f, int(p >> 27) - 24); };
        int known = 0;
        float worst = 0;
        const DVec3 o = t.f.origin();
        for (int z = 1; z < i.cells - 1; z += 3) for (int y = 1; y < i.cells - 1; y += 2) for (int x = 1; x < i.cells - 1; x += 3) {
            const float h = i.level[0].cell;
            const DVec3 p = moved(o, Vec3{(float(x) + 0.5f) * h, (float(y) + 0.5f) * h, (float(z) + 0.5f) * h});
            const uint32_t top = px[size_t(1 * i.cells + x) + size_t(i.width) * (size_t(y) + size_t(i.height) * size_t(z))];  // side 2: +y
            // indirect() steps half a cell off the surface
            const Radiant e = t.f.indirect(moved(p, {0, -0.5f * h, 0}), {0, 1, 0});
            if (e.r <= 0 || t.w.overlap(QueryShape::sphere(0.01f), p, Quat{}).size()) continue;
            ++known;
            worst = std::fmax(worst, std::fabs(decode(top, 0) / e.r - 1));
        }
        CHECK(known > 200 && worst < 0.01f, "texture: %d texels compared, worst %.2f %% off", known, 100 * worst);
    }
    // 14. A body that moves takes its shadow along at once; when all is still, the work ends.
    {
        World w; Flux f;
        w.params.groundPlane = true;
        f.params.levels = 2; f.params.cells = 32;
        const int b = block(w, {0, 1, 0}, {0.5f, 0.5f, 0.5f}, 0, {}, BodyType::Kinematic);
        FluxSun s; s.direction = {0, -1, 0}; s.irradiance = {100, 100, 100, 0};
        f.setSun(s);
        f.settle(w, {0, 0, 0}, 4);
        for (int i = 0; i < 50; ++i) {
            const double x = 0.1 * i;
            w.setTransform(b, {x, 1, 0}, Quat{});
            f.update(w, {0, 0, 0});
            CHECK(f.direct({x, 0, 0}, {0, 1, 0}).g == 0 && f.direct({x - 0.7, 0, 0}, {0, 1, 0}).g > 99 && f.direct({x + 0.7, 0, 0}, {0, 1, 0}).g > 99, "shadow of the moving box at %g", x);
        }
        int steps = 0;
        while (!f.asleep() && steps < 5000) { f.update(w, {0, 0, 0}); ++steps; }
        f.update(w, {0, 0, 0});
        CHECK(f.asleep() && f.stats().work == 0 && f.stats().sleeping == 2, "still scene: asleep after %d updates, work %d", steps, f.stats().work);
        CHECK(f.direct({4.9, 0, 0}, {0, 1, 0}).g == 0, "the parked box keeps its shadow");
        w.destroyBody(b);
        for (int i = 0; i < 3; ++i) f.update(w, {0, 0, 0});
        CHECK(f.direct({4.9, 0, 0}, {0, 1, 0}).g > 99 && !f.asleep(), "the removed box leaves no shadow: %g", f.direct({4.9, 0, 0}, {0, 1, 0}).g);
    }
    // 15. Travel: after 150 m the levels have followed; the light is that of a fresh start there.
    {
        World w; Flux f, g;
        w.params.groundPlane = true;
        for (int i = 0; i < 24; ++i) block(w, {float(i) * 8, 2, i % 2 ? 5.0f : -5.0f}, {2, 2, 2}, 1);
        for (Flux* p : {&f, &g}) {
            p->params.cells = 32; p->params.levels = 3; p->params.budget = 3000;
            p->setMaterial(1, grey(0.7f)); p->setMaterial(0, grey(0.3f));
            FluxSun s; s.direction = {0.5f, -0.8f, 0.4f}; s.irradiance = {150, 150, 150, 0};
            FluxSky k; k.zenith = k.horizon = k.ground = {20, 20, 20, 0};
            p->setSun(s); p->setSky(k);
        }
        for (int i = 0; i <= 600; ++i) f.update(w, {0.25 * i, 1.5, 0});
        for (int i = 0; i < 400; ++i) f.update(w, {150, 1.5, 0});
        g.settle(w, {150, 1.5, 0}, 16);
        double err = 0, sum = 0;
        for (int i = 0; i < 200; ++i) {
            const float x = rnd(), z = rnd();
            const DVec3 p{150 + double(x * 14 - 7), 0, double(z * 14 - 7)};
            const double a = double(f.irradiance(p, {0, 1, 0}).g), b = double(g.irradiance(p, {0, 1, 0}).g);
            err += (a - b) * (a - b); sum += b * b;
        }
        CHECK(std::sqrt(err / sum) < 0.03, "after the journey the light differs by %.2f %% from a fresh start", 100 * std::sqrt(err / sum));
    }
    // 16. One, two and four threads, the same bits; the golden hash; no allocations once things run.
    {
        uint64_t hash[3];
        for (int i = 0; i < 3; ++i) {
            Jobs jobs(1 << i);
            Town t(i ? &jobs : nullptr, true);
            t.f.settle(t.w, {0, 1.5, 0}, 2);
            t.run(150);
            hash[i] = t.f.stateHash();
            if (i) continue;
            t.run(1000, 150);
            const long before = g_allocations;
            for (int k = 0; k < 200; ++k) t.f.update(t.w, {34.5, 1.5, 0});
            CHECK(g_allocations - before <= 8, "%ld allocations in 200 updates", g_allocations - before);
        }
        CHECK(hash[0] == hash[1] && hash[0] == hash[2], "threads: %016" PRIx64 " %016" PRIx64 " %016" PRIx64, hash[0], hash[1], hash[2]);
        constexpr uint64_t kGolden = 0xff274dfe31cf3159ull;
        CHECK(hash[0] == kGolden, "golden hash: %016" PRIx64, hash[0]);
    }
    // 17. The bridge for other engines: geometry, light and sound through the interfaces alone.
    {
        World w; Flux f;
        w.params.groundPlane = true;
        f.params.levels = 1; f.params.cells = 32;
        const int b = block(w, {3, 1, 0}, {0.5f, 1, 2}, kConcrete);
        const WorldGeometry3D geometry(w, builtinMaterials(), kBuiltinMaterialCount);
        const IGeometrySource3D& g = geometry;
        const float right[3] = {5, 0, 0}, down[3] = {0, -4, 0}, upward[3] = {0, 1, 0};
        const GeometryHit3D h = g.raycast({0, 1, 0}, right), floor = g.raycast({0, 1, 0}, down);
        CHECK(h.hit && std::fabs(h.point.x - 2.5) < 1e-5 && h.normal[0] == -1 && h.body == b && h.material == &builtinMaterials()[kConcrete], "ray at the box: x = %g, body %d", h.point.x, h.body);
        CHECK(floor.hit && floor.body == -1 && std::fabs(floor.point.y) < 1e-5 && !g.raycast({0, 1, 0}, upward).hit, "ray at the ground");
        CHECK(g.pointInside({3, 1, 0}) && !g.pointInside({0, 1, 0}), "inside and outside");
        LampDef l; l.position = {0, 2, 0}; l.intensity = {8, 8, 8, 0};
        f.addLamp(l);
        f.setListener3D({0, 1, 0});
        f.settle(w, {0, 0, 0}, 4);
        const ILightProvider3D& light = f;
        const ISoundPathProvider3D& sound = f;
        const LightSample3D e = light.light({0, 0, 0}, upward);
        CHECK(e.irradiance[1] > 2 && std::fabs(e.illuminance - 683 * e.irradiance[1]) < 1, "light through the bridge: %g W/m^2, %g lx", e.irradiance[1], e.illuminance);
        const SoundArrival3D a = sound.soundPath3D({0, 1, 2}), c = sound.soundPath3D({5, 1, 0});
        CHECK(std::fabs(a.direct[2] - 0.5f) < 1e-3f && std::fabs(a.delay - 2 / 343.2f) < 1e-4f && a.direction[2] == 1 && a.occlusion[2] == 0, "sound through the bridge: %g after %g s", a.direct[2], a.delay);
        CHECK(c.occlusion[5] > 0.8f && c.delay > 5 / 343.2f && c.direct[0] > c.direct[5], "behind the box: %g of the low, %g of the high bands", c.direct[0], c.direct[5]);
    }
    // 18. Memory comes with need: a night with four fires on the smallest levels, then sun, glass and a listener.
    {
        World w; Flux f;
        w.params.groundPlane = true;
        f.params.cells = 32; f.params.levels = 2;
        for (int i = 0; i < 12; ++i) block(w, {float(i % 4) * 4 - 6, 1, float(i / 4) * 5 - 5}, {0.6f, 1, 0.3f}, 1, axisAngle({0, 1, 0}, 0.4f * float(i)));
        FluxSky k; k.zenith = k.horizon = k.ground = {10, 10, 10, 0};
        f.setSky(k);
        for (int i = 0; i < 4; ++i) { LampDef l; l.position = {i * 4.0 - 5, 0.8, 1}; l.intensity = {60, 30, 8, 0}; l.range = 3 + 12 * float(i); f.addLamp(l); }
        for (int i = 0; i < 300; ++i) f.update(w, {0, 1.7, 0});
        const size_t night = f.memoryBytes();
        CHECK(night < 8000000 && !f.sunShadow(0).depth, "four fires at night take %zu bytes", night);
        FluxSun s; s.direction = {0.5f, -0.8f, 0.4f}; s.irradiance = {150, 150, 150, 0};
        f.setSun(s);
        f.update(w, {0, 1.7, 0});
        const size_t day = f.memoryBytes();
        CHECK(f.sunShadow(0).depth && !f.sunShadow(0).tint && day >= night + 2 * 512 * 512 * 4, "with the sun %zu bytes", day);
        f.setSun({});
        f.update(w, {0, 1.7, 0});
        CHECK(f.memoryBytes() < day - 2 * 512 * 512 * 4 + 100000, "after sunset %zu bytes", f.memoryBytes());
        const size_t quiet = f.memoryBytes();
        f.setListener({0, 1.7, 0});
        for (int i = 0; i < 60; ++i) f.update(w, {0, 1.7, 0});
        const size_t heard = f.memoryBytes();
        f.clearListener();
        CHECK(heard > quiet + 1000000 && f.memoryBytes() < quiet + 200000, "listener: %zu, %zu, %zu bytes", quiet, heard, f.memoryBytes());
    }
    // 19. Shadow tables on a budget: one face per update, right at every moment; trembling fires keep their tables.
    {
        World w; Flux f;
        w.params.groundPlane = true;
        f.params.cells = 32; f.params.levels = 1; f.params.tableBudget = 1;
        block(w, {2, 1, 0}, {0.1f, 1, 2}, 1);
        block(w, {-1, 0.5f, 2}, {0.5f, 0.5f, 0.5f}, 1);
        f.settle(w, {0, 0, 0}, 1);
        LampDef l; l.position = {0, 1.5, 0}; l.intensity = {10, 10, 10, 0}; l.range = 20; l.drift = 0.2f; l.table = 48;
        const auto wrong = [&](const DVec3& at) {  // against the shapes and I cos / r^2
            int bad = 0;
            for (int i = 0; i < 400; ++i) {
                const float x = rnd(), z = rnd();
                const DVec3 p{double(x * 8 - 3), 0, double(z * 8 - 4)}, up = moved(p, {0, 1e-3f, 0});
                if (std::fabs(p.x - 2) < 0.15 && std::fabs(p.z) < 2.05) continue;  // under the wall
                if (std::fabs(p.x + 1) < 0.55 && std::fabs(p.z - 2) < 0.55) continue;
                const Vec3 d = between(p, at);
                const float r = length(d), want = 10 * d.y / (r * r * r) * f.transmission(up, at).g, got = f.direct(p, {0, 1, 0}).g;
                bad += std::fabs(got - want) > 0.01f * (got + want) + 1e-4f;
            }
            return bad;
        };
        const int lamp = f.addLamp(l);
        CHECK(wrong(l.position) == 0, "a new lamp casts shadows before its tables are drawn");
        for (int i = 0; i < 6; ++i) {
            f.update(w, {0, 0, 0});
            CHECK(f.stats().tables == 1, "update %d drew %d faces", i, f.stats().tables);
            const int bad = wrong(l.position);
            CHECK(bad == 0, "after %d faces %d of 400 points are wrong", i + 1, bad);
        }
        f.update(w, {0, 0, 0});
        CHECK(f.stats().tables == 0, "all faces are drawn");
        int drawn = 0;
        for (int i = 0; i < 20; ++i) {
            l.position = {0.1 * (i % 3 - 1), 1.5 + 0.1 * (i % 2), 0}; l.range = 20 + float(i % 4);
            f.setLamp(lamp, l);
            f.update(w, {0, 0, 0});
            drawn += f.stats().tables;
        }
        const float lit = f.direct({0, 0, 0}, {0, 1, 0}).g, h = float(l.position.y), r = std::sqrt(h * h + float(l.position.x * l.position.x));
        const int near = wrong(l.position);
        CHECK(drawn == 0 && std::fabs(lit * r * r * r / (10 * h) - 1) < 1e-3f && near < 40, "a trembling fire drew %d faces, its light is off by %g, %d of 400 points in a shadow of before", drawn, lit * r * r * r / (10 * h) - 1, near);
        l.position = {0, 1.5, 1}; f.setLamp(lamp, l);
        for (int i = 0; i < 6; ++i) { f.update(w, {0, 0, 0}); drawn += f.stats().tables; }
        CHECK(drawn == 6 && wrong(l.position) == 0, "after a real move all is right again (%d faces)", drawn);
    }
    // 20. Wrong input does no harm.
    {
        const float nan = std::numeric_limits<float>::quiet_NaN(), inf = std::numeric_limits<float>::infinity();
        Town t(nullptr, true);
        Flux& f = t.f;
        LampDef l; l.position = {double(nan), 0, 0};
        CHECK(f.addLamp(l) == -1, "a lamp nowhere is refused");
        l.position = {}; l.range = 0;
        CHECK(f.addLamp(l) == -1, "a lamp without range is refused");
        f.setLamp(-5, l); f.setLamp(12345, l); f.removeLamp(-1); f.removeLamp(1 << 30); f.removeGammaSource(99); f.removeGammaSource(-1);
        f.update(t.w, {double(nan), 0, 0});
        f.setSun({{nan, 0, 0}, {1, 1, 1, 1}}); f.setSun({{0, 0, 0}, {1, 1, 1, 1}}); f.setSky({{inf, 0, 0, 0}, {}, {nan, nan, nan, nan}});
        FluxMaterial m; m.albedo = {nan, 5, -1, 2}; m.absorption = {-1, nan, inf, 0}; m.wallThickness = -1; m.temperature = nan;
        f.setMaterial(1, m);
        f.setBodyGlow(-3, {1, 1, 1, 1}); f.setBodyGlow(1 << 29, {1, 1, 1, 1}, nan);
        f.setListener({double(inf), 0, 0});
        f.params.cells = -7; f.params.levels = 99; f.params.ratio = 0; f.params.cellSize = -1; f.params.budget = -5; f.params.directions = 0; f.params.lampTable = 0; f.params.sunTable = 32; f.params.soundLevel = 77;
        t.run(40);
        CHECK(f.params.cells == 32 && f.params.levels == 5 && f.params.cellSize == 0.5f, "parameters are brought into range: %d cells, %d levels, %g m", f.params.cells, f.params.levels, f.params.cellSize);
        f.irradiance({double(nan), 0, 0}, {0, 1, 0}); f.irradiance({0, 0, 0}, {nan, 0, 0}); f.irradiance({0, 0, 0}, {0, 0, 0}); f.irradiance({1e30, 0, 0}, {0, 1, 0});
        f.around({1e12, 5, 5}); f.brightness({double(inf), 0, 0}); f.doseRate({double(nan), 0, 0}); f.bodyHeating(t.w, 1 << 29, 300); f.soundPath({double(nan), 0, 0}); f.soundPath({1e9, 1e9, 1e9});
        f.fillTexture(-1, nullptr); f.fillTexture(77, nullptr); f.sunShadow(-1); f.books(99); f.textureVersion(-2);
        f.transmission({0, 0, 0}, {0, 0, 0}); f.levelAt({double(nan), 0, 0});
        const Radiant e = f.irradiance({0, 0, 0}, {0, 1, 0});
        CHECK(std::isfinite(total(e)), "the light stays finite: %g %g %g %g", e.r, e.g, e.b, e.heat);
        t.w.destroyBody(t.car[0]);
        t.w.destroyBody(t.car[1]);
        for (int i = 0; i < 5; ++i) f.update(t.w, {0, 1.5, 0});
        CHECK(!f.lampAlive(t.torch), "the lamp of a removed body goes with it");
        Flux empty;
        CHECK(total(empty.irradiance({0, 0, 0}, {0, 1, 0})) == 0 && !empty.soundPath({0, 0, 0}).reached && empty.levelAt({0, 0, 0}) == -1 && empty.memoryBytes() > 0, "questions before the first update");
        empty.settle(t.w, {0, 0, 0}, 1);
    }
    return finish("flux 3D");
}
