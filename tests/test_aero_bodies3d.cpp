// The air on bodies by their shape: plates, balls, blocks, wings, chutes. Against formulas and measured coefficients named
// at each check; what is only a sanity check of the picture is called that.
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <new>
#include <vector>

#include "check.h"
#include "d3/core/detmath.h"
#include "d3/core/jobs.h"
#include "d3/physics/d3/environment.h"
#include "d3/physics/d3/world.h"

using namespace d3;
using namespace d3::phys::dim3;

static size_t allocations = 0;
void* operator new(size_t n) { ++allocations; if (void* p = std::malloc(n)) return p; throw std::bad_alloc(); }
void* operator new(size_t n, const std::nothrow_t&) noexcept { ++allocations; return std::malloc(n ? n : 1); }   // std::stable_sort asks here
void operator delete(void* p) noexcept { std::free(p); }
void operator delete(void* p, size_t) noexcept { std::free(p); }

namespace {
constexpr float kDt = 1.0f / 60.0f;
constexpr double kPiD = 3.14159265358979, kDeg = kPiD / 180;
constexpr double kMu = 1.81e-5;

EnvParams plain(Vec3 wind = {}) { EnvParams p; p.wind = wind; p.windProfile = 0; p.shelterLength = 0; return p; }
double density() { Environment e(plain()); return double(e.at({0, 5, 0}).density); }
double lengthD(Vec3 v) { return std::sqrt(double(v.x) * double(v.x) + double(v.y) * double(v.y) + double(v.z) * double(v.z)); }

// Force and torque coefficients of a body held in a wind of 20 m/s, over `area`. It is heavy enough not to give way.
struct Got { double x, y, z, spin; };
template <class Add> Got tunnel(Add add, double area, Vec3 dir = {1, 0, 0}, float speed = 20) {
    World w;
    w.params.gravity = {};
    Environment e(plain(dir * speed));
    BodyDef b;
    b.position = {0, 50, 0};
    const int id = add(w, b);
    e.step(kDt, &w);
    w.step(kDt);
    const double k = double(w.mass(id)) / double(kDt) / (0.5 * density() * double(speed) * double(speed) * area);
    const Vec3 v = w.linearVelocity(id);
    return {double(v.x) * k, double(v.y) * k, double(v.z) * k, double(w.angularVelocity(id).z)};
}
// A plate `chord` along the wind and `span` across it, nose up by `deg`.
Got plate(float chord, float span, double deg) {
    return tunnel([&](World& w, BodyDef b) {
        b.rotation = axisAngle({0, 0, 1}, float(-deg * kDeg));   // the front edge is at -x and comes up
        b.density = 3000;
        return w.addBox(b, {chord / 2, 0.01f, span / 2});
    }, double(chord) * double(span));
}
double normalOf(const Got& g, double deg) { return -g.x * -std::sin(deg * kDeg) + g.y * std::cos(deg * kDeg); }

// F. A. Morrison's correlation, the whole formula.
double morrison(double re) {
    return 24 / re + 2.6 * (re / 5) / (1 + std::pow(re / 5, 1.52)) + 0.411 * std::pow(re / 263000, -7.94) / (1 + std::pow(re / 263000, -8.0)) + std::pow(re, 0.8) / 461000;
}

// A sheet let go in still air: how far it turned, how far aside, how fast it came down, the most its energy grew by.
struct Fall { double turned = 0, aside = 0, down = 0, gain = 0, most = 0; int flips = 0; uint64_t hash = 0; };
Fall drop(Vec3 half, float densityOf, float tilt, float seconds, int threads = 1) {
    Jobs jobs(threads);
    World w;
    w.setJobs(&jobs);
    Environment e(plain());
    e.setJobs(&jobs);
    BodyDef b;
    b.position = {0, 200, 0}; b.density = densityOf; b.rotation = axisAngle({0, 0, 1}, tilt);
    const int id = w.addBox(b, half);
    Fall f;
    const Vec3 inertia{(half.y * half.y + half.z * half.z) / 3, (half.x * half.x + half.z * half.z) / 3, (half.x * half.x + half.y * half.y) / 3};
    auto energy = [&] {
        const Vec3 v = w.linearVelocity(id), o = invRotate(w.rotation(id), w.angularVelocity(id));
        return 0.5 * double(lengthSq(v)) + 9.81 * w.position(id).y + 0.5 * double(o.x * o.x * inertia.x + o.y * o.y * inertia.y + o.z * o.z * inertia.z);
    };
    double before = energy();
    bool face = true;
    const int steps = int(seconds / kDt);
    for (int i = 0; i < steps; ++i) {
        e.step(kDt, &w);
        w.step(kDt);
        const double now = energy();
        f.gain = std::max(f.gain, now - before);
        before = now;
        f.turned += lengthD(w.angularVelocity(id)) * double(kDt);
        f.most = std::max(f.most, lengthD(w.linearVelocity(id)));
        const float ny = rotate(w.rotation(id), {0, 1, 0}).y;
        if (std::fabs(ny) > 0.5f && (ny > 0) != face) { face = !face; ++f.flips; }
    }
    const DVec3 p = w.position(id);
    f.aside = std::hypot(p.x, p.z);
    f.down = (200 - p.y) / double(seconds);
    f.hash = w.stateHash();
    return f;
}
}  // namespace

int main() {
    const double rho = density();
    CHECK(std::fabs(rho - 1.204) < 0.005, "air of %g kg/m^3", rho);

    // Balls: the speed where the drag of the whole Morrison curve carries the weight. Below, above the drag crisis.
    for (const auto& [r, m] : {std::pair{0.11f, 0.05f}, std::pair{0.11f, 0.43f}, std::pair{0.11f, 1.5f}, std::pair{0.02f, 0.0027f}}) {
        World w;
        Environment e(plain());
        BodyDef b;
        b.position = {0, 5000, 0}; b.density = m / (4.18879f * r * r * r);
        const int id = w.addSphere(b, r);
        for (int i = 0; i < 2400; ++i) { e.step(kDt, &w); w.step(kDt); }
        const double v = -double(w.linearVelocity(id).y), re = rho * v * 2 * double(r) / kMu;
        const double drag = 0.5 * rho * morrison(re) * kPiD * double(r) * double(r) * v * v;
        std::printf("ball %.3f m %.4f kg: %.2f m/s, Re %.0f, drag / weight by Morrison %.3f\n", double(r), double(m), v, re, drag / (double(m) * 9.81));
        CHECK(std::fabs(drag / (double(m) * 9.81) - 1) < 0.03, "ball %g kg falls at %g m/s, drag %g of its weight", double(m), v, drag / (double(m) * 9.81));
    }

    // Magnus: a ball of 145 g with back spin, the way of a fine integration of the same laws written here.
    {
        const double r = 0.0366, m = 0.145, v0 = 40, w0 = 200;
        World w;
        Environment e(plain());
        BodyDef b;
        b.position = {0, 50, 0}; b.linearVelocity = {float(v0), 0, 0}; b.angularVelocity = {0, float(w0), 0};
        b.density = float(m / (4.18879 * r * r * r));
        const int id = w.addSphere(b, float(r));
        for (int i = 0; i < 60; ++i) { e.step(kDt, &w); w.step(kDt); }
        double x = 0, y = 0, z = 0, vx = v0, vy = 0, vz = 0;
        const double A = kPiD * r * r, h = 1e-4;
        for (int i = 0; i < 10000; ++i) {
            const double v = std::sqrt(vx * vx + vy * vy + vz * vz), S = r * w0 * std::hypot(vx, vz) / (v * v), cl = S < 0.1 ? 1.5 * S : 0.09 + 0.6 * S;
            const double d = 0.5 * rho * A * v * morrison(rho * v * 2 * r / kMu) / m, l = 0.5 * rho * A * v * v * cl / m / std::hypot(vx, vz);
            const double ax = -d * vx + l * vz, az = -d * vz - l * vx;   // spin (0, w, 0) x way
            vx += ax * h; vy += (-9.81 - d * vy) * h; vz += az * h;
            x += vx * h; y += vy * h; z += vz * h;
        }
        const DVec3 p = w.position(id);
        std::printf("spinning ball after 1 s: %.2f m on, %.2f m aside; by hand %.2f and %.2f\n", p.x, p.z, x, z);
        CHECK(z < -2 && std::fabs(p.z / z - 1) < 0.04 && std::fabs(p.x / x - 1) < 0.02, "ball at %g, %g m, by hand %g, %g", p.x, p.z, x, z);
    }

    // Plates: lift slope at 4 deg against Torres and Mueller (Kp of table 1 in Ortiz et al.; with the lift of the side
    // vortices, their equation 1a), aspect ratios 0.5 to 2.
    for (const auto& [ar, kp] : {std::pair{0.5, 0.831}, std::pair{1.0, 1.59}, std::pair{1.5, 2.10}, std::pair{2.0, 2.59}}) {
        const double a = 4 * kDeg, want = kp * std::sin(a) * std::cos(a) * std::cos(a) + kPiD * std::sin(a) * std::sin(a) * std::cos(a);
        const double cl = plate(0.5f, float(0.5 * ar), 4).y;
        std::printf("plate of aspect ratio %.1f at 4 deg: CL %.4f, measured %.4f\n", ar, cl, want);
        CHECK(std::fabs(cl / want - 1) < 0.15, "aspect ratio %g: CL %g, measured %g", ar, cl, want);
    }
    // Past the stall: CN read by eye from fig. 4c of Ortiz et al. (scatter of the plates there: about 0.15), 90 deg from table 2.
    for (const auto& [ar, deg, cn] : {std::tuple{3.6, 40.0, 0.93}, std::tuple{3.6, 60.0, 1.06}, std::tuple{3.6, 90.0, 1.169}, std::tuple{1.0, 60.0, 1.04}, std::tuple{1.0, 90.0, 1.067}, std::tuple{9.0, 90.0, 1.182}}) {
        const double c = normalOf(plate(0.4f, float(0.4 * ar), deg), deg);
        CHECK(std::fabs(c / cn - 1) < 0.12, "aspect ratio %g at %g deg: CN %g, measured %g", ar, deg, c, cn);
    }
    // The stall: aspect ratio 6 follows its slope to about 10 deg and no further (9 deg for an endless plate, 13 deg for 2).
    {
        const double at9 = normalOf(plate(0.3f, 1.8f, 9), 9), at20 = normalOf(plate(0.3f, 1.8f, 20), 20);
        CHECK(at9 > 0.7 && at20 < 1.35 * at9, "CN %g at 9 deg and %g at 20", at9, at20);
    }
    // Where it acts: ahead of the middle at a small angle (the nose goes up), less with the angle, nowhere broadside.
    {
        // N from the pressure of the wind, moment from the spin it got: m (c^2 + t^2) / 12 w / dt; the lever over the chord.
        // Against the points of Holmes et al. (fig. 7 of Ortiz et al., read by eye).
        for (const auto& [deg, want] : {std::pair{25.0, 0.155}, std::pair{40.0, 0.08}, std::pair{60.0, 0.06}, std::pair{90.0, 0.0}}) {
            const Got g = plate(0.5f, 0.5f, deg);
            const double m = 3000 * 0.5 * 0.5 * 0.02, moment = -g.spin * m * (0.25 + 0.0004) / 12 / double(kDt), N = normalOf(g, deg) * 0.5 * rho * 400 * 0.25;
            CHECK(std::fabs(moment / N / 0.5 - want) < 0.035, "at %g deg it acts %g chords ahead, measured %g", deg, moment / N / 0.5, want);
        }
    }
    // A sheet that falls broadside and may not turn: 1/2 rho C A v^2 = m g with C of ESDU 70015 as fitted by Ortiz et al.
    {
        World w;
        Environment e(plain());
        BodyDef b;
        b.position = {0, 500, 0}; b.density = 600; b.lockAngular = 7;
        const int id = w.addBox(b, {0.6f, 0.0045f, 0.3f});
        // the air it has to carry along: at first it falls slower than g
        for (int i = 0; i < 2; ++i) { e.step(kDt, &w); w.step(kDt); }   // the very first step has no air speed yet and is passed over
        const double v2 = double(w.linearVelocity(id).y);
        e.step(kDt, &w); w.step(kDt);
        const double m = double(w.mass(id)), carried = kPiD / 4 * rho * 0.6 * 0.6 * 1.2 * 0.76, a0 = (v2 - double(w.linearVelocity(id).y)) / double(kDt);
        CHECK(std::fabs(a0 / (9.81 * m / (m + carried)) - 1) < 0.02, "it starts with %g m/s^2, with the air along %g", a0, 9.81 * m / (m + carried));
        for (int i = 0; i < 600; ++i) { e.step(kDt, &w); w.step(kDt); }
        const double v = -double(w.linearVelocity(id).y), want = std::sqrt(2 * m * 9.81 / (rho * (1.07 + 0.021 * 2.5) * 0.72));
        CHECK(std::fabs(v / want - 1) < 0.01, "a sheet falls at %g m/s, formula %g", v, want);
    }
    // Blocks and debris: a cube on its face 1.05 and on its edge 0.80 of the outline (Hoerner), a drum of 0.6 x 0.9 m across the wind.
    {
        const double face = tunnel([](World& w, BodyDef b) { b.density = 100; return w.addBox(b, {0.5f, 0.5f, 0.5f}); }, 1).x;
        const double edge = tunnel([](World& w, BodyDef b) { b.density = 100; b.rotation = axisAngle({0, 1, 0}, 0.7853982f); return w.addBox(b, {0.5f, 0.5f, 0.5f}); }, std::sqrt(2.0)).x;
        const double drum = tunnel([](World& w, BodyDef b) { b.density = 100; return w.addHull(b, makeCylinderHull(0.3f, 0.45f, 20)); }, 0.54).x;
        std::printf("cube: %.3f on a face, %.3f on an edge; drum %.3f\n", face, edge, drum);
        CHECK(std::fabs(face - 1.05) < 0.03, "cube on its face: %g", face);
        CHECK(std::fabs(edge - 0.80) < 0.08, "cube on its edge: %g", edge);
        CHECK(std::fabs(drum - 0.65) < 0.05, "drum: %g", drum);   // Hoerner: 0.63..0.68 for a length of 1..2 diameters
    }
    // Sheets let go: plywood tumbles or flutters and glides aside, never gains energy from still air; edge-on it would fall fast.
    // A leaf turns over, too. (How far aside is chaotic; only the picture is checked.)
    {
        const Fall ply = drop({0.6f, 0.0045f, 0.3f}, 600, 0.3f, 8), narrow = drop({0.15f, 0.003f, 0.6f}, 600, 0.3f, 8), leaf = drop({0.05f, 0.0004f, 0.035f}, 250, 0.4f, 8), upright = drop({0.6f, 0.0045f, 0.3f}, 600, 1.45f, 8);
        for (const auto& [name, f] : {std::pair{"plywood 1.2 x 0.6 m", ply}, std::pair{"strip 0.3 x 1.2 m", narrow}, std::pair{"leaf", leaf}, std::pair{"plywood from its edge", upright}}) {
            std::printf("%s: %.1f turns, %d flips, %.1f m aside, falls %.2f m/s (at most %.1f)\n", name, f.turned / (2 * kPiD), f.flips, f.aside, f.down, f.most);
            CHECK(f.gain < 0.02, "%s gained %g J/kg in a step from still air", name, f.gain);
            CHECK(f.turned > 3 && f.aside > 0.3, "%s fell like a stone: turned %g rad, %g m aside", name, f.turned, f.aside);
        }
        CHECK(leaf.down < 3 && ply.down < 12, "leaf %g m/s, plywood %g m/s", leaf.down, ply.down);
        CHECK(drop({0.6f, 0.0045f, 0.3f}, 600, 0.3f, 4, 1).hash == drop({0.6f, 0.0045f, 0.3f}, 600, 0.3f, 4, 3).hash, "threads change the fall");
    }
    // Wings: slope and induced drag of a wing of 8 m x 1 m at 5 deg, then the stall.
    {
        auto wing = [&](float deg, float zero = 0) {
            World w;
            w.params.gravity = {};
            Environment e(plain());
            BodyDef b;
            b.position = {0, 100, 0}; b.linearVelocity = {0, 0, 30}; b.density = 800; b.rotation = axisAngle({1, 0, 0}, -deg * float(kDeg));
            const int id = w.addSphere(b, 0.6f);
            WingDef d;
            d.body = id; d.span = 8; d.chord = 1; d.zeroLift = zero;
            const int n = e.addWing(d);
            CHECK(n >= 0, "no wing");
            e.step(kDt, &w);
            return e.aeroForce(n) * float(1 / (0.5 * rho * 900 * 8));
        };
        const Vec3 f = wing(5);
        const double cl = 2 * kPiD * 8 / (2 + std::sqrt(68.0)) * 5 * kDeg, cd = 0.012 + cl * cl / (kPiD * 0.85 * 8);
        CHECK(std::fabs(double(f.y) / cl - 1) < 0.02, "CL %g, formula %g", double(f.y), cl);
        CHECK(std::fabs(-double(f.z) / cd - 1) < 0.03, "CD %g, formula %g", -double(f.z), cd);
        CHECK(wing(30).y < 0.95f && -wing(30).z > 0.35f, "past the stall CL %g, CD %g", double(wing(30).y), -double(wing(30).z));
        CHECK(std::fabs(wing(0).y) < 1e-3f && wing(0, -0.05f).y > 0.2f, "the flap: %g", double(wing(0, -0.05f).y));
    }
    // A chute: 80 kg under 7 m of cloth come down at sqrt(2 m g / (rho C A)), hanging still below.
    {
        World w;
        Environment e(plain());
        BodyDef b;
        b.position = {0, 800, 0}; b.linearVelocity = {5, 0, 0};
        b.density = 80 / (8 * 0.25f * 0.4f * 0.25f);
        const int id = w.addBox(b, {0.25f, 0.4f, 0.25f});
        ChuteDef c;
        c.body = id; c.position = {0, 0.4f, 0}; c.diameter = 7;
        const int n = e.addChute(c);
        float most = 0;
        for (int i = 0; i < 1800; ++i) { e.step(kDt, &w); w.step(kDt); most = maxf(most, length(e.aeroForce(n))); }
        const double v = -double(w.linearVelocity(id).y), want = std::sqrt(2 * 80 * 9.81 / (rho * (0.75 * kPiD / 4 * 49 + 0.25)));
        std::printf("chute: %.2f m/s, formula %.2f, opening shock %.0f N\n", v, want, double(most));
        CHECK(std::fabs(v / want - 1) < 0.02, "%g m/s under the chute, formula %g", v, want);
        CHECK(rotate(w.rotation(id), {0, 1, 0}).y > 0.99f, "it does not hang upright");
        w.destroyBody(id);
        e.step(kDt, &w);
        CHECK(length(e.aeroForce(n)) == 0, "the chute of a body that is gone");
    }
    // A gale over a yard: plywood takes off, an empty drum is moved, a crate of 200 kg and a slab stay; in 3 m/s all stay.
    for (const float speed : {3.0f, 14.0f}) {
        World w;
        w.params.groundPlane = true;
        Environment e(plain({speed, 0, 0}));
        auto put = [&](Vec3 at, Vec3 half, float dens) { BodyDef b; b.position = at; b.density = dens; return w.addBox(b, half); };
        const int ply = put({0, 0.0045f, 0}, {0.6f, 0.0045f, 0.3f}, 600), crate = put({0, 0.4f, 5}, {0.4f, 0.4f, 0.4f}, 390), slab = put({0, 0.05f, 10}, {0.5f, 0.05f, 0.5f}, 2400);
        BodyDef b; b.position = {0, 0.3, 15}; b.density = 70; b.rotation = axisAngle({1, 0, 0}, 1.5707963f);
        const int drum = w.addHull(b, makeCylinderHull(0.3f, 0.45f, 20));
        double high = 0;
        for (int i = 0; i < 300; ++i) { e.step(kDt, &w); w.step(kDt); high = std::max(high, double(w.position(ply).y)); }
        std::printf("wind %.0f m/s: plywood %.1f m on, %.1f m high at most; drum %.1f m; crate %.3f m, slab %.3f m\n", double(speed), w.position(ply).x, high, w.position(drum).x, w.position(crate).x, w.position(slab).x);
        CHECK(std::fabs(w.position(crate).x) < 0.02 && std::fabs(w.position(slab).x) < 0.02, "crate %g m, slab %g m", w.position(crate).x, w.position(slab).x);
        if (speed < 5) CHECK(std::fabs(w.position(ply).x) < 0.05, "plywood moved %g m in a breeze", w.position(ply).x);
        else CHECK(w.position(ply).x > 5 && w.position(drum).x > 3, "plywood %g m, drum %g m", w.position(ply).x, w.position(drum).x);
    }
    // A blast blows a sheet of paper away with the air behind the front, not faster.
    {
        World w;
        w.params.gravity = {};
        Environment e(plain());
        BodyDef b;
        b.position = {5, 10, 0}; b.density = 800;
        const int id = w.addBox(b, {0.00005f, 0.15f, 0.1f});
        e.explode({0, 10, 0}, 4.6e6);
        double most = 0;
        for (int i = 0; i < 30; ++i) { e.step(kDt, &w); w.step(kDt); most = std::max(most, lengthD(w.linearVelocity(id))); }
        const double p = 1e6 / 5 * (0.085 + 0.3 / 5 + 0.8 / 25) / 101325, u = 5 * p / 7 * 343.2 / std::sqrt(1 + 6 * p / 7);   // Sadovsky, Rankine-Hugoniot
        std::printf("paper 5 m from 1 kg of TNT: %.1f m/s, the air behind the front %.1f\n", most, u);
        CHECK(most > 0.5 * u && most < 1.03 * u, "paper at %g m/s, air at %g", most, u);
    }
    // No memory is taken once the scene stands.
    {
        World w;
        w.params.groundPlane = true;
        Environment e(plain({8, 0, 0}));
        e.params.gust = 0.3f;
        for (int i = 0; i < 60; ++i) { BodyDef b; b.position = {double(i % 8), 3.0 + 0.3 * i, double(i / 8)}; b.density = 300; i % 3 ? w.addBox(b, {0.2f, 0.004f, 0.15f}) : w.addSphere(b, 0.1f); }
        for (int i = 0; i < 600; ++i) { e.step(kDt, &w); w.step(kDt); }
        World still;
        still.params.gravity = {};
        BodyDef b; b.density = 100;
        for (int i = 0; i < 40; ++i) { b.position = {2.0 * i, 0, 0}; i % 2 ? still.addBox(b, {0.2f, 0.004f, 0.15f}) : still.addSphere(b, 0.1f); }
        for (int i = 0; i < 60; ++i) { b.position = {3.0 * i, 20, 0}; b.linearVelocity = {0, 0, 10 + 0.5f * float(i % 7)}; still.addBox(b, {0.5f, 0.5f, 0.5f}); }   // more wakes than are kept
        for (int i = 0; i < 30; ++i) e.step(kDt, &still);
        const size_t was = allocations;
        for (int i = 0; i < 60; ++i) e.step(kDt, &still);
        CHECK(allocations == was, "%zu allocations in 60 steps of air", allocations - was);
    }
    return finish("aero_bodies3d");
}
