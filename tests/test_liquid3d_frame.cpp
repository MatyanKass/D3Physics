// A box of liquid that goes with something that moves (LiquidFrame): the slope of a truck that brakes, the paraboloid of a
// turntable, a rolling ball of water for the Coriolis force, and walls of boxes that hold.
#include <chrono>
#include <cinttypes>
#include <cmath>
#include <cstdio>

#include "check.h"
#include "d3/physics/d3/liquid3d.h"

using namespace d3;
using namespace d3::phys::dim3;

static const float kDt = 1 / 60.0f;

// The bed of a pickup: 1.59 x 1.61 x 0.49 m, two wheel boxes, walls to the rim and a way out over them.
static Liquid bed(float cell, double water) {
    LiquidDesc d;
    const double wide = 1.59, along = 1.61, edge = 2.0 * double(cell);
    d.cell = cell; d.nx = int(std::ceil((wide + 2 * edge) / double(cell))); d.nz = int(std::ceil((along + 2 * edge) / double(cell))); d.ny = int(std::ceil(0.8 / double(cell)));
    d.origin = {-0.5 * d.nx * double(cell), 0, -0.5 * d.nz * double(cell)}; d.maxParticles = 60000;
    Liquid l(d);
    const double x = 0.5 * wide, z = 0.5 * along, far = 3, rim = 0.49;
    l.setBoxes({{{-far, -1, -far}, {-x, rim, far}}, {{x, -1, -far}, {far, rim, far}}, {{-far, -1, -far}, {far, rim, -z}}, {{-far, -1, z}, {far, 9, far}},
                {{-x, -1, -0.26}, {-x + 0.22, 0.15, 0.56}}, {{x - 0.22, -1, -0.26}, {x, 0.15, 0.56}}});
    l.fill({-x, 0, -z}, {x, water, z}, [&](const DVec3& p) { return !(std::fabs(p.x) > x - 0.22 && p.z > -0.26 && p.z < 0.56 && p.y < 0.15); });
    l.params.frame.on = true; l.params.frame.pull = {0, -9.81f, 0};
    return l;
}
// The plane that fits the tops of the columns: slopes along x and z.
static void slopes(const Liquid& l, double half, double& sx, double& sz) {
    double m = 0, x1 = 0, z1 = 0, y1 = 0, xx = 0, zz = 0, xy = 0, zy = 0;
    const LiquidDesc& d = l.desc();
    for (int k = 0; k < d.nz; ++k) for (int i = 0; i < d.nx; ++i) {
        const double x = d.origin.x + (i + 0.5) * double(d.cell), z = d.origin.z + (k + 0.5) * double(d.cell);
        if (std::fabs(x) > half || std::fabs(z) > half) continue;
        double h = 0; for (int j = 0; j < d.ny; ++j) h += double(std::min(1.0f, l.fillAt(i, j, k)));
        h *= double(d.cell);
        m += 1; x1 += x; z1 += z; y1 += h; xx += x * x; zz += z * z; xy += x * h; zy += z * h;
    }
    sx = (xy / m - x1 * y1 / m / m) / (xx / m - x1 * x1 / m / m); sz = (zy / m - z1 * y1 / m / m) / (zz / m - z1 * z1 / m / m);
}

static void testBrakes() {
    Liquid l = bed(0.07f, 0.24);
    const int64_t n = l.volumeUnits();
    for (int a = 0; a < 2; ++a) {
        const Vec3 pull = a ? Vec3{1.5f, -9.81f, 0} : Vec3{0, -9.81f, 2.0f};
        l.params.frame.pull = pull;
        double sx = 0, sz = 0, mx = 0, mz = 0;
        for (int s = 0; s < 900; ++s) { l.step(kDt); if (s >= 600) { slopes(l, 0.5, sx, sz); mx += sx / 300; mz += sz / 300; } }
        std::printf("pull %.2f %.2f: slopes %.4f %.4f, expected %.4f %.4f; fastest %.3f m/s\n", double(pull.x), double(pull.z), mx, mz, double(pull.x) / 9.81, double(pull.z) / 9.81, double(l.stats().maxSpeed));
        CHECK(std::fabs(mx - double(pull.x) / 9.81) < 0.02, "slope x %f", mx); CHECK(std::fabs(mz - double(pull.z) / 9.81) < 0.02, "slope z %f", mz);
    }
    CHECK(l.volumeUnits() == n, "volume %lld", (long long)l.volumeUnits());
    int out = 0;
    for (int i = 0; i < l.count(); ++i) { const DVec3 p = l.position(i); out += p.y < 0.45 && (std::fabs(p.x) > 0.83 || std::fabs(p.z) > 0.84); }
    CHECK(out == 0, "%d particles in the walls", out);
}
// On a turntable the surface is a paraboloid, y = w^2 r^2 / 2g + const.
static void testTurns() {
    LiquidDesc d; d.nx = d.nz = 24; d.ny = 12; d.cell = 0.07f; d.origin = {-0.84, 0, -0.84};
    Liquid l(d);
    l.fill({-1, 0, -1}, {1, 0.4, 1});
    l.params.frame.on = true; l.params.frame.pull = {0, -9.81f, 0};
    const float w = 1.8f;
    double curve = 0;
    for (int s = 0; s < 900; ++s) {
        l.params.frame.spin = {0, w, 0};   // the water turns with it from the start: walls without friction would take minutes to drag it along
        l.step(kDt);
        if (s < 600) continue;
        double m = 0, r1 = 0, y1 = 0, rr = 0, ry = 0;   // height against r^2
        for (int k = 0; k < d.nz; ++k) for (int i = 0; i < d.nx; ++i) {
            const double x = d.origin.x + (i + 0.5) * 0.07, z = d.origin.z + (k + 0.5) * 0.07, r = x * x + z * z;
            double h = 0; for (int j = 0; j < d.ny; ++j) h += double(std::min(1.0f, l.fillAt(i, j, k))) * 0.07;
            m += 1; r1 += r; y1 += h; rr += r * r; ry += r * h;
        }
        curve += (ry / m - r1 * y1 / m / m) / (rr / m - r1 * r1 / m / m) / 300;
    }
    std::printf("turntable: %.4f r^2, expected %.4f\n", curve, double(w * w) / (2 * 9.81));
    CHECK(std::fabs(curve / (double(w * w) / (2 * 9.81)) - 1) < 0.08, "curve %f", curve);
}
// Nothing pulls: water thrown in a turning box flies straight for one who stands outside.
static void testStraight() {
    LiquidDesc d; d.nx = d.nz = 32; d.ny = 12; d.cell = 0.1f; d.origin = {-1.6, 0, -1.6};
    Liquid l(d);
    const Vec3 v0{1.2f, 0, 0}; const float w = 1.5f;
    l.fill({-0.8, 0.4, -0.2}, {-0.4, 0.8, 0.2}, {}, [&](const DVec3& p) { return v0 - cross(Vec3{0, w, 0}, Vec3{float(p.x), 0, float(p.z)}); });
    l.params.frame.on = true; l.params.frame.spin = {0, w, 0};
    for (int s = 0; s < 60; ++s) l.step(kDt);
    double x = 0, z = 0;
    for (int i = 0; i < l.count(); ++i) { const DVec3 p = l.position(i); x += p.x / l.count(); z += p.z / l.count(); }
    const double t = double(w), X = x * std::cos(t) + z * std::sin(t), Z = -x * std::sin(t) + z * std::cos(t);   // back into the axes at rest
    std::printf("straight: %.3f %.3f, expected %.3f 0\n", X, Z, -0.6 + 1.2);
    CHECK(std::fabs(X - 0.6) < 0.06 && std::fabs(Z) < 0.06 /* 5 % of its way in 60 steps */, "it is at %f %f", X, Z);
}
static void cost() {
    for (float cell : {0.07f, 0.08f}) for (double water : {0.1, 0.24, 0.45}) {
        Liquid l = bed(cell, water);
        l.params.frame.pull = {1.5f, -9.81f, 1};
        float ms[6] = {};
        for (int s = 0; s < 240; ++s) {
            l.params.frame.pull = {s / 40 % 2 ? 2.5f : -2.5f, -9.81f, 1};
            l.step(kDt); const LiquidStats& q = l.stats();
            const float v[6] = {q.msSort, q.msToGrid, q.msSolid, q.msPressure, q.msToParticles, q.msTotal}; for (int a = 0; a < 6; ++a) ms[a] += v[a] / 240;
        }
        std::printf("cell %.2f, %.2f m: %d particles, %dx%dx%d, sub %d it %d: sort %.2f grid %.2f solid %.2f pressure %.2f back %.2f all %.2f ms\n", double(cell), water, l.count(), l.desc().nx, l.desc().ny, l.desc().nz, l.stats().substeps, l.stats().iterations,
                    double(ms[0]), double(ms[1]), double(ms[2]), double(ms[3]), double(ms[4]), double(ms[5]));
    }
}

int main() { testBrakes(); testTurns(); testStraight(); cost(); return finish("liquid3d_frame"); }
