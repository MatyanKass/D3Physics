// The surface as it is seen: bodies push the water of the grid aside in a dip that is wider than they are; copyHeights and
// copyFlow close it again, so that the water touches the hull at its waterline.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>

#include "d3/physics/d3/water3d.h"
#include "d3/physics/d3/world.h"
#include "check.h"

using namespace d3;
using namespace d3::phys::dim3;

static const float kDt = 1 / 60.0f;

struct Seen { float low = 1e9f, high = -1e9f, onLand = 0, dip = 0; };

// Heights within `reach` m of the middle, against the calm level. onLand: water drawn above ground that is higher than it.
static Seen look(const WaterSurface& s, float level, float reach) {
    std::vector<float> z, flow;
    s.copyHeights(z); s.copyFlow(flow);
    Seen r;
    bool same = true;
    for (int j = 0; j < s.nz(); ++j)
        for (int i = 0; i < s.nx(); ++i) {
            const size_t c = size_t(j * s.nx() + i);
            const float ground = float(s.ground(i, j)), x = (float(i) + 0.5f - 0.5f * float(s.nx())) * s.cell(), y = (float(j) + 0.5f - 0.5f * float(s.nz())) * s.cell();
            same = same && flow[4 * c] == z[c] && std::fabs(z[c] - ground - flow[4 * c + 1]) < 1e-5f;
            if (std::fabs(x) > reach || std::fabs(y) > reach) continue;
            if (ground > level) { r.onLand = std::max(r.onLand, z[c] - ground); continue; }
            if (ground > level - 0.03f) continue;   // films on the shore line
            r.low = std::min(r.low, z[c]); r.high = std::max(r.high, z[c]);
            r.dip = std::max(r.dip, z[c] - ground - s.depth(i, j));
        }
    CHECK(same, "copyFlow shows another surface than copyHeights");
    return r;
}

static void rest(const char* what, float cell, float density, Vec3 half, float bed, float slope, bool fixed) {
    WaterDesc d; d.cell = cell; d.nx = d.nz = int(16 / cell);
    WaterSurface s(d);
    s.setGround([&](double x, double) { return double(bed + slope * float(x)); });
    s.fillLake(-6, 0, 0);
    s.params.damping = 0.5f;   // waves of the start die in seconds
    World w;
    BodyDef b; b.density = density; b.position = {0, fixed ? 0.2 : 0.1, 0};
    if (fixed) b.rotation = axisAngle({0, 0, 1}, 0.1f);
    const int id = w.addBox(b, half);
    BodyDef g; g.type = BodyType::Static; g.position = {0, double(bed) - 0.5, 0};
    if (!fixed) w.addBox(g, {8, 0.5f, 8});
    else for (int q = 0; q < 4; ++q) {   // four posts under it, like wheels
        g.position = w.position(id) + rotate(b.rotation, {q & 1 ? 1.8f : -1.8f, -0.8f, q & 2 ? 0.8f : -0.8f}); g.rotation = b.rotation;
        w.addBox(g, {0.1f, 0.5f, 0.1f});
    }
    for (int i = 0; i < 1800; ++i) { s.step(kDt, &w); w.step(kDt); }
    const float level = float(s.sample(-6, 0).surface);
    const Seen r = look(s, level, 3);
    std::printf("%s, cells of %.3f m: dip of the grid %.0f mm, seen %+.1f .. %+.1f mm, on land %.1f mm\n", what, double(cell), double(r.dip) * 1e3, double(r.low - level) * 1e3, double(r.high - level) * 1e3, double(r.onLand) * 1e3);
    CHECK(r.dip > 0.03f, "%s: the body displaces nothing, the test shows nothing", what);
    const float most = fixed ? 0.008f : 0.003f;   // under a hull that stands in the shallows only films are left, and they hardly flow
    CHECK(r.low > level - most && r.high < level + most, "%s: the water does not touch the body: %g .. %g m", what, double(r.low - level), double(r.high - level));
    CHECK(r.onLand < 0.002f, "%s: %g m of water drawn on land", what, double(r.onLand));
}

// A real hole is deeper than what the body displaces, and stays visible.
static void cavity() {
    WaterDesc d; d.cell = 0.125f; d.nx = d.nz = 96;
    WaterSurface s(d);
    s.setGround([](double, double) { return -4.0; }); s.fillLake(0, 0, 0);
    World w;
    BodyDef b; b.density = 3000; b.position = {0, 0.8, 0}; b.linearVelocity = {0, -9, 0};
    w.addSphere(b, 0.4f);
    float low = 0;
    std::vector<float> z;
    for (int i = 0; i < 60; ++i) { s.step(kDt, &w); w.step(kDt); s.copyHeights(z); low = std::min(low, *std::min_element(z.begin(), z.end())); }
    std::printf("a ball at 9 m/s: hole of %.2f m\n", double(-low));
    CHECK(low < -0.3f, "the hole of a fast body is not seen: %g m", double(low));
}

int main() {
    for (float cell : {0.25f, 0.125f}) {
        rest("floating box", cell, 400, {0.6f, 0.3f, 1.2f}, -2, 0, false);
        rest("raft", cell, 300, {1.5f, 0.12f, 1.5f}, -2, 0, false);
        rest("sunken box", cell, 2500, {0.5f, 0.3f, 0.5f}, -1.5f, 0, false);
        rest("car on the shore", cell, 700, {2.1f, 0.3f, 0.9f}, -0.15f, 0.1f, true);
    }
    cavity();
    return finish("water3d_drawn");
}
