// A hull in the way of the water: a bow wave before it, a trough behind it, the same whether the body moves or the water does;
// nothing flows through a hull that stands on the ground; and no column of water stands anywhere, however rough it gets.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>

#include "d3/physics/d3/water3d.h"
#include "d3/physics/d3/world.h"
#include "check.h"

using namespace d3;
using namespace d3::phys::dim3;

static const float kDt = 1 / 60.0f, kG = 9.81f;

struct Seen { float bow = -9, stern = -9, drag = 0; };

// Box 4.2 x 0.6 x 1.8 m, bottom 0.4 m under water 1.6 m deep. It goes at u, or it is held and the water comes at -u.
// Measured after 1.7 s and before the edges are felt.
static Seen box(float cell, float u, float tilt, bool water, float bowWave) {
    WaterDesc d; d.cell = cell; d.nx = int(64 / cell) / 16 * 16; d.nz = int(16 / cell) / 16 * 16;
    WaterSurface s(d);
    s.params.breaking = true; s.params.bowWave = bowWave; s.params.damping = 0; s.params.bedFriction = 0;
    s.setGround([](double, double) { return -1.6; });
    s.fillLake(0, 0, 0);
    if (water) s.push(0, 0, 1000, {-u, 0, 0});
    World w;
    BodyDef b; b.density = 700; b.position = {water ? 0 : double(-1.2f * u), -0.1, 0}; b.rotation = axisAngle({0, 0, 1}, tilt);
    const int id = w.addBox(b, {2.1f, 0.3f, 0.9f});
    Seen r;
    for (int i = 0; i < 150; ++i) {
        const double x = b.position.x + (water ? 0 : double(u * float(i) * kDt));
        w.setTransform(id, {x, b.position.y, 0}, b.rotation); w.setLinearVelocity(id, {water ? 0 : u, 0, 0}); w.setAngularVelocity(id, {});
        s.step(kDt, &w);
        const float drag = -s.bodyWater(id).force.x;
        w.step(kDt);
        if (i < 100) continue;
        r.drag += drag / 50;
        for (int j = 0; j < s.nz(); ++j)
            for (int k = 0; k < s.nx(); ++k) {
                const float px = float((k + 0.5 - 0.5 * s.nx()) * double(cell) - x), pz = float((j + 0.5 - 0.5 * s.nz()) * double(cell)), y = float(s.ground(k, j)) + s.depth(k, j);
                if (std::fabs(pz) < 0.9f && px > 2.1f && px < 4) r.bow = std::max(r.bow, y);
                if (std::fabs(pz) < 0.9f && px < -1 && px > -4.5f) r.stern = std::max(r.stern, y);
            }
    }
    return r;
}

static void sameEitherWay() {
    for (float cell : {0.25f, 0.125f})
        for (float u : {2.2f, 4.0f}) {
            const Seen held = box(cell, u, 0, true, 1), towed = box(cell, u, 0, false, 1), quiet = box(cell, u, 0, false, 0);
            const float head = u * u / (2 * kG);
            std::printf("%.1f m/s, cells of %.3f m, v^2/2g %.2f m: held bow %.2f drag %.0f; towed bow %.2f drag %.0f stern %.2f; bowWave 0: bow %.2f drag %.0f\n", double(u), double(cell), double(head), double(held.bow), double(held.drag), double(towed.bow),
                        double(towed.drag), double(towed.stern), double(quiet.bow), double(quiet.drag));
            CHECK(std::fabs(towed.drag - held.drag) < 0.12f * held.drag, "drag %g N towed, %g N held", double(towed.drag), double(held.drag));
            CHECK(std::fabs(towed.bow - held.bow) < 0.06f, "bow wave %g m towed, %g m held", double(towed.bow), double(held.bow));
            CHECK(towed.bow < 1.1f * head, "a bow wave of %g m, above v^2 / 2g", double(towed.bow));
        }
}

// The hill behind a box that is dragged nose down, when the start is forgotten; and the finer grid must not make it worse.
static void stern() {
    float hill[2];
    int n = 0;
    for (float cell : {0.25f, 0.125f}) {
        const float u = 2.2f;
        WaterDesc d; d.cell = cell; d.nx = int(48 / cell) / 16 * 16; d.nz = int(20 / cell) / 16 * 16;
        WaterSurface s(d);
        s.params.breaking = true; s.params.bowWave = 1;
        s.setGround([](double, double) { return -1.6; });
        s.fillLake(0, 0, 0);
        World w;
        BodyDef b; b.density = 700; b.position = {-18, -0.1, 0}; b.rotation = axisAngle({0, 0, 1}, -0.25f);
        const int id = w.addBox(b, {2.1f, 0.3f, 0.9f});
        float& most = hill[n++] = 0;
        for (int i = 0; i < 920; ++i) {
            const double x = -18 + double(u * float(i) * kDt);
            w.setTransform(id, {x, b.position.y, 0}, b.rotation); w.setLinearVelocity(id, {u, 0, 0}); w.setAngularVelocity(id, {});
            s.step(kDt, &w); w.step(kDt);
            if (i < 460) continue;
            for (int j = 0; j < s.nz(); ++j)
                for (int k = 0; k < s.nx(); ++k) {
                    const float px = float((k + 0.5 - 0.5 * s.nx()) * double(cell) - x), pz = float((j + 0.5 - 0.5 * s.nz()) * double(cell));
                    if (std::fabs(pz) < 0.9f && px < -1 && px > -4.5f) most = std::max(most, float(s.ground(k, j)) + s.depth(k, j));
                }
        }
    }
    std::printf("nose down at 2.2 m/s: hill behind %.2f m with cells of 0.25 m, %.2f m with 0.125 m; v^2/2g 0.25 m\n", double(hill[0]), double(hill[1]));
    CHECK(hill[0] < 0.25f * 1.3f && hill[1] < 0.25f * 1.3f, "a hill of %g and %g m", double(hill[0]), double(hill[1]));
    CHECK(hill[1] < hill[0] + 0.04f, "the finer grid makes the hill higher: %g m, %g m", double(hill[1]), double(hill[0]));
}

// A box of 4 x 2 m stands on the ground of a stream 0.8 m deep and rises out of it.
static void blocked() {
    for (float cell : {0.25f, 0.125f}) {
        WaterDesc d; d.cell = cell; d.nx = int(64 / cell) / 16 * 16; d.nz = int(24 / cell) / 16 * 16;
        WaterSurface s(d);
        s.params.damping = 0; s.params.bedFriction = 0; s.params.breaking = true; s.params.bowWave = 1;
        s.setGround([](double, double) { return -0.8; });
        s.fillLake(0, 0, 0);
        const float u = 2;
        s.push(0, 0, 1000, {u, 0, 0});
        World w;
        BodyDef b; b.density = 2000; b.position = {0, 0.2, 0};
        const int id = w.addBox(b, {2, 1, 1});
        double through = 0, before = 0;
        for (int i = 0; i < 180; ++i) {
            w.setTransform(id, b.position, b.rotation); w.setLinearVelocity(id, {}); w.setAngularVelocity(id, {});
            s.step(kDt, &w); w.step(kDt);
            if (i < 120) continue;
            float up = -9;
            for (int j = 0; j < s.nz(); ++j) {
                if (std::fabs((j + 0.5 - 0.5 * s.nz()) * double(cell)) > 1) continue;
                const int m = s.nx() / 2;
                through += double(s.velocity(m, j).x * s.depth(m, j) * cell) / (60 * double(u) * 0.8 * 2);
                for (int k = m - int(3.2f / cell); k < m - int(2 / cell); ++k) up = std::max(up, float(s.ground(k, j)) + s.depth(k, j));
            }
            before += double(up) / 60;
        }
        std::printf("box on the ground of a stream, cells of %.3f m: %.0f %% of the stream goes through it, %.2f m piled up before it, v^2/2g %.2f m\n", double(cell), 100 * through, before, double(u * u / (2 * kG)));
        CHECK(std::fabs(through) < 0.12, "%g of the stream goes through a hull", through);
        CHECK(before > 0.05 && before < 1.3 * double(u * u / (2 * kG)), "piled up: %g m", before);
    }
}

// Heavy boxes and balls fall and shoot into a pond, blasts press on it: nowhere may a cell stand higher over all four
// neighbours than a front may be steep. Judged is the head: water and what bodies displace.
static void rough() {
    for (float cell : {0.25f, 0.125f}) {
        WaterDesc d; d.cell = cell; d.nx = d.nz = int(16 / cell);
        WaterSurface s(d);
        s.params.breaking = true; s.params.bowWave = 1; s.params.bowSpray = 0.1f;
        s.setGround([](double x, double z) { return -1.6 + 0.02 * (x * x + z * z) * 0.6; });
        s.fillLake(0, 0, 0);
        const int64_t balance = s.volumeUnits() - s.inflowUnits();
        World w;
        BodyDef b; b.density = 700; b.position = {-6, 0.6, 0}; b.linearVelocity = {25, -2, 3};
        w.addBox(b, {2.1f, 0.3f, 0.9f});
        std::vector<float> z;
        int hidden = 0;
        const auto covered = [&](int x, int y) { return w.raycast({(x + 0.5) * double(cell) - 8, 5, (y + 0.5) * double(cell) - 8}, {0, -8, 0}).hit; };
        float most = 0, high = 0;
        for (int i = 0; i < 400; ++i) {
            if (i % 50 == 25) { BodyDef q; q.density = 1500; q.bullet = true; q.position = {-5, 4, double(i / 50 - 4)}; q.linearVelocity = {20, -20, 0}; w.addSphere(q, 0.3f); }
            if (i % 130 == 100) s.pressure(2, 1, 4, 20000);
            s.step(kDt, &w); w.step(kDt);
            // free water only: under a body the grid has a dip on purpose
            s.copyHeights(z);
            const auto at = [&](int x, int y) { return z[size_t(y * s.nx() + x)]; };
            for (int y = 1; y + 1 < s.nz(); ++y)
                for (int x = 1; x + 1 < s.nx(); ++x) {
                    if (s.depth(x, y) <= 0) continue;
                    const float over = at(x, y) - std::max({at(x - 1, y), at(x + 1, y), at(x, y - 1), at(x, y + 1)});
                    if (over > s.params.breakSlope * cell && covered(x, y) && covered(x - 1, y) && covered(x + 1, y) && covered(x, y - 1) && covered(x, y + 1)) { ++hidden; continue; }
                    most = std::max(most, over);
                    high = std::max(high, at(x, y));
                }
        }
        std::printf("rough water, cells of %.3f m: a cell stands at most %.3f m over all its neighbours, limit %.3f m; highest water %.2f m; %d more hidden under bodies\n", double(cell), double(most), double(s.params.breakSlope * cell), double(high), hidden);
        CHECK(hidden < 20 && most < 1.05f * s.params.breakSlope * cell, "a column of %g m", double(most));
        CHECK(s.volumeUnits() - s.inflowUnits() == balance, "the water is not all there");
    }
}

int main() {
    sameEitherWay();
    stern();
    blocked();
    rough();
    return finish("water3d_bow");
}
