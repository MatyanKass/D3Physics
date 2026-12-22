// 3D destruction, structures: loads against beam formulas, walls that stand for ever, bridges that
// lose a pillar, holes in walls, voxels that fall, compounds built in one go.
#include <algorithm>
#include <cinttypes>
#include <cmath>
#include <memory>
#include <vector>

#include "../d3physics/src/d3/world_impl.h"
#include "check.h"
#include "d3/core/jobs.h"
#include "d3/core/math.h"
#include "d3/physics/d3/fracture.h"

using namespace d3;
using namespace d3::phys::dim3;

static const float kDt = 1 / 60.0f;

namespace {
double totalMass(const World& w) { double m = 0; for (int b : w.bodies()) if (w.bodyType(b) == BodyType::Dynamic) m += double(w.mass(b)); return m; }
// Volume times density of the pieces of a body.
double pieceMass(const World& w, const Fracture& f, int body, double density) {
    double m = 0;
    PieceInfo p;
    for (int s : w.shapes(body)) if (f.piece(s, p)) m += double(massOf(Convex{ShapeType::Hull, {}, 0, p.hull.get()}, float(density)).mass);
    return m;
}
int bridge(Fracture& f, int span, bool twoPillars, float pillarX, const BreakableDef& how) {
    // a deck of `span` blocks of 1 m, 0.6 m high, on pillars of three blocks
    std::vector<PieceDef> p;
    PieceDef d;
    auto pillar = [&](float x) { d.half = {0.6f, 0.5f, 0.5f}; for (int i = 0; i < 3; ++i) { d.position = {x, 0.5f + float(i), 0}; p.push_back(d); } };
    d.half = {0.5f, 0.3f, 0.5f};
    for (int i = 0; i < span; ++i) { d.position = {float(i) - 0.5f * float(span - 1), 3.3f, 0}; p.push_back(d); }
    pillar(-pillarX);
    if (twoPillars) pillar(pillarX);
    BodyDef bd; bd.type = BodyType::Static; bd.density = 2400;
    return f.addStructure(bd, p, how);
}
}  // namespace

int main() {
    // 1. A cantilever of n cubes out of a wall. Bending stress at the root: 3 rho g L^2 / h; the bond is
    //    half a cube away from the first centre, but it feels the whole beam. The solver must hit it.
    for (int n : {1, 3, 8, 20}) {
        World w;
        Fracture f(w);
        const float h = 0.5f, rho = 2500, g = 9.81f, L = h * float(n);
        std::vector<PieceDef> p;
        for (int i = 0; i < n; ++i) { PieceDef d; d.half = {h / 2, h / 2, h / 2}; d.position = {h * (float(i) + 0.5f), 0, 0}; p.push_back(d); }
        BreakableDef how; how.material = kFractureConcrete; how.standsAsBuilt = false;
        how.anchor = {{-1, -1, -1}, {0, 1, 1}};
        BodyDef bd; bd.type = BodyType::Static; bd.density = rho;
        const int b = f.addStructure(bd, p, how);
        CHECK(f.isStructure(b) && f.bonds(b).size() == size_t(n), "cantilever: %zu bonds, expected %d", f.bonds(b).size(), n);
        const float stress = 3 * rho * g * L * L / h, want = stress / f.material(kFractureConcrete).tension, got = f.load(b);
        CHECK(std::fabs(got / want - 1) < 2e-3f, "cantilever of %d: load %g, formula %g", n, double(got), double(want));
        // it breaks exactly when the formula says so
        for (float k : {1.02f, 0.98f}) {
            World w2; Fracture f2(w2);
            f2.params.strength = want * k;  // just enough, not quite enough
            const int c = f2.addStructure(bd, p, how);
            (void)c;
            int broken = 0;
            for (int i = 0; i < 90; ++i) { w2.step(kDt); f2.step(kDt); broken += f2.stats().bondsBroken; }
            CHECK((broken > 0) == (k < 1), "cantilever of %d at %.2f of the strength it needs: %d bonds broken", n, double(k), broken);
        }
    }
    // 2. A column: compression rho g H at the foot, no matter how it is cut up.
    {
        World w; Fracture f(w);
        std::vector<PieceDef> p;
        for (int i = 0; i < 12; ++i) for (int k = 0; k < 2; ++k) { PieceDef d; d.half = {0.25f, 0.5f, 0.5f}; d.position = {k ? 0.25f : -0.25f, 0.5f + float(i), 0}; p.push_back(d); }
        BreakableDef how; how.standsAsBuilt = false;
        BodyDef bd; bd.type = BodyType::Static; bd.density = 2500;
        const int b = f.addStructure(bd, p, how);
        const float want = 2500 * 9.81f * 12 / f.material(kFractureConcrete).compression, got = f.load(b);
        CHECK(std::fabs(got / want - 1) < 0.02f, "column: load %g, rho g H says %g", double(got), double(want));
    }
    // 3. Untouched things stand for ever and cost nothing: no stress work, no change, no movement.
    {
        World w; w.params.groundPlane = true;
        Fracture f(w);
        BodyDef bd; bd.type = BodyType::Static; bd.density = 1900;
        const int wall = f.addBrickWall(bd, 5, 3, {0.125f, 0.0375f, 0.06f}, f.brickWork());
        bd.position = {0, 0, 10};
        BreakableDef how;
        const int arch = bridge(f, 9, true, 4, how);
        CHECK(wall >= 0 && arch >= 0 && w.shapes(wall).size() > 700, "a wall of %zu bricks", w.shapes(wall).size());
        const size_t shapes = w.shapes(wall).size() + w.shapes(arch).size();
        BodyDef box; box.position = {0, 3.95f, 10}; const int load = w.addBox(box, {0.3f, 0.3f, 0.3f});  // a box is put on the deck
        for (int i = 0; i < 300; ++i) { w.step(kDt); f.step(kDt); }
        int work = 0;
        for (int i = 0; i < 1500; ++i) { w.step(kDt); f.step(kDt); work += f.stats().bondVisits + f.stats().solving + f.stats().cells + f.stats().bondsBroken; }
        CHECK(work == 0, "a structure at rest makes work: %d", work);
        CHECK(w.shapes(wall).size() + w.shapes(arch).size() == shapes && w.bodyCount() == 3, "something fell off: %d bodies", w.bodyCount());
        CHECK(!w.isAwake(load) && w.awakeCount() == 0, "somebody is awake");
    }
    // 4. A bridge on two pillars: take one away and the half it held comes down, the other half stands.
    //    A light hit on a pillar does nothing, a heavy one starts it all.
    {
        BreakableDef how; how.material = kFractureConcrete;
        World w; w.params.groundPlane = true;
        Fracture f(w);
        const int b = bridge(f, 11, true, 3, how);
        const double mass = pieceMass(w, f, b, 2400);
        CHECK(std::fabs(mass - 2400 * (11 * 0.6 + 6 * 1.2)) < 0.1, "bridge weighs %g", mass);
        f.breakBonds(b, DVec3{Vec3{3, 1, 0}}, 0.2f);
        f.breakBonds(b, DVec3{Vec3{3, 3, 0}}, 0.2f);
        double dust = 0;
        for (int i = 0; i < 400; ++i) { w.step(kDt); f.step(kDt); for (const DustEvent& d : f.dust()) dust += double(d.mass); }
        CHECK(f.isStructure(b), "the other half is gone too");
        float right = -10, left = -10;
        for (int s : w.shapes(b)) {
            PieceInfo p; f.piece(s, p);
            // where the shape is: position of its first corner
            const ShapeDef d = [&] { ShapeDef k; const Shape& sh = w.data().shapes[size_t(slotOf(s))]; k.position = sh.userPosition; return k; }();
            if (d.position.y > 2) { right = std::max(right, d.position.x); left = std::max(left, -d.position.x); }
        }
        CHECK(right < 3 && left > 4, "deck still reaches from %g to %g without the right pillar", double(-left), double(right));
        CHECK(w.bodyCount() > 3, "%d bodies: nothing fell", w.bodyCount());
        CHECK(std::fabs((totalMass(w) + pieceMass(w, f, b, 2400) + dust) / mass - 1) < 1e-4, "mass %g + %g + %g, was %g", totalMass(w), pieceMass(w, f, b, 2400), dust, mass);
    }
    // 5. Progressive collapse is limited per step, and a limit of 0 means that loads break nothing.
    for (int chain : {0, 2}) {
        World w; w.params.groundPlane = true;
        Fracture f(w);
        f.params.chainPerStep = chain;
        const int b = bridge(f, 13, true, 5, BreakableDef{});
        f.breakBonds(b, DVec3{Vec3{5, 0, 0}}, 0.2f);
        int most = 0, all = 0;
        for (int i = 0; i < 200; ++i) { w.step(kDt); f.step(kDt); most = std::max(most, f.stats().bondsBroken); all += f.stats().bondsBroken; }
        if (chain == 0) CHECK(all == 0 && w.bodyCount() == 1, "no chain allowed, %d bonds broke", all);
        else CHECK(all > 0, "a bridge of 13 m on one pillar at its end stands");
        (void)most;
    }
    // 6. A cannon ball through a wall: a hole, the wall stands. A car: a big hole, the car goes through.
    {
        World w; w.params.groundPlane = true;
        Fracture f(w);
        BodyDef bd; bd.type = BodyType::Static; bd.density = 1900;
        const int wall = f.addBrickWall(bd, 6, 3, {0.15f, 0.075f, 0.1f}, f.brickWork());
        const size_t before = w.shapes(wall).size();
        const double mass = pieceMass(w, f, wall, 1900);
        for (int i = 0; i < 30; ++i) { w.step(kDt); f.step(kDt); }
        CHECK(f.stats().bondVisits == 0, "a wall nobody touched is being worked on");
        BodyDef ball; ball.position = {0.4f, 1.6f, 3}; ball.linearVelocity = {0, 0, -60}; ball.density = 7800;
        const int shot = w.addSphere(ball, 0.1f);
        const float ballMass = w.mass(shot);
        double dust = 0;
        auto run = [&](int steps) { for (int i = 0; i < steps; ++i) { w.step(kDt); f.step(kDt); for (const DustEvent& d : f.dust()) dust += double(d.mass); } };
        run(20);
        const float speed = w.linearVelocity(shot).z;
        run(200);
        const size_t hole = before - w.shapes(wall).size();
        CHECK(hole >= 1 && hole < before / 5, "the ball took %zu of %zu bricks", hole, before);
        CHECK(f.isStructure(wall), "the wall fell over from a cannon ball");
        CHECK(speed < -5 && speed > -59, "the ball goes on with %g m/s of 60", double(speed));
        BodyDef cd; cd.position = {0, 0.75f, 6}; cd.linearVelocity = {0, 0, -20};
        const int car = w.addBox(cd, {0.9f, 0.6f, 2});
        w.setMass(car, 1500);
        run(90);
        CHECK(w.position(car).z < 0 && w.linearVelocity(car).z > -20, "the car is at z = %g with %g m/s", double(w.position(car).z), double(w.linearVelocity(car).z));
        CHECK(before - w.shapes(wall).size() > hole + 20, "the car broke only %zu bricks out", before - w.shapes(wall).size() - hole);
        run(300);
        if (f.debrisCount() < f.params.maxDebris) CHECK(std::fabs((totalMass(w) - double(ballMass) - 1500 + pieceMass(w, f, wall, 1900) + dust) / mass - 1) < 1e-4, "mass of the wall: %g now, %g before", totalMass(w) - double(ballMass) - 1500 + pieceMass(w, f, wall, 1900) + dust, mass);
    }
    // 7. The same slabs glued with plain concrete and with reinforced concrete, the same ball: tough
    //    bonds hold what brittle ones do not.
    {
        size_t lost[2] = {0, 0};
        for (int tough = 0; tough < 2; ++tough) {
            World w; w.params.groundPlane = true;
            Fracture f(w);
            BodyDef bd; bd.type = BodyType::Static; bd.density = 2400;
            BreakableDef how; how.material = how.bond = tough ? kFractureReinforced : kFractureConcrete;
            const int wall = f.addBrickWall(bd, 6, 3, {0.25f, 0.25f, 0.15f}, how);
            const size_t before = w.shapes(wall).size();
            BodyDef ball; ball.position = {0, 1.6f, 2}; ball.linearVelocity = {0, 0, -30}; ball.density = 7800;
            w.addSphere(ball, 0.2f);
            for (int i = 0; i < 120; ++i) { w.step(kDt); f.step(kDt); }
            int whole = 0;
            for (int s : w.shapes(wall)) { PieceInfo p; if (f.piece(s, p)) whole += p.generation == 0 && length(p.origin) == 0; }
            lost[tough] = before - size_t(whole);
        }
        CHECK(lost[0] >= 3 && lost[1] < lost[0], "blocks lost: %zu of plain, %zu of reinforced concrete", lost[0], lost[1]);
        std::printf("a ball of 260 kg at 30 m/s breaks %zu blocks out of plain, %zu out of reinforced concrete\n", lost[0], lost[1]);
    }
    // 8. A hit on a thick slab cuts out only a crater, on a thin one a hole; the rest is few convex parts.
    for (float thick : {0.5f, 0.06f}) {
        World w; w.params.gravity = {};
        Fracture f(w); f.params.minPiece = 0;
        BodyDef bd; bd.type = BodyType::Static; bd.density = 2400;
        PieceDef slab; slab.half = {2, 2, thick / 2};
        BreakableDef how; how.anchor = {{-3, -3, -1}, {-1.95f, 3, 1}};
        const int b = f.addStructure(bd, {slab}, how);
        const double mass = 2400 * 16 * double(thick);
        f.hit(b, -1, DVec3{Vec3{0.3f, 0.2f, thick / 2}}, {0, 0, -1}, thick > 0.1f ? 4000.0f : 900.0f);
        f.step(kDt);
        CHECK(f.cracks().size() == 1 && f.cracks()[0].pieces > 1 && f.cracks()[0].energy <= (thick > 0.1f ? 4000.0f : 900.0f), "slab: no crack, or more expensive than the hit");
        CHECK(f.isStructure(b) && w.shapes(b).size() >= 3 && w.shapes(b).size() <= 7, "slab of %g m: the rest is %zu convex parts", double(thick), w.shapes(b).size());
        const double rest = pieceMass(w, f, b, 2400);
        CHECK(std::fabs((rest + totalMass(w)) / mass - 1) < 1e-5 && totalMass(w) < 0.05 * mass, "slab: %g kg stay, %g kg fly, had %g", rest, totalMass(w), mass);
        // take the debris away and look through the hole
        for (int x : w.bodies()) if (x != b) w.destroyBody(x);
        const RayHit look = w.raycast(DVec3{Vec3{0.3f, 0.2f, 3}}, {0, 0, -6});
        CHECK(look.hit == (thick > 0.1f), "slab of %g m: %s", double(thick), look.hit ? "no hole" : "a hole right through");
    }
    // 9. Blast: more bricks go near the charge; the queue works through it with a limit per step.
    {
        World w; w.params.groundPlane = true;
        Fracture f(w); f.params.maxPiecesPerStep = 50;
        BodyDef bd; bd.type = BodyType::Static; bd.density = 1900;
        const int wall = f.addBrickWall(bd, 6, 3, {0.15f, 0.075f, 0.1f}, f.brickWork());
        const size_t before = w.shapes(wall).size();
        f.blast(DVec3{Vec3{0, 1.5f, 0.6f}}, 1.6f, 60000, 300);
        int most = 0;
        for (int i = 0; i < 120; ++i) { w.step(kDt); f.step(kDt); most = std::max(most, f.stats().cells); }
        CHECK(w.shapes(wall).size() < before - 10 && most <= 50, "blast: %zu of %zu bricks left, %d cells in one step", w.shapes(wall).size(), before, most);
        CHECK(f.stats().waiting == 0, "%d hits still wait after 2 s", f.stats().waiting);
        CHECK(std::isfinite(w.kineticEnergy()), "energy is not a number");
    }
    // 10. Voxels: a tower with a balcony. Cut the neck and the top falls as one body; its mass and place
    //    are those of the cells.
    {
        World w;
        Fracture f(w);
        auto grid = std::make_shared<VoxelGrid>();
        grid->nx = 9; grid->ny = 12; grid->nz = 9; grid->cell = 0.25f;
        grid->solid.assign(9 * 12 * 9, 0);
        auto set = [&](int x, int y, int z, uint8_t m) { grid->solid[size_t(x + 9 * (y + 12 * z))] = m; };
        for (int x = 0; x < 9; ++x) for (int z = 0; z < 9; ++z) set(x, 0, z, 1);
        for (int y = 1; y < 8; ++y) set(4, y, 4, 2);
        int top = 0; Vec3 mid;
        for (int x = 2; x < 7; ++x) for (int y = 8; y < 11; ++y) for (int z = 2; z < 7; ++z) { set(x, y, z, uint8_t(y == 9 ? 4 : 3)); ++top; mid += Vec3{float(x) + 0.5f, float(y) + 0.5f, float(z) + 0.5f} * 0.25f; }
        BodyDef bd; bd.type = BodyType::Static; bd.position = {10, 2, -4};
        const int v = w.addVoxels(bd, grid);
        const int shape = w.shapes(v)[0];
        const auto none = f.carveVoxels(shape, DVec3{Vec3{0, 50, 0}}, 1);
        CHECK(none.removed == 0 && none.bodies.empty(), "carved in the empty air");
        const auto floor = f.carveVoxels(shape, DVec3{Vec3{10.1f, 2.1f, -3.9f}}, 0.3f);
        CHECK(floor.removed > 0 && floor.bodies.empty(), "a hole in the floor dropped %zu bodies", floor.bodies.size());
        const auto cut = f.carveVoxels(shape, DVec3{Vec3{10 + 4.5f * 0.25f, 2 + 7.5f * 0.25f, -4 + 4.5f * 0.25f}}, 0.13f, 1800);
        CHECK(cut.removed == 1 && cut.byMaterial[2] == 1 && cut.bodies.size() == 1, "neck: %d cells removed, %zu bodies", cut.removed, cut.bodies.size());
        if (cut.bodies.size() == 1) {
            const int b = cut.bodies[0];
            const double mass = 1800 * top * 0.25 * 0.25 * 0.25;
            CHECK(std::fabs(double(w.mass(b)) / mass - 1) < 1e-5, "top weighs %g, its cells %g", double(w.mass(b)), mass);
            const Vec3 c = toVec3(w.centerOfMass(b)), want = mid * (1 / float(top)) + Vec3{10, 2, -4};
            CHECK(length(c - want) < 1e-4f, "top is at %g %g %g, its cells at %g %g %g", double(c.x), double(c.y), double(c.z), double(want.x), double(want.y), double(want.z));
            CHECK(w.shapes(b).size() == 3, "75 cells in 3 layers became %zu boxes", w.shapes(b).size());
            for (int i = 0; i < 60; ++i) w.step(kDt);
            CHECK(w.position(b).y < want.y - 0.05f, "it does not fall");
        }
        int left = 0;
        for (uint8_t m : w.voxels(shape)->solid) left += m != 0;
        int had = 0;
        for (uint8_t m : grid->solid) had += m != 0;
        CHECK(had == 81 + 7 + top && left == had - top - 1 - floor.removed, "grid: %d cells left of %d", left, had);
        // the falling parts agree with a plain flood fill, on random grids
        Rng r(4);
        for (int round = 0; round < 40; ++round) {
            World w2; Fracture f2(w2);
            auto g = std::make_shared<VoxelGrid>();
            const int n = 10;
            g->nx = g->ny = g->nz = n; g->cell = 1; g->solid.assign(size_t(n * n * n), 0);
            for (uint8_t& c : g->solid) c = r.uniform() < 0.45f ? uint8_t(1 + r.next() % 3) : uint8_t(0);
            auto flood = [&](const std::vector<uint8_t>& s, std::vector<uint8_t>& seen) {
                std::vector<int> open;
                seen.assign(s.size(), 0);
                for (int z = 0; z < n; ++z) for (int x = 0; x < n; ++x) { const int i = x + n * n * z; if (s[size_t(i)]) { seen[size_t(i)] = 1; open.push_back(i); } }
                while (!open.empty()) {
                    const int i = open.back(); open.pop_back();
                    const int x = i % n, y = i / n % n, z = i / (n * n);
                    const int d[6][3] = {{1, 0, 0}, {-1, 0, 0}, {0, 1, 0}, {0, -1, 0}, {0, 0, 1}, {0, 0, -1}};
                    for (const auto& k : d) {
                        const int a = x + k[0], b = y + k[1], c = z + k[2];
                        if (a < 0 || b < 0 || c < 0 || a >= n || b >= n || c >= n) continue;
                        const int j = a + n * (b + n * c);
                        if (s[size_t(j)] && !seen[size_t(j)]) { seen[size_t(j)] = 1; open.push_back(j); }
                    }
                }
            };
            std::vector<uint8_t> seen;
            flood(g->solid, seen);
            for (size_t i = 0; i < seen.size(); ++i) if (!seen[i]) g->solid[i] = 0;  // start without anything in the air
            BodyDef sd; sd.type = BodyType::Static;
            const int body = w2.addVoxels(sd, std::make_shared<VoxelGrid>(*g));
            const float x = r.range(0, 10), y = r.range(0, 10), z = r.range(0, 10), radius = r.range(1, 3.5f);
            const auto cut2 = f2.carveVoxels(w2.shapes(body)[0], DVec3{Vec3{x, y, z}}, radius, 1000);
            int removed = 0;
            for (int i = 0; i < n * n * n; ++i) {
                const Vec3 m{float(i % n) + 0.5f, float(i / n % n) + 0.5f, float(i / (n * n)) + 0.5f};
                if (g->solid[size_t(i)] && lengthSq(m - Vec3{x, y, z}) <= radius * radius) { g->solid[size_t(i)] = 0; ++removed; }
            }
            flood(g->solid, seen);
            int air = 0, wrong = 0;
            for (size_t i = 0; i < seen.size(); ++i) {
                air += g->solid[i] && !seen[i];
                wrong += (w2.voxels(w2.shapes(body)[0])->solid[i] != 0) != (seen[i] != 0);
            }
            double fell = 0;
            for (int b : cut2.bodies) fell += double(w2.mass(b));
            CHECK(cut2.removed == removed && wrong == 0 && std::fabs(fell / 1000 - air) < 1e-3 * air + 1e-6, "round %d: %d removed (%d), %g cells fell (%d), %d cells wrong", round, cut2.removed, removed, fell / 1000, air, wrong);
        }
    }
    // 11. The core's way of adding many shapes at once gives the same body as adding them one by one.
    {
        World one, all;
        int ids[2];
        for (int once = 0; once < 2; ++once) {
            World& w = once ? all : one;
            BodyDef bd; bd.position = {3, 1.5f, -2}; bd.rotation = axisAngle({1, 1, 0}, 0.7f); bd.linearVelocity = {1, 2, 3}; bd.angularVelocity = {2, -1, 0.5f};
            const int b = ids[once] = w.createBody(bd);
            int32_t tail = -1;
            for (int i = 0; i < 40; ++i) {
                ShapeDef d; d.position = {0.2f * float(i % 7) - 0.6f, 0.3f * float(i % 3), 0.25f * float(i % 5)}; d.density = 500.0f + 100.0f * float(i);
                const Vec3 half{0.12f, 0.1f + 0.01f * float(i % 4), 0.15f};
                if (!once) { w.attachBox(b, d, half); continue; }
                Shape s; s.c.type = ShapeType::Box; s.c.half = half;
                w.data().newShape(slotOf(b), d, std::move(s), &tail);
            }
            if (once) { w.data().updateMass(slotOf(b)); w.data().refreshBoxes(slotOf(b)); }
        }
        const int a = ids[0], b = ids[1];
        CHECK(one.shapes(a).size() == 40 && all.shapes(b).size() == 40, "%zu and %zu shapes", one.shapes(a).size(), all.shapes(b).size());
        CHECK(std::fabs(one.mass(a) / all.mass(b) - 1) < 1e-6f && length(toVec3(one.centerOfMass(a)) - toVec3(all.centerOfMass(b))) < 2e-6f, "mass or centre differ");
        one.setAngularVelocity(a, {3, -2, 1}); all.setAngularVelocity(b, {3, -2, 1});
        one.setLinearVelocity(a, {1, 2, 3}); all.setLinearVelocity(b, {1, 2, 3});
        CHECK(length(one.angularMomentum() - all.angularMomentum()) < 1e-5f * length(all.angularMomentum()), "inertia differs");
        int apart = 0, hits = 0;
        Rng r(8);
        for (int i = 0; i < 500; ++i) {
            const float x = r.range(1, 5), y = r.range(-0.5f, 3.5f), z = r.range(-4, 1), u = r.range(-1, 1), v = r.range(-1, 1);
            const RayHit h1 = one.raycast(DVec3{Vec3{x, y, 6}}, Vec3{u, v, z - 10}), h2 = all.raycast(DVec3{Vec3{x, y, 6}}, Vec3{u, v, z - 10});
            hits += h1.hit;
            apart += h1.hit != h2.hit || (h1.hit && length(h1.point - h2.point) > 1e-4f);
        }
        CHECK(apart <= 1 && hits > 50, "%d of 500 rays see a difference, %d hits", apart, hits);
    }
    // 12. The same collapse with 1, 2 and 4 threads and on every machine.
    {
        auto run = [](int threads) {
            Jobs jobs(threads);
            World w; w.params.groundPlane = true;
            if (threads > 1) w.setJobs(&jobs);
            Fracture f(w);
            BodyDef bd; bd.type = BodyType::Static; bd.density = 1900;
            f.addBrickWall(bd, 4, 2.4f, {0.15f, 0.1f, 0.1f}, f.brickWork());
            bd.position = {0, 0, 0};
            const int b = bridge(f, 9, true, 3, BreakableDef{});
            w.setTransform(b, DVec3{Vec3{0, 0, -4}}, Quat{});
            BodyDef cd; cd.position = {0.3f, 0.8f, 4}; cd.linearVelocity = {0, 0, -25};
            const int car = w.addBox(cd, {0.8f, 0.6f, 1.5f});
            w.setMass(car, 1400);
            for (int i = 0; i < 120; ++i) { if (i == 50) f.breakBonds(b, DVec3{Vec3{3, 0, -4}}, 0.3f); w.step(kDt); f.step(kDt); }
            return w.stateHash() ^ (f.stateHash() << 1);
        };
        const uint64_t a = run(1);
        std::printf("fracture3d structures hash: 0x%016" PRIx64 "\n", a);
        CHECK(a == run(2), "2 threads differ from 1");
        CHECK(a == run(4), "4 threads differ from 1");
        const uint64_t golden = 0xa2be3349a8367e55ULL;
        CHECK(a == golden, "hash differs from golden");
    }
    return finish("fracture3d_structures");
}
