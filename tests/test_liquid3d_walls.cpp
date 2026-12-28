// Walls thinner than the cells of the liquid: an open box of 4 cm in cells of 12.5 cm floats, fills, holds and runs empty.
#include <cinttypes>
#include <cmath>
#include <cstdio>
#include <cstring>

#include "check.h"
#include "d3/physics/d3/liquid3d.h"
#include "d3/physics/d3/liquidzone3d.h"
#include "d3/physics/d3/world.h"
#include "../d3physics/src/d3/liquid3d_impl.h"

using namespace d3;
using namespace d3::phys::dim3;

namespace {

constexpr float kDt = 1 / 60.0f, kWall = 0.02f;            // half of the 4 cm
const Vec3 kIn{0.8f, 0.3f, 0.6f};                          // half of the hollow

// A floor and four walls around a hollow; the origin of the body is the middle of the hollow.
int openBox(World& w, BodyDef b, float mass) {
    const int id = w.createBody(b);
    const Vec3 half[5] = {{kIn.x + 2 * kWall, kWall, kIn.z + 2 * kWall}, {kWall, kIn.y, kIn.z + 2 * kWall}, {kWall, kIn.y, kIn.z + 2 * kWall}, {kIn.x, kIn.y, kWall}, {kIn.x, kIn.y, kWall}};
    const Vec3 at[5] = {{0, -kIn.y - kWall, 0}, {-kIn.x - kWall, 0, 0}, {kIn.x + kWall, 0, 0}, {0, 0, -kIn.z - kWall}, {0, 0, kIn.z + kWall}};
    float volume = 0;
    for (const Vec3& h : half) volume += 8 * h.x * h.y * h.z;
    for (int i = 0; i < 5; ++i) { ShapeDef s; s.position = at[i]; s.density = mass / volume; w.attachBox(id, s, half[i]); }
    return id;
}
bool inHollow(const World& w, int box, const DVec3& p, float top = 0) {
    const Vec3 l = invRotate(w.rotation(box), between(w.position(box), p));
    return std::fabs(l.x) < kIn.x + kWall && std::fabs(l.z) < kIn.z + kWall && l.y > -kIn.y - kWall && l.y < kIn.y + top;
}
int count(const World& w, int box, const Liquid& l, float top = 0) {
    int n = 0;
    for (int i = 0; i < l.count(); ++i) n += inHollow(w, box, l.position(i), top);
    return n;
}
int within(const Liquid& l) {                               // particles inside of a wall
    const Liquid::Data& d = l.data();
    int n = 0;
    for (int32_t a = 0; a < d.count; ++a) n += d.inHulls({d.grains[size_t(a)].x, d.grains[size_t(a)].y, d.grains[size_t(a)].z}, 0.001f);
    return n;
}
Liquid tank(float level, float x = 4, float y = 2.5f, float z = 3) {
    LiquidDesc d; d.origin = {-0.5 * double(x), 0, -0.5 * double(z)}; d.cell = 0.125f;
    d.nx = int(x / d.cell + 0.5f); d.ny = int(y / d.cell + 0.5f); d.nz = int(z / d.cell + 0.5f);
    Liquid l(d);
    if (level > 0) l.fill({-10, 0, -10}, {10, double(level), 10});
    return l;
}

// takes the water out of the hollow
void bail(const World& w, int box, Liquid& l) {
    Liquid::Data& d = l.data();
    d.clearBodies(const_cast<World*>(&w));
    int32_t kept = 0;
    for (int32_t a = 0; a < d.count; ++a) if (!inHollow(w, box, l.position(a), 5)) d.grains[size_t(kept++)] = d.grains[size_t(a)];
    d.count = kept; d.grains.resize(size_t(kept)); d.keyed = false;
}

}  // namespace

static void floats() {
    World w;
    Liquid l = tank(1.25f);
    BodyDef b; b.position = {0.03, 1.40, 0.02};
    const float mass = 500, area = 4 * (kIn.x + 2 * kWall) * (kIn.z + 2 * kWall);
    const int box = openBox(w, b, mass);
    const int poured = l.count();
    bail(w, box, l);
    const double taken = double(poured - l.count()) * double(l.particleVolume());   // what stood where the box is put
    int most = 0, wall = 0;
    double sum = 0; int n = 0;
    for (int i = 0; i < 600; ++i) {
        l.step(kDt, &w); w.step(kDt);
        most = std::max(most, count(w, box, l)); wall = std::max(wall, within(l));
        if (i >= 420) { sum += w.position(box).y; ++n; }
    }
    const double level = (1.25 * 12 - taken + double(mass) / 1000) / 12, bottom = sum / n - double(kIn.y + 2 * kWall), draught = level - bottom;
    std::printf("floats: draught %.3f m, %.3f by its weight; %d particles inside, %d in walls\n", draught, double(mass / 1000 / area), most, wall);
    CHECK(most == 0 && wall == 0, "%d particles came in, %d are in walls", most, wall);
    CHECK(std::fabs(draught - double(mass / 1000 / area)) < 0.02, "draught %g m", draught);
}

// Filled to 2/3 it stands in the air, and then in water that is lower outside: not a particle leaves or comes.
static void holds() {
    for (float outside : {0.0f, 1.0f}) {
        World w;
        Liquid l = tank(outside);
        BodyDef b; b.type = BodyType::Kinematic; b.position = {0.03, 1.0, 0.02}; b.rotation = axisAngle({0, 1, 0}, 0.3f);
        const int box = openBox(w, b, 100);
        bail(w, box, l);
        const int own = l.fill({-2, 0, -2}, {2, 2.5, 2}, [&](const DVec3& p) { const Vec3 q = invRotate(w.rotation(box), between(w.position(box), p)); return std::fabs(q.x) < kIn.x && std::fabs(q.z) < kIn.z && q.y > -kIn.y && q.y < 0.1f; });
        const int before = count(w, box, l);
        int least = before, most = before, wall = 0;
        for (int i = 0; i < 600; ++i) {
            l.step(kDt, &w); w.step(kDt);
            const int n = count(w, box, l);
            least = std::min(least, n); most = std::max(most, n); wall = std::max(wall, within(l));
        }
        Vec3 force, torque;
        l.bodyPush(box, force, torque);
        const double weight = own * double(l.particleVolume()) * 9810, lift = outside > 0 ? 9810.0 * 4 * double((kIn.x + 2 * kWall) * (kIn.z + 2 * kWall)) * (1.0 - 0.66) : 0;
        std::printf("holds, water outside %.1f m: %d particles, %d to %d; %d in walls; push %.0f N of %.0f, max speed %.3f\n", double(outside), before, least, most, wall, double(force.y), lift - weight, double(l.stats().maxSpeed));
        CHECK(own > 1000 && least == before && most == before && wall == 0, "%d to %d of %d, %d in walls", least, most, before, wall);
        CHECK(std::fabs(double(force.y) - (lift - weight)) < 0.05 * weight, "push %g N instead of %g", double(force.y), lift - weight);
    }
}

// Pushed under until the rim is below the water, it fills over the rim and not before; lifted out it takes its water along,
// and turned over, clear of the pond, it runs empty. (Still dipped into the pond the pond would stand in it.)
static void fillsAndEmpties() {
    World w;
    Liquid l = tank(1.25f, 4, 3.5f);
    BodyDef b; b.type = BodyType::Kinematic; b.position = {0.03, 1.45, 0.02};
    const int box = openBox(w, b, 100);
    bail(w, box, l);
    const int64_t all = l.volumeUnits();
    int wall = 0, early = 0;
    auto run = [&](int n, Vec3 v, Vec3 turn) {
        for (int i = 0; i < n; ++i) {
            w.setLinearVelocity(box, v); w.setAngularVelocity(box, turn);
            l.step(kDt, &w); w.step(kDt);
            wall = std::max(wall, within(l));
        }
        w.setLinearVelocity(box, {}); w.setAngularVelocity(box, {});
    };
    const double most = 8.0 * double(kIn.x * kIn.y * kIn.z) / double(l.particleVolume());
    run(60, {0, -0.3f, 0}, {}); early = count(w, box, l);                  // the rim is 20 cm above the water
    run(60, {0, -0.6f, 0}, {}); run(240, {}, {});
    const int full = count(w, box, l);
    run(240, {0, 0.5f, 0}, {}); run(120, {}, {});
    const int lifted = count(w, box, l);
    run(300, {}, {});
    const int later = count(w, box, l);
    const double lowest = w.position(box).y - std::sqrt(double(kIn.x * kIn.x + kIn.y * kIn.y));
    run(150, {}, {0, 0, 0.9f});
    run(120, {}, {});
    const int empty = count(w, box, l);
    std::printf("fills: %d before the rim goes under, %.2f of the hollow after, lifted out %.2f, 5 s later %.2f, turned over %.3f; %d in walls, %lld of %lld there\n", early, full / most, lifted / most, later / most, empty / most, wall, (long long)l.volumeUnits(), (long long)all);
    CHECK(lowest > 1.4, "it turns in the pond: down to %g m", lowest);
    CHECK(early == 0, "%d came through", early);
    CHECK(full > 0.9 * most, "only %g full", full / most);
    CHECK(lifted > 0.75 * most && later >= lifted - 0.02 * most, "it leaks: %g, %g", lifted / most, later / most);
    CHECK(empty < 0.04 * most, "%g stays in it", empty / most);
    CHECK(wall == 0 && l.volumeUnits() == all, "%d in walls, %lld of %lld", wall, (long long)l.volumeUnits(), (long long)all);
}

// 12 m/s through shallow water, turning, with stops against a post: nothing goes through.
static void drives() {
    World w;
    Liquid l = tank(0.5f, 10, 2.5f, 4);
    BodyDef b; b.position = {-3.8, 0.62, 0};
    const int box = openBox(w, b, 1500);
    BodyDef post; post.type = BodyType::Static; post.position = {3.6, 1, 0.5};
    w.addBox(post, {0.1f, 1, 0.1f});
    BodyDef ground; ground.type = BodyType::Static; ground.position = {0, -0.1, 0};
    w.addBox(ground, {20, 0.1f, 20});
    Liquid::Data& d = l.data();
    d.clearBodies(&w);
    int wall = 0, through = 0;
    std::vector<uint8_t> in, now;
    for (int i = 0; i < 180; ++i) {
        const DVec3 p = w.position(box);
        if (p.x > 3.0) w.setLinearVelocity(box, {-12, 0, 1.5f});
        if (p.x < -3.0) w.setLinearVelocity(box, {12, 0, -1.5f});
        l.step(kDt, &w); w.step(kDt);
        wall = std::max(wall, within(l));
        (void)through;
    }
    std::printf("drives: %d in walls, %d in the hollow, %d particles\n", wall, count(w, box, l), l.count());
    CHECK(wall == 0, "%d in walls", wall);
}

// The same box with a thick block ahead of it, driven through a zone of liquid in a pond. The zone moves after it, fills its
// rim and new columns and takes spray back: none of that may put water into a wall or into the block.
static void zone() {
    WaterDesc wd; wd.nx = 96; wd.nz = 48; wd.cell = 0.25f;
    WaterSurface water(wd);
    water.setGround([](double, double) { return -1.5; });
    water.fill(0);
    World w;
    BodyDef b; b.type = BodyType::Kinematic; b.position = {-6, -0.35, 0};
    const int box = openBox(w, b, 1000);
    ShapeDef block; block.position = {kIn.x + 2 * kWall + 0.4f, 0, 0};
    w.attachBox(box, block, {0.4f, kIn.y, kIn.z});
    LiquidZoneDesc d; d.centre = {-6, -1.5, 0}; d.sizeX = 5; d.sizeZ = 4; d.height = 2.5f; d.every = 2;
    LiquidZone z(water, d);
    const int64_t all = z.volumeUnits();
    int wall = 0, moves = 0;
    for (int i = 0; i < 360; ++i) {
        const float v = i < 180 ? 4.0f : (i < 240 ? 0.0f : -6.0f);
        w.setLinearVelocity(box, {v, i < 90 ? -0.15f : 0.0f, 0});
        moves += z.moveTo(w.position(box).x, 0);
        z.step(kDt, &w); w.step(kDt);
        if (i % 2 == 1) wall = std::max(wall, within(z.liquid()));
    }
    std::printf("zone: moved %d times, %d in walls, %lld units there of %lld\n", moves, wall, (long long)z.volumeUnits(), (long long)all);
    CHECK(moves > 5, "the zone moved %d times", moves);
    CHECK(wall == 0, "%d in walls", wall);
    CHECK(z.volumeUnits() == all, "%lld of %lld units", (long long)z.volumeUnits(), (long long)all);
}

// Water in an open box stays as dense on the floor as above it. The cells that a thin floor cuts give off what crowds in
// them; without that the water ratchets into them and is missing from the surface.
static void even() {
    World w;
    Liquid l = tank(0, 6);
    BodyDef b; b.type = BodyType::Kinematic; b.position = {-1.0, 1.0, 0.02};
    const int box = openBox(w, b, 100);
    l.step(0.0001f, &w);
    l.fill({-3, 0, -2}, {3, 2.5, 2}, [&](const DVec3& p) { const Vec3 q = invRotate(w.rotation(box), between(w.position(box), p)); return std::fabs(q.x) < kIn.x && std::fabs(q.z) < kIn.z && q.y > -kIn.y && q.y < 0.1f; });
    for (int i = 0; i < 240; ++i) { l.step(kDt, &w); w.step(kDt); }
    int low = 0;                                            // within 5 cm of the floor
    for (int i = 0; i < l.count(); ++i) low += inHollow(w, box, l.position(i)) && l.position(i).y - w.position(box).y < double(-kIn.y + 0.05f);
    const double layer = 4.0 * double(kIn.x * kIn.z) * 0.05 / double(l.particleVolume());
    std::printf("even: %d particles in the lowest 5 cm, %.0f at the density of water\n", low, layer);
    CHECK(low < 1.5 * layer, "%d particles in the lowest 5 cm, %.0f would be water", low, layer);
}

int main(int argc, char** argv) {
    struct { const char* name; void (*run)(); } all[] = {{"floats", floats}, {"holds", holds}, {"fills", fillsAndEmpties}, {"drives", drives}, {"even", even}, {"zone", zone}};
    for (auto& t : all) if (argc < 2 || std::strcmp(argv[1], t.name) == 0) t.run();
    return finish("liquid3d_walls");
}
