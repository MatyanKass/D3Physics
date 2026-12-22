// D3 Physics 3D: faults that a reader of the core found. Each block failed before its fix.
#include "check.h"
#include "../d3physics/src/d3/world_impl.h"
#include "d3/physics/d3/character.h"
#include "d3/physics/d3/fracture.h"
#include "d3/physics/d3/vehicle.h"
#include "d3/physics/d3/world.h"

using namespace d3;
using namespace d3::phys::dim3;

int main() {
    constexpr float dt = 1.0f / 60.0f;

    // One or two moving shapes: when the wear of the tree called for a new one, the boxes of so small a tree
    // were noted, but never written into its nodes. Until the next move the body was invisible for rays.
    for (int count : {1, 2}) {
        World w;
        w.params.gravity = {};
        BodyDef d;
        d.linearVelocity = {20, 0, 0};
        int id[2] = {-1, -1};
        for (int i = 0; i < count; ++i) { d.position = {0, 0, 5.0 * i}; id[i] = w.addSphere(d, 0.2f); }
        int missed = 0, asked = 0;
        for (int i = 0; i < 1500; ++i) {
            w.step(dt);
            for (int k = 0; k < count; ++k) {
                const DVec3 p = w.worldPosition(id[k]);
                ++asked;
                missed += w.raycast({p.x + 0.19, p.y + 2, p.z}, {0, -4, 0}).body != id[k];
            }
        }
        CHECK(missed == 0, "%d of %d rays missed one of %d flying balls", missed, asked, count);
    }
    // Cutting and working out the load of a structure are the two long parts of a step in which things
    // break. They must not meet in one step, and the load must not wait for ever: a wall is hit by a
    // row of balls, one every other step.
    {
        World w;
        w.params.groundPlane = true;
        Fracture f(w);
        BodyDef d;
        d.type = BodyType::Static;
        const int wall = w.createBody(d);
        for (int row = 0; row < 10; ++row)
            for (int i = 0; i < 14; ++i) {
                ShapeDef brick;
                brick.position = {-3.9f + 0.6f * float(i), 0.15f + 0.3f * float(row), 0};
                w.attachBox(wall, brick, {0.3f, 0.15f, 0.12f});
            }
        BreakableDef bd;
        bd.material = kFractureBrick;
        CHECK(f.makeBreakable(wall, bd), "the wall is not breakable");
        d.type = BodyType::Dynamic;
        d.density = 7800;
        int together = 0, waited = 0, longest = 0, busy = 0, solved = 0;
        for (int i = 0; i < 240; ++i) {
            if (i < 60 && i % 2 == 0) {
                d.position = {-3.0 + 0.2 * (i / 2), 1.0 + 0.3 * (i / 2 % 5), 1.5};
                d.linearVelocity = {0, 0, -25};
                w.addSphere(d, 0.12f);
            }
            w.step(dt);
            f.step(dt);
            const FractureStats& s = f.stats();
            busy += s.cells > 16;
            solved += s.bondVisits > 0;
            const bool put = s.cells > 16 && s.bondVisits == 0;
            waited = put ? waited + 1 : 0;
            longest = std::max(longest, waited);
            together += s.cells > 16 && s.bondVisits > 0;
        }
        std::printf("balls at a wall: %d steps with much cutting, %d with loads, %d with both, loads wait %d steps at most\n", busy, solved, together, longest);
        CHECK(busy > 5 && solved > 5, "the scene does too little: %d, %d", busy, solved);
        CHECK(together * 8 <= busy && longest <= 8, "%d of %d steps do both, longest wait %d", together, busy, longest);
    }
    // Locks along one or two axes: the solver must count with a body that does not give way there.
    for (uint8_t lock : {2, 3, 6, 7}) {
        World w;
        BodyDef d;
        d.lockLinear = lock; d.lockAngular = 7; d.density = 800; d.friction = 0;
        const int shelf = w.addBox(d, {0.5f, 0.1f, 0.5f});  // 80 kg
        d = {};
        d.position = {0, 0.6, 0};
        const int load = w.addBox(d, {0.5f, 0.5f, 0.5f});
        w.setMass(load, 1e5f);
        // a rail car of 1 kg that carries a ton on a ball joint
        d = {};
        d.position = {10, 0, 0}; d.lockLinear = lock; d.lockAngular = 7;
        const int car = w.addBox(d, {0.1f, 0.1f, 0.1f});
        w.setMass(car, 1);
        d = {};
        d.position = {10.3, -1, 0};
        const int ton = w.addBox(d, {0.2f, 0.2f, 0.2f});
        w.setMass(ton, 1000);
        const int j = w.createBallJoint(ton, car, {10, 0, 0});
        float open = 0, low = 1, moved = 0;
        for (int i = 0; i < 120; ++i) {
            w.step(dt);
            open = maxf(open, length(w.jointAnchorA(j) - w.jointAnchorB(j)));
            low = minf(low, w.position(load).y);
            moved = maxf(moved, std::fabs(w.position(shelf).y) + std::fabs(w.position(car).y));
        }
        CHECK(low > 0.595f && moved == 0, "lock %d: the load sinks to %g of 0.6 m, the shelf moves by %g", lock, low, moved);
        CHECK(open < 0.002f, "lock %d: the joint of the rail car opens by %g m", lock, open);
    }
    // A smooth ball hits a smooth one that is locked along x, off centre. By hand: the impulse along the
    // normal is  -vn / (n . (1/ma + Mb^-1) n)  with Mb^-1 = 1/mb for y and z only.
    {
        World w;
        w.params.gravity = {};
        BodyDef d;
        d.friction = 0;
        d.position = {0, 0, 0};
        d.linearVelocity = {4, 1, 0};
        const int a = w.addSphere(d, 0.5f);
        d.linearVelocity = {};
        d.lockLinear = 1;
        d.position = {1.2, 1.0, 0};
        const int b = w.addSphere(d, 0.5f);
        w.setMass(a, 3); w.setMass(b, 1);
        for (int i = 0; i < 60 && w.touchBegins().empty(); ++i) w.step(dt);
        for (int i = 0; i < 3; ++i) w.step(dt);
        const Vec3 va = w.linearVelocity(a), vb = w.linearVelocity(b), P = (Vec3{4, 1, 0} - va) * 3.0f;
        CHECK(length(vb) > 0.5f, "they never met");
        const Vec3 n = normalize(P);
        const float want = dot(n, Vec3{4, 1, 0}) / (1.0f / 3 + n.y * n.y + n.z * n.z);
        CHECK(std::fabs(length(P) - want) < 0.03f * want && std::fabs(vb.y - P.y) < 1e-3f && vb.x == 0, "impulse %g, by hand %g; the locked ball takes %g of %g along y", length(P), want, vb.y, P.y);
    }
    // Joints made metres or half a turn away from where they should be close at a bounded speed: 3 m/s and
    // 10 rad/s (plus what the bodies do themselves), and they do close.
    for (int kind = 0; kind < 6; ++kind) {
        World w;
        w.params.gravity = {};
        BodyDef d;
        d.type = BodyType::Static;
        const int base = w.addBox(d, {0.1f, 0.1f, 0.1f});
        d.type = BodyType::Dynamic;
        d.position = {4, 0, 0};
        const int id = w.addBox(d, {0.2f, 0.2f, 0.2f});
        JointDef j;
        j.bodyA = id; j.bodyB = base;
        j.anchorA = j.anchorB = d.position;
        j.axis = {1, 0, 0};
        if (kind == 0) { j.type = JointType::Slider; j.limit = true; j.lower = -5; j.upper = -4; }                  // 4 m too far
        if (kind == 1) { j.type = JointType::Slider; j.limit = true; j.lower = j.upper = -4; }
        if (kind == 2) { j.type = JointType::Distance; j.anchorB = {}; j.rope = true; j.length = 1; }                // 3 m too long
        if (kind == 3) { j.type = JointType::Distance; j.anchorB = {}; j.length = 1; }
        if (kind == 4) { j.type = JointType::Hinge; j.limit = true; j.lower = -3; j.upper = -2; }                   // 2 rad too far
        if (kind == 5) j.type = JointType::Ball;
        const int jt = w.createJoint(j);
        if (kind == 5) w.setTransform(id, {4, 3, 2}, {});                                                          // torn open by 3.6 m
        float fast = 0, spin = 0;
        for (int i = 0; i < 120; ++i) {
            const DVec3 a = w.worldPosition(id);
            const Quat q = w.rotation(id);
            w.step(dt);
            fast = maxf(fast, length(between(a, w.worldPosition(id))) / dt);
            const Quat r = w.rotation(id) * conj(q);
            spin = maxf(spin, 2 * std::sqrt(r.x * r.x + r.y * r.y + r.z * r.z) / dt);
        }
        const float at = w.jointPosition(jt), want[6] = {-4, -4, 1, 1, -2, 0};
        CHECK(fast < 3.5f && spin < 11, "joint %d closes at %g m/s, %g rad/s", kind, fast, spin);
        if (kind < 5) CHECK(std::fabs(at - want[kind]) < 0.01f, "joint %d ends at %g instead of %g", kind, at, want[kind]);
        else CHECK(length(w.jointAnchorA(jt) - w.jointAnchorB(jt)) < 0.01f, "the ball joint stays open");
    }

    // Buried in solid blocks: whatever its shape, a body comes out by the nearest side and rests there.
    for (int kind = 0; kind < 4; ++kind)
        for (int side = 0; side < 2; ++side) {
            World w;
            auto g = std::make_shared<VoxelGrid>();
            g->nx = g->nz = 12; g->ny = 8; g->cell = 0.5f;
            g->solid.assign(size_t(12 * 12 * 8), 3);
            BodyDef d;
            d.type = BodyType::Static;
            w.addVoxels(d, g);  // 6 x 4 x 6 m
            w.params.groundPlane = true;
            d.type = BodyType::Dynamic;
            if (side) d.position = {5.1, 1.5, 3.1}; else d.position = {3.1, 2.9, 3.1};
            const int id = kind == 0 ? w.addSphere(d, 0.2f) : kind == 1 ? w.addBox(d, {0.2f, 0.2f, 0.2f}) : kind == 2 ? w.addCapsule(d, 0.1f, 0.2f) : w.addHull(d, makeCylinderHull(0.2f, 0.2f, 12));
            float fast = 0;
            for (int i = 0; i < 240; ++i) { const DVec3 a = w.worldPosition(id); w.step(dt); if (i < 20) fast = maxf(fast, length(between(a, w.worldPosition(id))) / dt); }
            const Vec3 p = w.position(id);
            const bool out = side ? p.x > 6.19f && p.y < 0.4f : p.y > 4.18f && p.y < 4.35f;
            CHECK(out && fast < 4, "shape %d, side %d: ends at %g %g %g, fastest %g m/s", kind, side, p.x, p.y, p.z, fast);
        }

    // The head of a crew is destroyed and a stranger moves into its slot and becomes the head of his own:
    // the two crews must not become one. (A crew stops together when one of it hits something.)
    {
        World w;
        w.params.gravity = {};
        BodyDef d;
        d.type = BodyType::Static;
        d.position = {0, 0, 5};
        w.addBox(d, {1, 1, 0.05f});
        d.type = BodyType::Dynamic;
        int old[3], fresh[2];
        for (int i = 0; i < 3; ++i) { d.position = {20.0 + i, 0, 0}; d.linearVelocity = {0, 0, 200}; old[i] = w.addSphere(d, 0.1f); }
        for (int id : old) w.data().get(id)->crew = slotOf(old[0]);
        w.step(dt);
        w.destroyBody(old[0]);
        w.step(dt);  // numbers are free again after a step
        for (int i = 0; i < 2; ++i) { d.position = {0.5 * i, 0, 3}; fresh[i] = w.addSphere(d, 0.1f); }
        for (int id : fresh) w.data().get(id)->crew = slotOf(fresh[0]);
        CHECK(slotOf(fresh[0]) == slotOf(old[0]), "the slot was not used again: this test tests nothing");
        const double before = w.worldPosition(old[1]).z;
        w.step(dt);
        CHECK(std::fabs(w.worldPosition(old[1]).z - before - 200.0 * double(dt)) < 1e-3, "a stranger stopped a crew: %g m instead of %g", w.worldPosition(old[1]).z - before, 200 * dt);
        CHECK(w.data().get(old[1])->crew == w.data().get(old[2])->crew, "the crew fell apart");
    }

    // A car that is made static and carried away must not go on pressing on the ground it stood on.
    {
        World w;
        w.params.groundPlane = true;
        BodyDef d;
        d.position = {0, 0.5, 0};
        const int plate = w.addBox(d, {4, 0.5f, 6});
        Vehicle car(w, vehiclePreset(VehiclePreset::Realistic), {0, 1.05, 0});
        for (int i = 0; i < 120; ++i) { car.update(w, dt); w.step(dt); }
        const float rest = -w.forces(plate).applied.y;
        CHECK(rest > 5000, "the car presses with %g N", rest);
        w.setBodyType(car.body(), BodyType::Static);
        w.setTransform(car.body(), {100, 20, 0}, {});
        w.wake(plate);
        car.update(w, dt); w.step(dt);
        CHECK(length(w.forces(plate).applied) < 1, "a car that is far away presses with %g N", length(w.forces(plate).applied));
    }
    // Energy that comes from nowhere. A free body that turns fast must not turn faster by itself: the half way
    // guess of the wobble gave a plank 17 times its energy at 1 rad per step.
    {
        Rng r(3);
        float most = 0;
        for (int k = 0; k < 120; ++k) {
            World w;
            w.params.gravity = {};
            w.params.enableSleep = false;
            BodyDef d;
            const float x = r.range(-1, 1), y = r.range(-1, 1), z = r.range(-1, 1);
            const float spin[6] = {5, 20, 29, 40, 100, 300};
            d.angularVelocity = normalize(Vec3{x, y, z}) * spin[k % 6];
            const int id = w.addBox(d, k % 3 == 0 ? Vec3{0.24f, 0.03f, 0.05f} : k % 3 == 1 ? Vec3{0.3f, 0.2f, 0.1f} : Vec3{0.3f, 0.29f, 0.05f});
            const float first = w.kineticEnergy();
            for (int i = 0; i < 300; ++i) { w.step(dt); most = maxf(most, w.kineticEnergy() / first); }
            CHECK(w.alive(id), "gone");
        }
        CHECK(most < 1.03f, "a free spinning body gets %g times its energy", most);
    }
    // The same for planks of 3 to 7 cm that are thrown on the ground, and for chains of three of them that hit
    // a table: what a wall tears open must not come back as speed.
    {
        Rng r(9);
        float gain = 0;
        for (int k = 0; k < 300; ++k) {
            World w;
            w.params.groundPlane = true;
            BodyDef d;
            float a[9];
            for (float& x : a) x = r.range(-1, 1);
            d.position = {0, 0.3, 0};
            d.linearVelocity = Vec3{a[0], a[1], a[2]} * 5;
            d.angularVelocity = normalize(Vec3{a[3], a[4], a[5]}) * (k & 1 ? 120.0f : 300.0f);
            d.rotation = normalize(Quat{a[6], a[7], a[8], 0.5f});
            const float s = 0.03f + 0.02f * float(k % 3);
            w.addBox(d, {2 * s, s, 0.5f * s});
            const float first = w.kineticEnergy() + w.potentialEnergy();
            float least = first;
            for (int i = 0; i < 120; ++i) { w.step(dt); const float e = w.kineticEnergy() + w.potentialEnergy(); least = minf(least, e); gain = maxf(gain, (e - least) / first); }
        }
        std::printf("planks thrown at 120 and 300 rad/s gain at most %.3f of their energy\n", double(gain));
        CHECK(gain < 0.15f, "a thrown plank gains %g of its energy", gain);
        gain = 0;
        Rng c(77);
        auto any = [&](float s) { const float x = c.range(-s, s), y = c.range(-s, s), z = c.range(-s, s); return Vec3{x, y, z}; };
        for (int k = 0; k < 800; ++k) {
            World w;
            w.params.groundPlane = true;
            w.params.substeps = 8;
            BodyDef d;
            d.type = BodyType::Static;
            d.position = {0, 0.5, 0};
            w.addBox(d, {1, 0.5f, 1});
            d.type = BodyType::Dynamic;
            d.linearVelocity = any(10);
            const Vec3 at = any(1);
            int id[3];
            for (int i = 0; i < 3; ++i) {
                d.position = {double(at.x) + 0.5 * i, 2.2 + double(at.y), double(at.z)};
                id[i] = w.addBox(d, {0.24f, 0.03f, 0.05f});
                if (i) w.createBallJoint(id[i], id[i - 1], {double(at.x) + 0.5 * i - 0.25, 2.2 + double(at.y), double(at.z)});
            }
            const float first = w.kineticEnergy() + w.potentialEnergy();
            float least = first;
            for (int i = 0; i < 120; ++i) { w.step(dt); const float e = w.kineticEnergy() + w.potentialEnergy(); least = minf(least, e); gain = maxf(gain, (e - least) / first); }
        }
        std::printf("chains that hit a table gain at most %.3f of their energy\n", double(gain));
        CHECK(gain < 0.15f, "a chain gains %g of its energy", gain);
    }
    // No ray falls through the ground: not beside a grid line of a height field (a wheel or a foot at a round
    // coordinate), not at an edge or a corner of a mesh. Before, 18 % and up to 9 % of such rays did.
    {
        Rng r(5);
        for (int n : {9, 130, 700}) {
            const float cell = n == 130 ? 0.5f : 0.3f;
            std::vector<float> h(size_t(n) * size_t(n));
            for (float& y : h) y = r.range(-0.3f, 0.3f) * cell;
            const auto field = makeHeightField(n, n, cell, h);
            std::vector<Vec3> v;
            std::vector<uint32_t> t;
            const int m = std::min(n, 130);  // the mesh is a corner of it
            for (int z = 0; z < m; ++z) for (int x = 0; x < m; ++x) v.push_back(field->vertex(x, z));
            for (int z = 0; z + 1 < m; ++z)
                for (int x = 0; x + 1 < m; ++x) {
                    const uint32_t a = uint32_t(z * m + x), b = a + 1, c = a + uint32_t(m), d = c + 1;
                    for (uint32_t i : {a, c, b, d, b, c}) t.push_back(i);
                }
            const auto mesh = buildMesh(v.data(), int(v.size()), t.data(), int(t.size() / 3));
            int lost[3] = {}, wrong = 0;
            for (int i = 0; i < 30000; ++i) {
                float line = field->vertex(1 + int(r.range(0, 0.999f) * float(n - 2)), 1).x;
                const int off = int(r.range(-3.99f, 3.99f));
                for (int k = 0; k < std::abs(off); ++k) line = std::nextafter(line, off > 0 ? 1e9f : -1e9f);
                const float other = r.range(-0.49f, 0.49f) * float(n - 1) * cell;
                RayCastOut c;
                const Vec3 from = i & 1 ? Vec3{line, 2 * cell, other} : Vec3{other, 2 * cell, line};
                if (!rayCast(*field, from, {0, -4 * cell, 0}, 1, c)) ++lost[0];
                else wrong += std::fabs(2 * cell - 4 * cell * c.fraction - field->heightAt(from.x, from.z)) > 2e-3f * cell;
                // at an edge or a corner of the mesh, from any side above
                const int x = 1 + int(r.range(0, 0.999f) * float(m - 2)), z = 1 + int(r.range(0, 0.999f) * float(m - 2));
                const Vec3 a = v[size_t(z * m + x)], to[3] = {v[size_t(z * m + x + 1)], v[size_t(z * m + m + x)], v[size_t(z * m - m + x + 1)]};
                const Vec3 on = i % 4 == 0 ? a : lerp(a, to[i % 3], r.range(0, 1));
                const float dx = r.range(-1, 1), dz = r.range(-1, 1);
                const Vec3 d{dx * cell, -2 * cell, dz * cell};
                lost[1] += !rayCast(*mesh, on - d, d * 2.0f, 1, c);
                lost[2] += !rayCast(*mesh, {on.x, 2 * cell, on.z}, {0, -4 * cell, 0}, 1, c);
            }
            CHECK(lost[0] + lost[1] + lost[2] + wrong == 0, "grid of %d: %d rays on grid lines fall through the field, %d wrong; %d and %d through the seams of the mesh", n, lost[0], wrong, lost[1], lost[2]);
            RayCastOut c;  // and beside it there is still nothing
            const float end = 0.5f * float(n - 1) * cell * 1.001f;
            CHECK(!rayCast(*field, {end, 1, 0.1f}, {0, -2, 0}, 1, c) && !rayCast(*field, {0.1f, 1, -end}, {0, -2, 0}, 1, c), "a ray beside the field hits it");
        }
    }
    // Who crouches behind a wall cannot be seen over it: the body that others see is as tall as the character.
    {
        World w;
        w.params.groundPlane = true;
        CharacterDef cd;
        Character c(w, cd, {0, 0, 0});
        auto seen = [&](float y) { return w.raycast({-5, y, 0}, {10, 0, 0}).hit; };
        auto go = [&](bool crouch) { c.input.crouch = crouch; for (int i = 0; i < 30; ++i) { c.update(w, dt); w.step(dt); } };
        go(false);
        const int body = c.proxy();
        CHECK(seen(1.7f) && seen(0.2f), "standing: not seen");
        go(true);
        CHECK(!seen(1.2f) && seen(1.0f) && seen(0.2f), "crouched: seen at 1.2 m %d, at 1 m %d, at 0.2 m %d", seen(1.2f), seen(1.0f), seen(0.2f));
        go(false);
        CHECK(seen(1.7f) && !seen(1.9f) && c.proxy() == body, "standing again: not seen");
        c.def.crouchHeight = 0.6f;  // a ball
        go(true);
        CHECK(!seen(0.7f) && seen(0.5f), "a crouched ball: wrong height");
        go(false);
        CHECK(seen(1.7f) && length(between(c.position(), w.worldPosition(body)) - Vec3{0, 0.9f + c.def.skin, 0}) < 1e-3f, "the proxy is not where the character is");
    }
    // A structure with one impossible piece is built without it, as attachBox() would refuse it. A piece of 1e20 m
    // made the whole world nan.
    for (int kind = 0; kind < 4; ++kind) {
        World w;
        w.params.groundPlane = true;
        Fracture f(w);
        BodyDef b;
        b.position = {0, 0.51, 0};  // a fall from higher up would break it
        std::vector<PieceDef> p(2);
        p[0].half = kind == 0 ? Vec3{1e20f, 1e20f, 1e20f} : kind == 1 ? Vec3{1, 1e-9f, 1} : Vec3{1, 1, 1};
        p[0].position = {kind == 2 ? 1e25f : 0, kind == 3 ? std::nanf("") : 0, 0};
        p[1].half = {0.5f, 0.5f, 0.5f};
        const int id = f.addStructure(b, p, {});
        BodyDef d;
        d.position = {3, 6, 0};
        const int ball = w.addSphere(d, 0.3f);
        for (int i = 0; i < 120; ++i) { w.step(dt); f.step(dt); }
        CHECK(id >= 0 && w.shapes(id).size() == 1 && std::fabs(w.position(id).y - 0.5f) < 0.02f && std::fabs(w.position(ball).y - 0.3f) < 0.02f, "impossible piece %d: id %d with %zu shapes at %g, the ball ends at %g", kind, id, w.shapes(id).size(), w.position(id).y, w.position(ball).y);
    }
    return finish("review3d");
}
