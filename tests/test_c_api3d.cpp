// The C interface to the 3D world gives the same bits as the C++ classes, and survives nonsense.
#include <cmath>
#include <cstring>
#include <string>
#include <vector>

#include "check.h"
#include "d3/physics/c_api3d.h"
#include "d3/physics/d3/world.h"

using namespace d3::phys::dim3;

static const float kDt = 1 / 60.0f;

static int body(d3p3_world* w, int type, double x, double y, double z) {
    d3p3_body_def d = d3p3_body_def_default();
    d.type = type; d.position = {x, y, z};
    return d3p3_body_create(w, &d);
}

// The same scene through both doors: heap, joint, mesh, blocks.
static void sameBits() {
    d3p3_world* c = d3p3_world_create();
    World w;
    CHECK(d3p3_world_set(c, "groundPlane", 1) == 0, "groundPlane");
    w.params.groundPlane = true;
    d3p3_shape_def sd = d3p3_shape_def_default();
    sd.friction = 0.4f; sd.density = 700; sd.material = 3;
    ShapeDef s; s.friction = 0.4f; s.density = 700; s.material = 3;
    const float tetra[] = {0, 0.4f, 0, 0.4f, -0.3f, 0, -0.3f, -0.3f, 0.35f, -0.3f, -0.3f, -0.35f};
    const Vec3 tp[] = {{0, 0.4f, 0}, {0.4f, -0.3f, 0}, {-0.3f, -0.3f, 0.35f}, {-0.3f, -0.3f, -0.35f}};
    d3p3_geometry* hull = d3p3_hull(tetra, 4, 32);
    const auto hull2 = buildHull(tp, 4, 32);
    for (int i = 0; i < 40; ++i) {
        const double x = 0.07 * (i % 5), y = 1 + 0.8 * i, z = 0.05 * (i % 7);
        const int a = body(c, D3P3_DYNAMIC, x, y, z);
        BodyDef bd; bd.position = {x, y, z};
        const int b = w.createBody(bd);
        CHECK(a == b, "body %d is %d in C", b, a);
        switch (i % 4) {
            case 0: CHECK(d3p3_add_box(c, a, &sd, 0.3f, 0.2f, 0.4f) == w.attachBox(b, s, {0.3f, 0.2f, 0.4f}), "box"); break;
            case 1: CHECK(d3p3_add_sphere(c, a, &sd, 0.3f) == w.attachSphere(b, s, 0.3f), "ball"); break;
            case 2: CHECK(d3p3_add_capsule(c, a, &sd, 0.3f, 0.15f) == w.attachCapsule(b, s, 0.3f, 0.15f), "capsule"); break;
            default: CHECK(d3p3_add_geometry(c, a, &sd, hull) == w.attachHull(b, s, hull2), "hull"); break;
        }
    }
    d3p3_geometry_release(hull);  // the shapes keep it
    const std::vector<int> ids = w.bodies();
    d3p3_joint_def jd = d3p3_joint_def_default();
    jd.type = D3P3_HINGE; jd.body_a = ids[0]; jd.anchor_a = {1, 1, 0}; jd.axis = {0, 0, 1}; jd.motor = 1; jd.motor_speed = 2; jd.motor_force = 500;
    JointDef j;
    j.type = JointType::Hinge; j.bodyA = ids[0]; j.anchorA = {1, 1, 0}; j.axis = {0, 0, 1}; j.motor = true; j.motorSpeed = 2; j.motorForce = 500;
    const int joint = d3p3_joint_create(c, &jd);
    CHECK(joint >= 0 && joint == w.createJoint(j), "joint %d", joint);
    int hits = 0;
    d3p3_world* copy = nullptr;
    for (int i = 0; i < 240; ++i) {
        if (i == 60) { d3p3_world_set_threads(c, 3); copy = d3p3_world_copy(c); }
        d3p3_world_step(c, kDt); w.step(kDt);
        if (copy) d3p3_world_step(copy, kDt);
        d3p3_impact im[4];
        const int n = d3p3_impacts(c, im, 4);
        CHECK(n == int(w.hits().size()), "%d hits, %zu in C++", n, w.hits().size());
        for (int k = 0; k < n && k < 4; ++k) CHECK(im[k].speed == w.hits()[size_t(k)].speed && im[k].body_a == w.hits()[size_t(k)].bodyA, "hit %d differs", k);
        hits += n;
        CHECK(d3p3_touch_begins(c, nullptr, 0) == int(w.touchBegins().size()), "touches");
    }
    CHECK(hits > 20, "only %d hits", hits);
    CHECK(d3p3_world_hash(c) == w.stateHash() && d3p3_world_hash(copy) == w.stateHash(), "the C world went another way");
    CHECK(d3p3_joint_position(c, joint) == w.jointPosition(joint) && d3p3_joint_force(c, joint) == w.jointForce(joint), "joint state");
    std::vector<int> list(100, -7);
    CHECK(d3p3_bodies(c, list.data(), 3) == 40 && list[2] == ids[2] && list[3] == -7, "list of bodies");
    std::vector<float> pose(7 * 40);
    d3p3_poses(c, ids.data(), 40, {10, 0, 0}, pose.data());
    for (int i = 0; i < 40; ++i) {
        const Vec3 p = w.positionFrom(ids[size_t(i)], {10, 0, 0});
        const Quat q = w.rotation(ids[size_t(i)]);
        CHECK(pose[size_t(7 * i)] == p.x && pose[size_t(7 * i) + 1] == p.y && pose[size_t(7 * i) + 6] == q.w, "pose %d", i);
    }
    int parts[2] = {-1, -1};
    CHECK(d3p3_shapes(c, ids[2], parts, 2) == 1, "one shape");
    const d3p3_shape_view v = d3p3_shape_get(c, parts[0]);
    CHECK(v.kind == 2 && v.body == ids[2] && v.half.y == 0.3f && v.radius == 0.15f && v.material == 3 && v.rotation.w == 1, "a capsule seen as kind %d, %g x %g", v.kind, v.half.y, v.radius);
    CHECK(d3p3_shape_get(c, 999999).kind == -1, "a shape that is not there");
    const d3p3_hit h = d3p3_raycast(c, {0, 50, 0}, {0, -100, 0}, 0xFFFFFFFFu, -2);
    const RayHit r = w.raycast({0, 50, 0}, {0, -100, 0});
    CHECK(h.hit && h.body == r.body && h.fraction == r.fraction && h.normal.y == r.normal.y, "ray");
    CHECK(d3p3_overlap_sphere(c, {0, 1, 0}, 3, 0xFFFFFFFFu, nullptr, 0) == int(w.overlap(QueryShape::sphere(3), {0, 1, 0}, {}).size()), "overlap");
    d3p3_world_destroy(copy);
    d3p3_world_destroy(c);
}

static void geometry() {
    d3p3_world* w = d3p3_world_create();
    const float v[] = {-5, 0, -5, 5, 0, -5, 5, 0, 5, -5, 0, 5};
    const uint32_t t[] = {0, 2, 1, 0, 3, 2};
    const std::vector<float> flat(9, 0.0f);
    const std::vector<uint8_t> blocks(8, 1);
    d3p3_geometry* g[] = {d3p3_mesh(v, 4, t, 2, nullptr), d3p3_height_field(3, 3, 5, flat.data(), nullptr), d3p3_voxels(2, 2, 2, 1, blocks.data())};
    int ball[3];
    for (int i = 0; i < 3; ++i) {
        CHECK(g[i] != nullptr, "geometry %d", i);
        const int floor = body(w, D3P3_STATIC, 20 * i, 0, 0);
        const int s = d3p3_add_geometry(w, floor, nullptr, g[i]);
        CHECK(s >= 0 && d3p3_shape_body(w, s) == floor, "geometry %d is not a shape", i);
        d3p3_geometry_release(g[i]);
        ball[i] = body(w, D3P3_DYNAMIC, 20 * i + (i == 2 ? 1 : 0.5), i == 2 ? 3 : 1, i == 2 ? 1 : 0.5);
        d3p3_add_sphere(w, ball[i], nullptr, 0.5f);
    }
    for (int i = 0; i < 180; ++i) d3p3_world_step(w, kDt);
    for (int i = 0; i < 3; ++i) CHECK(std::fabs(d3p3_position(w, ball[i]).y - (i == 2 ? 2.5 : 0.5)) < 0.01, "a ball on geometry %d rests at %g", i, d3p3_position(w, ball[i]).y);
    CHECK(std::fabs(d3p3_mass(w, ball[0]) - 1000 * 4.18879f * 0.125f) < 0.1f, "a ball weighs %g", d3p3_mass(w, ball[0]));
    char text[2000];
    const size_t n = d3p3_explain(w, ball[0], ball[1], text, sizeof text);
    CHECK(n > 10 && std::strlen(text) == std::min(n, sizeof text - 1), "explanation of %zu letters", n);
    CHECK(d3p3_explain(w, ball[0], ball[1], text, 5) == n && std::strlen(text) == 4, "a short buffer");
    d3p3_world_destroy(w);
}

static void parameters() {
    d3p3_world* w = d3p3_world_create();
    CHECK(d3p3_world_get(w, "gravity/y") == double(-9.81f) && d3p3_world_set(w, "gravity/y", -1.62) == 0 && std::fabs(d3p3_world_get(w, "gravity/y") + 1.62) < 1e-6, "gravity");
    CHECK(d3p3_world_set(w, "nothing", 1) == 1 && d3p3_world_set(w, "stats/awake", 1) == 2 && d3p3_world_set(w, "substeps", 1e9) == 3, "refusals");
    const int n = d3p3_world_param_count(w);
    int told = 0;
    for (int i = 0; i < n; ++i) { const char *a = nullptr, *b = nullptr; told += d3p3_world_param(w, i, &a, nullptr, &b, nullptr, nullptr, nullptr) && a && b && *a && *b; }
    CHECK(n > 20 && told == n && !d3p3_world_param(w, n, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr), "%d of %d parameters explained", told, n);
    // fall on the Moon: h = g t^2 / 2, half a sub-step off at most; the copy has parameters of its own
    const int b = body(w, D3P3_DYNAMIC, 0, 100, 0);
    d3p3_add_sphere(w, b, nullptr, 0.1f);
    d3p3_world* copy = d3p3_world_copy(w);
    d3p3_world_set(copy, "gravity/y", 0);
    for (int i = 0; i < 120; ++i) { d3p3_world_step(w, kDt); d3p3_world_step(copy, kDt); }
    CHECK(std::fabs(100 - d3p3_position(w, b).y - 0.5 * 1.62 * 4) < 0.02, "fell %g m on the Moon", 100 - d3p3_position(w, b).y);
    CHECK(d3p3_position(copy, b).y == 100, "the copy listens to the parameters of the original");
    d3p3_world_destroy(w);
    d3p3_world_destroy(copy);
}

static void nonsense() {
    CHECK(d3p3_world_copy(nullptr) == nullptr && d3p3_body_create(nullptr, nullptr) == -1 && d3p3_world_param_count(nullptr) == 0, "null world");
    d3p3_world_step(nullptr, 1); d3p3_world_destroy(nullptr); d3p3_geometry_release(nullptr); d3p3_world_set_threads(nullptr, 3);
    CHECK(!d3p3_raycast(nullptr, {}, {}, 1, -2).hit && d3p3_impacts(nullptr, nullptr, 5) == 0 && d3p3_explain(nullptr, 0, 0, nullptr, 0) == 0, "null questions");
    CHECK(!d3p3_hull(nullptr, 4, 32) && !d3p3_mesh(nullptr, 3, nullptr, 1, nullptr) && !d3p3_height_field(1, 5, 1, nullptr, nullptr) && !d3p3_voxels(-1, 1, 1, 1, nullptr), "null geometry");
    const float line[] = {0, 0, 0, 1, 0, 0, 2, 0, 0};
    CHECK(d3p3_hull(line, 3, 32) == nullptr, "a hull of a line");
    d3p3_world* w = d3p3_world_create();
    CHECK(d3p3_body_create(w, nullptr) == -1 && d3p3_joint_create(w, nullptr) == -1 && d3p3_add_geometry(w, 0, nullptr, nullptr) == -1, "null definitions");
    const int b = body(w, D3P3_DYNAMIC, 0, 0, 0);
    CHECK(d3p3_add_sphere(w, b, nullptr, NAN) == -1 && d3p3_add_box(w, b, nullptr, 0, 1, 1) == -1 && d3p3_add_sphere(w, 12345, nullptr, 1) == -1, "nonsense shapes");
    CHECK(body(w, D3P3_DYNAMIC, NAN, 0, 0) == -1, "a body nowhere");
    d3p3_joint_def jd = d3p3_joint_def_default();
    jd.type = 99; jd.body_a = b;
    CHECK(d3p3_joint_create(w, &jd) == -1, "joint of type 99");
    d3p3_body_destroy(w, b);
    float pose[7] = {1, 1, 1, 1, 1, 1, 1};
    d3p3_poses(w, &b, 1, {}, pose);
    CHECK(!d3p3_body_alive(w, b) && pose[6] == 0 && d3p3_mass(w, b) == 0 && d3p3_rotation(w, b).w == 0, "a dead body");
    d3p3_force(w, b, {1, 1, 1}); d3p3_set_pose(w, b, {}, {}); d3p3_wake(w, b); d3p3_shape_destroy(w, -5); d3p3_joint_destroy(w, 7);
    d3p3_world_step(w, kDt);
    d3p3_world_destroy(w);
}

int main() {
    sameBits();
    geometry();
    parameters();
    nonsense();
    return finish("c_api3d");
}
