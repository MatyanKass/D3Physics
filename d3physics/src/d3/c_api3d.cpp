#include "d3/physics/c_api3d.h"

#include <algorithm>
#include <cstring>
#include <memory>

#include "d3/core/jobs.h"
#include "d3/core/registry.h"
#include "d3/physics/d3/world.h"

using namespace d3;
using namespace d3::phys::dim3;

struct d3p3_world {
    World w;
    PropertyRegistry reg;  // points into w: this object never moves
    std::unique_ptr<Jobs> jobs;
    d3p3_world() { w.registerProperties(reg, ""); }
    explicit d3p3_world(const World& o) : w(o) { w.setJobs(nullptr); w.registerProperties(reg, ""); }
    ~d3p3_world() { w.setJobs(nullptr); }
};
struct d3p3_geometry {
    std::shared_ptr<const Hull> hull;
    std::shared_ptr<const TriMesh> mesh;
    std::shared_ptr<const HeightField> field;
    std::shared_ptr<const VoxelGrid> voxels;
};

namespace {
Vec3 in(d3p3_vec v) { return {v.x, v.y, v.z}; }
DVec3 in(d3p3_pos v) { return {v.x, v.y, v.z}; }
Quat in(d3p3_quat q) { return {q.x, q.y, q.z, q.w}; }
d3p3_vec out(Vec3 v) { return {v.x, v.y, v.z}; }
d3p3_pos out(const DVec3& v) { return {v.x, v.y, v.z}; }
d3p3_quat out(Quat q) { return {q.x, q.y, q.z, q.w}; }
BodyType kind(int t) { return t == D3P3_STATIC ? BodyType::Static : (t == D3P3_KINEMATIC ? BodyType::Kinematic : BodyType::Dynamic); }
uint8_t byte(int v) { return uint8_t(std::clamp(v, 0, 255)); }

ShapeDef shape(const d3p3_shape_def* d) {
    ShapeDef s;
    if (!d) return s;
    s.position = in(d->position); s.rotation = in(d->rotation);
    s.density = d->density; s.friction = d->friction; s.restitution = d->restitution; s.rollingResistance = d->rolling_resistance;
    s.surfaceVelocity = in(d->surface_velocity);
    s.sensor = d->sensor != 0; s.material = byte(d->material);
    s.filter = {d->category, d->mask, d->group};
    return s;
}
QueryFilter filter(uint32_t mask, int ignore) { QueryFilter f; f.mask = mask; f.ignoreBody = ignore; return f; }
d3p3_hit out(const RayHit& h) {
    d3p3_hit r{};
    r.hit = h.hit; r.body = h.hit ? h.body : -1; r.shape = h.shape; r.triangle = h.triangle; r.material = h.material;
    r.fraction = h.fraction; r.point = out(h.point); r.normal = out(h.normal);
    return r;
}
template <class T, class F> int list(const T& from, int capacity, bool room, F&& write) {
    const int n = int(from.size());
    if (room) for (int i = 0; i < n && i < capacity; ++i) write(i, from[size_t(i)]);
    return n;
}
int touches(const std::vector<TouchEvent>& e, d3p3_touch* to, int capacity) {
    return list(e, capacity, to != nullptr, [&](int i, const TouchEvent& t) { to[i] = {t.bodyA, t.bodyB, t.shapeA, t.shapeB}; });
}
}  // namespace

extern "C" {

// ---------------------------------------------------------------- world
d3p3_world* d3p3_world_create(void) { return new d3p3_world; }
void d3p3_world_destroy(d3p3_world* w) { delete w; }
d3p3_world* d3p3_world_copy(const d3p3_world* w) { return w ? new d3p3_world(w->w) : nullptr; }
void d3p3_world_set_threads(d3p3_world* w, int threads) {
    if (!w) return;
    w->w.setJobs(nullptr);
    w->jobs.reset(threads == 1 ? nullptr : new Jobs(std::max(threads, 0)));
    w->w.setJobs(w->jobs.get());
}
void d3p3_world_step(d3p3_world* w, float dt) { if (w) w->w.step(dt); }
uint64_t d3p3_world_hash(const d3p3_world* w) { return w ? w->w.stateHash() : 0; }
size_t d3p3_world_memory(const d3p3_world* w) { return w ? w->w.memoryBytes() : 0; }
int d3p3_world_set(d3p3_world* w, const char* name, double value) {
    if (!w || !name) return 1;
    switch (w->reg.set(name, value)) {
        case PropResult::Ok: return 0;
        case PropResult::NotFound: return 1;
        case PropResult::ReadOnly: return 2;
        default: return 3;
    }
}
double d3p3_world_get(const d3p3_world* w, const char* name) {
    double v = 0;
    if (w && name) w->reg.get(name, v);
    return v;
}
int d3p3_world_param_count(const d3p3_world* w) { return w ? int(w->reg.all().size()) : 0; }
int d3p3_world_param(const d3p3_world* w, int i, const char** name, const char** units, const char** description, double* min, double* max, double* def) {
    if (!w || i < 0 || i >= int(w->reg.all().size())) return 0;
    const Property& p = w->reg.all()[size_t(i)];
    if (name) *name = p.path.c_str();
    if (units) *units = p.units.c_str();
    if (description) *description = p.description.c_str();
    if (min) *min = p.min;
    if (max) *max = p.max;
    if (def) *def = p.def;
    return 1;
}

// ---------------------------------------------------------------- geometry
static d3p3_geometry* made(d3p3_geometry g) { return g.hull || g.mesh || g.field || g.voxels ? new d3p3_geometry(std::move(g)) : nullptr; }
static std::vector<Vec3> points(const float* xyz, int count) {
    std::vector<Vec3> p(static_cast<size_t>(count));
    for (int i = 0; i < count; ++i) p[size_t(i)] = {xyz[3 * i], xyz[3 * i + 1], xyz[3 * i + 2]};
    return p;
}
d3p3_geometry* d3p3_hull(const float* xyz, int count, int max_vertices) {
    if (!xyz || count <= 0) return nullptr;
    const std::vector<Vec3> p = points(xyz, count);
    d3p3_geometry g;
    g.hull = buildHull(p.data(), count, max_vertices);
    return made(std::move(g));
}
d3p3_geometry* d3p3_cylinder(float radius, float half_height, int sides) { d3p3_geometry g; g.hull = makeCylinderHull(radius, half_height, sides); return made(std::move(g)); }
d3p3_geometry* d3p3_cone(float radius, float height, int sides) { d3p3_geometry g; g.hull = makeConeHull(radius, height, sides); return made(std::move(g)); }
d3p3_geometry* d3p3_mesh(const float* xyz, int vertex_count, const uint32_t* indices, int triangle_count, const uint8_t* materials) {
    if (!xyz || !indices || vertex_count <= 0 || triangle_count <= 0) return nullptr;
    const std::vector<Vec3> p = points(xyz, vertex_count);
    d3p3_geometry g;
    g.mesh = buildMesh(p.data(), vertex_count, indices, triangle_count, materials);
    return made(std::move(g));
}
d3p3_geometry* d3p3_height_field(int nx, int nz, float cell, const float* heights, const uint8_t* materials) {
    if (!heights || nx < 2 || nz < 2 || int64_t(nx) * nz > (int64_t(1) << 28)) return nullptr;
    d3p3_geometry g;
    g.field = makeHeightField(nx, nz, cell, std::vector<float>(heights, heights + size_t(nx) * size_t(nz)),
                              materials ? std::vector<uint8_t>(materials, materials + size_t(nx - 1) * size_t(nz - 1)) : std::vector<uint8_t>{});
    return made(std::move(g));
}
d3p3_geometry* d3p3_voxels(int nx, int ny, int nz, float cell, const uint8_t* blocks) {
    if (!blocks || nx <= 0 || ny <= 0 || nz <= 0 || nx > 4096 || ny > 4096 || nz > 4096 || int64_t(nx) * ny * nz > (int64_t(1) << 28)) return nullptr;
    auto v = std::make_shared<VoxelGrid>();
    v->nx = nx; v->ny = ny; v->nz = nz; v->cell = cell;
    v->solid.assign(blocks, blocks + size_t(nx) * size_t(ny) * size_t(nz));
    d3p3_geometry g;
    g.voxels = std::move(v);
    return made(std::move(g));
}
void d3p3_geometry_release(d3p3_geometry* g) { delete g; }

// ---------------------------------------------------------------- bodies
d3p3_body_def d3p3_body_def_default(void) {
    d3p3_body_def d{};
    d.type = D3P3_DYNAMIC; d.rotation.w = 1; d.gravity_scale = 1; d.allow_sleep = 1;
    return d;
}
int d3p3_body_create(d3p3_world* w, const d3p3_body_def* d) {
    if (!w || !d) return -1;
    BodyDef b;
    b.type = kind(d->type); b.position = in(d->position); b.rotation = in(d->rotation);
    b.linearVelocity = in(d->velocity); b.angularVelocity = in(d->spin);
    b.gravityScale = d->gravity_scale; b.linearDamping = d->linear_damping; b.angularDamping = d->angular_damping;
    b.allowSleep = d->allow_sleep != 0; b.bullet = d->bullet != 0;
    b.lockLinear = uint8_t(d->lock_linear & 7); b.lockAngular = uint8_t(d->lock_angular & 7);
    b.userData = d->user;
    return w->w.createBody(b);
}
void d3p3_body_destroy(d3p3_world* w, int body) { if (w) w->w.destroyBody(body); }
int d3p3_body_alive(const d3p3_world* w, int body) { return w && w->w.alive(body); }
int d3p3_body_count(const d3p3_world* w) { return w ? w->w.bodyCount() : 0; }
int d3p3_bodies(const d3p3_world* w, int* to, int capacity) {
    return w ? list(w->w.bodies(), capacity, to != nullptr, [&](int i, int b) { to[i] = b; }) : 0;
}

d3p3_shape_def d3p3_shape_def_default(void) {
    const ShapeDef s;
    d3p3_shape_def d{};
    d.rotation.w = 1;
    d.density = s.density; d.friction = s.friction; d.restitution = s.restitution;
    d.category = s.filter.category; d.mask = s.filter.mask;
    return d;
}
int d3p3_add_sphere(d3p3_world* w, int body, const d3p3_shape_def* def, float radius) { return w ? w->w.attachSphere(body, shape(def), radius) : -1; }
int d3p3_add_box(d3p3_world* w, int body, const d3p3_shape_def* def, float hx, float hy, float hz) { return w ? w->w.attachBox(body, shape(def), {hx, hy, hz}) : -1; }
int d3p3_add_capsule(d3p3_world* w, int body, const d3p3_shape_def* def, float half_height, float radius) { return w ? w->w.attachCapsule(body, shape(def), half_height, radius) : -1; }
int d3p3_add_plane(d3p3_world* w, int body, const d3p3_shape_def* def, float nx, float ny, float nz) { return w ? w->w.attachPlane(body, shape(def), {nx, ny, nz}) : -1; }
int d3p3_add_geometry(d3p3_world* w, int body, const d3p3_shape_def* def, const d3p3_geometry* g) {
    if (!w || !g) return -1;
    const ShapeDef s = shape(def);
    if (g->hull) return w->w.attachHull(body, s, g->hull);
    if (g->mesh) return w->w.attachMesh(body, s, g->mesh);
    if (g->field) return w->w.attachHeightField(body, s, g->field);
    return w->w.attachVoxels(body, s, g->voxels);
}
d3p3_shape_view d3p3_shape_get(const d3p3_world* w, int s) {
    ShapeView v;
    d3p3_shape_view r{};
    r.kind = r.body = -1;
    if (!w || !w->w.shape(s, v)) return r;
    r.kind = int(v.type); r.body = v.body;
    r.position = out(v.position); r.rotation = out(v.rotation); r.half = out(v.half); r.radius = v.radius; r.normal = out(v.normal);
    r.material = v.material; r.sensor = v.sensor;
    return r;
}
int d3p3_shapes(const d3p3_world* w, int body, int* to, int capacity) {
    return w ? list(w->w.shapes(body), capacity, to != nullptr, [&](int i, int s) { to[i] = s; }) : 0;
}
void d3p3_shape_destroy(d3p3_world* w, int s) { if (w) w->w.detachShape(s); }
int d3p3_shape_body(const d3p3_world* w, int s) { return w ? w->w.shapeBody(s) : -1; }
void d3p3_shape_set_surface(d3p3_world* w, int s, float friction, float restitution) { if (w) { w->w.setFriction(s, friction); w->w.setRestitution(s, restitution); } }
void d3p3_shape_set_velocity(d3p3_world* w, int s, d3p3_vec v) { if (w) w->w.setSurfaceVelocity(s, in(v)); }
void d3p3_shape_set_filter(d3p3_world* w, int s, uint32_t category, uint32_t mask, int32_t group) { if (w) w->w.setFilter(s, {category, mask, group}); }
void d3p3_shape_set_voxel(d3p3_world* w, int s, int x, int y, int z, int material) { if (w) w->w.setVoxel(s, x, y, z, byte(material)); }

// ---------------------------------------------------------------- state
d3p3_pos d3p3_position(const d3p3_world* w, int b) { return w && w->w.alive(b) ? out(w->w.worldPosition(b)) : d3p3_pos{}; }
d3p3_quat d3p3_rotation(const d3p3_world* w, int b) { return w && w->w.alive(b) ? out(w->w.rotation(b)) : d3p3_quat{}; }
d3p3_vec d3p3_velocity(const d3p3_world* w, int b) { return w ? out(w->w.linearVelocity(b)) : d3p3_vec{}; }
d3p3_vec d3p3_spin(const d3p3_world* w, int b) { return w ? out(w->w.angularVelocity(b)) : d3p3_vec{}; }
float d3p3_mass(const d3p3_world* w, int b) { return w ? w->w.mass(b) : 0.0f; }
uint64_t d3p3_user(const d3p3_world* w, int b) { return w ? w->w.userData(b) : 0; }
int d3p3_awake(const d3p3_world* w, int b) { return w && w->w.isAwake(b); }
void d3p3_poses(const d3p3_world* w, const int* bodies, int count, d3p3_pos origin, float* to) {
    if (!bodies || !to) return;
    const DVec3 o = in(origin);
    for (int i = 0; i < count; ++i, to += 7) {
        const bool ok = w && w->w.alive(bodies[i]);
        const Vec3 p = ok ? w->w.positionFrom(bodies[i], o) : Vec3{};
        const Quat q = ok ? w->w.rotation(bodies[i]) : Quat{0, 0, 0, 0};
        const float v[7] = {p.x, p.y, p.z, q.x, q.y, q.z, q.w};
        std::memcpy(to, v, sizeof v);
    }
}
void d3p3_set_pose(d3p3_world* w, int b, d3p3_pos p, d3p3_quat q) { if (w) w->w.setTransform(b, in(p), in(q)); }
void d3p3_move_to(d3p3_world* w, int b, d3p3_pos p, d3p3_quat q, float dt) { if (w) w->w.moveTo(b, in(p), in(q), dt); }
void d3p3_set_velocity(d3p3_world* w, int b, d3p3_vec v) { if (w) w->w.setLinearVelocity(b, in(v)); }
void d3p3_set_spin(d3p3_world* w, int b, d3p3_vec v) { if (w) w->w.setAngularVelocity(b, in(v)); }
void d3p3_set_type(d3p3_world* w, int b, int type) { if (w) w->w.setBodyType(b, kind(type)); }
void d3p3_set_mass(d3p3_world* w, int b, float kg) { if (w) w->w.setMass(b, kg); }
void d3p3_wake(d3p3_world* w, int b) { if (w) w->w.wake(b); }
void d3p3_sleep(d3p3_world* w, int b) { if (w) w->w.sleep(b); }
void d3p3_force(d3p3_world* w, int b, d3p3_vec f) { if (w) w->w.applyForce(b, in(f)); }
void d3p3_force_at(d3p3_world* w, int b, d3p3_vec f, d3p3_pos p) { if (w) w->w.applyForce(b, in(f), in(p)); }
void d3p3_torque(d3p3_world* w, int b, d3p3_vec t) { if (w) w->w.applyTorque(b, in(t)); }
void d3p3_impulse_at(d3p3_world* w, int b, d3p3_vec i, d3p3_pos p) { if (w) w->w.applyImpulse(b, in(i), in(p)); }
void d3p3_explode(d3p3_world* w, d3p3_pos c, float radius, float impulse) { if (w) w->w.explode(in(c), radius, impulse); }

// ---------------------------------------------------------------- joints
d3p3_joint_def d3p3_joint_def_default(void) {
    const JointDef j;
    d3p3_joint_def d{};
    d.body_a = d.body_b = -1;
    d.axis = out(j.axis); d.axis2 = out(j.axis2);
    d.spring_damping = j.springDamping; d.cone_angle = j.coneAngle; d.length = j.length;
    d.max_force = j.maxForce; d.max_torque = j.maxTorque; d.break_force = j.breakForce; d.break_torque = j.breakTorque;
    return d;
}
int d3p3_joint_create(d3p3_world* w, const d3p3_joint_def* d) {
    if (!w || !d || d->type < D3P3_BALL || d->type > D3P3_MOTOR) return -1;
    JointDef j;
    j.type = JointType(d->type); j.bodyA = d->body_a; j.bodyB = d->body_b;
    j.anchorA = in(d->anchor_a); j.anchorB = in(d->anchor_b); j.axis = in(d->axis); j.axis2 = in(d->axis2);
    j.collideConnected = d->collide_connected != 0;
    j.limit = d->limit != 0; j.lower = d->lower; j.upper = d->upper;
    j.motor = d->motor != 0; j.motorSpeed = d->motor_speed; j.motorForce = d->motor_force;
    j.springHertz = d->spring_hertz; j.springDamping = d->spring_damping; j.springTarget = d->spring_target;
    j.coneAngle = d->cone_angle; j.twistLimit = d->twist_limit != 0; j.twistLower = d->twist_lower; j.twistUpper = d->twist_upper;
    j.length = d->length; j.rope = d->rope != 0;
    j.maxForce = d->max_force; j.maxTorque = d->max_torque; j.breakForce = d->break_force; j.breakTorque = d->break_torque;
    return w->w.createJoint(j);
}
void d3p3_joint_destroy(d3p3_world* w, int j) { if (w) w->w.destroyJoint(j); }
int d3p3_joint_alive(const d3p3_world* w, int j) { return w && w->w.jointAlive(j); }
float d3p3_joint_position(const d3p3_world* w, int j) { return w ? w->w.jointPosition(j) : 0.0f; }
float d3p3_joint_force(const d3p3_world* w, int j) { return w ? w->w.jointForce(j) : 0.0f; }
float d3p3_joint_torque(const d3p3_world* w, int j) { return w ? w->w.jointTorque(j) : 0.0f; }
void d3p3_joint_set_motor(d3p3_world* w, int j, int on, float speed, float force) { if (w) w->w.setJointMotor(j, on != 0, speed, force); }
void d3p3_joint_set_limit(d3p3_world* w, int j, int on, float lower, float upper) { if (w) w->w.setJointLimit(j, on != 0, lower, upper); }
void d3p3_joint_set_spring(d3p3_world* w, int j, float hertz, float damping, float target) { if (w) w->w.setJointSpring(j, hertz, damping, target); }
void d3p3_joint_set_target(d3p3_world* w, int j, d3p3_pos p, d3p3_quat q) { if (w) w->w.setMotorTarget(j, in(p), in(q)); }
void d3p3_joint_set_steer(d3p3_world* w, int j, float angle) { if (w) w->w.setWheelSteer(j, angle); }

// ---------------------------------------------------------------- questions
d3p3_hit d3p3_raycast(const d3p3_world* w, d3p3_pos o, d3p3_vec d, uint32_t mask, int ignore) { return out(w ? w->w.raycast(in(o), in(d), filter(mask, ignore)) : RayHit{}); }
d3p3_hit d3p3_sweep_sphere(const d3p3_world* w, d3p3_pos o, float radius, d3p3_vec d, uint32_t mask, int ignore) {
    return out(w ? w->w.sweep(QueryShape::sphere(radius), in(o), {}, in(d), filter(mask, ignore)) : RayHit{});
}
int d3p3_overlap_sphere(const d3p3_world* w, d3p3_pos c, float radius, uint32_t mask, int* to, int capacity) {
    return w ? list(w->w.overlap(QueryShape::sphere(radius), in(c), {}, filter(mask, -2)), capacity, to != nullptr, [&](int i, int b) { to[i] = b; }) : 0;
}

// ---------------------------------------------------------------- events
int d3p3_touch_begins(const d3p3_world* w, d3p3_touch* to, int capacity) { return w ? touches(w->w.touchBegins(), to, capacity) : 0; }
int d3p3_touch_ends(const d3p3_world* w, d3p3_touch* to, int capacity) { return w ? touches(w->w.touchEnds(), to, capacity) : 0; }
int d3p3_impacts(const d3p3_world* w, d3p3_impact* to, int capacity) {
    return w ? list(w->w.hits(), capacity, to != nullptr, [&](int i, const HitEvent& h) {
        to[i] = {h.bodyA, h.bodyB, h.shapeA, h.shapeB, h.materialA, h.materialB, out(h.point), out(h.normal), h.speed, h.impulse};
    }) : 0;
}
int d3p3_senses(const d3p3_world* w, d3p3_sense* to, int capacity) {
    return w ? list(w->w.sensorEvents(), capacity, to != nullptr, [&](int i, const SensorEvent& e) { to[i] = {e.sensorBody, e.sensorShape, e.body, e.shape, e.entered}; }) : 0;
}
int d3p3_joint_breaks(const d3p3_world* w, int* to, int capacity) {
    return w ? list(w->w.jointBreaks(), capacity, to != nullptr, [&](int i, const JointBreakEvent& e) { to[i] = e.joint; }) : 0;
}
size_t d3p3_explain(const d3p3_world* w, int a, int b, char* to, size_t capacity) {
    const std::string s = w ? (w->w.contactPoints(a, b) > 0 ? w->w.explainContact(a, b) : w->w.whyNotColliding(a, b)) : std::string();
    if (to && capacity) {
        const size_t n = std::min(s.size(), capacity - 1);
        std::memcpy(to, s.data(), n);
        to[n] = 0;
    }
    return s.size();
}

}  // extern "C"
