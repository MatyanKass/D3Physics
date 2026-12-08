#include "d3/physics/c_api.h"

#include "d3/physics/cells/cell_world.h"
#include "d3/physics/d2/world.h"
#include "d3/physics/view.h"

using namespace d3::phys;

struct d3p_world { d2::World w; };
struct d3p_cells { cells::CellWorld c; d3p_cells(int w, int h) : c(w, h) {} };

extern "C" {

d3p_world* d3p_world_create(float gx, float gy) {
    d3p_world* w = new d3p_world;
    w->w.params.gravity = {gx, gy};
    return w;
}
void d3p_world_destroy(d3p_world* w) { delete w; }
int d3p_body_create(d3p_world* w, int type, float x, float y, float angle) {
    if (!w) return -1;
    d2::BodyDef bd;
    bd.type = type == 0 ? d2::BodyType::Static : (type == 1 ? d2::BodyType::Kinematic : d2::BodyType::Dynamic);
    bd.position = {x, y}; bd.angle = angle;
    return w->w.createBody(bd);
}
void d3p_body_destroy(d3p_world* w, int body) { if (w) w->w.destroyBody(body); }
static d2::ShapeDef shapeDef(float density, float friction, float restitution) {
    d2::ShapeDef sd;
    sd.density = density; sd.friction = friction; sd.restitution = restitution;
    return sd;
}
int d3p_body_add_box(d3p_world* w, int body, float hw, float hh, float density, float friction, float restitution) {
    return w && w->w.isAlive(body) ? w->w.addBox(body, hw, hh, shapeDef(density, friction, restitution)) : -1;
}
int d3p_body_add_circle(d3p_world* w, int body, float radius, float density, float friction, float restitution) {
    return w && w->w.isAlive(body) ? w->w.addCircle(body, {}, radius, shapeDef(density, friction, restitution)) : -1;
}
void d3p_world_step(d3p_world* w, float dt) { if (w) w->w.step(dt); }
void d3p_body_get(const d3p_world* w, int body, float* x, float* y, float* angle) {
    bool ok = w && w->w.isAlive(body);
    d2::Vec2 p = ok ? w->w.position(body) : d2::Vec2{};
    if (x) *x = p.x;
    if (y) *y = p.y;
    if (angle) *angle = ok ? w->w.angle(body) : 0.0f;
}
void d3p_body_get_velocity(const d3p_world* w, int body, float* vx, float* vy, float* angular) {
    bool ok = w && w->w.isAlive(body);
    d2::Vec2 v = ok ? w->w.linearVelocity(body) : d2::Vec2{};
    if (vx) *vx = v.x;
    if (vy) *vy = v.y;
    if (angular) *angular = ok ? w->w.angularVelocity(body) : 0.0f;
}
void d3p_body_set_velocity(d3p_world* w, int body, float vx, float vy, float angular) {
    if (!w || !w->w.isAlive(body)) return;
    w->w.setLinearVelocity(body, {vx, vy});
    w->w.setAngularVelocity(body, angular);
}
void d3p_body_apply_impulse(d3p_world* w, int body, float ix, float iy, float px, float py) {
    if (w && w->w.isAlive(body)) w->w.applyImpulse(body, {ix, iy}, {px, py});
}
int d3p_world_raycast(const d3p_world* w, float ox, float oy, float dx, float dy, float* hx, float* hy, float* nx, float* ny, int* body) {
    if (!w) return 0;
    d2::RayHit h = w->w.raycast({ox, oy}, {dx, dy});
    if (!h.hit) return 0;
    if (hx) *hx = h.point.x;
    if (hy) *hy = h.point.y;
    if (nx) *nx = h.normal.x;
    if (ny) *ny = h.normal.y;
    if (body) *body = h.body;
    return 1;
}
int d3p_world_contact_count(const d3p_world* w) { return w ? w->w.contactCount() : 0; }
uint64_t d3p_world_hash(const d3p_world* w) { return w ? w->w.stateHash() : 0; }

d3p_cells* d3p_cells_create(int width, int height, float cellSize) {
    if (width <= 0 || height <= 0) return nullptr;
    d3p_cells* c = new d3p_cells(width, height);
    c->c.addStandardMaterials();
    if (cellSize > 0) c->c.params.cellSize = cellSize;
    return c;
}
void d3p_cells_destroy(d3p_cells* c) { delete c; }
int d3p_cells_material(const d3p_cells* c, const char* name) { return c && name ? c->c.findMaterial(name) : -1; }
static bool okCell(const d3p_cells* c, int x, int y) { return c && c->c.inside(x, y); }
void d3p_cells_set(d3p_cells* c, int x, int y, int m) { if (okCell(c, x, y) && m >= 0 && m < c->c.materialCount()) c->c.set(x, y, m); }
void d3p_cells_fill(d3p_cells* c, int x0, int y0, int x1, int y1, int m) {
    if (!c || m < 0 || m >= c->c.materialCount()) return;
    for (int y = y0; y <= y1; ++y)
        for (int x = x0; x <= x1; ++x) c->c.set(x, y, m);  // set() ignores cells outside the world
}
int d3p_cells_get(const d3p_cells* c, int x, int y) { return okCell(c, x, y) ? c->c.get(x, y) : -1; }
float d3p_cells_temperature(const d3p_cells* c, int x, int y) { return okCell(c, x, y) ? c->c.temperature(x, y) : 0.0f; }
void d3p_cells_set_temperature(d3p_cells* c, int x, int y, float k) { if (okCell(c, x, y)) c->c.setTemperature(x, y, k); }
void d3p_cells_tick(d3p_cells* c) { if (c) c->c.tick(); }
void d3p_cells_render(const d3p_cells* c, int mode, uint8_t* out) {
    if (!c || !out) return;
    view::CellMode m = mode == 1 ? view::CellMode::Temperature : (mode == 2 ? view::CellMode::Pressure : (mode == 3 ? view::CellMode::Current : view::CellMode::Material));
    d3::Image img = view::renderCells(c->c, 1, m);
    for (int y = 0; y < img.height(); ++y)
        for (int x = 0; x < img.width(); ++x) {
            d3::Color col = img.get(x, y);
            uint8_t* p = out + (size_t(y) * size_t(img.width()) + size_t(x)) * 4;
            p[0] = col.r; p[1] = col.g; p[2] = col.b; p[3] = col.a;
        }
}
uint64_t d3p_cells_hash(const d3p_cells* c) { return c ? c->c.stateHash() : 0; }

}  // extern "C"
