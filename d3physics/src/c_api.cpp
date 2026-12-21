#include <cstring>
#include "d3/physics/c_api.h"

#include <algorithm>

#include "d3/physics/cells/cell_bodies.h"
#include "d3/physics/cells/cell_world.h"
#include "d3/physics/cells/presets.h"
#include "d3/physics/d2/world.h"
#include "d3/physics/view.h"

using namespace d3::phys;

struct d3p_world { d2::World w; };
struct d3p_cells { cells::CellWorld c; d3p_cells(int w, int h) : c(w, h) {} };
struct d3p_cell_bodies { cells::CellBodies b; d3p_cell_bodies(d2::World& w, cells::CellWorld& c, d2::Vec2 o) : b(w, c, o) {} };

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
    if (x0 > x1) std::swap(x0, x1);
    if (y0 > y1) std::swap(y0, y1);
    x0 = std::max(x0, 0); y0 = std::max(y0, 0); x1 = std::min(x1, c->c.width() - 1); y1 = std::min(y1, c->c.height() - 1);
    for (int y = y0; y <= y1; ++y)
        for (int x = x0; x <= x1; ++x) c->c.set(x, y, m);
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

static bool okMat(const d3p_cells* c, int m) { return c && m >= 0 && m < c->c.materialCount(); }
int d3p_cells_paint(d3p_cells* c, int m, int x, int y, int radius) { return okMat(c, m) ? c->c.paint(x, y, radius, m) : 0; }
d3p_cell_probe d3p_cells_probe(const d3p_cells* c, int x, int y) {
    d3p_cell_probe p{-1, 0.0f, 0.0f, 0.0f};
    if (!okCell(c, x, y)) return p;
    p.material = c->c.get(x, y); p.temperature_k = c->c.temperature(x, y); p.pressure_atm = c->c.pressure(x, y); p.humidity = c->c.humidity(x, y);
    return p;
}
d3p_cell_stats d3p_cells_stats(const d3p_cells* c) {
    d3p_cell_stats s{};
    if (!c) return s;
    s.ticks = c->c.ticks();
    const uint8_t* m = c->c.materials();
    const size_t n = size_t(c->c.width()) * size_t(c->c.height());
    for (size_t i = 0; i < n; ++i) ++s.cells_by_state[int(c->c.material(m[i]).state)];
    s.mass_kg_per_m = c->c.mass(); s.heat_j_per_m = c->c.heatEnergy();
    return s;
}
void d3p_cells_step(d3p_cells* c, int ticks) { if (c) for (int i = 0; i < ticks; ++i) c->c.tick(); }
void d3p_cells_set_phases(d3p_cells* c, unsigned flags) { if (c) c->c.phases = flags & cells::CellWorld::AllPhases; }
void d3p_cells_set_threads(d3p_cells* c, int threads) { if (c) c->c.params.threads = threads < 0 ? 0 : threads; }
void d3p_cells_set_optimization(d3p_cells* c, int level) { if (c) c->c.setOptimization(level); }
int d3p_cells_width(const d3p_cells* c) { return c ? c->c.width() : 0; }
int d3p_cells_height(const d3p_cells* c) { return c ? c->c.height() : 0; }
const uint8_t* d3p_cells_materials(const d3p_cells* c) { return c ? c->c.materials() : nullptr; }
const float* d3p_cells_temperatures(const d3p_cells* c) { return c ? c->c.temperatures() : nullptr; }
const float* d3p_cells_humidities(const d3p_cells* c) { return c ? c->c.humidities() : nullptr; }
void d3p_cells_set_humidity(d3p_cells* c, int x, int y, float h) { if (c) c->c.setHumidity(x, y, h); }
int d3p_cells_take_dirty(d3p_cells* c, int* x0, int* y0, int* x1, int* y1) {
    int a, b, d, e;
    if (!c || !c->c.takeDirty(a, b, d, e)) return 0;
    if (x0) *x0 = a;
    if (y0) *y0 = b;
    if (x1) *x1 = d;
    if (y1) *y1 = e;
    return 1;
}
size_t d3p_cells_save(const d3p_cells* c, uint8_t* out, size_t capacity) {
    if (!c) return 0;
    std::vector<uint8_t> b = c->c.save();
    if (out && capacity >= b.size()) std::memcpy(out, b.data(), b.size());
    return b.size();
}
int d3p_cells_load(d3p_cells* c, const uint8_t* data, size_t size) { return c && c->c.load(data, size) ? 1 : 0; }
const int8_t* d3p_cells_motion(const d3p_cells* c) { return c ? c->c.motion() : nullptr; }
void d3p_cells_set_focus(d3p_cells* c, int x0, int y0, int x1, int y1) { if (c) c->c.setFocus(x0, y0, x1, y1); }
int d3p_cells_events(const d3p_cells* c, int* out, int capacity) {
    if (!c) return 0;
    const auto& ev = c->c.stateEvents();
    for (int i = 0; out && i < capacity && i < int(ev.size()); ++i) {
        out[i * 4] = ev[size_t(i)].x; out[i * 4 + 1] = ev[size_t(i)].y; out[i * 4 + 2] = ev[size_t(i)].from; out[i * 4 + 3] = ev[size_t(i)].to;
    }
    return int(ev.size());
}
d3p_material_info d3p_cells_material_info(const d3p_cells* c, int m) {
    d3p_material_info info{-1, 0, 0, 0, 0, 0, 0};
    if (!okMat(c, m)) return info;
    const auto& mat = c->c.material(m);
    info.state = int(mat.state); info.color = mat.color; info.density = mat.density;
    info.emissive = mat.igniter ? 1 : 0;
    info.glow_from_k = mat.state == cells::State::Gas ? 0.0f : 800.0f;
    info.opacity = mat.state == cells::State::Gas ? 0.02f : (mat.state == cells::State::Liquid ? 0.3f : 1.0f);
    info.porosity = mat.porosity;
    return info;
}
void d3p_cells_set_seed(d3p_cells* c, uint32_t seed) { if (c) c->c.params.seed = seed; }
void d3p_cells_set_realistic(d3p_cells* c, int on) { if (c) c->c.params.realistic = on != 0; }
int d3p_cells_realistic(const d3p_cells* c) { return c && c->c.params.realistic ? 1 : 0; }
void d3p_cells_set_pressure(d3p_cells* c, int x, int y, float atm) { if (c) c->c.setPressure(x, y, atm); }
void d3p_cell_bodies_set_displace(d3p_cell_bodies* cb, int on) {
    if (!cb) return;
    cb->b.displace = on != 0;
    if (!on) cb->b.removeBlocks();
}
d3p_cell_bodies* d3p_cell_bodies_create(d3p_world* w, d3p_cells* c, float ox, float oy) {
    return w && c ? new d3p_cell_bodies(w->w, c->c, {ox, oy}) : nullptr;
}
void d3p_cell_bodies_update(d3p_cell_bodies* cb) { if (cb) cb->b.update(); }
void d3p_cell_bodies_set_origin(d3p_cell_bodies* cb, float ox, float oy) { if (cb) cb->b.setOrigin({ox, oy}); }
void d3p_cell_bodies_set_enabled(d3p_cell_bodies* cb, int on) {
    if (!cb) return;
    cb->b.enabled = on != 0;
    if (!on) cb->b.removeTerrain();
}
float d3p_cell_bodies_submerged(const d3p_cell_bodies* cb, int body) { return cb ? cb->b.submerged(body) : 0.0f; }
void d3p_cell_bodies_destroy(d3p_cell_bodies* cb) { if (cb) { cb->b.removeTerrain(); delete cb; } }
void d3p_cells_set_direction(d3p_cells* c, int x, int y, int dir) { if (c) c->c.setDirection(x, y, dir); }
int d3p_cells_direction(const d3p_cells* c, int x, int y) { return c ? c->c.direction(x, y) : 0; }
void d3p_cells_set_slowness(d3p_cells* c, int x, int y, int slow) { if (c) c->c.setSlowness(x, y, slow); }
int d3p_cells_carried(const d3p_cells* c, int x, int y) { return c ? c->c.carried(x, y) : -1; }
int d3p_cells_paint_stroke(d3p_cells* c, int m, int x0, int y0, int x1, int y1, int r) { return okMat(c, m) ? c->c.paintStroke(x0, y0, x1, y1, r, m) : 0; }
void d3p_cells_set_control(d3p_cells* c, int channel, float v) { if (c) c->c.setControl(channel, v); }
double d3p_cells_energy(const d3p_cells* c) { return c ? c->c.energyMade() : 0.0; }
double d3p_cells_power(const d3p_cells* c) { return c ? c->c.power() : 0.0; }
int d3p_preset_size(const char* id, int* width, int* height) {
    const cells::Preset* p = id ? cells::findPreset(id) : nullptr;
    if (!p) return 0;
    if (width) *width = p->width;
    if (height) *height = p->height;
    return 1;
}
int d3p_cells_build_preset(d3p_cells* c, const char* id) { return c && id && cells::buildPreset(id, c->c) ? 1 : 0; }
int d3p_cells_material_count(const d3p_cells* c) { return c ? c->c.materialCount() : 0; }
uint32_t d3p_cells_material_color(const d3p_cells* c, int m) { return okMat(c, m) ? c->c.material(m).color : 0; }
const char* d3p_cells_material_name(const d3p_cells* c, int m) { return okMat(c, m) ? c->c.material(m).name.c_str() : ""; }
int d3p_cells_material_state(const d3p_cells* c, int m) { return okMat(c, m) ? int(c->c.material(m).state) : -1; }
int d3p_cells_material_hidden(const d3p_cells* c, int m) { return okMat(c, m) && c->c.material(m).hidden ? 1 : 0; }
int d3p_palette_count(void) { return int(cells::palette().size()); }
int d3p_palette_item(int i, const char** id, const char** ru, const char** group, const char** kind, const char** material) {
    const auto& p = cells::palette();
    if (i < 0 || i >= int(p.size())) return 0;
    const auto& it = p[size_t(i)];
    if (id) *id = it.id.c_str();
    if (ru) *ru = it.nameRu.c_str();
    if (group) *group = it.group.c_str();
    if (kind) *kind = it.kind.c_str();
    if (material) *material = it.material.c_str();
    return 1;
}
int d3p_palette_variant_count(int i) { const auto& p = cells::palette(); return i >= 0 && i < int(p.size()) ? int(p[size_t(i)].variantsRu.size()) : 0; }
const char* d3p_palette_variant_ru(int i, int v) {
    const auto& p = cells::palette();
    if (i < 0 || i >= int(p.size()) || v < 0 || v >= int(p[size_t(i)].variantsRu.size())) return "";
    return p[size_t(i)].variantsRu[size_t(v)].c_str();
}
void d3p_cells_set_paint_variant(d3p_cells* c, int v) { if (c) c->c.setPaintVariant(v); }
void d3p_cells_set_variant(d3p_cells* c, int x, int y, int v) { if (c) c->c.setVariant(x, y, v); }
int d3p_cells_variant(const d3p_cells* c, int x, int y) { return c ? c->c.variant(x, y) : 0; }
int d3p_cells_material_variants(const d3p_cells* c, int m) { return okMat(c, m) ? int(c->c.material(m).variants.size()) : 0; }
void d3p_cells_set_source(d3p_cells* c, int x, int y, int m) { if (c) c->c.setSource(x, y, m); }
int d3p_cells_source(const d3p_cells* c, int x, int y) { return c ? c->c.sourceMaterial(x, y) : -1; }
float d3p_cells_current(const d3p_cells* c, int x, int y) { return c && c->c.inside(x, y) ? c->c.current(x, y) : 0.0f; }
int d3p_cells_signal(const d3p_cells* c, int x, int y) { return c ? c->c.signal(x, y) : 0; }
int d3p_cells_lit(const d3p_cells* c, int x, int y) { return c && c->c.lit(x, y) ? 1 : 0; }
void d3p_cells_set_switch(d3p_cells* c, int x, int y, int on) { if (c) c->c.setSwitch(x, y, on != 0); }
int d3p_cells_switch_on(const d3p_cells* c, int x, int y) { return c && c->c.switchOn(x, y) ? 1 : 0; }
int d3p_cells_beams(const d3p_cells* c, int* out, int capacity) {
    if (!c) return 0;
    const auto& b = c->c.beams();
    for (int i = 0; out && i < capacity && i < int(b.size()); ++i) {
        out[i * 4] = b[size_t(i)].x0; out[i * 4 + 1] = b[size_t(i)].y0; out[i * 4 + 2] = b[size_t(i)].x1; out[i * 4 + 3] = b[size_t(i)].y1;
    }
    return int(b.size());
}
int d3p_cell_bodies_make_piece(d3p_cell_bodies* cb, int x0, int y0, int x1, int y1) { return cb ? cb->b.makePiece(x0, y0, x1, y1) : -1; }
int d3p_cell_bodies_release_piece(d3p_cell_bodies* cb, int p) { return cb && cb->b.releasePiece(p) ? 1 : 0; }
void d3p_cell_bodies_destroy_piece(d3p_cell_bodies* cb, int p) { if (cb) cb->b.destroyPiece(p); }
size_t d3p_cell_bodies_save_pieces(const d3p_cell_bodies* cb, uint8_t* out, size_t capacity) {
    if (!cb) return 0;
    std::vector<uint8_t> b = cb->b.savePieces();
    if (out && capacity >= b.size()) std::memcpy(out, b.data(), b.size());
    return b.size();
}
int d3p_cell_bodies_load_pieces(d3p_cell_bodies* cb, const uint8_t* data, size_t size) { return cb && cb->b.loadPieces(data, size) ? 1 : 0; }
int d3p_cell_bodies_piece_at(const d3p_cell_bodies* cb, float x, float y) { return cb ? cb->b.pieceAt({x, y}) : -1; }
int d3p_cell_bodies_piece_body(const d3p_cell_bodies* cb, int p) { return cb ? cb->b.pieceBody(p) : -1; }
void d3p_cell_bodies_set_piece_props(d3p_cell_bodies* cb, int p, int fixed, float friction, float bounce, float densityScale, float gravityScale) {
    if (!cb) return;
    cells::CellBodies::PieceProps pr;
    pr.fixed = fixed != 0; pr.friction = friction; pr.bounce = bounce; pr.densityScale = densityScale; pr.gravityScale = gravityScale;
    cb->b.setPieceProps(p, pr);
}
void d3p_cell_bodies_set_piece_pose(d3p_cell_bodies* cb, int p, float x, float y, float a) { if (cb) cb->b.setPiecePose(p, {x, y}, a); }
int d3p_cell_bodies_piece_size(const d3p_cell_bodies* cb, int p, int* w, int* h) {
    if (!cb || !cb->b.pieceAlive(p)) return 0;
    if (w) *w = cb->b.pieceWidth(p);
    if (h) *h = cb->b.pieceHeight(p);
    return 1;
}
int d3p_cell_bodies_piece_material(const d3p_cell_bodies* cb, int p, int cx, int cy) { return cb ? cb->b.pieceMaterial(p, cx, cy) : -1; }
void d3p_cell_bodies_piece_cell_center(const d3p_cell_bodies* cb, int p, int cx, int cy, float* x, float* y) {
    const d2::Vec2 c = cb ? cb->b.pieceCellCenter(p, cx, cy) : d2::Vec2{};
    if (x) *x = c.x;
    if (y) *y = c.y;
}
int d3p_cell_bodies_grab(d3p_cell_bodies* cb, float x, float y) { return cb && cb->b.grab({x, y}) ? 1 : 0; }
void d3p_cell_bodies_drag_to(d3p_cell_bodies* cb, float x, float y) { if (cb) cb->b.dragTo({x, y}); }
void d3p_cell_bodies_let_go(d3p_cell_bodies* cb) { if (cb) cb->b.letGo(); }
int d3p_cell_bodies_add_crate(d3p_cell_bodies* cb, int x, int y, int w, int h, int m) { return cb ? cb->b.addCrate(x, y, w, h, m) : -1; }

}  // extern "C"
