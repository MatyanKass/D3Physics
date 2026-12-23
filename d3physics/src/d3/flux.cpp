// D3 Physics 3D: Flux - light, schedule, questions.
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstring>

#include "flux_impl.h"
#include "world_impl.h"

namespace d3::phys::dim3 {

using namespace flux;
using namespace d3::simd;
using Clock = std::chrono::steady_clock;

static constexpr float kPiF = 3.14159265358979f;
static constexpr double kStefan = 5.670374419e-8;  // W/m^2/K^4
static constexpr int kAside = 24;                  // of 255: how far direct light is asked from a wall beside the middle of a cell
static constexpr int kQuick = 4;                   // cycles after a big change that replace the old light at once

static float ms(Clock::time_point t) { return std::chrono::duration<float, std::milli>(Clock::now() - t).count(); }
static float finiteOr(float v, float d) { return std::isfinite(v) ? v : d; }
static float power(float v) { return clampf(finiteOr(v, 0), -1e15f, 1e15f); }  // beyond any lamp, and sums and squares of it still fit a float
static float kelvin(float v, float d) { return clampf(finiteOr(v, d), 0, 1e5f); }
static Radiant clean(Radiant r) { return {power(r.r), power(r.g), power(r.b), power(r.heat)}; }
static bool finite(const DVec3& p) { return std::isfinite(p.x) && std::isfinite(p.y) && std::isfinite(p.z); }

FluxMaterial fluxMaterial(const Material& m) {
    FluxMaterial f;
    const float r = m.reflectance > 0 ? m.reflectance : 0.5f;
    f.albedo = {r, r, r, 0.1f};
    f.clear = m.transmittance > 0.05f;
    f.ior = m.ior > 1 ? m.ior : 1.5f;
    if (f.clear) {  // the given share passes a pane of 5 mm besides the reflection
        const float a = -det::log(clampf(m.transmittance / (1 - paneReflection(1, f.ior)), 0.01f, 1)) / 0.005f;
        f.absorption = {a, a, a, 500};
    }
    f.gamma = 0.0077f * m.density;  // 662 keV: about 0.077 cm^2/g for everything light
    for (int b = 0; b < kBands; ++b) { f.soundAbsorption[b] = m.absorption[b]; f.soundLossDb[b] = m.insulationDb[b]; }
    f.wallThickness = f.clear ? 0.005f : 0.1f;
    return f;
}

// ---------------------------------------------------------------- light from outside

F4 SkyInflow::radiance(Vec3 travel) const {
    const float y = -travel.y;
    const F4 h = f4(sky.horizon);
    if (y >= 0) return (h + (f4(sky.zenith) - h) * splat(y)) * splat(dim);
    return f4(sky.ground) * splat(dim);
}
void SkyInflow::at(const Sweeper& s, int k, int, int, int, F4* out) const {
    const F4 r = radiance(s.d[k]);
    for (int i = 0; i < fineCells; ++i) out[i] = r;
}
static constexpr uint16_t kNoCell = 65535;
void CoarseInflow::prepare() const {
    const Transport::Record& rec = coarse->record;
    const int64_t* c = fine->grid->corner;
    const int64_t now[7] = {c[0], c[1], c[2], rec.corner[0], rec.corner[1], rec.corner[2], int64_t(coarse->cycle)};
    if (!rec.valid || std::equal(now, now + 7, from)) return;
    std::copy(now, now + 7, from);
    const int n = fine->n, nc = rec.nc;
    map.resize(size_t(6 * n * n));
    const Field& f = coarse->field;
    // centres of our cells in cells of the coarser level, from its corner
    const DVec3 o = fine->grid->cornerPoint(), q = fieldCorner(f);
    const double k = 1 / double(ratio), first[3] = {(o.x - q.x) / double(f.h) + 0.5 * k, (o.y - q.y) / double(f.h) + 0.5 * k, (o.z - q.z) / double(f.h) + 0.5 * k};
    int low[3];  // first cell of the record in the coarser field
    for (int a = 0; a < 3; ++a) low[a] = int(std::clamp<int64_t>(rec.corner[a] - f.corner[a], -4096, 4096));
    bool collected = false;  // the shapes around the coarse cell at hand
    int home[3] = {0, 0, 0};
    // What the faces say about the eight coarse centres around: where whole flat walls cross (cells / 255 from x along each axis)
    // and whether that is all there is.
    struct Around { bool made, blocked, sure; float wall[3]; };
    const auto look = [&](const int x[3], const float e[3]) {
        Around r{true, false, true, {1e9f, 1e9f, 1e9f}};
        if (x[0] < 0 || x[1] < 0 || x[2] < 0 || x[0] >= f.n || x[1] >= f.n || x[2] >= f.n) return r;  // nothing known
        const int step[3] = {e[0] < 0 ? -1 : 1, e[1] < 0 ? -f.n : f.n, e[2] < 0 ? -f.n * f.n : f.n * f.n}, cell = f.cellOf(x[0], x[1], x[2]);
        r.blocked = f.open[size_t(cell)] & 8;
        for (int a = 0; a < 3; ++a) r.sure = r.sure && (e[a] < 0 ? x[a] > 0 : x[a] + 1 < f.n);
        if (r.blocked || !r.sure) return r;
        for (int a = 0; a < 3; ++a) {
            const int side = 2 * a + (e[a] < 0), o1 = step[(a + 1) % 3], o2 = step[(a + 2) % 3];
            int closed = 0;
            float least = 1e9f, most = -1;
            for (int k = 0; k < 4; ++k) {
                const int from = cell + (k & 1 ? o1 : 0) + (k & 2 ? o2 : 0), to = from + step[a];
                if (f.open[size_t(e[a] < 0 ? to : from)] >> a & 1) continue;
                ++closed;
                const int32_t p = f.probe[size_t(from)], q = f.probe[size_t(to)];
                const int t = p >= 0 && f.cut[size_t(p) * 6 + size_t(side)] < 255 ? f.cut[size_t(p) * 6 + size_t(side)] : (q >= 0 ? 255 - f.cut[size_t(q) * 6 + size_t(side ^ 1)] : 0);
                least = std::min(least, float(t)); most = std::max(most, float(t));
            }
            if (closed == 4 && most - least <= 6) r.wall[a] = least; else r.sure = r.sure && closed == 0;
        }
        return r;
    };
    // Is nothing between the centre of the coarse cell x and the place e cells from it? At the ends of walls and beside slanted
    // ones the true shapes decide.
    const auto reaches = [&](const Around& r, const int x[3], const float e[3]) {
        if (r.blocked) return false;
        bool sure = r.sure;
        for (int a = 0; a < 3; ++a) {
            const float over = std::fabs(e[a]) * 255 - r.wall[a];
            if (over > 8) return false;
            sure = sure && over < -8;
        }
        if (sure) return true;
        const auto at = [&](int a, double k) { return (a == 0 ? q.x : (a == 1 ? q.y : q.z)) + (double(x[a]) + 0.5 + k * double(e[a])) * double(f.h); };
        if (!collected) {
            const double h = double(f.h);  // centres of the cells around
            const DVec3 c0{q.x + (double(home[0]) + 0.5) * h, q.y + (double(home[1]) + 0.5) * h, q.z + (double(home[2]) + 0.5) * h};
            collect(scene, {c0.x - h, c0.y - h, c0.z - h}, {c0.x + h, c0.y + h, c0.z + h}, shapes);
            collected = true;
        }
        return clear(scene, shapes, {at(0, 1), at(1, 1), at(2, 1)}, {at(0, 0), at(1, 0), at(2, 0)});
    };
    // per axis and cell of ours: the coarse cell we are in and the way from its centre
    int in[3][128];
    float off[3][128];
    for (int a = 0; a < 3; ++a) for (int i = 0; i < n; ++i) {
        in[a][i] = low[a] + std::clamp(int(std::floor((double(i) + 0.5) * k + double(c[a]) * k - double(rec.corner[a]))), 0, nc - 1);
        off[a][i] = float(clampf(float(first[a] + k * double(i) - double(in[a][i]) - 0.5), -1, 1));
    }
    const int half = ratio / 2;
    for (int side = 0; side < 6; ++side) {
        const int w = side >> 1, u = (w + 1) % 3, v = (w + 2) % 3, edge = side & 1 ? n - 1 : 0;
        Around around[4];
        // coarse cell by coarse cell, quarter by quarter
        for (int bj = 0; bj < n; bj += ratio) for (int bi = 0; bi < n; bi += ratio) {
            home[w] = in[w][edge]; home[u] = in[u][bi]; home[v] = in[v][bj];
            collected = false;
            for (int quarter = 0; quarter < 4; ++quarter) {
                for (Around& r : around) r.made = false;
                const int i0 = bi + (quarter & 1) * half, j0 = bj + (quarter >> 1) * half;
                const int su = off[u][i0] < 0 ? -1 : 1, sv = off[v][j0] < 0 ? -1 : 1;
                for (int j = j0; j < j0 + half; ++j) for (int i = i0; i < i0 + half; ++i) {
                    uint16_t found = kNoCell;
                    const bool uFirst = std::fabs(off[u][i]) >= std::fabs(off[v][j]);
                    for (int t = 0; t < 4 && found == kNoCell; ++t) {  // the cell itself, then its neighbours on the side where we are
                        const bool stepU = t == 3 || t == (uFirst ? 1 : 2), stepV = t == 3 || t == (uFirst ? 2 : 1);
                        int y[3];
                        float d[3];
                        y[w] = home[w]; y[u] = home[u] + (stepU ? su : 0); y[v] = home[v] + (stepV ? sv : 0);
                        const int ru = y[u] - low[u], rv = y[v] - low[v];
                        if (ru < 0 || rv < 0 || ru >= nc || rv >= nc) continue;
                        d[w] = off[w][edge]; d[u] = off[u][i] - float(stepU ? su : 0); d[v] = off[v][j] - float(stepV ? sv : 0);
                        Around& r = around[stepU + 2 * stepV];
                        if (!r.made) r = look(y, d);
                        if (reaches(r, y, d)) found = uint16_t(ru | rv << 8);
                    }
                    map[size_t((side * n + j) * n + i)] = found;
                }
            }
        }
    }
}
void CoarseInflow::at(const Sweeper& s, int k, int face, int layer, int g, F4* out) const {
    const Transport::Record& rec = coarse->record;
    if (!rec.valid) { sky->at(s, k, face, layer, g, out); return; }
    const int nc = rec.nc, G = coarse->groups, n = fine->n, W = s.main;
    const size_t sq = size_t(nc) * size_t(nc) * size_t(G);
    const F4* r = &rec.rays[size_t(Transport::slotOf(s.octant, W, k, coarse->perCycle)) * 3 * sq] + size_t(face) * sq + g;
    // face 0: across U = W + 1, along V = U + 1 at layer w; 1: across V, along U = V + 2 at layer w; 2: across W, along U in row v
    const int axis = (W + 1 + face) % 3;
    const uint16_t* m = &map[size_t((2 * axis + ((s.octant >> axis) & 1)) * n * n)];
    const int start = face == 0 ? layer * n : (face == 1 ? layer : layer * n), step = face == 1 ? n : 1;
    for (int i = 0; i < n; ++i) {
        const int q = m[start + i * step];
        if (q == kNoCell) { out[i] = zero(); continue; }
        // the record keeps its three faces layer by layer or row by row: see Transport::recordLayer
        const int a = q & 255, b = q >> 8, place = face == 1 ? a * nc + b : b * nc + a;
        out[i] = r[size_t(place) * size_t(G)];
    }
}

// ---------------------------------------------------------------- structure

static int powerOfTwo(int v, int lo, int hi) { int r = lo; while (r < v && r < hi) r *= 2; return r; }

void Flux::Data::build() {
    FluxParams& p = *params;
    p.cells = powerOfTwo(p.cells, 32, 128);
    p.levels = std::clamp(p.levels, 1, 5);
    p.ratio = powerOfTwo(p.ratio, 2, 8);
    if (!(p.cellSize >= 0.01f && p.cellSize <= 100)) p.cellSize = 0.5f;
    p.directions = std::clamp(p.directions, 1, 8);
    p.sunTable = std::clamp(p.sunTable, 32, 4096);
    p.lampTable = std::clamp(p.lampTable, 16, 2048);
    p.soundLevel = std::clamp(p.soundLevel, 0, p.levels - 1);
    p.soundDirections = std::clamp(p.soundDirections, 1, 8);
    built = p;
    levels.clear();
    float h = p.cellSize;
    for (int i = 0; i < p.levels; ++i, h *= float(p.ratio)) {
        auto l = std::make_unique<Level>();
        l->grid.init(p.cells, h);
        l->grid.setClearTable(&clear);
        l->light.init(&l->grid, 1, p.directions);
        l->sky.fineCells = p.cells;
        l->light.record.nc = i > 0 ? p.cells / p.ratio : 0;
        l->sun.init(p.sunTable);
        levels.push_back(std::move(l));
    }
    for (int i = 0; i < p.levels; ++i) {
        Level& l = *levels[size_t(i)];
        l.light.inflow = &l.sky;
        if (i + 1 < p.levels) {
            l.outer.coarse = &levels[size_t(i) + 1]->light; l.outer.fine = &l.light;
            l.outer.sky = &l.sky; l.outer.ratio = p.ratio;
            l.outer.scene = this;
            l.outer.collect = [](const void* d, const DVec3& lo, const DVec3& hi, std::vector<uint32_t>& out) {
                const Data& s = *static_cast<const Data*>(d);
                out.clear();
                s.boxes.visit(lo, hi, [&](size_t k) { if (s.solids[k].alive) out.push_back(uint32_t(k)); });
            };
            l.outer.clear = [](const void* d, const std::vector<uint32_t>& shapes, const DVec3& a, const DVec3& b) {
                const Data& s = *static_cast<const Data*>(d);
                for (const uint32_t k : shapes) if (bits(s.through(s.solids[k], a, between(a, b), false) > zero()) == 0) return false;
                return true;
            };
            l.light.inflow = &l.outer;
        }
    }
    for (Lamp& l : lamps) l.stale = true;
    solids.clear(); seenAt.clear(); seenTurn.clear(); stillFor.clear(); moving.clear(); boxes.reset();
    scan = 0;
    restartSound();
    started = false;
    ++bigChange;
}

void Flux::Data::updateRows() {
    rowsStale = false;
    rows.resize(256 + glows.size());
    std::vector<uint8_t> was;
    was.swap(clear);
    clear.assign(rows.size(), 0);
    const double t0 = double(kelvin(params->ambientTemperature, 293.15f)), base = t0 * t0 * t0 * t0;
    for (size_t i = 0; i < rows.size(); ++i) {
        FluxMaterial m = materials[i < 256 ? i : 0];
        SurfRow& r = rows[i];
        if (i >= 256) {
            const Glow& g = glows[i - 256];
            // the material of the body's first shape
            m = materials[g.material];
            m.emission = m.emission + g.emission;
            if (g.temperature > 0) m.temperature = g.temperature;
        }
        store(r.albedo, clamp(f4(m.albedo), zero(), splat(0.99f)));
        r.clear = m.clear;
        r.ior = clampf(m.ior, 1.0f, 4.0f);
        if (m.clear) {
            const float a = paneReflection(0.6f, r.ior);  // about the mean over all directions
            store(r.albedo, set(a, a, a, a));
        }
        Radiant e = m.emission;
        if (m.temperature > 0) {
            const double t = double(m.temperature);
            e.heat += float(double(1 - r.albedo[3]) * kStefan * (t * t * t * t - base));
        }
        store(r.emit, f4(e));
        store(r.absorb, max(f4(m.absorption), zero()));
        r.gamma = maxf(m.gamma, 0);
        r.refThickness = maxf(m.wallThickness, 1e-3f);
        for (int b = 0; b < kBands; ++b) {
            r.bounce[b] = 1 - clampf(m.soundAbsorption[b], 0.001f, 1);
            r.lossDb[b] = maxf(m.soundLossDb[b], 0);
            r.pass[b] = det::pow(10.0f, -0.1f * r.lossDb[b]);
        }
        clear[i] = m.clear;
    }
    if (was != clear) for (auto& l : levels) { std::fill(l->grid.dirty.begin(), l->grid.dirty.end(), uint8_t(1)); l->grid.anyDirty = true; l->sunPlaced = false; }
    for (Lamp& l : lamps) if (was != clear) l.stale = true;
    ++bigChange; ++bigShape;
}

// ---------------------------------------------------------------- direct light

// Near shapes first: what lies behind them is skipped four cells at a time.
void Flux::Data::inOrder(const Table& t, int32_t slot) {
    const Solid& s = solids[size_t(slot)];
    const Vec3 c = between(t.origin, s.at) + mul(s.R, s.mid);
    order.push_back({s.type == ShapeType::Plane ? 1e30f : dot(c, t.f) - std::fabs(dot(s.R.cx, t.f)) * s.ext.x - std::fabs(dot(s.R.cy, t.f)) * s.ext.y - std::fabs(dot(s.R.cz, t.f)) * s.ext.z, slot});
}

static constexpr int kCellsPerUnit = 400;   // of a shadow table; measured
// One face of a lamp: everything if it is stale, else only what moves.
int Flux::Data::drawFace(Lamp& l, int i) {
    const LampDef& d = l.def;
    Table& t = l.face[i];
    const int size = std::clamp(d.table > 0 ? d.table : built.lampTable, 16, 2048);
    const bool fresh = (l.staleFaces >> i & 1) || t.n != size;
    if (t.n != size) t.init(size);
    t.packed = true;
    if (fresh) {  // the view changes only together with the fixed part
        t.persp = true; t.origin = l.at; t.reach = l.reach;
        if (l.faces == 1) {
            t.f = l.dir;
            basis(t.f, t.r, t.u);
            float s, c;
            det::sincos(minf(d.outerAngle, 0.8f), s, c);
            t.half = s / c * 1.02f;
        } else {
            static const Vec3 F[6] = {{1, 0, 0}, {-1, 0, 0}, {0, 1, 0}, {0, -1, 0}, {0, 0, 1}, {0, 0, -1}}, U[6] = {{0, 1, 0}, {0, 1, 0}, {0, 0, 1}, {0, 0, 1}, {0, 1, 0}, {0, 1, 0}};
            t.f = F[i]; t.u = U[i]; t.r = cross(t.u, t.f);
            t.half = 1;
        }
        t.cell = 2 * t.half / float(t.n);
    }
    const int all[4] = {0, 0, t.n, t.n};
    const auto own = [&](const Solid& s) { return d.body >= 0 && s.body == d.body; };
    // the box around the pyramid of the window
    double lo[3], hi[3];
    const double at0[3] = {t.origin.x, t.origin.y, t.origin.z};
    for (int a = 0; a < 3; ++a) {
        const float c = t.reach * get(t.f, a), e = t.reach * t.half * (std::fabs(get(t.r, a)) + std::fabs(get(t.u, a)));
        lo[a] = at0[a] + double(minf(0, c - e)); hi[a] = at0[a] + double(maxf(0, c + e));
    }
    int64_t area = 0;
    brush.aimAt(t);
    if (fresh) {
        order.clear();
        boxes.visit({lo[0], lo[1], lo[2]}, {hi[0], hi[1], hi[2]}, [&](size_t k) { const Solid& s = solids[k]; if (s.alive && s.fixed && !own(s)) inOrder(t, int32_t(k)); });
        std::sort(order.begin(), order.end());
        for (const auto& o : order) area += 100 + brush.draw(solids[size_t(o.second)], rows, true, all);
        t.take(brush, false);
        area += t.n * t.n / 4;
    }
    for (int32_t m : moving) {
        const Solid& s = solids[size_t(m)];
        if (!s.alive || own(s) || s.lo.x > hi[0] || s.hi.x < lo[0] || s.lo.y > hi[1] || s.hi.y < lo[1] || s.lo.z > hi[2] || s.hi.z < lo[2]) continue;
        area += 100 + brush.draw(s, rows, true, all);
    }
    t.take(brush, true);
    const uint8_t bit = uint8_t(1 << i);
    l.drawn |= bit; l.staleFaces &= uint8_t(~bit); l.movingFaces &= uint8_t(~bit);
    ++stats.tables;
    return int(1 + area / kCellsPerUnit);
}

// Lamps take turns, face by face, so that a step costs no more than params.tableBudget and one face.
void Flux::Data::drawLamps(bool all, int left) {
    int turns = all ? int(lamps.size()) : std::max(1, params->lampsPerUpdate);
    if (lampCursor >= int(lamps.size())) lampCursor = 0;
    for (size_t i = 0; i < lamps.size() && turns > 0; ++i) {
        Lamp& l = lamps[size_t(lampCursor)];
        if (l.alive && l.def.on && l.def.shadows) {
            const int faces = l.def.type == LampType::Spot && l.def.outerAngle <= 0.8f ? 1 : 6;
            if (faces != l.faces) { l.faces = faces; l.drawn = 0; l.next = 0; l.stale = true; }
            const uint8_t every = uint8_t((1 << faces) - 1);
            if (l.stale) { l.staleFaces = every; l.from = l.at; }
            if (l.stale || l.movingStale) l.movingFaces = every;
            l.stale = l.movingStale = false;
            if (l.movingFaces) --turns;
            for (; l.next < faces; ++l.next) {
                if (!(l.movingFaces >> l.next & 1)) continue;
                if (left <= 0 && !all) return;  // goes on here next time
                left -= drawFace(l, l.next);
            }
        }
        l.next = 0;
        if (++lampCursor >= int(lamps.size())) lampCursor = 0;
    }
}

void Flux::Data::drawTables(bool all) {
    if (sunOn) for (int index = 0; index < int(levels.size()); ++index) {
        Level& l = *levels[size_t(index)];
        Table& t = l.sun;
        const float width = float(built.cells) * l.grid.h * 1.2f;
        const DVec3 far = moved(viewer, sunRight * (-0.5f * width) + sunUp * (-0.5f * width));
        if (!l.sunPlaced) {
            t.persp = false; t.reach = 1e9f;
            t.r = sunRight; t.u = sunUp; t.f = sun.direction;
            t.cell = width / float(t.n);
            t.origin = far;
            const int q[4] = {0, 0, t.n, t.n};
            l.sunRects.assign(q, q + 4);
            t.clearMoving();
            l.sunPlaced = true;
            l.sunMovingStale = true;
        } else {
            // the window follows the viewer by whole cells
            const Vec3 off = between(t.origin, far);
            const float x = dot(off, t.r) / t.cell, y = dot(off, t.u) / t.cell, limit = float(t.n) / 16;
            if (std::fabs(x) > limit || std::fabs(y) > limit) {
                if (!(std::fabs(x) < float(t.n) && std::fabs(y) < float(t.n) && std::fabs(dot(off, t.f)) < 4000)) { l.sunPlaced = false; continue; }
                const int dx = int(std::floor(x)), dy = int(std::floor(y));
                t.clearMoving();
                t.scroll(dx, dy);
                for (size_t i = 0; i + 3 < l.sunRects.size(); i += 4) {
                    l.sunRects[i] = std::max(0, l.sunRects[i] - dx); l.sunRects[i + 2] = std::min(t.n, l.sunRects[i + 2] - dx);
                    l.sunRects[i + 1] = std::max(0, l.sunRects[i + 1] - dy); l.sunRects[i + 3] = std::min(t.n, l.sunRects[i + 3] - dy);
                }
                if (dx) { const int q[4] = {dx > 0 ? t.n - dx : 0, 0, dx > 0 ? t.n : -dx, t.n}; l.sunRects.insert(l.sunRects.end(), q, q + 4); }
                if (dy) { const int q[4] = {0, dy > 0 ? t.n - dy : 0, t.n, dy > 0 ? t.n : -dy}; l.sunRects.insert(l.sunRects.end(), q, q + 4); }
                l.sunMovingStale = true;
            }
        }
        const bool drew = !l.sunRects.empty();
        for (size_t i = 0; i + 3 < l.sunRects.size(); i += 4) {
            const int q[4] = {l.sunRects[i], l.sunRects[i + 1], l.sunRects[i + 2], l.sunRects[i + 3]};
            if (q[0] >= q[2] || q[1] >= q[3]) continue;
            t.clearFixed(q);
            order.clear();
            boxes.visitBeam(t.origin, t.r, t.u, float(q[0]) * t.cell, float(q[2]) * t.cell, float(q[1]) * t.cell, float(q[3]) * t.cell, [&](size_t k) { if (solids[k].alive && solids[k].fixed) inOrder(t, int32_t(k)); });
            std::sort(order.begin(), order.end());
            for (const auto& o : order) t.draw(solids[size_t(o.second)], rows, false, q);
        }
        l.sunRects.clear();
        // far levels show moving shapes a little late: every second, every fourth update
        if (l.sunMovingStale && (all || updates % (1 << std::min(index, 3)) == 0)) {
            const int q[4] = {0, 0, t.n, t.n};
            t.clearMoving();
            for (int32_t m : moving) t.draw(solids[size_t(m)], rows, true, q);
            l.sunMovingStale = false;
            stats.tables += 1;
        } else stats.tables += drew;
    }
    drawLamps(all, std::max(1, params->tableBudget));
}

F4 Flux::Data::directAt(const DVec3& p, Vec3 n, float slack) const {
    F4 sum = zero();
    const DVec3 off = moved(p, n * (1e-3f + slack));  // exact lines begin here
    if (sunOn) {
        const float c = -dot(n, sun.direction);
        if (c > 0) {
            F4 v = splat(1.0f);
            bool inside = false;
            float check = 0;
            for (size_t i = 0; i < levels.size() && !inside; ++i) if (levels[i]->sunPlaced) v = levels[i]->sun.look(between(levels[i]->sun.origin, p), n, slack, inside, check);
            if (check == Table::kWholeWay) v = sees(off, -sun.direction, true, -2);
            else if (check > 0 && skinBetween(off, sun.direction * -check, -2, false)) v = zero();
            sum += f4(sun.irradiance) * splat(c) * v;
        }
    }
    for (const Lamp& l : lamps) {
        if (!l.alive || !l.def.on) continue;
        const Vec3 d = between(l.at, p);
        const float r2 = lengthSq(d), range = l.def.range;
        if (!(r2 < range * range)) continue;
        const float r = std::sqrt(r2), c = r > 0 ? -dot(n, d) / r : 1;
        if (c <= 0) continue;
        float k = c / maxf(r2, l.def.radius * l.def.radius);
        const float edge = (range - r) / (0.2f * range);  // the last fifth fades out
        if (edge < 1) k *= edge * edge * (3 - 2 * edge);
        if (l.def.type == LampType::Spot) {
            const float a = r > 0 ? dot(d, l.dir) / r : 1;
            const float q = clampf((a - l.cosOuter) / maxf(l.cosInner - l.cosOuter, 1e-5f), 0, 1);
            if (q <= 0) continue;
            k *= q * q * (3 - 2 * q);
        }
        F4 v = splat(1.0f);
        if (l.def.shadows) {
            int f = 0;
            if (l.faces == 6) {
                const Vec3 a = vabs(d);
                f = a.x >= a.y && a.x >= a.z ? (d.x > 0 ? 0 : 1) : (a.y >= a.z ? (d.y > 0 ? 2 : 3) : (d.z > 0 ? 4 : 5));
            }
            // Not drawn yet, or beside the view of a lamp that has moved since: by the true shapes.
            bool inside = false;
            float check = 0;
            const Vec3 from = between(l.face[f].origin, p);
            if (l.drawn >> f & 1) v = l.face[f].look(from, n, slack, inside, check);
            if (check == Table::kWholeWay || !inside) v = sees(off, between(off, l.at), false, l.def.body);
            else if (check > 0 && skinBetween(off, from * -minf(check / length(from), 1), l.def.body, false)) v = zero();
        }
        sum += f4(l.def.intensity) * splat(k) * v;
    }
    return sum;
}

bool Flux::Data::indirectAt(const DVec3& p, F4 six[6], int from) const {
    for (size_t i = size_t(from); i < levels.size(); ++i) {
        const Field& f = levels[i]->light.field;
        if (!f.valid) continue;
        // the field may lag behind its grid: use its own corner
        const double inv = 1.0 / double(f.h);
        const DVec3 c = fieldCorner(f);
        const double x = (p.x - c.x) * inv, y = (p.y - c.y) * inv, z = (p.z - c.z) * inv, N = double(f.n);
        if (!(x >= 0 && y >= 0 && z >= 0 && x < N && y < N && z < N)) continue;
        const int32_t home = homeCell(f, p);
        if (home >= 0 && gather(f, {float(x), float(y), float(z)}, home, 0, six)) return true;
    }
    return false;
}

float Flux::Data::freeUntil(const DVec3& a, Vec3 d) const {
    const float len = length(d);
    float first = 1;
    if (!(len > 1e-6f)) return first;
    const DVec3 b = moved(a, d);
    const DVec3 low{std::fmin(a.x, b.x), std::fmin(a.y, b.y), std::fmin(a.z, b.z)}, high{std::fmax(a.x, b.x), std::fmax(a.y, b.y), std::fmax(a.z, b.z)};
    boxes.visit(low, high, [&](size_t k) {
        if (solids[k].alive) alongSolid(solids[k], a, d, len, [&](uint16_t, float, float, float t0, float) { if (t0 * len > 1e-4f) first = minf(first, t0); });
    });
    return first;
}
int32_t Flux::Data::homeCell(const Field& f, const DVec3& p) const {
    const DVec3 o = fieldCorner(f);
    const double inv = 1 / double(f.h), x[3] = {(p.x - o.x) * inv, (p.y - o.y) * inv, (p.z - o.z) * inv};
    int c[3];
    for (int a = 0; a < 3; ++a) { if (!(x[a] >= 0 && x[a] < double(f.n))) return -1; c[a] = int(x[a]); }
    const Vec3 at{float(x[0]), float(x[1]), float(x[2])};
    const auto usable = [&](int i, int j, int k) {
        if (i < 0 || j < 0 || k < 0 || i >= f.n || j >= f.n || k >= f.n || (f.open[size_t(f.cellOf(i, j, k))] & 8)) return false;
        return freeUntil(p, (Vec3{float(i) + 0.5f, float(j) + 0.5f, float(k) + 0.5f} - at) * f.h) >= 1;
    };
    if (usable(c[0], c[1], c[2])) return f.cellOf(c[0], c[1], c[2]);
    // the 26 around, nearest first
    float far[27];
    for (int m = 0; m < 27; ++m) far[m] = m == 13 ? 1e9f : lengthSq(Vec3{float(c[0] + m % 3) - 0.5f, float(c[1] + (m / 3) % 3) - 0.5f, float(c[2] + m / 9) - 0.5f} - at);
    for (int tries = 0; tries < 26; ++tries) {
        int m = 0;
        for (int i = 1; i < 27; ++i) if (far[i] < far[m]) m = i;
        far[m] = 1e9f;
        const int i = c[0] + m % 3 - 1, j = c[1] + (m / 3) % 3 - 1, k = c[2] + m / 9 - 1;
        if (usable(i, j, k)) return f.cellOf(i, j, k);
    }
    return -1;
}
bool Flux::Data::skinBetween(const DVec3& p, Vec3 d, int ignoreBody, bool clearToo) const {
    const DVec3 b = moved(p, d);
    bool found = false;
    boxes.visit({std::fmin(p.x, b.x), std::fmin(p.y, b.y), std::fmin(p.z, b.z)}, {std::fmax(p.x, b.x), std::fmax(p.y, b.y), std::fmax(p.z, b.z)}, [&](size_t k) {
        const Solid& s = solids[k];
        if (found || !s.alive || !s.sheet() || (s.body >= 0 && s.body == ignoreBody)) return;
        alongSolid(s, p, d, length(d), [&](uint16_t surf, float, float, float, float) { found = found || clearToo || !rows[surf].clear; });
    });
    return found;
}
F4 Flux::Data::sees(const DVec3& p, Vec3 d, bool toSun, int ignoreBody) const {
    F4 t = splat(1.0f);
    bool dark = false;
    const auto one = [&](size_t k) {
        const Solid& s = solids[k];
        if (dark || !s.alive || (s.body >= 0 && s.body == ignoreBody)) return;
        t *= through(s, p, d, !toSun);
        dark = bits(t > zero()) == 0;
    };
    if (toSun) {
        d = d * (8 * float(built.cells) * levels.back()->grid.h);
        boxes.visitBeam(p, sunRight, sunUp, 0, 0, 0, 0, one);
    } else {
        const DVec3 b = moved(p, d);
        boxes.visit({std::fmin(p.x, b.x), std::fmin(p.y, b.y), std::fmin(p.z, b.z)}, {std::fmax(p.x, b.x), std::fmax(p.y, b.y), std::fmax(p.z, b.z)}, one);
    }
    return dark ? zero() : t;
}

// ---------------------------------------------------------------- one level at work

void Flux::Data::startCycle(Level& l, int index) {
    l.startedAt = updates;
    Grid& g = l.grid;
    // ---- where the level stands
    const float ahead = clampf(params->lead, 0, 4) * float(std::min(l.lasted, 240));
    Vec3 lead = speed * ahead;
    const float most = 0.3f * float(g.n) * g.h, len = length(lead);
    if (len > most) lead = lead * (most / len);
    const DVec3 want = moved(viewer, lead);
    int64_t c[3];
    const double w[3] = {want.x, want.y, want.z};
    for (int a = 0; a < 3; ++a) {
        const double x = w[a] / double(g.h) - 0.5 * double(g.n), off = x - double(g.corner[a]);
        c[a] = g.placed && std::fabs(off) <= 6 ? g.corner[a] : int64_t(std::floor(x / 8 + 0.5)) * 8;
    }
    const bool jumped = !g.placed || std::abs(c[0] - g.corner[0]) >= g.n / 2 || std::abs(c[1] - g.corner[1]) >= g.n / 2 || std::abs(c[2] - g.corner[2]) >= g.n / 2;
    const bool stepped = !g.placed || c[0] != g.corner[0] || c[1] != g.corner[1] || c[2] != g.corner[2];
    g.moveTo(c);
    // ---- how much of the old light to keep
    if (l.seenBig != bigChange || jumped) l.age = 0;
    else if (l.seenSmall != smallChange || stepped) l.age = std::min(l.age, kQuick + std::max(0, params->movingAverage - 1));
    l.seenBig = bigChange; l.seenSmall = smallChange;
    l.sky.sky = sky;
    (void)index;
}

void Flux::Data::shade(Level& l, int index, int b, int e) {
    Transport& t = l.light;
    const Field& now = t.next;
    const Field& old = t.field;
    const DVec3 corner = l.grid.cornerPoint();
    const int n = now.n;
    int shift[3] = {0, 0, 0};
    bool near = old.valid;
    for (int a = 0; a < 3; ++a) {
        const int64_t s = now.corner[a] - old.corner[a];
        near = near && std::abs(s) < n;
        shift[a] = int(std::clamp<int64_t>(s, -n, n));
    }
    const F4 invPi = splat(1 / kPiF);
    for (int i = b; i < e; ++i) {
        const Surfel& s = t.surfels[size_t(i)];
        const int x = s.cell % n, y = (s.cell / n) % n, z = s.cell / (n * n);
        const Vec3 normal = unpackNormal(s.normal);
        Vec3 at{(float(x) + 0.5f) * now.h, (float(y) + 0.5f) * now.h, (float(z) + 0.5f) * now.h};
        at += axisVec(s.axis, (s.side ? -1.0f : 1.0f) * float(s.t) * (1.0f / 255.0f) * now.h);
        // Off a wall that passes the middle of the cell by a hair: the tables cannot tell its two sides apart there. Along the
        // surface, and not if that leads through something: the near wall may be this very surface, slanted.
        const uint8_t* cut = &now.cut[size_t(now.probe[size_t(s.cell)]) * 6];
        for (int a = 0; a < 3; ++a) if (a != s.axis && std::min(cut[2 * a], cut[2 * a + 1]) < kAside && std::max(cut[2 * a], cut[2 * a + 1]) > 2 * kAside) {
            Vec3 aside = axisVec(a, (cut[2 * a] < cut[2 * a + 1] ? -1.0f : 1.0f) * float(kAside) * (1.0f / 255.0f) * now.h);
            aside = aside - normal * dot(aside, normal);
            const DVec3 from = moved(corner, at + normal * (1e-3f + now.h * (1.0f / 510)));
            if (bits(transmit(from, moved(from, aside), -2) > zero())) at += aside;
        }
        const F4 direct = directAt(moved(corner, at), normal, now.h * (1.0f / 510));  // the way is kept in 255 steps
        F4 six[6];
        bool known = false;
        if (near) {
            const int ox = x + shift[0], oy = y + shift[1], oz = z + shift[2];
            if (ox >= 0 && oy >= 0 && oz >= 0 && ox < n && oy < n && oz < n) {
                const int32_t p = old.probe[size_t(old.cellOf(ox, oy, oz))];
                if (p >= 0) { for (int k = 0; k < 6; ++k) six[k] = old.e[size_t(p) * 6 + size_t(k)]; known = true; }
            }
        }
        if (!known) known = indirectAt(moved(corner, {(float(x) + 0.5f) * now.h, (float(y) + 0.5f) * now.h, (float(z) + 0.5f) * now.h}), six, index);
        const F4 indirect = known ? evaluate(six, normal) : zero();
        const SurfRow& r = rows[s.surf];
        l.landed[size_t(i)] = direct;
        t.gloom[size_t(i)] = indirect * invPi;
        t.shine[size_t(i)] = (load(r.emit) + load(r.albedo) * (direct + indirect)) * invPi;
    }
}

// In three parts: 0 sums, 1 books and balance, 2 mixing and publishing.
void Flux::Data::finishCycle(Level& l, int part) {
    Transport& t = l.light;
    if (part == 0) { t.finishSums(); return; }
    Field& now = t.next;
    const Field& old = t.field;
    // ---- books: what the surfaces of the level sent out and took in, W
    if (part == 1) {
        const float area = now.h * now.h;
        F4 emitted = zero(), absorbed = zero();
        for (size_t i = 0; i < t.surfels.size(); ++i) {
            const Surfel& s = t.surfels[i];
            const SurfRow& r = rows[s.surf];
            const Vec3 normal = unpackNormal(s.normal);
            const F4 share = splat(surfelShare(normal)), in = l.landed[i] + evaluate(&t.sum[size_t(now.probe[size_t(s.cell)]) * 6], normal);
            emitted += (load(r.emit) + l.landed[i]) * share;
            absorbed += (splat(1.0f) - load(r.albedo)) * in * share;
        }
        l.books.emitted = radiant(emitted * splat(area));
        l.books.absorbed = radiant(absorbed * splat(area));
        l.books.escaped = radiant((t.escaped[0] - t.entered[0]) * splat(area));
    }
    // ---- After a big change the light that goes round many times would take many cycles to build up. Its
    // level is set at once so that sources and losses match (coarse-mesh rebalance with a single cell).
    if (part == 1 && l.age < kQuick - 1) {
        F4 born = zero(), lost = zero();
        const F4 a = splat(now.h * now.h);
        for (size_t i = 0; i < t.surfels.size(); ++i) {
            const Surfel& s = t.surfels[i];
            const SurfRow& r = rows[s.surf];
            const Vec3 normal = unpackNormal(s.normal);
            const F4 share = splat(surfelShare(normal));
            born += (load(r.emit) + load(r.albedo) * l.landed[i]) * share;
            lost += (splat(1.0f) - load(r.albedo)) * evaluate(&t.sum[size_t(now.probe[size_t(s.cell)]) * 6], normal) * share;
        }
        alignas(16) float q[4], x[4], k[4];
        store(q, (born + t.entered[0]) * a); store(x, (lost + t.escaped[0]) * a);
        for (int i = 0; i < 4; ++i) k[i] = i < 3 && q[i] > 0 && x[i] > 0 ? clampf(q[i] / x[i], 0, 20) : 1;  // heat may be negative and hardly bounces
        const F4 level = load(k);
        for (F4& v : t.sum) v *= level;
    }
    if (part == 1) return;
    // ---- mix with what was known
    const int c = l.age - kQuick;
    // Twice the weight of a plain mean: costs 15 % more noise, but what is wrong with light that has been
    // reflected many times fades with 1 / n^(2 - 2 albedo) instead of 1 / n^(1 - albedo).
    const float alpha = c < 0 ? 1.0f : 2.0f / float(c + 3);
    const int n = now.n;
    int shift[3] = {0, 0, 0};
    bool near = old.valid && alpha < 1;
    for (int a = 0; a < 3; ++a) {
        const int64_t s = now.corner[a] - old.corner[a];
        near = near && std::abs(s) < n;
        shift[a] = int(std::clamp<int64_t>(s, -n, n));
    }
    if (near) {  // in place: the sums become the new field
        const F4 k = splat(alpha);
        for (size_t p = 0; p < now.cells.size(); ++p) {
            const int32_t cell = now.cells[p];
            const int x = cell % n + shift[0], y = (cell / n) % n + shift[1], z = cell / (n * n) + shift[2];
            const int32_t q = x >= 0 && y >= 0 && z >= 0 && x < n && y < n && z < n ? old.probe[size_t(old.cellOf(x, y, z))] : -1;
            if (q < 0) continue;
            F4* s = &t.sum[p * 6];
            const F4* w = &old.e[size_t(q) * 6];
            for (int i = 0; i < 6; ++i) s[i] = w[i] + (s[i] - w[i]) * k;
        }
    }
    now.valid = true;
    std::swap(t.sum, now.e);
    std::swap(t.field, t.next);
    std::swap(t.sum, t.next.e);
    if (t.record.nc > 0) t.record.valid = true;
    ++t.cycle;
    ++l.age;
    ++l.version;
    ++cycles;
    l.lasted = std::max(1, updates - l.startedAt + 1);
}

// Costs are counts turned into microseconds of a 2 GHz core by measurement.
int64_t Flux::Data::work(int index, int64_t budget) {
    Level& l = *levels[size_t(index)];
    Transport& t = l.light;
    int64_t used = 0;
    while (used < budget) {
        switch (l.stage) {
        case Stage::Start: {
            const bool changed = l.seenBig != bigChange || l.seenSmall != smallChange;
            const bool coarserBusy = index + 1 < int(levels.size()) && !levels[size_t(index) + 1]->asleep;
            const DVec3 c = l.grid.cornerPoint();
            const double half = 0.5 * double(l.grid.n) * double(l.grid.h);
            const double off = std::fmax(std::fabs(viewer.x - c.x - half), std::fmax(std::fabs(viewer.y - c.y - half), std::fabs(viewer.z - c.z - half)));
            if (!changed && !coarserBusy && !l.grid.anyDirty && l.light.field.valid && l.age >= kQuick + std::max(1, params->settleCycles) && off <= 6 * double(l.grid.h)) { l.asleep = true; return used; }
            l.asleep = false;
            startCycle(l, index);
            l.stage = Stage::Refresh; l.cursor = 0;
            used += 2;
            break;
        }
        case Stage::Refresh:
            if (l.cursor < l.grid.bn) { used += 1 + l.grid.refresh(solids, boxes, l.cursor++) * 2; break; }
            l.stage = Stage::Lists; l.cursor = 0;
            break;
        case Stage::Lists:
            if (l.cursor == 0) {
                l.grid.beginMoving();
                for (int32_t m : moving) l.grid.stampMoving(solids[size_t(m)]);
                t.beginLists(false);
                used += int64_t(moving.size()) / 4;
            }
            if (l.cursor < l.grid.bn) {
                const size_t before = t.walls.size();
                t.listPlane(rows, l.cursor++);
                used += 2 + int64_t(l.grid.n) * l.grid.n / 200 + int64_t(t.walls.size() - before) / 16;
                break;
            }
            t.endLists();
            makeRoom(l.landed, t.surfels.size()); l.landed.resize(t.surfels.size());
            used += int64_t(l.grid.n) * l.grid.n * l.grid.n / 800 + int64_t(t.walls.size()) / 40;
            l.stage = Stage::Shade; l.cursor = 0;
            break;
        case Stage::Shade: {
            const int total = int(t.surfels.size()), chunk = 512;
            int lit = 1;
            for (const Lamp& a : lamps) lit += a.alive && a.def.on;
            const int64_t each = 40 + 15 * lit;  // ns
            const int most = int(std::min<int64_t>(total, std::max<int64_t>(1, (budget - used) * 1000 / (each * chunk)) * chunk));
            const int b = l.cursor, e = std::min(total, b + most);
            if (e > b) {
                auto part = [&](int, int from, int to, int) { shade(l, index, b + from, b + to); };
                if (jobs && jobs->threads() > 1) jobs->chunks(e - b, chunk, part); else part(0, 0, e - b, 0);
            }
            used += 1 + int64_t(e - b) * each / 1000;
            l.cursor = e;
            if (e < total) break;
            if (index > 0) {  // the finer level will ask for the light that comes in here
                const Grid& f = levels[size_t(index) - 1]->grid;
                for (int a = 0; a < 3; ++a) t.record.corner[a] = f.corner[a] >= 0 ? f.corner[a] / built.ratio : -((-f.corner[a]) / built.ratio);
            }
            l.stage = Stage::Sweep; l.cursor = 0;
            break;
        }
        case Stage::Sweep: {
            if (l.cursor < 2) {  // an axis begins
                if (l.cursor == 0) t.beginSweeps(); else { ++t.axis; t.beginAxis(); }
                l.cursor = 2;
                used += int64_t(t.walls.size()) / 20 + int64_t(t.next.cells.size()) / 50;
                break;
            }
            const int64_t perLayer = std::max<int64_t>(1, t.axisCost() / t.n);  // ns
            const int layers = int(std::clamp<int64_t>((budget - used) * 1000 / perLayer, 1, t.n));
            const int from = t.layer;
            const bool more = t.advance(layers, jobs);
            used += 1 + perLayer * (t.layer - from) / 1000;
            if (more) break;
            if (t.round == 0) { t.round = 1; t.beginRound(); break; }
            t.endAxis();
            used += int64_t(t.next.cells.size()) / 40;
            l.cursor = t.axis < 2 ? 1 : 0;
            if (t.axis == 2) l.stage = Stage::Finish;
            break;
        }
        case Stage::Finish:
            used += 1 + (l.cursor == 1 ? int64_t(t.surfels.size()) / 30 : int64_t(t.sum.size()) / 300);
            finishCycle(l, l.cursor);
            if (++l.cursor < 3) break;
            l.stage = Stage::Start; l.cursor = 0;
            return used;
        }
    }
    return used;
}

// ---------------------------------------------------------------- the public class

Flux::Flux() : d_(new Data) { d_->params = &params; }
Flux::~Flux() = default;
void Flux::setJobs(Jobs* jobs) { d_->jobs = jobs; }

void Flux::setMaterial(uint8_t index, const FluxMaterial& m) {
    FluxMaterial& o = d_->materials[index];
    o = m;
    o.albedo = clean(o.albedo); o.emission = clean(o.emission); o.absorption = clean(o.absorption);
    o.temperature = kelvin(o.temperature, 0); o.gamma = finiteOr(o.gamma, 0); o.ior = finiteOr(o.ior, 1.5f); o.wallThickness = finiteOr(o.wallThickness, 0.1f);
    for (int b = 0; b < kBands; ++b) { o.soundAbsorption[b] = finiteOr(o.soundAbsorption[b], 0.05f); o.soundLossDb[b] = finiteOr(o.soundLossDb[b], 20); }
    d_->rowsStale = true;
}
const FluxMaterial& Flux::material(uint8_t index) const { return d_->materials[index]; }

void Flux::setBodyGlow(int body, Radiant emission, float temperatureK) {
    if (body < 0) return;
    emission = clean(emission);
    temperatureK = kelvin(temperatureK, 0);
    for (Glow& g : d_->glows) if (g.body == body) {
        g.emission = emission; g.temperature = temperatureK;
        d_->rowsStale = true;
        return;
    }
    Glow n;
    n.body = body; n.emission = emission; n.temperature = temperatureK;
    d_->rowsStale = true;
    for (Glow& g : d_->glows) if (g.body < 0) { g = n; return; }
    if (d_->glows.size() >= 60000) return;
    d_->glows.push_back(n);
    d_->rowsStale = true;
}

void Flux::setSun(const FluxSun& s) {
    Data& d = *d_;
    FluxSun n = s;
    n.irradiance = clean(n.irradiance);
    n.direction = finite(n.direction) ? normalize(n.direction) : Vec3{};
    const bool on = lengthSq(n.direction) > 0.5f && (n.irradiance.r != 0 || n.irradiance.g != 0 || n.irradiance.b != 0 || n.irradiance.heat != 0);
    const float turn = d.sunOn && on ? dot(n.direction, d.sun.direction) : -1;
    if (turn < 0.9999999f && on) {
        basis(n.direction, d.sunRight, d.sunUp);
        for (auto& l : d.levels) l->sunPlaced = false;
    } else if (on) n.direction = d.sun.direction;
    if (on != d.sunOn || turn < 0.9995f) ++d.bigChange;
    else if (turn < 0.9999999f || std::memcmp(&n.irradiance, &d.sun.irradiance, sizeof(Radiant)) != 0) ++d.smallChange;
    d.sun = n; d.sunOn = on;
    if (!on) for (auto& l : d.levels) { l->sun.init(l->sun.n); l->sunPlaced = false; }  // night needs no tables
}
void Flux::setSky(const FluxSky& s) {
    FluxSky n{clean(s.zenith), clean(s.horizon), clean(s.ground)};
    if (std::memcmp(&n, &d_->sky, sizeof n) == 0) return;
    d_->sky = n;
    ++d_->smallChange;
}

static bool usable(const LampDef& d) {
    return finite(d.position) && finite(d.direction) && std::isfinite(d.innerAngle) && std::isfinite(d.outerAngle) && std::isfinite(d.radius) && std::isfinite(d.range) && d.range > 0;
}
static bool place(Lamp& l, const DVec3& at, Vec3 dir) {  // did it move?
    const bool turned = l.dir.x != dir.x || l.dir.y != dir.y || l.dir.z != dir.z, went = l.at.x != at.x || l.at.y != at.y || l.at.z != at.z;
    l.at = at; l.dir = dir;
    if ((turned && l.def.type == LampType::Spot) || (went && !(lengthSq(between(l.from, at)) <= l.def.drift * l.def.drift))) { l.stale = true; l.from = at; }
    return turned || went;
}
static void setDef(Lamp& l, const LampDef& def) {
    LampDef d = def;
    d.intensity = clean(d.intensity);
    d.direction = normalize(d.direction);
    if (lengthSq(d.direction) < 0.5f) d.direction = {0, -1, 0};
    d.outerAngle = clampf(d.outerAngle, 0.01f, 3.1f); d.innerAngle = clampf(d.innerAngle, 0, d.outerAngle);
    d.radius = maxf(d.radius, 1e-3f);
    d.drift = maxf(finiteOr(d.drift, 0), 0);
    if (!(d.range <= l.reach) || d.range < 0.3f * l.reach) { l.reach = maxf(d.range * (d.drift > 0 ? 1.25f : 1.0f), 0.1f); l.stale = true; }  // flickers: some room
    if (d.type != l.def.type || d.outerAngle != l.def.outerAngle || d.table != l.def.table || d.body != l.def.body || !l.def.on || !l.def.shadows) l.stale = true;
    float s;
    det::sincos(d.outerAngle, s, l.cosOuter); det::sincos(d.innerAngle, s, l.cosInner);
    l.def = d;
    if (d.body < 0) place(l, d.position, d.direction);
}
static constexpr int kLampSlot = 0xFFFF;
int Flux::addLamp(const LampDef& def) {
    if (!usable(def)) return -1;
    size_t i = 0;
    while (i < d_->lamps.size() && d_->lamps[i].alive) ++i;
    if (i > size_t(kLampSlot)) return -1;
    if (i == d_->lamps.size()) d_->lamps.emplace_back();
    Lamp& l = d_->lamps[i];
    const uint32_t gen = l.gen;
    l = Lamp{};
    l.gen = gen; l.alive = true;
    setDef(l, def);
    l.stale = true;
    ++d_->bigChange;
    return int(((gen & 0x7FFFu) << 16) | uint32_t(i));
}
bool Flux::lampAlive(int lamp) const {
    if (lamp < 0) return false;
    const size_t i = size_t(lamp & kLampSlot);
    return i < d_->lamps.size() && d_->lamps[i].alive && (d_->lamps[i].gen & 0x7FFFu) == uint32_t(lamp >> 16);
}
void Flux::setLamp(int lamp, const LampDef& def) {
    if (!lampAlive(lamp) || !usable(def)) return;
    Lamp& l = d_->lamps[size_t(lamp & kLampSlot)];
    if (l.def.on != def.on) ++d_->bigChange; else ++d_->smallChange;
    setDef(l, def);
}
void Flux::removeLamp(int lamp) {
    if (!lampAlive(lamp)) return;
    Lamp& l = d_->lamps[size_t(lamp & kLampSlot)];
    const uint32_t gen = l.gen + 1;
    l = Lamp{};
    l.gen = gen;
    ++d_->bigChange;
}
int Flux::addGammaSource(const GammaSource& s) {
    if (!finite(s.position) || !std::isfinite(s.doseRate)) return -1;
    size_t i = 0;
    while (i < d_->gammas.size() && d_->gammaAlive[i]) ++i;
    if (i == d_->gammas.size()) { d_->gammas.emplace_back(); d_->gammaAlive.push_back(0); }
    d_->gammas[i] = s; d_->gammaAlive[i] = 1;
    return int(i);
}
void Flux::removeGammaSource(int id) { if (id >= 0 && size_t(id) < d_->gammas.size()) d_->gammaAlive[size_t(id)] = 0; }

static bool rebuilt(const FluxParams& a, const FluxParams& b) {
    return a.cells != b.cells || a.levels != b.levels || a.ratio != b.ratio || a.cellSize != b.cellSize || a.directions != b.directions || a.sunTable != b.sunTable || a.lampTable != b.lampTable || a.soundLevel != b.soundLevel || a.soundDirections != b.soundDirections;
}

static void carryLamps(Flux::Data& d, const World& w) {
    for (Lamp& l : d.lamps) {
        if (!l.alive || l.def.body < 0) continue;
        if (!w.alive(l.def.body)) { l.alive = false; ++l.gen; ++d.bigChange; continue; }
        const Quat q = w.rotation(l.def.body);
        const DVec3 at = moved(w.worldPosition(l.def.body), rotate(q, toVec3(l.def.position)));
        if (place(l, at, normalize(rotate(q, l.def.direction)))) ++d.smallChange;
    }
}

// The material of a glowing body: that of its first shape.
static void nameGlows(Flux::Data& d, const World& w) {
    for (Glow& g : d.glows) {
        const uint8_t was = g.material;
        if (!w.alive(g.body)) { g.body = -1; continue; }  // the place is free again
        const World::Data& wd = w.data();
        const int32_t s = wd.bodies[size_t(slotOf(g.body))].shape;
        if (s >= 0) g.material = wd.shapes[size_t(s)].material;
        if (g.material != was) d.rowsStale = true;
    }
}

void Flux::update(const World& w, const DVec3& viewer) {
    Data& d = *d_;
    const auto t0 = Clock::now();
    if (!finite(viewer)) return;
    if (d.levels.empty() || rebuilt(params, d.built)) d.build();
    const bool first = !d.started;
    d.stats.tables = 0;
    d.lastViewer = first ? viewer : d.viewer;
    d.viewer = viewer;
    const Vec3 step = between(d.lastViewer, viewer);
    d.speed = first || length(step) > 5 ? Vec3{} : d.speed + (step - d.speed) * 0.1f;
    nameGlows(d, w);
    if (d.rowsStale) d.updateRows();
    d.sync(w, first);
    carryLamps(d, w);
    d.drawTables(first);
    d.started = true;
    const auto t1 = Clock::now();

    // ---- sweeps: the nearer the level, the larger its share
    int64_t left = std::clamp(params.budget, 1, 1000000), used = 0;
    int shares = 0;
    const int count = int(d.levels.size());
    for (int i = 0; i < count; ++i) if (!d.levels[size_t(i)]->asleep || d.levels[size_t(i)]->seenBig != d.bigChange || d.levels[size_t(i)]->seenSmall != d.smallChange) shares += std::max(1, 4 >> i);
    d.stats.sleeping = 0;
    if (shares > 0) for (int i = count - 1; i >= 0; --i) {
        const int64_t part = std::max<int64_t>(1, left * std::max(1, 4 >> i) / shares);
        // debts are paid back later, so that a long stage does not break the budget on average
        Level& l = *d.levels[size_t(i)];
        l.credit = std::min(l.credit + part, 2 * part);
        if (l.credit > 0) { const int64_t did = d.work(i, l.credit); l.credit -= did; used += did; }
    } else for (int i = 0; i < count; ++i) d.work(i, 1);  // asleep: only look whether the viewer left
    for (const auto& l : d.levels) d.stats.sleeping += l->asleep;
    d.stats.work = int(used);
    const auto t2 = Clock::now();
    if (d.sound.on) {
        SoundState& s = d.sound;
        d.speedOfSound = 331.3f * std::sqrt(maxf(0.1f, 1 + temperatureC / 273.15f));
        const int64_t part = std::clamp(params.soundBudget, 1, 1000000);
        s.credit = std::min(s.credit + part, 2 * part);
        if (s.credit > 0) { const int64_t did = d.soundWork(s.credit); s.credit -= did; d.stats.work += int(did); }
    }
    ++d.updates;
    d.stats.cycles = d.cycles;
    d.stats.surfels = d.stats.probes = 0;
    for (const auto& l : d.levels) { d.stats.surfels += int(l->light.surfels.size()); d.stats.probes += int(l->light.field.cells.size()); }
    d.stats.msTables = std::chrono::duration<float, std::milli>(t1 - t0).count();
    d.stats.msSweeps = std::chrono::duration<float, std::milli>(t2 - t1).count();
    d.stats.msSound = ms(t2);
    d.stats.msTotal = ms(t0);
}

void Flux::settle(const World& w, const DVec3& viewer, int count) {
    Data& d = *d_;
    if (!finite(viewer)) return;
    const int budget = params.budget, sound = params.soundBudget;
    params.budget = params.soundBudget = 1;
    update(w, viewer);
    params.budget = budget; params.soundBudget = sound;
    d.sync(w, true);
    d.drawTables(true);
    for (int c = 0; c < std::clamp(count, 1, 1000); ++c) {
        for (int i = int(d.levels.size()) - 1; i >= 0; --i) {
            const int before = d.cycles;
            while (d.cycles == before) { d.work(i, 1000000000); if (d.levels[size_t(i)]->asleep) break; }
            d.levels[size_t(i)]->credit = 0;
        }
        if (d.sound.on) { d.soundWork(1000000000); d.sound.credit = 0; }
    }
}

// ---------------------------------------------------------------- questions

Radiant Flux::direct(const DVec3& p, Vec3 n) const {
    if (!finite(p) || !finite(n)) return {};
    return radiant(d_->directAt(p, normalize(n)));
}
Radiant Flux::indirect(const DVec3& p, Vec3 n) const {
    if (!finite(p) || !finite(n) || d_->levels.empty()) return {};
    n = normalize(n);
    // half a cell off the surface: right in the plane of the cell centres in front of it
    F4 six[6];
    for (size_t i = 0; i < d_->levels.size(); ++i) {
        const Vec3 off = n * (0.5f * d_->levels[i]->grid.h);
        const float room = d_->freeUntil(p, off);  // not through the wall opposite
        const DVec3 q = moved(p, off * (room < 1 ? 0.5f * room : 1.0f));
        if (levelAt(p) > int(i)) continue;
        if (d_->indirectAt(q, six, int(i))) {
            alignas(16) float e[4];
            store(e, evaluate(six, n));
            return {maxf(e[0], 0), maxf(e[1], 0), maxf(e[2], 0), e[3]};
        }
    }
    return {};
}
Radiant Flux::irradiance(const DVec3& p, Vec3 n) const { return direct(p, n) + indirect(p, n); }

Radiant Flux::around(const DVec3& p) const {
    static const Vec3 kSides[6] = {{1, 0, 0}, {-1, 0, 0}, {0, 1, 0}, {0, -1, 0}, {0, 0, 1}, {0, 0, -1}};
    if (!finite(p)) return {};
    Radiant sum;
    F4 six[6];
    const bool known = d_->indirectAt(p, six);
    for (int s = 0; s < 6; ++s) sum = sum + radiant(d_->directAt(p, kSides[s])) + (known ? radiant(six[s]) : Radiant{});
    return sum * (1.0f / 6.0f);
}
float Flux::brightness(const DVec3& p) const {
    static const Vec3 kSides[6] = {{1, 0, 0}, {-1, 0, 0}, {0, 1, 0}, {0, -1, 0}, {0, 0, 1}, {0, 0, -1}};
    if (!finite(p)) return 0;
    float best = 0;
    F4 six[6];
    const bool known = d_->indirectAt(p, six);
    for (int s = 0; s < 6; ++s) best = maxf(best, lux(radiant(d_->directAt(p, kSides[s])) + (known ? radiant(six[s]) : Radiant{})));
    return best;
}
float Flux::plantLight(const DVec3& p) const {
    // photons of 610, 550 and 465 nm: 1 W is wavelength / 0.1196 micromol per second (nm -> um)
    const Radiant e = irradiance(p, {0, 1, 0});
    return e.r * 5.10f + e.g * 4.60f + e.b * 3.89f;
}
float Flux::heating(const DVec3& p, Vec3 n, uint8_t material, float t) const {
    const FluxMaterial& m = d_->materials[material];
    const Radiant e = irradiance(p, n);
    const double t0 = double(kelvin(params.ambientTemperature, 293.15f)), T = double(kelvin(t, 0));
    const float own = float(kStefan * (T * T * T * T - t0 * t0 * t0 * t0));
    return (1 - m.albedo.r) * e.r + (1 - m.albedo.g) * e.g + (1 - m.albedo.b) * e.b + (1 - m.albedo.heat) * (e.heat - own);
}
float Flux::bodyHeating(const World& w, int body, float t) const {
    if (!w.alive(body)) return 0;
    const World::Data& wd = w.data();
    float sum = 0;
    for (int s : w.shapes(body)) {
        const Shape& sh = wd.shapes[size_t(slotOf(s))];
        if (sh.c.type > ShapeType::Hull) continue;
        const Quat q = w.rotation(body) * sh.userRotation;
        const DVec3 at = moved(w.worldPosition(body), rotate(w.rotation(body), sh.userPosition));
        if (sh.c.type == ShapeType::Sphere || sh.c.type == ShapeType::Capsule) {
            // 14 directions: faces and corners of a cube, weighted to integrate exactly up to 5th order
            const float r = sh.c.radius, h = sh.c.type == ShapeType::Capsule ? sh.c.half.y : 0, area = 4 * kPiF * r * r + 4 * kPiF * r * h;
            float mean = 0;
            for (int i = 0; i < 14; ++i) {
                Vec3 d = i < 6 ? axisVec(i / 2, i & 1 ? -1.0f : 1.0f) : Vec3{i & 1 ? 0.57735027f : -0.57735027f, i & 2 ? 0.57735027f : -0.57735027f, i < 10 ? -0.57735027f : 0.57735027f};
                const Vec3 p{d.x * r, d.y * r + (d.y > 0.1f ? h : (d.y < -0.1f ? -h : 0)), d.z * r};
                mean += heating(moved(at, rotate(q, p)), rotate(q, d), sh.material, t) * (i < 6 ? 1.0f / 15 : 3.0f / 40);
            }
            sum += mean * area;
            continue;
        }
        Vec3 half = sh.c.half, mid;
        if (sh.c.type == ShapeType::Hull && sh.hull) { half = (sh.hull->bounds.hi - sh.hull->bounds.lo) * 0.5f; mid = center(sh.hull->bounds); }
        for (int a = 0; a < 3; ++a) for (int k = 0; k < 2; ++k) {
            const Vec3 n = axisVec(a, k ? -1.0f : 1.0f);
            const int u = (a + 1) % 3, v = (a + 2) % 3;
            const float area = 4 * get(half, u) * get(half, v);
            for (int i = 0; i < 4; ++i) {  // four points per side
                Vec3 p = mid + axisVec(a, (k ? -1.0f : 1.0f) * get(half, a)) + axisVec(u, (i & 1 ? 0.577f : -0.577f) * get(half, u)) + axisVec(v, (i & 2 ? 0.577f : -0.577f) * get(half, v));
                sum += 0.25f * area * heating(moved(at, rotate(q, p)), rotate(q, n), sh.material, t);
            }
        }
    }
    return sum;
}

F4 Flux::Data::through(const Solid& s, const DVec3& a, Vec3 d, bool lampAtEnd) const {
    F4 t = splat(1.0f);
    if (s.sheet()) {
        Crossing c[kCrossings];
        const int n = crossings(s, tmul(s.R, between(s.at, a)), tmul(s.R, d), c);
        for (int i = 0; i < n; ++i) {
            const SurfRow& r = rows[c[i].surf];
            if (!r.clear) return zero();
            t *= skinTint(r, s.closed, c[i].cosine);
        }
        return t;
    }
    alongSolid(s, a, d, length(d), [&](uint16_t surf, float len, float cosine, float t0, float t1) {
        if (lampAtEnd && t0 > 0 && t1 > 1) return;  // around the lamp: its housing
        t = rows[surf].clear ? paneTint(rows[surf], len, cosine) : zero();
    });
    return t;
}
F4 Flux::Data::transmit(const DVec3& a, const DVec3& b, int ignoreBody) const {
    F4 t = splat(1.0f);
    if (!(lengthSq(between(a, b)) > 1e-12f)) return t;
    boxes.visit({std::fmin(a.x, b.x), std::fmin(a.y, b.y), std::fmin(a.z, b.z)}, {std::fmax(a.x, b.x), std::fmax(a.y, b.y), std::fmax(a.z, b.z)}, [&](size_t k) {
        const Solid& s = solids[k];
        if (s.alive && !(s.body >= 0 && s.body == ignoreBody)) t *= through(s, a, between(a, b), false);
    });
    return t;
}
Radiant Flux::transmission(const DVec3& a, const DVec3& b, int ignoreBody) const {
    if (!finite(a) || !finite(b)) return {};
    return radiant(d_->transmit(a, b, ignoreBody));
}

float Flux::doseRate(const DVec3& p) const {
    if (!finite(p)) return 0;
    float sum = 0;
    for (size_t i = 0; i < d_->gammas.size(); ++i) {
        if (!d_->gammaAlive[i]) continue;
        const GammaSource& s = d_->gammas[i];
        const Vec3 d = between(s.position, p);
        float depth = 0;
        d_->alongSegment(s.position, d, -2, [&](uint16_t surf, float len, float) { depth += d_->rows[surf].gamma * len; });
        const float r2 = maxf(lengthSq(d), 1e-4f);
        sum += s.doseRate / r2 * det::exp(-depth) * (s.buildup ? 1 + depth : 1.0f);
    }
    return sum;
}

int Flux::levelAt(const DVec3& p) const {
    for (size_t i = 0; i < d_->levels.size(); ++i) {
        const Field& f = d_->levels[i]->light.field;
        if (!f.valid) continue;
        const DVec3 c = fieldCorner(f);
        const double m = double(f.h), s = double(f.n) * double(f.h) - m;
        if (p.x - c.x > m && p.y - c.y > m && p.z - c.z > m && p.x - c.x < s && p.y - c.y < s && p.z - c.z < s) return int(i);
    }
    return -1;
}
bool Flux::asleep() const {
    for (const auto& l : d_->levels) if (!l->asleep || l->seenBig != d_->bigChange || l->seenSmall != d_->smallChange) return false;
    return !d_->levels.empty();
}
const FluxStats& Flux::stats() const { return d_->stats; }
EnergyBooks Flux::books(int level) const { return level >= 0 && size_t(level) < d_->levels.size() ? d_->levels[size_t(level)]->books : EnergyBooks{}; }

// ---------------------------------------------------------------- for a graphics engine

static uint32_t packRgb9e5(float r, float g, float b) {
    const float most = 65408.0f;
    r = clampf(r, 0, most); g = clampf(g, 0, most); b = clampf(b, 0, most);
    const float m = maxf(r, maxf(g, b));
    int e;
    if (!(m > 0)) return 0;
    std::frexp(m, &e);                       // m = f * 2^e, f in [0.5, 1)
    int shared = std::max(-16, e) + 15 + 0;  // exponent bias 15, 9 bits of mantissa
    float k = std::ldexp(1.0f, 9 - (shared - 15));
    if (int(m * k + 0.5f) == 512) { ++shared; k *= 0.5f; }
    if (shared < 0) return 0;
    return uint32_t(r * k + 0.5f) | (uint32_t(g * k + 0.5f) << 9) | (uint32_t(b * k + 0.5f) << 18) | (uint32_t(std::min(shared, 31)) << 27);
}

DVec3 Flux::origin() const {
    if (d_->levels.empty() || !d_->levels[0]->light.field.valid) return {};
    return fieldCorner(d_->levels[0]->light.field);
}
FluxTextureInfo Flux::textureInfo(bool walls) const {
    FluxTextureInfo t;
    t.cells = d_->built.cells; t.levels = int(d_->levels.size());
    t.walls = walls;
    t.width = 3 * t.cells; t.height = 2 * t.cells; t.depth = t.cells * (t.levels + (walls ? 1 : 0));
    const DVec3 o = origin();
    for (int i = 0; i < t.levels; ++i) {
        const Field& f = d_->levels[size_t(i)]->light.field;
        const Vec3 c = f.valid ? between(o, fieldCorner(f)) : Vec3{};
        t.level[i].corner[0] = c.x; t.level[i].corner[1] = c.y; t.level[i].corner[2] = c.z;
        t.level[i].cell = d_->levels[size_t(i)]->grid.h;
    }
    return t;
}
uint32_t Flux::textureVersion(int level) const { return level >= 0 && size_t(level) < d_->levels.size() ? d_->levels[size_t(level)]->version : 0; }

// Way from the middle of cell c to the nearest surface before the middle of its neighbour o, in twentieths; 21: none.
// lower: the one of the two that knows whether the face between them is open.
static uint32_t wayToSurface(const Field& f, size_t c, size_t o, size_t lower, int side) {
    if (f.open[lower] >> (side >> 1) & 1) return 21;
    const auto way = [&](size_t cell, int s) { const int32_t p = f.probe[cell]; return p < 0 ? 255u : uint32_t(f.cut[size_t(p) * 6 + size_t(s)]); };
    const uint32_t mine = way(c, side), other = way(o, side ^ 1);
    if (mine < 255) return (mine * 20 + 127) / 255;
    return 20 - (other < 255 ? (other * 20 + 127) / 255 : 0);
}

void Flux::fillTexture(int level, uint32_t* out, bool walls) const {
    if (level < 0 || size_t(level) >= d_->levels.size() || !out) return;
    const Field& f = d_->levels[size_t(level)]->light.field;
    const int n = d_->built.cells;
    const size_t W = size_t(3 * n), H = size_t(2 * n);
    auto texel = [&](int side, int x, int y, int z) -> uint32_t& { return out[size_t(side / 2 * n + x) + W * (size_t((side & 1) * n + y) + H * size_t(level * n + z))]; };
    uint32_t* block = out + size_t(level % 3 * n) + W * (size_t(level / 3 * n) + H * (size_t(n) * d_->levels.size()));  // of walls
    constexpr uint32_t kSixteenth = 20u << 27, kNone = 21 + 22 * 21;  // exponent with steps of 1/16
    if (!f.valid) {
        for (int z = 0; z < n; ++z) for (int y = 0; y < 2 * n; ++y) std::memset(&out[W * (size_t(y) + H * size_t(level * n + z))], 0, W * 4);
        if (walls) for (int z = 0; z < n; ++z) for (int y = 0; y < n; ++y) std::fill_n(block + W * (size_t(y) + H * size_t(z)), n, kSixteenth | kNone | kNone << 9 | kNone << 18);
        return;
    }
    auto wallRow = [&](int y, int z) {
        const int step[3] = {1, n, n * n};
        uint32_t* to = block + W * (size_t(y) + H * size_t(z));
        for (int x = 0; x < n; ++x) {
            const int c = f.cellOf(x, y, z), at[3] = {x, y, z};
            uint32_t v = kSixteenth;
            for (int a = 0; a < 3; ++a) {
                const uint32_t plus = at[a] + 1 < n ? wayToSurface(f, size_t(c), size_t(c + step[a]), size_t(c), 2 * a) : 21;
                const uint32_t minus = at[a] > 0 ? wayToSurface(f, size_t(c), size_t(c - step[a]), size_t(c - step[a]), 2 * a + 1) : 21;
                v |= (plus + 22 * minus) << (9 * a);
            }
            to[x] = v;
        }
    };
    auto row = [&](int z, int, int) {
        if (walls) for (int y = 0; y < n; ++y) wallRow(y, z);
        for (int y = 0; y < n; ++y) for (int x = 0; x < n; ++x) {
            const size_t c = size_t(f.cellOf(x, y, z));
            F4 six[6];
            const int32_t p = f.probe[c];
            bool known = p >= 0;
            if (known) for (int s = 0; s < 6; ++s) six[s] = f.e[size_t(p) * 6 + size_t(s)];
            else if (!(f.open[c] & 8)) known = gather(f, {float(x) + 0.5f, float(y) + 0.5f, float(z) + 0.5f}, int32_t(c), 0, six);
            else {
                // inside things: the mean of the free neighbours, so that hardware filtering stays calm
                int count = 0;
                for (int s = 0; s < 6; ++s) six[s] = zero();
                for (int k = 0; k < 6; ++k) {
                    const int q[3] = {x + (k == 0) - (k == 1), y + (k == 2) - (k == 3), z + (k == 4) - (k == 5)};
                    if (q[0] < 0 || q[1] < 0 || q[2] < 0 || q[0] >= n || q[1] >= n || q[2] >= n) continue;
                    const int32_t o = f.probe[size_t(f.cellOf(q[0], q[1], q[2]))];
                    if (o < 0) continue;
                    ++count;
                    for (int s = 0; s < 6; ++s) six[s] += f.e[size_t(o) * 6 + size_t(s)];
                }
                if (count) { known = true; for (int s = 0; s < 6; ++s) six[s] *= splat(1.0f / float(count)); }
            }
            for (int s = 0; s < 6; ++s) {
                alignas(16) float e[4] = {0, 0, 0, 0};
                if (known) store(e, six[s]);
                texel(s, x, y, z) = packRgb9e5(e[0], e[1], e[2]);
            }
        }
    };
    if (d_->jobs && d_->jobs->threads() > 1) d_->jobs->chunks(n, 1, [&](int, int b, int, int) { row(b, 0, 0); });
    else for (int z = 0; z < n; ++z) row(z, 0, 0);
}

Flux::Shadow Flux::sunShadow(int level) const {
    Shadow s;
    if (level < 0 || size_t(level) >= d_->levels.size() || !d_->sunOn || !d_->levels[size_t(level)]->sunPlaced) return s;
    const Table& t = d_->levels[size_t(level)]->sun;
    const auto of = [](const auto& v) { return v.empty() ? nullptr : v.data(); };
    s.depth = of(t.depth); s.movingDepth = of(t.moving); s.tint = of(t.tint); s.size = t.n;
    s.right = t.r; s.up = t.u; s.forward = t.f; s.corner = t.origin; s.cell = t.cell;
    return s;
}

// ---------------------------------------------------------------- bridge

LightSample3D Flux::light(const Point3D& p, const float n[3]) const {
    const Radiant e = irradiance({p.x, p.y, p.z}, {n[0], n[1], n[2]});
    LightSample3D s;
    s.irradiance[0] = e.r; s.irradiance[1] = e.g; s.irradiance[2] = e.b; s.irradiance[3] = e.heat;
    s.illuminance = lux(e);
    return s;
}
GeometryHit3D WorldGeometry3D::raycast(const Point3D& o, const float v[3]) const {
    GeometryHit3D g;
    if (!std::isfinite(o.x) || !std::isfinite(o.y) || !std::isfinite(o.z) || !finite(Vec3{v[0], v[1], v[2]})) return g;
    const RayHit h = w_.raycast({o.x, o.y, o.z}, {v[0], v[1], v[2]});
    if (!h.hit) return g;
    g.hit = true; g.fraction = h.fraction;
    g.point = {o.x + double(v[0]) * double(h.fraction), o.y + double(v[1]) * double(h.fraction), o.z + double(v[2]) * double(h.fraction)};
    g.normal[0] = h.normal.x; g.normal[1] = h.normal.y; g.normal[2] = h.normal.z;
    g.shape = h.shape; g.body = h.body; g.triangle = h.triangle; g.materialIndex = h.material;
    if (m_ && int(h.material) < n_) g.material = &m_[h.material];
    return g;
}
bool WorldGeometry3D::pointInside(const Point3D& p) const {
    if (!std::isfinite(p.x) || !std::isfinite(p.y) || !std::isfinite(p.z)) return false;
    return !w_.overlap(QueryShape::sphere(1e-4f), {p.x, p.y, p.z}, Quat{}).empty();
}

// ---------------------------------------------------------------- the rest

size_t Flux::memoryBytes() const {
    size_t b = sizeof(Data);
    for (const auto& l : d_->levels) b += sizeof(Level) + l->grid.bytes() + l->light.bytes() + l->sun.bytes() + l->landed.capacity() * sizeof(F4);
    for (const Lamp& l : d_->lamps) { b += sizeof(Lamp); for (const Table& t : l.face) b += t.bytes(); }
    b += d_->sound.tr.bytes() + d_->sound.way.capacity() * 3 + d_->sound.landed.capacity() * 4;
    for (const auto& r : d_->sound.ring) b += r.capacity() * 4;
    b += d_->boxes.bytes() + d_->brush.bytes();
    for (const Table& t : d_->sound.ear) b += t.bytes();
    return b + d_->solids.capacity() * (sizeof(Solid) + sizeof(DVec3) + sizeof(Quat) + 4) + d_->rows.capacity() * sizeof(SurfRow);
}
static void hashField(StateHash& h, const Field& f) {
    h.u64(uint64_t(f.corner[0])); h.u64(uint64_t(f.corner[1])); h.u64(uint64_t(f.corner[2]));
    h.u64(f.cells.size());
    for (int32_t c : f.cells) h.i32(c);
    for (const F4& e : f.e) { alignas(16) float t[4]; store(t, e); for (float x : t) h.f32(x); }
}
uint64_t Flux::stateHash() const {
    StateHash h;
    for (const auto& l : d_->levels) {
        hashField(h, l->light.field);
        if (d_->sunOn) { h.f32s(l->sun.depth); h.f32s(l->sun.moving); }
    }
    for (const Lamp& l : d_->lamps) for (int i = 0; i < l.faces; ++i) for (const auto& v : l.face[i].depth16) { h.u64(v.size()); for (uint16_t x : v) h.i32(x); }
    if (d_->sound.on) { hashField(h, d_->sound.tr.field); for (float r : d_->sound.rt60) h.f32(r); for (uint16_t w : d_->sound.way) h.i32(w); }
    return h.value();
}

void Flux::registerProperties(PropertyRegistry& reg, const std::string& prefix) {
    using O = PropOrigin;
    auto whole = [&](const char* name, int* field, const char* units, double lo, double hi, const char* text, O origin, PropAccess access) {
        Property p;
        p.path = prefix + name; p.type = PropType::Int; p.units = units; p.min = lo; p.max = hi; p.def = *field;
        p.description = text; p.origin = origin; p.access = access;
        p.get = [field] { return double(*field); };
        p.set = [field](double v) { *field = int(v); };
        reg.add(std::move(p));
    };
    const PropAccess B = PropAccess::BeforeStart, L = PropAccess::Live;
    whole("cells", &params.cells, "1", 32, 128, "Cells per axis of every level: 32, 64 or 128", O::Tuned, B);
    whole("levels", &params.levels, "1", 1, 5, "Nested levels, each `ratio` times coarser", O::Tuned, B);
    whole("ratio", &params.ratio, "1", 2, 8, "How much coarser each level is: 2, 4 or 8", O::Tuned, B);
    reg.addFloat(prefix + "cellSize", &params.cellSize, "m", 0.01, 100, "Cell of the finest level: the resolution of indirect light", O::Tuned, B);
    whole("directions", &params.directions, "1", 1, 8, "Directions per 1/24 of the sphere in one cycle", O::Tuned, B);
    whole("sunTable", &params.sunTable, "1", 32, 4096, "Cells per side of the sun's shadow tables", O::Tuned, B);
    whole("lampTable", &params.lampTable, "1", 16, 2048, "Cells per side of a lamp's shadow tables", O::Tuned, B);
    whole("budget", &params.budget, "1", 1, 1000000, "Work per update for light, about 2 microseconds of a 2 GHz core per unit", O::Tuned, L);
    whole("soundLevel", &params.soundLevel, "1", 0, 4, "Level whose voxels carry reverberation: coarser for halls wider than the finest", O::Tuned, B);
    whole("soundDirections", &params.soundDirections, "1", 1, 8, "Directions per 1/24 of the sphere and cycle for reverberation", O::Tuned, B);
    reg.addFloat(prefix + "airAbsorption", &params.airAbsorption, "1", 0, 100, "Factor on the absorption of sound by air (1: 20 degC, 70 % humidity, ISO 9613-2)", O::Measured, L);
    whole("soundBudget", &params.soundBudget, "1", 1, 1000000, "Work per update for reverberation", O::Tuned, L);
    whole("tableBudget", &params.tableBudget, "1", 1, 1000000, "Work per update for the shadow tables of lamps, in the units of `budget`", O::Tuned, L);
    whole("lampsPerUpdate", &params.lampsPerUpdate, "1", 1, 1000, "Lamps whose shadows are drawn again per update", O::Tuned, L);
    reg.addFloat(prefix + "ambientTemperature", &params.ambientTemperature, "K", 1, 5000, "Temperature of the surroundings; heat radiation is counted from it", O::Measured, B);
    whole("movingAverage", &params.movingAverage, "1", 1, 32, "Cycles averaged while something moves: more is calmer and slower", O::Tuned, L);
    whole("settleCycles", &params.settleCycles, "1", 1, 1000, "Cycles averaged before a still scene falls asleep", O::Tuned, L);
    reg.addFloat(prefix + "lead", &params.lead, "1", 0, 4, "How far the levels run ahead of a moving viewer, in cycle times", O::Tuned, L);
    reg.addFloat(prefix + "airTemperature", &temperatureC, "degC", -100, 100, "Temperature of the air for the speed of sound", O::Measured, L);
}

}  // namespace d3::phys::dim3
