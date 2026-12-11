#include "d3/physics/cells/cell_bodies.h"

#include <algorithm>
#include <cmath>

#include "d3/core/hash.h"

namespace d3::phys::cells {

using d2::Vec2;

void CellBodies::update() {
    if (!enabled) return;
    // has the set of supporting cells changed?
    StateHash h;
    for (int y = 0; y < c_.height(); ++y)
        for (int x = 0; x < c_.width(); ++x) {
            State s = c_.material(c_.get(x, y)).state;
            h.u8((s == State::Solid || s == State::Powder) ? 1 : 0);
        }
    if (terrain_ < 0 || h.value() != maskHash_) { maskHash_ = h.value(); rebuildTerrain(); }
    if (mut_ && displace) displaceCells();
    applyLiquids();
    applyMagnets();
}

int CellBodies::addCrate(int x, int y, int wCells, int hCells, int material) {
    if (material < 0 || material >= c_.materialCount() || wCells <= 0 || hCells <= 0) return -1;
    const float dx = c_.params.cellSize;
    d2::BodyDef bd;
    bd.position = origin_ + Vec2{(float(x) + 0.5f * float(wCells)) * dx, (float(y) + 0.5f * float(hCells)) * dx};
    const int body = w_.createBody(bd);
    d2::ShapeDef sd;
    sd.density = c_.material(material).density;
    sd.material = material;
    w_.addBox(body, 0.5f * float(wCells) * dx, 0.5f * float(hCells) * dx, sd);
    return body;
}

void CellBodies::applyMagnets() {
    magF_.assign(size_t(w_.shapeCount()) + 1, Vec2{});
    // magnetic dynamic shapes first: no work at all without them
    bool any = false;
    for (int s = 0; s < w_.shapeCount() && !any; ++s) {
        if (!w_.shapeAlive(s) || w_.bodyType(w_.shapeBody(s)) != d2::BodyType::Dynamic) continue;
        const int m = w_.shapeMaterial(s);
        any = m >= 0 && m < c_.materialCount() && c_.material(m).magnetic;
    }
    if (!any) return;
    magnets_.clear();
    bool anyMagnet = false;
    for (int m = 0; m < c_.materialCount() && !anyMagnet; ++m) anyMagnet = c_.material(m).magnet > 0;
    if (!anyMagnet) return;
    for (int y = 0; y < c_.height(); ++y)
        for (int x = 0; x < c_.width(); ++x) {
            const CellMaterial& m = c_.material(c_.get(x, y));
            if (m.magnet > 0 && c_.current(x, y) > 0.0f) magnets_.push_back(y * c_.width() + x);
        }
    if (magnets_.empty()) return;
    const float dx = c_.params.cellSize;
    const float range2 = float(magnetRange) * float(magnetRange);
    for (int s = 0; s < w_.shapeCount(); ++s) {
        if (!w_.shapeAlive(s)) continue;
        const int body = w_.shapeBody(s);
        if (w_.bodyType(body) != d2::BodyType::Dynamic) continue;
        const int sm = w_.shapeMaterial(s);
        if (sm < 0 || sm >= c_.materialCount() || !c_.material(sm).magnetic) continue;
        const Vec2 p = (w_.shapeLow(s) + w_.shapeHigh(s)) * 0.5f - origin_;
        const float px = p.x / dx, py = p.y / dx;  // in cells
        float fx = 0, fy = 0;
        for (int k : magnets_) {
            const int y = k / c_.width(), x = k - y * c_.width();
            const float rx = float(x) + 0.5f - px, ry = float(y) + 0.5f - py;
            const float r2 = rx * rx + ry * ry;
            if (r2 > range2 || r2 < 1e-6f) continue;
            const float r = std::sqrt(r2);
            const float f = magnetPull * c_.material(c_.get(x, y)).magnet * c_.current(x, y) / (1.0f + r2 / 16.0f);
            fx += f * rx / r; fy += f * ry / r;
        }
        const float g = std::sqrt(w_.gravity().x * w_.gravity().x + w_.gravity().y * w_.gravity().y);
        const float cap = magnetMaxG * w_.mass(body) * (g > 0 ? g : 9.81f);
        const float len = std::sqrt(fx * fx + fy * fy);
        if (len > cap && len > 0) { fx *= cap / len; fy *= cap / len; }
        if (fx == 0 && fy == 0) continue;
        if (size_t(body) >= magF_.size()) magF_.resize(size_t(body) + 1, Vec2{});
        magF_[size_t(body)] = magF_[size_t(body)] + Vec2{fx, fy};
        w_.applyForceToCenter(body, Vec2{fx, fy});
    }
}

// Mark the cells whose centres lie inside dynamic bodies as blocked and push their liquid and
// powder out upwards. Done in body order, cells bottom to top: deterministic.
void CellBodies::displaceCells() {
    const float dx = c_.params.cellSize;
    mut_->clearBlocked();
    covered_.clear();
    for (int s = 0; s < w_.shapeCount(); ++s) {
        if (!w_.shapeAlive(s)) continue;
        const int body = w_.shapeBody(s);
        if (w_.bodyType(body) != d2::BodyType::Dynamic) continue;
        Vec2 lo = w_.shapeLow(s) - origin_, hi = w_.shapeHigh(s) - origin_;
        const int x0 = std::max(0, int(std::floor(lo.x / dx))), x1 = std::min(c_.width() - 1, int(std::floor(hi.x / dx)));
        const int y0 = std::max(0, int(std::floor(lo.y / dx))), y1 = std::min(c_.height() - 1, int(std::floor(hi.y / dx)));
        // half a cell of hysteresis: a cell is taken when its centre is inside the body and let go
        // only when none of its four quarter points is; otherwise a body bobbing by a fraction of a
        // cell would pump water up beside itself, one cell per bob
        const size_t W = size_t(c_.width());
        for (int y = y0 - 1; y <= y1 + 1; ++y)
            for (int x = x0 - 1; x <= x1 + 1; ++x) {
                if (!c_.inside(x, y)) continue;
                const Vec2 centre = origin_ + Vec2{(float(x) + 0.5f) * dx, (float(y) + 0.5f) * dx};
                bool take = w_.shapeContains(s, centre);
                if (!take && prev_.size() == W * size_t(c_.height()) && prev_[size_t(y) * W + size_t(x)]) {
                    const float q = 0.25f * dx;
                    take = w_.shapeContains(s, centre + Vec2{-q, -q}) || w_.shapeContains(s, centre + Vec2{q, -q}) ||
                           w_.shapeContains(s, centre + Vec2{-q, q}) || w_.shapeContains(s, centre + Vec2{q, q});
                }
                if (take && !c_.blocked(x, y)) {
                    mut_->setBlocked(x, y);
                    covered_.push_back({x, y});
                }
            }
    }
    std::sort(covered_.begin(), covered_.end(), [](const std::pair<int, int>& a, const std::pair<int, int>& b) {
        return a.second != b.second ? a.second < b.second : a.first < b.first;
    });
    prev_.assign(size_t(c_.width()) * size_t(c_.height()), 0);
    for (const auto& [x, y] : covered_) prev_[size_t(y) * size_t(c_.width()) + size_t(x)] = 1;
    for (const auto& [x, y] : covered_) {
        const State st = c_.material(c_.get(x, y)).state;
        if (st == State::Liquid) mut_->displaceAside(x, y);
        else if (st == State::Powder) mut_->displaceUp(x, y);
    }
}

void CellBodies::removeTerrain() {
    if (mut_) mut_->clearBlocked();
    if (terrain_ >= 0 && w_.isAlive(terrain_)) w_.destroyBody(terrain_);
    terrain_ = -1;
    boxes_ = 0;
}

void CellBodies::rebuildTerrain() {
    if (terrain_ >= 0) w_.destroyBody(terrain_);  // wakes whatever rested on it
    d2::BodyDef bd;
    bd.type = d2::BodyType::Static;
    bd.position = origin_;
    terrain_ = w_.createBody(bd);
    d2::ShapeDef sd;
    sd.friction = terrainFriction;
    const float dx = c_.params.cellSize;
    auto supports = [&](int x, int y) { State s = c_.material(c_.get(x, y)).state; return s == State::Solid || s == State::Powder; };
    // horizontal runs, merged upwards while the run above has the same ends
    struct Run { int x0, x1, y0, y1; };
    std::vector<Run> open, next, done;
    for (int y = 0; y < c_.height(); ++y) {
        next.clear();
        for (int x = 0; x < c_.width();) {
            if (!supports(x, y)) { ++x; continue; }
            int x0 = x;
            while (x < c_.width() && supports(x, y)) ++x;
            next.push_back({x0, x - 1, y, y});
        }
        for (const Run& o : open) {
            bool grown = false;
            for (Run& n : next)
                if (n.x0 == o.x0 && n.x1 == o.x1 && n.y0 == y) { n.y0 = o.y0; grown = true; break; }
            if (!grown) done.push_back(o);
        }
        open = next;
    }
    for (const Run& o : open) done.push_back(o);
    boxes_ = 0;
    for (const Run& r : done) {
        float hx = 0.5f * dx * float(r.x1 - r.x0 + 1), hy = 0.5f * dx * float(r.y1 - r.y0 + 1);
        Vec2 center = {dx * float(r.x0) + hx, dx * float(r.y0) + hy};
        if (w_.addBox(terrain_, hx, hy, sd, center) >= 0) ++boxes_;
    }
    ++rebuilds_;
}

void CellBodies::applyLiquids() {
    const float dx = c_.params.cellSize, area = dx * dx;
    const Vec2 g = w_.gravity();
    sub_.assign(size_t(w_.shapeCount()) + 1, 0.0f);
    std::vector<float> covered(sub_.size(), 0.0f);
    for (int s = 0; s < w_.shapeCount(); ++s) {
        if (!w_.shapeAlive(s)) continue;
        int body = w_.shapeBody(s);
        if (w_.bodyType(body) != d2::BodyType::Dynamic) continue;
        if (size_t(body) >= sub_.size()) { sub_.resize(size_t(body) + 1, 0.0f); covered.resize(size_t(body) + 1, 0.0f); }
        Vec2 lo = w_.shapeLow(s) - origin_, hi = w_.shapeHigh(s) - origin_;
        int x0 = std::max(0, int(lo.x / dx)), x1 = std::min(c_.width() - 1, int(hi.x / dx));
        int y0 = std::max(0, int(lo.y / dx)), y1 = std::min(c_.height() - 1, int(hi.y / dx));
        for (int y = y0; y <= y1; ++y)
            for (int x = x0; x <= x1; ++x) {
                Vec2 p = origin_ + Vec2{(float(x) + 0.5f) * dx, (float(y) + 0.5f) * dx};
                if (!w_.shapeContains(s, p)) continue;
                covered[size_t(body)] += 1;
                const CellMaterial& m = c_.material(c_.get(x, y));
                if (m.state == State::Gas && mut_ && displace) {
                    // the water was pushed out of this cell: it is under water if the cells beside the body
                    // in this row hold liquid (the waterline)
                    // (only the sides count: liquid resting on top of a body pushes it down, it does not lift it)
                    // Both sides must agree (a wall or the edge counts as agreeing): water that piles up
                    // against one side for a moment must not lift the body.
                    const CellMaterial* liq = nullptr;
                    bool agree = true;
                    for (int dir = -1; dir <= 1; dir += 2) {
                        int xx = x + dir;
                        while (c_.inside(xx, y) && c_.blocked(xx, y)) xx += dir;
                        if (!c_.inside(xx, y)) continue;
                        const CellMaterial& side = c_.material(c_.get(xx, y));
                        if (side.state == State::Liquid) { if (!liq) liq = &side; }
                        else if (side.state != State::Solid) agree = false;
                    }
                    if (!agree) liq = nullptr;
                    if (liq) {
                        sub_[size_t(body)] += 1;
                        Vec2 force = g * (-liq->density * area) - w_.pointVelocity(body, p) * (fluidDrag * liq->density * area);
                        w_.applyForce(body, force, p);
                        continue;
                    }
                }
                if (m.state == State::Gas && gasPush > 0) {
                    // force on this patch of the body = -grad(p) * area; neighbours that are not gas count as this cell's pressure
                    float p0 = c_.pressure(x, y);
                    auto pr = [&](int xx, int yy) { return (c_.inside(xx, yy) && c_.material(c_.get(xx, yy)).state == State::Gas) ? c_.pressure(xx, yy) : p0; };
                    Vec2 grad = {(pr(x + 1, y) - pr(x - 1, y)) / (2.0f * dx), (pr(x, y + 1) - pr(x, y - 1)) / (2.0f * dx)};
                    if (grad.x != 0 || grad.y != 0) w_.applyForce(body, grad * (-101325.0f * area * gasPush), p);
                    continue;
                }
                if (m.state != State::Liquid) continue;
                sub_[size_t(body)] += 1;
                // Archimedes: the weight of the displaced cell of liquid, upwards; plus drag
                Vec2 force = g * (-m.density * area) - w_.pointVelocity(body, p) * (fluidDrag * m.density * area);
                w_.applyForce(body, force, p);
            }
    }
    for (size_t b = 0; b < sub_.size(); ++b) sub_[b] = covered[b] > 0 ? sub_[b] / covered[b] : 0.0f;
}

}  // namespace d3::phys::cells
