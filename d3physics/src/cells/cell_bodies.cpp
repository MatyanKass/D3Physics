#include "d3/physics/cells/cell_bodies.h"

#include <algorithm>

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
    applyLiquids();
}

void CellBodies::removeTerrain() {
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
