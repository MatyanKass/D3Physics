#include "d3/physics/cells/cell_bodies.h"

#include <algorithm>
#include <cmath>
#include <cstring>

#include "d3/core/hash.h"
#include "d3/physics/d2/math2.h"

namespace d3::phys::cells {

using d2::Vec2;

void CellBodies::update() {
    if (!enabled || !displace) {  // cells taken by bodies are let go
        if (mut_ && !blockedClean_) { mut_->clearBlocked(); prev_.clear(); blockedClean_ = true; }
        if (!enabled) return;
    }
    // has the set of supporting cells changed? Solid cells rebuild the ground at once; moving powder
    // (a sand pour) at most every powderRebuildEvery frames, so bodies resting elsewhere can sleep
    const size_t n = size_t(c_.width()) * size_t(c_.height());
    uint8_t kind[256] = {};
    for (int m = 0; m < c_.materialCount(); ++m) kind[m] = c_.material(m).state == State::Solid ? 1 : c_.material(m).state == State::Powder ? 2 : 0;
    bool solids = ground_.size() != n, powders = solids;
    if (!solids) {
        const uint8_t* mat = c_.materials();
        uint8_t seen = 0;  // bit 0: a solid cell came or went, bit 1: a powder cell did
        for (size_t i = 0; i < n; ++i) seen |= uint8_t(kind[mat[i]] ^ ground_[i]);
        solids = seen & 1; powders = seen & 2;
    }
    ++framesSincePowder_;
    const bool solidChanged = solids || groundStale_;
    const bool powderChanged = powders && framesSincePowder_ >= powderRebuildEvery;
    if (terrain_ < 0 || !w_.isAlive(terrain_) || w_.bodyGeneration(terrain_) != terrainGen_ || solidChanged || powderChanged) {
        framesSincePowder_ = 0; groundStale_ = false;
        ground_.resize(n);
        for (size_t i = 0; i < n; ++i) ground_[i] = kind[c_.materials()[i]];
        rebuildTerrain();
    }
    if (mut_ && displace) { displaceCells(); blockedClean_ = false; }
    applyLiquids();
    applyMagnets();
    applyHand();
}

int CellBodies::makePiece(int x0, int y0, int x1, int y1, const uint8_t* mask) {
    if (!mut_) return -1;
    if (x0 > x1) std::swap(x0, x1);
    if (y0 > y1) std::swap(y0, y1);
    const int mw = x1 - x0 + 1, mx0 = x0, my0 = y0;  // the mask covers the rectangle as asked
    x0 = std::max(x0, 0); y0 = std::max(y0, 0); x1 = std::min(x1, c_.width() - 1); y1 = std::min(y1, c_.height() - 1);
    auto take = [&](int x, int y) {
        if (mask && !mask[size_t(y - my0) * size_t(mw) + size_t(x - mx0)]) return false;
        const CellMaterial& m = c_.material(c_.get(x, y));
        return (m.state == State::Solid || m.state == State::Powder) && !m.indestructible;
    };
    int bx0 = 1 << 30, by0 = 1 << 30, bx1 = -1, by1 = -1;
    for (int y = y0; y <= y1; ++y)
        for (int x = x0; x <= x1; ++x)
            if (take(x, y)) { bx0 = std::min(bx0, x); bx1 = std::max(bx1, x); by0 = std::min(by0, y); by1 = std::max(by1, y); }
    if (bx1 < 0) return -1;
    Piece p;
    p.w = bx1 - bx0 + 1; p.h = by1 - by0 + 1;
    p.mat.assign(size_t(p.w) * size_t(p.h), -1);
    p.temp.assign(p.mat.size(), c_.params.ambient);
    const float dx = c_.params.cellSize;
    double mx = 0, my = 0, mass = 0;
    for (int y = by0; y <= by1; ++y)
        for (int x = bx0; x <= bx1; ++x) {
            if (!take(x, y)) continue;
            const size_t k = size_t(y - by0) * size_t(p.w) + size_t(x - bx0);
            p.mat[k] = int16_t(c_.get(x, y));
            p.temp[k] = c_.temperature(x, y);
            const double rho = c_.material(p.mat[k]).density;
            mx += rho * (double(x) + 0.5); my += rho * (double(y) + 0.5); mass += rho;
        }
    for (int y = by0; y <= by1; ++y)
        for (int x = bx0; x <= bx1; ++x)
            if (p.mat[size_t(y - by0) * size_t(p.w) + size_t(x - bx0)] >= 0) mut_->set(x, y, 0, c_.params.ambient);
    // the body's origin at the centre of mass; cell (0, 0) relative to it
    const Vec2 com{float(mx / mass) * dx, float(my / mass) * dx};
    p.local = Vec2{float(bx0) * dx, float(by0) * dx} - com;
    pieces_.push_back(p);
    const int id = int(pieces_.size()) - 1;
    buildPieceBody(id, origin_ + com, 0.0f, Vec2{}, 0.0f);
    groundStale_ = true;  // the ground changed
    return id;
}

void CellBodies::buildPieceBody(int id, Vec2 position, float angle, Vec2 velocity, float spin) {
    Piece& p = pieces_[size_t(id)];
    if (pieceAlive(id)) w_.destroyBody(p.body);
    d2::BodyDef bd;
    bd.type = p.props.fixed ? d2::BodyType::Static : d2::BodyType::Dynamic;
    bd.position = position; bd.angle = angle;
    bd.linearVelocity = velocity; bd.angularVelocity = spin;
    bd.gravityScale = p.props.gravityScale;
    p.body = w_.createBody(bd);
    p.gen = w_.bodyGeneration(p.body);
    const float dx = c_.params.cellSize;
    // boxes: horizontal runs of one material, merged upwards while the run above matches
    struct Run { int x0, x1, y0, y1, m; };
    std::vector<Run> open, next, done;
    for (int y = 0; y < p.h; ++y) {
        next.clear();
        for (int x = 0; x < p.w;) {
            const int m = p.mat[size_t(y) * size_t(p.w) + size_t(x)];
            if (m < 0) { ++x; continue; }
            const int x0 = x;
            while (x < p.w && p.mat[size_t(y) * size_t(p.w) + size_t(x)] == m) ++x;
            next.push_back({x0, x - 1, y, y, m});
        }
        for (const Run& o : open) {
            bool grown = false;
            for (Run& n : next)
                if (n.x0 == o.x0 && n.x1 == o.x1 && n.m == o.m && n.y0 == y) { n.y0 = o.y0; grown = true; break; }
            if (!grown) done.push_back(o);
        }
        open = next;
    }
    for (const Run& o : open) done.push_back(o);
    for (const Run& r : done) {
        d2::ShapeDef sd;
        sd.density = c_.material(r.m).density * p.props.densityScale;
        sd.friction = p.props.friction; sd.restitution = p.props.bounce;
        sd.material = r.m;
        const float hx = 0.5f * dx * float(r.x1 - r.x0 + 1), hy = 0.5f * dx * float(r.y1 - r.y0 + 1);
        w_.addBox(p.body, hx, hy, sd, p.local + Vec2{dx * float(r.x0) + hx, dx * float(r.y0) + hy});
    }
}

bool CellBodies::releasePiece(int id) {
    if (!pieceAlive(id) || !mut_) return false;
    Piece& p = pieces_[size_t(id)];
    // every field cell whose centre lies in a cell of the piece takes that cell (field -> piece, so a
    // turned piece leaves no holes); cells that land on something other than gas are lost
    const float dx = c_.params.cellSize;
    const int b = p.body;
    const d2::Rot q = d2::makeRot(w_.angle(b));
    const Vec2 pos = w_.position(b);
    float lx = 1e30f, ly = 1e30f, hx = -1e30f, hy = -1e30f;
    for (int k = 0; k < 4; ++k) {
        const Vec2 corner = w_.worldPoint(b, p.local + Vec2{(k & 1) ? float(p.w) * dx : 0.0f, (k & 2) ? float(p.h) * dx : 0.0f}) - origin_;
        lx = std::min(lx, corner.x); hx = std::max(hx, corner.x); ly = std::min(ly, corner.y); hy = std::max(hy, corner.y);
    }
    const int fx0 = std::max(0, int(std::floor(lx / dx))), fx1 = std::min(c_.width() - 1, int(std::floor(hx / dx)));
    const int fy0 = std::max(0, int(std::floor(ly / dx))), fy1 = std::min(c_.height() - 1, int(std::floor(hy / dx)));
    for (int y = fy0; y <= fy1; ++y)
        for (int x = fx0; x <= fx1; ++x) {
            const Vec2 c = origin_ + Vec2{(float(x) + 0.5f) * dx, (float(y) + 0.5f) * dx};
            const Vec2 l = d2::invRotate(q, c - pos) - p.local;
            const int cx = int(std::floor(l.x / dx)), cy = int(std::floor(l.y / dx));
            if (cx < 0 || cy < 0 || cx >= p.w || cy >= p.h) continue;
            const size_t k = size_t(cy) * size_t(p.w) + size_t(cx);
            if (p.mat[k] < 0 || c_.material(c_.get(x, y)).state != State::Gas) continue;
            mut_->set(x, y, p.mat[k], p.temp[k]);
        }
    if (handPiece_ == id) handPiece_ = -1;
    w_.destroyBody(p.body);
    p.body = -1;
    groundStale_ = true;
    return true;
}

void CellBodies::destroyPiece(int id) {
    if (!pieceAlive(id)) return;
    if (handPiece_ == id) handPiece_ = -1;
    w_.destroyBody(pieces_[size_t(id)].body);
    pieces_[size_t(id)].body = -1;
}

namespace {
struct PW {
    std::vector<uint8_t> b;
    void u8(uint8_t v) { b.push_back(v); }
    void u32(uint32_t v) { for (int i = 0; i < 4; ++i) b.push_back(uint8_t(v >> (8 * i))); }
    void f32(float v) { uint32_t u; std::memcpy(&u, &v, 4); u32(u); }
};
struct PR {
    const uint8_t* d; size_t n, at = 0; bool ok = true;
    bool need(size_t k) { if (at + k > n) ok = false; return ok; }
    uint8_t u8() { return need(1) ? d[at++] : 0; }
    uint32_t u32() { if (!need(4)) return 0; uint32_t v = 0; for (int i = 0; i < 4; ++i) v |= uint32_t(d[at + size_t(i)]) << (8 * i); at += 4; return v; }
    float f32() { uint32_t u = u32(); float v; std::memcpy(&v, &u, 4); return v; }
};
}  // namespace

std::vector<uint8_t> CellBodies::savePieces() const {
    PW o;
    o.u8('D'); o.u8('3'); o.u8('P'); o.u8('B'); o.u32(1);
    o.u32(uint32_t(c_.materialCount()));
    for (int m = 0; m < c_.materialCount(); ++m) { const std::string& nm = c_.material(m).name; o.u32(uint32_t(nm.size())); for (char ch : nm) o.u8(uint8_t(ch)); }
    o.u32(uint32_t(pieces_.size()));
    for (size_t i = 0; i < pieces_.size(); ++i) {
        const Piece& p = pieces_[i];
        const bool alive = pieceAlive(int(i));
        o.u8(alive ? 1 : 0);
        if (!alive) continue;
        o.u32(uint32_t(p.w)); o.u32(uint32_t(p.h));
        for (size_t k = 0; k < p.mat.size(); ++k) { o.u8(uint8_t(p.mat[k] < 0 ? 255 : p.mat[k])); o.f32(p.temp[k]); }
        o.f32(p.local.x); o.f32(p.local.y);
        o.u8(p.props.fixed ? 1 : 0); o.f32(p.props.friction); o.f32(p.props.bounce); o.f32(p.props.densityScale); o.f32(p.props.gravityScale);
        const Vec2 pos = w_.position(p.body), v = w_.linearVelocity(p.body);
        o.f32(pos.x); o.f32(pos.y); o.f32(w_.angle(p.body)); o.f32(v.x); o.f32(v.y); o.f32(w_.angularVelocity(p.body));
    }
    return o.b;
}

bool CellBodies::loadPieces(const uint8_t* data, size_t size, std::string* error) {
    auto fail = [&](const char* why) { if (error) *error = why; return false; };
    if (!data) return fail("no data");
    PR in{data, size};
    if (in.u8() != 'D' || in.u8() != '3' || in.u8() != 'P' || in.u8() != 'B' || !in.ok) return fail("not a D3 Physics piece file");
    if (in.u32() != 1) return fail("unknown format version");
    const uint32_t nm = in.u32();
    if (!in.ok || nm == 0 || nm > 255) return fail("bad material table");
    std::vector<int> remap(nm);
    for (uint32_t k = 0; k < nm; ++k) {
        const uint32_t len = in.u32();
        if (!in.ok || len > 256 || !in.need(len)) return fail("bad material table");
        remap[k] = c_.findMaterial(std::string(reinterpret_cast<const char*>(data + in.at), len));
        in.at += len;
        if (remap[k] < 0) return fail("the material table differs");
    }
    const uint32_t count = in.u32();
    if (!in.ok || count > 100000) return fail("bad piece count");
    struct Loaded { Piece p; bool alive; Vec2 pos, v; float a, w; };
    std::vector<Loaded> got(count);
    for (uint32_t i = 0; i < count; ++i) {
        Loaded& L = got[i];
        L.alive = in.u8() != 0;
        if (!L.alive) continue;
        const uint32_t w = in.u32(), h = in.u32();
        if (!in.ok || w == 0 || h == 0 || w > 4096 || h > 4096 || !in.need(size_t(w) * h * 5)) return fail("bad piece size");
        L.p.w = int(w); L.p.h = int(h);
        L.p.mat.resize(size_t(w) * h); L.p.temp.resize(L.p.mat.size());
        for (size_t k = 0; k < L.p.mat.size(); ++k) {
            const uint8_t m = in.u8();
            if (m != 255 && m >= nm) return fail("a piece names an unknown material");
            L.p.mat[k] = m == 255 ? int16_t(-1) : int16_t(remap[m]);
            L.p.temp[k] = in.f32();
        }
        L.p.local = {in.f32(), in.f32()};
        L.p.props.fixed = in.u8() != 0; L.p.props.friction = in.f32(); L.p.props.bounce = in.f32();
        L.p.props.densityScale = in.f32(); L.p.props.gravityScale = in.f32();
        L.pos = {in.f32(), in.f32()}; L.a = in.f32(); L.v = {in.f32(), in.f32()}; L.w = in.f32();
    }
    if (!in.ok || in.at != size) return fail("the file is cut short or has extra bytes");
    // everything read: replace the pieces
    for (size_t i = 0; i < pieces_.size(); ++i) if (pieceAlive(int(i))) w_.destroyBody(pieces_[i].body);
    pieces_.assign(count, Piece{});
    handPiece_ = -1;
    for (uint32_t i = 0; i < count; ++i) {
        if (!got[i].alive) continue;
        pieces_[i] = got[i].p;
        pieces_[i].body = -1;
        buildPieceBody(int(i), got[i].pos, got[i].a, got[i].p.props.fixed ? Vec2{} : got[i].v, got[i].p.props.fixed ? 0.0f : got[i].w);
    }
    groundStale_ = true;
    return true;
}

int CellBodies::pieceOfBody(int body) const {
    for (size_t i = 0; i < pieces_.size(); ++i) if (pieces_[i].body == body && pieceAlive(int(i))) return int(i);
    return -1;
}

int CellBodies::pieceAt(Vec2 worldPoint) const {
    for (int s = 0; s < w_.shapeCount(); ++s) {  // every shape under the point: another body may lie on top
        if (!w_.shapeAlive(s) || !w_.shapeContains(s, worldPoint)) continue;
        const int id = pieceOfBody(w_.shapeBody(s));
        if (id >= 0) return id;
    }
    return -1;
}

void CellBodies::setPieceProps(int id, const PieceProps& props) {
    if (!pieceAlive(id)) return;
    const int b = pieces_[size_t(id)].body;
    const Vec2 pos = w_.position(b), v = w_.linearVelocity(b);
    const float a = w_.angle(b), spin = w_.angularVelocity(b);
    PieceProps clean = props;  // nothing that would make a negative or empty mass, or NaN
    auto ok = [](float f, float lo, float hi, float def) { return f == f ? std::clamp(f, lo, hi) : def; };
    clean.friction = ok(props.friction, 0.0f, 2.0f, 0.6f);
    clean.bounce = ok(props.bounce, 0.0f, 1.0f, 0.0f);
    clean.densityScale = ok(props.densityScale, 1e-3f, 1e3f, 1.0f);
    clean.gravityScale = ok(props.gravityScale, -10.0f, 10.0f, 1.0f);
    pieces_[size_t(id)].props = clean;
    buildPieceBody(id, pos, a, props.fixed ? Vec2{} : v, props.fixed ? 0.0f : spin);
}

void CellBodies::setPiecePose(int id, Vec2 position, float angle) {
    if (!pieceAlive(id)) return;
    const int b = pieces_[size_t(id)].body;
    w_.setTransform(b, position, angle);
    if (w_.bodyType(b) == d2::BodyType::Dynamic) { w_.setLinearVelocity(b, Vec2{}); w_.setAngularVelocity(b, 0.0f); w_.wake(b); }
}

int CellBodies::pieceMaterial(int id, int cx, int cy) const {
    if (!pieceAlive(id)) return -1;
    const Piece& p = pieces_[size_t(id)];
    if (cx < 0 || cy < 0 || cx >= p.w || cy >= p.h) return -1;
    return p.mat[size_t(cy) * size_t(p.w) + size_t(cx)];
}
float CellBodies::pieceTemperature(int id, int cx, int cy) const {
    if (pieceMaterial(id, cx, cy) < 0) return 0.0f;
    const Piece& p = pieces_[size_t(id)];
    return p.temp[size_t(cy) * size_t(p.w) + size_t(cx)];
}
Vec2 CellBodies::pieceCellCenter(int id, int cx, int cy) const {
    if (!pieceAlive(id)) return Vec2{};
    const Piece& p = pieces_[size_t(id)];
    const float dx = c_.params.cellSize;
    return w_.worldPoint(p.body, p.local + Vec2{(float(cx) + 0.5f) * dx, (float(cy) + 0.5f) * dx});
}

bool CellBodies::grab(Vec2 worldPoint) {
    const int id = pieceAt(worldPoint);
    if (id < 0) return false;
    handPiece_ = id;
    const int b = pieces_[size_t(id)].body;
    // the grabbed point in body coordinates
    handLocal_ = d2::invRotate(d2::makeRot(w_.angle(b)), worldPoint - w_.position(b));  // det:: math, like the rest of d2
    handTarget_ = worldPoint;
    w_.wake(b);
    return true;
}

void CellBodies::applyHand() {
    if (!pieceAlive(handPiece_)) { handPiece_ = -1; return; }
    const int b = pieces_[size_t(handPiece_)].body;
    if (w_.bodyType(b) != d2::BodyType::Dynamic) return;
    const Vec2 at = w_.worldPoint(b, handLocal_);
    const Vec2 v = w_.pointVelocity(b, at);
    const float m = w_.mass(b), k = handStiffness, c = 2.0f * std::sqrt(handStiffness);
    Vec2 f = (handTarget_ - at) * (m * k) - v * (m * c);
    // hold its own weight too, so it hangs where the finger is
    f = f - w_.gravity() * (m * pieces_[size_t(handPiece_)].props.gravityScale);
    const float g = std::sqrt(w_.gravity().x * w_.gravity().x + w_.gravity().y * w_.gravity().y);
    const float cap = handMaxG * m * (g > 0 ? g : 9.81f);
    const float len = std::sqrt(f.x * f.x + f.y * f.y);
    if (len > cap) f = f * (cap / len);
    w_.applyForce(b, f, at);
    w_.wake(b);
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
        if (fx == 0 && fy == 0) continue;
        if (size_t(body) >= magF_.size()) magF_.resize(size_t(body) + 1, Vec2{});
        magF_[size_t(body)] = magF_[size_t(body)] + Vec2{fx, fy};  // summed over the body's shapes
    }
    // the cap is for the whole body, then one force per body
    const float g = std::sqrt(w_.gravity().x * w_.gravity().x + w_.gravity().y * w_.gravity().y);
    for (size_t body = 0; body < magF_.size(); ++body) {
        Vec2& f = magF_[body];
        if (f.x == 0 && f.y == 0) continue;
        const float cap = magnetMaxG * w_.mass(int(body)) * (g > 0 ? g : 9.81f);
        const float len = std::sqrt(f.x * f.x + f.y * f.y);
        if (len > cap && len > 0) f = f * (cap / len);
        w_.applyForceToCenter(int(body), f);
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
        if (w_.bodyType(body) != d2::BodyType::Dynamic) {  // a fixed piece holds its place in the field too
            if (body == terrain_ || pieceOfBody(body) < 0) continue;
        }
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
    if (terrain_ >= 0 && w_.isAlive(terrain_) && w_.bodyGeneration(terrain_) == terrainGen_) w_.destroyBody(terrain_);
    terrain_ = -1;
    boxes_ = 0;
}

void CellBodies::rebuildTerrain() {
    if (terrain_ >= 0 && w_.isAlive(terrain_) && w_.bodyGeneration(terrain_) == terrainGen_) w_.destroyBody(terrain_);  // wakes whatever rested on it
    d2::BodyDef bd;
    bd.type = d2::BodyType::Static;
    bd.position = origin_;
    terrain_ = w_.createBody(bd);
    terrainGen_ = w_.bodyGeneration(terrain_);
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
