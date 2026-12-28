// D3 Physics 3D: an Environment and the bodies of a World: walls from static bodies, doors, wind
// and pressure on bodies, bodies that carry the air along, blasts, the wind of the open world.
//
// Wind outside the grid: power law of height, gusts that travel with it (five sines), one ray
// upwind for shelter, and slipstreams. A slipstream is the far wake of a blunt body: a Gaussian
// deficit whose momentum equals the drag, 2 pi s^2 rho U u = 1/2 rho CdA U^2, and whose width s
// grows with the cube root of the distance (H. Schlichting, Boundary-Layer Theory, wakes). Its
// growth rate and the strength of shelter are tuned values, not measured ones.
//
// Blast: overpressure of a TNT charge W in kg at R in metres by Sadovsky's formula,
//   dp = 0.085 W^(1/3) / R + 0.3 W^(2/3) / R^2 + 0.8 W / R^3  MPa,  impulse = 200 W^(2/3) / R  Pa s,
// written from memory of the textbook form; the front runs at the Rankine-Hugoniot speed
// c sqrt(1 + 6 dp / (7 p0)).
#include <algorithm>
#include <cmath>

#include "blast_front.h"
#include "env_grid.h"
#include "world_impl.h"

namespace d3::phys::dim3 {

namespace {
constexpr float kPi = 3.14159265f;
void put(Vec3& v, int axis, float x) { (axis == 0 ? v.x : axis == 1 ? v.y : v.z) = x; }
bool goodPoint(const DVec3& p) { return std::isfinite(p.x) && std::isfinite(p.y) && std::isfinite(p.z); }
DVec3 shapeAt(const Shape& s, const Body& b) { return s.centred ? b.x : moved(b.x, mul(b.R, s.local.p)); }
Quat shapeTurn(const Shape& s, const Body& b) { return s.centred ? b.q : b.q * s.local.q; }

// The area a convex shape shows along a direction. A hull counts as its box less what a rounded body misses.
float facing(const Shape& s, const Body& b, Vec3 dir) {
    const Vec3 l = vabs(invRotate(shapeTurn(s, b), dir));
    switch (s.c.type) {
        case ShapeType::Sphere: return kPi * s.c.radius * s.c.radius;
        case ShapeType::Box: return 4 * (l.x * s.c.half.y * s.c.half.z + l.y * s.c.half.x * s.c.half.z + l.z * s.c.half.x * s.c.half.y);
        case ShapeType::Capsule: return kPi * s.c.radius * s.c.radius + 4 * s.c.half.y * s.c.radius * std::sqrt(maxf(0, 1 - l.y * l.y));
        case ShapeType::Hull: { const Vec3 e = s.hull->bounds.hi - s.hull->bounds.lo; return 0.785f * (l.x * e.y * e.z + l.y * e.x * e.z + l.z * e.x * e.y); }
        default: return 0;
    }
}
bool inside(const Shape& s, const Body& b, const DVec3& p) {
    const Vec3 l = invRotate(shapeTurn(s, b), between(shapeAt(s, b), p));
    switch (s.c.type) {
        case ShapeType::Sphere: return lengthSq(l) <= s.c.radius * s.c.radius;
        case ShapeType::Box: return std::fabs(l.x) <= s.c.half.x && std::fabs(l.y) <= s.c.half.y && std::fabs(l.z) <= s.c.half.z;
        case ShapeType::Capsule: { const float y = l.y - clampf(l.y, -s.c.half.y, s.c.half.y); return l.x * l.x + y * y + l.z * l.z <= s.c.radius * s.c.radius; }
        case ShapeType::Hull:
            for (size_t f = 0; f < s.hull->normals.size(); ++f) if (dot(s.hull->normals[f], l) > s.hull->offsets[f]) return false;
            return true;
        default: return false;
    }
}
}  // namespace

// ---------------------------------------------------------------- walls

void Environment::Data::refreshFaces(Brick& b) {
    if (b.solid < 0) return;
    Solid& s = solids[size_t(b.solid)];
    for (int a = 0; a < 3; ++a) {
        for (int c = 0; c < kCells; ++c) s.face[a][c] = s.wall[a][c >> 6] >> (c & 63) & 1u ? 0 : 255;
        for (int j = 0; j < 64; ++j) s.faceHi[a][j] = s.wallHi[a] >> j & 1u ? 0 : 255;
    }
    const double hh = double(h);
    for (const Door& d : doors) {
        const uint8_t open = uint8_t(std::floor(d.open * 255 + 0.5f));
        const double lo[3] = {d.lo.x, d.lo.y, d.lo.z}, hi[3] = {d.hi.x, d.hi.y, d.hi.z};
        // a face is crossed when the way between the two cell centres meets the box
        auto crossed = [&](int axis, int x, int y, int z) {  // cell (x, y, z) and the one below it along the axis
            const double p[3] = {(b.cx * 8.0 + x + 0.5) * hh, (b.cy * 8.0 + y + 0.5) * hh, (b.cz * 8.0 + z + 0.5) * hh};
            for (int k = 0; k < 3; ++k) if ((k == axis ? p[k] - hh : p[k]) > hi[k] || p[k] < lo[k]) return false;
            return true;
        };
        for (int a = 0; a < 3; ++a) {
            for (int c = 0; c < kCells; ++c) if (crossed(a, c & 7, (c >> 3) & 7, c >> 6)) s.face[a][c] = std::min(s.face[a][c], open);
            for (int j = 0; j < 64; ++j) {
                const int u = j & 7, v = j >> 3;
                if (a == 0 ? crossed(0, 8, u, v) : (a == 1 ? crossed(1, u, 8, v) : crossed(2, u, v, 8))) s.faceHi[a][j] = std::min(s.faceHi[a][j], open);
            }
        }
    }
    linksDirty = true;
}

// Static bodies become cells of solid where the centre is inside, and shut faces where only the way
// between two centres is crossed. The far sides of meshes count too.
void Environment::Data::readWorld(Brick& b, const World& world) {
    b.read = true;
    const DVec3 o = origin(b);
    const float size = 8 * h, reach = 0.8661f * size + h;
    const DVec3 mid = moved(o, Vec3{size, size, size} * 0.5f);
    auto still = [&](int body) { return body < 0 || world.bodyType(body) == BodyType::Static; };
    const bool any = world.closestPoint(mid, reach).found;
    b.indoor = false;
    for (const RayHit& r : world.raycastAll(mid, {0, 30, 0})) b.indoor = b.indoor || still(r.body);
    if (!any && b.solid < 0) return;

    uint8_t want[kCells];
    bool some = false;
    for (int c = 0; c < kCells; ++c) {
        want[c] = 0;
        if (!any) continue;
        const DVec3 p = centre(b, c);
        Closest n = world.closestPoint(p, 0);
        if (n.found && !still(n.body)) {  // something loose lies in front of the wall
            const std::vector<int> all = world.overlap(QueryShape::sphere(1e-4f), p, {});
            n.found = false;
            for (int id : all) if (still(id)) { n.found = true; const std::vector<int> list = id < 0 ? std::vector<int>{} : world.shapes(id); n.shape = list.empty() ? -1 : list[0]; break; }
        }
        if (!n.found) continue;
        const uint8_t m = worldMaterial[n.shape >= 0 ? world.material(n.shape) : 0];
        want[c] = m ? m : uint8_t(kEnvStone);
        some = true;
    }
    uint64_t wall[3][8] = {}, wallHi[3] = {};
    const Vec3 dir[3] = {{h, 0, 0}, {0, h, 0}, {0, 0, h}};
    if (any)
        for (int a = 0; a < 3; ++a)
            for (int j = 0; j < 64; ++j) {
                const int u = j & 7, v = j >> 3, first = a == 0 ? cellOf(0, u, v) : (a == 1 ? cellOf(u, 0, v) : cellOf(u, v, 0)), step = a == 0 ? 1 : (a == 1 ? 8 : 64);
                const DVec3 start = moved(centre(b, first), -dir[a]);  // from the row of the lower neighbour to the upper one
                auto hit = [&](const DVec3& from, Vec3 way) { for (const RayHit& r : world.raycastAll(from, way)) if (still(r.body)) return true; return false; };
                if (!hit(start, dir[a] * 9) && !hit(moved(start, dir[a] * 9), dir[a] * -9)) continue;
                for (int k = 0; k <= 8; ++k) {
                    const DVec3 p = moved(start, dir[a] * float(k));
                    const int c = first + step * k;
                    if ((k < 8 && want[c]) || (k > 0 && want[c - step])) continue;
                    if (!hit(p, dir[a]) && !hit(moved(p, dir[a]), -dir[a])) continue;
                    if (k < 8) wall[a][c >> 6] |= uint64_t(1) << (c & 63); else wallHi[a] |= uint64_t(1) << j;
                    some = true;
                }
            }
    if (!some && b.solid < 0) return;
    Solid& s = solids[size_t(newSolid(b))];
    s.world = some;
    for (int c = 0; c < kCells; ++c) {
        const uint64_t bit = uint64_t(1) << (c & 63);
        const bool mine = (s.own[c >> 6] & bit) != 0;
        if (s.mat[c] && !mine) continue;  // set by hand
        if (mine && !s.mat[c] && want[c]) continue;  // burned away
        if (s.mat[c] != want[c]) setCell(b, c, want[c], 0);
        if (want[c]) s.own[c >> 6] |= bit; else s.own[c >> 6] &= ~bit;
    }
    std::memcpy(s.wall, wall, sizeof wall);
    std::memcpy(s.wallHi, wallHi, sizeof wallHi);
    refreshFaces(b);
}

void Environment::mapMaterial(uint8_t worldMaterial, uint8_t envMaterial) {
    if (envMaterial == 0 || size_t(envMaterial) >= d_->materials.size()) return;
    d_->worldMaterial[worldMaterial] = envMaterial;
    for (Brick& b : d_->bricks) b.read = false;
}
void Environment::refreshSolids(const DVec3& lo, const DVec3& hi) {
    const double size = 8 * double(d_->h), edge = double(d_->h);
    for (Brick& b : d_->bricks) {
        const DVec3 o = d_->origin(b);
        if (b.used && o.x - edge <= hi.x && o.x + size + edge >= lo.x && o.y - edge <= hi.y && o.y + size + edge >= lo.y && o.z - edge <= hi.z && o.z + size + edge >= lo.z) b.read = false;
    }
}

void Environment::Data::touchDoor(const Door& d) {
    int64_t a[3], b[3];
    if (!locate(moved(d.lo, Vec3{-h, -h, -h}), a) || !locate(moved(d.hi, Vec3{h, h, h}), b)) return;
    for (int64_t z = a[2] >> 3; z <= b[2] >> 3; ++z)
        for (int64_t y = a[1] >> 3; y <= b[1] >> 3; ++y)
            for (int64_t x = a[0] >> 3; x <= b[0] >> 3; ++x) {
                Brick& k = at(makeBrick(int(x), int(y), int(z)));
                solids[size_t(newSolid(k))].authored = true;
                refreshFaces(k);
            }
}
int Environment::addDoor(const DVec3& lo, const DVec3& hi, float open) {
    Data& d = *d_;
    if (!goodPoint(lo) || !goodPoint(hi) || lo.x > hi.x || lo.y > hi.y || lo.z > hi.z || !std::isfinite(open)) return -1;
    if ((hi.x - lo.x + d.h) * (hi.y - lo.y + d.h) * (hi.z - lo.z + d.h) > 6.4e7 * d.cellVolume()) return -1;
    d.doors.push_back({lo, hi, clampf(open, 0, 1)});
    d.touchDoor(d.doors.back());
    return int(d.doors.size()) - 1;
}
void Environment::setDoor(int id, float open) {
    if (id < 0 || id >= int(d_->doors.size()) || !std::isfinite(open)) return;
    Door& k = d_->doors[size_t(id)];
    if (k.open == clampf(open, 0, 1)) return;
    k.open = clampf(open, 0, 1);
    d_->touchDoor(k);
}

// ---------------------------------------------------------------- the wind of the open world

Vec3 Environment::Data::freeWind(const DVec3& p, int skipOwner, float* shareOut, float calm) const {
    if (shareOut) *shareOut = 0;
    if (!goodPoint(p)) return {};
    Vec3 out;
    const Vec3 wind = finite(use.wind) ? use.wind : Vec3{};
    const float speed = length(wind);
    if (speed > 0) {
        float k = 1;
        const float height = float(p.y - double(use.groundHeight)), power = clampf(use.windProfile, 0, 1);
        if (power > 0) k = height > 0 ? det::pow(clampf(height * 0.1f, 0.01f, 30.0f), power) : 0.0f;
        const Vec3 dir = wind * (1 / speed);
        Vec3 side, up;
        basis(dir, side, up);
        out = wind * k;
        if (use.gust > 0) {
            // The pattern moves with the wind. Wave numbers without a common period; phases by the golden ratio.
            const double L = double(maxf(1, use.gustLength)), along = (p.x * double(dir.x) + p.y * double(dir.y) + p.z * double(dir.z) - double(speed) * time) / L;
            const double across = (p.x * double(side.x) + p.y * double(side.y) + p.z * double(side.z)) / L;
            constexpr double kAlong[5] = {1.0, 1.618, 2.713, 4.236, 7.389}, kAcross[5] = {0.31, -0.83, 1.27, -2.41, 3.33};
            constexpr float kSize[5] = {0.55f, 0.45f, 0.35f, 0.25f, 0.18f};
            float a = 0, b = 0;
            for (int i = 0; i < 5; ++i) {
                double phase = kAlong[i] * along + kAcross[i] * across + 0.618034 * i;
                phase -= std::floor(phase);
                float s, c;
                det::sincos(float(phase) * (2 * kPi), s, c);
                a += kSize[i] * s;
                b += kSize[i] * c;
            }
            out += (dir * a + side * (0.5f * b)) * (speed * k * use.gust);
        }
    }
    out = out * calm;
    const Vec3 base = out;
    for (const Wake& w : wakes) {
        if (skipOwner >= 0 && w.owner == skipOwner) continue;
        const Vec3 d = between(w.p, p), U = w.v - base;
        const float u2 = lengthSq(U);
        if (!(u2 > 1)) continue;
        const float u = std::sqrt(u2), x = -dot(d, U) / u;
        if (x <= 0 || x > 40 * std::sqrt(w.area) + 5) continue;
        const float r2 = maxf(0, lengthSq(d) - x * x), s0 = std::sqrt(w.area / (4 * kPi * 0.9f)), s = s0 + 0.2f * det::cbrt(w.area * x);
        if (r2 > 16 * s * s) continue;
        const float share = w.area / (4 * kPi * s * s) * det::exp(-0.5f * r2 / (s * s));
        out += U * minf(share, 0.9f);
        if (shareOut) *shareOut = minf(*shareOut + minf(share, 0.9f), 1.0f);
    }
    return out;
}

// 1 = open country. Behind an obstacle the wind is weak at once and recovers with the distance.
float Environment::Data::shelter(const DVec3& p, const World& world, int ignore) const {
    const Vec3 wind = finite(use.wind) ? use.wind : Vec3{};
    const float speed = length(wind), L = use.shelterLength;
    if (!(speed > 0) || !(L > 0) || !std::isfinite(L)) return 1;
    QueryFilter f;
    f.ignoreBody = ignore;
    const RayHit r = world.raycast(p, wind * (-L / speed), f);
    if (!r.hit) return 1;
    // What moves leaves a wake instead (airToBodies), and nothing shelters further than about ten times its height or width:
    // T. R. Oke, Boundary Layer Climates, on windbreaks. (r.fraction 1 is at L.)
    float reach = L;
    const World::Data& w = world.data();
    if (const Body* b = w.get(r.body)) {
        if (lengthSq(b->v) >= 9) return 1;
        const Shape* s = w.validShape(r.shape) ? &w.shapes[size_t(slotOf(r.shape))] : nullptr;
        if (s && s->c.type <= ShapeType::Hull) {
            const Vec3 e = s->fat.hi - s->fat.lo;
            reach = minf(L, 10 * minf(e.y, maxf(e.x, e.z)));
        }
    }
    return minf(1, 0.2f + 0.8f * r.fraction * L / maxf(reach, 1e-3f));
}

Vec3 Environment::windAt(const DVec3& p) const { d_->readParams(); return d_->freeWind(p); }
Vec3 Environment::windAt(const DVec3& p, const World& world, int ignoreBody) const {
    d_->readParams();
    return goodPoint(p) ? d_->freeWind(p, ignoreBody, nullptr, d_->shelter(p, world, ignoreBody)) : Vec3{};
}
void Environment::addWake(const DVec3& p, Vec3 v, float dragArea) {
    if (goodPoint(p) && finite(v) && dragArea > 0 && std::isfinite(dragArea)) d_->wakesNext.push_back({p, v, dragArea});
}

// ---------------------------------------------------------------- air pushes bodies

void Environment::Data::airToBodies(World& world, float dt) {
    World::Data& w = world.data();
    if (w.untidy) w.tidy();
    const float cd = clampf(use.bodyDrag, 0, 100);
    // slipstreams of what moves; the strongest ones only
    constexpr size_t kMost = 32;
    for (int slot : w.awakeBodies) {
        const Body& b = w.bodies[size_t(slot)];
        if (lengthSq(b.v) < 9 || cd <= 0) continue;
        float dragArea = b.ownDrag;
        if (dragArea < 0) {
            float area = 0;
            const Vec3 dir = normalize(b.v);
            for (int i = b.shape; i >= 0; i = w.shapes[size_t(i)].next) area += facing(w.shapes[size_t(i)], b, dir);
            dragArea = area * cd;
        }
        if (dragArea > 0.05f) wakes.push_back({b.x, b.v, dragArea, w.bodyId(slot)});
    }
    if (wakes.size() > kMost) {
        // the strongest first, the earlier one first among equals; std::stable_sort would take memory
        const auto force = [](const Wake& a) { return a.area * lengthSq(a.v); };
        for (size_t i = 1; i < wakes.size(); ++i) {
            const Wake one = wakes[i];
            size_t at = std::min(i, size_t(kMost));
            if (i >= size_t(kMost) && !(force(one) > force(wakes[at - 1]))) continue;
            for (; at > 0 && force(one) > force(wakes[at - 1]); --at) if (at < size_t(kMost)) wakes[at] = wakes[at - 1];
            wakes[at] = one;
        }
        wakes.resize(kMost);
    }
    if (!use.pushBodies || cd <= 0) return;
    if (bodyWind.size() < w.bodies.size()) bodyWind.resize(w.bodies.size());
    const bool windy = lengthSq(ambientWind) > 0;
    // Where the grid has moving air, and the fastest the wind can be anywhere (30^0.14.. of the profile, all five gusts at once):
    // what is too heavy for that is passed over before anything is computed.
    DVec3 lo{1e30, 1e30, 1e30}, hi{-1e30, -1e30, -1e30};
    for (int i : active) {
        const DVec3 o = origin(at(i));
        const double s = 9 * double(h);
        lo = {std::min(lo.x, o.x - double(h)), std::min(lo.y, o.y - double(h)), std::min(lo.z, o.z - double(h))};
        hi = {std::max(hi.x, o.x + s), std::max(hi.y, o.y + s), std::max(hi.z, o.z + s)};
    }
    const float wind = length(ambientWind), gale = wind > 0 ? wind * (1 + 2 * maxf(use.gust, 0)) * (use.windProfile > 0 ? det::pow(30, minf(use.windProfile, 1)) : 1.0f) : 0;
    const auto tooHeavy = [&](const Body& b, float speed2) { return 0.6f * ambientRho * cd * 1.5f * kPi * b.outer * b.outer * speed2 * b.invMass < 0.02f; };
    auto force = [&](int slot, Vec3& turn) {
        Body& b = w.bodies[size_t(slot)];
        turn = {};
        if (b.type != BodyType::Dynamic || !(b.invMass > 0) || b.shape < 0) return Vec3{};
        const bool own = b.ownDrag >= 0;
        const double r = double(b.outer) + double(h);
        const bool grid = !own && b.x.x > lo.x - r && b.x.y > lo.y - r && b.x.z > lo.z - r && b.x.x < hi.x + r && b.x.y < hi.y + r && b.x.z < hi.z + r;
        if (!own && !grid && wakes.empty()) {
            const float most = gale + length(b.v) + length(b.w) * b.outer;
            if (tooHeavy(b, most * most)) return Vec3{};
        }
        float share = 0, rho = 0;
        // the air next to the body, not the air it carries along
        Vec3 air, push;
        int seen = 0;
        // Not for a body with its own drag: the cells around it are the air it stirs itself, and their pressure
        // would be a second drag (0.30 -> 0.45 m/s lost per second at 25 m/s). It takes the wind of the open world.
        if (grid) {
            const Vec3 ax[3] = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
            Aabb box;
            for (int i = b.shape; i >= 0; i = w.shapes[size_t(i)].next) box = unite(box, shapeBox(w.shapes[size_t(i)], b));
            const Vec3 half = (box.hi - box.lo) * 0.5f, m = center(box);
            for (int a = 0; a < 3; ++a) {
                float P[2] = {0, 0};
                for (int k = 0; k < 2; ++k) {
                    const DVec3 p = moved(DVec3{m}, ax[a] * ((k ? 1.0f : -1.0f) * (get(half, a) + 0.75f * h)));
                    int cell = 0;
                    const int i = findAir(p, cell);
                    if (i < 0 || !openCell(at(i), cell)) continue;
                    const AirSample s = sample(p);
                    air += s.velocity;
                    rho += s.density;
                    P[k] = s.overpressure;
                    ++seen;
                }
                if (P[0] != P[1] && blasts.empty()) {
                    float area = 0;
                    for (int i = b.shape; i >= 0; i = w.shapes[size_t(i)].next) area += facing(w.shapes[size_t(i)], b, ax[a]);
                    push += ax[a] * ((P[0] - P[1]) * area);
                }
            }
        }
        if (seen > 0) { air = air * (1.0f / float(seen)); rho /= float(seen); }
        else {
            // its own slipstream starts behind it and does not count; shelter is looked up now and then
            float calm = 1;
            const int id = w.bodyId(slot);
            if (windy) {
                BodyWind& c = bodyWind[size_t(slot)];
                if (c.body != id || (calls + uint64_t(slot)) % 8 == 0) { c.body = id; c.shelter = shelter(b.x, world, id); }
                calm = c.shelter;
            }
            air = freeWind(b.x, id, &share, calm);
            rho = ambientRho;
        }
        // A body with its own drag gets the air instead of a second drag. Asleep it does not look, so the
        // drag stays here to tell whether the wind wakes it.
        if (own) {
            if (b.awake >= 0) { b.air = finite(air) ? air : Vec3{}; b.airShare = share; return Vec3{}; }
            const float speed = length(air), k = 0.5f * ambientRho * b.ownDrag * speed;
            push = air * minf(k, 1 / (dt * b.invMass));
        } else {
            const float most = length(air - b.v) + length(b.w) * b.outer;
            if (!tooHeavy(b, most * most)) {
                Vec3 f;
                airOnShapes(world, b, air, rho, dt, f, turn);
                push += f;
            }
        }
        if (seen > 0) { push = push * pace; turn = turn * pace; }  // in slow motion it lasts longer
        if (finite(push) && finite(turn)) return push;
        turn = {};
        return Vec3{};
    };
    Vec3 turn;
    for (int slot : w.awakeBodies) {   // does not keep a resting body awake
        const Vec3 f = force(slot, turn);
        Body& b = w.bodies[size_t(slot)];
        b.force += f; b.torque += turn;
    }
    if (!windy && active.empty()) return;
    // a few of the sleeping ones per step: a gale wakes them
    const size_t count = w.bodies.size(), look = std::min(count, std::max<size_t>(16, count / 32));
    const float weight = 0.3f * length(world.params.gravity);
    for (size_t k = 0; k < look; ++k) {
        sleeperTurn = sleeperTurn + 1 < count ? sleeperTurn + 1 : 0;
        const Body& b = w.bodies[sleeperTurn];
        if (!b.alive || b.awake >= 0 || b.type != BodyType::Dynamic) continue;
        if (length(force(int(sleeperTurn), turn)) > weight * b.mass) w.wakeBody(int(sleeperTurn));
    }
}

// ---------------------------------------------------------------- bodies carry the air

void Environment::Data::bodiesToAir(World& world, float dt) {
    if (use.solidsFromWorld) {
        for (int i : active) if (!at(i).read) readWorld(at(i), world);
        rebuildLists();
    }
    swept = 0;
    if (!use.bodiesDragAir) return;
    const World::Data& w = world.data();
    std::vector<int>& found = scratch2;
    // A wall faster than sound drives a shock, which this air does not know: it is taken along at the speed of sound.
    const float hh = h, sound = std::sqrt(1.4f * ambientP / ambientRho);
    for (int index : active) {
        Brick& b = at(index);
        const DVec3 o = origin(b);
        const Vec3 lo = toVec3(o) - Vec3{hh, hh, hh}, hi = toVec3(o) + Vec3{9 * hh, 9 * hh, 9 * hh};
        found.clear();
        auto see = [&](int i) {
            const Shape& s = w.shapes[size_t(i)];
            if (!s.sensor && s.c.type <= ShapeType::Hull && w.bodies[size_t(s.body)].type != BodyType::Static) found.push_back(i);
        };
        w.moving.query({lo, hi}, see);
        w.still.query({lo, hi}, see);
        std::sort(found.begin(), found.end());
        if (!found.empty()) b.stirred = true;
        for (int i : found) {
            const Shape& s = w.shapes[size_t(i)];
            const Body& k = w.bodies[size_t(s.body)];
            const Aabb box = shapeBox(s, k);
            int a[3], e[3];
            for (int d = 0; d < 3; ++d) {
                const float from = get(toVec3(o), d);
                a[d] = std::max(0, int(std::floor((get(box.lo, d) - from) / hh)));
                e[d] = std::min(7, int(std::floor((get(box.hi, d) - from) / hh)) + 1);
            }
            const Vec3 size = box.hi - box.lo;
            const bool small = minf(size.x, minf(size.y, size.z)) < 1.5f * hh;
            const float share = small ? minf(1, size.x * size.y * size.z / (hh * hh * hh)) * minf(1, 10 * dt) : 1.0f;
            for (int axis = 0; axis < 3; ++axis) {
                float* v = cur(b, kU + axis);
                const float* open = b.cur[kOpenX + axis] >= 0 ? cur(b, kOpenX + axis) : nullptr;
                const Vec3 back = {axis == 0 ? -0.5f * hh : 0, axis == 1 ? -0.5f * hh : 0, axis == 2 ? -0.5f * hh : 0};
                for (int z = a[2]; z <= e[2]; ++z)
                    for (int y = a[1]; y <= e[1]; ++y)
                        for (int x = a[0]; x <= e[0]; ++x) {
                            const int c = cellOf(x, y, z);
                            if (open && !(open[c] > 0)) continue;
                            const DVec3 p = moved(centre(b, c), back);
                            if (!small && !inside(s, k, p)) continue;
                            // the velocity of the nearest place of the body: beyond its surface nothing turns with it
                            Vec3 at = between(k.x, p);
                            if (small) {
                                const Vec3 c0 = toVec3(k.x);
                                at = vmax(box.lo - c0, vmin(box.hi - c0, at));
                            }
                            Vec3 wall = k.v + cross(k.w, at);
                            const float fast = length(wall);
                            if (!(fast <= sound)) wall = fast < 1e18f ? wall * (sound / fast) : Vec3{};
                            swept = maxf(swept, minf(fast, sound));
                            v[c] += (get(wall, axis) - v[c]) * share;
                        }
            }
        }
    }
}

// ---------------------------------------------------------------- explosions

void Environment::explode(const DVec3& p, double joules) {
    Data& d = *d_;
    d.params = &params;
    if (!goodPoint(p) || !(joules > 0) || !std::isfinite(joules)) return;
    Blast b;
    b.p = p;
    b.joules = joules;
    b.mass = float(joules / 4.6e6);
    d.blasts.push_back(b);
    // a fire ball about 2000 K hotter than the air
    const double hot = double(d.ambientRho) * 718.0 * 2000.0;
    const float volume = float(joules / hot);
    // (most: what does not fit into the bricks there are is lost; else they would get the whole of a big one)
    d.addHeat(p, det::cbrt(volume * 0.75f / kPi), joules, 2.5 * hot);
}

void Environment::Data::moveBlasts(World* world, float dt) {
    size_t kept = 0;
    const float sound = std::sqrt(1.4f * ambientP / ambientRho);
    for (size_t n = 0; n < blasts.size(); ++n) {
        Blast b = blasts[n];
        const float W3 = det::cbrt(b.mass), r0 = b.radius;
        if (b.time == 0) push(EnvEvent::Boom, b.p, blastPressure(W3, maxf(1, W3)), float(b.joules), 0);
        b.radius = advanceBlastFront(b.radius, W3, dt, ambientP, sound);
        b.time += dt;
        const float r1 = b.radius;
        if (world) {
            World::Data& w = world->data();
            std::vector<int>& found = scratch2;
            found.clear();
            const Vec3 c = toVec3(b.p), e{r1, r1, r1};
            auto see = [&](int i) {
                const Shape& s = w.shapes[size_t(i)];
                // a shape that touches nothing (ballast) is not there for the blast either, as in World::explode
                if (!s.sensor && s.filter.category && s.filter.mask && s.c.type <= ShapeType::Hull && w.bodies[size_t(s.body)].type == BodyType::Dynamic) found.push_back(i);
            };
            w.moving.query({c - e, c + e}, see);
            w.still.query({c - e, c + e}, see);
            std::sort(found.begin(), found.end());
            for (int i : found) {
                const Shape& s = w.shapes[size_t(i)];
                const Body& k = w.bodies[size_t(s.body)];
                float dist = 0;
                Vec3 to;
                if (!nearestPoint(s, k, b.p, r1, dist, to) || dist >= r1 || (dist < r0 || (r0 > 0 && dist == 0))) continue;
                Vec3 dir = dist > 1e-4f ? to * (1 / dist) : normalize(between(b.p, k.x));
                if (lengthSq(dir) == 0) dir = {0, 1, 0};
                const int id = w.bodyId(s.body);
                QueryFilter f;
                f.ignoreBody = id;
                const bool hidden = dist > 0.01f && world->raycast(b.p, to * 0.999f, f).hit;
                // 200 W^(2/3) / R; right at the charge no more than at 0.3 m kg^(-1/3)
                const float impulse = 200 * W3 * W3 / maxf(dist, 0.3f * W3) * facing(s, k, dir) * (hidden ? 0.2f : 1.0f);
                // The air behind the front goes at 5 p c / (7 P sqrt(1 + 6 p / (7 P))) (Rankine-Hugoniot, G. F. Kinney, K. J. Graham,
                // Explosive Shocks in Air, 1985): a sheet of paper gets no faster than the air that blows it away.
                const float over = blastPressure(W3, maxf(dist, 0.3f * W3)) / ambientP, blow = 0.714286f * over * sound / std::sqrt(1 + 0.857143f * over);
                if (impulse * k.invMass > 0.02f) world->applyImpulse(id, dir * minf(impulse, blow * k.mass), moved(b.p, to));
            }
        }
        if (blastPressure(W3, b.radius) > 2000 && b.time < 1) blasts[kept++] = b;
    }
    blasts.resize(kept);
}

// ---------------------------------------------------------------- heat of bodies

void Environment::Data::measureBody(BodyHeat& b, const World& world) const {
    const World::Data& w = world.data();
    const Body* k = w.get(b.body);
    if (!k) return;
    float area = 0, volume = 0;
    for (int i = k->shape; i >= 0; i = w.shapes[size_t(i)].next) {
        const Shape& s = w.shapes[size_t(i)];
        const Vec3 l = s.c.half;
        const float r = s.c.radius;
        switch (s.c.type) {
            case ShapeType::Sphere: area += 4 * kPi * r * r; volume += 4.0f / 3.0f * kPi * r * r * r; break;
            case ShapeType::Box: area += 8 * (l.x * l.y + l.y * l.z + l.z * l.x); volume += 8 * l.x * l.y * l.z; break;
            case ShapeType::Capsule: area += 4 * kPi * r * (r + l.y); volume += kPi * r * r * (4.0f / 3.0f * r + 2 * l.y); break;
            case ShapeType::Hull: {
                const Hull& q = *s.hull;
                for (int f = 0; f < q.faceCount(); ++f) {
                    Vec3 sum;
                    const int from = q.faceStart[size_t(f)], to = q.faceStart[size_t(f) + 1];
                    const Vec3 v0 = q.verts[q.faceVerts[size_t(from)]];
                    for (int j = from + 1; j + 1 < to; ++j) sum += cross(q.verts[q.faceVerts[size_t(j)]] - v0, q.verts[q.faceVerts[size_t(j) + 1]] - v0);
                    area += 0.5f * length(sum);
                }
                volume += q.volume;
                break;
            }
            default: break;
        }
    }
    b.area = area;
    b.volume = b.thickness > 0 ? minf(volume, area * b.thickness) : volume;
}

void Environment::Data::warmBodies(float tickDt, World* world) {
    if (!world || bodyHeat.empty()) return;
    const World::Data& w = world->data();
    const int turn = heatTurn % heatSplit;
    size_t kept = 0;
    for (size_t n = 0; n < bodyHeat.size(); ++n) {
        BodyHeat& b = bodyHeat[n];
        const Body* k = w.get(b.body);
        if (!k) { enterBody(b, -1); continue; }  // the body is gone, its matter with it
        if (b.volume <= 0) { measureBody(b, *world); if (b.volume > 0) enterBody(b, 1); }
        if (int(n % size_t(heatSplit)) == turn && b.volume > 0) {
            const Material& m = materials[b.mat];
            const float dt = float(clock + double(tickDt) - b.done);
            b.done = clock + double(tickDt);
            Aabb box;
            for (int i = k->shape; i >= 0; i = w.shapes[size_t(i)].next) box = unite(box, shapeBox(w.shapes[size_t(i)], *k));
            const Vec3 half = (box.hi - box.lo) * 0.5f, mid = center(box);
            Exit exits[kMostExits];
            int count = 0;
            const double sides = 8 * double(half.x * half.y + half.y * half.z + half.z * half.x);
            for (int d = 0; d < 6; ++d) {
                // a big side touches several cells: up to 3 x 3 places on it
                const int a = d >> 1, u = (a + 1) % 3, v = (a + 2) % 3;
                const float hu = get(half, u), hv = get(half, v);
                const int nu = std::clamp(int(std::ceil(2 * hu / h - 0.1f)), 1, 3), nv = std::clamp(int(std::ceil(2 * hv / h - 0.1f)), 1, 3);
                Vec3 normal;
                put(normal, a, d & 1 ? 1.0f : -1.0f);
                const float out = get(half, a);
                for (int k = 0; k < nu * nv; ++k) {
                    Vec3 place = normal * out;
                    put(place, u, hu * (float(2 * (k % nu) + 1) / float(nu) - 1));
                    put(place, v, hv * (float(2 * (k / nu) + 1) / float(nv) - 1));
                    const DVec3 p = moved(DVec3{mid}, place + normal * (0.5f * h));
                    int64_t q[3];
                    if (!locate(p, q)) continue;
                    if (b.T > ambientT + 60 || b.burning) wakeAir(int(q[0] >> 3), int(q[1] >> 3), int(q[2] >> 3), world);
                    int cell = 0;
                    const int i = findAny(p, cell);
                    if (i >= 0 && !openCell(at(i), cell)) continue;  // lies on something
                    exits[count].brick = i;
                    exits[count].cell = cell;
                    exits[count].normal = normal;
                    exits[count].share = sides > 0 ? 4 * double(hu) * double(hv) / sides / (nu * nv) : 1.0 / (6 * nu * nv);
                    exits[count++].at = moved(DVec3{mid}, place);
                }
            }
            if (count > 0) {
                Lump l;
                l.m = &m;
                l.amount = b.amount.data();
                const double depth = double(b.volume) / double(b.area), share = skinShare(m.skinDepth, float(depth));
                l.H = b.skin; l.wet = b.wet;
                l.seed = (ticks * 0xD1342543DE82EF95ULL) ^ (uint64_t(uint32_t(b.body)) << 32) ^ 0x5bd1e995u;
                l.depth = float(depth * share);
                l.whole = double(b.volume) / cellVolume();
                l.scale = l.whole * share;
                soak(l, b.H, depth, dt);
                l.T = float(solidTemperature(m, l.H));
                const double was = l.H;
                react(l, exits, count, double(b.area) / (double(b.volume) * share), dt);
                b.H += (l.H - was) * share;
                l.H += regress(l, b.H);
                const bool melted = m.latent > 0 && b.H >= m.h1;
                if (melted && !b.melted) push(EnvEvent::BodyMelted, k->x, 0, 0, b.mat, b.body);
                b.melted = melted;
                b.skin = l.H; b.T = l.T; b.wet = l.wet;
                const bool burns = l.burned > 0 || (l.gasMade > 0 && l.T > 570);
                if (burns && !b.burning && !b.burnedOut) push(EnvEvent::BodyIgnited, k->x, l.T, 0, b.mat, b.body);
                b.burning = burns;
                if (m.fuel > 0 && !b.burnedOut) {
                    double left = 0;
                    for (size_t j = 0; j < b.amount.size(); ++j) if (m.isFuel[j]) left += b.amount[j] * chem.substance(m.parts[j]).molarMass * 1e-3;
                    if (left < 0.03 * m.fuel) { b.burnedOut = true; b.burning = false; push(EnvEvent::BodyBurnedOut, k->x, 0, 0, b.mat, b.body); }
                }
            }
        }
        if (kept != n) bodyHeat[kept] = std::move(bodyHeat[n]);
        ++kept;
    }
    bodyHeat.resize(kept);
    rebuildLists();
}

}  // namespace d3::phys::dim3
