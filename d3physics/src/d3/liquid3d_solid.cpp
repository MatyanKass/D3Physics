// D3 Physics 3D, Liquid: the ground and the bodies.
//
// A face of the grid stands for the cube of one cell around it. The share of that cube which is solid closes the face.
// With these shares the push of still water on a body is the weight of the water it displaces, exactly as far as the
// shares add up to its volume (Batty, Bertails & Bridson 2007).
#include <algorithm>
#include <cmath>

#include "liquid3d_impl.h"
#include "world_impl.h"

namespace d3::phys::dim3 {

using namespace liq;

namespace {

// Distance to a convex shape in cells, positive outside, and its direction.

}  // namespace

// What has a volume, and touches anything at all: blocks that only carry mass do not.
bool liq::isWall(const Shape& s) { return !s.sensor && !s.concave() && s.c.type != ShapeType::Plane && (s.filter.category | s.filter.mask) != 0; }

float liq::distanceTo(const Hull1& s, Vec3 at, float h, Vec3& n) {
    const Vec3 l = tmul(s.R, at - s.p);
    Vec3 m;
    float d;
    if (s.type == ShapeType::Box) {
        const Vec3 a = vabs(l) - s.half;
        const Vec3 o = vmax(a, Vec3{});
        const float out2 = lengthSq(o);
        if (out2 > 0) {
            d = std::sqrt(out2);
            m = o * (1.0f / d);
        } else if (a.x >= a.y && a.x >= a.z) { d = a.x; m = {1, 0, 0}; }
        else if (a.y >= a.z) { d = a.y; m = {0, 1, 0}; }
        else { d = a.z; m = {0, 0, 1}; }
        if (l.x < 0) m.x = -m.x;
        if (l.y < 0) m.y = -m.y;
        if (l.z < 0) m.z = -m.z;
    } else if (s.type == ShapeType::Hull) {
        d = -1e30f;
        const Vec3 metres = l * h;
        for (int f = 0; f < s.faces; ++f) {
            const float e = dot(s.normals[f], metres) - s.offsets[f];
            if (e > d) { d = e; m = s.normals[f]; }
        }
        d /= h;
    } else {
        Vec3 o = l;
        if (s.type == ShapeType::Capsule) o.y -= clampf(o.y, -s.half.y, s.half.y);
        const float len = length(o);
        m = len > 1e-6f ? o * (1.0f / len) : Vec3{0, 1, 0};
        d = len - s.radius;
    }
    n = mul(s.R, m);
    return d;
}

namespace {

// Share of the unit cube that a wall at distance d with normal n fills; exact for walls along the grid.
inline float shareOf(float d, Vec3 n) {
    return clampf(0.5f - d / (std::fabs(n.x) + std::fabs(n.y) + std::fabs(n.z)), 0.0f, 1.0f);
}

// The same for a thin wall, which shareOf() would take for a half space: as much of its thickness as lies in the cube of
// one cell around `at`, times the part inside of its outline. Exact for walls along the grid.
float thinShare(const Hull1& u, const Thin& t, Vec3 at, float h) {
    const Vec3 n = mul(u.R, t.n);
    const float s = dot(n, at - u.p) - t.mid / h, half = t.half / h, wide = std::fabs(n.x) + std::fabs(n.y) + std::fabs(n.z);
    float share = clampf((minf(0.5f * wide, half - s) - maxf(-0.5f * wide, -half - s)) / wide, 0.0f, 1.0f);
    if (share <= 0) return 0;
    const Vec3 l = tmul(u.R, at - n * s - u.p);        // the nearest place on the middle surface, axes of the shape, cells
    auto edge = [&](Vec3 m, float off) {               // dot(m, x) <= off is inside
        const float across = dot(m, t.n);
        if (std::fabs(across) >= 0.7f) return;         // one of the two large faces
        const Vec3 g = mul(u.R, m - t.n * across);
        const float d = dot(m, l) - off, slant = std::fabs(g.x) + std::fabs(g.y) + std::fabs(g.z);
        share *= clampf(0.5f - d / slant, 0.0f, 1.0f);
    };
    if (u.type == ShapeType::Hull) for (int f = 0; f < u.faces; ++f) edge(u.normals[f], u.offsets[f] / h);
    else for (int k = 0; k < 3; ++k) { Vec3 m{}; setAt(m, k, 1.0f); edge(m, get(u.half, k)); edge(-m, get(u.half, k)); }
    return share;
}

}  // namespace

// Boxes at rest: the share they fill of a cell and of the cube about a face, by 4 x 4 x 4 points, and the distance to the nearest.
void Liquid::Data::bakeBoxes() {
    struct B { Vec3 lo, hi; };
    std::vector<B> all;
    for (const LiquidBox& b : boxes) all.push_back({toGrid(b.lo), toGrid(b.hi)});
    const auto free = [&](float x, float y, float z) {   // of the unit cube with this low corner
        int out = 0;
        for (int q = 0; q < 64; ++q) {
            const float a = x + (float(q & 3) + 0.5f) * 0.25f, b = y + (float(q >> 2 & 3) + 0.5f) * 0.25f, c = z + (float(q >> 4) + 0.5f) * 0.25f;
            bool in = false;
            for (const B& s : all) in |= a > s.lo.x && a < s.hi.x && b > s.lo.y && b < s.hi.y && c > s.lo.z && c < s.hi.z;
            out += !in;
        }
        return float(out) / 64;
    };
    for (int k = 0; k < sz; ++k) for (int j = 0; j < sy; ++j) for (int i = 0; i < sx; ++i) {
        const size_t c = size_t(at(i, j, k));
        const float x = float(i), y = float(j), z = float(k);
        float d = 1e6f;
        for (const B& s : all) {
            const Vec3 p{x + 0.5f, y + 0.5f, z + 0.5f}, q = vmax(s.lo - p, p - s.hi), o = vmax(q, Vec3{});
            d = minf(d, length(o) + minf(maxf(q.x, maxf(q.y, q.z)), 0.0f));
        }
        if (d < wall[c]) wall[c] = d;
        if (d > 2.0f) continue;
        roomStatic[c] = minf(roomStatic[c], free(x, y, z));
        openStatic[0][c] = minf(openStatic[0][c], free(x - 0.5f, y, z));
        openStatic[1][c] = minf(openStatic[1][c], free(x, y - 0.5f, z));
        openStatic[2][c] = minf(openStatic[2][c], free(x, y, z - 0.5f));
        units[c] = uint8_t(int(roomStatic[c] * 8.0f + 0.5f));
        if (wall[c] < 1.8f) nearby[c] = 1;
    }
}

void Liquid::Data::bakeGround() {
    const float edge = float(kPad);
    std::vector<float> hy(size_t(2 * sx + 1) * size_t(2 * sz + 1), -1e6f);  // heights every half cell, in cells of the grid
    const int wide = 2 * sx + 1;
    if (groundFn)
        for (int k = 0; k <= 2 * sz; ++k)
            for (int i = 0; i < wide; ++i) {
                const DVec3 w = toWorld(0.5f * float(i), 0, 0.5f * float(k));
                hy[size_t(i + wide * k)] = float((groundFn(w.x, w.z) - desc.origin.y) / double(h)) + edge;
            }
    // The surface at half cell indices (i, k). Only the distance to it depends on the height.
    struct Slope { float y, l, sum; };
    auto slope = [&](int i, int k) {
        const int i0 = std::max(i - 1, 0), i1 = std::min(i + 1, 2 * sx), k0 = std::max(k - 1, 0), k1 = std::min(k + 1, 2 * sz);
        const float gx = (hy[size_t(i1 + wide * k)] - hy[size_t(i0 + wide * k)]) / (0.5f * float(i1 - i0));
        const float gz = (hy[size_t(i + wide * k1)] - hy[size_t(i + wide * k0)]) / (0.5f * float(k1 - k0));
        const float l = 1.0f / std::sqrt(1 + gx * gx + gz * gz);
        return Slope{hy[size_t(i + wide * k)], l, std::fabs(-gx * l) + std::fabs(l) + std::fabs(-gz * l)};
    };
    auto far = [](const Slope& s, float y) { return (y - s.y) * s.l; };
    auto closed = [&](const Slope& s, float y) { return clampf(0.5f - far(s, y) / s.sum, 0.0f, 1.0f); };  // shareOf()
    jobs->chunks(sz, 4, [&](int, int first, int last, int) {
        std::vector<Slope> slopes(size_t(sx) * 3);
        for (int k = first; k < last; ++k) {
            const bool inZ = k >= kPad && k < kPad + nz;
            for (int i = 0; i < sx; ++i) {
                Slope* s = &slopes[size_t(i) * 3];
                s[0] = slope(2 * i + 1, 2 * k + 1); s[1] = slope(2 * i, 2 * k + 1); s[2] = slope(2 * i + 1, 2 * k);
            }
            for (int j = 0; j < sy; ++j)
                for (int i = 0; i < sx; ++i) {
                    const Slope* s = &slopes[size_t(i) * 3];
                    const size_t c = size_t(at(i, j, k));
                    const bool inX = i >= kPad && i < kPad + nx;
                    const float d = far(s[0], float(j) + 0.5f);
                    roomStatic[c] = inX && inZ && j >= kPad ? 1.0f - clampf(0.5f - d / s[0].sum, 0.0f, 1.0f) : 0.0f;
                    wall[c] = d;
                    units[c] = uint8_t(int(roomStatic[c] * 8.0f + 0.5f));
                    nearby[c] = d < 1.8f ? 1 : 0;
                    openStatic[0][c] = inZ && j >= kPad && i > kPad - rim.on && i < kPad + nx + rim.on ? 1.0f - closed(s[1], float(j) + 0.5f) : 0.0f;
                    openStatic[1][c] = inX && inZ && j > kPad ? 1.0f - closed(s[0], float(j)) : 0.0f;
                    openStatic[2][c] = inX && j >= kPad && k > kPad - rim.on && k < kPad + nz + rim.on ? 1.0f - closed(s[2], float(j) + 0.5f) : 0.0f;
                }
        }
    }, "ground of the liquid");
    if (!boxes.empty()) bakeBoxes();
    room = roomStatic;
    for (int a = 0; a < 3; ++a) open[a] = openStatic[a];
    const int all[6] = {1, 1, 1, sx - 2, sy - 2, sz - 2};
    convolveRoom(all);
    fullStatic = full;
}

// What the weights of particles that fill all open room add up to, seen from the middle of a cell.
void Liquid::Data::convolveRoom(const int* b) {
    const float w0 = 2.0f / 3.0f, w1 = 1.0f / 6.0f;
    const int sxy = sx * sy;
    jobs->chunks(b[5] - b[2] + 1, 4, [&](int, int k0, int k1, int) {
        for (int k = b[2] + k0; k < b[2] + k1; ++k)
            for (int j = b[1]; j <= b[4]; ++j)
                for (int i = b[0]; i <= b[3]; ++i) {
                    const int c = at(i, j, k);
                    float s = 0;
                    for (int dk = -1; dk <= 1; ++dk) {
                        float t = 0;
                        for (int dj = -1; dj <= 1; ++dj) {
                            const float* r = &room[size_t(c + dj * sx + dk * sxy)];
                            t += (dj ? w1 : w0) * (w0 * r[0] + w1 * (r[-1] + r[1]));
                        }
                        s += (dk ? w1 : w0) * t;
                    }
                    full[size_t(c)] = s;
                }
    }, "liquid solid.convolveRoom");
}

void Liquid::Data::gather(World* world) {
    swimmers.clear();
    sweeps = false;
    if (!world) return;
    World::Data& wd = world->data();
    for (size_t slot = 0; slot < wd.bodies.size(); ++slot) {
        const Body& b = wd.bodies[slot];
        if (!b.alive || b.shape < 0) continue;
        Swimmer s;
        s.slot = int32_t(slot);
        s.id = makeId(int(slot), b.gen);
        s.q = b.q;
        s.x = toGrid(b.x);
        const float reach = b.outer / h + 1.0f;
        if (!(s.x.x + reach > 0 && s.x.y + reach > 0 && s.x.z + reach > 0 && s.x.x - reach < float(sx) && s.x.y - reach < float(sy) && s.x.z - reach < float(sz))) continue;
        bool any = false;
        for (int32_t i = b.shape; i >= 0; i = wd.shapes[size_t(i)].next) {
            const Shape& sh = wd.shapes[size_t(i)];
            any = any || isWall(sh);
        }
        if (!any) continue;
        s.v = b.v; s.w = b.w;
        s.mass = b.mass;
        s.moves = b.type == BodyType::Dynamic && b.awake >= 0 && b.invMass > 0;
        if (s.moves) {
            s.invMass = b.invMass;
            const Mat3 R = toMat3(b.q);
            Sym3 I{};
            I.xx = b.invI.x; I.yy = b.invI.y; I.zz = b.invI.z;
            s.invI = rotated(I, R);
            // what else pulls: gravity, the user, and what it leaned on in the last step
            const BodyForces f = world->forces(s.id);
            s.force = world->params.gravity * b.gravityScale + (b.force + f.contact + f.joint) * b.invMass;  // m/s^2 for now
            s.torque = mul(s.invI, b.torque + f.contactTorque + f.jointTorque);
        } else if (b.type != BodyType::Kinematic) s.v = s.w = Vec3{};
        swimmers.push_back(s);
    }
    stats.bodies = int(swimmers.size());
    findThin(world);
}

void Liquid::Data::pose(World* world) {
    hulls.clear();
    if (!world) return;
    World::Data& wd = world->data();
    for (Swimmer& s : swimmers) {
        const Body& b = wd.bodies[size_t(s.slot)];
        s.hull0 = int32_t(hulls.size());
        Vec3 lo{1e9f, 1e9f, 1e9f}, hi{-1e9f, -1e9f, -1e9f};
        for (int32_t i = b.shape; i >= 0; i = wd.shapes[size_t(i)].next) {
            const Shape& sh = wd.shapes[size_t(i)];
            if (!isWall(sh)) continue;
            Hull1 u;
            u.type = sh.c.type;
            u.p = s.x + rotate(s.q, sh.local.p) * (1.0f / h);
            u.R = toMat3(s.q * sh.local.q);
            u.p0 = sh.local.p * (1.0f / h);
            u.R0 = toMat3(sh.local.q);
            u.half = sh.c.half * (1.0f / h);
            u.radius = sh.c.radius / h;
            Vec3 mid = u.p, e;
            if (u.type == ShapeType::Hull) {
                const HullView v = viewOf(*sh.hull);
                u.normals = v.normals; u.offsets = v.offsets; u.faces = v.faceCount;
                const Aabb& hb = sh.hull->bounds;
                const Vec3 half = (hb.hi - hb.lo) * (0.5f / h);
                mid = u.p + mul(u.R, center(hb)) * (1.0f / h);
                e = vabs(u.R.cx) * half.x + vabs(u.R.cy) * half.y + vabs(u.R.cz) * half.z;
            } else {
                const Vec3 half = u.type == ShapeType::Sphere ? Vec3{} : (u.type == ShapeType::Capsule ? Vec3{0, u.half.y, 0} : u.half);
                const float r = u.type == ShapeType::Box ? 0.0f : u.radius;
                e = vabs(u.R.cx) * half.x + vabs(u.R.cy) * half.y + vabs(u.R.cz) * half.z + Vec3{r, r, r};
            }
            u.lo = mid - e; u.hi = mid + e;
            {
                Vec3 half = u.half, mid0 = u.p0;
                if (u.type == ShapeType::Hull) { const Aabb& hb = sh.hull->bounds; half = (hb.hi - hb.lo) * (0.5f / h); mid0 += mul(u.R0, center(hb)) * (1.0f / h); }
                else if (u.type == ShapeType::Sphere) half = Vec3{};
                else if (u.type == ShapeType::Capsule) half = {0, half.y, 0};
                const float r = u.type == ShapeType::Box || u.type == ShapeType::Hull ? 0.01f : u.radius + 0.01f;
                const Vec3 e0 = vabs(u.R0.cx) * half.x + vabs(u.R0.cy) * half.y + vabs(u.R0.cz) * half.z + Vec3{r, r, r};
                u.lo0 = mid0 - e0; u.hi0 = mid0 + e0;
            }
            lo = vmin(lo, u.lo); hi = vmax(hi, u.hi);
            hulls.push_back(u);
        }
        for (const Lid& l : lids) {
            if (l.body != s.id) continue;
            Hull1 u;
            u.type = l.hull ? ShapeType::Hull : ShapeType::Box;
            u.p = s.x + rotate(s.q, l.at) * (1.0f / h);
            u.R = toMat3(s.q * l.turn);
            u.p0 = l.at * (1.0f / h);
            u.R0 = toMat3(l.turn);
            u.half = l.half * (1.0f / h);
            if (l.hull) { const HullView v = viewOf(*l.hull); u.normals = v.normals; u.offsets = v.offsets; u.faces = v.faceCount; }
            const Vec3 e = vabs(u.R.cx) * u.half.x + vabs(u.R.cy) * u.half.y + vabs(u.R.cz) * u.half.z;
            u.lo = u.p - e; u.hi = u.p + e;
            const Vec3 e0 = vabs(u.R0.cx) * u.half.x + vabs(u.R0.cy) * u.half.y + vabs(u.R0.cz) * u.half.z + Vec3{0.01f, 0.01f, 0.01f};
            u.lo0 = u.p0 - e0; u.hi0 = u.p0 + e0;
            lo = vmin(lo, u.lo); hi = vmax(hi, u.hi);
            hulls.push_back(u);
        }
        s.hull1 = int32_t(hulls.size());
        for (int a = 0; a < 3; ++a) { s.reach1[a] = get(lo, a); s.reach1[a + 3] = get(hi, a); }
        const int size[3] = {sx, sy, sz};
        for (int a = 0; a < 3; ++a) {
            s.box[a] = int(clampf(std::floor(get(lo, a)) - 1.0f, 1.0f, float(size[a] - 2)));
            s.box[a + 3] = int(clampf(std::floor(get(hi, a)) + 2.0f, 1.0f, float(size[a] - 2)));
        }
    }
}

void Liquid::Data::cutCells() {
    // undo the last cuts
    for (const Swimmer& s : before)
        for (int k = std::max(1, s.box[2] - 1); k <= std::min(sz - 2, s.box[5] + 1); ++k)
            for (int j = std::max(1, s.box[1] - 1); j <= std::min(sy - 2, s.box[4] + 1); ++j) {
                const int i0 = std::max(1, s.box[0] - 1), n = std::min(sx - 2, s.box[3] + 1) - i0 + 1, c = at(i0, j, k);
                for (int a = 0; a < 3; ++a) std::copy_n(&openStatic[a][size_t(c)], n, &open[a][size_t(c)]);
                std::copy_n(&roomStatic[size_t(c)], n, &room[size_t(c)]);
                std::copy_n(&fullStatic[size_t(c)], n, &full[size_t(c)]);
                for (int i = 0; i < n; ++i) nearby[size_t(c + i)] &= uint8_t(1);
                if (s.thin) for (auto& v : shut) std::fill_n(&v[size_t(c)], n, uint8_t(0));
            }
    makePlates();
    skin.clear();
    const Vec3 off[4] = {{0, 0.5f, 0.5f}, {0.5f, 0, 0.5f}, {0.5f, 0.5f, 0}, {0.5f, 0.5f, 0.5f}};
    for (Swimmer& s : swimmers) {
        s.face0 = int32_t(skin.size());
        const int layers = s.box[5] - s.box[2] + 1;
        if (skinParts.size() < size_t((layers + 1) / 2)) skinParts.resize(size_t((layers + 1) / 2));
        jobs->chunks(layers, 2, [&](int part2, int k0, int k1, int) {
            std::vector<SkinFace>& mine = skinParts[size_t(part2)];
            mine.clear();
            const size_t need = size_t(s.box[3] - s.box[0] + 1) * size_t(s.box[4] - s.box[1] + 1) * 6;
            if (mine.capacity() < need) mine.reserve(2 * need);  // it turns and grows: not every step anew
            constexpr int kMost = 256;
            constexpr float kFar = 1.8f;    // cells: what is further from the middle of a cell than this changes nothing
            int32_t row[kMost], here[kMost];
            for (int k = s.box[2] + k0; k < s.box[2] + k1; ++k)
              for (int j = s.box[1]; j <= s.box[4]; ++j) {
                // the hulls whose bounds come near this row of cells, and in it near this cell; too many: all of them
                const bool all = s.hull1 - s.hull0 > kMost;
                int inRow = 0;
                if (!all)
                    for (int u = s.hull0; u < s.hull1; ++u) {
                        const Hull1& q = hulls[size_t(u)];
                        const float y = float(j) + 0.5f, z = float(k) + 0.5f;
                        if (y > q.lo.y - kFar && y < q.hi.y + kFar && z > q.lo.z - kFar && z < q.hi.z + kFar) row[inRow++] = u;
                    }
                if (!all && inRow == 0 && !s.thin) continue;
                for (int i = s.box[0]; i <= s.box[3]; ++i) {
                    int count1 = 0;
                    if (!all) {
                        for (int q = 0; q < inRow; ++q) {
                            const Hull1& p = hulls[size_t(row[q])];
                            if (float(i) + 0.5f > p.lo.x - kFar && float(i) + 0.5f < p.hi.x + kFar) here[count1++] = row[q];
                        }
                        if (count1 == 0 && !(nearby[size_t(at(i, j, k))] & 4)) continue;
                    }
                    const int many = all ? s.hull1 - s.hull0 : count1;
                    const auto hullAt = [&](int q) { return all ? s.hull0 + q : here[q]; };
                    const int c = at(i, j, k);
                    // one question for the middle: far from the skin the answer holds for the faces too
                    float mid = 1e9f;
                    Vec3 n;
                    for (int q = 0; q < many; ++q) mid = minf(mid, distanceTo(hulls[size_t(hullAt(q))], Vec3{float(i), float(j), float(k)} + off[3], h, n));
                    if (mid < 1.8f) nearby[size_t(c)] |= 2;
                    if (nearby[size_t(c)] & 4) nearby[size_t(c)] |= 2;
                    if (mid > 1.5f) continue;
                    for (int a = 0; a < 4; ++a) {
                        float part = mid < -1.5f ? 1.0f : 0.0f;
                        if (part == 0.0f)
                            for (int q = 0; q < many; ++q) {
                                const int u = hullAt(q);
                                const Vec3 x = Vec3{float(i), float(j), float(k)} + off[a];
                                if (thinOf[size_t(u)].on) { part = maxf(part, thinShare(hulls[size_t(u)], thinOf[size_t(u)], x, h)); continue; }
                                const float d = distanceTo(hulls[size_t(u)], x, h, n);
                                part = maxf(part, shareOf(d, n));
                            }
                        int by = 0;
                        if (a < 3 && s.thin && (nearby[size_t(c)] & 4) && shutFace(a, i, j, k, cellPlates[size_t(c)], by)) {
                            float& have = open[a][size_t(c)];
                            if (have <= 0) continue;
                            const Plate& p = plates[size_t(by)];
                            const Vec3 middle{float(i) + 0.5f, float(j) + 0.5f, float(k) + 0.5f};
                            const float along = get(p.n, a), d = dot(p.n, middle) - p.mid, slant = 1.0f / maxf(std::fabs(along), 0.05f);
                            SkinFace f{c, a, have, true};
                            f.above = clampf((std::fabs(d) - p.half) * slant, -1.0f, 1.0f);
                            f.below = clampf((std::fabs(d - along) - p.half) * slant, -1.0f, 1.0f);
                            mine.push_back(f);
                            have = 0;
                            shut[a][size_t(c)] = uint8_t(by + 1);
                            continue;
                        }
                        if (part <= 0) continue;
                        float& have = a < 3 ? open[a][size_t(c)] : room[size_t(c)];
                        part = minf(part, have);
                        have -= part;
                        if (have < 1e-3f) have = 0;
                        if (a < 3 && part > 0) mine.push_back(SkinFace{c, a, part});
                    }
                }
              }
        }, "liquid solid.cutCells");
        for (int q = 0; q < (layers + 1) / 2; ++q) skin.insert(skin.end(), skinParts[size_t(q)].begin(), skinParts[size_t(q)].end());
        s.face1 = int32_t(skin.size());
    }
    for (const Swimmer& s : swimmers) {
        const int b[6] = {std::max(1, s.box[0] - 1), std::max(1, s.box[1] - 1), std::max(1, s.box[2] - 1),
                          std::min(sx - 2, s.box[3] + 1), std::min(sy - 2, s.box[4] + 1), std::min(sz - 2, s.box[5] + 1)};
        convolveRoom(b);
    }
    besideCells();
    before = swimmers;
}

void Liquid::Data::touchCells() {
    touches.clear();
    for (Swimmer& s : swimmers) {
        s.cell0 = int32_t(touches.size());
        for (int f = s.face0; f < s.face1; ++f) {
            const SkinFace& o = skin[size_t(f)];
            const int i = o.c % sx, j = (o.c / sx) % sy, k = o.c / (sx * sy);
            Vec3 at0{float(i) + 0.5f, float(j) + 0.5f, float(k) + 0.5f}, n;
            setAt(at0, o.axis, get(at0, o.axis) - 0.5f);
            setAt(n, o.axis, o.part);
            const Vec3 arm = (at0 - s.x) * h, t = cross(arm, n);
            // the lower cell loses what the body pushes through, the upper one gains it
            for (int side = 0; side < 2; ++side) {
                const int c = side ? o.c : o.c - stride[o.axis];
                if (wet[size_t(c)] <= 0) continue;
                int32_t& slot = touchOf[size_t(c)];
                if (slot < s.cell0) { slot = int32_t(touches.size()); touches.push_back({c, {}, {}}); }
                Touch& to = touches[size_t(slot)];
                to.f += side ? -n : n;
                to.t += side ? -t : t;
            }
        }
        s.cell1 = int32_t(touches.size());
        for (int c = s.cell0; c < s.cell1; ++c) touchOf[size_t(touches[size_t(c)].c)] = -1;
    }
}

Vec3 Liquid::Data::pushedOut(Vec3 x, Vec3* v) const {
    const uint8_t what = nearby[size_t(at(int(x.x), int(x.y), int(x.z)))];
    if ((what & 2) && !sweeps) {  // else swept() does it
        for (const Swimmer& s : swimmers) {
            if (x.x < float(s.box[0]) || x.y < float(s.box[1]) || x.z < float(s.box[2]) || x.x > float(s.box[3] + 1) || x.y > float(s.box[4] + 1) || x.z > float(s.box[5] + 1)) continue;
            for (int u = s.hull0; u < s.hull1; ++u) {
                Vec3 n;
                const float d = distanceTo(hulls[size_t(u)], x, h, n);
                if (d >= 0) continue;
                x += n * -d;
                if (v) *v -= n * minf(0.0f, dot(*v - s.v - cross(s.w, (x - s.x) * h), n));
            }
        }
    }
    return what & 1 ? outOfGround(x, v) : x;
}

Vec3 Liquid::Data::outOfGround(Vec3 x, Vec3* v) const {
    if (nearby[size_t(at(int(x.x), int(x.y), int(x.z)))] & 1) {
        const float fx = x.x - 0.5f, fy = x.y - 0.5f, fz = x.z - 0.5f;
        const int i = std::max(0, int(fx)), j = std::max(0, int(fy)), k = std::max(0, int(fz));
        const float a = fx - float(i), b = fy - float(j), c = fz - float(k);
        const float* w = &wall[size_t(at(i, j, k))];
        const int up = sx, in = sx * sy;
        auto mixX = [&](int o) { return w[o] + a * (w[o + 1] - w[o]); };
        const float m00 = mixX(0), m10 = mixX(up), m01 = mixX(in), m11 = mixX(up + in);
        const float l0 = m00 + b * (m10 - m00), l1 = m01 + b * (m11 - m01), d = l0 + c * (l1 - l0);
        if (d < 0) {
            auto dx = [&](int o) { return w[o + 1] - w[o]; };
            const float g0 = dx(0) + b * (dx(up) - dx(0)), g1 = dx(in) + b * (dx(up + in) - dx(in));
            Vec3 n{g0 + c * (g1 - g0), (m10 - m00) + c * ((m11 - m01) - (m10 - m00)), l1 - l0};
            const float l = length(n);
            n = l > 1e-4f ? n * (1.0f / l) : Vec3{0, 1, 0};
            x += n * -d;
            if (v) *v -= n * minf(0.0f, dot(*v, n));
        }
    }
    return x;
}

void Liquid::Data::predict(float dt) {
    for (Swimmer& s : swimmers)
        if (s.moves) { s.v += s.force * dt; s.w += s.torque * dt; }
}

void Liquid::Data::advance(World* world, float dt) {
    captured();
    for (Swimmer& s : swimmers) {
        s.x0 = s.x; s.q0 = s.q;
        std::copy(s.reach1, s.reach1 + 6, s.reach0);
        s.v += s.dv; s.w += s.dw;
        s.push += s.gain; s.twist += s.gainTurn;
        s.x += s.v * (dt / h);
        s.q = integrate(s.q, s.w * dt);
    }
    pose(world);
    remember();
}

int Liquid::Data::clearBodies(World* world) {
    gather(world);
    pose(world);
    if (hulls.empty()) return 0;
    int32_t kept = 0;
    for (int32_t a = 0; a < count; ++a) {
        const Grain g = grains[size_t(a)];
        const Vec3 p{g.x, g.y, g.z};
        bool in = false;
        for (const Hull1& u : hulls) {
            if (!(p.x > u.lo.x && p.y > u.lo.y && p.z > u.lo.z && p.x < u.hi.x && p.y < u.hi.y && p.z < u.hi.z)) continue;
            Vec3 n;
            if (distanceTo(u, p, h, n) < 0) { in = true; break; }
        }
        if (!in) grains[size_t(kept++)] = g;
    }
    const int gone = count - kept;
    count = kept;
    grains.resize(size_t(count));
    keyed = false;
    return gone;
}

void Liquid::Data::hold(World* world) {
    if (!world || !(lastDt > 0)) return;
    World::Data& wd = world->data();
    for (const Swimmer& s : swimmers) {
        if (!s.moves || !wd.valid(s.id) || !world->isAwake(s.id)) continue;
        Body& b = wd.bodies[size_t(s.slot)];
        b.force += s.push * (1.0f / lastDt);
        b.torque += s.twist * (1.0f / lastDt);
    }
}

void Liquid::Data::release(World* world, float dt) {
    if (!world) return;
    World::Data& wd = world->data();
    std::swap(sleepers, sleepersBefore);
    sleepers.clear();
    const float still = 0.02f * length(world->params.gravity);  // m/s^2
    for (Swimmer& s : swimmers) {
        Body& b = wd.bodies[size_t(s.slot)];
        if (!s.moves) {
            if (b.type != BodyType::Dynamic || !(b.invMass > 0)) continue;
            // asleep: it wakes up when the water pushes otherwise than when it fell asleep
            const Vec3 push = s.push * (1.0f / dt);
            const Sleeper* old = nullptr;
            for (const Sleeper& q : sleepersBefore) if (q.id == s.id) old = &q;
            if (old && lengthSq(push - old->push) > still * still * b.mass * b.mass) {
                world->wake(s.id);
                s.moves = true;     // what carried it in its sleep goes on carrying it, in hold() too: without that it falls until the next step
                b.force += push;
                b.torque += s.twist * (1.0f / dt);
                continue;
            }
            sleepers.push_back({s.id, old ? old->push : push});
            continue;
        }
        // slow is not at rest: at the turning point of a bob the forces are out of balance
        if (lengthSq(s.force + s.push * (b.invMass / dt)) > still * still) b.sleepTime = 0;
        b.force += s.push * (1.0f / dt);
        b.torque += s.twist * (1.0f / dt);
    }
}

}  // namespace d3::phys::dim3
