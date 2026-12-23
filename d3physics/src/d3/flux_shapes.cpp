// D3 Physics 3D: Flux - shapes, chords through them, and glass by formulas.
#include <algorithm>
#include <array>
#include <cmath>

#include "flux_impl.h"

namespace d3::phys::dim3::flux {

using namespace d3::simd;

static F4 safe(F4 d) {  // no zero slopes: a line exactly along a face neither enters nor leaves it
    const F4 tiny = splat(1e-9f);
    return select(abs(d) < tiny, select(d < zero(), -tiny, tiny), d);
}

static M4 slabs(Vec3 half, const V3x4& o, const V3x4& d, F4& t0, F4& t1) {
    const F4 one = splat(1.0f);
    const F4 ix = one / safe(d.x), iy = one / safe(d.y), iz = one / safe(d.z);
    const F4 cx = -o.x * ix, cy = -o.y * iy, cz = -o.z * iz;
    const F4 ex = abs(ix) * splat(half.x), ey = abs(iy) * splat(half.y), ez = abs(iz) * splat(half.z);
    t0 = max(max(cx - ex, cy - ey), cz - ez);
    t1 = min(min(cx + ex, cy + ey), cz + ez);
    return t0 < t1;
}
static M4 ball(F4 ox, F4 oy, F4 oz, const V3x4& d, float r, F4& t0, F4& t1) {
    const F4 a = dot(d, d), b = ox * d.x + oy * d.y + oz * d.z, c = ox * ox + oy * oy + oz * oz - splat(r * r);
    const F4 q = b * b - a * c;
    const M4 hit = q > zero();
    const F4 s = sqrt(max(q, zero())), inv = splat(1.0f) / a;
    t0 = (-b - s) * inv; t1 = (s - b) * inv;
    return hit;
}

M4 chord4(const Solid& s, const V3x4& o, const V3x4& d, F4& t0, F4& t1) {
    if (s.type == ShapeType::Box) return slabs(s.half, o, d, t0, t1);
    if (s.type == ShapeType::Sphere) return ball(o.x, o.y, o.z, d, s.radius, t0, t1);
    if (s.type == ShapeType::Capsule) {
        // the union of a cylinder piece and two balls is convex: take the outermost crossings
        const F4 far = splat(1e30f), h = splat(s.half.y);
        F4 a0, a1, b0, b1;
        const M4 top = ball(o.x, o.y - h, o.z, d, s.radius, a0, a1), low = ball(o.x, o.y + h, o.z, d, s.radius, b0, b1);
        t0 = min(select(top, a0, far), select(low, b0, far));
        t1 = max(select(top, a1, -far), select(low, b1, -far));
        const F4 a = safe(d.x * d.x + d.z * d.z), b = o.x * d.x + o.z * d.z, c = o.x * o.x + o.z * o.z - splat(s.radius * s.radius);
        const F4 q = b * b - a * c, r = sqrt(max(q, zero())), inv = splat(1.0f) / a;
        const F4 iy = splat(1.0f) / safe(d.y), cy = -o.y * iy, ey = abs(iy) * h;
        const F4 c0 = max((-b - r) * inv, cy - ey), c1 = min((r - b) * inv, cy + ey);
        const M4 side = (q > zero()) & (c0 < c1);
        t0 = min(t0, select(side, c0, far));
        t1 = max(t1, select(side, c1, -far));
        return t0 < t1;
    }
    t0 = splat(-1e30f); t1 = splat(1e30f);
    auto plane = [&](Vec3 n, float off) {  // solid where n . x <= off
        const F4 nx = splat(n.x), ny = splat(n.y), nz = splat(n.z);
        const F4 speed = safe(nx * d.x + ny * d.y + nz * d.z);
        const F4 t = (splat(off) - (nx * o.x + ny * o.y + nz * o.z)) / speed;
        const M4 in = speed < zero();
        t0 = select(in, max(t0, t), t0);
        t1 = select(in, t1, min(t1, t));
    };
    if (s.type == ShapeType::Plane) plane(s.normal, 0);
    else if (s.type == ShapeType::Hull && s.hull) for (int i = 0; i < s.hull->faceCount(); ++i) plane(s.hull->normals[size_t(i)], s.hull->offsets[size_t(i)]);
    else return zero() < zero();
    return t0 < t1;
}

bool chord(const Solid& s, const DVec3& origin, Vec3 d, float& t0, float& t1) {
    const Vec3 o = tmul(s.R, between(s.at, origin)), l = tmul(s.R, d);
    F4 a, b;
    const M4 m = chord4(s, splat3(o.x, o.y, o.z), splat3(l.x, l.y, l.z), a, b);
    if (!(bits(m) & 1)) return false;
    t0 = lane(a, 0); t1 = lane(b, 0);
    return true;
}

Vec3 normalAt(const Solid& s, Vec3 p) {
    if (s.type == ShapeType::Sphere) return mul(s.R, normalize(p));
    if (s.type == ShapeType::Capsule) return mul(s.R, normalize(Vec3{p.x, p.y - clampf(p.y, -s.half.y, s.half.y), p.z}));
    if (s.type == ShapeType::Plane) return mul(s.R, s.normal);
    if (s.type == ShapeType::Box) {
        const Vec3 a{std::fabs(p.x) - s.half.x, std::fabs(p.y) - s.half.y, std::fabs(p.z) - s.half.z};
        if (a.x >= a.y && a.x >= a.z) return s.R.cx * (p.x < 0 ? -1.0f : 1.0f);
        if (a.y >= a.z) return s.R.cy * (p.y < 0 ? -1.0f : 1.0f);
        return s.R.cz * (p.z < 0 ? -1.0f : 1.0f);
    }
    if (!s.hull) return {0, 1, 0};
    int best = 0;
    float far = -1e30f;
    for (int i = 0; i < s.hull->faceCount(); ++i) {
        const float x = dot(s.hull->normals[size_t(i)], p) - s.hull->offsets[size_t(i)];
        if (x > far) { far = x; best = i; }
    }
    return mul(s.R, s.hull->normals[size_t(best)]);
}

int crossings(const Solid& s, Vec3 o, Vec3 l, Crossing out[kCrossings]) {
    const float len = length(l);
    if (!(len > 0)) return 0;
    const float skip = 1e-4f / len;
    int n = 0;
    // Triangles stop a ray from the side they look to only: once forth, once back.
    for (int way = 0; way < 2; ++way) {
        const int begin = n;
        const Vec3 v = way ? -l : l;
        float from = 0;  // from the end where this pass begins
        while (n < begin + kCrossings / 2 && from < 1) {
            RayCastOut hit;
            const Vec3 at = o + l * (way ? 1 - from : from);
            if (!(s.mesh ? rayCast(*s.mesh, at, v, 1 - from, hit) : (s.field ? rayCast(*s.field, at, v, 1 - from, hit) : (s.voxels ? rayCast(*s.voxels, at, v, 1 - from, hit) : false)))) break;
            const float t = from + hit.fraction;
            out[n++] = {way ? 1 - t : t, std::fabs(dot(hit.normal, l)) / len, !s.ownSurf && hit.material ? uint16_t(hit.material) : s.surf, way == 0};
            from = t + skip;
        }
    }
    std::sort(out, out + n, [](const Crossing& a, const Crossing& b) { return a.t < b.t || (a.t == b.t && a.in < b.in); });  // out of one before into the next
    return n;
}

bool isClosed(const TriMesh& m) {
    // vertices are matched by place, as in buildMesh
    std::vector<uint32_t> order(m.verts.size()), name(m.verts.size());
    for (size_t i = 0; i < order.size(); ++i) order[i] = uint32_t(i);
    const auto key = [&](uint32_t i) { const Vec3 v = m.verts[i]; return std::array<float, 3>{v.x, v.y, v.z}; };
    std::sort(order.begin(), order.end(), [&](uint32_t a, uint32_t b) { return key(a) < key(b); });
    for (size_t i = 0; i < order.size(); ++i) name[order[i]] = i && key(order[i]) == key(order[i - 1]) ? name[order[i - 1]] : uint32_t(i);
    std::vector<std::pair<uint32_t, uint32_t>> forth, back;
    for (size_t t = 0; t + 2 < m.indices.size(); t += 3) for (size_t k = 0; k < 3; ++k) {
        const uint32_t a = name[m.indices[t + k]], b = name[m.indices[t + (k + 1) % 3]];
        if (a != b) { forth.push_back({a, b}); back.push_back({b, a}); }
    }
    std::sort(forth.begin(), forth.end());
    std::sort(back.begin(), back.end());
    return !forth.empty() && forth == back;
}

// Octahedral map, 8 bits per axis: within half a degree.
uint16_t packNormal(Vec3 n) {
    const float l = std::fabs(n.x) + std::fabs(n.y) + std::fabs(n.z);
    if (!(l > 0)) return packNormal({0, 1, 0});
    float x = n.x / l, y = n.y / l;
    if (n.z < 0) {
        const float ox = x;
        x = (1 - std::fabs(y)) * (ox < 0 ? -1.0f : 1.0f);
        y = (1 - std::fabs(ox)) * (y < 0 ? -1.0f : 1.0f);
    }
    const int a = int(x * 127.0f + 127.5f), b = int(y * 127.0f + 127.5f);
    return uint16_t(a | (b << 8));
}
Vec3 unpackNormal(uint16_t p) {
    float x = float(int(p & 255) - 127) * (1.0f / 127.0f), y = float(int(p >> 8) - 127) * (1.0f / 127.0f);
    const float z = 1 - std::fabs(x) - std::fabs(y);
    if (z < 0) {
        const float ox = x;
        x = (1 - std::fabs(y)) * (ox < 0 ? -1.0f : 1.0f);
        y = (1 - std::fabs(ox)) * (y < 0 ? -1.0f : 1.0f);
    }
    return normalize(Vec3{x, y, z});
}

// ---------------------------------------------------------------- glass

// Unpolarised light that a clean surface throws back.
float fresnel(float c, float ior) {
    c = clampf(std::fabs(c), 0.0f, 1.0f);
    if (!(ior > 0)) return 0;
    const float g2 = ior * ior - 1 + c * c;
    if (g2 <= 0) return 1;  // total reflection
    const float g = std::sqrt(g2), a = (g - c) / (g + c), b = (c * (g + c) - 1) / (c * (g - c) + 1);
    return minf(1.0f, 0.5f * a * a * (1 + b * b));
}
// Two parallel surfaces with light going back and forth between them: 2 R / (1 + R).
float paneReflection(float c, float ior) {
    const float r = fresnel(c, ior);
    return 2 * r / (1 + r);
}
// `length` is the straight chord; inside, the bent ray (Snell) goes more nearly head-on: d / cos t instead of d / cos i.
F4 paneTint(const SurfRow& s, float length, float cosine) {
    const float t = 1 - paneReflection(cosine, s.ior);
    length *= cosine / std::sqrt(maxf(1 - (1 - cosine * cosine) / (s.ior * s.ior), 1e-4f));
    return set(t * det::exp(-s.absorb[0] * length), t * det::exp(-s.absorb[1] * length), t * det::exp(-s.absorb[2] * length), t * det::exp(-s.absorb[3] * length));
}
F4 skinTint(const SurfRow& s, bool closed, float cosine) {
    if (!closed) return paneTint(s, s.refThickness / maxf(cosine, 1e-3f), cosine);
    const float t = 1 - fresnel(cosine, s.ior), way = 0.5f * s.refThickness / std::sqrt(maxf(1 - (1 - cosine * cosine) / (s.ior * s.ior), 1e-4f));
    return set(t * det::exp(-s.absorb[0] * way), t * det::exp(-s.absorb[1] * way), t * det::exp(-s.absorb[2] * way), t * det::exp(-s.absorb[3] * way));
}

}  // namespace d3::phys::dim3::flux
