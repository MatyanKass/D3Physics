// D3 Physics 3D: the water of an open vessel as a small field of columns in the axes of the body.
//
// Shallow water equations on a staggered grid. Speeds first, then the columns with the new speeds: this order neither adds nor
// takes energy from a small wave. Advection conserves momentum where the flow is rapid, so a front on a dry floor and a bore
// have the right speed (Stelling & Duinmeijer 2003, A staggered conservative scheme for every Froude number). The volume goes
// over in whole parts of a unit, no more than a column has, so nothing is lost.
// In deep water the push of each axis is brought down by tanh(k h) / (k h), k = pi / length: the first wave has the right period.
#include <algorithm>
#include <cmath>

#include "d3/core/detmath.h"
#include "water3d_impl.h"

namespace d3::phys::dim3 {

namespace {

constexpr int kN = Vessel::kCells;
using Swash = WaterSurface::Data::Swash;
constexpr float kPi1 = 3.14159265f;
constexpr float kViscous = 1.1e-6f;   // m^2/s, water at 17 degrees
constexpr float kRough = 0.006f;      // of a floor of sheet metal with ribs: friction 0.006 u |u| / h (tuned)
constexpr float kBeadHigh = 0.0025f;  // m: a puddle on a dry floor ends that high, 2 sqrt(sigma / (rho g)) sin(angle / 2), at 55 degrees
constexpr float kLeast = 2e-6f;       // m: thinner does not flow

float ratio(float x) { if (x < 0.05f) return 1; const float e = det::exp(-2 * minf(x, 20.0f)); return (1 - e) / ((1 + e) * x); }   // tanh(x) / x

}  // namespace

void Swash::make(Vessel& v, double unit) {
    const Vec3 e = v.def.half;
    c.assign(size_t(kN * kN), 0);
    u.assign(size_t((kN + 1) * (kN + 1)), 0.0f); w = u;
    v.floor.assign(c.size(), 0.0f); v.deep = v.stir = v.damp = v.floor;
    dx = 2 * e.x / kN; dz = 2 * e.z / kN;
    part = unit / kFine;
    double solid = 0;
    for (int j = 0; j < kN; ++j)
        for (int i = 0; i < kN; ++i) {
            const float x = (float(i) + 0.5f) * dx - e.x, z = (float(j) + 0.5f) * dz - e.z;
            float high = 0;
            if (v.def.floorX < 1) high = maxf(high, (std::fabs(x) / e.x - v.def.floorX) / (1 - v.def.floorX) * 2 * e.y);
            if (v.def.floorZ < 1) high = maxf(high, (std::fabs(z) / e.z - v.def.floorZ) / (1 - v.def.floorZ) * 2 * e.y);
            const float bare = high;
            for (const VesselBlock& b : v.def.blocks) if (b.high > 0 && std::fabs(x - b.x) < b.halfX && std::fabs(z - b.z) < b.halfZ) high = maxf(high, minf(b.high, 2 * e.y));
            solid += double(high - bare) * double(dx * dz);
            v.floor[cell(i, j)] = high;
        }
    v.capacity = maxf(v.capacity - float(solid), 0);
}

// The parts still missing (or too many) after rounding: evenly, then to the deepest.
void Swash::spread(Vessel& v, int64_t rest) {
    for (int turn = 0; turn < 3 && rest != 0; ++turn) {
        int64_t wet = 0;
        for (int64_t q : c) wet += q > 0;
        if (!wet) break;
        const int64_t each = rest / wet;
        if (each == 0) break;
        for (int64_t& q : c) if (q > 0) { const int64_t d = std::max(each, -q); q += d; rest -= d; }
    }
    while (rest != 0) {
        size_t best = 0;
        for (size_t k = 1; k < c.size(); ++k) if (c[k] > c[best] || (c[k] == c[best] && v.floor[k] < v.floor[best])) best = k;
        const int64_t d = std::max(rest, -c[best]);
        if (d == 0) break;
        c[best] += d; rest -= d;
    }
    const double k = part / double(dx * dz);
    for (size_t q = 0; q < c.size(); ++q) v.deep[q] = float(double(c[q]) * k);
}

void Swash::flood(Vessel& v, int64_t parts, float slopeX, float slopeZ, bool lid) {
    if (parts <= 0) return;
    float under[kN * kN];
    const float area = dx * dz;
    float lo = 1e9f, hi = -1e9f;
    for (int j = 0; j < kN; ++j)
        for (int i = 0; i < kN; ++i) {
            const size_t k = cell(i, j);
            const float s = v.floor[k] + v.deep[k] - slopeX * ((float(i) + 0.5f) * dx - v.def.half.x) - slopeZ * ((float(j) + 0.5f) * dz - v.def.half.z);
            under[k] = s; lo = minf(lo, s); hi = maxf(hi, s);
        }
    const float want = float(double(parts) * part) / area;
    hi += want / float(kN * kN) + 1e-3f;
    for (int turn = 0; turn < 26; ++turn) {
        const float d = 0.5f * (lo + hi);
        float sum = 0;
        for (float s : under) sum += maxf(0, d - s);
        (sum > want ? hi : lo) = d;
    }
    int64_t rest = parts;
    for (size_t k = 0; k < c.size(); ++k) { const float most = lid ? maxf(0, 2 * v.def.half.y - v.floor[k] - v.deep[k]) : 1e9f; const int64_t more = int64_t(double(clampf(lo - under[k], 0, most)) * double(area) / part); c[k] += more; rest -= more; }
    spread(v, rest);
    calm = 0;
}

void Swash::drain(Vessel& v, int64_t parts) {
    int64_t all = 0;
    for (int64_t q : c) all += q;
    if (all <= 0) return;
    parts = std::min(parts, all);
    int64_t rest = -parts;
    const double share = double(parts) / double(all);
    for (int64_t& q : c) { const int64_t d = std::min(q, int64_t(double(q) * share)); q -= d; rest += d; }
    spread(v, rest);
    calm = 0;
}

int Swash::column(const Vessel& v, float x, float z) const {
    const Vec3 e = v.def.half;
    if (!(std::fabs(x) <= e.x && std::fabs(z) <= e.z)) return -1;
    return int(cell(std::min(int((x + e.x) / dx), kN - 1), std::min(int((z + e.z) / dz), kN - 1)));
}

void Swash::put(Vessel& v, int i, int j, int64_t parts, Vec3 speed) {
    if (parts <= 0) return;
    const size_t k = cell(i, j);
    c[k] += parts;
    v.deep[k] = float(double(c[k]) * (part / double(dx * dz)));
    const float share = 0.5f * float(double(parts) / double(c[k]));
    if (i > 0) { float& s = u[at(i, j)]; s += (speed.x - s) * share; }
    if (i < kN - 1) { float& s = u[at(i + 1, j)]; s += (speed.x - s) * share; }
    if (j > 0) { float& s = w[at(i, j)]; s += (speed.z - s) * share; }
    if (j < kN - 1) { float& s = w[at(i, j + 1)]; s += (speed.z - s) * share; }
    v.stir[k] = minf(1, v.stir[k] + share * minf(1, 0.3f * length(speed)));
    calm = 0;
}

int64_t Swash::take(Vessel& v, int i, int j, int64_t parts) {
    const size_t k = cell(i, j);
    parts = std::min(parts, c[k]) / kFine * kFine;   // whole units
    if (parts <= 0) return 0;
    c[k] -= parts;
    v.deep[k] = float(double(c[k]) * (part / double(dx * dz)));
    calm = 0;
    return parts;
}

Vec3 Swash::centre(const Vessel& v) const {
    const Vec3 e = v.def.half;
    double m = 0, x = 0, y = 0, z = 0;
    for (int j = 0; j < kN; ++j)
        for (int i = 0; i < kN; ++i) {
            const size_t k = cell(i, j);
            const double d = double(v.deep[k]);
            m += d; x += d * (i + 0.5); z += d * (j + 0.5); y += d * (double(v.floor[k]) + 0.5 * d);
        }
    if (!(m > 0)) return {0, -e.y, 0};
    return {float(x / m) * dx - e.x, float(y / m) - e.y, float(z / m) * dz - e.z};
}

void Swash::plane(const Vessel& v, Vec3& normal, float& level) const {
    double s[5] = {}, r[3] = {};   // weights: 1, x, z, xx, zz; heights: 1, x, z
    double sxz = 0;
    for (int j = 0; j < kN; ++j)
        for (int i = 0; i < kN; ++i) {
            const size_t k = cell(i, j);
            const double m = double(minf(1, v.deep[k] * 300)), x = (i + 0.5) / kN - 0.5, z = (j + 0.5) / kN - 0.5, y = double(v.floor[k] + v.deep[k]);
            s[0] += m; s[1] += m * x; s[2] += m * z; s[3] += m * x * x; s[4] += m * z * z; sxz += m * x * z;
            r[0] += m * y; r[1] += m * x * y; r[2] += m * z * y;
        }
    normal = {0, 1, 0}; level = -v.def.half.y;
    if (!(s[0] > 1e-6)) return;
    const double x0 = s[1] / s[0], z0 = s[2] / s[0], y0 = r[0] / s[0];
    const double xx = s[3] / s[0] - x0 * x0 + 1e-4, zz = s[4] / s[0] - z0 * z0 + 1e-4, xz = sxz / s[0] - x0 * z0, xy = r[1] / s[0] - x0 * y0, zy = r[2] / s[0] - z0 * y0;
    const double det1 = xx * zz - xz * xz;
    const double a = (xy * zz - zy * xz) / det1, b = (zy * xx - xy * xz) / det1;
    normal = normalize(Vec3{-float(a / double(2 * v.def.half.x)), 1, -float(b / double(2 * v.def.half.z))});
    level = float(y0 - a * x0 - b * z0) - v.def.half.y;
}

void Swash::step(Vessel& v, Vec3 pull, Vec3 turn, Vec3 turning, float dt, float damping) {
    const Vec3 e = v.def.half;
    const float over = 1 / (dx * dz), toDeep = float(part * double(over));
    float high = 0, mean = 0; int wet = 0;
    for (float d : v.deep) { high = maxf(high, d); mean += d; wet += d > 1e-3f; }
    if (!(mean > 0)) { calm = 100; lively = 0; std::fill(u.begin(), u.end(), 0.0f); std::fill(w.begin(), w.end(), 0.0f); return; }
    if (calm > 30) {   // it lies still, and so it stays as long as the pull is the same
        if (lengthSq(pull - rest) < 1e-4f && lengthSq(turning) < 1e-3f) return;
        calm = 0;
    }
    const float deep = wet ? mean / float(wet) : high, soft[2] = {ratio(kPi1 * deep / (2 * e.x)), ratio(kPi1 * deep / (2 * e.z))};
    // The pull at a place r of the water: pull - turning x r - turn x (turn x r), with r on the height of the middle of the water.
    const float y = 0.5f * deep - e.y;
    const Vec3 up{0, y, 0};
    const Vec3 mid = pull - cross(turning, up) - cross(turn, cross(turn, up));
    const auto part1 = [&](Vec3 r) { return cross(turning, r) * -1.0f - cross(turn, cross(turn, r)); };
    const Vec3 byX = part1({1, 0, 0}), byZ = part1({0, 0, 1});
    const float press0 = -mid.y, pressX = -byX.y, pressZ = -byZ.y;
    const float most = 4 * maxf(length(pull), 1e-3f);
    float weight[kN * kN];
    for (int j = 0; j < kN; ++j)
        for (int i = 0; i < kN; ++i) weight[cell(i, j)] = clampf(press0 + pressX * ((float(i) + 0.5f) * dx - e.x) + pressZ * ((float(j) + 0.5f) * dz - e.z), 0, most);
    float fast = 0, heavy = 0;
    for (float s : u) fast = maxf(fast, std::fabs(s));
    for (float s : w) fast = maxf(fast, std::fabs(s));
    for (float g : weight) heavy = maxf(heavy, g);
    fast += dt * maxf(std::fabs(mid.x), std::fabs(mid.z)) + std::sqrt(heavy * high * maxf(soft[0], soft[1]));
    const float small = minf(dx, dz);
    const int many = std::clamp(int(std::ceil(fast * dt / (0.5f * small))), 1, 8);
    const float h = dt / float(many), limit = 0.45f * small / h;
    float surface[kN * kN], fu[(kN + 1) * (kN + 1)], fw[(kN + 1) * (kN + 1)], uo[(kN + 1) * (kN + 1)], wo[(kN + 1) * (kN + 1)], out[kN * kN];
    std::vector<float>& d = v.deep;
    // height of the water over the higher of two floors, on the side it comes from
    const auto passes = [&](size_t a, size_t b, float speed) {
        const float sill = maxf(v.floor[a], v.floor[b]), left = surface[a] - sill, right = surface[b] - sill;
        return maxf(0, speed > 0 ? left : speed < 0 ? right : maxf(left, right));
    };
    const auto speedOf = [&](float was, size_t a, size_t b, float push, float slope, float advected, float dist) {
        const float sill = maxf(v.floor[a], v.floor[b]), tall = maxf(surface[a], surface[b]) - sill;
        if (tall < kLeast) return 0.0f;
        const float g = 0.5f * (weight[a] + weight[b]);
        float s = was + h * (push - g * slope - advected);
        s /= 1 + h * (damping + kRough * std::fabs(was) / tall + 3 * kViscous / (tall * tall));
        const size_t front = surface[a] > surface[b] ? b : a;
        if (tall < 4 * kBeadHigh && d[front] < 2e-5f && v.damp[front] < 0.3f) {   // onto a dry place
            const float held = h * maxf(g, 1.0f) * kBeadHigh * kBeadHigh / (tall * dist);
            s = s > held ? s - held : s < -held ? s + held : 0;
        }
        return clampf(s, -limit, limit);
    };
    for (int turnOf = 0; turnOf < many; ++turnOf) {
        for (size_t k = 0; k < d.size(); ++k) surface[k] = v.floor[k] + d[k];
        std::copy(u.begin(), u.end(), uo); std::copy(w.begin(), w.end(), wo);
        std::fill(fu, fu + (kN + 1) * (kN + 1), 0.0f); std::fill(fw, fw + (kN + 1) * (kN + 1), 0.0f);
        for (int j = 0; j < kN; ++j) for (int i = 1; i < kN; ++i) { const size_t f = at(i, j); fu[f] = uo[f] * passes(cell(i - 1, j), cell(i, j), uo[f]); }
        for (int j = 1; j < kN; ++j) for (int i = 0; i < kN; ++i) { const size_t f = at(i, j); fw[f] = wo[f] * passes(cell(i, j - 1), cell(i, j), wo[f]); }
        for (int j = 0; j < kN; ++j) {
            const float z = (float(j) + 0.5f) * dz - e.z;
            for (int i = 1; i < kN; ++i) {
                const size_t f = at(i, j), a = cell(i - 1, j), b = cell(i, j);
                const float s = uo[f], qr = 0.5f * (fu[f] + fu[f + 1]), ql = 0.5f * (fu[f - 1] + fu[f]);
                float adv = (minf(qr, 0) * (uo[f + 1] - s) - maxf(ql, 0) * (uo[f - 1] - s)) / dx;
                const float qt = 0.5f * (fw[at(i - 1, j + 1)] + fw[at(i, j + 1)]), qb = 0.5f * (fw[at(i - 1, j)] + fw[at(i, j)]);
                if (j < kN - 1) adv += minf(qt, 0) * (uo[at(i, j + 1)] - s) / dz;
                if (j > 0) adv -= maxf(qb, 0) * (uo[at(i, j - 1)] - s) / dz;
                const float x = float(i) * dx - e.x;
                u[f] = speedOf(s, a, b, soft[0] * (mid.x + byX.x * x + byZ.x * z), soft[0] * (surface[b] - surface[a]) / dx, adv / maxf(0.5f * (d[a] + d[b]), 1e-4f), dx);
            }
        }
        for (int j = 1; j < kN; ++j) {
            const float z = float(j) * dz - e.z;
            for (int i = 0; i < kN; ++i) {
                const size_t f = at(i, j), a = cell(i, j - 1), b = cell(i, j);
                const float s = wo[f], qr = 0.5f * (fw[f] + fw[at(i, j + 1)]), ql = 0.5f * (fw[at(i, j - 1)] + fw[f]);
                float adv = (minf(qr, 0) * (wo[at(i, j + 1)] - s) - maxf(ql, 0) * (wo[at(i, j - 1)] - s)) / dz;
                const float qt = 0.5f * (fu[at(i + 1, j - 1)] + fu[at(i + 1, j)]), qb = 0.5f * (fu[at(i, j - 1)] + fu[f]);
                if (i < kN - 1) adv += minf(qt, 0) * (wo[f + 1] - s) / dx;
                if (i > 0) adv -= maxf(qb, 0) * (wo[f - 1] - s) / dx;
                const float x = (float(i) + 0.5f) * dx - e.x;
                w[f] = speedOf(s, a, b, soft[1] * (mid.z + byX.z * x + byZ.z * z), soft[1] * (surface[b] - surface[a]) / dz, adv / maxf(0.5f * (d[a] + d[b]), 1e-4f), dz);
            }
        }
        // what goes over, in parts; no column gives more than it has
        std::fill(out, out + kN * kN, 0.0f);
        const float perU = h * dz / float(part), perW = h * dx / float(part);
        for (int j = 0; j < kN; ++j) for (int i = 1; i < kN; ++i) {
            const size_t f = at(i, j), a = cell(i - 1, j), b = cell(i, j);
            fu[f] = u[f] * passes(a, b, u[f]) * perU; out[u[f] > 0 ? a : b] += std::fabs(fu[f]);
        }
        for (int j = 1; j < kN; ++j) for (int i = 0; i < kN; ++i) {
            const size_t f = at(i, j), a = cell(i, j - 1), b = cell(i, j);
            fw[f] = w[f] * passes(a, b, w[f]) * perW; out[w[f] > 0 ? a : b] += std::fabs(fw[f]);
        }
        for (size_t k = 0; k < d.size(); ++k) { const float has = float(c[k]) * 0.999f; out[k] = out[k] > has ? has / out[k] : 1; }
        for (int j = 0; j < kN; ++j) for (int i = 1; i < kN; ++i) {
            const size_t f = at(i, j), a = cell(i - 1, j), b = cell(i, j);
            const int64_t q = int64_t(fu[f] * out[fu[f] > 0 ? a : b]); c[a] -= q; c[b] += q;
        }
        for (int j = 1; j < kN; ++j) for (int i = 0; i < kN; ++i) {
            const size_t f = at(i, j), a = cell(i, j - 1), b = cell(i, j);
            const int64_t q = int64_t(fw[f] * out[fw[f] > 0 ? a : b]); c[a] -= q; c[b] += q;
        }
        for (size_t k = 0; k < d.size(); ++k) d[k] = float(c[k]) * toDeep;
    }
    double sum = 0;
    for (int j = 0; j < kN; ++j) for (int i = 0; i < kN; ++i) {
        const float a = 0.5f * (u[at(i, j)] + u[at(i + 1, j)]), b = 0.5f * (w[at(i, j)] + w[at(i, j + 1)]);
        sum += double(d[cell(i, j)] * (a * a + b * b));
    }
    lively = std::sqrt(float(sum / double(mean)));
    if (lively < 0.003f && lengthSq(pull - rest) < 1e-3f) {
        if (++calm > 30) { std::fill(u.begin(), u.end(), 0.0f); std::fill(w.begin(), w.end(), 0.0f); lively = 0; }
    } else { calm = 0; rest = pull; }
}

void Swash::look(Vessel& v, float dt) {
    const float fades = 1 / (1 + dt / 0.9f), dries = dt / 45;
    for (int j = 0; j < kN; ++j) for (int i = 0; i < kN; ++i) {
        const size_t k = cell(i, j);
        float& s = v.stir[k];
        if (s > 0) { s *= fades; if (s < 1e-3f) s = 0; }
        v.damp[k] = v.deep[k] > 1.5e-4f ? 1.0f : maxf(0, v.damp[k] - dries);
    }
    if (calm > 30 || lively < 0.05f) return;
    // where a face stands steep it breaks: white by air, and the air goes with the water
    float old[kN * kN];
    std::copy(v.stir.begin(), v.stir.end(), old);
    for (int j = 0; j < kN; ++j) for (int i = 0; i < kN; ++i) {
        const size_t k = cell(i, j);
        if (v.deep[k] < 2e-3f) { v.stir[k] = 0; continue; }
        const float sx = (u[at(i + 1, j)] - u[at(i, j)]) / dx, sz = (w[at(i, j + 1)] - w[at(i, j)]) / dz;   // 1/s: narrows where negative
        const float breaks = maxf(0, -(sx + sz) - 4.0f) * minf(1, v.deep[k] * 40);
        const float a = 0.5f * (u[at(i, j)] + u[at(i + 1, j)]) * dt / dx, b = 0.5f * (w[at(i, j)] + w[at(i, j + 1)]) * dt / dz;
        const float fx = old[a > 0 ? cell(std::max(i - 1, 0), j) : cell(std::min(i + 1, kN - 1), j)], fz = old[b > 0 ? cell(i, std::max(j - 1, 0)) : cell(i, std::min(j + 1, kN - 1))];
        const float p = minf(std::fabs(a), 0.5f), q = minf(std::fabs(b), 0.5f);
        v.stir[k] = minf(1, old[k] * (1 - p - q) + fx * p + fz * q + breaks * dt * 0.5f);
    }
}

}  // namespace d3::phys::dim3
