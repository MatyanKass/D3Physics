// D3 Physics 3D: the air around a sheet that flutters, and gusts.
//
// Drag and lift of a flat plate make a flag stand still in the wind like a board. What makes it wave is the
// inertia of the air that has to follow every bend of the sheet: on the outside of a bend it is sucked away
// from it, so a bend grows while the wind carries it along. For a sheet y(s, t) that is the pressure
//     -M (d/dt + U d/ds)^2 y,   M = 2 rho / k for waves of wavenumber k (thin wing theory; Lighthill 1960;
//     M. Argentina, L. Mahadevan, "Fluid-flow-induced flutter of a flag", PNAS 102 (2005),
//     https://doi.org/10.1073/pnas.0408383102).
// The part M y'' is mass, and mass on the right side of an explicit step runs away. It is moved to the left, which
// leaves the sheet as heavy as it is and shrinks the push by M / (m + M): that is all of the model. What waves are too
// large lose to the drag across the sheet, 1/2 rho Cd |un| un (G. I. Taylor 1952), and the skin has a little friction.
#include <algorithm>
#include <cmath>

#include "soft_impl.h"

namespace d3::phys::dim3::soft {

using namespace simd;

namespace {
constexpr float kSkin = 0.02f;      // friction of both sides, as in the flag force of EN 1991-1-4, table 7.15
constexpr int kGusts = 5;
// Eddies: length in m, the way across which they turn, the way they lie. Their strength grows like the third root of the
// length (Kolmogorov). They drift with the wind; `own` lets them change on the way, turns per m.
struct Eddy { float length; Vec3 along, push; float own; };
constexpr Eddy kEddy[kGusts] = {
    {11.0f, {0.80f, 0.36f, 0.48f}, {0.60f, -0.48f, -0.64f}, 0.010f},
    {6.1f, {0.60f, -0.64f, 0.48f}, {-0.36f, 0.27f, 0.81f}, -0.021f},
    {3.3f, {-0.48f, 0.60f, 0.64f}, {0.64f, 0.75f, -0.22f}, 0.034f},
    {1.9f, {0.64f, 0.60f, -0.48f}, {0.36f, -0.67f, -0.36f}, -0.06f},
    {1.1f, {0.48f, -0.36f, -0.80f}, {-0.75f, 0.30f, -0.58f}, 0.09f},
};
// sin(2 pi t) by parabolas, good to 0.1 %
D3_INLINE F4 wave(F4 t) {
    t = t - floor(t + splat(0.5f));
    const F4 y = t * splat(8) - t * abs(t) * splat(16);
    return y + (y * abs(y) - y) * splat(0.225f);
}
}  // namespace

void buildAir(Object& o) {
    if (!(o.flutter > 0) || o.gridX <= 0) return;
    const int nx = o.gridX, ny = o.gridY;
    // differences over about a tenth of the sheet: the push grows with the wavenumber, and what is shorter than that is
    // held flat by the air's own inertia, not by the grid
    const float w = o.wide;
    const int reach = std::clamp(int(w * 0.24f / maxf(o.cell, 1e-6f) + 0.5f), 1, 16);
    const size_t size = o.x.size();
    for (auto* v : {&o.toL, &o.toR, &o.toU, &o.toD}) v->assign(size, int32_t(size) - 1);
    if (o.gx.size() != size) for (auto* v : {&o.gx, &o.gy, &o.gz}) v->assign(size, 0.0f);
    for (auto* v : {&o.bx, &o.by, &o.bz, &o.steep}) if (v->size() != size) v->assign(size, 0.0f);
    const auto whole = [&](int a, int b) {
        if (!o.torn) return true;
        int left = 0;
        for (int32_t k = o.triStart[size_t(a)]; k < o.triStart[size_t(a) + 1]; ++k) {
            const size_t t = size_t(o.triList[size_t(k)]);
            for (size_t j = 0; j < 3; ++j) left += int(o.tris[t * 3 + j]) == b && !o.triDead[t];
        }
        return left > 0;
    };
    for (int r = 0; r < ny; ++r) for (int c = 0; c < nx; ++c) {
        const int me = r * nx + c;
        const auto walk = [&](int step, int room) {
            int at = me;
            for (int k = 0; k < std::min(reach, room) && whole(at, at + step); ++k) at += step;
            return int32_t(at);
        };
        o.toL[size_t(me)] = walk(-1, c); o.toR[size_t(me)] = walk(1, nx - 1 - c);
        o.toU[size_t(me)] = walk(-nx, r); o.toD[size_t(me)] = walk(nx, ny - 1 - r);
    }
}

// The wind at every point of the sheet, once per step. drift: how far the air has come, m.
void feelGusts(Object& o, const Step& s) {
    const SoftParams& p = *s.params;
    const float speed = length(p.wind), rms = p.gusts * speed;
    if (!(rms > 0)) { std::fill(o.gx.begin(), o.gx.end(), p.wind.x); std::fill(o.gy.begin(), o.gy.end(), p.wind.y); std::fill(o.gz.begin(), o.gz.end(), p.wind.z); return; }
    F4 phase[kGusts], kx[kGusts], ky[kGusts], kz[kGusts];
    Vec3 push[kGusts];
    for (int e = 0; e < kGusts; ++e) {
        const Eddy& d = kEddy[e];
        const double k = 1.0 / double(d.length);
        double at = (double(d.along.x) * (o.origin.x - s.drift.x) + double(d.along.y) * (o.origin.y - s.drift.y) + double(d.along.z) * (o.origin.z - s.drift.z)) * k + s.blown * double(d.own);
        at -= std::floor(at);
        phase[e] = splat(float(at));
        const float f = 1.0f / d.length;
        kx[e] = splat(d.along.x * f); ky[e] = splat(d.along.y * f); kz[e] = splat(d.along.z * f);
        push[e] = d.push * (rms * 0.60f * det::cbrt(d.length));   // so that the five together have this rms along any one axis, about
    }
    for (size_t i = 0; i < size_t(o.n); i += 4) {
        const V3x4 x{load(&o.x[i]), load(&o.y[i]), load(&o.z[i])};
        V3x4 u = splat3(p.wind.x, p.wind.y, p.wind.z);
        for (int e = 0; e < kGusts; ++e) u = u + splat3(push[e].x, push[e].y, push[e].z) * wave(phase[e] + x.x * kx[e] + x.y * ky[e] + x.z * kz[e]);
        store(&o.gx[i], u.x); store(&o.gy[i], u.y); store(&o.gz[i], u.z);
    }
}

// The air on the sheet for a sub-step: what it adds to the speed goes to bx, by, bz.
void airOn(Object& o, const Step& s, float h) {
    const float rho = s.params->airDensity;
    const float heavy = o.perArea, air = 0.4f * rho * o.wide, share = o.flutter * air / (heavy + air);
    const V3x4 none = splat3(0, 0, 0);
    // how the wind comes to the sheet as a whole: only that makes lift, a wave does not
    F4 sum = zero(), all = zero();
    for (size_t i = 0; i < size_t(o.n); i += 4) {
        const V3x4 n{load(&o.nx[i]), load(&o.ny[i]), load(&o.nz[i])}, w{load(&o.gx[i]), load(&o.gy[i]), load(&o.gz[i])}, v{load(&o.vx[i]), load(&o.vy[i]), load(&o.vz[i])};
        const F4 vn = dot(v, n), wn = dot(w, n), a = load(&o.area[i]);
        store(&o.steep[i], wn - vn - vn);
        sum += (wn - vn) * a;
        all += a;
    }
    const auto put = [](F4 v) { return lane(v, 0) + lane(v, 1) + lane(v, 2) + lane(v, 3); };
    const F4 mean = splat(put(sum) / maxf(put(all), 1e-12f));
    const F4 across = splat(0.5f * rho * o.def.drag * h), lift = splat(0.5f * rho * o.def.drag * clampf(o.def.lift, 0, 1) * h), skin = splat(0.5f * rho * kSkin * h);
    const F4 bend = splat(share * h), one = splat(1), tiny = splat(1e-12f), most = splat(0.5f / h);
    const float *X = o.x.data(), *Y = o.y.data(), *Z = o.z.data();
    for (size_t i = 0; i < size_t(o.n); i += 4) {
        const V3x4 n{load(&o.nx[i]), load(&o.ny[i]), load(&o.nz[i])}, w{load(&o.gx[i]), load(&o.gy[i]), load(&o.gz[i])}, v{load(&o.vx[i]), load(&o.vy[i]), load(&o.vz[i])};
        const V3x4 u = w - v;
        const F4 un = dot(u, n), k = load(&o.area[i]) * load(&o.w[i]);
        const V3x4 flat = u - n * un;
        const F4 speed = sqrt(dot(u, u));
        // along the sheet, in points per second, times the difference of `steep`
        const auto part = [&](const int32_t* lo, const int32_t* hi) {
            const V3x4 d = V3x4{pick(X, hi), pick(Y, hi), pick(Z, hi)} - V3x4{pick(X, lo), pick(Y, lo), pick(Z, lo)};
            const F4 c = dot(flat, d) / max(dot(d, d), tiny);
            return max(-most, min(most, c)) * (pick(o.steep.data(), hi) - pick(o.steep.data(), lo));
        };
        const F4 grow = bend * (part(&o.toL[i], &o.toR[i]) + part(&o.toU[i], &o.toD[i]));
        const F4 c1 = across * k * abs(un), c2 = skin * k * sqrt(dot(flat, flat));
        const V3x4 dv = n * (c1 * un / (one + c1) + lift * k * speed * mean / (one + lift * k * speed) + grow) + flat * (c2 / (one + c2));
        const V3x4 ok = select(load(&o.w[i]) > zero(), dv, none);
        store(&o.bx[i], ok.x); store(&o.by[i], ok.y); store(&o.bz[i], ok.z);
    }
}

}  // namespace d3::phys::dim3::soft
