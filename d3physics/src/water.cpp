#include "d3/physics/water.h"

#include <algorithm>
#include <cmath>

#include "d3/core/detmath.h"
#include "d3/core/hash.h"
#include "d3/core/simd.h"

namespace d3::phys {

using namespace simd;

namespace {
constexpr float kDry = 1e-5f;  // m: thinner than this is a dry bottom (numerical guard, not a tunable)
inline float largest(F4 a) { return std::max(std::max(lane(a, 0), lane(a, 1)), std::max(lane(a, 2), lane(a, 3))); }
inline float smallest(F4 a) { return std::min(std::min(lane(a, 0), lane(a, 1)), std::min(lane(a, 2), lane(a, 3))); }
constexpr int kFrictionEvery = 5;  // sub-steps: friction follows depth and speed slowly, and costs four divisions
}

void WaterTank::init(const WaterTankDesc& d) {
    d_ = d;
    if (!(d_.sizeX > 0 && d_.sizeX < 1e6f)) d_.sizeX = WaterTankDesc{}.sizeX;
    if (!(d_.sizeZ > 0 && d_.sizeZ < 1e6f)) d_.sizeZ = WaterTankDesc{}.sizeZ;
    if (!(d_.restDepth >= 0 && d_.restDepth < 1e4f)) d_.restDepth = WaterTankDesc{}.restDepth;
    d_.nx = std::clamp(d_.nx, 2, 4096);
    d_.nz = std::clamp(d_.nz, 2, 4096);
    dx_ = d_.sizeX / float(d_.nx);
    dz_ = d_.sizeZ / float(d_.nz);
    // Rows carry kPad floats in front and enough behind for whole groups of four, so that the loops
    // need no remainders and may look over the edge.
    stride_ = size_t(kPad + ((d_.nx + 4) & ~3) + 2 * kPad);
    const size_t n = stride_ * size_t(d_.nz), faces = stride_ * size_t(d_.nz + 1);
    h_.assign(n, d_.restDepth);
    for (std::vector<float>* v : {&r_, &rv_, &dh_, &src_, &nextR_}) v->assign(n, 0.0f);
    for (std::vector<float>* v : {&u_, &w_, &su_, &sw_, &fu_, &fw_}) v->assign(faces, 0.0f);
    flux_.assign(stride_ * 8, 0.0f);
    rowMin_.assign(size_t(d_.nz), d_.restDepth);
    shown_.assign(size_t(d_.nx) * size_t(d_.nz), d_.restDepth);
    first_ = true;
    maxSpeed_ = 0;
    time_ = 0;
    lag_ = 0;
    lastSubsteps_ = 0;
    prevG_ = vec3(0, -9.81f, 0);
    prevYaw_ = 0;
    rng_ = Rng(20261127);
    drops_.clear();
}

void WaterTank::reset() { init(d_); }

float WaterTank::volume() const {
    double s = 0;
    for (int j = 0; j < d_.nz; ++j) for (int i = 0; i < d_.nx; ++i) s += h_[at(i, j)];
    s *= double(dx_) * dz_;
    for (const Droplet& d : drops_) s += 4.18879 * double(d.r) * d.r * d.r;
    return float(s);
}

float WaterTank::kineticEnergy() const {
    double e = 0;
    for (int j = 0; j < d_.nz; ++j)
        for (int i = 0; i < d_.nx; ++i) {
            const float uc = 0.5f * (u_[at(i, j)] + u_[at(i + 1, j)]), wc = 0.5f * (w_[at(i, j)] + w_[at(i, j + 1)]);
            e += 0.5 * h_[at(i, j)] * (uc * uc + wc * wc);
        }
    return float(e * dx_ * dz_);
}

void WaterTank::poke(float x, float z, float radius, float depthChange) {
    if (!(radius > 0) || !std::isfinite(x + z + depthChange)) return;
    const int nx = d_.nx, nz = d_.nz;
    double removed = 0;
    for (int j = 0; j < nz; ++j)
        for (int i = 0; i < nx; ++i) {
            float px = (float(i) + 0.5f) * dx_ - d_.sizeX * 0.5f - x, pz = (float(j) + 0.5f) * dz_ - d_.sizeZ * 0.5f - z;
            float q = (px * px + pz * pz) / (radius * radius);
            if (q >= 1) continue;
            float k = (1 - q) * (1 - q);
            float& h = H(i, j);
            float nh = std::max(kDry, h - depthChange * k);
            removed += h - nh;
            h = nh;
        }
    const float add = float(removed / (double(nx) * nz));  // displaced water goes everywhere else
    for (int j = 0; j < nz; ++j) for (int i = 0; i < nx; ++i) H(i, j) += add;
}

// Bottom friction as a damping factor per face for sub-steps of dt; 0 at walls and in the margins.
void WaterTank::friction(float dt) {
    const int nx = d_.nx, nz = d_.nz;
    const F4 half = splat(0.5f), one = splat(1), thin = splat(1e-3f), step = splat(dt);
    const F4 base = splat(p_.frictionBase), viscous = splat(p_.frictionViscous), turbulent = splat(p_.frictionTurbulent);
    auto row = [&](const float* hl, const float* hr, const float* v, float* f, int n) {
        for (int i = 0; i < n; i += 4) {
            const F4 rh = one / max(half * (loadu(hl + i) + loadu(hr + i)), thin);
            storeu(f + i, one / (one + step * (base + rh * (viscous * rh + turbulent * abs(loadu(v + i))))));  // viscous bottom + turbulent drag
        }
        for (int i = nx; i < nx + kPad; ++i) f[i] = 0;
    };
    for (int j = 0; j < nz; ++j) {
        row(&h_[at(-1, j)], &h_[at(0, j)], &u_[at(0, j)], &fu_[at(0, j)], nx + 1);
        fu_[at(0, j)] = 0;
        if (j > 0) row(&h_[at(0, j - 1)], &h_[at(0, j)], &w_[at(0, j)], &fw_[at(0, j)], nx);
    }
}

// Acceleration of every face by what is not pressure: advection (upwind) and the forces of the
// turning frame about +Y: centrifugal, Euler, and Coriolis (tiny at these speeds, kept anyway).
void WaterTank::advection(float ax, float az, float yawRate, float yawAccel) {
    const int nx = d_.nx, nz = d_.nz;
    const float hx = d_.sizeX * 0.5f, hz = d_.sizeZ * 0.5f, w2 = yawRate * yawRate;
    const F4 o = zero(), quarter = splat(0.25f), four = splat(4), dx = splat(dx_), ramp = set(0, 1, 2, 3);
    const F4 idx = splat(1 / dx_), idz = splat(1 / dz_), cor = splat(2 * yawRate), spin = splat(w2), turn = splat(yawAccel);
    for (int j = 0; j <= nz; ++j) { w_[at(-1, j)] = w_[at(0, j)]; w_[at(nx, j)] = w_[at(nx - 1, j)]; }  // no slope across a wall
    for (int j = 0; j < nz; ++j) {
        const float *w0 = &w_[at(0, j)], *w1 = &w_[at(0, j + 1)];
        const float *u = &u_[at(0, j)], *ub = j > 0 ? &u_[at(0, j - 1)] : u, *ua = j < nz - 1 ? &u_[at(0, j + 1)] : u;
        float* s = &su_[at(0, j)];
        const F4 body = splat(ax - yawAccel * ((float(j) + 0.5f) * dz_ - hz) - w2 * hx);
        F4 fi = ramp;
        for (int i = 0; i <= nx; i += 4, fi += four) {
            const F4 c = loadu(u + i), wc = quarter * (loadu(w0 + i - 1) + loadu(w0 + i) + loadu(w1 + i - 1) + loadu(w1 + i));
            const F4 du = select(c > o, c - loadu(u + i - 1), loadu(u + i + 1) - c) * idx;
            const F4 dv = select(wc > o, c - loadu(ub + i), loadu(ua + i) - c) * idz;
            storeu(s + i, body + spin * (fi * dx) + cor * wc - c * du - wc * dv);
        }
        if (j == 0) continue;
        const float *u0 = ub, *w = w0, *wb = &w_[at(0, j - 1)], *wa = w1;
        s = &sw_[at(0, j)];
        const F4 push = splat(az + w2 * (float(j) * dz_ - hz) + yawAccel * (0.5f * dx_ - hx));
        fi = ramp;
        for (int i = 0; i < nx; i += 4, fi += four) {
            const F4 c = loadu(w + i), uc = quarter * (loadu(u0 + i) + loadu(u0 + i + 1) + loadu(u + i) + loadu(u + i + 1));
            const F4 dv = select(c > o, c - loadu(wb + i), loadu(wa + i) - c) * idz;
            const F4 du = select(uc > o, c - loadu(w + i - 1), loadu(w + i + 1) - c) * idx;
            storeu(s + i, push + turn * (fi * dx) - cor * uc - c * dv - uc * du);
        }
    }
}

namespace {
struct WaveNumbers { F4 dt, gx, gz, vmax, idx, idz; };

// New speeds v and the flux through each face (m/s, already divided by the cell width: a rate of
// depth) from the depths hl, hr on its two sides. Returns the largest |v|.
template <bool Dry>
D3_INLINE F4 faces(const WaveNumbers& q, F4 g, F4 inv, const float* hl, const float* hr, const float* s, const float* f, float* v, float* flux, int n) {
    const F4 o = zero(), dry = splat(kDry);
    F4 most = o;
    for (int i = 0; i < n; i += 4) {
        const F4 a = loadu(hl + i), b = loadu(hr + i);
        F4 x = (loadu(v + i) + q.dt * (loadu(s + i) + g * (a - b))) * loadu(f + i);
        if (Dry) x = select(((a <= dry) & (x > o)) | ((b <= dry) & (x < o)), o, x);  // a dry cell has nothing to give
        x = clamp(x, -q.vmax, q.vmax);
        storeu(v + i, x);
        storeu(flux + i, x * inv * select(x > o, a, b));
        most = max(most, abs(x));
    }
    return most;
}
}  // namespace

// One sub-step of the long waves: pressure moves the faces, the faces move the water. The three
// stages (speeds, limiter, depths) follow each other two rows apart, so all of it stays in the
// first-level cache. last: also write down dh/dt.
void WaterTank::waveStep(float dt, float g, bool last) {
    const int nx = d_.nx, nz = d_.nz;
    // the speed limit keeps the explicit scheme inside its CFL bound whatever the input
    const float vmax = 0.45f * std::min(dx_, dz_) / dt;
    const WaveNumbers q{splat(dt), splat(g / dx_), splat(g / dz_), splat(vmax), splat(1 / dx_), splat(1 / dz_)};
    const F4 o = zero(), one = splat(1), step = splat(dt);
    float* const fx = flux_.data() + kPad;               // rows j % 4 of the flux along x ...
    float* const fz = fx + 4 * stride_;                  // ... and along z (face j is below row j)
    float speed[4] = {}, fast = 0;
    auto drain = [&](int j) {  // no cell gives away more than it holds
        const float *h = &h_[at(0, j)];
        float *x = fx + size_t(j & 3) * stride_, *b = fz + size_t(j & 3) * stride_, *t = fz + size_t((j + 1) & 3) * stride_;
        float carry = 1;  // the share of the cell to the left
        for (int i = 0; i <= nx; i += 4) {
            const F4 l = loadu(x + i), r = loadu(x + i + 1), d = loadu(b + i), u = loadu(t + i), have = loadu(h + i);
            const F4 out = step * (max(o, -l) + max(o, r) + max(o, -d) + max(o, u));
            const F4 k = select(out > have, have / out, one);
            const F4 left = set(carry, lane(k, 0), lane(k, 1), lane(k, 2));
            carry = lane(k, 3);
            storeu(b + i, select(d < o, d * k, d));
            storeu(t + i, select(u > o, u * k, u));
            // face i belongs to cell i when the water leaves to the left, else to cell i - 1; r above
            // is still unscaled because the next group is written later
            storeu(x + i, l * select(l < o, k, left));
        }
    };
    auto fill = [&](int j) {
        const float *x = fx + size_t(j & 3) * stride_, *b = fz + size_t(j & 3) * stride_, *t = fz + size_t((j + 1) & 3) * stride_;
        float *h = &h_[at(0, j)], *rate = &dh_[at(0, j)];
        F4 least = splat(1e30f);
        for (int i = 0; i < nx; i += 4) {
            const F4 d = (loadu(x + i) - loadu(x + i + 1)) + (loadu(b + i) - loadu(t + i)), n = max(o, loadu(h + i) + step * d);
            storeu(h + i, n);
            least = min(least, n);
            if (last) storeu(rate + i, d);
        }
        rowMin_[size_t(j)] = smallest(least);
    };
    std::fill(fz, fz + nx + kPad, 0.0f);  // the wall below row 0
    for (int j = 0; j < nz + 2; ++j) {
        if (j < nz) {
            const float* h = &h_[at(0, j)];
            const bool dry = rowMin_[size_t(j)] <= kDry;
            float *x = fx + size_t(j & 3) * stride_, *z = fz + size_t(j & 3) * stride_;
            float *u = &u_[at(0, j)], *w = &w_[at(0, j)];
            const F4 mu = dry ? faces<true>(q, q.gx, q.idx, h - 1, h, &su_[at(0, j)], &fu_[at(0, j)], u, x, nx + 1)
                              : faces<false>(q, q.gx, q.idx, h - 1, h, &su_[at(0, j)], &fu_[at(0, j)], u, x, nx + 1);
            float mw = 0;
            if (j > 0) {
                const float* hb = &h_[at(0, j - 1)];
                mw = largest(dry || rowMin_[size_t(j) - 1] <= kDry ? faces<true>(q, q.gz, q.idz, hb, h, &sw_[at(0, j)], &fw_[at(0, j)], w, z, nx)
                                                                    : faces<false>(q, q.gz, q.idz, hb, h, &sw_[at(0, j)], &fw_[at(0, j)], w, z, nx));
            }
            const float m = largest(mu);
            fast = std::max(fast, std::max(m, mw));
            speed[j & 3] = 2 * m / dx_ + mw / dz_;
            if (j > 0) speed[(j - 1) & 3] += mw / dz_;
        } else if (j == nz) {
            std::fill(fz + size_t(j & 3) * stride_, fz + size_t(j & 3) * stride_ + nx + kPad, 0.0f);  // the wall above the last row
        }
        // upwind: the outflow of a cell is its own depth times the sum of the speeds; below one cell
        // per step there is nothing to limit
        if (j >= 1 && j <= nz && speed[(j - 1) & 3] * dt > 0.999f) drain(j - 1);
        if (j >= 2) fill(j - 2);
    }
    maxSpeed_ = fast;
}

// Source of the ripples: the part of dh/dt a cell does not share with its neighbourhood (steep fronts,
// wall slaps).
void WaterTank::rippleSource() {
    const int nx = d_.nx, nz = d_.nz;
    const F4 quarter = splat(0.25f), gain = splat(p_.rippleSource);
    for (int j = 0; j < nz; ++j) {
        float* d = &dh_[at(0, j)];
        d[-2] = d[-1] = d[0];
        d[nx] = d[nx + 1] = d[nx - 1];
    }
    for (int j = 0; j < nz; ++j) {
        const float *d = &dh_[at(0, j)], *b = &dh_[at(0, std::max(j - 2, 0))], *a = &dh_[at(0, std::min(j + 2, nz - 1))];
        float* s = &src_[at(0, j)];
        for (int i = 0; i < nx; i += 4) storeu(s + i, gain * (loadu(d + i) - quarter * (loadu(d + i - 2) + loadu(d + i + 2) + loadu(b + i) + loadu(a + i))));
    }
}

void WaterTank::rippleStep(float dt, float jolt) {
    const int nx = d_.nx, nz = d_.nz;
    const float c2 = p_.rippleSpeed * p_.rippleSpeed;
    const F4 kx = splat(c2 / (dx_ * dx_)), kz = splat(c2 / (dz_ * dz_)), restore = splat(p_.rippleRestore), step = splat(dt);
    const F4 damp = splat(1.0f / (1.0f + dt * p_.rippleDamping)), top = splat(p_.rippleMaxHeight), film = splat(4 * kDry), two = splat(2);
    if (jolt > 0)
        for (int j = 0; j < nz; ++j) for (int i = 0; i < nx; ++i) rv_[at(i, j)] += jolt * (rng_.uniform() - 0.5f);
    double mean = 0;
    for (int j = 0; j < nz; ++j) {
        float *r = &r_[at(0, j)], *v = &rv_[at(0, j)], *next = &nextR_[at(0, j)];
        const float *b = j > 0 ? r - stride_ : r, *a = j < nz - 1 ? r + stride_ : r, *s = &src_[at(0, j)], *h = &h_[at(0, j)];
        r[-1] = r[0];
        r[nx] = r[nx - 1];
        for (int i = 0; i < nx; i += 4) {
            const F4 c = loadu(r + i), c2x = two * c;
            const F4 pull = kx * (loadu(r + i - 1) + loadu(r + i + 1) - c2x) + kz * (loadu(b + i) + loadu(a + i) - c2x);
            const M4 wet = loadu(h + i) > film;
            const F4 nv = maskz(wet, (loadu(v + i) + step * (pull + loadu(s + i) - restore * c)) * damp);  // the restoring term keeps the mean near zero
            const F4 nr = maskz(wet, clamp(c + step * nv, -top, top));
            storeu(v + i, nv);
            storeu(next + i, nr);
        }
        for (int i = nx; i < nx + kPad; ++i) next[i] = v[i] = 0;
        F4 sum = zero();
        for (int i = 0; i < nx; i += 4) sum += loadu(next + i);
        mean += double(lane(sum, 0)) + lane(sum, 1) + lane(sum, 2) + lane(sum, 3);
    }
    const F4 m = splat(float(mean / (double(nx) * nz)));
    for (int j = 0; j < nz; ++j) {
        float* r = &nextR_[at(0, j)];
        for (int i = 0; i < nx; i += 4) storeu(r + i, loadu(r + i) - m);
    }
    r_.swap(nextR_);
}

void WaterTank::step(float dt, vec3 gravity, float yawRate) {
    if (!(dt > 0)) return;
    dt = std::min(dt, 0.05f);
    if (!std::isfinite(gravity.x + gravity.y + gravity.z)) gravity = prevG_;  // a broken sensor: go on as before
    if (!std::isfinite(yawRate)) yawRate = prevYaw_;
    if (first_) { prevG_ = gravity; prevYaw_ = yawRate; first_ = false; }
    // Effective gravity pressing the water onto the bottom. In free fall (or when the
    // container is pulled down faster than gravity) it tends to zero: the heightfield
    // cannot leave the bottom, so keep a small positive value and let the surface float.
    float g = clampf(-gravity.y, p_.minGravity, p_.maxGravity);
    float ax = clampf(gravity.x, -40.0f, 40.0f), az = clampf(gravity.z, -40.0f, 40.0f);
    yawRate = clampf(yawRate, -12.0f, 12.0f);
    float yawAccel = clampf((yawRate - prevYaw_) / dt, -150.0f, 150.0f);
    vec3 dg = gravity - prevG_;
    float jolt = length(dg);  // m/s^2 change over this step
    prevG_ = gravity;
    prevYaw_ = yawRate;

    float hmax = 0;
    for (int j = 0; j < d_.nz; ++j) {
        F4 lo = splat(1e30f), hi = zero();
        for (int i = 0; i < d_.nx; i += 4) { const F4 h = loadu(&h_[at(i, j)]); lo = min(lo, h); hi = max(hi, h); }
        rowMin_[size_t(j)] = smallest(lo);
        hmax = std::max(hmax, largest(hi));
    }
    const float cell = std::min(dx_, dz_);
    float c = std::sqrt(g * std::max(hmax, 1e-3f)) + maxSpeed_;
    float dtMax = p_.cfl * cell / c;
    int n = std::clamp(int(std::ceil(dt / dtMax)), 1, std::max(d_.maxSubsteps, 1));
    float sdt = std::min(dt / float(n), dtMax);  // past the cap the water runs in slow motion rather than blow up
    lag_ += std::max(0.0f, dt - sdt * float(n));  // ...and says so
    lastSubsteps_ = n;
    for (int k = 0; k < n; ++k) {
        if (k % kFrictionEvery == 0) friction(sdt);
        advection(ax, az, yawRate, yawAccel);
        waveStep(sdt, g, k == n - 1);
    }

    // ripples: fixed small step for the faster of the two wave families
    float rdtMax = 0.4f * cell / p_.rippleSpeed;
    int rn = std::clamp(int(std::ceil(dt / rdtMax)), 1, 16);
    float jo = jolt > p_.joltThreshold ? std::min(jolt, 40.0f) * p_.joltGain : 0.0f;  // a jolt roughens the whole surface
    rippleSource();
    for (int k = 0; k < rn; ++k) rippleStep(dt / float(rn), k == 0 ? jo : 0.0f);
    time_ += dt;
    spray(dt, gravity);
    publish();
}

// ---- Droplets -------------------------------------------------------------------
// The height field cannot leave the bottom or overturn. Water that would is handed to
// ballistic droplets: where the surface shoots up faster than it can stay attached
// (wall slaps, colliding fronts), and everywhere when the effective gravity points away
// from the bottom (the tray is yanked down or tossed). Droplets fly in the tray frame
// under the same effective gravity, bounce off the glass, and give their water back
// where they land. Volume moves between the two representations, none is lost.
float WaterTank::takeWater(int ci, int cj, float want) {
    const int nx = d_.nx, nz = d_.nz;
    const float cellArea = dx_ * dz_;
    // taken evenly from a disc around the cell, so no pit is left behind
    float got = 0;
    const int rad = 3;
    float sum = 0;
    for (int j = cj - rad; j <= cj + rad; ++j)
        for (int i = ci - rad; i <= ci + rad; ++i)
            if (i >= 0 && j >= 0 && i < nx && j < nz) sum += H(i, j);
    if (sum <= 0) return 0;
    float k = std::min(want / (sum * cellArea), 0.5f);
    for (int j = cj - rad; j <= cj + rad; ++j)
        for (int i = ci - rad; i <= ci + rad; ++i)
            if (i >= 0 && j >= 0 && i < nx && j < nz) {
                float take = H(i, j) * k;
                H(i, j) -= take;
                got += take * cellArea;
            }
    return got;
}

void WaterTank::emit(int i, int j, float volume, vec3 vel) {
    if (drops_.size() >= kMaxDroplets || volume <= 0) return;
    float got = takeWater(i, j, volume);
    if (got < 2e-9f) { // not worth a droplet: give it back
        H(i, j) += got / (dx_ * dz_);
        return;
    }
    Droplet d;
    d.r = det::cbrt(got * 0.2387324f);  // V = 4/3 pi r^3
    d.p = vec3((i + 0.5f) * dx_ - d_.sizeX * 0.5f, H(i, j) + d.r, (j + 0.5f) * dz_ - d_.sizeZ * 0.5f);
    d.v = vel;
    drops_.push_back(d);
}

void WaterTank::spray(float dt, vec3 gravity) {
    const int nx = d_.nx, nz = d_.nz;
    const float cellArea = dx_ * dz_;
    const float hx = d_.sizeX * 0.5f, hz = d_.sizeZ * 0.5f;
    auto cellVel = [&](int i, int j) {
        return vec3(0.5f * (U(i, j) + U(i + 1, j)), 0.0f, 0.5f * (W(i, j) + W(i, j + 1)));
    };
    // 1. Surface shooting up: wall slaps and colliding fronts throw droplets.
    // Judged on 4x4 blocks: a whole patch rising together is a real jet; a single cell
    // refilling a dent is not.
    for (int j = 0; j + 4 <= nz; j += 4)
        for (int i = 0; i + 4 <= nx; i += 4) {
            float rise = 0, depth = 0;
            for (int jj = 0; jj < 4; ++jj)
                for (int ii = 0; ii < 4; ++ii) { rise += dh_[at(i + ii, j + jj)]; depth += H(i + ii, j + jj); }
            rise *= 1.0f / 16.0f;
            depth *= 1.0f / 16.0f;
            if (rise < p_.sprayRise || depth < p_.sprayMinDepth) continue;
            float p = (rise - p_.sprayRise) * p_.sprayRate * dt;   // chance per block per step
            int count = int(p) + (rng_.uniform() < p - float(int(p)) ? 1 : 0);
            for (int k = 0; k < std::min(count, 3); ++k) {
                int ci = i + int(rng_.uniform() * 3.99f), cj = j + int(rng_.uniform() * 3.99f);
                float r = rng_.range(0.0012f, 0.0036f);
                // One draw per statement: the order in which function arguments are
                // evaluated is up to the compiler (GCC and Clang differ), statements are not.
                float jx = rng_.range(-0.3f, 0.3f);
                float jy = rise * rng_.range(1.6f, 3.0f) + 0.35f;
                float jz = rng_.range(-0.3f, 0.3f);
                vec3 v = cellVel(ci, cj) * 0.6f + vec3(jx, jy, jz);
                emit(ci, cj, 4.18879f * r * r * r, v);
            }
        }
    // 2. Effective gravity pointing up, away from the bottom: the water lifts off.
    float up = gravity.y;  // > 0: "gravity" pulls towards the open top
    if (up > p_.liftoffGravity) {
        // fraction of the water that detaches during this step
        float frac = clampf(up * dt * 0.9f, 0.0f, 0.5f);
        int tries = int(frac * float(nx * nz) / 9.0f) + 1;
        for (int k = 0; k < tries && drops_.size() < kMaxDroplets; ++k) {
            int i = int(rng_.uniform() * float(nx)) % nx, j = int(rng_.uniform() * float(nz)) % nz;
            if (H(i, j) < 0.002f) continue;
            float r = rng_.range(0.003f, 0.0075f);   // blobs rather than mist: the bulk goes up
            float jx = rng_.range(-0.15f, 0.15f);
            float jy = rng_.range(0.0f, 0.25f);
            float jz = rng_.range(-0.15f, 0.15f);
            vec3 v = cellVel(i, j) + vec3(jx, jy, jz);
            emit(i, j, 4.18879f * r * r * r, v);
        }
    }
    // 3. Fly, bounce off the glass, land.
    const float drag = p_.dropletDrag;
    size_t w = 0;
    for (size_t k = 0; k < drops_.size(); ++k) {
        Droplet d = drops_[k];
        d.v += (gravity - d.v * drag) * dt;
        d.p += d.v * dt;
        // walls (the glass is taken to continue upwards: nothing is spilled)
        if (d.p.x < -hx + d.r) { d.p.x = -hx + d.r; d.v.x = std::fabs(d.v.x) * p_.wallBounce; }
        if (d.p.x > hx - d.r) { d.p.x = hx - d.r; d.v.x = -std::fabs(d.v.x) * p_.wallBounce; }
        if (d.p.z < -hz + d.r) { d.p.z = -hz + d.r; d.v.z = std::fabs(d.v.z) * p_.wallBounce; }
        if (d.p.z > hz - d.r) { d.p.z = hz - d.r; d.v.z = -std::fabs(d.v.z) * p_.wallBounce; }
        // a lid a little above the rim (the phone's screen in tray mode)
        float lid = d_.wallHeight * p_.lidHeight;
        if (d.p.y > lid - d.r) { d.p.y = lid - d.r; d.v.y = -std::fabs(d.v.y) * p_.lidBounce; d.v.x *= 0.7f; d.v.z *= 0.7f; }
        int i = std::clamp(int((d.p.x + hx) / dx_), 0, nx - 1), j = std::clamp(int((d.p.z + hz) / dz_), 0, nz - 1);
        float surf = H(i, j);
        d.life += dt;
        bool land = d.p.y - d.r * 0.5f <= surf && (d.v.y <= 0 || d.life > 0.05f) && up <= p_.liftoffGravity;
        if (d.p.y < d.r) { d.p.y = d.r; if (up <= p_.liftoffGravity) land = true; else d.v.y = std::fabs(d.v.y) * 0.2f; }
        if (land || d.life > p_.dropletMaxLife) {
            float vol = 4.18879f * d.r * d.r * d.r;
            // spread over a small disc; the impact dents the surface and rings out
            int rad = std::clamp(int(d.r * 1.5f / dx_), 1, 4);
            int cnt = 0;
            for (int jj = j - rad; jj <= j + rad; ++jj)
                for (int ii = i - rad; ii <= i + rad; ++ii)
                    if (ii >= 0 && jj >= 0 && ii < nx && jj < nz) ++cnt;
            for (int jj = j - rad; jj <= j + rad; ++jj)
                for (int ii = i - rad; ii <= i + rad; ++ii)
                    if (ii >= 0 && jj >= 0 && ii < nx && jj < nz) {
                        H(ii, jj) += vol / (cellArea * float(cnt));
                        rv_[at(ii, jj)] += clampf(d.v.y, -3.0f, 0.0f) * 0.05f * (d.r / 0.003f);
                    }
            continue;
        }
        drops_[w++] = d;
    }
    drops_.resize(w);
}

void WaterTank::publish() {
    const F4 fade = splat(1 / 0.004f), one = splat(1), top = splat(d_.wallHeight), o = zero();
    for (int j = 0; j < d_.nz; ++j) {
        const float *h = &h_[at(0, j)], *r = &r_[at(0, j)];
        float* out = &shown_[size_t(j) * size_t(d_.nx)];
        auto surface = [&](int i) {
            const F4 a = loadu(h + i);
            return clamp(a + loadu(r + i) * clamp(a * fade, o, one), o, top);  // no ripples on a film of water
        };
        int i = 0;
        for (; i + 4 <= d_.nx; i += 4) storeu(out + i, surface(i));
        if (i < d_.nx) { const F4 rest = surface(i); for (int k = 0; i < d_.nx; ++i, ++k) out[i] = lane(rest, k); }
    }
}

void WaterTank::profileX(std::vector<float>& maxOut, std::vector<float>& meanOut) const {
    maxOut.assign(size_t(d_.nx), 0.0f);
    meanOut.assign(size_t(d_.nx), 0.0f);
    for (int j = 0; j < d_.nz; ++j)
        for (int i = 0; i < d_.nx; ++i) {
            float v = shown_[size_t(j) * d_.nx + i];
            maxOut[size_t(i)] = std::max(maxOut[size_t(i)], v);
            meanOut[size_t(i)] += v / float(d_.nz);
        }
}

uint64_t WaterTank::stateHash() const {
    StateHash s;
    s.i32(d_.nx); s.i32(d_.nz);
    for (const std::vector<float>* v : {&h_, &u_, &w_, &r_, &rv_, &dh_}) {  // without the margins
        const int rows = v == &w_ ? d_.nz + 1 : d_.nz, count = v == &u_ ? d_.nx + 1 : d_.nx;
        for (int j = 0; j < rows; ++j) for (int i = 0; i < count; ++i) s.f32((*v)[at(i, j)]);
    }
    s.u64(drops_.size());
    for (const Droplet& d : drops_) {
        s.f32(d.p.x); s.f32(d.p.y); s.f32(d.p.z);
        s.f32(d.v.x); s.f32(d.v.y); s.f32(d.v.z);
        s.f32(d.r); s.f32(d.life);
    }
    s.f32(prevG_.x); s.f32(prevG_.y); s.f32(prevG_.z); s.f32(prevYaw_);
    s.u8(first_ ? 1 : 0);
    s.f32(maxSpeed_); s.f32(time_); s.f32(lag_);
    s.u64(rng_.state);
    return s.value();
}

void WaterTank::registerProperties(PropertyRegistry& reg, const std::string& prefix) {
#define D3_X(name, def, units, lo, hi, origin, desc) \
    reg.addFloat(prefix + #name, &p_.name, units, lo, hi, desc, PropOrigin::origin);
    D3_WATER_PARAMS(D3_X)
#undef D3_X
    auto ro = [&](const char* name, PropType t, const char* units, const char* desc, std::function<double()> g,
                  bool sim = true) { reg.addReadOnly(prefix + name, t, units, desc, std::move(g), sim); };
    ro("grid/sizeX", PropType::Float, "m", "Inner length of the bottom along X", [this] { return double(d_.sizeX); });
    ro("grid/sizeZ", PropType::Float, "m", "Inner length of the bottom along Z", [this] { return double(d_.sizeZ); });
    ro("grid/nx", PropType::Int, "cells", "Cells along X", [this] { return double(d_.nx); });
    ro("grid/nz", PropType::Int, "cells", "Cells along Z", [this] { return double(d_.nz); });
    ro("grid/restDepth", PropType::Float, "m", "Water depth when level", [this] { return double(d_.restDepth); });
    ro("grid/wallHeight", PropType::Float, "m", "Wall height; the shown surface never climbs above it", [this] { return double(d_.wallHeight); });
    ro("grid/maxSubsteps", PropType::Int, "1", "Sub-step cap per step; past it the water lags", [this] { return double(d_.maxSubsteps); });
    ro("stats/volume", PropType::Float, "m^3", "Height field + droplets in flight", [this] { return double(volume()); });
    ro("stats/kineticEnergy", PropType::Float, "J/(kg/m^3)", "Kinetic energy per unit density", [this] { return double(kineticEnergy()); });
    ro("stats/maxSpeed", PropType::Float, "m/s", "Fastest face velocity after the last sub-step", [this] { return double(maxSpeed_); });
    ro("stats/droplets", PropType::Int, "1", "Droplets in flight", [this] { return double(drops_.size()); });
    ro("stats/substeps", PropType::Int, "1", "Sub-steps taken by the last step", [this] { return double(lastSubsteps_); });
    ro("stats/timeLag", PropType::Float, "s", "Simulated time behind the caller's clock (slow motion under violent input)", [this] { return double(lag_); });
}

}  // namespace d3::phys
