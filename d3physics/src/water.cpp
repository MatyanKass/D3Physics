#include "d3/physics/water.h"

#include <algorithm>
#include <cmath>

#include "d3/core/detmath.h"
#include "d3/core/hash.h"

namespace d3::phys {

namespace {
constexpr float kDry = 1e-5f;  // m: thinner than this is a dry bottom (numerical guard, not a tunable)
}

void WaterTank::init(const WaterTankDesc& d) {
    d_ = d;
    dx_ = d.sizeX / float(d.nx);
    dz_ = d.sizeZ / float(d.nz);
    size_t n = size_t(d.nx) * d.nz;
    h_.assign(n, d.restDepth);
    u_.assign(size_t(d.nx + 1) * d.nz, 0.0f);
    w_.assign(size_t(d.nx) * (d.nz + 1), 0.0f);
    fx_ = u_; fz_ = w_; un_ = u_; wn_ = w_;
    r_.assign(n, 0.0f); rv_.assign(n, 0.0f); dh_.assign(n, 0.0f);
    shown_.assign(n, d.restDepth);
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
    for (float v : h_) s += v;
    s *= double(dx_) * dz_;
    for (const Droplet& d : drops_) s += 4.18879 * double(d.r) * d.r * d.r;
    return float(s);
}

float WaterTank::kineticEnergy() const {
    const int nx = d_.nx, nz = d_.nz;
    double e = 0;
    for (int j = 0; j < nz; ++j)
        for (int i = 0; i < nx; ++i) {
            float uc = 0.5f * (u_[size_t(j) * (nx + 1) + i] + u_[size_t(j) * (nx + 1) + i + 1]);
            float wc = 0.5f * (w_[size_t(j) * nx + i] + w_[size_t(j + 1) * nx + i]);
            e += 0.5 * h_[size_t(j) * nx + i] * (uc * uc + wc * wc);
        }
    return float(e * dx_ * dz_);
}

void WaterTank::poke(float x, float z, float radius, float depthChange) {
    const int nx = d_.nx, nz = d_.nz;
    double removed = 0;
    for (int j = 0; j < nz; ++j)
        for (int i = 0; i < nx; ++i) {
            float px = (i + 0.5f) * dx_ - d_.sizeX * 0.5f - x, pz = (j + 0.5f) * dz_ - d_.sizeZ * 0.5f - z;
            float q = (px * px + pz * pz) / (radius * radius);
            if (q >= 1) continue;
            float k = (1 - q) * (1 - q);
            float& h = H(i, j);
            float nh = std::max(kDry, h - depthChange * k);
            removed += h - nh;
            h = nh;
        }
    float add = float(removed / double(h_.size()));  // displaced water goes everywhere else
    for (float& h : h_) h += add;
}

void WaterTank::substep(float dt, float g, float ax, float az, float yawRate, float yawAccel) {
    const int nx = d_.nx, nz = d_.nz;
    const float hx = d_.sizeX * 0.5f, hz = d_.sizeZ * 0.5f;
    const float w2 = yawRate * yawRate;
    // ---- momentum: pressure gradient + body force + advection + friction ----
    for (int j = 0; j < nz; ++j)
        for (int i = 1; i < nx; ++i) {
            float hl = H(i - 1, j), hr = H(i, j);
            float& u = U(i, j);
            if (hl <= kDry && hr <= kDry) { un_[size_t(j) * (nx + 1) + i] = 0; continue; }
            float x = i * dx_ - hx, z = (j + 0.5f) * dz_ - hz;
            // rotating frame about +Y: centrifugal + Euler (Coriolis is tiny at these speeds, kept anyway)
            float wc = 0.25f * (W(i - 1, j) + W(i, j) + W(i - 1, j + 1) + W(i, j + 1));
            float body = ax + w2 * x - yawAccel * z + 2.0f * yawRate * wc;
            // upwind advection u du/dx + w du/dz
            float dudx = u > 0 ? (u - U(i - 1, j)) / dx_ : (U(i + 1, j) - u) / dx_;
            float dudz = 0;
            if (wc > 0) { if (j > 0) dudz = (u - U(i, j - 1)) / dz_; }
            else if (j < nz - 1) dudz = (U(i, j + 1) - u) / dz_;
            float hm = std::max(0.5f * (hl + hr), 1e-3f);
            float fr = p_.frictionBase + p_.frictionViscous / (hm * hm) + p_.frictionTurbulent * std::fabs(u) / hm;  // viscous bottom + turbulent drag
            float v = u + dt * (-g * (hr - hl) / dx_ + body - u * dudx - wc * dudz);
            // a dry cell has nothing to give (water may still flow into it)
            if (hl <= kDry && v > 0) v = 0;
            if (hr <= kDry && v < 0) v = 0;
            un_[size_t(j) * (nx + 1) + i] = v / (1.0f + dt * fr);
        }
    for (int j = 1; j < nz; ++j)
        for (int i = 0; i < nx; ++i) {
            float hl = H(i, j - 1), hr = H(i, j);
            float& w = W(i, j);
            if (hl <= kDry && hr <= kDry) { wn_[size_t(j) * nx + i] = 0; continue; }
            float x = (i + 0.5f) * dx_ - hx, z = j * dz_ - hz;
            float uc = 0.25f * (U(i, j - 1) + U(i + 1, j - 1) + U(i, j) + U(i + 1, j));
            float body = az + w2 * z + yawAccel * x - 2.0f * yawRate * uc;
            float dwdz = w > 0 ? (w - W(i, j - 1)) / dz_ : (W(i, j + 1) - w) / dz_;
            float dwdx = 0;
            if (uc > 0) { if (i > 0) dwdx = (w - W(i - 1, j)) / dx_; }
            else if (i < nx - 1) dwdx = (W(i + 1, j) - w) / dx_;
            float hm = std::max(0.5f * (hl + hr), 1e-3f);
            float fr = p_.frictionBase + p_.frictionViscous / (hm * hm) + p_.frictionTurbulent * std::fabs(w) / hm;
            float v = w + dt * (-g * (hr - hl) / dz_ + body - w * dwdz - uc * dwdx);
            if (hl <= kDry && v > 0) v = 0;
            if (hr <= kDry && v < 0) v = 0;
            wn_[size_t(j) * nx + i] = v / (1.0f + dt * fr);
        }
    // speed limit keeps the explicit scheme inside its CFL bound whatever the input
    const float vmax = 0.45f * std::min(dx_, dz_) / dt;
    float ms = 0;
    for (int j = 0; j < nz; ++j)
        for (int i = 1; i < nx; ++i) {
            float v = clampf(un_[size_t(j) * (nx + 1) + i], -vmax, vmax);
            U(i, j) = v;
            ms = std::max(ms, std::fabs(v));
        }
    for (int j = 1; j < nz; ++j)
        for (int i = 0; i < nx; ++i) {
            float v = clampf(wn_[size_t(j) * nx + i], -vmax, vmax);
            W(i, j) = v;
            ms = std::max(ms, std::fabs(v));
        }
    maxSpeed_ = ms;
    // ---- continuity: upwind fluxes, limited so no cell gives away more than it holds ----
    for (int j = 0; j < nz; ++j) {
        fx_[size_t(j) * (nx + 1)] = fx_[size_t(j) * (nx + 1) + nx] = 0;
        for (int i = 1; i < nx; ++i) {
            float u = U(i, j);
            fx_[size_t(j) * (nx + 1) + i] = u * (u > 0 ? H(i - 1, j) : H(i, j)) * dz_;  // m^3/s
        }
    }
    for (int i = 0; i < nx; ++i) {
        fz_[i] = fz_[size_t(nz) * nx + i] = 0;
        for (int j = 1; j < nz; ++j) {
            float w = W(i, j);
            fz_[size_t(j) * nx + i] = w * (w > 0 ? H(i, j - 1) : H(i, j)) * dx_;
        }
    }
    const float cellArea = dx_ * dz_;
    for (int j = 0; j < nz; ++j)
        for (int i = 0; i < nx; ++i) {
            float& fl = fx_[size_t(j) * (nx + 1) + i];
            float& frr = fx_[size_t(j) * (nx + 1) + i + 1];
            float& fb = fz_[size_t(j) * nx + i];
            float& ft = fz_[size_t(j + 1) * nx + i];
            float out = std::max(0.0f, -fl) + std::max(0.0f, frr) + std::max(0.0f, -fb) + std::max(0.0f, ft);
            float have = H(i, j) * cellArea / dt;
            if (out > have && out > 0) {
                float k = have / out;
                if (fl < 0) fl *= k;
                if (frr > 0) frr *= k;
                if (fb < 0) fb *= k;
                if (ft > 0) ft *= k;
            }
        }
    for (int j = 0; j < nz; ++j)
        for (int i = 0; i < nx; ++i) {
            float div = fx_[size_t(j) * (nx + 1) + i + 1] - fx_[size_t(j) * (nx + 1) + i] + fz_[size_t(j + 1) * nx + i] -
                        fz_[size_t(j) * nx + i];
            float rate = -div / cellArea;
            dh_[size_t(j) * nx + i] = rate;
            H(i, j) = std::max(0.0f, H(i, j) + dt * rate);
        }
}

void WaterTank::rippleStep(float dt, float jolt) {
    const int nx = d_.nx, nz = d_.nz;
    const float c2 = p_.rippleSpeed * p_.rippleSpeed;
    auto R = [&](int i, int j) { return r_[size_t(clampf(float(j), 0, float(nz - 1))) * nx + size_t(clampf(float(i), 0, float(nx - 1)))]; };
    auto DH = [&](int i, int j) { return dh_[size_t(std::clamp(j, 0, nz - 1)) * nx + size_t(std::clamp(i, 0, nx - 1))]; };
    for (int j = 0; j < nz; ++j)
        for (int i = 0; i < nx; ++i) {
            float c = r_[size_t(j) * nx + i];
            float lap = (R(i - 1, j) + R(i + 1, j) - 2 * c) / (dx_ * dx_) + (R(i, j - 1) + R(i, j + 1) - 2 * c) / (dz_ * dz_);
            // source: the part of dh/dt its neighbourhood does not share (steep fronts, wall slaps)
            float src = DH(i, j) - 0.25f * (DH(i - 2, j) + DH(i + 2, j) + DH(i, j - 2) + DH(i, j + 2));
            float kick = jolt > 0 ? jolt * (rng_.uniform() - 0.5f) : 0.0f;
            float& v = rv_[size_t(j) * nx + i];
            v += dt * (c2 * lap + p_.rippleSource * src - p_.rippleRestore * c) + kick;  // weak restoring term keeps the mean at zero
            v *= 1.0f / (1.0f + dt * p_.rippleDamping);
        }
    double mean = 0;
    for (size_t k = 0; k < r_.size(); ++k) {
        r_[k] = clampf(r_[k] + dt * rv_[k], -p_.rippleMaxHeight, p_.rippleMaxHeight);
        if (h_[k] <= 4 * kDry) { r_[k] = 0; rv_[k] = 0; }
        mean += r_[k];
    }
    float m = float(mean / double(r_.size()));
    for (float& r : r_) r -= m;
}

void WaterTank::step(float dt, vec3 gravity, float yawRate) {
    if (dt <= 0) return;
    dt = std::min(dt, 0.05f);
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
    for (float h : h_) hmax = std::max(hmax, h);
    float c = std::sqrt(g * std::max(hmax, 1e-3f)) + maxSpeed_;
    float dtMax = p_.cfl * std::min(dx_, dz_) / c;
    int n = std::clamp(int(std::ceil(dt / dtMax)), 1, std::max(d_.maxSubsteps, 1));
    float sdt = std::min(dt / float(n), dtMax);  // past the cap the water runs in slow motion rather than blow up
    lag_ += std::max(0.0f, dt - sdt * float(n));  // ...and says so
    lastSubsteps_ = n;
    for (int k = 0; k < n; ++k) substep(sdt, g, ax, az, yawRate, yawAccel);

    // ripples: fixed small step for the faster of the two wave families
    float rdtMax = 0.4f * std::min(dx_, dz_) / p_.rippleSpeed;
    int rn = std::clamp(int(std::ceil(dt / rdtMax)), 1, 16);
    float jo = jolt > p_.joltThreshold ? std::min(jolt, 40.0f) * p_.joltGain : 0.0f;  // a jolt roughens the whole surface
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
                for (int ii = 0; ii < 4; ++ii) { rise += dh_[size_t(j + jj) * nx + i + ii]; depth += H(i + ii, j + jj); }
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
                        rv_[size_t(jj) * nx + ii] += clampf(d.v.y, -3.0f, 0.0f) * 0.05f * (d.r / 0.003f);
                    }
            continue;
        }
        drops_[w++] = d;
    }
    drops_.resize(w);
}

void WaterTank::publish() {
    for (size_t k = 0; k < h_.size(); ++k) {
        float fade = clampf(h_[k] / 0.004f, 0.0f, 1.0f);  // no ripples on a film of water
        shown_[k] = clampf(h_[k] + r_[k] * fade, 0.0f, d_.wallHeight);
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
    s.f32s(h_); s.f32s(u_); s.f32s(w_); s.f32s(r_); s.f32s(rv_); s.f32s(dh_);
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
