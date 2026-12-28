// A solver of burning gas for the pictures of fire that the demo shows (tools/fire_bake.cpp). Offline only: it is not a part of
// the engine, need not give the same bits everywhere, and asks for OpenMP and a processor with 256 bit vectors.
//
// Gas on a grid with velocities on the faces of its cells. Fuel is a mixture fraction Z (1: fuel, 0: air). It burns as
// fast as it mixes (S. P. Burke, T. E. W. Schumann, "Diffusion flames", 1928), so that temperature follows from Z and
// from the heat lost by radiation, and the flame is the thin surface where Z has just enough air for the fuel. The surface
// is found inside a cell when the picture is made, which is what keeps a flame thin on a grid of centimetres.
// Transport: MacCormack with a limiter (A. Selle, R. Fedkiw, B. Kim, Y. Liu, J. Rossignac, "An unconditionally stable
// MacCormack method", J. Sci. Comput. 35, 2008); the change of velocity, not the velocity, goes back to the faces.
// Vorticity confinement: R. Fedkiw, J. Stam, H. W. Jensen, "Visual simulation of smoke", SIGGRAPH 2001.
// Expansion as a source of volume: B. E. Feldman, J. F. O'Brien, O. Arikan, "Animating suspended particle explosions", 2003.
// Not physics: density counts in the buoyancy and the expansion, not in the inertia; rates of soot and radiation are
// chosen so that the pictures look like films of real fires.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <vector>

namespace firebake {

typedef float V8 __attribute__((vector_size(32)));
constexpr int VX = 0, VY = 1, VZ = 2, MIX = 3, LOSS = 4, SOOT = 5, OLD = 6, TAG = 7;   // what a cell holds: velocity, Z, heat lost (K), soot, T of the step before (K), a mark

struct Law {                    // how the fuel burns
    float zst = 0.065f;         // Z where the air is just enough
    float hot = 1900;           // K above the air, without losses
    float air = 293;
    float sootMake = 60, sootBurn = 220;    // 1/s
    float weight = 0;           // how much heavier than air full soot (or dust) is, share
    float cool = 1500;          // K/s that thick soot at 1800 K loses
    float rise(float z) const {             // K above the air, no losses
        const float phi = z / zst;
        if (phi <= 1) return hot * phi * (2 - phi) * 0.5f + hot * phi * 0.5f;
        return hot * std::max((1 - z) / (1 - zst) * 0.22f, 1 / (1 + 0.42f * (phi - 1) + 0.10f * (phi - 1) * (phi - 1)));
    }
};

struct Grid {
    int nx, ny, nz; float dx;
    std::vector<V8> a, b, c;
    std::vector<float> fx, fy, fz, div, pos;
    struct Level { int nx, ny, nz; std::vector<float> p, r, t; };
    std::vector<Level> mg;
    Law law;
    float windTop = 0;          // m/s at 10 m
    float rough = 0.01f;        // m
    float curl = 0.0f, gravity = 9.81f, inertia = 0.55f;   // inertia: added mass of what a hot body has to push aside
    float mixing = 0;           // m^2/s, besides what the grid mixes
    float growMost = 60;        // 1/s
    double time = 0;

    Grid(int x, int y, int z, float d) : nx(x), ny(y), nz(z), dx(d) {
        const size_t n = size_t(x) * size_t(y) * size_t(z);
        a.resize(n); b.resize(n); c.resize(n); pos.resize(n * 3); div.resize(n);
        fx.assign(size_t(x + 1) * size_t(y) * size_t(z), 0); fy.assign(size_t(x) * size_t(y + 1) * size_t(z), 0); fz.assign(size_t(x) * size_t(y) * size_t(z + 1), 0);
        while (true) {
            Level l{x, y, z, {}, {}, {}};
            const size_t m = size_t(x + 2) * size_t(y + 2) * size_t(z + 2);
            l.p.assign(m, 0); l.r.assign(m, 0); l.t.assign(m, 0);
            mg.push_back(std::move(l));
            if (x % 2 || y % 2 || z % 2 || std::min({x, y, z}) <= 4) break;
            x /= 2; y /= 2; z /= 2;
        }
    }
    size_t at(int i, int j, int k) const { return size_t(i) + size_t(nx) * (size_t(j) + size_t(ny) * size_t(k)); }
    size_t ax(int i, int j, int k) const { return size_t(i) + size_t(nx + 1) * (size_t(j) + size_t(ny) * size_t(k)); }
    size_t ay(int i, int j, int k) const { return size_t(i) + size_t(nx) * (size_t(j) + size_t(ny + 1) * size_t(k)); }
    size_t az(int i, int j, int k) const { return size_t(i) + size_t(nx) * (size_t(j) + size_t(ny) * size_t(k)); }
    float wind(float y) const { return windTop * std::log(1 + y / rough) / std::log(1 + 10 / rough); }
    V8 outside(int j) const { V8 o{}; o[VX] = wind((float(j) + 0.5f) * dx); o[OLD] = law.air; return o; }
    void start() {
        #pragma omp parallel for
        for (int k = 0; k < nz; ++k) for (int j = 0; j < ny; ++j) {
            const V8 o = outside(j);
            for (int i = 0; i < nx; ++i) a[at(i, j, k)] = o;
            for (int i = 0; i <= nx; ++i) fx[ax(i, j, k)] = o[VX];
        }
        std::fill(fy.begin(), fy.end(), 0.f); std::fill(fz.begin(), fz.end(), 0.f);
    }
    // The field at a place in cells (0.5: middle of the first cell). Air blows in from outside; the ground mirrors.
    template <bool Range> V8 sample(const std::vector<V8>& f, float x, float y, float z, V8* lo = nullptr, V8* hi = nullptr) const {
        x -= 0.5f; y = std::max(y - 0.5f, 0.0f); z -= 0.5f;
        const int i = int(std::floor(x)), j = int(y), k = int(std::floor(z));
        const float u = x - float(i), v = y - float(j), w = z - float(k);
        V8 q[8];
        if (i >= 0 && k >= 0 && i + 1 < nx && j + 1 < ny && k + 1 < nz) {
            const size_t o = at(i, j, k), sy = size_t(nx), sz = size_t(nx) * size_t(ny);
            const V8* g = f.data() + o;
            q[0] = g[0]; q[1] = g[1]; q[2] = g[sy]; q[3] = g[sy + 1]; q[4] = g[sz]; q[5] = g[sz + 1]; q[6] = g[sz + sy]; q[7] = g[sz + sy + 1];
        } else for (int n = 0; n < 8; ++n) {
            const int I = i + (n & 1), J = j + ((n >> 1) & 1), K = k + (n >> 2);
            q[n] = I < 0 || K < 0 || I >= nx || K >= nz || J >= ny ? outside(J) : f[at(I, J, K)];
        }
        if (Range) {
            *lo = *hi = q[0];
            for (int n = 1; n < 8; ++n) { *lo = *lo < q[n] ? *lo : q[n]; *hi = *hi > q[n] ? *hi : q[n]; }
        }
        const V8 e = q[0] + (q[1] - q[0]) * u, g = q[2] + (q[3] - q[2]) * u, h = q[4] + (q[5] - q[4]) * u, m = q[6] + (q[7] - q[6]) * u;
        const V8 r = e + (g - e) * v, s = h + (m - h) * v;
        return r + (s - r) * w;
    }
    void advect(float dt) {
        const float s = dt / dx;
        #pragma omp parallel for schedule(dynamic, 4)
        for (int k = 0; k < nz; ++k) for (int j = 0; j < ny; ++j) for (int i = 0; i < nx; ++i) {
            const size_t o = at(i, j, k);
            const float x = float(i) + 0.5f, y = float(j) + 0.5f, z = float(k) + 0.5f;
            const V8 v = a[o];
            const V8 m = sample<false>(a, x - 0.5f * s * v[VX], y - 0.5f * s * v[VY], z - 0.5f * s * v[VZ]);
            float* p = &pos[o * 3];
            p[0] = s * m[VX]; p[1] = s * m[VY]; p[2] = s * m[VZ];
            b[o] = sample<false>(a, x - p[0], y - p[1], z - p[2]);
        }
        #pragma omp parallel for schedule(dynamic, 4)
        for (int k = 0; k < nz; ++k) for (int j = 0; j < ny; ++j) for (int i = 0; i < nx; ++i) {
            const size_t o = at(i, j, k); const float* p = &pos[o * 3];
            const V8 back = sample<false>(b, float(i) + 0.5f + p[0], float(j) + 0.5f + p[1], float(k) + 0.5f + p[2]);
            V8 lo, hi;
            sample<true>(a, float(i) + 0.5f - p[0], float(j) + 0.5f - p[1], float(k) + 0.5f - p[2], &lo, &hi);
            V8 r = b[o] + (a[o] - back) * 0.5f;
            r = r < lo ? lo : r; r = r > hi ? hi : r;
            c[o] = r;
        }
    }
    void halo(Level& l) {
        const int X = l.nx + 2, Y = l.ny + 2; const size_t XY = size_t(X) * size_t(Y); float* p = l.p.data();
        for (int k = 1; k <= l.nz; ++k) {
            for (int j = 1; j <= l.ny; ++j) { float* q = p + XY * size_t(k) + size_t(X) * size_t(j); q[0] = -q[1]; q[l.nx + 1] = -q[l.nx]; }
            float* q = p + XY * size_t(k);
            for (int i = 1; i <= l.nx; ++i) { q[i] = q[i + X]; q[size_t(X) * size_t(l.ny + 1) + size_t(i)] = -q[size_t(X) * size_t(l.ny) + size_t(i)]; }
        }
        for (int j = 1; j <= l.ny; ++j) for (int i = 1; i <= l.nx; ++i) {
            const size_t o = size_t(X) * size_t(j) + size_t(i);
            p[o] = -p[o + XY]; p[o + XY * size_t(l.nz + 1)] = -p[o + XY * size_t(l.nz)];
        }
    }
    // p += w / 6 (sum of neighbours - 6 p - r), r in units of cells
    void relax(Level& l, float w) {
        halo(l);
        const int X = l.nx + 2, Y = l.ny + 2; const size_t XY = size_t(X) * size_t(Y);
        #pragma omp parallel for
        for (int k = 1; k <= l.nz; ++k) for (int j = 1; j <= l.ny; ++j) {
            const size_t o = XY * size_t(k) + size_t(X) * size_t(j);
            const float* __restrict p = l.p.data() + o; const float* __restrict r = l.r.data() + o; float* __restrict t = l.t.data() + o;
            for (int i = 1; i <= l.nx; ++i) t[i] = p[i] + w / 6 * (p[i - 1] + p[i + 1] + p[i - X] + p[i + X] + p[i - ptrdiff_t(XY)] + p[i + ptrdiff_t(XY)] - 6 * p[i] - r[i]);
        }
        std::swap(l.p, l.t);
    }
    float cycle(size_t n) {
        Level& l = mg[n];
        const int X = l.nx + 2, Y = l.ny + 2; const size_t XY = size_t(X) * size_t(Y);
        if (n + 1 == mg.size()) { for (int i = 0; i < 40; ++i) relax(l, i % 2 ? 0.56f : 1.39f); return 0; }
        relax(l, 1.39f); relax(l, 0.56f);
        halo(l);
        Level& c_ = mg[n + 1];
        const int CX = c_.nx + 2, CY = c_.ny + 2; const size_t CXY = size_t(CX) * size_t(CY);
        double sum = 0;
        #pragma omp parallel for reduction(+ : sum)
        for (int k = 1; k <= c_.nz; ++k) for (int j = 1; j <= c_.ny; ++j) for (int i = 1; i <= c_.nx; ++i) {
            float s = 0;
            for (int q = 0; q < 8; ++q) {
                const size_t o = size_t(2 * i - 1 + (q & 1)) + size_t(X) * size_t(2 * j - 1 + ((q >> 1) & 1)) + XY * size_t(2 * k - 1 + (q >> 2));
                const float* p = l.p.data() + o;
                const float e = l.r[o] - (p[-1] + p[1] + p[-X] + p[X] + p[-ptrdiff_t(XY)] + p[XY] - 6 * p[0]);
                s += e; sum += double(e) * double(e);
            }
            const size_t o = size_t(i) + size_t(CX) * size_t(j) + CXY * size_t(k);
            c_.r[o] = s / 8 * 4; c_.p[o] = 0;
        }
        cycle(n + 1);
        halo(c_);
        #pragma omp parallel for
        for (int k = 1; k <= l.nz; ++k) for (int j = 1; j <= l.ny; ++j) {
            const int J = (j + 1) / 2, K = (k + 1) / 2, sj = j % 2 ? -CX : CX; const ptrdiff_t sk = k % 2 ? -ptrdiff_t(CXY) : ptrdiff_t(CXY);
            float* p = l.p.data() + XY * size_t(k) + size_t(X) * size_t(j);
            const float* q = c_.p.data() + CXY * size_t(K) + size_t(CX) * size_t(J);
            for (int i = 1; i <= l.nx; ++i) {
                const float* g = q + (i + 1) / 2; const int si = i % 2 ? -1 : 1;
                p[i] += (27 * g[0] + 9 * (g[si] + g[sj] + g[sk]) + 3 * (g[si + sj] + g[si + sk] + g[sj + sk]) + g[si + sj + sk]) / 64;
            }
        }
        relax(l, 0.56f); relax(l, 1.39f);
        return float(std::sqrt(sum / (double(l.nx) * l.ny * l.nz)));
    }
    float left = 0;   // divergence that remains, 1/s (root mean square, before the last cycle)
    void project(int cycles, float dt) {
        Level& l = mg[0]; const int X = nx + 2; const size_t XY = size_t(X) * size_t(ny + 2);
        #pragma omp parallel for
        for (int k = 0; k < nz; ++k) for (int j = 0; j < ny; ++j) for (int i = 0; i < nx; ++i)
            l.r[size_t(i + 1) + size_t(X) * size_t(j + 1) + XY * size_t(k + 1)] = fx[ax(i + 1, j, k)] - fx[ax(i, j, k)] + fy[ay(i, j + 1, k)] - fy[ay(i, j, k)] + fz[az(i, j, k + 1)] - fz[az(i, j, k)] - div[at(i, j, k)] * dx;
        for (int i = 0; i < cycles; ++i) left = cycle(0) / dx;
        halo(l);
        const float* p = l.p.data();
        #pragma omp parallel for
        for (int k = 0; k <= nz; ++k) for (int j = 0; j <= ny; ++j) {
            const float* q = p + size_t(X) * size_t(j + 1) + XY * size_t(k + 1) + 1;
            if (k < nz && j < ny) for (int i = 0; i <= nx; ++i) fx[ax(i, j, k)] -= q[i] - q[i - 1];
            if (k < nz && j > 0) for (int i = 0; i < nx; ++i) fy[ay(i, j, k)] -= q[i] - q[i - X];
            if (j < ny) for (int i = 0; i < nx; ++i) fz[az(i, j, k)] -= q[i] - q[i - ptrdiff_t(XY)];
        }
        (void)dt;
    }
    V8 middle(int i, int j, int k, const V8& old) const {
        V8 r = old;
        r[VX] = 0.5f * (fx[ax(i, j, k)] + fx[ax(i + 1, j, k)]); r[VY] = 0.5f * (fy[ay(i, j, k)] + fy[ay(i, j + 1, k)]); r[VZ] = 0.5f * (fz[az(i, j, k)] + fz[az(i, j, k + 1)]);
        return r;
    }
    float fastest() const {
        float m = 0;
        #pragma omp parallel for reduction(max : m)
        for (size_t i = 0; i < a.size(); ++i) m = std::max(m, std::max(std::fabs(a[i][VX]), std::max(std::fabs(a[i][VY]), std::fabs(a[i][VZ]))));
        return m;
    }
    // One step. source(i, j, k, cell, dt) may add fuel, soot and velocity to a cell.
    template <class F> void step(float dt, int cycles, F&& source) {
        advect(dt);
        const Law& L = law;
        #pragma omp parallel for schedule(dynamic, 4)
        for (int k = 0; k < nz; ++k) for (int j = 0; j < ny; ++j) for (int i = 0; i < nx; ++i) {
            const size_t o = at(i, j, k);
            V8 v = c[o];
            source(i, j, k, v, dt);
            if (mixing > 0 && i && j && k && i + 1 < nx && j + 1 < ny && k + 1 < nz) {
                const float m = std::min(mixing * dt / (dx * dx) * std::pow(std::max(v[OLD], 300.0f) / 293, 1.6f), 0.14f);
                const V8 s = c[o - 1] + c[o + 1] + c[o - size_t(nx)] + c[o + size_t(nx)] + c[o - size_t(nx) * size_t(ny)] + c[o + size_t(nx) * size_t(ny)] - 6 * c[o];
                v += s * m;
            }
            const float z = std::clamp(v[MIX], 0.0f, 1.0f), phi = z / L.zst, rise = L.rise(z);
            v[LOSS] = std::clamp(v[LOSS], 0.0f, rise);
            float T = L.air + rise - v[LOSS];
            const float warm = std::clamp((T - 1150) / 350, 0.0f, 1.0f);
            const float make = L.sootMake * warm * std::clamp((phi - 1.05f) * 3, 0.0f, 1.0f) * std::clamp((6 - phi) / 3, 0.0f, 1.0f);
            const float burn = L.sootBurn * warm * std::clamp((1.15f - phi) * 3, 0.0f, 1.0f);
            v[SOOT] = std::max(0.0f, (v[SOOT] + dt * make * std::min(z / L.zst, 2.0f)) / (1 + dt * (burn + make)));
            const float t4 = T / 1800, lost = dt * L.cool * std::min(v[SOOT] + 0.12f, 1.0f) * t4 * t4 * t4 * t4;
            v[LOSS] = std::min(v[LOSS] + lost, rise);
            T = L.air + rise - v[LOSS];
            const float grow = (T - v[OLD]) / (std::max(v[OLD], 250.0f) * std::max(dt, 1e-5f));
            div[o] = std::clamp(grow, -growMost, growMost);
            v[OLD] = T;
            const float lift = T / L.air - 1;
            v[VY] += dt * gravity * (lift / (1 + inertia * lift) - L.weight * v[SOOT]);
            const int rim = std::min({i, k, nx - 1 - i, nz - 1 - k, ny - 1 - j});
            if (rim < 8) {   // the open sides swallow what comes: without it eddies that sit on them blow up
                const float m = dt * 25 * float(8 - rim) / 8;
const float u0 = wind((float(j) + 0.5f) * dx);
                // what goes out or along the side is slowed; what the fire draws in is left alone
                if (i >= 8 || v[VX] < u0) v[VX] += (u0 - v[VX]) * (nx - 1 - i >= 8 || v[VX] > u0 ? m : 0);
                if (!(k < 8 && v[VZ] > 0) && !(nz - 1 - k < 8 && v[VZ] < 0)) v[VZ] -= v[VZ] * m;
                if (v[VY] < 0) v[VY] -= v[VY] * m;
            }
            c[o] = v;
        }
        if (curl > 0) swirl(dt);
        // the change goes to the faces
        #pragma omp parallel for
        for (int k = 0; k < nz; ++k) for (int j = 0; j < ny; ++j) for (int i = 0; i < nx; ++i) {
            const size_t o = at(i, j, k);
            for (int e : {VX, VY, VZ}) b[o][e] = c[o][e] - a[o][e];
        }
        #pragma omp parallel for
        for (int k = 0; k < nz; ++k) for (int j = 0; j < ny; ++j) {
            for (int i = 0; i <= nx; ++i) fx[ax(i, j, k)] += 0.5f * (b[at(std::max(i - 1, 0), j, k)][VX] + b[at(std::min(i, nx - 1), j, k)][VX]);
            for (int i = 0; i < nx; ++i) { if (j) fy[ay(i, j, k)] += 0.5f * (b[at(i, j - 1, k)][VY] + b[at(i, j, k)][VY]); if (j == ny - 1) fy[ay(i, ny, k)] += b[at(i, j, k)][VY]; }
        }
        #pragma omp parallel for
        for (int k = 0; k <= nz; ++k) for (int j = 0; j < ny; ++j) for (int i = 0; i < nx; ++i)
            fz[az(i, j, k)] += 0.5f * (b[at(i, j, std::max(k - 1, 0))][VZ] + b[at(i, j, std::min(k, nz - 1))][VZ]);
        project(cycles, dt);
        #pragma omp parallel for
        for (int k = 0; k < nz; ++k) for (int j = 0; j < ny; ++j) for (int i = 0; i < nx; ++i) a[at(i, j, k)] = middle(i, j, k, c[at(i, j, k)]);
        time += double(dt);
    }
    void swirl(float dt) {   // confinement, on the velocities in c; |curl| goes through div's neighbour array pos
        const size_t sy = size_t(nx), sz = size_t(nx) * size_t(ny); const float h = 0.5f / dx;
        #pragma omp parallel for
        for (int k = 1; k < nz - 1; ++k) for (int j = 1; j < ny - 1; ++j) for (int i = 1; i < nx - 1; ++i) {
            const size_t o = at(i, j, k); float* w = &pos[o * 3];
            w[0] = h * (c[o + sy][VZ] - c[o - sy][VZ] - c[o + sz][VY] + c[o - sz][VY]);
            w[1] = h * (c[o + sz][VX] - c[o - sz][VX] - c[o + 1][VZ] + c[o - 1][VZ]);
            w[2] = h * (c[o + 1][VY] - c[o - 1][VY] - c[o + sy][VX] + c[o - sy][VX]);
        }
        auto big = [&](size_t o) { const float* w = &pos[o * 3]; return std::sqrt(w[0] * w[0] + w[1] * w[1] + w[2] * w[2]); };
        #pragma omp parallel for
        for (int k = 2; k < nz - 2; ++k) for (int j = 2; j < ny - 2; ++j) for (int i = 2; i < nx - 2; ++i) {
            const size_t o = at(i, j, k);
            if (c[o][OLD] < law.air + 25 && c[o][SOOT] < 0.01f) continue;
            float g[3] = {big(o + 1) - big(o - 1), big(o + sy) - big(o - sy), big(o + sz) - big(o - sz)};
            const float n = 1 / std::sqrt(g[0] * g[0] + g[1] * g[1] + g[2] * g[2] + 1e-6f), e = curl * dt * dx * n; const float* w = &pos[o * 3];
            c[o][VX] += e * (g[1] * w[2] - g[2] * w[1]); c[o][VY] += e * (g[2] * w[0] - g[0] * w[2]); c[o][VZ] += e * (g[0] * w[1] - g[1] * w[0]);
        }
    }
    void faces() {   // from the velocities in the cells
        for (int k = 0; k <= nz; ++k) for (int j = 0; j <= ny; ++j) for (int i = 0; i <= nx; ++i) {
            auto v = [&](int I, int J, int K, int e) { return a[at(std::clamp(I, 0, nx - 1), std::clamp(J, 0, ny - 1), std::clamp(K, 0, nz - 1))][e]; };
            if (j < ny && k < nz) fx[ax(i, j, k)] = 0.5f * (v(i - 1, j, k, VX) + v(i, j, k, VX));
            if (i < nx && k < nz) fy[ay(i, j, k)] = j ? 0.5f * (v(i, j - 1, k, VY) + v(i, j, k, VY)) : 0;
            if (i < nx && j < ny) fz[az(i, j, k)] = 0.5f * (v(i, j, k - 1, VZ) + v(i, j, k, VZ));
        }
    }
    bool save(const char* path) const { FILE* f = std::fopen(path, "wb"); if (!f) return false; const int n[3] = {nx, ny, nz}; bool ok = std::fwrite(n, 4, 3, f) == 3 && std::fwrite(&dx, 4, 1, f) == 1 && std::fwrite(a.data(), 32, a.size(), f) == a.size(); return !std::fclose(f) && ok; }
    bool load(const char* path) {
        FILE* f = std::fopen(path, "rb"); if (!f) return false;
        int n[3]; float d; bool ok = std::fread(n, 4, 3, f) == 3 && std::fread(&d, 4, 1, f) == 1 && n[0] == nx && n[1] == ny && n[2] == nz && std::fread(a.data(), 32, a.size(), f) == a.size();
        std::fclose(f);
        if (ok) faces();
        return ok;
    }
};

}  // namespace firebake
