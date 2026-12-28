// HotGas: parcels of hot gas, fireballs, smoke, flames and the front of a blast. Compared with solutions by
// hand, with a fine integration of our own and with the fireball measurements of Roberts (1982).
#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <ctime>
#include <new>
#include <vector>

#include "check.h"
#include "d3/core/jobs.h"
#include "d3/physics/c_api3d_hot.h"
#include "d3/physics/d3/hotgas.h"
#include "../d3physics/src/d3/blast_front.h"
#include "../d3physics/src/d3/hotgas_model.h"

using namespace d3;
using namespace d3::phys::dim3;

static std::atomic<long> g_news{0};
void* operator new(std::size_t n) { ++g_news; if (void* p = std::malloc(n ? n : 1)) return p; throw std::bad_alloc(); }
void* operator new[](std::size_t n) { return operator new(n); }
void operator delete(void* p) noexcept { std::free(p); }
void operator delete[](void* p) noexcept { std::free(p); }
void operator delete(void* p, std::size_t) noexcept { std::free(p); }
void operator delete[](void* p, std::size_t) noexcept { std::free(p); }

static const float kDt = 1.0f / 60;

static std::vector<HotPuff> puffsOf(const HotGas& h) {
    std::vector<HotPuff> v(8192);
    v.resize(size_t(h.puffs(v.data(), int(v.size()))));
    return v;
}

// A small warm thermal in still air (Boussinesq), no radiation: with b = alpha z and c = 4/3 pi alpha^3 the
// equations d(3/2 c z^3 dz/dt)/dt = B give z^4 = 4 B t^2 / (3 c).
static void thermal() {
    const float alpha = hot::kEntrain, Ta = 293.15f, P = 101325, rho = hot::airDensity(P, Ta);
    const double B = 0.1, c = 4.0 / 3 * 3.14159265358979 * alpha * alpha * alpha, z0 = 2;
    const double t0 = z0 * z0 * std::sqrt(3 * c / (4 * B)), heat = B * hot::kCp * Ta * rho / 9.81;
    const float b0 = alpha * float(z0);
    double z = z0, t = t0, mass = double(rho) * 4.18879 * double(b0) * double(b0) * double(b0) - heat / (hot::kCp * Ta);
    Vec3 w{0, float(z0 / (2 * t0)), 0};
    float V = hot::volumeOf(mass, hot::temperatureOf(mass, heat, Ta), P), b = hot::radiusOf(V);
    double worst = 0;
    while (t < 60) {
        const float T = hot::temperatureOf(mass, heat, Ta), Vold = V;
        const double massOld = mass;
        mass += double(hot::entrained(rho, T / Ta, 4 * hot::kPiF * b * b, length(w), 0, alpha, kDt));
        V = hot::volumeOf(mass, hot::temperatureOf(mass, heat, Ta), P);
        b = hot::radiusOf(V);
        w = hot::momentumStep(w, float(massOld), Vold, float(mass), V, rho, 9.81f, 0, kDt);
        z += double(w.y * kDt);
        t += double(kDt);
        worst = std::max(worst, std::fabs(z / std::pow(4 * B * t * t / (3 * c), 0.25) - 1));
    }
    std::printf("thermal: z = %.3f m after %.0f s, by hand %.3f m; b/z = %.3f\n", z, t, std::pow(4 * B * t * t / (3 * c), 0.25), double(b) / z);
    CHECK(worst < 0.05, "height off by %g", worst);
    CHECK(std::fabs(double(b) / z / alpha - 1) < 0.05, "b = %g, z = %g", b, z);
}

// An opaque parcel that only radiates, into 0 K: T^-3 grows linearly.
static void cooling() {
    const float eps = hot::emissivity(1000, 0.5f), area = 4 * hot::kPiF * 0.25f, k = eps * area * hot::kSigma;
    const double mcp = 1.0 * hot::kCp, T0 = 2000;
    CHECK(std::fabs(eps - 0.5f) < 1e-6f, "an opaque parcel has emissivity %g", eps);
    float T = float(T0);
    double worst = 0;
    for (int i = 1; i <= 600; ++i) {
        T = hot::radiate(T, 0, k, mcp, kDt);
        const double want = std::pow(std::pow(T0, -3.0) + 3 * double(k) * i * double(kDt) / mcp, -1.0 / 3);
        worst = std::max(worst, std::fabs(double(T) / want - 1));
    }
    CHECK(worst < 0.01, "cooling off by %g", worst);
    CHECK(hot::radiate(2500, 293, 1, 1, 1) >= 293, "a long step went below the surroundings");
}

// Hill's vortex keeps rho^2 (1 - rho^2 - y^2), and nothing leaves the ball.
static void vortex() {
    double worst = 0, out = 0;
    for (int i = 0; i < 64; ++i) {
        const float r = 0.1f + 0.8f * float(i) / 63, angle = 0.37f * float(i);
        Vec3 p{r * std::fabs(std::cos(angle)) + 0.05f, r * std::sin(angle), 0};
        if (length(p) > 0.9f) p = p * (0.9f / length(p));
        auto kept = [](Vec3 q) { const double a = double(q.x) * q.x + double(q.z) * q.z; return a * (1 - a - double(q.y) * q.y); };
        const double start = kept(p);
        for (int s = 0; s < 120; ++s) {
            p = hot::hillStep(p, 2.0f, kDt);
            worst = std::max(worst, std::fabs(kept(p) / start - 1));
            out = std::max(out, double(length(p)));
        }
    }
    for (int i = 0; i < 100; ++i) {  // on the rim and fast
        Vec3 p{std::sin(0.031f * float(i)), std::cos(0.031f * float(i)), 0};
        for (int s = 0; s < 300; ++s) { p = hot::hillStep(p, 5.0f, kDt); out = std::max(out, double(length(p))); }
    }
    std::printf("vortex: invariant off by %.4f, radius %.5f\n", worst, out);
    CHECK(worst < 0.01, "invariant off by %g", worst);
    CHECK(out <= 1.001, "left the ball: %g", out);
}

// What went in is what is held, radiated or dropped, also when parcels are merged for want of room.
static void budget() {
    HotParams p;
    p.maxPuffs = 200;
    p.wind = {2, 0, 0};
    HotGas h(p);
    h.burner({7, {30, 0.3, 0}, 0.7f, 70000, 1});
    double worstE = 0, worstM = 0;
    size_t most = 0;
    for (int i = 0; i < 1500; ++i) {
        if (i == 10) h.blast({{0, 0.2, 0}, 2, 0.5f});
        if (i == 100) h.blast({{8, 0.2, 0}, 5, 1});
        if (i == 200) for (int k = 0; k < 6; ++k) h.blast({{double(4 * k), 6, 5}, 1, 0});  // more than there are places for
        if (i == 700) h.setBudget(60);
        h.step(kDt);
        const HotTotals t = h.totals();
        if (t.fuelEnergy > 0) worstE = std::max(worstE, std::fabs(t.heat + t.radiated + t.droppedEnergy - t.fuelEnergy) / t.fuelEnergy);
        if (t.massIn > 0) worstM = std::max(worstM, std::fabs(t.mass + t.droppedMass - t.massIn) / t.massIn);
        const std::vector<HotPuff> v = puffsOf(h);
        if (i < 700) most = std::max(most, v.size());
        else CHECK(v.size() <= 60, "%zu parcels over a budget of 60", v.size());
        for (const HotPuff& q : v)
            if (!(std::isfinite(q.x + q.y + q.z + q.radius + q.temperature + q.extinction) && q.y >= 0 && q.sunLight >= 0 && q.sunLight <= 1 && q.fade >= 0 && q.fade <= 1 && q.flame >= 0 && q.flame <= 1 && q.temperature >= 290)) {
                CHECK(false, "step %d: a parcel is nonsense: y %g T %g", i, q.y, q.temperature);
                i = 1500;
                break;
            }
    }
    std::printf("conservation: energy off by %.2e, mass by %.2e; %zu parcels at most\n", worstE, worstM, most);
    CHECK(worstE < 1e-3, "energy %g", worstE);
    CHECK(worstM < 1e-3, "mass %g", worstM);
    CHECK(most <= 200 && most > 150, "%zu parcels", most);
}

// Roberts 1982: diameter 5.8 M^(1/3) m, duration 0.45 M^(1/3) s, radiated share 0.2 .. 0.4. Seen as here: the
// parcels without the dust; "the fireball lasts" while their mean temperature (by mass) is above 1100 K.
static void fireballs() {
    for (float M : {1.0f, 8.0f, 27.0f}) {
        HotGas h;
        h.blast({{0, 0, 0}, M, 0});
        double D = 0, duration = 0;
        for (int s = 1; s <= 900; ++s) {
            h.step(kDt);
            double volume = 0, mass = 0;
            for (const HotPuff& q : puffsOf(h)) {
                if (q.kind == 2) continue;
                const double r = double(q.radius) / hot::kDraw;
                volume += r * r * r;
                mass += r * r * r / double(q.temperature);
            }
            if (mass > 0 && volume / mass > 1100) { duration = s * double(kDt); D = std::max(D, 2 * std::cbrt(volume)); }
        }
        const HotTotals t = h.totals();
        const double wantD = 5.8 * std::cbrt(double(M)), wantT = 0.45 * std::cbrt(double(M)), share = t.radiated / t.fuelEnergy;
        std::printf("fireball of %g kg: %.2f m (%.2f), %.2f s (%.2f), radiated %.2f\n", M, D, wantD, duration, wantT, share);
        CHECK(std::fabs(D / wantD - 1) < 0.2, "diameter %g against %g", D, wantD);
        CHECK(std::fabs(duration / wantT - 1) < 0.3, "duration %g against %g", duration, wantT);
        CHECK(share > 0.2 && share < 0.4, "radiated share %g", share);
    }
}

// Heskestad's flame height through the public interface.
static void flameHeight() {
    HotGas h;
    h.burner({1, {0, 0, 0}, 0.7f, 70000, 1});
    h.burner({2, {10, 0, 0}, 1.0f, 500000, 0});
    h.step(kDt);
    HotFlame f[8];
    const int n = h.flames(f, 8);
    CHECK(n == 2, "%d flames", n);
    CHECK(std::fabs(f[0].height / 0.57f - 1) < 0.01f, "70 kW, 0.7 m: %g m", f[0].height);
    CHECK(std::fabs(f[1].height / 1.80f - 1) < 0.01f, "500 kW, 1 m: %g m", f[1].height);
    CHECK(f[0].blue == 1 && f[1].blue == 0, "blue %g %g", f[0].blue, f[1].blue);
    HotLight l[4];
    CHECK(h.lights(l, 4) == 2 && l[0].power > l[1].power, "lights, strongest first");
    h.burner({1, {}, 0.7f, 0, 1});
    CHECK(h.flames(f, 8) == 1, "power 0 removes");
}

// Smoke leaves the flame in swings at 1.5 / sqrt(D) Hz: counted from the size of the parcels as they appear.
// The frequency is prescribed: this checks the wiring only.
static void puffing() {
    for (float D : {0.3f, 0.7f, 2.0f}) {
        HotGas h;
        h.burner({1, {0, 0, 0}, D, 80000, 0});
        std::vector<std::pair<int, float>> born;  // step, radius
        for (int i = 0; i < 3600; ++i) {
            h.step(kDt);
            for (const HotPuff& q : puffsOf(h)) if (q.age < 1.5f * kDt) born.emplace_back(i, q.radius);
        }
        float lo = 1e9f, hi = 0;
        for (auto& p : born) { lo = std::min(lo, p.second); hi = std::max(hi, p.second); }
        CHECK(hi > 1.3f * lo, "no swing: radii %g .. %g", lo, hi);
        std::vector<int> big;  // the steps at which a large one appears
        for (auto& p : born) if (p.second > lo + 0.8f * (hi - lo)) big.push_back(p.first);
        CHECK(big.size() > 10, "%zu large parcels", big.size());
        const double f = double(big.size() - 1) / (double(big.back() - big.front()) * double(kDt)), want = 1.5 / std::sqrt(double(D));
        CHECK(std::fabs(f / want - 1) < 0.05, "D = %g: %g Hz against %g", D, f, want);
    }
}

static void front() {
    CHECK(std::fabs(blastPressure(1, 5) / 35400 - 1) < 0.01f, "1 kg at 5 m: %g Pa", blastPressure(1, 5));
    CHECK(std::fabs(blastPressure(1, 8) / 16900 - 1) < 0.01f, "1 kg at 8 m: %g Pa", blastPressure(1, 8));
    // our own integration of dr/dt = c sqrt(1 + 6 dp / (7 p)), steps of 10 us
    const double p = 101325, c = std::sqrt(1.4 * p / (p * 0.029 / (8.314462618 * 293.15)));
    double r = 0, t = 0, at5 = 0;
    std::vector<double> at;
    for (int i = 1; i <= 9000; ++i) {
        const double z = 1 / std::max(r, 0.301), dp = 1e6 * (0.085 * z + 0.3 * z * z + 0.8 * z * z * z);
        r += c * std::sqrt(1 + 6 * dp / (7 * p)) * 1e-5;
        t += 1e-5;
        if (at5 == 0 && r >= 5) at5 = t;
        at.push_back(r);
    }
    HotParams hp;
    for (float dt : {0.001f, kDt}) {
        HotGas h(hp);
        h.blast({{0, 1, 0}, 0, 1});
        float before = 0, seen = 0;
        double worst = 0;
        for (int i = 1; double(i) * double(dt) <= 0.0899; ++i) {
            h.step(dt);
            HotShock s;
            if (h.shocks(&s, 1) != 1) break;
            const size_t k = size_t(std::lround(double(i) * double(dt) / 1e-5)) - 1;
            worst = std::max(worst, std::fabs(double(s.radius) / at[k] - 1));
            if (seen == 0 && s.radius >= 5) seen = dt * (float(i - 1) + (5 - before) / (s.radius - before));
            CHECK(std::fabs(s.overpressure / blastPressure(1, maxf(s.radius, 0.3f)) - 1) < 1e-4f && s.density > 0, "shock record");
            before = s.radius;
        }
        CHECK(worst < 0.02, "radius of the front off by %g at dt %g", worst, double(dt));
        if (dt < 0.01f) CHECK(std::fabs(seen / at5 - 1) < 0.02, "arrives at 5 m after %g s, by hand %g s", seen, at5);
    }
    HotGas h;
    h.blast({{0, 1, 0}, 0, 1});
    for (int i = 0; i < 60; ++i) h.step(kDt);
    HotShock s;
    CHECK(h.shocks(&s, 1) == 0, "a front of less than 2 kPa is gone");
}

// What one sees of an explosion, without a renderer: the dust ring, the rise, the lean with the wind.
static void shape() {
    HotParams p;
    p.wind = {4, 0, 0};
    p.sun = {0, 1, 0};
    HotGas h(p);
    h.blast({{0, 0.2, 0}, 2, 0.5f});
    for (int i = 0; i < 30; ++i) h.step(kDt);
    int dust = 0, quarter[4] = {};
    float highest = 0, farthest = 0;
    for (const HotPuff& q : puffsOf(h))
        if (q.kind == 2 && q.stretch < 1.05f) {   // the skirt; the jets out of the crater are long and fly up
            ++dust;
            ++quarter[(q.x > 0) + 2 * (q.z > 0)];
            highest = std::max(highest, q.y);
            farthest = std::max(farthest, std::sqrt(q.x * q.x + q.z * q.z));
        }
    CHECK(dust > 50 && highest < 2.5f && farthest > 4, "%d parcels of dust, up to %g m, out to %g m", dust, highest, farthest);
    for (int k : quarter) CHECK(k > dust / 8, "a ring goes all round: %d of %d", k, dust);
    for (int i = 30; i < 480; ++i) h.step(kDt);
    double x = 0, y = 0, n = 0, top = 0, bottom = 0;
    int nt = 0, nb = 0;
    const std::vector<HotPuff> v = puffsOf(h);
    for (const HotPuff& q : v) if (q.kind == 1) { const double V = double(q.radius) * q.radius * q.radius; x += V * q.x; y += V * q.y; n += V; }
    CHECK(n > 0, "the cloud is gone after 8 s");
    x /= n;
    y /= n;
    for (const HotPuff& q : v) {
        if (double(q.y) > y) { top += q.sunLight; ++nt; } else { bottom += q.sunLight; ++nb; }
    }
    std::printf("after 8 s in 4 m/s of wind: the smoke is %.1f m downwind and %.1f m up; sun %.2f above, %.2f below\n", x, y, top / std::max(nt, 1), bottom / std::max(nb, 1));
    CHECK(x > 0.5 * 4 * 8 && x < 4 * 8 + 2, "downwind %g m", x);
    CHECK(y > 8 && y < 60, "height %g m", y);
    CHECK(top / std::max(nt, 1) > bottom / std::max(nb, 1) + 0.1, "the upper smoke shades the lower");
    for (const HotPuff& q : v) CHECK(q.temperature < 800, "still %g K", q.temperature);
}

// A gas burner in the grid of an Environment, about 72 kW: HotGas finds it by itself.
static uint64_t camp(int threads, bool blasts, long* news, float* power, double* released) {
    Jobs jobs(threads);
    Environment air;
    air.setJobs(&jobs);
    EnvSource gas;
    gas.position = {0, 0.35, 0};
    gas.radius = 0.35f;
    gas.gas = "CH4";
    gas.moles = 0.09f;
    air.addSource(gas);
    air.ignite(gas.position, 0.5f);
    HotGas h;
    std::vector<HotPuff> puffs(1200);
    HotFlame f[8];
    HotLight l[4];
    HotShock s[4];
    long counted = 0;
    double sum = 0, sumAir = 0;
    for (int i = 0; i < 600; ++i) {
        air.step(kDt);
        const long before = g_news;
        if (blasts && i == 120) h.blast({{3, 0.2, 0}, 2, 0.5f});
        if (blasts && i == 200) h.blast({{-4, 0.2, 1}, 1, 0.3f});
        h.step(kDt, &air);
        h.puffs(puffs.data(), int(puffs.size()));
        const int n = h.flames(f, 8);
        h.lights(l, 4);
        h.shocks(s, 4);
        h.totals();
        h.stateHash();
        counted += g_news - before;
        if (i >= 480) {
            for (int k = 0; k < n; ++k) sum += double(f[k].power);
            sumAir += double(air.stats().heatRelease);
        }
    }
    if (news) *news = counted;
    if (power) *power = float(sum / 120);
    if (released) *released = sumAir / 120;
    return h.stateHash();
}

static void grid() {
    float power = 0;
    double released = 0;
    long news = 0;
    const uint64_t one = camp(1, false, nullptr, &power, &released);
    std::printf("burner found in the grid: %.0f kW; the grid releases %.0f kW\n", power / 1000, released / 1000);
    CHECK(released > 3e4 && std::fabs(power / released - 1) < 0.2, "flames of %g W against %g W released", power, released);
    CHECK(camp(3, false, nullptr, nullptr, nullptr) == one, "3 threads give another hash");
    const uint64_t a = camp(1, true, &news, nullptr, nullptr);
    CHECK(news == 0, "%ld allocations in step and views", news);
    CHECK(camp(1, true, nullptr, nullptr, nullptr) == a, "a replay gives another hash");
    CHECK(camp(3, true, nullptr, nullptr, nullptr) == a, "3 threads give another hash with blasts");
    CHECK(a != one, "the hash does not see the blasts");
}

// The C interface gives the same bits as the class behind it.
static void cInterface() {
    HotGas h;
    d3p3_hot* c = d3p3_hot_create(nullptr);
    const double at[3] = {0, 0.2, 0}, fire[3] = {9, 0.3, 0};
    h.blast({{0, 0.2, 0}, 2, 0.5f});
    h.burner({3, {9, 0.3, 0}, 0.7f, 70000, 1});
    d3p3_hot_blast(c, at, 2, 0.5f);
    d3p3_hot_burner(c, 3, fire, 0.7f, 70000, 1);
    for (int i = 0; i < 90; ++i) { h.step(kDt); d3p3_hot_step(c, kDt); }
    std::vector<float> out(600 * D3P3_HOT_PUFF_FLOATS);
    const std::vector<HotPuff> v = puffsOf(h);
    CHECK(d3p3_hot_hash(c) == h.stateHash(), "another state through C");
    CHECK(d3p3_hot_puffs(c, out.data(), 600) == int(v.size()) && std::memcmp(out.data(), v.data(), v.size() * sizeof(HotPuff)) == 0, "other parcels through C");
    CHECK(d3p3_hot_flames(c, out.data(), 8) == 1 && d3p3_hot_lights(c, out.data(), 4) >= 1 && d3p3_hot_puffs(nullptr, out.data(), 600) == 0, "counts");
    d3p3_hot_blast(nullptr, at, 1, 1);
    d3p3_hot_destroy(c);
    d3p3_hot_destroy(nullptr);
}

// Three more blasts 40 m away, a tenth of a second later, share the budget with the first fireball and leave it
// whole: it still meets Roberts' size and duration.
static void volley() {
    for (int budget : {160, 600}) {
        HotParams p;
        p.maxPuffs = budget;
        HotGas h(p);
        const float M = 8;
        h.blast({{0, 0, 0}, M, 0});
        double D = 0, duration = 0;
        for (int s = 1; s <= 120; ++s) {
            if (s == 6) for (int k = 1; k < 4; ++k) h.blast({{40.0 * k, 0, 0}, 2, 0.5f});
            h.step(kDt);
            double volume = 0, mass = 0;
            for (const HotPuff& q : puffsOf(h)) {
                if (q.kind == 2 || std::fabs(q.x) > 20) continue;
                const double r = double(q.radius) / hot::kDraw;
                volume += r * r * r;
                mass += r * r * r / double(q.temperature);
            }
            if (mass > 0 && volume / mass > 1100) { duration = s * double(kDt); D = std::max(D, 2 * std::cbrt(volume)); }
        }
        std::printf("first of four blasts, %d parcels: %.2f m, %.2f s\n", budget, D, duration);
        CHECK(std::fabs(D / (5.8 * std::cbrt(double(M))) - 1) < 0.2, "budget %d: diameter %g", budget, D);
        CHECK(std::fabs(duration / (0.45 * std::cbrt(double(M))) - 1) < 0.3, "budget %d: duration %g", budget, duration);
    }
}

// Nothing vanishes while it can be seen: the sum of fade changes little from one step to the next, up to the
// age at which the last parcel goes.
static void fading() {
    HotGas h;
    h.blast({{0, 0.2, 0}, 2, 0.5f});
    double before = 0, most = 0, worst = 0;
    for (int s = 1; s <= 3700; ++s) {
        h.step(kDt);
        double now = 0;
        for (const HotPuff& q : puffsOf(h)) now += double(q.fade);
        most = std::max(most, now);
        worst = std::max(worst, before - now);
        before = now;
    }
    CHECK(puffsOf(h).empty() && most > 100, "after 61 s %zu parcels, %g seen at most", puffsOf(h).size(), most);
    CHECK(worst < 0.02 * most, "%g of %g gone in one step", worst, most);
}

// A blast beyond maxBlasts takes the oldest one's place: its ball is not drawn smaller for it.
static void letGo() {
    HotParams p;
    p.maxPuffs = 2000;
    p.maxBlasts = 1;
    HotGas h(p);
    h.blast({{0, 0.2, 0}, 2, 0});
    for (int i = 0; i < 12; ++i) h.step(kDt);
    const std::vector<HotPuff> a = puffsOf(h);
    h.blast({{100, 0.2, 0}, 2, 0});
    h.step(kDt);
    const std::vector<HotPuff> b = puffsOf(h);
    int seen = 0;
    double worst = 0;
    for (const HotPuff& q : a)
        for (const HotPuff& r : b)
            if (q.seed == r.seed && std::fabs(q.x - r.x) < 2) { ++seen; worst = std::max(worst, std::fabs(double(r.radius / q.radius) - 1)); break; }
    CHECK(seen > int(a.size()) / 2 && worst < 0.15, "%d of %zu parcels, radius changed by %g", seen, a.size(), worst);
}

// Inputs at the ends of what a float holds give numbers, not NaN.
static void extremes() {
    for (float f : {1e-45f, 1e-40f, 1e-3f, 1e5f, 3e38f}) {
        HotGas h;
        h.blast({{0, 0, 0}, f, f});
        h.burner({1, {5, 0, 0}, f, 70000, 0});
        h.burner({2, {9, 0, 0}, 0.7f, f, 1});
        for (int i = 0; i < 90; ++i) h.step(i == 3 ? 1e-40f : kDt);
        bool fine = true;
        for (const HotPuff& q : puffsOf(h)) fine = fine && std::isfinite(q.x + q.y + q.z + q.radius + q.vx + q.vy + q.vz + q.temperature + q.extinction + q.flame + q.fade);
        const HotTotals t = h.totals();
        CHECK(fine && std::isfinite(t.fuelEnergy + t.heat + t.radiated + t.mass + t.massIn), "input %g", double(f));
    }
}

// Processor time of one step with its views, two blasts and a burner; printed, not checked.
static void cost() {
    for (int n : {160, 600, 1200}) {
        HotParams p;
        p.maxPuffs = n;
        HotGas h(p);
        std::vector<HotPuff> v(static_cast<size_t>(n));
        h.burner({1, {20, 0.3, 0}, 0.7f, 70000, 1});
        timespec a, b;
        clock_gettime(CLOCK_PROCESS_CPUTIME_ID, &a);
        for (int i = 0; i < 1200; ++i) {
            if (i % 300 == 0) h.blast({{0, 0.2, 0}, 2, 0.5f});
            h.step(kDt);
            h.puffs(v.data(), n);
        }
        clock_gettime(CLOCK_PROCESS_CPUTIME_ID, &b);
        std::printf("cost with %4d puffs: %.3f ms a step\n", n, (double(b.tv_sec - a.tv_sec) * 1e3 + double(b.tv_nsec - a.tv_nsec) * 1e-6) / 1200);
    }
}

int main() {
    thermal();
    cooling();
    vortex();
    budget();
    fireballs();
    flameHeight();
    puffing();
    front();
    shape();
    grid();
    cInterface();
    volley();
    fading();
    letGo();
    extremes();
    cost();
    return finish("hotgas3d");
}
