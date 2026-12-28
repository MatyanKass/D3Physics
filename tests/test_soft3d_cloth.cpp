// Fabrics in the air: weight, the force on a flag against EN 1991-1-4, its beat, sheets that push nothing,
// the same bits on any number of threads and no memory taken while they flutter.
#include <atomic>
#include <cinttypes>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <new>
#include <vector>

#include "check.h"
#include "d3/core/jobs.h"
#include "d3/physics/d3/soft.h"

static std::atomic<int64_t> g_news{0};
static void* take(size_t n, size_t align) {
    ++g_news;
    char* raw = static_cast<char*>(std::malloc(n + align + sizeof(void*)));
    if (!raw) std::abort();
    const uintptr_t at = (reinterpret_cast<uintptr_t>(raw) + sizeof(void*) + align - 1) / align * align;
    reinterpret_cast<void**>(at)[-1] = raw;
    return reinterpret_cast<void*>(at);
}
static void give(void* p) { if (p) std::free(static_cast<void**>(p)[-1]); }
void* operator new(size_t n) { return take(n, 16); }
void* operator new(size_t n, std::align_val_t a) { return take(n, size_t(a)); }
void* operator new(size_t n, const std::nothrow_t&) noexcept { return take(n, 16); }
void* operator new(size_t n, std::align_val_t a, const std::nothrow_t&) noexcept { return take(n, size_t(a)); }
void operator delete(void* p) noexcept { give(p); }
void operator delete(void* p, size_t) noexcept { give(p); }
void operator delete(void* p, std::align_val_t) noexcept { give(p); }
void operator delete(void* p, size_t, std::align_val_t) noexcept { give(p); }

using namespace d3;
using namespace d3::phys::dim3;

static constexpr float kDt = 1.0f / 60.0f;
static const Quat kFlat = axisAngle({1, 0, 0}, -1.5707963f);

int main() {
    // 1. A sheet on its upper edge weighs what its fabric does, and the water in it on top.
    for (Fabric f : {Fabric::Nylon, Fabric::Canvas, Fabric::Tarpaulin, Fabric::Rubber}) {
        World w; SoftWorld s; s.params.enableSleep = false;
        const ClothDef d = clothOf(f); const int c = s.addCloth(d, {0, 3, 0}, {}, 13, 9, 1.2f, 0.8f);
        for (int i = 0; i < 13; ++i) s.pin(c, i);
        for (float water : {0.0f, 0.3f}) {
            s.setLoad(c, water);
            float up = 0;
            for (int i = 0; i < 480; ++i) { s.step(w, kDt); if (i >= 360) for (int k = 0; k < 13; ++k) up += s.pinForce(c, k).y / 120; }
            const float want = (d.density + water) * 0.96f * 9.81f;
            CHECK(std::fabs(std::fabs(up) - want) < 0.05f * want, "fabric %d with %.1f kg/m2 of water: hangs with %.3f N, weighs %.3f", int(f), double(water), double(up), double(want));
        }
    }
    // 2. A free flag held along one side. Drag: EN 1991-1-4:2005, table 7.15, c = 0.02 + 0.7 m / (rho h) (A / h^2)^-1.25. The beat:
    // f L / U between 0.1 and 1 or so in experiments (Taneda 1968), and as good as constant (Virot et al. 2013).
    {
        const float L = 2.3f, H = 1.4f, m = 0.15f; float beat[2] = {};
        for (int k = 0; k < 2; ++k) {
            const float U = k ? 15.0f : 10.0f;
            World w; SoftWorld s; s.params.wind = {U, 0, 0.2f}; s.params.enableSleep = false;
            ClothDef d; d.density = m; d.stretch = 20000; d.bend = 1e-5f; d.flutter = 1; d.collide = false;
            const int f = s.addCloth(d, {L / 2, 3, 0}, {}, 33, 21, L, H);
            for (int r = 0; r < 21; ++r) s.pin(f, r * 33);
            std::vector<float> tip, half; double drag = 0;
            for (int i = 0; i < 1200; ++i) {
                s.step(w, kDt); if (i < 300) continue;
                for (int r = 0; r < 21; ++r) drag += std::fabs(s.pinForce(f, r * 33).x) / 900;
                const SoftView v = s.view(f); tip.push_back(v.z[10 * 33 + 32]); half.push_back(v.z[10 * 33 + 20]);
            }
            const double c = drag / (0.5 * 1.2 * U * U * L * H), en = 0.02 + 0.7 * m / (1.2 * H) * std::pow(L / H, -1.25);
            CHECK(std::fabs(c / en - 1) < 0.35, "flag at %.0f m/s: drag %.4f, the standard says %.4f", double(U), c, en);
            double mean = 0, var = 0; for (float a : tip) mean += a / double(tip.size());
            int turns = 0;
            for (size_t i = 0; i < tip.size(); ++i) { var += (tip[i] - mean) * (tip[i] - mean) / double(tip.size()); turns += i && (tip[i - 1] - mean) * (tip[i] - mean) < 0; }
            beat[k] = float(turns) / 2 / 15 * L / U;
            CHECK(var > 0.01 * 0.01, "flag at %.0f m/s hangs still", double(U));
            CHECK(beat[k] > 0.1f && beat[k] < 1.3f, "flag at %.0f m/s: f L / U = %.2f", double(U), double(beat[k]));
            // the waves run from the pole to the free side: the tip does later what the middle did
            double best = -1e9; int late = 0;
            for (int lag = -6; lag <= 6; ++lag) { double sum = 0; for (size_t i = 6; i + 6 < tip.size(); ++i) sum += double(half[i]) * tip[size_t(int(i) + lag)]; if (sum > best) { best = sum; late = lag; } }
            CHECK(late > 0, "flag at %.0f m/s: the wave runs the wrong way, %d steps", double(U), late);
            std::printf("flag %.0f m/s: drag %.4f (EN %.4f), f L / U %.2f, tip %d steps after the middle\n", double(U), c, en, double(beat[k]), late);
        }
        CHECK(beat[1] / beat[0] > 0.6f && beat[1] / beat[0] < 1.7f, "f L / U is not nearly constant: %.2f and %.2f", double(beat[0]), double(beat[1]));
    }
    // 3. A sheet that pushes nothing: the box below moves as if it were not there, and still holds it up.
    {
        DVec3 at[2]; float low = 0;
        for (int with = 0; with < 2; ++with) {
            World w; w.params.groundPlane = true; SoftWorld s;
            BodyDef bd; bd.position = {0, 0.5, 0}; bd.linearVelocity = {1.0f, 0, 0}; const int b = w.addBox(bd, {0.4f, 0.4f, 0.4f});
            int c = -1;
            if (with) { ClothDef d = clothOf(Fabric::Tarpaulin); d.pushes = false; c = s.addCloth(d, {0, 1.2, 0}, kFlat, 15, 15, 1.4f, 1.4f); }
            for (int i = 0; i < 240; ++i) s.step(w, kDt);
            at[with] = w.position(b);
            if (with) low = float(s.view(c).origin.y + double(s.view(c).at(7 * 15 + 7).y) - at[1].y);
        }
        CHECK(at[0].x == at[1].x && at[0].y == at[1].y && at[0].z == at[1].z, "a sheet with pushes = false moved the box");
        CHECK(low > 0.39f && low < 0.60f, "the middle of the sheet lies %.3f m over the middle of the box", double(low));
    }
    // 4. Gusts, flutter, tears, a sheet of each sort on the same moving box: same bits on any threads.
    {
        uint64_t one = 0;
        for (int threads : {1, 3, 4}) {
            Jobs jobs(threads); World w; w.params.groundPlane = true; w.setJobs(&jobs); SoftWorld s; s.setJobs(&jobs);
            s.params.wind = {9, 0, 2}; s.params.gusts = 0.3f; s.params.enableSleep = false;
            ClothDef d = clothOf(Fabric::Nylon); const int f = s.addCloth(d, {0, 4, 0}, {}, 25, 16, 2.3f, 1.4f);
            for (int r = 0; r < 16; ++r) s.pin(f, r * 25);
            BodyDef bd; bd.position = {0, 0.4, 5}; bd.density = 2000; const int b = w.addBox(bd, {0.8f, 0.4f, 0.8f});
            for (int k = 0; k < 4; ++k) {   // two of each, high above each other
                ClothDef t = clothOf(k < 2 ? Fabric::Tarpaulin : Fabric::Canvas); t.pushes = k & 1; const int c = s.addCloth(t, {0, 1.0 + 0.3 * k, 5}, kFlat, 13, 13, 2.2f, 2.2f);
                for (int e : {0, 12, 156, 168}) s.pin(c, e, b);
            }
            for (int i = 0; i < 240; ++i) s.step(w, kDt);
            for (int i = 0; i < 120; ++i) s.step(w, kDt);
            const uint64_t h = s.stateHash() ^ w.stateHash() * 3;
            if (threads == 1) { one = h; std::printf("fluttering sheets hash: 0x%016" PRIx64 "\n", h); }
            CHECK(h == one, "%d threads: other bits", threads);
        }
    }
    // 5. Sheets in gusty wind take no memory once under way. (Lists of contacts grow when more touches than ever before.)
    {
        Jobs jobs(3); World w; w.setJobs(&jobs); SoftWorld s; s.setJobs(&jobs);
        s.params.wind = {9, 0, 2}; s.params.gusts = 0.3f; s.params.enableSleep = false;
        for (int k = 0; k < 3; ++k) { const int f = s.addCloth(clothOf(Fabric(k)), {4.0 * k, 4, 0}, {}, 25, 16, 2.3f, 1.4f); for (int r = 0; r < 16; ++r) s.pin(f, r * 25); }
        for (int i = 0; i < 120; ++i) s.step(w, kDt);
        const int64_t before = g_news;
        for (int i = 0; i < 600; ++i) s.step(w, kDt);
        CHECK(g_news == before, "%lld blocks of memory taken while sheets flutter", (long long)(g_news - before));
    }
    return finish("soft3d_cloth");
}
