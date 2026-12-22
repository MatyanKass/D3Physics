// Flux: cost of light. A town block with cars and lamps, viewer driving; near level 64^3 and 128^3.
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <ctime>
#include <vector>

#include "d3/core/jobs.h"
#include "d3/core/math.h"
#include "d3/physics/d3/flux.h"

using namespace d3;
using namespace d3::phys::dim3;
using Clock = std::chrono::steady_clock;
static double ms(Clock::time_point t) { return std::chrono::duration<double, std::milli>(Clock::now() - t).count(); }

static std::vector<int> town(World& w, Flux& f) {
    FluxMaterial m;
    m.albedo = {0.3f, 0.3f, 0.32f, 0.1f}; f.setMaterial(1, m);
    m.albedo = {0.65f, 0.55f, 0.45f, 0.1f}; f.setMaterial(2, m);
    m.albedo = {0.5f, 0.1f, 0.1f, 0.1f}; f.setMaterial(3, m);
    m = FluxMaterial{}; m.clear = true; f.setMaterial(4, m);
    auto fixed = [&](Vec3 at, Vec3 half, uint8_t mat) { BodyDef b; b.type = BodyType::Static; b.position = at; b.material = mat; w.addBox(b, half); };
    fixed({0, -1, 0}, {400, 1, 400}, 1);
    Rng r(3);
    for (int x = -6; x <= 6; ++x) for (int z = -6; z <= 6; ++z) {  // hollow houses with a window side
        const float h = r.range(3, 9), cx = float(x) * 24, cz = float(z) * 24;
        fixed({cx - 7, h, cz}, {0.15f, h, 7}, 2); fixed({cx + 7, h, cz}, {0.15f, h, 7}, 2);
        fixed({cx, h, cz - 7}, {7, h, 0.15f}, 2); fixed({cx, 2 * h, cz}, {7.2f, 0.15f, 7.2f}, 2);
        fixed({cx, 0.5f, cz + 7}, {7, 0.5f, 0.15f}, 2); fixed({cx, h + 1.5f, cz + 7}, {7, h - 1.5f, 0.15f}, 2);
        fixed({cx, 2, cz + 7}, {7, 1, 0.01f}, 4);
        fixed({cx + 2, 0.5f, cz}, {0.8f, 0.5f, 0.5f}, 3);
    }
    std::vector<int> cars;
    for (int i = 0; i < 16; ++i) {
        BodyDef b; b.type = BodyType::Kinematic; b.material = 3;
        b.position = {12 + 1.5 * (i % 2), 0.8, -60.0 + 9 * i};
        cars.push_back(w.addBox(b, {0.9f, 0.6f, 2.1f}));
    }
    FluxSun s; s.direction = normalize(Vec3{0.5f, -0.8f, 0.3f}); s.irradiance = {145, 140, 125, 480};
    f.setSun(s);
    f.setSky({{12, 20, 38, -30}, {28, 31, 36, -10}, {7, 7, 7, 0}});
    for (int i = 0; i < 2; ++i) {  // headlights of the first car
        LampDef l; l.type = LampType::Spot; l.body = cars[0]; l.position = {i ? 0.6 : -0.6, 0, 2.15}; l.direction = {0, -0.05f, 1}; l.intensity = {200, 200, 180, 50}; l.range = 40; l.innerAngle = 0.1f; l.outerAngle = 0.4f;
        f.addLamp(l);
    }
    for (int i = 0; i < 6; ++i) { LampDef l; l.position = {double(i * 24 - 60), 3, 0}; l.intensity = {10, 9, 7, 5}; l.range = 12; f.addLamp(l); }
    return cars;
}

// The mean over all steps is what counts for the target; on a busy machine look at the processor time.
int main(int argc, char**) {
    for (int cells : {64, 128}) for (int threads : {1, 4}) {
        if (argc > 1 && (cells != 64 || threads != 1)) continue;  // quick
        World w; Flux f; Jobs jobs(threads);
        f.setJobs(&jobs);
        f.params.cells = cells; f.params.cellSize = cells == 64 ? 0.5f : 0.25f;
        if (cells == 128) f.params.directions = 2;
        const std::vector<int> cars = town(w, f);
        DVec3 eye{12, 2, -60};
        auto t = Clock::now();
        f.settle(w, eye, 1);
        const double load = ms(t);
        double full = 1e9;
        for (int i = 0; i < 3; ++i) { t = Clock::now(); f.settle(w, eye, 1); full = std::min(full, ms(t)); }
        std::vector<double> step;
        double tables = 0, cpu = 0, work = 0;
        for (int i = 0; i < 600; ++i) {
            for (size_t c = 0; c < cars.size(); ++c) { const DVec3 p = w.worldPosition(cars[c]); w.setTransform(cars[c], {p.x, p.y, p.z + 0.25}, Quat{}); }
            eye.z += 0.25;  // 54 km/h
            t = Clock::now();
            const std::clock_t c0 = std::clock();
            f.update(w, eye);
            cpu += double(std::clock() - c0) * 1000 / CLOCKS_PER_SEC;
            work += f.stats().work;
            step.push_back(ms(t));
            tables += double(f.stats().msTables);
        }
        std::vector<double> s = step;
        std::sort(s.begin(), s.end());
        double sum = 0;
        for (double x : s) sum += x;
        std::printf("%3d^3, 3 levels, %d thread(s): first %7.1f ms, all levels once %6.1f ms | driving: mean %.2f median %.2f p99 %.2f max %.2f ms (tables %.2f), processor time %.2f, work %.0f, %d cycles in 600 steps | %d surfels %d probes %.1f MB\n", cells, threads,
                    load, full, sum / 600, s[300], s[594], s[599], tables / 600, cpu / 600, work / 600, f.stats().cycles, f.stats().surfels, f.stats().probes, double(f.memoryBytes()) / 1048576);
    }
    // ---- the same with a listener in the car: reverberation at its own budget; one question about a source
    if (argc <= 1) {
        World w; Flux f;
        const std::vector<int> cars = town(w, f);
        DVec3 eye{12, 2, -60};
        f.setListener(eye);
        f.settle(w, eye, 1);
        double sound = 0, ask = 0;
        for (int i = 0; i < 600; ++i) {
            for (size_t c = 0; c < cars.size(); ++c) { const DVec3 p = w.worldPosition(cars[c]); w.setTransform(cars[c], {p.x, p.y, p.z + 0.25}, Quat{}); }
            eye.z += 0.25;
            f.setListener(eye, cars[0]);
            f.update(w, eye);
            sound += double(f.stats().msSound);
            const auto t = Clock::now();
            float all = 0;
            for (int k = 0; k < 16; ++k) all += f.soundPath(w.worldPosition(cars[size_t(k)]), cars[size_t(k)]).direct[3] + f.soundPath({eye.x - 8 - k, 1.5, eye.z + 3 * k - 20}).around[3];
            ask += ms(t) / 32;
            if (all < 0) return 1;
        }
        std::printf(" 64^3 with a listener: %.2f ms per step for reverberation, %.1f us per question about a source\n", sound / 600, ask / 600 * 1000);
    }
    return 0;
}
