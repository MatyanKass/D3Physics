// What soft things cost per 60 Hz step. bench_soft3d [threads] [passes] [row]
// Every scene runs awake; "median" is what a frame costs, "worst" the dearest one. All passes do exactly the same,
// so the least of every step is taken: with 5 passes or more "worst" belongs to the scene, not to the machine.
// With a row (from 0) also its steps: step, sub-steps, contacts, ms.
#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <string>
#include <vector>

#include "d3/core/jobs.h"
#include "d3/physics/d3/soft.h"

using namespace d3;
using namespace d3::phys::dim3;

static constexpr float kDt = 1.0f / 60.0f;

int main(int argc, char** argv) {
    const int threads = argc > 1 ? std::max(1, std::atoi(argv[1])) : 1, passes = argc > 2 ? std::max(1, std::atoi(argv[2])) : 1, only = argc > 3 ? std::atoi(argv[3]) : -1;
    const Quat flat = axisAngle({1, 0, 0}, -1.5707963f);
    struct Row { const char* name; std::function<void(World&, SoftWorld&)> make; };
    const auto floorAndBall = [](World& w) { w.params.groundPlane = true; BodyDef b; b.type = BodyType::Static; b.position = {0, 0.5, 0}; w.addSphere(b, 0.5f); };
    const Row rows[] = {
        {"cloth 64x64, flag in the wind", [&](World&, SoftWorld& s) { s.params.wind = {3, 0, 2}; const int c = s.addCloth({}, {0, 3, 0}, {}, 64, 64, 2, 2); s.pin(c, 0); s.pin(c, 63); }},
        {"cloth 64x64 over a ball and the ground", [&](World& w, SoftWorld& s) { floorAndBall(w); s.addCloth({}, {0, 1.2, 0}, flat, 64, 64, 2, 2); }},
        {"... with self collision", [&](World& w, SoftWorld& s) { floorAndBall(w); ClothDef d; d.selfCollision = true; s.addCloth(d, {0, 1.2, 0}, flat, 64, 64, 2, 2); }},
        {"cloth 64x64 on another one, 10 cm of air under it", [&](World&, SoftWorld& s) { const int c = s.addCloth({}, {0, 1, 0}, flat, 64, 64, 2, 2); for (int i = 0; i < 64; ++i) { s.pin(c, i); s.pin(c, 4032 + i); } s.addCloth({}, {0.01, 1.1, 0.01}, flat, 64, 64, 1.8f, 1.8f); }},
        {"cloth 33x33 on a soft body", [&](World& w, SoftWorld& s) { w.params.groundPlane = true; s.addSoftBox({}, {0, 0.26, 0}, {}, {0.25f, 0.25f, 0.25f}, 6, 6, 6); s.addCloth({}, {0, 0.6, 0}, flat, 33, 33, 1, 1); }},
        {"cloth 64x64 that carries 5 kg", [&](World& w, SoftWorld& s) { const int c = s.addCloth({}, {0, 2, 0}, flat, 64, 64, 2, 2); for (int i : {0, 63, 64 * 63, 4095}) s.pin(c, i); BodyDef b; b.position = {0, 2.3, 0}; b.density = 5 / 0.0335f; w.addSphere(b, 0.2f); }},
        {"cloth 64x64 that carries 50 kg", [&](World& w, SoftWorld& s) { ClothDef d; d.stretch = 1e5f; const int c = s.addCloth(d, {0, 2, 0}, flat, 64, 64, 2, 2); for (int i = 0; i < 64; ++i) { s.pin(c, i); s.pin(c, 4032 + i); } BodyDef b; b.position = {0, 2.3, 0}; b.density = 50 / 0.0335f; w.addSphere(b, 0.2f); }},
        {"rope of 1000 pieces", [&](World&, SoftWorld& s) { const int r = s.addRope({}, {-5, 5, 0}, {5, 5, 0}, 1000, 14); s.pin(r, 0); s.pin(r, 1000); }},
        {"8 ropes of 1000 pieces on the ground", [&](World& w, SoftWorld& s) { w.params.groundPlane = true; for (int i = 0; i < 8; ++i) s.addRope({}, {-5, 0.3, double(i)}, {5, 0.5, double(i)}, 1000, 11); }},
        {"soft body, 2000 tetrahedra", [&](World& w, SoftWorld& s) { w.params.groundPlane = true; s.addSoftBox({}, {0, 1, 0}, axisAngle({0, 0, 1}, 0.3f), {0.5f, 0.25f, 0.25f}, 10, 8, 5); }},
        {"5000 hairs of 8 points in the wind", [&](World&, SoftWorld& s) { s.params.wind = {2, 0, 0}; std::vector<Vec3> r, a; for (int i = 0; i < 5000; ++i) { r.push_back({float(i % 100) * 0.01f, 0, float(i / 100) * 0.01f}); a.push_back({0, 0.2f, 0}); } StrandsDef d; d.collide = false; s.addStrands(d, {0, 0, 0}, {}, r.data(), a.data(), 5000); }},
        {"balloon of 1000 vertices", [&](World& w, SoftWorld& s) {
            w.params.groundPlane = true;
            // a cube of skin, blown up
            std::vector<Vec3> v; std::vector<uint32_t> t; const int N = 13; std::vector<int> id(size_t(N * N * N), -1);
            const auto at = [&](int x, int y, int z) { int& k = id[size_t(x + N * (y + N * z))]; if (k < 0) { k = int(v.size()); v.push_back({(float(x) - 6) / 15, (float(y) - 6) / 15, (float(z) - 6) / 15}); } return uint32_t(k); };
            for (int side = 0; side < 6; ++side) for (int i = 0; i + 1 < N; ++i) for (int j = 0; j + 1 < N; ++j) {
                const auto p = [&](int a, int b) { const int far = side & 1 ? N - 1 : 0; return side / 2 == 0 ? at(far, a, b) : side / 2 == 1 ? at(b, far, a) : at(a, b, far); };
                const uint32_t a = p(i, j), b = p(i + 1, j), c = p(i + 1, j + 1), d = p(i, j + 1);
                if (side & 1) for (uint32_t k : {a, b, c, a, c, d}) t.push_back(k); else for (uint32_t k : {a, c, b, a, d, c}) t.push_back(k);
            }
            ClothDef d; d.pressure = 1000; s.addClothMesh(d, {0, 1, 0}, {}, v.data(), int(v.size()), t.data(), int(t.size() / 3)); }},
    };
    std::printf("%d thread(s), 4 sub-steps, ms per step\n%-42s %9s %8s %8s %8s %9s %8s\n", threads, "", "particles", "best", "median", "worst", "contacts", "kB");
    Jobs jobs(threads);
    for (const Row& r : rows) {
        if (only >= 0 && &r != &rows[only]) continue;
        std::vector<double> ms;
        std::vector<int> fine, touch;
        int particles = 0, contacts = 0; size_t bytes = 0;
        for (int pass = 0; pass < passes; ++pass) {
            World w; SoftWorld s; s.setJobs(&jobs); s.params.enableSleep = false;
            r.make(w, s);
            for (int i = 0; i < 360; ++i) {
                s.step(w, kDt);
                if (i < 60) continue;
                const SoftStats& t = s.stats();
                if (pass == 0) { ms.push_back(double(t.msTotal)); fine.push_back(t.substeps); touch.push_back(t.contacts); }
                else ms[size_t(i - 60)] = std::min(ms[size_t(i - 60)], double(t.msTotal));
                contacts = std::max(contacts, t.contacts);
            }
            particles = s.stats().particles; bytes = s.memoryBytes();
        }
        if (only >= 0) for (size_t i = 0; i < ms.size(); ++i) std::printf("%zu %d %d %.3f\n", i + 60, fine[i], touch[i], ms[i]);
        std::sort(ms.begin(), ms.end());
        std::printf("%-42s %9d %8.3f %8.3f %8.3f %9d %8zu\n", r.name, particles, ms[0], ms[ms.size() / 2], ms.back(), contacts, bytes / 1024);
    }
    return 0;
}
