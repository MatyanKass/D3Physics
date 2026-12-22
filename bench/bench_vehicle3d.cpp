// Vehicles: ms per car and step (1/60 s) for the vehicle model alone, next to the time of the world.
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>

#include "d3/core/detmath.h"
#include "d3/core/jobs.h"
#include "d3/physics/d3/vehicle.h"

using namespace d3;
using namespace d3::phys::dim3;

namespace {
enum Ground { Plane, Mesh, Field };
const char* const kName[3] = {"plane", "mesh", "height field"};

float hill(float x, float z) { return 0.6f * det::sin(0.09f * x) * det::cos(0.07f * z); }

void ground(World& w, Ground kind) {
    if (kind == Plane) { w.params.groundPlane = true; return; }
    constexpr int n = 301;
    constexpr float cell = 2;
    BodyDef bd;
    bd.type = BodyType::Static;
    std::vector<float> h;
    std::vector<Vec3> v;
    std::vector<uint32_t> t;
    for (int z = 0; z < n; ++z) for (int x = 0; x < n; ++x) {
        const float px = (float(x) - 150) * cell, pz = (float(z) - 150) * cell;
        h.push_back(hill(px, pz));
        v.push_back({px, h.back(), pz});
    }
    if (kind == Field) { w.addHeightField(bd, makeHeightField(n, n, cell, h)); return; }
    for (int z = 0; z + 1 < n; ++z) for (int x = 0; x + 1 < n; ++x) {
        const uint32_t a = uint32_t(z * n + x), b = a + 1, c = a + uint32_t(n), d = c + 1;
        t.insert(t.end(), {a, c, b, b, c, d});
    }
    w.addMesh(bd, buildMesh(v.data(), int(v.size()), t.data(), int(t.size() / 3)));
}

struct Times { double vehicle, world; };
// cars circle in their own places; the median of 200 steps
Times run(Ground kind, int count, int threads, int rays, VehiclePreset preset, bool parked = false) {
    Jobs jobs(threads);
    World w;
    ground(w, kind);
    if (threads > 1) w.setJobs(&jobs);
    std::vector<Vehicle> cars;
    const int side = int(std::ceil(std::sqrt(float(count))));
    for (int i = 0; i < count; ++i) {
        const float x = (float(i % side) - 0.5f * float(side)) * 30, z = (float(i / side) - 0.5f * float(side)) * 30;
        VehicleDef d = vehiclePreset(preset);
        d.rays = rays;
        cars.push_back(Vehicle(w, d, {x, hill(x, z) * float(kind != Plane) + 0.2f, z}));
    }
    std::vector<double> a, b;
    for (int i = 0; i < 380; ++i) {
        for (Vehicle& c : cars) if (!parked) { c.input.steer = 0.7f; c.input.throttle = c.state().speed < 9 ? 0.6f : 0.1f; }
        const VehicleStats s = updateVehicles(w, cars.data(), count, 1 / 60.0f, threads > 1 ? &jobs : nullptr);
        const auto t0 = std::chrono::steady_clock::now();
        w.step(1 / 60.0f);
        if (i >= 180) { a.push_back(double(s.ms)); b.push_back(std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count()); }
    }
    std::sort(a.begin(), a.end());
    std::sort(b.begin(), b.end());
    return {a[100], b[100]};
}
// the machine is shared: the best of three
void show(const char* what, Ground kind, int count, int threads, int rays, VehiclePreset preset, bool parked = false) {
    Times best{1e9, 1e9};
    for (int i = 0; i < 3; ++i) { const Times t = run(kind, count, threads, rays, preset, parked); best = {std::min(best.vehicle, t.vehicle), std::min(best.world, t.world)}; }
    std::printf("%-22s %-12s cars %4d threads %d rays %d: %.5f ms per car, vehicles %.3f ms, world %.3f ms\n", what, kName[kind], count, threads, rays, best.vehicle / count, best.vehicle, best.world);
}
}  // namespace

int main() {
    for (Ground g : {Plane, Mesh, Field}) for (int rays : {1, 3, 5}) show("arcade", g, 1, 1, rays, VehiclePreset::Arcade);
    for (Ground g : {Plane, Mesh, Field}) for (int threads : {1, 2, 4}) show("arcade", g, 100, threads, 3, VehiclePreset::Arcade);
    show("truck", Mesh, 100, 1, 3, VehiclePreset::Truck);
    show("tank", Mesh, 100, 1, 3, VehiclePreset::Tank);
    show("motorcycle", Mesh, 100, 1, 3, VehiclePreset::Motorcycle);
    show("arcade, parked", Mesh, 100, 1, 3, VehiclePreset::Arcade, true);
    return 0;
}
