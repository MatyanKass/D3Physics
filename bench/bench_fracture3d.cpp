// 3D destruction: cutting a box, a pane and a ball into pieces; a wall of 500 bricks hit by a car.
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <string>
#include <vector>

#include "d3/core/jobs.h"
#include "d3/core/math.h"
#include "d3/physics/d3/fracture.h"

using namespace d3;
using namespace d3::phys::dim3;
using Clock = std::chrono::steady_clock;

static double since(Clock::time_point t) { return std::chrono::duration<double, std::milli>(Clock::now() - t).count(); }

int main(int argc, char** argv) {
    const int threads = argc > 1 ? std::max(1, std::atoi(argv[1])) : 1;
    Jobs jobs(threads);
    std::printf("%d thread(s)\n", threads);
    // the whole way: cells, hulls with their mass, new bodies in the world
    for (const char* what : {"box", "pane", "ball"})
        for (int n : {10, 30, 100}) {
            std::vector<double> ms;
            double made = 0;
            for (int k = 0; k < 300; ++k) {
                World w; w.params.gravity = {};
                if (threads > 1) w.setJobs(&jobs);
                Fracture f(w);
                f.params.seed = uint32_t(k + 1); f.params.minPiece = 0;
                BodyDef bd;
                const int b = what[0] == 'b' && what[1] == 'o' ? w.addBox(bd, {0.5f, 0.4f, 0.3f}) : what[0] == 'p' ? w.addBox(bd, {1, 0.7f, 0.004f}) : w.addSphere(bd, 0.4f);
                f.makeBreakable(b, what[0] == 'p' ? kFractureGlass : kFractureConcrete);
                const auto t = Clock::now();
                made += double(f.shatter(b, DVec3{Vec3{0.2f, 0.1f, 0.3f}}, {0, 0, -1}, n).size());
                ms.push_back(since(t));
            }
            std::sort(ms.begin(), ms.end());
            std::printf("%-4s into %3d (%.1f made): best %.3f ms, median %.3f ms\n", what, n, made / 300, ms[0], ms[150]);
        }
    // a car of 1200 kg at 20 m/s against 500 bricks
    for (int limit : {64, 256, 0}) {
        World w; w.params.groundPlane = true;
        if (threads > 1) w.setJobs(&jobs);
        Fracture f(w);
        f.params.maxPiecesPerStep = limit;
        BodyDef bd; bd.type = BodyType::Static; bd.density = 1900;
        const auto t0 = Clock::now();
        const int wall = f.addBrickWall(bd, 6.4f, 3.2f, {0.144f, 0.072f, 0.1f}, f.brickWork());
        const double build = since(t0);
        const size_t before = w.shapes(wall).size();
        BodyDef cd; cd.position = {0, 0.8f, 4}; cd.linearVelocity = {0, 0, -20};
        const int car = w.addBox(cd, {0.9f, 0.5f, 2});
        w.setMass(car, 1200);
        double worldWorst = 0, mineWorst = 0, sum = 0, idle = 0, late = 0;
        const int steps = 900;
        for (int i = 0; i < steps; ++i) {
            const auto a = Clock::now();
            w.step(1 / 60.0f);
            const double x = since(a);
            const auto b = Clock::now();
            f.step(1 / 60.0f);
            const double y = since(b);
            if (i == 4) idle = y;
            if (i >= steps - 60) late += (x + y) / 60;
            if (i < 180) sum += (x + y) / 180;
            worldWorst = std::max(worldWorst, x);
            mineWorst = std::max(mineWorst, y);
        }
        std::printf("wall of %zu bricks (built in %.1f ms), at most %3d cells per step: %zu bricks out, %d pieces, car at %.1f m/s;\n    before the hit %.4f ms, worst step: world %.2f ms, fracture %.2f ms; mean of the first 3 s %.2f ms, after 15 s %.4f ms, %d awake\n",
                    before, build, limit, before - w.shapes(wall).size(), f.debrisCount(), double(length(w.linearVelocity(car))), idle, worldWorst, mineWorst, sum, late, w.awakeCount());
    }
    return 0;
}
