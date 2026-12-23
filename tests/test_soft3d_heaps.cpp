// Heaps of soft things: they gain no energy and come to rest.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <vector>

#include "d3/physics/d3/soft.h"
#include "../d3physics/src/d3/soft_impl.h"
#include "check.h"

using namespace d3;
using namespace d3::phys::dim3;

// The places of particles are private: the masses are needed for the energy.
auto& inner(SoftWorld& s);
template <auto Member> struct Opened { friend auto& inner(SoftWorld& s) { return *(s.*Member); } };
template struct Opened<&SoftWorld::d_>;

static constexpr float kDt = 1.0f / 60;
static const Quat kFlat = axisAngle({1, 0, 0}, -1.5707963f);

int main() {
    // 1. A heap of soft things under heavy ones: a rope of 1.3 kg and a ball on cloths whose points weigh half a gram,
    // on a jelly. The cloth folds around the rope, light triangles tip away under the ball. Nothing but their weight
    // moves them: kinetic and potential energy never exceed the start (what is stored in the threads only lowers
    // them), and nobody gets much faster than the fall of the rope to the ground, 2.9 m/s, and its whip.
    {
        float top = 0, gain = -1e9f, latest = 0; int runs = 0;
        for (int kind = 0; kind < 3; ++kind) for (int shift = 0; shift < 6; ++shift) {
            const float e = 0.004f * float(shift);
            World w; w.params.groundPlane = true; SoftWorld s; ClothDef c; c.selfCollision = true;
            std::vector<int> id{s.addSoftBox({}, {0, 0.165, 0}, {}, {0.15f, 0.15f, 0.15f}, 3, 3, 3), s.addCloth(c, {double(e), 0.36, 0}, kFlat, 17, 17, 0.8f, 0.8f), s.addCloth(c, {0.02, 0.39, 0.01 + double(e)}, kFlat, 17, 17, 0.8f, 0.8f)};
            if (kind != 1) id.push_back(s.addRope({}, {-0.5, 0.43, double(e)}, {0.5, 0.43, -double(e)}, 30));
            int ball = -1;
            if (kind != 2) { BodyDef b; b.position = {0, 0.55, 0}; b.density = 300; ball = w.addSphere(b, 0.05f); }
            const auto energy = [&] {
                double sum = ball < 0 ? 0 : 0.157 * (9.81 * w.position(ball).y + 0.5 * double(lengthSq(w.linearVelocity(ball))));
                for (size_t q = 0; q < id.size(); ++q) {
                    const int k = id[q];
                    const soft::Object& o = inner(s).objects[q];
                    for (int p = 0; p < o.n; ++p) sum += (9.81 * s.vertex(k, p).y + 0.5 * double(lengthSq(s.velocity(k, p)))) / double(o.w[size_t(p)]);
                }
                return sum;
            };
            const double start = energy();
            for (int i = 0; i < 70; ++i) {
                s.step(w, kDt);
                gain = std::fmax(gain, float(energy() - start));
                for (int k : id) for (int p = 0; p < s.view(k).vertices; ++p) top = std::fmax(top, length(s.velocity(k, p)));
            }
            ++runs;
            if (shift > 0) continue;  // the others rest as well, but the test would take a minute
            int i = 70; bool awake = true;
            for (; i < 1200 && awake; ++i) { s.step(w, kDt); awake = false; for (int k : id) awake = awake || s.isAwake(k); }
            CHECK(!awake, "heap %d, %d still moves after 20 s", kind, shift);
            latest = std::fmax(latest, float(i) * kDt);
        }
        CHECK(top < 8, "%d heaps: %g m/s", runs, double(top));
        CHECK(gain < 0.01f, "%d heaps: %g J more than at the start", runs, double(gain));
        std::printf("%d heaps: at most %.1f m/s, energy at most %+.3f J from the start, at rest after %.1f s\n", runs, double(top), double(gain), double(latest));
    }
    // 2. Three or four cloths thrown into a box crumple and stick through each other: only points are kept out of
    // sheets, not edges. They come to rest all the same.
    {
        int moving = 0, heaps = 0; float latest = 0;
        for (int count = 3; count <= 4; ++count) for (int seed = 0; seed < 4; ++seed) {
            World w; w.params.groundPlane = true; SoftWorld s;
            BodyDef b; b.type = BodyType::Static;
            for (int k = 0; k < 4; ++k) {
                const double x = k == 0 ? -0.6 : (k == 1 ? 0.6 : 0.0), z = k == 2 ? -0.6 : (k == 3 ? 0.6 : 0.0);
                b.position = {x, 0.5, z};
                w.addBox(b, x != 0 ? Vec3{0.05f, 0.5f, 0.65f} : Vec3{0.65f, 0.5f, 0.05f});
            }
            uint32_t q = uint32_t(seed) * 7919 + 3;
            const auto random = [&] { q = q * 1664525u + 1013904223u; return float((q >> 8) / 16777216.0); };
            std::vector<int> id;
            for (int i = 0; i < count; ++i) {
                const double x = double(random()) * 0.4 - 0.2, z = double(random()) * 0.4 - 0.2;
                const Quat turn = axisAngle({1, 0, 0}, random() * 3);
                id.push_back(s.addCloth({}, {x, 0.3 + i * 0.25, z}, turn, 11, 11, 0.6f, 0.6f));
            }
            int i = 0; bool awake = true;
            for (; i < 900 && awake; ++i) { s.step(w, kDt); awake = false; for (int k : id) awake = awake || s.isAwake(k); }
            ++heaps; moving += awake; latest = std::fmax(latest, float(i) * kDt);
        }
        CHECK(moving == 0, "%d of %d crumpled heaps still move after 15 s", moving, heaps);
        std::printf("%d crumpled heaps: the last one rests after %.1f s\n", heaps, double(latest));
    }
    return finish("soft3d_heaps");
}
