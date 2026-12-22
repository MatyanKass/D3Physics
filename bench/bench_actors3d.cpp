// Characters and ragdolls: ms per piece and step (1/60 s), the module alone and the world with it.
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <vector>

#include "d3/core/detmath.h"
#include "d3/physics/d3/character.h"
#include "d3/physics/d3/ragdoll.h"

using namespace d3;
using namespace d3::phys::dim3;

namespace {
constexpr float kDt = 1.0f / 60.0f;
double now() { return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now().time_since_epoch()).count(); }

// hills of triangles with blocks and stairs on them
void ground(World& w) {
    constexpr int n = 120;
    std::vector<float> h;
    for (int z = 0; z < n; ++z) for (int x = 0; x < n; ++x) h.push_back(0.5f * det::sin(0.2f * float(x)) * det::cos(0.17f * float(z)));
    BodyDef b;
    b.type = BodyType::Static;
    auto field = makeHeightField(n, n, 1, h);
    w.addHeightField(b, field);
    Rng r(3);
    for (int i = 0; i < 300; ++i) {
        const float x = r.range(-55, 55), z = r.range(-55, 55), y = r.range(0.1f, 1);
        b.position = {double(x), double(field->heightAt(x, z)), double(z)};
        w.addBox(b, {1, y, 1});
    }
}
struct Times { double own, world; };
Times median(std::vector<double>& a, std::vector<double>& b, int count) {
    std::nth_element(a.begin(), a.begin() + long(a.size() / 2), a.end());
    std::nth_element(b.begin(), b.begin() + long(b.size() / 2), b.end());
    return {a[a.size() / 2] / count, b[b.size() / 2] / count};
}
Times walkers(int count) {
    World w;
    ground(w);
    std::vector<Character> c;
    for (int i = 0; i < count; ++i) c.push_back(Character(w, {}, {double(i % 10) * 9 - 40, 2.5, double(i / 10) * 9 - 40}));
    std::vector<double> a, b;
    for (int i = 0; i < 400; ++i) {
        for (int k = 0; k < count; ++k) { const float t = float(i) * 0.02f + float(k); c[size_t(k)].input.move = {det::cos(t), 0, det::sin(t)}; }
        const double t0 = now();
        updateCharacters(w, c.data(), count, kDt);
        const double t1 = now();
        w.step(kDt);
        if (i >= 100) { a.push_back(t1 - t0); b.push_back(now() - t1); }
    }
    return median(a, b, count);
}
Times men(int count, bool pinned) {
    World w;
    ground(w);
    std::vector<Ragdoll> m;
    for (int i = 0; i < count; ++i) {
        m.push_back(Ragdoll(w, {}, {double(i % 10) * 9 - 40, 2, double(i / 10) * 9 - 40}));
        if (pinned) m.back().fade(1, 1, 0);
    }
    std::vector<double> a, b;
    for (int i = 0; i < (pinned ? 240 : 100); ++i) {  // limp ones: while they fall and roll
        const double t0 = now();
        for (Ragdoll& r : m) {
            if (pinned) {
                RagdollPose p = r.rest(r.state().feet);
                p.bone[int(Bone::LowerArmL)] = p.bone[int(Bone::HandL)] = axisAngle({1, 0, 0}, -1 + 0.5f * det::sin(0.1f * float(i)));
                r.follow(p);
            }
            r.update(w, kDt);
        }
        const double t1 = now();
        w.step(kDt);
        if (i >= 40) { a.push_back(t1 - t0); b.push_back(now() - t1); }
    }
    return median(a, b, count);
}
template <class F> void show(const char* name, F&& f) {
    Times best{1e9, 1e9};
    for (int i = 0; i < 5; ++i) { const Times t = f(); best = {std::min(best.own, t.own), std::min(best.world, t.world)}; }
    std::printf("%-28s module %.4f ms, world %.4f ms per piece\n", name, best.own, best.world);
}
}  // namespace

int main() {
    show("1 character", [] { return walkers(1); });
    show("100 characters", [] { return walkers(100); });
    show("1 limp ragdoll", [] { return men(1, false); });
    show("30 limp ragdolls", [] { return men(30, false); });
    show("30 animated ragdolls", [] { return men(30, true); });
    return 0;
}
