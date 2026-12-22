#include "check.h"
#include "d3/physics/d3/governor.h"
#include <cmath>
#include <vector>
using namespace d3::phys::dim3;
using Costs = std::array<float, size_t(kParts)>;

// A pretend device: every part costs its full price times its quality, plus a fixed fifth.
static Costs price(const Costs& full, const QualityMix& q) {
    Costs c{};
    for (size_t i = 0; i < c.size(); ++i) c[i] = full[i] * (0.2f + 0.8f * q.of[i]);
    return c;
}
static float sum(const Costs& c) { float s = 0; for (float v : c) s += v; return s; }

int main() {
    const float dt = 1.0f / 60;
    {   // the ladder: never better further down, rigid bodies untouched, order debris, water, light
        int first[kParts];
        for (int p = 0; p < kParts; ++p) {
            first[p] = 99;
            for (int r = 1; r < Governor::kRungs; ++r) {
                const float a = Governor::ladder(r - 1).of[size_t(p)], b = Governor::ladder(r).of[size_t(p)];
                CHECK(b <= a && b >= 0, "part %d gets better at rung %d", p, r);
                if (b < 1 && first[p] == 99) first[p] = r;
            }
        }
        CHECK(first[int(Part::Rigid)] == 99, "rigid bodies are given up");
        CHECK(first[int(Part::Debris)] < first[int(Part::Water)] && first[int(Part::Water)] < first[int(Part::Light)] && first[int(Part::Light)] < first[int(Part::Soft)], "order of sacrifice");
    }
    {   // a strong device keeps everything
        Governor g;
        for (int i = 0; i < 3600; ++i) g.report(price({1, 1, 0.2f, 1, 1, 1, 0.5f, 0.5f}, g.quality()), dt);
        CHECK(g.rung() == 0, "rung %d on a fast device", g.rung());
    }
    {   // a weak one ends inside the budget, soon, and stays calm
        Governor g;
        const Costs full{3, 3, 1, 4, 3, 3, 2, 1};
        int changes = 0, late = 0, i = 0;
        float settled = -1;
        for (; i < 60 * 300; ++i) {
            const Costs c = price(full, g.quality());
            if (sum(c) <= g.params.budgetMs && settled < 0) settled = float(i) * dt;
            if (g.report(c, dt)) { ++changes; if (i > 60 * 120) ++late; }
        }
        CHECK(settled > 0 && settled < 6, "inside the budget after %.1f s", double(settled));
        CHECK(sum(price(full, g.quality())) <= g.params.budgetMs, "ends at %.1f ms", double(sum(price(full, g.quality()))));
        CHECK(late <= 8, "%d changes in the last three minutes: it swings", late);
        CHECK(changes < 40, "%d changes", changes);
    }
    {   // it does not take what costs nothing: only light is expensive here
        Governor g;
        const Costs full{1, 0, 0, 0, 0, 12, 0, 0};
        int steps = 0;
        while (g.rung() == 0 && steps < 600) { g.report(price(full, g.quality()), dt); ++steps; }
        CHECK(g.quality()[Part::Light] < 1, "the first change did not touch the light (rung %d)", g.rung());
    }
    {   // only rigid bodies cost: giving things up would not help, so nothing is given up
        Governor g;
        for (int i = 0; i < 1200; ++i) g.report({30, 0, 0, 0, 0, 0, 0, 0}, dt);
        CHECK(g.rung() == 0, "gave up quality for nothing: rung %d", g.rung());
    }
    {   // a hiccup changes nothing, quality returns when the load is gone
        Governor g;
        const Costs light{2, 1, 0, 1, 0, 1, 0, 0};
        for (int i = 0; i < 600; ++i) { Costs c = light; if (i % 200 == 100) c[0] = 400; g.report(c, dt); }
        CHECK(g.rung() == 0, "a hiccup cost quality");
        for (int i = 0; i < 600; ++i) g.report(price({4, 6, 1, 6, 4, 4, 1, 1}, g.quality()), dt);
        const int low = g.rung();
        CHECK(low > 2, "rung %d under load", low);
        for (int i = 0; i < 60 * 240; ++i) g.report(price(light, g.quality()), dt);
        CHECK(g.rung() == 0, "rung %d long after the load", g.rung());
    }
    {   // limits, a fixed rung, nonsense
        Governor g;
        g.params.best = 2; g.params.worst = 4;
        for (int i = 0; i < 2000; ++i) g.report({1, 20, 20, 20, 20, 20, 20, 20}, dt);
        CHECK(g.rung() == 4, "worst: %d", g.rung());
        for (int i = 0; i < 60 * 200; ++i) g.report({0.1f, 0.1f, 0, 0, 0, 0, 0, 0}, dt);
        CHECK(g.rung() == 2, "best: %d", g.rung());
        g.params.fixed = 7;
        CHECK(!g.report({100, 100, 100, 100, 100, 100, 100, 100}, dt) && g.rung() == 7, "fixed");
        g.params.fixed = 500;
        CHECK(g.rung() == Governor::kRungs - 1, "fixed beyond the ladder");
        Governor n;
        for (int i = 0; i < 100; ++i) { n.report({NAN, INFINITY, -5, 1, 1, 1, 1, 1}, dt); n.report({1, 1, 1, 1, 1, 1, 1, 1}, NAN); }
        CHECK(n.rung() == 0 && std::isfinite(n.averageMs()), "nonsense changes it");
        n.set(-3); CHECK(n.rung() == 0, "set below");
        n.set(99); CHECK(n.rung() == 9, "set above");
    }
    return finish("governor3d");
}
