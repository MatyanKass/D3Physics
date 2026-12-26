// The skin of a vehicle while it is being made: half a body (x >= 0) of labelled triangles on a field, and what is done
// to it: lines, gaps, panes, openings, wheel arches.
#pragma once
#include "parts.h"

namespace models {

struct Skin {
    using V = kit::V; using Field = kit::Field; using Mesh = kit::Mesh; using Where = std::function<bool(V)>;
    Mesh m;
    const Field& F;
    kit::Out& out;
    int lod;

    static std::array<double, 2> skinUv(V p, V) { return {p.z * 2, (p.y - p.x) * 2}; }
    static std::array<double, 2> aheadUv(V p, V) { return {p.x * 12, p.y * 12}; }

    // An edge along g = 0; what lies inside (g < 0) and passes `where` and has the label `from` (-1: any) becomes `to`
    void mark(const Field& g, const Where& where, int from, int to) {
        kit::cut(m, F, g, where);
        kit::relabel(m, [&](V p, int k) { return (from < 0 || k == from) && where(p) && g(p) < 0 ? to : k; });
    }
    // Two strips beside g = 0; put(..., groove) sinks the line between them
    void gap(const Field& g, const Where& where, int on, int a, int b, double w = 0.0028) {
        kit::cut(m, F, g, where);
        kit::cut(m, F, [&](V p) { return g(p) - w; }, where); kit::cut(m, F, [&](V p) { return g(p) + w; }, where);
        kit::relabel(m, [&](V p, int k) { return k == on && where(p) && std::fabs(g(p)) < w ? (g(p) < 0 ? a : b) : k; });
    }
    Mesh take(std::initializer_list<int> ks) const { return kit::take(m, [&](int k) { for (int q : ks) if (q == k) return true; return false; }); }
    void put(std::initializer_list<int> ks, MaterialId mat) { kit::put(out, take(ks), mat, F, skinUv); }
    void putGaps(int la, int lb, double deep = 0.007) {
        Mesh g = take({la, lb});
        std::vector<int> a(g.p.size(), 0);
        for (const kit::Tri& t : g.t) for (int v : t.v) a[size_t(v)] |= t.label == la ? 1 : 2;
        for (size_t i = 0; i < g.p.size(); ++i) if (a[i] == 3) g.p[i] = g.p[i] - kit::unit(kit::gradient(F, g.p[i])) * deep;
        kit::put(out, g, MaterialId::GapDark, 0.6);
    }
    // A pane a little deeper than what is around it
    void inset(int label, double deep, MaterialId mat, MaterialId wall) {
        Mesh g = take({label}), side;
        const Field in = [this, deep](V p) { return F(p) + deep; };
        kit::sink(g, [&](V p) { return deep > 0 ? kit::project(in, p - kit::unit(kit::gradient(F, p)) * deep) : p; }, deep > 0 ? &side : nullptr);
        kit::put(out, g, mat, F, skinUv); kit::put(out, side, wall, 0.5);
    }
    // An opening: walls that go in, and a back
    void hollow(int label, V go, double shrink, V mid, MaterialId back, MaterialId wall) {
        Mesh g = take({label}), side;
        kit::sink(g, [&](V p) { V q = p + go; q.x = p.x == 0 ? 0 : kit::lerp(q.x, mid.x, shrink); q.y = kit::lerp(q.y, mid.y, shrink); return q; }, &side);
        kit::put(out, side, wall, 0.7, aheadUv); kit::put(out, g, back, 1.2, aheadUv);
    }
    // The edge of a round wheel opening (radius r about y, z) and the black well behind it down to x = inner.
    // The opening itself must already be cut out of m.
    void arch(double y, double z, double r, double inner, double up, double below, MaterialId lipMaterial) {
        const auto off = [&](V p) { return std::fabs(det::hypot(p.z - z, p.y - y) - r); };
        if (lod < 2) {
            Mesh lip; const V in{-0.018, 0, 0};
            for (const auto& l : kit::rims(m)) for (size_t i = 1; i < l.size(); ++i) {
                const V a = m.p[size_t(l[i - 1])], b = m.p[size_t(l[i])];
                if (off(a) > 0.004 || off(b) > 0.004 || a.x < inner + 0.04 || b.x < inner + 0.04) continue;
                lip.quad(lip.add(a), lip.add(b), lip.add(b + in), lip.add(a + in));
            }
            kit::put(out, lip, lipMaterial, 0.8);
        }
        const int bow = lod == 0 ? 22 : lod == 1 ? 12 : 6;
        Mesh w; std::vector<std::array<int, 4>> ring;
        const double r2 = r * 1.018, stretch = up / r2;
        for (int i = 0; i <= bow; ++i) {
            const double t = kit::lerp(-below, kit::kPi + below, double(i) / bow), s = det::sin(t), c = det::cos(t);
            const V hit = kit::reach(F, {1.12, y + r * s * 1.002, z + r * c * 1.002}, {-1, 0, 0}, 0.6);
            const double o = std::min(hit.x, 1.02) - 0.014, qz = z + r2 * c;
            double yo = y + r2 * s * (s > 0 ? stretch : 1), yi = yo;       // under the skin
            if (s > 0.6) for (int k = 0; k < 40; ++k) { if (F({o - 0.025, yo, qz}) > -0.018) yo -= 0.004; if (F({inner, yi, qz}) > -0.018) yi -= 0.004; }
            ring.push_back({w.add({o, y + r * 0.999 * s, z + r * 0.999 * c}), w.add({o, yo, qz}), w.add({inner, yi, qz}), w.add({inner, std::min(yi, y), z})});
        }
        for (int i = 0; i < bow; ++i) { const auto &a = ring[size_t(i)], &b = ring[size_t(i + 1)]; w.quad(a[0], a[1], b[1], b[0]); w.quad(a[1], a[2], b[2], b[1]); w.tri(a[2], a[3], b[2]); }
        kit::put(out, w, MaterialId::Underbody, 0.9);
    }
};

// Shared furniture; x: middle of the seat, y and z shift it
kit::Out seat(double x, double y, double z, double error);
kit::Out steeringWheel(double radius);
// Fills in the occlusion of a car and packs body, wheels, calipers and steering wheel
Model assemble(const char* name, kit::PartIn body, const WheelLook& look, const std::vector<kit::V>& hubs, const double* errors, kit::V steeringAt, double lean);

}  // namespace models
