// Tyre, rim, brake disc and caliper. Axle along X, the outside of the car is +X, the hub at 0.
#include "parts.h"

namespace models {
using namespace kit;

Out wheel(const WheelLook& w, int lod) {
    Out o;
    const double R = w.radius, h = w.width / 2, r = w.rim;
    const int sides = lod == 0 ? 40 : lod == 1 ? 20 : 12;
    // the tyre from the inner bead over the tread to the outer bead: a = along the axle
    std::vector<Turned> side, tread;
    const double sh = w.offRoad ? 0.022 : 0.016, wall = R - r, flat = h - sh;
    if (lod == 0) {
        side = {{r - 0.004, h - 0.026, true}, {r + 0.006, h - 0.010}, {r + 0.020, h - 0.001}, {r + wall * 0.52, h + 0.004}, {R - 0.022, h - 0.003}, {R - 0.0045, flat + 0.002, true}};
        const double g = w.offRoad ? 0.012 : 0.008, k = w.offRoad ? 0.010 : 0.0055;   // depth and half width of the grooves
        tread.push_back({R - 0.0045, flat + 0.002, true});
        for (double c : {0.36, -0.36}) {
            const double a = c * flat, top = R - 0.0035 * c * c;
            tread.push_back({top, a + k, true}); tread.push_back({top - g, a + k * 0.7, true}); tread.push_back({top - g, a - k * 0.7, true}); tread.push_back({top, a - k, true});
        }
        tread.push_back({R - 0.0045, -flat - 0.002, true});
    } else if (lod == 1) {
        side = {{r - 0.004, h - 0.016, true}, {r + 0.03, h + 0.002}, {R - 0.004, flat + 0.002, true}};
        tread = {{R - 0.004, flat + 0.002, true}, {R - 0.004, -flat - 0.002, true}};
    } else {
        side = {{r, h - 0.01, true}, {R - 0.004, h - 0.01, true}};
        tread = {{R - 0.004, h - 0.01, true}, {R - 0.004, -h + 0.01, true}};
    }
    // turnedX wants the outside on the left while the axis is on the right: from +a to -a
    auto back = [](std::vector<Turned> p) { std::reverse(p.begin(), p.end()); for (Turned& q : p) q.a = -q.a; return p; };
    for (Turned& q : tread) q.v = (q.a / (2 * h) + 0.5);
    for (Turned& q : side) q.v = (q.r - r) / wall;
    std::vector<Turned> in = back(side);
    std::reverse(side.begin(), side.end()); std::reverse(in.begin(), in.end());
    std::reverse(tread.begin(), tread.end());
    for (Turned& q : in) q.v = (q.r - r) / wall;
    std::vector<Turned> t2 = tread;
    turnedX(o, MaterialId::Tread, t2, sides, std::round(2 * kPi * R / (w.offRoad ? 0.30 : 0.24)));
    turnedX(o, MaterialId::Rubber, side, sides, 4);
    if (lod == 0) in = {{in.front().r, in.front().a, true, 0}, {r + wall * 0.52, -h - 0.004, false, 0.5}, {R - 0.022, -h + 0.003, false, 0.88}, {in.back().r, in.back().a, true, 1}};
    turnedX(o, MaterialId::Rubber, in, lod == 0 ? 20 : lod == 1 ? 12 : 8, 4);

    if (lod == 2) {
        turnedX(o, MaterialId::RimMetal, {{r, h - 0.012, true}, {0.0, h - 0.035, true}}, sides);
        turnedX(o, MaterialId::RimDark, {{0.0, -h + 0.03, true}, {r, -h + 0.01, true}}, sides);
        return o;
    }
    // barrel of the rim, seen through the spokes, and the lip
    std::vector<Turned> lip = {{r - 0.012, h - 0.045, true}, {r - 0.009, h - 0.016, true}, {r - 0.004, h - 0.0135}, {r + 0.002, h - 0.013}, {r + 0.0045, h - 0.018, true}};
    std::reverse(lip.begin(), lip.end());
    turnedX(o, MaterialId::RimMetal, lip, sides);
    turnedX(o, MaterialId::RimDark, {{r - 0.012, h - 0.045, true}, {r - 0.026, h - 0.075}, {r - 0.030, -h + 0.03}, {r - 0.012, -h + 0.012, true}, {r + 0.002, -h + 0.012, true}}, lod == 0 ? 24 : 12);

    const int n = w.spokes;
    if (lod == 1) {   // plain bars
        const double x1 = h - 0.022, x0 = h - 0.052;
        Mesh m;
        for (int i = 0; i < n; ++i) for (int q = w.offRoad ? 0 : -1; q <= 1; q += 2) {
            const double a = 2 * kPi * i / n, wide = w.offRoad ? 0.034 : 0.015, c = det::cos(a), s = det::sin(a);
            auto at = [&](double along, double side, double x) { return m.add({x, along * c - side * s, along * s + side * c}); };
            const double r1 = r - 0.006, m0 = q * 0.014, m1 = q * 0.045;
            const int a0 = at(0.03, m0 - wide, x0), b0 = at(0.03, m0 + wide, x0), a1 = at(r1, m1 - wide, x1), b1 = at(r1, m1 + wide, x1);
            const int c0 = at(0.03, m0 - wide, x0 - 0.04), d0 = at(0.03, m0 + wide, x0 - 0.04), c1 = at(r1, m1 - wide, x1 - 0.035), d1 = at(r1, m1 + wide, x1 - 0.035);
            m.quad(a0, a1, b1, b0); m.quad(c0, c1, a1, a0); m.quad(b0, b1, d1, d0);
            if (w.offRoad) break;
        }
        put(o, m, MaterialId::RimMetal, 0.3);
        turnedX(o, MaterialId::RimMetal, {{0.058, h - 0.065, true}, {0.052, h - 0.045}, {0.0, h - 0.040}}, 10);
        turnedX(o, MaterialId::DiscSteel, {{w.disc, h - 0.115, true}, {0.04, h - 0.10, true}}, 14, 6);
        turnedX(o, MaterialId::RimDark, {{0.0, -h + 0.05, true}, {r - 0.012, -h + 0.03, true}}, 12);
        return o;
    }
    // spokes and hub as one smooth body
    const double hubR = w.offRoad ? 0.072 : 0.062;
    const Field f = [&](V p) {
        const double q = det::hypot(p.y, p.z), a0 = det::atan2(p.z, p.y), part = 2 * kPi / n;
        const double a = a0 - part * std::round(a0 / part);
        const double t = std::clamp((q - 0.05) / (r - 0.05), 0.0, 1.1);
        const double face = h - 0.050 + 0.032 * t * t;                       // hollow towards the hub
        const double across = std::fabs(q * det::sin(a));
        double bar;
        if (w.offRoad) bar = across - lerp(0.040, 0.030, t);
        else { const double mid = lerp(0.016, 0.047, t); bar = std::fabs(across - mid) - lerp(0.017, 0.0125, t); }     // twin spokes, a slim V
        const double depth = lerp(0.046, 0.030, t);
        double spoke = smax(bar, std::fabs(p.x - (face - depth / 2)) - depth / 2 + 0.35 * std::max(bar + 0.008, 0.0), 0.008);
        spoke = smax(spoke, q - (r - 0.006), 0.004);
        const double hub = smax(q - hubR, std::fabs(p.x - (h - 0.075)) - 0.032, 0.018);
        double d = smin(spoke, hub, 0.030);
        const double cap = smax(q - 0.030, std::fabs(p.x - (h - 0.060)) - 0.024, 0.006);
        d = smin(d, cap, 0.002);
        for (int i = 0; i < 1; ++i) {                                         // holes of the wheel bolts
            const double b = part * (std::round(a0 / part - 0.5) + 0.5);
            d = smax(d, -smax(det::hypot(p.y - 0.046 * det::cos(b), p.z - 0.046 * det::sin(b)) - 0.0085, (h - 0.062) - p.x, 0.003), 0.004);
        }
        return d;
    };
    Mesh m = net(f, {h - 0.125, -r - 0.01, -r - 0.01}, {h + 0.01, r + 0.01, r + 0.01}, 0.0075);
    // what looks out is machined, the flanks are dark
    relabel(m, [&](V p, int) { return gradient(f, p).x > 0.25 ? 1 : 0; });
    drop(m, [&](int k) { return k < 0; });
    relabel(m, [&](V p, int) { return gradient(f, p).x < -0.6 ? 2 : 0; });      // nobody sees the back
    drop(m, [](int k) { return k == 2; });
    thin(m, 0.0034, &f, 0.18, 0, 0.007);
    put(o, m, MaterialId::RimMetal, f);

    // brake disc: friction ring, bell, cooling gap
    const double D = w.disc, x0 = h - 0.115;
    turnedX(o, MaterialId::DiscSteel, {{D, x0 - 0.012, true}, {D, x0 + 0.012, true}, {D - 0.002, x0 + 0.014, true}, {0.098, x0 + 0.014, true}, {0.096, x0 + 0.010, true}, {0.090, x0 + 0.026}, {0.045, x0 + 0.028, true}}, lod == 0 ? 32 : 16, 6);
    turnedX(o, MaterialId::DiscSteel, {{0.05, x0 - 0.014, true}, {D - 0.002, x0 - 0.014, true}, {D, x0 - 0.012, true}}, lod == 0 ? 20 : 12, 6);
    return o;
}

Out caliper(const WheelLook& w, int lod, bool) {
    Out o;
    const double h = w.width / 2, x0 = h - 0.115, D = w.disc;
    const Field f = [&](V p) {   // a curved box over the edge of the disc, behind the axle
        const double q = det::hypot(p.y, p.z), a = det::atan2(p.y, -p.z);
        const double ring = std::fabs(q - (D - 0.020)) - 0.034, arc = std::fabs(a) * q - 0.085, thick = std::fabs(p.x - x0) - 0.040;
        const double body = smax(smax(ring, arc, 0.02), thick, 0.018);
        const double slot = smax(std::fabs(p.x - x0) - 0.0165, q - D - 0.004, 0.004);
        return smax(body, -slot, 0.005);
    };
    Mesh m = net(f, {x0 - 0.06, -0.13, -D - 0.05}, {x0 + 0.06, 0.13, -D + 0.10}, lod == 0 ? 0.010 : 0.02);
    thin(m, lod == 0 ? 0.003 : 0.006, &f, 0.1);
    put(o, m, MaterialId::CaliperPaint, f);
    return o;
}

}  // namespace models
