#include "cabin.h"

namespace models {
using namespace kit;

namespace {
enum { kTrim, kHead, kFloor, kDoor, kOpen, kA, kB, kC, kMid };
const M3 kToDriver{{-1, 0, 0}, {0, 1, 0}, {0, 0, -1}};      // a picture that looks back at the driver
V back3(const M3& m, V p) { return {dot(m.x, p), dot(m.y, p), dot(m.z, p)}; }
void knob(Out& o, V at, const M3& axes, double r, double deep, int sides, MaterialId m = MaterialId::PlasticBlack) {   // out along axes.z
    Out t; turnedX(t, m, {{r * 1.04, 0.0, true}, {r, deep * 0.86}, {r * 0.86, deep}, {0.0, deep, true}}, sides);
    put(o, t, axes * M3{{0, 0, 1}, {0, 1, 0}, {-1, 0, 0}}, at);
}
}  // namespace

void plateSign(Out& o, V at, const M3& a) { sticker(o, MaterialId::Dial, at, 0.255, 0.054, a, 0.0, 0.7515, 1.0, 0.8585); }

void lining(Out& half, const Room& r, int lod) {
    const Field inner = [&r](V p) { return r.at(p); };
    Out none; Skin s{net(inner, r.lo, r.hi, lod ? 0.06 : 0.036, true), inner, none, lod};
    for (const Pane& p : r.panes) s.mark(p.g, p.where, -1, kOpen);
    s.mark([&](V p) { return p.y - r.belt; }, [](V) { return true; }, kTrim, kDoor);
    relabel(s.m, [&](V p, int k) { const V n = unit(gradient(inner, p)); return k == kDoor && n.y < -0.7 ? int(kFloor) : k == kTrim && n.y > 0.75 ? int(kHead) : k; });
    thin(s.m, lod ? 0.012 : 0.0035, &inner, 0.4, 0, lod ? 0.006 : 0.0015);
    flip(s.m);
    // around every pane the lining goes out to the glass
    Mesh hole = s.take({kOpen}), reveal;
    const Field pane = [&r](V p) { return r.shell(p) + 0.004; };
    sink(hole, [&](V p) { return project(pane, p + unit(gradient(inner, p)) * r.wall); }, &reveal);
    put(half, reveal, MaterialId::InteriorDark, 0.6, boxUv(9));
    put(half, s.take({kTrim, kHead}), MaterialId::Interior, inner, boxUv(9));
    put(half, s.take({kDoor}), MaterialId::InteriorDark, inner, boxUv(9));
    put(half, s.take({kFloor}), MaterialId::Carpet, inner, boxUv(3));
}

void doorCard(Out& half, const Room& r, double z0, double z1, double y0, double y1, double handle, int lod) {
    const Field inner = [&r](V p) { return r.at(p); };
    const double mid = lerp(y0, y1, 0.60), len0 = z1 - z0;
    const Outline edge({{z0, y0, 0.07}, {z1, y0, 0.07}, {z1, y1, 0.04}, {z0, y1, 0.04}});
    const Outline insert({{z0 + 0.07, mid - 0.015, 0.05}, {z1 - 0.07, mid - 0.035, 0.06}, {z1 - 0.09, y1 - 0.075, 0.05}, {z0 + 0.07, y1 - 0.065, 0.05}});
    const Outline pocket({{z0 + 0.10, y0 + 0.045, 0.03}, {z1 - 0.10, y0 + 0.045, 0.03}, {z1 - 0.13, y0 + 0.155, 0.04}, {z0 + 0.13, y0 + 0.155, 0.04}});
    const auto wallAt = [&](double y, double z) { return reach([&](V p) { return -inner(p); }, {0.3, y, z}, {1, 0, 0}, 1.0).x; };
    const double ax = wallAt(mid, (z0 + z1) / 2);
    const Field f = [&](V p) {
        const double in = inner(p), e = edge(p.z, p.y), i = insert(p.z, p.y);
        double t = 0.022 + 0.010 * step(y1 - 0.06, y1 - 0.02, p.y) - 0.007 * (1 - step(-0.010, 0.004, i)) - 0.004 * bell(i, 0.004);   // the insert lies deeper, a seam around it
        double g = smax(e, -t - in, 0.014);
        const double rest = boxField(p - V{ax - 0.045, mid - 0.035, (z0 + z1) / 2 - 0.02}, {0.052, 0.024, len0 * 0.36}, 0.022);   // the arm lies on it
        g = smin(g, rest, 0.030);
        g = smin(g, smax(smax(pocket(p.z, p.y), -0.058 - in, 0.016), in - 0.01, 0.0), 0.016);
        return smax(g, in - 0.022, 0.0);
    };
    Out none; Skin s{net(f, {ax - 0.30, y0 - 0.03, z0 - 0.03}, {ax + 0.12, y1 + 0.03, z1 + 0.03}, lod ? 0.045 : 0.019), f, none, lod};
    relabel(s.m, [&](V p, int) { return inner(p) > 0.015 ? 9 : 0; }); drop(s.m, [](int k) { return k == 9; });
    const auto flat = [&](V p) { return inner(p) > -0.036; };
    s.mark([&](V p) { return insert(p.z, p.y); }, flat, 0, kMid);
    thin(s.m, lod ? 0.010 : 0.0022, &f, 0.4, 0, lod ? 0.006 : 0.0015);
    put(half, s.take({0}), MaterialId::InteriorDark, f, boxUv(9));
    put(half, s.take({kMid}), MaterialId::Leather, f, boxUv(9));
    if (lod) return;
    for (double t : {0.0, 1.0, 2.0}) {     // the slot of the pocket
        const double a = lerp(z0 + 0.15, z1 - 0.15, t / 3), b = lerp(z0 + 0.15, z1 - 0.15, (t + 1) / 3), y = y0 + 0.1555, m = (a + b) / 2;
        block(half, MaterialId::GapDark, {wallAt(y, m) - 0.030, y, m}, {0.013, 0.0025, (b - a) / 2 + 0.002}, 0, turnY(0));
    }
    const double hy = lerp(mid, y1, 0.56), hx = wallAt(hy, handle) - 0.020;      // lever in a bowl
    block(half, MaterialId::GapDark, {hx + 0.002, hy, handle}, {0.005, 0.024, 0.060}, 0.004);
    block(half, MaterialId::Chrome, {hx - 0.007, hy, handle - 0.004}, {0.005, 0.010, 0.046}, 0.004);
    for (int i = 0; i < 3; ++i) block(half, MaterialId::PlasticBlack, {ax - 0.045, mid - 0.009, handle - 0.05 - 0.05 * i}, {0.017, 0.004, 0.018}, 0.003, turnX(0.12));   // switches
    const double sy = y0 + 0.25, sz = z1 - 0.20, sx = wallAt(sy, sz) - 0.024;                          // loudspeaker
    { Out p; turnedX(p, MaterialId::PlasticBlack, {{0.078, 0.0, true}, {0.075, 0.010}, {0.066, 0.009, true}, {0.064, 0.002, true}}, 22); turnedX(p, MaterialId::Mesh, {{0.065, 0.004}, {0.035, 0.009}, {0.0, 0.010}}, 22, 6); put(half, p, turnY(kPi), {sx, sy, sz}); }
}

Out seat(double x, double y, double z, const SeatLook& k, int lod) {
    const double w = k.wide, h = k.high, mid = w * 0.60;
    const M3 tc = turnX(-0.16), tb = turnX(k.lean);
    const V hip{0, 0.70 - 0.33 + h * det::cos(k.lean), -0.355 - h * det::sin(k.lean) - 0.018};
    auto cushionAt = [&](V p) { return tc * (p - V{0, 0.385, k.deep - 0.39}); };
    auto backAt = [&](V p) { return tb * (p - hip); };
    auto local = [&](V p) { return V{std::fabs(p.x - x), p.y - y, p.z - z}; };
    const auto pleat = [](double t, double each) { return std::fabs(t - each * std::round(t / each)); };
    const Field f = [&](V p0) {
        const V p = local(p0), c = cushionAt(p), b = backAt(p);
        const double soft = 1 - step(mid - 0.012, mid + 0.004, p.x);
        const double top = 0.007 * soft * (1 - 1.6 * bell(pleat(c.z, 0.085), 0.013)) - 0.007 * bell(p.x - mid, 0.008);
        double cushion = boxField(c, {w, 0.085, k.deep}, 0.055) - top * step(0.0, 0.05, c.y);
        const double wide = w * (0.96 - 0.42 * step(0.3 * h, 1.1 * h, b.y));
        const double front = 0.008 * soft * (1 - 1.6 * bell(pleat(b.y, 0.09), 0.013)) - 0.007 * bell(p.x - std::min(mid, wide * 0.62), 0.008);
        double back = boxField(b, {wide, h, 0.068}, 0.050) - front * step(0.0, 0.05, b.z);
        const double bulge = k.sport ? 0.052 : 0.036;
        const double wing = capsuleField(b, {w * 0.86, -h * 0.66, 0.045}, {w * 0.80, h * 0.42, 0.050}, bulge), wing2 = capsuleField(c, {w * 0.90, 0.055, 0.07 - k.deep}, {w * 0.90, 0.055, k.deep - 0.08}, bulge);
        cushion = smin(cushion, wing2, 0.05); back = smin(back, wing, 0.05);
        double g = smin(cushion, back, 0.02);
        if (k.head) { const double headrest = boxField(b - V{0, h + 0.115, 0.014}, {std::min(w * 0.56, 0.135), 0.080, 0.046}, 0.040); g = std::min(g, headrest); }
        return g;
    };
    Out none, o; const V m{x, y, z};
    Skin s{net(f, m + V{-w - 0.10, 0.24, hip.z - 0.34}, m + V{w + 0.10, hip.y + h + 0.24, 0.22}, lod ? 0.042 : 0.0205), f, none, lod};
    const auto cloth = [&](V p0) { const V p = local(p0), b = backAt(p), c = cushionAt(p); return (b.z > 0.03 && b.y > -h && b.y < h + 0.02) || (c.y > 0.04 && b.z > 0); };
    s.mark([&](V p) { return std::fabs(p.x - x) - mid * (backAt(local(p)).y > -h * 0.9 ? std::min(1.0, 0.62 * (0.96 - 0.42 * step(0.3 * h, 1.1 * h, backAt(local(p)).y)) / 0.60) : 1.0); }, cloth, -1, kMid);
    if (!lod) for (int side = 0; side < 2; ++side) for (int i = -4; i <= 4; ++i) {      // edges along the folds, or thinning takes them away
        const double e = side ? 0.09 : 0.085;
        const Field g = [&, i, e, side](V p) { const V q = local(p); return (side ? backAt(q).y : cushionAt(q).z) - e * i; };
        s.gap(g, [&, side](V p) { const V q = local(p); return std::fabs(p.x - x) < mid && (side ? backAt(q).z > 0.03 && backAt(q).y < h * 0.96 && backAt(q).y > -h * 0.62 : cushionAt(q).y > 0.03 && cushionAt(q).z > 0.10 - k.deep); }, kMid, kA, kB, 0.012);
    }
    thin(s.m, lod ? 0.010 : 0.0022, &f, 0.3, 0, lod ? 0.008 : 0.0018);
    put(o, s.take({kMid, kA, kB}), k.middle, f, boxUv(9));
    put(o, s.take({0}), MaterialId::InteriorDark, f, boxUv(9));
    if (lod) return o;
    if (k.head) for (double q : {-0.055, 0.055}) { const V a = m + hip + V{q, 0, 0}; const V up = back3(tb, {0, 1, 0}); tube(o, MaterialId::Chrome, {a + up * (h - 0.03), a + up * (h + 0.07)}, 0.007, 8, false); }
    for (double q : {-1.0, 1.0}) block(o, MaterialId::RimDark, m + V{q * (w - 0.04), 0.262, -0.12}, {0.018, 0.022, 0.24}, 0.004);     // rails
    block(o, MaterialId::PlasticBlack, m + V{w + 0.012, 0.35, -0.15}, {0.012, 0.030, 0.12}, 0.008);                                   // shield with the lever
    return o;
}

void dashBoard(Out& o, const Room& r, const Dash& d, int lod) {
    const Outline side({{d.front + 0.03, d.top - 0.02, 0.0}, {d.face + 0.12, d.top, 0.08}, {d.face + 0.005, d.top - 0.035, 0.035}, {d.face + 0.020, d.top - 0.125, 0.02}, {d.face + 0.045, d.top - 0.140, 0.015},
                        {d.face + 0.030, d.top - 0.165, 0.02}, {d.face + 0.060, d.low + 0.10, 0.05}, {d.face + 0.16, d.low, 0.05}, {d.front + 0.03, d.low, 0.0}}, 6);   // z, y
    const double hx = 0.168;
    const Outline hood({{-hx - 0.012, d.top - 0.150, 0.03}, {hx + 0.012, d.top - 0.150, 0.03}, {hx, d.top + d.hood - 0.018, 0.07}, {0.09, d.top + d.hood, 0.1}, {-0.09, d.top + d.hood, 0.1}, {-hx, d.top + d.hood - 0.018, 0.07}}, 6);   // x, y
    const Outline stack({{-0.150, d.low + 0.02, 0.03}, {0.150, d.low + 0.02, 0.03}, {0.158, d.top - 0.03, 0.03}, {-0.158, d.top - 0.03, 0.03}}, 5);
    const Outline glove({{-d.vent + 0.01, d.low + 0.055, 0.03}, {-0.20, d.low + 0.055, 0.03}, {-0.20, d.top - 0.185, 0.02}, {-d.vent + 0.01, d.top - 0.185, 0.02}}, 5);
    const double vy = d.top - 0.080, dial = d.face + 0.040;
    const double vents[4] = {d.vent, 0.105, -0.105, -d.vent};
    auto bent = [&](double x) { return d.crown * x * x; };
    auto isVent = [&](V p) { double best = 9; for (double x : vents) best = std::min(best, boxField({p.x - x, p.y - vy, 0}, {0.062, 0.032, 1}, 0.014)); return best; };
    const Field f = [&](V p) {
        const double z = p.z - bent(p.x);
        double g = side(z, p.y);
        g = smin(g, std::max(stack(p.x, p.y), d.face - 0.012 - p.z + 0.12 * std::max(0.0, d.top - 0.17 - p.y)) , 0.02);
        g = std::max(g, p.z - d.front);
        g = smax(g, -smax(hood(p.x - d.x, p.y) + 0.006, p.z - dial - 0.004, 0.0), 0.0);
        g = smax(g, -smax(isVent(p), z - d.face - 0.042, 0.004), 0.005);
        return smax(g, r.at(p) - 0.016, 0.0);
    };
    Out none; const double w = r.hi.x;
    Skin s{net(f, {-w, d.low - 0.04, d.face - 0.12}, {w, d.top + d.hood + 0.05, d.front + 0.04}, lod ? 0.045 : 0.0185), f, none, lod};
    relabel(s.m, [&](V p, int) { return r.at(p) > 0.010 || p.z > d.front - 0.004 ? 9 : 0; }); drop(s.m, [](int k) { return k == 9; });
    const auto ahead = [&](V p) { return p.z < d.face + 0.12 + bent(p.x); };
    s.mark([&](V p) { return std::max(p.y - (d.top - 0.043), d.top - 0.135 - p.y); }, [&](V p) { return ahead(p) && hood(p.x - d.x, p.y) > 0.004; }, 0, kA);    // the band with the vents
    if (!lod) {
        s.mark([&](V p) { return isVent(p) - 0.004; }, ahead, -1, kC);
        s.gap([&](V p) { return glove(p.x, p.y); }, ahead, 0, kB, kOpen, 0.003);
    }
    thin(s.m, lod ? 0.010 : 0.0022, &f, 0.4, 0, lod ? 0.008 : 0.0016);
    put(o, s.take({0}), MaterialId::InteriorDark, f, boxUv(9));
    put(o, s.take({kA}), lod ? MaterialId::PlasticBlack : MaterialId::RimDark, f, boxUv(9));
    put(o, s.take({kC}), MaterialId::PlasticBlack, f, boxUv(9));
    put(o, s.take({kB, kOpen}), MaterialId::GapDark, 0.6);
    {   // the cover over the dials: too thin for the cells of the rest
        const Field cover = [&](V p) {
            const double h = hood(p.x - d.x, p.y), out = smax(h, std::max(d.face - 0.022 + 0.15 * std::max(0.0, d.top + d.hood - p.y) - p.z, p.z - d.face - 0.17), 0.010);
            return smax(out, -smax(h + 0.015, p.z - dial, 0.006), 0.008);
        };
        Out no; Skin c{net(cover, {d.x - hx - 0.04, d.top - 0.18, d.face - 0.06}, {d.x + hx + 0.04, d.top + d.hood + 0.03, d.face + 0.20}, lod ? 0.024 : 0.0105), cover, no, lod};
        if (!lod) c.mark([&](V p) { return hood(p.x - d.x, p.y) + 0.015; }, [&](V p) { return p.z < dial + 0.01; }, 0, kC);
        thin(c.m, lod ? 0.006 : 0.0015, &cover, 0.3, 0, lod ? 0.005 : 0.0012);
        put(o, c.take({0}), MaterialId::InteriorDark, cover, boxUv(9)); put(o, c.take({kC}), MaterialId::PlasticBlack, cover, boxUv(9));
    }
    // dials, screen, switches: a picture each
    const double cy = d.top - 0.056 + d.hood * 0.45;
    sticker(o, MaterialId::Dial, {d.x, cy, dial - 0.003}, 0.142, 0.071, kToDriver, 0, 0, 1, 0.5);
    const double sy = d.top - 0.215, sz = d.face - 0.012 + 0.12 * 0.045;
    const M3 tilt = turnX(-0.10) * kToDriver;
    block(o, MaterialId::PlasticBlack, {0, sy, sz - 0.002}, {0.128, 0.068, 0.010}, lod ? 0 : 0.005, turnX(-0.10));
    sticker(o, MaterialId::Screen, V{0, sy, sz - 0.002} + tilt.z * 0.0115, 0.114, 0.057, tilt, 0.002, 0.502, 0.498, 0.748);
    sticker(o, MaterialId::Dial, {0, sy - 0.096, d.face - 0.005 + 0.12 * 0.15 - 0.012}, 0.092, 0.023, turnX(-0.10) * kToDriver, 0.5, 0.5, 1.0, 0.625);
    // pedals below, column and stalks
    const V col = d.column; const M3 lean = turnX(d.lean); const V down = lean * V{0, 0, 1};
    tube(o, MaterialId::PlasticBlack, {col + down * 0.035, col + down * 0.20}, 0.046, lod ? 6 : 14);
    for (int i = 0; i < 3; ++i) {
        const V at{d.x + 0.105 - 0.105 * i, r.floor + 0.135, d.face + 0.20 + (i == 2 ? 0.02 : 0)};
        block(o, MaterialId::RimMetal, at, {i == 2 ? 0.024 : 0.034, i == 2 ? 0.070 : 0.032, 0.006}, lod ? 0 : 0.004, turnX(0.75));
        if (!lod) { for (int q = -1; q <= 1; ++q) block(o, MaterialId::GapDark, at + turnX(0.75) * V{0, 0.016 * q * (i == 2 ? 2 : 1), -0.007}, {0.020, 0.004, 0.003}, 0.002, turnX(0.75)); tube(o, MaterialId::RimDark, {at + V{0, 0.01, 0.01}, at + V{0, 0.20, 0.10}}, 0.009, 6); }
    }
    if (lod) return;
    for (double q : {-1.0, 1.0}) { const V a = col + down * 0.065; tube(o, MaterialId::PlasticBlack, {a + V{q * 0.03, 0.005, 0}, a + lean * V{q * 0.12, 0.018, -0.005}, a + lean * V{q * 0.185, 0.03, -0.012}}, 0.0085, 8); }
    for (int i = 0; i < 4; ++i) {     // vents: a frame with slats and a tab
        const double x = vents[i], z = d.face + bent(x) + 0.012;
        for (int q = -2; q <= 2; ++q) block(o, MaterialId::PlasticBlack, {x, vy + 0.0125 * q, z + 0.014}, {0.060, 0.0018, 0.011}, 0, turnX(0.35));
        std::vector<V> frame; const Outline rim({{-0.063, -0.033, 0.015}, {0.063, -0.033, 0.015}, {0.063, 0.033, 0.015}, {-0.063, 0.033, 0.015}}, 4);
        for (const auto& q : rim.points()) frame.push_back({x + q[0], vy + q[1], d.face + bent(x + q[0]) + 0.004 + (q[1] > 0 ? 0.0 : 0.012)});
        frame.push_back(frame[0]); tube(o, MaterialId::RimDark, frame, 0.0045, 6, false);
        block(o, MaterialId::Chrome, {x, vy, z + 0.001}, {0.005, 0.009, 0.004}, 0.002);
    }
    for (int i = -1; i <= 1; ++i) {   // heating
        const V at{0.082 * i, sy - 0.158, d.face + 0.012}; const M3 a = turnX(-0.12) * kToDriver;
        knob(o, at, a, 0.025, 0.020, 18); block(o, MaterialId::Chrome, at + a.z * 0.021 + a.y * 0.014, {0.0015, 0.007, 0.001}, 0);
    }
    block(o, MaterialId::Chrome, {(-d.vent - 0.19) / 2, d.top - 0.215, d.face + 0.026 + bent(0.45)}, {0.045, 0.008, 0.006}, 0.004);   // lever of the glove box
    // seams of the airbag and the slot under the windscreen
    for (double x : {-0.5, 0.0, 0.5}) block(o, MaterialId::GapDark, {x, d.top - 0.0055, d.front - 0.05}, {0.17, 0.004, 0.007}, 0);
}

void needles(std::vector<PartIn>& more, const Dash& d) {
    for (int i = 0; i < 2; ++i) {
        PartIn p; p.name = i ? "needle rpm" : "needle speed"; p.kind = i ? Part::GaugeRpm : Part::GaugeSpeed;
        p.pivot = {d.x + (i ? -0.071 : 0.071), d.top - 0.056 + d.hood * 0.45, d.face + 0.0325};
        Out o;     // points where the scale begins, seen from the driver: down to his left
        const double a = 2.3561945; const V to{det::sin(a), det::cos(a), 0}, side = cross(to, {0, 0, 1});
        const M3 r{side, to, {0, 0, 1}};
        block(o, MaterialId::PaintRed, to * 0.024, {0.0013, 0.036, 0.0008}, 0, r);
        Out hub; turnedX(hub, MaterialId::PlasticBlack, {{0.0085, 0.0, true}, {0.008, 0.004}, {0.0, 0.005}}, 12); put(o, hub, turnY(kPi / 2), {});
        p.lods = {o}; p.errors = {0}; more.push_back(p);
    }
}

void console(Out& o, V a, double length, double high, int lod) {
    const Field f = [&](V p) {
        const V q = p - V{0, a.y, a.z};
        double g = boxField(q - V{0, high / 2, -length / 2}, {0.105, high / 2, length / 2}, 0.030);
        const double rest = boxField(q - V{0, high + 0.035, -length + 0.17}, {0.092, 0.050, 0.17}, 0.028);      // the box between the seats
        g = smin(g, rest, 0.02);
        for (double z : {-0.42, -0.52}) g = smax(g, -std::max(det::hypot(q.x, q.z - z) - 0.040, high - 0.055 - q.y), 0.005);   // cups
        return g;
    };
    Mesh m = net(f, V{-0.14, a.y - 0.02, a.z - length - 0.03}, V{0.14, a.y + high + 0.12, a.z + 0.03}, lod ? 0.04 : 0.0175);
    thin(m, lod ? 0.010 : 0.0022, &f, 0.4); put(o, m, MaterialId::InteriorDark, f, boxUv(9));
    const V g{0, a.y + high, a.z - 0.20};     // gear lever in its boot, hand brake
    { Out b; turnedY(b, MaterialId::Leather, {{0.052, -0.004, true}, {0.050, 0.010}, {0.034, 0.032}, {0.030, 0.045}, {0.014, 0.085, true}}, lod ? 8 : 16, 2); put(o, b, {}, g); }
    tube(o, MaterialId::Chrome, {g + V{0, 0.07, 0}, g + V{0.004, 0.145, -0.012}}, 0.0065, lod ? 5 : 8, false);
    { const V c = g + V{0.005, 0.165, -0.015}; const Field k = [c](V p) { const V q = p - c; return (std::sqrt(sq(q.x / 0.024) + sq(q.y / 0.030) + sq(q.z / 0.026)) - 1) * 0.024; }; Mesh h = net(k, c - V{0.035, 0.04, 0.035}, c + V{0.035, 0.04, 0.035}, lod ? 0.02 : 0.011); put(o, h, MaterialId::PlasticBlack, k); }
    if (lod) return;
    const V b{-0.066, a.y + high - 0.005, a.z - 0.36};
    tube(o, MaterialId::PlasticBlack, {b, b + V{0, 0.030, -0.06}, b + V{0, 0.062, 0.12}}, 0.011, 8); tube(o, MaterialId::Chrome, {b + V{0, 0.062, 0.12}, b + V{0, 0.065, 0.132}}, 0.006, 8);
}

void mirrorInside(Out& o, V at, double tilt, int lod) {
    const M3 t = turnX(tilt) * turnY(-0.22); const Field f = [&](V p) { const V q = back3(t, p - at); return smax(boxField(q, {0.125, 0.036, 0.030}, 0.022), -0.012 - q.z, 0.004); };
    Mesh m = net(f, at - V{0.16, 0.06, 0.07}, at + V{0.16, 0.06, 0.07}, lod ? 0.03 : 0.012); thin(m, lod ? 0.006 : 0.0015, &f, 0.3);
    put(o, m, MaterialId::PlasticBlack, f, boxUv(9));
    const Outline glass({{-0.119, -0.030, 0.018}, {0.119, -0.030, 0.018}, {0.119, 0.030, 0.018}, {-0.119, 0.030, 0.018}}, lod ? 1 : 5);
    Mesh g; const auto& q = glass.points(); const int c = g.add(at + t * V{0, 0, -0.0128}); std::vector<int> ring; for (const auto& p : q) ring.push_back(g.add(at + t * V{p[0], p[1], -0.0128}));
    for (size_t i = 0; i < ring.size(); ++i) g.tri(c, ring[(i + 1) % ring.size()], ring[i]);
    put(o, g, MaterialId::Chrome, 0.5);
    if (!lod) tube(o, MaterialId::PlasticBlack, {at + V{0, 0.02, 0.02}, at + V{0, 0.075, 0.055}}, 0.009, 8);
}

void belt(Out& o, V top, V low, V buckle, int lod) {
    if (lod) return;
    block(o, MaterialId::PlasticBlack, top, {0.010, 0.045, 0.020}, 0.006);
    ribbon(o, MaterialId::Belt, {top + V{-0.014, -0.01, 0.004}, lerp(top, low, 0.5) + V{-0.016, 0, 0.012}, low}, {0, 0, 0.023}, 0.0012);
    block(o, MaterialId::PlasticBlack, buckle, {0.012, 0.045, 0.016}, 0.005, turnX(-0.3)); block(o, MaterialId::PaintRed, buckle + turnX(-0.3) * V{0, 0.0455, 0}, {0.007, 0.0015, 0.010}, 0, turnX(-0.3));
}

}  // namespace models
