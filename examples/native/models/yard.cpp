// Things of a yard: drums, a gas bottle, a fuel can, a bench, a cable reel, a sign, containers, a rowing boat.
#include "thing.h"

namespace models {
using namespace kit;

namespace {

// Closed cylinder along y, from y0 to y1
void can(Out& o, MaterialId m, V at, double r, double y0, double y1, int sides, double bevel = 0) {
    Out c; std::vector<Turned> p{{0, y0, true}};
    if (bevel > 0) { p.push_back({r - bevel, y0, true}); p.push_back({r, y0 + bevel, true}); p.push_back({r, y1 - bevel, true}); p.push_back({r - bevel, y1, true}); }
    else { p.push_back({r, y0, true}); p.push_back({r, y1, true}); }
    p.push_back({0, y1, true});
    turnedY(c, m, p, sides, 2); put(o, c, {}, at);
}
Hull drumHull(double r, double high, int sides = 14) { std::vector<V> c; for (int i = 0; i < sides; ++i) for (double y : {0.0, high}) c.push_back({r * det::cos(i * 2 * kPi / sides), y, r * det::sin(i * 2 * kPi / sides)}); return hullOf(c); }

// Steel drum 0.6 x 0.9 m; open: no lid, holes low down and a glow inside (a fire barrel)
Thing drum(bool open) {
    Thing t; t.floor = 0;
    for (int l = 0; l < 3; ++l) {
        Out o; const int n = l == 0 ? 28 : l == 1 ? 14 : 8;
        std::vector<Turned> p{{0.0, 0.012, true}, {0.287, 0.012, true}, {0.299, 0.0, true}, {0.289, 0.022, true}};
        if (l < 2) for (double y : {0.30, 0.61}) { p.push_back({0.289, y - 0.028}); p.push_back({0.300, y}); p.push_back({0.289, y + 0.028}); }
        p.push_back({0.289, 0.878, true}); p.push_back({0.300, 0.9, true}); p.push_back({0.278, 0.9, true});
        if (open) { p.push_back({0.276, 0.25, true}); p.push_back({0.0, 0.25, true}); }
        else { p.push_back({0.274, 0.882, true}); p.push_back({0.0, 0.882, true}); }
        turnedY(o, MaterialId::RustMetal, p, n, 2);
        if (!open && l == 0) { can(o, MaterialId::Steel, {0.18, 0, 0}, 0.032, 0.882, 0.895, 10); can(o, MaterialId::Steel, {-0.19, 0, 0.04}, 0.02, 0.882, 0.892, 8); }
        if (open) {
            turnedY(o, MaterialId::Ember, {{0.268, 0.252, true}, {0.16, 0.30}, {0.0, 0.33, true}}, n, 2);
            if (l < 2) for (int i = 0; i < 6; ++i) {   // draught holes, glowing
                const double a = i * kPi / 3 + 0.2; const V d{det::cos(a), 0, det::sin(a)}, u{-d.z, 0, d.x};
                Mesh m; const V c = d * 0.2905 + V{0, 0.19, 0}; const int i0 = m.add(c + u * -0.045 + V{0, -0.05, 0}), i1 = m.add(c + u * 0.045 + V{0, -0.05, 0}), i2 = m.add(c + V{0, 0.06, 0});
                m.tri(i0, i2, i1); put(o, m, MaterialId::Ember, 0.5, boxUv(2));
            }
        }
        t.lods.push_back(o); t.errors.push_back(l * 0.006);
    }
    t.hulls = {drumHull(0.3, 0.9, 16)};
    return t;
}
Thing plasticDrum() {
    Thing t; t.floor = 0;
    for (int l = 0; l < 3; ++l) {
        Out o; const int n = l == 0 ? 28 : l == 1 ? 14 : 8;
        std::vector<Turned> p{{0.0, 0.0, true}, {0.245, 0.0}, {0.282, 0.025}, {0.290, 0.07, true}};
        if (l < 2) for (double y : {0.27, 0.66}) { p.push_back({0.290, y - 0.045, true}); p.push_back({0.302, y - 0.025, true}); p.push_back({0.302, y + 0.025, true}); p.push_back({0.290, y + 0.045, true}); }
        for (const Turned& q : {Turned{0.290, 0.83}, Turned{0.268, 0.875}, Turned{0.225, 0.895, true}, Turned{0.215, 0.87, true}, Turned{0.0, 0.872, true}}) p.push_back(q);
        turnedY(o, MaterialId::PlasticBlue, p, n, 2);
        if (l < 2) { can(o, MaterialId::PlasticBlack, {0.13, 0, 0}, 0.045, 0.871, 0.9, 12, 0.006); can(o, MaterialId::PlasticBlack, {-0.14, 0, 0.03}, 0.028, 0.871, 0.89, 10); }
        t.lods.push_back(o); t.errors.push_back(l * 0.006);
    }
    t.hulls = {drumHull(0.3, 0.9, 16)};
    return t;
}
Thing gasBottle() {   // 1.2 m, 0.3 across
    Thing t; t.floor = 0;
    for (int l = 0; l < 3; ++l) {
        Out o; const int n = l == 0 ? 24 : l == 1 ? 12 : 8;
        turnedY(o, MaterialId::Steel, {{0.0, 0.0, true}, {0.135, 0.0, true}, {0.140, 0.07, true}, {0.125, 0.07, true}}, n, 2);
        turnedY(o, MaterialId::PaintRed, {{0.0, 0.035, true}, {0.12, 0.04}, {0.150, 0.09}, {0.150, 0.93}, {0.130, 1.00}, {0.085, 1.045}, {0.04, 1.06, true}}, n, 2);
        if (l < 2) {
            turnedY(o, MaterialId::PaintWhite, {{0.1515, 0.62, true}, {0.1515, 0.74, true}}, n, 2);     // the band
            turnedY(o, MaterialId::Steel, {{0.100, 1.09, true}, {0.112, 1.095, true}, {0.112, 1.19, true}, {0.100, 1.2, true}, {0.096, 1.19, true}, {0.096, 1.095, true}, {0.100, 1.09, true}}, n, 2);   // collar
            for (double a : {0.0, kPi / 2, kPi, -kPi / 2}) tube(o, MaterialId::Steel, {{0.07 * det::cos(a), 1.03, 0.07 * det::sin(a)}, {0.104 * det::cos(a), 1.095, 0.104 * det::sin(a)}}, 0.01, 6);
        }
        can(o, MaterialId::Chrome, {}, 0.028, 1.045, 1.12, l ? 6 : 10, 0.004);
        if (l < 2) { can(o, MaterialId::PlasticBlack, {}, 0.045, 1.12, 1.145, 8, 0.005); tube(o, MaterialId::Chrome, {{0, 1.085, 0}, {0, 1.085, 0.07}}, 0.012, 8); }
        t.lods.push_back(o); t.errors.push_back(l * 0.006);
    }
    t.hulls = {drumHull(0.15, 1.2, 14)};
    return t;
}
Thing fuelCan() {   // 0.17 x 0.47 x 0.34
    Thing t; t.floor = 0;
    for (int l = 0; l < 3; ++l) {
        Out o;
        block(o, MaterialId::PaintOlive, {0, 0.205, 0}, {0.082, 0.205, 0.172}, l == 0 ? 0.028 : l == 1 ? 0.02 : 0, {}, 2, 2);
        if (l < 2) {
            for (double x : {-1.0, 1.0}) for (double a : {0.75, -0.75}) block(o, MaterialId::PaintOlive, {x * 0.081, 0.19, 0}, {0.0045, 0.017, 0.175}, l == 0 ? 0.003 : 0, turnX(a), 2, 2);   // pressed cross
            for (double x : {-0.045, 0.0, 0.045}) tube(o, MaterialId::PaintOlive, {{x, 0.40, -0.13}, {x, 0.445, -0.11}, {x, 0.445, 0.02}, {x, 0.40, 0.045}}, 0.012, l == 0 ? 8 : 4);   // three handles
            tube(o, MaterialId::PaintOlive, {{0, 0.39, 0.10}, {0, 0.445, 0.13}}, 0.028, l == 0 ? 10 : 6);
            tube(o, MaterialId::PlasticBlack, {{0, 0.44, 0.127}, {0, 0.467, 0.142}}, 0.034, l == 0 ? 10 : 6);
        }
        t.lods.push_back(o); t.errors.push_back(l * 0.008);
    }
    t.hulls = {boxHull({0, 0.228, 0}, {0.087, 0.228, 0.176})};
    return t;
}
Thing bench() {   // 1.8 m along x, its back towards -z
    Thing t; t.floor = 0;
    for (int l = 0; l < 3; ++l) {
        Out o; const double b = l == 0 ? 0.006 : 0; Dice dice(4);
        for (int i = 0; i < 4; ++i) { const double grain = dice() * 5; block(o, MaterialId::Wood, {0, 0.445, -0.165 + 0.11 * i}, {0.9, 0.018, 0.048}, b, {}, 0, 1.2, grain); }
        for (int i = 0; i < 3; ++i) { const double grain = dice() * 5; block(o, MaterialId::Wood, {0, 0.585 + 0.11 * i, -0.245 - 0.022 * i}, {0.9, 0.047, 0.016}, b, turnX(-0.2), 0, 1.2, grain); }
        for (double x : {-0.74, 0.74}) {   // cast frames
            block(o, MaterialId::PaintDark, {x, 0.215, 0.17}, {0.03, 0.215, 0.028}, b);
            block(o, MaterialId::PaintDark, {x, 0.215, -0.19}, {0.03, 0.215, 0.028}, b);
            block(o, MaterialId::PaintDark, {x, 0.408, -0.01}, {0.03, 0.019, 0.21}, b);
            block(o, MaterialId::PaintDark, {x, 0.63, -0.285}, {0.03, 0.22, 0.022}, b, turnX(-0.2));
            if (l < 2) { block(o, MaterialId::PaintDark, {x, 0.60, 0.0}, {0.03, 0.016, 0.21}, b); block(o, MaterialId::PaintDark, {x, 0.52, 0.17}, {0.025, 0.075, 0.022}, b); }
        }
        t.lods.push_back(o); t.errors.push_back(l * 0.008);
    }
    t.hulls = {boxHull({0, 0.232, -0.01}, {0.9, 0.232, 0.22}), boxHull({0, 0.63, -0.28}, {0.9, 0.23, 0.065}), boxHull({-0.74, 0.60, 0.0}, {0.03, 0.02, 0.21}), boxHull({0.74, 0.60, 0.0}, {0.03, 0.02, 0.21}), boxHull({-0.74, 0.52, 0.17}, {0.027, 0.08, 0.024}), boxHull({0.74, 0.52, 0.17}, {0.027, 0.08, 0.024})};
    return t;
}
Thing reel() {   // a wooden cable drum lying on its flanges, axis along x, 1.2 m high
    Thing t; t.floor = 0;
    for (int l = 0; l < 3; ++l) {
        Out o; const int n = l == 0 ? 20 : l == 1 ? 12 : 8; const double R = 0.6;
        for (double s : {-1.0, 1.0}) {
            Out f; turnedX(f, MaterialId::Wood, {{0.0, -0.035, true}, {R, -0.035, true}, {R, 0.035, true}, {0.0, 0.035, true}}, n);
            for (Out::Group& g : f.groups) for (Out::Corner& c : g.c) { c.u = c.p.y * 1.1; c.v = c.p.z * 2.4 + s; }
            put(o, f, {}, {s * 0.365, R, 0});
            if (l < 2) { Out h; turnedX(h, MaterialId::RustMetal, {{0.0, -0.012, true}, {0.11, -0.012, true}, {0.11, 0.012, true}, {0.05, 0.012, true}, {0.045, 0.0, true}, {0.0, 0.0, true}}, n); put(o, h, s > 0 ? M3{} : turnY(kPi), {s * 0.41, R, 0}); }
            if (l == 0) for (int i = 0; i < 6; ++i) { const double a = i * kPi / 3; block(o, MaterialId::Steel, {s * 0.402, R + 0.42 * det::cos(a), 0.42 * det::sin(a)}, {0.006, 0.018, 0.018}, 0.003); }
        }
        { Out c; turnedX(c, MaterialId::WoodDark, {{0.27, -0.33, true}, {0.27, 0.33, true}}, n); put(o, c, {}, {0, R, 0}); }
        if (l < 2) { Out c; turnedX(c, MaterialId::PlasticBlack, {{0.27, -0.30, true}, {0.355, -0.27}, {0.36, 0.0}, {0.355, 0.22}, {0.27, 0.25, true}}, n); put(o, c, {}, {0, R, 0}); }
        t.lods.push_back(o); t.errors.push_back(l * 0.01);
    }
    std::vector<V> c; for (int i = 0; i < 16; ++i) for (double x : {-0.40, 0.40}) c.push_back({x, 0.6 + 0.6 * det::cos(i * kPi / 8), 0.6 * det::sin(i * kPi / 8)});
    t.hulls = {hullOf(c)};
    return t;
}
Thing sign() {   // a warning triangle and a round arrow on a post, facing +z
    Thing t; t.floor = 0;
    for (int l = 0; l < 3; ++l) {
        Out o; const int n = l == 0 ? 10 : 6;
        can(o, MaterialId::SteelBrushed, {}, 0.032, 0.0, 2.45, n);
        if (l < 2) can(o, MaterialId::Concrete, {}, 0.15, 0.0, 0.05, 14, 0.012);
        auto plate = [&](MaterialId m, double y, double r, double z, int sides, double from) {   // a disc with `sides` corners
            Out q; std::vector<Turned> p{{0.0, -0.004, true}, {r, -0.004, true}, {r, 0.004, true}, {0.0, 0.004, true}};
            turnedX(q, m, p, sides, 1, from, from + 2 * kPi); put(o, q, turnY(-kPi / 2), {0, y, z});
        };
        plate(MaterialId::PaintRed, 2.22, 0.42, 0.040, 3, 0); plate(MaterialId::PaintYellow, 2.22, 0.29, 0.046, 3, 0);
        block(o, MaterialId::Ink, {0, 2.25, 0.052}, {0.022, 0.07, 0.002}, 0); block(o, MaterialId::Ink, {0, 2.13, 0.052}, {0.022, 0.022, 0.002}, 0);
        const int round = l == 0 ? 24 : 12;
        plate(MaterialId::PlasticBlue, 1.62, 0.26, 0.040, round, 0); 
        if (l < 2) { block(o, MaterialId::PaintWhite, {-0.035, 1.62, 0.046}, {0.10, 0.028, 0.002}, 0); for (double s : {-1.0, 1.0}) block(o, MaterialId::PaintWhite, {0.055, 1.62 + s * 0.042, 0.046}, {0.072, 0.026, 0.002}, 0, turnZ(-s * 0.75)); }
        t.lods.push_back(o); t.errors.push_back(l * 0.006);
    }
    t.hulls = {boxHull({0, 0.025, 0}, {0.15, 0.025, 0.15}), boxHull({0, 1.23, 0}, {0.035, 1.23, 0.035}), hullOf({{-0.37, 2.0, 0.0}, {0.37, 2.0, 0.0}, {0, 2.645, 0.0}, {-0.37, 2.0, 0.055}, {0.37, 2.0, 0.055}, {0, 2.645, 0.055}}), boxHull({0, 1.62, 0.026}, {0.25, 0.25, 0.024})};
    return t;
}

// A wall of pressed steel: `along` x `up` from `at`, the ridges `deep` out of the plane
void corrugated(Out& o, MaterialId m, V at, V along, V up, double length, double high, double deep, int waves) {
    const V n = unit(cross(along, up));
    Mesh q; const double w = length / waves, part[5] = {0.0, 0.34, 0.5, 0.84, 1.0}, off[5] = {deep, deep, 0, 0, deep};
    std::vector<std::array<int, 2>> line;
    for (int i = 0; i < waves; ++i) for (int k = i ? 1 : 0; k < 5; ++k) { const V p = at + along * ((i + part[k]) * w) + n * off[k]; line.push_back({q.add(p), q.add(p + up * high)}); }
    for (size_t i = 0; i + 1 < line.size(); ++i) q.quad(line[i][0], line[i + 1][0], line[i + 1][1], line[i][1]);
    put(o, q, m, 0.2, boxUv(0.7));
}
Thing container(MaterialId paint) {   // a 20 foot box along x: 6.06 x 2.59 x 2.44 m, doors at +x
    Thing t; t.floor = 0;
    const double X = 3.03, Y = 2.59, Z = 1.22;
    for (int l = 0; l < 3; ++l) {
        Out o;
        if (l == 2) { block(o, paint, {0, Y / 2, 0}, {X - 0.01, Y / 2, Z - 0.02}, 0, {}, 0, 0.7); t.lods.push_back(o); t.errors.push_back(0.04); continue; }
        const int w = l == 0 ? 20 : 10;
        corrugated(o, paint, {-X + 0.12, 0.16, Z - 0.05}, {1, 0, 0}, {0, 1, 0}, 2 * X - 0.24, Y - 0.28, 0.038, w);
        corrugated(o, paint, {X - 0.12, 0.16, -Z + 0.05}, {-1, 0, 0}, {0, 1, 0}, 2 * X - 0.24, Y - 0.28, 0.038, w);
        corrugated(o, paint, {-X + 0.05, 0.16, -Z + 0.12}, {0, 0, 1}, {0, 1, 0}, 2 * Z - 0.24, Y - 0.28, 0.038, w / 2);
        corrugated(o, paint, {-X + 0.12, Y - 0.05, -Z + 0.12}, {0, 0, 1}, {1, 0, 0}, 2 * Z - 0.24, 2 * X - 0.24, 0.03, w / 2);
        const double b = l == 0 ? 0.012 : 0;
        for (double z : {-1.0, 1.0}) { block(o, paint, {0, 0.09, z * (Z - 0.06)}, {X - 0.06, 0.09, 0.055}, b); block(o, paint, {0, Y - 0.065, z * (Z - 0.06)}, {X - 0.06, 0.06, 0.055}, b); }
        for (double x : {-1.0, 1.0}) { block(o, paint, {x * (X - 0.06), 0.09, 0}, {0.055, 0.09, Z - 0.06}, b); block(o, paint, {x * (X - 0.06), Y - 0.065, 0}, {0.055, 0.06, Z - 0.06}, b); for (double z : {-1.0, 1.0}) {
            block(o, paint, {x * (X - 0.07), Y / 2, z * (Z - 0.07)}, {0.065, Y / 2 - 0.1, 0.065}, b);
            for (double y : {0.06, Y - 0.06}) { block(o, MaterialId::Steel, {x * (X - 0.09), y, z * (Z - 0.08)}, {0.09, 0.06, 0.081}, b); if (l == 0) block(o, MaterialId::GapDark, {x * (X + 0.001), y, z * (Z - 0.08)}, {0.0015, 0.028, 0.045}, 0); }
        } }
        for (double z : {-0.575, 0.575}) {   // the two doors
            block(o, paint, {X - 0.075, Y / 2 + 0.01, z}, {0.02, Y / 2 - 0.14, 0.555}, b);
            if (l == 0) for (double y : {0.45, 1.0, 1.55, 2.1}) block(o, paint, {X - 0.05, y, z}, {0.012, 0.05, 0.50}, 0.008);
            for (double q : {-0.3, 0.14}) {
                tube(o, MaterialId::Steel, {{X - 0.028, 0.12, z + q}, {X - 0.028, Y - 0.1, z + q}}, 0.018, l == 0 ? 8 : 4);
                if (l == 0) { block(o, MaterialId::Steel, {X - 0.022, 1.15, z + q + 0.11}, {0.01, 0.018, 0.13}, 0.004); for (double y : {0.2, 1.3, 2.4}) block(o, MaterialId::Steel, {X - 0.035, y, z + q}, {0.022, 0.03, 0.035}, 0.004); }
            }
        }
        block(o, MaterialId::GapDark, {X - 0.053, Y / 2, 0}, {0.003, Y / 2 - 0.14, 0.014}, 0);
        if (l == 0) { block(o, MaterialId::PaintWhite, {X - 0.053, 1.82, 0.56}, {0.002, 0.07, 0.3}, 0); Dice ink(5); for (double z = 0.3; z < 0.82;) { const double w2 = 0.012 + 0.012 * ink(); block(o, MaterialId::Ink, {X - 0.050, 1.82, z + w2}, {0.001, 0.045, w2}, 0); z += 2 * w2 + 0.018; } }
        t.lods.push_back(o); t.errors.push_back(l * 0.02);
    }
    t.hulls = {boxHull({0, Y / 2, 0}, {X, Y / 2, Z})};
    return t;
}

// ---------------------------------------------------------------- the rowing boat

// Half beam and height of the keel and of the gunwale at s = 0 (stern) .. 1 (bow)
double beam(double s) { return s < 0.45 ? lerp(0.52, 0.68, step(0, 0.45, s)) : 0.68 * std::sqrt(std::max(0.0, 1 - sq((s - 0.45) / 0.551))); }
double keel(double s) { return 0.10 * step(0.6, 1.0, s) * step(0.6, 1.0, s) + 0.04 * (1 - step(0, 0.3, s)); }
double rim(double s) { return 0.46 + 0.14 * sq(std::max(0.0, s - 0.45) / 0.55) + 0.03 * sq(1 - std::min(1.0, s / 0.45)); }
// across the boat: q = -1 left gunwale, 0 keel, 1 right
V station(double s, double q, double in) {
    const double a = std::fabs(q), w = std::max(0.0, beam(s) - in), k = keel(s) + in, top = rim(s);
    const double x = w * (a < 0.6 ? a / 0.6 * 0.82 : 0.82 + (a - 0.6) / 0.4 * 0.18);
    const double y = a < 0.6 ? k + 0.09 * sq(a / 0.6) : k + 0.09 + (top - k - 0.09) * (a - 0.6) / 0.4;
    return {q < 0 ? -x : x, y, -1.6 + 3.2 * s};
}
Thing boat() {
    Thing t;
    for (int l = 0; l < 3; ++l) {
        Out o; const int ns = l == 0 ? 16 : l == 1 ? 9 : 5; const double qs4[5] = {-1, -0.6, 0, 0.6, 1};
        std::vector<double> qs = l == 0 ? std::vector<double>{-1, -0.8, -0.6, -0.3, 0, 0.3, 0.6, 0.8, 1} : std::vector<double>(qs4, qs4 + 5);
        for (int side = 0; side < 2; ++side) {   // the outer and the inner skin
            Mesh m; std::vector<std::vector<int>> g(size_t(ns) + 1);
            for (int i = 0; i <= ns; ++i) for (double q : qs) { const double s = double(i) / ns; V p = station(s, q, side ? 0.035 : 0); if (side && i == 0) p.z += 0.045; g[size_t(i)].push_back(m.add(p)); }
            for (int i = 0; i < ns; ++i) for (size_t j = 0; j + 1 < qs.size(); ++j) { const int a = g[size_t(i)][j], b = g[size_t(i)][j + 1], c = g[size_t(i + 1)][j + 1], d = g[size_t(i + 1)][j]; if (side) m.quad(a, d, c, b); else m.quad(a, b, c, d); }
            const int c = m.add({0, 0.3, -1.6 + (side ? 0.045 : 0)});   // the flat stern
            for (size_t j = 0; j + 1 < qs.size(); ++j) { if (side) m.tri(c, g[0][j], g[0][j + 1]); else m.tri(c, g[0][j + 1], g[0][j]); }
            if (side) m.tri(c, g[0].back(), g[0][0]); else m.tri(c, g[0][0], g[0].back());
            const int e = m.add({0, 0.4, -1.6 + 3.2});      // the stem
            for (size_t j = 0; j + 1 < qs.size(); ++j) { if (side) m.tri(e, g[size_t(ns)][j + 1], g[size_t(ns)][j]); else m.tri(e, g[size_t(ns)][j], g[size_t(ns)][j + 1]); }
            if (side) m.tri(e, g[size_t(ns)][0], g[size_t(ns)].back()); else m.tri(e, g[size_t(ns)].back(), g[size_t(ns)][0]);
            put(o, m, side ? MaterialId::PaintWhite : MaterialId::PaintRed, 0.7, boxUv(0.9));
        }
        for (double q : {-1.0, 1.0}) {   // gunwales
            std::vector<V> line; for (int i = 0; i <= ns; ++i) { V p = station(double(i) / ns, q, 0.015); line.push_back(p); }
            tube(o, MaterialId::Wood, line, 0.022, l == 0 ? 7 : 4, true, 1);
        }
        tube(o, MaterialId::Wood, {station(0, -1, 0.015), station(0, 1, 0.015)}, 0.022, l == 0 ? 7 : 4, true, 1);
        if (l < 2) {
            for (double s : {0.14, 0.45, 0.72}) block(o, MaterialId::Wood, {0, 0.30, -1.6 + 3.2 * s}, {beam(s) - 0.065, 0.017, 0.11}, l == 0 ? 0.006 : 0, {}, 0, 1.2, s);
            for (int i = -1; i <= 1; ++i) block(o, MaterialId::WoodDark, {i * 0.13, 0.155, -0.2}, {0.055, 0.012, 0.95}, 0, {}, 2, 1.2, i * 0.3);
            if (l == 0) for (double q : {-1.0, 1.0}) { tube(o, MaterialId::Steel, {{q * 0.68, 0.47, -0.10}, {q * 0.68, 0.55, -0.10}}, 0.012, 6); tube(o, MaterialId::Wood, {{q * 0.22, 0.36, -0.75}, {q * 0.27, 0.35, 0.9}}, 0.022, 6, true, 1); block(o, MaterialId::Wood, {q * 0.28, 0.35, 1.02}, {0.01, 0.065, 0.17}, 0.004); }
        }
        t.lods.push_back(o); t.errors.push_back(l * 0.015);
    }
    // thin walls around a hollow: the floor, pieces of both sides, the stern
    auto piece = [&](std::initializer_list<V> p) { t.hulls.push_back(hullOf(std::vector<V>(p))); };
    const double cut[8] = {0.0, 0.3, 0.55, 0.72, 0.83, 0.91, 0.96, 1.0};
    for (int i = 0; i < 7; ++i) for (double q : {-1.0, 1.0}) {
        const double a = cut[i], b = cut[i + 1];
        piece({station(a, q, 0), station(b, q, 0), station(a, q * 0.6, 0), station(b, q * 0.6, 0), station(a, q, 0.05), station(b, q, 0.05), station(a, q * 0.6, 0.05), station(b, q * 0.6, 0.05)});
        piece({station(a, 0, 0), station(b, 0, 0), station(a, q * 0.6, 0), station(b, q * 0.6, 0), station(a, 0, 0.05), station(b, 0, 0.05), station(a, q * 0.6, 0.05), station(b, q * 0.6, 0.05)});
    }
    t.hulls.push_back(boxHull({0, 0.155, -0.2}, {0.19, 0.012, 0.95}));     // floor boards
    for (double s : {0.14, 0.45, 0.72}) t.hulls.push_back(boxHull({0, 0.30, -1.6 + 3.2 * s}, {beam(s) - 0.065, 0.017, 0.11}));     // seats
    for (double q : {-1.0, 1.0}) piece({{q * 0.19, 0.335, -0.78}, {q * 0.25, 0.335, -0.78}, {q * 0.19, 0.385, -0.78}, {q * 0.25, 0.385, -0.78}, {q * 0.25, 0.28, 1.19}, {q * 0.31, 0.28, 1.19}, {q * 0.25, 0.42, 1.19}, {q * 0.31, 0.42, 1.19}});   // oars
    { std::vector<V> p; for (double q : {-1.0, -0.6, 0.0, 0.6, 1.0}) { p.push_back(station(0, q, 0)); p.push_back(station(0, q, 0) + V{0, 0, 0.06}); } t.hulls.push_back(hullOf(p)); }
    return t;
}

}  // namespace

Makers yardThings() {
    return {{"drum rusty", [] { return drum(false); }}, {"drum fire", [] { return drum(true); }}, {"drum plastic", plasticDrum}, {"gas bottle", gasBottle}, {"fuel can", fuelCan},
            {"bench", bench}, {"cable reel", reel}, {"sign", sign}, {"container red", [] { return container(MaterialId::PaintRed); }}, {"container blue", [] { return container(MaterialId::PaintBlue); }}, {"rowboat", boat}};
}

}  // namespace models
