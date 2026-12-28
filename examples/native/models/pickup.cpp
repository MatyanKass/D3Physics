// The off-road pickup. An own design: wheels at x 0.82, z 1.62 and -1.56, radius 0.42, 5.1 m long, 1.84 m high.
// Its definition for the physics: pickupDef() in vehicles.h.
#include "cabin.h"

namespace models {
using namespace kit;

namespace {

constexpr double kFrontZ = 1.62, kRearZ = -1.56, kHubY = 0.42, kArch = 0.505, kFlare = 0.590, kTrack = 0.82;

struct Truck {
    Curve wide{{-2.60, 0.905}, {-2.20, 0.922}, {-1.00, 0.930}, {0.50, 0.930}, {1.60, 0.925}, {2.10, 0.905}, {2.60, 0.850}};
    Curve tuck{{0.45, 0.055}, {0.55, 0.026}, {0.68, 0.006}, {0.82, 0.000}, {0.98, 0.004}, {1.12, 0.022}, {1.25, 0.05}};
    Curve deck{{2.60, 1.030}, {2.30, 1.085}, {1.80, 1.125}, {1.10, 1.165}, {0.60, 1.185}, {-0.60, 1.185}, {-0.90, 1.170}, {-1.60, 1.165}, {-2.60, 1.165}};
    Curve roof{{1.75, 0.850}, {1.36, 1.060}, {1.02, 1.305}, {0.70, 1.530}, {0.52, 1.655}, {0.34, 1.745}, {0.10, 1.795}, {-0.25, 1.810}, {-0.60, 1.795}, {-1.00, 1.765}};
    Curve nose{{0.45, -0.12}, {0.56, -0.02}, {0.66, 0.010}, {0.74, -0.004}, {0.90, -0.014}, {1.02, -0.030}, {1.12, -0.07}};

    static double arch(V p) { return det::hypot(p.z - (p.z > 0 ? kFrontZ : kRearZ), p.y - kHubY); }
    double operator()(V p) const {
        const double x = std::fabs(p.x), y = p.y, z = p.z, u = x / 0.9;
        const double press = step(0.915, 0.945, y) * 0.011;                  // the pressing that runs along the whole side
        const double a = arch(p), flare = 0.058 * (1 - step(kFlare - 0.006, kFlare + 0.012, a)) + 0.010 * bell(a - kFlare, 0.06);
        const double side = x - (wide(z) - tuck(y) - press + flare - 0.012 * bell(y - 0.66, 0.07) * step(-1.05, -0.85, z) * (1 - step(0.85, 1.05, z)));
        const double fore = (z - (2.525 + nose(y) - 0.07 * u * u - 0.10 * u * u * u * u)) * 0.95;
        const double back = -2.575 + 0.02 * u * u * u * u + 0.012 * step(1.02, 1.16, y) - z;
        const double bonnet = step(1.0, 1.25, z);
        const double top = y - (deck(z) - 0.030 * bonnet * sq(x / 0.8) + 0.022 * bonnet * (1 - step(0.40, 0.50, x)));
        const double floor = 0.500 + 0.06 * step(2.1, 2.5, std::fabs(z)) - y;
        double f = smax(side, fore, 0.12);
        f = smax(f, back, 0.05);
        f = smax(f, top, 0.045 + 0.035 * bonnet);
        f = smax(f, floor, 0.04);
        // the cab
        const double s = z + 0.10 * x * x;
        const double up = (y - roof(s) + 0.055 * x * x) / std::sqrt(1 + sq(roof.slope(s)));
        const double h = y - 1.15;
        double cab = smax(up, (x - (0.872 - 0.235 * h - 0.14 * std::max(0.0, h) * h)) * 0.97, 0.075);
        cab = smax(cab, (-0.835 + 0.06 * h) - z, 0.07);
        cab = std::max({cab, 0.95 - y, z - 1.6});
        f = smin(f, cab, 0.030);
        // the bed
        const double bed = std::max({x - 0.795, -2.515 - z, z + 0.905, 0.655 - y});
        f = smax(f, -smax(smax(x - 0.795, -2.515 - z, 0.05), smax(z + 0.905, 0.655 - y, 0.03), 0.03), 0.018);
        const double tub = boxField(V{x, y, z} - V{0.84, 0.72, kRearZ}, {0.265, 0.345, 0.545}, 0.05);
        if (bed < 0.1) f = smin(f, tub, 0.03);
        return f;
    }
};

enum Label { kPaint, kGlass, kTrim, kGapA, kGapB, kGrille, kLamp, kTail, kTailLit, kBlack, kFloor, kHole, kLiner, kSteel, kCowl, kAmber };

void details(Out& o, const Field& F, int l) {
    const bool fine = l == 0;
    auto nose = [&](double x, double y, double deep) { V p = reach(F, {x, y, 2.9}, {0, 0, -1}); p.z -= deep; return p; };
    // two broad bars across the grille
    for (double y : {0.853, 0.945}) {
        std::vector<V> line; for (int i = 0; i <= 3; ++i) { V p = nose(0.555 * i / 3, y, 0.020); if (i == 0) p.x = 0; line.push_back(p); }
        for (size_t i = 0; i + 1 < line.size(); ++i) { const V a = line[i], b = line[i + 1]; const M3 r{unit(b - a), {0, 1, 0}, cross(unit(b - a), {0, 1, 0})}; block(o, fine ? MaterialId::PaintDark : MaterialId::PlasticBlack, (a + b) * 0.5, {len(b - a) / 2 + 0.002, 0.017, 0.012}, fine ? 0.004 : 0, r); }
    }
    if (fine) {   // round lamps in square housings, a light strip above and an amber one at the side
        const V c = nose(0.700, 0.900, 0.045); const M3 look = turnY(-kPi / 2 + 0.12);
        Out p;
        turnedX(p, MaterialId::Chrome, {{0.066, 0.022, true}, {0.064, 0.032}, {0.0585, 0.029, true}}, 20);
        turnedX(p, MaterialId::LampHead, {{0.0585, 0.029, true}, {0.0545, 0.026, true}, {0.053, 0.020, true}}, 20);
        turnedX(p, MaterialId::LampReflector, {{0.053, 0.020, true}, {0.048, 0.004}, {0.036, -0.012}, {0.019, -0.022}, {0.0, -0.025}}, 20);
        turnedX(p, MaterialId::LampHead, {{0.019, -0.022, true}, {0.018, 0.000}, {0.012, 0.010}, {0.0, 0.013}}, 14);
        turnedX(p, MaterialId::PlasticBlack, {{0.070, -0.03, true}, {0.066, 0.022, true}}, 20);
        put(o, p, look, c);
        // hooks for towing
        for (double y : {0.0}) { const V h = nose(0.44, 0.625 + y, -0.002); tube(o, MaterialId::CaliperPaint, {h + V{0, 0.035, -0.02}, h + V{0, 0.035, 0.030}, h + V{0, 0.0, 0.045}, h + V{0, -0.035, 0.030}, h + V{0, -0.035, -0.02}}, 0.010, 6); }
    }
    // mirrors: upright boxes on two arms
    {
        const V at{0.985, 1.255, 0.800};
        const Field f = [&](V p) {
            const V q = turnY(0.12) * (p - at);
            const double shell = smax(boxField(q, {0.088, 0.105, 0.052}, 0.035), 0.03 * 0 - (q.z + 0.040), 0.006);
            return smin(shell, capsuleField(p, {0.845, 1.180, 0.840}, {0.945, 1.205, 0.815}, 0.018), 0.03);
        };
        Mesh m = net(f, at - V{0.22, 0.16, 0.14}, at + V{0.14, 0.14, 0.14}, fine ? 0.013 : 0.03);
        const Field glass = [&](V p) { const V q = turnY(0.12) * (p - at); return boxField({q.x, q.y, 0}, {0.074, 0.090, 1}, 0.028); };
        if (fine) cut(m, f, glass, [&](V p) { return p.z < at.z; });
        relabel(m, [&](V p, int) { return gradient(f, p).z < -0.8 && glass(p) < 0 ? 1 : 0; });
        thin(m, fine ? 0.0015 : 0.006, &f, 0.3);
        put(o, take(m, [](int k) { return k == 0; }), MaterialId::PlasticBlack, f);
        put(o, take(m, [](int k) { return k == 1; }), MaterialId::Chrome, f);
    }
    // step under the doors
    tube(o, MaterialId::PaintDark, {{0.80, 0.475, 1.02}, {0.945, 0.432, 0.90}, {0.945, 0.432, -0.76}, {0.80, 0.475, -0.88}}, 0.034, fine ? 8 : 5, true);
    // the bar behind the cab
    tube(o, MaterialId::PaintDark, {{0.860, 1.150, -1.02}, {0.800, 1.52, -1.02}, {0.740, 1.72, -1.02}, {0.655, 1.795, -1.02}, {0.0, 1.835, -1.02}}, 0.032, fine ? 8 : 5, false);
    tube(o, MaterialId::PaintDark, {{0.835, 1.36, -1.03}, {0.862, 1.165, -1.62}}, 0.026, fine ? 8 : 4, false);
    if (!fine) return;
    for (double z : {-1.02, -1.62}) block(o, MaterialId::PlasticBlack, {0.860, 1.170, z}, {0.045, 0.012, 0.065}, 0.004);
    // lamps on the bar
    for (double x : {0.17, 0.48}) {
        Out p;
        turnedX(p, MaterialId::PlasticBlack, {{0.0, -0.055, true}, {0.050, -0.050}, {0.078, -0.015}, {0.082, 0.020, true}, {0.076, 0.022, true}}, 16);
        turnedX(p, MaterialId::LampReflector, {{0.076, 0.022, true}, {0.066, 0.004}, {0.045, -0.014}, {0.0, -0.024}}, 16);
        turnedX(p, MaterialId::LampHead, {{0.022, -0.020, true}, {0.020, 0.000}, {0.0, 0.010}}, 12);
        turnedX(p, MaterialId::LampGlass, {{0.076, 0.020}, {0.045, 0.027}, {0.0, 0.029}}, 16);
        put(o, p, turnY(-kPi / 2), {x, 1.915 - 0.06 * x * x, -1.01});
        block(o, MaterialId::PlasticBlack, {x, 1.850 - 0.05 * x * x, -1.02}, {0.018, 0.030, 0.012}, 0);
    }
    // door handles
    for (double z : {0.13, -0.66}) {
        const V c = reach(F, {1.3, 1.035, z}, {-1, 0, 0}); const V n = unit(gradient(F, c)); const M3 r{n, unit(cross({0, 0, 1}, n)), {0, 0, 1}};
        block(o, MaterialId::GapDark, c, {0.002, 0.021, 0.090}, 0, r);
        block(o, MaterialId::PlasticBlack, c + n * 0.020, {0.007, 0.013, 0.086}, 0.005, r);
        for (double q : {-0.074, 0.074}) block(o, MaterialId::PlasticBlack, c + n * 0.008 + V{0, 0, q}, {0.010, 0.010, 0.010}, 0, r);
    }
    // ribs on the floor of the bed
    for (double x : {0.09, 0.27, 0.45}) block(o, MaterialId::PlasticBlack, {x, 0.660, -1.71}, {0.035, 0.010, 0.79}, 0.006);
    // frame, axles and springs below
    block(o, MaterialId::Underbody, {0.40, 0.450, 0.0}, {0.045, 0.060, 2.25}, 0);
}

void single(Out& o, const Field& F, int l) {
    const int n = l ? 6 : 10;
    for (double z : {kFrontZ, kRearZ}) {   // live axles with their round middle
        Out a; turnedX(a, MaterialId::Underbody, {{0.045, -0.80, true}, {0.045, -0.16}, {0.135, -0.07}, {0.135, 0.07}, {0.045, 0.16}, {0.045, 0.80, true}}, n);
        put(o, a, {}, {0, kHubY, z});
    }
    const V c = reach(F, {0, 0.655, -2.9}, {0, 0, 1});
    block(o, MaterialId::Plate, c - V{0, 0, 0.004}, {0.258, 0.055, 0.005}, l ? 0 : 0.002);
    plateSign(o, c - V{0, 0, 0.0095}, {{-1, 0, 0}, {0, 1, 0}, {0, 0, -1}});
    if (l) return;
    block(o, MaterialId::PaintDark, c + V{0, 0, 0.002}, {0.275, 0.070, 0.006}, 0);
    // handle of the tailgate, hitch, exhaust
    const V t = reach(F, {0, 1.075, -2.9}, {0, 0, 1});
    block(o, MaterialId::PlasticBlack, t, {0.110, 0.030, 0.010}, 0.006);
    block(o, MaterialId::Underbody, {0, 0.500, -2.56}, {0.040, 0.040, 0.10}, 0.004);
    tube(o, MaterialId::Chrome, {{0, 0.52, -2.64}, {0, 0.575, -2.64}}, 0.012, 8, false);
    { const Field ball = [](V p) { return len(p - V{0, 0.595, -2.64}) - 0.026; }; Mesh m = net(ball, V{0, 0.595, -2.64} - V{0.04, 0.04, 0.04}, V{0, 0.595, -2.64} + V{0.04, 0.04, 0.04}, 0.013); put(o, m, MaterialId::Chrome, ball); }
    tube(o, MaterialId::SteelBrushed, {{-0.62, 0.45, -1.2}, {-0.66, 0.47, -2.1}, {-0.72, 0.47, -2.52}}, 0.036, 10, true);
    // badge
    const V b = reach(F, {0, 0.899, 2.9}, {0, 0, -1});
    Out p; turnedX(p, MaterialId::Chrome, {{0.050, -0.02, true}, {0.050, 0.006}, {0.047, 0.010}, {0.041, 0.010}, {0.039, 0.005, true}}, 20); turnedX(p, MaterialId::PaintDark, {{0.040, 0.005, true}, {0.0, 0.007, true}}, 20);
    put(o, p, turnY(-kPi / 2), b);
    // wipers
    for (int i = 0; i < 2; ++i) {
        const double x0 = i ? -0.08 : 0.60, x1 = i ? -0.62 : 0.06;
        auto on = [&](double x, double z, double off) { V q = reach(F, {x, 2.0, z}, {0, -1, 0}); return q + unit(gradient(F, q)) * off; };
        tube(o, MaterialId::PlasticBlack, {on(x0, 1.15, 0.008), on(lerp(x0, x1, 0.5), 1.10, 0.024), on(x1, 1.07, 0.016)}, 0.006, 5);
        std::vector<V> blade; for (int k = 0; k <= 4; ++k) { const double t9 = k / 4.0, x = lerp(x0 + (x1 - x0) * 0.15, x1, t9); blade.push_back(on(x, lerp(1.095, 1.065, t9), 0.006)); }
        tube(o, MaterialId::GapDark, blade, 0.0055, 4);
    }
}

}  // namespace

Model makePickup() {
    const Truck shape;
    const Field F = [&shape](V p) { return shape(p); };
    PartIn body; body.name = "body";
    const double cell[3] = {0.0245, 0.048, 0.10}, err[3] = {0.0020, 0.011, 0.050};
    const Outline front({{1.005, 1.215, 0.03}, {0.500, 1.580, 0.10}, {0.375, 1.660, 0.10}, {0.060, 1.690, 0}, {0.060, 1.215, 0.02}});      // z, y
    const Outline rear({{0.005, 1.215, 0.02}, {0.005, 1.692, 0}, {-0.670, 1.678, 0.07}, {-0.730, 1.215, 0.04}});
    const Outline both({{1.045, 1.195, 0.03}, {0.510, 1.602, 0.10}, {0.380, 1.685, 0.12}, {-0.690, 1.700, 0.08}, {-0.755, 1.195, 0.05}});
    const Outline screen({{-0.735, 1.185, 0.05}, {0.735, 1.185, 0.05}, {0.605, 1.695, 0.07}, {-0.605, 1.695, 0.07}});                    // x, y
    const Outline back({{-0.60, 1.255, 0.05}, {0.60, 1.255, 0.05}, {0.56, 1.650, 0.06}, {-0.56, 1.650, 0.06}});
    const Outline grille({{-0.575, 0.790, 0.03}, {0.575, 0.790, 0.03}, {0.575, 1.005, 0.03}, {-0.575, 1.005, 0.03}});
    const Outline lamp({{0.600, 0.790, 0.03}, {0.815, 0.790, 0.03}, {0.815, 1.000, 0.05}, {0.600, 1.005, 0.03}});
    const Outline intake({{-0.36, 0.60, 0.02}, {0.36, 0.60, 0.02}, {0.33, 0.70, 0.02}, {-0.33, 0.70, 0.02}});
    const Outline tail({{0.800, 0.800, 0.02}, {1.00, 0.800, 0.02}, {1.00, 1.105, 0.02}, {0.800, 1.105, 0.02}});
    const Outline doorA({{1.03, 0.56, 0.05}, {1.085, 0.95, 0.3}, {1.075, 1.30, 0}, {0.035, 1.30, 0}, {0.035, 0.56, 0.03}});
    const Outline doorB({{0.035, 0.56, 0.03}, {0.035, 1.30, 0}, {-0.79, 1.30, 0}, {-0.79, 1.06, 0.10}, {-0.72, 0.56, 0.22}});
    const Outline bonnet({{-0.80, 1.17, 0.02}, {0.80, 1.17, 0.02}, {0.80, 2.395, 0.08}, {-0.80, 2.395, 0.08}});                            // x, z

    for (int l = 0; l < 3; ++l) {
        const bool fine = l == 0;
        Out half;
        Skin s{net(F, {0, 0.42, -2.66}, {1.06, 1.88, 2.62}, cell[l], true), F, half, l};
        Mesh& m = s.m;
        auto turned = [&](V p) { return unit(gradient(F, p)); };
        // wheel openings, flares around them, black below
        const Field open = [](V p) { return Truck::arch(p) - kArch; };
        cut(m, F, open, [](V p) { return p.x > 0.58 && p.y < 0.96; });
        cut(m, F, [](V p) { return p.x - 0.64; }, [&](V p) { return open(p) < 0.04 && p.y < 0.56; });
        relabel(m, [&](V p, int k) { return p.x > 0.64 && open(p) < 0 && p.y < 0.93 && !(p.x < 0.80 && p.y > 0.60) ? int(kHole) : k; });
        auto outer = [](V p) { return p.x > 0.80; };
        if (l < 2) for (double r : {-0.004, 0.012}) cut(m, F, [r](V p) { return Truck::arch(p) - kFlare - r; }, outer);
        s.mark([](V p) { return Truck::arch(p) - kFlare - 0.012; }, outer, kPaint, kBlack);
        s.mark([](V p) { return p.y - 0.562; }, [](V p) { return p.y < 0.70; }, kPaint, kBlack);
        relabel(m, [&](V p, int k) { return k == kBlack && turned(p).y < -0.8 ? int(kFloor) : k; });
        // bumpers
        s.mark([](V p) { return p.y - 0.735; }, [](V p) { return p.z > 2.05 && p.y > 0.5; }, kPaint, kBlack);
        s.mark([](V p) { return p.y - 0.735; }, [](V p) { return p.z < -2.545 + 0.06 * step(0.8, 0.95, p.x) && p.y > 0.5; }, kPaint, kBlack);
        // the bed: a liner of black plastic
        const Field in = [](V p) { return std::max({p.x - 0.80, -2.52 - p.z, p.z + 0.90, p.y - 1.150}); };
        cut(m, F, [](V p) { return p.y - 1.150; }, [](V p) { return p.x < 0.83 && p.z < -0.88 && p.z > -2.54; });
        relabel(m, [&](V p, int k) { return k == kPaint && in(p) < 0 ? int(kLiner) : k; });
        if (l < 2) for (double y : {0.915, 0.945}) cut(m, F, [y](V p) { return p.y - y; }, [](V p) { return p.x > 0.8 && p.y > 0.8 && p.y < 1.05; });
        // glass
        auto side = [&](V p) { return p.x > 0.5 && p.y > 1.17 && p.z > -0.80 && p.z < 1.1 && turned(p).x > (fine ? 0.45 : 0.25); };
        if (l < 2) s.mark([&](V p) { return both(p.z, p.y); }, side, kPaint, kTrim);
        s.mark([&](V p) { return front(p.z, p.y); }, side, l < 2 ? int(kTrim) : int(kPaint), kGlass);
        s.mark([&](V p) { return rear(p.z, p.y); }, side, l < 2 ? int(kTrim) : int(kPaint), kGlass);
        auto ahead = [&](V p) { return p.z > 0.1 && p.y > 1.16 && turned(p).z > 0.25; };
        if (l < 2) s.mark([&](V p) { return screen(p.x, p.y); }, ahead, kPaint, kTrim);
        s.mark([&](V p) { return screen(p.x, p.y) + 0.022; }, ahead, l < 2 ? int(kTrim) : int(kPaint), kGlass);
        auto behind = [&](V p) { return p.z < -0.6 && p.z > -0.9 && p.y > 1.2 && turned(p).z < -0.6; };
        if (l < 2) s.mark([&](V p) { return back(p.x, p.y) - 0.016; }, behind, kPaint, kTrim);
        s.mark([&](V p) { return back(p.x, p.y); }, behind, l < 2 ? int(kTrim) : int(kPaint), kGlass);
        if (l < 2) s.mark([](V p) { return smax(p.z - 1.195, p.x - 0.79, 0.04); }, [](V p) { return p.z > 0.9 && p.z < 1.3 && p.y > 1.08 && p.y < 1.22 && p.x < 0.84; }, kPaint, kCowl);
        // face
        auto fore = [&](V p) { return p.z > 2.1; };
        s.mark([&](V p) { return grille(p.x, p.y); }, fore, kPaint, kGrille);
        s.mark([&](V p) { return lamp(p.x, p.y); }, fore, kPaint, kLamp);
        if (l < 2) s.mark([&](V p) { return intake(p.x, p.y); }, fore, kBlack, kGrille);
        s.mark([](V p) { return smax(p.y - 0.612 + 0.10 * std::max(0.0, p.x - 0.50), p.x - 0.62, 0.02); }, [&](V p) { return fore(p) && p.y > 0.44; }, kBlack, kSteel);
        auto aft = [](V p) { return p.z < -2.42 && p.x > 0.72; };
        s.mark([&](V p) { return tail(p.x, p.y); }, [&](V p) { return aft(p) && p.x > 0.798; }, kPaint, kTail);
        s.mark([&](V p) { return tail(p.x, p.y) + 0.014; }, [&](V p) { return aft(p) && p.y > 0.90; }, kTail, kTailLit);
        if (fine) {
            auto gap = [&](const Field& g, const Skin::Where& w) { s.gap(g, w, kPaint, kGapA, kGapB, 0.0048); };
            auto flank = [&](V p) { return p.x > 0.7 && p.y > 0.562 && p.y < 1.25 && p.z > -0.9 && p.z < 1.2 && turned(p).x > 0.5; };
            gap([&](V p) { return doorA(p.z, p.y); }, flank);
            gap([&](V p) { return doorB(p.z, p.y); }, [&](V p) { return flank(p) && p.z < 0.02; });
            gap([](V p) { return p.z + 0.872; }, [&](V p) { return p.x > 0.80 && p.y > 0.5 && p.y < 1.19; });          // cab and bed are two pieces
            gap([&](V p) { return bonnet(p.x, p.z); }, [&](V p) { return p.z > 1.1 && p.y > 0.98 && turned(p).y > 0.3; });
            gap([](V p) { return p.x - 0.770; }, [&](V p) { return p.z < -2.50 && p.y > 0.74 && turned(p).z < 0.5; });    // tailgate
        }
        drop(m, [](int k) { return k == kHole; });
        thin(m, fine ? 0.0021 : err[l], &F, fine ? 0.35 : 0.8, 0, fine ? 0.0018 : err[l]);

        s.put({kPaint}, MaterialId::Paint);
        s.put({kBlack, kCowl, kLiner}, MaterialId::PlasticBlack);
        s.put({kFloor}, MaterialId::Underbody);
        s.put({kTrim}, MaterialId::PaintDark);
        s.put({kSteel}, MaterialId::SteelBrushed);
        if (fine) s.putGaps(kGapA, kGapB);
        s.inset(kGlass, fine ? 0.006 : 0, fine ? MaterialId::Glass : MaterialId::GlassTint, MaterialId::PaintDark);
        s.put({kTail}, MaterialId::LampRed);
        s.put({kTailLit}, MaterialId::LampBrake);
        if (l < 2) {
            s.hollow(kGrille, {0, 0, -0.060}, 0.03, {0, 0.86, 0}, MaterialId::Mesh, MaterialId::PlasticBlack);
            if (fine) s.put({kLamp}, MaterialId::LampGlass);
            s.hollow(kLamp, {-0.006, 0, -0.085}, 0.10, {0.705, 0.900, 0}, fine ? MaterialId::PaintDark : MaterialId::LampReflector, MaterialId::PaintDark);
        } else { s.put({kGrille}, MaterialId::PlasticBlack); s.put({kLamp}, MaterialId::LampHead); }
        s.arch(kHubY, kFrontZ, kArch, 0.63, 0.60, -0.17, MaterialId::PlasticBlack);
        s.arch(kHubY, kRearZ, kArch, 0.61, 0.60, -0.17, MaterialId::PlasticBlack);
        if (l < 2) details(half, F, l);
        mirror(half);
        if (l < 2) single(half, F, l);
        body.lods.push_back(half); body.errors.push_back(err[l]);
    }
    // ---- what one sees inside
    Room room; room.shell = F; room.floor = 0.590; room.front = 1.13; room.back = -0.80; room.belt = 1.165; room.lo = {0, 0.54, -0.86}; room.hi = {0.95, 1.86, 1.20};
    const auto looks = [&](V p) { return unit(gradient(F, p)); };
    room.panes = {{[&](V p) { const V n = looks(p); return std::max(std::min(front(p.z, p.y), rear(p.z, p.y)), 0.1 * (n.z - n.x + 0.22)); }, [](V p) { return p.y > 1.18 && p.x > 0.5; }},
                  {[&](V p) { const V n = looks(p); return std::max(screen(p.x, p.y) + 0.022, 0.1 * (n.x - n.z + 0.22)); }, [&](V p) { return p.y > 1.16 && p.z > 0.1 && looks(p).z > 0.1; }},
                  {[&](V p) { return back(p.x, p.y); }, [&](V p) { return p.y > 1.2 && p.z < -0.6 && looks(p).z < -0.6; }}};
    Dash dash; dash.x = 0.40; dash.top = 1.175; dash.face = 0.790; dash.front = 1.13; dash.low = 0.80; dash.hood = 0.052; dash.vent = 0.685; dash.column = {0.40, 1.165, 0.640}; dash.lean = 0.42;
    PartIn cab; cab.name = "cabin"; cab.kind = Part::Cabin;
    for (int l = 0; l < 2; ++l) {
        Out half;
        lining(half, room, l);
        doorCard(half, room, 0.075, 1.00, 0.655, 1.150, 0.60, l);
        doorCard(half, room, -0.735, 0.005, 0.655, 1.150, -0.10, l);
        SeatLook chair; chair.lean = 0.27; put(half, seat(0.40, 0.42, 0.20, chair, l), {}, {});
        SeatLook bench; bench.wide = 0.30; bench.lean = 0.14; bench.high = 0.27; bench.deep = 0.20; put(half, seat(0.325, 0.43, -0.29, bench, l), {}, {});
        belt(half, {0.755, 1.46, 0.02}, {0.80, 0.66, 0.05}, {0.135, 0.80, -0.10}, l);
        if (l == 0) {
            block(half, MaterialId::Interior, {0.36, 1.690, 0.36}, {0.17, 0.010, 0.075}, 0.008, turnX(0.42), 0, 4);                      // sun visor
            tube(half, MaterialId::Interior, {{0.640, 1.705, 0.30}, {0.610, 1.675, 0.27}, {0.610, 1.675, 0.11}, {0.640, 1.705, 0.08}}, 0.010, 8);   // handle to hold on
            block(half, MaterialId::PlasticBlack, {0.42, 0.602, 0.55}, {0.23, 0.008, 0.28}, 0.006);                                       // mat
        }
        mirror(half);
        dashBoard(half, room, dash, l);
        console(half, {0, 0.59, 0.80}, 1.05, 0.20, l);
        mirrorInside(half, {0, 1.600, 0.44}, 0.12, l);
        if (l == 0) block(half, MaterialId::PaintWhite, {0, 1.752, 0.02}, {0.05, 0.008, 0.035}, 0.006);                                    // light in the roof
        cab.lods.push_back(half); cab.errors.push_back(l ? 0.012 : 0.002);
    }
    std::vector<PartIn> more{std::move(cab)}; needles(more, dash);
    WheelLook look; look.radius = 0.42; look.width = 0.28; look.rim = 0.235; look.spokes = 6; look.offRoad = true; look.disc = 0.165;
    const std::vector<V> hubs{{kTrack, kHubY, kFrontZ}, {-kTrack, kHubY, kFrontZ}, {kTrack, kHubY, kRearZ}, {-kTrack, kHubY, kRearZ}};
    Model r = assemble("pickup", std::move(body), look, hubs, err, dash.column, dash.lean, std::move(more));
    {   // for the physics: front with bonnet, cab, and the bed as floor, two sides, tailgate
        std::vector<V> low, cab;
        const Mesh a = net(F, {-1.08, 0.42, -2.66}, {1.08, 1.88, 2.62}, 0.06);
        for (V p : a.p) { p.y = std::max(p.y, 0.50); if (p.z > -0.87 && p.y < 1.21) low.push_back(p); if (p.y > 1.14 && p.z > -0.90 && p.z < 1.25 && p.x > -0.93 && p.x < 0.93) cab.push_back(p); }
        r.hulls = {fit(low, 64), fit(cab, 48)};
        auto box = [&](V lo, V hi) { std::vector<V> c; for (int i = 0; i < 8; ++i) c.push_back({i & 1 ? hi.x : lo.x, i & 2 ? hi.y : lo.y, i & 4 ? hi.z : lo.z}); r.hulls.push_back(hullOf(c)); };
        box({-0.92, 0.50, -2.57}, {0.92, 0.67, -0.85});
        box({0.79, 0.67, -2.57}, {0.93, 1.165, -0.85}); box({-0.93, 0.67, -2.57}, {-0.79, 1.165, -0.85});
        box({-0.79, 0.67, -2.57}, {0.79, 1.165, -2.51});
        box({-0.79, 0.67, -0.92}, {0.79, 1.165, -0.85});      // the front wall of the bed: without it water runs into the cab
        for (double z : {kFrontZ, kRearZ}) for (double s : {1.0, -1.0}) for (int i = 0; i < 4; ++i) {   // the flares around the wheels
            std::vector<V> c; for (double a : {lerp(0.12, kPi - 0.12, i / 4.0), lerp(0.12, kPi - 0.12, (i + 1) / 4.0)}) for (double rr : {kArch + 0.02, kFlare + 0.008}) for (double x : {0.90, 0.985}) c.push_back({s * x, std::max(0.56, kHubY + rr * det::sin(a)), z + rr * det::cos(a)});
            r.hulls.push_back(hullOf(c));
        }
        for (double s : {1.0, -1.0}) box({s > 0 ? 0.41 : -0.47, 0.57, 2.45}, {s > 0 ? 0.47 : -0.41, 0.67, 2.575});    // the hooks for towing
        for (double q : {1.0, -1.0}) box({q > 0 ? 0.57 : -0.79, 0.67, kRearZ - 0.55}, {q > 0 ? 0.79 : -0.57, 1.07, kRearZ + 0.55});
    }
    r.paint[0] = 0.030f; r.paint[1] = 0.125f; r.paint[2] = 0.135f;
    return r;
}

}  // namespace models
