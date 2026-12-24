// The sports coupe. An own design around the arcade car of the physics: wheels at x 0.82, z 1.35, radius 0.34,
// 4.2 m long, 1.35 m high.
#include "parts.h"

namespace models {
using namespace kit;

namespace {

constexpr double kWheelZ = 1.35, kWheelY = 0.34, kArch = 0.385;

struct Shape {
    // half width at shoulder height; how much narrower at a height; bonnet and tail in the middle; crest over the wheels
    Curve wide{{-2.15, 0.850}, {-1.90, 0.900}, {-1.35, 0.938}, {-0.80, 0.905}, {-0.10, 0.872}, {0.60, 0.878}, {1.35, 0.928}, {1.80, 0.890}, {2.15, 0.80}};
    Curve tuck{{0.10, 0.085}, {0.18, 0.050}, {0.28, 0.026}, {0.42, 0.012}, {0.56, 0.002}, {0.70, 0.000}, {0.90, 0.004}, {1.05, 0.01}};
    Curve line{{2.15, 0.640}, {1.35, 0.712}, {0.60, 0.738}, {-0.30, 0.752}, {-1.35, 0.790}, {-2.15, 0.812}};     // height of the shoulder line
    Curve deck{{2.20, 0.555}, {2.00, 0.635}, {1.70, 0.712}, {1.30, 0.778}, {0.95, 0.822}, {0.40, 0.850}, {-0.50, 0.872}, {-1.30, 0.895}, {-1.75, 0.915}, {-2.00, 0.935}, {-2.20, 0.957}};
    Curve crest{{2.20, 0.000}, {1.90, 0.034}, {1.35, 0.100}, {0.90, 0.062}, {0.40, 0.030}, {-0.40, 0.022}, {-0.90, 0.042}, {-1.35, 0.052}, {-1.80, 0.016}, {-2.20, 0.0}};
    Curve roof{{1.30, 0.700}, {0.98, 0.855}, {0.60, 1.045}, {0.32, 1.182}, {0.10, 1.266}, {-0.12, 1.312}, {-0.38, 1.330}, {-0.72, 1.302}, {-1.08, 1.215}, {-1.45, 1.082}, {-1.80, 0.945}, {-2.05, 0.850}};
    Curve belt{{1.30, 0.60}, {0.90, 0.700}, {0.50, 0.738}, {0.00, 0.755}, {-0.50, 0.745}, {-1.00, 0.695}, {-1.50, 0.600}, {-1.90, 0.510}, {-2.10, 0.46}};
    Curve nose{{0.10, -0.075}, {0.20, -0.012}, {0.28, 0.000}, {0.42, -0.006}, {0.55, -0.030}, {0.66, -0.075}, {0.80, -0.15}};
    Curve tail{{0.10, 0.20}, {0.22, 0.110}, {0.34, 0.030}, {0.44, 0.000}, {0.56, 0.016}, {0.68, 0.062}, {0.80, 0.066}, {0.93, 0.030}, {1.05, 0.0}};

    double lower(V p, double* tailEdge = nullptr) const {
        const double x = std::fabs(p.x), y = p.y, z = p.z;
        // sides, with a hollow in the doors that dies out before the wheels, and lips around the arches
        const double doors = step(-1.02, -0.55, z) * (1 - step(0.45, 0.98, z));
        double w = wide(z) - tuck(y) - 0.030 * doors * bell(y - (0.43 + 0.05 * (0.3 - z)), 0.115) + 0.010 * doors * bell(y - 0.215, 0.05);
        for (double c : {kWheelZ, -kWheelZ}) { const double d = std::hypot(z - c, y - kWheelY); w += 0.016 * bell(std::max(d - 0.40, 0.0), 0.075) * step(0.2, 0.32, y); }
        const double flank = x - w, lean = (x - w + 0.44 * (y - line(z))) * 0.915;      // above the shoulder line the side leans in
        const double side = smax(flank, lean, 0.022) / std::sqrt(1 + sq(wide.slope(z)));
        // bonnet and tail deck: falls to the sides, rises to a crest over each wheel
        const double b = deck.slope(z), front = step(0.2, 1.2, z);
        const double top = y - (deck(z) - (0.035 + 0.030 * front) * sq(x / 0.8) + crest(z) * bell(x - 0.715, 0.17) + 0.010 * front * bell(x, 0.24));
        const double up = top / std::sqrt(1 + b * b);
        const double u = x / 0.9;
        const double fore = (z - (2.105 + nose(y) - 0.20 * u * u - 0.10 * u * u * u * u)) * 0.93;
        const double back = ((-2.095 + tail(y) + 0.10 * u * u + 0.05 * u * u * u * u) - z) * 0.97;
        const double floor = 0.165 + 0.02 * step(1.75, 2.1, z) + 0.05 * step(1.6, 2.1, -z) - y;
        if (tailEdge) *tailEdge = up - back;
        double f = smax(side, fore, 0.30);
        f = smax(f, back, 0.16);
        f = smax(f, up, 0.075 + 0.06 * step(1.2, 2.0, z) - 0.03 * step(1.6, 2.0, -z));
        return smax(f, floor, 0.05);
    }
    double upper(V p) const {
        const double x = std::fabs(p.x), y = p.y, z = p.z;
        const double front = step(-0.35, 0.55, z), rear = step(0.35, 1.3, -z);
        const double s = z + 0.26 * x * x * front - 0.30 * x * x * rear;
        const double top = (y - roof(s) + 0.13 * x * x) / std::sqrt(1 + sq(roof.slope(s)));
        const double h = y - 0.88;
        const double side = (x - (belt(z) - 0.40 * h - 0.30 * std::max(h, 0.0) * h)) / 1.10;
        return smax(std::max({top, 0.70 - y, -2.0 - z}), side, 0.085);     // only what stands on the lower body
    }
    double operator()(V p) const {
        const double z = p.z;
        return smin(lower(p), upper(p), 0.035 + 0.115 * step(0.55, 1.35, -z) + 0.02 * step(0.7, 1.0, z));
    }
};

enum Label { kPaint, kGlassSide, kGlassFront, kGlassRear, kTrim, kGapA, kGapB, kGrille, kLamp, kTail, kLowerBlack, kFloor, kHole, kCowl, kVent, kPlate, kRoofBlack, kTailLit };

// Things on both sides, x > 0 only
void details(Out& o, const Field& F, int l) {
    const bool fine = l == 0;
    // the bars of the lower grille follow the nose
    auto nose = [&](double x, double y, double deep) { V p = reach(F, {x, y, 2.4}, {0, 0, -1}); p.z -= deep; return p; };
    if (fine) {
        for (double y : {0.275, 0.322, 0.369}) {
            std::vector<V> l1; const double w = 0.50 - (y - 0.225) * 0.41;
            for (int i = 0; i <= 5; ++i) l1.push_back(nose(w * i / 5, y, 0.030));
            tube(o, MaterialId::PaintDark, l1, 0.0075, 6, false);
        }
        std::vector<V> l2; for (int i = 0; i <= 3; ++i) l2.push_back(nose(0.62 + 0.075 * i, 0.330 + 0.008 * i, 0.028));
        tube(o, MaterialId::PaintDark, l2, 0.0075, 6, false);
        // lamps: two projectors in rings, and the strip of the daylight lamp
        const double at[2][2] = {{0.575, 0.592}, {0.700, 0.632}};
        for (const auto& q : at) {
            const V c = nose(q[0], q[1], 0.050); const M3 look = turnY(0.18) * turnY(-kPi / 2);
            Out p;
            turnedX(p, MaterialId::Chrome, {{0.0275, 0.016, true}, {0.0265, 0.022}, {0.0235, 0.018, true}, {0.0225, 0.004, true}}, 14);
            turnedX(p, MaterialId::LampHead, {{0.0225, 0.004}, {0.017, 0.014}, {0.009, 0.0185}, {0.0, 0.020}}, 14);
            turnedX(p, MaterialId::PlasticBlack, {{0.0300, -0.02, true}, {0.0275, 0.016, true}}, 14);
            put(o, p, look, c);
        }
        std::vector<V> strip;
        for (int i = 0; i <= 8; ++i) { const double t = i / 8.0, x = lerp(0.435, 0.815, t); strip.push_back(nose(x, lerp(0.561, 0.632, t) + 0.012 - 0.016 * std::sin(kPi * t) * 0.6, 0.016)); }
        tube(o, MaterialId::LampHead, strip, 0.0052, 5);
    }
    // mirrors
    {
        const Field f = [](V p) {
            const V q = turnY(0.10) * (p - V{0.897, 0.947, 0.640});
            const double shell = smax((std::sqrt(sq(q.x / 0.092) + sq(q.y / 0.056) + sq((q.z + 0.03) / 0.095)) - 1) * 0.052, -(q.z + 0.030), 0.008);
            const double arm = capsuleField(p, {0.785, 0.868, 0.690}, {0.880, 0.920, 0.655}, 0.014);
            return smin(shell, arm, 0.03);
        };
        Mesh m = net(f, {0.74, 0.83, 0.54}, {1.02, 1.03, 0.78}, fine ? 0.011 : 0.024);
        const Field glass = [](V p) { const V q = turnY(0.10) * (p - V{0.897, 0.947, 0.640}); return std::sqrt(sq(q.x / 0.080) + sq(q.y / 0.045)) - 1; };
        if (fine) cut(m, f, glass, [](V p) { return p.z < 0.625; });
        relabel(m, [&](V p, int) { const V n = gradient(f, p); return n.z < -0.8 && glass(p) < 0 ? 1 : p.y < 0.905 ? 2 : 0; });
        thin(m, fine ? 0.0012 : 0.005, &f, 0.2);
        put(o, take(m, [](int k) { return k == 0; }), MaterialId::Paint, f);
        put(o, take(m, [](int k) { return k == 1; }), MaterialId::Chrome, f);
        put(o, take(m, [](int k) { return k == 2; }), MaterialId::PlasticBlack, f);
    }
    if (!fine) return;
    // door handle: a slim bar over a dark slot
    {
        const V c = reach(F, {1.2, 0.690, -0.33}, {-1, 0, 0}); const V n = unit(gradient(F, c));
        const M3 r{n, unit(cross({0, 0, 1}, n)), {0, 0, 1}};
        block(o, MaterialId::GapDark, c + n * 0.0005, {0.002, 0.0125, 0.092}, 0, r);
        const Field f = [&](V p) { const V q = p - (c + n * 0.011); return boxField({dot(q, r.x), dot(q, r.y), dot(q, r.z)}, {0.0065, 0.0095, 0.086}, 0.006); };
        Mesh m = net(f, c - V{0.03, 0.03, 0.1}, c + V{0.04, 0.03, 0.1}, 0.0055);
        thin(m, 0.0012, &f, 0.2); put(o, m, MaterialId::Paint, f);
    }
    // exhaust
    for (double x : {0.385, 0.485}) {
        const V c = reach(F, {x, 0.292, -2.5}, {0, 0, 1});
        Out p;
        turnedX(p, MaterialId::Chrome, {{0.041, -0.12, true}, {0.041, 0.030}, {0.038, 0.034}, {0.035, 0.030, true}, {0.034, -0.02, true}}, 16);
        turnedX(p, MaterialId::GapDark, {{0.034, -0.02, true}, {0.0, -0.03, true}}, 16);
        put(o, p, turnY(kPi / 2), c);
    }
    // fins of the diffuser
    for (double x : {0.09, 0.265}) {
        Mesh m; const double w = 0.006;
        const V a = reach(F, {x, 0.36, -2.5}, {0, 0, 1}), b = reach(F, {x, 0.24, -2.5}, {0, 0, 1});
        const V q[5] = {a, a + V{0, -0.03, -0.012}, {x, 0.205, b.z - 0.030}, {x, 0.175, b.z + 0.10}, {x, 0.200, b.z + 0.22}};
        int v[2][5]; for (int s = 0; s < 2; ++s) for (int i = 0; i < 5; ++i) v[s][i] = m.add(q[i] + V{s ? w : -w, 0, 0});
        for (int i = 0; i < 3; ++i) { m.tri(v[1][0], v[1][i + 2], v[1][i + 1]); m.tri(v[0][0], v[0][i + 1], v[0][i + 2]); }
        for (int i = 0; i < 4; ++i) m.quad(v[0][i], v[1][i], v[1][i + 1], v[0][i + 1]);
        put(o, m, MaterialId::PlasticBlack, 0.3);
    }
}

// Things that are not the same on both sides, or stand in the middle
void single(Out& o, const Field& F, int l) {
    // number plate
    const V c = reach(F, {0, 0.545, -2.5}, {0, 0, 1}); const V n = unit(gradient(F, c));
    const M3 r{{1, 0, 0}, unit(cross(n, {1, 0, 0})), n};
    block(o, MaterialId::Plate, c - n * 0.012, {0.258, 0.055, 0.005}, l ? 0 : 0.002, r);
    if (l) return;
    // badge: a ring with a bar
    const V b = reach(F, {0, 0.545, 2.5}, {0, 0, -1}); const V nb = unit(gradient(F, b));
    Out p; turnedX(p, MaterialId::Chrome, {{0.034, 0.0, true}, {0.033, 0.005}, {0.029, 0.0055}, {0.0275, 0.002, true}}, 20);
    turnedX(p, MaterialId::PaintDark, {{0.028, 0.002, true}, {0.0, 0.003, true}}, 20);
    put(o, p, M3{nb, unit(cross(nb, {1, 0, 0})), {-1, 0, 0}}, b);
    // wipers lie on the glass
    for (int i = 0; i < 2; ++i) {
        const double x0 = i ? -0.06 : 0.52, x1 = i ? -0.56 : 0.02;
        auto on = [&](double x, double z, double off) { V q = reach(F, {x, 1.5, z}, {0, -1, 0}); return q + unit(gradient(F, q)) * off; };
        const V pivot = on(x0, 0.965 - 0.2 * x0 * x0, 0.006), end = on(x1, 0.88 - 0.2 * x1 * x1, 0.016), mid = on(lerp(x0, x1, 0.55), 0.925 - 0.1 * x0 * x0, 0.022);
        tube(o, MaterialId::PlasticBlack, {pivot, mid, end}, 0.0055, 5);
        std::vector<V> blade; for (int k = 0; k <= 5; ++k) { const double t = lerp(0.12, 1.06, k / 5.0), x = lerp(x0, x1, t); blade.push_back(on(x, lerp(0.915, 0.875, t) - 0.24 * x * x, 0.006)); }
        tube(o, MaterialId::GapDark, blade, 0.005, 4);
    }
}

// What one sees through the glass
void cabin(Out& o, const Shape& shape, const Field& F, const Outline& windows, const Outline& screenF, const Outline& screenR) {
    (void)shape;
    Out h;
    // walls, floor and roof: the body from inside
    const Field inner = [&](V p) {
        const double floor = 0.235 + 0.56 * step(0.80, 1.02, -p.z);
        double f = smax(F(p) + 0.030, floor - p.y, 0.04);
        f = smax(f, p.z - 0.93, 0.04);
        return smax(f, -1.80 - p.z, 0.04);
    };
    Mesh m = net(inner, {0, 0.18, -1.9}, {0.95, 1.36, 1.02}, 0.045, true);
    auto side = [&](V p) { return p.x > 0.40 && p.y > 0.86 && std::fabs(p.z) < 1.4; };
    const Field dlo = [&](V p) { return windows(p.z, p.y) + 0.012; }, wf = [&](V p) { return screenF(p.x, p.y) + 0.012; }, wr = [&](V p) { return screenR(p.x, p.z) + 0.012; };
    auto front = [&](V p) { return p.z > -0.1 && p.y > 0.82; };
    auto rear = [&](V p) { return p.z < -0.8 && p.y > 0.86 && p.x < 0.55; };
    cut(m, inner, dlo, side); cut(m, inner, wf, front); cut(m, inner, wr, rear);
    relabel(m, [&](V p, int) { const V n = unit(gradient(inner, p)); return (side(p) && n.x > 0.5 && dlo(p) < 0) || (front(p) && n.z > 0.2 && wf(p) < 0) || (rear(p) && n.y > 0.3 && wr(p) < 0) ? 9 : p.y > 0.90 ? 1 : p.y < 0.62 || n.y < -0.5 ? 2 : 3; });
    drop(m, [](int k) { return k == 9; });
    thin(m, 0.010, &inner, 0.8);
    flip(m);
    put(h, take(m, [](int k) { return k == 1; }), MaterialId::Interior, inner, boxUv(3));
    put(h, take(m, [](int k) { return k != 1; }), MaterialId::InteriorDark, inner, boxUv(3));
    // dash board with a hood in front of the driver, console and tunnel
    const Field dash = [&](V p) {
        const double top = p.y - (0.845 - 0.06 * step(0.0, 0.30, 0.95 - p.z) * 0.5);
        double f = smax(smax(top, 0.50 - p.z + 0.35 * std::max(0.0, 0.75 - p.y), 0.05), 0.52 - p.y, 0.04);
        f = smax(f, F(p) + 0.028, 0.01);
        const double tunnel = boxField(p - V{0, 0.33, 0.05}, {0.105, 0.17, 0.62}, 0.03), stack = boxField(turnX(-0.5) * (p - V{0, 0.60, 0.52}), {0.115, 0.05, 0.22}, 0.025);
        return smin(f, std::min(tunnel, stack), 0.03);
    };
    Mesh d = net(dash, {0, 0.2, -0.65}, {0.92, 0.95, 1.0}, 0.032, true);
    relabel(d, [&](V p, int) { return p.z > 0.93 || p.y < 0.24 || F(p) > -0.034 ? 9 : 0; });
    drop(d, [](int k) { return k == 9; });
    thin(d, 0.008, &dash, 0.6);
    put(h, d, MaterialId::InteriorDark, dash, boxUv(3));
    // a seat
    const Field seat = [](V p0) {
        const V p{std::fabs(p0.x - 0.355), p0.y, p0.z};
        const double cushion = boxField(turnX(-0.16) * (p - V{0, 0.385, -0.12}), {0.235, 0.085, 0.27}, 0.055);
        const V b = turnX(0.36) * (p - V{0, 0.70, -0.49});
        double back = boxField(b, {0.225 - 0.10 * step(0.1, 0.36, b.y), 0.33, 0.065}, 0.05);
        const double wing = capsuleField(b, {0.205, -0.22, 0.045}, {0.190, 0.14, 0.055}, 0.045), wing2 = capsuleField(p, {0.215, 0.435, -0.30}, {0.215, 0.445, 0.08}, 0.048);
        back = smin(back, wing, 0.05);
        const double head = boxField(b - V{0, 0.375, 0.012}, {0.115, 0.085, 0.045}, 0.04);
        return smin(smin(smin(cushion, wing2, 0.05), back, 0.03), head, 0.04);
    };
    Mesh s = net(seat, {0.05, 0.24, -0.85}, {0.68, 1.16, 0.22}, 0.026);
    relabel(s, [](V p, int) { return std::fabs(p.x - 0.355) < 0.135 ? 1 : 0; });
    thin(s, 0.009, &seat, 0.4);
    put(h, take(s, [](int k) { return k == 1; }), MaterialId::Leather, seat, boxUv(4));
    put(h, take(s, [](int k) { return k == 0; }), MaterialId::InteriorDark, seat, boxUv(4));
    mirror(h);
    // the hood over the dials, middle mirror
    const Field hood = [](V p) { return boxField(turnX(0.25) * (p - V{0.355, 0.852, 0.60}), {0.155, 0.030, 0.085}, 0.028); };
    Mesh q = net(hood, {0.15, 0.78, 0.46}, {0.56, 0.93, 0.74}, 0.022); thin(q, 0.003, &hood); put(h, q, MaterialId::InteriorDark, hood, boxUv(3));
    block(h, MaterialId::InteriorDark, {0, 1.165, 0.24}, {0.105, 0.028, 0.012}, 0.006, turnX(0.15));
    block(h, MaterialId::GlassTint, {0, 0.742, 0.463}, {0.10, 0.055, 0.004}, 0, turnX(0.12));    // screen
    put(o, h, {}, {});
}

Out steeringWheel() {   // turns about Z
    Out o;
    std::vector<Turned> ring; for (int i = 0; i <= 8; ++i) { const double t = 2 * kPi * i / 8; ring.push_back({0.170 + 0.0155 * std::cos(t), 0.0155 * std::sin(t)}); }
    std::reverse(ring.begin(), ring.end()); for (Turned& t : ring) t.a = -t.a; std::reverse(ring.begin(), ring.end());
    Out r; turnedX(r, MaterialId::InteriorDark, ring, 24, 4);
    put(o, r, turnY(-kPi / 2), {});
    block(o, MaterialId::InteriorDark, {0, -0.005, 0.012}, {0.058, 0.045, 0.018}, 0.012);
    for (int i = -1; i <= 1; i += 2) block(o, MaterialId::RimDark, {0.108 * i, 0.0, 0.006}, {0.055, 0.014, 0.006}, 0.004);
    block(o, MaterialId::RimDark, {0, -0.105, 0.006}, {0.014, 0.055, 0.006}, 0.004);
    return o;
}

}  // namespace

Model makeCoupe() {
    const Shape shape;
    const Field F = [&shape](V p) { return shape(p); };
    PartIn body; body.name = "body";
    const double cell[3] = {0.024, 0.045, 0.075}, err[3] = {0.0014, 0.005, 0.022};

    const Outline windows({{0.640, 0.912, 0.02}, {0.055, 1.212, 0.20}, {-0.40, 1.262, 0.5}, {-0.92, 1.165, 0.35}, {-1.30, 0.985, 0.03}, {-1.05, 0.935, 0.12}, {-0.2, 0.915, 0.5}});
    const Outline screenF({{-0.690, 0.862, 0.05}, {0, 0.872, 0}, {0.690, 0.862, 0.05}, {0.500, 1.225, 0.07}, {0, 1.262, 0}, {-0.500, 1.225, 0.07}});          // x, y
    const Outline screenR({{-0.50, -1.70, 0.08}, {0, -1.735, 0}, {0.50, -1.70, 0.08}, {0.49, -1.0, 0.10}, {0, -0.93, 0}, {-0.49, -1.0, 0.10}});               // x, z
    const Outline lamp({{0.40, 0.548, 0.012}, {0.56, 0.560, 0.05}, {0.845, 0.628, 0.012}, {0.862, 0.704, 0.012}, {0.62, 0.642, 0.10}, {0.42, 0.590, 0.012}});    // x, y
    const Outline mouth({{-0.52, 0.225, 0.03}, {0.52, 0.225, 0.03}, {0.44, 0.420, 0.04}, {-0.44, 0.420, 0.04}});
    const Outline vent({{0.60, 0.235, 0.025}, {0.805, 0.250, 0.03}, {0.825, 0.425, 0.03}, {0.67, 0.385, 0.03}});
    const Outline tail({{-0.95, 0.700, 0.02}, {-0.5, 0.715, 0.1}, {0.5, 0.715, 0.1}, {0.95, 0.700, 0.02}, {0.95, 0.790, 0.03}, {0.55, 0.795, 0.08}, {0.36, 0.752, 0.1}, {-0.36, 0.752, 0.1}, {-0.55, 0.795, 0.08}, {-0.95, 0.790, 0.03}});
    const Outline plate({{-0.29, 0.47, 0.02}, {0.29, 0.47, 0.02}, {0.29, 0.62, 0.02}, {-0.29, 0.62, 0.02}});
    const Outline door({{0.62, 0.262, 0.06}, {0.70, 0.60, 0.4}, {0.66, 1.3, 0}, {-0.60, 1.3, 0}, {-0.60, 0.80, 0.25}, {-0.46, 0.262, 0.10}});   // z, y
    const Outline bonnet({{-0.62, 0.88, 0.0}, {0.62, 0.88, 0.0}, {0.60, 1.4, 0.8}, {0.46, 1.955, 0.10}, {-0.46, 1.955, 0.10}, {-0.585, 1.4, 0.8}});         // x, z
    const Outline boot({{-0.60, 0.655, 0.05}, {0.60, 0.655, 0.05}, {0.60, 1.4, 0}, {-0.60, 1.4, 0}});                                                      // x, y

    for (int l = 0; l < 3; ++l) {
        const bool fine = l == 0;
        Out half;
        Mesh m = net(F, {0, 0.10, -2.2}, {1.02, 1.40, 2.2}, cell[l], true);
        const double sideX = 0.42;
        auto isSide = [&](V p) { return p.x > sideX && p.z > -1.75 && p.z < 1.72; };
        const Field arch = [](V p) { return std::hypot(p.z - std::copysign(kWheelZ, p.z), p.y - kWheelY) - kArch; };
        const Field well = [](V p) { return p.x - 0.56; };
        auto line = [&](const Field& g, const std::function<bool(V)>& where, const std::function<int(V, int)>& name) { cut(m, F, g, where); relabel(m, name); };

        // wheel openings
        cut(m, F, arch, [](V p) { return p.x > 0.5 && p.y < 0.8; });
        cut(m, F, well, [&](V p) { return arch(p) < 0.03 && p.y < 0.35; });
        relabel(m, [&](V p, int k) { return p.x > 0.56 && arch(p) < 0 && p.y < 0.80 ? int(kHole) : k; });
        // black below: floor, sills, splitter, diffuser
        const Field low = [](V p) { return p.y - (0.235 + 0.0 * p.z); };
        line(low, [](V p) { return p.y < 0.3; }, [&](V p, int k) { return k == kPaint && low(p) < 0 ? int(kLowerBlack) : k; });
        relabel(m, [&](V p, int k) { return k == kLowerBlack && gradient(F, p).y < -0.8 ? int(kFloor) : k; });
        const Outline diffuser({{-0.70, 0.1, 0}, {0.70, 0.1, 0}, {0.58, 0.40, 0.05}, {-0.58, 0.40, 0.05}});
        const Field dif = [&](V p) { return diffuser(p.x, p.y); };
        line(dif, [](V p) { return p.z < -1.8 && p.y > 0.2; }, [&](V p, int k) { return p.z < -1.8 && k == kPaint && dif(p) < 0 ? int(kLowerBlack) : k; });
        // glass and the black bands around it
        const Field dlo = [&](V p) { return windows(p.z, p.y); };
        const Field dloIn = [&](V p) { return windows(p.z, p.y) + 0.020; };
        auto onSide = [&](V p) { return p.x > 0.45 && p.y > 0.87 && gradient(F, p).x > 0.30; };
        if (l < 2) { line(dlo, onSide, [&](V p, int k) { return onSide(p) && dlo(p) < 0 ? int(kTrim) : k; });
            line(dloIn, onSide, [&](V p, int k) { return k == kTrim && dloIn(p) < 0 ? int(kGlassSide) : k; });
        } else line(dloIn, onSide, [&](V p, int k) { return onSide(p) && dloIn(p) < 0 ? int(kGlassSide) : k; });
        const Field wsf = [&](V p) { return screenF(p.x, p.y); };
        const Field wsfIn = [&](V p) { return screenF(p.x, p.y) + 0.018; };
        auto onFront = [&](V p) { return p.z > -0.1 && p.z < 1.2 && p.y > 0.82 && gradient(F, p).z > 0.18; };
        if (l < 2) line(wsf, onFront, [&](V p, int k) { return k == kPaint && onFront(p) && wsf(p) < 0 ? int(kTrim) : k; });
        line(wsfIn, onFront, [&](V p, int k) { return (k == kTrim || k == kPaint) && onFront(p) && wsfIn(p) < 0 ? int(kGlassFront) : k; });
        const Field wsr = [&](V p) { return screenR(p.x, p.z); };
        const Field wsrIn = [&](V p) { return screenR(p.x, p.z) + 0.022; };
        auto onRear = [&](V p) { return p.z < -0.8 && p.z > -1.85 && p.y > 0.86 && p.x < 0.6; };
        if (l < 2) line(wsr, onRear, [&](V p, int k) { return k == kPaint && onRear(p) && wsr(p) < 0 ? int(kTrim) : k; });
        line(wsrIn, onRear, [&](V p, int k) { return (k == kTrim || k == kPaint) && onRear(p) && wsrIn(p) < 0 ? int(kGlassRear) : k; });
        // the black panel with the wipers between bonnet and windscreen
        const Field cowl = [](V p) { return -smax(p.z - (0.985 - 0.20 * p.x * p.x), p.x - 0.665, 0.05); };
        if (l < 2) line(cowl, [](V p) { return p.x < 0.72 && p.z > 0.6 && p.z < 1.1 && p.y < 0.92; }, [&](V p, int k) { return k == kPaint && p.z > 0.6 && cowl(p) > 0 && p.y < 0.90 ? int(kCowl) : k; });
        // lamps, grilles, plate
        const Field lampF = [&](V p) { return lamp(p.x, p.y); }, mouthF = [&](V p) { return mouth(p.x, p.y); }, ventF = [&](V p) { return vent(p.x, p.y); };
        auto fore = [](V p) { return p.z > 1.62; };
        auto rear = [](V p) { return p.z < -1.75; };
        line(lampF, fore, [&](V p, int k) { return fore(p) && lampF(p) < 0 ? int(kLamp) : k; });
        line(mouthF, fore, [&](V p, int k) { return fore(p) && mouthF(p) < 0 ? int(kGrille) : k; });
        line(ventF, fore, [&](V p, int k) { return fore(p) && ventF(p) < 0 ? int(kVent) : k; });
        const Field tailF = [&](V p) { return tail(p.x, p.y); }, plateF = [&](V p) { return plate(p.x, p.y); };
        cut(m, F, [](V p) { return p.y - 0.7335; }, [&](V p) { return rear(p) && p.x < 0.45; });
        line(tailF, rear, [&](V p, int k) { return rear(p) && tailF(p) < 0 ? int(kTail) : k; });
        const Field tailIn = [&](V p) { return tail(p.x, p.y) + 0.0135; };
        line(tailIn, rear, [&](V p, int k) { return k == kTail && tailIn(p) < 0 ? int(kTailLit) : k; });
        if (l < 2) line(plateF, rear, [&](V p, int k) { return rear(p) && plateF(p) < 0 ? int(kPlate) : k; });
        // a row of vertices along the shoulder line keeps its highlight straight
        if (l < 2) cut(m, F, [&](V p) { return p.y - shape.line(p.z); }, [&](V p) { return p.x > 0.6 && std::fabs(p.z) < 1.9; });
        if (l < 2) cut(m, F, [&](V p) { double e = 0; shape.lower(p, &e); return e; }, [](V p) { return p.z < -1.95 && p.y > 0.86; });
        // gaps between the panels
        if (fine) {
            const double w = 0.0028;
            auto gap = [&](const Field& g, const std::function<bool(V)>& where) {
                const Field a = [&g, w](V p) { return g(p) - w; }, b = [&g, w](V p) { return g(p) + w; };
                cut(m, F, g, where); cut(m, F, a, where); cut(m, F, b, where);
                relabel(m, [&](V p, int k) { return k == kPaint && where(p) && std::fabs(g(p)) < w ? (g(p) < 0 ? int(kGapA) : int(kGapB)) : k; });
            };
            gap([&](V p) { return door(p.z, p.y); }, [&](V p) { return isSide(p) && p.y > 0.24 && p.y < 1.0 && dlo(p) > -0.004; });
            gap([&](V p) { return bonnet(p.x, p.z); }, [&](V p) { return p.z > 0.9 && p.y > 0.55 && p.x < 0.66 && gradient(F, p).y > 0.35; });
            gap([&](V p) { return boot(p.x, p.y); }, [&](V p) { return p.z < -1.55 && gradient(F, p).x < 0.62; });
            gap([](V p) { return p.y - 0.615 - 0.12 * (p.z - 1.74); }, [&](V p) { return p.x > 0.7 && p.z > 1.6 && lampF(p) > 0; });
            gap([](V p) { return p.y - 0.62; }, [&](V p) { return p.x > 0.62 && p.z < -1.5; });
        }
        drop(m, [](int k) { return k == kHole; });
        thin(m, err[l], &F, fine ? 0.30 : 0.6, 0, fine ? 0.0011 : err[l]);

        // sort into materials
        auto one = [&](std::initializer_list<int> ks) { return take(m, [&](int k) { for (int q : ks) if (q == k) return true; return false; }); };
        const Uv skin = [](V p, V) -> std::array<double, 2> { return {p.z * 2, (p.y - p.x) * 2}; };
        const Uv ahead = [](V p, V) -> std::array<double, 2> { return {p.x * 12, p.y * 12}; };
        put(half, one({kPaint}), MaterialId::Paint, F, skin);
        put(half, one({kLowerBlack, kCowl}), MaterialId::PlasticBlack, F, skin);
        put(half, one({kFloor}), MaterialId::Underbody, F, skin);
        put(half, one({kTrim, kRoofBlack}), MaterialId::PaintDark, F, skin);
        if (fine) {   // the middle line of a gap goes in: a groove
            Mesh g = one({kGapA, kGapB});
            std::vector<int> a(g.p.size(), 0);
            for (const Tri& t : g.t) for (int v : t.v) a[size_t(v)] |= t.label == kGapA ? 1 : 2;
            for (size_t i = 0; i < g.p.size(); ++i) if (a[i] == 3) g.p[i] = g.p[i] - unit(gradient(F, g.p[i])) * 0.007;
            put(half, g, MaterialId::GapDark, 0.6);
        }
        // panes sit a little deeper than the bands around them
        auto inset = [&](int label, double deep, MaterialId mat, MaterialId wall) {
            Mesh g = one({label}), side;
            const Field in = [&, deep](V p) { return F(p) + deep; };
            sink(g, [&](V p) { return project(in, p - unit(gradient(F, p)) * deep); }, fine ? &side : nullptr);
            put(half, g, mat, F, skin); put(half, side, wall, 0.5);
        };
        const MaterialId pane = fine ? MaterialId::Glass : MaterialId::GlassTint;
        inset(kGlassSide, fine ? 0.006 : 0, pane, MaterialId::PaintDark);
        inset(kGlassFront, fine ? 0.003 : 0, pane, MaterialId::PaintDark);
        inset(kGlassRear, fine ? 0.003 : 0, pane, MaterialId::PaintDark);
        put(half, one({kTail}), MaterialId::LampRed, F, skin);
        put(half, one({kTailLit}), MaterialId::LampBrake, F, skin);
        // openings: walls that go in, and a back
        auto hollow = [&](int label, V go, double shrink, V mid, MaterialId back, MaterialId wall) {
            Mesh g = one({label}), side;
            sink(g, [&](V p) { V q = p + go; q.x = p.x == 0 ? 0 : lerp(q.x, mid.x, shrink); q.y = lerp(q.y, mid.y, shrink); return q; }, &side);
            put(half, side, wall, 0.7, ahead); put(half, g, back, 1.2, ahead);
        };
        if (l < 2) {
            hollow(kGrille, {0, 0, -0.085}, 0.10, {0, 0.32, 0}, MaterialId::Mesh, MaterialId::PlasticBlack);
            hollow(kVent, {-0.02, 0, -0.075}, 0.12, {0.73, 0.33, 0}, MaterialId::Mesh, MaterialId::PlasticBlack);
            hollow(kPlate, {0, 0, 0.022}, 0, {0, 0.545, 0}, MaterialId::PlasticBlack, MaterialId::PaintDark);
            if (fine) put(half, one({kLamp}), MaterialId::LampGlass, F, skin);
            hollow(kLamp, {-0.028, -0.004, -0.075}, 0.12, {0.64, 0.62, 0}, fine ? MaterialId::PaintDark : MaterialId::LampHead, MaterialId::PaintDark);
        } else {
            put(half, one({kGrille, kVent}), MaterialId::PlasticBlack, F, skin);
            put(half, one({kLamp}), MaterialId::LampHead, F, skin);
        }

        // edge of the wheel openings and the wells behind them
        const int bow = l == 0 ? 22 : l == 1 ? 12 : 6;
        if (l < 2) {
            Mesh lip;
            for (const auto& r : rims(m)) for (size_t i = 1; i < r.size(); ++i) {
                const V a = m.p[size_t(r[i - 1])], b = m.p[size_t(r[i])];
                if (std::fabs(arch(a)) > 0.004 || std::fabs(arch(b)) > 0.004 || a.x < 0.6 || b.x < 0.6 || a.y < 0.18) continue;
                const V in{-0.028, 0, 0};
                lip.quad(lip.add(a), lip.add(b), lip.add(b + in), lip.add(a + in));
            }
            put(half, lip, MaterialId::PlasticBlack, 0.8);
        }
        for (double c : {kWheelZ, -kWheelZ}) {
            Mesh w; std::vector<std::array<int, 4>> ring;
            const double from = -0.47, to = kPi + 0.47;
            for (int i = 0; i <= bow; ++i) {
                const double t = lerp(from, to, double(i) / bow), rr = 0.392, up = std::sin(t);
                const V q{0, kWheelY + rr * up * (up > 0 ? 1.15 : 1), c + rr * std::cos(t)};
                const double in = 0.385 / rr; const V hit = reach(F, {1.05, kWheelY + (q.y - kWheelY) / (up > 0 ? 1.15 : 1) * in, c + (q.z - c) * in}, {-1, 0, 0}, 0.5);
                const double out = std::min(hit.x, 0.95) - 0.024;
                double yo = q.y, yi = q.y;       // under the skin
                if (q.y > 0.6) for (int k = 0; k < 40; ++k) { if (F({out, yo, q.z}) > -0.018) yo -= 0.004; if (F({0.55, yi, q.z}) > -0.018) yi -= 0.004; }
                const V edge{out, kWheelY + 0.385 * up, c + 0.385 * std::cos(t)};
                ring.push_back({w.add({out, yo, q.z}), w.add({0.55, yi, q.z}), w.add({0.55, std::min(q.y, 0.34), c}), w.add(edge)});
            }
            for (int i = 0; i < bow; ++i) { const auto &a = ring[size_t(i)], &b = ring[size_t(i + 1)]; w.quad(a[3], a[0], b[0], b[3]); w.quad(a[0], a[1], b[1], b[0]); w.tri(a[1], a[2], b[1]); }
            put(half, w, MaterialId::Underbody, 0.9);
        }

        if (l < 2) details(half, F, l);
        mirror(half);
        if (fine) cabin(half, shape, F, windows, screenF, screenR);
        if (l < 2) single(half, F, l);
        body.lods.push_back(half); body.errors.push_back(err[l]);
    }

    const WheelLook look;
    PartIn w; w.name = "wheel"; w.kind = Part::Wheel;
    PartIn c; c.name = "caliper"; c.kind = Part::Caliper;
    for (int i = 0; i < 4; ++i) for (double q : {i & 1 ? -0.82 : 0.82, 0.34, i < 2 ? kWheelZ : -kWheelZ}) { w.places.push_back(float(q)); c.places.push_back(float(q)); }
    for (int l = 0; l < 3; ++l) { w.lods.push_back(wheel(look, l)); w.errors.push_back(err[l]); }
    c.lods.push_back(caliper(look, 0, true)); c.errors.push_back(0);
    PartIn t; t.name = "steering wheel"; t.kind = Part::SteeringWheel; t.pivot = {0.355, 0.815, 0.415}; t.lods.push_back(steeringWheel()); t.errors.push_back(0);
    Out around;     // the wheels darken the body and the body the wheels
    for (size_t i = 0; i < 4; ++i) { const V at{double(w.places[i * 3]), double(w.places[i * 3 + 1]), double(w.places[i * 3 + 2])}; put(around, w.lods[1], at.x < 0 ? turnY(kPi) : M3{}, at); }
    Occlusion how; how.rays = 40;
    occlude({&body}, how, {{&around, V{}}});
    const V front{double(w.places[0]), double(w.places[1]), double(w.places[2])};
    occlude({&w, &c}, how, {{&body.lods[1], -front}});
    occlude({&t}, how, {{&body.lods[0], V{}}});
    Model r; r.name = "coupe";
    // two convex shapes for the physics: everything below the windows, and the cabin
    {
        std::vector<V> low, high;
        Mesh a = net([&](V p) { return shape.lower(p); }, {-1.02, 0.1, -2.2}, {1.02, 1.1, 2.2}, 0.05), b = net(F, {-1.02, 0.80, -2.0}, {1.02, 1.4, 1.2}, 0.04);
        for (V p : a.p) { p.y = std::max(p.y, 0.19); low.push_back(p); }
        for (const V& p : b.p) if (shape.upper(p) < 0.004) high.push_back(p);
        r.hulls = {fit(low, 48), fit(high, 40)};
    }
    finish(r, {body, w, c, t});
    const double lean = 0.38 / 2;      // the column goes up to the driver
    r.parts.back().turn[0] = float(std::sin(lean)); r.parts.back().turn[3] = float(std::cos(lean));
    return r;
}

}  // namespace models
