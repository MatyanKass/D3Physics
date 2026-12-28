// Two vehicles of another build, own designs: a flatbed lorry with drop sides, and an open buggy with a rear wing.
// Their hulls are thin walls around the hollows (bed, tub), so water can get in there and nowhere else.
#include "cabin.h"
#include "thing.h"

namespace models {
using namespace kit;

namespace {

void aBox(std::vector<Hull>& h, V lo, V hi) { h.push_back(boxHull((lo + hi) * 0.5, (hi - lo) * 0.5)); }
void paintOf(Model& m, float r, float g, float b) { m.paint[0] = r; m.paint[1] = g; m.paint[2] = b; }
void lampUnit(Out& o, V at, double r, MaterialId light, int sides) {      // a round lamp that looks along +z
    Out p;
    turnedX(p, MaterialId::Chrome, {{r * 1.15, -0.05, true}, {r * 1.18, 0.012}, {r, 0.014, true}}, sides);
    if (r > 0.05 && sides > 8) {      // a bowl with a bulb behind glass
        turnedX(p, MaterialId::LampReflector, {{r, 0.012, true}, {r * 0.88, -0.010}, {r * 0.6, -0.028}, {0.0, -0.040}}, sides);
        turnedX(p, light, {{r * 0.30, -0.034, true}, {r * 0.28, -0.008}, {0.0, 0.006}}, sides / 2 + 2);
        turnedX(p, MaterialId::LampGlass, {{r, 0.010}, {r * 0.6, 0.024}, {0.0, 0.029}}, sides);
    } else turnedX(p, light, {{r, 0.006}, {r * 0.75, 0.022}, {0.0, 0.032}}, sides);
    put(o, p, turnY(-kPi / 2), at);
}
void mudFlap(Out& o, V at, double half) { block(o, MaterialId::PlasticBlack, at, {half, 0.17, 0.008}, 0); }
// A bent sheet over a wheel with an edge that is folded down: from angle a0 to a1 around the hub (0 forward, pi/2 up)
void fender(Out& o, MaterialId m, double x0, double x1, double y, double z, double r, double a0, double a1, int steps) {
    const double e = 0.022, lip = 0.028;
    const double at[8][2] = {{x0, -lip}, {x0, -0.006}, {x0 + e * 0.35, 0.007}, {x0 + e, 0.012}, {x1 - e, 0.012}, {x1 - e * 0.35, 0.007}, {x1, -0.006}, {x1, -lip}};     // across: x, above r
    for (int side = 0; side < 2; ++side) {
        Mesh q; std::vector<std::array<int, 8>> g;
        for (int i = 0; i <= steps; ++i) {
            const double t = double(i) / steps, a = lerp(a0, a1, t), out = r - side * 0.004 - 0.012 * sq(sq(2 * t - 1));
            std::array<int, 8> l; for (size_t k = 0; k < 8; ++k) { const double h = out + at[k][1]; l[k] = q.add({at[k][0] + (side ? (k < 4 ? 0.004 : -0.004) : 0), y + h * det::sin(a), z + h * det::cos(a)}); }
            g.push_back(l);
        }
        for (size_t i = 0; i + 1 < g.size(); ++i) for (size_t k = 0; k < 7; ++k) { if (side) q.quad(g[i][k], g[i][k + 1], g[i + 1][k + 1], g[i + 1][k]); else q.quad(g[i][k], g[i + 1][k], g[i + 1][k + 1], g[i][k + 1]); }
        put(o, q, m, 0.8);
    }
}
void underside(Out& o, double y, double zFront, double zRear, double track, int sides) {
    for (double z : {zFront, zRear}) {
        Out a; turnedX(a, MaterialId::Underbody, {{0.05, -track, true}, {0.05, -0.17}, {0.15, -0.07}, {0.15, 0.07}, {0.05, 0.17}, {0.05, track, true}}, sides);
        put(o, a, {}, {0, y, z});
    }
    tube(o, MaterialId::Underbody, {{0, y, zFront}, {0, y + 0.12, 0.2}, {0, y, zRear}}, 0.035, sides / 2 + 2);
}

// ---------------------------------------------------------------- the lorry

constexpr double kLorryFront = 1.80, kLorryRear = -1.55, kLorryHub = 0.46, kLorryTrack = 0.90;

double lorryCab(V p) {
    const double x = std::fabs(p.x), y = p.y, z = p.z;
    const double belt = 1.55;
    const double side = x - (1.06 - 0.10 * sq(std::max(0.0, y - belt) / 0.8) - 0.025 * step(2.3, 2.75, z));
    const double fore = (z - (2.72 - 0.09 * sq(x) - std::max(0.0, y - belt) * 0.30)) * 0.95;
    double f = smax(side, fore, 0.14);
    f = smax(f, 1.02 - z, 0.06);
    f = smax(f, y - (2.45 - 0.05 * sq(x)), 0.17);
    return smax(f, 0.70 - y, 0.05);
}

Model makeLorry() {
    const Field F = lorryCab;
    PartIn body; body.name = "body";
    const double cell[3] = {0.032, 0.062, 0.13}, err[3] = {0.0025, 0.014, 0.055};
    enum { kPaint, kGlass, kTrim, kGapA, kGapB, kGrille, kBlack, kHole };
    const Outline screen({{-0.90, 1.62, 0.07}, {0.90, 1.62, 0.07}, {0.82, 2.22, 0.10}, {-0.82, 2.22, 0.10}});          // x, y
    const Outline window({{1.30, 1.62, 0.06}, {2.34, 1.62, 0.08}, {2.18, 2.20, 0.12}, {1.30, 2.20, 0.08}});           // z, y
    const Outline door({{1.20, 0.82, 0.08}, {2.42, 0.82, 0.05}, {2.45, 1.56, 0.1}, {2.24, 2.30, 0.12}, {1.20, 2.30, 0.08}});
    const Outline grille({{-0.62, 1.02, 0.05}, {0.62, 1.02, 0.05}, {0.66, 1.40, 0.05}, {-0.66, 1.40, 0.05}});
    const Outline rearPane({{-0.55, 1.75, 0.06}, {0.55, 1.75, 0.06}, {0.52, 2.15, 0.06}, {-0.52, 2.15, 0.06}});
    for (int l = 0; l < 3; ++l) {
        const bool fine = l == 0;
        Out half;
        Skin s{net(F, {0, 0.62, 0.95}, {1.14, 2.52, 2.82}, cell[l], true), F, half, l};
        Mesh& m = s.m;
        auto turned = [&](V p) { return unit(gradient(F, p)); };
        const Field open = [](V p) { return det::hypot(p.z - kLorryFront, p.y - kLorryHub) - 0.56; };
        cut(m, F, open, [](V p) { return p.x > 0.6 && p.y < 1.1; });
        cut(m, F, [](V p) { return p.x - 0.66; }, [&](V p) { return open(p) < 0.04 && p.y < 0.75; });
        relabel(m, [&](V p, int k) { return p.x > 0.66 && open(p) < 0 ? int(kHole) : k; });
        s.mark([](V p) { return p.y - 0.98; }, [](V p) { return p.z > 2.3; }, kPaint, kBlack);                 // bumper
        if (l < 2) s.mark([&](V p) { return window(p.z, p.y) - 0.030; }, [&](V p) { return p.x > 0.7 && turned(p).x > 0.6; }, kPaint, kTrim);
        s.mark([&](V p) { return window(p.z, p.y); }, [&](V p) { return p.x > 0.7 && turned(p).x > 0.6; }, l < 2 ? int(kTrim) : int(kPaint), kGlass);
        auto ahead = [&](V p) { return p.z > 2.0 && turned(p).z > 0.5; };
        if (l < 2) s.mark([&](V p) { return screen(p.x, p.y) - 0.030; }, ahead, kPaint, kTrim);
        s.mark([&](V p) { return screen(p.x, p.y); }, ahead, l < 2 ? int(kTrim) : int(kPaint), kGlass);
        s.mark([&](V p) { return rearPane(p.x, p.y); }, [&](V p) { return p.z < 1.3 && turned(p).z < -0.8; }, kPaint, kGlass);
        s.mark([&](V p) { return grille(p.x, p.y); }, ahead, kPaint, kGrille);
        if (fine) {
            s.gap([&](V p) { return door(p.z, p.y); }, [&](V p) { return p.x > 0.75 && p.y > 0.8 && turned(p).x > 0.5; }, kPaint, kGapA, kGapB, 0.004);
            s.gap([](V p) { return p.y - 1.50; }, ahead, kPaint, kGapA, kGapB, 0.004);
        }
        drop(m, [](int k) { return k == kHole; });
        thin(m, fine ? 0.0028 : err[l], &F, fine ? 0.4 : 0.9, 0, fine ? 0.0022 : err[l]);
        s.put({kPaint}, MaterialId::Paint);
        s.put({kBlack}, MaterialId::PlasticBlack);
        s.put({kTrim}, MaterialId::PaintDark);
        if (fine) s.putGaps(kGapA, kGapB);
        s.inset(kGlass, fine ? 0.007 : 0, fine ? MaterialId::Glass : MaterialId::GlassTint, MaterialId::PaintDark);
        if (l < 2) s.hollow(kGrille, {0, 0, -0.055}, 0.03, {0, 1.21, 0}, MaterialId::Mesh, MaterialId::PlasticBlack);
        else s.put({kGrille}, MaterialId::PlasticBlack);
        s.arch(kLorryHub, kLorryFront, 0.56, 0.66, 0.62, -0.2, MaterialId::PlasticBlack);
        if (l < 2) {
            lampUnit(half, {0.80, 0.85, 2.690}, 0.075, MaterialId::LampHead, fine ? 18 : 8);
            block(half, MaterialId::LampAmber, {0.93, 1.16, 2.645}, {0.045, 0.075, 0.015}, fine ? 0.01 : 0, turnY(0.2));
            // mirrors on arms
            tube(half, MaterialId::PaintDark, {{1.03, 1.70, 2.36}, {1.22, 1.72, 2.46}, {1.23, 2.02, 2.46}, {1.00, 2.10, 2.32}}, 0.016, fine ? 8 : 4, false);
            block(half, MaterialId::PlasticBlack, {1.24, 1.86, 2.46}, {0.035, 0.17, 0.085}, fine ? 0.025 : 0);
            if (fine) block(half, MaterialId::Chrome, {1.24, 1.86, 2.372}, {0.027, 0.155, 0.003}, 0);
            block(half, MaterialId::PaintDark, {1.00, 0.63, 1.13}, {0.075, 0.022, 0.13}, fine ? 0.008 : 0);      // step
        }
        if (fine) {
            const V h = reach(F, {1.4, 1.44, 1.40}, {-1, 0, 0});
            block(half, MaterialId::PlasticBlack, h + V{0.006, 0, 0}, {0.012, 0.022, 0.085}, 0.008);
            for (double x : {0.30, -0.28}) {      // wipers
                auto on = [&](double q, double y) { V a = reach(F, {q, y, 3.2}, {0, 0, -1}); return a + V{0, 0, 0.010}; };
                tube(half, MaterialId::GapDark, {on(x + 0.40, 1.60), on(x + 0.20, 1.69), on(x - 0.05, 1.74)}, 0.008, 5);
            }
        }
        mirror(half);
        // ---- the chassis and the bed: not mirrored from here
        const double b = fine ? 0.008 : 0;
        for (double x : {-0.45, 0.45}) block(half, MaterialId::Underbody, {x, 0.74, -0.55}, {0.05, 0.09, 2.35}, 0);
        const double y0 = 1.06, z0 = -2.95, z1 = 0.90, W = 1.12;
        const int boards = l == 0 ? 9 : l == 1 ? 5 : 1; Dice dice(61);
        for (int i = 0; i < boards; ++i) { const double w = 2 * (W - 0.045) / boards, age = dice(), grain = dice() * 5; block(half, age < 0.3 ? MaterialId::WoodDark : MaterialId::Wood, {-(W - 0.045) + w * (i + 0.5), y0 + 0.02, (z0 + z1) / 2}, {w / 2 - (boards > 1 ? 0.005 : 0), 0.02, (z1 - z0) / 2 - 0.04}, fine ? 0.004 : 0, {}, 2, 1.0, grain); }
        block(half, MaterialId::Underbody, {0, y0 - 0.035, (z0 + z1) / 2}, {W - 0.03, 0.035, (z1 - z0) / 2 - 0.02}, 0);
        for (double s2 : {-1.0, 1.0}) {   // drop sides: three boards, steel posts and hinges
            for (int i = 0; i < 3; ++i) { block(half, i == 1 ? MaterialId::WoodGrey : MaterialId::Wood, {s2 * (W - 0.022), y0 + 0.085 + 0.15 * i, (z0 + z1) / 2}, {0.022, 0.070, (z1 - z0) / 2 - 0.05}, b, {}, 2, 1.0, i * 0.4 + s2); if (l == 2) break; }
            if (l == 2) block(half, MaterialId::Wood, {s2 * (W - 0.022), y0 + 0.235, (z0 + z1) / 2}, {0.022, 0.22, (z1 - z0) / 2 - 0.05}, 0);
            for (double z : {z0 + 0.04, -1.05, z1 - 0.04}) block(half, MaterialId::PaintDark, {s2 * W, y0 + 0.22, z}, {0.028, 0.245, 0.040}, b);
            if (fine) for (double z : {-2.40, -1.55, -0.55, 0.35}) { block(half, MaterialId::Steel, {s2 * (W + 0.006), y0 + 0.02, z}, {0.008, 0.045, 0.05}, 0.003); block(half, MaterialId::Steel, {s2 * (W + 0.004), y0 + 0.40, z + 0.2}, {0.006, 0.03, 0.02}, 0.002); }
        }
        for (double z : {z0 + 0.025, z1 - 0.025}) {   // tailgate and headboard
            for (int i = 0; i < 3; ++i) { block(half, i == 1 ? MaterialId::WoodGrey : MaterialId::Wood, {0, y0 + 0.085 + 0.15 * i, z}, {W - 0.05, 0.070, 0.022}, b, {}, 0, 1.0, i * 0.3 + z); if (l == 2) break; }
            if (l == 2) block(half, MaterialId::Wood, {0, y0 + 0.235, z}, {W - 0.05, 0.22, 0.022}, 0);
        }
        if (l < 2) for (double x : {-0.7, -0.23, 0.23, 0.7}) tube(half, MaterialId::PaintDark, {{x, y0 + 0.46, z1 - 0.03}, {x, y0 + 0.82, z1 - 0.03}}, 0.022, fine ? 8 : 4);
        tube(half, MaterialId::PaintDark, {{-0.9, y0 + 0.46, z1 - 0.03}, {-0.9, y0 + 0.84, z1 - 0.03}, {0.9, y0 + 0.84, z1 - 0.03}, {0.9, y0 + 0.46, z1 - 0.03}}, 0.028, fine ? 8 : 4);
        // tank, exhaust, lamps and plate at the back
        { Out t; turnedX(t, MaterialId::SteelBrushed, {{0.0, -0.42, true}, {0.21, -0.42, true}, {0.23, -0.40}, {0.23, 0.40}, {0.21, 0.42, true}, {0.0, 0.42, true}}, fine ? 18 : 8); put(half, t, turnY(kPi / 2), {-0.82, 0.74, 0.20}); }
        if (l < 2) {
            underside(half, kLorryHub, kLorryFront, kLorryRear, 0.80, fine ? 12 : 6);
            tube(half, MaterialId::SteelBrushed, {{0.45, 0.62, 0.9}, {0.60, 0.60, -0.2}, {0.60, 0.62, -2.80}}, 0.045, fine ? 10 : 6);
            block(half, MaterialId::Underbody, {0, 0.70, -2.90}, {1.04, 0.06, 0.04}, b);
            for (double x : {-0.88, 0.88}) { block(half, MaterialId::LampRed, {x, 0.70, -2.945}, {0.10, 0.045, 0.008}, 0); block(half, MaterialId::LampAmber, {x * 0.73, 0.70, -2.945}, {0.04, 0.045, 0.008}, 0); mudFlap(half, {x, 0.56, -2.22}, 0.19); }
            block(half, MaterialId::Plate, {0, 0.70, -2.945}, {0.26, 0.055, 0.005}, 0); plateSign(half, {0, 0.70, -2.951}, {{-1, 0, 0}, {0, 1, 0}, {0, 0, -1}});
            { const double z = reach(F, {0, 0.86, 3.2}, {0, 0, -1}).z + 0.012; block(half, MaterialId::Plate, {0, 0.86, z}, {0.26, 0.055, 0.010}, 0); plateSign(half, {0, 0.86, z + 0.0105}, {}); }
            for (double y : {1.10, 1.17, 1.24, 1.31}) {      // bars of the grille
                std::vector<V> bar; for (int i = -4; i <= 4; ++i) { V p = reach(F, {0.155 * i, y, 3.2}, {0, 0, -1}); p.z -= 0.018; bar.push_back(p); }
                tube(half, MaterialId::RimMetal, bar, 0.010, fine ? 6 : 4, true);
            }
            for (double x : {-0.93, 0.93}) fender(half, MaterialId::PlasticBlack, x - 0.19, x + 0.19, kLorryHub, kLorryRear, 0.56, 0.25, kPi - 0.25, fine ? 18 : 6);
        }
        body.lods.push_back(half); body.errors.push_back(err[l]);
    }
    Room room; room.shell = F; room.wall = 0.04; room.floor = 0.98; room.front = 2.60; room.back = 1.07; room.belt = 1.585; room.lo = {0, 0.92, 1.0}; room.hi = {1.08, 2.50, 2.68};
    const auto looks = [&](V p) { return unit(gradient(F, p)); };
    room.panes = {{[&](V p) { return window(p.z, p.y); }, [&](V p) { return p.x > 0.7 && looks(p).x > 0.6; }}, {[&](V p) { return screen(p.x, p.y); }, [&](V p) { return p.z > 2.0 && looks(p).z > 0.5; }},
                  {[&](V p) { return rearPane(p.x, p.y); }, [&](V p) { return p.z < 1.3 && looks(p).z < -0.7; }}};
    Dash dash; dash.x = 0.48; dash.top = 1.590; dash.face = 2.245; dash.front = 2.60; dash.low = 1.20; dash.hood = 0.055; dash.vent = 0.86; dash.crown = 0.03; dash.column = {0.48, 1.55, 2.10}; dash.lean = 0.70;
    PartIn cab; cab.name = "cabin"; cab.kind = Part::Cabin;
    for (int l = 0; l < 2; ++l) {
        Out half;
        lining(half, room, l);
        doorCard(half, room, 1.27, 2.36, 1.05, 1.560, 1.95, l);
        SeatLook chair; chair.lean = 0.16; chair.wide = 0.25; put(half, seat(0.48, 0.86, 1.66, chair, l), {}, {});
        belt(half, {0.93, 1.98, 1.24}, {0.96, 1.08, 1.30}, {0.20, 1.24, 1.42}, l);
        if (l == 0) { block(half, MaterialId::Interior, {0.45, 2.27, 2.33}, {0.24, 0.010, 0.085}, 0.008, turnX(0.5), 0, 4); block(half, MaterialId::PlasticBlack, {0.50, 0.992, 2.02}, {0.26, 0.008, 0.26}, 0.006); }
        mirror(half);
        dashBoard(half, room, dash, l);
        console(half, {0, 0.97, 2.26}, 1.05, 0.24, l);
        cab.lods.push_back(half); cab.errors.push_back(l ? 0.012 : 0.002);
    }
    std::vector<PartIn> more{std::move(cab)}; needles(more, dash);
    WheelLook look; look.radius = 0.46; look.width = 0.30; look.rim = 0.27; look.spokes = 8; look.offRoad = true; look.disc = 0.18;
    const std::vector<V> hubs{{kLorryTrack, kLorryHub, kLorryFront}, {-kLorryTrack, kLorryHub, kLorryFront}, {kLorryTrack, kLorryHub, kLorryRear}, {-kLorryTrack, kLorryHub, kLorryRear}};
    Model r = assemble("lorry", std::move(body), look, hubs, err, dash.column, dash.lean, std::move(more));
    {   // the cab from its own shape, the chassis, and the bed as floor and four walls
        std::vector<V> c; const Mesh a = net(F, {-1.14, 0.62, 0.95}, {1.14, 2.52, 2.82}, 0.07);
        r.hulls = {fit(a.p, 64)};
        aBox(r.hulls, {-0.50, 0.55, -2.94}, {0.50, 0.95, 1.05});
        aBox(r.hulls, {-1.12, 0.99, -2.95}, {1.12, 1.10, 0.90});
        for (double s : {-1.0, 1.0}) aBox(r.hulls, {s > 0 ? 1.076 : -1.128, 1.10, -2.95}, {s > 0 ? 1.128 : -1.076, 1.525, 0.90});
        aBox(r.hulls, {-1.076, 1.10, -2.947}, {1.076, 1.525, -2.903});
        aBox(r.hulls, {-1.076, 1.10, 0.853}, {1.076, 1.525, 0.897});
    }
    paintOf(r, 0.62f, 0.40f, 0.03f);
    return r;
}

// ---------------------------------------------------------------- the buggy

constexpr double kBuggyFront = 1.22, kBuggyRear = -1.14, kBuggyHub = 0.42, kBuggyTrack = 0.84;

Model makeBuggy() {
    PartIn body; body.name = "body";
    const double err[3] = {0.002, 0.012, 0.05};
    // the painted nose: a wedge that falls towards the front
    const Field nose = [](V p) {
        const double x = std::fabs(p.x), z = p.z;
        const double half = 0.60 - 0.20 * step(0.7, 1.9, z), top = 1.00 - 0.34 * step(0.55, 1.85, z) - 0.05 * sq(x / 0.6);
        double f = smax(x - half, z - 1.80, 0.10);
        f = smax(f, 0.52 - z, 0.03);
        f = smax(f, (p.y - top) * 0.9, 0.09);
        return smax(f, 0.45 - p.y, 0.05);
    };
    for (int l = 0; l < 3; ++l) {
        const bool fine = l == 0; const int n = fine ? 10 : l == 1 ? 6 : 4; const double b = fine ? 0.012 : 0;
        Out o;
        { Mesh m = net(nose, {-0.68, 0.40, 0.48}, {0.68, 1.06, 1.88}, fine ? 0.035 : l == 1 ? 0.07 : 0.12); thin(m, err[l], &nose, 0.6); put(o, m, MaterialId::Paint, nose, boxUv(1)); }
        // the tub: a floor and two sides, open above
        block(o, MaterialId::Underbody, {0, 0.475, -0.44}, {0.56, 0.028, 0.97}, b);
        for (double s : {-1.0, 1.0}) block(o, MaterialId::Paint, {s * 0.575, 0.66, -0.44}, {0.028, 0.20, 0.97}, b);
        block(o, MaterialId::Paint, {0, 0.66, -1.43}, {0.60, 0.20, 0.028}, b);
        block(o, MaterialId::PlasticBlack, {0, 0.92, 0.50}, {0.55, 0.085, 0.05}, b);       // the dash
        // the cage
        const double r = 0.032;
        for (double s : {-1.0, 1.0}) {
            tube(o, MaterialId::PaintDark, {{s * 0.57, 0.84, 0.54}, {s * 0.53, 1.44, 0.14}, {s * 0.52, 1.55, -0.08}, {s * 0.52, 1.55, -0.66}, {s * 0.54, 1.47, -0.80}, {s * 0.57, 0.84, -0.92}}, r, n, false);
            tube(o, MaterialId::PaintDark, {{s * 0.53, 1.50, -0.74}, {s * 0.56, 0.90, -1.40}}, r, n, false);
            tube(o, MaterialId::PaintDark, {{s * 0.575, 0.86, 0.52}, {s * 0.66, 0.80, 0.10}, {s * 0.66, 0.80, -0.55}, {s * 0.575, 0.86, -0.92}}, r * 0.8, n, false);
        }
        for (double z : {-0.08, -0.66}) tube(o, MaterialId::PaintDark, {{-0.52, 1.55, z}, {0.52, 1.55, z}}, r, n, false);
        tube(o, MaterialId::PaintDark, {{-0.55, 1.22, -0.85}, {0.55, 1.22, -0.85}}, r * 0.8, n, false);
        // the wing on two posts, with end plates
        for (double x : {-0.42, 0.42}) block(o, MaterialId::PaintDark, {x, 1.20, -1.52}, {0.012, 0.36, 0.055}, 0, turnX(-0.18));
        for (double x : {-0.42, 0.42}) block(o, MaterialId::PaintDark, {x, 0.86, -1.45}, {0.035, 0.03, 0.045}, b);
        block(o, MaterialId::Paint, {0, 1.575, -1.60}, {0.80, 0.018, 0.17}, fine ? 0.012 : 0, turnX(0.14));
        if (l < 2) block(o, MaterialId::PaintDark, {0, 1.625, -1.755}, {0.80, 0.030, 0.008}, 0);
        for (double x : {-0.815, 0.815}) block(o, MaterialId::PaintWhite, {x, 1.565, -1.60}, {0.012, 0.085, 0.20}, fine ? 0.006 : 0);
        // wheel guards
        for (double s : {-1.0, 1.0}) {
            fender(o, MaterialId::PlasticBlack, s * kBuggyTrack - 0.17, s * kBuggyTrack + 0.17, kBuggyHub, kBuggyFront, 0.50, 0.55, kPi - 0.35, fine ? 16 : 5);
            fender(o, MaterialId::PlasticBlack, s * kBuggyTrack - 0.17, s * kBuggyTrack + 0.17, kBuggyHub, kBuggyRear, 0.50, 0.35, kPi - 0.55, fine ? 16 : 5);
            if (l < 2) for (double z : {kBuggyFront, kBuggyRear}) {   // arms and springs
                tube(o, MaterialId::Underbody, {{s * 0.30, 0.50, z + 0.16}, {s * 0.64, 0.41, z}, {s * 0.30, 0.50, z - 0.16}}, 0.026, n);
                tube(o, MaterialId::Chrome, {{s * 0.66, 0.46, z - 0.04}, {s * 0.50, 0.82, z - 0.04}}, 0.022, n);
                std::vector<V> coil; const int turns = fine ? 48 : 12; for (int i = 0; i <= turns; ++i) { const double t = double(i) / turns, a = t * 2 * kPi * 6; coil.push_back(V{s * (0.64 - 0.12 * t), 0.51 + 0.26 * t, z - 0.04} + V{0.045 * det::cos(a), 0.018 * det::sin(a), 0.045 * det::sin(a)}); }
                tube(o, MaterialId::CaliperPaint, coil, 0.010, fine ? 5 : 3, false);
            }
            if (l < 2) tube(o, MaterialId::PaintDark, {{s * 0.575, 0.50, 0.45}, {s * 0.74, 0.46, 0.30}, {s * 0.74, 0.46, -0.45}, {s * 0.575, 0.50, -0.62}}, 0.030, n, false);
        }
        // bumpers, lamps
        tube(o, MaterialId::SteelBrushed, {{-0.45, 0.50, 1.76}, {-0.40, 0.48, 1.90}, {0.40, 0.48, 1.90}, {0.45, 0.50, 1.76}}, 0.032, n, false);
        tube(o, MaterialId::SteelBrushed, {{-0.50, 0.52, -1.44}, {-0.45, 0.50, -1.58}, {0.45, 0.50, -1.58}, {0.50, 0.52, -1.44}}, 0.032, n, false);
        if (l < 2) {
            for (double x : {-0.23, 0.23}) lampUnit(o, {x, 0.58, 1.805}, 0.07, MaterialId::LampHead, fine ? 18 : 8);
            for (double x : {-0.30, -0.10, 0.10, 0.30}) lampUnit(o, {x, 1.625, -0.07}, 0.058, MaterialId::LampHead, fine ? 14 : 6);
            for (double x : {-0.46, 0.46}) block(o, MaterialId::LampBrake, {x, 0.74, -1.462}, {0.075, 0.035, 0.008}, 0);
            block(o, MaterialId::Plate, {0, 0.62, -1.462}, {0.26, 0.055, 0.005}, 0); plateSign(o, {0, 0.62, -1.4685}, {{-1, 0, 0}, {0, 1, 0}, {0, 0, -1}});
            // engine behind the seats, spare tyre left out: exhaust
            block(o, MaterialId::RimDark, {0, 0.64, -1.14}, {0.30, 0.14, 0.20}, b);
            for (double x : {-0.2, 0.2}) tube(o, MaterialId::SteelBrushed, {{x, 0.66, -1.22}, {x * 1.3, 0.72, -1.50}, {x * 1.3, 0.76, -1.66}}, 0.040, n);
            underside(o, kBuggyHub, kBuggyFront, kBuggyRear, 0.65, fine ? 12 : 6);
        }
        if (fine) {
            for (int i = 0; i < 4; ++i) tube(o, MaterialId::Chrome, {{-0.22, 0.68 + 0.035 * i, -0.935}, {0.22, 0.68 + 0.035 * i, -0.935}}, 0.008, 5);
            for (double x : {-0.29, 0.29}) { SeatLook bucket; bucket.sport = true; bucket.lean = 0.30; put(o, seat(x, 0.30, -0.14, bucket, 0), {}, {}); }
            { const V c{0.29, 1.015, 0.505}; block(o, MaterialId::PlasticBlack, c, {0.155, 0.080, 0.045}, 0.02, turnX(-0.25)); sticker(o, MaterialId::Dial, c + turnX(-0.25) * V{0, 0, -0.0462}, 0.132, 0.066, turnX(-0.25) * M3{{-1, 0, 0}, {0, 1, 0}, {0, 0, -1}}, 0, 0, 1, 0.5); }
            sticker(o, MaterialId::Dial, {-0.05, 0.935, 0.449}, 0.092, 0.023, {{-1, 0, 0}, {0, 1, 0}, {0, 0, -1}}, 0.5, 0.5, 1.0, 0.625);
            tube(o, MaterialId::PlasticBlack, {{0, 0.62, 0.05}, {0, 0.80, 0.14}}, 0.016, 8); lampUnit(o, {0, 0.81, 0.15}, 0.02, MaterialId::PaintRed, 8);
        }
        body.lods.push_back(o); body.errors.push_back(err[l]);
    }
    WheelLook look; look.radius = 0.42; look.width = 0.28; look.rim = 0.22; look.spokes = 5; look.offRoad = true; look.disc = 0.16;
    const std::vector<V> hubs{{kBuggyTrack, kBuggyHub, kBuggyFront}, {-kBuggyTrack, kBuggyHub, kBuggyFront}, {kBuggyTrack, kBuggyHub, kBuggyRear}, {-kBuggyTrack, kBuggyHub, kBuggyRear}};
    Model r = assemble("buggy", std::move(body), look, hubs, err, {0.29, 0.95, 0.36}, 0.40);
    {
        std::vector<V> c; const Mesh a = net(nose, {-0.68, 0.40, 0.48}, {0.68, 1.06, 1.88}, 0.06); r.hulls = {fit(a.p, 48)};
        aBox(r.hulls, {-0.60, 0.447, -1.455}, {0.60, 0.503, 0.55});
        for (double s : {-1.0, 1.0}) aBox(r.hulls, {s > 0 ? 0.545 : -0.605, 0.50, -1.455}, {s > 0 ? 0.605 : -0.545, 0.86, 0.55});
        aBox(r.hulls, {-0.545, 0.50, -1.458}, {0.545, 0.86, -1.40});
        for (double s : {-1.0, 1.0}) for (int k = 0; k < 2; ++k) {     // the wheel guards, three flat pieces each
            const double z = k ? kBuggyRear : kBuggyFront, a0 = k ? 0.35 : 0.55, a1 = kPi - (k ? 0.55 : 0.35), x = s * kBuggyTrack;
            for (int i = 0; i < 3; ++i) { std::vector<V> p; for (double a : {lerp(a0, a1, i / 3.0), lerp(a0, a1, (i + 1) / 3.0)}) for (double rr : {0.486, 0.514}) for (double q : {x - 0.17, x + 0.17}) p.push_back({q, kBuggyHub + rr * det::sin(a), z + rr * det::cos(a)}); r.hulls.push_back(hullOf(p)); }
        }
        aBox(r.hulls, {-0.55, 0.86, 0.44}, {0.55, 1.01, 0.56});         // the dash board
        aBox(r.hulls, {-0.83, 1.49, -1.80}, {0.83, 1.66, -1.40});       // the wing
        for (double s : {-1.0, 1.0}) r.hulls.push_back(hullOf({{s * 0.54, 0.86, 0.56}, {s * 0.60, 0.86, 0.56}, {s * 0.49, 1.58, -0.05}, {s * 0.56, 1.58, -0.05}, {s * 0.49, 1.58, -0.70}, {s * 0.56, 1.58, -0.70}, {s * 0.54, 0.86, -0.92}, {s * 0.60, 0.86, -0.92}}));
    }
    paintOf(r, 0.030f, 0.30f, 0.055f);
    return r;
}

}  // namespace

bool makeRig(const std::string& name, Model& out) {
    if (name == "lorry") out = makeLorry(); else if (name == "buggy") out = makeBuggy(); else return false;
    return true;
}

}  // namespace models
