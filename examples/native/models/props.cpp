// Loose and fixed things of the test ground. Sizes follow the bodies of the demo, see README.md.
#include <map>

#include "parts.h"

namespace models {
using namespace kit;

namespace {

struct Thing { std::vector<Out> lods; std::vector<double> errors; std::vector<Hull> hulls; double floor = -1e9; };

Hull boxHull(V c, V h) { std::vector<V> p; for (int i = 0; i < 8; ++i) p.push_back(c + V{i & 1 ? h.x : -h.x, i & 2 ? h.y : -h.y, i & 4 ? h.z : -h.z}); return hullOf(p); }

// A board that is seen from one side: top at `centre`, normal n, long along u; hu, hv: half sizes; deep: how far its edges go down
void board(Out& o, MaterialId m, V centre, V u, V n, double hu, double hv, double deep, double bevel, double shift) {
    const V v = cross(n, u);
    auto c = [&](double a, double b, double d, V nn) { Out::Corner q; q.p = centre + u * a + v * b - n * d; q.n = unit(nn); q.u = a + shift * 3.1; q.v = b * 2.2 + shift; return q; };
    const double iu = hu - bevel, iv = hv - bevel; const int s[4][2] = {{-1, -1}, {1, -1}, {1, 1}, {-1, 1}};
    Out::Corner t[4]; for (int i = 0; i < 4; ++i) t[i] = c(s[i][0] * iu, s[i][1] * iv, 0, n + (u * double(s[i][0]) + v * double(s[i][1])) * (bevel > 0 ? 0.2 : 0));
    o.quad(m, t[0], t[1], t[2], t[3]);
    for (int i = 0; i < 4; ++i) {
        const int* a = s[i]; const int* b = s[(i + 1) % 4]; const V out = i == 0 ? -v : i == 1 ? u : i == 2 ? v : -u;
        if (bevel > 0) o.quad(m, t[i], c(a[0] * hu, a[1] * hv, bevel, out + n * 0.2), c(b[0] * hu, b[1] * hv, bevel, out + n * 0.2), t[(i + 1) % 4]);
        if (deep > bevel) o.quad(m, c(a[0] * hu, a[1] * hv, bevel, out), c(a[0] * hu, a[1] * hv, deep, out), c(b[0] * hu, b[1] * hv, deep, out), c(b[0] * hu, b[1] * hv, bevel, out));
    }
}
// board() draws its sides from top to bottom: from outside that order is clockwise, so turn what looks the wrong way
void sound(Out& o) { for (Out::Group& g : o.groups) for (size_t i = 0; i + 2 < g.c.size(); i += 3) { const V n = cross(g.c[i + 1].p - g.c[i].p, g.c[i + 2].p - g.c[i].p); if (dot(n, g.c[i].n + g.c[i + 1].n + g.c[i + 2].n) < 0) std::swap(g.c[i + 1], g.c[i + 2]); } }

// A flat mark on a face: paint of a stencil, a label. n: out of the face, u, v: its axes; a little above it
void decal(Out& o, MaterialId m, V at, V u, V n, double hu, double hv) {
    const V v = cross(n, u);
    auto c = [&](double a, double b) { Out::Corner q; q.p = at + u * a + v * b; q.n = n; q.u = a * 2; q.v = b * 2; return q; };
    o.quad(m, c(-hu, -hv), c(hu, -hv), c(hu, hv), c(-hu, hv));
}
// "this way up": two arrows on a bar; v of the face must be up
void arrows(Out& o, MaterialId m, V at, V u, V n, double s) {
    const V v = cross(n, u);
    auto c = [&](V p) { Out::Corner q; q.p = p; q.n = n; return q; };
    for (double x : {-0.55, 0.55}) {
        const V p = at + u * (x * s);
        decal(o, m, p - v * (0.1 * s), u, n, 0.13 * s, 0.55 * s);
        o.tri(m, c(p + u * (-0.42 * s) + v * (0.4 * s)), c(p + u * (0.42 * s) + v * (0.4 * s)), c(p + v * (1.0 * s)));
    }
    decal(o, m, at - v * (0.85 * s), u, n, 0.95 * s, 0.09 * s);
}
struct Face { V n, u; };
const Face kFaces[6] = {{{1, 0, 0}, {0, 0, -1}}, {{-1, 0, 0}, {0, 0, 1}}, {{0, 0, 1}, {1, 0, 0}}, {{0, 0, -1}, {-1, 0, 0}}, {{0, 1, 0}, {1, 0, 0}}, {{0, -1, 0}, {1, 0, 0}}};   // four sides (v up), lid, floor

void nail(Out& o, V at, V u, V n, double r = 0.0058) {
    const V v = cross(n, u); Out::Corner c[6];
    for (int k = 0; k < 6; ++k) { c[k].p = at + u * (r * det::cos(k * kPi / 3)) + v * (r * det::sin(k * kPi / 3)); c[k].n = n; }
    for (int k = 1; k < 5; ++k) o.tri(MaterialId::Steel, c[0], c[size_t(k)], c[size_t(k) + 1]);
}
// 0: planks in a frame with a brace; 1: open slats on corner posts, weathered; 2: a painted chest with iron corners and
// rope handles; 3: cardboard with tape. All fill the same box, half size 0.4.
Thing crate(int kind) {
    Thing t; const double h = 0.4;
    const MaterialId far = kind == 0 ? MaterialId::Wood : kind == 1 ? MaterialId::WoodGrey : kind == 2 ? MaterialId::PaintOlive : MaterialId::Cardboard;
    for (int l = 0; l < 3; ++l) {
        Out o; Dice dice(uint32_t(17 + kind * 31)); const double b = l == 0 ? 0.004 : 0;
        if (l == 2) { block(o, far, {}, {h - 0.003, h - 0.003, h - 0.003}, 0, {}, 2, 1.25); t.lods.push_back(o); t.errors.push_back(0.02); continue; }
        if (kind == 0) {
            const double f = 0.048, in = 0.383;
            if (l == 0) block(o, MaterialId::GapDark, {}, {in - 0.011, in - 0.011, in - 0.011}, 0);
            for (int s = 0; s < 6; ++s) {
                const V n = kFaces[s].n, u = kFaces[s].u, v = cross(n, u);
                if (l == 0) for (int i = 0; i < 5; ++i) {   // planks of unlike age, open joints
                    const double w = (2 * in) / 5, down = 0.005 * dice(), gap = 0.003 * dice(), at = dice() * 4, age = dice();
                    board(o, age < 0.3 ? MaterialId::WoodDark : age < 0.42 ? MaterialId::WoodGrey : MaterialId::Wood, n * (in - down) + v * (-in + w * (i + 0.5)), u, n, in, w / 2 - 0.004 - gap, 0.02, 0.003, at);
                } else board(o, MaterialId::Wood, n * in, u, n, in, in, 0, 0, dice() * 4);
                const double cut = s < 2 ? h : s < 4 ? h - 0.017 : h;
                for (int q = -1; q <= 1; q += 2) {
                    board(o, MaterialId::Wood, n * h + v * (q * (h - f)), u, n, cut, f, 0.017, b, dice() * 4);
                    board(o, dice() < 0.4 ? MaterialId::WoodDark : MaterialId::Wood, n * (h - 0.0005) + u * (q * (h - f)), v, n, h - 2 * f, f, 0.017, b, dice() * 4);
                }
                const double a = (s & 1 ? -1 : 1) * kPi / 4; const V d = u * det::cos(a) + v * det::sin(a);
                if (s < 4) board(o, MaterialId::Wood, n * (h - 0.003), d, n, (h - 2 * f) * std::sqrt(2.0), f * 0.92, 0.014, b, dice() * 4);
                if (l == 0) for (int q = 0; q < 8; ++q) nail(o, n * (h + 0.0012) + u * ((q & 1 ? 1 : -1) * (h - f - 0.020 + 0.006 * dice())) + v * ((q & 2 ? 1 : -1) * (q & 4 ? h - f + 0.020 : h - f - 0.018)), u, n);
            }
            if (l == 0) { arrows(o, MaterialId::Ink, V{-0.17, 0.13, h - 0.0015}, {1, 0, 0}, {0, 0, 1}, 0.085); arrows(o, MaterialId::Ink, V{h - 0.0015, 0.13, 0.17}, {0, 0, -1}, {1, 0, 0}, 0.085); }
        } else if (kind == 1) {
            const double post = 0.055;
            block(o, MaterialId::GapDark, {}, {0.335, 0.335, 0.335}, 0);       // what lies inside, in shadow
            for (double x : {-1.0, 1.0}) for (double z : {-1.0, 1.0}) block(o, MaterialId::WoodDark, {x * (h - post), 0, z * (h - post)}, {post, h - 0.03, post}, b * 2, {}, 1, 1.0, x + 2 * z);
            for (int s = 0; s < 4; ++s) {
                const V n = kFaces[s].n, u = kFaces[s].u, v = cross(n, u);
                for (int i = 0; i < 4; ++i) {
                    const double y = -0.3 + 0.2 * i, lean = 0.012 * (dice() - 0.5), w = 0.062 + 0.01 * dice(), grain = dice() * 5;
                    const V d = unit(u + v * lean);
                    board(o, dice() < 0.25 ? MaterialId::Wood : MaterialId::WoodGrey, n * (h - 0.002 - 0.004 * dice()) + v * y, d, n, h - 0.004 - 0.012 * dice(), w, 0.02, b, grain);
                    if (l == 0) for (double x : {-1.0, 1.0}) for (double e : {-0.45, 0.45}) nail(o, n * (h - 0.0005) + u * (x * (h - post)) + v * (y + e * w + lean * x * (h - post)), u, n);
                }
            }
            for (int s = 4; s < 6; ++s) for (int i = 0; i < 4; ++i) { const double grain = dice() * 5, down = 0.004 * dice(); board(o, MaterialId::WoodGrey, kFaces[s].n * (h - down) + V{0, 0, -0.3 + 0.2 * i}, {1, 0, 0}, kFaces[s].n, h - 0.004, 0.094, 0.05, b, grain); }
        } else if (kind == 2) {
            const double in = 0.386;
            block(o, MaterialId::PaintOlive, {}, {in, in, in}, l == 0 ? 0.012 : 0, {}, 2, 1.2);
            for (double y : {-0.34, 0.16, 0.245}) { const double w = y > 0.2 ? 0.036 : 0.042; for (int s = 0; s < 4; ++s) board(o, MaterialId::PaintOlive, kFaces[s].n * (h - 0.003) + V{0, y, 0}, kFaces[s].u, kFaces[s].n, in, w, 0.015, b, s * 0.7 + y); }
            for (int s = 0; s < 4; ++s) { const V n = kFaces[s].n, u = kFaces[s].u; decal(o, MaterialId::GapDark, n * (in + 0.0008) + V{0, 0.202, 0}, u, n, in - 0.02, 0.006); }   // the gap under the lid
            for (double x : {-1.0, 1.0}) for (double y : {-1.0, 1.0}) for (double z : {-1.0, 1.0}) {   // corners
                const V c{x * (h - 0.05), y * (h - 0.05), z * (h - 0.05)};
                block(o, MaterialId::RustMetal, c + V{x * 0.045, 0, 0}, {0.0045, 0.05, 0.05}, 0); block(o, MaterialId::RustMetal, c + V{0, y * 0.045, 0}, {0.05, 0.0045, 0.05}, 0); block(o, MaterialId::RustMetal, c + V{0, 0, z * 0.045}, {0.05, 0.05, 0.0045}, 0);
                if (l == 0) { nail(o, c + V{x * 0.0502, 0, 0}, {0, 0, -x}, {x, 0, 0}, 0.009); nail(o, c + V{0, 0, z * 0.0502}, {z, 0, 0}, {0, 0, z}, 0.009); }
            }
            if (l == 0) {
                for (double x : {-1.0, 1.0}) {   // rope handles on the ends
                    std::vector<V> loop; for (int i = 0; i <= 8; ++i) { const double a = kPi * i / 8; loop.push_back({x * (in + 0.004), 0.06 - 0.11 * det::sin(a), -0.14 * det::cos(a)}); }
                    tube(o, MaterialId::RopeFibre, loop, 0.012, 6, false, 8);
                    for (double z : {-0.14, 0.14}) block(o, MaterialId::RustMetal, {x * (in + 0.006), 0.062, z}, {0.010, 0.028, 0.030}, 0.004);
                }
                for (double x : {-0.2, 0.2}) { block(o, MaterialId::Steel, {x, 0.2, in + 0.006}, {0.028, 0.052, 0.007}, 0.003); block(o, MaterialId::RustMetal, {x, 0.165, in + 0.014}, {0.014, 0.014, 0.004}, 0); }   // hasps
                // stencil: rows of blocks for writing, a yellow bar
                const V n{0, 0, 1}, u{1, 0, 0}; Dice ink(3);
                for (int row = 0; row < 2; ++row) { double x = -0.22; while (x < 0.2) { const double w = 0.012 + 0.012 * ink(); decal(o, MaterialId::PaintWhite, n * (in + 0.001) + V{x + w, -0.07 - 0.1 * row, 0}, u, n, w, row ? 0.022 : 0.032); x += 2 * w + (ink() < 0.2 ? 0.045 : 0.014); } }
                decal(o, MaterialId::PaintYellow, V{0, -0.265, in + 0.001}, u, n, 0.3, 0.016);
                arrows(o, MaterialId::PaintWhite, V{in + 0.001, -0.14, 0.2}, {0, 0, -1}, {1, 0, 0}, 0.07);
            }
        } else {
            block(o, MaterialId::Cardboard, {}, {h - 0.006, h - 0.006, h - 0.006}, l == 0 ? 0.014 : 0.008, {}, 2, 1.5);
            const double e = h - 0.0048;
            decal(o, MaterialId::GapDark, V{0, e - 0.0002, 0}, {0, 0, 1}, {0, 1, 0}, h - 0.02, 0.0035);        // where the flaps meet
            decal(o, MaterialId::Tape, V{0, e + 0.0004, 0}, {1, 0, 0}, {0, 1, 0}, h - 0.02, 0.045);
            for (double x : {-1.0, 1.0}) decal(o, MaterialId::Tape, V{x * (e + 0.0004), 0.27, 0}, {0, 0, -x}, {x, 0, 0}, 0.045, 0.11);
            decal(o, MaterialId::Tape, V{0.02, -0.25, e + 0.0004}, {1, 0, 0}, {0, 0, 1}, 0.045, 0.028);
            if (l == 0) {
                const V n{0, 0, 1}, u{1, 0, 0}; Dice ink(9);
                decal(o, MaterialId::PaintWhite, V{0.14, 0.04, e + 0.0003}, u, n, 0.15, 0.10);   // the label, its writing and bars
                for (int row = 0; row < 3; ++row) decal(o, MaterialId::Ink, V{0.11 - 0.012 * row, 0.11 - 0.035 * row, e + 0.0007}, u, n, 0.10 - 0.015 * row, 0.008);
                for (double x = 0.02; x < 0.26;) { const double w = 0.002 + 0.004 * ink(); decal(o, MaterialId::Ink, V{x + w, -0.015, e + 0.0007}, u, n, w, 0.028); x += 2 * w + 0.004 + 0.004 * ink(); }
                arrows(o, MaterialId::Ink, V{-0.2, 0.0, e + 0.0004}, u, n, 0.09);
                arrows(o, MaterialId::Ink, V{e + 0.0004, -0.05, -0.18}, {0, 0, -1}, {1, 0, 0}, 0.08);
            }
        }
        sound(o); t.lods.push_back(o); t.errors.push_back(l ? 0.01 : 0);
    }
    t.hulls = {boxHull({}, {0.4, 0.4, 0.4})};
    return t;
}

Thing plank() {   // the dominoes: half size 0.1, 0.8, 0.4
    Thing t;
    for (int l = 0; l < 2; ++l) {
        Out o;
        if (l) block(o, MaterialId::Wood, {}, {0.1, 0.8, 0.4}, 0, {}, 1, 1.0);
        else {
            for (int i = 0; i < 4; ++i) block(o, MaterialId::Wood, {0, 0, -0.3 + 0.2 * i}, {0.082, 0.8, 0.099}, 0.006, {}, 1, 1.0, 0.31 * i);
            for (double y : {-0.52, 0.52}) for (double x : {-0.0905, 0.0905}) block(o, MaterialId::Wood, {x, y, 0}, {0.0095, 0.06, 0.385}, 0.003, {}, 2, 1.0, y);
        }
        t.lods.push_back(o); t.errors.push_back(l * 0.015);
    }
    t.hulls = {boxHull({}, {0.1, 0.8, 0.4})};
    return t;
}

Thing barrel(bool red) {   // radius 0.3, half height 0.45
    Thing t; const MaterialId m = red ? MaterialId::PaintRed : MaterialId::PaintBlue;
    for (int l = 0; l < 3; ++l) {
        Out o; const int n = l == 0 ? 32 : l == 1 ? 16 : 8;
        if (l == 2) turnedY(o, m, {{0.295, -0.45, true}, {0.295, 0.45, true}}, n, 2);
        else {
            std::vector<Turned> p{{0.289, -0.436, true}};
            for (double y : {-0.155, 0.155}) { p.push_back({0.289, y - 0.026}); if (l == 0) { p.push_back({0.2965, y - 0.013}); } p.push_back({0.300, y}); if (l == 0) p.push_back({0.2965, y + 0.013}); p.push_back({0.289, y + 0.026}); }
            p.push_back({0.289, 0.436, true});
            turnedY(o, m, p, n, 2);
            for (int s = -1; s <= 1; s += 2) {   // the rolled rims
                Out r; turnedY(r, MaterialId::Steel, {{0.289, 0.434, true}, {0.2985, 0.437}, {0.2995, 0.445}, {0.294, 0.45}, {0.287, 0.449}, {0.284, 0.440}, {0.2835, 0.420, true}}, n, 2);
                put(o, r, s > 0 ? M3{} : turnX(kPi), {});
            }
        }
        for (int s = -1; s <= 1; s += 2) {
            Out r; const double y = l == 2 ? 0.45 : 0.422; turnedY(r, m, {{l == 2 ? 0.295 : 0.285, y, true}, {0.23, y}, {0.215, l ? y : y + 0.004}, {0.0, l ? y : y + 0.004, true}}, n, 2);
            if (l == 0 && s > 0) for (double q : {1.0, -1.0}) { Out b; const double br = q > 0 ? 0.032 : 0.019; turnedY(b, MaterialId::Steel, {{br, 0.0, true}, {br, 0.012, true}, {br * 0.6, 0.012, true}, {br * 0.55, 0.006, true}, {0.0, 0.006, true}}, 10); put(r, b, {}, {0.20 * q, y + 0.002, 0}); }
            put(o, r, s > 0 ? M3{} : turnX(kPi), {});
        }
        t.lods.push_back(o); t.errors.push_back(l * 0.006);
    }
    std::vector<V> c; for (int i = 0; i < 16; ++i) for (double y : {-0.45, 0.45}) c.push_back({0.3 * det::cos(i * kPi / 8), y, 0.3 * det::sin(i * kPi / 8)});
    t.hulls = {hullOf(c)};
    return t;
}

Thing cone() {   // origin a quarter up, as makeConeHull(0.2, 0.6) has it: from -0.15 to 0.45
    Thing t;
    for (int l = 0; l < 3; ++l) {
        Out o; const int n = l == 0 ? 24 : l == 1 ? 12 : 6; const double y0 = -0.128;
        auto r = [&](double y) { return lerp(0.128, 0.026, (y - y0) / (0.45 - y0)); };
        const double b[6] = {y0, 0.055, 0.145, 0.215, 0.285, 0.45};
        for (int i = 0; i < 5; ++i) if (l < 2 || i == 0) {
            std::vector<Turned> p{{r(b[i]), b[i], true}, {r(b[l == 2 ? 5 : i + 1]), b[l == 2 ? 5 : i + 1], true}};
            if (i == 0 && l == 0) p.insert(p.begin(), {{0.146, y0, true}, {0.134, y0 + 0.006}});
            if (i == 4 && l == 0) { p.push_back({0.021, 0.4495}); p.push_back({0.018, 0.440, true}); p.push_back({0.0, 0.40, true}); }
            else if (i == 4 || l == 2) p.push_back({0.0, 0.45, true});
            turnedY(o, i == 1 || i == 3 ? MaterialId::PaintWhite : MaterialId::ConeOrange, p, n);
        }
        block(o, l == 2 ? MaterialId::ConeOrange : MaterialId::Rubber, {0, -0.1385, 0}, {0.150, 0.0115, 0.150}, l == 0 ? 0.004 : 0);
        t.lods.push_back(o); t.errors.push_back(l * 0.006);
    }
    std::vector<V> c; for (int i = 0; i < 4; ++i) c.push_back({i & 1 ? 0.15 : -0.15, -0.15, i & 2 ? 0.15 : -0.15});
    for (int i = 0; i < 10; ++i) { c.push_back({0.134 * det::cos(i * kPi / 5), -0.12, 0.134 * det::sin(i * kPi / 5)}); c.push_back({0.028 * det::cos(i * kPi / 5), 0.45, 0.028 * det::sin(i * kPi / 5)}); }
    t.hulls = {hullOf(c)};
    return t;
}

Thing brick(int variant) {   // half size 0.125, 0.055, 0.06 (one half of the wall's 0.25 x 0.11 x 0.12 m stones)
    Thing t; Dice dice(uint32_t(90 + variant)); const V h{0.125, 0.055, 0.060};
    const V chip[2] = {{dice() < 0.5 ? h.x : -h.x, dice() < 0.5 ? h.y : -h.y, h.z}, {dice() < 0.5 ? h.x : -h.x, h.y, dice() < 0.5 ? h.z : -h.z}};
    const double r1 = 0.012 + 0.018 * dice(), r2 = 0.008 + 0.012 * dice(); const uint32_t seed = uint32_t(variant * 17);
    const Field f = [=](V p) {
        double d = boxField(p, h, 0.0045) + 0.0012 * (1 + noise(p * 45, seed));
        d = smax(d, r1 - len(p - chip[0]) + 0.004 * noise(p * 90, seed + 3), 0.004);
        return smax(d, r2 - len(p - chip[1]) + 0.004 * noise(p * 90, seed + 4), 0.004);
    };
    Out o; Mesh m = net(f, h * -1.12, h * 1.12, 0.0105); thin(m, 0.0011, &f, 0.12, 240); put(o, m, MaterialId::Brick, f, boxUv(3)); t.lods.push_back(o); t.errors.push_back(0.001);
    Out q; block(q, MaterialId::Brick, {}, h - V{0.0008, 0.0008, 0.0008}, 0.005, {}, 0, 3, variant * 0.3); t.lods.push_back(q); t.errors.push_back(0.004);
    Out s; block(s, MaterialId::Brick, {}, h - V{0.0015, 0.0015, 0.0015}, 0, {}, 0, 3, variant * 0.3); t.lods.push_back(s); t.errors.push_back(0.006);
    t.hulls = {boxHull({}, h)};
    return t;
}

Out looseTyre(int lod) {   // axis up
    WheelLook w; w.radius = 0.32; w.width = 0.20; w.rim = 0.205;
    const Out all = wheel(w, lod); Out o, r;
    for (const Out::Group& g : all.groups) if (g.material == MaterialId::Rubber || g.material == MaterialId::Tread) o.groups.push_back(g);
    const double h = 0.10;
    if (lod < 2) turnedX(o, MaterialId::PlasticBlack, {{0.201, h - 0.026, true}, {0.270, h - 0.020}, {0.300, 0.0}, {0.270, -h + 0.020}, {0.201, -h + 0.026, true}}, lod ? 12 : 20);
    else turnedX(o, MaterialId::PlasticBlack, {{0.205, 0.09, true}, {0.205, -0.09, true}}, 8);
    for (Out::Group& g : o.groups) if (g.material == MaterialId::PlasticBlack) for (size_t i = 0; i < g.c.size(); ++i) {   // seen from inside
        if (i % 3 == 0) std::swap(g.c[i + 1], g.c[i + 2]);
        const V d{0, g.c[i].p.y, g.c[i].p.z}; if (dot(g.c[i].n, d) > 0 || lod == 2) g.c[i].n = unit(-d);
    }
    sound(o);
    put(r, o, turnZ(kPi / 2), {});
    return r;
}
Hull tyreHull(V at, double high) { std::vector<V> c; for (int i = 0; i < 14; ++i) for (double y : {0.0, high}) c.push_back(at + V{0.32 * det::cos(i * kPi / 7), y, 0.32 * det::sin(i * kPi / 7)}); return hullOf(c); }
Thing tyre() { Thing t; for (int l = 0; l < 3; ++l) { t.lods.push_back(looseTyre(l)); t.errors.push_back(l * 0.008); } t.hulls = {tyreHull({0, -0.103, 0}, 0.206)}; return t; }
void recolour(Out& o, MaterialId from, MaterialId to) { for (Out::Group& g : o.groups) if (g.material == from) g.material = to; }
Out farColumn(double high, MaterialId top) {   // of tyres
    Out o; turnedY(o, MaterialId::Rubber, {{0.315, 0, true}, {0.315, high, true}}, 8); turnedY(o, top, {{0.315, high, true}, {0.205, high, true}}, 8); turnedY(o, MaterialId::GapDark, {{0.205, high - 0.01, true}, {0, high - 0.01, true}}, 8);
    return o;
}
Thing tyreStack(int high) {
    Thing t; t.floor = 0;
    for (int l = 0; l < 3; ++l) {
        Out o; Dice dice(7);
        if (l == 2) o = farColumn(0.204 * high, MaterialId::Rubber); else for (int i = 0; i < high; ++i) { const double x = 0.02 * (dice() - 0.5), z = 0.02 * (dice() - 0.5); put(o, looseTyre(l), turnY(dice() * 6), {x, 0.103 + 0.204 * i, z}); }
        t.lods.push_back(o); t.errors.push_back(l * 0.01);
    }
    t.hulls = {tyreHull({}, 0.206 * high)};
    return t;
}
Thing tyreWall() {   // 3.2 m along x, 3 rows high, red and white tops, a belt
    Thing t; t.floor = 0;
    for (int l = 0; l < 3; ++l) {
        Out o; Dice dice(11);
        for (int c = 0; c < 5; ++c) for (int i = 0; i < 3; ++i) {
            if (l == 2) { if (i == 0) put(o, farColumn(0.612, c % 2 ? MaterialId::PaintWhite : MaterialId::PaintRed), {}, {-1.28 + 0.64 * c, 0, 0}); continue; }
            Out q = looseTyre(std::min(l + 1, 2)); if (i == 2) recolour(q, MaterialId::Rubber, c % 2 ? MaterialId::PaintWhite : MaterialId::PaintRed);
            const double turn = dice() * 6, off = 0.012 * (dice() - 0.5); put(o, q, turnY(turn), {-1.28 + 0.64 * c, 0.103 + 0.204 * i, off});
        }
        if (l < 2) for (int s = -1; s <= 1; s += 2) block(o, MaterialId::PlasticBlack, {0, 0.31, s * 0.327}, {1.30, 0.085, 0.006}, 0);
        t.lods.push_back(o); t.errors.push_back(0.006 + l * 0.01);
    }
    t.hulls = {boxHull({0, 0.309, 0}, {1.6, 0.309, 0.33})};
    return t;
}

// A shape in the y-z plane drawn out along x, with cut edges at both ends
void drawnOut(Out& o, MaterialId m, const std::vector<std::array<double, 2>>& p, double x0, double x1, double bevel, double uv) {
    Mesh a; const size_t n = p.size(); double cy = 0, cz = 0; for (const auto& q : p) { cz += q[0] / double(n); cy += q[1] / double(n); }
    const double x[4] = {x0, x0 + bevel, x1 - bevel, x1}; std::vector<std::array<int, 4>> v(n);
    for (size_t i = 0; i < n; ++i) for (size_t k = 0; k < 4; ++k) { const double s = k == 0 || k == 3 ? 1 - bevel / det::hypot(p[i][0] - cz, p[i][1] - cy) : 1; v[i][k] = a.add({x[k], cy + (p[i][1] - cy) * s, cz + (p[i][0] - cz) * s}); }
    const int c0 = a.add({x0, cy, cz}), c1 = a.add({x1, cy, cz});
    for (size_t i = 0; i < n; ++i) { const auto &q = v[i], &r = v[(i + 1) % n]; for (size_t k = bevel > 0 ? 0 : 1; k < (bevel > 0 ? 3u : 2u); ++k) a.quad(q[k], q[k + 1], r[k + 1], r[k]); a.tri(c0, q[bevel > 0 ? 0 : 1], r[bevel > 0 ? 0 : 1]); a.tri(c1, r[bevel > 0 ? 3 : 2], q[bevel > 0 ? 3 : 2]); }
    put(o, a, m, 0.5, boxUv(uv));
}
Thing barrier() {   // 2 m along x, 0.82 high, 0.6 deep, on the ground
    Thing t; t.floor = 0;
    for (int l = 0; l < 3; ++l) {
        Out o; std::vector<std::array<double, 2>> p;    // z, y; clockwise seen from +x
        if (l < 2) p = {{0.300, 0.0}, {0.300, 0.075}, {0.180, 0.300}, {0.110, 0.790}, {0.085, 0.820}, {-0.085, 0.820}, {-0.110, 0.790}, {-0.180, 0.300}, {-0.300, 0.075}, {-0.300, 0.0}};
        else p = {{0.300, 0.0}, {0.300, 0.075}, {0.180, 0.300}, {0.100, 0.820}, {-0.100, 0.820}, {-0.180, 0.300}, {-0.300, 0.075}, {-0.300, 0.0}};
        drawnOut(o, MaterialId::Concrete, p, -1.0, 1.0, l == 0 ? 0.015 : 0, 0.8);
        if (l == 0) {
            for (double x : {-0.5, 0.5}) for (int s = -1; s <= 1; s += 2) { block(o, MaterialId::GapDark, {x, 0.045, s * 0.2998}, {0.14, 0.045, 0.0012}, 0); tube(o, MaterialId::Steel, {{x * 0.9 - 0.06, 0.80, 0}, {x * 0.9 - 0.05, 0.87, 0}, {x * 0.9 + 0.05, 0.87, 0}, {x * 0.9 + 0.06, 0.80, 0}}, 0.008, 6, false); if (s > 0) break; }
            for (double x : {-0.62, 0.0, 0.62}) for (int s = -1; s <= 1; s += 2) block(o, MaterialId::ConeOrange, {x, 0.62, s * 0.1385}, {0.055, 0.032, 0.006}, 0.003, turnX(s * -0.142));
        }
        t.lods.push_back(o); t.errors.push_back(l * 0.012);
    }
    t.hulls = {boxHull({0, 0.0375, 0}, {1, 0.0375, 0.3}),
               hullOf({{-1, 0.075, 0.3}, {1, 0.075, 0.3}, {-1, 0.075, -0.3}, {1, 0.075, -0.3}, {-1, 0.3, 0.18}, {1, 0.3, 0.18}, {-1, 0.3, -0.18}, {1, 0.3, -0.18}}),
               hullOf({{-1, 0.3, 0.18}, {1, 0.3, 0.18}, {-1, 0.3, -0.18}, {1, 0.3, -0.18}, {-1, 0.82, 0.106}, {1, 0.82, 0.106}, {-1, 0.82, -0.106}, {1, 0.82, -0.106}})};
    return t;
}

Thing ramp() {   // the wedge of the demo: x +-2.5, z -4..4, up to 1.7
    Thing t; t.floor = 0; const double tilt = det::atan2(1.7, 8.0), length = det::hypot(8.0, 1.7); const V up{0, det::cos(tilt), -det::sin(tilt)}, on{0, det::sin(tilt), det::cos(tilt)};
    auto at = [&](double s, double down) { return V{0, 0, -4} + on * s - up * down; };     // s along the slope from the foot
    for (int l = 0; l < 3; ++l) {
        Out o; Dice dice(3);
        if (l == 2) {
            Mesh m; const V a{-2.5, 0, -4}, b{2.5, 0, -4}, c{2.5, 1.7, 4}, d{-2.5, 1.7, 4}, e{2.5, 0, 4}, f{-2.5, 0, 4};
            auto q = [&](V g, V h, V i, V j) { m.quad(m.add(g), m.add(h), m.add(i), m.add(j)); };
            q(a, d, c, b); m.tri(m.add(a), m.add(f), m.add(d)); m.tri(m.add(b), m.add(c), m.add(e)); q(d, f, e, c);
            Mesh top = m; put(o, top, MaterialId::Wood, 0.1, [](V p, V) -> std::array<double, 2> { return {p.x, p.z}; });
            t.lods.push_back(o); t.errors.push_back(0.05); continue;
        }
        const int planks = 28; const double foot = 0.42, w = (length - foot) / planks;
        for (int i = 0; i < planks; ++i) {
            const double s = foot + w * (i + 0.5), j = l ? 0 : 0.012 * (dice() - 0.5);
            const M3 r{{1, 0, 0}, up, on};
            if (l == 0) { const double down = 0.004 * dice(), grain = dice() * 5; block(o, MaterialId::Wood, at(s, 0.027 + down) + V{j, 0, 0}, {2.49, 0.0225, w / 2 - 0.004}, 0.004, r, 0, 0.8, grain); }
            else if (i % 4 == 0) block(o, MaterialId::Wood, at(foot + w * (i + 2), 0.025), {2.49, 0.0225, w * 2}, 0, r, 0, 0.8, i * 0.4);
            if (l == 0) for (double x : {-2.3, 2.3}) block(o, MaterialId::Steel, at(s, 0.003) + V{x, 0, 0}, {0.012, 0.0025, 0.012}, 0, r);
        }
        {   // steel plate at the foot
            Mesh m; const V a = at(0, 0), b = at(foot + 0.01, 0.0); const double x = 2.5;
            m.quad(m.add({-x, a.y, a.z}), m.add({-x, b.y, b.z}), m.add({x, b.y, b.z}), m.add({x, a.y, a.z}));
            put(o, m, MaterialId::Steel, 0.2, boxUv(1.2));
            for (double q : {-x, x}) { Mesh k; const int i0 = k.add({q, a.y, a.z}), i1 = k.add({q, 0, b.z}), i2 = k.add({q, b.y, b.z}); if (q < 0) k.tri(i0, i1, i2); else k.tri(i0, i2, i1); put(o, k, MaterialId::Steel, 0.2, boxUv(1.2)); }
        }
        // frame: two beams along the slope, two on the ground, posts, braces
        const int n = l == 0 ? 6 : 4;
        for (double x : {-2.42, 0.0, 2.42}) {
            if (l && x == 0) continue;
            const double s0 = 0.75, b = l == 0 ? 0.006 : 0; const M3 r{{1, 0, 0}, up, on};
            block(o, MaterialId::PaintRed, at((s0 + length) / 2, 0.110) + V{x, 0, 0}, {0.035, 0.060, (length - s0) / 2 - 0.01}, b, r);
            block(o, MaterialId::PaintRed, {x, 0.040, 0.45}, {0.035, 0.040, 3.5}, b);
        }
        V last{};
        for (double x : {-2.42, 2.42}) for (int i = 0; i <= n; ++i) {
            const double z = lerp(-1.9, 3.93, double(i) / n), y = (z + 4) * 1.7 / 8 - 0.17;
            block(o, MaterialId::PaintRed, {x, y / 2 + 0.04, z}, {0.030, y / 2 - 0.03, 0.030}, 0);
            if (i) tube(o, MaterialId::PaintRed, {last, {x, y, z}}, 0.018, l == 0 ? 6 : 4, false);
            last = {x, 0.08, z};
        }
        for (double z : {3.93}) { block(o, MaterialId::PaintRed, {0, 1.44, z}, {2.40, 0.05, 0.03}, 0); tube(o, MaterialId::PaintRed, {{-2.40, 0.08, z}, {2.40, 1.40, z}}, 0.018, 6, false); tube(o, MaterialId::PaintRed, {{2.40, 0.08, z}, {-2.40, 1.40, z}}, 0.018, 6, false); block(o, MaterialId::PaintRed, {0, 0.04, z}, {2.40, 0.04, 0.03}, 0); }
        t.lods.push_back(o); t.errors.push_back(l * 0.02);
    }
    t.hulls = {hullOf({{-2.5, 0, -4}, {2.5, 0, -4}, {-2.5, 0, 4}, {2.5, 0, 4}, {-2.5, 1.7, 4}, {2.5, 1.7, 4}})};
    return t;
}

Thing flagPole() {   // 4.4 m, origin in the middle
    Thing t; t.floor = -2.2;
    for (int l = 0; l < 2; ++l) {
        Out o; const int n = l ? 6 : 12;
        turnedY(o, MaterialId::PaintWhite, {{0.044, -2.16, true}, {0.030, 2.12, true}}, n);
        turnedY(o, MaterialId::Steel, {{0.12, -2.2, true}, {0.12, -2.175, true}, {0.055, -2.17, true}, {0.050, -2.05, true}, {0.043, -2.045, true}}, n);
        turnedY(o, MaterialId::Chrome, {{0.030, 2.12, true}, {0.040, 2.125, true}, {0.048, 2.155}, {0.036, 2.188}, {0.0, 2.2}}, n);
        if (l == 0) {
            for (int i = 0; i < 6; ++i) { const double a = i * kPi / 3; Out b; turnedY(b, MaterialId::Steel, {{0.011, 0, true}, {0.011, 0.010, true}, {0.0, 0.010, true}}, 6); put(o, b, {}, {0.09 * det::cos(a), -2.175, 0.09 * det::sin(a)}); }
            block(o, MaterialId::Steel, {0, -1.1, 0.048}, {0.008, 0.055, 0.007}, 0.003);
            tube(o, MaterialId::RopeFibre, {{0.0, -1.1, 0.058}, {0.0, 0.4, 0.052}, {0.0, 2.05, 0.046}}, 0.005, 4, false, 8);
        }
        t.lods.push_back(o); t.errors.push_back(l * 0.004);
    }
    t.hulls = {boxHull({}, {0.05, 2.2, 0.05}), boxHull({0, -2.18, 0}, {0.12, 0.02, 0.12})};
    return t;
}

Thing raft() {   // half size 1.5, 0.15, 1
    Thing t;
    for (int l = 0; l < 3; ++l) {
        Out o; Dice dice(21);
        if (l == 2) { block(o, MaterialId::Wood, {}, {1.49, 0.145, 0.99}, 0, {}, 2, 1); t.lods.push_back(o); t.errors.push_back(0.05); continue; }
        const int logs = 7, sides = l == 0 ? 12 : 6;
        for (int i = 0; i < logs; ++i) {
            const double z = -0.875 + 1.75 * i / (logs - 1), r = 0.096 + 0.008 * dice(), e0 = 1.44 + 0.05 * dice(), e1 = 1.44 + 0.05 * dice();
            Out a; turnedX(a, MaterialId::Bark, {{r * 0.96, -e0, true}, {r, -0.5}, {r * 0.985, 0.5}, {r * 0.94, e1, true}}, sides, 2);
            put(o, a, turnX(dice() * 6), {0, -0.150 + r, z});
            for (int s = -1; s <= 1; s += 2) { Out c; turnedX(c, MaterialId::WoodEnd, {{r * (s > 0 ? 0.94 : 0.96), 0, true}, {0, 0.004, true}}, sides); auto& g = c.of(MaterialId::WoodEnd); for (Out::Corner& k : g) { k.u = k.p.z / 0.22 + 0.5; k.v = k.p.y / 0.22 + 1.05; } put(o, c, s > 0 ? M3{} : turnY(kPi), {s > 0 ? e1 : -e0, -0.150 + r, z}); }
        }
        const int planks = 13;
        for (int i = 0; i < planks; ++i) { const double w = 2.96 / planks, up = 0.004 * dice(), off = 0.012 * (dice() - 0.5), gap = 0.004 * dice(), turn = 0.008 * (dice() - 0.5), grain = dice() * 5; block(o, MaterialId::Wood, {-1.48 + w * (i + 0.5), 0.119 + up, off}, {w / 2 - 0.006 - gap, 0.027, 0.98}, l == 0 ? 0.005 : 0, turnY(turn), 2, 1.0, grain); }
        if (l == 0) {
            for (double x : {-1.33, 0.0, 1.33}) for (double z : {-0.875, 0.875}) for (int k = -1; k <= 1; ++k) {   // lashings
                std::vector<V> loop; for (int i = 0; i <= 10; ++i) { const double a = -2.3 + 4.6 * i / 10; loop.push_back({x + k * 0.022, -0.045 + 0.112 * det::cos(a) * -1 + 0.0, z + 0.112 * det::sin(a)}); }
                tube(o, MaterialId::RopeFibre, loop, 0.011, 5, false, 8);
            }
        }
        t.lods.push_back(o); t.errors.push_back(l * 0.012);
    }
    t.hulls = {boxHull({}, {1.5, 0.15, 1.0})};
    return t;
}

Thing beachBall() {   // radius 1, to be scaled
    Thing t;
    for (int l = 0; l < 3; ++l) {
        Out o; const int n = l == 0 ? 36 : l == 1 ? 18 : 12, m = l == 0 ? 18 : l == 1 ? 9 : 6; const MaterialId c[6] = {MaterialId::BallRed, MaterialId::BallPanels, MaterialId::BallBlue, MaterialId::BallPanels, MaterialId::BallRed, MaterialId::BallPanels};
        auto at = [&](int i, int j) { const double a = 2 * kPi * i / n, b = kPi * j / m - kPi / 2; Out::Corner k; k.n = {det::cos(b) * det::sin(a), det::sin(b), det::cos(b) * det::cos(a)}; const double seam = l == 0 && i % 6 == 0 ? 0.996 : 1; k.p = k.n * seam; k.u = double(i) / n; k.v = double(j) / m; return k; };
        for (int i = 0; i < n; ++i) for (int j = 0; j < m; ++j) o.quad(j == m - 1 || j == 0 ? MaterialId::BallPanels : c[size_t(i * 6 / n)], at(i, j), at(i + 1, j), at(i + 1, j + 1), at(i, j + 1));
        t.lods.push_back(o); t.errors.push_back(l * 0.02);
    }
    return t;
}

Thing stone(int variant) {   // about 1.25 x flat x 1 (radius), to be scaled evenly to at most 1 m
    Thing t; Dice dice(uint32_t(400 + variant * 13)); const double flat = 0.62 + 0.16 * dice(); const uint32_t seed = uint32_t(variant * 31);
    // a pebble worn from a block: many smooth planes, then a skin of small bumps
    std::vector<std::pair<V, double>> cut;
    for (int i = 0; i < 13; ++i) { const double y = 1 - 2 * (i + 0.5) / 13, a = i * 2.39996 + dice() * 0.9, r = std::sqrt(1 - y * y); const V n = unit(V{r * det::cos(a) / 1.25, y / flat, r * det::sin(a)}); const V q{n.x * 1.25, n.y * flat, n.z}; cut.push_back({n, len(q) * (0.74 + 0.20 * dice())}); }
    const Field f = [=](V p) {
        double d = std::sqrt(sq(p.x / 1.22) + sq(p.y / flat) + sq(p.z / 0.98)); d = (d - 1) * std::min(0.98, flat) * 1.05;
        for (const auto& [n, far] : cut) d = smax(d, dot(p, n) - far, 0.13);
        return d + 0.013 * noise(p * 3.1, seed) + 0.0055 * noise(p * 8.3, seed + 5);
    };
    const double cell[3] = {0.075, 0.12, 0.26}, err[3] = {0.0035, 0.013, 0.05};
    Mesh all;
    for (int l = 0; l < 3; ++l) { Out o; Mesh m = net(f, {-1.5, -1.1, -1.3}, {1.5, 1.1, 1.3}, cell[l]); if (l == 0) all = m; thin(m, err[l], &f, l == 2 ? 2 : 0.5); put(o, m, MaterialId::Stone, f, boxUv(0.55)); t.lods.push_back(o); t.errors.push_back(err[l]); }
    Hull h = fit(all.p, 64); for (float& c : h.points) c *= 1.030f;
    t.hulls = {h};
    return t;
}

Thing fence() {   // 2.5 m along x: a post at x = 0 and three rails to the next one
    Thing t; t.floor = 0;
    for (int l = 0; l < 3; ++l) {
        Out o; Dice dice(31); const double b = l == 0 ? 0.006 : 0;
        block(o, MaterialId::Wood, {0, l == 2 ? 0.58 : 0.55, 0}, {0.055, 0.62, 0.055}, l == 0 ? 0.012 : 0, {}, 1, 1, 0.4);
        for (int i = 0; i < 3; ++i) { const double y = 0.34 + 0.34 * i, up = 0.008 * dice(), turn = 0.008 * (dice() - 0.5), grain = dice() * 6; block(o, MaterialId::Wood, {1.25, y + up, 0.068}, {1.275, 0.058, 0.016}, b, turnZ(turn), 0, 1, grain); if (l == 0) for (double q : {-0.022, 0.022}) block(o, MaterialId::Steel, {q, y + q, 0.0855}, {0.006, 0.006, 0.002}, 0); }
        t.lods.push_back(o); t.errors.push_back(l * 0.008);
    }
    t.hulls = {boxHull({1.22, 0.6, 0.03}, {1.28, 0.6, 0.09})};
    return t;
}

Thing lampPost() {   // 6 m, the arm goes towards +z
    Thing t; t.floor = 0;
    for (int l = 0; l < 3; ++l) {
        Out o; const int n = l == 0 ? 12 : l == 1 ? 8 : 4;
        turnedY(o, MaterialId::Steel, {{0.115, 0, true}, {0.115, 1.0, true}, {0.080, 1.05, true}, {0.055, 5.2, true}}, n, 1);
        std::vector<V> arm; const int k = l == 0 ? 7 : l == 1 ? 4 : 2; for (int i = 0; i <= k; ++i) { const double a = kPi / 2 * i / k; arm.push_back({0, 5.2 + 0.75 * det::sin(a), 0.75 * (1 - det::cos(a))}); } arm.push_back({0, 5.98, 1.35});
        tube(o, MaterialId::Steel, arm, 0.045, n, false);
        const Field head = [](V p) { const V q = p - V{0, 5.985, 1.62}; return smax((std::sqrt(sq(q.x / 0.17) + sq(q.y / 0.10) + sq(q.z / 0.40)) - 1) * 0.095, -(q.y + 0.015), 0.012); };
        if (l < 2) { Mesh m = net(head, {-0.22, 5.92, 1.15}, {0.22, 6.13, 2.1}, l ? 0.07 : 0.035); thin(m, l ? 0.015 : 0.004, &head, 1); put(o, m, MaterialId::Steel, head, boxUv(1)); } else block(o, MaterialId::Steel, {0, 6.01, 1.62}, {0.15, 0.045, 0.37}, 0);
        block(o, MaterialId::LampLight, {0, 5.966, 1.62}, {0.115, 0.012, 0.29}, l == 0 ? 0.006 : 0);
        if (l == 0) { block(o, MaterialId::GapDark, {0, 0.62, 0.1105}, {0.045, 0.16, 0.0045}, 0.002); turnedY(o, MaterialId::Concrete, {{0.24, 0.0, true}, {0.22, 0.05, true}, {0.115, 0.055, true}}, 16, 2); }
        t.lods.push_back(o); t.errors.push_back(l * 0.02);
    }
    std::vector<V> c; for (int i = 0; i < 8; ++i) for (double y : {0.0, 5.3}) c.push_back({0.11 * det::cos(i * kPi / 4), y, 0.11 * det::sin(i * kPi / 4)});
    t.hulls = {hullOf(c), boxHull({0, 5.95, 1.05}, {0.17, 0.13, 1.0})};
    return t;
}

Thing startGate() {   // over the road: towers at x = +-5, 5.4 m high; cars pass along z
    Thing t; t.floor = 0;
    for (int l = 0; l < 3; ++l) {
        Out o; const MaterialId m = MaterialId::SteelBrushed; const double w = 0.20; const int n = l == 0 ? 8 : 4;
        auto truss = [&](V from, V to, V a, V b, int bays) {   // four tubes and a zigzag on every side
            const V c[4] = {a * -w + b * -w, a * w + b * -w, a * w + b * w, a * -w + b * w};
            for (const V& q : c) tube(o, m, {from + q, to + q}, 0.026, n, false);
            for (int i = 0; i < bays; ++i) for (int s = 0; s < 4; ++s) { if (l == 2) continue; const V p = lerp(from, to, double(i) / bays), q = lerp(from, to, double(i + 1) / bays); const bool z = (i + s) & 1; tube(o, m, {p + c[z ? s : (s + 1) % 4], q + c[z ? (s + 1) % 4 : s]}, 0.012, l == 0 ? 5 : 3, false); }
        };
        for (double x : {-5.0, 5.0}) { truss({x, 0.12, 0}, {x, 5.2, 0}, {1, 0, 0}, {0, 0, 1}, l == 0 ? 12 : 8); block(o, MaterialId::Concrete, {x, 0.07, 0}, {0.42, 0.07, 0.42}, l == 0 ? 0.015 : 0, {}, 2, 0.8); block(o, MaterialId::PaintRed, {x, 5.24, 0}, {0.26, 0.04, 0.26}, l == 0 ? 0.008 : 0); }
        truss({-4.75, 4.95, 0}, {4.75, 4.95, 0}, {0, 0, 1}, {0, 1, 0}, l == 0 ? 22 : 12);
        for (int s = -1; s <= 1; s += 2) {   // checkered cloth on both sides
            Mesh q; const double z = s * 0.245; const int a = q.add({-4.6, 4.38, z}), b = q.add({4.6, 4.38, z}), c = q.add({4.6, 5.14, z}), d = q.add({-4.6, 5.14, z}); if (s > 0) q.quad(a, b, c, d); else q.quad(b, a, d, c);
            put(o, q, MaterialId::Checker, 0.1, [](V p, V) -> std::array<double, 2> { return {p.x / 1.52, (p.y - 4.38) / 1.52}; });
        }
        if (l < 2) { block(o, MaterialId::PlasticBlack, {0, 4.20, 0}, {0.86, 0.15, 0.10}, l == 0 ? 0.02 : 0); for (int i = -2; i <= 2; ++i) { Out p; turnedX(p, MaterialId::LampBrake, {{0.095, 0.0, true}, {0.07, 0.022}, {0.0, 0.032}}, l == 0 ? 16 : 8); put(o, p, turnY(kPi / 2), {i * 0.32, 4.20, -0.1005}); } }
        t.lods.push_back(o); t.errors.push_back(l * 0.02);
    }
    t.hulls = {boxHull({-5, 2.64, 0}, {0.26, 2.64, 0.26}), boxHull({5, 2.64, 0}, {0.26, 2.64, 0.26}), boxHull({0, 4.78, 0}, {4.75, 0.40, 0.26})};
    return t;
}

using Maker = std::function<Thing()>;
const std::vector<std::pair<std::string, Maker>>& table() {
    static const std::vector<std::pair<std::string, Maker>> t{
        {"crate", [] { return crate(0); }}, {"crate 2", [] { return crate(1); }}, {"chest", [] { return crate(2); }}, {"carton", [] { return crate(3); }}, {"plank", plank}, {"barrel", [] { return barrel(false); }}, {"barrel red", [] { return barrel(true); }}, {"cone", cone},
        {"brick 1", [] { return brick(1); }}, {"brick 2", [] { return brick(2); }}, {"brick 3", [] { return brick(3); }}, {"brick 4", [] { return brick(4); }},
        {"tyre", tyre}, {"tyre stack", [] { return tyreStack(4); }}, {"tyre wall", tyreWall}, {"barrier", barrier}, {"ramp", ramp}, {"flag pole", flagPole}, {"raft", raft}, {"beach ball", beachBall}, {"fence", fence}, {"lamp post", lampPost}, {"start gate", startGate},
        {"stone 1", [] { return stone(1); }}, {"stone 2", [] { return stone(2); }}, {"stone 3", [] { return stone(3); }}, {"stone 4", [] { return stone(4); }}, {"stone 5", [] { return stone(5); }}};
    return t;
}

}  // namespace

std::vector<std::string> propNames() { std::vector<std::string> n; for (const auto& t : table()) n.push_back(t.first); return n; }
bool makeProp(const std::string& name, Model& out) {
    for (const auto& [n, make] : table()) if (n == name) {
        Thing t = make(); PartIn p; p.name = "body"; p.lods = std::move(t.lods); p.errors = std::move(t.errors);
        Occlusion how; how.floor = t.floor; how.reach = 0.7; occlude({&p}, how);
        out = {}; out.name = name; out.hulls = std::move(t.hulls); finish(out, {p});
        return true;
    }
    return false;
}

}  // namespace models
