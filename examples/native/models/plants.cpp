// Trees, a bush and grass: few triangles with cut-out leaves. Normals point away from the middle of the crown, so
// that a heap of flat cards is lit like one round thing.
#include <map>

#include "bvh.h"
#include "parts.h"

namespace models {
using namespace kit;

namespace {

struct Plant { std::vector<Out> lods; std::vector<double> errors; double width = 1, height = 1, trunk = 0, trunkHigh = 0; int cell = -1; };

// A square card: middle, its own right and up, half sizes, light from `round` (middle of the crown)
void card(Out& o, MaterialId m, V c, V right, V up, double hw, double hh, V round, double sway) {
    Out::Corner q[4]; const double s[4][2] = {{-1, -1}, {1, -1}, {1, 1}, {-1, 1}};
    for (int i = 0; i < 4; ++i) { q[i].p = c + right * (s[i][0] * hw) + up * (s[i][1] * hh); q[i].n = unit(unit(q[i].p - round) + V{0, 0.35, 0}); q[i].u = s[i][0] * 0.5 + 0.5; q[i].v = s[i][1] * 0.5 + 0.5; q[i].extra = sway; }
    o.quad(m, q[0], q[1], q[2], q[3]);
}

void bough(Out& o, V a, V b, double r0, double r1, int sides, double bend, double sway) {   // tapered and bent
    const V d = b - a, side = unit(cross(d, {0.3, 1, 0.2})); const int n = 3; std::vector<V> c;
    for (int i = 0; i <= n; ++i) { const double t = double(i) / n; c.push_back(lerp(a, b, t) + side * (bend * std::sin(t * kPi))); }
    std::vector<std::vector<Out::Corner>> ring; double along = 0;
    for (int i = 0; i <= n; ++i) {
        const V w = unit(c[size_t(std::min(i + 1, n))] - c[size_t(std::max(i - 1, 0))]), e = unit(cross(w, {0.31, 0.2, 1})), f = cross(w, e); const double r = lerp(r0, r1, double(i) / n);
        if (i) along += len(c[size_t(i)] - c[size_t(i - 1)]);
        ring.emplace_back();
        for (int k = 0; k <= sides; ++k) { const double t = 2 * kPi * k / sides; Out::Corner q; q.n = e * std::cos(t) + f * std::sin(t); q.p = c[size_t(i)] + q.n * r; q.u = double(k) / sides * std::max(1.0, std::round(r0 * 9)); q.v = along * 0.7; q.extra = sway * i / n; ring.back().push_back(q); }
    }
    for (int i = 0; i < n; ++i) for (int k = 0; k < sides; ++k) o.quad(MaterialId::Bark, ring[size_t(i)][size_t(k)], ring[size_t(i)][size_t(k + 1)], ring[size_t(i + 1)][size_t(k + 1)], ring[size_t(i + 1)][size_t(k)]);
}

Plant broadleaf(uint32_t seed, double high, V crown, double trunkR, bool slim) {
    Plant p; p.width = crown.x * 2.5; p.height = high * 1.06; p.trunk = trunkR; p.trunkHigh = high * 0.45;
    const V mid{0, high - crown.y, 0};
    for (int l = 0; l < 2; ++l) {
        Out o; Dice dice(seed); const int sides = l ? 5 : 8;
        const V fork{0.12, high * (slim ? 0.55 : 0.36), -0.08};
        bough(o, {0, -0.15, 0}, fork, trunkR * 1.25, trunkR * 0.75, sides, 0.10, 0.05);
        const int arms = slim ? 4 : 6;
        for (int i = 0; i < arms; ++i) {
            const double a = i * 2.39996 + dice() * 0.5, up = 0.15 + 0.75 * i / arms; const V to = mid + V{std::cos(a) * crown.x * 0.62 * (1 - up * 0.6), crown.y * (up - 0.25), std::sin(a) * crown.z * 0.62 * (1 - up * 0.6)};
            if (l && i % 2) continue;
            bough(o, fork - V{0, 0.10 * (arms - i), 0}, to, trunkR * 0.45, trunkR * 0.12, l ? 3 : 5, 0.18 * (dice() - 0.5), 0.3);
        }
        const int n = l ? 26 : slim ? 120 : 170; const double size = (l ? 0.60 : 0.31) * std::min(crown.x, crown.y);
        for (int i = 0; i < n; ++i) {
            const double y = 1 - 2 * (i + 0.5) / n, a = i * 2.39996 + dice() * 0.6, r = std::sqrt(1 - y * y), deep = i % 4 == 0 ? 0.50 : 0.72 + 0.20 * dice();
            const double lump = 1 + 0.16 * noise(V{std::cos(a) * r, y, std::sin(a) * r} * 2.3, seed);
            const V d{std::cos(a) * r, y, std::sin(a) * r}, c = mid + V{d.x * crown.x, d.y * crown.y * (y < 0 ? 0.80 : 1), d.z * crown.z} * (deep * lump);
            const V look = unit(d + V{dice() - 0.5, dice() - 0.5, dice() - 0.5} * 1.3), right = unit(cross(std::fabs(look.y) < 0.9 ? V{0, 1, 0} : V{1, 0, 0}, look)), up = cross(look, right);
            const double t = dice() * 6.28, s = size * (0.85 + 0.35 * dice());
            card(o, MaterialId::Leaves, c, right * std::cos(t) + up * std::sin(t), up * std::cos(t) - right * std::sin(t), s, s, mid - V{0, crown.y * 0.3, 0}, 0.35 + 0.4 * dice());
        }
        p.lods.push_back(o); p.errors.push_back(l * 0.15);
    }
    return p;
}

Plant pine(uint32_t seed, double high, double wide) {
    Plant p; p.width = wide * 2.15; p.height = high * 1.02; p.trunk = 0.14; p.trunkHigh = high * 0.5;
    for (int l = 0; l < 2; ++l) {
        Out o; Dice dice(seed); const int tiers = l ? 9 : 15;
        bough(o, {0, -0.15, 0}, {0, high * 0.97, 0}, 0.17, 0.02, l ? 4 : 7, 0.0, 0.2);
        for (int i = 0; i < tiers; ++i) {
            const double t = double(i) / (tiers - 1), y = high * lerp(0.17, 0.975, t), r = wide * std::pow(1 - t, 0.85) + 0.30; const int n = l ? 5 : int(std::lround(lerp(8, 5, t)));
            for (int k = 0; k < n; ++k) {
                const double a = 2 * kPi * (k + 0.5 * (i & 1) + 0.25 * dice()) / n, droop = 0.42 + 0.14 * dice() - 0.10 * t, reach = r * (0.88 + 0.2 * dice());
                const V d = unit(V{std::cos(a), -droop, std::sin(a)}), side = unit(cross({0, 1, 0}, d)), up = cross(d, side); const V root{0, y + 0.05, 0}; const double hw = std::min(l ? 0.62 : 0.50, 0.36 + 0.1 / reach) * reach;
                for (int s = -1; s <= 1; s += 2) {   // two halves like a roof
                    Out::Corner q[4]; const V out = side * (hw * s) - up * (0.62 * hw);
                    const V at[4] = {root, root + d * reach, root + d * reach + out, root + out};
                    for (int e = 0; e < 4; ++e) { q[e].p = at[e]; const V n0{at[e].x, 0.6 + 0.4 * (at[e].y - y), at[e].z}; q[e].n = unit(n0); q[e].u = e == 1 || e == 2 ? 0.985 : 0.015; q[e].v = e < 2 ? 0.5 : 0.5 + s * 0.485; q[e].extra = e == 1 || e == 2 ? 0.45 : 0.12; }
                    if (s < 0) o.quad(MaterialId::Needles, q[0], q[1], q[2], q[3]); else o.quad(MaterialId::Needles, q[3], q[2], q[1], q[0]);
                }
            }
        }
        p.lods.push_back(o); p.errors.push_back(l * 0.15);
    }
    return p;
}

Plant bush(uint32_t seed) {
    Plant p; p.width = 1.9; p.height = 1.25;
    for (int l = 0; l < 2; ++l) {
        Out o; Dice dice(seed); const int n = l ? 9 : 34;
        for (int i = 0; i < n; ++i) {
            const double y = 0.95 - 0.95 * (i + 0.5) / n, a = i * 2.39996 + dice(), r = std::sqrt(1 - y * y), s = (l ? 0.46 : 0.27) * (0.9 + 0.3 * dice()); const V d{std::cos(a) * r, y, std::sin(a) * r}, c = V{d.x * 0.62, 0.16 + d.y * 0.72, d.z * 0.62} * (i % 3 == 0 ? 0.65 : 0.95);
            const V look = unit(d + V{dice() - 0.5, dice() - 0.5, dice() - 0.5}), right = unit(cross(std::fabs(look.y) < 0.9 ? V{0, 1, 0} : V{1, 0, 0}, look)), up = cross(look, right);
            card(o, MaterialId::Leaves, c + V{0, 0.06, 0}, right, up, s, s, {0, -0.1, 0}, 0.3);
        }
        p.lods.push_back(o); p.errors.push_back(l * 0.06);
    }
    return p;
}

Plant grass(uint32_t seed) {
    Plant p; p.width = 0.6; p.height = 0.4;
    for (int l = 0; l < 2; ++l) {
        Out o; Dice dice(seed); const int n = l ? 2 : 4;
        for (int i = 0; i < n; ++i) {
            const double a = kPi * i / n + 0.3 * dice(), h = 0.34 + 0.10 * dice(), w = 0.26 + 0.05 * dice(), lean = 0.10 * (dice() - 0.5); const V r{std::cos(a), 0, std::sin(a)}, f{-r.z, 0, r.x}, c = f * (0.07 * (dice() - 0.5));
            Out::Corner q[4]; const V at[4] = {c - r * w, c + r * w, c + r * w + V{0, h, 0} + f * lean, c - r * w + V{0, h, 0} + f * lean};
            for (int k = 0; k < 4; ++k) { q[k].p = at[k] - V{0, 0.01, 0}; q[k].n = unit(V{0, 1, 0} + f * 0.15); q[k].u = k == 1 || k == 2 ? 1 : 0; q[k].v = k > 1 ? 0.985 : 0.006; q[k].extra = k > 1 ? 1 : 0; }
            o.quad(MaterialId::Grass, q[0], q[1], q[2], q[3]);
        }
        p.lods.push_back(o); p.errors.push_back(l * 0.05);
    }
    return p;
}

const std::vector<std::pair<std::string, std::function<Plant()>>>& table() {
    static const std::vector<std::pair<std::string, std::function<Plant()>>> t{
        {"tree oak", [] { Plant p = broadleaf(3, 6.8, {2.5, 2.2, 2.4}, 0.21, false); p.cell = 0; return p; }}, {"tree birch", [] { Plant p = broadleaf(8, 8.2, {1.55, 2.9, 1.5}, 0.12, true); p.cell = 1; return p; }},
        {"tree pine", [] { Plant p = pine(5, 8.5, 1.9); p.cell = 2; return p; }}, {"bush", [] { Plant p = bush(6); p.cell = 3; return p; }}, {"grass", [] { return grass(4); }}};
    return t;
}
PartIn shaded(Plant& p) {
    PartIn in; in.name = "body"; in.kind = Part::Plant; in.lods = p.lods; in.errors = p.errors;
    Occlusion how; how.reach = 1.6; how.floor = 0; how.rays = 24;
    occlude({&in}, how);
    // cards do not cover each other in the count above: the inside of a crown is dark by its depth
    for (Out& o : in.lods) for (Out::Group& g : o.groups) for (Out::Corner& c : g.c) if (material(g.material).cutout) {
        const double u = std::clamp(std::hypot(c.p.x, c.p.z) / (p.width * 0.42), 0.0, 1.0), h = std::clamp(c.p.y / p.height, 0.0, 1.0);
        c.ao = g.material == MaterialId::Grass ? 0.45 + 0.55 * h : std::clamp(0.30 + 0.45 * u + 0.45 * h, 0.0, 1.0);
    }
    return in;
}

}  // namespace

std::vector<std::string> plantNames() { std::vector<std::string> n; for (const auto& t : table()) n.push_back(t.first); return n; }

bool makePlant(const std::string& name, Model& out) {
    for (const auto& [n, make] : table()) if (n == name) {
        Plant p = make(); std::vector<PartIn> parts{shaded(p)};
        if (p.cell >= 0) {   // two crossed pictures; the renderer may also turn one to the eye
            PartIn c; c.name = "card"; c.kind = Part::Card; Out o; const double h = p.height, w = p.width / 2, u0 = (p.cell % 2) * 0.5, v0 = (p.cell / 2) * 0.5, e = 0.004;
            for (int i = 0; i < 2; ++i) {
                const V r = i ? V{0, 0, 1} : V{1, 0, 0}, f = i ? V{-1, 0, 0} : V{0, 0, 1}; Out::Corner q[4]; const double s[4][2] = {{-1, 0}, {1, 0}, {1, 1}, {-1, 1}};
                for (int k = 0; k < 4; ++k) { q[k].p = r * (s[k][0] * w) + V{0, s[k][1] * h, 0}; q[k].n = unit(r * (s[k][0] * 0.6) + V{0, 0.5 + 0.5 * s[k][1], 0} + f * 0.5); q[k].u = u0 + e + (0.5 - 2 * e) * (s[k][0] * 0.5 + 0.5); q[k].v = v0 + e + (0.5 - 2 * e) * s[k][1]; q[k].extra = s[k][1] * 0.3; }
                o.quad(MaterialId::CardTree, q[0], q[1], q[2], q[3]);
            }
            c.lods.push_back(o); c.errors.push_back(0.3); parts.push_back(c);
        }
        out = {}; out.name = name; finish(out, parts);
        if (p.trunk > 0) { std::vector<V> c; for (int i = 0; i < 8; ++i) for (double y : {0.0, p.trunkHigh}) c.push_back({p.trunk * std::cos(i * kPi / 4), y, p.trunk * std::sin(i * kPi / 4)}); out.hulls = {hullOf(c)}; }
        return true;
    }
    return false;
}

Texture treeCards() {
    constexpr int N = 128, S = 3; Texture t; t.id = TextureId::TreeCards; t.width = t.height = N * 2; t.bytes.assign(size_t(N * N) * 16, 0);
    std::map<TextureId, Texture> tex;
    for (const auto& [name, make] : table()) {
        Plant p = make(); if (p.cell < 0) continue;
        const PartIn in = shaded(p); Bvh b; std::vector<std::pair<const Out::Corner*, MaterialId>> tri;
        for (const Out::Group& g : in.lods[0].groups) { const TextureId id = material(g.material).texture; if (!tex.count(id)) tex[id] = texture(id); for (size_t i = 0; i + 2 < g.c.size(); i += 3) { auto f = [](V v) { return F3{float(v.x), float(v.y), float(v.z)}; }; b.add(f(g.c[i].p), f(g.c[i + 1].p), f(g.c[i + 2].p), int(tri.size())); tri.push_back({&g.c[i], g.material}); } }
        b.build();
        double mean[3] = {0, 0, 0}; int hits = 0; std::vector<std::array<double, 4>> px(size_t(N * N));
        for (int y = 0; y < N; ++y) for (int x = 0; x < N; ++x) {
            std::array<double, 4> s{0, 0, 0, 0};
            for (int k = 0; k < S * S; ++k) {
                F3 o{float(((x + (k % S + 0.5) / S) / N - 0.5) * p.width), float((y + (k / S + 0.5) / S) / N * p.height), 20};
                for (int skip = 0; skip < 60; ++skip) {
                    Bvh::Hit h; if (!b.trace(o, {0, 0, -1}, h, false)) break;
                    const auto& [c, m] = tri[size_t(h.id)]; const Material& mat = material(m); const Texture& q = tex[mat.texture]; const double w = 1 - double(h.u) - double(h.v), u = c[0].u * w + c[1].u * double(h.u) + c[2].u * double(h.v), v = c[0].v * w + c[1].v * double(h.u) + c[2].v * double(h.v), ao = c[0].ao * w + c[1].ao * double(h.u) + c[2].ao * double(h.v);
                    const uint8_t* z = &q.bytes[size_t(int((v - std::floor(v)) * q.height) % q.height * q.width + int((u - std::floor(u)) * q.width) % q.width) * 4];
                    if (mat.cutout && z[3] < 128) { o.z -= h.t + 0.001f; continue; }
                    for (size_t i = 0; i < 3; ++i) s[i] += double(mat.colour[i]) * z[i] / 128.0 * (0.35 + 0.65 * ao);
                    s[3] += 1; break;
                }
            }
            if (s[3] > 0) { for (size_t i = 0; i < 3; ++i) { s[i] /= s[3]; mean[i] += s[i]; } ++hits; } s[3] /= S * S; px[size_t(y * N + x)] = s;
        }
        for (int y = 0; y < N; ++y) for (int x = 0; x < N; ++x) {
            const auto& s = px[size_t(y * N + x)]; uint8_t* o = &t.bytes[size_t(((p.cell / 2) * N + y) * 2 * N + (p.cell % 2) * N + x) * 4];
            for (size_t i = 0; i < 3; ++i) o[i] = uint8_t(std::clamp((s[3] > 0 ? s[i] : mean[i] / std::max(1, hits)) / double(material(MaterialId::CardTree).colour[i]) * 128 + 0.5, 0.0, 255.0));
            o[3] = uint8_t(s[3] * 255 + 0.5);
        }
    }
    addMips(t, true);
    return t;
}

}  // namespace models
