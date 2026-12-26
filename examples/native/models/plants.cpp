// Trees, bushes and grass: few triangles with cut-out leaves. The crowns are clumps on branches; the normals of the
// leaves point out of the clump and the crown, so that a heap of flat cards is lit like round things.
#include <map>

#include "bvh.h"
#include "parts.h"

namespace models {
using namespace kit;

namespace {

struct Plant { std::vector<Out> lods; std::vector<double> errors; double width = 1, height = 1, trunk = 0, trunkHigh = 0; int cell = -1; };

// Where the light comes from for a leaf: out of its own clump, out of the crown, and somewhat from above
struct Clump { V at; double r = 0; };
struct Crown { V mid; double top = 0, low = 0, wide = 1; };

// Square cards on the skin of a clump, in all directions; `size`: half a card
void leaves(Out& o, const Clump& c, const Crown& crown, int n, double size, double sway, Dice& dice) {
    const double turn = dice() * 6.28;
    for (int i = 0; i < n; ++i) {
        const double y = n < 3 ? 0.35 - 0.5 * i : 1 - 1.75 * (i + 0.5) / n, a = turn + i * 2.39996 + dice() * 0.7, r = std::sqrt(1 - y * y);
        const V d{det::cos(a) * r, y, det::sin(a) * r}, p = c.at + V{d.x, d.y * 0.80, d.z} * (c.r * (i % 5 == 4 ? 0.35 : 0.70 + 0.25 * dice()));
        const V look = unit(d + V{dice() - 0.5, dice() - 0.2, dice() - 0.5} * 1.5), right = unit(cross(std::fabs(look.y) < 0.9 ? V{0, 1, 0} : V{1, 0, 0}, look)), up = cross(look, right);
        const double t = dice() * 6.28, s = size * (0.80 + 0.45 * dice()), ct = det::cos(t), st = det::sin(t); const V e = right * ct + up * st, f = up * ct - right * st;
        Out::Corner q[4]; const double k[4][2] = {{-1, -1}, {1, -1}, {1, 1}, {-1, 1}};
        for (int j = 0; j < 4; ++j) {
            q[j].p = p + e * (k[j][0] * s) + f * (k[j][1] * s);
            q[j].n = unit(unit(q[j].p - c.at) * 0.75 + unit(q[j].p - crown.mid) * 0.60 + V{0, 0.45, 0});
            q[j].u = k[j][0] * 0.5 + 0.5; q[j].v = k[j][1] * 0.5 + 0.5; q[j].extra = sway;
            // open to the sky: outside of the clump, high in the clump, high in the crown
            const V in = q[j].p - c.at; const double high = std::clamp((q[j].p.y - crown.low) / (crown.top - crown.low), 0.0, 1.0), out = std::clamp(det::hypot(q[j].p.x - crown.mid.x, q[j].p.z - crown.mid.z) / crown.wide, 0.0, 1.0);
            q[j].ao = std::clamp(0.16 + 0.24 * std::clamp(in.y / c.r + 0.5, 0.0, 1.3) + 0.12 * std::min(len(in) / c.r, 1.3) + 0.26 * high + 0.24 * out, 0.12, 1.0);
        }
        o.quad(MaterialId::Leaves, q[0], q[1], q[2], q[3]);
    }
}

void bough(Out& o, V a, V b, double r0, double r1, int sides, double bend, double sway) {   // tapered and bent
    const V d = b - a, side = unit(cross(d, {0.3, 1, 0.2})); const int n = 3; std::vector<V> c;
    for (int i = 0; i <= n; ++i) { const double t = double(i) / n; c.push_back(lerp(a, b, t) + side * (bend * det::sin(t * kPi))); }
    std::vector<std::vector<Out::Corner>> ring; double along = 0;
    for (int i = 0; i <= n; ++i) {
        const V w = unit(c[size_t(std::min(i + 1, n))] - c[size_t(std::max(i - 1, 0))]), e = unit(cross(w, {0.31, 0.2, 1})), f = cross(w, e); const double r = lerp(r0, r1, double(i) / n);
        if (i) along += len(c[size_t(i)] - c[size_t(i - 1)]);
        ring.emplace_back();
        for (int k = 0; k <= sides; ++k) { const double t = 2 * kPi * k / sides; Out::Corner q; q.n = e * det::cos(t) + f * det::sin(t); q.p = c[size_t(i)] + q.n * r; q.u = double(k) / sides * std::max(1.0, std::round(r0 * 9)); q.v = along * 0.7; q.extra = sway * i / n; ring.back().push_back(q); }
    }
    for (int i = 0; i < n; ++i) for (int k = 0; k < sides; ++k) o.quad(MaterialId::Bark, ring[size_t(i)][size_t(k)], ring[size_t(i)][size_t(k + 1)], ring[size_t(i + 1)][size_t(k + 1)], ring[size_t(i + 1)][size_t(k)]);
}

struct Tree { double high, wide, low, trunk; int clumps, limbs; double clump; bool slim; };
Plant broadleaf(uint32_t seed, const Tree& t) {
    Plant p; p.trunk = t.trunk; p.trunkHigh = t.high * 0.42;
    Dice first(seed); std::vector<Clump> c; const double turn = first() * 6.28;
    const V lean{0.5 * (first() - 0.5), 0, 0.5 * (first() - 0.5)};
    // clumps in a spiral over the crown, each of its own size and reach: gaps between them let the sky through
    for (int i = 0; i < t.clumps; ++i) {
        const double h = (i + 0.35 + 0.4 * first()) / t.clumps, a = turn + i * 2.39996 + 0.7 * (first() - 0.5);
        const double wide = t.slim ? det::sin(kPi * (0.16 + 0.80 * h)) * (0.70 + 0.45 * first()) : std::sqrt(std::max(0.0, 1 - sq((h - 0.30) / 0.80))) * (0.68 + 0.42 * first());
        const double r = t.clump * (0.75 + 0.50 * first()) * (1.12 - 0.35 * h), reach = std::max(0.0, t.wide * wide - r * 0.55);
        c.push_back({lean * h + V{det::cos(a) * reach, lerp(t.low, t.high - r, h), det::sin(a) * reach}, r});
    }
    if (!t.slim) c.push_back({lean * 0.6 + V{0, lerp(t.low, t.high, 0.52), 0}, t.clump * 1.15});       // the dark middle
    const Crown crown{lean * 0.5 + V{0, lerp(t.low, t.high, 0.35), 0}, t.high, t.low - t.clump * 0.6, t.wide};
    double w = 0, top = 0; for (const Clump& q : c) { w = std::max({w, std::fabs(q.at.x) + q.r, std::fabs(q.at.z) + q.r}); top = std::max(top, q.at.y + q.r); }
    p.width = w * 2.2; p.height = top * 1.06;
    for (int l = 0; l < 2; ++l) {
        Out o; Dice dice(seed + 77);
        const V fork = lean * 0.35 + V{0.10, t.slim ? t.high * 0.62 : t.low + 0.10, -0.06};
        bough(o, {0, -0.15, 0}, fork, t.trunk * 1.25, t.trunk * (t.slim ? (l ? 0.12 : 0.45) : 0.72), l ? 4 : 7, 0.10, 0.05);
        const int limbs = l ? 2 : t.limbs;
        for (int i = 0; i < limbs; ++i) {
            const Clump& to = c[size_t(i * t.clumps / limbs)]; const double from = t.slim ? std::clamp(to.at.y - 0.25 * t.wide - 0.4, 1.0, fork.y) : fork.y - 0.12 * (i % 3), bend = 0.25 * (dice() - 0.5);
            bough(o, V{fork.x * from / fork.y, from, fork.z * from / fork.y}, to.at + V{0, to.r * 0.2, 0}, t.trunk * (t.slim ? 0.28 : 0.50), t.trunk * 0.10, 3, bend, 0.3);
        }
        const size_t cards = l ? size_t(t.slim ? 29 : 38) : size_t(t.slim ? 129 : 188); const size_t each = cards / c.size(), more = cards % c.size();
        for (size_t i = 0; i < c.size(); ++i) leaves(o, c[i], crown, int(each + (i < more)), c[i].r * (l ? 1.08 : 0.62), 0.35 + 0.35 * dice(), dice);
        p.lods.push_back(o); p.errors.push_back(l * 0.15);
    }
    return p;
}

Plant pine(uint32_t seed, double high, double wide) {
    Plant p; p.width = wide * 2.3; p.height = high * 1.03; p.trunk = 0.14; p.trunkHigh = high * 0.5;
    for (int l = 0; l < 2; ++l) {
        Out o; Dice dice(seed); const int n = l ? 43 : 97;
        bough(o, {0, -0.15, 0}, {0, high * 0.95, 0}, 0.17, 0.025, l ? 4 : 6, 0.0, 0.2);
        const double turn = dice() * 6.28;
        auto roof = [&](V root, V d, double reach, double hw, double fold, double ao) {     // a branch: two halves that hang down
            const V side = unit(cross({0.001, 1, 0}, d)), up = cross(d, side);
            for (int s = -1; s <= 1; s += 2) {
                const V out = side * (hw * s) - up * (fold * hw), at[4] = {root, root + d * reach, root + d * reach + out, root + out}; Out::Corner q[4];
                for (int e = 0; e < 4; ++e) {
                    const bool tip = e == 1 || e == 2; const double r = det::hypot(at[e].x, at[e].z);
                    q[e].p = at[e]; q[e].n = unit(V{at[e].x, 0, at[e].z} * (r > 0.05 ? 0.8 / r : 0.0) + side * (0.30 * s * (e > 1)) + V{0, 0.75, 0});
                    q[e].u = tip ? 0.985 : 0.015; q[e].v = e < 2 ? 0.5 : 0.5 + s * 0.485; q[e].extra = tip ? 0.45 : 0.12; q[e].ao = std::clamp(tip ? ao : ao * 0.45, 0.0, 1.0);
                }
                if (s < 0) o.quad(MaterialId::Needles, q[0], q[1], q[2], q[3]); else o.quad(MaterialId::Needles, q[3], q[2], q[1], q[0]);
            }
        };
        // one long spiral with irregular steps, so that no floors show; closer together towards the top
        for (int i = 0; i < n; ++i) {
            const double h = 1 - det::pow(1 - (i + 0.8 * dice()) / (n + 1), 0.80), y = high * lerp(0.13, 0.955, h), a = turn + i * 2.39996 + 0.9 * (dice() - 0.5);
            const double full = wide * det::pow(1 - h, 0.80) * (h < 0.1 ? 0.80 + 2 * h : 1.0) + 0.20, reach = full * (0.72 + 0.42 * dice()), droop = lerp(0.48, -0.55, h * h) + 0.30 * (dice() - 0.5), fold = 0.45 + 0.35 * dice(), ao = 0.50 + 0.35 * h + 0.15 * dice();
            roof({0, y + 0.18 * reach, 0}, unit(V{det::cos(a), -droop, det::sin(a)}), reach, std::min((l ? 0.66 : 0.47) * reach + 0.06, reach), fold, ao);
        }
        for (int i = 0; i < (l ? 1 : 2); ++i) roof({0, high * 0.90, 0}, unit(V{0.03, 1, 0.02 - 0.05 * i}), high * 0.115, 0.20, i ? 0.8 : 0.0, 1.0);      // the top
        p.lods.push_back(o); p.errors.push_back(l * 0.15);
    }
    return p;
}

Plant bush(uint32_t seed) {
    Plant p; Dice first(seed); std::vector<Clump> c; const double turn = first() * 6.28;
    for (int i = 0; i < 6; ++i) { const double a = turn + i * 1.2566 + 0.5 * first(), r = 0.36 + 0.14 * first(), far = i == 5 ? 0.05 : 0.40 + 0.12 * first(); c.push_back({{det::cos(a) * far, i == 5 ? 0.78 : 0.30 + 0.24 * first(), det::sin(a) * far}, r}); }
    p.width = 2.1; p.height = 1.35; const Crown crown{{0, 0.15, 0}, 1.2, -0.25, 0.95};
    for (int l = 0; l < 2; ++l) {
        Out o; Dice dice(seed + 5);
        for (size_t i = 0; i < c.size(); ++i) leaves(o, c[i], crown, l ? (i < 3 ? 2 : 1) : (i < 4 ? 6 : 5), c[i].r * (l ? 1.35 : 0.75), 0.3, dice);
        for (Out::Group& g : o.groups) for (Out::Corner& q : g.c) q.p.y = std::max(q.p.y, -0.04);
        p.lods.push_back(o); p.errors.push_back(l * 0.06);
    }
    return p;
}

Plant grass(uint32_t seed) {
    Plant p; p.width = 0.6; p.height = 0.4;
    for (int l = 0; l < 2; ++l) {
        Out o; Dice dice(seed); const int n = l ? 2 : 4;
        for (int i = 0; i < n; ++i) {
            const double a = kPi * i / n + 0.3 * dice(), h = 0.34 + 0.10 * dice(), w = 0.26 + 0.05 * dice(), lean = 0.10 * (dice() - 0.5); const V r{det::cos(a), 0, det::sin(a)}, f{-r.z, 0, r.x}, c = f * (0.07 * (dice() - 0.5));
            Out::Corner q[4]; const V at[4] = {c - r * w, c + r * w, c + r * w + V{0, h, 0} + f * lean, c - r * w + V{0, h, 0} + f * lean};
            for (int k = 0; k < 4; ++k) { q[k].p = at[k] - V{0, 0.01, 0}; q[k].n = unit(V{0, 1, 0} + f * 0.15); q[k].u = k == 1 || k == 2 ? 1 : 0; q[k].v = k > 1 ? 0.985 : 0.006; q[k].extra = k > 1 ? 1 : 0; q[k].ao = k > 1 ? 1 : 0.45; }
            o.quad(MaterialId::Grass, q[0], q[1], q[2], q[3]);
        }
        p.lods.push_back(o); p.errors.push_back(l * 0.05);
    }
    return p;
}

Plant of(Plant p, int cell) { p.cell = cell; return p; }      // its place in the picture of far plants
const std::vector<std::pair<std::string, std::function<Plant()>>>& table() {
    static const std::vector<std::pair<std::string, std::function<Plant()>>> t{
        {"tree oak", [] { return of(broadleaf(3, {6.9, 2.7, 2.7, 0.21, 13, 7, 0.98, false}), 0); }},
        {"tree birch", [] { return of(broadleaf(8, {8.3, 1.75, 2.6, 0.11, 13, 6, 0.74, true}), 1); }},
        {"tree pine", [] { return of(pine(5, 8.5, 1.9), 2); }},
        {"bush", [] { return of(bush(6), 3); }},
        {"grass", [] { return grass(4); }},
        {"tree oak 2", [] { return of(broadleaf(21, {7.8, 2.9, 3.0, 0.25, 14, 7, 1.02, false}), 0); }},
        {"tree oak 3", [] { return of(broadleaf(34, {5.6, 2.4, 2.1, 0.17, 11, 6, 0.95, false}), 0); }},
        {"tree birch 2", [] { return of(broadleaf(52, {7.2, 1.55, 2.2, 0.10, 12, 6, 0.70, true}), 1); }},
        {"tree pine 2", [] { return of(pine(17, 6.9, 1.75), 2); }},
        {"tree pine 3", [] { return of(pine(29, 10.2, 2.1), 2); }},
        {"bush 2", [] { return of(bush(15), 3); }}};
    return t;
}
PartIn shaded(Plant& p) {
    PartIn in; in.name = "body"; in.kind = Part::Plant; in.lods = p.lods; in.errors = p.errors;
    Occlusion how; how.reach = 1.6; how.floor = 0; how.rays = 24;
    occlude({&in}, how);
    for (size_t l = 0; l < in.lods.size(); ++l) for (size_t g = 0; g < in.lods[l].groups.size(); ++g) if (material(in.lods[l].groups[g].material).cutout)
        for (size_t i = 0; i < in.lods[l].groups[g].c.size(); ++i) in.lods[l].groups[g].c[i].ao = p.lods[l].groups[g].c[i].ao;      // leaves know theirs: cards with holes do not count above
    return in;
}

}  // namespace

std::vector<std::string> plantNames() { std::vector<std::string> n; for (const auto& t : table()) n.push_back(t.first); return n; }

bool makePlant(const std::string& name, Model& out) {
    for (const auto& [n, make] : table()) if (n == name) {
        Plant p = make(); std::vector<PartIn> parts{shaded(p)};
        if (p.cell >= 0) {   // two crossed pictures; the renderer may also turn one to the eye
            PartIn c; c.name = "card"; c.kind = Part::Card; Out o; const double h = p.height, w = p.width / 2, u0 = (p.cell % 2) * 0.5, v0 = (p.cell / 2) * 0.5, e = 0.004;
            for (int i = 0; i < 2; ++i) {      // the normals are those of a round crown, the same from both sides
                const V r = i ? V{0, 0, 1} : V{1, 0, 0}; Out::Corner q[4]; const double s[4][2] = {{-1, 0}, {1, 0}, {1, 1}, {-1, 1}};
                for (int k = 0; k < 4; ++k) { q[k].p = r * (s[k][0] * w) + V{0, s[k][1] * h, 0}; q[k].n = unit(r * (s[k][0] * 0.55) + V{0, 0.80 + 0.25 * s[k][1], 0}); q[k].u = u0 + e + (0.5 - 2 * e) * (s[k][0] * 0.5 + 0.5); q[k].v = v0 + e + (0.5 - 2 * e) * s[k][1]; q[k].extra = s[k][1] * 0.3; }
                o.quad(MaterialId::CardTree, q[0], q[1], q[2], q[3]);
            }
            c.lods.push_back(o); c.errors.push_back(0.3); parts.push_back(c);
        }
        out = {}; out.name = name; finish(out, parts);
        if (p.trunk > 0) { std::vector<V> c; for (int i = 0; i < 8; ++i) for (double y : {0.0, p.trunkHigh}) c.push_back({p.trunk * det::cos(i * kPi / 4), y, p.trunk * det::sin(i * kPi / 4)}); out.hulls = {hullOf(c)}; }
        return true;
    }
    return false;
}

Texture treeCards() {
    constexpr int N = 128, S = 3; Texture t; t.id = TextureId::TreeCards; t.width = t.height = N * 2; t.bytes.assign(size_t(N * N) * 16, 0);
    std::map<TextureId, Texture> tex; std::array<bool, 4> drawn{};
    for (const auto& [name, make] : table()) {
        Plant p = make(); if (p.cell < 0 || drawn[size_t(p.cell)]) continue;
        drawn[size_t(p.cell)] = true;      // the first of a kind stands for all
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
                    for (size_t i = 0; i < 3; ++i) s[i] += double(mat.colour[i]) * z[i] / 128.0 * (0.12 + 0.88 * ao);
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
