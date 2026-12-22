// D3 Physics 3D: burning in the air of the grid.
//
// Two ways to find out how fast. Both end in the same place: a whole number of quanta of each
// reaction is taken from the reactants and given to the products, so atoms are exact, and the heat
// follows from the enthalpies of formation.
//
// Simplified (default). A flame is thinner than a cell, so the cell is treated as a place where fuel
// and air meet at the pace of mixing. It burns if it is above the ignition temperature or if a flame
// has reached it, and if the oxygen in it could heat its own mixture above the critical flame
// temperature; both the rule and the mixing time sqrt(2 h / g) are those of the Fire Dynamics
// Simulator, https://nvlpubs.nist.gov/nistpubs/SpecialPublications/NIST.SP.1018e6.pdf (5.2.3, 5.2.4).
// A flame crosses a mixed cloud at the speed given in the table through the gas, whatever the size of
// the cells; the wind of its own expansion carries it on. At most one cell per tick.
//
// Kinetic (EXPERIMENTAL). Global Arrhenius laws, k(T) from a table with 1 K steps. Every group of
// four cells takes its own small steps: short while the temperature runs away, long before and
// after. A step is second order and cannot use up more than there is. In a cell with a pilot flame the
// rates are those of kPilot, since its mean temperature says nothing about the flame inside it.
#include <algorithm>
#include <cmath>

#include "env_grid.h"

namespace d3::phys::dim3 {

using namespace d3::simd;

namespace {
constexpr int kTable = 4001;       // 200 .. 4200 K
constexpr float kTableLow = 200;
constexpr int kMaxReactions = 32;
constexpr float kPilot = 1600;     // K, estimate: about where a methane flame goes out

// c^(quarters / 4) by square roots only.
D3_INLINE F4 power(F4 c, int quarters) {
    const int n = quarters < 0 ? -quarters : quarters;
    if (quarters < 0) c = max(c, splat(0.01f));
    F4 r = splat(1);
    for (int k = 0; k < n / 4; ++k) r *= c;
    if (n & 3) {
        const F4 half = sqrt(max(c, zero()));
        if (n & 2) r *= half;
        if (n & 1) r *= sqrt(half);
    }
    return quarters < 0 ? splat(1) / r : r;
}
D3_INLINE F4 look(const float* table, F4 T) {
    const F4 x = clamp(T - splat(kTableLow), zero(), splat(float(kTable) - 1.001f));
    alignas(16) float v[4];
    store(v, x);
    alignas(16) float a[4], b[4], f[4];
    for (int k = 0; k < 4; ++k) { const int i = int(v[k]); a[k] = table[i]; b[k] = table[i + 1]; f[k] = v[k] - float(i); }
    return load(a) + load(f) * (load(b) - load(a));
}
D3_INLINE F4 downToQuanta(F4 x) { return tofloat(trunc(x * splat(32768.0f))) * splat(kQuantum); }
inline float hsum4(F4 a) { alignas(16) float t[4]; store(t, a); return (t[0] + t[1]) + (t[2] + t[3]); }
}  // namespace

void Environment::Data::prepareReactions() {
    auto channelOf = [&](int s) { for (size_t c = 0; c < channels.size(); ++c) if (channels[c].substance == s) return int(c); return -1; };
    fuelMask = 0;
    for (int r = 0; r < chem.reactionCount(); ++r) {
        const chem::Reaction& x = chem.reaction(r);
        const bool kinetic = x.kinetic && x.A > 0;
        if (!kinetic && x.ignition <= 0) continue;
        bool air = !x.surface, dissolved = false;
        for (const auto* side : {&x.reactants, &x.products})
            for (const auto& q : *side) { air = air && channelOf(q.first) >= 0; dissolved = dissolved || chem.substance(q.first).phase == chem::Phase::Aqueous; }
        if (dissolved) continue;
        if (air) {
            if (int(reactions.size()) >= kMaxReactions) continue;
            GasReaction g;
            g.id = r;
            double du = 0;
            for (const auto& q : x.reactants) { const int c = channelOf(q.first); if (c == cO2) g.oxygen = int(g.in.size()); else if (g.fuel < 0) g.fuel = int(g.in.size()); g.in.emplace_back(c, q.second); du -= q.second * channels[size_t(c)].u0; }
            for (const auto& q : x.products) { const int c = channelOf(q.first); g.out.emplace_back(c, q.second); du += q.second * channels[size_t(c)].u0; }
            g.du = float(du);
            bool bad = g.in.size() > 4 || g.out.size() > 6;
            if (x.orders.empty()) for (const auto& q : g.in) g.orders.emplace_back(q.first, float(q.second));
            else for (const auto& o : x.orders) { const int c = channelOf(o.first); bad = bad || c < 0; g.orders.emplace_back(c, float(o.second)); }
            if (bad) continue;
            g.ignition = float(x.ignition); g.time = float(x.burnTime); g.speed = float(x.flameSpeed);
            g.activation = float(x.Ea / kGasR);
            if (kinetic) {
                g.table.resize(kTable);
                for (int i = 0; i < kTable; ++i) g.table[size_t(i)] = float(std::min(1e30, chem::Chemistry::rateConstant(x, double(kTableLow) + i)));
            }
            if (g.fuel >= 0) fuelMask |= 1u << g.in[size_t(g.fuel)].first;
            reactions.push_back(std::move(g));
            continue;
        }
        if (!kinetic) continue;
        SolidReaction s;  // with a solid or liquid
        s.id = r;
        s.surface = x.surface;
        s.speed = float(x.flameSpeed);
        bool bad = false;
        for (const auto& q : x.reactants) { const int c = channelOf(q.first); if (chem.substance(q.first).phase == chem::Phase::Gas) { bad = bad || c < 0; s.gasIn.emplace_back(c, q.second); } else s.solidIn.emplace_back(q.first, q.second); }
        for (const auto& q : x.products) { const int c = channelOf(q.first); if (c >= 0) s.gasOut.emplace_back(c, q.second); else s.solidOut.emplace_back(q.first, q.second); }
        s.table.resize(kTable);
        for (int i = 0; i < kTable; ++i) s.table[size_t(i)] = float(std::min(1e30, chem::Chemistry::rateConstant(x, double(kTableLow) + i)));
        if (!bad && !s.solidIn.empty()) solidReactions.push_back(std::move(s));
    }
}

void Environment::Data::burn(float dt) {
    const uint32_t oxygenBit = 1u << cO2;
    const int count = int(reactions.size());
    stats.reactingCells = stats.chemistrySteps = 0;
    if (count == 0) return;
    const bool kinetic = use.kinetic;
    // where can anything happen
    std::vector<int>& list = scratch;
    list.clear();
    for (int i : active) {
        Brick& b = at(i);
        b.heat = 0;
        b.reacting = 0;
        bool here = (b.present & fuelMask) != 0 && (b.present & oxygenBit) != 0;
        if (here && b.cur[kFlame] < 0) b.cur[kFlame] = pool.take(0);
        if (here && b.cur[kHeat] < 0) b.cur[kHeat] = pool.take(0);
        if (!here && b.cur[kFlame] >= 0) { pool.give(b.cur[kFlame]); pool.give(b.cur[kHeat]); }
        if (here) {
            for (const GasReaction& r : reactions) {  // room for the products
                bool all = true;
                for (const auto& q : r.in) all = all && (b.present >> q.first & 1u);
                if (all) for (const auto& q : r.out) addChannel(b, q.first);
            }
            b.nxt[kFlame] = pool.takeRaw();
            list.push_back(i);
        }
    }
    if (list.empty()) return;
    // Kinetic: a step of four cells costs about 0.2 units. If all of them ignite at once, they share
    // half of the work of a step().
    const int kMost = std::clamp(int(0.5f * workLimit / 0.2f / (128.0f * float(list.size()))), 1, 64);
    const float gravity = maxf(0.1f, length(use.gravity)), mixTime = std::sqrt(2 * h / gravity);
    const float share = clampf(use.radiantShare, 0, 0.9f), tc = use.criticalFlame - float(kT0);
    std::vector<double>& lost = norms;
    lost.assign(bricks.size(), 0.0);
    each(list, [&](int index) {
        Brick& b = at(index);
        const int n = int(channels.size());
        float* page[kMaxChannels];
        F4 a[kMaxChannels], c[kMaxChannels], gas[kMaxChannels];
        for (int k = 0; k < n; ++k) {
            page[k] = b.channels >> k & 1u ? pool.at(b.cur[channelField(k)]) : nullptr;
            a[k] = splat(channels[size_t(k)].a); c[k] = splat(channels[size_t(k)].b); gas[k] = splat(channels[size_t(k)].gas);
        }
        const GasReaction* use[kMaxReactions];
        int used = 0;
        for (const GasReaction& r : reactions) {
            bool all = true;
            for (const auto& q : r.in) all = all && page[q.first];
            for (const auto& q : r.out) all = all && page[q.first];
            if (all) use[used++] = &r;
        }
        float *E = cur(b, kE), *T = cur(b, kT), *heat = cur(b, kHeat);
        const float* f0 = cur(b, kFlame);
        float* f1 = nxt(b, kFlame);
        const float* side[6];
        for (int d = 0; d < 6; ++d) { constexpr int nb[6] = {12, 14, 10, 16, 4, 22}; side[d] = see(b, b.nb[nb[d]], kFlame); }
        const float *face[3], *upper[3], *edge = pool.at(b.cur[kEdge]);  // the wind on the faces
        for (int d = 0; d < 3; ++d) { constexpr int nb[3] = {14, 16, 22}; face[d] = cur(b, kU + d); upper[d] = airAt(b.nb[nb[d]]) ? pool.at(at(b.nb[nb[d]]).cur[kU + d]) : nullptr; }
        const float* open[4] = {};
        if (b.cur[kOpenX] >= 0) for (int k = 0; k < 4; ++k) open[k] = pool.at(b.cur[kOpenX + k]);
        double released = 0;
        int cells = 0, steps = 0;
        uint32_t made = 0;
        for (int r = 0; r < kRows; ++r) {
            const int y = r & 7, z = r >> 3;
            for (int x = 0; x < 8; x += 4) {
                const int i = 8 * r + x;
                F4 fuel = zero();
                for (int k = 0; k < n; ++k) if ((fuelMask >> k & 1u) && page[k]) fuel = max(fuel, load(page[k] + i));
                const F4 before = load(f0 + i);
                if (!any(fuel > zero())) { store(f1 + i, max(before - splat(dt * 3), zero())); store(heat + i, zero()); continue; }
                F4 q[kMaxChannels], A = splat(1e-6f), B = zero(), N = zero(), most = zero();
                for (int k = 0; k < n; ++k) if (page[k]) { q[k] = load(page[k] + i); A += a[k] * q[k]; B += c[k] * q[k]; N += gas[k] * q[k]; most = max(most, q[k]); }
                const M4 dense = most > splat(250.0f);  // no longer room for odd quanta in a float: steps of 8
                const bool anyDense = any(dense);
                const F4 temp = load(T + i), e0 = load(E + i);
                F4 e = e0, Q = zero();
                M4 did = zero() > zero();
                auto limitOf = [&](const GasReaction& g) { F4 l = splat(1e30f); for (const auto& p : g.in) l = min(l, q[p.first] * splat(1.0f / float(p.second))); return max(l, zero()); };
                auto run = [&](const GasReaction& g, F4 xi) {  // whole quanta
                    if (anyDense) xi = select(dense, downToQuanta(xi * splat(0.125f)) * splat(8.0f), xi);
                    for (const auto& p : g.in) q[p.first] -= xi * splat(float(p.second));
                    for (const auto& p : g.out) { q[p.first] += xi * splat(float(p.second)); }
                    Q -= xi * splat(g.du);
                    did = did | (xi > zero());
                };
                if (kinetic) {
                    // the whole tick in small steps on a copy; extents are added up and applied at the end
                    const GasReaction* fast[kMaxReactions];
                    F4 extent[kMaxReactions];
                    int m = 0;
                    for (int j = 0; j < used; ++j) if (!use[j]->table.empty()) { extent[m] = zero(); fast[m++] = use[j]; }
                    F4 s[kMaxChannels], en = e, left = splat(dt);
                    for (int k = 0; k < n; ++k) s[k] = page[k] ? max(q[k], zero()) : zero();
                    auto heatNow = [&](const F4* v, F4 ee, F4& cv) {
                        F4 aa = splat(1e-6f), bb = zero();
                        for (int k = 0; k < n; ++k) if (page[k]) { aa += a[k] * v[k]; bb += c[k] * v[k]; }
                        cv = sqrt(max(aa * aa + (bb + bb) * ee, splat(1e-6f)));
                        return splat(float(kT0)) + (ee + ee) / (aa + cv);
                    };
                    auto rates = [&](const F4* v, F4 tt, F4* w, F4* lim) {
                        for (int j = 0; j < m; ++j) {
                            const GasReaction& g = *fast[j];
                            F4 l = splat(1e30f), k = look(g.table.data(), tt);
                            for (const auto& p : g.in) l = min(l, v[p.first] * splat(1.0f / float(p.second)));
                            for (const auto& o : g.orders) k *= power(v[o.first], int(std::floor(o.second * 4 + 0.5f)));
                            lim[j] = max(l, zero());
                            w[j] = maskz(lim[j] > splat(kQuantum), k);
                        }
                    };
                    // 1 - 1 / (1 + x + x^2 / 2): like 1 - exp(-x) to second order, below 1 for any x
                    auto used1 = [](F4 x) { return splat(1) - splat(1) / (splat(1) + x * (splat(1) + splat(0.5f) * x)); };
                    F4 w[kMaxReactions], lim[kMaxReactions], v[kMaxChannels], cv;
                    const F4 pilot = maskz(before > splat(0.999f), splat(kPilot));
                    for (int step = 0; step < kMost && m > 0; ++step) {
                        const F4 tt = max(heatNow(s, en, cv), pilot);
                        rates(s, tt, w, lim);
                        F4 hurry = zero();
                        for (int j = 0; j < m; ++j) {
                            const F4 p = w[j] * splat(-fast[j]->du) / cv;                 // K/s
                            const M4 matters = lim[j] * splat(std::fabs(fast[j]->du)) > cv + cv;  // could still change T by 2 K
                            hurry = max(hurry, maskz(matters, abs(p) * splat(fast[j]->activation) / (tt * tt) * splat(8.0f)));  // the rate grows by e in 1/8 of this
                            hurry = max(hurry, maskz(matters, w[j] / max(lim[j], splat(kQuantum)) * splat(4.0f)));
                        }
                        F4 hh = left;
                        if (step < kMost - 1) hh = min(left, max(splat(1) / max(hurry, splat(1e-20f)), left * splat(1.0f / float(8 * (kMost - step)))));
                        // to the middle
                        const F4 half = hh * splat(0.5f);
                        F4 em = en;
                        for (int k = 0; k < n; ++k) v[k] = s[k];
                        for (int j = 0; j < m; ++j) {
                            const GasReaction& g = *fast[j];
                            F4 now = splat(1e30f);
                            for (const auto& p : g.in) now = min(now, v[p.first] * splat(1.0f / float(p.second)));
                            now = max(now, zero());
                            const F4 xi = now * used1(w[j] * half / max(lim[j], splat(kQuantum)));
                            for (const auto& p : g.in) v[p.first] = max(v[p.first] - xi * splat(float(p.second)), zero());
                            for (const auto& p : g.out) v[p.first] += xi * splat(float(p.second));
                            em -= xi * splat(g.du);
                        }
                        F4 cm, wm[kMaxReactions], lm[kMaxReactions];
                        rates(v, max(heatNow(v, em, cm), pilot), wm, lm);
                        for (int j = 0; j < m; ++j) {
                            const GasReaction& g = *fast[j];
                            F4 now = splat(1e30f);
                            for (const auto& p : g.in) now = min(now, s[p.first] * splat(1.0f / float(p.second)));
                            now = max(now, zero());
                            const F4 xi = now * used1(wm[j] * hh / max(lm[j], splat(kQuantum)));
                            for (const auto& p : g.in) s[p.first] = max(s[p.first] - xi * splat(float(p.second)), zero());
                            for (const auto& p : g.out) s[p.first] += xi * splat(float(p.second));
                            en -= xi * splat(g.du);
                            extent[j] += xi;
                        }
                        left = max(left - hh, zero());
                        ++steps;
                        if (!any(left > splat(dt * 1e-6f))) break;
                    }
                    // side roads without a law of their own (soot) take a share of the fuel that burned
                    for (int j = 0; j < m; ++j) {
                        const GasReaction& g = *fast[j];
                        F4 xi = min(extent[j], limitOf(g));
                        if (g.speed > 0 && g.fuel >= 0) {
                            const auto fuel = g.in[size_t(g.fuel)];
                            const F4 burned = xi * splat(float(fuel.second));
                            const float tau = minf(mixTime, h / g.speed);
                            float kept = 1;
                            for (int q2 = 0; q2 < used; ++q2) {
                                const GasReaction& o = *use[q2];
                                if (!o.table.empty() || o.fuel < 0 || o.in[size_t(o.fuel)].first != fuel.first || !(o.time > 0)) continue;
                                const float part = minf(tau / o.time, 0.25f);
                                if (part >= kept) continue;
                                run(o, downToQuanta(min(burned * splat(part / float(o.in[size_t(o.fuel)].second)), limitOf(o))));
                                kept -= part;
                            }
                            xi = min(xi * splat(kept), limitOf(g));
                        }
                        run(g, downToQuanta(xi));
                    }
                    store(f1 + i, before);
                } else {
                    // Enough oxygen to keep a flame? The heat that brings the mixture to the critical temperature
                    // must not exceed what its oxygen can give.
                    const F4 t = temp - splat(float(kT0)), tcr = splat(tc);
                    const F4 need = max((A + splat(float(kGasR)) * N) * (tcr - t) + splat(0.5f) * B * (tcr * tcr - t * t), zero());
                    M4 can = zero() > zero(), hot = can;
                    F4 speed = zero();
                    M4 alive[kMaxReactions];
                    F4 lim[kMaxReactions];
                    for (int j = 0; j < used; ++j) {
                        const GasReaction& g = *use[j];
                        lim[j] = limitOf(g);
                        alive[j] = lim[j] > splat(kQuantum);
                        if (g.speed <= 0) continue;
                        const F4 du = splat(-g.du);
                        const M4 enough = g.oxygen >= 0 ? q[g.in[size_t(g.oxygen)].first] * splat(1.0f / float(g.in[size_t(g.oxygen)].second)) * du >= need : lim[j] * du >= need;
                        alive[j] = alive[j] & enough;
                        can = can | alive[j];
                        hot = hot | (alive[j] & (temp >= splat(g.ignition)));
                        // a front runs only through a mixture that can heat itself to a flame
                        speed = max(speed, maskz(alive[j] & (lim[j] * du >= need), splat(g.speed)));
                    }
                    F4 coming = zero();  // how far the fastest front that enters gets in this tick, in cells
                    {
                        const float* ym = y > 0 ? f0 + i - 8 : side[2] + i + 56;
                        const float* yp = y < 7 ? f0 + i + 8 : side[3] + i - 56;
                        const float* zm = z > 0 ? f0 + i - 64 : side[4] + i + 448;
                        const float* zp = z < 7 ? f0 + i + 64 : side[5] + i - 448;
                        F4 l = x == 0 ? set(side[0][i + 7], f0[i], f0[i + 1], f0[i + 2]) : loadu(f0 + i - 1);
                        F4 u = x == 4 ? set(f0[i + 1], f0[i + 2], f0[i + 3], side[1][i - 4]) : loadu(f0 + i + 1);
                        F4 d0 = load(ym), d1 = load(yp), d2 = load(zm), d3 = load(zp);
                        if (open[0]) {
                            auto pass = [](F4 v, F4 o) { return maskz(o > zero(), v); };
                            l = pass(l, load(open[0] + i));
                            u = pass(u, x == 4 ? set(open[0][i + 1], open[0][i + 2], open[0][i + 3], open[3][r]) : loadu(open[0] + i + 1));
                            d0 = pass(d0, load(open[1] + i));
                            d1 = pass(d1, y < 7 ? load(open[1] + i + 8) : load(open[3] + 64 + x + 8 * z));
                            d2 = pass(d2, load(open[2] + i));
                            d3 = pass(d3, z < 7 ? load(open[2] + i + 64) : load(open[3] + 128 + x + 8 * y));
                        }
                        const F4 ux = x == 4 ? set(face[0][i + 1], face[0][i + 2], face[0][i + 3], upper[0] ? upper[0][i - 4] : edge[y + 8 * z]) : loadu(face[0] + i + 1);
                        const F4 uy = y < 7 ? load(face[1] + i + 8) : (upper[1] ? load(upper[1] + i - 56) : load(edge + 64 + x + 8 * z));
                        const F4 uz = z < 7 ? load(face[2] + i + 64) : (upper[2] ? load(upper[2] + i - 448) : load(edge + 128 + x + 8 * y));
                        auto from = [&](F4 fl, F4 wind) { coming = max(coming, maskz(fl >= splat(1), (speed + max(wind, zero())) * splat(dt / h) + (fl - splat(1)))); };  // what it had left over comes along
                        from(l, load(face[0] + i)); from(u, zero() - ux);
                        from(d0, load(face[1] + i)); from(d1, zero() - uy);
                        from(d2, load(face[2] + i)); from(d3, zero() - uz);
                        coming = maskz(speed > zero(), coming);
                    }
                    const F4 one = splat(1);
                    F4 f = select(coming > zero(), min(before + coming, splat(2)), max(before - splat(dt * 2), zero()));
                    const M4 on = can & ((before >= one) | hot);
                    f = select(on, one, select(can, f, min(f, max(min(before, one) - splat(dt * 3), zero()))));
                    store(f1 + i, f);
                    for (int j = 0; j < used; ++j) {
                        const GasReaction& g = *use[j];
                        const bool main = g.speed > 0;
                        const float tau = g.time > 0 ? g.time : (main ? minf(mixTime, h / g.speed) : mixTime);
                        // soot burns only where it is hot; side roads of a fuel go along with its flame
                        const bool alone = g.in[size_t(std::max(g.fuel, 0))].first == cSoot;
                        const M4 go = main ? alive[j] & on : (alone ? temp >= splat(g.ignition) : on);
                        if (!any(go)) continue;
                        run(g, downToQuanta(maskz(go, limitOf(g) * splat(dt / (tau + dt)))));
                    }
                }
                if (any(did)) {
                    for (int j = 0; j < used; ++j) { for (const auto& p : use[j]->in) store(page[p.first] + i, q[p.first]); for (const auto& p : use[j]->out) { store(page[p.first] + i, q[p.first]); made |= 1u << p.first; } }
                    store(E + i, e + Q * splat(1 - share));
                    // what is really missing from the cell, so that the ledger agrees to the last bit of a float
                    alignas(16) float after[4], old[4], all[4];
                    store(after, load(E + i)); store(old, e0); store(all, Q);
                    for (int k = 0; k < 4; ++k) { released += double(all[k]) - (double(after[k]) - double(old[k])); }
                    b.heat += hsum4(Q);
                    cells += bitCount(bits(did));
                    b.rows |= uint64_t(1) << r;
                }
                store(heat + i, max(Q, zero()) * splat(1 / dt));
            }
        }
        b.present |= made;
        b.strong |= made;
        b.reacting = cells;
        b.heat = float(double(b.heat) * cellVolume() / double(dt));
        b.steps = steps;
        lost[size_t(index)] = released * cellVolume();
    }, 1);
    for (int i : list) {
        Brick& b = at(i);
        renew(b, kFlame);
        radiatedEnergy += lost[size_t(i)];
        b.radiant = float(lost[size_t(i)] / double(dt));
        stats.reactingCells += b.reacting;
        stats.chemistrySteps += b.steps;
    }
}

}  // namespace d3::phys::dim3
