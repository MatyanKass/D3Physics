// D3 Physics 3D: solids of an Environment: conduction, melting, charring, burning, water; the same
// for bodies of the World as one lump each.
//
// The state is the enthalpy H above 298.15 K; temperature and melted share follow from it, so
// melting needs no iterations. Heat goes through each face once, out of one cell and into the
// other. A substance that turns from solid to gas takes its enthalpy along; the sum of thermal and
// chemical energy of solid and gas together does not change (see Channel::carried).
//
// Skin. A cell of wood is much thicker than what a flame heats in a minute. An exposed cell or a
// body of a bad conductor therefore has a skin, 0.015 m^2 K/W times its conductivity deep, at least
// 2 mm (2.3 mm for wood). Under the 25 kW/m^2 of a flame such a skin of wood reaches 620 K in 25 s; a
// half-infinite solid, t = pi k rho c (dT / 2 q)^2, in 17 s. Only the skin meets the air, burns and
// dries; it always holds its share of what is left in the whole.
//
// Flame at a wall: the gas cell is an average of flame and air, so where it burns the surface gets
// 35 W/(m^2 K) times the difference to a flame of 1300 K, at most 30 % of the heat of the cell: the
// 20 .. 30 kW/m^2 that fire engineering reports for wall flames. Tuned, not derived.
//
// Film coefficients: natural convection 1.5 |dT|^(1/3) W/(m^2 K) (turbulent plate, textbook), wind
// 5.6 + 4 v (McAdams). Mass transfer follows from the heat transfer by the Lewis relation.
#include <algorithm>
#include <cmath>

#include "env_grid.h"

namespace d3::phys::dim3 {

namespace {
constexpr int kNb[6] = {12, 14, 10, 16, 4, 22};
constexpr double kStefan = 5.670374e-8;  // W/(m^2 K^4)
bool goodBox(const DVec3& a, const DVec3& b) { return std::isfinite(a.x) && std::isfinite(a.y) && std::isfinite(a.z) && std::isfinite(b.x) && std::isfinite(b.y) && std::isfinite(b.z) && a.x <= b.x && a.y <= b.y && a.z <= b.z; }
float good(float v, float d) { return std::isfinite(v) ? v : d; }

// The cell across a face: brick (or -1) and cell. d: -x +x -y +y -z +z
struct Next { int brick, cell; };
inline Next across(const Brick& b, int c, int d) {
    const int axis = d >> 1, step = axis == 0 ? 1 : (axis == 1 ? 8 : 64), place = (c / step) & 7;
    if (d & 1) return place < 7 ? Next{b.nb[13], c + step} : Next{b.nb[kNb[d]], c - 7 * step};
    return place > 0 ? Next{b.nb[13], c - step} : Next{b.nb[kNb[d]], c + 7 * step};
}
const Vec3 kNormal[6] = {{-1, 0, 0}, {1, 0, 0}, {0, -1, 0}, {0, 1, 0}, {0, 0, -1}, {0, 0, 1}};
}  // namespace

// ---------------------------------------------------------------- materials

int Environment::Data::makeMaterial(const EnvMaterial& in) {
    auto positive = [](float v) { return std::isfinite(v) && v > 0; };
    if (materials.size() > 255 || !positive(in.density) || !positive(in.heatCapacity) || !std::isfinite(in.conductivity) || in.conductivity < 0) return 0;
    if (!std::isfinite(in.meltTemperature) || !std::isfinite(in.latentHeat) || in.latentHeat < 0 || !std::isfinite(in.emissivity)) return 0;
    Material m;
    m.def = in;
    m.k = in.conductivity;
    m.liquidK = positive(in.liquidConductivity) ? in.liquidConductivity : in.conductivity;
    m.C = double(in.density) * double(in.heatCapacity);
    m.skinDepth = maxf(kSkin * m.k, kThinnest);
    m.liquidC = positive(in.liquidHeatCapacity) ? double(in.density) * double(in.liquidHeatCapacity) : m.C;
    if (in.meltTemperature > 0) {
        m.latent = double(in.density) * double(in.latentHeat);
        const double t = double(in.meltTemperature) - kT0;
        if (t >= 0) { m.h0 = m.C * t; m.h1 = m.h0 + m.latent; }   // solid at 298 K
        else { m.h1 = m.liquidC * t; m.h0 = m.h1 - m.latent; }   // liquid at 298 K
    }
    for (const auto& p : in.parts) {
        const int s = chem.findSubstance(p.substance);
        if (s < 0 || !std::isfinite(p.share) || p.share < 0) return 0;
        m.parts.push_back(s);
        m.amount.push_back(wholeQuanta(double(p.share) * double(in.density) / (chem.substance(s).molarMass * 1e-3)));
    }
    auto place = [&](int s) { for (size_t k = 0; k < m.parts.size(); ++k) if (m.parts[k] == s) return int(k); return -1; };
    for (bool more = true; more;) {  // products may react further
        more = false;
        for (int r = 0; r < int(solidReactions.size()); ++r) {
            const SolidReaction& x = solidReactions[size_t(r)];
            if (std::find(m.reactions.begin(), m.reactions.end(), r) != m.reactions.end()) continue;
            bool all = true;
            for (const auto& q : x.solidIn) all = all && place(q.first) >= 0;
            if (!all || m.parts.size() + x.solidOut.size() > 8) continue;
            for (const auto& q : x.solidOut) if (place(q.first) < 0) { m.parts.push_back(q.first); m.amount.push_back(0); }
            m.reactions.push_back(r);
            more = true;
        }
    }
    m.water = place(chem.findSubstance("water"));
    m.damp = m.water >= 0 && m.amount[size_t(m.water)] * chem.substance(m.parts[size_t(m.water)]).molarMass * 1e-3 < 0.5 * double(in.density);
    m.isFuel.assign(m.parts.size(), 0);
    for (int r : m.reactions) {
        const SolidReaction& x = solidReactions[size_t(r)];
        if (x.gasOut.empty()) continue;
        for (const auto& q : x.solidIn) m.isFuel[size_t(place(q.first))] = 1;
    }
    for (size_t k = 0; k < m.parts.size(); ++k) if (m.isFuel[k]) m.fuel += m.amount[k] * chem.substance(m.parts[k]).molarMass * 1e-3;
    for (int r : m.reactions) m.skinDepth = maxf(m.skinDepth, 0.5f * solidReactions[size_t(r)].speed);  // no more than half of it is eaten per step
    m.skin = skinShare(m.skinDepth, h);
    m.restless = m.water >= 0;
    for (int r : m.reactions) m.restless = m.restless || rateAt(solidReactions[size_t(r)], ambientT) > 1e-9f;
    for (int r : m.reactions) m.vapour = m.vapour || (!solidReactions[size_t(r)].surface && !solidReactions[size_t(r)].gasOut.empty() && rateAt(solidReactions[size_t(r)], ambientT) > 1e-6f);
    materials.push_back(std::move(m));
    return int(materials.size()) - 1;
}

double Environment::Data::solidTemperature(const Material& m, double H) const {
    if (!(m.def.meltTemperature > 0)) return maxd(kT0 + H / m.C, 1);
    const double Tm = double(m.def.meltTemperature);
    if (H < m.h0) return maxd(Tm + (H - m.h0) / m.C, 1);
    if (H <= m.h1) return Tm;
    return Tm + (H - m.h1) / m.liquidC;
}
double Environment::Data::solidEnthalpy(const Material& m, double T) const {
    if (!(m.def.meltTemperature > 0)) return m.C * (T - kT0);
    const double Tm = double(m.def.meltTemperature);
    return T <= Tm ? m.h0 + m.C * (T - Tm) : m.h1 + m.liquidC * (T - Tm);
}
double Environment::Data::meltedShare(const Material& m, double H) const {
    if (!(m.def.meltTemperature > 0) || H <= m.h0) return 0;
    return H >= m.h1 ? 1 : (H - m.h0) / (m.h1 - m.h0);
}

int Environment::Data::newSolid(Brick& b) {
    if (b.solid >= 0) return b.solid;
    if (freeSolids.empty()) { freeSolids.push_back(int(solids.size())); addOne(solids); }
    b.solid = freeSolids.back();
    freeSolids.pop_back();
    Solid& s = solids[size_t(b.solid)];
    s = Solid();
    s.done = clock;
    std::memset(s.mat, 0, sizeof s.mat);
    std::memset(s.face, 255, sizeof s.face);
    std::memset(s.faceHi, 255, sizeof s.faceHi);
    for (int c = 0; c < kCells; ++c) { s.H[c] = s.skin[c] = 0; s.T[c] = 0; s.wet[c] = 0; }
    listsDirty = true;
    return b.solid;
}

// Replaces what is in a cell. What was there goes to the ledger, and so does what comes.
void Environment::Data::setCell(Brick& b, int c, uint8_t material, float temperature) {
    if (material == 0 && b.solid < 0) return;
    if (size_t(material) >= materials.size()) return;
    Solid& s = solids[size_t(newSolid(b))];
    const double V = cellVolume();
    const int water = chem.findSubstance("water");
    if (s.mat[c]) {
        const Material& old = materials[s.mat[c]];
        ventedEnergy += s.H[c] * V;
        for (size_t k = 0; k < old.parts.size(); ++k) { double& n = s.amount[k * kCells + size_t(c)]; ventedMoles[size_t(old.parts[k])] += n; n = 0; }
        if (water >= 0) ventedMoles[size_t(water)] += s.wet[c];
        s.wet[c] = 0;
        s.H[c] = 0;
        --s.count;
        if (old.restless) --s.restless;
    }
    if (material && b.air && !s.mat[c]) {  // the air makes room
        ventedEnergy += double(cur(b, kE)[c]) * V;
        cur(b, kE)[c] = 0;
        for (size_t k = 0; k < channels.size(); ++k)
            if (b.channels >> k & 1u) { float& n = cur(b, channelField(int(k)))[c]; ventedMoles[size_t(channels[k].substance)] += double(n); n = 0; }
    }
    const bool wasSolid = s.mat[c] != 0;
    s.mat[c] = material;
    if (material) {
        const Material& m = materials[material];
        if (int(m.parts.size()) > s.parts) { s.parts = int(m.parts.size()); s.amount.resize(size_t(s.parts) * kCells, 0.0); }
        const double T = temperature > 0 && std::isfinite(temperature) ? double(minf(temperature, 6000)) : double(ambientT);
        s.H[c] = s.skin[c] = solidEnthalpy(m, T);
        s.T[c] = float(T);
        if (std::fabs(float(T) - ambientT) > 0.5f) s.warm = true;
        addedEnergy += s.H[c] * V;
        for (size_t k = 0; k < m.parts.size(); ++k) { s.amount[k * kCells + size_t(c)] = m.amount[k]; addedMoles[size_t(m.parts[k])] += m.amount[k]; }
        ++s.count;
        if (m.restless) ++s.restless;
    } else if (wasSolid && b.air) {  // ordinary air flows in
        cur(b, kE)[c] = float(ambientE);
        addedEnergy += double(float(ambientE)) * V;
        for (int k : {cN2, cO2}) { cur(b, channelField(k))[c] = channels[size_t(k)].ambient; ledgerIn(k, double(channels[size_t(k)].ambient)); }
    }
    if (b.air) b.rows |= uint64_t(1) << (c >> 3);
    linksDirty = true;
}

int Environment::addMaterial(const EnvMaterial& m) { return d_->makeMaterial(m); }
const EnvMaterial* Environment::material(int i) const { return i > 0 && size_t(i) < d_->materials.size() ? &d_->materials[size_t(i)].def : nullptr; }

void Environment::setSolid(const DVec3& lo, const DVec3& hi, uint8_t material, float temperature) {
    Data& d = *d_;
    d.params = &params;
    d.makeAmbient();
    if (!goodBox(lo, hi) || size_t(material) >= d.materials.size()) return;
    int64_t a[3], b[3];
    if (!d.locate(lo, a) || !d.locate(hi, b)) return;
    if (double(b[0] - a[0] + 1) * double(b[1] - a[1] + 1) * double(b[2] - a[2] + 1) > 6.4e7) return;
    if (temperature > 6000) temperature = 6000;  // as bodies: nothing is solid there
    const double h = double(d.h);
    for (int64_t z = a[2]; z <= b[2]; ++z)
        for (int64_t y = a[1]; y <= b[1]; ++y)
            for (int64_t x = a[0]; x <= b[0]; ++x) {
                const double px = (double(x) + 0.5) * h, py = (double(y) + 0.5) * h, pz = (double(z) + 0.5) * h;
                if (px < lo.x || px > hi.x || py < lo.y || py > hi.y || pz < lo.z || pz > hi.z) continue;
                int i = d.find(int(x >> 3), int(y >> 3), int(z >> 3));
                if (i < 0 || d.at(i).solid < 0) {
                    if (material == 0) continue;
                    i = d.makeBrick(int(x >> 3), int(y >> 3), int(z >> 3));
                    d.newSolid(d.at(i));
                }
                Brick& k = d.at(i);
                d.setCell(k, cellOf(int(x & 7), int(y & 7), int(z & 7)), material, temperature);
                d.solids[size_t(k.solid)].authored = true;
            }
    d.refreshRows();
}
uint8_t Environment::solidAt(const DVec3& p) const {
    int c = 0;
    const int i = d_->findAny(p, c);
    return i >= 0 && d_->at(i).solid >= 0 ? d_->solids[size_t(d_->at(i).solid)].mat[c] : uint8_t(0);
}
float Environment::solidTemperature(const DVec3& p) const {
    int c = 0;
    const int i = d_->findAny(p, c);
    return i >= 0 && !d_->openCell(d_->at(i), c) ? d_->solids[size_t(d_->at(i).solid)].T[c] : 0.0f;
}
float Environment::surfaceTemperature(const DVec3& p) const {
    int c = 0;
    const int i = d_->findAny(p, c);
    if (i < 0 || d_->openCell(d_->at(i), c)) return 0;
    const Solid& s = d_->solids[size_t(d_->at(i).solid)];
    const Material& m = d_->materials[s.mat[c]];
    return m.skin < 1 ? float(d_->solidTemperature(m, s.skin[c])) : s.T[c];
}
float Environment::solidMelted(const DVec3& p) const {
    int c = 0;
    const int i = d_->findAny(p, c);
    if (i < 0 || d_->openCell(d_->at(i), c)) return 0;
    const Solid& s = d_->solids[size_t(d_->at(i).solid)];
    return float(d_->meltedShare(d_->materials[s.mat[c]], s.H[c]));
}
double Environment::solidMoles(const DVec3& p, const std::string& name) const {
    int c = 0;
    const int i = d_->findAny(p, c), sub = d_->chem.findSubstance(name);
    if (i < 0 || sub < 0 || d_->openCell(d_->at(i), c)) return 0;
    const Solid& s = d_->solids[size_t(d_->at(i).solid)];
    const Material& m = d_->materials[s.mat[c]];
    double n = sub == d_->chem.findSubstance("water") ? s.wet[c] : 0;
    for (size_t k = 0; k < m.parts.size(); ++k) if (m.parts[k] == sub) n += s.amount[k * kCells + size_t(c)];
    return n * d_->cellVolume();
}

// ---------------------------------------------------------------- one lump of matter against the air

// Heat into an air cell; `d` in J per m^3 of the cell. Returns what was really added after rounding.
double Environment::Data::heatAir(Brick& b, int c, double d) {
    float& e = cur(b, kE)[c];
    const float old = e;
    e = float(double(e) + d);
    b.rows |= uint64_t(1) << (c >> 3);
    return double(e) - double(old);
}

double Environment::Data::gasIn(const Brick& b, int c) const {
    double n = 0;
    for (size_t k = 0; k < channels.size(); ++k) if (b.channels >> k & 1u) n += double(pool.at(b.cur[channelField(int(k))])[c]);
    return n;
}

// `extent` whole quanta of a reaction happen between a lump and an air cell. scale: volume of the
// lump over that of the cell.
void Environment::Data::exchange(Lump& l, const SolidReaction& r, const Exit& x, double extent) {
    if (!(extent > 0)) return;
    const Material& m = *l.m;
    Brick& b = at(x.brick);
    double solid = 0, air = 0;  // J per m^3 of the cell
    const double Ta = double(cur(b, kT)[x.cell]);
    for (const auto& q : r.solidIn) {
        for (size_t k = 0; k < m.parts.size(); ++k) if (m.parts[k] == q.first) l.amount[k * size_t(l.stride)] = maxd(l.amount[k * size_t(l.stride)] - extent * q.second / l.whole, 0);
        solid += extent * q.second * chem.substance(q.first).hf;
        l.eaten += extent * q.second * chem.substance(q.first).molarMass * 1e-3;
    }
    for (const auto& q : r.solidOut) {
        for (size_t k = 0; k < m.parts.size(); ++k) if (m.parts[k] == q.first) l.amount[k * size_t(l.stride)] += extent * q.second / l.whole;
        solid -= extent * q.second * chem.substance(q.first).hf;
    }
    for (const auto& q : r.gasIn) {
        const Channel& g = channels[size_t(q.first)];
        cur(b, channelField(q.first))[x.cell] -= float(extent * q.second);
        solid += extent * q.second * (g.hf + g.sensible(Ta));
        air -= extent * q.second * g.carried(Ta);
    }
    for (const auto& q : r.gasOut) {
        const Channel& g = channels[size_t(q.first)];
        addChannel(b, q.first);
        b.present |= 1u << q.first;
        b.strong |= 1u << q.first;
        cur(b, channelField(q.first))[x.cell] += float(extent * q.second);
        solid -= extent * q.second * (g.hf + g.sensible(double(l.T)));
        air += extent * q.second * g.carried(double(l.T));
    }
    solid += air - heatAir(b, x.cell, air);  // the rounding error of the float stays with the solid
    l.H += solid / l.scale;
}

// Convection, radiation, drying, charring and burning of a lump that touches `n` air cells.
// wall: area over the volume of the lump, 1/m; the exits have shares of it.
void Environment::Data::react(Lump& l, const Exit* exits, int n, double wall, float dt) {
    const Material& m = *l.m;
    const double V = cellVolume(), dT = double(dt);
    double glow = 0;
    // film coefficients first: they also tell how fast oxygen arrives
    double film[kMostExits] = {};
    for (int k = 0; k < n; ++k) {
        const Exit& x = exits[k];
        const bool grid = airAt(x.brick);
        const double face = wall * x.share;
        const float Ta = grid ? cur(at(x.brick), kT)[x.cell] : ambientT;
        const float gap = std::fabs(Ta - l.T);
        float v = 0;
        if (grid) for (int a = 0; a < 3; ++a) v = maxf(v, std::fabs(cur(at(x.brick), kU + a)[x.cell]));
        film[k] = double(maxf(gap > 0.01f ? 1.5f * det::cbrt(gap) : 0.0f, v > 0.3f ? 5.6f + 4 * minf(v, 30) : 0.0f));
        const double skin = m.k > 0 ? 1.0 / (1.0 / maxd(film[k], 1e-6) + 0.5 * double(l.depth) / double(m.k)) : 0;
        double q = skin * double(Ta - l.T) * face * dT;                         // J per m^3 of the lump, into it
        const double air = 2.6 * double(ambientP) / double(maxf(Ta, 50));       // J/(m^3 K), about
        const double most = 0.3 * double(gap) * std::min(m.C, air / l.scale);
        q = q > most ? most : (q < -most ? -most : q);
        if (grid) l.H -= heatAir(at(x.brick), x.cell, -q * l.scale) / l.scale;
        else { l.H += q; ventedEnergy -= q * l.scale * V; }
        if (grid && m.k > 0 && at(x.brick).cur[kHeat] >= 0 && l.T < 1300) {
            const double fire = double(cur(at(x.brick), kHeat)[x.cell]);
            const double in = std::min(35.0 * double(1300 - l.T) * face * l.scale, 0.3 * fire) * dT;
            if (in > 0) l.H -= heatAir(at(x.brick), x.cell, -in) / l.scale;
        }
        // radiation
        const double e = double(clampf(m.def.emissivity, 0, 1));
        if (l.T > ambientT + 50) {
            const double t2 = double(l.T) * double(l.T), a2 = double(ambientT) * double(ambientT);
            const double out = std::min(e * kStefan * (t2 * t2 - a2 * a2) * face * dT, 0.1 * m.C * double(l.T - ambientT));
            l.H -= out;
            radiatedEnergy += out * l.scale * V;
            glow += out * l.scale * V;
        }
        if (radiant || !bright.empty()) {
            const double in = e * double(radiantAt(x.at, x.normal)) * face * dT;
            if (in > 0 && std::isfinite(in)) {
                l.H += in;
                if (radiant) addedEnergy += in * l.scale * V; else radiatedEnergy -= in * l.scale * V;
            }
        }
    }
    l.glow = float(glow / dT);
    l.T = float(solidTemperature(m, l.H));

    int out[kMostExits], outs = 0;  // cells of the grid
    for (int k = 0; k < n; ++k) if (airAt(exits[k].brick)) out[outs++] = k;
    if (outs == 0) return;

    // water: boils at 373 K, dries below
    double inside = m.water >= 0 ? l.amount[size_t(m.water) * size_t(l.stride)] * l.whole : 0;
    if ((inside > 0 || l.wet > 0) && cH2O >= 0) {
        const Channel& g = channels[size_t(cH2O)];
        // out of pores it comes slowly: 42 s for what one millimetre holds (tuned: about 1 g/(m^2 s) from wood)
        const double reach = m.damp ? inside * l.scale / l.whole * std::min(1.0, dT / (42000 * double(l.depth))) : inside;
        const double liquid = chem.substance(waterId).hf, heat = g.hf + g.sensible(double(l.T)) - liquid;  // J/mol
        double want = 0;
        if (l.T > 373.15f) want = m.C * double(l.T - 373.15f) / heat * l.scale;  // mol per m^3 of the cell
        else if (l.T > (m.damp && l.wet <= 0 ? 330 : 274)) {  // the water in dry wood is in balance with ordinary air
            const double full = 101325.0 * det::expd(-40660.0 / kGasR * (1.0 / double(l.T) - 1.0 / 373.15)) / (kGasR * double(l.T));
            for (int k = 0; k < outs; ++k) {
                const Exit& x = exits[out[k]];
                const Brick& b = at(x.brick);
                const double now = b.channels >> cH2O & 1u ? double(pool.at(b.cur[channelField(cH2O)])[x.cell]) : 0;
                want += maxd(full - now, 0) * film[out[k]] / 1200.0 * wall * x.share * l.scale * dT;
            }
        }
        for (int k = 0; k < outs && want > 0; ++k) {
            const Exit& x = exits[out[k]];
            const double allowed = l.wet + reach / outs, room = kFullCell - gasIn(at(x.brick), x.cell);
            const double part = diceQuanta(std::min(want / outs, allowed), std::min(allowed, room), l.seed);
            if (!(part > 0)) continue;
            const double fromSkin = std::min(l.wet, part), fromInside = std::min(part - fromSkin, inside);
            l.wet -= fromSkin;
            if (fromInside > 0) { double& w = l.amount[size_t(m.water) * size_t(l.stride)]; w = maxd(w - fromInside / l.whole, 0); inside -= fromInside; }
            Brick& b = at(x.brick);
            addChannel(b, cH2O);
            b.present |= 1u << cH2O;
            b.strong |= 1u << cH2O;
            cur(b, channelField(cH2O))[x.cell] += float(part);
            const double air = part * g.carried(double(l.T));
            const double lost = heatAir(b, x.cell, air) - air;
            l.H -= (part * heat + lost) / l.scale;
        }
        l.T = float(solidTemperature(m, l.H));
    }

    for (int ri : m.reactions) {
        const SolidReaction& r = solidReactions[size_t(ri)];
        double least = 1e300;  // extent the solid allows, mol per m^3 of the cell
        for (const auto& q : r.solidIn)
            for (size_t k = 0; k < m.parts.size(); ++k)
                if (m.parts[k] == q.first) {
                    const double left = l.amount[k * size_t(l.stride)];
                    // of the skin; where a front eats in, the skin is fresh matter to the end
                    least = std::min(least, (r.speed > 0 ? std::min(left * l.whole, m.amount[k] * l.scale) : left * l.scale) / q.second);
                }
        if (!(least > double(kQuantum)) || least > 1e299) continue;
        const chem::Reaction& x = chem.reaction(r.id);
        const double T = double(l.T), k = double(rateAt(r, l.T));
        if (!(k > 0)) continue;
        const double dH = x.deltaH;
        if (!r.surface) {  // in the bulk; the gas needs a way out
            const double kt = std::min(k * dT, 1e6);
            const double brake = dH > 0 ? kt * least / l.scale * dH * x.Ea / (kGasR * T * T) / m.C : 0;
            // a front eats into it no faster than the table says: what is behind must stay hot enough to go on
            const double limit = r.speed > 0 ? std::min(0.5, double(r.speed) * outs * dT / double(l.depth)) : 1;
            const double extent = least * std::min(kt / (1 + kt + brake), limit);
            int made = 0;
            for (const auto& q : r.gasOut) made += q.second;
            for (int j = 0; j < outs; ++j) {
                const Exit& e = exits[out[j]];
                const double room = made > 0 ? (kFullCell - gasIn(at(e.brick), e.cell)) / made : 1e300;
                const double part = diceQuanta(extent / outs, std::min(least / outs, room), l.seed);
                exchange(l, r, e, part);
                l.gasMade += maxd(part, 0);
            }
        } else {
            for (int j = 0; j < outs; ++j) {
                const Exit& e = exits[out[j]];
                const double face = wall * e.share;
                const Brick& b = at(e.brick);
                double room = least / outs, rate = k, arrives = 1e300;
                for (const auto& q : r.gasIn) {
                    const double c = b.channels >> q.first & 1u ? maxd(double(pool.at(b.cur[channelField(q.first)])[e.cell]), 0) : 0;
                    room = std::min(room, 0.5 * c / q.second);
                    rate *= c;
                    arrives = std::min(arrives, c * maxd(film[out[j]], 3) / 1200.0 / q.second);
                }
                if (!(rate > 0) || !(room > 0)) continue;
                const double flow = 1.0 / (1.0 / rate + 1.0 / arrives);  // mol/(m^2 s): kinetics and supply in series
                exchange(l, r, e, diceQuanta(std::min(flow * face * l.scale * dT, room), room, l.seed));
                l.burned += flow * face * l.scale * dT * -dH;
            }
        }
    }
    l.T = float(solidTemperature(m, l.H));
}

// Heat between the skin and what is behind it; the sum does not change.
void Environment::Data::soak(Lump& l, double H, double depth, float dt) const {
    const double share = l.scale / l.whole;
    if (!(share < 1)) return;
    const Material& m = *l.m;
    const double core = (H - share * l.H) / (1 - share), dT = solidTemperature(m, core) - solidTemperature(m, l.H);
    const double g = std::min(2 * double(m.k) * double(dt) / (depth * share * depth), 0.25 * m.C * (1 - share));  // J/(m^3 K)
    l.H += g * dT;
}

// The skin moves inwards by what was eaten: it takes in cold matter, and leaves its heat behind. J/m^3
double Environment::Data::regress(const Lump& l, double H) const {
    const double share = l.scale / l.whole;
    if (!(share < 1) || !(l.eaten > 0)) return 0;
    const double f = std::min(1.0, l.eaten / (double(l.m->def.density) * l.scale));
    return f * ((H - share * l.H) / (1 - share) - l.H) * (1 - share);  // one mean temperature is the end of it
}

float Environment::Data::rateAt(const SolidReaction& r, float T) const {
    const float x = T > 200 ? minf(T - 200, 4000 - 0.01f) : 0.0f;  // nan is cold: it must not become an index
    const int i = int(x);
    return r.table[size_t(i)] + (x - float(i)) * (r.table[size_t(i) + 1] - r.table[size_t(i)]);
}

float Environment::Data::radiantAt(const DVec3& p, Vec3 n) const {
    if (radiant) return radiant(radiantUser, p, n);
    float sum = 0;
    for (const EnvEmitter& e : bright) {
        const Vec3 d = between(p, e.position);
        const float r2 = lengthSq(d) + 0.25f * h * h, c = dot(d, n);
        if (c > 0) sum += e.power * c / (12.566371f * r2 * std::sqrt(r2));
    }
    return sum;
}

// ---------------------------------------------------------------- the cells

void Environment::Data::heatSolids(float tickDt) {
    if (solidList.empty()) return;
    constexpr int kRest = 32;
    const double hh = double(h), V = cellVolume();
    // Each brick takes its turn, with the time that has gone by since the last one: every heatSplit
    // ticks where something burns, half as often where heat only soaks in, seldom where nothing goes on.
    for (const int index : solidList) {
        Brick& b = at(index);
        Solid& s = solids[size_t(b.solid)];
        if (s.count == 0) continue;
        bool busy = s.warm || radiant || (b.air && b.dev > 0.2f);
        for (int d = 0; d < 6 && !busy; ++d) {
            const int n = b.nb[kNb[d]];
            busy = n >= 0 && ((at(n).solid >= 0 && solids[size_t(at(n).solid)].warm) || (at(n).air && at(n).side[d ^ 1] > 0.2f));
        }
        const uint64_t slot = ticks + uint64_t(uint32_t(b.cx * 7 + b.cy * 3 + b.cz));
        const bool rests = !busy && s.restless > 0 && b.air;  // rust and drying at ordinary temperature
        if (!busy && !rests) { s.done = clock + double(tickDt); continue; }
        const int every = rests ? kRest * heatSplit : (s.lively ? heatSplit : 2 * heatSplit);
        if (slot % uint64_t(every) != 0) continue;
        const float dt = float(clock + double(tickDt) - s.done);
        s.done = clock + double(tickDt);
        if (!(dt > 0)) continue;
        s.lively = false;
        // conduction through the lower faces, from the temperatures of now
        double gain[kCells] = {};
        for (int c = 0; c < kCells; ++c) {
            if (!s.mat[c]) continue;
            const Material& m = materials[s.mat[c]];
            const float kc = m.k + (m.liquidK - m.k) * (m.latent > 0 ? float(meltedShare(m, s.H[c])) : 0.0f);
            for (int d = 0; d < 6; d += 2) {
                const Next o = across(b, c, d);
                if (o.brick < 0 || at(o.brick).solid < 0) continue;
                Solid& t = solids[size_t(at(o.brick).solid)];
                if (!t.mat[o.cell]) continue;
                const Material& w = materials[t.mat[o.cell]];
                const float ko = w.k + (w.liquidK - w.k) * (w.latent > 0 ? float(meltedShare(w, t.H[o.cell])) : 0.0f);
                if (!(kc + ko > 0)) continue;
                double g = 2.0 * double(kc) * double(ko) / double(kc + ko) * double(dt) / (hh * hh);  // J/(m^3 K)
                g = std::min(g, std::min(m.C, w.C) / 7.0);
                const double q = g * (double(t.T[o.cell]) - double(s.T[c]));
                gain[c] += q;
                if (o.brick == index) gain[o.cell] -= q;
                else { t.H[o.cell] -= q; t.T[o.cell] = coreTemperature(w, t.H[o.cell], t.skin[o.cell], w.skin); if (q != 0) t.warm = t.warm || std::fabs(t.T[o.cell] - ambientT) > 0.1f; }
            }
        }
        b.glow = 0;
        b.glowAt = {};
        float warmest = 0;
        for (int c = 0; c < kCells; ++c) {
            if (!s.mat[c]) continue;
            const uint8_t mat = s.mat[c];
            const Material& m = materials[mat];
            const double before = s.H[c];
            s.H[c] += gain[c];
            Exit exits[6];
            int n = 0;
            for (int d = 0; d < 6; ++d) {
                const Next o = across(b, c, d);
                if (o.brick >= 0 && !openCell(at(o.brick), o.cell)) continue;
                const int axis = d >> 1;
                if ((d & 1) == 0 && s.face[axis][c] == 0) continue;
                exits[n].brick = o.brick;
                exits[n].cell = o.cell;
                exits[n].normal = kNormal[d];
                exits[n].at = moved(centre(b, c), kNormal[d] * (0.5f * h));
                ++n;
            }
            if (n == 0) { s.skin[c] = s.H[c]; s.T[c] = float(solidTemperature(m, s.H[c])); }
            float outside = 0;
            if (n > 0) {
                if (m.skin == 1) s.skin[c] = s.H[c];
                Lump l;
                l.m = &m;
                l.whole = 1;
                l.amount = m.parts.empty() ? nullptr : &s.amount[size_t(c)];
                l.stride = kCells;
                l.seed = (ticks * 0xD1342543DE82EF95ULL) ^ (uint64_t(uint32_t(b.cx)) << 40) ^ (uint64_t(uint32_t(b.cy)) << 20) ^ uint64_t(uint32_t(b.cz)) ^ (uint64_t(c) << 52);
                l.H = s.skin[c]; l.wet = s.wet[c]; l.depth = h * float(m.skin); l.scale = m.skin;
                soak(l, s.H[c], hh, dt);
                l.T = float(solidTemperature(m, l.H));
                const double was = l.H;
                react(l, exits, n, 1.0 / (hh * m.skin), dt);
                s.H[c] += (l.H - was) * m.skin;
                l.H += regress(l, s.H[c]);
                s.skin[c] = l.H; s.wet[c] = l.wet;
                s.T[c] = coreTemperature(m, s.H[c], l.H, m.skin);
                outside = l.T - ambientT;
                if (l.gasMade > 0 || l.burned > 0) s.authored = true;  // no longer what the World says
                s.lively = s.lively || l.gasMade > 0 || l.burned > 0 || l.wet > 0 || l.glow > 0;
                if (l.glow > 0) { b.glow += l.glow; b.glowAt += toVec3({double(c & 7), double((c >> 3) & 7), double(c >> 6)}) * l.glow; }
                if (l.gasMade > 0 && m.def.conductivity < 1) {  // wood crackles, about 20 times per mole of gas
                    uint64_t r = (ticks * 0x9E3779B97F4A7C15ULL) ^ (uint64_t(uint32_t(b.cx)) << 40) ^ (uint64_t(uint32_t(b.cy)) << 20) ^ uint64_t(uint32_t(b.cz)) ^ (uint64_t(c) << 52);
                    r ^= r >> 29; r *= 0xBF58476D1CE4E5B9ULL; r ^= r >> 32;
                    const double u = double(r & 0xFFFFFF) / 16777216.0;
                    if (u < l.gasMade * V * 20) push(EnvEvent::Crackle, centre(b, c), float(1.0 - u / (l.gasMade * V * 20)), 0, mat);
                }
                if (!m.reactions.empty()) {  // burned away?
                    double left = 0, whole = 0;
                    for (size_t k = 0; k < m.parts.size(); ++k) {
                        const double mass = chem.substance(m.parts[k]).molarMass;
                        left += s.amount[k * kCells + size_t(c)] * mass;
                        whole += m.amount[k] * mass;
                    }
                    if (left < 0.03 * whole) {
                        push(EnvEvent::Consumed, centre(b, c), 0, 0, mat);
                        s.authored = true;
                        setCell(b, c, 0, 0);
                        continue;
                    }
                }
            }
            if (m.latent > 0 && before < m.h1 && s.H[c] >= m.h1) push(EnvEvent::Melted, centre(b, c), 0, 0, mat);
            warmest = maxf(warmest, maxf(std::fabs(outside), std::fabs(s.T[c] - ambientT)));
        }
        s.warm = warmest > 0.1f;
    }
}

// ---------------------------------------------------------------- bodies

void Environment::bindBody(int body, const EnvBody& e) {
    Data& d = *d_;
    unbindBody(body);
    if (body < 0 || e.material == 0 || size_t(e.material) >= d.materials.size()) return;
    BodyHeat b;
    b.body = body;
    b.mat = e.material;
    b.done = d.clock;
    b.T = clampf(good(e.temperature, 293.15f), 1, 6000);
    b.thickness = maxf(0, good(e.thickness, 0));
    const Material& m = d.materials[e.material];
    b.H = b.skin = d.solidEnthalpy(m, double(b.T));
    b.amount = m.amount;
    d.bodyHeat.push_back(std::move(b));
}
void Environment::unbindBody(int body) {
    Data& d = *d_;
    for (size_t i = 0; i < d.bodyHeat.size(); ++i)
        if (d.bodyHeat[i].body == body) {
            d.enterBody(d.bodyHeat[i], -1);
            d.bodyHeat.erase(d.bodyHeat.begin() + long(i));
            return;
        }
}
// A body enters (+1) or leaves (-1) the ledger with everything it holds.
void Environment::Data::enterBody(const BodyHeat& b, int sign) {
    if (!(b.volume > 0)) return;
    const double V = cellVolume(), v = double(b.volume) * sign;
    addedEnergy += b.H * v;
    for (size_t k = 0; k < b.amount.size(); ++k) addedMoles[size_t(materials[b.mat].parts[k])] += b.amount[k] * v / V;
}
EnvBodyState Environment::bodyState(int body) const {
    EnvBodyState s;
    for (const BodyHeat& b : d_->bodyHeat)
        if (b.body == body) {
            const Material& m = d_->materials[b.mat];
            s.bound = true; s.burning = b.burning; s.temperature = b.T; s.melted = float(d_->meltedShare(m, b.H));
            double left = 0;
            for (size_t k = 0; k < b.amount.size(); ++k) if (m.isFuel[k]) left += b.amount[k] * d_->chem.substance(m.parts[k]).molarMass * 1e-3;
            s.fuel = m.fuel > 0 ? float(left / m.fuel) : 0;
        }
    return s;
}
void Environment::heatBody(int body, double joules) {
    if (!std::isfinite(joules)) return;
    for (BodyHeat& b : d_->bodyHeat)
        if (b.body == body && b.volume > 0) {
            // not below 100 K, and not more than 2e10 J/m^3 at once: hotter than anything that is still a solid
            const Material& m = d_->materials[b.mat];
            const double got = joules > 0 ? std::min(joules / double(b.volume), 2e10) : std::min(0.0, std::max(joules / double(b.volume), d_->solidEnthalpy(m, 100) - std::min(double(b.H), double(b.skin))));
            b.H += got;
            b.skin += got;
            b.T = float(d_->solidTemperature(m, b.skin));
            d_->addedEnergy += got * double(b.volume);
        }
}

// ---------------------------------------------------------------- water, electricity, leaves

void Environment::spray(const DVec3& p, float radius, double kg) {
    Data& d = *d_;
    d.params = &params;
    if (!(kg > 0) || !std::isfinite(kg) || d.waterId < 0 || d.cH2O < 0) return;
    d.tune();
    std::vector<std::pair<int, int>> list;
    d.cellsIn(p, radius, true, [&](int b, int c) { list.emplace_back(b, c); });
    if (list.empty()) return;
    const Channel& g = d.channels[size_t(d.cH2O)];
    const double each = wholeQuanta(kg / (d.chem.substance(d.waterId).molarMass * 1e-3) / d.cellVolume() / double(list.size()));
    for (auto [i, c] : list) {
        double left = each;
        Brick& b = d.at(i);
        d.addedMoles[size_t(d.waterId)] += each;
        if (d.airAt(i) && d.openCell(b, c)) {
            const double T = double(d.cur(b, kT)[c]);
            if (T > 373.15) {  // drops take the heat above boiling from the gas
                const double heat = g.hf + g.sensible(373.15) - d.chem.substance(d.waterId).hf, C = 3.6 * double(d.ambientP) / T;
                const double n = wholeQuanta(std::min(left, C * (T - 373.15) / heat));
                d.addChannel(b, d.cH2O);
                b.present |= 1u << d.cH2O;
                b.strong |= 1u << d.cH2O;
                d.cur(b, channelField(d.cH2O))[c] += float(n);
                const double want = n * (d.chem.substance(d.waterId).hf - g.u0);  // stays with the sum of the two
                d.radiatedEnergy += want - d.heatAir(b, c, want);
                left -= n;
                d.derive(b, uint64_t(1) << (c >> 3), false);
            }
        }
        // the rest falls on the first solid below, runs down over it, or runs away
        int64_t q[3];
        d.locate(d.centre(b, c), q);
        for (int fall = 0; fall < 32 && left > 0; ++fall, --q[1]) {
            const int k = d.find(int(q[0] >> 3), int(q[1] >> 3), int(q[2] >> 3)), cell = cellOf(int(q[0] & 7), int(q[1] & 7), int(q[2] & 7));
            if (k < 0) { if (fall > 8) break; continue; }
            if (d.openCell(d.at(k), cell)) continue;
            Solid& s = d.solids[size_t(d.at(k).solid)];
            const double room = maxd(2.0 * 55.5 / double(d.h) - s.wet[cell], 0);  // a film of 2 mm at most
            const double n = wholeQuanta(std::min(left, room));
            s.wet[cell] += n;
            s.warm = true;
            left -= n;
        }
        if (left > 0) d.ventedMoles[size_t(d.waterId)] += left;
    }
}

double Environment::electrolyse(const DVec3& p, double coulombs, double volts) {
    Data& d = *d_;
    d.params = &params;
    if (!(coulombs > 0) || !(volts >= 0) || !std::isfinite(coulombs) || !std::isfinite(volts) || d.cH2 < 0 || d.waterId < 0) return 0;
    int c = 0;
    const int i = d.findAny(p, c);
    if (i < 0 || d.openCell(d.at(i), c)) return 0;
    Solid& s = d.solids[size_t(d.at(i).solid)];
    const Material& m = d.materials[s.mat[c]];
    const int part = m.water;
    const double V = d.cellVolume(), have = s.wet[c] + (part >= 0 ? s.amount[size_t(part * kCells + c)] : 0);
    // the gas rises into the nearest open cell above, or beside
    for (int side : {3, 0, 1, 4, 5, 2}) {
        d.rebuildLists();
        const Next o = across(d.at(i), c, side);
        const DVec3 to = moved(d.centre(d.at(i), c), kNormal[side] * d.h);
        if (o.brick >= 0 && !d.openCell(d.at(o.brick), o.cell)) continue;
        int64_t q[3];
        d.tune();
        if (!d.locate(to, q) || !d.wakeAir(int(q[0] >> 3), int(q[1] >> 3), int(q[2] >> 3), nullptr)) continue;
        int cell = 0;
        const int k = d.findAir(to, cell);
        const double half = wholeQuanta(std::min(coulombs / (4 * chem::kFaraday) / V, have / 2));  // 2 water -> 2 H2 + O2
        if (k < 0 || !(half > 0)) return 0;
        const double fromSkin = std::min(s.wet[c], 2 * half);
        s.wet[c] -= fromSkin;
        if (part >= 0) s.amount[size_t(part * kCells + c)] -= 2 * half - fromSkin;
        Brick& b = d.at(k);
        double air = 0, form = -2 * half * d.chem.substance(d.waterId).hf;
        for (auto [ch, n] : {std::pair<int, double>{d.cH2, 2 * half}, std::pair<int, double>{d.cO2, half}}) {
            const Channel& g = d.channels[size_t(ch)];
            d.addChannel(b, ch);
            b.present |= 1u << ch;
            b.strong |= 1u << ch;
            d.cur(b, channelField(ch))[cell] += float(n);
            air += n * g.carried(double(s.T[c]));
            form += n * (g.hf + g.sensible(double(s.T[c])));
        }
        const double work = volts * coulombs / V;
        d.addedEnergy += work * V;
        const double heat = work - form + (air - d.heatAir(b, cell, air));
        s.H[c] += heat;
        s.skin[c] += heat;
        s.T[c] = d.coreTemperature(m, s.H[c], s.skin[c], m.skin);
        s.warm = true;
        d.derive(b, uint64_t(1) << (cell >> 3), false);
        return 2 * half * V;
    }
    return 0;
}

double Environment::photosynthesise(const DVec3& p, double light, double efficiency) {
    Data& d = *d_;
    d.params = &params;
    const int sugar = d.chem.findSubstance("C6H12O6");
    if (!(light > 0) || !std::isfinite(light) || !(efficiency >= 0) || efficiency > 1 || sugar < 0 || d.cCO2 < 0 || d.cH2O < 0) return 0;
    int c = 0;
    const int i = d.findAir(p, c);
    if (i < 0 || !d.openCell(d.at(i), c)) return 0;
    Brick& b = d.at(i);
    if (!(b.channels >> d.cCO2 & 1u) || !(b.channels >> d.cH2O & 1u)) return 0;
    const Channel &co2 = d.channels[size_t(d.cCO2)], &h2o = d.channels[size_t(d.cH2O)], &o2 = d.channels[size_t(d.cO2)];
    const double stored = d.chem.substance(sugar).hf + 6 * o2.hf - 6 * co2.hf - 6 * h2o.hf, V = d.cellVolume();  // J/mol, from steam
    float &nc = d.cur(b, channelField(d.cCO2))[c], &nh = d.cur(b, channelField(d.cH2O))[c], &no = d.cur(b, channelField(d.cO2))[c];
    const double x = wholeQuanta(std::min(light * efficiency / stored / V, std::min(double(nc), double(nh)) / 6) - 0.5 * double(kQuantum));
    if (!(x > 0)) return 0;
    nc -= float(6 * x); nh -= float(6 * x); no += float(6 * x);
    d.ventedMoles[size_t(sugar)] += x;
    // the light comes in as heat, the reaction takes its share out of it
    const double used = x * (6 * o2.u0 + d.chem.substance(sugar).hf - 6 * co2.u0 - 6 * h2o.u0);
    d.addedEnergy += d.heatAir(b, c, light / V - used) * V + used * V;
    d.derive(b, uint64_t(1) << (c >> 3), false);
    return x * V;
}

void Environment::setRadiant(RadiantFn fn, void* user) { d_->radiant = fn; d_->radiantUser = user; }

// ---------------------------------------------------------------- what shines and what bangs

void Environment::Data::gatherEmitters() {
    emitters.clear();
    int loudest = -1;
    for (int i : active) {
        Brick& b = at(i);
        const float* warm = cur(b, kT);
        simd::F4 top = simd::load(warm);
        for (int c = 4; c < kCells; c += 4) top = simd::max(top, simd::load(warm + c));
        alignas(16) float tops[4];
        simd::store(tops, top);
        b.hottest = maxf(maxf(tops[0], tops[1]), maxf(tops[2], tops[3]));
        const bool burns = b.heat > 0;
        if (burns != b.burning && (burns || b.heat <= 0)) {
            if (burns) { b.burning = true; b.fade = 0; push(EnvEvent::Ignition, centre(b, cellOf(4, 4, 4)), b.heat, 0, 0); }
            else if (++b.fade > 15) { b.burning = false; push(EnvEvent::Extinguished, centre(b, cellOf(4, 4, 4)), 0, 0, 0); }
        } else b.fade = 0;
        // a bang: above 500 Pa and twice what it was in the last fifth of a second
        if (b.peak > 500 && b.peak > 2 * b.lastPeak) { if (loudest < 0 || b.peak > at(loudest).peak) loudest = i; b.lastPeak = b.peak; }
        else b.lastPeak += (b.peak - b.lastPeak) * minf(1, tickDt * 5);
        if (b.radiant > 1 && burns) {
            const float *q = cur(b, kHeat), *T = cur(b, kT);
            double w = 0, x = 0, y = 0, z = 0, t = 0;
            for (int c = 0; c < kCells; ++c) {
                const double v = double(q[c]);
                if (!(v > 0)) continue;
                w += v; x += v * (c & 7); y += v * ((c >> 3) & 7); z += v * (c >> 6); t += v * double(T[c]);
            }
            if (w > 0) {
                EnvEmitter e;
                const DVec3 o = origin(b);
                e.position = {o.x + (x / w + 0.5) * double(h), o.y + (y / w + 0.5) * double(h), o.z + (z / w + 0.5) * double(h)};
                e.power = b.radiant; e.temperature = float(t / w); e.radius = 2 * h;
                emitters.push_back(e);
            }
        }
        if (!burns) b.radiant = 0;
    }
    if (loudest >= 0) {
        const Brick& b = at(loudest);
        alignas(16) float P[kCells];
        pressures(loudest, P);
        double e = 0;
        for (int c = 0; c < kCells; ++c) e += double(maxf(P[c], 0));
        push(EnvEvent::Boom, centre(b, cellOf(4, 4, 4)), b.peak, float(e * cellVolume() / 0.4), 0);
    }
    for (int i : solidList) {
        const Brick& b = at(i);
        if (!(b.glow > 1)) continue;
        EnvEmitter e;
        e.position = moved(origin(b), (b.glowAt * (1 / b.glow) + Vec3{0.5f, 0.5f, 0.5f}) * h);
        e.power = b.glow; e.temperature = 0; e.radius = 2 * h;
        const Solid& s = solids[size_t(b.solid)];
        for (int c = 0; c < kCells; ++c) if (s.mat[c]) e.temperature = maxf(e.temperature, s.T[c]);
        emitters.push_back(e);
    }
    bright.clear();  // the eight strongest, the earlier one first among equals; std::stable_sort would take memory
    for (const EnvEmitter& e : emitters) {
        size_t k = bright.size();
        while (k > 0 && e.power > bright[k - 1].power) --k;
        if (k >= 8) continue;
        if (bright.size() == 8) bright.pop_back();
        bright.insert(bright.begin() + long(k), e);
    }
}

}  // namespace d3::phys::dim3
