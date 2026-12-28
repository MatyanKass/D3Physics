// D3 Physics 3D: the life of the bricks of an Environment, its ledger and the public functions.
#include <algorithm>
#include <chrono>
#include <cmath>

#include "env_grid.h"

namespace d3::phys::dim3 {

namespace {
using Clock = std::chrono::steady_clock;
float since(Clock::time_point t) { return std::chrono::duration<float, std::milli>(Clock::now() - t).count(); }
uint64_t keyOf(int x, int y, int z) { return (uint64_t(uint32_t(z) & 0x1FFFFF) << 42) | (uint64_t(uint32_t(y) & 0x1FFFFF) << 21) | uint64_t(uint32_t(x) & 0x1FFFFF); }
size_t mix(uint64_t k) { k ^= k >> 31; k *= 0x9E3779B97F4A7C15ULL; k ^= k >> 29; return size_t(k); }
bool goodPoint(const DVec3& p) { return std::isfinite(p.x) && std::isfinite(p.y) && std::isfinite(p.z); }
float orElse(float v, float d) { return std::isfinite(v) ? v : d; }
constexpr int kSideNb[6] = {12, 14, 10, 16, 4, 22};
constexpr int kDir[6][3] = {{-1, 0, 0}, {1, 0, 0}, {0, -1, 0}, {0, 1, 0}, {0, 0, -1}, {0, 0, 1}};
}  // namespace

// ---------------------------------------------------------------- places

bool Environment::Data::locate(const DVec3& p, int64_t c[3]) const {
    if (!goodPoint(p)) return false;
    const double k = 1.0 / double(h), v[3] = {p.x * k, p.y * k, p.z * k};
    for (int i = 0; i < 3; ++i) {
        if (!(std::fabs(v[i]) < 8.0e6)) return false;  // the table holds 2^21 bricks along an axis
        c[i] = int64_t(std::floor(v[i]));
    }
    return true;
}
int Environment::Data::find(int x, int y, int z) const {
    if (table.empty()) return -1;
    const uint64_t key = keyOf(x, y, z);
    for (size_t i = mix(key);; ++i) {
        const Slot& s = table[i & (table.size() - 1)];
        if (!s.used) return -1;
        if (s.used == 1 && s.key == key) return s.brick;
    }
}
int Environment::Data::findAny(const DVec3& p, int& cell) const {
    int64_t c[3];
    if (!locate(p, c)) return -1;
    cell = cellOf(int(c[0] & 7), int(c[1] & 7), int(c[2] & 7));
    return find(int(c[0] >> 3), int(c[1] >> 3), int(c[2] >> 3));
}
int Environment::Data::findAir(const DVec3& p, int& cell) const {
    const int b = findAny(p, cell);
    return airAt(b) ? b : -1;
}

int Environment::Data::makeBrick(int x, int y, int z) {
    const int old = find(x, y, z);
    if (old >= 0) return old;
    if (size_t(tableCount + 1) * 2 > table.size()) {  // grow, and forget the removed ones
        std::vector<Slot> t(std::max<size_t>(64, table.size() * 2), Slot{0, -1, 0});
        tableCount = 0;
        for (const Slot& s : table)
            if (s.used == 1) {
                size_t i = mix(s.key);
                while (t[i & (t.size() - 1)].used) ++i;
                t[i & (t.size() - 1)] = s;
                ++tableCount;
            }
        table.swap(t);
    }
    int id;
    if (!freeBricks.empty()) { id = freeBricks.back(); freeBricks.pop_back(); }
    else { id = int(bricks.size()); addOne(bricks); addOne(pressure); }
    Brick& b = at(id);
    b = Brick();
    b.cx = x; b.cy = y; b.cz = z; b.used = true;
    for (int& v : b.nb) v = -1;
    for (int& v : b.cur) v = -1;
    for (int& v : b.nxt) v = -1;
    const uint64_t key = keyOf(x, y, z);
    size_t i = mix(key);
    while (table[i & (table.size() - 1)].used == 1) ++i;
    Slot& s = table[i & (table.size() - 1)];
    if (!s.used) ++tableCount;
    s = {key, id, 1};
    const double size = 8.0 * double(h);
    for (const auto& k : keeps) {
        const DVec3 o = origin(b);
        if (o.x < k.second.x && o.x + size > k.first.x && o.y < k.second.y && o.y + size > k.first.y && o.z < k.second.z && o.z + size > k.first.z) b.keep = true;
    }
    listsDirty = true;
    return id;
}
void Environment::Data::dropBrick(int id) {
    Brick& b = at(id);
    const uint64_t key = keyOf(b.cx, b.cy, b.cz);
    for (size_t i = mix(key);; ++i) {
        Slot& s = table[i & (table.size() - 1)];
        if (!s.used) break;
        if (s.used == 1 && s.key == key) { s.used = 2; s.brick = -1; break; }
    }
    for (int& v : b.cur) pool.give(v);
    for (int& v : b.nxt) pool.give(v);
    if (b.links >= 0) freeLinks.push_back(b.links);
    if (b.solid >= 0) {
        for (int c = 0; c < kCells; ++c) if (solids[size_t(b.solid)].mat[c]) setCell(b, c, 0, 0);
        solids[size_t(b.solid)] = Solid();
        freeSolids.push_back(b.solid);
    }
    b = Brick();
    freeBricks.push_back(id);
    listsDirty = true;
}

void Environment::Data::rebuildLists() {
    if (!listsDirty) return;
    listsDirty = false;
    linksDirty = true;
    active.clear(); solidList.clear(); even.clear(); odd.clear(); movers.clear();
    for (int i = 0; i < int(bricks.size()); ++i) {
        Brick& b = at(i);
        if (!b.used) continue;
        if (b.air) active.push_back(i);
        if (b.solid >= 0) solidList.push_back(i);
        for (int k = 0; k < 27; ++k) b.nb[k] = find(b.cx + k % 3 - 1, b.cy + k / 3 % 3 - 1, b.cz + k / 9 - 1);
    }
    auto before = [&](int i, int j) {
        const Brick &a = at(i), &b = at(j);
        return a.cz != b.cz ? a.cz < b.cz : (a.cy != b.cy ? a.cy < b.cy : a.cx < b.cx);
    };
    std::sort(active.begin(), active.end(), before);
    std::sort(solidList.begin(), solidList.end(), before);
    for (int i : active) ((at(i).cx + at(i).cy + at(i).cz) & 1 ? odd : even).push_back(i);
    for (int i : active) if (!at(i).frozen) movers.push_back(i);
    for (size_t k = 0; k < active.size(); ++k) at(active[k]).order = at(active[k]).last = int(k);
    scratch2.clear();
    for (int i : active) { int last = at(i).last; for (int n : at(i).nb) if (airAt(n)) last = std::max(last, at(n).last); scratch2.push_back(last); }
    for (size_t k = 0; k < active.size(); ++k) at(active[k]).last = scratch2[k];
}

// ---------------------------------------------------------------- set-up

void Environment::Data::setup(const EnvParams& p) {
    h = clampf(orElse(p.cellSize, 0.25f), 0.05f, 4.0f);
    if (chem.findSubstance("N2") < 0 || chem.findSubstance("O2") < 0) chem = chem::Chemistry::extended();
    auto addChannelFor = [&](int s) {
        if (s < 0 || int(channels.size()) >= kMaxChannels) return;
        for (const Channel& c : channels) if (c.substance == s) return;
        const chem::Substance& x = chem.substance(s);
        Channel c;
        c.substance = s;
        c.gas = x.phase == chem::Phase::Gas ? 1.0f : 0.0f;
        c.cp = x.cp; c.slope = x.cpSlope; c.hf = x.hf;
        c.a = float(x.cp - (c.gas > 0 ? kGasR : 0.0));
        c.b = float(x.cpSlope);
        c.mass = float(x.molarMass * 1e-3);
        c.u0 = x.hf - (c.gas > 0 ? kGasR * kT0 : 0.0);
        channels.push_back(c);
    };
    addChannelFor(chem.findSubstance("N2"));
    addChannelFor(chem.findSubstance("O2"));
    for (int s = 0; s < chem.substanceCount(); ++s) if (chem.substance(s).phase == chem::Phase::Gas) addChannelFor(s);
    // solids that burn in the air by themselves float there: soot
    for (int r = 0; r < chem.reactionCount(); ++r) {
        const chem::Reaction& x = chem.reaction(r);
        if (x.surface || x.ignition <= 0) continue;
        for (const auto* side : {&x.reactants, &x.products})
            for (const auto& q : *side) if (chem.substance(q.first).phase != chem::Phase::Aqueous) addChannelFor(q.first);
    }
    auto channelOf = [&](const char* name) { const int s = chem.findSubstance(name); for (size_t c = 0; c < channels.size(); ++c) if (channels[c].substance == s) return int(c); return -1; };
    cN2 = channelOf("N2"); cO2 = channelOf("O2"); cH2O = channelOf("H2O"); cCO2 = channelOf("CO2"); cSoot = channelOf("soot"); cH2 = channelOf("H2");
    waterId = chem.findSubstance("water");
    ventedMoles.assign(size_t(chem.substanceCount()), 0.0);
    addedMoles.assign(size_t(chem.substanceCount()), 0.0);
    zeroPage = pool.take(0);
    for (int& a : ambientPage) a = zeroPage;
    prepareReactions();
    materials.emplace_back();
    auto add = [&](const char* name, float k, float rho, float c, float e, std::vector<EnvMaterial::Part> parts = {}, float melt = 0, float latent = 0, float liquidK = 0, float liquidC = 0) {
        EnvMaterial m;
        m.name = name; m.conductivity = k; m.density = rho; m.heatCapacity = c; m.emissivity = e; m.parts = std::move(parts);
        m.meltTemperature = melt; m.latentHeat = latent; m.liquidConductivity = liquidK; m.liquidHeatCapacity = liquidC;
        if (makeMaterial(m) == 0) { m.parts.clear(); makeMaterial(m); }  // a chemistry without these substances
    };
    // Handbook orders of magnitude at room temperature (CRC, engineering tables).
    add("stone", 1.4f, 2400, 880, 0.9f);
    add("steel", 45, 7850, 490, 0.7f, {{"iron", 1}}, 1770, 2.47e5f, 30, 800);
    add("glass", 1.0f, 2500, 840, 0.92f);
    add("wood", 0.15f, 500, 1700, 0.9f, {{"cellulose", 0.9f}, {"water", 0.1f}});
    add("ice", 2.2f, 917, 2090, 0.95f, {}, 273.15f, 3.34e5f, 0.6f, 4186);
    add("petrol", 0.13f, 703, 2230, 0.9f, {{"petrol", 1}});
    add("propellant", 0.2f, 1000, 1200, 0.9f, {{"propellant", 1}});
    // Thermic mix. Heat capacity: melting of the products spread over the range up to 3000 K; near 3130 K
    // the iron boils and holds the temperature. Both from handbook heats, by memory.
    add("thermic mix", 1.0f, 2000, 1270, 0.8f, {{"thermic mix", 1}}, 3130, 3.2e6f);
    add("copper", 390, 8960, 385, 0.6f, {}, 1358, 2.05e5f, 170, 490);
    add("iron", 80, 7870, 449, 0.7f, {{"iron", 1}}, 1811, 2.47e5f, 35, 820);
    for (uint8_t& m : worldMaterial) m = kEnvStone;
}

// Ordinary air, passed through the same kernels as the cells: so a quiet cell equals its
// surroundings to the last bit and nothing moves by itself.
void Environment::Data::makeAmbient() {
    const EnvParams& p = use;
    const Vec3 wind = finite(p.wind) ? p.wind : Vec3{};
    const EnvParams& o = ambientFor;
    if (!ambientDirty && p.ambientTemperature == o.ambientTemperature && p.ambientPressure == o.ambientPressure && p.ambientOxygen == o.ambientOxygen && wind.x == ambientWind.x &&
        wind.y == ambientWind.y && wind.z == ambientWind.z)
        return;
    ambientDirty = false;
    ambientFor = p;
    ambientWind = wind;
    const double T = double(clampf(orElse(p.ambientTemperature, 293.15f), 100, 1000)), P = double(clampf(orElse(p.ambientPressure, 101325), 1000, 1e6f)), x = double(clampf(orElse(p.ambientOxygen, 0.2095f), 0, 1));
    const double n = P / (kGasR * T);
    for (Channel& c : channels) c.ambient = 0;
    channels[size_t(cO2)].ambient = float(wholeQuanta(n * x));
    channels[size_t(cN2)].ambient = float(wholeQuanta(n - n * x));
    double E = 0;
    for (const Channel& c : channels) E += double(c.ambient) * (c.sensible(T) - (c.gas > 0 ? kGasR * (T - kT0) : 0));
    Brick b;
    for (int& v : b.cur) v = -1;
    for (int& v : b.nxt) v = -1;
    auto page = [&](int f, float v) {
        if (ambientPage[f] == zeroPage) ambientPage[f] = pool.take(v);
        else for (int i = 0; i < kCells; ++i) pool.at(ambientPage[f])[i] = v;
        b.cur[f] = ambientPage[f];
    };
    page(kU, wind.x); page(kV, wind.y); page(kW, wind.z);
    page(kE, float(E)); page(kG, 0); page(kT, 0); page(kPE, 0); page(kLift, 0);
    b.cur[kG] = ambientPage[kLift];
    for (int c : {cN2, cO2}) { page(channelField(c), channels[size_t(c)].ambient); b.channels |= 1u << c; }
    ambientE = double(float(E));
    ambientP = 0; ambientRho = 1;
    derive(b, ~uint64_t(0), false);
    ambientP = pool.at(ambientPage[kPE])[0];
    float rho = 0;  // summed in the order of derive()
    for (const Channel& c : channels) if (c.ambient > 0) rho += c.mass * c.ambient;
    ambientRho = rho;
    derive(b, ~uint64_t(0), false);
    ambientT = pool.at(ambientPage[kT])[0];
    energyFlow(b, pool.at(ambientPage[kG]));
    float weight = 1.0f / (float(n) * maxf(1e-6f, orElse(p.wakeShare, 0.002f)));
    for (Channel& c : channels) c.foreign = &c == &channels[size_t(cN2)] || &c == &channels[size_t(cO2)] ? 0 : (c.gas > 0 ? weight : 1000 * weight);
}

// ---------------------------------------------------------------- air comes and goes

void Environment::Data::addChannel(Brick& b, int c) {
    if (b.channels >> c & 1u) return;
    b.channels |= 1u << c;
    b.cur[channelField(c)] = pool.take(0);
}
void Environment::Data::ensureChannels() {
    for (int i : active) {
        Brick& b = at(i);
        uint32_t need = b.present;
        for (int s : kSideNb) if (airAt(b.nb[s])) need |= at(b.nb[s]).present;
        need &= ~b.channels;
        for (int c = 0; need; ++c, need >>= 1) if (need & 1u) addChannel(b, c);
    }
}
void Environment::Data::ledgerIn(int c, double n) { addedMoles[size_t(channels[size_t(c)].substance)] += n; }

bool Environment::Data::wakeAir(int x, int y, int z, World* world, float value) {
    int id = find(x, y, z);
    if (airAt(id)) return true;
    int count = 0;
    if (listsDirty) { for (const Brick& b : bricks) count += b.air; } else count = int(active.size());
    if (count >= brickBudget) {
        int quiet = -1;
        float least = 0.25f * value;
        for (int i = 0; i < int(bricks.size()); ++i) {
            const Brick& b = at(i);
            const float v = maxf(b.dev, b.speed / still());
            if (b.air && !b.keep && !(b.heat > 0) && b.fresh != ticks + 1 && (b.fed == 0 || b.fed < ticks) && v < least) { least = v; quiet = i; }
        }
        if (quiet < 0) { ++stats.refused; return false; }
        calmAir(quiet);
        id = find(x, y, z);
    }
    makeAmbient();
    id = makeBrick(x, y, z);
    if (world && use.solidsFromWorld) readWorld(at(id), *world);
    Brick& b = at(id);
    b.air = true;
    b.fresh = ticks + 1;
    b.fed = 0;
    b.calm = 0;
    for (int f = 0; f < kDouble; ++f) if (f != kFlame) b.cur[f] = pool.take(0);
    for (int f : {kT, kPE}) b.cur[f] = pool.take(0);
    for (int f : {kU, kV, kW}) if (!b.indoor) std::memcpy(cur(b, f), pool.at(ambientPage[f]), sizeof(Page));
    if (!b.indoor) for (int i = 0; i < 192; ++i) cur(b, kEdge)[i] = i < 64 ? ambientWind.x : (i < 128 ? ambientWind.y : ambientWind.z);
    // the faces shared with a neighbour that is already there keep their wind
    if (const int n = find(x - 1, y, z); airAt(n)) for (int r = 0; r < 64; ++r) cur(b, kU)[8 * r] = cur(at(n), kEdge)[r];
    if (const int n = find(x, y - 1, z); airAt(n)) for (int j = 0; j < 8; ++j) for (int i = 0; i < 8; ++i) cur(b, kV)[cellOf(i, 0, j)] = cur(at(n), kEdge)[64 + i + 8 * j];
    if (const int n = find(x, y, z - 1); airAt(n)) for (int i = 0; i < 64; ++i) cur(b, kW)[i] = cur(at(n), kEdge)[128 + i];
    addChannel(b, cN2);
    addChannel(b, cO2);
    int open = 0;
    float *E = cur(b, kE), *n = cur(b, channelField(cN2)), *o = cur(b, channelField(cO2));
    for (int c = 0; c < kCells; ++c)
        if (openCell(b, c)) { ++open; E[c] = float(ambientE); n[c] = channels[size_t(cN2)].ambient; o[c] = channels[size_t(cO2)].ambient; }
    b.present = b.strong = (1u << cN2) | (1u << cO2);
    ledgerIn(cN2, open * double(channels[size_t(cN2)].ambient));
    ledgerIn(cO2, open * double(channels[size_t(cO2)].ambient));
    addedEnergy += open * ambientE * cellVolume();
    derive(b, ~uint64_t(0), false);
    std::memset(static_cast<void*>(&pressure[size_t(id)]), 0, sizeof(Pressure));
    listsDirty = true;
    return true;
}

void Environment::Data::calmAir(int id) {
    Brick& b = at(id);
    if (!b.air) return;
    if (const int n = find(b.cx - 1, b.cy, b.cz); airAt(n)) for (int r = 0; r < 64; ++r) cur(at(n), kEdge)[r] = cur(b, kU)[8 * r];
    if (const int n = find(b.cx, b.cy - 1, b.cz); airAt(n)) for (int j = 0; j < 8; ++j) for (int i = 0; i < 8; ++i) cur(at(n), kEdge)[64 + i + 8 * j] = cur(b, kV)[cellOf(i, 0, j)];
    if (const int n = find(b.cx, b.cy, b.cz - 1); airAt(n)) for (int i = 0; i < 64; ++i) cur(at(n), kEdge)[128 + i] = cur(b, kW)[i];
    double E = 0;
    for (int c = 0; c < kCells; ++c) E += double(cur(b, kE)[c]);
    ventedEnergy += E * cellVolume();
    for (size_t k = 0; k < channels.size(); ++k)
        if (b.channels >> k & 1u) {
            double n = 0;
            for (int c = 0; c < kCells; ++c) n += double(cur(b, channelField(int(k)))[c]);
            ventedMoles[size_t(channels[k].substance)] += n;
        }
    for (int& v : b.cur) pool.give(v);
    for (int& v : b.nxt) pool.give(v);
    if (b.links >= 0) { freeLinks.push_back(b.links); b.links = -1; }
    b.air = false;
    b.channels = b.present = b.strong = 0;
    b.rows = 0;
    b.outflow = b.heat = b.peak = b.lastPeak = b.calm = b.radiant = 0;
    if (b.burning) { b.burning = false; push(EnvEvent::Extinguished, centre(b, cellOf(4, 4, 4)), 0, 0, 0); }
    listsDirty = true;
    if (b.solid < 0) dropBrick(id);
    else if (!solids[size_t(b.solid)].authored && !solids[size_t(b.solid)].warm) dropBrick(id);
}

void Environment::Data::life(float dt, World* world) {
    using namespace d3::simd;
    const float iT = 1.0f / maxf(0.01f, use.wakeTemperature);
    const int count = int(channels.size());
    each(active, [&](int index) {  // how unusual is the air, and at which side
        Brick& b = at(index);
        const float* T = cur(b, kT);
        alignas(16) float P[kCells];
        pressures(index, P);
        const F4 ta = splat(ambientT), kT4 = splat(iT), kP4 = splat(1.0f / 500.0f);
        F4 all = zero(), side[6] = {zero(), zero(), zero(), zero(), zero(), zero()}, first = zero(), last = zero();
        const float* n[kMaxChannels];
        F4 w[kMaxChannels];
        int m = 0;
        for (int c = 0; c < count; ++c) if ((b.present >> c & 1u) && channels[size_t(c)].foreign > 0) { n[m] = pool.at(b.cur[channelField(c)]); w[m++] = splat(channels[size_t(c)].foreign); }
        const uint8_t* mat = b.solid >= 0 ? solids[size_t(b.solid)].mat : nullptr;
        for (int r = 0; r < kRows; ++r) {
            F4 row = zero();
            for (int x = 0; x < 8; x += 4) {
                const int i = 8 * r + x;
                F4 dT = abs(load(T + i) - ta) * kT4;
                if (mat) dT = maskz(set(mat[i] ? 0.0f : 1.0f, mat[i + 1] ? 0.0f : 1.0f, mat[i + 2] ? 0.0f : 1.0f, mat[i + 3] ? 0.0f : 1.0f) > zero(), dT);
                F4 f = zero();
                for (int k = 0; k < m; ++k) f += w[k] * load(n[k] + i);
                const F4 d = max(max(dT, f), abs(load(P + i)) * kP4);
                row = max(row, d);
                if (x == 0) first = max(first, d); else last = max(last, d);
            }
            const int y = r & 7, z = r >> 3;
            if (y == 0) side[2] = max(side[2], row);
            if (y == 7) side[3] = max(side[3], row);
            if (z == 0) side[4] = max(side[4], row);
            if (z == 7) side[5] = max(side[5], row);
            all = max(all, row);
        }
        auto top = [](F4 a) { return maxf(maxf(lane(a, 0), lane(a, 1)), maxf(lane(a, 2), lane(a, 3))); };
        b.dev = top(all);
        for (int k = 2; k < 6; ++k) b.side[k] = top(side[k]);
        b.side[0] = lane(first, 0);
        b.side[1] = lane(last, 3);
    }, 4);

    // traces go to the ledger, empty pages back to the pool
    for (int i : active) {
        Brick& b = at(i);
        uint32_t around = b.strong, touched = b.present;
        for (int s : kSideNb) if (airAt(b.nb[s])) { around |= at(b.nb[s]).strong; touched |= at(b.nb[s]).present; }
        const uint32_t own = b.channels & ~((1u << cN2) | (1u << cO2));
        for (int c = 0; c < count; ++c) {
            if (!(own >> c & 1u) || (around >> c & 1u)) continue;
            if (b.present >> c & 1u) {
                double n = 0;
                for (int k = 0; k < kCells; ++k) { float& v = cur(b, channelField(c))[k]; n += double(v); v = 0; }
                ventedMoles[size_t(channels[size_t(c)].substance)] += n;
                b.present &= ~(1u << c);
            } else if (!(touched >> c & 1u)) {
                pool.give(b.cur[channelField(c)]);
                b.channels &= ~(1u << c);
            }
        }
    }

    std::vector<Wish>& wishes = wishList;
    wishes.clear();
    const float still = this->still();
    for (int i : active) {
        Brick& b = at(i);
        const float fast = b.speed / still;
        const bool crowded = int(active.size()) > movedBudget;  // then wind alone is no reason to stay
        bool needed = b.keep || b.dev > 0.7f || (fast > 0.8f && !crowded) || b.heat > 0;
        for (int d = 0; d < 6; ++d) {
            if (!(b.sideOpen >> d & 1u)) continue;
            const float v = maxf(b.side[d], b.sideSpeed[d] / still);
            const int n = b.nb[kSideNb[d]];
            if (v > 1 && !airAt(n) && (b.side[d] > 1 || int(active.size()) < movedBudget)) wishes.push_back({v, b.cx + kDir[d][0], b.cy + kDir[d][1], b.cz + kDir[d][2]});
            if (airAt(n)) needed = needed || maxf(at(n).side[d ^ 1], crowded ? 0.0f : at(n).sideSpeed[d ^ 1] / still) > 1;
        }
        b.calm = needed ? 0 : b.calm + dt;
    }
    for (int i : solidList) {  // a hot wall warms the air
        const Brick& b = at(i);
        if (!b.air && solids[size_t(b.solid)].warm) {
            float hot = 0;
            for (int c = 0; c < kCells; ++c) if (solids[size_t(b.solid)].mat[c]) hot = maxf(hot, std::fabs(solids[size_t(b.solid)].T[c] - ambientT));
            if (hot > 20) wishes.push_back({hot * 0.05f, b.cx, b.cy, b.cz});
        }
    }
    std::sort(wishes.begin(), wishes.end(), [](const Wish& a, const Wish& b) {
        return a.value != b.value ? a.value > b.value : (a.z != b.z ? a.z < b.z : (a.y != b.y ? a.y < b.y : a.x < b.x));
    });
    int left = wakeLimit;
    woken = 0;
    std::swap(brickBudget, crowd);
    for (const Wish& w : wishes) if (!airAt(find(w.x, w.y, w.z))) { if (left-- <= 0) break; woken += wakeAir(w.x, w.y, w.z, world, w.value); }
    std::swap(brickBudget, crowd);
    for (int i : solidList) {  // walls that have cooled down where no air is left
        const Brick& b = at(i);
        if (!b.used || b.air || solids[size_t(b.solid)].warm || solids[size_t(b.solid)].authored) continue;
        dropBrick(i);
    }
    scratch = active;
    for (int i : scratch) if (at(i).calm >= use.calmTime) calmAir(i);
    rebuildLists();
}

void Environment::Data::readParams() {
    const EnvParams d;
    use = *params;
    auto clean = [](float& v, float fallback, float lo, float hi) { v = clampf(std::isfinite(v) ? v : fallback, lo, hi); };
    if (!finite(use.gravity) || length(use.gravity) > 1000) use.gravity = d.gravity;
    if (!finite(use.wind) || length(use.wind) > 300) use.wind = d.wind;
    clean(use.quality, d.quality, 0, 1);
    clean(use.ambientTemperature, d.ambientTemperature, 100, 1000);
    clean(use.ambientPressure, d.ambientPressure, 1000, 1e6f);
    clean(use.ambientOxygen, d.ambientOxygen, 0, 1);
    clean(use.mixing, d.mixing, 0, 100);
    clean(use.gust, d.gust, 0, 10);
    clean(use.gustLength, d.gustLength, 0.1f, 1e5f);
    clean(use.windProfile, d.windProfile, 0, 1);
    clean(use.groundHeight, d.groundHeight, -1e7f, 1e7f);
    clean(use.shelterLength, d.shelterLength, 0, 1e4f);
    clean(use.criticalFlame, d.criticalFlame, 300, 1e4f);
    clean(use.radiantShare, d.radiantShare, 0, 0.9f);
    clean(use.smokeExtinction, d.smokeExtinction, 0, 1e6f);
    clean(use.bodyDrag, d.bodyDrag, 0, 100);
    clean(use.wakeTemperature, d.wakeTemperature, 0.01f, 1e4f);
    clean(use.wakeSpeed, d.wakeSpeed, 0.01f, 1000);
    clean(use.wakeShare, d.wakeShare, 1e-6f, 1);
    clean(use.calmTime, d.calmTime, 0, 1e6f);
    use.maxBricks = std::clamp(use.maxBricks, 1, 1 << 20);
}

void Environment::Data::tune() {
    readParams();
    const float q = clampf(orElse(use.quality, 1), 0, 1);
    quality = q;
    int s = use.stepsPerTick;
    if (s <= 0) s = q >= 0.95f ? 1 : (q >= 0.35f ? 2 : 4);
    stages = s >= 3 ? 4 : (s == 2 ? 2 : 1);
    cycles = use.pressureCycles > 0 ? std::min(use.pressureCycles, 50) : (q >= 0.7f ? 2 : 1);
    substepLimit = use.maxSubsteps > 0 ? std::min(use.maxSubsteps, 32) : (q >= 0.7f ? 16 : 8);  // plan() allows what fits
    secondOrder = q >= 0.3f;
    heatSplit = q >= 0.7f ? 2 : 4;
    brickBudget = std::max(1, int(float(std::max(1, use.maxBricks)) * (0.25f + 0.75f * q)));
}

// ---------------------------------------------------------------- the step

// At rest: a centimetre per second, a twentieth of a degree, 10 Pa, no fire, no source.
void Environment::Data::freeze() {
    for (int i : active) {
        Brick& b = at(i);
        b.quiet = b.dev < 0.02f && b.speed < 0.01f && !(b.heat > 0) && !b.stirred && b.fed != ticks + 1 && b.fresh != ticks + 1;
        b.stirred = false;
    }
    movers.clear();
    for (int i : active) {
        Brick& b = at(i);
        b.frozen = b.quiet;
        for (int n : b.nb) if (airAt(n)) b.frozen = b.frozen && at(n).quiet;
        if (!b.frozen) movers.push_back(i);
    }
}

// Bounds the work of one step() by counting, never by the clock. Prices in units of about a
// microsecond on a 2 GHz core. Within the limit the plan that lets air move fastest wins; ties go to
// the shorter tick, and if the air is faster still the clock of the grid slows down. Too much of everything: the tick is spread over 4 calls with one substep.
void Environment::Data::plan(float dt) {
    constexpr float kFlow = 12, kLife = 4, kWake = 25, kSolve = 5, kCycle = 5, kCarry = 3, kField = 2.7f, kMinor = 1.5f, kBurn = 5, kStep = 0.25f;
    workLimit = use.workPerStep > 0 ? maxf(100, use.workPerStep) : maxf(1500, 9000 * quality);
    float fastest = 0, fields = 0, minors = 0, burning = 0;
    for (int i : movers) {
        const Brick& b = at(i);
        fastest = maxf(fastest, b.outflow);
        fields += float(bitCount(b.channels)) + 1;
        burning += b.cur[kFlame] >= 0;
    }
    const float now = float(movers.size());
    // Where the grid may still grow by itself: as many as even the longest tick can pay for, with room
    // for two more gases in each, or for all that a fire makes.
    const float gases = now > 0 ? fields / now : 3, later = burning > 0 ? maxf(gases + 1, 8) : gases + 2;
    const float dearest = maxf(maxf(kLife + kFlow, kSolve + kCycle), kCarry + kField * 5.5f + kMinor * maxf(later - 5.5f, 0));
    crowd = std::min(brickBudget, std::max(8, int(workLimit / dearest)));
    if (fastest * dt > 1) woken = std::max(8, int(workLimit / 200));  // a blast is about to wake its surroundings
    woken = std::clamp(crowd - int(active.size()), 0, woken);
    const float n = now + float(woken), grown = now > 0 ? n / now : 1;  // it goes on growing as it did
    const float air = kFlow * n;
    burning = maxf(kBurn * burning, use.kinetic ? kStep * float(stats.chemistrySteps) : 0.0f) * grown;
    auto price = [&](int s, int sub) {
        const float a = kLife * n + kWake * float(woken) + air * float(sub), p = (kSolve + kCycle * float(cycles)) * n, c = (kCarry * now + kField * (fields - minors) + kMinor * minors) * grown * float(sub), r = burning;
        return s == 1 ? a + p + c + r : (s == 2 ? maxf(a + p, c + r) : maxf(maxf(a, p), maxf(c, r)));
    };
    int bestStages = 4, bestSub = 1;
    // short of work: what there is little of is carried at first order
    minorMask = 0;
    if (price(stages, 1) > workLimit) {
        float top[kMaxChannels] = {};
        for (int i : active) for (int c = 0; c < int(channels.size()); ++c) if (at(i).present >> c & 1u) top[c] = maxf(top[c], at(i).top[c]);
        for (int c = 0; c < int(channels.size()); ++c) if (c != cN2 && c != cO2 && top[c] < 0.02f * (channels[size_t(cN2)].ambient + channels[size_t(cO2)].ambient)) minorMask |= 1u << c;
        for (int i : movers) minors += float(bitCount(at(i).channels & minorMask));
    }
    float best = 0;
    for (int s = stages; s <= 4; s *= 2) {
        const int need = std::clamp(int(std::ceil(minf(fastest * dt * float(s) / 0.7f, 1000.0f))), 1, substepLimit);
        for (int sub = need; sub >= 1; --sub) {
            if (price(s, sub) > workLimit) continue;
            const float reach = sub == need && need < substepLimit ? 1e9f : float(sub) / float(s);
            if (reach > best) {
                best = reach;
                bestStages = s;
                for (bestSub = sub; bestSub < substepLimit && price(s, bestSub + 1) <= workLimit;) ++bestSub;  // in case it gets faster within the tick
            }
            break;
        }
    }
    if (best == 0 && now > 0) cycles = 1;
    const float each = n > 0 ? price(stages, 1) / n : 40;
    movedBudget = int(workLimit / maxf(each, 20));  // beyond this many, air that merely moves gets no bricks
    wakeLimit = std::max(8, int(workLimit / 200));
    stages = n > 0 ? bestStages : stages;
    if (n > 0) substepLimit = bestSub;
    // Air too fast for that many substeps: the tick covers less time, down to a quarter. Shorter ticks
    // damp less and make the air faster still, so what is left is done by calmDown().
    const float way = fastest * dt * float(stages), can = 0.9f * float(substepLimit);
    pace = way > can ? maxf(can / way, 0.25f) : 1.0f;
    stats.pace = pace;
    stats.work = now > 0 ? price(stages, bestSub) : 0;
}

void Environment::Data::runStage(int s, float dt, World* world) {
    auto t0 = Clock::now();
    switch (s) {
        case 0:
            makeAmbient();
            rebuildLists();
            stats.refused = 0;
            applySources(dt);
            rebuildLists();
            if (linksDirty) makeLinks();  // who is behind a wall need not wake up
            measureSpeed(dt);
            life(dt, world);
            if (world) bodiesToAir(*world, dt);
            if (linksDirty) makeLinks();
            if (swept * 6 / h * dt > 0.2f) measureSpeed(dt);  // the steps are planned for the wind there is now
            freeze();
            refreshRows();
            moveAir(dt);
            stats.msFlow = since(t0);
            break;
        case 1:
            refreshRows();
            solvePressure(dt);
            measureSpeed(dt);
            calmDown(dt);
            stats.msPressure = since(t0);
            break;
        case 2:
            refreshRows();
            carry(dt);
            stats.msTransport = since(t0);
            break;
        default:
            refreshRows();
            burn(dt);
            stats.msChemistry = since(t0);
            t0 = Clock::now();
            heatSolids(dt);
            warmBodies(dt, world);
            ++heatTurn;
            refreshRows();
            gatherEmitters();
            stats.msSolids = since(t0);
            break;
    }
}

void Environment::step(float dt, World* world) {
    Data& d = *d_;
    if (!(dt > 0) || !std::isfinite(dt)) return;
    dt = minf(dt, 0.1f);  // as the lake does: in a second hot air gets so fast that the steps planned for it are too long
    d.params = &params;
    d.events.clear();
    if (d.stage == 0) { d.tune(); d.rebuildLists(); d.plan(dt); d.tickDt = dt * float(d.stages) * d.pace; }
    ++d.calls;
    d.time += double(dt);
    auto t0 = Clock::now();
    d.wakes.swap(d.wakesNext);
    d.wakesNext.clear();
    d.readParams();
    if (world) { d.makeAmbient(); d.airToBodies(*world, dt); d.aeroParts(*world, dt); }
    d.moveBlasts(world, dt);
    const float msWorld = since(t0);
    const int per = 4 / d.stages;
    for (int k = 0; k < per; ++k) { d.rebuildLists(); d.runStage(d.stage * per + k, d.tickDt, world); }
    if (++d.stage >= d.stages) { d.stage = 0; ++d.ticks; d.clock += double(d.tickDt); }
    EnvStats& s = d.stats;
    s.msWorld = msWorld;
    s.msTotal = s.msFlow + s.msPressure + s.msTransport + s.msChemistry + s.msSolids + s.msWorld;
    s.bricks = int(d.active.size());
    s.solidBricks = int(d.solidList.size());
    s.maxSpeed = s.maxOverpressure = s.heatRelease = 0;
    s.maxTemperature = d.active.empty() ? d.ambientT : 0;
    for (int i : d.active) { const Brick& b = d.at(i); s.maxSpeed = maxf(s.maxSpeed, b.speed); s.maxOverpressure = maxf(s.maxOverpressure, b.peak); s.heatRelease += b.heat; s.maxTemperature = maxf(s.maxTemperature, b.hottest); }
}

// ---------------------------------------------------------------- things put in

void Environment::addHeat(const DVec3& p, float radius, double joules) { d_->params = &params; d_->addHeat(p, radius, joules, 2e7); }  // J/m^3: about 23000 K
void Environment::Data::addHeat(const DVec3& p, float radius, double joules, double most) {
    Data& d = *this;
    if (!std::isfinite(joules) || joules == 0) return;
    d.tune();
    std::vector<std::pair<int, int>> list;
    d.cellsIn(p, radius, true, [&](int b, int c) { if (d.airAt(b) || !d.openCell(d.at(b), c)) list.emplace_back(b, c); });
    if (list.empty()) return;
    const double each = joules / d.cellVolume() / double(list.size());
    for (auto [i, c] : list) {
        Brick& b = d.at(i);
        double got = each;
        if (d.openCell(b, c)) {
            float& e = d.cur(b, kE)[c];
            const float old = e;
            e = maxf(float(std::min(double(e) + each, std::max(double(old), most))), -2e5f);
            got = double(e) - double(old);
            d.derive(b, uint64_t(1) << (c >> 3), false);
        } else {
            Solid& s = d.solids[size_t(b.solid)];
            const Material& m = d.materials[s.mat[c]];
            got = each > 0 ? std::min(each, 1000 * most) : std::min(0.0, std::max(each, d.solidEnthalpy(m, 100) - std::min(s.H[c], s.skin[c])));  // not below 100 K
            s.H[c] += got;
            s.skin[c] += got;
            s.T[c] = d.coreTemperature(m, s.H[c], s.skin[c], m.skin);
            s.warm = true;
        }
        d.addedEnergy += got * d.cellVolume();
    }
}

bool Environment::addGas(const DVec3& p, float radius, const std::string& name, double moles, float temperature) {
    Data& d = *d_;
    d.params = &params;
    const int s = d.chem.findSubstance(name);
    int ch = -1;
    for (size_t c = 0; c < d.channels.size(); ++c) if (d.channels[c].substance == s && s >= 0) ch = int(c);
    if (ch < 0) return false;
    if (!(moles > 0) || !std::isfinite(moles) || !std::isfinite(temperature)) return false;
    d.tune();
    d.release(p, radius, ch, moles, clampf(temperature, 50, 4000));
    return true;
}

// Gas appears in the open cells around a point. Returns the moles that found a place.
double Environment::Data::release(const DVec3& p, float radius, int ch, double moles, float temperature) {
    std::vector<int>& list = scratch2;
    list.clear();
    cellsIn(p, radius, true, [&](int b, int c) { if (airAt(b) && openCell(at(b), c)) { list.push_back(b); list.push_back(c); } });
    if (list.empty()) return 0;
    const Channel& g = channels[size_t(ch)];
    double left = wholeQuanta(moles / cellVolume());
    const double total = left;
    const int n = int(list.size() / 2);
    for (int k = 0; k < n && left > 0; ++k) {
        Brick& b = at(list[size_t(2 * k)]);
        const int c = list[size_t(2 * k + 1)];
        addChannel(b, ch);
        // no gas is denser than a liquid
        const double part = wholeQuanta(std::min(left / double(n - k), 5e4 - double(cur(b, channelField(ch))[c])));
        if (!(part > 0)) continue;
        left -= part;
        b.fed = ticks + 1;
        b.present |= 1u << ch;
        b.strong |= 1u << ch;
        cur(b, channelField(ch))[c] += float(part);
        float& e = cur(b, kE)[c];
        const float old = e;
        e = float(double(e) + part * g.carried(double(temperature)));
        addedEnergy += (double(e) - double(old)) * cellVolume();
        b.rows |= uint64_t(1) << (c >> 3);
        derive(b, uint64_t(1) << (c >> 3), false);
    }
    ledgerIn(ch, total - left);
    return (total - left) * cellVolume();
}

void Environment::addWind(const DVec3& p, float radius, Vec3 v) {
    Data& d = *d_;
    d.params = &params;
    if (!finite(v)) return;
    d.tune();
    d.cellsIn(p, radius, true, [&](int i, int c) {
        if (!d.airAt(i)) return;
        Brick& b = d.at(i);
        for (int a = 0; a < 3; ++a) if (b.cur[kOpenX + a] < 0 || d.cur(b, kOpenX + a)[c] > 0) d.cur(b, kU + a)[c] += get(v, a);
    });
}

void Environment::ignite(const DVec3& p, float radius) {
    Data& d = *d_;
    d.params = &params;
    d.tune();
    d.cellsIn(p, radius, true, [&](int i, int c) {
        Brick& b = d.at(i);
        if (d.airAt(i) && d.openCell(b, c)) {
            if (b.cur[kFlame] < 0) b.cur[kFlame] = d.pool.take(0);
            d.cur(b, kFlame)[c] = 1;
        } else if (b.solid >= 0 && d.solids[size_t(b.solid)].mat[c]) {  // a match held against the surface
            Solid& s = d.solids[size_t(b.solid)];
            const Material& m = d.materials[s.mat[c]];
            const double H = d.solidEnthalpy(m, 620);  // wood lights at about this with a pilot flame
            if (m.reactions.empty() || m.vapour || s.skin[c] >= d.solidEnthalpy(m, 500)) return;
            d.addedEnergy += (H - s.skin[c]) * m.skin * d.cellVolume();
            s.H[c] += (H - s.skin[c]) * m.skin;
            s.skin[c] = H;
            s.T[c] = d.coreTemperature(m, s.H[c], H, m.skin);
            s.warm = true;
        }
    });
}

int Environment::addSource(const EnvSource& s) {
    Data& d = *d_;
    d.sources.emplace_back();
    d.sourceChannel.push_back(-2);
    d.sourceCarry.push_back(0);
    setSource(int(d.sources.size()) - 1, s);
    return int(d.sources.size()) - 1;
}
void Environment::setSource(int id, const EnvSource& s) {
    Data& d = *d_;
    if (id < 0 || id >= int(d.sources.size())) return;
    d.sources[size_t(id)] = s;
    EnvSource& t = d.sources[size_t(id)];
    if (!goodPoint(t.position)) t.position = {};
    t.radius = clampf(orElse(t.radius, 0), 0, 100);
    t.moles = maxf(0, orElse(t.moles, 0));
    t.heat = orElse(t.heat, 0);
    t.temperature = clampf(orElse(t.temperature, 293.15f), 50, 4000);
    t.windRate = maxf(0, orElse(t.windRate, 0));
    if (!finite(t.wind)) t.wind = {};
    int ch = -1;
    const int sub = s.gas.empty() ? -1 : d.chem.findSubstance(s.gas);
    for (size_t c = 0; c < d.channels.size(); ++c) if (sub >= 0 && d.channels[c].substance == sub) ch = int(c);
    d.sourceChannel[size_t(id)] = ch;
}
void Environment::removeSource(int id) {
    if (id >= 0 && id < int(d_->sources.size())) d_->sourceChannel[size_t(id)] = -2;
}

void Environment::Data::applySources(float dt) {
    for (size_t k = 0; k < sources.size(); ++k) {
        if (sourceChannel[k] == -2) continue;
        const EnvSource& s = sources[k];
        if (sourceChannel[k] >= 0 && s.moles > 0) {
            const double want = double(s.moles) * double(dt) + sourceCarry[k];
            const double given = release(s.position, s.radius, sourceChannel[k], want, s.temperature);
            sourceCarry[k] = std::fabs(want - given) < 1 ? want - given : 0;
        }
        if (s.heat != 0) {
            std::vector<int>& list = scratch2;
            list.clear();
            cellsIn(s.position, s.radius, true, [&](int b, int c) { if (airAt(b) && openCell(at(b), c)) { list.push_back(b); list.push_back(c); } });
            const double each = list.empty() ? 0 : double(s.heat) * double(dt) / cellVolume() / double(list.size() / 2);
            for (size_t i = 0; i < list.size(); i += 2) {
                Brick& b = at(list[i]);
                b.fed = ticks + 1;
                float& e = cur(b, kE)[list[i + 1]];
                const float old = e;
                e = maxf(float(std::min(double(e) + each, std::max(double(old), 2e7))), -2e5f);
                addedEnergy += (double(e) - double(old)) * cellVolume();
                b.rows |= uint64_t(1) << (list[i + 1] >> 3);
            }
        }
        if (s.windRate > 0) {
            const float share = s.windRate * dt / (1 + s.windRate * dt);
            cellsIn(s.position, s.radius, true, [&](int i, int c) {
                if (!airAt(i)) return;
                Brick& b = at(i);
                for (int a = 0; a < 3; ++a) { float& v = cur(b, kU + a)[c]; if (b.cur[kOpenX + a] < 0 || cur(b, kOpenX + a)[c] > 0) v += (get(s.wind, a) - v) * share; }
            });
        }
    }
}

void Environment::keepActive(const DVec3& lo, const DVec3& hi) {
    Data& d = *d_;
    d.params = &params;
    int64_t a[3], b[3];
    if (!d.locate(lo, a) || !d.locate(moved(hi, Vec3{-1e-4f * d.h, -1e-4f * d.h, -1e-4f * d.h}), b)) return;
    d.tune();
    d.keeps.emplace_back(lo, hi);
    for (int64_t z = a[2] >> 3; z <= b[2] >> 3; ++z)
        for (int64_t y = a[1] >> 3; y <= b[1] >> 3; ++y)
            for (int64_t x = a[0] >> 3; x <= b[0] >> 3; ++x) {
                if (!d.wakeAir(int(x), int(y), int(z), nullptr)) return;  // the budget is used up
                d.at(d.find(int(x), int(y), int(z))).keep = true;
            }
}

// ---------------------------------------------------------------- questions

AirSample Environment::Data::sample(const DVec3& p) const {
    AirSample s;
    int c = 0;
    const int i = findAir(p, c);
    if (i < 0) {
        s.velocity = freeWind(p);
        s.temperature = ambientT;
        s.density = ambientRho;
        s.oxygen = use.ambientOxygen;
        const int any = findAny(p, c);
        s.solid = any >= 0 && !openCell(at(any), c);
        return s;
    }
    const Brick& b = at(i);
    s.inGrid = true;
    s.solid = !openCell(b, c);
    if (s.solid) { s.temperature = solids[size_t(b.solid)].T[c]; return s; }
    const int x = c & 7, y = (c >> 3) & 7, z = c >> 6;
    const DVec3 o = centre(b, c);
    const float hh = 1.0f / h, fx = float(p.x - o.x) * hh + 0.5f, fy = float(p.y - o.y) * hh + 0.5f, fz = float(p.z - o.z) * hh + 0.5f;
    auto upper = [&](int f, int place, int step, int nb, int edge) {
        if (place < 7) return pool.at(b.cur[f])[c + step];
        return airAt(b.nb[nb]) ? pool.at(at(b.nb[nb]).cur[f])[c - 7 * step] : pool.at(b.cur[kEdge])[edge];
    };
    const float u0 = pool.at(b.cur[kU])[c], v0 = pool.at(b.cur[kV])[c], w0 = pool.at(b.cur[kW])[c];
    s.velocity = {u0 + (upper(kU, x, 1, 14, y + 8 * z) - u0) * fx, v0 + (upper(kV, y, 8, 16, 64 + x + 8 * z) - v0) * fy, w0 + (upper(kW, z, 64, 22, 128 + x + 8 * y) - w0) * fz};
    s.temperature = pool.at(b.cur[kT])[c];
    s.overpressure = pressureAt(i, c);
    float gas = 0;
    for (size_t k = 0; k < channels.size(); ++k)
        if (b.channels >> k & 1u) {
            const float n = pool.at(b.cur[channelField(int(k))])[c];
            s.density += n * channels[k].mass;
            gas += n * channels[k].gas;
            if (int(k) == cO2) s.oxygen = n;
            if (int(k) == cSoot) s.extinction = n * channels[k].mass * use.smokeExtinction;
        }
    s.oxygen = gas > 0 ? s.oxygen / gas : 0;
    if (b.cur[kHeat] >= 0) s.flame = pool.at(b.cur[kHeat])[c];
    return s;
}
AirSample Environment::at(const DVec3& p) const { d_->readParams(); d_->makeAmbient(); return goodPoint(p) ? d_->sample(p) : AirSample{}; }

float Environment::opticalDepth(const DVec3& from, const DVec3& to) const {
    const Data& d = *d_;
    int64_t a[3], b[3];
    if (d.cSoot < 0 || !d.locate(from, a) || !d.locate(to, b)) return 0;
    const Vec3 way = between(from, to);
    const float perMole = d.channels[size_t(d.cSoot)].mass * params.smokeExtinction;
    // from cell to cell, with the length in each
    const double hh = double(d.h), start[3] = {from.x, from.y, from.z}, dir[3] = {to.x - from.x, to.y - from.y, to.z - from.z};
    double sum = 0, t = 0;
    int last = -2;
    int64_t bx = 0, by = 0, bz = 0;
    for (int k = 0; k < 100000 && t < 1; ++k) {
        double next = 1;
        int axis = -1;
        for (int q = 0; q < 3; ++q) {
            if (dir[q] == 0) continue;
            const double at = (double(a[q] + (dir[q] > 0 ? 1 : 0)) * hh - start[q]) / dir[q];
            if (at < next) { next = at; axis = q; }
        }
        if (last == -2 || a[0] >> 3 != bx || a[1] >> 3 != by || a[2] >> 3 != bz) { bx = a[0] >> 3; by = a[1] >> 3; bz = a[2] >> 3; last = d.find(int(bx), int(by), int(bz)); }
        if (next > t && d.airAt(last) && (d.at(last).channels >> d.cSoot & 1u)) sum += double(d.pool.at(d.at(last).cur[channelField(d.cSoot)])[cellOf(int(a[0] & 7), int(a[1] & 7), int(a[2] & 7))]) * (next - t);
        if (axis < 0) break;
        t = maxd(t, next);
        a[axis] += dir[axis] > 0 ? 1 : -1;
    }
    return float(sum * double(length(way)) * double(perMole));
}

double Environment::moles(const std::string& name) const {
    const Data& d = *d_;
    const int s = d.chem.findSubstance(name);
    double n = 0;
    for (size_t k = 0; k < d.channels.size(); ++k)
        if (d.channels[k].substance == s && s >= 0)
            for (const Brick& b : d.bricks) if (b.air && (b.channels >> k & 1u)) for (int c = 0; c < kCells; ++c) n += double(d.pool.at(b.cur[channelField(int(k))])[c]);
    return n * d.cellVolume();
}
const chem::Chemistry& Environment::chemistry() const { return d_->chem; }

EnvTotals Environment::totals() const {
    const Data& d = *d_;
    const double V = d.cellVolume();
    EnvTotals t;
    std::vector<double> n(size_t(d.chem.substanceCount()), 0.0);  // mol/m^3 of a cell, exact sums
    std::vector<double> body(n.size(), 0.0);                       // mol
    double gas = 0, solid = 0, bodies = 0;
    for (const Brick& b : d.bricks) {
        if (!b.used) continue;
        if (b.air) {
            const float* E = d.pool.at(b.cur[kE]);
            for (int c = 0; c < kCells; ++c) gas += double(E[c]);
            for (size_t k = 0; k < d.channels.size(); ++k)
                if (b.channels >> k & 1u) {
                    double s = 0;
                    const float* f = d.pool.at(b.cur[channelField(int(k))]);
                    for (int c = 0; c < kCells; ++c) s += double(f[c]);
                    n[size_t(d.channels[k].substance)] += s;
                }
        }
        if (b.solid >= 0) {
            const Solid& s = d.solids[size_t(b.solid)];
            const int water = d.chem.findSubstance("water");
            for (int c = 0; c < kCells; ++c) {
                if (water >= 0) n[size_t(water)] += s.wet[c];
                if (!s.mat[c]) continue;
                solid += s.H[c];
                const Material& m = d.materials[s.mat[c]];
                for (size_t k = 0; k < m.parts.size(); ++k) n[size_t(m.parts[k])] += s.amount[k * kCells + size_t(c)];
            }
        }
    }
    for (const BodyHeat& b : d.bodyHeat) {
        if (b.body < 0) continue;
        bodies += b.H * double(b.volume);
        for (size_t k = 0; k < b.amount.size(); ++k) body[size_t(d.materials[b.mat].parts[k])] += b.amount[k] * double(b.volume);
    }
    for (size_t s = 0; s < n.size(); ++s) n[s] += d.ventedMoles[s] - d.addedMoles[s];
    t.atoms.assign(size_t(chem::elementCount()), 0.0);
    double chemical = 0;
    for (size_t s = 0; s < n.size(); ++s) {
        const chem::Substance& x = d.chem.substance(int(s));
        double u = x.hf;
        for (const Channel& c : d.channels) if (c.substance == int(s)) u = c.u0;
        const double m = n[s] * V + body[s];
        chemical += m * u;
        for (const auto& a : x.formula) t.atoms[size_t(a.first)] += m * a.second;
    }
    t.gasEnergy = gas * V;
    t.solidEnergy = solid * V + bodies;
    t.ventedEnergy = d.ventedEnergy;
    t.addedEnergy = d.addedEnergy;
    t.radiatedEnergy = d.radiatedEnergy;
    t.energy = chemical + t.gasEnergy + t.solidEnergy + d.ventedEnergy + d.radiatedEnergy - d.addedEnergy;
    return t;
}
const std::vector<EnvEvent>& Environment::events() const { return d_->events; }
const std::vector<EnvEmitter>& Environment::emitters() const { return d_->emitters; }
const EnvStats& Environment::stats() const { return d_->stats; }
int Environment::brickCount() const { int n = 0; for (const Brick& b : d_->bricks) n += b.air; return n; }
EnvBrickView Environment::brick(int index) const {
    d_->rebuildLists();
    EnvBrickView v;
    if (index < 0 || index >= int(d_->active.size())) return v;
    const Data& d = *d_;
    const Brick& b = d.at(d.active[size_t(index)]);
    v.origin = d.origin(b);
    v.temperature = d.pool.at(b.cur[kT]);
    if (d.cSoot >= 0 && (b.channels >> d.cSoot & 1u)) v.soot = d.pool.at(b.cur[channelField(d.cSoot)]);
    if (b.cur[kHeat] >= 0) v.heat = d.pool.at(b.cur[kHeat]);
    for (int c = 0; c < 3; ++c) v.velocity[c] = d.pool.at(b.cur[c]);
    return v;
}
size_t Environment::memoryBytes() const {
    const Data& d = *d_;
    size_t n = sizeof(Data) + d.pool.bytes() + d.bricks.capacity() * sizeof(Brick) + d.pressure.capacity() * sizeof(Pressure) + d.fineLinks.capacity() * sizeof(FineLinks) +
               d.solids.capacity() * sizeof(Solid) + d.table.capacity() * sizeof(Data::Slot);
    for (const Solid& s : d.solids) n += s.amount.capacity() * sizeof(double);
    for (const GasReaction& r : d.reactions) n += r.table.capacity() * sizeof(float);
    return n;
}
uint64_t Environment::stateHash() const {
    Data& d = *d_;
    d.rebuildLists();
    StateHash h;
    auto f64 = [&](double v) { uint64_t b; std::memcpy(&b, &v, 8); h.u64(b); };
    h.i32(int(d.active.size()));
    for (int i : d.active) {
        const Brick& b = d.at(i);
        h.i32(b.cx); h.i32(b.cy); h.i32(b.cz);
        h.u32(b.channels);
        for (int f = 0; f < kFields; ++f) {
            if (b.cur[f] < 0 || f == kG || f == kPE || f == kLift || (f >= kOpenX && f <= kOpenHi)) continue;
            const float* p = d.pool.at(b.cur[f]);
            for (int c = 0; c < kCells; ++c) h.f32(p[c] == 0 ? 0.0f : p[c]);
        }
        for (int c = 0; c < kCells; ++c) { const float p = d.pressureAt(i, c); h.f32(p == 0 ? 0.0f : p); }
    }
    for (int i : d.solidList) {
        const Solid& s = d.solids[size_t(d.at(i).solid)];
        h.i32(d.at(i).cx); h.i32(d.at(i).cy); h.i32(d.at(i).cz);
        for (int c = 0; c < kCells; ++c) { h.u8(s.mat[c]); if (s.mat[c]) { f64(s.H[c]); f64(s.skin[c]); } if (s.wet[c] > 0) f64(s.wet[c]); }
        for (double a : s.amount) f64(a);
    }
    for (const BodyHeat& b : d.bodyHeat) { h.i32(b.body); f64(b.H); f64(b.skin); for (double a : b.amount) f64(a); }
    for (double v : d.ventedMoles) f64(v);
    f64(d.ventedEnergy); f64(d.radiatedEnergy); f64(d.addedEnergy);
    for (const AeroPart& a : d.aero) if (a.kind) { h.u8(a.kind); h.i32(a.kind == 1 ? a.wing.body : a.chute.body); h.f32(a.wing.zeroLift); h.f32(a.open); }
    h.u64(d.calls);
    return h.value();
}

// ---------------------------------------------------------------- the object

Environment::Environment(const EnvParams& p, const chem::Chemistry& chemistry) : params(p), d_(std::make_unique<Data>()) {
    d_->params = &params;
    d_->chem = chemistry;
    d_->readParams();
    d_->setup(p);
    d_->makeAmbient();
    d_->tune();
}
Environment::~Environment() = default;
Environment::Environment(const Environment& o) : params(o.params), d_(std::make_unique<Data>(*o.d_)) { d_->params = &params; }
Environment& Environment::operator=(const Environment& o) {
    if (this != &o) { params = o.params; d_ = std::make_unique<Data>(*o.d_); d_->params = &params; }
    return *this;
}
Environment::Environment(Environment&& o) noexcept : params(o.params), d_(std::move(o.d_)) { if (d_) d_->params = &params; }
Environment& Environment::operator=(Environment&& o) noexcept {
    params = o.params;
    d_ = std::move(o.d_);
    if (d_) d_->params = &params;
    return *this;
}
void Environment::setJobs(Jobs* jobs) { d_->jobs = jobs; }

void Environment::Data::push(EnvEvent::Kind k, const DVec3& p, float strength, float energy, uint8_t material, int body) {
    if (events.size() >= 256) return;
    EnvEvent e;
    e.kind = k; e.position = p; e.strength = strength; e.energy = energy; e.material = material; e.body = body;
    events.push_back(e);
}

void Environment::registerProperties(PropertyRegistry& reg, const std::string& prefix) {
    using O = PropOrigin;
    auto number = [&](const char* name, float* f, const char* units, double lo, double hi, const char* text, O origin) { reg.addFloat(prefix + name, f, units, lo, hi, text, origin); };
    auto whole = [&](const char* name, int* f, double lo, double hi, const char* text) {
        Property p;
        p.path = prefix + name; p.type = PropType::Int; p.units = "1"; p.min = lo; p.max = hi; p.def = *f; p.description = text; p.origin = O::Tuned;
        p.get = [f] { return double(*f); };
        p.set = [f](double v) { *f = int(v); };
        reg.add(std::move(p));
    };
    auto flag = [&](const char* name, bool* f, const char* text) {
        Property p;
        p.path = prefix + name; p.type = PropType::Bool; p.units = "1"; p.min = 0; p.max = 1; p.def = *f ? 1 : 0; p.description = text;
        p.get = [f] { return *f ? 1.0 : 0.0; };
        p.set = [f](double v) { *f = v != 0; };
        reg.add(std::move(p));
    };
    number("quality", &params.quality, "1", 0, 1, "1 = everything, 0 = a weak phone", O::Tuned);
    whole("stepsPerTick", &params.stepsPerTick, 0, 4, "Steps over which the work of one tick is spread; 0 = by quality");
    whole("pressureCycles", &params.pressureCycles, 0, 50, "Multigrid cycles per tick; 0 = by quality");
    whole("maxSubsteps", &params.maxSubsteps, 0, 32, "Transport sub-steps for fast air; 0 = by quality");
    number("workPerStep", &params.workPerStep, "1", 0, 1e9, "Most work of one step, about microseconds on a 2 GHz core; 0 = 9000 * quality", O::Tuned);
    whole("maxBricks", &params.maxBricks, 1, 1e6, "Most bricks with moving air, about 30 KB each");
    number("ambientTemperature", &params.ambientTemperature, "K", 100, 1000, "Of ordinary air", O::Exact);
    number("ambientPressure", &params.ambientPressure, "Pa", 1000, 1e6, "Of ordinary air", O::Exact);
    number("ambientOxygen", &params.ambientOxygen, "1", 0, 1, "Share of the molecules", O::Measured);
    number("mixing", &params.mixing, "m^2/s", 0, 10, "Mixing by eddies smaller than a cell", O::Tuned);
    number("wind/x", &params.wind.x, "m/s", -200, 200, "Wind along X, 10 m above the ground", O::Exact);
    number("wind/y", &params.wind.y, "m/s", -200, 200, "Wind along Y", O::Exact);
    number("wind/z", &params.wind.z, "m/s", -200, 200, "Wind along Z", O::Exact);
    number("wind/gust", &params.gust, "1", 0, 2, "Strength of the gusts, share of the wind speed", O::Tuned);
    number("wind/gustLength", &params.gustLength, "m", 1, 1000, "Size of a gust", O::Tuned);
    number("wind/profile", &params.windProfile, "1", 0, 1, "Power law of the wind with height", O::Measured);
    number("wind/groundHeight", &params.groundHeight, "m", -1e6, 1e6, "Where the height counts from", O::Exact);
    number("wind/shelterLength", &params.shelterLength, "m", 0, 1000, "How far upwind obstacles are looked for", O::Tuned);
    flag("fire/kinetic", &params.kinetic, "EXPERIMENTAL: Arrhenius rates instead of the simplified flame");
    number("fire/criticalFlame", &params.criticalFlame, "K", 300, 4000, "A flame that cannot get this hot goes out", O::Measured);
    number("fire/radiantShare", &params.radiantShare, "1", 0, 0.9, "Share of the heat of a flame that leaves as radiation", O::Measured);
    number("smoke/extinction", &params.smokeExtinction, "m^2/kg", 0, 1e5, "Optical cross-section of soot (NIST SP 1018)", O::Measured);
    flag("bodies/push", &params.pushBodies, "Wind and pressure act on bodies");
    flag("bodies/dragAir", &params.bodiesDragAir, "Moving bodies carry the air of the grid along");
    number("bodies/drag", &params.bodyDrag, "1", 0, 10, "Forces of the air on bodies, times their own coefficients", O::Tuned);
    flag("solidsFromWorld", &params.solidsFromWorld, "Static bodies become walls of the grid");
    number("wake/temperature", &params.wakeTemperature, "K", 0.01, 1000, "Difference that wakes the next brick", O::Tuned);
    number("wake/speed", &params.wakeSpeed, "m/s", 0.01, 100, "Speed that wakes the next brick", O::Tuned);
    number("wake/calmTime", &params.calmTime, "s", 0, 1000, "Quiet time before a brick vanishes", O::Tuned);
    auto seen = [&](const char* name, PropType t, const char* units, const char* text, std::function<double()> g) { reg.addReadOnly(prefix + name, t, units, text, std::move(g)); };
    seen("stats/bricks", PropType::Int, "1", "Bricks with moving air", [this] { return double(stats().bricks); });
    seen("stats/reacting", PropType::Int, "1", "Cells that burn", [this] { return double(stats().reactingCells); });
    seen("stats/heatRelease", PropType::Float, "W", "Heat of all fires", [this] { return double(stats().heatRelease); });
    seen("stats/ms", PropType::Float, "ms", "Time of the last tick", [this] { return double(stats().msTotal); });
}

}  // namespace d3::phys::dim3
