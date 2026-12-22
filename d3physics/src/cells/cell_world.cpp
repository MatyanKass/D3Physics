#include "d3/physics/cells/cell_world.h"

#include <algorithm>
#include <cmath>
#include <cstring>

#include "d3/core/parallel.h"

#include "d3/core/hash.h"
#include "d3/core/simd.h"

namespace d3::phys::cells {

using namespace simd;

namespace {
inline bool isConductor(const CellMaterial& m) { return m.resistivity > 0 || m.terminal == m.terminal; }
inline bool isTerminal(const CellMaterial& m) { return m.terminal == m.terminal; }
}  // namespace

// The few numbers of a material that the phases read for every cell, packed: CellMaterial itself is
// half a kilobyte. Built anew at the start of each tick, since materials may change between ticks.
void CellWorld::refreshHot() {
    const size_t nm = mats_.size();
    std::vector<Hot>& now = hotNew_;
    now.resize(nm);
    for (size_t k = 0; k < nm; ++k) {
        const CellMaterial& m = mats_[k];
        Hot& h = now[k];
        h.density = m.density; h.cap = m.density * m.heatCapacity; h.conductivity = m.conductivity; h.porosity = m.porosity;
        h.hotAt = m.hotTo >= 0 ? m.hotAt : std::numeric_limits<float>::infinity();
        h.coldAt = m.coldTo >= 0 ? m.coldAt : -std::numeric_limits<float>::infinity();
        h.flow = m.flow;
        h.state = m.state;
        h.flags = uint8_t((isElectric(m) ? kElectric : 0) | (isMachine(m) ? kMachine : 0) | (m.logic || m.laser > 0 || m.battery != 0 ? kSignal : 0) |
                          (isConductor(m) ? kConducts : 0) | (m.wets ? kWets : 0) | (m.porosity > 0 ? kPorous : 0) | (m.burnTo >= 0 || m.life > 0 ? kBurns : 0));
        h.unused[0] = h.unused[1] = 0;
    }
    const bool same = hot_.size() == nm && std::memcmp(hot_.data(), now.data(), nm * sizeof(Hot)) == 0;
    if (same) return;
    hot_.swap(now);
    pairsFor_ = -1;                 // the table of conduct()
    electricListed_ = false;
    levelKnown_ = gasKnown_ = false;
}

// Rules in either order for a pair of materials, and materials that do nothing in matter().
void CellWorld::refreshRules() {
    const size_t nm = mats_.size();
    reacts_.assign(nm * nm, 0);
    for (size_t a = 0; a < nm; ++a) for (size_t b = 0; b < nm; ++b) reacts_[a * nm + b] = ruleOf_[a * nm + b] >= 0 || ruleOf_[b * nm + a] >= 0;
    ruled_.assign(nm, 0);
    for (size_t a = 0; a < nm; ++a) for (size_t b = 0; b < nm; ++b) ruled_[a] |= reacts_[a * nm + b];
    rulesKnown_ = true;
}

CellWorld::CellWorld(int width, int height) : w_(width), h_(height) {
    size_t n = size_t(width) * size_t(height);
    mat_.assign(n, 0);
    temp_.assign(n, params.ambient);
    amount_.assign(n, 1.0f);
    cur_.assign(n, 0.0f);
    scratch_.assign(n, 0.0f);
    acc_.assign(n, 0.0f);
    moist_.assign(n, 0.0f);
    aux_.assign(n, 0); carry_.assign(n, 0); carryTemp_.assign(n, 0.0f); carryAmt_.assign(n, 0.0f); carryDone_.assign(n, 0); carryVisit_.assign(n, 0);
    machinesDirty_ = true;
    motion_.assign(n * 2, 0); movedRows_.assign(size_t(height), 0);
    volt_.assign(n, 0.0);
    sig_.assign(n, 0); signalDirty_ = true;
    life_.assign(n, 0);
    stamp_.assign(n, 0);
    label_.assign(n, 0);
}

int CellWorld::addMaterial(const CellMaterial& m) {
    if (mats_.size() >= 255) return -1;
    mats_.push_back(m);
    size_t n = mats_.size();
    rulesKnown_ = false;
    ruleOf_.assign(n * n, -1);
    for (size_t r = 0; r < rules_.size(); ++r) {
        ruleOf_[size_t(rules_[r].a) * n + size_t(rules_[r].b)] = int(r);
    }
    return int(n) - 1;
}

int CellWorld::findMaterial(const std::string& name) const {
    for (size_t i = 0; i < mats_.size(); ++i)
        if (mats_[i].name == name) return int(i);
    return -1;
}

void CellWorld::addRule(const ContactRule& r) {
    const int n = int(mats_.size());
    if (r.a < 0 || r.b < 0 || r.a >= n || r.b >= n || r.outA >= n || r.outB >= n) return;  // unknown material: ignored
    rules_.push_back(r);
    rulesKnown_ = false;
    ruleOf_[size_t(r.a) * mats_.size() + size_t(r.b)] = int(rules_.size()) - 1;
}

void CellWorld::addStandardMaterials() {
    auto M = [&](const char* name, State s, float rho, float cp, float k, uint32_t color) {
        CellMaterial m;
        m.name = name; m.state = s; m.density = rho; m.heatCapacity = cp; m.conductivity = k; m.color = color;
        return m;
    };
    // Densities, heat capacities, conductivities, melting and boiling points and latent
    // heats are handbook values (rounded). Ignition temperatures, fire and smoke are tuned.
    CellMaterial air = M("air", State::Gas, 1.2f, 1005, 0.026f, 0xFF101418u); air.oxidizer = true;
    CellMaterial wall = M("wall", State::Solid, 2400, 880, 1.4f, 0xFF707070u);
    CellMaterial sand = M("sand", State::Powder, 1600, 830, 0.3f, 0xFFD8C080u);
    CellMaterial water = M("water", State::Liquid, 1000, 4186, 0.6f, 0xFF3060D0u);
    CellMaterial ice = M("ice", State::Solid, 917, 2100, 2.2f, 0xFFB0E0FFu);
    CellMaterial steam = M("steam", State::Gas, 0.6f, 2010, 0.025f, 0xFFC8D0E0u);
    CellMaterial oil = M("oil", State::Liquid, 900, 2000, 0.15f, 0xFF504020u);
    CellMaterial wood = M("wood", State::Solid, 600, 1700, 0.15f, 0xFF805020u);
    CellMaterial fire = M("fire", State::Gas, 0.3f, 1100, 50.0f, 0xFFFF8020u);
    CellMaterial smoke = M("smoke", State::Gas, 1.0f, 1000, 0.03f, 0xFF404040u);
    CellMaterial iron = M("iron", State::Solid, 7870, 450, 80.0f, 0xFFA0A0A8u);
    CellMaterial molten = M("molten iron", State::Liquid, 7000, 820, 40.0f, 0xFFFFB040u);
    CellMaterial copper = M("copper", State::Solid, 8960, 385, 400.0f, 0xFFD08040u);
    CellMaterial nichrome = M("nichrome", State::Solid, 8400, 450, 11.0f, 0xFF909090u);
    CellMaterial plus = M("battery+", State::Solid, 8000, 500, 50.0f, 0xFFE03030u);
    CellMaterial ground = M("battery-", State::Solid, 8000, 500, 50.0f, 0xFF3030E0u);
    CellMaterial hydrogen = M("hydrogen", State::Gas, 0.09f, 14300, 0.18f, 0xFF80FFFFu);
    CellMaterial oxygen = M("oxygen", State::Gas, 1.43f, 918, 0.026f, 0xFF80A0FFu); oxygen.oxidizer = true;
    int iAir = addMaterial(air), iWall = addMaterial(wall), iSand = addMaterial(sand), iWater = addMaterial(water), iIce = addMaterial(ice),
        iSteam = addMaterial(steam), iOil = addMaterial(oil), iWood = addMaterial(wood), iFire = addMaterial(fire), iSmoke = addMaterial(smoke),
        iIron = addMaterial(iron), iMolten = addMaterial(molten), iCopper = addMaterial(copper), iNichrome = addMaterial(nichrome),
        iPlus = addMaterial(plus), iGround = addMaterial(ground), iHydrogen = addMaterial(hydrogen), iOxygen = addMaterial(oxygen);
    (void)iWall; (void)iSand; (void)iCopper; (void)iGround; (void)iPlus; (void)iAir; (void)iOxygen;
    CellMaterial& w = mats_[size_t(iWater)];
    w.hotAt = 373.15f; w.hotTo = iSteam; w.latent = 2.26e6f; w.coldAt = 273.15f; w.coldTo = iIce; w.coldLatent = 3.34e5f;
    CellMaterial& ic = mats_[size_t(iIce)];
    ic.hotAt = 273.15f; ic.hotTo = iWater; ic.latent = 3.34e5f;
    CellMaterial& st = mats_[size_t(iSteam)];
    st.coldAt = 373.15f; st.coldTo = iWater; st.coldLatent = 2.26e6f; st.bornAmount = 4.0f;
    mats_[size_t(iOil)].igniteAt = 520.0f; mats_[size_t(iOil)].burnTo = iFire; mats_[size_t(iOil)].flammability = 160; mats_[size_t(iOil)].burnTicks = 3;
    mats_[size_t(iWood)].igniteAt = 573.0f; mats_[size_t(iWood)].burnTo = iFire; mats_[size_t(iWood)].flammability = 80; mats_[size_t(iWood)].burnTicks = 8;
    mats_[size_t(iHydrogen)].igniteAt = 858.0f; mats_[size_t(iHydrogen)].burnTo = iFire; mats_[size_t(iHydrogen)].flammability = 255;
    CellMaterial& f = mats_[size_t(iFire)];
    f.life = 120; f.decayTo = iSmoke; f.bornTemperature = 1300.0f; f.igniter = true;
    CellMaterial& fe = mats_[size_t(iIron)];
    fe.hotAt = 1811.0f; fe.hotTo = iMolten; fe.latent = 2.47e5f; fe.resistivity = 1.0e-7f;
    CellMaterial& mf = mats_[size_t(iMolten)];
    mf.coldAt = 1811.0f; mf.coldTo = iIron; mf.coldLatent = 2.47e5f; mf.resistivity = 1.4e-6f; mf.flow = 1;
    mats_[size_t(iCopper)].resistivity = 1.7e-8f;
    CellMaterial& ni = mats_[size_t(iNichrome)];
    ni.resistivity = 1.1e-6f; ni.hotAt = 1673.0f; ni.hotTo = iSmoke; ni.latent = 3.0e5f;  // burns out
    mats_[size_t(iPlus)].terminal = 12.0f; mats_[size_t(iPlus)].resistivity = 1e-8f;
    mats_[size_t(iGround)].terminal = 0.0f; mats_[size_t(iGround)].resistivity = 1e-8f;
    mats_[size_t(iOil)].flow = 2;
    // humidity (porosity: rounded handbook values; soaking speeds are tuned for play)
    mats_[size_t(iWater)].wets = true;
    mats_[size_t(iSand)].porosity = 0.35f;
    mats_[size_t(iWood)].porosity = 0.5f;
    CellMaterial earth = M("earth", State::Powder, 1300, 800, 0.5f, 0xFF6B4A2Fu);
    earth.porosity = 0.45f;
    addMaterial(earth);
    // rea-box plant. "uranium" is a light game uranium: 300 MW/m^3 of heat at factor 1 (fast for play), more
    // next to graphite and other uranium, less next to control rods pushed in.
    CellMaterial uranium = M("uranium", State::Solid, 19050, 116, 27.0f, 0xFF60C040u);
    uranium.fission = 6.0e8f;
    uranium.hotAt = 1405.0f; uranium.hotTo = -1;  // set below: melts to corium
    CellMaterial graphite = M("graphite", State::Solid, 2200, 710, 120.0f, 0xFF303034u); graphite.moderates = 0.25f;
    CellMaterial rod = M("control rod", State::Solid, 2500, 1000, 30.0f, 0xFF9AA4B0u); rod.absorbs = 1.0f; rod.channel = 0;
    CellMaterial sieve = M("sieve", State::Solid, 7800, 450, 40.0f, 0xFF8A8F96u); sieve.sieve = true;
    sieve.variants = {"liquids and powders", "liquids", "powders"};
    CellMaterial pump = M("pump", State::Solid, 7800, 450, 40.0f, 0xFF4A90C0u); pump.carrier = 1;
    CellMaterial conveyor = M("conveyor", State::Solid, 7800, 450, 40.0f, 0xFF8A7A50u); conveyor.carrier = 2;
    CellMaterial turbine = M("turbine", State::Solid, 7800, 450, 40.0f, 0xFFC0A040u); turbine.turbine = 0.35f;
    CellMaterial cooler = M("cooler", State::Solid, 2700, 900, 200.0f, 0xFF70C8E8u); cooler.holdAt = 290.0f;
    CellMaterial corium = M("corium", State::Liquid, 8000, 500, 5.0f, 0xFFFF6020u); corium.fission = 1.5e8f; corium.flow = 1;
    corium.explodeAt = 3000.0f;
    CellMaterial decay = M("decay", State::Gas, 0.1f, 1000, 0.02f, 0xFFFF2020u); decay.decay = true;
    uranium.radiates = 1.0f; corium.radiates = 2.0f; decay.radiates = 4.0f;
    graphite.shields = 0.25f; rod.shields = 0.8f;
    uranium.explodeAt = 3000.0f;
    rod.stopsDecay = true;
    const int iU = addMaterial(uranium);
    addMaterial(graphite); addMaterial(rod); addMaterial(sieve);
    addMaterial(pump); addMaterial(conveyor);
    addMaterial(turbine); addMaterial(cooler);
    const int iCorium = addMaterial(corium);
    addMaterial(decay);
    mats_[size_t(iWall)].stopsDecay = true;
    mats_[size_t(iWall)].shields = 0.5f;
    mats_[size_t(iWater)].shields = 0.35f; mats_[size_t(iIce)].shields = 0.35f;
    mats_[size_t(iIron)].shields = 0.6f;
    for (CellMaterial& m : mats_) if (m.state == State::Gas && !m.decay) m.shields = 0.02f;
    mats_[size_t(iU)].hotTo = iCorium; mats_[size_t(iU)].latent = 5.0e4f;
    mats_[size_t(iCorium)].coldAt = 1405.0f; mats_[size_t(iCorium)].coldTo = iU; mats_[size_t(iCorium)].coldLatent = 5.0e4f;

    // ---- more materials (handbook values rounded; burning and acid speeds tuned for play)
    auto pair = [&](CellMaterial solid, CellMaterial liquid, float at, float latent) {  // melts at `at`, freezes back
        const int a = addMaterial(solid), b = addMaterial(liquid);
        mats_[size_t(a)].hotAt = at; mats_[size_t(a)].hotTo = b; mats_[size_t(a)].latent = latent;
        mats_[size_t(b)].coldAt = at; mats_[size_t(b)].coldTo = a; mats_[size_t(b)].coldLatent = latent;
        return std::pair<int, int>(a, b);
    };
    auto burns = [&](int m, float at, int flammability, int uses) {
        CellMaterial& c = mats_[size_t(m)];
        c.igniteAt = at; c.burnTo = iFire; c.flammability = flammability; c.burnTicks = uses;
    };
    // stone and lava
    CellMaterial stone = M("stone", State::Solid, 2600, 790, 2.5f, 0xFF7A7A80u); stone.shields = 0.45f;
    CellMaterial lava = M("lava", State::Liquid, 2500, 1000, 1.5f, 0xFFFF5A10u); lava.flow = 1; lava.placeAt = 1600.0f;
    const auto [iStone, iLava] = pair(stone, lava, 1500.0f, 4.0e5f);
    // glass: sand melts into it
    CellMaterial glass = M("glass", State::Solid, 2500, 840, 1.0f, 0xFFB8E0E8u);
    CellMaterial mglass = M("molten glass", State::Liquid, 2400, 1000, 1.2f, 0xFFFFA040u); mglass.flow = 1; mglass.placeAt = 1900.0f;
    const auto [iGlass, iMGlass] = pair(glass, mglass, 1700.0f, 1.4e5f);
    mats_[size_t(iSand)].hotAt = 1973.0f; mats_[size_t(iSand)].hotTo = iMGlass; mats_[size_t(iSand)].latent = 1.4e5f;
    // diamond and the strong wall: nothing breaks them
    CellMaterial diamond = M("diamond", State::Solid, 3510, 510, 2000.0f, 0xFFC8F4FFu); diamond.indestructible = true; diamond.shields = 0.3f;
    CellMaterial strong = M("strong wall", State::Solid, 2400, 880, 0.5f, 0xFF4A4A50u); strong.indestructible = true; strong.stopsDecay = true; strong.shields = 0.9f;
    const int iDiamond = addMaterial(diamond), iStrong = addMaterial(strong);
    (void)iDiamond; (void)iStrong;
    // fuels
    CellMaterial coal = M("coal", State::Powder, 1350, 1260, 0.2f, 0xFF202022u); coal.porosity = 0.1f;
    const int iCoal = addMaterial(coal); burns(iCoal, 700.0f, 25, 60);
    CellMaterial petrol = M("petrol", State::Liquid, 740, 2220, 0.12f, 0xFFE8D060u); petrol.flow = 4;
    const int iPetrol = addMaterial(petrol); burns(iPetrol, 520.0f, 255, 2);
    CellMaterial crude = M("crude oil", State::Liquid, 870, 1900, 0.14f, 0xFF1A1410u); crude.flow = 1;
    const int iCrude = addMaterial(crude); burns(iCrude, 570.0f, 70, 6);
    CellMaterial methane = M("methane", State::Gas, 0.66f, 2220, 0.034f, 0xFF90C890u);
    const int iMethane = addMaterial(methane); burns(iMethane, 853.0f, 255, 1);
    CellMaterial paraffin = M("paraffin", State::Solid, 900, 2140, 0.25f, 0xFFF0EAD0u);
    CellMaterial lparaffin = M("liquid paraffin", State::Liquid, 780, 2900, 0.15f, 0xFFF8F0C0u); lparaffin.flow = 2; lparaffin.placeAt = 345.0f;
    const auto [iParaffin, iLParaffin] = pair(paraffin, lparaffin, 330.0f, 2.0e5f);
    burns(iParaffin, 470.0f, 40, 20); burns(iLParaffin, 470.0f, 60, 12);
    // cold ones: snow, liquid nitrogen
    CellMaterial snow = M("snow", State::Powder, 300, 2100, 0.1f, 0xFFF4F8FFu); snow.placeAt = 263.15f;
    const int iSnow = addMaterial(snow);
    mats_[size_t(iSnow)].hotAt = 273.15f; mats_[size_t(iSnow)].hotTo = iWater; mats_[size_t(iSnow)].latent = 3.34e5f;
    CellMaterial ln2 = M("liquid nitrogen", State::Liquid, 808, 2040, 0.14f, 0xFFC0E8FFu); ln2.placeAt = 70.0f; ln2.flow = 5;
    CellMaterial n2 = M("nitrogen", State::Gas, 1.25f, 1040, 0.026f, 0xFF9098C0u); n2.bornAmount = 4.0f;
    const int iLN2 = addMaterial(ln2), iN2 = addMaterial(n2);
    mats_[size_t(iLN2)].hotAt = 77.4f; mats_[size_t(iLN2)].hotTo = iN2; mats_[size_t(iLN2)].latent = 1.99e5f;
    mats_[size_t(iN2)].coldAt = 77.4f; mats_[size_t(iN2)].coldTo = iLN2; mats_[size_t(iN2)].coldLatent = 1.99e5f;
    // metals: gallium melts in a warm hand, aluminium
    CellMaterial ga = M("gallium", State::Solid, 5910, 370, 40.0f, 0xFFB8BCC4u); ga.resistivity = 2.7e-7f;
    CellMaterial lga = M("liquid gallium", State::Liquid, 6095, 400, 30.0f, 0xFFD0D4DCu); lga.resistivity = 2.6e-7f; lga.placeAt = 320.0f; lga.flow = 3;
    const auto [iGa, iLGa] = pair(ga, lga, 302.9f, 8.0e4f);
    CellMaterial al = M("aluminium", State::Solid, 2700, 900, 237.0f, 0xFFD0D4D8u); al.resistivity = 2.65e-8f; al.shields = 0.4f;
    CellMaterial mal = M("molten aluminium", State::Liquid, 2375, 1180, 90.0f, 0xFFFFC080u); mal.resistivity = 2.4e-7f; mal.placeAt = 1000.0f; mal.flow = 2;
    const auto [iAl, iMAl] = pair(al, mal, 933.0f, 3.97e5f);
    // acid eats most things: both cells turn to air and give off heat (glass, diamond, the strong wall, gold-like
    // metals it does not touch)
    CellMaterial acid = M("acid", State::Liquid, 1840, 1400, 0.5f, 0xFF60FF30u); acid.flow = 3;
    const int iAcid = addMaterial(acid);
    // one-cell battery (+ in front, - behind) and the electromagnet; the old two-cell poles stay for old saves
    CellMaterial bat = M("battery", State::Solid, 2000, 900, 1.0f, 0xFFE0C030u); bat.battery = 12.0f;
    addMaterial(bat);
    mats_[size_t(iPlus)].hidden = true; mats_[size_t(iGround)].hidden = true;
    CellMaterial em = M("electromagnet", State::Solid, 8000, 420, 50.0f, 0xFF8A3A2Au); em.resistivity = 2.0e-7f; em.magnet = 1.0f;
    em.hotAt = 1600.0f; em.hotTo = iSmoke; em.latent = 3.0e5f;  // the coil burns out
    addMaterial(em);
    mats_[size_t(iIron)].magnetic = true; mats_[size_t(iMolten)].magnetic = false;
    // signals: the light electrics (see CellMaterial::logic)
    {
        CellMaterial wire = M("wire", State::Solid, 3000, 600, 20.0f, 0xFF5A6A3Au); wire.logic = 1;
        CellMaterial bus = M("bus", State::Solid, 3000, 600, 20.0f, 0xFF3A4A6Au); bus.logic = 2;
        CellMaterial lamp = M("lamp", State::Solid, 2500, 840, 1.0f, 0xFF8A8060u); lamp.logic = 3;
        CellMaterial sw = M("switch", State::Solid, 3000, 600, 20.0f, 0xFF606870u); sw.logic = 4;
        CellMaterial gate = M("gate", State::Solid, 3000, 600, 20.0f, 0xFF3A5A4Au); gate.logic = 5; gate.directional = true;
        gate.variants = {"AND", "OR", "NOT", "XOR", "NAND", "NOR"};
        std::vector<std::string> ch;
        for (int k = 0; k < 16; ++k) ch.push_back(std::to_string(k));
        CellMaterial wr = M("bus writer", State::Solid, 3000, 600, 20.0f, 0xFF4A6A9Au); wr.logic = 6; wr.directional = true; wr.variants = ch;
        CellMaterial rd = M("bus reader", State::Solid, 3000, 600, 20.0f, 0xFF6A4A9Au); rd.logic = 7; rd.directional = true; rd.variants = ch;
        CellMaterial laser = M("laser", State::Solid, 4000, 500, 30.0f, 0xFF7A2A2Au); laser.laser = 2.0e5f; laser.directional = true;
        for (CellMaterial* m : {&wire, &bus, &lamp, &sw, &gate, &wr, &rd, &laser}) addMaterial(*m);
    }
    // realistic mode: copper melts, batteries overheat, containers burst, glass cracks
    {
        CellMaterial mcu = M("molten copper", State::Liquid, 8020, 530, 160.0f, 0xFFFF9050u); mcu.resistivity = 2.0e-7f; mcu.flow = 2; mcu.placeAt = 1400.0f;
        const int iMCu = addMaterial(mcu);
        mats_[size_t(iCopper)].hotAt = 1358.0f; mats_[size_t(iCopper)].hotTo = iMCu; mats_[size_t(iCopper)].latent = 2.05e5f;
        mats_[size_t(iMCu)].coldAt = 1358.0f; mats_[size_t(iMCu)].coldTo = iCopper; mats_[size_t(iMCu)].coldLatent = 2.05e5f;
        CellMaterial co2 = M("carbon dioxide", State::Gas, 1.98f, 840, 0.017f, 0xFF707A70u);
        CellMaterial fumes = M("toxic smoke", State::Gas, 1.6f, 1000, 0.03f, 0xFF8A9A40u); fumes.life = 900; fumes.decayTo = iAir;
        const int iCO2 = addMaterial(co2), iFumes = addMaterial(fumes);
        CellMaterial rubble = M("rubble", State::Powder, 1700, 840, 0.6f, 0xFF7A7068u);
        CellMaterial shards = M("glass shards", State::Powder, 1500, 840, 0.5f, 0xFFA8D0DCu);
        const int iRubble = addMaterial(rubble), iShards = addMaterial(shards);
        mats_[size_t(iShards)].hotAt = 1700.0f; mats_[size_t(iShards)].hotTo = iMGlass; mats_[size_t(iShards)].latent = 1.4e5f;
        auto holds = [&](int m, float atm, int to) { mats_[size_t(m)].strength = atm; mats_[size_t(m)].breaksTo = to; };
        holds(iGlass, 4.0f, iShards); holds(iWall, 15.0f, iRubble); holds(iStone, 20.0f, iRubble); holds(iWood, 6.0f, iAir);
        holds(iIron, 80.0f, iAir); holds(iCopper, 50.0f, iAir); holds(iAl, 40.0f, iAir); holds(iIce, 3.0f, iAir);
        mats_[size_t(iGlass)].shockAt = 250.0f;
        // the battery: 12 V, 2 milliohm inside; a big heat capacity stands for the whole cell pack (tuned: a thick short
        // circuit makes it burst in a few seconds, a heater wire warms it slowly)
        const int iBat = findMaterial("battery");
        CellMaterial& b = mats_[size_t(iBat)];
        b.internalR = 2.0e-3f; b.heatCapacity = 5.0e5f;
        b.burstAt = 420.0f; b.burstGas = iFumes; b.burstGas2 = iCO2; b.burstAmount = 6.0f; b.breaksTo = iFire;
        mats_[size_t(findMaterial("wire"))].hotAt = 1358.0f; mats_[size_t(findMaterial("wire"))].hotTo = iMCu; mats_[size_t(findMaterial("wire"))].latent = 2.05e5f;
    }
    // the tap
    CellMaterial tap = M("source", State::Solid, 7800, 450, 40.0f, 0xFF2A7AA0u); tap.source = true; tap.indestructible = true;
    addMaterial(tap);
    for (CellMaterial& m : mats_) if (m.state == State::Gas && !m.decay) m.shields = 0.02f;
    struct Eat { int m; int chance; };
    const Eat eats[] = {{iSand, 40}, {findMaterial("earth"), 40}, {iWood, 30}, {iIron, 8}, {iMolten, 20}, {iCopper, 6}, {iNichrome, 6},
                        {iStone, 10}, {iWall, 4}, {iCoal, 30}, {iParaffin, 30}, {iGa, 20}, {iLGa, 30}, {iAl, 25}, {iMAl, 30},
                        {iIce, 30}, {iSnow, 50}, {findMaterial("graphite"), 6}};
    for (const Eat& e : eats) {
        ContactRule r; r.a = iAcid; r.b = e.m; r.outA = iAir; r.outB = iAir; r.chance = e.chance; r.heat = 4.0e8f;  // about +60 K (acid and iron)
        addRule(r);
    }
    (void)iPetrol; (void)iCrude; (void)iMethane; (void)iLParaffin; (void)iLN2; (void)iN2; (void)iLava; (void)iGlass;
}

void CellWorld::setHumidity(int x, int y, float h) {
    if (!inside(x, y)) return;
    size_t i = idx(x, y);
    moist_[i] = mats_[mat_[i]].porosity > 0 ? std::clamp(h, 0.0f, 1.0f) : 0.0f;
    touch(i);  // moisture is not in the sleep snapshot
}

// Water soaks into porous cells (sand, earth, wood) and spreads between them; the water that
// goes into pores leaves the liquid cell, which turns to air once it has given all of it. Hot wet
// cells dry and pay the heat of evaporation. Wet powder holds together (see move), wet fuel does
// not catch fire (see matter). One pass in scan order, from the state at the start of the tick.
void CellWorld::soak() {
    const size_t nm = mats_.size();
    bool any = false;
    for (size_t m = 0; m < nm && !any; ++m) any = mats_[m].porosity > 0;
    if (!any) return;
    // scratch_ is zero here (every phase leaves it so): change of water volume per cell, m^3 water per m^3 cell
    const float rate = 0.02f;            // liquid into pores: share of the empty pores filled per tick (x4)
    const float drySpeed = 0.002f;       // per tick per 100 K above boiling, and in dry air at room temperature / 50
    porosityOf_.resize(nm); wetsOf_.resize(nm);
    for (size_t m = 0; m < nm; ++m) { porosityOf_[m] = mats_[m].porosity; wetsOf_[m] = mats_[m].wets; }
    const float* por = porosityOf_.data();
    const uint8_t* wet = wetsOf_.data();
    auto porous = [&](size_t i) { return por[mat_[i]]; };
    uint8_t kind[256] = {};  // 1 wets, 2 porous
    for (size_t m = 0; m < nm; ++m) kind[m] = uint8_t((wet[m] ? 1 : 0) | (por[m] > 0 ? 2 : 0));
    // A pair exchanges water only if one side is a wetting liquid or holds water: dry porous
    // cells next to dry porous cells or to anything else move nothing (d = 0 exactly).
    auto active = [&](size_t i) { return wet[mat_[i]] || moist_[i] != 0.0f; };
    // With sleep: only near tiles that changed or where water moved or dried last tick (see conduct).
    const size_t nt = size_t(tilesX_) * size_t(tilesY_);
    phaseMasks(soakHitPrev_);
    if (soakHit_.size() != nt) soakHit_.assign(nt, 0);
    const uint8_t* cmp = maskA_.data();
    const uint8_t* app = maskB_.data();
    const int tw = tilesX_;
    for (int y = 0; y < h_; ++y) {
        const int ty = y / kTile;
        for (int tx = 0; tx < tw; ++tx) {
            if (!cmp[size_t(ty * tw + tx)]) continue;
            for (int x = tx * kTile; x < std::min((tx + 1) * kTile, w_); ++x) {
                const size_t i = idx(x, y);
                const uint8_t own = kind[mat_[i]];
                if (own == 0) continue;
                if (own == 1 && !(x + 1 < w_ && (kind[mat_[i + 1]] & 2)) && !(y + 1 < h_ && (kind[mat_[i + size_t(w_)]] & 2))) continue;  // liquid by itself
                const float pi = porous(i);
                const bool wi = wet[mat_[i]] != 0;
                if (pi <= 0 && !wi) continue;
                if (!active(i) && !(x + 1 < w_ && active(i + 1)) && !(y + 1 < h_ && active(i + size_t(w_)))) continue;
                const int nx[2] = {x + 1, x}, ny[2] = {y, y + 1};
                for (int k = 0; k < 2; ++k) {
                    if (!inside(nx[k], ny[k])) continue;
                    const size_t j = idx(nx[k], ny[k]);
                    const float pj = porous(j);
                    const bool wj = wet[mat_[j]] != 0;
                    if (pi > 0 && pj > 0) {  // pores to pores: even out how full they are
                        const float d = 0.2f * (moist_[i] - moist_[j]) * std::min(pi, pj);  // <= 0.25: stable with 4 links
                        scratch_[i] -= d; scratch_[j] += d;
                    } else if (pi > 0 && wj) {  // liquid into pores
                        const float d = rate * 4.0f * (1.0f - moist_[i]) * pi;
                        scratch_[i] += d; scratch_[j] -= d;
                    } else if (pj > 0 && wi) {
                        const float d = rate * 4.0f * (1.0f - moist_[j]) * pj;
                        scratch_[j] += d; scratch_[i] -= d;
                    }
                }
            }
        }
    }
    const float boil = 373.15f, latent = 2.26e6f, rhoW = 1000.0f;
    for (int y = 0; y < h_; ++y) {
        const int ty = y / kTile;
        for (int tx = 0; tx < tw; ++tx) {
            if (!app[size_t(ty * tw + tx)]) continue;
            for (int x = tx * kTile; x < std::min((tx + 1) * kTile, w_); ++x) {
                const size_t i = idx(x, y);
                if ((x & 3) == 0 && x + 4 <= w_ && all((loadu(&scratch_[i]) == zero()) & (loadu(&moist_[i]) == zero()))) { x += 3; continue; }
                if (scratch_[i] == 0.0f && moist_[i] == 0.0f) continue;  // dry and nothing came in: nothing to do
                const float in = scratch_[i];
                scratch_[i] = 0.0f;
                const CellMaterial& m = mats_[mat_[i]];
                if (m.wets) {
                    if (in != 0) {
                        amount_[i] += in; touch(i); soakHit_[size_t(ty * tw + tx)] = 1;
                        if (amount_[i] <= 0) become(i, 0);
                    }
                    continue;
                }
                if (m.porosity <= 0) continue;
                float water = moist_[i] * m.porosity + in;  // m^3 of water per m^3 of cell
                // drying: fast above boiling, slowly at the surface otherwise
                float dry = 0;
                if (temp_[i] > boil) dry = drySpeed * (temp_[i] - boil) / 100.0f * m.porosity;
                else if (inside(x, y + 1) && mats_[mat_[idx(x, y + 1)]].state == State::Gas)
                    dry = drySpeed / 50.0f * std::max(temp_[i] - 273.15f, 0.0f) / 20.0f * m.porosity;
                dry = std::min(dry, std::max(water, 0.0f));
                if (dry > 0) {
                    water -= dry;
                    temp_[i] -= dry * rhoW * latent / cellHeat(mat_[i]);
                }
                const float before = moist_[i];
                moist_[i] = std::clamp(water / m.porosity, 0.0f, 1.0f);
                if (dry > 0 || moist_[i] != before) { touch(i); soakHit_[size_t(ty * tw + tx)] = 1; }
            }
        }
    }
}

uint32_t CellWorld::rnd(int x, int y, uint32_t salt) const {
    uint32_t h = uint32_t(x) * 0x9E3779B1u ^ uint32_t(y) * 0x85EBCA77u ^ uint32_t(tick_) * 0xC2B2AE3Du ^ (params.seed + salt) * 0x27D4EB2Fu;
    h ^= h >> 15; h *= 0x2C1B3C6Du; h ^= h >> 12; h *= 0x297A2D39u; h ^= h >> 15;
    return h;
}

void CellWorld::become(size_t i, int material) {
    const CellMaterial& oldM = mats_[mat_[i]];
    const CellMaterial& newM = mats_[size_t(material)];
    if (isElectric(oldM) || isElectric(newM)) circuitDirty_ = true;
    if (isMachine(oldM) || isMachine(newM)) machinesDirty_ = true;
    if (newM.state == State::Gas && oldM.state != State::Gas) amount_[i] = newM.bornAmount;
    if (newM.wets && !oldM.wets) amount_[i] = 1.0f;  // a fresh liquid cell holds one cell of water
    if (mat_[i] != uint8_t(material)) {
        dirty(i);
        const int y = int(i / size_t(w_)), x = int(i - size_t(y) * size_t(w_));
        if (x >= fx0_ && x <= fx1_ && y >= fy0_ && y <= fy1_) events_.push_back({x, y, int(mat_[i]), material});
    }
    mat_[i] = uint8_t(material);
    if (newM.porosity <= 0) moist_[i] = 0;
    if (newM.carrier == 0 && !newM.source) carry_[i] = 0;
    if (&oldM != &newM && (newM.carrier > 0 || newM.battery != 0)) aux_[i] = 1;  // a fresh one (from a tap): faces right
    else if (newM.carrier == 0 && !newM.decay && newM.variants.empty() && newM.battery == 0 && !newM.directional && newM.logic == 0) aux_[i] = 0;
    if (oldM.logic || newM.logic || oldM.laser > 0 || newM.laser > 0 || oldM.battery != 0 || newM.battery != 0) { signalDirty_ = true; sig_[i] = 0; }
    life_[i] = uint16_t(newM.life);
    acc_[i] = 0;
    if (temp_[i] < newM.bornTemperature) temp_[i] = newM.bornTemperature;
    touch(i);
}

void CellWorld::set(int x, int y, int material) {
    const float t = material >= 0 && size_t(material) < mats_.size() && mats_[size_t(material)].placeAt > 0 ? mats_[size_t(material)].placeAt : params.ambient;
    set(x, y, material, t);
}
void CellWorld::setSource(int x, int y, int material) {
    if (!inside(x, y) || !mats_[mat_[idx(x, y)]].source) return;
    carry_[idx(x, y)] = material < 0 ? 0 : uint8_t(material + 1);
    loadsSeen_ = true;
    touch(idx(x, y));
}
int CellWorld::sourceMaterial(int x, int y) const {
    if (!inside(x, y) || !mats_[mat_[idx(x, y)]].source) return -1;
    return int(carry_[idx(x, y)]) - 1;
}
void CellWorld::set(int x, int y, int material, float t) {
    if (!inside(x, y) || material < 0 || material >= int(mats_.size())) return;
    if (!(t > 0.1f)) t = 0.1f;  // above 0 K (and no NaN)
    size_t i = idx(x, y);
    if (isElectric(mats_[mat_[i]]) || isElectric(mats_[size_t(material)])) circuitDirty_ = true;
    if (isMachine(mats_[mat_[i]]) || isMachine(mats_[size_t(material)])) machinesDirty_ = true;
    if (mat_[i] != uint8_t(material)) dirty(i);
    mat_[i] = uint8_t(material);
    temp_[i] = std::max(t, mats_[size_t(material)].bornTemperature);
    touch(i);
    moist_[i] = 0;
    carry_[i] = 0;
    {
        const CellMaterial& nm = mats_[size_t(material)];
        const int v = nm.variants.empty() ? 0 : paintVariant_ % int(nm.variants.size());
        if (nm.directional) aux_[i] = uint8_t((v << 4) | (nm.laser > 0 ? 2 : 1));  // faces right (a laser counts 8 ways)
        else if (!nm.variants.empty()) aux_[i] = uint8_t(v);
        else if (nm.battery != 0) aux_[i] = 1;  // + on the right
        else if (nm.carrier > 0) aux_[i] = 1;   // a new carrier faces right, full speed
        else aux_[i] = 0;
        if (nm.logic || nm.laser > 0 || nm.battery != 0 || mats_[mat_[i]].logic || mats_[mat_[i]].laser > 0) signalDirty_ = true;
        sig_[i] = 0;
    }
    amount_[i] = 1.0f;
    life_[i] = uint16_t(mats_[size_t(material)].life);
    acc_[i] = 0;
}
void CellWorld::fill(int x0, int y0, int x1, int y1, int material) {
    for (int y = y0; y <= y1; ++y)
        for (int x = x0; x <= x1; ++x) set(x, y, material);
}

bool CellWorld::displaceUp(int x, int y) {
    if (!inside(x, y)) return false;
    const size_t i = idx(x, y);
    for (int yy = y + 1; yy < h_; ++yy) {
        const size_t j = idx(x, yy);
        if (!blocked_.empty() && blocked_[j]) continue;  // through the body itself
        const State s = mats_[mat_[j]].state;
        if (s == State::Gas) { swapCells(i, j); return true; }
        if (s == State::Solid) return false;  // a roof: no way up in this column
    }
    return false;
}

bool CellWorld::displaceAside(int x, int y) {
    if (!inside(x, y)) return false;
    const size_t i = idx(x, y);
    int best = -1, bestDist = 1 << 30;
    for (int dir = -1; dir <= 1; dir += 2) {  // left first: a fixed order
        int xx = x + dir;
        while (inside(xx, y) && !blocked_.empty() && blocked_[idx(xx, y)]) xx += dir;
        if (!inside(xx, y)) continue;
        for (int yy = y; yy < h_; ++yy) {
            const size_t j = idx(xx, yy);
            if (!blocked_.empty() && blocked_[j]) break;
            const State s = mats_[mat_[j]].state;
            if (s == State::Gas) {
                const int d = std::abs(xx - x) + (yy - y);
                if (d < bestDist) { bestDist = d; best = int(j); }
                break;
            }
            if (s == State::Solid || s == State::Powder) break;
        }
    }
    if (best < 0) return displaceUp(x, y);
    swapCells(i, size_t(best));
    return true;
}

float CellWorld::pressureAt(int x, int y) const {
    if (!inside(x, y)) return 0.0f;
    const CellMaterial& m = mats_[mat_[idx(x, y)]];
    if (m.state == State::Gas) return pressure(x, y);
    if (m.state == State::Solid) return 0.0f;
    // weight of the column of liquid and powder above, up to the first gas or solid
    double p = 0.0;
    int yy = y;
    for (; yy < h_; ++yy) {
        const CellMaterial& o = mats_[mat_[idx(x, yy)]];
        if (o.state == State::Gas || o.state == State::Solid) break;
        p += double(o.density) * 9.81 * double(params.cellSize);
    }
    const float top = yy < h_ && mats_[mat_[idx(x, yy)]].state == State::Gas ? pressure(x, yy) : 1.0f;
    return top + float(p / 101325.0);
}

// Radiation: two sweeps of "strongest neighbour times what passes this cell" (a chamfer
// transform: forward, then backward), with the sources added in. Deterministic and O(cells).
void CellWorld::radiate() {
    if (machinesDirty_) {  // the machines phase may be off: the list must still match the field
        machineCells_.clear();
        bool is[256] = {};
        for (size_t m = 0; m < mats_.size(); ++m) is[m] = isMachine(mats_[m]);
        for (size_t i = 0; i < mat_.size(); ++i)
            if (is[mat_[i]]) machineCells_.push_back(int(i));
        machinesDirty_ = false;
    }
    bool any = false;
    for (int ci : machineCells_) if (mats_[mat_[size_t(ci)]].radiates > 0) { any = true; break; }
    if (!any) { if (!rad_.empty()) rad_.clear(); return; }
    rad_.assign(mat_.size(), 0.0f);
    for (int ci : machineCells_) { const CellMaterial& m = mats_[mat_[size_t(ci)]]; if (m.radiates > 0) rad_[size_t(ci)] = m.radiates; }
    auto pass = [&](size_t i, size_t j, float fall) {  // j's light reaching i
        const float keep = (1.0f - mats_[mat_[i]].shields) * fall;
        const float v = rad_[j] * keep;
        if (v > rad_[i]) rad_[i] = v;
    };
    const float d1 = 0.92f, d2 = 0.89f;  // fading per straight / diagonal step
    for (int y = 0; y < h_; ++y)
        for (int x = 0; x < w_; ++x) {
            const size_t i = idx(x, y);
            if (x > 0) pass(i, i - 1, d1);
            if (y > 0) pass(i, i - size_t(w_), d1);
            if (x > 0 && y > 0) pass(i, i - size_t(w_) - 1, d2);
            if (x + 1 < w_ && y > 0) pass(i, i - size_t(w_) + 1, d2);
        }
    for (int y = h_ - 1; y >= 0; --y)
        for (int x = w_ - 1; x >= 0; --x) {
            const size_t i = idx(x, y);
            if (x + 1 < w_) pass(i, i + 1, d1);
            if (y + 1 < h_) pass(i, i + size_t(w_), d1);
            if (x + 1 < w_ && y + 1 < h_) pass(i, i + size_t(w_) + 1, d2);
            if (x > 0 && y + 1 < h_) pass(i, i + size_t(w_) - 1, d2);
        }
}

void CellWorld::setPressure(int x, int y, float atm) {
    if (!inside(x, y)) return;
    size_t i = idx(x, y);
    if (mats_[mat_[i]].state != State::Gas || atm < 0) return;
    amount_[i] = atm * params.ambient / temp_[i];
    if (!lookAt_.empty()) lookAt_[size_t((y / kTile) * tilesX_ + x / kTile)] = 1;
}

float CellWorld::pressure(int x, int y) const {
    size_t i = idx(x, y);
    return mats_[mat_[i]].state == State::Gas ? amount_[i] * temp_[i] / params.ambient : 0.0f;
}

void CellWorld::swapCells(size_t a, size_t b) {
    const int ya = int(a / size_t(w_)), xa = int(a - size_t(ya) * size_t(w_));
    const int yb = int(b / size_t(w_)), xb = int(b - size_t(yb) * size_t(w_));
    swapCells(a, xa, ya, b, xb, yb);
}

void CellWorld::swapCells(size_t a, int xa, int ya, size_t b, int xb, int yb) {
    uint8_t flags;
    if (inTick_) flags = hot_[mat_[a]].flags | hot_[mat_[b]].flags;
    else {  // between ticks a material may have been changed since the table was made
        flags = 0;
        for (size_t i : {a, b}) {
            const CellMaterial& m = mats_[mat_[i]];
            flags |= uint8_t((isElectric(m) ? kElectric : 0) | (isMachine(m) ? kMachine : 0) | (m.logic || m.laser > 0 || m.battery != 0 ? kSignal : 0));
        }
    }
    if (flags & kElectric) circuitDirty_ = true;
    if (flags & kMachine) machinesDirty_ = true;
    if (flags & kSignal) signalDirty_ = true;
    if (mat_[a] != mat_[b]) { dirty(xa, ya); dirty(xb, yb); }
    std::swap(mat_[a], mat_[b]);
    std::swap(temp_[a], temp_[b]);
    std::swap(amount_[a], amount_[b]);
    std::swap(life_[a], life_[b]);
    std::swap(acc_[a], acc_[b]);
    std::swap(moist_[a], moist_[b]);
    std::swap(aux_[a], aux_[b]);
    if (loadsSeen_) { std::swap(carry_[a], carry_[b]); std::swap(carryTemp_[a], carryTemp_[b]); std::swap(carryAmt_[a], carryAmt_[b]); }  // else all are zero
    if (signalsSeen_) std::swap(sig_[a], sig_[b]);
    if (inMove_) { wakeAround(xa, ya); wakeAround(xb, yb); }
    touch(xa, ya); touch(xb, yb);
    {   // what is now at a came from b and vice versa; moves in one tick add up
        int8_t* ma = &motion_[a * 2]; int8_t* mb = &motion_[b * 2];
        const int adx = mb[0] + (xb - xa), ady = mb[1] + (yb - ya), bdx = ma[0] + (xa - xb), bdy = ma[1] + (ya - yb);
        auto put = [](int8_t* m, int dx, int dy) {
            if (dx < -8 || dx > 8 || dy < -8 || dy > 8) { m[0] = 0; m[1] = 0; } else { m[0] = int8_t(dx); m[1] = int8_t(dy); }
        };
        put(ma, adx, ady); put(mb, bdx, bdy);
        movedRows_[size_t(ya)] = movedRows_[size_t(yb)] = 1;
    }
    stamp_[a] = stamp_[b] = uint32_t(tick_ + 1);
}

// ---------------------------------------------------------------- movement

// Which tiles move() must visit. A powder or liquid cell that could not move last tick, with
// the same cells around it, cannot move now (it tries every direction; the random number only
// picks which to try first); a gas cell's outcome is fixed by its neighbours except where it may
// mix with a different gas or slip under a ceiling at random (those tiles stay "restless").
// Comparing each tile with its state at the last tick tells what changed; changes reach at most
// `flow` (< 16) cells, so a changed tile wakes its 8 neighbours too.
void CellWorld::prepareSleep() {
    tilesX_ = (w_ + kTile - 1) / kTile; tilesY_ = (h_ + kTile - 1) / kTile;
    const size_t nt = size_t(tilesX_) * size_t(tilesY_), n = mat_.size();
    const bool fresh = snapMat_.size() != n || awake_.size() != nt;
    awake_.assign(nt, 1);
    if (!params.sleep) { restless_.assign(nt, 0); snapMat_.clear(); levelKnown_ = false; return; }  // the next tick with sleep starts fresh
    if (wakeAll_) { wakeAll_ = false; snapMat_.clear(); }
    if (moveSkipped_) {
        moveSkipped_ = false;
        restless_.assign(nt, 0);
        snapMat_.clear();  // take a new snapshot below
    }
    if (fresh || snapMat_.empty()) {
        snapMat_.assign(mat_.begin(), mat_.end()); snapTemp_.assign(temp_.begin(), temp_.end()); snapAmt_.assign(amount_.begin(), amount_.end());
        snapBlk_.assign(n, 0);
        restless_.assign(nt, 0);
        lookAt_.assign(nt, 0);
        levelKnown_ = false;
        blockedSeen_ = true;  // compare the mask with the snapshot's zeros next time
        return;  // all awake
    }
    changedTile_.assign(nt, 0);
    // every write to a cell marks its tile (touch(), setPressure()): the others are not compared
    const uint8_t* blk = blocked_.empty() ? nullptr : blocked_.data();
    const bool mask = blk || blockedSeen_;
    blockedSeen_ = blk != nullptr;
    const bool known = touchedNow_.size() == nt && lookAt_.size() == nt;
    auto written = [&](size_t t) { return !known || touchedNow_[t] || lookAt_[t]; };
    for (int y = 0; y < h_; ++y) {
        const size_t row = size_t(y) * size_t(w_);
        const int ty = y / kTile;
        for (int tx = 0; tx < tilesX_; ++tx) {
            const size_t a = row + size_t(tx * kTile), b = row + size_t(std::min((tx + 1) * kTile, w_));
            const bool look = written(size_t(ty * tilesX_ + tx));
            if (!look && !mask) continue;
            bool diff = look && (std::memcmp(&mat_[a], &snapMat_[a], b - a) != 0 || std::memcmp(&temp_[a], &snapTemp_[a], (b - a) * sizeof(float)) != 0 ||
                                 std::memcmp(&amount_[a], &snapAmt_[a], (b - a) * sizeof(float)) != 0);
            if (blk) diff = diff || std::memcmp(blk + a, &snapBlk_[a], b - a) != 0;
            else if (mask) for (size_t i = a; i < b && !diff; ++i) diff = snapBlk_[i] != 0;
            if (diff) {
                if (levelDirty_.size() == nt && !levelDirty_[size_t(ty * tilesX_ + tx)])
                    levelDirty_[size_t(ty * tilesX_ + tx)] = mask || std::memcmp(&mat_[a], &snapMat_[a], b - a) != 0;
                changedTile_[size_t(ty * tilesX_ + tx)] = 1;
                std::memcpy(&snapMat_[a], &mat_[a], b - a);
                std::memcpy(&snapTemp_[a], &temp_[a], (b - a) * sizeof(float));
                std::memcpy(&snapAmt_[a], &amount_[a], (b - a) * sizeof(float));
                if (blk) std::memcpy(&snapBlk_[a], blk + a, b - a); else std::memset(&snapBlk_[a], 0, b - a);
            }
        }
    }
    lookAt_.assign(nt, 0);
    for (int ty = 0; ty < tilesY_; ++ty)
        for (int tx = 0; tx < tilesX_; ++tx) {
            bool on = restless_[size_t(ty * tilesX_ + tx)] != 0;
            const bool wrote = touchedNow_.size() == nt;  // writes of the last tick (moisture, temperature...)
            for (int b = std::max(ty - 1, 0); b <= std::min(ty + 1, tilesY_ - 1) && !on; ++b)
                for (int a = std::max(tx - 1, 0); a <= std::min(tx + 1, tilesX_ - 1) && !on; ++a)
                    on = changedTile_[size_t(b * tilesX_ + a)] != 0 || (wrote && touchedNow_[size_t(b * tilesX_ + a)] != 0);
            awake_[size_t(ty * tilesX_ + tx)] = on;
        }
    // restless_ is cleared by the gas pass when it runs (with gasEvery > 1 it keeps the last pass's tiles)
}

int CellWorld::awakeTiles() const {
    int n = 0;
    for (uint8_t a : awake_) n += a;
    return n;
}

void CellWorld::move() {
    const uint32_t now = uint32_t(tick_ + 1);
    const bool flip = (tick_ & 1) != 0;
    if (awake_.size() != size_t(tilesX_) * size_t(tilesY_) || tilesX_ == 0) prepareSleep();  // move() called on its own
    if (hot_.size() != mats_.size()) refreshHot();
    inMove_ = params.sleep;
    const Hot* hot = hot_.data();
    const uint8_t* mat = mat_.data();
    const uint32_t* stamp = stamp_.data();
    const size_t W = size_t(w_);
    const int tw = tilesX_;
    const uint8_t* blk = blocked_.empty() ? nullptr : blocked_.data();
    // Runs one(x) for every cell of row y in this tick's direction, skipping tiles that sleep when the
    // scan enters them (a tile woken by a write to its left is still met, one passed already is not).
    // idle(x) may say that none of the eight cells from x on can do anything as the field stands now.
    auto scan = [&](int y, auto&& idle, auto&& one) {
        const size_t tiles = size_t(y / kTile) * size_t(tw);
        for (int k = 0; k < tw; ++k) {
            const int tx = flip ? tw - 1 - k : k;
            if (!awake_[tiles + size_t(tx)]) continue;
            const int x0 = tx * kTile, x1 = std::min(x0 + kTile, w_);
            for (int g = 0; g < kTile; g += 8) {
                const int a = flip ? x0 + 8 - g : x0 + g, b = std::min(a + 8, x1);
                if (a >= b || (a > 0 && a + 8 < w_ && idle(a))) continue;
                if (flip) for (int x = b - 1; x >= a; --x) one(x); else for (int x = a; x < b; ++x) one(x);
            }
        }
    };
    auto eight = [](const uint8_t* p) { uint64_t v; std::memcpy(&v, p, 8); return v; };
    // can the cell at i (powder or liquid) take the place of the cell at j?
    auto yields = [&](size_t i, size_t j) {
        const Hot& b = hot[mat[j]];
        if (b.state != State::Gas && !(b.state == State::Liquid && b.density < hot[mat[i]].density)) return false;
        return stamp[j] != now && !(blk && blk[j]);
    };
    for (int y = 0; y < h_; ++y)
        scan(y, [&](int x) {  // eight cells of one material that does not move, or shut in by itself on all sides
            const uint8_t* p = mat + size_t(y) * W + size_t(x);
            const uint64_t all = uint64_t(p[0]) * 0x0101010101010101ull;
            if (eight(p) != all) return false;
            const Hot& m = hot[p[0]];
            if (m.state == State::Gas || m.state == State::Solid) return true;
            if (p[-1] != p[0] || p[8] != p[0] || (y > 0 && eight(p - W) != all)) return false;
            if (m.state == State::Powder || y + 1 >= h_) return true;
            const float *t = temp_.data() + size_t(y) * W + size_t(x), *u = t + W;
            const F4 two = splat(2.0f);
            return !any((loadu(t) > loadu(u) + two) | (loadu(t + 4) > loadu(u + 4) + two));  // no convection
        }, [&](int x) {
            const size_t i = size_t(y) * W + size_t(x);
            const Hot& m = hot[mat[i]];
            if (m.state != State::Powder && m.state != State::Liquid) return;
            if (stamp[i] == now || (blk && blk[i])) return;
            if (y > 0 && yields(i, i - W)) { swapCells(i, x, y, i - W, x, y - 1); return; }
            // sides: dir[0] is tried first; the coin is only tossed when it decides something
            const bool leftFree = x > 0 && yields(i, i - 1), rightFree = x + 1 < w_ && yields(i, i + 1);
            int coin = 0;
            auto first = [&](bool left, bool right) {
                if (left != right) return right ? 1 : -1;
                if (coin == 0) coin = (rnd(x, y, 1) & 1) ? 1 : -1;
                return coin;
            };
            if (y > 0 && (leftFree || rightFree) && !(m.state == State::Powder && moist_[i] > 0.3f)) {  // wet sand holds its shape
                // slide diagonally only past a free corner, so piles keep their slope
                const bool l = leftFree && yields(i, i - W - 1), r = rightFree && yields(i, i - W + 1);
                if (l || r) { const int nx = x + first(l, r); swapCells(i, x, y, size_t(y - 1) * W + size_t(nx), nx, y - 1); return; }
            }
            if (m.state != State::Liquid) return;
            // convection: warm liquid rises through colder liquid of its own kind (it is lighter)
            if (y + 1 < h_) {
                const size_t up = i + W;
                if (mat[up] == mat[i] && stamp[up] != now && !(blk && blk[up]) && temp_[i] > temp_[up] + 2.0f) { swapCells(i, x, y, up, x, y + 1); return; }
            }
            if ((!leftFree && !rightFree) || m.flow < 1) return;
            const int dir = first(leftFree, rightFree);
            int best = x;
            for (int s = 1; s <= m.flow; ++s) {
                const int nx = x + dir * s;
                if (nx < 0 || nx >= w_ || !yields(i, idx(nx, y))) break;
                best = nx;
                if (y > 0 && yields(i, idx(nx, y - 1))) break;  // an edge: stop above the drop
            }
            swapCells(i, x, y, idx(best, y), best, y);
        });
    // gases: lighter rises through heavier; different gases mix sideways now and then
    if (params.gasEvery > 1 && (tick_ % params.gasEvery) != 0) { inMove_ = false; return; }
    if (restless_.size() == size_t(tilesX_) * size_t(tilesY_)) std::fill(restless_.begin(), restless_.end(), uint8_t(0));
    const float amb = params.ambient;
    for (int y = h_ - 2; y >= 0; --y)
        scan(y, [&](int x) {  // eight cells of one gas with the same gas beside and above, none of them clearly lighter
            const size_t i = size_t(y) * W + size_t(x);
            const uint8_t* p = mat + i;
            const uint64_t all = uint64_t(p[0]) * 0x0101010101010101ull;
            if (eight(p) != all) return false;
            const Hot& m = hot[p[0]];
            if (m.state != State::Gas) return true;
            if (p[-1] != p[0] || p[8] != p[0] || eight(p + W) != all) return false;
            const float *a = &amount_[i], *t = &temp_[i], *au = a + W, *tu = t + W;
            const F4 rho = splat(m.density), am = splat(amb), more = splat(1.02f);
            for (int k = 0; k < 8; k += 4) {
                const F4 mine = rho * loadu(a + k) * am / loadu(t + k), theirs = rho * loadu(au + k) * am / loadu(tu + k);
                if (any(mine * more < theirs)) return false;
            }
            return true;
        }, [&](int x) {
            const size_t i = size_t(y) * W + size_t(x), up = i + W;
            const Hot& m = hot[mat[i]];
            if (m.state != State::Gas) return;
            const Hot& u = hot[mat[up]];
            const bool sameUp = mat[up] == mat[i];
            const bool plain = (x == 0 || mat[i - 1] == mat[i]) && (x + 1 >= w_ || mat[i + 1] == mat[i]);
            if (sameUp && plain && amount_[up] == amount_[i] && temp_[up] == temp_[i]) return;  // the same gas in the same state all around
            if (blk && (blk[i] || blk[up])) return;
            // a bubble rises through liquid, even one that was just pushed aside by the
            // liquid (liquid falling into gas is not enough: a tall thin film of air gets
            // refilled from the sides before the liquid above can drop into it)
            if (u.state == State::Liquid && stamp[up] != now) { swapCells(i, x, y, up, x, y + 1); return; }
            if (stamp[i] == now) return;
            if (u.state == State::Gas && stamp[up] != now && !(sameUp && amount_[up] == amount_[i] && temp_[up] == temp_[i])) {
                const float mine = m.density * amount_[i] * amb / temp_[i], theirs = u.density * amount_[up] * amb / temp_[up];
                if (mine * 1.02f < theirs) { swapCells(i, x, y, up, x, y + 1); return; }
            }
            if (plain) return;
            // the rest needs a liquid beside a covered cell or a different gas beside
            const bool covered = u.state != State::Gas && u.state != State::Liquid;
            bool possible = false;
            for (int sx = x - 1; sx <= x + 1 && !possible; sx += 2) {
                if (sx < 0 || sx >= w_) continue;
                const size_t s = idx(sx, y);
                const State st = hot[mat[s]].state;
                possible = (covered && st == State::Liquid) || (st == State::Gas && mat[s] != mat[i]);
            }
            if (!possible) return;
            restless_[size_t((y / kTile) * tw + x / kTile)] = 1;  // may act at random later: keep visiting
            const uint32_t r = rnd(x, y, 2);
            // a bubble under a ceiling slides sideways through the liquid until it finds a way up;
            // without this an air pocket under a divider cuts a U-tube in two for ever
            if (covered) {
                const int bx = x + ((r & 16) ? 1 : -1);
                if (bx >= 0 && bx < w_) {
                    const size_t side = idx(bx, y);
                    if (stamp[side] != now && !(blk && blk[side]) && hot[mat[side]].state == State::Liquid) { swapCells(i, x, y, side, bx, y); return; }
                }
            }
            if ((r & 7) != 0) return;
            const int nx = x + ((r & 8) ? 1 : -1);
            if (nx < 0 || nx >= w_) return;
            const size_t side = idx(nx, y);
            if (stamp[side] != now && !(blk && blk[side]) && hot[mat[side]].state == State::Gas && mat[side] != mat[i]) swapCells(i, x, y, side, nx, y);
        });
    inMove_ = false;
}

// Communicating vessels. A cell automaton has no pressure inside a liquid, so water would
// never rise in the second arm of a U-tube. For every connected body of one liquid the
// highest surface cells are moved onto the lowest surface cells until the surfaces are
// within one cell of each other (at most levelMoves cells per body per tick).
//
// A body is remembered with the tiles it lies in and touches: as long as nothing changed in them it
// has the same cells and the same surface, and it had nothing to move, so it is not looked at again.
// The order is that of a plain scan: a body is met at its lowest, then leftmost cell, and what an
// earlier body moved is seen by the later ones (dropBodies).
void CellWorld::levelLiquids() {
    if (params.levelMoves <= 0) return;
    const size_t nt = size_t(tilesX_) * size_t(tilesY_), W = size_t(w_);
    if (!levelKnown_ || levelDirty_.size() != nt || levelMovesUsed_ != params.levelMoves || touchedNow_.size() != nt || refs_.size() > 8 * nt + 65536) {
        if (labelBase_ + uint32_t(bodies_.size()) > 0xF0000000u) { std::fill(label_.begin(), label_.end(), 0u); labelBase_ = 1; bodies_.clear(); }
        labelBase_ += uint32_t(bodies_.size());  // no old label is valid any more
        bodies_.clear(); refs_.clear();
        tileRefs_.assign(nt, -1); levelScan_.assign(nt, 1); tileSeen_.assign(nt, 0);
        levelMovesUsed_ = params.levelMoves;
    } else {
        levelScan_.assign(nt, 0);
        for (size_t t = 0; t < nt; ++t) if (levelDirty_[t] | touchedNow_[t]) dropBodies(int(t), -1);
    }
    const Hot* hot = hot_.data();
    auto labelled = [&](size_t j) { const uint32_t l = label_[j]; return l >= labelBase_ && l - labelBase_ < bodies_.size() && bodies_[l - labelBase_].valid; };
    bool liquids[256] = {};
    for (size_t m = 0; m < hot_.size(); ++m) liquids[m] = hot[m].state == State::Liquid;
    for (int y0 = 0; y0 < h_; ++y0)
        for (int tx = 0; tx < tilesX_; ++tx) {
            const size_t tile = size_t((y0 / kTile) * tilesX_ + tx);
            if (!levelScan_[tile]) continue;
            const int xEnd = std::min((tx + 1) * kTile, w_);
            for (int x0 = tx * kTile; x0 < xEnd; ++x0) {
                const size_t s = idx(x0, y0);
                if (!liquids[mat_[s]] || labelled(s)) continue;
                const uint8_t liquid = mat_[s];
                const float rho = hot[liquid].density;
                // free surface: gas above, or a lighter liquid floating on top (oil on water)
                auto lighter = [&](size_t j) { const Hot& o = hot[mat_[j]]; return o.state == State::Gas || (o.state == State::Liquid && o.density < rho); };
                const int body = int(bodies_.size());
                const uint32_t name = labelBase_ + uint32_t(body);
                bodies_.push_back({int(s), -1, true});
                tops_.clear(); runs_.clear();
                auto grow = [&](int x, int y) {  // the whole run of the liquid in row y around x
                    const uint8_t* m = &mat_[size_t(y) * W];
                    uint32_t* l = &label_[size_t(y) * W];
                    auto mine = [&](int k) { return m[k] == liquid && l[k] != name && !labelled(size_t(y) * W + size_t(k)); };
                    int a = x, b = x + 1;
                    while (a > 0 && mine(a - 1)) --a;
                    while (b < w_ && mine(b)) ++b;
                    std::fill(l + a, l + b, name);
                    runs_.push_back({y, a, b});
                    if (y + 1 < h_) for (int k = a; k < b; ++k) if (m[size_t(k) + W] != liquid && lighter(size_t(y + 1) * W + size_t(k))) tops_.emplace_back(y, k);
                    for (int ty = std::max(y - 1, 0) / kTile; ty <= std::min(y + 1, h_ - 1) / kTile; ++ty)
                        for (int k = std::max(a - 1, 0) / kTile; k <= std::min(b, w_ - 1) / kTile; ++k) {
                            const size_t t = size_t(ty * tilesX_ + k);
                            if (tileSeen_[t] == name) continue;
                            tileSeen_[t] = name;
                            refs_.push_back({body, int(t), tileRefs_[t], bodies_[size_t(body)].firstRef});
                            tileRefs_[t] = bodies_[size_t(body)].firstRef = int(refs_.size()) - 1;
                        }
                    return b;
                };
                grow(x0, y0);
                for (size_t q = 0; q < runs_.size(); ++q) {
                    const Run r = runs_[q];
                    for (int y : {r.y - 1, r.y + 1}) {
                        if (y < 0 || y >= h_) continue;
                        const uint8_t* m = &mat_[size_t(y) * W];
                        const uint32_t* l = &label_[size_t(y) * W];
                        for (int x = r.a; x < r.b; ++x)
                            if (m[x] == liquid && l[x] != name && !labelled(size_t(y) * W + size_t(x))) x = grow(x, y);
                    }
                }
                if (tops_.size() < 2) continue;
                std::sort(tops_.begin(), tops_.end());
                size_t lo = 0, hi = tops_.size() - 1;
                for (int moved = 0; moved < params.levelMoves && lo < hi; ++moved, ++lo, --hi) {
                    if (tops_[hi].first <= tops_[lo].first + 1) break;
                    const int xa = tops_[hi].second, ya = tops_[hi].first, xb = tops_[lo].second, yb = tops_[lo].first + 1;
                    const size_t from = idx(xa, ya), to = idx(xb, yb);
                    if (!lighter(to) || mat_[from] != liquid || (!blocked_.empty() && blocked_[to])) continue;
                    swapCells(from, xa, ya, to, xb, yb);
                    dropBodies((ya / kTile) * tilesX_ + xa / kTile, int(s));
                    dropBodies((yb / kTile) * tilesX_ + xb / kTile, int(s));
                }
            }
        }
    levelKnown_ = params.sleep;
    levelDirty_.assign(touchedNow_.begin(), touchedNow_.end());  // written this tick: the snapshot cannot tell when
    levelDirty_.resize(nt, 1);
}

// The tile changed: forget the bodies in it that the scan has not met yet (first cell after `after`)
// and look for liquid in all their tiles.
void CellWorld::dropBodies(int tile, int after) {
    levelScan_[size_t(tile)] = 1;
    int* link = &tileRefs_[size_t(tile)];
    while (*link >= 0) {
        const Ref r = refs_[size_t(*link)];
        Body& b = bodies_[size_t(r.body)];
        if (b.valid && b.seed <= after) { link = &refs_[size_t(*link)].nextInTile; continue; }
        if (b.valid) {
            b.valid = false;
            for (int k = b.firstRef; k >= 0; k = refs_[size_t(k)].nextOfBody) levelScan_[size_t(refs_[size_t(k)].tile)] = 1;
        }
        *link = r.nextInTile;
    }
}

// ---------------------------------------------------------------- pressure, heat

namespace {
template <class S>
S join(S p, S q) { return p.a >= p.b ? q : q.a >= q.b ? p : S{std::min(p.a, q.a), std::max(p.b, q.b)}; }
}  // namespace

void CellWorld::flowPressure() {
    // Pressure flows between neighbouring gas cells. Per pass: the flow over every horizontal
    // link (H) and every upward link (V) is computed from the old amounts, then each cell takes
    // ((0 + from below) + from the left) - to the right - upwards: the order in which a plain scan
    // over the cells adds them up, so the result is the same bit for bit as that scan. Links between
    // equal pressures or with a non-gas end carry +0 or -0, which changes no sum (s + -0 == s, and
    // +0 + -0 == +0). Rows whose links were all balanced, with balanced neighbours, stay balanced and are
    // not visited; in the others only the part near a flow or a change is (need_). Both steps run in
    // bands of rows.
    const float k = std::min(params.pressureFlow, 0.25f);
    const size_t n = mat_.size();
    const size_t W = size_t(w_);
    // With sleep: only rows of tiles near a change or where gas flowed last tick start live
    // (elsewhere every link is balanced, see conduct); rows join as the flow spreads, at most
    // one row per pass, so only rows within `passes` of a live row are prepared.
    const size_t nt = size_t(tilesX_) * size_t(tilesY_);
    phaseMasks(presHitPrev_);
    if (presHit_.size() != nt) presHit_.assign(nt, 0);
    rowLive_.assign(size_t(h_), 0);
    for (int y = 0; y < h_; ++y) {
        const uint8_t* m = &maskA_[size_t((y / kTile) * tilesX_)];
        for (int tx = 0; tx < tilesX_ && !rowLive_[size_t(y)]; ++tx) rowLive_[size_t(y)] = m[tx];
    }
    rowHit_.assign(size_t(h_), 0);
    const int threads = params.threads <= 0 ? hardwareThreads() : params.threads;
    const int bands = std::max(1, std::min(threads, h_ / 16));
    auto cut = [&](int bi) { return std::min(bi * tilesY_ / bands * kTile, h_); };  // between tiles: a tile's marks have one writer
    // need_: the part of each row whose links may be out of balance (all others carry exactly 0). It
    // grows with the tiles near a change and with every cell whose gas changed.
    if (need_.size() != size_t(h_) || !params.sleep || !gasKnown_) need_.assign(size_t(h_), Span{0, w_});
    was_.assign(size_t(h_), Span{0, 0});      // where H and V hold values
    hitSpan_.assign(size_t(h_), Span{0, 0});  // links that carried gas in this pass
    if (gas_.size() != n) { gas_.resize(n); gasKnown_ = false; }
    if (vflow_.size() != n) vflow_.assign(n, 0.0f);  // zero outside a call, like scratch_
    zeroRow_.assign(W + 4, 0.0f);
    bool isGas[256] = {};
    for (size_t m = 0; m < hot_.size(); ++m) isGas[m] = hot_[m].state == State::Gas;
    for (int y = 0; y < h_; ++y) {
        const uint8_t* m = &maskA_[size_t((y / kTile) * tilesX_)];
        Span& need = need_[size_t(y)];
        for (int tx = 0; tx < tilesX_; ++tx) {
            if (!m[tx] && gasKnown_) continue;  // no material changed here
            const int x0 = tx * kTile, x1 = std::min(x0 + kTile, w_);
            for (size_t i = size_t(y) * W + size_t(x0); i < size_t(y) * W + size_t(x1); ++i) gas_[i] = isGas[mat_[i]];
            if (m[tx]) need = join(need, {x0, x1});
        }
    }
    gasKnown_ = params.sleep;
    float* H = scratch_.data();
    float* V = vflow_.data();
    const float* A = amount_.data();
    const float* T = temp_.data();
    const uint8_t* G = gas_.data();
    auto four = [](const uint8_t* p) { uint32_t v; std::memcpy(&v, p, 4); return v; };
    auto links = [&](int bi) {
        const int y0 = cut(bi), y1 = cut(bi + 1);
        const F4 kk = splat(k), o = zero();
        for (int y = y0; y < y1; ++y) {
            const size_t row = size_t(y) * W;
            float* h = H + row;
            float* v = V + row;
            Span now = need_[size_t(y)];
            if (!rowLive_[size_t(y)]) now = {0, 0};
            else if (now.a < now.b) { now.a &= ~3; now.b = std::min((now.b + 3) & ~3, w_); }
            const Span old = was_[size_t(y)];  // clear what the last pass left outside the new part
            for (int side = 0; side < 2; ++side) {
                const int a = side ? std::max(old.a, now.b) : old.a, b = side ? old.b : std::min(old.b, now.a < now.b ? now.a : old.b);
                if (a < b) { std::fill(h + a, h + b, 0.0f); std::fill(v + a, v + b, 0.0f); }
            }
            was_[size_t(y)] = now;
            Span hit{w_, 0};
            const float* a = A + row; const float* t = T + row; const uint8_t* g = G + row;
            const bool top = y + 1 >= h_;
            const float* au = a + W; const float* tu = t + W; const uint8_t* gu = g + W;
            for (int x = now.a; x < now.b; x += 4) {
                if (x + 4 < w_ && !top) {
                    const uint32_t mid = four(g + x), right = four(g + x + 1), up = four(gu + x);
                    if (mid == 0) { storeu(h + x, o); storeu(v + x, o); continue; }
                    if ((mid & right & up) == 0x01010101u) {
                        const F4 tm = loadu(t + x), pm = loadu(a + x) * tm;
                        const F4 tr = loadu(t + x + 1), pr = loadu(a + x + 1) * tr;
                        const F4 tt = loadu(tu + x), pt = loadu(au + x) * tt;
                        const bool level = all(pm == pr), flat = all(pm == pt);
                        storeu(h + x, level ? o : kk * (pm - pr) / (tm + tr));  // temperatures are > 0: finite
                        storeu(v + x, flat ? o : kk * (pm - pt) / (tm + tt));
                        if (!level || !flat) { hit.a = std::min(hit.a, x); hit.b = x + 4; }
                        continue;
                    }
                }
                for (int c = x; c < std::min(x + 4, w_); ++c) {
                    const float pa = a[c] * t[c];
                    h[c] = v[c] = 0;
                    if (!g[c]) continue;
                    if (c + 1 < w_ && g[c + 1]) {
                        const float pb = a[c + 1] * t[c + 1];
                        if (pa != pb) { h[c] = k * (pa - pb) / (t[c] + t[c + 1]); hit.a = std::min(hit.a, c); hit.b = c + 1; }
                    }
                    if (!top && gu[c]) {
                        const float pb = au[c] * tu[c];
                        if (pa != pb) { v[c] = k * (pa - pb) / (t[c] + tu[c]); hit.a = std::min(hit.a, c); hit.b = c + 1; }
                    }
                }
            }
            if (rowLive_[size_t(y)]) need_[size_t(y)] = hit.a < hit.b ? hit : Span{0, 0};
            hitSpan_[size_t(y)] = hit.a < hit.b ? hit : Span{0, 0};
            rowHit_[size_t(y)] = hit.a < hit.b;
        }
    };
    // the cells of row y that the links of this pass may change
    auto changed = [&](int y) {
        const Span own = hitSpan_[size_t(y)];
        Span c = own.a < own.b ? Span{own.a, std::min(own.b + 1, w_)} : Span{0, 0};
        return y > 0 ? join(c, hitSpan_[size_t(y - 1)]) : c;
    };
    auto apply = [&](int bi) {
        const int y0 = cut(bi), y1 = cut(bi + 1);
        const F4 o = zero();
        for (int y = y0; y < y1; ++y) {
            const Span c = changed(y);
            if (c.a >= c.b) continue;
            const size_t row = size_t(y) * W;
            float* am = amount_.data() + row;
            const float* h = H + row;
            const float* v = V + row;
            // y = 0 has no link from below: a row of zeros takes its place (0 + 0 == the 0 we start from)
            const float* vb = y > 0 ? V + row - W : zeroRow_.data();
            const int ty = y / kTile;
            for (int tx = c.a / kTile; tx * kTile < c.b; ++tx) {
                const int x1 = std::min({(tx + 1) * kTile, c.b, w_});
                int nz = 0, x = std::max(tx * kTile, c.a);
                auto one = [&](int i) {
                    float s = 0.0f;
                    s += vb[i];
                    if (i > 0) s += h[i - 1];
                    s -= h[i];
                    s -= v[i];
                    am[i] += s;
                    nz |= int(s != 0.0f);  // -0 counts as no change: x + -0 == x
                };
                if (x == 0) one(x++);
                for (; x + 4 <= x1; x += 4) {
                    const F4 s = o + loadu(vb + x) + loadu(h + x - 1) - loadu(h + x) - loadu(v + x);
                    storeu(am + x, loadu(am + x) + s);
                    nz |= int(!all(s == o));
                }
                for (; x < x1; ++x) one(x);
                // the tiles whose gas changed: woken for the next phases and the next tick
                if (nz && !touchedNow_.empty()) { touchedNow_[size_t(ty * tilesX_ + tx)] = 1; presHit_[size_t(ty * tilesX_ + tx)] = 1; }
            }
        }
    };
    for (int pass = 0; pass < params.pressurePasses; ++pass) {
        parallelFor(bands, threads, links);
        bool any = false;
        for (int y = 0; y < h_; ++y) any = any || rowHit_[size_t(y)];
        if (!any) break;
        parallelFor(bands, threads, apply);
        for (int y = 0; y < h_; ++y) {  // links that touch a changed cell
            const Span c = changed(y);
            if (c.a >= c.b) continue;
            need_[size_t(y)] = join(need_[size_t(y)], {std::max(c.a - 1, 0), c.b});
            if (y > 0) need_[size_t(y - 1)] = join(need_[size_t(y - 1)], c);
        }
        for (int y = 0; y < h_; ++y)
            rowLive_[size_t(y)] = rowHit_[size_t(y)] || (y > 0 && rowHit_[size_t(y - 1)]) || (y + 1 < h_ && rowHit_[size_t(y + 1)]);
    }
    for (int y = 0; y < h_; ++y) {  // leave H (scratch_) and V zero for the next user
        const Span c = was_[size_t(y)];
        if (c.a >= c.b) continue;
        std::fill(H + size_t(y) * W + size_t(c.a), H + size_t(y) * W + size_t(c.b), 0.0f);
        std::fill(V + size_t(y) * W + size_t(c.a), V + size_t(y) * W + size_t(c.b), 0.0f);
    }
}

void CellWorld::phaseMasks(const std::vector<uint8_t>& hitPrev) {
    const size_t nt = size_t(tilesX_) * size_t(tilesY_);
    if (params.sleep && changedTile_.size() == nt && hitPrev.size() == nt && touchedNow_.size() == nt && touchedPrev_.size() == nt) {
        std::vector<uint8_t>& raw = maskB_;
        raw.assign(nt, 0);
        for (size_t t = 0; t < nt; ++t) raw[t] = changedTile_[t] | touchedPrev_[t] | touchedNow_[t] | hitPrev[t];
        dilate(raw, maskA_);
        dilate(maskA_, maskB_);
    } else {
        maskA_.assign(nt, 1); maskB_.assign(nt, 1);
    }
}

void CellWorld::dilate(const std::vector<uint8_t>& in, std::vector<uint8_t>& out) const {
    out.assign(in.size(), 0);
    for (int ty = 0; ty < tilesY_; ++ty)
        for (int tx = 0; tx < tilesX_; ++tx) {
            if (!in[size_t(ty * tilesX_ + tx)]) continue;
            for (int b = std::max(ty - 1, 0); b <= std::min(ty + 1, tilesY_ - 1); ++b)
                for (int a = std::max(tx - 1, 0); a <= std::min(tx + 1, tilesX_ - 1); ++a) out[size_t(b * tilesX_ + a)] = 1;
        }
}

// Heat flows over every link between neighbours from the old temperatures. With sleep on, a
// tile is visited only near a tile that changed (material or temperature, since the last tick's
// start or during this tick or the last one) or that had heat flowing last tick: elsewhere every
// link carries exactly 0 and adds nothing, so the sums - built in the order of a full scan -
// are the same bit for bit.
void CellWorld::conduct() {
    if (hot_.size() != mats_.size()) refreshHot();
    const float base = params.dt * heatStep_ * params.heatSpeed / (params.cellSize * params.cellSize);
    // J/(m^3 * K) that one link moves, for each pair of materials
    const size_t nm = hot_.size();
    if (pairsFor_ != base || pairs_.size() != nm * nm) {
        pairs_.resize(nm * nm);
        for (size_t a = 0; a < nm; ++a)
            for (size_t b = 0; b < nm; ++b) {
                const float ka = hot_[a].conductivity, kb = hot_[b].conductivity, ks = ka + kb;
                float f = ks > 0 ? base * 2.0f * ka * kb / ks : 0.0f;  // harmonic mean: the worse conductor decides
                f = std::min(f, 0.2f * std::min(hot_[a].cap, hot_[b].cap));  // stability of the explicit step
                pairs_[a * nm + b] = ks > 0 ? f : 0.0f;
            }
        pairsFor_ = base;
    }
    const float* pairs = pairs_.data();
    const uint8_t* mat = mat_.data();
    const float* temp = temp_.data();
    // J/m^3 moved from b to a over one link
    auto flow = [&](size_t a, size_t b) {
        const float dT = temp[b] - temp[a];
        return dT == 0 ? 0.0f : pairs[size_t(mat[a]) * nm + mat[b]] * dT;
    };
    const size_t nt = size_t(tilesX_) * size_t(tilesY_);
    // compute: tiles whose cells own a link that may carry heat; apply: where sums may be non-zero
    phaseMasks(heatHitPrev_);
    if (heatHit_.size() != nt) heatHit_.assign(nt, 0);
    const uint8_t* cmp = maskA_.data();
    const uint8_t* app = maskB_.data();
    uint8_t* hit = heatHit_.data();
    const int threads = params.threads <= 0 ? hardwareThreads() : params.threads;
    // bands of whole tile rows, so that a band marks only its own tiles
    const int bands = std::max(1, std::min(threads, tilesY_));
    const int tw = tilesX_;
    auto rows = [&](int bi, int& y0, int& y1) { y0 = std::min(h_, (bi * tilesY_ / bands) * kTile); y1 = std::min(h_, ((bi + 1) * tilesY_ / bands) * kTile); };
    auto band = [&](int bi) {
        int y0, y1; rows(bi, y0, y1);
        if (y0 > 0) {  // links from the row below the band into its first row (the cell up here takes its half)
            const size_t below = size_t(y0 - 1) * size_t(w_), row = size_t(y0) * size_t(w_);
            const int tyb = (y0 - 1) / kTile, ty = y0 / kTile;
            for (int tx = 0; tx < tw; ++tx) {
                if (!cmp[size_t(tyb * tw + tx)]) continue;
                for (int x = tx * kTile; x < std::min((tx + 1) * kTile, w_); ++x) {
                    float e = flow(below + size_t(x), row + size_t(x));
                    if (e != 0.0f) { scratch_[row + size_t(x)] -= e; hit[size_t(ty * tw + tx)] = 1; }
                }
            }
        }
        for (int y = y0; y < y1; ++y) {
            const size_t row = size_t(y) * size_t(w_);
            const bool shared = y + 1 == y1;
            const int ty = y / kTile;
            for (int tx = 0; tx < tw; ++tx) {
                if (!cmp[size_t(ty * tw + tx)]) continue;
                uint8_t any = 0;
                const int x0 = tx * kTile, x1 = std::min(x0 + kTile, w_);
                // Whole tiles inside the field: four links at a time. A cell gets, in the order of the plain
                // scan, its link to the left, to the right and upwards; adding a flow of 0 changes nothing.
                if (x1 < w_ && x1 - x0 == kTile && y + 1 < h_) {
                    const size_t W = size_t(w_);
                    const float *t = temp + row, *tu = t + W;
                    const uint8_t *m = mat + row, *mu = m + W;
                    float *e = &scratch_[row], *eu = e + W;
                    // the left tile adds its last link itself, unless it sleeps or this is the wall
                    float before = 0;
                    if (tx > 0 && cmp[size_t(ty * tw + tx - 1)]) before = flow(row + size_t(x0) - 1, row + size_t(x0));
                    for (int x = x0; x < x1; x += 4) {
                        const F4 c = loadu(t + x), dr = loadu(t + x + 1) - c, du = loadu(tu + x) - c;
                        if (before == 0 && all((dr == zero()) & (du == zero()))) continue;
                        const size_t o0 = size_t(m[x]) * nm, o1 = size_t(m[x + 1]) * nm, o2 = size_t(m[x + 2]) * nm, o3 = size_t(m[x + 3]) * nm;
                        const F4 er = simd::set(pairs[o0 + m[x + 1]], pairs[o1 + m[x + 2]], pairs[o2 + m[x + 3]], pairs[o3 + m[x + 4]]) * dr;
                        const F4 ev = simd::set(pairs[o0 + mu[x]], pairs[o1 + mu[x + 1]], pairs[o2 + mu[x + 2]], pairs[o3 + mu[x + 3]]) * du;
                        alignas(16) float r[4];
                        store(r, er);
                        storeu(e + x, loadu(e + x) - simd::set(before, r[0], r[1], r[2]) + er + ev);
                        before = r[3];
                        if (!shared) storeu(eu + x, loadu(eu + x) - ev);
                        any |= uint8_t(!all((er == zero()) & (ev == zero())));
                    }
                    if (before != 0 && !cmp[size_t(ty * tw + tx + 1)]) e[x1] -= before;
                } else for (int x = x0; x < x1; ++x) {
                    const size_t a = row + size_t(x);
                    if (x == x0 && tx > 0 && cmp[size_t(ty * tw + tx - 1)] && y + 1 < h_) {  // the four-wide tile on the left leaves its last link to us
                        const float b = flow(a - 1, a);
                        if (b != 0.0f) scratch_[a] -= b;
                    }
                    if (x + 1 < w_) { float e = flow(a, a + 1); if (e != 0.0f) { scratch_[a] += e; scratch_[a + 1] -= e; any = 1; } }
                    if (y + 1 < h_) { float e = flow(a, a + size_t(w_)); if (e != 0.0f) { scratch_[a] += e; if (!shared) scratch_[a + size_t(w_)] -= e; any = 1; } }
                }
                if (any) {  // the link may reach the next tile to the right or above: mark those of this band too
                    hit[size_t(ty * tw + tx)] = 1;
                    if (tx + 1 < tw) hit[size_t(ty * tw + tx + 1)] = 1;
                    if (!shared && (y + 1) / kTile != ty && (y + 1) < h_) hit[size_t((ty + 1) * tw + tx)] = 1;
                }
            }
        }
    };
    parallelFor(bands, threads, band);
    parallelFor(bands, threads, [&](int bi) {
        int y0, y1; rows(bi, y0, y1);
        for (int y = y0; y < y1; ++y) {
            const int ty = y / kTile;
            const size_t row = size_t(y) * size_t(w_);
            for (int tx = 0; tx < tw; ++tx) {
                if (!app[size_t(ty * tw + tx)]) continue;
                const size_t end = row + size_t(std::min((tx + 1) * kTile, w_));
                for (size_t i = row + size_t(tx * kTile); i < end; ++i)
                    if (i + 4 <= end && all(loadu(&scratch_[i]) == zero())) i += 3;
                    else if (scratch_[i] != 0) {
                        temp_[i] += scratch_[i] / hot_[mat_[i]].cap;
                        scratch_[i] = 0.0f;
                        touchedNow_.empty() ? void() : void(touchedNow_[size_t(ty * tw + tx)] = 1);
                    }
            }
        }
    });
}

// ---------------------------------------------------------------- machines

// ---- decay: directions 0..7 from up clockwise (8 ways); aux_ bits 0-2 direction, 4-6 generation
namespace {
const int kD8x[8] = {0, 1, 1, 1, 0, -1, -1, -1}, kD8y[8] = {1, 1, 0, -1, -1, -1, 0, 1};
int decayLife(int gen) { int l = 45; for (int g = 0; g < gen; ++g) l = l * 6 / 10; return std::max(l, 3); }
}  // namespace

// A cell of fuel bursts: it and the cells around it (all but walls, rods and carriers) become decay
// of generation 0 flying outwards; fuel next to it is brought to its bursting point.
void CellWorld::burst(size_t i) {
    const int dc = findMaterial("decay");
    if (dc < 0) return;
    const int y = int(i / size_t(w_)), x = int(i - size_t(y) * size_t(w_));
    const uint32_t now = uint32_t(tick_ + 1);
    for (int d = 0; d < 8; ++d) {
        const int nx = x + kD8x[d], ny = y + kD8y[d];
        if (!inside(nx, ny) || decayCount_ >= kMaxDecay) continue;
        const size_t j = idx(nx, ny);
        const CellMaterial& o = mats_[mat_[j]];
        if (o.decay || o.stopsDecay || o.indestructible || o.carrier > 0) continue;
        if (o.explodeAt > 0) { temp_[j] = std::max(temp_[j], o.explodeAt); touch(j); continue; }  // bursts next tick
        become(j, dc);
        aux_[j] = uint8_t(d);
        life_[j] = uint16_t(decayLife(0));
        temp_[j] = 2000.0f;
        carryDone_[j] = now;  // flies from the next tick
        ++decayCount_;
    }
    become(i, dc);
    aux_[i] = uint8_t(rnd(x, y, 31) & 7);
    life_[i] = uint16_t(decayLife(0));
    temp_[i] = 2000.0f;
    carryDone_[i] = now;
    touch(i);
}

void CellWorld::decays() {
    const uint32_t now = uint32_t(tick_ + 1);
    const int air = 0, dc = findMaterial("decay");
    // fuel that got too hot bursts
    for (size_t k = 0; k < machineCells_.size(); ++k) {
        const size_t i = size_t(machineCells_[k]);
        const CellMaterial& m = mats_[mat_[i]];
        if (m.explodeAt > 0 && temp_[i] >= m.explodeAt) burst(i);
    }
    int alive = 0;
    for (size_t k = 0; k < machineCells_.size(); ++k) {
        const size_t i = size_t(machineCells_[k]);
        if (!mats_[mat_[i]].decay || carryDone_[i] == now) { if (mats_[mat_[i]].decay) ++alive; continue; }
        int dir = aux_[i] & 7, gen = (aux_[i] >> 4) & 7;
        if (life_[i] == 0) { become(i, air); continue; }
        --life_[i];
        const int y = int(i / size_t(w_)), x = int(i - size_t(y) * size_t(w_));
        const int nx = x + kD8x[dir], ny = y + kD8y[dir];
        if (!inside(nx, ny)) { become(i, air); continue; }
        const size_t j = idx(nx, ny);
        const CellMaterial& t = mats_[mat_[j]];
        if (t.decay) { ++alive; continue; }             // another particle in the way: wait
        if (t.state == State::Gas) {                     // fly on
            swapCells(i, j);
            carryDone_[j] = now;
            ++alive;
            continue;
        }
        if (t.stopsDecay || t.indestructible || t.carrier > 0) { become(i, air); continue; }  // absorbed
        if (t.wets) {                                    // water stops it and takes its heat
            temp_[j] += 50.0f; touch(j);
            become(i, air);
            continue;
        }
        if (t.explodeAt > 0) { burst(j); become(i, air); continue; }       // chain reaction
        // hit: the cell is destroyed and the particle splits in two, 45 degrees apart
        if (gen >= kDecayGenerations || decayCount_ >= kMaxDecay) { become(j, air); become(i, air); continue; }
        ++gen;
        become(j, dc);
        aux_[j] = uint8_t(((dir + 7) & 7) | (gen << 4));
        life_[j] = uint16_t(decayLife(gen));
        temp_[j] = temp_[i];
        carryDone_[j] = now;
        aux_[i] = uint8_t(((dir + 1) & 7) | (gen << 4));
        life_[i] = uint16_t(decayLife(gen));
        carryDone_[i] = now;
        ++decayCount_;
        alive += 2;
        touch(i); touch(j);
    }
    decayCount_ = alive;
}

int CellWorld::paintStroke(int x0, int y0, int x1, int y1, int radius, int material) {
    if (material < 0 || material >= materialCount()) return 0;
    const int dx = x1 - x0, dy = y1 - y0;
    const int dir = (std::abs(dx) >= std::abs(dy)) ? (dx >= 0 ? 1 : 3) : (dy >= 0 ? 0 : 2);
    const bool directional = mats_[size_t(material)].carrier > 0 || mats_[size_t(material)].directional;
    const int steps = std::max(std::abs(dx), std::abs(dy));
    int n = 0;
    for (int k = 0; k <= steps; ++k) {
        const int cx = steps ? x0 + (dx * k + (dx >= 0 ? steps / 2 : -steps / 2)) / steps : x0;
        const int cy = steps ? y0 + (dy * k + (dy >= 0 ? steps / 2 : -steps / 2)) / steps : y0;
        for (int yy = cy - radius; yy <= cy + radius; ++yy)
            for (int xx = cx - radius; xx <= cx + radius; ++xx) {
                if (!inside(xx, yy) || (xx - cx) * (xx - cx) + (yy - cy) * (yy - cy) > radius * radius) continue;
                if (get(xx, yy) != material) { set(xx, yy, material); ++n; }
                if (directional && steps > 0) setDirection(xx, yy, mats_[size_t(material)].laser > 0 ? dir * 2 : dir);
            }
    }
    return n;
}

// Pumps and conveyors. Each carrier holds one cell of what it moves and passes it on one step
// per (slowness + 1) ticks: into the carrier it faces if that one is empty or empties this tick
// (a carrier straight behind its target goes first, then the ones from the sides), or out into
// the cell it faces - free air at once, or a full vessel: the load is pressed in and the vessel's
// fluid gives way to the nearest free cell of that body. An empty carrier takes a cell from
// behind or from its sides (pumps: liquid or any gas but air; conveyors: powder); a pump whose
// intake is in air draws the nearest other gas of that space to it (it sucks steam from a dome).
void CellWorld::carriers() {
    const int dxs[4] = {0, 1, 0, -1}, dys[4] = {1, 0, -1, 0};
    const uint32_t now = uint32_t(tick_ + 1);
    auto ready = [&](size_t i) { const int slow = aux_[i] >> 4; return slow == 0 || (tick_ % (slow + 1)) == 0; };
    for (int pass = 0; pass < 2; ++pass)
        for (int ci : machineCells_) {
            const size_t i = size_t(ci);
            const CellMaterial& m = mats_[mat_[i]];
            if (m.carrier == 0 || carry_[i] == 0 || carryDone_[i] == now || !ready(i)) continue;
            const int d = aux_[i] & 3, y = int(i / size_t(w_)), x = int(i - size_t(y) * size_t(w_));
            const int fx = x + dxs[d], fy = y + dys[d];
            const bool straight = inside(fx, fy) && mats_[mat_[idx(fx, fy)]].carrier == m.carrier && (aux_[idx(fx, fy)] & 3) == d;
            if ((pass == 0) != straight) continue;
            carrierMove(i, 0);
        }
    for (int ci : machineCells_) {
        const size_t i = size_t(ci);
        const CellMaterial& m = mats_[mat_[i]];
        if (m.carrier == 0 || carry_[i] != 0 || !ready(i)) continue;
        const int d = aux_[i] & 3, y = int(i / size_t(w_)), x = int(i - size_t(y) * size_t(w_));
        const int order[3] = {(d + 2) & 3, (d + 3) & 3, (d + 1) & 3};  // behind, then the sides
        auto takes = [&](size_t j) {
            const CellMaterial& o = mats_[mat_[j]];
            if (o.carrier != 0) return false;
            if (m.carrier == 2) return o.state == State::Powder;
            return o.state == State::Liquid || (o.state == State::Gas && !o.oxidizer && mat_[j] != 0);
        };
        size_t src = size_t(-1);
        for (int k = 0; k < 3 && src == size_t(-1); ++k) {
            const int sx = x + dxs[order[k]], sy = y + dys[order[k]];
            if (inside(sx, sy) && takes(idx(sx, sy))) src = idx(sx, sy);
        }
        if (src == size_t(-1) && m.carrier == 1) {
            const int bx = x + dxs[order[0]], by = y + dys[order[0]];
            if (inside(bx, by) && mats_[mat_[idx(bx, by)]].state == State::Gas) {
                const size_t back = idx(bx, by);
                pumpSeen_.resize(mat_.size(), 0);
                pumpQueue_.clear();
                pumpQueue_.push_back(int(back));
                pumpSeen_[back] = 1;
                for (size_t q = 0; q < pumpQueue_.size() && q < 4096 && src == size_t(-1); ++q) {
                    const int c = pumpQueue_[q], cx = c % w_, cy = c / w_;
                    for (int k = 0; k < 4; ++k) {
                        const int nx = cx + dxs[k], ny = cy + dys[k];
                        if (!inside(nx, ny)) continue;
                        const size_t j = idx(nx, ny);
                        if (pumpSeen_[j]) continue;
                        const CellMaterial& o = mats_[mat_[j]];
                        if (o.state != State::Gas || o.carrier != 0) continue;
                        if (!o.oxidizer && mat_[j] != 0) { src = j; break; }
                        pumpSeen_[j] = 1; pumpQueue_.push_back(int(j));
                    }
                }
                for (int c : pumpQueue_) pumpSeen_[size_t(c)] = 0;
            }
        }
        if (src == size_t(-1)) continue;
        carry_[i] = uint8_t(mat_[src] + 1);
        loadsSeen_ = true;
        carryTemp_[i] = temp_[src];
        carryAmt_[i] = amount_[src];
        carryDone_[i] = now;
        become(src, 0);
        temp_[src] = params.ambient; amount_[src] = 1.0f;
        touch(i);
    }
}

bool CellWorld::carrierMove(size_t i, int depth) {
    const uint32_t now = uint32_t(tick_ + 1);
    if (carry_[i] == 0) return true;
    if (carryDone_[i] == now || carryVisit_[i] || depth > 4096) return false;  // arrived this tick, or a loop
    const int dxs[4] = {0, 1, 0, -1}, dys[4] = {1, 0, -1, 0};
    const CellMaterial& m = mats_[mat_[i]];
    const int d = aux_[i] & 3, y = int(i / size_t(w_)), x = int(i - size_t(y) * size_t(w_));
    const int fx = x + dxs[d], fy = y + dys[d];
    if (!inside(fx, fy)) return false;
    const size_t f = idx(fx, fy);
    const CellMaterial& fm = mats_[mat_[f]];
    if (fm.carrier == m.carrier) {
        if (carry_[f] != 0) {
            carryVisit_[i] = 1;
            carrierMove(f, depth + 1);
            carryVisit_[i] = 0;
        }
        if (carry_[f] != 0) return false;
        carry_[f] = carry_[i]; carryTemp_[f] = carryTemp_[i]; carryAmt_[f] = carryAmt_[i];
        carry_[i] = 0;
        carryDone_[f] = now;  // arrived this tick: it moves on next time
        touch(i); touch(f);
        return true;
    }
    if (fm.carrier != 0) return false;
    const int load = int(carry_[i]) - 1;
    auto free = [&](size_t j) { const CellMaterial& o = mats_[mat_[j]]; return o.carrier == 0 && o.state == State::Gas && (o.oxidizer || mat_[j] == 0); };
    size_t target = size_t(-1);
    if (free(f)) target = f;
    else if (fm.state != State::Solid) {
        pumpSeen_.resize(mat_.size(), 0);
        pumpQueue_.clear();
        pumpQueue_.push_back(int(f));
        pumpSeen_[f] = 1;
        size_t hole = size_t(-1);
        const uint8_t body = mat_[f];
        for (size_t q = 0; q < pumpQueue_.size() && q < 4096 && hole == size_t(-1); ++q) {
            const int c = pumpQueue_[q], cx = c % w_, cy = c / w_;
            for (int k = 0; k < 4; ++k) {
                const int nx = cx + dxs[k], ny = cy + dys[k];
                if (!inside(nx, ny)) continue;
                const size_t j = idx(nx, ny);
                if (pumpSeen_[j]) continue;
                if (free(j)) { hole = j; break; }
                if (mat_[j] == body) { pumpSeen_[j] = 1; pumpQueue_.push_back(int(j)); }
            }
        }
        for (int c : pumpQueue_) pumpSeen_[size_t(c)] = 0;
        if (hole != size_t(-1)) { swapCells(f, hole); target = f; }
    }
    if (target == size_t(-1)) return false;
    become(target, load);
    temp_[target] = carryTemp_[i];
    amount_[target] = carryAmt_[i];
    carry_[i] = 0;
    touch(i); touch(target);
    return true;
}

float CellWorld::neutronFactor(int x, int y) const {
    if (!inside(x, y)) return 0.0f;
    const CellMaterial& m = mats_[mat_[idx(x, y)]];
    if (m.fission <= 0) return 0.0f;
    float f = 1.0f;
    for (int dy = -2; dy <= 2; ++dy)
        for (int dx = -2; dx <= 2; ++dx) {
            if ((dx == 0 && dy == 0) || !inside(x + dx, y + dy)) continue;
            const CellMaterial& o = mats_[mat_[idx(x + dx, y + dy)]];
            f += o.moderates;
            if (o.absorbs > 0) f -= o.absorbs * (o.channel >= 0 ? control(o.channel) : 1.0f);
            if (o.fission > 0) f += 0.05f;  // neighbours' neutrons
        }
    return std::max(f, 0.0f);
}

// Fission heat, pumps, turbines, coolers and sieves. The list of machine cells is rebuilt only
// when a machine cell appears, moves or goes; cells are handled in index order (deterministic).
// Thermal runaway: the cell becomes its breaksTo (fire) and throws its gases into the space around it.
void CellWorld::burstCell(size_t i) {
    const CellMaterial m = mats_[mat_[i]];
    const int y = int(i / size_t(w_)), x = int(i - size_t(y) * size_t(w_));
    become(i, m.breaksTo >= 0 ? m.breaksTo : 0);
    int k = 0;
    for (int dy = -2; dy <= 2; ++dy)
        for (int dx = -2; dx <= 2; ++dx) {
            if (!inside(x + dx, y + dy) || (dx == 0 && dy == 0)) continue;
            const size_t j = idx(x + dx, y + dy);
            if (mats_[mat_[j]].state != State::Gas || mats_[mat_[j]].decay) continue;
            const int gas = (k++ & 1) ? (m.burstGas2 >= 0 ? m.burstGas2 : m.burstGas) : m.burstGas;
            if (gas < 0) continue;
            become(j, gas);
            temp_[j] = std::max(temp_[j], 900.0f);
            amount_[j] = m.burstAmount * params.ambient / temp_[j];
            touch(j);
        }
    touch(i);
}

void CellWorld::machines() {
    if (machinesDirty_) {
        machineCells_.clear();
        bool is[256] = {};
        for (size_t m = 0; m < mats_.size(); ++m) is[m] = isMachine(mats_[m]);
        for (size_t i = 0; i < mat_.size(); ++i)
            if (is[mat_[i]]) machineCells_.push_back(int(i));
        machinesDirty_ = false;
    }
    power_ = 0;
    if (machineCells_.empty()) { decayCount_ = 0; return; }
    decays();
    carriers();
    const float vol = params.cellSize * params.cellSize;  // m^3 per metre of depth
    const int dxs[4] = {0, 1, 0, -1}, dys[4] = {1, 0, -1, 0};
    const int steam = findMaterial("steam"), water = findMaterial("water");
    for (size_t k = 0; k < machineCells_.size(); ++k) {
        const size_t i = size_t(machineCells_[k]);
        const CellMaterial& m = mats_[mat_[i]];
        const int y = int(i / size_t(w_)), x = int(i - size_t(y) * size_t(w_));
        if (m.fission > 0) {
            const float f = neutronFactor(x, y);
            if (f > 0) { temp_[i] += m.fission * f * params.dt / cellHeat(mat_[i]); touch(i); }
        }
        if (m.holdAt > 0 && temp_[i] != m.holdAt) { temp_[i] = m.holdAt; touch(i); }
        if (params.realistic && (m.strength > 0 || m.shockAt > 0 || m.burstAt > 0)) {
            if (m.burstAt > 0 && temp_[i] > m.burstAt) { burstCell(i); continue; }
            if (m.strength > 0) {
                // the highest gas pressure next to it pushes; a thicker wall (cells behind) holds more
                int dir = -1; float top = 0;
                for (int d = 0; d < 4; ++d) {
                    const int nx = x + dxs[d], ny = y + dys[d];
                    if (!inside(nx, ny) || mats_[mat_[idx(nx, ny)]].state != State::Gas) continue;
                    const float pr = pressure(nx, ny);
                    if (pr > top) { top = pr; dir = d; }
                }
                if (dir >= 0 && top - 1.0f > m.strength) {
                    int thick = 1;
                    while (thick < 4) {
                        const int bx = x - dxs[dir] * thick, by = y - dys[dir] * thick;
                        if (!inside(bx, by) || mats_[mat_[idx(bx, by)]].state == State::Gas || mats_[mat_[idx(bx, by)]].state == State::Liquid) break;
                        ++thick;
                    }
                    if (top - 1.0f > m.strength * float(thick)) { become(i, m.breaksTo >= 0 ? m.breaksTo : 0); touch(i); continue; }
                }
            }
            if (m.shockAt > 0) {
                for (int d = 0; d < 4; ++d) {
                    const int nx = x + dxs[d], ny = y + dys[d];
                    if (!inside(nx, ny)) continue;
                    const size_t j = idx(nx, ny);
                    if (mats_[mat_[j]].state == State::Gas && amount_[j] < 0.5f) continue;  // thin gas carries no shock
                    if (std::fabs(temp_[j] - temp_[i]) > m.shockAt && (rnd(x, y, 41) & 7) == 0) { become(i, m.breaksTo >= 0 ? m.breaksTo : 0); touch(i); break; }
                }
                if (mat_[i] != uint8_t(&m - mats_.data())) continue;
            }
        }
        if (m.source) {
            if (carry_[i] == 0) {  // learn the first material that touches it
                for (int d = 0; d < 4; ++d) {
                    const int nx = x + dxs[d], ny = y + dys[d];
                    if (!inside(nx, ny)) continue;
                    const CellMaterial& o = mats_[mat_[idx(nx, ny)]];
                    if (mat_[idx(nx, ny)] == 0 || o.source || o.decay) continue;
                    carry_[i] = uint8_t(mat_[idx(nx, ny)] + 1); loadsSeen_ = true; touch(i);
                    break;
                }
            } else {
                const int pour = int(carry_[i]) - 1;
                const CellMaterial& pm = mats_[size_t(pour)];
                const float t = pm.placeAt > 0 ? pm.placeAt : params.ambient;
                for (int d = 0; d < 4; ++d) {
                    const int nx = x + dxs[d], ny = y + dys[d];
                    if (!inside(nx, ny)) continue;
                    const size_t j = idx(nx, ny);
                    if (mats_[mat_[j]].state != State::Gas || int(mat_[j]) == pour || mats_[mat_[j]].decay) continue;
                    become(j, pour);
                    if (temp_[j] != t) temp_[j] = std::max(t, pm.bornTemperature);
                    touch(j);
                }
            }
        }
        if (m.turbine > 0 && steam >= 0 && water >= 0) {
            for (int d = 0; d < 4; ++d) {
                const int nx = x + dxs[d], ny = y + dys[d];
                if (!inside(nx, ny) || mat_[idx(nx, ny)] != uint8_t(steam)) continue;
                const size_t j = idx(nx, ny);
                // the steam gives up its heat of condensation; the turbine turns part of it into energy
                const double mass = double(mats_[size_t(steam)].density) * double(amount_[j]) * vol;
                const double e = mass * 2.26e6 * double(m.turbine);
                energy_ += e; power_ += e / double(params.dt);
                become(j, water);
                temp_[j] = 360.0f;
                touch(j);
            }
        }
        if (m.sieve) {
            // gas just under the sieve changes place with what is just above, if that is heavier gas;
            // liquid and powder on top fall through into gas below, as its kind allows (nothing goes up
            // through it but gas)
            if (!inside(x, y - 1) || !inside(x, y + 1)) continue;
            const size_t below = idx(x, y - 1), above = idx(x, y + 1);
            const CellMaterial& b = mats_[mat_[below]];
            const CellMaterial& a = mats_[mat_[above]];
            const int kind = aux_[i] & 7;  // 0 liquids and powders, 1 liquids, 2 powders pass down
            const bool liquids = kind != 2, powders = kind != 1;
            if (b.state == State::Gas && ((liquids && a.state == State::Liquid) || (powders && a.state == State::Powder))) { swapCells(above, below); continue; }
            if (b.state == State::Gas && a.state == State::Gas && mat_[below] != mat_[above] && b.density < a.density)
                swapCells(below, above);  // a lighter kind of gas (steam under air) goes through
        }
    }
}

// ---------------------------------------------------------------- electricity

void CellWorld::electric() {
    if (!circuitDirty_ && (tick_ % std::max(params.electricEvery, 1)) != 0) return;
    const int period = std::max(params.electricEvery, 1);
    // unknowns: conductor cells that are not battery poles. Every change of an electric cell sets
    // circuitDirty_, so between changes the list of them stays, and all other cells hold 0 V, 0 A.
    if (circuitDirty_ || !electricListed_) {
        bool conducts[256] = {}, battery[256] = {};
        for (size_t m = 0; m < mats_.size(); ++m) { conducts[m] = isConductor(mats_[m]); battery[m] = mats_[m].battery != 0; }
        conductors_.clear(); batteries_.clear();
        for (size_t i = 0; i < mat_.size(); ++i) {
            if (battery[mat_[i]]) batteries_.push_back(int(i));
            if (conducts[mat_[i]]) conductors_.push_back(int(i));
            else if (voltsSeen_) { volt_[i] = 0; cur_[i] = 0; }
        }
        electricListed_ = true;
        voltsSeen_ = !conductors_.empty();
    }
    nodes_.clear();
    bool anyTerminal = false;
    for (int c : conductors_) {
        const size_t i = size_t(c);
        const CellMaterial& m = mats_[mat_[i]];
        if (isTerminal(m)) { volt_[i] = double(m.terminal); anyTerminal = true; }
        else nodes_.push_back(c);
    }
    // one-cell batteries: a voltage source between the conductor in front (+) and the one behind (-)
    struct Link { size_t plus, minus, cell; double emf, g; };
    std::vector<Link> links;
    {
        const int dxs[4] = {0, 1, 0, -1}, dys[4] = {1, 0, -1, 0};
        for (int c : batteries_) {
            const size_t i = size_t(c);
            const CellMaterial& m = mats_[mat_[i]];
            const int y = int(i / size_t(w_)), x = int(i - size_t(y) * size_t(w_));
            const int d = aux_[i] & 3;
            const int px = x + dxs[d], py = y + dys[d], mx = x - dxs[d], my = y - dys[d];
            if (!inside(px, py) || !inside(mx, my)) continue;
            const size_t a = idx(px, py), b = idx(mx, my);
            if (!isConductor(mats_[mat_[a]]) || !isConductor(mats_[mat_[b]])) continue;
            links.push_back({a, b, i, double(m.battery), 1.0 / double(m.internalR > 0 ? m.internalR : 1.0e-4f)});
        }
    }
    circuitDirty_ = false;
    if ((!anyTerminal && links.empty()) || nodes_.empty()) {
        for (int i : nodes_) { volt_[size_t(i)] = 0; cur_[size_t(i)] = 0; }
        return;
    }
    const double dx = double(params.cellSize);
    auto res = [&](size_t i) { const CellMaterial& m = mats_[mat_[i]]; return double(m.resistivity > 0 ? m.resistivity : 1e-8f) / dx; };
    auto cond = [&](size_t a, size_t b) { return 2.0 / (res(a) + res(b)); };
    auto known = [&](size_t i) { return isTerminal(mats_[mat_[i]]); };
    // a field with batteries but no fixed pole floats: a tiny leak to 0 V pins it down
    const double leak = anyTerminal ? 0.0 : 1.0e-6;
    auto forNeighbours = [&](size_t i, auto&& fn) {
        int x = int(i % size_t(w_)), y = int(i / size_t(w_));
        if (x > 0 && isConductor(mats_[mat_[i - 1]])) fn(i - 1);
        if (x + 1 < w_ && isConductor(mats_[mat_[i + 1]])) fn(i + 1);
        if (y > 0 && isConductor(mats_[mat_[i - size_t(w_)]])) fn(i - size_t(w_));
        if (y + 1 < h_ && isConductor(mats_[mat_[i + size_t(w_)]])) fn(i + size_t(w_));
    };
    // Kirchhoff at every unknown cell: sum g (V_i - V_n) + battery links = 0. Conjugate gradients with a
    // diagonal preconditioner, fixed order of sums, at most `cap` iterations.
    size_t n = nodes_.size();
    cgX_.assign(mat_.size(), 0.0); cgR_.assign(mat_.size(), 0.0); cgP_.assign(mat_.size(), 0.0);
    cgAp_.assign(mat_.size(), 0.0); cgDiag_.assign(mat_.size(), 0.0);
    for (int ni : nodes_) {
        size_t i = size_t(ni);
        double diag = leak, b = 0;
        forNeighbours(i, [&](size_t j) {
            double g = cond(i, j);
            diag += g;
            if (known(j)) b += g * volt_[j];
        });
        cgDiag_[i] = diag;
        cgR_[i] = b;  // x = 0, so r = b
    }
    // link: g (V+ - V- - E) leaves the + cell and enters the - cell
    for (const Link& l : links) {
        const double gBat = l.g;
        if (!known(l.plus)) { cgDiag_[l.plus] += gBat; cgR_[l.plus] += gBat * l.emf + (known(l.minus) ? gBat * volt_[l.minus] : 0.0); }
        if (!known(l.minus)) { cgDiag_[l.minus] += gBat; cgR_[l.minus] += -gBat * l.emf + (known(l.plus) ? gBat * volt_[l.plus] : 0.0); }
    }
    double bb = 0;
    for (int ni : nodes_) { size_t i = size_t(ni); if (!(cgDiag_[i] > 0)) cgDiag_[i] = 1.0; bb += cgR_[i] * cgR_[i]; }
    if (bb > 0) {
        double rz = 0;
        for (int ni : nodes_) { size_t i = size_t(ni); cgP_[i] = cgR_[i] / cgDiag_[i]; rz += cgR_[i] * cgP_[i]; }
        size_t cap = std::min<size_t>(n + 8, 4000);
        for (size_t it = 0; it < cap; ++it) {
            for (int ni : nodes_) {
                size_t i = size_t(ni);
                double s = leak * cgP_[i];
                forNeighbours(i, [&](size_t j) {
                    double g = cond(i, j);
                    s += g * cgP_[i];
                    if (!known(j)) s -= g * cgP_[j];
                });
                cgAp_[i] = s;
            }
            for (const Link& l : links) {
                const double pa = known(l.plus) ? 0.0 : cgP_[l.plus], pb = known(l.minus) ? 0.0 : cgP_[l.minus];
                if (!known(l.plus)) cgAp_[l.plus] += l.g * (pa - pb);
                if (!known(l.minus)) cgAp_[l.minus] += l.g * (pb - pa);
            }
            double pAp = 0;
            for (int ni : nodes_) pAp += cgP_[size_t(ni)] * cgAp_[size_t(ni)];
            if (!(pAp > 0)) break;
            double alpha = rz / pAp, rr = 0, rzNew = 0;
            for (int ni : nodes_) {
                size_t i = size_t(ni);
                cgX_[i] += alpha * cgP_[i];
                cgR_[i] -= alpha * cgAp_[i];
                rr += cgR_[i] * cgR_[i];
                rzNew += cgR_[i] * cgR_[i] / cgDiag_[i];
            }
            if (rr <= 1e-24 * bb) break;
            double beta = rzNew / rz;
            rz = rzNew;
            for (int ni : nodes_) { size_t i = size_t(ni); cgP_[i] = cgR_[i] / cgDiag_[i] + beta * cgP_[i]; }
        }
    }
    for (int ni : nodes_) volt_[size_t(ni)] = cgX_[size_t(ni)];
    // current through each cell and Joule heat for the ticks until the next solve
    // heat for the ticks since the last solve (an extra solve forced by a change adds only its own share)
    const long since = lastSolve_ < 0 ? long(period) : std::max(1L, std::min(long(tick_) + 1 - lastSolve_, long(period)));
    lastSolve_ = long(tick_) + 1;
    const double vol = dx * dx * dx, heatTime = double(params.dt) * double(since);
    for (int c : conductors_) {
        const size_t i = size_t(c);
        double flow = 0, power = 0;
        forNeighbours(i, [&](size_t j) {
            double g = cond(i, j), dv = volt_[i] - volt_[j];
            flow += std::fabs(g * dv);
            power += 0.5 * g * dv * dv;  // each link's heat is shared by its two cells
        });
        cur_[i] = float(0.5 * flow);
        if (!isTerminal(mats_[mat_[i]]) && power > 0) { temp_[i] += float(power * heatTime / (vol * double(cellHeat(mat_[i])))); touch(i); }
    }
    for (const Link& l : links) {  // the battery's own current; it also flows through its two pole cells
        const double I = std::fabs(l.g * (volt_[l.plus] - volt_[l.minus] - l.emf));
        cur_[l.cell] = float(I);
        cur_[l.plus] += float(0.5 * I); cur_[l.minus] += float(0.5 * I);
        const double heat = I * I / l.g * heatTime;  // J in its own resistance
        if (heat > 0) { temp_[l.cell] += float(heat / (vol * double(cellHeat(mat_[l.cell])))); touch(l.cell); }
    }
}

// ---------------------------------------------------------------- signals

bool CellWorld::lit(int x, int y) const {
    if (!inside(x, y)) return false;
    const CellMaterial& m = mats_[mat_[idx(x, y)]];
    if (m.logic != 3 && m.laser <= 0) return false;
    return sig_[idx(x, y)] != 0;
}

void CellWorld::setSwitch(int x, int y, bool on) {
    if (!inside(x, y) || mats_[mat_[idx(x, y)]].logic != 4) return;
    const size_t i = idx(x, y);
    aux_[i] = uint8_t(on ? (aux_[i] | 8) : (aux_[i] & ~8));
    touch(i);
}

// One step of the signal layer. Every device reads what its inputs held after the last step and
// writes its output for this one, so a chain of n gates takes n ticks and loops (latches, clocks)
// are stable and repeat exactly. Wires and buses keep no value of their own: they carry whatever
// drives them this step.
void CellWorld::signals() {
    const int dxs[4] = {0, 1, 0, -1}, dys[4] = {1, 0, -1, 0};
    if (signalDirty_) {
        signalDirty_ = false;
        sigDevices_.clear(); sigWires_.clear();
        wireNet_.assign(mat_.size(), -1);
        int nets = 0;
        std::vector<size_t> stack;
        for (size_t i = 0; i < mat_.size(); ++i) {
            const CellMaterial& m = mats_[mat_[i]];
            if (m.logic >= 3 || m.laser > 0 || m.battery != 0) sigDevices_.push_back(int(i));
            if ((m.logic != 1 && m.logic != 2) || wireNet_[i] >= 0) continue;
            const int kind = m.logic;
            wireNet_[i] = nets; stack.assign(1, i);
            while (!stack.empty()) {  // one net: connected cells of the same kind (wire or bus)
                const size_t c = stack.back(); stack.pop_back();
                sigWires_.push_back(int(c));
                const int y = int(c / size_t(w_)), x = int(c - size_t(y) * size_t(w_));
                for (int d = 0; d < 4; ++d) {
                    const int nx = x + dxs[d], ny = y + dys[d];
                    if (!inside(nx, ny)) continue;
                    const size_t j = idx(nx, ny);
                    if (wireNet_[j] < 0 && mats_[mat_[j]].logic == kind) { wireNet_[j] = nets; stack.push_back(j); }
                }
            }
            ++nets;
        }
        netNext_.assign(size_t(nets), 0);
        std::sort(sigWires_.begin(), sigWires_.end());
    }
    beams_.clear();
    if (sigDevices_.empty() && sigWires_.empty()) return;
    signalsSeen_ = true;
    std::fill(netNext_.begin(), netNext_.end(), uint16_t(0));
    auto cellAt = [&](int x, int y) -> long { return inside(x, y) ? long(idx(x, y)) : -1; };
    auto wireIn = [&](long c) -> int { return c >= 0 && mats_[mat_[size_t(c)]].logic == 1 ? int(sig_[size_t(c)] != 0) : 0; };
    // a gate output, a switch or a battery + side facing this cell also counts as live
    auto liveFrom = [&](long c, int toward) -> int {  // is cell c giving a signal towards direction `toward`?
        if (c < 0) return 0;
        const CellMaterial& m = mats_[mat_[size_t(c)]];
        if (m.logic == 1) return sig_[size_t(c)] != 0;
        if (m.logic == 4) return (aux_[size_t(c)] & 8) != 0;
        if (m.battery != 0) return (aux_[size_t(c)] & 3) == toward;  // its + side
        if (m.logic == 5 || m.logic == 7) return (aux_[size_t(c)] & 3) == toward && sig_[size_t(c)] != 0;
        return 0;
    };
    std::vector<uint16_t> out(sigDevices_.size(), 0);
    for (size_t k = 0; k < sigDevices_.size(); ++k) {
        const size_t i = size_t(sigDevices_[k]);
        const CellMaterial& m = mats_[mat_[i]];
        const int y = int(i / size_t(w_)), x = int(i - size_t(y) * size_t(w_));
        const int d = aux_[i] & 3;
        const long front = cellAt(x + dxs[d], y + dys[d]), back = cellAt(x - dxs[d], y - dys[d]);
        const long left = cellAt(x + dxs[(d + 3) & 3], y + dys[(d + 3) & 3]), right = cellAt(x + dxs[(d + 1) & 3], y + dys[(d + 1) & 3]);
        auto drive = [&](long c, uint16_t bits) {
            if (c >= 0 && wireNet_[size_t(c)] >= 0) netNext_[size_t(wireNet_[size_t(c)])] |= bits;
        };
        if (m.battery != 0) { drive(front, 1); continue; }  // + side
        switch (m.logic) {
            case 4:  // switch: every wire around it
                if (aux_[i] & 8) for (int e = 0; e < 4; ++e) { const long c = cellAt(x + dxs[e], y + dys[e]); if (c >= 0 && mats_[mat_[size_t(c)]].logic == 1) drive(c, 1); }
                out[k] = (aux_[i] & 8) ? 1 : 0;
                break;
            case 5: {  // gate
                const int a = liveFrom(left, (d + 1) & 3), b = liveFrom(right, (d + 3) & 3), n = liveFrom(back, d);
                int v = 0;
                switch (aux_[i] >> 4) {
                    case 0: v = a & b; break;          // AND
                    case 1: v = a | b; break;          // OR
                    case 2: v = !n; break;             // NOT
                    case 3: v = a ^ b; break;          // XOR
                    case 4: v = !(a & b); break;       // NAND
                    case 5: v = !(a | b); break;       // NOR
                    default: v = 0;
                }
                out[k] = uint16_t(v);
                if (v && front >= 0 && mats_[mat_[size_t(front)]].logic == 1) drive(front, 1);
                break;
            }
            case 6: {  // bus writer: wire (or any live thing) behind -> channel of the bus in front
                const int v = liveFrom(back, d);
                if (v && front >= 0 && mats_[mat_[size_t(front)]].logic == 2) drive(front, uint16_t(1u << (aux_[i] >> 4)));
                out[k] = uint16_t(v);
                break;
            }
            case 7: {  // bus reader: channel of the bus behind -> wire in front
                const int v = back >= 0 && mats_[mat_[size_t(back)]].logic == 2 ? ((sig_[size_t(back)] >> (aux_[i] >> 4)) & 1) : 0;
                out[k] = uint16_t(v);
                if (v && front >= 0 && mats_[mat_[size_t(front)]].logic == 1) drive(front, 1);
                break;
            }
            default: {  // lamp, laser: lit by a live neighbour
                int v = 0;
                for (int e = 0; e < 4 && !v; ++e) v = liveFrom(cellAt(x + dxs[e], y + dys[e]), (e + 2) & 3);
                out[k] = uint16_t(v);
                break;
            }
        }
    }
    (void)wireIn;
    // write the new values
    for (int c : sigWires_) sig_[size_t(c)] = netNext_[size_t(wireNet_[size_t(c)])];
    for (size_t k = 0; k < sigDevices_.size(); ++k) {
        const size_t i = size_t(sigDevices_[k]);
        if (mats_[mat_[i]].battery != 0) continue;
        if (sig_[i] != out[k]) { sig_[i] = out[k]; touch(i); dirty(i); }
    }
    // lasers: 8 directions, through gas and glass, heat the first thing they hit
    static const int lx[8] = {0, 1, 1, 1, 0, -1, -1, -1}, ly[8] = {1, 1, 0, -1, -1, -1, 0, 1};
    const int glass = findMaterial("glass");
    for (int di : sigDevices_) {
        const size_t i = size_t(di);
        const CellMaterial& m = mats_[mat_[i]];
        if (m.laser <= 0 || !sig_[i]) continue;
        const int y = int(i / size_t(w_)), x = int(i - size_t(y) * size_t(w_));
        // a laser's direction uses all 3 bits: 0 up, 1 up-right, 2 right ... 7 up-left
        const int d = aux_[i] & 7;
        int cx = x, cy = y, hx = x, hy = y;
        for (int step = 0; step < 512; ++step) {
            cx += lx[d]; cy += ly[d];
            if (!inside(cx, cy)) break;
            hx = cx; hy = cy;
            const size_t j = idx(cx, cy);
            const CellMaterial& t = mats_[mat_[j]];
            if (t.state == State::Gas || int(mat_[j]) == glass) continue;
            temp_[j] += m.laser * params.dt / (cellHeat(mat_[j]) * params.cellSize * params.cellSize);  // W into one cell (1 m deep)
            touch(j);
            break;
        }
        beams_.push_back({x, y, hx, hy});
    }
}

// ---------------------------------------------------------------- matter

void CellWorld::matter() {
    const size_t nm = mats_.size();
    if (hot_.size() != nm) refreshHot();
    if (!rulesKnown_) refreshRules();
    // A cell of a material without life time, phase change, burning and contact rule does nothing here
    // (every rule pair it is in needs its own material), nor does one whose temperature calls for no
    // phase change and that has no partner for a reaction on its right or above.
    const Hot* hot = hot_.data();
    quiet_.assign(256, 1);
    for (size_t m = 0; m < nm; ++m)
        quiet_[m] = !(hot[m].flags & kBurns) && hot[m].hotAt == std::numeric_limits<float>::infinity() && hot[m].coldAt == -std::numeric_limits<float>::infinity() && !ruled_[m];
    // With sleep: only tiles near a change, or where something happened or could happen at
    // random last tick (a flame's countdown, a cell at a phase change, a chance to catch fire or to
    // react) are visited; a tile written to during the pass wakes with its neighbours at once.
    const size_t nt = size_t(tilesX_) * size_t(tilesY_);
    phaseMasks(matterHitPrev_);
    matterAwake_ = maskA_;
    if (matterHit_.size() != nt) matterHit_.assign(nt, 0);
    inMatter_ = params.sleep;
    const int tw = tilesX_;
    for (int y = 0; y < h_; ++y)
        for (int x = 0; x < w_; ++x) {
            const size_t tile = size_t((y / kTile) * tw + x / kTile);
            if (!matterAwake_[tile]) { x = std::min((x / kTile + 1) * kTile, w_) - 1; continue; }
            size_t i = idx(x, y);
            if (quiet_[mat_[i]]) continue;
            {
                const Hot& c = hot[mat_[i]];
                const uint8_t* r = &reacts_[size_t(mat_[i]) * nm];
                if (!(c.flags & kBurns) && !(temp_[i] > c.hotAt) && !(temp_[i] < c.coldAt) && !(x + 1 < w_ && r[mat_[i + 1]]) && !(y + 1 < h_ && r[mat_[i + size_t(w_)]])) continue;
            }
            uint8_t& hit = matterHit_[tile];
            {
                const CellMaterial& m = mats_[mat_[i]];
                if (m.life > 0) {
                    hit = 1;
                    if (life_[i] == 0) { become(i, m.decayTo >= 0 ? m.decayTo : 0); continue; }
                    --life_[i];
                    touch(i);
                }
            }
            // phase changes with a latent-heat plateau: the cell waits at the transition
            // temperature until it has taken in (or given up) the latent heat
            {
                const CellMaterial& m = mats_[mat_[i]];
                if (m.hotTo >= 0 && temp_[i] > m.hotAt) {
                    hit = 1;
                    if (acc_[i] < 0) acc_[i] = 0;
                    acc_[i] += (temp_[i] - m.hotAt) * m.heatCapacity;
                    temp_[i] = m.hotAt;
                    touch(i);
                    if (acc_[i] >= m.latent) { become(i, m.hotTo); continue; }
                } else if (m.coldTo >= 0 && temp_[i] < m.coldAt) {
                    hit = 1;
                    if (acc_[i] > 0) acc_[i] = 0;
                    acc_[i] += (temp_[i] - m.coldAt) * m.heatCapacity;
                    temp_[i] = m.coldAt;
                    touch(i);
                    if (-acc_[i] >= m.coldLatent) { become(i, m.coldTo); continue; }
                }
            }
            // burning needs an oxidizer next to the cell and uses it up
            {
                const CellMaterial& m = mats_[mat_[i]];
                bool lit = m.burnTo >= 0 && temp_[i] >= m.igniteAt && moist_[i] < 0.2f;  // wet fuel does not burn
                const int nx[4] = {x, x + 1, x, x - 1}, ny[4] = {y + 1, y, y - 1, y};
                if (!lit && m.burnTo >= 0 && m.flammability > 0 && moist_[i] < 0.2f)
                    for (int k = 0; k < 4 && !lit; ++k)
                        if (inside(nx[k], ny[k]) && mats_[mat_[idx(nx[k], ny[k])]].igniter) { hit = 1; lit = int(rnd(x, y, 7) & 255) < m.flammability; }
                if (lit) {
                    hit = 1;
                    bool burnt = false;
                    // air is looked for in all 8 neighbours: the flame that lit the cell usually sits on a side
                    const int ox[8] = {x, x + 1, x, x - 1, x + 1, x + 1, x - 1, x - 1}, oy[8] = {y + 1, y, y - 1, y, y + 1, y - 1, y - 1, y + 1};
                    for (int k = 0; k < 8; ++k) {
                        if (!inside(ox[k], oy[k])) continue;
                        size_t j = idx(ox[k], oy[k]);
                        if (!mats_[mat_[j]].oxidizer) continue;
                        int flame = m.burnTo, uses = m.burnTicks;
                        float hot = m.igniteAt + 100.0f;  // margin so that conduction does not put it out at once
                        become(j, flame);                       // the air next to the fuel becomes flame
                        if (temp_[i] < hot) temp_[i] = hot;     // a burning cell stays lit while it has air
                        touch(i);
                        if (int(++life_[i]) >= uses) become(i, flame);  // fuel used up
                        burnt = true;
                        break;
                    }
                    if (burnt) continue;
                }
            }
            // contact rules with the right and the upper neighbour (each pair once)
            for (int k = 0; k < 2 && (phases & Rules); ++k) {
                int nx = k == 0 ? x + 1 : x, ny = k == 0 ? y : y + 1;
                if (!inside(nx, ny)) continue;
                size_t j = idx(nx, ny);
                size_t a = i, b = j;
                int r = ruleOf_[size_t(mat_[a]) * nm + mat_[b]];
                if (r < 0) { std::swap(a, b); r = ruleOf_[size_t(mat_[a]) * nm + mat_[b]]; }
                if (r < 0) continue;
                const ContactRule& rule = rules_[size_t(r)];
                if (std::max(temp_[a], temp_[b]) < rule.minTemperature) continue;
                hit = 1;
                if (rule.chance < 255 && int(rnd(x, y, 3 + uint32_t(k)) & 255) >= rule.chance) continue;
                const float ca = cellHeat(mat_[a]), cb = cellHeat(mat_[b]);  // of what reacts, not of the products
                if (rule.outA >= 0) become(a, rule.outA);
                if (rule.outB >= 0) become(b, rule.outB);
                if (rule.heat != 0) {  // shared so that both cells warm by the same amount
                    float dT = rule.heat / (ca + cb);
                    temp_[a] += dT; temp_[b] += dT;
                    touch(a); touch(b);
                }
            }
        }
    inMatter_ = false;
}

void CellWorld::tick() {
    for (int y = 0; y < h_; ++y)
        if (movedRows_[size_t(y)]) { movedRows_[size_t(y)] = 0; std::memset(&motion_[size_t(y) * size_t(w_) * 2], 0, size_t(w_) * 2); }
    events_.clear();
    refreshHot();
    if (!rulesKnown_) refreshRules();
    inTick_ = true;
    prepareSleep();
    {
        const size_t nt = size_t(tilesX_) * size_t(tilesY_);
        if (touchedNow_.size() != nt) { touchedNow_.assign(nt, 1); touchedPrev_.assign(nt, 1); heatHit_.assign(nt, 1); }
        touchedPrev_.swap(touchedNow_);
        std::fill(touchedNow_.begin(), touchedNow_.end(), uint8_t(0));
        heatHitPrev_.swap(heatHit_);
        heatHit_.assign(nt, 0);
        if (soakHit_.size() != nt) soakHit_.assign(nt, 1);
        if (presHit_.size() != nt) presHit_.assign(nt, 1);
        presHitPrev_.swap(presHit_);
        presHit_.assign(nt, 0);
        if (matterHit_.size() != nt) matterHit_.assign(nt, 1);
        matterHitPrev_.swap(matterHit_);
        matterHit_.assign(nt, 0);
        soakHitPrev_.swap(soakHit_);
        soakHit_.assign(nt, 0);
    }
    if (phases & Move) move();
    else moveSkipped_ = true;  // nothing was tried: next time every tile must be tried again
    auto due = [&](int every) { return every <= 1 || (tick_ % every) == 0; };
    // a phase that waits keeps what happened meanwhile, so it looks there when it runs
    auto keep = [&](std::vector<uint8_t>& hit, const std::vector<uint8_t>& prev) {
        for (size_t t = 0; t < hit.size(); ++t) hit[t] = uint8_t(prev[t] | touchedNow_[t] | touchedPrev_[t]);
    };
    if ((phases & Level) && due(params.levelEvery)) levelLiquids();
    if (phases & Pressure) flowPressure();
    else { std::fill(presHit_.begin(), presHit_.end(), uint8_t(1)); gasKnown_ = false; }
    if (!(phases & Heat)) std::fill(heatHit_.begin(), heatHit_.end(), uint8_t(1));  // nothing was computed: next time compute everywhere
    else if (due(params.heatEvery)) { heatStep_ = float(std::max(params.heatEvery, 1)); conduct(); heatStep_ = 1.0f; }
    else keep(heatHit_, heatHitPrev_);
    if (!(phases & Humidity)) std::fill(soakHit_.begin(), soakHit_.end(), uint8_t(1));
    else if (due(params.humidityEvery)) soak();
    else keep(soakHit_, soakHitPrev_);
    if (!(phases & Matter)) std::fill(matterHit_.begin(), matterHit_.end(), uint8_t(1));
    if (phases & Machines) machines();
    if ((tick_ & 3) == 0) radiate();
    if (phases & Electric) { electric(); signals(); }
    if (phases & Matter) matter();
    inTick_ = false;
    ++tick_;
}

void CellWorld::setOptimization(int level) {
    level = std::clamp(level, 0, 4);
    optimization_ = level;
    params.sleep = level >= 1;
    static const int passes[5] = {8, 8, 4, 2, 1}, heat[5] = {1, 1, 2, 4, 8}, levels[5] = {1, 1, 1, 2, 4}, gas[5] = {1, 1, 1, 1, 2}, elec[5] = {4, 4, 8, 8, 16};
    params.pressurePasses = passes[level];
    params.heatEvery = heat[level];
    params.humidityEvery = heat[level];
    params.levelEvery = levels[level];
    params.gasEvery = gas[level];
    params.electricEvery = elec[level];
}

int CellWorld::paint(int cx, int cy, int radius, int material) {
    if (material < 0 || material >= materialCount() || radius < 0) return 0;
    int n = 0;
    for (int y = std::max(cy - radius, 0); y <= std::min(cy + radius, h_ - 1); ++y)
        for (int x = std::max(cx - radius, 0); x <= std::min(cx + radius, w_ - 1); ++x)
            if ((x - cx) * (x - cx) + (y - cy) * (y - cy) <= radius * radius) { set(x, y, material); ++n; }
    return n;
}

namespace {
struct Out {
    std::vector<uint8_t> b;
    void u8(uint8_t v) { b.push_back(v); }
    void u32(uint32_t v) { for (int i = 0; i < 4; ++i) b.push_back(uint8_t(v >> (8 * i))); }
    void u64(uint64_t v) { for (int i = 0; i < 8; ++i) b.push_back(uint8_t(v >> (8 * i))); }
    void f32(float v) { uint32_t u; std::memcpy(&u, &v, 4); u32(u); }
    void f64(double v) { uint64_t u; std::memcpy(&u, &v, 8); u64(u); }
};
struct In {
    const uint8_t* p; size_t n, at = 0; bool ok = true;
    bool need(size_t k) { if (!ok || n - at < k) { ok = false; return false; } return true; }
    uint8_t u8() { return need(1) ? p[at++] : uint8_t(0); }
    uint32_t u32() { if (!need(4)) return 0; uint32_t v = 0; for (int i = 0; i < 4; ++i) v |= uint32_t(p[at++]) << (8 * i); return v; }
    uint64_t u64() { if (!need(8)) return 0; uint64_t v = 0; for (int i = 0; i < 8; ++i) v |= uint64_t(p[at++]) << (8 * i); return v; }
    float f32() { uint32_t u = u32(); float v; std::memcpy(&v, &u, 4); return v; }
    double f64() { uint64_t u = u64(); double v; std::memcpy(&v, &u, 8); return v; }
};
}  // namespace

std::vector<uint8_t> CellWorld::save() const {
    Out o;
    o.b.reserve(mat_.size() * 27 + 1024);
    o.u8('D'); o.u8('3'); o.u8('P'); o.u8('C');
    o.u32(kSaveVersion);
    o.u32(uint32_t(w_)); o.u32(uint32_t(h_));
    o.u64(uint64_t(tick_)); o.u32(phases); o.u8(circuitDirty_ ? 1 : 0);
    o.f32(params.cellSize); o.f32(params.dt); o.f32(params.ambient); o.f32(params.heatSpeed); o.f32(params.pressureFlow);
    o.u32(uint32_t(params.pressurePasses)); o.u32(uint32_t(params.levelMoves)); o.u32(uint32_t(params.electricEvery)); o.u32(params.seed);
    o.u32(uint32_t(mats_.size()));
    for (const CellMaterial& m : mats_) { o.u32(uint32_t(m.name.size())); for (char ch : m.name) o.u8(uint8_t(ch)); }
    for (uint8_t v : mat_) o.u8(v);
    for (float v : temp_) o.f32(v);
    for (float v : amount_) o.f32(v);
    for (float v : acc_) o.f32(v);
    for (uint16_t v : life_) { o.u8(uint8_t(v)); o.u8(uint8_t(v >> 8)); }
    for (float v : cur_) o.f32(v);
    for (double v : volt_) o.f64(v);
    for (float v : moist_) o.f32(v);
    for (size_t i = 0; i < mat_.size(); ++i) { o.u8(aux_[i]); o.u8(carry_[i]); o.f32(carryTemp_[i]); o.f32(carryAmt_[i]); }
    for (uint16_t v : sig_) { o.u8(uint8_t(v)); o.u8(uint8_t(v >> 8)); }
    // v5: control channels, energy made, optimization mode and its rates, realistic mode
    for (float v : control_) o.f32(v);
    o.f64(energy_);
    o.u32(uint32_t(optimization_));
    o.u32(uint32_t(params.heatEvery)); o.u32(uint32_t(params.humidityEvery)); o.u32(uint32_t(params.levelEvery)); o.u32(uint32_t(params.gasEvery));
    o.u8(params.sleep ? 1 : 0); o.u8(params.realistic ? 1 : 0);
    return o.b;
}

bool CellWorld::load(const uint8_t* data, size_t size, std::string* error) {
    auto fail = [&](const char* why) { if (error) *error = why; return false; };
    if (!data) return fail("no data");
    In in{data, size};
    if (in.u8() != 'D' || in.u8() != '3' || in.u8() != 'P' || in.u8() != 'C' || !in.ok) return fail("not a D3 Physics cell field");
    const uint32_t version = in.u32();
    if (version < 1 || version > kSaveVersion) return fail("unknown format version");
    const size_t perCell = version == 1 ? 27 : (version == 2 ? 31 : (version == 3 ? 41 : 43));
    const size_t trailer = version >= 5 ? 16 * 4 + 8 + 4 + 16 + 2 : 0;
    const uint32_t w = in.u32(), h = in.u32();
    if (!in.ok || w == 0 || h == 0 || w > 16384 || h > 16384) return fail("bad field size");
    const uint64_t tick = in.u64(); const uint32_t ph = in.u32(); const bool dirtyCircuit = in.u8() != 0;
    CellParams pr = params;
    pr.cellSize = in.f32(); pr.dt = in.f32(); pr.ambient = in.f32(); pr.heatSpeed = in.f32(); pr.pressureFlow = in.f32();
    pr.pressurePasses = int(in.u32()); pr.levelMoves = int(in.u32()); pr.electricEvery = int(in.u32()); pr.seed = in.u32();
    // materials are matched by name: a file from an older version (fewer or reordered materials) loads
    const uint32_t fileMats = in.u32();
    if (!in.ok || fileMats == 0 || fileMats > 255) return fail("bad material table");
    std::vector<uint8_t> remap(256, 255);
    for (uint32_t k = 0; k < fileMats; ++k) {
        const uint32_t len = in.u32();
        if (!in.ok || len > 256 || !in.need(len)) return fail("bad material table");
        const int id = findMaterial(std::string(reinterpret_cast<const char*>(data + in.at), len));
        in.at += len;
        if (id < 0) return fail("the material table differs");
        remap[k] = uint8_t(id);
    }
    const size_t n = size_t(w) * size_t(h);
    if (!in.ok || size < in.at + trailer || (size - in.at - trailer) / perCell < n || size - in.at - trailer != n * perCell) return fail("the file is cut short or has extra bytes");
    for (size_t i = 0; i < n; ++i) if (data[in.at + i] >= fileMats) return fail("a cell names an unknown material");
    if (version >= 3) {  // loads of carriers and taps: material + 1, from the file's table too
        const size_t base = in.at + 31 * n;
        for (size_t i = 0; i < n; ++i) { const uint8_t c = data[base + 10 * i + 1]; if (c > fileMats) return fail("a carrier holds an unknown material"); }
    }
    // everything checked: nothing below can fail, so the world is never left half loaded
    w_ = int(w); h_ = int(h); params = pr; tick_ = long(tick); phases = ph & AllPhases; circuitDirty_ = dirtyCircuit;
    motion_.assign(n * 2, 0); movedRows_.assign(size_t(h_), 0); events_.clear();
    loadsSeen_ = signalsSeen_ = true;  // the file may hold any
    voltsSeen_ = true;
    electricListed_ = false; lookAt_.clear(); need_.clear(); gasKnown_ = false; levelKnown_ = false;
    mat_.resize(n); temp_.resize(n); amount_.resize(n); acc_.resize(n); life_.resize(n); cur_.resize(n); volt_.resize(n); moist_.assign(n, 0.0f);
    aux_.assign(n, 0); carry_.assign(n, 0); carryTemp_.assign(n, 0.0f); carryAmt_.assign(n, 0.0f); carryDone_.assign(n, 0); carryVisit_.assign(n, 0);
    machinesDirty_ = true; sig_.assign(n, 0); signalDirty_ = true;
    scratch_.assign(n, 0.0f); stamp_.assign(n, 0); label_.assign(n, 0);
    for (size_t i = 0; i < n; ++i) mat_[i] = remap[in.u8()];
    for (size_t i = 0; i < n; ++i) temp_[i] = in.f32();
    for (size_t i = 0; i < n; ++i) amount_[i] = in.f32();
    for (size_t i = 0; i < n; ++i) acc_[i] = in.f32();
    for (size_t i = 0; i < n; ++i) { uint16_t lo = in.u8(); life_[i] = uint16_t(lo | uint16_t(in.u8()) << 8); }
    for (size_t i = 0; i < n; ++i) cur_[i] = in.f32();
    for (size_t i = 0; i < n; ++i) volt_[i] = in.f64();
    if (version >= 2) for (size_t i = 0; i < n; ++i) moist_[i] = in.f32();
    if (version >= 3) for (size_t i = 0; i < n; ++i) {
        aux_[i] = in.u8();
        const uint8_t c = in.u8();
        carry_[i] = c ? uint8_t(remap[c - 1] + 1) : 0;
        carryTemp_[i] = in.f32(); carryAmt_[i] = in.f32();
    }
    if (version >= 4) for (size_t i = 0; i < n; ++i) { uint16_t lo = in.u8(); sig_[i] = uint16_t(lo | uint16_t(in.u8()) << 8); }
    if (version >= 5) {
        for (float& v : control_) v = in.f32();
        energy_ = in.f64();
        optimization_ = int(std::min(in.u32(), 4u));
        params.heatEvery = std::max(1, int(in.u32())); params.humidityEvery = std::max(1, int(in.u32()));
        params.levelEvery = std::max(1, int(in.u32())); params.gasEvery = std::max(1, int(in.u32()));
        params.sleep = in.u8() != 0; params.realistic = in.u8() != 0;
    }
    // what belongs to the old field
    blocked_.clear(); rad_.clear(); machineCells_.clear(); machinesDirty_ = true; lastSolve_ = -1;
    decayCount_ = 0;
    for (size_t i = 0; i < n; ++i) decayCount_ += mats_[mat_[i]].decay ? 1 : 0;
    dx0_ = 0; dy0_ = 0; dx1_ = w_ - 1; dy1_ = h_ - 1;  // the whole picture changed
    snapMat_.clear(); touchedNow_.clear(); awake_.clear();  // sleep starts over: everything awake
    return true;
}

bool CellWorld::takeDirty(int& x0, int& y0, int& x1, int& y1) {
    if (dx1_ < 0) return false;
    x0 = dx0_; y0 = dy0_; x1 = dx1_; y1 = dy1_;
    dx0_ = dy0_ = 1 << 30; dx1_ = dy1_ = -1;
    return true;
}

// ---------------------------------------------------------------- read-outs

int CellWorld::count(int material) const {
    int n = 0;
    for (uint8_t m : mat_) n += m == material;
    return n;
}
double CellWorld::mass() const {
    double s = 0, a = double(params.cellSize) * double(params.cellSize);
    for (size_t i = 0; i < mat_.size(); ++i) {
        const CellMaterial& m = mats_[mat_[i]];
        s += double(m.density) * (m.state == State::Gas ? double(amount_[i]) : 1.0) * a;
    }
    return s;
}
double CellWorld::heatEnergy() const {
    double s = 0, a = double(params.cellSize) * double(params.cellSize);
    for (size_t i = 0; i < mat_.size(); ++i) s += double(cellHeat(mat_[i])) * double(temp_[i]) * a;
    return s;
}
uint64_t CellWorld::stateHash() const {
    StateHash h;
    for (size_t i = 0; i < mat_.size(); ++i) { h.u8(mat_[i]); h.f32(temp_[i]); h.f32(amount_[i]); h.f32(acc_[i]); h.u32(life_[i]); }
    bool wet = false;
    for (float v : moist_) if (v != 0) { wet = true; break; }
    if (wet) for (float v : moist_) h.f32(v);  // a dry world hashes as it did before humidity existed
    bool carriers = false;
    for (size_t i = 0; i < aux_.size() && !carriers; ++i) carriers = aux_[i] != 0 || carry_[i] != 0;
    if (carriers) for (size_t i = 0; i < aux_.size(); ++i) { h.u8(aux_[i]); h.u8(carry_[i]); if (carry_[i]) { h.f32(carryTemp_[i]); h.f32(carryAmt_[i]); } }
    bool signals = false;
    for (uint16_t v : sig_) if (v) { signals = true; break; }
    if (signals) for (uint16_t v : sig_) h.u32(v);  // a world without live signals hashes as before
    h.u64(uint64_t(tick_));
    return h.value();
}

void CellWorld::registerProperties(PropertyRegistry& reg, const std::string& prefix) {
    using O = PropOrigin;
    reg.addFloat(prefix + "cellSize", &params.cellSize, "m", 1e-4, 10, "Side of one cell", O::Exact, PropAccess::BeforeStart);
    reg.addFloat(prefix + "dt", &params.dt, "s", 1e-4, 1, "Time per tick", O::Exact);
    reg.addFloat(prefix + "ambient", &params.ambient, "K", 1, 5000, "Temperature of new cells; reference for pressure", O::Measured);
    reg.addFloat(prefix + "heatSpeed", &params.heatSpeed, "1", 0, 1000, "Multiplier of heat conduction; 1 = physical, larger = faster play", O::Tuned);
    reg.addFloat(prefix + "pressureFlow", &params.pressureFlow, "1", 0, 0.25, "Share of a pressure difference evened out per tick", O::Tuned);
    reg.addReadOnly(prefix + "stats/ticks", PropType::Int, "1", "Ticks simulated", [this] { return double(tick_); });
    reg.addReadOnly(prefix + "stats/mass", PropType::Float, "kg/m", "Mass of all cells per metre of depth", [this] { return mass(); });
    reg.addReadOnly(prefix + "stats/heatEnergy", PropType::Float, "J/m", "Heat content of all cells per metre of depth", [this] { return heatEnergy(); });
    for (size_t i = 0; i < mats_.size(); ++i) {
        std::string base = prefix + "material/" + mats_[i].name + "/";
        reg.addFloat(base + "density", &mats_[i].density, "kg/m^3", 1e-3, 1e5, "Density", O::Measured);
        reg.addFloat(base + "heatCapacity", &mats_[i].heatCapacity, "J/(kg*K)", 1, 1e5, "Specific heat capacity", O::Measured);
        reg.addFloat(base + "conductivity", &mats_[i].conductivity, "W/(m*K)", 0, 1e4, "Heat conductivity", O::Measured);
        if (mats_[i].burnTo >= 0) reg.addFloat(base + "igniteAt", &mats_[i].igniteAt, "K", 0, 1e5, "Ignition temperature", O::Tuned);
    }
}

}  // namespace d3::phys::cells
