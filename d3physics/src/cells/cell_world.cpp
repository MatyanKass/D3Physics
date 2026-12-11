#include "d3/physics/cells/cell_world.h"

#include <algorithm>
#include <cmath>
#include <cstring>

#include "d3/core/parallel.h"

#include "d3/core/hash.h"

namespace d3::phys::cells {

namespace {
inline bool isConductor(const CellMaterial& m) { return m.resistivity > 0 || m.terminal == m.terminal; }
inline bool isTerminal(const CellMaterial& m) { return m.terminal == m.terminal; }
}  // namespace

CellWorld::CellWorld(int width, int height) : w_(width), h_(height) {
    size_t n = size_t(width) * size_t(height);
    mat_.assign(n, 0);
    temp_.assign(n, params.ambient);
    amount_.assign(n, 1.0f);
    cur_.assign(n, 0.0f);
    scratch_.assign(n, 0.0f);
    acc_.assign(n, 0.0f);
    moist_.assign(n, 0.0f);
    motion_.assign(n * 2, 0);
    volt_.assign(n, 0.0);
    life_.assign(n, 0);
    stamp_.assign(n, 0);
    label_.assign(n, 0);
}

int CellWorld::addMaterial(const CellMaterial& m) {
    if (mats_.size() >= 255) return -1;
    mats_.push_back(m);
    size_t n = mats_.size();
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
    rules_.push_back(r);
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
}

void CellWorld::setHumidity(int x, int y, float h) {
    if (!inside(x, y)) return;
    size_t i = idx(x, y);
    moist_[i] = mats_[mat_[i]].porosity > 0 ? std::clamp(h, 0.0f, 1.0f) : 0.0f;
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
    std::fill(scratch_.begin(), scratch_.end(), 0.0f);  // change of water volume per cell, m^3 water per m^3 cell (heat leaves its own values here)
    const float rate = 0.02f;            // liquid into pores: share of the empty pores filled per tick (x4)
    const float drySpeed = 0.002f;       // per tick per 100 K above boiling, and in dry air at room temperature / 50
    porosityOf_.resize(nm); wetsOf_.resize(nm);
    for (size_t m = 0; m < nm; ++m) { porosityOf_[m] = mats_[m].porosity; wetsOf_[m] = mats_[m].wets; }
    const float* por = porosityOf_.data();
    const uint8_t* wet = wetsOf_.data();
    auto porous = [&](size_t i) { return por[mat_[i]]; };
    // A pair exchanges water only if one side is a wetting liquid or holds water: dry porous
    // cells next to dry porous cells or to anything else move nothing (d = 0 exactly).
    auto active = [&](size_t i) { return wet[mat_[i]] || moist_[i] != 0.0f; };
    for (int y = 0; y < h_; ++y)
        for (int x = 0; x < w_; ++x) {
            const size_t i = idx(x, y);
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
    const float boil = 373.15f, latent = 2.26e6f, rhoW = 1000.0f;
    for (size_t i = 0; i < mat_.size(); ++i) {
        if (scratch_[i] == 0.0f && moist_[i] == 0.0f) continue;  // dry and nothing came in: nothing to do
        const CellMaterial& m = mats_[mat_[i]];
        if (m.wets) {
            if (scratch_[i] != 0) { amount_[i] += scratch_[i]; if (amount_[i] <= 0) become(i, 0); }
            continue;
        }
        if (m.porosity <= 0) continue;
        float water = moist_[i] * m.porosity + scratch_[i];  // m^3 of water per m^3 of cell
        // drying: fast above boiling, slowly at the surface otherwise
        float dry = 0;
        if (temp_[i] > boil) dry = drySpeed * (temp_[i] - boil) / 100.0f * m.porosity;
        else {
            const int y = int(i / size_t(w_)), x = int(i % size_t(w_));
            if (inside(x, y + 1) && mats_[mat_[idx(x, y + 1)]].state == State::Gas)
                dry = drySpeed / 50.0f * std::max(temp_[i] - 273.15f, 0.0f) / 20.0f * m.porosity;
        }
        dry = std::min(dry, std::max(water, 0.0f));
        if (dry > 0) {
            water -= dry;
            temp_[i] -= dry * rhoW * latent / cellHeat(mat_[i]);
        }
        moist_[i] = std::clamp(water / m.porosity, 0.0f, 1.0f);
    }
    std::fill(scratch_.begin(), scratch_.end(), 0.0f);
}

uint32_t CellWorld::rnd(int x, int y, uint32_t salt) const {
    uint32_t h = uint32_t(x) * 0x9E3779B1u ^ uint32_t(y) * 0x85EBCA77u ^ uint32_t(tick_) * 0xC2B2AE3Du ^ (params.seed + salt) * 0x27D4EB2Fu;
    h ^= h >> 15; h *= 0x2C1B3C6Du; h ^= h >> 12; h *= 0x297A2D39u; h ^= h >> 15;
    return h;
}

void CellWorld::become(size_t i, int material) {
    const CellMaterial& oldM = mats_[mat_[i]];
    const CellMaterial& newM = mats_[size_t(material)];
    if (isConductor(oldM) || isConductor(newM)) circuitDirty_ = true;
    if (newM.state == State::Gas && oldM.state != State::Gas) amount_[i] = newM.bornAmount;
    if (newM.wets && !oldM.wets) amount_[i] = 1.0f;  // a fresh liquid cell holds one cell of water
    if (mat_[i] != uint8_t(material)) {
        dirty(i);
        const int y = int(i / size_t(w_)), x = int(i - size_t(y) * size_t(w_));
        if (x >= fx0_ && x <= fx1_ && y >= fy0_ && y <= fy1_) events_.push_back({x, y, int(mat_[i]), material});
    }
    mat_[i] = uint8_t(material);
    if (newM.porosity <= 0) moist_[i] = 0;
    life_[i] = uint16_t(newM.life);
    acc_[i] = 0;
    if (temp_[i] < newM.bornTemperature) temp_[i] = newM.bornTemperature;
}

void CellWorld::set(int x, int y, int material) { set(x, y, material, params.ambient); }
void CellWorld::set(int x, int y, int material, float t) {
    if (!inside(x, y)) return;
    size_t i = idx(x, y);
    if (isConductor(mats_[mat_[i]]) || isConductor(mats_[size_t(material)])) circuitDirty_ = true;
    if (mat_[i] != uint8_t(material)) dirty(i);
    mat_[i] = uint8_t(material);
    temp_[i] = std::max(t, mats_[size_t(material)].bornTemperature);
    moist_[i] = 0;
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

void CellWorld::setPressure(int x, int y, float atm) {
    if (!inside(x, y)) return;
    size_t i = idx(x, y);
    if (mats_[mat_[i]].state != State::Gas || atm < 0) return;
    amount_[i] = atm * params.ambient / temp_[i];
}

float CellWorld::pressure(int x, int y) const {
    size_t i = idx(x, y);
    return mats_[mat_[i]].state == State::Gas ? amount_[i] * temp_[i] / params.ambient : 0.0f;
}

void CellWorld::swapCells(size_t a, size_t b) {
    if (isConductor(mats_[mat_[a]]) || isConductor(mats_[mat_[b]])) circuitDirty_ = true;
    if (mat_[a] != mat_[b]) { dirty(a); dirty(b); }
    std::swap(mat_[a], mat_[b]);
    std::swap(temp_[a], temp_[b]);
    std::swap(amount_[a], amount_[b]);
    std::swap(life_[a], life_[b]);
    std::swap(acc_[a], acc_[b]);
    std::swap(moist_[a], moist_[b]);
    if (inMove_) { wakeAround(a); wakeAround(b); }
    {   // what is now at a came from b and vice versa; moves in one tick add up
        const int ya = int(a / size_t(w_)), xa = int(a - size_t(ya) * size_t(w_));
        const int yb = int(b / size_t(w_)), xb = int(b - size_t(yb) * size_t(w_));
        int8_t* ma = &motion_[a * 2]; int8_t* mb = &motion_[b * 2];
        const int adx = mb[0] + (xb - xa), ady = mb[1] + (yb - ya), bdx = ma[0] + (xa - xb), bdy = ma[1] + (ya - yb);
        auto put = [](int8_t* m, int dx, int dy) {
            if (dx < -8 || dx > 8 || dy < -8 || dy > 8) { m[0] = 0; m[1] = 0; } else { m[0] = int8_t(dx); m[1] = int8_t(dy); }
        };
        put(ma, adx, ady); put(mb, bdx, bdy);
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
    if (!params.sleep) { restless_.assign(nt, 0); return; }
    if (fresh) {
        snapMat_.assign(mat_.begin(), mat_.end()); snapTemp_.assign(temp_.begin(), temp_.end()); snapAmt_.assign(amount_.begin(), amount_.end());
        snapBlk_.assign(n, 0);
        restless_.assign(nt, 0);
        return;  // all awake
    }
    changedTile_.assign(nt, 0);
    if (zeroRowBytes_.size() != size_t(w_)) zeroRowBytes_.assign(size_t(w_), 0);
    const uint8_t* blk = blocked_.empty() ? nullptr : blocked_.data();
    for (int y = 0; y < h_; ++y) {
        const size_t row = size_t(y) * size_t(w_), W = size_t(w_);
        const int ty = y / kTile;
        // most rows of a quiet field are unchanged: one compare per array for the whole row first
        if (std::memcmp(&mat_[row], &snapMat_[row], W) == 0 && std::memcmp(&temp_[row], &snapTemp_[row], W * sizeof(float)) == 0 &&
            std::memcmp(&amount_[row], &snapAmt_[row], W * sizeof(float)) == 0 &&
            (blk ? std::memcmp(blk + row, &snapBlk_[row], W) == 0 : std::memcmp(&snapBlk_[row], &zeroRowBytes_[0], W) == 0))
            continue;
        for (int tx = 0; tx < tilesX_; ++tx) {
            const size_t a = row + size_t(tx * kTile), b = row + size_t(std::min((tx + 1) * kTile, w_));
            bool diff = std::memcmp(&mat_[a], &snapMat_[a], b - a) != 0 || std::memcmp(&temp_[a], &snapTemp_[a], (b - a) * sizeof(float)) != 0 ||
                        std::memcmp(&amount_[a], &snapAmt_[a], (b - a) * sizeof(float)) != 0;
            if (blk) diff = diff || std::memcmp(blk + a, &snapBlk_[a], b - a) != 0;
            else for (size_t i = a; i < b && !diff; ++i) diff = snapBlk_[i] != 0;
            if (diff) {
                changedTile_[size_t(ty * tilesX_ + tx)] = 1;
                std::memcpy(&snapMat_[a], &mat_[a], b - a);
                std::memcpy(&snapTemp_[a], &temp_[a], (b - a) * sizeof(float));
                std::memcpy(&snapAmt_[a], &amount_[a], (b - a) * sizeof(float));
                if (blk) std::memcpy(&snapBlk_[a], blk + a, b - a); else std::memset(&snapBlk_[a], 0, b - a);
            }
        }
    }
    for (int ty = 0; ty < tilesY_; ++ty)
        for (int tx = 0; tx < tilesX_; ++tx) {
            bool on = restless_[size_t(ty * tilesX_ + tx)] != 0;
            for (int b = std::max(ty - 1, 0); b <= std::min(ty + 1, tilesY_ - 1) && !on; ++b)
                for (int a = std::max(tx - 1, 0); a <= std::min(tx + 1, tilesX_ - 1) && !on; ++a) on = changedTile_[size_t(b * tilesX_ + a)] != 0;
            awake_[size_t(ty * tilesX_ + tx)] = on;
        }
    std::fill(restless_.begin(), restless_.end(), 0);
}

int CellWorld::awakeTiles() const {
    int n = 0;
    for (uint8_t a : awake_) n += a;
    return n;
}

void CellWorld::move() {
    const uint32_t now = uint32_t(tick_ + 1);
    const bool flip = (tick_ & 1) != 0;
    prepareSleep();
    inMove_ = params.sleep;
    const uint8_t* awake = awake_.data();
    const int tw = tilesX_;
    auto asleep = [&](int x, int y) { return !awake[size_t((y / kTile) * tw + x / kTile)]; };
    // value of xi that makes the loop's ++xi land on the first cell past x's tile in scan order
    auto skipTile = [&](int x) { return flip ? w_ - 1 - (x / kTile) * kTile : std::min((x / kTile + 1) * kTile, w_) - 1; };
    // can the cell at i (powder or liquid) take the place of the cell at j?
    const uint8_t* blk = blocked_.empty() ? nullptr : blocked_.data();
    auto yields = [&](size_t i, size_t j) {
        if (stamp_[j] == now) return false;
        if (blk && blk[j]) return false;
        const CellMaterial& a = mats_[mat_[i]];
        const CellMaterial& b = mats_[mat_[j]];
        if (b.state == State::Gas) return true;
        return b.state == State::Liquid && b.density < a.density;
    };
    for (int y = 0; y < h_; ++y)
        for (int xi = 0; xi < w_; ++xi) {
            int x = flip ? w_ - 1 - xi : xi;
            if (asleep(x, y)) { xi = skipTile(x); continue; }  // the rest of this tile's span in the row
            size_t i = idx(x, y);
            if (stamp_[i] == now) continue;
            if (blk && blk[i]) continue;
            const CellMaterial& m = mats_[mat_[i]];
            if (m.state != State::Powder && m.state != State::Liquid) continue;
            if (y > 0 && yields(i, idx(x, y - 1))) { swapCells(i, idx(x, y - 1)); continue; }
            int dir = (rnd(x, y, 1) & 1) ? 1 : -1;
            bool moved = false;
            if (y > 0 && !(m.state == State::Powder && moist_[i] > 0.3f))  // wet sand holds its shape
                for (int k = 0; k < 2 && !moved; ++k, dir = -dir) {
                    int nx = x + dir;
                    // slide diagonally only past a free corner, so piles keep their slope
                    if (nx < 0 || nx >= w_ || !yields(i, idx(nx, y - 1)) || !yields(i, idx(nx, y))) continue;
                    swapCells(i, idx(nx, y - 1));
                    moved = true;
                }
            if (moved || m.state != State::Liquid) continue;
            for (int k = 0; k < 2 && !moved; ++k, dir = -dir) {
                int best = x;
                for (int s = 1; s <= m.flow; ++s) {
                    int nx = x + dir * s;
                    if (nx < 0 || nx >= w_ || !yields(i, idx(nx, y))) break;
                    best = nx;
                    if (y > 0 && yields(i, idx(nx, y - 1))) break;  // an edge: stop above the drop
                }
                if (best != x) { swapCells(i, idx(best, y)); moved = true; }
            }
        }
    // gases: lighter rises through heavier; different gases mix sideways now and then
    const float amb = params.ambient;
    for (int y = h_ - 2; y >= 0; --y)
        for (int xi = 0; xi < w_; ++xi) {
            int x = flip ? w_ - 1 - xi : xi;
            if (asleep(x, y)) { xi = skipTile(x); continue; }  // the rest of this tile's span in the row
            size_t i = idx(x, y);
            const CellMaterial& m = mats_[mat_[i]];
            if (m.state != State::Gas) continue;
            if (blk && (blk[i] || blk[idx(x, y + 1)])) continue;
            size_t up = idx(x, y + 1);
            const CellMaterial& u = mats_[mat_[up]];
            // a bubble rises through liquid, even one that was just pushed aside by the
            // liquid (liquid falling into gas is not enough: a tall thin film of air gets
            // refilled from the sides before the liquid above can drop into it)
            if (u.state == State::Liquid && stamp_[up] != now) { swapCells(i, up); continue; }
            if (stamp_[i] == now) continue;
            if (u.state == State::Gas && stamp_[up] != now && mat_[up] == mat_[i] && amount_[up] == amount_[i] && temp_[up] == temp_[i]) {
                // same gas in the same state above: the density test below cannot swap; fall through
            } else if (u.state == State::Gas && stamp_[up] != now) {
                float mine = m.density * amount_[i] * amb / temp_[i], theirs = u.density * amount_[up] * amb / temp_[up];
                if (mine * 1.02f < theirs) { swapCells(i, up); continue; }
            }
            {   // nothing below can happen without a liquid beside a covered cell or a different gas beside:
                // skip the hash (it has no side effects, so the result is the same bit for bit)
                const bool covered = u.state != State::Gas && u.state != State::Liquid;
                bool possible = false;
                for (int sx = x - 1; sx <= x + 1 && !possible; sx += 2) {
                    if (sx < 0 || sx >= w_) continue;
                    const size_t s = idx(sx, y);
                    const State st = mats_[mat_[s]].state;
                    possible = (covered && st == State::Liquid) || (st == State::Gas && mat_[s] != mat_[i]);
                }
                if (!possible) continue;
                restless_[size_t((y / kTile) * tw + x / kTile)] = 1;  // may act at random later: keep visiting
            }
            uint32_t r = rnd(x, y, 2);
            // a bubble under a ceiling slides sideways through the liquid until it finds a way up;
            // without this an air pocket under a divider cuts a U-tube in two for ever
            if (u.state != State::Gas && u.state != State::Liquid) {
                int bx = x + ((r & 16) ? 1 : -1);
                if (bx >= 0 && bx < w_) {
                    size_t side = idx(bx, y);
                    if (stamp_[side] != now && !(blk && blk[side]) && mats_[mat_[side]].state == State::Liquid) { swapCells(i, side); continue; }
                }
            }
            if ((r & 7) != 0) continue;
            int nx = x + ((r & 8) ? 1 : -1);
            if (nx < 0 || nx >= w_) continue;
            size_t side = idx(nx, y);
            if (stamp_[side] != now && !(blk && blk[side]) && mats_[mat_[side]].state == State::Gas && mat_[side] != mat_[i]) swapCells(i, side);
        }
    inMove_ = false;
}

// Communicating vessels. A cell automaton has no pressure inside a liquid, so water would
// never rise in the second arm of a U-tube. For every connected body of one liquid the
// highest surface cells are moved onto the lowest surface cells until the surfaces are
// within one cell of each other (at most levelMoves cells per body per tick).
void CellWorld::levelLiquids() {
    if (params.levelMoves <= 0) return;
    ++labelNow_;
    for (int y0 = 0; y0 < h_; ++y0)
        for (int x0 = 0; x0 < w_; ++x0) {
            size_t s = idx(x0, y0);
            if (label_[s] == labelNow_ || mats_[mat_[s]].state != State::Liquid) continue;
            uint8_t liquid = mat_[s];
            const float rho = mats_[liquid].density;
            // free surface: gas above, or a lighter liquid floating on top (oil on water)
            auto lighter = [&](size_t j) {
                const CellMaterial& o = mats_[mat_[j]];
                return o.state == State::Gas || (o.state == State::Liquid && o.density < rho);
            };
            queue_.clear(); tops_.clear();
            queue_.push_back(int(s));
            label_[s] = labelNow_;
            for (size_t q = 0; q < queue_.size(); ++q) {
                int i = queue_[q], x = i % w_, y = i / w_;
                if (y + 1 < h_ && lighter(size_t(i + w_))) tops_.emplace_back(y, x);
                const int nb[4] = {x > 0 ? i - 1 : -1, x + 1 < w_ ? i + 1 : -1, y > 0 ? i - w_ : -1, y + 1 < h_ ? i + w_ : -1};
                for (int j : nb)
                    if (j >= 0 && label_[size_t(j)] != labelNow_ && mat_[size_t(j)] == liquid) { label_[size_t(j)] = labelNow_; queue_.push_back(j); }
            }
            if (tops_.size() < 2) continue;
            std::sort(tops_.begin(), tops_.end());
            size_t lo = 0, hi = tops_.size() - 1;
            for (int moved = 0; moved < params.levelMoves && lo < hi; ++moved, ++lo, --hi) {
                if (tops_[hi].first <= tops_[lo].first + 1) break;
                size_t from = idx(tops_[hi].second, tops_[hi].first), to = idx(tops_[lo].second, tops_[lo].first + 1);
                if (!lighter(to) || mat_[from] != liquid || (!blocked_.empty() && blocked_[to])) continue;
                swapCells(from, to);
            }
        }
}

// ---------------------------------------------------------------- pressure, heat

void CellWorld::flowPressure() {
    // Pressure flows between neighbouring gas cells. Per pass: the flow over every horizontal
    // link (H) and every upward link (V) is computed from the old amounts, then each cell takes
    // ((0 + from below) + from the left) - to the right - upwards: the order in which a plain scan
    // over the cells adds them up, so the result is the same bit for bit as that scan. Links between
    // equal pressures or with a non-gas end carry +0 or -0, which changes no sum (s + -0 == s, and
    // +0 + -0 == +0); written without branches so the compiler vectorises it. Rows whose links were all balanced,
    // with balanced neighbours, stay balanced and are not visited. Both steps run in bands of rows.
    const float k = std::min(params.pressureFlow, 0.25f);
    const size_t n = mat_.size();
    const size_t W = size_t(w_);
    gas_.resize(n);
    for (size_t i = 0; i < n; ++i) gas_[i] = mats_[mat_[i]].state == State::Gas;
    rowLive_.assign(size_t(h_), 1);
    rowHit_.assign(size_t(h_), 0);
    vflow_.assign(n, 0.0f);
    zeroRow_.assign(W, 0.0f);
    std::fill(scratch_.begin(), scratch_.end(), 0.0f);  // used as H
    float* H = scratch_.data();
    float* V = vflow_.data();
    const float* A = amount_.data();
    const float* T = temp_.data();
    const uint8_t* G = gas_.data();
    const int threads = params.threads <= 0 ? hardwareThreads() : params.threads;
    const int bands = std::max(1, std::min(threads, h_ / 16));
    auto links = [&](int bi) {
        const int y0 = bi * h_ / bands, y1 = (bi + 1) * h_ / bands;
        for (int y = y0; y < y1; ++y) {
            const size_t row = size_t(y) * W;
            float* h = H + row;
            float* v = V + row;
            if (!rowLive_[size_t(y)]) {
                rowHit_[size_t(y)] = 0;
                std::fill(h, h + W, 0.0f);
                std::fill(v, v + W, 0.0f);
                continue;
            }
            int hit = 0;
            const float* a = A + row; const float* t = T + row; const uint8_t* g = G + row;
            for (size_t x = 0; x + 1 < W; ++x) {
                const float pa = a[x] * t[x], pb = a[x + 1] * t[x + 1];
                const int both = int(g[x] & g[x + 1]);
                const float d = k * (pa - pb) / (t[x] + t[x + 1]);  // temperatures are > 0: finite
                h[x] = d * float(both);  // not gas on both sides: +-0, which no sum notices
                hit |= both & int(pa != pb);
            }
            h[W - 1] = 0.0f;
            if (y + 1 < h_) {
                const float* au = a + W; const float* tu = t + W; const uint8_t* gu = g + W;
                for (size_t x = 0; x < W; ++x) {
                    const float pa = a[x] * t[x], pb = au[x] * tu[x];
                    const int both = int(g[x] & gu[x]);
                    const float d = k * (pa - pb) / (t[x] + tu[x]);
                    v[x] = d * float(both);
                    hit |= both & int(pa != pb);
                }
            } else {
                std::fill(v, v + W, 0.0f);
            }
            rowHit_[size_t(y)] = uint8_t(hit != 0);
        }
    };
    auto apply = [&](int bi) {
        const int y0 = bi * h_ / bands, y1 = (bi + 1) * h_ / bands;
        for (int y = y0; y < y1; ++y) {
            const bool touched = rowHit_[size_t(y)] || (y > 0 && rowHit_[size_t(y - 1)]);
            if (!touched) continue;
            const size_t row = size_t(y) * W;
            float* am = amount_.data() + row;
            const float* h = H + row;
            const float* v = V + row;
            // y = 0 has no link from below: a row of zeros takes its place (0 + 0 == the 0 we start from)
            const float* vb = y > 0 ? V + row - W : zeroRow_.data();
            {
                float s = 0.0f;
                s += vb[0];
                s -= h[0];
                s -= v[0];
                am[0] += s;
            }
            for (size_t x = 1; x < W; ++x) {
                float s = 0.0f;
                s += vb[x];
                s += h[x - 1];
                s -= h[x];
                s -= v[x];
                am[x] += s;
            }
        }
    };
    for (int pass = 0; pass < params.pressurePasses; ++pass) {
        parallelFor(bands, threads, links);
        bool any = false;
        for (int y = 0; y < h_; ++y) any = any || rowHit_[size_t(y)];
        if (!any) break;
        parallelFor(bands, threads, apply);
        for (int y = 0; y < h_; ++y)
            rowLive_[size_t(y)] = rowHit_[size_t(y)] || (y > 0 && rowHit_[size_t(y - 1)]) || (y + 1 < h_ && rowHit_[size_t(y + 1)]);
    }
    std::fill(scratch_.begin(), scratch_.end(), 0.0f);
}

void CellWorld::conduct() {
    std::fill(scratch_.begin(), scratch_.end(), 0.0f);
    const float base = params.dt * params.heatSpeed / (params.cellSize * params.cellSize);
    // J/m^3 moved from b to a over one link
    auto flow = [&](size_t a, size_t b) {
        float dT = temp_[b] - temp_[a];
        if (dT == 0) return 0.0f;
        const CellMaterial& ma = mats_[mat_[a]];
        const CellMaterial& mb = mats_[mat_[b]];
        float ks = ma.conductivity + mb.conductivity;
        if (ks <= 0) return 0.0f;
        float f = base * 2.0f * ma.conductivity * mb.conductivity / ks;  // harmonic mean: the worse conductor decides
        float cap = 0.2f * std::min(ma.density * ma.heatCapacity, mb.density * mb.heatCapacity);  // stability of the explicit step
        if (f > cap) f = cap;
        return f * dT;
    };
    const int threads = params.threads <= 0 ? hardwareThreads() : params.threads;
    const int bands = std::max(1, std::min(threads, h_ / 16));
    // Bands of rows; sums are built in the order of a full scan (see flowPressure).
    auto band = [&](int bi) {
        const int y0 = bi * h_ / bands, y1 = (bi + 1) * h_ / bands;
        if (y0 > 0) {
            const size_t below = size_t(y0 - 1) * size_t(w_), row = size_t(y0) * size_t(w_);
            for (int x = 0; x < w_; ++x) {
                float e = flow(below + size_t(x), row + size_t(x));
                if (e != 0.0f) scratch_[row + size_t(x)] -= e;
            }
        }
        for (int y = y0; y < y1; ++y) {
            const size_t row = size_t(y) * size_t(w_);
            const bool shared = y + 1 == y1;
            for (int x = 0; x < w_; ++x) {
                const size_t a = row + size_t(x);
                if (x + 1 < w_) { float e = flow(a, a + 1); if (e != 0.0f) { scratch_[a] += e; scratch_[a + 1] -= e; } }
                if (y + 1 < h_) { float e = flow(a, a + size_t(w_)); if (e != 0.0f) { scratch_[a] += e; if (!shared) scratch_[a + size_t(w_)] -= e; } }
            }
        }
        // a band's rows are complete once it and the band below have run: apply after the join
    };
    parallelFor(bands, threads, band);
    parallelFor(bands, threads, [&](int bi) {
        const size_t i0 = size_t(bi * h_ / bands) * size_t(w_), i1 = size_t((bi + 1) * h_ / bands) * size_t(w_);
        for (size_t i = i0; i < i1; ++i)
            if (scratch_[i] != 0) temp_[i] += scratch_[i] / cellHeat(mat_[i]);
    });
}

// ---------------------------------------------------------------- electricity

void CellWorld::electric() {
    if (!circuitDirty_ && (tick_ % std::max(params.electricEvery, 1)) != 0) return;
    const int period = std::max(params.electricEvery, 1);
    // unknowns: conductor cells that are not battery poles
    nodes_.clear();
    bool anyTerminal = false;
    for (size_t i = 0; i < mat_.size(); ++i) {
        const CellMaterial& m = mats_[mat_[i]];
        if (!isConductor(m)) { volt_[i] = 0; cur_[i] = 0; continue; }
        if (isTerminal(m)) { volt_[i] = double(m.terminal); anyTerminal = true; }
        else nodes_.push_back(int(i));
    }
    circuitDirty_ = false;
    if (!anyTerminal || nodes_.empty()) {
        for (int i : nodes_) { volt_[size_t(i)] = 0; cur_[size_t(i)] = 0; }
        return;
    }
    const double dx = double(params.cellSize);
    auto res = [&](size_t i) { const CellMaterial& m = mats_[mat_[i]]; return double(m.resistivity > 0 ? m.resistivity : 1e-8f) / dx; };
    auto cond = [&](size_t a, size_t b) { return 2.0 / (res(a) + res(b)); };
    auto forNeighbours = [&](size_t i, auto&& fn) {
        int x = int(i % size_t(w_)), y = int(i / size_t(w_));
        if (x > 0 && isConductor(mats_[mat_[i - 1]])) fn(i - 1);
        if (x + 1 < w_ && isConductor(mats_[mat_[i + 1]])) fn(i + 1);
        if (y > 0 && isConductor(mats_[mat_[i - size_t(w_)]])) fn(i - size_t(w_));
        if (y + 1 < h_ && isConductor(mats_[mat_[i + size_t(w_)]])) fn(i + size_t(w_));
    };
    // Kirchhoff at every unknown cell: sum g (V_i - V_n) = 0. Conjugate gradients with a
    // diagonal preconditioner, fixed order of sums, at most `cap` iterations.
    size_t n = nodes_.size();
    cgX_.assign(mat_.size(), 0.0); cgR_.assign(mat_.size(), 0.0); cgP_.assign(mat_.size(), 0.0);
    cgAp_.assign(mat_.size(), 0.0); cgDiag_.assign(mat_.size(), 0.0);
    double bb = 0;
    for (int ni : nodes_) {
        size_t i = size_t(ni);
        double diag = 0, b = 0;
        forNeighbours(i, [&](size_t j) {
            double g = cond(i, j);
            diag += g;
            if (isTerminal(mats_[mat_[j]])) b += g * volt_[j];
        });
        cgDiag_[i] = diag > 0 ? diag : 1.0;
        cgR_[i] = b;  // x = 0, so r = b
        bb += b * b;
    }
    if (bb > 0) {
        double rz = 0;
        for (int ni : nodes_) { size_t i = size_t(ni); cgP_[i] = cgR_[i] / cgDiag_[i]; rz += cgR_[i] * cgP_[i]; }
        size_t cap = std::min<size_t>(n + 8, 4000);
        for (size_t it = 0; it < cap; ++it) {
            double pAp = 0;
            for (int ni : nodes_) {
                size_t i = size_t(ni);
                double s = 0;
                forNeighbours(i, [&](size_t j) {
                    double g = cond(i, j);
                    s += g * cgP_[i];
                    if (!isTerminal(mats_[mat_[j]])) s -= g * cgP_[j];
                });
                cgAp_[i] = s;
                pAp += cgP_[i] * s;
            }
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
    const double vol = dx * dx * dx, heatTime = double(params.dt) * period;
    for (size_t i = 0; i < mat_.size(); ++i) {
        if (!isConductor(mats_[mat_[i]])) continue;
        double flow = 0, power = 0;
        forNeighbours(i, [&](size_t j) {
            double g = cond(i, j), dv = volt_[i] - volt_[j];
            flow += std::fabs(g * dv);
            power += 0.5 * g * dv * dv;  // each link's heat is shared by its two cells
        });
        cur_[i] = float(0.5 * flow);
        if (!isTerminal(mats_[mat_[i]]) && power > 0) temp_[i] += float(power * heatTime / (vol * double(cellHeat(mat_[i]))));
    }
}

// ---------------------------------------------------------------- matter

void CellWorld::matter() {
    const size_t nm = mats_.size();
    // quiet materials: no life time, no phase change, no burning, in no contact rule; a quiet
    // cell does nothing here and every rule pair it is in needs its own material, so it is skipped
    quiet_.assign(nm, 0);
    for (size_t m = 0; m < nm; ++m) {
        const CellMaterial& q = mats_[m];
        bool calm = q.life <= 0 && q.hotTo < 0 && q.coldTo < 0 && q.burnTo < 0;
        for (size_t o = 0; o < nm && calm; ++o) calm = ruleOf_[m * nm + o] < 0 && ruleOf_[o * nm + m] < 0;
        quiet_[m] = calm;
    }
    for (int y = 0; y < h_; ++y)
        for (int x = 0; x < w_; ++x) {
            size_t i = idx(x, y);
            if (quiet_[mat_[i]]) continue;
            {
                const CellMaterial& m = mats_[mat_[i]];
                if (m.life > 0) {
                    if (life_[i] == 0) { become(i, m.decayTo >= 0 ? m.decayTo : 0); continue; }
                    --life_[i];
                }
            }
            // phase changes with a latent-heat plateau: the cell waits at the transition
            // temperature until it has taken in (or given up) the latent heat
            {
                const CellMaterial& m = mats_[mat_[i]];
                if (m.hotTo >= 0 && temp_[i] > m.hotAt) {
                    if (acc_[i] < 0) acc_[i] = 0;
                    acc_[i] += (temp_[i] - m.hotAt) * m.heatCapacity;
                    temp_[i] = m.hotAt;
                    if (acc_[i] >= m.latent) { become(i, m.hotTo); continue; }
                } else if (m.coldTo >= 0 && temp_[i] < m.coldAt) {
                    if (acc_[i] > 0) acc_[i] = 0;
                    acc_[i] += (temp_[i] - m.coldAt) * m.heatCapacity;
                    temp_[i] = m.coldAt;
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
                        if (inside(nx[k], ny[k]) && mats_[mat_[idx(nx[k], ny[k])]].igniter) lit = int(rnd(x, y, 7) & 255) < m.flammability;
                if (lit) {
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
                if (rule.chance < 255 && int(rnd(x, y, 3 + uint32_t(k)) & 255) >= rule.chance) continue;
                if (rule.outA >= 0) become(a, rule.outA);
                if (rule.outB >= 0) become(b, rule.outB);
                if (rule.heat != 0) {  // shared so that both cells warm by the same amount
                    float ca = cellHeat(mat_[a]), cb = cellHeat(mat_[b]);
                    float dT = rule.heat / (ca + cb);
                    temp_[a] += dT; temp_[b] += dT;
                }
            }
        }
}

void CellWorld::tick() {
    std::fill(motion_.begin(), motion_.end(), int8_t(0));
    events_.clear();
    if (phases & Move) move();
    if (phases & Level) levelLiquids();
    if (phases & Pressure) flowPressure();
    if (phases & Heat) conduct();
    if (phases & Humidity) soak();
    if (phases & Electric) electric();
    if (phases & Matter) matter();
    ++tick_;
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
    return o.b;
}

bool CellWorld::load(const uint8_t* data, size_t size, std::string* error) {
    auto fail = [&](const char* why) { if (error) *error = why; return false; };
    if (!data) return fail("no data");
    In in{data, size};
    if (in.u8() != 'D' || in.u8() != '3' || in.u8() != 'P' || in.u8() != 'C' || !in.ok) return fail("not a D3 Physics cell field");
    const uint32_t version = in.u32();
    if (version != 1 && version != kSaveVersion) return fail("unknown format version");
    const size_t perCell = version == 1 ? 27 : 31;
    const uint32_t w = in.u32(), h = in.u32();
    if (!in.ok || w == 0 || h == 0 || w > 16384 || h > 16384) return fail("bad field size");
    const uint64_t tick = in.u64(); const uint32_t ph = in.u32(); const bool dirtyCircuit = in.u8() != 0;
    CellParams pr = params;
    pr.cellSize = in.f32(); pr.dt = in.f32(); pr.ambient = in.f32(); pr.heatSpeed = in.f32(); pr.pressureFlow = in.f32();
    pr.pressurePasses = int(in.u32()); pr.levelMoves = int(in.u32()); pr.electricEvery = int(in.u32()); pr.seed = in.u32();
    if (in.u32() != uint32_t(mats_.size()) || !in.ok) return fail("the material table has a different size");
    for (const CellMaterial& m : mats_) {
        const uint32_t len = in.u32();
        if (!in.ok || len != m.name.size() || !in.need(len) || std::memcmp(data + in.at, m.name.data(), len) != 0) return fail("the material table differs");
        in.at += len;
    }
    const size_t n = size_t(w) * size_t(h);
    if (!in.ok || (size - in.at) / perCell < n || size - in.at != n * perCell) return fail("the file is cut short or has extra bytes");
    for (size_t i = 0; i < n; ++i) if (data[in.at + i] >= mats_.size()) return fail("a cell names an unknown material");
    // everything checked: nothing below can fail, so the world is never left half loaded
    w_ = int(w); h_ = int(h); params = pr; tick_ = long(tick); phases = ph & AllPhases; circuitDirty_ = dirtyCircuit;
    motion_.assign(n * 2, 0); events_.clear();
    mat_.resize(n); temp_.resize(n); amount_.resize(n); acc_.resize(n); life_.resize(n); cur_.resize(n); volt_.resize(n); moist_.assign(n, 0.0f);
    scratch_.assign(n, 0.0f); stamp_.assign(n, 0); label_.assign(n, 0); labelNow_ = 0;
    for (size_t i = 0; i < n; ++i) mat_[i] = in.u8();
    for (size_t i = 0; i < n; ++i) temp_[i] = in.f32();
    for (size_t i = 0; i < n; ++i) amount_[i] = in.f32();
    for (size_t i = 0; i < n; ++i) acc_[i] = in.f32();
    for (size_t i = 0; i < n; ++i) { uint16_t lo = in.u8(); life_[i] = uint16_t(lo | uint16_t(in.u8()) << 8); }
    for (size_t i = 0; i < n; ++i) cur_[i] = in.f32();
    for (size_t i = 0; i < n; ++i) volt_[i] = in.f64();
    if (version >= 2) for (size_t i = 0; i < n; ++i) moist_[i] = in.f32();
    dx0_ = 0; dy0_ = 0; dx1_ = w_ - 1; dy1_ = h_ - 1;  // the whole picture changed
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
