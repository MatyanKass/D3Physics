// HotGas: fireballs, smoke, dust and flames as parcels. The equations of a parcel are in hotgas_model.h.
//
// Data: a fireball is measured by B. Roberts, "Thermal radiation hazards from hydrocarbon fireballs",
// IChemE Symposium Series 71, 1982 (diameter 5.8 M^(1/3) m, duration 0.45 M^(1/3) s, radiated share
// 0.2 .. 0.4). The constants in "tuned" below were chosen to meet these; they are ours, not measured.
// Flames: height L = 0.235 Q^0.4 - 1.02 D (Q in kW; G. Heskestad), puffing at 1.5 / sqrt(D) Hz
// (B. Cetegen, T. Ahmed, 1993). Both are prescribed here, not solved for.
//
// What the model does not do: parcels feel the ground and, where the Environment has a grid, solid cells
// (a free parcel stops there), nothing else. Parcels of one fireball do not push each other apart; they
// share its motion, its turbulence and its surface.
// Beyond the 30 kg of Roberts' data the fireball is not to be trusted: it lasts shorter and radiates less
// than the fits say (100 kg: 1.5 s against 2.1 s, share 0.24; 1000 kg: 2.4 s against 4.5 s, share 0.19).
// Fuel and charge are taken as 0 below 1 g and as 100 t above that.
// The budget: a new blast asks for a share that is smaller the more blasts younger than 3 s there are, and
// room is made by joining neighbours within the fullest group (the ball, stem or dust of one blast, or the
// free smoke), so no blast removes another one; its parcels only get coarser.
// HotTotals::heat is all the energy the parcels hold: sensible heat and fuel not yet burnt.
#include "d3/physics/d3/hotgas.h"

#include <algorithm>
#include <cmath>
#include <vector>

#include "blast_front.h"
#include "d3/core/hash.h"
#include "hotgas_model.h"

namespace d3::phys::dim3 {

using namespace hot;

namespace {

namespace tuned {
constexpr double kFuelHeat = 44e6;      // J/kg, hydrocarbon
constexpr float kAirPerFuel = 15.0f;    // stoichiometric
constexpr float kPremix = 2.0f;         // kg of air per kg of fuel the release has taken in when it lights
constexpr float kSootYield = 0.025f;    // kg per kg of fuel; in a pool fire it is some 0.06, a fireball is better mixed
constexpr float kSootAbove = 1300.0f;   // K: hotter soot burns away
constexpr float kSootLife = 1.2f;       // s, then
constexpr float kHottest = 1950.0f;     // K: dissociation keeps a flame below this
constexpr float kBallStir = 16.0f;      // m/s: q at the start of a fireball
constexpr float kBurnMix = 10.0f;       // Cm: share of the fuel that eddies of size R reach per R / q
constexpr float kBallShare = 0.45f;     // of the budget: parcels of a fireball
constexpr float kStemShare = 0.12f;     // ... of its stem
constexpr float kDustShare = 0.18f;     // ... of the dust ring
constexpr float kStemFuel = 0.06f;      // of the fuel feeds the stem, burnt on the way
constexpr float kWrinkle = 1.6f;        // the turbulent surface of a fireball over that of the smooth ball
constexpr float kOldest = 60.0f;        // s: no parcel is kept longer
// High explosive without fuel (ours unless a source is named)
constexpr float kChargeHeat = 2.5e6f;   // J/kg left in the products as heat; the rest of 4.2e6 went into the front
constexpr float kAfterburn = 0.23f;     // kg of kFuelHeat fuel per kg: TNT gives 10 MJ/kg more when its soot and CO find air
constexpr float kChargeSoot = 0.016f;   // kg/kg: black at 0.1 s and see-through at 3 s, as C-4 is on film (TNT leaves several times as much)
constexpr float kChargeWater = 0.25f;   // kg/kg
constexpr float kChargeStir = 75.0f;    // m/s
constexpr float kLetGo = 0.30f;         // s W^(1/3), of a fireball 1.1 s M^(1/3): then the cloud is torn apart by wind and lift of its own parts
constexpr float kFuelWater = 1.35f;     // kg of vapour per kg of petrol burnt (stoichiometric)
constexpr float kFines = 22.0f;         // m^2 of shadow per kg of fine soil: 3 / (4 rho r), r = 13 um
constexpr float kDroplets = 300.0f;     // m^2/kg: 3 / (2 rho r), r = 5 um
constexpr float kSwell = 0.25f;         // the g above: 0.2 .. 0.5 for aged smoke, fresh soot takes less; above 98 % it is held
constexpr float kYoung = 3.0f;          // s: a blast this young still has a share of the budget of its own
}  // namespace tuned

constexpr float kExtinctionPerSoot = 8700.0f;  // m^2/kg, as EnvParams::smokeExtinction
constexpr int kSun = 24;                       // cells across the grid that shades the smoke
enum Class : int32_t { kBall = 0, kSmoke = 1, kDust = 2 };

struct Parcel {
    DVec3 p;
    Vec3 v;
    Vec3 xi;                 // place in the unit ball of its fireball
    double mass = 0, heat = 0, fuel = 0;  // kg, J above ambient, kg
    bool petrol = false;                  // of a blast with fuel or of a charge that lies open
    float fuel0 = 0, air = 0;             // fuel at the start; kg of air taken in and not used up
    float soot = 0;          // kg; of dust: cross section, m^2
    float q = 0, age = 0, life = 0;       // m/s, s, s (0: until it can no longer be seen)
    float seed = 0, flame = 0, sunLight = 1, fade = 1;
    float dv = 0;            // rate of rise of the cloud it was let go from, m/s
    float soil = 0, load = 0;             // cross section of the fine soil in it, m^2; kg of soil that falls out again
    float water = 0;         // kg of vapour and droplets
    float fog = 0;           // m^2 of droplets, once a step
    float tar = 0;           // kg of white smoke of wood
    float stretch = 1, shade = 0.5f;
    int32_t owner = -1, type = kSmoke;
    float T = 0, V = 0, b = 0;            // derived
};

struct Blast {
    bool used = false;
    DVec3 p;                 // where it went off
    float skirt = 1;         // share of the dust ring: a buried charge makes less of a front
    DVec3 c;                 // centre of the fireball
    Vec3 v;                  // its velocity
    float ground = 0, lift = 0, R = 1;    // m; 0 on the ground .. 1 free; radius the places are scaled with
    float q = 0, age = 0;
    float massWas = 0, volumeWas = 0;     // at the last momentum step
    float fuelKg = 0, chargeKg = 0, W3 = 0;
    float front = 0, over = 0;            // radius of the shock, m; its overpressure, Pa (0: gone)
    uint32_t number = 0;
    bool he = false;         // high explosive only
    int jets = 0, jetSize = 0;
    int ball = 0, stem = 0, stemDone = 0, dust = 0, dustDone = 0;
    float radiated = 0;      // W of the last step
    DVec3 glowAt;
    float glowT = 0, glowR = 0;
};

struct Burner {
    bool used = false, automatic = false;
    uint32_t key = 0;
    DVec3 p;
    float d = 0.7f, power = 0, phase = 0, seed = 0;
    int gas = 0;
    float damp = 0, fire = 0;  // of the wood, by HotSoil::wet where it lies; W of the flame
    float windX = 0, windZ = 0;
    uint32_t puffed = 0;
    int missed = 0;
};

struct Heated { double x, y, z, w, xx, zz; };  // moments of the burning cells of one brick
struct Group { int count = 0; float age = 0; };  // parcels of one owner and class; sum of their ages

}  // namespace

struct HotGas::Data {
    HotParams params;
    std::vector<Parcel> parcels;
    std::vector<Blast> blasts;
    std::vector<Burner> burners;
    std::vector<Heated> heated;
    std::vector<std::pair<float, int>> order;  // for the sun
    std::vector<float> column;                 // kSun x kSun optical depths towards the sun
    std::vector<float> weights;
    std::vector<Group> groups;                 // three classes for each owner, the free ones first
    int budget = 0;
    uint32_t blastCount = 0, autoCount = 0, puffCount = 0;
    double fuelEnergy = 0, radiated = 0, droppedEnergy = 0, massIn = 0, droppedMass = 0;
    float rhoAir = 1.2f, vapour = 0;           // kg of vapour per kg of air
    double time = 0;

    void setAir() {
        params.ambient = clampf(params.ambient, 200.0f, 340.0f);
        params.humidity = clampf(params.humidity, 0.0f, 1.0f);
        rhoAir = airDensity(params.pressure, params.ambient);
        vapour = mixingRatio(params.humidity * saturation(params.ambient), params.pressure);
    }
    HotSoil soilAt(double x, double z) const { return params.soil ? params.soil(params.user, x, z) : HotSoil{}; }
    float openAt(const DVec3& from, Vec3 way) const { return params.open ? clampf(params.open(params.user, from, way), 0.0f, 1.0f) : 1.0f; }
    // m^2 of fog in a parcel: what its water is above saturation, and what the grains of its smoke have taken up. Their
    // cross section grows with the humidity as (1 - RH)^-g (F. Kasten, Tellus 21, 1969).
    float mist(const Parcel& k) const {
        const float white = 4400 * k.tar;   // m^2/kg, smoke without flame (Mulholland)
        if (!(k.water > 0) || k.T > 372) return white;
        const float full = mixingRatio(saturation(k.T), params.pressure) * float(k.mass), more = k.water - full, humid = minf(k.water / maxf(full, 1e-9f), 0.98f);
        const float grown = humid > 0.4f ? (kExtinctionPerSoot * k.soot + k.soil) * (det::pow((1 - humid) / 0.6f, -tuned::kSwell) - 1) : 0.0f;
        return white + grown + (more > 0 ? tuned::kDroplets * more : 0.0f);
    }
    // Eddies of the open air, about `speed` m/s: a few waves without divergence that drift with the wind.
    Vec3 eddies(const DVec3& p, float speed) const {
        const float x = float(p.x), y = float(p.y), z = float(p.z), t = float(time);
        float s1, c1, s2, c2, s3, c3;
        det::sincos(0.62f * z + 0.35f * y + 0.8f * t, s1, c1);
        det::sincos(0.57f * x - 0.41f * y + 0.9f * t + 1.7f, s2, c2);
        det::sincos(1.31f * y + 0.9f * x + 1.3f * t + 0.6f, s3, c3);
        return Vec3{s1 + 0.6f * c3, 0.8f * s2, c2 - 0.6f * s3 * 0.7f} * speed;
    }

    float groundAt(double x, double z) const { return params.ground ? params.ground(params.user, x, z) : 0.0f; }
    Vec3 wind(const Environment* air, const DVec3& p, bool* solid = nullptr) const {
        if (!air) return params.wind;
        const AirSample s = air->at(p);
        if (solid) *solid = s.solid;
        return s.solid ? Vec3{} : s.velocity;
    }
    void derive(Parcel& k) const {
        k.T = temperatureOf(k.mass, k.heat, params.ambient);
        k.V = volumeOf(k.mass, k.T, params.pressure);
        k.b = radiusOf(k.V);
    }
    float kappa(const Parcel& k) const { return k.V > 0 ? kExtinctionPerSoot * k.soot / k.V : 0.0f; }
    float extinction(const Parcel& k) const { return k.V > 0 ? (kExtinctionPerSoot * k.soot + k.soil + k.fog) / k.V : 0.0f; }
    float depth(const Parcel& k) const { return 2.0f * k.b * extinction(k); }

    void drop(const Parcel& k) {
        droppedEnergy += k.heat + k.fuel * tuned::kFuelHeat;
        droppedMass += k.mass;
    }
    // Two parcels become one: mass, momentum, heat, fuel and soot add up; then so does the volume.
    void merge(Parcel& a, const Parcel& b) {
        const double m = a.mass + b.mass;
        const float s = m > 0 ? float(b.mass / m) : 0.5f;
        a.p = moved(a.p, between(a.p, b.p) * s);
        a.v = a.v + (b.v - a.v) * s;
        a.xi = a.xi + (b.xi - a.xi) * s;
        a.q += (b.q - a.q) * s;
        a.dv += (b.dv - a.dv) * s;
        a.age += (b.age - a.age) * s;
        a.life += (b.life - a.life) * s;
        a.flame += (b.flame - a.flame) * s;
        a.sunLight += (b.sunLight - a.sunLight) * s;
        a.fade += (b.fade - a.fade) * s;
        a.mass = m;
        a.heat += b.heat;
        a.fuel += b.fuel;
        a.fuel0 += b.fuel0;
        a.petrol = a.petrol && b.petrol;
        a.air += b.air;
        a.soot += b.soot;
        if (a.soil + b.soil > 0) a.shade = (a.shade * a.soil + b.shade * b.soil) / (a.soil + b.soil);
        a.soil += b.soil;
        a.load += b.load;
        a.water += b.water;
        a.fog += b.fog;
        a.tar += b.tar;
        a.stretch += (b.stretch - a.stretch) * s;
        derive(a);
    }
    // Frees one place. It is taken from the group that holds most parcels, smoke that has aged counting up to
    // twice: there the smallest parcel joins a near and small one. So the groups come to share the budget.
    void makeRoom() {
        const int n = int(parcels.size());
        if (n == 0) return;
        auto groupOf = [](const Parcel& k) { return size_t((k.owner + 1) * 3 + k.type); };
        std::fill(groups.begin(), groups.end(), Group{});
        for (const Parcel& k : parcels) { Group& g = groups[groupOf(k)]; ++g.count; g.age += k.age; }
        size_t full = groups.size();
        float most = 0;
        for (size_t i = 0; i < groups.size(); ++i) {
            const Group& g = groups[i];
            if (g.count < 2) continue;
            const float weight = float(g.count) * (1 + minf(g.age / float(g.count), 8.0f) / 8);
            if (weight > most) { most = weight; full = i; }
        }
        int out = -1, mate = -1;
        if (full < groups.size()) {
            for (int i = 0; i < n; ++i) {
                const Parcel& k = parcels[size_t(i)];
                if (groupOf(k) == full && (out < 0 || k.mass < parcels[size_t(out)].mass)) out = i;
            }
            const Parcel& a = parcels[size_t(out)];
            float best = 0;
            for (int i = 0; i < n; ++i) {
                const Parcel& k = parcels[size_t(i)];
                if (i == out || groupOf(k) != full) continue;
                const float cost = (lengthSq(between(a.p, k.p)) + 1e-4f) * (1 + float(k.mass / a.mass));
                if (mate < 0 || cost < best) { best = cost; mate = i; }
            }
            merge(parcels[size_t(mate)], a);
        } else {  // one parcel in every group: the oldest goes
            out = 0;
            for (int i = 1; i < n; ++i) if (parcels[size_t(i)].age > parcels[size_t(out)].age) out = i;
            drop(parcels[size_t(out)]);
        }
        parcels.erase(parcels.begin() + out);
    }
    void add(Parcel k) {
        while (!parcels.empty() && int(parcels.size()) >= budget) makeRoom();
        if (budget <= 0) { drop(k); return; }
        if (!(k.life > 0)) k.life = tuned::kOldest;
        derive(k);
        parcels.push_back(k);
    }
    // Mixing-limited burning: the share x / (1 + x) of the fuel, as far as the air taken in and the hottest
    // flame allow. Returns the kg burnt.
    float burn(Parcel& k, float x) const {
        double df = k.fuel * double(x / (1 + x));
        df = std::min(df, double(k.air / tuned::kAirPerFuel));
        const double room = (k.mass * kCp * double(tuned::kHottest - params.ambient) - k.heat) / tuned::kFuelHeat;
        df = std::min(df, std::max(room, 0.0));
        if (k.fuel - df < 1e-7) df = k.fuel <= double(k.air / tuned::kAirPerFuel) ? k.fuel : df;
        k.fuel -= df;
        k.air = maxf(0, k.air - float(df) * tuned::kAirPerFuel);
        k.heat += df * tuned::kFuelHeat;
        k.soot += float(df) * tuned::kSootYield;
        k.water += float(df) * tuned::kFuelWater;
        return float(df);
    }

    void startBlast(const HotBlast& in);
    void stepBlasts(float dt, const Environment* air);
    void stepParcels(float dt, const Environment* air);
    void findBurners(const Environment& air);
    void stepBurners(float dt, const Environment* air);
    void light();
};

void HotGas::Data::startBlast(const HotBlast& in) {
    if (!std::isfinite(in.position.x + in.position.y + in.position.z) || !(in.fuelKg >= 0) || !(in.chargeKg >= 0)) return;
    if (!std::isfinite(in.fuelKg) || !std::isfinite(in.chargeKg) || blasts.empty()) return;
    // less than a gram is nothing, and beyond 100 t single precision has no business here
    const float M = in.fuelKg < 1e-3f ? 0.0f : minf(in.fuelKg, 1e5f), charge = in.chargeKg < 1e-3f ? 0.0f : minf(in.chargeKg, 1e5f);
    int slot = -1;
    for (size_t i = 0; i < blasts.size() && slot < 0; ++i) if (!blasts[i].used) slot = int(i);
    if (slot < 0) {  // the oldest lets go of its parcels
        slot = 0;
        for (size_t i = 1; i < blasts.size(); ++i) if (blasts[i].age > blasts[size_t(slot)].age) slot = int(i);
        // its ball stays a ball on its own, with the stir the whole one had
        for (Parcel& k : parcels) if (k.owner == slot) { k.owner = -1; if (k.type == kBall) k.q = blasts[size_t(slot)].q; }
    }
    int young = 0;
    for (size_t i = 0; i < blasts.size(); ++i) young += int(i) != slot && blasts[i].used && blasts[i].age < tuned::kYoung;
    const float part = float(budget) / float(1 + young);
    Blast& s = blasts[size_t(slot)];
    s = Blast{};
    s.used = true;
    s.p = s.c = in.position;
    s.number = ++blastCount;
    s.fuelKg = M;
    s.chargeKg = charge;
    s.W3 = det::cbrt(charge);
    s.over = charge > 0 ? 1.0f : 0.0f;
    s.ground = groundAt(in.position.x, in.position.z);
    s.q = tuned::kBallStir;
    const float M3 = det::cbrt(M);
    const float high = float(in.position.y) - s.ground;
    s.he = M == 0 && charge > 0;
    const float size = s.he ? 1.4f * s.W3 : M3;
    s.lift = clampf((high - size) / (2 * size + 0.1f), 0.0f, 1.0f);
    if (s.lift == 0) s.c.y = double(s.ground);

    s.ball = M > 0 || s.he ? std::max(8, int(tuned::kBallShare * (s.he ? (in.depth > 0 ? 0.45f : 0.75f) : 1.0f) * part)) : 0;
    s.stem = M > 0 && s.lift < 1 ? std::max(4, int(tuned::kStemShare * part)) : 0;
    HotSoil soil = soilAt(in.position.x, in.position.z);
    if (in.depth > 0) { soil.loose = maxf(soil.loose, 0.75f); soil.shade = maxf(soil.shade, 0.5f); }
    const float loose = clampf(soil.loose, 0.0f, 1.0f), wet = clampf(soil.wet, 0.0f, 1.0f), depth = clampf(in.depth / maxf(s.W3, 0.01f), 0.0f, 2.0f);
    s.dust = charge > 0 && high < 2 + 2 * s.W3 && loose > 0.02f ? std::max(8, int(tuned::kDustShare * (1 - 0.35f * minf(depth, 2.0f)) * part)) : 0;
    s.skirt = 1 - 0.4f * depth;
    // ---- soil out of the crater: jets, each a row of parcels that start together, the first the fastest
    if (charge > 0 && loose > 0.02f && high < 0.6f * s.W3) {
        const bool buried = in.depth > 0;
        // Dug out: some 60 kg of dry earth per kg on the ground, four times that at the best depth (craters of 0.45 and
        // 0.8 m per kg^(1/3)); a tenth of it is fine enough to hang in the air, less when wet.
        const float dug = 60 * charge * loose * (1 + 3 * minf(depth, 1.0f)), fine = 0.10f * dustShare(wet) + 0.025f * wet;  // wet, it flies as mud
        s.jetSize = 7;
        s.jets = std::max(3, int((buried ? 0.52f : 0.26f) * part) / s.jetSize);
        for (int j = 0; j < s.jets; ++j) {
            auto rnd = [&](uint32_t w) { return random01(params.seed, s.number, 30000u + uint32_t(j), w); };
            // on the ground the soil leaves as a cone at 35 .. 70 degrees, from below it goes up as a plume
            const float up = buried ? 0.85f + 0.7f * std::sqrt(rnd(0)) : 0.5f + 0.75f * rnd(0), around = 2.39996323f * float(j) + 1.3f * rnd(1);
            float sa, ca, su, cu;
            det::sincos(around, sa, ca);
            det::sincos(up, su, cu);
            const Vec3 dir{cu * ca, su, cu * sa};
            const float tip = (buried ? 80.0f : 46.0f) * (0.45f + 0.85f * rnd(2) * rnd(3) + 0.25f * rnd(4)), share = dug / float(s.jets) * (0.4f + 1.2f * rnd(5));
            const float free = openAt(in.position, dir * (4 * s.W3));
            for (int i = 0; i < s.jetSize; ++i) {
                const float along = (float(i) + 0.5f) / float(s.jetSize), fat = 1 - 0.55f * along;
                Parcel k;
                k.owner = -1;
                k.type = kDust;
                const float b0 = (buried ? 0.26f : 0.20f) * s.W3 * fat * (0.8f + 0.4f * rnd(6 + uint32_t(i)));
                const float reach = minf(s.W3 * (0.25f + 0.9f * along), maxf(free * 4 * s.W3 - b0, 0.1f));
                k.p = moved(DVec3{in.position.x, double(s.ground) + 0.05, in.position.z}, dir * reach);
                k.v = dir * (tip * (0.12f + 0.88f * along) * (free < 1 ? 0.25f : 1.0f));
                k.mass = double(rhoAir * 4.18879f * b0 * b0 * b0);
                k.load = share / float(s.jetSize) * (1.5f - along) * (buried ? 0.9f : 0.45f);
                k.soil = tuned::kFines * fine * share / float(s.jetSize) * (1.4f - 0.8f * along);
                k.q = 0.10f * length(k.v);
                k.stretch = 2.2f;
                k.shade = soil.shade;
                k.life = (5 + 9 * rnd(20)) * (1 - 0.35f * along);
                k.seed = rnd(21 + uint32_t(i));
                massIn += k.mass;
                add(k);
            }
        }
    }
    if (s.ball <= 0) return;
    // ---- lobes: no blast is round. Seven directions in which it reaches further.
    Vec3 lobe[7];
    float far[7];
    for (int j = 0; j < 7; ++j) {
        auto rnd = [&](uint32_t w) { return random01(params.seed, s.number, 40000u + uint32_t(j), w); };
        float sa, ca;
        det::sincos(6.2831853f * rnd(0), sa, ca);
        const float y = s.lift >= 1 ? 2 * rnd(1) - 1 : 0.95f * rnd(1), flat = std::sqrt(maxf(0, 1 - y * y));
        lobe[j] = {flat * ca, y, flat * sa};
        far[j] = (s.he ? 0.75f : 1.1f) * (0.4f + 0.6f * rnd(2));
    }
    if (s.he) {
        s.q = tuned::kChargeStir;
        const int n = s.ball;
        // what lies under earth gives most of its heat to it and finds no air to burn in
        const float kept = 1 - 0.8f * minf(1.5f * depth, 1.0f);
        const double each = double(charge) / n, gas = each * 1.4, joules = each * double(tuned::kChargeHeat * kept);
        s.R = det::cbrt(volumeOf(gas * n, temperatureOf(gas, joules, params.ambient), params.pressure) * 3 / (2 * kPiF * (1 + s.lift)));
                massIn += gas * n;
        for (int i = 0; i < n; ++i) {
            auto rnd = [&](uint32_t w) { return random01(params.seed, s.number, uint32_t(i), w); };
            float y = float(i) * 0.7548776662f + 0.1f * rnd(1), sa, ca;
            y -= std::floor(y);
            if (s.lift >= 1) y = 2 * y - 1;
            det::sincos(float(i) * 2.39996323f + 0.6f * rnd(2), sa, ca);
            const float flat = std::sqrt(maxf(0, 1 - y * y));
            const Vec3 dir{flat * ca, y, flat * sa};
            float r = 0.62f;
            for (int j = 0; j < 7; ++j) { const float c = maxf(0, dot(dir, lobe[j])), c2 = c * c, c4 = c2 * c2; r = maxf(r, 0.62f + far[j] * c4 * c4); }
            r *= det::cbrt((float(i) + rnd(0)) / float(n)) * 0.35f + 0.65f * rnd(5) + 0.12f;
            if (params.open) r = minf(r, maxf(0.05f, openAt(in.position, dir * (4.5f * s.R)) * 1.6f - 0.1f));
            Parcel k;
            k.owner = slot;
            k.type = kBall;
            k.petrol = depth <= 0;
            k.xi = dir * r;
            k.p = moved(s.c, k.xi * s.R);
            // the parts are not alike: some rise fast, others stay low
            const float warm = 0.3f + 1.4f * rnd(7) * (y < 0.4f && s.lift < 1 ? 0.6f : 1.13f);
            k.fuel0 = float(each) * tuned::kAfterburn * kept * warm;
            k.fuel = double(k.fuel0);
            k.mass = gas;
            k.heat = joules * double(warm);
            fuelEnergy += k.heat + k.fuel * tuned::kFuelHeat;
            k.shade = soil.shade;
            k.soot = float(each) * tuned::kChargeSoot;
            k.water = float(each) * tuned::kChargeWater;
            // the lower parts carry soil with them
            k.soil = tuned::kFines * dustShare(wet) * loose * (2.2f + 12 * minf(depth, 1.0f)) * float(each) * (y < 0.45f && s.lift < 1 ? 1.0f + 2 * rnd(4) : 0.15f);
            k.q = s.q;
            k.flame = 1;
            k.seed = rnd(3);
            add(k);
        }
        return;
    }

    const double ballFuel = double(M) * (s.stem ? 1 - tuned::kStemFuel : 1.0f), each = ballFuel / s.ball;
    const double burnt = each * tuned::kPremix / tuned::kAirPerFuel;  // what the premixed air can burn, at once
    const float V = volumeOf(each * (1 + tuned::kPremix) * s.ball, temperatureOf(each * (1 + tuned::kPremix), burnt * tuned::kFuelHeat, params.ambient), params.pressure);
    s.R = det::cbrt(V * 3 / (2 * kPiF * (1 + s.lift)));
    fuelEnergy += ballFuel * tuned::kFuelHeat;
    massIn += ballFuel * (1 + tuned::kPremix);
    const int n = s.ball;
    for (int i = 0; i < n; ++i) {
        auto rnd = [&](uint32_t w) { return random01(params.seed, s.number, uint32_t(i), w); };
        // even cover of the half ball: equal volumes, two unrelated turning sequences for height and angle, a little noise
        const float r = det::cbrt((float(i) + rnd(0)) / float(n));
        float up = float(i) * 0.7548776662f + 0.1f * rnd(1);
        up -= std::floor(up);
        if (s.lift >= 1) up = 2 * up - 1;
        float around = float(i) * 0.5698402910f;
        around -= std::floor(around);
        const float turn = 6.2831853f * around + 0.6f * rnd(2), across = std::sqrt(maxf(0, 1 - up * up));
        float sn, cs;
        det::sincos(turn, sn, cs);
        Parcel k;
        k.owner = slot;
        k.type = kBall;
        k.xi = Vec3{across * cs, up, across * sn} * r;
        float reach = 0.72f;
        for (int j = 0; j < 7; ++j) { const float c = maxf(0, dot(k.xi, lobe[j])) / maxf(r, 1e-3f), c2 = c * c, c4 = c2 * c2; reach = maxf(reach, 0.72f + far[j] * c4 * c4); }
        if (params.open) reach = minf(reach, maxf(0.05f, openAt(in.position, k.xi * (4.5f * s.R / maxf(r, 1e-3f))) * 1.6f));
        k.xi = k.xi * reach;
        k.p = moved(s.c, k.xi * s.R);
        k.petrol = true;
        k.fuel0 = float(each);
        k.fuel = each - burnt;
        k.mass = each * (1 + tuned::kPremix);
        k.heat = burnt * tuned::kFuelHeat;
        k.soot = float(burnt) * tuned::kSootYield;
        k.q = s.q;
        k.seed = rnd(3);
        add(k);
    }
}

void HotGas::Data::stepBlasts(float dt, const Environment* air) {
    const float sound = std::sqrt(1.4f * params.pressure / rhoAir);
    const int slots = int(blasts.size());
    for (int slot = 0; slot < slots; ++slot) {
        Blast& s = blasts[size_t(slot)];
        if (!s.used) continue;
        const float before = s.front;
        s.age += dt;
        if (s.over > 0) {
            s.front = advanceBlastFront(s.front, s.W3, dt, params.pressure, sound, 0.02f);
            s.over = blastPressure(s.W3, maxf(s.front, 0.3f * s.W3 + 1e-3f));
            if (s.over < 2000) s.over = 0;
        }
        // ---- dust: thrown out as the front passes
        for (; s.dustDone < s.dust; ++s.dustDone) {
            const uint32_t i = 10000u + uint32_t(s.dustDone);
            auto rnd = [&](uint32_t w) { return random01(params.seed, s.number, i, w); };
            const float at = s.W3 * (0.8f + 4.5f * (float(s.dustDone) + rnd(0)) / float(s.dust));
            if (at > s.front) { if (!(s.over > 0)) s.dustDone = s.dust; break; }
            if (at <= before && before > 0) continue;
            const float x = blastPressure(s.W3, maxf(at, 0.3f * s.W3)) / params.pressure;
            const float gas = sound * (x / 1.4f) / std::sqrt(1 + 6 * x / 7);  // speed behind the front (Rankine-Hugoniot)
            // the push of a small charge lasts milliseconds: the dust gets a share of the gas speed
            const float speed = minf(0.15f * gas, 22.0f) * (0.7f + 0.6f * rnd(1));
            float sn, cs;
            det::sincos(float(s.dustDone) * 2.39996323f + 0.5f * rnd(2), sn, cs);
            Parcel k;
            k.owner = slot;
            k.type = kDust;
            const float b0 = 0.4f * s.W3 * (0.45f + 1.1f * rnd(3));
            k.p = DVec3{s.p.x + double(cs * at), 0, s.p.z + double(sn * at)};
            k.p.y = double(groundAt(k.p.x, k.p.z) + 0.6f * b0);
            k.v = {cs * speed, speed * (0.05f + 0.2f * rnd(4)), sn * speed};
            const float V = 4.18879f * b0 * b0 * b0;
            const HotSoil soil = soilAt(k.p.x, k.p.z);
            const float dusty = clampf(soil.loose, 0.0f, 1.0f) * dustShare(soil.wet);
            if (dusty < 0.02f || openAt(s.p, between(s.p, k.p) + Vec3{0, 0.2f, 0}) < 1) continue;
            k.mass = double(rhoAir * V);
            k.load = 3 * rhoAir * V * dusty;       // air loaded with up to three times its weight of soil
            k.soil = s.W3 * s.W3 * (0.25f + 2.2f * rnd(5) * rnd(8)) * dusty * s.skirt;
            k.shade = soil.shade;
            k.life = 3.5f + 6.0f * rnd(6);
            k.seed = rnd(7);
            massIn += k.mass;
            add(k);
        }
        // ---- the fireball as one body: mass, volume, momentum
        double mass = 0, heat = 0;
        float volume = 0;
        int members = 0;
        for (const Parcel& k : parcels) if (k.owner == slot && k.type == kBall) { mass += k.mass; heat += k.heat; volume += k.V; ++members; }
        const float M3 = det::cbrt(s.fuelKg);
        // ---- the cloud of a charge is a body of its own only as long as it is stirred by the blast
        if (members > 0 && s.age > (s.he ? tuned::kLetGo * s.W3 : 1.1f * M3)) {
            for (Parcel& k : parcels) if (k.owner == slot && k.type == kBall) {
                const float r = random01(params.seed, s.number, uint32_t(k.seed * 65535.0f), 60);
                k.owner = -1; k.type = kSmoke; k.q = maxf(s.q, 0.5f) * (0.6f + 0.8f * r); k.life = k.age + 7 + 14 * r;
                k.dv = 0.85f * maxf(s.v.y, 0) * (0.7f + 0.45f * r);
                // q is the root mean square of the eddies' speed: now each parcel follows its own
                const uint32_t i = uint32_t(k.seed * 65535.0f);
                const Vec3 any{random01(params.seed, s.number, i, 61) - 0.5f, random01(params.seed, s.number, i, 62) - 0.5f, random01(params.seed, s.number, i, 63) - 0.5f};
                k.v = k.v + any * (2 * minf(s.q, 6.0f));
            }
            members = 0;
        }
        // ---- the stem: hot gas and soil drawn up behind the ball for a second and a half
        const int due = std::min(s.stem, int(float(s.stem) * s.age / 1.5f));
        for (; s.stemDone < due; ++s.stemDone) {
            const uint32_t i = 20000u + uint32_t(s.stemDone);
            auto rnd = [&](uint32_t w) { return random01(params.seed, s.number, i, w); };
            const double share = double(s.fuelKg) * tuned::kStemFuel / s.stem, joules = share * tuned::kFuelHeat * 0.7;
            float sn, cs;
            det::sincos(6.2831853f * rnd(0), sn, cs);
            const float out = 0.45f * M3 * std::sqrt(rnd(1));
            Parcel k;
            k.owner = slot;
            k.type = kSmoke;
            k.p = DVec3{s.p.x + double(cs * out), 0, s.p.z + double(sn * out)};
            k.p.y = double(groundAt(k.p.x, k.p.z) + 0.3f * M3);
            k.petrol = s.fuelKg > 0;
            k.heat = joules;
            k.mass = joules / (kCp * (550 + 400 * double(rnd(2))));
            k.soot = float(share) * tuned::kSootYield;
            { const HotSoil under = soilAt(k.p.x, k.p.z); k.soil = 14 * float(share) * kExtinctionPerSoot * 0.01f * clampf(under.loose, 0.0f, 1.0f) * dustShare(under.wet); k.shade = under.shade; }  // dirt from the crater
            k.water = float(share) * tuned::kFuelWater;
            k.v = {0, maxf(s.v.y, 2.0f) * (0.5f + 0.6f * rnd(3)), 0};
            k.q = 1.0f;
            k.seed = rnd(4);
            fuelEnergy += share * tuned::kFuelHeat;
            radiated += share * tuned::kFuelHeat - joules;  // what a flame of this size gives off on the way
            massIn += k.mass;
            add(k);
        }
        if (members == 0) {
            s.radiated = 0;
            s.v = {};
            bool left = false;
            for (const Parcel& k : parcels) left = left || k.owner == slot;
            if (!left && !(s.over > 0) && s.stemDone >= s.stem && s.age > 1.5f) s.used = false;
            continue;
        }
        const float T = temperatureOf(mass, heat, params.ambient);
        const Vec3 u = wind(air, s.c) * s.lift;  // while it sits on the ground it does not drift
        const float Rs = radiusOf(volume);       // of a ball of the same volume
        // what was taken in since the last step brought the momentum of the wind with it
        const float massWas = s.massWas > 0 ? minf(s.massWas, float(mass)) : float(mass), volumeWas = s.massWas > 0 ? s.volumeWas : volume;
        s.massWas = float(mass);
        s.volumeWas = volume;
        const Vec3 w = momentumStep(s.v - u, massWas, volumeWas, float(mass), volume, rhoAir, kG, 0.3f * kPiF * Rs * Rs, dt);
        s.v = u + w;
        s.c = moved(s.c, s.v * dt);
        const float floor = groundAt(s.c.x, s.c.z);
        if (float(s.c.y) < floor) { s.c.y = double(floor); s.v.y = maxf(0, s.v.y); }
        s.R = det::cbrt(volume * 3 / (2 * kPiF * (1 + s.lift)));
        s.lift = maxf(s.lift, clampf((float(s.c.y) - floor) / s.R - 0.2f, 0.0f, 1.0f));
        s.R = det::cbrt(volume * 3 / (2 * kPiF * (1 + s.lift)));
        // ---- take in air, burn, radiate
        const float area = 4 * kPiF * Rs * Rs * (0.8f + 0.2f * s.lift);
        const float relative = length(w);
        const float dm = entrained(rhoAir, T / params.ambient, area, relative, s.q, kEntrain, dt);
        const float burnRate = tuned::kBurnMix * s.q / Rs;
        s.q = decayed(s.q, Rs, dt);
        // outer parcels get the fresh air first and are the ones that are seen: patchy cooling
        float sumW = 0;
        weights.clear();
        for (const Parcel& k : parcels) {
            if (k.owner != slot || k.type != kBall) continue;
            const float outer = k.V * (0.25f + 1.25f * lengthSq(k.xi)) * (0.5f + k.seed);
            weights.push_back(outer);
            sumW += outer;
        }
        if (!(sumW > 0)) continue;
        double gone = 0, gx = 0, gy = 0, gz = 0, gt = 0;
        size_t n = 0;
        for (Parcel& k : parcels) {
            if (k.owner != slot || k.type != kBall) continue;
            const float share = weights[n++] / sumW;
            const float in = dm * (0.4f * k.V / volume + 0.6f * share);  // part of the air is stirred all through
            k.mass += double(in);
            k.air += in;
            k.water += in * vapour;
            massIn += double(in);
            derive(k);
            float burnedNow = 0;
            if (k.fuel > 0) burnedNow = burn(k, burnRate * dt);
            k.flame = maxf(clampf(burnedNow / (k.fuel0 * dt) * 0.25f, 0.0f, 1.0f), k.flame * 0.85f);
            derive(k);
            if (k.T > tuned::kSootAbove) k.soot *= det::exp(-dt / tuned::kSootLife);
            // the surface that radiates is that of the whole ball, shared out to the outer parcels
            const float own = 4 * kPiF * k.b * k.b;
            const float face = minf(own, tuned::kWrinkle * area * share);
            const float eps = emissivity(kappa(k), 1.5f * k.b);
            const float T1 = radiate(k.T, params.ambient, eps * face * kSigma, k.mass * kCp, dt);
            const double lost = std::max(0.0, std::min(k.heat, double(k.T - T1) * k.mass * kCp));
            k.heat -= lost;
            gone += lost;
            gt += lost * double(T1);
            gx += lost * k.p.x;
            gy += lost * k.p.y;
            gz += lost * k.p.z;
            derive(k);
        }
        radiated += gone;
        s.radiated = float(gone / double(dt));
        if (gone > 0) { s.glowAt = {gx / gone, gy / gone, gz / gone}; s.glowT = float(gt / gone); s.glowR = Rs; }
        // ---- roll and place
        const float rise = maxf(0, s.v.y - u.y), rate = rise / maxf(s.R, 0.1f);
        const float flat = 1.0f - 0.25f * s.lift, wide = 1.0f / std::sqrt(flat);  // a rising ball flattens, same volume
        for (Parcel& k : parcels) {
            if (k.owner != slot || k.type != kBall) continue;
            k.xi = hillStep(k.xi, rate, dt);
            DVec3 p = moved(s.c, Vec3{k.xi.x * wide, k.xi.y * flat, k.xi.z * wide} * s.R);
            const double low = double(groundAt(p.x, p.z) + 0.3f * k.b);
            if (p.y < low) p.y = low;
            k.v = between(k.p, p) * (1 / dt);
            k.p = p;
        }
    }
}

// Parcels on their own: stem, chimney smoke, dust.
void HotGas::Data::stepParcels(float dt, const Environment* air) {
    const float fades = det::exp(-dt / 7.0f), falls = det::exp(-dt / 0.8f);  // the fine dust and the coarse soil fall out
    for (Parcel& k : parcels) {
        k.age += dt;
        if (k.type == kBall && k.owner >= 0) continue;
        bool solid = false;
        const Vec3 u = wind(air, k.p, &solid);
        Vec3 carry = u;
        if (k.owner >= 0 && k.type == kSmoke) {  // the stem rises in the wake of its ball and is drawn to its axis
            const Blast& s = blasts[size_t(k.owner)];
            const Vec3 to = between(k.p, s.c);
            if (to.y > 0) {
                const float side = to.x * to.x + to.z * to.z, pull = s.R * s.R / (s.R * s.R + side);
                carry.y += 0.8f * maxf(0, s.v.y) * pull;
                carry.x += to.x * 0.8f * pull;
                carry.z += to.z * 0.8f * pull;
            }
        }
        if (k.owner < 0 && k.dv > 0) {   // it still rises with the cloud it is a part of; the speed of a thermal falls as 1 / sqrt(t)
            k.dv *= maxf(0, 1 - 0.5f * dt / maxf(k.age, dt));
            carry.y += k.dv;
        }
        const float b0 = k.b, V0 = k.V;
        const double m0 = k.mass;
        Vec3 w = k.v - carry;
        // a ball that its blast has let go of: most of each parcel is still hidden behind the others
        const float open = k.type == kBall ? 0.25f : 1.0f;
        // the air itself is stirred, the more the faster and the nearer to the ground
        const float rough = k.type == kBall ? 0.0f : 0.20f * length(u) + 0.15f, stir = maxf(k.q, 0.8f * rough);
        if (rough > 0) { const Vec3 e = eddies(k.p, rough) * minf(1.0f, k.age * 0.8f); carry = carry + e; w = w - e; }
        // a jet of soil is long and thin: it takes in air through its sides, at a third of its own speed
        const float dm = entrained(rhoAir, k.T / params.ambient, open * 4 * kPiF * b0 * b0, length(w) * (k.type == kDust ? 0.22f : 1.0f), stir, kEntrain, dt);
        k.mass += double(dm);
        massIn += double(dm);
        k.water += dm * vapour;
        if (k.fuel > 1e-9) {  // its blast has let go of it
            k.air += dm;
            derive(k);
            burn(k, tuned::kBurnMix * k.q / maxf(k.b, 0.05f) * dt);
        }
        k.q = decayed(k.q, maxf(b0, 0.05f), dt);
        derive(k);
        const float low = groundAt(k.p.x, k.p.z) + 0.5f * k.b;
        float drag = 0.4f * kPiF * k.b * k.b;
        if (k.type == kDust && float(k.p.y) < low + k.b) drag *= 3;  // it rubs along the ground
        w = momentumStep(w, float(m0) + k.load, V0, float(k.mass) + k.load, k.V, rhoAir, kG, drag, dt);
        k.load *= falls;
        if (k.stretch > 1) k.stretch = 1 + (k.stretch - 1) * det::exp(-dt / 0.35f);
        k.v = carry + w;
        k.soil *= fades;
        DVec3 next = moved(k.p, k.v * dt);
        const float floor = groundAt(next.x, next.z) + (k.type == kDust ? 0.5f : 0.3f) * k.b;
        if (next.y < double(floor)) { next.y = double(floor); if (k.v.y < 0) k.v.y = 0; }
        if (air) {
            bool wall = false;
            wind(air, next, &wall);
            if (wall && !solid) { next = k.p; k.v = {}; }
        }
        k.p = next;
        if (k.type != kDust) {
            const float eps = emissivity(kappa(k), k.type == kBall ? 1.5f * k.b : k.b), face = open * 4 * kPiF * k.b * k.b;
            const float T1 = radiate(k.T, params.ambient, eps * face * kSigma, k.mass * kCp, dt);
            const double lost = std::max(0.0, std::min(k.heat, double(k.T - T1) * k.mass * kCp));
            k.heat -= lost;
            radiated += lost;
            k.flame *= 0.85f;
            derive(k);
        }
    }
}

// The burning cells of the grid become flames: each brick gives the moments of its heat release, bricks
// whose fires lie close together are one fire.
void HotGas::Data::findBurners(const Environment& air) {
    const float h = air.params.cellSize;
    heated.clear();
    const int bricks = air.brickCount();
    for (int i = 0; i < bricks; ++i) {
        const EnvBrickView view = air.brick(i);
        if (!view.heat) continue;
        double w = 0, x = 0, z = 0, xx = 0, zz = 0, low = 1e30;
        for (int c = 0; c < 512; ++c) {
            const float q = view.heat[c];
            if (!(q > 1000.0f)) continue;  // W/m^3
            const double px = view.origin.x + (double(c & 7) + 0.5) * double(h), pz = view.origin.z + (double(c >> 6) + 0.5) * double(h);
            const double py = view.origin.y + double((c >> 3) & 7) * double(h);
            const double e = double(q) * double(h) * double(h) * double(h);
            w += e; x += e * px; z += e * pz; xx += e * px * px; zz += e * pz * pz;
            low = std::min(low, py);
        }
        if (w > 0 && heated.size() < heated.capacity()) heated.push_back({x / w, low, z / w, w, xx / w, zz / w});
    }
    std::sort(heated.begin(), heated.end(), [](const Heated& a, const Heated& b) { return a.x != b.x ? a.x < b.x : a.z != b.z ? a.z < b.z : a.y != b.y ? a.y < b.y : a.w < b.w; });
    for (size_t i = 0; i < heated.size(); ++i) {
        Heated& a = heated[i];
        if (!(a.w > 0)) continue;
        for (bool more = true; more;) {
            more = false;
            for (size_t j = i + 1; j < heated.size(); ++j) {
                Heated& b = heated[j];
                if (!(b.w > 0) || (a.x - b.x) * (a.x - b.x) + (a.z - b.z) * (a.z - b.z) > 1.44) continue;
                const double w = a.w + b.w, s = b.w / w;
                a.x += (b.x - a.x) * s; a.z += (b.z - a.z) * s; a.xx += (b.xx - a.xx) * s; a.zz += (b.zz - a.zz) * s;
                a.y = std::min(a.y, b.y);
                a.w = w;
                b.w = 0;
                more = true;
            }
        }
    }
    for (Burner& b : burners) if (b.used && b.automatic) ++b.missed;
    for (int taken = 0; taken < int(burners.size()); ++taken) {  // strongest first
        int best = -1;
        for (size_t i = 0; i < heated.size(); ++i) if (heated[i].w > 2000 && (best < 0 || heated[i].w > heated[size_t(best)].w)) best = int(i);
        if (best < 0) break;
        const Heated f = heated[size_t(best)];
        heated[size_t(best)].w = 0;
        // diameter of the disc with the same spread of heat
        const double spread = std::max(0.0, f.xx - f.x * f.x) + std::max(0.0, f.zz - f.z * f.z) + double(h) * double(h) / 6;
        const float d = std::sqrt(float(8 * spread));
        Burner* found = nullptr;
        bool byHand = false;
        for (Burner& b : burners) {
            if (!b.used) continue;
            const double dx = b.p.x - f.x, dz = b.p.z - f.z, reach = 1.5 + double(b.d);
            if (dx * dx + dz * dz > reach * reach || std::fabs(b.p.y - f.y) > 2.5) continue;
            if (!b.automatic) byHand = true;
            else if (b.missed > 0 && !found) found = &b;
        }
        if (byHand) continue;  // the caller describes this fire itself
        if (!found)
            for (Burner& b : burners)
                if (!b.used) {
                    b = Burner{};
                    b.used = b.automatic = true;
                    b.key = 0x80000000u | autoCount++;
                    b.p = {f.x, f.y, f.z};
                    b.d = d;
                    b.seed = random01(params.seed, 0, b.key, 0);
                    found = &b;
                    break;
                }
        if (!found) continue;
        found->missed = 0;
        found->p = moved(found->p, between(found->p, {f.x, f.y, f.z}) * 0.1f);
        found->d += (d - found->d) * 0.1f;
        found->power += (float(f.w) - found->power) * 0.1f;  // the solver's ticks make it jump
    }
    for (Burner& b : burners)
        if (b.used && b.automatic && b.missed > 0) {
            b.power *= 0.9f;
            if (b.power < 1000) b.used = false;
        }
}

void HotGas::Data::stepBurners(float dt, const Environment* air) {
    for (Burner& b : burners) {
        if (!b.used || !(b.power > 0)) continue;
        const float f = 1.5f / std::sqrt(b.d);
        b.damp = b.gas ? 0.0f : clampf(soilAt(b.p.x, b.p.z).wet, 0.0f, 1.0f);
        const float power = b.fire = b.power * woodFire(b.damp);
        const float height = maxf(0, 0.235f * det::pow(power * 1e-3f, 0.4f) - 1.02f * b.d);
        const Vec3 u = wind(air, moved(b.p, {0, height + 0.5f, 0}));
        b.windX = u.x;
        b.windZ = u.z;
        // Smoke leaves the flame tip all the time, more of it when a vortex goes: four parcels a period, the
        // convected 70 % of the heat, swinging by 60 %.
        const int before = int(b.phase * 4);
        b.phase += f * dt;
        const int now = int(b.phase * 4);
        b.phase -= std::floor(b.phase);
        const float sooty = b.gas == 1 ? 0.003f : b.gas == 2 ? 0.03f : 0.006f;          // kg of soot per kg of fuel
        const double fuelHeat = b.gas == 1 ? 50e6 : b.gas == 2 ? 44e6 : 16e6;          // J/kg: methane, petrol, wood
        const float damp = b.gas ? 0.0f : b.damp, tar = 0.0015f + 0.10f * damp;   // kg of white smoke per kg of wood; smouldering wood gives 0.025..0.17 (G. Mulholland, SFPE Handbook, Smoke production)
        const float rise = 1.9f * det::pow(power * 1e-3f, 0.2f);  // McCaffrey's plume at the tip, m/s
        for (int quarter = before + 1; quarter <= now; ++quarter) {
            const double swing[4] = {1.6, 1.0, 0.4, 1.0};
            const double whole = double(power / f) * 0.25 * swing[quarter & 3], joules = whole * 0.7;
            Parcel k;
            k.type = kSmoke;
            auto rnd = [&](uint32_t w) { return random01(params.seed, b.key, b.puffed, w); };
            k.heat = joules;
            k.mass = joules / (kCp * 500.0);
            const float burnt = float(whole / fuelHeat);
            k.soot = sooty * burnt * (1 - 0.7f * damp);
            k.water = burnt * (b.gas == 1 ? 2.25f : b.gas == 2 ? tuned::kFuelWater : 0.55f + moisture(damp));
            k.tar = b.gas ? 0.0f : tar * burnt;
            derive(k);
            // it starts where the flame ends just now, on its lee side
            const float tip = maxf(height * (1.0f + 0.3f * det::sin(6.2831853f * b.phase)), 0.3f * b.d), blow = length(Vec3{u.x, 0, u.z}), lean = blow > 0.01f ? minf(blow / rise, 1.6f) / blow : 0;
            k.p = moved(b.p, {(rnd(0) - 0.5f) * 0.5f * b.d + 0.8f * lean * u.x * tip, tip + 0.5f * k.b, (rnd(1) - 0.5f) * 0.5f * b.d + 0.8f * lean * u.z * tip});
            k.v = {u.x * 0.3f, rise, u.z * 0.3f};
            k.q = 0.6f;
            k.life = 30;
            k.seed = rnd(2);
            ++b.puffed;
            fuelEnergy += whole;
            radiated += whole - joules;
            massIn += k.mass;
            add(k);
        }
    }
}

// How much of the sun reaches each parcel: a 24 x 24 grid of optical depths across the light, filled
// from the sun's side.
void HotGas::Data::light() {
    for (Parcel& k : parcels) k.fog = mist(k);
    const int n = int(parcels.size());
    if (n == 0) return;
    const Vec3 s = normalize(params.sun);
    const Vec3 a = normalize(cross(std::fabs(s.y) < 0.9f ? Vec3{0, 1, 0} : Vec3{1, 0, 0}, s)), c = cross(s, a);
    const DVec3 o = parcels[0].p;
    float lo[2] = {1e30f, 1e30f}, hi[2] = {-1e30f, -1e30f};
    order.clear();
    for (int i = 0; i < n; ++i) {
        const Vec3 p = between(o, parcels[size_t(i)].p);
        const float u = dot(p, a), v = dot(p, c);
        lo[0] = minf(lo[0], u); hi[0] = maxf(hi[0], u);
        lo[1] = minf(lo[1], v); hi[1] = maxf(hi[1], v);
        order.emplace_back(-dot(p, s), i);
    }
    std::sort(order.begin(), order.end());
    const float cell = maxf(0.25f, maxf(hi[0] - lo[0], hi[1] - lo[1]) / float(kSun - 1));
    std::fill(column.begin(), column.end(), 0.0f);
    for (auto [unused, i] : order) {
        (void)unused;
        Parcel& k = parcels[size_t(i)];
        const Vec3 p = between(o, k.p);
        const float u = (dot(p, a) - lo[0]) / cell, v = (dot(p, c) - lo[1]) / cell;
        const int cu = std::clamp(int(u + 0.5f), 0, kSun - 1), cv = std::clamp(int(v + 0.5f), 0, kSun - 1);
        k.sunLight = det::exp(-column[size_t(cv * kSun + cu)]);
        const float r = k.b / cell, tau = minf(depth(k) * k.fade * 0.67f, 6.0f);  // mean way through a ball: 4 b / 3
        if (r < 0.75f) { column[size_t(cv * kSun + cu)] += tau * minf(1.0f, 3.14159f * r * r); continue; }
        const int u0 = std::max(0, int(u - r)), u1 = std::min(kSun - 1, int(u + r) + 1), v0 = std::max(0, int(v - r)), v1 = std::min(kSun - 1, int(v + r) + 1);
        for (int y = v0; y <= v1; ++y) {  // row by row across the disc: this is the dearest loop of a step
            const float dy = float(y) - v, rest = r * r - dy * dy;
            if (rest < 0) continue;
            const float half = std::sqrt(rest);
            const int from = std::max(u0, int(std::ceil(u - half))), to = std::min(u1, int(std::floor(u + half)));
            float* row = &column[size_t(y * kSun)];
            for (int x = from; x <= to; ++x) row[x] += tau;
        }
    }
}

HotGas::HotGas(const HotParams& p) : d_(new Data) {
    Data& d = *d_;
    d.params = p;
    d.params.maxPuffs = std::max(0, p.maxPuffs);
    d.budget = d.params.maxPuffs;
    d.parcels.reserve(size_t(d.params.maxPuffs));
    d.blasts.resize(size_t(std::max(0, p.maxBlasts)));
    d.burners.resize(size_t(std::max(0, p.maxFlames)));
    d.heated.reserve(512);
    d.order.reserve(size_t(d.params.maxPuffs));
    d.weights.reserve(size_t(d.params.maxPuffs));
    d.groups.resize(d.blasts.size() * 3 + 3);
    d.column.resize(kSun * kSun);
    d.setAir();
}
HotGas::~HotGas() = default;

void HotGas::weather(float temperature, float humidity, float pressure) {
    Data& d = *d_;
    if (std::isfinite(temperature)) d.params.ambient = temperature;
    if (std::isfinite(humidity)) d.params.humidity = humidity;
    if (pressure > 1000 && std::isfinite(pressure)) d.params.pressure = pressure;
    d.setAir();
}

void HotGas::burner(const HotBurner& in) {
    Data& d = *d_;
    if (!std::isfinite(in.power) || !std::isfinite(in.position.x + in.position.y + in.position.z) || !(in.diameter > 0) || !std::isfinite(in.diameter)) return;
    Burner* at = nullptr;
    for (Burner& b : d.burners) if (b.used && b.key == in.key) at = &b;
    if (!(in.power >= 1)) { if (at) at->used = false; return; }  // less than a watt is out
    if (!at)
        for (Burner& b : d.burners)
            if (!b.used) {
                b = Burner{};
                b.used = true;
                b.key = in.key;
                b.seed = random01(d.params.seed, 0, in.key, 0);
                at = &b;
                break;
            }
    if (!at) return;
    at->p = in.position;
    at->d = clampf(in.diameter, 0.02f, 100.0f);
    at->power = minf(in.power, 1e10f);
    at->gas = in.gas;
    at->fire = at->power * (in.gas ? 1.0f : woodFire(at->damp));
    at->automatic = false;
}

void HotGas::blast(const HotBlast& b) { d_->startBlast(b); }

void HotGas::step(float dt, const Environment* air) {
    Data& d = *d_;
    if (!(dt >= 1e-6f) || !std::isfinite(dt)) return;  // velocities are differences over dt
    if (air) {
        if (air->params.ambientTemperature != d.params.ambient || air->params.ambientPressure != d.params.pressure) { d.params.ambient = air->params.ambientTemperature; d.params.pressure = air->params.ambientPressure; d.setAir(); }
        if (d.params.findFires) d.findBurners(*air);
    }
    d.time += double(dt);
    d.stepBurners(dt, air);
    d.stepBlasts(dt, air);
    d.stepParcels(dt, air);
    // ---- what can no longer be seen goes, into the totals
    size_t kept = 0;
    for (size_t i = 0; i < d.parcels.size(); ++i) {
        Parcel& k = d.parcels[i];
        const float tau = d.depth(k), warm = k.T - d.params.ambient;
        const bool thin = tau < 0.01f && warm < 100 && !(k.fuel > 1e-6) && k.age > 0.5f;
        const bool old = k.age >= k.life;
        if (thin || old) { d.drop(k); continue; }
        k.fade = clampf((tau - 0.01f) / 0.09f + clampf((warm - 100) / 400.0f, 0.0f, 1.0f), 0.0f, 1.0f);
        k.fade = minf(k.fade, clampf((k.life - k.age) / (0.4f * k.life), 0.0f, 1.0f));
        if (kept != i) d.parcels[kept] = k;
        ++kept;
    }
    d.parcels.resize(kept);
    d.light();
}

void HotGas::setBudget(int puffs) {
    Data& d = *d_;
    d.budget = std::clamp(puffs, 0, d.params.maxPuffs);
    while (!d.parcels.empty() && int(d.parcels.size()) > d.budget) d.makeRoom();
}

int HotGas::puffs(HotPuff* out, int max) const {
    const Data& d = *d_;
    const int n = std::max(0, std::min(max, int(d.parcels.size())));
    for (int i = 0; i < n; ++i) {
        const Parcel& k = d.parcels[size_t(i)];
        const bool ball = k.type == kBall;
        const float grow = ball ? kDraw : 1.0f;
        HotPuff& o = out[i];
        o.x = float(k.p.x); o.y = float(k.p.y); o.z = float(k.p.z);
        o.radius = k.b * grow;
        o.vx = k.v.x; o.vy = k.v.y; o.vz = k.v.z;
        o.temperature = k.T;
        o.extinction = d.extinction(k) / grow;  // the same depth of soot across the larger ball
        o.flame = k.flame;
        o.sunLight = k.sunLight;
        o.age = k.age;
        o.seed = k.seed;
        o.kind = k.type == kDust ? 2.0f : ball && k.T > 900 ? 0.0f : 1.0f;
        o.fade = k.fade;
        o.stretch = k.stretch;
        const float fog = k.fog, all = kExtinctionPerSoot * k.soot + k.soil + fog;
        o.soil = all > 0 ? k.soil / all : 0;
        o.mist = all > 0 ? fog / all : 0;
        o.shade = k.shade;
        o.petrol = k.petrol ? 1.0f : 0.0f;
    }
    return n;
}

int HotGas::flames(HotFlame* out, int max) const {
    const Data& d = *d_;
    int n = 0;
    for (const Burner& b : d.burners) {
        if (!b.used || !(b.power > 0) || n >= max) continue;
        HotFlame& o = out[n++];
        o.x = float(b.p.x); o.y = float(b.p.y); o.z = float(b.p.z);
        o.diameter = b.d;
        o.power = b.fire;
        o.height = maxf(0, 0.235f * det::pow(b.fire * 1e-3f, 0.4f) - 1.02f * b.d);
        o.puffHz = 1.5f / std::sqrt(b.d);
        o.phase = b.phase;
        o.windX = b.windX;
        o.windZ = b.windZ;
        o.seed = b.seed;
        o.blue = float(b.gas);
    }
    return n;
}

int HotGas::lights(HotLight* out, int max) const {
    const Data& d = *d_;
    int n = 0;
    const int most = std::min(max, 4);
    auto put = [&](const HotLight& l) {
        int at = n;
        while (at > 0 && out[at - 1].power < l.power) --at;
        if (at >= most) return;
        for (int i = std::min(n, most - 1); i > at; --i) out[i] = out[i - 1];
        out[at] = l;
        n = std::min(n + 1, most);
    };
    for (const Blast& s : d.blasts)
        if (s.used && s.radiated > 100) put({float(s.glowAt.x), float(s.glowAt.y), float(s.glowAt.z), s.glowR, s.radiated, s.glowT, 0, 0});
    for (const Burner& b : d.burners) {
        if (!b.used || !(b.power > 0)) continue;
        const float height = maxf(0, 0.235f * det::pow(b.fire * 1e-3f, 0.4f) - 1.02f * b.d);
        put({float(b.p.x), float(b.p.y) + 0.5f * height, float(b.p.z), 0.5f * b.d, 0.3f * b.fire * (1 + 0.3f * det::sin(6.2831853f * b.phase)), 1400, 0, 0});   // it swells as it puffs
    }
    return n;
}

int HotGas::shocks(HotShock* out, int max) const {
    const Data& d = *d_;
    int n = 0;
    for (const Blast& s : d.blasts) {
        if (!s.used || !(s.over > 0) || !(s.front > 0) || n >= max) continue;
        const float x = s.over / d.params.pressure;
        HotShock& o = out[n++];
        o = {float(s.p.x), float(s.p.y), float(s.p.z), s.front, s.over, s.age, 0.3f + 0.02f * s.front, (7 + 6 * x) / (7 + x) - 1, 0, 0, 0, det::exp(-s.age / (0.012f * maxf(s.W3, 0.3f)))};
        // ---- fog where the suction behind the front cools damp air below its dew point: out to a radius that falls out
        // of the humidity, for as long as the suction lasts
        const float sound = std::sqrt(1.4f * d.params.pressure / d.rhoAir), back = maxf(s.front - sound * suctionTime(s.W3), 1.6f * s.W3);
        float reach = 0;
        for (float r = s.front; r > back; r -= 0.05f * s.front) if (supersaturation(d.params.ambient, d.params.humidity, suction(s.W3, r), d.params.pressure) > 0) { reach = r; break; }
        if (reach > back) {
            const float mid = suction(s.W3, 0.5f * (reach + back)), more = supersaturation(d.params.ambient, d.params.humidity, mid, d.params.pressure);
            const float water = maxf(more, 0) * mixingRatio(saturation(d.params.ambient), d.params.pressure) * d.rhoAir;   // kg/m^3
            o.cloudInner = back; o.cloudOuter = reach;
            o.cloud = 1 - det::exp(-tuned::kDroplets * water * (reach - back));
        }
    }
    return n;
}

HotTotals HotGas::totals() const {
    const Data& d = *d_;
    HotTotals t;
    t.fuelEnergy = d.fuelEnergy;
    t.radiated = d.radiated;
    t.droppedEnergy = d.droppedEnergy;
    t.massIn = d.massIn;
    t.droppedMass = d.droppedMass;
    for (const Parcel& k : d.parcels) { t.heat += k.heat + k.fuel * tuned::kFuelHeat; t.mass += k.mass; }
    return t;
}

uint64_t HotGas::stateHash() const {
    const Data& d = *d_;
    StateHash h;
    auto f64 = [&](double v) { uint64_t b; std::memcpy(&b, &v, 8); h.u64(b); };
    auto v3 = [&](Vec3 v) { h.f32(v.x); h.f32(v.y); h.f32(v.z); };
    auto d3v = [&](const DVec3& v) { f64(v.x); f64(v.y); f64(v.z); };
    h.i32(int(d.parcels.size()));
    for (const Parcel& k : d.parcels) {
        d3v(k.p); v3(k.v); v3(k.xi); f64(k.mass); f64(k.heat); f64(k.fuel);
        h.f32(k.air); h.f32(k.soot); h.f32(k.soil); h.f32(k.load); h.f32(k.water); h.f32(k.q); h.f32(k.age); h.f32(k.flame); h.f32(k.sunLight); h.i32(k.owner); h.i32(k.type);
    }
    for (const Blast& s : d.blasts) { h.u8(s.used); if (s.used) { d3v(s.c); v3(s.v); h.f32(s.front); h.f32(s.over); h.f32(s.q); h.f32(s.lift); h.f32(s.massWas); h.f32(s.volumeWas); } }
    for (const Burner& b : d.burners) { h.u8(b.used); if (b.used) { h.u32(b.key); d3v(b.p); h.f32(b.d); h.f32(b.power); h.f32(b.phase); } }
    f64(d.fuelEnergy); f64(d.radiated); f64(d.droppedEnergy); f64(d.massIn); f64(d.droppedMass);
    return h.value();
}

}  // namespace d3::phys::dim3
