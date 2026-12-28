// What both vehicles have: seats, steering wheel, and the last step that puts a car together.
#include "skin.h"

namespace models {
using namespace kit;

Out steeringWheel(double radius) {   // turns about Z, looks along -z
    Out o, r;
    std::vector<Turned> ring;
    for (int i = 0; i <= 10; ++i) { const double t = 2 * kPi * i / 10; ring.push_back({radius + 0.0155 * det::cos(t), 0.0165 * det::sin(t)}); }
    turnedX(r, MaterialId::InteriorDark, ring, 36, 5);
    put(o, r, turnY(-kPi / 2), {});
    // three arms that run into a soft cushion
    const Field f = [&](V p) {
        const double q = det::hypot(p.x, p.y), dish = 0.020 * (1 - step(0.06, radius, q));
        const double pad = smax(smax(std::fabs(p.x) - 0.072 + 0.10 * std::max(0.0, -p.y - 0.01), std::fabs(p.y + 0.004) - 0.058, 0.035), std::fabs(p.z - 0.004 - dish) - 0.024 + 0.9 * sq(q), 0.016);
        const double wide = 0.016 + 0.010 * (1 - step(0.06, radius * 0.8, q));
        const double flat = std::fabs(p.z - 0.004 - dish) - 0.007;
        const double arms = std::min(std::max(std::fabs(p.y + 0.012) - wide, 0.0 - std::fabs(p.x)), std::max(std::fabs(p.x) - wide * 1.15, p.y));
        return smin(pad, smax(smax(arms, flat, 0.007), q - radius, 0.0), 0.014);
    };
    Mesh m = net(f, {-radius - 0.01, -radius - 0.01, -0.03}, {radius + 0.01, 0.07, 0.06}, 0.0105);
    const Field pad = [](V p) { return smax(std::fabs(p.x) - 0.066 + 0.10 * std::max(0.0, -p.y - 0.01), std::fabs(p.y + 0.004) - 0.052, 0.030); };
    cut(m, f, pad); relabel(m, [&](V p, int) { return pad(p) < 0 || p.z > 0.034 ? 0 : 1; });
    thin(m, 0.0016, &f, 0.2, 0, 0.0014);
    put(o, take(m, [](int k) { return k == 0; }), MaterialId::InteriorDark, f, boxUv(5));
    put(o, take(m, [](int k) { return k == 1; }), MaterialId::RimDark, f, boxUv(5));
    for (double s : {-1.0, 1.0}) for (int i = -1; i <= 1; i += 2) block(o, MaterialId::PlasticBlack, {s * 0.098, -0.012 + i * 0.009, -0.006}, {0.011, 0.006, 0.004}, 0.002);     // keys
    { Out b; turnedX(b, MaterialId::Chrome, {{0.0, -0.0045, true}, {0.013, -0.004}, {0.0155, 0.0, true}}, 16); put(o, b, turnY(-kPi / 2), {0, 0.0, -0.0185}); }
    return o;
}

Model assemble(const char* name, PartIn body, const WheelLook& look, const std::vector<V>& hubs, const double* errors, V steeringAt, double lean, std::vector<PartIn> more) {
    PartIn w, c, t;
    w.name = "wheel"; w.kind = Part::Wheel; c.name = "caliper"; c.kind = Part::Caliper; t.name = "steering wheel"; t.kind = Part::SteeringWheel; t.pivot = steeringAt;
    for (const V& h : hubs) for (double q : {h.x, h.y, h.z}) { w.places.push_back(float(q)); c.places.push_back(float(q)); }
    for (int l = 0; l < 3; ++l) { w.lods.push_back(wheel(look, l)); w.errors.push_back(errors[l]); }
    c.lods.push_back(caliper(look, 0, true)); t.lods.push_back(steeringWheel(look.offRoad ? 0.185 : 0.170));
    Out around;     // the wheels darken the body and the body the wheels
    for (const V& h : hubs) put(around, w.lods[1], h.x < 0 ? turnY(kPi) : M3{}, h);
    Occlusion how; how.rays = 40;
    { std::vector<std::pair<const Out*, V>> also{{&around, V{}}}; for (const PartIn& p : more) if (p.kind == Part::Cabin) also.push_back({&p.lods[0], V{}}); occlude({&body}, how, also); }
    occlude({&w, &c}, how, {{&body.lods[1], -hubs[0]}});
    occlude({&t}, how, {{&body.lods[0], V{}}});
    // The cabin by the light that comes through the panes; the coarse one has none, so it is lit with the fine body around
    // it, too. Some of the light that is lost in the corners comes back from the walls.
    for (PartIn& p : more) {
        if (p.kind != Part::Cabin) { occlude({&p}, how, {{&body.lods[0], V{}}}); for (Out::Group& g : p.lods[0].groups) for (Out::Corner& q : g.c) q.ao = std::max(q.ao, 0.45); continue; }
        for (Out& o : p.lods) {
            PartIn one; one.lods = {std::move(o)}; occlude({&one}, how, {{&body.lods[0], V{}}}); o = std::move(one.lods[0]);
            for (Out::Group& g : o.groups) for (Out::Corner& q : g.c) q.ao = 0.07 + 0.93 * q.ao / (1 - 0.30 * (1 - q.ao));
        }
    }
    Model r; r.name = name;
    std::vector<PartIn> all{body, w, c, t}; all.insert(all.end(), more.begin(), more.end());
    finish(r, all);
    r.parts[3].turn[0] = float(det::sin(lean / 2)); r.parts[3].turn[3] = float(det::cos(lean / 2));   // the column goes up to the driver
    return r;
}

}  // namespace models
