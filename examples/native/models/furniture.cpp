// What both vehicles have: seats, steering wheel, and the last step that puts a car together.
#include "skin.h"

namespace models {
using namespace kit;

Out seat(double x, double y, double z, double error) {
    const Field f = [&](V p0) {
        const V p{std::fabs(p0.x - x), p0.y - y, p0.z - z};
        const double cushion = boxField(turnX(-0.16) * (p - V{0, 0.385, -0.12}), {0.235, 0.085, 0.27}, 0.055);
        const V b = turnX(0.36) * (p - V{0, 0.70, -0.49});
        double back = boxField(b, {0.225 - 0.10 * step(0.1, 0.36, b.y), 0.33, 0.065}, 0.05);
        const double wing = capsuleField(b, {0.205, -0.22, 0.045}, {0.190, 0.14, 0.055}, 0.045), wing2 = capsuleField(p, {0.215, 0.435, -0.30}, {0.215, 0.445, 0.08}, 0.048);
        back = smin(back, wing, 0.05);
        const double head = boxField(b - V{0, 0.375, 0.012}, {0.115, 0.085, 0.045}, 0.04);
        return smin(smin(smin(cushion, wing2, 0.05), back, 0.03), head, 0.04);
    };
    Mesh s = net(f, V{x, y, z} + V{-0.33, 0.24, -0.86}, V{x, y, z} + V{0.33, 1.16, 0.22}, 0.026);
    relabel(s, [&](V p, int) { return std::fabs(p.x - x) < 0.135 ? 1 : 0; });
    thin(s, error, &f, 0.4);
    Out o;
    put(o, take(s, [](int k) { return k == 1; }), MaterialId::Leather, f, boxUv(4));
    put(o, take(s, [](int k) { return k == 0; }), MaterialId::InteriorDark, f, boxUv(4));
    return o;
}

Out steeringWheel(double radius) {   // turns about Z
    Out o, r;
    std::vector<Turned> ring;
    for (int i = 0; i <= 8; ++i) { const double t = 2 * kPi * i / 8; ring.push_back({radius + 0.0155 * std::cos(t), 0.0155 * std::sin(t)}); }
    turnedX(r, MaterialId::InteriorDark, ring, 24, 4);
    put(o, r, turnY(-kPi / 2), {});
    block(o, MaterialId::InteriorDark, {0, -0.005, 0.012}, {0.058, 0.045, 0.018}, 0.012);
    const double arm = (radius - 0.06) / 2;
    for (int i = -1; i <= 1; i += 2) block(o, MaterialId::RimDark, {(0.055 + arm) * i, 0.0, 0.006}, {arm, 0.014, 0.006}, 0.004);
    block(o, MaterialId::RimDark, {0, -0.045 - arm, 0.006}, {0.014, arm, 0.006}, 0.004);
    return o;
}

Model assemble(const char* name, PartIn body, const WheelLook& look, const std::vector<V>& hubs, const double* errors, V steeringAt, double lean) {
    PartIn w, c, t;
    w.name = "wheel"; w.kind = Part::Wheel; c.name = "caliper"; c.kind = Part::Caliper; t.name = "steering wheel"; t.kind = Part::SteeringWheel; t.pivot = steeringAt;
    for (const V& h : hubs) for (double q : {h.x, h.y, h.z}) { w.places.push_back(float(q)); c.places.push_back(float(q)); }
    for (int l = 0; l < 3; ++l) { w.lods.push_back(wheel(look, l)); w.errors.push_back(errors[l]); }
    c.lods.push_back(caliper(look, 0, true)); t.lods.push_back(steeringWheel(look.offRoad ? 0.185 : 0.170));
    Out around;     // the wheels darken the body and the body the wheels
    for (const V& h : hubs) put(around, w.lods[1], h.x < 0 ? turnY(kPi) : M3{}, h);
    Occlusion how; how.rays = 40;
    occlude({&body}, how, {{&around, V{}}});
    occlude({&w, &c}, how, {{&body.lods[1], -hubs[0]}});
    occlude({&t}, how, {{&body.lods[0], V{}}});
    Model r; r.name = name;
    finish(r, {body, w, c, t});
    r.parts.back().turn[0] = float(std::sin(lean / 2)); r.parts.back().turn[3] = float(std::cos(lean / 2));   // the column goes up to the driver
    return r;
}

}  // namespace models
