// Property registry: every water parameter is registered, values are reachable by path,
// ranges are enforced, presets apply and reset back to bit-identical defaults.
#include <cstring>

#include "check.h"
#include "d3/physics/water.h"

using namespace d3;
using namespace d3::phys;

int main() {
    WaterTank t;
    t.init(WaterTankDesc{});
    PropertyRegistry reg;
    t.registerProperties(reg, "water/");

    // 1. No parameter without a registry entry: the struct is all floats, generated from
    //    the same list as the entries, so the counts must match exactly.
    size_t fields = sizeof(WaterTankParams) / sizeof(float);
    size_t writable = 0;
    for (const Property& p : reg.all()) writable += p.access != PropAccess::ReadOnly;
    CHECK(writable == fields, "%zu parameters in the struct, %zu registered", fields, writable);

    // 2. Every entry is complete: units, description, sane range, default inside the range.
    for (const Property& p : reg.all()) {
        CHECK(!p.units.empty(), "%s has no units", p.path.c_str());
        CHECK(p.description.size() > 8, "%s has no description", p.path.c_str());
        if (p.access == PropAccess::ReadOnly) continue;
        CHECK(p.min < p.max, "%s has an empty range", p.path.c_str());
        CHECK(p.def >= p.min && p.def <= p.max, "%s default %g outside [%g, %g]", p.path.c_str(), p.def, p.min, p.max);
    }
    // 3. Paths are unique.
    for (size_t a = 0; a < reg.all().size(); ++a)
        for (size_t b = a + 1; b < reg.all().size(); ++b)
            CHECK(reg.all()[a].path != reg.all()[b].path, "duplicate path %s", reg.all()[a].path.c_str());

    // 4. get / set by path reach the live object.
    double v = 0;
    CHECK(reg.get("water/rippleSpeed", v) == PropResult::Ok && float(v) == 0.26f, "rippleSpeed reads %g", v);
    CHECK(reg.set("water/rippleSpeed", 0.3) == PropResult::Ok && t.params().rippleSpeed == 0.3f, "set did not reach the tank");
    CHECK(reg.set("water/rippleSpeed", 5.0) == PropResult::OutOfRange && t.params().rippleSpeed == 0.3f, "out-of-range value accepted");
    CHECK(reg.set("water/stats/volume", 1.0) == PropResult::ReadOnly, "read-only value accepted a write");
    CHECK(reg.set("water/nope", 1.0) == PropResult::NotFound, "unknown path accepted");
    CHECK(reg.get("water/stats/volume", v) == PropResult::Ok && v > 2.7e-3 && v < 2.8e-3, "volume reads %g m^3", v);
    CHECK(reg.list("water/stats/").size() == 6, "%zu stats entries", reg.list("water/stats/").size());

    // 5. Preset: apply, see what differs from defaults, reset - bit-identical to a fresh tank.
    Preset thick{"thick", {{"water/frictionBase", 3.0}, {"water/rippleDamping", 20.0}, {"water/nope", 1.0}}};
    CHECK(reg.apply(thick) == 2, "preset applied %d of 2 valid values", reg.apply(thick));
    Preset d = reg.diff("current", "water/");
    CHECK(d.values.size() == 3, "diff lists %zu changed values, expected 3", d.values.size());
    reg.reset("water/");
    WaterTankParams fresh;
    CHECK(std::memcmp(&t.params(), &fresh, sizeof fresh) == 0, "reset did not restore the defaults bit for bit");
    CHECK(reg.diff("none").values.empty(), "diff not empty after reset");

    // 6. A parameter really changes the simulation: thick water settles faster.
    auto energyAfter = [](float friction) {
        WaterTank w; w.init(WaterTankDesc{});
        w.params().frictionBase = friction;
        for (int i = 0; i < 30; ++i) w.step(1 / 60.0f, vec3(2.0f, -9.81f, 0));
        for (int i = 0; i < 120; ++i) w.step(1 / 60.0f, vec3(0, -9.81f, 0));
        return w.kineticEnergy();
    };
    float thin = energyAfter(0.25f), thickE = energyAfter(5.0f);
    CHECK(thickE < 0.2f * thin, "friction 5 leaves %g, friction 0.25 leaves %g", thickE, thin);
    return finish("registry");
}
