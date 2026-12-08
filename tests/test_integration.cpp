// Everything together in one small scene, the way a game would use it:
//   a microcontroller closes a relay -> a 12 V heater warms a methane-air mixture ->
//   the mixture ignites (chemistry) -> the controller sees the temperature and cuts the
//   heater (logic + circuit) -> the released heat throws a lid into the air (rigid
//   bodies) -> the lid lands with a clang (sound) -> while it flies, its shadow leaves
//   the spot under it (2D+ light layers).
#include <cinttypes>
#include <cmath>

#include "check.h"
#include "d3/core/hash.h"
#include "d3/physics/chem.h"
#include "d3/physics/d2/light.h"
#include "d3/physics/elec.h"
#include "d3/physics/sound.h"

using namespace d3;
using namespace d3::phys;
using namespace d3::phys::d2;

int main() {
    const Material* mats = builtinMaterials();
    const float dt = 1 / 60.0f;

    // --- electricity: thermostat-style controller, relay, heater
    elec::Logic logic;
    int sensor = logic.input(300), limit = logic.input(1000);
    int heaterOn = logic.less(sensor, limit);  // heat while below 1000 K
    elec::Circuit circuit;
    int vcc = circuit.addNode(), hot = circuit.addNode();
    circuit.battery(elec::Circuit::kGround, vcc, 12.0, 0.01);
    int relay = circuit.switchPart(vcc, hot);
    int heater = circuit.resistor(hot, elec::Circuit::kGround, 6.0);

    // --- chemistry: a small pocket of methane and air
    chem::Chemistry chemistry = chem::Chemistry::standard();
    chem::RateTable rates(chemistry);
    chem::Mixture gas(chemistry, 0.001, 300.0);
    int CH4 = chemistry.findSubstance("CH4"), O2 = chemistry.findSubstance("O2"), N2 = chemistry.findSubstance("N2");
    gas.add(CH4, 0.001); gas.add(O2, 0.002); gas.add(N2, 0.008);
    int eC = chem::findElement("C"), eH = chem::findElement("H"), eO = chem::findElement("O");
    double c0 = gas.elementMoles(eC), h0 = gas.elementMoles(eH), o0 = gas.elementMoles(eO);

    // --- rigid bodies: a steel lid resting on a concrete floor
    World world;
    {
        BodyDef gd; gd.type = BodyType::Static; gd.position = {0, -0.5f};
        ShapeDef gs; gs.material = kConcrete;
        world.addBox(world.createBody(gd), 20, 0.5f, gs);
    }
    BodyDef ld; ld.position = {0, 0.025f};
    int lid = world.createBody(ld);
    ShapeDef ls; ls.material = kSteel; ls.density = 100.0f; ls.restitution = 0.2f;
    world.addBox(lid, 0.2f, 0.025f, ls);

    // --- light: the lid's layer shades a backdrop layer behind it; the sun shines straight in
    World backdrop;
    LayerScene scene;
    scene.addLayer({"objects", &world, 0.0f, {}});
    int back = scene.addLayer({"backdrop", &backdrop, 1.0f, {}});
    LightLayer sun; sun.name = "sun"; sun.kind = LightKind::Sun; sun.direction = {0, 0}; sun.directionDepth = 1.0f;
    scene.addLight(sun);
    const Vec2 spot = {0.0f, 0.025f};  // behind the resting lid

    // --- sound: a listener two metres away
    SoundRecorder ear(world, mats, kBuiltinMaterialCount, {2.0f, 1.0f});

    float ignitedAt = -1, heaterOffAt = -1, peakHeight = 0, energyIn = 0;
    bool spotDarkAtStart = scene.illuminance(back, spot.x, spot.y) == 0.0f, spotLitInFlight = false;
    int impactsAfterIgnition = 0;
    for (int frame = 0; frame < 60 * 30; ++frame) {
        float t = float(frame) * dt;
        // controller
        double T = gas.temperature();
        logic.set(sensor, uint16_t(T > 65535.0 ? 65535.0 : T));
        logic.tick();
        circuit.setSwitch(relay, logic.get(heaterOn) != 0);
        circuit.solve();
        if (heaterOffAt < 0 && ignitedAt >= 0 && circuit.power(heater) == 0.0) heaterOffAt = t;
        // heater -> gas, then the reactions
        double joule = circuit.power(heater) * double(dt);
        energyIn += float(joule);
        gas.addHeat(joule);
        double released = 0;
        for (int s = 0; s < 20; ++s) released += gas.step(double(dt) / 20, &rates);
        if (ignitedAt < 0 && gas.temperature() > 1500.0) ignitedAt = t;
        // game rule of this scene: 1 % of the heat released becomes kinetic energy of the lid
        if (released > 1.0) {
            float v = std::sqrt(2.0f * 0.01f * float(released) / world.mass(lid));
            world.applyImpulse(lid, {0, world.mass(lid) * v}, world.centerOfMass(lid));
        }
        world.step(dt);
        size_t before = ear.events().size();
        emitSoundEvents(world, mats, kBuiltinMaterialCount, ear, 0.05f);
        if (ignitedAt >= 0)
            for (size_t k = before; k < ear.events().size(); ++k) impactsAfterIgnition += ear.events()[k].kind == SoundEvent::Impact;
        peakHeight = std::fmax(peakHeight, world.position(lid).y);
        if (world.position(lid).y > 0.1f && scene.illuminance(back, spot.x, spot.y) == 1.0f) spotLitInFlight = true;
    }
    std::printf("ignition at %.2f s after %.0f J of heating; heater cut at %.2f s; lid rose to %.3f m; %d impact(s); %zu samples of sound\n",
                ignitedAt, energyIn, heaterOffAt, peakHeight, impactsAfterIgnition, ear.buffer().size());

    CHECK(ignitedAt > 1.0f && ignitedAt < 20.0f, "ignition at %g s", ignitedAt);
    CHECK(heaterOffAt >= ignitedAt && heaterOffAt < ignitedAt + 0.1f, "controller cut the heater at %g s, ignition was at %g", heaterOffAt, ignitedAt);
    CHECK(gas.moles(CH4) < 1e-9, "methane left: %g mol", gas.moles(CH4));
    CHECK(std::fabs(gas.elementMoles(eC) - c0) < 1e-15 && std::fabs(gas.elementMoles(eH) - h0) < 1e-15 && std::fabs(gas.elementMoles(eO) - o0) < 1e-15, "atoms not conserved");
    CHECK(peakHeight > 0.1f, "lid rose only to %g m", peakHeight);
    CHECK(std::fabs(world.position(lid).y - 0.025f) < 0.01f && length(world.linearVelocity(lid)) < 0.01f, "lid did not come back to rest: y = %g", world.position(lid).y);
    CHECK(impactsAfterIgnition >= 1 && !ear.buffer().empty(), "no landing sound");
    CHECK(spotDarkAtStart && spotLitInFlight, "shadow: dark at start %d, lit in flight %d", int(spotDarkAtStart), int(spotLitInFlight));
    CHECK(scene.illuminance(back, spot.x, spot.y) == 0.0f, "shadow did not return with the lid");

    StateHash h;
    h.u64(world.stateHash()); h.u64(gas.stateHash()); h.u64(logic.stateHash()); h.u64(circuit.stateHash());
    for (float s : ear.buffer()) h.f32(s);
    std::printf("scene hash: 0x%016" PRIx64 "\n", h.value());
    const uint64_t golden = 0x8649fff31cdefbd5ULL;
    CHECK(h.value() == golden, "scene hash 0x%016" PRIx64 " differs from golden 0x%016" PRIx64, h.value(), golden);
    return finish("integration");
}
