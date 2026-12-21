// Built-in light: ray tracing on physics geometry and the 2D+ light layers.
#include <cmath>

#include "check.h"
#include "d3/physics/d2/light.h"

using namespace d3;
using namespace d3::phys::d2;

static int staticBox(World& w, Vec2 c, float hx, float hy, int material, float angle = 0) {
    BodyDef bd; bd.type = BodyType::Static; bd.position = c; bd.angle = angle;
    int b = w.createBody(bd);
    ShapeDef sd; sd.material = material;
    w.addBox(b, hx, hy, sd);
    return b;
}

// Width of the shadow on a layer along y = 0, by sampling.
static float shadowWidth(const LayerScene& s, int layer, float from, float to) {
    const int n = 20000;
    int dark = 0;
    for (int i = 0; i < n; ++i) {
        float x = from + (to - from) * (float(i) + 0.5f) / float(n);
        if (s.illuminance(layer, x, 0) < 0.5f) ++dark;
    }
    return (to - from) * float(dark) / float(n);
}

int main() {
    const Material* mats = builtinMaterials();

    // 1. Mirror: angle of reflection = angle of incidence, energy = reflectance.
    {
        World w;
        staticBox(w, {0, -0.5f}, 10, 0.5f, kMirror);
        auto segs = traceLight(w, mats, kBuiltinMaterialCount, {-3, 3}, {1, -1});
        CHECK(segs.size() == 2, "mirror: %zu segments, expected 2", segs.size());
        if (segs.size() == 2) {
            CHECK(std::fabs(segs[0].b.x) < 1e-3f && std::fabs(segs[0].b.y) < 1e-3f, "mirror: hit at (%g, %g), expected (0, 0)", segs[0].b.x, segs[0].b.y);
            Vec2 d = normalize(segs[1].b - segs[1].a);
            CHECK(std::fabs(d.x - 0.70710678f) < 1e-4f && std::fabs(d.y - 0.70710678f) < 1e-4f, "mirror: reflected direction (%g, %g)", d.x, d.y);
            CHECK(std::fabs(segs[1].energy - 0.95f) < 1e-6f, "mirror: reflected energy %g, reflectance 0.95", segs[1].energy);
        }
    }
    // 2. Glass slab: Snell's law inside, the exit ray is parallel to the incoming one and
    //    shifted sideways by t sin(i - r) / cos(r).
    {
        World w;
        float t = 1.0f;
        staticBox(w, {0, -0.5f * t}, 20, 0.5f * t, kGlass);
        float inc = 0.5235987756f;  // 30 degrees from the normal
        Vec2 dir = {std::sin(inc), -std::cos(inc)};
        TraceParams tp; tp.minEnergy = 0.05f;  // follow the main ray only
        auto segs = traceLight(w, mats, kBuiltinMaterialCount, Vec2{0, 2} - dir * 0.0f, dir, tp);
        const LightSegment* inside = nullptr;
        const LightSegment* exit = nullptr;
        for (const LightSegment& s : segs) {
            if (s.inside && !inside) inside = &s;
            if (!s.inside && s.a.y < -t + 0.01f) exit = &s;
        }
        CHECK(inside && exit, "slab: no refracted or no exit ray (%zu segments)", segs.size());
        if (inside && exit) {
            Vec2 d = normalize(inside->b - inside->a);
            float sinr = std::fabs(d.x), want = std::sin(inc) / 1.5f;
            CHECK(std::fabs(sinr - want) < 1e-4f, "slab: sin(r) = %g, Snell gives %g", sinr, want);
            Vec2 e = normalize(exit->b - exit->a);
            CHECK(std::fabs(e.x - dir.x) < 1e-4f && std::fabs(e.y - dir.y) < 1e-4f, "slab: exit ray (%g, %g) not parallel to the incoming", e.x, e.y);
            float r = std::asin(want), shift = t * std::sin(inc - r) / std::cos(r);
            Vec2 entry = inside->a;
            float got = std::fabs(cross(exit->a - entry, dir));
            CHECK(std::fabs(got - shift) < 2e-3f, "slab: sideways shift %g m, expected %g", got, shift);
            CHECK(std::fabs(inside->energy - 0.9f) < 1e-6f, "slab: energy inside %g, transmittance 0.9", inside->energy);
        }
    }
    // 3. Total internal reflection: a ray that meets the glass-air face beyond the
    //    critical angle (41.8 degrees for 1.5) stays inside.
    {
        World w;
        staticBox(w, {0, 0}, 5, 0.5f, kGlass);
        TraceParams tp; tp.minEnergy = 0.05f;
        auto segs = traceLight(w, mats, kBuiltinMaterialCount, {-8, 0.2f}, {1, 0.05f}, tp);
        // inside: left face -> top face (grazing, reflected whole) -> right face
        const LightSegment* in1 = nullptr;
        const LightSegment* in2 = nullptr;
        for (const LightSegment& s : segs)
            if (s.inside) { if (!in1) in1 = &s; else if (!in2) in2 = &s; }
        CHECK(in1 && in2, "total internal reflection: fewer than 2 segments inside the glass");
        if (in1 && in2) {
            CHECK(std::fabs(in1->b.y - 0.5f) < 1e-3f, "first inner segment ends at y = %g, expected the top face", in1->b.y);
            CHECK(in2->energy == in1->energy, "energy %g -> %g across total internal reflection, must be kept", in1->energy, in2->energy);
            Vec2 d1 = normalize(in1->b - in1->a), d2 = normalize(in2->b - in2->a);
            CHECK(std::fabs(d1.x - d2.x) < 1e-4f && std::fabs(d1.y + d2.y) < 1e-4f, "inner reflection is not mirror-like");
        }
        bool leak = false;
        for (const LightSegment& s : segs)
            if (!s.inside && s.a.x > -4.9f && s.a.x < 4.9f && std::fabs(s.a.y) > 0.49f && s.energy > 0.5f) leak = true;
        CHECK(!leak, "total internal reflection: light escaped through the long face");
    }
    // 4. Transmission along a line; geometry source for other engines.
    {
        World w;
        staticBox(w, {0, 0}, 0.5f, 2, kGlass);
        staticBox(w, {3, 0}, 0.5f, 2, kConcrete);
        CHECK(std::fabs(lightTransmission(w, mats, kBuiltinMaterialCount, {-2, 0}, {2, 0}) - 0.9f) < 1e-6f, "through glass");
        CHECK(lightTransmission(w, mats, kBuiltinMaterialCount, {-2, 0}, {5, 0}) == 0.0f, "through concrete");
        CHECK(lightTransmission(w, mats, kBuiltinMaterialCount, {-2, 5}, {5, 5}) == 1.0f, "clear path");
        WorldGeometry g(w, mats, kBuiltinMaterialCount);
        GeometryHit2D h = g.raycast(-5, 0, 10, 0);
        CHECK(h.hit && h.material == &mats[kGlass] && std::fabs(h.x + 0.5f) < 1e-5f && h.nx < -0.99f, "geometry source: hit x = %g", h.x);
        CHECK(g.pointInside(3, 0) && !g.pointInside(1.5f, 0), "geometry source: pointInside");
    }
    // 5. 2D+: sun and lamp light layers, per-layer shadows.
    {
        World clouds, groundNear, groundFar, empty;
        staticBox(clouds, {0, 0}, 1.0f, 1.0f, -1);  // a 2 m wide object
        LayerScene s;
        int lc = s.addLayer({"clouds", &clouds, 1.0f, {}});
        int ln = s.addLayer({"near", &groundNear, 2.0f, {}});
        int lf = s.addLayer({"far", &groundFar, 5.0f, {}});
        LightLayer sun; sun.name = "sun"; sun.kind = LightKind::Sun; sun.direction = {0.5f, 0}; sun.directionDepth = 1.0f;
        int isun = s.addLight(sun);
        // Sun: the shadow is as wide as the object on both layers, only shifted.
        float wn = shadowWidth(s, ln, -20, 20), wf = shadowWidth(s, lf, -20, 20);
        CHECK(std::fabs(wn - 2.0f) < 0.01f && std::fabs(wf - 2.0f) < 0.01f, "sun: shadow widths %g and %g m, object is 2 m", wn, wf);
        CHECK(s.illuminance(ln, 0.5f, 0) < 0.5f && s.illuminance(lf, 2.0f, 0) < 0.5f, "sun: shadow not shifted by direction * depth");
        CHECK(s.illuminance(lf, 0.0f, 0) > 0.5f, "sun: far layer is dark straight under the object, the shadow should have moved to x = 2");
        CHECK(s.illuminance(lc, 0.0f, 3.0f) == 1.0f, "sun: the casting layer itself is lit");
        // Lamp: the shadow grows with distance: width = object * (target - lamp) / (object - lamp).
        s.light(isun).intensity = 0;
        LightLayer lamp; lamp.name = "lamp"; lamp.kind = LightKind::Lamp; lamp.position = {0, 0}; lamp.depth = 0.0f;
        int ilamp = s.addLight(lamp);
        wn = shadowWidth(s, ln, -20, 20); wf = shadowWidth(s, lf, -20, 20);
        CHECK(std::fabs(wn - 4.0f) < 0.01f, "lamp: shadow %g m on the layer twice as far as the object, expected 4", wn);
        CHECK(std::fabs(wf - 10.0f) < 0.01f, "lamp: shadow %g m on the layer five times as far, expected 10", wf);
        // strength 0.5 halves the light in the shadow; cast off removes the shadow bit for bit.
        s.layer(lc).shadows.strength = 0.5f;
        CHECK(s.illuminance(ln, 0, 0) == 0.5f, "strength 0.5: illuminance %g in the shadow", s.illuminance(ln, 0, 0));
        s.layer(lc).shadows.cast = false;
        CHECK(s.illuminance(ln, 0, 0) == 1.0f && shadowWidth(s, lf, -20, 20) == 0.0f, "cast off: a shadow remains");
        s.layer(lc).shadows.cast = true; s.layer(lc).shadows.strength = 1.0f;
        s.layer(ln).shadows.receive = false;
        CHECK(s.illuminance(ln, 0, 0) == 1.0f && s.illuminance(lf, 0, 0) == 0.0f, "receive off: only that layer ignores shadows");
        s.layer(ln).shadows.receive = true;
        // two light layers add up; `affects` limits a light to some layers
        s.light(isun).intensity = 0.25f;
        CHECK(std::fabs(s.illuminance(ln, 10, 0) - 1.25f) < 1e-6f, "two lights: %g, expected 1.25", s.illuminance(ln, 10, 0));
        s.light(ilamp).affects = 1u << lf;
        CHECK(std::fabs(s.illuminance(ln, 10, 0) - 0.25f) < 1e-6f, "affects: lamp still lights a layer it should skip");
        // inverse-square falloff of a lamp
        s.light(ilamp).affects = 0xFFFFFFFFu; s.light(isun).intensity = 0; s.light(ilamp).range = 2.0f;
        CHECK(std::fabs(s.illuminance(lf, 30, 0) - 4.0f / (900.0f + 25.0f)) < 1e-6f, "lamp falloff: %g", s.illuminance(lf, 30, 0));
        // registry + replacing the built-in light by an external provider
        PropertyRegistry reg;
        s.registerProperties(reg, "scene/");
        CHECK(reg.set("scene/layer/clouds/shadows/strength", 0.25) == PropResult::Ok && s.layer(lc).shadows.strength == 0.25f, "shadows/strength via the registry");
        CHECK(reg.set("scene/layer/clouds/shadows/cast", 0) == PropResult::Ok && !s.layer(lc).shadows.cast, "shadows/cast via the registry");
        struct Fixed : ILightProvider2D { float illuminance(int, float, float) const override { return 42.0f; } } fixed;
        s.setProvider(&fixed);
        CHECK(s.illuminance(ln, 0, 0) == 42.0f, "external light provider is not used");
    }
    return finish("light");
}
