// D3 Physics 2D: the built-in lightweight light.
//
// Two things, both on the geometry the physics already has:
//   1. traceLight(): follow a ray through one world - mirror reflection, refraction by
//      Snell's law, absorption - and return the segments. This is the answer to
//      "how and where do the light rays go", for D3 Graphics or for gameplay.
//   2. LayerScene: the 2D+ model. Ordinary layers are separate 2D worlds at different
//      depths. Light lives in its own light layers; each light layer talks to every
//      ordinary layer, ordinary layers never talk to each other. Every ordinary layer has
//      a `shadows` property: whether its objects cast shadows, whether shadows fall on it,
//      and how dense its shadows are.
//      - Sun: parallel rays; a shadow keeps its size at any depth, it only shifts.
//      - Lamp: rays from a point; a shadow grows with the distance behind the object.
//
// Honest limits: reflectance and transmittance are constants of the material (no Fresnel
// dependence on angle), surfaces are perfect mirrors (no diffuse scattering), light
// inside one layer does not shade that same layer.
#pragma once

#include <string>
#include <vector>

#include "d3/core/bridge.h"
#include "d3/physics/d2/world.h"

namespace d3::phys::d2 {

struct LightSegment {
    Vec2 a, b;
    float energy = 0;  // carried along this segment, 1 = the source ray
    int hitShape = -1; // shape at b, -1 if the ray left the scene
    bool inside = false;  // travelling through a transparent body
};

struct TraceParams {
    int maxSegments = 32;
    float minEnergy = 0.005f;
    float maxDistance = 1000.0f;
};

// materials[shape material index]; shapes without a material absorb the ray.
std::vector<LightSegment> traceLight(const World& w, const Material* materials, int materialCount, Vec2 origin, Vec2 direction,
                                     const TraceParams& params = {});

// Share of light that gets from a to b in a straight line (1 = clear, 0 = blocked);
// transparent bodies on the way multiply by their transmittance.
float lightTransmission(const World& w, const Material* materials, int materialCount, Vec2 a, Vec2 b);

// World as the shared geometry source for other engines.
class WorldGeometry : public IGeometrySource2D {
public:
    WorldGeometry(const World& w, const Material* materials, int materialCount) : w_(w), m_(materials), n_(materialCount) {}
    GeometryHit2D raycast(float ox, float oy, float dx, float dy) const override;
    bool pointInside(float x, float y) const override { return w_.overlapPoint({x, y}) >= 0; }

private:
    const World& w_;
    const Material* m_;
    int n_;
};

// ---- 2D+ ----------------------------------------------------------------------------

struct ShadowProps {
    bool cast = true;      // objects of this layer block light for layers behind them
    bool receive = true;   // shadows of other layers fall on this layer
    float strength = 1.0f; // 0..1, density of the shadows this layer casts
};

struct SceneLayer {
    std::string name;
    const World* world = nullptr;
    float depth = 0;  // position along the depth axis; any unit, only ratios matter
    ShadowProps shadows;
};

enum class LightKind { Sun, Lamp };

struct LightLayer {
    std::string name;
    LightKind kind = LightKind::Sun;
    float intensity = 1.0f;
    // Sun: direction of travel (x, y in the layer plane, z along depth; z must not be 0).
    Vec2 direction{0, 0};
    float directionDepth = 1.0f;
    // Lamp: position in the plane and along depth.
    Vec2 position;
    float depth = 0;
    float range = 0;            // lamp: distance at which intensity is as given; 0 = no falloff
    uint32_t affects = 0xFFFFFFFFu;  // bit i: this light lights ordinary layer i
};

class LayerScene : public ILightProvider2D {
public:
    int addLayer(const SceneLayer& layer) { layers_.push_back(layer); return int(layers_.size()) - 1; }
    int addLight(const LightLayer& light) { lights_.push_back(light); return int(lights_.size()) - 1; }
    SceneLayer& layer(int i) { return layers_[size_t(i)]; }
    LightLayer& light(int i) { return lights_[size_t(i)]; }
    int layerCount() const { return int(layers_.size()); }
    int lightCount() const { return int(lights_.size()); }

    // Sum over all light layers, each with the shadows of the layers between it and the point.
    float illuminance(int layer, float x, float y) const override;
    // The same for one light layer: 0..intensity.
    float illuminanceFrom(int light, int layer, Vec2 p) const;

    // If set, illuminance() is answered by this provider (D3 Graphics) instead of the built-in model.
    void setProvider(const ILightProvider2D* provider) { provider_ = provider; }

    // layer/<name>/shadows/{cast,receive,strength}, light/<name>/{intensity,...}
    void registerProperties(PropertyRegistry& reg, const std::string& prefix);

private:
    std::vector<SceneLayer> layers_;
    std::vector<LightLayer> lights_;
    const ILightProvider2D* provider_ = nullptr;
};

}  // namespace d3::phys::d2
