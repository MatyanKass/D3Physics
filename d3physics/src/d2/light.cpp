#include "d3/physics/d2/light.h"

namespace d3::phys::d2 {

namespace {
const Material* materialOf(const World& w, const Material* mats, int n, int shape) {
    int m = w.shapeMaterial(shape);
    return (mats && m >= 0 && m < n) ? &mats[m] : nullptr;
}
constexpr float kNudge = 1e-4f;  // m: step off a surface so the next ray does not re-hit it
}  // namespace

std::vector<LightSegment> traceLight(const World& w, const Material* mats, int n, Vec2 origin, Vec2 direction, const TraceParams& params) {
    struct Ray { Vec2 o, d; float energy; int insideShape; };
    std::vector<LightSegment> out;
    std::vector<Ray> stack;
    stack.push_back({origin, normalize(direction), 1.0f, -1});
    while (!stack.empty() && int(out.size()) < params.maxSegments) {
        Ray r = stack.back();
        stack.pop_back();
        if (r.energy < params.minEnergy) continue;
        LightSegment seg;
        seg.a = r.o;
        seg.energy = r.energy;
        seg.inside = r.insideShape >= 0;
        RayHit h = r.insideShape >= 0 ? w.raycastExit(r.insideShape, r.o, r.d) : w.raycast(r.o, r.d * params.maxDistance);
        if (!h.hit) {
            seg.b = r.o + r.d * params.maxDistance;
            out.push_back(seg);
            continue;
        }
        seg.b = h.point;
        seg.hitShape = h.shape;
        out.push_back(seg);
        const Material* m = materialOf(w, mats, n, h.shape);
        if (!m) continue;  // unknown surface: absorbed
        float n1 = r.insideShape >= 0 ? m->ior : 1.0f, n2 = r.insideShape >= 0 ? 1.0f : m->ior;
        Vec2 nrm = r.insideShape >= 0 ? -h.normal : h.normal;  // against the incoming ray
        float cosi = -dot(nrm, r.d);
        Vec2 refl = r.d + nrm * (2.0f * cosi);
        float R = m->reflectance, T = m->transmittance;
        bool refracted = false;
        if (T > 0) {
            float eta = n1 / n2, k = 1.0f - eta * eta * (1.0f - cosi * cosi);
            if (k >= 0) {  // Snell: n1 sin(i) = n2 sin(t)
                Vec2 t = normalize(r.d * eta + nrm * (eta * cosi - std::sqrt(k)));
                // entering: the body's transmittance is charged once, at entry
                float e = r.insideShape >= 0 ? r.energy : r.energy * T;
                stack.push_back({h.point + t * kNudge, t, e, r.insideShape >= 0 ? -1 : h.shape});
                refracted = true;
            }
        }
        // reflection; under total internal reflection everything stays inside
        float re = r.insideShape >= 0 ? (refracted ? 0.0f : r.energy) : r.energy * R;
        if (re >= params.minEnergy) stack.push_back({h.point + refl * kNudge, refl, re, r.insideShape});
    }
    return out;
}

float lightTransmission(const World& w, const Material* mats, int n, Vec2 a, Vec2 b) {
    float t = 1.0f;
    Vec2 o = a;
    for (int guard = 0; guard < 64 && t > 0; ++guard) {
        Vec2 d = b - o;
        if (lengthSq(d) < 1e-12f) break;
        RayHit h = w.raycast(o, d);
        if (!h.hit) break;
        const Material* m = materialOf(w, mats, n, h.shape);
        t *= m ? m->transmittance : 0.0f;
        if (t <= 0) break;
        Vec2 dir = normalize(d);
        RayHit e = w.raycastExit(h.shape, h.point + dir * kNudge, dir);
        if (!e.hit) break;
        if (dot(e.point - a, dir) >= dot(b - a, dir)) break;  // b is inside this body
        o = e.point + dir * kNudge;
    }
    return t;
}

GeometryHit2D WorldGeometry::raycast(float ox, float oy, float dx, float dy) const {
    RayHit h = w_.raycast({ox, oy}, {dx, dy});
    GeometryHit2D g;
    if (!h.hit) return g;
    g.hit = true; g.x = h.point.x; g.y = h.point.y; g.nx = h.normal.x; g.ny = h.normal.y;
    g.fraction = h.fraction; g.shape = h.shape; g.body = h.body;
    g.material = materialOf(w_, m_, n_, h.shape);
    return g;
}

float LayerScene::illuminanceFrom(int li, int layerIndex, Vec2 p) const {
    const LightLayer& L = lights_[size_t(li)];
    const SceneLayer& target = layers_[size_t(layerIndex)];
    if (layerIndex < 32 && !(L.affects & (1u << layerIndex))) return 0.0f;
    float lit = L.intensity;
    if (L.kind == LightKind::Lamp) {
        float dz = target.depth - L.depth;
        if (L.range > 0) {
            float d2 = lengthSq(p - L.position) + dz * dz;
            lit *= (L.range * L.range) / (d2 > 1e-12f ? d2 : 1e-12f);  // inverse square
        }
    } else if (L.directionDepth == 0) return 0.0f;
    if (!target.shadows.receive) return lit;
    for (size_t c = 0; c < layers_.size(); ++c) {
        const SceneLayer& caster = layers_[c];
        if (int(c) == layerIndex || !caster.shadows.cast || !caster.world || caster.shadows.strength <= 0) continue;
        if (c < 32 && !(L.affects & (1u << c))) continue;  // a light that ignores a layer is not blocked by it
        Vec2 q;  // where the ray to p crosses the caster's plane
        if (L.kind == LightKind::Sun) {
            float k = (target.depth - caster.depth) / L.directionDepth;  // > 0: the caster is upstream
            if (!(k > 0)) continue;
            q = p - L.direction * k;  // parallel rays: the same shift for every point, so the size is kept
        } else {
            float span = target.depth - L.depth;
            if (span == 0) continue;
            float f = (caster.depth - L.depth) / span;  // 0 at the lamp, 1 at the target
            if (!(f > 0 && f < 1)) continue;
            q = L.position + (p - L.position) * f;  // rays spread from a point: the shadow is 1/f times the object
        }
        if (caster.world->overlapPoint(q) >= 0) lit *= 1.0f - (caster.shadows.strength > 1 ? 1.0f : caster.shadows.strength);
    }
    return lit;
}

float LayerScene::illuminance(int layerIndex, float x, float y) const {
    if (provider_) return provider_->illuminance(layerIndex, x, y);
    float sum = 0;
    for (size_t i = 0; i < lights_.size(); ++i) sum += illuminanceFrom(int(i), layerIndex, {x, y});
    return sum;
}

void LayerScene::registerProperties(PropertyRegistry& reg, const std::string& prefix) {
    for (size_t i = 0; i < layers_.size(); ++i) {
        std::string base = prefix + "layer/" + layers_[i].name + "/";
        auto flag = [&](const char* name, bool SceneLayer::* , bool ShadowProps::* field, const char* desc) {
            Property p;
            p.path = base + name; p.type = PropType::Bool; p.units = "1"; p.min = 0; p.max = 1;
            p.def = (layers_[i].shadows.*field) ? 1 : 0;
            p.description = desc;
            p.get = [this, i, field] { return (layers_[i].shadows.*field) ? 1.0 : 0.0; };
            p.set = [this, i, field](double v) { layers_[i].shadows.*field = v != 0; };
            reg.add(std::move(p));
        };
        flag("shadows/cast", nullptr, &ShadowProps::cast, "Objects of this layer block light for the layers behind them");
        flag("shadows/receive", nullptr, &ShadowProps::receive, "Shadows of other layers fall on this layer");
        reg.addFloat(base + "shadows/strength", &layers_[i].shadows.strength, "1", 0, 1, "Density of the shadows this layer casts: 1 = black, 0 = none", PropOrigin::Tuned);
        reg.addFloat(base + "depth", &layers_[i].depth, "m", -1e6, 1e6, "Position of the layer along the depth axis");
    }
    for (size_t i = 0; i < lights_.size(); ++i) {
        std::string base = prefix + "light/" + lights_[i].name + "/";
        reg.addFloat(base + "intensity", &lights_[i].intensity, "lx", 0, 1e9, "Illuminance without shadows (lamp: at the distance `range`)");
        reg.addFloat(base + "depth", &lights_[i].depth, "m", -1e6, 1e6, "Lamp: position along the depth axis");
        reg.addFloat(base + "range", &lights_[i].range, "m", 0, 1e6, "Lamp: distance at which the intensity is as given; 0 = no falloff");
        reg.addFloat(base + "direction/x", &lights_[i].direction.x, "1", -1e3, 1e3, "Sun: travel direction in the plane, X");
        reg.addFloat(base + "direction/y", &lights_[i].direction.y, "1", -1e3, 1e3, "Sun: travel direction in the plane, Y");
        reg.addFloat(base + "direction/depth", &lights_[i].directionDepth, "1", -1e3, 1e3, "Sun: travel direction along depth");
    }
}

}  // namespace d3::phys::d2
