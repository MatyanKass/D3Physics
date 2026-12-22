// Test rooms for Flux and a small reference path tracer. The tracer shares no code with Flux: it
// finds hits by brute force over the boxes and balls of the scene. Tools and tests only.
#pragma once

#include <algorithm>
#include <cmath>
#include <string>
#include <thread>
#include <vector>

#include "d3/core/image.h"
#include "d3/core/math.h"
#include "d3/physics/d3/flux.h"

namespace fluxref {

using namespace d3::phys::dim3;

struct Item { bool ball = false; Vec3 at, half; float radius = 0; Quat turn; int material = 0; bool moving = false; };
struct Scene {
    std::string name;
    std::vector<Item> items;
    std::vector<FluxMaterial> materials;
    std::vector<LampDef> lamps;
    FluxSun sun;
    FluxSky sky;
    Vec3 eye, target;
    float cell = 0.25f, exposure = 1;
    int levels = 3;
    void box(Vec3 at, Vec3 half, int material, Quat turn = {}, bool moving = false) { Item i; i.at = at; i.half = half; i.material = material; i.turn = turn; i.moving = moving; items.push_back(i); }
    void ball(Vec3 at, float r, int material) { Item i; i.ball = true; i.at = at; i.radius = r; i.material = material; items.push_back(i); }
    // walls of a room whose inside is lo..hi; `skip` leaves out sides (bit 0..5: -x +x -y +y -z +z)
    void room(Vec3 lo, Vec3 hi, float t, const int m[6], int skip = 0) {
        const Vec3 c = (lo + hi) * 0.5f, h = (hi - lo) * 0.5f;
        const float k = 0.5f * t;
        if (!(skip & 1)) box({lo.x - k, c.y, c.z}, {k, h.y + t, h.z + t}, m[0]);
        if (!(skip & 2)) box({hi.x + k, c.y, c.z}, {k, h.y + t, h.z + t}, m[1]);
        if (!(skip & 4)) box({c.x, lo.y - k, c.z}, {h.x + t, k, h.z + t}, m[2]);
        if (!(skip & 8)) box({c.x, hi.y + k, c.z}, {h.x + t, k, h.z + t}, m[3]);
        if (!(skip & 16)) box({c.x, c.y, lo.z - k}, {h.x + t, h.y + t, k}, m[4]);
        if (!(skip & 32)) box({c.x, c.y, hi.z + k}, {h.x + t, h.y + t, k}, m[5]);
    }
    int matte(float r, float g, float b) { FluxMaterial m; m.albedo = {r, g, b, 0.1f}; materials.push_back(m); return int(materials.size()) - 1; }
    void fill(World& w, Flux& f) const {
        for (size_t i = 0; i < materials.size(); ++i) f.setMaterial(uint8_t(i), materials[i]);
        for (const Item& i : items) {
            BodyDef b; b.type = BodyType::Static; b.position = i.at; b.rotation = i.turn; b.material = uint8_t(i.material);
            if (i.ball) w.addSphere(b, i.radius); else w.addBox(b, i.half);
        }
        for (const LampDef& l : lamps) f.addLamp(l);
        f.setSun(sun); f.setSky(sky);
    }
};

struct Tracer {
    const Scene& s;
    struct Fast { Vec3 at, half; Mat3 R; float radius; bool ball; int material; };
    std::vector<Fast> f;
    explicit Tracer(const Scene& scene) : s(scene) { for (const Item& i : s.items) f.push_back({i.at, i.half, toMat3(i.turn), i.radius, i.ball, i.material}); }

    bool cross(const Fast& q, Vec3 o, Vec3 d, float& t0, float& t1) const {
        const Vec3 p = o - q.at;
        if (q.ball) {
            const float b = dot(p, d), c = dot(p, p) - q.radius * q.radius, k = b * b - c;
            if (k <= 0) return false;
            const float r = std::sqrt(k);
            t0 = -b - r; t1 = -b + r;
            return true;
        }
        const Vec3 a = tmul(q.R, p), e = tmul(q.R, d);
        t0 = -1e30f; t1 = 1e30f;
        for (int i = 0; i < 3; ++i) {
            const float x = get(a, i), y = get(e, i), h = get(q.half, i);
            if (std::fabs(y) < 1e-12f) { if (std::fabs(x) > h) return false; continue; }
            float u = (-h - x) / y, v = (h - x) / y;
            if (u > v) std::swap(u, v);
            t0 = std::max(t0, u); t1 = std::min(t1, v);
        }
        return t0 < t1;
    }
    Vec3 normal(const Fast& q, Vec3 p) const {
        if (q.ball) return normalize(p - q.at);
        const Vec3 a = tmul(q.R, p - q.at);
        const float x = std::fabs(a.x) - q.half.x, y = std::fabs(a.y) - q.half.y, z = std::fabs(a.z) - q.half.z;
        if (x >= y && x >= z) return q.R.cx * (a.x < 0 ? -1.0f : 1.0f);
        if (y >= z) return q.R.cy * (a.y < 0 ? -1.0f : 1.0f);
        return q.R.cz * (a.z < 0 ? -1.0f : 1.0f);
    }
    bool clear(int i) const { return s.materials[size_t(f[size_t(i)].material)].clear; }
    // nearest entry; -1: nothing
    int hit(Vec3 o, Vec3 d, float& t, float far = 1e30f) const {
        int best = -1;
        t = far;
        for (size_t i = 0; i < f.size(); ++i) {
            float a, b;
            if (cross(f[i], o, d, a, b) && a > 1e-4f && a < t) { t = a; best = int(i); }
        }
        return best;
    }
    static float fresnel(float c, float n) {  // from the angles, unlike Flux
        const float s2 = (1 - c * c) / (n * n), ct = std::sqrt(std::max(0.0f, 1 - s2));
        const float rs = (c - n * ct) / (c + n * ct), rp = (n * c - ct) / (n * c + ct);
        return 0.5f * (rs * rs + rp * rp);
    }
    Radiant tint(int i, float len, float c) const {
        const FluxMaterial& m = s.materials[size_t(f[size_t(i)].material)];
        const float r = fresnel(c, m.ior), t = (1 - r) / (1 + r);
        len *= c / std::sqrt(1 - (1 - c * c) / (m.ior * m.ior));  // the bent way inside
        return {t * std::exp(-m.absorption.r * len), t * std::exp(-m.absorption.g * len), t * std::exp(-m.absorption.b * len), t * std::exp(-m.absorption.heat * len)};
    }
    Radiant visible(Vec3 o, Vec3 d, float far) const {  // d unit
        Radiant v{1, 1, 1, 1};
        for (size_t i = 0; i < f.size(); ++i) {
            float a, b;
            if (!cross(f[i], o, d, a, b) || a <= 1e-4f || a >= far) continue;
            if (!clear(int(i))) return {};
            v = v * tint(int(i), b - a, std::fabs(dot(normal(f[i], o + d * a), d)));
        }
        return v;
    }
    Radiant skyAt(Vec3 d) const {
        auto mix = [](Radiant a, Radiant b, float t) { return a * (1 - t) + b * t; };
        return d.y >= 0 ? mix(s.sky.horizon, s.sky.zenith, d.y) : s.sky.ground;
    }
    Radiant direct(Vec3 p, Vec3 n) const {
        Radiant e;
        const float c = -dot(n, s.sun.direction);
        if (total(s.sun.irradiance) > 0 && c > 0) e = e + s.sun.irradiance * visible(p + n * 1e-3f, -s.sun.direction, 1e30f) * c;
        for (const LampDef& l : s.lamps) {
            const Vec3 d = toVec3(l.position) - p;
            const float r = length(d);
            const Vec3 u = d * (1 / r);
            const float cs = dot(n, u);
            if (cs <= 0 || r > l.range) continue;
            float k = cs / (r * r);
            const float edge = (l.range - r) / (0.2f * l.range);
            if (edge < 1) k *= edge * edge * (3 - 2 * edge);
            if (l.type == LampType::Spot) {
                const float q = clampf((-dot(u, normalize(l.direction)) - std::cos(l.outerAngle)) / (std::cos(l.innerAngle) - std::cos(l.outerAngle)), 0, 1);
                k *= q * q * (3 - 2 * q);
            }
            if (k > 0) e = e + l.intensity * visible(p + n * 1e-3f, u, r) * k;
        }
        return e;
    }
    static Vec3 cosine(Vec3 n, d3::Rng& g) {
        const float a = 6.2831853f * g.uniform(), r2 = g.uniform(), r = std::sqrt(r2);
        Vec3 t, b;
        basis(n, t, b);
        return normalize(t * (r * std::cos(a)) + b * (r * std::sin(a)) + n * std::sqrt(std::max(0.0f, 1 - r2)));
    }
    // radiance that arrives along d; `bounces` further scatterings
    Radiant radiance(Vec3 o, Vec3 d, int bounces, d3::Rng& g) const {
        Radiant w{1, 1, 1, 1}, sum;
        for (int k = 0; k <= bounces; ++k) {
            float t = 0;
            int i = -1;
            for (int guard = 0; guard < 16; ++guard) {
                i = hit(o, d, t);
                if (i < 0 || !clear(i)) break;
                float a, b;
                cross(f[size_t(i)], o, d, a, b);
                const Vec3 n = normal(f[size_t(i)], o + d * a);
                const float c = std::fabs(dot(n, d)), r0 = fresnel(c, s.materials[size_t(f[size_t(i)].material)].ior), r = 2 * r0 / (1 + r0);
                if (g.uniform() < r) { o = o + d * (a - 1e-3f); d = d - n * (2 * dot(n, d)); }
                else { w = w * tint(i, b - a, c) * (1 / (1 - r)); o = o + d * (b + 1e-3f); }
            }
            if (i < 0) return sum + w * skyAt(d);
            const FluxMaterial& m = s.materials[size_t(f[size_t(i)].material)];
            const Vec3 p = o + d * t, n = normal(f[size_t(i)], p);
            sum = sum + w * m.emission * (1 / 3.14159265f);
            w = w * m.albedo;
            sum = sum + w * direct(p, n) * (1 / 3.14159265f);
            o = p + n * 1e-3f;
            d = cosine(n, g);
        }
        return sum;
    }
    Radiant indirect(Vec3 p, Vec3 n, int samples, int bounces, uint64_t seed) const {
        d3::Rng g(seed);
        Radiant e;
        for (int i = 0; i < samples; ++i) { const Vec3 d = cosine(n, g); e = e + radiance(p + n * 1e-3f, d, bounces, g); }
        return e * (3.14159265f / float(samples));
    }
};

struct Pixel { bool hit = false; Vec3 p, n; int item = -1; Radiant glass{1, 1, 1, 1}; Vec3 d; };
// What the camera sees first, through glass.
inline std::vector<Pixel> look(const Tracer& t, int w, int h) {
    std::vector<Pixel> out(size_t(w) * size_t(h));
    const Vec3 f = normalize(t.s.target - t.s.eye), r = normalize(cross(f, {0, 1, 0})), u = cross(r, f);
    for (int y = 0; y < h; ++y) for (int x = 0; x < w; ++x) {
        Pixel& q = out[size_t(y * w + x)];
        const float k = 1.1f / float(h);
        q.d = normalize(f + r * ((float(x) + 0.5f - 0.5f * float(w)) * k) - u * ((float(y) + 0.5f - 0.5f * float(h)) * k));
        Vec3 o = t.s.eye;
        for (int guard = 0; guard < 16; ++guard) {
            float a;
            const int i = t.hit(o, q.d, a);
            if (i < 0) break;
            if (t.clear(i)) {
                float b;
                t.cross(t.f[size_t(i)], o, q.d, a, b);
                q.glass = q.glass * t.tint(i, b - a, std::fabs(dot(t.normal(t.f[size_t(i)], o + q.d * a), q.d)));
                o = o + q.d * (b + 1e-3f);
                continue;
            }
            q.hit = true; q.item = i; q.p = o + q.d * a; q.n = t.normal(t.f[size_t(i)], q.p);
            break;
        }
    }
    return out;
}

inline Scene makeRoom() {
    Scene s; s.name = "room"; s.cell = 0.2f; s.exposure = 0.55f;
    const int white = s.matte(0.75f, 0.75f, 0.75f), red = s.matte(0.75f, 0.12f, 0.1f), green = s.matte(0.12f, 0.6f, 0.15f), wood = s.matte(0.55f, 0.38f, 0.2f);
    const int m[6] = {red, green, wood, white, white, white};
    s.room({-3, 0, -3}, {3, 3, 3}, 0.2f, m);
    s.box({-1.1f, 0.9f, -1.2f}, {0.5f, 0.9f, 0.5f}, white, axisAngle({0, 1, 0}, 0.35f));
    s.box({1.0f, 0.4f, 0.1f}, {0.45f, 0.4f, 0.45f}, white, axisAngle({0, 1, 0}, -0.4f));
    s.ball({1.0f, 1.2f, 0.1f}, 0.4f, white);
    LampDef l; l.position = {0.2f, 2.6f, 0.3f}; l.intensity = {6, 5.4f, 4.6f, 4}; l.range = 20;
    s.lamps.push_back(l);
    s.eye = {0, 1.6f, 2.9f}; s.target = {0, 1.2f, -1};
    return s;
}
inline Scene makeWindow() {
    Scene s; s.name = "window"; s.cell = 0.2f; s.exposure = 0.03f;
    const int white = s.matte(0.75f, 0.75f, 0.75f), wood = s.matte(0.5f, 0.35f, 0.2f), blue = s.matte(0.2f, 0.3f, 0.7f), ground = s.matte(0.3f, 0.35f, 0.25f);
    FluxMaterial g; g.clear = true; g.absorption = {6, 250, 260, 100};
    s.materials.push_back(g); const int redGlass = int(s.materials.size()) - 1;
    g.absorption = {200, 160, 10, 100};
    s.materials.push_back(g); const int blueGlass = int(s.materials.size()) - 1;
    // a room of 6 x 3 x 5 with two windows in the wall at +x
    const int m[6] = {white, white, wood, white, white, blue};
    s.room({-3, 0, -2.5f}, {3, 3, 2.5f}, 0.2f, m, 2);
    s.box({3.1f, 0.45f, 0}, {0.1f, 0.65f, 2.7f}, white);     // below, up to y = 1.1
    s.box({3.1f, 2.75f, 0}, {0.1f, 0.45f, 2.7f}, white);     // above, from y = 2.3
    s.box({3.1f, 1.7f, -2.15f}, {0.1f, 0.6f, 0.55f}, white);  // z -2.7 .. -1.6
    s.box({3.1f, 1.7f, 0}, {0.1f, 0.6f, 0.4f}, white);
    s.box({3.1f, 1.7f, 2.15f}, {0.1f, 0.6f, 0.55f}, white);
    s.box({3.1f, 1.7f, 0.7f}, {0.005f, 0.6f, 0.3f}, redGlass);
    s.box({3.1f, 1.7f, 1.3f}, {0.005f, 0.6f, 0.3f}, blueGlass);
    s.box({0, -0.6f, 0}, {40, 0.4f, 40}, ground);
    s.box({-0.8f, 0.35f, 0.2f}, {0.5f, 0.35f, 0.8f}, wood);
    s.sun.direction = normalize(Vec3{-1, -0.62f, -0.12f}); s.sun.irradiance = {145, 140, 125, 480};
    s.sky.zenith = {14, 20, 34, -30}; s.sky.horizon = {26, 28, 32, -10}; s.sky.ground = {6, 6, 5, 0};
    s.eye = {1.2f, 1.6f, 2.3f}; s.target = {-1.4f, 0.7f, -1.2f};
    return s;
}
inline Scene makeCorridor() {
    Scene s; s.name = "corridor"; s.cell = 0.25f; s.exposure = 0.9f;
    const int wall = s.matte(0.55f, 0.52f, 0.48f), floor = s.matte(0.35f, 0.3f, 0.28f), door = s.matte(0.5f, 0.2f, 0.12f), green = s.matte(0.2f, 0.6f, 0.25f);
    // a corridor along z, 2 m wide and 14 m long, with a side room behind an opening
    s.box({0, -0.1f, -4}, {6.4f, 0.1f, 8}, floor);
    s.box({0, 2.6f, -4}, {6.4f, 0.1f, 8}, wall);
    s.box({-1.05f, 1.25f, -4}, {0.05f, 1.25f, 8}, wall);
    s.box({1.05f, 1.25f, 1.0f}, {0.05f, 1.25f, 3}, wall);      // z -2 .. 4
    s.box({1.05f, 1.25f, -7.6f}, {0.05f, 1.25f, 4.4f}, wall);   // z -12 .. -3.2
    s.box({1.05f, 2.3f, -2.6f}, {0.05f, 0.2f, 0.6f}, wall);     // above the opening
    s.box({0, 1.25f, -11.9f}, {1.1f, 1.25f, 0.1f}, door);
    s.box({0, 1.25f, 4.0f}, {1.1f, 1.25f, 0.1f}, wall);
    s.box({5.1f, 1.25f, -4}, {0.1f, 1.25f, 3}, green);           // the side room: x 1.1 .. 5
    s.box({3.1f, 1.25f, -7.05f}, {2, 1.25f, 0.05f}, wall);
    s.box({3.1f, 1.25f, -0.95f}, {2, 1.25f, 0.05f}, wall);
    s.box({-0.6f, 0.4f, -4.5f}, {0.3f, 0.4f, 0.3f}, door, axisAngle({0, 1, 0}, 0.5f));
    LampDef t; t.type = LampType::Spot; t.position = {0.25f, 1.4f, 2.6f}; t.direction = normalize(Vec3{0.05f, -0.12f, -1}); t.innerAngle = 0.12f; t.outerAngle = 0.42f; t.intensity = {60, 56, 45, 30}; t.range = 25;
    s.lamps.push_back(t);
    LampDef l; l.position = {3.2f, 2.1f, -5.6f}; l.intensity = {0.7f, 1.4f, 0.8f, 0.5f}; l.range = 15;
    s.lamps.push_back(l);
    s.eye = {-0.2f, 1.6f, 3.4f}; s.target = {0.2f, 1.1f, -4};
    return s;
}
inline Scene makeStreet() {
    Scene s; s.name = "street"; s.cell = 0.5f; s.exposure = 0.012f;
    const int road = s.matte(0.25f, 0.25f, 0.26f), house = s.matte(0.7f, 0.62f, 0.5f), brick = s.matte(0.6f, 0.25f, 0.18f), car = s.matte(0.15f, 0.25f, 0.65f), leaf = s.matte(0.2f, 0.4f, 0.15f);
    s.box({0, -1, 0}, {150, 1, 150}, road);
    s.box({-11, 4, -8}, {4, 4, 7}, house); s.box({-11, 6, -26}, {4, 6, 8}, brick);
    s.box({12, 5, -14}, {4, 5, 9}, house); s.box({11, 3, 6}, {3, 3, 6}, brick);
    s.box({-2.2f, 0.9f, -7}, {0.9f, 0.45f, 2.1f}, car, axisAngle({0, 1, 0}, 0.15f)); s.box({-2.2f, 1.6f, -6.8f}, {0.75f, 0.35f, 1.1f}, car, axisAngle({0, 1, 0}, 0.15f));
    s.box({6.5f, 1.2f, -4}, {0.12f, 1.2f, 0.12f}, leaf); s.ball({6.5f, 3.4f, -4}, 1.3f, leaf);
    s.box({0, 2.6f, -20}, {8, 0.15f, 1.5f}, house);
    s.sun.direction = normalize(Vec3{0.55f, -0.8f, -0.35f}); s.sun.irradiance = {150, 142, 125, 480};
    s.sky.zenith = {12, 20, 38, -30}; s.sky.horizon = {28, 31, 36, -10}; s.sky.ground = {7, 7, 7, 0};
    s.eye = {1.5f, 2.2f, 7}; s.target = {-0.5f, 1.6f, -8};
    return s;
}

}  // namespace fluxref
