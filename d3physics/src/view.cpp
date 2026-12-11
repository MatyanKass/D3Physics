#include "d3/physics/view.h"

#include <algorithm>
#include <cmath>

namespace d3::phys::view {

using cells::CellWorld;
using cells::State;

namespace {
Color heatColor(float t, float ambient) {
    float d = t - ambient;
    if (d < 0) { float k = std::min(-d / 60.0f, 1.0f); return {0, uint8_t(60 * k), uint8_t(255 * k), 255}; }
    float k = std::min(d / 1200.0f, 1.0f);
    float r = std::min(k * 3.0f, 1.0f), g = std::min(std::max(k * 3.0f - 1.0f, 0.0f), 1.0f), b = std::max(k * 3.0f - 2.0f, 0.0f);
    return {uint8_t(255 * r), uint8_t(255 * g), uint8_t(255 * b), 255};
}
Color cellColor(const CellWorld& w, int x, int y) {
    Color c = fromArgb(w.material(w.get(x, y)).color);
    float t = w.temperature(x, y);
    if (t > 800.0f && w.material(w.get(x, y)).state != State::Gas) c = mix(c, Color{255, 120, 20, 255}, std::min((t - 800.0f) / 1000.0f, 0.8f));  // red-hot
    return c;
}
}  // namespace

Image renderCells(const CellWorld& w, int scale, CellMode mode) {
    Image img(w.width() * scale, w.height() * scale);
    float maxCurrent = 0;
    if (mode == CellMode::Current)
        for (int y = 0; y < w.height(); ++y)
            for (int x = 0; x < w.width(); ++x) maxCurrent = std::max(maxCurrent, w.current(x, y));
    for (int y = 0; y < w.height(); ++y)
        for (int x = 0; x < w.width(); ++x) {
            Color c;
            switch (mode) {
                case CellMode::Material: c = cellColor(w, x, y); break;
                case CellMode::Temperature: c = heatColor(w.temperature(x, y), w.params.ambient); break;
                case CellMode::Pressure: {
                    if (w.material(w.get(x, y)).state != State::Gas) { c = {40, 40, 40, 255}; break; }
                    float p = w.pressure(x, y);
                    c = p >= 1 ? mix(Color{0, 140, 0, 255}, Color{255, 255, 255, 255}, std::min(p - 1.0f, 1.0f)) : mix(Color{0, 140, 0, 255}, Color{0, 0, 200, 255}, std::min(1.0f - p, 1.0f));
                    break;
                }
                case CellMode::Current: {
                    float k = maxCurrent > 0 ? w.current(x, y) / maxCurrent : 0;
                    c = mix(shade(fromArgb(w.material(w.get(x, y)).color), 0.25f), Color{255, 230, 40, 255}, k);
                    break;
                }
            }
            int py = (w.height() - 1 - y) * scale;
            img.fillRect(x * scale, py, x * scale + scale - 1, py + scale - 1, c);
        }
    return img;
}

namespace {
inline uint32_t mixHash(uint32_t x, uint32_t y, uint32_t salt) {
    uint32_t h = x * 0x8da6b343u ^ y * 0xd8163841u ^ salt * 0xcb1ab31fu;
    h ^= h >> 15; h *= 0x2c1b3c6du; h ^= h >> 12; h *= 0x297a2d39u; h ^= h >> 15;
    return h;
}
inline float unit(uint32_t h) { return float(h & 0xffffu) / 65535.0f; }  // 0..1

enum class Look : uint8_t { Plain, Grainy, Stripes, Liquid, Flame, Smoke, Metal };

struct PixelPainter {
    const CellWorld& w;
    const PixelStyle& st;
    long frame;
    std::vector<Look> looks;
    Color sky;

    PixelPainter(const CellWorld& world, const PixelStyle& style, long f) : w(world), st(style), frame(f < 0 ? world.ticks() : f) {
        for (int m = 0; m < w.materialCount(); ++m) {
            const auto& mat = w.material(m);
            const std::string& n = mat.name;
            Look l = Look::Plain;
            if (mat.igniter || n == "fire") l = Look::Flame;
            else if (n == "smoke" || n == "steam") l = Look::Smoke;
            else if (mat.state == State::Liquid) l = Look::Liquid;
            else if (n == "wood") l = Look::Stripes;
            else if (mat.state == State::Powder) l = Look::Grainy;
            else if (mat.resistivity > 0 || n == "iron") l = Look::Metal;
            else if (mat.state == State::Solid) l = Look::Grainy;
            looks.push_back(l);
        }
        sky = st.sky ? fromArgb(st.sky) : fromArgb(w.material(0).color);
    }
    bool isGas(int x, int y) const { return !w.inside(x, y) ? false : w.material(w.get(x, y)).state == State::Gas; }
    bool isLiquid(int x, int y) const { return w.inside(x, y) && w.material(w.get(x, y)).state == State::Liquid; }
    float hotness(int x, int y) const {  // 0..1: how much a cell glows
        if (!w.inside(x, y)) return 0;
        int m = w.get(x, y);
        if (looks[size_t(m)] == Look::Flame) return 1.0f;
        if (w.material(m).state == State::Gas) return 0;
        return std::clamp((w.temperature(x, y) - 800.0f) / 1000.0f, 0.0f, 0.8f);
    }

    Color at(int x, int y) const {
        const int m = w.get(x, y);
        const auto& mat = w.material(m);
        const Look look = looks[size_t(m)];
        Color base = m == 0 ? sky : fromArgb(mat.color);
        const uint32_t hx = uint32_t(x), hy = uint32_t(y);
        Color c = base;
        switch (look) {
            case Look::Plain: break;
            case Look::Grainy: c = shade(base, 1.0f + st.grain * (2.0f * unit(mixHash(hx, hy, 1)) - 1.0f)); break;
            case Look::Stripes: {
                float s = 0.5f + 0.5f * float((hy + (mixHash(hx / 6, 0, 2) & 3)) % 4 == 0);
                c = shade(base, 1.0f - st.grain * (1.0f - s) - 0.5f * st.grain * unit(mixHash(hx, hy, 3)));
                break;
            }
            case Look::Metal: {
                float sheen = ((hx + hy) % 7 == 0) ? 1.0f + 1.5f * st.grain : 1.0f - 0.3f * st.grain * unit(mixHash(hx, hy, 4));
                c = shade(base, sheen);
                break;
            }
            case Look::Liquid: {
                float wave = unit(mixHash(hx / 2, hy, uint32_t(frame / 6) + 5));
                c = shade(base, 1.0f + 0.5f * st.grain * (2.0f * wave - 1.0f));
                if (st.liquidRim && isGas(x, y + 1)) c = mix(c, Color{255, 255, 255, 255}, 0.35f + 0.15f * wave);
                else if (st.liquidRim && isGas(x, y + 2) && unit(mixHash(hx, hy, uint32_t(frame / 4) + 6)) > 0.7f) c = mix(c, Color{255, 255, 255, 255}, 0.18f);
                break;
            }
            case Look::Flame: {
                float f = unit(mixHash(hx, hy, uint32_t(frame) + 7));
                static const Color ramp[4] = {{255, 250, 190, 255}, {255, 200, 60, 255}, {255, 120, 20, 255}, {200, 40, 10, 255}};
                int k = std::min(3, int(f * 4.0f));
                c = ramp[k];
                break;
            }
            case Look::Smoke: {
                float f = unit(mixHash(hx / 2, hy / 2, uint32_t(frame / 8) + 8));
                c = mix(sky, base, 0.45f + 0.4f * f);
                break;
            }
        }
        if (mat.porosity > 0) c = shade(c, 1.0f - 0.35f * w.humidity(x, y));  // wet: darker
        if (look != Look::Flame && mat.state != State::Gas) {
            float t = w.temperature(x, y);
            if (t > 800.0f) c = mix(c, Color{255, 120, 20, 255}, std::min((t - 800.0f) / 1000.0f, 0.8f));  // red-hot
        }
        if (st.shading && mat.state != State::Gas) {
            int depth = 0;  // solid cells above this one, up to 6: light comes from the top
            for (int k = 1; k <= 6 && w.inside(x, y + k) && !isGas(x, y + k); ++k) ++depth;
            c = shade(c, 1.0f - 0.03f * float(depth));
        }
        if (st.outlines && (mat.state == State::Solid || mat.state == State::Powder)) {
            bool edge = isGas(x - 1, y) || isGas(x + 1, y) || isGas(x, y + 1) || isGas(x, y - 1);
            if (edge) c = shade(c, isGas(x, y + 1) ? 1.18f : 0.72f);  // lit top edge, dark sides
        }
        if (st.glow && mat.state == State::Gas && look != Look::Flame) {
            float g = 0;
            for (int dy = -2; dy <= 2; ++dy)
                for (int dx = -2; dx <= 2; ++dx) {
                    if (!dx && !dy) continue;
                    float hot = hotness(x + dx, y + dy);
                    if (hot > 0) g = std::max(g, hot * (std::abs(dx) + std::abs(dy) <= 1 ? 0.55f : 0.25f));
                }
            if (g > 0) c = mix(c, Color{255, 150, 50, 255}, g);
        }
        c.a = 255;
        return c;
    }
};
}  // namespace

Image renderCellsPixel(const CellWorld& w, const PixelStyle& style, long frame) {
    const int s = std::max(1, style.scale);
    Image img(w.width() * s, w.height() * s);
    PixelPainter p(w, style, frame);
    for (int y = 0; y < w.height(); ++y)
        for (int x = 0; x < w.width(); ++x) {
            Color c = p.at(x, y);
            int py = (w.height() - 1 - y) * s;
            img.fillRect(x * s, py, x * s + s - 1, py + s - 1, c);
        }
    return img;
}

void writeCellsRGBA(const CellWorld& w, uint8_t* out, const PixelStyle& style, long frame) {
    PixelPainter p(w, style, frame);
    for (int y = 0; y < w.height(); ++y)
        for (int x = 0; x < w.width(); ++x) {
            Color c = p.at(x, y);
            uint8_t* o = out + (size_t(w.height() - 1 - y) * size_t(w.width()) + size_t(x)) * 4;
            o[0] = c.r; o[1] = c.g; o[2] = c.b; o[3] = c.a;
        }
}

Image renderCellsOblique(const CellWorld& w, int scale, int depth) {
    Image img(w.width() * scale + depth, w.height() * scale + depth, fromArgb(w.material(0).color));
    auto solidAt = [&](int x, int y) { return w.inside(x, y) && w.material(w.get(x, y)).state != State::Gas; };
    // far layers first: each block is drawn `depth` times, shifted up and to the right
    for (int k = depth; k >= 0; --k)
        for (int y = 0; y < w.height(); ++y)
            for (int x = 0; x < w.width(); ++x) {
                if (!solidAt(x, y)) continue;
                Color base = cellColor(w, x, y), c = base;
                if (k > 0) {
                    bool openTop = !solidAt(x, y + 1), openRight = !solidAt(x + 1, y);
                    if (!openTop && !openRight) continue;      // hidden inside the body
                    c = openTop ? shade(base, 1.25f) : shade(base, 0.6f);  // lit top, shaded side
                }
                int px = x * scale + k, py = (w.height() - 1 - y) * scale + depth - k;
                img.fillRect(px, py, px + scale - 1, py + scale - 1, c);
            }
    return img;
}

namespace {
struct Mapper {
    const Camera2D& cam;
    float x(float wx) const { return (wx - cam.center.x) * cam.pixelsPerMeter + 0.5f * float(cam.width); }
    float y(float wy) const { return 0.5f * float(cam.height) - (wy - cam.center.y) * cam.pixelsPerMeter; }
};
void drawShapes(Image& img, const d2::World& w, const Camera2D& cam, bool outlineOnly, Color outline, bool skipStatic = false) {
    Mapper m{cam};
    static const Color palette[6] = {{90, 170, 255, 255}, {255, 170, 70, 255}, {120, 220, 120, 255}, {240, 110, 150, 255}, {200, 160, 255, 255}, {240, 220, 100, 255}};
    for (int s = 0; s < w.shapeCount(); ++s) {
        if (!w.shapeAlive(s)) continue;
        int body = w.shapeBody(s);
        if (skipStatic && w.bodyType(body) == d2::BodyType::Static) continue;
        Color fill = w.bodyType(body) == d2::BodyType::Dynamic ? palette[body % 6] : Color{110, 110, 110, 255};
        if (w.shapeType(s) == d2::ShapeType::Circle) {
            d2::Vec2 c = w.shapeCenter(s);
            int r = int(w.shapeRadius(s) * cam.pixelsPerMeter + 0.5f);
            if (!outlineOnly) img.fillCircle(int(m.x(c.x)), int(m.y(c.y)), r, fill);
            for (int a = 0; a < 64; ++a) {
                float s0, c0, s1, c1;
                det::sincos(float(a) * 0.09817477f, s0, c0);
                det::sincos(float(a + 1) * 0.09817477f, s1, c1);
                img.line(int(m.x(c.x) + c0 * float(r)), int(m.y(c.y) + s0 * float(r)), int(m.x(c.x) + c1 * float(r)), int(m.y(c.y) + s1 * float(r)), outline);
            }
        } else {
            float xs[d2::kMaxPolygonVertices] = {}, ys[d2::kMaxPolygonVertices] = {};
            int n = w.shapeVertexCount(s);
            if (n < 3) continue;
            for (int i = 0; i < n; ++i) { d2::Vec2 v = w.shapeVertex(s, i); xs[i] = m.x(v.x); ys[i] = m.y(v.y); }
            if (!outlineOnly) img.fillConvex(xs, ys, n, fill);
            for (int i = 0; i < n; ++i) img.line(int(xs[i]), int(ys[i]), int(xs[(i + 1) % n]), int(ys[(i + 1) % n]), outline);
        }
    }
}
}  // namespace

Image renderWorld(const d2::World& w, const Camera2D& cam) {
    Image img(cam.width, cam.height, {18, 20, 26, 255});
    drawShapes(img, w, cam, false, {20, 20, 20, 255});
    Mapper m{cam};
    for (const d2::ContactEvent& e : w.contactEvents()) img.fillCircle(int(m.x(e.point.x)), int(m.y(e.point.y)), 2, {255, 40, 40, 255});
    return img;
}

void drawBodies(Image& img, const d2::World& w, const Camera2D& cam, bool skipStatic) { drawShapes(img, w, cam, false, {20, 20, 20, 255}, skipStatic); }

Camera2D cellCamera(const cells::CellWorld& w, int scale, d2::Vec2 origin) {
    Camera2D cam;
    cam.width = w.width() * scale; cam.height = w.height() * scale;
    cam.pixelsPerMeter = float(scale) / w.params.cellSize;
    cam.center = origin + d2::Vec2{0.5f * float(w.width()) * w.params.cellSize, 0.5f * float(w.height()) * w.params.cellSize};
    return cam;
}

void drawParticles(Image& img, const d2::Particles& p, const Camera2D& cam) {
    Mapper m{cam};
    for (int k = 0; k < p.distanceCount(); ++k) {
        int a, b;
        p.distanceEnds(k, a, b);
        d2::Vec2 pa = p.position(a), pb = p.position(b);
        float stretch = d2::length(pb - pa) / p.distanceRest(k) - 1.0f;
        Color c = stretch > 0.05f ? Color{255, 80, 60, 255} : Color{230, 230, 210, 255};  // red where stretched over 5 %
        img.line(int(m.x(pa.x)), int(m.y(pa.y)), int(m.x(pb.x)), int(m.y(pb.y)), c);
    }
}

Image renderLight(const d2::LayerScene& scene, int layer, const Camera2D& cam) {
    Image img(cam.width, cam.height);
    std::vector<float> lum(size_t(cam.width) * size_t(cam.height));
    float top = 0;
    for (int py = 0; py < cam.height; ++py)
        for (int px = 0; px < cam.width; ++px) {
            float wx = (float(px) + 0.5f - 0.5f * float(cam.width)) / cam.pixelsPerMeter + cam.center.x;
            float wy = (0.5f * float(cam.height) - float(py) - 0.5f) / cam.pixelsPerMeter + cam.center.y;
            float v = scene.illuminance(layer, wx, wy);
            lum[size_t(py) * size_t(cam.width) + size_t(px)] = v;
            top = std::max(top, v);
        }
    for (int py = 0; py < cam.height; ++py)
        for (int px = 0; px < cam.width; ++px) {
            float k = top > 0 ? std::sqrt(lum[size_t(py) * size_t(cam.width) + size_t(px)] / top) : 0;  // sqrt: gentle gamma
            img.set(px, py, {uint8_t(255 * k), uint8_t(240 * k), uint8_t(200 * k), 255});
        }
    static const Color outline[4] = {{255, 80, 80, 255}, {80, 200, 255, 255}, {120, 255, 120, 255}, {255, 200, 80, 255}};
    d2::LayerScene& s = const_cast<d2::LayerScene&>(scene);
    for (int i = 0; i < scene.layerCount(); ++i)
        if (s.layer(i).world) drawShapes(img, *s.layer(i).world, cam, true, outline[i % 4]);
    return img;
}

}  // namespace d3::phys::view
