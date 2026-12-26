// Looks at the models without a graphics card: a small path tracer with sky, sun and ground.
//   preview MODEL out.ppm [lod] [yaw] [pitch] [distance] [fov] [width height] [rays] [atx aty atz] [key=value ...]
// keys: ground=0, steer=0.3, lamps=1, zebra=1 (stripes in the mirror: dents show as kinks), spread=1, wire=1
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <thread>

#include "bvh.h"
#include "models.h"

using namespace models;

namespace {
struct T { F3 tint; F3 n[3]; float uv[3][2], ao[3]; MaterialId m; F3 g; };
std::vector<T> tris;
Bvh bvh;
std::map<TextureId, Texture> tex;
bool zebra = false, ground = true, clay = false, wire = false; float lamps = 0;
F3 unit(F3 a) { return a * (1 / std::sqrt(std::max(1e-30f, dot(a, a)))); }
F3 mul(F3 a, F3 b) { return {a.x * b.x, a.y * b.y, a.z * b.z}; }
struct Rng { uint32_t s; float operator()() { s = s * 1664525u + 1013904223u; uint32_t v = s ^ (s >> 15); v *= 2246822519u; v ^= v >> 13; return float(v >> 8) / 16777216.0f; } };
const F3 kSun = unit({0.55f, 0.62f, 0.42f});

F3 sky(F3 d, bool mirror) {
    if (zebra && mirror) { const float a = std::atan2(d.x, d.y) * 9; return d.y > -0.05f && std::sin(a) > 0 ? F3{1, 1, 1} : F3{0.03f, 0.03f, 0.03f}; }
    const float h = std::max(d.y, 0.0f);
    F3 c = F3{0.36f, 0.56f, 0.92f} * (0.55f + 0.45f * (1 - h)) + F3{0.62f, 0.62f, 0.60f} * std::exp(-h * 7);
    if (d.y < 0.10f) { const float hill = 0.045f + 0.02f * std::sin(d.x * 6) + 0.012f * std::sin(d.z * 11 + 2); if (d.y < hill) c = {0.16f, 0.22f, 0.10f}; }
    if (d.y < 0) c = {0.17f, 0.17f, 0.17f};
    const float s = dot(d, kSun); c = c + F3{1, 0.92f, 0.8f} * (0.5f * std::exp((s - 1) * 60));
    if (mirror && s > 0.9995f) c = c + F3{60, 55, 48};
    return c;
}
void frame(F3 n, F3& a, F3& b) { a = unit(std::fabs(n.y) < 0.9f ? cross(n, {0, 1, 0}) : cross(n, {1, 0, 0})); b = cross(n, a); }
void sample(TextureId id, float u, float v, float* out) {
    const auto it = tex.find(id);
    if (it == tex.end() || it->second.width == 0) { out[0] = out[1] = out[2] = 1; out[3] = 0.5f; return; }
    const Texture& t = it->second;
    const float x = (u - std::floor(u)) * float(t.width) - 0.5f, y = (v - std::floor(v)) * float(t.height) - 0.5f;
    const int xi = int(std::floor(x)), yi = int(std::floor(y)); const float fx = x - float(xi), fy = y - float(yi);
    for (int k = 0; k < 4; ++k) {
        auto at = [&](int i, int j) { i = (i + t.width) % t.width; j = (j + t.height) % t.height; return float(t.bytes[size_t(j * t.width + i) * 4 + size_t(k)]); };
        const float q = (at(xi, yi) * (1 - fx) + at(xi + 1, yi) * fx) * (1 - fy) + (at(xi, yi + 1) * (1 - fx) + at(xi + 1, yi + 1) * fx) * fy;
        out[k] = k < 3 ? q / 128 : q / 255;
    }
}
float ggx(F3 n, F3 v, float rough, Rng& r, F3& l) {   // a mirror direction around the rough normal; returns the weight without fresnel
    const float a = rough * rough, u = r(), p = 6.2831853f * r();
    const float c = std::sqrt((1 - u) / (1 + (a * a - 1) * u)), s = std::sqrt(std::max(0.0f, 1 - c * c));
    F3 t, b; frame(n, t, b);
    const F3 h = unit(t * (s * std::cos(p)) + b * (s * std::sin(p)) + n * c);
    l = h * (2 * dot(v, h)) - v;
    return dot(l, n) > 0 ? 1.0f : 0.0f;
}
bool shade(F3 o, F3 d, bool card) {      // far pictures of trees do not shade each other's halves
    // through the holes of leaves
    for (int i = 0; i < 40; ++i) {
        Bvh::Hit h; if (!bvh.trace(o, d, h, false)) return false;
        const T& t = tris[size_t(h.id)]; if (!material(t.m).cutout) return true;
        if (card && t.m == MaterialId::CardTree) { o = o + d * (h.t + 1e-4f); continue; }
        const float w0 = 1 - h.u - h.v; float q[4]; sample(material(t.m).texture, t.uv[0][0] * w0 + t.uv[1][0] * h.u + t.uv[2][0] * h.v, t.uv[0][1] * w0 + t.uv[1][1] * h.u + t.uv[2][1] * h.v, q);
        if (q[3] >= 0.5f) return true;
        o = o + d * (h.t + 1e-4f);
    }
    return false;
}
F3 radiance(F3 o, F3 d, Rng& r, int depth, bool mirror) {
    F3 through{1, 1, 1}, sum{0, 0, 0};
    for (int skip = 0; skip < 24; ++skip) {
        Bvh::Hit h; bvh.trace(o, d, h, false);
        const bool floor = ground && d.y < 0 && -o.y / d.y < h.t && -o.y / d.y > 1e-4f;
        if (floor) { h.t = -o.y / d.y; h.id = -1; }
        else if (h.id < 0) return sum + mul(through, sky(d, mirror));
        const F3 p = o + d * h.t;
        F3 n{0, 1, 0}, g = n, base{0.16f, 0.16f, 0.165f}; float rough = 0.95f, metal = 0, coat = 0; bool leaf = false; float open = 1; F3 glow{0, 0, 0};
        if (!floor) {
            const T& t = tris[size_t(h.id)]; const Material& m = material(t.m);
            const float w0 = 1 - h.u - h.v;
            n = unit(t.n[0] * w0 + t.n[1] * h.u + t.n[2] * h.v); g = t.g;
            const float u = t.uv[0][0] * w0 + t.uv[1][0] * h.u + t.uv[2][0] * h.v, v = t.uv[0][1] * w0 + t.uv[1][1] * h.u + t.uv[2][1] * h.v;
            float q[4]; sample(m.texture, u, v, q);
            if (m.cutout && q[3] < 0.5f) { o = p + d * 1e-4f; continue; }
            const bool behind = dot(d, g) > 0;
            if (behind && !m.twoSided) { o = p + d * 1e-4f; continue; }     // back faces are not drawn
            if (behind) { g = g * -1; if (!m.cutout) n = n * -1; }      // leaves: light goes through, the normal is that of the crown
            leaf = m.cutout; open = t.ao[0] * w0 + t.ao[1] * h.u + t.ao[2] * h.v;
            if (!leaf && dot(n, d) > 0) n = unit(n - d * (dot(n, d) * 1.02f));
            base = {m.colour[0] * q[0], m.colour[1] * q[1], m.colour[2] * q[2]};
            if (m.tint && t.tint.x + t.tint.y + t.tint.z > 0) base = {t.tint.x * q[0], t.tint.y * q[1], t.tint.z * q[2]};
            rough = m.roughness; metal = m.metal; coat = m.coat;
            if (m.detail > 0 && !m.cutout && m.texture != TextureId::None && tex.count(m.texture)) {   // bump from the height
                const float e = 1.0f / float(tex[m.texture].width); float qu[4], qv[4]; sample(m.texture, u + e, v, qu); sample(m.texture, u, v + e, qv);
                F3 a, b; frame(n, a, b); n = unit(n - (a * (qu[3] - q[3]) + b * (qv[3] - q[3])) * (m.detail * 6));
            }
            if (lamps > 0 || m.lamp == Material::Always) glow = F3{m.emission[0], m.emission[1], m.emission[2]} * (m.lamp == Material::Always ? 1 : lamps);
            if (wire) { const float e = std::min({w0, h.u, h.v}); base = e < 0.03f ? F3{0.02f, 0.02f, 0.02f} : F3{0.6f, 0.6f, 0.6f}; metal = coat = 0; rough = 0.8f; }
            if (clay) { base = {0.5f, 0.5f, 0.5f}; metal = coat = 0; rough = 0.7f; }
            if (zebra) { if (depth == 0) return sum + mul(through, sky(d - n * (2 * dot(d, n)), true)); }
            if (m.alpha < 1 && !clay && !wire) {      // glass: mirrors at the surface, the rest goes on
                const float c = std::max(0.0f, -dot(n, d)), F = 0.04f + 0.96f * std::pow(1 - c, 5.0f);
                if (depth < 2) { const F3 l = d - n * (2 * dot(d, n)); if (dot(l, g) > 0) sum = sum + mul(through, radiance(p + g * 1e-4f, l, r, depth + 2, true)) * F; }
                const float k = 1 - m.alpha;
                through = mul(through, F3{base.x * m.alpha * 0.5f + k, base.y * m.alpha * 0.5f + k, base.z * m.alpha * 0.5f + k}) * (1 - F);
                o = p + d * 1e-4f; continue;
            }
        } else {
            const float s = 0.5f + 0.5f * std::sin(p.x * 40.1f) * std::sin(p.z * 37.7f + std::sin(p.x * 13)); base = base * (0.93f + 0.12f * s);
            if (clay || wire) base = {0.3f, 0.3f, 0.3f};
        }
        if (depth == 0 || glow.x < 20) sum = sum + mul(through, glow);
        const F3 v = d * -1, at = p + g * 1e-3f; const float nv = std::max(1e-3f, dot(n, v));
        if (coat > 0) {
            const float F = coat * (0.04f + 0.96f * std::pow(1 - nv, 5.0f));
            if (depth < 2) { const F3 l = d - n * (2 * dot(d, n)); if (dot(l, g) > 0) sum = sum + mul(through, radiance(at, l, r, depth + 1, true)) * F; }
            through = through * (1 - F);
        }
        const F3 f0 = F3{0.04f, 0.04f, 0.04f} * (1 - metal) + base * metal;
        const float s5 = std::pow(1 - nv, 5.0f) * (1 - rough * 0.8f);
        const F3 F{f0.x + (1 - f0.x) * s5, f0.y + (1 - f0.y) * s5, f0.z + (1 - f0.z) * s5};
        const F3 diff = base * (1 - metal);
        // sun
        F3 a, b; frame(kSun, a, b); const float t = 6.2831853f * r(), q = 0.012f * std::sqrt(r());
        const F3 s = unit(kSun + a * (q * std::cos(t)) + b * (q * std::sin(t)));
        const float ns = leaf ? std::max(0.0f, dot(n, s) * 0.6f + 0.4f) * (0.35f + 0.65f * open) : dot(n, s);      // light comes through leaves
        if (ns > 0 && (leaf || dot(g, s) > 0) && !shade(leaf ? p + s * 0.35f : at, s, !floor && tris[size_t(h.id)].m == MaterialId::CardTree)) {
            const F3 hv = unit(s + v); const float nh = std::max(0.0f, dot(n, hv)), al = std::max(rough * rough, 0.02f), k = nh * nh * (al * al - 1) + 1;
            const float D = al * al / (3.14159f * k * k), G = 1 / (4 * std::max(0.1f, nv) * std::max(0.1f, ns)) * std::min({1.0f, 2 * nh * nv / std::max(1e-3f, dot(v, hv)), 2 * nh * ns / std::max(1e-3f, dot(v, hv))});
            const F3 sun{3.4f, 3.15f, 2.75f};
            sum = sum + mul(through, mul(sun, diff * (1 - F.x) * (ns / 1.6f) + F * (std::min(D * G, 12.0f) * ns * 0.8f)));
        }
        if (depth >= 2) return sum + mul(through, mul(diff + F * 0.3f, F3{0.35f, 0.40f, 0.48f}) * 0.5f);
        const float ps = std::min(0.95f, std::max(0.1f, std::max({F.x, F.y, F.z}) / (std::max({F.x, F.y, F.z}) + std::max({diff.x, diff.y, diff.z}) + 1e-3f)));
        if (r() < ps) {
            F3 l; if (ggx(n, v, rough, r, l) <= 0 || dot(l, g) <= 0) return sum;
            return sum + mul(mul(through, F), radiance(at, l, r, depth + 1, false)) * (1 / ps);
        }
        const float u = r(), f = 6.2831853f * r(), rr = std::sqrt(u); frame(n, a, b);
        const F3 l0 = unit(a * (rr * std::cos(f)) + b * (rr * std::sin(f)) + n * std::sqrt(1 - u)), l = l0;
        if (leaf) { return sum + mul(mul(through, diff), sky(l, false)) * (open / (1 - ps)); }
        return sum + mul(mul(through, diff), radiance(at, l, r, depth + 1, false)) * (1 / (1 - ps));
    }
    return sum;
}
}  // namespace

int main(int argc, char** argv) {
    std::vector<const char*> a; std::map<std::string, float> key;
    for (int i = 1; i < argc; ++i) if (const char* e = std::strchr(argv[i], '=')) key[std::string(argv[i], size_t(e - argv[i]))] = float(std::atof(e + 1)); else a.push_back(argv[i]);
    auto num = [&](size_t i, float other) { return a.size() > i ? float(std::atof(a[i])) : other; };
    auto opt = [&](const char* k, float other) { return key.count(k) ? key[k] : other; };
    if (a.size() < 2) { std::printf("preview MODEL[,MODEL...] out.ppm [lod yaw pitch distance fov width height rays atx aty atz]\n"); return 1; }
    zebra = opt("zebra", 0) > 0; ground = opt("ground", 1) > 0; clay = opt("clay", 0) > 0; wire = opt("wire", 0) > 0; lamps = opt("lamps", 0);
    const int lod = int(num(2, 0));
    std::string list = a[0]; float at = 0; Library lib;
    if (const char* f = std::getenv("MODELS")) { std::vector<uint8_t> b; if (FILE* q = std::fopen(f, "rb")) { uint8_t c[65536]; size_t n; while ((n = std::fread(c, 1, sizeof c, q)) > 0) b.insert(b.end(), c, c + n); std::fclose(q); } if (!load(lib, b.data(), b.size())) std::printf("no library in %s\n", f); }
    while (!list.empty()) {
        const size_t c = list.find(','); const std::string name = list.substr(0, c); list = c == std::string::npos ? "" : list.substr(c + 1);
        Model m; if (const Model* q = lib.find(name.c_str())) m = *q; else m = buildModel(name);
        const float shift = at; at += opt("spread", 1);
        for (const Part& p : m.parts) {
            if (p.lods.empty()) continue;
            if (p.kind == Part::Card && lod < 9) continue;
            if (lod == 9 && p.kind != Part::Card) continue;
            if (size_t(lod) >= p.lods.size() && lod < 9) continue;
            const Lod& l = p.lods[lod == 9 ? 0 : size_t(lod)];
            const size_t count = p.places.empty() ? 1 : p.places.size() / 3;
            for (size_t i = 0; i < count; ++i) {
                const bool wheel = !p.places.empty(); const float side = wheel && p.places[i * 3] < 0 ? -1.0f : 1.0f;
                const float steer = wheel && p.places[i * 3 + 2] > 0 ? opt("steer", 0) : 0.0f, cs = std::cos(steer), sn = std::sin(steer);
                const float q[4] = {p.turn[0], p.turn[1], p.turn[2], p.turn[3]};
                auto turn = [&](F3 v) { if (p.kind == Part::Wheel || p.kind == Part::Card) v = {v.x * side, v.y, v.z * side}; else if (side < 0) v.x = -v.x; const F3 u{q[0], q[1], q[2]}, t = cross(u, v) * 2; v = v + t * q[3] + cross(u, t); return F3{v.x * cs + v.z * sn, v.y, -v.x * sn + v.z * cs}; };
                const bool mirrored = side < 0 && p.kind != Part::Wheel;
                const F3 o = wheel ? F3{p.places[i * 3], p.places[i * 3 + 1], p.places[i * 3 + 2]} : F3{p.pivot[0], p.pivot[1], p.pivot[2]};
                for (const Range& r : l.ranges) for (uint32_t k = r.first; k < r.first + r.count; k += 3) {
                    T t; F3 v[3];
                    for (uint32_t c3 = 0; c3 < 3; ++c3) {
                        const uint32_t from = mirrored && c3 ? 3 - c3 : c3;
                        const Vertex& w = m.vertices[l.firstVertex + m.indices[k + from]];
                        const F3 s{p.centre[0] + float(w.p[0]) / 32767 * p.scale, p.centre[1] + float(w.p[1]) / 32767 * p.scale, p.centre[2] + float(w.p[2]) / 32767 * p.scale};
                        v[c3] = turn(s) + o + F3{shift, 0, 0};
                        t.n[c3] = unit(turn({float(w.n[0]), float(w.n[1]), float(w.n[2])}));
                        t.uv[c3][0] = float(w.uv[0]) / 32767 * kUvSpan; t.uv[c3][1] = float(w.uv[1]) / 32767 * kUvSpan; t.ao[c3] = float(w.ao) / 32767;
                    }
                    t.m = r.material; t.tint = {m.paint[0], m.paint[1], m.paint[2]}; t.g = unit(cross(v[1] - v[0], v[2] - v[0]));
                    bvh.add(v[0], v[1], v[2], int(tris.size())); tris.push_back(t);
                    const TextureId id = material(t.m).texture; if (id != TextureId::None && !tex.count(id)) { tex[id] = texture(id); for (const Texture& q : lib.textures) if (q.id == id) tex[id] = q; }
                }
            }
        }
        uint32_t n = 0; for (const Part& p : m.parts) if (size_t(lod) < p.lods.size()) { const uint32_t c2 = p.lods[size_t(lod)].triangles(), k = uint32_t(p.places.empty() ? 1 : p.places.size() / 3); std::printf("%s/%s: %u x %u\n", name.c_str(), p.name.c_str(), c2, k); n += c2 * k; }
        std::printf("%s: %u triangles\n", name.c_str(), n);
    }
    bvh.build();
    const float yaw = num(3, 35) * 0.0174533f, pitch = num(4, 12) * 0.0174533f, dist = num(5, 6.5f), fov = num(6, 30) * 0.0174533f;
    const int W = int(num(7, 960)), H = int(num(8, 540)), N = int(num(9, 16));
    const F3 look{num(10, 0), num(11, 0.6f), num(12, 0)};
    const F3 eye = look + F3{std::sin(yaw) * std::cos(pitch), std::sin(pitch), std::cos(yaw) * std::cos(pitch)} * dist;   // yaw 0: from the front
    const F3 f = unit(look - eye), s = unit(cross(f, {0, 1, 0})), u = cross(s, f); const float k = std::tan(fov / 2);
    std::vector<uint8_t> out(size_t(W) * size_t(H) * 3);
    std::vector<std::thread> pool; std::vector<int> row(1, 0);
    const int threads = int(opt("threads", 2));
    for (int t = 0; t < threads; ++t) pool.emplace_back([&, t] {
        for (int y = t; y < H; y += threads) for (int x = 0; x < W; ++x) {
            Rng r{uint32_t(y * 7919 + x) * 2654435761u + 77u}; F3 c{0, 0, 0};
            for (int i = 0; i < N; ++i) {
                const float px = (float(x) + (float(i % 4) + r()) / 4 - float(W) / 2) / (float(H) / 2) * k, py = -(float(y) + r() - float(H) / 2) / (float(H) / 2) * k;
                F3 q = radiance(eye, unit(f + s * px + u * py), r, 0, false);
                c = c + F3{std::min(q.x, 8.0f), std::min(q.y, 8.0f), std::min(q.z, 8.0f)};
            }
            c = c * (0.85f / float(N));
            auto tone = [](float v) { v = v * (2.51f * v + 0.03f) / (v * (2.43f * v + 0.59f) + 0.14f); return uint8_t(std::clamp(std::pow(std::max(v, 0.0f), 1 / 2.2f) * 255.0f, 0.0f, 255.0f)); };
            uint8_t* o = &out[size_t(y * W + x) * 3]; o[0] = tone(c.x); o[1] = tone(c.y); o[2] = tone(c.z);
        }
    });
    for (auto& t : pool) t.join();
    if (FILE* q = std::fopen(a[1], "wb")) { std::fprintf(q, "P6\n%d %d\n255\n", W, H); std::fwrite(out.data(), 1, out.size(), q); std::fclose(q); }
    return 0;
}
