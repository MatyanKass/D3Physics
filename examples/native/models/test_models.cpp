// models_test: every model is sound, the same on every run, within its budget and close to its physics shape.
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <set>

#include "kit.h"

using namespace models;
using kit::V;

static int bad = 0;
#define CHECK(c, ...) do { if (!(c)) { ++bad; std::printf("FAILED %s: ", #c); std::printf(__VA_ARGS__); std::printf("\n"); } } while (0)

static V place(const Part& p, const Vertex& v) { const double s = double(p.scale) / 32767; return {double(p.centre[0]) + v.p[0] * s, double(p.centre[1]) + v.p[1] * s, double(p.centre[2]) + v.p[2] * s}; }

struct Plane { V n; double d; };
static std::vector<Plane> planes(const Hull& h) {   // by trying all: slow and simple
    std::vector<V> p; for (size_t i = 0; i + 2 < h.points.size(); i += 3) p.push_back({double(h.points[i]), double(h.points[i + 1]), double(h.points[i + 2])});
    std::vector<Plane> o;
    for (size_t a = 0; a < p.size(); ++a) for (size_t b = a + 1; b < p.size(); ++b) for (size_t c = b + 1; c < p.size(); ++c) {
        V n = cross(p[b] - p[a], p[c] - p[a]); if (len(n) < 1e-9) continue;
        n = unit(n); double lo = 0, hi = 0; for (const V& q : p) { const double t = dot(n, q - p[a]); lo = std::min(lo, t); hi = std::max(hi, t); }
        if (hi < 1e-6) o.push_back({n, dot(n, p[a])}); else if (lo > -1e-6) o.push_back({-n, -dot(n, p[a])});
    }
    return o;
}
static double outside(const std::vector<Plane>& h, V p) { double m = -1e9; for (const Plane& q : h) m = std::max(m, dot(q.n, p) - q.d); return m; }
static std::vector<Plane> box(V c, V h) { return {{{1, 0, 0}, c.x + h.x}, {{-1, 0, 0}, h.x - c.x}, {{0, 1, 0}, c.y + h.y}, {{0, -1, 0}, h.y - c.y}, {{0, 0, 1}, c.z + h.z}, {{0, 0, -1}, h.z - c.z}}; }

// How far the drawing (LOD 0, body parts) goes out of the union of convex shapes, m; and how far they go out of it in the main directions
static double sticksOut(const Model& m, const std::vector<std::vector<Plane>>& h, V* where = nullptr, const std::function<bool(V)>& skip = nullptr) {
    double most = -1e9;
    for (const Part& p : m.parts) if (p.kind == Part::Body && !p.lods.empty()) for (uint32_t i = 0; i < p.lods[0].vertices; ++i) {
        const V q = place(p, m.vertices[p.lods[0].firstVertex + i]);
        if (skip && skip(q)) continue;
        double o = 1e9; for (const auto& s : h) o = std::min(o, outside(s, q));
        if (o > most) { most = o; if (where) *where = q; }
    }
    return most;
}

// Edges without a partner that runs the other way, after joining equal places
static int openEdges(const Model& m, const Lod& d) {
    std::map<std::pair<std::array<int, 3>, std::array<int, 3>>, int> e;
    for (const Range& r : d.ranges) for (uint32_t i = r.first; i < r.first + r.count; i += 3) for (uint32_t k = 0; k < 3; ++k) {
        const Vertex &a = m.vertices[d.firstVertex + m.indices[i + k]], &b = m.vertices[d.firstVertex + m.indices[i + (k + 1) % 3]];
        const std::array<int, 3> p{a.p[0], a.p[1], a.p[2]}, q{b.p[0], b.p[1], b.p[2]}; if (p < q) ++e[{p, q}]; else --e[{q, p}];
    }
    int open = 0; for (const auto& x : e) open += std::abs(x.second);
    return open;
}

static uint64_t mixIn(uint64_t h, const void* p, size_t n) { for (size_t i = 0; i < n; ++i) h = (h ^ static_cast<const uint8_t*>(p)[i]) * 1099511628211ull; return h; }     // FNV-1a

int main() {
    uint64_t shapes = 14695981039346656037ull;
    // solid all around in every LOD; the rest is open where nobody looks (boards on a core, the cone on its plate, wells, seats, leaves)
    const std::set<std::string> solid{"plank", "brick 1", "brick 2", "brick 3", "brick 4", "stone 1", "stone 2", "stone 3", "stone 4", "stone 5", "beach ball"};
    const std::map<std::string, std::vector<uint32_t>> budget = {   // whole vehicles with four wheels; else the parts together
        {"coupe", {53000, 11600, 1600}}, {"pickup", {64000, 13000, 2200}}, {"lorry", {45000, 9500, 1200}}, {"buggy", {30000, 5000, 1500}}};   // some 24000 and 6000 of them are the cabin, drawn only from near
    for (const std::string& name : modelNames()) {
        const Model m = buildModel(name), again = buildModel(name);
        CHECK(m.vertices.size() == again.vertices.size() && m.indices == again.indices && std::memcmp(m.vertices.data(), again.vertices.data(), m.vertices.size() * sizeof(Vertex)) == 0, "%s differs between two runs", name.c_str());
        shapes = mixIn(mixIn(shapes, m.vertices.data(), m.vertices.size() * sizeof(Vertex)), m.indices.data(), m.indices.size() * 2);
        CHECK(!m.parts.empty(), "%s is empty", name.c_str());
        std::vector<uint32_t> sum;
        for (const Part& p : m.parts) {
            uint32_t before = 0xFFFFFFFF; const uint32_t times = uint32_t(p.places.empty() ? 1 : p.places.size() / 3);
            CHECK(p.scale > 0 && std::isfinite(p.scale), "%s", p.name.c_str());
            for (size_t l = 0; l < p.lods.size(); ++l) {
                const Lod& d = p.lods[l];
                CHECK(d.triangles() > 0 && d.triangles() <= before, "%s/%s lod %zu", name.c_str(), p.name.c_str(), l); before = d.triangles();
                if (sum.size() <= l) sum.resize(l + 1, 0);
                if (p.kind != Part::Card) sum[l] += d.triangles() * times;
                std::set<MaterialId> seen; bool glass = false; int flat = 0, turned = 0, normal = 0, all = 0;
                for (const Range& r : d.ranges) {
                    CHECK(seen.insert(r.material).second, "%s: a material twice", name.c_str());
                    const bool g = material(r.material).alpha < 1; CHECK(g || !glass, "%s: glass before solid", name.c_str()); glass |= g;
                    for (uint32_t i = r.first; i < r.first + r.count; i += 3) {
                        const Vertex* v[3]; V q[3], n{};
                        for (uint32_t k = 0; k < 3; ++k) {
                            CHECK(m.indices[i + k] < d.vertices, "%s index", name.c_str());
                            v[k] = &m.vertices[d.firstVertex + m.indices[i + k]]; q[k] = place(p, *v[k]);
                            const V w{double(v[k]->n[0]), double(v[k]->n[1]), double(v[k]->n[2])}; n += w; normal += std::fabs(len(w) - 127) > 2;
                        }
                        const V g2 = cross(q[1] - q[0], q[2] - q[0]);
                        flat += len(g2) < 1e-12; turned += dot(unit(g2), unit(n)) < 0; ++all;
                    }
                }
                CHECK(flat == 0, "%s/%s lod %zu: %d triangles without area", name.c_str(), p.name.c_str(), l, flat);
                CHECK(p.kind >= Part::Plant || turned <= all / 100, "%s/%s lod %zu: %d of %d normals look the wrong way", name.c_str(), p.name.c_str(), l, turned, all);
                CHECK(normal == 0, "%s/%s lod %zu: %d normals not of length 1", name.c_str(), p.name.c_str(), l, normal);
            }
        }
        for (const Lod& d : m.parts[0].lods) { const int open = openEdges(m, d); CHECK(!solid.count(name) || open == 0, "%s: %d open edges", name.c_str(), open); }
        std::printf("%-14s", name.c_str()); for (uint32_t s : sum) std::printf(" %6u", s); std::printf("   hulls %zu", m.hulls.size());
        const auto b = budget.find(name);
        if (b != budget.end()) for (size_t l = 0; l < b->second.size(); ++l) CHECK(l < sum.size() && sum[l] <= b->second[l], "%s lod %zu over budget", name.c_str(), l);
        if (!m.hulls.empty()) {
            std::vector<std::vector<Plane>> h; for (const Hull& q : m.hulls) h.push_back(planes(q));
            V at; const bool car = name == "coupe" || name == "pickup", rig = name == "lorry" || name == "buggy";
            const double o = sticksOut(m, h, &at, [&](V q) { if (name == "pickup" && ((q.y > 1.15 && q.z < -0.88) || (std::fabs(q.x) > 0.80 && q.y > 1.12) || q.y < 0.56 || q.z < -2.59)) return true;   // bar, mirrors, step, axles, hitch
                if (name == "barrier" && q.y > 0.83) return true;
                if (name == "rowboat" && q.y > 0.45 && std::fabs(q.x) > 0.6) return true;   // the pins of the oars
                if (name == "lorry") return q.y < 0.99 || (std::fabs(q.x) > 1.09 && q.y > 1.55) || (q.y > 1.525 && q.z < 0.93);   // mirrors, what is under the bed, the rack behind the cab
                if (name == "buggy") return q.y < 0.56 || q.z > 1.75 || std::fabs(q.x) > 0.6 || (std::fabs(q.x) > 0.56 && q.z > 0.6) || (q.z < -0.85 && q.y > 0.86) || q.y > 0.99 || q.z < -1.45
                    || (std::fabs(q.x) < 0.545 && q.z > -1.40 && q.z < 0.45);   // seats and levers inside the tub   // arms, pipes and tubes: only nose, dash and tub count   // its two loops of wire
                return car && ((std::fabs(q.x) > 0.74 && q.y > 0.82 && q.z > 0.5 && q.z < 0.8) /* mirrors */ || (q.y < 0.34 && q.z < -1.8) /* exhaust */ || q.y < 0.17); });
            std::printf("  out of them %.3f m at %.2f %.2f %.2f", o, at.x, at.y, at.z);
            const bool rough = name == "fence" || name == "lamp post" || name == "start gate";   // fixed things, with simple shapes
            CHECK(m.parts[0].kind == Part::Plant || o < (car || rig ? 0.035 : rough ? 0.35 : 0.03), "%s sticks out of its collision shape", name.c_str());
        }
        if (name == "coupe") {   // the boxes of vehiclePreset(Arcade)
            V at; const double o = sticksOut(m, {box({0, 0.55, 0}, {0.9, 0.3, 2.1}), box({0, 1.1, -0.2}, {0.7, 0.25, 0.9})}, &at);
            std::printf("  out of the boxes of today %.3f m at %.2f %.2f %.2f", o, at.x, at.y, at.z);
        }
        std::printf("\n");
    }
    // the file
    Library l; for (const char* n : {"coupe", "bush"}) l.models.push_back(buildModel(n));
    { Texture t; t.id = TextureId::TreeCards; t.width = t.height = 4; t.bytes.assign(64, 200); addMips(t, true); l.textures.push_back(t); }
    std::vector<uint8_t> f = save(l); Library r;
    CHECK(load(r, f.data(), f.size()) && save(r) == f, "file");
    for (size_t cut : {size_t(0), size_t(7), f.size() / 2, f.size() - 1}) CHECK(!load(r, f.data(), cut), "a cut file was taken");
    kit::Dice dice(5); int taken = 0;
    for (int i = 0; i < 40; ++i) { std::vector<uint8_t> g = f; for (int k = 0; k < 4; ++k) g[size_t(dice() * 4000)] ^= uint8_t(1 + int(dice() * 254)); taken += load(r, g.data(), g.size()); }   // must not crash
    // textures
    size_t bytes = 0; uint64_t sum = 14695981039346656037ull;
    for (int i = 1; i < int(TextureId::Count); ++i) if (TextureId(i) != TextureId::TreeCards) {
        const Texture t = texture(TextureId(i)), t2 = texture(TextureId(i)); size_t want = 0; for (int s = t.width; s; s /= 2) want += size_t(s * s) * 4;
        CHECK(t.bytes.size() == want && t.bytes == t2.bytes && t.width <= 512, "texture %d", i); bytes += t.bytes.size(); sum = mixIn(sum, t.bytes.data(), t.bytes.size());
    }
    // the same on every compiler and processor (seen: gcc and clang on x64, clang on arm64). New pictures: a new number
    CHECK(shapes == 0x8fd1d72ad2b53306ull, "models: %016llx", (unsigned long long)shapes);
    CHECK(sum == 0xccad93600a0678d9ull, "textures: %016llx", (unsigned long long)sum);
    std::printf("textures %.1f MB\n%s\n", double(bytes) / 1048576, bad ? "FAILED" : "ok");
    return bad != 0;
}
