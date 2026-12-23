// The closed formulas for glass and water against rays bent step by step, and the light texture read the
// way shaders/flux_sample.glsl reads it against Flux's own answers.
#include <bit>
#include <cmath>
#include <vector>

#include "check.h"
#include "d3/physics/d3/flux.h"
#include "d3/physics/d3/flux_glass.h"

using namespace d3;
using namespace d3::phys::dim3;

static uint64_t g_state = 88172645463325252ull;
static float rnd() { g_state ^= g_state << 13; g_state ^= g_state >> 7; g_state ^= g_state << 17; return float(g_state >> 40) * (1.0f / 16777216.0f); }

// ---- the shader's reading of the texture: eight texels, linear weights
struct Texture {
    FluxTextureInfo info;
    std::vector<uint32_t> px;
    DVec3 origin;
    explicit Texture(const Flux& f, bool walls = false) : info(f.textureInfo(walls)), px(size_t(info.width) * size_t(info.height) * size_t(info.depth)), origin(f.origin()) { for (int l = 0; l < info.levels; ++l) f.fillTexture(l, px.data(), walls); }
    float green(int x, int y, int z) const { const uint32_t p = px[size_t(x) + size_t(info.width) * (size_t(y) + size_t(info.height) * size_t(z))]; return float((p >> 9) & 511) * std::ldexp(1.0f, int(p >> 27) - 24); }
    float fetch(int level, int side, Vec3 cell) const {
        const float N = float(info.cells);
        const float q[3] = {clampf(cell.x, 0.5f, N - 0.5f) + float(side >> 1) * N - 0.5f, clampf(cell.y, 0.5f, N - 0.5f) + float(side & 1) * N - 0.5f, clampf(cell.z, 0.5f, N - 0.5f) + float(level) * N - 0.5f};
        const int i[3] = {int(q[0]), int(q[1]), int(q[2])}, most[3] = {info.width - 1, info.height - 1, info.depth - 1};
        float sum = 0;
        for (int m = 0; m < 8; ++m) {
            float w = 1;
            int c[3];
            for (int a = 0; a < 3; ++a) { const float t = q[a] - float(i[a]); w *= (m >> a) & 1 ? t : 1 - t; c[a] = std::min(i[a] + ((m >> a) & 1), most[a]); }
            sum += w * green(c[0], c[1], c[2]);
        }
        return sum;
    }
    float indirect(const DVec3& p, Vec3 n, float off, bool full) const {
        for (int l = 0; l < info.levels; ++l) {
            const Vec3 q = (between(origin, p) - Vec3{info.level[l].corner[0], info.level[l].corner[1], info.level[l].corner[2]}) * (1 / info.level[l].cell);
            const float e = float(info.cells) - 1;
            if (!(q.x > 1 && q.y > 1 && q.z > 1 && q.x < e && q.y < e && q.z < e)) continue;
            const Vec3 c = q + n * off;
            if (!full) return n.x * n.x * fetch(l, n.x >= 0 ? 0 : 1, c) + n.y * n.y * fetch(l, n.y >= 0 ? 2 : 3, c) + n.z * n.z * fetch(l, n.z >= 0 ? 4 : 5, c);
            float sum = 0;
            for (int a = 0; a < 3; ++a) { const float v = get(n, a); sum += 0.5f * ((v * v + v) * fetch(l, 2 * a, c) + (v * v - v) * fetch(l, 2 * a + 1, c)); }
            return std::fmax(sum, 0.0f);
        }
        return 0;
    }
    // fluxWalls, fluxPlace and fluxIndirect(p, n, v) of the shader, line by line.
    static Vec3 each(Vec3 a, Vec3 b, float (*f)(float, float)) { return {f(a.x, b.x), f(a.y, b.y), f(a.z, b.z)}; }
    static float step(float edge, float x) { return x < edge ? 0.0f : 1.0f; }
    static float times(float a, float b) { return a * b; }
    static float middle(float x) { return std::floor(x) + 0.5f; }
    Vec3 within(Vec3 v, float edge) const { const float m = float(info.cells) - edge; return {clampf(v.x, edge, m), clampf(v.y, edge, m), clampf(v.z, edge, m)}; }
    void walls(int level, Vec3 cell, float way[2][3]) const {
        const int n = info.cells, x = int(cell.x) + level % 3 * n, y = int(cell.y) + level / 3 * n, z = int(cell.z) + info.levels * n;
        const uint32_t p = px[size_t(x) + size_t(info.width) * (size_t(y) + size_t(info.height) * size_t(z))];
        for (int a = 0; a < 3; ++a) {
            const float v = std::floor(std::ldexp(float((p >> (9 * a)) & 511), int(p >> 27) - 24) * 16 + 0.5f), b = std::floor((v + 0.5f) / 22);
            way[1][a] = (v - 22 * b) * 0.05f; way[0][a] = b * 0.05f;
        }
    }
    static Vec3 pick(const float way[2][3], Vec3 f) { return {way[f.x >= 0][0], way[f.y >= 0][1], way[f.z >= 0][2]}; }
    static Vec3 axisOf(Vec3 a, float m) { return a.x == m ? Vec3{1, 0, 0} : (a.y == m ? Vec3{0, 1, 0} : Vec3{0, 0, 1}); }
    static float signOf(float x, float) { return x < 0 ? -1.0f : (x > 0 ? 1.0f : 0.0f); }
    static Vec3 beyond(Vec3 c, Vec3 f, Vec3 s, Vec3 n, const float way[2][3]) {
        const Vec3 w = pick(way, f);
        Vec3 r;
        for (int a = 0; a < 3; ++a) {
            const float side = get(f, a) < 0 ? -1.0f : 1.0f, own = std::fmax(dot(c - s, n), 0.05f) / std::fmax(-get(n, a) * side, 1e-3f);
            setAt(r, a, (1 - step(std::fabs(get(f, a)), get(w, a))) * (1 - step(own - 0.1f, get(w, a))) * side);
        }
        return r;
    }
    static Vec3 opened(Vec3 f, const float way[2][3]) {
        const Vec3 g{clampf(f.x, -0.5f, 0.5f), clampf(f.y, -0.5f, 0.5f), clampf(f.z, -0.5f, 0.5f)};
        return each(g, each(Vec3{1.02f, 1.02f, 1.02f}, pick(way, f), step), times);
    }
    static bool any(Vec3 v) { return v.x != 0 || v.y != 0 || v.z != 0; }
    Vec3 place(int l, const DVec3& p, Vec3 n, Vec3 v) const {
        const Vec3 s = (between(origin, p) - Vec3{info.level[l].corner[0], info.level[l].corner[1], info.level[l].corner[2]}) * (1 / info.level[l].cell);
        const Vec3 an{std::fabs(n.x), std::fabs(n.y), std::fabs(n.z)}, q = within(s + n * 0.5f + v * 0.1f, 1.01f);
        Vec3 c{middle(q.x), middle(q.y), middle(q.z)};
        const float most = std::fmax(an.x, std::fmax(an.y, an.z));
        if (dot(c - s, n) < 0) c = within(c + each(axisOf(an, most), each(n, n, signOf), times), 1.5f);
        float way[2][3], way2[2][3];
        walls(l, c, way);
        Vec3 b = beyond(c, q - c, s, n, way);
        if (any(b)) { c = within(c + b, 1.5f); walls(l, c, way); }
        const float t = clampf((most - 0.9f) / 0.09f, 0, 1), flat = t * t * (3 - 2 * t);
        Vec3 f = q - c;
        f = opened(f - n * (dot(f, n) * flat), way);
        const Vec3 a{std::fabs(f.x), std::fabs(f.y), std::fabs(f.z)};
        const float largest = std::fmax(a.x, std::fmax(a.y, a.z));
        if (a.x + a.y + a.z - largest < 0.001f) return c + f;
        const Vec3 k = axisOf(a, largest), rest = Vec3{1, 1, 1} - k, to = each(k, each(f, f, signOf), times);
        walls(l, c + to, way);
        b = each(beyond(c + to, each(rest, f, times), s, n, way), rest, times);
        if (any(b)) {
            walls(l, c + b, way2);
            if (dot(beyond(c + b, each(k, f, times), s, n, way2), to) > 0.5f) {
                c = within(c + to + b, 1.5f);
                walls(l, c, way);
                f = q - c;
                return c + opened(f - n * (dot(f, n) * flat), way);
            }
        }
        return c + each(f, each(k, each(Vec3{1.02f, 1.02f, 1.02f}, pick(way, f), step), [](float x, float y) { return std::fmax(x, y); }), times);
    }
    float indirect(const DVec3& p, Vec3 n, Vec3 v, bool full) const {
        for (int l = 0; l < info.levels; ++l) {
            const Vec3 q = (between(origin, p) - Vec3{info.level[l].corner[0], info.level[l].corner[1], info.level[l].corner[2]}) * (1 / info.level[l].cell);
            const float e = float(info.cells) - 1;
            if (!(q.x > 1 && q.y > 1 && q.z > 1 && q.x < e && q.y < e && q.z < e)) continue;
            const Vec3 c = place(l, p, n, v);
            float sum = 0;
            for (int a = 0; a < 3; ++a) {
                const float x = get(n, a);
                sum += full ? 0.5f * ((x * x + x) * fetch(l, 2 * a, c) + (x * x - x) * fetch(l, 2 * a + 1, c)) : x * x * fetch(l, x >= 0 ? 2 * a : 2 * a + 1, c);
            }
            return std::fmax(sum, 0.0f);
        }
        return 0;
    }
};

// fluxSun() of the shader, line by line.
static float shaderSun(const Flux::Shadow& t, const DVec3& p, Vec3 n) {
    const Vec3 q = between(t.corner, p);
    const float z = dot(q, t.forward), facing = dot(n, t.forward);
    if (facing >= 0) return 0;
    const float x = dot(q, t.right) / t.cell - 0.5f, y = dot(q, t.up) / t.cell - 0.5f, most = float(t.size) - 1.001f;
    if (x < 0 || y < 0 || x > most || y > most) return 1;
    const int ix = int(x), iy = int(y);
    const float fx = x - float(ix), fy = y - float(iy), sx = -dot(n, t.right) * t.cell / facing, sy = -dot(n, t.up) * t.cell / facing;
    const float limit = 4 * t.cell, bias = 1e-3f + 2e-4f * std::fabs(z);
    const float margin = 0.01f + t.cell * (0.5f + std::fmin(std::sqrt(sx * sx + sy * sy) / t.cell, 4.0f));
    const auto depth = [&](const float* table, size_t i) { const float d = table ? table[i] : 1e30f; return std::bit_cast<uint32_t>(d) & 1 ? d + margin : d; };
    float sum = 0;
    for (int k = 0; k < 4; ++k) {
        const int cx = k & 1, cy = k >> 1;
        const float here = z + clampf((float(cx) - fx) * sx + (float(cy) - fy) * sy, -limit, limit) - bias;
        const size_t i = size_t(iy + cy) * size_t(t.size) + size_t(ix + cx);
        if (here < minf(depth(t.depth, i), depth(t.movingDepth, i))) sum += (cx ? fx : 1 - fx) * (cy ? fy : 1 - fy);
    }
    return sum;
}

static int block(World& w, Vec3 at, Vec3 half, int material, Quat turn = {}) {
    BodyDef b; b.type = BodyType::Static; b.position = at; b.rotation = turn; b.material = uint8_t(material);
    return w.addBox(b, half);
}
static void room(World& w, Vec3 h, float t) {
    for (int a = 0; a < 3; ++a) for (int s = -1; s <= 1; s += 2) {
        Vec3 e = h + Vec3{t, t, t}, at;
        setAt(e, a, 0.5f * t); setAt(at, a, float(s) * (get(h, a) + 0.5f * t));
        block(w, at, e, 1);
    }
}

int main() {
    // 1. Fresnel: 4 % head-on, nothing polarised along Brewster's angle, total reflection from inside.
    CHECK(std::fabs(glassFresnel(1, 1.5f) - 0.04f) < 1e-6f && glassFresnel(0, 1.5f) > 0.999f, "glass reflects %g head-on", glassFresnel(1, 1.5f));
    {
        const float c = 1 / std::sqrt(1 + 1.5f * 1.5f), ct = glassInside(c, 1.5f), rs = (c - 1.5f * ct) / (c + 1.5f * ct);
        CHECK(std::fabs(glassFresnel(c, 1.5f) - 0.5f * rs * rs) < 1e-6f, "Brewster: %g, half of the other polarisation %g", glassFresnel(c, 1.5f), 0.5f * rs * rs);
        const float critical = std::sqrt(1 - 1 / 2.25f);
        CHECK(glassFresnel(critical - 0.001f, 1 / 1.5f) == 1 && glassFresnel(critical + 0.01f, 1 / 1.5f) < 1, "total reflection beyond 41.8 degrees");
        uint8_t t[65];
        fillFresnelTable(1.5f, t, 65);
        CHECK(t[64] == 10 && t[0] == 255, "table %d %d", t[64], t[0]);
    }
    // 2. Snell; a pane shifts and does not turn: against a ray bent twice.
    for (int i = 0; i < 200; ++i) {
        const float a = rnd(), b = rnd(), c = rnd(), t = 0.002f + 0.1f * rnd(), ior = 1.1f + rnd();
        const Vec3 n = normalize(Vec3{a - 0.5f, b - 0.5f, c + 0.1f});
        const float u = rnd(), v = rnd();
        Vec3 side = normalize(cross(n, Vec3{u - 0.5f, v - 0.5f, 1}));
        const float angle = 1.4f * rnd();
        const Vec3 view = side * std::sin(angle) - n * std::cos(angle), in = bend(view, n, 1 / ior);
        CHECK(std::fabs(length(cross(in, n)) * ior - std::sin(angle)) < 1e-4f && std::fabs(length(in) - 1) < 1e-4f, "Snell at %g rad", angle);
        const Vec3 at = in * (t / -dot(in, n)), out = bend(in, n, ior);  // from the point of entry
        CHECK(length(out - view) < 2e-3f, "parallel again: off by %g", length(out - view));
        const Vec3 miss = at - view * dot(at, view), got = plateShift(view, n, t, ior);
        CHECK(length(miss - got) < 1e-4f * (1 + t * 50), "shift of a pane of %g m at %g rad: %g, traced %g", t, angle, length(got), length(miss));
    }
    CHECK(lengthSq(bend(normalize(Vec3{1, -0.2f, 0}), {0, 1, 0}, 1.5f)) == 0, "no way out: total reflection");
    // 3. The screen offset against a traced ray: a tilted surface 3 m from the eye, a wall 1 m behind it.
    for (int i = 1; i <= 4; ++i) {
        const float tilt = 0.05f * float(i), focal = 1.7f;
        const Vec3 n{std::sin(tilt), 0, std::cos(tilt)}, in = bend({0, 0, -1}, n, 1 / 1.33f);
        const float x = in.x / -in.z * 1.0f, uv = 0.5f * focal * x / 4, got = screenShift(n, 1.33f, 1, 4, focal, focal).x;
        CHECK(std::fabs(got / uv - 1) < 0.05f, "distortion at a tilt of %g rad: %g of the picture, traced %g", tilt, got, uv);
    }
    // 4. Caustics: bundles of rays through a ball-shaped and a wavy surface; the gain is the ratio of areas.
    for (int i = 1; i <= 8; ++i) {
        const float R = 0.5f, D = 0.25f * float(i), ior = 1.5f, e = 0.002f;  // focus at R n / (n - 1) = 1.5 m
        const Vec3 n = normalize(Vec3{e, std::sqrt(R * R - e * e), 0}), d = bend({0, -1, 0}, n, 1 / ior);
        const float x = e + d.x / -d.y * D, traced = (e * e) / (x * x), got = causticGain(1 / R, 1 / R, ior, D, 1e6f);
        if (i == 6) CHECK(got > 1000 && std::fabs(x) < 1e-4f, "in the focus: gain %g, ray at %g m", got, x);
        else CHECK(std::fabs(got / traced - 1) < 0.02f, "lens at %g m: gain %g, traced %g", D, got, traced);
    }
    {
        // waves of 1 cm in 1.5 m of water: E(x) = 1 / |dx' / dx|
        const float A = 0.01f, k = 6, D = 1.5f, ior = 1.33f, e = 1e-2f;
        auto normal = [&](float x) { return normalize(Vec3{A * k * std::sin(k * x), 1, 0}); };  // height A cos k x
        auto lands = [&](float x) { const Vec3 d = bend({0, -1, 0}, normal(x), 1 / ior); return x + d.x / -d.y * D; };
        float most = 0, brightest = 0;
        for (int i = 0; i < 100; ++i) {
            const float x = 0.0105f * float(i), traced = 2 * e / std::fabs(lands(x + e) - lands(x - e)), got = waterCaustic((normal(x + e).x - normal(x - e).x) / (2 * e), ior, D);
            most = std::fmax(most, std::fabs(got / traced - 1)); brightest = std::fmax(brightest, got);
        }
        CHECK(most < 0.02f && brightest > 1.1f, "light under waves: worst %.2f %% off, gain up to %.2f", 100 * most, brightest);
    }
    // 5. The formula for a pane is what Flux uses for true shapes.
    {
        World w; Flux f;
        f.params.levels = 1; f.params.cells = 32;
        FluxMaterial g; g.clear = true; g.absorption = {5, 50, 100, 20};
        f.setMaterial(1, g);
        block(w, {0, 0, 0}, {2, 2, 0.01f}, 1);
        f.settle(w, {0, 0, 0}, 1);
        for (int i = 0; i < 10; ++i) {
            const float t = 0.13f * float(i), c = std::cos(t);
            const float got = f.transmission({double(-std::sin(t)), 0, double(-c)}, {double(std::sin(t)), 0, double(c)}).g, want = glassTransmit(c, 0.02f, 50, 1.5f);
            CHECK(std::fabs(got - want) < 2e-3f, "pane at %g rad: %g, formula %g", t, got, want);
        }
    }
    // 6. Three and six reads of the texture against Flux::indirect in a lit room with boxes in it; nothing
    //    but darkness in a sealed box with walls of 1 cm, a fiftieth of a cell.
    {
        World w; Flux f;
        f.params.cells = 32; f.params.levels = 2; f.params.cellSize = 0.25f;
        room(w, {2.5f, 1.5f, 2.5f}, 0.3f);
        block(w, {-1, -0.8f, -0.5f}, {0.5f, 0.7f, 0.5f}, 1, axisAngle({0, 1, 0}, 0.4f));
        LampDef l; l.position = {1, 1, 0.5f}; l.intensity = {10, 10, 10, 0};
        f.addLamp(l);
        f.settle(w, {0, 0, 0}, 16);
        const Texture t(f, true);
        double err[5] = {}, sum = 0;
        int count = 0;
        for (int i = 0; i < 4000; ++i) {
            const float a = rnd(), b = rnd(), c = rnd(), d = rnd(), e = rnd();
            const RayHit h = w.raycast({double(a * 4 - 2), double(b * 2 - 0.2f), double(c * 4 - 2)}, normalize(Vec3{d - 0.5f, e - 0.5f, a - 0.5f}) * 20.0f);
            if (!h.hit) continue;
            const double want = double(f.indirect(h.point, h.normal).g);
            const float got[5] = {t.indirect(h.point, h.normal, 1, false), t.indirect(h.point, h.normal, 1, true), t.indirect(h.point, h.normal, 0.5f, true), t.indirect(h.point, h.normal, h.normal, false), t.indirect(h.point, h.normal, h.normal, true)};
            for (int k = 0; k < 5; ++k) err[k] += (double(got[k]) - want) * (double(got[k]) - want);
            sum += want * want; ++count;
        }
        CHECK(count > 3000 && std::sqrt(err[0] / sum) < 0.1 && std::sqrt(err[1] / sum) < 0.1 && std::sqrt(err[2] / sum) < 0.1, "texture against indirect(): rms %.1f %% with three reads, %.1f %% with six, %.1f %% with six at half a cell", 100 * std::sqrt(err[0] / sum), 100 * std::sqrt(err[1] / sum), 100 * std::sqrt(err[2] / sum));
        std::printf("texture against indirect(), rms: a cell off %.1f and %.1f %%, by the places of surfaces %.1f and %.1f %% (three and six reads)\n", 100 * std::sqrt(err[0] / sum), 100 * std::sqrt(err[1] / sum), 100 * std::sqrt(err[3] / sum), 100 * std::sqrt(err[4] / sum));
        CHECK(std::sqrt(err[3] / sum) < 0.1 && std::sqrt(err[4] / sum) < 0.1, "texture with places of surfaces against indirect(): rms %.1f %% with three reads, %.1f %% with six", 100 * std::sqrt(err[3] / sum), 100 * std::sqrt(err[4] / sum));
        World w2; Flux g;
        g.params.cells = 32; g.params.levels = 2; g.params.cellSize = 0.5f;
        room(w2, {1.8f, 1.8f, 1.8f}, 0.01f);
        FluxSky k; k.zenith = k.horizon = k.ground = {30, 30, 30, 0};
        g.setSky(k);
        g.settle(w2, {0, 0, 0}, 6);
        const Texture u(g);
        float safe = 0, sharp = 0;
        for (int i = 0; i < 2000; ++i) {
            const float a = rnd(), b = rnd();
            const int axis = i % 3;
            Vec3 p, n;
            setAt(p, axis, i & 1 ? 1.8f : -1.8f); setAt(n, axis, i & 1 ? -1.0f : 1.0f);
            setAt(p, (axis + 1) % 3, 2.4f * a - 1.2f); setAt(p, (axis + 2) % 3, 2.4f * b - 1.2f);
            safe = std::fmax(safe, u.indirect(p, n, 1, false)); sharp = std::fmax(sharp, u.indirect(p, n, 0.5f, false));
        }
        CHECK(safe == 0 && u.indirect({0, 1.81, 0}, {0, 1, 0}, 1, false) > 85, "sealed box read from the texture: %g inside (%g at half a cell), %g on its roof", safe, sharp, u.indirect({0, 1.81, 0}, {0, 1, 0}, 1, false));
    }
    // 6b. The same box anywhere between the cells and up to its very corners, read by the places of surfaces: dark inside, and
    //     outside as bright as indirect() says. The eye is somewhere on the lit or dark side, in front of the surface.
    for (int shift = 0; shift < 8; ++shift) {
        World w; Flux f;
        f.params.cells = 32; f.params.levels = 2; f.params.cellSize = 0.5f;
        const Vec3 at{0.07f * float(shift), 0.11f * float(shift), 0.05f * float(shift)};
        for (int a = 0; a < 3; ++a) for (int s = -1; s <= 1; s += 2) {
            Vec3 e{1.81f, 1.81f, 1.81f}, c = at;
            setAt(e, a, 0.005f); setAt(c, a, get(at, a) + float(s) * 1.805f);
            block(w, c, e, 1);
        }
        FluxSky k; k.zenith = k.horizon = k.ground = {30, 30, 30, 0};
        f.setSky(k);
        f.settle(w, {0, 0, 0}, 4);
        const Texture t(f, true);
        float inside = 0, stepped = 0, least = 1e30f;
        double err = 0, sum = 0;
        for (int i = 0; i < 3000; ++i) {
            const float a = rnd(), b = rnd(), c = rnd(), d = rnd(), e = rnd();
            const int axis = i % 3;
            const float s = i & 1 ? 1.0f : -1.0f;
            Vec3 p = at, n, eye = at + Vec3{c * 3 - 1.5f, d * 3 - 1.5f, e * 3 - 1.5f};
            setAt(p, axis, get(at, axis) + s * 1.8f); setAt(n, axis, -s);
            setAt(p, (axis + 1) % 3, get(at, (axis + 1) % 3) + 3.598f * a - 1.799f); setAt(p, (axis + 2) % 3, get(at, (axis + 2) % 3) + 3.598f * b - 1.799f);
            const DVec3 q{double(p.x), double(p.y), double(p.z)}, out{q.x - 0.01 * double(n.x), q.y - 0.01 * double(n.y), q.z - 0.01 * double(n.z)};
            inside = std::fmax(inside, t.indirect(q, n, normalize(eye - p), (i & 8) != 0));
            stepped = std::fmax(stepped, t.indirect(q, n, 1, false));
            const float got = t.indirect(out, -n, normalize(-n + (eye - at) * 0.5f), false), want = f.indirect(out, -n).g;
            least = std::fmin(least, got / want);
            err += double(got - want) * double(got - want); sum += double(want) * double(want);
        }
        if (shift % 4 == 1) std::printf("sealed box, shift %d: inside %g (%g a cell off), outside at least %.2f of indirect(), rms %.1f %%\n", shift, double(inside), double(stepped), double(least), 100 * std::sqrt(err / sum));
        CHECK(inside == 0 && least > 0.8f && std::sqrt(err / sum) < 0.05, "sealed box %d by the places of surfaces: %g inside, outside at least %g of indirect(), rms %.1f %%", shift, inside, least, 100 * std::sqrt(err / sum));
    }
    // 7. The sun's table read as the shader reads it, against the true shapes: fixed and moving, all turned.
    {
        World w; Flux f;
        f.params.cells = 32; f.params.levels = 2; f.params.cellSize = 0.25f;
        block(w, {0, -0.5f, 0}, {20, 0.5f, 20}, 1);
        block(w, {1, 0.8f, -1}, {0.5f, 0.8f, 0.7f}, 1, axisAngle(normalize(Vec3{0.2f, 1, 0.1f}), 0.5f));
        BodyDef b; b.type = BodyType::Kinematic; b.position = {-1.2, 1, 0.5}; b.rotation = axisAngle(normalize(Vec3{1, 1, 0}), 0.7f);
        const int box = w.addBox(b, {0.4f, 0.4f, 0.4f});
        const Vec3 sun = normalize(Vec3{0.5f, -1, 0.35f});
        f.setSun({sun, {800, 800, 800, 0}});
        f.settle(w, {0, 1, 0}, 2);
        for (int i = 1; i <= 3; ++i) { w.setTransform(box, {-1.2 + 0.1 * i, 1, 0.5}, axisAngle(normalize(Vec3{1, 1, 0}), 0.7f + 0.1f * float(i))); f.update(w, {0, 1, 0}); }
        const Flux::Shadow t = f.sunShadow(0);
        CHECK(t.depth && t.movingDepth && !t.tint && t.size > 0, "tables of the sun for fixed and for moving shapes, none for glass");
        int wrong = 0, lit = 0, dark = 0;
        for (int i = 0; t.depth && i < 6000; ++i) {
            const float a = rnd(), c = rnd(), e = rnd(), g = rnd();
            const RayHit h = w.raycast({double(a * 5 - 2.5f), 3, double(c * 5 - 2.5f)}, normalize(Vec3{e - 0.5f, -1, g - 0.5f}) * 10.0f);
            if (!h.hit || dot(h.normal, sun) > -0.05f) continue;
            const DVec3 from = moved(h.point, h.normal * 1e-3f);
            const bool seen = f.transmission(from, moved(from, sun * -20.0f)).g > 0.5f;
            (seen ? lit : dark)++;
            wrong += (shaderSun(t, h.point, h.normal) > 0.5f) != seen;
        }
        CHECK(lit > 1000 && dark > 300 && wrong < (lit + dark) / 50, "sun by the shader: %d of %d points wrong (%d lit, %d dark), table cells of %g m", wrong, lit + dark, lit, dark, t.cell);
        std::printf("sun by the shader: %d of %d points wrong, table cells of %g m\n", wrong, lit + dark, double(t.cell));
    }
    return finish("flux glass 3D");
}
