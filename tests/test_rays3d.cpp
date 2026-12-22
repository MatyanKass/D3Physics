// Rays against surfaces made of triangles: an independent search over all triangles in double
// precision, and heights that are known beforehand.
#include <cmath>
#include <vector>

#include "check.h"
#include "d3/physics/d3/world.h"

using namespace d3;
using namespace d3::phys::dim3;

namespace {
struct D { double x, y, z; };
D sub(D a, D b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
D crs(D a, D b) { return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x}; }
double dt(D a, D b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
D up(Vec3 v) { return {double(v.x), double(v.y), double(v.z)}; }

// Plane first, then three edge tests: not the formula of the engine. 2: missed; near: closer than 1e-5 to an edge.
double brute(const std::vector<Vec3>& v, const std::vector<uint32_t>& idx, Vec3 o, Vec3 d, bool& near) {
    double best = 2;
    near = false;
    for (size_t i = 0; i + 2 < idx.size(); i += 3) {
        const D a = up(v[idx[i]]), b = up(v[idx[i + 1]]), c = up(v[idx[i + 2]]), n = crs(sub(b, a), sub(c, a)), dd = up(d);
        const double down = -dt(dd, n);
        if (down <= 0) continue;
        const double t = dt(sub(up(o), a), n) / down;
        if (t < 0 || t > 1) continue;
        const D p = {double(o.x) + dd.x * t, double(o.y) + dd.y * t, double(o.z) + dd.z * t};
        const double n2 = dt(n, n), w0 = dt(crs(sub(b, a), sub(p, a)), n) / n2, w1 = dt(crs(sub(c, b), sub(p, b)), n) / n2, w2 = dt(crs(sub(a, c), sub(p, c)), n) / n2;
        const double least = std::fmin(w0, std::fmin(w1, w2));
        if (std::fabs(least) < 1e-5) near = true;
        if (least >= 0 && t < best) best = t;
    }
    return best;
}
}  // namespace

int main() {
    Rng r(9);
    // a bumpy sheet as a mesh and as a height field: every ray against all triangles
    const int n = 24;
    std::vector<float> h;
    for (int i = 0; i < n * n; ++i) h.push_back(r.range(-0.7f, 0.7f));
    const auto field = makeHeightField(n, n, 0.5f, h);
    std::vector<Vec3> v;
    std::vector<uint32_t> t;
    for (int z = 0; z < n; ++z) for (int x = 0; x < n; ++x) v.push_back(field->vertex(x, z));
    for (int z = 0; z + 1 < n; ++z) for (int x = 0; x + 1 < n; ++x) {
        const uint32_t a = uint32_t(z * n + x), b = a + 1, c = a + uint32_t(n), d = c + 1;
        t.insert(t.end(), {a, c, b, d, b, c});
    }
    BodyDef bd; bd.type = BodyType::Static;
    World wm, wf;
    wm.addMesh(bd, buildMesh(v.data(), int(v.size()), t.data(), int(t.size() / 3)));
    wf.addHeightField(bd, field);
    int hits = 0, wrong = 0;
    for (int k = 0; k < 4000; ++k) {
        const float ox = r.range(-7, 7), oy = r.range(0.5f, 3), oz = r.range(-7, 7), dx = r.range(-6, 6), dy = r.range(-6, 0), dz = r.range(-6, 6);
        bool near;
        const double want = brute(v, t, {ox, oy, oz}, {dx, dy, dz}, near);
        if (near) continue;
        hits += want <= 1;
        for (const World* w : {&wm, &wf}) {
            const RayHit q = w->raycast({ox, oy, oz}, {dx, dy, dz});
            if (q.hit != (want <= 1) || (q.hit && std::fabs(double(q.fraction) - want) > 2e-5)) ++wrong;
        }
    }
    CHECK(hits > 1000, "only %d rays hit", hits);
    CHECK(wrong == 0, "%d answers differ from the search over all triangles (%d hits)", wrong, hits);
    return finish("rays3d");
}
