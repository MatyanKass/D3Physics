// 3D destruction, single bodies: cutting against volume formulas and sampling, conservation of
// momentum and energy, breaking heights, limits, determinism.
#include <algorithm>
#include <cinttypes>
#include <cmath>
#include <limits>
#include <memory>
#include <string>
#include <vector>

#include "check.h"
#include "d3/core/jobs.h"
#include "d3/core/math.h"
#include "d3/physics/d3/fracture.h"

using namespace d3;
using namespace d3::phys::dim3;

static const float kDt = 1 / 60.0f;

namespace {

// Volume and area straight from the triangles of the faces, in doubles, without any of the module's own code.
double hullVolume(const Hull& h, double* area = nullptr) {
    double v = 0, a = 0;
    for (int f = 0; f < h.faceCount(); ++f) {
        const int b = h.faceStart[size_t(f)], e = h.faceStart[size_t(f) + 1];
        const Vec3 p = h.verts[h.faceVerts[size_t(b)]];
        for (int i = b + 1; i + 1 < e; ++i) {
            const Vec3 q = h.verts[h.faceVerts[size_t(i)]], r = h.verts[h.faceVerts[size_t(i) + 1]];
            const double px = p.x, py = p.y, pz = p.z, qx = q.x, qy = q.y, qz = q.z, rx = r.x, ry = r.y, rz = r.z;
            v += px * (qy * rz - qz * ry) - py * (qx * rz - qz * rx) + pz * (qx * ry - qy * rx);
            const double ux = qx - px, uy = qy - py, uz = qz - pz, wx = rx - px, wy = ry - py, wz = rz - pz;
            const double cx = uy * wz - uz * wy, cy = uz * wx - ux * wz, cz = ux * wy - uy * wx;
            a += std::sqrt(cx * cx + cy * cy + cz * cz);
        }
    }
    if (area) *area = a / 2;
    return v / 6;
}
bool insideHull(const Hull& h, Vec3 p, float slack) {
    for (int f = 0; f < h.faceCount(); ++f) if (dot(h.normals[size_t(f)], p) > h.offsets[size_t(f)] + slack) return false;
    return true;
}

struct Sums { double mass = 0; Vec3 p, l; double kinetic = 0, potential = 0; };
Sums sums(const World& w) {
    Sums s;
    for (int b : w.bodies()) s.mass += double(w.mass(b));
    s.p = w.linearMomentum(); s.l = w.angularMomentum();
    s.kinetic = double(w.kineticEnergy()); s.potential = double(w.potentialEnergy());
    return s;
}

struct Solid { const char* name; int material; std::function<int(World&, const BodyDef&)> make; double volume; };

}  // namespace

int main() {
    Jobs four(4), two(2);

    // 1. Every shape, every material: the pieces have the volume and the mass of the body, lie inside
    //    it and not in each other. The pieces keep the position and the speed of the material.
    {
        std::vector<Vec3> wedge{  // a prism without one of its three tetrahedra
            {0, 0, 0}, {1, 0, 0}, {0, 0, 0.7f}, {0, 0.8f, 0}, {1, 0.8f, 0}};
        const auto wedgeHull = buildHull(wedge.data(), int(wedge.size()));
        const double pi = 3.14159265358979;
        const std::vector<Solid> solids{
            {"box", kFractureConcrete, [](World& w, const BodyDef& d) { return w.addBox(d, {0.5f, 0.3f, 0.4f}); }, 0.48},
            {"pane", kFractureGlass, [](World& w, const BodyDef& d) { return w.addBox(d, {1.0f, 0.7f, 0.003f}); }, 8 * 1.0 * 0.7 * 0.003},
            {"hair-thin pane", kFractureGlass, [](World& w, const BodyDef& d) { return w.addBox(d, {1.0f, 0.7f, 0.0004f}); }, 8 * 1.0 * 0.7 * 0.0004},
            {"stick", kFractureWood, [](World& w, const BodyDef& d) { return w.addBox(d, {0.03f, 0.9f, 0.05f}); }, 8 * 0.03 * 0.9 * 0.05},
            {"ice", kFractureIce, [](World& w, const BodyDef& d) { return w.addBox(d, {1.5f, 0.1f, 1.0f}); }, 1.2},
            {"plate", kFractureMetal, [](World& w, const BodyDef& d) { return w.addBox(d, {0.5f, 0.02f, 0.5f}); }, 0.04},
            {"ball", kFractureCeramic, [](World& w, const BodyDef& d) { return w.addSphere(d, 0.4f); }, 4 * pi / 3 * 0.064},
            {"capsule", kFractureStone, [](World& w, const BodyDef& d) { return w.addCapsule(d, 0.5f, 0.2f); }, pi * 0.04 * 1.0 + 4 * pi / 3 * 0.008},
            {"wedge", kFractureStone, [&](World& w, const BodyDef& d) { return w.addHull(d, wedgeHull); }, 0.7 * 0.8 / 3},
        };
        Rng r(3);
        for (const Solid& s : solids)
            for (int n : {2, 12, 60}) {
                World w; w.params.gravity = {};
                Fracture f(w);
                f.params.minPiece = 0; f.params.maxDebris = -1;
                BodyDef bd; bd.position = {3, 4, -5}; bd.rotation = axisAngle({1, 2, 0.5f}, 0.8f); bd.density = 1500;
                const int b = s.make(w, bd);
                CHECK(b >= 0 && f.makeBreakable(b, s.material), "%s cannot be made breakable", s.name);
                w.setLinearVelocity(b, {4, -1, 2}); w.setAngularVelocity(b, {1, 3, -2});
                const Transform frame{w.position(b), w.rotation(b)};
                const Sums before = sums(w);
                const Aabb box = w.bounds(b);
                f.shatter(b, w.centerOfMass(b), {0, -1, 0}, n);
                // read the pieces
                struct Part { Transform pose; std::shared_ptr<const Hull> hull; Vec3 origin; };
                std::vector<Part> parts;
                double volume = 0, mass = 0;
                bool origins = true;
                for (int id : w.bodies()) {
                    mass += double(w.mass(id));
                    for (int sh : w.shapes(id)) {
                        PieceInfo pi2;
                        if (!f.piece(sh, pi2)) { CHECK(false, "a piece without a record"); continue; }
                        volume += hullVolume(*pi2.hull);
                        parts.push_back({{w.position(id), w.rotation(id)}, pi2.hull, pi2.origin});
                        origins = origins && length(apply(frame, pi2.origin) - w.position(id)) < 3e-6f;
                    }
                }
                CHECK(int(parts.size()) >= std::min(n, 2) && int(parts.size()) <= n, "%s into %d: %zu pieces", s.name, n, parts.size());
                CHECK(std::fabs(volume / s.volume - 1) < 1e-5, "%s into %d: volume %.9g, formula %.9g", s.name, n, volume, s.volume);
                CHECK(std::fabs(mass / (1500 * s.volume) - 1) < 1e-5, "%s into %d: mass %.9g, expected %.9g", s.name, n, mass, 1500 * s.volume);
                CHECK(origins, "%s into %d: a piece is not where its origin says", s.name, n);
                const Sums after = sums(w);
                CHECK(length(after.p - before.p) < 2e-5f * length(before.p), "%s into %d: momentum moved by %g of %g", s.name, n, double(length(after.p - before.p)), double(length(before.p)));
                // a ball becomes a many-sided hull: its inertia differs a little
                const double lost = s.volume == solids[6].volume || s.volume == solids[7].volume ? 1e-2 : 5e-5;
                CHECK(double(length(after.l - before.l)) < lost * double(length(before.l)), "%s into %d: angular momentum moved by %g of %g", s.name, n, double(length(after.l - before.l)), double(length(before.l)));
                CHECK(std::fabs(after.kinetic / before.kinetic - 1) < lost, "%s into %d: energy %g, before %g", s.name, n, after.kinetic, before.kinetic);
                // points: none may be in two pieces, and those deep in the solid must be in one
                int twice = 0, none = 0, in = 0;
                for (int k = 0; k < 4000; ++k) {
                    const float x = r.range(box.lo.x, box.hi.x), y = r.range(box.lo.y, box.hi.y), z = r.range(box.lo.z, box.hi.z);
                    int hits = 0, touch = 0;
                    for (const Part& p : parts) {
                        const Vec3 q = applyInv(p.pose, {x, y, z});
                        hits += insideHull(*p.hull, q, -2e-6f);
                        touch += insideHull(*p.hull, q, 4e-6f);
                    }
                    twice += hits > 1;
                    in += touch > 0;
                    // compare with the solid itself where that is a box
                    if (std::string(s.name) == "box") { const Vec3 q = vabs(applyInv(frame, {x, y, z})); none += (q.x < 0.5f && q.y < 0.3f && q.z < 0.4f) != (touch > 0); }
                }
                CHECK(twice == 0, "%s into %d: %d points lie in two pieces", s.name, n, twice);
                CHECK(none == 0, "%s into %d: %d points of the box are in no piece or outside", s.name, n, none);
                const Vec3 e = box.hi - box.lo;
                const double share = s.volume / (double(e.x) * double(e.y) * double(e.z));
                CHECK(std::fabs(in / 4000.0 - share) < 0.05, "%s into %d: pieces fill %.3f of the bounds, expected %.3f", s.name, n, in / 4000.0, share);
            }
    }
    // 2. Small near the hit, large far away.
    {
        World w; w.params.gravity = {};
        Fracture f(w); f.params.minPiece = 0;
        BodyDef bd;
        const int b = w.addBox(bd, {1, 1, 1});
        f.makeBreakable(b, kFractureConcrete);
        const std::vector<int> made = f.shatter(b, DVec3{Vec3{-1, 0, 0}}, {1, 0, 0}, 100);
        double nearV = 0, farV = 0; int nearN = 0, farN = 0;
        for (int id : made) { const double v = w.mass(id) / 1000.0; if (length(w.position(id) - Vec3{-1, 0, 0}) < 0.6f) { nearV += v; ++nearN; } else if (w.position(id).x > 0.2f) { farV += v; ++farN; } }
        CHECK(nearN > 10 && farN > 2 && nearV / nearN < 0.2 * farV / farN, "pieces near the hit: %d of %g m^3, far away: %d of %g m^3", nearN, nearN ? nearV / nearN : 0, farN, farN ? farV / farN : 0);
    }
    // 3. Wood splits along the grain, glass panes into pieces that go through the whole pane.
    {
        World w; w.params.gravity = {};
        Fracture f(w); f.params.minPiece = 0;
        BodyDef bd;
        const int b = w.addBox(bd, {0.1f, 1, 0.1f});
        f.makeBreakable(b, kFractureWood);
        double along = 0, across = 0;
        for (int id : f.shatter(b, DVec3{Vec3{0.1f, 0, 0}}, {-1, 0, 0}, 24)) { const Aabb a = w.bounds(id); along += double(a.hi.y - a.lo.y); across += 0.5 * double(a.hi.x - a.lo.x + a.hi.z - a.lo.z); }
        CHECK(along > 3 * across, "wood: pieces are %g long, %g thick (sums)", along, across);
        const int g = w.addBox(bd, {1, 1, 0.005f});
        f.makeBreakable(g, kFractureGlass);
        int through = 0, all = 0;
        for (int id : f.shatter(g, DVec3{Vec3{0.2f, 0.1f, 0.005f}}, {0, 0, -1}, 40)) { const Aabb a = w.bounds(id); ++all; through += a.hi.z - a.lo.z > 0.0099f; }
        CHECK(all > 25 && through == all, "glass: %d of %d pieces go through the pane", through, all);
    }
    // 4. The drop height that breaks a cube of side a: rho g h a = toughness. 5 % below it holds, 5 %
    //    above it breaks. A hit that was not enough leaves damage.
    for (int m : {int(kFractureGlass), int(kFractureConcrete), int(kFractureBrick), int(kFractureIce), int(kFractureStone)}) {
        const float a = 0.3f;
        float limit = 0;
        for (int above = 0; above < 2; ++above) {
            World w; w.params.groundPlane = true; w.params.gravity = {};  // it comes in with the speed of the fall
            Fracture f(w);
            limit = f.material(m).toughness / (2000 * 9.81f * a);
            const float speed = std::sqrt(2 * 9.81f * limit * (above ? 1.05f : 0.95f));
            BodyDef bd; bd.density = 2000; bd.position = {0, a / 2 + 0.03f, 0}; bd.linearVelocity = {0, -speed, 0};
            const int b = w.addBox(bd, {a / 2, a / 2, a / 2});
            f.makeBreakable(b, m);
            int cells = 0;
            for (int i = 0; i < 6; ++i) { w.step(kDt); f.step(kDt); cells += f.stats().cells; }
            CHECK((cells > 0) == (above == 1), "%s: a cube dropped from %.2f of the limit of %.2f m makes %d pieces", f.material(m).name.c_str(), above ? 1.05 : 0.95, double(limit), cells);
            PieceInfo info;
            if (!above && w.alive(b)) CHECK(f.piece(w.shapes(b)[0], info) && info.damage > 0.05f, "%s: no damage remembered", f.material(m).name.c_str());
        }
    }
    // 5. What one step of the module does to a crash: the momenta stay (a dent in metal moves the centre
    //    of mass by a hair, which angular momentum feels), kinetic energy never grows and
    //    pays at least for the cracks. Balls of all sizes and speeds against blocks of all materials.
    {
        Rng r(77);
        double worstP = 0, worstL = 0, worstE = -1e30;
        int broke = 0;
        for (int k = 0; k < 120; ++k) {
            World w; w.params.gravity = {};
            Fracture f(w); f.params.minPiece = 0; f.params.maxSpin = -1; f.params.maxDebris = -1;
            BodyDef bd; bd.density = 2400;
            const float hx = r.range(0.1f, 0.5f), hy = r.range(0.1f, 0.5f), hz = r.range(0.05f, 0.5f);
            const int b = w.addBox(bd, {hx, hy, hz});
            f.makeBreakable(b, k % kFractureBuiltinCount);
            BodyDef ball; ball.density = 7800;
            const float radius = r.range(0.04f, 0.15f), x = r.range(-0.8f, 0.8f), y = r.range(-0.8f, 0.8f), v = r.range(5, 60);
            ball.position = {x * hx, y * hy, hz + radius + 0.5f}; ball.linearVelocity = {0, 0, -v};
            w.addSphere(ball, radius);
            const double p0 = 7800 * 4.18879 * double(radius * radius * radius) * double(v);  // its momentum
            const double e0 = 0.5 * p0 * double(v);
            double cracks = 0, hits = 0, given = 0;
            for (int i = 0; i < 12; ++i) {
                w.step(kDt);
                const Sums a = sums(w);
                f.step(kDt);
                const Sums c = sums(w);
                for (const HitEvent& h : w.hits()) hits += 0.5 * double(h.impulse) * double(h.speed);
                for (const CrackEvent& e : f.cracks()) { cracks += double(e.energy); broke += e.pieces > 0; }
                worstP = std::max(worstP, double(length(c.p - a.p)) / p0);
                worstL = std::max(worstL, double(length(c.l - a.l)) / p0);
                // the solver has just taken half of J v out of the motion with every hit; the module may
                // give back only what the cracks did not need
                given += c.kinetic - a.kinetic;
                worstE = std::max(worstE, (given + cracks - hits) / e0);
            }
        }
        std::printf("crashes: %d cuts, momentum error %.1e, angular %.1e, energy gained %.1e\n", broke, worstP, worstL, worstE);
        CHECK(broke > 40, "only %d of 120 crashes broke something", broke);
        CHECK(worstP < 2e-6 && worstL < 1e-4, "momentum changed by %g, angular by %g of the momentum of the ball", worstP, worstL);
        CHECK(worstE < 1e-5, "more energy than there was, by %g of that of the ball", worstE);
    }
    // 6. A brick thrown on the floor: energy of the whole world never above the start (but for the 3 %
    //    that the core itself adds in the step of the first touch, where it cuts the way short but not
    //    the speed; the same without this module); everything
    //    sleeps in the end; mass of pieces and dust is the mass of the brick.
    for (int m : {int(kFractureGlass), int(kFractureConcrete), int(kFractureCeramic), int(kFractureIce), int(kFractureMortar)}) {
        World w; w.params.groundPlane = true;
        Fracture f(w);
        BodyDef bd; bd.density = 2000; bd.position = {0, 2.5f, 0}; bd.rotation = axisAngle({1, 0.3f, 0.2f}, 0.5f); bd.linearVelocity = {2, -4, 1};
        const int b = w.addBox(bd, {0.2f, 0.12f, 0.15f});
        f.makeBreakable(b, m);
        const double start = double(w.kineticEnergy() + w.potentialEnergy()), mass = double(w.mass(b));
        double most = 0, dust = 0;
        int asleep = -1;
        for (int i = 0; i < 1500 && asleep < 0; ++i) {
            w.step(kDt); f.step(kDt);
            most = std::max(most, double(w.kineticEnergy() + w.potentialEnergy()));
            for (const DustEvent& d : f.dust()) dust += double(d.mass);
            if (w.awakeCount() == 0) asleep = i;
        }
        CHECK(w.bodyCount() > 5, "%s did not break: %d bodies", f.material(m).name.c_str(), w.bodyCount());
        CHECK(most <= start * 1.03, "%s: energy %g J, started with %g J", f.material(m).name.c_str(), most, start);
        CHECK(std::fabs((sums(w).mass + dust) / mass - 1) < 1e-5, "%s: mass %g + dust %g, was %g", f.material(m).name.c_str(), sums(w).mass, dust, mass);
        CHECK(asleep >= 0, "%s: %d of %d pieces still awake after 25 s", f.material(m).name.c_str(), w.awakeCount(), w.bodyCount());
    }
    // 7. Metal bends at a corner instead of breaking, and keeps its mass.
    {
        World w; w.params.groundPlane = true;
        Fracture f(w);
        BodyDef bd; bd.density = 7800; bd.position = {0, 3, 0}; bd.rotation = axisAngle({1, 0, 1}, 0.9553f);
        const int b = w.addBox(bd, {0.2f, 0.2f, 0.2f});
        f.makeBreakable(b, kFractureMetal);
        const float mass = w.mass(b);
        float dent = 0;
        for (int i = 0; i < 120; ++i) { w.step(kDt); f.step(kDt); for (const CrackEvent& e : f.cracks()) dent = std::max(dent, e.dent); }
        CHECK(w.bodyCount() == 1 && dent > 1e-4f && std::fabs(w.mass(b) / mass - 1) < 1e-5f, "steel cube: %d bodies, dent %g m, mass %g of %g", w.bodyCount(), double(dent), double(w.mass(b)), double(mass));
    }
    // 8. Limits. Off: nothing ever breaks. Pieces per hit and per step, debris, generations, dust.
    {
        auto drop = [](auto&& set, auto&& look) {
            World w; w.params.groundPlane = true;
            Fracture f(w);
            set(f.params);
            for (int i = 0; i < 6; ++i) {
                BodyDef bd; bd.density = 2500; bd.position = {float(i) * 1.5f, 6, 0}; bd.linearVelocity = {0, -10, 0};
                f.makeBreakable(w.addBox(bd, {0.25f, 0.25f, 0.25f}), i % 2 ? kFractureGlass : kFractureConcrete);
            }
            for (int i = 0; i < 240; ++i) { w.step(kDt); f.step(kDt); look(w, f); }
            return w.bodyCount();
        };
        const int off = drop([](FractureParams& p) { p.enabled = false; }, [](World&, Fracture& f) { CHECK(f.stats().cells == 0, "cut although switched off"); });
        CHECK(off == 6, "switched off: %d bodies of 6", off);
        const int none = drop([](FractureParams& p) { p.maxDebris = 0; }, [](World&, Fracture&) {});
        CHECK(none == 6, "no debris allowed: %d bodies of 6", none);
        int most = 0, step = 0, waited = 0, deepest = 0;
        drop([](FractureParams& p) { p.maxPiecesPerHit = 9; p.maxPiecesPerStep = 14; p.maxDebris = 40; p.maxGeneration = 2; },
             [&](World& w, Fracture& f) {
                 most = std::max(most, f.debrisCount()); step = std::max(step, f.stats().cells); waited = std::max(waited, f.stats().waiting);
                 for (const CrackEvent& e : f.cracks()) CHECK(e.pieces <= 9, "%d pieces from one hit, limit 9", e.pieces);
                 for (int b : w.bodies()) for (int s : w.shapes(b)) { PieceInfo p; if (f.piece(s, p)) deepest = std::max(deepest, p.generation); }
             });
        CHECK(most <= 40 && most > 20, "debris %d, limit 40", most);
        CHECK(step <= 14 && step > 0, "%d pieces in one step, limit 14", step);
        CHECK(waited > 0, "six cubes hit the floor in one step, and nobody had to wait");
        CHECK(deepest <= 2 && deepest > 0, "generation %d, limit 2", deepest);
        float smallest = 1;
        drop([](FractureParams& p) { p.maxPiecesPerHit = -1; p.maxPiecesPerStep = -1; p.maxDebris = -1; p.maxGeneration = -1; p.minPiece = 0.05f; },
             [&](World& w, Fracture&) { for (int b : w.bodies()) smallest = std::min(smallest, w.mass(b) / 2500); });
        CHECK(smallest >= 0.05f * 0.05f * 0.05f * 0.9999f, "smallest piece %g m^3, limit %g", double(smallest), 0.05 * 0.05 * 0.05);
        // and fading
        const int left = drop([](FractureParams& p) { p.debrisLifetime = 1; p.fadeTime = 0.5f; }, [&](World& w, Fracture& f) { for (int b : w.bodies()) CHECK(f.fade(b) >= 0 && f.fade(b) <= 1, "fade %g", double(f.fade(b))); });
        CHECK(left <= 6, "%d bodies left after the debris has faded", left);
    }
    // 9. Pictures: the skin of the pieces is the skin of the box, cracks come in pairs.
    {
        World w; w.params.gravity = {};
        Fracture f(w); f.params.minPiece = 0;
        BodyDef bd;
        const int b = w.addBox(bd, {0.5f, 0.4f, 0.3f});
        f.makeBreakable(b, kFractureStone);
        double outer = 0, inner = 0, hull = 0;
        bool uv = true, facing = true;
        for (int round = 0; round < 2; ++round) {  // cut the pieces again: old cracks stay cracks
            for (int id : w.bodies()) f.shatter(id, w.centerOfMass(id), {0, 1, 0}, round ? 3 : 12);
            outer = inner = hull = 0;
            for (int id : w.bodies()) {
                PieceMesh m;
                PieceInfo info;
                const int s = w.shapes(id)[0];
                CHECK(f.mesh(s, m) && f.piece(s, info), "no mesh");
                double a;
                hullVolume(*info.hull, &a);
                hull += a;
                auto area = [&](const std::vector<uint32_t>& t) {
                    double sum = 0;
                    for (size_t i = 0; i + 2 < t.size(); i += 3) {
                        const Vec3 n = cross(m.positions[t[i + 1]] - m.positions[t[i]], m.positions[t[i + 2]] - m.positions[t[i]]);
                        sum += 0.5 * double(length(n));
                        facing = facing && dot(n, m.normals[t[i]]) >= -1e-7f;
                    }
                    return sum;
                };
                outer += area(m.outer); inner += area(m.inner);
                uv = uv && m.uv.size() == 2 * m.positions.size() && m.normals.size() == m.positions.size();
            }
            CHECK(std::fabs(outer / (2 * (1.0 * 0.8 + 1.0 * 0.6 + 0.8 * 0.6)) - 1) < 1e-4, "skin %g m^2, the box has %g", outer, 2 * (0.8 + 0.6 + 0.48));
            CHECK(inner > 1 && std::fabs((outer + inner) / hull - 1) < 1e-4, "inner faces %g m^2, all %g", inner, hull);
        }
        CHECK(uv && facing, "mesh arrays do not fit together");
    }
    // 10. Compounds: cut where they are hit, the parts stay whole.
    {
        World w; w.params.gravity = {};
        Fracture f(w); f.params.minPiece = 0;
        BodyDef bd;
        const int b = w.createBody(bd);
        ShapeDef d; d.density = 2000;
        for (int i = 0; i < 5; ++i) { d.position = {float(i) * 0.4f, 0, 0}; w.attachBox(b, d, {0.2f, 0.2f, 0.2f}); }
        CHECK(f.makeBreakable(b, kFractureConcrete) && f.bonds(b).size() == 4, "chain of 5 cubes: %zu bonds", f.bonds(b).size());
        for (const BondInfo& k : f.bonds(b)) CHECK(std::fabs(k.area - 0.16f) < 1e-5f, "bond of %g m^2, expected 0.16", double(k.area));
        const double mass = double(w.mass(b));
        f.breakBonds(b, DVec3{Vec3{0.6f, 0, 0}}, 0.05f);  // between the 2nd and the 3rd
        CHECK(w.bodyCount() == 2 && f.debrisCount() == 1, "cut in two: %d bodies", w.bodyCount());
        CHECK(w.shapes(b).size() == 3, "the larger half has %zu shapes and keeps the number", w.shapes(b).size());
        CHECK(std::fabs(sums(w).mass / mass - 1) < 1e-6, "mass changed");
        const std::vector<int> made = f.shatter(b, DVec3{Vec3{1.6f, 0, 0}}, {0, -1, 0}, 8);
        CHECK(made.size() == 8 && w.shapes(b).size() == 2, "last cube cut into %zu, %zu shapes stay", made.size(), w.shapes(b).size());
        CHECK(std::fabs(sums(w).mass / mass - 1) < 1e-5, "mass changed by cutting");
    }
    // 11. The same with 1, 2 and 4 threads, for a copy taken in the middle, and on every machine.
    {
        struct Result { uint64_t world, fracture; int bodies; };
        auto run = [](Jobs* jobs, bool copy) {
            World w; w.params.groundPlane = true; w.setJobs(jobs);
            Fracture f(w);
            Rng r(9);
            for (int i = 0; i < 20; ++i) {
                const float x = r.range(-2, 2), y = r.range(2, 9), z = r.range(-2, 2), a = r.range(-3, 3), v = r.range(-14, -4);
                BodyDef bd; bd.position = {x, y, z}; bd.rotation = axisAngle({x, 1, z}, a); bd.linearVelocity = {0, v, 0}; bd.density = 2000;
                const int b = i % 5 == 0 ? w.addSphere(bd, 0.2f) : i % 5 == 1 ? w.addCapsule(bd, 0.2f, 0.1f) : w.addBox(bd, {0.2f, 0.05f + 0.01f * float(i), 0.25f});
                f.makeBreakable(b, i % kFractureBuiltinCount);
            }
            std::unique_ptr<World> w2;
            std::unique_ptr<Fracture> f2;
            World* pw = &w; Fracture* pf = &f;
            for (int i = 0; i < 150; ++i) {
                if (copy && i == 60) { w2 = std::make_unique<World>(w); f2 = std::make_unique<Fracture>(f, *w2); w2->setJobs(jobs); pw = w2.get(); pf = f2.get(); }
                if (i == 80) pf->blast(DVec3{Vec3{0, 0, 0}}, 3, 30000, 200);
                pw->step(kDt); pf->step(kDt);
            }
            return Result{pw->stateHash(), pf->stateHash(), pw->bodyCount()};
        };
        const Result a = run(nullptr, false), b = run(&two, false), c = run(&four, false), d = run(nullptr, true);
        std::printf("fracture3d hash: 0x%016" PRIx64 " 0x%016" PRIx64 ", %d bodies\n", a.world, a.fracture, a.bodies);
        CHECK(a.world == b.world && a.fracture == b.fracture, "2 threads differ from 1");
        CHECK(a.world == c.world && a.fracture == c.fracture, "4 threads differ from 1");
        CHECK(a.world == d.world && a.fracture == d.fracture, "a copy goes on differently");
        const uint64_t golden = 0xa3b03a3725fe4787ULL;
        CHECK((a.world ^ (a.fracture << 1)) == golden, "hash 0x%016" PRIx64 " differs from golden", a.world ^ (a.fracture << 1));
    }
    // 12. Nonsense is refused and does no harm.
    {
        const float nan = std::numeric_limits<float>::quiet_NaN(), inf = std::numeric_limits<float>::infinity();
        World w; w.params.groundPlane = true;
        Fracture f(w);
        BodyDef bd; bd.position = {0, 1, 0};
        const int dead = w.addBox(bd, {0.1f, 0.1f, 0.1f});
        f.makeBreakable(dead, kFractureGlass);
        w.destroyBody(dead);
        for (int b : {-1, -2, 12345678, dead}) {
            CHECK(!f.makeBreakable(b, kFractureGlass) && !f.isBreakable(b) && !f.isStructure(b), "dead body %d accepted", b);
            f.hit(b, 0, {}, {0, 1, 0}, 100); f.breakBonds(b, {}, 1);
            CHECK(f.shatter(b, {}, {0, 1, 0}, 5).empty() && f.bonds(b).empty() && f.load(b) == 0 && f.fade(b) == 1, "dead body %d does something", b);
        }
        PieceInfo pi; PieceMesh pm;
        for (int s : {-1, 77777777}) { CHECK(!f.piece(s, pi) && !f.mesh(s, pm), "a piece out of nothing"); f.setMaterial(s, 1); f.carveVoxels(s, {}, 1); }
        CHECK(!f.makeBreakable(w.addPlane(bd, {0, 1, 0}), kFractureGlass), "a plane cannot break");
        const int b = w.addBox(bd, {0.2f, 0.2f, 0.2f});
        CHECK(!f.makeBreakable(b, -5) && !f.makeBreakable(b, 1000), "unknown material accepted");
        CHECK(f.makeBreakable(b, kFractureStone) && !f.makeBreakable(b, kFractureStone), "twice breakable");
        f.setMaterial(w.shapes(b)[0], 999); f.setMaterial(w.shapes(b)[0], -1);
        f.hit(b, -1, DVec3{Vec3{nan, 0, 0}}, {0, 1, 0}, 1e6f); f.hit(b, -1, {}, {nan, 0, 0}, 1e6f); f.hit(b, -1, {}, {0, 1, 0}, nan); f.hit(b, -1, {}, {0, 1, 0}, inf); f.hit(b, -1, {}, {0, 1, 0}, -4);
        f.blast(DVec3{Vec3{nan, 0, 0}}, 1, 1, 1); f.blast({}, nan, 1, 1); f.blast({}, -1, 1, 1); f.blast({}, 1, inf, 1);
        CHECK(f.shatter(b, DVec3{Vec3{0, nan, 0}}, {0, 1, 0}, 5).empty() && f.shatter(b, {}, {0, 1, 0}, 1).empty() && f.shatter(b, {}, {0, 1, 0}, -7).empty(), "cut by nonsense");
        f.step(nan); f.step(-1); f.step(0);
        w.step(kDt); f.step(kDt);
        CHECK(w.bodyCount() == 2 && f.stats().cells == 0, "nonsense broke something: %d bodies", w.bodyCount());
        FractureMaterial bad; bad.toughness = nan;
        CHECK(f.addMaterial(bad) == -1, "material without toughness accepted");
        CHECK(f.addMaterial(FractureMaterial{}) == kFractureBuiltinCount, "own material refused");
        CHECK(f.addStructure(bd, {}, BreakableDef{}) == -1 && f.addBrickWall(bd, nan, 1, {1, 1, 1}, f.brickWork()) == -1 && f.addBrickWall(bd, 1, 1, {0, 1, 1}, f.brickWork()) == -1 && f.addBrickWall(bd, 1e9f, 1, {1, 1, 1}, f.brickWork()) == -1, "nonsense structure accepted");
        PieceDef flat; flat.half = {1, 0, 1};
        CHECK(f.addStructure(bd, {flat}, BreakableDef{}) == -1 && w.bodyCount() == 2, "a flat piece was accepted or left a body behind");
        // hits in odd places and directions: points far outside, no direction
        CHECK(f.shatter(b, DVec3{Vec3{50, 80, -3}}, {}, 6).size() > 1, "a cut around a far point failed");
        f.shatter(w.bodies().back(), {}, {}, 1000000);
        for (int i = 0; i < 30; ++i) { w.step(kDt); f.step(kDt); }
        CHECK(std::isfinite(w.kineticEnergy()), "energy is not a number");
        PropertyRegistry reg;
        f.registerProperties(reg, "fracture.");
        CHECK(reg.all().size() >= 15 && f.memoryBytes() > 1000, "%zu settings, %zu bytes", reg.all().size(), f.memoryBytes());
    }
    return finish("fracture3d");
}
