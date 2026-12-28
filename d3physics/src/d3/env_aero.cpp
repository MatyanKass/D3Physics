// D3 Physics 3D: the force of moving air on bodies, from their shape.
//
// Every convex part takes the air at its own place, so a turning body meets other air at each end; the forces are
// quasi-steady (no memory of eddies). What is used, and from where:
// * Flat plates. Normal force while the flow holds on: CN = a sin(A) cos(A) + pi sin^2(A), a = 2 pi AR / (2 + sqrt(AR^2 + 4))
//   (Helmbold's lift slope and the lift of the side vortices, the form measured by Torres and Mueller for AR 0.5..2). After
//   the stall CN = C90 (0.6 + 0.4 sin A), C90 = 1.07 + 0.021 (AR + 1/AR); the lesser of both counts. C90 and the plateau: X. Ortiz,
//   D. Rival, D. Wood, "Forces and Moments on Flat Plates of Small Aspect Ratio", Energies 8 (2015) 2438, eq. 6 and fig. 4c,
//   https://doi.org/10.3390/en8042438. The peak of 1.2..1.3 at 35..45 deg of plates with AR near 1 is left out.
//   It acts a quarter chord ahead of the middle at small angles and in the middle broadside, 1 - sin A between: by eye
//   through the points of Holmes et al. in fig. 7 there (0.30, 0.15, 0.08, 0.06, 0 chords at 0, 25, 40, 60, 90 deg). The air is taken
//   as far behind the middle (thin wing theory: the 3/4 chord point). Air that moves along with a plate counts as mass.
// * A plate that turns keeps turning: moment 0.12 (1 - r) r, lift 0.4 r, r = (w c / U) / 0.64. J. D. Iversen's and Tachikawa's
//   autorotation as put by C. J. Baker, "The debris flight equations", J. Wind Eng. Ind. Aerodyn. 95 (2007) 329; numbers from eq. 5
//   of Engineering Structures 35 (2012) 178, https://ir.library.oregonstate.edu/downloads/k930c0062. This makes sheets tumble.
// * Blunt boxes and hulls: each side pushes with Cd sin A of its silhouette. A cube has then 1.05 on a side and 0.74 of its
//   outline on an edge; Hoerner, Fluid-Dynamic Drag (1965), gives 1.05 and 0.80. Round sides 0.65 (short cylinders).
// * Balls: F. A. Morrison's curve through the drag crisis (Re 2e5..4e5, smooth ball),
//   https://galileoandeinstein.phys.virginia.edu/more_stuff/Applets/Projectile/DataCorrelationForSphereDrag2013.pdf. Spin: CL = 1.5 S, over S = 0.1 0.09 + 0.6 S (A. Nathan,
//   https://arxiv.org/abs/physics/0605041; baseballs, S = r w / v up to about 0.5), held from S = 0.85 on. Spin fades with
//   CM = 0.011 S (https://baseball.physics.illinois.edu/spindown-rev1.pdf). No reversed push of smooth balls in the crisis.
// * Parts do not shade each other, and a body has no wake for itself.
#include <algorithm>
#include <cmath>

#include "d3/core/detmath.h"
#include "env_grid.h"
#include "world_impl.h"

namespace d3::phys::dim3 {

namespace {
constexpr float kPiA = 3.14159265358979f;
constexpr float kViscosity = 1.81e-5f;   // Pa s, air at 20 C

float ballDrag(float re) {
    if (re < 100) return 24 / maxf(re, 0.01f) + 6 / (1 + std::sqrt(re)) + 0.4f;   // White, Viscous Fluid Flow (above Re 100 it is up to 25 % high)
    constexpr float at[17] = {100, 200, 400, 1e3f, 3e3f, 1e4f, 4e4f, 1e5f, 2e5f, 2.25e5f, 2.5e5f, 2.75e5f, 3e5f, 3.5e5f, 4e5f, 6e5f, 1e6f};
    constexpr float cd[17] = {1.185f, 0.768f, 0.605f, 0.484f, 0.417f, 0.394f, 0.402f, 0.425f, 0.412f, 0.368f, 0.300f, 0.227f, 0.168f, 0.106f, 0.087f, 0.098f, 0.141f};
    for (int i = 1; i < 17; ++i) if (re < at[i]) return cd[i - 1] + (cd[i] - cd[i - 1]) * (re - at[i - 1]) / (at[i] - at[i - 1]);
    return minf(0.141f + 0.05f * (re - 1e6f) / 4e6f, 0.19f);
}
float helmbold(float ar) { return 2 * kPiA * ar / (2 + std::sqrt(ar * ar + 4)); }
float plateNormal(float s, float ar, float c90) { return minf((helmbold(ar) * std::sqrt(maxf(0, 1 - s * s)) + kPiA * s) * s, c90 * (0.6f + 0.4f * s)); }

// h: the step the force will act for. Every push is that of the end of the step (implicit): with stiffness k it is
// k (u - h g) / (1 + h k / m), g the pull of gravity while nothing carries the body. So none turns the motion round, and what falls steadily
// falls at the right speed.
void onFaces(const Vec3 half, const Vec3 shadow, const Vec3 flat, Vec3 u, Vec3 w, float rho, float h, float invMass, float invI, Vec3 up, float pull, bool lying, Vec3& f, Vec3& t) {
    const float e[3] = {half.x, half.y, half.z}, S[3] = {shadow.x, shadow.y, shadow.z}, fl[3] = {flat.x, flat.y, flat.z}, a[3] = {u.x, u.y, u.z}, o[3] = {w.x, w.y, w.z}, g[3] = {up.x, up.y, up.z};
    float force[3] = {0, 0, 0}, torque[3] = {0, 0, 0};
    for (int i = 0; i < 3; ++i) {
        const int j = (i + 1) % 3, k = (i + 2) % 3;
        const float blunt = 0.65f + 0.4f * clampf(1.5f * fl[i] - 0.5f, 0.0f, 1.0f), little = minf(e[j], e[k]), much = maxf(e[j], e[k]);
        const float thin = clampf(1.25f - 2.5f * e[i] / little, 0.0f, 1.0f) * fl[i];   // a plate up to a tenth of its width, a block from a half on
        const float ut = std::sqrt(a[j] * a[j] + a[k] * a[k]);
        float un = a[i], rj = 0, rk = 0, tj = 0, tk = 0, loose = 1;
        if (thin > 0 && ut > 1e-4f) {
            tj = a[j] / ut; tk = a[k] / ut;
            const float s0 = std::fabs(un) / std::sqrt(un * un + ut * ut), lead = 0.5f * thin * (1 - s0);
            loose = 1 - (1 - s0) * (1 - s0);   // the drive of turning is of the torn flow
            rj = -lead * e[j] * tj; rk = -lead * e[k] * tk;   // towards the edge that meets the air
            un += o[j] * rk - o[k] * rj;                      // the air at the point as far behind the middle
        }
        const float all2 = un * un + ut * ut;
        if (all2 > 1e-8f) {
            const float s = std::fabs(un) / std::sqrt(all2), q = 0.5f * rho * all2 * S[i];
            float cn = blunt * s;
            if (thin > 0) {
                const float span = 2 * (e[j] * std::fabs(tk) + e[k] * std::fabs(tj)), ar = ut > 1e-4f ? clampf(span * span / S[i], 0.05f, 20.0f) : 1.0f, side = minf(much / little, 20.0f);
                cn += (plateNormal(s, ar, 1.07f + 0.021f * (side + 1 / side)) - cn) * thin;
            }
            float push = un < 0 ? -q * cn : q * cn;
            // stiffness against moving and turning, both of the point where it acts
            const float r2 = rj * rj + rk * rk, stiff = std::fabs(un) > 1e-6f ? q * cn / std::fabs(un) * (invMass + r2 * invI) : 0;
            if (std::fabs(un) > 1e-6f) push *= maxf(0, 1 + h * pull * g[i] / un);
            push /= 1 + h * stiff;
            // A sheet that lies on something: the air under its front edge is stopped, the air above runs fast. Sheets lift
            // off at 1/2 rho v^2 C = m g / area (Wills, Lee, Wyatt 1998, quoted in https://www.jdhconsult.com/index_htm_files/APCWE5%20The%20mechanics%20of%20flying%20debris%20and%20test%20criteria.pdf);
            // C is not given there. 0.6 at the front edge is ours, not measured.
            if (lying && thin > 0 && std::fabs(g[i]) > 0.9f && s < 0.3f) {
                const float lift = 0.6f * thin * 0.5f * rho * ut * ut * S[i] * (g[i] > 0 ? 1.0f : -1.0f), pj = -0.5f * e[j] * tj, pk = -0.5f * e[k] * tk;
                force[i] += lift; torque[j] += pk * lift; torque[k] -= pj * lift;
            }
            force[i] += push;
            torque[j] += rk * push; torque[k] -= rj * push;
            const float skin = 0.5f * rho * ut * S[i] * 0.015f * thin;   // both sides; Torres and Mueller: 0.015
            force[j] += skin * a[j]; force[k] += skin * a[k];
        }
        // Turning alone: each strip of the face meets the air at its own speed, 1/2 rho C |u + w r| (u + w r).
        const float c = 0.5f * rho * blunt * (1 - thin), an = std::fabs(a[i]);
        const float Lk = 2 * e[k], Lj = 2 * e[j], dj = c * S[i] * Lk * Lk * (an / 6 + std::fabs(o[j]) * Lk / 32), dk = c * S[i] * Lj * Lj * (an / 6 + std::fabs(o[k]) * Lj / 32);
        torque[j] -= o[j] * dj / (1 + h * dj * invI);
        torque[k] -= o[k] * dk / (1 + h * dk * invI);
        if (!(thin > 0)) continue;
        // A plate: the drive and the brake of autorotation instead, about each edge.
        for (int m : {j, k}) {
            const int l = m == j ? k : j;   // the chord
            const float L = 2 * e[l], U = std::sqrt(a[i] * a[i] + a[l] * a[l]), wc = std::fabs(o[m]) * L / 0.64f, base = 0.5f * rho * S[i] * thin;
            const float brake = base * L * L / 0.64f * 0.12f * wc;
            torque[m] += o[m] * (base * L * L / 0.64f * 0.12f * U * loose - brake / (1 + h * brake * invI));
            // across the air and the axis: u x w
            const float lift = base * 0.4f * L / 0.64f * loose * (wc > U ? U / wc : 1.0f) * o[m], sign = l == (m + 1) % 3 ? 1.0f : -1.0f;
            force[i] += lift * sign * -a[l];
            force[l] += lift * sign * a[i];
        }
    }
    f = {force[0], force[1], force[2]};
    t = {torque[0], torque[1], torque[2]};
}
}  // namespace

// The body is carried through the step in up to eight parts of its own, with the air and gravity alone: a leaf turns too fast
// for one step. The world gets the mean.
void Environment::Data::airOnShapes(const World& world, const Body& b, Vec3 air, float rho, float dt, Vec3& F, Vec3& T) const {
    const World::Data& d = world.data();
    F = T = {};
    const float cd = clampf(use.bodyDrag, 0, 100);
    rho *= cd;
    if (!(rho > 0) || b.shape < 0 || !(b.invMass > 0)) return;
    const Vec3 g = world.params.gravity * b.gravityScale;
    const float gg = length(g), invI = maxf(b.invI.x, maxf(b.invI.y, b.invI.z));
    const bool touching = b.contactCount > 0;
    const Vec3 down = gg > 0 ? g * (1 / gg) : Vec3{};

    // how stiff: the quarter-chord force of a plate of its size
    const Vec3 first = air - b.v;
    const float size = b.outer, fast = 0.5f * rho * lengthSq(first) * 3 * size * size * 0.25f * size * invI, turn = length(b.w);
    const int n = std::clamp(int(std::ceil(dt * maxf(2 * std::sqrt(fast), 3 * turn))), 1, 8);
    const float h = dt / float(n);
    const Vec3 fall = touching ? Vec3{} : g * h;

    // A single thin box or hull carries air along (added mass). Not on the ground: a contact would feel a lighter sheet.
    const Shape& one = d.shapes[size_t(b.shape)];
    int across = -1;
    float airMass = 0, airTurn[3] = {0, 0, 0};
    if (one.next < 0 && !touching && (one.c.type == ShapeType::Box || one.c.type == ShapeType::Hull)) {
        const Vec3 half = one.c.type == ShapeType::Box ? one.c.half : (one.hull->bounds.hi - one.hull->bounds.lo) * 0.5f;
        const float e[3] = {half.x, half.y, half.z};
        across = e[0] <= e[1] && e[0] <= e[2] ? 0 : e[1] <= e[2] ? 1 : 2;
        const int j = (across + 1) % 3, k = (across + 2) % 3;
        const float little = 2 * minf(e[j], e[k]), much = 2 * maxf(e[j], e[k]);
        if (e[across] > 0.05f * little) across = -1;
        else {
            const float ar = much / little, whole = ar / (ar + 0.7f);   // of the endless plate; DNV-RP-H103 has 0.58 at 1, 0.76 at 2, 0.83 at 3
            airMass = kPiA / 4 * rho * little * little * much * whole;
            for (int i : {j, k}) { const float c = i == j ? 2 * e[k] : 2 * e[j], l = i == j ? 2 * e[j] : 2 * e[k]; airTurn[i] = kPiA / 128 * rho * c * c * c * c * l * (l / (l + 0.7f * c)); }
        }
    }

    Vec3 v = b.v, w = b.w;
    Quat q = b.q;
    for (int step = 0; step < n; ++step) {
        Vec3 f, t;
        for (int i = b.shape; i >= 0; i = d.shapes[size_t(i)].next) {
            const Shape& s = d.shapes[size_t(i)];
            if (s.sensor || s.c.type > ShapeType::Hull) continue;
            const Quat turnTo = s.centred ? q : q * s.local.q;
            Vec3 arm = s.centred ? Vec3{} : rotate(q, s.local.p);
            Vec3 lf, lt;
            if (s.c.type == ShapeType::Sphere) {
                const Vec3 u = air - (v + cross(w, arm));
                const float r = s.c.radius, U2 = lengthSq(u);
                if (!(U2 > 1e-10f)) continue;
                const float U = std::sqrt(U2), area = kPiA * r * r, k = 0.5f * rho * area * U * ballDrag(rho / cd * U * 2 * r / kViscosity);
                Vec3 push = (u - fall) * (k / (1 + h * k * b.invMass));
                const Vec3 lift = cross(u, w);   // = w x (its way through the air)
                const float across2 = lengthSq(lift);
                if (across2 > 1e-10f) {
                    const float side = std::sqrt(across2), S = r * side / U2, cl = S < 0.1f ? 1.5f * S : minf(0.09f + 0.6f * S, 0.6f);
                    push += lift * (0.5f * rho * area * U2 * cl / side);
                }
                const float fade = 0.5f * rho * area * r * r * U * 0.011f;
                f += push;
                t += cross(arm, push) - w * (fade / (1 + h * fade * invI));
                continue;
            }
            if (s.c.type == ShapeType::Capsule) {
                const Vec3 axis = rotate(turnTo, {0, 1, 0}), u = air - (v + cross(w, arm));
                const float r = s.c.radius, L = 2 * s.c.half.y, ua = dot(u, axis);
                const Vec3 side = u - axis * ua;
                const float us = length(side), ks = 0.5f * rho * us * 0.7f * (2 * r * L + kPiA * r * r), ka = 0.5f * rho * std::fabs(ua) * 0.3f * kPiA * r * r;
                const float fa = dot(fall, axis);
                const Vec3 push = (side - (fall - axis * fa)) * (ks / (1 + h * ks * b.invMass)) + axis * ((ua - fa) * ka / (1 + h * ka * b.invMass)), over = w - axis * dot(w, axis);
                const float all = L + 2 * r, damp = 0.5f * rho * 0.7f * 2 * r * all * all * all * (us / 6 + length(over) * all / 32);
                f += push;
                t += cross(arm, push) - over * (damp / (1 + h * damp * invI));
                continue;
            }
            Vec3 half = s.c.half, shadow, flat{1, 1, 1};
            if (s.c.type == ShapeType::Hull) {
                const Hull& c = *s.hull;
                half = (c.bounds.hi - c.bounds.lo) * 0.5f;
                shadow = c.shadow; flat = c.flat;
                arm += rotate(turnTo, c.skin);
                if (!(shadow.x > 0)) { shadow = Vec3{half.y * half.z, half.x * half.z, half.x * half.y} * 3.14f; flat = {}; }   // a hull made by hand
            } else shadow = Vec3{half.y * half.z, half.x * half.z, half.x * half.y} * 4;
            if (!(half.x > 0 && half.y > 0 && half.z > 0)) continue;
            const Vec3 u = air - (v + cross(w, arm));
            onFaces(half, shadow, flat, invRotate(turnTo, u), invRotate(turnTo, w), rho, h, b.invMass, invI, invRotate(turnTo, down) * -1.0f, touching ? 0.0f : gg, touching, lf, lt);
            lf = rotate(turnTo, lf);
            f += lf;
            t += rotate(turnTo, lt) + cross(arm, lf);
        }
        // Still air can only take energy. The point where a force acts is not quite where its air was taken.
        const Vec3 way = v - air;
        const float gain = dot(f, way) + dot(t, w), way2 = lengthSq(way);
        if (gain > 0 && !touching) {
            if (way2 > 1e-6f) f -= way * (gain / way2);
            else t = {};
        }
        if (across >= 0) {
            const Quat turnTo = one.centred ? q : q * one.local.q;
            const Vec3 e[3] = {rotate(turnTo, {1, 0, 0}), rotate(turnTo, {0, 1, 0}), rotate(turnTo, {0, 0, 1})};
            const Vec3 nn = e[across];
            const float fn = dot(f, nn), weight = b.mass * dot(g, nn), share = b.mass / (b.mass + airMass);
            f += nn * ((fn + weight) * share - weight - fn);
            for (int i = 0; i < 3; ++i) {
                if (!(airTurn[i] > 0)) continue;
                const Vec3 own = invRotate(q, e[i]);   // moment of inertia about this edge
                const float I = 1 / maxf(1e-12f, own.x * own.x * b.invI.x + own.y * own.y * b.invI.y + own.z * own.z * b.invI.z), part = dot(t, e[i]);
                t += e[i] * (part * (I / (I + airTurn[i]) - 1));
            }
        }
        F += f; T += t;
        if (step + 1 == n) break;
        v += (f * b.invMass + (touching ? Vec3{} : g)) * h;
        const Vec3 tl = invRotate(q, t);
        w += rotate(q, Vec3{tl.x * b.invI.x, tl.y * b.invI.y, tl.z * b.invI.z}) * h;
        q = turned(q, w * h);
    }
    F = F * (1 / float(n));
    T = T * (1 / float(n));
}

// ---------------------------------------------------------------- wings and chutes

// Lift and drag of a wing: thin wing theory with Helmbold's slope, induced drag CL^2 / (pi e AR) (L. Prandtl; both in any textbook, e.g.
// J. D. Anderson, Fundamentals of Aerodynamics, ch. 5), after the stall the flat plate above over 8 degrees. Canopies: T. W. Knacke,
// Parachute Recovery Systems Design Manual (1992), drag 0.75..0.80 on the flat area and about 8 diameters to fill.
void Environment::Data::aeroParts(World& world, float dt) {
    World::Data& d = world.data();
    if (!use.pushBodies) return;
    for (AeroPart& a : aero) {
        if (!a.kind) continue;
        a.force = {};
        const int id = a.kind == 1 ? a.wing.body : a.chute.body;
        if (!d.valid(id)) { a.kind = 0; continue; }
        Body& b = d.bodies[size_t(slotOf(id))];
        if (b.awake < 0 || !(b.invMass > 0)) continue;
        const Quat frame = userRotation(b);
        const Vec3 arm = rotate(frame, a.kind == 1 ? a.wing.position : a.chute.position) - rotate(b.q, b.center);
        const DVec3 at = moved(b.x, arm);
        int cell = 0;
        const Vec3 air = findAir(at, cell) >= 0 ? sample(at).velocity : freeWind(at, id, nullptr, size_t(slotOf(id)) < bodyWind.size() && bodyWind[size_t(slotOf(id))].body == id ? bodyWind[size_t(slotOf(id))].shelter : 1.0f), u = air - (b.v + cross(b.w, arm));
        const float U2 = lengthSq(u);
        if (!(U2 > 1e-6f) || !std::isfinite(U2)) continue;
        const float U = std::sqrt(U2), half = 0.5f * ambientRho;
        // how easily the point gives way
        const float loose = maxf(b.invI.x, maxf(b.invI.y, b.invI.z));
        const Vec3 fall = b.contactCount > 0 ? Vec3{} : world.params.gravity * (b.gravityScale * dt);
        Vec3 push;
        if (a.kind == 2) {
            const float D = a.chute.diameter;
            a.open = minf(1, a.open + U * dt / (maxf(a.chute.fill, 0.01f) * D));
            const float k = half * U * a.chute.drag * kPiA / 4 * D * D * a.open;
            push = (u - fall) * (k / (1 + dt * k * (b.invMass + loose * lengthSq(cross(arm, u)) / U2)));
        } else {
            const WingDef& m = a.wing;
            const Vec3 nose = rotate(frame, m.forward), top = rotate(frame, m.up);
            const float un = dot(u, top), uf = -dot(u, nose), p2 = un * un + uf * uf;   // the air along the span does nothing
            if (!(p2 > 1e-6f)) continue;
            const float p = std::sqrt(p2), area = m.span * m.chord, ar = m.span / m.chord, slope = helmbold(ar);
            const float angle = det::atan2(un, uf), over = angle - m.zeroLift, stall = m.maxLift / slope;
            const float held = clampf(1 - (std::fabs(over) - stall) / 0.14f, 0.0f, 1.0f);
            const float cl0 = clampf(slope * over, -m.maxLift, m.maxLift), s = std::fabs(un) / p, cn = plateNormal(s, ar, 1.07f + 0.021f * (ar + 1 / ar));
            const Vec3 back = (top * un - nose * uf) * (1 / p), lift = (top * uf + nose * un) * (1 / p);   // along the air, across it
            const float cl = held * cl0 + (1 - held) * cn * (un < 0 ? -1.0f : 1.0f) * uf / p, cdw = m.dragZero + held * cl0 * cl0 / (kPiA * m.efficiency * ar) + (1 - held) * cn * s;
            const float q = half * p2 * area, stiff = half * p * area * (slope + cdw) * (b.invMass + loose * lengthSq(cross(arm, top)));
            push = (lift * cl + back * cdw) * (q / (1 + dt * stiff));
        }
        if (!finite(push)) continue;
        a.force = push;
        b.force += push;
        b.torque += cross(arm, push);
    }
}

int Environment::addWing(const WingDef& w) {
    const Vec3 f = normalize(w.forward), u = w.up - f * dot(w.up, f);
    if (!finite(w.position) || !(lengthSq(f) > 0.5f) || !(lengthSq(u) > 1e-6f) || !(w.span > 0) || !(w.chord > 0) || !std::isfinite(w.span) || !std::isfinite(w.chord)) return -1;
    if (!std::isfinite(w.zeroLift) || !(w.maxLift >= 0 && w.maxLift < 10) || !(w.dragZero >= 0 && w.dragZero < 10) || !(w.efficiency > 0 && w.efficiency < 10)) return -1;
    AeroPart p;
    p.wing = w; p.wing.forward = f; p.wing.up = normalize(u);
    p.kind = 1;
    d_->aero.push_back(p);
    return int(d_->aero.size()) - 1;
}
void Environment::setWing(int id, float zeroLift) {
    if (id >= 0 && size_t(id) < d_->aero.size() && std::isfinite(zeroLift)) d_->aero[size_t(id)].wing.zeroLift = zeroLift;
}
int Environment::addChute(const ChuteDef& c) {
    if (!finite(c.position) || !(c.diameter > 0 && c.diameter < 1000) || !(c.drag >= 0 && c.drag < 10) || !std::isfinite(c.fill)) return -1;
    AeroPart p;
    p.chute = c; p.kind = 2;
    d_->aero.push_back(p);
    return int(d_->aero.size()) - 1;
}
void Environment::removeAero(int id) { if (id >= 0 && size_t(id) < d_->aero.size()) d_->aero[size_t(id)] = {}; }
Vec3 Environment::aeroForce(int id) const { return id >= 0 && size_t(id) < d_->aero.size() ? d_->aero[size_t(id)].force : Vec3{}; }

}  // namespace d3::phys::dim3
