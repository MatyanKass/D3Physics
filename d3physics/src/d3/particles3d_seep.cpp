// D3 Physics 3D: water under bodies that lie on something.
//
// A gap thinner than a particle stays empty in the simulation, in reality water creeps in: its pressure there is that
// of the water around the edge (without flow it only changes with the height). So the underside of a body is sampled,
// and where the gap is too thin for particles it gets the pressure of the rim: for each of eight directions the mean
// of the particles that touch the body low down, corrected for their height; zero where the side is dry. In between:
// weights 1 / distance^2. Where the underside is round, particles at the side push on a part of it already: that
// area is taken off. That makes the push of the surrounding water complete, and a light body floats up.
#include <algorithm>
#include <cmath>

#include "particles3d_impl.h"
#include "world_impl.h"

namespace d3::phys::dim3 {

namespace {
constexpr int kSides = 8, kGrid = kSeepGrid;  // directions around the body
constexpr float kClosed = 0.75f, kOpen = 1.25f;  // spacings: up to here no particle fits; from here on they do the work
}

void ParticleMatter::Data::seep(World::Data& wd, float dt) {
    seeps.clear();
    const float g = length(params->gravity);
    if (!(g > 0) || partners.empty() || !(lastDt > 0)) return;
    const Vec3 up = params->gravity * (-1 / g);
    const Vec3 side = normalize(cross(up, std::fabs(up.x) < 0.7f ? Vec3{1, 0, 0} : Vec3{0, 0, 1})), front = cross(up, side);
    const float s = desc.spacing, thin = kOpen * s;
    const WorldParams& wp = *wd.params;
    bool any = false;
    for (Partner& q : partners) {
        q.lift = q.liftSpin = {};
        q.covered = q.footprint = q.carried = 0;
        std::fill(std::begin(q.closed), std::end(q.closed), 0.0f);
        q.samples = int32_t(seeps.size());
        const Body& body = wd.bodies[size_t(q.slot)];
        const Vec3 centre = between(desc.origin, body.x);
        // the footprint, across `up`
        float lo[3] = {1e30f, 1e30f, 1e30f}, hi[3] = {-1e30f, -1e30f, -1e30f};
        Aabb box;
        for (int si = body.shape; si >= 0; si = wd.shapes[size_t(si)].next) {
            const Shape& shape = wd.shapes[size_t(si)];
            if (shape.sensor || shape.c.type > ShapeType::Hull) continue;
            const Aabb b = boxOf(shape.c, moved(body.x, shape.centred ? Vec3{} : rotate(body.q, shape.local.p)), shape.centred ? body.q : body.q * shape.local.q);
            box.lo = vmin(box.lo, b.lo); box.hi = vmax(box.hi, b.hi);
        }
        if (!(box.lo.x <= box.hi.x)) continue;
        const Vec3 corner = toVec3(desc.origin);
        for (int k = 0; k < 8; ++k) {
            const Vec3 v = Vec3{k & 1 ? box.hi.x : box.lo.x, k & 2 ? box.hi.y : box.lo.y, k & 4 ? box.hi.z : box.lo.z} - corner - centre;
            const float c[3] = {dot(v, side), dot(v, front), dot(v, up)};
            for (int a = 0; a < 3; ++a) { lo[a] = minf(lo[a], c[a]); hi[a] = maxf(hi[a], c[a]); }
        }
        // is there anything below?
        const Vec3 more{thin, thin, thin};
        below.clear();
        auto take = [&](int si) {
            const Shape& t = wd.shapes[size_t(si)];
            if (t.body != q.slot && !t.sensor && si != wd.groundShape && (t.filter.category & params->mask)) below.push_back(si);
        };
        wd.moving.query({box.lo - more, box.hi + more}, take);
        wd.still.query({box.lo - more, box.hi + more}, take);
        for (int si : wd.planes) take(si);
        const bool floor = wp.groundPlane && double(box.lo.y - thin) < double(wp.groundHeight);
        if (below.empty() && !floor) continue;
        std::sort(below.begin(), below.end());
        const float du = (hi[0] - lo[0]) / kGrid, dv = (hi[1] - lo[1]) / kGrid, high = hi[2] - lo[2];
        for (int j = 0; j < kGrid; ++j) for (int i = 0; i < kGrid; ++i) {
            const Vec3 at = side * (lo[0] + (float(i) + 0.5f) * du) + front * (lo[1] + (float(j) + 0.5f) * dv) + up * (lo[2] - 0.5f * s);
            // up to the underside
            const Vec3 way = up * (high + s);
            RayCastOut hit;
            float most = 1;
            for (int si = body.shape; si >= 0; si = wd.shapes[size_t(si)].next) {
                RayCastOut r;
                const Shape& shape = wd.shapes[size_t(si)];
                if (!shape.sensor && rayShape(shape, body, moved(body.x, at), way, most, r) && r.fraction < most) { most = r.fraction; hit = r; }
            }
            if (!(most < 1)) continue;
            q.footprint += du * dv;
            // down to what is below
            const Vec3 from = at + way * most;
            const DVec3 start = moved(body.x, from);
            float gap = thin;
            int32_t under = -1;
            if (floor && up.y > 0.1f) gap = minf(gap, maxf(0, float(start.y - double(wp.groundHeight)) / up.y));
            for (int si : below) {
                RayCastOut r;
                const Shape& shape = wd.shapes[size_t(si)];
                // from a little inside: they may overlap by the slop of the contacts
                const float in = 0.25f * s, reach = thin + in;
                if (rayShape(shape, wd.bodies[size_t(shape.body)], moved(start, up * in), up * -reach, 1, r) && maxf(0, r.fraction * reach - in) < gap) { gap = maxf(0, r.fraction * reach - in); under = shape.body; }
            }
            if (gap >= thin) continue;
            const float share = minf(1, (thin - gap) / ((kOpen - kClosed) * s));
            q.closed[j * kGrid + i] = share;
            seeps.push_back({from, du * dv * share, 0, under});
        }
        q.sampleEnd = int32_t(seeps.size());
        q.low = lo[2];
        for (int k = 0; k < kSides; ++k) q.rim[k] = {};
        q.half[0] = 0.5f * (hi[0] - lo[0]); q.half[1] = 0.5f * (hi[1] - lo[1]);
        q.middle[0] = 0.5f * (hi[0] + lo[0]); q.middle[1] = 0.5f * (hi[1] + lo[1]);
        any = any || q.sampleEnd > q.samples;
    }
    if (!any) return;
    // the water at the rims
    const float unit = kRef / (lastDt * lastDt);
    const float volume = desc.spacing * desc.spacing * desc.spacing;
    for (int i = 0; i < n; ++i) {
        const size_t p = size_t(i);
        for (int k = 0; k < touchCount[p]; ++k) {
            const Touch& t = touches[size_t(touchFirst[p] + k)];
            if (t.body < 0) continue;
            Partner& q = partners[size_t(partnerOf[size_t(t.body)])];
            const Matter& m = matters[mat[p]];
            if (q.sampleEnd <= q.samples || m.solid() || m.stiffness > 0) continue;
            const Vec3 r = Vec3{x[p], y[p], z[p]} - between(desc.origin, wd.bodies[size_t(q.slot)].x);
            const float above = dot(r, up) - q.low;
            const float lifts = -dot(t.press, up) * mirror * volume / bears[p];  // m^2, push / pressure
            if (lifts > 0) {
                q.carried += lifts;
                const Vec3 foot = r - t.n * t.gap;
                const float u = (dot(foot, side) - q.middle[0] + q.half[0]) * (0.5f * kGrid) / maxf(q.half[0], 1e-6f), v = (dot(foot, front) - q.middle[1] + q.half[1]) * (0.5f * kGrid) / maxf(q.half[1], 1e-6f);
                if (u >= 0 && v >= 0 && u < float(kGrid) && v < float(kGrid)) q.covered += lifts * q.closed[int(v) * kGrid + int(u)];
            }
            const float a = dot(r, side) - q.middle[0], b = dot(r, front) - q.middle[1];
            if (above > 2 * s || above < -s) continue;
            // which of the eight directions, on the footprint stretched to a square
            const float c = a * q.half[1], d = b * q.half[0], big = maxf(std::fabs(c), std::fabs(d)), small = minf(std::fabs(c), std::fabs(d));
            int sector;
            if (small > 0.41421356f * big) sector = c > 0 ? (d > 0 ? 1 : 7) : (d > 0 ? 3 : 5);
            else sector = std::fabs(c) > std::fabs(d) ? (c > 0 ? 0 : 4) : (d > 0 ? 2 : 6);
            Partner::Rim& rim = q.rim[sector];
            rim.pressure += lam[p] * bears[p] * unit + m.density * g * above;  // at the height of the underside
            rim.count += 1;
            rim.weight += m.density * g;
        }
    }
    static constexpr float kAcross[kSides] = {1, 1, 0, -1, -1, -1, 0, 1}, kAlong[kSides] = {0, 1, 1, 1, 0, -1, -1, -1};
    for (Partner& q : partners) {
        if (q.sampleEnd <= q.samples) continue;
        const Body& body = wd.bodies[size_t(q.slot)];
        float weightOf[kSides];
        float heavy = 0, wet = 0;  // how the pressure grows with depth, Pa/m
        for (int k = 0; k < kSides; ++k) {
            Partner::Rim& rim = q.rim[k];
            weightOf[k] = 1;
            if (rim.count > 0) { heavy += rim.weight; wet += rim.count; rim.pressure /= rim.count; continue; }
            // Nobody there: dry, or a wall stands close and this side does not count.
            const Vec3 at = side * (q.middle[0] + kAcross[k] * q.half[0]) + front * (q.middle[1] + kAlong[k] * q.half[1]) + up * (q.low + 0.5f * s);
            const Vec3 out = normalize(side * kAcross[k] + front * kAlong[k]) * thin;
            Aabb box;
            const Vec3 a = toVec3(moved(body.x, at));
            box.lo = vmin(a, a + out); box.hi = vmax(a, a + out);
            auto look = [&](int si) {
                const Shape& t = wd.shapes[size_t(si)];
                RayCastOut r;
                if (t.body != q.slot && !t.sensor && si != wd.groundShape && rayShape(t, wd.bodies[size_t(t.body)], moved(body.x, at), out, 1, r)) weightOf[k] = 0;
            };
            wd.still.query(box, look);
            wd.moving.query(box, look);
        }
        if (wet > 0) heavy /= wet;
        float area = 0;
        for (int e = q.samples; e < q.sampleEnd; ++e) area += seeps[size_t(e)].area;
        const float missing = minf(area - q.covered, q.footprint - q.carried), left = area > 0 ? maxf(0, missing / area) : 0;
        const float soft = 0.01f * (q.half[0] * q.half[0] + q.half[1] * q.half[1]);
        for (int e = q.samples; e < q.sampleEnd; ++e) {
            Seep& one = seeps[size_t(e)];
            const float a = dot(one.at, side) - q.middle[0], b = dot(one.at, front) - q.middle[1];
            float sum = 0, weight = 0;
            for (int k = 0; k < kSides; ++k) {
                const float da = a - kAcross[k] * q.half[0], db = b - kAlong[k] * q.half[1], f = weightOf[k] / (da * da + db * db + soft);
                sum += f * q.rim[k].pressure; weight += f;
            }
            if (!(weight > 0)) { one.push = 0; continue; }
            one.push = maxf(0, sum / weight - (dot(one.at, up) - q.low) * heavy) * one.area * left * dt;
            q.lift += up * one.push;
            q.liftSpin += cross(one.at, up * one.push);
        }
        // The pressure of single particles jitters: take its mean over about 50 ms.
        const float sumNow = dot(q.lift, up);
        const int32_t old = heldOf[size_t(q.slot)];
        if (old >= 0) {
            const Held& last = held[size_t(old)];
            const float now = minf(1, 20 * dt);
            q.lift = last.lift * dt + (q.lift - last.lift * dt) * now;
            q.liftSpin = last.liftSpin * dt + (q.liftSpin - last.liftSpin * dt) * now;
            const float scale = sumNow > 0 ? dot(q.lift, up) / sumNow : 0;
            for (int e = q.samples; e < q.sampleEnd; ++e) seeps[size_t(e)].push *= scale;  // for what lies below
        }
    }
}

// What pushes the body up pushes down on what it lies on.
void ParticleMatter::Data::pressDown(World::Data& wd) {
    const Vec3 up = params->gravity * (-1 / length(params->gravity));
    for (const Partner& q : partners) for (int e = q.samples; e < q.sampleEnd; ++e) {
        const Seep& one = seeps[size_t(e)];
        if (one.under < 0 || !(one.push > 0)) continue;
        Body& body = wd.bodies[size_t(one.under)];
        if (body.type != BodyType::Dynamic || body.awake < 0) continue;
        const Vec3 impulse = up * -one.push, arm = between(body.x, moved(wd.bodies[size_t(q.slot)].x, one.at));
        const Vec3 dv = impulse * body.invMass, dw = mul(turnedDiagonal(body.R, body.invI), cross(arm, impulse));
        body.v += unlocked(dv, body.lockLinear); body.w += unlocked(dw, body.lockAngular);
    }
}

}  // namespace d3::phys::dim3
