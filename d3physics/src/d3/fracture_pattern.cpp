// Where cracks run: seeds of the Voronoi cells for each kind of material.
//
// Seeds on rings with the same angles on every ring give exactly the picture of a broken pane:
// the borders between neighbours of one ring are rays, those between rings are chords.
#include <algorithm>

#include "fracture_impl.h"

namespace d3::phys::dim3 {

using namespace cut;

namespace {

double unitRandom(Rng& r) { return double(r.uniform()); }
double span(Rng& r, double a, double b) { return a + (b - a) * unitRandom(r); }

bool insidePoly(const Poly& p, V x, double skin = 0) {
    for (int f = 0; f < p.nf; ++f) if (dot(p.n[f], x) > p.d[f] - skin) return false;
    return true;
}
// Always inside: somewhere between two corners and the middle.
V anywhere(const Poly& p, V middle, Rng& r) {
    const V a = p.at(int(r.next() % uint32_t(p.nv)));
    const V b = p.at(int(r.next() % uint32_t(p.nv)));
    const double u = unitRandom(r), w = unitRandom(r);
    return middle + (a + (b - a) * u - middle) * (w * 0.95);
}
V direction(Rng& r) {
    for (;;) {
        const double x = span(r, -1, 1), y = span(r, -1, 1), z = span(r, -1, 1), l = x * x + y * y + z * z;
        if (l > 1e-4 && l <= 1) return V{x, y, z} * (1 / std::sqrt(l));
    }
}

struct Field {  // where seeds may go
    const Poly& solid;
    V middle, hit;
    bool flat = false;  // all seeds on the middle plane of a plate
    V axis;             // normal of the plate
    double far = 0;     // from the hit to the farthest corner
    V onto(V x) const { return flat ? x + axis * dot(axis, middle - x) : x; }
};

// Small cells near the hit, large ones far away: the distance is spread evenly on a logarithmic
// scale from r0 on. Of a few candidates the one farthest from the others, measured in the cell size
// wanted there, is taken: that keeps out needles.
void graded(const Field& f, int count, double r0, Rng& r, std::vector<V>& seeds) {
    const double range = det::logd(1 + f.far / r0);
    while (int(seeds.size()) < count) {
        V best;
        double most = -1;
        for (int c = 0; c < 3; ++c) {
            V x;
            bool found = false;
            for (int t = 0; t < 24 && !found; ++t) {
                const double d = r0 * (det::expd(range * unitRandom(r)) - 1);
                V e = direction(r);
                if (f.flat) { e = e - f.axis * dot(f.axis, e); const double l = len(e); if (l < 0.05) continue; e = e * (1 / l); }
                x = f.onto(f.hit + e * d);
                found = insidePoly(f.solid, x);
            }
            if (!found) x = f.onto(anywhere(f.solid, f.middle, r));
            double near = 1e300;
            for (const V& s : seeds) near = std::min(near, dot(s - x, s - x));
            const double want = r0 + len(x - f.hit);
            near /= want * want;
            if (near > most) { most = near; best = x; }
        }
        seeds.push_back(best);
    }
}

void rings(const Field& f, int count, int rays, double r0, double wobble, Rng& r, std::vector<V>& seeds) {
    V t1, t2;
    frame(f.axis, t1, t2);
    std::vector<V> ray;
    for (int i = 0; i < rays; ++i) {
        const float a = 6.2831853f * (float(i) + 0.5f * float(wobble) * r.range(-1, 1)) / float(rays);
        float s, c;
        det::sincos(a, s, c);
        ray.push_back(t1 * double(c) + t2 * double(s));
    }
    const V hit = f.onto(f.hit);
    if (insidePoly(f.solid, hit)) seeds.push_back(hit);
    const int circles = std::max(1, (count + rays - 1) / rays);
    const double q = det::expd(det::logd(std::max(1.3, f.far / r0)) / circles);
    double d = r0 * std::sqrt(q);
    for (int k = 0; k < circles + 2 && d < f.far; ++k, d *= q)
        for (int i = 0; i < rays && int(seeds.size()) < count; ++i) {
            const V x = hit + ray[size_t(i)] * (d * (1 + wobble * 0.3 * span(r, -1, 1)));
            if (insidePoly(f.solid, x)) seeds.push_back(x);
        }
}

}  // namespace

Fracture::Data::Look Fracture::Data::lookAt(const Poly& p, double volume) {
    Look l;
    l.thick = 1e300;
    for (int f = 0; f < p.nf; ++f) {
        double least = 1e300, most = -1e300;
        for (int i = 0; i < p.nv; ++i) { const double s = dot(p.n[f], p.at(i)); least = std::min(least, s); most = std::max(most, s); }
        const double w = most - least;
        if (w < l.thick * (1 - 1e-6)) { l.thick = w; l.thin = p.n[f]; }
        if (w > l.longest * (1 + 1e-6)) { l.longest = w; l.longAxis = p.n[f]; }
    }
    l.side = std::sqrt(volume / l.thick);
    l.plate = l.side > 3 * l.thick;
    return l;
}

void Fracture::Data::planCut(const Poly& solid, double volume, const Look& look, const FractureMaterial& m, V point, V dir, V grain, double radius, bool whole, int cells, uint64_t seed, Plan& out) const {
    Rng r(seed);
    out = {};
    out.radius = radius;
    V middle;
    volumeOf(solid, &middle);
    if (!whole) {
        // a hole through a plate, a crater in a block
        const bool through = look.thick < 1.5 * radius;
        const V axis = through ? look.thin : dir;
        V t1, t2;
        frame(axis, t1, t2);
        const int sides = through ? 6 : 5;
        for (int i = 0; i < sides; ++i) {
            const float a = 6.2831853f * (float(i) + 0.3f * r.range(-1, 1)) / float(sides);
            float s, c;
            det::sincos(a, s, c);
            const V e = t1 * double(c) + t2 * double(s);
            const V n = through ? e : unit(e + dir * 0.5);
            out.sideN.push_back(n);
            out.sideD.push_back(dot(n, point) + radius * (through ? span(r, 0.8, 1.1) : span(r, 0.65, 0.9)));
        }
        if (!through) { out.sideN.push_back(dir); out.sideD.push_back(dot(dir, point) + radius * 0.75); }
    }
    Poly region, spare;
    region.copyFrom(solid);
    const double eps = 1e-7 * (look.longest + 1e-9);
    for (size_t i = 0; i < out.sideN.size(); ++i)
        if (clip(region, out.sideN[i], out.sideD[i], kRegion - int(i), eps, spare) == Clip::Cut) region.copyFrom(spare);
    V heart;
    const double part = volumeOf(region, &heart);
    const Look here = whole ? look : lookAt(region, part);
    Field f{region, heart, point, here.plate || (!whole && look.plate), here.thin, 0};
    for (int i = 0; i < region.nv; ++i) f.far = std::max(f.far, len(region.at(i) - point));
    const double size = double(det::cbrt(float(part / std::max(1, cells))));  // of an average cell
    const double least = std::max(double(m.grain), 1e-3);
    switch (m.pattern) {
        case FracturePattern::Glass:
        case FracturePattern::Ceramic: {
            const bool glass = m.pattern == FracturePattern::Glass;
            if (f.flat && cells > 4) {
                const int rays = std::clamp(int(std::sqrt(double(cells) * (glass ? 2.5 : 1.5)) + 0.5), 4, 28);
                rings(f, cells, rays, std::max(1.2 * here.thick, std::min(least, 0.1 * f.far)), glass ? 0.5 : 0.9, r, out.seeds);
            } else graded(f, cells, std::max(0.5 * size, least), r, out.seeds);
            break;
        }
        case FracturePattern::Stone:
            graded(f, cells, std::clamp(0.35 * size, 0.5 * least, std::max(0.5 * least, 0.5 * f.far)), r, out.seeds);
            break;
        case FracturePattern::Ice: {
            graded(f, cells, std::max(0.6 * size, 0.5 * least), r, out.seeds);
            if (!f.flat) { out.metric.axis = direction(r); out.metric.k = 4; }  // splits into plates
            break;
        }
        case FracturePattern::Wood: {
            const V g = len(grain) > 0.5 ? unit(grain) : here.longAxis;
            out.metric.axis = g;
            const double st = std::max(1.0, double(m.stretch));
            out.metric.k = 1 / (st * st);
            // splinters around the hit, and what is left of the beam on both sides
            double lo = 1e300, hi = -1e300;
            for (int i = 0; i < region.nv; ++i) { const double s = dot(g, region.at(i)); lo = std::min(lo, s); hi = std::max(hi, s); }
            const double reach = std::min(std::max(1.5 * std::sqrt(part / std::max(hi - lo, 1e-9)), least), 0.25 * (hi - lo));
            const double at = std::clamp(dot(g, point), lo + 0.15 * (hi - lo), hi - 0.15 * (hi - lo));
            const auto place = [&](V x, double s) { return x + g * (s - dot(g, x)); };
            out.seeds.push_back(place(heart, at - 2.2 * reach));
            out.seeds.push_back(place(heart, at + 2.2 * reach));
            for (int i = 2; i < cells; ++i) {
                V best;
                double most = -1;
                for (int c = 0; c < 3; ++c) {
                    const V y = f.onto(anywhere(region, heart, r));  // one random number after the other: compilers order arguments differently
                    const V x = place(y, at + reach * span(r, -1, 1));
                    double near = 1e300;
                    for (const V& s : out.seeds) near = std::min(near, out.metric.sq(s - x));
                    if (near > most) { most = near; best = x; }
                }
                out.seeds.push_back(best);
            }
            break;
        }
        case FracturePattern::Metal: {
            const V g = here.longAxis;
            double lo = 1e300, hi = -1e300;
            for (int i = 0; i < region.nv; ++i) { const double s = dot(g, region.at(i)); lo = std::min(lo, s); hi = std::max(hi, s); }
            const double at = std::clamp(dot(g, point), lo + 0.2 * (hi - lo), hi - 0.2 * (hi - lo)), h = 0.1 * (hi - lo);
            const V tilt = direction(r) * (0.3 * h);
            out.seeds.push_back(heart + g * (at - h - dot(g, heart)) - tilt);
            out.seeds.push_back(heart + g * (at + h - dot(g, heart)) + tilt);
            for (int i = 2; i < std::min(cells, 4); ++i) out.seeds.push_back(anywhere(region, heart, r));
            break;
        }
    }
    (void)volume;
}

}  // namespace d3::phys::dim3
