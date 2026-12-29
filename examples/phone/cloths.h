// The sheets of the demo: what they are made of, how they hang, what is drawn of them. Included by demo.cpp.
#pragma once
#include <algorithm>
#include <cmath>
#include <vector>

#include "d3/core/detmath.h"
#include "d3/core/detmath.h"
#include "d3/physics/d3/soft.h"
#include "d3/physics/d3/world.h"
#include "fire_spread.h"

namespace d3cloth {
using namespace d3;
using namespace d3::phys::dim3;

enum Kind : uint8_t { kFlag, kBanner, kTarp, kCanvas };
constexpr int kHead = 16, kPoint = 12;    // floats: before every sheet; a point of it

inline DVec3 plus(const DVec3& a, Vec3 b) { return {a.x + double(b.x), a.y + double(b.y), a.z + double(b.z)}; }
inline Vec3 less(const DVec3& a, const DVec3& b) { return {float(a.x - b.x), float(a.y - b.y), float(a.z - b.z)}; }

// A tarpaulin over a load: laid flat above it, its rim is drawn down to the places it is tied to in half a second.
struct Tie { int vertex; Vec3 at; };      // in the frame of the body, or of the world
struct Sheet {
    int id = -1, nx = 0, ny = 0;
    float width = 0, height = 0;          // m
    Kind kind = kFlag;
    float color = 0, holds = 0.1f;        // kg/m^2 of water when soaked
    float wet = 0, told = 0;              // 0..1; what the solver knows of it
    std::vector<Tie> ties;                // still being tied; empty: done
    int body = -1; float tied = 0, strength = 0;   // s; N
    std::vector<uint8_t> cut;             // by point: 1 the thread to the right is torn, 2 the one below
    std::vector<float> burnt;             // by point, 0..1; empty: nowhere
};

struct Sheets {
    std::vector<Sheet> all;
    mutable std::vector<Vec3> soft_;      // scratch of show()

    Sheet& add(SoftWorld& soft, Kind kind, const ClothDef& d, const DVec3& at, Quat q, int nx, int ny, float w, float h) {
        Sheet s;
        s.id = soft.addCloth(d, at, q, nx, ny, w, h); s.nx = nx; s.ny = ny; s.width = w; s.height = h; s.kind = kind;
        s.cut.assign(size_t(nx * ny), 0);
        all.push_back(std::move(s));
        return all.back();
    }

    // Over a box around `centre` (in the frame of the body; body -1: of the world, turned by q) of the half size `half`. The ties are `down` below its top and `out` from its sides.
    Sheet& cover(SoftWorld& soft, int body, const DVec3& place, Quat q, Vec3 centre, Vec3 half, float down, float out, float cell, float color, float strength) {
        const float slack = out + 0.07f, w = 2 * (half.x + down + slack), front = body < 0 ? down : 0.0f, h = 2 * (half.z + slack) + down + front;
        const int nx = std::max(4, int(w / cell + 0.5f)) + 1, ny = std::max(4, int(h / cell + 0.5f)) + 1;
        ClothDef c = clothOf(Fabric::Tarpaulin); c.thickness = 0.07f; c.pushes = false; c.flutter = 0.4f;   // half of it lies on something
        const Vec3 up = centre + Vec3{0, half.y + 0.04f, 0.5f * (front - down)};
        Sheet& s = add(soft, kTarp, c, plus(place, rotate(q, up)), q * axisAngle({1, 0, 0}, -1.5707963f), nx, ny, w, h);
        s.color = color; s.holds = 0.08f; s.body = body; s.strength = strength;
        const SoftView v = soft.view(s.id);
        const float low = centre.y + half.y - down;
        for (int r = 0; r < ny; ++r) for (int k = 0; k < nx; ++k) {
            const bool side = k == 0 || k == nx - 1, end = r == 0 || r == ny - 1;
            if (!side && !end) continue;
            const bool corner = side && end;
            if (!corner && (side ? r % 4 != 2 || ny - 1 - r < 2 : k % 4 != 2 || nx - 1 - k < 2)) continue;
            if (body >= 0 && side && !end && float(ny - 1 - r) * h / float(ny - 1) < down + 0.1f) continue;   // the front edge is tied up at the rail: a tie down here would draw out the threads between
            const Vec3 p = rotate(Quat{-q.x, -q.y, -q.z, q.w}, less(v.origin, place) + v.at(r * nx + k));
            const auto to = [&](float x, float c0, float h0) { return std::clamp(x, c0 - h0 - out, c0 + h0 + out); };
            Tie t{r * nx + k, {to(p.x, centre.x, half.x), low, std::min(to(p.z, centre.z, half.z), centre.z + half.z + (body < 0 ? out : 0.0f))}};   // a cab stands close in front
            if (body >= 0 && r == ny - 1) t.at.y = up.y + 0.04f;   // in front, between load and cab, to the rail behind the cab
            if (body < 0) t.at = toVec3(plus(place, rotate(q, t.at)));
            soft.pin(s.id, t.vertex); s.ties.push_back(t);
        }
        return s;
    }
    void remove(SoftWorld& soft, int id) {
        for (size_t i = 0; i < all.size(); ++i) if (all[i].id == id) { soft.destroy(id); all.erase(all.begin() + std::ptrdiff_t(i)); return; }
    }
    void tie(SoftWorld& soft, const World& w, Sheet& s, float dt) {
        constexpr float kTakes = 0.5f;
        s.tied += dt;
        const SoftView v = soft.view(s.id);
        const float left = kTakes - s.tied;
        const bool done = left < -1;          // the ties can give way only when the cloth has come to rest
        for (const Tie& t : s.ties) {
            if (done) { soft.setPinStrength(s.id, t.vertex, s.strength); continue; }
            if (left < -0.5f * dt) continue;
            const DVec3 to = s.body >= 0 ? plus(w.position(s.body), rotate(w.rotation(s.body), t.at)) : DVec3{t.at.x, t.at.y, t.at.z};
            const DVec3 is = plus(v.origin, v.at(t.vertex));
            if (left > 0.5f * dt) soft.movePin(s.id, t.vertex, plus(is, less(to, is) * std::min(1.0f, dt / left)));
            else if (s.body >= 0) soft.pin(s.id, t.vertex, s.body);
        }
        if (done) { s.ties.clear(); soft.setTearForce(s.id, 6000); }
    }

    // A fire beside them, once a step: d3fire::heatOn, as for the crates, and the same 25 kW/m^2 on the mean in the
    // flame that stands on it, as high as Heskestad's 0.235 Q^0.4 - 1.02 D (kW, m). Cloth that is thin chars from about 10 kW/m^2 and is burnt
    // through after some 200 kJ/m^2 above that: a rule of the demo, not of a cloth that was measured. The holes are only drawn, and
    // what burns gives no heat of its own.
    void heat(const SoftWorld& soft, const DVec3& fire, float power, Vec3 blow, float dt) {
        const float high = 0.35f + std::max(0.0f, 0.235f * d3::det::pow(power / 1000, 0.4f) - 1.02f * 0.75f), wide = 0.6f;   // m; the crate is 0.7 m high
        for (Sheet& s : all) {
            const SoftView v = soft.view(s.id);
            const float far = std::max(s.width, s.height) + 3;
            const Vec3 o = less(v.origin, fire);
            if (v.vertices != s.nx * s.ny || lengthSq(o + v.at(v.vertices / 2)) > far * far) continue;
            for (int i = 0; i < v.vertices; ++i) {
                const Vec3 p = o + v.at(i);
                const float off = 1 - (p.x * p.x + p.z * p.z) / (wide * wide);
                const bool above = off > 0 && p.y > 0 && p.y < high;
                const float flux = (d3fire::heatOn(p.x, p.y, p.z, power, blow.x, blow.z) + (above ? 50000 * off : 0.0f)) * (1 - 0.6f * s.wet) - 10000;
                if (flux <= 0) continue;
                if (s.burnt.empty()) s.burnt.assign(size_t(v.vertices), 0);
                s.burnt[size_t(i)] = std::min(1.0f, s.burnt[size_t(i)] + flux * dt / 200000);
            }
        }
    }

    // After every step. rain: 0..1, how wet everything in the open is.
    void step(SoftWorld& soft, const World& w, float dt, float rain) {
        for (Sheet& s : all) if (!s.ties.empty()) tie(soft, w, s, dt);
        for (const SoftTear& t : soft.tears()) for (Sheet& s : all) {
            if (s.id != t.object || t.b < 0) continue;
            const int a = std::min(t.a, t.b), b = std::max(t.a, t.b);
            s.cut[size_t(a)] |= b == a + 1 ? 1 : 2;
        }
        for (Sheet& s : all) {
            s.wet += (rain - s.wet) * std::min(1.0f, dt / (rain > s.wet ? 2.0f : 40.0f));   // it takes the rain at once and dries in a minute
            if (std::fabs(s.wet - s.told) > 0.04f) { s.told = s.wet; soft.setLoad(s.id, s.wet * s.holds); }
        }
    }

    // For the picture, see shaders/cloth.vert.glsl: for every sheet a head {points across, points down, width, height, kind, colour, floats that
    // follow ...} and its points: place, state of the cell to the lower right (1: threads across torn, 2: threads down torn, 4: nothing there);
    // slope across per cell, wetness; slope down per cell, how far it is burnt.
    void show(const SoftWorld& soft, std::vector<float>& out) const {
        out.clear();
        for (const Sheet& s : all) {
            const SoftView v = soft.view(s.id);
            const int nx = s.nx, ny = s.ny;
            if (v.vertices != nx * ny) continue;
            const size_t head = out.size();
            out.resize(head + size_t(kHead + kPoint * nx * ny), 0.0f);
            float* h = &out[head];
            h[0] = float(nx); h[1] = float(ny); h[2] = s.width; h[3] = s.height; h[4] = float(s.kind); h[5] = s.color; h[6] = float(kPoint * nx * ny);
            float* p = h + kHead;
            // Folds of two cells are the finest a grid can have and come out as a zigzag: the flag, which lies on nothing, is drawn
            // with half of them taken out. The solver keeps its own points.
            soft_.resize(size_t(nx * ny));
            for (int r = 0; r < ny; ++r) for (int c = 0; c < nx; ++c) {
                const int i = r * nx + c;
                Vec3 x = v.at(i);
                if (s.kind == kFlag) {
                    if (c > 0 && c + 1 < nx && !(s.cut[size_t(i)] & 1) && !(s.cut[size_t(i - 1)] & 1)) x = x + (v.at(i - 1) + v.at(i + 1) - v.at(i) * 2.0f) * 0.14f;
                    if (c > 0 && r > 0 && r + 1 < ny && !(s.cut[size_t(i)] & 2) && !(s.cut[size_t(i - nx)] & 2)) x = x + (v.at(i - nx) + v.at(i + nx) - v.at(i) * 2.0f) * 0.20f;
                }
                soft_[size_t(i)] = x;
            }
            const auto at = [&](int i) { return soft_[size_t(i)]; };
            const float ox = float(v.origin.x), oy = float(v.origin.y), oz = float(v.origin.z);
            for (int r = 0; r < ny; ++r) for (int c = 0; c < nx; ++c, p += kPoint) {
                const int i = r * nx + c;
                const auto torn = [&](int j, int bit) { return (s.cut[size_t(j)] & bit) != 0; };
                const Vec3 x = at(i);
                // the slope of a curve through the points; at an end or a tear the parabola through what is left
                const auto slope = [&](int step, bool lo, bool hi, bool lo2, bool hi2) {
                    if (lo && hi) return (at(i + step) - at(i - step)) * 0.5f;
                    if (hi) return hi2 ? (at(i + step) - x) * 2.0f - (at(i + 2 * step) - x) * 0.5f : at(i + step) - x;
                    if (lo) return lo2 ? (x - at(i - step)) * 2.0f - (x - at(i - 2 * step)) * 0.5f : x - at(i - step);
                    return Vec3{};
                };
                const bool l = c > 0 && !torn(i - 1, 1), e = c + 1 < nx && !torn(i, 1), u = r > 0 && !torn(i - nx, 2), d = r + 1 < ny && !torn(i, 2);
                const Vec3 a = slope(1, l, e, l && c > 1 && !torn(i - 2, 1), e && c + 2 < nx && !torn(i + 1, 1));
                const Vec3 b = slope(nx, u, d, u && r > 1 && !torn(i - 2 * nx, 2), d && r + 2 < ny && !torn(i + nx, 2));
                int state = 0;
                if (c + 1 < nx && r + 1 < ny) {
                    state = (torn(i, 1) || torn(i + nx, 1) ? 1 : 0) | (torn(i, 2) || torn(i + 1, 2) ? 2 : 0);
                    if (torn(i, 1) && torn(i + nx, 1) && torn(i, 2) && torn(i + 1, 2)) state |= 4;
                }
                const float q[kPoint] = {ox + x.x, oy + x.y, oz + x.z, float(state), a.x, a.y, a.z, s.wet, b.x, b.y, b.z, s.burnt.empty() ? 0.0f : s.burnt[size_t(i)]};
                std::copy(q, q + kPoint, p);
            }
        }
    }
};
}  // namespace d3cloth
