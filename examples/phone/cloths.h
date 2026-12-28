// The sheets of the demo: what they are made of, how they hang, what is drawn of them. Included by demo.cpp.
#pragma once
#include <algorithm>
#include <cmath>
#include <vector>

#include "d3/physics/d3/soft.h"

namespace d3cloth {
using namespace d3;
using namespace d3::phys::dim3;

enum Kind : uint8_t { kFlag, kBanner, kTarp, kCanvas };
constexpr int kHead = 16, kPoint = 12;    // floats: before every sheet; a point of it

struct Sheet {
    int id = -1, nx = 0, ny = 0;
    float width = 0, height = 0;          // m
    Kind kind = kFlag;
    float color = 0, holds = 0.1f;        // kg/m^2 of water when soaked
    float wet = 0, told = 0;              // 0..1; what the solver knows of it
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

    // After every step. rain: 0..1, how wet everything in the open is.
    void step(SoftWorld& soft, float dt, float rain) {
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
