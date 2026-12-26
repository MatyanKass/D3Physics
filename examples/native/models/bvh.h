// Rays against triangles, for occlusion and for the previewer. Build machine only.
#pragma once
#include <algorithm>
#include <cmath>
#include <vector>

namespace models {

struct F3 { float x, y, z; };
inline F3 operator-(F3 a, F3 b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
inline F3 operator+(F3 a, F3 b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
inline F3 operator*(F3 a, float s) { return {a.x * s, a.y * s, a.z * s}; }
inline float dot(F3 a, F3 b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
inline F3 cross(F3 a, F3 b) { return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x}; }

class Bvh {
public:
    struct Hit { float t = 1e30f, u = 0, v = 0; int id = -1; };
    void add(F3 a, F3 b, F3 c, int id) { tris_.push_back({a, b - a, c - a, id, int(tris_.size())}); }
    void build() { nodes_.clear(); nodes_.reserve(tris_.size() + 1); if (!tris_.empty()) split(0, int(tris_.size())); }
    float near(F3 o, F3 d, float most) const { Hit h; h.t = most; trace(o, d, h, false); return h.t; }
    bool any(F3 o, F3 d, float most) const { Hit h; h.t = most; return trace(o, d, h, true); }
    bool trace(F3 o, F3 d, Hit& h, bool first) const {
        if (nodes_.empty()) return false;
        const F3 inv{1 / (std::fabs(d.x) > 1e-12f ? d.x : 1e-12f), 1 / (std::fabs(d.y) > 1e-12f ? d.y : 1e-12f), 1 / (std::fabs(d.z) > 1e-12f ? d.z : 1e-12f)};
        int stack[64], n = 0; stack[n++] = 0; bool found = false;
        while (n) {
            const Node& k = nodes_[size_t(stack[--n])];
            if (enter(k, o, inv, h.t) >= h.t) continue;
            if (k.count) {
                for (int i = k.first; i < k.first + k.count; ++i) {
                    const T& t = tris_[size_t(i)];
                    const F3 p = cross(d, t.e2); const float det = dot(t.e1, p);
                    if (std::fabs(det) < 1e-14f) continue;
                    const float f = 1 / det; const F3 s = o - t.a; const float u = f * dot(s, p);
                    if (u < 0 || u > 1) continue;
                    const F3 q = cross(s, t.e1); const float v = f * dot(d, q);
                    if (v < 0 || u + v > 1) continue;
                    const float w = f * dot(t.e2, q);
                    if (w > 1e-5f && w < h.t) { h = {w, u, v, t.id}; found = true; if (first) return true; }
                }
                continue;
            }
            const int a = int(&k - nodes_.data()) + 1, b = k.first;
            const float ta = enter(nodes_[size_t(a)], o, inv, h.t), tb = enter(nodes_[size_t(b)], o, inv, h.t);
            if (ta < tb) { if (tb < h.t) stack[n++] = b; stack[n++] = a; } else { if (ta < h.t) stack[n++] = a; if (tb < h.t) stack[n++] = b; }
        }
        return found;
    }
private:
    struct T { F3 a, e1, e2; int id, place; };
    struct Node { F3 lo, hi; int first, count; };
    static float enter(const Node& k, F3 o, F3 inv, float most) {
        const float x0 = (k.lo.x - o.x) * inv.x, x1 = (k.hi.x - o.x) * inv.x, y0 = (k.lo.y - o.y) * inv.y, y1 = (k.hi.y - o.y) * inv.y, z0 = (k.lo.z - o.z) * inv.z, z1 = (k.hi.z - o.z) * inv.z;
        const float a = std::max({std::min(x0, x1), std::min(y0, y1), std::min(z0, z1), 0.0f}), b = std::min({std::max(x0, x1), std::max(y0, y1), std::max(z0, z1), most});
        return a <= b * 1.00001f ? a : 1e30f;
    }
    int split(int from, int to) {
        const int me = int(nodes_.size());
        nodes_.push_back({{1e30f, 1e30f, 1e30f}, {-1e30f, -1e30f, -1e30f}, from, to - from});
        F3 lo{1e30f, 1e30f, 1e30f}, hi{-1e30f, -1e30f, -1e30f}, cl = lo, ch = hi;
        auto grow = [](F3& l, F3& h, F3 p) { l = {std::min(l.x, p.x), std::min(l.y, p.y), std::min(l.z, p.z)}; h = {std::max(h.x, p.x), std::max(h.y, p.y), std::max(h.z, p.z)}; };
        auto mid = [](const T& t) { return t.a + (t.e1 + t.e2) * (1 / 3.0f); };
        for (int i = from; i < to; ++i) { const T& t = tris_[size_t(i)]; grow(lo, hi, t.a); grow(lo, hi, t.a + t.e1); grow(lo, hi, t.a + t.e2); grow(cl, ch, mid(t)); }
        nodes_[size_t(me)].lo = lo; nodes_[size_t(me)].hi = hi;
        if (to - from <= 4) return me;
        const F3 s = ch - cl; const int axis = s.x > s.y && s.x > s.z ? 0 : s.y > s.z ? 1 : 2;
        auto key = [axis, &mid](const T& t) { const F3 c = mid(t); return axis == 0 ? c.x : axis == 1 ? c.y : c.z; };
        const int half = (from + to) / 2;
        // a full order, so that every C++ library makes the same tree
        std::sort(tris_.begin() + from, tris_.begin() + to, [&](const T& a, const T& b) { const float x = key(a), y = key(b); return x != y ? x < y : a.place < b.place; });
        nodes_[size_t(me)].count = 0;
        split(from, half);
        const int r = split(half, to);
        nodes_[size_t(me)].first = r;
        return me;
    }
    std::vector<T> tris_;
    std::vector<Node> nodes_;
};

}  // namespace models
