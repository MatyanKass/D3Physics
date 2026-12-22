// D3 Physics 2D: a dynamic tree of boxes for the broad phase and for queries.
//
// The flat brother of src/d3/tree.h: a node holds the boxes of both its children (the upper
// bounds negated, so one "<=" tests both), leaves have stable numbers, rebuild() makes a worn
// tree good again. Changes are serial; queries are const and may run on many threads.
#pragma once

#include <cmath>
#include <cstdint>
#include <type_traits>
#include <vector>

#include "d3/core/simd.h"
#include "d3/physics/d2/math2.h"

namespace d3::phys::d2 {

struct Box2 { Vec2 lo, hi; };
inline float minf(float a, float b) { return a < b ? a : b; }
inline float maxf(float a, float b) { return a > b ? a : b; }
inline float clampf(float v, float lo, float hi) { return v < lo ? lo : (v > hi ? hi : v); }
inline Box2 unite(const Box2& a, const Box2& b) { return {{minf(a.lo.x, b.lo.x), minf(a.lo.y, b.lo.y)}, {maxf(a.hi.x, b.hi.x), maxf(a.hi.y, b.hi.y)}}; }
inline bool contains(const Box2& a, const Box2& b) { return a.lo.x <= b.lo.x && a.lo.y <= b.lo.y && a.hi.x >= b.hi.x && a.hi.y >= b.hi.y; }
inline bool overlap(const Box2& a, const Box2& b) { return a.lo.x <= b.hi.x && a.lo.y <= b.hi.y && b.lo.x <= a.hi.x && b.lo.y <= a.hi.y; }
inline Box2 grown(const Box2& b, float m) { return {{b.lo.x - m, b.lo.y - m}, {b.hi.x + m, b.hi.y + m}}; }

class Tree2 {
public:
    static constexpr int32_t kNone = INT32_MIN;  // an empty child slot

    int insert(const Box2& box, int32_t user);
    void remove(int leaf);
    void move(int leaf, const Box2& box);
    void enlarge(int leaf, const Box2& box);  // quick, but the tree gets worse until rebuild()
    void prepare(int leaf, const Box2& box) { leaves_[size_t(leaf)].box = box; }  // nothing may be asked before rebuild()
    void rebuild();
    int count() const { return count_; }
    int wear() const { return wear_; }  // single changes since the last rebuild
    size_t bytes() const { return nodes_.capacity() * sizeof(Node) + leaves_.capacity() * sizeof(Leaf) + items_.capacity() * sizeof(Item); }
    bool check() const;  // structure is consistent (tests)

    // fn(user) for every leaf whose box touches `box`. If fn returns bool, false stops the search.
    template <class F>
    void query(const Box2& box, F&& fn) const {
        using namespace simd;
        if (count_ == 0) return;
        const F4 qx = set(box.hi.x, box.hi.x, -box.lo.x, -box.lo.x), qy = set(box.hi.y, box.hi.y, -box.lo.y, -box.lo.y);
        int32_t stack[kStack];
        int top = 0;
        int32_t at = 0;
        for (;;) {
            const Node& n = nodes_[size_t(at)];
            const int m = bits((load(n.x) <= qx) & (load(n.y) <= qy));
            int32_t next = kNone;
            if ((m & 10) == 10) {
                if (n.child[1] >= 0) next = n.child[1];
                else if (!call(fn, leaves_[size_t(~n.child[1])].user)) return;
            }
            if ((m & 5) == 5) {
                if (n.child[0] >= 0) { if (next != kNone) stack[top++] = next; next = n.child[0]; }
                else if (!call(fn, leaves_[size_t(~n.child[0])].user)) return;
            }
            if (next == kNone) { if (top == 0) return; next = stack[--top]; }
            at = next;
        }
    }

    // Leaves that the segment o + t*d (0 <= t <= limit) can touch, roughly near to far.
    // fn(user) returns the new limit (smaller after a hit); below 0 stops.
    template <class F>
    void ray(Vec2 o, Vec2 d, float limit, F&& fn) const {
        if (count_ == 0) return;
        const Vec2 inv{safeInv(d.x), safeInv(d.y)};
        struct Entry { int32_t node; float t; } stack[kStack];
        int top = 0;
        Entry at{0, 0};
        for (;;) {
            if (at.t <= limit) {
                const Node& n = nodes_[size_t(at.node)];
                float t[2];
                bool hit[2];
                for (int k = 0; k < 2; ++k) hit[k] = n.child[k] != kNone && slab(n, k, o, d, inv, limit, t[k]);
                for (int k = 0; k < 2; ++k)
                    if (hit[k] && n.child[k] < 0) {
                        hit[k] = false;
                        if (t[k] > limit) continue;
                        limit = fn(leaves_[size_t(~n.child[k])].user);
                        if (!(limit >= 0)) return;
                    }
                if (hit[0] && hit[1]) {
                    const int near = t[1] < t[0] ? 1 : 0;
                    stack[top++] = {n.child[1 - near], t[1 - near]};
                    at = {n.child[near], t[near]};
                    continue;
                }
                if (hit[0] || hit[1]) { const int k = hit[1] ? 1 : 0; at = {n.child[k], t[k]}; continue; }
            }
            if (top == 0) return;
            at = stack[--top];
        }
    }

private:
    static constexpr int kStack = 256, kMaxDepth = 96;  // the deepest path always fits the stack
    struct alignas(16) Node {
        float x[4], y[4];  // lo0 lo1 -hi0 -hi1
        int32_t child[2];  // >= 0: a node, < 0: ~leaf, kNone: nothing
        int32_t parent, pad;
    };
    struct Leaf {
        Box2 box;
        int32_t user = 0;
        int32_t parent = -1;  // the node; -1 = this leaf number is free
    };
    struct alignas(16) Item { float b[4]; int32_t leaf; int32_t pad[3]; };  // while building: lo, -hi

    static float safeInv(float d) { return std::fabs(d) > 1e-20f ? 1.0f / d : (d < 0 ? -1e20f : 1e20f); }
    template <class F> static bool call(F& fn, int32_t u) {
        if constexpr (std::is_same_v<decltype(fn(u)), bool>) return fn(u);
        else { fn(u); return true; }
    }
    static Box2 childBox(const Node& n, int k) { return {{n.x[k], n.y[k]}, {-n.x[k + 2], -n.y[k + 2]}}; }
    static void setBox(Node& n, int k, const Box2& b) { n.x[k] = b.lo.x; n.y[k] = b.lo.y; n.x[k + 2] = -b.hi.x; n.y[k + 2] = -b.hi.y; }
    static Box2 nodeBox(const Node& n) { return unite(childBox(n, 0), childBox(n, 1)); }
    static bool slab(const Node& n, int k, Vec2 o, Vec2 d, Vec2 inv, float limit, float& enter) {
        float t0 = 0, t1 = limit;
        const Box2 b = childBox(n, k);
        const float lo[2] = {b.lo.x - o.x, b.lo.y - o.y}, hi[2] = {b.hi.x - o.x, b.hi.y - o.y}, dd[2] = {d.x, d.y}, ii[2] = {inv.x, inv.y};
        for (int i = 0; i < 2; ++i) {
            if (dd[i] == 0) { if (lo[i] > 0 || hi[i] < 0) return false; continue; }
            const float a = lo[i] * ii[i], c = hi[i] * ii[i];
            t0 = maxf(t0, minf(a, c));
            t1 = minf(t1, maxf(a, c));
        }
        enter = t0;
        return t0 <= t1 + 1e-6f * (std::fabs(t0) + std::fabs(t1));  // rounding must never lose a touching box
    }

    int newNode();
    void setChild(int32_t node, int k, int32_t child, const Box2& b);
    void link(int32_t leaf);
    static int split(Item* items, int n, int depth);
    Box2 build(Item* items, int n, int32_t node, int32_t parent, int depth);

    std::vector<Node> nodes_;   // nodes_[0] is the root (when there is at least one leaf)
    std::vector<Leaf> leaves_;
    std::vector<int32_t> freeNodes_, freeLeaves_;
    std::vector<Item> items_;
    int count_ = 0, wear_ = 0;
};

}  // namespace d3::phys::d2
