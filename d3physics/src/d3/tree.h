// D3 Physics 3D: a dynamic tree of boxes for the broad phase and for queries.
//
// A node holds the boxes of both its children, so one visit reads one cache line and tests two
// boxes with three SIMD comparisons (the upper bounds are stored negated, which turns the whole
// overlap test into a single "<=").
//
// Leaves have stable numbers. insert/remove/move keep the tree good enough; rebuild() makes it
// good again from scratch when much has moved (cheaper than moving everything one by one).
// Changes are serial (rebuild() may use threads inside); queries are const and may run on many.
#pragma once

#include <cstdint>
#include <vector>

#include "d3/core/simd.h"
#include "d3/physics/d3/math3.h"

namespace d3 { class Jobs; }

namespace d3::phys::dim3 {

class BoxTree {
public:
    static constexpr int32_t kNone = INT32_MIN;  // an empty child slot

    int insert(const Aabb& box, int32_t user);
    /// Makes room so that removing any number of leaves allocates nothing.
    void makeRoom() { freeLeaves_.reserve(leaves_.capacity()); freeNodes_.reserve(nodes_.capacity()); }
    void remove(int leaf);
    void move(int leaf, const Aabb& box);
    // Only grows the boxes on the way up: quick, but the tree gets worse until the next rebuild().
    void enlarge(int leaf, const Aabb& box);
    // Only notes the box; nothing may be asked before rebuild(). Different leaves: from any thread.
    void prepare(int leaf, const Aabb& box) { leaves_[size_t(leaf)].box = box; }
    void rebuild(Jobs* jobs = nullptr);  // the result does not depend on the number of threads
    void clear();

    int count() const { return count_; }
    int32_t user(int leaf) const { return leaves_[size_t(leaf)].user; }
    const Aabb& box(int leaf) const { return leaves_[size_t(leaf)].box; }
    // Work done by single insertions and enlargements since the last rebuild.
    int wear() const { return wear_; }
    size_t bytes() const { return nodes_.capacity() * sizeof(Node) + leaves_.capacity() * sizeof(Leaf) + items_.capacity() * sizeof(Item); }
    bool check() const;  // structure is consistent (tests)
    float cost() const;  // sum of areas over the root area (tests, statistics)

    // fn(user) for every leaf whose box touches `box`. If fn returns bool, false stops the search.
    template <class F>
    void query(const Aabb& box, F&& fn) const {
        using namespace simd;
        if (count_ == 0) return;
        const F4 most = splat(1e29f);  // the box of an empty child lies at 1e30
        const F4 qx = min(set(box.hi.x, box.hi.x, -box.lo.x, -box.lo.x), most);
        const F4 qy = min(set(box.hi.y, box.hi.y, -box.lo.y, -box.lo.y), most);
        const F4 qz = min(set(box.hi.z, box.hi.z, -box.lo.z, -box.lo.z), most);
        int32_t stack[kStack];
        int top = 0;
        int32_t at = 0;
        for (;;) {
            const Node& n = nodes_[size_t(at)];
            const int m = bits((load(n.x) <= qx) & (load(n.y) <= qy) & (load(n.z) <= qz));
            int32_t next = kNone;
            if ((m & 10) == 10) {
                if (n.child[1] >= 0) next = n.child[1];
                else if (!call(fn, leaves_[size_t(~n.child[1])].user)) return;
            }
            if ((m & 5) == 5) {
                if (n.child[0] >= 0) { if (next != kNone) push(stack, top, next); next = n.child[0]; }
                else if (!call(fn, leaves_[size_t(~n.child[0])].user)) return;
            }
            if (next == kNone) { if (top == 0) return; next = stack[--top]; }
            at = next;
        }
    }

    // Visits the leaves that the segment o + t*d (0 <= t <= maxFraction), widened by `extent`
    // (half extents of a box that is swept along it), can touch, roughly near to far.
    // fn(user) returns the new maxFraction (smaller after a hit); 0 or less stops.
    template <class F>
    void ray(Vec3 o, Vec3 d, float maxFraction, Vec3 extent, F&& fn) const {
        if (count_ == 0) return;
        const Vec3 inv{safeInv(d.x), safeInv(d.y), safeInv(d.z)};
        struct Entry { int32_t node; float t; } stack[kStack];
        int top = 0;
        Entry at{0, 0};
        for (;;) {
            if (at.t <= maxFraction) {
                const Node& n = nodes_[size_t(at.node)];
                float t[2];
                bool hit[2];
                for (int k = 0; k < 2; ++k) hit[k] = n.child[k] != kNone && slab(n, k, o, d, inv, extent, maxFraction, t[k]);
                // leaves at once; of two inner nodes the nearer one first
                for (int k = 0; k < 2; ++k)
                    if (hit[k] && n.child[k] < 0) {
                        hit[k] = false;
                        if (t[k] > maxFraction) continue;
                        maxFraction = fn(leaves_[size_t(~n.child[k])].user);
                        if (!(maxFraction > 0)) return;
                    }
                if (hit[0] && hit[1]) {
                    const int near = t[1] < t[0] ? 1 : 0;
                    push(stack, top, Entry{n.child[1 - near], t[1 - near]});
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
        float x[4], y[4], z[4];  // lo0 lo1 -hi0 -hi1
        int32_t child[2];        // >= 0: a node, < 0: ~leaf, kNone: nothing
        int32_t parent;
        int32_t pad;
    };
    struct Leaf {
        Aabb box;
        int32_t user = 0;
        int32_t parent = -1;  // the node; -1 = this leaf number is free
    };

    static float safeInv(float d) { return std::fabs(d) > 1e-20f ? 1.0f / d : (d < 0 ? -1e20f : 1e20f); }
    template <class T> static void push(T* stack, int& top, T v) { if (top < kStack) stack[top++] = v; }
    template <class F> static bool call(F& fn, int32_t u) {
        if constexpr (std::is_same_v<decltype(fn(u)), bool>) return fn(u);
        else { fn(u); return true; }
    }
    static Aabb childBox(const Node& n, int k) { return {{n.x[k], n.y[k], n.z[k]}, {-n.x[k + 2], -n.y[k + 2], -n.z[k + 2]}}; }
    static void setBox(Node& n, int k, const Aabb& b) {
        n.x[k] = b.lo.x; n.y[k] = b.lo.y; n.z[k] = b.lo.z;
        n.x[k + 2] = -b.hi.x; n.y[k + 2] = -b.hi.y; n.z[k + 2] = -b.hi.z;
    }
    static Aabb nodeBox(const Node& n) { return unite(childBox(n, 0), childBox(n, 1)); }
    static bool slab(const Node& n, int k, Vec3 o, Vec3 d, Vec3 inv, Vec3 e, float maxT, float& tEnter) {
        float t0 = 0, t1 = maxT;
        const Aabb b = childBox(n, k);
        for (int i = 0; i < 3; ++i) {
            const float lo = get(b.lo, i) - get(e, i) - get(o, i), hi = get(b.hi, i) + get(e, i) - get(o, i);
            if (get(d, i) == 0) { if (lo > 0 || hi < 0) return false; continue; }
            const float a = lo * get(inv, i), c = hi * get(inv, i);
            t0 = maxf(t0, minf(a, c));
            t1 = minf(t1, maxf(a, c));
        }
        tEnter = t0;
        // a hair of slack: rounding must never lose a touching box
        return t0 <= t1 + 1e-6f * (std::fabs(t0) + std::fabs(t1));
    }

    int newNode();
    void setChild(int32_t node, int k, int32_t child, const Aabb& b);
    void refitUp(int32_t node);
    void link(int32_t leaf);
    struct alignas(16) Item { float lo[4], hi[4]; };  // while building: lo[3] is the number of the leaf
    struct Range { int32_t first, count, node, parent, side, depth; bool half; };  // half: which half of items_ it is in
    static int split(const Item* items, Item* out, int n, int depth);
    Aabb build(Item* items, Item* other, int n, int32_t node, int32_t parent, int depth);

    std::vector<Node> nodes_;   // nodes_[0] is the root (when there is at least one leaf)
    std::vector<Leaf> leaves_;
    std::vector<int32_t> freeNodes_, freeLeaves_;
    std::vector<Item> items_;
    std::vector<Range> ranges_;
    std::vector<Aabb> boxes_;
    int count_ = 0, wear_ = 0;
};

}  // namespace d3::phys::dim3
