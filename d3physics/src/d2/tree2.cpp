#include "tree2.h"

#include <utility>

namespace d3::phys::d2 {

namespace {
inline float around(const Box2& b) { return (b.hi.x - b.lo.x) + (b.hi.y - b.lo.y); }  // half the perimeter
}

int Tree2::newNode() {
    if (!freeNodes_.empty()) { const int id = freeNodes_.back(); freeNodes_.pop_back(); return id; }
    nodes_.push_back({});
    return int(nodes_.size()) - 1;
}

void Tree2::setChild(int32_t node, int k, int32_t child, const Box2& b) {
    Node& n = nodes_[size_t(node)];
    n.child[k] = child;
    setBox(n, k, b);
    if (child == kNone) return;
    if (child >= 0) nodes_[size_t(child)].parent = node; else leaves_[size_t(~child)].parent = node;
}

void Tree2::link(int32_t leaf) {
    const Box2 L = leaves_[size_t(leaf)].box;
    if (nodes_.empty()) {
        nodes_.push_back({});
        nodes_[0].parent = -1;
        const Box2 none{{1e30f, 1e30f}, {-1e30f, -1e30f}};
        setChild(0, 0, kNone, none);
        setChild(0, 1, kNone, none);
    }
    if (count_ < 2) {
        setChild(0, nodes_[0].child[0] == kNone ? 0 : 1, ~leaf, L);
        ++count_;
        return;
    }
    // Greedy descent: at every node either pair up with one of the children or go down into it,
    // whichever adds less perimeter.
    int32_t at = 0;
    int depth = 0;
    for (;; ++depth) {
        Node& n = nodes_[size_t(at)];
        float pair[2], down[2];
        for (int k = 0; k < 2; ++k) {
            const Box2 c = childBox(n, k);
            pair[k] = around(unite(c, L));
            down[k] = 1e30f;
            if (n.child[k] < 0) continue;
            const Node& g = nodes_[size_t(n.child[k])];
            float below = 1e30f;
            for (int j = 0; j < 2; ++j) {
                const Box2 gc = childBox(g, j);
                const float u = around(unite(gc, L));
                below = minf(below, g.child[j] < 0 ? u : u - around(gc) + around(L));
            }
            down[k] = pair[k] - around(c) + below;
        }
        const int k = minf(pair[1], down[1]) < minf(pair[0], down[0]) ? 1 : 0;
        const Box2 old = childBox(n, k), u = unite(old, L);
        const int32_t child = n.child[k];
        if (child >= 0 && down[k] < pair[k]) { setBox(n, k, u); at = child; continue; }
        const int32_t mid = newNode();  // may move nodes_
        setChild(mid, 0, child, old);
        setChild(mid, 1, ~leaf, L);
        setChild(at, k, mid, u);
        break;
    }
    ++count_;
    if (depth > kMaxDepth) rebuild();  // boxes added in sorted order along a line make a chain
}

int Tree2::insert(const Box2& box, int32_t user) {
    int id;
    if (!freeLeaves_.empty()) { id = freeLeaves_.back(); freeLeaves_.pop_back(); }
    else { id = int(leaves_.size()); leaves_.push_back({}); }
    leaves_[size_t(id)] = {box, user, -1};
    link(id);
    ++wear_;
    return id;
}

void Tree2::remove(int leaf) {
    Leaf& l = leaves_[size_t(leaf)];
    const int32_t p = l.parent;
    if (p < 0) return;
    l.parent = -1;
    freeLeaves_.push_back(leaf);
    --count_;
    Node& n = nodes_[size_t(p)];
    const int k = n.child[1] == ~leaf ? 1 : 0;
    const int32_t other = n.child[1 - k];
    if (p == 0) {  // the root keeps its place: pull the other side up if it is a node
        if (other >= 0) {
            const Node o = nodes_[size_t(other)];
            setChild(0, 0, o.child[0], childBox(o, 0));
            setChild(0, 1, o.child[1], childBox(o, 1));
            freeNodes_.push_back(other);
        } else setChild(0, k, kNone, {{1e30f, 1e30f}, {-1e30f, -1e30f}});
        return;
    }
    int32_t at = n.parent;
    setChild(at, nodes_[size_t(at)].child[1] == p ? 1 : 0, other, childBox(n, 1 - k));
    freeNodes_.push_back(p);
    while (nodes_[size_t(at)].parent >= 0) {  // shrink the way up
        const int32_t up = nodes_[size_t(at)].parent;
        setBox(nodes_[size_t(up)], nodes_[size_t(up)].child[1] == at ? 1 : 0, nodeBox(nodes_[size_t(at)]));
        at = up;
    }
}

void Tree2::move(int leaf, const Box2& box) {
    const int32_t user = leaves_[size_t(leaf)].user;
    remove(leaf);
    freeLeaves_.pop_back();  // keep the number
    leaves_[size_t(leaf)] = {box, user, -1};
    link(leaf);
    ++wear_;
}

void Tree2::enlarge(int leaf, const Box2& box) {
    leaves_[size_t(leaf)].box = box;
    ++wear_;
    int32_t p = leaves_[size_t(leaf)].parent;
    setBox(nodes_[size_t(p)], nodes_[size_t(p)].child[1] == ~leaf ? 1 : 0, box);
    while (nodes_[size_t(p)].parent >= 0) {
        const int32_t up = nodes_[size_t(p)].parent;
        const int k = nodes_[size_t(up)].child[1] == p ? 1 : 0;
        const Box2 have = childBox(nodes_[size_t(up)], k);
        if (contains(have, box)) break;
        setBox(nodes_[size_t(up)], k, unite(have, box));
        p = up;
    }
}

// ---------------------------------------------------------------- building from scratch
//
// Top down, cutting where the sum of (perimeter x count) is least among 8 bins; a range of n
// boxes always makes n - 1 nodes, so the place of every subtree is known beforehand.

int Tree2::split(Item* it, int n, int depth) {
    using namespace simd;
    F4 lo = splat(1e30f), hi = splat(-1e30f);  // of lo - (-hi): the doubled centres
    alignas(16) float a[4], b[4];
    auto centre = [](const Item& i, int axis) { return i.b[axis] - i.b[axis + 2]; };
    for (int i = 0; i < n; ++i) {
        const F4 c = set(it[i].b[0] - it[i].b[2], it[i].b[1] - it[i].b[3], 0, 0);
        lo = min(lo, c); hi = max(hi, c);
    }
    store(a, lo); store(b, hi);
    const int axis = b[0] - a[0] >= b[1] - a[1] ? 0 : 1;
    const float size = b[axis] - a[axis];
    if (!(size > 0) || depth >= kMaxDepth / 2) return n / 2;
    if (n <= 3) {
        for (int i = 1; i < n; ++i) for (int k = i; k > 0 && centre(it[k], axis) < centre(it[k - 1], axis); --k) std::swap(it[k], it[k - 1]);
        return n == 3 && centre(it[1], axis) - centre(it[0], axis) < centre(it[2], axis) - centre(it[1], axis) ? 2 : 1;
    }
    constexpr int kBins = 8;
    const float k = float(kBins) * 0.9999f / size, from = a[axis];
    auto bin = [&](const Item& x) { const int v = int((centre(x, axis) - from) * k); return v >= kBins ? kBins - 1 : v; };
    const F4 none = splat(1e30f);
    F4 box[kBins];
    int count[kBins] = {};
    for (F4& f : box) f = none;
    for (int i = 0; i < n; ++i) { const int v = bin(it[i]); ++count[v]; box[v] = min(box[v], load(it[i].b)); }
    auto size2 = [](F4 v) { alignas(16) float f[4]; store(f, v); return -(f[0] + f[1] + f[2] + f[3]); };
    float right[kBins];
    F4 acc = none;
    int sum = 0;
    for (int v = kBins - 1; v > 0; --v) { acc = min(acc, box[v]); sum += count[v]; right[v] = sum ? size2(acc) * float(sum) : 0; }
    acc = none; sum = 0;
    float best = 1e38f;
    int cut = -1;
    for (int v = 0; v + 1 < kBins; ++v) {
        acc = min(acc, box[v]); sum += count[v];
        if (sum == 0 || sum == n) continue;
        const float s = size2(acc) * float(sum) + right[v + 1];
        if (s < best) { best = s; cut = v; }
    }
    if (cut < 0) return n / 2;
    int i = 0, j = n - 1;
    for (;;) {
        while (i <= j && bin(it[i]) <= cut) ++i;
        while (i <= j && bin(it[j]) > cut) --j;
        if (i >= j) break;
        std::swap(it[i], it[j]);
    }
    return i;
}

Box2 Tree2::build(Item* it, int n, int32_t node, int32_t parent, int depth) {
    nodes_[size_t(node)].parent = parent;
    const int cut = n > 2 ? split(it, n, depth) : 1;
    const int part[2] = {cut, n - cut};
    const int32_t at[2] = {node + 1, node + cut};  // the first part makes cut - 1 nodes
    Box2 box[2];
    for (int k = 0; k < 2; ++k) {
        Item* first = it + (k ? cut : 0);
        Node& nd = nodes_[size_t(node)];
        if (part[k] == 1) {
            box[k] = {{first->b[0], first->b[1]}, {-first->b[2], -first->b[3]}};
            leaves_[size_t(first->leaf)].parent = node;
            nd.child[k] = ~first->leaf;
        } else {
            nd.child[k] = at[k];
            box[k] = build(first, part[k], at[k], node, depth + 1);
        }
        setBox(nd, k, box[k]);
    }
    return unite(box[0], box[1]);
}

void Tree2::rebuild() {
    wear_ = 0;
    if (count_ < 3) return;
    items_.clear();
    for (size_t i = 0; i < leaves_.size(); ++i) {
        const Leaf& l = leaves_[i];
        if (l.parent >= 0) items_.push_back({{l.box.lo.x, l.box.lo.y, -l.box.hi.x, -l.box.hi.y}, int32_t(i), {}});
    }
    freeNodes_.clear();
    nodes_.resize(items_.size() - 1);
    build(items_.data(), int(items_.size()), 0, -1, 0);
}

bool Tree2::check() const {
    if (count_ == 0) return true;
    int leaves = 0;
    std::vector<int32_t> stack{0};
    if (nodes_[0].parent != -1) return false;
    while (!stack.empty()) {
        const int32_t id = stack.back();
        stack.pop_back();
        const Node& n = nodes_[size_t(id)];
        for (int k = 0; k < 2; ++k) {
            const int32_t c = n.child[k];
            if (c == kNone) { if (id != 0) return false; continue; }
            const Box2 b = childBox(n, k);
            if (c < 0) {
                const Leaf& l = leaves_[size_t(~c)];
                if (l.parent != id || !contains(b, l.box)) return false;
                ++leaves;
            } else {
                if (nodes_[size_t(c)].parent != id || !contains(b, nodeBox(nodes_[size_t(c)]))) return false;
                stack.push_back(c);
            }
        }
    }
    return leaves == count_;
}

}  // namespace d3::phys::d2
