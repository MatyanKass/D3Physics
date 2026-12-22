#include "tree.h"

#include <algorithm>

#include "d3/core/jobs.h"

namespace d3::phys::dim3 {

int BoxTree::newNode() {
    if (!freeNodes_.empty()) { const int id = freeNodes_.back(); freeNodes_.pop_back(); return id; }
    nodes_.push_back({});
    return int(nodes_.size()) - 1;
}

void BoxTree::setChild(int32_t node, int k, int32_t child, const Aabb& b) {
    Node& n = nodes_[size_t(node)];
    n.child[k] = child;
    setBox(n, k, b);
    if (child == kNone) return;
    if (child >= 0) nodes_[size_t(child)].parent = node; else leaves_[size_t(~child)].parent = node;
}

void BoxTree::refitUp(int32_t node) {
    while (nodes_[size_t(node)].parent >= 0) {
        const int32_t up = nodes_[size_t(node)].parent;
        const int k = nodes_[size_t(up)].child[1] == node ? 1 : 0;
        setBox(nodes_[size_t(up)], k, nodeBox(nodes_[size_t(node)]));
        node = up;
    }
}

void BoxTree::link(int32_t leaf) {
    const Aabb L = leaves_[size_t(leaf)].box;
    if (nodes_.empty()) {
        nodes_.push_back({});
        nodes_[0].parent = -1;
        setChild(0, 0, kNone, {});
        setChild(0, 1, kNone, {});
    }
    if (count_ < 2) {
        const int k = nodes_[0].child[0] == kNone ? 0 : 1;
        setChild(0, k, ~leaf, L);
        ++count_;
        return;
    }
    // Greedy descent by the surface area heuristic: at every node either pair up with one of the
    // children or go down into it, whichever adds less area.
    int32_t at = 0;
    int depth = 0;
    for (;; ++depth) {
        Node& n = nodes_[size_t(at)];
        float pairCost[2], downCost[2];
        for (int k = 0; k < 2; ++k) {
            const Aabb c = childBox(n, k);
            pairCost[k] = halfArea(unite(c, L));
            const float grow = pairCost[k] - halfArea(c);
            downCost[k] = 1e30f;
            if (n.child[k] >= 0) {
                const Node& g = nodes_[size_t(n.child[k])];
                float below = 1e30f;
                for (int j = 0; j < 2; ++j) {
                    const Aabb gc = childBox(g, j);
                    const float u = halfArea(unite(gc, L));
                    below = minf(below, g.child[j] < 0 ? u : u - halfArea(gc) + halfArea(L));
                }
                downCost[k] = grow + below;
            }
        }
        int k = minf(pairCost[1], downCost[1]) < minf(pairCost[0], downCost[0]) ? 1 : 0;
        const Aabb u = unite(childBox(n, k), L);
        const int32_t child = n.child[k];
        if (child >= 0 && downCost[k] < pairCost[k]) {
            setBox(n, k, u);
            at = child;
            continue;
        }
        const Aabb old = childBox(n, k);
        const int32_t mid = newNode();  // may move nodes_
        setChild(mid, 0, child, old);
        setChild(mid, 1, ~leaf, L);
        setChild(at, k, mid, u);
        break;
    }
    ++count_;
    if (depth > kMaxDepth) rebuild(nullptr);  // boxes added in sorted order along a line make a chain
}

int BoxTree::insert(const Aabb& box, int32_t user) {
    int id;
    if (!freeLeaves_.empty()) { id = freeLeaves_.back(); freeLeaves_.pop_back(); }
    else { id = int(leaves_.size()); leaves_.push_back({}); }
    leaves_[size_t(id)] = {box, user, -1};
    link(id);
    ++wear_;
    return id;
}

void BoxTree::remove(int leaf) {
    Leaf& l = leaves_[size_t(leaf)];
    const int32_t p = l.parent;
    if (p < 0) return;
    l.parent = -1;
    freeLeaves_.push_back(leaf);
    --count_;
    Node& n = nodes_[size_t(p)];
    const int k = n.child[1] == ~leaf ? 1 : 0;
    if (p == 0) {
        // the root keeps its place: pull the other side up if it is a node
        const int32_t other = n.child[1 - k];
        if (other >= 0) {
            const Node o = nodes_[size_t(other)];
            const Aabb b0 = childBox(o, 0), b1 = childBox(o, 1);
            setChild(0, 0, o.child[0], b0);
            setChild(0, 1, o.child[1], b1);
            freeNodes_.push_back(other);
        } else setChild(0, k, kNone, {});
        return;
    }
    const int32_t other = n.child[1 - k], up = n.parent;
    const Aabb ob = childBox(n, 1 - k);
    const int uk = nodes_[size_t(up)].child[1] == p ? 1 : 0;
    setChild(up, uk, other, ob);
    freeNodes_.push_back(p);
    refitUp(up);
}

void BoxTree::move(int leaf, const Aabb& box) {
    const int32_t user = leaves_[size_t(leaf)].user;
    remove(leaf);
    freeLeaves_.pop_back();  // keep the number
    leaves_[size_t(leaf)] = {box, user, -1};
    link(leaf);
    ++wear_;
}

void BoxTree::enlarge(int leaf, const Aabb& box) {
    leaves_[size_t(leaf)].box = box;
    int32_t p = leaves_[size_t(leaf)].parent;
    int k = nodes_[size_t(p)].child[1] == ~leaf ? 1 : 0;
    setBox(nodes_[size_t(p)], k, box);
    ++wear_;
    while (nodes_[size_t(p)].parent >= 0) {
        const int32_t up = nodes_[size_t(p)].parent;
        k = nodes_[size_t(up)].child[1] == p ? 1 : 0;
        const Aabb have = childBox(nodes_[size_t(up)], k);
        if (contains(have, box)) break;
        setBox(nodes_[size_t(up)], k, unite(have, box));
        p = up;
    }
}

void BoxTree::clear() {
    nodes_.clear(); leaves_.clear(); freeNodes_.clear(); freeLeaves_.clear();
    count_ = wear_ = 0;
}

// ---------------------------------------------------------------- building from scratch
//
// Top down with the surface area heuristic. The boxes are copied into one array that is sorted
// in place, so every pass runs straight through memory; a range of n boxes always makes n - 1
// nodes, so the place of every subtree is known beforehand and the ranges can be built on
// several threads with the same result as on one.

namespace {
using namespace simd;
struct Box4 {
    F4 lo = splat(1e30f), hi = splat(-1e30f);
    D3_INLINE void add(F4 l, F4 h) { lo = min(lo, l); hi = max(hi, h); }
    D3_INLINE void add(const Box4& o) { add(o.lo, o.hi); }
    D3_INLINE float area() const {
        alignas(16) float d[4];
        store(d, hi - lo);
        return d[0] * d[1] + d[1] * d[2] + d[2] * d[0];
    }
};
}  // namespace

// Splits the items of a range into two parts, writes them to `out` and returns the size of the
// first one. No branch depends on the data here: on random boxes that is what costs the time.
int BoxTree::split(const Item* it, Item* out, int n, int depth) {
    auto copy = [&](int from, int to) { store(out[to].lo, load(it[from].lo)); store(out[to].hi, load(it[from].hi)); };
    Box4 c;  // of the doubled centres
    for (int i = 0; i < n; ++i) { const F4 m = load(it[i].lo) + load(it[i].hi); c.add(m, m); }
    alignas(16) float from[4], size[4];
    store(from, c.lo);
    store(size, c.hi - c.lo);
    const int axis = size[0] >= size[1] && size[0] >= size[2] ? 0 : (size[1] >= size[2] ? 1 : 2);
    if (!(size[axis] > 0) || depth >= kMaxDepth / 2) { for (int i = 0; i < n; ++i) copy(i, i); return n / 2; }
    if (n <= 4) {  // few: sort them and try every cut
        float key[4];
        int order[4] = {0, 1, 2, 3};
        for (int i = 0; i < n; ++i) key[i] = it[i].lo[axis] + it[i].hi[axis];
        for (int i = 1; i < n; ++i)
            for (int k = i; k > 0 && key[order[k]] < key[order[k - 1]]; --k) std::swap(order[k], order[k - 1]);
        for (int i = 0; i < n; ++i) copy(order[i], i);
        float right[4];
        Box4 acc;
        for (int i = n - 1; i > 0; --i) { acc.add(load(out[i].lo), load(out[i].hi)); right[i] = acc.area() * float(n - i); }
        acc = {};
        float best = 1e38f;
        int cut = 1;
        for (int i = 1; i < n; ++i) {
            acc.add(load(out[i - 1].lo), load(out[i - 1].hi));
            const float s = acc.area() * float(i) + right[i];
            if (s < best) { best = s; cut = i; }
        }
        return cut;
    }
    constexpr int kMost = 12;
    const int bins = n < 24 ? 5 : (n < 200 ? 8 : kMost);
    Box4 box[kMost];
    int count[kMost] = {};
    const float k = float(bins) * 0.9999f / size[axis], start = from[axis];
    auto bin = [&](const Item& x) { const int b = int((x.lo[axis] + x.hi[axis] - start) * k); return b >= bins ? bins - 1 : b; };
    for (int i = 0; i < n; ++i) { const int b = bin(it[i]); ++count[b]; box[b].add(load(it[i].lo), load(it[i].hi)); }
    float right[kMost];
    Box4 acc;
    int sum = 0;
    for (int b = bins - 1; b > 0; --b) { acc.add(box[b]); sum += count[b]; right[b] = sum ? acc.area() * float(sum) : 0; }
    acc = {}; sum = 0;
    float best = 1e38f;
    int cut = -1;
    for (int b = 0; b + 1 < bins; ++b) {
        acc.add(box[b]); sum += count[b];
        if (sum == 0 || sum == n) continue;
        const float s = acc.area() * float(sum) + right[b + 1];
        if (s < best) { best = s; cut = b; }
    }
    if (cut < 0) { for (int i = 0; i < n; ++i) copy(i, i); return n / 2; }
    int left = 0;
    for (int i = 0; i < n; ++i) {  // the first part grows from the front, the second from the back
        const int second = bin(it[i]) > cut;
        copy(i, left + second * (n - 1 - i));
        left += 1 - second;
    }
    return left;
}

// Builds a range completely; returns its box. `other` is as large as `it` and gets overwritten.
Aabb BoxTree::build(Item* it, Item* other, int n, int32_t node, int32_t parent, int depth) {
    Node& nd = nodes_[size_t(node)];
    nd.parent = parent;
    int cut = 1;
    if (n > 2) { cut = split(it, other, n, depth); std::swap(it, other); }
    const int part[2] = {cut, n - cut};
    const int32_t at[2] = {node + 1, node + cut};  // the first part makes cut - 1 nodes
    Aabb box[2];
    for (int k = 0; k < 2; ++k) {
        const int first = k ? cut : 0;
        if (part[k] == 1) {
            const Item& p = it[first];
            const int32_t leaf = int32_t(p.lo[3]);
            box[k] = {{p.lo[0], p.lo[1], p.lo[2]}, {p.hi[0], p.hi[1], p.hi[2]}};
            leaves_[size_t(leaf)].parent = node;
            nd.child[k] = ~leaf;
        } else {
            nd.child[k] = at[k];
            box[k] = build(it + first, other + first, part[k], at[k], node, depth + 1);
        }
        setBox(nd, k, box[k]);
    }
    return unite(box[0], box[1]);
}

void BoxTree::rebuild(Jobs* jobs) {
    wear_ = 0;
    if (count_ < 3) {  // the root holds the leaves itself: only their boxes may be new, see prepare()
        for (int k = 0; k < 2 && count_ > 0; ++k)
            if (const int32_t c = nodes_[0].child[k]; c != kNone) setBox(nodes_[0], k, leaves_[size_t(~c)].box);
        return;
    }
    const int n = count_;
    items_.resize(size_t(n) * 2);
    Item* it = items_.data();
    size_t at = 0;
    for (size_t i = 0; i < leaves_.size(); ++i) {
        const Leaf& l = leaves_[i];
        if (l.parent >= 0) it[at++] = {{l.box.lo.x, l.box.lo.y, l.box.lo.z, float(i)}, {l.box.hi.x, l.box.hi.y, l.box.hi.z, 0}};
    }
    freeNodes_.clear();
    nodes_.resize(size_t(n) - 1);
    if (!jobs || jobs->threads() == 1 || n < 1024) { build(it, it + n, n, 0, -1, 0); return; }

    // cut the top by hand, then every thread takes finished ranges
    ranges_.clear();
    ranges_.push_back({0, n, 0, -1, 0, 0, 0});
    size_t inner = 0;  // the ranges before this one became nodes
    for (size_t r = 0; r < ranges_.size() && ranges_.size() < 48; ++r) {
        const Range x = ranges_[r];
        if (x.count < 256) break;  // later ones are not larger by much: they go to the threads
        const int cut = split(it + x.first + (x.half ? n : 0), it + x.first + (x.half ? 0 : n), x.count, x.depth);
        nodes_[size_t(x.node)].parent = x.parent;
        if (x.parent >= 0) nodes_[size_t(x.parent)].child[x.side] = x.node;
        ranges_.push_back({x.first, cut, x.node + 1, x.node, 0, x.depth + 1, !x.half});
        ranges_.push_back({x.first + cut, x.count - cut, x.node + cut, x.node, 1, x.depth + 1, !x.half});
        inner = r + 1;
    }
    const int parts = int(ranges_.size() - inner);
    boxes_.resize(ranges_.size());
    jobs->chunks(parts, 1, [&](int k, int, int, int) {
        const Range& x = ranges_[inner + size_t(k)];
        Item* p = it + x.first + (x.half ? n : 0);
        Item* q = it + x.first + (x.half ? 0 : n);
        if (x.count == 1) {
            const int32_t leaf = int32_t(p->lo[3]);
            leaves_[size_t(leaf)].parent = x.parent;
            nodes_[size_t(x.parent)].child[x.side] = ~leaf;
            boxes_[inner + size_t(k)] = leaves_[size_t(leaf)].box;
        } else {
            nodes_[size_t(x.parent)].child[x.side] = x.node;
            boxes_[inner + size_t(k)] = build(p, q, x.count, x.node, x.parent, x.depth);
        }
    });
    for (size_t r = ranges_.size(); r-- > 1;) {  // boxes of the top, from below
        const Range& x = ranges_[r];
        if (r < inner) boxes_[r] = nodeBox(nodes_[size_t(x.node)]);
        setBox(nodes_[size_t(x.parent)], x.side, boxes_[r]);
    }
}

bool BoxTree::check() const {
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
            const Aabb b = childBox(n, k);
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

float BoxTree::cost() const {
    if (count_ < 2) return 0;
    float sum = 0;
    std::vector<int32_t> stack{0};
    while (!stack.empty()) {
        const Node& n = nodes_[size_t(stack.back())];
        stack.pop_back();
        for (int k = 0; k < 2; ++k)
            if (n.child[k] >= 0) { sum += halfArea(childBox(n, k)); stack.push_back(n.child[k]); }
    }
    return sum / halfArea(nodeBox(nodes_[0]));
}

}  // namespace d3::phys::dim3
