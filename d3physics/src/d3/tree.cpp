#include "tree.h"

#include <algorithm>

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
    if (depth > kMaxDepth) rebuild();  // boxes added in sorted order along a line make a chain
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

int32_t BoxTree::build(int32_t* ids, int n, int32_t parent, Aabb& box, int depth) {
    if (n == 1) { box = leaves_[size_t(ids[0])].box; leaves_[size_t(ids[0])].parent = parent; return ~ids[0]; }
    int mid = n / 2;
    if (n > 2) {
        Vec3 lo{1e30f, 1e30f, 1e30f}, hi{-1e30f, -1e30f, -1e30f};
        for (int i = 0; i < n; ++i) { const Vec3 c = center(leaves_[size_t(ids[i])].box); lo = vmin(lo, c); hi = vmax(hi, c); }
        const Vec3 d = hi - lo;
        const int axis = d.x >= d.y && d.x >= d.z ? 0 : (d.y >= d.z ? 1 : 2);
        const float size = get(d, axis), from = get(lo, axis);
        constexpr int kBins = 12;
        if (size > 0 && depth < kMaxDepth / 2) {
            Aabb bb[kBins];
            int cnt[kBins] = {};
            const float k = float(kBins) * 0.9999f / size;
            auto bin = [&](int32_t id) { const int b = int((get(center(leaves_[size_t(id)].box), axis) - from) * k); return b < 0 ? 0 : (b >= kBins ? kBins - 1 : b); };
            for (int i = 0; i < n; ++i) { const int b = bin(ids[i]); ++cnt[b]; bb[b] = unite(bb[b], leaves_[size_t(ids[i])].box); }
            float right[kBins];
            Aabb acc;
            int c = 0;
            for (int b = kBins - 1; b > 0; --b) { acc = unite(acc, bb[b]); c += cnt[b]; right[b] = c ? halfArea(acc) * float(c) : 0; }
            acc = {}; c = 0;
            float best = 1e38f;
            int split = -1;
            for (int b = 0; b + 1 < kBins; ++b) {
                acc = unite(acc, bb[b]); c += cnt[b];
                if (c == 0 || c == n) continue;
                const float s = halfArea(acc) * float(c) + right[b + 1];
                if (s < best) { best = s; split = b; }
            }
            if (split >= 0) {
                int i = 0, j = n - 1;  // partition in place
                while (i <= j) { if (bin(ids[i]) <= split) ++i; else { std::swap(ids[i], ids[j]); --j; } }
                mid = i;
            }
        }
    }
    const int32_t id = newNode();
    nodes_[size_t(id)].parent = parent;
    Aabb b0, b1;
    const int32_t c0 = build(ids, mid, id, b0, depth + 1);
    const int32_t c1 = build(ids + mid, n - mid, id, b1, depth + 1);
    Node& nd = nodes_[size_t(id)];
    nd.child[0] = c0; nd.child[1] = c1;
    setBox(nd, 0, b0); setBox(nd, 1, b1);
    box = unite(b0, b1);
    return id;
}

void BoxTree::rebuild() {
    wear_ = 0;
    if (count_ < 3) return;
    order_.clear();
    for (size_t i = 0; i < leaves_.size(); ++i) if (leaves_[i].parent >= 0) order_.push_back(int32_t(i));
    nodes_.clear();
    freeNodes_.clear();
    Aabb box;
    build(order_.data(), int(order_.size()), -1, box, 0);  // the first node made is the root, number 0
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
