#include "kit.h"

#include <cstring>
#include <map>
#include <queue>
#include <unordered_map>
#include <unordered_set>

#include "bvh.h"

namespace models::kit {

M3 turnX(double a) { const double c = det::cos(a), s = det::sin(a); return {{1, 0, 0}, {0, c, s}, {0, -s, c}}; }
M3 turnY(double a) { const double c = det::cos(a), s = det::sin(a); return {{c, 0, -s}, {0, 1, 0}, {s, 0, c}}; }
M3 turnZ(double a) { const double c = det::cos(a), s = det::sin(a); return {{c, s, 0}, {-s, c, 0}, {0, 0, 1}}; }
M3 operator*(const M3& a, const M3& b) { return {a * b.x, a * b.y, a * b.z}; }

// ---- curves

Curve::Curve(std::initializer_list<std::array<double, 2>> p) {
    for (const auto& q : p) { x_.push_back(q[0]); y_.push_back(q[1]); }
    if (x_.size() > 1 && x_.front() > x_.back()) { std::reverse(x_.begin(), x_.end()); std::reverse(y_.begin(), y_.end()); }
    const size_t n = x_.size();
    m_.assign(n, 0);
    std::vector<double> c(n, 0), d(n, 0);
    for (size_t i = 1; i + 1 < n; ++i) {
        const double h0 = x_[i] - x_[i - 1], h1 = x_[i + 1] - x_[i];
        const double r = 6 * ((y_[i + 1] - y_[i]) / h1 - (y_[i] - y_[i - 1]) / h0);
        const double b = 2 * (h0 + h1) - h0 * c[i - 1];
        c[i] = h1 / b; d[i] = (r - h0 * d[i - 1]) / b;
    }
    for (size_t i = n > 1 ? n - 1 : 0; i-- > 1;) m_[i] = d[i] - c[i] * m_[i + 1];
}
double Curve::at(double x, bool slope) const {
    const size_t n = x_.size();
    if (n == 0) return 0;
    if (n == 1) return slope ? 0 : y_[0];
    size_t i = size_t(std::upper_bound(x_.begin(), x_.end(), x) - x_.begin());
    i = std::clamp<size_t>(i, 1, n - 1);
    const double xc = std::clamp(x, x_.front(), x_.back());
    const double h = x_[i] - x_[i - 1], b = (xc - x_[i - 1]) / h, a = 1 - b;
    const double s = (y_[i] - y_[i - 1]) / h + ((3 * b * b - 1) * m_[i] - (3 * a * a - 1) * m_[i - 1]) * h / 6;
    if (slope) return s;
    return a * y_[i - 1] + b * y_[i] + ((a * a * a - a) * m_[i - 1] + (b * b * b - b) * m_[i]) * h * h / 6 + s * (x - xc);
}

Outline::Outline(std::vector<P> c, int arc) {
    const size_t n = c.size();
    for (size_t i = 0; i < n; ++i) {
        const P &a = c[(i + n - 1) % n], &b = c[i], &d = c[(i + 1) % n];
        const V u = unit(V{a.x - b.x, a.y - b.y, 0}), w = unit(V{d.x - b.x, d.y - b.y, 0});
        const double half = det::acos(std::clamp(dot(u, w), -1.0, 1.0)) / 2;
        if (b.r <= 0 || half > 1.55) { p_.push_back({b.x, b.y}); continue; }
        const double most = 0.48 * std::min(det::hypot(a.x - b.x, a.y - b.y), det::hypot(d.x - b.x, d.y - b.y));
        const double back = std::min(b.r / det::tan(half), most), r = back * det::tan(half);
        const V mid = V{b.x, b.y, 0} + unit(u + w) * (r / det::sin(half));
        const V s = V{b.x, b.y, 0} + u * back - mid, e = V{b.x, b.y, 0} + w * back - mid;
        const double whole = det::atan2(s.x * e.y - s.y * e.x, dot(s, e));
        for (int k = 0; k <= arc; ++k) {
            const double t = whole * k / arc, cs = det::cos(t), sn = det::sin(t);
            p_.push_back({mid.x + cs * s.x - sn * s.y, mid.y + sn * s.x + cs * s.y});
        }
    }
}
static double toSegment(double ax, double ay, double bx, double by, double x, double y) {
    const double ux = bx - ax, uy = by - ay, l = ux * ux + uy * uy;
    const double t = l > 0 ? std::clamp(((x - ax) * ux + (y - ay) * uy) / l, 0.0, 1.0) : 0;
    return det::hypot(ax + ux * t - x, ay + uy * t - y);
}
double Outline::operator()(double x, double y) const {
    double best = 1e9; bool in = false;
    for (size_t i = 0, j = p_.size() - 1; i < p_.size(); j = i++) {
        const auto &a = p_[j], &b = p_[i];
        best = std::min(best, toSegment(a[0], a[1], b[0], b[1], x, y));
        if ((a[1] > y) != (b[1] > y) && x < (b[0] - a[0]) * (y - a[1]) / (b[1] - a[1]) + a[0]) in = !in;
    }
    return in ? -best : best;
}
double toLine(const std::vector<std::array<double, 2>>& l, double x, double y) {
    double best = 1e9;
    for (size_t i = 1; i < l.size(); ++i) best = std::min(best, toSegment(l[i - 1][0], l[i - 1][1], l[i][0], l[i][1], x, y));
    return best;
}
std::vector<std::array<double, 2>> smoothLine(const std::vector<std::array<double, 2>>& q, int per) {
    std::vector<std::array<double, 2>> o;
    const int n = int(q.size());
    for (int i = 0; i + 1 < n; ++i) for (int k = 0; k < per; ++k) {   // Catmull-Rom
        const double t = double(k) / per;
        const auto &a = q[size_t(std::max(i - 1, 0))], &b = q[size_t(i)], &c = q[size_t(i + 1)], &d = q[size_t(std::min(i + 2, n - 1))];
        std::array<double, 2> r;
        for (size_t j = 0; j < 2; ++j) r[j] = 0.5 * (2 * b[j] + (c[j] - a[j]) * t + (2 * a[j] - 5 * b[j] + 4 * c[j] - d[j]) * t * t + (3 * b[j] - a[j] - 3 * c[j] + d[j]) * t * t * t);
        o.push_back(r);
    }
    o.push_back(q.back());
    return o;
}

// ---- fields

V gradient(const Field& f, V p, double h) {
    return V{f({p.x + h, p.y, p.z}) - f({p.x - h, p.y, p.z}), f({p.x, p.y + h, p.z}) - f({p.x, p.y - h, p.z}), f({p.x, p.y, p.z + h}) - f({p.x, p.y, p.z - h})} * (0.5 / h);
}
V project(const Field& f, V p, int rounds) {
    const bool mid = p.x == 0;
    for (int i = 0; i < rounds; ++i) {
        const double v = f(p);
        if (std::fabs(v) < 1e-9) break;
        V g = gradient(f, p);
        if (mid) g.x = 0;
        const double l = dot(g, g);
        if (l < 1e-6) break;
        V d = g * (v / l);
        const double far = len(d);
        if (far > 0.05) d = d * (0.05 / far);
        p = p - d;
    }
    return p;
}
static V projectBoth(const Field& f, const Field& g, V p, int rounds = 8) {
    const bool mid = p.x == 0;
    for (int i = 0; i < rounds; ++i) {
        const double a = f(p), b = g(p);
        if (std::fabs(a) < 1e-9 && std::fabs(b) < 1e-9) break;
        V u = gradient(f, p), w = gradient(g, p);
        if (mid) u.x = w.x = 0;
        const double uu = dot(u, u), uw = dot(u, w), ww = dot(w, w), det = uu * ww - uw * uw;
        if (det < 1e-5 * uu * ww) { p = project(f, p, 2); break; }
        V d = u * ((a * ww - b * uw) / det) + w * ((b * uu - a * uw) / det);
        const double far = len(d);
        if (far > 0.02) d = d * (0.02 / far);
        p = p - d;
    }
    return p;
}
V reach(const Field& f, V from, V dir, double most) {
    dir = unit(dir);
    const bool in = f(from) < 0;
    for (double t = 0.01; t < most; t += 0.01) if ((f(from + dir * t) < 0) != in) {
        double a = t - 0.01, b = t;
        for (int i = 0; i < 30; ++i) { const double c = (a + b) / 2; ((f(from + dir * c) < 0) == in ? a : b) = c; }
        return from + dir * a;
    }
    return from;
}
double boxField(V p, V h, double r) {
    const V q{std::fabs(p.x) - h.x + r, std::fabs(p.y) - h.y + r, std::fabs(p.z) - h.z + r};
    return len({std::max(q.x, 0.0), std::max(q.y, 0.0), std::max(q.z, 0.0)}) + std::min(std::max({q.x, q.y, q.z}), 0.0) - r;
}
double capsuleField(V p, V a, V b, double r) {
    const V u = b - a; const double l = dot(u, u), t = l > 0 ? std::clamp(dot(p - a, u) / l, 0.0, 1.0) : 0;
    return len(p - a - u * t) - r;
}

// ---- meshes

Mesh net(const Field& f, V lo, V hi, double h, bool half) {
    const int nx = int(std::ceil((hi.x - (half ? 0 : lo.x)) / h)) + (half ? 1 : 0), ny = int(std::ceil((hi.y - lo.y) / h)), nz = int(std::ceil((hi.z - lo.z) / h));
    const V o{half ? -h / 2 : lo.x, lo.y, lo.z};
    const size_t sx = size_t(nx + 1), sy = size_t(ny + 1), sz = size_t(nz + 1);
    auto id = [&](int i, int j, int k) { return size_t(i) + sx * (size_t(j) + sy * size_t(k)); };
    auto at = [&](int i, int j, int k) { return V{o.x + i * h, o.y + j * h, o.z + k * h}; };
    std::vector<float> v(sx * sy * sz, 1e9f);
    constexpr int B = 6;
    std::vector<uint8_t> live(size_t(nx / B + 1) * size_t(ny / B + 1) * size_t(nz / B + 1), 0);
    auto block = [&](int i, int j, int k) -> uint8_t& { return live[size_t(i / B) + size_t(nx / B + 1) * (size_t(j / B) + size_t(ny / B + 1) * size_t(k / B))]; };
    for (int k = 0; k <= nz; k += B) for (int j = 0; j <= ny; j += B) for (int i = 0; i <= nx; i += B) {
        const double c = f(at(i, j, k) + V{h, h, h} * (B * 0.5));
        const bool near = std::fabs(c) < h * B * 1.9;     // fields grow by less than twice the distance
        block(i, j, k) = near;
        for (int c3 = k; c3 <= std::min(k + B - 1, nz); ++c3) for (int b = j; b <= std::min(j + B - 1, ny); ++b) for (int a = i; a <= std::min(i + B - 1, nx); ++a)
            v[id(a, b, c3)] = near ? float(f(at(a, b, c3))) : float(c);
    }
    for (float& q : v) if (q == 0) q = 1e-9f;
    Mesh m;
    std::unordered_map<size_t, int> made;
    auto vertex = [&](int i, int j, int k) {
        const auto it = made.find(id(i, j, k));
        if (it != made.end()) return it->second;
        V s; int n = 0;
        static const int e[12][2] = {{0, 1}, {2, 3}, {4, 5}, {6, 7}, {0, 2}, {1, 3}, {4, 6}, {5, 7}, {0, 4}, {1, 5}, {2, 6}, {3, 7}};
        for (const auto& q : e) {
            const int a = q[0], b = q[1];
            const double va = double(v[id(i + (a & 1), j + (a >> 1 & 1), k + (a >> 2))]), vb = double(v[id(i + (b & 1), j + (b >> 1 & 1), k + (b >> 2))]);
            if ((va < 0) == (vb < 0)) continue;
            s += lerp(at(i + (a & 1), j + (a >> 1 & 1), k + (a >> 2)), at(i + (b & 1), j + (b >> 1 & 1), k + (b >> 2)), va / (va - vb)); ++n;
        }
        s = n ? s * (1.0 / n) : at(i, j, k) + V{h, h, h} * 0.5;
        if (half && i == 0) s.x = 0;
        const int q = m.add(project(f, s, 6));
        if (half && i == 0) m.p.back().x = 0;
        made[id(i, j, k)] = q;
        return q;
    };
    for (int k = 0; k <= nz; ++k) for (int j = 0; j <= ny; ++j) for (int i = 0; i <= nx; ++i) {
        const float a = v[id(i, j, k)];
        for (int d = 0; d < 3; ++d) {
            const int i1 = i + (d == 0), j1 = j + (d == 1), k1 = k + (d == 2);
            if (i1 > nx || j1 > ny || k1 > nz) continue;
            const float b = v[id(i1, j1, k1)];
            if ((a < 0) == (b < 0)) continue;
            if (half && d == 0 && i == 0) continue;      // inside the middle layer
            const int e1 = (d + 1) % 3, e2 = (d + 2) % 3;
            int c[3] = {i, j, k}; bool ok = true;
            int q[4];
            const int s[4][2] = {{1, 1}, {0, 1}, {0, 0}, {1, 0}};
            for (int n = 0; n < 4 && ok; ++n) {
                int w[3] = {c[0], c[1], c[2]};
                w[e1] -= s[n][0]; w[e2] -= s[n][1];
                ok = w[0] >= 0 && w[1] >= 0 && w[2] >= 0 && w[0] < nx && w[1] < ny && w[2] < nz;
                if (ok) q[n] = vertex(w[0], w[1], w[2]);
            }
            if (!ok) continue;
            if (!(a < 0)) std::swap(q[1], q[3]);
            const auto& P = m.p;   // the shorter diagonal
            if (len(P[size_t(q[0])] - P[size_t(q[2])]) <= len(P[size_t(q[1])] - P[size_t(q[3])])) m.quad(q[0], q[1], q[2], q[3]);
            else m.quad(q[1], q[2], q[3], q[0]);
        }
    }
    // Relax along the surface: evener triangles
    std::vector<uint8_t> edge(m.p.size(), 0);
    {
        std::unordered_map<uint64_t, int> n;
        for (const Tri& t : m.t) for (int e = 0; e < 3; ++e) { const int a = t.v[e], b = t.v[(e + 1) % 3]; ++n[uint64_t(std::min(a, b)) << 32 | uint32_t(std::max(a, b))]; }
        for (const Tri& t : m.t) for (int e = 0; e < 3; ++e) { const int a = t.v[e], b = t.v[(e + 1) % 3]; if (n[uint64_t(std::min(a, b)) << 32 | uint32_t(std::max(a, b))] == 1) edge[size_t(a)] = edge[size_t(b)] = 1; }
    }
    for (int round = 0; round < 3; ++round) {
        std::vector<V> s(m.p.size()); std::vector<double> n(m.p.size(), 0);
        for (const Tri& t : m.t) for (int e = 0; e < 3; ++e) { const size_t a = size_t(t.v[e]), b = size_t(t.v[(e + 1) % 3]); s[a] += m.p[b]; n[a] += 1; s[b] += m.p[a]; n[b] += 1; }
        for (size_t i = 0; i < m.p.size(); ++i) if (!edge[i] && n[i] > 0) m.p[i] = project(f, lerp(m.p[i], s[i] * (1 / n[i]), 0.5), 3);
    }
    return m;
}

void cut(Mesh& m, const Field& f, const Field& g, const std::function<bool(V)>& where) {
    std::vector<double> v(m.p.size());
    for (size_t i = 0; i < v.size(); ++i) { v[i] = g(m.p[i]); if (std::fabs(v[i]) < 1e-6) v[i] = 0; }
    // vertices close to the line move onto it
    std::vector<double> want(m.p.size(), 0.25);
    for (const Tri& t : m.t) for (int e = 0; e < 3; ++e) {
        const size_t a = size_t(t.v[e]), b = size_t(t.v[(e + 1) % 3]);
        if (v[a] * v[b] >= 0 || (where && !where((m.p[a] + m.p[b]) * 0.5))) continue;
        const double s = v[a] / (v[a] - v[b]);
        if (s < want[a]) want[a] = s;
        if (1 - s < want[b]) want[b] = 1 - s;
    }
    for (size_t i = 0; i < v.size(); ++i) if (want[i] < 0.25 && !m.hold[i]) {
        const V q = projectBoth(f, g, m.p[i]);
        if (std::fabs(g(q)) < 1e-5 && std::fabs(f(q)) < 1e-5 && len(q - m.p[i]) < 0.02) { m.p[i] = q; v[i] = 0; m.hold[i] = 1; }
    }
    std::unordered_map<uint64_t, int> made;
    auto split = [&](int a, int b) -> int {
        if (v[size_t(a)] * v[size_t(b)] >= 0) return -1;
        const uint64_t key = uint64_t(std::min(a, b)) << 32 | uint32_t(std::max(a, b));
        const auto it = made.find(key);
        if (it != made.end()) return it->second;
        if (a > b) std::swap(a, b);
        const V p = m.p[size_t(a)], q = m.p[size_t(b)];
        int r = -1;
        if (!where || where((p + q) * 0.5)) {
            double lo = 0, hi = 1; const bool s = v[size_t(a)] < 0;
            for (int i = 0; i < 24; ++i) { const double t = (lo + hi) / 2; ((g(lerp(p, q, t)) < 0) == s ? lo : hi) = t; }
            const V c = lerp(p, q, (lo + hi) / 2), d = projectBoth(f, g, c);
            r = m.add(len(d - c) < 0.5 * len(p - q) + 1e-4 ? d : project(f, c));
            m.hold.back() = 1;
            v.push_back(0);
        }
        made[key] = r;
        return r;
    };
    const std::vector<Tri> old = std::move(m.t);
    m.t.clear();
    for (const Tri& t : old) {
        int e[3], n = 0;
        for (int i = 0; i < 3; ++i) { e[i] = split(t.v[i], t.v[(i + 1) % 3]); n += e[i] >= 0; }
        if (n == 0) { m.t.push_back(t); continue; }
        if (n == 1) {
            const int i = e[0] >= 0 ? 0 : e[1] >= 0 ? 1 : 2, a = t.v[i], b = t.v[(i + 1) % 3], c = t.v[(i + 2) % 3];
            m.tri(a, e[i], c, t.label); m.tri(e[i], b, c, t.label);
            continue;
        }
        const int i = e[0] < 0 ? 2 : e[1] < 0 ? 0 : e[2] < 0 ? 1 : 0;       // the corner between the two cut edges
        const int a = t.v[i], b = t.v[(i + 1) % 3], c = t.v[(i + 2) % 3], ab = e[i], ca = e[(i + 2) % 3];
        m.tri(a, ab, ca, t.label);
        if (len(m.p[size_t(ab)] - m.p[size_t(c)]) < len(m.p[size_t(b)] - m.p[size_t(ca)])) { m.tri(ab, b, c, t.label); m.tri(ab, c, ca, t.label); }
        else { m.tri(ab, b, ca, t.label); m.tri(b, c, ca, t.label); }
    }
}
void relabel(Mesh& m, const std::function<int(V, int)>& f) {
    for (Tri& t : m.t) t.label = f((m.p[size_t(t.v[0])] + m.p[size_t(t.v[1])] + m.p[size_t(t.v[2])]) * (1.0 / 3), t.label);
}
void compact(Mesh& m) {
    std::vector<int> to(m.p.size(), -1);
    Mesh o;
    for (Tri& t : m.t) for (int& v : t.v) { int& k = to[size_t(v)]; if (k < 0) { k = o.add(m.p[size_t(v)]); o.hold.back() = m.hold[size_t(v)]; } v = k; }
    o.t = std::move(m.t);
    m = std::move(o);
}
Mesh take(const Mesh& m, const std::function<bool(int)>& which) {
    Mesh o; o.p = m.p; o.hold = m.hold;
    for (const Tri& t : m.t) if (which(t.label)) o.t.push_back(t);
    compact(o);
    return o;
}
void drop(Mesh& m, const std::function<bool(int)>& which) { m = take(m, [&](int l) { return !which(l); }); }
void append(Mesh& m, const Mesh& more) {
    const int n = int(m.p.size());
    m.p.insert(m.p.end(), more.p.begin(), more.p.end());
    m.hold.insert(m.hold.end(), more.hold.begin(), more.hold.end());
    for (Tri t : more.t) { for (int& v : t.v) v += n; m.t.push_back(t); }
}
void flip(Mesh& m) { for (Tri& t : m.t) std::swap(t.v[1], t.v[2]); }

// ---- thinning

void thin(Mesh& m, double error, const Field* f, double longest, size_t aim, double lineError) {
    if (lineError < 0) lineError = error;
    struct Q { double a[10] = {}; double w = 0;
        void plane(V n, double d, double k) { const double q[4] = {n.x, n.y, n.z, d}; int c = 0; for (int i = 0; i < 4; ++i) for (int j = i; j < 4; ++j) a[c++] += k * q[i] * q[j]; w += k; }
        void add(const Q& o) { for (int i = 0; i < 10; ++i) a[i] += o.a[i]; w += o.w; }
        double at(V p) const { return a[0] * p.x * p.x + 2 * a[1] * p.x * p.y + 2 * a[2] * p.x * p.z + 2 * a[3] * p.x + a[4] * p.y * p.y + 2 * a[5] * p.y * p.z + 2 * a[6] * p.y + a[7] * p.z * p.z + 2 * a[8] * p.z + a[9]; } };
    const size_t n = m.p.size();
    std::vector<std::vector<int>> of(n);
    std::vector<Q> q(n);
    std::vector<double> bent(n, 0);
    std::vector<int> stamp(n, 0);
    std::vector<V> normal(n);
    std::vector<uint8_t> gone(m.t.size(), 0);
    auto P = [&](int v) { return m.p[size_t(v)]; };
    auto face = [&](const int* v) { return cross(P(v[1]) - P(v[0]), P(v[2]) - P(v[0])); };
    for (size_t i = 0; i < m.t.size(); ++i) {
        const V c = face(m.t[i].v), u = unit(c); const double area = len(c) / 2;
        for (int v : m.t[i].v) { of[size_t(v)].push_back(int(i)); q[size_t(v)].plane(u, -dot(u, P(v)), area); normal[size_t(v)] += c; }
    }
    for (size_t i = 0; i < n; ++i) normal[i] = f && !of[i].empty() ? unit(gradient(*f, m.p[i])) : unit(normal[i]);
    // neighbours of a vertex: how many triangles share the edge, and whether it is a line
    struct Near { int v, count, label; bool line; };
    auto around = [&](int u, std::vector<Near>& o) {
        o.clear();
        for (int t : of[size_t(u)]) for (int w : m.t[size_t(t)].v) if (w != u) {
            bool found = false;
            for (Near& k : o) if (k.v == w) { found = true; ++k.count; if (k.label != m.t[size_t(t)].label) k.line = true; }
            if (!found) o.push_back({w, 1, m.t[size_t(t)].label, false});
        }
        for (Near& k : o) if (k.count != 2) k.line = true;
    };
    struct Move { double cost; int from, to, sa, sb; bool operator<(const Move& o) const { return cost > o.cost || (cost == o.cost && (from > o.from || (from == o.from && to > o.to))); } };
    std::priority_queue<Move> heap;
    std::vector<Near> a, b;
    auto offer = [&](int u) {
        around(u, a);
        int lines = 0; for (const Near& k : a) lines += k.line;
        if (lines != 0 && lines != 2) return;
        for (const Near& k : a) {
            if (lines && !k.line) continue;
            const V d = P(k.v) - P(u); const double l = dot(d, d);
            if (l > longest * longest) continue;
            Q s = q[size_t(u)]; s.add(q[size_t(k.v)]);
            double c = std::sqrt(std::max(0.0, s.at(P(k.v))) / std::max(s.w, 1e-18));
            if (c > error * 1.5) continue;
            if (lines) {
                int other = -1; for (const Near& z : a) if (z.line && z.v != k.v) other = z.v;
                if (other < 0) continue;
                const V e = P(k.v) - P(other); const double el = dot(e, e), t = el > 0 ? std::clamp(dot(P(u) - P(other), e) / el, 0.0, 1.0) : 0;
                const double off = len(P(u) - P(other) - e * t) + bent[size_t(u)];
                if (off > lineError || el > longest * longest) continue;
                c = std::max(c, off);
            }
            heap.push({c + 0.002 * std::sqrt(l), u, k.v, stamp[size_t(u)], stamp[size_t(k.v)]});
        }
    };
    for (size_t i = 0; i < n; ++i) if (!of[i].empty()) offer(int(i));
    size_t left = m.t.size();
    while (!heap.empty() && left > aim) {
        const Move x = heap.top(); heap.pop();
        const int u = x.from, v = x.to;
        if (stamp[size_t(u)] != x.sa || stamp[size_t(v)] != x.sb || of[size_t(u)].empty() || of[size_t(v)].empty()) continue;
        around(u, a); around(v, b);
        int common = 0, share = 0, lines = 0, other = -1;
        bool sameLine = false;
        for (const Near& k : a) { lines += k.line; if (k.line && k.v != v) other = k.v; if (k.v == v) { share = k.count; sameLine = k.line; } for (const Near& w : b) common += k.v == w.v; }
        if (share == 0 || common != share || (lines && !sameLine)) continue;
        bool ok = true;
        for (int t : of[size_t(u)]) {
            const Tri& T = m.t[size_t(t)];
            if (T.v[0] == v || T.v[1] == v || T.v[2] == v) continue;
            int w[3]; double was = 1; const V o = unit(face(T.v));
            for (int i = 0; i < 3; ++i) { w[i] = T.v[i] == u ? v : T.v[i]; was = std::min(was, dot(o, normal[size_t(T.v[i])])); }
            const V c = face(w); const double area = len(c), e0 = len(P(w[1]) - P(w[0])), e1 = len(P(w[2]) - P(w[1])), e2 = len(P(w[0]) - P(w[2])), e = std::max({e0, e1, e2});
            if (area < 1e-10 || area < 0.02 * e * e || e > longest) { const double a0 = len(face(T.v)); if (area < 1e-10 || e > longest || area / (e * e) < a0 / std::max(1e-12, std::max({sq(len(P(T.v[1]) - P(T.v[0]))), sq(len(P(T.v[2]) - P(T.v[1]))), sq(len(P(T.v[0]) - P(T.v[2])))}))) { ok = false; break; } }
            const V nn = c * (1 / area);
            if (dot(nn, o) < 0.5) { ok = false; break; }
            const double least = std::min(f ? 0.8 : 0.5, was - 0.02);
            for (int i = 0; i < 3 && ok; ++i) if (dot(nn, normal[size_t(w[i])]) < least) ok = false;
            if (ok && f) {
                const double most = error;
                if (std::fabs((*f)((P(w[0]) + P(w[1]) + P(w[2])) * (1.0 / 3))) > most) ok = false;
                for (int i = 0; i < 3 && ok; ++i) if (std::fabs((*f)((P(w[i]) + P(w[(i + 1) % 3])) * 0.5)) > most) ok = false;
            }
            if (!ok) break;
        }
        if (!ok) continue;
        if (lines && other >= 0) {
            const V e = P(v) - P(other); const double el = dot(e, e), t = el > 0 ? std::clamp(dot(P(u) - P(other), e) / el, 0.0, 1.0) : 0;
            const double off = len(P(u) - P(other) - e * t) + bent[size_t(u)];
            if (off > lineError) continue;
            bent[size_t(v)] = std::max(bent[size_t(v)], off); bent[size_t(other)] = std::max(bent[size_t(other)], off);
        }
        for (int t : of[size_t(u)]) {
            Tri& T = m.t[size_t(t)];
            if (T.v[0] == v || T.v[1] == v || T.v[2] == v) {
                gone[size_t(t)] = 1; --left;
                for (int w : T.v) if (w != u) { auto& l = of[size_t(w)]; l.erase(std::find(l.begin(), l.end(), t)); }
            } else { for (int& w : T.v) if (w == u) w = v; of[size_t(v)].push_back(t); }
        }
        of[size_t(u)].clear();
        q[size_t(v)].add(q[size_t(u)]);
        around(v, b);
        std::vector<int> again{v};
        for (const Near& k : b) again.push_back(k.v);
        for (int w : again) ++stamp[size_t(w)];
        for (int w : again) offer(w);
    }
    std::vector<Tri> t;
    for (size_t i = 0; i < m.t.size(); ++i) if (!gone[i]) t.push_back(m.t[i]);
    m.t = std::move(t);
    compact(m);
}

void sink(Mesh& m, const std::function<V(V)>& move, Mesh* walls) {
    std::vector<V> to(m.p.size());
    for (size_t i = 0; i < to.size(); ++i) to[i] = move(m.p[i]);
    if (walls) for (const auto& l : rims(m)) for (size_t i = 1; i < l.size(); ++i) {
        const V a = m.p[size_t(l[i - 1])], b = m.p[size_t(l[i])];
        if (a.x == 0 && b.x == 0) continue;      // the middle of the car is no rim
        const int q = walls->add(a), r = walls->add(b), s = walls->add(to[size_t(l[i])]), t = walls->add(to[size_t(l[i - 1])]);
        walls->quad(q, r, s, t);
    }
    m.p = std::move(to);
}

std::vector<std::vector<int>> rims(const Mesh& m) {
    std::map<std::pair<int, int>, int> e;
    for (const Tri& t : m.t) for (int i = 0; i < 3; ++i) ++e[{t.v[i], t.v[(i + 1) % 3]}];
    std::map<int, std::vector<int>> next; std::map<int, int> in;
    for (const auto& [k, c] : e) if (!e.count({k.second, k.first})) { next[k.first].push_back(k.second); ++in[k.second]; }
    std::vector<std::vector<int>> o;
    for (int pass = 0; pass < 2; ++pass) for (;;) {
        int s = -1;
        for (const auto& [v, l] : next) if (!l.empty() && (pass || in[v] == 0)) { s = v; break; }
        if (s < 0) break;
        std::vector<int> l{s};
        for (int v = s; !next[v].empty();) { const int w = next[v].back(); next[v].pop_back(); --in[w]; l.push_back(w); v = w; if (v == s) break; }
        o.push_back(l);
    }
    return o;
}

// ---- output

std::vector<Out::Corner>& Out::of(MaterialId m) {
    for (Group& g : groups) if (g.material == m) return g.c;
    groups.push_back({m, {}});
    return groups.back().c;
}
void Out::tri(MaterialId m, Corner a, Corner b, Corner c) {
    if (len(cross(b.p - a.p, c.p - a.p)) < 1e-9) return;
    auto& g = of(m); g.push_back(a); g.push_back(b); g.push_back(c);
}
size_t Out::triangles() const { size_t n = 0; for (const Group& g : groups) n += g.c.size() / 3; return n; }

Uv boxUv(double s) {
    return [s](V p, V n) -> std::array<double, 2> {
        const double x = std::fabs(n.x), y = std::fabs(n.y), z = std::fabs(n.z);
        if (y >= x && y >= z) return {p.z * s, p.x * s};
        if (x >= z) return {p.z * s, p.y * s};
        return {p.x * s, p.y * s};
    };
}
static void putTri(Out& o, MaterialId mat, const V* p, const V* n, const Uv& uv) {
    const V g = unit(cross(p[1] - p[0], p[2] - p[0]));
    Out::Corner c[3];
    for (int i = 0; i < 3; ++i) { c[i].p = p[i]; c[i].n = n[i]; if (uv) { const auto w = uv(p[i], g); c[i].u = w[0]; c[i].v = w[1]; } }
    o.tri(mat, c[0], c[1], c[2]);
}
void put(Out& o, const Mesh& m, MaterialId mat, const Field& f, const Uv& uv) {
    std::vector<V> n(m.p.size());
    std::vector<uint8_t> used(m.p.size(), 0);
    for (const Tri& t : m.t) for (int v : t.v) used[size_t(v)] = 1;
    for (size_t i = 0; i < n.size(); ++i) if (used[i]) { V g = gradient(f, m.p[i]); if (m.p[i].x == 0) g.x = 0; n[i] = unit(g); }
    for (const Tri& t : m.t) {
        V p[3], w[3];
        for (int i = 0; i < 3; ++i) { p[i] = m.p[size_t(t.v[i])]; w[i] = n[size_t(t.v[i])]; }
        const V g = cross(p[1] - p[0], p[2] - p[0]);
        if (dot(g, w[0] + w[1] + w[2]) < 0) for (V& k : w) k = -k;      // flipped meshes: the inside
        putTri(o, mat, p, w, uv);
    }
}
void put(Out& o, const Mesh& m, MaterialId mat, double crease, const Uv& uv) {
    std::vector<std::vector<int>> of(m.p.size());
    std::vector<V> g(m.t.size());
    for (size_t i = 0; i < m.t.size(); ++i) {
        const int* v = m.t[i].v;
        g[i] = cross(m.p[size_t(v[1])] - m.p[size_t(v[0])], m.p[size_t(v[2])] - m.p[size_t(v[0])]);
        for (int k = 0; k < 3; ++k) of[size_t(v[k])].push_back(int(i));
    }
    const double c = det::cos(crease);
    for (size_t i = 0; i < m.t.size(); ++i) {
        V p[3], n[3];
        for (int k = 0; k < 3; ++k) {
            const size_t v = size_t(m.t[i].v[k]);
            p[k] = m.p[v];
            for (int t : of[v]) if (dot(unit(g[size_t(t)]), unit(g[i])) >= c) n[k] += g[size_t(t)];
            n[k] = unit(n[k]);
        }
        putTri(o, mat, p, n, uv);
    }
}
void put(Out& o, const Out& from, const M3& r, V move, double s) {
    for (const Out::Group& g : from.groups) { auto& c = o.of(g.material); for (Out::Corner k : g.c) { k.p = r * (k.p * s) + move; k.n = r * k.n; c.push_back(k); } }
}
void mirror(Out& o, size_t) { put(o, mirrored(o), {}, {}); }
Out mirrored(const Out& o) {
    Out r = o;
    for (Out::Group& g : r.groups) for (size_t i = 0; i + 2 < g.c.size(); i += 3) {
        std::swap(g.c[i + 1], g.c[i + 2]);
        for (size_t k = i; k < i + 3; ++k) { g.c[k].p.x = -g.c[k].p.x; g.c[k].n.x = -g.c[k].n.x; }
    }
    return r;
}

// Turned bodies around Y: (r, a) -> (r sin, a, r cos). The profile goes up on the outside.
static void turned(Out& o, MaterialId m, const std::vector<Turned>& p, int sides, double u, double from, double to, bool aboutX) {
    const int n = int(p.size());
    std::vector<double> along(size_t(n), 0);
    for (int i = 1; i < n; ++i) along[size_t(i)] = along[size_t(i - 1)] + det::hypot(p[size_t(i)].r - p[size_t(i - 1)].r, p[size_t(i)].a - p[size_t(i - 1)].a);
    auto normal = [&](int i, int side) {   // of segment before (-1) or after (+1), smoothed if not sharp
        auto seg = [&](int k) { const Turned &a = p[size_t(k)], &b = p[size_t(k + 1)]; const double x = b.r - a.r, y = b.a - a.a, l = det::hypot(x, y); return std::array<double, 2>{l > 0 ? y / l : 0, l > 0 ? -x / l : 0}; };
        std::array<double, 2> s{0, 0};
        if (p[size_t(i)].sharp) s = side < 0 ? seg(i - 1) : seg(i);
        else { if (i > 0) { auto q = seg(i - 1); s[0] += q[0]; s[1] += q[1]; } if (i + 1 < n) { auto q = seg(i); s[0] += q[0]; s[1] += q[1]; } const double l = det::hypot(s[0], s[1]); if (l > 0) { s[0] /= l; s[1] /= l; } }
        return s;
    };
    auto corner = [&](int i, int k, int side) {
        const double t = from + (to - from) * k / sides, c = det::cos(t), s = det::sin(t);
        const auto q = normal(i, side); const Turned& w = p[size_t(i)];
        Out::Corner r;
        if (aboutX) { r.p = {w.a, w.r * c, w.r * s}; r.n = {q[1], q[0] * c, q[0] * s}; }
        else { r.p = {w.r * s, w.a, w.r * c}; r.n = {q[0] * s, q[1], q[0] * c}; }
        r.u = u * k / sides; r.v = w.v >= 0 ? w.v : along[size_t(i)];
        return r;
    };
    for (int i = 0; i + 1 < n; ++i) for (int k = 0; k < sides; ++k) o.quad(m, corner(i, k, 1), corner(i, k + 1, 1), corner(i + 1, k + 1, -1), corner(i + 1, k, -1));
}
void turnedX(Out& o, MaterialId m, const std::vector<Turned>& p, int sides, double u, double from, double to) { turned(o, m, p, sides, u, from, to, true); }
void turnedY(Out& o, MaterialId m, const std::vector<Turned>& p, int sides, double u) { turned(o, m, p, sides, u, 0, 2 * kPi, false); }

void tube(Out& o, MaterialId m, const std::vector<V>& line, double r, int sides, bool caps, double uv) {
    const size_t n = line.size();
    std::vector<std::vector<Out::Corner>> ring(n);
    V up = unit(line[1] - line[0]); V side = unit(std::fabs(up.y) < 0.9 ? cross(up, {0, 1, 0}) : cross(up, {1, 0, 0}));
    double along = 0;
    for (size_t i = 0; i < n; ++i) {
        const V a = i ? unit(line[i] - line[i - 1]) : unit(line[1] - line[0]), b = i + 1 < n ? unit(line[i + 1] - line[i]) : a, d = unit(a + b);
        const double wide = 1 / std::max(0.5, std::sqrt((1 + dot(a, b)) / 2));
        side = unit(side - d * dot(side, d)); const V w = cross(d, side);
        const V bend = unit(b - a); const bool bends = len(b - a) > 1e-6;
        if (i) along += len(line[i] - line[i - 1]);
        for (int k = 0; k <= sides; ++k) {
            const double t = 2 * kPi * k / sides; V q = side * det::cos(t) + w * det::sin(t);
            Out::Corner c; c.n = q;
            V off = q * r; if (bends) off += bend * (dot(off, bend) * (wide - 1));
            c.p = line[i] + off; c.u = along * uv; c.v = double(k) / sides * std::max(1.0, std::round(2 * kPi * r * uv));
            ring[i].push_back(c);
        }
    }
    for (size_t i = 0; i + 1 < n; ++i) for (size_t k = 0; k < size_t(sides); ++k) o.quad(m, ring[i][k], ring[i][k + 1], ring[i + 1][k + 1], ring[i + 1][k]);
    if (caps) for (int e = 0; e < 2; ++e) {
        const auto& g = e ? ring[n - 1] : ring[0]; const V d = e ? unit(line[n - 1] - line[n - 2]) : unit(line[0] - line[1]);
        for (size_t k = 1; k + 1 < size_t(sides); ++k) { Out::Corner a = g[0], b = g[k], c = g[k + 1]; a.n = b.n = c.n = d; if (e) o.tri(m, a, b, c); else o.tri(m, a, c, b); }
    }
}

void block(Out& o, MaterialId m, V centre, V half, double bevel, const M3& turn, int grain, double uv, double shift) {
    const double h[3] = {half.x, half.y, half.z};
    auto make = [&](const double* s, const double* n) {   // corner: place relative to the middle, normal
        Out::Corner c; c.p = centre + turn * V{s[0], s[1], s[2]}; c.n = unit(turn * V{n[0], n[1], n[2]});
        return c;
    };
    auto uvs = [&](Out::Corner& c, const double* s, int face) {
        const int a = (grain == face) ? (face + 1) % 3 : grain, b = 3 - face - a;
        c.u = s[a] * uv + shift; c.v = s[b] * uv + shift * 0.37 + (face + 1) * 0.21;
    };
    for (int f = 0; f < 3; ++f) for (int sg = -1; sg <= 1; sg += 2) {
        const int a = (f + 1) % 3, b = (f + 2) % 3;
        Out::Corner c[4];
        const int q[4][2] = {{-1, -1}, {1, -1}, {1, 1}, {-1, 1}};
        for (int i = 0; i < 4; ++i) {
            double s[3], n[3] = {0, 0, 0};
            s[f] = sg * h[f]; s[a] = q[i][0] * (h[a] - bevel); s[b] = q[i][1] * (h[b] - bevel);
            n[f] = sg; if (bevel > 0) { n[a] = q[i][0] * 0.18; n[b] = q[i][1] * 0.18; }
            c[i] = make(s, n); uvs(c[i], s, f);
        }
        if (sg > 0) o.quad(m, c[0], c[1], c[2], c[3]); else o.quad(m, c[3], c[2], c[1], c[0]);
        if (bevel <= 0 || sg < 0) continue;
    }
    if (bevel <= 0) return;
    for (int f = 0; f < 3; ++f) {   // the 12 cut edges run along axis f
        const int a = (f + 1) % 3, b = (f + 2) % 3;
        for (int sa = -1; sa <= 1; sa += 2) for (int sb = -1; sb <= 1; sb += 2) {
            Out::Corner c[4];
            for (int i = 0; i < 4; ++i) {
                const bool onA = i == 0 || i == 3; const int e = i < 2 ? -1 : 1;
                double s[3], n[3] = {0, 0, 0};
                s[f] = e * (h[f] - bevel); s[a] = sa * (h[a] - (onA ? 0 : bevel)); s[b] = sb * (h[b] - (onA ? bevel : 0));
                n[a] = onA ? sa : 0.18 * sa; n[b] = onA ? 0.18 * sb : sb; n[f] = 0.18 * e;
                c[i] = make(s, n); uvs(c[i], s, onA ? a : a);
            }
            if (sa * sb > 0) o.quad(m, c[0], c[1], c[2], c[3]); else o.quad(m, c[3], c[2], c[1], c[0]);
        }
    }
    for (int i = 0; i < 8; ++i) {   // and the 8 corners
        const int s[3] = {i & 1 ? 1 : -1, i & 2 ? 1 : -1, i & 4 ? 1 : -1};
        Out::Corner c[3];
        for (int f = 0; f < 3; ++f) { double q[3], n[3]; for (int k = 0; k < 3; ++k) { q[k] = s[k] * (h[k] - (k == f ? 0 : bevel)); n[k] = s[k] * (k == f ? 1 : 0.18); } c[f] = make(q, n); uvs(c[f], q, 0); }
        if (s[0] * s[1] * s[2] > 0) o.tri(m, c[0], c[1], c[2]); else o.tri(m, c[0], c[2], c[1]);
    }
}

void sticker(Out& o, MaterialId m, V c, double w, double h, const M3& a, double u0, double v0, double u1, double v1) {
    auto at = [&](double x, double y, double u, double v) { Out::Corner k; k.p = c + a.x * (x * w) + a.y * (y * h); k.n = a.z; k.u = u; k.v = v; return k; };
    o.quad(m, at(-1, -1, u0, v1), at(1, -1, u1, v1), at(1, 1, u1, v0), at(-1, 1, u0, v0));
}
void ribbon(Out& o, MaterialId m, const std::vector<V>& l, V across, double thick) {
    for (size_t i = 0; i + 1 < l.size(); ++i) {
        const V d = unit(l[i + 1] - l[i]), n = unit(cross(across, d)); const M3 r{unit(cross(d, n)), n, d};
        block(o, m, (l[i] + l[i + 1]) * 0.5, {len(across), thick, len(l[i + 1] - l[i]) / 2 + thick}, 0, r, 2, 4);
    }
}
Hull hullOf(const std::vector<V>& points) {
    Hull h; for (const V& p : points) { h.points.push_back(float(p.x)); h.points.push_back(float(p.y)); h.points.push_back(float(p.z)); }
    return h;
}

Hull fit(const std::vector<V>& p, int most) {
    std::vector<V> dirs{{1, 0, 0}, {-1, 0, 0}, {0, 1, 0}, {0, -1, 0}, {0, 0, 1}, {0, 0, -1}}, c;
    for (int i = 0; i < 600; ++i) { const double y = 1 - 2 * (i + 0.5) / 600, a = i * 2.39996322972865332, r = std::sqrt(1 - y * y); dirs.push_back({r * det::cos(a), y, r * det::sin(a)}); }
    // one after the other the corner that adds most
    std::vector<double> far(dirs.size(), -1e9), top(dirs.size(), -1e9); std::vector<size_t> who(dirs.size(), 0);
    for (size_t i = 0; i < dirs.size(); ++i) for (size_t k = 0; k < p.size(); ++k) if (dot(p[k], dirs[i]) > top[i]) { top[i] = dot(p[k], dirs[i]); who[i] = k; }
    while (int(c.size()) < most) {
        size_t b = 0; double miss = 0.002;
        for (size_t i = 0; i < dirs.size(); ++i) if (top[i] - far[i] > miss) { miss = top[i] - far[i]; b = i; }
        if (miss <= 0.002) break;
        c.push_back(p[who[b]]);
        for (size_t i = 0; i < dirs.size(); ++i) far[i] = std::max(far[i], dot(c.back(), dirs[i]));
    }
    return hullOf(c);
}

// ---- occlusion and packing

void occlude(std::vector<PartIn*> parts, const Occlusion& how, const std::vector<std::pair<const Out*, V>>& also) {
    std::vector<V> dirs;
    for (int i = 0; i < how.rays; ++i) { const double u = (i + 0.5) / how.rays, t = i * 2.39996322972865332, r = std::sqrt(u); dirs.push_back({r * det::cos(t), r * det::sin(t), std::sqrt(1 - u)}); }
    size_t most = 0; for (PartIn* p : parts) most = std::max(most, p->lods.size());
    for (size_t l = 0; l < most; ++l) {
        Bvh b;
        auto take = [&](const Out& o, V at) { for (const Out::Group& g : o.groups) { const float a = material(g.material).alpha; if (a < 1 || material(g.material).cutout) continue; for (size_t i = 0; i + 2 < g.c.size(); i += 3) { const V p = g.c[i].p + at, q = g.c[i + 1].p + at, r = g.c[i + 2].p + at; b.add({float(p.x), float(p.y), float(p.z)}, {float(q.x), float(q.y), float(q.z)}, {float(r.x), float(r.y), float(r.z)}, 0); } } };
        for (PartIn* p : parts) if (!p->lods.empty()) take(p->lods[std::min(l, p->lods.size() - 1)], p->pivot);
        for (const auto& [o, at] : also) take(*o, at);
        b.build();
        for (PartIn* p : parts) if (l < p->lods.size()) for (Out::Group& g : p->lods[l].groups) {
            std::unordered_map<std::string, double> known;
            for (Out::Corner& c : g.c) {
                const float key[6] = {float(c.p.x), float(c.p.y), float(c.p.z), float(c.n.x), float(c.n.y), float(c.n.z)};
                const std::string s(reinterpret_cast<const char*>(key), sizeof key);
                const auto it = known.find(s);
                if (it != known.end()) { c.ao = it->second; continue; }
                const V n = unit(c.n), a = unit(std::fabs(n.y) < 0.9 ? cross(n, {0, 1, 0}) : cross(n, {1, 0, 0})), d = cross(n, a), o = c.p + p->pivot + n * 0.004;
                double open = 0;
                for (const V& q : dirs) {
                    const V w = a * q.x + d * q.y + n * q.z;
                    double t = double(b.near({float(o.x), float(o.y), float(o.z)}, {float(w.x), float(w.y), float(w.z)}, float(how.reach)));
                    if (w.y < 0 && o.y > how.floor) t = std::min(t, (how.floor - o.y) / w.y);
                    open += std::sqrt(std::clamp(t / how.reach, 0.0, 1.0));
                }
                known[s] = c.ao = open / how.rays;
            }
        }
    }
}

void finish(Model& m, const std::vector<PartIn>& parts) {
    for (const PartIn& in : parts) {
        Part p; p.name = in.name; p.kind = in.kind;
        p.pivot[0] = float(in.pivot.x); p.pivot[1] = float(in.pivot.y); p.pivot[2] = float(in.pivot.z);
        p.places = in.places;
        V lo{1e9, 1e9, 1e9}, hi{-1e9, -1e9, -1e9};
        for (const Out& o : in.lods) for (const Out::Group& g : o.groups) for (const Out::Corner& c : g.c) {
            lo = {std::min(lo.x, c.p.x), std::min(lo.y, c.p.y), std::min(lo.z, c.p.z)}; hi = {std::max(hi.x, c.p.x), std::max(hi.y, c.p.y), std::max(hi.z, c.p.z)};
        }
        const V mid = (lo + hi) * 0.5; const double s = std::max({hi.x - lo.x, hi.y - lo.y, hi.z - lo.z, 1e-3}) / 2 * 1.0001;
        p.centre[0] = float(mid.x); p.centre[1] = float(mid.y); p.centre[2] = float(mid.z); p.scale = float(s);
        p.lo[0] = float(lo.x); p.lo[1] = float(lo.y); p.lo[2] = float(lo.z); p.hi[0] = float(hi.x); p.hi[1] = float(hi.y); p.hi[2] = float(hi.z);
        for (size_t l = 0; l < in.lods.size(); ++l) {
            Lod d; d.firstVertex = uint32_t(m.vertices.size()); d.error = l < in.errors.size() ? float(in.errors[l]) : 0;
            std::unordered_map<std::string, uint16_t> known;
            std::vector<const Out::Group*> g;
            for (const Out::Group& q : in.lods[l].groups) if (!q.c.empty()) g.push_back(&q);
            std::sort(g.begin(), g.end(), [](const Out::Group* a, const Out::Group* b) { const bool ta = material(a->material).alpha < 1, tb = material(b->material).alpha < 1; return ta != tb ? tb : a->material < b->material; });
            for (const Out::Group* q : g) {
                Range r{q->material, uint32_t(m.indices.size()), 0};
                for (size_t i = 0; i + 2 < q->c.size(); i += 3) {
                    // textures repeat: bring a triangle near 0
                    const double su = std::floor((q->c[i].u + q->c[i + 1].u + q->c[i + 2].u) / 3 / 8) * 8, sv = std::floor((q->c[i].v + q->c[i + 1].v + q->c[i + 2].v) / 3 / 8) * 8;
                    uint16_t id[3];
                    for (size_t k = 0; k < 3; ++k) {
                        const Out::Corner& c = q->c[i + k];
                        Vertex v{};
                        auto s16 = [](double x) { return int16_t(std::lround(std::clamp(x, -1.0, 1.0) * 32767)); };
                        v.p[0] = s16((c.p.x - mid.x) / s); v.p[1] = s16((c.p.y - mid.y) / s); v.p[2] = s16((c.p.z - mid.z) / s);
                        v.ao = s16(std::clamp(c.ao, 0.0, 1.0));
                        const V n = unit(c.n);
                        v.n[0] = int8_t(std::lround(n.x * 127)); v.n[1] = int8_t(std::lround(n.y * 127)); v.n[2] = int8_t(std::lround(n.z * 127)); v.n[3] = int8_t(std::lround(std::clamp(c.extra, 0.0, 1.0) * 127));
                        v.uv[0] = s16((c.u - su) / double(kUvSpan)); v.uv[1] = s16((c.v - sv) / double(kUvSpan));
                        const std::string key(reinterpret_cast<const char*>(&v), sizeof v);
                        const auto it = known.find(key);
                        if (it != known.end()) { id[k] = it->second; continue; }
                        if (known.size() >= 65535) { id[k] = 0; continue; }
                        id[k] = uint16_t(known.size()); known.emplace(key, id[k]); m.vertices.push_back(v);
                    }
                    const Vertex* v = m.vertices.data() + d.firstVertex;
                    double e[2][3]; for (int k = 0; k < 3; ++k) { e[0][k] = v[id[1]].p[k] - v[id[0]].p[k]; e[1][k] = v[id[2]].p[k] - v[id[0]].p[k]; }
                    if (len(cross({e[0][0], e[0][1], e[0][2]}, {e[1][0], e[1][1], e[1][2]})) < 0.5) continue;    // nothing left after rounding
                    for (uint16_t k : id) m.indices.push_back(k);
                    r.count += 3;
                }
                if (r.count) d.ranges.push_back(r);
            }
            d.vertices = uint32_t(m.vertices.size()) - d.firstVertex;
            p.lods.push_back(d);
        }
        m.parts.push_back(p);
    }
}

// ---- noise

static double lattice(int x, int y, int z, uint32_t s) { uint32_t h = uint32_t(x) * 374761393u + uint32_t(y) * 668265263u + uint32_t(z) * 2147483647u + s * 1274126177u; h = (h ^ (h >> 13)) * 1274126177u; h ^= h >> 16; return h / 2147483648.0 - 1; }
double noise(V p, uint32_t s) {
    const double fx = std::floor(p.x), fy = std::floor(p.y), fz = std::floor(p.z);
    const int x = int(fx), y = int(fy), z = int(fz);
    auto w = [](double t) { return t * t * t * (t * (t * 6 - 15) + 10); };
    const double u = w(p.x - fx), v = w(p.y - fy), t = w(p.z - fz);
    double r[2];
    for (int k = 0; k < 2; ++k) r[k] = lerp(lerp(lattice(x, y, z + k, s), lattice(x + 1, y, z + k, s), u), lerp(lattice(x, y + 1, z + k, s), lattice(x + 1, y + 1, z + k, s), u), v);
    return lerp(r[0], r[1], t);
}
double fbm(V p, int n, uint32_t s) { double a = 0.5, r = 0; for (int i = 0; i < n; ++i) { r += a * noise(p, s + uint32_t(i)); p = p * 2.03; a *= 0.5; } return r; }

}  // namespace models::kit
