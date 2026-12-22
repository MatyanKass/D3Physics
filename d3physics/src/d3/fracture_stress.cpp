// Forces inside a structure: conjugate gradients on rigid pieces joined by short beams.
#include <algorithm>

#include "fracture_impl.h"

namespace d3::phys::dim3 {

using namespace cut;

namespace {
inline V at3(const double* p) { return {p[0], p[1], p[2]}; }
inline void add3(double* p, V v) { p[0] += v.x; p[1] += v.y; p[2] += v.z; }
inline V mulS(const double* m, V v) { return {m[0] * v.x + m[3] * v.y + m[4] * v.z, m[3] * v.x + m[1] * v.y + m[5] * v.z, m[4] * v.x + m[5] * v.y + m[2] * v.z}; }
inline void mul66(const double* m, const double* v, double* out) {
    for (int i = 0; i < 6; ++i, m += 6) out[i] = m[0] * v[0] + m[1] * v[1] + m[2] * v[2] + m[3] * v[3] + m[4] * v[4] + m[5] * v[5];
}
// Inverse of a symmetric positive matrix; false if it is not.
bool invert66(const double* a, double* inv) {
    double l[6][6];
    for (int i = 0; i < 6; ++i)
        for (int j = 0; j <= i; ++j) {
            double s = a[i * 6 + j];
            for (int k = 0; k < j; ++k) s -= l[i][k] * l[j][k];
            if (i == j) { if (!(s > 1e-11 * a[i * 6 + i])) return false; l[i][i] = std::sqrt(s); }
            else l[i][j] = s / l[j][j];
        }
    double w[6][6] = {};  // inverse of l
    for (int i = 0; i < 6; ++i) {
        w[i][i] = 1 / l[i][i];
        for (int j = 0; j < i; ++j) { double s = 0; for (int k = j; k < i; ++k) s -= l[i][k] * w[k][j]; w[i][j] = s * w[i][i]; }
    }
    for (int i = 0; i < 6; ++i)
        for (int j = 0; j <= i; ++j) { double s = 0; for (int k = i; k < 6; ++k) s += w[k][i] * w[k][j]; inv[i * 6 + j] = inv[j * 6 + i] = s; }
    return true;
}
}  // namespace

void StressSolver::build(const std::vector<Piece>& pieces, const std::vector<Bond>& bonds, const std::vector<FractureMaterial>& mats, const std::vector<int32_t>* from) {
    const int n = int(pieces.size());
    std::vector<double> old;
    if (from && x_.size() > 0) old = x_;
    x_.assign(size_t(n) * 6, 0);
    if (!old.empty())
        for (int i = 0; i < n; ++i) {
            const int j = size_t(i) < from->size() ? (*from)[size_t(i)] : -1;
            if (j >= 0 && size_t(j) * 6 + 5 < old.size()) std::copy(&old[size_t(j) * 6], &old[size_t(j) * 6] + 6, &x_[size_t(i) * 6]);
        }
    n_ = n;
    f_.assign(size_t(n) * 6, 0);
    beams_.clear();
    bool held = false;
    for (size_t i = 0; i < bonds.size(); ++i) {
        const Bond& b = bonds[i];
        if (b.broken) continue;
        Beam m;
        m.a = b.a; m.b = b.b; m.bond = int(i);
        const V at = toV(b.at), nn = toV(b.n), t1 = toV(b.t1), t2 = cross(nn, t1);
        m.ra = at - toV(pieces[size_t(b.a)].center);
        m.rb = b.b >= 0 ? at - toV(pieces[size_t(b.b)].center) : V{};
        const double length = std::max(std::fabs(dot(m.ra, nn)) + std::fabs(dot(m.rb, nn)), 0.1 * std::sqrt(double(b.area)));
        const FractureMaterial& mat = mats[size_t(b.material)];
        const double e = std::max(1.0, double(mat.stiffness)) * double(b.stiff) / length;
        m.k = e * double(b.area);
        const double k1 = e * double(b.i1), k2 = e * double(b.i2), k3 = 0.4 * (k1 + k2);
        auto sum = [&](double V::*p, double V::*q) { return k1 * t1.*p * t1.*q + k2 * t2.*p * t2.*q + k3 * nn.*p * nn.*q; };
        m.rr[0] = sum(&V::x, &V::x); m.rr[1] = sum(&V::y, &V::y); m.rr[2] = sum(&V::z, &V::z);
        m.rr[3] = sum(&V::x, &V::y); m.rr[4] = sum(&V::x, &V::z); m.rr[5] = sum(&V::y, &V::z);
        held = held || b.b < 0;
        beams_.push_back(m);
    }
    first_.assign(size_t(n) + 1, 0);
    for (const Beam& m : beams_) { ++first_[size_t(m.a) + 1]; if (m.b >= 0) ++first_[size_t(m.b) + 1]; }
    for (int i = 0; i < n; ++i) first_[size_t(i) + 1] += first_[size_t(i)];
    item_.resize(size_t(first_[size_t(n)]));
    std::vector<int32_t> fill(first_.begin(), first_.end() - 1);
    for (size_t i = 0; i < beams_.size(); ++i) {
        item_[size_t(fill[size_t(beams_[i].a)]++)] = int32_t(i);
        if (beams_[i].b >= 0) item_[size_t(fill[size_t(beams_[i].b)]++)] = int32_t(i);
    }
    // from the supports outwards; the elimination goes the other way
    std::vector<int32_t> walk;
    rank_.assign(size_t(n), -1);
    walk.reserve(size_t(n));
    auto visit = [&](int i) { if (rank_[size_t(i)] < 0) { rank_[size_t(i)] = 0; walk.push_back(i); } };
    if (held) for (const Beam& m : beams_) if (m.b < 0) visit(m.a);
    size_t head = 0;
    for (int seed = 0; seed < n; ++seed) {
        if (walk.empty() || head == walk.size()) { if (size_t(walk.size()) == size_t(n)) break; if (rank_[size_t(seed)] >= 0) continue; visit(seed); }
        for (; head < walk.size(); ++head) {
            const int i = walk[head];
            for (int k = first_[size_t(i)]; k < first_[size_t(i) + 1]; ++k) {
                const Beam& m = beams_[size_t(item_[size_t(k)])];
                const int o = m.a == i ? m.b : m.a;
                if (o >= 0) visit(o);
            }
        }
    }
    order_.assign(walk.rbegin(), walk.rend());
    for (int i = 0; i < n; ++i) rank_[size_t(order_[size_t(i)])] = i;
    // Nothing holds it (a body in the air or on the ground): the loads balance, so any one piece may
    // be nailed down without feeling a force.
    if (!held && n > 0) {
        Beam m;
        m.a = order_.back(); m.b = -1; m.bond = -1;
        double k = 0;
        for (const Beam& o : beams_) k = std::max(k, o.k);
        m.k = k > 0 ? k : 1;
        const double r = m.k * 1e-2;
        for (double& v : m.rr) v = 0;
        m.rr[0] = m.rr[1] = m.rr[2] = r;
        beams_.push_back(m);
    }
    factor();
}

void StressSolver::factor() {
    inv_.assign(size_t(n_) * 36, 0);
    std::vector<double> diag(size_t(n_) * 36, 0);
    auto put = [&](int node, V r, const Beam& m) {
        // [ k I      -k [r]x ]        delta = u + w x r
        // [ k [r]x   rr - k [r]x[r]x ]
        double* d = &diag[size_t(node) * 36];
        const double k = m.k;
        d[0] += k; d[7] += k; d[14] += k;
        const double c[3][3] = {{0, -r.z, r.y}, {r.z, 0, -r.x}, {-r.y, r.x, 0}};
        for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) { d[i * 6 + 3 + j] -= k * c[i][j]; d[(3 + i) * 6 + j] += k * c[i][j]; }
        const double rr = dot(r, r), p[3] = {r.x, r.y, r.z};
        const double s[3][3] = {{m.rr[0], m.rr[3], m.rr[4]}, {m.rr[3], m.rr[1], m.rr[5]}, {m.rr[4], m.rr[5], m.rr[2]}};
        for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) d[(3 + i) * 6 + 3 + j] += s[i][j] + k * ((i == j ? rr : 0) - p[i] * p[j]);
    };
    for (const Beam& m : beams_) { put(m.a, m.ra, m); if (m.b >= 0) put(m.b, m.rb, m); }
    for (int i : order_) {
        double* d = &diag[size_t(i) * 36];
        double full[36];
        std::copy(d, d + 36, full);
        for (int k = first_[size_t(i)]; k < first_[size_t(i) + 1]; ++k) {
            const Beam& m = beams_[size_t(item_[size_t(k)])];
            const int j = m.a == i ? m.b : m.a;
            if (j < 0 || rank_[size_t(j)] > rank_[size_t(i)]) continue;
            const V ri = m.a == i ? m.ra : m.rb, rj = m.a == i ? m.rb : m.ra;
            for (int c = 0; c < 6; ++c) {  // K_ij inv(D_j) K_ji, column by column
                double e[6] = {}, w[6] = {}, s[6];
                e[c] = 1;
                const V u = (at3(e) + cross(at3(e + 3), ri)) * -m.k;
                add3(w, u); add3(w + 3, cross(rj, u) - mulS(m.rr, at3(e + 3)));
                mul66(&inv_[size_t(j) * 36], w, s);
                const V q = (at3(s) + cross(at3(s + 3), rj)) * -m.k, t = cross(ri, q) - mulS(m.rr, at3(s + 3));
                d[0 + c] -= q.x; d[6 + c] -= q.y; d[12 + c] -= q.z; d[18 + c] -= t.x; d[24 + c] -= t.y; d[30 + c] -= t.z;
            }
        }
        for (int a = 0; a < 6; ++a) for (int b = 0; b < a; ++b) d[a * 6 + b] = d[b * 6 + a] = 0.5 * (d[a * 6 + b] + d[b * 6 + a]);
        double* inv = &inv_[size_t(i) * 36];
        // too much was taken away (only possible with loops): leave the piece as it is
        if (!invert66(d, inv) && !invert66(full, inv)) {
            for (int a = 0; a < 36; ++a) inv[a] = 0;
            for (int a = 0; a < 6; ++a) inv[a * 7] = full[a * 7] > 0 ? 1 / full[a * 7] : 1;
        }
    }
}

void StressSolver::multiply(const std::vector<double>& x, std::vector<double>& y) const {
    std::fill(y.begin(), y.end(), 0.0);
    for (const Beam& m : beams_) {
        const double* a = &x[size_t(m.a) * 6];
        V d = -(at3(a) + cross(at3(a + 3), m.ra)), w = -at3(a + 3);
        if (m.b >= 0) { const double* b = &x[size_t(m.b) * 6]; d += at3(b) + cross(at3(b + 3), m.rb); w += at3(b + 3); }
        const V f = d * m.k, t = mulS(m.rr, w);
        double* ya = &y[size_t(m.a) * 6];
        add3(ya, -f); add3(ya + 3, -(cross(m.ra, f) + t));
        if (m.b >= 0) { double* yb = &y[size_t(m.b) * 6]; add3(yb, f); add3(yb + 3, cross(m.rb, f) + t); }
    }
}

void StressSolver::precondition(const std::vector<double>& r, std::vector<double>& z) const {
    auto pull = [&](int i, bool earlier, double* s) {  // s -= K_ij z_j over the neighbours on one side
        for (int k = first_[size_t(i)]; k < first_[size_t(i) + 1]; ++k) {
            const Beam& m = beams_[size_t(item_[size_t(k)])];
            const bool isA = m.a == i;
            const int j = isA ? m.b : m.a;
            if (j < 0 || (rank_[size_t(j)] < rank_[size_t(i)]) != earlier) continue;
            const double* zj = &z[size_t(j) * 6];
            const V w = at3(zj + 3), q = (at3(zj) + cross(w, isA ? m.rb : m.ra)) * m.k;
            add3(s, q);
            add3(s + 3, cross(isA ? m.ra : m.rb, q) + mulS(m.rr, w));
        }
    };
    for (int i : order_) {
        double s[6];
        std::copy(&r[size_t(i) * 6], &r[size_t(i) * 6] + 6, s);
        pull(i, true, s);
        mul66(&inv_[size_t(i) * 36], s, &z[size_t(i) * 6]);
    }
    for (size_t k = order_.size(); k-- > 0;) {
        const int i = order_[k];
        double s[6] = {}, t[6];
        pull(i, false, s);
        mul66(&inv_[size_t(i) * 36], s, t);
        for (int c = 0; c < 6; ++c) z[size_t(i) * 6 + size_t(c)] += t[c];
    }
}

void StressSolver::start() {
    const size_t n = size_t(n_) * 6;
    r_.assign(n, 0); z_.assign(n, 0); p_.assign(n, 0); q_.assign(n, 0);
    solved_ = false;
    iterations_ = 0;
    // how large the loads are, measured the way the error is
    precondition(f_, z_);
    start_ = 0;
    for (size_t i = 0; i < n; ++i) start_ += f_[i] * z_[i];
    multiply(x_, q_);
    for (size_t i = 0; i < n; ++i) r_[i] = f_[i] - q_[i];
    precondition(r_, z_);
    rz_ = 0;
    for (size_t i = 0; i < n; ++i) rz_ += r_[i] * z_[i];
    if (rz_ > start_) {  // the old answer is worse than none
        std::fill(x_.begin(), x_.end(), 0.0);
        r_ = f_;
        precondition(r_, z_);
        rz_ = start_;
    }
    p_ = z_;
    solved_ = !(start_ > 0) || rz_ <= 1e-6 * start_;
}

int StressSolver::iterate(int most) {
    const size_t n = size_t(n_) * 6;
    int done = 0;
    while (!solved_ && done < most) {
        multiply(p_, q_);
        double pq = 0;
        for (size_t i = 0; i < n; ++i) pq += p_[i] * q_[i];
        if (!(pq > 0)) { solved_ = true; break; }
        const double a = rz_ / pq;
        for (size_t i = 0; i < n; ++i) { x_[i] += a * p_[i]; r_[i] -= a * q_[i]; }
        precondition(r_, z_);
        double rz = 0;
        for (size_t i = 0; i < n; ++i) rz += r_[i] * z_[i];
        const double b = rz / rz_;
        rz_ = rz;
        for (size_t i = 0; i < n; ++i) p_[i] = z_[i] + b * p_[i];
        ++done;
        ++iterations_;
        solved_ = rz_ <= 1e-6 * start_ || iterations_ > 4 * n_ + 50;
    }
    return done;
}

void StressSolver::evaluate(std::vector<Bond>& bonds, const std::vector<FractureMaterial>& mats, float strength) const {
    for (const Beam& m : beams_) {
        if (m.bond < 0) continue;
        Bond& b = bonds[size_t(m.bond)];
        const double* xa = &x_[size_t(m.a) * 6];
        V d = -(at3(xa) + cross(at3(xa + 3), m.ra)), w = -at3(xa + 3);
        if (m.b >= 0) { const double* xb = &x_[size_t(m.b) * 6]; d += at3(xb) + cross(at3(xb + 3), m.rb); w += at3(xb + 3); }
        const V f = d * m.k, t = mulS(m.rr, w), n = toV(b.n), t1 = toV(b.t1), t2 = cross(n, t1);  // on piece a
        const double area = double(b.area), pull = dot(f, n) / area;
        const double bend = std::fabs(dot(t, t1)) * double(b.c1) / double(b.i1) + std::fabs(dot(t, t2)) * double(b.c2) / double(b.i2);
        const V side = f - n * dot(f, n);
        const double c = std::sqrt(double(b.c1) * double(b.c1) + double(b.c2) * double(b.c2));
        const double shear = len(side) / area + std::fabs(dot(t, n)) * c / (double(b.i1) + double(b.i2));
        const FractureMaterial& mat = mats[size_t(b.material)];
        const double k = double(strength) * double(b.strength) * double(b.health);
        const double grip = 0.6 * std::max(0.0, -pull);  // pressed surfaces also hold by friction
        double load = (pull + bend) / (k * double(mat.tension));
        load = std::max(load, (bend - pull) / (k * double(mat.compression)));
        load = std::max(load, shear / (k * double(mat.shear) + grip));
        b.load = float(load);
    }
}

size_t StressSolver::bytes() const {
    return beams_.capacity() * sizeof(Beam) + (order_.capacity() + rank_.capacity() + first_.capacity() + item_.capacity()) * 4 +
           (inv_.capacity() + x_.capacity() + r_.capacity() + z_.capacity() + p_.capacity() + q_.capacity() + f_.capacity()) * 8;
}

}  // namespace d3::phys::dim3
