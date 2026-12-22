// The solver of ParticleMatter: neighbour lists, pressures, shear stresses, bonds.
//
// The density error at the predicted place is made linear there (the coefficients c of the pairs are kept), so
// one iteration is two walks over the lists: displacements from stresses (spread) and stresses from
// displacements (correct), a projected Jacobi iteration on a symmetric system. The strain is the exact
// transpose of the force, with the corrected gradient L: a rigid turn makes no stress, and stresses make no
// momentum and no spin.
#include "particles3d_impl.h"

#include <algorithm>
#include <cmath>

#include "simd_more.h"

namespace d3::phys::dim3 {
using namespace simd;

void ParticleMatter::Data::buildLists() {
    const int m = int(cells.size()) - 1;
    constexpr int kGrain = 24;  // cells
    const size_t count = size_t((m + kGrain - 1) / kGrain);
    if (chunks.size() < count) chunks.resize(count);
    float inv[256];
    bool carries[256];
    for (size_t k = 0; k < matters.size(); ++k) { inv[k] = kRef / matters[k].density; carries[k] = matters[k].solid(); }
    for (int i = 0; i < n; ++i) w[size_t(i)] = inv[mat[size_t(i)]];
    for (int k = 0; k < 4; ++k) w[size_t(n + k)] = 0;
    const F4 k3 = splat(3 / (h * rest)), ih = splat(1 / h), h2 = splat(h * h), one = splat(1.0f), tiny = splat(1e-10f * h * h);
    runner().chunks(m, kGrain, [&](int ci, int b, int e, int) {
        Chunk& out = chunks[size_t(ci)];
        out.near.clear(); out.c.clear();
        out.pairs = 0; out.solid = false;
        int32_t at[9];
        for (int r = 0; r < 9; ++r) {
            const uint32_t from = cells[size_t(b)].key + uint32_t((r / 3 - 1) * (1 << 21) + (r % 3 - 1) * (1 << 11) - 1);
            at[r] = int32_t(std::lower_bound(cells.begin(), cells.end() - 1, from, [](const Cell& c, uint32_t v) { return c.key < v; }) - cells.begin());
        }
        for (int c = b; c < e; ++c) {
            const int i0 = cells[size_t(c)].start, i1 = cells[size_t(c) + 1].start;
            out.candidates.clear();
            int last = -4;
            for (int r = 0; r < 9; ++r) {
                const uint32_t from = cells[size_t(c)].key + uint32_t((r / 3 - 1) * (1 << 21) + (r % 3 - 1) * (1 << 11) - 1);
                while (cells[size_t(at[r])].key < from) ++at[r];
                int q = at[r];
                while (cells[size_t(q)].key <= from + 2) ++q;
                if (q == at[r]) continue;
                for (int j = std::max(cells[size_t(at[r])].start & ~3, last + 4); j < cells[size_t(q)].start; j += 4) { out.candidates.push_back(j); last = j; }
            }
            if (asleep[size_t(i0)]) { for (int i = i0; i < i1; ++i) { first[size_t(i)] = int32_t(out.near.size()); blocks[size_t(i)] = 0; } continue; }
            const size_t nc = out.candidates.size();
            for (int i = i0; i < i1; ++i) {
                const size_t p = size_t(i);
                const size_t base = out.near.size();
                out.near.resize(base + nc);
                int32_t* near = out.near.data() + base;
                const F4 xi = splat(x[p]), yi = splat(y[p]), zi = splat(z[p]);
                size_t k = 0;
                for (size_t t = 0; t < nc; ++t) {
                    const int32_t j = out.candidates[t];
                    const F4 ex = xi - loadu(&x[size_t(j)]), ey = yi - loadu(&y[size_t(j)]), ez = zi - loadu(&z[size_t(j)]);
                    near[k] = j;
                    k += any(ex * ex + ey * ey + ez * ez < h2) ? 1 : 0;
                }
                out.near.resize(base + k);
                first[p] = int32_t(base); blocks[p] = int32_t(k);
                out.c.resize((base + k) * 4);
                float* co = out.c.data() + base * 4;
                F4 rho = zero(), moment = zero(), gx = zero(), gy = zero(), gz = zero(), d2 = zero();
                F4 xx = zero(), yy = zero(), zz = zero(), xy = zero(), xz = zero(), yz = zero();
                int pairs = 0;
                const F4 more = splat(1 + lost[p]);
                for (size_t t = 0; t < k; ++t) {
                    const size_t j = size_t(near[t]);
                    const F4 ex = xi - loadu(&x[j]), ey = yi - loadu(&y[j]), ez = zi - loadu(&z[j]);
                    const F4 r2 = ex * ex + ey * ey + ez * ez;
                    const F4 r = sqrt(max(r2, tiny));
                    const F4 u = max(zero(), one - r * ih), u2 = u * u;
                    rho += u2 * u;
                    const F4 cc = maskz(r2 > tiny, k3 * u2 / r) * (more + loadu(&lost[j]));
                    storeu(co + t * 4, cc);
                    { const int b4 = bits(cc > zero()); pairs += (b4 & 1) + (b4 >> 1 & 1) + (b4 >> 2 & 1) + (b4 >> 3); }
                    gx += cc * ex; gy += cc * ey; gz += cc * ez;
                    d2 += loadu(&w[j]) * cc * cc * r2;
                    moment += cc * r2;
                    if (solids) { const F4 cx = cc * ex, cy = cc * ey; xx += cx * ex; yy += cy * ey; zz += cc * ez * ez; xy += cx * ey; xz += cx * ez; yz += cy * ez; }
                }
                out.pairs += pairs;
                err[p] = hsum(rho) / rest - 1;
                dense[p] = err[p] + 1;
                px[p] = hsum(gx); py[p] = hsum(gy); pz[p] = hsum(gz);
                diag[p] = hsum(d2);
                // true pressure / lam here; what walls take away is made up for as in `lost`
                bears[p] = clampf(hsum(moment) * (1.0f / 3) * (1 + 2 / lossGain * lost[p]), 0.5f * carry, 2 * carry);
                if (solids) {
                    bool any = carries[mat[p]];
                    for (size_t t = 0; t < k && !any; ++t) for (int q = 0; q < 4; ++q) if (near[t] + q < n) any |= carries[mat[size_t(near[t] + q)]];
                    out.solid |= any;
                    if (carries[mat[p]]) {
                        // inverse of the second moment, held back where there are too few neighbours
                        const float small = 0.15f * carry;
                        const float a = hsum(xx) + small, bb = hsum(yy) + small, cc = hsum(zz) + small, d = hsum(xy), ee = hsum(xz), f = hsum(yz);
                        const float A = bb * cc - f * f, B = ee * f - d * cc, C = d * f - ee * bb;
                        const float det = a * A + d * B + ee * C, id_ = det > 1e-9f ? 1 / det : 0;
                        L[0][p] = A * id_; L[1][p] = (a * cc - ee * ee) * id_; L[2][p] = (a * bb - d * d) * id_;
                        L[3][p] = B * id_; L[4][p] = C * id_; L[5][p] = (d * ee - a * f) * id_;
                    }
                }
            }
        }
    });
    int64_t pairs = 0;
    int awake = 0;
    for (size_t c = 0; c < count; ++c) pairs += chunks[c].pairs;
    for (int i = 0; i < n; ++i) awake += !asleep[size_t(i)];
    stats.neighbours = awake ? float(double(pairs) / double(awake)) : 0;
}

namespace {
// S * L for one particle; asleep: L is not known, take the one of a full neighbourhood
inline void turnStress(ParticleMatter::Data& d, size_t i) {
    const float xx = d.s[0][i], yy = d.s[1][i], zz = d.s[2][i], xy = d.s[3][i], xz = d.s[4][i], yz = d.s[5][i];
    if (d.asleep[i]) {
        const float k = 1 / d.carry;
        const float v[9] = {xx * k, xy * k, xz * k, xy * k, yy * k, yz * k, xz * k, yz * k, zz * k};
        for (int q = 0; q < 9; ++q) d.T[q][i] = v[q];
        return;
    }
    const float a = d.L[0][i], b = d.L[1][i], c = d.L[2][i], e = d.L[3][i], f = d.L[4][i], g = d.L[5][i];
    d.T[0][i] = xx * a + xy * e + xz * f; d.T[1][i] = xx * e + xy * b + xz * g; d.T[2][i] = xx * f + xy * g + xz * c;
    d.T[3][i] = xy * a + yy * e + yz * f; d.T[4][i] = xy * e + yy * b + yz * g; d.T[5][i] = xy * f + yy * g + yz * c;
    d.T[6][i] = xz * a + yz * e + zz * f; d.T[7][i] = xz * e + yz * b + zz * g; d.T[8][i] = xz * f + yz * g + zz * c;
}
}  // namespace

// Where the stresses push the particles; then the walls have the last word.
void ParticleMatter::Data::spread(bool, float dt) {
    const int m = int(cells.size()) - 1;
    const float hard = hardAt * desc.spacing, volume = desc.spacing * desc.spacing * desc.spacing;
    runner().chunks(m, 24, [&](int ci, int b, int e, int) {
        Chunk& ch = chunks[size_t(ci)];
        for (Push& q : ch.sums) { q.p = q.l = {}; q.weight = 0; }
        for (int i = cells[size_t(b)].start; i < cells[size_t(e)].start; ++i) {
            const size_t p = size_t(i);
            if (asleep[p]) { px[p] = py[p] = pz[p] = 0; continue; }
            const F4 xi = splat(x[p]), yi = splat(y[p]), zi = splat(z[p]), li = splat(lam[p]);
            F4 sx = zero(), sy = zero(), sz = zero();
            const int32_t* near = ch.near.data() + first[p];
            const float* co = ch.c.data() + size_t(first[p]) * 4;
            const int k = blocks[p];
            if (!ch.solid) {
                for (int t = 0; t < k; ++t) {
                    const size_t j = size_t(near[t]);
                    const F4 f = (li + loadu(&lam[j])) * loadu(co + t * 4);
                    sx += f * (xi - loadu(&x[j])); sy += f * (yi - loadu(&y[j])); sz += f * (zi - loadu(&z[j]));
                }
            } else {
                F4 t0[9];
                for (int q = 0; q < 9; ++q) t0[q] = splat(T[q][p]);
                for (int t = 0; t < k; ++t) {
                    const size_t j = size_t(near[t]);
                    const F4 c = loadu(co + t * 4), l = li + loadu(&lam[j]);
                    const F4 ex = c * (xi - loadu(&x[j])), ey = c * (yi - loadu(&y[j])), ez = c * (zi - loadu(&z[j]));
                    sx += l * ex - (t0[0] + loadu(&T[0][j])) * ex - (t0[1] + loadu(&T[1][j])) * ey - (t0[2] + loadu(&T[2][j])) * ez;
                    sy += l * ey - (t0[3] + loadu(&T[3][j])) * ex - (t0[4] + loadu(&T[4][j])) * ey - (t0[5] + loadu(&T[5][j])) * ez;
                    sz += l * ez - (t0[6] + loadu(&T[6][j])) * ex - (t0[7] + loadu(&T[7][j])) * ey - (t0[8] + loadu(&T[8][j])) * ez;
                }
            }
            Vec3 at{hsum(sx), hsum(sy), hsum(sz)};
            if (jelly && matters[mat[p]].stiffness > 0) {
                const Bond* bond = &bonds[size_t(id[p]) * kBonds];
                for (int q = 0; q < kBonds; ++q) {
                    if (bond[q].to < 0) continue;
                    const size_t j = size_t(where[size_t(bond[q].to)]);
                    const Vec3 d{x[p] - x[j], y[p] - y[j], z[p] - z[j]};
                    const float l2 = lengthSq(d);
                    if (l2 > 0) at -= d * (bond[q].pull / std::sqrt(l2));
                }
            }
            at = at * w[p];
            const int touching = touchCount[p];
            if (touching) {
                const Vec3 u{vx[p] * dt, vy[p] * dt, vz[p] * dt};
                const Touch* touch = &ch.touches[size_t(touchFirst[p])];
                const float mass = volume * kRef / w[p];
                float normal[kMaxPlanes] = {};
                Vec3 got[kMaxPlanes], slip[kMaxPlanes];
                for (int q = 0; q < touching; ++q) {
                    const Touch& a = touch[q];
                    slip[q] = a.slide;
                    if (a.partner >= 0) { const Partner& body = partners[size_t(partnerOf[size_t(a.body)])]; slip[q] += (body.dv + cross(body.dw, a.arm)) * dt; }
                    got[q] = a.press * (maxf(0, lam[p]) * mirror * w[p]);
                    normal[q] = maxf(0, dot(got[q], a.n));
                    at += got[q];
                }
                for (int round = 0; round < (touching > 1 ? 3 : 1); ++round)
                    for (int q = 0; q < touching; ++q) {
                        const Touch& a = touch[q];
                        const float into = hard - a.gap - dot(a.n, at - (slip[q] - a.slide));
                        if (into > 0) { at += a.n * into; got[q] += a.n * into; normal[q] += into; }
                        if (a.mu > 0 && round == 0 && normal[q] > 0 && a.gap < desc.spacing) {  // only the layer that touches rubs
                            Vec3 t = u + at - slip[q];
                            t = t - a.n * dot(a.n, t);
                            const float way = length(t), most = a.mu * normal[q];
                            if (way > 1e-12f) { const Vec3 stop = t * -(way <= most ? 1.0f : most / way); at += stop; got[q] += stop; }
                        }
                    }
                for (int q = 0; q < touching; ++q)
                    if (touch[q].partner >= 0) {
                        Push& sum = ch.sums[size_t(touch[q].partner)];
                        const Vec3 impulse = got[q] * (-mass / dt);
                        sum.p += impulse; sum.l += cross(touch[q].arm, impulse);
                        if (normal[q] > 0) sum.weight += mass;
                    }
            }
            px[p] = at.x; py[p] = at.y; pz[p] = at.z;
        }
    });
    // bodies, in the order of the chunks
    for (Partner& q : partners) { q.push = q.spin = {}; q.weight = 0; }
    for (size_t c = 0; c < size_t((m + 23) / 24); ++c)
        for (const Push& s : chunks[c].sums) { Partner& q = partners[size_t(partnerOf[size_t(s.body)])]; q.push += s.p; q.spin += s.l; q.weight += s.weight; }
    for (Partner& q : partners) {
        const float share = 1 / (1 + 1.5f * q.weight * q.invMass);  // light bodies follow slowly, or they would overshoot
        q.dv += (q.push * q.invMass - q.dv) * share;
        q.dw += (mul(q.invI, q.spin) - q.dw) * share;
    }
}

void ParticleMatter::Data::correct(float omega, float beta, float dt) {
    const int m = int(cells.size()) - 1;
    struct Rule { float yield, friction, thick, tension; bool carries; };
    Rule rules[256];
    const float unit = dt * dt / kRef;
    for (size_t k = 0; k < matters.size(); ++k) {
        const Matter& a = matters[k];
        rules[k] = {a.cohesion * unit * 1.41421356f, a.friction * 1.41421356f, 2 * a.viscosity * dt / kRef, a.tension * unit / carry, a.solid()};
    }
    runner().chunks(m, 24, [&](int ci, int b, int e, int) {
        Chunk& ch = chunks[size_t(ci)];
        ch.error = 0; ch.pressed = 0;
        for (int i = cells[size_t(b)].start; i < cells[size_t(e)].start; ++i) {
            const size_t p = size_t(i);
            if (asleep[p]) continue;
            const Rule& rule = rules[mat[p]];
            const F4 xi = splat(x[p]), yi = splat(y[p]), zi = splat(z[p]), ax = splat(px[p]), ay = splat(py[p]), az = splat(pz[p]);
            const int32_t* near = ch.near.data() + first[p];
            const float* co = ch.c.data() + size_t(first[p]) * 4;
            const int k = blocks[p];
            F4 sum = zero();
            float v[9] = {};  // gradient of the displacement, only for what carries shear
            if (!rule.carries) {
                for (int t = 0; t < k; ++t) {
                    const size_t j = size_t(near[t]);
                    sum += loadu(co + t * 4) * ((xi - loadu(&x[j])) * (ax - loadu(&px[j])) + (yi - loadu(&y[j])) * (ay - loadu(&py[j])) + (zi - loadu(&z[j])) * (az - loadu(&pz[j])));
                }
            } else {
                F4 g[9];
                for (F4& q : g) q = zero();
                const F4 vxi = splat(vx[p]), vyi = splat(vy[p]), vzi = splat(vz[p]), step = splat(dt);
                for (int t = 0; t < k; ++t) {
                    const size_t j = size_t(near[t]);
                    const F4 c = loadu(co + t * 4);
                    const F4 ex = c * (xi - loadu(&x[j])), ey = c * (yi - loadu(&y[j])), ez = c * (zi - loadu(&z[j]));
                    F4 ux = ax - loadu(&px[j]), uy = ay - loadu(&py[j]), uz = az - loadu(&pz[j]);
                    sum += ex * ux + ey * uy + ez * uz;
                    ux += step * (vxi - loadu(&vx[j])); uy += step * (vyi - loadu(&vy[j])); uz += step * (vzi - loadu(&vz[j]));
                    g[0] += ux * ex; g[1] += ux * ey; g[2] += ux * ez;
                    g[3] += uy * ex; g[4] += uy * ey; g[5] += uy * ez;
                    g[6] += uz * ex; g[7] += uz * ey; g[8] += uz * ez;
                }
                for (int q = 0; q < 9; ++q) v[q] = hsum(g[q]);
            }
            float now = err[p] - hsum(sum);
            const Vec3 at{px[p], py[p], pz[p]};
            for (int q = 0; q < touchCount[p]; ++q) {
                const Touch& a = ch.touches[size_t(touchFirst[p] + q)];
                Vec3 way = at;
                if (a.partner >= 0) { const Partner& body = partners[size_t(partnerOf[size_t(a.body)])]; way -= (body.dv + cross(body.dw, a.arm)) * dt; }
                now -= mirror * dot(a.press, way);  // the transpose of the push, or energy would not balance
            }
            const float before = lam[p];
            const float value = maxf(-rule.tension, before + omega * now * diag[p]);
            if (value > 0) { ch.error += double(std::fabs(now)); ++ch.pressed; }
            lam[p] = maxf(-rule.tension, value + beta * (value - last[p]));  // Nesterov: goes on in the same direction
            last[p] = value;
            if (!rule.carries) continue;
            const float l0 = L[0][p], l1 = L[1][p], l2 = L[2][p], l3 = L[3][p], l4 = L[4][p], l5 = L[5][p];
            const float gxx = v[0] * l0 + v[1] * l3 + v[2] * l4, gxy = v[0] * l3 + v[1] * l1 + v[2] * l5, gxz = v[0] * l4 + v[1] * l5 + v[2] * l2;
            const float gyx = v[3] * l0 + v[4] * l3 + v[5] * l4, gyy = v[3] * l3 + v[4] * l1 + v[5] * l5, gyz = v[3] * l4 + v[4] * l5 + v[5] * l2;
            const float gzx = v[6] * l0 + v[7] * l3 + v[8] * l4, gzy = v[6] * l3 + v[7] * l1 + v[8] * l5, gzz = v[6] * l4 + v[7] * l5 + v[8] * l2;
            const float third = (gxx + gyy + gzz) * (1.0f / 3);
            const float strain[6] = {gxx - third, gyy - third, gzz - third, 0.5f * (gxy + gyx), 0.5f * (gxz + gzx), 0.5f * (gyz + gzy)};
            const float gain = shearGain[p];
            float next[6], size = 0;
            for (int q = 0; q < 6; ++q) {
                next[q] = s[q][p] + gain * strain[q];
                size += (q < 3 ? 1.0f : 2.0f) * next[q] * next[q];
            }
            size = std::sqrt(size);
            // Up to the yield stress a solid; what is above it relaxes to viscosity * rate (Bingham).
            const float yield = rule.yield + rule.friction * bears[p] * maxf(0, minf(calm[p], 4 * lam[p]));
            const float f = size > yield ? (yield + (size - yield) * rule.thick / (rule.thick + gain + 1e-20f)) / size : 1;
            // what holds is calmed like a solid, what flows is not
            firm[p] = yield > 0 ? clampf(1 - firmness * (size - yield) / yield, 0, 1) : 0;
            for (int q = 0; q < 6; ++q) s[q][p] = next[q] * f;
            turnStress(*this, p);
        }
        // bonds: both ends keep a copy and compute the same numbers
        if (jelly) for (int i = cells[size_t(b)].start; i < cells[size_t(e)].start; ++i) {
            const size_t p = size_t(i);
            const Matter& a = matters[mat[p]];
            if (asleep[p] || !(a.stiffness > 0)) continue;
            const float soft = desc.spacing * desc.spacing / (a.stiffness * unit);  // 1 / stiffness of a bond
            for (int q = 0; q < kBonds; ++q) {
                Bond& bond = bonds[size_t(id[p]) * kBonds + size_t(q)];
                if (bond.to < 0) continue;
                const size_t j = size_t(where[size_t(bond.to)]);
                const Vec3 d{x[p] - x[j], y[p] - y[j], z[p] - z[j]}, r{px[p] - px[j], py[p] - py[j], pz[p] - pz[j]};
                const float len = length(d);
                if (!(len > 0)) continue;
                const float longer = len + dot(d, r) / len - bond.rest;
                bond.pull += (longer - bond.pull * soft) / (4 * (w[p] + w[j]) + soft);
            }
        }
    });
}

void ParticleMatter::Data::solve(float dt, int iterations) {
    // the response of the density error to the pressure of the particle itself
    const int m = int(cells.size()) - 1;
    if (solids) shearGain.resize(x.size());
    runner().chunks(m, 24, [&](int ci, int b, int e, int) {
        const Chunk& ch = chunks[size_t(ci)];
        for (int i = cells[size_t(b)].start; i < cells[size_t(e)].start; ++i) {
            const size_t p = size_t(i);
            if (asleep[p]) { if (solids) turnStress(*this, p); px[p] = py[p] = pz[p] = 0; continue; }
            Vec3 g{px[p], py[p], pz[p]};
            float own = diag[p], open = 1;
            for (int q = 0; q < touchCount[p]; ++q) {
                const Touch& a = ch.touches[size_t(touchFirst[p] + q)];
                g += a.press * mirror;
                open *= 1 - minf(1, a.share);
                if (a.partner >= 0) own += mirror * mirror * lengthSq(a.press) * w[p] * 0.5f;
            }
            err[p] += 1 - open;
            if (solids && matters[mat[p]].solid()) {
                // the strain answers with L squared, and L is large where neighbours are missing
                const float a = std::fabs(L[3][p]), bb = std::fabs(L[4][p]), c = std::fabs(L[5][p]);
                const float most = maxf(L[0][p] + a + bb, maxf(L[1][p] + a + c, L[2][p] + bb + c));
                shearGain[p] = own > 0 ? shearOmega * 3 / (own * most * most) : 0;
                turnStress(*this, p);
            } else if (solids) {  // the slot may have belonged to a grain before the sort
                for (Floats& v : T) v[p] = 0;
                firm[p] = 0;
            }
            diag[p] = own + w[p] * lengthSq(g);
            const Vec3 even = (g + Vec3{px[p], py[p], pz[p]}) * w[p];  // where equal pressure everywhere would push it
            px[p] = even.x; py[p] = even.y; pz[p] = even.z;
        }
    });
    // At a surface all neighbours push the same way and the own response says little about the sum. The answer
    // to equal pressures is the row sum of the matrix: with it in the diagonal the iteration can not run away.
    runner().chunks(m, 24, [&](int ci, int b, int e, int) {
        const Chunk& ch = chunks[size_t(ci)];
        for (int i = cells[size_t(b)].start; i < cells[size_t(e)].start; ++i) {
            const size_t p = size_t(i);
            if (asleep[p]) continue;
            const F4 xi = splat(x[p]), yi = splat(y[p]), zi = splat(z[p]), ax = splat(px[p]), ay = splat(py[p]), az = splat(pz[p]);
            const int32_t* near = ch.near.data() + first[p];
            const float* co = ch.c.data() + size_t(first[p]) * 4;
            F4 sum = zero();
            for (int t = 0; t < blocks[p]; ++t) {
                const size_t j = size_t(near[t]);
                sum += loadu(co + t * 4) * ((xi - loadu(&x[j])) * (ax - loadu(&px[j])) + (yi - loadu(&y[j])) * (ay - loadu(&py[j])) + (zi - loadu(&z[j])) * (az - loadu(&pz[j])));
            }
            float row = hsum(sum);
            // How much of the error is new, made by the motion of this sub-step? That part is stopped at once. What was
            // there before is only bled off: undone in one step it would turn into speed, and water would never rest.
            F4 flow = zero();
            const F4 vxi = splat(vx[p]), vyi = splat(vy[p]), vzi = splat(vz[p]);
            for (int t = 0; t < blocks[p]; ++t) {
                const size_t j = size_t(near[t]);
                flow += loadu(co + t * 4) * ((xi - loadu(&x[j])) * (vxi - loadu(&vx[j])) + (yi - loadu(&y[j])) * (vyi - loadu(&vy[j])) + (zi - loadu(&z[j])) * (vzi - loadu(&vz[j])));
            }
            float fresh = -hsum(flow) * dt;
            for (int q = 0; q < touchCount[p]; ++q) { const Touch& a = ch.touches[size_t(touchFirst[p] + q)]; fresh -= mirror * dot(a.press, Vec3{vx[p], vy[p], vz[p]} * dt - a.slide); }
            // The same for a small gap: closing it freely would let matter sink at one place and be lifted at another,
            // an engine that stirs still water for ever. Only spray (more than `slack` missing) falls together freely.
            const float old = err[p] - fresh;
            err[p] = minf(fresh, 0.2f) + (old > -slack ? bleed * old : old + slack * (1 - bleed));
            for (int q = 0; q < touchCount[p]; ++q) { const Touch& a = ch.touches[size_t(touchFirst[p] + q)]; row += mirror * dot(a.press, Vec3{px[p], py[p], pz[p]}); }
            const float all = diag[p] + rowShare * maxf(0, row);
            diag[p] = all > 1e-6f ? 1 / all : 0;
        }
    });
    std::copy(lam.begin(), lam.begin() + n, last.begin());
    for (int k = 0; k < iterations; ++k) {
        spread(false, dt);
        correct(pressureOmega, k + 1 < iterations ? momentum * float(k + 1) / float(k + 4) : 0, dt);
    }
    spread(true, dt);
    // friction goes by the pressure of the last moments: every dip of the noise would cost stress for good
    if (solids) for (int i = 0; i < n; ++i) if (!asleep[size_t(i)]) calm[size_t(i)] += calmRate * (lam[size_t(i)] - calm[size_t(i)]);
    double error = 0;
    int pressed = 0;
    for (int c = 0; c < (m + 23) / 24; ++c) { error += chunks[size_t(c)].error; pressed += chunks[size_t(c)].pressed; }
    stats.compression = pressed ? float(error / pressed) : 0;
}

// New velocities and places; then neighbours calm each other a little.
void ParticleMatter::Data::finish(float dt, const World* world) {
    const int m = int(cells.size()) - 1;
    // the noise of a few iterations grows with the speed that gravity adds in one of them
    const float calmSpeed = params->sleepSpeed > 0 ? maxf(params->sleepSpeed, 0.5f * length(params->gravity) * dt) : 0, slow = calmSpeed * calmSpeed;
    float share[256];
    // sum of c over a full neighbourhood
    const float full = 23.1f * 3 / (kReach * 2.07f) / (desc.spacing * desc.spacing);
    for (size_t k = 0; k < matters.size(); ++k) {
        const float viscous = matters[k].solid() ? 0 : 2 * matters[k].viscosity / matters[k].density * dt / carry;
        share[k] = minf(maxf(0, params->smoothing) / full + viscous, 0.4f / full);
    }
    // half of what a pair takes, by particle
    for (int i = 0; i < n; ++i) { const size_t p = size_t(i); const float k = share[mat[p]]; last[p] = 0.5f * (matters[mat[p]].solid() ? k + firm[p] * maxf(0, 0.4f / full - k) : k); }
    for (int k = 0; k < 4; ++k) last[size_t(n + k)] = 0;
    for (int i = 0; i < n; ++i) {
        const size_t p = size_t(i);
        if (asleep[p]) continue;
        vx[p] += px[p] / dt; vy[p] += py[p] / dt; vz[p] += pz[p] / dt;
        // Pushed far from the predicted place it may have met walls that were not near there: sweep it again.
        if (world && px[p] * px[p] + py[p] * py[p] + pz[p] * pz[p] > (touchCount[p] ? 0.0025f : 0.0625f) * h * h) {
            const Vec3 from{ox[p], oy[p], oz[p]}, way = Vec3{x[p] + px[p], y[p] + py[p], z[p] + pz[p]} - from;
            QueryFilter filter;
            filter.mask = params->mask;
            const RayHit hit = world->raycast(moved(desc.origin, from), way, filter);
            if (hit.hit && hit.fraction < 1 && dot(way, hit.normal) < 0) {
                const float back = minf(0.1f * desc.spacing, hit.fraction * length(way));
                const Vec3 to = from + way * hit.fraction + hit.normal * back;
                px[p] = to.x - x[p]; py[p] = to.y - y[p]; pz[p] = to.z - z[p];
                vx[p] = (to.x - from.x) / dt; vy[p] = (to.y - from.y) / dt; vz[p] = (to.z - from.z) / dt;
            }
        }
    }
    runner().chunks(m, 24, [&](int ci, int b, int e, int) {
        const Chunk& ch = chunks[size_t(ci)];
        for (int i = cells[size_t(b)].start; i < cells[size_t(e)].start; ++i) {
            const size_t p = size_t(i);
            if (asleep[p]) continue;
            const int32_t* near = ch.near.data() + first[p];
            const float* co = ch.c.data() + size_t(first[p]) * 4;
            const F4 a = splat(vx[p]), bb = splat(vy[p]), c = splat(vz[p]), mine = splat(last[p]);
            F4 sx = zero(), sy = zero(), sz = zero(), wild = zero();
            for (int t = 0; t < blocks[p]; ++t) {
                const size_t j = size_t(near[t]);
                const F4 f = loadu(co + t * 4) * (mine + loadu(&last[j]));
                const F4 ux = loadu(&vx[j]) - a, uy = loadu(&vy[j]) - bb, uz = loadu(&vz[j]) - c;
                sx += f * ux; sy += f * uy; sz += f * uz;
                wild += loadu(co + t * 4) * (ux * ux + uy * uy + uz * uz);
            }
            const float k = 2 * last[p];
            stirred[p] = std::sqrt(hsum(wild) / full);
            ox[p] = hsum(sx) * w[p]; oy[p] = hsum(sy) * w[p]; oz[p] = hsum(sz) * w[p];
            for (int q = 0; q < touchCount[p]; ++q) {  // the wall is a neighbour too, one that stands still
                const Touch& a = ch.touches[size_t(touchFirst[p] + q)];
                if (a.partner >= 0) continue;
                const Vec3 t = a.slide * (1 / dt) - Vec3{vx[p], vy[p], vz[p]}, along = (t - a.n * dot(a.n, t)) * (minf(1, wallDrag * a.rough * k * full) * wallLoss(maxf(0, a.gap) / h));
                ox[p] += along.x; oy[p] += along.y; oz[p] += along.z;
            }
        }
    });
    for (int i = 0; i < n; ++i) {
        const size_t p = size_t(i);
        if (asleep[p]) continue;
        x[p] += px[p]; y[p] += py[p]; z[p] += pz[p];
        vx[p] += ox[p]; vy[p] += oy[p]; vz[p] += oz[p];
        const float v2 = vx[p] * vx[p] + vy[p] * vy[p] + vz[p] * vz[p];
        // a single jolt only sets it back a little, or in a large pool some particle would always keep the others awake
        still[p] = uint16_t(v2 < slow ? std::min(int(still[p]) + 1, 120) : v2 < 4 * slow ? std::max(0, int(still[p]) - 4) : 0);
    }
    if (jelly) for (int i = 0; i < n; ++i) {  // tear
        const size_t p = size_t(i);
        const Matter& a = matters[mat[p]];
        if (asleep[p] || !(a.stiffness > 0)) continue;
        for (int q = 0; q < kBonds; ++q) {
            Bond& bond = bonds[size_t(id[p]) * kBonds + size_t(q)];
            if (bond.to < 0) continue;
            const size_t j = size_t(where[size_t(bond.to)]);
            const float l2 = lengthSq(Vec3{x[p] - x[j], y[p] - y[j], z[p] - z[j]}), most = bond.rest * (1 + a.tear);
            if (l2 > most * most) {
                for (int r = 0; r < kBonds; ++r) { Bond& back = bonds[size_t(bond.to) * kBonds + size_t(r)]; if (back.to == id[p]) back.to = -1; }
                bond.to = -1;
            }
        }
    }
}

}  // namespace d3::phys::dim3
