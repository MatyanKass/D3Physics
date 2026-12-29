// D3 Physics 3D: turning sheets, meshes, ropes, strands and tetrahedra into particles and
// coloured constraints. Everything here happens once, when an object is made (or torn).
#include <algorithm>
#include <cmath>
#include <queue>

#include "soft_impl.h"

namespace d3::phys::dim3::soft {

namespace {
// "Never stretches" is often written as 1e30. Numbers beyond any material would only make infinities: they mean the hardest one here.
template <class Def> Def tame(Def d) {
    d.thickness = minf(d.thickness, 1.0f);
    d.friction = minf(d.friction, 100.0f);
    d.damping = minf(d.damping, 1e4f);
    d.stretchDamping = minf(d.stretchDamping, 0.5f);
    d.gravityScale = clampf(d.gravityScale, -1000.0f, 1000.0f);
    d.drag = clampf(d.drag, -100.0f, 100.0f);
    d.lift = clampf(d.lift, -100.0f, 100.0f);
    if constexpr (requires { d.density; }) d.density = maxf(d.density, 1e-4f);  // kg/m^2: a soap film has 1e-3
    if constexpr (requires { d.stretch; }) d.stretch = clampf(d.stretch, 1e-3f, 1e10f);
    if constexpr (requires { d.shear; }) d.shear = minf(d.shear, 1e10f);
    if constexpr (requires { d.bend; }) d.bend = minf(d.bend, 1e8f);
    if constexpr (requires { d.twist; }) d.twist = clampf(d.twist, 0.0f, 1e8f);
    if constexpr (requires { d.young; }) d.young = clampf(d.young, 1e-2f, 1e12f);
    return d;
}


float inverse(float k) { return k > 1e-20f ? minf(1.0f / k, 1e20f) : 1e20f; }

// Greedy colouring: every element takes the first colour none of its particles has.
// Fills blocks of four; `put(block, lane, element)` copies one, `none(block, lane)` marks an empty lane.
template <class B, class P, class Put, class None>
void color(Colored<B>& out, int n, int count, int per, P&& particle, Put&& put, None&& none) {
    std::vector<std::vector<int32_t>> sets;
    std::vector<uint64_t> used(size_t(n), 0);
    std::vector<int32_t> left(static_cast<size_t>(count)), next;
    for (int i = 0; i < count; ++i) left[size_t(i)] = i;
    while (!left.empty()) {  // 64 colours at a time
        const size_t base = sets.size();
        next.clear();
        for (int32_t e : left) {
            uint64_t taken = 0;
            for (int j = 0; j < per; ++j) taken |= used[size_t(particle(e, j))];
            if (taken == ~uint64_t(0)) { next.push_back(e); continue; }
            int c = 0;
            while ((taken >> c) & 1) ++c;
            for (int j = 0; j < per; ++j) used[size_t(particle(e, j))] |= uint64_t(1) << c;
            if (sets.size() <= base + size_t(c)) sets.resize(base + size_t(c) + 1);
            sets[base + size_t(c)].push_back(e);
        }
        left.swap(next);
        std::fill(used.begin(), used.end(), 0);
    }
    out.blocks.clear();
    out.start.assign(1, 0);
    for (const auto& s : sets) {
        for (size_t i = 0; i < s.size(); i += 4) {
            out.blocks.push_back(B{});
            B& b = out.blocks.back();
            for (size_t l = 0; l < 4; ++l) if (i + l < s.size()) put(b, int(l), s[i + l]); else none(b, int(l));
        }
        out.start.push_back(int32_t(out.blocks.size()));
    }
}

struct Edge { int32_t a, b, t0, t1, o0, o1; };  // a < b; triangles and the corners opposite; -1

std::vector<Edge> edgesOf(const std::vector<uint32_t>& tris) {
    struct Half { int32_t a, b, t, o; };
    std::vector<Half> h;
    h.reserve(tris.size());
    for (size_t t = 0; t + 2 < tris.size(); t += 3)
        for (int k = 0; k < 3; ++k) {
            int32_t a = int32_t(tris[t + size_t(k)]), b = int32_t(tris[t + size_t((k + 1) % 3)]);
            if (a > b) std::swap(a, b);
            h.push_back({a, b, int32_t(t / 3), int32_t(tris[t + size_t((k + 2) % 3)])});
        }
    std::sort(h.begin(), h.end(), [](const Half& p, const Half& q) { return p.a != q.a ? p.a < q.a : (p.b != q.b ? p.b < q.b : p.t < q.t); });
    std::vector<Edge> out;
    for (const Half& e : h) {
        if (!out.empty() && out.back().a == e.a && out.back().b == e.b) {
            if (out.back().t1 < 0) { out.back().t1 = e.t; out.back().o1 = e.o; }  // a third triangle is only held by its own edges
            continue;
        }
        out.push_back({e.a, e.b, e.t, -1, e.o, -1});
    }
    return out;
}

// Cuts the edges of a mesh into long smooth lines. A set holds lines that share no particle.
void chainsOf(Object& o, const std::vector<Edge>& edges, const std::vector<float>& rest, const std::vector<float>& give, float slackening, float relax) {
    const size_t n = size_t(o.n);
    std::vector<int32_t> start(n + 1, 0), item(edges.size() * 2);
    for (const Edge& e : edges) { ++start[size_t(e.a) + 1]; ++start[size_t(e.b) + 1]; }
    for (size_t i = 0; i < n; ++i) start[i + 1] += start[i];
    std::vector<int32_t> fill(start.begin(), start.end() - 1);
    for (size_t i = 0; i < edges.size(); ++i) { item[size_t(fill[size_t(edges[i].a)]++)] = int32_t(i); item[size_t(fill[size_t(edges[i].b)]++)] = int32_t(i); }
    std::vector<uint8_t> done(edges.size(), 0);
    size_t left = edges.size();
    std::vector<int32_t> stamp(n, -1);
    for (int set = 0; left > 0; ++set) {
        std::vector<std::vector<int32_t>> lines;  // particles
        std::vector<std::vector<int32_t>> parts;  // edges
        for (size_t s = 0; s < n; ++s) {
            if (stamp[s] == set) continue;
            std::vector<int32_t> line{int32_t(s)}, part;
            stamp[s] = set;
            for (int side = 0; side < 2; ++side) {  // forward, then from the start backwards
                for (;;) {
                    const int32_t tip = line.back();
                    const Vec3 dir = line.size() > 1 ? normalize(at(o, tip) - at(o, line[line.size() - 2])) : Vec3{};
                    int32_t best = -1, to = -1;
                    float score = -0.3f;  // sharper turns start a new line
                    if (line.size() == 1) score = -2;
                    for (int32_t k = start[size_t(tip)]; k < start[size_t(tip) + 1]; ++k) {
                        const int32_t e = item[size_t(k)];
                        const int32_t q = edges[size_t(e)].a == tip ? edges[size_t(e)].b : edges[size_t(e)].a;
                        if (done[size_t(e)] || stamp[size_t(q)] == set) continue;
                        const float c = dot(dir, normalize(at(o, q) - at(o, tip)));
                        if (c > score) { score = c; best = e; to = q; }
                    }
                    if (best < 0) break;
                    done[size_t(best)] = 1;
                    --left;
                    stamp[size_t(to)] = set;
                    line.push_back(to);
                    part.push_back(best);
                }
                std::reverse(line.begin(), line.end());
                std::reverse(part.begin(), part.end());
            }
            if (part.empty()) { stamp[s] = -1; continue; }
            lines.push_back(std::move(line));
            parts.push_back(std::move(part));
        }
        std::vector<int32_t> order(lines.size());
        for (size_t i = 0; i < order.size(); ++i) order[i] = int32_t(i);
        std::stable_sort(order.begin(), order.end(), [&](int32_t a, int32_t b) { return lines[size_t(a)].size() > lines[size_t(b)].size(); });
        ChainSet cs;
        cs.slackening = slackening;
        for (size_t i = 0; i < order.size(); i += 4) {
            ChainGroup g;
            g.first = int32_t(cs.index.size());
            g.edges = int32_t(cs.edges.size());
            g.points = int32_t(lines[size_t(order[i])].size());
            for (int k = 0; k < g.points; ++k) {
                EdgeLanes lanes;
                for (size_t l = 0; l < 4; ++l) {
                    const std::vector<int32_t>* line = i + l < order.size() ? &lines[size_t(order[i + l])] : nullptr;
                    cs.index.push_back(line && size_t(k) < line->size() ? (*line)[size_t(k)] : -1);
                    const bool has = line && size_t(k) + 1 < line->size();
                    const size_t e = has ? size_t(parts[size_t(order[i + l])][size_t(k)]) : 0;
                    lanes.rest[l] = has ? rest[e] : -1.0f;
                    lanes.k[l] = has ? give[e] : 0.0f;
                }
                if (k + 1 < g.points) cs.edges.push_back(lanes);
            }
            cs.groups.push_back(g);
        }
        cs.grain = std::max(1, int(cs.groups.size()) / 16);
        cs.relax = relax;
        cs.longer.assign(cs.edges.size() * 4, 0.0f);
        o.chains.push_back(std::move(cs));
    }
}

void masses(Object& o, const std::vector<float>& m) {
    for (size_t i = 0; i < m.size(); ++i) o.w[i] = o.ws[i] = m[i] > 0 ? 1.0f / m[i] : 0.0f;
}

void commonCloth(Object& o, const ClothDef& d) {
    o.kind = SoftKind::Cloth;
    o.def = d;
    o.surface = o.n;
    o.edgeStrength = d.tearForce;
    o.wantTethers = d.tethers;
    o.selfCollision = d.selfCollision;
    o.selfDistance = d.selfDistance;
    o.gauge = d.pressure;
    o.density = d.density;
    o.perStretch = inverse(d.stretch);
    o.perArea = d.density;
}

}  // namespace

void allocate(Object& o, int n) {
    o.n = n;
    const size_t size = (size_t(n) + 3) / 4 * 4 + 4;  // the last four are never used: padding of the lanes
    for (AVec<float>* a : {&o.x, &o.y, &o.z, &o.px, &o.py, &o.pz, &o.vx, &o.vy, &o.vz, &o.w, &o.ws, &o.nx, &o.ny, &o.nz, &o.area, &o.sx, &o.sy, &o.sz, &o.press, &o.into, &o.lx, &o.ly, &o.lz, &o.ux, &o.uy, &o.uz, &o.fx, &o.fy, &o.fz}) a->assign(size, 0.0f);
    o.grip.assign(size, -1.0f);
    o.held.assign(size, 0);
    o.boundOf.assign(size, -1);
    o.carries.assign(size, 0);
}

void trianglesAround(Object& o) {
    o.triStart.assign(size_t(o.n) + 1, 0);
    o.triList.resize(o.tris.size());
    for (uint32_t i : o.tris) ++o.triStart[size_t(i) + 1];
    for (size_t i = 0; i < size_t(o.n); ++i) o.triStart[i + 1] += o.triStart[i];
    std::vector<int32_t> fill(o.triStart.begin(), o.triStart.end() - 1);
    for (size_t t = 0; t < o.tris.size(); ++t) o.triList[size_t(fill[size_t(o.tris[t])]++)] = int32_t(t / 3);
    o.triDead.assign(o.tris.size() / 3, 0);
}

float surfaceVolume(const Object& o) {
    double v = 0;
    for (size_t t = 0; t + 2 < o.shown.size(); t += 3) {
        const Vec3 a = at(o, int(o.shown[t])), b = at(o, int(o.shown[t + 1])), c = at(o, int(o.shown[t + 2]));
        v += double(dot(a, cross(b, c)));
    }
    return float(v / 6.0);
}

// ---------------------------------------------------------------- a sheet

void buildSheet(Object& o, const ClothDef& wanted, int nx, int ny, float width, float height) {
    const ClothDef d = tame(wanted);
    allocate(o, nx * ny);
    commonCloth(o, d);
    o.gridX = nx;
    o.gridY = ny;
    const float lx = width / float(nx - 1), ly = height / float(ny - 1);
    o.cell = 0.5f * (lx + ly);
    std::vector<float> m(size_t(o.n), 0.0f);
    for (int r = 0; r < ny; ++r)
        for (int c = 0; c < nx; ++c) {
            const float share = (c == 0 || c == nx - 1 ? 0.5f : 1.0f) * (r == 0 || r == ny - 1 ? 0.5f : 1.0f);
            m[size_t(r * nx + c)] = d.density * lx * ly * share;
            setAt(o, r * nx + c, {(float(c) - 0.5f * float(nx - 1)) * lx, (0.5f * float(ny - 1) - float(r)) * ly, 0});
        }
    masses(o, m);
    // Threads along Y (columns) and along X (rows). `n` lines of `len` points; between lines: `next`.
    auto threads = [&](int n, int len, int next, int along, float l, float w, bool column) {
        ChainSet s;
        s.slackening = 1.0f / clampf(d.compression, 1e-6f, 1.0f);
        s.bend = d.bend > 0 ? l * l * l / (d.bend * w) : 0;
        for (int i = 0; i < n; i += 4) {
            ChainGroup g;
            g.points = len;
            g.edges = int32_t(s.edges.size());
            if (i + 4 <= n) {
                g.mode = column ? ChainGroup::Column : ChainGroup::Row;
                g.first = i * next;
                g.stride = column ? along : next;
            } else {
                g.first = int32_t(s.index.size());
                for (int k = 0; k < len; ++k) for (int lane = 0; lane < 4; ++lane) s.index.push_back(i + lane < n ? (i + lane) * next + k * along : -1);
            }
            for (int k = 0; k + 1 < len; ++k) {
                EdgeLanes e;
                for (int lane = 0; lane < 4; ++lane) {
                    const int line = i + lane;
                    const float ww = line == 0 || line == n - 1 ? 0.5f * w : w;
                    e.rest[lane] = line < n ? l : -1.0f;
                    e.k[lane] = l * inverse(d.stretch * ww);
                }
                s.edges.push_back(e);
            }
            s.groups.push_back(g);
        }
        if (d.tearForce < 1e29f) s.pull.assign(s.edges.size() * 4, 0.0f);
        s.grain = std::max(1, int(s.groups.size()) / 16);
        s.relax = d.stretchDamping;
        s.longer.assign(s.edges.size() * 4, 0.0f);
        o.chains.push_back(std::move(s));
    };
    threads(nx, ny, 1, nx, ly, lx, true);
    threads(ny, nx, nx, 1, lx, ly, false);
    // Diagonals. A shear stretches one and shortens the other, and only the stretched one resists much.
    if (d.shear > 0) {
        o.pairScale = 1.0f / clampf(d.compression, 1e-6f, 1.0f);
        const float len = std::sqrt(lx * lx + ly * ly), k = inverse(d.shear * len * len / (lx * ly));
        const int none = int(o.x.size()) - 1;
        o.pairs.start.assign(1, 0);
        for (int dir = 0; dir < 2; ++dir)
            for (int odd = 0; odd < 2; ++odd) {
                for (int r = odd; r + 1 < ny; r += 2)
                    for (int c = 0; c + 1 < nx; c += 4) {
                        PairBlock b;
                        for (int l = 0; l < 4; ++l) {
                            const bool has = c + l + 1 < nx;
                            b.a[l] = has ? r * nx + c + l + dir : none;
                            b.b[l] = has ? (r + 1) * nx + c + l + 1 - dir : none;
                            b.rest[l] = has ? len : -1.0f;
                            b.k[l] = k;
                        }
                        o.pairs.blocks.push_back(b);
                    }
                o.pairs.start.push_back(int32_t(o.pairs.blocks.size()));
            }
    }
    for (int r = 0; r + 1 < ny; ++r)
        for (int c = 0; c + 1 < nx; ++c) {
            const uint32_t a = uint32_t(r * nx + c), b = a + 1, e = a + uint32_t(nx), f = e + 1;  // a b / e f
            if ((r + c) & 1) for (uint32_t i : {a, e, b, b, e, f}) o.tris.push_back(i);
            else for (uint32_t i : {a, e, f, a, f, b}) o.tris.push_back(i);
        }
    o.shown = o.tris;
    trianglesAround(o);
    buildCoarse(o, d);
    o.flutter = clampf(d.flutter, 0, 1);
    o.wide = minf(width, height);
    buildAir(o);
}

void buildCoarse(Object& o, const ClothDef& d) {
    const int nx = o.gridX, ny = o.gridY, big = std::max(nx, ny) - 1;
    if (big < 16) return;
    int step = 2;
    while (big / step > 9) step *= 2;
    auto lines = [&](int n, std::vector<int32_t>& line, std::vector<int32_t>& cell, AVec<float>& part) {
        line.push_back(0);
        while (line.back() + step + step / 2 < n - 1) line.push_back(line.back() + step);
        line.push_back(n - 1);
        size_t at = 0;
        for (int i = 0; i < n; ++i) {
            if (i > line[at + 1]) ++at;
            cell.push_back(int32_t(at));
            part.push_back(float(i - line[at]) / float(line[at + 1] - line[at]));
        }
        part.resize((part.size() + 7) / 4 * 4, 0.0f);
    };
    lines(nx, o.lineX, o.cellX, o.partX);
    lines(ny, o.lineY, o.cellY, o.partY);
    const int cx = int(o.lineX.size()), cy = int(o.lineY.size());
    Object c;
    allocate(c, cx * cy);
    std::vector<float> m(size_t(cx * cy), 0.0f);
    for (int r = 0; r < ny; ++r) for (int k = 0; k < nx; ++k) {
        const float mass = 1.0f / o.w[size_t(r * nx + k)], a = o.partX[size_t(k)], b = o.partY[size_t(r)];
        const int i = o.cellY[size_t(r)] * cx + o.cellX[size_t(k)];
        m[size_t(i)] += mass * (1 - a) * (1 - b);
        m[size_t(i + 1)] += mass * a * (1 - b);
        m[size_t(i + cx)] += mass * (1 - a) * b;
        m[size_t(i + cx + 1)] += mass * a * b;
    }
    masses(c, m);
    auto threads = [&](int n, int len, int next, int along, const std::vector<int32_t>& across, const std::vector<int32_t>& way, float l, float w) {
        ChainSet s;
        s.slackening = 1e6f;
        s.grain = 64;
        const bool tears = d.tearForce < 1e29f;
        for (int i = 0; i < n; i += 4) {
            ChainGroup g;
            g.points = len;
            g.first = int32_t(s.index.size());
            g.edges = int32_t(s.edges.size());
            for (int k = 0; k < len; ++k) for (int lane = 0; lane < 4; ++lane) s.index.push_back(i + lane < n ? (i + lane) * next + k * along : -1);
            for (int k = 0; k + 1 < len; ++k) {
                EdgeLanes e;
                for (int lane = 0; lane < 4; ++lane) {
                    const int line = i + lane;
                    const float rest = l * float(way[size_t(k) + 1] - way[size_t(k)]);
                    float wide = 0;
                    if (line < n) wide = 0.5f * w * float(across[size_t(std::min(line + 1, n - 1))] - across[size_t(std::max(line - 1, 0))]);
                    e.rest[lane] = line < n ? rest : -1.0f;
                    e.k[lane] = rest * inverse(d.stretch * wide);
                }
                s.edges.push_back(e);
            }
            s.groups.push_back(g);
        }
        s.longer.assign(s.edges.size() * 4, 0.0f);
        s.allowed = s.longer;
        if (tears) s.pull.assign(s.edges.size() * 4, 0.0f);
        c.chains.push_back(std::move(s));
    };
    const float lx = length(at(o, 1) - at(o, 0)), ly = length(at(o, nx) - at(o, 0));
    threads(cx, cy, 1, cx, o.lineX, o.lineY, ly, lx);
    threads(cy, cx, cx, 1, o.lineY, o.lineX, lx, ly);
    mapGroups(c);
    o.coarse.push_back(std::move(c));
}

void cutCoarse(Object& o) {
    if (o.coarse.empty()) return;
    // threads alive along the way of a long piece: between them every cell must have lost nothing there
    auto alive = [&](int a, int b) {
        for (int32_t k = o.triStart[size_t(a)]; k < o.triStart[size_t(a) + 1]; ++k) {
            const int32_t t = o.triList[size_t(k)];
            for (size_t j = 0; j < 3; ++j) if (int(o.tris[size_t(t) * 3 + j]) == b && o.triDead[size_t(t)]) return false;
        }
        return true;
    };
    Object& c = o.coarse[0];
    const int cx = int(o.lineX.size());
    for (size_t set = 0; set < 2; ++set)
        for (const ChainGroup& g : c.chains[set].groups)
            for (int k = 0; k + 1 < g.points; ++k)
                for (int l = 0; l < 4; ++l) {
                    const int a = particleOf(c.chains[set], g, k, l), b = particleOf(c.chains[set], g, k + 1, l);
                    float& rest = c.chains[set].edges[size_t(g.edges + k)].rest[l];
                    if (rest < 0 || a < 0) continue;
                    const int from = o.lineY[size_t(a / cx)] * o.gridX + o.lineX[size_t(a % cx)], to = o.lineY[size_t(b / cx)] * o.gridX + o.lineX[size_t(b % cx)];
                    const int step = set == 0 ? o.gridX : 1;
                    for (int i = from; i < to; i += step) if (!alive(i, i + step)) { rest = -1e30f; break; }
                }
}

// ---------------------------------------------------------------- any surface

void buildSurface(Object& o, const ClothDef& wanted, const Vec3* v, int n, const uint32_t* t, int count) {
    const ClothDef d = tame(wanted);
    allocate(o, n);
    commonCloth(o, d);
    for (int i = 0; i < n; ++i) setAt(o, i, v[i]);
    o.tris.assign(t, t + size_t(count) * 3);
    o.shown = o.tris;
    std::vector<float> m(size_t(n), 0.0f), size(size_t(count), 0.0f);
    for (int k = 0; k < count; ++k) {
        const Vec3 a = v[t[3 * k]], b = v[t[3 * k + 1]], c = v[t[3 * k + 2]];
        size[size_t(k)] = 0.5f * length(cross(b - a, c - a));
        for (int j = 0; j < 3; ++j) m[t[3 * k + j]] += d.density * size[size_t(k)] / 3.0f;
    }
    masses(o, m);
    const std::vector<Edge> edges = edgesOf(o.tris);
    std::vector<float> rest(edges.size()), give(edges.size());
    float sum = 0;
    o.closed = !edges.empty();
    std::vector<int32_t> hinges;
    for (size_t i = 0; i < edges.size(); ++i) {
        const Edge& e = edges[i];
        rest[i] = length(v[e.a] - v[e.b]);
        sum += rest[i];
        const float around = size[size_t(e.t0)] + (e.t1 >= 0 ? size[size_t(e.t1)] : 0.0f);
        give[i] = inverse(d.stretch * around / maxf(rest[i] * rest[i], 1e-12f));
        if (e.t1 < 0) o.closed = false; else hinges.push_back(int32_t(i));
    }
    o.cell = edges.empty() ? 0.01f : sum / float(edges.size());
    chainsOf(o, edges, rest, give, 1.0f / clampf(d.compression, 1e-6f, 1.0f), d.stretchDamping);
    if (d.tearForce < 1e29f) for (ChainSet& s : o.chains) s.pull.assign(s.edges.size() * 4, 0.0f);
    if (d.bend > 0 && !hinges.empty()) {
        const int none = int(o.x.size()) - 1;
        auto who = [&](int h, int j) { const Edge& e = edges[size_t(hinges[size_t(h)])]; return j == 0 ? e.a : (j == 1 ? e.b : (j == 2 ? e.o0 : e.o1)); };
        color(o.bends, n, int(hinges.size()), 4, who,
              [&](BendBlock& b, int l, int h) {
                  const Edge& e = edges[size_t(hinges[size_t(h)])];
                  const Vec3 x[4] = {v[e.a], v[e.b], v[e.o0], v[e.o1]};
                  auto cot = [](Vec3 p, Vec3 q) { return dot(p, q) / maxf(length(cross(p, q)), 1e-12f); };
                  const float c1 = cot(x[1] - x[0], x[2] - x[0]), c2 = cot(x[1] - x[0], x[3] - x[0]);
                  const float c3 = cot(x[0] - x[1], x[2] - x[1]), c4 = cot(x[0] - x[1], x[3] - x[1]);
                  const float c[4] = {c3 + c4, c1 + c2, -c1 - c3, -c2 - c4};
                  Vec3 g;
                  for (int j = 0; j < 4; ++j) { b.p[j][l] = who(h, j); b.c[j][l] = c[j]; g += x[j] * c[j]; }
                  const float bent = length(g);
                  b.rest[l] = bent > 0.02f * length(x[1] - x[0]) ? bent : 0.0f;
                  b.k[l] = (size[size_t(e.t0)] + size[size_t(e.t1)]) * inverse(3.0f * d.bend);
              },
              [&](BendBlock& b, int l) { for (int j = 0; j < 4; ++j) { b.p[j][l] = none; b.c[j][l] = 0; } b.rest[l] = 0; b.k[l] = 1; });
    }
    trianglesAround(o);
    if (o.closed) {
        o.restVolume = surfaceVolume(o);
        if (o.restVolume < 0) o.restVolume = 0;  // inside out: pressure would mean nothing
        for (AVec<float>* a : {&o.gx, &o.gy, &o.gz}) a->assign(o.x.size(), 0.0f);
    }
}

// ---------------------------------------------------------------- ropes and strands

void buildRope(Object& o, const RopeDef& wanted, const std::vector<Vec3>& pts) {
    const RopeDef d = tame(wanted);
    const int n = int(pts.size());
    allocate(o, n);
    o.kind = SoftKind::Rope;
    o.def = d;
    o.surface = n;
    o.edgeStrength = d.breakForce;
    std::vector<float> m(size_t(n), 0.0f);
    const float perMetre = maxf(d.density * 3.14159265f * d.thickness * d.thickness, 1e-7f);  // a thread of silk has 1e-6 kg/m
    ChainSet s;
    ChainGroup g;
    g.points = n;
    float total = 0;
    for (int i = 0; i < n; ++i) {
        setAt(o, i, pts[size_t(i)]);
        for (int l = 0; l < 4; ++l) s.index.push_back(l == 0 ? i : -1);
        if (i + 1 == n) break;
        const float len = length(pts[size_t(i) + 1] - pts[size_t(i)]);
        total += len;
        m[size_t(i)] += 0.5f * perMetre * len;
        m[size_t(i) + 1] += 0.5f * perMetre * len;
        o.area[size_t(i)] += d.thickness * len;  // half of the shadow of the piece
        o.area[size_t(i) + 1] += d.thickness * len;
        // A line pinned at both ends is held by its give alone. Below a millionth of what its masses
        // yield in 1/240 s a float loses it, and a light wire would thrash: so no less than that.
        s.edges.push_back({{len, -1, -1, -1}, {maxf(len * inverse(d.stretch), 3.5e-11f / maxf(perMetre * len, 1e-9f)), 0, 0, 0}});
        o.tris.push_back(uint32_t(i));
        o.tris.push_back(uint32_t(i + 1));
    }
    masses(o, m);
    o.cell = total / float(n - 1);
    s.bend = d.bend > 0 ? o.cell * o.cell * o.cell / d.bend : 0;
    s.pull.assign(s.edges.size() * 4, 0.0f);
    s.relax = d.stretchDamping;
    s.longer.assign(s.edges.size() * 4, 0.0f);
    s.groups.push_back(g);
    o.chains.push_back(std::move(s));
    o.shown = o.tris;
    o.triDead.assign(o.tris.size() / 2, 0);
    o.twistStiffness = d.twist / maxf(total, 1e-6f);
}

// Four strands side by side: point k of strand s is particle s / 4 * 4 * points + 4 * k + s % 4.
void buildStrands(Object& o, const StrandsDef& wanted, const Vec3* roots, const Vec3* along, int count) {
    const StrandsDef d = tame(wanted);
    const int K = d.points, bundles = (count + 3) / 4;
    allocate(o, bundles * 4 * K);
    o.kind = SoftKind::Strands;
    o.def = d;
    o.surface = o.n;
    o.strands = count;
    o.points = K;
    for (AVec<float>* a : {&o.tx, &o.ty, &o.tz, &o.gx, &o.gy, &o.gz, &o.hold}) a->assign(o.x.size(), 0.0f);
    ChainSet s;
    s.shaped = true;
    s.slackening = 1;
    float sum = 0;
    const float perMetre = d.density * 3.14159265f * d.radius * d.radius;
    for (int b = 0; b < bundles; ++b) {
        ChainGroup g;
        g.mode = ChainGroup::Column;
        g.first = b * 4 * K;
        g.stride = 4;
        g.points = K;
        g.edges = int32_t(s.edges.size());
        s.edges.resize(s.edges.size() + size_t(K - 1));
        for (int l = 0; l < 4; ++l) {
            const int i = b * 4 + l, from = std::min(i, count - 1);
            const float len = length(along[from]) / float(K - 1);
            if (i < count) sum += len;
            for (int k = 0; k < K; ++k) {
                const size_t p = size_t(g.first + 4 * k + l);
                const Vec3 x = roots[from] + along[from] * (float(k) / float(K - 1));
                o.x[p] = o.tx[p] = o.gx[p] = x.x; o.y[p] = o.ty[p] = o.gy[p] = x.y; o.z[p] = o.tz[p] = o.gz[p] = x.z;
                if (k + 1 < K) {
                    EdgeLanes& e = s.edges[size_t(g.edges + k)];
                    e.rest[l] = i < count ? len : -1.0f;
                    e.k[l] = 0;
                }
                if (i >= count) continue;
                o.w[p] = 1.0f / (perMetre * len * (k == K - 1 ? 0.5f : 1.0f));
                o.ws[p] = k == 0 ? 0.0f : o.w[p];  // the root is where the body is
                o.area[p] = 2 * d.radius * len * (k == K - 1 ? 0.5f : 1.0f);
                const float t = float(k) / float(K - 1), hz = d.rootHertz + (d.tipHertz - d.rootHertz) * t, om = 6.2831853f * hz;
                o.hold[p] = om * om;
                if (k + 1 < K) { o.tris.push_back(uint32_t(p)); o.tris.push_back(uint32_t(p) + 4); }
            }
        }
        s.groups.push_back(g);
    }
    o.cell = sum / float(count);
    s.bend = d.bend > 0 ? o.cell * o.cell * o.cell / d.bend : 0;
    s.grain = std::max(8, int(s.groups.size()) / 32);
    s.longer.assign(s.edges.size() * 4, 0.0f);
    o.chains.push_back(std::move(s));
    o.shown = o.tris;
}

// ---------------------------------------------------------------- tetrahedra

void buildTets(Object& o, const SoftBodyDef& wanted, const std::vector<Vec3>& v, const std::vector<int32_t>& tets) {
    const SoftBodyDef d = tame(wanted);
    // the outside: faces that belong to one tetrahedron only
    struct Face { int32_t key[3], v[3]; };
    std::vector<Face> f;
    static const int kFaces[4][3] = {{0, 2, 1}, {0, 1, 3}, {1, 2, 3}, {0, 3, 2}};  // outwards when the volume is positive
    for (size_t t = 0; t + 3 < tets.size(); t += 4)
        for (const auto& k : kFaces) {
            Face x{{tets[t + size_t(k[0])], tets[t + size_t(k[1])], tets[t + size_t(k[2])]}, {}};
            for (int j = 0; j < 3; ++j) x.v[j] = x.key[j];
            std::sort(x.key, x.key + 3);
            f.push_back(x);
        }
    auto less = [](const Face& a, const Face& b) { return std::lexicographical_compare(a.key, a.key + 3, b.key, b.key + 3); };
    std::stable_sort(f.begin(), f.end(), less);
    std::vector<int32_t> number(v.size(), -1);
    std::vector<Face> skin;
    for (size_t i = 0; i < f.size();) {
        size_t j = i + 1;
        while (j < f.size() && !less(f[i], f[j])) ++j;
        if (j == i + 1) skin.push_back(f[i]);
        i = j;
    }
    // particles of the surface come first
    int count = 0;
    for (const Face& x : skin) for (int32_t i : x.key) if (number[size_t(i)] < 0) number[size_t(i)] = -2;
    for (int32_t& i : number) if (i == -2) i = count++;
    const int outer = count;
    for (int32_t i : tets) if (number[size_t(i)] < 0) number[size_t(i)] = count++;
    allocate(o, count);
    o.kind = SoftKind::Body;
    o.def = d;
    o.surface = outer;
    for (size_t i = 0; i < v.size(); ++i) if (number[i] >= 0) setAt(o, number[i], v[i]);
    for (const Face& x : skin) for (int32_t i : x.v) o.tris.push_back(uint32_t(number[size_t(i)]));
    o.shown = o.tris;
    o.closed = true;
    const float nu = clampf(d.poisson, 0.0f, 0.49f);
    o.mu = d.young / (2 * (1 + nu));
    o.lambda = d.young * nu / ((1 + nu) * (1 - 2 * nu));
    o.young = d.young;
    o.innerDamping = d.innerDamping;
    o.density = d.density;
    o.yield = d.yield;
    o.creep = d.creep;
    o.maxPlastic = d.maxPlastic;

    const int m = int(tets.size() / 4), none = int(o.x.size()) - 1;
    std::vector<float> mass(size_t(count), 0.0f);
    float sum = 0;
    auto who = [&](int t, int j) { return number[size_t(tets[size_t(t * 4 + j)])]; };
    color(o.tets, count, m, 4, who,
          [&](TetBlock& b, int l, int t) {
              Vec3 x[4];
              for (int j = 0; j < 4; ++j) { b.p[j][l] = who(t, j); x[j] = at(o, who(t, j)); }
              const Vec3 e1 = x[1] - x[0], e2 = x[2] - x[0], e3 = x[3] - x[0];
              const float det = dot(e1, cross(e2, e3)), k = 1.0f / det;
              const Vec3 r[3] = {cross(e2, e3) * k, cross(e3, e1) * k, cross(e1, e2) * k};  // rows of the inverse
              for (int j = 0; j < 3; ++j) for (int i = 0; i < 3; ++i) b.d[3 * j + i][l] = get(r[i], j);
              b.volume[l] = det / 6.0f;
              b.q[3][l] = 1;
              for (int j = 0; j < 4; ++j) mass[size_t(b.p[j][l])] += d.density * det / 24.0f;
              sum += det;
          },
          [&](TetBlock& b, int l) { for (int j = 0; j < 4; ++j) b.p[j][l] = none; b.q[3][l] = 1; });
    masses(o, mass);
    o.restVolume = sum / 6.0f;
    o.cell = det::cbrt(sum / float(m));
    o.plastic.assign(o.tets.blocks.size() * 4, 0.0f);
    trianglesAround(o);
}

// ---------------------------------------------------------------- tethers

void buildTethers(Object& o) {
    o.tethers.clear();
    if (!o.wantTethers || o.torn || o.pins.empty() || o.kind != SoftKind::Cloth) return;
    // shortest way along the cloth from any pin
    const size_t n = size_t(o.n);
    std::vector<float> far(n, 1e30f);
    std::vector<int32_t> from(n, -1);
    using Item = std::pair<float, int32_t>;
    std::priority_queue<Item, std::vector<Item>, std::greater<Item>> open;
    for (const Pin& p : o.pins) { far[size_t(p.particle)] = 0; from[size_t(p.particle)] = p.particle; open.push({0.0f, p.particle}); }
    while (!open.empty()) {
        const Item it = open.top();
        open.pop();
        const size_t i = size_t(it.second);
        if (it.first > far[i]) continue;
        for (int32_t k = o.triStart[i]; k < o.triStart[i + 1]; ++k)
            for (int j = 0; j < 3; ++j) {
                const size_t q = size_t(o.tris[size_t(o.triList[size_t(k)] * 3 + j)]);
                const float l = it.first + length(o.restAt[q] - o.restAt[i]);
                if (l < far[q] * 0.999999f) { far[q] = l; from[q] = from[i]; open.push({l, int32_t(q)}); }
            }
    }
    for (size_t i = 0; i < n; ++i) if (from[i] >= 0 && from[i] != int32_t(i)) o.tethers.push_back({int32_t(i), from[i], far[i] * 1.002f});
}

void mapGroups(Object& o) {
    for (ChainSet& c : o.chains) {
        c.groupOf.assign(size_t(o.n), -1);
        c.heavy.assign(c.groups.size(), 0);
        c.taut.assign(c.groups.size(), 0);
        c.slack.assign(c.edges.size() * 4, 0.0f);
        c.lost.assign(c.groups.size(), Vec3{});
        c.across.assign(o.x.size(), 0.0f);
        for (size_t i = 0; i < c.groups.size(); ++i)
            for (int k = 0; k < c.groups[i].points; ++k)
                for (int l = 0; l < 4; ++l) {
                    const int p = particleOf(c, c.groups[i], k, l);
                    if (p >= 0 && p < o.n) c.groupOf[size_t(p)] = int32_t(i);
                }
    }
}

void notePins(Object& o) {
    o.pinsStale = false;
    if (!o.chains.empty() && o.chains[0].groupOf.empty()) mapGroups(o);
    std::fill(o.held.begin(), o.held.end(), 0);
    for (size_t k = 0; k < o.pins.size(); ++k) o.held[size_t(o.pins[k].particle)] = int32_t(k) + 1;
    for (ChainSet& c : o.chains)
        for (ChainGroup& g : c.groups) {
            g.holds = false;
            for (int k = 0; k < g.points; ++k)
                for (int l = 0; l < 4; ++l) {
                    const int i = particleOf(c, g, k, l);
                    g.holds = g.holds || (i >= 0 && o.held[size_t(i)] > 0);
                }
        }
    buildTethers(o);
}

// ---------------------------------------------------------------- tearing

void dropTorn(Object& o) {
    const size_t per = o.kind == SoftKind::Cloth ? 3 : 2;
    o.shown.clear();
    for (size_t t = 0; t < o.triDead.size(); ++t) if (!o.triDead[t]) for (size_t j = 0; j < per; ++j) o.shown.push_back(o.tris[t * per + j]);
    ++o.version;
    o.torn = true;
    o.closed = false;
    o.tethers.clear();
}

void breakEdges(Object& o, float dt, int most) {
    // kept sorted, the most overloaded first
    struct Over { float ratio, force; int32_t set, edge, lane, a, b; };
    constexpr int kMost = 64;
    Over worst[kMost];
    int count = 0;
    most = std::min(most, kMost);
    const float h = dt / float(std::max(1, o.steps)), scale = 1.0f / (h * h * float(std::max(1, o.steps)));
    for (size_t s = 0; s < o.chains.size(); ++s) {
        ChainSet& c = o.chains[s];
        for (const ChainGroup& g : c.groups)
            for (int k = 0; k + 1 < g.points; ++k)
                for (int l = 0; l < 4; ++l) {
                    const size_t e = size_t(g.edges + k);
                    const float rest = c.edges[e].rest[l];
                    if (rest < 0) continue;
                    float force = c.pull[e * 4 + size_t(l)] * scale;
                    if (!o.coarse.empty()) {  // and its share of what the long pieces carry
                        const int a = particleOf(c, g, k, l), col = a % o.gridX, row = a / o.gridX;
                        const int line = s == 0 ? o.cellX[size_t(col)] + (o.partX[size_t(col)] > 0.5f) : o.cellY[size_t(row)] + (o.partY[size_t(row)] > 0.5f);
                        const int piece = s == 0 ? o.cellY[size_t(row + 1)] : o.cellX[size_t(col + 1)];
                        const ChainSet& cs = o.coarse[0].chains[s];
                        const size_t ce = size_t(cs.groups[size_t(line / 4)].edges + piece), cl = size_t(line % 4);
                        if (cs.edges[ce].rest[cl] > 0) force += cs.pull[ce * 4 + cl] * scale * (rest / c.edges[e].k[l]) / (cs.edges[ce].rest[cl] / cs.edges[ce].k[cl]);
                    }
                    // cloth: strength is per metre; the width of a thread follows from its compliance
                    const float limit = o.kind == SoftKind::Cloth ? o.edgeStrength * o.perStretch * rest / maxf(c.edges[e].k[l], 1e-20f) : o.edgeStrength;
                    const int pa = particleOf(c, g, k, l), pb = particleOf(c, g, k + 1, l);
                    // What a contact holds back after the threads were solved does not show in their force: a cloth that caught on a
                    // post by one point would be drawn out for ever. From half as long again on the length itself tells.
                    if (const float long2 = lengthSq(at(o, pb) - at(o, pa)); long2 > 2.25f * rest * rest) force = maxf(force, (std::sqrt(long2) - rest) / maxf(c.edges[e].k[l], 1e-20f));
                    if (!(force > limit)) continue;
                    const Over v{force / limit, force, int32_t(s), int32_t(e), l, pa, pb};
                    int place = count;
                    while (place > 0 && worst[place - 1].ratio < v.ratio) --place;
                    if (place >= most) continue;
                    for (int j = std::min(count, most - 1); j > place; --j) worst[j] = worst[j - 1];
                    worst[place] = v;
                    count = std::min(count + 1, most);
                }
    }
    if (count == 0) return;
    for (int i = 0; i < count; ++i) {
        const Over& v = worst[i];
        o.chains[size_t(v.set)].edges[size_t(v.edge)].rest[v.lane] = -1;
        o.tears.push_back({-1, v.a, v.b, v.force});
        if (o.kind == SoftKind::Rope) { o.triDead[size_t(std::min(v.a, v.b))] = 1; continue; }
        for (int32_t k = o.triStart[size_t(v.a)]; k < o.triStart[size_t(v.a) + 1]; ++k) {
            const int32_t t = o.triList[size_t(k)];
            for (int j = 0; j < 3; ++j) if (int(o.tris[size_t(t * 3 + j)]) == v.b) o.triDead[size_t(t)] = 1;
        }
    }
    if (o.kind == SoftKind::Cloth) {
        // a cell that lost a triangle keeps only the diagonal that is an edge of the other one
        if (o.gridX > 0) {
            for (PairBlock& b : o.pairs.blocks)
                for (int l = 0; l < 4; ++l) {
                    if (b.rest[l] < 0) continue;
                    const int lo = std::min(b.a[l] % o.gridX, b.b[l] % o.gridX), r = b.a[l] / o.gridX;
                    const size_t cell = size_t(r * (o.gridX - 1) + lo);
                    const int dead = o.triDead[cell * 2] + o.triDead[cell * 2 + 1];
                    const bool falls = b.a[l] % o.gridX == lo;           // "\": the edge of both triangles when r + c is even
                    if (dead == 2 || (dead == 1 && falls == (((r + lo) & 1) != 0))) b.rest[l] = -1;
                }
        } else {
            for (BendBlock& b : o.bends.blocks)
                for (int l = 0; l < 4; ++l) {
                    if (b.c[2][l] == 0 && b.c[3][l] == 0) continue;
                    int alive = 0;
                    for (int32_t k = o.triStart[size_t(b.p[0][l])]; k < o.triStart[size_t(b.p[0][l]) + 1]; ++k) {
                        const int32_t t = o.triList[size_t(k)];
                        for (int j = 0; j < 3; ++j) alive += int(o.tris[size_t(t * 3 + j)]) == b.p[1][l] && !o.triDead[size_t(t)];
                    }
                    if (alive < 2) for (int j = 0; j < 4; ++j) { b.c[j][l] = 0; b.rest[l] = 0; }
                }
        }
    }
    dropTorn(o);
    cutCoarse(o);
    buildAir(o);
}

}  // namespace d3::phys::dim3::soft
