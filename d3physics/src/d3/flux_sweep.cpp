// D3 Physics 3D: Flux - lattice sweeps.
//
// A bundle of parallel rays, one per cell of a layer, walks through the level along its main axis.
// Between two layers each ray may also step one cell sideways along either other axis; all rays of a
// direction step together, so they stay one per cell: nothing is interpolated, nothing gets lost.
// A ray is a register that keeps its value until it meets something. Therefore a sweep needs only
// the list of closed faces and the list of cells whose light is wanted, both sorted by layer; the
// empty space between them is free.
//
// Which layers a direction steps aside in is a matter of a phase. Slopes and phases change from
// cycle to cycle along a low-discrepancy sequence, so averaging over cycles converges to all
// directions and all phases.
//
// Two bundles that go opposite ways touch different sides of a probe, so four octants run at once on
// two sums; the result does not depend on the number of threads.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <cstring>

#include "flux_impl.h"

namespace d3::phys::dim3::flux {

using namespace d3::simd;

struct Event { uint16_t u, v; int32_t a, b; int32_t wall; };  // cell and surfels of side A and B
struct Spot { uint16_t u, v; int32_t probe; };
// A ray (a, b, 1) takes 1 + a + b steps for a way of |(a, b, 1)|: at least 1 / sqrt 3 per step.
static constexpr float kLeastShare = 0.577f;
struct Lists {
    struct Stream {
        std::vector<Event> ev;
        std::vector<int32_t> start;  // per layer
    } plain[3], special[3];          // faces across u, v, w
    std::vector<F4> out[3];          // of plain: ray after going from A to B, from B to A (2 * groups)
    std::vector<Spot> spots;
    std::vector<int32_t> spotStart;
};

Transport::Transport() : lists(new Lists) {}
Transport::~Transport() = default;
Transport& Transport::operator=(Transport&&) noexcept = default;

void Transport::init(Grid* g, int groupCount, int directions) {
    grid = g; n = g->n; groups = groupCount; perCycle = directions;
    surfels.clear(); walls.clear(); panes.clear(); shine.clear(); gloom.clear(); pass.clear();
    field = Field{}; next = Field{};
    for (auto& a : acc) a.clear();
    sum.clear();
    lists.reset(new Lists);
    for (Sweeper& s : sweeper) {
        s = Sweeper{};
        s.rays.assign(size_t(perCycle) * size_t(groups) * size_t(n) * size_t(2 * n), zero());
        s.row.assign(size_t(perCycle) * size_t(n), nullptr);
        s.out.assign(size_t(3 * groups), zero()); s.in = s.out;
    }
    escaped.assign(size_t(6 * groups), zero()); entered = escaped;
    record = Record{};
    axis = round = layer = 0;
    cycle = 0;
}

static uint32_t mix(uint32_t x) { x ^= x >> 16; x *= 0x7FEB352Du; x ^= x >> 15; x *= 0x846CA68Bu; return x ^ (x >> 16); }

Direction direction(uint64_t cycle, int k, int perCycle, int octant, int main) {
    const uint32_t i = uint32_t(cycle) * uint32_t(perCycle) + uint32_t(k), group = uint32_t(octant * 3 + main);
    // additive recurrence of the plastic number: evenly spread for any count of points
    const uint32_t a = mix(group + 1) + (i + 1) * 3242174889u, b = mix(group + 101) + (i + 1) * 2447445414u;
    Direction d;
    d.a = float(a >> 8) * (1.0f / 16777216.0f);
    d.b = float(b >> 8) * (1.0f / 16777216.0f);
    const float c = 1.0f / std::sqrt(1 + d.a * d.a + d.b * d.b);
    d.weight = c * c * c;  // solid angle of the square (da, db)
    d.phaseU = mix(i * 24u + group + 7919u);
    d.phaseV = mix(i * 24u + group + 104729u);
    return d;
}

// ---------------------------------------------------------------- lists

void Transport::beginLists(bool sound) {
    Field& f = next;
    f.n = n; f.groups = groups; f.h = grid->h;
    for (int a = 0; a < 3; ++a) f.corner[a] = grid->corner[a];
    const size_t cells = size_t(n) * size_t(n) * size_t(n);
    f.open.assign(cells, 7);
    f.probe.assign(cells, -1);
    surfels.clear(); walls.clear(); panes.clear(); pass.clear(); through.clear();
    sounding = sound;
    if (sound) lastIn.assign(size_t(3 * n) * size_t(n), -1);
}

void Transport::listPlane(const std::vector<SurfRow>& rows, int bz) {
    Field& f = next;
    const bool sound = sounding;
    const Grid& g = *grid;
    const int step[3] = {1, n, n * n};

    auto wanted = [&](int32_t cell) { f.probe[size_t(cell)] = 0; };
    for (int by = 0; by < g.bn; ++by) for (int bx = 0; bx < g.bn; ++bx) {
        int32_t code;
        const Page* p = g.pageAt(bx, by, bz, code);
        const int base = f.cellOf(bx * 8, by * 8, bz * 8);
        if (!p) {
            if (code == kSolidBrick)
                for (int z = 0; z < 8; ++z) for (int y = 0; y < 8; ++y) std::memset(&f.open[size_t(base + n * (y + n * z))], 8, 8);
            continue;
        }
        for (int z = 0; z < 8; ++z) for (int y = 0; y < 8; ++y) {
            const uint32_t solidRow = uint32_t(p->solid[z] >> (8 * y)) & 255u;
            const Face (*row)[3] = &p->face[8 * (y + 8 * z)];
            for (int x = 0; x < 8; ++x) {
                const int32_t cell = base + x + n * (y + n * z);
                const bool sa = (solidRow >> x) & 1;
                uint8_t open = sa ? 8 : 7;
                for (int axis1 = 0; axis1 < 3; ++axis1) {
                    const Face& c = row[x][axis1];
                    const int along = axis1 == 0 ? bx * 8 + x : (axis1 == 1 ? by * 8 + y : bz * 8 + z);
                    if (along == n - 1) { if (c.flags) open = uint8_t(open & ~(1 << axis1)); continue; }
                    bool sb;
                    if (axis1 == 0) sb = x < 7 ? (solidRow >> (x + 1)) & 1 : g.solidAt(bx * 8 + 8, by * 8 + y, bz * 8 + z);
                    else if (axis1 == 1) sb = y < 7 ? (p->solid[z] >> (x + 8 * (y + 1))) & 1 : g.solidAt(bx * 8 + x, by * 8 + 8, bz * 8 + z);
                    else sb = z < 7 ? (p->solid[z + 1] >> (x + 8 * y)) & 1 : g.solidAt(bx * 8 + x, by * 8 + y, bz * 8 + 8);
                    if (!c.flags && sa == sb) continue;
                    open = uint8_t(open & ~(1 << axis1));
                    if (sa && sb) continue;
                    Wall w{cell, -1, -1, 0, uint8_t(axis1), 0};
                    const bool clear = !(c.flags & kOpaque) && (c.flags & kClear);
                    auto side = [&](bool b) {
                        Surfel s;
                        s.cell = b ? cell + step[axis1] : cell;
                        s.surf = b ? c.surfB : c.surfA; s.normal = b ? c.nB : c.nA; s.t = b ? c.tB : c.tA;
                        s.axis = uint8_t(axis1); s.side = b ? 1 : 0;
                        const float along1 = get(unpackNormal(s.normal), axis1) * (b ? 1.0f : -1.0f);
                        s.tilted = along1 < 0.9995f ? 1 : 0;
                        if (s.tilted) w.tilted = 1;
                        (b ? w.b : w.a) = int32_t(surfels.size());
                        surfels.push_back(s);
                        wanted(s.cell);
                    };
                    if ((c.flags & kHasA) && !sa) side(false);
                    if ((c.flags & kHasB) && !sb) side(true);
                    const SurfRow& r = rows[(c.flags & kHasA) ? c.surfA : c.surfB];
                    if (clear && !sound) {
                        const float len = float(c.thick) * (1.0f / 255.0f) * g.h;
                        // glass with an inside and skins on the same line, behind each other: which row is whose?
                        const int halves = c.flags >> kSkinShift;
                        const SurfRow& skinRow = rows[(c.flags & kSkinA) || !(c.flags & kHasB) ? c.surfA : c.surfB];
                        const SurfRow& r = rows[(c.flags & kHasA) && !(halves && (c.flags & kSkinA) && (c.flags & kHasB)) ? c.surfA : c.surfB];
                        Pane pane;
                        const bool both = (c.flags & kHasA) && (c.flags & kHasB), inside = !(c.flags & (kHasA | kHasB));
                        pane.skin = !inside;
                        // Steps along a plate one cell thick are paid for where it is entered and left.
                        bool paid = false;
                        if (inside) for (int other = 0; other < 3 && !paid; ++other) if (other != axis1) for (int side1 = 0; side1 < 2; ++side1) {
                            const Face* q = g.faceAt(bx * 8 + x - (other == 0 && side1), by * 8 + y - (other == 1 && side1), bz * 8 + z - (other == 2 && side1), other);
                            paid = paid || (q && (q->flags & kClear) && (q->flags & (kHasA | kHasB)));
                        }
                        for (int j = 0; j < 4; ++j) {
                            const float x = float(j) * (1.0f / 3.0f);
                            float share, way;
                            if (pane.skin) { share = j ? 1 - (both ? paneReflection(x, r.ior) : fresnel(x, r.ior)) : 0; way = 1 / std::sqrt(maxf(1 - (1 - x * x) / (r.ior * r.ior), 1e-4f)); }
                            else { share = 1; way = paid ? 0 : kLeastShare + (1 - kLeastShare) * x; }
                            if (!c.thick && halves) share = 1;  // nothing but skins
                            for (int i = 0; i < 4; ++i) pane.t[j][i] = share * det::exp(-r.absorb[i] * len * way);
                            F4 t = load(pane.t[j]);
                            for (int s = halves; s > 0 && !inside; s -= 2) t *= skinTint(skinRow, s == 1, x);
                            store(pane.t[j], t);
                        }
                        if (panes.size() < 65534) { panes.push_back(pane); w.glass = uint16_t(panes.size()); }
                    }
                    if (sound) {
                        const size_t at = pass.size();
                        pass.resize(at + size_t(groups), zero());
                        const int32_t index = int32_t(walls.size());
                        const int c0 = axis1 == 0 ? by * 8 + y : bx * 8 + x, c1 = axis1 == 2 ? by * 8 + y : bz * 8 + z;
                        int32_t& in = lastIn[size_t((axis1 * n + c1) * n + c0)];
                        // mass law: 6 dB per doubling of the thickness; a skin counts with its nominal one
                        auto let = [&](const SurfRow& m, float len) {
                            const float ratio = maxf(len / m.refThickness, 1e-3f), loss = 1 / (ratio * ratio);
                            alignas(16) float t[8] = {0, 0, 0, 0, 0, 0, 0, 0};
                            for (int b = 0; b < kBands; ++b) t[b] = minf(1 - m.bounce[b], m.pass[b] * loss);  // what goes through is part of what is absorbed
                            return std::array<F4, 2>{load(t), load(t + 4)};
                        };
                        if (w.a >= 0 && w.b >= 0) {
                            // meshes only count their skins in `thick`: then what lies between the two sides
                            const int solid = c.thick > 8 ? c.thick : 255 - c.tA - c.tB;
                            const auto t = let(r, solid <= 1 ? r.refThickness : float(solid) * (1.0f / 255.0f) * g.h);
                            for (size_t gg = 0; gg < size_t(groups); ++gg) pass[at + gg] = t[gg];
                            through.push_back({w.a, w.b, index});
                        } else if (sb) in = index;
                        else if (sa && in >= 0 && w.b >= 0 && walls[size_t(in)].a >= 0) {
                            // a wall that holds the centres of a few cells
                            const Wall& first = walls[size_t(in)];
                            const int cells1 = (cell - first.cell) / step[axis1];
                            if (cells1 <= 4) {
                                const float len = (float(cells1) + 1 - (float(surfels[size_t(first.a)].t) + float(c.tB)) * (1.0f / 255.0f)) * g.h;
                                const auto t = let(rows[surfels[size_t(first.a)].surf], len);
                                for (size_t gg = 0; gg < size_t(groups); ++gg) pass[size_t(in) * size_t(groups) + gg] = pass[at + gg] = t[gg];
                                through.push_back({first.a, w.b, index});
                            }
                            in = -1;
                        }
                    }
                    walls.push_back(w);
                }
                f.open[size_t(cell)] = open;
            }
        }
    }
}

void Transport::endLists() {
    Field& f = next;
    const size_t cells = size_t(n) * size_t(n) * size_t(n);
    const int step[3] = {1, n, n * n};
    auto wanted = [&](int32_t cell) { f.probe[size_t(cell)] = 0; };
    // Questions are asked half a cell off a surface. If the surface is closer to the centre than
    // that, the answer lies between this cell and the next one.
    const int in = n - 1;
    for (const Surfel& s : surfels) {
        if (s.t >= 128) continue;
        const int dir = s.side ? step[s.axis] : -step[s.axis];
        const int c = s.axis == 0 ? s.cell % n : (s.axis == 1 ? (s.cell / n) % n : s.cell / (n * n));
        if (s.side ? c >= in : c <= 0) continue;
        const int32_t to = s.cell + dir, lower = s.side ? s.cell : to;
        if ((f.open[size_t(lower)] >> s.axis) & 1) wanted(to);
    }
    // and a sparse lattice everywhere
    for (int z = 2; z < n; z += 4) for (int y = 2; y < n; y += 4) for (int x = 2; x < n; x += 4) {
        const int32_t c = f.cellOf(x, y, z);
        if (!(f.open[size_t(c)] & 8)) wanted(c);
    }
    f.cells.clear();
    for (size_t c = 0; c < cells; ++c) {
        if (f.probe[c] < 0) continue;
        if (f.open[c] & 8) { f.probe[c] = -1; continue; }
        f.probe[c] = int32_t(f.cells.size());
        f.cells.push_back(int32_t(c));
    }
    for (int k = 0; k < 6; ++k) {
        border[k].resize(size_t(n) * size_t(n));
        const int a0 = k >> 1, a1 = (a0 + 1) % 3, a2 = (a0 + 2) % 3;
        for (int j = 0; j < n; ++j) for (int i = 0; i < n; ++i)
            border[k][size_t(i + n * j)] = f.open[size_t((k & 1 ? n - 1 : 0) * step[a0] + i * step[a1] + j * step[a2])] & 8 ? 0.0f : 1.0f;
    }
    f.cut.assign(f.cells.size() * 6, 255);
    for (const Surfel& s : surfels) f.cut[size_t(f.probe[size_t(s.cell)]) * 6 + size_t(2 * s.axis + s.side)] = s.t;
    const size_t six = f.cells.size() * 6 * size_t(groups);
    makeRoom(sum, six); sum.assign(six, zero());
    for (auto& a : acc) { makeRoom(a, six); a.resize(six); }
    shine.assign(surfels.size() * size_t(groups), zero());
    gloom.assign(surfels.size() * size_t(groups), zero());
}

// ---------------------------------------------------------------- one main axis

void Transport::beginSweeps() {
    axis = round = layer = 0;
    for (double& w : weight) w = 0;
    for (F4& e : escaped) e = zero();
    for (F4& e : entered) e = zero();
    if (record.nc > 0) record.rays.resize(size_t(24 * perCycle) * 3 * size_t(record.nc) * size_t(record.nc) * size_t(groups), zero());
    beginAxis();
}

void Transport::beginAxis() {
    Lists& l = *lists;
    const int A[3] = {(axis + 1) % 3, (axis + 2) % 3, axis};  // u, v, w
    auto coord = [&](int32_t cell, int a) { return a == 0 ? cell % n : (a == 1 ? (cell / n) % n : cell / (n * n)); };
    int kindOf[3];
    for (int k = 0; k < 3; ++k) kindOf[A[k]] = k;
    for (int k = 0; k < 3; ++k) { l.plain[k].start.assign(size_t(n) + 2, 0); l.special[k].start.assign(size_t(n) + 2, 0); }
    auto isSpecial = [&](const Wall& w) { return w.glass || w.tilted || sounding; };
    for (const Wall& w : walls) ++(isSpecial(w) ? l.special : l.plain)[kindOf[w.axis]].start[size_t(coord(w.cell, axis)) + 2];
    for (int k = 0; k < 3; ++k) for (auto* s : {&l.plain[k], &l.special[k]}) {
        for (size_t i = 2; i < s->start.size(); ++i) s->start[i] += s->start[i - 1];
        makeRoom(s->ev, size_t(s->start.back())); s->ev.resize(size_t(s->start.back()));
    }
    const size_t G = size_t(groups);
    for (int k = 0; k < 3; ++k) { makeRoom(l.out[k], l.plain[k].ev.size() * 2 * G); l.out[k].resize(l.plain[k].ev.size() * 2 * G); }
    for (size_t i = 0; i < walls.size(); ++i) {
        const Wall& w = walls[i];
        const int k = kindOf[w.axis];
        const bool sp = isSpecial(w);
        Lists::Stream& s = (sp ? l.special : l.plain)[k];
        const int32_t at = s.start[size_t(coord(w.cell, axis)) + 1]++;
        s.ev[size_t(at)] = {uint16_t(coord(w.cell, A[0])), uint16_t(coord(w.cell, A[1])), w.a, w.b, int32_t(i)};
        if (sp) continue;
        F4* o = &l.out[k][size_t(at) * 2 * G];
        for (size_t g = 0; g < G; ++g) {
            // into a solid the ray takes the colour of the surface along: harmless, and right for a
            // finer level that begins there
            const F4 a = w.a >= 0 ? shine[size_t(w.a) * G + g] : zero(), b = w.b >= 0 ? shine[size_t(w.b) * G + g] : zero();
            o[g] = w.b >= 0 ? b : a;
            o[G + g] = w.a >= 0 ? a : b;
        }
    }
    l.spotStart.assign(size_t(n) + 2, 0);
    for (int32_t c : next.cells) ++l.spotStart[size_t(coord(c, axis)) + 2];
    for (size_t i = 2; i < l.spotStart.size(); ++i) l.spotStart[i] += l.spotStart[i - 1];
    makeRoom(l.spots, next.cells.size()); l.spots.resize(next.cells.size());
    for (size_t i = 0; i < next.cells.size(); ++i) {
        const int32_t c = next.cells[i];
        l.spots[size_t(l.spotStart[size_t(coord(c, axis)) + 1]++)] = {uint16_t(coord(c, A[0])), uint16_t(coord(c, A[1])), int32_t(i)};
    }
    round = 0;
    beginRound();
}

// A ray that steps to a higher column moves the frame, not the data: cell u is column u - su, and
// with slopes up to 1 a ray crosses at most n columns, so 2 n of them never wrap.
void Transport::aim(Sweeper& s, int k) {
    const int U = (axis + 1) % 3, M = n - 1, zeroColumn = (s.octant >> U) & 1 ? 0 : n;
    F4* base = &s.rays[size_t(k) * size_t(n) * size_t(2 * n) * size_t(groups)];
    for (int v = 0; v < n; ++v) s.row[size_t(k * n + v)] = base + int64_t(((v - s.sv[k]) & M) * 2 * n + zeroColumn - s.su[k]) * groups;
}

void Transport::beginRound() {
    static const int kPlan[2][kSweepers] = {{0, 7, 4, 3}, {2, 5, 6, 1}};  // octants; pairs of opposites share a sum
    const int A[3] = {(axis + 1) % 3, (axis + 2) % 3, axis};
    inflow->prepare();
    for (int i = 0; i < kSweepers; ++i) {
        Sweeper& s = sweeper[i];
        s.octant = kPlan[round][i]; s.main = axis; s.lane = i >> 1;
        for (int g = 0; g < 3 * groups; ++g) s.out[size_t(g)] = s.in[size_t(g)] = zero();
        for (int k = 0; k < perCycle; ++k) {
            const Direction d = direction(cycle, k, perCycle, s.octant, axis);
            s.dir[k] = d;
            const float c = 1.0f / std::sqrt(1 + d.a * d.a + d.b * d.b), len[3] = {d.a * c, d.b * c, c};
            for (int m = 0; m < 3; ++m) {
                const bool neg = (s.octant >> A[m]) & 1;
                setAt(s.d[k], A[m], neg ? -len[m] : len[m]);
                weight[2 * A[m] + (neg ? 0 : 1)] += double(d.weight) * double(len[m]);
            }
            s.phaseU[k] = d.phaseU; s.phaseV[k] = d.phaseV;
            s.su[k] = s.sv[k] = 0;
            aim(s, k);
            const F4 w = splat(d.weight * c);
            for (int v = 0; v < n; ++v) for (int g = 0; g < groups; ++g) {
                F4 line[128];
                inflow->at(s, k, 2, v, g, line);
                F4* r = s.row[size_t(k * n + v)] + g;
                const float* air = &border[2 * axis + ((s.octant >> axis) & 1)][size_t(n * v)];
                F4 in = zero();
                for (int u = 0; u < n; ++u) { r[u * groups] = line[u]; in += line[u] * splat(air[u]); }
                s.in[size_t(2 * groups + g)] += in * w;
            }
        }
    }
    layer = 0;
}

int64_t Transport::axisCost() const {
    return (int64_t(walls.size()) * 2 + int64_t(next.cells.size()) * 3 + int64_t(n) * n) * perCycle * kSweepers;
}

bool Transport::advance(int layers, Jobs* jobs) {
    const int from = layer, to = std::min(n, layer + layers);
    inflow->prepare();
    auto one = [&](int, int b, int e, int) {
        for (int i = b; i < e; ++i) if (groups == 1) run<1>(sweeper[i], from, to); else run<2>(sweeper[i], from, to);
    };
    if (jobs && jobs->threads() > 1) jobs->chunks(kSweepers, 1, one); else one(0, 0, kSweepers, 0);
    layer = to;
    if (layer < n) return true;
    for (Sweeper& s : sweeper) for (int kind = 0; kind < 3; ++kind) {
        const int a = (axis + 1 + kind) % 3, side = 2 * a + ((s.octant >> a) & 1 ? 0 : 1);
        for (int g = 0; g < groups; ++g) { escaped[size_t(side * groups + g)] += s.out[size_t(kind * groups + g)]; entered[size_t(side * groups + g)] += s.in[size_t(kind * groups + g)]; }
    }
    return false;
}

void Transport::recordLayer(const Sweeper& s, int w) {
    const int U = (s.main + 1) % 3, V = (s.main + 2) % 3, W = s.main, nc = record.nc, G = groups;
    const int cu = int(record.corner[U] - grid->corner[U]), cv = int(record.corner[V] - grid->corner[V]), cw = int(record.corner[W] - grid->corner[W]);
    if (w < cw || w >= cw + nc || cu < 0 || cv < 0 || cu + nc > n || cv + nc > n) return;
    const auto neg = [&](int a) { return (s.octant >> a) & 1; };
    for (int k = 0; k < perCycle; ++k) {
        F4* rec = &record.rays[size_t(slotOf(s.octant, s.main, k, perCycle)) * 3 * size_t(nc) * size_t(nc) * size_t(G)];
        auto ray = [&](int u, int v) { return s.row[size_t(k * n + v)] + u * G; };
        const size_t sq = size_t(nc) * size_t(nc) * size_t(G);
        const int fu = neg(U) ? cu + nc - 1 : cu, fv = neg(V) ? cv + nc - 1 : cv, fw = neg(W) ? cw + nc - 1 : cw;
        for (int i = 0; i < nc; ++i) for (int g = 0; g < G; ++g) {
            rec[size_t((w - cw) * nc + i) * size_t(G) + size_t(g)] = ray(fu, cv + i)[g];
            rec[sq + size_t((w - cw) * nc + i) * size_t(G) + size_t(g)] = ray(cu + i, fv)[g];
        }
        if (w == fw) for (int v = 0; v < nc; ++v) for (int u = 0; u < nc; ++u) for (int g = 0; g < G; ++g)
            rec[2 * sq + size_t(v * nc + u) * size_t(G) + size_t(g)] = ray(cu + u, cv + v)[g];
    }
}

// Rays leave through one side of the level and new ones come in on the other.
template <int G> void Transport::refillColumn(Sweeper& s, int k, int w) {  // the frame has moved already
    const bool neg = (s.octant >> ((axis + 1) % 3)) & 1;
    const int in = neg ? n - 1 : 0, out = neg ? -1 : n;
    const F4 weightF = splat(s.dir[k].weight * std::fabs(get(s.d[k], axis)));
    const float *airIn = &border[2 * ((axis + 1) % 3) + (neg ? 1 : 0)][size_t(n * w)], *airOut = &border[2 * ((axis + 1) % 3) + (neg ? 0 : 1)][size_t(n * w)];
    F4 line[128];
    for (int g = 0; g < G; ++g) {
        inflow->at(s, k, 0, w, g, line);
        F4 gone = zero(), came = zero();
        for (int v = 0; v < n; ++v) {
            F4* r = s.row[size_t(k * n + v)] + g;
            gone += r[out * G] * splat(airOut[v]); came += line[v] * splat(airIn[v]);
            r[in * G] = line[v];
        }
        s.out[size_t(g)] += gone * weightF; s.in[size_t(g)] += came * weightF;  // the share that crosses here is |d_u / d_w|
    }
}
template <int G> void Transport::refillRow(Sweeper& s, int k, int w) {
    const bool neg = (s.octant >> ((axis + 2) % 3)) & 1;
    F4* r = s.row[size_t(k * n + (neg ? n - 1 : 0))];  // the row that left is the one that comes in
    const F4 weightF = splat(s.dir[k].weight * std::fabs(get(s.d[k], axis)));
    const float *airIn = &border[2 * ((axis + 2) % 3) + (neg ? 1 : 0)][size_t(w)], *airOut = &border[2 * ((axis + 2) % 3) + (neg ? 0 : 1)][size_t(w)];
    F4 line[128];
    for (int g = 0; g < G; ++g) {
        inflow->at(s, k, 1, w, g, line);
        F4 gone = zero(), came = zero();
        for (int u = 0; u < n; ++u) { gone += r[u * G + g] * splat(airOut[u * n]); came += line[u] * splat(airIn[u * n]); r[u * G + g] = line[u]; }
        s.out[size_t(G + g)] += gone * weightF; s.in[size_t(G + g)] += came * weightF;
    }
}

template <int G> void Transport::run(Sweeper& s, int from, int to) {
    const Lists& l = *lists;
    const int K = perCycle, N = n, W = axis, U = (axis + 1) % 3, V = (axis + 2) % 3;
    const bool negU = (s.octant >> U) & 1, negV = (s.octant >> V) & 1, negW = (s.octant >> W) & 1;
    F4* const* rows[8];
    F4 wu[8], wv[8], ww[8];
    float face[3][8], inside[8];  // places in the tables of the panes, times 3
    for (int k = 0; k < K; ++k) {
        rows[k] = &s.row[size_t(k) * size_t(N)];
        const float w = s.dir[k].weight;
        wu[k] = splat(w * std::fabs(get(s.d[k], U))); wv[k] = splat(w * std::fabs(get(s.d[k], V))); ww[k] = splat(w * std::fabs(get(s.d[k], W)));
        face[0][k] = 3 * std::fabs(get(s.d[k], U)); face[1][k] = 3 * std::fabs(get(s.d[k], V)); face[2][k] = 3 * std::fabs(get(s.d[k], W));
        const float way = 1 / (std::fabs(get(s.d[k], U)) + std::fabs(get(s.d[k], V)) + std::fabs(get(s.d[k], W)));
        inside[k] = clampf(3 * (way - kLeastShare) / (1 - kLeastShare), 0, 3);
    }
    F4* const A = acc[s.lane].data();
    const int sideU = (2 * U + (negU ? 0 : 1)) * G, sideV = (2 * V + (negV ? 0 : 1)) * G, sideW = (2 * W + (negW ? 0 : 1)) * G;
    const bool firstRound = round == 0;  // the first round fills every side once, the second adds

    // All faces across one axis in one layer, for the directions listed in ks.
    auto cross = [&](int kind, int at, bool neg, const int* ks, int count) {
        const Lists::Stream& p = l.plain[kind];
        const int du = kind == 0 && neg ? 1 : 0, dv = kind == 1 && neg ? 1 : 0;
        const F4* out = l.out[kind].data() + (neg ? G : 0);
        const Event* events = p.ev.data();
        const int b = p.start[size_t(at)], e = p.start[size_t(at) + 1];
        for (int i = b; i < e; ++i) {
            const F4* o = out + size_t(i) * 2 * G;
            const int u = (events[i].u + du) * G, v = events[i].v + dv;
            for (int c = 0; c < count; ++c) {
                F4* r = rows[ks[c]][v] + u;
                for (int g = 0; g < G; ++g) r[g] = o[g];
            }
        }
        const Lists::Stream& q = l.special[kind];
        for (int i = q.start[size_t(at)], e2 = q.start[size_t(at) + 1]; i < e2; ++i) {
            const Event& ev = q.ev[size_t(i)];
            const Wall& wall = walls[size_t(ev.wall)];
            const int in = neg ? ev.b : ev.a, go = neg ? ev.a : ev.b;
            const int u = (ev.u + du) * G, v = ev.v + dv;
            if (wall.glass) {
                const Pane& pane = panes[size_t(wall.glass) - 1];
                for (int c = 0; c < count; ++c) {
                    const float x = pane.skin ? face[kind][ks[c]] : inside[ks[c]];
                    const int j = x < 1 ? int(x) : (x < 2 ? 1 : 2);
                    const F4 t = load(pane.t[j]) + (load(pane.t[j + 1]) - load(pane.t[j])) * splat(x - float(j));
                    F4* r = rows[ks[c]][v] + u;
                    for (int g = 0; g < G; ++g) r[g] = r[g] * t + (go >= 0 ? shine[size_t(go) * G + size_t(g)] : zero());
                }
                continue;
            }
            const Vec3 nGo = wall.tilted && go >= 0 ? unpackNormal(surfels[size_t(go)].normal) : Vec3{};
            for (int c = 0; c < count; ++c) {
                F4* r = rows[ks[c]][v] + u;
                // The steps of a slanted surface: where a real ray of this direction could not have
                // left the surface, the ray goes on with the mean light of the place.
                const bool leaves = !wall.tilted || dot(nGo, s.d[ks[c]]) > 0;
                for (int g = 0; g < G; ++g) {
                    F4 o = zero();
                    if (go >= 0) o = (leaves ? shine : gloom)[size_t(go) * G + size_t(g)];
                    else if (in >= 0 && !sounding) o = shine[size_t(in) * G + size_t(g)];
                    // sound loses its part on the way into a wall and keeps the rest on the way out
                    if (sounding) o += in >= 0 ? r[g] * pass[size_t(ev.wall) * G + size_t(g)] : r[g];
                    r[g] = o;
                }
            }
        }
    };

    // Steps aside happen in two halves, before and after the middle of the layer, where the cells are read.
    int ks[8];
    auto aside = [&](int w) {
        int count = 0;
        for (int k = 0; k < K; ++k) {
            const uint32_t step = uint32_t(s.dir[k].a * 2147483520.0f), old = s.phaseU[k];
            s.phaseU[k] = old + step;
            if (s.phaseU[k] < old) ks[count++] = k;
        }
        if (count) {
            cross(0, w, negU, ks, count);
            for (int c = 0; c < count; ++c) { const int k = ks[c]; s.su[k] += negU ? -1 : 1; aim(s, k); refillColumn<G>(s, k, w); }
        }
        count = 0;
        for (int k = 0; k < K; ++k) {
            const uint32_t step = uint32_t(s.dir[k].b * 2147483520.0f), old = s.phaseV[k];
            s.phaseV[k] = old + step;
            if (s.phaseV[k] < old) ks[count++] = k;
        }
        if (count) {
            cross(1, w, negV, ks, count);
            for (int c = 0; c < count; ++c) { const int k = ks[c]; s.sv[k] += negV ? -1 : 1; aim(s, k); refillRow<G>(s, k, w); }
        }
    };

    int all[8];
    for (int k = 0; k < K; ++k) all[k] = k;
    for (int m = from; m < to; ++m) {
        const int w = negW ? N - 1 - m : m;
        aside(w);
        if (record.nc > 0) recordLayer(s, w);
        // ---- cells that want to know their light
        const Spot* spots = l.spots.data();
        for (int i = l.spotStart[size_t(w)], e = l.spotStart[size_t(w) + 1]; i < e; ++i) {
            const int u = spots[i].u * G, v = spots[i].v;
            F4* a = A + size_t(i) * 6 * G;
            for (int g = 0; g < G; ++g) {
                const F4 r0 = rows[0][v][u + g];
                F4 eu = r0 * wu[0], ev = r0 * wv[0], ew = r0 * ww[0];
                for (int k = 1; k < K; ++k) {
                    const F4 r = rows[k][v][u + g];
                    eu += r * wu[k]; ev += r * wv[k]; ew += r * ww[k];
                }
                if (firstRound) { a[sideU + g] = eu; a[sideV + g] = ev; a[sideW + g] = ew; }
                else { a[sideU + g] += eu; a[sideV + g] += ev; a[sideW + g] += ew; }
            }
        }
        aside(w);
        // ---- on to the next layer
        if (m < N - 1) cross(2, negW ? w - 1 : w, negW, all, K);
        else for (int k = 0; k < K; ++k) for (int g = 0; g < G; ++g) {
            F4 out = zero();
            const float* air = border[2 * W + (negW ? 0 : 1)].data();
            for (int v = 0; v < N; ++v) for (int u = 0; u < N; ++u) out += rows[k][v][u * G + g] * splat(air[u + N * v]);
            s.out[size_t(2 * G + g)] += out * ww[k];
        }
    }
}

void Transport::endAxis() {
    const size_t six = 6 * size_t(groups);
    for (size_t i = 0; i < lists->spots.size(); ++i) {
        const F4 *a = &acc[0][i * six], *b = &acc[1][i * six];
        F4* s = &sum[size_t(lists->spots[i].probe) * six];
        for (size_t k = 0; k < six; ++k) s[k] += a[k] + b[k];
    }
}

void Transport::finishSums() {
    F4 k[6];
    for (int s = 0; s < 6; ++s) k[s] = splat(float(3.14159265358979 / weight[s]));
    const size_t G = size_t(groups);
    for (auto* e : {&escaped, &entered}) for (size_t g = 0; g < G; ++g) {
        F4 all = zero();
        for (size_t s = 0; s < 6; ++s) all += (*e)[s * G + g] * k[s];
        (*e)[g] = all;
    }
    for (size_t p = 0; p < next.cells.size(); ++p)
        for (size_t s = 0; s < 6; ++s) for (size_t g = 0; g < G; ++g) sum[(p * 6 + s) * G + g] *= k[s];
}

// ---------------------------------------------------------------- questions

F4 evaluate(const F4* e, Vec3 n) {
    // E(n) - E(-n) = n . (net flux) holds for any light; E(n) + E(-n) is taken as a quadratic form.
    const F4 even = (e[0] + e[1]) * splat(n.x * n.x) + (e[2] + e[3]) * splat(n.y * n.y) + (e[4] + e[5]) * splat(n.z * n.z);
    const F4 odd = (e[0] - e[1]) * splat(n.x) + (e[2] - e[3]) * splat(n.y) + (e[4] - e[5]) * splat(n.z);
    return (even + odd) * splat(0.5f);
}

static bool openTo(const Field& f, int x, int y, int z, int axis, int dir) {  // may one step from this cell along the axis?
    int c[3] = {x, y, z};
    if (dir > 0 ? c[axis] >= f.n - 1 : c[axis] <= 0) return false;
    if (dir < 0) --c[axis];
    return (f.open[size_t(f.cellOf(c[0], c[1], c[2]))] >> axis) & 1;
}

bool gather(const Field& f, Vec3 p, int32_t cell, int group, F4 out[6]) {
    for (int s = 0; s < 6; ++s) out[s] = zero();
    if (!f.valid) return false;
    const float N = float(f.n);
    if (!(p.x >= 0 && p.y >= 0 && p.z >= 0 && p.x < N && p.y < N && p.z < N)) return false;
    const int c[3] = {cell % f.n, (cell / f.n) % f.n, cell / (f.n * f.n)};
    float t[3];
    for (int a = 0; a < 3; ++a) t[a] = clampf(get(p, a) - float(c[a]) - 0.5f, -0.5f, 0.5f);
    int dir[3];
    float w[3];
    for (int a = 0; a < 3; ++a) { dir[a] = t[a] < 0 ? -1 : 1; w[a] = std::fabs(t[a]); }
    bool reach[8] = {true};
    float weight = 0;
    const size_t G = size_t(f.groups);
    for (int m = 0; m < 8; ++m) {
        for (int a = 0; a < 3 && !reach[m]; ++a) {
            if (!((m >> a) & 1) || !reach[m ^ (1 << a)]) continue;
            const int q = m ^ (1 << a);
            reach[m] = openTo(f, c[0] + (q & 1 ? dir[0] : 0), c[1] + (q & 2 ? dir[1] : 0), c[2] + (q & 4 ? dir[2] : 0), a, dir[a]);
        }
        if (!reach[m]) continue;
        const int32_t probe = f.probe[size_t(f.cellOf(c[0] + (m & 1 ? dir[0] : 0), c[1] + (m & 2 ? dir[1] : 0), c[2] + (m & 4 ? dir[2] : 0)))];
        if (probe < 0) continue;
        const float k = (m & 1 ? w[0] : 1 - w[0]) * (m & 2 ? w[1] : 1 - w[1]) * (m & 4 ? w[2] : 1 - w[2]);
        if (k <= 0) continue;
        weight += k;
        const F4* e = &f.e[size_t(probe) * 6 * G + size_t(group)];
        for (size_t s = 0; s < 6; ++s) out[s] += e[s * G] * splat(k);
    }
    if (weight < 0.02f) {
        // far from every surface: the sparse lattice, as far as it can be seen from here
        for (int s = 0; s < 6; ++s) out[s] = zero();
        weight = 0;
        for (int m = 0; m < 8; ++m) {
            int q[3];
            float k = 1;
            for (int a = 0; a < 3; ++a) {
                const float x = (get(p, a) - 2.5f) * 0.25f, fl = std::floor(x);
                int i = int(fl) + ((m >> a) & 1);
                k *= (m >> a) & 1 ? x - fl : 1 - (x - fl);
                i = i < 0 ? 0 : (i > f.n / 4 - 1 ? f.n / 4 - 1 : i);
                q[a] = i * 4 + 2;
            }
            const int32_t probe = f.probe[size_t(f.cellOf(q[0], q[1], q[2]))];
            if (probe < 0) continue;
            int at[3] = {c[0], c[1], c[2]};
            bool seen = true;
            for (int guard = 0; guard < 16 && seen; ++guard) {
                int a = 0, far = 0;
                for (int i = 0; i < 3; ++i) if (std::abs(q[i] - at[i]) > far) { far = std::abs(q[i] - at[i]); a = i; }
                if (!far) break;
                const int d = q[a] > at[a] ? 1 : -1;
                seen = openTo(f, at[0], at[1], at[2], a, d);
                at[a] += d;
            }
            if (!seen) continue;
            k += 1e-3f;
            weight += k;
            const F4* e = &f.e[size_t(probe) * 6 * G + size_t(group)];
            for (size_t s = 0; s < 6; ++s) out[s] += e[s * G] * splat(k);
        }
        if (!(weight > 0)) return false;
    }
    const F4 k = splat(1.0f / weight);
    for (int s = 0; s < 6; ++s) out[s] *= k;
    return true;
}

size_t Transport::bytes() const {
    auto of = [](const auto& v) { return v.capacity() * sizeof(v[0]); };
    size_t b = of(surfels) + of(walls) + of(panes) + of(shine) + of(gloom) + of(pass) + of(through) + of(lastIn) + of(sum) + of(record.rays);
    for (const Field* f : {&field, &next}) b += of(f->probe) + of(f->open) + of(f->cut) + of(f->cells) + of(f->e);
    for (const auto& a : acc) b += of(a);
    for (int k = 0; k < 3; ++k) b += of(lists->plain[k].ev) + of(lists->plain[k].start) + of(lists->special[k].ev) + of(lists->special[k].start) + of(lists->out[k]);
    b += of(lists->spots) + of(lists->spotStart);
    for (const Sweeper& s : sweeper) b += of(s.rays) + of(s.row);
    return b;
}

}  // namespace d3::phys::dim3::flux
