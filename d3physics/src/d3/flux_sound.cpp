// D3 Physics 3D: Flux - sound.
//
// Three parts of what a listener hears, all of them energies in octave bands.
//   Straight: the chords of the shapes on the line of sight, each losing what its material loses.
//   Around: the shortest way through the air. It is spread from the listener once and serves every
//     source; a source follows it home, the string is pulled tight against the true shapes, and the
//     detour gives the loss by diffraction (Z. Maekawa's curve, limits as in ISO 9613-2).
//   Reverberation: the lattice sweeps with bands instead of colours. The listener is the source: by
//     reciprocity one field answers for every source. The decay time follows from the balance of the
//     field: energy stored, energy that meets the walls and energy lost there.
#include <algorithm>
#include <cmath>
#include <cstring>

#include "flux_impl.h"

namespace d3::phys::dim3 {

using namespace flux;
using namespace d3::simd;

static constexpr float kPiF = 3.14159265358979f;
static constexpr int kGroups = 2;
static constexpr int kEarCells = 64;
static constexpr int kSoundQuick = 3;          // cycles that replace what was known
static constexpr float kNearListener = 3.0f;   // m: a longer step is a new place
// Air at 20 degC and 70 % humidity, dB per km: ISO 9613-2, table 2.
static constexpr float kAirDbKm[kBands] = {0.3f, 1.1f, 2.8f, 5.0f, 9.0f, 22.9f, 76.6f};

static float airLoss(const FluxParams& p, int band) { return kAirDbKm[band] * (1.0f / 4342.945f) * clampf(p.airAbsorption, 0, 100); }  // 1/m
static float bandOf(const F4 v[kGroups], int b) { return lane(v[b >> 2], b & 3); }
static bool finite(const DVec3& p) { return std::isfinite(p.x) && std::isfinite(p.y) && std::isfinite(p.z); }

void Flux::Data::restartSound() {
    SoundState& s = sound;
    s.stage = Hear::Start;
    s.cursor = s.age = 0; s.credit = 0;
    s.asleep = s.wayValid = false;
    s.level = built.soundLevel;
    for (float& r : s.rt60) r = 0;
    s.volume = s.meanFreePath = s.open = 0;
    s.tr.field.valid = false;
    if (!s.on) {  // nobody listens: give the memory back
        s.tr = Transport{};
        for (Table& e : s.ear) e.init(0);
        s.toward = {}; s.way = {}; s.landed = {};
        for (auto& r : s.ring) r = {};
    }
    if (!s.on || levels.empty()) return;
    s.silence.fineCells = built.cells;
    s.tr.init(&levels[size_t(s.level)]->grid, kGroups, built.soundDirections);
    s.tr.inflow = &s.silence;
}

// ---------------------------------------------------------------- the shortest way

// Neighbours: six across a face (cost 10), twelve across an edge (14).
struct Stepping { int8_t x, y, z; uint8_t cost; };
static constexpr Stepping kSteps[18] = {
    {1, 0, 0, 10}, {-1, 0, 0, 10}, {0, 1, 0, 10}, {0, -1, 0, 10}, {0, 0, 1, 10}, {0, 0, -1, 10},
    {1, 1, 0, 14}, {-1, -1, 0, 14}, {1, -1, 0, 14}, {-1, 1, 0, 14}, {1, 0, 1, 14}, {-1, 0, -1, 14},
    {1, 0, -1, 14}, {-1, 0, 1, 14}, {0, 1, 1, 14}, {0, -1, -1, 14}, {0, 1, -1, 14}, {0, -1, 1, 14}};  // k ^ 1 goes back

static bool openStep(const Field& f, const int c[3], int axis, int dir) {
    if (dir > 0 ? c[axis] >= f.n - 1 : c[axis] <= 0) return false;
    int q[3] = {c[0], c[1], c[2]};
    if (dir < 0) --q[axis];
    return (f.open[size_t(f.cellOf(q[0], q[1], q[2]))] >> axis) & 1;
}
static bool openStep(const Field& f, const int c[3], const Stepping& s) {
    const int d[3] = {s.x, s.y, s.z};
    int a = 0;
    while (!d[a]) ++a;
    int b = a + 1;
    while (b < 3 && !d[b]) ++b;
    if (b == 3) return openStep(f, c, a, d[a]);
    int p[3] = {c[0], c[1], c[2]}, q[3] = {c[0], c[1], c[2]};
    p[a] += d[a]; q[b] += d[b];
    return openStep(f, c, a, d[a]) && openStep(f, p, b, d[b]) && openStep(f, c, b, d[b]) && openStep(f, q, a, d[a]);
}
// The cell of a point, or the nearest free one next to it. -1: none.
static int freeCell(const Field& f, const DVec3& p) {
    const DVec3 o = fieldCorner(f);
    const double inv = 1 / double(f.h), x[3] = {(p.x - o.x) * inv, (p.y - o.y) * inv, (p.z - o.z) * inv};
    int c[3];
    for (int a = 0; a < 3; ++a) { if (!(x[a] >= 0 && x[a] < double(f.n))) return -1; c[a] = int(x[a]); }
    if (!(f.open[size_t(f.cellOf(c[0], c[1], c[2]))] & 8)) return f.cellOf(c[0], c[1], c[2]);
    int best = -1;
    double near = 1e9;
    for (int k = 0; k < 6; ++k) {
        const int q[3] = {c[0] + kSteps[k].x, c[1] + kSteps[k].y, c[2] + kSteps[k].z}, a = k >> 1;
        if (q[a] < 0 || q[a] >= f.n || (f.open[size_t(f.cellOf(q[0], q[1], q[2]))] & 8)) continue;
        const double way = k & 1 ? x[a] - c[a] : c[a] + 1 - x[a];
        if (way < near) { near = way; best = f.cellOf(q[0], q[1], q[2]); }
    }
    return best;
}

int Flux::Data::spreadWay(int most) {
    SoundState& s = sound;
    const Field& f = s.tr.field;
    const int n = f.n;
    if (s.cursor == 0) {
        s.toward.assign(f.open.size(), 255);
        s.way.assign(f.open.size(), 65535);
        for (auto& r : s.ring) r.clear();
        for (int a = 0; a < 3; ++a) s.wayCorner[a] = f.corner[a];
        s.wayFrom = freeCell(f, s.at);
        s.wayCost = 0;
        s.wayValid = false;
        s.cursor = 1;
        if (s.wayFrom < 0) return 0;
        s.toward[size_t(s.wayFrom)] = 254;
        s.way[size_t(s.wayFrom)] = 0;
        s.ring[0].push_back(s.wayFrom);
    }
    int seen = 0, idle = 0;
    while (seen < most) {
        auto& r = s.ring[s.wayCost % 18];
        if (r.empty()) {
            if (++idle > 18 || s.wayCost > 65000) { s.wayValid = s.wayFrom >= 0; return 0; }
            ++s.wayCost;
            continue;
        }
        idle = 0;
        const int32_t cell = r.back();
        r.pop_back();
        ++seen;
        if (s.way[size_t(cell)] != s.wayCost) continue;  // a shorter way was found meanwhile
        const int c[3] = {cell % n, (cell / n) % n, cell / (n * n)};
        for (int k = 0; k < 18; ++k) {
            const Stepping& st = kSteps[k];
            const int x = c[0] + st.x, y = c[1] + st.y, z = c[2] + st.z;
            if (x < 0 || y < 0 || z < 0 || x >= n || y >= n || z >= n) continue;
            const size_t to = size_t(f.cellOf(x, y, z));
            const int cost = s.wayCost + st.cost;
            if (cost >= s.way[to] || !openStep(f, c, st)) continue;
            s.way[to] = uint16_t(cost);
            s.toward[to] = uint8_t(k ^ 1);
            s.ring[cost % 18].push_back(int32_t(to));
        }
    }
    return seen;
}

// Is the straight way between two points (in cells) free of closed faces?
static bool clearLine(const Field& f, Vec3 a, Vec3 b) {
    int c[3] = {}, e[3] = {}, dir[3] = {};
    float next[3], step[3];
    for (int k = 0; k < 3; ++k) {
        const float p = get(a, k), d = get(b, k) - p;
        c[k] = int(p); e[k] = int(get(b, k));
        if (c[k] < 0 || c[k] >= f.n || e[k] < 0 || e[k] >= f.n) return false;
        dir[k] = d > 0 ? 1 : -1;
        step[k] = d != 0 ? 1 / std::fabs(d) : 1e30f;
        next[k] = d != 0 ? (d > 0 ? float(c[k] + 1) - p : p - float(c[k])) * step[k] : 1e30f;
    }
    for (int guard = 0; guard < 3 * f.n; ++guard) {
        if (c[0] == e[0] && c[1] == e[1] && c[2] == e[2]) return true;
        const int k = next[0] <= next[1] && next[0] <= next[2] ? 0 : (next[1] <= next[2] ? 1 : 2);
        if (next[k] > 1.0001f) return true;
        if (!openStep(f, c, k, dir[k])) return false;
        c[k] += dir[k];
        next[k] += step[k];
    }
    return false;
}

// ---------------------------------------------------------------- one cycle of reverberation

int64_t Flux::Data::soundWork(int64_t budget) {
    SoundState& s = sound;
    if (!s.on || levels.empty()) return 0;
    Transport& t = s.tr;
    if (!t.grid) restartSound();
    Level& l = *levels[size_t(s.level)];
    int64_t used = 0;
    while (used < budget) {
        switch (s.stage) {
        case Hear::Start: {
            if (!l.grid.placed || l.stage == Stage::Refresh || l.grid.anyDirty) return used;  // the voxels are not ready
            const float far = length(between(s.used, s.at));
            const bool stepped = t.field.corner[0] != l.grid.corner[0] || t.field.corner[1] != l.grid.corner[1] || t.field.corner[2] != l.grid.corner[2];
            const bool changed = s.seenSmall != smallShape || stepped || far > 0.1f;
            if (s.seenBig != bigShape || !t.field.valid || far > kNearListener) s.age = 0;
            else if (changed) s.age = std::min(s.age, kSoundQuick + 2);
            else if (s.age >= kSoundQuick + std::max(1, params->settleCycles)) { s.asleep = true; return used; }
            s.asleep = false;
            s.seenBig = bigShape; s.seenSmall = smallShape;
            s.used = s.at;
            s.stage = Hear::Ear; s.cursor = 0;
            used += 1;
            break;
        }
        case Hear::Ear: {  // what the listener sees: walls of every kind close the view
            static const Vec3 F[6] = {{1, 0, 0}, {-1, 0, 0}, {0, 1, 0}, {0, -1, 0}, {0, 0, 1}, {0, 0, -1}}, U[6] = {{0, 1, 0}, {0, 1, 0}, {0, 0, 1}, {0, 0, 1}, {0, 1, 0}, {0, 1, 0}};
            static const std::vector<SurfRow> opaque;
            Table& e = s.ear[s.cursor];
            if (e.n != kEarCells) e.init(kEarCells);
            const int all[4] = {0, 0, e.n, e.n};
            e.persp = true; e.origin = s.used; e.reach = float(l.grid.n) * l.grid.h;
            e.f = F[s.cursor]; e.u = U[s.cursor]; e.r = cross(e.u, e.f);
            e.half = 1; e.cell = 2.0f / float(e.n);
            e.clearFixed(all);
            double lo[3], hi[3];
            const double at[3] = {s.used.x, s.used.y, s.used.z}, reach = double(e.reach);
            for (int a = 0; a < 3; ++a) { const float d = get(e.f, a); lo[a] = at[a] - (d > 0 ? 0 : reach); hi[a] = at[a] + (d < 0 ? 0 : reach); }
            int drawn = 0;
            boxes.visit({lo[0], lo[1], lo[2]}, {hi[0], hi[1], hi[2]}, [&](size_t k) {
                if (solids[k].alive && !(s.body >= 0 && solids[k].body == s.body)) { e.draw(solids[k], opaque, false, all); ++drawn; }
            });
            used += 10 + drawn / 2;
            if (++s.cursor == 6) { s.stage = Hear::Lists; s.cursor = 0; }
            break;
        }
        case Hear::Lists:
            if (l.stage == Stage::Refresh || l.grid.anyDirty) return used;
            if (s.cursor > 0 && s.gridVersion != l.grid.version) s.cursor = 0;  // light has moved on in the same voxels
            if (s.cursor == 0) { t.beginLists(true); s.gridVersion = l.grid.version; }
            if (s.cursor < l.grid.bn) {
                const size_t before = t.walls.size();
                t.listPlane(rows, s.cursor++);
                used += 2 + int64_t(t.n) * t.n / 200 + int64_t(t.walls.size() - before) / 12;
                break;
            }
            t.endLists();
            makeRoom(s.landed, t.surfels.size()); s.landed.resize(t.surfels.size());
            used += int64_t(t.n) * t.n * t.n / 800 + int64_t(t.walls.size()) / 40;
            s.stage = Hear::Shade; s.cursor = 0;
            break;
        case Hear::Shade: {
            // ---- straight from the listener, 1 W in every band
            const int total = int(t.surfels.size());
            const int e = int(std::min<int64_t>(total, s.cursor + std::max<int64_t>(64, (budget - used) * 12)));
            const Field& now = t.next;
            const Field& old = t.field;
            const int n = now.n;
            const Vec3 rel = between(s.used, l.grid.cornerPoint());  // the grid did not move since Lists: checked below
            int64_t shift[3];
            bool near = old.valid && s.age > 0;
            for (int a = 0; a < 3; ++a) { shift[a] = now.corner[a] - old.corner[a]; near = near && std::abs(shift[a]) < n; }
            const Vec3 base = rel + Vec3{float(now.corner[0] - l.grid.corner[0]), float(now.corner[1] - l.grid.corner[1]), float(now.corner[2] - l.grid.corner[2])} * now.h;
            for (int i = s.cursor; i < e; ++i) {
                const Surfel& f = t.surfels[size_t(i)];
                const int c[3] = {f.cell % n, (f.cell / n) % n, f.cell / (n * n)};
                const Vec3 normal = unpackNormal(f.normal);
                Vec3 p = base + Vec3{float(c[0]) + 0.5f, float(c[1]) + 0.5f, float(c[2]) + 0.5f} * now.h;
                p += axisVec(f.axis, (f.side ? -1.0f : 1.0f) * float(f.t) * (1.0f / 255.0f) * now.h);
                float sum = 0;
                const Vec3 u = axisVec((f.axis + 1) % 3, 0.25f * now.h), v = axisVec((f.axis + 2) % 3, 0.25f * now.h);
                for (int k = 0; k < 4; ++k) {  // four points: the surface may be close
                    const Vec3 q = p + u * (k & 1 ? 1.0f : -1.0f) + v * (k & 2 ? 1.0f : -1.0f);
                    const float r2 = maxf(lengthSq(q), 0.01f * now.h * now.h), cosine = -dot(normal, q);
                    if (cosine > 0) sum += cosine / (r2 * std::sqrt(r2));
                }
                if (sum > 0) {
                    const Vec3 a = vabs(p);
                    const int face = a.x >= a.y && a.x >= a.z ? (p.x > 0 ? 0 : 1) : (a.y >= a.z ? (p.y > 0 ? 2 : 3) : (p.z > 0 ? 4 : 5));
                    bool inside;
                    float check;
                    const float slack = now.h * (1.0f / 510);
                    sum *= lane(s.ear[face].look(p, normal, slack, inside, check), 0);
                    if (check > 0 && check < Table::kWholeWay && skinBetween(moved(s.used, p + normal * (1e-3f + slack)), p * -minf(check / length(p), 1), s.body, true)) sum = 0;
                }
                s.landed[size_t(i)] = sum * (0.25f / (4 * kPiF));
                F4 back[kGroups] = {zero(), zero()};
                if (near) {
                    const int64_t x = c[0] + shift[0], y = c[1] + shift[1], z = c[2] + shift[2];
                    if (x >= 0 && y >= 0 && z >= 0 && x < n && y < n && z < n) {
                        const int32_t q = old.probe[size_t(old.cellOf(int(x), int(y), int(z)))];
                        if (q >= 0) for (size_t g = 0; g < kGroups; ++g) {
                            F4 six[6];
                            for (size_t k = 0; k < 6; ++k) six[k] = old.e[(size_t(q) * 6 + k) * kGroups + g];
                            back[g] = max(evaluate(six, normal), zero());
                        }
                    }
                }
                const float* bounce = rows[f.surf].bounce;
                alignas(16) const float keep[8] = {bounce[0], bounce[1], bounce[2], bounce[3], bounce[4], bounce[5], bounce[6], 0};
                for (size_t g = 0; g < kGroups; ++g) {
                    t.gloom[size_t(i) * kGroups + g] = back[g] * splat(1 / kPiF);
                    t.shine[size_t(i) * kGroups + g] = load(keep + 4 * g) * (back[g] + splat(s.landed[size_t(i)])) * splat(1 / kPiF);
                }
            }
            used += 1 + (e - s.cursor) / 12;
            s.cursor = e;
            if (e < total) break;
            // ---- what falls straight on a thin wall also goes on behind it
            for (const Through& w : t.through) {
                for (size_t g = 0; g < kGroups; ++g) {
                    const F4 k = t.pass[size_t(w.wall) * kGroups + g] * splat(1 / kPiF);
                    t.shine[size_t(w.b) * kGroups + g] += k * splat(s.landed[size_t(w.a)]);
                    t.shine[size_t(w.a) * kGroups + g] += k * splat(s.landed[size_t(w.b)]);
                }
            }
            t.beginSweeps();
            used += int64_t(t.walls.size()) / 10 + int64_t(t.next.cells.size()) / 40;
            s.stage = Hear::Sweep;
            break;
        }
        case Hear::Sweep: {
            const int64_t perLayer = std::max<int64_t>(1, t.axisCost() * 3 / 2 / t.n);  // ns
            const int layers = int(std::clamp<int64_t>((budget - used) * 1000 / perLayer, 1, t.n)), from = t.layer;
            const bool more = t.advance(layers, jobs);
            used += 1 + perLayer * (t.layer - from) / 1000;
            if (more) break;
            if (t.round == 0) { t.round = 1; t.beginRound(); break; }
            t.endAxis();
            used += int64_t(t.next.cells.size()) / 20;
            if (t.axis < 2) { ++t.axis; t.beginAxis(); used += int64_t(t.walls.size()) / 10 + int64_t(t.next.cells.size()) / 50; }
            else s.stage = Hear::Finish;
            break;
        }
        case Hear::Finish:
            finishSound();
            used += int64_t(t.n) * t.n * t.n / 800 + int64_t(t.surfels.size()) / 20;
            s.stage = Hear::Way; s.cursor = 0;
            break;
        case Hear::Way: {
            const int seen = spreadWay(int(std::clamp<int64_t>((budget - used) * 12, 64, 1 << 30)));
            used += 1 + seen / 12;
            if (seen > 0) break;
            s.stage = Hear::Start;
            return used;
        }
        }
    }
    return used;
}

// The balance of the cycle: how much energy fills the air, meets the walls and is lost there.
void Flux::Data::finishSound() {
    SoundState& s = sound;
    Transport& t = s.tr;
    t.finishSums();
    Field& now = t.next;
    const Field& old = t.field;
    const int n = now.n;
    const float area = now.h * now.h, volume = area * now.h;
    const float blend = s.age < kSoundQuick ? 1.0f : 1.0f / float(s.age - kSoundQuick + 2);
    F4 stored[kGroups], hits[kGroups], lost[kGroups], born[kGroups];
    for (size_t g = 0; g < kGroups; ++g) stored[g] = hits[g] = lost[g] = born[g] = zero();
    const auto fluence = [&](int32_t probe, size_t g) {  // over all directions, from six sides: exact for even light
        const F4* e = &t.sum[size_t(probe) * 6 * kGroups + g];
        return (e[0] + e[2] + e[4] + e[6] + e[8] + e[10]) * splat(2.0f / 3.0f);
    };
    // ---- walls
    std::vector<F4>& in = t.gloom;  // not needed any more: energy on each surfel
    for (size_t i = 0; i < t.surfels.size(); ++i) {
        const Surfel& f = t.surfels[i];
        const Vec3 normal = unpackNormal(f.normal);
        const int32_t probe = now.probe[size_t(f.cell)];
        const float* bounce = rows[f.surf].bounce;
        alignas(16) const float keep[8] = {bounce[0], bounce[1], bounce[2], bounce[3], bounce[4], bounce[5], bounce[6], 1};
        const float na = get(normal, f.axis), over = (float(f.t) * (1.0f / 255.0f) - 0.5f) * volume * na * na;
        const F4 a = splat(area * surfelShare(normal));
        for (size_t g = 0; g < kGroups; ++g) {
            F4 six[6];
            for (size_t k = 0; k < 6; ++k) six[k] = t.sum[(size_t(probe) * 6 + k) * kGroups + g];
            const F4 e = max(evaluate(six, normal), zero()) * a, k = load(keep + 4 * g);
            in[i * kGroups + g] = e;
            hits[g] += e;
            lost[g] += e * (splat(1.0f) - k);
            born[g] += k * splat(s.landed[i]) * a;
            stored[g] += fluence(probe, g) * splat(over);  // the surface is not in the middle of the face
        }
    }
    for (const Through& w : t.through) {
        const F4 a = splat(area * surfelShare(unpackNormal(t.surfels[size_t(w.a)].normal)));
        for (size_t g = 0; g < kGroups; ++g) {
            const F4 k = t.pass[size_t(w.wall) * kGroups + g];
            lost[g] = lost[g] - k * (in[size_t(w.a) * kGroups + g] + in[size_t(w.b) * kGroups + g]);
            born[g] += k * splat(s.landed[size_t(w.a)] + s.landed[size_t(w.b)]) * a;
        }
    }
    for (size_t g = 0; g < kGroups; ++g) {
        const F4 out = t.escaped[g] * splat(area);
        hits[g] += out; lost[g] += out;
        if (g == 0) s.open += ((lane(lost[0], 3) > 0 ? clampf(lane(out, 3) / lane(lost[0], 3), 0, 1) : 0) - s.open) * blend;
    }
    // ---- air: cells of their own, the others as the lattice point of their block
    float sum1 = 0, sum2 = 0;  // of the band of 1 kHz
    for (int bz = 0; bz < n; bz += 4) for (int by = 0; by < n; by += 4) for (int bx = 0; bx < n; bx += 4) {
        const int32_t middle = now.probe[size_t(now.cellOf(bx + 2, by + 2, bz + 2))];
        F4 own[kGroups] = {zero(), zero()};
        int with = 0, without = 0;
        for (int z = bz; z < bz + 4; ++z) for (int y = by; y < by + 4; ++y) for (int x = bx; x < bx + 4; ++x) {
            const size_t c = size_t(now.cellOf(x, y, z));
            const int32_t p = now.probe[c];
            if (p >= 0) {
                for (size_t g = 0; g < kGroups; ++g) own[g] += fluence(p, g);
                const float v = lane(fluence(p, 0), 3);
                sum1 += v; sum2 += v * v;
                ++with;
            } else without += !(now.open[c] & 8);
        }
        F4 other[kGroups] = {zero(), zero()};
        if (middle >= 0) for (size_t g = 0; g < kGroups; ++g) other[g] = fluence(middle, g);
        else if (with) for (size_t g = 0; g < kGroups; ++g) other[g] = own[g] * splat(1.0f / float(with));
        const float v = lane(other[0], 3);
        sum1 += v * float(without); sum2 += v * v * float(without);
        for (size_t g = 0; g < kGroups; ++g) stored[g] += (own[g] + other[g] * splat(float(without))) * splat(volume);
    }
    // ---- decay time, and the level at which losses match the source
    alignas(16) float level[8] = {1, 1, 1, 1, 1, 1, 1, 0};
    for (int b = 0; b < kBands; ++b) {
        const float w = bandOf(stored, b), h = bandOf(hits, b), x = bandOf(lost, b), q = bandOf(born, b);
        float rt = 0;
        if (w > 0 && h > 0) {
            const float share = clampf(x / h, 1e-5f, 0.99f), path = w / h;
            rt = 13.815511f / (speedOfSound * (-det::log(1 - share) / path + airLoss(*params, b)));
            if (b == 3) s.meanFreePath += (path - s.meanFreePath) * blend;
            level[b] = x > 0 ? clampf(q / x, 0, 1e5f) : 1;
        }
        s.rt60[b] += (rt - s.rt60[b]) * blend;
    }
    s.volume += ((sum2 > 0 ? sum1 * sum1 / sum2 * volume : 0) - s.volume) * blend;
    // ---- mix with what was known
    int64_t shift[3];
    bool near = old.valid && blend < 1;
    for (int a = 0; a < 3; ++a) { shift[a] = now.corner[a] - old.corner[a]; near = near && std::abs(shift[a]) < n; }
    for (size_t p = 0; p < now.cells.size(); ++p) {
        const int32_t cell = now.cells[p];
        const int64_t x = cell % n + shift[0], y = (cell / n) % n + shift[1], z = cell / (n * n) + shift[2];
        const int32_t q = near && x >= 0 && y >= 0 && z >= 0 && x < n && y < n && z < n ? old.probe[size_t(old.cellOf(int(x), int(y), int(z)))] : -1;
        for (size_t k = 0; k < 6; ++k) for (size_t g = 0; g < kGroups; ++g) {
            const F4 v = t.sum[(p * 6 + k) * kGroups + g] * load(level + 4 * g);
            F4& o = t.sum[(p * 6 + k) * kGroups + g];  // in place
            if (q < 0) { o = v; continue; }
            const F4 w = old.e[(size_t(q) * 6 + k) * kGroups + g];
            o = w + (v - w) * splat(blend);
        }
    }
    now.valid = true;
    std::swap(t.sum, now.e);
    std::swap(t.field, t.next);
    std::swap(t.sum, t.next.e);
    ++t.cycle;
    ++s.age;
}

// ---------------------------------------------------------------- questions

void Flux::setListener(const DVec3& p, int body) {
    if (!finite(p)) return;
    SoundState& s = d_->sound;
    s.at = p; s.body = body;
    if (s.on) return;
    s.on = true;
    s.used = p;
    d_->restartSound();
}
void Flux::clearListener() {
    d_->sound.on = false;
    d_->restartSound();
}

RoomSound Flux::room() const {
    const SoundState& s = d_->sound;
    RoomSound r;
    if (!s.on || !s.tr.field.valid) return r;
    for (int b = 0; b < kBands; ++b) r.rt60[b] = s.rt60[b];
    r.volume = s.volume; r.meanFreePath = s.meanFreePath; r.open = s.open;
    r.ready = s.age >= kSoundQuick;
    return r;
}

SoundPath Flux::soundPath(const DVec3& source, int sourceBody) const {
    SoundPath r;
    const Data& d = *d_;
    const SoundState& s = d.sound;
    if (!s.on || !finite(source)) return r;
    const Vec3 line = between(s.at, source);
    r.distance = r.pathLength = length(line);
    const float free2 = 1 / maxf(lengthSq(line), 0.01f);
    // ---- straight
    float lossDb[kBands] = {};
    bool blocked = false;
    d.alongSegment(s.at, line, s.body, [&](uint16_t surf, float len, float) {
        if (len < 1e-4f) return;
        blocked = true;
        const SurfRow& w = d.rows[surf];
        // mass law: 6 dB for twice the thickness
        const float more = 8.6858896f * det::log(maxf(len / w.refThickness, 1e-3f));
        for (int b = 0; b < kBands; ++b) lossDb[b] += maxf(w.lossDb[b] + more, 0);
    }, sourceBody);
    for (int b = 0; b < kBands; ++b) r.direct[b] = free2 * det::exp(-0.23025851f * minf(lossDb[b], 300) - airLoss(*d.params, b) * r.distance);
    Vec3 corner = line;
    r.reached = !blocked;
    // ---- around
    const Field& f = s.tr.field;
    if (blocked && s.wayValid && f.valid) {
        constexpr int kMost = 1024;
        int32_t path[kMost];  // from the source to the listener
        int count = 0;
        Field at;             // only its place: the field of the way may be older than the published one
        at.n = f.n; at.h = f.h;
        for (int a = 0; a < 3; ++a) at.corner[a] = s.wayCorner[a];
        const DVec3 o = fieldCorner(f), wo = fieldCorner(at);
        const float inv = 1 / f.h;
        int32_t c = f.corner[0] == s.wayCorner[0] && f.corner[1] == s.wayCorner[1] && f.corner[2] == s.wayCorner[2] ? freeCell(f, source) : -1;
        if (c < 0) {
            const Vec3 q = between(wo, source) * inv;
            if (q.x >= 0 && q.y >= 0 && q.z >= 0 && q.x < float(f.n) && q.y < float(f.n) && q.z < float(f.n)) c = f.cellOf(int(q.x), int(q.y), int(q.z));
        }
        const int n = f.n;
        while (c >= 0 && count < kMost) {
            const uint8_t k = s.toward[size_t(c)];
            if (k == 255) { count = 0; break; }
            path[count++] = c;
            if (k == 254) break;
            c += kSteps[k].x + n * (kSteps[k].y + n * kSteps[k].z);
        }
        if (count > 0 && count < kMost) {
            const Vec3 ear = between(o, s.at) * inv, mouth = between(o, source) * inv, moved0 = between(o, wo) * inv;
            auto centre = [&](int i) { const int32_t q = path[i]; return moved0 + Vec3{float(q % n) + 0.5f, float((q / n) % n) + 0.5f, float(q / (n * n)) + 0.5f}; };
            // voxels choose the corners, the true shapes decide
            auto freeWay = [&](Vec3 a, Vec3 b) {
                bool ok = true;
                d.alongSegment(moved(o, a * f.h), (b - a) * f.h, s.body, [&](uint16_t, float len, float) { ok = ok && len < 1e-4f; }, sourceBody);
                return ok;
            };
            constexpr int kCorners = 12;
            Vec3 p[kCorners + 2];
            int m = 1;
            p[0] = ear;
            for (int i = count - 1; m <= kCorners && !(clearLine(f, p[m - 1], mouth) && freeWay(p[m - 1], mouth));) {
                int best = i, misses = 0;
                for (int j = i; j >= 0 && misses < 6; --j) if (clearLine(f, p[m - 1], centre(j))) { best = j; misses = 0; } else ++misses;
                while (best < i && !freeWay(p[m - 1], centre(best))) best = (best + i + 1) / 2;
                if (best == i && i > 0) best = i - 1;  // always on
                p[m++] = centre(best);
                i = best;
                if (i == 0) break;
            }
            p[m] = mouth;
            auto furthest = [&](auto&& free) {  // of 0..1
                float good = 0, bad = 1;
                for (int k = 0; k < 6; ++k) { const float half = 0.5f * (good + bad); (free(half) ? good : bad) = half; }
                return good;
            };
            auto pull = [&] {  // each corner towards the line between its neighbours; corners not needed go
                for (int i = 1; i < m; ++i) {
                    const Vec3 a = p[i - 1], b = p[i + 1], ab = b - a, at0 = p[i];
                    if (freeWay(a, b)) { for (int k = i; k < m; ++k) p[k] = p[k + 1]; --m; --i; continue; }
                    const float len2 = lengthSq(ab), u = len2 > 0 ? clampf(dot(at0 - a, ab) / len2, 0, 1) : 0;
                    const Vec3 to = a + ab * u - at0;
                    if (lengthSq(to) < 1e-6f || !freeWay(a, at0) || !freeWay(at0, b)) continue;
                    p[i] += to * furthest([&](float t) { return freeWay(a, at0 + to * t) && freeWay(at0 + to * t, b); });
                }
            };
            pull();
            for (int round = 0; round < 3; ++round) {
                // one corner may stand for two edges close together: cut it off
                for (int i = 1; i < m && m <= kCorners; ++i) {
                    const Vec3 a = p[i - 1] - p[i], b = p[i + 1] - p[i], at0 = p[i];
                    const float reach = minf(length(a), length(b));
                    if (reach < 0.05f || !freeWay(p[i - 1], at0) || !freeWay(at0, p[i + 1])) continue;
                    const Vec3 ua = normalize(a) * reach, ub = normalize(b) * reach;
                    const float t = furthest([&](float k) { return freeWay(at0 + ua * k, at0 + ub * k); });
                    if (t * reach < 0.02f) continue;
                    for (int k = m + 1; k > i + 1; --k) p[k] = p[k - 1];
                    p[i] = at0 + ua * t; p[i + 1] = at0 + ub * t;
                    ++m; ++i;
                }
                pull();
            }
            float len = 0;
            for (int i = 0; i < m; ++i) len += length(p[i + 1] - p[i]);
            r.pathLength = maxf(len * f.h, r.distance);
            r.reached = true;
            corner = p[1] - ear;
            const float detour = r.pathLength - r.distance, spread = 1 / maxf(r.pathLength * r.pathLength, 0.01f);
            int bends = 0;
            for (int i = 1; i < m; ++i) {
                const Vec3 a = normalize(p[i] - p[i - 1]), b = normalize(p[i + 1] - p[i]);
                bends += dot(a, b) < 0.996f;  // 5 degrees
            }
            for (int b = 0; b < kBands; ++b) {
                const float fresnelNumber = 2 * detour * kBandHz[b] / d.speedOfSound;
                const float drop = minf(4.3429448f * det::log(3 + 20 * fresnelNumber), bends > 1 ? 25.0f : 20.0f);
                r.around[b] = spread * det::exp(-0.23025851f * drop - airLoss(*d.params, b) * r.pathLength);
            }
        }
    }
    r.delay = r.pathLength / d.speedOfSound;
    // ---- where it seems to come from: the louder way at 500 Hz to 2 kHz
    const float e0 = r.direct[2] + r.direct[3] + r.direct[4], e1 = r.around[2] + r.around[3] + r.around[4];
    r.direction = normalize(normalize(line) * e0 + normalize(corner) * e1);
    for (int b = 0; b < kBands; ++b) {
        const float open = free2 * det::exp(-airLoss(*d.params, b) * r.distance);
        r.occlusion[b] = 1 - std::sqrt(clampf((r.direct[b] + r.around[b]) / open, 0, 1));
    }
    // ---- reverberation, by reciprocity: a source of 1 W has 1 / 4 pi at 1 m
    if (f.valid) {
        const Vec3 q = between(fieldCorner(f), source) * (1 / f.h);
        const int32_t home = d.homeCell(f, source);
        for (int g = 0; g < kGroups; ++g) {
            F4 six[6];
            if (home < 0 || !gather(f, q, home, g, six)) break;
            alignas(16) float e[4];
            store(e, max((six[0] + six[1] + six[2] + six[3] + six[4] + six[5]) * splat(2.0f / 3.0f), zero()));
            for (int k = 0; k < 4 && 4 * g + k < kBands; ++k) {
                const int b = 4 * g + k;
                // the air takes its part of every way: as much as it shortens the decay
                const float decay = s.rt60[b] > 0 ? 13.815511f / (s.rt60[b] * d.speedOfSound) : 0;
                r.reverb[b] = 4 * kPiF * e[k] * (decay > 0 ? clampf(1 - airLoss(*d.params, b) / decay, 0, 1) : 1);
            }
        }
    }
    return r;
}

// ---------------------------------------------------------------- bridge

void Flux::setListener3D(const Point3D& p) { setListener({p.x, p.y, p.z}); }
SoundArrival3D Flux::soundPath3D(const Point3D& source) const {
    const SoundPath p = soundPath({source.x, source.y, source.z});
    SoundArrival3D a;
    a.delay = p.delay;
    a.direction[0] = p.direction.x; a.direction[1] = p.direction.y; a.direction[2] = p.direction.z;
    for (int b = 0; b < kBands; ++b) {
        a.direct[b] = std::sqrt(p.direct[b] + p.around[b]);
        a.reverb[b] = std::sqrt(p.reverb[b]);
        a.occlusion[b] = p.occlusion[b];
        a.rt60[b] = d_->sound.rt60[b];
    }
    return a;
}

}  // namespace d3::phys::dim3
