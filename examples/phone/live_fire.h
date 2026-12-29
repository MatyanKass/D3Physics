// Live fire: which boxes of burning gas there are, where they stand, and the list of passes that the graphics chip runs for them
// (shaders/live*.glsl). One place for the page and the native demo: both only walk through the list. A box follows its fire and
// takes its gas along; wind, blasts and everything solid near by act on it. For the picture only, nothing goes back.
//
// The method is that of Stam (Stable fluids, 1999) with MacCormack's transport, one large time step a picture and a few rounds of
// multigrid for the pressure, begun from the pressure of the step before.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstring>
#include <vector>

#include "fire_event.h"

namespace d3fire {

// Records in FrameData::fires, 16 floats: where it burns, how wide (m); what (0 wood, 1 gas, 2 petrol on the ground, 3 a ball of petrol going up, 4 a charge); of a blast: 11 how light the dust is 0..1, 12 s since it went off, a number of its own; 0..1 how
// fiercely; a number of its own; ground below it (m); how it moves (m/s); spare.
constexpr int kFireFloats = 16, kFires = 12;
// In FrameData::solids, 20 floats, as uList in live_solid.frag.glsl, but in the world: middle, kind; half size, how much it
// burns; turn; velocity, share of fuel; spin, seed.
constexpr int kSolidFloats = 20, kSolids = 48, kBoxSolids = 14, kSources = 6;

// How much the glowing soot of a wood fire hides of what is behind it, 1/m at full soot. The one number for how dense a flame looks.
constexpr float kSootHides = 6.5f;

// n: cells of the velocity. What burns (fuel, soot, heat) has cells half as wide, 2 n: that is what is seen, and it costs far less than a
// finer velocity, for the pressure is solved on n. What so coarse a velocity lacks is stirred in on the way (Kim and others, Wavelet turbulence, 2008).
struct LiveLevel { int boxes, n[3], cols; };
inline LiveLevel liveLevel(int look) {   // by the look of fire; none: films
    const LiveLevel l[4] = {{0, {0, 0, 0}, 1}, {1, {28, 40, 28}, 7}, {2, {48, 72, 48}, 12}, {2, {56, 84, 56}, 14}};
    return l[std::clamp(look, 0, 3)];
}

enum LiveTex { V0, V1, S0, S1, S2, Grow, Curl, Solid, P0, P1, Q0, Q1, R0, R1, L0, L1, Heat, Walls, kLiveTex };
enum LiveProg { SolidPass, CarryPass, BurnPass, CurlPass, PushPass, DivPass, RelaxPass, DownPass, UpPass, FreePass, ShadePass, GatherPass, kLivePasses };
inline const char* liveProgram(int i) {
    const char* n[kLivePasses] = {"live_solid", "live_carry", "live_burn", "live_curl", "live_push", "live_div", "live_relax", "live_down", "live_up", "live_free", "live_shade", "live_gather"};
    return n[i];
}
struct LivePass { float prog, box, dst, dst2, w, h, tex[4], list, spare, p[36]; };   // 48 floats; tex < 0: none; list: 1 = set uList from the box
struct LiveView { float at[4], n[4], look[4], air[4], go[4], field, shade, mid[3], radius, far, box, tone[4]; };   // 32 floats: the uniforms of live.frag; tone: colour of the cold smoke or dust
static_assert(sizeof(LivePass) == 48 * 4 && sizeof(LiveView) == 32 * 4);

class LiveFire {
public:
    static constexpr int kBoxes = 2, kListFloats = 92 * 4;
    std::vector<LivePass> passes;
    std::vector<LiveView> views;
    float list[kBoxes][kListFloats] = {};

    // The size of the textures of a box, dots.
    static void size(const LiveLevel& l, int tex, int* wh) {
        const int d = tex >= R0 && tex <= R1 ? 4 : tex >= Q0 && tex <= Q1 ? 2 : 1, m = (tex >= S0 && tex <= Grow) || tex == Solid ? 2 : 1, nz = l.n[2] * m / d, cols = l.cols;
        wh[0] = l.n[0] * m / d * std::min(cols, nz); wh[1] = l.n[1] * m / d * ((nz + cols - 1) / cols);
    }
    void reset() { for (Box& b : box_) b = Box{}; last_ = -1; fading = false; }
    // Before the cells change in size: the boxes give way to the films first, so that no fire jumps. True once nothing shows any more.
    bool fading = false;
    bool fade() { fading = true; for (const Box& b : box_) if (b.on && b.show > 0) return false; return true; }
    // The fire at that place is shown live.
    float shows(float x, float y, float z) const {   // 0..1
        for (const Box& b : box_) if (b.on) for (int i = 0; i < b.fires; ++i) if (std::fabs(b.fireAt[i][0] - x) + std::fabs(b.fireAt[i][1] - y) + std::fabs(b.fireAt[i][2] - z) < 0.8f) return b.show;
        return 0;
    }

    // Where the live boxes are, 8 floats each: corner, sizes, m; how much they show 0..1; spare. For the smoke beyond them.
    void space(float* out) const {
        for (int i = 0; i < kBoxes; ++i) for (int k = 0; k < 8; ++k) { const Box& b = box_[i]; out[i * 8 + k] = !b.on || k == 7 ? 0 : k < 3 ? float(b.at[k]) * b.dx - more(i, k) : k < 6 ? float(level_.n[k - 3]) * b.dx + 2 * more(i, k - 3) : b.show; }
    }

    float more(int box, int k) const { const auto& b = box_[box]; return b.kind == 4 && k != 1 ? 0.35f * float(level_.n[k]) * b.dx : 0.0f; }   // the dust of a charge that has got out of the box is not shown twice

    // One picture later. now: s, evenly running; eye.
    void step(const FrameData& f, const LiveLevel& level, double now, float ex, float ey, float ez) {
        passes.clear(); level_ = level;
        double dt = last_ < 0 ? 1 / 60.0 : now - last_;
        if (dt < 0) dt = 1 / 60.0;
        if (dt < 1 / 130.0) return;
        last_ = now;
        for (Box& b : box_) if (b.on) b.show = std::clamp(b.show + (b.leave || fading ? -2.5f : b.age > 0.35f ? 2.0f : 0.0f) * float(dt), 0.0f, 1.0f), b.age += float(dt);   // the gas first has to come up to a flame, then the film gives way
        choose(f, ex, ey, ez);
        const int n = dt > 1 / 28.0 ? 2 : 1;   // a slow picture: two steps, the time beyond them is lost
        for (int i = 0; i < n; ++i) for (int b = 0; b < level.boxes; ++b) if (box_[b].on) run(f, b, std::min(float(dt) / float(n), 1 / 30.0f), now, i == 0);
    }
    // What is to be drawn, the farthest first.
    void look(const FrameData& f, double now, float ex, float ey, float ez) {
        views.clear();
        for (int i = 0; i < level_.boxes; ++i) {
            const Box& b = box_[i]; if (!b.on) continue;
            LiveView v{}; const float w = 0.5f * b.dx;
            for (int k = 0; k < 3; ++k) { v.at[k] = float(b.at[k]) * b.dx; v.n[k] = float(2 * level_.n[k]); v.mid[k] = v.at[k] + 0.5f * v.n[k] * w; }
            v.at[3] = w; v.n[3] = float(level_.cols);
            const Mix m = mix(b.kind);
            v.look[0] = m.thick; v.look[1] = m.smoke; v.look[2] = b.ballBox ? (0.30f + 0.20f * smooth((b.ball - 0.3f) / 1.0f)) * m.gain : m.gain; v.look[3] = m.lean;
            v.air[0] = f.weather[4]; v.air[1] = m.hot; v.air[2] = float(std::fmod(now, 1000.0)); v.air[3] = 0.84f;
            v.go[0] = f.weather[0] * 0.5f; v.go[1] = 4.0f * std::sqrt(b.dx / 0.035f); v.go[2] = f.weather[2] * 0.5f; v.go[3] = b.show * (b.kind == 4 ? 1 - 0.6f * smooth((b.ball - 0.4f) / 2.2f) - 0.4f * smooth((b.ball - 3) / 5.0f) : 1.0f);
            const bool dust = b.kind == 4; const float pale = smooth((b.ball - 0.5f) / 2), soot[4] = {dust ? b.soil[0] * (1 + pale) : 0.10f, dust ? b.soil[1] * (1 + pale) : 0.096f, dust ? b.soil[2] * (1 + pale) : 0.093f, dust ? 1.15f + 1.2f * b.ball : b.ballBox ? 0.25f + 0.75f * smooth((b.ball - 0.1f) / 1.9f) : 0.0f}; std::copy(soot, soot + 4, v.tone);
            v.field = float(b.s); v.shade = float(b.l);
            v.radius = 0.5f * w * std::sqrt(v.n[0] * v.n[0] + v.n[1] * v.n[1] + v.n[2] * v.n[2]);
            v.far = std::sqrt((v.mid[0] - ex) * (v.mid[0] - ex) + (v.mid[1] - ey) * (v.mid[1] - ey) + (v.mid[2] - ez) * (v.mid[2] - ez)); v.box = float(i);
            views.push_back(v);
        }
        if (views.size() > 1 && views[0].far < views[1].far) std::swap(views[0], views[1]);
    }

private:
    struct Mix { float made, burnt, cool, hot, thick, smoke, gain, lean; };   // soot 1/s, K/s, K; look
    static Mix mix(int kind) {
        if (kind == 4) return {0, 0, 300, 1900, 3.0f, 8, 0.5f, 1.3f};
        if (kind == 2) return {24, 14, 2600, 1900, 3.0f, 13, 0.9f, 1.3f};
        if (kind == 1) return {14, 400, 2600, 1900, 3.0f, 2, 1.0f, 1.2f};
        return {24, 260, 3000, 1900, kSootHides, 12, 1.3f, 1.25f};
    }
    struct Box {
        bool on = false, leave = false, fresh = true, ballBox = false; float soil[3] = {}, fast = 0 /*m/s, of its fire*/; float show = 0, age = 0, ball = 9; int kind = 0, seen = 0, fires = 0; float beat = 0, key = -1, dx = 0.035f, old = 0 /*dx of the step before*/, out = 0, lead[2] = {0, 0}, fireAt[4][3] = {};
        long at[3] = {0, 0, 0}, was[3] = {0, 0, 0}; float ground = 0;
        int s = S0, v = V0, p = P0, l = L0;   // which textures hold what is now
    } box_[kBoxes];
    LiveLevel level_{};
    double last_ = -1;

    static float widthOf(const float* p) { return p[4] > 3.5f ? p[3] * (1.7f + 1.5f * smooth(p[12] / 2.2f)) : p[4] > 2.5f ? p[3] * (p[12] < 4 ? 1.45f + 0.95f * smooth(p[12] / 2.4f) : 2.4f - 1.2f * smooth((p[12] - 4) / 4)) : p[4] > 1.5f ? 1.75f * p[3] : std::max(2.25f, 2.6f * p[3]); }   // m, of the box that this fire wants
    static float reach(const float* p) { return (p[4] > 2.5f ? 0.25f : 0.5f) * p[3]; }   // m, how far from its middle it gives off fuel
    static float smooth(float t) { t = std::clamp(t, 0.0f, 1.0f); return t * t * (3 - 2 * t); }
    static int kindOf(const float* p) { return p[4] > 3.5f ? 4 : p[4] > 1.5f ? 2 : int(p[4]); }
    void choose(const FrameData& f, float ex, float ey, float ez) {
        const int n = std::min(int(f.fires.size() / kFireFloats), kFires);
        bool taken[kFires] = {};
        auto at = [&](int i) { return &f.fires[size_t(i * kFireFloats)]; };
        auto score = [&](int i) { const float* p = at(i); const float x = p[0] - ex, y = p[1] - ey, z = p[2] - ez; return p[3] * (0.3f + p[5]) * (p[4] > 2.5f ? 6.0f : 1.0f) / (1 + std::sqrt(x * x + y * y + z * z)); };
        // a far fire looks the same as a film and costs next to nothing so
        auto wide = [&](int i) { const float* p = at(i); const float x = p[0] - ex, y = p[1] - ey, z = p[2] - ez; return p[3] / std::max(std::sqrt(x * x + y * y + z * z), 0.1f); };
        // what a new box may take: near enough, and a blast only from its first moments on
        auto fit = [&](int i, int b) { return !taken[i] && !held(at(i)[6], b) && wide(i) > 0.034f && !(at(i)[4] > 2.5f && at(i)[12] > 1.5f); };
        // a box stays with its fire while that is worth it
        for (int b = 0; b < level_.boxes; ++b) {
            Box& q = box_[b]; if (!q.on) continue;
            int mine = -1; for (int i = 0; i < n; ++i) if (at(i)[6] == q.key && !taken[i]) mine = i;
            if (mine < 0) for (int i = 0; i < n && mine < 0; ++i)   // what it followed has burnt out, but another burns on in it: a pool after the ball
                if (const float* p = at(i); !taken[i] && kindOf(p) == q.kind && !held(p[6], b) && std::fabs(p[0] - q.fireAt[0][0]) + std::fabs(p[2] - q.fireAt[0][2]) < 0.45f * q.dx * float(level_.n[0])) { mine = i; q.key = p[6]; }
            if (mine >= 0) {
                int better = -1; for (int i = 0; i < n; ++i) if (i != mine && fit(i, b) && score(i) > 1.8f * score(mine)) better = i;
                if (better >= 0 || wide(mine) < 0.028f) q.leave = true;
                if (better >= 0 && at(better)[4] > 2.5f) { q = Box{}; continue; }   // a blast does not wait, and its flash hides the change
                if (q.leave && q.show <= 0) { q = Box{}; continue; }
                resize(q, at(mine));
                put(q, f, mine, taken); q.out = 0;
            } else if ((q.out += 1 / 60.0f) > 3.0f) q = Box{};   // burnt out: the last gas drifts off
        }
        for (int b = 0; b < level_.boxes; ++b) if (!box_[b].on && !fading) {
            int best = -1; for (int i = 0; i < n; ++i) if (fit(i, b) && (best < 0 || score(i) > score(best))) best = i;
            if (best < 0) break;
            Box& q = box_[b]; q = Box{}; q.on = true; q.key = at(best)[6]; q.kind = kindOf(at(best)); if (at(best)[4] > 2.5f) q.show = 1, q.ball = 0;   // a blast is there at once
            q.dx = q.old = widthOf(at(best)) / float(level_.n[0]);
            resize(q, at(best)); put(q, f, best, taken); std::copy(q.at, q.at + 3, q.was);
        }
    }
    bool held(float key, int but) const { for (int b = 0; b < kBoxes; ++b) if (b != but && box_[b].on && box_[b].key == key) return true; return false; }
    // The box of a ball of petrol grows with it, and closes in again on the pool that is left: finer cells for what is small.
    void resize(Box& q, const float* p) {
        if (p[4] > 2.5f) q.ballBox = true;
        if (!q.ballBox) return;
        if (p[4] > 3.5f) {   // the dust has the colour of the ground, darker by the smoke of the charge
            const float dark[3] = {0.105f, 0.099f, 0.092f}, mid[3] = {0.19f, 0.157f, 0.122f}, pale[3] = {0.46f, 0.38f, 0.27f}, t = 2 * p[11];
            for (int k = 0; k < 3; ++k) q.soil[k] = t < 1 ? dark[k] + (mid[k] - dark[k]) * t : mid[k] + (pale[k] - mid[k]) * (t - 1);
        }
        const float to = std::clamp(widthOf(p) / float(level_.n[0]), q.dx * 0.99f, q.dx * 1.03f);
        for (int k = 0; k < 3; ++k) q.at[k] = std::lround(double(q.at[k]) * q.dx / to + (k == 1 ? 0.0 : 0.5 * level_.n[k] * (double(q.dx) / to - 1)));
        q.dx = to;
    }
    void put(Box& q, const FrameData& f, int i, bool* taken) {
        const float* p = &f.fires[size_t(i * kFireFloats)]; const float wide = float(level_.n[0]) * q.dx, high = float(level_.n[1]) * q.dx;
        taken[i] = true; q.fires = 0; std::copy(p, p + 3, q.fireAt[q.fires++]);
        // what gives off fuel lies wholly inside, with some air before the walls: a pool that a wall cuts burns with a straight edge
        const float r = reach(p); float lo[2] = {p[0] - r, p[2] - r}, hi[2] = {p[0] + r, p[2] + r};
        for (int k = 0; k < int(f.fires.size() / kFireFloats) && k < kFires && q.fires < 4; ++k) {   // neighbours that fit in burn along with it
            const float* o = &f.fires[size_t(k * kFireFloats)]; if (taken[k] || kindOf(o) != q.kind || std::fabs(o[1] - p[1]) > 0.5f * high) continue;
            const float s = reach(o), a = std::min(lo[0], o[0] - s), b = std::max(hi[0], o[0] + s), c = std::min(lo[1], o[2] - s), d = std::max(hi[1], o[2] + s);
            if (b - a > 0.9f * wide || d - c > 0.9f * wide) continue;
            lo[0] = a; hi[0] = b; lo[1] = c; hi[1] = d; taken[k] = true; std::copy(o, o + 3, q.fireAt[q.fires++]);
        }
        // the box reaches farther to where the flames are blown
        const float fast = std::fabs(p[8]) + std::fabs(p[10]); q.fast = std::sqrt(p[8] * p[8] + p[10] * p[10]); const float ease = q.seen ? std::min(0.06f + 0.02f * fast, 0.4f) : 1.0f;
        for (int k = 0; k < 2; ++k) { const float rel = 0.55f * f.weather[k * 2] - p[8 + 2 * k], room = std::max(0.46f * wide - 0.5f * (hi[k] - lo[k]), 0.0f), aim = std::clamp(rel * 0.10f, -0.32f, 0.32f) * wide; q.lead[k] = std::clamp(q.lead[k] + (aim - q.lead[k]) * ease, -room, room); }
        q.ground = p[7];
        const float foot = p[1] - 0.5f * p[3] > q.ground + 0.25f * high ? p[1] - 0.9f * p[3] : (std::floor(q.ground / q.dx) - 1) * q.dx;   // its lowest cells lie in the ground
        const float to[3] = {0.5f * (lo[0] + hi[0]) + q.lead[0] - 0.5f * wide, foot, 0.5f * (lo[1] + hi[1]) + q.lead[1] - 0.5f * wide};
        for (int k = 0; k < 3; ++k) { const float c = to[k] / q.dx, stay = k == 1 && foot > q.ground ? 1.5f : k == 1 ? 0.5f : 0.7f; if (std::fabs(c - float(q.at[k])) > stay) q.at[k] = std::lround(c); }
        ++q.seen;
    }

    void run(const FrameData& f, int which, float dt, double now, bool first) {
        Box& b = box_[which]; const float dx = b.dx; const int* n = level_.n;
        const float at[3] = {float(b.at[0]) * dx, float(b.at[1]) * dx, float(b.at[2]) * dx}, mid[3] = {at[0] + 0.5f * float(n[0]) * dx, at[1] + 0.4f * float(n[1]) * dx, at[2] + 0.5f * float(n[2]) * dx};
        // what is solid in the box, the nearest to its middle first
        float* l = list[which]; int solids = 0, sources = 0; b.ball += dt;
        {
            std::pair<float, int> near[kSolids]; int m = 0;
            for (int i = 0; i < int(f.solids.size() / kSolidFloats) && i < kSolids; ++i) {
                const float* s = &f.solids[size_t(i * kSolidFloats)]; const float r = s[3] < 0.5f ? std::sqrt(s[4] * s[4] + s[5] * s[5] + s[6] * s[6]) : s[4] + s[5]; bool in = true; float d = 0;
                for (int k = 0; k < 3; ++k) { in &= std::fabs(s[k] - (at[k] + 0.5f * float(n[k]) * dx)) < 0.5f * float(n[k]) * dx + r; d += (s[k] - mid[k]) * (s[k] - mid[k]); }
                if (in) near[m++] = {s[7] > 0 ? d - 100 : std::sqrt(d) - r, i};
            }
            std::sort(near, near + m);
            for (; solids < std::min(m, kBoxSolids); ++solids) { float* to = l + solids * kSolidFloats; std::memcpy(to, &f.solids[size_t(near[solids].second * kSolidFloats)], kSolidFloats * 4); for (int k = 0; k < 3; ++k) to[k] -= at[k]; if (b.kind == 4) to[7] = 0; }
        }
        for (size_t i = 0; i + kFireFloats <= f.fires.size() && sources < kSources; i += kFireFloats) {
            const float* p = &f.fires[i]; if (p[4] < 0.5f) continue;   // wood gives off fuel from its skin
            const float t = p[4] > 2.5f && p[6] == b.key ? b.ball : p[12];   // s since it went off, by the clock of its own box: a slow picture may come after the first moments, and there must be a cloud all the same
            float* to = l + solids * kSolidFloats + sources * 8; if (to + 8 > l + kListFloats) break;
            if (p[4] > 3.5f) {   // a charge: hot gas full of dust, for some hundredths of a second
                if (t > 0.07f || b.kind != 4) continue;
                const float r = 0.31f * p[3], v[8] = {p[0] - at[0], p[1] - 0.2f - at[1], p[2] - at[2], std::max(r * (0.55f + 9 * t), 2 * dx), 2.0f, 0.009f, 60.0f * (1 - 9 * t), p[13]};
                std::copy(v, v + 8, to); ++sources; continue;
            }
            if (b.kind == 4) continue;
            if (p[4] > 2.5f) {   // the first moments of a blast
                if (t > 0.10f) continue;
                const float r = 0.25f * p[3]; b.ball = t;
                const float v[8] = {p[0] - at[0], p[1] + 0.3f * r - at[1], p[2] - at[2], std::max(r * (0.6f + 6 * t), 2 * dx), 2.0f, 0.12f, 17.0f * (1 - 6 * t), p[13]};
                std::copy(v, v + 8, to); ++sources; continue;
            }
            {   // the fire of another box, or of a film, that only looks in here is left to them
                const float r = reach(p), wide = float(n[0]) * dx, x = p[0] - at[0], z = p[2] - at[2]; bool own = false; for (int k = 0; k < b.fires; ++k) own |= b.fireAt[k][0] == p[0] && b.fireAt[k][2] == p[2];
                if (!own && (x < r || z < r || x > wide - r || z > wide - r)) continue;
            }
            const bool gas = p[4] < 1.5f; const float comes = gas ? 1.0f : std::clamp((b.ball - 0.4f) / 1.6f, 0.0f, 1.0f);   // the ball tears its fire off the ground; what is left there burns up later
            if (comes < 0.05f) continue;
            const float v[8] = {p[0] - at[0], p[1] - at[1], p[2] - at[2], std::max(0.5f * p[3], 1.2f * dx), 0, (gas ? 0.5f : 0.105f * std::sqrt(comes)) * std::min(1.0f, 0.4f + p[5]), gas ? 2.5f : 0.25f, p[6] * 0.37f};
            std::copy(v, v + 8, to); ++sources;
        }
        const Mix m = mix(b.kind);
        float P[36] = {float(n[0]), float(n[1]), float(n[2]), float(level_.cols), at[0], at[1], at[2], dx, 0, 0, 0, dt, f.weather[0], f.weather[1], f.weather[2], float(std::fmod(now, 1000.0)),
                       m.made, b.ballBox ? 45.0f : m.burnt, b.ballBox ? 1600 + 2300 * smooth((b.ball - 0.35f) / 0.8f) : m.cool, m.hot, b.ground, f.weather[4], float(solids), float(sources)};
        for (size_t i = 0; i + kFireFloats <= f.fires.size(); i += kFireFloats) if (f.fires[i + 4] > 2.5f && f.fires[i + 12] < 1.0f) { for (int k = 0; k < 3; ++k) P[24 + k] = f.fires[i + size_t(k)] - at[k]; P[24 + 1] -= 0.3f; }
        P[35] = first && !b.fresh && b.old > 0 ? dx / b.old : 1.0f; P[30] = b.ballBox ? 45.0f : -std::max(b.fast - 3, 0.0f); P[31] = b.kind == 4 ? 0.7f : 0.0f;
        if (first) for (int k = 0; k < 3; ++k) P[8 + k] = b.fresh ? 1e4f : P[35] == 1 ? float(b.at[k] - b.was[k]) : float(double(b.at[k]) * P[35] - double(b.was[k]));   // a new box begins with air: nothing of what the textures hold lies in it
        const bool b0 = b.fresh; b.fresh = false;
        std::copy(b.at, b.at + 3, b.was); b.old = dx;
        for (size_t i = 0; i + size_t(kShockFloats) <= f.shocks.size(); i += size_t(kShockFloats)) {   // the gas behind the front of a blast, from its overpressure x (atm): c x / (1.4 sqrt(1 + 6/7 x))
            const float* s = &f.shocks[i]; const float x = s[4] / 101325, r[3] = {s[0] - at[0], s[1] - at[1], s[2] - at[2]};
            if (x < 0.004f) continue;
            for (int k = 0; k < 3; ++k) P[24 + k] = r[k];
            P[27] = s[3]; P[28] = std::max(s[6], 4 * dx) + 343 * dt; P[29] = std::min(343 * x / (1.4f * std::sqrt(1 + 0.857f * x)), 60.0f);
            break;
        }
        // a fire as wide as D puffs at 1.5/sqrt(D) Hz (Cetegen and Ahmed, Combust. Flame 93, 1993); the wind breaks that up
        { float D = 0.9f; for (size_t i = 0; i + kFireFloats <= f.fires.size(); i += kFireFloats) if (f.fires[i + 6] == b.key) D = std::max(f.fires[i + 3], 0.3f);
          b.beat += dt * 1.5f / std::sqrt(D); const float w = std::sqrt(f.weather[0] * f.weather[0] + f.weather[2] * f.weather[2]); P[34] = 1 + 0.45f * std::sin(6.2831853f * b.beat) / (1 + 0.3f * w); }
        if (b.kind == 4) P[34] = 420 * std::exp(-b.ball / 0.09f);   // m/s2, how the clods drag the gas along
        auto pass = [&](int prog, int dst, std::initializer_list<int> tex, float own = 0, int dst2 = -1, int divide = 1, float own2 = 0, bool fine = false) {
            LivePass q{}; int wh[2]; size(level_, dst, wh);
            q.prog = float(prog); q.box = float(which); q.dst = float(dst); q.dst2 = float(dst2); q.w = float(wh[0]); q.h = float(wh[1]);
            int k = 0; for (int t : tex) q.tex[k++] = float(t);
            for (; k < 4; ++k) q.tex[k] = -1;
            q.list = prog == SolidPass; std::copy(P, P + 36, q.p); q.p[32] = own; q.p[33] = own2;
            if (fine) { for (int e = 0; e < 3; ++e) q.p[e] *= 2, q.p[8 + e] = b0 ? 2e4f : 2 * q.p[8 + e]; q.p[7] *= 0.5f; }
            for (int e = 0; e < 3; ++e) q.p[e] /= float(divide);
            passes.push_back(q);
        };
        const int s = b.s, s2 = s == S0 ? S2 : S0, v = b.v, v2 = v == V0 ? V1 : V0;
        pass(SolidPass, Solid, {}, 0, -1, 1, 0, true);
        pass(CarryPass, S1, {s, v}, 0, -1, 1, 0, true);
        pass(BurnPass, s2, {s, v, S1, Solid}, 0, Grow, 1, 0, true);
        pass(SolidPass, Walls, {});
        pass(GatherPass, Heat, {s2, Grow});
        pass(CurlPass, Curl, {v});
        pass(PushPass, v2, {v, Heat, Curl, Walls}, 0.7f, -1, 1, 18.0f * std::sqrt(dx / 0.035f) * (b.kind == 4 ? 1 + 3 * std::exp(-b.ball / 0.25f) : 1.0f));
        int p = b.p == P0 ? P1 : P0; pass(DivPass, p, {v2, Heat, Walls, b.p});
        auto relax = [&](int& t, int a, int c, int times, int divide) { for (int i = 0; i < times; ++i) { const int to = t == a ? c : a; pass(RelaxPass, to, {t}, i & 1 ? 0.56f : 1.39f, -1, divide); t = to; } };
        relax(p, P0, P1, 2, 1);
        int q = Q0; pass(DownPass, q, {p}, 0, -1, 2); relax(q, Q0, Q1, 4, 2);
        int r = R0; pass(DownPass, r, {q}, 0, -1, 4); relax(r, R0, R1, 16, 4);
        { const int to = q == Q0 ? Q1 : Q0; pass(UpPass, to, {q, r}, 0, -1, 2); q = to; } relax(q, Q0, Q1, 4, 2);
        { const int to = p == P0 ? P1 : P0; pass(UpPass, to, {p, q}); p = to; } relax(p, P0, P1, 2, 1);
        pass(FreePass, v, {v2, p, Walls});   // back where the old velocity was
        const int l2 = b.l == L0 ? L1 : L0; pass(ShadePass, l2, {s2, b.l}, m.smoke, -1, 2, 0, true);
        b.s = s2; b.p = p; b.l = l2;
    }
};

}  // namespace d3fire
