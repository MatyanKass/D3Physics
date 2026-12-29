// Live fire of the demo (examples/phone/live_fire.h): the list of passes that both renderers run, where its boxes stand and how
// they come and go. The gas itself lives on the graphics chip and is judged by pictures.
#include <cmath>
#include <vector>

#include "../examples/native/pace.h"
#include "../examples/phone/fire_cards.h"
#include "check.h"

using namespace d3fire;
#define YES(c) CHECK(c, "%s", #c)

static void put(FrameData& f, float x, float y, float z, float what, float key, float vx = 0, float age = 0) {
    const float r[kFireFloats] = {x, y, z, what > 1.5f ? 6.0f : 0.8f, what, 1, key, 0, vx, 0, 0, 0, age, 0.3f};
    f.fires.insert(f.fires.end(), r, r + kFireFloats);
}
static void block(FrameData& f, float x, float y, float z, float burns) {
    const float r[kSolidFloats] = {x, y, z, 0, 0.35f, 0.35f, 0.35f, burns, 0, 0, 0, 1, 0, 0, 0, 0.16f, 0, 0, 0, 0.5f};
    f.solids.insert(f.solids.end(), r, r + kSolidFloats);
}

// A card must never read the texture that it writes, and every size must be the one the texture was made with.
static void no_pass_reads_what_it_writes() {
    for (int look = 1; look < 4; ++look) {
        const LiveLevel l = liveLevel(look); LiveFire a; FrameData f; f.weather[4] = 293;
        put(f, 0, 0.35f, 0, 0, 7); put(f, 20, 0, 0, 2, 9); block(f, 0, 0.35f, 0, 1);
        for (int k = 0; k < 40; ++k) {
            a.step(f, l, k / 60.0, 3, 1, 3);
            YES(!a.passes.empty());
            int solved[2] = {-1, -1};
            for (const LivePass& p : a.passes) {
                int s[2]; LiveFire::size(l, int(p.dst), s);
                YES(p.w == float(s[0]) && p.h == float(s[1])); YES(p.box < float(l.boxes) && int(p.prog) < kLivePasses);
                YES(p.w == p.p[0] * std::min(p.p[3], p.p[2]) && p.h * std::min(p.p[3], p.p[2]) >= p.p[1] * p.p[2]);
                for (float t : p.tex) { YES(int(t) < kLiveTex); YES(t != p.dst); YES(t < 0 || t != p.dst2); }
                if (p.dst2 >= 0) { YES(int(p.dst2) == Grow && (int(p.dst) == S0 || int(p.dst) == S2)); solved[int(p.box)] = int(p.dst); }
            }
            a.look(f, k / 60.0, 3, 1, 3);
            for (const LiveView& v : a.views) YES(int(v.field) == solved[int(v.box)]);   // what is drawn is what was solved last
        }
    }
}

// A burning thing at 14 m/s: the box goes with it, its gas is told by how many cells, and a new box starts with none.
static void the_box_follows_and_takes_its_gas_along() {
    LiveFire a; FrameData f; f.weather[4] = 293; const LiveLevel l = liveLevel(2);
    double moved = 0, x = 0; float first = -1;
    for (int k = 0; k < 90; ++k) {
        x = 14 / 60.0 * k; f.fires.clear(); f.solids.clear(); put(f, float(x), 0.35f, 0, 0, 7, 14); block(f, float(x), 0.35f, 0, 1);
        a.step(f, l, k / 60.0, 3, 1, 3);
        const LivePass& s = a.passes[0]; const float dx = s.p[7];
        YES(int(s.prog) == SolidPass && s.list == 1);
        if (k == 0) { YES(s.p[8] > 1000); first = s.p[4]; } else { YES(std::fabs(s.p[8]) < 64); moved += double(s.p[8] * dx); }
        CHECK(std::fabs(double(first) + moved - double(s.p[4])) < 1e-3, "corner %g, by its steps %g", double(s.p[4]), double(first) + moved);
        CHECK(x > double(s.p[4] + 5 * dx) && x < double(s.p[4] + (s.p[0] - 5) * dx), "fire at %g outside of its box from %g", x, double(s.p[4]));
        CHECK(std::fabs(a.list[0][0] + s.p[4] - float(x)) < 1e-3f, "solid at %g", double(a.list[0][0] + s.p[4]));
        YES(s.p[5] + 0.5f * dx < 0 && s.p[5] + 2.5f * dx > 0);   // the lowest cells lie in the ground, no more than two
    }
}

// Nothing pops: how much a fire is shown live changes by small steps, also when a nearer one takes its box. Only a blast is there at once.
static void fires_come_and_go_softly() {
    LiveFire a; FrameData f; f.weather[4] = 293; const LiveLevel l = liveLevel(1);
    float was[2] = {0, 0}, top[2] = {0, 0};
    for (int k = 0; k < 300; ++k) {
        f.fires.clear(); put(f, 0, 0.35f, 0, 0, 7); put(f, 30, 0.35f, 0, 0, 8);
        a.step(f, l, k / 60.0, k < 120 ? 2.0f : 28.0f, 1, 2);
        for (int i = 0; i < 2; ++i) { const float s = a.shows(i ? 30.0f : 0.0f, 0.35f, 0); CHECK(std::fabs(s - was[i]) < 0.06f, "jump from %g to %g at %d", double(was[i]), double(s), k); was[i] = s; top[i] = std::max(top[i], s); }
    }
    YES(top[0] == 1 && top[1] == 1 && was[0] == 0);
    f.fires.clear(); put(f, 30, 0.35f, 0, 0, 8); put(f, 15, 0.3f, 0, 3, 5001);
    a.step(f, l, 5.0, 28, 1, 2); a.step(f, l, 5.0 + 1 / 60.0, 28, 1, 2);
    YES(a.shows(15, 0.3f, 0) == 1);
    // the ball has gone, the pool under it burns on in the same box and keeps its gas
    f.fires.clear(); put(f, 15, 0, 0.5f, 2, 77); a.step(f, l, 5.0 + 2 / 60.0, 28, 1, 2);
    YES(a.shows(15, 0, 0.5f) == 1 && std::fabs(a.passes[0].p[8]) < 64);
}

// Films step back as the live fire comes.
static void films_give_way() {
    d3film::Film film{}; film.w = 64; film.h = 48; film.n = 6; film.wide = 1.2f; film.high = 2.4f; film.foot = 0.6f; film.rate = 24; film.size = 0.5f; film.tall = 1.5f; film.light = 5;
    const d3film::Film* films[kFilms]; for (auto& q : films) q = &film;
    LiveFire a; FrameData f; f.weather[4] = 293; put(f, 0, 0.35f, 0, 0, 7);
    const float flame[12] = {0, 0.35f, 0, 0.8f, 87000, 1.5f, 1.7f, 0, 0, 0, 0.3f, 0}; f.flames.assign(flame, flame + 12); f.clock.assign(1, 0.0f);
    Card c[kCards]; const int n = cards(f, films, 3, 1, 3, 0, c, kCards, &a); const float full = c[0].foot[3];
    YES(n > 0 && full > 0.9f);
    for (int k = 0; k < 90; ++k) {
        a.step(f, liveLevel(1), k / 60.0, 3, 1, 3); const float show = a.shows(0, 0.35f, 0); const int m = cards(f, films, 3, 1, 3, 0, c, kCards, &a);
        if (show < 0.98f) CHECK(m == n && std::fabs(c[0].foot[3] - full * (1 - show)) < 1e-4f, "film %g beside %g", double(c[0].foot[3]), double(show));
    }
    YES(cards(f, films, 3, 1, 3, 0, c, kCards, &a) == 0);
}

// Cells of another size begin only when the films have taken over, step by step.
static void new_cells_wait_for_the_films() {
    LiveFire a; FrameData f; f.weather[4] = 293; put(f, 0, 0.35f, 0, 0, 7); double t = 0; const LiveLevel l = liveLevel(2);
    for (int k = 0; k < 90; ++k) a.step(f, l, t += 1 / 60.0, 3, 1, 3);
    YES(a.shows(0, 0.35f, 0) == 1);
    float was = 1; int steps = 0;
    while (!a.fade() && steps < 200) { a.step(f, l, t += 1 / 60.0, 3, 1, 3); const float s = a.shows(0, 0.35f, 0); CHECK(s <= was && was - s < 0.06f, "from %g to %g", double(was), double(s)); was = s; ++steps; }
    YES(steps > 15 && steps < 40);
    a.reset(); YES(!a.fading);
    for (int k = 0; k < 90; ++k) a.step(f, liveLevel(1), t += 1 / 60.0, 3, 1, 3);
    YES(a.shows(0, 0.35f, 0) == 1);
}

// A card of which each size of cells takes a time of its own: the guard ends at the dearest that fits, and hardly ever changes its mind.
// The times stand in the ratio of an estimate (software GL, scaled by the count of cells): two boxes of the finest cells, two of the middle ones, one of the coarse.
static void the_guard_finds_what_the_card_can_do() {
    const float cost[5][4] = {{0.3f, 0.3f, 1.4f, 2.3f}, {0.5f, 0.8f, 5.5f, 8.7f}, {0.8f, 1.3f, 9.0f, 14.3f}, {0.8f, 2.5f, 17.0f, 27.0f}, {1.0f, 6.0f, 40.0f, 64.0f}}, most[5] = {3, 11, 10, 3, 3}; const int ends[5] = {3, 3, 2, 1, 0};
    for (int c = 0; c < 5; ++c) {
        app::LiveGuard g; int size = 3, changes = 0, wrong = 0; const float dt = 1 / 60.0f;
        for (int k = 0; k < 60 * 600; ++k) {
            const float ms = cost[c][size] * (1 + 0.03f * std::sin(0.7f * float(k)));
            const int next = g.next(ms, most[c], true, dt, 3); changes += next != size; size = next; wrong += k > 300 && size != ends[c];
        }
        CHECK(changes <= 12 && wrong < 60 * 600 / 20, "card %d: %d changes, %d pictures at another size than %d", c, changes, wrong, ends[c]);
    }
    app::LiveGuard g; YES(g.next(-1, 3, true, 0.016f, 2) == 2);          // no clock on the card: left to the pace of the pictures
    app::LiveGuard h; for (int k = 0; k < 600; ++k) YES(h.next(9, 3, false, 0.016f, 2) == 2);   // what is not seen is not judged
    // A GTX 1660 (measured: fine fire 4.3 ms, 5.9 at worst, the rest 1.9; the finest estimated at about 9) has room for them; a card with little left does not.
    const float room = app::LiveGuard::room(1000 / 60.0f, 5.6f, 4.3f); YES(room > 5.9f && app::LiveGuard::room(1000 / 60.0f, 30, 5) == app::LiveGuard::kLeast);
    app::LiveGuard p; for (int k = 0; k < 600; ++k) YES(p.next(4.3f, room, true, 0.016f, 2) == 2);
    app::LiveGuard q; int least = 2; for (int k = 0; k < 600; ++k) least = std::min(least, q.next(20, 3, true, 0.016f, 2, 1)); YES(least == 1);   // never films where they are not wanted
}

// The box of a blast changes its size as it goes: what lay in a cell must be looked for at the same place of the world. And a
// picture that comes late still gets the first moments of the blast.
static void the_box_of_a_blast_grows_in_place() {
    for (const float what : {3.0f, 4.0f}) {
        LiveFire a; FrameData f; double t = 5; float at[4] = {}, first = 0, most = 0; int fed = 0;
        for (int k = 0; k < 180; ++k) {
            const float age = 0.4f + float(k) / 60; f = FrameData{}; put(f, 2, 0.4f, -3, what, 5000, 0, age);
            for (size_t i = 0; i < f.fires.size(); i += size_t(kFireFloats)) { f.fires[i + 3] = 8; f.fires[i + 12] = age; }
            a.step(f, liveLevel(2), t += 1 / 60.0, 20, 2, 0); YES(!a.passes.empty()); if (a.passes.empty()) return;
            const float* P = a.passes[0].p; if (k == 0) first = P[7];
            most = std::max(most, P[7]);
            if (P[23] > 0) ++fed;
            if (k > 0) for (int e = 0; e < 3; ++e) for (float c : {0.5f, 40.5f}) {   // middle of a cell now, and by the way the shaders go back to the step before
                const float now = P[4 + e] + c * P[7], was = at[e] + (c * P[35] + P[8 + e]) * at[3];
                CHECK(std::fabs(now - was) < 2e-3f, "blast %g, picture %d, axis %d: %g m, was %g m", double(what), k, e, double(now), double(was));
            }
            for (int e = 0; e < 4; ++e) at[e] = P[4 + e];
        }
        YES(most > 1.3f * first); YES(fed >= 3 && fed < 12);
    }
    LiveFire late; FrameData f; put(f, 2, 0.4f, -3, 4, 5000); f.fires[3] = 8; f.fires[12] = 3;   // long over: no box for it
    late.step(f, liveLevel(2), 1, 20, 2, 0); YES(late.passes.empty());
}

// A pool that a wall of its box cuts burns with a straight edge. So whatever gives off fuel in a box lies wholly inside, for any size, wind and neighbours.
static void no_wall_cuts_a_pool() {
    const auto pool = [](FrameData& f, float x, float z, float wide, float what, float key, float age) {
        const float r[kFireFloats] = {x, what > 2.5f ? 0.7f : 0.02f, z, wide, what, 1, key, 0, 0, 0, 0, 0, age, 0.3f}; f.fires.insert(f.fires.end(), r, r + kFireFloats);
    };
    int seen = 0;
    for (int look = 1; look < 4; ++look) for (float wide : {0.8f, 3.0f, 9.0f}) for (float wind : {0.0f, 2.0f, 8.0f, 15.0f}) for (int way = 0; way < 4; ++way) for (int scene = 0; scene < 4; ++scene) {
        LiveFire a; const LiveLevel l = liveLevel(look); const float ux[4] = {1, 0, -0.7f, 0.7f}, uz[4] = {0, -1, 0.7f, 0.7f};
        for (int k = 0; k < 400; ++k) {
            FrameData f; f.weather[0] = wind * ux[way]; f.weather[2] = wind * uz[way]; f.weather[4] = 293; const float t = float(k) / 60;
            if (scene == 1 && t < 5) pool(f, 0, 0, 1.4f * wide, 3, 5001, t);   // the ball that went up from it
            pool(f, 0, 0, wide, 2, 1, 0);
            if (scene == 2) pool(f, 0.9f * wide, 0.3f * wide, 0.7f * wide, 2, 2, 0);
            if (scene == 3) { pool(f, 1.5f * wide, 0, wide, 2, 2, 0); pool(f, 0, 1.4f * wide, 0.5f * wide, 2, 3, 0); }
            a.step(f, l, 1 + k / 60.0, 3 * wide, 1.7f, 2 * wide);
            for (const LivePass& p : a.passes) if (int(p.prog) == SolidPass) for (int i = 0; i < int(p.p[23]); ++i) {
                const float* s = a.list[int(p.box)] + int(p.p[22]) * kSolidFloats + i * 8; if (s[4] > 1.5f) continue;   // a blast is a ball of its own
                const float side = p.p[0] * p.p[7]; ++seen;
                CHECK(std::min({s[0] - s[3], s[2] - s[3], side - s[0] - s[3], side - s[2] - s[3]}) >= 0, "pool of %g m, wind %g, scene %d, at %g s: at %g, %g in a box of %g m", double(wide), double(wind), scene, double(t), double(s[0]), double(s[2]), double(side));
            }
        }
    }
    YES(seen > 10000);
}

// Whoever comes near a blast that went off a while ago finds the pool and the crate burning live: the old ball must not call the boxes away.
static void an_old_blast_leaves_the_boxes_alone() {
    LiveFire a; const LiveLevel l = liveLevel(2);
    for (int k = 0; k < 120; ++k) {
        FrameData f; f.weather[4] = 293; put(f, 0, 0, 0, 2, 7); put(f, 0, 0.7f, 0, 3, 9, 0, 3 + float(k) / 60); put(f, 9, 0.35f, 0, 0, 11);
        a.step(f, l, 1 + k / 60.0, 5, 1.7f, 3);
    }
    CHECK(a.shows(0, 0, 0) > 0.9f && a.shows(9, 0.35f, 0) > 0.9f, "pool shows %g, crate %g", double(a.shows(0, 0, 0)), double(a.shows(9, 0.35f, 0)));
}

int main() {
    an_old_blast_leaves_the_boxes_alone();
    no_wall_cuts_a_pool();
    the_box_of_a_blast_grows_in_place();
    new_cells_wait_for_the_films();
    the_guard_finds_what_the_card_can_do();
    no_pass_reads_what_it_writes();
    the_box_follows_and_takes_its_gas_along();
    fires_come_and_go_softly();
    films_give_way();
    return finish("live_fire3d");
}
