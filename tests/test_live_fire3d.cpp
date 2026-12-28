// Live fire of the demo (examples/phone/live_fire.h): the list of passes that both renderers run, where its boxes stand and how
// they come and go. The gas itself lives on the graphics chip and is judged by pictures.
#include <cmath>
#include <vector>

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

int main() {
    no_pass_reads_what_it_writes();
    the_box_follows_and_takes_its_gas_along();
    fires_come_and_go_softly();
    films_give_way();
    return finish("live_fire3d");
}
