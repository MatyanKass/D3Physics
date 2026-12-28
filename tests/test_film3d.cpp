// The films of fire of the demo: packing (examples/phone/film.h) and where the cards stand (examples/phone/fire_cards.h),
// against bounds and geometry worked out here.
#include <cmath>
#include <cstring>
#include <vector>

#include "../examples/phone/fire_cards.h"
#include "../examples/phone/fire_haze.h"
#include "../examples/phone/fire_spread.h"
#include "check.h"

using namespace d3film;
#define YES(c) CHECK(c, "%s", #c)
#define NEAR(a, b, e) CHECK(std::fabs(double(a) - double(b)) <= double(e), "%s = %.6f, wanted %.6f", #a, double(a), double(b))

static Film small(int fine, int coarse) {
    Film f{};
    std::strcpy(f.name, "pool"); f.w = 64; f.h = 48; f.n = 6; f.fine = fine; f.coarse = coarse;
    f.wide = 1.2f; f.high = 2.4f; f.foot = 0.6f; f.rate = 24; f.moveX = 0.02f; f.moveY = 0.05f; f.light = 5; f.size = 0.5f; f.tall = 1.5f; f.loop = 1;
    return f;
}

static void film_packs_and_unpacks_within_its_rounding() {
    const Film base = small(1, 4);
    std::vector<std::vector<uint8_t>> planes(5);
    uint32_t h = 7;
    for (int p = 0; p < 5; ++p) {
        const int d = p ? 2 : 1, w = base.w / d, hh = base.h / d;
        for (int k = 0; k < base.n; ++k) for (int y = 0; y < hh; ++y) for (int x = 0; x < w; ++x) {
            h = h * 1664525u + 1013904223u;
            const double r = std::hypot(x - w * 0.5 - k, y - hh * 0.4), v = p == 4 ? double(h >> 24) : 255 * std::exp(-r * r / 60) + (p == 2 ? 20 * std::sin(x * 0.9) : 0);
            planes[size_t(p)].push_back(uint8_t(std::min(255.0, std::max(0.0, v))));
        }
    }
    const std::vector<float> quality{2, 4, 4, 4, 1};
    Film f = base;
    const std::vector<uint8_t> data = pack(f, planes, quality);
    f.bytes = int32_t(data.size());
    size_t raw = 0; for (const auto& p : planes) raw += p.size();
    YES(data.size() < raw);
    for (int p = 0; p < 5; ++p) {
        std::vector<uint8_t> v;
        YES(unpack(f, data.data(), p, v)); YES(v.size() == planes[size_t(p)].size());
        double e = 0; for (size_t i = 0; i < v.size(); ++i) e += (double(v[i]) - planes[size_t(p)][i]) * (double(v[i]) - planes[size_t(p)][i]);
        // cosines are orthonormal: the error of a dot is that of a rounded number, at most (0.64 * widest step)^2 of each
        const double widest = double(step(63, quality[size_t(p)]));
        YES(std::sqrt(e / double(v.size())) < 0.64 * widest + 0.6);
    }
    std::vector<uint8_t> v;
    f.bytes = int32_t(data.size() / 3);
    YES(!unpack(f, data.data(), 4, v));   // cut short
}
static void film_file_rejects_what_is_damaged() {
    std::vector<uint8_t> file(8 + sizeof(Film) + 4, 0);
    std::memcpy(file.data(), "D3F1", 4); file[4] = 1;
    Film f = small(1, 4); f.bytes = 4; std::memcpy(&file[8], &f, sizeof f);
    YES(open(file.data(), file.size()).size() == 1);
    f.bytes = 5; std::memcpy(&file[8], &f, sizeof f); YES(open(file.data(), file.size()).empty());
    f.bytes = 4; f.w = 60; std::memcpy(&file[8], &f, sizeof f); YES(open(file.data(), file.size()).empty());
    YES(open(file.data(), 6).empty());
}

static int stand(d3fire::FrameData& f, const Film& film, float ex, float ey, float ez, d3fire::Card* out) {
    const Film* films[d3fire::kFilms] = {};
    films[d3fire::Pool] = &film;
    d3fire::FilmClock clock; clock.step(f, 1 / 60.0f, f.clock);
    return d3fire::cards(f, films, ex, ey, ez, 0, out, d3fire::kCards);
}
static void film_card_stands_at_the_fire_across_the_view_and_leans_with_the_wind() {
    const Film film = small(1, 4);
    d3fire::FrameData f;
    f.flames = {3, 1, -4, 0.8f, 200000, 1.8f, 1.68f, 0.2f, 0, 0, 0.3f, 1};
    d3fire::Card c[d3fire::kCards];
    YES(stand(f, film, 3, 1.5f, 6, c) == 1);
    YES(c[0].foot[0] == 3 && c[0].foot[1] == 1 && c[0].foot[2] == -4 && c[0].foot[3] == 1);
    NEAR(std::fabs(c[0].axis[0]), 1, 1e-5); NEAR(c[0].axis[2], 0, 1e-5);     // the eye looks along z
    NEAR(c[0].axis[3], 1.2 * 0.8 / 0.5, 1e-4);                                     // as much wider as the fire is
    NEAR(c[0].up[1], 2.4 * 1.8 / 1.5, 1e-3);                                       // as high as the flame of the physics
    f.flames[8] = 3;                                                                     // wind along +x
    YES(stand(f, film, 3, 1.5f, 6, c) == 1);
    YES(c[0].up[0] > 0.3f * c[0].up[1]);
    f.flames[8] = -3; stand(f, film, 3, 1.5f, 6, c); YES(c[0].up[0] < -0.3f * c[0].up[1]);
}
// Petrol on the ground is one rolling body over the whole of the spill, as wide as it, and grows with the flame of the physics, but not without bounds.
static void wide_petrol_is_one_body_over_the_whole_spill() {
    const Film film = small(1, 4);
    d3fire::FrameData f;
    d3fire::Card c[d3fire::kCards]; float was = 0;
    for (float tall : {0.5f, 2.0f, 2.3f, 9.0f}) {
        f.flames = {3, 0, -4, 6, 5e6f, tall, 0.6f, 0.2f, 0, 0, 0.3f, 2};
        YES(stand(f, film, 3, 1.5f, 6, c) == 1);
        YES(c[0].foot[0] == 3 && c[0].foot[1] == 0 && c[0].foot[2] == -4 && c[0].foot[3] == 1);
        NEAR(c[0].axis[3], 1.2 * 6 / 0.5, 1e-3);
        const float high = c[0].up[1]; YES(high >= was); was = high;
        YES(high >= 0.79f * 2.4f * 12 && high <= 1.26f * 2.4f * 12);
    }
}
static void cloud_of_a_blast_grows_without_a_jump_and_melts() {
    Film film = small(1, 4);
    film.rate = 5.5f; film.wide0 = 0.375f;                   // s; as the film of petrol is
    for (int petrol = 0; petrol < 2; ++petrol) {
        const Film* films[d3fire::kFilms] = {};
        films[petrol ? d3fire::BallFilm : d3fire::ChargeFilm] = &film;
        d3fire::Card c[d3fire::kCards];
        float high = 0, strength = 0; int drawn = 0;
        for (int i = 1; i < 840; ++i) {
            d3fire::FrameData f;
            f.booms = {0, 0, 0, float(i) / 60, 1, petrol ? 2.8f : 0.0f, 0.3f, 0};
            if (!d3fire::cards(f, films, 0, 2, 20, 0, c, d3fire::kCards)) break;
            ++drawn;
            if (i > 1) { YES(c[0].up[1] >= high && c[0].up[1] < high * 1.03f); YES(std::fabs(c[0].glow[2] - strength) < 0.02f); }
            high = c[0].up[1]; strength = c[0].glow[2];
        }
        YES(drawn > 480 && drawn < 839 && strength < 0.01f);     // seen for more than 8 s, gone before the record ends
    }
    d3fire::FrameData f; f.booms = {0, 0, 0, 1, 1, 0, 0.3f, 1};    // in water: no film
    const Film* films[d3fire::kFilms] = {}; films[d3fire::ChargeFilm] = &film;
    d3fire::Card c[d3fire::kCards];
    YES(d3fire::cards(f, films, 0, 2, 20, 0, c, d3fire::kCards) == 0);
}
static void film_clock_runs_with_the_puffs_and_apart_for_each_fire() {
    d3fire::FrameData f;
    f.flames = {0, 0, 0, 0.5f, 90000, 1, 2.1f, 0, 0, 0, 0.25f, 0,  5, 0, 0, 0.5f, 90000, 1, 2.1f, 0, 0, 0, 0.75f, 0};
    d3fire::FilmClock clock; clock.step(f, 0, f.clock);
    const float a = f.clock[0], b = f.clock[1];
    for (int i = 0; i < 60; ++i) clock.step(f, 1 / 60.0f, f.clock);
    NEAR(f.clock[0] - a, 2.1, 2e-3); NEAR(f.clock[1] - b, 2.1, 2e-3);
    YES(std::fabs(std::fmod(a - b, 1.0f)) > 0.05f);
}

// ---- how fire goes over (examples/phone/fire_spread.h)
static double secondsToLight(double q, double damp) {
    float dose = 0; const float need = d3fire::doseToLight(float(damp));
    for (int i = 1; i <= 60 * 3600; ++i) { dose = d3fire::doseAfter(dose, float(q), 1 / 60.0f); if (dose > need) return i / 60.0; }
    return -1;
}
static void fire_goes_over_after_the_time_of_a_thick_solid() {
    // t = pi/4 k rho c (Tig - T0)^2 / q^2
    for (double q : {15000.0, 25000.0, 50000.0}) NEAR(secondsToLight(q, 0) * q * q / (0.25 * 3.14159265 * 0.2e6 * 330 * 330), 1, 0.01);
    NEAR(secondsToLight(25000, 1) / secondsToLight(25000, 0), 5, 0.02);   // soaked wood
    YES(secondsToLight(11900, 0) < 0);                                    // below the least heat it never lights
    YES(d3fire::doseAfter(1e6f, 5000, 1) == 0);                           // and it forgets
}
static void fire_reaches_downwind_crates_only() {
    const double r = 2, q = 0.3 * 87000 / (4 * 3.14159265 * r * r);
    NEAR(d3fire::heatOn(2, 0, 0, 87000, 0, 0), q, 0.001 * q);
    const float still = d3fire::heatOn(1.2f, 0, 0, 87000, 0, 0);
    NEAR(d3fire::heatOn(1.2f, 0, 0, 87000, 8, 0) - still, 25000, 1);      // the flame lies on it
    NEAR(d3fire::heatOn(-1.2f, 0, 0, 87000, 8, 0) - still, 0, 1);         // upwind
    NEAR(d3fire::heatOn(0, 0, 1.2f, 87000, 8, 0) - still, 0, 1);          // beside
    NEAR(d3fire::heatOn(1.2f, 0, 0, 87000, 2.9f, 0) - still, 0, 1);       // the flame still stands
}

// ---- hot air that bends light (examples/phone/fire_haze.h)
static void hot_air_bends_light_as_its_density_says() {
    // Gladstone and Dale: n - 1 of air at 293 K and 1 atm is 2.7e-4 and goes with 1 / T; sqrt(6) eddies' worth of the difference
    for (double T : {320.0, 600.0, 1200.0}) NEAR(d3fire::hazeBend(float(T), 293) / (std::sqrt(6.0) * (2.7e-4 - 2.7e-4 * 293 / T)), 1, 0.01);
    YES(d3fire::hazeBend(293, 293) == 0); YES(d3fire::hazeBend(280, 293) == 0);
    d3fire::FrameData f; f.weather[4] = 293;
    auto puff = [&](float x, float T) { float p[d3fire::kPuffFloats] = {x, 1, 0, 0.5f, 0, 1, 0, T}; f.puffs.insert(f.puffs.end(), p, p + d3fire::kPuffFloats); };
    d3fire::Haze h[d3fire::kHazes];
    puff(5, 293); YES(d3fire::hazes(f, 0, 0, 1, 0, h, d3fire::kHazes) == 0);   // air as warm as all else: no change of the picture
    for (int i = 0; i < 100; ++i) puff(5 + 0.3f * float(i), 400);
    puff(40, 1500); const int n = d3fire::hazes(f, 0, 0, 1, 0, h, d3fire::kHazes);
    YES(n == d3fire::kHazes); YES(h[0].x == 5); YES(std::is_sorted(h, h + n, [](const d3fire::Haze& a, const d3fire::Haze& b) { return a.x < b.x; }));   // the near ones win
}
static void roads_shimmer_only_in_hot_dry_calm_sun() {
    const float hot[8] = {0.5f, 0, 0, 0.2f, 313, 0, 0, 0}; YES(d3fire::mirage(hot) > 0.95f);
    const int at[] = {0, 3, 4, 5, 6}; const float off[] = {4.5f, 0.75f, 302, 0.5f, 1};
    for (int i = 0; i < 5; ++i) { float w[8]; std::copy(hot, hot + 8, w); w[at[i]] = off[i]; YES(d3fire::mirage(w) == 0); }
}

int main() {
    hot_air_bends_light_as_its_density_says();
    roads_shimmer_only_in_hot_dry_calm_sun();
    fire_goes_over_after_the_time_of_a_thick_solid();
    fire_reaches_downwind_crates_only();
    film_packs_and_unpacks_within_its_rounding();
    film_file_rejects_what_is_damaged();
    film_card_stands_at_the_fire_across_the_view_and_leans_with_the_wind();
    wide_petrol_is_one_body_over_the_whole_spill();
    cloud_of_a_blast_grows_without_a_jump_and_melts();
    film_clock_runs_with_the_puffs_and_apart_for_each_fire();
    return finish("film3d");
}
