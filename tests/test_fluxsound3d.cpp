// Flux, the sound part: Sabine and Eyring, the level in a room, sound through a wall into the next
// room, the way around a corner and Maekawa's loss, reciprocity, the open field.
#include <cmath>

#include "check.h"
#include "d3/physics/d3/flux.h"

using namespace d3;
using namespace d3::phys::dim3;


static const float kAirDbKm[kBands] = {0.3f, 1.1f, 2.8f, 5.0f, 9.0f, 22.9f, 76.6f};

static int block(World& w, Vec3 at, Vec3 half, int material, Quat turn = {}) {
    BodyDef b; b.type = BodyType::Static; b.position = at; b.rotation = turn; b.material = uint8_t(material);
    return w.addBox(b, half);
}
// The inside is lo..hi; walls of thickness t outside of it.
static void room(World& w, Vec3 lo, Vec3 hi, float t, int m, Quat turn = {}) {
    const Vec3 c = (lo + hi) * 0.5f, h = (hi - lo) * 0.5f;
    for (int a = 0; a < 3; ++a) for (int s = -1; s <= 1; s += 2) {
        Vec3 e = h + Vec3{t, t, t}, at;
        setAt(e, a, 0.5f * t);
        setAt(at, a, float(s) * (get(h, a) + 0.5f * t));
        block(w, rotate(turn, c + at), e, m, turn);
    }
}
static FluxMaterial wall(const float (&a)[kBands], float lossDb = 60, float thick = 0.2f) {
    FluxMaterial m;
    for (int b = 0; b < kBands; ++b) { m.soundAbsorption[b] = a[b]; m.soundLossDb[b] = lossDb; }
    m.wallThickness = thick;
    return m;
}
static float eyring(float volume, float surface, float a, float c, int band, float air) {
    const float m = air * kAirDbKm[band] / 4342.945f;
    return 13.815511f / (c * (-surface * std::log(1 - a) / (4 * volume) + m));
}

// Sound of 1 W from `from` that reaches `to` after at least one reflection: random walks in a box room
// with matte walls. Energy fluence, per band. Shares nothing with Flux.
static void walk(Vec3 lo, Vec3 hi, Vec3 from, Vec3 to, const float (&a)[kBands], int walks, double (&out)[kBands]) {
    uint64_t state = 88172645463325252ull;
    auto rnd = [&] { state ^= state << 13; state ^= state >> 7; state ^= state << 17; return float(state >> 40) * (1.0f / 16777216.0f); };
    for (double& o : out) o = 0;
    for (int i = 0; i < walks; ++i) {
        const float z0 = 2 * rnd() - 1, f0 = 2 * kPi * rnd(), r0 = std::sqrt(1 - z0 * z0);
        Vec3 p = from, d{r0 * std::cos(f0), r0 * std::sin(f0), z0};
        double w[kBands];
        for (double& v : w) v = 1.0 / walks;
        for (int hit = 0; hit < 400 && w[0] * walks > 1e-4; ++hit) {
            float t = 1e9f;
            int axis = 0;
            for (int k = 0; k < 3; ++k) {
                const float v = get(d, k);
                if (v == 0) continue;
                const float s = ((v > 0 ? get(hi, k) : get(lo, k)) - get(p, k)) / v;
                if (s < t) { t = s; axis = k; }
            }
            p += d * t;
            const float side = get(d, axis) > 0 ? -1.0f : 1.0f;
            setAt(p, axis, side < 0 ? get(hi, axis) : get(lo, axis));
            const Vec3 l = to - p;
            const float r2 = lengthSq(l), cosine = side * get(l, axis) / std::sqrt(r2);
            for (int b = 0; b < kBands; ++b) { w[b] *= double(1 - a[b]); out[b] += w[b] * double(cosine / (kPi * r2)); }
            const float s2 = rnd(), f = 2 * kPi * rnd(), s = std::sqrt(s2);
            setAt(d, axis, side * std::sqrt(1 - s2)); setAt(d, (axis + 1) % 3, s * std::cos(f)); setAt(d, (axis + 2) % 3, s * std::sin(f));
        }
    }
}

int main() {
    const float c = 331.3f * std::sqrt(1 + 20 / 273.15f);
    const float kinds[kBands] = {0.03f, 0.06f, 0.1f, 0.15f, 0.25f, 0.4f, 0.6f};
    // 1. A box-shaped room, absorption even: decay time (Eyring with air), level 16 pi (1 - a) / (S a),
    //    volume, mean free path 4 V / S. Then a room that does not fit the voxels.
    for (int pass = 0; pass < 2; ++pass) {
        World w;
        Flux f;
        f.params.levels = 1; f.params.cellSize = 0.25f; f.params.airAbsorption = pass ? 1.0f : 0.0f;
        const Vec3 lo = pass ? Vec3{-2.65f, -1.45f, -2.05f} : Vec3{-3, -1.5f, -2.5f}, hi = -lo, size = hi - lo;
        const Quat turn = pass ? axisAngle(normalize(Vec3{0.2f, 1, 0.1f}), 0.35f) : Quat{};
        room(w, lo, hi, 0.4f, 1, turn);
        f.setMaterial(1, wall(kinds));
        const DVec3 ear = DVec3(rotate(turn, Vec3{-1.3f, 0.2f, 0.9f}));
        f.setListener(ear);
        f.settle(w, ear, 12);
        const float V = size.x * size.y * size.z, S = 2 * (size.x * size.y + size.y * size.z + size.z * size.x);
        const RoomSound r = f.room();
        CHECK(r.ready, "the room is known after 12 cycles");
        // the turned room is made of steps: its volume is right to about half a cell in 3 m
        const float slack = pass ? 0.12f : 0.06f;
        for (int b = 0; b < kBands; ++b) {
            const float want = eyring(V, S, kinds[b], c, b, float(pass)), sabine = 55.26f * V / (c * S * kinds[b]);
            CHECK(std::fabs(r.rt60[b] / want - 1) < slack, "room %d, %g Hz: RT60 %.3f s, Eyring %.3f, Sabine %.3f", pass, kBandHz[b], r.rt60[b], want, sabine);
        }
        CHECK(std::fabs(r.volume / V - 1) < slack, "room %d: volume %.1f m^3, true %.1f", pass, r.volume, V);
        CHECK(std::fabs(r.meanFreePath / (4 * V / S) - 1) < slack, "room %d: mean free path %.2f m, 4V/S = %.2f", pass, r.meanFreePath, 4 * V / S);
        const SoundPath p = f.soundPath(DVec3(rotate(turn, Vec3{1.4f, -0.3f, -0.8f})));
        double walked[kBands];
        walk(lo, hi, {-1.3f, 0.2f, 0.9f}, {1.4f, -0.3f, -0.8f}, kinds, 40000, walked);
        for (int b = 0; b < kBands; ++b) {
            const float a = kinds[b], air = pass ? 1 - kAirDbKm[b] / 4342.945f * c * eyring(V, S, a, c, b, 1) / 13.8155f : 1.0f;
            const float want = 10 * std::log10(4 * kPi * float(walked[b]) * air), diffuse = 10 * std::log10(16 * kPi * (1 - a) / (S * a) * air), got = 10 * std::log10(p.reverb[b]);
            CHECK(std::fabs(got - want) < (pass ? 0.6f : 0.35f), "room %d, %g Hz: reverberant level %.2f dB, random walks %.2f, diffuse theory %.2f", pass, kBandHz[b], got, want, diffuse);
        }
        CHECK(p.reached && p.occlusion[3] == 0 && std::fabs(p.direct[3] * p.distance * p.distance - 1) < 0.01f, "free sight: gain %g at %g m", p.direct[3], p.distance);
    }
    // 2. Two rooms with a wall of 20 dB and 0.1 m between them: level difference R + 10 lg (A2 / S).
    {
        World w;
        Flux f;
        f.params.levels = 1; f.params.cellSize = 0.25f;
        room(w, {-4, -1.5f, -2}, {4, 1.5f, 2}, 0.5f, 1);
        block(w, {0.125f, 0, 0}, {0.05f, 1.5f, 2}, 2);
        const float a[kBands] = {0.2f, 0.2f, 0.2f, 0.2f, 0.2f, 0.2f, 0.2f};
        f.setMaterial(1, wall(a)); f.setMaterial(2, wall(a, 20, 0.1f));
        f.params.airAbsorption = 0;
        f.setListener({-2.4, 0.1, 0.3});
        f.settle(w, {0, 0, 0}, 20);
        const SoundPath near = f.soundPath({-1, 0.3, -0.7}), far = f.soundPath({1.6, 0.3, -0.7});
        const float S = 12, A2 = 0.2f * 2 * (3.825f * 3 + 3.825f * 4 + 12) - 0.01f * S;
        // the direct sound falls on the wall too: total field on the wall by the share of the solid angle
        const float drop = 10 * std::log10((near.reverb[3] + 0) / far.reverb[3]), want = 20 + 10 * std::log10(A2 / S);
        CHECK(std::fabs(drop - want) < 1.2f, "next room: %.2f dB quieter, theory of diffuse fields %.2f", drop, want);
        CHECK(!far.reached && std::fabs(10 * std::log10(far.direct[3] * far.distance * far.distance) + 20) < 0.3f, "straight through the wall: %.2f dB, wanted -20", 10 * std::log10(far.direct[3] * far.distance * far.distance));
        CHECK(std::fabs(far.occlusion[3] - 0.9f) < 0.01f, "occlusion of 20 dB is 0.9 of the amplitude: %g", far.occlusion[3]);
    }
    // 3. Around the edge of a high, long wall on open ground: path by geometry, loss by Maekawa.
    {
        World w;
        Flux f;
        f.params.levels = 1; f.params.cellSize = 0.5f;
        block(w, {0, -0.5f, 0}, {40, 0.5f, 40}, 1);
        block(w, {0, 5, -10}, {0.15f, 5, 11}, 1);  // ends at z = 1
        const float a[kBands] = {0.05f, 0.05f, 0.05f, 0.05f, 0.05f, 0.05f, 0.05f};
        f.setMaterial(1, wall(a, 50, 0.3f));
        const DVec3 ear{-4, 1.5, -2}, src{3, 1.5, -1};
        f.setListener(ear);
        f.settle(w, ear, 5);
        const SoundPath p = f.soundPath(src);
        // two edges: (-0.15, 1), (0.15, 1)
        const float want = std::hypot(3.85f, 3.0f) + 0.3f + std::hypot(2.85f, 2.0f), straight = std::hypot(7.0f, 1.0f);
        CHECK(p.reached && std::fabs(p.pathLength - want) < 0.05f, "around the edge: %.3f m, geometry %.3f (straight %.3f)", p.pathLength, want, straight);
        CHECK(std::fabs(p.delay - p.pathLength / c) < 1e-6f, "delay %g s", p.delay);
        const Vec3 toEdge = normalize(Vec3{3.85f, 0, 3});
        CHECK(dot(p.direction, toEdge) > 0.995f, "seems to come from the edge: (%.2f %.2f %.2f)", p.direction.x, p.direction.y, p.direction.z);
        for (int b = 0; b < kBands; ++b) {
            const float N = 2 * (want - straight) * kBandHz[b] / c, loss = std::fmin(25.0f, 10 * std::log10(3 + 20 * N)) + kAirDbKm[b] * want / 1000;
            const float got = -10 * std::log10(p.around[b] * p.pathLength * p.pathLength);
            CHECK(std::fabs(got - loss) < 0.3f, "%g Hz: loss around the edge %.2f dB, Maekawa %.2f", kBandHz[b], got, loss);
        }
        const SoundPath free = f.soundPath({-14, 1.5, -2});
        CHECK(free.reached && free.around[0] == 0 && std::fabs(free.direct[0] * 100 - 1) < 0.01f, "10 m in the open: %g", free.direct[0]);
        CHECK(f.room().open > 0.85f, "sound is lost to the open: %g", f.room().open);
        CHECK(free.reverb[3] < 0.1f * free.direct[3] * 20, "and it is quiet: %g against %g", free.reverb[3], free.direct[3]);
    }
    // 4. A corridor with a door around the corner: from both ends the same reverberation.
    {
        World w;
        Flux f;
        f.params.levels = 1; f.params.cellSize = 0.25f;
        room(w, {-5, 0, -3}, {5, 3, 3}, 0.4f, 1);
        block(w, {0.1f, 1.5f, -1}, {0.1f, 1.5f, 2}, 1);  // opening of 2 m at z = 1..3
        const float a[kBands] = {0.1f, 0.1f, 0.1f, 0.1f, 0.1f, 0.1f, 0.1f};
        f.setMaterial(1, wall(a, 60));
        const DVec3 A{-3.5, 1.4, -1.6}, B{3.2, 1.2, -1.1};
        f.setListener(A);
        f.settle(w, {0, 1.5, 0}, 25);
        const SoundPath ab = f.soundPath(B);
        f.clearListener();
        f.setListener(B);
        f.settle(w, {0, 1.5, 0}, 25);
        const SoundPath ba = f.soundPath(A);
        const float diff = 10 * std::log10(ab.reverb[3] / ba.reverb[3]);
        CHECK(std::fabs(diff) < 0.5f, "reciprocity: %.2f dB", diff);
        CHECK(std::fabs(ab.pathLength - ba.pathLength) < 0.05f && ab.reached && ba.reached, "ways %.3f and %.3f m", ab.pathLength, ba.pathLength);
        CHECK(ab.direction.x > 0.5f && ab.direction.z > 0.5f, "the opening is where the sound comes from (%.2f %.2f %.2f)", ab.direction.x, ab.direction.y, ab.direction.z);
    }
    return finish("flux sound 3D");
}
