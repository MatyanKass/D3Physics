// The scene with the drawn models: collision shapes made from them, and trees, fences and lamps along the track.
// Part of sim.cpp. Without a library everything stays as in the browser, bit for bit.
#pragma once
#include <cmath>
#include <map>
#include <string>

#include "vehicles.h"

namespace app {

// Which model stands for a shape. Hulls live as long as the program, so their address names them.
struct Fitted { int model = -1; float scale = 1; };   // model -2: seen already, as part of something else
struct Shapes {
    const models::Library* l = nullptr;
    std::map<const Hull*, Fitted> of;
    std::map<std::string, std::shared_ptr<const Hull>> made;
    int stones = 0;
    int crate[4] = {-1, -1, -1, -1}, plank = -1, raft = -1, pole = -1, brick[4] = {-1, -1, -1, -1};

    int find(const std::string& n) const { for (size_t i = 0; l && i < l->models.size(); ++i) if (l->models[i].name == n && !l->models[i].parts.empty()) return int(i); return -1; }
    // Hull k of a model, larger or smaller.
    std::shared_ptr<const Hull> hull(int model, size_t k, float scale, Fitted drawn) {
        const models::Model& m = l->models[size_t(model)];
        if (k >= m.hulls.size()) return nullptr;
        std::shared_ptr<const Hull>& h = made[m.name + "/" + std::to_string(k) + "/" + std::to_string(int(std::lround(scale * 4096))) + "/" + std::to_string(drawn.model)];
        if (!h) {
            std::vector<Vec3> p;
            const std::vector<float>& q = m.hulls[k].points;
            for (size_t i = 0; i + 2 < q.size(); i += 3) p.push_back(Vec3{q[i], q[i + 1], q[i + 2]} * scale);
            h = buildHull(p.data(), int(p.size()), Hull::kMaxVerts);
            if (h) of[h.get()] = drawn;
        }
        return h;
    }
    // Boxes are known by their size and look.
    Fitted box(const float* v) const {   // Item::v
        const float x = v[7], y = v[8], z = v[9], seed = v[11] - std::floor(v[11]);   // a burning one has its embers in the whole part
        auto is = [&](float a, float b, float c) { return std::fabs(x - a) < 0.002f && std::fabs(y - b) < 0.002f && std::fabs(z - c) < 0.002f; };
        const int look = int(v[10]);
        if (look == kBox) {
            if (x == y && y == z && x > 0.2f && x < 0.7f) return {crate[seed < 0.36f ? 0 : seed < 0.64f ? 1 : seed < 0.80f ? 2 : 3], x / 0.4f};
            if (is(0.1f, 0.8f, 0.4f)) return {plank, 1};
            if (is(1.5f, 0.15f, 1)) return {raft, 1};
        } else if (look == kBrick) { if (is(0.125f, 0.055f, 0.06f)) return {brick[int(seed * 3.99f)], 1}; }
        else if (look == kMetal) { if (is(0.05f, 2.2f, 0.05f)) return {pole, 1}; }
        return {};
    }
} shapes;

constexpr int kPickup = 7, kLorry = 8, kBuggy = 9;   // after the presets of the engine

int carModel(int preset) { return shapes.find(preset == kPickup ? "pickup" : preset == kLorry ? "lorry" : preset == kBuggy ? "buggy" : preset <= 2 || preset == 4 ? "coupe" : "none"); }
int fitCar(World& w, VehicleDef& def, int preset, const BodyDef& at) {
    const int model = carModel(preset);
    if (model < 0) return -1;
    if (preset >= kPickup) { def = preset == kPickup ? models::pickupDef() : preset == kLorry ? models::lorryDef() : models::buggyDef(); return models::makeBody(w, shapes.l->models[size_t(model)], def.chassis, at); }
    models::Model m; m.hulls = shapes.l->models[size_t(model)].hulls;   // the rally car stands higher
    const float lift = def.chassis.offset.y - ChassisDef{}.offset.y;
    for (models::Hull& h : m.hulls) for (size_t i = 1; i < h.points.size(); i += 3) h.points[i] += lift;
    return models::makeBody(w, m, def.chassis, at);
}
// Where a car takes in water: the bed of the pickup over its sides, and slowly what its two closed shapes stand for.
std::vector<VesselDef> fitHollows(int preset) {
    std::vector<VesselDef> out;
    const int model = carModel(preset);
    if (model < 0) return out;
    const float lift = preset >= kPickup ? 0.0f : vehiclePreset(VehiclePreset(preset)).chassis.offset.y - ChassisDef{}.offset.y;
    const auto hullOf = [&](size_t k) { return k < shapes.l->models[size_t(model)].hulls.size() ? shapes.hull(model, k, 1, {-2, 1}) : nullptr; };
    // The round holes a room under the bonnet or a frame has, open to the road below
    const auto open = [](VesselDef& v, float area) { for (int i = 0; i < 4; ++i) v.leaks[i] = {v.centre + Vec3{(i & 1 ? 1 : -1) * v.half.x, -v.half.y, (i & 2 ? 0.8f : -0.8f) * v.half.z}, area, 0}; };
    // The lines round a door on both sides: under it, and up its two edges. Rubber keeps out rain, not a pond: some millimetres
    // stay open below (drain slots of the door), less at the edges. Measured on the drawn lines; the widths are guesses.
    const auto door = [](VesselDef& v, int& n, float x, float z0, float z1, float y0, float y1, bool second) {
        for (float s : {-1.0f, 1.0f}) {
            v.gaps[n++] = {{s * x, y0, z0}, {s * x, y0, z1}, 0.004f, {0.35f * s, -1, 0}};   // the sill is under it: down and a little out
            if (!second) v.gaps[n++] = {{s * x, y0, z0}, {s * x, y1, z0}, 0.0015f, {s, 0, 0}};
            v.gaps[n++] = {{s * x, y0, z1}, {s * x, y1, z1}, 0.0015f, {s, 0, 0}};
        }
    };
    if (preset == kPickup) {
        VesselDef nose; nose.enclosed = true; nose.centre = {0, 0.80f, 1.73f}; nose.half = {0.78f, 0.27f, 0.64f};
        open(nose, 0.012f);
        out.push_back(nose);
        // The cab, one room from its floor to the roof: as wide as its volume over the doors and under the glass makes it
        VesselDef cab; cab.enclosed = true; cab.centre = {0, 1.075f, 0.125f}; cab.half = {0.80f, 0.515f, 0.92f};
        cab.baffled = 0.15f;                                                            // seats
        int n = 0;
        door(cab, n, 0.945f, 0.035f, 1.03f, 0.56f, 1.25f, false); door(cab, n, 0.945f, 0.035f, -0.72f, 0.56f, 1.25f, true);
        out.push_back(cab);
    } else if (preset == kLorry || preset == kBuggy) {
        for (size_t k = 0; k < (preset == kBuggy ? 1 : 2); ++k) {
            const auto h = hullOf(k);
            if (!h) continue;
            const Vec3 half = (h->bounds.hi - h->bounds.lo) * 0.5f, at = center(h->bounds);
            VesselDef v; v.enclosed = true;
            // Nearly as long and wide as the shell, so that below the waterline it holds what the shell displaces, and as high as
            // 0.94 of the shell's volume makes it: the rest is sheet metal, seats and engine.
            // And about its middle, or what a wedge displaces and what is in it would turn the car over between them, forever.
            const float x = 0.95f * half.x, z = 0.95f * half.z - std::fabs(h->centroid.z - at.z), high = minf(0.94f * h->volume / (4 * x * z), 1.9f * half.y), low = at.y - half.y + 0.02f;
            v.centre = {at.x, clampf(h->centroid.y, low + 0.5f * high, at.y + half.y - 0.5f * high), h->centroid.z}; v.half = {x, 0.5f * high, z};
            if (preset == kLorry && k == 0) { int n = 0; v.baffled = 0.15f; door(v, n, 1.10f, 1.20f, 2.42f, 0.82f, 1.56f, false); open(v, 0.05f); }   // the cab stands over the engine: its tunnel and pedals are open below
            else open(v, 0.06f);   // the nose of a buggy and the frame of a lorry are open below: they go under as fast as they are pushed
            out.push_back(v);
        }
    } else if (const auto low = hullOf(0), high = hullOf(1); low && high) {
        // Nose, cabin and boot with the shell's cross-section; the cabin goes on up to the roof
        const Vec3 half = (low->bounds.hi - low->bounds.lo) * 0.5f, at = center(low->bounds) + Vec3{0, lift, 0};
        const float x = 0.95f * half.x, z = 0.95f * half.z, tall = minf(0.94f * low->volume / (4 * x * z), 1.9f * half.y), foot = at.y - half.y + 0.02f;
        const float cut[4] = {at.z - z, -0.85f, 0.75f, at.z + z};
        for (int k : {2, 1, 0}) {
            const float zc = 0.5f * (cut[k] + cut[k + 1]), hz = 0.5f * (cut[k + 1] - cut[k]) - 0.01f, up = tall + (k == 1 ? 0.94f * high->volume / (4 * x * hz) : 0);
            VesselDef v; v.enclosed = true; v.centre = {0, foot + 0.5f * up, zc}; v.half = {x, 0.5f * up, hz};
            if (k == 1) { int n = 0; v.baffled = 0.15f; door(v, n, 0.87f, -0.46f, 0.62f, 0.262f + lift, 0.85f + lift, false); } else open(v, k ? 0.012f : 0.002f);
            out.push_back(v);
        }
    }
    if (preset == kPickup) {
        // the floor of the bed is a box of sheet metal: it floods too, or its solid collision shape would float a ton
        VesselDef f; f.enclosed = true; f.centre = {0, 0.585f, -1.71f}; f.half = {0.88f, 0.075f, 0.82f};
        for (int i = 0; i < 2; ++i) f.leaks[i] = {{i ? 0.88f : -0.88f, 0.52f, -2.4f}, 0.012f, 0};
        out.push_back(f);
        VesselDef v; v.centre = {0, 0.9035f, -1.71f}; v.half = {0.795f, 0.2465f, 0.805f};   // as the drawn liner
        for (int i = 0; i < 2; ++i) v.blocks[i] = {i ? 0.70f : -0.70f, 0.15f, 0.125f, 0.545f, 0.408f};        // the wheel boxes
        v.rim[3] = 9;                                                                    // the cab
        // under the tailgate and up both its sides, where its lines are drawn; and a drain in each corner of the floor
        v.gaps[0] = {{-0.77f, 0.659f, -2.60f}, {0.77f, 0.659f, -2.60f}, 0.0025f, {0, -1, -0.35f}};
        for (int i = 0; i < 2; ++i) v.gaps[1 + i] = {{i ? 0.77f : -0.77f, 0.67f, -2.60f}, {i ? 0.77f : -0.77f, 1.15f, -2.60f}, 0.002f, {0, 0, -1}};
        for (int i = 0; i < 4; ++i) v.gaps[3 + i] = {{i & 1 ? 0.70f : -0.71f, 0.49f, i & 2 ? -0.97f : -2.40f}, {i & 1 ? 0.71f : -0.70f, 0.49f, i & 2 ? -0.97f : -2.40f}, 0.015f, {0, -1, 0}};
        out.push_back(v);
    }
    if (preset == kLorry) {
        VesselDef f; f.enclosed = true; f.centre = {0, 1.045f, -1.025f}; f.half = {1.06f, 0.045f, 1.87f};   // boards on a frame: it does not carry the lorry
        for (int i = 0; i < 2; ++i) f.leaks[i] = {{i ? 1.05f : -1.05f, 1.0f, -2.5f}, 0.02f, 0};
        out.push_back(f);
        VesselDef v; v.centre = {0, 1.3125f, -1.025f}; v.half = {1.070f, 0.2125f, 1.872f};                     // between the drop sides
        // under the drop sides and the tail, and at its two corners
        for (int i = 0; i < 2; ++i) {
            const float s = i ? 1.0f : -1.0f;
            v.gaps[i] = {{s * 1.145f, 1.10f, -2.88f}, {s * 1.145f, 1.10f, 0.83f}, 0.003f, {0.35f * s, -1, 0}};
            v.gaps[3 + i] = {{s * 1.07f, 1.11f, -2.965f}, {s * 1.07f, 1.52f, -2.965f}, 0.004f, {0, 0, -1}};
        }
        v.gaps[2] = {{-1.06f, 1.10f, -2.965f}, {1.06f, 1.10f, -2.965f}, 0.005f, {0, -1, -0.35f}};
        out.push_back(v);
    }
    if (preset == kBuggy) {
        VesselDef v; v.centre = {0, 0.6815f, -0.425f}; v.half = {0.540f, 0.1785f, 0.970f}; v.rim[3] = 9;     // the tub; the nose closes it in front
        v.gaps[0] = {{-0.53f, 0.505f, -1.47f}, {0.53f, 0.505f, -1.47f}, 0.005f, {0, -1, -0.35f}};      // the seams of the floor: behind and along both sides
        for (int i = 0; i < 2; ++i) v.gaps[1 + i] = {{i ? 0.615f : -0.615f, 0.505f, -1.35f}, {i ? 0.615f : -0.615f, 0.505f, 0.45f}, 0.0025f, {i ? 0.35f : -0.35f, -1, 0}};
        out.push_back(v);
        // Its floor and sides are sheet too, the cage is tubes and the wing a skin, but their collision shapes are solid and 5 to 17 cm
        // thick: as wood they would hold a third of the car up, most of it at the tail. They fill like the floor of the pickup's bed.
        const Vec3 at[6] = {{0, 0.475f, -0.455f}, {-0.58f, 0.68f, -0.455f}, {0.58f, 0.68f, -0.455f}, {0, 1.575f, -1.6f}, {-0.545f, 1.22f, -0.2f}, {0.545f, 1.22f, -0.2f}},
            half[6] = {{0.585f, 0.023f, 0.98f}, {0.028f, 0.172f, 0.98f}, {0.028f, 0.172f, 0.98f}, {0.78f, 0.052f, 0.165f}, {0.045f, 0.33f, 0.38f}, {0.045f, 0.33f, 0.38f}};
        for (int i = 0; i < 6; ++i) { VesselDef f; f.enclosed = true; f.centre = at[i]; f.half = half[i]; open(f, 0.012f); out.push_back(f); }
    }
    return out;
}
// The inside of the drawn shells, about 3 cm within the paint (measured on the drawn triangles); the wheel arches are left
// out, real ones flood. The last number names the hollow of fitHollows whose water stands there.
std::vector<DryBox> fitDry(int preset) {
    if (preset == kPickup) return {
        {{0, 0.905f, -1.73f}, {0.92f, 0.265f, 0.87f}, 1, 1, 3},        // the bed, from under its floor to the tops of its sides: below that the pond is seen under the bumper
        {{0, 0.65f, 1.645f}, {0.56f, 0.20f, 0.695f}, 1, 1, 0},         // between the front wheels
        {{0, 0.65f, 0.05f}, {0.90f, 0.20f, 0.90f}, 1, 1, 1},           // between the sills
        {{0, 1.00f, 1.66f}, {0.90f, 0.17f, 0.59f}, 1, 1, 0},           // bonnet
        {{0, 1.00f, 0.10f}, {0.90f, 0.17f, 0.97f}, 1, 1, 1},           // doors
        {{0, 1.46f, -0.28f}, {0.73f, 0.33f, 0.58f}, 1.17f, 1, 1},      // cab
        {{0, 1.32f, 0.56f}, {0.77f, 0.17f, 0.30f}, 1.1f, 1.4f, 1},     // behind the windscreen
    };
    if (preset == kLorry) return {
        {{0, 1.30f, -1.025f}, {1.075f, 0.20f, 1.88f}, 1, 1, 3},         // between the drop sides
        {{0, 1.30f, 1.84f}, {0.98f, 0.33f, 0.76f}, 1, 1, 0},            // the cab to its windows
        {{0, 1.95f, 1.75f}, {0.90f, 0.42f, 0.62f}, 1.05f, 1.15f, 0},    // and up to its roof
    };
    if (preset == kBuggy) return {{{0, 0.6815f, -0.425f}, {0.545f, 0.18f, 0.975f}, 1, 1, 1}, {{0, 0.64f, 1.05f}, {0.34f, 0.12f, 0.55f}, 1, 1, 0}};
    if (preset > 2 && preset != 4) return {};
    const float lift = vehiclePreset(VehiclePreset(preset)).chassis.offset.y - ChassisDef{}.offset.y;
    std::vector<DryBox> out{
        {{0, 0.49f, 1.29f}, {0.53f, 0.27f, 0.44f}, 1, 1, 0},           // between the wheels: nose and tail
        {{0, 0.49f, -1.41f}, {0.53f, 0.27f, 0.56f}, 1, 1, 2},
        {{0, 0.49f, 0.0f}, {0.84f, 0.27f, 0.85f}, 1, 1, 1},            // between the sills
        {{0, 0.78f, 1.175f}, {0.84f, 0.18f, 0.425f}, 1, 1, 0},         // above the wheels: nose, cabin, tail
        {{0, 0.78f, -0.05f}, {0.84f, 0.18f, 0.80f}, 1, 1, 1},
        {{0, 0.78f, -1.375f}, {0.84f, 0.18f, 0.525f}, 1, 1, 2},
        {{0, 1.09f, -0.30f}, {0.55f, 0.18f, 0.62f}, 1.22f, 1.55f, 1},  // under the roof, wider and longer at the foot
    };
    for (DryBox& b : out) b.centre.y += lift;
    return out;
}
std::shared_ptr<const Hull> fitHull(const char* what, float size) {
    std::string name = what;
    if (name == "stone") { name += " " + std::to_string(shapes.stones % 5 + 1); ++shapes.stones; }
    const int model = shapes.find(name);
    return model < 0 ? nullptr : shapes.hull(model, 0, size, {model, size});
}

// A corner of the yard by the start: vehicles that stand there, stores and things of every day. kg 0: it never moves.
struct YardThing { const char* name; float x, z, yaw, up, kg; };
constexpr YardThing kYard[] = {
    {"lorry", -10.0f, -36.0f, 0.5f, 0, 0}, {"buggy", 8.5f, -43.0f, -0.7f, 0, 0},
    {"container red", -26.0f, -40.0f, 1.571f, 0, 0}, {"container blue", -26.0f, -33.0f, 1.571f, 0, 0}, {"container blue", -26.0f, -40.0f, 1.571f, 2.59f, 0},
    {"drum rusty", -6.0f, -45.0f, 0.3f, 0, 24}, {"drum rusty", -6.7f, -45.3f, 2.1f, 0, 24}, {"drum plastic", -6.2f, -46.0f, 1.2f, 0, 10}, {"drum fire", -13.0f, -41.0f, 0.0f, 0, 0},
    {"drum plastic", 13.0f, -35.0f, 0.4f, 0, 10}, {"drum rusty", 13.7f, -35.4f, 1.0f, 0, 24},
    {"gas bottle", -13.4f, -34.0f, 0.2f, 0, 62}, {"gas bottle", -13.8f, -34.3f, 1.9f, 0, 62}, {"gas bottle", -13.3f, -34.6f, 0.8f, 0, 62},
    {"fuel can", 10.6f, -42.0f, 0.4f, 0, 14}, {"fuel can", 10.9f, -42.3f, -0.5f, 0, 14}, {"fuel can", -5.5f, -44.2f, 1.3f, 0, 14},
    {"bench", -18.6f, -40.5f, 1.571f, 0, 38}, {"bench", 16.0f, -47.0f, 1.0f, 0, 38},
    {"cable reel", 12.0f, -30.0f, 0.6f, 0, 110}, {"cable reel", -16.0f, -28.0f, 1.9f, 0, 110},
    {"sign", 4.6f, -44.0f, 3.1416f, 0, 0}, {"sign", -4.6f, -22.0f, 3.1416f, 0, 0}};

// Things that never move. The same list for the physics and for the picture.
std::vector<Decor> plant(const models::Library& l) {
    std::vector<Decor> out;
    Shapes s; s.l = &l;
    uint32_t seed = 11;
    auto rnd = [&seed](float lo, float hi) { seed = seed * 1664525u + 1013904223u; return lo + (hi - lo) * float(seed >> 8) / 16777216.0f; };
    auto put = [&](int model, float x, float z, float yaw, float scale, float deeper = 0) { if (model >= 0) out.push_back({model, {x, bedAt(double(x), double(z)) - deeper, z}, yaw, scale}); };
    const int tree[3][3] = {{s.find("tree oak"), s.find("tree oak 2"), s.find("tree oak 3")}, {s.find("tree birch"), s.find("tree birch 2"), -1}, {s.find("tree pine"), s.find("tree pine 2"), s.find("tree pine 3")}};
    const int bush[3] = {s.find("bush"), s.find("bush 2"), -1}, grass = s.find("grass");
    // which of the variants: from the place, so that the rest of the scenery stays where it is
    auto variant = [](const int (&of)[3], float x, float z) {
        int n = 1; while (n < 3 && of[n] >= 0) ++n;
        const uint32_t h = (uint32_t(int32_t(x * 4)) * 73856093u) ^ (uint32_t(int32_t(z * 4)) * 19349663u);
        return of[(h * 2654435761u >> 16) % uint32_t(n)];
    };
    const int fence = s.find("fence"), lamp = s.find("lamp post"), gate = s.find("start gate"), barrier = s.find("barrier"), stack = s.find("tyre stack"), wall = s.find("tyre wall");
    const float turnAll = 6.2831853f;
    auto spot = [](float a, float side) { const float r = lineAt(a) + side; return Vec3{r * det::cos(a), 0, r * det::sin(a)}; };
    auto heading = [&](float a) { const Vec3 p = spot(a - 0.01f, 0), q = spot(a + 0.01f, 0); return det::atan2(q.x - p.x, q.z - p.z); };
    const float start = 104 / lineAt(0);   // before the grid of the race
    if (gate >= 0) { const Vec3 p = spot(start, 0); put(gate, p.x, p.z, heading(start), 1); }
    // lamps outside of the track, the arm over it
    if (lamp >= 0) {
        const models::Part& p = l.models[size_t(lamp)].parts[0];
        const float way = p.lo[2] + p.hi[2] > 0 ? 1.0f : -1.0f;
        for (int i = 0; i < 18; ++i) {
            const float a = turnAll * (float(i) + 0.5f) / 18; const Vec3 at = spot(a, 9.6f), road = spot(a, 0);
            put(lamp, at.x, at.z, det::atan2((road.x - at.x) * way, (road.z - at.z) * way), 1);
        }
    }
    // fences, barriers and tyres where the track bends
    for (int k = 0; k < 4; ++k) for (int i = 0; i < 12; ++i) {
        const float a0 = 0.45f + turnAll * float(k) / 4, a = a0 + 2.5f * (float(i) - 5.5f) / (lineAt(a0) + 11.5f); const Vec3 p = spot(a, 11.5f);
        put(fence, p.x, p.z, heading(a) - turnAll / 4, 1, 0.05f);
    }
    for (int k = 0; k < 2; ++k) for (int i = 0; i < 6; ++i) {
        const float a0 = 2.1f + 3.0f * float(k), a = a0 + 3.3f * (float(i) - 2.5f) / (lineAt(a0) + 9.4f); const Vec3 p = spot(a, 9.4f);
        put(k ? wall : barrier, p.x, p.z, heading(a) - turnAll / 4, 1, 0.03f);
    }
    for (float side : {-6.2f, 6.2f}) { const Vec3 p = spot(start, side); put(stack, p.x, p.z, 0, 1); }
    // trees, bushes and grass on both sides, thin near the road
    for (int i = 0; i < 90; ++i) {
        const float a = turnAll * (float(i) + rnd(0, 1)) / 90, side = rnd(0, 1) < 0.65f ? rnd(17, 48) : rnd(-24, -15); const Vec3 p = spot(a, side);
        if (std::hypot(p.x, p.z) < 72) continue;
        put(variant(tree[int(rnd(0, 2.99f))], p.x, p.z), p.x, p.z, rnd(0, turnAll), rnd(0.8f, 1.25f), 0.1f);
        if (i % 2 == 0) put(variant(bush, p.x, p.z), p.x + rnd(2, 4), p.z + rnd(-3, 3), rnd(0, turnAll), rnd(0.7f, 1.2f), 0.05f);
    }
    for (int i = 0; i < 150; ++i) { const float a = rnd(0, turnAll); const Vec3 p = spot(a, (i % 2 ? 1.0f : -1.0f) * rnd(9, 15)); if (std::hypot(p.x, p.z) > 68) put(grass, p.x, p.z, rnd(0, turnAll), rnd(0.8f, 1.6f), 0.02f); }
    for (const YardThing& t : kYard) if (const int m = s.find(t.name); m >= 0 && t.kg == 0) out.push_back({m, {t.x, bedAt(double(t.x), double(t.z)) + t.up, t.z}, t.yaw, 1});
    // around the pond, not in the way to the ramp and not on the beach where the waves run up
    for (int i = 0; i < 80; ++i) {
        const float a = rnd(0, turnAll), r = rnd(18.5f, 27), x = kPondX + r * det::cos(a), z = kPondZ + r * det::sin(a);
        const bool tall = std::hypot(x, z) > 68 && r > 20.5f;
        if ((std::fabs(x - (kPondX + 3)) < 6 && z < kPondZ) || (x < kPondX - 8 && std::fabs(z - kPondZ) < 14)) continue;
        if (tall && i % 3 == 0) put(variant(tree[int(rnd(0, 2.99f))], x, z), x, z, rnd(0, turnAll), rnd(0.7f, 1.0f), 0.1f);
        else if (tall && i % 3 == 1) put(variant(bush, x, z), x, z, rnd(0, turnAll), rnd(0.6f, 1.1f), 0.05f);
        else if (r < 21 || tall) put(grass, x, z, rnd(0, turnAll), rnd(0.8f, 1.5f), 0.02f);
    }
    return out;
}

// Before demo_init(): the shapes it asks for. After it: the bodies of the scenery.
void fitShapes(const models::Library* l) {
    if (shapes.l != l) { shapes = {}; shapes.l = l; }
    shapes.stones = 0;
    if (!l) { fit = {}; return; }
    shapes.crate[0] = shapes.find("crate"); shapes.crate[1] = shapes.find("crate 2"); shapes.crate[2] = shapes.find("chest"); shapes.crate[3] = shapes.find("carton"); shapes.plank = shapes.find("plank"); shapes.raft = shapes.find("raft"); shapes.pole = shapes.find("flag pole");
    for (int i = 0; i < 4; ++i) shapes.brick[i] = shapes.find("brick " + std::to_string(i + 1));
    fit.car = fitCar; fit.hull = fitHull; fit.hollows = fitHollows; fit.dry = fitDry;
}
void standScenery(World& w, const std::vector<Decor>& all) {
    for (const Decor& d : all) {
        const size_t n = shapes.l->models[size_t(d.model)].hulls.size();
        if (n == 0) continue;
        BodyDef b; b.type = BodyType::Static; b.position = {double(d.place[0]), double(d.place[1]), double(d.place[2])}; b.rotation = axisAngle({0, 1, 0}, d.yaw);
        const int body = w.createBody(b);
        ShapeDef s; s.material = kMetal; s.friction = 0.6f;
        for (size_t k = 0; k < n; ++k) if (const auto h = shapes.hull(d.model, k, d.scale, {-2, 1})) w.attachHull(body, s, h);
    }
    // what can be knocked over: at rest until something comes
    for (const YardThing& t : kYard) if (const int m = shapes.find(t.name); m >= 0 && t.kg > 0) {
        BodyDef b; b.position = {double(t.x), double(bedAt(double(t.x), double(t.z)) + t.up + 0.004f), double(t.z)}; b.rotation = axisAngle({0, 1, 0}, t.yaw);
        const int body = w.createBody(b);
        std::vector<std::shared_ptr<const Hull>> parts; float volume = 0;
        for (size_t k = 0; k < shapes.l->models[size_t(m)].hulls.size(); ++k) if (auto h = shapes.hull(m, k, 1, {k ? -2 : m, 1})) { volume += h->volume; parts.push_back(std::move(h)); }
        ShapeDef s; s.material = kMetal; s.friction = 0.55f; s.density = t.kg / maxf(volume, 1e-3f);
        for (const auto& h : parts) w.attachHull(body, s, h);
    }
    // the rowing boat floats on the pond: thin walls around its hollow, about 100 kg
    if (const int m = shapes.find("rowboat"); m >= 0) {
        BodyDef b; b.position = {double(kPondX + 4), double(kPondLevel), double(kPondZ + 2)}; b.rotation = axisAngle({0, 1, 0}, 2.2f);
        const int body = w.createBody(b);
        ShapeDef s; s.material = kMetal; s.density = 450;
        for (size_t k = 0; k < shapes.l->models[size_t(m)].hulls.size(); ++k) if (const auto h = shapes.hull(m, k, 1, {k ? -2 : m, 1})) w.attachHull(body, s, h);
        VesselDef v; v.body = body; v.centre = {0, 0.315f, -0.20f}; v.half = {0.52f, 0.145f, 1.20f}; v.floorX = 0.8f; v.floorZ = 0.95f;   // dry inside until a wave comes over
        if (::demo->sim.has(Part::Water)) ::demo->sim.water().addVessel(v);
    }
}

}  // namespace app
