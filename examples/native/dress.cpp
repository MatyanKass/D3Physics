#include "dress.h"

#include <algorithm>
#include <cmath>
#include <cstring>

#include "models.h"
#include "vehicles.h"

namespace app {
namespace {

const float kColours[7][3] = {{0.62f, 0.115f, 0.012f}, {0.012f, 0.06f, 0.30f}, {0.012f, 0.12f, 0.045f}, {0.50f, 0.27f, 0.015f}, {0.30f, 0.32f, 0.33f}, {0.07f, 0.09f, 0.03f}, {0.012f, 0.012f, 0.015f}};   // linear light

Q4 times(Q4 a, Q4 b) {
    return {a.w * b.x + a.x * b.w + a.y * b.z - a.z * b.y, a.w * b.y - a.x * b.z + a.y * b.w + a.z * b.x, a.w * b.z + a.x * b.y - a.y * b.x + a.z * b.w, a.w * b.w - a.x * b.x - a.y * b.y - a.z * b.z};
}
Q4 about(V3 axis, float angle) { const float s = std::sin(angle / 2); return {axis.x * s, axis.y * s, axis.z * s, std::cos(angle / 2)}; }
struct Pose { V3 p; Q4 q; };
Pose between(const float* a, const float* b, float t) {   // 7 floats each
    const V3 p{b[0], b[1], b[2]};
    const Q4 q{b[3], b[4], b[5], b[6]};
    if (!a || len(p - V3{a[0], a[1], a[2]}) > 3) return {p, q};
    return {lerp({a[0], a[1], a[2]}, p, t), nlerp({a[3], a[4], a[5], a[6]}, q, t)};
}

}  // namespace

void Wardrobe::make(const models::Library* l, const std::vector<Decor>* decor) {
    l_ = l; decor_ = decor; size_.clear(); tall_.clear(); card_.clear();
    for (int& c : car_) c = -1;
    if (!l) return;
    auto find = [&](const char* n) { for (size_t i = 0; i < l->models.size(); ++i) if (l->models[i].name == n && !l->models[i].parts.empty()) return int(i); return -1; };
    car_[0] = car_[1] = car_[2] = car_[4] = find("coupe");
    car_[7] = find("pickup"); car_[8] = find("lorry"); car_[9] = find("buggy");
    for (const models::Model& m : l->models) {
        float most = 0, top = 0; bool card = false;
        for (const models::Part& p : m.parts) { for (int k = 0; k < 3; ++k) most = std::max(most, p.hi[k] - p.lo[k]); top = std::max(top, p.hi[1] - p.lo[1]); card = card || p.kind == models::Part::Card; }
        size_.push_back(most); tall_.push_back(top); card_.push_back(card);
    }
}

// All parts of a thing without moving ones. Plants: near the leaves, far away the picture.
void Wardrobe::put(const Scene& s, int model, float scale, V3 p, Q4 q, const float* look) {
    MeshItem i;
    if (look) if (const float burnt = look[0] - std::floor(look[0]); burnt > 0) { i.lamps[0] = look[1] - std::floor(look[1]); i.lamps[1] = std::floor(look[1]) / 15; i.lamps[3] = -std::min(1.0f, burnt * 2.04f); }
    i.model = model; i.scale = scale; i.size = (card_[size_t(model)] ? tall_ : size_)[size_t(model)] * scale;
    const models::Model& m = l_->models[size_t(model)];
    if (m.paint[0] + m.paint[1] + m.paint[2] > 0) { std::memcpy(i.tint, m.paint, 12); i.tint[3] = 1; }
    const bool far = card_[size_t(model)] && len(p - s.eye) > 60.0f;
    for (size_t n = 0; n < m.parts.size(); ++n) {
        const models::Part& a = m.parts[n];
        if (card_[size_t(model)] && (a.kind == models::Part::Card) != far) continue;
        i.part = int(n);
        // a parked car: a wheel and a caliper at every hub, those of the right side turned or mirrored
        const bool wheel = a.kind == models::Part::Wheel, hubs = wheel || a.kind == models::Part::Caliper;
        for (size_t k = 0; k < (hubs ? a.places.size() / 3 : 1); ++k) {
            const float* h = hubs ? &a.places[3 * k] : a.pivot;
            const bool right = hubs && h[0] < 0;
            const V3 at = p + turn(q, V3{h[0], h[1], h[2]} * scale);
            Q4 r = times(q, {a.turn[0], a.turn[1], a.turn[2], a.turn[3]});
            if (wheel && right) r = times(r, about({0, 1, 0}, 3.14159265f));
            i.mirror = right && !wheel;
            i.place[0] = at.x; i.place[1] = at.y; i.place[2] = at.z; i.turn[0] = r.x; i.turn[1] = r.y; i.turn[2] = r.z; i.turn[3] = r.w;
            items_.push_back(i);
        }
    }
}

void Wardrobe::dress(Scene& s) {
    items_.clear(); dressed_.clear();
    if (!l_ || !s.now) return;
    const std::vector<CarPose>* old = s.before && s.before->era == s.now->era && s.before->cars.size() == s.now->cars.size() && s.mix < 1 ? &s.before->cars : nullptr;
    for (size_t k = 0; k < s.now->cars.size(); ++k) {
        const CarPose& c = s.now->cars[k];
        const CarPose* o = old && (*old)[k].preset == c.preset ? &(*old)[k] : nullptr;
        const int model = c.preset >= 0 && c.preset < kCarLooks ? car_[c.preset] : -1;
        dressed_.push_back(model >= 0);
        if (model < 0) continue;
        const Pose body = between(o ? o->body : nullptr, c.body, s.mix);
        MeshItem i;
        i.model = model; i.size = 4.2f;
        std::memcpy(i.tint, kColours[c.colour % 7], 12); i.tint[3] = 1;
        if (c.preset >= 7) std::memcpy(i.tint, l_->models[size_t(model)].paint, 12);
        i.lamps[0] = 0.25f; i.lamps[1] = c.brake; i.lamps[2] = c.back; i.lamps[3] = 0;
        auto put = [&](int part, V3 p, Q4 q, bool mirror) {
            i.part = part; i.mirror = mirror;
            i.place[0] = p.x; i.place[1] = p.y; i.place[2] = p.z; i.turn[0] = q.x; i.turn[1] = q.y; i.turn[2] = q.z; i.turn[3] = q.w;
            items_.push_back(i);
        };
        const V3 up{0, c.lift, 0};
        const auto& parts = l_->models[size_t(model)].parts;
        for (size_t n = 0; n < parts.size(); ++n) {
            const models::Part& p = parts[n];
            const V3 pivot{p.pivot[0], p.pivot[1], p.pivot[2]};
            const Q4 rest{p.turn[0], p.turn[1], p.turn[2], p.turn[3]};
            using Kind = models::Part;
            if (p.kind == Kind::Wheel || p.kind == Kind::Caliper) for (int w = 0; w < c.wheels; ++w) {
                Pose hub = between(o ? o->wheel[w] : nullptr, c.wheel[w], s.mix);
                const bool right = c.right[w];
                {   // a hard landing lifts it more than the wing allows
                    const V3 top = turn(body.q, {0, 1, 0});
                    const float rest = p.places.size() >= size_t(3 * w + 2) ? p.places[size_t(3 * w + 1)] + c.lift : 1e9f, high = dot(hub.p - body.p, top) - rest, room = c.preset == 7 ? models::kPickupRoom : c.preset == 8 ? models::kLorryRoom : c.preset == 9 ? models::kBuggyRoom : models::kCoupeRoom;
                    if (high > room) hub.p = hub.p - top * (high - room);
                }
                if (p.kind == Kind::Wheel) put(int(n), hub.p, right ? times(hub.q, about({0, 1, 0}, 3.14159265f)) : hub.q, false);
                else put(int(n), hub.p, times(body.q, about({0, 1, 0}, c.steer[w])), right);
            }
            else if (p.kind == Kind::SteeringWheel) put(int(n), body.p + turn(body.q, pivot + up), times(times(body.q, rest), about({0, 0, 1}, -6 * c.steer[0])), false);
            else if (p.kind == Kind::GaugeSpeed || p.kind == Kind::GaugeRpm) {
                const float share = std::clamp(p.kind == Kind::GaugeSpeed ? c.kmh / models::kGaugeKmh : c.rpm / models::kGaugeRpm, 0.0f, 1.03f);
                put(int(n), body.p + turn(body.q, pivot + up), times(times(body.q, rest), about({0, 0, 1}, models::kGaugeSweep * share)), false);
            }
            else put(int(n), body.p + turn(body.q, pivot + up), times(body.q, rest), false);
        }
    }
    // everything that has a model, between its last two places
    const Frame* was = s.before && s.before->era == s.now->era && s.mix < 1 ? s.before : nullptr;
    if (was) {
        std::fill(lastOf_.begin(), lastOf_.end(), -1);
        for (size_t k = 0; k < was->items.size(); ++k) if (const Item& i = was->items[k]; i.model >= 0) { if (size_t(i.place()) >= lastOf_.size()) lastOf_.resize(size_t(i.place()) * 2 + 64, -1); lastOf_[size_t(i.place())] = int(k); }
    }
    for (const Item& i : s.now->items) {
        if (i.model < 0) continue;
        const int k = was && size_t(i.place()) < lastOf_.size() ? lastOf_[size_t(i.place())] : -1;
        const Item* o = k >= 0 && was->items[size_t(k)].shape == i.shape && was->items[size_t(k)].model == i.model ? &was->items[size_t(k)] : nullptr;
        const Pose p = between(o ? o->v : nullptr, i.v, s.mix);
        put(s, i.model, i.scale, p.p, p.q, i.kind == 0 ? i.v + 10 : nullptr);
    }
    if (decor_) for (const Decor& d : *decor_) {
        const float far = len(V3{d.place[0], d.place[1], d.place[2]} - s.eye);
        if (tall_[size_t(d.model)] * d.scale < 1 && far > 60) continue;   // grass
        put(s, d.model, d.scale, {d.place[0], d.place[1], d.place[2]}, about({0, 1, 0}, d.yaw));
    }
    s.meshes = &items_; s.dressed = &dressed_; s.modelItems = true;
}

}  // namespace app
