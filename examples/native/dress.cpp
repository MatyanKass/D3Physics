#include "dress.h"

#include <cstring>

#include "models.h"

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

void Wardrobe::make(const models::Library* l) {
    l_ = l;
    for (int& c : car_) c = -1;
    if (!l) return;
    auto find = [&](const char* n) { for (size_t i = 0; i < l->models.size(); ++i) if (l->models[i].name == n && !l->models[i].parts.empty()) return int(i); return -1; };
    car_[0] = car_[1] = car_[2] = car_[4] = find("coupe");
}

void Wardrobe::dress(Scene& s) {
    items_.clear(); dressed_.clear();
    if (!l_ || !s.now) return;
    const std::vector<CarPose>* old = s.before && s.before->era == s.now->era && s.before->cars.size() == s.now->cars.size() && s.mix < 1 ? &s.before->cars : nullptr;
    for (size_t k = 0; k < s.now->cars.size(); ++k) {
        const CarPose& c = s.now->cars[k];
        const CarPose* o = old && (*old)[k].preset == c.preset ? &(*old)[k] : nullptr;
        const int model = c.preset >= 0 && c.preset < 7 ? car_[c.preset] : -1;
        dressed_.push_back(model >= 0);
        if (model < 0) continue;
        const Pose body = between(o ? o->body : nullptr, c.body, s.mix);
        MeshItem i;
        i.model = model; i.size = 4.2f;
        std::memcpy(i.tint, kColours[c.colour % 7], 12); i.tint[3] = 1;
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
                const Pose hub = between(o ? o->wheel[w] : nullptr, c.wheel[w], s.mix);
                const bool right = c.right[w];
                if (p.kind == Kind::Wheel) put(int(n), hub.p, right ? times(hub.q, about({0, 1, 0}, 3.14159265f)) : hub.q, false);
                else put(int(n), hub.p, times(body.q, about({0, 1, 0}, c.steer[w])), right);
            }
            else if (p.kind == Kind::SteeringWheel) put(int(n), body.p + turn(body.q, pivot + up), times(times(body.q, rest), about({0, 0, 1}, -6 * c.steer[0])), false);
            else put(int(n), body.p + turn(body.q, pivot + up), times(body.q, rest), false);
        }
    }
    s.meshes = &items_; s.dressed = &dressed_;
}

}  // namespace app
