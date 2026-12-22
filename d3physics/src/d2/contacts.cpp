// D3 Physics 2D: from boxes that overlap to contacts that last.
#include <algorithm>
#include <cmath>

#include "world_impl.h"

namespace d3::phys::d2 {

// ---------------------------------------------------------------- pair set

int32_t* PairSet::find(uint64_t key) {
    if (slots_.empty()) return nullptr;
    for (size_t i = home(key);; i = (i + 1) & (slots_.size() - 1)) {
        if (!slots_[i].used) return nullptr;
        if (slots_[i].key == key) return &slots_[i].value;
    }
}
void PairSet::insert(uint64_t key, int32_t value) {
    if (size_t(count_ + 1) * 2 > slots_.size()) {
        std::vector<Slot> old = std::move(slots_);
        slots_.assign(old.empty() ? 64 : old.size() * 2, Slot{0, 0, 0});
        for (const Slot& s : old) {
            if (!s.used) continue;
            size_t i = home(s.key);
            while (slots_[i].used) i = (i + 1) & (slots_.size() - 1);
            slots_[i] = s;
        }
    }
    size_t i = home(key);
    while (slots_[i].used) i = (i + 1) & (slots_.size() - 1);
    slots_[i] = {key, value, 1};
    ++count_;
}
void PairSet::erase(uint64_t key) {
    if (slots_.empty()) return;
    const size_t mask = slots_.size() - 1;
    size_t i = home(key);
    while (slots_[i].used && slots_[i].key != key) i = (i + 1) & mask;
    if (!slots_[i].used) return;
    --count_;
    for (size_t j = i;;) {  // close the gap so that later searches do not stop early
        j = (j + 1) & mask;
        if (!slots_[j].used) break;
        const size_t h = home(slots_[j].key);
        if (i <= j ? (h > i && h <= j) : (h > i || h <= j)) continue;
        slots_[i] = slots_[j];
        i = j;
    }
    slots_[i].used = 0;
}

// ---------------------------------------------------------------- pairs

namespace {
void link(std::vector<Contact>& contacts, Body& b, int contact, int side) {
    Contact& c = contacts[size_t(contact)];
    const int32_t head = b.contacts, me = contact * 2 + side;
    (side ? c.nextB : c.nextA) = head;
    (side ? c.prevB : c.prevA) = -1;
    if (head >= 0) { Contact& h = contacts[size_t(head >> 1)]; ((head & 1) ? h.prevB : h.prevA) = me; }
    b.contacts = me;
}
void unlink(std::vector<Contact>& contacts, Body& b, int contact, int side) {
    Contact& c = contacts[size_t(contact)];
    const int32_t next = side ? c.nextB : c.nextA, prev = side ? c.prevB : c.prevA;
    if (next >= 0) { Contact& n = contacts[size_t(next >> 1)]; ((next & 1) ? n.prevB : n.prevA) = prev; }
    if (prev >= 0) { Contact& p = contacts[size_t(prev >> 1)]; ((prev & 1) ? p.nextB : p.nextA) = next; }
    else b.contacts = next;
}
}  // namespace

void World::Data::queueShape(int shape) {
    Shape& s = shapes[size_t(shape)];
    if (s.queued) return;
    s.queued = true;
    seekers.push_back(shape);
}

bool World::Data::shouldCollide(int i, int j) const {
    const Shape& a = shapes[size_t(i)];
    const Shape& b = shapes[size_t(j)];
    if (a.body == b.body || a.body < 0 || b.body < 0) return false;
    const Body& A = bodies[size_t(a.body)];
    const Body& B = bodies[size_t(b.body)];
    if (A.type != BodyType::Dynamic && B.type != BodyType::Dynamic) return false;
    if (a.def.group != 0 && a.def.group == b.def.group) { if (a.def.group < 0) return false; }
    else if (!(a.def.category & b.def.mask) || !(b.def.category & a.def.mask)) return false;
    // joined bodies ignore each other unless the joint says otherwise
    const Body& few = A.joints < 0 ? A : B;
    const int other = &few == &A ? b.body : a.body;
    for (int32_t e = few.joints; e >= 0;) {
        const Joint& jt = joints[size_t(e >> 1)];
        if (((e & 1) ? jt.a : jt.b) == other && !jt.def.collideConnected) return false;
        e = (e & 1) ? jt.nextB : jt.nextA;
    }
    return true;
}

void World::Data::updatePairs() {
    if (seekers.empty()) return;
    const int n = int(seekers.size());
    constexpr int kGrain = 64;
    const int count = (n + kGrain - 1) / kGrain;
    Chunk* out = room(count);
    runner().chunks(n, kGrain, [&](int chunk, int begin, int end, int) {
        std::vector<uint64_t>& found = out[chunk].pairs;
        found.clear();
        for (int k = begin; k < end; ++k) {
            const int me = seekers[size_t(k)];
            const Shape& s = shapes[size_t(me)];
            if (s.body < 0) continue;
            auto visit = [&](int32_t other) {
                const Shape& o = shapes[size_t(other)];
                if (o.body == s.body || (o.queued && other < me)) return;  // it will find us
                const uint64_t key = pairKey(me, other);
                if (!pairs.find(key) && shouldCollide(me, other)) found.push_back(key);
            };
            moving.query(s.fat, visit);
            if (bodies[size_t(s.body)].awake >= 0) still.query(s.fat, visit);
        }
    });
    newPairs.clear();
    for (int c = 0; c < count; ++c) newPairs.insert(newPairs.end(), out[c].pairs.begin(), out[c].pairs.end());
    for (int32_t s : seekers) shapes[size_t(s)].queued = false;
    seekers.clear();
    std::sort(newPairs.begin(), newPairs.end());
    newPairs.erase(std::unique(newPairs.begin(), newPairs.end()), newPairs.end());

    for (uint64_t key : newPairs) {
        const int a = int(key >> 32), b = int(key & 0xFFFFFFFFu);
        const Shape& sa = shapes[size_t(a)];
        const Shape& sb = shapes[size_t(b)];
        int ci;
        if (!freeContacts.empty()) { ci = freeContacts.back(); freeContacts.pop_back(); }
        else { ci = int(contacts.size()); contacts.push_back({}); }
        Contact& c = contacts[size_t(ci)];
        c = Contact{};
        c.shapeA = a; c.shapeB = b; c.bodyA = sa.body; c.bodyB = sb.body;
        c.friction = std::sqrt(sa.def.friction * sb.def.friction);
        c.restitution = maxf(sa.def.restitution, sb.def.restitution);
        c.belt = sa.def.surfaceSpeed + sb.def.surfaceSpeed;
        auto lever = [&](const Shape& s) { return s.def.rollingResistance > 0 ? s.def.rollingResistance * (s.count ? bodies[size_t(s.body)].inner : s.radius) : 0.0f; };
        c.rolling = maxf(lever(sa), lever(sb));
        if (sa.sensor || sb.sensor) c.flags |= kSensor;
        link(contacts, bodies[size_t(c.bodyA)], ci, 0);
        link(contacts, bodies[size_t(c.bodyB)], ci, 1);
        pairs.insert(key, ci);
        listContact(ci);
    }
}

void World::Data::listContact(int ci) {
    Contact& c = contacts[size_t(ci)];
    if (c.flags & kListed) return;
    c.flags |= kListed;
    incoming.push_back({pairKey(c.shapeA, c.shapeB), ci, c.bodyA, c.bodyB, 0, 0, 0});  // 0: no body has this stamp
}

void World::Data::destroyContact(int ci, bool wake) {
    Contact& c = contacts[size_t(ci)];
    if (c.flags & kPressed) {
        --touching;
        (inStep ? ends : laterEnds).push_back({c.shapeA, c.shapeB, (c.flags & kSensor) != 0});
    }
    if (wake && (c.flags & kTouching) && !(c.flags & kSensor)) {
        const int a = c.bodyA, b = c.bodyB;
        wakeBody(a);
        wakeBody(b);
    }
    Contact& d = contacts[size_t(ci)];
    unlink(contacts, bodies[size_t(d.bodyA)], ci, 0);
    unlink(contacts, bodies[size_t(d.bodyB)], ci, 1);
    pairs.erase(pairKey(d.shapeA, d.shapeB));
    const bool listed = (d.flags & kListed) != 0;
    d = Contact{};
    if (listed) { deadContacts.push_back(ci); untidyContacts = true; }
    else freeContacts.push_back(ci);
}

// ---------------------------------------------------------------- the narrow phase

void World::Data::updateContact(Contact& c) {
    c.flags &= ~uint32_t(kFull);
    const Body& A = bodies[size_t(c.bodyA)];
    const Body& B = bodies[size_t(c.bodyB)];
    const float ahead = A.lookAhead + B.lookAhead;

    // Seen from the larger body, how far did the smaller one move since the last full collision?
    const bool smallB = B.outer < A.outer;
    const Body& S = smallB ? B : A;
    const Body& L = smallB ? A : B;
    const Vec2 p = invRotate(L.q, S.c - L.c);
    const Rot q = mulT(L.q, S.q);
    if ((c.flags & kKnown) && ahead == 0) {
        const Vec2 dp = p - c.relP;
        const float dc = q.c - c.relQ.c, ds = q.s - c.relQ.s;
        const float way = length(dp) + std::sqrt(dc * dc + ds * ds) * S.outer;
        if (way < c.slack) {  // as good as unmoved: the old points still hold
            const float rc = A.q.c - c.restQ.c, rs = A.q.s - c.restQ.s;
            if (c.count && rc * rc + rs * rs > kRestTurn * kRestTurn * 0.25f) {  // both turned together: a new rest pose
                c.restQ = A.q; c.restD = B.c - A.c;
                c.relP = p; c.relQ = q; c.slack -= way;
            }
            return;
        }
    }
    const Shape& sa = shapes[size_t(c.shapeA)];
    const Shape& sb = shapes[size_t(c.shapeB)];
    if (!overlap(sa.fat, sb.fat)) { c.flags |= kGone; return; }
    c.relP = p;
    c.relQ = q;
    c.restQ = A.q;
    c.restD = B.c - A.c;
    c.flags |= kKnown | kFull;

    const float same = minf(0.2f * params->linearSlop, 0.02f * maxf(S.inner, 0.005f));
    const float margin = (c.flags & kSensor) ? 0.0f : params->speculativeDistance + ahead;
    LocalManifold m;
    const Rot rel = mulT(A.q, B.q);
    const Vec2 toB = invRotate(A.q, c.restD);
    collide(sa, sb, toB, rel, margin, params->linearSlop, c.cache, m);
    if (m.count == 0) {
        c.count = 0;
        c.flags &= ~uint32_t(kTouching);
        c.slack = maxf(same, 0.95f * (m.gap - margin));  // far enough apart to skip the test for a while
        return;
    }
    ManifoldPoint now[2];
    for (int i = 0; i < m.count; ++i) now[i] = {m.p[i], invRotate(rel, m.p[i] + m.n * m.s[i] - toB), 0, m.id[i]};
    const bool had = (c.flags & kTouching) && dot(c.n, m.n) > 0.9f;
    if (had) {  // the same features keep their impulses, new ones take over from the nearest
        bool used[2] = {}, got[2] = {};
        for (int i = 0; i < m.count; ++i)
            for (int k = 0; k < c.count; ++k)
                if (!used[k] && c.p[k].id == now[i].id) { now[i].j = c.p[k].j; used[k] = got[i] = true; break; }
        const float near = 0.25f * maxf(S.inner, 0.04f);
        for (int i = 0; i < m.count; ++i) {
            if (got[i]) continue;
            float r = near * near;
            int at = -1;
            for (int k = 0; k < c.count; ++k) {
                const float l = lengthSq(c.p[k].pA - now[i].pA);
                if (!used[k] && l < r) { r = l; at = k; }
            }
            if (at >= 0) { now[i].j = c.p[at].j; used[at] = true; }
        }
    } else c.jt = c.jr = 0;
    c.n = m.n;
    c.count = m.count;
    c.p[0] = now[0];
    c.p[1] = now[1];
    c.slack = same;
    c.flags |= kTouching;
}

void World::Data::collideAll() {
    const int n = int(awakeContacts.size());
    constexpr int kGrain = 128;
    const int count = (n + kGrain - 1) / kGrain;
    Chunk* out = room(count);
    // Each piece of the list notes what is out of the ordinary, so that nobody has to look at all
    // contacts once more on one thread.
    runner().chunks(n, kGrain, [&](int chunk, int b, int e, int) {
        Chunk& o = out[chunk];
        o.live.clear();
        o.b.clear();  // to be woken
        o.full = o.gone = 0;
        for (int i = b; i < e; ++i) {
            Listed& l = awakeContacts[size_t(i)];
            const int ci = l.contact;
            const uint32_t sa = stamp[size_t(l.bodyA)], sb = stamp[size_t(l.bodyB)];
            if (l.stampA == sa && l.stampB == sb) { if (l.live) o.live.push_back({ci, l.bodyA, l.bodyB, l.live}); continue; }
            l.stampA = sa;
            l.stampB = sb;
            Contact& c = contacts[size_t(ci)];
            updateContact(c);
            l.live = liveCode(c);
            if (c.flags & kGone) { ++o.gone; continue; }
            o.full += (c.flags & kFull) != 0;
            if (l.live) o.live.push_back({ci, l.bodyA, l.bodyB, l.live});
            if (!(c.flags & kTouching) || (c.flags & kSensor)) continue;
            const Body& A = bodies[size_t(c.bodyA)];
            const Body& B = bodies[size_t(c.bodyB)];
            if (A.type == BodyType::Dynamic && A.awake < 0) o.b.push_back(c.bodyA);
            if (B.type == BodyType::Dynamic && B.awake < 0) o.b.push_back(c.bodyB);
        }
    });
    live.clear();
    list.clear();
    for (int k = 0; k < count; ++k) {
        const Chunk& o = out[k];
        stats.fullCollisions += o.full;
        live.insert(live.end(), o.live.begin(), o.live.end());
        list.insert(list.end(), o.b.begin(), o.b.end());
        if (o.gone)
            for (int i = k * kGrain; i < std::min(n, (k + 1) * kGrain); ++i)
                if (contacts[size_t(awakeContacts[size_t(i)].contact)].flags & kGone) destroyContact(awakeContacts[size_t(i)].contact, false);
    }
    for (int32_t b : list) wakeBody(b);
    if (untidyBodies || untidyContacts || !incoming.empty()) {
        const bool woke = !incoming.empty();
        tidy();
        if (woke) {
            live.clear();
            for (Listed& l : awakeContacts) if ((l.live = liveCode(contacts[size_t(l.contact)]))) live.push_back({l.contact, l.bodyA, l.bodyB, l.live});
        }
    }
}

void World::Data::contactEvents() {
    const int n = int(live.size());
    constexpr int kGrain = 256;
    const int count = (n + kGrain - 1) / kGrain;
    Chunk* out = room(count);
    runner().chunks(n, kGrain, [&](int chunk, int b, int e, int) {
        Chunk& o = out[chunk];
        o.events.clear();
        o.a.clear();
        for (int i = b; i < e; ++i) {
            const int ci = live[size_t(i)].contact;
            if (i + 6 < e) { const Live& l = live[size_t(i) + 6]; prefetch(&contacts[size_t(l.contact)]); prefetch(&bodies[size_t(l.bodyA)]); prefetch(&bodies[size_t(l.bodyB)]); }
            Contact& c = contacts[size_t(ci)];
            const bool touches = c.flags & kTouching;
            const bool pressed = touches && ((c.flags & kSensor) || c.total > 0);
            const bool was = c.flags & kPressed;
            if (pressed != was) { c.flags ^= kPressed; o.a.push_back(ci); }
            if (!pressed) { c.total = c.approach = 0; continue; }
            const Body& A = bodies[size_t(c.bodyA)];
            const Body& B = bodies[size_t(c.bodyB)];
            ContactEvent v;
            v.shapeA = c.shapeA; v.shapeB = c.shapeB; v.bodyA = c.bodyA; v.bodyB = c.bodyB;
            v.normal = rotate(A.q, c.n);
            const Vec2 pA = c.count == 2 ? (c.p[0].pA + c.p[1].pA) * 0.5f : c.p[0].pA;
            const Vec2 pB = c.count == 2 ? (c.p[0].pB + c.p[1].pB) * 0.5f : c.p[0].pB;
            const Vec2 rA = rotate(A.q, pA), rB = rotate(B.q, pB);
            v.point = ((A.c + rA) + (B.c + rB)) * 0.5f;
            const Vec2 dv = (B.v + cross(B.w, rB)) - (A.v + cross(A.w, rA));
            v.tangentSpeed = std::fabs(cross(v.normal, dv));
            v.sensor = (c.flags & kSensor) != 0;
            v.approachSpeed = v.sensor ? 0.0f : c.approach;
            v.normalImpulse = c.total;
            v.began = !was;
            o.events.push_back(v);
        }
    });
    events.clear();
    hits.clear();
    for (int k = 0; k < count; ++k) {
        const Chunk& o = out[k];
        events.insert(events.end(), o.events.begin(), o.events.end());
        for (int32_t ci : o.a) {
            const Contact& c = contacts[size_t(ci)];
            if (c.flags & kPressed) ++touching;
            else { --touching; ends.push_back({c.shapeA, c.shapeB, (c.flags & kSensor) != 0}); }
        }
    }
    for (const ContactEvent& v : events)
        if (v.began && !v.sensor && v.approachSpeed > params->hitSpeed) hits.push_back({v.shapeA, v.shapeB, v.bodyA, v.bodyB, v.point, v.normal, v.approachSpeed, v.normalImpulse});
}

}  // namespace d3::phys::d2
