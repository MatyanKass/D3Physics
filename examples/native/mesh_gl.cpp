#include "mesh_gl.h"

#include <algorithm>
#include <cmath>
#include <tuple>

#include "models.h"
#include "sim.h"

namespace app {

using namespace models;
namespace { constexpr int kFloats = 16; const void* at(size_t bytes) { return reinterpret_cast<const void*>(bytes); } }

struct MeshPass::Paint { bool wanted = false; std::atomic<bool> done{false}; Texture t; };

MeshPass::MeshPass() = default;
MeshPass::~MeshPass() { stop_ = true; for (std::thread& t : painters_) t.join(); }

void MeshPass::upload(size_t k, bool real) {
    const uint8_t plain[] = {128, 128, 128, 255};
    const Texture* t = real && !paints_[k]->t.bytes.empty() ? &paints_[k]->t : nullptr;
    const uint8_t* b = t ? t->bytes.data() : plain;
    int w = t ? t->width : 1, h = t ? t->height : 1;
    const int n = t ? t->mips : 1;
    glBindTexture(GL_TEXTURE_2D, tex_[k]);
    for (int i = 0; i < n; ++i) { glTexImage2D(GL_TEXTURE_2D, i, GL_RGBA8, w, h, 0, GL_RGBA, GL_UNSIGNED_BYTE, b); b += size_t(w) * size_t(h) * 4; w = std::max(1, w / 2); h = std::max(1, h / 2); }
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAX_LEVEL, n - 1);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, n > 1 ? GL_LINEAR_MIPMAP_LINEAR : GL_LINEAR); glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_LINEAR);
    glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_S, GL_REPEAT); glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_T, GL_REPEAT);
    if (finer_) glTexParameterf(GL_TEXTURE_2D, 0x84FE, 4);
    up_[k] = real;
}

void MeshPass::make(const Library& l, bool finer, bool atOnce) {
    l_ = &l; finer_ = finer;
    glGenBuffers(1, &ib_);
    std::vector<bool> used(size_t(TextureId::Count), false);
    used[0] = true;
    for (const Model& m : l.models) {
        Shape s;
        glGenBuffers(1, &s.vb); glGenBuffers(1, &s.ib);
        glBindVertexArray(0);
        glBindBuffer(GL_ARRAY_BUFFER, s.vb); glBufferData(GL_ARRAY_BUFFER, GLsizeiptr(m.vertices.size() * sizeof(Vertex)), m.vertices.data(), GL_STATIC_DRAW);
        glBindBuffer(GL_ELEMENT_ARRAY_BUFFER, s.ib); glBufferData(GL_ELEMENT_ARRAY_BUFFER, GLsizeiptr(m.indices.size() * 2), m.indices.data(), GL_STATIC_DRAW);
        for (const Part& p : m.parts) {
            s.parts.emplace_back();
            for (const Lod& d : p.lods) {
                Piece q;
                glGenVertexArrays(1, &q.vao); glBindVertexArray(q.vao);
                glBindBuffer(GL_ARRAY_BUFFER, s.vb); glBindBuffer(GL_ELEMENT_ARRAY_BUFFER, s.ib);
                const size_t from = size_t(d.firstVertex) * sizeof(Vertex);
                glVertexAttribPointer(0, 4, GL_SHORT, GL_TRUE, sizeof(Vertex), at(from)); glVertexAttribPointer(1, 4, GL_BYTE, GL_TRUE, sizeof(Vertex), at(from + 8));
                glVertexAttribPointer(2, 2, GL_SHORT, GL_TRUE, sizeof(Vertex), at(from + 12));
                for (GLuint a = 0; a < 7; ++a) { glEnableVertexAttribArray(a); if (a > 2) glVertexAttribDivisor(a, 1); }
                s.parts.back().push_back(q);
                for (const Range& r : d.ranges) used[size_t(material(r.material).texture)] = true;
            }
        }
        shapes_.push_back(std::move(s));
    }
    glBindVertexArray(0);
    tex_.assign(used.size(), 0); up_.assign(used.size(), 0);
    if (paints_.empty()) {
        for (size_t k = 0; k < used.size(); ++k) { paints_.push_back(std::make_unique<Paint>()); paints_[k]->wanted = used[k] && k; }
        for (const Texture& t : l.textures) if (used[size_t(t.id)]) { paints_[size_t(t.id)]->t = t; paints_[size_t(t.id)]->done = true; }
        const int threads = std::clamp(int(std::thread::hardware_concurrency()) - 1, 1, 4);
        for (int i = 0; i < threads; ++i) painters_.emplace_back([this] {
            for (int k; !stop_ && (k = next_++) < int(paints_.size());) {
                Paint& p = *paints_[size_t(k)];
                if (p.wanted && !p.done) { p.t = texture(TextureId(k)); p.done.store(true, std::memory_order_release); }
            }
        });
    }
    if (atOnce) { for (std::thread& t : painters_) t.join(); painters_.clear(); }
    glActiveTexture(GL_TEXTURE0);
    for (size_t k = 0; k < used.size(); ++k) if (used[k]) { glGenTextures(1, &tex_[k]); upload(k, paints_[k]->done.load(std::memory_order_acquire)); }
}

float MeshPass::loaded() const {
    int all = 0, up = 0;
    for (size_t k = 0; k < paints_.size() && k < up_.size(); ++k) if (paints_[k]->wanted) { ++all; up += up_[k]; }
    return all ? float(up) / float(all) : 1.0f;
}

void MeshPass::drop(bool gone) {
    if (!gone) {
        for (Shape& s : shapes_) { glDeleteBuffers(1, &s.vb); glDeleteBuffers(1, &s.ib); for (auto& p : s.parts) for (Piece& q : p) glDeleteVertexArrays(1, &q.vao); }
        for (GLuint t : tex_) if (t) glDeleteTextures(1, &t);
        if (ib_) glDeleteBuffers(1, &ib_);
    }
    shapes_.clear(); tex_.clear(); groups_.clear(); ib_ = 0;
}

void MeshPass::sort(const std::vector<MeshItem>& items, const Lens& lens, int coarser) {
    keys_.clear(); groups_.clear(); inst_.clear(); triangles_ = 0;
    if (!l_) return;
    int up = 0;
    for (size_t k = 0; k < tex_.size() && up < 3; ++k) if (tex_[k] && !up_[k] && paints_[k]->done.load(std::memory_order_acquire)) { glActiveTexture(GL_TEXTURE0); upload(k, true); ++up; }
    for (const MeshItem& i : items) {
        const Part& p = l_->models[size_t(i.model)].parts[size_t(i.part)];
        const V3 a{p.lo[0], p.lo[1], p.lo[2]}, b{p.hi[0], p.hi[1], p.hi[2]}, m = (a + b) * 0.5f;
        const float r = len(b - a) / 2 * i.scale;
        const V3 c = V3{i.place[0], i.place[1], i.place[2]} + turn({i.turn[0], i.turn[1], i.turn[2], i.turn[3]}, V3{m.x * (i.mirror ? -1.0f : 1.0f), m.y, m.z} * i.scale);
        const bool seen = lens.sees(&c.x, r);
        if (!seen && !lens.lit(&c.x, r)) continue;
        const float high = i.size * lens.pixels / std::max(0.1f, len(c - lens.eye));   // px of the whole thing
        if (p.kind == Part::Card && high < 4) continue;
        int lod = p.kind == Part::Card ? 0 : std::min(2, (high > 250 ? 0 : high > 60 ? 1 : 2) + coarser);
        const bool inside = p.kind == Part::Cabin || p.kind == Part::SteeringWheel || p.kind == Part::GaugeSpeed || p.kind == Part::GaugeRpm;
        if (inside && len(c - lens.eye) < 2.5f) lod = std::min(lod, int(p.lods.size()) - 1);   // the driver sees them on a weak phone too
        else if (p.kind == Part::Cabin && lod > 0) continue;   // behind dark panes
        if (lod >= int(p.lods.size())) continue;   // too small to be seen, like the brakes of a distant car
        keys_.push_back({i.model, i.part, lod, i.mirror, seen, &i});
    }
    std::sort(keys_.begin(), keys_.end(), [](const Key& a, const Key& b) { return std::tie(a.model, a.part, a.lod, a.mirror, a.seen, a.item) < std::tie(b.model, b.part, b.lod, b.mirror, b.seen, b.item); });
    for (const Key& k : keys_) {
        const MeshItem& i = *k.item;
        if (groups_.empty() || groups_.back().model != k.model || groups_.back().part != k.part || groups_.back().lod != k.lod || groups_.back().mirror != k.mirror || groups_.back().seen != k.seen)
            groups_.push_back({k.model, k.part, k.lod, int(inst_.size() / kFloats), 0, k.mirror, k.seen, k.item->lamps[0] > 0});
        ++groups_.back().count;
        inst_.insert(inst_.end(), i.place, i.place + 3); inst_.push_back(i.mirror ? -i.scale : i.scale);
        inst_.insert(inst_.end(), i.turn, i.turn + 4); inst_.insert(inst_.end(), i.tint, i.tint + 4); inst_.insert(inst_.end(), i.lamps, i.lamps + 4);
        if (k.seen) triangles_ += int(l_->models[size_t(k.model)].parts[size_t(k.part)].lods[size_t(k.lod)].triangles());
    }
    glBindBuffer(GL_ARRAY_BUFFER, ib_);
    glBufferData(GL_ARRAY_BUFFER, GLsizeiptr(inst_.size() * 4), inst_.data(), GL_STREAM_DRAW);
}
void MeshPass::attributes(size_t first) const {
    for (GLuint k = 0; k < 4; ++k) glVertexAttribPointer(3 + k, 4, GL_FLOAT, GL_FALSE, kFloats * 4, at(first * kFloats * 4 + k * 16));
}

void MeshPass::draw(Pass pass, const Uniform& u) {
    const bool shadow = pass == ShadowOnly || pass == ShadowHoles;
    glUniform1i(u("uTex"), 1);
    glActiveTexture(GL_TEXTURE1);
    glBindBuffer(GL_ARRAY_BUFFER, ib_);
    const GLint base = u("uBase"), surf = u("uSurf"), glow = u("uGlow"), kind = u("uKind"), unpack = u("uUnpack"), car = u("uWetCar");
    for (const Group& g : groups_) {
        if (!shadow && !g.seen) continue;
        const Part& p = l_->models[size_t(g.model)].parts[size_t(g.part)];
        const Lod& d = p.lods[size_t(g.lod)];
        bool ready = false;
        for (const Range& r : d.ranges) {
            const Material& m = material(r.material);
            const bool clear = m.alpha < 1;
            if (shadow ? clear || m.cutout != (pass == ShadowHoles) : clear != (pass == Clear)) continue;
            if (!ready) {
                ready = true;
                glBindVertexArray(shapes_[size_t(g.model)].parts[size_t(g.part)][size_t(g.lod)].vao);
                attributes(size_t(g.first));
                glUniform4f(unpack, p.centre[0], p.centre[1], p.centre[2], p.scale);
                glFrontFace(g.mirror ? GL_CW : GL_CCW);
            }
            if (!shadow) {
                glUniform4f(base, m.colour[0], m.colour[1], m.colour[2], m.alpha); glUniform4f(surf, m.roughness, m.metal, m.coat, m.detail);
                glUniform4f(glow, m.emission[0], m.emission[1], m.emission[2], float(m.lamp)); glUniform2f(kind, m.tint ? 1.0f : 0.0f, !m.cutout ? 0.0f : p.kind == Part::Card ? 2.0f : 1.0f);
                glUniform1f(car, g.car ? 1.0f : 0.0f);
            }
            if (pass != ShadowOnly) glBindTexture(GL_TEXTURE_2D, tex_[size_t(m.texture)]);
            if (m.twoSided) glDisable(GL_CULL_FACE);
            glDrawElementsInstanced(GL_TRIANGLES, GLsizei(r.count), GL_UNSIGNED_SHORT, at(size_t(r.first) * 2), g.count);
            if (m.twoSided) glEnable(GL_CULL_FACE);
        }
    }
    glFrontFace(GL_CCW);
    glActiveTexture(GL_TEXTURE0);
}

}  // namespace app
