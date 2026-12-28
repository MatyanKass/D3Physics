// The textures of live fire on the card and the walk through its list of passes (phone/live_fire.h). Uses texture units 4 to 8 and
// leaves unit 0 alone. Included once, by render_gl.cpp.
#pragma once
#include "../phone/live_fire.h"

extern "C" void demo_live_space(const float* boxes);   // demo.cpp

namespace app {

class LiveGl {
public:
    d3fire::LiveFire fire;
    // look: as Scene::fireLook; false: nothing burns live
    template <class P> bool step(const d3fire::FrameData& f, int look, double now, V3 eye, P* programs, GLuint noise, GLuint empty) {
        d3fire::LiveLevel level = d3fire::liveLevel(look); if (getenv("LIVEONE")) level.boxes = 1;
        if (level.boxes == 0) { if (made_.boxes) drop(); return false; }
        if (std::memcmp(&level, &made_, sizeof level)) { drop(); made_ = level; }
        fire.step(f, level, now, eye.x, eye.y, eye.z);
        if (!fire.passes.empty()) {
            glDisable(GL_BLEND); glDisable(GL_SCISSOR_TEST); glDisable(GL_DEPTH_TEST); glDisable(GL_CULL_FACE); glDepthMask(GL_FALSE);
            glActiveTexture(GL_TEXTURE3); glBindTexture(GL_TEXTURE_3D, noise);
            glBindVertexArray(empty);
            for (const d3fire::LivePass& q : fire.passes) {
                const int box = int(q.box);
                if (!tex_[box][0]) make(box);
                const P& p = programs[int(q.prog)];
                glBindFramebuffer(GL_FRAMEBUFFER, q.dst2 >= 0 ? pair_[box][int(q.dst) == d3fire::S0 ? 0 : 1] : fb_[box][int(q.dst)]); glViewport(0, 0, int(q.w), int(q.h));
                glUseProgram(p.id);
                const char* names[4] = {"uT0", "uT1", "uT2", "uT3"};
                for (int k = 0; k < 4; ++k) if (q.tex[k] >= 0) { glActiveTexture(GLenum(GL_TEXTURE4 + k)); glBindTexture(GL_TEXTURE_2D, tex_[box][int(q.tex[k])]); glUniform1i(p[names[k]], 4 + k); }
                glUniform1i(p["uNoise"], 3); glUniform4fv(p["uP[0]"], 9, q.p);
                if (q.list > 0) glUniform4fv(p["uList[0]"], 92, fire.list[box]);
                glDrawArrays(GL_TRIANGLES, 0, 3);
            }
            for (int k = 0; k < 4; ++k) { glActiveTexture(GLenum(GL_TEXTURE4 + k)); glBindTexture(GL_TEXTURE_2D, 0); }
            glActiveTexture(GL_TEXTURE0); glDepthMask(GL_TRUE); glBindFramebuffer(GL_FRAMEBUFFER, 0);
        }
        fire.look(f, now, eye.x, eye.y, eye.z);
        return !fire.views.empty();
    }
    // For tests: smallest, largest and mean of each part of a field, and how many are not numbers.
    void measure(int box, int t, float* out) {
        int s[2]; d3fire::LiveFire::size(made_, t, s); std::vector<float> a(size_t(s[0] * s[1] * 4));
        glBindFramebuffer(GL_FRAMEBUFFER, fb_[box][t]); glReadPixels(0, 0, s[0], s[1], GL_RGBA, GL_FLOAT, a.data()); glBindFramebuffer(GL_FRAMEBUFFER, 0);
        if (getenv("LIVEROWS") && t < 2) { std::vector<float> hi(size_t(made_.n[1]), 0.0f); for (int y = 0; y < s[1]; ++y) for (int x = 0; x < s[0]; ++x) { const float v = std::fabs(a[size_t((y * s[0] + x) * 4 + 1)]); float& h = hi[size_t(y % made_.n[1])]; if (v > h) h = v; } std::fprintf(stderr, "rows:"); for (size_t y = 0; y < hi.size(); y += 5) std::fprintf(stderr, " %.0f", double(hi[y])); std::fprintf(stderr, "\n"); }
        for (int k = 0; k < 4; ++k) { float lo = 1e30f, hi = -1e30f, bad = 0; double sum = 0; for (size_t i = size_t(k); i < a.size(); i += 4) { if (!std::isfinite(a[i])) { ++bad; continue; } lo = std::min(lo, a[i]); hi = std::max(hi, a[i]); sum += double(a[i]); } out[k * 4] = lo; out[k * 4 + 1] = hi; out[k * 4 + 2] = float(sum / double(a.size() / 4)); out[k * 4 + 3] = bad; }
    }
    GLuint texture(const d3fire::LiveView& v, bool shade) const { return tex_[int(v.box)][int(shade ? v.shade : v.field)]; }
    void drop() { for (int b = 0; b < d3fire::LiveFire::kBoxes; ++b) if (tex_[b][0]) { glDeleteTextures(d3fire::kLiveTex, tex_[b]); glDeleteFramebuffers(d3fire::kLiveTex, fb_[b]); glDeleteFramebuffers(2, pair_[b]); } forget(); }
    void forget() { std::memset(tex_, 0, sizeof tex_); fire.reset(); made_ = d3fire::LiveLevel{}; }
private:
    void make(int b) {
        glActiveTexture(GL_TEXTURE4);
        glGenTextures(d3fire::kLiveTex, tex_[b]); glGenFramebuffers(d3fire::kLiveTex, fb_[b]); glGenFramebuffers(2, pair_[b]);
        auto to = [](GLuint fb, GLuint a, GLuint c) {
            glBindFramebuffer(GL_FRAMEBUFFER, fb); glFramebufferTexture2D(GL_FRAMEBUFFER, GL_COLOR_ATTACHMENT0, GL_TEXTURE_2D, a, 0);
            if (c) glFramebufferTexture2D(GL_FRAMEBUFFER, GLenum(GL_COLOR_ATTACHMENT0 + 1), GL_TEXTURE_2D, c, 0);
            const GLenum out[2] = {GL_COLOR_ATTACHMENT0, GLenum(GL_COLOR_ATTACHMENT0 + 1)}; glDrawBuffers(c ? 2 : 1, out);
            glDisable(GL_SCISSOR_TEST); glClearColor(0, 0, 0, 0); glClear(GL_COLOR_BUFFER_BIT);
        };
        for (int i = 0; i < d3fire::kLiveTex; ++i) {
            int s[2]; d3fire::LiveFire::size(made_, i, s); glBindTexture(GL_TEXTURE_2D, tex_[b][i]);
            glTexImage2D(GL_TEXTURE_2D, 0, GLint(GL_RGBA16F), s[0], s[1], 0, GL_RGBA, GL_HALF_FLOAT, nullptr);
            for (GLenum k : {GLenum(GL_TEXTURE_MIN_FILTER), GLenum(GL_TEXTURE_MAG_FILTER)}) glTexParameteri(GL_TEXTURE_2D, k, GL_LINEAR);
            for (GLenum k : {GLenum(GL_TEXTURE_WRAP_S), GLenum(GL_TEXTURE_WRAP_T)}) glTexParameteri(GL_TEXTURE_2D, k, GL_CLAMP_TO_EDGE);
            to(fb_[b][i], tex_[b][i], 0);
        }
        to(pair_[b][0], tex_[b][d3fire::S0], tex_[b][d3fire::Grow]); to(pair_[b][1], tex_[b][d3fire::S2], tex_[b][d3fire::Grow]);
    }
    GLuint tex_[d3fire::LiveFire::kBoxes][d3fire::kLiveTex] = {}, fb_[d3fire::LiveFire::kBoxes][d3fire::kLiveTex] = {}, pair_[d3fire::LiveFire::kBoxes][2] = {};
    d3fire::LiveLevel made_{};
};

}  // namespace app
