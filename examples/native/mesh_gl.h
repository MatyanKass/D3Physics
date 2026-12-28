// Finished models (models/models.h) on the card: one buffer per model, instances sorted by part and level of detail.
#pragma once
#include <atomic>
#include <functional>
#include <memory>
#include <thread>
#include <vector>

#include "gl.h"
#include "render.h"

namespace app {

class MeshPass {
public:
    struct Lens { V3 eye; float pixels = 1; std::function<bool(const float*, float)> sees, lit; };   // pixels: height of a thing of 1 m, 1 m away
    MeshPass(); ~MeshPass();
    using Uniform = std::function<GLint(const char*)>;
    enum Pass { Solid, Clear, ShadowOnly, ShadowHoles };

    // finer: the card can filter along slanted views. Textures take a second to work out: other threads do it, plain
    // grey stands in, and sort() puts up a few a frame. atOnce: wait for them (pictures, tests).
    void make(const models::Library& l, bool finer, bool atOnce);
    void drop(bool contextGone);
    void sort(const std::vector<MeshItem>& items, const Lens& lens, int coarser);
    void draw(Pass pass, const Uniform& at);           // the program is in use; textures on unit 1
    bool any() const { return !groups_.empty(); }
    float loaded() const;                              // 0..1, share of the textures that are up
    int triangles() const { return triangles_; }       // of the last sort(), without the shadow

private:
    struct Piece { GLuint vao = 0; };                  // of one level of one part
    struct Shape { GLuint vb = 0, ib = 0; std::vector<std::vector<Piece>> parts; };
    struct Group { int model, part, lod, first, count; bool mirror, seen, car; };
    struct Key { int model, part, lod; bool mirror, seen; const MeshItem* item; };
    void attributes(size_t first) const;
    struct Paint;                                      // one texture: its bytes outlive a lost context
    void upload(size_t k, bool real);

    const models::Library* l_ = nullptr;
    std::vector<Shape> shapes_;
    std::vector<GLuint> tex_;
    std::vector<char> up_;                             // the real one is on the card
    std::vector<std::unique_ptr<Paint>> paints_;
    std::vector<std::thread> painters_;
    std::atomic<int> next_{0};
    std::atomic<bool> stop_{false};
    bool finer_ = false;
    std::vector<Key> keys_;
    std::vector<Group> groups_;
    std::vector<float> inst_;
    GLuint ib_ = 0;
    int triangles_ = 0;
};

}  // namespace app
