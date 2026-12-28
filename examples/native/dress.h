// Which model stands for what in the scene.
#pragma once
#include <vector>

#include "render.h"

namespace app {

const models::Library* modelLibrary();   // null: made without models

class Wardrobe {
public:
    void make(const models::Library* l, const std::vector<Decor>* decor);
    // Fills s.meshes and s.dressed (cars that need no plain shapes any more).
    void dress(Scene& s);
private:
    const models::Library* l_ = nullptr;
    const std::vector<Decor>* decor_ = nullptr;
    static constexpr int kCarLooks = 10;
    int car_[kCarLooks];                         // model for each preset, -1: none
    std::vector<float> size_, tall_;     // m, of each model
    std::vector<char> card_;             // has a far picture
    std::vector<int> lastOf_;            // by Item::place(): place among the items of the step before
    void put(const Scene& s, int model, float scale, V3 p, Q4 q, const float* look = nullptr);   // look: Item::v + 10 of a crate, tells how far it has burnt
    std::vector<MeshItem> items_;
    std::vector<uint8_t> dressed_;
};

}  // namespace app
