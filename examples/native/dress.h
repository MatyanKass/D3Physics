// Which model stands for what in the scene.
#pragma once
#include <vector>

#include "render.h"

namespace app {

const models::Library* modelLibrary();   // null: made without models

class Wardrobe {
public:
    void make(const models::Library* l);
    // Fills s.meshes and s.dressed (cars that need no plain shapes any more).
    void dress(Scene& s);
private:
    const models::Library* l_ = nullptr;
    int car_[7];                         // model for each preset, -1: none
    std::vector<MeshItem> items_;
    std::vector<uint8_t> dressed_;
};

}  // namespace app
