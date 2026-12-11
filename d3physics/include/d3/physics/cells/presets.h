// D3 Physics: ready-made scenes for rea-box. Each preset fills a CellWorld that has the
// standard materials, at the size it asks for.
#pragma once

#include <string>
#include <vector>

#include "d3/physics/cells/cell_world.h"

namespace d3::phys::cells {

struct Preset {
    std::string id;          // "reactor"
    std::string nameRu, nameEn;
    std::string aboutRu, aboutEn;
    int width = 0, height = 0;
    float cellSize = 0.02f;
    float heatSpeed = 1.0f;  // play speed of heat (see CellParams::heatSpeed)
    void (*build)(CellWorld&) = nullptr;
};

const std::vector<Preset>& presets();
const Preset* findPreset(const std::string& id);
// Sets size-independent parameters and builds the scene; `w` must be width x height of the preset.
bool buildPreset(const std::string& id, CellWorld& w);

}  // namespace d3::phys::cells
