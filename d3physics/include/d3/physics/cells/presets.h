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

// The palette of rea-box in order: our own blocks first (steel, copper, bricks...), then the rest.
// kind "cell": paint cells of `material`; "tool": physics-select (CellBodies::makePiece on the selected
// area), physics-edit (pause, then setPieceProps / setPiecePose), hand (grab / dragTo / letGo). Variants of a cell material (the sieve) come from
// CellMaterial::variants; their Russian names are in variantsRu here.
struct PaletteItem {
    std::string id, nameRu, group, kind, material;
    std::vector<std::string> variantsRu;
};
const std::vector<PaletteItem>& palette();

}  // namespace d3::phys::cells
