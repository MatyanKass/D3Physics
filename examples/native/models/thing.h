// What the files of loose and fixed things share.
#pragma once
#include <string>
#include <vector>

#include "parts.h"

namespace models {

struct Thing { std::vector<kit::Out> lods; std::vector<double> errors; std::vector<Hull> hulls; double floor = -1e9; };
using Maker = std::function<Thing()>;
using Makers = std::vector<std::pair<std::string, Maker>>;

inline Hull boxHull(kit::V c, kit::V h) { std::vector<kit::V> p; for (int i = 0; i < 8; ++i) p.push_back(c + kit::V{i & 1 ? h.x : -h.x, i & 2 ? h.y : -h.y, i & 4 ? h.z : -h.z}); return kit::hullOf(p); }

Makers yardThings();    // yard.cpp: what stands around in the yard, all with their origin on the ground

}  // namespace models
