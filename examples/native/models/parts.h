// Which file makes what. Not for the program that draws.
#pragma once
#include "kit.h"

namespace models {
Model makeCoupe();
Model makePickup();
bool makeRig(const std::string& name, Model& out);     // rigs.cpp: the lorry and the buggy
bool makeProp(const std::string& name, Model& out);
bool makePlant(const std::string& name, Model& out);
std::vector<std::string> propNames();
std::vector<std::string> plantNames();
Texture treeCards();      // four cells of 128: pictures of the plants from the side

// Shared by the vehicles
struct WheelLook { double radius = 0.34, width = 0.22, rim = 0.25; int spokes = 5; bool offRoad = false; double disc = 0.17; double hub = 0.82; };
kit::Out wheel(const WheelLook& w, int lod);       // axle along X, outside is +X, hub at 0
kit::Out caliper(const WheelLook& w, int lod, bool front);
}  // namespace models
