#include "d3/physics/d3/hotgas.h"

namespace d3::phys::dim3 {

// The interface only, so far: nothing burns yet.
struct HotGas::Data { HotParams params; };

HotGas::HotGas(const HotParams& p) : d_(new Data{p}) {}
HotGas::~HotGas() = default;
void HotGas::burner(const HotBurner&) {}
void HotGas::blast(const HotBlast&) {}
void HotGas::step(float, const Environment*) {}
void HotGas::setBudget(int) {}
int HotGas::puffs(HotPuff*, int) const { return 0; }
int HotGas::flames(HotFlame*, int) const { return 0; }
int HotGas::lights(HotLight*, int) const { return 0; }
int HotGas::shocks(HotShock*, int) const { return 0; }
HotTotals HotGas::totals() const { return {}; }
uint64_t HotGas::stateHash() const { return 0; }

}  // namespace d3::phys::dim3
