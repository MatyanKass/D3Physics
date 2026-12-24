#include "models.h"

#include "parts.h"

namespace models {

std::vector<std::string> modelNames() {
    std::vector<std::string> n{"coupe", "pickup"};
    for (const auto& list : {propNames(), plantNames()}) n.insert(n.end(), list.begin(), list.end());
    return n;
}
Model buildModel(const std::string& name) {
    if (name == "coupe") return makeCoupe();
    if (name == "pickup") return makePickup();
    Model m;
    if (!makeProp(name, m)) makePlant(name, m);
    return m;
}
Library build() {
    Library l;
    for (const std::string& n : modelNames()) l.models.push_back(buildModel(n));
    l.textures.push_back(treeCards());
    return l;
}

}  // namespace models
