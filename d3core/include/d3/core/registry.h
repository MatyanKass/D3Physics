// D3 core: property registry - the base of the "on-board computer".
//
// Every value that influences a simulation is registered once: a path
// ("water/friction/base"), units, range, default, description, when it may be changed and
// whether it was measured or tuned by eye. From this one list come the inspector fields,
// the MCP tools physics.get / set / list, presets and the documentation, so a parameter
// can never exist without being visible.
//
// Presets (styles) are partial sets of values over the same paths: apply one, override
// single values on top, reset back to the registered defaults.
//
// Deterministic by construction: properties are kept in registration order, lookups are
// by path string, nothing depends on addresses or hash-map order.
#pragma once

#include <functional>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace d3 {

enum class PropType { Float, Int, Bool };
enum class PropAccess {
    ReadOnly,     // a measurement: volume, energy, lag
    BeforeStart,  // structural: grid size; changing it needs a re-init
    Live,         // may be changed between steps
};
enum class PropOrigin {
    Exact,     // a definition or a physical constant
    Measured,  // from a cited source or a measurement
    Tuned,     // chosen by eye; honest label for "magic" numbers
};
enum class PropResult { Ok, NotFound, ReadOnly, OutOfRange };

struct Property {
    std::string path;
    PropType type = PropType::Float;
    std::string units;        // SI, "1" for dimensionless
    double min = 0, max = 0, def = 0;
    std::string description;
    PropAccess access = PropAccess::Live;
    PropOrigin origin = PropOrigin::Exact;
    bool affectsSim = true;   // false: display only, not part of the determinism hash
    std::function<double()> get;
    std::function<void(double)> set;  // empty for ReadOnly
};

struct Preset {
    std::string name;
    std::vector<std::pair<std::string, double>> values;
};

class PropertyRegistry {
public:
    void add(Property p) { props_.push_back(std::move(p)); }

    // A float field owned by someone who outlives the registry entry.
    void addFloat(std::string path, float* field, std::string units, double min, double max,
                  std::string description, PropOrigin origin = PropOrigin::Exact,
                  PropAccess access = PropAccess::Live, bool affectsSim = true) {
        Property p;
        p.path = std::move(path); p.units = std::move(units);
        p.min = min; p.max = max; p.def = double(*field);
        p.description = std::move(description);
        p.access = access; p.origin = origin; p.affectsSim = affectsSim;
        p.get = [field] { return double(*field); };
        if (access != PropAccess::ReadOnly) p.set = [field](double v) { *field = float(v); };
        add(std::move(p));
    }
    void addReadOnly(std::string path, PropType type, std::string units, std::string description,
                     std::function<double()> getter, bool affectsSim = true) {
        Property p;
        p.path = std::move(path); p.type = type; p.units = std::move(units);
        p.description = std::move(description);
        p.access = PropAccess::ReadOnly; p.affectsSim = affectsSim;
        p.get = std::move(getter);
        p.def = p.get();
        add(std::move(p));
    }

    const std::vector<Property>& all() const { return props_; }
    const Property* find(std::string_view path) const {
        for (const Property& p : props_) if (p.path == path) return &p;
        return nullptr;
    }
    // Properties whose path starts with prefix, in registration order.
    std::vector<const Property*> list(std::string_view prefix = {}) const {
        std::vector<const Property*> out;
        for (const Property& p : props_)
            if (p.path.compare(0, prefix.size(), prefix) == 0) out.push_back(&p);
        return out;
    }

    PropResult get(std::string_view path, double& out) const {
        const Property* p = find(path);
        if (!p) return PropResult::NotFound;
        out = p->get();
        return PropResult::Ok;
    }
    // Rejects values outside [min, max] instead of clamping: a silent clamp would hide a mistake.
    PropResult set(std::string_view path, double v) {
        const Property* p = find(path);
        if (!p) return PropResult::NotFound;
        if (p->access == PropAccess::ReadOnly || !p->set) return PropResult::ReadOnly;
        if (!(v >= p->min && v <= p->max)) return PropResult::OutOfRange;
        p->set(v);
        return PropResult::Ok;
    }

    // Applies every value of the preset; returns how many were accepted.
    int apply(const Preset& preset) {
        int n = 0;
        for (const auto& [path, v] : preset.values) n += set(path, v) == PropResult::Ok;
        return n;
    }
    // Back to the registered defaults for every writable property under prefix.
    void reset(std::string_view prefix = {}) {
        for (const Property& p : props_)
            if (p.set && p.path.compare(0, prefix.size(), prefix) == 0) p.set(p.def);
    }
    // Paths whose current value differs from the default: what a saved preset would contain.
    Preset diff(std::string name, std::string_view prefix = {}) const {
        Preset out;
        out.name = std::move(name);
        for (const Property& p : props_)
            if (p.set && p.path.compare(0, prefix.size(), prefix) == 0 && p.get() != p.def)
                out.values.emplace_back(p.path, p.get());
        return out;
    }

private:
    std::vector<Property> props_;
};

}  // namespace d3
