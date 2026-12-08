// D3 Physics: chemistry core.
//
//   elements   - a table of elements with molar masses, electronegativity and common
//                oxidation states;
//   binding    - bind(): two elements -> the formula of their binary compound from the
//                oxidation states (Fe + O -> Fe2O3, U + O -> UO3); oxides();
//   substances - formula parsing, molar mass, enthalpy of formation, heat capacity;
//   reactions  - written as text ("2 H2 + O2 -> 2 H2O"), checked for balance, or balanced
//                automatically; the heat of reaction follows from Hess's law;
//   kinetics   - Arrhenius rate k = A exp(-Ea / RT) with mass-action concentrations;
//   Mixture    - a well-stirred volume: moles of each substance and a temperature;
//                stepping conserves every element and the total enthalpy exactly;
//   speed      - reactions are indexed by their set of reactants (binary search, no
//                scan), and RateTable replaces exp() by a table lookup.
//
// Honest limits: this is game chemistry with exact bookkeeping, not a chemistry package.
// Reactions exist only if they are in the table; heat capacities are constants, there is
// no dissociation and no equilibrium, so flame temperatures come out too high (hydrogen
// in oxygen: about 7500 K here, about 3100 K in reality). Thermodynamic values of the
// built-in set are rounded handbook values at 298 K.
#pragma once

#include <cstdint>
#include <string>
#include <utility>
#include <vector>

namespace d3::chem {

constexpr double kGasConstant = 8.314462618;  // J/(mol*K)
constexpr double kStandardT = 298.15;         // K

struct Element {
    int z;
    const char* symbol;
    const char* name;
    double molarMass;          // g/mol
    double electronegativity;  // Pauling; 0 = not defined (noble gases)
    int positive[3];           // common positive oxidation states, most common first, 0-terminated
    int negative;              // the usual negative state (-2 for O), 0 = none
};
int elementCount();
const Element& element(int index);
int findElement(const std::string& symbol);  // index or -1

// Parsed formula: (element index, atom count), in order of first appearance.
using Formula = std::vector<std::pair<int, int>>;
// "Fe2O3", "Ca(OH)2", "C2H5OH". Returns false on a syntax error or unknown element.
bool parseFormula(const std::string& text, Formula& out);
double molarMass(const Formula& f);  // g/mol

// Binary compound of two elements: the less electronegative one takes its positive state
// number `state` (0 = most common), the other its negative state. "" if they do not bind
// (noble gas, two metals, no such state).
std::string bind(int elementA, int elementB, int state = 0);
// All oxides of an element, one per positive oxidation state.
std::vector<std::string> oxides(int element);

enum class Phase { Solid, Liquid, Gas };

struct Substance {
    std::string name, formulaText;
    Formula formula;
    double molarMass = 0;  // g/mol
    double hf = 0;         // standard enthalpy of formation, J/mol
    double cp = 30;        // heat capacity, J/(mol*K)
    Phase phase = Phase::Gas;
};

struct Reaction {
    std::string text;
    std::vector<std::pair<int, int>> reactants, products;  // (substance, coefficient)
    double deltaH = 0;  // J per mole of reaction as written; negative = releases heat
    double A = 1;       // pre-exponential factor; units make the rate mol/(m^3*s)
    double Ea = 0;      // activation energy, J/mol
};

class Chemistry {
public:
    int addSubstance(const std::string& name, const std::string& formula, double hfKJ, double cp, Phase phase);
    int findSubstance(const std::string& nameOrFormula) const;
    const Substance& substance(int i) const { return substances_[size_t(i)]; }
    int substanceCount() const { return int(substances_.size()); }

    // "2 H2 + O2 -> 2 H2O". Returns the reaction index, or -1 with `error` filled when a
    // substance is unknown or the atoms do not balance.
    int addReaction(const std::string& text, double A, double EaKJ, std::string* error = nullptr);
    // Finds the smallest whole coefficients for "Fe + O2 -> Fe2O3" -> "4 Fe + 3 O2 -> 2 Fe2O3".
    // "" if there is no balance with coefficients up to 12.
    std::string balance(const std::string& unbalanced) const;
    const Reaction& reaction(int i) const { return reactions_[size_t(i)]; }
    int reactionCount() const { return int(reactions_.size()); }

    // Reaction whose reactants are exactly this set of substances (order does not matter),
    // or -1. Binary search in a sorted index: the cost does not grow with the table.
    int findReaction(const int* substances, int count) const;
    // Reactions in which the substance is a reactant.
    const std::vector<int>& reactionsOf(int substance) const { return bySubstance_[size_t(substance)]; }

    static double rateConstant(const Reaction& r, double T) ;  // A exp(-Ea / RT)

    // The built-in starter set: common gases, water, a few metals and oxides, and a few
    // reactions (hydrogen and methane burning, rusting, thermite, limestone, uranium).
    static Chemistry standard();

private:
    bool parseSide(const std::string& side, std::vector<std::pair<int, int>>& out, std::string* error) const;
    std::vector<Substance> substances_;
    std::vector<Reaction> reactions_;
    std::vector<std::pair<std::vector<int>, int>> index_;  // sorted reactant sets -> reaction
    std::vector<std::vector<int>> bySubstance_;
};

// k(T) precomputed on a grid uniform in 1/T, linear interpolation between the points:
// two multiplications instead of an exp() per reaction per cell. With the default 4096
// points the error stays below 0.1 % for activation energies up to 200 kJ/mol.
class RateTable {
public:
    RateTable(const Chemistry& c, double tMin = 200, double tMax = 4000, int points = 4096);
    double k(int reaction, double T) const;

private:
    double invMin_, invMax_, scale_;
    int points_;
    std::vector<double> table_;  // reactions x points
};

// A well-stirred, adiabatic, constant-pressure volume.
class Mixture {
public:
    explicit Mixture(const Chemistry& c, double volume = 1.0, double temperature = kStandardT)
        : chem_(&c), moles_(size_t(c.substanceCount()), 0.0), volume_(volume), T_(temperature) {}

    void add(int substance, double moles) { moles_[size_t(substance)] += moles; }
    double moles(int substance) const { return moles_[size_t(substance)]; }
    double temperature() const { return T_; }
    void setTemperature(double T) { T_ = T; }
    double volume() const { return volume_; }

    double mass() const;                      // kg
    double elementMoles(int element) const;   // moles of atoms of one element, in all substances
    double heatCapacity() const;              // J/K
    double enthalpy() const;                  // J: sum n (hf + cp (T - 298.15))
    void addHeat(double joules);              // heater, spark, contact with the heat field

    // Advances all reactions by dt. Each is limited by its scarcest reactant, so amounts
    // never go negative; temperature follows from the conserved enthalpy. Returns the heat
    // released during the step, J. With a table, k(T) is looked up instead of computed.
    double step(double dt, const RateTable* table = nullptr);

    uint64_t stateHash() const;

private:
    const Chemistry* chem_;
    std::vector<double> moles_;
    double volume_, T_;
};

}  // namespace d3::chem
