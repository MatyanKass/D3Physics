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
//   equilibria - "H+ + OH- <-> water" with an equilibrium constant: neutralisation, weak acids,
//                buffers, dissolution; Mixture::equilibrate() finds the balance;
//   extension  - load() reads substances and reactions from plain text at run time, see the
//                format above it; atoms and charge must balance or the line is refused;
//   speed      - reactions are indexed by their set of reactants (binary search, no
//                scan), and RateTable replaces exp() by a table lookup.
//
// Honest limits: this is game chemistry with exact bookkeeping, not a chemistry package.
// Reactions exist only if they are in the table. In standard() heat capacities are constants
// and nothing dissociates, so flame temperatures come out too high (hydrogen in oxygen: about
// 7500 K here, about 3100 K in reality). extended() lets heat capacities grow linearly with the
// temperature, which brings flames in air within a few percent; flames in pure oxygen stay too
// hot. Solutions are ideal: activities are concentrations. Thermodynamic values of the built-in
// sets are rounded handbook values at 298 K.
#pragma once

#include <cstdint>
#include <string>
#include <utility>
#include <vector>

namespace d3::chem {

constexpr double kGasConstant = 8.314462618;  // J/(mol*K)
constexpr double kStandardT = 298.15;         // K
constexpr double kFaraday = 96485.33212;      // C/mol

inline double sensible(double cp, double slope, double T) {  // enthalpy above 298.15 K, J/mol
    const double t = T - kStandardT;
    return t * (cp + 0.5 * slope * t);
}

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
// The same with an ionic charge at the end: "Na+", "OH-", "Ca+2", "CO3-2".
bool parseFormula(const std::string& text, Formula& out, int& charge);
double molarMass(const Formula& f);  // g/mol

// Binary compound of two elements: the less electronegative one takes its positive state
// number `state` (0 = most common), the other its negative state. "" if they do not bind
// (noble gas, two metals, no such state).
std::string bind(int elementA, int elementB, int state = 0);
// All oxides of an element, one per positive oxidation state.
std::vector<std::string> oxides(int element);

enum class Phase { Solid, Liquid, Gas, Aqueous };

struct Substance {
    std::string name, formulaText;
    Formula formula;
    double molarMass = 0;  // g/mol
    double hf = 0;         // standard enthalpy of formation, J/mol
    double cp = 30;        // heat capacity at 298 K, J/(mol*K)
    Phase phase = Phase::Gas;
    double cpSlope = 0;    // growth of the heat capacity, J/(mol*K^2)
    int charge = 0;        // of an ion
    bool estimate = false; // some number above is a guess, not a handbook value
    std::string source;
};

struct Reaction {
    std::string text;
    std::vector<std::pair<int, int>> reactants, products;  // (substance, coefficient)
    double deltaH = 0;  // J per mole of reaction as written; negative = releases heat
    double A = 1;       // pre-exponential factor; units make the rate mol/(m^3*s)
    double Ea = 0;      // activation energy, J/mol
    double n = 0;       // the rate also grows as (T / 298.15)^n
    // Order of the rate in each reactant or helper: (substance, power). Empty: mass action.
    std::vector<std::pair<int, double>> orders;
    // For the simplified fire model of the 3D environment (d3/physics/d3/environment.h).
    double ignition = 0;    // K, burns by itself above it; 0 = not a simplified reaction
    double burnTime = 0;    // s, how fast a mixed cell burns; 0 = set by mixing
    double flameSpeed = 0;  // m/s through a premixed cloud, with the wrinkling of a real room
    bool kinetic = true;    // A and Ea are meant; false: only the simplified model uses it
    bool surface = false;   // only on the surface of a solid; the rate is then mol/(m^2*s)
    bool estimate = false;
    std::string source;
};

// A reversible reaction that is always in balance: K = products / reactants with concentrations
// in mol/l, gases in atm, solids and water as 1.
struct Equilibrium {
    std::string text;
    std::vector<std::pair<int, int>> reactants, products;
    double deltaH = 0;   // J/mol, shifts K with the temperature (van 't Hoff)
    double log10K = 0;   // at 298.15 K
    bool estimate = false;
    std::string source;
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

    // "H+ + OH- <-> water". Returns the index or -1; checked like a reaction.
    int addEquilibrium(const std::string& text, double log10K, std::string* error = nullptr);
    const Equilibrium& equilibrium(int i) const { return equilibria_[size_t(i)]; }
    int equilibriumCount() const { return int(equilibria_.size()); }

    // Adds substances and reactions written as text, one per line, fields separated by '|':
    //
    //   # a comment
    //   substance methane | CH4 | gas | hf -74.8 | cp 35.6 0.0434 | source NIST WebBook
    //   reaction CH4 + 2 O2 -> CO2 + 2 H2O | A 8.3e5 | Ea 125.5 | order CH4 -0.25 O2 1.25 |
    //            ignite 810 | speed ~4 | time 0 | source ...          (on one line)
    //   surface C + O2 -> CO2 | A ... | Ea ...        rate in mol/(m^2*s), on a solid
    //   equilibrium H+ + OH- <-> water | logK 14.0
    //
    // Units: hf and Ea kJ/mol, cp J/(mol*K) and its slope J/(mol*K^2), concentrations mol/m^3,
    // T in K, speed m/s (of a flame through a cloud; of a reaction inside a solid: how fast it eats in), time s. A '~' before a number marks an estimate. Substances are named by
    // name or formula; a name wins. Phases: gas, liquid, solid, aqueous. A reaction with `ignite`
    // but without A works only in the simplified model.
    // A bad line is refused and reported as "line N: reason"; nothing of the text is then added.
    bool load(const std::string& text, std::string* error = nullptr);

    // Reaction whose reactants are exactly this set of substances (order does not matter),
    // or -1. Binary search in a sorted index: the cost does not grow with the table.
    int findReaction(const int* substances, int count) const;
    // Reactions in which the substance is a reactant.
    const std::vector<int>& reactionsOf(int substance) const { return bySubstance_[size_t(substance)]; }

    static double rateConstant(const Reaction& r, double T) ;  // A exp(-Ea / RT)

    // The built-in starter set: common gases, water, a few metals and oxides, and a few
    // reactions (hydrogen and methane burning, rusting, thermite, limestone, uranium).
    static Chemistry standard();
    // The large set of the 3D environment: fuels, wood, soot, metals, water, ions; heat
    // capacities that grow with temperature; rates with sources. The text is extendedText().
    static Chemistry extended();
    static const char* extendedText();

private:
    bool parseEquation(const std::string& text, const char* arrow, std::vector<std::pair<int, int>>& lhs,
                       std::vector<std::pair<int, int>>& rhs, double& deltaH, std::string* error) const;
    int addParsed(Reaction&& r);
    bool parseSide(const std::string& side, std::vector<std::pair<int, int>>& out, std::string* error) const;
    std::vector<Substance> substances_;
    std::vector<Reaction> reactions_;
    std::vector<Equilibrium> equilibria_;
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

    // Runs one reaction by hand: up to `extent` moles of it as written, as far as the reactants
    // last, with `joules` of outside energy (light, electricity) added. Returns the extent.
    double run(int reaction, double extent, double joules = 0);
    // Electric charge through water: 2 water -> 2 H2 + O2, four electrons per reaction as written.
    // The electric work volts * coulombs goes into the mixture. Returns moles of H2.
    double electrolyse(double coulombs, double volts);
    // Light into sugar: 6 CO2 + 6 water -> C6H12O6 + 6 O2. `efficiency` is the share of the light
    // stored as chemical energy (plants: 0.01 .. 0.05); the rest becomes heat. Returns moles of O2.
    double photosynthesise(double lightJoules, double efficiency = 0.03);

    // Brings every equilibrium of the table into balance at the present temperature; heat of
    // reaction included. Returns the number of sweeps, 0 if there was nothing to do.
    int equilibrate();
    double waterLitres() const;  // volume of the liquid water, l
    double pH() const;           // 7 if there are no hydrogen ions to speak of
    double chargeMoles() const;  // moles of elementary charge, sum over the ions: conserved

    uint64_t stateHash() const;

private:
    void settle(double H);  // temperature from the enthalpy
    const Chemistry* chem_;
    std::vector<double> moles_;
    double volume_, T_;
};

}  // namespace d3::chem
