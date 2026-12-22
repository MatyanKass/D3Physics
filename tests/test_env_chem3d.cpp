// The large chemistry set and its text format: atoms and charge counted here once more, bad lines
// refused without a trace, pH against the textbook, Faraday's law, light into sugar.
#include <cmath>
#include <cstdio>
#include <map>
#include <string>
#include <vector>

#include "check.h"
#include "d3/physics/chem.h"

using namespace d3::chem;

// Atoms and charge of one side, counted from the formula text by a small parser of our own.
static void count(const std::string& f, int times, std::map<std::string, int>& atoms) {
    size_t end = f.size();
    int charge = 0;
    const size_t sign = f.find_first_of("+-");
    if (sign != std::string::npos) {
        end = sign;
        charge = sign + 1 < f.size() ? std::stoi(f.substr(sign + 1)) : 1;
        if (f[sign] == '-') charge = -charge;
    }
    atoms["charge"] += charge * times;
    std::vector<std::map<std::string, int>> stack(1);
    for (size_t i = 0; i < end;) {
        if (f[i] == '(') { stack.emplace_back(); ++i; continue; }
        std::map<std::string, int> piece;
        if (f[i] == ')') { piece = stack.back(); stack.pop_back(); ++i; }
        else { std::string s(1, f[i++]); while (i < end && f[i] >= 'a' && f[i] <= 'z') s += f[i++]; piece[s] = 1; }
        int n = 0;
        while (i < end && f[i] >= '0' && f[i] <= '9') n = n * 10 + (f[i++] - '0');
        for (const auto& p : piece) stack.back()[p.first] += p.second * (n ? n : 1);
    }
    for (const auto& p : stack[0]) atoms[p.first] += p.second * times;
}
template <class Q> static void balanced(const Chemistry& c, const Q& q) {
    std::map<std::string, int> atoms;
    double dH = 0;
    for (const auto& p : q.reactants) { count(c.substance(p.first).formulaText, -p.second, atoms); dH -= p.second * c.substance(p.first).hf; }
    for (const auto& p : q.products) { count(c.substance(p.first).formulaText, p.second, atoms); dH += p.second * c.substance(p.first).hf; }
    for (const auto& a : atoms) CHECK(a.second == 0, "%s: %s is off by %d", q.text.c_str(), a.first.c_str(), a.second);
    CHECK(std::fabs(dH - q.deltaH) < 1e-6 * (1 + std::fabs(dH)), "%s: heat %g against %g", q.text.c_str(), q.deltaH, dH);
}

static void theSet() {
    Chemistry c;
    std::string error;
    CHECK(c.load(Chemistry::extendedText(), &error), "the set does not load: %s", error.c_str());
    CHECK(c.substanceCount() == Chemistry::extended().substanceCount() && c.substanceCount() > 40 && c.reactionCount() >= 20, "%d substances, %d reactions", c.substanceCount(), c.reactionCount());
    for (int i = 0; i < c.reactionCount(); ++i) balanced(c, c.reaction(i));
    for (int i = 0; i < c.equilibriumCount(); ++i) balanced(c, c.equilibrium(i));
    int guesses = 0;
    for (int i = 0; i < c.substanceCount(); ++i) guesses += c.substance(i).estimate;
    for (int i = 0; i < c.reactionCount(); ++i) guesses += c.reaction(i).estimate;
    CHECK(guesses > 10, "only %d numbers are marked as estimates", guesses);
}

static void badText() {
    const char* bad[] = {
        "reaction H2 + O2 -> H2O | A 1", "reaction 2 H2 + O2 -> 2 unobtainium | A 1", "substance x", "substance x | Qq | gas | hf 0 | cp 1", "substance x | H2 | plasma | hf 0 | cp 1",
        "substance x | H2 | gas | hf nan | cp 1", "substance x | H2 | gas | hf 0 | cp -5", "nonsense", "reaction | A 1", "reaction 2 H2 + O2 -> 2 H2O | A minus", "reaction 2 H2 + O2 -> 2 H2O | order H2",
        "equilibrium H+ <-> OH- | logK 1", "equilibrium Na+ + Cl- <-> Na+ | logK 1", "reaction 2 H2 + O2 -> 2 H2O | colour red",
    };
    for (const char* line : bad) {
        Chemistry c = Chemistry::extended();
        const int s = c.substanceCount(), r = c.reactionCount(), q = c.equilibriumCount();
        std::string error;
        const bool ok = c.load(std::string("substance good | N2O | gas | hf 81.6 | cp 38.6\n") + line + "\n", &error);
        CHECK(!ok && error.find("line 2") != std::string::npos, "'%s' was accepted or blamed wrongly: '%s'", line, error.c_str());
        CHECK(c.substanceCount() == s && c.reactionCount() == r && c.equilibriumCount() == q && c.findSubstance("good") < 0, "'%s' left something behind", line);
    }
    Chemistry c;
    CHECK(c.load("") && c.load("# only a comment\n\n"), "empty text");
}

// pH of 0.1 mol/l at 25 degrees: textbook values.
static double pH(const Chemistry& c, std::vector<std::pair<const char*, double>> what, double* rise = nullptr) {
    Mixture m(c, 1);
    m.add(c.findSubstance("water"), 55.35);
    for (const auto& w : what) m.add(c.findSubstance(w.first), w.second);
    std::vector<double> before;
    for (int e = 0; e < elementCount(); ++e) before.push_back(m.elementMoles(e));
    const double q = m.chargeMoles(), H = m.enthalpy(), T = m.temperature();
    m.equilibrate();
    for (int e = 0; e < elementCount(); ++e) CHECK(std::fabs(m.elementMoles(e) - before[size_t(e)]) < 1e-9 * (1 + before[size_t(e)]), "%s: atoms of %s", what[0].first, element(e).name);
    CHECK(std::fabs(m.chargeMoles() - q) < 1e-9, "%s: charge %g", what[0].first, m.chargeMoles() - q);
    CHECK(std::fabs(m.enthalpy() - H) < 1e-6 * std::fabs(H), "%s: heat %g", what[0].first, m.enthalpy() - H);
    if (rise) *rise = m.temperature() - T;
    return m.pH();
}
static void water() {
    const Chemistry c = Chemistry::extended();
    double warm = 0;
    struct { const char* name; double got, want, within; } list[] = {
        {"acid HCl", pH(c, {{"HCl", 0.1}}), 1.0, 0.1},
        {"lye NaOH", pH(c, {{"lye", 0.1}}), 13.0, 0.15},
        {"neutralised", pH(c, {{"HCl", 0.1}, {"lye", 0.1}}, &warm), 7.0, 0.1},
        {"acetic acid", pH(c, {{"acetic acid", 0.1}}), 2.88, 0.05},
        {"acetic acid + lye", pH(c, {{"acetic acid", 0.1}, {"lye", 0.1}}), 8.88, 0.15},
        {"half neutralised", pH(c, {{"acetic acid", 0.2}, {"lye", 0.1}}), 4.76, 0.05},
        {"ammonia", pH(c, {{"ammonia water", 0.1}}), 11.12, 0.05},
        {"limestone", pH(c, {{"limestone", 0.1}}), 9.95, 0.15},
    };
    for (const auto& l : list) { std::printf("  pH of %-18s %6.3f, textbook %.2f\n", l.name, l.got, l.want); CHECK(std::fabs(l.got - l.want) < l.within, "%s: pH %g, expected %g", l.name, l.got, l.want); }
    // HCl gas and solid NaOH bring their heat of solution along: 0.1 (75.0 + 44.7 + 55.8) kJ into 1 l of water
    const double want = 0.1 * ((167.1 - 92.3) + (230.0 + 240.3 - 425.6) + (285.8 - 230.0)) * 1000 / (55.45 * 75.3);
    CHECK(std::fabs(warm - want) < 0.05 * want, "neutralisation warms by %g K, by hand %g K", warm, want);
}

static void drivenFromOutside() {
    const Chemistry c = Chemistry::extended();
    Mixture m(c, 1);
    m.add(c.findSubstance("water"), 10);
    const double H = m.enthalpy(), h2 = m.electrolyse(2 * kFaraday, 1.48);  // two moles of electrons: one of H2
    CHECK(std::fabs(h2 - 1) < 1e-9, "Faraday: %g mol", h2);
    CHECK(std::fabs(m.enthalpy() - H - 2 * kFaraday * 1.48) < 1e-3, "electric work");
    CHECK(std::fabs(m.temperature() - kStandardT) < 2, "1.48 V is the thermoneutral voltage of water, but T is %g K", m.temperature());
    Mixture leaf(c, 1);
    leaf.add(c.findSubstance("water"), 10);
    leaf.add(c.findSubstance("CO2"), 1);
    const double before = leaf.enthalpy(), o2 = leaf.photosynthesise(2.803e6, 0.05);
    CHECK(std::fabs(o2 - 0.3) < 0.003, "a leaf makes %g mol of O2 out of 2.8 MJ, by hand 0.3", o2);
    CHECK(std::fabs(leaf.enthalpy() - before - 2.803e6) < 1, "light");
    CHECK(leaf.photosynthesise(-1) == 0 && m.electrolyse(-5, 1) == 0, "nonsense");
}

int main() {
    theSet();
    badText();
    water();
    drivenFromOutside();
    return finish("env_chem3d");
}
