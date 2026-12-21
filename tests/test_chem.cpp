// Chemistry: formulas, binding of elements, balance, Hess, Arrhenius, conservation.
#include <cinttypes>
#include <cmath>

#include "check.h"
#include "d3/physics/chem.h"

using namespace d3::chem;

static double mm(const char* f) {
    Formula x;
    return parseFormula(f, x) ? molarMass(x) : -1;
}

int main() {
    // 1. Formulas and molar masses.
    CHECK(std::fabs(mm("H2O") - 18.015) < 1e-3, "H2O: %g g/mol", mm("H2O"));
    CHECK(std::fabs(mm("Fe2O3") - 159.687) < 1e-3, "Fe2O3: %g g/mol", mm("Fe2O3"));
    CHECK(std::fabs(mm("Ca(OH)2") - 74.092) < 1e-3, "Ca(OH)2: %g g/mol", mm("Ca(OH)2"));
    CHECK(std::fabs(mm("C2H5OH") - 46.069) < 1e-3, "C2H5OH: %g g/mol", mm("C2H5OH"));
    CHECK(mm("Xx2") < 0 && mm("H2(O") < 0 && mm("") < 0 && mm("h2o") < 0, "bad formulas must be rejected");

    // 2. Binding elements by oxidation states.
    auto b = [](const char* x, const char* y, int state = 0) { return bind(findElement(x), findElement(y), state); };
    CHECK(b("Fe", "O") == "Fe2O3" && b("Fe", "O", 1) == "FeO", "iron oxides: %s, %s", b("Fe", "O").c_str(), b("Fe", "O", 1).c_str());
    CHECK(b("O", "H") == "H2O" && b("Na", "Cl") == "NaCl" && b("Al", "O") == "Al2O3", "H2O / NaCl / Al2O3: %s %s %s", b("O", "H").c_str(), b("Na", "Cl").c_str(), b("Al", "O").c_str());
    CHECK(b("C", "O") == "CO2" && b("C", "O", 1) == "CO", "carbon oxides: %s, %s", b("C", "O").c_str(), b("C", "O", 1).c_str());
    CHECK(b("C", "H") == "CH4" && b("N", "H") == "NH3", "hydrides: %s, %s", b("C", "H").c_str(), b("N", "H").c_str());
    CHECK(b("Ca", "F") == "CaF2" && b("Mg", "N") == "Mg3N2" && b("Al", "S") == "Al2S3", "CaF2 / Mg3N2 / Al2S3: %s %s %s", b("Ca", "F").c_str(), b("Mg", "N").c_str(), b("Al", "S").c_str());
    CHECK(b("He", "O").empty() && b("Fe", "Cu").empty() && b("O", "O").empty(), "noble gas, two metals and an element with itself must not bind");
    std::vector<std::string> ux = oxides(findElement("U"));
    CHECK(ux.size() == 2 && ux[0] == "UO3" && ux[1] == "UO2", "uranium oxides");
    for (int e = 0; e < elementCount(); ++e)  // every generated oxide is a valid, neutral formula
        for (const std::string& f : oxides(e)) {
            Formula x;
            CHECK(parseFormula(f, x) && x.size() == 2, "oxide %s of %s does not parse", f.c_str(), element(e).symbol);
        }

    // 3. Reactions: balance check, automatic balancing, Hess's law.
    Chemistry c = Chemistry::standard();
    std::string err;
    CHECK(c.addReaction("H2 + O2 -> H2O", 1, 0, &err) < 0 && err == "not balanced in O", "unbalanced reaction accepted (%s)", err.c_str());
    CHECK(c.addReaction("H2 + Xe -> H2O", 1, 0, &err) < 0, "unknown substance accepted");
    CHECK(c.balance("H2 + O2 -> H2O") == "2 H2 + O2 -> 2 H2O", "balance: %s", c.balance("H2 + O2 -> H2O").c_str());
    CHECK(c.balance("Fe + O2 -> Fe2O3") == "4 Fe + 3 O2 -> 2 Fe2O3", "balance: %s", c.balance("Fe + O2 -> Fe2O3").c_str());
    CHECK(c.balance("CH4 + O2 -> CO2 + H2O") == "CH4 + 2 O2 -> CO2 + 2 H2O", "balance: %s", c.balance("CH4 + O2 -> CO2 + H2O").c_str());
    CHECK(c.balance("Al + Fe2O3 -> Al2O3 + Fe") == "2 Al + Fe2O3 -> Al2O3 + 2 Fe", "balance: %s", c.balance("Al + Fe2O3 -> Al2O3 + Fe").c_str());
    CHECK(c.balance("H2 -> O2").empty(), "impossible reaction balanced");
    int H2 = c.findSubstance("H2"), O2 = c.findSubstance("O2"), H2O = c.findSubstance("H2O"), CH4 = c.findSubstance("CH4"), CO2 = c.findSubstance("CO2");
    int subs[2] = {O2, H2};
    int rH = c.findReaction(subs, 2);
    CHECK(rH >= 0 && std::fabs(c.reaction(rH).deltaH + 483600.0) < 1.0, "2 H2 + O2: heat %g J, expected -483600", rH >= 0 ? c.reaction(rH).deltaH : 0.0);
    int subs2[2] = {CH4, O2};
    int rM = c.findReaction(subs2, 2);
    CHECK(rM >= 0 && std::fabs(c.reaction(rM).deltaH + 802300.0) < 1.0, "methane: heat %g J, expected -802300", rM >= 0 ? c.reaction(rM).deltaH : 0.0);
    int subs3[2] = {c.findSubstance("Al"), c.findSubstance("Fe2O3")};
    int rT = c.findReaction(subs3, 2);
    CHECK(rT >= 0 && std::fabs(c.reaction(rT).deltaH + 851500.0) < 1.0, "thermite: heat %g J, expected -851500", rT >= 0 ? c.reaction(rT).deltaH : 0.0);
    int subs4[2] = {H2, CH4};
    CHECK(c.findReaction(subs4, 2) < 0 && c.reactionsOf(O2).size() == 8, "reaction index: %zu reactions consume oxygen", c.reactionsOf(O2).size());

    // 4. Arrhenius: k(T2) / k(T1) = exp(Ea / R * (1/T1 - 1/T2)); the table agrees with the formula.
    {
        const Reaction& r = c.reaction(rH);
        double ratio = Chemistry::rateConstant(r, 1000) / Chemistry::rateConstant(r, 500);
        double want = std::exp(75000.0 / kGasConstant * (1.0 / 500 - 1.0 / 1000));
        CHECK(std::fabs(ratio - want) / want < 1e-12, "Arrhenius ratio %g, expected %g", ratio, want);
        RateTable t(c);
        double worst = 0;
        for (double T = 250; T < 3900; T += 13.7)
            for (int ri = 0; ri < c.reactionCount(); ++ri) {
                double exact = Chemistry::rateConstant(c.reaction(ri), T);
                worst = std::fmax(worst, std::fabs(t.k(ri, T) - exact) / exact);
            }
        CHECK(worst < 1e-3, "rate table: worst relative error %g", worst);
    }

    // 5. Hydrogen burning in a closed volume: atoms, mass and enthalpy are conserved,
    //    nothing goes negative, and the final temperature is the adiabatic one.
    {
        Mixture m(c, 1.0, 900.0);
        m.add(H2, 2.0); m.add(O2, 1.5);
        int eH = findElement("H"), eO = findElement("O");
        double h0 = m.elementMoles(eH), o0 = m.elementMoles(eO), mass0 = m.mass(), H0 = m.enthalpy();
        double released = 0;
        for (int i = 0; i < 20000; ++i) released += m.step(1e-4);
        CHECK(m.moles(H2) < 1e-9 && std::fabs(m.moles(H2O) - 2.0) < 1e-9 && std::fabs(m.moles(O2) - 0.5) < 1e-9, "after burning: H2 %g, H2O %g, O2 %g mol", m.moles(H2), m.moles(H2O), m.moles(O2));
        CHECK(std::fabs(m.elementMoles(eH) - h0) < 1e-12 && std::fabs(m.elementMoles(eO) - o0) < 1e-12, "atoms not conserved");
        CHECK(std::fabs(m.mass() - mass0) / mass0 < 1e-14, "mass changed by %g", (m.mass() - mass0) / mass0);
        CHECK(std::fabs(m.enthalpy() - H0) < 1e-6 * std::fabs(H0) + 1e-6, "enthalpy changed by %g J", m.enthalpy() - H0);
        CHECK(std::fabs(released - 483600.0) < 1.0, "heat released %g J, expected 483600", released);
        // energy balance by hand: products at T carry what reactants at 900 K had plus the heat
        double want = kStandardT + (2 * 28.8 * (900 - kStandardT) + 1.5 * 29.4 * (900 - kStandardT) + 483600.0) / (2 * 33.6 + 0.5 * 29.4);
        CHECK(std::fabs(m.temperature() - want) < 1e-6, "final temperature %g K, energy balance gives %g", m.temperature(), want);
    }
    // 6. Ignition: a cold mixture sits for a minute, a spark sets it off.
    {
        Mixture m(c, 1.0, 300.0);
        m.add(CH4, 1.0); m.add(O2, 2.0); m.add(c.findSubstance("N2"), 8.0);
        for (int i = 0; i < 6000; ++i) m.step(0.01);
        CHECK(m.moles(CH4) > 0.999999 && m.temperature() < 300.01, "cold methane reacted: %g mol left, %g K", m.moles(CH4), m.temperature());
        m.setTemperature(1400.0);
        for (int i = 0; i < 100000; ++i) m.step(1e-4);
        CHECK(m.moles(CH4) < 1e-6 && std::fabs(m.moles(CO2) - 1.0) < 1e-6, "after the spark: CH4 %g, CO2 %g mol", m.moles(CH4), m.moles(CO2));
    }
    // 7. A candle in a jar: with too little oxygen the flame dies and fuel is left over.
    {
        Mixture m(c, 1.0, 1400.0);
        m.add(CH4, 1.0); m.add(O2, 0.5);
        for (int i = 0; i < 100000; ++i) m.step(1e-4);
        CHECK(m.moles(O2) < 1e-9 && std::fabs(m.moles(CH4) - 0.75) < 1e-6, "jar: O2 %g, CH4 %g mol (expected 0 and 0.75)", m.moles(O2), m.moles(CH4));
        double before = m.moles(CH4);
        for (int i = 0; i < 1000; ++i) m.step(1e-4);
        CHECK(m.moles(CH4) == before, "reaction continues without oxygen");
    }
    // 8. Determinism: same run, same bits; golden hash for other platforms.
    {
        auto run = [&](const RateTable* t) {
            Mixture m(c, 0.5, 1200.0);
            m.add(H2, 1.0); m.add(CH4, 0.5); m.add(O2, 3.0); m.add(c.findSubstance("Fe"), 2.0); m.add(c.findSubstance("C"), 1.0);
            for (int i = 0; i < 5000; ++i) m.step(2e-4, t);
            return m.stateHash();
        };
        uint64_t a = run(nullptr), b2 = run(nullptr);
        std::printf("mixture hash: 0x%016" PRIx64 "\n", a);
        CHECK(a == b2, "two runs differ");
        const uint64_t golden = 0xd08180a49e0cea40ULL;
        CHECK(a == golden, "mixture hash 0x%016" PRIx64 " differs from golden 0x%016" PRIx64, a, golden);
    }
    return finish("chem");
}
