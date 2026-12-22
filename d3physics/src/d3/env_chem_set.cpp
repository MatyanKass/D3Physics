// D3 Physics: the large chemistry set, as the same plain text a user can write.
//
// Where the numbers come from. Enthalpies of formation, heat capacities and equilibrium constants:
// handbook values at 298.15 K as printed in the NIST Chemistry WebBook (https://webbook.nist.gov/chemistry/),
// CODATA key values and the CRC Handbook, rounded and entered from memory. The slope of a heat capacity
// is fitted so that H(2000 K) - H(298 K) of the NIST-JANAF tables comes out right (N2, O2, H2O, CO2, CO,
// H2, CH4); it is then within 3 % at 3000 K and within 8 % at 1000 K.
// Rates: one-step laws of Westbrook and Dryer (Combustion Science and Technology 27, 1981, 31-43)
// for methane and octane, Dryer and Glassman (14th Symposium on Combustion, 1973) for CO, Marinov,
// Westbrook and Pitz (1995) for hydrogen, Bradbury et al. for cellulose; converted to mol, m^3, s
// and to the reactions as written here. Orders are rounded to quarters, so that a rate needs only
// square roots. Of these only the cellulose and the CO law were seen again on line while this file was
// written; the others are from memory. A '~' marks a number that is a guess or was tuned by eye.
//
// The energetic materials are made up: one invented substance each, with a believable heat. They are
// game objects, not recipes.
#include "d3/physics/chem.h"

namespace d3::chem {

const char* Chemistry::extendedText() {
    return R"(
# ---- gases
substance nitrogen | N2 | gas | hf 0 | cp 29.12 0.00454 | source NIST
substance oxygen | O2 | gas | hf 0 | cp 29.38 0.00634 | source NIST
substance steam | H2O | gas | hf -241.8 | cp 33.59 0.01079 | source NIST
substance carbon dioxide | CO2 | gas | hf -393.5 | cp 37.13 0.01951 | source NIST
substance carbon monoxide | CO | gas | hf -110.5 | cp 29.14 0.00494 | source NIST
substance hydrogen | H2 | gas | hf 0 | cp 28.84 0.00267 | source NIST
substance methane | CH4 | gas | hf -74.8 | cp 35.64 0.0434 | source NIST
substance petrol vapour | C8H18 | gas | hf -208.5 | cp 188.9 ~0.28 | source NIST, n-octane
substance sulfur dioxide | SO2 | gas | hf -296.8 | cp 39.9 ~0.0115 | source NIST
substance hydrogen chloride | HCl | gas | hf -92.3 | cp 29.1 ~0.003 | source NIST
substance ammonia | NH3 | gas | hf -45.9 | cp 35.1 ~0.02 | source NIST
substance chlorine | Cl2 | gas | hf 0 | cp 33.9 ~0.002 | source NIST

# ---- carried by the air as dust
substance soot | C | solid | hf 0 | cp 8.5 0.0145 | source NIST, graphite

# ---- liquids and solids
substance water | H2O | liquid | hf -285.8 | cp 75.3 | source NIST
substance ice | H2O | solid | hf -291.8 | cp 37.8 | source NIST, melting heat 6.01 kJ/mol at 273 K
substance petrol | C8H18 | liquid | hf -250.1 | cp 254.6 | source NIST, n-octane
substance char | C | solid | hf 0 | cp 8.5 0.0145 | source NIST, graphite
substance cellulose | C6H10O5 | solid | hf ~-963 | cp ~220 | source from a heat of combustion of 17.5 MJ/kg
substance glucose | C6H12O6 | solid | hf -1273.3 | cp 219 | source NIST
substance sulfur | S | solid | hf 0 | cp 22.6 | source NIST
substance iron | Fe | solid | hf 0 | cp 25.1 | source NIST
substance rust | Fe2O3 | solid | hf -824.2 | cp 103.9 | source NIST
substance aluminium | Al | solid | hf 0 | cp 24.2 | source NIST
substance alumina | Al2O3 | solid | hf -1675.7 | cp 79.0 | source NIST
substance magnesium | Mg | solid | hf 0 | cp 24.9 | source NIST
substance magnesia | MgO | solid | hf -601.6 | cp 37.2 | source NIST
substance limestone | CaCO3 | solid | hf -1206.9 | cp 81.9 | source CRC
substance quicklime | CaO | solid | hf -634.9 | cp 42.1 | source CRC
substance slaked lime | Ca(OH)2 | solid | hf -985.2 | cp 87.5 | source CRC
substance salt | NaCl | solid | hf -411.2 | cp 50.5 | source NIST
substance lye | NaOH | solid | hf -425.6 | cp 59.5 | source CRC

# ---- invented energetic solids for games
substance propellant | C3N2O4 | solid | hf ~-403 | cp ~150 | source invented, 3 MJ/kg
substance thermic mix | Al2Fe2O3 | solid | hf -824.2 | cp 152.3 | source sum of its parts

# ---- in water; the heat capacity of an ion is left out
substance hydrogen ion | H+ | aqueous | hf 0 | cp 0 | source CODATA
substance hydroxide | OH- | aqueous | hf -230.0 | cp 0 | source CODATA
substance sodium ion | Na+ | aqueous | hf -240.3 | cp 0 | source CODATA
substance chloride | Cl- | aqueous | hf -167.1 | cp 0 | source CODATA
substance calcium ion | Ca+2 | aqueous | hf -543.0 | cp 0 | source CODATA
substance carbonic acid | H2CO3 | aqueous | hf -699.7 | cp 0 | source CRC
substance bicarbonate | HCO3- | aqueous | hf -689.9 | cp 0 | source CODATA
substance carbonate | CO3-2 | aqueous | hf -675.2 | cp 0 | source CODATA
substance acetic acid | CH3COOH | aqueous | hf -485.8 | cp 0 | source CRC
substance acetate | CH3COO- | aqueous | hf -486.0 | cp 0 | source CRC
substance ammonia water | NH3 | aqueous | hf -80.3 | cp 0 | source CRC
substance ammonium | NH4+ | aqueous | hf -133.3 | cp 0 | source CODATA

# ---- burning in the air. `ignite`: self-ignition; `speed`: flame through a mixed cloud, about ten
# times the laminar speed, as measured fronts in rooms run. Paths with a `time` are side roads that
# make a little soot and carbon monoxide: the longer the time, the smaller the share.
reaction 2 H2 + O2 -> 2 H2O | A 9.0e9 | Ea 146.4 | order H2 1 O2 0.5 | ignite 773 | speed ~20 | source Marinov 1995
reaction CH4 + 2 O2 -> CO2 + 2 H2O | A 8.3e5 | Ea 125.5 | order CH4 -0.25 O2 1.25 | ignite 810 | speed ~4 | source Westbrook and Dryer 1981, orders -0.3 and 1.3
reaction 2 C8H18 + 25 O2 -> 16 CO2 + 18 H2O | A 7.3e6 | Ea 125.5 | order C8H18 0.25 O2 1.5 | ignite 553 | speed ~4 | source Westbrook and Dryer 1981
reaction 2 CO + O2 -> 2 CO2 | A 6.3e9 | Ea 167.4 | order CO 1 H2O 0.5 O2 0.25 | ignite 882 | speed ~3 | source Dryer and Glassman 1973
reaction CH4 + O2 -> soot + 2 H2O | ignite 810 | time ~15
reaction 2 CH4 + 3 O2 -> 2 CO + 4 H2O | ignite 810 | time ~8
reaction 2 C8H18 + 9 O2 -> 16 soot + 18 H2O | ignite 553 | time ~3
reaction 2 C8H18 + 17 O2 -> 16 CO + 18 H2O | ignite 553 | time ~8
reaction soot + O2 -> CO2 | A ~1e6 | Ea ~160 | order soot 1 O2 1 | ignite ~1000 | time ~0.5

# ---- inside solids, mol of reaction per m^3 and s
reaction cellulose -> 3 char + 2 CO + CH4 + 3 H2O | A 2.8e19 | Ea 242 | source Bradbury et al., products chosen to balance with 22 % char
reaction petrol -> petrol vapour | A ~7e3 | Ea 41.6 | source heat of evaporation; A gives 2 g/(m^2 s) from a pool at 293 K
reaction propellant -> 2 CO2 + N2 + soot | A ~1e14 | Ea ~150 | speed ~0.02 | source invented
reaction thermic mix -> alumina + 2 iron | A ~1e12 | Ea ~250 | speed ~0.01 | source invented rate
reaction limestone -> quicklime + CO2 | A ~1e10 | Ea ~200

# ---- on the surface of solids, mol of reaction per m^2 and s
surface char + O2 -> CO2 | A ~5e4 | Ea ~120 | order O2 1
surface 4 iron + 3 O2 -> 2 rust | A ~2.1e-5 | Ea ~20 | order O2 1 | source about 50 micrometres a year
surface 2 magnesium + O2 -> 2 magnesia | A ~2e6 | Ea ~170 | order O2 1
surface sulfur + O2 -> SO2 | A ~1e4 | Ea ~80 | order O2 1

# ---- driven from outside, see Mixture::electrolyse and photosynthesise
reaction 2 water -> 2 H2 + O2 | A 0
reaction 6 CO2 + 6 water -> C6H12O6 + 6 O2 | A 0

# ---- water chemistry
equilibrium H+ + OH- <-> water | logK 14.0 | source CRC
equilibrium acetic acid <-> H+ + acetate | logK -4.76 | source CRC
equilibrium ammonium <-> H+ + ammonia water | logK -9.25 | source CRC
equilibrium CO2 + water <-> H2CO3 | logK -1.47 | source Henry's law, CRC
equilibrium H2CO3 <-> H+ + HCO3- | logK -6.35 | source CRC
equilibrium HCO3- <-> H+ + CO3-2 | logK -10.33 | source CRC
equilibrium limestone <-> Ca+2 + CO3-2 | logK -8.48 | source CRC
equilibrium salt <-> Na+ + Cl- | logK 1.58 | source solubility 6.15 mol/l
equilibrium lye <-> Na+ + OH- | logK ~3 | source very soluble
equilibrium HCl <-> H+ + Cl- | logK 6.3 | source CRC
)";
}

Chemistry Chemistry::extended() {
    Chemistry c;
    std::string error;
    if (!c.load(extendedText(), &error)) return Chemistry();  // tests/test_env_chem3d.cpp checks that it loads
    return c;
}

}  // namespace d3::chem
