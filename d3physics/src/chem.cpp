#include "d3/physics/chem.h"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <cstring>

#include "d3/core/detmath.h"
#include "d3/core/hash.h"

namespace d3::chem {

namespace {
// Standard atomic weights (IUPAC, rounded), Pauling electronegativity, common oxidation states.
const Element kElements[] = {
    {1, "H", "hydrogen", 1.008, 2.20, {1, 0, 0}, -1},     {2, "He", "helium", 4.0026, 0, {0, 0, 0}, 0},
    {3, "Li", "lithium", 6.94, 0.98, {1, 0, 0}, 0},       {4, "Be", "beryllium", 9.0122, 1.57, {2, 0, 0}, 0},
    {5, "B", "boron", 10.81, 2.04, {3, 0, 0}, 0},         {6, "C", "carbon", 12.011, 2.55, {4, 2, 0}, -4},
    {7, "N", "nitrogen", 14.007, 3.04, {5, 4, 2}, -3},    {8, "O", "oxygen", 15.999, 3.44, {0, 0, 0}, -2},
    {9, "F", "fluorine", 18.998, 3.98, {0, 0, 0}, -1},    {10, "Ne", "neon", 20.180, 0, {0, 0, 0}, 0},
    {11, "Na", "sodium", 22.990, 0.93, {1, 0, 0}, 0},     {12, "Mg", "magnesium", 24.305, 1.31, {2, 0, 0}, 0},
    {13, "Al", "aluminium", 26.982, 1.61, {3, 0, 0}, 0},  {14, "Si", "silicon", 28.085, 1.90, {4, 0, 0}, -4},
    {15, "P", "phosphorus", 30.974, 2.19, {5, 3, 0}, -3}, {16, "S", "sulfur", 32.06, 2.58, {6, 4, 0}, -2},
    {17, "Cl", "chlorine", 35.45, 3.16, {7, 5, 1}, -1},   {18, "Ar", "argon", 39.948, 0, {0, 0, 0}, 0},
    {19, "K", "potassium", 39.098, 0.82, {1, 0, 0}, 0},   {20, "Ca", "calcium", 40.078, 1.00, {2, 0, 0}, 0},
    {22, "Ti", "titanium", 47.867, 1.54, {4, 3, 0}, 0},   {24, "Cr", "chromium", 51.996, 1.66, {3, 6, 0}, 0},
    {25, "Mn", "manganese", 54.938, 1.55, {2, 4, 7}, 0},  {26, "Fe", "iron", 55.845, 1.83, {3, 2, 0}, 0},
    {27, "Co", "cobalt", 58.933, 1.88, {2, 3, 0}, 0},     {28, "Ni", "nickel", 58.693, 1.91, {2, 0, 0}, 0},
    {29, "Cu", "copper", 63.546, 1.90, {2, 1, 0}, 0},     {30, "Zn", "zinc", 65.38, 1.65, {2, 0, 0}, 0},
    {35, "Br", "bromine", 79.904, 2.96, {5, 1, 0}, -1},   {36, "Kr", "krypton", 83.798, 0, {0, 0, 0}, 0},
    {47, "Ag", "silver", 107.87, 1.93, {1, 0, 0}, 0},     {50, "Sn", "tin", 118.71, 1.96, {4, 2, 0}, 0},
    {53, "I", "iodine", 126.90, 2.66, {5, 7, 0}, -1},     {56, "Ba", "barium", 137.33, 0.89, {2, 0, 0}, 0},
    {74, "W", "tungsten", 183.84, 2.36, {6, 4, 0}, 0},    {78, "Pt", "platinum", 195.08, 2.28, {4, 2, 0}, 0},
    {79, "Au", "gold", 196.97, 2.54, {3, 1, 0}, 0},       {80, "Hg", "mercury", 200.59, 2.00, {2, 1, 0}, 0},
    {82, "Pb", "lead", 207.2, 2.33, {2, 4, 0}, 0},        {92, "U", "uranium", 238.03, 1.38, {6, 4, 0}, 0},
};
const int kElementCount = int(sizeof kElements / sizeof kElements[0]);

constexpr double kLeastConcentration = 0.01;  // mol/m^3, floor for negative orders

int gcd(int a, int b) { while (b) { int t = a % b; a = b; b = t; } return a; }

void addAtoms(Formula& f, int el, int n) {
    for (auto& p : f)
        if (p.first == el) { p.second += n; return; }
    f.emplace_back(el, n);
}

bool parseGroup(const std::string& s, size_t& i, Formula& out, int depth) {
    while (i < s.size()) {
        char c = s[i];
        if (c == '(') {
            ++i;
            Formula inner;
            if (!parseGroup(s, i, inner, depth + 1)) return false;
            if (i >= s.size() || s[i] != ')') return false;
            ++i;
            int n = 0;
            while (i < s.size() && s[i] >= '0' && s[i] <= '9') n = n * 10 + (s[i++] - '0');
            if (n == 0) n = 1;
            for (auto& p : inner) addAtoms(out, p.first, p.second * n);
        } else if (c == ')') {
            return depth > 0;
        } else if (c >= 'A' && c <= 'Z') {
            std::string sym(1, c);
            ++i;
            while (i < s.size() && s[i] >= 'a' && s[i] <= 'z') sym += s[i++];
            int el = findElement(sym);
            if (el < 0) return false;
            int n = 0;
            while (i < s.size() && s[i] >= '0' && s[i] <= '9') n = n * 10 + (s[i++] - '0');
            addAtoms(out, el, n == 0 ? 1 : n);
        } else return false;
    }
    return depth == 0;
}

std::string trim(const std::string& s) {
    size_t a = 0, b = s.size();
    while (a < b && s[a] == ' ') ++a;
    while (b > a && s[b - 1] == ' ') --b;
    return s.substr(a, b - a);
}

std::string term(int count, const std::string& sym) { return count == 1 ? sym : sym + std::to_string(count); }
}  // namespace

int elementCount() { return kElementCount; }
const Element& element(int i) { return kElements[i]; }
int findElement(const std::string& symbol) {
    for (int i = 0; i < kElementCount; ++i)
        if (symbol == kElements[i].symbol) return i;
    return -1;
}

bool parseFormula(const std::string& text, Formula& out) {
    out.clear();
    size_t i = 0;
    return !text.empty() && parseGroup(text, i, out, 0) && i == text.size() && !out.empty();
}

bool parseFormula(const std::string& text, Formula& out, int& charge) {
    charge = 0;
    size_t e = text.size();
    int n = 0, place = 1;
    while (e > 0 && text[e - 1] >= '0' && text[e - 1] <= '9' && place < 1000) { n += place * (text[--e] - '0'); place *= 10; }
    if (e < 2 || (text[e - 1] != '+' && text[e - 1] != '-')) return parseFormula(text, out);
    charge = (place == 1 ? 1 : n) * (text[e - 1] == '+' ? 1 : -1);
    return parseFormula(text.substr(0, e - 1), out);
}

double molarMass(const Formula& f) {
    double m = 0;
    for (const auto& p : f) m += kElements[p.first].molarMass * p.second;
    return m;
}

std::string bind(int a, int b, int state) {
    if (a < 0 || b < 0 || a >= kElementCount || b >= kElementCount || a == b || state < 0 || state > 2) return "";
    const Element* cat = &kElements[a];
    const Element* an = &kElements[b];
    if (cat->electronegativity == 0 || an->electronegativity == 0) return "";  // noble gases
    if (cat->electronegativity > an->electronegativity) std::swap(cat, an);
    int pos = cat->positive[state], neg = -an->negative;
    if (pos <= 0 || neg <= 0) return "";
    int g = gcd(pos, neg), nc = neg / g, na = pos / g;
    // hydrides of carbon, nitrogen, silicon and phosphorus are written heavy atom first: CH4, NH3
    bool heavyFirst = std::strcmp(cat->symbol, "H") == 0 && (an->negative <= -3);
    return heavyFirst ? term(na, an->symbol) + term(nc, cat->symbol) : term(nc, cat->symbol) + term(na, an->symbol);
}

std::vector<std::string> oxides(int el) {
    std::vector<std::string> out;
    int o = findElement("O");
    for (int s = 0; s < 3; ++s) {
        std::string f = bind(el, o, s);
        if (!f.empty()) out.push_back(f);
    }
    return out;
}

// ---------------------------------------------------------------- Chemistry

int Chemistry::addSubstance(const std::string& name, const std::string& formula, double hfKJ, double cp, Phase phase) {
    Substance s;
    if (!parseFormula(formula, s.formula, s.charge)) return -1;
    s.name = name; s.formulaText = formula;
    s.molarMass = molarMass(s.formula);
    s.hf = hfKJ * 1000.0; s.cp = cp; s.phase = phase;
    substances_.push_back(std::move(s));
    bySubstance_.emplace_back();
    return int(substances_.size()) - 1;
}

int Chemistry::findSubstance(const std::string& key) const {
    for (size_t i = 0; i < substances_.size(); ++i)
        if (substances_[i].name == key) return int(i);
    for (size_t i = 0; i < substances_.size(); ++i)
        if (substances_[i].formulaText == key) return int(i);
    return -1;
}

bool Chemistry::parseSide(const std::string& side, std::vector<std::pair<int, int>>& out, std::string* error) const {
    size_t start = 0;
    while (start <= side.size()) {
        size_t plus = side.find(" + ", start);
        std::string t = trim(side.substr(start, plus == std::string::npos ? std::string::npos : plus - start));
        if (t.empty()) { if (error) *error = "empty term"; return false; }
        int coeff = 0;
        size_t i = 0;
        while (i < t.size() && t[i] >= '0' && t[i] <= '9') coeff = coeff * 10 + (t[i++] - '0');
        if (i == 0) coeff = 1;
        std::string name = trim(t.substr(i));
        int s = findSubstance(name);
        if (s < 0 || coeff <= 0) { if (error) *error = "unknown substance: " + name; return false; }
        out.emplace_back(s, coeff);
        if (plus == std::string::npos) break;
        start = plus + 3;
    }
    return !out.empty();
}

bool Chemistry::parseEquation(const std::string& text, const char* arrow, std::vector<std::pair<int, int>>& lhs,
                              std::vector<std::pair<int, int>>& rhs, double& deltaH, std::string* error) const {
    const size_t at = text.find(arrow), len = std::strlen(arrow);
    if (at == std::string::npos) { if (error) *error = std::string("no '") + arrow + "'"; return false; }
    if (!parseSide(text.substr(0, at), lhs, error) || !parseSide(text.substr(at + len), rhs, error)) return false;
    // every element must appear the same number of times on both sides
    std::vector<int> net(size_t(kElementCount), 0);
    int charge = 0;
    for (const auto& p : lhs) {
        charge += substances_[size_t(p.first)].charge * p.second;
        for (const auto& a : substances_[size_t(p.first)].formula) net[size_t(a.first)] += a.second * p.second;
    }
    for (const auto& p : rhs) {
        charge -= substances_[size_t(p.first)].charge * p.second;
        for (const auto& a : substances_[size_t(p.first)].formula) net[size_t(a.first)] -= a.second * p.second;
    }
    for (int e = 0; e < kElementCount; ++e)
        if (net[size_t(e)] != 0) {
            if (error) *error = std::string("not balanced in ") + kElements[e].symbol;
            return false;
        }
    if (charge != 0) { if (error) *error = "not balanced in charge"; return false; }
    deltaH = 0;
    for (const auto& p : rhs) deltaH += p.second * substances_[size_t(p.first)].hf;   // Hess's law
    for (const auto& p : lhs) deltaH -= p.second * substances_[size_t(p.first)].hf;
    return true;
}

int Chemistry::addParsed(Reaction&& r) {
    int id = int(reactions_.size());
    std::vector<int> key;
    for (const auto& p : r.reactants) { key.push_back(p.first); bySubstance_[size_t(p.first)].push_back(id); }
    std::sort(key.begin(), key.end());
    reactions_.push_back(std::move(r));
    index_.emplace_back(std::move(key), id);
    std::sort(index_.begin(), index_.end());
    return id;
}

int Chemistry::addReaction(const std::string& text, double A, double EaKJ, std::string* error) {
    Reaction r;
    r.text = text; r.A = A; r.Ea = EaKJ * 1000.0;
    if (!parseEquation(text, "->", r.reactants, r.products, r.deltaH, error)) return -1;
    return addParsed(std::move(r));
}

int Chemistry::addEquilibrium(const std::string& text, double log10K, std::string* error) {
    Equilibrium q;
    q.text = text; q.log10K = log10K;
    if (!std::isfinite(log10K)) { if (error) *error = "logK is not a number"; return -1; }
    if (!parseEquation(text, "<->", q.reactants, q.products, q.deltaH, error)) return -1;
    equilibria_.push_back(std::move(q));
    return int(equilibria_.size()) - 1;
}

namespace {
// Numbers of the text format. strtod depends on the locale, so this is written out: digits, point,
// exponent; '~' in front marks an estimate.
bool readNumber(const std::string& s, size_t& i, double& out, bool& estimate) {
    while (i < s.size() && s[i] == ' ') ++i;
    if (i < s.size() && s[i] == '~') { estimate = true; ++i; }
    double sign = 1;
    if (i < s.size() && (s[i] == '-' || s[i] == '+')) sign = s[i++] == '-' ? -1 : 1;
    double m = 0;
    int digits = 0, scale = 0;
    for (bool frac = false; i < s.size(); ++i) {
        if (s[i] == '.' && !frac) { frac = true; continue; }
        if (s[i] < '0' || s[i] > '9') break;
        if (digits < 17) { m = m * 10 + (s[i] - '0'); scale -= frac; } else scale += !frac;
        ++digits;
    }
    if (digits == 0) return false;
    if (i < s.size() && (s[i] == 'e' || s[i] == 'E')) {
        size_t j = i + 1;
        int es = 1, e = 0, n = 0;
        if (j < s.size() && (s[j] == '-' || s[j] == '+')) es = s[j++] == '-' ? -1 : 1;
        while (j < s.size() && s[j] >= '0' && s[j] <= '9' && n < 4) { e = e * 10 + (s[j++] - '0'); ++n; }
        if (n == 0) return false;
        scale += es * e;
        i = j;
    }
    if (scale > 300 || scale < -300) return false;
    double p = 1;
    for (int k = 0; k < (scale < 0 ? -scale : scale); ++k) p *= 10;
    out = sign * (scale < 0 ? m / p : m * p);
    return i >= s.size() || s[i] == ' ';
}
std::string word(const std::string& s, size_t& i) {
    while (i < s.size() && s[i] == ' ') ++i;
    size_t b = i;
    while (i < s.size() && s[i] != ' ') ++i;
    return s.substr(b, i - b);
}
}  // namespace

bool Chemistry::load(const std::string& text, std::string* error) {
    Chemistry out = *this;  // so that a mistake leaves nothing half done
    int number = 0;
    size_t at = 0;
    while (at < text.size()) {
        size_t end = text.find('\n', at);
        if (end == std::string::npos) end = text.size();
        std::string line = text.substr(at, end - at);
        at = end + 1;
        ++number;
        for (char& c : line) if (c == '\t' || c == '\r') c = ' ';
        line = trim(line);
        if (line.empty() || line[0] == '#') continue;
        std::string why;
        auto fail = [&](const std::string& s) { if (error) *error = "line " + std::to_string(number) + ": " + s; return false; };
        std::vector<std::string> f;
        for (size_t b = 0; b <= line.size();) {
            size_t e = line.find('|', b);
            if (e == std::string::npos) e = line.size();
            f.push_back(trim(line.substr(b, e - b)));
            b = e + 1;
        }
        size_t p = 0;
        const std::string kind = word(f[0], p), head = trim(f[0].substr(p));
        bool estimate = false;
        std::string source;
        if (kind == "substance") {
            if (f.size() < 5 || head.empty()) return fail("a substance needs: name | formula | phase | hf | cp");
            Phase phase;
            if (f[2] == "gas") phase = Phase::Gas;
            else if (f[2] == "liquid") phase = Phase::Liquid;
            else if (f[2] == "solid") phase = Phase::Solid;
            else if (f[2] == "aqueous") phase = Phase::Aqueous;
            else return fail("unknown phase: " + f[2]);
            for (const Substance& s : out.substances_) if (s.name == head) return fail("already known: " + head);
            double hf = 0, cp = 0, slope = 0;
            bool gotHf = false, gotCp = false;
            for (size_t k = 3; k < f.size(); ++k) {
                size_t i = 0;
                const std::string key = word(f[k], i);
                if (key == "hf") { if (!readNumber(f[k], i, hf, estimate)) return fail("bad hf"); gotHf = true; }
                else if (key == "cp") {
                    if (!readNumber(f[k], i, cp, estimate)) return fail("bad cp");
                    if (!trim(f[k].substr(i)).empty() && !readNumber(f[k], i, slope, estimate)) return fail("bad slope of cp");
                    gotCp = true;
                } else if (key == "source") source = trim(f[k].substr(i));
                else if (!key.empty()) return fail("unknown field: " + key);
            }
            if (!gotHf || !gotCp) return fail("hf or cp is missing");
            if (slope < 0 || (cp <= 0 && phase != Phase::Aqueous)) return fail("cp must be positive and must not fall with the temperature");
            const int id = out.addSubstance(head, f[1], hf, cp, phase);
            if (id < 0) return fail("bad formula: " + f[1]);
            Substance& s = out.substances_[size_t(id)];
            s.cpSlope = slope; s.estimate = estimate; s.source = source;
        } else if (kind == "reaction" || kind == "surface") {
            Reaction r;
            r.text = head;
            r.kinetic = false;
            r.surface = kind == "surface";
            r.A = 0;
            if (!out.parseEquation(head, "->", r.reactants, r.products, r.deltaH, &why)) return fail(why);
            for (size_t k = 1; k < f.size(); ++k) {
                size_t i = 0;
                const std::string key = word(f[k], i);
                double v = 0;
                if (key == "source") { source = trim(f[k].substr(i)); continue; }
                if (key == "order") {
                    while (!trim(f[k].substr(i)).empty()) {
                        const std::string who = word(f[k], i);
                        const int s = out.findSubstance(who);
                        if (s < 0) return fail("unknown substance in order: " + who);
                        if (!readNumber(f[k], i, v, estimate) || v < -4 || v > 4) return fail("bad order of " + who);
                        r.orders.emplace_back(s, v);
                    }
                    continue;
                }
                if (key.empty()) continue;
                if (!readNumber(f[k], i, v, estimate)) return fail("bad number after " + key);
                if (key == "A") { r.A = v; r.kinetic = true; }
                else if (key == "Ea") r.Ea = v * 1000;
                else if (key == "n") r.n = v;
                else if (key == "ignite") r.ignition = v;
                else if (key == "time") r.burnTime = v;
                else if (key == "speed") r.flameSpeed = v;
                else return fail("unknown field: " + key);
                if (v < 0 && key != "n") return fail(key + " must not be negative");
            }
            if (!r.kinetic && r.ignition <= 0) return fail("a reaction needs A and Ea, or ignite");
            r.estimate = estimate; r.source = source;
            out.addParsed(std::move(r));
        } else if (kind == "equilibrium") {
            double logK = 0;
            bool got = false;
            for (size_t k = 1; k < f.size(); ++k) {
                size_t i = 0;
                const std::string key = word(f[k], i);
                if (key == "source") source = trim(f[k].substr(i));
                else if (key == "logK") { if (!readNumber(f[k], i, logK, estimate)) return fail("bad logK"); got = true; }
                else if (!key.empty()) return fail("unknown field: " + key);
            }
            if (!got) return fail("logK is missing");
            const int id = out.addEquilibrium(head, logK, &why);
            if (id < 0) return fail(why);
            out.equilibria_[size_t(id)].estimate = estimate;
            out.equilibria_[size_t(id)].source = source;
        } else return fail("unknown word: " + kind);
    }
    *this = std::move(out);
    return true;
}

std::string Chemistry::balance(const std::string& text) const {
    size_t arrow = text.find("->");
    if (arrow == std::string::npos) return "";
    std::vector<std::pair<int, int>> lhs, rhs;
    if (!parseSide(text.substr(0, arrow), lhs, nullptr) || !parseSide(text.substr(arrow + 2), rhs, nullptr)) return "";
    size_t n = lhs.size() + rhs.size();
    if (n > 6) return "";
    std::vector<int> c(n, 1);
    const int kMax = 12;
    // smallest total first would need a sort; a plain odometer finds the smallest in
    // lexicographic order, then the common factor is removed
    for (;;) {
        std::vector<int> net(size_t(kElementCount), 0);
        for (size_t i = 0; i < n; ++i) {
            const auto& sp = i < lhs.size() ? lhs[i] : rhs[i - lhs.size()];
            int sign = i < lhs.size() ? 1 : -1;
            for (const auto& a : substances_[size_t(sp.first)].formula) net[size_t(a.first)] += sign * c[i] * a.second;
        }
        bool ok = true;
        for (int v : net) ok = ok && v == 0;
        if (ok) {
            int g = 0;
            for (int v : c) g = gcd(g, v);
            std::string out;
            for (size_t i = 0; i < n; ++i) {
                const auto& sp = i < lhs.size() ? lhs[i] : rhs[i - lhs.size()];
                if (i == lhs.size()) out += " -> ";
                else if (i > 0) out += " + ";
                int k = c[i] / g;
                if (k != 1) out += std::to_string(k) + " ";
                out += substances_[size_t(sp.first)].formulaText;
            }
            return out;
        }
        size_t d = 0;
        while (d < n && ++c[d] > kMax) c[d++] = 1;
        if (d == n) return "";
    }
}

int Chemistry::findReaction(const int* subs, int count) const {
    if (count <= 0 || count > 8) return -1;
    int key[8];
    for (int i = 0; i < count; ++i) {  // insertion sort on the stack: no allocation per lookup
        int v = subs[i], j = i;
        while (j > 0 && key[j - 1] > v) { key[j] = key[j - 1]; --j; }
        key[j] = v;
    }
    auto less = [&](const std::vector<int>& e) {  // e < key, lexicographic
        size_t n = e.size() < size_t(count) ? e.size() : size_t(count);
        for (size_t i = 0; i < n; ++i)
            if (e[i] != key[i]) return e[i] < key[i];
        return e.size() < size_t(count);
    };
    size_t lo = 0, hi = index_.size();
    while (lo < hi) {
        size_t mid = (lo + hi) / 2;
        if (less(index_[mid].first)) lo = mid + 1; else hi = mid;
    }
    if (lo == index_.size() || index_[lo].first.size() != size_t(count)) return -1;
    for (int i = 0; i < count; ++i)
        if (index_[lo].first[size_t(i)] != key[i]) return -1;
    return index_[lo].second;
}

double Chemistry::rateConstant(const Reaction& r, double T) {
    if (!(T > 0)) return 0.0;
    const double k = r.A * det::expd(-r.Ea / (kGasConstant * T));
    return r.n == 0 ? k : k * det::powd(T / kStandardT, r.n);
}

Chemistry Chemistry::standard() {
    Chemistry c;
    using P = Phase;
    // name, formula, enthalpy of formation kJ/mol, heat capacity J/(mol K) - handbook values at 298 K, rounded
    c.addSubstance("hydrogen", "H2", 0, 28.8, P::Gas);
    c.addSubstance("oxygen", "O2", 0, 29.4, P::Gas);
    c.addSubstance("nitrogen", "N2", 0, 29.1, P::Gas);
    c.addSubstance("steam", "H2O", -241.8, 33.6, P::Gas);
    c.addSubstance("carbon dioxide", "CO2", -393.5, 37.1, P::Gas);
    c.addSubstance("carbon monoxide", "CO", -110.5, 29.1, P::Gas);
    c.addSubstance("methane", "CH4", -74.8, 35.7, P::Gas);
    c.addSubstance("carbon", "C", 0, 8.5, P::Solid);
    c.addSubstance("iron", "Fe", 0, 25.1, P::Solid);
    c.addSubstance("rust", "Fe2O3", -824.2, 103.9, P::Solid);
    c.addSubstance("aluminium", "Al", 0, 24.2, P::Solid);
    c.addSubstance("alumina", "Al2O3", -1675.7, 79.0, P::Solid);
    c.addSubstance("magnesium", "Mg", 0, 24.9, P::Solid);
    c.addSubstance("magnesia", "MgO", -601.6, 37.2, P::Solid);
    c.addSubstance("limestone", "CaCO3", -1206.9, 81.9, P::Solid);
    c.addSubstance("quicklime", "CaO", -634.9, 42.1, P::Solid);
    c.addSubstance("sulfur", "S", 0, 22.6, P::Solid);
    c.addSubstance("sulfur dioxide", "SO2", -296.8, 39.9, P::Gas);
    c.addSubstance("sodium", "Na", 0, 28.2, P::Solid);
    c.addSubstance("chlorine", "Cl2", 0, 33.9, P::Gas);
    c.addSubstance("salt", "NaCl", -411.2, 50.5, P::Solid);
    c.addSubstance("uranium", "U", 0, 27.7, P::Solid);
    c.addSubstance("uranium dioxide", "UO2", -1085.0, 63.6, P::Solid);
    // Rate parameters are game values chosen so that things ignite at believable
    // temperatures; they are not measured kinetics.
    c.addReaction("2 H2 + O2 -> 2 H2O", 1e9, 75);
    c.addReaction("CH4 + 2 O2 -> CO2 + 2 H2O", 1e9, 100);
    c.addReaction("C + O2 -> CO2", 1e7, 120);
    c.addReaction("2 CO + O2 -> 2 CO2", 1e8, 90);
    c.addReaction("4 Fe + 3 O2 -> 2 Fe2O3", 1e-2, 40);
    c.addReaction("2 Al + Fe2O3 -> Al2O3 + 2 Fe", 1e8, 150);
    c.addReaction("2 Mg + O2 -> 2 MgO", 1e8, 110);
    c.addReaction("CaCO3 -> CaO + CO2", 1e10, 200);
    c.addReaction("S + O2 -> SO2", 1e7, 100);
    c.addReaction("2 Na + Cl2 -> 2 NaCl", 1e6, 30);
    c.addReaction("U + O2 -> UO2", 1e5, 70);
    return c;
}

// ---------------------------------------------------------------- RateTable

RateTable::RateTable(const Chemistry& c, double tMin, double tMax, int points) : points_(points) {
    invMax_ = 1.0 / tMin;
    invMin_ = 1.0 / tMax;
    scale_ = double(points - 1) / (invMax_ - invMin_);
    table_.resize(size_t(c.reactionCount()) * size_t(points));
    for (int r = 0; r < c.reactionCount(); ++r)
        for (int i = 0; i < points; ++i) {
            double inv = invMin_ + double(i) / scale_;
            table_[size_t(r) * size_t(points) + size_t(i)] = c.reaction(r).A * det::expd(-c.reaction(r).Ea / kGasConstant * inv)
                                                              * (c.reaction(r).n == 0 ? 1.0 : det::powd(1.0 / (inv * kStandardT), c.reaction(r).n));
        }
}

double RateTable::k(int reaction, double T) const {
    if (!(T > 0)) return 0.0;
    double x = (1.0 / T - invMin_) * scale_;
    if (x < 0) x = 0;
    if (x > points_ - 1) x = points_ - 1;
    int i = int(x);
    if (i > points_ - 2) i = points_ - 2;
    double f = x - i;
    const double* row = &table_[size_t(reaction) * size_t(points_)];
    return row[i] + f * (row[i + 1] - row[i]);
}

// ---------------------------------------------------------------- Mixture

double Mixture::mass() const {
    double m = 0;
    for (size_t i = 0; i < moles_.size(); ++i) m += moles_[i] * chem_->substance(int(i)).molarMass;
    return m * 1e-3;
}
double Mixture::elementMoles(int el) const {
    double n = 0;
    for (size_t i = 0; i < moles_.size(); ++i)
        for (const auto& a : chem_->substance(int(i)).formula)
            if (a.first == el) n += moles_[i] * a.second;
    return n;
}
double Mixture::heatCapacity() const {
    double c = 0;
    for (size_t i = 0; i < moles_.size(); ++i) {
        const Substance& s = chem_->substance(int(i));
        c += moles_[i] * (s.cpSlope == 0 ? s.cp : s.cp + s.cpSlope * (T_ - kStandardT));
    }
    return c;
}
double Mixture::enthalpy() const {
    double h = 0;
    for (size_t i = 0; i < moles_.size(); ++i) {
        const Substance& s = chem_->substance(int(i));
        h += moles_[i] * (s.hf + (s.cpSlope == 0 ? s.cp * (T_ - kStandardT) : sensible(s.cp, s.cpSlope, T_)));
    }
    return h;
}
// H = F + a t + b t^2 / 2 with t = T - 298.15, solved exactly for t.
void Mixture::settle(double H) {
    double a = 0, b = 0, formation = 0;
    for (size_t i = 0; i < moles_.size(); ++i) {
        const Substance& s = chem_->substance(int(i));
        a += moles_[i] * s.cp;
        b += moles_[i] * s.cpSlope;
        formation += moles_[i] * s.hf;
    }
    if (!(a > 0)) return;
    if (b == 0) { T_ = kStandardT + (H - formation) / a; return; }
    const double e = H - formation, d = a * a + 2 * b * e;
    T_ = kStandardT + 2 * e / (a + std::sqrt(d > 0 ? d : 0));
}
void Mixture::addHeat(double joules) {
    bool flat = true;
    for (size_t i = 0; i < moles_.size() && flat; ++i) flat = moles_[i] == 0 || chem_->substance(int(i)).cpSlope == 0;
    if (!flat) { settle(enthalpy() + joules); return; }
    double c = heatCapacity();
    if (c > 0) T_ += joules / c;
}

double Mixture::step(double dt, const RateTable* table) {
    double H = enthalpy(), released = 0;
    for (int ri = 0; ri < chem_->reactionCount(); ++ri) {
        const Reaction& r = chem_->reaction(ri);
        if (!r.kinetic || r.surface) continue;
        // scarcest reactant: how many moles of reaction can still happen
        double limit = 1e300;
        bool present = true;
        for (const auto& p : r.reactants) {
            double n = moles_[size_t(p.first)];
            if (!(n > 0)) { present = false; break; }
            limit = std::min(limit, n / p.second);
        }
        if (!present) continue;
        double k = table ? table->k(ri, T_) : Chemistry::rateConstant(r, T_);
        double rate = k;  // mass action on concentrations, mol/m^3
        if (r.orders.empty()) {
            for (const auto& p : r.reactants) {
                double conc = moles_[size_t(p.first)] / volume_;
                for (int e = 0; e < p.second; ++e) rate *= conc;
            }
        } else {
            for (const auto& o : r.orders) {  // a negative order must not blow up at the end
                const double conc = moles_[size_t(o.first)] / volume_;
                rate *= det::powd(o.second < 0 ? std::max(conc, kLeastConcentration) : conc, o.second);
            }
        }
        double xi = std::min(rate * volume_ * dt, limit);
        if (!(xi > 0)) continue;
        for (const auto& p : r.reactants) {
            double& n = moles_[size_t(p.first)];
            n -= xi * p.second;
            if (n < 0) n = 0;
        }
        for (const auto& p : r.products) moles_[size_t(p.first)] += xi * p.second;
        released -= xi * r.deltaH;
    }
    settle(H);  // temperature from the conserved enthalpy with the new composition
    return released;
}

double Mixture::run(int reaction, double extent, double joules) {
    if (reaction < 0 || reaction >= chem_->reactionCount()) return 0;
    const Reaction& r = chem_->reaction(reaction);
    const double H = enthalpy() + (joules == joules ? joules : 0);
    double xi = extent > 0 ? extent : 0;
    for (const auto& p : r.reactants) xi = std::min(xi, moles_[size_t(p.first)] / p.second);
    if (xi > 0) {
        for (const auto& p : r.reactants) { double& n = moles_[size_t(p.first)]; n -= xi * p.second; if (n < 0) n = 0; }
        for (const auto& p : r.products) moles_[size_t(p.first)] += xi * p.second;
    } else xi = 0;
    settle(H);
    return xi;
}
namespace {
int reactionByText(const Chemistry& c, const char* text) {
    for (int i = 0; i < c.reactionCount(); ++i) if (c.reaction(i).text == text) return i;
    return -1;
}
}  // namespace
double Mixture::electrolyse(double coulombs, double volts) {
    if (!(coulombs > 0) || !(volts >= 0)) return 0;
    const int r = reactionByText(*chem_, "2 water -> 2 H2 + O2");
    return 2 * run(r, coulombs / (4 * kFaraday), volts * coulombs);
}
double Mixture::photosynthesise(double light, double efficiency) {
    if (!(light > 0) || !(efficiency >= 0) || efficiency > 1) return 0;
    const int r = reactionByText(*chem_, "6 CO2 + 6 water -> C6H12O6 + 6 O2");
    if (r < 0) return 0;
    return 6 * run(r, light * efficiency / chem_->reaction(r).deltaH, light);
}

double Mixture::waterLitres() const {
    const int w = chem_->findSubstance("water");
    return w < 0 ? 0 : moles_[size_t(w)] * chem_->substance(w).molarMass / 997.0;  // 997 g/l at 25 C
}
double Mixture::pH() const {
    const int h = chem_->findSubstance("H+");
    const double V = waterLitres();
    if (h < 0 || !(V > 0) || !(moles_[size_t(h)] > 0)) return 7;
    return -det::logd(moles_[size_t(h)] / V) / 2.302585092994045684;
}
double Mixture::chargeMoles() const {
    double q = 0;
    for (size_t i = 0; i < moles_.size(); ++i) q += moles_[i] * chem_->substance(int(i)).charge;
    return q;
}

// One move at a time: ln Q grows with the extent, so its root is found by halving. Moves are the
// equilibria and also sums and differences of two and three of them that cancel a shared dissolved
// substance (acetic acid + OH- <-> acetate + water): going through a trace of H+ one equilibrium at
// a time would take for ever. Sweeps are repeated until nothing moves.
int Mixture::equilibrate() {
    const double V = waterLitres();
    if (!(V > 0) || chem_->equilibriumCount() == 0) return 0;
    const double H = enthalpy();
    double total = 0;
    for (double n : moles_) total += n;

    struct Move { std::vector<std::pair<int, int>> net; double lnK; };  // products positive
    std::vector<Move> moves;
    for (int e = 0; e < chem_->equilibriumCount(); ++e) {
        const Equilibrium& q = chem_->equilibrium(e);
        Move m{{}, q.log10K * 2.302585092994045684 - q.deltaH / kGasConstant * (1.0 / T_ - 1.0 / kStandardT)};
        for (const auto& p : q.reactants) m.net.emplace_back(p.first, -p.second);
        for (const auto& p : q.products) m.net.emplace_back(p.first, p.second);
        moves.push_back(std::move(m));
    }
    const size_t basic = moves.size();
    size_t begin = 0;
    for (int depth = 0; depth < 2; ++depth) {
        const size_t end = moves.size();
        for (size_t i = begin; i < end; ++i)
            for (size_t j = depth == 0 ? i + 1 : 0; j < basic; ++j) {
                int factor = 0;
                for (const auto& p : moves[i].net)
                    for (const auto& r : moves[j].net)
                        if (p.first == r.first && chem_->substance(p.first).phase == Phase::Aqueous && std::abs(p.second) == std::abs(r.second)) factor = p.second == r.second ? -1 : 1;
                if (factor == 0) continue;
                Move m = moves[i];
                m.lnK += factor * moves[j].lnK;
                for (const auto& r : moves[j].net) {
                    bool found = false;
                    for (auto& p : m.net) if (p.first == r.first) { p.second += factor * r.second; found = true; }
                    if (!found) m.net.emplace_back(r.first, factor * r.second);
                }
                m.net.erase(std::remove_if(m.net.begin(), m.net.end(), [](const std::pair<int, int>& p) { return p.second == 0; }), m.net.end());
                bool known = m.net.empty();
                std::sort(m.net.begin(), m.net.end());
                for (size_t k = basic; k < moves.size() && !known; ++k) {
                    known = moves[k].net == m.net;
                    if (!known && moves[k].net.size() == m.net.size()) {
                        known = true;
                        for (size_t t = 0; t < m.net.size() && known; ++t) known = moves[k].net[t].first == m.net[t].first && moves[k].net[t].second == -m.net[t].second;
                    }
                }
                if (!known && moves.size() < 200) moves.push_back(std::move(m));
            }
        begin = end;
    }

    int sweeps = 0;
    while (sweeps < 200) {
        ++sweeps;
        double moved = 0;  // the largest relative change of a dissolved amount
        for (const Move& q : moves) {
            double lo = -1e300, hi = 1e300;
            for (const auto& p : q.net) {
                const double x = moles_[size_t(p.first)] / std::abs(p.second);
                if (p.second < 0) hi = std::min(hi, x); else lo = std::max(lo, -x);
            }
            if (!(hi > lo) || hi > 1e299 || lo < -1e299) continue;
            auto above = [&](double xi) {
                double s = 0;
                for (const auto& p : q.net) {
                    const Phase ph = chem_->substance(p.first).phase;
                    if (ph == Phase::Solid || ph == Phase::Liquid) continue;
                    const double n = moles_[size_t(p.first)] + xi * p.second;
                    const double a = ph == Phase::Gas ? n * kGasConstant * T_ / volume_ / 101325.0 : n / V;
                    s += p.second * (a > 1e-300 ? det::logd(a) : -690.0);
                }
                return s - q.lnK;
            };
            double a = lo, b = hi;
            const double now = above(0);
            if (now < 0) a = 0; else b = 0;
            // next to zero first: most moves are tiny once the balance is near
            for (double r = 1e-12 * total; r < total; r *= 100) {
                if (now < 0 && r < b) { if (above(r) < 0) a = r; else { b = r; break; } }
                if (now >= 0 && -r > a) { if (above(-r) > 0) b = -r; else { a = -r; break; } }
            }
            for (int k = 0; k < 200; ++k) {
                const double m = 0.5 * (a + b);
                if (m <= a || m >= b) break;
                if (above(m) < 0) a = m; else b = m;
            }
            const double xi = 0.5 * (a + b);
            for (const auto& p : q.net) {
                double& n = moles_[size_t(p.first)];
                if (chem_->substance(p.first).phase == Phase::Aqueous && n > 1e-20 * total) moved = std::max(moved, std::fabs(xi * p.second) / n);
                n += xi * p.second;
                if (n < 0) n = 0;
            }
        }
        if (moved <= 1e-9) break;
    }
    settle(H);
    return sweeps;
}

uint64_t Mixture::stateHash() const {
    StateHash h;
    auto f64 = [&](double v) { uint64_t b; std::memcpy(&b, &v, 8); h.u64(b); };
    for (double n : moles_) f64(n);
    f64(T_);
    return h.value();
}

}  // namespace d3::chem
