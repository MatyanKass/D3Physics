// Chemistry speed: rate constants by formula and by table, reaction lookup, mixture step.
#include <chrono>
#include <cstdio>

#include "d3/physics/chem.h"

using namespace d3::chem;
using Clock = std::chrono::steady_clock;

int main() {
    Chemistry c = Chemistry::standard();
    RateTable table(c);
    const int n = 2000000;
    double sink = 0;
    auto t0 = Clock::now();
    for (int i = 0; i < n; ++i) sink += Chemistry::rateConstant(c.reaction(i % c.reactionCount()), 300.0 + (i % 2000));
    double exact = std::chrono::duration<double, std::nano>(Clock::now() - t0).count() / n;
    t0 = Clock::now();
    for (int i = 0; i < n; ++i) sink += table.k(i % c.reactionCount(), 300.0 + (i % 2000));
    double tab = std::chrono::duration<double, std::nano>(Clock::now() - t0).count() / n;
    int pair[2] = {c.findSubstance("O2"), c.findSubstance("H2")};
    long found = 0;
    t0 = Clock::now();
    for (int i = 0; i < n; ++i) found += c.findReaction(pair, 2);
    double look = std::chrono::duration<double, std::nano>(Clock::now() - t0).count() / n;
    Mixture m(c, 1.0, 900.0);
    m.add(c.findSubstance("H2"), 2); m.add(c.findSubstance("O2"), 3); m.add(c.findSubstance("CH4"), 1); m.add(c.findSubstance("Fe"), 1);
    t0 = Clock::now();
    for (int i = 0; i < 200000; ++i) m.step(1e-6);
    double step = std::chrono::duration<double, std::nano>(Clock::now() - t0).count() / 200000;
    std::printf("rate constant, formula: %.1f ns\nrate constant, table:   %.1f ns\nfind reaction by pair:  %.1f ns\nmixture step (%d reactions, %d substances): %.1f ns\n(%g %ld)\n",
                exact, tab, look, c.reactionCount(), c.substanceCount(), step, sink, found);
    return 0;
}
