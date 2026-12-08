// Electricity: circuit laws, parts, logic blocks, microcontroller.
#include <cinttypes>
#include <cmath>

#include "check.h"
#include "d3/physics/elec.h"

using namespace d3::elec;

int main() {
    // 1. Ohm's law and Joule heat: 9 V across 3 ohm -> 3 A, 27 W.
    {
        Circuit c;
        int n = c.addNode();
        int bat = c.battery(Circuit::kGround, n, 9.0, 1e-6);
        int r = c.resistor(n, Circuit::kGround, 3.0);
        CHECK(c.solve(), "solve failed");
        CHECK(std::fabs(c.current(r) - 3.0) < 1e-5 && std::fabs(c.power(r) - 27.0) < 1e-4, "Ohm: %g A, %g W", c.current(r), c.power(r));
        CHECK(std::fabs(c.current(bat) - c.current(r)) < 1e-6, "battery current %g A", c.current(bat));
    }
    // 2. Voltage divider 1k + 3k on 10 V -> 7.5 V; battery with internal resistance sags.
    {
        Circuit c;
        int top = c.addNode(), mid = c.addNode();
        c.battery(Circuit::kGround, top, 10.0, 1e-6);
        c.resistor(top, mid, 1000.0);
        c.resistor(mid, Circuit::kGround, 3000.0);
        c.solve();
        CHECK(std::fabs(c.voltage(mid) - 7.5) < 1e-5, "divider: %g V", c.voltage(mid));
        Circuit s;
        int t = s.addNode();
        s.battery(Circuit::kGround, t, 12.0, 1.0);
        s.resistor(t, Circuit::kGround, 5.0);
        s.solve();
        CHECK(std::fabs(s.voltage(t) - 10.0) < 1e-9, "loaded battery: %g V at the terminals, expected 12 * 5/6 = 10", s.voltage(t));
    }
    // 3. Wheatstone bridge: balanced -> no current through the bridge; unbalanced -> the
    //    textbook value. Energy: everything the battery delivers becomes heat.
    {
        Circuit c;
        int top = c.addNode(), l = c.addNode(), r = c.addNode();
        c.battery(Circuit::kGround, top, 10.0, 0.5);
        c.resistor(top, l, 100); c.resistor(l, Circuit::kGround, 200);
        c.resistor(top, r, 300);
        int r4 = c.resistor(r, Circuit::kGround, 600);
        int bridge = c.resistor(l, r, 50);
        c.solve();
        CHECK(std::fabs(c.current(bridge)) < 1e-9, "balanced bridge carries %g A", c.current(bridge));
        c.setResistance(r4, 300);
        c.solve();
        CHECK(std::fabs(c.current(bridge)) > 1e-3, "unbalanced bridge carries no current");
        // Kirchhoff by hand at node l: currents in = currents out
        double in = (c.voltage(top) - c.voltage(l)) / 100, out = c.voltage(l) / 200 + (c.voltage(l) - c.voltage(r)) / 50;
        CHECK(std::fabs(in - out) < 1e-9, "Kirchhoff's current law broken by %g A", in - out);
        CHECK(std::fabs(c.heatPower() - c.sourcePower()) < 1e-9 * c.sourcePower(), "energy: battery gives %g W, heat is %g W", c.sourcePower(), c.heatPower());
    }
    // 4. LED on 5 V through 150 ohm: (5 - 2) / (150 + 1) A; reversed: dark, no current.
    {
        Circuit c;
        int v = c.addNode(), a = c.addNode();
        c.battery(Circuit::kGround, v, 5.0, 1e-6);
        c.resistor(v, a, 150.0);
        int led = c.led(a, Circuit::kGround, 2.0, 1.0);
        c.solve();
        CHECK(c.isOn(led) && std::fabs(c.current(led) - 3.0 / 151.0) < 1e-8, "LED: %g A, expected %g", c.current(led), 3.0 / 151.0);
        Circuit rv;
        int v2 = rv.addNode(), a2 = rv.addNode();
        rv.battery(Circuit::kGround, v2, 5.0, 1e-6);
        rv.resistor(v2, a2, 150.0);
        int led2 = rv.led(Circuit::kGround, a2, 2.0, 1.0);
        rv.solve();
        CHECK(!rv.isOn(led2) && rv.current(led2) == 0.0, "reversed LED conducts %g A", rv.current(led2));
        Circuit low;
        int v3 = low.addNode(), a3 = low.addNode();
        low.battery(Circuit::kGround, v3, 1.5, 1e-6);
        low.resistor(v3, a3, 150.0);
        int led3 = low.led(a3, Circuit::kGround, 2.0, 1.0);
        low.solve();
        CHECK(!low.isOn(led3), "LED lit below its forward voltage");
    }
    // 5. 5 V regulator: 12 V in, 100 ohm load -> 5 V, 50 mA, 0.35 W of heat in the regulator;
    //    with 5.5 V in (less than 5 + dropout) the output is off.
    {
        Circuit c;
        int in = c.addNode(), out = c.addNode();
        int bat = c.battery(Circuit::kGround, in, 12.0, 1e-6);
        int reg = c.regulator(in, out, Circuit::kGround, 5.0, 1.0);
        int load = c.resistor(out, Circuit::kGround, 100.0);
        c.solve();
        CHECK(c.isOn(reg) && std::fabs(c.voltage(out) - 5.0) < 1e-3, "regulator output %g V", c.voltage(out));
        CHECK(std::fabs(c.current(load) - 0.05) < 1e-5 && std::fabs(c.current(bat) - 0.05) < 1e-5, "regulator: load %g A, battery %g A", c.current(load), c.current(bat));
        CHECK(std::fabs(c.power(reg) - 0.35) < 1e-3, "regulator heat %g W, expected (12 - 5) * 0.05 = 0.35", c.power(reg));
        CHECK(std::fabs(c.heatPower() - c.sourcePower()) < 1e-6, "regulator energy balance: %g vs %g W", c.heatPower(), c.sourcePower());
        c.setBattery(bat, 5.5);
        c.solve();
        CHECK(!c.isOn(reg) && std::fabs(c.voltage(out)) < 1e-6, "regulator works below its dropout: %g V", c.voltage(out));
    }
    // 6. Fuse: holds at 0.9 A, opens at 1.2 A and stays open.
    {
        Circuit c;
        int v = c.addNode(), m = c.addNode();
        int bat = c.battery(Circuit::kGround, v, 9.0, 1e-6);
        int f = c.fuse(v, m, 1.0, 0.01);
        int load = c.resistor(m, Circuit::kGround, 10.0);
        c.solve();
        CHECK(c.isOn(f) && std::fabs(c.current(load) - 9.0 / 10.01) < 1e-6, "fuse at 0.9 A: %g A", c.current(load));
        c.setBattery(bat, 12.0);
        c.solve();
        CHECK(!c.isOn(f) && std::fabs(c.current(load)) < 1e-9, "fuse did not open at 1.2 A");
        c.setBattery(bat, 1.0);
        c.solve();
        CHECK(!c.isOn(f), "a blown fuse healed");
    }
    // 7. Gates: full truth tables.
    {
        Logic l;
        int a = l.input(), b = l.input();
        int o[8] = {l.gate(Gate::And, a, b), l.gate(Gate::Or, a, b), l.gate(Gate::Xor, a, b), l.gate(Gate::Nand, a, b),
                    l.gate(Gate::Nor, a, b), l.gate(Gate::Xnor, a, b), l.gate(Gate::Not, a), l.gate(Gate::Buffer, a)};
        const int truth[4][8] = {{0, 0, 0, 1, 1, 1, 1, 0}, {0, 1, 1, 1, 0, 0, 0, 1}, {0, 1, 1, 1, 0, 0, 1, 0}, {1, 1, 0, 0, 0, 1, 0, 1}};
        for (int ab = 0; ab < 4; ++ab) {
            l.set(a, uint16_t(ab & 1)); l.set(b, uint16_t(ab >> 1));
            l.tick();
            for (int g = 0; g < 8; ++g) CHECK(l.get(o[g]) == truth[ab][g], "gate %d for a=%d b=%d gives %d", g, ab & 1, ab >> 1, l.get(o[g]));
        }
    }
    // 8. A 4-bit adder built from gates adds all 256 pairs; the adder block agrees.
    {
        Logic l;
        int a[4], b[4], s[4];
        for (int i = 0; i < 4; ++i) { a[i] = l.input(); b[i] = l.input(); }
        int carry = l.input(0);
        for (int i = 0; i < 4; ++i) {
            int x = l.gate(Gate::Xor, a[i], b[i]);
            s[i] = l.gate(Gate::Xor, x, carry);
            carry = l.gate(Gate::Or, l.gate(Gate::And, a[i], b[i]), l.gate(Gate::And, x, carry));
        }
        int busA = l.input(), busB = l.input(), blockCarry = -1;
        int sum = l.adder(busA, busB, 4, &blockCarry);
        int wrong = 0;
        for (int x = 0; x < 16; ++x)
            for (int y = 0; y < 16; ++y) {
                for (int i = 0; i < 4; ++i) { l.set(a[i], uint16_t((x >> i) & 1)); l.set(b[i], uint16_t((y >> i) & 1)); }
                l.set(busA, uint16_t(x)); l.set(busB, uint16_t(y));
                l.run(12);  // the carry ripples through 4 stages of 3 gates
                int got = 0;
                for (int i = 0; i < 4; ++i) got |= l.get(s[i]) << i;
                got |= l.get(carry) << 4;
                int block = l.get(sum) | (l.get(blockCarry) << 4);
                wrong += got != x + y;
                wrong += block != x + y;
            }
        CHECK(wrong == 0, "adders: %d wrong sums out of 512", wrong);
    }
    // 9. Flip-flop, counter, shift register.
    {
        Logic l;
        int d = l.input(), clk = l.input(), rst = l.input();
        int q = l.dff(d, clk), cnt = l.counter(clk, rst, 3), sh = l.shiftRegister(d, clk, 4);
        auto pulse = [&] { l.set(clk, 1); l.tick(); l.set(clk, 0); l.tick(); };
        l.set(d, 1); l.tick();
        CHECK(l.get(q) == 0, "flip-flop changed without a clock edge");
        pulse();
        CHECK(l.get(q) == 1, "flip-flop did not take d on the edge");
        l.set(d, 0); l.run(3);
        CHECK(l.get(q) == 1, "flip-flop lost its value between edges");
        for (int i = 0; i < 4; ++i) pulse();
        CHECK(l.get(cnt) == 5, "counter after 5 edges: %d", l.get(cnt));
        for (int i = 0; i < 5; ++i) pulse();
        CHECK(l.get(cnt) == 2, "3-bit counter after 10 edges: %d (must wrap to 2)", l.get(cnt));
        l.set(rst, 1); l.tick(); l.set(rst, 0);
        CHECK(l.get(cnt) == 0, "counter reset");
        const int bits[4] = {1, 0, 1, 1};
        for (int bit : bits) { l.set(d, uint16_t(bit)); l.tick(); pulse(); }
        CHECK(l.get(sh) == 0b1011, "shift register holds %d, expected 1011b = 11", l.get(sh));
    }
    // 10. PWM: the share of high ticks equals duty / period.
    {
        Logic l;
        int duty = l.input(3);
        int out = l.pwm(10, duty);
        int high = 0;
        for (int i = 0; i < 1000; ++i) { l.tick(); high += l.get(out); }
        CHECK(high == 300, "PWM 3/10: %d high ticks of 1000", high);
        l.set(duty, 10); high = 0;
        for (int i = 0; i < 100; ++i) { l.tick(); high += l.get(out); }
        CHECK(high == 100, "PWM 10/10: %d high ticks of 100", high);
    }
    // 11. Microcontroller as a thermostat with hysteresis: heater on below 18, off above 22.
    //     Relay: its output closes a switch in a 12 V heater circuit.
    {
        Logic l;
        int temp = l.input(15);
        std::vector<Instr> prog = {
            {Op::LoadI, 1, 0, 0, 18},  // 0: r1 = low
            {Op::LoadI, 2, 0, 0, 22},  // 1: r2 = high
            {Op::In, 0, 0, 0, 0},      // 2: r0 = temperature
            {Op::Less, 3, 0, 1, 0},    // 3: r3 = t < low
            {Op::Jz, 3, 0, 0, 7},      // 4: not cold -> 7
            {Op::LoadI, 4, 0, 0, 1},   // 5: heater = 1
            {Op::Jmp, 0, 0, 0, 10},    // 6
            {Op::Less, 3, 2, 0, 0},    // 7: r3 = high < t
            {Op::Jz, 3, 0, 0, 10},     // 8: not hot -> 10
            {Op::LoadI, 4, 0, 0, 0},   // 9: heater = 0
            {Op::Out, 4, 0, 0, 0},     // 10: port 0 = heater
            {Op::Wait, 0, 0, 0, 0},    // 11
            {Op::Jmp, 0, 0, 0, 2},     // 12
        };
        int heater = l.mcu(prog, {temp}, 1);
        Circuit c;
        int v = c.addNode(), h = c.addNode();
        c.battery(Circuit::kGround, v, 12.0, 1e-6);
        int relay = c.switchPart(v, h, false);
        int coil = c.resistor(h, Circuit::kGround, 6.0);
        const int temps[] = {15, 17, 20, 23, 20, 19, 17, 20};
        const int want[] = {1, 1, 1, 0, 0, 0, 1, 1};
        for (int i = 0; i < 8; ++i) {
            l.set(temp, uint16_t(temps[i]));
            l.run(3);
            c.setSwitch(relay, l.get(heater) != 0);
            c.solve();
            CHECK(l.get(heater) == want[i], "thermostat at %d degrees: heater %d, expected %d", temps[i], l.get(heater), want[i]);
            double amps = 12.0 / (6.0 + 0.001 + 1e-6);  // heater + relay contact + battery
            double watts = want[i] ? amps * amps * 6.0 : 0.0;
            CHECK(std::fabs(c.power(coil) - watts) < 1e-6, "heater power %g W at %d degrees, expected %g", c.power(coil), temps[i], watts);
        }
        std::printf("logic hash: 0x%016" PRIx64 ", circuit hash: 0x%016" PRIx64 "\n", l.stateHash(), c.stateHash());
        const uint64_t goldenLogic = 0x4ab949262171fa43ULL, goldenCircuit = 0x8959cc0dbf8624e3ULL;
        CHECK(l.stateHash() == goldenLogic, "logic hash differs from golden");
        CHECK(c.stateHash() == goldenCircuit, "circuit hash differs from golden");
    }
    return finish("elec");
}
