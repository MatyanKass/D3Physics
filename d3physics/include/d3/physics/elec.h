// D3 Physics: electricity, two levels that work together.
//
//   Circuit - the analog level: nodes, resistors, batteries, LEDs, switches (relay
//             contacts), fuses and a linear voltage regulator ("5 V converter"). solve()
//             finds every node voltage and branch current by nodal analysis; each part
//             reports its current and the heat it produces (Joule: P = I^2 R), which is
//             what the heat field and the "wire melts" rule consume.
//   Logic   - the digital level: signals carry whole numbers (0/1 for a wire, wider for
//             a bus), blocks are evaluated once per tick from the values of the previous
//             tick (every block has a delay of one tick, so the result does not depend on
//             the order of evaluation): gates, flip-flop, counter, shift register, adder,
//             comparator, PWM generator, and a small programmable microcontroller.
//   A relay is the bridge: a Logic signal closes a Circuit switch.
//
// Honest limits: the circuit is direct current only (no capacitors, coils or transients);
// an LED is a threshold voltage plus a resistance, not an exponential diode; the
// regulator passes its output current straight from the input (a linear regulator) and
// has no current limit.
#pragma once

#include <cstdint>
#include <string>
#include <vector>

namespace d3::elec {

// ---------------------------------------------------------------- analog

class Circuit {
public:
    Circuit() { nodes_ = 1; }  // node 0 is ground, 0 V

    int addNode() { return nodes_++; }
    static constexpr int kGround = 0;

    // Every add* returns a part id for current() / power() / setters.
    int resistor(int a, int b, double ohms);
    // Battery: holds b at `volts` above a, with a small internal resistance.
    int battery(int minus, int plus, double volts, double internalOhms = 0.01);
    // LED / diode: conducts from anode to cathode once the forward voltage is exceeded.
    int led(int anode, int cathode, double forwardVolts = 2.0, double onOhms = 1.0);
    // Switch or relay contact.
    int switchPart(int a, int b, bool closed = false, double onOhms = 0.001);
    // Fuse or thin wire: opens for good when the current exceeds the rating.
    int fuse(int a, int b, double maxAmps, double ohms = 0.01);
    // Linear regulator: holds `out` at `volts` above `gnd` while `in` is at least
    // volts + dropout above `gnd`; otherwise the output is off.
    int regulator(int in, int out, int gnd, double volts = 5.0, double dropout = 1.0);

    void setSwitch(int part, bool closed);
    void setResistance(int part, double ohms);
    void setBattery(int part, double volts);

    // Solves the circuit. Returns false if it could not (should not happen: every node
    // has a tiny leak to ground, so the equations always have a solution).
    bool solve();

    double voltage(int node) const { return v_[size_t(node)]; }
    double current(int part) const { return parts_[size_t(part)].current; }   // A, a -> b (LED: anode -> cathode)
    double power(int part) const { return parts_[size_t(part)].power; }       // W turned into heat (battery: delivered)
    bool isOn(int part) const { return parts_[size_t(part)].on; }             // LED lit, switch closed, fuse intact, regulator working
    double heatPower() const;      // W, sum over everything that heats
    double sourcePower() const;    // W delivered by batteries
    int nodeCount() const { return nodes_; }
    int partCount() const { return int(parts_.size()); }
    uint64_t stateHash() const;

private:
    enum Kind { kResistor, kBattery, kLed, kSwitch, kFuse, kRegulator };
    struct Part {
        Kind kind;
        int a, b, c;        // c: regulator ground
        double r, volts, limit, dropout;
        bool on;
        double current = 0, power = 0;
    };
    std::vector<Part> parts_;
    std::vector<double> v_{0.0};
    int nodes_;
};

// ---------------------------------------------------------------- digital

enum class Gate { And, Or, Xor, Nand, Nor, Xnor, Not, Buffer };

// Microcontroller instructions: 8 registers r0..r7 of 16 bits, ports to the outside.
enum class Op : uint8_t {
    LoadI,  // r[a] = imm
    Mov,    // r[a] = r[b]
    In,     // r[a] = input port imm
    Out,    // output port imm = r[a]
    Add, Sub, And, Or, Xor,  // r[a] = r[b] op r[c]
    Less,   // r[a] = r[b] < r[c]
    Jmp,    // pc = imm
    Jz,     // if r[a] == 0: pc = imm
    Jnz,    // if r[a] != 0: pc = imm
    Wait,   // stop until the next tick
};
struct Instr {
    Op op;
    uint8_t a = 0, b = 0, c = 0;
    uint16_t imm = 0;
};

class Logic {
public:
    // A signal that nothing drives: an input you set(), or a constant.
    int input(uint16_t value = 0);
    void set(int signal, uint16_t value) { now_[size_t(signal)] = value; }
    uint16_t get(int signal) const { return now_[size_t(signal)]; }

    // Blocks. Each returns the id of its output signal.
    int gate(Gate g, int a, int b = -1);
    int dff(int d, int clock);                       // D flip-flop, takes d on the rising edge of clock
    int counter(int clock, int reset, int bits);     // counts rising edges, wraps at 2^bits
    int shiftRegister(int data, int clock, int bits);// shifts in data (bit 0) on every rising edge
    int adder(int a, int b, int bits, int* carryOut = nullptr);
    int less(int a, int b);                          // 1 if a < b
    int pwm(int periodTicks, int duty);              // 1 for `duty` ticks out of every period (duty is a signal)
    // Microcontroller: runs up to `instructionsPerTick` instructions per tick. Returns the
    // id of output port 0; ports are consecutive signals.
    int mcu(const std::vector<Instr>& program, const std::vector<int>& inputPorts, int outputPorts, int instructionsPerTick = 16);

    void tick();
    void run(int ticks) { for (int i = 0; i < ticks; ++i) tick(); }
    long ticks() const { return ticks_; }
    uint64_t stateHash() const;

private:
    enum Kind { kGate, kDff, kCounter, kShift, kAdder, kLess, kPwm, kMcu };
    struct Block {
        Kind kind;
        Gate gate = Gate::Buffer;
        int a = -1, b = -1, out = -1, out2 = -1;
        int bits = 1, period = 1;
        uint16_t state = 0, lastClock = 0;
        int mcu = -1;
    };
    struct Mcu {
        std::vector<Instr> program;
        std::vector<int> in;
        int firstOut = 0, outCount = 0, perTick = 16;
        uint16_t r[8] = {};
        uint16_t pc = 0;
    };
    int newSignal(uint16_t v = 0) { now_.push_back(v); return int(now_.size()) - 1; }
    std::vector<uint16_t> now_, next_;
    std::vector<Block> blocks_;
    std::vector<Mcu> mcus_;
    long ticks_ = 0;
};

}  // namespace d3::elec
