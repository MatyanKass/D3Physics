#include "d3/physics/elec.h"

#include <cmath>
#include <cstring>

#include "d3/core/hash.h"

namespace d3::elec {

// ---------------------------------------------------------------- Circuit

int Circuit::resistor(int a, int b, double ohms) { parts_.push_back({kResistor, a, b, 0, ohms, 0, 0, 0, true}); return int(parts_.size()) - 1; }
int Circuit::battery(int minus, int plus, double volts, double rs) { parts_.push_back({kBattery, minus, plus, 0, rs, volts, 0, 0, true}); return int(parts_.size()) - 1; }
int Circuit::led(int an, int cat, double vf, double ron) { parts_.push_back({kLed, an, cat, 0, ron, vf, 0, 0, false}); return int(parts_.size()) - 1; }
int Circuit::switchPart(int a, int b, bool closed, double ron) { parts_.push_back({kSwitch, a, b, 0, ron, 0, 0, 0, closed}); return int(parts_.size()) - 1; }
int Circuit::fuse(int a, int b, double maxAmps, double ohms) { parts_.push_back({kFuse, a, b, 0, ohms, 0, maxAmps, 0, true}); return int(parts_.size()) - 1; }
int Circuit::regulator(int in, int out, int gnd, double volts, double dropout) { parts_.push_back({kRegulator, in, out, gnd, 0.01, volts, 0, dropout, false}); return int(parts_.size()) - 1; }
void Circuit::setSwitch(int part, bool closed) { parts_[size_t(part)].on = closed; }
void Circuit::setResistance(int part, double ohms) { parts_[size_t(part)].r = ohms; }
void Circuit::setBattery(int part, double volts) { parts_[size_t(part)].volts = volts; }

bool Circuit::solve() {
    const int n = nodes_ - 1;  // unknowns: nodes 1..nodes_-1
    v_.assign(size_t(nodes_), 0.0);
    if (n <= 0) return true;
    std::vector<double> A(size_t(n) * size_t(n)), rhs(static_cast<size_t>(n)), x(static_cast<size_t>(n));
    auto at = [&](int r, int c) -> double& { return A[size_t(r - 1) * size_t(n) + size_t(c - 1)]; };
    // conductance g between a and b
    auto stampG = [&](int a, int b, double g) {
        if (a) at(a, a) += g;
        if (b) at(b, b) += g;
        if (a && b) { at(a, b) -= g; at(b, a) -= g; }
    };
    // a source that pushes current i out of node a and into node b
    auto stampI = [&](int a, int b, double i) {
        if (a) rhs[size_t(a - 1)] -= i;
        if (b) rhs[size_t(b - 1)] += i;
    };
    bool ok = true;
    // LEDs and regulators switch on or off depending on the answer: solve, re-decide, repeat.
    for (int pass = 0; pass < 12; ++pass) {
        std::fill(A.begin(), A.end(), 0.0);
        std::fill(rhs.begin(), rhs.end(), 0.0);
        for (int i = 1; i <= n; ++i) at(i, i) += 1e-12;  // leak to ground: floating nodes stay solvable
        for (const Part& p : parts_) {
            switch (p.kind) {
                case kResistor: stampG(p.a, p.b, 1.0 / p.r); break;
                case kBattery: stampG(p.a, p.b, 1.0 / p.r); stampI(p.a, p.b, p.volts / p.r); break;
                case kLed: if (p.on) { stampG(p.a, p.b, 1.0 / p.r); stampI(p.b, p.a, p.volts / p.r); } break;
                case kSwitch: case kFuse: if (p.on) stampG(p.a, p.b, 1.0 / p.r); break;
                case kRegulator:
                    if (p.on) {
                        // I = g (V_gnd + volts - V_out) flows from `in` to `out`
                        double g = 1.0 / p.r;
                        int in = p.a, out = p.b, gnd = p.c;
                        if (out) { at(out, out) += g; if (gnd) at(out, gnd) -= g; rhs[size_t(out - 1)] += g * p.volts; }
                        if (in) { if (out) at(in, out) -= g; if (gnd) at(in, gnd) += g; rhs[size_t(in - 1)] -= g * p.volts; }
                    }
                    break;
            }
        }
        // Gaussian elimination with partial pivoting (first largest pivot wins: deterministic)
        std::vector<double> M = A, y = rhs;
        ok = true;
        for (int c = 0; c < n && ok; ++c) {
            int piv = c;
            double best = std::fabs(M[size_t(c) * size_t(n) + size_t(c)]);
            for (int r = c + 1; r < n; ++r) {
                double v = std::fabs(M[size_t(r) * size_t(n) + size_t(c)]);
                if (v > best) { best = v; piv = r; }
            }
            if (best == 0) { ok = false; break; }
            if (piv != c) {
                for (int k = 0; k < n; ++k) std::swap(M[size_t(piv) * size_t(n) + size_t(k)], M[size_t(c) * size_t(n) + size_t(k)]);
                std::swap(y[size_t(piv)], y[size_t(c)]);
            }
            double d = M[size_t(c) * size_t(n) + size_t(c)];
            for (int r = c + 1; r < n; ++r) {
                double f = M[size_t(r) * size_t(n) + size_t(c)] / d;
                if (f == 0) continue;
                for (int k = c; k < n; ++k) M[size_t(r) * size_t(n) + size_t(k)] -= f * M[size_t(c) * size_t(n) + size_t(k)];
                y[size_t(r)] -= f * y[size_t(c)];
            }
        }
        if (!ok) break;
        for (int r = n - 1; r >= 0; --r) {
            double s = y[size_t(r)];
            for (int k = r + 1; k < n; ++k) s -= M[size_t(r) * size_t(n) + size_t(k)] * x[size_t(k)];
            x[size_t(r)] = s / M[size_t(r) * size_t(n) + size_t(r)];
        }
        for (int i = 1; i <= n; ++i) v_[size_t(i)] = x[size_t(i - 1)];
        // re-decide the switching parts
        bool changed = false;
        for (Part& p : parts_) {
            if (p.kind == kLed) {
                double vd = v_[size_t(p.a)] - v_[size_t(p.b)];
                bool want = p.on ? (vd - p.volts) > 0 : vd > p.volts;  // on: keeps conducting while current is forward
                if (want != p.on) { p.on = want; changed = true; }
            } else if (p.kind == kRegulator) {
                bool want = v_[size_t(p.a)] - v_[size_t(p.c)] >= p.volts + p.dropout;
                if (want != p.on) { p.on = want; changed = true; }
            }
        }
        if (!changed) break;
    }
    // currents and heat
    bool blown = false;
    for (Part& p : parts_) {
        double va = v_[size_t(p.a)], vb = v_[size_t(p.b)];
        p.current = 0; p.power = 0;
        switch (p.kind) {
            case kResistor: p.current = (va - vb) / p.r; p.power = p.current * p.current * p.r; break;
            case kBattery: p.current = (va + p.volts - vb) / p.r; p.power = p.volts * p.current - p.current * p.current * p.r; break;  // delivered to the circuit
            case kLed: if (p.on) { p.current = (va - vb - p.volts) / p.r; p.power = (va - vb) * p.current; } break;
            case kSwitch: if (p.on) { p.current = (va - vb) / p.r; p.power = p.current * p.current * p.r; } break;
            case kFuse:
                if (p.on) {
                    p.current = (va - vb) / p.r; p.power = p.current * p.current * p.r;
                    if (std::fabs(p.current) > p.limit) { p.on = false; blown = true; }
                }
                break;
            case kRegulator:
                if (p.on) { p.current = (v_[size_t(p.c)] + p.volts - vb) / p.r; p.power = (va - vb) * p.current; }
                break;
        }
    }
    if (blown) return solve();  // the circuit after the fuse has gone
    return ok;
}

double Circuit::heatPower() const {
    double s = 0;
    for (const Part& p : parts_) {
        if (p.kind == kBattery) s += p.current * p.current * p.r;  // internal resistance heats too
        else s += p.power;
    }
    return s;
}
double Circuit::sourcePower() const {
    double s = 0;
    for (const Part& p : parts_)
        if (p.kind == kBattery) s += p.volts * p.current;
    return s;
}
uint64_t Circuit::stateHash() const {
    StateHash h;
    for (double v : v_) { uint64_t b; std::memcpy(&b, &v, 8); h.u64(b); }
    for (const Part& p : parts_) h.u8(p.on ? 1 : 0);
    return h.value();
}

// ---------------------------------------------------------------- Logic

int Logic::input(uint16_t value) { return newSignal(value); }

int Logic::gate(Gate g, int a, int b) {
    Block k; k.kind = kGate; k.gate = g; k.a = a; k.b = b; k.out = newSignal();
    blocks_.push_back(k);
    return k.out;
}
int Logic::dff(int d, int clock) {
    Block k; k.kind = kDff; k.a = d; k.b = clock; k.out = newSignal();
    blocks_.push_back(k);
    return k.out;
}
int Logic::counter(int clock, int reset, int bits) {
    Block k; k.kind = kCounter; k.a = clock; k.b = reset; k.bits = bits; k.out = newSignal();
    blocks_.push_back(k);
    return k.out;
}
int Logic::shiftRegister(int data, int clock, int bits) {
    Block k; k.kind = kShift; k.a = data; k.b = clock; k.bits = bits; k.out = newSignal();
    blocks_.push_back(k);
    return k.out;
}
int Logic::adder(int a, int b, int bits, int* carryOut) {
    Block k; k.kind = kAdder; k.a = a; k.b = b; k.bits = bits; k.out = newSignal(); k.out2 = newSignal();
    blocks_.push_back(k);
    if (carryOut) *carryOut = k.out2;
    return k.out;
}
int Logic::less(int a, int b) {
    Block k; k.kind = kLess; k.a = a; k.b = b; k.out = newSignal();
    blocks_.push_back(k);
    return k.out;
}
int Logic::pwm(int periodTicks, int duty) {
    Block k; k.kind = kPwm; k.a = duty; k.period = periodTicks > 0 ? periodTicks : 1; k.out = newSignal();
    blocks_.push_back(k);
    return k.out;
}
int Logic::mcu(const std::vector<Instr>& program, const std::vector<int>& in, int outputPorts, int perTick) {
    Mcu m;
    m.program = program; m.in = in; m.outCount = outputPorts; m.perTick = perTick;
    m.firstOut = newSignal();
    for (int i = 1; i < outputPorts; ++i) newSignal();
    Block k; k.kind = kMcu; k.mcu = int(mcus_.size()); k.out = m.firstOut;
    mcus_.push_back(std::move(m));
    blocks_.push_back(k);
    return k.out;
}

void Logic::tick() {
    next_ = now_;  // undriven signals keep their value
    for (Block& k : blocks_) {
        uint16_t a = k.a >= 0 ? now_[size_t(k.a)] : 0, b = k.b >= 0 ? now_[size_t(k.b)] : 0;
        uint16_t mask = k.bits >= 16 ? 0xFFFF : uint16_t((1u << k.bits) - 1);
        switch (k.kind) {
            case kGate: {
                bool x = a != 0, y = b != 0, o = false;
                switch (k.gate) {
                    case Gate::And: o = x && y; break;
                    case Gate::Or: o = x || y; break;
                    case Gate::Xor: o = x != y; break;
                    case Gate::Nand: o = !(x && y); break;
                    case Gate::Nor: o = !(x || y); break;
                    case Gate::Xnor: o = x == y; break;
                    case Gate::Not: o = !x; break;
                    case Gate::Buffer: o = x; break;
                }
                next_[size_t(k.out)] = o ? 1 : 0;
                break;
            }
            case kDff:
                if (b && !k.lastClock) k.state = a ? 1 : 0;
                k.lastClock = b;
                next_[size_t(k.out)] = k.state;
                break;
            case kCounter:
                if (b) k.state = 0;  // reset wins
                else if (a && !k.lastClock) k.state = uint16_t((k.state + 1) & mask);
                k.lastClock = a;
                next_[size_t(k.out)] = k.state;
                break;
            case kShift:
                if (b && !k.lastClock) k.state = uint16_t(((k.state << 1) | (a ? 1 : 0)) & mask);
                k.lastClock = b;
                next_[size_t(k.out)] = k.state;
                break;
            case kAdder: {
                uint32_t s = uint32_t(a & mask) + uint32_t(b & mask);
                next_[size_t(k.out)] = uint16_t(s & mask);
                next_[size_t(k.out2)] = (s >> k.bits) & 1u;
                break;
            }
            case kLess: next_[size_t(k.out)] = a < b ? 1 : 0; break;
            case kPwm:
                next_[size_t(k.out)] = k.state < a ? 1 : 0;
                k.state = uint16_t((k.state + 1) % k.period);
                break;
            case kMcu: {
                Mcu& m = mcus_[size_t(k.mcu)];
                for (int n = 0; n < m.perTick && m.pc < m.program.size(); ++n) {
                    const Instr& i = m.program[m.pc++];
                    uint16_t& ra = m.r[i.a & 7];
                    uint16_t rb = m.r[i.b & 7], rc = m.r[i.c & 7];
                    bool wait = false;
                    switch (i.op) {
                        case Op::LoadI: ra = i.imm; break;
                        case Op::Mov: ra = rb; break;
                        case Op::In: ra = i.imm < m.in.size() ? now_[size_t(m.in[i.imm])] : 0; break;
                        case Op::Out: if (i.imm < m.outCount) next_[size_t(m.firstOut + i.imm)] = ra; break;
                        case Op::Add: ra = uint16_t(rb + rc); break;
                        case Op::Sub: ra = uint16_t(rb - rc); break;
                        case Op::And: ra = rb & rc; break;
                        case Op::Or: ra = rb | rc; break;
                        case Op::Xor: ra = rb ^ rc; break;
                        case Op::Less: ra = rb < rc ? 1 : 0; break;
                        case Op::Jmp: m.pc = i.imm; break;
                        case Op::Jz: if (ra == 0) m.pc = i.imm; break;
                        case Op::Jnz: if (ra != 0) m.pc = i.imm; break;
                        case Op::Wait: wait = true; break;
                    }
                    if (wait) break;
                }
                break;
            }
        }
    }
    now_.swap(next_);
    ++ticks_;
}

uint64_t Logic::stateHash() const {
    StateHash h;
    for (uint16_t v : now_) h.u32(v);
    for (const Block& k : blocks_) { h.u32(k.state); h.u32(k.lastClock); }
    for (const Mcu& m : mcus_) { h.u32(m.pc); for (uint16_t r : m.r) h.u32(r); }
    h.u64(uint64_t(ticks_));
    return h.value();
}

}  // namespace d3::elec
