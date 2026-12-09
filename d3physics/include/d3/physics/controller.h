// D3 Physics: programmable controllers with a visual program, and cables that carry many
// labelled wires - the electronics of rea-box.
//
// The idea follows the processors of Mindustry (three sizes that differ in speed; a
// program that restarts when it reaches the end), with three things made easier:
//   - the program is a tree of blocks ("if ... else ...", "repeat 5 times", "while"),
//     not a flat list with jumps, so nothing has to be counted by line number;
//   - every pin and every wire has a name the player gives it, and describe() shows what
//     each one is for and what is on it right now;
//   - every word the player sees comes from one table in four languages (English,
//     Russian, Ukrainian, Chinese), so a program reads as a sentence in each of them.
//
// Sizes: a small controller has a few physical pins and is meant for one simple job; a
// medium and a large one are faster, hold longer programs and have cable ports.
//
// A Cable is a bundle of named wires. An encoder packs wires into a cable, a decoder
// takes one out; splitting a cable three ways is just using the same cable in three
// places. A cable has no limit on the number of wires.
#pragma once

#include <cstdint>
#include <string>
#include <utility>
#include <vector>

#include "d3/physics/elec.h"

namespace d3::elec {

enum class Lang { En, Ru, Uk, Zh };

// ---------------------------------------------------------------- cables

struct Cable {
    std::vector<int> wires;           // Logic signal ids
    std::vector<std::string> labels;  // one per wire
    int size() const { return int(wires.size()); }
};
// Encoder: wires -> cable.
Cable encode(const std::vector<std::pair<std::string, int>>& labelledWires);
// Decoder: one wire out of a cable, by position or by label (-1 if there is none).
int decode(const Cable& c, int index);
int decode(const Cable& c, const std::string& label);
// Two cables side by side in one.
Cable join(const Cable& a, const Cable& b);
// The inspection tool: one line per wire - number, label, what is on it now.
std::string describeCable(const Logic& logic, const Cable& c, Lang lang);

// ---------------------------------------------------------------- visual program

struct Value {
    enum Kind { Number, Variable, Pin } kind = Number;
    int number = 0;
    std::string name;  // variable name, or pin label ("heater", "bus.level")
    static Value num(int n) { Value v; v.number = n; return v; }
    static Value var(const std::string& name) { Value v; v.kind = Variable; v.name = name; return v; }
    static Value pin(const std::string& label) { Value v; v.kind = Pin; v.name = label; return v; }
};
enum class MathOp { Add, Sub, Mul, Div, Mod, Min, Max, And, Or, Xor };
enum class Compare { Less, LessEqual, Equal, NotEqual, Greater, GreaterEqual };
enum class BlockKind { Set, Math, If, While, Repeat, Wait, Write, Stop };

struct Block {
    BlockKind kind = BlockKind::Stop;
    std::string target;  // Set/Math: variable; Write: pin label
    Value a, b;
    MathOp op = MathOp::Add;
    Compare cmp = Compare::Equal;
    std::vector<Block> body, otherwise;
};
// The palette of blocks, as the editor would offer them.
Block setVar(const std::string& variable, Value v);
Block math(const std::string& variable, Value a, MathOp op, Value b);
Block ifThen(Value a, Compare cmp, Value b, std::vector<Block> then, std::vector<Block> otherwise = {});
Block whileDo(Value a, Compare cmp, Value b, std::vector<Block> body);
Block repeat(Value times, std::vector<Block> body);
Block wait(Value ticks);
Block write(const std::string& pin, Value v);
Block stop();

// The program as readable text in the chosen language, one block per line, bodies indented.
std::string describeProgram(const std::vector<Block>& program, Lang lang);

// ---------------------------------------------------------------- controllers

enum class ControllerSize { Small, Medium, Large };
struct ControllerSpec {
    int pins;          // physical pins
    int cablePorts;    // cable connectors
    int maxBlocks;     // program length, counted in visual blocks
    int stepsPerTick;  // speed
    int variables;
};
// Small: 4 pins, no cable, 24 blocks, 2 steps per tick, 8 variables.
// Medium: 8 pins, 1 cable, 96 blocks, 8 steps per tick, 32 variables.
// Large: 16 pins, 4 cables, 512 blocks, 25 steps per tick, 128 variables.
// (The speeds are those of Mindustry's micro, logic and hyper processors.)
ControllerSpec specOf(ControllerSize size);

class Controller {
public:
    Controller(Logic& logic, ControllerSize size) : l_(logic), size_(size), spec_(specOf(size)) {}

    // Pins. Each returns false with `error()` set if the controller has no pin left or the
    // label is taken.
    bool addInput(const std::string& label, int signal);  // reads an existing Logic signal
    // Creates the Logic signal this pin drives and returns its id (-1 on failure).
    int addOutput(const std::string& label);
    // A cable port: every wire becomes a pin named "<port>.<wire label>". output = the
    // controller drives the wires, otherwise it reads them.
    bool addCable(const std::string& port, const Cable& cable, bool output);

    // Checks the program against this controller (size, pins, variables) and loads it.
    bool load(const std::vector<Block>& program);
    const std::string& error() const { return error_; }

    // Runs up to stepsPerTick steps. Call once per tick, before Logic::tick().
    void tick();
    void reset();

    int variable(const std::string& name) const;  // current value, 0 if unknown
    bool stopped() const { return stopped_; }
    long steps() const { return steps_; }
    ControllerSize size() const { return size_; }
    const ControllerSpec& spec() const { return spec_; }

    // The inspection tool: size, every pin with its direction, label and current value,
    // every variable, and where the program is.
    std::string describe(Lang lang) const;
    uint64_t stateHash() const;

private:
    struct PinInfo { std::string label; int signal; bool output; bool cable; };
    struct Operand { int kind; int value; };  // 0 number, 1 variable index, 2 pin index
    struct Step { int op; int dst; Operand a, b; int extra; };  // extra: MathOp, Compare or jump target
    bool fail(const std::string& message) { error_ = message; return false; }
    int findPin(const std::string& label) const;
    bool compile(const std::vector<Block>& blocks, std::vector<Step>& out, std::vector<std::string>& vars, int& blockCount);
    bool operand(const Value& v, Operand& out, std::vector<std::string>& vars, bool create);
    int read(Operand o) const;

    Logic& l_;
    ControllerSize size_;
    ControllerSpec spec_;
    std::vector<PinInfo> pins_;
    int physicalPins_ = 0, cables_ = 0;
    std::vector<Step> code_;
    std::vector<std::string> varNames_;
    std::vector<int> vars_;
    std::vector<int> counters_;  // hidden loop counters of "repeat" blocks
    int pc_ = 0, waiting_ = 0, blocks_ = 0;
    bool stopped_ = false;
    long steps_ = 0;
    std::string error_;
};

}  // namespace d3::elec
