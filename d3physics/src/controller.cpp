#include "d3/physics/controller.h"

#include <cstring>

#include "d3/core/hash.h"

namespace d3::elec {

namespace {
// Every word a player sees. Order: English, Russian, Ukrainian, Chinese.
// The Ukrainian and Chinese columns were written by a non-native speaker and should be
// read through by one before release.
struct Word { const char* key; const char* text[4]; };
const Word kWords[] = {
    {"set", {"set", "задать", "задати", "设置"}},
    {"if", {"if", "если", "якщо", "如果"}},
    {"else", {"else", "иначе", "інакше", "否则"}},
    {"while", {"while", "пока", "поки", "当"}},
    {"repeat", {"repeat", "повторить", "повторити", "重复"}},
    {"times", {"times", "раз", "разів", "次"}},
    {"wait", {"wait", "ждать", "чекати", "等待"}},
    {"ticks", {"ticks", "тактов", "тактів", "刻"}},
    {"write", {"write", "вывести", "вивести", "输出"}},
    {"stop", {"stop", "стоп", "стоп", "停止"}},
    {"min", {"min", "мин", "мін", "最小"}},
    {"max", {"max", "макс", "макс", "最大"}},
    {"and", {"and", "и", "і", "与"}},
    {"or", {"or", "или", "або", "或"}},
    {"xor", {"xor", "искл-или", "викл-або", "异或"}},
    {"controller", {"controller", "контроллер", "контролер", "控制器"}},
    {"small", {"small", "малый", "малий", "小型"}},
    {"medium", {"medium", "средний", "середній", "中型"}},
    {"large", {"large", "большой", "великий", "大型"}},
    {"pins", {"pins", "контакты", "контакти", "引脚"}},
    {"cables", {"cables", "кабели", "кабелі", "电缆"}},
    {"blocks", {"blocks", "блоки", "блоки", "积木"}},
    {"speed", {"steps per tick", "шагов за такт", "кроків за такт", "每刻步数"}},
    {"input", {"input", "вход", "вхід", "输入"}},
    {"output", {"output", "выход", "вихід", "输出"}},
    {"wire", {"wire", "провод", "провід", "导线"}},
    {"cable", {"cable", "кабель", "кабель", "电缆"}},
    {"variables", {"variables", "переменные", "змінні", "变量"}},
    {"running", {"running, block", "работает, шаг", "працює, крок", "运行中，步"}},
    {"stopped", {"stopped", "остановлен", "зупинено", "已停止"}},
    {"waiting", {"waiting", "ждёт", "чекає", "等待中"}},
    {"on", {"on", "есть сигнал", "є сигнал", "有信号"}},
    {"off", {"off", "нет сигнала", "немає сигналу", "无信号"}},
};
const char* tr(const char* key, Lang lang) {
    for (const Word& w : kWords)
        if (std::strcmp(w.key, key) == 0) return w.text[int(lang)];
    return key;
}
const char* cmpText(Compare c) {
    switch (c) {
        case Compare::Less: return "<";
        case Compare::LessEqual: return "<=";
        case Compare::Equal: return "=";
        case Compare::NotEqual: return "!=";
        case Compare::Greater: return ">";
        default: return ">=";
    }
}
std::string valueText(const Value& v) {
    if (v.kind == Value::Number) return std::to_string(v.number);
    return v.kind == Value::Pin ? "[" + v.name + "]" : v.name;
}
std::string mathText(const Block& b, Lang lang) {
    std::string a = valueText(b.a), c = valueText(b.b);
    switch (b.op) {
        case MathOp::Add: return a + " + " + c;
        case MathOp::Sub: return a + " - " + c;
        case MathOp::Mul: return a + " * " + c;
        case MathOp::Div: return a + " / " + c;
        case MathOp::Mod: return a + " % " + c;
        case MathOp::Min: return std::string(tr("min", lang)) + "(" + a + ", " + c + ")";
        case MathOp::Max: return std::string(tr("max", lang)) + "(" + a + ", " + c + ")";
        case MathOp::And: return a + " " + tr("and", lang) + " " + c;
        case MathOp::Or: return a + " " + tr("or", lang) + " " + c;
        default: return a + " " + tr("xor", lang) + " " + c;
    }
}
void describeBlocks(const std::vector<Block>& blocks, Lang lang, int depth, std::string& out) {
    std::string pad(size_t(depth) * 2, ' ');
    for (const Block& b : blocks) {
        switch (b.kind) {
            case BlockKind::Set: out += pad + tr("set", lang) + " " + b.target + " = " + valueText(b.a) + "\n"; break;
            case BlockKind::Math: out += pad + tr("set", lang) + " " + b.target + " = " + mathText(b, lang) + "\n"; break;
            case BlockKind::If:
                out += pad + tr("if", lang) + " " + valueText(b.a) + " " + cmpText(b.cmp) + " " + valueText(b.b) + ":\n";
                describeBlocks(b.body, lang, depth + 1, out);
                if (!b.otherwise.empty()) { out += pad + tr("else", lang) + ":\n"; describeBlocks(b.otherwise, lang, depth + 1, out); }
                break;
            case BlockKind::While:
                out += pad + tr("while", lang) + " " + valueText(b.a) + " " + cmpText(b.cmp) + " " + valueText(b.b) + ":\n";
                describeBlocks(b.body, lang, depth + 1, out);
                break;
            case BlockKind::Repeat:
                out += pad + tr("repeat", lang) + " " + valueText(b.a) + " " + tr("times", lang) + ":\n";
                describeBlocks(b.body, lang, depth + 1, out);
                break;
            case BlockKind::Wait: out += pad + tr("wait", lang) + " " + valueText(b.a) + " " + tr("ticks", lang) + "\n"; break;
            case BlockKind::Write: out += pad + tr("write", lang) + " [" + b.target + "] = " + valueText(b.a) + "\n"; break;
            case BlockKind::Stop: out += pad + tr("stop", lang) + "\n"; break;
        }
    }
}
enum { kSet, kMath, kJumpIfNot, kJump, kWait, kWrite, kStop };
}  // namespace

// ---------------------------------------------------------------- cables

Cable encode(const std::vector<std::pair<std::string, int>>& wires) {
    Cable c;
    for (const auto& w : wires) { c.labels.push_back(w.first); c.wires.push_back(w.second); }
    return c;
}
int decode(const Cable& c, int index) { return index >= 0 && index < c.size() ? c.wires[size_t(index)] : -1; }
int decode(const Cable& c, const std::string& label) {
    for (int i = 0; i < c.size(); ++i)
        if (c.labels[size_t(i)] == label) return c.wires[size_t(i)];
    return -1;
}
Cable join(const Cable& a, const Cable& b) {
    Cable c = a;
    c.wires.insert(c.wires.end(), b.wires.begin(), b.wires.end());
    c.labels.insert(c.labels.end(), b.labels.begin(), b.labels.end());
    return c;
}
std::string describeCable(const Logic& logic, const Cable& c, Lang lang) {
    std::string out = std::string(tr("cable", lang)) + ": " + std::to_string(c.size()) + "\n";
    for (int i = 0; i < c.size(); ++i) {
        int v = logic.get(c.wires[size_t(i)]);
        out += "  " + std::string(tr("wire", lang)) + " " + std::to_string(i + 1) + "  " + c.labels[size_t(i)] + " = " + std::to_string(v) + "  (" + tr(v ? "on" : "off", lang) + ")\n";
    }
    return out;
}

// ---------------------------------------------------------------- program blocks

Block setVar(const std::string& variable, Value v) { Block b; b.kind = BlockKind::Set; b.target = variable; b.a = std::move(v); return b; }
Block math(const std::string& variable, Value a, MathOp op, Value c) { Block b; b.kind = BlockKind::Math; b.target = variable; b.a = std::move(a); b.b = std::move(c); b.op = op; return b; }
Block ifThen(Value a, Compare cmp, Value c, std::vector<Block> then, std::vector<Block> otherwise) {
    Block b; b.kind = BlockKind::If; b.a = std::move(a); b.b = std::move(c); b.cmp = cmp; b.body = std::move(then); b.otherwise = std::move(otherwise); return b;
}
Block whileDo(Value a, Compare cmp, Value c, std::vector<Block> body) { Block b; b.kind = BlockKind::While; b.a = std::move(a); b.b = std::move(c); b.cmp = cmp; b.body = std::move(body); return b; }
Block repeat(Value times, std::vector<Block> body) { Block b; b.kind = BlockKind::Repeat; b.a = std::move(times); b.body = std::move(body); return b; }
Block wait(Value ticks) { Block b; b.kind = BlockKind::Wait; b.a = std::move(ticks); return b; }
Block write(const std::string& pin, Value v) { Block b; b.kind = BlockKind::Write; b.target = pin; b.a = std::move(v); return b; }
Block stop() { Block b; b.kind = BlockKind::Stop; return b; }

std::string describeProgram(const std::vector<Block>& program, Lang lang) {
    std::string out;
    describeBlocks(program, lang, 0, out);
    return out;
}

// ---------------------------------------------------------------- controller

ControllerSpec specOf(ControllerSize size) {
    switch (size) {
        case ControllerSize::Small: return {4, 0, 24, 2, 8};
        case ControllerSize::Medium: return {8, 1, 96, 8, 32};
        default: return {16, 4, 512, 25, 128};
    }
}

int Controller::findPin(const std::string& label) const {
    for (size_t i = 0; i < pins_.size(); ++i)
        if (pins_[i].label == label) return int(i);
    return -1;
}

bool Controller::addInput(const std::string& label, int signal) {
    if (findPin(label) >= 0) return fail("pin label already used: " + label);
    if (physicalPins_ >= spec_.pins) return fail("no free pin: this controller has " + std::to_string(spec_.pins));
    pins_.push_back({label, signal, false, false});
    ++physicalPins_;
    return true;
}
int Controller::addOutput(const std::string& label) {
    if (findPin(label) >= 0) { fail("pin label already used: " + label); return -1; }
    if (physicalPins_ >= spec_.pins) { fail("no free pin: this controller has " + std::to_string(spec_.pins)); return -1; }
    int signal = l_.input(0);
    pins_.push_back({label, signal, true, false});
    ++physicalPins_;
    return signal;
}
bool Controller::addCable(const std::string& port, const Cable& cable, bool output) {
    if (cables_ >= spec_.cablePorts) return fail(spec_.cablePorts == 0 ? "this controller has no cable port" : "no free cable port: this controller has " + std::to_string(spec_.cablePorts));
    for (int i = 0; i < cable.size(); ++i)
        if (findPin(port + "." + cable.labels[size_t(i)]) >= 0) return fail("pin label already used: " + port + "." + cable.labels[size_t(i)]);
    for (int i = 0; i < cable.size(); ++i) pins_.push_back({port + "." + cable.labels[size_t(i)], cable.wires[size_t(i)], output, true});
    ++cables_;
    return true;
}

bool Controller::operand(const Value& v, Operand& out, std::vector<std::string>& vars, bool create) {
    if (v.kind == Value::Number) { out = {0, v.number}; return true; }
    if (v.kind == Value::Pin) {
        int p = findPin(v.name);
        if (p < 0) return fail("no pin named: " + v.name);
        out = {2, p};
        return true;
    }
    for (size_t i = 0; i < vars.size(); ++i)
        if (vars[i] == v.name) { out = {1, int(i)}; return true; }
    if (!create) return fail("variable used before it was set: " + v.name);
    vars.push_back(v.name);
    out = {1, int(vars.size()) - 1};
    return true;
}

bool Controller::compile(const std::vector<Block>& blocks, std::vector<Step>& out, std::vector<std::string>& vars, int& count) {
    for (const Block& b : blocks) {
        ++count;
        Operand a{0, 0}, c{0, 0}, dst{0, 0};
        switch (b.kind) {
            case BlockKind::Set:
                if (!operand(b.a, a, vars, false) || !operand(Value::var(b.target), dst, vars, true)) return false;
                out.push_back({kSet, dst.value, a, c, 0});
                break;
            case BlockKind::Math:
                if (!operand(b.a, a, vars, false) || !operand(b.b, c, vars, false) || !operand(Value::var(b.target), dst, vars, true)) return false;
                out.push_back({kMath, dst.value, a, c, int(b.op)});
                break;
            case BlockKind::If: {
                if (!operand(b.a, a, vars, false) || !operand(b.b, c, vars, false)) return false;
                size_t test = out.size();
                out.push_back({kJumpIfNot, 0, a, c, int(b.cmp)});
                if (!compile(b.body, out, vars, count)) return false;
                if (b.otherwise.empty()) out[test].dst = int(out.size());
                else {
                    size_t skip = out.size();
                    out.push_back({kJump, 0, a, c, 0});
                    out[test].dst = int(out.size());
                    if (!compile(b.otherwise, out, vars, count)) return false;
                    out[skip].dst = int(out.size());
                }
                break;
            }
            case BlockKind::While: {
                if (!operand(b.a, a, vars, false) || !operand(b.b, c, vars, false)) return false;
                size_t test = out.size();
                out.push_back({kJumpIfNot, 0, a, c, int(b.cmp)});
                if (!compile(b.body, out, vars, count)) return false;
                out.push_back({kJump, int(test), a, c, 0});
                out[test].dst = int(out.size());
                break;
            }
            case BlockKind::Repeat: {
                if (!operand(b.a, a, vars, false)) return false;
                vars.push_back("#repeat" + std::to_string(out.size()));  // hidden counter
                Operand counter{1, int(vars.size()) - 1};
                out.push_back({kSet, counter.value, Operand{0, 0}, c, 0});
                size_t test = out.size();
                out.push_back({kJumpIfNot, 0, counter, a, int(Compare::Less)});
                if (!compile(b.body, out, vars, count)) return false;
                out.push_back({kMath, counter.value, counter, Operand{0, 1}, int(MathOp::Add)});
                out.push_back({kJump, int(test), a, c, 0});
                out[test].dst = int(out.size());
                break;
            }
            case BlockKind::Wait:
                if (!operand(b.a, a, vars, false)) return false;
                out.push_back({kWait, 0, a, c, 0});
                break;
            case BlockKind::Write: {
                if (!operand(b.a, a, vars, false)) return false;
                int p = findPin(b.target);
                if (p < 0) return fail("no pin named: " + b.target);
                if (!pins_[size_t(p)].output) return fail("pin is an input, it cannot be written: " + b.target);
                out.push_back({kWrite, p, a, c, 0});
                break;
            }
            case BlockKind::Stop: out.push_back({kStop, 0, a, c, 0}); break;
        }
    }
    return true;
}

bool Controller::load(const std::vector<Block>& program) {
    std::vector<Step> code;
    std::vector<std::string> vars;
    int count = 0;
    if (!compile(program, code, vars, count)) return false;
    if (count > spec_.maxBlocks) return fail("program has " + std::to_string(count) + " blocks, this controller holds " + std::to_string(spec_.maxBlocks));
    int visible = 0;
    for (const std::string& v : vars) visible += v[0] != '#';
    if (visible > spec_.variables) return fail("program uses " + std::to_string(visible) + " variables, this controller holds " + std::to_string(spec_.variables));
    code_ = std::move(code);
    varNames_ = std::move(vars);
    blocks_ = count;
    error_.clear();
    reset();
    return true;
}

void Controller::reset() {
    vars_.assign(varNames_.size(), 0);
    pc_ = 0; waiting_ = 0; stopped_ = false; steps_ = 0;
}

int Controller::read(Operand o) const {
    if (o.kind == 0) return o.value;
    if (o.kind == 1) return vars_[size_t(o.value)];
    return int(l_.get(pins_[size_t(o.value)].signal));
}

void Controller::tick() {
    if (stopped_ || code_.empty()) return;
    if (waiting_ > 0) { --waiting_; return; }
    for (int n = 0; n < spec_.stepsPerTick; ++n) {
        if (pc_ >= int(code_.size())) pc_ = 0;  // like a Mindustry processor: start over at the end
        const Step& s = code_[size_t(pc_++)];
        ++steps_;
        int a = read(s.a), b = read(s.b);
        switch (s.op) {
            case kSet: vars_[size_t(s.dst)] = a; break;
            case kMath: {
                int r = 0;
                switch (MathOp(s.extra)) {
                    case MathOp::Add: r = a + b; break;
                    case MathOp::Sub: r = a - b; break;
                    case MathOp::Mul: r = a * b; break;
                    case MathOp::Div: r = b != 0 ? a / b : 0; break;
                    case MathOp::Mod: r = b != 0 ? a % b : 0; break;
                    case MathOp::Min: r = a < b ? a : b; break;
                    case MathOp::Max: r = a > b ? a : b; break;
                    case MathOp::And: r = (a != 0 && b != 0) ? 1 : 0; break;
                    case MathOp::Or: r = (a != 0 || b != 0) ? 1 : 0; break;
                    case MathOp::Xor: r = ((a != 0) != (b != 0)) ? 1 : 0; break;
                }
                vars_[size_t(s.dst)] = r;
                break;
            }
            case kJumpIfNot: {
                bool ok = false;
                switch (Compare(s.extra)) {
                    case Compare::Less: ok = a < b; break;
                    case Compare::LessEqual: ok = a <= b; break;
                    case Compare::Equal: ok = a == b; break;
                    case Compare::NotEqual: ok = a != b; break;
                    case Compare::Greater: ok = a > b; break;
                    case Compare::GreaterEqual: ok = a >= b; break;
                }
                if (!ok) pc_ = s.dst;
                break;
            }
            case kJump: pc_ = s.dst; break;
            case kWait: waiting_ = a > 1 ? a - 1 : 0; return;
            case kWrite: l_.set(pins_[size_t(s.dst)].signal, uint16_t(a < 0 ? 0 : (a > 65535 ? 65535 : a))); break;
            case kStop: stopped_ = true; return;
        }
    }
}

int Controller::variable(const std::string& name) const {
    for (size_t i = 0; i < varNames_.size(); ++i)
        if (varNames_[i] == name) return vars_[i];
    return 0;
}

std::string Controller::describe(Lang lang) const {
    const char* sizeKey = size_ == ControllerSize::Small ? "small" : (size_ == ControllerSize::Medium ? "medium" : "large");
    std::string out = std::string(tr("controller", lang)) + " (" + tr(sizeKey, lang) + "): " + tr("pins", lang) + " " + std::to_string(physicalPins_) + "/" + std::to_string(spec_.pins) + ", " +
                      tr("cables", lang) + " " + std::to_string(cables_) + "/" + std::to_string(spec_.cablePorts) + ", " + tr("blocks", lang) + " " + std::to_string(blocks_) + "/" +
                      std::to_string(spec_.maxBlocks) + ", " + tr("speed", lang) + " " + std::to_string(spec_.stepsPerTick) + "\n";
    int number = 0;
    for (const PinInfo& p : pins_) {
        int v = l_.get(p.signal);
        out += "  " + std::to_string(++number) + "  " + tr(p.output ? "output" : "input", lang) + (p.cable ? std::string(" (") + tr("cable", lang) + ")" : std::string()) + "  " + p.label + " = " +
               std::to_string(v) + "\n";
    }
    bool any = false;
    for (size_t i = 0; i < varNames_.size(); ++i) {
        if (varNames_[i][0] == '#') continue;
        if (!any) { out += std::string("  ") + tr("variables", lang) + ":\n"; any = true; }
        out += "    " + varNames_[i] + " = " + std::to_string(vars_[i]) + "\n";
    }
    out += "  " + (stopped_ ? std::string(tr("stopped", lang)) : (waiting_ > 0 ? std::string(tr("waiting", lang)) + " " + std::to_string(waiting_) : std::string(tr("running", lang)) + " " + std::to_string(code_.empty() ? 0 : pc_ % int(code_.size()) + 1) + "/" + std::to_string(code_.size()))) + "\n";
    return out;
}

uint64_t Controller::stateHash() const {
    StateHash h;
    for (int v : vars_) h.i32(v);
    h.i32(pc_); h.i32(waiting_); h.u8(stopped_ ? 1 : 0); h.u64(uint64_t(steps_));
    return h.value();
}

}  // namespace d3::elec
