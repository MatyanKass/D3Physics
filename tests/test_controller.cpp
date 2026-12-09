// Controllers with a visual program, cables with labelled wires, inspection in four languages.
#include <cstdio>

#include "check.h"
#include "d3/physics/controller.h"

using namespace d3::elec;

static bool has(const std::string& text, const char* part) { return text.find(part) != std::string::npos; }

int main() {
    // 1. A thermostat with hysteresis on a small controller, written as two "if" blocks.
    {
        Logic logic;
        int temp = logic.input(15);
        Controller c(logic, ControllerSize::Small);
        CHECK(c.addInput("temperature", temp), "addInput: %s", c.error().c_str());
        int heater = c.addOutput("heater");
        std::vector<Block> program = {
            ifThen(Value::pin("temperature"), Compare::Less, Value::num(18), {write("heater", Value::num(1))}),
            ifThen(Value::pin("temperature"), Compare::Greater, Value::num(22), {write("heater", Value::num(0))}),
        };
        CHECK(c.load(program), "load: %s", c.error().c_str());
        const int temps[] = {15, 17, 20, 23, 20, 19, 17, 20}, want[] = {1, 1, 1, 0, 0, 0, 1, 1};
        for (int i = 0; i < 8; ++i) {
            logic.set(temp, uint16_t(temps[i]));
            for (int k = 0; k < 4; ++k) { c.tick(); logic.tick(); }
            CHECK(logic.get(heater) == want[i], "thermostat at %d degrees: heater %d, expected %d", temps[i], logic.get(heater), want[i]);
        }
        // the same program reads as a sentence in each language
        std::string ru = describeProgram(program, Lang::Ru), en = describeProgram(program, Lang::En), uk = describeProgram(program, Lang::Uk), zh = describeProgram(program, Lang::Zh);
        CHECK(has(ru, "если [temperature] < 18:") && has(ru, "  вывести [heater] = 1"), "Russian text:\n%s", ru.c_str());
        CHECK(has(en, "if [temperature] > 22:") && has(en, "  write [heater] = 0"), "English text:\n%s", en.c_str());
        CHECK(has(uk, "якщо [temperature] < 18:") && has(uk, "вивести"), "Ukrainian text:\n%s", uk.c_str());
        CHECK(has(zh, "如果 [temperature] < 18:") && has(zh, "输出"), "Chinese text:\n%s", zh.c_str());
        std::printf("%s", ru.c_str());
        // the inspector: every pin with direction, label and value
        std::string info = c.describe(Lang::Ru);
        CHECK(has(info, "контроллер (малый)") && has(info, "контакты 2/4") && has(info, "вход  temperature = 20") && has(info, "выход  heater = 1"), "inspector:\n%s", info.c_str());
        CHECK(has(c.describe(Lang::Zh), "控制器 (小型)") && has(c.describe(Lang::En), "controller (small): pins 2/4, cables 0/0, blocks 4/24"), "inspector in other languages:\n%s", c.describe(Lang::En).c_str());
        std::printf("%s", info.c_str());
    }
    // 2. Loops and arithmetic: repeat, while, variables.
    {
        Logic logic;
        Controller c(logic, ControllerSize::Large);
        int out = c.addOutput("result");
        CHECK(c.load({
                  setVar("x", Value::num(0)),
                  repeat(Value::num(5), {math("x", Value::var("x"), MathOp::Add, Value::num(2))}),
                  setVar("sum", Value::num(0)), setVar("i", Value::num(1)),
                  whileDo(Value::var("i"), Compare::LessEqual, Value::num(10), {math("sum", Value::var("sum"), MathOp::Add, Value::var("i")), math("i", Value::var("i"), MathOp::Add, Value::num(1))}),
                  math("r", Value::var("sum"), MathOp::Mul, Value::var("x")),
                  math("r", Value::var("r"), MathOp::Mod, Value::num(1000)),
                  write("result", Value::var("r")),
                  stop(),
              }),
              "load: %s", c.error().c_str());
        for (int i = 0; i < 20 && !c.stopped(); ++i) { c.tick(); logic.tick(); }
        CHECK(c.stopped() && c.variable("x") == 10 && c.variable("sum") == 55 && logic.get(out) == 550, "x = %d, sum = %d, result = %d (expected 10, 55, 550)", c.variable("x"), c.variable("sum"), logic.get(out));
        CHECK(has(c.describe(Lang::Ru), "sum = 55") && has(c.describe(Lang::Ru), "остановлен"), "inspector shows variables:\n%s", c.describe(Lang::Ru).c_str());
    }
    // 3. Sizes: what does not fit is refused with the reason.
    {
        Logic logic;
        Controller small(logic, ControllerSize::Small), medium(logic, ControllerSize::Medium);
        std::vector<Block> longProgram;
        for (int i = 0; i < 30; ++i) longProgram.push_back(setVar("x", Value::num(i)));
        CHECK(!small.load(longProgram) && has(small.error(), "30 blocks") && has(small.error(), "24"), "small accepted 30 blocks: %s", small.error().c_str());
        CHECK(medium.load(longProgram), "medium refused 30 blocks: %s", medium.error().c_str());
        for (int i = 0; i < 4; ++i) small.addOutput("p" + std::to_string(i));
        CHECK(small.addOutput("fifth") == -1 && has(small.error(), "no free pin"), "small took a fifth pin");
        CHECK(!small.addCable("bus", Cable{}, false) && has(small.error(), "no cable port"), "small took a cable");
        CHECK(!small.load({write("nowhere", Value::num(1))}) && has(small.error(), "no pin named"), "unknown pin accepted");
        int in = logic.input(0);
        Controller c(logic, ControllerSize::Small);
        c.addInput("sensor", in);
        CHECK(!c.load({write("sensor", Value::num(1))}) && has(c.error(), "input"), "writing an input pin accepted");
        CHECK(!c.load({math("y", Value::var("never"), MathOp::Add, Value::num(1))}) && has(c.error(), "before it was set"), "unset variable accepted");
    }
    // 4. Speed: the same 60-step job takes 30 ticks on a small, 8 on a medium, 3 on a large.
    {
        const ControllerSize sizes[] = {ControllerSize::Small, ControllerSize::Medium, ControllerSize::Large};
        const int want[] = {30, 8, 3};
        for (int k = 0; k < 3; ++k) {
            Logic logic;
            Controller c(logic, sizes[k]);
            std::vector<Block> p;
            for (int i = 0; i < 20; ++i) p.push_back(setVar("x", Value::num(i)));  // 20 blocks, run three times = 60 steps
            c.load(p);
            int ticks = 0;
            while (c.steps() < 60) { c.tick(); ++ticks; }
            CHECK(ticks == want[k], "size %d: %d ticks for 60 steps, expected %d", k, ticks, want[k]);
        }
    }
    // 5. Wait: a blinker that changes every 3 ticks.
    {
        Logic logic;
        Controller c(logic, ControllerSize::Small);
        int lamp = c.addOutput("lamp");
        c.load({write("lamp", Value::num(1)), wait(Value::num(3)), write("lamp", Value::num(0)), wait(Value::num(3))});
        std::string seen;
        for (int i = 0; i < 12; ++i) { c.tick(); logic.tick(); seen += logic.get(lamp) ? '1' : '0'; }
        CHECK(seen == "111000111000", "blinker: %s", seen.c_str());
    }
    // 6. Cables: an encoder packs three wires into one cable, the cable is split three
    //    ways (the same cable used three times), a decoder takes the wires out again.
    {
        Logic logic;
        int a = logic.input(1), b = logic.input(0), c = logic.input(1);
        Cable cable = encode({{"pump", a}, {"valve", b}, {"alarm", c}});
        Cable left = cable, right = cable, up = cable;  // the split
        CHECK(logic.get(decode(left, 0)) == 1 && logic.get(decode(right, "valve")) == 0 && logic.get(decode(up, "alarm")) == 1, "decoder gives wrong wires");
        logic.set(b, 1);
        CHECK(logic.get(decode(right, "valve")) == 1 && decode(up, "missing") == -1 && decode(up, 7) == -1, "cable does not follow its wires");
        std::string info = describeCable(logic, cable, Lang::Ru);
        CHECK(has(info, "кабель: 3") && has(info, "провод 1  pump = 1") && has(info, "провод 2  valve = 1  (есть сигнал)"), "cable inspector:\n%s", info.c_str());
        CHECK(has(describeCable(logic, cable, Lang::Uk), "провід 3  alarm") && has(describeCable(logic, cable, Lang::Zh), "导线 1"), "cable inspector in other languages");
        std::printf("%s", info.c_str());
        // no limit on the number of wires
        Cable big;
        for (int i = 0; i < 100; ++i) big = join(big, encode({{"w" + std::to_string(i), logic.input(uint16_t(i))}}));
        CHECK(big.size() == 100 && logic.get(decode(big, "w73")) == 73, "a cable of 100 wires");
    }
    // 7. A medium controller on a cable: reads "tank.level", drives "tank.pump" and
    //    "tank.alarm" through its cable port, without using physical pins.
    {
        Logic logic;
        int level = logic.input(0), pump = logic.input(0), alarm = logic.input(0);
        Cable in = encode({{"level", level}}), out = encode({{"pump", pump}, {"alarm", alarm}});
        Controller c(logic, ControllerSize::Medium);
        CHECK(c.addCable("tank", in, false), "cable port: %s", c.error().c_str());
        CHECK(!c.addCable("ctl", out, true) && has(c.error(), "no free cable port"), "medium took a second cable");
        Controller big(logic, ControllerSize::Large);
        big.addCable("tank", in, false); big.addCable("ctl", out, true);
        CHECK(big.load({
                  ifThen(Value::pin("tank.level"), Compare::Less, Value::num(30), {write("ctl.pump", Value::num(1))}, {write("ctl.pump", Value::num(0))}),
                  ifThen(Value::pin("tank.level"), Compare::Greater, Value::num(90), {write("ctl.alarm", Value::num(1))}, {write("ctl.alarm", Value::num(0))}),
              }),
              "load: %s", big.error().c_str());
        const int levels[] = {10, 50, 95}, wantPump[] = {1, 0, 0}, wantAlarm[] = {0, 0, 1};
        for (int i = 0; i < 3; ++i) {
            logic.set(level, uint16_t(levels[i]));
            big.tick(); logic.tick();
            CHECK(logic.get(pump) == wantPump[i] && logic.get(alarm) == wantAlarm[i], "level %d: pump %d, alarm %d", levels[i], logic.get(pump), logic.get(alarm));
        }
        std::string info = big.describe(Lang::Ru);
        CHECK(has(info, "контакты 0/16") && has(info, "кабели 2/4") && has(info, "вход (кабель)  tank.level = 95") && has(info, "выход (кабель)  ctl.alarm = 1"), "inspector with cables:\n%s", info.c_str());
    }
    return finish("controller");
}
