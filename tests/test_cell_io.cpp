// Logic in the cell world: sensors, actuators, a thermostat, a relay and a level alarm.
#include <cmath>

#include "check.h"
#include "d3/physics/cells/cell_io.h"

using namespace d3;
using namespace d3::phys::cells;
using namespace d3::elec;

int main() {
    // 1. Thermostat: a heater in an insulated iron block, switched by a comparator with
    //    hysteresis built from two "less" blocks and a flip-flop-like pair of gates.
    {
        CellWorld w(9, 9); w.addStandardMaterials();
        int wall = w.findMaterial("wall"), iron = w.findMaterial("iron");
        w.fill(0, 0, 8, 8, wall);
        w.material(wall).conductivity = 0;
        w.fill(3, 3, 5, 5, iron);
        w.params.heatSpeed = 5;
        Logic logic;
        CellIO io(w, logic);
        int t = io.temperatureSensor(4, 4);
        int low = logic.input(350), high = logic.input(360);
        int cold = logic.less(t, low), hot = logic.less(high, t);
        // set-reset latch from two NOR gates: on when cold, off when hot, keeps its state in between
        int qn = logic.input(0);
        int q = logic.gate(Gate::Nor, hot, qn);
        int qnGate = logic.gate(Gate::Nor, cold, q);
        (void)qnGate;
        // feed the second gate back into the first: a buffer writes into the input signal each tick
        struct Loop { Logic& l; int from, to; } loop{logic, qnGate, qn};
        io.heater(q, 4, 4, 2000.0f);
        float lo = 1e9f, hi = 0;
        int switches = 0, lastQ = 0;
        for (int i = 0; i < 12000; ++i) {
            loop.l.set(loop.to, loop.l.get(loop.from));
            io.update();
            w.tick();
            if (i > 6000) { lo = std::fmin(lo, w.temperature(4, 4)); hi = std::fmax(hi, w.temperature(4, 4)); }
            int nowQ = logic.get(q);
            switches += nowQ != lastQ;
            lastQ = nowQ;
        }
        CHECK(lo > 345.0f && hi < 366.0f, "thermostat keeps the block between %g and %g K (set 350..360)", lo, hi);
        CHECK(switches >= 3, "the heater switched only %d times", switches);
        std::printf("thermostat: block held between %.1f and %.1f K, heater switched %d times\n", double(lo), double(hi), switches);
    }
    // 2. Relay: a logic signal closes a gap in a copper wire; the lamp wire carries current
    //    only while the signal is on; a current sensor reports it back.
    {
        CellWorld w(20, 5); w.addStandardMaterials();
        int wall = w.findMaterial("wall"), copper = w.findMaterial("copper"), nichrome = w.findMaterial("nichrome");
        w.fill(0, 0, 19, 4, wall);
        w.set(1, 2, w.findMaterial("battery+"));
        w.fill(2, 2, 6, 2, copper);
        // gap at x = 7 (wall), closed by the relay
        w.fill(8, 2, 10, 2, copper);
        w.fill(11, 2, 12, 2, nichrome);
        w.material(nichrome).resistivity = 1e-2f;  // a lamp filament that does not burn out at 12 V
        w.fill(13, 2, 17, 2, copper);
        w.set(18, 2, w.findMaterial("battery-"));
        Logic logic;
        CellIO io(w, logic);
        int button = logic.input(0);
        io.switchCells(button, 7, 2, 7, 2, wall, copper);
        int flowing = io.currentSensor(11, 2, 1.0f);
        for (int i = 0; i < 8; ++i) { io.update(); w.tick(); }
        CHECK(w.current(11, 2) < 1e-6f && logic.get(flowing) == 0, "current flows through an open relay: %g A", w.current(11, 2));
        logic.set(button, 1);
        for (int i = 0; i < 8; ++i) { io.update(); w.tick(); }
        // two filament cells of 1 ohm each in series (the copper is negligible)
        CHECK(std::fabs(w.current(11, 2) - 6.0f) < 0.05f && logic.get(flowing) == 1, "closed relay: %g A, expected 12 V / 2 ohm = 6", w.current(11, 2));
        logic.set(button, 0);
        for (int i = 0; i < 8; ++i) { io.update(); w.tick(); }
        CHECK(w.current(11, 2) < 1e-6f && logic.get(flowing) == 0, "relay did not open again");
    }
    // 3. Level alarm and valve: when water reaches the sensor, a latch opens a valve in the
    //    floor and the tank drains; an igniter fires once on a rising edge.
    {
        CellWorld w(20, 30); w.addStandardMaterials();
        int wall = w.findMaterial("wall"), water = w.findMaterial("water"), air = w.findMaterial("air");
        w.fill(0, 10, 19, 10, wall); w.fill(0, 10, 0, 29, wall); w.fill(19, 10, 19, 29, wall);  // a tank above an empty space
        Logic logic;
        CellIO io(w, logic);
        int full = io.materialSensor(5, 20, water);
        int one = logic.input(1);
        int latched = logic.dff(one, full);  // once full, stay open: without the latch the valve chatters
        io.switchCells(latched, 9, 10, 10, 10, wall, air);  // the valve
        bool opened = false;
        for (int i = 0; i < 3000; ++i) {
            if (i < 600 && i % 2 == 0) w.set(10, 28, water);  // a tap
            io.update();
            w.tick();
            opened = opened || w.get(9, 10) != wall;
        }
        int below = 0;
        for (int y = 0; y < 10; ++y)
            for (int x = 0; x < 20; ++x) below += w.get(x, y) == water;
        CHECK(opened && below > 100, "valve opened: %d, water cells below the tank: %d", int(opened), below);
        int spark = logic.input(0);
        io.igniter(spark, 3, 3, 1500.0f);
        logic.set(spark, 1);
        io.update();
        CHECK(w.temperature(3, 3) == 1500.0f, "igniter: %g K", w.temperature(3, 3));
        w.setTemperature(3, 3, 300.0f);
        io.update();
        CHECK(w.temperature(3, 3) == 300.0f, "igniter fired again without a new edge");
    }
    return finish("cell_io");
}
