// D3 Physics: logic meets the cell world. Sensors turn what happens in cells into Logic
// signals; actuators turn Logic signals into changes of cells. With the gates, counters
// and the microcontroller of d3::elec this makes thermostats, alarms, valves, igniters
// and relays that live in the same world as the sand and the water.
#pragma once

#include <vector>

#include "d3/physics/cells/cell_world.h"
#include "d3/physics/elec.h"

namespace d3::phys::cells {

class CellIO {
public:
    CellIO(CellWorld& cells, elec::Logic& logic) : c_(cells), l_(logic) {}

    // ---- sensors: each returns the id of a Logic signal that is refreshed by update()
    int temperatureSensor(int x, int y);                 // kelvin, whole number, at most 65535
    int pressureSensor(int x, int y);                    // hundredths of an atmosphere (100 = 1 atm)
    int materialSensor(int x, int y, int material);      // 1 while the cell holds that material
    int voltageSensor(int x, int y, float threshold);    // 1 while the cell's potential is at least threshold volts
    int currentSensor(int x, int y, float threshold);    // 1 while at least threshold amperes flow through the cell

    // ---- actuators: driven by a Logic signal, applied by update()
    // Relay, valve, door: the rectangle holds `on` while the signal is non-zero, `off` otherwise.
    void switchCells(int signal, int x0, int y0, int x1, int y1, int off, int on);
    // Heater: adds `watts` per metre of depth to the cell while the signal is non-zero.
    void heater(int signal, int x, int y, float watts);
    // Igniter: a spark - sets the cell to `kelvin` on the rising edge of the signal.
    void igniter(int signal, int x, int y, float kelvin = 1500.0f);

    // Call once per tick: cells -> sensors, logic tick, actuators -> cells.
    void update();

private:
    enum Kind { kTemp, kPressure, kMaterial, kVoltage, kCurrent };
    struct Sensor { Kind kind; int x, y, signal, material; float threshold; };
    struct Switch { int signal, x0, y0, x1, y1, off, on; int state; };
    struct Heater { int signal, x, y; float watts; };
    struct Igniter { int signal, x, y; float kelvin; int last; };
    CellWorld& c_;
    elec::Logic& l_;
    std::vector<Sensor> sensors_;
    std::vector<Switch> switches_;
    std::vector<Heater> heaters_;
    std::vector<Igniter> igniters_;
};

}  // namespace d3::phys::cells
