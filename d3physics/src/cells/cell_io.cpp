#include "d3/physics/cells/cell_io.h"

namespace d3::phys::cells {

int CellIO::temperatureSensor(int x, int y) { sensors_.push_back({kTemp, x, y, l_.input(), -1, 0}); return sensors_.back().signal; }
int CellIO::pressureSensor(int x, int y) { sensors_.push_back({kPressure, x, y, l_.input(), -1, 0}); return sensors_.back().signal; }
int CellIO::materialSensor(int x, int y, int material) { sensors_.push_back({kMaterial, x, y, l_.input(), material, 0}); return sensors_.back().signal; }
int CellIO::voltageSensor(int x, int y, float threshold) { sensors_.push_back({kVoltage, x, y, l_.input(), -1, threshold}); return sensors_.back().signal; }
int CellIO::currentSensor(int x, int y, float threshold) { sensors_.push_back({kCurrent, x, y, l_.input(), -1, threshold}); return sensors_.back().signal; }

void CellIO::switchCells(int signal, int x0, int y0, int x1, int y1, int off, int on) { switches_.push_back({signal, x0, y0, x1, y1, off, on, -1}); }
void CellIO::heater(int signal, int x, int y, float watts) { heaters_.push_back({signal, x, y, watts}); }
void CellIO::igniter(int signal, int x, int y, float kelvin) { igniters_.push_back({signal, x, y, kelvin, 0}); }

void CellIO::update() {
    for (const Sensor& s : sensors_) {
        float v = 0;
        switch (s.kind) {
            case kTemp: v = c_.temperature(s.x, s.y); break;
            case kPressure: v = c_.pressure(s.x, s.y) * 100.0f; break;
            case kMaterial: v = c_.get(s.x, s.y) == s.material ? 1.0f : 0.0f; break;
            case kVoltage: v = c_.potential(s.x, s.y) >= s.threshold ? 1.0f : 0.0f; break;
            case kCurrent: v = c_.current(s.x, s.y) >= s.threshold ? 1.0f : 0.0f; break;
        }
        l_.set(s.signal, uint16_t(v < 0 ? 0 : (v > 65535.0f ? 65535.0f : v)));
    }
    l_.tick();
    for (Switch& s : switches_) {
        int want = l_.get(s.signal) != 0 ? 1 : 0;
        if (want == s.state) continue;  // cells are rewritten only when the signal changes
        s.state = want;
        // keep the temperature of what was there: a valve does not cool the pipe
        for (int y = s.y0; y <= s.y1; ++y)
            for (int x = s.x0; x <= s.x1; ++x) c_.set(x, y, want ? s.on : s.off, c_.temperature(x, y));
    }
    for (const Heater& h : heaters_) {
        if (l_.get(h.signal) == 0) continue;
        const CellMaterial& m = c_.material(c_.get(h.x, h.y));
        float dx = c_.params.cellSize;
        c_.setTemperature(h.x, h.y, c_.temperature(h.x, h.y) + h.watts * c_.params.dt / (m.density * m.heatCapacity * dx * dx));
    }
    for (Igniter& g : igniters_) {
        int now = l_.get(g.signal) != 0 ? 1 : 0;
        if (now && !g.last && c_.temperature(g.x, g.y) < g.kelvin) c_.setTemperature(g.x, g.y, g.kelvin);
        g.last = now;
    }
}

}  // namespace d3::phys::cells
