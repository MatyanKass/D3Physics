// The inside of a closed car: lining with the panes cut out, dash board with dials, door cards, seats, console.
// The driver sits at +x and looks along +z.
#pragma once
#include "skin.h"

namespace models {

struct Pane { kit::Field g; std::function<bool(kit::V)> where; };   // the hole in the lining is where g < 0 and `where` holds
struct Room {
    kit::Field shell;            // the body from outside
    double wall = 0.035;         // m between paint and lining
    double floor = 0, front = 0, back = 0;   // y of the floor, z of both ends
    double belt = 0;             // y: door cards below, light trim above
    kit::V lo, hi;               // a box around it, x from 0
    std::vector<Pane> panes;
    kit::Field also;             // more that is not room (a shelf, wheel boxes): negative where there is room
    double at(kit::V p) const { const double f = kit::smax(kit::smax(shell(p) + wall, floor - p.y, 0.04), std::max(p.z - front, back - p.z), 0.04); return also ? kit::smax(f, also(p), 0.04) : f; }
};
struct Dash {
    double x = 0.4;              // of the driver
    double top = 1.18, face = 0.72, front = 1.1, low = 0.78;   // y of its top, z of the side to the driver and of the end below the screen, y of its lower edge
    double hood = 0.055;         // m, how far the cover of the dials rises above the top
    double crown = 0.05;         // 1/m, bends away towards the doors
    double vent = 0.70;          // x of the outer vents
    kit::V column{0.4, 1.165, 0.64}; double lean = 0.42;       // steering wheel: middle and tilt
};
struct SeatLook { double wide = 0.235, lean = 0.36, high = 0.33, deep = 0.27; bool head = true, sport = false; MaterialId middle = MaterialId::Leather; };

void lining(kit::Out& half, const Room& r, int lod);
// A door card on the lining: from z0 to z1 and y0 to y1; handle: z of the lever
void doorCard(kit::Out& half, const Room& r, double z0, double z1, double y0, double y1, double handle, int lod);
void dashBoard(kit::Out& whole, const Room& r, const Dash& d, int lod);     // not mirrored; with dials, screen, vents, stalks, pedals
void console(kit::Out& whole, kit::V from, double length, double high, int lod);   // tunnel with levers; from: its front end, on the floor
void mirrorInside(kit::Out& whole, kit::V at, double tilt, int lod);
void belt(kit::Out& half, kit::V top, kit::V low, kit::V buckle, int lod);
void needles(std::vector<kit::PartIn>& more, const Dash& d);                // two parts that turn
kit::Out seat(double x, double y, double z, const SeatLook& look, int lod);
void plateSign(kit::Out& o, kit::V at, const kit::M3& axes);                // a number plate of 0.52 x 0.11 m

}  // namespace models
