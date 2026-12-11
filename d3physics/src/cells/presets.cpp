#include "d3/physics/cells/presets.h"

namespace d3::phys::cells {

namespace {

struct Pen {
    CellWorld& w;
    int mat(const char* n) const { return w.findMaterial(n); }
    void fill(int x0, int y0, int x1, int y1, const char* n) const { w.fill(x0, y0, x1, y1, mat(n)); }
    // a hollow box: walls of `n`, inside left as it is
    void pump(int x, int y, int dir) const { w.set(x, y, mat("pump")); w.setDirection(x, y, dir); }
    void box(int x0, int y0, int x1, int y1, const char* n) const {
        fill(x0, y0, x1, y0, n); fill(x0, y1, x1, y1, n); fill(x0, y0, x0, y1, n); fill(x1, y0, x1, y1, n);
    }
};

// A boiling-water reactor plant, laid out like the ones players build in sand:box:
//   main tank (bottom right) -> pump -> reactor (left): water enters from below;
//   core: uranium columns between graphite, control rods from above (channel 0);
//   a sieve above the water keeps the water in and lets the steam up;
//   steam -> pump -> turbine hall (energy) -> condenser with cold walls above the tank;
//   condensed water rains back into the tank.
void buildReactor(CellWorld& w) {
    Pen p{w};
    const int W = w.width(), H = w.height();  // 192 x 112
    p.box(0, 0, W - 1, H - 1, "wall");

    // main tank, bottom right; its roof has an opening under the condenser
    p.box(132, 1, 188, 38, "wall");
    p.fill(133, 2, 187, 30, "water");
    p.fill(150, 38, 176, 38, "air");

    // feed pipe from the bottom of the tank to the bottom of the reactor, pump pushing left
    p.fill(110, 2, 132, 2, "wall"); p.fill(110, 8, 132, 8, "wall");
    p.fill(111, 3, 132, 7, "water");
    for (int y = 3; y <= 7; ++y) { w.set(124, y, w.findMaterial("pump")); w.setDirection(124, y, 3); }

    // reactor vessel
    p.box(56, 1, 110, 65, "wall");
    p.fill(110, 3, 110, 7, "water");          // inlet through the right wall, at the bottom
    p.fill(57, 2, 109, 27, "water");
    // core: columns of uranium with graphite around, control rods hanging from above the core
    p.fill(60, 6, 60, 34, "control rod");  // the first column of fuel has its rod on the left
    for (int k = 0; k < 6; ++k) {
        const int x = 62 + k * 8;
        p.fill(x, 6, x, 24, "uranium");
        p.fill(x + 2, 6, x + 2, 24, "graphite");
        p.fill(x + 6, 6, x + 6, 34, "control rod");   // channel 0 at 1: pushed in, the reactor is calm
    }
    // the sieve: water stays below, steam goes up
    p.fill(57, 36, 109, 36, "sieve");
    // steam dome; outlet at the top right, just under the roof
    p.fill(110, 58, 110, 64, "air");

    // steam line with a pump and the turbine hall
    p.fill(110, 57, 150, 57, "wall"); p.fill(110, 65, 150, 65, "wall");
    for (int y = 58; y <= 64; ++y) { w.set(113, y, w.findMaterial("pump")); w.setDirection(113, y, 1); }
    p.fill(118, 57, 146, 57, "turbine"); p.fill(118, 65, 146, 65, "turbine");

    // condenser above the tank: cold walls, open at the bottom into the tank
    p.box(150, 39, 188, 96, "wall");
    p.fill(151, 58, 151, 64, "air");           // steam comes in from the turbine hall
    p.fill(150, 58, 150, 64, "air");
    p.fill(151, 70, 187, 71, "cooler"); p.fill(151, 82, 187, 83, "cooler"); p.fill(186, 40, 187, 95, "cooler");
    p.fill(151, 39, 187, 39, "air");           // open floor: water rains into the tank
    p.fill(150, 39, 150, 39, "wall");
    w.setControl(0, 1.0f);
}

// A pipe along a path of cells (each step one cell up, down, left or right, given as corners):
// its inside becomes `fluid` (or air), its walls `wall` where there is air and no vessel inside.
struct Rect { int x0, y0, x1, y1; bool has(int x, int y) const { return x >= x0 && x <= x1 && y >= y0 && y <= y1; } };
void pipe(CellWorld& w, const std::vector<std::pair<int, int>>& corners, const char* wall, const char* fluid,
          const std::vector<Rect>& keep) {
    std::vector<std::pair<int, int>> cells;
    for (size_t k = 0; k + 1 < corners.size(); ++k) {
        int x = corners[k].first, y = corners[k].second;
        const int tx = corners[k + 1].first, ty = corners[k + 1].second;
        while (true) {
            cells.push_back({x, y});
            if (x == tx && y == ty) break;
            x += (tx > x) - (tx < x);
            y += (ty > y) - (ty < y);
        }
    }
    const int air = w.findMaterial("air"), wl = w.findMaterial(wall), fl = w.findMaterial(fluid);
    auto inPipe = [&](int x, int y) { for (auto& c : cells) if (c.first == x && c.second == y) return true; return false; };
    auto kept = [&](int x, int y) { for (const Rect& r : keep) if (r.has(x, y)) return true; return false; };
    for (auto& c : cells)
        for (int dy = -1; dy <= 1; ++dy)
            for (int dx = -1; dx <= 1; ++dx) {
                const int x = c.first + dx, y = c.second + dy;
                if (!w.inside(x, y) || inPipe(x, y) || kept(x, y)) continue;
                if (w.get(x, y) == air) w.set(x, y, wl);
            }
    for (auto& c : cells) w.set(c.first, c.second, fl);
}

// The small plant players build in sand:box (as the owner described it): a water tank, a
// steel vessel with a uranium rod in a steel casing near its bottom (1-2 cells from the walls,
// 4-5 cells of water above), two pump lines feeding water into it from the left and from the
// right, a sieve over the water, a small steam chamber above it, a pump taking the steam to a
// condenser, and a pump lifting the water back into the tank. No turbines: the bare cooling loop.
void buildSmallReactor(CellWorld& w) {
    Pen p{w};
    const int W = w.width(), H = w.height();  // 80 x 48
    p.box(0, 0, W - 1, H - 1, "wall");
    const Rect tank{5, 7, 16, 18}, vessel{31, 7, 37, 26}, cond{57, 21, 71, 37};
    const std::vector<Rect> inside = {tank, vessel, cond};
    // water tank (12 x 12 inside)
    p.box(4, 6, 17, 19, "iron");
    p.fill(5, 7, 16, 16, "water");
    // steel vessel, 7 wide inside: water, the rod in its casing near the bottom, sieve, steam chamber
    p.box(30, 6, 38, 27, "iron");
    p.fill(31, 7, 37, 18, "water");
    p.fill(33, 8, 35, 13, "iron");
    p.fill(34, 9, 34, 12, "uranium");
    p.fill(31, 19, 37, 19, "sieve");
    // condenser with cold plates
    p.box(56, 20, 72, 38, "iron");
    p.fill(58, 27, 70, 27, "cooler"); p.fill(58, 33, 70, 33, "cooler"); p.fill(71, 22, 71, 36, "cooler");
    // feed line 1: tank -> vessel, left side
    pipe(w, {{16, 9}, {31, 9}}, "iron", "water", inside);
    p.pump(23, 9, 1);
    // feed line 2: down from the tank floor, under the vessel, up into its right side
    pipe(w, {{10, 7}, {10, 3}, {42, 3}, {42, 10}, {37, 10}}, "iron", "water", inside);
    p.pump(22, 3, 1);
    p.pump(42, 6, 0);
    // steam line: top of the chamber -> condenser
    pipe(w, {{37, 25}, {57, 25}}, "iron", "air", inside);
    p.pump(46, 25, 1);
    // return line: condenser floor -> up and over -> down into the tank
    pipe(w, {{57, 21}, {48, 21}, {48, 31}, {11, 31}, {11, 18}}, "iron", "air", inside);
    p.pump(52, 21, 3);
}

const std::vector<Preset> kPresets = {
    {"reactor", "Реактор", "Reactor",
     "Кипящий реактор: насос подаёт воду из бака снизу, уран между графитом греет её, сито держит воду и пропускает пар, "
     "пар крутит турбины и остывает в конденсаторе над баком. Стержни управления — канал 0.",
     "A boiling-water reactor: a pump feeds water from the tank from below, uranium between graphite heats it, a sieve "
     "holds the water and lets the steam up, steam drives the turbines and cools in the condenser above the tank. "
     "Control rods: channel 0.",
     192, 112, 0.02f, 200.0f, &buildReactor},
    {"small-reactor", "Малый реактор", "Small reactor",
     "Как в sand:box: бак, стальной корпус с урановым стержнем в стальной оболочке у самого дна, две линии насосов "
     "подают воду слева и справа, сито над водой, паровая камера, насос гонит пар в конденсатор, насос возвращает воду в бак.",
     "As in sand:box: a tank, a steel vessel with a uranium rod in a steel casing near its bottom, two pump lines feed "
     "water from the left and the right, a sieve over the water, a steam chamber, a pump drives the steam to a condenser, "
     "a pump returns the water to the tank.",
     80, 48, 0.02f, 200.0f, &buildSmallReactor},
};

}  // namespace

const std::vector<Preset>& presets() { return kPresets; }

const Preset* findPreset(const std::string& id) {
    for (const Preset& p : kPresets)
        if (p.id == id) return &p;
    return nullptr;
}

bool buildPreset(const std::string& id, CellWorld& w) {
    const Preset* p = findPreset(id);
    if (!p || w.width() != p->width || w.height() != p->height) return false;
    // every material the scenes use must exist (a world without them would paint material -1)
    for (const char* name : {"air", "wall", "water", "steam", "iron", "uranium", "graphite", "control rod", "sieve", "pump",
                             "turbine", "cooler", "glass", "copper", "sand"})
        if (w.findMaterial(name) < 0) return false;
    w.fill(0, 0, w.width() - 1, w.height() - 1, w.findMaterial("air"));  // a preset starts from an empty field
    w.params.cellSize = p->cellSize;
    w.params.heatSpeed = p->heatSpeed;
    p->build(w);
    return true;
}


const std::vector<PaletteItem>& palette() {
    static const std::vector<PaletteItem> items = [] {
        std::vector<PaletteItem> v;
        auto cell = [&](const char* id, const char* ru, const char* group) { v.push_back({id, ru, group, "cell", id, {}}); };
        cell("iron", "Сталь", "Основа"); cell("copper", "Медь", "Основа"); cell("wall", "Кирпич", "Основа");
        cell("strong wall", "Неуязвимый кирпич", "Основа"); cell("glass", "Стекло", "Основа"); cell("wood", "Дерево", "Основа");
        cell("stone", "Камень", "Основа"); cell("diamond", "Алмаз", "Основа"); cell("paraffin", "Парафин", "Основа");
        // physics tools (kind "tool"): select drawn cells and make them one physical object; edit an object
        // (the game pauses: properties, place, angle 45/90 or any); the hand drags objects in real time
        v.push_back({"physics-select", "Физическое выделение", "Физика", "tool", "", {}});
        v.push_back({"physics-edit", "Свойства физики", "Физика", "tool", "", {}});
        v.push_back({"hand", "Рука", "Физика", "tool", "", {}});
        cell("battery", "Батарея", "Электрика"); cell("wire", "Провод", "Электрика"); cell("switch", "Выключатель", "Электрика");
        cell("lamp", "Лампа", "Электрика");
        v.push_back({"gate", "Логический вентиль", "Электрика", "cell", "gate", {"И", "ИЛИ", "НЕ", "Искл. ИЛИ", "И-НЕ", "ИЛИ-НЕ"}});
        cell("bus", "Шина (16 проводов)", "Электрика");
        {
            std::vector<std::string> ch;
            for (int k = 0; k < 16; ++k) ch.push_back("Канал " + std::to_string(k));
            v.push_back({"bus writer", "Кодировщик шины", "Электрика", "cell", "bus writer", ch});
            v.push_back({"bus reader", "Декодер шины", "Электрика", "cell", "bus reader", ch});
        }
        cell("laser", "Лазер", "Электрика"); cell("electromagnet", "Электромагнит", "Электрика");
        cell("nichrome", "Нихром", "Электрика"); cell("aluminium", "Алюминий", "Электрика"); cell("gallium", "Галлий", "Электрика");
        cell("pump", "Насос", "Механизмы"); cell("conveyor", "Конвейер", "Механизмы");
        v.push_back({"sieve", "Сито", "Механизмы", "cell", "sieve", {"Жидкости и сыпучие", "Только жидкости", "Только сыпучие"}});
        cell("source", "Кран", "Механизмы"); cell("turbine", "Турбина", "Механизмы"); cell("cooler", "Охладитель", "Механизмы");
        cell("sand", "Песок", "Сыпучие"); cell("earth", "Земля", "Сыпучие"); cell("coal", "Уголь", "Сыпучие"); cell("snow", "Снег", "Сыпучие"); cell("rubble", "Щебень", "Сыпучие"); cell("glass shards", "Осколки стекла", "Сыпучие");
        cell("water", "Вода", "Жидкости"); cell("oil", "Масло", "Жидкости"); cell("petrol", "Бензин", "Жидкости");
        cell("crude oil", "Нефть", "Жидкости"); cell("acid", "Кислота", "Жидкости"); cell("liquid nitrogen", "Жидкий азот", "Жидкости");
        cell("lava", "Лава", "Жидкости");
        cell("steam", "Пар", "Газы"); cell("hydrogen", "Водород", "Газы"); cell("oxygen", "Кислород", "Газы");
        cell("methane", "Метан", "Газы"); cell("nitrogen", "Азот", "Газы"); cell("carbon dioxide", "Углекислый газ", "Газы"); cell("toxic smoke", "Ядовитый дым", "Газы"); cell("smoke", "Дым", "Газы");
        cell("fire", "Огонь", "Огонь"); cell("ice", "Лёд", "Жидкости");
        cell("uranium", "Уран", "Ядерное"); cell("graphite", "Графит", "Ядерное"); cell("control rod", "Регулирующий стержень", "Ядерное");
        return v;
    }();
    return items;
}

}  // namespace d3::phys::cells
