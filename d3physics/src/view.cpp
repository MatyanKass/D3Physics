#include "d3/physics/view.h"

#include <algorithm>
#include <cctype>
#include <initializer_list>
#include <cmath>
#include <string>
#include <cmath>

namespace d3::phys::view {

using cells::CellWorld;
using cells::State;

namespace {
Color heatColor(float t, float ambient) {
    float d = t - ambient;
    if (d < 0) { float k = std::min(-d / 60.0f, 1.0f); return {0, uint8_t(60 * k), uint8_t(255 * k), 255}; }
    float k = std::min(d / 1200.0f, 1.0f);
    float r = std::min(k * 3.0f, 1.0f), g = std::min(std::max(k * 3.0f - 1.0f, 0.0f), 1.0f), b = std::max(k * 3.0f - 2.0f, 0.0f);
    return {uint8_t(255 * r), uint8_t(255 * g), uint8_t(255 * b), 255};
}
Color cellColor(const CellWorld& w, int x, int y) {
    Color c = fromArgb(w.material(w.get(x, y)).color);
    float t = w.temperature(x, y);
    if (t > 800.0f && w.material(w.get(x, y)).state != State::Gas) c = mix(c, Color{255, 120, 20, 255}, std::min((t - 800.0f) / 1000.0f, 0.8f));  // red-hot
    return c;
}
}  // namespace

Image renderCells(const CellWorld& w, int scale, CellMode mode) {
    Image img(w.width() * scale, w.height() * scale);
    float maxCurrent = 0;
    if (mode == CellMode::Current)
        for (int y = 0; y < w.height(); ++y)
            for (int x = 0; x < w.width(); ++x) maxCurrent = std::max(maxCurrent, w.current(x, y));
    for (int y = 0; y < w.height(); ++y)
        for (int x = 0; x < w.width(); ++x) {
            Color c;
            switch (mode) {
                case CellMode::Material: c = cellColor(w, x, y); break;
                case CellMode::Temperature: c = heatColor(w.temperature(x, y), w.params.ambient); break;
                case CellMode::Radiation: {
                    const float r = w.radiation(x, y);
                    const Color dark = shade(fromArgb(w.material(w.get(x, y)).color), 0.2f);
                    c = r <= 0.01f ? dark : mix(mix(dark, Color{60, 255, 60, 255}, std::min(r, 1.0f)), Color{255, 255, 200, 255}, std::clamp(r - 1.0f, 0.0f, 1.0f));
                    break;
                }
                case CellMode::Pressure: {
                    if (w.material(w.get(x, y)).state == State::Solid) { c = {40, 40, 40, 255}; break; }
                    float p = w.pressureAt(x, y);
                    c = p >= 1 ? mix(Color{0, 140, 0, 255}, Color{255, 255, 255, 255}, std::min(p - 1.0f, 1.0f)) : mix(Color{0, 140, 0, 255}, Color{0, 0, 200, 255}, std::min(1.0f - p, 1.0f));
                    break;
                }
                case CellMode::Current: {
                    float k = maxCurrent > 0 ? w.current(x, y) / maxCurrent : 0;
                    c = mix(shade(fromArgb(w.material(w.get(x, y)).color), 0.25f), Color{255, 230, 40, 255}, k);
                    break;
                }
            }
            int py = (w.height() - 1 - y) * scale;
            img.fillRect(x * scale, py, x * scale + scale - 1, py + scale - 1, c);
        }
    return img;
}

namespace {
inline uint32_t mixHash(uint32_t x, uint32_t y, uint32_t salt) {
    uint32_t h = x * 0x8da6b343u ^ y * 0xd8163841u ^ salt * 0xcb1ab31fu;
    h ^= h >> 15; h *= 0x2c1b3c6du; h ^= h >> 12; h *= 0x297a2d39u; h ^= h >> 15;
    return h;
}
inline float unit(uint32_t h) { return float(h & 0xffffu) / 65535.0f; }  // 0..1

// Each material has its own pattern on the cell grid (rea-box look, after sand:box): solids
// use x mod N / y mod M of the world, so strokes of the brush join seamlessly; powders and
// liquids use a per-cell hash because they move. Palettes: A main, B dark, C light, D accent.
enum class Pat : uint8_t {
    Plain, Air, Brick, Sand, Earth, Water, Ice, Steam, Smoke, Oil, Wood, Fire, Steel, Molten, Copper,
    Nichrome, BatPlus, BatMinus, Hydrogen, Oxygen, Uranium, Graphite, Rod, Sieve, PumpU, PumpR, PumpD, PumpL,
    Turbine, Cooler, Corium, Decay, Grain,
    Stone, Glass, Diamond, StrongWall, Source, Battery, Magnet, Coal, Snow,
    Wire, Bus, Lamp, Switch, Gate, BusPort, Laser
};
struct Pal { uint32_t a, b, c, d; };

inline Color rgb(uint32_t v) { return Color{uint8_t(v >> 16), uint8_t(v >> 8), uint8_t(v), 255}; }
inline int pmod(int a, int m) { int r = a % m; return r < 0 ? r + m : r; }

struct PixelPainter {
    const CellWorld& w;
    const PixelStyle& st;
    long frame;
    std::vector<Pat> pats;
    std::vector<Pal> pals;
    Color sky;
    float turbineSpeed;

    PixelPainter(const CellWorld& world, const PixelStyle& style, long f) : w(world), st(style), frame(f < 0 ? world.ticks() : f) {
        for (int m = 0; m < w.materialCount(); ++m) {
            const auto& mat = w.material(m);
            const std::string& n = mat.name;
            Pat p = Pat::Grain;
            Pal q{mat.color & 0xFFFFFFu, 0, 0, 0};
            auto set = [&](Pat pp, Pal qq) { p = pp; q = qq; };
            if (n == "air") set(Pat::Air, {0x101418, 0x101418, 0x161B20, 0});
            else if (n == "wall") set(Pat::Brick, {0x6E6A66, 0x3E3B38, 0x8A857F, 0});
            else if (n == "sand") set(Pat::Sand, {0xD8C080, 0xB89C5C, 0xF0DCA0, 0xA08868});
            else if (n == "earth") set(Pat::Earth, {0x6B4A2F, 0x553A24, 0x7E5A3A, 0x9A8060});
            else if (n == "water") set(Pat::Water, {0x3060D0, 0x2850B0, 0x78A8F0, 0xE0F0FF});
            else if (n == "ice") set(Pat::Ice, {0xB0E0FF, 0x90C8F0, 0xF0FAFF, 0x6AA8E0});
            else if (n == "steam") set(Pat::Steam, {0xC8D0E0, 0xC8D0E0, 0xF0F4FA, 0});
            else if (n == "smoke") set(Pat::Smoke, {0x404040, 0x2C2C2C, 0x585858, 0});
            else if (n == "oil") set(Pat::Oil, {0x504020, 0x3A2E16, 0x6A5830, 0x7A5AA0});
            else if (n == "wood") set(Pat::Wood, {0x805020, 0x5C3814, 0x9C6A34, 0x2A1A10});
            else if (mat.igniter || n == "fire") set(Pat::Fire, {0xFF7814, 0xC8280A, 0xFFFAC0, 0xFFC83C});
            else if (n == "iron") set(Pat::Steel, {0x9CA0A8, 0x5A5E66, 0xD0D6DE, 0x7A7E86});
            else if (n == "molten iron") set(Pat::Molten, {0xFFB040, 0xC06018, 0xFFE890, 0xFFFFFF});
            else if (n == "copper") set(Pat::Copper, {0xC8743A, 0x8A4A20, 0xF0A060, 0x5AA08A});
            else if (n == "nichrome") set(Pat::Nichrome, {0xA09080, 0x605850, 0xD0C0A8, 0});
            else if (n == "battery+") set(Pat::BatPlus, {0xE03030, 0x801818, 0xFFD0D0, 0});
            else if (n == "battery-") set(Pat::BatMinus, {0x3048E0, 0x182080, 0xD0D8FF, 0});
            else if (n == "hydrogen") set(Pat::Hydrogen, {0x80FFFF, 0x80FFFF, 0xE0FFFF, 0});
            else if (n == "oxygen") set(Pat::Oxygen, {0x80A0FF, 0x80A0FF, 0xC0D0FF, 0});
            else if (n == "uranium") set(Pat::Uranium, {0x60C040, 0x2E6A20, 0xA8FF70, 0xE8FFC0});
            else if (n == "graphite") set(Pat::Graphite, {0x303036, 0x18181C, 0x5A5C66, 0});
            else if (n == "control rod") set(Pat::Rod, {0x9AA4B0, 0x5E6670, 0xD8E0EA, 0xE8C020});
            else if (mat.sieve) set(Pat::Sieve, {0x8A8F96, 0x1C2024, 0xB8BEC6, 0});
            else if (mat.carrier == 1) set(Pat::PumpU, {0x4A90C0, 0x2A5A80, 0xC0F0FF, 0x80C8F0});
            else if (mat.carrier == 2) set(Pat::PumpU, {0x8A7A50, 0x4A4030, 0xD8C890, 0xB0A070});
            else if (mat.turbine > 0) set(Pat::Turbine, {0xC0A040, 0x6A5820, 0xFFE890, 0});
            else if (mat.holdAt > 0) set(Pat::Cooler, {0x70C8E8, 0x4090B0, 0xC8F0FF, 0xFFFFFF});
            else if (n == "corium") set(Pat::Corium, {0xFF6020, 0xA02810, 0x80FF40, 0xFFE060});
            else if (mat.decay) set(Pat::Decay, {0xFF2020, 0x601010, 0xFFA0A0, 0});
            else if (n == "stone") set(Pat::Stone, {0x7A7A80, 0x5E5E64, 0x96969C, 0x6A6A70});
            else if (n == "lava") set(Pat::Molten, {0xFF5A10, 0xA02008, 0xFFC040, 0xFFF0A0});
            else if (n == "glass") set(Pat::Glass, {0xA8D4E0, 0x86B8C8, 0xF0FCFF, 0});
            else if (n == "molten glass" || n == "molten aluminium") set(Pat::Molten, {0xFFA040, 0xC05818, 0xFFE0A0, 0xFFFFFF});
            else if (n == "diamond") set(Pat::Diamond, {0xC8F4FF, 0x8AD0E8, 0xFFFFFF, 0x60B0D0});
            else if (n == "strong wall") set(Pat::StrongWall, {0x4A4A50, 0x26262A, 0x6A6A72, 0xE0B040});
            else if (n == "coal") set(Pat::Coal, {0x202022, 0x101012, 0x3A3A40, 0x55555E});
            else if (n == "snow") set(Pat::Snow, {0xF4F8FF, 0xDDE6F2, 0xFFFFFF, 0xC8D8EE});
            else if (n == "petrol") set(Pat::Water, {0xE8D060, 0xC8B040, 0xF8E890, 0xFFFFE0});
            else if (n == "crude oil") set(Pat::Oil, {0x1A1410, 0x0E0A08, 0x2E261E, 0x5A4A8A});
            else if (n == "acid") set(Pat::Water, {0x60FF30, 0x40C020, 0xB0FF90, 0xE8FFD8});
            else if (n == "liquid nitrogen") set(Pat::Water, {0xC0E8FF, 0xA0D0F0, 0xE8F8FF, 0xFFFFFF});
            else if (n == "liquid paraffin" || n == "liquid gallium") set(Pat::Water, {mat.color & 0xFFFFFFu, 0xB8B0A0, 0xFFFFFF, 0xFFFFFF});
            else if (n == "methane") set(Pat::Hydrogen, {0x90C890, 0x90C890, 0xD0F0D0, 0});
            else if (n == "nitrogen") set(Pat::Oxygen, {0x9098C0, 0x9098C0, 0xC8D0F0, 0});
            else if (n == "aluminium") set(Pat::Steel, {0xD0D4D8, 0x9CA2A8, 0xF0F4F8, 0xB0B6BC});
            else if (n == "gallium") set(Pat::Ice, {0xB8BCC4, 0x9CA0A8, 0xE8ECF0, 0xD0D4DC});
            else if (n == "paraffin") set(Pat::Earth, {0xF0EAD0, 0xE0D8BC, 0xFFF8E0, 0xD8D0B0});
            else if (mat.source) set(Pat::Source, {0x2A7AA0, 0x184A60, 0x8AD0F0, 0});
            else if (mat.battery != 0) set(Pat::Battery, {0xE0C030, 0x806010, 0xE03030, 0x3048E0});
            else if (mat.magnet > 0) set(Pat::Magnet, {0x8A3A2A, 0x50201A, 0xC86A40, 0x9CA0A8});
            else if (n == "molten copper") set(Pat::Molten, {0xFF9050, 0xC05020, 0xFFD0A0, 0xFFFFFF});
            else if (n == "carbon dioxide") set(Pat::Oxygen, {0x707A70, 0x707A70, 0xA0AAA0, 0});
            else if (n == "toxic smoke") set(Pat::Smoke, {0x8A9A40, 0x5A6A20, 0xB0C060, 0});
            else if (n == "rubble") set(Pat::Stone, {0x7A7068, 0x4A443E, 0x9A9088, 0x6A625A});
            else if (n == "glass shards") set(Pat::Glass, {0xA8D0DC, 0x7AAAB8, 0xF0FCFF, 0});
            else if (mat.logic == 1) set(Pat::Wire, {0x4A4A52, 0x34343A, 0xFFB040, 0});
            else if (mat.logic == 2) set(Pat::Bus, {0x2A3450, 0x1A2238, 0x7AB0FF, 0});
            else if (mat.logic == 3) set(Pat::Lamp, {0x6A6450, 0x4A4636, 0xFFF0A0, 0xFFFFE0});
            else if (mat.logic == 4) set(Pat::Switch, {0x606870, 0x3A4048, 0x50E050, 0xE05050});
            else if (mat.logic == 5) set(Pat::Gate, {0x2E3A4A, 0x1A2430, 0xFFC860, 0});
            else if (mat.logic == 6 || mat.logic == 7) set(Pat::BusPort, {0x40507A, 0x283050, 0xA0C0FF, 0});
            else if (mat.laser > 0) set(Pat::Laser, {0x6A2020, 0x401010, 0xFF4040, 0});
            if (p == Pat::Grain) {  // materials added by the game: grain on their own colour
                Color base = fromArgb(mat.color);
                auto pack = [](Color k) { return (uint32_t(k.r) << 16) | (uint32_t(k.g) << 8) | k.b; };
                q = {pack(base), pack(shade(base, 0.75f)), pack(shade(base, 1.2f)), pack(shade(base, 0.9f))};
            }
            pats.push_back(p);
            pals.push_back(q);
        }
        sky = st.sky ? fromArgb(st.sky) : rgb(pals.empty() ? 0x101418 : pals[0].a);
        turbineSpeed = float(std::min(w.power() / 2e5, 4.0));
        if (st.glow) {  // which cells have something glowing within 2 cells (dilated once, so gas far from fire skips the 5x5 look)
            const int W = w.width(), H = w.height();
            std::vector<uint8_t> src(size_t(W) * size_t(H)), tmp(src.size());
            glowNear.assign(src.size(), 0);
            for (int y = 0; y < H; ++y)
                for (int x = 0; x < W; ++x)
                    src[size_t(y) * size_t(W) + size_t(x)] = hotness(x, y) > 0 || pats[size_t(w.get(x, y))] == Pat::Uranium;
            for (int y = 0; y < H; ++y)
                for (int x = 0; x < W; ++x) {
                    uint8_t v = 0;
                    for (int d = -2; d <= 2 && !v; ++d) { const int xx = x + d; if (xx >= 0 && xx < W) v = src[size_t(y) * size_t(W) + size_t(xx)]; }
                    tmp[size_t(y) * size_t(W) + size_t(x)] = v;
                }
            for (int y = 0; y < H; ++y)
                for (int x = 0; x < W; ++x) {
                    uint8_t v = 0;
                    for (int d = -2; d <= 2 && !v; ++d) { const int yy = y + d; if (yy >= 0 && yy < H) v = tmp[size_t(yy) * size_t(W) + size_t(x)]; }
                    glowNear[size_t(y) * size_t(W) + size_t(x)] = v;
                }
        }
    }
    std::vector<uint8_t> glowNear;
    bool isGas(int x, int y) const { return w.inside(x, y) && w.material(w.get(x, y)).state == State::Gas; }
    float hotness(int x, int y) const {  // 0..1: how much a cell glows
        if (!w.inside(x, y)) return 0;
        int m = w.get(x, y);
        if (pats[size_t(m)] == Pat::Fire) return 1.0f;
        if (pats[size_t(m)] == Pat::Lamp && w.lit(x, y)) return 0.7f;
        if (w.material(m).state == State::Gas) return 0;
        return std::clamp((w.temperature(x, y) - 800.0f) / 1000.0f, 0.0f, 0.8f);
    }

    Color base(int x, int y) const {
        const int m = w.get(x, y);
        const Pat pat = pats[size_t(m)];
        const Pal& q = pals[size_t(m)];
        const uint32_t hx = uint32_t(x), hy = uint32_t(y), f = uint32_t(frame);
        const uint32_t h = mixHash(hx, hy, 11);
        const float u = unit(h);
        const Color A = rgb(q.a), B = rgb(q.b), C = rgb(q.c), D = rgb(q.d);
        switch (pat) {
            case Pat::Air: return (h & 63) == 0 ? shade(sky, 1.06f + 0.04f * unit(mixHash(hx, hy, f / 32))) : sky;
            case Pat::Brick: {
                const int by = pmod(y, 2), row = y / 2;
                if (by == 0 || pmod(x + 2 * (row & 1), 4) == 0) return B;
                if (pmod(x + 2 * (row & 1), 4) == 1 && by == 1) return C;
                return shade(A, 1.0f + 0.06f * (2.0f * unit(mixHash(uint32_t(x + 2 * (row & 1)) / 4, uint32_t(row), 12)) - 1.0f));
            }
            case Pat::Sand: {
                if ((h % 40) == 0) return D;
                return u < 0.15f ? C : (u > 0.85f ? B : A);
            }
            case Pat::Earth: {
                if ((h % 50) == 0) return D;
                return (mixHash(hx / 2, hy / 2, 13) & 1) ? A : B;
            }
            case Pat::Water: {
                const float wave = unit(mixHash(hx / 2, hy, f / 6 + 5));
                Color k = wave < 0.2f ? B : (wave > 0.85f ? mix(A, C, 0.5f) : A);
                if (st.liquidRim && isGas(x, y + 1)) k = ((mixHash(hx, hy, f / 3) & 7) == 0) ? D : C;
                else if (st.liquidRim && isGas(x, y + 2)) k = mix(k, C, 0.35f);
                return k;
            }
            case Pat::Ice: {
                if ((h % 30) == 0) return D;
                if (pmod(x + y, 5) == 0 || pmod(x - y, 7) == 0) return C;
                return u < 0.5f ? A : B;
            }
            case Pat::Steam: {
                const float puff = unit(mixHash(hx / 2, (hy + f / 10) / 2, 14));
                return mix(sky, puff > 0.7f ? C : A, 0.3f + 0.3f * puff);
            }
            case Pat::Smoke: {
                const float puff = unit(mixHash(hx / 3, (hy + f / 16) / 3, 15));
                return mix(sky, puff > 0.66f ? C : (puff < 0.33f ? B : A), 0.5f + 0.3f * puff);
            }
            case Pat::Oil: {
                if (isGas(x, y + 1)) return C;
                if (mixHash(hx + f / 8, hy, 16) % 12 == 0) {
                    static const uint32_t rainbow[3] = {0x7A5AA0, 0x4A8A6A, 0xA08A40};
                    return rgb(rainbow[mixHash(hx, hy, 17) % 3]);
                }
                return u < 0.5f ? A : B;
            }
            case Pat::Wood: {
                const int board = x / 6;
                Color k = pmod(y + board * 3, 4) == 0 ? B : (u > 0.85f ? C : A);
                const float t = w.temperature(x, y);
                if (t > 450.0f && unit(mixHash(hx, hy, 18)) < (t - 450.0f) / 150.0f) k = D;  // charred
                return k;
            }
            case Pat::Fire: {
                static const uint32_t ramp[4] = {0xFFFAC0, 0xFFC83C, 0xFF7814, 0xC8280A};
                int k = std::min(3, int(unit(mixHash(hx, hy, f + 7)) * 4.0f));
                if (isGas(x, y + 1) && w.get(x, y + 1) != w.get(x, y)) k = std::max(0, k - 1);  // tips are brighter
                return rgb(ramp[k]);
            }
            case Pat::Steel: {
                const int bx = pmod(x, 8), by = pmod(y, 8);
                if (bx == 0 || by == 0) return B;
                if ((bx == 2 && by == 2) || (bx == 6 && by == 6)) return D;
                if (bx + by == 3) return C;
                return A;
            }
            case Pat::Molten: {
                if (isGas(x, y + 1)) return ((mixHash(hx, hy, f) & 63) == 0) ? D : B;
                return unit(mixHash(hx / 2, hy, f / 4 + 19)) > 0.5f ? A : C;
            }
            case Pat::Copper: {
                if ((h % 80) == 0) return D;
                const int r = pmod(y, 3);
                Color k = r == 0 ? C : (r == 2 ? B : A);
                if (w.current(x, y) > 0.0f && pmod(x + int(f / 2), 6) == 0) k = C;
                return k;
            }
            case Pat::Nichrome: return pmod(x + 2 * pmod(y, 2), 4) < 2 ? A : B;
            case Pat::BatPlus: case Pat::BatMinus: {
                const int bx = pmod(x, 4), by = pmod(y, 4);
                if (bx == 0 || by == 0) return B;
                const bool mark = pat == Pat::BatPlus ? ((bx == 2 && by >= 1) || (by == 2 && bx >= 1)) : (by == 2 && bx >= 1);
                return mark ? C : A;
            }
            case Pat::Hydrogen: return mixHash(hx, hy, f / 2) % 6 == 0 ? mix(sky, C, 0.8f) : mix(sky, A, 0.15f);
            case Pat::Oxygen: return mixHash(hx / 2, hy, f / 4) % 8 == 0 ? mix(sky, C, 0.7f) : mix(sky, A, 0.12f);
            case Pat::Uranium: {
                const int bx = pmod(x, 3), by = pmod(y, 3);
                Color k = (bx == 0 || by == 0) ? B : ((mixHash(uint32_t(x / 3), uint32_t(y / 3), 20) % 6 == 0) ? C : A);
                const float glow = 0.85f + 0.15f * std::sin(float(f) / 10.0f + 6.28f * u);
                k = shade(k, glow);
                if ((mixHash(hx, hy, f / 2) & 255) == 0) k = D;  // a flash of fission
                return k;
            }
            case Pat::Graphite: {
                const int bx = pmod(x, 4), by = pmod(y, 4);
                if (bx == 0 || by == 0) return B;
                return pmod(x - y, 4) == 0 ? C : A;
            }
            case Pat::Rod: {
                const int bx = pmod(x, 3);
                if (pmod(y, 6) == 0) return shade(D, 0.7f + 0.3f * w.control(w.material(w.get(x, y)).channel));
                return bx == 1 ? C : (bx == 0 ? B : A);
            }
            case Pat::Sieve: return (pmod(x, 2) == 1 && pmod(y, 2) == 1) ? B : (pmod(x + y, 4) == 0 ? C : A);
            case Pat::PumpU: case Pat::PumpR: case Pat::PumpD: case Pat::PumpL: {
                // stripes run along the cell's own direction; a loaded carrier shows its load
                const int dir = w.direction(x, y) & 3;
                const int along = dir == 0 ? y : dir == 1 ? x : dir == 2 ? -y : -x;
                Color k = pmod(along - int(f / 4), 4) == 0 ? C : A;
                const int load = w.carried(x, y);
                if (load >= 0) k = mix(k, pats[size_t(load)] == Pat::Grain ? fromArgb(w.material(load).color) : rgb(pals[size_t(load)].a), 0.55f);
                return k;
            }
            case Pat::Turbine: {
                const int bx = pmod(x, 4), by = pmod(y, 4);
                const bool cross = (int(float(f) * (0.05f + turbineSpeed) / 8.0f) & 1) != 0;
                const bool blade = cross ? (bx == by || bx + by == 3) : (bx == 1 || by == 1);
                return blade ? C : ((bx == 0 || by == 0) ? B : A);
            }
            case Pat::Cooler: {
                if (isGas(x, y + 1) && (mixHash(hx, hy, f / 8) & 3) == 0) return D;  // frost
                return pmod(x, 2) == 0 ? C : B;
            }
            case Pat::Corium: {
                if ((mixHash(hx, hy, f / 2) % 40) == 0) return C;
                return (mixHash(hx / 2, hy / 2, f / 3) & 1) ? A : B;
            }
            case Pat::Decay: {  // each generation darker
                const int gen = (w.direction(x, y) >= 0 ? 0 : 0) + w.decayGeneration(x, y);
                return gen == 0 ? C : shade(A, 1.0f - 0.15f * float(gen));
            }
            case Pat::Stone: {
                const uint32_t blob = mixHash(hx / 3, hy / 3, 21);
                Color k = (blob & 3) == 0 ? D : ((blob & 3) == 1 ? C : A);
                return (h % 9) == 0 ? B : k;
            }
            case Pat::Glass: {
                if (pmod(x - y, 6) == 0 && unit(mixHash(hx / 6, hy / 6, 22)) > 0.3f) return C;  // shine
                return (h % 17) == 0 ? B : A;
            }
            case Pat::Diamond: {
                if ((mixHash(hx, hy, f / 8) & 31) == 0) return C;  // sparkle
                return pmod(x + y, 3) == 0 ? B : (pmod(x - y, 3) == 0 ? D : A);
            }
            case Pat::StrongWall: {
                const int by = pmod(y, 3), row = y / 3;
                if (by == 0 || pmod(x + 3 * (row & 1), 6) == 0) return B;
                if (pmod(x + 3 * (row & 1), 6) == 3 && by == 2) return D;  // rivet
                return u < 0.2f ? C : A;
            }
            case Pat::Coal: return (h % 11) == 0 ? D : (u < 0.3f ? C : (u > 0.8f ? B : A));
            case Pat::Snow: return (h % 13) == 0 ? D : (u < 0.25f ? C : (u > 0.85f ? B : A));
            case Pat::Source: {
                const int bx = pmod(x, 3), by = pmod(y, 3);
                const int pour = w.sourceMaterial(x, y);
                if (bx == 1 && by == 1 && pour >= 0) return pats[size_t(pour)] == Pat::Grain ? fromArgb(w.material(pour).color) : rgb(pals[size_t(pour)].a);
                return (bx == 0 || by == 0) ? B : (bx + by == 4 ? C : A);
            }
            case Pat::Battery:  // one cell: the + and - marks are drawn by the game at high zoom (direction())
                return w.current(x, y) > 0.0f && ((f / 8) & 1) ? shade(A, 1.15f) : A;
            case Pat::Magnet: {  // copper windings over an iron core; brighter with current
                Color k = pmod(y, 2) == 0 ? C : A;
                if (pmod(x, 4) == 0) k = D;
                if (w.current(x, y) > 0.0f) k = shade(k, 1.15f + 0.1f * float((f / 4) & 1));
                return k;
            }
            case Pat::Wire: return w.signal(x, y) ? C : ((h % 7) == 0 ? B : A);
            case Pat::Bus: {
                const int sig = w.signal(x, y);
                const int lane = pmod(x + y, 4);
                return sig && ((sig >> (lane * 4)) & 15) ? C : (lane == 0 ? B : A);
            }
            case Pat::Lamp: return w.lit(x, y) ? ((h % 5) == 0 ? D : C) : ((h % 9) == 0 ? B : A);
            case Pat::Switch: return w.switchOn(x, y) ? C : D;
            case Pat::Gate: case Pat::BusPort: return w.signal(x, y) ? C : A;
            case Pat::Laser: return w.lit(x, y) ? C : A;
            case Pat::Grain: case Pat::Plain: break;
        }
        return u < 0.15f ? C : (u > 0.85f ? B : A);
    }

    Color at(int x, int y) const {
        const int m = w.get(x, y);
        const auto& mat = w.material(m);
        const Pat pat = pats[size_t(m)];
        Color c = base(x, y);
        if (mat.porosity > 0) c = shade(c, 1.0f - 0.3f * w.humidity(x, y));  // wet: darker
        if (pat != Pat::Fire && mat.state != State::Gas) {
            // red-hot in four steps: pixel-like, not a smooth blend
            const float t = w.temperature(x, y);
            static const uint32_t heat[4] = {0x8A2010, 0xC83A10, 0xFF7A20, 0xFFD070};
            if (t > 800.0f) c = mix(c, rgb(heat[std::min(3, int((t - 800.0f) / 300.0f))]), 0.65f);
        }
        if (st.outlines && (mat.state == State::Solid || mat.state == State::Powder)) {
            const bool top = isGas(x, y + 1);
            if (top || isGas(x - 1, y) || isGas(x + 1, y) || isGas(x, y - 1)) c = shade(c, top ? 1.15f : 0.78f);
        }
        if (st.glow && mat.state == State::Gas && pat != Pat::Fire && glowNear[size_t(y) * size_t(w.width()) + size_t(x)]) {
            float g = 0, gu = 0;
            for (int dy = -2; dy <= 2; ++dy)
                for (int dx = -2; dx <= 2; ++dx) {
                    if (!dx && !dy) continue;
                    const float near = std::abs(dx) + std::abs(dy) <= 1 ? 0.55f : 0.25f;
                    const float hot = hotness(x + dx, y + dy);
                    if (hot > 0) g = std::max(g, hot * near);
                    if (w.inside(x + dx, y + dy) && pats[size_t(w.get(x + dx, y + dy))] == Pat::Uranium) gu = std::max(gu, 0.4f * near);
                }
            if (g > 0) c = mix(c, Color{255, 150, 50, 255}, g);
            if (gu > 0) c = mix(c, Color{96, 255, 64, 255}, gu);
        }
        c.a = 255;
        return c;
    }
};
}  // namespace

Image renderCellsPixel(const CellWorld& w, const PixelStyle& style, long frame) {
    const int s = std::max(1, style.scale);
    const int d = std::max(0, style.depth);
    Image img(w.width() * s, w.height() * s);
    PixelPainter p(w, style, frame);
    auto solid = [&](int x, int y) { return w.inside(x, y) && w.material(w.get(x, y)).state != State::Gas; };
    // 1: gas (the background); 2: with depth, the sides of every non-gas cell, drawn d screen
    // pixels up and to the right and darker, so blocks look like they have thickness;
    // 3: the faces of non-gas cells on top
    for (int y = 0; y < w.height(); ++y)
        for (int x = 0; x < w.width(); ++x) {
            if (d > 0 && solid(x, y)) continue;
            const int py = (w.height() - 1 - y) * s;
            img.fillRect(x * s, py, x * s + s - 1, py + s - 1, p.at(x, y));
        }
    if (d > 0) {
        for (int y = 0; y < w.height(); ++y)
            for (int x = 0; x < w.width(); ++x) {
                if (!solid(x, y)) continue;
                const Color side = shade(p.base(x, y), 0.55f);
                const int py = (w.height() - 1 - y) * s;
                for (int k = d; k >= 1; --k) img.fillRect(x * s + k, py - k, x * s + s - 1 + k, py + s - 1 - k, shade(side, 1.0f - 0.04f * float(k)));
            }
        for (int y = 0; y < w.height(); ++y)
            for (int x = 0; x < w.width(); ++x) {
                if (!solid(x, y)) continue;
                const int py = (w.height() - 1 - y) * s;
                img.fillRect(x * s, py, x * s + s - 1, py + s - 1, p.at(x, y));
            }
    }
    // laser beams: a bright line from the laser to what it hits
    for (const CellWorld::Beam& b : w.beams()) {
        const int n = std::max(std::abs(b.x1 - b.x0), std::abs(b.y1 - b.y0));
        for (int k = 1; k <= n; ++k) {
            const int x = b.x0 + (b.x1 - b.x0) * k / n, y = b.y0 + (b.y1 - b.y0) * k / n;
            const int py = (w.height() - 1 - y) * s, c = s / 2;
            const int r = std::max(0, s / 8);
            const Color red{255, 60, 40, 255};
            if (b.y1 == b.y0) img.fillRect(x * s, py + c - r, x * s + s - 1, py + c + r, red);
            else if (b.x1 == b.x0) img.fillRect(x * s + c - r, py, x * s + c + r, py + s - 1, red);
            else for (int t = 0; t < s; ++t) {  // diagonal: a line through the cell
                const int sx = ((b.x1 - b.x0) * (b.y1 - b.y0) > 0) ? t : s - 1 - t;  // rising or falling on screen
                img.fillRect(x * s + sx - r, py + (s - 1 - t) - r, x * s + sx + r, py + (s - 1 - t) + r, red);
            }
        }
    }
    return img;
}

void drawPieces(Image& img, const CellWorld& w, const cells::CellBodies& b, const PixelStyle& style, int highlight) {
    const int s = std::max(1, style.scale);
    const float dx = w.params.cellSize;
    const d2::Vec2 o = b.origin();
    for (int id = 0; id < b.pieceCount(); ++id) {
        if (!b.pieceAlive(id)) continue;
        // each cell: a square of s x s screen pixels around its centre, turned with the body (sampled)
        const d2::Vec2 c00 = b.pieceCellCenter(id, 0, 0), c10 = b.pieceCellCenter(id, 1, 0), c01 = b.pieceCellCenter(id, 0, 1);
        const d2::Vec2 ux = (c10 - c00) * (1.0f / dx), uy = (c01 - c00) * (1.0f / dx);  // unit axes of the piece
        for (int cy = 0; cy < b.pieceHeight(id); ++cy)
            for (int cx = 0; cx < b.pieceWidth(id); ++cx) {
                const int m = b.pieceMaterial(id, cx, cy);
                if (m < 0) continue;
                const uint32_t hsh = uint32_t(cx) * 73856093u ^ uint32_t(cy) * 19349663u ^ uint32_t(id) * 83492791u;
                Color col = shade(fromArgb(w.material(m).color | 0xFF000000u), 0.9f + 0.2f * float(hsh % 100) / 100.0f);
                const bool edge = (highlight == id) && (cx == 0 || cy == 0 || cx == b.pieceWidth(id) - 1 || cy == b.pieceHeight(id) - 1 ||
                                  b.pieceMaterial(id, cx - 1, cy) < 0 || b.pieceMaterial(id, cx + 1, cy) < 0 ||
                                  b.pieceMaterial(id, cx, cy - 1) < 0 || b.pieceMaterial(id, cx, cy + 1) < 0);
                if (edge) col = Color{255, 220, 60, 255};
                const d2::Vec2 c = b.pieceCellCenter(id, cx, cy) - o;
                const float px = c.x / dx * float(s), py = float(w.height() * s) - c.y / dx * float(s);
                const int r = s;  // look a little wider than the cell and keep only what is inside it
                for (int yy = int(py) - r; yy <= int(py) + r; ++yy)
                    for (int xx = int(px) - r; xx <= int(px) + r; ++xx) {
                        if (xx < 0 || yy < 0 || xx >= img.width() || yy >= img.height()) continue;
                        const float ox = (float(xx) + 0.5f - px) / float(s), oy = (py - float(yy) - 0.5f) / float(s);  // in cells, y up
                        const float lx = ox * ux.x + oy * ux.y, ly = ox * uy.x + oy * uy.y;
                        if (std::fabs(lx) <= 0.5f && std::fabs(ly) <= 0.5f) img.set(xx, yy, col);
                    }
            }
    }
}

namespace {
// 3x5 pixel font: rows top to bottom, bit 2 = left column
struct Glyph { char ch; uint8_t rows[5]; };
const Glyph kFont[] = {
    {'A', {2, 5, 7, 5, 5}}, {'B', {6, 5, 6, 5, 6}}, {'C', {7, 4, 4, 4, 7}}, {'D', {6, 5, 5, 5, 6}}, {'E', {7, 4, 6, 4, 7}},
    {'F', {7, 4, 6, 4, 4}}, {'G', {7, 4, 5, 5, 7}}, {'H', {5, 5, 7, 5, 5}}, {'I', {7, 2, 2, 2, 7}}, {'J', {1, 1, 1, 5, 7}},
    {'K', {5, 5, 6, 5, 5}}, {'L', {4, 4, 4, 4, 7}}, {'M', {5, 7, 7, 5, 5}}, {'N', {5, 7, 7, 7, 5}}, {'O', {7, 5, 5, 5, 7}},
    {'P', {7, 5, 7, 4, 4}}, {'Q', {7, 5, 5, 7, 1}}, {'R', {7, 5, 6, 5, 5}}, {'S', {7, 4, 7, 1, 7}}, {'T', {7, 2, 2, 2, 2}},
    {'U', {5, 5, 5, 5, 7}}, {'V', {5, 5, 5, 5, 2}}, {'W', {5, 5, 7, 7, 5}}, {'X', {5, 5, 2, 5, 5}}, {'Y', {5, 5, 2, 2, 2}},
    {'Z', {7, 1, 2, 4, 7}},
    {'a', {0, 7, 1, 7, 7}}, {'b', {4, 4, 7, 5, 7}}, {'c', {0, 7, 4, 4, 7}}, {'d', {1, 1, 7, 5, 7}}, {'e', {0, 7, 7, 4, 7}},
    {'f', {3, 4, 6, 4, 4}}, {'g', {0, 7, 5, 7, 1}}, {'h', {4, 4, 7, 5, 5}}, {'i', {2, 0, 2, 2, 2}}, {'k', {4, 5, 6, 5, 5}},
    {'l', {6, 2, 2, 2, 7}}, {'m', {0, 7, 7, 5, 5}}, {'n', {0, 6, 5, 5, 5}}, {'o', {0, 7, 5, 5, 7}}, {'r', {0, 7, 4, 4, 4}},
    {'s', {0, 7, 6, 1, 7}}, {'t', {4, 7, 4, 4, 3}}, {'u', {0, 5, 5, 5, 7}}, {'y', {0, 5, 7, 1, 7}}, {'z', {0, 7, 2, 4, 7}},
    {'0', {7, 5, 5, 5, 7}}, {'1', {2, 6, 2, 2, 7}}, {'2', {7, 1, 7, 4, 7}}, {'3', {7, 1, 7, 1, 7}}, {'4', {5, 5, 7, 1, 1}},
    {'5', {7, 4, 7, 1, 7}}, {'6', {7, 4, 7, 5, 7}}, {'7', {7, 1, 1, 1, 1}}, {'8', {7, 5, 7, 5, 7}}, {'9', {7, 5, 7, 1, 7}},
    {'+', {0, 2, 7, 2, 0}}, {'-', {0, 0, 7, 0, 0}},
};
const Glyph* glyph(char ch) {
    for (const Glyph& g : kFont) if (g.ch == ch) return &g;
    for (const Glyph& g : kFont) if (g.ch == char(std::toupper(static_cast<unsigned char>(ch)))) return &g;
    return nullptr;
}
}  // namespace

void drawText3x5(Image& img, int x, int y, const std::string& text, Color c, int scale) {
    for (char ch : text) {
        if (const Glyph* g = glyph(ch))
            for (int r = 0; r < 5; ++r)
                for (int k = 0; k < 3; ++k)
                    if (g->rows[r] & (4 >> k)) img.fillRect(x + k * scale, y + r * scale, x + k * scale + scale - 1, y + r * scale + scale - 1, c);
        x += 4 * scale;
    }
}

Image materialIcon(const CellWorld& world, int material, int size) {
    const int n = std::max(8, size);
    Image img(n, n, Color{26, 26, 26, 255});
    if (material < 0 || material >= world.materialCount()) return img;
    // a little world of this material, so the icon is drawn by the same rules as the cells
    CellWorld w(n - 2, n - 2);
    w.addStandardMaterials();
    for (int m = w.materialCount(); m < world.materialCount(); ++m) w.addMaterial(world.material(m));
    const auto& mat = world.material(material);
    const int air = 0, in = n - 2;
    auto put = [&](int x, int y) { w.set(x, y, material); };
    const float cx = float(in - 1) / 2.0f;
    for (int y = 0; y < in; ++y)
        for (int x = 0; x < in; ++x) {
            const float dx = float(x) - cx, dy = float(y) - cx;
            bool on = true;
            switch (mat.state) {
                case State::Powder: on = float(y) <= float(in) * 0.8f - std::fabs(dx) * 1.1f; break;           // a heap
                case State::Liquid: on = (dx * dx + (dy + 1.5f) * (dy + 1.5f) <= 20.0f) || (std::fabs(dx) <= float(in - 1 - y) * 0.45f - 1.5f && y > in / 2); break;  // a drop
                case State::Gas: on = material == air ? true : ((dx + 2) * (dx + 2) + (dy - 1) * (dy - 1) <= 10.0f || (dx - 2.5f) * (dx - 2.5f) + (dy + 1) * (dy + 1) <= 9.0f || dx * dx + (dy + 3.5f) * (dy + 3.5f) <= 6.0f); break;  // puffs
                case State::Solid: on = true; break;
            }
            if (on) put(x, y);
        }
    PixelStyle st; st.scale = 1; st.glow = material != air; st.outlines = true;
    Image inner = renderCellsPixel(w, st, 0);
    for (int y = 0; y < in; ++y)
        for (int x = 0; x < in; ++x) img.set(x + 1, y + 1, inner.get(x, y));
    return img;
}

uint32_t elementPlateColor(int z) {
    auto in = [&](std::initializer_list<int> l) { for (int v : l) if (v == z) return true; return false; };
    if (in({2, 10, 18, 36, 54, 86})) return 0x8A5AC8;                        // noble gases
    if (in({1, 6, 7, 8, 9, 15, 16, 17, 34, 35, 53})) return 0x3A9AD0;        // non-metals
    if (in({3, 11, 19, 37, 55, 87})) return 0xC84A3A;                        // alkali metals
    if (in({4, 12, 20, 38, 56, 88})) return 0xD08A30;                        // alkaline earth
    if (in({5, 14, 32, 33, 51, 52})) return 0x3AA890;                        // metalloids
    if (in({13, 31, 49, 50, 81, 82, 83})) return 0x6A7A9A;                   // post-transition
    if (z >= 89 && z <= 103) return 0x3A8A2A;                                // actinides
    if (z >= 57 && z <= 71) return 0x9A8A3A;                                 // lanthanides
    return 0x8A8F9A;                                                         // transition metals
}

Image elementIcon(const std::string& symbol, int z, uint32_t plate, int size) {
    const int n = std::max(16, size), s = n / 16;
    Image img(n, n, Color{0, 0, 0, 0});
    const Color base{uint8_t(plate >> 16), uint8_t(plate >> 8), uint8_t(plate), 255};
    img.fillRect(s, s, n - 1 - s, n - 1 - s, base);
    img.fillRect(s, n - 2 * s, n - 1 - s, n - 1 - s, shade(base, 0.7f));  // shadow
    img.fillRect(s, s, n - 1 - s, 2 * s - 1, shade(base, 1.25f));         // highlight
    img.set(s, s, Color{0, 0, 0, 0}); img.set(n - 1 - s, s, Color{0, 0, 0, 0});
    img.set(s, n - 1 - s, Color{0, 0, 0, 0}); img.set(n - 1 - s, n - 1 - s, Color{0, 0, 0, 0});
    const int len = int(symbol.size());
    const int scale = s;
    const int w = len * 4 * scale - scale, x0 = (n - w) / 2, y0 = 8 * s;
    drawText3x5(img, x0 + scale / 2, y0 + scale / 2, symbol, shade(base, 0.45f), scale);  // shadow
    drawText3x5(img, x0, y0, symbol, Color{255, 255, 255, 255}, scale);
    if (z > 0) drawText3x5(img, n - 1 - 2 * s - int(std::to_string(z).size()) * 4 * s + s, 2 * s, std::to_string(z), shade(base, 1.6f), s);
    return img;
}

void writeCellsRGBA(const CellWorld& w, uint8_t* out, const PixelStyle& style, long frame) {
    PixelPainter p(w, style, frame);
    for (int y = 0; y < w.height(); ++y)
        for (int x = 0; x < w.width(); ++x) {
            Color c = p.at(x, y);
            uint8_t* o = out + (size_t(w.height() - 1 - y) * size_t(w.width()) + size_t(x)) * 4;
            o[0] = c.r; o[1] = c.g; o[2] = c.b; o[3] = c.a;
        }
}

Image renderCellsOblique(const CellWorld& w, int scale, int depth) {
    Image img(w.width() * scale + depth, w.height() * scale + depth, fromArgb(w.material(0).color));
    auto solidAt = [&](int x, int y) { return w.inside(x, y) && w.material(w.get(x, y)).state != State::Gas; };
    // far layers first: each block is drawn `depth` times, shifted up and to the right
    for (int k = depth; k >= 0; --k)
        for (int y = 0; y < w.height(); ++y)
            for (int x = 0; x < w.width(); ++x) {
                if (!solidAt(x, y)) continue;
                Color base = cellColor(w, x, y), c = base;
                if (k > 0) {
                    bool openTop = !solidAt(x, y + 1), openRight = !solidAt(x + 1, y);
                    if (!openTop && !openRight) continue;      // hidden inside the body
                    c = openTop ? shade(base, 1.25f) : shade(base, 0.6f);  // lit top, shaded side
                }
                int px = x * scale + k, py = (w.height() - 1 - y) * scale + depth - k;
                img.fillRect(px, py, px + scale - 1, py + scale - 1, c);
            }
    return img;
}

namespace {
struct Mapper {
    const Camera2D& cam;
    float x(float wx) const { return (wx - cam.center.x) * cam.pixelsPerMeter + 0.5f * float(cam.width); }
    float y(float wy) const { return 0.5f * float(cam.height) - (wy - cam.center.y) * cam.pixelsPerMeter; }
};
void drawShapes(Image& img, const d2::World& w, const Camera2D& cam, bool outlineOnly, Color outline, bool skipStatic = false) {
    Mapper m{cam};
    static const Color palette[6] = {{90, 170, 255, 255}, {255, 170, 70, 255}, {120, 220, 120, 255}, {240, 110, 150, 255}, {200, 160, 255, 255}, {240, 220, 100, 255}};
    for (int s = 0; s < w.shapeCount(); ++s) {
        if (!w.shapeAlive(s)) continue;
        int body = w.shapeBody(s);
        if (skipStatic && w.bodyType(body) == d2::BodyType::Static) continue;
        Color fill = w.bodyType(body) == d2::BodyType::Dynamic ? palette[body % 6] : Color{110, 110, 110, 255};
        if (w.shapeType(s) == d2::ShapeType::Circle) {
            d2::Vec2 c = w.shapeCenter(s);
            int r = int(w.shapeRadius(s) * cam.pixelsPerMeter + 0.5f);
            if (!outlineOnly) img.fillCircle(int(m.x(c.x)), int(m.y(c.y)), r, fill);
            for (int a = 0; a < 64; ++a) {
                float s0, c0, s1, c1;
                det::sincos(float(a) * 0.09817477f, s0, c0);
                det::sincos(float(a + 1) * 0.09817477f, s1, c1);
                img.line(int(m.x(c.x) + c0 * float(r)), int(m.y(c.y) + s0 * float(r)), int(m.x(c.x) + c1 * float(r)), int(m.y(c.y) + s1 * float(r)), outline);
            }
        } else {
            float xs[d2::kMaxPolygonVertices] = {}, ys[d2::kMaxPolygonVertices] = {};
            int n = w.shapeVertexCount(s);
            if (n < 3) continue;
            for (int i = 0; i < n; ++i) { d2::Vec2 v = w.shapeVertex(s, i); xs[i] = m.x(v.x); ys[i] = m.y(v.y); }
            if (!outlineOnly) img.fillConvex(xs, ys, n, fill);
            for (int i = 0; i < n; ++i) img.line(int(xs[i]), int(ys[i]), int(xs[(i + 1) % n]), int(ys[(i + 1) % n]), outline);
        }
    }
}
}  // namespace

Image renderWorld(const d2::World& w, const Camera2D& cam) {
    Image img(cam.width, cam.height, {18, 20, 26, 255});
    drawShapes(img, w, cam, false, {20, 20, 20, 255});
    Mapper m{cam};
    for (const d2::ContactEvent& e : w.contactEvents()) img.fillCircle(int(m.x(e.point.x)), int(m.y(e.point.y)), 2, {255, 40, 40, 255});
    return img;
}

void drawBodies(Image& img, const d2::World& w, const Camera2D& cam, bool skipStatic) { drawShapes(img, w, cam, false, {20, 20, 20, 255}, skipStatic); }

Camera2D cellCamera(const cells::CellWorld& w, int scale, d2::Vec2 origin) {
    Camera2D cam;
    cam.width = w.width() * scale; cam.height = w.height() * scale;
    cam.pixelsPerMeter = float(scale) / w.params.cellSize;
    cam.center = origin + d2::Vec2{0.5f * float(w.width()) * w.params.cellSize, 0.5f * float(w.height()) * w.params.cellSize};
    return cam;
}

void drawParticles(Image& img, const d2::Particles& p, const Camera2D& cam) {
    Mapper m{cam};
    for (int k = 0; k < p.distanceCount(); ++k) {
        int a, b;
        p.distanceEnds(k, a, b);
        d2::Vec2 pa = p.position(a), pb = p.position(b);
        float stretch = d2::length(pb - pa) / p.distanceRest(k) - 1.0f;
        Color c = stretch > 0.05f ? Color{255, 80, 60, 255} : Color{230, 230, 210, 255};  // red where stretched over 5 %
        img.line(int(m.x(pa.x)), int(m.y(pa.y)), int(m.x(pb.x)), int(m.y(pb.y)), c);
    }
}

Image renderLight(const d2::LayerScene& scene, int layer, const Camera2D& cam) {
    Image img(cam.width, cam.height);
    std::vector<float> lum(size_t(cam.width) * size_t(cam.height));
    float top = 0;
    for (int py = 0; py < cam.height; ++py)
        for (int px = 0; px < cam.width; ++px) {
            float wx = (float(px) + 0.5f - 0.5f * float(cam.width)) / cam.pixelsPerMeter + cam.center.x;
            float wy = (0.5f * float(cam.height) - float(py) - 0.5f) / cam.pixelsPerMeter + cam.center.y;
            float v = scene.illuminance(layer, wx, wy);
            lum[size_t(py) * size_t(cam.width) + size_t(px)] = v;
            top = std::max(top, v);
        }
    for (int py = 0; py < cam.height; ++py)
        for (int px = 0; px < cam.width; ++px) {
            float k = top > 0 ? std::sqrt(lum[size_t(py) * size_t(cam.width) + size_t(px)] / top) : 0;  // sqrt: gentle gamma
            img.set(px, py, {uint8_t(255 * k), uint8_t(240 * k), uint8_t(200 * k), 255});
        }
    static const Color outline[4] = {{255, 80, 80, 255}, {80, 200, 255, 255}, {120, 255, 120, 255}, {255, 200, 80, 255}};
    d2::LayerScene& s = const_cast<d2::LayerScene&>(scene);
    for (int i = 0; i < scene.layerCount(); ++i)
        if (s.layer(i).world) drawShapes(img, *s.layer(i).world, cam, true, outline[i % 4]);
    return img;
}

}  // namespace d3::phys::view
