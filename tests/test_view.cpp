// The built-in view: checksums, PNG structure, and that pictures show what the engine holds.
#include "check.h"
#include "d3/physics/view.h"

using namespace d3;
using namespace d3::phys;

int main() {
    const uint8_t digits[] = {'1', '2', '3', '4', '5', '6', '7', '8', '9'};
    CHECK(crc32(digits, 9) == 0xCBF43926u, "CRC-32 check value: %08x", crc32(digits, 9));
    const uint8_t wiki[] = {'W', 'i', 'k', 'i', 'p', 'e', 'd', 'i', 'a'};
    CHECK(adler32(wiki, 9) == 0x11E60398u, "Adler-32 check value: %08x", adler32(wiki, 9));

    Image img(300, 200, {1, 2, 3, 255});
    img.fillRect(10, 10, 19, 19, {255, 0, 0, 255});
    std::vector<uint8_t> png = img.encodePng();
    const uint8_t sig[8] = {0x89, 'P', 'N', 'G', 0x0D, 0x0A, 0x1A, 0x0A};
    bool sigOk = true;
    for (int i = 0; i < 8; ++i) sigOk = sigOk && png[size_t(i)] == sig[i];
    CHECK(sigOk && png[12] == 'I' && png[13] == 'H' && png[19] == 0x2C && png[23] == 200 && png[24] == 8 && png[25] == 6, "PNG header");
    // 300 x 200 RGBA = 240200 raw bytes -> 4 stored blocks of 5 bytes overhead each
    size_t raw = 200 * (300 * 4 + 1);
    CHECK(png.size() == 8 + (12 + 13) + (12 + 2 + raw + 4 * 5 + 4) + 12, "PNG size %zu", png.size());
    CHECK(png[png.size() - 8] == 'I' && png[png.size() - 7] == 'E', "PNG end chunk");

    cells::CellWorld w(20, 10); w.addStandardMaterials();
    int sand = w.findMaterial("sand");
    w.set(3, 0, sand);
    Image cellsImg = view::renderCells(w, 4);
    Color c = cellsImg.get(3 * 4 + 1, (10 - 1 - 0) * 4 + 1), want = fromArgb(w.material(sand).color);
    CHECK(cellsImg.width() == 80 && cellsImg.height() == 40 && c.r == want.r && c.g == want.g && c.b == want.b, "cell picture: sand cell is drawn as (%d, %d, %d)", c.r, c.g, c.b);
    w.setTemperature(10, 5, 1200.0f);
    Image heat = view::renderCells(w, 4, view::CellMode::Temperature);
    CHECK(heat.get(10 * 4 + 1, 4 * 4 + 1).r > 200 && heat.get(4, 4).r == 0, "heat map does not show the hot cell");
    Image obl = view::renderCellsOblique(w, 4, 6);
    CHECK(obl.width() == 86 && obl.height() == 46, "oblique picture size %d x %d", obl.width(), obl.height());

    // Pixel look: same frame -> same picture; RGBA texture = the picture at scale 1; liquids move with time.
    {
        cells::CellWorld p(40, 20); p.addStandardMaterials();
        p.fill(0, 0, 39, 0, p.findMaterial("wall")); p.fill(1, 1, 20, 6, p.findMaterial("water")); p.fill(25, 1, 30, 4, p.findMaterial("sand"));
        p.set(35, 2, p.findMaterial("fire"));
        view::PixelStyle st; st.scale = 1;
        Image a = view::renderCellsPixel(p, st, 10), b = view::renderCellsPixel(p, st, 10), later = view::renderCellsPixel(p, st, 40);
        std::vector<uint8_t> rgba(size_t(40 * 20 * 4));
        view::writeCellsRGBA(p, rgba.data(), st, 10);
        bool same = true, texSame = true, moved = false;
        for (int y = 0; y < 20; ++y)
            for (int x = 0; x < 40; ++x) {
                Color ca = a.get(x, y), cb = b.get(x, y);
                same = same && ca.r == cb.r && ca.g == cb.g && ca.b == cb.b;
                const uint8_t* o = &rgba[size_t(y * 40 + x) * 4];
                texSame = texSame && o[0] == ca.r && o[1] == ca.g && o[2] == ca.b && o[3] == 255;
                Color cl = later.get(x, y);
                if (x < 20 && y > 13) moved = moved || cl.r != ca.r || cl.g != ca.g || cl.b != ca.b;
            }
        CHECK(same && texSame, "pixel look: repeatable %d, texture matches %d", int(same), int(texSame));
        CHECK(moved, "water surface did not change between frames 10 and 40");
        Color air = a.get(37, 19 - 2), glowCell = a.get(36, 19 - 2);
        CHECK(glowCell.r > air.r, "no glow next to the fire (%d vs %d)", glowCell.r, air.r);
        Image big = view::renderCellsPixel(p);
        CHECK(big.width() == 160 && big.height() == 80, "pixel picture size %d x %d", big.width(), big.height());
    }

    // icons: right size, framed, not empty; element plates carry their symbol
    {
        cells::CellWorld iw(4, 4); iw.addStandardMaterials();
        Image sandIcon = view::materialIcon(iw, iw.findMaterial("sand"), 16), u = view::elementIcon("U", 92, view::elementPlateColor(92), 16);
        int sandPixels = 0, white = 0;
        for (int y = 1; y < 15; ++y) for (int x = 1; x < 15; ++x) { Color k = sandIcon.get(x, y); sandPixels += k.r > 150 && k.g > 120; }
        for (int y = 0; y < 16; ++y) for (int x = 0; x < 16; ++x) { Color k = u.get(x, y); white += k.r == 255 && k.g == 255 && k.b == 255; }
        CHECK(sandIcon.width() == 16 && sandIcon.get(0, 0).r == 26 && sandPixels > 30, "sand icon: %d sand pixels", sandPixels);
        CHECK(u.width() == 16 && white >= 9 && view::elementPlateColor(92) == 0x3A8A2Au, "uranium plate: %d white pixels", white);
    }
    d2::World world;
    d2::BodyDef bd; bd.type = d2::BodyType::Static;
    world.addBox(world.createBody(bd), 1, 1);
    view::Camera2D cam; cam.width = 200; cam.height = 100; cam.pixelsPerMeter = 20;
    Image wi = view::renderWorld(world, cam);
    CHECK(wi.get(100, 50).r == 110 && wi.get(5, 5).r == 18, "body picture: centre (%d), corner (%d)", wi.get(100, 50).r, wi.get(5, 5).r);
    return finish("view");
}
